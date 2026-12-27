/*                 Q G O B O L C A N V A S . C P P
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 *
 * This library is free software; you can redistribute it and/or modify it
 * under the terms of the GNU Lesser General Public License version 2.1.
 */
/** @file QgObolCanvas.cpp */

#include "common.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <string>
#include <vector>

#include <QAction>
#include <QApplication>
#include <QKeyEvent>
#include <QMouseEvent>
#include <QPainter>
#include <QRubberBand>
#include <QWheelEvent>

#include "bu/malloc.h"
#include "bvs/context.h"
#include "bvs/navigation.h"
#include "bvs/view.h"
#include "ged.h"
#include "ged/obol.h"
#include "ged/selection.h"
#include "qtcad/QgQuadView.h"
#include "qtcad/QgSession.h"
#include "BObol/BDisplayEndpoint.h"
#include "BObol/BInit.h"
#include "BObol/BInput.h"
#include "BObol/BViewController.h"

#ifdef BRLCAD_OPENGL
#  include <QOpenGLExtraFunctions>
#  include <QOpenGLFramebufferObject>
#  include <QOpenGLWidget>
#  include "QgObolContextManager.h"
#endif

namespace {

#ifdef BRLCAD_OPENGL
// Controllers may outlive their canvas until GED releases the view scope.
QgObolContextManager &
qtProvider()
{
    static QgObolContextManager provider;
    return provider;
}
#endif

// BObolInputEvent uses zero-based button indices. Qt uses bit flags.
enum ButtonIndex { Left = 0, Middle = 1, Right = 2 };

int
buttonIndex(Qt::MouseButton button)
{
    switch (button) {
	case Qt::LeftButton: return Left;
	case Qt::MiddleButton: return Middle;
	case Qt::RightButton: return Right;
	default: return BOBOL_INPUT_ANY;
    }
}

BObolInputEvent
inputEvent(BObolInputEventType type, const QInputEvent *event)
{
    BObolInputEvent input;
    input.type = type;
    input.timestamp = event->timestamp();
    const auto keys = event->modifiers();
    if (keys & Qt::ShiftModifier)
	input.modifiers |= BOBOL_INPUT_MOD_SHIFT;
    if (keys & Qt::ControlModifier)
	input.modifiers |= BOBOL_INPUT_MOD_CONTROL;
    if (keys & Qt::AltModifier)
	input.modifiers |= BOBOL_INPUT_MOD_ALT;
    if (keys & Qt::MetaModifier)
	input.modifiers |= BOBOL_INPUT_MOD_META;
    return input;
}

class ObolCanvas final : public QgViewCanvas {
#ifdef BRLCAD_OPENGL
    class Surface final : public QOpenGLWidget {
	public:
	    explicit Surface(ObolCanvas *owner) : QOpenGLWidget(owner), canvas(owner)
	    {
		setFormat(QgObolContextManager::format());
		// Keep event filters, input and focus on the same widget as software.
		setAttribute(Qt::WA_TransparentForMouseEvents);
	    }

	    ~Surface() override
	    {
		disconnect(contextCleanup);
		releaseBuffers();
	    }

	    void invalidate() { complete = false; }

	protected:
	    void initializeGL() override
	    {
		contextCleanup = connect(context(), &QOpenGLContext::aboutToBeDestroyed,
			this, &Surface::releaseBuffers, Qt::DirectConnection);
	    }

	    void paintGL() override;

	private:
	    void releaseBuffers()
	    {
		if (!presented && !staging)
		    return;
		makeCurrent();
		presented.reset();
		staging.reset();
		complete = false;
		doneCurrent();
	    }

	    ObolCanvas *canvas;
	    QMetaObject::Connection contextCleanup;
	    std::unique_ptr<QOpenGLFramebufferObject> presented;
	    std::unique_ptr<QOpenGLFramebufferObject> staging;
	    bool complete = false;
    };

    Surface *surface = nullptr;
#endif

    public:
	ObolCanvas(QgSession *viewSession, SoDB::ContextManager *provider, QAction *select)
	    : session(viewSession), gedp(viewSession->ged()), manager(provider), selectObjects(select),
	      band(QRubberBand::Rectangle, this)
	{
	    setAttribute(Qt::WA_OpaquePaintEvent);
#ifdef BRLCAD_OPENGL
	    if (manager == &qtProvider())
		surface = new Surface(this);
#endif
	    connect(selectObjects, &QAction::toggled, this, [this](bool enabled) {
		cancelGesture();
		setCursor(enabled ? Qt::CrossCursor : Qt::ArrowCursor);
	    });
	    if (selectObjects->isChecked())
		setCursor(Qt::CrossCursor);
	    input.setProfile(&BObolInputContext::defaultViewProfile());
	    input.setActionHandler([](void *owner, BObolInputAction action,
			const BObolInputEvent *event) {
		return static_cast<ObolCanvas *>(owner)->apply(action, *event);
	    }, this);
	    connect(session, &QgSession::db_replaced, this, [this]() {
		attached = false;
		cancelGesture();
		frame = {};
#ifdef BRLCAD_OPENGL
		if (surface)
		    surface->invalidate();
#endif
		attach();
		requestUpdate();
	    });
	}

	~ObolCanvas() override
	{
	    if (attached) {
		if (auto *controller = ged_obol_view_controller(gedp, &scope))
		    controller->clearFrameRequestCallback(this);
	    }
	}

	void aet(double a, double e, double t) override
	{
	    VSET(orientation, a, e, t);
	    if (auto *view = camera()) {
		bvs_view_aet_set(view, orientation);
		requestUpdate();
	    }
	}

	uint64_t frameRevision() override
	{
	    auto *view = camera();
	    return view ? bvs_view_frame_revision_get(view) : 0;
	}

	void requestUpdate() override
	{
#ifdef BRLCAD_OPENGL
	    if (surface) {
		surface->update();
		return;
	    }
#endif
	    update();
	}

	QImage image() override
	{
	    auto *controller = prepare();
	    if (!controller)
		return {};
#ifdef BRLCAD_OPENGL
	    if (surface)
		return surface->grabFramebuffer();
#endif
	    // Expose and capture of an unchanged scene reuse the completed image.
	    if (!frame.isNull() && !controller->isRenderRequested()) {
		if (!EQUAL(frame.devicePixelRatio(), devicePixelRatioF()))
		    frame.setDevicePixelRatio(devicePixelRatioF());
		return frame;
	    }
	    const auto pixels = controller->getViewportRegion().getViewportSizePixels();
	    unsigned char *bufferData = nullptr;
	    // Qt needs top-down rows. RGBA also gives 32-bit aligned scanlines.
	    constexpr int flip = 1;
	    constexpr int alpha = 1;
	    if (controller->renderToImage(&bufferData, flip, alpha) != BRLCAD_OK || !bufferData) {
		if (bufferData)
		    bu_free(bufferData, "incomplete Obol viewport");
		return frame;
	    }
	    controller->noteFramePresented();
	    frame = QImage(bufferData, pixels[0], pixels[1], QImage::Format_RGBA8888,
		[](void *buffer) { bu_free(buffer, "Obol viewport"); }, bufferData);
	    frame.setDevicePixelRatio(devicePixelRatioF());
	    return frame;
	}

    protected:
	void paintEvent(QPaintEvent *) override
	{
#ifdef BRLCAD_OPENGL
	    if (surface)
		return;
#endif
	    const QImage currentFrame = image();
	    QPainter painter(this);
	    if (!currentFrame.isNull()) {
		painter.drawImage(rect(), currentFrame);
		return;
	    }
	    painter.fillRect(rect(), Qt::black);
	    if (gedp->dbip) {
		painter.setPen(Qt::white);
		painter.drawText(rect(), Qt::AlignCenter, tr("Obol could not render this view"));
	    }
	}

	void resizeEvent(QResizeEvent *) override
	{
#ifdef BRLCAD_OPENGL
	    if (surface)
		surface->setGeometry(rect());
#endif
	    attach();
	}

	void keyPressEvent(QKeyEvent *event) override
	{
	    if (current && defaultKeys) {
		if (event->key() == Qt::Key_Escape && selectObjects->isChecked()) {
		    selectObjects->setChecked(false);
		    return;
		}
		if (event->key() == Qt::Key_S && !event->modifiers()) {
		    if (!event->isAutoRepeat())
			selectObjects->toggle();
		    return;
		}
		auto key = inputEvent(BOBOL_INPUT_KEY_PRESS, event);
		key.key = event->key();
		if (dispatch(key))
		    return;
	    }
	    QWidget::keyPressEvent(event);
	}

	void mousePressEvent(QMouseEvent *event) override
	{
	    cancelGesture();
	    if (defaultMouse && event->buttons() == event->button()) {
		pressed = event->button();
		auto down = pointerEvent(BOBOL_INPUT_POINTER_PRESS, event);
		previous = press = QPoint(down.x, down.y);
		if (pressed != Qt::LeftButton || !selectObjects->isChecked())
		    dispatch(down);
	    }
	    // Let the quad widget select this view before the first drag.
	    event->ignore();
	}

	void mouseMoveEvent(QMouseEvent *event) override
	{
	    if (!current || !defaultMouse || pressed != Qt::LeftButton ||
		    event->buttons() != Qt::LeftButton)
		return QWidget::mouseMoveEvent(event);
	    auto move = pointerEvent(BOBOL_INPUT_POINTER_MOTION, event);
	    if (selectObjects->isChecked()) {
		if (pastThreshold(move)) {
		    const QPoint start = press / devicePixelRatioF();
		    band.setGeometry(QRect(start, event->pos()).normalized());
		    band.show();
		    band.raise();
		} else {
		    band.hide();
		}
		return;
	    }
	    if (!dragged) {
		if (!pastThreshold(move))
		    return;
		dragged = true;
		if (auto *controller = ged_obol_view_controller(gedp, &scope))
		    controller->beginLodInteraction();
	    }
	    move.button = Left;
	    move.dx = move.x - previous.x();
	    move.dy = move.y - previous.y();
	    previous = QPoint(move.x, move.y);
	    dispatch(move);
	}

	void mouseReleaseEvent(QMouseEvent *event) override
	{
	    const bool click = current && defaultMouse && !dragged &&
		pressed == event->button() && event->buttons() == Qt::NoButton;
	    cancelGesture();
	    if (click) {
		auto up = pointerEvent(BOBOL_INPUT_POINTER_RELEASE, event);
		if (event->button() == Qt::LeftButton && selectObjects->isChecked()) {
		    pick(up);
		    return;
		}
		// Some platforms coalesce all motion between press and release.
		if (!pastThreshold(up) && dispatch(up))
		    return;
	    }
	    QWidget::mouseReleaseEvent(event);
	}

	void focusOutEvent(QFocusEvent *event) override
	{
	    cancelGesture();
	    QWidget::focusOutEvent(event);
	}

	void wheelEvent(QWheelEvent *event) override
	{
	    if (current && defaultMouse && event->angleDelta().y()) {
		auto wheel = inputEvent(BOBOL_INPUT_WHEEL, event);
		wheel.wheelDelta = event->angleDelta().y();
		if (dispatch(wheel))
		    return;
	    }
	    QWidget::wheelEvent(event);
	}

    private:
	QgSession *session;
	struct ged *gedp;
	SoDB::ContextManager *manager;
	QAction *selectObjects;
	QRubberBand band;
	QImage frame;
	BObolInputContext input;
	vect_t orientation = VINIT_ZERO;
	QPoint press;
	QPoint previous;
	Qt::MouseButton pressed = Qt::NoButton;
	bool dragged = false;
	bool attached = false;

	BObolViewController *prepare()
	{
	    auto *controller = attach();
	    if (!controller || !ged_obol_view_sync(gedp, &scope))
		return nullptr;
	    return controller;
	}

	void pick(const BObolInputEvent &up)
	{
	    if (!attach())
		return;
	    const auto *view = camera();
	    if (!view)
		return;
	    const bool box = pastThreshold(up);
	    const int x = box ? std::clamp(up.x, 0, view->width - 1) : press.x();
	    const int y = box ? std::clamp(up.y, 0, view->height - 1) : press.y();
	    std::vector<std::string> hits;
	    auto collect = [](const char *path, void *result) {
		static_cast<std::vector<std::string> *>(result)->emplace_back(path);
		return 1;
	    };
	    if (ged_obol_view_pick(gedp, &scope, press.x(), press.y(), x, y, collect, &hits) < 0)
		return;

	    std::vector<const char *> paths;
	    paths.reserve(hits.size());
	    for (const auto &hit : hits)
		paths.push_back(hit.c_str());
	    auto applySelection = ged_selection_replace_paths;
	    if (up.modifiers & BOBOL_INPUT_MOD_CONTROL)
		applySelection = ged_selection_select_paths;
	    else if (up.modifiers & BOBOL_INPUT_MOD_SHIFT)
		applySelection = ged_selection_deselect_paths;
	    if (!applySelection(gedp, nullptr, paths.data(), paths.size(), 1)) {
		bu_log("Unable to select the picked database paths\n");
		return;
	    }
	    session->notifyViewChanged(QG_VIEW_SELECT | QG_VIEW_REFRESH);
	}

	void cancelGesture()
	{
	    band.hide();
	    if (dragged) {
		if (auto *controller = ged_obol_view_controller(gedp, &scope))
		    controller->endLodInteraction();
	    }
	    pressed = Qt::NoButton;
	    dragged = false;
	}

	bool pastThreshold(const BObolInputEvent &event) const
	{
	    const auto delta = QPoint(event.x, event.y) - press;
	    return delta.manhattanLength() >= QApplication::startDragDistance() * devicePixelRatioF();
	}

	BObolInputEvent pointerEvent(BObolInputEventType type, const QMouseEvent *event)
	{
	    auto result = inputEvent(type, event);
#if QT_VERSION < QT_VERSION_CHECK(6, 0, 0)
	    const auto position = event->localPos();
#else
	    const auto position = event->position();
#endif
	    const QPoint pixels = (position * devicePixelRatioF()).toPoint();
	    result.x = pixels.x();
	    result.y = pixels.y();
	    result.button = buttonIndex(event->button());
	    for (auto button : {Qt::LeftButton, Qt::MiddleButton, Qt::RightButton}) {
		if (event->buttons() & button)
		    result.buttons |= 1u << buttonIndex(button);
	    }
	    if (auto *view = camera())
		bvs_mouse_state_set(view, result.x, result.y);
	    return result;
	}

	// GED releases both borrowed objects on closedb. Resolve them again
	// for each operation, including the first paint after a database swap.
	BObolViewController *attach()
	{
	    auto *controller = ged_obol_view_controller(gedp, &scope);
	    if (!controller)
		return nullptr;
	    auto *view = camera();
	    const QSize pixels = size() * devicePixelRatioF();
	    constexpr int limit = std::numeric_limits<short>::max();
	    if (!view || pixels.isEmpty() || pixels.width() > limit || pixels.height() > limit)
		return nullptr;
	    if (!attached || pixels.width() != bvs_view_width_get(view) ||
		    pixels.height() != bvs_view_height_get(view)) {
		scope.gv_width = pixels.width();
		scope.gv_height = pixels.height();
		bvs_view_dimensions_set(view, pixels.width(), pixels.height());
		controller->setViewportSize(pixels.width(), pixels.height());
	    }
	    if (!attached) {
		bvs_view_aet_set(view, orientation);
		controller->setRenderContextManager(manager);
		controller->setFrameRequestCallback([](void *owner, const char *) {
		    auto *canvas = static_cast<ObolCanvas *>(owner);
		    QMetaObject::invokeMethod(canvas, [canvas]() { canvas->requestUpdate(); }, Qt::QueuedConnection);
		}, this);
		attached = true;
	    }
	    return controller;
	}

	bvs_view *camera()
	{
	    auto *context = ged_obol_view_context(gedp, &scope);
	    return context ? bvs_context_view(context) : nullptr;
	}

	bool dispatch(const BObolInputEvent &event)
	{
	    if (input.dispatch(&event) != BOBOL_INPUT_RESULT_HANDLED)
		return false;
	    requestUpdate();
	    emit changed();
	    return true;
	}

	int apply(BObolInputAction action, const BObolInputEvent &event)
	{
	    auto *view = camera();
	    if (!view)
		return 0;
	    if (event.type == BOBOL_INPUT_KEY_PRESS) {
		auto *context = ged_obol_view_context(gedp, &scope);
		if (bobol_display_endpoint_input_faceplate_toggle_apply(nullptr, context, action, nullptr))
		    return 1;
		return bobol_input_view_orientation_apply(context, action);
	    }

	    const double scale = bvs_view_scale_get(view);
	    if (event.type == BOBOL_INPUT_WHEEL) {
		// Qt supplies eighths of a degree, with 15 degrees per detent.
		constexpr double detent = QWheelEvent::DefaultDeltasPerStep;
		constexpr double zoomStep = 1.15;
		return bvs_view_scale_set(view, scale / std::pow(zoomStep, event.wheelDelta / detent));
	    }
	    if (event.type == BOBOL_INPUT_POINTER_RELEASE) {
		if (action == BOBOL_ACTION_VIEW_CENTER_RELEASE ||
			(action == BOBOL_ACTION_VIEW_PRIMARY_RELEASE && mouseMode == BV_CENTER))
		    return bvs_view_adjust(view, event.x, event.y, nullptr, 0, BVS_ADJUST_CENTER);
		constexpr double clickZoom = 2.0;
		if (action == BOBOL_ACTION_VIEW_PRIMARY_RELEASE)
		    return bvs_view_scale_set(view, scale * clickZoom);
		if (action == BOBOL_ACTION_VIEW_SECONDARY_RELEASE && mouseMode != BV_CENTER)
		    return bvs_view_scale_set(view, scale / clickZoom);
		return 0;
	    }

	    if (event.type != BOBOL_INPUT_POINTER_MOTION)
		return BOBOL_INPUT_RESULT_UNHANDLED;

	    unsigned long long flags = BVS_ADJUST_SCALE;
	    if (action == BOBOL_ACTION_VIEW_ROTATE || (action == BOBOL_ACTION_VIEW_ADJUST && mouseMode == BV_ROT))
		flags = BVS_ADJUST_ROT;
	    if (action == BOBOL_ACTION_VIEW_PAN || (action == BOBOL_ACTION_VIEW_ADJUST && mouseMode == BV_TRANS))
		flags = BVS_ADJUST_TRANS;
	    point_t center;
	    bvs_view_center_get(center, view);
	    return bvs_mouse_delta_adjust(view, event.dx, event.dy, center, flags);
	}
};

#ifdef BRLCAD_OPENGL
void
ObolCanvas::Surface::paintGL()
{
    auto *gl = context()->extraFunctions();
    auto *controller = canvas->prepare();
    if (!controller) {
	gl->glClearColor(0, 0, 0, 1);
	gl->glClear(GL_COLOR_BUFFER_BIT);
	return;
    }

    const QSize pixels = size() * devicePixelRatioF();
    if (!presented || presented->size() != pixels) {
	complete = false;
	const auto depth = QOpenGLFramebufferObject::CombinedDepthStencil;
	presented = std::make_unique<QOpenGLFramebufferObject>(pixels, depth);
	staging = std::make_unique<QOpenGLFramebufferObject>(pixels, depth);
    }

    // Obol can interrupt a traversal at a frame deadline. Only publish a
    // completed draw, and replay it on passive Qt paints without traversal.
    if (!complete && !controller->isRenderRequested())
	controller->requestPresentationRender("qt-initial-paint");
    const bool pending = controller->isRenderRequested();
    if (!presented->isValid() || !staging->isValid() || (pending && !staging->bind())) {
	// A direct draw cannot retain the widget's framebuffer between paints.
	complete = false;
	gl->glBindFramebuffer(GL_FRAMEBUFFER, defaultFramebufferObject());
	if (controller->renderPending())
	    controller->noteFramePresented();
	return;
    }
    if (pending && controller->renderPending()) {
	controller->noteFramePresented();
	presented.swap(staging);
	complete = true;
    }
    gl->glBindFramebuffer(GL_READ_FRAMEBUFFER, (complete ? presented : staging)->handle());
    gl->glBindFramebuffer(GL_DRAW_FRAMEBUFFER, defaultFramebufferObject());
    gl->glBlitFramebuffer(0, 0, pixels.width(), pixels.height(),
	    0, 0, pixels.width(), pixels.height(), GL_COLOR_BUFFER_BIT, GL_NEAREST);
    gl->glBindFramebuffer(GL_FRAMEBUFFER, defaultFramebufferObject());
}
#endif

} // namespace

extern "C" Q_DECL_EXPORT QgQuadView *
qged_obol_create(QWidget *parent, QgSession *session, bool software, QAction *select)
{
    if (!ged_obol_initialize(session->ged()))
	return nullptr;
    SoDB::ContextManager *provider = nullptr;
#ifdef BRLCAD_OPENGL
    if (!software && qtProvider().available())
	provider = &qtProvider();
#else
    Q_UNUSED(software);
#endif
    if (!provider)
	provider = bobol_headless_context_manager();
    if (!provider)
	return nullptr;
    return new QgQuadView(parent, session, [provider, select](QgSession *owner) {
	return new ObolCanvas(owner, provider, select);
    });
}
