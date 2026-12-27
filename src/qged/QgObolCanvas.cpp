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

#include <cmath>
#include <limits>

#include <QApplication>
#include <QKeyEvent>
#include <QMouseEvent>
#include <QPainter>
#include <QWheelEvent>

#include "bu/malloc.h"
#include "bvs/context.h"
#include "bvs/navigation.h"
#include "bvs/view.h"
#include "ged.h"
#include "ged/obol.h"
#include "qtcad/QgQuadView.h"
#include "qtcad/QgSession.h"
#include "BObol/BInit.h"
#include "BObol/BInput.h"
#include "BObol/BViewController.h"

namespace {

// BObolInputEvent uses zero-based button indices. Qt uses bit flags.
enum ButtonIndex { Left = 0, Middle = 1, Right = 2 };

unsigned int
modifiers(Qt::KeyboardModifiers keys)
{
    unsigned int flags = BOBOL_INPUT_MOD_NONE;
    if (keys & Qt::ShiftModifier)
	flags |= BOBOL_INPUT_MOD_SHIFT;
    if (keys & Qt::ControlModifier)
	flags |= BOBOL_INPUT_MOD_CONTROL;
    if (keys & Qt::AltModifier)
	flags |= BOBOL_INPUT_MOD_ALT;
    if (keys & Qt::MetaModifier)
	flags |= BOBOL_INPUT_MOD_META;
    return flags;
}

class ObolCanvas final : public QgViewCanvas {
    public:
	explicit ObolCanvas(QgSession *session) : gedp(session->ged())
	{
	    setAttribute(Qt::WA_OpaquePaintEvent);
	    input.setProfile(&BObolInputContext::defaultViewProfile());
	    input.setActionHandler([](void *owner, BObolInputAction action,
			const BObolInputEvent *event) {
		return static_cast<ObolCanvas *>(owner)->apply(action, *event);
	    }, this);
	    connect(session, &QgSession::db_replaced, this, [this]() {
		attached = false;
		attach();
		update();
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
		update();
	    }
	}

	QImage image() override
	{
	    auto *controller = attach();
	    if (!controller)
		return {};
	    auto *ctx = ged_obol_view_context(gedp, &scope);
	    if (!controller->syncCameraFromViewContext(ctx))
		return {};
	    const auto pixels = controller->getViewportRegion().getViewportSizePixels();
	    unsigned char *bufferData = nullptr;
	    // Qt needs top-down rows. RGBA also gives 32-bit aligned scanlines.
	    constexpr int flip = 1;
	    constexpr int alpha = 1;
	    if (controller->renderToImage(&bufferData, flip, alpha) != BRLCAD_OK || !bufferData)
		return {};
	    QImage frame(bufferData, pixels[0], pixels[1], QImage::Format_RGBA8888,
		[](void *buffer) { bu_free(buffer, "Obol viewport"); }, bufferData);
	    frame.setDevicePixelRatio(devicePixelRatioF());
	    return frame;
	}

    protected:
	void paintEvent(QPaintEvent *) override
	{
	    const QImage frame = image();
	    QPainter painter(this);
	    if (!frame.isNull()) {
		painter.drawImage(rect(), frame);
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
	    attach();
	}

	void keyPressEvent(QKeyEvent *event) override
	{
	    if (current && defaultKeys) {
		BObolInputEvent key;
		key.type = BOBOL_INPUT_KEY_PRESS;
		key.key = event->key();
		key.modifiers = modifiers(event->modifiers());
		if (input.dispatch(&key) > 0) {
		    cameraChanged();
		    return;
		}
	    }
	    QWidget::keyPressEvent(event);
	}

	void mousePressEvent(QMouseEvent *event) override
	{
	    if (!defaultMouse)
		return QWidget::mousePressEvent(event);
	    previous = press = position(event);
	    dragged = false;
	    // Let the quad widget select this view before the first drag.
	    event->ignore();
	}

	void mouseMoveEvent(QMouseEvent *event) override
	{
	    if (!current || !defaultMouse || !(event->buttons() & Qt::LeftButton))
		return QWidget::mouseMoveEvent(event);
	    const QPoint p = position(event);
	    dragged |= (p - press).manhattanLength() >= QApplication::startDragDistance() * devicePixelRatioF();
	    if (!dragged)
		return;
	    BObolInputEvent move;
	    move.type = BOBOL_INPUT_POINTER_MOTION;
	    move.button = Left;
	    move.dx = p.x() - previous.x();
	    move.dy = p.y() - previous.y();
	    move.modifiers = modifiers(event->modifiers());
	    previous = p;
	    if (input.dispatch(&move) > 0)
		cameraChanged();
	}

	void mouseReleaseEvent(QMouseEvent *event) override
	{
	    if (!current || !defaultMouse || dragged || event->buttons() != Qt::NoButton)
		return QWidget::mouseReleaseEvent(event);
	    BObolInputEvent release;
	    release.type = BOBOL_INPUT_POINTER_RELEASE;
	    switch (event->button()) {
		case Qt::LeftButton: release.button = Left; break;
		case Qt::MiddleButton: release.button = Middle; break;
		case Qt::RightButton: release.button = Right; break;
		default: return;
	    }
	    const QPoint p = position(event);
	    release.x = p.x();
	    release.y = p.y();
	    release.modifiers = modifiers(event->modifiers());
	    if (input.dispatch(&release) > 0)
		cameraChanged();
	}

	void wheelEvent(QWheelEvent *event) override
	{
	    if (!current || !defaultMouse || !event->angleDelta().y())
		return QWidget::wheelEvent(event);
	    BObolInputEvent wheel;
	    wheel.type = BOBOL_INPUT_WHEEL;
	    wheel.wheelDelta = event->angleDelta().y();
	    if (input.dispatch(&wheel) > 0)
		cameraChanged();
	}

    private:
	struct ged *gedp;
	BObolInputContext input;
	vect_t orientation = VINIT_ZERO;
	QPoint press;
	QPoint previous;
	bool dragged = false;
	bool attached = false;

	QPoint position(const QMouseEvent *event) const
	{
#if QT_VERSION < QT_VERSION_CHECK(6, 0, 0)
	    return (event->localPos() * devicePixelRatioF()).toPoint();
#else
	    return (event->position() * devicePixelRatioF()).toPoint();
#endif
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
		bvs_view_unit_conversion_set(view, gedp->dbip->dbi_local2base, gedp->dbip->dbi_base2local);
		bvs_view_aet_set(view, orientation);
		controller->setRenderContextManager(bobol_headless_context_manager());
		controller->setFrameRequestCallback([](void *owner, const char *) {
		    QMetaObject::invokeMethod(static_cast<ObolCanvas *>(owner), "update", Qt::QueuedConnection);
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

	void cameraChanged()
	{
	    update();
	    emit changed();
	}

	int apply(BObolInputAction action, const BObolInputEvent &event)
	{
	    auto *view = camera();
	    if (!view)
		return 0;
	    if (event.type == BOBOL_INPUT_KEY_PRESS)
		return bobol_input_view_orientation_apply(ged_obol_view_context(gedp, &scope), action);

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

} // namespace

extern "C" Q_DECL_EXPORT QgQuadView *
qged_obol_create(QWidget *parent, QgSession *session)
{
    if (!bobol_headless_context_manager() || !ged_obol_initialize(session->ged()))
	return nullptr;
    return new QgQuadView(parent, session, [](QgSession *owner) -> QgViewCanvas * {
	return new ObolCanvas(owner);
    });
}
