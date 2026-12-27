/*                      Q G V I E W . C P P
 * BRL-CAD
 *
 * Copyright (c) 2021-2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 *
 * This library is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public License
 * version 2.1 as published by the Free Software Foundation.
 *
 * This library is distributed in the hope that it will be useful, but
 * WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 * Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public
 * License along with this file; see the file named COPYING for more
 * information.
 */
/** @file QgView.cpp
 *
 * Wrapper widget that handles the various widget types which may
 * constitute a Qt based geometry view.
 *
 */

#include "common.h"

#include <algorithm>

#include "bg/polygon.h"
#include "bv.h"
#include "raytrace.h" // For finalize polygon sketch export functionality (TODO - need to move...)
#include "qtcad/QgView.h"
#include "qtcad/QgSignalFlags.h"

extern "C" {
#include "bu/malloc.h"
}


QgViewCanvas::QgViewCanvas()
{
    bv_init(&scope, nullptr);
    setFocusPolicy(Qt::WheelFocus);
}

QgViewCanvas::~QgViewCanvas()
{
    bv_free(&scope);
}

static void
install_canvas(QgView *view, QWidget *canvas)
{
    view->setSizePolicy(QSizePolicy::Expanding, QSizePolicy::Expanding);
    auto *layout = new QBoxLayout(QBoxLayout::LeftToRight, view);
    layout->setSpacing(0);
    layout->setContentsMargins(0, 0, 0, 0);
    constexpr int minimumSide = 50;
    canvas->setMinimumSize(minimumSide, minimumSide);
    canvas->setSizePolicy(QSizePolicy::Expanding, QSizePolicy::Expanding);
    layout->addWidget(canvas);
}

QgView::QgView(QWidget *parent, QgViewCanvas *canvas)
    : QWidget(parent), hosted(canvas)
{
    install_canvas(this, canvas);
    connect(canvas, &QgViewCanvas::changed, this, &QgView::do_view_changed);
}

QgView::QgView(QWidget *parent, QgViewType type, struct fb *fbp)
    : QWidget(parent)
{
#ifdef BRLCAD_OPENGL
    if (type != QgViewType::SW) {
	canvas_gl = new QgGL(this, fbp);
	install_canvas(this, canvas_gl);
	connect(canvas_gl, &QgGL::changed, this, &QgView::do_view_changed);
	connect(canvas_gl, &QgGL::init_done, this, &QgView::do_init_done);
	return;
    }
#else
    Q_UNUSED(type);
#endif
    canvas_sw = new QgSW(this, fbp);
    install_canvas(this, canvas_sw);
    connect(canvas_sw, &QgSW::changed, this, &QgView::do_view_changed);
    connect(canvas_sw, &QgSW::init_done, this, &QgView::do_init_done);
}

QgView::~QgView() = default;

QWidget *
QgView::canvasWidget() const
{
    if (hosted)
	return hosted;
#ifdef BRLCAD_OPENGL
    if (canvas_gl)
	return canvas_gl;
#endif
    return canvas_sw;
}

bool
QgView::isValid()
{
    if (hosted || canvas_sw)
	return true;

#ifdef BRLCAD_OPENGL
    if (canvas_gl)
	return canvas_gl->isValid();
#endif

    return false;
}

QgViewType
QgView::view_type() const
{
    if (hosted)
	return QgViewType::Hosted;
#ifdef BRLCAD_OPENGL
    if (canvas_gl)
	return QgViewType::GL;
#endif
    if (canvas_sw)
	return QgViewType::SW;

    return QgViewType::Auto;
}


void
QgView::save_image(int UNUSED(quad))
{
}

void
QgView::render_to_file(const QString &filename)
{
    if (hosted) {
	if (!hosted->image().save(filename))
	    bu_log("Could not save viewport image to %s\n", filename.toLocal8Bit().constData());
	return;
    }
    if (canvas_sw)
	canvas_sw->render_to_file(filename);
}

void
QgView::get_viewport_image(QImage &img)
{
    if (hosted) {
	img = hosted->image();
	return;
    }
    if (canvas_sw)
	canvas_sw->get_viewport_image(img);
    else
	img = QImage();
}

void
QgView::do_view_changed()
{
    QTCAD_SLOT("QgView::do_view_changed", 1);
    emit changed(this);
}

void
QgView::need_update(QgViewUpdateFlags)
{
    if (hosted) {
	hosted->requestUpdate();
	return;
    }
    bv_log(4, "QgView::need_update");
    QTCAD_SLOT("QgView::need_update", 1);
#ifdef BRLCAD_OPENGL
    if (canvas_gl) {
	canvas_gl->need_update();
	return;
    }
#endif
    if (canvas_sw) {
	canvas_sw->need_update();
	return;
    }
}

struct bview *
QgView::view()
{
    if (hosted)
	return &hosted->scope;
#ifdef BRLCAD_OPENGL
    if (canvas_gl)
	return canvas_gl->v;
#endif
    if (canvas_sw)
	return canvas_sw->v;

    return NULL;
}

struct dm *
QgView::dmp()
{
#ifdef BRLCAD_OPENGL
    if (canvas_gl)
	return canvas_gl->dmp;
#endif
    if (canvas_sw)
	return canvas_sw->dmp;

    return NULL;
}

struct fb *
QgView::ifp()
{
#ifdef BRLCAD_OPENGL
    if (canvas_gl)
	return canvas_gl->ifp;
#endif
    if (canvas_sw)
	return canvas_sw->ifp;

    return NULL;
}

void
QgView::set_view(struct bview *nv)
{
#ifdef BRLCAD_OPENGL
    if (canvas_gl) {
	canvas_gl->v = nv;
	if (canvas_gl->dmp && canvas_gl->v) {
	    canvas_gl->v->dmp = canvas_gl->dmp;
	    struct dm *dmp = (struct dm *)canvas_gl->dmp;
	    dm_configure_win(dmp, 0);
	    canvas_gl->v->gv_width = canvas_gl->width();
	    canvas_gl->v->gv_height = canvas_gl->height();
	}
    }
#endif
    if (canvas_sw) {
	canvas_sw->v = nv;
    	if (canvas_sw->dmp && canvas_sw->v) {
	    canvas_sw->v->dmp = canvas_sw->dmp;
	    struct dm *dmp = (struct dm *)canvas_sw->dmp;
	    dm_configure_win(dmp, 0);
	    canvas_sw->v->gv_width = dm_get_width(dmp);
	    canvas_sw->v->gv_height = dm_get_height(dmp);
	}
    }
}

void
QgView::stash_hashes()
{
    if (hosted) {
	hostedRevision = hosted->frameRevision();
	return;
    }
#ifdef BRLCAD_OPENGL
    if (canvas_gl) {
	canvas_gl->stash_hashes();
    }
#endif
    if (canvas_sw) {
	canvas_sw->stash_hashes();
    }
}

bool
QgView::diff_hashes()
{
    if (hosted)
	return hostedRevision != hosted->frameRevision();
#ifdef BRLCAD_OPENGL
    if (canvas_gl) {
	return canvas_gl->diff_hashes();
    }
#endif
    if (canvas_sw) {
	return canvas_sw->diff_hashes();
    }

    return false;
}

void
QgView::aet(double a, double e, double t)
{
    if (hosted) {
	hosted->aet(a, e, t);
	return;
    }
#ifdef BRLCAD_OPENGL
    if (canvas_gl) {
	canvas_gl->aet(a, e, t);
    }
#endif
    if (canvas_sw) {
	canvas_sw->aet(a, e, t);
    }
}

void
QgView::set_current(int i)
{
    if (hosted) {
	hosted->current = i;
	return;
    }
#ifdef BRLCAD_OPENGL
    if (canvas_gl) {
	canvas_gl->current = i;
    }
#endif
    if (canvas_sw) {
	canvas_sw->current = i;
    }
}

int
QgView::current()
{
    if (hosted)
	return hosted->current;
#ifdef BRLCAD_OPENGL
    if (canvas_gl) {
	return canvas_gl->current;
    }
#endif
    if (canvas_sw) {
	return canvas_sw->current;
    }

    return 0;
}

void
QgView::add_event_filter(QObject *o)
{
    if (!o)
	return;

    curr_event_filter = o;
    if (std::find(filters.begin(), filters.end(), o) == filters.end())
	filters.push_back(o);
    canvasWidget()->installEventFilter(o);
}

void
QgView::clear_event_filter(QObject *o)
{
    if (o) {
	canvasWidget()->removeEventFilter(o);
	auto it = std::find(filters.begin(), filters.end(), o);
	if (it != filters.end())
	    filters.erase(it);
    } else {
	for (auto *filter : filters)
	    canvasWidget()->removeEventFilter(filter);
	filters.clear();
    }
    if (!o || curr_event_filter == o)
	curr_event_filter = nullptr;
}

void
QgView::set_draw_custom(void (*draw_custom)(struct bview *, void *), void *draw_udata)
{

#ifdef BRLCAD_OPENGL
    if (canvas_gl) {
	canvas_gl->draw_custom = draw_custom;
	canvas_gl->draw_udata = draw_udata;
	return;
    }
#endif
    if (canvas_sw) {
	canvas_sw->draw_custom = draw_custom;
	canvas_sw->draw_udata = draw_udata;
	return;
    }
}

void
QgView::enableDefaultKeyBindings()
{
    if (hosted) {
	hosted->defaultKeys = true;
	return;
    }
#ifdef BRLCAD_OPENGL
    if (canvas_gl) {
	canvas_gl->enableDefaultKeyBindings();
	return;
    }
#endif
    if (canvas_sw) {
	canvas_sw->enableDefaultKeyBindings();
	return;
    }
}

void
QgView::disableDefaultKeyBindings()
{
    if (hosted) {
	hosted->defaultKeys = false;
	return;
    }
#ifdef BRLCAD_OPENGL
    if (canvas_gl) {
	canvas_gl->disableDefaultKeyBindings();
	return;
    }
#endif
    if (canvas_sw) {
	canvas_sw->disableDefaultKeyBindings();
	return;
    }
}

void
QgView::enableDefaultMouseBindings()
{
    if (hosted) {
	hosted->defaultMouse = true;
	return;
    }
#ifdef BRLCAD_OPENGL
    if (canvas_gl) {
	canvas_gl->enableDefaultMouseBindings();
	return;
    }
#endif
    if (canvas_sw) {
	canvas_sw->enableDefaultMouseBindings();
	return;
    }


}

void
QgView::disableDefaultMouseBindings()
{
    if (hosted) {
	hosted->defaultMouse = false;
	return;
    }
#ifdef BRLCAD_OPENGL
    if (canvas_gl) {
	canvas_gl->disableDefaultMouseBindings();
	return;
    }
#endif
    if (canvas_sw) {
	canvas_sw->disableDefaultMouseBindings();
	return;
    }
}


void
QgView::set_lmouse_move_default(int mm)
{
    if (hosted) {
	hosted->mouseMode = mm;
	return;
    }
    QTCAD_SLOT("QgView::set_lmouse_move_default", 1);

#ifdef BRLCAD_OPENGL
    if (canvas_gl) {
	canvas_gl->set_lmouse_move_default(mm);
	return;
    }
#endif
    if (canvas_sw) {
	canvas_sw->set_lmouse_move_default(mm);
	return;
    }
}


void
QgView::do_init_done()
{
    QTCAD_SLOT("QgView::do_init_done", 1);
    emit init_done();
}

// Local Variables:
// tab-width: 8
// mode: C++
// c-basic-offset: 4
// indent-tabs-mode: t
// c-file-style: "stroustrup"
// End:
// ex: shiftwidth=4 tabstop=8
