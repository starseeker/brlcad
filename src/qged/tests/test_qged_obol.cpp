/*               T E S T _ Q G E D _ O B O L . C P P
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 *
 * This library is free software; you can redistribute it and/or modify it
 * under the terms of the GNU Lesser General Public License version 2.1.
 */
/** @file test_qged_obol.cpp */

#include "common.h"

#include <cstdio>

#include <QMouseEvent>
#include <QRubberBand>
#include <QTest>
#include <QWheelEvent>
#ifdef BRLCAD_OPENGL
#  include <QOpenGLWidget>
#endif

#include "bu/app.h"
#include "bu/file.h"
#include "BObol/BInit.h"
#include "BObol/BViewController.h"
#include "bvs/context.h"
#include "bvs/view.h"
#include "ged/obol.h"
#include "ged/scene.h"
#include "wdb.h"
#include "QgEdApp.h"
#include "QgEdMainWindow.h"

#define CHECK(condition) do { \
    if (!(condition)) { \
	bu_log("FAIL at line %d: %s\n", __LINE__, #condition); \
	return false; \
    } \
} while (0)

static bool
has_visible_content(QgView *display)
{
    QImage frame;
    display->get_viewport_image(frame);
    if (frame.isNull())
	return false;
    const QRgb background = frame.pixel(0, 0);
    for (int y = 0; y < frame.height(); ++y)
	for (int x = 0; x < frame.width(); ++x)
	    if (frame.pixel(x, y) != background)
		return true;
    return false;
}

static bool
check_navigation(QgView *display, struct bvs_view *view)
{
    auto *canvas = display->findChild<QgViewCanvas *>();
    CHECK(canvas);
    const QPoint start = canvas->rect().center();
    const QPoint end = start + QPoint(2 * QApplication::startDragDistance(), 0);
    const QPoint global = canvas->mapToGlobal(end);

    auto drag = [&](Qt::KeyboardModifiers modifiers) {
	QTest::mousePress(canvas, Qt::LeftButton, modifiers, start);
	QMouseEvent move(QEvent::MouseMove, end, global, Qt::NoButton, Qt::LeftButton, modifiers);
	QApplication::sendEvent(canvas, &move);
	QTest::mouseRelease(canvas, Qt::LeftButton, modifiers, end);
    };

    const auto initial = bvs_view_frame_revision_get(view);
    display->disableDefaultKeyBindings();
    display->disableDefaultMouseBindings();
    QTest::keyClick(canvas, Qt::Key_F);
    drag(Qt::ControlModifier);
    display->enableDefaultKeyBindings();
    display->enableDefaultMouseBindings();
    CHECK(bvs_view_frame_revision_get(view) == initial);

    // A release far from the press must not turn a missed drag into a zoom.
    QTest::mousePress(canvas, Qt::LeftButton, Qt::NoModifier, start);
    QTest::mouseRelease(canvas, Qt::LeftButton, Qt::NoModifier, end);
    const double scale = bvs_view_scale_get(view);
    CHECK(bvs_view_frame_revision_get(view) == initial);
    vect_t before, after;
    CHECK(bvs_view_aet_get(before, view));
    drag(Qt::ControlModifier);
    CHECK(bvs_view_aet_get(after, view) && !VNEAR_EQUAL(before, after, VUNITIZE_TOL));
    CHECK(EQUAL(bvs_view_scale_get(view), scale));
    CHECK(bvs_view_center_get(before, view));
    drag(Qt::ShiftModifier);
    CHECK(bvs_view_center_get(after, view) && !VNEAR_EQUAL(before, after, VUNITIZE_TOL));
    CHECK(EQUAL(bvs_view_scale_get(view), scale));
    drag(Qt::ControlModifier | Qt::ShiftModifier);
    CHECK(!EQUAL(bvs_view_scale_get(view), scale));

    auto scroll = [&](int detents) {
	const QPoint delta(0, detents * QWheelEvent::DefaultDeltasPerStep);
	QWheelEvent wheel(end, global, QPoint(), delta, Qt::NoButton, Qt::NoModifier,
		Qt::NoScrollPhase, false);
	QApplication::sendEvent(canvas, &wheel);
    };
    const double beforeWheel = bvs_view_scale_get(view);
    scroll(1);
    CHECK(bvs_view_scale_get(view) < beforeWheel);
    scroll(-1);
    CHECK(NEAR_EQUAL(bvs_view_scale_get(view), beforeWheel, VUNITIZE_TOL));

    const QPoint pixel = (end * canvas->devicePixelRatioF());
    CHECK(bvs_view_screen_to_model(before, view, pixel.x(), pixel.y()));
    QTest::mouseClick(canvas, Qt::MiddleButton, Qt::NoModifier, end);
    CHECK(bvs_view_center_get(after, view) && VNEAR_EQUAL(before, after, VUNITIZE_TOL));
    return true;
}

static bool
check_selection(QgEdApp &app, QgView *display)
{
    auto *canvas = display->findChild<QgViewCanvas *>();
    auto *mode = app.w->findChild<QAction *>("qged_select_objects");
    CHECK(canvas && mode && !mode->isChecked());
    auto *gedp = app.mdl->ged();
    auto *controller = ged_obol_view_controller(gedp, nullptr);
    const auto revision = ged_scene_revision(gedp);
    const auto *view = bvs_context_view(ged_obol_view_context(gedp, nullptr));
    const double scale = view->scale;
    const QPoint center = canvas->rect().center();
    QImage original, selected, cleared;
    display->get_viewport_image(original);
    mode->trigger();
    CHECK(mode->isChecked());
    const auto presented = controller->getPresentedFrameSerial();
    QTest::mouseClick(canvas, Qt::LeftButton, Qt::NoModifier, center);
    CHECK(app.mdl->selectionCount() == 1);
    CHECK(QTest::qWaitFor([&]() { return controller->getPresentedFrameSerial() > presented; }));
    display->get_viewport_image(selected);
    CHECK(selected != original);
    QTest::mouseClick(canvas, Qt::LeftButton, Qt::ShiftModifier, center);
    CHECK(app.mdl->selectionCount() == 0);
    display->get_viewport_image(cleared);
    CHECK(cleared == original);

    const auto box = canvas->rect().adjusted(1, 1, -1, -1);
    QTest::mousePress(canvas, Qt::LeftButton, Qt::ControlModifier, box.bottomRight());
    const auto end = box.topLeft();
    QMouseEvent move(QEvent::MouseMove, end, canvas->mapToGlobal(end),
	    Qt::NoButton, Qt::LeftButton, Qt::ControlModifier);
    QApplication::sendEvent(canvas, &move);
    auto *band = canvas->findChild<QRubberBand *>();
    CHECK(band && band->isVisible());
    QTest::mouseRelease(canvas, Qt::LeftButton, Qt::ControlModifier, end);
    CHECK(!band->isVisible() && app.mdl->selectionCount() == 1);
    CHECK(EQUAL(view->scale, scale));
    QTest::keyClick(canvas, Qt::Key_Escape);
    CHECK(!mode->isChecked());

    const char *clear[] = {"select", "clear"};
    CHECK(app.run_cmd(nullptr, 2, clear) == BRLCAD_OK);
    display->get_viewport_image(cleared);
    CHECK(cleared == original);
    const char *add[] = {"select", "add", "ball.s"};
    CHECK(app.run_cmd(nullptr, 3, add) == BRLCAD_OK);
    display->get_viewport_image(cleared);
    CHECK(cleared == selected);
    app.mdl->selectionClear();
    app.mdl->selectionCommit();
    display->get_viewport_image(cleared);
    CHECK(cleared == original && ged_scene_revision(gedp) == revision);
    return true;
}

static bool
exercise(QgEdApp &app, const char *path, bool expectGL)
{
    auto *window = app.w;
    auto *gedp = app.mdl->ged();
    auto *display = window->CurrentDisplay();
    auto *quad = window->findChild<QgQuadView *>();
    CHECK(quad && display && display->view_type() == QgViewType::Hosted);
    CHECK(!display->dmp() && !display->ifp());
    CHECK(!window->findChild<QDockWidget *>("View_Controls"));
    CHECK(!window->findChild<QDockWidget *>("Object_Editing"));
    CHECK(!gedp->dbip && !ged_obol_view_controller(gedp, nullptr));
    const char *open[] = {"opendb", path};
    CHECK(app.run_cmd(nullptr, 2, open) == BRLCAD_OK);
    auto *controller = ged_obol_view_controller(gedp, nullptr);
    CHECK(controller && controller->getRenderContextManager());
    CHECK((controller->getRenderContextManager() != bobol_headless_context_manager()) == expectGL);
#ifdef BRLCAD_OPENGL
    auto *surface = display->findChild<QOpenGLWidget *>();
    CHECK(expectGL ? surface && surface->isValid() : !surface);
#endif
    auto *canvas = display->findChild<QgViewCanvas *>();
    CHECK(canvas);
    // Isolate overlays on an empty scene, then keep the geometry checks
    // independent of the default parameter display.
    CHECK(has_visible_content(display));
    const char *cm[] = {"units", "cm"};
    const char *mm[] = {"units", "mm"};
    auto *view = bvs_context_view(ged_obol_view_context(gedp, nullptr));
    CHECK(view);
    const auto size = view->size;
    QImage original, converted;
    display->get_viewport_image(original);
    const auto presented = controller->getPresentedFrameSerial();
    CHECK(app.run_cmd(nullptr, 2, cm) == BRLCAD_OK);
    CHECK(QTest::qWaitFor([&]() { return controller->getPresentedFrameSerial() > presented; }));
    display->get_viewport_image(converted);
    CHECK(original != converted && EQUAL(view->local2base, 10.0) && EQUAL(view->size, size));
    CHECK(app.run_cmd(nullptr, 2, mm) == BRLCAD_OK);

    const char *hide[] = {"view", "faceplate", "params", "0"};
    CHECK(app.run_cmd(nullptr, 4, hide) == BRLCAD_OK && !has_visible_content(display));
    for (auto key : {Qt::Key_V, Qt::Key_M, Qt::Key_A}) {
	QTest::keyClick(canvas, key);
	CHECK(has_visible_content(display));
	QTest::keyClick(canvas, key);
	CHECK(!has_visible_content(display));
    }

    const char *draw[] = {"draw", "ball.s"};
    CHECK(app.run_cmd(nullptr, 2, draw) == BRLCAD_OK);
    // Verify that a callback delivers the frame before a screenshot can
    // cause a synchronous render and mask a missing update.
    CHECK(QTest::qWaitFor([controller]() { return !controller->isRenderRequested(); }));
    CHECK(has_visible_content(display));
    CHECK(BU_PTBL_LEN(bv_view_objs(display->view(), BV_DB_OBJS)) == 0);

    CHECK(check_selection(app, display));
    QImage first, replay;
    display->get_viewport_image(first);
    const auto serial = controller->renderRequestSerialGet();
    display->get_viewport_image(replay);
    CHECK(first == replay && serial == controller->renderRequestSerialGet());
    CHECK(first.size() == canvas->size() * canvas->devicePixelRatioF());
    CHECK(EQUAL(first.devicePixelRatio(), canvas->devicePixelRatioF()));
    window->resize(window->size() + QSize(80, 40));
    app.processEvents();
    display->get_viewport_image(replay);
    CHECK(replay.size() != first.size() && replay.size() == canvas->size() * canvas->devicePixelRatioF());
    CHECK(has_visible_content(display));

    point_t center;
    CHECK(bvs_view_center_get(center, view) && EQUAL(center[X], 100.0));
    const auto revision = bvs_view_frame_revision_get(view);
    QTest::keyClick(canvas, Qt::Key_F);
    CHECK(bvs_view_frame_revision_get(view) > revision);
    const char *fit[] = {"autoview"};
    CHECK(app.run_cmd(nullptr, 1, fit) == BRLCAD_OK);
    const auto scale = bvs_view_scale_get(view);
    QTest::mouseClick(canvas, Qt::RightButton);
    CHECK(bvs_view_scale_get(view) < scale);

    CHECK(app.run_cmd(nullptr, 1, fit) == BRLCAD_OK && EQUAL(bvs_view_scale_get(view), scale));

    const char *zoom[] = {"zoom", "2"};
    CHECK(app.run_cmd(nullptr, 2, zoom) == BRLCAD_OK);
    CHECK(EQUAL(bvs_view_scale_get(view), 0.5 * scale));
    const char *away[] = {"center", "0", "0", "0"};
    CHECK(app.run_cmd(nullptr, 4, away) == BRLCAD_OK && !has_visible_content(display));
    const char *target[] = {"center", "ball.s"};
    CHECK(app.run_cmd(nullptr, 2, target) == BRLCAD_OK && has_visible_content(display));
    CHECK(app.run_cmd(nullptr, 1, fit) == BRLCAD_OK);

    window->QuadDisplay();
    app.processEvents();
    CHECK(quad->findChildren<QgViewCanvas *>().size() == 4);
    auto *peer = quad->get(QgQuadrantId::LowerLeft);
    CHECK(peer && peer != display);
    for (auto *quadrant : quad->findChildren<QgView *>()) {
	auto *ctx = ged_obol_view_context(gedp, quadrant->view());
	CHECK(ctx && bvs_view_center_get(center, bvs_context_view(ctx)) && EQUAL(center[X], 100.0));
	if (quadrant != display) {
	    const char *name = bu_vls_cstr(&quadrant->view()->gv_name);
	    CHECK(BU_STR_EQUAL(bvs_view_name_get(bvs_context_view(ctx)), name));
	    CHECK(bvs_context_view(ctx)->params.draw && !view->params.draw);
	    const char *hide_peer[] = {"view", "-V", name, "faceplate", "params", "0"};
	    CHECK(app.run_cmd(nullptr, 6, hide_peer) == BRLCAD_OK);
	    CHECK(!bvs_context_view(ctx)->params.draw && gedp->ged_gvp == display->view());
	}
	CHECK(has_visible_content(quadrant));
    }
    auto *peerView = bvs_context_view(ged_obol_view_context(gedp, peer->view()));
    const auto initial = bvs_view_frame_revision_get(view);
    const char *name = bu_vls_cstr(&peer->view()->gv_name);
    const char *orient[] = {"view", "-V", name, "ae", "35", "25", "5"};
    CHECK(app.run_cmd(nullptr, 7, orient) == BRLCAD_OK);
    vect_t angles;
    const vect_t expected = {35.0, 25.0, 5.0};
    CHECK(bvs_view_aet_get(angles, peerView) && VNEAR_EQUAL(angles, expected, VUNITIZE_TOL));
    CHECK(gedp->ged_gvp == display->view() && bvs_view_frame_revision_get(view) == initial);
    auto *peerCanvas = peer->findChild<QgViewCanvas *>();
    CHECK(peerCanvas);
    // The mode follows the user across quadrants. A first click must
    // activate the peer and use its camera without zooming either view.
    QTest::keyClick(canvas, Qt::Key_S);
    const auto beforePick = peerView->scale;
    QImage beforeSelection, afterSelection;
    display->get_viewport_image(beforeSelection);
    QTest::mouseClick(peerCanvas, Qt::LeftButton);
    CHECK(window->CurrentDisplay() == peer && gedp->ged_gvp == peer->view());
    CHECK(app.mdl->selectionCount() == 1 && EQUAL(peerView->scale, beforePick));
    display->get_viewport_image(afterSelection);
    CHECK(beforeSelection != afterSelection);
    QTest::mouseClick(peerCanvas, Qt::LeftButton, Qt::ShiftModifier);
    CHECK(app.mdl->selectionCount() == 0);
    QTest::keyClick(peerCanvas, Qt::Key_Escape);
    CHECK(bvs_context_view(ged_obol_view_context(gedp, nullptr)) == peerView);
    CHECK(check_navigation(peer, peerView));
    const auto peerScale = bvs_view_scale_get(peerView);
    CHECK(app.run_cmd(nullptr, 2, zoom) == BRLCAD_OK);
    CHECK(EQUAL(bvs_view_scale_get(peerView), 0.5 * peerScale));
    CHECK(bvs_view_frame_revision_get(view) == initial);
    window->SingleDisplay();
    app.processEvents();
    CHECK(window->CurrentDisplay() == display && gedp->ged_gvp == display->view());
    CHECK(quad->findChildren<QgViewCanvas *>().size() == 1);

    const char *zap[] = {"zap"};
    CHECK(app.run_cmd(nullptr, 1, zap) == BRLCAD_OK);
    CHECK(!has_visible_content(display));
    CHECK(app.mdl->draw("ball.s") == BRLCAD_OK && has_visible_content(display));
    const char *close[] = {"closedb"};
    CHECK(app.run_cmd(nullptr, 1, close) == BRLCAD_OK);
    app.processEvents();
    CHECK(!ged_obol_view_controller(gedp, nullptr) && !has_visible_content(display));
    CHECK(app.run_cmd(nullptr, 2, open) == BRLCAD_OK);
    CHECK(has_visible_content(display));
    CHECK(app.run_cmd(nullptr, 4, hide) == BRLCAD_OK && !has_visible_content(display));
    CHECK(app.run_cmd(nullptr, 2, draw) == BRLCAD_OK && has_visible_content(display));
    return true;
}

int
main(int argc, char **argv)
{
    bu_setprogname(argv[0]);
    char path[MAXPATHLEN] = {};
    FILE *temp = bu_temp_file(path, MAXPATHLEN);
    if (!temp)
	return 1;
    std::fclose(temp);
    auto *writer = wdb_fopen(path);
    bool ok = false;
    if (writer) {
	// A distant sphere is invisible in a fresh viewport without autoview.
	point_t center = {100.0, 200.0, 300.0};
	ok = mk_sph(writer, "ball.s", center, 1.0) == 0;
	db_close(writer->dbip);
    }
    if (ok) {
	const bool expectGL = argc == 2 && BU_STR_EQUAL(argv[1], "--gl");
	const bool software = argc == 2 && BU_STR_EQUAL(argv[1], "--swrast");
	QgEdApp app(argc, argv, nullptr, QgViewType::Hosted, 0, software);
	ok = exercise(app, path, expectGL);
    }
    bu_file_delete(path);
    return ok ? 0 : 1;
}
