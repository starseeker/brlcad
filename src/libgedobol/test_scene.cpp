/*                   T E S T _ S C E N E . C P P
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 *
 * This library is free software; you can redistribute it and/or modify it
 * under the terms of the GNU Lesser General Public License version 2.1.
 */
/** @file test_scene.cpp */

#include "common.h"

#include <algorithm>
#include <cstdio>
#include <cstring>
#include <initializer_list>
#include <string>
#include <vector>

#include "bu/app.h"
#include "bu/file.h"
#include "bu/malloc.h"
#include "bvs/context.h"
#include "bvs/view.h"
#include "ged.h"
#include "ged/db_index.h"
#include "ged/event.h"
#include "ged/obol.h"
#include "ged/scene.h"
#include "ged/selection.h"
#include "wdb.h"
#include "BObol/BDatabaseSource.h"
#include "BObol/BInit.h"
#include "BObol/BSceneController.h"
#include "BObol/BViewController.h"
#include "BObol/BViewStore.h"

#define CHECK(condition) do { \
    if (!(condition)) { \
	bu_log("FAIL at line %d: %s\n", __LINE__, #condition); \
	return false; \
    } \
} while (0)

static constexpr const char *quoted_object = "part's copy.s";

static bool
fixture(const char *path)
{
    auto *writer = wdb_fopen(path);
    if (!writer)
	return false;
    point_t left = {2, 0, 0};
    point_t right = {6, 0, 0};
    struct wmember members;
    BU_LIST_INIT(&members.l);
    const bool ok = !mk_sph(writer, "left.s", left, 1.0) &&
	!mk_sph(writer, "right.s", right, 1.0) &&
	!mk_sph(writer, quoted_object, left, 1.0) &&
	mk_addmember("left.s", &members.l, nullptr, WMOP_UNION) &&
	mk_addmember("right.s", &members.l, nullptr, WMOP_UNION) &&
	!mk_lcomb(writer, "pair.g", &members, 0, nullptr, nullptr, nullptr, 0);
    db_close(writer->dbip);
    return ok;
}

static bool
check_frame(BObolViewController &controller, bool expect_geometry)
{
    auto *provider = bobol_headless_context_manager();
    if (!provider) {
	bu_log("No headless provider available for frame verification\n");
	return true;
    }
    const SbColor black(0.0f, 0.0f, 0.0f);
    unsigned char *pixels = nullptr;
    CHECK(controller.renderToImage(&pixels, 0, 0, &black, provider) == BRLCAD_OK && pixels);
    const auto size = controller.getViewportRegion().getViewportSizePixels();
    constexpr size_t rgb_channels = 3;
    const bool visible = std::any_of(pixels, pixels + rgb_channels * size[0] * size[1],
	    [](unsigned char value) { return value != 0; });
    bu_free(pixels, "Obol test frame");
    CHECK(visible == expect_geometry);
    return true;
}

static bool
run(struct ged *session, std::initializer_list<const char *> args)
{
    std::vector<const char *> argv(args);
    argv.push_back(nullptr);
    if (ged_exec(session, static_cast<int>(args.size()), argv.data()) == BRLCAD_OK)
	return true;
    bu_log("%s failed: %s\n", argv.front(), bu_vls_cstr(session->ged_result_str));
    return false;
}

static bool
occurrence_selected(SoBRLDatabaseSource *source, const char *path, bool expected)
{
    BObolCompactInstanceHandle handle;
    BObolCompactInstanceSummary summary;
    CHECK(source && source->getCompactInstanceForPath(path, FALSE, TRUE, handle, summary));
    CHECK(bool(summary.selected) == expected);
    return true;
}

static bool
check_selection(struct ged *gedp, BObolViewController *controller, BObolViewController *peer)
{
    auto *source = controller->getSceneController()->findDatabaseSource("pair.g");
    const auto revision = ged_scene_revision(gedp);
    // Pending camera requests would coalesce with the selection repaint.
    controller->clearRenderRequest();
    peer->clearRenderRequest();
    const auto before = controller->getRenderRequestSerial();
    const auto other = peer->getRenderRequestSerial();
    const char *left = "pair.g/left.s";
    const char *right = "pair.g/right.s";
    CHECK(ged_selection_batch_begin(gedp));
    CHECK(ged_selection_select_path(gedp, nullptr, left, 0));
    CHECK(occurrence_selected(source, left, false));
    CHECK(ged_selection_batch_end(gedp));
    CHECK(occurrence_selected(source, left, true));
    CHECK(occurrence_selected(source, right, false));
    CHECK(controller->getRenderRequestSerial() > before && peer->getRenderRequestSerial() > other);

    const char *invalid[] = {right, "missing.s"};
    CHECK(!ged_selection_replace_paths(gedp, nullptr, invalid, 2, 0));
    CHECK(occurrence_selected(source, left, true) && occurrence_selected(source, right, false));
    CHECK(ged_selection_replace_paths(gedp, nullptr, &right, 1, 0));
    CHECK(occurrence_selected(source, left, false) && occurrence_selected(source, right, true));
    CHECK(ged_selection_select_path(gedp, "saved", right, 0));
    CHECK(run(gedp, {"select", "clear"}));
    CHECK(occurrence_selected(source, right, true));
    CHECK(ged_selection_clear(gedp, "saved"));
    CHECK(occurrence_selected(source, right, false));

    CHECK(run(gedp, {"select", "add", "pair.g"}));
    CHECK(occurrence_selected(source, left, true) && occurrence_selected(source, right, true));
    CHECK(ged_scene_revision(gedp) == revision);
    return true;
}

static bool
check_picks(struct ged *gedp)
{
    CHECK(run(gedp, {"draw", "pair.g"}));
    CHECK(run(gedp, {"ae", "0", "90"}));
    CHECK(run(gedp, {"autoview"}));
    auto *view = bvs_context_view(ged_obol_view_context(gedp, nullptr));
    auto *controller = ged_obol_view_controller(gedp, nullptr);
    const int last = view->width - 1;
    const int mid = view->height / 2;
    const auto caches = controller->getRtPickCacheCount();
    std::vector<std::string> hits;
    auto collect = [](const char *path, void *data) {
	static_cast<std::vector<std::string> *>(data)->emplace_back(path);
	return 1;
    };
    CHECK(ged_obol_view_pick(gedp, nullptr, last, last, 0, 0, collect, &hits) == 2);
    CHECK(hits[0] == "pair.g/left.s" && hits[1] == "pair.g/right.s");
    CHECK(ged_obol_view_pick(gedp, nullptr, -1, mid, 0, mid, nullptr, nullptr) < 0);
    CHECK(ged_obol_view_pick(gedp, nullptr, mid, mid, mid, mid, nullptr, nullptr) == 0);
    CHECK(run(gedp, {"center", "left.s"}));
    hits.clear();
    CHECK(ged_obol_view_pick(gedp, nullptr, mid, mid, mid, mid, collect, &hits) == 1);
    CHECK(hits.front() == "pair.g/left.s");
    CHECK(controller->getRtPickCacheCount() == caches);
    CHECK(run(gedp, {"zap"}));
    return true;
}

static bool
check_faceplate(struct ged *gedp, struct ged *classic)
{
    auto *scope = gedp->ged_gvp;
    auto *v = bvs_context_view(ged_obol_view_context(gedp, nullptr));
    auto *controller = ged_obol_view_controller(gedp, scope);
    const auto revision = ged_scene_revision(gedp);
    const auto original = scope->gv_s->gv_view_params.draw_size;
    CHECK(v && controller && v->params.draw);
    CHECK(ged_obol_view_sync(gedp, nullptr));
    auto &features = controller->features();
    CHECK(features.exists("_faceplate/params", BOBOL_FEATURE_SCOPE_LOCAL));
    CHECK(!features.exists("_faceplate/params", BOBOL_FEATURE_SCOPE_SHARED));
    CHECK(check_frame(*controller, true));

    for (auto *session : {classic, gedp}) {
	CHECK(run(session, {"view", "faceplate", "params", "size", "1"}));
	CHECK(run(session, {"view", "faceplate", "params", "size", "0"}));
	CHECK(run(session, {"view", "faceplate", "params", "size"}));
	CHECK(BU_STR_EQUAL(bu_vls_cstr(session->ged_result_str), "0"));
	CHECK(run(session, {"view", "faceplate", "center_dot", "color", "128/64/32"}));
	CHECK(run(session, {"view", "faceplate", "model_axes", "tick_interval", "1"}));
	CHECK(run(session, {"view", "faceplate", "grid", "res_h", "2"}));
    }
    CHECK(!v->params.draw_size && scope->gv_s->gv_view_params.draw_size == original);
    CHECK(v->center_dot.gos_line_color[X] == 128 && EQUAL(v->grid.res_h, 2.0));
    CHECK(EQUAL(v->model_axes.tick_interval, 1.0));
    CHECK(run(gedp, {"view", "faceplate", "params", "0"}));
    CHECK(ged_obol_view_sync(gedp, scope));
    CHECK(!features.exists("_faceplate/params") && check_frame(*controller, false));

    const auto serial = controller->renderRequestSerialGet();
    const auto frame = v->frame_revision;
    CHECK(run(gedp, {"view", "faceplate", "params", "0"}));
    const char *invalid[] = {"view", "faceplate", "params", "font_size", "bad"};
    CHECK(ged_exec(gedp, 5, invalid) == BRLCAD_ERROR);
    CHECK(ged_obol_view_sync(gedp, nullptr));
    CHECK(frame == v->frame_revision && serial == controller->renderRequestSerialGet());

    CHECK(run(gedp, {"view", "rect", "canvas", "800", "600"}));
    CHECK(run(gedp, {"view", "rect", "pos", "50", "100"}));
    CHECK(run(gedp, {"view", "rect", "dim", "400", "300"}));
    CHECK(run(gedp, {"view", "rect", "draw", "1"}));
    CHECK(ged_obol_view_sync(gedp, nullptr));
    CHECK(features.exists("_faceplate/interactive_rect") && check_frame(*controller, true));
    CHECK(run(gedp, {"view", "rect", "clear"}));
    const char *overlays[] = {"center_dot", "scale", "view_axes", "model_axes", "grid"};
    for (const auto *name : overlays)
	CHECK(run(gedp, {"view", "faceplate", name, "1"}));
    CHECK(ged_obol_view_sync(gedp, scope));
    CHECK(features.exists("_faceplate/center_dot") && features.exists("_faceplate/scale_labels"));
    CHECK(features.exists("_faceplate/view_axes/labels") && features.exists("_faceplate/model_axes/lines/x"));
    CHECK(features.exists("_faceplate/grid"));
    CHECK(!features.exists("_faceplate/interactive_rect"));
    CHECK(check_frame(*controller, true));
    for (const auto *name : overlays)
	CHECK(run(gedp, {"view", "faceplate", name, "0"}));
    CHECK(ged_obol_view_sync(gedp, scope) && check_frame(*controller, false));
    CHECK(ged_scene_revision(gedp) == revision);
    return true;
}

static bool
check_cameras(struct ged *gedp, struct ged *classic)
{
    auto *scope = gedp->ged_gvp;
    auto *camera = bvs_context_view(ged_obol_view_context(gedp, scope));
    const auto revision = ged_scene_revision(gedp);
    const auto original_scale = scope->gv_scale;
    const auto original_rect = scope->gv_s->gv_rect;
    const struct bn_tol tol = BN_TOL_INIT_TOL;
    mat_t original_matrix;
    MAT_COPY(original_matrix, scope->gv_model2view);

    // Run the same command stream against the two live sessions. Compare
    // the actual camera transforms as well as the GED query results.
    for (auto *session : {gedp, classic}) {
	// libbv leaves the projection matrix unset until perspective is specified.
	CHECK(run(session, {"perspective", "0"}));
	CHECK(run(session, {"size", "20"}));
	CHECK(run(session, {"center", "1:2:3"}));
	CHECK(run(session, {"ae", "35", "25", "10"}));
    }
    CHECK(run(gedp, {"ae", "35 25"}));
    CHECK(run(classic, {"ae", "35", "25"}));
    CHECK(run(gedp, {"slew", "0.2 0.1"}));
    CHECK(run(classic, {"slew", "0.2", "0.1"}));
    const std::initializer_list<const char *> commands[] = {
	{"view", "aet", "-i", "10 5 -10"}, {"zoom", "2"}, {"sca", "3"},
	{"view", "print"}, {"center", "-v"}, {"view", "center", "left.s"},
	{"view", "eye", "8", "9", "10"}, {"eye_pt"}, {"lookat", "2", "1", "5"},
	{"view", "align", "1", "2", "4"}, {"view", "dir", "1", "2", "3", "25"},
	{"viewdir", "-i"}, {"quat", "0", "0", "0", "1"}, {"view", "quat"},
	{"ypr", "45", "30", "5"}, {"view", "ypr"}, {"perspective", "30"},
	{"perspective"}, {"perspective", "0"}, {"keypoint", "1", "3", "2"},
	{"keypoint"}, {"rot_about", "k"}, {"rot_about"}, {"rot", "-m", "20", "10", "5"},
	{"rot_about", "v"}, {"arot", "0", "1", "0", "15"}, {"tra", "1", "2", "3"},
	{"slew", "0.1", "-0.1"}, {"view", "print"},
	{"model2view"}, {"view2model"}, {"model2view", "1", "2", "3"},
	{"m2v_point", "1", "2", "3"}, {"v2m_point", "1", "2", "3"},
	{"model2view_lu", "1", "2", "3"}, {"view2model_lu", "1", "2", "3"},
	{"view2model_vec", "1", "2", "3"}, {"rot_point", "1", "2", "3"},
	{"grid2model_lu", "1", "2"}, {"grid2view_lu", "2", "3"},
	{"model2grid_lu", "1", "2", "3"}, {"view2grid_lu", "1", "2", "3"},
	{"setview", "20", "40", "60"}, {"rmat"}, {"orient", "0", "0", "0", "1"},
	{"eye_pos", "0", "0", "2"}, {"eye_pos"}, {"pmat"}, {"perspective", "0"},
	{"view", "knob", "x", "2", "Z", "0.5"}, {"view", "knob", "-i", "x", "1"},
	{"view", "knob"}, {"view", "knob", "reset"}, {"view", "knob"},
	{"view", "knob", "ax", "30"}, {"view", "knob", "-i", "ax", "10"},
	{"view", "knob", "aY", "2"}, {"view", "knob", "-m", "aX", "-2"},
	{"view", "knob", "aS", "0.5"}, {"view", "knob", "aX", "1"},
	{"view", "knob"}, {"view", "knob", "calibrate"}, {"view", "knob"},
	{"view", "rect", "canvas", "800", "600"}, {"view", "rect", "pos", "50", "100"},
	{"view", "rect", "dim", "400", "300"}, {"view", "rect", "width"},
	{"view", "rect", "zoom"}, {"view", "rect", "clear"}
    };
    for (const auto &args : commands) {
	CHECK(run(gedp, args) && run(classic, args));
	if (!BU_STR_EQUAL(bu_vls_cstr(gedp->ged_result_str), bu_vls_cstr(classic->ged_result_str))) {
	    bu_log("%s results differ: %s vs %s\n", *args.begin(), bu_vls_cstr(gedp->ged_result_str),
		    bu_vls_cstr(classic->ged_result_str));
	    return false;
	}
	CHECK(EQUAL(bvs_view_perspective_get(camera), classic->ged_gvp->gv_perspective));
	mat_t transform;
	CHECK(bvs_view_model2view_get(transform, camera));
	if (!bn_mat_is_equal(transform, classic->ged_gvp->gv_model2view, &tol)) {
	    bu_log("Camera mismatch after");
	    for (auto *arg : args)
		bu_log(" %s", arg);
	    bu_log("\n");
	    bn_mat_print("Obol", transform);
	    bn_mat_print("classic", classic->ged_gvp->gv_model2view);
	    return false;
	}
	CHECK(bvs_view_pmodel2view_get(transform, camera));
	CHECK(bn_mat_is_equal(transform, classic->ged_gvp->gv_pmodel2view, &tol));
    }
    CHECK(ged_scene_revision(gedp) == revision);
    CHECK(EQUAL(scope->gv_scale, original_scale));
    CHECK(scope->gv_s->gv_rect.cdim[X] == original_rect.cdim[X]);
    CHECK(scope->gv_s->gv_rect.cdim[Y] == original_rect.cdim[Y]);
    CHECK(bn_mat_is_equal(scope->gv_model2view, original_matrix, &tol));

    CHECK(run(gedp, {"units", "cm"}));
    CHECK(ged_obol_view_sync(gedp, scope));
    CHECK(EQUAL(camera->local2base, 10.0) && EQUAL(camera->base2local, 0.1));
    CHECK(run(gedp, {"view", "size", "3"}));
    CHECK(run(gedp, {"center", "1", "2", "3"}));
    point_t center;
    const point_t expected = {10.0, 20.0, 30.0};
    CHECK(bvs_view_center_get(center, camera) && VEQUAL(center, expected));
    CHECK(EQUAL(bvs_view_size_get(camera), 30.0));
    CHECK(run(gedp, {"size"}) && BU_STR_EQUAL(bu_vls_cstr(gedp->ged_result_str), "3"));
    CHECK(run(gedp, {"center", "left.s"}));
    CHECK(bvs_view_center_get(center, camera) && EQUAL(center[X], 2.0));
    CHECK(run(gedp, {"units", "mm"}));

    const auto before = bvs_view_frame_revision_get(camera);
    const char *bad_zoom[] = {"zoom", "nan"};
    const char *bad_center[] = {"center", "1", "2", "inf"};
    CHECK(ged_exec(gedp, 2, bad_zoom) == BRLCAD_ERROR);
    CHECK(ged_exec(gedp, 4, bad_center) == BRLCAD_ERROR);
    const char *bad_knob[] = {"view", "knob", "az", "3", "bad", "4"};
    CHECK(ged_exec(gedp, 6, bad_knob) == BRLCAD_ERROR);
    const char *singular[] = {"rmat", "0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 1"};
    CHECK(ged_exec(gedp, 2, singular) == BRLCAD_ERROR);
    CHECK(bvs_view_frame_revision_get(camera) == before);
    CHECK(ged_obol_view_sync(gedp, scope));
    CHECK(EQUAL(camera->local2base, 1.0) && EQUAL(camera->base2local, 1.0));
    return true;
}

static bool
check_saved_view(struct ged *gedp)
{
    struct Script {
	char path[MAXPATHLEN] = {};
	~Script() { if (*path) bu_file_delete(path); }
    } script;
    FILE *fp = bu_temp_file(script.path, sizeof(script.path));
    CHECK(fp && !std::fclose(fp));
    auto *camera = bvs_context_view(ged_obol_view_context(gedp, nullptr));
    CHECK(run(gedp, {"units", "cm"}));
    CHECK(run(gedp, {"draw", "pair.g", quoted_object}));
    CHECK(run(gedp, {"ae", "42", "17", "9"}));
    CHECK(run(gedp, {"center", "0.4", "0.1", "0.2"}));
    CHECK(run(gedp, {"size", "2"}));
    CHECK(run(gedp, {"perspective", "37.5"}));
    mat_t saved, restored;
    CHECK(bvs_view_model2view_get(saved, camera));
    CHECK(run(gedp, {"view", "save", script.path}));
    CHECK(run(gedp, {"zap"}));
    CHECK(run(gedp, {"perspective", "0"}));
    CHECK(run(gedp, {"get_eyemodel"}));
    const auto *eye = bu_vls_cstr(gedp->ged_result_str);
    CHECK(!strstr(eye, "nan") && !strstr(eye, "inf"));
    CHECK(run(gedp, {"ae", "0", "90"}));
    CHECK(run(gedp, {"loadview", script.path}));
    CHECK(bvs_view_model2view_get(restored, camera));
    const struct bn_tol tol = BN_TOL_INIT_TOL;
    CHECK(bn_mat_is_equal(saved, restored, &tol));
    CHECK(EQUAL(bvs_view_perspective_get(camera), 37.5));
    CHECK(ged_scene_path_state_get(gedp, gedp->ged_gvp, "pair.g", GED_SCENE_DRAW_DEFAULT)
	    == GED_SCENE_PATH_DRAWN);

    CHECK(ged_scene_path_state_get(gedp, gedp->ged_gvp, quoted_object, GED_SCENE_DRAW_DEFAULT)
	    == GED_SCENE_PATH_DRAWN);

    // A missing source must not erase the current drawing.
    fp = std::fopen(script.path, "w");
    CHECK(fp);
    std::fprintf(fp, "$* '%s' 'missing.s' <<EOF\nviewsize 10; end;\nEOF\n", gedp->dbip->dbi_filename);
    CHECK(!std::fclose(fp));
    const char *load[] = {"loadview", script.path};
    CHECK(ged_exec(gedp, 2, load) == BRLCAD_ERROR);
    CHECK(ged_scene_path_state_get(gedp, gedp->ged_gvp, "pair.g", GED_SCENE_DRAW_DEFAULT)
	    == GED_SCENE_PATH_DRAWN);
    CHECK(bvs_view_model2view_get(restored, camera) && bn_mat_is_equal(saved, restored, &tol));
    fp = std::fopen(script.path, "w");
    CHECK(fp);
    std::fprintf(fp, "start 1; viewsize 20; orientation 0 0 0 1; eye_pt 0 0 10; end;\n"
	    "start 2; eye_pt 1 2 13; end;\n");
    CHECK(!std::fclose(fp));
    CHECK(run(gedp, {"preview", script.path}));
    point_t center;
    const point_t expected = {1, 2, 3};
    CHECK(bvs_view_center_get(center, camera) && VEQUAL(center, expected));
    CHECK(EQUAL(bvs_view_size_get(camera), 20.0));

    fp = std::fopen(script.path, "w");
    CHECK(fp);
    std::fprintf(fp, "start 3; eye_pt 0 1; end;\n");
    CHECK(!std::fclose(fp));
    const char *preview[] = {"preview", script.path};
    CHECK(ged_exec(gedp, 2, preview) == BRLCAD_ERROR);
    CHECK(bvs_view_center_get(center, camera) && VEQUAL(center, expected));
    CHECK(run(gedp, {"units", "mm"}));
    return true;
}

static bool
exercise(struct ged *gedp, struct ged *classic, const char *path)
{
    CHECK(!ged_scene_available(gedp) && !ged_obol_view_context(gedp, nullptr));
    const char *legacy_draw[] = {"draw", "left.s"};
    CHECK(ged_exec(classic, 2, legacy_draw) == BRLCAD_OK && !ged_obol_initialize(classic));
    const char *zap[] = {"zap"};
    CHECK(ged_exec(classic, 1, zap) == BRLCAD_OK);
    CHECK(ged_scene_initialize(classic) && !ged_obol_initialize(classic));
    CHECK(ged_obol_initialize(gedp) && ged_obol_initialize(gedp));
    CHECK(ged_scene_initialize(gedp) && ged_scene_available(gedp));
    auto *view = gedp->ged_gvp;
    auto *controller = ged_obol_view_controller(gedp, nullptr);
    auto *context = ged_obol_view_context(gedp, view);
    CHECK(controller && context);
    constexpr int frame_size = 128;
    CHECK(bvs_view_dimensions_set(bvs_context_view(context), frame_size, frame_size));
    controller->setViewportSize(frame_size, frame_size);
    CHECK(!ged_obol_view_controller(classic, nullptr));
    CHECK(!ged_obol_view_controller(gedp, classic->ged_gvp));

    const char *paths[] = {"pair.g", "missing.s"};
    ged_scene_draw_request draw;
    ged_scene_draw_request_init(&draw);
    draw.view = view;
    draw.paths = paths;
    draw.path_count = 1;
    draw.autoview = 1;
    CHECK(ged_scene_draw(gedp, &draw, nullptr) == GED_SCENE_OK);
    auto *scene = controller->getSceneController();
    CHECK(scene && scene->getDatabaseSourceCount() == 1);
    auto *pair = scene->findDatabaseSource("pair.g");
    CHECK(pair && pair->getCompactInstanceCount() == 2);
    CHECK(check_frame(*controller, true));
    CHECK(BU_PTBL_LEN(bv_view_objs(view, BV_DB_OBJS)) == 0);
    point_t center;
    CHECK(bvs_view_center_get(center, bvs_context_view(context)) && EQUAL(center[X], 4.0));
    CHECK(ged_scene_paths_visit(gedp, view, GED_SCENE_DRAW_DEFAULT,
	GED_SCENE_PATHS_REALIZED_OCCURRENCES, nullptr, nullptr) == 2);
    CHECK(ged_scene_path_state_get(gedp, view, "pair.g/left.s", GED_SCENE_DRAW_WIRE)
	    == GED_SCENE_PATH_DRAWN);

    ged_db_index_id ids[2];
    CHECK(ged_db_index_path_resolve(gedp, "pair.g/left.s", ids, 2) == 2);
    CHECK(ged_scene_path_state_ids(gedp, view, ids, 2, GED_SCENE_DRAW_WIRE)
	    == GED_SCENE_PATH_DRAWN);
    const auto revision = ged_scene_revision(gedp);
    const char *unsupported[] = {"draw", "-S", "pair.g"};
    CHECK(ged_exec(gedp, 3, unsupported) == BRLCAD_ERROR && bu_vls_strlen(gedp->ged_result_str));
    CHECK(revision && ged_scene_draw(gedp, &draw, nullptr) == GED_SCENE_OK);
    draw.path_count = 2;
    draw.style.opacity = 0.5;
    CHECK(ged_scene_draw(gedp, &draw, nullptr) == GED_SCENE_NOT_FOUND);
    CHECK(ged_scene_revision(gedp) == revision && scene->findDatabaseSource("pair.g") == pair);

    struct bview peer = {};
    struct release_view {
	struct bview *v;
	~release_view() { bv_free(v); }
    } cleanup{&peer};
    bv_init(&peer, &gedp->ged_views);
    bv_set_add_view(&gedp->ged_views, &peer);
    auto *second = ged_obol_view_controller(gedp, &peer);
    CHECK(second && second != controller && second->getSceneRoot() == controller->getSceneRoot());
    auto *second_context = ged_obol_view_context(gedp, &peer);
    CHECK(second_context && second_context != context);
    CHECK(bvs_view_center_get(center, bvs_context_view(second_context)) && EQUAL(center[X], 4.0));
    const char *fit[] = {"autoview", "left.s"};
    CHECK(ged_exec(gedp, 2, fit) == BRLCAD_OK);
    CHECK(bvs_view_center_get(center, bvs_context_view(context)) && EQUAL(center[X], 2.0));
    CHECK(bvs_view_center_get(center, bvs_context_view(second_context)) && EQUAL(center[X], 4.0));
    CHECK(ged_exec(gedp, 1, fit) == BRLCAD_OK);
    CHECK(bvs_view_center_get(center, bvs_context_view(context)) && EQUAL(center[X], 4.0));

    // Render directly from the controller, without a widget paint to
    // synchronize it. Only the addressed camera should request a frame.
    const auto first_request = controller->getRenderRequestSerial();
    const auto second_request = second->getRenderRequestSerial();
    const char *away[] = {"center", "0", "0", "1000"};
    CHECK(ged_exec(gedp, 4, away) == BRLCAD_OK);
    CHECK(controller->getRenderRequestSerial() > first_request);
    CHECK(second->getRenderRequestSerial() == second_request);
    CHECK(check_frame(*controller, false));
    CHECK(ged_exec(gedp, 1, fit) == BRLCAD_OK && check_frame(*controller, true));
    CHECK(check_selection(gedp, controller, second));
    peer.independent = 1;
    draw.view = &peer;
    draw.path_count = 1;
    draw.style.draw_mode = GED_SCENE_DRAW_SHADED;
    CHECK(ged_scene_draw(gedp, &draw, nullptr) == GED_SCENE_OK);
    CHECK(second->getSceneRoot() != controller->getSceneRoot());
    auto *independent = second->getSceneController()->findDatabaseSource("pair.g");
    CHECK(occurrence_selected(independent, "pair.g/right.s", true));
    CHECK(run(gedp, {"select", "clear"}));
    CHECK(occurrence_selected(independent, "pair.g/right.s", false));
    CHECK(occurrence_selected(pair, "pair.g/left.s", false));
    BObolDatabaseSourceSummary summary;
    CHECK(second->getSceneController()->getDatabaseSourceSummaryForPath("pair.g", summary));
    CHECK(EQUAL(summary.transparency, 1.0 - draw.style.opacity));
    draw.style.mixed_modes = 1;
    draw.style.draw_mode = GED_SCENE_DRAW_WIRE;
    CHECK(ged_scene_draw(gedp, &draw, nullptr) == GED_SCENE_OK);
    CHECK(second->getSceneController()->getDatabaseSourceInstanceCountForPath("pair.g") == 2);
    ged_scene_erase_request erase_mode;
    ged_scene_erase_request_init(&erase_mode);
    erase_mode.view = &peer;
    erase_mode.path = "pair.g";
    erase_mode.draw_mode = GED_SCENE_DRAW_SHADED;
    CHECK(ged_scene_erase(gedp, &erase_mode, nullptr) == GED_SCENE_OK);
    CHECK(second->getSceneController()->getDatabaseSourceCount() == 1);
    CHECK(ged_scene_path_state_get(gedp, view, "pair.g", GED_SCENE_DRAW_SHADED)
	    == GED_SCENE_PATH_NOT_DRAWN);
    bv_set_rm_view(&gedp->ged_views, &peer);
    CHECK(!ged_obol_view_controller(gedp, &peer));

    const char *add[] = {"draw", "right.s"};
    CHECK(ged_exec(gedp, 2, add) == BRLCAD_OK);
    CHECK(scene->getDatabaseSourceCount() == 2 && scene->findDatabaseSource("pair.g") == pair);
    CHECK(ged_exec(classic, 2, add) == BRLCAD_OK);
    CHECK(BU_PTBL_LEN(bv_view_objs(classic->ged_gvp, BV_DB_OBJS)) != 0);
    const char *who[] = {"who"};
    CHECK(ged_exec(gedp, 1, who) == BRLCAD_OK);
    CHECK(std::strstr(bu_vls_cstr(gedp->ged_result_str), "pair.g"));
    const char *erase[] = {"erase", "right.s"};
    CHECK(ged_exec(gedp, 2, erase) == BRLCAD_OK && scene->getDatabaseSourceCount() == 1);
    ged_scene_erase_request subtree;
    ged_scene_erase_request_init(&subtree);
    subtree.view = view;
    subtree.path = "pair.g/left.s";
    subtree.match = GED_SCENE_ERASE_SUBTREE;
    CHECK(ged_scene_erase(gedp, &subtree, nullptr) == GED_SCENE_OK);
    CHECK(ged_scene_path_state_get(gedp, view, "pair.g", GED_SCENE_DRAW_DEFAULT)
	    == GED_SCENE_PATH_PARTIALLY_DRAWN);
    CHECK(ged_scene_path_state_get(gedp, view, "pair.g/right.s", GED_SCENE_DRAW_DEFAULT)
	    == GED_SCENE_PATH_DRAWN);
    CHECK(ged_exec(gedp, 1, zap) == BRLCAD_OK && scene->getDatabaseSourceCount() == 0);
    CHECK(check_frame(*controller, false));
    CHECK(ged_scene_path_state_get(classic, classic->ged_gvp, "right.s",
	GED_SCENE_DRAW_DEFAULT) == GED_SCENE_PATH_DRAWN);

    CHECK(check_picks(gedp));
    CHECK(check_cameras(gedp, classic));
    CHECK(check_faceplate(gedp, classic));
    CHECK(check_saved_view(gedp));
    const char *close[] = {"closedb"};
    CHECK(ged_exec(gedp, 1, close) == BRLCAD_OK && !ged_obol_view_context(gedp, view));
    const char *zoom[] = {"zoom", "2"};
    CHECK(ged_exec(gedp, 2, zoom) == BRLCAD_ERROR);
    const char *print[] = {"view", "print"};
    CHECK(ged_exec(gedp, 2, print) == BRLCAD_ERROR);
    const char *open[] = {"opendb", path};
    CHECK(ged_exec(gedp, 2, open) == BRLCAD_OK && !gedp->ged_lod);
    CHECK(ged_obol_view_controller(gedp, view) && ged_exec(gedp, 2, add) == BRLCAD_OK);
    CHECK(BU_PTBL_LEN(bv_view_objs(view, BV_DB_OBJS)) == 0);
    scene = ged_obol_view_controller(gedp, view)->getSceneController();
    auto *right = scene->findDatabaseSource("right.s");
    CHECK(right);
    point_t origin = VINIT_ZERO;
    CHECK(!mk_sph(wdb_dbopen(gedp->dbip, RT_WDB_TYPE_DB_DISK), "other.s", origin, 1.0));
    CHECK(!(ged_db_change_reconcile(gedp) & GED_DB_CHANGE_EFFECT_ERROR));
    CHECK(scene->findDatabaseSource("right.s") == right);
    ged_scene_redraw_request refresh;
    ged_scene_redraw_request_init(&refresh);
    refresh.view = view;
    CHECK(run(gedp, {"select", "add", "right.s"}));
    CHECK(ged_scene_refresh(gedp, &refresh, nullptr) == GED_SCENE_OK);
    CHECK(occurrence_selected(scene->findDatabaseSource("right.s"), "right.s", true));
    CHECK(scene->findDatabaseSource("right.s") != right);
    const char *rename[] = {"mv", "right.s", "moved.s"};
    CHECK(ged_exec(gedp, 3, rename) == BRLCAD_OK);
    CHECK(ged_db_change_reconcile(gedp) & GED_DB_CHANGE_EFFECT_VIEW);
    CHECK(scene->findDatabaseSource("moved.s") && !scene->findDatabaseSource("right.s"));
    CHECK(ged_selection_count(gedp, nullptr) == 0);
    CHECK(ged_selection_select_path(gedp, "saved", "moved.s", 1));
    const char *kill[] = {"kill", "moved.s"};
    CHECK(ged_exec(gedp, 2, kill) == BRLCAD_OK);
    CHECK(ged_db_change_reconcile(gedp) & GED_DB_CHANGE_EFFECT_VIEW);
    CHECK(!scene->getDatabaseSourceCount());
    CHECK(ged_selection_count(gedp, "saved") == 0);
    return true;
}

int
main(int, char **argv)
{
    bu_setprogname(argv[0]);
    char path[MAXPATHLEN] = {};
    FILE *temp = bu_temp_file(path, MAXPATHLEN);
    if (!temp)
	return 1;
    std::fclose(temp);
    bool ok = fixture(path);
    if (ok) {
	auto *gedp = ged_open("db", path, 1);
	auto *classic = ged_open("db", path, 1);
	ok = gedp && classic && exercise(gedp, classic, path);
	if (classic)
	    ged_close(classic);
	if (gedp)
	    ged_close(gedp);
    }
    if (ok) {
	auto *session = ged_create();
	const char *open[] = {"opendb", path};
	ok = session && ged_obol_initialize(session) && !ged_scene_available(session) &&
	    ged_exec(session, 2, open) == BRLCAD_OK && ged_obol_view_controller(session, nullptr);
	if (session)
	    ged_close(session);
    }
    bu_file_delete(path);
    return ok ? 0 : 1;
}
