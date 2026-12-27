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
#include "wdb.h"
#include "BObol/BDatabaseSource.h"
#include "BObol/BInit.h"
#include "BObol/BSceneController.h"
#include "BObol/BViewController.h"

#define CHECK(condition) do { \
    if (!(condition)) { \
	bu_log("FAIL at line %d: %s\n", __LINE__, #condition); \
	return false; \
    } \
} while (0)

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
    peer.independent = 1;
    draw.view = &peer;
    draw.path_count = 1;
    draw.style.draw_mode = GED_SCENE_DRAW_SHADED;
    CHECK(ged_scene_draw(gedp, &draw, nullptr) == GED_SCENE_OK);
    CHECK(second->getSceneRoot() != controller->getSceneRoot());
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

    const char *close[] = {"closedb"};
    CHECK(ged_exec(gedp, 1, close) == BRLCAD_OK && !ged_obol_view_context(gedp, view));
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
    CHECK(ged_scene_refresh(gedp, &refresh, nullptr) == GED_SCENE_OK);
    CHECK(scene->findDatabaseSource("right.s") != right);
    const char *rename[] = {"mv", "right.s", "moved.s"};
    CHECK(ged_exec(gedp, 3, rename) == BRLCAD_OK);
    CHECK(ged_db_change_reconcile(gedp) & GED_DB_CHANGE_EFFECT_VIEW);
    CHECK(scene->findDatabaseSource("moved.s") && !scene->findDatabaseSource("right.s"));
    const char *kill[] = {"kill", "moved.s"};
    CHECK(ged_exec(gedp, 2, kill) == BRLCAD_OK);
    CHECK(ged_db_change_reconcile(gedp) & GED_DB_CHANGE_EFFECT_VIEW);
    CHECK(!scene->getDatabaseSourceCount());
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
