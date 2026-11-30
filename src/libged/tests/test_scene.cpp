/*                     T E S T _ S C E N E . C P P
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

#include <cstdio>
#include <limits>
#include <string>
#include <vector>

#include "bu/app.h"
#include "bu/file.h"
#include "bu/malloc.h"
#include "ged.h"
#include "ged/db_index.h"
#include "ged/scene.h"
#include "wdb.h"

static int failures = 0;

#define CHECK(_condition, _message) do { \
	if (!(_condition)) { \
	    bu_log("FAIL [%s:%d] %s\n", __FILE__, __LINE__, (_message)); \
	    failures++; \
	} \
    } while (0)

struct observer_state {
    size_t calls = 0;
    enum ged_scene_delta_kind kind = GED_SCENE_DELTA_UNKNOWN;
    std::string path;
    uint64_t revision_before = 0;
    uint64_t revision_after = 0;
};

static void
scene_changed(struct ged *UNUSED(gedp), const struct ged_scene_delta *delta,
	void *client_data)
{
    struct observer_state *state =
	static_cast<struct observer_state *>(client_data);
    state->calls++;
    state->kind = ged_scene_delta_kind(delta);
    const char *path = ged_scene_delta_path_at(delta, 0);
    state->path = path ? path : "";
    state->revision_before = ged_scene_delta_revision_before(delta);
    state->revision_after = ged_scene_delta_revision_after(delta);
}

static int
create_fixture(const char *path)
{
    struct rt_wdb *wdbp = wdb_fopen(path);
    if (!wdbp)
	return 0;
    point_t center = VINIT_ZERO;
    const int ret = mk_sph(wdbp, "sphere.s", center, 1.0);
    struct wmember members;
    BU_LIST_INIT(&members.l);
    const bool added = mk_addmember("sphere.s", &members.l, NULL, WMOP_UNION) != NULL;
    const int combination = mk_comb(wdbp, "group.c", &members.l, 0, NULL, NULL,
	NULL, 0, 0, 0, 0, 0, 0, 0);
    db_close(wdbp->dbip);
    return ret == 0 && added && combination == 0;
}

int
main(int argc, char **argv)
{
    bu_setprogname(argv[0]);
    if (argc != 1)
	return 1;

    char path[MAXPATHLEN] = {0};
    FILE *temp = bu_temp_file(path, MAXPATHLEN);
    if (!temp)
	return 1;
    std::fclose(temp);
    if (!create_fixture(path)) {
	bu_file_delete(path);
	return 1;
    }

    struct ged *gedp = ged_open("db", path, 1);
    CHECK(gedp != NULL, "fixture opens in a GED context");
    if (gedp) {
	CHECK(ged_scene_initialize(gedp), "scene initialization is renderer-neutral");
	CHECK(ged_scene_available(gedp), "semantic scene is available");
	CHECK(ged_scene_path_state_get(gedp, gedp->ged_gvp, "sphere.s",
	    GED_SCENE_DRAW_DEFAULT) == GED_SCENE_PATH_NOT_DRAWN,
	    "fixture path starts undrawn");

	struct observer_state observer;
	ged_scene_observer_token token = ged_scene_observer_add(gedp,
	    scene_changed, &observer);
	CHECK(token != 0, "scene observer registration succeeds");

	const char *paths[] = {"sphere.s"};
	struct ged_scene_draw_request draw_request;
	ged_scene_draw_request_init(&draw_request);
	draw_request.view = gedp->ged_gvp;
	draw_request.paths = paths;
	draw_request.path_count = 1;
	draw_request.autoview = 1;
	struct ged_scene_result *result = ged_scene_result_create();
	CHECK(result != NULL, "scene result allocation succeeds");
	CHECK(ged_scene_draw(gedp, &draw_request, result) == GED_SCENE_OK,
	    "scene draw succeeds");
	CHECK(ged_scene_result_changed(result) == 1 &&
	    ged_scene_result_path_count(result) == 1 &&
	    BU_STR_EQUAL(ged_scene_result_path_at(result, 0), "sphere.s"),
	    "draw result reports the changed path");
	CHECK(ged_scene_result_revision_before(result) == 0 &&
	    ged_scene_result_revision_after(result) == 1,
	    "draw result reports its revision transition");
	CHECK(observer.calls == 1 && observer.kind == GED_SCENE_DELTA_DRAW &&
	    observer.path == "sphere.s" && observer.revision_before == 0 &&
	    observer.revision_after == 1,
	    "draw publishes one structured delta");

	struct bu_vls drawn_paths = BU_VLS_INIT_ZERO;
	CHECK(ged_scene_paths_visit(gedp, gedp->ged_gvp, GED_SCENE_DRAW_DEFAULT,
	    GED_SCENE_PATHS_DRAW_INTENTS, NULL, NULL) == 1,
	    "path counting does not require an output buffer");
	CHECK(ged_scene_paths_append(gedp, gedp->ged_gvp, GED_SCENE_DRAW_DEFAULT,
	    GED_SCENE_PATHS_DRAW_INTENTS, &drawn_paths) == 1 &&
	    BU_STR_EQUAL(bu_vls_cstr(&drawn_paths), "sphere.s\n"),
	    "drawn path listing is available without implementation types");
	bu_vls_free(&drawn_paths);

	for (int mode = GED_SCENE_DRAW_DEFAULT; mode <= GED_SCENE_DRAW_EVALUATED_POINTS; ++mode) {
	    for (int listing = GED_SCENE_PATHS_DRAW_INTENTS;
		listing <= GED_SCENE_PATHS_REALIZED_OCCURRENCES; ++listing) {
		const auto draw_mode = static_cast<enum ged_scene_draw_mode>(mode);
		const auto path_listing = static_cast<enum ged_scene_path_listing>(listing);
		const size_t counted = ged_scene_paths_visit(gedp, gedp->ged_gvp,
		    draw_mode, path_listing, NULL, NULL);
		const size_t visited = ged_scene_paths_visit(gedp, gedp->ged_gvp,
		    draw_mode, path_listing,
		    [](const char *, void *) -> int { return 1; }, NULL);
		CHECK(counted == visited,
		    "filtered path counting agrees with traversal in every listing mode");
	    }
	}

	const char *invalid_draw_paths[] = {"not-there.s", "/", "sphere.s/not-there.s"};
	for (const char *invalid_path : invalid_draw_paths) {
	    const char *invalid[] = {invalid_path};
	    draw_request.paths = invalid;
	    CHECK(ged_scene_draw(gedp, &draw_request, result) == GED_SCENE_NOT_FOUND &&
		!ged_scene_result_changed(result),
		"typed draw rejects missing and malformed database paths");
	}
	draw_request.paths = paths;

	const size_t depth = ged_db_index_path_resolve(gedp, "sphere.s", NULL, 0);
	std::vector<ged_db_index_id> ids(depth);
	CHECK(ged_db_index_path_resolve(gedp, "sphere.s", ids.data(), ids.size()) == depth,
	    "scene identities come from the GED database index");
	CHECK(ged_scene_path_state_ids(gedp, gedp->ged_gvp, ids.data(),
	    ids.size(), GED_SCENE_DRAW_DEFAULT) == GED_SCENE_PATH_DRAWN,
	    "indexed query reports the drawn path");

	ged_scene_result_clear(result);
	CHECK(ged_scene_draw(gedp, &draw_request, result) == GED_SCENE_OK &&
	    !ged_scene_result_changed(result) && observer.calls == 1,
	    "idempotent draw publishes no delta");

	struct ged_scene_redraw_request redraw_request;
	ged_scene_redraw_request_init(&redraw_request);
	redraw_request.view = gedp->ged_gvp;
	CHECK(ged_scene_redraw(gedp, &redraw_request, result) == GED_SCENE_OK,
	    "whole-view redraw succeeds");
	const size_t redraw_changed = ged_scene_result_changed(result);
	size_t observer_calls_after_redraw = observer.calls;
	CHECK(observer_calls_after_redraw == 1 + redraw_changed &&
	    (!redraw_changed || observer.kind == GED_SCENE_DELTA_REDRAW),
	    "redraw publishes a delta only when presentation changes");
	uint64_t revision_after_redraw = ged_scene_revision(gedp);
	redraw_request.paths = paths;
	redraw_request.path_count = 1;
	CHECK(ged_scene_redraw(gedp, &redraw_request, result) == GED_SCENE_OK,
	    "typed redraw supports selected paths without command recursion");
	observer_calls_after_redraw = observer.calls;
	revision_after_redraw = ged_scene_revision(gedp);

	struct ged_scene_erase_request erase_request;
	ged_scene_erase_request_init(&erase_request);
	erase_request.view = gedp->ged_gvp;
	erase_request.path = "sphere.s";
	CHECK(ged_scene_erase(gedp, &erase_request, result) == GED_SCENE_OK &&
	    ged_scene_result_changed(result), "scene erase succeeds");
	CHECK(observer.calls == observer_calls_after_redraw + 1 &&
	    observer.kind == GED_SCENE_DELTA_ERASE &&
	    observer.revision_after == revision_after_redraw + 1,
	    "erase publishes one structured delta");
	CHECK(ged_scene_path_state_get(gedp, gedp->ged_gvp, "sphere.s",
	    GED_SCENE_DRAW_DEFAULT) == GED_SCENE_PATH_NOT_DRAWN,
	    "erased path state is visible through the scene API");

	CHECK(ged_scene_observer_remove(gedp, token) == 1,
	    "scene observer removal succeeds");
	draw_request.style.draw_mode = GED_SCENE_DRAW_SHADED;
	CHECK(ged_scene_draw(gedp, &draw_request, result) == GED_SCENE_OK &&
	    observer.calls == observer_calls_after_redraw + 1,
	    "removed observer receives no delta");
	CHECK(ged_scene_path_state_get(gedp, gedp->ged_gvp, "sphere.s",
	    GED_SCENE_DRAW_SHADED) == GED_SCENE_PATH_DRAWN,
	    "typed scene draw applies a non-default draw mode");
	erase_request.draw_mode = GED_SCENE_DRAW_SHADED;
	CHECK(ged_scene_erase(gedp, &erase_request, result) == GED_SCENE_OK &&
	    ged_scene_path_state_get(gedp, gedp->ged_gvp, "sphere.s",
		GED_SCENE_DRAW_SHADED) == GED_SCENE_PATH_NOT_DRAWN,
	    "typed scene erase applies a non-default draw mode");
	CHECK(ged_scene_draw(gedp, &draw_request, result) == GED_SCENE_OK,
	    "non-default scene draw restores the displayed primitive");
	struct bu_ptbl *drawn = bv_view_objs(gedp->ged_gvp, BV_DB_OBJS);
	struct bv_scene_obj *geometry = drawn && BU_PTBL_LEN(drawn) ?
	    reinterpret_cast<struct bv_scene_obj *>(BU_PTBL_GET(drawn, 0)) : NULL;
	CHECK(geometry != NULL, "draw request realizes geometry");
	draw_request.style.opacity = 0.25;
	draw_request.style.line_width = 3;
	draw_request.style.color_override = 1;
	draw_request.style.color[0] = 12;
	draw_request.style.color[1] = 34;
	draw_request.style.color[2] = 56;
	CHECK(ged_scene_draw(gedp, &draw_request, result) == GED_SCENE_OK &&
	    ged_scene_result_changed(result), "style-only drawing reports a presentation change");
	CHECK(geometry && BU_PTBL_LEN(drawn) == 1 && reinterpret_cast<struct bv_scene_obj *>(BU_PTBL_GET(drawn, 0)) == geometry &&
	    EQUAL(geometry->s_os->transparency, draw_request.style.opacity) &&
	    geometry->s_os->s_line_width == draw_request.style.line_width &&
	    geometry->s_os->color_override && geometry->s_os->color[0] == 12 &&
	    geometry->s_os->color[1] == 34 && geometry->s_os->color[2] == 56,
	    "typed styles update existing geometry without replacing its scene object");
	CHECK(ged_scene_draw(gedp, &draw_request, result) == GED_SCENE_OK &&
	    !ged_scene_result_changed(result), "identical styles do not advance the scene revision");
	const uint64_t revision_before_invalid = ged_scene_revision(gedp);
	draw_request.style.opacity = std::numeric_limits<double>::quiet_NaN();
	CHECK(ged_scene_draw(gedp, &draw_request, result) == GED_SCENE_INVALID &&
	    ged_scene_revision(gedp) == revision_before_invalid,
	    "non-finite styles are rejected without changing the scene");
	ged_scene_redraw_request_init(&redraw_request);
	redraw_request.view = gedp->ged_gvp;
	CHECK(ged_scene_refresh(gedp, &redraw_request, result) == GED_SCENE_OK &&
	    ged_scene_result_changed(result) &&
	    ged_scene_path_state_get(gedp, gedp->ged_gvp, "sphere.s", GED_SCENE_DRAW_DEFAULT) == GED_SCENE_PATH_DRAWN,
	    "a full geometry refresh retains existing draw intent");
	geometry = drawn && BU_PTBL_LEN(drawn) ?
	    reinterpret_cast<struct bv_scene_obj *>(BU_PTBL_GET(drawn, 0)) : NULL;
	CHECK(geometry && EQUAL(geometry->s_os->transparency, 0.25) &&
	    geometry->s_os->s_line_width == 3 && geometry->s_os->color_override &&
	    geometry->s_os->color[0] == 12 && geometry->s_os->color[1] == 34 &&
	    geometry->s_os->color[2] == 56,
	    "a full geometry refresh retains object styles");

	const char *invalid_paths[] = {"sphere.s/missing.s"};
	redraw_request.paths = invalid_paths;
	redraw_request.path_count = 1;
	CHECK(ged_scene_refresh(gedp, &redraw_request, result) == GED_SCENE_OK &&
	    !ged_scene_result_changed(result),
	    "invalid refresh paths leave unrelated drawn geometry untouched");

	struct bview *independent;
	BU_GET(independent, struct bview);
	bv_init(independent, &gedp->ged_views);
	bv_set_add_view(&gedp->ged_views, independent);
	independent->independent = 1;
	bu_ptbl_ins(&gedp->ged_free_views, reinterpret_cast<long *>(independent));
	struct bv_scene_obj *overlay = bv_obj_get(independent, BV_VIEW_OBJS);
	CHECK(overlay != NULL, "independent view owns an application overlay");
	draw_request.style.opacity = 1.0;
	draw_request.view = independent;
	CHECK(ged_scene_draw(gedp, &draw_request, result) == GED_SCENE_OK,
	    "an independent view can draw the same database source");
	struct ged_scene_clear_request clear_request;
	ged_scene_clear_request_init(&clear_request);
	clear_request.scope = GED_SCENE_CLEAR_VIEW;
	clear_request.view = independent;
	CHECK(ged_scene_clear(gedp, &clear_request, result) == GED_SCENE_OK &&
	    ged_scene_result_changed(result) &&
	    ged_scene_path_state_get(gedp, independent, "sphere.s", GED_SCENE_DRAW_DEFAULT) ==
		GED_SCENE_PATH_NOT_DRAWN &&
	    ged_scene_path_state_get(gedp, gedp->ged_gvp, "sphere.s", GED_SCENE_DRAW_DEFAULT) ==
		GED_SCENE_PATH_DRAWN, "clearing independent drawing preserves the shared scene");
	CHECK(BU_PTBL_LEN(bv_view_objs(independent, BV_VIEW_OBJS | BV_LOCAL_OBJS)) == 1,
	    "clearing database drawing preserves application overlays");
	CHECK(ged_scene_clear(gedp, &clear_request, result) == GED_SCENE_OK &&
	    !ged_scene_result_changed(result), "clearing an empty scope is idempotent");
	clear_request.view = NULL;
	CHECK(ged_scene_clear(gedp, &clear_request, result) == GED_SCENE_INVALID,
	    "a view-scoped clear requires a view");
	clear_request.scope = GED_SCENE_CLEAR_ALL;
	CHECK(ged_scene_clear(gedp, &clear_request, result) == GED_SCENE_OK &&
	    ged_scene_path_state_get(gedp, gedp->ged_gvp, "sphere.s", GED_SCENE_DRAW_DEFAULT) ==
		GED_SCENE_PATH_NOT_DRAWN, "whole-scene clear removes shared draw intent");
	draw_request.view = gedp->ged_gvp;
	CHECK(ged_scene_draw(gedp, &draw_request, result) == GED_SCENE_OK,
	    "drawing can resume after whole-scene clear");

	const char *group_paths[] = {"group.c"};
	draw_request.paths = group_paths;
	CHECK(ged_scene_draw(gedp, &draw_request, result) == GED_SCENE_OK,
	    "draw a combination before its child becomes a dangling reference");
	const char *kill[] = {"kill", "sphere.s"};
	CHECK(ged_exec(gedp, 2, kill) == BRLCAD_OK,
	    "delete a displayed primitive");
	struct ged_event metadata = {};
	metadata.kind = GED_EVENT_DATABASE_METADATA_CHANGED;
	for (size_t i = 0; i < 5000; ++i)
	    ged_event_publish(gedp, &metadata, 1, NULL);
	struct ged_db_change_set *overflow = ged_db_change_set_create(gedp, 0);
	CHECK(ged_db_change_set_flags(overflow) & GED_DB_CHANGE_REBUILD,
	    "idle scene history requests a full rebuild on overflow");
	ged_db_change_set_destroy(overflow);
	const unsigned int effects = ged_db_change_reconcile(gedp);
	CHECK((effects & (GED_DB_CHANGE_EFFECT_DATABASE | GED_DB_CHANGE_EFFECT_VIEW)) ==
	    (GED_DB_CHANGE_EFFECT_DATABASE | GED_DB_CHANGE_EFFECT_VIEW),
	    "reconciliation reports database and view changes for a deleted primitive");
	CHECK(ged_scene_path_state_get(gedp, gedp->ged_gvp, "sphere.s",
	    GED_SCENE_DRAW_DEFAULT) == GED_SCENE_PATH_NOT_DRAWN,
	    "reconciliation removes the deleted primitive from the view");
	CHECK(ged_scene_path_state_get(gedp, gedp->ged_gvp, "group.c/sphere.s",
	    GED_SCENE_DRAW_DEFAULT) != GED_SCENE_PATH_NOT_DRAWN,
	    "dangling child keeps its retained draw intent");
	ged_scene_erase_request_init(&erase_request);
	erase_request.view = gedp->ged_gvp;
	erase_request.path = "group.c/sphere.s";
	CHECK(ged_scene_erase(gedp, &erase_request, result) == GED_SCENE_OK &&
	    ged_scene_result_changed(result) &&
	    ged_scene_path_state_get(gedp, gedp->ged_gvp, erase_request.path,
		GED_SCENE_DRAW_DEFAULT) == GED_SCENE_PATH_NOT_DRAWN,
	    "retained dangling references remain erasable without a live directory entry");
	ged_scene_result_destroy(result);

	ged_close(gedp);
    }

    bu_file_delete(path);
    return failures ? 1 : 0;
}

/*
 * Local Variables:
 * mode: C++
 * tab-width: 8
 * indent-tabs-mode: t
 * c-file-style: "stroustrup"
 * End:
 * ex: shiftwidth=4 tabstop=8
 */
