/*                 T E S T _ S C E N E _ T O P O L O G Y . C P P
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 *
 * This library is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public License
 * version 2.1 as published by the Free Software Foundation.
 */
/** @file test_scene_topology.cpp */
#include "common.h"
#include <cstdio>
#include <cmath>
#include "bu/app.h"
#include "bu/file.h"
#include "bu/env.h"
#include "bu/str.h"
#include "ged.h"
#include "ged/database.h"
#include "ged/db_index.h"
#include "ged/event.h"
#include "ged/scene.h"
#include "bv/view_sets.h"
#include "wdb.h"

static int failures = 0;
#define CHECK(condition, message) do { \
    if (!(condition)) { bu_log("FAIL: %s\n", message); ++failures; } \
} while (0)

static struct bv_scene_obj *
find_object(struct ged *gedp, const char *path)
{
    struct bu_ptbl *objects = bv_view_objs(gedp->ged_gvp, BV_DB_OBJS);
    for (size_t i = 0; i < BU_PTBL_LEN(objects); ++i) {
	auto *object = reinterpret_cast<struct bv_scene_obj *>(BU_PTBL_GET(objects, i));
	if (BU_STR_EQUAL(bu_vls_cstr(&object->s_name), path))
	    return object;
    }
    return nullptr;
}

struct removal_observer {
    const struct directory *retired;
    size_t calls = 0;
};

static void
check_retired_directory(struct ged *gedp, const struct ged_event *events, size_t count,
    const struct ged_event_result *UNUSED(result), void *data)
{
    auto *observer = static_cast<removal_observer *>(data);
    for (size_t i = 0; i < count; ++i) {
	if (events[i].kind != GED_EVENT_OBJECT_REMOVED || !events[i].name ||
	    !BU_STR_EQUAL(events[i].name, "leaf.s"))
	    continue;
	++observer->calls;
	struct bu_ptbl *objects = bv_view_objs(gedp->ged_gvp, BV_DB_OBJS);
	for (size_t j = 0; j < BU_PTBL_LEN(objects); ++j) {
	    const auto *object = reinterpret_cast<const struct bv_scene_obj *>(BU_PTBL_GET(objects, j));
	    CHECK(object->dp != observer->retired,
		"application observers cannot see retired native directory handles");
	}
    }
}

static bool
write_pair(struct rt_wdb *writer, bool duplicate)
{
    struct wmember members;
    BU_LIST_INIT(&members.l);
    mat_t matrix = MAT_INIT_IDN;
    MAT_DELTAS(matrix, 1.0, 2.0, 3.0);
    if (!mk_addmember("leaf.s", &members.l, matrix, WMOP_UNION))
	return false;
    if (duplicate) {
	MAT_DELTAS(matrix, 4.0, 5.0, 6.0);
	if (!mk_addmember("leaf.s", &members.l, matrix, WMOP_SUBTRACT))
	    return false;
    }
    return mk_comb(writer, "pair.g", &members.l, 0, nullptr, nullptr, nullptr,
	0, 0, 0, 0, 0, 0, 0) == 0;
}

static void
check_view_lifetimes(struct ged *gedp)
{
    struct ged_scene_clear_request clear;
    ged_scene_clear_request_init(&clear);
    CHECK(ged_scene_clear(gedp, &clear, nullptr) == GED_SCENE_OK,
	"clear before view lifetime checks");
    struct bview *original = gedp->ged_gvp;
    const char *paths[] = {"leaf.s"};
    struct ged_scene_draw_request draw;
    ged_scene_draw_request_init(&draw);
    draw.view = original;
    draw.paths = paths;
    draw.path_count = 1;
    CHECK(ged_scene_draw(gedp, &draw, nullptr) == GED_SCENE_OK,
	"draw the shared scope before retiring an independent view");

    struct bview independent = {};
    bv_init(&independent, &gedp->ged_views);
    bv_set_add_view(&gedp->ged_views, &independent);
    independent.independent = 1;
    draw.view = &independent;
    CHECK(ged_scene_draw(gedp, &draw, nullptr) == GED_SCENE_OK,
	"draw an independent view before detachment");
    bv_set_rm_view(&gedp->ged_views, &independent);
    CHECK(!BU_PTBL_LEN(bv_view_objs(&independent, BV_DB_OBJS)),
	"detachment retires independently owned render geometry");
    CHECK(ged_scene_path_state_get(gedp, original, paths[0], GED_SCENE_DRAW_DEFAULT) ==
	GED_SCENE_PATH_DRAWN, "independent retirement preserves shared coverage");
    bv_free(&independent);
    bv_init(&independent, &gedp->ged_views);
    bv_set_add_view(&gedp->ged_views, &independent);
    independent.independent = 1;
    CHECK(ged_scene_path_state_get(gedp, &independent, paths[0], GED_SCENE_DRAW_DEFAULT) ==
	GED_SCENE_PATH_NOT_DRAWN, "reusing a view address does not inherit retired coverage");
    bv_free(&independent);

    struct bview peer = {};
    bv_init(&peer, &gedp->ged_views);
    bv_set_add_view(&gedp->ged_views, &peer);
    peer.gv_s = original->gv_s;
    int snap_marker = 0;
    bu_ptbl_ins(&original->gv_s->gv_snap_objs, reinterpret_cast<long *>(&snap_marker));
    draw.view = &peer;
    CHECK(ged_scene_draw(gedp, &draw, nullptr) == GED_SCENE_OK,
	"register the second shared rendering view");
    gedp->ged_gvp = &peer;
    bv_free(&peer);
    CHECK(bu_ptbl_locate(&original->gv_s->gv_snap_objs, reinterpret_cast<long *>(&snap_marker)) >= 0,
	"freeing a view preserves externally owned shared settings");
    bu_ptbl_rm(&original->gv_s->gv_snap_objs, reinterpret_cast<long *>(&snap_marker));
    CHECK(gedp->ged_gvp == original && original->gv_release_callback,
	"freeing a shared view selects a surviving owner");
    struct bu_ptbl *objects = bv_view_objs(original, BV_DB_OBJS);
    for (size_t i = 0; i < BU_PTBL_LEN(objects); ++i) {
	const auto *object = reinterpret_cast<const struct bv_scene_obj *>(BU_PTBL_GET(objects, i));
	CHECK(object->s_v == original, "shared render objects do not retain a freed view");
    }
    bv_set_rm_view(&gedp->ged_views, original);
    CHECK(!gedp->ged_gvp, "retiring the last shared view clears the current view");
    struct bview replacement = {};
    bv_init(&replacement, &gedp->ged_views);
    bv_set_add_view(&gedp->ged_views, &replacement);
    gedp->ged_gvp = &replacement;
    struct ged_scene_redraw_request redraw;
    ged_scene_redraw_request_init(&redraw);
    redraw.view = &replacement;
    CHECK(ged_scene_redraw(gedp, &redraw, nullptr) == GED_SCENE_OK &&
	ged_scene_path_state_get(gedp, &replacement, paths[0], GED_SCENE_DRAW_DEFAULT) ==
	GED_SCENE_PATH_DRAWN && BU_PTBL_LEN(bv_view_objs(&replacement, BV_DB_OBJS)),
	"a new shared view realizes retained intent after all old views detach");
    bv_free(&replacement);
    bv_set_add_view(&gedp->ged_views, original);
    gedp->ged_gvp = original;
}

int
main(int argc, const char *argv[])
{
    bu_setprogname(argv[0]);
    char path[MAXPATHLEN] = {0};
    FILE *file = bu_temp_file(path, MAXPATHLEN);
    if (!file)
	return 1;
    std::fclose(file);
    struct rt_wdb *writer = wdb_fopen(path);
    if (!writer)
	return 1;
    point_t center = VINIT_ZERO;
    CHECK(mk_sph(writer, "leaf.s", center, 1.0) == 0 && write_pair(writer, true),
	"create the transformed duplicate fixture");
    db_close(writer->dbip);
    struct bu_vls cache_root = BU_VLS_INIT_ZERO;
    if (argc > 1 && BU_STR_EQUAL(argv[1], "cache-unavailable")) {
	bu_vls_sprintf(&cache_root, "%s.cache", path);
	bu_mkdir(bu_vls_cstr(&cache_root));
	bu_setenv("BU_DIR_CACHE", bu_vls_cstr(&cache_root), 1);
	char blocker[MAXPATHLEN] = {0};
	bu_dir(blocker, MAXPATHLEN, BU_DIR_CACHE, ".Dbi", NULL);
	file = std::fopen(blocker, "wb");
	if (!file)
	    return 1;
	std::fclose(file);
    }
    struct ged *gedp = ged_open("db", path, 1);
    if (!gedp)
	return 1;
    CHECK(ged_scene_initialize(gedp), "initialize native scene realization");
    writer = wdb_dbopen(gedp->dbip, RT_WDB_TYPE_DB_DISK);
    const char *paths[] = {"pair.g"};
    struct ged_scene_draw_request draw;
    ged_scene_draw_request_init(&draw);
    draw.view = gedp->ged_gvp;
    draw.paths = paths;
    draw.path_count = 1;
    draw.style.color_override = 1;
    VSET(draw.style.color, 31, 127, 223);
    draw.style.opacity = 0.35;
    draw.style.line_width = 3;
    CHECK(ged_scene_draw(gedp, &draw, nullptr) == GED_SCENE_OK,
	"draw transformed occurrences with explicit appearance");
    auto *first = find_object(gedp, "pair.g/leaf.s");
    auto *second = find_object(gedp, "pair.g/leaf.s@1");
    CHECK(first && second && EQUAL(first->s_mat[MDX], 1.0) &&
	EQUAL(second->s_mat[MDX], 4.0),
	"rendered instance names and matrices agree with GED child ordering");
    CHECK(first && second && !first->s_soldash && second->s_soldash,
	"ordinary drawing uses the shared index operation labels");
    VSET(center, 10.0, 0.0, 0.0);
    CHECK(mk_sph(writer, "leaf.s", center, 2.0) == 0,
	"replace a primitive without changing its parent topology");
    CHECK(!(ged_db_change_update(gedp) & GED_DB_CHANGE_EFFECT_ERROR),
	"reconcile geometry replacement");
    second = find_object(gedp, "pair.g/leaf.s@1");
    CHECK(second && EQUAL(second->s_os->transparency, draw.style.opacity) &&
	second->s_os->s_line_width == draw.style.line_width &&
	second->s_color[0] == draw.style.color[0] &&
	second->s_color[1] == draw.style.color[1] && second->s_color[2] == draw.style.color[2],
	"geometry regeneration preserves GED-owned appearance");
    CHECK(second && EQUAL(second->bmin[X], 12.0) && EQUAL(second->bmax[X], 16.0),
	"replacement geometry invalidates cached bounds");
    const char *rename[] = {"mv", "pair.g", "renamed.g"};
    CHECK(ged_exec(gedp, 3, rename) == BRLCAD_OK,
	"rename the displayed root");
    (void)ged_db_change_update(gedp);
    CHECK(ged_scene_path_state_get(gedp, gedp->ged_gvp, "renamed.g", GED_SCENE_DRAW_DEFAULT) ==
	GED_SCENE_PATH_DRAWN &&
	ged_scene_path_state_get(gedp, gedp->ged_gvp, "pair.g", GED_SCENE_DRAW_DEFAULT) ==
	GED_SCENE_PATH_NOT_DRAWN,
	"semantic rename retargets retained drawing coverage");
    CHECK(find_object(gedp, "renamed.g/leaf.s@1"),
	"renamed coverage regenerates current renderer handles");
    removal_observer observer{db_lookup(gedp->dbip, "leaf.s", LOOKUP_QUIET), 0};
    const auto token = ged_event_observer_add(gedp, GED_EVENT_OBSERVER_POST_RECONCILE,
	check_retired_directory, &observer);
    const char *kill[] = {"kill", "leaf.s"};
    CHECK(ged_exec(gedp, 2, kill) == BRLCAD_OK && observer.calls > 0,
	"delete the displayed leaf and notify application observers");
    ged_event_observer_remove(gedp, token);
    (void)ged_db_change_update(gedp);
    CHECK(ged_scene_path_state_get(gedp, gedp->ged_gvp, "renamed.g/leaf.s@1",
	GED_SCENE_DRAW_DEFAULT) != GED_SCENE_PATH_NOT_DRAWN,
	"missing numbered references retain symbolic drawing intent");
    struct ged_scene_draw_request missing = draw;
    const char *deleted[] = {"leaf.s"};
    missing.paths = deleted;
    CHECK(ged_scene_draw(gedp, &missing, nullptr) == GED_SCENE_NOT_FOUND,
	"retained name records do not make deleted roots valid fresh draw targets");
    VSET(center, 20.0, 0.0, 0.0);
    CHECK(mk_sph(writer, "leaf.s", center, 3.0) == 0, "recreate the same symbolic leaf name");
    (void)ged_db_change_update(gedp);
    second = find_object(gedp, "renamed.g/leaf.s@1");
    CHECK(second && second->dp == db_lookup(gedp->dbip, "leaf.s", LOOKUP_QUIET) &&
	EQUAL(second->bmin[X], 21.0) && EQUAL(second->bmax[X], 27.0),
	"recreated names use new geometry and current directory handles");
    struct ged_scene_erase_request erase;
    ged_scene_erase_request_init(&erase);
    erase.view = gedp->ged_gvp;
    erase.path = "renamed.g/leaf.s";
    CHECK(ged_scene_erase(gedp, &erase, nullptr) == GED_SCENE_OK &&
	ged_scene_path_state_get(gedp, gedp->ged_gvp, "renamed.g", GED_SCENE_DRAW_DEFAULT) ==
	GED_SCENE_PATH_PARTIALLY_DRAWN,
	"partial erasure retains independent duplicate coverage");
    const char *restore[] = {"mv", "renamed.g", "pair.g"};
    CHECK(ged_exec(gedp, 3, restore) == BRLCAD_OK, "restore the root fixture name");
    (void)ged_db_change_update(gedp);
    CHECK(write_pair(writer, false), "remove the numbered occurrence from the parent");
    /* An ordinary query refreshes the index before the renderer reconciles.
     * Erasure must still work from the retained path's owned identity. */
    CHECK(!ged_db_index_path_exists(gedp, "pair.g/leaf.s@1"),
	"new topology no longer resolves the retired numbered selector");
    erase.path = "pair.g/leaf.s@1";
    CHECK(ged_scene_erase(gedp, &erase, nullptr) == GED_SCENE_OK,
	"owned retained paths remain erasable after their indexed edge disappears");
    (void)ged_db_change_update(gedp);
    CHECK(!find_object(gedp, "pair.g/leaf.s@1"), "erased occurrence leaves no stale renderer object");
    CHECK(mk_sph(writer, "morph.s", center, 1.0) == 0,
	"create a primitive for type-change reconciliation");
    (void)ged_db_change_update(gedp);
    const char *morph[] = {"morph.s"};
    draw.paths = morph;
    CHECK(ged_scene_draw(gedp, &draw, nullptr) == GED_SCENE_OK,
	"retain styled primitive coverage before changing its type");
    struct wmember morph_members;
    BU_LIST_INIT(&morph_members.l);
    CHECK(mk_addmember("leaf.s", &morph_members.l, nullptr, WMOP_UNION) &&
	mk_comb(writer, "morph.s", &morph_members.l, 0, nullptr, nullptr, nullptr,
	    0, 0, 0, 0, 0, 0, 0) == 0, "replace a primitive with a combination");
    auto *type_change = ged_db_change_set_create(gedp, 0);
    CHECK(ged_db_change_set_flags(type_change) & GED_DB_CHANGE_STRUCTURAL,
	"primitive-to-combination replacement publishes structural changes");
    ged_db_change_set_destroy(type_change);
    (void)ged_db_change_update(gedp);
    auto *morphed = find_object(gedp, "morph.s/leaf.s");
    CHECK(morphed && EQUAL(morphed->s_os->transparency, draw.style.opacity) &&
	!find_object(gedp, "morph.s") &&
	ged_scene_paths_visit(gedp, gedp->ged_gvp, GED_SCENE_DRAW_DEFAULT,
	    GED_SCENE_PATHS_REALIZED_OCCURRENCES, nullptr, nullptr) == 1,
	"primitive-to-combination replacement preserves style without a phantom leaf");
    CHECK(mk_sph(writer, "morph.s", center, 2.0) == 0,
	"replace a combination with a primitive");
    type_change = ged_db_change_set_create(gedp, 0);
    CHECK(ged_db_change_set_flags(type_change) & GED_DB_CHANGE_STRUCTURAL,
	"combination-to-primitive replacement publishes structural changes");
    ged_db_change_set_destroy(type_change);
    (void)ged_db_change_update(gedp);
    morphed = find_object(gedp, "morph.s");
    CHECK(morphed && EQUAL(morphed->s_os->transparency, draw.style.opacity) &&
	!find_object(gedp, "morph.s/leaf.s"),
	"combination-to-primitive replacement retires obsolete descendants");
    struct ged_scene_clear_request clear;
    ged_scene_clear_request_init(&clear);
    CHECK(ged_scene_clear(gedp, &clear, nullptr) == GED_SCENE_OK,
	"clear retained coverage before the cyclic fixture");
    CHECK(write_pair(writer, true), "restore duplicate children for nested occurrence drawing");
    struct wmember outer_members;
    BU_LIST_INIT(&outer_members.l);
    mat_t outer_matrix = MAT_INIT_IDN;
    MAT_DELTAS(outer_matrix, 10.0, 0.0, 0.0);
    CHECK(mk_addmember("pair.g", &outer_members.l, outer_matrix, WMOP_UNION),
	"add the first transformed combination occurrence");
    MAT_DELTAS(outer_matrix, 100.0, 0.0, 0.0);
    CHECK(mk_addmember("pair.g", &outer_members.l, outer_matrix, WMOP_UNION) &&
	mk_comb(writer, "outer.g", &outer_members.l, 0, nullptr, nullptr, nullptr,
	    0, 0, 0, 0, 0, 0, 0) == 0, "add the numbered combination occurrence");
    (void)ged_db_change_update(gedp);
    const char *color[] = {"attr", "set", "pair.g", "color", "12/34/56", "inherit", "1"};
    CHECK(ged_exec(gedp, 7, color) == BRLCAD_OK, "set inherited combination appearance");
    (void)ged_db_change_update(gedp);
    const char *outer[] = {"outer.g"};
    draw.paths = outer;
    draw.style.color_override = 0;
    CHECK(ged_scene_draw(gedp, &draw, nullptr) == GED_SCENE_OK &&
	ged_scene_paths_visit(gedp, gedp->ged_gvp, GED_SCENE_DRAW_DEFAULT,
	    GED_SCENE_PATHS_REALIZED_OCCURRENCES, nullptr, nullptr) == 4,
	"numbered combination instances expand their own complete child occurrences");
    const auto *nested_first = find_object(gedp, "outer.g/pair.g/leaf.s");
    const auto *nested_last = find_object(gedp, "outer.g/pair.g@1/leaf.s@1");
    CHECK(nested_first && nested_last && EQUAL(nested_first->s_mat[MDX], 11.0) &&
	EQUAL(nested_last->s_mat[MDX], 104.0),
	"nested occurrence transforms compose through canonical parent records");
    CHECK(nested_first && nested_last && nested_first->s_color[0] == 12 &&
	nested_first->s_color[1] == 34 && nested_first->s_color[2] == 56 &&
	nested_last->s_color[0] == 12 && nested_last->s_color[1] == 34 && nested_last->s_color[2] == 56,
	"canonical attribute caches apply consistently to numbered parent instances");
    CHECK(ged_scene_clear(gedp, &clear, nullptr) == GED_SCENE_OK,
	"clear nested instances before the cyclic fixture");
    struct wmember forward;
    BU_LIST_INIT(&forward.l);
    CHECK(mk_addmember("future.s", &forward.l, nullptr, WMOP_UNION) &&
	mk_comb(writer, "forward.g", &forward.l, 0, nullptr, nullptr, nullptr,
	    0, 0, 0, 0, 0, 0, 0) == 0, "create a forward-reference hierarchy");
    (void)ged_db_change_update(gedp);
    const char *forward_paths[] = {"forward.g"};
    draw.paths = forward_paths;
    CHECK(ged_scene_draw(gedp, &draw, nullptr) == GED_SCENE_OK &&
	ged_scene_path_state_get(gedp, gedp->ged_gvp, "forward.g/future.s", GED_SCENE_DRAW_DEFAULT) ==
	GED_SCENE_PATH_DRAWN, "fresh coverage retains an unresolved referenced leaf");
    CHECK(mk_sph(writer, "future.s", center, 1.0) == 0,
	"resolve a retained forward reference");
    (void)ged_db_change_update(gedp);
    CHECK(find_object(gedp, "forward.g/future.s") &&
	find_object(gedp, "forward.g/future.s")->dp,
	"newly resolved references realize the original drawing intent");
    CHECK(ged_scene_clear(gedp, &clear, nullptr) == GED_SCENE_OK,
	"clear forward references before the cyclic fixture");
    struct wmember first_cycle, second_cycle;
    BU_LIST_INIT(&first_cycle.l);
    BU_LIST_INIT(&second_cycle.l);
    CHECK(mk_addmember("cycle_b.g", &first_cycle.l, nullptr, WMOP_UNION) &&
	mk_addmember("cycle_a.g", &second_cycle.l, nullptr, WMOP_UNION) &&
	mk_addmember("leaf.s", &second_cycle.l, nullptr, WMOP_UNION),
	"build a cycle with a drawable leaf sibling");
    CHECK(mk_comb(writer, "cycle_a.g", &first_cycle.l, 0, nullptr, nullptr, nullptr,
	0, 0, 0, 0, 0, 0, 0) == 0 &&
	mk_comb(writer, "cycle_b.g", &second_cycle.l, 0, nullptr, nullptr, nullptr,
	    0, 0, 0, 0, 0, 0, 0) == 0, "write the cyclic hierarchy");
    (void)ged_db_change_update(gedp);
    const char *cycle[] = {"cycle_a.g"};
    draw.paths = cycle;
    CHECK(ged_scene_draw(gedp, &draw, nullptr) == GED_SCENE_OK,
	"native hierarchy traversal and bounding caches terminate on a cycle");
    struct bu_ptbl *objects = bv_view_objs(gedp->ged_gvp, BV_DB_OBJS);
    for (size_t i = 0; i < BU_PTBL_LEN(objects); ++i) {
	const auto *object = reinterpret_cast<const struct bv_scene_obj *>(BU_PTBL_GET(objects, i));
	CHECK(!object->have_bbox ||
	    (std::isfinite(object->bmin[X]) && std::isfinite(object->bmax[X])),
	    "cyclic placeholders do not publish non-finite bounding boxes");
    }
    const size_t realized = BU_PTBL_LEN(objects);
    auto *unreadable = db_lookup(gedp->dbip, "pair.g", LOOKUP_QUIET);
    const auto readable_address = unreadable->d_addr;
    unreadable->d_addr = RT_DIR_PHONY_ADDR;
    struct ged_event failed_change;
    ged_event_init(&failed_change);
    failed_change.kind = GED_EVENT_COMB_TREE_CHANGED;
    failed_change.name = "pair.g";
    (void)ged_event_publish(gedp, &failed_change, 1, nullptr);
    CHECK((ged_db_change_update(gedp) & GED_DB_CHANGE_EFFECT_ERROR) &&
	BU_PTBL_LEN(objects) == realized,
	"failed index preparation preserves rendering and leaves reconciliation pending");
    unreadable->d_addr = readable_address;
    CHECK(!(ged_db_change_update(gedp) & GED_DB_CHANGE_EFFECT_ERROR) &&
	BU_PTBL_LEN(objects) == realized,
	"repair retries native reconciliation without another event");
    check_view_lifetimes(gedp);
    ged_close(gedp);
    if (bu_vls_strlen(&cache_root))
	bu_dirclear(bu_vls_cstr(&cache_root));
    bu_vls_free(&cache_root);
    bu_file_delete(path);
    return failures ? 1 : 0;
}
