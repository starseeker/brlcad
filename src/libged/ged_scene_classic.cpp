/*            G E D _ S C E N E _ C L A S S I C . C P P
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 *
 * This library is free software; you can redistribute it and/or modify it
 * under the terms of the GNU Lesser General Public License version 2.1.
 */
/** @file ged_scene_classic.cpp */

#include "common.h"

#include "ged.h"
#include "./dbi.h"
#include "./ged_private.h"

GedSceneBackend *
ged_scene_classic_create_private(struct ged *gedp)
{
    return new DbiState(gedp);
}

size_t
DbiState::visit(ged_view_context *view, enum ged_scene_draw_mode mode,
	enum ged_scene_path_listing listing, ged_scene_path_func_t callback, void *client_data)
{
    BViewState *view_state = get_view_state(view);
    if (!view_state)
	return 0;
    const bool collapse = listing == GED_SCENE_PATHS_DRAW_INTENTS;
    if (!callback)
	return view_state->count_drawn_paths(static_cast<int>(mode), collapse);
    size_t count = 0;
    for (const std::string &path :
	    view_state->list_drawn_paths(static_cast<int>(mode), collapse)) {
	count++;
	if (!callback(path.c_str(), client_data))
	    break;
    }
    return count;
}

int
DbiState::color(const char *path, struct bu_color *out)
{
    auto ids = digest_path(path);
    return ids.empty() ? 0 : path_color(out, ids);
}

bool
DbiState::bounds(ged_view_context *view, point_t lo, point_t hi)
{
    VSETALL(lo, INFINITY);
    VSETALL(hi, -INFINITY);
    auto include = [&](const struct bv_scene_obj *obj) {
	point_t corner;
	VSETALL(corner, obj->s_size);
	point_t lower, upper;
	VSUB2(lower, obj->s_center, corner);
	VADD2(upper, obj->s_center, corner);
	VMIN(lo, lower);
	VMAX(hi, upper);
    };
    for (int flags : {BV_DB_OBJS, BV_DB_OBJS | BV_LOCAL_OBJS}) {
	auto *objects = bv_view_objs(view, flags);
	if (!objects)
	    continue;
	for (size_t i = 0; i < BU_PTBL_LEN(objects); ++i) {
	    auto *obj = (struct bv_scene_obj *)BU_PTBL_GET(objects, i);
	    if (!BU_PTBL_LEN(&obj->children))
		include(obj);
	    for (size_t j = 0; j < BU_PTBL_LEN(&obj->children); ++j)
		include((struct bv_scene_obj *)BU_PTBL_GET(&obj->children, j));
	}
    }
    return lo[X] <= hi[X];
}

bool
DbiState::autoview(ged_view_context *view, double factor, bool all, const point_t lo, const point_t hi)
{
    if (lo && hi)
	bv_autoview_bounds(view, factor, lo, hi);
    else
	bv_autoview(view, factor, all);
    return true;
}

static int
ged_scene_suppress_autoview(struct bview *view, int autoview)
{
    if (!autoview)
	return 1;

    struct bu_ptbl *database_objects = bv_view_objs(view, BV_DB_OBJS);
    struct bu_ptbl *local_database_objects = bv_view_objs(view,
	BV_DB_OBJS | BV_LOCAL_OBJS);
    struct bu_ptbl *view_objects = bv_view_objs(view, BV_VIEW_OBJS);
    struct bu_ptbl *local_view_objects = bv_view_objs(view,
	BV_VIEW_OBJS | BV_LOCAL_OBJS);
    const int empty = (!database_objects || !BU_PTBL_LEN(database_objects)) &&
	(!local_database_objects || !BU_PTBL_LEN(local_database_objects)) &&
	(!view_objects || !BU_PTBL_LEN(view_objects)) &&
	(!local_view_objects || !BU_PTBL_LEN(local_view_objects));
    return empty ? 0 : 1;
}

int
DbiState::draw(const struct ged_scene_draw_request &request)
{
    auto *view = request.view;
    const auto draw_mode = request.style.draw_mode;
    struct bv_obj_settings settings = BV_OBJ_SETTINGS_INIT;
    settings.s_dmode = static_cast<int>(draw_mode);
    settings.transparency = request.style.opacity;
    settings.color_override = request.style.color_override;
    settings.color[0] = request.style.color[0];
    settings.color[1] = request.style.color[1];
    settings.color[2] = request.style.color[2];
    settings.s_line_width = request.style.line_width;
    settings.mixed_modes = request.style.mixed_modes;
    settings.draw_solid_lines_only = (request.style.flags &
	GED_SCENE_STYLE_SOLID_LINES_ONLY) ? 1 : 0;
    settings.draw_non_subtract_only = (request.style.flags &
	GED_SCENE_STYLE_NON_SUBTRACT_ONLY) ? 1 : 0;
    BViewState *scope = get_view_state(view);
    if (!scope)
	return -1;
    std::unordered_set<struct bview *> views;
    if (view->independent) {
	views.insert(view);
    } else {
	const auto *all = bv_set_views(&gedp->ged_views);
	for (size_t i = 0; i < BU_PTBL_LEN(all); ++i) {
	    auto *candidate = reinterpret_cast<struct bview *>(BU_PTBL_GET(all, i));
	    if (!candidate->independent && get_view_state(candidate) == scope)
		views.insert(candidate);
	}
    }
    if (views.empty())
	return -1;
    for (size_t i = 0; i < request.path_count; ++i)
	scope->add_path(request.paths[i]);
    const auto effects = scope->redraw(&settings, views,
	    ged_scene_suppress_autoview(view, request.autoview));
    return (effects & GED_DBISTATE_VIEW_CHANGE) != 0;
}

int
DbiState::erase(const struct ged_scene_erase_request &request)
{
    auto *view_state = get_view_state(request.view);
    if (!view_state)
	return -1;
    const char *path = request.path;
    view_state->erase_path(static_cast<int>(request.draw_mode), 1, &path);
    return 0;
}

enum ged_scene_path_state
DbiState::state_ids(ged_view_context *view, const unsigned long long *ids,
	size_t count, enum ged_scene_draw_mode mode)
{
    auto *view_state = get_view_state(view);
    if (!view_state)
	return GED_SCENE_PATH_NOT_DRAWN;

    std::vector<unsigned long long> path_ids(ids, ids + count);
    const unsigned long long hash = path_hash(path_ids, 0);
    const int state = view_state->is_hdrawn(static_cast<int>(mode), hash);
    if (state == 1)
	return GED_SCENE_PATH_DRAWN;
    if (state == 2)
	return GED_SCENE_PATH_PARTIALLY_DRAWN;
    return GED_SCENE_PATH_NOT_DRAWN;
}

enum ged_scene_path_state
DbiState::state(ged_view_context *view, const char *path, enum ged_scene_draw_mode mode)
{
    auto ids = digest_path(path, false);
    return ids.empty() ? GED_SCENE_PATH_NOT_DRAWN : state_ids(view, ids.data(), ids.size(), mode);
}

int
DbiState::update(const struct ged_scene_redraw_request &request, bool regenerate, size_t &groups)
{
    BViewState *requested_state = request.view ? get_view_state(request.view) : nullptr;
    if (request.view && !requested_state)
	return -GED_SCENE_NOT_FOUND;

    std::unordered_map<BViewState *, std::unordered_set<struct bview *>>
	view_groups;
    struct bu_ptbl *views = bv_set_views(&gedp->ged_views);
    for (size_t i = 0; i < BU_PTBL_LEN(views); i++) {
	struct bview *view = reinterpret_cast<struct bview *>(
	    BU_PTBL_GET(views, i));
	BViewState *view_state = get_view_state(view);
	if (!view_state || (requested_state && view_state != requested_state))
	    continue;
	view_groups[view_state].insert(view);
    }

    int changed = 0;
    const bool force = regenerate || request.path_count;
    for (auto &view_group : view_groups) {
	const auto effects = force ? view_group.first->refresh(view_group.second,
	    request.paths, request.path_count) : view_group.first->redraw(nullptr, view_group.second, 1);
	if (effects & GED_DBISTATE_VIEW_CHANGE)
	    changed = 1;
    }
    groups = view_groups.size();
    return changed;
}

int
DbiState::clear(ged_view_context *view)
{
    auto *scope = view ? get_view_state(view) : nullptr;
    if (view && !scope)
	return -1;
    bool changed = scope ? scope->clear() : clear_views();
    auto clear_geometry = [&](struct bview *target, int flags) {
	const auto *objects = bv_view_objs(target, flags);
	changed |= objects && BU_PTBL_LEN(objects);
	if (!bv_clear(target, flags))
	    target->gv_s->gv_cleared = 1;
    };
    if (view) {
	clear_geometry(view, BV_DB_OBJS | (view->independent ? BV_LOCAL_OBJS : 0));
    } else {
	const auto *views = bv_set_views(&gedp->ged_views);
	for (size_t row = 0; row < BU_PTBL_LEN(views); ++row) {
	    auto *target = reinterpret_cast<struct bview *>(BU_PTBL_GET(views, row));
	    clear_geometry(target, BV_DB_OBJS);
	    if (!target->independent)
		clear_geometry(target, BV_DB_OBJS | BV_LOCAL_OBJS);
	}
    }
    return changed;
}
