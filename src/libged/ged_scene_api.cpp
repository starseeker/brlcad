/*                  G E D _ S C E N E _ A P I . C P P
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 *
 * This library is free software; you can redistribute it and/or modify it
 * under the terms of the GNU Lesser General Public License version 2.1.
 */
/** @file ged_scene_api.cpp */

#include "common.h"

#include <algorithm>
#include <climits>
#include "bv/util.h"
#include <new>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "ged.h"
#include "ged/database.h"
#include "ged/db_index.h"
#include "ged/scene_snapshot.h"

#include "./dbi.h"
#include "./ged_private.h"

struct ged_scene_result {
    enum ged_scene_status status = GED_SCENE_OK;
    int changed = 0;
    size_t group_count = 0;
    size_t shape_count = 0;
    size_t conflict_count = 0;
    uint64_t revision_before = 0;
    uint64_t revision_after = 0;
    std::vector<std::string> paths;
    std::string diagnostic;
};

struct ged_scene_delta {
    enum ged_scene_delta_kind kind = GED_SCENE_DELTA_UNKNOWN;
    ged_view_context *view = NULL;
    std::vector<std::string> paths;
    int affects_all = 0;
    size_t group_count = 0;
    size_t shape_count = 0;
    int presentation_only = 0;
    uint64_t revision_before = 0;
    uint64_t revision_after = 0;
    std::string diagnostic;
};

static DbiState *
ged_scene_renderer(const struct ged *gedp)
{
    return gedp && gedp->i && gedp->i->i ? gedp->i->i->scene_renderer : nullptr;
}

static BViewState *
ged_scene_view_state(struct ged *gedp, ged_view_context *view)
{
    auto *renderer = ged_scene_renderer(gedp);
    return renderer && view ? renderer->get_view_state(view) : nullptr;
}

static void
ged_scene_result_reset(struct ged_scene_result *result)
{
    if (!result)
	return;
    *result = ged_scene_result();
}

static void
ged_scene_result_fail(struct ged_scene_result *result,
	enum ged_scene_status status, const char *diagnostic)
{
    if (!result)
	return;
    result->status = status;
    result->diagnostic = diagnostic ? diagnostic : "";
}

static int
ged_scene_request_supported(const struct ged_scene_draw_request *request)
{
    if (!request)
	return 0;
    const struct ged_scene_style *style = &request->style;
    const struct ged_scene_realization_policy *realization =
	&request->realization;
    const unsigned int supported_flags = GED_SCENE_STYLE_SOLID_LINES_ONLY |
	GED_SCENE_STYLE_NON_SUBTRACT_ONLY;
    return style->draw_mode >= GED_SCENE_DRAW_DEFAULT &&
	style->draw_mode <= GED_SCENE_DRAW_EVALUATED_POINTS &&
	style->opacity >= 0.0 && style->opacity <= 1.0 &&
	style->line_width > 0 && !(style->flags & ~supported_flags) &&
	realization->mode == GED_SCENE_REALIZE_AUTO && !realization->strict;
}

static void
ged_scene_publish(struct ged *gedp, enum ged_scene_delta_kind kind,
	ged_view_context *view, const std::vector<std::string> &paths,
	uint64_t revision_before, uint64_t revision_after)
{
    if (!gedp || !gedp->i || !gedp->i->i ||
	(paths.empty() && kind != GED_SCENE_DELTA_REDRAW && kind != GED_SCENE_DELTA_CLEAR))
	return;

    struct ged_scene_delta delta;
    delta.kind = kind;
    delta.presentation_only = kind == GED_SCENE_DELTA_STYLE || kind == GED_SCENE_DELTA_VISIBILITY;
    delta.view = view;
    delta.paths = paths;
    delta.affects_all = paths.empty() ? 1 : 0;
    delta.revision_before = revision_before;
    delta.revision_after = revision_after;

    Ged_Internal *internal = gedp->i->i;
    std::vector<ged_scene_observer_token> observers;
    observers.reserve(internal->scene_observers.size());
    for (const auto &observer : internal->scene_observers)
	observers.push_back(observer.first);

    for (ged_scene_observer_token token : observers) {
	auto observer = internal->scene_observers.find(token);
	if (observer != internal->scene_observers.end() &&
	    observer->second.first)
	    observer->second.first(gedp, &delta, observer->second.second);
    }
}

void
ged_scene_style_init(struct ged_scene_style *style)
{
    if (!style)
	return;
    style->draw_mode = GED_SCENE_DRAW_DEFAULT;
    style->opacity = 1.0;
    style->color[0] = 255;
    style->color[1] = 0;
    style->color[2] = 0;
    style->color_override = 0;
    style->line_width = 1;
    style->mixed_modes = 0;
    style->flags = 0;
}

void
ged_scene_realization_policy_init(struct ged_scene_realization_policy *policy)
{
    if (!policy)
	return;
    policy->mode = GED_SCENE_REALIZE_AUTO;
    policy->strict = 0;
}

void
ged_scene_draw_request_init(struct ged_scene_draw_request *request)
{
    if (!request)
	return;
    request->view = NULL;
    request->paths = NULL;
    request->path_count = 0;
    ged_scene_style_init(&request->style);
    ged_scene_realization_policy_init(&request->realization);
    request->autoview = 0;
}

void
ged_scene_erase_request_init(struct ged_scene_erase_request *request)
{
    if (!request)
	return;
    request->view = NULL;
    request->path = NULL;
    request->match = GED_SCENE_ERASE_EXACT;
    request->draw_mode = GED_SCENE_DRAW_DEFAULT;
}

void
ged_scene_redraw_request_init(struct ged_scene_redraw_request *request)
{
    if (!request)
	return;
    request->view = NULL;
    request->paths = NULL;
    request->path_count = 0;
}

void
ged_scene_clear_request_init(struct ged_scene_clear_request *request)
{
    if (!request)
	return;
    request->view = nullptr;
    request->scope = GED_SCENE_CLEAR_ALL;
}

struct ged_scene_result *
ged_scene_result_create(void)
{
    return new (std::nothrow) struct ged_scene_result;
}

void
ged_scene_result_clear(struct ged_scene_result *result)
{
    ged_scene_result_reset(result);
}

void
ged_scene_result_destroy(struct ged_scene_result *result)
{
    delete result;
}

enum ged_scene_status
ged_scene_result_status(const struct ged_scene_result *result)
{
    return result ? result->status : GED_SCENE_INVALID;
}

int
ged_scene_result_changed(const struct ged_scene_result *result)
{
    return result ? result->changed : 0;
}

size_t
ged_scene_result_path_count(const struct ged_scene_result *result)
{
    return result ? result->paths.size() : 0;
}

const char *
ged_scene_result_path_at(const struct ged_scene_result *result, size_t index)
{
    return result && index < result->paths.size() ?
	result->paths[index].c_str() : NULL;
}

size_t
ged_scene_result_group_count(const struct ged_scene_result *result)
{
    return result ? result->group_count : 0;
}

size_t
ged_scene_result_shape_count(const struct ged_scene_result *result)
{
    return result ? result->shape_count : 0;
}

size_t
ged_scene_result_conflict_count(const struct ged_scene_result *result)
{
    return result ? result->conflict_count : 0;
}

uint64_t
ged_scene_result_revision_before(const struct ged_scene_result *result)
{
    return result ? result->revision_before : 0;
}

uint64_t
ged_scene_result_revision_after(const struct ged_scene_result *result)
{
    return result ? result->revision_after : 0;
}

const char *
ged_scene_result_diagnostic(const struct ged_scene_result *result)
{
    return result ? result->diagnostic.c_str() : "";
}

static int
ged_scene_available_on_owner(const struct ged *gedp)
{
    return ged_scene_renderer(gedp) != nullptr;
}

static int
ged_scene_initialize_on_owner(struct ged *gedp)
{
    if (!gedp || !gedp->dbip)
	return 0;

    gedp->new_cmd_forms = 1;
    ged_dbi_state_create_private(gedp);
    return ged_scene_available_on_owner(gedp);
}

static size_t
ged_scene_paths_visit_on_owner(struct ged *gedp, ged_view_context *view,
	enum ged_scene_draw_mode mode, enum ged_scene_path_listing listing,
	ged_scene_path_func_t callback, void *client_data)
{
    BViewState *view_state = ged_scene_view_state(gedp, view);
    if (!view_state || mode < GED_SCENE_DRAW_DEFAULT ||
	mode > GED_SCENE_DRAW_EVALUATED_POINTS ||
	(listing != GED_SCENE_PATHS_DRAW_INTENTS &&
	 listing != GED_SCENE_PATHS_REALIZED_OCCURRENCES))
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

static int
ged_scene_path_append(const char *path, void *data)
{
    bu_vls_printf(static_cast<struct bu_vls *>(data), "%s\n", path);
    return 1;
}

size_t
ged_scene_paths_append(struct ged *gedp, ged_view_context *view,
	enum ged_scene_draw_mode mode, enum ged_scene_path_listing listing,
	struct bu_vls *result)
{
    return result ? ged_scene_paths_visit(gedp, view, mode, listing,
	ged_scene_path_append, result) : 0;
}

static int
ged_scene_path_color_on_owner(struct ged *gedp, const char *path,
	struct bu_color *color)
{
    if (!ged_scene_available_on_owner(gedp) || !path || !path[0] || !color)
	return 0;
    DbiState *dbis = ged_scene_renderer(gedp);
    std::vector<unsigned long long> ids = dbis->digest_path(path);
    return ids.empty() ? 0 : dbis->path_color(color, ids);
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

static int
ged_scene_draw_backend_on_owner(struct ged *gedp, struct bview *view,
	struct bv_obj_settings *settings, int argc, const char **argv,
	int autoview, unsigned long long &effects)
{
    if (!ged_scene_available_on_owner(gedp) || !view || !settings || argc < 0 ||
	(argc && !argv))
	return BRLCAD_ERROR;

    DbiState *dbis = ged_scene_renderer(gedp);
    const int suppress_autoview = ged_scene_suppress_autoview(view, autoview);
    if (view->independent) {
	BViewState *view_state = dbis->get_view_state(view);
	if (!view_state)
	    return BRLCAD_ERROR;
	for (int i = 0; i < argc; i++)
	    view_state->add_path(argv[i]);
	std::unordered_set<struct bview *> views = {view};
	effects |= view_state->redraw(settings, views, suppress_autoview);
	return BRLCAD_OK;
    }

    std::unordered_map<BViewState *, std::unordered_set<struct bview *>>
	view_groups;
    struct bu_ptbl *views = bv_set_views(&gedp->ged_views);
    for (size_t i = 0; i < BU_PTBL_LEN(views); i++) {
	struct bview *candidate = reinterpret_cast<struct bview *>(
	    BU_PTBL_GET(views, i));
	if (candidate->independent)
	    continue;
	BViewState *view_state = dbis->get_view_state(candidate);
	if (view_state)
	    view_groups[view_state].insert(candidate);
    }
    for (auto &view_group : view_groups) {
	for (int i = 0; i < argc; i++)
	    view_group.first->add_path(argv[i]);
	effects |= view_group.first->redraw(settings, view_group.second,
	    suppress_autoview);
    }
    return BRLCAD_OK;
}

static int
ged_scene_erase_backend_on_owner(struct ged *gedp, struct bview *view,
	int mode, int argc, const char **argv)
{
    BViewState *view_state = ged_scene_view_state(gedp, view);
    if (!view_state)
	return BRLCAD_ERROR;
    view_state->erase_path(mode, argc, argv);
    return BRLCAD_OK;
}

static enum ged_scene_path_state
ged_scene_path_state_ids_on_owner(struct ged *gedp, ged_view_context *view,
	const unsigned long long *ids, size_t count,
	enum ged_scene_draw_mode mode)
{
    BViewState *view_state = ged_scene_view_state(gedp, view);
    if (!view_state || !ids || !count || mode < GED_SCENE_DRAW_DEFAULT ||
	mode > GED_SCENE_DRAW_EVALUATED_POINTS)
	return GED_SCENE_PATH_NOT_DRAWN;

    DbiState *dbis = ged_scene_renderer(gedp);
    std::vector<unsigned long long> path_ids(ids, ids + count);
    const unsigned long long path_hash = dbis->path_hash(path_ids, 0);
    const int state = view_state->is_hdrawn(static_cast<int>(mode), path_hash);
    if (state == 1)
	return GED_SCENE_PATH_DRAWN;
    if (state == 2)
	return GED_SCENE_PATH_PARTIALLY_DRAWN;
    return GED_SCENE_PATH_NOT_DRAWN;
}

static enum ged_scene_path_state
ged_scene_path_state_get_on_owner(struct ged *gedp, ged_view_context *view,
	const char *path, enum ged_scene_draw_mode mode)
{
    auto *dbis = ged_scene_renderer(gedp);
    if (!dbis || !path || !path[0])
	return GED_SCENE_PATH_NOT_DRAWN;
    std::vector<unsigned long long> ids = dbis->digest_path(path, false);
    return ids.empty() ? GED_SCENE_PATH_NOT_DRAWN :
	ged_scene_path_state_ids_on_owner(gedp, view, ids.data(), ids.size(), mode);
}

static uint64_t
ged_scene_revision_on_owner(const struct ged *gedp)
{
    return gedp && gedp->i && gedp->i->i ? gedp->i->i->scene_revision : 0;
}

static enum ged_scene_status
ged_scene_draw_on_owner(struct ged *gedp, const struct ged_scene_draw_request *request,
	struct ged_scene_result *result)
{
    ged_scene_result_reset(result);
    if (!ged_scene_available_on_owner(gedp) || !request || !request->view ||
	!request->paths || !request->path_count ||
	request->path_count > static_cast<size_t>(INT_MAX) ||
	!ged_scene_request_supported(request)) {
	ged_scene_result_fail(result, GED_SCENE_INVALID,
	    "unsupported or invalid draw request");
	return GED_SCENE_INVALID;
    }

    if (ged_db_change_reconcile(gedp) & GED_DB_CHANGE_EFFECT_ERROR) {
	ged_scene_result_fail(result, GED_SCENE_ERROR, "database reconciliation failed");
	return GED_SCENE_ERROR;
    }
    const uint64_t revision_before = ged_scene_revision_on_owner(gedp);
    if (result)
	result->revision_before = revision_before;
    const enum ged_scene_draw_mode draw_mode =
	request->style.draw_mode == GED_SCENE_DRAW_DEFAULT ?
	GED_SCENE_DRAW_WIRE : request->style.draw_mode;
    std::vector<enum ged_scene_path_state> before(request->path_count);
    std::vector<const char *> paths;
    paths.reserve(request->path_count);
    for (size_t i = 0; i < request->path_count; i++) {
	if (!request->paths[i] || !request->paths[i][0]) {
	    ged_scene_result_fail(result, GED_SCENE_INVALID,
		"draw path is empty");
	    return GED_SCENE_INVALID;
	}
	ged_db_index_id root = 0;
	struct ged_db_index_record record = {};
	if (!ged_db_index_path_resolve(gedp, request->paths[i], &root, 1) ||
	    !ged_db_index_record_get(gedp, root, &record) || !record.dp || record.is_instance) {
	    ged_scene_result_fail(result, GED_SCENE_NOT_FOUND,
		"draw path was not found");
	    return GED_SCENE_NOT_FOUND;
	}
	before[i] = ged_scene_path_state_get_on_owner(gedp, request->view,
	    request->paths[i], draw_mode);
	paths.push_back(request->paths[i]);
    }

    struct bv_obj_settings settings = BV_OBJ_SETTINGS_INIT;
    settings.s_dmode = static_cast<int>(draw_mode);
    settings.transparency = request->style.opacity;
    settings.color_override = request->style.color_override;
    settings.color[0] = request->style.color[0];
    settings.color[1] = request->style.color[1];
    settings.color[2] = request->style.color[2];
    settings.s_line_width = request->style.line_width;
    settings.mixed_modes = request->style.mixed_modes;
    settings.draw_solid_lines_only = (request->style.flags &
	GED_SCENE_STYLE_SOLID_LINES_ONLY) ? 1 : 0;
    settings.draw_non_subtract_only = (request->style.flags &
	GED_SCENE_STYLE_NON_SUBTRACT_ONLY) ? 1 : 0;
    unsigned long long effects = 0;
    const int ret = ged_scene_draw_backend_on_owner(gedp, request->view,
	&settings, static_cast<int>(paths.size()), paths.data(),
	request->autoview, effects);
    if (ret != BRLCAD_OK) {
	ged_scene_result_fail(result, GED_SCENE_ERROR, "draw command failed");
	return GED_SCENE_ERROR;
    }

    std::vector<std::string> changed_paths;
    for (size_t i = 0; i < request->path_count; i++) {
	if ((effects & GED_DBISTATE_VIEW_CHANGE) ||
	    ged_scene_path_state_get_on_owner(gedp, request->view, request->paths[i],
		draw_mode) != before[i])
	    changed_paths.emplace_back(request->paths[i]);
    }
    const uint64_t revision_after = changed_paths.empty() ? revision_before :
	++gedp->i->i->scene_revision;
    if (result) {
	result->changed = changed_paths.empty() ? 0 : 1;
	result->paths = changed_paths;
	result->revision_after = revision_after;
    }
    ged_scene_publish(gedp, GED_SCENE_DELTA_DRAW, request->view,
	changed_paths, revision_before, revision_after);
    return GED_SCENE_OK;
}

static enum ged_scene_status
ged_scene_erase_on_owner(struct ged *gedp,
	const struct ged_scene_erase_request *request,
	struct ged_scene_result *result)
{
    ged_scene_result_reset(result);
    if (!ged_scene_available_on_owner(gedp) || !request || !request->view ||
	!request->path || !request->path[0] ||
	(request->match != GED_SCENE_ERASE_EXACT && request->match != GED_SCENE_ERASE_SUBTREE) ||
	request->draw_mode < GED_SCENE_DRAW_DEFAULT ||
	request->draw_mode > GED_SCENE_DRAW_EVALUATED_POINTS) {
	ged_scene_result_fail(result, GED_SCENE_INVALID,
	    "unsupported or invalid erase request");
	return GED_SCENE_INVALID;
    }

    const enum ged_scene_path_state before = ged_scene_path_state_get_on_owner(gedp,
	request->view, request->path, request->draw_mode);
    if (before == GED_SCENE_PATH_NOT_DRAWN &&
	!ged_db_index_path_exists(gedp, request->path)) {
	ged_scene_result_fail(result, GED_SCENE_NOT_FOUND,
	    "erase path was not found");
	return GED_SCENE_NOT_FOUND;
    }
    const uint64_t revision_before = ged_scene_revision_on_owner(gedp);
    if (result)
	result->revision_before = revision_before;
    const char *paths[] = {request->path};
    const int ret = ged_scene_erase_backend_on_owner(gedp, request->view,
	static_cast<int>(request->draw_mode), 1, paths);
    if (ret != BRLCAD_OK) {
	ged_scene_result_fail(result, GED_SCENE_ERROR, "erase command failed");
	return GED_SCENE_ERROR;
    }

    std::vector<std::string> changed_paths;
    if (ged_scene_path_state_get_on_owner(gedp, request->view, request->path,
	    request->draw_mode) != before)
	changed_paths.emplace_back(request->path);
    const uint64_t revision_after = changed_paths.empty() ? revision_before :
	++gedp->i->i->scene_revision;
    if (result) {
	result->changed = changed_paths.empty() ? 0 : 1;
	result->paths = changed_paths;
	result->revision_after = revision_after;
    }
    ged_scene_publish(gedp, GED_SCENE_DELTA_ERASE, request->view,
	changed_paths, revision_before, revision_after);
    return GED_SCENE_OK;
}

static enum ged_scene_status
ged_scene_update_on_owner(struct ged *gedp,
	const struct ged_scene_redraw_request *request,
	struct ged_scene_result *result, bool regenerate)
{
    ged_scene_result_reset(result);
    if (!ged_scene_available_on_owner(gedp) || !request ||
	(request->path_count && !request->paths)) {
	ged_scene_result_fail(result, GED_SCENE_INVALID,
	    "scene unavailable or redraw request invalid");
	return GED_SCENE_INVALID;
    }
    for (size_t index = 0; index < request->path_count; ++index) {
	if (!ged_db_index_path_exists(gedp, request->paths[index])) {
	    ged_scene_result_fail(result, GED_SCENE_NOT_FOUND, "redraw path was not found");
	    return GED_SCENE_NOT_FOUND;
	}
    }

    DbiState *dbis = ged_scene_renderer(gedp);
    const unsigned int refresh_effects = ged_db_change_reconcile(gedp);
    if (refresh_effects & GED_DB_CHANGE_EFFECT_ERROR) {
	ged_scene_result_fail(result, GED_SCENE_ERROR, "database reconciliation failed");
	return GED_SCENE_ERROR;
    }
    BViewState *requested_state = request->view ?
	dbis->get_view_state(request->view) : NULL;
    if (request->view && !requested_state) {
	ged_scene_result_fail(result, GED_SCENE_NOT_FOUND,
	    "redraw view was not found");
	return GED_SCENE_NOT_FOUND;
    }

    std::unordered_map<BViewState *, std::unordered_set<struct bview *>>
	view_groups;
    struct bu_ptbl *views = bv_set_views(&gedp->ged_views);
    for (size_t i = 0; i < BU_PTBL_LEN(views); i++) {
	struct bview *view = reinterpret_cast<struct bview *>(
	    BU_PTBL_GET(views, i));
	BViewState *view_state = dbis->get_view_state(view);
	if (!view_state || (requested_state && view_state != requested_state))
	    continue;
	view_groups[view_state].insert(view);
    }

    const uint64_t revision_before = ged_scene_revision_on_owner(gedp);
    int changed = (refresh_effects & GED_DB_CHANGE_EFFECT_VIEW) ? 1 : 0;
    const bool force = regenerate || request->path_count;
    for (auto &view_group : view_groups) {
	const auto effects = force ? view_group.first->refresh(view_group.second,
	    request->paths, request->path_count) : view_group.first->redraw(nullptr, view_group.second, 1);
	if (effects & GED_DBISTATE_VIEW_CHANGE)
	    changed = 1;
    }
    const uint64_t revision_after = changed ?
	++gedp->i->i->scene_revision : revision_before;
    if (result) {
	result->changed = changed;
	result->group_count = view_groups.size();
	result->revision_before = revision_before;
	result->revision_after = revision_after;
    }
    if (changed) {
	const std::vector<std::string> paths;
	ged_scene_publish(gedp, GED_SCENE_DELTA_REDRAW, request->view, paths,
	    revision_before, revision_after);
    }
    return GED_SCENE_OK;
}

enum ged_scene_delta_kind
ged_scene_delta_kind(const struct ged_scene_delta *delta)
{
    return delta ? delta->kind : GED_SCENE_DELTA_UNKNOWN;
}

ged_view_context *
ged_scene_delta_view(const struct ged_scene_delta *delta)
{
    return delta ? delta->view : NULL;
}

size_t
ged_scene_delta_path_count(const struct ged_scene_delta *delta)
{
    return delta ? delta->paths.size() : 0;
}

const char *
ged_scene_delta_path_at(const struct ged_scene_delta *delta, size_t index)
{
    return delta && index < delta->paths.size() ?
	delta->paths[index].c_str() : NULL;
}

int
ged_scene_delta_affects_all(const struct ged_scene_delta *delta)
{
    return delta ? delta->affects_all : 0;
}

size_t
ged_scene_delta_group_count(const struct ged_scene_delta *delta)
{
    return delta ? delta->group_count : 0;
}

size_t
ged_scene_delta_shape_count(const struct ged_scene_delta *delta)
{
    return delta ? delta->shape_count : 0;
}

int
ged_scene_delta_is_presentation_only(const struct ged_scene_delta *delta)
{
    return delta ? delta->presentation_only : 0;
}

uint64_t
ged_scene_delta_revision_before(const struct ged_scene_delta *delta)
{
    return delta ? delta->revision_before : 0;
}

uint64_t
ged_scene_delta_revision_after(const struct ged_scene_delta *delta)
{
    return delta ? delta->revision_after : 0;
}

const char *
ged_scene_delta_diagnostic(const struct ged_scene_delta *delta)
{
    return delta ? delta->diagnostic.c_str() : "";
}

static ged_scene_observer_token
ged_scene_observer_add_on_owner(struct ged *gedp, ged_scene_observer_func_t callback,
	void *client_data)
{
    if (!gedp || !gedp->i || !gedp->i->i || !callback)
	return 0;
    Ged_Internal *internal = gedp->i->i;
    const ged_scene_observer_token token = internal->scene_next_observer++;
    internal->scene_observers[token] = std::make_pair(callback, client_data);
    return token;
}

static int
ged_scene_observer_remove_on_owner(struct ged *gedp, ged_scene_observer_token token)
{
    if (!gedp || !gedp->i || !gedp->i->i || !token)
	return 0;
    return gedp->i->i->scene_observers.erase(token) ? 1 : 0;
}

template <typename Work>
static bool
ged_scene_invoke(struct ged *gedp, Work &work)
{
    return ged_exec_owner_invoke(gedp, [](void *data) -> int {
	(*static_cast<Work *>(data))();
	return BRLCAD_OK;
    }, &work) == BRLCAD_OK;
}

template <typename Value, typename Work>
static Value
ged_scene_owner_query(struct ged *gedp, Value fallback, Work query)
{
    Value value = fallback;
    auto work = [&]() { value = query(); };
    return ged_scene_invoke(gedp, work) ? value : fallback;
}

template <typename Work>
static enum ged_scene_status
ged_scene_owner_operation(struct ged *gedp, struct ged_scene_result *result, Work operation)
{
    auto status = GED_SCENE_ERROR;
    auto work = [&]() { status = operation(); };
    if (ged_scene_invoke(gedp, work))
	return status;
    ged_scene_result_reset(result);
    ged_scene_result_fail(result, GED_SCENE_ERROR, "owner-context scene dispatch failed");
    return GED_SCENE_ERROR;
}

// Keep the legacy representation private. Match the indexed path (including
// repeated members), never a display name or a database leaf alone.
struct GedScenePresentation {
    struct Snapshot {
	decltype(BViewState::mode_collapsed) paths;
	decltype(BViewState::retained_styles) styles;
    };

    static Snapshot capture(BViewState *state)
    {
	return {state->mode_collapsed, state->retained_styles};
    }

    static void restore(BViewState *state, Snapshot &&snapshot, std::unordered_set<bview *> &views)
    {
	state->clear();
	state->mode_collapsed.swap(snapshot.paths);
	state->retained_styles.swap(snapshot.styles);
	state->redraw(nullptr, views, 1);
    }

    using Path = std::vector<unsigned long long>;
    struct Item {
	Path *path;
	int mode;
	bv_scene_obj *object;
    };

    template<typename Visitor>
    static size_t visit(BViewState *state, const ged_scene_path_request &target, Visitor visitor)
    {
	if (!state || target.draw_mode < GED_SCENE_DRAW_DEFAULT ||
		target.draw_mode > GED_SCENE_DRAW_EVALUATED_POINTS ||
		(target.match != GED_SCENE_PATH_MATCH_EXACT &&
		 target.match != GED_SCENE_PATH_MATCH_SUBTREE))
	    return 0;
	Path prefix;
	if (target.path) {
	    prefix = state->dbis->digest_path(target.path);
	    if (prefix.empty())
		return 0;
	}
	size_t count = 0;
	auto scan = [&](unsigned long long key, Path &path) {
	    auto objects = state->s_map.find(key);
	    if (objects == state->s_map.end())
		return true;
	    for (const auto &entry : objects->second) {
		if (target.draw_mode != GED_SCENE_DRAW_DEFAULT && entry.first != target.draw_mode)
		    continue;
		if (!entry.second || !entry.second->s_os || !entry.second->dp)
		    continue;
		++count;
		if (!visitor(Item{&path, entry.first, entry.second}))
		    return false;
	    }
	    return true;
	};
	if (target.path && target.match == GED_SCENE_PATH_MATCH_EXACT) {
	    auto found = state->s_keys.find(state->dbis->path_hash(prefix, 0));
	    if (found != state->s_keys.end() && found->second == prefix)
		scan(found->first, found->second);
	} else {
	    for (auto &entry : state->s_keys) {
		if (entry.second.size() >= prefix.size() &&
			std::equal(prefix.begin(), prefix.end(), entry.second.begin()) &&
			!scan(entry.first, entry.second))
		    break;
	    }
	}
	return count;
    }

    static bool patch(BViewState *state, Item item, const ged_scene_patch &p)
    {
	auto *obj = item.object;
	auto &os = *obj->s_os;
	bool changed = false;
	if ((p.fields & GED_SCENE_PATCH_OPACITY) && !EQUAL(os.transparency, p.style.opacity)) {
	    os.transparency = p.style.opacity;
	    changed = true;
	}
	if ((p.fields & GED_SCENE_PATCH_COLOR) &&
		(os.color_override != p.style.color_override ||
		 (p.style.color_override && !VNEAR_EQUAL(os.color, p.style.color, SMALL_FASTF)))) {
	    os.color_override = p.style.color_override;
	    if (os.color_override) {
		VMOVE(os.color, p.style.color);
		VMOVE(obj->s_color, os.color);
	    } else {
		struct bu_color color;
		state->dbis->path_color(&color, *item.path);
		bu_color_to_rgb_chars(&color, obj->s_color);
	    }
	    changed = true;
	}
	if ((p.fields & GED_SCENE_PATCH_VISIBILITY) && (obj->s_flag != DOWN) != !!p.visible) {
	    obj->s_flag = p.visible ? UP : DOWN;
	    changed = true;
	}
	if (!changed)
	    return false;
	// Persist exact overrides through refresh, rename, and database reconciliation.
	auto &saved = state->retained_styles[*item.path][item.mode];
	saved = os;
	saved.hidden = obj->s_flag == DOWN;
	auto views = bv_set_views(&state->dbis->gedp->ged_views);
	for (size_t i = 0; i < BU_PTBL_LEN(views); ++i) {
	    auto *view = reinterpret_cast<bview *>(BU_PTBL_GET(views, i));
	    auto *local = bv_obj_for_view(obj, view);
	    if (!local || local == obj)
		continue;
	    local->s_flag = obj->s_flag;
	    VMOVE(local->s_color, obj->s_color);
	    if (local->s_os) {
		local->s_os->color_override = os.color_override;
		VMOVE(local->s_os->color, os.color);
		local->s_os->transparency = os.transparency;
	    }
	}
	return true;
    }
};

struct ged_scene_snapshot {
    GedScenePresentation::Snapshot value;
    const DbiState *owner;
    const db_i *database;
};

struct ged_scene_snapshot *
ged_scene_snapshot_create(struct ged *g, ged_view_context *view)
{
    return ged_scene_owner_query(g, static_cast<ged_scene_snapshot *>(nullptr),
	    [&]() -> ged_scene_snapshot * {
	auto *state = ged_scene_view_state(g, view);
	if (!state || !g->dbip)
	    return nullptr;
	return new ged_scene_snapshot{GedScenePresentation::capture(state), ged_scene_renderer(g), g->dbip};
    });
}

void
ged_scene_snapshot_destroy(struct ged_scene_snapshot *snapshot)
{
    delete snapshot;
}

enum ged_scene_status
ged_scene_snapshot_restore(struct ged *g, ged_view_context *view,
	const struct ged_scene_snapshot *snapshot, struct ged_scene_result *result)
{
    return ged_scene_owner_operation(g, result, [&]() {
	ged_scene_result_reset(result);
	auto *state = ged_scene_view_state(g, view);
	if (!state || !snapshot || snapshot->owner != ged_scene_renderer(g) || snapshot->database != g->dbip) {
	    ged_scene_result_fail(result, GED_SCENE_INVALID, "snapshot belongs to a different scene");
	    return GED_SCENE_INVALID;
	}
	if (ged_db_change_reconcile(g) & GED_DB_CHANGE_EFFECT_ERROR) {
	    ged_scene_result_fail(result, GED_SCENE_ERROR, "database reconciliation failed");
	    return GED_SCENE_ERROR;
	}
	auto *renderer = ged_scene_renderer(g);
	auto copy = snapshot->value;
	for (auto &mode : copy.paths) {
	    for (auto &path : mode.second) {
		if (!renderer->valid_hash_path(path) ||
			renderer->digest_path(renderer->pathstr(path)) != path) {
		    ged_scene_result_fail(result, GED_SCENE_NOT_FOUND, "snapshot path is no longer valid");
		    return GED_SCENE_NOT_FOUND;
		}
	    }
	}
	std::unordered_set<bview *> views{view};
	if (!view->independent) {
	    auto *registered = bv_set_views(&g->ged_views);
	    for (size_t i = 0; i < BU_PTBL_LEN(registered); ++i) {
		auto *peer = reinterpret_cast<bview *>(BU_PTBL_GET(registered, i));
		if (!peer->independent && ged_scene_view_state(g, peer) == state)
		    views.insert(peer);
	    }
	}
	const auto before = ged_scene_revision_on_owner(g);
	GedScenePresentation::restore(state, std::move(copy), views);
	const auto after = ++g->i->i->scene_revision;
	if (result) {
	    result->changed = 1;
	    result->revision_before = before;
	    result->revision_after = after;
	}
	ged_scene_publish(g, GED_SCENE_DELTA_REDRAW, view, {}, before, after);
	return GED_SCENE_OK;
    });
}

size_t
ged_scene_styles_visit(struct ged *g, const ged_scene_path_request *request,
	ged_scene_style_visitor visitor, void *data)
{
    if (!request)
	return 0;
    return ged_scene_owner_query(g, size_t{0}, [&]() {
	auto *state = ged_scene_view_state(g, request->view);
	return GedScenePresentation::visit(state, *request, [&](GedScenePresentation::Item item) {
	    if (!visitor)
		return true;
	    const auto &os = *item.object->s_os;
	    ged_scene_style style;
	    ged_scene_style_init(&style);
	    style.draw_mode = static_cast<ged_scene_draw_mode>(item.mode);
	    style.opacity = os.transparency;
	    style.color_override = os.color_override;
	    const auto *rgb = os.color_override ? os.color : item.object->s_color;
	    VMOVE(style.color, rgb);
	    style.line_width = os.s_line_width;
	    style.mixed_modes = os.mixed_modes;
	    if (os.draw_solid_lines_only)
		style.flags |= GED_SCENE_STYLE_SOLID_LINES_ONLY;
	    if (os.draw_non_subtract_only)
		style.flags |= GED_SCENE_STYLE_NON_SUBTRACT_ONLY;
	    return visitor(bu_vls_cstr(&item.object->s_name), &style, item.object->s_flag != DOWN, data) != 0;
	});
    });
}

enum ged_scene_status
ged_scene_styles_apply(struct ged *g, const ged_scene_patch *patches, size_t count,
	struct ged_scene_result *result)
{
    return ged_scene_owner_operation(g, result, [&]() {
	ged_scene_result_reset(result);
	auto fail = [&](ged_scene_status status, const char *reason) {
	    ged_scene_result_fail(result, status, reason);
	    return status;
	};
	auto *view = patches && count ? patches->target.view : nullptr;
	auto *state = ged_scene_view_state(g, view);
	if (!state)
	    return fail(GED_SCENE_INVALID, "missing scene or view");
	using Item = GedScenePresentation::Item;
	std::vector<std::pair<Item, size_t>> work;
	const unsigned allowed = GED_SCENE_PATCH_OPACITY | GED_SCENE_PATCH_COLOR | GED_SCENE_PATCH_VISIBILITY;
	for (size_t i = 0; i < count; ++i) {
	    const auto &p = patches[i];
	    if (!p.target.path || !*p.target.path || p.target.view != view ||
		    !p.fields || (p.fields & ~allowed) ||
		    ((p.fields & GED_SCENE_PATCH_OPACITY) && !(p.style.opacity >= 0 && p.style.opacity <= 1)) ||
		    ((p.fields & GED_SCENE_PATCH_COLOR) && (p.style.color_override & ~1)) ||
		    ((p.fields & GED_SCENE_PATCH_VISIBILITY) && (p.visible & ~1)))
		return fail(GED_SCENE_INVALID, "invalid scene presentation request");
	    if (!GedScenePresentation::visit(state, p.target, [&](Item item) {
		work.emplace_back(item, i);
		return true;
	    }))
		return fail(GED_SCENE_NOT_FOUND, "no drawn occurrence matches the request");
	}
	const auto before = ged_scene_revision_on_owner(g);
	std::vector<std::string> paths;
	size_t last = count;
	for (const auto &entry : work) {
	    if (GedScenePresentation::patch(state, entry.first, patches[entry.second]) && last != entry.second) {
		last = entry.second;
		paths.emplace_back(patches[last].target.path);
	    }
	}
	const auto after = paths.empty() ? before : ++g->i->i->scene_revision;
	if (result) {
	    result->revision_before = before;
	    result->revision_after = after;
	    result->paths = paths;
	    result->changed = !paths.empty();
	    result->shape_count = work.size();
	}
	const auto kind = count == 1 && patches->fields == GED_SCENE_PATCH_VISIBILITY ?
	    GED_SCENE_DELTA_VISIBILITY : GED_SCENE_DELTA_STYLE;
	ged_scene_publish(g, kind, view, paths, before, after);
	return GED_SCENE_OK;
    });
}

enum ged_scene_status
ged_scene_opacity_set(struct ged *g, const ged_scene_path_request *target,
	double opacity, struct ged_scene_result *result)
{
    ged_scene_patch patch = {};
    if (target)
	patch.target = *target;
    patch.fields = GED_SCENE_PATCH_OPACITY;
    patch.style.opacity = opacity;
    return ged_scene_styles_apply(g, &patch, 1, result);
}

enum ged_scene_status
ged_scene_visibility_set(struct ged *g, const ged_scene_path_request *target,
	int visible, struct ged_scene_result *result)
{
    ged_scene_patch patch = {};
    if (target)
	patch.target = *target;
    patch.fields = GED_SCENE_PATCH_VISIBILITY;
    patch.visible = visible;
    return ged_scene_styles_apply(g, &patch, 1, result);
}

int
ged_scene_scope_independent(struct ged *g, ged_view_context *view)
{
    return ged_scene_owner_query(g, 0, [&]() { return view && view->independent ? 1 : 0; });
}

enum ged_scene_status
ged_scene_scope_set(struct ged *g, ged_view_context *view, int independent,
	struct ged_scene_result *result)
{
    return ged_scene_owner_operation(g, result, [&]() {
	ged_scene_result_reset(result);
	if (!view || !view->vset || !ged_scene_view_state(g, view) || (independent & ~1)) {
	    ged_scene_result_fail(result, GED_SCENE_INVALID, "expected a registered view");
	    return GED_SCENE_INVALID;
	}
	const auto before = ged_scene_revision_on_owner(g);
	if (view->independent != independent) {
	    if (view->independent)
		ged_scene_view_state(g, view)->clear();
	    view->independent = independent;
	    ged_scene_view_state(g, view);
	    ++g->i->i->scene_revision;
	}
	const auto after = ged_scene_revision_on_owner(g);
	if (result) {
	    result->revision_before = before;
	    result->revision_after = after;
	    result->changed = before != after;
	}
	if (before != after)
	    ged_scene_publish(g, GED_SCENE_DELTA_REDRAW, view, {}, before, after);
	return GED_SCENE_OK;
    });
}

int
ged_scene_initialize(struct ged *gedp)
{
    return ged_scene_owner_query(gedp, 0, [&]() {
	return ged_scene_initialize_on_owner(gedp);
    });
}

int
ged_scene_path_color_private(struct ged *gedp, const char *path, struct bu_color *color)
{
    return ged_scene_owner_query(gedp, 0, [&]() {
	return ged_scene_path_color_on_owner(gedp, path, color);
    });
}

int
ged_scene_available(const struct ged *gedp)
{
    return ged_scene_owner_query(const_cast<struct ged *>(gedp), 0, [&]() {
	return ged_scene_available_on_owner(gedp);
    });
}

uint64_t
ged_scene_revision(const struct ged *gedp)
{
    return ged_scene_owner_query(const_cast<struct ged *>(gedp), uint64_t{0}, [&]() {
	return ged_scene_revision_on_owner(gedp);
    });
}

size_t
ged_scene_paths_visit(struct ged *gedp, ged_view_context *view,
	enum ged_scene_draw_mode mode, enum ged_scene_path_listing listing,
	ged_scene_path_func_t callback, void *client_data)
{
    return ged_scene_owner_query(gedp, size_t{0}, [&]() {
	return ged_scene_paths_visit_on_owner(gedp, view, mode, listing, callback, client_data);
    });
}

enum ged_scene_path_state
ged_scene_path_state_ids(struct ged *gedp, ged_view_context *view,
	const unsigned long long *ids, size_t count, enum ged_scene_draw_mode mode)
{
    return ged_scene_owner_query(gedp, GED_SCENE_PATH_NOT_DRAWN, [&]() {
	return ged_scene_path_state_ids_on_owner(gedp, view, ids, count, mode);
    });
}

enum ged_scene_path_state
ged_scene_path_state_get(struct ged *gedp, ged_view_context *view,
	const char *path, enum ged_scene_draw_mode mode)
{
    return ged_scene_owner_query(gedp, GED_SCENE_PATH_NOT_DRAWN, [&]() {
	return ged_scene_path_state_get_on_owner(gedp, view, path, mode);
    });
}

enum ged_scene_status
ged_scene_draw(struct ged *gedp, const struct ged_scene_draw_request *request,
	struct ged_scene_result *result)
{
    return ged_scene_owner_operation(gedp, result, [&]() {
	return ged_scene_draw_on_owner(gedp, request, result);
    });
}

enum ged_scene_status
ged_scene_erase(struct ged *gedp, const struct ged_scene_erase_request *request,
	struct ged_scene_result *result)
{
    return ged_scene_owner_operation(gedp, result, [&]() {
	return ged_scene_erase_on_owner(gedp, request, result);
    });
}

enum ged_scene_status
ged_scene_redraw(struct ged *gedp, const struct ged_scene_redraw_request *request,
	struct ged_scene_result *result)
{
    return ged_scene_owner_operation(gedp, result, [&]() {
	return ged_scene_update_on_owner(gedp, request, result, false);
    });
}

enum ged_scene_status
ged_scene_refresh(struct ged *gedp, const struct ged_scene_redraw_request *request,
	struct ged_scene_result *result)
{
    return ged_scene_owner_operation(gedp, result, [&]() {
	return ged_scene_update_on_owner(gedp, request, result, true);
    });
}

enum ged_scene_status
ged_scene_clear(struct ged *gedp, const struct ged_scene_clear_request *request,
	struct ged_scene_result *result)
{
    return ged_scene_owner_operation(gedp, result, [&]() {
	ged_scene_result_reset(result);
	auto *renderer = ged_scene_renderer(gedp);
	if (!renderer || !request || (request->scope != GED_SCENE_CLEAR_ALL &&
	    request->scope != GED_SCENE_CLEAR_VIEW)) {
	    ged_scene_result_fail(result, GED_SCENE_INVALID, "invalid scene clear request");
	    return GED_SCENE_INVALID;
	}
	auto *view = request->scope == GED_SCENE_CLEAR_VIEW ? request->view : nullptr;
	auto *scope = view ? renderer->get_view_state(view) : nullptr;
	if (request->scope == GED_SCENE_CLEAR_VIEW && !scope) {
	    ged_scene_result_fail(result, GED_SCENE_INVALID, "invalid scene clear view");
	    return GED_SCENE_INVALID;
	}
	const uint64_t before = ged_scene_revision_on_owner(gedp);
	bool changed = scope ? scope->clear() : renderer->clear_views();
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
	const uint64_t after = changed ? ++gedp->i->i->scene_revision : before;
	if (result) {
	    result->changed = changed;
	    result->revision_before = before;
	    result->revision_after = after;
	}
	if (changed)
	    ged_scene_publish(gedp, GED_SCENE_DELTA_CLEAR, view, {}, before, after);
	return GED_SCENE_OK;
    });
}

ged_scene_observer_token
ged_scene_observer_add(struct ged *gedp, ged_scene_observer_func_t callback, void *client_data)
{
    return ged_scene_owner_query(gedp, ged_scene_observer_token{0}, [&]() {
	return ged_scene_observer_add_on_owner(gedp, callback, client_data);
    });
}

int
ged_scene_observer_remove(struct ged *gedp, ged_scene_observer_token token)
{
    return ged_scene_owner_query(gedp, 0, [&]() {
	return ged_scene_observer_remove_on_owner(gedp, token);
    });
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
