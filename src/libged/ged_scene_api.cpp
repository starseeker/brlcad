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

#include <climits>
#include <cmath>
#include <new>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "ged.h"
#include "ged/scene.h"

#include "./ged_scene_legacy_private.h"
#include "ged/db_index.h"
#include "./ged_private.h"
#include "./ged_owner_private.h"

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
    const unsigned int supported_flags = GED_SCENE_STYLE_SOLID_LINES_ONLY |
	GED_SCENE_STYLE_NON_SUBTRACT_ONLY;
    return style->draw_mode >= GED_SCENE_DRAW_DEFAULT &&
	style->draw_mode <= GED_SCENE_DRAW_EVALUATED_POINTS &&
	std::isfinite(style->opacity) && style->opacity >= 0.0 && style->opacity <= 1.0 &&
	style->line_width >= 0 && !(style->flags & ~supported_flags) &&
	request->realization.mode == GED_SCENE_REALIZE_AUTO && !request->realization.strict;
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
    return ged_scene_legacy_available_private(gedp);
}

static int
ged_scene_initialize_on_owner(struct ged *gedp)
{
    ged_scene_legacy_create_private(gedp);
    if (!ged_scene_available(gedp))
	return 0;
    gedp->new_cmd_forms = 1;
    return 1;
}

static enum ged_scene_path_state
ged_scene_path_state_ids_on_owner(struct ged *gedp, ged_view_context *view,
    const unsigned long long *ids, size_t count, enum ged_scene_draw_mode mode)
{
    if (mode < GED_SCENE_DRAW_DEFAULT || mode > GED_SCENE_DRAW_EVALUATED_POINTS)
	return GED_SCENE_PATH_NOT_DRAWN;
    return ged_scene_legacy_path_state_private(gedp, view, ids, count, mode);
}

static enum ged_scene_path_state
ged_scene_path_state_get_on_owner(struct ged *gedp, ged_view_context *view,
    const char *path, enum ged_scene_draw_mode mode)
{
    if (!ged_scene_available(gedp) || !path || !path[0] ||
	mode < GED_SCENE_DRAW_DEFAULT || mode > GED_SCENE_DRAW_EVALUATED_POINTS)
	return GED_SCENE_PATH_NOT_DRAWN;
    const size_t count = ged_db_index_path_resolve(gedp, path, nullptr, 0);
    if (!count)
	return ged_scene_legacy_path_state_name_private(gedp, view, path, mode);
    std::vector<ged_db_index_id> ids(count);
    if (ged_db_index_path_resolve(gedp, path, ids.data(), count) != count)
	return GED_SCENE_PATH_NOT_DRAWN;
    return ged_scene_path_state_ids(gedp, view, ids.data(), ids.size(), mode);
}

static enum ged_scene_status
ged_scene_draw_on_owner(struct ged *gedp, const struct ged_scene_draw_request *request,
	struct ged_scene_result *result)
{
    ged_scene_result_reset(result);
    if (!ged_scene_available(gedp) || !request || !request->view ||
	!request->paths || !request->path_count ||
	request->path_count > static_cast<size_t>(INT_MAX) ||
	!ged_scene_request_supported(request)) {
	ged_scene_result_fail(result, GED_SCENE_INVALID,
	    "unsupported or invalid draw request");
	return GED_SCENE_INVALID;
    }

    const uint64_t revision_before = ged_scene_revision(gedp);
    if (result)
	result->revision_before = revision_before;
    std::vector<enum ged_scene_path_state> before(request->path_count);
    for (size_t i = 0; i < request->path_count; i++) {
	if (!request->paths[i] || !request->paths[i][0]) {
	    ged_scene_result_fail(result, GED_SCENE_INVALID,
		"draw path is empty");
	    return GED_SCENE_INVALID;
	}
	ged_db_index_id root = 0;
	struct ged_db_index_record root_record = {};
	if (!ged_db_index_path_resolve(gedp, request->paths[i], &root, 1) ||
	    !ged_db_index_record_get(gedp, root, &root_record) || !root_record.dp) {
	    ged_scene_result_fail(result, GED_SCENE_NOT_FOUND,
		"draw path was not found");
	    return GED_SCENE_NOT_FOUND;
	}
	before[i] = ged_scene_path_state_get(gedp, request->view,
	    request->paths[i], GED_SCENE_DRAW_DEFAULT);
    }

    const unsigned long long backend_changes = ged_scene_legacy_draw_private(gedp, request);

    std::vector<std::string> changed_paths;
    for (size_t i = 0; i < request->path_count; i++) {
	if ((backend_changes & GED_DB_CHANGE_EFFECT_VIEW) ||
	    ged_scene_path_state_get(gedp, request->view, request->paths[i],
		GED_SCENE_DRAW_DEFAULT) != before[i])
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
    if (!ged_scene_available(gedp) || !request || !request->view ||
	!request->path || !request->path[0] ||
	(request->match != GED_SCENE_ERASE_EXACT && request->match != GED_SCENE_ERASE_SUBTREE) ||
	request->draw_mode < GED_SCENE_DRAW_DEFAULT || request->draw_mode > GED_SCENE_DRAW_EVALUATED_POINTS) {
	ged_scene_result_fail(result, GED_SCENE_INVALID,
	    "unsupported or invalid erase request");
	return GED_SCENE_INVALID;
    }

    const enum ged_scene_path_state before = ged_scene_path_state_get(gedp,
	request->view, request->path, request->draw_mode);
    if (before == GED_SCENE_PATH_NOT_DRAWN &&
	!ged_db_index_path_exists(gedp, request->path)) {
	ged_scene_result_fail(result, GED_SCENE_NOT_FOUND,
	    "erase path was not found");
	return GED_SCENE_NOT_FOUND;
    }
    const uint64_t revision_before = ged_scene_revision(gedp);
    if (result)
	result->revision_before = revision_before;

    ged_scene_legacy_erase_private(gedp, request);

    std::vector<std::string> changed_paths;
    if (ged_scene_path_state_get(gedp, request->view, request->path,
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
ged_scene_update(struct ged *gedp,
	const struct ged_scene_redraw_request *request,
	struct ged_scene_result *result, bool regenerate)
{
    ged_scene_result_reset(result);
    if (!ged_scene_available(gedp) || !request) {
	ged_scene_result_fail(result, GED_SCENE_INVALID,
	    "scene unavailable or redraw request invalid");
	return GED_SCENE_INVALID;
    }
    if (request->path_count > static_cast<size_t>(INT_MAX) ||
	(request->path_count && !request->paths)) {
	ged_scene_result_fail(result, GED_SCENE_INVALID, "redraw path list is invalid");
	return GED_SCENE_INVALID;
    }
    for (size_t i = 0; i < request->path_count; ++i) {
	if (!request->paths[i] || !request->paths[i][0]) {
	    ged_scene_result_fail(result, GED_SCENE_INVALID, "redraw path is empty");
	    return GED_SCENE_INVALID;
	}
    }

    const uint64_t revision_before = ged_scene_revision(gedp);
    size_t group_count = 0;
    const int changed = (ged_scene_legacy_redraw_private(gedp, request, regenerate, &group_count) &
	GED_DB_CHANGE_EFFECT_VIEW) != 0;
    const uint64_t revision_after = changed ?
	++gedp->i->i->scene_revision : revision_before;
    if (result) {
	result->changed = changed;
	result->group_count = group_count;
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

static enum ged_scene_status
ged_scene_redraw_on_owner(struct ged *gedp, const struct ged_scene_redraw_request *request,
    struct ged_scene_result *result)
{
    return ged_scene_update(gedp, request, result, false);
}

static enum ged_scene_status
ged_scene_refresh_on_owner(struct ged *gedp, const struct ged_scene_redraw_request *request,
    struct ged_scene_result *result)
{
    return ged_scene_update(gedp, request, result, true);
}

void
ged_scene_clear_request_init(struct ged_scene_clear_request *request)
{
    if (request) {
	request->view = nullptr;
	request->scope = GED_SCENE_CLEAR_ALL;
    }
}

static enum ged_scene_status
ged_scene_clear_on_owner(struct ged *gedp, const struct ged_scene_clear_request *request,
    struct ged_scene_result *result)
{
    ged_scene_result_reset(result);
    if (!ged_scene_available(gedp) || !request ||
	(request->scope != GED_SCENE_CLEAR_ALL && request->scope != GED_SCENE_CLEAR_VIEW) ||
	(request->scope == GED_SCENE_CLEAR_VIEW && !request->view)) {
	ged_scene_result_fail(result, GED_SCENE_INVALID, "clear scope is invalid or unavailable");
	return GED_SCENE_INVALID;
    }
    const uint64_t before = ged_scene_revision(gedp);
    int changed = 0;
    if (request->scope == GED_SCENE_CLEAR_VIEW) {
	changed = ged_scene_legacy_clear_private(gedp, request->view);
    } else {
	struct bu_ptbl *views = bv_set_views(&gedp->ged_views);
	for (size_t i = 0; i < BU_PTBL_LEN(views); ++i)
	    changed |= ged_scene_legacy_clear_private(gedp,
		reinterpret_cast<struct bview *>(BU_PTBL_GET(views, i)));
    }
    const uint64_t after = changed ? ++gedp->i->i->scene_revision : before;
    if (result) {
	result->changed = changed;
	result->revision_before = before;
	result->revision_after = after;
    }
    if (changed)
	ged_scene_publish(gedp, GED_SCENE_DELTA_CLEAR,
	    request->scope == GED_SCENE_CLEAR_VIEW ? request->view : nullptr, {}, before, after);
    return GED_SCENE_OK;
}

static size_t
ged_scene_paths_visit_on_owner(struct ged *gedp, ged_view_context *view,
    enum ged_scene_draw_mode mode, enum ged_scene_path_listing listing,
    ged_scene_path_func_t callback, void *data)
{
    if (mode < GED_SCENE_DRAW_DEFAULT || mode > GED_SCENE_DRAW_EVALUATED_POINTS ||
	(listing != GED_SCENE_PATHS_DRAW_INTENTS && listing != GED_SCENE_PATHS_REALIZED_OCCURRENCES))
	return 0;
    return ged_scene_legacy_paths_visit_private(gedp, view, mode, listing, callback, data);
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
ged_scene_path_collect(const char *path, void *data)
{
    static_cast<std::vector<std::string> *>(data)->emplace_back(path);
    return 1;
}

std::vector<std::string>
ged_scene_paths_collect_private(struct ged *gedp, ged_view_context *view,
    enum ged_scene_draw_mode mode, enum ged_scene_path_listing listing)
{
    std::vector<std::string> paths;
    (void)ged_scene_paths_visit(gedp, view, mode, listing, ged_scene_path_collect, &paths);
    return paths;
}

static uint64_t
ged_scene_revision_on_owner(const struct ged *gedp)
{
    return gedp && gedp->i && gedp->i->i ? gedp->i->i->scene_revision : 0;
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

template <typename Value, typename Work>
static Value
ged_scene_owner_value(struct ged *gedp, Value fallback, Work work)
{
    Value value = fallback;
    if (!ged_owner_invoke_private(gedp, [&]() { value = work(); }))
	return fallback;
    return value;
}

template <typename Work>
static enum ged_scene_status
ged_scene_owner_status(struct ged *gedp, struct ged_scene_result *result, Work work)
{
    enum ged_scene_status status = GED_SCENE_ERROR;
    if (!ged_owner_invoke_private(gedp, [&]() { status = work(); })) {
	ged_scene_result_reset(result);
	ged_scene_result_fail(result, GED_SCENE_ERROR, "owner-context scene dispatch failed");
	return GED_SCENE_ERROR;
    }
    return status;
}

int
ged_scene_available(const struct ged *gedp)
{
    return ged_scene_owner_value<int>(
	const_cast<struct ged *>(gedp), 0, [&]() {
	    return ged_scene_available_on_owner(gedp);
	});
}

int
ged_scene_initialize(struct ged *gedp)
{
    return ged_scene_owner_value<int>(
	gedp, 0, [&]() {
	    return ged_scene_initialize_on_owner(gedp);
	});
}

enum ged_scene_path_state
ged_scene_path_state_ids(struct ged *gedp, ged_view_context *view,
    const unsigned long long *ids, size_t count, enum ged_scene_draw_mode mode)
{
    return ged_scene_owner_value<enum ged_scene_path_state>(
	gedp, GED_SCENE_PATH_NOT_DRAWN, [&]() {
	    return ged_scene_path_state_ids_on_owner(gedp, view, ids, count, mode);
	});
}

enum ged_scene_path_state
ged_scene_path_state_get(struct ged *gedp, ged_view_context *view,
    const char *path, enum ged_scene_draw_mode mode)
{
    return ged_scene_owner_value<enum ged_scene_path_state>(
	gedp, GED_SCENE_PATH_NOT_DRAWN, [&]() {
	    return ged_scene_path_state_get_on_owner(gedp, view, path, mode);
	});
}

enum ged_scene_status
ged_scene_draw(struct ged *gedp, const struct ged_scene_draw_request *request,
    struct ged_scene_result *result)
{
    return ged_scene_owner_status(gedp, result, [&]() {
	return ged_scene_draw_on_owner(gedp, request, result);
    });
}

enum ged_scene_status
ged_scene_erase(struct ged *gedp, const struct ged_scene_erase_request *request,
    struct ged_scene_result *result)
{
    return ged_scene_owner_status(gedp, result, [&]() {
	return ged_scene_erase_on_owner(gedp, request, result);
    });
}

enum ged_scene_status
ged_scene_redraw(struct ged *gedp, const struct ged_scene_redraw_request *request,
    struct ged_scene_result *result)
{
    return ged_scene_owner_status(gedp, result, [&]() {
	return ged_scene_redraw_on_owner(gedp, request, result);
    });
}

enum ged_scene_status
ged_scene_refresh(struct ged *gedp, const struct ged_scene_redraw_request *request,
    struct ged_scene_result *result)
{
    return ged_scene_owner_status(gedp, result, [&]() {
	return ged_scene_refresh_on_owner(gedp, request, result);
    });
}

enum ged_scene_status
ged_scene_clear(struct ged *gedp, const struct ged_scene_clear_request *request,
    struct ged_scene_result *result)
{
    return ged_scene_owner_status(gedp, result, [&]() {
	return ged_scene_clear_on_owner(gedp, request, result);
    });
}

size_t
ged_scene_paths_visit(struct ged *gedp, ged_view_context *view,
    enum ged_scene_draw_mode mode, enum ged_scene_path_listing listing,
    ged_scene_path_func_t callback, void *data)
{
    return ged_scene_owner_value<size_t>(
	gedp, 0, [&]() {
	    return ged_scene_paths_visit_on_owner(gedp, view, mode, listing, callback, data);
	});
}

uint64_t
ged_scene_revision(const struct ged *gedp)
{
    return ged_scene_owner_value<uint64_t>(
	const_cast<struct ged *>(gedp), 0, [&]() {
	    return ged_scene_revision_on_owner(gedp);
	});
}

ged_scene_observer_token
ged_scene_observer_add(struct ged *gedp, ged_scene_observer_func_t callback,
    void *client_data)
{
    return ged_scene_owner_value<ged_scene_observer_token>(
	gedp, 0, [&]() {
	    return ged_scene_observer_add_on_owner(gedp, callback, client_data);
	});
}

int
ged_scene_observer_remove(struct ged *gedp, ged_scene_observer_token token)
{
    return ged_scene_owner_value<int>(
	gedp, 0, [&]() {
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
