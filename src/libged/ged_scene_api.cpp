/*                  G E D _ S C E N E _ A P I . C P P
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 *
 * This library is free software; you can redistribute it and/or modify it
 * under the terms of the GNU Lesser General Public License version 2.1.
 */
/** @file ged_scene_api.cpp
 *
 * Typed semantic scene operations.  Requests are translated into the private
 * reducer vocabulary here; clients neither construct nor interpret backend
 * reducer records.
 */

#include "common.h"
#include "./ged_owner_private.h"

#include <climits>
#include <cmath>
#include <cstring>
#include <string>
#include <vector>

#include "bu/vls.h"
#include "ged/db_index.h"
#include "ged/scene.h"
#include "ged/view.h"

#include "./ged_draw_private.h"
#include "./ged_private.h"
#include "./ged_scene_backend_private.h"

struct ged_scene_result {
    enum ged_scene_status status;
    int changed;
    size_t group_count;
    size_t shape_count;
    size_t conflict_count;
    uint64_t revision_before;
    uint64_t revision_after;
    std::vector<std::string> paths;
    std::string diagnostic;
};

static ged_scene_occurrence_ref ged_scene_occurrence_from_shape_ref(
    struct ged *gedp, ged_draw_shape_ref ref);
static ged_draw_shape_ref ged_scene_occurrence_to_shape_ref(
    struct ged *gedp, ged_scene_occurrence_ref occurrence);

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

    result->status = GED_SCENE_OK;
    result->changed = 0;
    result->group_count = 0;
    result->shape_count = 0;
    result->conflict_count = 0;
    result->revision_before = 0;
    result->revision_after = 0;
    result->paths.clear();
    result->diagnostic.clear();
}


static void
ged_scene_result_path_note(struct ged_scene_result *result, const char *path)
{
    if (!result || !path || !path[0])
	return;

    for (const std::string &existing : result->paths) {
	if (existing == path)
	    return;
    }
    result->paths.emplace_back(path);
}


static bool
ged_scene_draw_path_is_non_geometry(struct ged *gedp, const char *path)
{
    if (!gedp->dbip)
	return false;

    struct directory *entry = db_lookup(gedp->dbip, path, LOOKUP_QUIET);
    if (entry)
	return (entry->d_flags & RT_DIR_NON_GEOM) != 0;
    if (!std::strchr(path, '/') &&
	!(db_uses_instance_specifiers(gedp->dbip) && std::strchr(path, '@')))
	return false;

    struct db_full_path resolved;
    const int status = db_string_to_path(&resolved, gedp->dbip, path);
    entry = status == 0 ? DB_FULL_PATH_CUR_DIR(&resolved) : RT_DIR_NULL;
    const bool non_geometry = entry && (entry->d_flags & RT_DIR_NON_GEOM);
    db_free_full_path(&resolved);
    return non_geometry;
}


static void
ged_scene_result_from_reducer_result(
    struct ged_scene_result *result,
    const struct ged_scene_reducer_result *reducer_result,
    int reducer_status)
{
    if (!result || !reducer_result)
	return;

    result->status = reducer_status < 0 ? GED_SCENE_ERROR : GED_SCENE_OK;
    result->changed = reducer_status > 0 ||
	reducer_result->scene_revision_before != reducer_result->scene_revision_after;
    result->group_count = reducer_result->affected_groups > 0 ?
	static_cast<size_t>(reducer_result->affected_groups) : 0;
    result->shape_count = reducer_result->affected_shapes > 0 ?
	static_cast<size_t>(reducer_result->affected_shapes) : 0;
    result->revision_before = reducer_result->scene_revision_before;
    result->revision_after = reducer_result->scene_revision_after;
    if (bu_vls_strlen(&reducer_result->errors))
	result->diagnostic = bu_vls_cstr(&reducer_result->errors);
}


static int
ged_scene_draw_mode_internal(const struct ged *gedp,
			     enum ged_scene_draw_mode mode)
{
    if (mode == GED_SCENE_DRAW_DEFAULT)
	return ged_draw_default_mode(gedp);
    if (mode < GED_SCENE_DRAW_WIRE || mode > GED_SCENE_DRAW_EVALUATED_POINTS)
	return -1;
    return static_cast<int>(mode);
}


extern "C" void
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


extern "C" void
ged_scene_realization_policy_init(
    struct ged_scene_realization_policy *policy)
{
    if (!policy)
	return;

    policy->mode = GED_SCENE_REALIZE_AUTO;
    policy->strict = 0;
}


extern "C" void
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


extern "C" void
ged_scene_erase_request_init(struct ged_scene_erase_request *request)
{
    if (!request)
	return;

    request->view = NULL;
    request->path = NULL;
    request->match = GED_SCENE_ERASE_EXACT;
    request->draw_mode = GED_SCENE_DRAW_DEFAULT;
}


extern "C" void
ged_scene_path_request_init(struct ged_scene_path_request *request)
{
    if (!request)
	return;

    request->view = NULL;
    request->path = NULL;
    request->draw_mode = GED_SCENE_DRAW_DEFAULT;
    request->match = GED_SCENE_PATH_MATCH_EXACT;
}


extern "C" void
ged_scene_redraw_request_init(struct ged_scene_redraw_request *request)
{
    if (!request)
	return;

    request->view = NULL;
    request->paths = NULL;
    request->path_count = 0;
}


extern "C" void
ged_scene_clear_request_init(struct ged_scene_clear_request *request)
{
    if (!request)
	return;

    request->view = NULL;
    request->scope = GED_SCENE_CLEAR_ALL;
}


extern "C" void
ged_scene_edit_request_init(struct ged_scene_edit_request *request)
{
    if (!request)
	return;

    request->view = NULL;
    request->path = NULL;
    request->draw_mode = GED_SCENE_DRAW_DEFAULT;
    request->occurrences = GED_SCENE_EDIT_EXACT_OCCURRENCE;
    request->draw_if_absent = 1;
    request->purpose = NULL;
}


extern "C" struct ged_scene_result *
ged_scene_result_create(void)
{
    struct ged_scene_result *result = new ged_scene_result;
    ged_scene_result_reset(result);
    return result;
}


extern "C" void
ged_scene_result_clear(struct ged_scene_result *result)
{
    ged_scene_result_reset(result);
}


extern "C" void
ged_scene_result_destroy(struct ged_scene_result *result)
{
    delete result;
}


extern "C" enum ged_scene_status
ged_scene_result_status(const struct ged_scene_result *result)
{
    return result ? result->status : GED_SCENE_INVALID;
}


extern "C" int
ged_scene_result_changed(const struct ged_scene_result *result)
{
    return result && result->changed ? 1 : 0;
}


extern "C" size_t
ged_scene_result_path_count(const struct ged_scene_result *result)
{
    return result ? result->paths.size() : 0;
}


extern "C" const char *
ged_scene_result_path_at(const struct ged_scene_result *result, size_t index)
{
    return result && index < result->paths.size() ?
	result->paths[index].c_str() : NULL;
}


extern "C" size_t
ged_scene_result_group_count(const struct ged_scene_result *result)
{
    return result ? result->group_count : 0;
}


extern "C" size_t
ged_scene_result_shape_count(const struct ged_scene_result *result)
{
    return result ? result->shape_count : 0;
}


extern "C" size_t
ged_scene_result_conflict_count(const struct ged_scene_result *result)
{
    return result ? result->conflict_count : 0;
}


extern "C" uint64_t
ged_scene_result_revision_before(const struct ged_scene_result *result)
{
    return result ? result->revision_before : 0;
}


extern "C" uint64_t
ged_scene_result_revision_after(const struct ged_scene_result *result)
{
    return result ? result->revision_after : 0;
}


extern "C" const char *
ged_scene_result_diagnostic(const struct ged_scene_result *result)
{
    return result ? result->diagnostic.c_str() : "";
}


static enum ged_scene_status
ged_scene_draw_on_owner(struct ged *gedp,
	       const struct ged_scene_draw_request *request,
	       struct ged_scene_result *result)
{
    if (result)
	ged_scene_result_reset(result);
    if (!gedp || !request || !request->paths || !request->path_count ||
	request->path_count > static_cast<size_t>(INT_MAX) ||
	!std::isfinite(request->style.opacity) ||
	request->style.opacity < 0.0 || request->style.opacity > 1.0 ||
	request->style.line_width < 1) {
	if (result)
	    result->status = GED_SCENE_INVALID;
	return GED_SCENE_INVALID;
    }
    for (size_t i = 0; i < request->path_count; i++) {
	const char *path = request->paths[i];
	if (!path || !path[0]) {
	    if (result)
		result->status = GED_SCENE_INVALID;
	    return GED_SCENE_INVALID;
	}
	if (!ged_scene_draw_path_is_non_geometry(gedp, path))
	    continue;

	std::string diagnostic = "cannot draw non-geometric database object '";
	diagnostic.append(path);
	diagnostic.append("'");
	bu_vls_printf(gedp->ged_result_str, "%s\n", diagnostic.c_str());
	if (result) {
	    result->status = GED_SCENE_ERROR;
	    result->diagnostic = diagnostic;
	    ged_scene_result_path_note(result, path);
	}
	return GED_SCENE_ERROR;
    }

    const int draw_mode = ged_scene_draw_mode_internal(gedp,
	request->style.draw_mode);
    if (draw_mode < 0) {
	if (result)
	    result->status = GED_SCENE_INVALID;
	return GED_SCENE_INVALID;
    }

    struct ged_view_context *view = request->view ? request->view :
	ged_view_active_ctx(gedp);
    const int evaluated = draw_mode == GED_DRAW_MODE_EVAL_WIRE ||
	draw_mode == GED_DRAW_MODE_EVAL_POINTS;
    ged_view_lod_policy lod_policy;
    bv_lod_policy_init(&lod_policy);
    const int lod_policy_available = view &&
	ged_view_lod_policy_get(&lod_policy, view);
    int lod_enabled = 0;
    if (lod_policy_available && lod_policy.policy != BV_LOD_OFF) {
	switch (draw_mode) {
	    case GED_DRAW_MODE_SHADED_BOTS:
	    case GED_DRAW_MODE_SHADED:
	    case GED_DRAW_MODE_HIDDEN_LINE:
		lod_enabled = lod_policy.mesh_enabled ? 1 : 0;
		break;
	    case GED_DRAW_MODE_WIRE:
		lod_enabled = (lod_policy.csg_enabled ||
		    lod_policy.mesh_enabled) ? 1 : 0;
		break;
	    default:
		break;
	}
    }
    int progressive = 0;
    switch (request->realization.mode) {
	case GED_SCENE_REALIZE_AUTO:
	    progressive = !evaluated && lod_enabled;
	    break;
	case GED_SCENE_REALIZE_EAGER:
	    progressive = 0;
	    break;
	case GED_SCENE_REALIZE_PROGRESSIVE:
	    if (evaluated || !view || !lod_enabled) {
		if (result)
		    result->status = GED_SCENE_ERROR;
		return GED_SCENE_ERROR;
	    }
	    progressive = 1;
	    break;
	default:
	    if (result)
		result->status = GED_SCENE_INVALID;
	    return GED_SCENE_INVALID;
    }

    struct ged_draw_appearance_settings appearance =
	GED_DRAW_APPEARANCE_SETTINGS_INIT;
    appearance.draw_mode = draw_mode;
    appearance.mixed_modes = request->style.mixed_modes ? 1 : 0;
    appearance.transparency = request->style.opacity;
    appearance.color_override = request->style.color_override ? 1 : 0;
    appearance.color[0] = request->style.color[0];
    appearance.color[1] = request->style.color[1];
    appearance.color[2] = request->style.color[2];
    appearance.s_line_width = request->style.line_width;
    appearance.draw_solid_lines_only =
	(request->style.flags & GED_SCENE_STYLE_SOLID_LINES_ONLY) ? 1 : 0;
    appearance.draw_non_subtract_only =
	(request->style.flags & GED_SCENE_STYLE_NON_SUBTRACT_ONLY) ? 1 : 0;
    appearance.no_edges =
	(request->style.flags & GED_SCENE_STYLE_NO_SHADED_EDGES) ? 1 : 0;
    appearance.strict_fallback = request->realization.strict ? 1 : 0;
    appearance.defer_leaf_expansion = progressive;

    struct ged_scene_reducer_request transaction =
	ged_scene_reducer_request_make(GED_SCENE_REDUCER_DRAW, NULL);
    transaction.view = view;
    transaction.paths = const_cast<const char **>(request->paths);
    transaction.path_count = static_cast<int>(request->path_count);
    transaction.appearance = &appearance;
    transaction.autoview = request->autoview ? 1 : 0;

    struct ged_scene_reducer_result reducer_result;
    ged_scene_reducer_result_init(&reducer_result);
    const int ret = ged_scene_reduce(gedp, &transaction,
	&reducer_result);
    /* A compact draw may be configured for progressive realization yet have
     * already adopted complete source data (for example, a warm source drawn
     * into another independent view).  The transaction deliberately skips
     * synchronous bounds work while it owns the database lock; once that
     * transaction has returned, no progressive provider owns this autoview
     * request, so complete it here. */
    if (ret > 0 && request->autoview &&
	appearance.defer_leaf_expansion &&
	reducer_result.progressive_data_complete) {
	(void)ged_draw_autoview_for_transaction(gedp, view,
	    const_cast<const char **>(request->paths),
	    static_cast<int>(request->path_count), 1);
    }
    if (result) {
	ged_scene_result_from_reducer_result(result, &reducer_result, ret);
	for (size_t i = 0; i < request->path_count; i++)
	    ged_scene_result_path_note(result, request->paths[i]);
    }
    ged_scene_reducer_result_free(&reducer_result);
    return ret < 0 ? GED_SCENE_ERROR : GED_SCENE_OK;
}


static enum ged_scene_status
ged_scene_erase_on_owner(struct ged *gedp,
		const struct ged_scene_erase_request *request,
		struct ged_scene_result *result)
{
    if (result)
	ged_scene_result_reset(result);
    if (!gedp || !request || !request->path || !request->path[0] ||
	(request->match != GED_SCENE_ERASE_EXACT &&
	 request->match != GED_SCENE_ERASE_SUBTREE)) {
	if (result)
	    result->status = GED_SCENE_INVALID;
	return GED_SCENE_INVALID;
    }

    int draw_mode = -1;
    if (request->draw_mode != GED_SCENE_DRAW_DEFAULT) {
	draw_mode = ged_scene_draw_mode_internal(gedp, request->draw_mode);
	if (draw_mode < 0) {
	    if (result)
		result->status = GED_SCENE_INVALID;
	    return GED_SCENE_INVALID;
	}
    }

    const ged_scene_reducer_operation kind =
	request->match == GED_SCENE_ERASE_SUBTREE ?
	GED_SCENE_REDUCER_ERASE_PREFIX : GED_SCENE_REDUCER_ERASE;
    struct ged_scene_reducer_request transaction =
	ged_scene_reducer_request_make(kind, request->path);
    transaction.view = request->view;
    transaction.mode = draw_mode;

    struct ged_scene_reducer_result reducer_result;
    ged_scene_reducer_result_init(&reducer_result);
    const int ret = ged_scene_reduce(gedp, &transaction,
	&reducer_result);
    if (result) {
	ged_scene_result_from_reducer_result(result, &reducer_result, ret);
	ged_scene_result_path_note(result, request->path);
    }
    ged_scene_reducer_result_free(&reducer_result);
    return ret < 0 ? GED_SCENE_ERROR : GED_SCENE_OK;
}


static enum ged_scene_status
ged_scene_apply_request(
    struct ged *gedp,
    struct ged_scene_reducer_request *transaction,
    const char *const *paths,
    size_t path_count,
    struct ged_scene_result *result)
{
    if (result)
	ged_scene_result_reset(result);
    if (!gedp || !transaction) {
	if (result)
	    result->status = GED_SCENE_INVALID;
	return GED_SCENE_INVALID;
    }

    struct ged_scene_reducer_result reducer_result;
    ged_scene_reducer_result_init(&reducer_result);
    const int ret = ged_scene_reduce(gedp, transaction,
	&reducer_result);
    if (result) {
	ged_scene_result_from_reducer_result(result, &reducer_result, ret);
	for (size_t i = 0; paths && i < path_count; i++)
	    ged_scene_result_path_note(result, paths[i]);
    }
    ged_scene_reducer_result_free(&reducer_result);
    return ret < 0 ? GED_SCENE_ERROR : GED_SCENE_OK;
}


static enum ged_scene_status
ged_scene_redraw_on_owner(struct ged *gedp,
		 const struct ged_scene_redraw_request *request,
		 struct ged_scene_result *result)
{
    if (!request || (request->path_count && !request->paths) ||
	request->path_count > static_cast<size_t>(INT_MAX)) {
	if (result) {
	    ged_scene_result_reset(result);
	    result->status = GED_SCENE_INVALID;
	}
	return GED_SCENE_INVALID;
    }

    struct ged_scene_reducer_request transaction =
	ged_scene_reducer_request_make(GED_SCENE_REDUCER_REDRAW, NULL);
    transaction.view = request->view;
    transaction.paths = const_cast<const char **>(request->paths);
    transaction.path_count = static_cast<int>(request->path_count);
    return ged_scene_apply_request(gedp, &transaction,
	request->paths, request->path_count, result);
}


static enum ged_scene_status
ged_scene_path_value_set(struct ged *gedp,
			 const struct ged_scene_path_request *request,
			 enum ged_scene_reducer_operation kind,
			 double value,
			 struct ged_scene_result *result)
{
    if (!request || !request->path || !request->path[0] ||
	(request->match != GED_SCENE_PATH_MATCH_EXACT &&
	 request->match != GED_SCENE_PATH_MATCH_SUBTREE &&
	 request->match != GED_SCENE_PATH_MATCH_OBJECT)) {
	if (result) {
	    ged_scene_result_reset(result);
	    result->status = GED_SCENE_INVALID;
	}
	return GED_SCENE_INVALID;
    }

    int draw_mode = -1;
    if (request->draw_mode != GED_SCENE_DRAW_DEFAULT) {
	draw_mode = ged_scene_draw_mode_internal(gedp, request->draw_mode);
	if (draw_mode < 0) {
	    if (result) {
		ged_scene_result_reset(result);
		result->status = GED_SCENE_INVALID;
	    }
	    return GED_SCENE_INVALID;
	}
    }

    struct ged_scene_reducer_request transaction =
	ged_scene_reducer_request_make_value(kind, request->path, value);
    transaction.view = request->view;
    transaction.mode = draw_mode;
    transaction.match = request->match;
    const char *paths[] = {request->path};
    return ged_scene_apply_request(gedp, &transaction, paths, 1,
	result);
}


static enum ged_scene_status
ged_scene_visibility_set_on_owner(struct ged *gedp,
			 const struct ged_scene_path_request *request,
			 int visible,
			 struct ged_scene_result *result)
{
    return ged_scene_path_value_set(gedp, request, GED_SCENE_REDUCER_VISIBILITY,
	visible ? 1.0 : 0.0, result);
}


static enum ged_scene_status
ged_scene_opacity_set_on_owner(struct ged *gedp,
		      const struct ged_scene_path_request *request,
		      double opacity,
		      struct ged_scene_result *result)
{
    if (!std::isfinite(opacity) || opacity < 0.0 || opacity > 1.0) {
	if (result) {
	    ged_scene_result_reset(result);
	    result->status = GED_SCENE_INVALID;
	}
	return GED_SCENE_INVALID;
    }
    return ged_scene_path_value_set(gedp, request, GED_SCENE_REDUCER_TRANSPARENCY,
	1.0 - opacity, result);
}


static enum ged_scene_status
ged_scene_highlight_set_on_owner(struct ged *gedp,
			const struct ged_scene_path_request *request,
			int highlighted,
			struct ged_scene_result *result)
{
    return ged_scene_path_value_set(gedp, request, GED_SCENE_REDUCER_HIGHLIGHT,
	highlighted ? 1.0 : 0.0, result);
}


static enum ged_scene_status
ged_scene_highlights_clear_on_owner(struct ged *gedp, struct ged_scene_result *result)
{
    struct ged_scene_reducer_request transaction = ged_scene_reducer_request_make(
	GED_SCENE_REDUCER_HIGHLIGHTS_CLEAR, NULL);
    return ged_scene_apply_request(gedp, &transaction, NULL, 0,
	result);
}


static enum ged_scene_status
ged_scene_occurrence_highlight_set_on_owner(struct ged *gedp,
	ged_scene_occurrence_ref occurrence, int highlighted,
	struct ged_scene_result *result)
{
    ged_draw_shape_ref shape_ref = ged_scene_occurrence_to_shape_ref(gedp,
	occurrence);
    if (!gedp || (ged_scene_occurrence_ref_is_null(occurrence) && highlighted) ||
	(!ged_scene_occurrence_ref_is_null(occurrence) &&
	 ged_draw_shape_ref_is_null(shape_ref))) {
	if (result) {
	    ged_scene_result_reset(result);
	    result->status = GED_SCENE_INVALID;
	}
	return GED_SCENE_INVALID;
    }
    struct ged_scene_reducer_request transaction = ged_scene_reducer_request_make_value(
	GED_SCENE_REDUCER_HIGHLIGHT_OCCURRENCE, NULL, highlighted ? 1.0 : 0.0);
    transaction.shape_ref = shape_ref;
    return ged_scene_apply_request(gedp, &transaction, NULL, 0,
	result);
}


static enum ged_scene_status
ged_scene_clear_on_owner(struct ged *gedp,
		const struct ged_scene_clear_request *request,
		struct ged_scene_result *result)
{
    if (!request || (request->scope != GED_SCENE_CLEAR_ALL &&
	request->scope != GED_SCENE_CLEAR_VIEW)) {
	if (result) {
	    ged_scene_result_reset(result);
	    result->status = GED_SCENE_INVALID;
	}
	return GED_SCENE_INVALID;
    }

    struct ged_scene_reducer_request transaction = ged_scene_reducer_request_make(
	request->scope == GED_SCENE_CLEAR_ALL ? GED_SCENE_REDUCER_CLEAR :
	GED_SCENE_REDUCER_CLEAR_SCOPE, NULL);
    transaction.view = request->view;
    return ged_scene_apply_request(gedp, &transaction, NULL, 0,
	result);
}


static enum ged_scene_status
ged_scene_default_draw_mode_set_on_owner(struct ged *gedp,
				enum ged_scene_draw_mode mode,
				struct ged_scene_result *result)
{
    const int draw_mode = ged_scene_draw_mode_internal(gedp, mode);
    if (mode == GED_SCENE_DRAW_DEFAULT || draw_mode < 0) {
	if (result) {
	    ged_scene_result_reset(result);
	    result->status = GED_SCENE_INVALID;
	}
	return GED_SCENE_INVALID;
    }
    struct ged_scene_reducer_request transaction = ged_scene_reducer_request_make_value(
	GED_SCENE_REDUCER_DEFAULT_DRAW_MODE, NULL, static_cast<double>(draw_mode));
    return ged_scene_apply_request(gedp, &transaction, NULL, 0,
	result);
}


static enum ged_scene_status
ged_scene_materials_changed_on_owner(struct ged *gedp,
			    struct ged_scene_result *result)
{
    struct ged_scene_reducer_request transaction = ged_scene_reducer_request_make(
	GED_SCENE_REDUCER_MATERIAL_CHANGED, NULL);
    return ged_scene_apply_request(gedp, &transaction, NULL, 0,
	result);
}


static uint64_t
ged_scene_material_revision_on_owner(const struct ged *gedp)
{
    return ged_draw_material_revision(gedp);
}


static uint64_t
ged_scene_revision_on_owner(const struct ged *gedp)
{
    return gedp ? ged_draw_scene_revision(const_cast<struct ged *>(gedp)) : 0;
}


static int
ged_scene_available_on_owner(const struct ged *gedp)
{
    return gedp ? ged_draw_scene_available(const_cast<struct ged *>(gedp)) : 0;
}


static enum ged_scene_draw_mode
ged_scene_default_draw_mode_on_owner(const struct ged *gedp)
{
    const int mode = ged_draw_default_mode(gedp);
    if (mode < GED_DRAW_MODE_WIRE || mode > GED_DRAW_MODE_EVAL_POINTS)
	return GED_SCENE_DRAW_WIRE;
    return static_cast<enum ged_scene_draw_mode>(mode);
}


static int
ged_scene_has_paths_on_owner(struct ged *gedp, struct ged_view_context *view,
		    enum ged_scene_draw_mode mode)
{
    const int internal_mode = mode == GED_SCENE_DRAW_DEFAULT ? -1 :
	ged_scene_draw_mode_internal(gedp, mode);
    if (!gedp || internal_mode < -1)
	return 0;
    return ged_draw_has_paths(gedp, view, internal_mode) ? 1 : 0;
}


static enum ged_scene_path_state
ged_scene_path_state_get_on_owner(struct ged *gedp, struct ged_view_context *view,
			 const char *path, enum ged_scene_draw_mode mode)
{
    const int internal_mode = mode == GED_SCENE_DRAW_DEFAULT ? -1 :
	ged_scene_draw_mode_internal(gedp, mode);
    if (!gedp || !path || internal_mode < -1)
	return GED_SCENE_PATH_NOT_DRAWN;
    const int state = ged_draw_path_state(gedp, view, path, internal_mode);
    if (state == 1)
	return GED_SCENE_PATH_DRAWN;
    if (state == 2)
	return GED_SCENE_PATH_PARTIALLY_DRAWN;
    return GED_SCENE_PATH_NOT_DRAWN;
}


static enum ged_scene_path_state
ged_scene_path_state_ids_on_owner(struct ged *gedp, struct ged_view_context *view,
	const unsigned long long *ids, size_t count,
	enum ged_scene_draw_mode mode)
{
    if (!gedp || !ids || !count)
	return GED_SCENE_PATH_NOT_DRAWN;

    struct bu_vls path = BU_VLS_INIT_ZERO;
    if (!ged_db_index_path_print(gedp, &path, ids, count, 0, 0)) {
	bu_vls_free(&path);
	return GED_SCENE_PATH_NOT_DRAWN;
    }
    const enum ged_scene_path_state state = ged_scene_path_state_get(
	gedp, view, bu_vls_cstr(&path), mode);
    bu_vls_free(&path);
    return state;
}


static int
ged_scene_initialize_on_owner(struct ged *gedp)
{
    return ged_scene_available(gedp);
}

static enum ged_scene_status
ged_scene_refresh_on_owner(struct ged *gedp, const struct ged_scene_redraw_request *request,
    struct ged_scene_result *result)
{
    return ged_scene_redraw(gedp, request, result);
}

static size_t
ged_scene_paths_visit_on_owner(struct ged *gedp, struct ged_view_context *view,
    enum ged_scene_draw_mode mode, enum ged_scene_path_listing listing,
    ged_scene_path_func_t callback, void *data)
{
    if (!gedp || mode < GED_SCENE_DRAW_DEFAULT ||
	mode > GED_SCENE_DRAW_EVALUATED_POINTS ||
	(listing != GED_SCENE_PATHS_DRAW_INTENTS &&
	 listing != GED_SCENE_PATHS_REALIZED_OCCURRENCES))
	return 0;
    return ged_draw_paths_visit(gedp, view, static_cast<int>(mode),
	listing == GED_SCENE_PATHS_REALIZED_OCCURRENCES, callback, data);
}

static int
ged_scene_path_append(const char *path, void *data)
{
    bu_vls_printf(static_cast<struct bu_vls *>(data), "%s\n", path);
    return 1;
}

size_t
ged_scene_paths_append(struct ged *gedp, struct ged_view_context *view,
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
ged_scene_paths_collect_private(struct ged *gedp, struct ged_view_context *view,
    enum ged_scene_draw_mode mode, enum ged_scene_path_listing listing)
{
    std::vector<std::string> paths;
    (void)ged_scene_paths_visit(gedp, view, mode, listing, ged_scene_path_collect, &paths);
    return paths;
}


static size_t
ged_scene_occurrence_count_on_owner(struct ged *gedp)
{
    const int count = gedp ? ged_draw_shape_count(gedp) : 0;
    return count > 0 ? static_cast<size_t>(count) : 0;
}


static int
ged_scene_has_occurrences_on_owner(struct ged *gedp)
{
    return ged_scene_occurrence_count(gedp) ? 1 : 0;
}


static ged_scene_occurrence_ref
ged_scene_occurrence_from_shape_ref(struct ged *gedp, ged_draw_shape_ref ref)
{
    ged_scene_occurrence_ref occurrence = GED_SCENE_OCCURRENCE_REF_NULL;
    if (!gedp || ged_draw_shape_ref_is_null(ref))
	return occurrence;
    occurrence.owner = static_cast<uint64_t>(reinterpret_cast<uintptr_t>(gedp));
    occurrence.id = static_cast<uint64_t>(ref.token);
    occurrence.generation = 1;
    return occurrence;
}


static ged_draw_shape_ref
ged_scene_occurrence_to_shape_ref(struct ged *gedp,
	ged_scene_occurrence_ref occurrence)
{
    ged_draw_shape_ref ref = GED_DRAW_SHAPE_REF_NULL;
    if (!gedp || !occurrence.owner || !occurrence.id ||
	occurrence.owner != static_cast<uint64_t>(reinterpret_cast<uintptr_t>(gedp)) ||
	occurrence.generation != 1)
	return ref;
    ref.token = static_cast<uintptr_t>(occurrence.id);
    ref.scene_revision = ged_draw_scene_revision(gedp);
    struct ged_draw_shape_record record;
    if (!ged_draw_shape_record_get(gedp, ref, &record))
	return GED_DRAW_SHAPE_REF_NULL;
    return ref;
}


extern "C" int
ged_scene_occurrence_ref_is_null(ged_scene_occurrence_ref occurrence)
{
    return !occurrence.owner && !occurrence.id && !occurrence.generation;
}


extern "C" int
ged_scene_occurrence_ref_equal(ged_scene_occurrence_ref a,
	ged_scene_occurrence_ref b)
{
    return a.owner == b.owner && a.id == b.id &&
	a.generation == b.generation;
}


static void
ged_scene_occurrence_info_fill(struct ged *gedp,
	const struct ged_draw_shape_record *record,
	struct ged_scene_occurrence_info *out)
{
    if (!record || !out)
	return;
    *out = ged_scene_occurrence_info();
    out->ref = ged_scene_occurrence_from_shape_ref(gedp, record->ref);
    out->fullpath = record->fullpath;
    out->path = record->display_name;
    out->leaf_name = record->leaf_name;
    out->path_hash = record->path_hash;
    out->view = ged_draw_shape_ref_view_context(gedp, record->ref);
    out->draw_mode = static_cast<enum ged_scene_draw_mode>(record->draw_mode);
    out->opacity = 1.0 - record->transparency;
    out->visible = record->visible;
    out->highlighted = record->highlighted;
    out->selected = record->selected;
    out->evaluated_region = record->evaluated_region;
    out->line_width = record->line_width;
    VMOVE(out->center, record->center);
}


struct ged_scene_occurrence_visit_context {
    struct ged *gedp;
    ged_scene_occurrence_func_t callback;
    void *client_data;
    size_t count;
};


static int
ged_scene_occurrence_visit_cb(const struct ged_draw_shape_record *record,
	void *client_data)
{
    struct ged_scene_occurrence_visit_context *context =
	static_cast<struct ged_scene_occurrence_visit_context *>(client_data);
    if (!context || !context->callback || !record)
	return 0;
    struct ged_scene_occurrence_info occurrence;
    ged_scene_occurrence_info_fill(context->gedp, record, &occurrence);
    context->count++;
    return context->callback(&occurrence, context->client_data);
}


static size_t
ged_scene_occurrences_visit_on_owner(struct ged *gedp,
	ged_scene_occurrence_func_t callback, void *client_data)
{
    if (!gedp || !callback)
	return 0;
    struct ged_scene_occurrence_visit_context context = {
	gedp, callback, client_data, 0
    };
    ged_draw_foreach_shape_record(gedp, ged_scene_occurrence_visit_cb,
	&context);
    return context.count;
}


struct ged_scene_candidate_visit_context {
    ged_scene_occurrence_candidate_func_t callback;
    void *client_data;
    size_t count;
};


static int
ged_scene_candidate_visit_cb(const struct ged_draw_shape_candidate *candidate,
	void *client_data)
{
    struct ged_scene_candidate_visit_context *context =
	static_cast<struct ged_scene_candidate_visit_context *>(client_data);
    if (!context || !context->callback || !candidate)
	return 0;
    struct ged_scene_occurrence_candidate semantic;
    semantic.path = candidate->path;
    semantic.instance_key = candidate->instance_key;
    semantic.draw_mode =
	static_cast<enum ged_scene_draw_mode>(candidate->draw_mode);
    context->count++;
    return context->callback(&semantic, context->client_data);
}


static size_t
ged_scene_occurrence_candidates_visit_on_owner(
    struct ged *gedp, ged_scene_occurrence_candidate_func_t callback,
    void *client_data)
{
    if (!gedp || !callback)
	return 0;
    struct ged_scene_candidate_visit_context context = {
	callback, client_data, 0
    };
    ged_draw_foreach_visible_shape_candidate(gedp,
	ged_scene_candidate_visit_cb, &context);
    return context.count;
}


static ged_scene_occurrence_ref
ged_scene_occurrence_candidate_resolve_on_owner(
    struct ged *gedp, const struct ged_scene_occurrence_candidate *candidate)
{
    if (!gedp || !candidate)
	return GED_SCENE_OCCURRENCE_REF_NULL;
    struct ged_draw_shape_candidate internal;
    internal.path = candidate->path;
    internal.instance_key = candidate->instance_key;
    internal.draw_mode = static_cast<int>(candidate->draw_mode);
    return ged_scene_occurrence_from_shape_ref(gedp,
	ged_draw_shape_ref_for_candidate(gedp, &internal));
}


static std::string
ged_scene_normalized_path(const char *path)
{
    if (!path)
	return std::string();
    while (*path == '/')
	path++;
    std::string normalized(path);
    while (!normalized.empty() && normalized.back() == '/')
	normalized.pop_back();
    return normalized;
}


static bool
ged_scene_occurrence_path_matches(const char *candidate, const char *target,
	bool include_descendants)
{
    const std::string candidate_path = ged_scene_normalized_path(candidate);
    const std::string target_path = ged_scene_normalized_path(target);
    if (candidate_path.empty() || target_path.empty())
	return false;
    if (candidate_path == target_path)
	return true;
    return include_descendants &&
	candidate_path.size() > target_path.size() &&
	candidate_path.compare(0, target_path.size(), target_path) == 0 &&
	candidate_path[target_path.size()] == '/';
}


struct ged_scene_occurrence_resolve_context {
    struct ged *gedp;
    struct ged_scene_path_request request;
    int draw_mode;
    ged_scene_occurrence_ref result;
};


static int
ged_scene_occurrence_candidate_resolve_cb(
    const struct ged_draw_shape_candidate *candidate, void *client_data)
{
    struct ged_scene_occurrence_resolve_context *context =
	static_cast<struct ged_scene_occurrence_resolve_context *>(client_data);
    if (!context || !candidate ||
	!ged_scene_occurrence_ref_is_null(context->result))
	return 0;
    if (candidate->draw_mode != context->draw_mode ||
	!ged_scene_occurrence_path_matches(candidate->path,
	    context->request.path,
	    context->request.match == GED_SCENE_PATH_MATCH_SUBTREE))
	return 1;

    struct ged_scene_occurrence_candidate semantic;
    semantic.path = candidate->path;
    semantic.instance_key = candidate->instance_key;
    semantic.draw_mode = static_cast<enum ged_scene_draw_mode>(
	candidate->draw_mode);
    context->result = ged_scene_occurrence_candidate_resolve(context->gedp,
	&semantic);
    return ged_scene_occurrence_ref_is_null(context->result) ? 1 : 0;
}


static int
ged_scene_occurrence_resolve_cb(
    const struct ged_scene_occurrence_info *occurrence, void *client_data)
{
    struct ged_scene_occurrence_resolve_context *context =
	static_cast<struct ged_scene_occurrence_resolve_context *>(client_data);
    if (!context || !occurrence ||
	!ged_scene_occurrence_ref_is_null(context->result))
	return 0;
    /* Record enumeration continues on nonzero and stops on zero. */
    if (!occurrence->visible)
	return 1;
    if (context->request.view && occurrence->view != context->request.view)
	return 1;
    if (static_cast<int>(occurrence->draw_mode) != context->draw_mode)
	return 1;

    char *fullpath = occurrence->fullpath ?
	db_path_to_string(
	    const_cast<struct db_full_path *>(occurrence->fullpath)) : NULL;
    const char *candidate = fullpath ? fullpath : occurrence->path;
    const bool matched = ged_scene_occurrence_path_matches(candidate,
	context->request.path,
	context->request.match == GED_SCENE_PATH_MATCH_SUBTREE);
    if (fullpath)
	bu_free(fullpath, "semantic occurrence resolution path");
    if (!matched)
	return 1;

    context->result = occurrence->ref;
    return 0;
}


static ged_scene_occurrence_ref
ged_scene_occurrence_resolve_on_owner(struct ged *gedp,
	const struct ged_scene_path_request *request)
{
    if (!gedp || !request || !request->path || !request->path[0] ||
	(request->match != GED_SCENE_PATH_MATCH_EXACT &&
	 request->match != GED_SCENE_PATH_MATCH_SUBTREE))
	return GED_SCENE_OCCURRENCE_REF_NULL;

    const int draw_mode = request->draw_mode == GED_SCENE_DRAW_DEFAULT ?
	ged_draw_default_mode(gedp) :
	ged_scene_draw_mode_internal(gedp, request->draw_mode);
    if (draw_mode < 0)
	return GED_SCENE_OCCURRENCE_REF_NULL;

    /* The compact registry owns current visibility and deterministic order.
     * Resolve it before any older materialized record that may still exist
     * after an interactive promotion. */
    ged_draw_shape_ref compact = ged_draw_shape_ref_for_path_match(gedp,
	request->view, draw_mode, request->path,
	request->match == GED_SCENE_PATH_MATCH_SUBTREE);
    if (!ged_draw_shape_ref_is_null(compact))
	return ged_scene_occurrence_from_shape_ref(gedp, compact);

    /* Eager and non-compact draws already have addressable occurrences. */
    struct ged_scene_occurrence_resolve_context context = {
	gedp, *request, draw_mode, GED_SCENE_OCCURRENCE_REF_NULL
    };

    /* The retained frontier is authoritative even before an offscreen/null
     * display has published a compact source.  Resolve just the matching
     * lightweight candidate; this creates no sibling occurrence records. */
    (void)ged_draw_frontier_foreach_visible_candidate(gedp, request->view,
	draw_mode, ged_scene_occurrence_candidate_resolve_cb, &context);
    if (!ged_scene_occurrence_ref_is_null(context.result))
	return context.result;

    (void)ged_scene_occurrences_visit(gedp,
	ged_scene_occurrence_resolve_cb, &context);
    if (!ged_scene_occurrence_ref_is_null(context.result))
	return context.result;
    return GED_SCENE_OCCURRENCE_REF_NULL;
}


static int
ged_scene_occurrence_get_on_owner(struct ged *gedp,
	ged_scene_occurrence_ref occurrence,
	struct ged_scene_occurrence_info *out)
{
    if (!out)
	return 0;
    ged_draw_shape_ref ref = ged_scene_occurrence_to_shape_ref(gedp,
	occurrence);
    struct ged_draw_shape_record record;
    if (ged_draw_shape_ref_is_null(ref) ||
	!ged_draw_shape_record_get(gedp, ref, &record))
	return 0;
    ged_scene_occurrence_info_fill(gedp, &record, out);
    return 1;
}


static ged_scene_occurrence_ref
ged_scene_occurrence_first_on_owner(struct ged *gedp)
{
    return ged_scene_occurrence_from_shape_ref(gedp,
	ged_draw_first_shape_ref(gedp));
}


static ged_scene_occurrence_ref
ged_scene_occurrence_advance_on_owner(struct ged *gedp,
	ged_scene_occurrence_ref occurrence, int delta)
{
    ged_draw_shape_ref ref = ged_scene_occurrence_to_shape_ref(gedp,
	occurrence);
    return ged_scene_occurrence_from_shape_ref(gedp,
	ged_draw_advance_shape_ref(gedp, ref, delta));
}


static int
ged_scene_bounds_on_owner(struct ged *gedp, vect_t *min, vect_t *max,
		 enum ged_scene_bounds_scope scope)
{
    if (!gedp || !min || !max ||
	(scope != GED_SCENE_BOUNDS_DATABASE && scope != GED_SCENE_BOUNDS_ALL))
	return 1;
    return ged_draw_bounds(gedp, min, max,
	scope == GED_SCENE_BOUNDS_ALL ? 1 : 0);
}


static uint64_t
ged_scene_highlight_revision_on_owner(const struct ged *gedp)
{
    return gedp ? ged_draw_highlight_revision(gedp) : 0;
}


static std::vector<std::string>
ged_scene_lines(const struct bu_vls *paths)
{
    std::vector<std::string> lines;
    if (!paths || !bu_vls_strlen(paths))
	return lines;
    const char *begin = bu_vls_cstr(paths);
    const char *cursor = begin;
    while (true) {
	if (*cursor != '\n' && *cursor != '\r' && *cursor != '\0') {
	    cursor++;
	    continue;
	}
	if (cursor > begin) {
	    std::string path(begin, static_cast<size_t>(cursor - begin));
	    lines.push_back(path);
	}
	if (*cursor == '\0')
	    break;
	begin = ++cursor;
    }
    return lines;
}


static void
ged_scene_result_note_lines(struct ged_scene_result *result,
			    const std::vector<std::string> &paths)
{
    if (!result)
	return;
    for (const std::string &path : paths)
	ged_scene_result_path_note(result, path.c_str());
}


extern "C" int
ged_scene_edit_scope_ref_is_null(ged_scene_edit_scope_ref scope)
{
    return (!scope.owner || !scope.id || !scope.generation) ? 1 : 0;
}


static enum ged_scene_status
ged_scene_edit_acquire_on_owner(struct ged *gedp,
		       const struct ged_scene_edit_request *request,
		       ged_scene_edit_scope_ref *scope,
		       struct ged_scene_result *result)
{
    if (result)
	ged_scene_result_reset(result);
    if (scope)
	*scope = GED_SCENE_EDIT_SCOPE_REF_NULL;
    if (!gedp || !request || !scope || !request->path ||
	!request->path[0] ||
	(request->occurrences != GED_SCENE_EDIT_EXACT_OCCURRENCE &&
	 request->occurrences != GED_SCENE_EDIT_ALL_DRAWN_OCCURRENCES)) {
	if (result)
	    result->status = GED_SCENE_INVALID;
	return GED_SCENE_INVALID;
    }

    if (request->draw_mode != GED_SCENE_DRAW_DEFAULT &&
	ged_scene_draw_mode_internal(gedp, request->draw_mode) < 0) {
	    if (result)
		result->status = GED_SCENE_INVALID;
	    return GED_SCENE_INVALID;
    }

    struct ged_scene_edit_internal_result internal_result;
    ged_scene_edit_internal_result_init(&internal_result);
    const uint64_t revision_before = ged_draw_scene_revision(gedp);
    const int ret = ged_scene_edit_acquire_internal(gedp, request, scope,
	&internal_result);
    const uint64_t revision_after = ret > 0 ?
	ged_scene_revision_advance(gedp) : ged_draw_scene_revision(gedp);
    const std::vector<std::string> changed_paths =
	ged_scene_lines(&internal_result.paths);
    if (result) {
	result->status = ret < 0 ? GED_SCENE_ERROR :
	    (ret > 0 ? GED_SCENE_OK : GED_SCENE_NOT_FOUND);
	result->changed = ret > 0;
	result->group_count = internal_result.replaced_root_count;
	result->revision_before = revision_before;
	result->revision_after = revision_after;
	result->conflict_count = internal_result.conflict_count;
	result->diagnostic = bu_vls_cstr(&internal_result.errors);
	ged_scene_result_note_lines(result, changed_paths);
    }
    if (ret > 0) {
	std::vector<const char *> path_views;
	path_views.reserve(changed_paths.size());
	for (const std::string &path : changed_paths)
	    path_views.push_back(path.c_str());
	ged_scene_delta_dispatch_internal(gedp, GED_SCENE_DELTA_EDIT_SCOPE,
	    request->view, path_views.data(), path_views.size(),
	    path_views.empty(), internal_result.replaced_root_count, 0, 1,
	    revision_before, revision_after,
	    bu_vls_cstr(&internal_result.errors));
    }
    ged_scene_edit_internal_result_free(&internal_result);
    return ret < 0 ? GED_SCENE_ERROR :
	(ret > 0 ? GED_SCENE_OK : GED_SCENE_NOT_FOUND);
}


static enum ged_scene_status
ged_scene_edit_release_on_owner(struct ged *gedp,
		       ged_scene_edit_scope_ref scope,
		       enum ged_scene_edit_outcome outcome,
		       struct ged_scene_result *result)
{
    if (result)
	ged_scene_result_reset(result);
    if (!gedp || ged_scene_edit_scope_ref_is_null(scope) ||
	(outcome != GED_SCENE_EDIT_CANCEL &&
	 outcome != GED_SCENE_EDIT_COMMIT)) {
	if (result)
	    result->status = GED_SCENE_INVALID;
	return GED_SCENE_INVALID;
    }

    struct ged_scene_edit_internal_result internal_result;
    ged_scene_edit_internal_result_init(&internal_result);
    const uint64_t revision_before = ged_draw_scene_revision(gedp);
    const int ret = ged_scene_edit_release_internal(gedp, scope, outcome,
	&internal_result);
    const uint64_t revision_after = ret >= 0 ?
	ged_scene_revision_advance(gedp) : ged_draw_scene_revision(gedp);
    const std::vector<std::string> changed_paths =
	ged_scene_lines(&internal_result.paths);
    if (result) {
	result->status = ret < 0 ? GED_SCENE_ERROR : GED_SCENE_OK;
	result->changed = ret >= 0;
	result->group_count = internal_result.replaced_root_count;
	result->revision_before = revision_before;
	result->revision_after = revision_after;
	result->conflict_count = internal_result.conflict_count;
	result->diagnostic = bu_vls_cstr(&internal_result.errors);
	ged_scene_result_note_lines(result, changed_paths);
    }
    if (ret >= 0) {
	std::vector<const char *> path_views;
	path_views.reserve(changed_paths.size());
	for (const std::string &path : changed_paths)
	    path_views.push_back(path.c_str());
	ged_scene_delta_dispatch_internal(gedp, GED_SCENE_DELTA_EDIT_SCOPE,
	    NULL, path_views.data(), path_views.size(), path_views.empty(),
	    internal_result.replaced_root_count, 0, 1, revision_before,
	    revision_after, bu_vls_cstr(&internal_result.errors));
    }
    ged_scene_edit_internal_result_free(&internal_result);
    return ret < 0 ? GED_SCENE_ERROR : GED_SCENE_OK;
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
    enum ged_scene_status status = GED_SCENE_ERROR;
    if (!ged_owner_invoke_private(gedp, [&]() { status = work(); })) {
	ged_scene_result_reset(result);
	if (result) {
	    result->status = GED_SCENE_ERROR;
	    result->diagnostic = "owner-context scene dispatch failed";
	}
	return GED_SCENE_ERROR;
    }
    return status;
}

extern "C" enum ged_scene_status
ged_scene_draw(struct ged *gedp,
	       const struct ged_scene_draw_request *request,
	       struct ged_scene_result *result)
{
    return ged_scene_owner_status(gedp, result, [&]() {
	return ged_scene_draw_on_owner(gedp, request, result);
    });
}

extern "C" enum ged_scene_status
ged_scene_erase(struct ged *gedp,
		const struct ged_scene_erase_request *request,
		struct ged_scene_result *result)
{
    return ged_scene_owner_status(gedp, result, [&]() {
	return ged_scene_erase_on_owner(gedp, request, result);
    });
}

extern "C" enum ged_scene_status
ged_scene_redraw(struct ged *gedp,
		 const struct ged_scene_redraw_request *request,
		 struct ged_scene_result *result)
{
    return ged_scene_owner_status(gedp, result, [&]() {
	return ged_scene_redraw_on_owner(gedp, request, result);
    });
}

extern "C" enum ged_scene_status
ged_scene_visibility_set(struct ged *gedp,
			 const struct ged_scene_path_request *request,
			 int visible,
			 struct ged_scene_result *result)
{
    return ged_scene_owner_status(gedp, result, [&]() {
	return ged_scene_visibility_set_on_owner(gedp, request, visible, result);
    });
}

extern "C" enum ged_scene_status
ged_scene_opacity_set(struct ged *gedp,
		      const struct ged_scene_path_request *request,
		      double opacity,
		      struct ged_scene_result *result)
{
    return ged_scene_owner_status(gedp, result, [&]() {
	return ged_scene_opacity_set_on_owner(gedp, request, opacity, result);
    });
}

extern "C" enum ged_scene_status
ged_scene_highlight_set(struct ged *gedp,
			const struct ged_scene_path_request *request,
			int highlighted,
			struct ged_scene_result *result)
{
    return ged_scene_owner_status(gedp, result, [&]() {
	return ged_scene_highlight_set_on_owner(gedp, request, highlighted, result);
    });
}

extern "C" enum ged_scene_status
ged_scene_highlights_clear(struct ged *gedp, struct ged_scene_result *result)
{
    return ged_scene_owner_status(gedp, result, [&]() {
	return ged_scene_highlights_clear_on_owner(gedp, result);
    });
}

extern "C" enum ged_scene_status
ged_scene_occurrence_highlight_set(struct ged *gedp,
	ged_scene_occurrence_ref occurrence, int highlighted,
	struct ged_scene_result *result)
{
    return ged_scene_owner_status(gedp, result, [&]() {
	return ged_scene_occurrence_highlight_set_on_owner(gedp, occurrence, highlighted, result);
    });
}

extern "C" enum ged_scene_status
ged_scene_clear(struct ged *gedp,
		const struct ged_scene_clear_request *request,
		struct ged_scene_result *result)
{
    return ged_scene_owner_status(gedp, result, [&]() {
	return ged_scene_clear_on_owner(gedp, request, result);
    });
}

extern "C" enum ged_scene_status
ged_scene_default_draw_mode_set(struct ged *gedp,
				enum ged_scene_draw_mode mode,
				struct ged_scene_result *result)
{
    return ged_scene_owner_status(gedp, result, [&]() {
	return ged_scene_default_draw_mode_set_on_owner(gedp, mode, result);
    });
}

extern "C" enum ged_scene_status
ged_scene_materials_changed(struct ged *gedp,
			    struct ged_scene_result *result)
{
    return ged_scene_owner_status(gedp, result, [&]() {
	return ged_scene_materials_changed_on_owner(gedp, result);
    });
}

extern "C" uint64_t
ged_scene_material_revision(const struct ged *gedp)
{
    return ged_scene_owner_value<uint64_t>(
	const_cast<struct ged *>(gedp), 0, [&]() {
	    return ged_scene_material_revision_on_owner(gedp);
	});
}

extern "C" uint64_t
ged_scene_revision(const struct ged *gedp)
{
    return ged_scene_owner_value<uint64_t>(
	const_cast<struct ged *>(gedp), 0, [&]() {
	    return ged_scene_revision_on_owner(gedp);
	});
}

extern "C" int
ged_scene_available(const struct ged *gedp)
{
    return ged_scene_owner_value<int>(
	const_cast<struct ged *>(gedp), 0, [&]() {
	    return ged_scene_available_on_owner(gedp);
	});
}

extern "C" enum ged_scene_draw_mode
ged_scene_default_draw_mode(const struct ged *gedp)
{
    return ged_scene_owner_value<enum ged_scene_draw_mode>(
	const_cast<struct ged *>(gedp), GED_SCENE_DRAW_WIRE, [&]() {
	    return ged_scene_default_draw_mode_on_owner(gedp);
	});
}

extern "C" int
ged_scene_has_paths(struct ged *gedp, struct ged_view_context *view,
		    enum ged_scene_draw_mode mode)
{
    return ged_scene_owner_value<int>(
	gedp, 0, [&]() {
	    return ged_scene_has_paths_on_owner(gedp, view, mode);
	});
}

extern "C" enum ged_scene_path_state
ged_scene_path_state_get(struct ged *gedp, struct ged_view_context *view,
			 const char *path, enum ged_scene_draw_mode mode)
{
    return ged_scene_owner_value<enum ged_scene_path_state>(
	gedp, GED_SCENE_PATH_NOT_DRAWN, [&]() {
	    return ged_scene_path_state_get_on_owner(gedp, view, path, mode);
	});
}

extern "C" enum ged_scene_path_state
ged_scene_path_state_ids(struct ged *gedp, struct ged_view_context *view,
	const unsigned long long *ids, size_t count,
	enum ged_scene_draw_mode mode)
{
    return ged_scene_owner_value<enum ged_scene_path_state>(
	gedp, GED_SCENE_PATH_NOT_DRAWN, [&]() {
	    return ged_scene_path_state_ids_on_owner(gedp, view, ids, count, mode);
	});
}

extern "C" int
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

extern "C" enum ged_scene_status
ged_scene_refresh(struct ged *gedp, const struct ged_scene_redraw_request *request,
	struct ged_scene_result *result)
{
    return ged_scene_owner_operation(gedp, result, [&]() {
	return ged_scene_update_on_owner(gedp, request, result, true);
    });
}

extern "C" size_t
ged_scene_paths_visit(struct ged *gedp, struct ged_view_context *view,
    enum ged_scene_draw_mode mode, enum ged_scene_path_listing listing,
    ged_scene_path_func_t callback, void *data)
{
    return ged_scene_owner_value<size_t>(
	gedp, 0, [&]() {
	    return ged_scene_paths_visit_on_owner(gedp, view, mode, listing, callback, data);
	});
}

extern "C" size_t
ged_scene_occurrence_count(struct ged *gedp)
{
    return ged_scene_owner_value<size_t>(
	gedp, 0, [&]() {
	    return ged_scene_occurrence_count_on_owner(gedp);
	});
}

extern "C" int
ged_scene_has_occurrences(struct ged *gedp)
{
    return ged_scene_owner_value<int>(
	gedp, 0, [&]() {
	    return ged_scene_has_occurrences_on_owner(gedp);
	});
}

extern "C" size_t
ged_scene_occurrences_visit(struct ged *gedp,
	ged_scene_occurrence_func_t callback, void *client_data)
{
    return ged_scene_owner_value<size_t>(
	gedp, 0, [&]() {
	    return ged_scene_occurrences_visit_on_owner(gedp, callback, client_data);
	});
}

extern "C" size_t
ged_scene_occurrence_candidates_visit(
    struct ged *gedp, ged_scene_occurrence_candidate_func_t callback,
    void *client_data)
{
    return ged_scene_owner_value<size_t>(
	gedp, 0, [&]() {
	    return ged_scene_occurrence_candidates_visit_on_owner(gedp, callback, client_data);
	});
}

extern "C" ged_scene_occurrence_ref
ged_scene_occurrence_candidate_resolve(
    struct ged *gedp, const struct ged_scene_occurrence_candidate *candidate)
{
    return ged_scene_owner_value<ged_scene_occurrence_ref>(
	gedp, GED_SCENE_OCCURRENCE_REF_NULL, [&]() {
	    return ged_scene_occurrence_candidate_resolve_on_owner(gedp, candidate);
	});
}

extern "C" ged_scene_occurrence_ref
ged_scene_occurrence_resolve(struct ged *gedp,
	const struct ged_scene_path_request *request)
{
    return ged_scene_owner_value<ged_scene_occurrence_ref>(
	gedp, GED_SCENE_OCCURRENCE_REF_NULL, [&]() {
	    return ged_scene_occurrence_resolve_on_owner(gedp, request);
	});
}

extern "C" int
ged_scene_occurrence_get(struct ged *gedp,
	ged_scene_occurrence_ref occurrence,
	struct ged_scene_occurrence_info *out)
{
    return ged_scene_owner_value<int>(
	gedp, 0, [&]() {
	    return ged_scene_occurrence_get_on_owner(gedp, occurrence, out);
	});
}

extern "C" ged_scene_occurrence_ref
ged_scene_occurrence_first(struct ged *gedp)
{
    return ged_scene_owner_value<ged_scene_occurrence_ref>(
	gedp, GED_SCENE_OCCURRENCE_REF_NULL, [&]() {
	    return ged_scene_occurrence_first_on_owner(gedp);
	});
}

extern "C" ged_scene_occurrence_ref
ged_scene_occurrence_advance(struct ged *gedp,
	ged_scene_occurrence_ref occurrence, int delta)
{
    return ged_scene_owner_value<ged_scene_occurrence_ref>(
	gedp, GED_SCENE_OCCURRENCE_REF_NULL, [&]() {
	    return ged_scene_occurrence_advance_on_owner(gedp, occurrence, delta);
	});
}

extern "C" int
ged_scene_bounds(struct ged *gedp, vect_t *min, vect_t *max,
		 enum ged_scene_bounds_scope scope)
{
    return ged_scene_owner_value<int>(
	gedp, 1, [&]() {
	    return ged_scene_bounds_on_owner(gedp, min, max, scope);
	});
}

extern "C" uint64_t
ged_scene_highlight_revision(const struct ged *gedp)
{
    return ged_scene_owner_value<uint64_t>(
	const_cast<struct ged *>(gedp), 0, [&]() {
	    return ged_scene_highlight_revision_on_owner(gedp);
	});
}

extern "C" enum ged_scene_status
ged_scene_edit_acquire(struct ged *gedp,
		       const struct ged_scene_edit_request *request,
		       ged_scene_edit_scope_ref *scope,
		       struct ged_scene_result *result)
{
    return ged_scene_owner_status(gedp, result, [&]() {
	return ged_scene_edit_acquire_on_owner(gedp, request, scope, result);
    });
}

extern "C" enum ged_scene_status
ged_scene_edit_release(struct ged *gedp,
		       ged_scene_edit_scope_ref scope,
		       enum ged_scene_edit_outcome outcome,
		       struct ged_scene_result *result)
{
    return ged_scene_owner_status(gedp, result, [&]() {
	return ged_scene_edit_release_on_owner(gedp, scope, outcome, result);
    });
}

extern "C" ged_scene_observer_token
ged_scene_observer_add(struct ged *gedp, ged_scene_observer_func_t callback, void *client_data)
{
    return ged_scene_owner_value<ged_scene_observer_token>(gedp, 0, [&]() {
	return ged_scene_observer_add_on_owner_private(gedp, callback, client_data);
    });
}

extern "C" int
ged_scene_observer_remove(struct ged *gedp, ged_scene_observer_token token)
{
    return ged_scene_owner_value<int>(gedp, 0, [&]() {
	return ged_scene_observer_remove_on_owner_private(gedp, token);
    });
}

/*
 * Local Variables:
 * mode: C++
 * tab-width: 8
 * c-basic-offset: 4
 * indent-tabs-mode: t
 * c-file-style: "stroustrup"
 * End:
 * ex: shiftwidth=4 tabstop=8
 */
