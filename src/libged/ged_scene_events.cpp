/*                         G E D _ S C E N E _ E V E N T S . C P P
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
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
 * You should have received a copy of the GNU Lesser General Public License
 * along with this file; see the file named COPYING for more information.
 */
/** @file ged_scene_events.cpp
 * Scene, index, and selection reconciliation behind the GED event boundary.
 */
#include "common.h"
#include <algorithm>
#include <unordered_set>
#include "ged/db_index.h"
#include "ged/selection.h"
#include "./ged_private.h"
#include "./ged_db_index_private.h"
#include "./ged_draw_private.h"
#include "./ged_event_private.h"

static void
ged_event_result_note_name(struct ged_event_result *result,
			   const char *name)
{
    if (!result || !name || !name[0])
	return;
    if (std::find(result->paths.begin(), result->paths.end(), name) ==
	    result->paths.end())
	result->paths.emplace_back(name);
}

static void
ged_event_result_note_draw(struct ged_event_result *result,
			   const struct ged_scene_reducer_result *draw_result)
{
    if (!result || !draw_result)
	return;
    for (size_t i = 0; i < draw_result->path_count; i++)
	ged_event_result_note_name(result, draw_result->paths[i]);
    if (bu_vls_strlen(&draw_result->errors)) {
	if (!result->diagnostic.empty())
	    result->diagnostic.push_back('\n');
	result->diagnostic.append(bu_vls_cstr(&draw_result->errors));
    }
}

static void
ged_event_collect_index_affected_paths(struct ged *gedp,
				       const std::string &name,
				       std::vector<std::string> &paths)
{
    if (!gedp || name.empty() || !ged_db_index_available(gedp))
	return;

    size_t path_len = ged_db_index_path_resolve(gedp, name.c_str(), nullptr,
	    0);
    if (!path_len)
	return;

    std::vector<ged_db_index_id> ids(path_len);
    if (ged_db_index_path_resolve(gedp, name.c_str(), ids.data(),
		ids.size()) != path_len || ids.empty())
	return;

    ged_db_index_id object_id = ids.back();
    size_t affected_count = ged_db_index_affected_path_count(gedp, object_id,
	    0);
    for (size_t row = 0; row < affected_count; row++) {
	size_t affected_len = ged_db_index_affected_path_at(gedp, object_id,
		row, nullptr, 0, 0);
	if (!affected_len)
	    continue;

	std::vector<ged_db_index_id> affected_ids(affected_len);
	if (ged_db_index_affected_path_at(gedp, object_id, row,
		    affected_ids.data(), affected_ids.size(), 0) !=
		affected_len)
	    continue;

	struct bu_vls printed = BU_VLS_INIT_ZERO;
	if (ged_db_index_path_print(gedp, &printed, affected_ids.data(),
		    affected_ids.size(), 0, 0) &&
		bu_vls_strlen(&printed)) {
	    std::string path = bu_vls_cstr(&printed);
	    if (std::find(paths.begin(), paths.end(), path) == paths.end())
		paths.push_back(path);
	}
	bu_vls_free(&printed);
    }
}

static int
ged_event_apply_draw_txn(struct ged *gedp,
			 struct ged_scene_reducer_request *txn,
			 struct ged_event_result *result)
{
    struct ged_scene_reducer_result draw_result;
    ged_scene_reducer_result_init(&draw_result);
    int ret = ged_scene_reduce(gedp, txn, &draw_result);
    ged_event_result_note_draw(result, &draw_result);
    ged_scene_reducer_result_free(&draw_result);
    return ret;
}

static int
ged_event_reconcile_draw(struct ged *gedp,
			 const ged_event_owned &event,
			 struct ged_event_result *result)
{
    int ret = 0;

    if (event.librt)
	return 0;

    switch (event.kind) {
	case GED_EVENT_OBJECT_REMOVED: {
	    if (event.name.empty())
		return 0;
	    struct ged_scene_reducer_request txn =
		ged_scene_reducer_request_make(GED_SCENE_REDUCER_SOURCE_UPDATED,
			event.name.c_str());
	    txn.removed = 1;
	    ret = ged_event_apply_draw_txn(gedp, &txn, result);
	    break;
	}
	case GED_EVENT_OBJECT_RENAMED: {
	    if (event.name.empty() || event.new_name.empty())
		return 0;
	    struct ged_scene_reducer_request txn =
		ged_scene_reducer_request_make(GED_SCENE_REDUCER_SOURCE_RENAMED,
			event.name.c_str());
	    txn.new_path = event.new_name.c_str();
	    ret = ged_event_apply_draw_txn(gedp, &txn, result);
	    break;
	}
	case GED_EVENT_OBJECT_ADDED:
	case GED_EVENT_OBJECT_MODIFIED:
	case GED_EVENT_COMB_TREE_CHANGED:
	case GED_EVENT_ATTRIBUTE_CHANGED: {
	    if (event.name.empty())
		return 0;
	    std::vector<std::string> affected_paths;
	    ged_event_collect_index_affected_paths(gedp, event.name,
		    affected_paths);
	    struct ged_scene_reducer_request txn =
		ged_scene_reducer_request_make(GED_SCENE_REDUCER_SOURCE_UPDATED,
		    event.name.c_str());
	    std::vector<const char *> affected_path_views;
	    affected_path_views.reserve(affected_paths.size());
	    for (const std::string &affected_path : affected_paths)
		affected_path_views.push_back(affected_path.c_str());
	    txn.paths = affected_path_views.data();
	    txn.path_count = static_cast<int>(affected_path_views.size());
	    txn.redraw = event.redraw ? 1 : 0;
	    ret = ged_event_apply_draw_txn(gedp, &txn, result);
	    for (const std::string &affected_path : affected_paths)
		ged_event_result_note_name(result, affected_path.c_str());
	    break;
	}
	case GED_EVENT_OBJECT_VISIBILITY_CHANGED: {
	    if (event.name.empty())
		return 0;
	    std::vector<std::string> affected_paths;
	    ged_event_collect_index_affected_paths(gedp, event.name,
		    affected_paths);
	    struct directory *dp = db_lookup(gedp->dbip, event.name.c_str(),
		    LOOKUP_QUIET);
	    int visible = (!dp || !(dp->d_flags & RT_DIR_HIDDEN)) ? 1 : 0;
	    struct ged_scene_reducer_request txn =
		ged_scene_reducer_request_make_value(GED_SCENE_REDUCER_VISIBILITY,
			event.name.c_str(), visible ? 1.0 : 0.0);
	    ret = ged_event_apply_draw_txn(gedp, &txn, result);
	    for (const std::string &affected_path : affected_paths)
		ged_event_result_note_name(result, affected_path.c_str());
	    break;
	}
	case GED_EVENT_COMB_INSTANCE_REMOVED: {
	    if (!event.path.empty()) {
		struct ged_scene_reducer_request erase_txn =
		    ged_scene_reducer_request_make(GED_SCENE_REDUCER_ERASE_PREFIX,
			    event.path.c_str());
		ret += ged_event_apply_draw_txn(gedp, &erase_txn, result);
	    }
	    if (!event.parent_name.empty()) {
		struct ged_scene_reducer_request parent_txn =
		    ged_scene_reducer_request_make(GED_SCENE_REDUCER_SOURCE_UPDATED,
			    event.parent_name.c_str());
		parent_txn.redraw = 1;
		int parent_ret = ged_event_apply_draw_txn(gedp, &parent_txn,
			result);
		if (parent_ret < 0)
		    ret = parent_ret;
		else if (ret >= 0)
		    ret += parent_ret;
	    }
	    break;
	}
	case GED_EVENT_OBJECT_REFERENCES_REMOVED: {
	    if (event.name.empty())
		return 0;
	    if (!event.parent_name.empty()) {
		std::string removed_path = event.path;
		if (removed_path.empty() && !event.child_name.empty())
		    removed_path = event.parent_name + "/" + event.child_name;
		if (!removed_path.empty()) {
		    struct ged_scene_reducer_request erase_txn =
			ged_scene_reducer_request_make(GED_SCENE_REDUCER_ERASE_PREFIX,
				removed_path.c_str());
		    ret += ged_event_apply_draw_txn(gedp, &erase_txn,
			    result);
		}
		struct ged_scene_reducer_request parent_txn =
		    ged_scene_reducer_request_make(GED_SCENE_REDUCER_SOURCE_UPDATED,
			    event.parent_name.c_str());
		parent_txn.redraw = 1;
		int parent_ret = ged_event_apply_draw_txn(gedp, &parent_txn,
			result);
		if (parent_ret < 0)
		    ret = parent_ret;
		else if (ret >= 0)
		    ret += parent_ret;
		break;
	    }
	    struct ged_scene_reducer_request txn =
		ged_scene_reducer_request_make(GED_SCENE_REDUCER_SOURCE_REFERENCES_REMOVED,
			event.name.c_str());
	    ret = ged_event_apply_draw_txn(gedp, &txn, result);
	    break;
	}
	case GED_EVENT_MATERIAL_CHANGED: {
	    std::vector<std::string> affected_paths;
	    if (!event.name.empty())
		ged_event_collect_index_affected_paths(gedp, event.name,
		    affected_paths);
	    std::vector<const char *> affected_path_views;
	    affected_path_views.reserve(affected_paths.size());
	    for (const std::string &affected_path : affected_paths)
		affected_path_views.push_back(affected_path.c_str());
	    struct ged_scene_reducer_request changed =
		ged_scene_reducer_request_make(GED_SCENE_REDUCER_MATERIAL_CHANGED,
		    nullptr);
	    changed.paths = affected_path_views.empty() ? nullptr :
		affected_path_views.data();
	    changed.path_count = (int)affected_path_views.size();
	    ret = ged_event_apply_draw_txn(gedp, &changed, result);
	    for (const std::string &affected_path : affected_paths)
		ged_event_result_note_name(result, affected_path.c_str());
	    break;
	}
	case GED_EVENT_BATCH_REBUILD: {
	    struct ged_scene_reducer_request txn =
		ged_scene_reducer_request_make(GED_SCENE_REDUCER_REDRAW, nullptr);
	    ret = ged_event_apply_draw_txn(gedp, &txn, result);
	    break;
	}
	case GED_EVENT_DATABASE_METADATA_CHANGED:
	case GED_EVENT_NONE:
	default:
	    ret = 0;
	    break;
    }

    if (ret >= 0 && !event.name.empty() &&
	(event.kind == GED_EVENT_OBJECT_ADDED || event.kind == GED_EVENT_OBJECT_MODIFIED ||
	 event.kind == GED_EVENT_OBJECT_REMOVED || event.kind == GED_EVENT_OBJECT_RENAMED)) {
	/* Shader image objects are dependencies outside combination trees. */
	struct ged_scene_reducer_request texture =
	    ged_scene_reducer_request_make(GED_SCENE_REDUCER_MATERIAL_CHANGED,
		event.name.c_str());
	texture.texture_change = 1;
	texture.texture_revision_before = ged_draw_material_revision(gedp);
	const int refreshed = ged_event_apply_draw_txn(gedp, &texture, result);
	ret = refreshed < 0 ? refreshed : ret + refreshed;
    }
    return ret;
}

static void
ged_event_reconcile_selection(struct ged *gedp,
			      struct ged_event_result *result)
{
    if (!result || !ged_selection_state_available(gedp))
	return;

    int recomputed = ged_selection_recompute(gedp, nullptr);
    int draw_synced = ged_selection_present_private(gedp);
    result->selection_changed = (recomputed || draw_synced) ? 1 : 0;
}

static int
ged_event_events_affect_selection(const std::vector<ged_event_owned> &events)
{
    for (const ged_event_owned &event : events) {
	if (event.kind != GED_EVENT_DATABASE_METADATA_CHANGED)
	    return 1;
    }
    return 0;
}

static int
ged_event_reconcile_db_index(struct ged *gedp, const ged_event_owned &event)
{
    int ret = 0;

    switch (event.kind) {
	case GED_EVENT_OBJECT_ADDED:
	    if (!event.name.empty()) {
		ret += ged_db_index_note_object_name_change(gedp,
			event.name.c_str(), GED_DB_INDEX_OBJECT_ADDED);
	    }
	    break;
	case GED_EVENT_OBJECT_REMOVED:
	    if (!event.name.empty()) {
		ret += ged_db_index_note_object_name_change(gedp,
			event.name.c_str(), GED_DB_INDEX_OBJECT_REMOVED);
	    }
	    break;
	case GED_EVENT_OBJECT_RENAMED:
	    if (!event.name.empty()) {
		ret += ged_db_index_note_object_name_change(gedp,
			event.name.c_str(), GED_DB_INDEX_OBJECT_REMOVED);
	    }
	    if (!event.new_name.empty()) {
		ret += ged_db_index_note_object_name_change(gedp,
			event.new_name.c_str(), GED_DB_INDEX_OBJECT_ADDED);
	    }
	    break;
	case GED_EVENT_OBJECT_MODIFIED:
	case GED_EVENT_OBJECT_VISIBILITY_CHANGED:
	case GED_EVENT_COMB_TREE_CHANGED:
	    if (!event.name.empty()) {
		ret += ged_db_index_note_object_name_change(gedp,
			event.name.c_str(), GED_DB_INDEX_OBJECT_CHANGED);
	    }
	    break;
	case GED_EVENT_ATTRIBUTE_CHANGED:
	case GED_EVENT_MATERIAL_CHANGED:
	    break;
	case GED_EVENT_COMB_INSTANCE_REMOVED:
	    if (!event.parent_name.empty()) {
		ret += ged_db_index_note_object_name_change(gedp,
			event.parent_name.c_str(), GED_DB_INDEX_OBJECT_CHANGED);
	    }
	    break;
	case GED_EVENT_OBJECT_REFERENCES_REMOVED:
	    if (!event.parent_name.empty()) {
		ret += ged_db_index_note_object_name_change(gedp,
			event.parent_name.c_str(), GED_DB_INDEX_OBJECT_CHANGED);
	    }
	    break;
	case GED_EVENT_BATCH_REBUILD:
	    if (ged_db_index_available(gedp)) {
		ged_db_index_invalidate_private(gedp);
		ret += 1;
	    }
	    break;
	case GED_EVENT_DATABASE_METADATA_CHANGED:
	case GED_EVENT_NONE:
	default:
	    break;
    }

    return ret;
}

enum ged_event_status
ged_scene_events_reconcile_private(struct ged *gedp,
    const std::vector<ged_event_owned> &coalesced,
    struct ged_event_result *result, void *UNUSED(data))
{
    result->scene_revision_before = ged_draw_scene_revision(gedp);
    int status = 0;
    int index_status = 0;
    std::unordered_set<std::string> material_names;
    for (const ged_event_owned &event : coalesced) {
	if (event.kind == GED_EVENT_MATERIAL_CHANGED && !event.name.empty())
	    material_names.insert(event.name);
    }
    for (const ged_event_owned &event : coalesced)
	index_status += ged_event_reconcile_db_index(gedp, event);
    if (index_status && !ged_db_index_prepare_private(gedp)) {
	result->diagnostic = "event index preparation failed; drawing is unchanged";
	result->status = GED_EVENT_ERROR;
	result->scene_revision_after = result->scene_revision_before;
	return result->status;
    }
    for (const ged_event_owned &event : coalesced) {
	/* A paired material event refreshes retained path metadata as well as
	 * effective color.  Do not first treat the attribute notification as a
	 * geometry mutation and re-expand the same combination. */
	const int covered_material_attribute =
	    event.kind == GED_EVENT_ATTRIBUTE_CHANGED &&
	    material_names.find(event.name) != material_names.end();
	int ret = covered_material_attribute ? 0 :
	    ged_event_reconcile_draw(gedp, event, result);
	if (ret < 0) {
	    status = ret;
	    if (!result->diagnostic.empty())
		result->diagnostic.push_back('\n');
	    result->diagnostic.append("event draw reconciliation failed");
	    if (!event.name.empty())
		result->diagnostic.append(": ").append(event.name);
	} else if (status >= 0) {
	    status += ret;
	}

	ged_event_result_note_name(result, event.name.c_str());
	ged_event_result_note_name(result, event.path.c_str());
	ged_event_result_note_name(result, event.new_name.c_str());
	ged_event_result_note_name(result, event.parent_name.c_str());
	ged_event_result_note_name(result, event.child_name.c_str());
    }

    result->db_index_change_count = index_status > 0 ?
	static_cast<size_t>(index_status) : 0;
    result->draw_change_count = status > 0 ?
	static_cast<size_t>(status) : 0;
    if (ged_event_events_affect_selection(coalesced))
	ged_event_reconcile_selection(gedp, result);
    result->status = status < 0 ? GED_EVENT_ERROR : GED_EVENT_OK;
    result->scene_revision_after = ged_draw_scene_revision(gedp);
    return result->status;

}

int
ged_scene_events_has_consumers_private(struct ged *gedp, void *UNUSED(data))
{
    return gedp && (ged_db_index_available(gedp) ||
	ged_draw_has_shapes(gedp) || ged_draw_has_groups(gedp) ||
	ged_selection_count(gedp, nullptr) > 0);
}
