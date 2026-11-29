/*              G E D _ S C E N E _ S E L E C T I O N . C P P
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
/** @file ged_scene_selection.cpp
 * Present semantic selection through sparse view and scene deltas.
 */
#include "common.h"
#include <algorithm>
#include <iterator>
#include "ged/draw.h"
#include "ged/selection.h"
#include "./ged_draw_view_private.h"
#include "./ged_private.h"
#include "./ged_selection_private.h"
#include "./ged_scene_backend_private.h"

struct GedSceneSelection {
    std::set<std::string> presented_paths;
    uint64_t presented_scene_revision = 0;
};

struct ged_selection_source_record_info {
    std::string database_path;
    std::string instance_key;
    std::string owner_group_path;
};


static int
ged_selection_source_path_matches(const std::string &selected,
				  const char *record_path)
{
    if (selected.empty() || !record_path)
	return 0;

    std::string rpath = ged_selection_canonical_path_private(record_path);
    if (rpath.empty())
	return 0;
    if (rpath == selected)
	return 1;
    if (rpath.size() > selected.size() &&
	    rpath.compare(0, selected.size(), selected) == 0 &&
	    rpath[selected.size()] == '/')
	return 1;

    std::string selected_semantic =
	ged_selection_semantic_path_private(selected.c_str());
    std::string record_semantic =
	ged_selection_semantic_path_private(record_path);
    if (selected_semantic.empty() || record_semantic.empty())
	return 0;
    if (record_semantic == selected_semantic)
	return 1;
    if (record_semantic.size() > selected_semantic.size() &&
	    record_semantic.compare(0, selected_semantic.size(),
		selected_semantic) == 0 &&
	    record_semantic[selected_semantic.size()] == '/')
	return 1;
    return 0;
}

static int
ged_selection_source_record_matches_path(
	const struct ged_selection_source_record_info &rec,
	const std::string &path)
{
    if (path.empty())
	return 0;

    if (ged_selection_source_path_matches(path, rec.database_path.c_str()))
	return 1;

    if (ged_selection_source_path_matches(path, rec.owner_group_path.c_str()))
	return 1;

    if (!rec.instance_key.empty() &&
	    ged_selection_canonical_path_private(rec.instance_key.c_str()) == path)
	return 1;

    if (!rec.database_path.empty() && path.find('/') == std::string::npos) {
	std::vector<std::string> elements;
	ged_selection_path_split_private(elements, rec.database_path.c_str());
	if (!elements.empty() &&
		ged_selection_strip_comb_instance_suffix_private(elements.back()) == path)
	    return 1;
    }
    return 0;
}

struct ged_selection_source_collect_ctx {
    std::vector<ged_selection_source_record_info> *records;
};

static int
ged_selection_source_collect_cb(
	struct ged *UNUSED(gedp),
	const struct ged_draw_obol_database_source_record *record,
	void *ud)
{
    struct ged_selection_source_collect_ctx *ctx =
	(struct ged_selection_source_collect_ctx *)ud;
    if (!ctx || !ctx->records || !record || !record->valid)
	return 1;

    struct ged_selection_source_record_info info;
    if (record->database_path)
	info.database_path =
	    ged_selection_canonical_path_private(record->database_path);
    if (record->instance_key)
	info.instance_key =
	    ged_selection_canonical_path_private(record->instance_key);
    if (record->owner_group_path)
	info.owner_group_path =
	    ged_selection_canonical_path_private(record->owner_group_path);
    if (!info.database_path.empty() || !info.instance_key.empty())
	ctx->records->push_back(info);
    return 1;
}

static int
ged_selection_source_records_collect(
	struct ged *gedp,
	std::vector<ged_selection_source_record_info> &records)
{
    records.clear();
    struct ged_selection_source_collect_ctx ctx;
    ctx.records = &records;
    int ret = ged_draw_obol_database_source_records_foreach(gedp, 0,
	    ged_selection_source_collect_cb, &ctx);
    return ret >= 0 ? 1 : 0;
}

static int
ged_scene_selection_present(struct ged *gedp, void *data)
{
    GedSceneSelection *state = static_cast<GedSceneSelection *>(data);
    if (!gedp || !state)
	return 0;

    const std::set<std::string> effective_paths = ged_selection_paths_collect_private(gedp);

    std::vector<std::string> added;
    std::vector<std::string> removed;
    std::set_difference(effective_paths.begin(), effective_paths.end(),
	state->presented_paths.begin(), state->presented_paths.end(),
	std::back_inserter(added));
    std::set_difference(state->presented_paths.begin(),
	state->presented_paths.end(), effective_paths.begin(),
	effective_paths.end(),
	std::back_inserter(removed));

    const uint64_t scene_revision = ged_draw_scene_revision(gedp);
    if (scene_revision != state->presented_scene_revision) {
	/* Newly drawn sources must inherit retained semantic selection even when
	 * the selection itself did not change.  Indexed source routing keeps this
	 * proportional to selected paths, not total scene size. */
	for (const std::string &path : effective_paths) {
	    if (std::find(added.begin(), added.end(), path) == added.end())
		added.push_back(path);
	}
    }

    std::vector<const char *> added_paths;
    std::vector<const char *> removed_paths;
    std::vector<const char *> selected_path_views;
    added_paths.reserve(added.size());
    removed_paths.reserve(removed.size());
    selected_path_views.reserve(effective_paths.size());
    for (const std::string &path : added)
	added_paths.push_back(path.c_str());
    for (const std::string &path : removed)
	removed_paths.push_back(path.c_str());
    for (const std::string &path : effective_paths)
	selected_path_views.push_back(path.c_str());

    int changed = 0;
    struct bu_ptbl *views = ged_view_set_views_ctx(gedp);
    for (size_t i = 0; views && i < BU_PTBL_LEN(views); i++) {
	struct ged_view_context *view_ctx =
	    (struct ged_view_context *)BU_PTBL_GET(views, i);
	if (!view_ctx)
	    continue;
	if (ged_selection_apply_path_delta(view_ctx,
		GED_SELECTION_SELECTED_PATH,
		added_paths.empty() ? NULL : added_paths.data(),
		added_paths.size(),
		removed_paths.empty() ? NULL : removed_paths.data(),
		removed_paths.size()))
	    changed = 1;
    }

    if ((!added_paths.empty() || !removed_paths.empty()) &&
	ged_scene_backend_selection_private(gedp,
	    added_paths.empty() ? NULL : added_paths.data(), added_paths.size(),
	    removed_paths.empty() ? NULL : removed_paths.data(),
	    removed_paths.size(),
	    selected_path_views.empty() ? NULL : selected_path_views.data(),
	    selected_path_views.size()))
	changed = 1;

    state->presented_paths = effective_paths;
    state->presented_scene_revision = scene_revision;
    return changed;
}

static int
ged_scene_selection_path_valid(struct ged *gedp, const char *path, void *UNUSED(data))
{
    std::vector<ged_selection_source_record_info> records;
    if (!ged_selection_source_records_collect(gedp, records))
	return 0;
    for (const auto &record : records) {
	if (ged_selection_source_record_matches_path(record, path))
	    return 1;
    }
    return 0;
}

void
ged_scene_selection_create_private(struct ged *gedp)
{
    if (!gedp || !gedp->i || !gedp->i->i || gedp->i->i->scene_selection)
	return;
    GedSceneSelection *state = new GedSceneSelection;
    gedp->i->i->scene_selection = state;
    ged_selection_presenter_set_private(gedp, ged_scene_selection_present, state);
    ged_selection_path_validator_set_private(gedp, ged_scene_selection_path_valid, nullptr);
}

void
ged_scene_selection_destroy_private(struct ged *gedp)
{
    if (!gedp || !gedp->i || !gedp->i->i)
	return;
    GedSceneSelection *state = gedp->i->i->scene_selection;
    if (!state)
	return;
    ged_selection_presenter_clear_private(gedp, ged_scene_selection_present, state);
    ged_selection_path_validator_set_private(gedp, nullptr, nullptr);
    delete state;
    gedp->i->i->scene_selection = nullptr;
}
