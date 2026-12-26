/*       D R A W _ O B O L _ P R O G R E S S I V E . C P P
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
 * You should have received a copy of the GNU Lesser General Public
 * License along with this file; see the file named COPYING for more
 * information.
 */
/** @file draw_obol_progressive.cpp
 *
 * Progressive/deferred realization, child AABB prewarming, child expansion, and autoview follow for the GED/Obol bridge.
 */

#include "common.h"

#include "ged/display_obol_private.h"

#include "BObol/BDatabaseSource.h"
#include "BObol/BADC.h"
#include "BObol/BDrawCache.h"
#include "BObol/BGrid.h"
#include "BObol/BInit.h"
#include "BObol/BImageSource.h"
#include "BObol/BDisplayEndpoint.h"
#include "BObol/BLodRealization.h"
#include "BObol/BLodService.h"
#include "BObol/BMeshShape.h"
#include "BObol/BSceneController.h"
#include "BObol/BSceneGroup.h"
#include "BObol/BSnapAction.h"
#include "BObol/BSourceRealization.h"
#include "BObol/BViewportImage.h"
#include "BObol/BVListShape.h"
#include "BObol/BViewAttachment.h"
#include "BObol/BViewController.h"
#include "BObol/BViewQuery.h"
#include "BObol/BViewStore.h"
#include "bg/line_layer.h"
#include "bg/plane.h"
#include "bg/polygon.h"
#include "bv.h"
#include "bu/file.h"
#include "bu/hash.h"
#include "bu/malloc.h"
#include "bu/parallel.h"
#include "bu/path.h"
#include "bu/str.h"
#include "bu/datetime.h"
#include "bu/units.h"
#include "bu/vls.h"
#include "ged.h"
#include "ged/db_index.h"
#include "ged/draw.h"
#include "ged/display.h"
#include "ged/selection.h"
#include "ged/view.h"
#include "icv.h"
#include "rt/db5.h"
#include "rt/db_fullpath.h"
#include "rt/search.h"
#include "rt/view.h"
#include "vmath.h"

#include "./ged_bobol_private.hpp"
#include "./draw_obol_bridge_private.hpp"
#include "./draw_obol_overlay_private.hpp"
#include "./ged_draw_view_private.h"
#include "./ged_private.h"
#include "../libBObol/transaction_fault_private.h"

#include <algorithm>
#include <Inventor/SbVec2f.h>
#include <Inventor/nodes/SoGroup.h>
#include <Inventor/nodes/SoNode.h>
#include <Inventor/nodes/SoSeparator.h>
#include <Inventor/tools/SbModernUtils.h>
#include <Obol/cad/SoCADAssembly.h>
#include <float.h>
#include <inttypes.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <atomic>
#include <memory>
#include <new>
#include <set>
#include <string>
#include <system_error>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "./draw_obol_progressive_private.hpp"

static size_t ged_obol_submit_region_bounds_async(
    struct ged *gedp,
    struct ged_view_context *view_ctx,
    const std::unordered_set<std::string> &names,
    int draw_mode);
static int ged_obol_leaf_manifest_record_from_occurrence(
    BObolCompactManifestOccurrence &record,
    const BObolCompactOccurrence &occurrence);

ged_obol_progressive_provider_data::~ged_obol_progressive_provider_data(void)
{
    if (deferred_job)
	deferred_job->cancel();
    for (const std::shared_ptr<ged_obol_deferred_realization_job> &job :
	 pending_jobs) {
	if (job)
	    job->cancel();
    }
    for (const std::shared_ptr<ged_obol_deferred_realization_job> &job :
	 retired_jobs) {
	if (job)
	    job->cancel();
    }
    deferred_job.reset();
    pending_jobs.clear();
    retired_jobs.clear();
}


static void
ged_obol_source_expansion_status_clear(
    struct ged_draw_obol_source_expansion_status *status)
{
    if (status)
	memset(status, 0, sizeof(*status));
}

static void
ged_obol_source_prewarm_status_clear(
    struct ged_draw_obol_source_prewarm_status *status)
{
    if (status)
	memset(status, 0, sizeof(*status));
}

static void
ged_obol_source_expansion_status_accumulate(
    struct ged_draw_obol_source_expansion_status *dst,
    const struct ged_draw_obol_source_expansion_status *src)
{
    if (!dst || !src)
	return;
    dst->child_count += src->child_count;
    dst->considered += src->considered;
    dst->expanded += src->expanded;
    dst->existing += src->existing;
    dst->skipped_non_union += src->skipped_non_union;
    dst->skipped_duplicate_instance += src->skipped_duplicate_instance;
    dst->expanded_non_union += src->expanded_non_union;
    dst->expanded_duplicate_instance +=
	src->expanded_duplicate_instance;
    dst->skipped_invalid += src->skipped_invalid;
    dst->remaining += src->remaining;
    dst->proxy_published += src->proxy_published;
    dst->metadata_applied += src->metadata_applied;
    dst->comb_sources += src->comb_sources;
    dst->leaf_sources += src->leaf_sources;
}

static void
ged_obol_source_prewarm_status_accumulate(
    struct ged_draw_obol_source_prewarm_status *dst,
    const struct ged_draw_obol_source_prewarm_status *src)
{
    if (!dst || !src)
	return;
    dst->child_count += src->child_count;
    dst->considered += src->considered;
    dst->submitted += src->submitted;
    dst->already_cached += src->already_cached;
    dst->skipped_non_union += src->skipped_non_union;
    dst->skipped_duplicate_instance += src->skipped_duplicate_instance;
    dst->shared_request += src->shared_request;
    dst->non_union_children += src->non_union_children;
    dst->duplicate_instances += src->duplicate_instances;
    dst->skipped_invalid += src->skipped_invalid;
    dst->remaining += src->remaining;
    dst->comb_sources += src->comb_sources;
    dst->leaf_sources += src->leaf_sources;
}

static const char *ged_obol_child_object_name(
    const struct ged_db_index_child *child);

struct ged_obol_source_frontier_entry {
    std::string path;
    std::string instance_key;
    size_t depth;
    size_t order;
    int priority;
};

static std::string ged_obol_child_instance_key(
    struct ged_view_context *view_ctx,
    const char *parent_instance_key,
    const struct ged_db_index_child *child,
    int draw_mode);

static std::vector<ged_obol_source_frontier_entry>
ged_obol_current_source_frontier(
    struct ged *gedp,
    struct ged_view_context *view_ctx,
    const char *root_path,
    int draw_mode)
{
    std::vector<ged_obol_source_frontier_entry> frontier;
    if (!root_path || !root_path[0])
	return frontier;

    BObolSceneController *scene = ged_draw_obol_scene_controller(gedp);
    if (!scene)
	return frontier;

    std::vector<std::string> instance_keys;
    ged_obol_collect_database_source_instance_keys_matching(instance_keys,
	scene, view_ctx, root_path, 0, 1, draw_mode);
    for (const std::string &instance_key : instance_keys) {
	SoBRLDatabaseSource *source =
	    scene->findDatabaseSourceInstance(instance_key.c_str());
	BObolDatabaseSourceSummary summary;
	if (!source || !source->getSummary(summary) || !summary.valid ||
	    summary.path.getLength() == 0)
	    continue;

	size_t path_len = ged_db_index_path_resolve(gedp,
	    summary.path.getString(), NULL, 0);
	if (!path_len)
	    continue;
	std::vector<ged_db_index_id> path_ids(path_len);
	if (ged_db_index_path_resolve(gedp, summary.path.getString(),
		path_ids.data(), path_ids.size()) != path_len)
	    continue;
	const ged_db_index_id parent_id = path_ids.back();
	const size_t child_count = ged_db_index_child_count(gedp, parent_id);
	if (!child_count)
	    continue;

	int missing_priority = 0;
	for (size_t row = 0; row < child_count; row++) {
	    struct ged_db_index_child child;
	    memset(&child, 0, sizeof(child));
	    if (!ged_db_index_child_at(gedp, parent_id, row, &child))
		continue;
	    const std::string child_key = ged_obol_child_instance_key(view_ctx,
		instance_key.c_str(), &child, draw_mode);
	    SoBRLDatabaseSource *child_source = child_key.empty() ? NULL :
		scene->findDatabaseSourceInstance(child_key.c_str());
	    if (!child_key.empty() && !child_source)
		missing_priority = std::max(missing_priority,
		    child.record.is_comb ? 1 : 2);
	    if (child_source && !child.record.is_comb) {
		BObolDatabaseSourceSummary child_summary;
		if (!child_source->getSummary(child_summary) ||
		    !child_summary.valid ||
		    (child_summary.realizedShapeCount == 0 &&
		     child_summary.realizedMeshCount == 0)) {
		    missing_priority = std::max(missing_priority, 3);
		}
	    }
	}
	if (!missing_priority)
	    continue;

	ged_obol_source_frontier_entry entry;
	entry.path = summary.path.getString();
	entry.instance_key = instance_key;
	entry.depth = 0;
	entry.order = frontier.size();
	entry.priority = missing_priority;
	int in_component = 0;
	for (const char c : entry.path) {
	    if (c == '/') {
		in_component = 0;
	    } else if (!in_component) {
		entry.depth++;
		in_component = 1;
	    }
	}
	frontier.push_back(entry);
    }

    std::stable_sort(frontier.begin(), frontier.end(),
	[](const ged_obol_source_frontier_entry &a,
	   const ged_obol_source_frontier_entry &b) {
	    if (a.priority != b.priority)
		return a.priority > b.priority;
	    if (a.depth != b.depth)
		return a.depth > b.depth;
	    return a.order > b.order;
	});
    return frontier;
}

static std::string
ged_obol_child_instance_key(struct ged_view_context *view_ctx,
	const char *parent_instance_key,
	const struct ged_db_index_child *child,
	int draw_mode)
{
    if (!child || !child->record.valid)
	return std::string();

    std::string key = parent_instance_key && parent_instance_key[0] ?
	ged_obol_database_source_base_instance_key(parent_instance_key) :
	std::string();
    if (key.empty())
	return std::string();

    const char *occurrence_name = child->record.name;
    if (!occurrence_name || !occurrence_name[0])
	occurrence_name = ged_obol_child_object_name(child);
    if (!occurrence_name || !occurrence_name[0])
	return std::string();

    key += "/";
    key += occurrence_name;
    key += "#bool=";
    key += std::to_string(child->bool_op);
    if (draw_mode >= 0 && draw_mode != GED_DRAW_MODE_WIRE &&
	!ged_obol_view_scope_is_independent(view_ctx)) {
	key += ged_obol_database_source_mode_key_marker;
	key += std::to_string(draw_mode);
    }
    return key;
}

static constexpr size_t ged_obol_aabb_edge_count = 12;
static constexpr size_t ged_obol_aabb_corner_count = 8;
static constexpr size_t ged_obol_edge_vertex_count = 2;
static constexpr size_t ged_obol_aabb_line_point_count =
    ged_obol_aabb_edge_count * ged_obol_edge_vertex_count;
static constexpr size_t ged_obol_point_coordinate_count = 3;

static void
ged_obol_aabb_proxy_line_set(const point_t bmin,
			     const point_t bmax,
			     point_t points[ged_obol_aabb_line_point_count],
			     int commands[ged_obol_aabb_line_point_count])
{
    point_t corners[ged_obol_aabb_corner_count];
    static const int edges[ged_obol_aabb_edge_count]
	[ged_obol_edge_vertex_count] = {
	{0, 1}, {1, 2}, {2, 3}, {3, 0},
	{4, 5}, {5, 6}, {6, 7}, {7, 4},
	{0, 4}, {1, 5}, {2, 6}, {3, 7}
    };

    VSET(corners[0], bmin[X], bmin[Y], bmin[Z]);
    VSET(corners[1], bmax[X], bmin[Y], bmin[Z]);
    VSET(corners[2], bmax[X], bmax[Y], bmin[Z]);
    VSET(corners[3], bmin[X], bmax[Y], bmin[Z]);
    VSET(corners[4], bmin[X], bmin[Y], bmax[Z]);
    VSET(corners[5], bmax[X], bmin[Y], bmax[Z]);
    VSET(corners[6], bmax[X], bmax[Y], bmax[Z]);
    VSET(corners[7], bmin[X], bmax[Y], bmax[Z]);

    for (size_t i = 0; i < ged_obol_aabb_edge_count; i++) {
	const size_t point = i * ged_obol_edge_vertex_count;
	VMOVE(points[point], corners[edges[i][0]]);
	VMOVE(points[point + 1], corners[edges[i][1]]);
	commands[point] = GED_DRAW_VIEW_LINE_MOVE;
	commands[point + 1] = GED_DRAW_VIEW_LINE_DRAW;
    }
}

static int
ged_obol_apply_cached_path_metadata(struct ged *gedp,
				    const char *path,
				    struct ged_draw_obol_source_expansion_status *status)
{
    if (!gedp || !gedp->dbip || !path || !path[0])
	return 0;

    struct BObolDrawMetadataRecord metadata;
    bobol_draw_metadata_record_init(&metadata);
    const char *metadata_path = ged_obol_skip_leading_slash(path);
    if (!metadata_path || !metadata_path[0])
	return 0;

    if (bobol_draw_path_metadata_cache_get(gedp->dbip, metadata_path,
	    &metadata) != BRLCAD_OK)
	return 0;
    if (!metadata.directoryFound)
	return 0;

    if (!ged_draw_obol_database_source_apply_draw_metadata_for_path(gedp,
	    path, &metadata))
	return 0;

    if (status)
	status->metadata_applied++;
    return 1;
}

static int
ged_obol_apply_index_record_metadata(
    struct ged *gedp,
    const char *path,
    const struct ged_db_index_record *record,
    struct ged_draw_obol_source_expansion_status *status)
{
    if (!record || !record->valid || !record->dp)
	return ged_obol_apply_cached_path_metadata(gedp, path, status);

    struct BObolDrawMetadataRecord metadata;
    bobol_draw_metadata_record_init(&metadata);
    metadata.directoryFound = 1;
    metadata.isPhony = (record->dp->d_addr == RT_DIR_PHONY_ADDR) ? 1 : 0;
    metadata.flags = record->dp->d_flags;
    metadata.majorType = record->dp->d_major_type;
    metadata.minorType = record->dp->d_minor_type;
    metadata.isSolid = (record->dp->d_flags & RT_DIR_SOLID) ? 1 : 0;
    metadata.isComb = (record->dp->d_flags & RT_DIR_COMB) ? 1 : 0;
    metadata.isRegion = (record->dp->d_flags & RT_DIR_REGION) ? 1 : 0;
    metadata.isHidden = (record->dp->d_flags & RT_DIR_HIDDEN) ? 1 : 0;

    if (ged_draw_obol_database_source_apply_draw_metadata_for_path(gedp,
	    path, &metadata)) {
	if (status)
	    status->metadata_applied++;
	return 1;
    }

    return ged_obol_apply_cached_path_metadata(gedp, path, status);
}

static int
ged_obol_publish_aabb_bounds_for_instance(
    BObolSceneController *scene,
    const char *source_instance_key,
    const point_t bmin,
    const point_t bmax)
{
    if (!scene || !source_instance_key || !source_instance_key[0] ||
	!bmin || !bmax)
	return 0;

    point_t points[ged_obol_aabb_line_point_count];
    int commands[ged_obol_aabb_line_point_count];
    ged_obol_aabb_proxy_line_set(bmin, bmax, points, commands);

    std::vector<SbVec3f> obol_points;
    std::vector<int32_t> obol_commands;
    std::vector<double> precise_points;
    obol_points.reserve(ged_obol_aabb_line_point_count);
    obol_commands.reserve(ged_obol_aabb_line_point_count);
    precise_points.reserve(ged_obol_aabb_line_point_count *
	ged_obol_point_coordinate_count);
    for (size_t i = 0; i < ged_obol_aabb_line_point_count; i++) {
	obol_points.push_back(SbVec3f(
	    static_cast<float>(points[i][X]),
	    static_cast<float>(points[i][Y]),
	    static_cast<float>(points[i][Z])));
	obol_commands.push_back(ged_obol_vlist_command_from_ged(commands[i], i));
	precise_points.push_back(points[i][X]);
	precise_points.push_back(points[i][Y]);
	precise_points.push_back(points[i][Z]);
    }

    BObolExternalLineSet line_set;
    line_set.points = obol_points.data();
    line_set.commands = obol_commands.data();
    line_set.precisePoints = precise_points.data();
    line_set.count = static_cast<int>(ged_obol_aabb_line_point_count);
    line_set.sourceType = "proxy";
    line_set.geometryKind = "aabb";
    /* External publication derives this same complete AABB from the line
     * points and commits its exact source-bounds record with the shape. */
    return scene->publishDatabaseSourceInstanceExternalLineSet(
	source_instance_key, line_set);
}


static int
ged_obol_aabb_proxy_bounds(
    struct ged *gedp,
    const char *cache_name,
    int refresh_missing,
    point_t bounds_min,
    point_t bounds_max)
{
    if (!gedp || !gedp->dbip || !cache_name || !cache_name[0])
	return 0;

    struct BObolDrawProxyRecord record;
    bobol_draw_proxy_record_init(&record);
    if (bobol_draw_proxy_cache_get(gedp->dbip, cache_name,
	    BOBOL_DRAW_CACHE_PROXY_AABB, &record) != BRLCAD_OK) {
	if (!refresh_missing)
	    return 0;
	if (bobol_draw_proxy_cache_refresh(gedp->dbip, cache_name,
		BOBOL_DRAW_CACHE_PROXY_AABB, NULL) != BRLCAD_OK ||
	    bobol_draw_proxy_cache_get(gedp->dbip, cache_name,
		BOBOL_DRAW_CACHE_PROXY_AABB, &record) != BRLCAD_OK)
	    return 0;
    }
    constexpr size_t bounds_endpoint_count = 2;
    if (record.pointCount != bounds_endpoint_count)
	return 0;

    VMOVE(bounds_min, record.points[0]);
    VMOVE(bounds_max, record.points[1]);
    return 1;
}

static int
ged_obol_publish_aabb_proxy_for_path(
    struct ged *gedp,
    struct ged_view_context *view_ctx,
    const char *path,
    const char *source_instance_key,
    const char *cache_name,
    int draw_mode,
    int refresh_missing,
    struct ged_draw_obol_source_expansion_status *status)
{
    if (!gedp || !gedp->dbip || !path || !path[0] ||
	!cache_name || !cache_name[0])
	return 0;
    (void)view_ctx;
    (void)draw_mode;

    point_t boundsMin;
    point_t boundsMax;
    if (!ged_obol_aabb_proxy_bounds(gedp, cache_name, refresh_missing,
	    boundsMin, boundsMax))
	return 0;

    BObolSceneController *scene = ged_draw_obol_scene_controller(gedp);
    int published = ged_obol_publish_aabb_bounds_for_instance(scene,
	source_instance_key, boundsMin, boundsMax);
    if (published && status)
	status->proxy_published++;
    return published;
}

struct ged_obol_cheap_local_bounds {
    point_t bmin;
    point_t bmax;
};

struct ged_obol_cheap_bounds_context {
    struct ged *gedp;
    struct bg_tess_tol ttol;
    struct bn_tol tol;
    /* Bounds are object-local and may be reused by every occurrence in the
     * initial structural proxy snapshot. */
    std::unordered_map<ged_db_index_id, ged_obol_cheap_local_bounds>
	objectBounds;
    std::unordered_set<ged_db_index_id> activeObjects;
    /* When cacheOnly is set, never compute a fresh AABB with rt_bound_instance
     * on the calling (UI) thread.  Treat an object with no cached proxy AABB as
     * "not yet available", record its name in missingNames, and return failure
     * so the caller can compute it on the LoD worker pool instead.  Keeps the
     * coarse outline's bounds work off the UI thread on a cold first draw. */
    int cacheOnly;
    std::unordered_set<std::string> missingNames;
};

static int
ged_obol_transform_bounds(point_t outMin, point_t outMax,
    const point_t localMin, const point_t localMax, const mat_t matrix)
{
    VSETALL(outMin, INFINITY);
    VSETALL(outMax, -INFINITY);
    for (int corner = 0; corner < 8; corner++) {
	point_t local = {
	    (corner & 1) ? localMax[X] : localMin[X],
	    (corner & 2) ? localMax[Y] : localMin[Y],
	    (corner & 4) ? localMax[Z] : localMin[Z]
	};
	point_t transformed;
	MAT4X3PNT(transformed, matrix, local);
	if (!isfinite(transformed[X]) || !isfinite(transformed[Y]) ||
	    !isfinite(transformed[Z]))
	    return 0;
	VMINMAX(outMin, outMax, transformed);
    }
    return 1;
}

static int
ged_obol_cheap_local_bounds_object(ged_obol_cheap_bounds_context &ctx,
    ged_db_index_id objectId, point_t boundsMin, point_t boundsMax)
{
    struct ged_db_index_record record;
    memset(&record, 0, sizeof(record));
    if (!ged_db_index_record_get(ctx.gedp, objectId, &record) ||
	!record.valid || !record.dp)
	return 0;

    const ged_db_index_id canonicalId = record.object_id ?
	record.object_id : record.id;

    auto cached = ctx.objectBounds.find(canonicalId);
    if (cached != ctx.objectBounds.end()) {
	VMOVE(boundsMin, cached->second.bmin);
	VMOVE(boundsMax, cached->second.bmax);
	return 1;
    }

    ged_obol_cheap_local_bounds local;
    const char *objectName = record.dp->d_namep;
    struct BObolDrawProxyRecord cachedProxy;
    bobol_draw_proxy_record_init(&cachedProxy);
    if (objectName && objectName[0] &&
	bobol_draw_proxy_cache_get(ctx.gedp->dbip, objectName,
	    BOBOL_DRAW_CACHE_PROXY_AABB, &cachedProxy) == BRLCAD_OK &&
	cachedProxy.pointCount == 2) {
	VMOVE(local.bmin, cachedProxy.points[0]);
	VMOVE(local.bmax, cachedProxy.points[1]);
	ctx.objectBounds.emplace(canonicalId, local);
	VMOVE(boundsMin, local.bmin);
	VMOVE(boundsMax, local.bmax);
	return 1;
    }

    /* Cache-only: do not compute a fresh AABB on this (UI) thread.  Record the
     * name so the caller can schedule the computation on the LoD worker pool,
     * and report the object as not-yet-available. */
    if (ctx.cacheOnly) {
	if (objectName && objectName[0])
	    ctx.missingNames.insert(objectName);
	return 0;
    }

    if (!record.is_comb) {
	mat_t identity;
	MAT_IDN(identity);
	if (rt_bound_instance(&local.bmin, &local.bmax, record.dp,
	    ctx.gedp->dbip, &ctx.ttol, &ctx.tol, &identity) < 0)
	    return 0;
	ctx.objectBounds.emplace(canonicalId, local);
	VMOVE(boundsMin, local.bmin);
	VMOVE(boundsMax, local.bmax);
	return 1;
    }

    if (!ctx.activeObjects.insert(canonicalId).second)
	return 0;
    VSETALL(boundsMin, INFINITY);
    VSETALL(boundsMax, -INFINITY);
    int haveBounds = 0;
    const size_t childCount = ged_db_index_child_count(ctx.gedp,
	canonicalId);
    for (size_t row = 0; row < childCount; row++) {
	struct ged_db_index_child child;
	memset(&child, 0, sizeof(child));
	if (!ged_db_index_child_at(ctx.gedp, canonicalId, row, &child) ||
	    !child.record.valid)
	    continue;
	mat_t childMatrix;
	point_t childMin;
	point_t childMax;
	const ged_db_index_id childId = child.record.object_id ?
	    child.record.object_id : child.record.id;
	if (!ged_obol_cheap_local_bounds_object(ctx, childId, childMin,
		childMax))
	    continue;
	if (child.matrix_valid)
	    MAT_COPY(childMatrix, child.matrix);
	else
	    MAT_IDN(childMatrix);
	point_t transformedMin;
	point_t transformedMax;
	if (!ged_obol_transform_bounds(transformedMin, transformedMax,
		childMin, childMax, childMatrix))
	    continue;
	VMINMAX(boundsMin, boundsMax, transformedMin);
	VMINMAX(boundsMin, boundsMax, transformedMax);
	haveBounds = 1;
    }
    ctx.activeObjects.erase(canonicalId);
    if (haveBounds) {
	VMOVE(local.bmin, boundsMin);
	VMOVE(local.bmax, boundsMax);
	ctx.objectBounds.emplace(canonicalId, local);
    }
    return haveBounds;
}

/* Initial proxy publication must remain bounded: it is the synchronous part
 * of an interactive draw.  These limits provide a useful, colored structural
 * outline without turning a large assembly walk into a full realization. */
static const size_t ged_obol_structural_proxy_max_nodes = 128;
static const size_t ged_obol_structural_proxy_max_proxies = 64;
static const size_t ged_obol_structural_proxy_max_depth = 2;
static const size_t ged_obol_structural_proxy_max_metadata = 64;

struct ged_obol_structural_proxy_node {
    std::string path;
    std::string objectName;
    std::string instanceKey;
    std::string parentInstanceKey;
    struct ged_db_index_record record;
    int boolOp;
    size_t row;
    /* This is relative to the root source.  The root source owns its own
     * placement matrix, so compact occurrences must not bake it in. */
    SbMatrix localMatrix;
    point_t boundsMin;
    point_t boundsMax;
    int orientedBoundsValid = 0;
    point_t orientedBounds[8];
    int publishBounds;
    int metadataValid;
    struct BObolDrawMetadataRecord metadata;
};

struct ged_obol_structural_proxy_context {
    struct ged *gedp;
    struct ged_view_context *viewCtx;
    int drawMode;
    uint32_t sourceRevision;
    ged_obol_cheap_bounds_context boundsContext;
    std::vector<ged_obol_structural_proxy_node> nodes;
    std::unordered_set<ged_db_index_id> persistedBounds;
    size_t proxyCount;
    size_t metadataCount;
    /* Traversal caps.  Defaulted to the bounded synchronous limits; the
     * progressive provider raises them over successive frames to deepen the
     * compact-occurrence coarse outline without exploding scene-graph nodes. */
    size_t maxNodes;
    size_t maxProxies;
    size_t maxDepth;
    size_t maxMetadata;
};

static void
ged_obol_structural_proxy_context_init_caps(
	struct ged_obol_structural_proxy_context &ctx)
{
    ctx.maxNodes = ged_obol_structural_proxy_max_nodes;
    ctx.maxProxies = ged_obol_structural_proxy_max_proxies;
    ctx.maxDepth = ged_obol_structural_proxy_max_depth;
    ctx.maxMetadata = ged_obol_structural_proxy_max_metadata;
}

static int
ged_obol_structural_proxy_metadata(struct ged_obol_structural_proxy_context &ctx,
	const char *path, struct BObolDrawMetadataRecord *metadata)
{
    if (!metadata || !ctx.gedp || !ctx.gedp->dbip || !path || !path[0] ||
	ctx.metadataCount >= ctx.maxMetadata)
	return 0;

    ctx.metadataCount++;
    bobol_draw_metadata_record_init(metadata);
    const char *cache_path = ged_obol_skip_leading_slash(path);
    if (!cache_path || !cache_path[0])
	return 0;
    if (bobol_draw_path_metadata_cache_get(ctx.gedp->dbip, cache_path,
	metadata) != BRLCAD_OK &&
	bobol_draw_path_metadata_cache_refresh(ctx.gedp->dbip, cache_path,
	NULL) != BRLCAD_OK)
	return 0;
    if (!metadata->directoryFound)
	return bobol_draw_path_metadata_cache_get(ctx.gedp->dbip, cache_path,
	metadata) == BRLCAD_OK && metadata->directoryFound;
    return 1;
}

static int
ged_obol_collect_structural_proxy_children(
	struct ged_obol_structural_proxy_context &ctx,
	ged_db_index_id parentId,
	const std::string &parentPath,
	const std::string &parentInstanceKey,
	const SbMatrix &parentLocalMatrix,
	size_t depth)
{
    if (!ctx.gedp || !ctx.gedp->dbip || parentPath.empty() ||
	parentInstanceKey.empty())
	return 0;

    const size_t childCount = ged_db_index_child_count(ctx.gedp, parentId);
    int collected = 0;
    for (size_t row = 0; row < childCount; row++) {
	if (ctx.nodes.size() >= ctx.maxNodes) {
	    break;
	}

	struct ged_db_index_child child;
	memset(&child, 0, sizeof(child));
	if (!ged_db_index_child_at(ctx.gedp, parentId, row, &child) ||
	    !child.record.valid)
	    continue;
	const char *childName = ged_obol_child_object_name(&child);
	if (!childName || !childName[0])
	    continue;

	std::string childPath(parentPath);
	if (!childPath.empty())
	    childPath += "/";
	childPath += childName;
	const std::string childInstanceKey = ged_obol_child_instance_key(
	    ctx.viewCtx, parentInstanceKey.c_str(), &child, ctx.drawMode);
	if (childInstanceKey.empty())
	    continue;

	const ged_db_index_id childId = child.record.object_id ?
	    child.record.object_id : child.record.id;

	ged_obol_structural_proxy_node node;
	node.path = childPath;
	node.objectName = childName;
	node.instanceKey = childInstanceKey;
	node.parentInstanceKey = parentInstanceKey;
	node.record = child.record;
	node.boolOp = child.bool_op;
	node.row = child.row;
	node.localMatrix = child.matrix_valid ?
	    ged_obol_sbmatrix_from_mat(child.matrix) : SbMatrix::identity();
	node.localMatrix.multRight(parentLocalMatrix);
	VSETALL(node.boundsMin, 0.0);
	VSETALL(node.boundsMax, 0.0);
	node.publishBounds = 0;
	node.metadataValid = ged_obol_structural_proxy_metadata(ctx,
	    childPath.c_str(), &node.metadata);

	/* Box each primitive leaf: the coarse outline is per-leaf so a leaf's
	 * box is replaced in place by its own realized geometry as it streams
	 * in (mergeCompactOccurrences matches by leaf path).  Combs are recursed
	 * through -- regions and material boundaries no longer stop the walk --
	 * except at the depth cap, where a comb is boxed as one node until a
	 * deeper deepening pass reaches its leaves. */
	const int semanticBoundary = !child.record.is_comb ||
	    depth >= ctx.maxDepth;
	if (semanticBoundary) {
	    if (ctx.proxyCount >= ctx.maxProxies) {
		break;
	    }
	    point_t boundsMin;
	    point_t boundsMax;
	    if (!ged_obol_cheap_local_bounds_object(ctx.boundsContext, childId,
		    boundsMin, boundsMax))
		continue;
	    VMOVE(node.boundsMin, boundsMin);
	    VMOVE(node.boundsMax, boundsMax);
	    /* The recursive walk is memoized in memory.  Only the bounded set of
	     * proxy roots published by this snapshot needs persistent warm-start
	     * storage; persisting every descendant made first draw dominated by
	     * thousands of individual LMDB writes. */
	    if (ctx.persistedBounds.insert(childId).second) {
		point_t cacheBounds[2];
		VMOVE(cacheBounds[0], boundsMin);
		VMOVE(cacheBounds[1], boundsMax);
		(void)bobol_draw_proxy_cache_store(ctx.gedp->dbip, childName,
		    BOBOL_DRAW_CACHE_PROXY_AABB, cacheBounds, 2, NULL);
	    }
	    node.publishBounds = 1;
	    ctx.proxyCount++;
	}

	ctx.nodes.push_back(node);
	collected = 1;
	if (!semanticBoundary &&
	    !ged_obol_collect_structural_proxy_children(ctx, childId,
		childPath, childInstanceKey, node.localMatrix, depth + 1))
	    continue;
    }
    return collected;
}

static std::shared_ptr<const Obol::PartGeometry>
ged_obol_bounds_proxy_geometry(const point_t boundsMin, const point_t boundsMax,
    SbMatrix &geometryTransform, const point_t orientedBounds[8] = NULL)
{
    if (!boundsMin || !boundsMax)
	return std::shared_ptr<const Obol::PartGeometry>();
    const SbBox3f bounds(
	SbVec3f(static_cast<float>(boundsMin[X]),
	    static_cast<float>(boundsMin[Y]),
	    static_cast<float>(boundsMin[Z])),
	SbVec3f(static_cast<float>(boundsMax[X]),
	    static_cast<float>(boundsMax[Y]),
	    static_cast<float>(boundsMax[Z])));
    SbVec3f oriented[8];
    const SbVec3f *orientedPointer = NULL;
    if (orientedBounds) {
	for (size_t corner = 0; corner < 8; ++corner) {
	    oriented[corner].setValue(
		static_cast<float>(orientedBounds[corner][X]),
		static_cast<float>(orientedBounds[corner][Y]),
		static_cast<float>(orientedBounds[corner][Z]));
	}
	orientedPointer = oriented;
    }
    return bobol_cad_structural_bounds_geometry(
	bounds, geometryTransform, orientedPointer);
}

/* A bounded structural proxy may represent an assembly rather than a region.
 * In that case db_full_path_color quite correctly reports the assembly's own
 * (usually white) state, while the visible geometry below it is colored by a
 * region-id table.  Pick a representative descendant region so the temporary
 * proxy reflects the database appearance it stands in for. */
static int
ged_obol_structural_proxy_descendant_material_color(
    const ged_obol_structural_proxy_context &ctx,
    ged_db_index_id parentId,
    const std::string &parentPath,
    SbColor &color,
    size_t &visited)
{
    if (!ctx.gedp || !ctx.gedp->dbip || parentPath.empty() ||
	visited >= ged_obol_structural_proxy_max_nodes)
	return 0;

    const size_t childCount = ged_db_index_child_count(ctx.gedp, parentId);
    for (size_t row = 0; row < childCount; row++) {
	if (visited++ >= ged_obol_structural_proxy_max_nodes)
	    return 0;
	struct ged_db_index_child child;
	memset(&child, 0, sizeof(child));
	if (!ged_db_index_child_at(ctx.gedp, parentId, row, &child) ||
	    !child.record.valid)
	    continue;
	const char *childName = ged_obol_child_object_name(&child);
	if (!childName || !childName[0])
	    continue;

	std::string childPath(parentPath);
	childPath += "/";
	childPath += childName;
	if (child.record.dp &&
	    (child.record.dp->d_flags & RT_DIR_REGION) &&
	    bobol_database_source_path_material_color(ctx.gedp->dbip,
		childPath.c_str(), color))
	    return 1;

	if (child.record.is_comb) {
	    const ged_db_index_id childId = child.record.object_id ?
		child.record.object_id : child.record.id;
	    if (ged_obol_structural_proxy_descendant_material_color(ctx,
		    childId, childPath, color, visited))
		return 1;
	}
    }
    return 0;
}

static int
ged_obol_structural_proxy_material_color(
    const ged_obol_structural_proxy_context &ctx,
    const ged_obol_structural_proxy_node &node,
    SbColor &color)
{
    if (!ctx.gedp || !ctx.gedp->dbip || node.path.empty())
	return 0;

    const size_t pathLength = ged_db_index_path_resolve(ctx.gedp,
	node.path.c_str(), NULL, 0);
    if (pathLength) {
	std::vector<ged_db_index_id> ids(pathLength);
	if (ged_db_index_path_resolve(ctx.gedp, node.path.c_str(), ids.data(),
		ids.size()) == pathLength) {
	    size_t visited = 0;
	    if (ged_obol_structural_proxy_descendant_material_color(ctx,
		    ids.back(), node.path, color, visited))
		return 1;
	}
    }

    return bobol_database_source_path_material_color(ctx.gedp->dbip,
	node.path.c_str(), color) ? 1 : 0;
}

static BObolCompactOccurrence
ged_obol_structural_proxy_occurrence(
    const ged_obol_structural_proxy_context &ctx,
    const ged_obol_structural_proxy_node &node)
{
    BObolCompactOccurrence occurrence;
    occurrence.geometry = ged_obol_bounds_proxy_geometry(node.boundsMin,
	node.boundsMax, occurrence.geometryTransform,
	node.orientedBoundsValid ? node.orientedBounds : NULL);
    occurrence.localTransform = node.localMatrix;
    occurrence.lodBacked = TRUE;
    occurrence.occurrenceIndex = static_cast<uint32_t>(node.row);
    occurrence.booleanOperation = node.boolOp == DB_OP_SUBTRACT ?
	SoBRLDatabaseSource::BOOLEAN_SUBTRACT :
	(node.boolOp == DB_OP_INTERSECT ?
	 SoBRLDatabaseSource::BOOLEAN_INTERSECT :
	 SoBRLDatabaseSource::BOOLEAN_UNION);

    BObolRealizedShapeSummary &summary = occurrence.summary;
    summary.valid = occurrence.geometry ? TRUE : FALSE;
    summary.shapeKind = BObolRealizedShapeSummary::SHAPE_VLIST;
    summary.path = node.path.c_str();
    summary.sourceName = node.objectName.c_str();
    summary.sourceType = "proxy";
    summary.sourceId = ctx.sourceRevision;
    summary.sourceIdentity = node.instanceKey.c_str();
    summary.databaseIntent = TRUE;
    summary.localSource = TRUE;
    summary.drawMode = ged_obol_lod_draw_mode_from_ged(ctx.drawMode);
    summary.recordRole = "lod-aabb";
    summary.geometryKind = "aabb";
    summary.visible = TRUE;
    summary.selectable = TRUE;
    summary.lodAvailable = TRUE;
    summary.lodActiveCut = BOBOL_LOD_QUALITY_PROXY;
    summary.lodBoundsMin = SbVec3f(static_cast<float>(node.boundsMin[X]),
	static_cast<float>(node.boundsMin[Y]), static_cast<float>(node.boundsMin[Z]));
    summary.lodBoundsMax = SbVec3f(static_cast<float>(node.boundsMax[X]),
	static_cast<float>(node.boundsMax[Y]), static_cast<float>(node.boundsMax[Z]));
    summary.pointCount = 24;
    summary.segmentCount = 12;
    summary.commandCount = 24;
    summary.boundsValid = TRUE;
    summary.bounds = SbBox3f(summary.lodBoundsMin, summary.lodBoundsMax);
    if (node.metadataValid) {
	if (node.metadata.hasRegionId)
	    summary.regionId = node.metadata.regionId;
	if (node.metadata.hasAircode)
	    summary.airCode = node.metadata.aircode;
	if (node.metadata.hasMaterialId)
	    summary.materialId = node.metadata.materialId;
	if (node.metadata.hasLos)
	    summary.los = node.metadata.los;
	if (node.metadata.hasColor) {
	    summary.materialColorValid = TRUE;
	    summary.materialColor = ged_obol_color_from_rgb(node.metadata.color);
	}
	if (node.metadata.hasShader)
	    summary.materialShader = node.metadata.shader;
    }
    /* Cached path metadata describes authored object attributes, but it does
     * not by itself resolve an active region-id color table.  Structural
     * proxies are visible draw geometry and must use the same effective
     * full-path database color as their eventual detailed occurrences. */
    SbColor databaseColor;
    if (ged_obol_structural_proxy_material_color(ctx, node, databaseColor)) {
	summary.materialColorValid = TRUE;
	summary.materialColor = databaseColor;
    }
    return occurrence;
}

static BObolCompactOccurrence
ged_obol_structural_proxy_manifest_occurrence(
    const ged_obol_structural_proxy_context &ctx,
    const struct BObolDrawManifestOccurrence &cached)
{
    ged_obol_structural_proxy_node node;
    node.path = cached.path ? cached.path : "";
    node.objectName = cached.sourceName ? cached.sourceName : "";
    /* The compact index derives the stable occurrence key from the root
     * source, path, and registry order.  This path identity is retained for
     * diagnostics and future request construction. */
    node.instanceKey = node.path;
    node.boolOp = cached.booleanOperation;
    node.row = cached.occurrenceIndex;
    node.localMatrix = ged_obol_sbmatrix_from_mat(cached.localMatrix);
    VMOVE(node.boundsMin, cached.boundsMin);
    VMOVE(node.boundsMax, cached.boundsMax);
    node.orientedBoundsValid = cached.orientedBoundsValid;
    if (node.orientedBoundsValid) {
	for (size_t corner = 0; corner < 8; ++corner)
	    VMOVE(node.orientedBounds[corner], cached.orientedBounds[corner]);
    }
    node.publishBounds = 1;
    node.metadataValid = cached.metadataValid;
    if (node.metadataValid)
	node.metadata = cached.metadata;
    BObolCompactOccurrence occurrence =
	ged_obol_structural_proxy_occurrence(ctx, node);
    if (cached.sourceMeshRequestValid && cached.meshAssetPath &&
	cached.meshAssetPath[0] && cached.meshAssetName &&
	cached.meshAssetName[0]) {
	occurrence.sourceMeshRequestValid = TRUE;
	BObolSourceMeshRequest &request = occurrence.sourceMeshRequest;
	request.path = node.path.c_str();
	request.sourceName = node.objectName.c_str();
	request.sourceType = cached.meshAssetKind ==
	    BOBOL_DRAW_CACHE_MESH_ASSET_BREP ? "brep" : "bot";
	request.meshAssetPath = cached.meshAssetPath;
	request.meshAssetName = cached.meshAssetName;
	request.meshAssetContentHash = cached.meshAssetContentHash;
	request.meshAssetTessellationAbsTol =
	    cached.meshAssetTessellationAbsTol;
	request.meshAssetTessellationRelTol =
	    cached.meshAssetTessellationRelTol;
	request.meshAssetTessellationNormTol =
	    cached.meshAssetTessellationNormTol;
	request.meshAssetBounds = SbBox3f(
	    SbVec3f(static_cast<float>(cached.meshAssetBoundsMin[X]),
		static_cast<float>(cached.meshAssetBoundsMin[Y]),
		static_cast<float>(cached.meshAssetBoundsMin[Z])),
	    SbVec3f(static_cast<float>(cached.meshAssetBoundsMax[X]),
		static_cast<float>(cached.meshAssetBoundsMax[Y]),
		static_cast<float>(cached.meshAssetBoundsMax[Z])));
	request.meshAssetTransform =
	    ged_obol_sbmatrix_from_mat(cached.meshAssetMatrix);
	request.faceCount = cached.sourceFaceCount;
	request.pointCount = cached.sourcePointCount;
	request.bounds = occurrence.summary.bounds;
	request.databaseIntent = 1;
	request.localSource = 1;
	request.drawMode = occurrence.summary.drawMode;
	request.recordRole = "lod-source";
	request.geometryKind = "surface";
	/* The manifest summary contains the authoritative effective material and
	 * region state for this occurrence.  Keep the source-backed refinement
	 * request semantically identical to its standing proxy: otherwise the
	 * first PoP/BREP replacement loses full-path color inheritance and falls
	 * back to the aggregate source material. */
	request.sourceId = occurrence.summary.sourceId;
	request.sourceIdentity = occurrence.summary.sourceIdentity;
	request.regionId = occurrence.summary.regionId;
	request.airCode = occurrence.summary.airCode;
	request.materialId = occurrence.summary.materialId;
	request.los = occurrence.summary.los;
	request.materialColorValid =
	    occurrence.summary.materialColorValid ? 1 : 0;
	request.materialColor = occurrence.summary.materialColor;
	request.materialShader = occurrence.summary.materialShader;
	request.colorOverride = occurrence.summary.colorOverride ? 1 : 0;
	request.color = occurrence.summary.color;
	request.transparency = occurrence.summary.transparency;
	request.lodAvailable = 1;
	const SbVec3f bmin = request.bounds.getMin();
	const SbVec3f bmax = request.bounds.getMax();
	request.lodBoundsMin = bmin;
	request.lodBoundsMax = bmax;
    }
    return occurrence;
}

/* A final leaf registry is representation data, not merely hierarchy data.
 * Keep it out of the structural-manifest namespace and distinguish every
 * source policy which can change the immutable wire/shaded asset contract.
 * The draw-cache payload still carries and validates this complete identity,
 * so a hash collision remains a cache miss rather than a correctness risk. */
static std::string
ged_obol_leaf_manifest_cache_identity(const SoBRLDatabaseSource *source,
    const std::string &rootPath)
{
    if (!source || rootPath.empty())
	return std::string();
    int cacheDrawMode = source->drawMode.getValue();
    int cacheRepresentationMode = source->representationMode.getValue();
    /* Hidden-line mode shares the exact same mesh realization, bounds, and PoP
     * asset contracts as shaded mode; only the GPU draw pass differs. */
    if (cacheRepresentationMode == SoBRLDatabaseSource::REPRESENTATION_HIDDEN_LINE) {
	cacheDrawMode = SoBRLDatabaseSource::SHADED;
	cacheRepresentationMode = SoBRLDatabaseSource::REPRESENTATION_SHADED;
    }
    char variant[320] = {0};
    snprintf(variant, sizeof(variant),
	"|leaf-v5|draw=%d|representation=%d|bot=%u|tess=%.17g,%.17g,%.17g",
	cacheDrawMode, cacheRepresentationMode,
	source->lodBotThreshold.getValue(),
	static_cast<double>(source->tessellationAbsTol.getValue()),
	static_cast<double>(source->tessellationRelTol.getValue()),
	static_cast<double>(source->tessellationNormTol.getValue()));
    return rootPath + variant;
}

struct ged_obol_warm_manifest_stream_context {
    ged_obol_structural_proxy_context *proxyContext = NULL;
    BObolCompactOccurrenceStream *stream = NULL;
    std::string rootPath;
    std::string cacheName;
    std::vector<BObolCompactOccurrence> batch;
    bool exactOverviewQueued = false;
    bool censusComplete = false;
    size_t pushed = 0;
    size_t terminalPending = 0;
};

static bool
ged_obol_source_profile_from_manifest(BObolCompactSourceProfile &profile,
	const BObolDrawManifest *manifest)
{
    profile = BObolCompactSourceProfile();
    if (!manifest)
	return false;

    profile.valid = TRUE;
    profile.occurrenceCount = manifest->occurrenceCount;
    profile.uniqueAssetCount = manifest->uniqueAssetCount;
    profile.encodedSourceBytes = manifest->encodedSourceBytes;
    profile.largestAssetBytes = manifest->largestAssetBytes;
    profile.reusedOccurrenceCount = profile.occurrenceCount -
	profile.uniqueAssetCount;
    return profile.isValid() != FALSE;
}

static int
ged_obol_warm_manifest_begin(const BObolDrawManifest *manifest,
	void *userData)
{
    ged_obol_warm_manifest_stream_context *context =
	static_cast<ged_obol_warm_manifest_stream_context *>(userData);
    if (!context || !context->proxyContext || !context->stream ||
	!manifest || context->stream->isCancelled())
	return 0;
    context->stream->setExpectedCount(manifest->occurrenceCount);
    BObolCompactSourceProfile profile;
    if (ged_obol_source_profile_from_manifest(profile, manifest))
	context->stream->setSourceProfile(profile);
    if (!manifest->coverageBoundsValid)
	return 1;

    const SbBox3f exactBounds(
	SbVec3f(static_cast<float>(manifest->coverageBoundsMin[X]),
	    static_cast<float>(manifest->coverageBoundsMin[Y]),
	    static_cast<float>(manifest->coverageBoundsMin[Z])),
	SbVec3f(static_cast<float>(manifest->coverageBoundsMax[X]),
	    static_cast<float>(manifest->coverageBoundsMax[Y]),
	    static_cast<float>(manifest->coverageBoundsMax[Z])));
    if (exactBounds.isEmpty())
	return 1;

    context->stream->setCoverageBounds(exactBounds);
    ged_obol_structural_proxy_node node;
    /* The overview is presentation data for the real draw root, not a
     * synthetic database descendant.  Keep recordRole/geometryKind as its
     * internal discriminator; a fake path is rejected by path visibility and
     * material resolution in some frames. */
    node.path = context->rootPath;
    node.objectName = context->cacheName;
    node.instanceKey = node.path;
    node.boolOp = DB_OP_UNION;
    node.row = 0;
    node.localMatrix = SbMatrix::identity();
    VMOVE(node.boundsMin, manifest->coverageBoundsMin);
    VMOVE(node.boundsMax, manifest->coverageBoundsMax);
    node.publishBounds = 1;
    node.metadataValid = 0;
    BObolCompactOccurrence overview =
	ged_obol_structural_proxy_occurrence(*context->proxyContext, node);
    overview.summary.recordRole = "lod-overview";
    overview.summary.geometryKind = "overview-aabb";
    overview.summary.visible = TRUE;
    overview.summary.selectable = FALSE;
    /* A root overview is presentation-only coverage.  It is not a leaf
     * fallback and must never enter the leaf LoD replacement policy; doing so
     * can withdraw the only visible cold-start cue before discovery publishes
     * an authoritative occurrence. */
    overview.lodBacked = FALSE;
    overview.sourceMeshRequestValid = FALSE;
    if (!overview.geometry)
	return 1;
    context->stream->pushPriority(overview);
    /* The persisted extent is exact and the priority lane is drained before
     * ordinary leaves.  This establishes correct autoview and screen-space
     * demand while the cache mapping is still streaming its first leaves. */
    context->stream->setCoverageBoundsComplete(true);
    context->exactOverviewQueued = true;
    context->censusComplete = manifest->occurrenceCount > 0;
    return 1;
}

static int
ged_obol_warm_manifest_occurrence(
	const BObolDrawManifestOccurrence *cached, size_t occurrenceIndex,
	void *userData)
{
    (void)occurrenceIndex;
    ged_obol_warm_manifest_stream_context *context =
	static_cast<ged_obol_warm_manifest_stream_context *>(userData);
    if (!context || !context->proxyContext || !context->stream || !cached ||
	context->stream->isCancelled())
	return 0;
    BObolCompactOccurrence occurrence =
	ged_obol_structural_proxy_manifest_occurrence(
	    *context->proxyContext, *cached);
    if (!occurrence.geometry) {
	context->censusComplete = false;
	return 1;
    }
    if (!occurrence.sourceMeshRequestValid) {
	BObolCompactManifestOccurrence terminal;
	if (!ged_obol_leaf_manifest_record_from_occurrence(terminal,
		occurrence)) {
	    context->censusComplete = false;
	    return 1;
	}
	context->stream->recordWarmTerminalOccurrence(terminal);
	context->terminalPending++;
    }
    static constexpr size_t warmManifestBatchSize = 256;
    if (context->batch.capacity() < warmManifestBatchSize)
	context->batch.reserve(warmManifestBatchSize);
    context->batch.push_back(std::move(occurrence));
    if (context->batch.size() >= warmManifestBatchSize) {
	context->stream->pushBatch(std::move(context->batch));
	context->batch.clear();
    }
    context->pushed++;
    return 1;
}

/*
 * Warm leaf coverage is a producer-side concern.  Deserialize and enqueue it
 * on the detached worker rather than constructing tens of thousands of CAD
 * records in the command callback.  The live pump retains its bounded merge
 * deadline, so a ready 50k manifest cannot monopolize input handling.
 *
 * This is a presentation seed.  The following database walk still produces
 * authoritative material and hierarchy semantics, but it can skip the
 * redundant full-BoT coverage import when every manifest occurrence carries a
 * source-mesh request.  A complete mixed census instead regenerates only its
 * terminal non-mesh subset on the detached database handle.
 */
int
ged_obol_stream_cached_leaf_manifest(
    SoBRLDatabaseSource *source,
    struct db_i *database,
    int draw_mode,
    uint32_t source_revision,
    BObolCompactOccurrenceStream *stream,
    void *user_data)
{
    (void)user_data;
    if (!source || !database || !stream || stream->isCancelled())
	return 0;
    const std::string rootPath = ged_obol_skip_leading_slash(
	source->path.getValue().getString());
    if (rootPath.empty())
	return 0;

    const int64_t started = bu_gettime();
    ged_obol_structural_proxy_context ctx{};
    ctx.gedp = NULL;
    ctx.viewCtx = NULL;
    ctx.drawMode = draw_mode;
    ctx.sourceRevision = source_revision;

    const std::string manifestIdentity =
	ged_obol_leaf_manifest_cache_identity(source, rootPath);
    if (manifestIdentity.empty())
	return 0;
    const char *cacheName = strrchr(rootPath.c_str(), '/');
    cacheName = cacheName ? cacheName + 1 : rootPath.c_str();
    ged_obol_warm_manifest_stream_context streamContext;
    streamContext.proxyContext = &ctx;
    streamContext.stream = stream;
    streamContext.rootPath = rootPath;
    streamContext.cacheName = cacheName;
    const int streamStatus = bobol_draw_manifest_cache_stream(database,
	manifestIdentity.c_str(), ged_obol_warm_manifest_begin,
	ged_obol_warm_manifest_occurrence, &streamContext);
    if (!streamContext.batch.empty()) {
	streamContext.stream->pushBatch(std::move(streamContext.batch));
	streamContext.batch.clear();
    }
    const bool completeCensus = streamStatus == BRLCAD_OK &&
	streamContext.censusComplete && streamContext.exactOverviewQueued &&
	streamContext.pushed;
    if (completeCensus)
	stream->setWarmCensusComplete(true);
    const bool completeRepresentation = completeCensus &&
	streamContext.terminalPending == 0;
    if (completeRepresentation)
	stream->setWarmCoverageComplete(true);
    ged_obol_timing_log(completeCensus ?
	(streamContext.terminalPending ?
	 "job: stream warm mixed manifest" :
	 "job: stream warm leaf manifest") :
	"job: stream partial leaf manifest",
	started, static_cast<long>(streamContext.pushed));
    return completeRepresentation ? 2 :
	(completeCensus || streamContext.pushed ? 1 : 0);
}

static int
ged_obol_store_structural_proxy_manifest(
    struct ged *gedp,
    const std::string &rootPath,
    const ged_obol_structural_proxy_context &ctx)
{
    if (!gedp || !gedp->dbip || rootPath.empty())
	return 0;

    size_t count = 0;
    for (const ged_obol_structural_proxy_node &node : ctx.nodes) {
	if (node.publishBounds)
	    count++;
    }
    if (!count)
	return 0;

    struct BObolDrawManifest manifest;
    bobol_draw_manifest_init(&manifest);
    manifest.occurrenceCount = count;
    manifest.occurrences = static_cast<BObolDrawManifestOccurrence *>(
	bu_calloc(count, sizeof(*manifest.occurrences),
	    "Obol structural proxy manifest"));
    if (!manifest.occurrences)
	return 0;

    size_t index = 0;
    int valid = 1;
    for (const ged_obol_structural_proxy_node &node : ctx.nodes) {
	if (!node.publishBounds)
	    continue;
	struct BObolDrawManifestOccurrence &cached =
	    manifest.occurrences[index++];
	cached.path = bu_strdup(node.path.c_str());
	cached.sourceName = bu_strdup(node.objectName.c_str());
	if (!cached.path || !cached.sourceName) {
	    valid = 0;
	    break;
	}
	ged_obol_mat_from_sbmatrix(node.localMatrix, cached.localMatrix);
	VMOVE(cached.boundsMin, node.boundsMin);
	VMOVE(cached.boundsMax, node.boundsMax);
	cached.booleanOperation = node.boolOp;
	cached.occurrenceIndex = static_cast<uint32_t>(node.row);
	cached.metadataValid = node.metadataValid;
	if (cached.metadataValid)
	    cached.metadata = node.metadata;
    }

    const int stored = valid && index == count &&
	bobol_draw_manifest_cache_store(gedp->dbip, rootPath.c_str(),
	    &manifest) == BRLCAD_OK;
    bobol_draw_manifest_free(&manifest);
    return stored ? 1 : 0;
}

static int
ged_obol_leaf_manifest_record_from_occurrence(
    BObolCompactManifestOccurrence &record,
    const BObolCompactOccurrence &occurrence)
{
    if (!occurrence.summary.valid || !occurrence.summary.boundsValid ||
	occurrence.summary.bounds.isEmpty() ||
	occurrence.summary.path.getLength() == 0 ||
	BU_STR_EQUAL(occurrence.summary.recordRole.getString(), "lod-overview"))
	return 0;

    record = BObolCompactManifestOccurrence();
    record.path = occurrence.summary.path;
    record.sourceName = occurrence.summary.sourceName;
    record.localTransform = occurrence.localTransform;
    record.bounds = occurrence.summary.bounds;
    if (occurrence.geometry && occurrence.geometry->aggregateProxyCorners) {
	record.orientedBoundsValid = TRUE;
	record.orientedBounds = *occurrence.geometry->aggregateProxyCorners;
    }
    record.booleanOperation = occurrence.booleanOperation;
    record.occurrenceIndex = occurrence.occurrenceIndex;
    record.regionId = occurrence.summary.regionId;
    record.airCode = occurrence.summary.airCode;
    record.materialId = occurrence.summary.materialId;
    record.los = occurrence.summary.los;
    record.materialColorValid = occurrence.summary.materialColorValid;
    record.materialColor = occurrence.summary.materialColor;
    record.materialShader = occurrence.summary.materialShader;
    record.sourceMeshRequestValid = occurrence.sourceMeshRequestValid;
    if (!record.sourceMeshRequestValid)
	return 1;

    const BObolSourceMeshRequest &request = occurrence.sourceMeshRequest;
    record.sourceType = request.sourceType;
    record.meshAssetPath = request.meshAssetPath.getLength() > 0 ?
	request.meshAssetPath : occurrence.summary.path;
    record.meshAssetName = request.meshAssetName.getLength() > 0 ?
	request.meshAssetName : occurrence.summary.sourceName;
    record.meshAssetContentHash = request.meshAssetContentHash;
    record.meshAssetTessellationAbsTol = request.meshAssetTessellationAbsTol;
    record.meshAssetTessellationRelTol = request.meshAssetTessellationRelTol;
    record.meshAssetTessellationNormTol = request.meshAssetTessellationNormTol;
    record.meshAssetBounds = !request.meshAssetBounds.isEmpty() ?
	request.meshAssetBounds :
	(!request.bounds.isEmpty() ? request.bounds : record.bounds);
    record.meshAssetTransform = request.meshAssetTransform;
    record.sourceFaceCount = request.faceCount;
    record.sourcePointCount = request.pointCount;
    return 1;
}

static int
ged_obol_leaf_manifest_occurrence(
    const BObolCompactManifestOccurrence &record,
    BObolDrawManifestOccurrence *cached)
{
    if (!cached)
	return 0;
    memset(cached, 0, sizeof(*cached));
    cached->path = const_cast<char *>(record.path.getString());
    cached->sourceName = const_cast<char *>(record.sourceName.getString());
    if (!cached->path[0] || !cached->sourceName[0])
	return 0;
    ged_obol_mat_from_sbmatrix(record.localTransform, cached->localMatrix);
    const SbVec3f bmin = record.bounds.getMin();
    const SbVec3f bmax = record.bounds.getMax();
    VSET(cached->boundsMin, bmin[0], bmin[1], bmin[2]);
    VSET(cached->boundsMax, bmax[0], bmax[1], bmax[2]);
    cached->orientedBoundsValid = record.orientedBoundsValid ? 1 : 0;
    if (cached->orientedBoundsValid) {
	for (size_t corner = 0; corner < 8; ++corner) {
	    const SbVec3f &point = record.orientedBounds[corner];
	    VSET(cached->orientedBounds[corner],
		point[0], point[1], point[2]);
	}
    }
    cached->booleanOperation = record.booleanOperation ==
	SoBRLDatabaseSource::BOOLEAN_SUBTRACT ? DB_OP_SUBTRACT :
	(record.booleanOperation == SoBRLDatabaseSource::BOOLEAN_INTERSECT ?
	 DB_OP_INTERSECT : DB_OP_UNION);
    cached->occurrenceIndex = record.occurrenceIndex;
    if (record.sourceMeshRequestValid) {
	const char *assetPath = record.meshAssetPath.getString();
	const char *assetName = record.meshAssetName.getString();
	const SbBox3f assetBounds = record.meshAssetBounds;
	if (!assetPath || !assetPath[0] || !assetName || !assetName[0] ||
	    assetBounds.isEmpty())
	    return 0;
	cached->sourceMeshRequestValid = 1;
	cached->meshAssetKind = BU_STR_EQUAL(record.sourceType.getString(),
	    "brep") ? BOBOL_DRAW_CACHE_MESH_ASSET_BREP :
	    BOBOL_DRAW_CACHE_MESH_ASSET_BOT;
	cached->meshAssetContentHash = record.meshAssetContentHash;
	cached->meshAssetTessellationAbsTol =
	    record.meshAssetTessellationAbsTol;
	cached->meshAssetTessellationRelTol =
	    record.meshAssetTessellationRelTol;
	cached->meshAssetTessellationNormTol =
	    record.meshAssetTessellationNormTol;
	cached->meshAssetPath = const_cast<char *>(assetPath);
	cached->meshAssetName = const_cast<char *>(assetName);
	const SbVec3f assetMin = assetBounds.getMin();
	const SbVec3f assetMax = assetBounds.getMax();
	VSET(cached->meshAssetBoundsMin, assetMin[0], assetMin[1], assetMin[2]);
	VSET(cached->meshAssetBoundsMax, assetMax[0], assetMax[1], assetMax[2]);
	cached->sourceFaceCount = record.sourceFaceCount;
	cached->sourcePointCount = record.sourcePointCount;
	ged_obol_mat_from_sbmatrix(record.meshAssetTransform,
	    cached->meshAssetMatrix);
    }
    bobol_draw_metadata_record_init(&cached->metadata);
    cached->metadataValid = 1;
    cached->metadata.hasRegionId = 1;
    cached->metadata.regionId = record.regionId;
    cached->metadata.hasAircode = 1;
    cached->metadata.aircode = record.airCode;
    cached->metadata.hasLos = 1;
    cached->metadata.los = record.los;
    cached->metadata.hasMaterialId = 1;
    cached->metadata.materialId = record.materialId;
    if (record.materialColorValid) {
	const SbColor color = record.materialColor;
	cached->metadata.hasColor = 1;
	for (size_t channel = 0; channel < 3; channel++) {
	    const float component = std::max(0.0f,
		std::min(1.0f, color[static_cast<int>(channel)]));
	    cached->metadata.color[channel] =
		static_cast<unsigned char>(component * 255.0f + 0.5f);
	}
    }
    const char *shader = record.materialShader.getString();
    if (shader && shader[0]) {
	cached->metadata.hasShader = 1;
	bu_strlcpy(cached->metadata.shader, shader,
	    sizeof(cached->metadata.shader));
    }
    return 1;
}

struct ged_obol_leaf_manifest_provider {
    const std::vector<BObolCompactManifestOccurrence> *records = NULL;
};

static int
ged_obol_leaf_manifest_provider_get(size_t occurrenceIndex,
    BObolDrawManifestOccurrence *occurrence, void *userData)
{
    const ged_obol_leaf_manifest_provider *provider =
	static_cast<const ged_obol_leaf_manifest_provider *>(userData);
    if (!provider || !provider->records ||
	occurrenceIndex >= provider->records->size())
	return 0;
    return ged_obol_leaf_manifest_occurrence(
	(*provider->records)[occurrenceIndex], occurrence);
}

/* Persist the authoritative per-leaf occurrence bounds as one batched warm
 * start record.  Region/root boxes are derivable unions; leaf-local bounds and
 * occurrence transforms are the reusable facts needed by progressive drawing.
 * Keeping this as one manifest write avoids the thousands of tiny cache
 * transactions that motivated the old region-only shortcut. */
int
ged_obol_store_leaf_proxy_manifest(
    struct db_i *database,
    const SoBRLDatabaseSource *source,
    BObolCompactOccurrenceStream *stream,
    void *user_data)
{
    (void)user_data;

    if (!database || !source) {
	if (getenv("BOBOL_DRAW_TIMING"))
	    bu_log("[obol-timing] leaf manifest store skipped: "
		   "database=%d source=%d\n", database ? 1 : 0,
		   source ? 1 : 0);
	return 0;
    }
    const char *sourcePath = source->path.getValue().getString();
    const std::string rootPath = ged_obol_skip_leading_slash(sourcePath);
    if (rootPath.empty()) {
	if (getenv("BOBOL_DRAW_TIMING"))
	    bu_log("[obol-timing] leaf manifest store skipped: empty root\n");
	return 0;
    }

    std::vector<BObolCompactManifestOccurrence> records;
    /* The scene owner normally drains the producer before detached
     * realization completes, and the detached source deliberately retains no
     * duplicate 50k/150k registry.  Persist its mesh-buffer-free journal; keep
     * the source-index fallback for synchronous callers. */
    if (stream)
	(void)stream->takeManifest(records);
    if (records.empty()) {
	const int occurrenceCount = source->getCompactInstanceCount();
	records.reserve(occurrenceCount > 0 ?
	    static_cast<size_t>(occurrenceCount) : 0);
	for (int i = 0; i < occurrenceCount; i++) {
	    BObolCompactOccurrence occurrence;
	    BObolCompactManifestOccurrence record;
	    if (!source->getCompactOccurrence(i, occurrence) ||
		!ged_obol_leaf_manifest_record_from_occurrence(
		    record, occurrence))
		continue;
	    records.push_back(std::move(record));
	}
    }
    if (records.empty()) {
	if (getenv("BOBOL_DRAW_TIMING"))
	    bu_log("[obol-timing] leaf manifest store skipped: no complete "
		   "occurrence journal\n");
	return 0;
    }

    struct BObolDrawManifest manifest;
    bobol_draw_manifest_init(&manifest);
    manifest.occurrenceCount = records.size();

    BObolCompactSourceProfile profile;
    const bool haveProfile = stream ? stream->getSourceProfile(profile) :
	source->getCompactSourceProfile(profile) != FALSE;
    if (haveProfile && profile.valid &&
	profile.occurrenceCount == manifest.occurrenceCount) {
	manifest.uniqueAssetCount = profile.uniqueAssetCount;
	manifest.encodedSourceBytes = profile.encodedSourceBytes;
	manifest.largestAssetBytes = profile.largestAssetBytes;
    }

    SbBox3f exactCoverageBounds;
    if (stream && stream->getCoverageBounds(exactCoverageBounds)) {
	manifest.coverageBoundsValid = 1;
	const SbVec3f exactMin = exactCoverageBounds.getMin();
	const SbVec3f exactMax = exactCoverageBounds.getMax();
	VSET(manifest.coverageBoundsMin, exactMin[0], exactMin[1],
	    exactMin[2]);
	VSET(manifest.coverageBoundsMax, exactMax[0], exactMax[1],
	    exactMax[2]);
    }

    const std::string manifestIdentity =
	ged_obol_leaf_manifest_cache_identity(source, rootPath);
    ged_obol_leaf_manifest_provider provider;
    provider.records = &records;
    const int storeStatus = manifestIdentity.empty() ? BRLCAD_ERROR :
	bobol_draw_manifest_cache_store_visit(database,
	    manifestIdentity.c_str(), &manifest,
	    ged_obol_leaf_manifest_provider_get, &provider);
    if (getenv("BOBOL_DRAW_TIMING"))
	bu_log("[obol-timing] leaf manifest store: status=%d "
	       "occurrences=%zu unique_assets=%llu encoded_bytes=%llu "
	       "largest_asset=%llu\n", storeStatus, records.size(),
	       static_cast<unsigned long long>(manifest.uniqueAssetCount),
	       static_cast<unsigned long long>(manifest.encodedSourceBytes),
	       static_cast<unsigned long long>(manifest.largestAssetBytes));
    const int stored = storeStatus == BRLCAD_OK;
    return stored ? 1 : 0;
}

static int
ged_obol_publish_compact_snapshot(
    BObolSceneController *scene,
    const char *sourceInstanceKey,
    const std::vector<BObolCompactOccurrence> &occurrences,
    const SbBox3f *certifiedBounds = nullptr,
    const BObolCompactSourceProfile *profile = nullptr)
{
    if (!scene || !sourceInstanceKey || !sourceInstanceKey[0] ||
	occurrences.empty())
	return 0;
    SoBRLDatabaseSource *source = scene->findDatabaseSourceInstance(
	sourceInstanceKey);
    if (!source)
	return 0;
    const BObolSourceRealizationStamp stamp =
	source->captureRealizationStamp();
    SbBool publicationCommitted = FALSE;
    try {
	return scene->publishDatabaseSourceInstanceCompactSnapshot(
	    sourceInstanceKey, stamp, occurrences, certifiedBounds, profile,
	    &publicationCommitted);
    } catch (const std::bad_alloc &) {
	if (!publicationCommitted)
	    throw;
	bu_log("Obol compact snapshot observer allocation failed after a "
	       "complete publication for %s\n", sourceInstanceKey);
	return 1;
    }
}

static int
ged_obol_publish_deferred_structural_proxy_snapshot(
	struct ged *gedp,
	struct ged_view_context *view_ctx,
	const char *path,
	const char *root_instance_key,
	int draw_mode,
	size_t capProxies = 0,
	size_t capDepth = 0,
	size_t capNodes = 0,
	int cachedManifestOnly = 0)
{
    if (!gedp || !gedp->dbip || !path || !path[0] ||
	!root_instance_key || !root_instance_key[0])
	return 0;

    BObolSceneController *scene = ged_draw_obol_scene_controller(gedp);
    if (!scene)
	return 0;

    ged_obol_structural_proxy_context ctx;
    ctx.gedp = gedp;
    ctx.viewCtx = view_ctx;
    ctx.drawMode = draw_mode;
    ctx.sourceRevision = ged_obol_fold_revision(ged_draw_scene_revision(gedp));
    const struct bg_tess_tol defaultTtol = BG_TESS_TOL_INIT_TOL;
    ctx.boundsContext.gedp = gedp;
    ctx.boundsContext.ttol = defaultTtol;
    BN_TOL_INIT(&ctx.boundsContext.tol);
    ctx.boundsContext.cacheOnly = 1;
    ctx.proxyCount = 0;
    ctx.metadataCount = 0;
    /* Default to the bounded synchronous caps; the progressive provider passes
     * larger caps to deepen the flat region-level coarse outline over frames.
     * All occurrences live on the one root compact node, so raising these grows
     * the outline without adding scene-graph nodes. */
    ged_obol_structural_proxy_context_init_caps(ctx);
    if (capProxies)
	ctx.maxProxies = capProxies;
    if (capDepth)
	ctx.maxDepth = capDepth;
    if (capNodes)
	ctx.maxNodes = capNodes;
    else if (capProxies && capNodes == 0)
	ctx.maxNodes = capProxies > ctx.maxNodes ? capProxies * 4 : ctx.maxNodes;
    if (capProxies && ctx.maxMetadata < capProxies)
	ctx.maxMetadata = capProxies;

    const std::string rootPath = ged_obol_skip_leading_slash(path);
    SoBRLDatabaseSource *root = scene->findDatabaseSourceInstance(
	root_instance_key);
    if (!root)
	return 0;

    /* A warm draw reads only the fixed-size manifest description here.  Its
     * exact coverage extent is enough to publish an immediate whole-target
     * overview; the detached worker retains ownership of occurrence decoding
     * and streams the leaf records through the bounded provider. */
    if (cachedManifestOnly) {
	if (root->getCompactInstanceCount() > 0)
	    return 0;
	const std::string manifestIdentity =
	    ged_obol_leaf_manifest_cache_identity(root, rootPath);
	struct BObolDrawManifest description;
	bobol_draw_manifest_init(&description);
	if (manifestIdentity.empty() ||
	    bobol_draw_manifest_cache_describe(gedp->dbip,
		manifestIdentity.c_str(), &description) != BRLCAD_OK ||
	    !description.coverageBoundsValid ||
	    !description.occurrenceCount)
	    return 0;

	const char *cacheName = strrchr(rootPath.c_str(), '/');
	cacheName = cacheName ? cacheName + 1 : rootPath.c_str();
	ged_obol_structural_proxy_node node;
	node.path = rootPath;
	node.objectName = cacheName;
	node.instanceKey = node.path;
	node.boolOp = DB_OP_UNION;
	node.row = 0;
	node.localMatrix = SbMatrix::identity();
	VMOVE(node.boundsMin, description.coverageBoundsMin);
	VMOVE(node.boundsMax, description.coverageBoundsMax);
	node.publishBounds = 1;
	node.metadataValid = 0;
	BObolCompactOccurrence overview =
	    ged_obol_structural_proxy_occurrence(ctx, node);
	overview.summary.recordRole = "lod-overview";
	overview.summary.geometryKind = "overview-aabb";
	overview.summary.visible = TRUE;
	overview.summary.selectable = FALSE;
	overview.lodBacked = FALSE;
	overview.sourceMeshRequestValid = FALSE;
	if (!overview.geometry)
	    return 0;

	std::vector<BObolCompactOccurrence> occurrences;
	occurrences.push_back(std::move(overview));
	const SbBox3f certifiedBounds(
	    SbVec3f(static_cast<float>(description.coverageBoundsMin[X]),
		static_cast<float>(description.coverageBoundsMin[Y]),
		static_cast<float>(description.coverageBoundsMin[Z])),
	    SbVec3f(static_cast<float>(description.coverageBoundsMax[X]),
		static_cast<float>(description.coverageBoundsMax[Y]),
		static_cast<float>(description.coverageBoundsMax[Z])));
	BObolCompactSourceProfile profile;
	const BObolCompactSourceProfile *publishedProfile =
	    ged_obol_source_profile_from_manifest(profile, &description) ?
	    &profile : nullptr;
	return ged_obol_publish_compact_snapshot(scene, root_instance_key,
	    occurrences, &certifiedBounds, publishedProfile) > 0 ? 1 : 0;
    }

    struct BObolDrawManifest manifest;
    bobol_draw_manifest_init(&manifest);
    const int64_t manifest_load_start = bu_gettime();
    const int manifest_status = bobol_draw_manifest_cache_get(gedp->dbip,
	rootPath.c_str(), &manifest);
    ged_obol_timing_log(manifest_status == BRLCAD_OK ?
	"structural: leaf manifest hit" : "structural: leaf manifest miss",
	manifest_load_start,
	manifest_status == BRLCAD_OK ?
	    static_cast<long>(manifest.occurrenceCount) : 0);
    if (manifest_status == BRLCAD_OK) {
	const int64_t manifest_publish_start = bu_gettime();
	std::vector<BObolCompactOccurrence> occurrences;
	occurrences.reserve(manifest.occurrenceCount);
	bool allOccurrencesMeshBacked = manifest.occurrenceCount > 0;
	for (size_t i = 0; i < manifest.occurrenceCount; i++) {
	    BObolCompactOccurrence occurrence =
		ged_obol_structural_proxy_manifest_occurrence(ctx,
		    manifest.occurrences[i]);
	    if (!occurrence.geometry) {
		occurrences.clear();
		break;
	    }
	    if (!occurrence.sourceMeshRequestValid)
		allOccurrencesMeshBacked = false;
	    occurrences.push_back(std::move(occurrence));
	}
	bobol_draw_manifest_free(&manifest);
	if (!occurrences.empty()) {
	    if (ged_obol_publish_compact_snapshot(scene, root_instance_key,
		    occurrences) > 0) {
		ged_obol_timing_log("structural: publish leaf manifest",
		    manifest_publish_start,
		    static_cast<long>(occurrences.size()));
		/*
		 * A complete leaf-bound manifest is only terminal for this
		 * realization stage when every occurrence carries an independent
		 * mesh-source request.  Otherwise its non-mesh AABBs still need
		 * the detached native-geometry pass.  Treating structural
		 * completeness as drawing-data completeness made mixed models
		 * (notably Generic_Twin) work cold but remain boxes forever warm.
		 */
		return allOccurrencesMeshBacked ? 2 : 1;
	    }
	}
	ged_obol_timing_log("structural: reject leaf manifest",
	    manifest_publish_start, static_cast<long>(occurrences.size()));
    }

    if (!ged_db_index_available(gedp))
	return 0;
    const size_t pathLength = ged_db_index_path_resolve(gedp, path, NULL, 0);
    if (!pathLength)
	return 0;
    std::vector<ged_db_index_id> ids(pathLength);
    if (ged_db_index_path_resolve(gedp, path, ids.data(), ids.size()) !=
	pathLength)
	return 0;

    const int64_t collect_start = bu_gettime();
    const int collected_ok = ged_obol_collect_structural_proxy_children(ctx,
	ids.back(), rootPath, root_instance_key, SbMatrix::identity(), 1);
    ged_obol_timing_log("structural collect+bounds (cap)",
	collect_start, (long)ctx.proxyCount);
    /* Cache-only collection above skipped regions whose AABB was not cached;
     * compute those on the LoD worker pool.  A later provider pump re-runs this
     * snapshot and publishes them as the cache warms -- keeping rt_bound_instance
     * off the UI thread on a cold first draw. */
    const size_t scheduled_bounds = ged_obol_submit_region_bounds_async(
	gedp, view_ctx, ctx.boundsContext.missingNames, draw_mode);
    ged_obol_timing_log("structural: async bounds scheduled",
	collect_start, (long)ctx.boundsContext.missingNames.size());
    if (!collected_ok || !ctx.proxyCount) {
	/* Nothing publishable yet, but async work may now be in flight; tell the
	 * caller so it does not fall back to a synchronous whole-model bounds. */
	return scheduled_bounds > 0 ? -1 : 0;
    }

    std::vector<BObolCompactOccurrence> occurrences;
    occurrences.reserve(ctx.proxyCount);
    for (const ged_obol_structural_proxy_node &node : ctx.nodes) {
	if (!node.publishBounds)
	    continue;
	BObolCompactOccurrence occurrence =
	    ged_obol_structural_proxy_occurrence(ctx, node);
	if (occurrence.geometry)
	    occurrences.push_back(std::move(occurrence));
    }

    if (occurrences.empty())
	return scheduled_bounds > 0 ? -1 : 0;
    /* Persist the manifest for instant warm-start only when the walk captured
     * the whole region set.  A truncated (capped) pass -- e.g. the small
     * synchronous first snapshot before the provider deepens it -- or a pass
     * with region bounds still being computed asynchronously must not freeze a
     * partial outline into the cache. */
    const int truncated =
	(ctx.proxyCount >= ctx.maxProxies) ||
	(ctx.nodes.size() >= ctx.maxNodes) ||
	!ctx.boundsContext.missingNames.empty();
    if (!truncated)
	(void)ged_obol_store_structural_proxy_manifest(gedp, rootPath, ctx);
    if (ged_obol_publish_compact_snapshot(scene, root_instance_key,
	    occurrences) <= 0)
	return scheduled_bounds > 0 ? -1 : 0;
    /* Report async-pending so the caller keeps refining and does not fall back
     * to a synchronous whole-model bounds computation. */
    return scheduled_bounds > 0 ? -1 : 1;
}

static int
ged_obol_publish_view_envelope_overview(struct ged *gedp,
	struct ged_view_context *view_ctx, const char *path,
	const char *source_instance_key, int draw_mode,
	const fastf_t *certified_bounds_min = NULL,
	const fastf_t *certified_bounds_max = NULL)
{
    if (!gedp || !view_ctx || !path || !path[0] ||
	!source_instance_key || !source_instance_key[0])
	return 0;

    BObolSceneController *scene = ged_draw_obol_scene_controller(gedp);
    SoBRLDatabaseSource *root = scene ?
	scene->findDatabaseSourceInstance(source_instance_key) : NULL;
    const struct bv *view = ged_obol_bv_const(view_ctx);
    if (!root || !view)
	return 0;

    point_t bmin;
    point_t bmax;
    BObolDatabaseSourceSummary summary;
    bool have_exact_bounds = certified_bounds_min && certified_bounds_max;
    if (have_exact_bounds) {
	VMOVE(bmin, certified_bounds_min);
	VMOVE(bmax, certified_bounds_max);
    } else if (root->getSummary(summary) && summary.sourceBoundsValid &&
	    summary.sourceBoundsExact && !summary.sourceBounds.isEmpty()) {
	have_exact_bounds = true;
	const SbVec3f &source_min = summary.sourceBounds.getMin();
	const SbVec3f &source_max = summary.sourceBounds.getMax();
	VSET(bmin, source_min[0], source_min[1], source_min[2]);
	VSET(bmax, source_max[0], source_max[1], source_max[2]);
    } else {
	point_t center;
	const fastf_t horizontal_span = bv_size_get(view);
	const fastf_t aspect = bv_width_get(view) > 0 && bv_height_get(view) > 0 ?
	    static_cast<fastf_t>(bv_width_get(view)) /
	    static_cast<fastf_t>(bv_height_get(view)) : 1.0;
	if (!bv_center_get(center, view) || !isfinite(horizontal_span) ||
	    horizontal_span <= SMALL_FASTF || !isfinite(aspect) ||
	    aspect <= SMALL_FASTF)
	    return 0;

	/* A cold root may not yet have an authoritative AABB.  Make its temporary
	 * envelope in the current view plane, rather than as an arbitrary
	 * world-axis cube.  A world cube often straddles the initial camera's
	 * near/far range and can be entirely clipped before discovery has enough
	 * data to establish the real extent.  This remains presentation-only: it
	 * never becomes a source-bounds or autoview fact. */
	mat_t view2model;
	vect_t horizontal_axis;
	vect_t vertical_axis;
	if (!bv_view2model_get(view2model, view))
	    return 0;
	vect_t view_horizontal = {1.0, 0.0, 0.0};
	vect_t view_vertical = {0.0, 1.0, 0.0};
	MAT4X3VEC(horizontal_axis, view2model, view_horizontal);
	MAT4X3VEC(vertical_axis, view2model, view_vertical);
	if (MAGSQ(horizontal_axis) <= SMALL_FASTF ||
	    MAGSQ(vertical_axis) <= SMALL_FASTF)
	    return 0;
	VUNITIZE(horizontal_axis);
	VUNITIZE(vertical_axis);
	const fastf_t half_width = horizontal_span * 0.5;
	const fastf_t half_height = half_width / aspect;
	VSET(bmin, MAX_FASTF, MAX_FASTF, MAX_FASTF);
	VSET(bmax, -MAX_FASTF, -MAX_FASTF, -MAX_FASTF);
	for (int horizontal_sign = -1; horizontal_sign <= 1;
	     horizontal_sign += 2) {
	    for (int vertical_sign = -1; vertical_sign <= 1;
		 vertical_sign += 2) {
		point_t corner;
		VJOIN2(corner, center,
		    static_cast<fastf_t>(horizontal_sign) * half_width,
		    horizontal_axis,
		    static_cast<fastf_t>(vertical_sign) * half_height,
		    vertical_axis);
		VMIN(bmin, corner);
		VMAX(bmax, corner);
	    }
	}
	/* Give the view-plane rectangle a finite thickness for the compact AABB
	 * representation without making it large enough to cross the clip range. */
	const fastf_t half_depth = horizontal_span * 0.001;
	for (size_t axis = 0; axis < 3; axis++) {
	    bmin[axis] -= half_depth;
	    bmax[axis] += half_depth;
	}
    }

    ged_obol_structural_proxy_context ctx{};
    ctx.gedp = gedp;
    ctx.viewCtx = view_ctx;
    ctx.drawMode = draw_mode;
    ctx.sourceRevision = ged_obol_fold_revision(ged_draw_scene_revision(gedp));
    ged_obol_structural_proxy_context_init_caps(ctx);

    ged_obol_structural_proxy_node node;
    node.path = ged_obol_skip_leading_slash(path);
    node.objectName = source_instance_key;
    node.instanceKey = node.path;
    node.boolOp = DB_OP_UNION;
    node.row = 0;
    node.localMatrix = SbMatrix::identity();
    VMOVE(node.boundsMin, bmin);
    VMOVE(node.boundsMax, bmax);
    node.publishBounds = 1;
    node.metadataValid = 0;
    BObolCompactOccurrence overview =
	ged_obol_structural_proxy_occurrence(ctx, node);
    if (!overview.geometry)
	return 0;
    overview.summary.recordRole = "lod-overview";
    /* This is deliberately the same retained overview semantic as a cached
     * root AABB.  Its bounds may be view-derived until discovery establishes
     * the exact extent, but it must still remain visible until authoritative
     * leaf coverage replaces it. */
    overview.summary.geometryKind = "overview-aabb";
    overview.summary.visible = TRUE;
    overview.summary.selectable = FALSE;
    overview.lodBacked = FALSE;
    overview.sourceMeshRequestValid = FALSE;

    std::vector<BObolCompactOccurrence> occurrences;
    occurrences.push_back(std::move(overview));
    const SbBox3f certifiedBounds(
	SbVec3f(static_cast<float>(bmin[X]), static_cast<float>(bmin[Y]),
	    static_cast<float>(bmin[Z])),
	SbVec3f(static_cast<float>(bmax[X]), static_cast<float>(bmax[Y]),
	    static_cast<float>(bmax[Z])));
    return ged_obol_publish_compact_snapshot(scene, source_instance_key,
	occurrences, have_exact_bounds ? &certifiedBounds : nullptr) > 0 ? 1 : 0;
}

int
ged_obol_publish_deferred_root_proxy(struct ged *gedp,
				     struct ged_view_context *view_ctx,
				     const char *path,
				     const char *source_instance_key,
				     int draw_mode)
{
    if (!gedp || !gedp->dbip || !path || !path[0] ||
	!source_instance_key || !source_instance_key[0])
	return 0;

    /*
     * The aggregate is deliberately a separate small cache record.  Loading
     * and constructing a 50k-occurrence leaf manifest on the UI thread took
     * seconds even though its whole-target extent was already known.  Publish
     * that O(1) overview first; its ordinary progressive job will stream the
     * leaf manifest/authoritative data without blocking command input.
     */
    const char *cache_name = strrchr(path, '/');
    cache_name = cache_name ? cache_name + 1 : path;
    point_t cachedBoundsMin;
    point_t cachedBoundsMax;
    if (cache_name[0] && ged_obol_aabb_proxy_bounds(gedp, cache_name, 0,
	    cachedBoundsMin, cachedBoundsMax))
	return ged_obol_publish_view_envelope_overview(gedp, view_ctx, path,
	    source_instance_key, draw_mode, cachedBoundsMin,
	    cachedBoundsMax) ? 1 : 0;

    const int view_envelope_published =
	ged_obol_publish_view_envelope_overview(gedp, view_ctx, path,
	    source_instance_key, draw_mode);

    const int structural_snapshot =
	ged_obol_publish_deferred_structural_proxy_snapshot(gedp, view_ctx,
	    path, source_instance_key, draw_mode, 0, 0, 0, 1);
    if (structural_snapshot != 0)
	return structural_snapshot;

    /* A cache miss is intentionally not refreshed here: recursive bounds work
     * belongs on a worker, and detached realization shortly publishes an
     * expanding aggregate followed by per-leaf presentation. */
    return view_envelope_published;
}

static const char *
ged_obol_child_object_name(const struct ged_db_index_child *child)
{
    if (!child || !child->record.valid)
	return NULL;
    if (child->record.dp && child->record.dp->d_namep &&
	child->record.dp->d_namep[0])
	return child->record.dp->d_namep;
    if (child->record.name && child->record.name[0] &&
	!strchr(child->record.name, '@'))
	return child->record.name;
    return NULL;
}

static size_t
ged_obol_submit_child_aabb_prewarm(
    BObolLodService *service,
    struct db_i *dbip,
    const char *database_id,
    uint64_t generation,
    const char *child_path,
    const char *child_name,
    int draw_mode,
    uint32_t source_revision)
{
    if (!service || !service->isRunning() || !dbip || !child_path ||
	!child_path[0] || !child_name || !child_name[0])
	return 0;

    BObolRtProxyProvider *provider = new (std::nothrow)
    BObolRtProxyProvider;
    if (!provider)
	return 0;

    if (!provider->setDatabase(dbip)) {
	delete provider;
	return 0;
    }
    provider->proxyKind = BOBOL_LOD_PROXY_AABB;
    provider->useRequestBounds = FALSE;

    BObolLodTask task;
    task.generation = generation;
    task.request.databaseId = database_id ? database_id : "";
    task.request.sourceRevision = source_revision;
    task.request.objectPath = child_path;
    task.request.objectName = child_name;
    task.request.drawMode = ged_obol_lod_draw_mode_from_ged(draw_mode);
    task.request.providerId = "bobol_draw_aabb_cache";
    task.request.providerVersion = "bobol-cache-v1";
    task.request.qualityTier = BOBOL_LOD_QUALITY_PROXY;
    task.realize = bobol_rt_proxy_provider_task;
    task.realizeData = provider;
    task.realizeDataFree = bobol_rt_proxy_provider_free;
    struct directory *dp = db_lookup(dbip, child_name, LOOKUP_QUIET);
    if (dp && (dp->d_flags & RT_DIR_COMB)) {
	/* A recursive combination bound has no useful reservation in the tiny
	 * combination record itself.  Serialize it against other expensive work;
	 * rt_obj_bounds releases descendant internals as it walks them. */
	const size_t limit = service->getWorkingSetLimit();
	task.estimatedWorkingSetBytes =
	    limit && limit != SIZE_MAX ? limit : 1024ULL * 1024ULL * 1024ULL;
    } else {
	/* Bounding a BoT still deserializes its complete vertex/face arrays. */
	task.estimatedWorkingSetBytes =
	    ged_obol_cold_object_working_set_bytes(dbip, dp, 4,
		2 * 1024 * 1024);
    }
    task.publishResult = FALSE;

    uint64_t task_id = service->submitIfNotActive(task);
    if (task_id == 0) {
	bobol_rt_proxy_provider_free(provider);
	return 0;
    }

    return 1;
}

static uint64_t
ged_obol_lod_service_incremental_generation(BObolLodService *service)
{
    if (!service)
	return 0;
    const uint64_t generation = service->currentGeneration();
    if (generation != 0 && !service->isGenerationCancelled(generation))
	return generation;
    return service->beginGeneration();
}

/* Schedule region-level AABB computation on the LoD worker pool for objects that
 * had no cached proxy bound during a cache-only structural pass.  Each task
 * computes rt_obj_bounds for one object and writes it to the draw proxy cache
 * (publishResult=FALSE), so a later cache-only pass on the UI thread can publish
 * that region's coarse box without ever calling rt_bound_instance itself. */
static size_t
ged_obol_submit_region_bounds_async(
    struct ged *gedp,
    struct ged_view_context *view_ctx,
    const std::unordered_set<std::string> &names,
    int draw_mode)
{
    if (!gedp || !gedp->dbip || names.empty())
	return 0;
    BObolViewController *controller = ged_bobol_view_controller(view_ctx);
    if (!controller)
	return 0;
    BObolLodService *service = ged_obol_lod_service_ensure(controller);
    if (!service || !service->isRunning())
	return 0;
    const char *database_id = gedp->dbip->dbi_filename ?
	gedp->dbip->dbi_filename : "";
    const uint64_t generation =
	ged_obol_lod_service_incremental_generation(service);
    const uint32_t source_revision =
	ged_obol_fold_revision(ged_draw_scene_revision(gedp));
    size_t submitted = 0;
    static const size_t max_bounds_submissions_per_pass = 128;
    for (const std::string &name : names) {
	if (name.empty())
	    continue;
	submitted += ged_obol_submit_child_aabb_prewarm(service, gedp->dbip,
	    database_id, generation, name.c_str(), name.c_str(),
	    draw_mode, source_revision);
	if (submitted >= max_bounds_submissions_per_pass)
	    break;
    }
    return submitted;
}

static size_t
ged_draw_obol_database_source_prewarm_child_aabb_proxies(
    struct ged *gedp,
    struct ged_view_context *view_ctx,
    const char *path,
    int draw_mode,
    size_t max_children,
    struct ged_draw_obol_source_prewarm_status *status)
{
    ged_obol_source_prewarm_status_clear(status);
    if (!gedp || !gedp->dbip || !path || !path[0])
	return 0;

    BObolViewController *controller = ged_bobol_view_controller(view_ctx);
    if (!controller)
	return 0;

    BObolLodService *service = controller->getLodService();
    if (!service || !service->isRunning()) {
	service = ged_obol_lod_service_ensure(controller);
	if (!service || !service->isRunning())
	    return 0;
    }

    size_t path_len = ged_db_index_path_resolve(gedp, path, NULL, 0);
    if (!path_len)
	return 0;

    std::vector<ged_db_index_id> path_ids(path_len);
    if (ged_db_index_path_resolve(gedp, path, path_ids.data(),
				  path_ids.size()) != path_len)
	return 0;

    const ged_db_index_id parent_id = path_ids.back();
    size_t child_count = ged_db_index_child_count(gedp, parent_id);
    if (status)
	status->child_count = child_count;
    if (!child_count)
	return 0;

    if (!max_children)
	max_children = child_count;

    const char *database_id = gedp->dbip->dbi_filename ?
			      gedp->dbip->dbi_filename : "";
    const uint64_t generation =
	ged_obol_lod_service_incremental_generation(service);
    const uint32_t source_revision =
	ged_obol_fold_revision(ged_draw_scene_revision(gedp));
    std::string parent_path = ged_obol_skip_leading_slash(path);
    size_t submitted = 0;
    std::unordered_set<std::string> requested_objects;

    for (size_t row = 0; row < child_count; row++) {
	struct ged_db_index_child child;
	memset(&child, 0, sizeof(child));
	if (!ged_db_index_child_at(gedp, parent_id, row, &child)) {
	    if (status)
		status->skipped_invalid++;
	    continue;
	}
	if (status)
	    status->considered++;

	if (status && child.bool_op != DB_OP_UNION)
	    status->non_union_children++;
	if (status && child.record.is_instance)
	    status->duplicate_instances++;

	const char *child_name = ged_obol_child_object_name(&child);
	if (!child_name || !child_name[0]) {
	    if (status)
		status->skipped_invalid++;
	    continue;
	}

	if (submitted >= max_children) {
	    if (status)
		status->remaining += child_count - row;
	    break;
	}

	if (child.record.is_comb) {
	    if (status)
		status->comb_sources++;
	    continue;
	}
	if (!requested_objects.insert(child_name).second) {
	    if (status)
		status->shared_request++;
	    continue;
	}

	struct BObolDrawCacheStatus cache_status;
	bobol_draw_cache_status_init(&cache_status);
	if (bobol_draw_proxy_cache_status(gedp->dbip, child_name,
					    BOBOL_DRAW_CACHE_PROXY_AABB, &cache_status) == BRLCAD_OK &&
	    cache_status.hasCachedPayload) {
	    if (status)
		status->already_cached++;
	    continue;
	}

	std::string child_path = parent_path;
	if (!child_path.empty())
	    child_path += "/";
	child_path += child_name;

	const size_t task_submitted = ged_obol_submit_child_aabb_prewarm(
					  service, gedp->dbip,
					  database_id, generation,
					  child_path.c_str(), child_name,
					  draw_mode, source_revision);
	if (!task_submitted) {
	    if (status)
		status->skipped_invalid++;
	    continue;
	}

	submitted += task_submitted;
	if (status) {
	    status->submitted += task_submitted;
	    if (child.record.is_comb)
		status->comb_sources += task_submitted;
	    else
		status->leaf_sources += task_submitted;
	}
    }

    return submitted;
}

extern "C" size_t
ged_draw_obol_database_source_prewarm_visible_child_aabb_proxies(
    struct ged *gedp,
    struct ged_view_context *view_ctx,
    const char *root_path,
    int draw_mode,
    size_t max_sources,
    size_t max_children_per_source,
    struct ged_draw_obol_source_prewarm_status *status)
{
    ged_obol_source_prewarm_status_clear(status);
    if (!gedp || !root_path || !root_path[0])
	return 0;

    std::vector<ged_obol_source_frontier_entry> frontier =
	ged_obol_current_source_frontier(gedp, view_ctx, root_path, draw_mode);
    if (frontier.empty())
	return 0;

    size_t submitted = 0;
    size_t source_count = 0;
    for (const ged_obol_source_frontier_entry &entry : frontier) {
	if (max_sources && source_count >= max_sources)
	    break;
	source_count++;

	struct ged_draw_obol_source_prewarm_status path_status;
	ged_obol_source_prewarm_status_clear(&path_status);
	submitted += ged_draw_obol_database_source_prewarm_child_aabb_proxies(
			 gedp, view_ctx, entry.path.c_str(), draw_mode,
			 max_children_per_source, &path_status);
	ged_obol_source_prewarm_status_accumulate(status, &path_status);
    }

    return submitted;
}

static int
ged_obol_database_source_expand_children_impl(
    struct ged *gedp,
    struct ged_view_context *view_ctx,
    const char *path,
    int draw_mode,
    size_t max_children,
    int refresh_missing_proxy,
    int require_cached_leaf_proxy,
    const char *parent_instance_key,
    struct ged_draw_obol_source_expansion_status *status)
{
    ged_obol_source_expansion_status_clear(status);
    if (!gedp || !gedp->dbip || !path || !path[0] ||
	!ged_draw_obol_scene_controller_attached(gedp))
	return 0;

    BObolSceneController *scene = ged_draw_obol_scene_controller(gedp);
    if (!scene)
	return 0;

    size_t path_len = ged_db_index_path_resolve(gedp, path, NULL, 0);
    if (!path_len)
	return 0;

    std::vector<ged_db_index_id> path_ids(path_len);
    if (ged_db_index_path_resolve(gedp, path, path_ids.data(),
				  path_ids.size()) != path_len)
	return 0;

    const ged_db_index_id parent_id = path_ids.back();
    size_t child_count = ged_db_index_child_count(gedp, parent_id);
    if (status)
	status->child_count = child_count;
    if (!child_count)
	return 0;

    if (!max_children)
	max_children = child_count;

    const uint32_t source_revision =
	ged_obol_fold_revision(ged_draw_scene_revision(gedp));
    std::string parent_path = ged_obol_skip_leading_slash(path);
    const std::string effective_parent_instance_key =
	(parent_instance_key && parent_instance_key[0]) ?
	std::string(parent_instance_key) :
	ged_obol_database_source_instance_key_for_mode(view_ctx, path, draw_mode);
    int changed = 0;
    size_t expanded = 0;

    {
	ged_obol_scene_mutation_batch_scope batch(scene, max_children,
		max_children);
	for (size_t row = 0; row < child_count; row++) {
	    struct ged_db_index_child child;
	    memset(&child, 0, sizeof(child));
	    if (!ged_db_index_child_at(gedp, parent_id, row, &child)) {
		if (status)
		    status->skipped_invalid++;
		continue;
	    }
	    if (status)
		status->considered++;

	    const char *child_name = ged_obol_child_object_name(&child);
	    if (!child_name || !child_name[0]) {
		if (status)
		    status->skipped_invalid++;
		continue;
	    }

	    if (!child.record.is_comb && require_cached_leaf_proxy) {
		struct BObolDrawCacheStatus cache_status;
		bobol_draw_cache_status_init(&cache_status);
		if (bobol_draw_proxy_cache_status(gedp->dbip, child_name,
						    BOBOL_DRAW_CACHE_PROXY_AABB, &cache_status) != BRLCAD_OK ||
		    !cache_status.hasCachedPayload) {
		    if (status)
			status->remaining++;
		    continue;
		}
	    }

	    if (expanded >= max_children) {
		if (status)
		    status->remaining += child_count - row;
		break;
	    }

	    std::string child_path = parent_path;
	    if (!child_path.empty())
		child_path += "/";
	    child_path += child_name;

	    const std::string child_instance_key =
		ged_obol_child_instance_key(view_ctx,
		    effective_parent_instance_key.c_str(), &child, draw_mode);
	    if (child_instance_key.empty()) {
		if (status)
		    status->skipped_invalid++;
		continue;
	    }
	    SoBRLDatabaseSource *existing_child =
		scene->findDatabaseSourceInstance(child_instance_key.c_str());
	    if (existing_child) {
		if (status)
		    status->existing++;
		if (!child.record.is_comb) {
		    BObolDatabaseSourceSummary existing_summary;
		    const int has_geometry =
			existing_child->getSummary(existing_summary) &&
			existing_summary.valid &&
			(existing_summary.realizedShapeCount > 0 ||
			 existing_summary.realizedMeshCount > 0);
		    if (!has_geometry) {
			const int published =
			    ged_obol_publish_aabb_proxy_for_path(gedp, view_ctx,
				child_path.c_str(), child_instance_key.c_str(),
				child_name, draw_mode, refresh_missing_proxy,
				status);
			if (published)
			    changed = 1;
			else if (status)
			    status->remaining++;
		    }
		}
		continue;
	    }

	    const int replace_changed = ged_obol_replace_path(gedp, view_ctx,
					gedp->dbip, child_path.c_str(), draw_mode, source_revision,
					scene, 0, 0, NULL, NULL, NULL,
					child_instance_key.c_str());
	    if (replace_changed < 0) {
		if (status)
		    status->skipped_invalid++;
		continue;
	    }
	    if (replace_changed > 0)
		changed = 1;

	    SoBRLDatabaseSource *parent_source = scene->findDatabaseSourceInstance(
		effective_parent_instance_key.c_str());
	    BObolDatabaseSourceSummary parent_summary;
	    SbMatrix parent_matrix = SbMatrix::identity();
	    if (parent_source && parent_source->getSummary(parent_summary) &&
		parent_summary.valid && parent_summary.drawMatrixValid)
		parent_matrix = parent_summary.drawMatrix;
	    SbMatrix child_matrix = child.matrix_valid ?
		ged_obol_sbmatrix_from_mat(child.matrix) : SbMatrix::identity();
	    child_matrix.multRight(parent_matrix);
	    (void)scene->setDatabaseSourceInstancePlacementState(
		child_instance_key.c_str(), TRUE, child_matrix,
		FALSE, SbVec3f(0.0f, 0.0f, 0.0f), FALSE, 0.0f);
	    const int obol_bool_op = child.bool_op == DB_OP_SUBTRACT ?
		SoBRLDatabaseSource::BOOLEAN_SUBTRACT :
		(child.bool_op == DB_OP_INTERSECT ?
		 SoBRLDatabaseSource::BOOLEAN_INTERSECT :
		 SoBRLDatabaseSource::BOOLEAN_UNION);
	    (void)scene->setDatabaseSourceInstanceHierarchyState(
		child_instance_key.c_str(),
		effective_parent_instance_key.c_str(),
		static_cast<uint32_t>(child.row), obol_bool_op);
	    (void)ged_obol_apply_index_record_metadata(gedp, child_path.c_str(),
		    &child.record, status);

	    if (child.bool_op != DB_OP_UNION || child.record.is_instance) {
		SoBRLDatabaseSource *child_source =
		    scene->findDatabaseSourceInstance(child_instance_key.c_str());
		BObolDatabaseSourceSummary child_summary;
		if (child_source && child_source->getSummary(child_summary) &&
		    child_summary.valid) {
		    const int line_style = child.bool_op == DB_OP_SUBTRACT ? 1 :
			(child.bool_op == DB_OP_INTERSECT ? 2 :
			 child_summary.lineStyle);
		    (void)scene->setDatabaseSourceInstanceState(
			child_instance_key.c_str(), FALSE,
			child_summary.sourceRevision,
			child_summary.inputsRevision, child_summary.visible,
			child_summary.selected, child_summary.highlighted,
			line_style, child_summary.lineWidth,
			child_summary.transparency,
			child_summary.colorOverride, child_summary.color,
			child_summary.materialColorValid,
			child_summary.materialColor,
			child_summary.materialRevision);
		}
	    }

	    if (!child.record.is_comb) {
		const int published = ged_obol_publish_aabb_proxy_for_path(
		    gedp, view_ctx, child_path.c_str(),
		    child_instance_key.c_str(), child_name, draw_mode,
		    refresh_missing_proxy, status);
		if (published)
		    changed = 1;
		else if (status)
		    status->remaining++;
	    }

	    if (status) {
		status->expanded++;
		if (child.bool_op != DB_OP_UNION)
		    status->expanded_non_union++;
		if (child.record.is_instance)
		    status->expanded_duplicate_instance++;
		if (child.record.is_comb)
		    status->comb_sources++;
		else
		    status->leaf_sources++;
	    }
	    expanded++;
	}
    }

    if (changed) {
	BObolViewController *controller = ged_bobol_view_controller(view_ctx);
	if (controller) {
	    controller->clearViewLodState();
	    controller->requestLodCapacityRender("database-source-expand");
	}
    }

    return expanded > 0 ? 1 : 0;
}

static int
ged_obol_database_source_expand_visible_children_impl(
    struct ged *gedp,
    struct ged_view_context *view_ctx,
    const char *root_path,
    int draw_mode,
    size_t max_sources,
    size_t max_children_per_source,
    int refresh_missing_proxy,
    int require_cached_leaf_proxy,
    struct ged_draw_obol_source_expansion_status *status)
{
    ged_obol_source_expansion_status_clear(status);
    if (!gedp || !root_path || !root_path[0])
	return 0;

    int changed = 0;
    size_t source_count = 0;
    while (!max_sources || source_count < max_sources) {
	std::vector<ged_obol_source_frontier_entry> frontier =
	    ged_obol_current_source_frontier(gedp, view_ctx, root_path,
		draw_mode);
	if (frontier.empty())
	    break;

	int pass_changed = 0;
	for (const ged_obol_source_frontier_entry &entry : frontier) {
	    if (max_sources && source_count >= max_sources)
		break;
	    source_count++;

	    struct ged_draw_obol_source_expansion_status path_status;
	    ged_obol_source_expansion_status_clear(&path_status);
	    const int path_changed =
		ged_obol_database_source_expand_children_impl(gedp, view_ctx,
		    entry.path.c_str(), draw_mode, max_children_per_source,
		    refresh_missing_proxy, require_cached_leaf_proxy,
		    entry.instance_key.c_str(), &path_status);
	    if (path_changed) {
		changed = 1;
		pass_changed = 1;
	    }
	    ged_obol_source_expansion_status_accumulate(status,
		&path_status);
	}

	if (!pass_changed)
	    break;
    }

    return changed;
}

extern "C" int
ged_draw_obol_database_source_expand_visible_children(
    struct ged *gedp,
    struct ged_view_context *view_ctx,
    const char *root_path,
    int draw_mode,
    size_t max_sources,
    size_t max_children_per_source,
    struct ged_draw_obol_source_expansion_status *status)
{
    return ged_obol_database_source_expand_visible_children_impl(gedp,
	    view_ctx, root_path, draw_mode, max_sources,
	    max_children_per_source, 0, 1, status);
}

void
ged_obol_progressive_autoview_clear(
    ged_obol_progressive_provider_data *data)
{
    if (!data)
	return;
    data->pending_autoview = 0;
    data->pending_autoview_bounds_complete = 0;
    data->pending_autoview_have_applied_bounds = 0;
    data->pending_autoview_last_apply_microseconds = 0;
    VSETALL(data->pending_autoview_applied_min, 0.0);
    VSETALL(data->pending_autoview_applied_max, 0.0);
    data->pending_autoview_targets.clear();
}

static int
ged_obol_progressive_autoview_target_matches(
    const ged_obol_progressive_provider_data::pending_autoview_target &target,
    const struct ged_view_context *view_ctx)
{
    if (!view_ctx)
	return 0;
    const uint64_t owner = ged_view_context_reference_owner(view_ctx, 0);
    return target.owner ? target.owner == owner : target.view_ctx == view_ctx;
}

static struct ged_view_context *
ged_obol_progressive_autoview_live_view(
    const ged_obol_progressive_provider_data *data,
    const ged_obol_progressive_provider_data::pending_autoview_target &target)
{
    if (!data || !data->gedp)
	return NULL;

    struct bu_ptbl *views = ged_view_set_views_ctx(data->gedp);
    if (views) {
	for (size_t i = 0; i < BU_PTBL_LEN(views); i++) {
	    struct ged_view_context *view_ctx =
		(struct ged_view_context *)BU_PTBL_GET(views, i);
	    if (ged_obol_progressive_autoview_target_matches(target,
		    view_ctx))
		return view_ctx;
	}
    }

    /* A standalone active context may not have been inserted into a set. */
    return ged_obol_progressive_autoview_target_matches(target,
	data->view_ctx) ? data->view_ctx : NULL;
}

static int
ged_obol_progressive_autoview_target_still_owns_frame(
    const ged_obol_progressive_provider_data::pending_autoview_target &target,
    const struct bv *view)
{
    if (!view)
	return 0;

    point_t center;
    if (!bv_center_get(center, view) ||
	!isfinite(target.expected_size) ||
	!isfinite(bv_size_get(view)) ||
	!NEAR_EQUAL(bv_size_get(view), target.expected_size, SMALL_FASTF))
	return 0;

    /*
     * A deferred fit owns only the center and scale which autoview changes.
     * A full bv frame revision also covers orientation, lighting, faceplate,
     * and other orthogonal state.  Using it as the cancellation token made
     * the ordinary "autoview; ae" command sequence lose its cold autoview,
     * although the identical warm sequence fit synchronously.  The strict
     * library epsilon is intentional: these are snapshots of the same bv
     * storage, so any meaningful change means a later pan/zoom command owns
     * the frame.
     */
    for (int axis = 0; axis < 3; axis++) {
	if (!isfinite(center[axis]) ||
	    !NEAR_EQUAL(center[axis], target.expected_center[axis],
		SMALL_FASTF))
	    return 0;
    }
    return 1;
}

static void
ged_obol_progressive_autoview_prune_targets(
    ged_obol_progressive_provider_data *data)
{
    if (!data || !data->pending_autoview)
	return;

    std::vector<ged_obol_progressive_provider_data::pending_autoview_target>
	live_targets;
    live_targets.reserve(data->pending_autoview_targets.size());
    for (const ged_obol_progressive_provider_data::pending_autoview_target
	&target : data->pending_autoview_targets) {
	struct ged_view_context *view_ctx =
	    ged_obol_progressive_autoview_live_view(data, target);
	const struct bv *view = ged_obol_bv_const(view_ctx);
	if (ged_obol_progressive_autoview_target_still_owns_frame(target,
		view))
	    live_targets.push_back(target);
    }
    data->pending_autoview_targets.swap(live_targets);
    if (data->pending_autoview_targets.empty())
	ged_obol_progressive_autoview_clear(data);
}

static int
ged_obol_progressive_autoview_apply_target(
    ged_obol_progressive_provider_data *data,
    ged_obol_progressive_provider_data::pending_autoview_target &target,
    const point_t bmin,
    const point_t bmax)
{
    struct ged_view_context *view_ctx =
	ged_obol_progressive_autoview_live_view(data, target);
    struct bv *view = ged_obol_bv(view_ctx);
    if (!view ||
	!ged_obol_progressive_autoview_target_still_owns_frame(target, view))
	return 0;

    /* bv_autoview_bounds includes the viewport aspect in its horizontal span.
     * Preserve the command-time aspect when realization completes after a
     * resize: normal resize behavior keeps the existing scale, and a deferred
     * autoview must do the same. */
    const fastf_t command_aspect = target.width > 0 && target.height > 0 ?
	static_cast<fastf_t>(target.width) /
	static_cast<fastf_t>(target.height) : 1.0;
    const fastf_t current_aspect = bv_width_get(view) > 0 &&
	bv_height_get(view) > 0 ?
	static_cast<fastf_t>(bv_width_get(view)) /
	static_cast<fastf_t>(bv_height_get(view)) : 1.0;
    const fastf_t command_span_factor =
	command_aspect > 1.0 ? command_aspect : 1.0;
    const fastf_t current_span_factor =
	current_aspect > 1.0 ? current_aspect : 1.0;
    /* Match bv_autoview_bounds' default-scale normalization before adjusting
     * for aspect.  Its public default is a negative sentinel, not a literal
     * multiplier. */
    fastf_t scale = data->autoview_factor;
    if (scale < SQRT_SMALL_FASTF)
	scale = 2.0;
    scale *= command_span_factor / current_span_factor;

    if (!bv_autoview_bounds(view, scale, bmin, bmax))
	return 0;

    /* This fit now owns the frame.  Refresh the cancellation snapshot after
     * every provisional fit so later source-bound growth may continue to
     * follow it, while a user pan or zoom still retires the target. */
    target.expected_size = bv_size_get(view);
    if (!bv_center_get(target.expected_center, view))
	return 0;
    bv_refresh_request(view, GED_VIEW_REFRESH_DRAW);

    BObolViewController *controller = ged_bobol_view_controller(view_ctx);
    if (controller) {
	(void)controller->syncCameraFromViewContext(view_ctx, TRUE);
	controller->requestLodCapacityRender("ged-progressive-autoview");
    }
    return 1;
}

static int
ged_obol_progressive_autoview_source_bounds(
    ged_obol_progressive_provider_data *data,
    point_t bmin,
    point_t bmax,
    int *exact_out)
{
    if (!data || !data->gedp || !data->view_ctx || !exact_out)
	return 0;

    BObolSceneController *scene =
	ged_draw_obol_scene_controller(data->gedp);
    if (!scene)
	return 0;

    VSETALL(bmin, INFINITY);
    VSETALL(bmax, -INFINITY);
    int visible_sources = 0;
    int bounded_sources = 0;
    int all_exact = 1;
    const int source_count = scene->getDatabaseSourceCount();
    for (int i = 0; i < source_count; i++) {
	BObolDatabaseSourceSummary summary;
	if (!scene->getDatabaseSourceSummary(i, summary) || !summary.valid ||
	    !summary.visible ||
	    !ged_obol_database_source_instance_in_scope(summary,
		data->view_ctx))
	    continue;
	visible_sources++;
	const bool finite_bounds = summary.sourceBoundsValid &&
	    !summary.sourceBounds.isEmpty() &&
	    isfinite(summary.sourceBounds.getMin()[0]) &&
	    isfinite(summary.sourceBounds.getMin()[1]) &&
	    isfinite(summary.sourceBounds.getMin()[2]) &&
	    isfinite(summary.sourceBounds.getMax()[0]) &&
	    isfinite(summary.sourceBounds.getMax()[1]) &&
	    isfinite(summary.sourceBounds.getMax()[2]);
	if (!finite_bounds) {
	    all_exact = 0;
	    continue;
	}
	point_t source_min;
	point_t source_max;
	VSET(source_min, summary.sourceBounds.getMin()[0],
	    summary.sourceBounds.getMin()[1],
	    summary.sourceBounds.getMin()[2]);
	VSET(source_max, summary.sourceBounds.getMax()[0],
	    summary.sourceBounds.getMax()[1],
	    summary.sourceBounds.getMax()[2]);
	VMIN(bmin, source_min);
	VMAX(bmax, source_max);
	bounded_sources++;
	if (!summary.sourceBoundsExact)
	    all_exact = 0;
    }

    *exact_out = visible_sources > 0 &&
	bounded_sources == visible_sources && all_exact;
    return bounded_sources > 0;
}

static int
ged_obol_progressive_autoview_bounds_equal(
    const point_t lhs_min,
    const point_t lhs_max,
    const point_t rhs_min,
    const point_t rhs_max)
{
    for (int axis = 0; axis < 3; axis++) {
	if (!NEAR_EQUAL(lhs_min[axis], rhs_min[axis], SMALL_FASTF) ||
	    !NEAR_EQUAL(lhs_max[axis], rhs_max[axis], SMALL_FASTF))
	    return 0;
    }
    return 1;
}

static int
ged_obol_progressive_autoview_bounds_grew_materially(
    const ged_obol_progressive_provider_data *data,
    const point_t bmin,
    const point_t bmax)
{
    if (!data || !data->pending_autoview_have_applied_bounds)
	return 1;

    fastf_t diagonal_squared = 0.0;
    for (int axis = 0; axis < 3; axis++) {
	const fastf_t span = data->pending_autoview_applied_max[axis] -
	    data->pending_autoview_applied_min[axis];
	diagonal_squared += span * span;
    }
    /* Compare against the last applied union, not the preceding producer
     * batch.  Small leaf-local extensions therefore accumulate until they
     * become visible, without turning a large stream into camera jitter. */
    const fastf_t tolerance = std::max<fastf_t>(SMALL_FASTF,
	std::sqrt(std::max<fastf_t>(0.0, diagonal_squared)) * 0.01);
    for (int axis = 0; axis < 3; axis++) {
	if (bmin[axis] < data->pending_autoview_applied_min[axis] - tolerance ||
	    bmax[axis] > data->pending_autoview_applied_max[axis] + tolerance)
	    return 1;
    }
    return 0;
}

int
ged_obol_progressive_autoview_apply(
    ged_obol_progressive_provider_data *data)
{
    if (!data || !data->gedp || !data->view_ctx ||
	!data->pending_autoview)
	return 0;

    ged_obol_progressive_autoview_prune_targets(data);
    if (!data->pending_autoview)
	return 0;

    point_t bmin;
    point_t bmax;
    int exact = 0;
    if (!ged_obol_progressive_autoview_source_bounds(data, bmin, bmax,
	    &exact)) {
	/* A terminal producer may have only a conservative scene-derived
	 * overview.  It is still the best final frame, but display LoD changes
	 * must never drive provisional camera following. */
	if (!data->pending_autoview_bounds_complete)
	    return 0;
	int empty = 1;
	if (!ged_draw_obol_scene_database_autoview_bounds(data->gedp, &bmin,
		&bmax, &empty, 0) || empty)
	    return 0;
    }
    if (exact)
	data->pending_autoview_bounds_complete = 1;

    const int bounds_equal = data->pending_autoview_have_applied_bounds &&
	ged_obol_progressive_autoview_bounds_equal(
	    data->pending_autoview_applied_min,
	    data->pending_autoview_applied_max, bmin, bmax);
    if (data->pending_autoview_bounds_complete && bounds_equal) {
	/* The numerical frame already applied provisionally is now certified as
	 * final.  Certification alone is not a camera mutation. */
	ged_obol_progressive_autoview_clear(data);
	return 0;
    }

    const int64_t now = bu_gettime();
    static const int64_t minimum_follow_interval_microseconds = 100000;
    if (!data->pending_autoview_bounds_complete &&
	(!ged_obol_progressive_autoview_bounds_grew_materially(data,
		bmin, bmax) ||
	 (data->pending_autoview_last_apply_microseconds > 0 &&
	  now >= data->pending_autoview_last_apply_microseconds &&
	  now - data->pending_autoview_last_apply_microseconds <
	      minimum_follow_interval_microseconds)))
	return 0;

    int adjusted = 0;
    for (ged_obol_progressive_provider_data::pending_autoview_target
	&target : data->pending_autoview_targets)
	adjusted += ged_obol_progressive_autoview_apply_target(data, target,
	    bmin, bmax);

    if (adjusted > 0) {
	VMOVE(data->pending_autoview_applied_min, bmin);
	VMOVE(data->pending_autoview_applied_max, bmax);
	data->pending_autoview_have_applied_bounds = 1;
	data->pending_autoview_last_apply_microseconds = now;
	/* Keep provisional targets armed.  Their refreshed center/scale
	 * snapshots allow bounds growth to advance the automatic frame and let
	 * an intervening user pan/zoom cancel it. */
	if (data->pending_autoview_bounds_complete)
	    ged_obol_progressive_autoview_clear(data);
    }
    return adjusted;
}

static int
ged_obol_progressive_autoview_append_target(
    ged_obol_progressive_provider_data *data,
    struct ged_view_context *view_ctx)
{
    if (!data || !view_ctx)
	return 0;
    const struct bv *view = ged_obol_bv_const(view_ctx);
    if (!view)
	return 0;

    ged_obol_progressive_provider_data::pending_autoview_target target;
    target.view_ctx = view_ctx;
    target.owner = ged_view_context_reference_owner(view_ctx, 0);
    target.width = bv_width_get(view);
    target.height = bv_height_get(view);
    target.expected_size = bv_size_get(view);
    if (!bv_center_get(target.expected_center, view))
	return 0;

    for (const ged_obol_progressive_provider_data::pending_autoview_target
	&existing : data->pending_autoview_targets) {
	if (ged_obol_progressive_autoview_target_matches(existing, view_ctx))
	    return 1;
    }
    data->pending_autoview_targets.push_back(target);
    return 1;
}

int
ged_obol_progressive_autoview_arm(
    ged_obol_progressive_provider_data *data,
    fastf_t factor,
    int include_shared_views)
{
    if (!data || !data->gedp || !data->view_ctx ||
	data->deferred_refine_stage != 1 || !data->deferred_job)
	return 0;

    ged_obol_progressive_autoview_clear(data);
    if (include_shared_views &&
	!ged_obol_view_scope_is_independent(data->view_ctx)) {
	struct bu_ptbl *views = ged_view_set_views_ctx(data->gedp);
	if (views) {
	    for (size_t i = 0; i < BU_PTBL_LEN(views); i++) {
		struct ged_view_context *view_ctx =
		    (struct ged_view_context *)BU_PTBL_GET(views, i);
		if (view_ctx && !ged_obol_view_scope_is_independent(view_ctx))
		    (void)ged_obol_progressive_autoview_append_target(data,
			view_ctx);
	    }
	}
	(void)ged_obol_progressive_autoview_append_target(data,
	    data->view_ctx);
    } else {
	(void)ged_obol_progressive_autoview_append_target(data,
	    data->view_ctx);
    }

    if (data->pending_autoview_targets.empty())
	return 0;
    data->pending_autoview = 1;
    data->autoview_factor = factor;
    return 1;
}

extern "C" int
ged_draw_obol_progressive_autoview_follow(
	struct ged *gedp,
	struct ged_view_context *view_ctx,
	fastf_t factor)
{
    if (!gedp || !view_ctx)
	return 0;

    BObolViewController *controller = ged_bobol_view_controller(view_ctx);
    if (!controller)
	return 0;

    ged_obol_progressive_provider_data *data =
	static_cast<ged_obol_progressive_provider_data *>(
	    controller->findProgressiveProviderData(
		ged_obol_progressive_advance_provider));
    if (!ged_obol_progressive_autoview_arm(data, factor, 0))
	return 0;
    /* Exact retained source bounds are safe to use immediately.  Deferring
     * this otherwise-complete fit until a later worker tick makes an explicit
     * autoview appear to do nothing and needlessly introduces a camera jump.
     * Incomplete discovery remains deferred by the helper's all-sources
     * exactness check. */
    ged_obol_progressive_autoview_apply_source_bounds(gedp, view_ctx,
	data);
    controller->markProgressiveWorkPending();
    return 1;
}

static void
ged_obol_retire_deferred_job(ged_obol_progressive_provider_data *data)
{
    if (!data || !data->deferred_job)
	return;
    data->deferred_job->cancel();
    data->retired_jobs.push_back(data->deferred_job);
    data->deferred_job.reset();
}

void
ged_obol_retire_all_deferred_jobs(ged_obol_progressive_provider_data *data)
{
    if (!data)
	return;

    ged_obol_retire_deferred_job(data);
    for (const std::shared_ptr<ged_obol_deferred_realization_job> &job :
	 data->pending_jobs) {
	if (!job)
	    continue;
	job->cancel();
	data->retired_jobs.push_back(job);
    }
    data->pending_jobs.clear();
}

void
ged_obol_cleanup_retired_jobs(ged_obol_progressive_provider_data *data)
{
    if (!data)
	return;
    data->retired_jobs.erase(std::remove_if(data->retired_jobs.begin(),
	data->retired_jobs.end(),
	[](const std::shared_ptr<ged_obol_deferred_realization_job> &job) {
	    if (!job)
		return true;
	    const int state = job->stateValue();
	    return state == ged_obol_deferred_realization_job::COMPLETE ||
		   state == ged_obol_deferred_realization_job::FAILED ||
		   state == ged_obol_deferred_realization_job::CANCELLED ||
		   state == BOBOL_SOURCE_REALIZATION_CONSTRAINED;
	}), data->retired_jobs.end());
}

/* A deferred source may be attached after the draw transaction's ordinary
 * selection-delta synchronization has completed.  Initialize that new
 * renderer owner from the semantic selection service before any streamed
 * occurrence arrives.  The source retains this path rule while its compact
 * index is empty and applies it incrementally to later batches, avoiding both
 * a missed selected occurrence and an O(N) catch-up scan. */
static void
ged_obol_initialize_deferred_source_selection(struct ged *gedp,
	BObolSceneController *owner, SoBRLDatabaseSource *source)
{
    if (!gedp || !owner || !source || !ged_selection_state_available(gedp))
	return;

    struct bu_vls listed = BU_VLS_INIT_ZERO;
    (void)ged_selection_list_paths(gedp, NULL, &listed);
    const char *text = bu_vls_cstr(&listed);
    std::vector<SbString> paths;
    if (text && text[0]) {
	const char *begin = text;
	for (const char *cursor = text;; ++cursor) {
	    if (*cursor != '\n' && *cursor != '\0')
		continue;
	    if (cursor > begin)
		paths.push_back(SbString(std::string(begin,
		    static_cast<size_t>(cursor - begin)).c_str()));
	    if (*cursor == '\0')
		break;
	    begin = cursor + 1;
	}
    }
    BObolDatabaseSourceSummary summary;
    if (source->getSummary(summary) && summary.valid)
	(void)owner->syncDatabaseSourceInstanceCompactSelectedPaths(
	    summary.instanceKey.getString(), paths);
    bu_vls_free(&listed);
}

static bool
ged_obol_deferred_source_matches_target(
    SoBRLDatabaseSource *source,
    const ged_obol_deferred_source_target &target,
    int representationMode,
    BObolDatabaseSourceSummary &summary)
{
    return source &&
	(!target.sourceRoutingId || source->getCompactSourceRoutingId() ==
	    target.sourceRoutingId) &&
	source->getSummary(summary) && summary.valid &&
	summary.representationMode == representationMode &&
	ged_obol_path_equal(summary.path.getString(), target.path.c_str());
}

static int
ged_obol_append_deferred_target(
    std::vector<ged_obol_deferred_source_target> &targets,
    const ged_obol_deferred_source_target &target)
{
    if (target.instanceKey.empty() || target.path.empty())
	return 0;
    for (ged_obol_deferred_source_target &existing : targets) {
	if (existing.primaryScene == target.primaryScene &&
	    existing.drawMode == target.drawMode &&
	    existing.instanceKey == target.instanceKey) {
	    if (existing.sourceRoutingId != target.sourceRoutingId &&
		target.sourceRoutingId) {
		existing = target;
		return 1;
	    }
	    return 0;
	}
    }
    targets.push_back(target);
    return 1;
}

static int
ged_obol_start_deferred_realization_targets(
    ged_obol_progressive_provider_data *data,
    BObolViewController *controller,
    const std::vector<ged_obol_deferred_source_target> &targets)
{
    if (!data || !controller || targets.empty())
	return 0;
    BObolSceneController *scene = controller->getSceneController();
    BObolSceneController *primaryScene = ged_draw_obol_scene_controller(
	data->gedp);
    if (!scene && !primaryScene) {
	bu_log("Obol deferred realization has no attached scene controller\n");
	return 0;
    }
    if (!scene)
	scene = primaryScene;

    std::shared_ptr<ged_obol_deferred_realization_job> job =
	std::make_shared<ged_obol_deferred_realization_job>();
    for (const ged_obol_deferred_source_target &target : targets) {
	BObolSceneController *owner = target.primaryScene ? primaryScene : scene;
	if (!owner)
	    continue;
	SoBRLDatabaseSource *live = owner->findDatabaseSourceInstance(
	    target.instanceKey.c_str());
	const int representationMode =
	    ged_obol_database_representation_mode_from_ged(target.drawMode);
	BObolDatabaseSourceSummary liveSummary;
	if (!ged_obol_deferred_source_matches_target(live, target,
		representationMode, liveSummary)) {
	    bu_log("Obol deferred realization source '%s' was not found in "
		   "its captured %s scene\n", target.instanceKey.c_str(),
		   target.primaryScene ? "primary" : "view");
	    continue;
	}
	SbModernUtils::SoNodeRef live_owner(live);
	ged_obol_initialize_deferred_source_selection(data->gedp, owner, live);
	live = static_cast<SoBRLDatabaseSource *>(live_owner.get());
	if (owner->findDatabaseSourceInstance(target.instanceKey.c_str()) != live ||
	    !ged_obol_deferred_source_matches_target(live, target,
		representationMode, liveSummary))
	    continue;
	std::unique_ptr<ged_obol_deferred_realization_item> item(
	    new ged_obol_deferred_realization_item);
	item->sourceStamp = live->captureRealizationStamp();
	item->source = live->createDetachedRealizationTemplate();
	item->snapshotSourceDatabase =
	    live->createDetachedRealizationSnapshot(&item->snapshotPath);
	if (!item->source || !item->snapshotSourceDatabase) {
	    bu_log("Obol deferred realization could not capture source '%s'\n",
		target.instanceKey.c_str());
	    return 0;
	}
	/* Capture view policy separately from source admission: a camera change
	 * may need a CSG successor while this producer remains useful. The detached
	 * Coin source becomes worker-exclusive after start(); the GUI streaming
	 * pump must not read it again until the job's release-published terminal
	 * state makes final adoption safe. */
	item->launchPolicy =
	    ged_obol_database_source_policy_snapshot(item->source);
	if (ged_obol_timing_enabled())
	    bu_log("[obol-timing] launch deferred source: key=%s "
		"scale=%.9g csg=%d mesh=%d\n",
		target.instanceKey.c_str(),
		static_cast<double>(item->launchPolicy.viewScale),
		item->launchPolicy.csgLodEnabled ? 1 : 0,
		item->launchPolicy.meshLodEnabled ? 1 : 0);
	item->drawMode = target.drawMode;
	item->primaryScene = target.primaryScene;
	item->allowWireFallback =
	    data->deferred_appearance.strict_fallback ? FALSE : TRUE;
	item->stream = std::make_shared<BObolCompactOccurrenceStream>();
	job->items.push_back(std::move(item));
    }
    if (job->items.empty())
	return 0;
    if (!job->start()) {
	bu_log("Obol deferred realization worker could not be started\n");
	for (const auto &item : job->items) {
	    BObolSceneController *owner = item->primaryScene ?
		primaryScene : scene;
	    const char *instanceKey = item->source ?
		item->source->instanceKey.getValue().getString() : NULL;
	    if (!owner || !instanceKey || !instanceKey[0])
		continue;
	    SoBRLDatabaseSource *live = owner->findDatabaseSourceInstance(
		instanceKey);
	    if (!live || live->getCompactSourceRoutingId() !=
		    item->sourceStamp.sourceRoutingId())
		continue;
	    (void)owner->setDatabaseSourceInstanceRealizationState(
		instanceKey, SoBRLDatabaseSource::FAILED,
		0, 0, SoBRLDatabaseSource::STALE_SOURCE,
		"deferred realization worker could not be started");
	}
	return 0;
    }
    if (data->deferred_job) {
	/* A second deferred mode or exact scene owner is additive.  Its
	 * realization must not cancel an earlier job, otherwise a mixed
	 * shaded/wire or shared/independent draw can remain at its root proxy. */
	data->pending_jobs.push_back(data->deferred_job);
    }
    data->deferred_job = job;
    return 1;
}

int
ged_obol_start_deferred_realization(
    ged_obol_progressive_provider_data *data,
    BObolViewController *controller, int drawMode)
{
    if (!data || !controller || data->deferred_paths.empty())
	return 0;

    BObolSceneController *scene = controller->getSceneController();
    BObolSceneController *primaryScene = ged_draw_obol_scene_controller(
	data->gedp);
    if (!scene && !primaryScene)
	return 0;
    if (!scene)
	scene = primaryScene;

    const int independent = ged_obol_view_scope_is_independent(data->view_ctx);
    std::vector<ged_obol_deferred_source_target> targets;
    for (const std::string &path : data->deferred_paths) {
	const std::string key = ged_obol_database_source_instance_key_for_mode(
	    data->view_ctx, path.c_str(), drawMode);
	SoBRLDatabaseSource *live = NULL;
	SbBool primary = FALSE;
	/* Independent view-local ownership is authoritative when present.  A
	 * shared endpoint instead prefers the primary scene.  The exact-key-only
	 * fallback is important: path matching here would alias two owners. */
	if (independent && scene) {
	    live = scene->findDatabaseSourceInstance(key.c_str());
	    primary = live && scene == primaryScene ? TRUE : FALSE;
	}
	if (!live && primaryScene) {
	    live = primaryScene->findDatabaseSourceInstance(key.c_str());
	    primary = live ? TRUE : FALSE;
	}
	if (!live && !independent && scene && scene != primaryScene)
	    live = scene->findDatabaseSourceInstance(key.c_str());
	if (!live) {
	    bu_log("Obol deferred realization source '%s' was not found\n",
		key.c_str());
	    continue;
	}
	ged_obol_deferred_source_target target;
	target.instanceKey = live->instanceKey.getValue().getString();
	target.path = live->path.getValue().getString();
	target.drawMode = drawMode;
	target.primaryScene = primary;
	target.sourceRoutingId = live->getCompactSourceRoutingId();
	(void)ged_obol_append_deferred_target(targets, target);
    }
    return ged_obol_start_deferred_realization_targets(data, controller,
	targets);
}

static int
ged_obol_csg_view_policy_differs(
    const BObolDatabaseSourceSummary &summary,
    const ged_obol_view_lod_policy_state &policy)
{
    if (!summary.realizationViewDependent ||
	!summary.realizationCsgLodEnabled || !policy.valid)
	return 0;

    const auto float_differs = [](float lhs, float rhs) {
	const float scale = std::max(1.0f,
	    std::max(static_cast<float>(fabs(lhs)),
		static_cast<float>(fabs(rhs))));
	return static_cast<float>(fabs(lhs - rhs)) > 1.0e-6f * scale;
    };

    return summary.realizationViewDependent !=
		(policy.viewDependent ? TRUE : FALSE) ||
	   summary.realizationCsgLodEnabled !=
		(policy.csgLodEnabled ? TRUE : FALSE) ||
	   summary.realizationMeshLodEnabled !=
		(policy.meshLodEnabled ? TRUE : FALSE) ||
	   float_differs(summary.realizationViewScale, policy.viewScale) ||
	   float_differs(summary.realizationLodScale, policy.lodScale) ||
	   summary.realizationViewWidth != policy.viewWidth ||
	   summary.realizationViewHeight != policy.viewHeight ||
	   summary.realizationBotThreshold != policy.botThreshold ||
	   float_differs(summary.realizationCurveScale, policy.curveScale) ||
	   float_differs(summary.realizationPointScale, policy.pointScale);
}

static int
ged_obol_view_policy_differs(
    const ged_obol_view_lod_policy_state &left,
    const ged_obol_view_lod_policy_state &right)
{
    if (!left.valid || !right.valid)
	return left.valid != right.valid;

    const auto float_differs = [](float lhs, float rhs) {
	const float scale = std::max(1.0f,
	    std::max(static_cast<float>(fabs(lhs)),
		static_cast<float>(fabs(rhs))));
	return static_cast<float>(fabs(lhs - rhs)) > 1.0e-6f * scale;
    };

    return left.viewDependent != right.viewDependent ||
	left.csgLodEnabled != right.csgLodEnabled ||
	left.meshLodEnabled != right.meshLodEnabled ||
	float_differs(left.viewScale, right.viewScale) ||
	float_differs(left.lodScale, right.lodScale) ||
	left.viewWidth != right.viewWidth ||
	left.viewHeight != right.viewHeight ||
	left.botThreshold != right.botThreshold ||
	float_differs(left.curveScale, right.curveScale) ||
	float_differs(left.pointScale, right.pointScale);
}

/*
 * CSG curve realization is the one retained source payload whose geometry is
 * genuinely a function of view scale.  PoP mesh arrays are immutable assets:
 * their active prefix is selected by the view and must never be rebuilt here.
 *
 * A camera can reach its final scale after a cold source worker has started
 * (deferred autoview is the common case).  Preserve the currently drawable
 * compact registry, coalesce motion until the quiet-view boundary, and then
 * replace only sources whose CSG policy snapshot no longer describes the
 * current view.  An in-flight realization is useful work, especially during
 * cold PoP population: let it publish before starting a view-policy
 * successor.  The successor then reuses its immutable mesh assets and only
 * regenerates genuinely view-dependent CSG.  This is intentionally an
 * allocation/realization operation, not a scene clear: old geometry remains
 * valid until streamed replacements arrive.
 */
static int
ged_obol_retarget_quiet_view_csg(
    ged_obol_progressive_provider_data *data,
    BObolViewController *controller)
{
    if (!data || !data->gedp || !data->view_ctx || !controller)
	return 0;

    BObolSceneController *view_scene = controller->getSceneController();
    BObolSceneController *primary_scene =
	ged_draw_obol_scene_controller(data->gedp);
    if (!view_scene && !primary_scene)
	return 0;

    const ged_obol_view_lod_policy_state policy =
	ged_obol_view_lod_policy_state_for_source(data->gedp, data->view_ctx);
    if (!policy.valid || !policy.viewDependent || !policy.csgLodEnabled) {
	data->deferred_retarget_targets.clear();
	return 0;
    }

    BObolLodConvergenceStatus convergence;
    controller->getLodConvergenceStatus(convergence);
    const bool quiet = convergence.phase !=
	BOBOL_LOD_CONVERGENCE_INTERACTIVE;

    std::unordered_set<std::string> active_instances;
    const auto collect_active = [&active_instances, data, view_scene,
	primary_scene, &policy, quiet](
	const std::shared_ptr<ged_obol_deferred_realization_job> &job) {
	if (!job)
	    return;
	for (const std::unique_ptr<ged_obol_deferred_realization_item> &item :
	     job->items) {
	    if (item) {
		const char *instanceKey = item->sourceStamp.sourceInstanceKey().getString();
		std::string identity(item->primaryScene ? "primary:" : "view:");
		identity += instanceKey;
		active_instances.insert(identity);
		if (!ged_obol_view_policy_differs(item->launchPolicy, policy))
		    continue;
		BObolSceneController *owner = item->primaryScene ?
		    primary_scene : view_scene;
		SoBRLDatabaseSource *source = owner ?
		    owner->findDatabaseSourceInstance(instanceKey) :
		    NULL;
		if (!source || !source->matchesRealizationStamp(item->sourceStamp))
		    continue;
		ged_obol_deferred_source_target target;
		target.instanceKey = instanceKey;
		target.path = item->sourceStamp.sourcePath().getString();
		target.drawMode = item->drawMode;
		target.primaryScene = item->primaryScene;
		target.sourceRoutingId = item->sourceStamp.sourceRoutingId();
		const int recorded = ged_obol_append_deferred_target(
		    data->deferred_retarget_targets, target);
		if (recorded && ged_obol_timing_enabled())
		    bu_log("[obol-timing] record active CSG retarget: key=%s "
			"scale=%.9g->%.9g quiet=%d\n",
			instanceKey,
			static_cast<double>(item->launchPolicy.viewScale),
			static_cast<double>(policy.viewScale), quiet ? 1 : 0);
	    }
	}
    };
    collect_active(data->deferred_job);
    for (const std::shared_ptr<ged_obol_deferred_realization_job> &job :
	 data->pending_jobs)
	collect_active(job);

    /* Motion may update the live source policy while an old-policy worker is
     * running.  Recording the immutable obligation is cheap and must happen
     * during motion; generation of its successor remains coalesced at the
     * quiet boundary. */
    if (!quiet)
	return 0;

    std::vector<ged_obol_deferred_source_target> targets;
    /* Fulfill exact retarget obligations recorded before an old-policy
     * producer was adopted.  The routing ID prevents a same-key replacement
     * source from inheriting an obligation which belongs to an older object
     * lifetime. */
    std::vector<ged_obol_deferred_source_target> waiting_targets;
    for (ged_obol_deferred_source_target target :
	 data->deferred_retarget_targets) {
	BObolSceneController *owner = target.primaryScene ? primary_scene :
	    view_scene;
	if (!owner)
	    continue;
	SoBRLDatabaseSource *source = owner->findDatabaseSourceInstance(
	    target.instanceKey.c_str());
	if (!source || (target.sourceRoutingId &&
	    source->getCompactSourceRoutingId() != target.sourceRoutingId))
	    continue;
	std::string identity(target.primaryScene ? "primary:" : "view:");
	identity += target.instanceKey;
	if (active_instances.find(identity) != active_instances.end()) {
	    (void)ged_obol_append_deferred_target(waiting_targets, target);
	    continue;
	}
	BObolDatabaseSourceSummary summary;
	if (!source->hasCompactInstanceIndex() ||
	    !source->getSummary(summary) || !summary.valid ||
	    !summary.hasViewDependentCsgGeometry ||
	    summary.representationMode ==
		SoBRLDatabaseSource::REPRESENTATION_EVAL_WIRE ||
	    summary.representationMode ==
		SoBRLDatabaseSource::REPRESENTATION_EVAL_POINTS ||
	    !ged_obol_database_source_instance_in_scope(summary,
		data->view_ctx))
	{
	    if (ged_obol_timing_enabled())
		bu_log("[obol-timing] discard queued CSG retarget: key=%s "
		    "compact=%d view-csg=%d valid=%d\n",
		    target.instanceKey.c_str(),
		    source->hasCompactInstanceIndex() ? 1 : 0,
		    summary.hasViewDependentCsgGeometry ? 1 : 0,
		    summary.valid ? 1 : 0);
	    continue;
	}
	const int changed = ged_obol_apply_view_lod_policy(data->gedp,
	    data->view_ctx, owner, target.instanceKey.c_str());
	if (changed <= 0)
	    (void)owner->markDatabaseSourceInstanceStale(
		target.instanceKey.c_str(), SoBRLDatabaseSource::STALE_VIEW);
	(void)ged_obol_append_deferred_target(targets, target);
    }
    data->deferred_retarget_targets.swap(waiting_targets);

    std::vector<BObolSceneController *> scenes;
    if (primary_scene)
	scenes.push_back(primary_scene);
    if (view_scene && view_scene != primary_scene)
	scenes.push_back(view_scene);
    for (BObolSceneController *scene : scenes) {
	const int source_count = scene->getDatabaseSourceCount();
	for (int i = 0; i < source_count; i++) {
	    SoBRLDatabaseSource *source = scene->getDatabaseSource(i);
	    BObolDatabaseSourceSummary summary;
	    if (!source || !source->hasCompactInstanceIndex() ||
		!scene->getDatabaseSourceSummary(i, summary) ||
		!summary.valid || summary.instanceKey.getLength() == 0 ||
		summary.representationMode ==
		    SoBRLDatabaseSource::REPRESENTATION_EVAL_WIRE ||
		summary.representationMode ==
		    SoBRLDatabaseSource::REPRESENTATION_EVAL_POINTS ||
		!ged_obol_database_source_instance_in_scope(summary,
		    data->view_ctx) ||
		!summary.realizationViewDependent ||
		!summary.realizationCsgLodEnabled)
		continue;

	    std::string active_identity(
		scene == primary_scene ? "primary:" : "view:");
	    active_identity += summary.instanceKey.getString();
	    const int active = active_instances.find(active_identity) !=
		active_instances.end();
	    if (!active && !summary.hasViewDependentCsgGeometry)
		continue;
	    const int differs =
		ged_obol_csg_view_policy_differs(summary, policy);
	    const int retry = !differs && summary.stale &&
		(summary.staleReason & SoBRLDatabaseSource::STALE_VIEW) &&
		!active;
	    if (!differs && !retry)
		continue;
	/* Do not invalidate the live admission stamp while its detached
	 * producer is still useful.  Record the exact source lifetime because
	 * view synchronization may update the policy fields before adoption,
	 * making a later comparison alone insufficient. */
	    if (active) {
		ged_obol_deferred_source_target target;
		target.instanceKey = summary.instanceKey.getString();
		target.path = summary.path.getString();
		target.drawMode =
		    ged_obol_database_source_summary_ged_mode(summary);
		target.primaryScene = scene == primary_scene ? TRUE : FALSE;
		target.sourceRoutingId = source->getCompactSourceRoutingId();
		const int recorded = ged_obol_append_deferred_target(
		    data->deferred_retarget_targets, target);
		if (recorded && ged_obol_timing_enabled())
		    bu_log("[obol-timing] defer active CSG retarget: key=%s "
			"view-csg=%d scale=%.9g->%.9g\n",
			summary.instanceKey.getString(),
			summary.hasViewDependentCsgGeometry ? 1 : 0,
			static_cast<double>(summary.realizationViewScale),
			static_cast<double>(policy.viewScale));
		continue;
	    }

	    if (differs) {
		if (getenv("BOBOL_DRAW_TIMING"))
		    bu_log("[obol-timing] retarget quiet CSG source: key=%s "
			   "path=%s mode=%d scale=%.9g->%.9g\n",
			   summary.instanceKey.getString(),
			   summary.path.getString(),
			   summary.representationMode,
			   static_cast<double>(
			       summary.realizationViewScale),
			   static_cast<double>(policy.viewScale));
		const int changed = ged_obol_apply_view_lod_policy(
		    data->gedp, data->view_ctx, scene,
		    summary.instanceKey.getString());
		if (changed <= 0)
		    continue;
	    }
	    ged_obol_deferred_source_target target;
	    target.instanceKey = summary.instanceKey.getString();
	    target.path = summary.path.getString();
	    target.drawMode = ged_obol_database_source_summary_ged_mode(summary);
	    target.primaryScene = scene == primary_scene ? TRUE : FALSE;
	    target.sourceRoutingId = source->getCompactSourceRoutingId();
	    (void)ged_obol_append_deferred_target(targets, target);
	}
    }

    if (targets.empty())
	return 0;

    data->deferred_refine_stage = 1;
    if (!ged_obol_start_deferred_realization_targets(data, controller,
	targets)) {
	data->deferred_refine_stage = 3;
	data->deferred_paths.clear();
	return 0;
    }

    controller->markProgressiveWorkPending();
    return 1;
}

struct ged_obol_deferred_descendant_retirement {
    struct Source {
	std::string instanceKey;
	std::string parentInstanceKey;
	uint64_t routingId = 0;
	std::vector<size_t> ancestors;
	bool root = false;
	bool descendant = false;
    };
    std::vector<Source> sources;
};

static ged_obol_deferred_descendant_retirement
ged_obol_capture_database_source_descendants(
    BObolSceneController *scene,
    const std::string &root_instance_key)
{
    ged_obol_deferred_descendant_retirement retirement;
    if (!scene || root_instance_key.empty())
	return retirement;

    /* Proxy-frontier sources are independent scene nodes, but their hierarchy
     * key records which deferred root owns them. Capture exact object lifetimes
     * before terminal callbacks, so later callback insertions or replacements
     * are not mistaken for obsolete proxy work. */
    const int source_count = scene->getDatabaseSourceCount();
    retirement.sources.reserve(size_t(source_count));
    if (ged_obol_timing_enabled()) {
	bu_log("[obol-timing] retire proxy descendants: root=%s sources=%d\n",
	    root_instance_key.c_str(), source_count);
	for (int i = 0; i < source_count; i++) {
	    BObolDatabaseSourceSummary summary;
	    if (!scene->getDatabaseSourceSummary(i, summary) || !summary.valid)
		continue;
	    bu_log("[obol-timing] scene source: key=%s parent=%s path=%s "
		"meshes=%d shapes=%d\n",
		summary.instanceKey.getString(),
		summary.parentInstanceKey.getString(),
		summary.path.getString(), summary.realizedMeshCount,
		summary.realizedShapeCount);
	}
    }
    std::unordered_map<std::string, size_t> identities;
    const size_t ambiguous = std::numeric_limits<size_t>::max();
    for (int i = 0; i < source_count; ++i) {
	SoBRLDatabaseSource *source = scene->getDatabaseSource(i);
	BObolDatabaseSourceSummary summary;
	if (!source || !source->getSummary(summary) || !summary.valid ||
	    summary.instanceKey.getLength() == 0)
	    continue;
	ged_obol_deferred_descendant_retirement::Source captured;
	captured.instanceKey = summary.instanceKey.getString();
	captured.parentInstanceKey = summary.parentInstanceKey.getString();
	captured.routingId = source->getCompactSourceRoutingId();
	captured.root = captured.instanceKey == root_instance_key;
	const size_t index = retirement.sources.size();
	retirement.sources.push_back(std::move(captured));
	auto inserted = identities.emplace(
	    retirement.sources.back().instanceKey, index);
	if (!inserted.second)
	    inserted.first->second = ambiguous;
    }

    int found = 1;
    while (found) {
	found = 0;
	for (auto &source : retirement.sources) {
	    if (source.root || source.descendant ||
		source.parentInstanceKey.empty())
		continue;
	    const auto parent = identities.find(source.parentInstanceKey);
	    if (parent == identities.end() || parent->second == ambiguous)
		continue;
	    const auto &owner = retirement.sources[parent->second];
	    if (!owner.root && !owner.descendant)
		continue;
	    source.ancestors = owner.ancestors;
	    source.ancestors.push_back(parent->second);
	    source.descendant = true;
	    found = 1;
	}
    }
    return retirement;
}

static int
ged_obol_remove_database_source_descendants(
    BObolSceneController *scene,
    const ged_obol_deferred_descendant_retirement &retirement)
{
    if (!scene || retirement.sources.empty())
	return 0;

    const auto current = [scene](
	const ged_obol_deferred_descendant_retirement::Source &source) {
	SoBRLDatabaseSource *node = scene->findDatabaseSourceInstance(
	    source.instanceKey.c_str());
	if (!node || node->getCompactSourceRoutingId() != source.routingId)
	    return false;
	BObolDatabaseSourceSummary summary;
	return node->getSummary(summary) && summary.valid &&
	    source.parentInstanceKey == summary.parentInstanceKey.getString();
    };

    std::vector<size_t> descendants;
    descendants.reserve(retirement.sources.size());
    for (size_t i = 0; i < retirement.sources.size(); ++i)
	if (retirement.sources[i].descendant)
	    descendants.push_back(i);
    std::stable_sort(descendants.begin(), descendants.end(),
	[&retirement](size_t left, size_t right) {
	    return retirement.sources[left].ancestors.size() >
		retirement.sources[right].ancestors.size();
	});

    int removed = 0;
    for (size_t index : descendants) {
	const auto &source = retirement.sources[index];
	if (!current(source))
	    continue;
	bool accepted = true;
	for (size_t ancestor : source.ancestors)
	    accepted = accepted && current(retirement.sources[ancestor]);
	if (accepted && scene->removeDatabaseSourceInstance(
		source.instanceKey.c_str()) > 0)
	    ++removed;
    }
    return removed;
}

static int ged_obol_apply_stream_coverage_bounds(
    BObolSceneController *scene,
    const char *sourceInstanceKey,
    const BObolSourceRealizationStamp &stamp,
    BObolCompactOccurrenceStream *stream,
    bool &notificationAllocationFailed);
static int ged_obol_certify_stream_contract(
    BObolSceneController *scene,
    const char *sourceInstanceKey,
    const BObolSourceRealizationStamp &stamp,
    BObolCompactOccurrenceStream *stream);

static void ged_obol_fail_stream_delivery(
    ged_obol_deferred_realization_item &item,
    BObolSceneController *scene, const char *sourceInstanceKey,
    const char *diagnostic);

static int
ged_obol_publish_deferred_realization(
    ged_obol_progressive_provider_data *data,
    BObolViewController *controller,
    const std::shared_ptr<ged_obol_deferred_realization_job> &job)
{
    if (!data || !data->gedp || !controller || !job)
	return 0;
    if (job->stateValue() !=
	ged_obol_deferred_realization_job::COMPLETE)
	return 0;

    BObolSceneController *scene = controller->getSceneController();
    BObolSceneController *primaryScene = ged_draw_obol_scene_controller(
	data->gedp);
    if (!scene && !primaryScene)
	return 0;
    if (!scene)
	scene = primaryScene;
    int changedSources = 0;
    for (size_t i = 0; i < job->items.size(); ++i) {
	const auto &item = job->items[i];
	/* Cancellation retires this delivery, including memory denial and
	 * supersession. Other current items in the batch remain publishable. */
	if (!item || !item->stream || item->stream->isCancelled())
	    continue;
	BObolSourceRealizationItemResult realization_result;
	if (!job->realization || !job->realization->itemResult(i, realization_result) ||
	    realization_result.state != BOBOL_SOURCE_REALIZATION_COMPLETE ||
	    !realization_result.source)
	    continue;
	const char *instanceKey = item->sourceStamp.sourceInstanceKey().getString();
	BObolSceneController *itemScene = item->primaryScene ?
	    primaryScene : scene;
	SoBRLDatabaseSource *live = itemScene ?
	    itemScene->findDatabaseSourceInstance(instanceKey) :
	    NULL;
	if (!live || !live->matchesRealizationStamp(item->sourceStamp))
	    continue;
	int adopted_count = 0;
	SbBool adoptionCommitted = FALSE;
	ged_obol_deferred_descendant_retirement primaryRetirement;
	ged_obol_deferred_descendant_retirement sceneRetirement;
	try {
	    if (primaryScene)
		primaryRetirement = ged_obol_capture_database_source_descendants(
		    primaryScene, instanceKey);
	    if (scene && scene != primaryScene)
		sceneRetirement = ged_obol_capture_database_source_descendants(
		    scene, instanceKey);
	    adopted_count = itemScene->adoptDatabaseSourceInstanceRealization(
		instanceKey,
		item->sourceStamp, realization_result.source, TRUE, item->stream,
		&adoptionCommitted);
	} catch (const std::bad_alloc &) {
	    if (!adoptionCommitted) {
		ged_obol_fail_stream_delivery(*item, itemScene, instanceKey,
		    "insufficient memory to adopt completed source");
		++changedSources;
		continue;
	    }
	    /* The terminal state and scene effects are already current. Treat a
	     * notification allocation failure as delivery of that commit; marking
	     * it failed here would overwrite an observer's later replacement. */
	    adopted_count = 1;
	    bu_log("Obol deferred realization observer allocation failed after "
		"the source commit for %s\n", instanceKey);
	}
	if (ged_obol_timing_enabled() &&
	    item->streamMergedOccurrences) {
	    bu_log("[obol-timing] stream: merged occurrences %8.1f ms "
		   "(n=%zu)\n",
		item->streamMergeMicroseconds / 1000.0,
		item->streamMergedOccurrences);
	}
	if (ged_obol_timing_enabled())
	    bu_log("[obol-timing] deferred adoption for %s: n=%d\n",
		instanceKey, adopted_count);
	if (adopted_count > 0) {
	    ++changedSources;
	    if (ged_obol_timing_enabled()) {
		const SbBool warm_manifest = realization_result.warmManifest;
		const SbBool warm_census = item->stream &&
		    item->stream->hasWarmCensusComplete();
		const SbBool manifest_stored = realization_result.manifestStored;
		bu_log("[obol-timing] deferred manifest: %s n=%d\n",
		    warm_manifest ? "warm-reused" :
		    (warm_census ? "warm-census-reused" :
		    (manifest_stored ?
			"worker-stored" : "worker-store-failed")),
		    adopted_count);
	    }
	    SoBRLDatabaseSource *accepted =
		itemScene->findDatabaseSourceRoutingId(
		    item->sourceStamp.sourceRoutingId());
	    if (!accepted || itemScene->findDatabaseSourceInstance(instanceKey) !=
		    accepted)
		continue;
	    if (ged_obol_timing_enabled()) {
		BObolDatabaseSourceSummary acceptedSummary;
		(void)accepted->getSummary(acceptedSummary);
		bu_log("[obol-timing] deferred accepted: key=%s status=%d "
		    "stale=%d compact=%d registry=%d valid=%d\n",
		    instanceKey, acceptedSummary.realizationStatus,
		    acceptedSummary.stale ? 1 : 0,
		    accepted->hasCompactInstanceIndex() ? 1 : 0,
		    accepted->isCompactOccurrenceRegistry() ? 1 : 0,
		    acceptedSummary.valid ? 1 : 0);
	    }
	    /* A per-view worker can realize a synchronized scene while the
	     * structural frontier is owned by the primary scene.  Retire matching
	     * proxies from both; either side may be the adopted live source. */
	    if (primaryScene)
		(void)ged_obol_remove_database_source_descendants(primaryScene,
		    primaryRetirement);
	    if (scene && scene != primaryScene)
		(void)ged_obol_remove_database_source_descendants(scene,
		    sceneRetirement);
	}
    }
    return changedSources;
}

/* A streamed merge is an atomic scene mutation, so the controller's time
 * budget can only be checked between batches.  Keep each batch bounded even
 * when a caller explicitly removes the total item cap: workers can fill a
 * queue while the GUI is busy, and draining that entire backlog in one paint
 * turns "progressive" work into a multi-second input stall. */
/* One provider is normally one large retained root.  Small fixed quanta made
 * the host timer, rather than actual work, the throughput limit, while large
 * adaptive quanta let scene-map growth monopolize an event-loop turn.  Start
 * at 128 records and adapt between 16 and 512; cheap streams still consume
 * successive batches until their pump-wide time allowance expires. */
static const size_t GED_OBOL_STREAM_BATCH_QUANTUM_MAX = 512;
static const double GED_OBOL_TIMING_STALL_MILLISECONDS = 25.0;

/*
 * A compact registry's derived union is useful while no stronger information
 * exists, but it is not the autoview contract.  Structural and mesh records
 * may use asset-local bounds plus placement transforms, and they arrive in a
 * renderer-dependent order.  Recomputing sourceBounds from each partial
 * registry therefore made a warm, fast renderer occasionally frame a
 * different extent than a cold or slower renderer.
 *
 * The realization stream publishes one immutable path-scoped coverage bound.
 * Once available, keep that value authoritative across every incremental
 * merge and final detached adoption.  setSourceBoundsState stores source-local
 * bounds; getEffectiveSourceBounds applies the source placement exactly once.
 */
static int
ged_obol_apply_stream_coverage_bounds(
    BObolSceneController *scene,
    const char *sourceInstanceKey,
    const BObolSourceRealizationStamp &stamp,
    BObolCompactOccurrenceStream *stream,
    bool &notificationAllocationFailed)
{
    if (!scene || !sourceInstanceKey || !sourceInstanceKey[0] || !stream)
	return 0;
    SoBRLDatabaseSource *source = scene->findDatabaseSourceInstance(
	sourceInstanceKey);
    if (!source || !source->matchesRealizationStamp(stamp))
	return 0;

    SbBox3f bounds;
    if (!stream->getCoverageBounds(bounds) || bounds.isEmpty())
	return 0;

    SbBool publicationCommitted = FALSE;
    try {
	return scene->setDatabaseSourceInstanceBoundsState(sourceInstanceKey, TRUE,
	    bounds.getMin(), bounds.getMax(),
	    stream->hasCoverageBoundsComplete() ? TRUE : FALSE,
	    &publicationCommitted);
    } catch (const std::bad_alloc &) {
	if (!publicationCommitted)
	    throw;
	notificationAllocationFailed = true;
	return 1;
    }
}

static int
ged_obol_certify_stream_contract(
    BObolSceneController *scene,
    const char *sourceInstanceKey,
    const BObolSourceRealizationStamp &stamp,
    BObolCompactOccurrenceStream *stream)
{
    if (!scene || !sourceInstanceKey || !sourceInstanceKey[0] || !stream)
	return 0;
    const size_t expectedCount = stream->getExpectedCount();
    if (!expectedCount)
	return 0;
    BObolCompactSourceProfile profile;
    const BObolCompactSourceProfile *certifiedProfile =
	stream->getSourceProfile(profile) ? &profile : nullptr;
    return scene->certifyDatabaseSourceInstanceCompactStream(
	sourceInstanceKey, stamp, expectedCount, certifiedProfile);
}

static void
ged_obol_fail_stream_delivery(ged_obol_deferred_realization_item &item,
    BObolSceneController *scene, const char *sourceInstanceKey,
    const char *diagnostic)
{
    item.stream->requestCancel();
    if (!scene || !sourceInstanceKey || !sourceInstanceKey[0])
	return;
    SoBRLDatabaseSource *source = scene->findDatabaseSourceInstance(
	sourceInstanceKey);
    if (!source || source->getCompactSourceRoutingId() !=
	    item.sourceStamp.sourceRoutingId())
	return;
    /* Keep retained geometry and immutable discovery facts, but retire the
     * failed realization as work. Its absent leaves cannot arrive from this
     * cancelled stream; a fresh draw can retry with a new source. */
    (void)scene->setDatabaseSourceInstanceRealizationState(sourceInstanceKey,
	SoBRLDatabaseSource::FAILED, 0, 0,
	SoBRLDatabaseSource::STALE_SOURCE, diagnostic);
}

static int
ged_obol_merge_stream_batch(
    BObolSceneController *scene,
    const char *sourceInstanceKey,
    const BObolSourceRealizationStamp &stamp,
    const std::vector<BObolCompactOccurrence> &batch,
    bool &notificationAllocationFailed,
    size_t reserveCapacity = 0)
{
    SbBool batchCompleted = FALSE;
    try {
	return scene->mergeDatabaseSourceInstanceCompactOccurrences(
	    sourceInstanceKey, stamp, batch, TRUE, &batchCompleted,
	    reserveCapacity);
    } catch (const std::bad_alloc &) {
	if (!batchCompleted)
	    throw;
	/* The complete batch and frame effects precede notification. Preserve
	 * that delivery and let the caller continue with the remaining records. */
	notificationAllocationFailed = true;
	return 1;
    }
}

/* Drain completed per-leaf occurrences from every running realization job.
 * Returns 1 when source availability changes, including a terminal delivery
 * failure; sets *has_more when queued occurrences remain beyond this slice. */
static int
ged_obol_drain_streamed_realizations(
    ged_obol_progressive_provider_data *data,
    BObolViewController *controller,
    size_t max_items,
    uint64_t max_microseconds,
    int *has_more)
{
    if (!data || !controller)
	return 0;
    BObolSceneController *scene = controller->getSceneController();
    BObolSceneController *primaryScene = ged_draw_obol_scene_controller(
	data->gedp);
    if (!scene && !primaryScene)
	return 0;
    if (!scene)
	scene = primaryScene;

    std::vector<std::shared_ptr<ged_obol_deferred_realization_job>> jobs;
    if (data->deferred_job)
	jobs.push_back(data->deferred_job);
    for (const std::shared_ptr<ged_obol_deferred_realization_job> &job :
	 data->pending_jobs)
	jobs.push_back(job);

    const int64_t started = bu_gettime();
    const bool collectTiming = ged_obol_timing_enabled() != 0;
    const bool verboseTiming = collectTiming &&
	ged_obol_timing_verbose_enabled();
    size_t drained_count = 0;
    int changed = 0;
    for (const std::shared_ptr<ged_obol_deferred_realization_job> &job : jobs) {
	if (!job)
	    continue;
	const bool denyCompletedMerge = bobol_transaction_fault_requested(
	    BObolTransactionFaultPoint::SOURCE_STREAM_MERGE_AFTER_COMPLETION);
	const bool denyCompletedReserve = bobol_transaction_fault_requested(
	    BObolTransactionFaultPoint::SOURCE_STREAM_RESERVE_AFTER_COMPLETION);
	const bool denyPartialMerge = bobol_transaction_fault_requested(
	    BObolTransactionFaultPoint::SOURCE_STREAM_PARTIAL_MERGE_AFTER_COMPLETION);
	/* The fault exercises owner-thread denial after worker completion. The
	 * small regression stream fits without draining; ordinary execution does
	 * not delay either producer or consumer. */
	if ((denyCompletedMerge || denyCompletedReserve || denyPartialMerge) &&
	    job->stateValue() !=
	    ged_obol_deferred_realization_job::COMPLETE) {
	    if (has_more)
		*has_more = 1;
	    continue;
	}
	for (const std::unique_ptr<ged_obol_deferred_realization_item> &item :
	     job->items) {
	    if (!item || !item->stream || item->stream->isCancelled())
		continue;
	    BObolSceneController *itemScene = item->primaryScene ?
		primaryScene : scene;
	    const char *instanceKey = item->sourceStamp.sourceInstanceKey().getString();
	    SoBRLDatabaseSource *live = itemScene ?
		itemScene->findDatabaseSourceInstance(instanceKey) :
		NULL;
	    if (!live || !live->matchesRealizationStamp(item->sourceStamp)) {
		/* Do not read coverage metadata or wait to drain a stale queue.
		 * Per-stream cancellation stops this producer while preserving
		 * healthy siblings and lets terminal job retirement release storage. */
		item->stream->requestCancel();
		changed = 1;
		continue;
	    }
	    /* Exact coverage is a producer-certified fact and the priority lane
	     * coalesces to one current overview.  Publish that fact before draining
	     * so this same provider tick can finalize progressive autoview; waiting
	     * for full job adoption unnecessarily left a 150k cold scene at its
	     * pre-fit camera for tens of seconds. */
	    bool coverageNotificationAllocationFailed = false;
    const size_t expectedCount = item->stream->getExpectedCount();
    try {
		const int contractStatus = ged_obol_certify_stream_contract(
		    itemScene, instanceKey, item->sourceStamp,
		    item->stream.get());
		if (contractStatus < 0) {
		    ged_obol_fail_stream_delivery(*item, itemScene, instanceKey,
			"inconsistent compact-stream discovery contract");
		    changed = 1;
		    continue;
		}
		(void)ged_obol_apply_stream_coverage_bounds(itemScene, instanceKey,
		    item->sourceStamp, item->stream.get(),
		    coverageNotificationAllocationFailed);
	    } catch (const std::bad_alloc &) {
		ged_obol_fail_stream_delivery(*item, itemScene, instanceKey,
		    "insufficient memory to publish source coverage");
		changed = 1;
		bu_log("Obol draw realization stopped after memory exhaustion for %s\n",
		    instanceKey);
		continue;
	    }
	    if (coverageNotificationAllocationFailed)
		bu_log("Obol streamed realization observer allocation failed "
		    "after complete source coverage for %s\n", instanceKey);
	    live = itemScene->findDatabaseSourceInstance(instanceKey);
	    if (!live || !live->matchesRealizationStamp(item->sourceStamp)) {
		item->stream->requestCancel();
		changed = 1;
		continue;
	    }

	    /* A provider budget is a per-pump contract, not a one-batch limit.
	     * Consume successive adaptive batches from this root while there is
	     * cheap work and budget left.  Returning after the first 256 records
	     * coupled realization throughput to paint cadence: an 80 ms OSMesa
	     * frame advanced a large root far more slowly than a 2 ms GL frame even
	     * though both had the same 4 ms owner-thread merge allowance. */
	    for (;;) {
		live = itemScene->findDatabaseSourceInstance(instanceKey);
		if (!live || !live->matchesRealizationStamp(item->sourceStamp)) {
		    item->stream->requestCancel();
		    changed = 1;
		    break;
		}
		size_t batch_cap = std::min(item->streamBatchQuantum,
		    GED_OBOL_STREAM_BATCH_QUANTUM_MAX);
		if (max_items) {
		    if (drained_count >= max_items) {
			if (has_more)
			    *has_more = 1;
			return changed;
		    }
		    batch_cap = std::min(batch_cap,
			max_items - drained_count);
		}
		if (max_microseconds &&
		    item->streamMergeMicrosecondsPerItem > 0.0) {
		    const int64_t elapsed = bu_gettime() - started;
		    const uint64_t consumed = elapsed > 0 ?
			static_cast<uint64_t>(elapsed) : 0;
		    const uint64_t remaining =
			consumed < max_microseconds ?
			max_microseconds - consumed : 0;
		    /* Leave headroom for map growth, notifications, and the
		     * controller epilogue.  One occurrence is the irreducible
		     * forward-progress unit if the estimate is sub-quantum. */
		    const double estimatedItems =
			0.70 * static_cast<double>(remaining) /
			item->streamMergeMicrosecondsPerItem;
		    const size_t timedCap = std::max<size_t>(
			1, static_cast<size_t>(estimatedItems));
		    /* Once this pump has made useful progress, do not spend the
		     * tail of its allowance on a geometric series of tiny atomic
		     * scene mutations.  The former 65,41,...,1 tail produced more
		     * than a thousand sub-16-record mutations in one 150k draw.
		     * Their fixed journal/notification cost bought almost no visual
		     * coverage and made the per-item estimate increasingly noisy.
		     * Yield to the host and begin the next slice at a useful quantum.
		     * The first batch of a slice still admits at least one record, so
		     * an unusually expensive occurrence cannot prevent progress. */
		    if (drained_count > 0 && timedCap < 16) {
			if (has_more)
			    *has_more = 1;
			return changed;
		    }
		    batch_cap = std::min(batch_cap, timedCap);
		}
		std::vector<BObolCompactOccurrence> batch;
		(void)item->stream->drain(batch, batch_cap);
		if (batch.empty())
		    break;
		const size_t batch_count = batch.size();
		drained_count += batch_count;
		const int64_t mergeStarted = bu_gettime();
		/* A realization stream is the authoritative payload for its exact
		 * source and producer policy.  Same-tier geometry is not necessarily
		 * equivalent: view-dependent CSG wire data deliberately remains a
		 * wire payload while its point density changes. */
		int mergedCount = 0;
		bool notificationAllocationFailed = false;
		const char *failureDiagnostic =
		    "insufficient memory to publish source overview";
		try {
		    /* The priority lane contributes at most one overview, first.
		     * Commit its bounded presentation before attempting population-
		     * sized leaf storage. Leaf denial must retain this newer extent. */
		    if (BU_STR_EQUAL(batch.front().summary.recordRole.getString(),
			    "lod-overview")) {
			std::vector<BObolCompactOccurrence> overview;
			overview.push_back(std::move(batch.front()));
			batch.erase(batch.begin());
			mergedCount = ged_obol_merge_stream_batch(itemScene,
			    instanceKey, item->sourceStamp, overview,
			    notificationAllocationFailed);
			live = itemScene->findDatabaseSourceInstance(instanceKey);
			if (!live || !live->matchesRealizationStamp(
				item->sourceStamp)) {
			    item->stream->requestCancel();
			    changed = 1;
			    batch.clear();
			}
		    }
		    if (!batch.empty()) {
			failureDiagnostic =
			    "insufficient memory to reserve source occurrences";
			if (denyCompletedReserve)
			    throw std::bad_alloc();
			failureDiagnostic =
			    "insufficient memory to merge source occurrences";
			if (denyCompletedMerge)
			    throw std::bad_alloc();
			mergedCount += ged_obol_merge_stream_batch(itemScene,
			    instanceKey, item->sourceStamp, batch,
			    notificationAllocationFailed, expectedCount);
		    }
		} catch (const std::bad_alloc &) {
		    /* Retain the useful partial population and exact overview rather
		     * than permitting an allocation failure to escape the GUI event
		     * loop. This realization failed to deliver the current draw;
		     * a later draw can retry from its fresh stream. */
		    ged_obol_fail_stream_delivery(*item, itemScene, instanceKey,
			failureDiagnostic);
		    changed = 1;
		    bu_log("Obol draw realization stopped after memory exhaustion for %s\n",
			instanceKey);
		    break;
		}
		if (notificationAllocationFailed)
		    bu_log("Obol streamed realization observer allocation failed "
			"after a complete batch for %s\n", instanceKey);
		if (mergedCount > 0) {
		    changed = 1;
		    if (collectTiming)
			item->streamMergedOccurrences +=
			    static_cast<size_t>(mergedCount);
		    if (verboseTiming)
			ged_obol_timing_log("stream: merged occurrence batch",
			    mergeStarted, (long)mergedCount);
		}
		const int64_t mergeElapsed = bu_gettime() - mergeStarted;
		if (mergeElapsed >= 0) {
		    if (collectTiming)
			item->streamMergeMicroseconds += mergeElapsed;
		    const double observed =
			static_cast<double>(mergeElapsed) /
			static_cast<double>(batch_count);
		    if (item->streamMergeMicrosecondsPerItem <= 0.0) {
			item->streamMergeMicrosecondsPerItem = observed;
		    } else if (observed >
			item->streamMergeMicrosecondsPerItem) {
			/* Hash-table growth and allocator consolidation are atomic
			 * outliers, not a new per-record slope.  Installing one such
			 * sample verbatim can reduce hundreds of subsequent batches
			 * to 16 records.  Bound upward adaptation so a sustained cost
			 * increase is learned within a few samples while an isolated
			 * rehash does not poison the rest of the stream. */
			item->streamMergeMicrosecondsPerItem = std::min(
			    observed,
			    2.0 * item->streamMergeMicrosecondsPerItem);
		    } else {
			/* Permit gradual recovery when later batches are cheaper. */
			item->streamMergeMicrosecondsPerItem =
			    0.875 * item->streamMergeMicrosecondsPerItem +
			    0.125 * observed;
		    }
		    const double targetMicroseconds =
			max_microseconds ?
			0.70 * static_cast<double>(max_microseconds) : 4000.0;
		    size_t targetItems = static_cast<size_t>(
			targetMicroseconds /
			std::max(0.001,
			    item->streamMergeMicrosecondsPerItem));
		    targetItems = std::max<size_t>(16, std::min(
			targetItems, GED_OBOL_STREAM_BATCH_QUANTUM_MAX));
		    /* Cost can fall sharply on warm records, but bounded growth keeps
		     * one cheap batch from scheduling a nonlinear next-frame jump. */
		    item->streamBatchQuantum = std::min(
			targetItems, std::max<size_t>(
			    16, item->streamBatchQuantum * 2));
		}
		const bool streamHasMore = !item->stream->isCancelled() &&
		    item->stream->size() > 0;
		if (has_more && streamHasMore)
		    *has_more = 1;
		const int64_t elapsed = bu_gettime() - started;
		if ((max_items && drained_count >= max_items) ||
		    (max_microseconds && elapsed >= 0 &&
		     static_cast<uint64_t>(elapsed) >= max_microseconds)) {
		    if (has_more)
			*has_more = 1;
		    return changed;
		}
		if (!streamHasMore)
		    break;
	    }
	}
    }
    return changed;
}

static bool
ged_obol_deferred_streams_pending(
    const std::shared_ptr<ged_obol_deferred_realization_job> &job)
{
    if (!job)
	return false;
    for (const std::unique_ptr<ged_obol_deferred_realization_item> &item :
	 job->items) {
	if (item && item->stream && !item->stream->isCancelled() &&
	    item->stream->size() > 0)
	    return true;
    }
    return false;
}

static void
ged_obol_source_preparation_progress(
    const std::shared_ptr<ged_obol_deferred_realization_job> &job,
    uint64_t &completed, uint64_t &total)
{
    if (!job)
	return;
    const int jobState = job->stateValue();
    const bool jobActive =
	jobState == ged_obol_deferred_realization_job::PENDING ||
	jobState == ged_obol_deferred_realization_job::RUNNING;
    for (const std::unique_ptr<ged_obol_deferred_realization_item> &item :
	 job->items) {
	if (!item || !item->stream)
	    continue;
	size_t itemCompleted = 0;
	size_t itemTotal = 0;
	item->stream->getPreparationWorkCount(itemCompleted, itemTotal);
	uint64_t completedValue = static_cast<uint64_t>(itemCompleted);
	uint64_t totalValue = static_cast<uint64_t>(itemTotal);
	/* Queued items that have not published their leaf denominator yet
	 * still represent pending work; reserve one unit so the HUD does not
	 * report N/N complete while remaining targets are still queued. */
	if (totalValue == 0 && jobActive && !item->stream->isCancelled()) {
	    completedValue = 0;
	    totalValue = 1;
	}
	completed = completedValue > UINT64_MAX - completed ? UINT64_MAX :
	    completed + completedValue;
	total = totalValue > UINT64_MAX - total ? UINT64_MAX :
	    total + totalValue;
    }
}

int
ged_obol_progressive_advance_provider(
    BObolViewController *controller,
    void *user_data,
    const BObolProgressiveOptions *options,
    BObolProgressiveStatus *status)
{
    /* Idle pumps are expected at frame cadence.  Logging thousands of 0.0 ms
     * samples obscures the stalls timing mode exists to expose and can itself
     * perturb interactive traces. */
    ged_obol_scoped_timer _pump_timer("provider: pump (total)",
	GED_OBOL_TIMING_STALL_MILLISECONDS);
    BObolProgressiveStatus local_status;
    if (status)
	local_status.providerCount = status->providerCount;

    ged_obol_progressive_provider_data *data =
	static_cast<ged_obol_progressive_provider_data *>(user_data);
    if (!controller || !data || !data->gedp)
	return -1;

    ged_obol_progressive_autoview_prune_targets(data);
    /* There is one production progression: compact per-leaf boxes followed by
     * streamed view-appropriate geometry.  A quiet camera-scale transition
     * may add a retained CSG replacement pass, but it never clears the
     * existing registry or rebuilds immutable PoP mesh data. */
    int has_pending_job =
	ged_obol_retarget_quiet_view_csg(data, controller) > 0 ? 1 : 0;
    ged_obol_cleanup_retired_jobs(data);

    /* Drain before retiring completed jobs.  A worker can finish between GUI
     * pumps with its final (or entire) occurrence set still queued.  Erasing
     * that job first discarded the stream whenever detached adoption was
     * rejected (for example after a harmless view-revision change), leaving
     * the live source permanently at its boxes. */
    int stream_more = 0;
    int refined =
	ged_obol_drain_streamed_realizations(data, controller,
	    options ? options->maxProviderItems : 0,
	    options ? options->maxProviderMicroseconds : 0, &stream_more) ?
	1 : 0;
    int source_inputs_changed = refined;
	/* Consume source-bound growth on the owner thread.  A cold source can
	 * publish a useful partial union well before its exact coverage bound;
	 * following that union gives immediate framing feedback during a long box
	 * population while the helper keeps the final exact fit authoritative. */
	if (data->pending_autoview) {
	    if (ged_obol_progressive_autoview_apply_source_bounds(
		    data->gedp, data->view_ctx, data)) {
		refined = 1;
	    }
	}
    /* Producer completion certifies the terminal extent.  Until that point,
     * finite source-bound growth can supply throttled provisional fits; the
     * completed-job and exact-proxy paths below retire the follow request. */
    for (std::vector<std::shared_ptr<ged_obol_deferred_realization_job>>::iterator
	    it = data->pending_jobs.begin(); it != data->pending_jobs.end();) {
	    const std::shared_ptr<ged_obol_deferred_realization_job> job = *it;
	    const int job_state = job ?
		job->stateValue() :
		ged_obol_deferred_realization_job::FAILED;
	    if (job_state == ged_obol_deferred_realization_job::PENDING ||
		job_state == ged_obol_deferred_realization_job::RUNNING) {
		has_pending_job = 1;
		++it;
		continue;
	    }
	    /* Completion means the producer is done, not that every completed
	     * occurrence has reached the live scene.  Keep draining at the
	     * provider's item/time budget before adopting the detached result.
	     * Otherwise a warm 50k-leaf manifest can finish between two GUI
	     * ticks and turn the next tick into one unbounded scene mutation. */
	    if (job_state == ged_obol_deferred_realization_job::COMPLETE &&
		ged_obol_deferred_streams_pending(job)) {
		has_pending_job = 1;
		++it;
		continue;
	    }
	if (job_state == ged_obol_deferred_realization_job::COMPLETE) {
	    const int published = ged_obol_publish_deferred_realization(data,
		controller, job);
	    refined += published;
	    source_inputs_changed += published;
	}
	    it = data->pending_jobs.erase(it);
	}
	if (data->deferred_refine_stage == 1) {
	    const int jobState = data->deferred_job ?
		data->deferred_job->stateValue() :
		ged_obol_deferred_realization_job::FAILED;
	    if (jobState == ged_obol_deferred_realization_job::PENDING ||
		jobState == ged_obol_deferred_realization_job::RUNNING) {
		has_pending_job = 1;
	    } else if (jobState ==
		    ged_obol_deferred_realization_job::COMPLETE &&
		ged_obol_deferred_streams_pending(data->deferred_job)) {
		has_pending_job = 1;
	} else {
	    if (jobState == ged_obol_deferred_realization_job::COMPLETE) {
		const int published = ged_obol_publish_deferred_realization(data,
		    controller, data->deferred_job);
		refined += published;
		source_inputs_changed += published;
		/* Terminal adoption remains the fallback publication witness when
		 * realization did not provide an exact nonempty coverage extent. */
		if (data->pending_autoview)
		    data->pending_autoview_bounds_complete = 1;
	    }
		data->deferred_refine_stage = 3;
		data->deferred_paths.clear();
		data->deferred_job.reset();
	    }
	}

    /* Cancelled or superseded workers remain provider-owned until they reach
     * a terminal state.  Completed cold-source staging leases transfer to the
     * live source during adoption and do not keep this provider spinning. */
    if (!data->retired_jobs.empty())
	has_pending_job = 1;

    /* A concurrent worker may have queued more after the pre-retirement
     * drain.  Keep the provider alive for another pump in that case. */
    if (stream_more)
	has_pending_job = 1;

    for (const std::shared_ptr<ged_obol_deferred_realization_job> &job :
	 data->pending_jobs)
	ged_obol_source_preparation_progress(job,
	    local_status.sourcePreparationCompletedUnits,
	    local_status.sourcePreparationTotalUnits);
    ged_obol_source_preparation_progress(data->deferred_job,
	local_status.sourcePreparationCompletedUnits,
	local_status.sourcePreparationTotalUnits);

    local_status.changed = refined > 0 ? 1 : 0;
    local_status.sourceAvailabilityChanged =
	source_inputs_changed > 0 ? 1 : 0;
    local_status.hasMore = has_pending_job;
    local_status.inFlight = has_pending_job ? 1 : 0;
    if (has_pending_job && getenv("BOBOL_DRAW_TIMING_VERBOSE")) {
	const int deferred_state = data->deferred_job ?
	    data->deferred_job->stateValue() : -1;
	bu_log("[obol-timing] provider pending: stage=%d deferred=%d "
	       "pending_jobs=%zu stream_more=%d\n",
	       data->deferred_refine_stage, deferred_state,
	       data->pending_jobs.size(), stream_more);
    }

    /* The deferred realization job streams leaf-local boxes/geometry onto the
     * root occurrence registry and atomically adopts the completed index. */
	if (data->pending_autoview &&
	    ged_obol_progressive_autoview_apply(data)) {
	    /*
	     * Exact bounds may have been merged by the preceding provider tick,
	     * leaving no new occurrence in this one.  Camera fulfillment is
	     * itself a presentation change and must not wait for an unrelated
	     * later mesh publication.
	     */
	    local_status.changed = 1;
	}
	if (!local_status.hasMore) {
	    ged_obol_progressive_autoview_clear(data);
	}
	/* Primary-scene streams are consumed by one endpoint provider but mutate
	 * source journals shared by every attached view.  The current controller
	 * accounts for the publication in its enclosing provider transition;
	 * publish the same semantic edge to the shared controller and sibling
	 * endpoints without nesting an external event into the current owner. */
	if (source_inputs_changed > 0)
	    ged_obol_notify_source_inputs_changed(data->gedp, controller);
	/*
	 * Report mutations and liveness to the controller; do not request a frame
	 * here.  Provider pumping and scene presentation are separate contracts.
	 * The controller owns adaptive publication batching, including the first
	 * standing provider frame and the terminal stream-idle frame.  Requesting
	 * from every 4 ms merge slice coupled realization throughput to renderer
	 * speed and made OSMesa repaint an increasingly expensive scene hundreds
	 * of times while the owner thread could otherwise keep draining records.
	 */
	if (status)
	    *status = local_status;
    return (local_status.changed || local_status.hasMore) ? 1 : 0;
}

/*
 * Local Variables:
 * tab-width: 8
 * mode: C++
 * indent-tabs-mode: t
 * c-file-style: "stroustrup"
 * End:
 * ex: shiftwidth=4 tabstop=8
 */
