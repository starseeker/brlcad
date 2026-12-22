/*                           DRAW_OBOL_BOUNDS.CPP                           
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
/** @file draw_obol_bounds.cpp
 *
 * Scene bounds, autoview bounds, and scene context inspection for the GED/Obol bridge.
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


static void
ged_obol_bounds_to_vmath(const SbBox3f &bounds, vect_t *min, vect_t *max);

extern "C" int
ged_draw_obol_scene_database_bounds(
    struct ged *gedp,
    vect_t *min,
    vect_t *max,
    int *empty_out)
{
    if (!gedp || !min || !max || !empty_out)
	return 0;

    BObolSceneController *scene = ged_draw_obol_scene_controller(gedp);
    if (!scene)
	return 0;

    VSETALL(*min, INFINITY);
    VSETALL(*max, -INFINITY);
    *empty_out = 1;

    SbBox3f bounds;
    if (scene->getDatabaseSourceBounds(bounds, FALSE) && !bounds.isEmpty()) {
	ged_obol_bounds_to_vmath(bounds, min, max);
	*empty_out = 0;
    }

    return 1;
}

static int
ged_obol_database_record_all_halfspaces(
    struct ged *gedp,
    const struct ged_db_index_record &record,
    std::unordered_set<ged_db_index_id> &visiting)
{
    if (!gedp || !record.valid || !record.dp)
	return 0;
    if (record.dp->d_flags & RT_DIR_SOLID)
	return record.dp->d_minor_type == DB5_MINORTYPE_BRLCAD_HALF;
    if (!(record.dp->d_flags & RT_DIR_COMB))
	return 0;

    const ged_db_index_id object_id = record.object_id ?
	record.object_id : record.id;
    if (!object_id || !visiting.insert(object_id).second)
	return 0;

    const size_t child_count = ged_db_index_child_count(gedp, object_id);
    int all_halfspaces = child_count ? 1 : 0;
    for (size_t i = 0; all_halfspaces && i < child_count; i++) {
	struct ged_db_index_child child;
	memset(&child, 0, sizeof(child));
	if (!ged_db_index_child_at(gedp, object_id, i, &child) ||
	    !ged_obol_database_record_all_halfspaces(gedp, child.record,
		visiting))
	    all_halfspaces = 0;
    }
    visiting.erase(object_id);
    return all_halfspaces;
}

extern "C" int
ged_database_path_member_autoview_bounds(
    struct ged *gedp,
    const char *path,
    vect_t *min,
    vect_t *max)
{
    if (!gedp || !gedp->dbip || !path || !path[0] || !min || !max)
	return 0;

    const char *normalized = ged_obol_skip_leading_slash(path);
    const size_t path_length =
	ged_db_index_path_resolve(gedp, normalized, NULL, 0);
    if (!path_length)
	return 0;

    std::vector<ged_db_index_id> ids(path_length);
    if (ged_db_index_path_resolve(gedp, normalized, ids.data(), ids.size()) !=
	path_length)
	return 0;

    const size_t child_count = ged_db_index_child_count(gedp, ids.back());
    if (!child_count)
	return 0;

    VSETALL(*min, INFINITY);
    VSETALL(*max, -INFINITY);
    int have_bounds = 0;
    std::unordered_set<ged_db_index_id> halfspace_visiting;
    for (size_t i = 0; i < child_count; i++) {
	struct ged_db_index_child child;
	memset(&child, 0, sizeof(child));
	if (!ged_db_index_child_at(gedp, ids.back(), i, &child) ||
	    !child.record.valid || child.bool_op == DB_OP_SUBTRACT)
	    continue;
	if (ged_obol_database_record_all_halfspaces(gedp, child.record,
		halfspace_visiting))
	    continue;

	/* Index record names may contain an instance discriminator ("@N") and
	 * are presentation identifiers, not database path components.  More
	 * importantly, record.name is borrowed from an index generation.  Bounds
	 * traversal performs nested index queries, so never retain that borrowed
	 * pointer across the traversal.  Snapshot the authoritative directory
	 * name before asking any further service questions. */
	std::string child_name;
	if (child.record.dp && child.record.dp->d_namep &&
	    child.record.dp->d_namep[0])
	    child_name = child.record.dp->d_namep;
	else if (child.record.name && child.record.name[0] &&
		 !strchr(child.record.name, '@'))
	    child_name = child.record.name;
	if (child_name.empty())
	    continue;

	struct bu_vls child_path = BU_VLS_INIT_ZERO;
	bu_vls_printf(&child_path, "%s/%s", normalized, child_name.c_str());
	const char *bounds_path = bu_vls_cstr(&child_path);
	point_t child_min;
	point_t child_max;
	struct bu_vls msgs = BU_VLS_INIT_ZERO;
	const int bounds_ret = rt_obj_bounds(&msgs, gedp->dbip, 1,
	    &bounds_path, 0, child_min, child_max);
	bu_vls_free(&msgs);
	bu_vls_free(&child_path);
	if (bounds_ret != BRLCAD_OK ||
	    !isfinite(child_min[X]) || !isfinite(child_min[Y]) ||
	    !isfinite(child_min[Z]) || !isfinite(child_max[X]) ||
	    !isfinite(child_max[Y]) || !isfinite(child_max[Z]))
	    continue;

	/* Combine the actual finite member boxes first.  Applying framing to each
	 * member independently magnifies the margin by the number and aspect
	 * ratios of the parts. */
	VMIN(*min, child_min);
	VMAX(*max, child_max);
	have_bounds = 1;
    }

    /* Return the conservative raw union.  The common autoview helper owns the
     * single rotation-stable fit after every source/member contribution has
     * been combined. */
    return have_bounds;
}

extern "C" int
ged_draw_obol_scene_database_autoview_bounds(
    struct ged *gedp,
    vect_t *min,
    vect_t *max,
    int *empty_out,
    int allow_member_bounds)
{
    if (!gedp || !min || !max || !empty_out)
	return 0;

    BObolSceneController *scene = ged_draw_obol_scene_controller(gedp);
    if (!scene)
	return 0;

    VSETALL(*min, INFINITY);
    VSETALL(*max, -INFINITY);
    *empty_out = 1;

    /* Use database members when a displayed source is a combination.  The
     * retained renderer may flatten that combination into one aggregate
     * shape, whose raw AABB can be dominated by non-finite or tiny helper
     * geometry rather than the model the user expects to frame. */
    const int source_count = scene->getDatabaseSourceCount();
    int have_source_bounds = 0;
    for (int i = 0; i < source_count; i++) {
	BObolDatabaseSourceSummary source;
	if (!scene->getDatabaseSourceSummary(i, source) || !source.valid ||
	    !source.visible)
	    continue;

	/* Prefer an authoritative source AABB when one is already available.  A
	 * finite display-derived union remains a useful non-blocking estimate, but
	 * explicit autoview must replace it with semantic member bounds.  Framing
	 * the progressive first view must never prep the whole assembly
	 * synchronously -- that was ~11s of the first-draw stall on large models. */
	const SbBool cheap_bounds_usable = source.sourceBoundsValid &&
	    !source.sourceBounds.isEmpty() &&
	    isfinite(source.sourceBounds.getMin()[0]) &&
	    isfinite(source.sourceBounds.getMin()[1]) &&
	    isfinite(source.sourceBounds.getMin()[2]) &&
	    isfinite(source.sourceBounds.getMax()[0]) &&
	    isfinite(source.sourceBounds.getMax()[1]) &&
	    isfinite(source.sourceBounds.getMax()[2]);

	if (!cheap_bounds_usable ||
	    (allow_member_bounds && !source.sourceBoundsExact)) {
	    /* Explicit autoview requires representation-independent semantic
	     * bounds.  A realized primitive/mesh union is useful as a progressive
	     * first-frame estimate, but may include subtractive tools or sampled
	     * display geometry and is therefore not an exact CSG extent.
	     *
	     * The expensive per-child rt_obj_bounds walk remains forbidden on the
	     * coarse-first path (allow_member_bounds=0): doing it synchronously was
	     * an ~11s first-draw stall on large assemblies.  That path may use any
	     * finite conservative estimate and later applies producer-certified
	     * coverage bounds exactly once. */
	    if (!allow_member_bounds) {
		if (!cheap_bounds_usable)
		    continue;
	    } else {
		vect_t member_min;
		vect_t member_max;
		if (source.path.getLength() > 0 &&
		    ged_database_path_member_autoview_bounds(gedp,
			source.path.getString(), &member_min, &member_max)) {
		    VMIN(*min, member_min);
		    VMAX(*max, member_max);
		    have_source_bounds = 1;
		    continue;
		}
		if (!cheap_bounds_usable)
		    continue;
	    }
	}

	const SbVec3f source_min = source.sourceBounds.getMin();
	const SbVec3f source_max = source.sourceBounds.getMax();
	/* bv_autoview_bounds owns the rotation-stable bounding-sphere fit for
	 * every caller.  Keep semantic scene bounds as their conservative raw
	 * AABB here: turning them into a cube first would make that common fit
	 * enclose the cube diagonal and over-scale elongated assemblies by sqrt(3).
	 */
	vect_t source_bounds_min;
	vect_t source_bounds_max;
	VSET(source_bounds_min, source_min[X], source_min[Y], source_min[Z]);
	VSET(source_bounds_max, source_max[X], source_max[Y], source_max[Z]);
	VMIN(*min, source_bounds_min);
	VMAX(*max, source_bounds_max);
	have_source_bounds = 1;
    }
    if (have_source_bounds) {
	*empty_out = 0;
	return 1;
    }

    SbBox3f bounds;
    if (scene->getDatabaseSourceBounds(bounds, TRUE) && !bounds.isEmpty()) {
	ged_obol_bounds_to_vmath(bounds, min, max);
	*empty_out = 0;
    }

    return 1;
}

static void
ged_obol_bounds_to_vmath(const SbBox3f &bounds, vect_t *min, vect_t *max)
{
    VSETALL(*min, INFINITY);
    VSETALL(*max, -INFINITY);
    if (bounds.isEmpty())
	return;

    const SbVec3f &bmin = bounds.getMin();
    const SbVec3f &bmax = bounds.getMax();
    VMOVE(*min, bmin);
    VMOVE(*max, bmax);
}

static int
ged_draw_obol_scene_subtree_bounds_for_path(
    struct ged *gedp,
    const char *path,
    vect_t *min,
    vect_t *max,
    int include_overlays,
    int *empty_out)
{
    if (empty_out)
	*empty_out = 1;
    if (min)
	VSETALL(*min, INFINITY);
    if (max)
	VSETALL(*max, -INFINITY);
    if (!gedp || !path || !path[0] || !min || !max || !empty_out)
	return 0;

    BObolSceneController *scene = ged_draw_obol_scene_controller(gedp);
    if (!scene)
	return 0;

    SbBox3f bounds;
    if (!scene->getSceneSubtreeBounds(path, include_overlays ? TRUE : FALSE,
				      bounds))
	return 0;

    ged_obol_bounds_to_vmath(bounds, min, max);
    *empty_out = bounds.isEmpty() ? 1 : 0;
    return 1;
}

extern "C" int
ged_draw_obol_database_source_bounds_for_path(
    struct ged *gedp,
    const char *path,
    vect_t *min,
    vect_t *max,
    int include_overlays,
    int *empty_out)
{
    return ged_draw_obol_scene_subtree_bounds_for_path(gedp, path, min, max,
	    include_overlays, empty_out);
}

extern "C" int
ged_draw_obol_group_subtree_bounds_for_path(
    struct ged *gedp,
    const char *path,
    vect_t *min,
    vect_t *max,
    int include_overlays,
    int *empty_out)
{
    if (!path || !path[0])
	return 0;

    const std::string group_path = ged_obol_group_path_from_record_path(path);
    if (group_path.empty() && !BU_STR_EQUAL(path, "/"))
	return 0;
    return ged_draw_obol_scene_subtree_bounds_for_path(gedp,
	    group_path.empty() ? "/" : group_path.c_str(), min, max,
	    include_overlays, empty_out);
}

extern "C" int
ged_draw_obol_scene_root_child_count(struct ged *gedp, size_t *out)
{
    if (out)
	*out = 0;
    if (!out || !gedp)
	return 0;

    BObolSceneController *scene = ged_draw_obol_scene_controller(gedp);
    if (!scene)
	return 0;

    const int child_count = scene->getGroupChildCount("/");
    if (child_count < 0)
	return 0;

    *out = static_cast<size_t>(child_count);
    return 1;
}

static std::string
ged_obol_context_leaf_name_from_path(const char *path)
{
    if (!path || !path[0])
	return std::string();
    if (BU_STR_EQUAL(path, "/"))
	return std::string("/");

    const char *normalized = ged_obol_skip_leading_slash(path);
    const char *slash = strrchr(normalized, '/');
    return std::string((slash && slash[1]) ? slash + 1 : normalized);
}

extern "C" void
ged_draw_obol_scene_context_info_free(
    struct ged_draw_obol_scene_context_info *info)
{
    if (!info)
	return;
    if (info->path)
	bu_free(info->path, "GED Obol scene context path");
    if (info->instance_key)
	bu_free(info->instance_key, "GED Obol scene context instance key");
    if (info->name)
	bu_free(info->name, "GED Obol scene context name");
    memset(info, 0, sizeof(*info));
}

static int
ged_obol_scene_context_info_from_summary(
    const BObolSceneTreeSummary &summary,
    struct ged_draw_obol_scene_context_info *out)
{
    if (!out || !summary.valid || summary.path.getLength() == 0)
	return 0;

    ged_draw_obol_scene_context_info_free(out);
    const char *path = summary.path.getString();
    const std::string name = summary.displayName.getLength() > 0 ?
			     std::string(summary.displayName.getString()) :
			     ged_obol_context_leaf_name_from_path(path);

    out->path = bu_strdup(path);
    if (summary.ownerSourceInstanceKey.getLength() > 0)
	out->instance_key = bu_strdup(
	    summary.ownerSourceInstanceKey.getString());
    out->name = bu_strdup(name.c_str());
    out->node_kind = summary.nodeKind;
    out->is_group = summary.isGroup ? 1 : 0;
    out->is_database_source =
	(summary.isDatabaseSource ||
	 summary.nodeKind == BObolSceneTreeSummary::NODE_DATABASE_SOURCE) ?
	1 : 0;
    out->is_shape =
	(!out->is_database_source &&
	 (summary.isShape ||
	  summary.nodeKind == BObolSceneTreeSummary::NODE_VLIST_SHAPE ||
	  summary.nodeKind == BObolSceneTreeSummary::NODE_MESH_SHAPE)) ?
	1 : 0;
    out->has_parent = summary.hasParent ? 1 : 0;
    out->draw_tree_depth = summary.drawTreeDepth;
    out->child_count = summary.childCount > 0 ?
		       static_cast<size_t>(summary.childCount) : 0;
    return 1;
}

extern "C" int
ged_draw_obol_scene_context_info_for_path(
    struct ged *gedp,
    const char *path,
    struct ged_draw_obol_scene_context_info *out)
{
    if (!out)
	return 0;
    memset(out, 0, sizeof(*out));
    if (!gedp || !path || !path[0] ||
	!ged_draw_obol_scene_controller_attached(gedp))
	return 0;

    BObolSceneController *scene = ged_draw_obol_scene_controller(gedp);
    if (!scene)
	return 0;

    BObolSceneTreeSummary summary;
    if (!scene->getSceneTreeSummaryForPath(path, summary))
	return 0;
    return ged_obol_scene_context_info_from_summary(summary, out);
}

extern "C" int
ged_draw_obol_scene_context_info_for_path_match(
    struct ged *gedp, struct ged_view_context *viewCtx, int drawMode,
    const char *path, int includeDescendants,
    struct ged_draw_obol_scene_context_info *out)
{
    if (!out)
	return 0;
    memset(out, 0, sizeof(*out));
    if (!gedp || !path || !path[0] ||
	!ged_draw_obol_scene_controller_attached(gedp))
	return 0;

    BObolSceneController *scene = ged_draw_obol_scene_controller(gedp);
    if (!scene)
	return 0;

    /* The same database path may be drawn in multiple independent views and
     * representation modes.  Resolve through the owning compact source so a
     * lightweight occurrence never binds to a sibling view/mode merely
     * because that source happens to occur first in scene traversal order. */
    for (int i = 0; i < scene->getDatabaseSourceCount(); i++) {
	SoBRLDatabaseSource *source = scene->getDatabaseSource(i);
	BObolDatabaseSourceSummary sourceSummary;
	BObolCompactInstanceHandle handle;
	BObolCompactInstanceSummary compactSummary;
	if (!source || !source->visible.getValue() ||
	    !source->getSummary(sourceSummary) || !sourceSummary.valid ||
	    !ged_obol_database_source_instance_in_scope(sourceSummary, viewCtx) ||
	    !ged_obol_database_source_summary_matches_mode(sourceSummary,
		drawMode) ||
	    !source->getCompactInstanceForPath(path,
		includeDescendants ? TRUE : FALSE, TRUE, handle,
		compactSummary) ||
	    !compactSummary.valid || !compactSummary.visible)
	    continue;

	out->path = bu_strdup(compactSummary.path.getString());
	out->instance_key = bu_strdup(sourceSummary.instanceKey.getString());
	out->name = bu_strdup(compactSummary.sourceName.getString());
	out->node_kind = BObolSceneTreeSummary::NODE_DATABASE_SOURCE;
	out->is_database_source = 1;
	out->has_parent = 1;
	const char *component = compactSummary.path.getString();
	while (component && *component) {
	    while (*component == '/')
		component++;
	    if (!*component)
		break;
	    out->draw_tree_depth++;
	    while (*component && *component != '/')
		component++;
	}
	return 1;
    }
    return 0;
}

extern "C" int
ged_draw_obol_scene_child_context_info_for_path(
    struct ged *gedp,
    const char *path,
    size_t index,
    struct ged_draw_obol_scene_context_info *out)
{
    if (!out)
	return 0;
    memset(out, 0, sizeof(*out));
    if (!gedp || !path || !path[0] ||
	index > static_cast<size_t>(INT_MAX) ||
	!ged_draw_obol_scene_controller_attached(gedp))
	return 0;

    BObolSceneController *scene = ged_draw_obol_scene_controller(gedp);
    if (!scene)
	return 0;

    BObolSceneTreeSummary summary;
    if (!scene->getSceneChildTreeSummary(path, static_cast<int>(index),
					 summary))
	return 0;
    return ged_obol_scene_context_info_from_summary(summary, out);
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
