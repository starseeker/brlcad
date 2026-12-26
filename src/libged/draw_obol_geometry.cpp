/*           D R A W _ O B O L _ G E O M E T R Y . C P P
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 */
/** @file draw_obol_geometry.cpp
 *
 * Retained-geometry publication, inspection, and placement at the private
 * GED/Obol boundary.  Transaction reduction and progressive realization do
 * not belong in this unit.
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

#include <algorithm>
#include <Inventor/SbVec2f.h>
#include <Inventor/nodes/SoGroup.h>
#include <Inventor/nodes/SoNode.h>
#include <Inventor/nodes/SoSeparator.h>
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
#include <set>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

static SoBRLVListShape *
ged_obol_owned_vlist_shape_for_source(SoBRLDatabaseSource *source)
{
    if (!source)
	return NULL;

    SoBRLVListShape *fallback = NULL;
    const int count = source->getRealizedShapeCount();
    for (int i = 0; i < count; i++) {
	SoBRLVListShape *shape = source->getRealizedShape(i);
	if (!shape)
	    continue;
	if (!fallback)
	    fallback = shape;
	const SoBRLVListShape *geom = shape->getGeometrySource();
	if (geom->point.getNum() > 0 || geom->command.getNum() > 0)
	    return shape;
    }
    return fallback;
}

static SoBRLVListShape *
ged_obol_owned_vlist_shape_for_path(struct ged *gedp, const char *path)
{
    return ged_obol_owned_vlist_shape_for_source(
	       ged_obol_owned_database_source_for_path(gedp, path));
}


int
ged_obol_vlist_shape_is_annotation(SoBRLVListShape *shape)
{
    if (!shape)
	return 0;

    const char *kind = shape->geometryKind.getValue().getString();
    if (kind && BU_STR_EQUAL(kind, "annotation"))
	return 1;

    const char *source_type = shape->sourceType.getValue().getString();
    return (source_type && BU_STR_EQUAL(source_type, "annotation")) ? 1 : 0;
}


int
ged_obol_vlist_shape_has_annotation_record(SoBRLVListShape *shape)
{
    if (!shape)
	return 0;
    const SoBRLVListShape *geom = shape->getGeometrySource();
    return (geom->annotationPoint.getNum() > 0 ||
	    geom->annotationSegmentKind.getNum() > 0) ? 1 : 0;
}


SoBRLVListShape *
ged_obol_owned_annotation_vlist_shape_for_source(
    SoBRLDatabaseSource *source)
{
    if (!source)
	return NULL;

    SoBRLVListShape *annotation_shape = NULL;
    const int count = source->getRealizedShapeCount();
    for (int i = 0; i < count; i++) {
	SoBRLVListShape *shape = source->getRealizedShape(i);
	if (!ged_obol_vlist_shape_is_annotation(shape))
	    continue;
	if (ged_obol_vlist_shape_has_annotation_record(shape))
	    return shape;
	if (!annotation_shape)
	    annotation_shape = shape;
    }

    return annotation_shape ? annotation_shape :
	   ged_obol_owned_vlist_shape_for_source(source);
}


static SoBRLVListShape *
ged_obol_owned_annotation_vlist_shape_for_path(struct ged *gedp,
	const char *path)
{
    return ged_obol_owned_annotation_vlist_shape_for_source(
	       ged_obol_owned_database_source_for_path(gedp, path));
}

static SoBRLMeshShape *
ged_obol_owned_mesh_shape_for_source(SoBRLDatabaseSource *source)
{
    if (!source)
	return NULL;

    return source->getRealizedMesh();
}

static SoBRLMeshShape *
ged_obol_owned_mesh_shape_for_path(struct ged *gedp, const char *path)
{
    SoBRLDatabaseSource *source =
	ged_obol_owned_database_source_for_path(gedp, path);
    return ged_obol_owned_mesh_shape_for_source(source);
}

static uint64_t
ged_obol_hash_sb_string(const SbString &value)
{
    const char *str = value.getString();
    if (!str || !str[0])
	return 0;
    return bu_data_hash(str, strlen(str) * sizeof(char));
}

static uint64_t
ged_obol_hash_cstr(const char *str)
{
    if (!str || !str[0])
	return 0;
    return bu_data_hash(str, strlen(str) * sizeof(char));
}

static int
ged_obol_vlist_command_to_ged(int command)
{
    if (command == SoBRLVListShape::MOVE)
	return GED_DRAW_VIEW_LINE_MOVE;
    if (command == SoBRLVListShape::DRAW)
	return GED_DRAW_VIEW_LINE_DRAW;
    if (command == SoBRLVListShape::POINT)
	return GED_DRAW_VIEW_LINE_POINT_DRAW;
    return command;
}

int32_t
ged_obol_vlist_command_from_ged(int command, size_t index)
{
    if (command == GED_DRAW_VIEW_LINE_MOVE)
	return SoBRLVListShape::MOVE;
    if (command == GED_DRAW_VIEW_LINE_DRAW)
	return SoBRLVListShape::DRAW;
    if (command == GED_DRAW_VIEW_LINE_POINT_DRAW)
	return SoBRLVListShape::POINT;
    if (command < 0 && (index % 2) == 0)
	return SoBRLVListShape::MOVE;
    if (command < 0)
	return SoBRLVListShape::DRAW;
    return -1;
}

extern "C" int
ged_draw_obol_shape_display_summary_for_path(
    struct ged *gedp,
    const char *path,
    struct ged_draw_scene_display_summary *out)
{
    if (!out)
	return 0;

    memset(out, 0, sizeof(*out));
    BObolSceneController *scene = ged_draw_obol_scene_controller(gedp);
    if (!scene || !path || !path[0])
	return 0;

    SoNode *node = scene->findShape(path);
    if (!node)
	return 0;
    const char *record_role = ged_obol_shape_node_record_role(node);
    if (record_role && (BU_STR_EQUAL(record_role, "view-feature") ||
			BU_STR_EQUAL(record_role, "view-polygon")))
	return 0;

    out->valid = 1;
    if (node->isOfType(SoBRLVListShape::getClassTypeId())) {
	SoBRLVListShape *shape = static_cast<SoBRLVListShape *>(node);
	const char *intent_path = shape->ownerSourcePath.getValue().getString();
	out->is_database_source = shape->databaseIntent.getValue() ? 1 : 0;
	out->has_draw_intent = 1;
	out->intent_path = (intent_path && intent_path[0]) ? intent_path : path;
	out->intent_draw_mode =
	    ged_obol_lod_draw_mode_to_ged(shape->drawMode.getValue());
	out->visible = shape->visible.getValue() ? 1 : 0;
	out->selected = shape->selected.getValue() ? 1 : 0;
	out->highlighted = shape->highlighted.getValue() ? 1 : 0;
	out->line_style = shape->lineStyle.getValue();
	out->line_width = shape->lineWidth.getValue();
	out->transparency = shape->transparency.getValue();
	out->draw_mode =
	    ged_obol_lod_draw_mode_to_ged(shape->drawMode.getValue());
	const SbColor material = shape->materialColorValid.getValue() ?
				 shape->materialColor.getValue() : shape->color.getValue();
	ged_obol_rgb_from_color(material, out->material_color);
	out->material_valid = 1;
	return 1;
    }
    if (node->isOfType(SoBRLMeshShape::getClassTypeId())) {
	SoBRLMeshShape *shape = static_cast<SoBRLMeshShape *>(node);
	const char *intent_path = shape->ownerSourcePath.getValue().getString();
	out->is_database_source = shape->databaseIntent.getValue() ? 1 : 0;
	out->has_draw_intent = 1;
	out->intent_path = (intent_path && intent_path[0]) ? intent_path : path;
	out->intent_draw_mode =
	    ged_obol_lod_draw_mode_to_ged(shape->drawMode.getValue());
	out->visible = shape->visible.getValue() ? 1 : 0;
	out->selected = shape->selected.getValue() ? 1 : 0;
	out->highlighted = shape->highlighted.getValue() ? 1 : 0;
	out->line_style = shape->lineStyle.getValue();
	out->line_width = shape->lineWidth.getValue();
	out->transparency = shape->transparency.getValue();
	out->draw_mode =
	    ged_obol_lod_draw_mode_to_ged(shape->drawMode.getValue());
	const SbColor material = shape->materialColorValid.getValue() ?
				 shape->materialColor.getValue() : shape->color.getValue();
	ged_obol_rgb_from_color(material, out->material_color);
	out->material_valid = 1;
	return 1;
    }

    memset(out, 0, sizeof(*out));
    return 0;
}

extern "C" int
ged_draw_obol_shape_geometry_summary_for_path(
    struct ged *gedp,
    const char *path,
    struct ged_draw_shape_geometry_summary *out)
{
    if (!out)
	return 0;

    memset(out, 0, sizeof(*out));
    BObolSceneController *scene = ged_draw_obol_scene_controller(gedp);
    if (!scene || !path || !path[0])
	return 0;

    SoNode *node = scene->findShape(path);
    if (!node)
	return 0;

    out->valid = 1;
    if (node->isOfType(SoBRLVListShape::getClassTypeId())) {
	SoBRLVListShape *shape = static_cast<SoBRLVListShape *>(node);
	const SoBRLVListShape *geom = shape->getGeometrySource();
	const char *kind = shape->geometryKind.getValue().getString();
	out->geometry_name = (kind && BU_STR_EQUAL(kind, "annotation")) ?
			     "annotation" : "line-set";
	out->point_count = static_cast<size_t>(geom->point.getNum());
	out->index_count = 0;
	return 1;
    }
    if (node->isOfType(SoBRLMeshShape::getClassTypeId())) {
	SoBRLMeshShape *shape = static_cast<SoBRLMeshShape *>(node);
	const SoBRLMeshShape *geom = shape->getGeometrySource();
	out->geometry_name = "indexed-face-set";
	out->point_count = static_cast<size_t>(geom->point.getNum());
	out->index_count =
	    static_cast<size_t>(shape->getTriangleCount()) * 4;
	return 1;
    }

    memset(out, 0, sizeof(*out));
    return 0;
}

extern "C" int
ged_draw_obol_shape_surface_summary_for_path(
    struct ged *gedp,
    const char *path,
    struct ged_draw_view_surface_summary *out)
{
    if (!out)
	return 0;

    memset(out, 0, sizeof(*out));
    BObolSceneController *scene = ged_draw_obol_scene_controller(gedp);
    if (!scene || !path || !path[0])
	return 0;

    SoNode *node = scene->findShape(path);
    if (!node || !node->isOfType(SoBRLMeshShape::getClassTypeId()))
	return 0;

    SoBRLMeshShape *shape = static_cast<SoBRLMeshShape *>(node);
    const size_t triangle_count =
	static_cast<size_t>(shape->getTriangleCount());
    const SoBRLMeshShape *geom = shape->getGeometrySource();

    out->valid = 1;
    out->point_count = static_cast<size_t>(geom->point.getNum());
    out->normal_count = triangle_count * 3;
    out->index_count = triangle_count * 4;
    out->face_count = triangle_count;
    out->normals_per_index = 1;
    out->material_valid = 1;
    out->material_draw_mode =
	ged_obol_lod_draw_mode_to_ged(shape->drawMode.getValue());
    out->material_transparency = shape->transparency.getValue();
    out->material_highlighted = shape->highlighted.getValue() ? 1 : 0;
    const SbColor material = shape->materialColorValid.getValue() ?
			     shape->materialColor.getValue() : shape->color.getValue();
    ged_obol_rgb_from_color(material, out->material_color);
    out->cache_identity = ged_obol_hash_cstr(path);
    const char *source_path = shape->sourcePath.getValue().getString();
    if (!source_path || !source_path[0])
	source_path = shape->ownerSourcePath.getValue().getString();
    out->source_identity = ged_obol_hash_cstr(source_path);
    if (!out->source_identity)
	out->source_identity = out->cache_identity;
    return 1;
}

extern "C" int
ged_draw_obol_shape_surface_point_at_for_path(
    struct ged *gedp,
    const char *path,
    size_t index,
    point_t out)
{
    if (!out)
	return 0;

    BObolSceneController *scene = ged_draw_obol_scene_controller(gedp);
    if (!scene || !path || !path[0])
	return 0;

    SoNode *node = scene->findShape(path);
    if (!node || !node->isOfType(SoBRLMeshShape::getClassTypeId()))
	return 0;

    SoBRLMeshShape *shape = static_cast<SoBRLMeshShape *>(node);
    const SoBRLMeshShape *geom = shape->getGeometrySource();
    if (index >= static_cast<size_t>(geom->point.getNum()))
	return 0;

    const SbVec3f &point = geom->point[static_cast<int>(index)];
    out[0] = point[0];
    out[1] = point[1];
    out[2] = point[2];
    return 1;
}

extern "C" int
ged_draw_obol_shape_surface_index_at_for_path(
    struct ged *gedp,
    const char *path,
    size_t index,
    int *out)
{
    if (!out)
	return 0;

    BObolSceneController *scene = ged_draw_obol_scene_controller(gedp);
    if (!scene || !path || !path[0])
	return 0;

    SoNode *node = scene->findShape(path);
    if (!node || !node->isOfType(SoBRLMeshShape::getClassTypeId()))
	return 0;

    SoBRLMeshShape *shape = static_cast<SoBRLMeshShape *>(node);
    const SoBRLMeshShape *geom = shape->getGeometrySource();
    const size_t triangle_count =
	static_cast<size_t>(shape->getTriangleCount());
    if (index >= triangle_count * 4)
	return 0;

    const size_t face_offset = index % 4;
    if (face_offset == 3) {
	*out = -1;
	return 1;
    }

    const size_t coord_index = (index / 4) * 3 + face_offset;
    if (coord_index >= static_cast<size_t>(geom->coordIndex.getNum()))
	return 0;
    *out = geom->coordIndex[static_cast<int>(coord_index)];
    return 1;
}

extern "C" int
ged_draw_obol_shape_line_summary_for_path(
    struct ged *gedp,
    const char *path,
    struct ged_draw_view_line_summary *out)
{
    if (!out)
	return 0;

    memset(out, 0, sizeof(*out));
    BObolSceneController *scene = ged_draw_obol_scene_controller(gedp);
    if (!scene || !path || !path[0])
	return 0;

    SoNode *node = scene->findShape(path);
    if (!node || !node->isOfType(SoBRLVListShape::getClassTypeId()))
	return 0;

    SoBRLVListShape *shape = static_cast<SoBRLVListShape *>(node);
    const SoBRLVListShape *geom = shape->getGeometrySource();
    out->valid = 1;
    out->point_count = static_cast<size_t>(geom->point.getNum());
    return 1;
}

extern "C" int
ged_draw_obol_shape_line_point_at_for_path(
    struct ged *gedp,
    const char *path,
    size_t index,
    point_t out)
{
    if (!out)
	return 0;

    BObolSceneController *scene = ged_draw_obol_scene_controller(gedp);
    if (!scene || !path || !path[0])
	return 0;

    SoNode *node = scene->findShape(path);
    if (!node || !node->isOfType(SoBRLVListShape::getClassTypeId()))
	return 0;

    SoBRLVListShape *shape = static_cast<SoBRLVListShape *>(node);
    const SoBRLVListShape *geom = shape->getGeometrySource();
    if (index >= static_cast<size_t>(geom->point.getNum()))
	return 0;

    double precise[3];
    if (shape->getPrecisePoint(static_cast<int>(index), precise)) {
	out[0] = precise[0];
	out[1] = precise[1];
	out[2] = precise[2];
	return 1;
    }

    const SbVec3f &point = geom->point[static_cast<int>(index)];
    out[0] = point[0];
    out[1] = point[1];
    out[2] = point[2];
    return 1;
}

extern "C" int
ged_draw_obol_shape_line_command_at_for_path(
    struct ged *gedp,
    const char *path,
    size_t index,
    int *out)
{
    if (!out)
	return 0;

    BObolSceneController *scene = ged_draw_obol_scene_controller(gedp);
    if (!scene || !path || !path[0])
	return 0;

    SoNode *node = scene->findShape(path);
    if (!node || !node->isOfType(SoBRLVListShape::getClassTypeId()))
	return 0;

    SoBRLVListShape *shape = static_cast<SoBRLVListShape *>(node);
    const SoBRLVListShape *geom = shape->getGeometrySource();
    if (index >= static_cast<size_t>(geom->command.getNum()))
	return 0;

    *out = ged_obol_vlist_command_to_ged(
	       geom->command[static_cast<int>(index)]);
    return 1;
}

extern "C" int
ged_draw_obol_database_source_last_point_for_path(
    struct ged *gedp,
    const char *path,
    point_t out)
{
    if (!out)
	return 0;

    SoBRLVListShape *shape =
	ged_obol_owned_annotation_vlist_shape_for_path(gedp, path);
    const SoBRLVListShape *geom = shape ? shape->getGeometrySource() : NULL;
    if (!geom || geom->point.getNum() <= 0)
	return 0;

    const SbVec3f &point = geom->point[geom->point.getNum() - 1];
    out[0] = point[0];
    out[1] = point[1];
    out[2] = point[2];
    return 1;
}

extern "C" int
ged_draw_obol_database_source_line_summary_for_path(
    struct ged *gedp,
    const char *path,
    struct ged_draw_view_line_summary *out)
{
    if (!out)
	return 0;

    memset(out, 0, sizeof(*out));
    SoBRLDatabaseSource *source =
	ged_obol_owned_database_source_for_path(gedp, path);
    if (!source)
	return 0;

    SoBRLVListShape *shape =
	ged_obol_owned_annotation_vlist_shape_for_source(source);

    out->valid = 1;
    if (!shape)
	return 1;

    const SoBRLVListShape *geom = shape->getGeometrySource();
    out->point_count = static_cast<size_t>(geom->point.getNum());
    out->cache_identity =
	ged_obol_hash_sb_string(shape->cacheIdentity.getValue());
    out->source_identity =
	ged_obol_hash_sb_string(shape->sourceIdentity.getValue());
    return 1;
}

extern "C" int
ged_draw_obol_database_source_line_point_at_for_path(
    struct ged *gedp,
    const char *path,
    size_t index,
    point_t out)
{
    if (!out)
	return 0;

    SoBRLVListShape *shape =
	ged_obol_owned_annotation_vlist_shape_for_path(gedp, path);
    const SoBRLVListShape *geom = shape ? shape->getGeometrySource() : NULL;
    if (!geom || index >= static_cast<size_t>(geom->point.getNum()))
	return 0;

    double precise[3];
    if (shape->getPrecisePoint(static_cast<int>(index), precise)) {
	out[0] = precise[0];
	out[1] = precise[1];
	out[2] = precise[2];
	return 1;
    }

    const SbVec3f &point = geom->point[static_cast<int>(index)];
    out[0] = point[0];
    out[1] = point[1];
    out[2] = point[2];
    return 1;
}

extern "C" int
ged_draw_obol_database_source_line_command_at_for_path(
    struct ged *gedp,
    const char *path,
    size_t index,
    int *out)
{
    if (!out)
	return 0;

    SoBRLVListShape *shape = ged_obol_owned_vlist_shape_for_path(gedp, path);
    const SoBRLVListShape *geom = shape ? shape->getGeometrySource() : NULL;
    if (!geom || index >= static_cast<size_t>(geom->command.getNum()))
	return 0;

    *out = ged_obol_vlist_command_to_ged(
	       geom->command[static_cast<int>(index)]);
    return 1;
}

extern "C" int
ged_draw_obol_database_source_line_data_copy_for_path(
    struct ged *gedp,
    const char *path,
    point_t **points,
    int **commands,
    size_t *point_count,
    struct ged_draw_view_segment_style **segment_styles,
    size_t *segment_style_count)
{
    if (points)
	*points = NULL;
    if (commands)
	*commands = NULL;
    if (point_count)
	*point_count = 0;
    if (segment_styles)
	*segment_styles = NULL;
    if (segment_style_count)
	*segment_style_count = 0;
    if (!points || !commands || !point_count || !segment_styles ||
	!segment_style_count)
	return 0;

    SoBRLDatabaseSource *source =
	ged_obol_owned_database_source_for_path(gedp, path);
    if (!source || !source->hasCompactInstanceIndex())
	return 0;

    std::vector<SbVec3f> compactPoints;
    std::vector<int32_t> compactCommands;
    if (!source->copyCompactWireGeometry(compactPoints, compactCommands) ||
	compactPoints.size() != compactCommands.size())
	return 0;

    std::vector<BObolCompactWireSegment> compactSegments;
    (void)source->copyCompactWireSegments(compactSegments);
    size_t draw_count = 0;
    for (int32_t command : compactCommands) {
	if (command != 0)
	    draw_count++;
    }
    if (draw_count != compactSegments.size())
	compactSegments.clear();

    point_t *copiedPoints = (point_t *)bu_calloc(compactPoints.size(),
	sizeof(point_t), "GED Obol compact export points");
    int *copiedCommands = (int *)bu_calloc(compactCommands.size(),
	sizeof(int), "GED Obol compact export commands");
    struct ged_draw_view_segment_style *copiedStyles = NULL;
    if (!compactSegments.empty()) {
	copiedStyles = (struct ged_draw_view_segment_style *)bu_calloc(
	    compactSegments.size(), sizeof(*copiedStyles),
	    "GED Obol compact export segment styles");
    }
    for (size_t i = 0; i < compactPoints.size(); i++) {
	copiedPoints[i][X] = compactPoints[i][0];
	copiedPoints[i][Y] = compactPoints[i][1];
	copiedPoints[i][Z] = compactPoints[i][2];
	copiedCommands[i] = compactCommands[i] == 0 ?
	    GED_DRAW_VIEW_LINE_MOVE : GED_DRAW_VIEW_LINE_DRAW;
    }
    for (size_t i = 0; i < compactSegments.size(); i++) {
	const BObolCompactWireSegment &segment = compactSegments[i];
	struct ged_draw_view_segment_style *style = &copiedStyles[i];
	style->line_pattern = segment.linePattern;
	style->line_pattern_factor = segment.linePatternFactor;
	style->line_width = segment.lineWidth;
	style->transparency = segment.transparency;
	for (int channel = 0; channel < 3; channel++) {
	    const float value = (std::max)(0.0f,
		(std::min)(1.0f, segment.color[channel]));
	    style->color[channel] = static_cast<unsigned char>(
		value * 255.0f + 0.5f);
	}
    }

    *points = copiedPoints;
    *commands = copiedCommands;
    *point_count = compactPoints.size();
    *segment_styles = copiedStyles;
    *segment_style_count = compactSegments.size();
    return 1;
}

extern "C" int
ged_draw_obol_database_source_surface_summary_for_path(
    struct ged *gedp,
    const char *path,
    struct ged_draw_view_surface_summary *out)
{
    if (!out)
	return 0;

    memset(out, 0, sizeof(*out));
    SoBRLDatabaseSource *source =
	ged_obol_owned_database_source_for_path(gedp, path);
    if (!source)
	return 0;

    SoBRLMeshShape *shape = ged_obol_owned_mesh_shape_for_source(source);
    if (!shape) {
	out->valid = 1;
	return 1;
    }

    int material_draw_mode =
	ged_obol_lod_draw_mode_to_ged(shape->drawMode.getValue());
    BObolDatabaseSourceSummary source_summary;
    BObolSceneController *scene = ged_draw_obol_scene_controller(gedp);
    if (ged_obol_database_source_controller_summary_for_source(scene,
	    source, source_summary) && source_summary.valid)
	material_draw_mode =
	    ged_obol_database_source_exact_draw_mode_to_ged(gedp,
		source_summary, source);

    const size_t triangle_count =
	static_cast<size_t>(shape->getTriangleCount());
    const SoBRLMeshShape *geom = shape->getGeometrySource();
    out->valid = 1;
    out->point_count = static_cast<size_t>(geom->point.getNum());
    out->normal_count = triangle_count * 3;
    out->index_count = triangle_count * 4;
    out->face_count = triangle_count;
    out->normals_per_index = 1;
    out->material_valid = 1;
    out->material_draw_mode = material_draw_mode;
    out->material_transparency = shape->transparency.getValue();
    out->material_highlighted = shape->highlighted.getValue() ? 1 : 0;
    const SbColor material = shape->materialColorValid.getValue() ?
			     shape->materialColor.getValue() : shape->color.getValue();
    ged_obol_rgb_from_color(material, out->material_color);
    out->cache_identity =
	ged_obol_hash_sb_string(shape->cacheIdentity.getValue());
    out->source_identity =
	ged_obol_hash_sb_string(shape->sourceIdentity.getValue());
    return 1;
}

extern "C" int
ged_draw_obol_database_source_surface_point_at_for_path(
    struct ged *gedp,
    const char *path,
    size_t index,
    point_t out)
{
    if (!out)
	return 0;

    SoBRLMeshShape *shape = ged_obol_owned_mesh_shape_for_path(gedp, path);
    const SoBRLMeshShape *geom = shape ? shape->getGeometrySource() : NULL;
    if (!geom || index >= static_cast<size_t>(geom->point.getNum()))
	return 0;

    const SbVec3f &point = geom->point[static_cast<int>(index)];
    out[0] = point[0];
    out[1] = point[1];
    out[2] = point[2];
    return 1;
}

extern "C" int
ged_draw_obol_database_source_surface_index_at_for_path(
    struct ged *gedp,
    const char *path,
    size_t index,
    int *out)
{
    if (!out)
	return 0;

    SoBRLMeshShape *shape = ged_obol_owned_mesh_shape_for_path(gedp, path);
    if (!shape)
	return 0;

    const SoBRLMeshShape *geom = shape->getGeometrySource();
    const size_t triangle_count =
	static_cast<size_t>(shape->getTriangleCount());
    if (index >= triangle_count * 4)
	return 0;

    const size_t face_offset = index % 4;
    if (face_offset == 3) {
	*out = -1;
	return 1;
    }

    const size_t coord_index = (index / 4) * 3 + face_offset;
    if (coord_index >= static_cast<size_t>(geom->coordIndex.getNum()))
	return 0;
    *out = geom->coordIndex[static_cast<int>(coord_index)];
    return 1;
}

extern "C" int
ged_draw_obol_database_source_translate_vlist_for_path(
    struct ged *gedp,
    const char *path,
    const vect_t xlate)
{
    if (!xlate)
	return 0;

    SoBRLVListShape *shape =
	ged_obol_owned_annotation_vlist_shape_for_path(gedp, path);
    if (!shape)
	return 0;

    return shape->translatePoints(SbVec3f(
				      static_cast<float>(xlate[0]),
				      static_cast<float>(xlate[1]),
				      static_cast<float>(xlate[2]))) ? 1 : 0;
}

extern "C" int
ged_draw_obol_database_source_annotation_summary_for_path(
    struct ged *gedp,
    const char *path,
    struct ged_draw_obol_annotation_summary *out)
{
    if (!out)
	return 0;

    memset(out, 0, sizeof(*out));
    SoBRLVListShape *shape =
	ged_obol_owned_annotation_vlist_shape_for_path(gedp, path);
    if (!shape)
	return 0;

    const char *kind = shape->geometryKind.getValue().getString();
    if (!kind || !BU_STR_EQUAL(kind, "annotation"))
	return 0;

    const SoBRLVListShape *geom = shape->getGeometrySource();
    out->valid = 1;
    out->point_count = static_cast<size_t>(geom->annotationPoint.getNum());
    out->segment_count =
	static_cast<size_t>(geom->annotationSegmentKind.getNum());
    out->cache_identity =
	ged_obol_hash_sb_string(shape->cacheIdentity.getValue());
    out->source_identity =
	ged_obol_hash_sb_string(shape->sourceIdentity.getValue());

    for (int i = 0; i < geom->annotationSegmentKind.getNum(); i++) {
	const int kind_value = geom->annotationSegmentKind[i];
	if (!out->line_segment_valid &&
	    kind_value == GED_DRAW_OBOL_ANNOTATION_SEGMENT_LINE) {
	    out->line_segment_valid = 1;
	    out->line_start = (i < geom->annotationSegmentStart.getNum()) ?
			      geom->annotationSegmentStart[i] : 0;
	    out->line_end = (i < geom->annotationSegmentEnd.getNum()) ?
			    geom->annotationSegmentEnd[i] : 0;
	}
	if (!out->text_segment_valid &&
	    kind_value == GED_DRAW_OBOL_ANNOTATION_SEGMENT_TEXT) {
	    out->text_segment_valid = 1;
	    out->text_ref_point = (i < geom->annotationTextRefPoint.getNum()) ?
				  geom->annotationTextRefPoint[i] : 0;
	    out->text = (i < geom->annotationText.getNum()) ?
			geom->annotationText[i].getString() : "";
	}
    }

    return 1;
}

extern "C" int
ged_draw_obol_database_source_annotation_point_at_for_path(
    struct ged *gedp,
    const char *path,
    size_t index,
    point_t out)
{
    if (!out)
	return 0;

    SoBRLVListShape *shape =
	ged_obol_owned_annotation_vlist_shape_for_path(gedp, path);
    const SoBRLVListShape *geom = shape ? shape->getGeometrySource() : NULL;
    if (!geom || index >= static_cast<size_t>(geom->annotationPoint.getNum()))
	return 0;

    double precise[3];
    if (shape->getPreciseAnnotationPoint(static_cast<int>(index), precise)) {
	out[0] = precise[0];
	out[1] = precise[1];
	out[2] = precise[2];
	return 1;
    }

    const SbVec3f &point = geom->annotationPoint[static_cast<int>(index)];
    out[0] = point[0];
    out[1] = point[1];
    out[2] = point[2];
    return 1;
}


extern "C" int
ged_draw_obol_database_source_set_placement_for_path(
    struct ged *gedp,
    const char *path,
    int draw_mat_valid,
    const mat_t draw_mat,
    int draw_center_valid,
    const point_t draw_center,
    int draw_size_valid,
    fastf_t draw_size)
{
    if ((draw_mat_valid && !draw_mat) ||
	(draw_center_valid && !draw_center))
	return 0;

    BObolSceneController *scene = ged_draw_obol_scene_controller(gedp);
    if (!scene)
	return 0;

    std::vector<std::string> instance_keys =
	ged_obol_database_source_instance_keys_for_path(gedp, path, -1, 0);
    if (instance_keys.empty())
	return 0;

    int applied = 0;
    for (const std::string &source_instance_key : instance_keys) {
	SoBRLDatabaseSource *source =
	    ged_obol_database_source_for_instance_key(scene,
		source_instance_key);
	if (!source)
	    return 0;

	BObolDatabaseSourceSummary summary;
	if (!source->getSummary(summary) || !summary.valid)
	    return 0;

	SbBool nextDrawMatrixValid = draw_mat_valid ?
				     TRUE : summary.drawMatrixValid;
	SbMatrix nextDrawMatrix = draw_mat_valid ?
				  ged_obol_sbmatrix_from_mat(draw_mat) :
				  summary.drawMatrix;
	SbBool nextDrawCenterValid = draw_center_valid ?
				     TRUE : summary.drawCenterValid;
	SbVec3f nextDrawCenter = draw_center_valid ?
				 SbVec3f(static_cast<float>(draw_center[0]),
					 static_cast<float>(draw_center[1]),
					 static_cast<float>(draw_center[2])) :
				 summary.drawCenter;
	SbBool nextDrawSizeValid = draw_size_valid ?
				   TRUE : summary.drawSizeValid;
	float nextDrawSize = draw_size_valid ?
			     static_cast<float>(draw_size) : summary.drawSize;

	const int changed = scene->setDatabaseSourceInstancePlacementState(
				source_instance_key.c_str(),
				nextDrawMatrixValid, nextDrawMatrix,
				nextDrawCenterValid,
				nextDrawCenter, nextDrawSizeValid,
				nextDrawSize);
	if (changed < 0)
	    return 0;
	applied = 1;
    }
    return applied;
}
