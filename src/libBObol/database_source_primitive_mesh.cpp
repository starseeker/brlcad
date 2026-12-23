/*   D A T A B A S E _ S O U R C E _ P R I M I T I V E _ M E S H . C P P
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

#include "common.h"

#include "BObol/BLodMeshShape.h"
#include "BObol/BMeshLodCache.h"
#include "BObol/BMeshShape.h"
#include "BObol/BVListShape.h"
#include "cad_normals_private.h"
#include "database_source_mesh_geometry_private.h"
#include "database_source_realization_private.h"

#include <Inventor/tools/SbModernUtils.h>

#include "bu/hash.h"
#include "bu/list.h"
#include "bu/log.h"
#include "bu/malloc.h"
#include "bu/str.h"
#include "nmg.h"
#include "raytrace.h"
#include "rt/func.h"
#include "rt/primitives/brep.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits.h>
#include <limits>
#include <memory>
#include <string>
#include <vector>

SoBRLVListShape *
vlist_from_pnts(const struct rt_pnts_internal *pnts)
{
    if (!pnts || !pnts->point || pnts->count == 0)
	return NULL;
    RT_PNTS_CK_MAGIC(pnts);

    std::vector<SbVec3f> points;
    std::vector<int32_t> commands;
    std::vector<int> colorValid;
    std::vector<SbColor> colors;
    std::vector<int> scaleValid;
    std::vector<float> scales;
    std::vector<int> normalValid;
    std::vector<SbVec3f> normals;
    points.reserve(pnts->count);
    commands.reserve(pnts->count);

    colorValid.reserve(pnts->count);
    colors.reserve(pnts->count);
    scaleValid.reserve(pnts->count);
    scales.reserve(pnts->count);
    normalValid.reserve(pnts->count);
    normals.reserve(pnts->count);

    const double defaultScale = pnts->scale;
    auto appendPoint = [&](const fastf_t *v, const struct bu_color *c,
    const fastf_t *s, const fastf_t *n) {
	points.push_back(SbVec3f(static_cast<float>(v[X]),
				 static_cast<float>(v[Y]), static_cast<float>(v[Z])));
	commands.push_back(SoBRLVListShape::POINT);
	if (c) {
	    colorValid.push_back(1);
	    colors.push_back(SbColor(
				 static_cast<float>(c->buc_rgb[RED]),
				 static_cast<float>(c->buc_rgb[GRN]),
				 static_cast<float>(c->buc_rgb[BLU])));
	} else {
	    colorValid.push_back(0);
	    colors.push_back(SbColor(1.0f, 1.0f, 1.0f));
	}
	if (s && *s > 0.0) {
	    scaleValid.push_back(1);
	    scales.push_back(static_cast<float>(*s));
	} else if (!s && defaultScale > 0.0) {
	    scaleValid.push_back(1);
	    scales.push_back(static_cast<float>(defaultScale));
	} else {
	    scaleValid.push_back(0);
	    scales.push_back(0.0f);
	}
	if (n) {
	    normalValid.push_back(1);
	    normals.push_back(SbVec3f(static_cast<float>(n[X]),
				      static_cast<float>(n[Y]), static_cast<float>(n[Z])));
	} else {
	    normalValid.push_back(0);
	    normals.push_back(SbVec3f(0.0f, 0.0f, 1.0f));
	}
    };

    switch (pnts->type) {
	case RT_PNT_TYPE_PNT: {
	    const struct pnt *point = NULL;
	    for (BU_LIST_FOR(point, pnt, &(((struct pnt *)pnts->point)->l)))
		appendPoint(point->v, NULL, NULL, NULL);
	}
	break;
	case RT_PNT_TYPE_COL: {
	    const struct pnt_color *point = NULL;
	    for (BU_LIST_FOR(point, pnt_color, &(((struct pnt_color *)pnts->point)->l)))
		appendPoint(point->v, &point->c, NULL, NULL);
	}
	break;
	case RT_PNT_TYPE_SCA: {
	    const struct pnt_scale *point = NULL;
	    for (BU_LIST_FOR(point, pnt_scale, &(((struct pnt_scale *)pnts->point)->l)))
		appendPoint(point->v, NULL, &point->s, NULL);
	}
	break;
	case RT_PNT_TYPE_NRM: {
	    const struct pnt_normal *point = NULL;
	    for (BU_LIST_FOR(point, pnt_normal, &(((struct pnt_normal *)pnts->point)->l)))
		appendPoint(point->v, NULL, NULL, point->n);
	}
	break;
	case RT_PNT_TYPE_COL_SCA: {
	    const struct pnt_color_scale *point = NULL;
	    for (BU_LIST_FOR(point, pnt_color_scale, &(((struct pnt_color_scale *)pnts->point)->l)))
		appendPoint(point->v, &point->c, &point->s, NULL);
	}
	break;
	case RT_PNT_TYPE_COL_NRM: {
	    const struct pnt_color_normal *point = NULL;
	    for (BU_LIST_FOR(point, pnt_color_normal, &(((struct pnt_color_normal *)pnts->point)->l)))
		appendPoint(point->v, &point->c, NULL, point->n);
	}
	break;
	case RT_PNT_TYPE_SCA_NRM: {
	    const struct pnt_scale_normal *point = NULL;
	    for (BU_LIST_FOR(point, pnt_scale_normal, &(((struct pnt_scale_normal *)pnts->point)->l)))
		appendPoint(point->v, NULL, &point->s, point->n);
	}
	break;
	case RT_PNT_TYPE_COL_SCA_NRM: {
	    const struct pnt_color_scale_normal *point = NULL;
	    for (BU_LIST_FOR(point, pnt_color_scale_normal, &(((struct pnt_color_scale_normal *)pnts->point)->l)))
		appendPoint(point->v, &point->c, &point->s, point->n);
	}
	break;
	default:
	    return NULL;
    }

    if (points.empty() || points.size() != commands.size())
	return NULL;

    SoBRLVListShape *shape = new SoBRLVListShape;
    shape->setLineSet(points.data(), commands.data(), static_cast<int>(points.size()));
    shape->setPointAttributes(colorValid.data(), colors.data(),
			      scaleValid.data(), scales.data(),
			      normalValid.data(), normals.data(),
			      static_cast<int>(points.size()));
    return shape;
}

int
cad_points_part_geometry_from_pnts(const struct rt_pnts_internal *pnts,
	Obol::PartGeometryBuilder &geometry)
{
    if (!pnts || !pnts->point || pnts->count == 0)
	return 0;
    RT_PNTS_CK_MAGIC(pnts);

    Obol::PointRep points;
    points.bounds.makeEmpty();
    points.positions.reserve(pnts->count);
    points.pointIds.reserve(pnts->count);
    points.colorValid.reserve(pnts->count);
    points.colors.reserve(pnts->count);
    points.scaleValid.reserve(pnts->count);
    points.scales.reserve(pnts->count);
    points.normalValid.reserve(pnts->count);
    points.normals.reserve(pnts->count);

    const double defaultScale = pnts->scale;
    auto appendPoint = [&](const fastf_t *v, const struct bu_color *c,
	const fastf_t *s, const fastf_t *n) {
	const SbVec3f point(static_cast<float>(v[X]),
	    static_cast<float>(v[Y]), static_cast<float>(v[Z]));
	points.positions.push_back(point);
	points.pointIds.push_back(
	    static_cast<uint32_t>(points.pointIds.size()));
	points.bounds.extendBy(point);
	if (c) {
	    points.colorValid.push_back(1u);
	    points.colors.push_back(SbColor(
		static_cast<float>(c->buc_rgb[RED]),
		static_cast<float>(c->buc_rgb[GRN]),
		static_cast<float>(c->buc_rgb[BLU])));
	} else {
	    points.colorValid.push_back(0u);
	    points.colors.push_back(SbColor(1.0f, 1.0f, 1.0f));
	}
	const float scale = s && *s > 0.0 ? static_cast<float>(*s) :
	    (!s && defaultScale > 0.0 ? static_cast<float>(defaultScale) :
	    0.0f);
	points.scaleValid.push_back(scale > 0.0f ? 1u : 0u);
	points.scales.push_back(scale);
	if (scale > 0.0f) {
	    const SbVec3f extent(scale, scale, scale);
	    points.bounds.extendBy(point - extent);
	    points.bounds.extendBy(point + extent);
	}
	if (n) {
	    points.normalValid.push_back(1u);
	    points.normals.push_back(SbVec3f(static_cast<float>(n[X]),
		static_cast<float>(n[Y]), static_cast<float>(n[Z])));
	} else {
	    points.normalValid.push_back(0u);
	    points.normals.push_back(SbVec3f(0.0f, 0.0f, 1.0f));
	}
    };

    switch (pnts->type) {
	case RT_PNT_TYPE_PNT: {
	    const struct pnt *point = NULL;
	    for (BU_LIST_FOR(point, pnt, &(((struct pnt *)pnts->point)->l)))
		appendPoint(point->v, NULL, NULL, NULL);
	}
	break;
	case RT_PNT_TYPE_COL: {
	    const struct pnt_color *point = NULL;
	    for (BU_LIST_FOR(point, pnt_color,
		&(((struct pnt_color *)pnts->point)->l)))
		appendPoint(point->v, &point->c, NULL, NULL);
	}
	break;
	case RT_PNT_TYPE_SCA: {
	    const struct pnt_scale *point = NULL;
	    for (BU_LIST_FOR(point, pnt_scale,
		&(((struct pnt_scale *)pnts->point)->l)))
		appendPoint(point->v, NULL, &point->s, NULL);
	}
	break;
	case RT_PNT_TYPE_NRM: {
	    const struct pnt_normal *point = NULL;
	    for (BU_LIST_FOR(point, pnt_normal,
		&(((struct pnt_normal *)pnts->point)->l)))
		appendPoint(point->v, NULL, NULL, point->n);
	}
	break;
	case RT_PNT_TYPE_COL_SCA: {
	    const struct pnt_color_scale *point = NULL;
	    for (BU_LIST_FOR(point, pnt_color_scale,
		&(((struct pnt_color_scale *)pnts->point)->l)))
		appendPoint(point->v, &point->c, &point->s, NULL);
	}
	break;
	case RT_PNT_TYPE_COL_NRM: {
	    const struct pnt_color_normal *point = NULL;
	    for (BU_LIST_FOR(point, pnt_color_normal,
		&(((struct pnt_color_normal *)pnts->point)->l)))
		appendPoint(point->v, &point->c, NULL, point->n);
	}
	break;
	case RT_PNT_TYPE_SCA_NRM: {
	    const struct pnt_scale_normal *point = NULL;
	    for (BU_LIST_FOR(point, pnt_scale_normal,
		&(((struct pnt_scale_normal *)pnts->point)->l)))
		appendPoint(point->v, NULL, &point->s, point->n);
	}
	break;
	case RT_PNT_TYPE_COL_SCA_NRM: {
	    const struct pnt_color_scale_normal *point = NULL;
	    for (BU_LIST_FOR(point, pnt_color_scale_normal,
		&(((struct pnt_color_scale_normal *)pnts->point)->l)))
		appendPoint(point->v, &point->c, &point->s, point->n);
	}
	break;
	default:
	    return 0;
    }

    if (points.positions.empty())
	return 0;
    geometry.points = std::move(points);
    return 1;
}


static SoBRLMeshShape *
mesh_from_bot(const struct rt_bot_internal *bot,
	      const SoBRLDatabaseSource *source)
{
    if (!bot || !bot->vertices || !bot->faces ||
	bot->num_vertices == 0 || bot->num_faces == 0 ||
	bot->num_vertices > INT_MAX || bot->num_faces > INT_MAX / 3)
	return NULL;
    RT_BOT_CK_MAGIC(bot);

    std::vector<SbVec3f> points;
    points.reserve(bot->num_vertices);
    for (size_t i = 0; i < bot->num_vertices; i++) {
	points.push_back(SbVec3f(static_cast<float>(bot->vertices[i * 3]),
				 static_cast<float>(bot->vertices[i * 3 + 1]),
				 static_cast<float>(bot->vertices[i * 3 + 2])));
    }

    std::vector<int32_t> indices;
    indices.reserve(bot->num_faces * 3);
    for (size_t i = 0; i < bot->num_faces; i++) {
	const int *face = &bot->faces[i * 3];
	if (face[0] < 0 || face[1] < 0 || face[2] < 0 ||
	    static_cast<size_t>(face[0]) >= bot->num_vertices ||
	    static_cast<size_t>(face[1]) >= bot->num_vertices ||
	    static_cast<size_t>(face[2]) >= bot->num_vertices)
	    return NULL;
	if (bot->orientation == RT_BOT_CW) {
	    indices.push_back(static_cast<int32_t>(face[0]));
	    indices.push_back(static_cast<int32_t>(face[2]));
	    indices.push_back(static_cast<int32_t>(face[1]));
	} else {
	    indices.push_back(static_cast<int32_t>(face[0]));
	    indices.push_back(static_cast<int32_t>(face[1]));
	    indices.push_back(static_cast<int32_t>(face[2]));
	}
    }

    std::vector<SbVec3f> normals;
    cad_bot_triangle_normals(normals, bot, points, indices);
    sanitize_triangle_normals(normals, points, indices);

    uint32_t threshold = source ? source->lodBotThreshold.getValue() : 0;
    SoBRLMeshShape *shape = (threshold > 0 &&
			     bot->num_faces >= static_cast<size_t>(threshold)) ?
			    new SoBRLLodMeshShape : new SoBRLMeshShape;
    shape->setIndexedTriangles(points.data(), static_cast<int>(points.size()),
			       indices.data(), static_cast<int>(indices.size()),
			       normals.empty() ? NULL : normals.data(),
			       static_cast<int>(normals.size()));
    return shape;
}


static void
primitive_indexed_face_set_free(struct rt_primitive_indexed_face_set *faceSet)
{
    rt_primitive_indexed_face_set_free(faceSet);
}

static int
indexed_face_finish(std::vector<int32_t> &face,
		    std::vector<SbVec3f> &faceNormals,
		    size_t pointCount,
		    std::vector<int32_t> &triangles,
		    std::vector<SbVec3f> *triangleNormals,
		    size_t *faceCount,
		    unsigned int *faceStamp,
		    std::vector<unsigned int> &seen)
{
    if (face.size() < 3)
	return 0;

    for (size_t i = 1; i + 1 < face.size(); i++) {
	triangles.push_back(face[0]);
	triangles.push_back(face[i]);
	triangles.push_back(face[i + 1]);
	if (triangleNormals && faceNormals.size() == face.size()) {
	    triangleNormals->push_back(faceNormals[0]);
	    triangleNormals->push_back(faceNormals[i]);
	    triangleNormals->push_back(faceNormals[i + 1]);
	}
    }

    face.clear();
    faceNormals.clear();
    if (faceCount)
	(*faceCount)++;
    if (faceStamp && seen.size() == pointCount) {
	if (*faceStamp == UINT_MAX) {
	    for (size_t i = 0; i < seen.size(); i++)
		seen[i] = 0;
	    *faceStamp = 1;
	} else {
	    (*faceStamp)++;
	}
    }
    return 1;
}

static int
indexed_faces_to_triangles(const int *indices,
			   size_t indexCount,
			   size_t pointCount,
			   std::vector<int32_t> &triangles,
			   const vect_t *normals = NULL,
			   size_t normalCount = 0,
			   std::vector<SbVec3f> *triangleNormals = NULL)
{
    if (!indices || !indexCount || !pointCount ||
	pointCount > static_cast<size_t>(INT_MAX) ||
	indexCount > static_cast<size_t>(INT_MAX))
	return 0;

    const int useNormals = normals && normalCount && triangleNormals;
    size_t normalIndex = 0;
    size_t faceCount = 0;
    unsigned int faceStamp = 1;
    std::vector<unsigned int> seen(pointCount, 0);
    std::vector<int32_t> face;
    std::vector<SbVec3f> faceNormals;

    for (size_t i = 0; i < indexCount; i++) {
	const int idx = indices[i];
	if (idx < 0) {
	    if (idx != -1 || !indexed_face_finish(face, faceNormals,
						  pointCount, triangles,
						  triangleNormals, &faceCount,
						  &faceStamp, seen))
		return 0;
	    continue;
	}

	if (static_cast<size_t>(idx) >= pointCount)
	    return 0;
	if (seen[static_cast<size_t>(idx)] == faceStamp)
	    return 0;
	seen[static_cast<size_t>(idx)] = faceStamp;
	face.push_back(static_cast<int32_t>(idx));
	if (useNormals) {
	    if (normalIndex >= normalCount)
		return 0;
	    faceNormals.push_back(SbVec3f(
				      static_cast<float>(normals[normalIndex][X]),
				      static_cast<float>(normals[normalIndex][Y]),
				      static_cast<float>(normals[normalIndex][Z])));
	    normalIndex++;
	}
    }

    if (!face.empty() && !indexed_face_finish(face, faceNormals, pointCount,
	    triangles, triangleNormals, &faceCount, &faceStamp, seen))
	return 0;
    if (useNormals && normalIndex != normalCount)
	return 0;
    if (useNormals && triangleNormals->size() != triangles.size())
	return 0;
    return faceCount > 0 && !triangles.empty();
}

static int
compact_triangle_points(const point_t *points,
		       size_t pointCount,
		       std::vector<int32_t> &triangles,
		       std::vector<fastf_t> &compactPoints,
		       SbBox3f &bounds)
{
    if (!points || !pointCount || triangles.empty())
	return 0;

    std::vector<int32_t> remap(pointCount, -1);
    compactPoints.clear();
    compactPoints.reserve(std::min(pointCount, triangles.size()) * 3);
    bounds.makeEmpty();
    for (int32_t &index : triangles) {
	if (index < 0 || static_cast<size_t>(index) >= pointCount)
	    return 0;
	int32_t &mapped = remap[static_cast<size_t>(index)];
	if (mapped < 0) {
	    const point_t &point = points[index];
	    if (!std::isfinite(point[X]) || !std::isfinite(point[Y]) ||
		    !std::isfinite(point[Z]))
		return 0;
	    mapped = static_cast<int32_t>(compactPoints.size() / 3);
	    compactPoints.push_back(point[X]);
	    compactPoints.push_back(point[Y]);
	    compactPoints.push_back(point[Z]);
	    bounds.extendBy(SbVec3f(static_cast<float>(point[X]),
		static_cast<float>(point[Y]), static_cast<float>(point[Z])));
	}
	index = mapped;
    }
    return !compactPoints.empty() && !bounds.isEmpty();
}


static int
cad_mesh_part_geometry_from_indexed_face_set(
	const struct rt_primitive_indexed_face_set *faceSet,
	Obol::PartGeometryBuilder &geometry)
{
    if (!faceSet || !faceSet->points || !faceSet->point_count ||
	!faceSet->indices || !faceSet->index_count)
	return 0;

    size_t cornerCount = 0;
    for (size_t i = 0; i < faceSet->index_count; i++) {
	if (faceSet->indices[i] >= 0)
	    cornerCount++;
    }
    const int haveCompleteNormals =
	faceSet->normals && faceSet->normal_count == cornerCount;
    std::vector<int32_t> triangles;
    std::vector<SbVec3f> normals;
    if (!indexed_faces_to_triangles(faceSet->indices, faceSet->index_count,
	faceSet->point_count, triangles,
	haveCompleteNormals ? faceSet->normals : NULL,
	haveCompleteNormals ? faceSet->normal_count : 0,
	haveCompleteNormals ? &normals : NULL))
	return 0;

    Obol::TriMesh mesh;
    mesh.bounds.makeEmpty();
    mesh.positions.reserve(faceSet->point_count);
    for (size_t i = 0; i < faceSet->point_count; i++) {
	const SbVec3f point(
	    static_cast<float>(faceSet->points[i][X]),
	    static_cast<float>(faceSet->points[i][Y]),
	    static_cast<float>(faceSet->points[i][Z]));
	mesh.positions.push_back(point);
	mesh.bounds.extendBy(point);
    }
    /* Keep authored corner normals when present; otherwise publish smooth
     * crease-aware normals so Obol does not fall back to flat triangles. */
    sanitize_triangle_normals(normals, mesh.positions, triangles);
    mesh.indices.reserve(triangles.size());
    for (const int32_t index : triangles) {
	if (index < 0 || static_cast<size_t>(index) >= faceSet->point_count)
	    return 0;
	mesh.indices.push_back(static_cast<uint32_t>(index));
    }
    if (mesh.bounds.isEmpty() || mesh.indices.empty())
	return 0;
    if (!canonicalize_corner_normal_mesh(mesh, normals))
	return 0;
    geometry.shaded = std::move(mesh);
    return 1;
}

struct BObolOwnedStagedTriangleMesh {
    std::vector<fastf_t> points;
    std::vector<fastf_t> normals;
    std::vector<int> faces;
    std::vector<float> featureEdgePoints;
};

int
cad_mesh_part_geometry_from_staged_source(
	const BObolStagedSourceMesh &staged,
	Obol::PartGeometryBuilder &geometry)
{
    if (!staged.isValid() ||
	staged.pointCount > static_cast<size_t>(UINT32_MAX) ||
	staged.faceCount > SIZE_MAX / 3)
	return 0;

    Obol::TriMesh mesh;
    mesh.bounds.makeEmpty();
    mesh.positions.reserve(staged.pointCount);
    for (size_t i = 0; i < staged.pointCount; ++i) {
	const SbVec3f point(
	    static_cast<float>(staged.points[i][X]),
	    static_cast<float>(staged.points[i][Y]),
	    static_cast<float>(staged.points[i][Z]));
	mesh.positions.push_back(point);
	mesh.bounds.extendBy(point);
    }

    const size_t indexCount = staged.faceCount * 3;
    std::vector<int32_t> indices;
    indices.reserve(indexCount);
    for (size_t i = 0; i < indexCount; ++i) {
	const int index = staged.faces[i];
	if (index < 0 || static_cast<size_t>(index) >= staged.pointCount)
	    return 0;
	indices.push_back(static_cast<int32_t>(index));
    }

    std::vector<SbVec3f> normals;
    if (staged.normals) {
	normals.reserve(indexCount);
	for (size_t i = 0; i < indexCount; ++i) {
	    normals.push_back(SbVec3f(
		static_cast<float>(staged.normals[i][X]),
		static_cast<float>(staged.normals[i][Y]),
		static_cast<float>(staged.normals[i][Z])));
	}
    }
    sanitize_triangle_normals(normals, mesh.positions, indices);

    mesh.indices.reserve(indexCount);
    for (const int32_t index : indices)
	mesh.indices.push_back(static_cast<uint32_t>(index));
    if (mesh.bounds.isEmpty() || mesh.indices.empty() ||
	!canonicalize_corner_normal_mesh(mesh, normals))
	return 0;

    geometry.shaded = std::move(mesh);
    geometry.shadedCullBackfaces = staged.shadedCullBackfaces != 0;
    return 1;
}

unsigned long long
cad_brep_shaded_asset_key(struct db_i *dbip, struct directory *dp,
	const struct bg_tess_tol *ttol, const struct bn_tol *tol)
{
    if (!dbip || !dp || !ttol || !tol)
	return 0;
    struct bu_external external = BU_EXTERNAL_INIT_ZERO;
    if (db_get_external(&external, dp, dbip) != 0)
	return 0;
    struct bu_data_hash_state *hash = bu_data_hash_create();
    /* Version four requires a validated indexed-face-set with improved
     * curved-surface display tessellation and optional B-Rep 3-D edge
     * segments. */
    static const char contract[] =
	"BObol-display-asset:shaded-triangles:brep-indexed-face-set-v4:";
    bu_data_hash_update(hash, contract, sizeof(contract));
    bu_data_hash_update(hash, BOBOL_MESH_LOD_PROVIDER_VERSION,
	strlen(BOBOL_MESH_LOD_PROVIDER_VERSION));
    bu_data_hash_update(hash, external.ext_buf, external.ext_nbytes);
    const double tess[] = {
	ttol->abs, ttol->rel, ttol->norm, ttol->absmax, ttol->absmin,
	ttol->relmax, ttol->relmin, ttol->rel_lmax, ttol->rel_lmin
    };
    const double geometric[] = {
	tol->dist, tol->dist_sq, tol->perp, tol->para
    };
    bu_data_hash_update(hash, tess, sizeof(tess));
    bu_data_hash_update(hash, geometric, sizeof(geometric));
    unsigned long long key = bu_data_hash_val(hash);
    bu_data_hash_destroy(hash);
    bu_free_external(&external);
    return key ? key : 1;
}

std::shared_ptr<BObolStagedSourceMesh>
cad_staged_mesh_from_primitive_face_set(
    struct db_i *dbip, struct directory *dp, struct rt_db_internal *intern,
    const struct bg_tess_tol *ttol, const struct bn_tol *tol,
    uint32_t sourceRevision, BObolSourceMeshRequest &request,
    int (*cancel)(void *), void *cancelData)
{
    request.clear();
    if (!dbip || !dp || !internal_payload_magic_valid(intern) ||
	!intern->idb_meth->ft_indexed_face_set || !ttol || !tol)
	return std::shared_ptr<BObolStagedSourceMesh>();

    struct rt_primitive_indexed_face_set faceSet;
    struct bv_view_info viewInfo = BV_VIEW_INFO_INIT;
    memset(&faceSet, 0, sizeof(faceSet));
    int result;
    if (cancel && intern->idb_type == ID_BREP) {
	result = rt_brep_indexed_face_set_cancellable(&faceSet, intern, ttol, tol,
	    cancel, cancelData);
    } else {
	result = intern->idb_meth->ft_indexed_face_set(&faceSet, intern, ttol, tol,
	    &viewInfo);
    }
    if (result != BRLCAD_OK || (cancel && cancel(cancelData))) {
	primitive_indexed_face_set_free(&faceSet);
	return std::shared_ptr<BObolStagedSourceMesh>();
    }

    size_t cornerCount = 0;
    for (size_t i = 0; i < faceSet.index_count; ++i)
	if (faceSet.indices[i] >= 0)
	    ++cornerCount;
    const bool haveNormals =
	faceSet.normals && faceSet.normal_count == cornerCount;
    std::vector<int32_t> triangles;
    std::vector<SbVec3f> triangleNormals;
    if (!indexed_faces_to_triangles(faceSet.indices, faceSet.index_count,
	    faceSet.point_count, triangles,
	    haveNormals ? faceSet.normals : NULL,
	    haveNormals ? faceSet.normal_count : 0,
	    haveNormals ? &triangleNormals : NULL) ||
	triangles.size() / 3 > static_cast<size_t>(INT_MAX)) {
	primitive_indexed_face_set_free(&faceSet);
	return std::shared_ptr<BObolStagedSourceMesh>();
    }

    std::shared_ptr<BObolOwnedStagedTriangleMesh> owned =
	std::make_shared<BObolOwnedStagedTriangleMesh>();
    SbBox3f bounds;
    if (!compact_triangle_points(faceSet.points, faceSet.point_count, triangles,
	    owned->points, bounds)) {
	primitive_indexed_face_set_free(&faceSet);
	return std::shared_ptr<BObolStagedSourceMesh>();
    }
    owned->faces.reserve(triangles.size());
    for (const int32_t index : triangles)
	owned->faces.push_back(static_cast<int>(index));
    if (haveNormals && triangleNormals.size() == triangles.size()) {
	owned->normals.resize(triangleNormals.size() * 3);
	for (size_t i = 0; i < triangleNormals.size(); ++i)
	    for (size_t axis = 0; axis < 3; ++axis)
		owned->normals[i * 3 + axis] = triangleNormals[i][axis];
    }
    if (faceSet.feature_edges && faceSet.feature_edge_count > 0 &&
	faceSet.points && faceSet.point_count > 0) {
	owned->featureEdgePoints.reserve(faceSet.feature_edge_count * 6);
	for (size_t i = 0; i < faceSet.feature_edge_count; ++i) {
	    const int a = faceSet.feature_edges[i * 2];
	    const int b = faceSet.feature_edges[i * 2 + 1];
	    if (a < 0 || b < 0 || a == b ||
		static_cast<size_t>(a) >= faceSet.point_count ||
		static_cast<size_t>(b) >= faceSet.point_count)
		continue;
	    owned->featureEdgePoints.push_back(
		static_cast<float>(faceSet.points[a][X]));
	    owned->featureEdgePoints.push_back(
		static_cast<float>(faceSet.points[a][Y]));
	    owned->featureEdgePoints.push_back(
		static_cast<float>(faceSet.points[a][Z]));
	    owned->featureEdgePoints.push_back(
		static_cast<float>(faceSet.points[b][X]));
	    owned->featureEdgePoints.push_back(
		static_cast<float>(faceSet.points[b][Y]));
	    owned->featureEdgePoints.push_back(
		static_cast<float>(faceSet.points[b][Z]));
	}
    }
    primitive_indexed_face_set_free(&faceSet);
    if (bounds.isEmpty() || owned->faces.empty())
	return std::shared_ptr<BObolStagedSourceMesh>();

    std::shared_ptr<BObolStagedSourceMesh> staged =
	std::make_shared<BObolStagedSourceMesh>();
    staged->owner = owned;
    staged->points = reinterpret_cast<const point_t *>(owned->points.data());
    staged->normals = owned->normals.empty() ? NULL :
	reinterpret_cast<const vect_t *>(owned->normals.data());
    staged->faces = owned->faces.data();
    staged->pointCount = owned->points.size() / 3;
    staged->faceCount = owned->faces.size() / 3;
    staged->featureEdgePoints = owned->featureEdgePoints.empty() ? NULL :
	owned->featureEdgePoints.data();
    staged->featureEdgePointCount = owned->featureEdgePoints.size() / 3;
    staged->contentKey = cad_brep_shaded_asset_key(dbip, dp, ttol, tol);
    staged->shadedCullBackfaces = 0;
    staged->assetName = dp->d_namep ? dp->d_namep : "";
    staged->sourceRevision = sourceRevision;
    staged->byteCount = owned->points.size() * sizeof(fastf_t) +
	owned->normals.size() * sizeof(fastf_t) +
	owned->faces.size() * sizeof(int);
    if (!staged->contentKey || !staged->isValid())
	return std::shared_ptr<BObolStagedSourceMesh>();

    request.faceCount = staged->faceCount;
    request.pointCount = staged->pointCount;
    request.bounds = bounds;
    request.meshAssetBounds = bounds;
    request.meshAssetName = staged->assetName;
    request.meshAssetTessellationAbsTol = ttol->abs;
    request.meshAssetTessellationRelTol = ttol->rel;
    request.meshAssetTessellationNormTol = ttol->norm;
    return staged;
}

std::shared_ptr<BObolStagedSourceMesh>
bobol_database_brep_staged_mesh_variant(
    struct db_i *dbip, const char *name, const struct bg_tess_tol *ttol,
    uint64_t contentKey, uint32_t sourceRevision,
    BObolSourceMeshRequest &request, int (*cancel)(void *), void *cancelData)
{
    request.clear();
    if (!dbip || !name || !name[0] || !ttol || !contentKey ||
	(cancel && cancel(cancelData)))
	return std::shared_ptr<BObolStagedSourceMesh>();
    struct directory *dp = db_lookup(dbip, name, LOOKUP_QUIET);
    if (!dp || dp->d_minor_type != DB5_MINORTYPE_BRLCAD_BREP)
	return std::shared_ptr<BObolStagedSourceMesh>();
    struct rt_db_internal intern;
    RT_DB_INTERNAL_INIT(&intern);
    if (rt_db_get_internal(&intern, dp, dbip, NULL) < 0)
	return std::shared_ptr<BObolStagedSourceMesh>();
    const struct bn_tol tol = BN_TOL_INIT_TOL;
    std::shared_ptr<BObolStagedSourceMesh> staged =
	cad_staged_mesh_from_primitive_face_set(
	    dbip, dp, &intern, ttol, &tol, sourceRevision, request,
	    cancel, cancelData);
    rt_db_free_internal(&intern);
    if (!staged)
	return staged;
    /* The view allocator derives this identity from the validated canonical
     * asset plus a discrete tolerance band.  Do not let the helper's direct
     * database hash create a second logical identity for the same band. */
    staged->contentKey = contentKey;
    return staged;
}

int
cad_mesh_part_geometry_from_primitive_face_set(
	struct rt_db_internal *intern, const struct bg_tess_tol *ttol,
	const struct bn_tol *tol, Obol::PartGeometryBuilder &geometry)
{
    if (!internal_payload_magic_valid(intern) ||
	!intern->idb_meth->ft_indexed_face_set || !ttol || !tol)
	return 0;

    struct rt_primitive_indexed_face_set faceSet;
    struct bv_view_info viewInfo = BV_VIEW_INFO_INIT;
    memset(&faceSet, 0, sizeof(faceSet));
    const int ret = intern->idb_meth->ft_indexed_face_set(&faceSet, intern,
	ttol, tol, &viewInfo);
    const int converted = ret == BRLCAD_OK ?
	cad_mesh_part_geometry_from_indexed_face_set(&faceSet, geometry) : 0;
    primitive_indexed_face_set_free(&faceSet);
    return converted;
}

SoBRLMeshShape *
mesh_from_indexed_face_set(const struct rt_primitive_indexed_face_set *faceSet,
			   const SoBRLDatabaseSource *source)
{
    if (!faceSet || !faceSet->points || !faceSet->point_count ||
	!faceSet->indices || !faceSet->index_count ||
	faceSet->point_count > static_cast<size_t>(INT_MAX))
	return NULL;

    size_t cornerCount = 0;
    for (size_t i = 0; i < faceSet->index_count; i++) {
	if (faceSet->indices[i] >= 0)
	    cornerCount++;
    }
    const int haveCompleteNormals =
	faceSet->normals && faceSet->normal_count == cornerCount;
    std::vector<int32_t> triangles;
    std::vector<SbVec3f> normals;
    if (!indexed_faces_to_triangles(faceSet->indices, faceSet->index_count,
				    faceSet->point_count, triangles,
				    haveCompleteNormals ? faceSet->normals : NULL,
				    haveCompleteNormals ? faceSet->normal_count : 0,
				    haveCompleteNormals ? &normals : NULL))
	return NULL;
    if (triangles.size() > static_cast<size_t>(INT_MAX))
	return NULL;
    if (haveCompleteNormals && normals.size() > static_cast<size_t>(INT_MAX))
	return NULL;

    std::vector<SbVec3f> points;
    points.reserve(faceSet->point_count);
    for (size_t i = 0; i < faceSet->point_count; i++) {
	points.push_back(SbVec3f(
			     static_cast<float>(faceSet->points[i][X]),
			     static_cast<float>(faceSet->points[i][Y]),
			     static_cast<float>(faceSet->points[i][Z])));
    }
    sanitize_triangle_normals(normals, points, triangles);

    uint32_t threshold = source ? source->lodBotThreshold.getValue() : 0;
    SoBRLMeshShape *shape = (threshold > 0 &&
			     triangles.size() / 3 >= static_cast<size_t>(threshold)) ?
			    new SoBRLLodMeshShape : new SoBRLMeshShape;
    SbModernUtils::SoNodeRef owner(shape);
    shape->setIndexedTriangles(points.data(),
			       static_cast<int>(points.size()),
			       triangles.data(),
			       static_cast<int>(triangles.size()),
			       normals.empty() ? NULL : normals.data(),
			       static_cast<int>(normals.size()));
    owner.release()->unrefNoDelete();
    return shape;
}

static SoBRLMeshShape *
mesh_from_primitive_face_set(struct rt_db_internal *intern,
			     const SoBRLDatabaseSource *source)
{
    if (!internal_payload_magic_valid(intern) || !intern->idb_meth->ft_indexed_face_set)
	return NULL;

    struct rt_primitive_indexed_face_set faceSet;
    struct bv_view_info viewInfo = BV_VIEW_INFO_INIT;
    struct bg_tess_tol ttol = source_tess_tol(source);
    struct bn_tol tol = BN_TOL_INIT_TOL;
    memset(&faceSet, 0, sizeof(faceSet));

    int ret = intern->idb_meth->ft_indexed_face_set(&faceSet, intern,
	      &ttol, &tol, &viewInfo);
    if (ret != BRLCAD_OK) {
	primitive_indexed_face_set_free(&faceSet);
	return NULL;
    }

    SoBRLMeshShape *shape = mesh_from_indexed_face_set(&faceSet, source);
    primitive_indexed_face_set_free(&faceSet);
    return shape;
}

static void
publish_lod_result_metadata(SoBRLMeshShape *shape,
			    const BObolLodResult &result)
{
    if (!shape || result.providerStatus != BOBOL_LOD_PROVIDER_READY)
	return;

    (void)shape->applyStagedLodResult(result, &result.request);
}

void
publish_lod_mesh_if_available(SoBRLMeshShape *shape,
			      const SoBRLDatabaseSource *source,
			      struct db_i *dbip,
			      const char *sourceName)
{
    if (!shape || !dbip || !sourceName)
	return;
    if (!source_mesh_lod_active(source))
	return;

    struct BObolMeshLodCacheStatus status =
	    BOBOL_MESH_LOD_CACHE_STATUS_INIT;
    if (bobol_mesh_lod_cache_status(dbip, sourceName, &status) != BRLCAD_OK)
	return;
    /* Scene realization is the foreground, time-to-first-frame path.  A
     * missing or stale LoD payload is generated by BObolLodService after the
     * source mesh request is published; generating it here makes a cold draw
     * block for tens of seconds on large BoTs. */
    if (!status.has_cache_key || !status.has_cached_payload ||
	status.stale_cache_entry)
	return;

    struct BObolMeshLod *lod = bobol_mesh_lod_get(dbip, sourceName);
    if (!lod)
	return;

    struct BObolMeshLodInfo info = BOBOL_MESH_LOD_INFO_INIT;
    struct BObolMeshLodHierarchyInfo hierarchy =
	BOBOL_MESH_LOD_HIERARCHY_INFO_INIT;
    if (bobol_mesh_lod_hierarchy_info_get(lod, &hierarchy) &&
	bobol_mesh_lod_load_cut(lod, hierarchy.min_cut, 0) >= 0 &&
	bobol_mesh_lod_info_get(lod, &info)) {
	BObolLodRequest request;
	shape->makeLodRequest(request,
	    dbip->dbi_filename ? dbip->dbi_filename : "",
	    source ? source->sourceRevision.getValue() : 0,
	    source ? source->viewRevision.getValue() : 0,
	    0,
	    BOBOL_LOD_DRAW_SHADED,
	    "bobol_mesh_lod",
	    BOBOL_MESH_LOD_PROVIDER_VERSION,
	    BOBOL_LOD_QUALITY_FAST_DISPLAY);
	request.sourceContentHash = status.cache_key;
	if (request.objectPath.getLength() == 0)
	    request.objectPath = sourceName;
	if (request.objectName.getLength() == 0)
	    request.objectName = sourceName;
	request.bounds = SbBox3f(
			     SbVec3f(static_cast<float>(info.bmin[X]),
				     static_cast<float>(info.bmin[Y]),
				     static_cast<float>(info.bmin[Z])),
			     SbVec3f(static_cast<float>(info.bmax[X]),
				     static_cast<float>(info.bmax[Y]),
				     static_cast<float>(info.bmax[Z])));
	BObolLodResult result =
	    bobol_lod_result_from_mesh_lod_info(request, info, &status);
	struct BObolMeshLodData data;
	if (result.providerStatus == BOBOL_LOD_PROVIDER_READY &&
	    bobol_mesh_lod_data_get(lod, &data))
	    (void)bobol_lod_mesh_payload_from_mesh_lod_data(result.mesh,
		data);
	publish_lod_result_metadata(shape, result);
	bobol_mesh_lod_memshrink(lod);
    }

    bobol_mesh_lod_destroy(lod);
}

static SoBRLMeshShape *
mesh_from_nmg_region(struct nmgregion *r, struct bu_list *vlfree,
		     const struct bn_tol *tol)
{
    if (!r || !r->m_p || !vlfree || !tol)
	return NULL;

    /* librt's converter skips the quadratic edge-fusion pipeline for clean
     * primitive tessellations and retains it only as a degenerate fallback. */
    struct rt_bot_internal *bot = nmg_mdl_to_bot(r->m_p, vlfree, tol);
    if (!bot)
	return NULL;

    SoBRLMeshShape *shape = mesh_from_bot(bot, NULL);
    if (bot->vertices)
	bu_free(bot->vertices, "temporary tessellation BOT vertices");
    if (bot->faces)
	bu_free(bot->faces, "temporary tessellation BOT faces");
    bu_free(bot, "temporary tessellation BOT");
    return shape;
}

static SoBRLMeshShape *
mesh_from_tessellated_internal(struct rt_db_internal *intern,
			       const SoBRLDatabaseSource *source)
{
    if (!internal_payload_magic_valid(intern))
	return NULL;

    struct bg_tess_tol ttol = source_tess_tol(source);
    struct bn_tol tol = BN_TOL_INIT_TOL;
    struct bu_list vlfree;
    struct model *m = NULL;
    struct nmgregion *r = NULL;
    SoBRLMeshShape *shape = NULL;
    int ret = -1;

    BU_LIST_INIT(&vlfree);
    m = nmg_mm();
    if (!m)
	return NULL;

    if (!BU_SETJUMP) {
	ret = rt_obj_tess(&r, m, intern, &ttol, &tol);
    } else {
	BU_UNSETJUMP;
	nmg_km(m);
	bu_list_free(&vlfree);
	return NULL;
    }
    BU_UNSETJUMP;

    if (ret == 0 && r)
	shape = mesh_from_nmg_region(r, &vlfree, &tol);

    nmg_km(m);
    bu_list_free(&vlfree);
    return shape;
}

SoBRLMeshShape *
mesh_from_internal(struct rt_db_internal *intern,
		   const SoBRLDatabaseSource *source)
{
    if (!internal_payload_magic_valid(intern))
	return NULL;

    switch (intern->idb_type) {
	case ID_BOT:
	    return mesh_from_bot(static_cast<const struct rt_bot_internal *>(intern->idb_ptr), source);
	default:
	    break;
    }

    SoBRLMeshShape *faceSetShape = mesh_from_primitive_face_set(intern,
				   source);
    if (faceSetShape)
	return faceSetShape;

    return mesh_from_tessellated_internal(intern, source);
}

int
cad_mesh_part_geometry_from_tessellated_internal(
	struct rt_db_internal *intern, const struct bg_tess_tol *ttol,
	const struct bn_tol *tol, Obol::PartGeometryBuilder &geometry)
{
    if (!internal_payload_magic_valid(intern) || !ttol || !tol)
	return 0;

    struct bu_list vlfree;
    struct model *model = nmg_mm();
    struct nmgregion *region = NULL;
    int ret = -1;
    BU_LIST_INIT(&vlfree);
    if (!model)
	return 0;

    if (!BU_SETJUMP) {
	ret = rt_obj_tess(&region, model, intern, ttol, tol);
    } else {
	BU_UNSETJUMP;
	nmg_km(model);
	bu_list_free(&vlfree);
	return 0;
    }
    BU_UNSETJUMP;

    struct rt_bot_internal *bot = NULL;
    if (ret == 0 && region) {
	if (!BU_SETJUMP) {
	    bot = nmg_mdl_to_bot(region->m_p, &vlfree, tol);
	} else {
	    BU_UNSETJUMP;
	    bot = NULL;
	}
	BU_UNSETJUMP;
    }
    const int converted = bot ?
	cad_mesh_part_geometry_from_bot(bot, geometry) : 0;
    if (bot) {
	if (bot->vertices)
	    bu_free(bot->vertices, "prefill tessellation BOT vertices");
	if (bot->faces)
	    bu_free(bot->faces, "prefill tessellation BOT faces");
	bu_free(bot, "prefill tessellation BOT");
    }
    nmg_km(model);
    bu_list_free(&vlfree);
    return converted;
}


int
cad_mesh_part_geometry_from_internal(struct rt_db_internal *intern,
	const SoBRLDatabaseSource *source, Obol::PartGeometryBuilder &geometry)
{
    if (!internal_payload_magic_valid(intern))
	return 0;
    if (intern->idb_type == ID_BOT)
	return cad_mesh_part_geometry_from_bot(
	    static_cast<const struct rt_bot_internal *>(intern->idb_ptr), geometry);

    struct bg_tess_tol ttol = source_tess_tol(source);
    struct bn_tol tol = BN_TOL_INIT_TOL;
    if (intern->idb_meth && intern->idb_meth->ft_indexed_face_set &&
	cad_mesh_part_geometry_from_primitive_face_set(intern, &ttol, &tol,
	    geometry))
	return 1;
    return cad_mesh_part_geometry_from_tessellated_internal(intern, &ttol,
	&tol, geometry);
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
