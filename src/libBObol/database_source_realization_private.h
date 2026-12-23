/*     D A T A B A S E _ S O U R C E _ R E A L I Z A T I O N _ P R I V A T E . H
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

#ifndef LIBBOBOL_DATABASE_SOURCE_REALIZATION_PRIVATE_H
#define LIBBOBOL_DATABASE_SOURCE_REALIZATION_PRIVATE_H

#include "database_source_private.h"
#include "database_source_material_color_private.h"
#include "database_source_realization.h"

#include "bg/defines.h"
#include "bn/tol.h"
#include "raytrace.h"
#include "rt/db_fullpath.h"
#include "rt/tree.h"

#include <Inventor/SbBox3f.h>
#include <Inventor/SbMatrix.h>
#include <Inventor/SbString.h>

#include <cstdint>
#include <memory>
#include <optional>
#include <string>
#include <vector>

struct db_i;
struct directory;
struct db_tree_state;
struct bv_view_info;
struct rt_primitive_indexed_face_set;
struct rt_primitive_lod_realization;
struct BObolAnnotationPlotRange;
class SoBRLMeshShape;
class SoBRLVListShape;
class SoMatrixTransform;
class SoNode;

namespace Obol {
struct CadDisplayPlane;
class PartGeometryBuilder;
struct TriMesh;
}

struct owned_leaf_internal {
    struct rt_db_internal local;
    struct rt_db_internal *intern;
    bool ownsLocal;

    owned_leaf_internal(void) : intern(NULL), ownsLocal(false)
    {
	RT_DB_INTERNAL_INIT(&local);
    }

    ~owned_leaf_internal(void)
    {
	if (ownsLocal)
	    rt_db_free_internal(&local);
    }
};

/* Shared realization helpers across database_source*.cpp (hidden linkage). */
union tree *make_nop_tree(void);
int source_record_draw_mode(const SoBRLDatabaseSource *source);
SbBox3f database_source_box_from_minmax(const SbVec3f &bmin,
    const SbVec3f &bmax);
const char *lookup_name_from_path(const SbString &path);
std::string stable_name_from_path(const char *path, int fallbackToPath);
int source_uses_evaluated_wire_realization(const SoBRLDatabaseSource *source);
int source_uses_evaluated_points_realization(const SoBRLDatabaseSource *source);
uint64_t source_stable_compact_handle_id(const SoBRLDatabaseSource *source);
SbString source_record_identity(const SoBRLDatabaseSource *source,
    const char *recordPath);
SbString source_realization_identity(const SoBRLDatabaseSource *source,
    uint32_t revision);
SbString source_realization_identity(const SoBRLDatabaseSource *source);
SbBool source_view_lod_active(const SoBRLDatabaseSource *source);
SbBool source_csg_lod_active(const SoBRLDatabaseSource *source);
void source_view_info(struct bv_view_info *info,
    const SoBRLDatabaseSource *source);
fastf_t source_lod_solid_size(const SoBRLDatabaseSource *source,
    const SbBox3f &localBounds);
int remove_source_placement_transform(SoBRLDatabaseSource *source);
const char *database_source_placement_transform_name(void);
SoMatrixTransform *source_placement_transform(SoBRLDatabaseSource *source);
const SoMatrixTransform *source_placement_transform(const SoBRLDatabaseSource *source);
bool source_retains_realized_child(SoNode *child);
bool source_external_realization_supports_draw_mode(
    const SoBRLDatabaseSource &source, int mode);
bool invalidation_revokes_source_contract(uint32_t reason);
void database_source_add_realized_child(SoBRLDatabaseSource *source,
    SoNode *child);
const BObolCachedPartGeometry *find_wire_cad_geometry_any(
    const BObolDatabaseSourceRealizationCache *cache, const std::string &key);
void cache_mesh_cad_source_request(BObolDatabaseSourceRealizationCache *cache,
    const std::string &key, const BObolSourceMeshRequest &request);
void sync_realized_shape_owner_state_in_node(SoNode *node,
    const SoBRLDatabaseSource *source);
void primitive_realization_line_set_free(
    struct rt_primitive_lod_realization *realization);
int32_t primitive_realization_command_to_vlist_command(int command);
SoBRLVListShape *vlist_from_primitive_realization_line_set(
    struct rt_primitive_lod_realization *realization,
    const char *geometryKind);
int plot_internal_to_vlist_geometry(
    std::vector<SbVec3f> &points,
    std::vector<int32_t> &commands,
    struct rt_db_internal *intern,
    const struct bg_tess_tol *ttol,
    const struct bn_tol *tol,
    std::optional<Obol::CadDisplayPlane> *displayPlane = NULL,
    std::vector<float> *widths = NULL, Obol::TriMesh *fills = NULL,
    std::vector<BObolAnnotationPlotRange> *annotationRanges = NULL);
SoBRLVListShape *vlist_from_bot_wireframe(const struct rt_bot_internal *bot);
bool primitive_is_annotation(int internalType, const char *typeLabel);
SoBRLVListShape *vlist_from_plot_internal(struct rt_db_internal *intern,
    const SoBRLDatabaseSource *source,
    const struct bg_tess_tol *plotTtol = NULL,
    const struct bn_tol *plotTol = NULL);
SoBRLVListShape *vlist_from_lod_realization_internal(
    struct rt_db_internal *intern,
    const SoBRLDatabaseSource *source,
    const SbBox3f &localBounds,
    const struct bn_tol *plotTol = NULL);
SbBool source_bounds_for_realized_node(const SoNode *node,
    const SbMatrix &matrix, SbBox3f &bounds);
int construct_prototype_wireframe(SoBRLDatabaseSource *source);
std::string database_lookup_path_from_source_path(const SbString &path);
uint64_t database_source_encoded_source_bytes(const struct db_i *dbip,
    const struct directory *dp);
int source_uses_evaluated_path_realization(const SoBRLDatabaseSource *source);
int cad_wire_part_geometry_from_line_set(const std::vector<SbVec3f> &points,
    const std::vector<int32_t> &commands, Obol::PartGeometryBuilder &geometry,
    const std::vector<float> *widths = NULL,
    const std::vector<BObolAnnotationPlotRange> *annotationRanges = NULL);
int cad_wire_part_geometry_from_aabb(const SbBox3f &bounds,
    Obol::PartGeometryBuilder &geometry);
int cad_source_mesh_request_from_bot(BObolSourceMeshRequest &request,
    const struct rt_bot_internal *bot);
struct bg_tess_tol source_tess_tol(const SoBRLDatabaseSource *source);
SbBool source_mesh_lod_active(const SoBRLDatabaseSource *source);
void source_lod_cache_key_append(std::string &cacheKey,
    const SoBRLDatabaseSource *source,
    const SbBox3f &localBounds,
    bool viewIndependent = false);
SbBool local_bounds_from_internal(struct rt_db_internal *intern,
    SbBox3f &bounds);
std::string realize_walk_instance_identity(const struct db_tree_state *tsp,
    const struct db_full_path *pathp);
SbMatrix mat_to_sbmatrix(const mat_t mat);
std::string realize_geometry_cache_key(const struct directory *dp);
const char *primitive_type_label(const struct rt_db_internal *intern);
bool primitive_uses_wire_in_mesh_mode(int internalType);
bool internal_payload_magic_valid(const struct rt_db_internal *intern);
BObolRealizedShapeSummary compact_occurrence_summary(
    const SoBRLDatabaseSource *source,
    const char *path, const char *sourceName, const char *sourceType,
    const char *geometryKind, uint32_t sourceId, int shapeKind);
BObolRealizedShapeSummary compact_occurrence_database_summary(
    const SoBRLDatabaseSource *source,
    const struct db_tree_state *tsp, const struct db_full_path *fullPath,
    const char *path,
    const char *sourceName, const char *sourceType,
    const char *geometryKind, uint32_t sourceId, int shapeKind,
    BObolMaterialColorSweep *materialSweep);
void compact_source_mesh_request_sync(BObolSourceMeshRequest &request,
    const BObolRealizedShapeSummary &summary);
void compact_summary_lod_from_source_mesh_request(
    BObolRealizedShapeSummary &summary,
    const BObolSourceMeshRequest &request);
int cad_wire_part_geometry_from_plot_internal(struct rt_db_internal *intern,
    const SoBRLDatabaseSource *source, Obol::PartGeometryBuilder &geometry);
int cad_progressive_wire_part_geometry_from_provider(
    struct rt_db_internal *intern, const SoBRLDatabaseSource *source,
    Obol::PartGeometryBuilder &geometry);
int cad_wire_part_geometry_from_lod_realization_internal(
    struct rt_db_internal *intern, const SoBRLDatabaseSource *source,
    const SbBox3f &localBounds, Obol::PartGeometryBuilder &geometry,
    bool *viewDependentCsgGeometry = NULL);
int source_stream_cancelled(void *data);
SbBool source_bounds_from_database_path(SoBRLDatabaseSource *source,
    const char *path, SbBox3f &bounds,
    BObolCompactOccurrenceStream *stream = nullptr);
bool compact_stream_lod_sample_fingerprint(uint64_t &fingerprint,
    const struct rt_bot_internal *bot);
void compact_stream_lod_asset_record_store(struct db_i *dbip,
    struct directory *objectDp,
    const BObolSourceMeshRequest &objectRequest,
    const BObolSourceMeshRequest &assetRequest,
    const SbMatrix &assetToObject);

/* Primitive mesh / points realization (database_source_primitive_mesh.cpp). */
SoBRLVListShape *vlist_from_pnts(const struct rt_pnts_internal *pnts);
int cad_points_part_geometry_from_pnts(const struct rt_pnts_internal *pnts,
    Obol::PartGeometryBuilder &geometry);
int cad_mesh_part_geometry_from_staged_source(
    const BObolStagedSourceMesh &staged,
    Obol::PartGeometryBuilder &geometry);
unsigned long long cad_brep_shaded_asset_key(struct db_i *dbip,
    struct directory *dp, const struct bg_tess_tol *ttol,
    const struct bn_tol *tol);
std::shared_ptr<BObolStagedSourceMesh> cad_staged_mesh_from_primitive_face_set(
    struct db_i *dbip, struct directory *dp, struct rt_db_internal *intern,
    const struct bg_tess_tol *ttol, const struct bn_tol *tol,
    uint32_t sourceRevision, BObolSourceMeshRequest &request,
    int (*cancel)(void *) = nullptr, void *cancelData = nullptr);
int cad_mesh_part_geometry_from_primitive_face_set(
    struct rt_db_internal *intern, const struct bg_tess_tol *ttol,
    const struct bn_tol *tol, Obol::PartGeometryBuilder &geometry);
SoBRLMeshShape *mesh_from_indexed_face_set(
    const struct rt_primitive_indexed_face_set *faceSet,
    const SoBRLDatabaseSource *source);
void publish_lod_mesh_if_available(SoBRLMeshShape *shape,
    const SoBRLDatabaseSource *source,
    struct db_i *dbip,
    const char *sourceName);
SoBRLMeshShape *mesh_from_internal(struct rt_db_internal *intern,
    const SoBRLDatabaseSource *source);
int cad_mesh_part_geometry_from_tessellated_internal(
    struct rt_db_internal *intern, const struct bg_tess_tol *ttol,
    const struct bn_tol *tol, Obol::PartGeometryBuilder &geometry);
int cad_mesh_part_geometry_from_internal(struct rt_db_internal *intern,
    const SoBRLDatabaseSource *source, Obol::PartGeometryBuilder &geometry);

/* Compact mesh prefill (database_source_mesh_prefill.cpp). */
bool database_source_terminal_empty_bot(const struct rt_db_internal *intern);
int compact_mesh_prefill_cache(SoBRLDatabaseSource *source,
    BObolDatabaseSourceRealizationCache *cache, const char *treeName,
    const BObolCompactOccurrenceStream *cancel);

/* Compact parallel coverage realization (database_source_coverage.cpp). */
int compact_stream_publish_parallel_coverage(
    SoBRLDatabaseSource *source,
    BObolDatabaseSourceRealizationCache *cache,
    const char *treeName,
    BObolCompactOccurrenceStream *stream,
    uint32_t revision,
    bool *authoritativeStreamOut);

#endif /* LIBBOBOL_DATABASE_SOURCE_REALIZATION_PRIVATE_H */

/*
 * Local Variables:
 * tab-width: 8
 * mode: C++
 * indent-tabs-mode: t
 * c-file-style: "stroustrup"
 * End:
 * ex: shiftwidth=4 tabstop=8
 */
