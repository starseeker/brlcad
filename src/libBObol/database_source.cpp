/*                D A T A B A S E _ S O U R C E . C P P
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 */

#include "common.h"
#include "scalar_publication_private.h"

#include "BObol/BDatabaseSource.h"
#include "BObol/BDrawCache.h"
#include "BObol/BEvaluatedPoints.h"
#include "BObol/BExportAction.h"
#include "BObol/BLodMeshShape.h"
#include "BObol/BLodRealization.h"
#include "BObol/BLodService.h"
#include "BObol/BMaterialObject.h"
#include "BObol/BMeasureAction.h"
#include "BObol/BMeshLodCache.h"
#include "BObol/BMeshShape.h"
#include "BObol/BPickDetail.h"
#include "BObol/BSnapAction.h"
#include "BObol/BViewLod.h"
#include "BObol/BViewQuery.h"
#include "BObol/BVListShape.h"
#include "cad_assembly_private.h"
#include "cad_normals_private.h"
#include "cad_publication_private.h"
#include "compact_occurrence_registry_private.h"

#include "database_source_private.h"
#include "database_source_compact_registry_private.h"
#include "database_source_material_color_private.h"
#include "database_source_mesh_geometry_private.h"
#include "database_source_presentation_private.h"
#include "database_source_realization.h"
#include "database_source_realization_private.h"
#include "database_source_shape_sync_private.h"
#include "identity_counter_private.h"
#include "parallel_budget_private.h"
#include "performance_private.h"
#include "serialized_bot_source_private.h"
#include "transaction_fault_private.h"

#include "bg/line_layer.h"
#include "bg/pca.h"
#include "bg/trimesh.h"
#include "bg/vlist.h"
#include "bu/app.h"
#include "bu/color.h"
#include "bu/cv.h"
#include "bu/file.h"
#include "bu/hash.h"
#include "bu/list.h"
#include "bu/mapped_file.h"
#include "bu/parallel.h"
#include "bu/str.h"
#include "bu/datetime.h"
#include "bu/vls.h"
#include "nmg.h"
#include "raytrace.h"
#include "rt/func.h"
#include "rt/global.h"
#include "rt/db4.h"
#include "rt/nongeom.h"
#include "rt/db_fullpath.h"
#include "rt/display_bounds.h"
#include "rt/eval_wireframe.h"
#include "rt/primitives/annot.h"
#include "rt/primitives/brep.h"
#include "rt/tree.h"
#include "rt/vlist.h"
#include "rt/view.h"
#include "wdb.h"

#include <Inventor/SbName.h>
#include <Inventor/fields/SoFieldData.h>
#include <Inventor/fields/SoMField.h>
#include <Inventor/fields/SoSField.h>
#include <Inventor/tools/SbModernUtils.h>
#include <Inventor/SbViewportRegion.h>
#include <Inventor/actions/SoCallbackAction.h>
#include <Inventor/actions/SoGetBoundingBoxAction.h>
#include <Inventor/actions/SoGLRenderAction.h>
#include <Inventor/actions/SoRayPickAction.h>
#include <Inventor/elements/SoModelMatrixElement.h>
#include <Inventor/elements/SoViewVolumeElement.h>
#include <Inventor/elements/SoViewportRegionElement.h>
#include <Inventor/nodes/SoGroup.h>

#include <Inventor/nodes/SoMatrixTransform.h>
#include <Inventor/nodes/SoSeparator.h>
#include <Inventor/misc/SoNotification.h>
#include <Obol/cad/CadProjectedProxy.h>
#include <Inventor/sensors/SoFieldSensor.h>

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <condition_variable>
#include <deque>
#include <exception>
#include <functional>
#include <initializer_list>
#include <Inventor/misc/SoChildList.h>
#include <inttypes.h>
#include <limits.h>
#include <limits>
#include <map>
#include <math.h>
#include <memory>
#include <mutex>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <type_traits>
#include <set>
#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <string>
#include <string_view>
#include <thread>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

void realized_vlist_shape_summary(const SoBRLVListShape *shape,
	BObolRealizedShapeSummary &summary);
void realized_mesh_shape_summary(const SoBRLMeshShape *shape,
	BObolRealizedShapeSummary &summary);
BObolDatabaseSourcePublishState::BObolDatabaseSourcePublishState(void) :
    sourceInstanceKey(NULL),
    sourcePath(NULL),
    sourceRepresentationKey(NULL),
    targetGroupPath(NULL),
    database(NULL),
    drawMode(SoBRLDatabaseSource::WIREFRAME),
    representationMode(SoBRLDatabaseSource::REPRESENTATION_DEFAULT),
    sourceRevisionValid(FALSE),
    sourceRevision(0),
    inputsRevision(0),
    visible(TRUE),
    selected(FALSE),
    highlighted(FALSE),
    lineStyle(0),
    lineWidth(0),
    transparency(0.0f),
    shadedEdges(TRUE),
    colorOverride(FALSE),
    color(1.0f, 1.0f, 1.0f),
    materialColorValid(FALSE),
    materialColor(1.0f, 1.0f, 1.0f),
    materialRevision(0),
    materialPolicyValid(FALSE),
    materialPolicy(SoBRLDatabaseSource::MATERIAL_INHERIT),
    roleFlagsValid(FALSE),
    roleFlags(SoBRLDatabaseSource::REALIZATION_ROLE_NONE),
    realizationStateValid(FALSE),
    realizationStatus(SoBRLDatabaseSource::UNREALIZED),
    realizedSourceRevision(0),
    realizedInputsRevision(0),
    staleReason(SoBRLDatabaseSource::STALE_SOURCE),
    realizationDiagnostic(NULL),
    viewPolicyValid(FALSE),
    viewDependent(FALSE),
    csgLodEnabled(FALSE),
    meshLodEnabled(FALSE),
    viewScale(0.0f),
    lodScale(1.0f),
    viewWidth(0),
    viewHeight(0),
    botThreshold(0),
    curveScale(0.0f),
    pointScale(0.0f),
    placementValid(FALSE),
    drawMatrixValid(FALSE),
    drawMatrix(SbMatrix::identity()),
    drawCenterValid(FALSE),
    drawCenter(0.0f, 0.0f, 0.0f),
    drawSizeValid(FALSE),
    drawSize(0.0f)
{
}


uint64_t
database_source_encoded_source_bytes(const struct db_i *dbip,
	const struct directory *dp)
{
    if (!dp || dp->d_len <= 0)
	return 0;
    uint64_t encodedBytes = static_cast<uint64_t>(dp->d_len);
    if (dbip && db_version(dbip) < 5) {
	const uint64_t recordBytes = sizeof(union record);
	if (encodedBytes > UINT64_MAX / recordBytes)
	    return UINT64_MAX;
	encodedBytes *= recordBytes;
    }
    return encodedBytes;
}

const SbString &
compact_instance_identity(const BObolCompactInstanceEntry &entry)
{
    return entry.instanceKey;
}

SbBox3f
compact_part_geometry_bounds(
    const std::shared_ptr<const Obol::PartGeometry> &geometry)
{
    return geometry ? Obol::cadPartModelBounds(*geometry) : SbBox3f();
}

SO_NODE_SOURCE(SoBRLDatabaseSource);

static std::atomic<uint64_t> database_source_next_handle_id(1);

uint64_t
database_source_handle_id(void)
{
    return bobol_atomic_nonzero_identity_take(
	database_source_next_handle_id, std::memory_order_seq_cst,
	std::memory_order_seq_cst);
}

int
database_source_float_different(float a, float b)
{
    return fabsf(a - b) > 1.0e-6f;
}

int
database_source_color_equal(const SbColor &a, const SbColor &b)
{
    return !database_source_float_different(a[0], b[0]) &&
	   !database_source_float_different(a[1], b[1]) &&
	   !database_source_float_different(a[2], b[2]);
}

int
database_source_vec3f_equal(const SbVec3f &a, const SbVec3f &b)
{
    return !database_source_float_different(a[0], b[0]) &&
	   !database_source_float_different(a[1], b[1]) &&
	   !database_source_float_different(a[2], b[2]);
}

int
database_source_string_equal(const SbString &a, const char *b)
{
    return bu_strcmp(a.getString(), b ? b : "") == 0;
}

SbBox3f
database_source_box_from_minmax(const SbVec3f &bmin, const SbVec3f &bmax)
{
    SbBox3f bounds;
    bounds.makeEmpty();
    bounds.extendBy(bmin);
    bounds.extendBy(bmax);
    return bounds;
}

SbBox3f
database_source_transform_bounds(const SbBox3f &bounds,
				 const SbMatrix &matrix)
{
    SbBox3f transformed;
    transformed.makeEmpty();
    if (bounds.isEmpty())
	return transformed;

    const SbVec3f bmin = bounds.getMin();
    const SbVec3f bmax = bounds.getMax();
    for (int xi = 0; xi < 2; xi++) {
	for (int yi = 0; yi < 2; yi++) {
	    for (int zi = 0; zi < 2; zi++) {
		const SbVec3f corner(
		    xi ? bmax[0] : bmin[0],
		    yi ? bmax[1] : bmin[1],
		    zi ? bmax[2] : bmin[2]);
		SbVec3f transformedCorner;
		matrix.multVecMatrix(corner, transformedCorner);
		transformed.extendBy(transformedCorner);
	    }
	}
    }

    return transformed;
}

static const char *
database_source_material_skip_leading_slash(const char *path)
{
    if (!path)
	return "";
    while (*path == '/')
	path++;
    return path;
}

std::string
database_source_db_path_without_instance_suffixes(const char *path)
{
    std::string lookupPath;
    if (!path)
	return lookupPath;

    for (const char *cp = database_source_material_skip_leading_slash(path);
	 *cp;
	 cp++) {
	if (*cp == '@' && cp[1] >= '0' && cp[1] <= '9') {
	    while (cp[1] && cp[1] != '/')
		cp++;
	    continue;
	}
	lookupPath.push_back(*cp);
    }
    return lookupPath;
}


const char *
lookup_name_from_path(const SbString &path)
{
    const char *name = path.getString();
    while (*name == '/')
	name++;
    if (!name[0])
	return NULL;
    return name;
}

std::string
stable_name_from_path(const char *path, int fallbackToPath)
{
    if (!path)
	return std::string();

    SbString stablePath(path);
    const char *name = lookup_name_from_path(stablePath);
    if (name && name[0])
	return std::string(name);

    return fallbackToPath ? std::string(path) : std::string();
}

std::string
database_lookup_path_from_source_path(const SbString &path)
{
    const char *name = lookup_name_from_path(path);
    if (!name)
	return std::string();

    std::string lookup;
    for (const char *cp = name; *cp; cp++) {
	if (*cp == '@') {
	    while (cp[1] && cp[1] != '/')
		cp++;
	    continue;
	}
	lookup.push_back(*cp);
    }
    return lookup;
}

const char *
database_source_skip_leading_slash(const char *path)
{
    if (!path)
	return "";
    while (*path == '/')
	path++;
    return path;
}

SbString
record_identity_with_revision(const char *identity, uint32_t revision)
{
    SbString ret = identity ? identity : "";
    char revisionString[64] = {0};
    snprintf(revisionString, sizeof(revisionString), "#%u", revision);
    ret += revisionString;
    return ret;
}



int
source_record_draw_mode(const SoBRLDatabaseSource *source)
{
    return source ? source->getEffectiveLodDrawMode() :
	BOBOL_LOD_DRAW_WIRE;
}

SbBool
SoBRLDatabaseSource::usesMeshRealization(void) const
{
    const int roleFlags = this->realizationRoleFlags.getValue();
    if (roleFlags & SoBRLDatabaseSource::REALIZATION_ROLE_MESH)
	return TRUE;

    /*
     * The role flag is an orchestration hint, not the geometry contract.
     * A cached structural publication may temporarily mark the source
     * EXTERNAL before the deferred worker is cloned.  On a fast warm draw
     * that used to make the worker choose legacy wire realization even
     * though the copied view policy explicitly enabled mesh LoD, allowing its
     * final result to overwrite request-bearing PoP entries.
     *
     * Wire BoTs under an active mesh-LoD policy are intrinsically mesh
     * realization: wire edges are derived from the selected triangle prefix.
     */
    if (this->drawMode.getValue() == SoBRLDatabaseSource::WIREFRAME &&
	this->realizationViewDependent.getValue() &&
	this->realizationMeshLodEnabled.getValue() &&
	this->lodBotThreshold.getValue() > 0)
	return TRUE;

    const int representation = this->representationMode.getValue();
    if (representation == SoBRLDatabaseSource::REPRESENTATION_HIDDEN_LINE ||
	representation == SoBRLDatabaseSource::REPRESENTATION_EVAL_POINTS)
	return TRUE;

    return this->drawMode.getValue() == SoBRLDatabaseSource::SHADED ?
	TRUE : FALSE;
}

int
source_uses_evaluated_wire_realization(const SoBRLDatabaseSource *source)
{
    return source && source->representationMode.getValue() ==
	   SoBRLDatabaseSource::REPRESENTATION_EVAL_WIRE;
}

int
source_uses_evaluated_points_realization(const SoBRLDatabaseSource *source)
{
    return source && source->representationMode.getValue() ==
	   SoBRLDatabaseSource::REPRESENTATION_EVAL_POINTS;
}

int
source_uses_evaluated_path_realization(const SoBRLDatabaseSource *source)
{
    return source_uses_evaluated_wire_realization(source) ||
	   source_uses_evaluated_points_realization(source);
}

SbString
source_effective_instance_key(const SoBRLDatabaseSource *source)
{
    if (!source)
	return "";
    const SbString key = source->instanceKey.getValue();
    if (key.getLength() > 0)
	return key;
    return source->path.getValue();
}

uint64_t
source_stable_compact_handle_id(const SoBRLDatabaseSource *source)
{
    if (!source)
	return 0;
    const uintptr_t databaseIdentity = reinterpret_cast<uintptr_t>(
	source->getDatabase());
    const SbString key = source_effective_instance_key(source);
    const std::pair<uintptr_t, std::string> exactKey(
	databaseIdentity, key.getString());

    /* Public compact handles need a stable scalar, but a digest cannot be
     * their authorization boundary.  Intern the exact database/path tuple
     * and allocate a process-lifetime token which is never recycled. */
    static std::mutex registryMutex;
    static std::map<std::pair<uintptr_t, std::string>, uint64_t> registry;
    static uint64_t nextIdentity = 1;
    std::lock_guard<std::mutex> lock(registryMutex);
    const auto found = registry.find(exactKey);
    if (found != registry.end())
	return found->second;
    const uint64_t identity = bobol_nonzero_identity_take(nextIdentity);
    registry.emplace(exactKey, identity);
    return identity;
}

SbString
source_effective_representation_key(const SoBRLDatabaseSource *source)
{
    if (!source)
	return "";
    const SbString key = source->representationKey.getValue();
    if (key.getLength() > 0)
	return key;
    return source_effective_instance_key(source);
}

static int
source_instance_matches_record_path(const SbString &instanceKey,
				    const char *recordPath)
{
    if (!recordPath || !recordPath[0])
	return 0;
    if (instanceKey.getLength() == 0)
	return 0;

    const char *key = instanceKey.getString();
    if (bu_strcmp(key, recordPath) == 0)
	return 1;
    return bu_strcmp(key[0] == '/' ? key + 1 : key,
		  recordPath[0] == '/' ? recordPath + 1 : recordPath) == 0;
}

SbString
source_record_identity(const SoBRLDatabaseSource *source,
		       const char *recordPath)
{
    const char *path = recordPath ? recordPath : "";
    if (!source)
	return path;

    const SbString instanceKey = source_effective_instance_key(source);
    const SbString representationKey =
	source_effective_representation_key(source);
    if (source_instance_matches_record_path(instanceKey, path)) {
	if (representationKey.getLength() == 0 ||
	    source_instance_matches_record_path(representationKey, path))
	    return path;
	SbString identity = representationKey;
	if (path[0]) {
	    identity += "::";
	    identity += path;
	}
	return identity;
    }
    if (instanceKey.getLength() == 0 && representationKey.getLength() == 0)
	return path;

    SbString identity = representationKey.getLength() > 0 ?
			representationKey : instanceKey;
    if (path[0]) {
	identity += "::";
	identity += path;
    }
    return identity;
}

SbString
source_realization_identity(const SoBRLDatabaseSource *source, uint32_t revision)
{
    if (!source)
	return "";

    SbString identity;
    identity.sprintf("dbsource:%s@%s#repr=%s;repr_mode=%d;mode=%d;source=%u;inputs=%u;view=%u;view_dep=%d;csg_lod=%d;mesh_lod=%d;view_scale=%.9g;lod_scale=%.9g;view_dims=%dx%d;lod=%u;curve=%.9g;point=%.9g;abs=%.9g;rel=%.9g;norm=%.9g",
		     source_effective_instance_key(source).getString(),
		     source->path.getValue().getString(),
		     source_effective_representation_key(source).getString(),
		     source->representationMode.getValue(),
		     source->drawMode.getValue(),
		     revision,
		     source->inputsRevision.getValue(),
		     source->viewRevision.getValue(),
		     source->realizationViewDependent.getValue() ? 1 : 0,
		     source->realizationCsgLodEnabled.getValue() ? 1 : 0,
		     source->realizationMeshLodEnabled.getValue() ? 1 : 0,
		     static_cast<double>(source->realizationViewScale.getValue()),
		     static_cast<double>(source->realizationLodScale.getValue()),
		     source->realizationViewWidth.getValue(),
		     source->realizationViewHeight.getValue(),
		     source->lodBotThreshold.getValue(),
		     static_cast<double>(source->realizationCurveScale.getValue()),
		     static_cast<double>(source->realizationPointScale.getValue()),
		     static_cast<double>(source->tessellationAbsTol.getValue()),
		     static_cast<double>(source->tessellationRelTol.getValue()),
		     static_cast<double>(source->tessellationNormTol.getValue()));
    return identity;
}

SbString
source_realization_identity(const SoBRLDatabaseSource *source)
{
    return source_realization_identity(source, source ? source->sourceRevision.getValue() : 0);
}

int
cad_wire_part_geometry_from_aabb(const SbBox3f &bounds,
	Obol::PartGeometryBuilder &geometry)
{
    if (bounds.isEmpty())
	return 0;

    const SbVec3f bmin = bounds.getMin();
    const SbVec3f bmax = bounds.getMax();
    const SbVec3f corners[8] = {
	SbVec3f(bmin[0], bmin[1], bmin[2]),
	SbVec3f(bmax[0], bmin[1], bmin[2]),
	SbVec3f(bmax[0], bmax[1], bmin[2]),
	SbVec3f(bmin[0], bmax[1], bmin[2]),
	SbVec3f(bmin[0], bmin[1], bmax[2]),
	SbVec3f(bmax[0], bmin[1], bmax[2]),
	SbVec3f(bmax[0], bmax[1], bmax[2]),
	SbVec3f(bmin[0], bmax[1], bmax[2])
    };
    static const int edges[12][2] = {
	{0, 1}, {1, 2}, {2, 3}, {3, 0},
	{4, 5}, {5, 6}, {6, 7}, {7, 4},
	{0, 4}, {1, 5}, {2, 6}, {3, 7}
    };

    std::vector<SbVec3f> points;
    std::vector<int32_t> commands;
    points.reserve(24);
    commands.reserve(24);
    for (size_t i = 0; i < 12; i++) {
	points.push_back(corners[edges[i][0]]);
	commands.push_back(SoBRLVListShape::MOVE);
	points.push_back(corners[edges[i][1]]);
	commands.push_back(SoBRLVListShape::DRAW);
    }
    if (!cad_wire_part_geometry_from_line_set(points, commands, geometry))
	return 0;
    /* This helper is used only for the mesh LoD AABB threshold path. */
    geometry.subpixelProxyEligible = true;
    geometry.structuralProxy = true;
    return 1;
}

int
cad_source_mesh_request_from_bot(BObolSourceMeshRequest &request,
	const struct rt_bot_internal *bot)
{
    request.clear();
    if (!bot || !bot->vertices || !bot->faces || !bot->num_vertices ||
	!bot->num_faces)
	return 0;
    RT_BOT_CK_MAGIC(bot);
    /* Mesh simplification currently has no UV seam preservation contract. */
    if (bot->bot_flags & RT_BOT_HAS_TEXTURE_UVS)
	return 0;

    SbBox3f bounds;
    bounds.makeEmpty();
    for (size_t i = 0; i < bot->num_vertices; i++) {
	const fastf_t *vertex = &bot->vertices[i * 3u];
	if (!isfinite(vertex[X]) || !isfinite(vertex[Y]) ||
	    !isfinite(vertex[Z]))
	    return 0;
	bounds.extendBy(SbVec3f(static_cast<float>(vertex[X]),
	    static_cast<float>(vertex[Y]), static_cast<float>(vertex[Z])));
    }
    if (bounds.isEmpty())
	return 0;
    request.faceCount = static_cast<uint64_t>(bot->num_faces);
    request.pointCount = static_cast<uint64_t>(bot->num_vertices);
    request.bounds = bounds;
    request.meshAssetBounds = bounds;
    return 1;
}


static double
nonnegative_or_default(float value, double defaultValue)
{
    return value >= 0.0f ? static_cast<double>(value) : defaultValue;
}

struct bg_tess_tol
source_tess_tol(const SoBRLDatabaseSource *source)
{
    struct bg_tess_tol ttol = BG_TESS_TOL_INIT_TOL;

    if (source) {
	ttol.abs = nonnegative_or_default(source->tessellationAbsTol.getValue(), ttol.abs);
	ttol.rel = nonnegative_or_default(source->tessellationRelTol.getValue(), ttol.rel);
	ttol.norm = nonnegative_or_default(source->tessellationNormTol.getValue(), ttol.norm);
    }

    return ttol;
}

SbBool
source_view_lod_active(const SoBRLDatabaseSource *source)
{
    return source && source->realizationViewDependent.getValue() ? TRUE : FALSE;
}

SbBool
source_csg_lod_active(const SoBRLDatabaseSource *source)
{
    return source_view_lod_active(source) &&
	   source->realizationCsgLodEnabled.getValue() ? TRUE : FALSE;
}

SbBool
source_mesh_lod_active(const SoBRLDatabaseSource *source)
{
    return source_view_lod_active(source) &&
	   source->realizationMeshLodEnabled.getValue() ? TRUE : FALSE;
}

void
source_view_info(struct bv_view_info *info,
		 const SoBRLDatabaseSource *source)
{
    bv_view_info_init(info);
    if (!info || !source)
	return;

    info->size = source->realizationViewScale.getValue();
    info->width = source->realizationViewWidth.getValue();
    info->height = source->realizationViewHeight.getValue();
    info->lod.scale = source->realizationLodScale.getValue();
    info->lod.curve_scale = source->realizationCurveScale.getValue();
    info->lod.point_scale = source->realizationPointScale.getValue();
    info->lod.bot_threshold = source->realizationBotThreshold.getValue();
    bv_view_info_sanitize(info);
}

fastf_t
source_lod_solid_size(const SoBRLDatabaseSource *source,
		      const SbBox3f &localBounds)
{
    if (source && source->drawSizeValid.getValue() &&
	source->drawSize.getValue() > 0.0f)
	return source->drawSize.getValue();

    if (!localBounds.isEmpty()) {
	const SbVec3f bmin = localBounds.getMin();
	const SbVec3f bmax = localBounds.getMax();
	return (bmax - bmin).length();
    }

    if (source && source->realizationViewScale.getValue() > 0.0f)
	return source->realizationViewScale.getValue();

    return 1.0;
}

void
source_lod_cache_key_append(std::string &cacheKey,
			    const SoBRLDatabaseSource *source,
			    const SbBox3f &localBounds,
			    bool viewIndependent)
{
    /* Normal wire geometry is source-local and independent of viewport
     * policy.  Only CSG LoD realizes a view-dependent line payload here;
     * mesh/BOT proxy variants carry their geometry-affecting threshold in
     * their own key. */
    if (viewIndependent) {
	/* Canonical BREP wire and shaded assets never encode a camera.  They do
	 * encode the source-space tessellation contract, so changing an adaptive
	 * tessellation setting cannot accidentally reuse an in-memory payload
	 * produced for a different error bound. */
	char suffix[256] = {0};
	snprintf(suffix, sizeof(suffix),
	    ":brep-source-lod:%s:%d:%.17g:%.17g:%.17g",
	    BOBOL_MESH_LOD_PROVIDER_VERSION,
	    source ? source->drawMode.getValue() :
		SoBRLDatabaseSource::WIREFRAME,
	    static_cast<double>(source ?
		source->tessellationAbsTol.getValue() : -1.0f),
	    static_cast<double>(source ?
		source->tessellationRelTol.getValue() : -1.0f),
	    static_cast<double>(source ?
		source->tessellationNormTol.getValue() : -1.0f));
	cacheKey += suffix;
	return;
    }
    if (!source_csg_lod_active(source))
	return;

    char suffix[256] = {0};
    snprintf(suffix, sizeof(suffix),
	     ":view-lod:%d:%d:%u:%.9g:%.9g:%dx%d:%.9g:%.9g:%.9g",
	     source->realizationCsgLodEnabled.getValue() ? 1 : 0,
	     source->realizationMeshLodEnabled.getValue() ? 1 : 0,
	     source->realizationBotThreshold.getValue(),
	     static_cast<double>(source->realizationViewScale.getValue()),
	     static_cast<double>(source->realizationLodScale.getValue()),
	     source->realizationViewWidth.getValue(),
	     source->realizationViewHeight.getValue(),
	     static_cast<double>(source->realizationCurveScale.getValue()),
	     static_cast<double>(source->realizationPointScale.getValue()),
	     static_cast<double>(source_lod_solid_size(source, localBounds)));
    cacheKey += suffix;
}

void
primitive_realization_line_set_free(
    struct rt_primitive_lod_realization *realization);

int32_t
primitive_realization_command_to_vlist_command(int command);

SoBRLVListShape *
vlist_from_primitive_realization_line_set(
    struct rt_primitive_lod_realization *realization,
    const char *geometryKind);

SbBool
local_bounds_from_internal(struct rt_db_internal *intern,
			   SbBox3f &bounds);

SbBool
node_is_auxiliary_vlist(const SoNode *node)
{
    if (!node || !node->isOfType(SoBRLVListShape::getClassTypeId()))
	return FALSE;

    const SoBRLVListShape *shape = static_cast<const SoBRLVListShape *>(node);
    return bu_strcmp(shape->recordRole.getValue().getString(), "auxiliary") == 0 ?
	   TRUE : FALSE;
}

SbBool
node_is_auxiliary_source(const SoNode *node)
{
    if (!node || !node->isOfType(SoBRLDatabaseSource::getClassTypeId()))
	return FALSE;

    const SoBRLDatabaseSource *source =
	static_cast<const SoBRLDatabaseSource *>(node);
    return source->auxiliarySource.getValue();
}

const char *
database_source_placement_transform_name(void)
{
    return "__bobol_source_placement";
}

SbBool
node_is_source_placement_transform(const SoNode *node)
{
    return node &&
	   node->isOfType(SoMatrixTransform::getClassTypeId()) &&
	   node->getName() == SbName(database_source_placement_transform_name()) ?
	   TRUE : FALSE;
}

SoMatrixTransform *
source_placement_transform(SoBRLDatabaseSource *source)
{
    if (!source)
	return NULL;

    for (int i = 0; i < source->getNumChildren(); i++) {
	SoNode *child = source->getChild(i);
	if (node_is_source_placement_transform(child))
	    return static_cast<SoMatrixTransform *>(child);
    }

    return NULL;
}

const SoMatrixTransform *
source_placement_transform(const SoBRLDatabaseSource *source)
{
    return source_placement_transform(const_cast<SoBRLDatabaseSource *>(source));
}

static SoMatrixTransform *
ensure_source_placement_transform(SoBRLDatabaseSource *source)
{
    if (!source)
	return NULL;

    SoMatrixTransform *transform = source_placement_transform(source);
    if (!transform) {
	transform = new SoMatrixTransform;
	transform->setName(SbName(database_source_placement_transform_name()));
	source->insertChild(transform, 0);
	return transform;
    }

    int transformIndex = -1;
    for (int i = 0; i < source->getNumChildren(); i++) {
	if (source->getChild(i) == transform) {
	    transformIndex = i;
	    break;
	}
    }
    if (transformIndex > 0) {
	transform->ref();
	source->removeChild(transformIndex);
	source->insertChild(transform, 0);
	transform->unref();
    }

    return transform;
}

int
remove_source_placement_transform(SoBRLDatabaseSource *source)
{
    if (!source)
	return 0;

    int removed = 0;
    for (int i = source->getNumChildren() - 1; i >= 0; i--) {
	if (node_is_source_placement_transform(source->getChild(i))) {
	    source->removeChild(i);
	    removed = 1;
	}
    }
    return removed;
}

static int
sync_source_placement_transform(SoBRLDatabaseSource *source)
{
    if (!source)
	return 0;

    if (!source->drawMatrixValid.getValue()) {
	return remove_source_placement_transform(source);
    }

    const int hadTransform = source_placement_transform(source) ? 1 : 0;
    SoMatrixTransform *transform = ensure_source_placement_transform(source);
    if (!transform)
	return 0;

    int changed = hadTransform ? 0 : 1;
    const SbMatrix matrix = source->drawMatrix.getValue();
    if (!transform->matrix.getValue().equals(matrix, 0.000001f)) {
	transform->matrix = matrix;
	changed = 1;
    }
    return changed;
}

void
database_source_add_realized_child(SoBRLDatabaseSource *source,
				   SoNode *child)
{
    if (!source || !child)
	return;

    (void)sync_source_placement_transform(source);
    source->addChild(child);
}

bool
source_retains_realized_child(SoNode *child)
{
    return node_is_source_placement_transform(child) ||
	node_is_auxiliary_vlist(child) || node_is_auxiliary_source(child);
}

static std::unique_ptr<SoChildList::Removal>
prepare_non_auxiliary_child_removal(SoGroup *group)
{
    if (!group || !group->getNumChildren())
	return nullptr;
    std::vector<int> indices;
    for (int i = 0; i < group->getNumChildren(); ++i)
	if (!source_retains_realized_child(group->getChild(i)))
	    indices.push_back(i);
    return group->getChildren()->prepareRemoval(std::move(indices));
}

void
remove_non_auxiliary_children(SoGroup *group)
{
    if (!group)
	return;

    for (int i = group->getNumChildren() - 1; i >= 0; i--) {
	SoNode *child = group->getChild(i);
	if (source_retains_realized_child(child))
	    continue;
	group->removeChild(i);
    }
}

/* Line PartGeometry is representation-compatible across the legacy wire walk
 * and the mesh-role wire path used by LoD-enabled views.  Query both line
 * namespaces only from a wire realization; shaded lookups must never consume
 * these payloads. */
const BObolCachedPartGeometry *
find_wire_cad_geometry_any(
    const BObolDatabaseSourceRealizationCache *cache,
    const std::string &key)
{
    if (!cache)
	return NULL;
    const BObolCachedPartGeometry *geometry =
	cache->findWireCadGeometry(key);
    return geometry ? geometry : cache->findMeshVListCadGeometry(key);
}

void
cache_mesh_cad_source_request(
    BObolDatabaseSourceRealizationCache *cache,
    const std::string &key, const BObolSourceMeshRequest &request)
{
    if (!cache || key.empty() || !request.faceCount || !request.pointCount ||
	request.bounds.isEmpty())
	return;

    BObolRealizationCacheMap<BObolCachedPartGeometry>::iterator found =
	cache->sharedMeshCadGeometry.find(key);
    if (found == cache->sharedMeshCadGeometry.end())
	return;
    found->second.sourceMeshRequest = request;
    found->second.sourceMeshRequestValid = true;
}

template <typename ShapeT>
static int
cacheable_shared_geometry_key(ShapeT *shape,
			      ShapeT *geometry,
			      std::string &key)
{
    if (!shape || !geometry || geometry == shape)
	return 0;
    if (!geometry->sharedSource.getValue())
	return 0;

    const char *name = geometry->geometryName.getValue().getString();
    if (!name || !name[0])
	return 0;

    key = name;
    return 1;
}

static void
seed_realization_cache_from_node(SoNode *node,
				 BObolDatabaseSourceRealizationCache *cache,
				 int meshRealization)
{
    if (!node || !cache)
	return;

    if (node->isOfType(SoBRLVListShape::getClassTypeId())) {
	SoBRLVListShape *shape = static_cast<SoBRLVListShape *>(node);
	SoBRLVListShape *geometry = shape->getSharedGeometrySource();
	std::string key;
	if (cacheable_shared_geometry_key(shape, geometry, key)) {
	    if (meshRealization)
		bobol_cache_geometry_reference(cache->sharedMeshVListGeometry, key, geometry);
	    else
		bobol_cache_geometry_reference(cache->sharedWireGeometry, key, geometry);
	}
	return;
    }

    if (node->isOfType(SoBRLMeshShape::getClassTypeId())) {
	SoBRLMeshShape *shape = static_cast<SoBRLMeshShape *>(node);
	SoBRLMeshShape *geometry = shape->getSharedGeometrySource();
	std::string key;
	if (meshRealization && cacheable_shared_geometry_key(shape,
		geometry, key))
	    bobol_cache_geometry_reference(cache->sharedMeshGeometry, key, geometry);
	return;
    }

    if (node->isOfType(SoGroup::getClassTypeId())) {
	SoGroup *group = static_cast<SoGroup *>(node);
	for (int i = 0; i < group->getNumChildren(); i++)
	    seed_realization_cache_from_node(group->getChild(i), cache,
					     meshRealization);
    }
}

void
bobol_database_source_seed_realization_cache(
    SoBRLDatabaseSource *source,
    BObolDatabaseSourceRealizationCache *cache)
{
    if (!source || !cache ||
	source->realizationStatus.getValue() !=
	SoBRLDatabaseSource::REALIZED ||
	source->needsRealization())
	return;

    const int roleFlags = source->realizationRoleFlags.getValue();
    if (roleFlags & SoBRLDatabaseSource::REALIZATION_ROLE_EXTERNAL)
	return;

    if (source->hasCompactInstanceIndex()) {
	source->seedCompactRealizationCache(cache);
	return;
    }

    seed_realization_cache_from_node(source, cache,
				     source->usesMeshRealization());
}

void
SoBRLDatabaseSource::seedCompactRealizationCache(
    BObolDatabaseSourceRealizationCache *cache) const
{
    if (!cache || !this->d->compactIndex)
	return;

    const bool meshRealization = this->usesMeshRealization() ? true : false;

    for (const BObolCompactInstanceEntry &entry :
	 this->d->compactIndex->entries) {
	/* Whole-target coverage is not the primitive's reusable geometry. */
	if (BU_STR_EQUAL(entry.shapeSummary.recordRole.getString(), "lod-overview"))
	    continue;
	/* This entry was produced for the source's realized camera policy.  The
	 * detached successor builds cache keys from its new policy, so inserting
	 * the old payload under that key would falsely certify stale CSG geometry
	 * as current.  Immutable mesh/PoP and ordinary plotted geometry remain
	 * safe to seed and reuse. */
	if (entry.viewDependentCsgGeometry)
	    continue;
	const char *name = entry.semantic.sourceName.getString();
	if (!name || !name[0])
	    continue;

	const SbBox3f localBounds = compact_part_geometry_bounds(entry.geometry);
	const bool plottedGeometry = entry.wireGeometry || entry.pointGeometry ||
	    (entry.geometry && entry.geometry->shadedIsFill);
	std::string cacheKey(name);
	/* Realization lookup keys are formed before an internal is fetched, so
	 * their LoD size fallback intentionally starts with empty bounds. */
	SbBox3f lookupBounds;
	const bool viewIndependent = BU_STR_EQUAL(
	    entry.shapeSummary.sourceType.getString(), "brep");
	source_lod_cache_key_append(cacheKey, this, lookupBounds,
	    viewIndependent);

	if (entry.geometry) {
	    BObolCachedPartGeometry cached;
	    cached.geometry = entry.geometry;
	    cached.sourceType = entry.shapeSummary.sourceType.getString();
	    cached.geometryKind = entry.shapeSummary.geometryKind.getString();
	    cached.geometryTransform = entry.geometryTransform;
	    cached.bounds = database_source_transform_bounds(localBounds,
		entry.geometryTransform);
	    cached.lodBacked = entry.lodBacked;
	    cached.sourceMeshRequestValid = entry.sourceMeshRequestValid;
	    if (cached.sourceMeshRequestValid)
		cached.sourceMeshRequest = entry.sourceMeshRequest;
	    if (entry.meshGeometry && !entry.geometry->shadedIsFill)
		cache->sharedMeshCadGeometry[cacheKey] = cached;
	    else if (plottedGeometry && meshRealization)
		cache->sharedMeshVListCadGeometry[cacheKey] = cached;
	    else if (plottedGeometry)
		cache->sharedWireCadGeometry[cacheKey] = cached;
	}
	if (!localBounds.isEmpty() &&
	    plottedGeometry && !meshRealization)
	    cache->storeWireBounds(cacheKey, localBounds);
    }
}

BObolRealizedShapeSummary
compact_occurrence_summary(const SoBRLDatabaseSource *source,
	const char *path, const char *sourceName, const char *sourceType,
	const char *geometryKind, uint32_t sourceId, int shapeKind)
{
    BObolRealizedShapeSummary summary;
    summary.valid = TRUE;
    summary.shapeKind = shapeKind;
    summary.path = path ? path : "";
    summary.sourceName = sourceName ? sourceName : "";
    summary.sourceType = sourceType ? sourceType : "";
    summary.sourceId = sourceId;
    summary.displayName = source &&
	source->displayName.getValue().getLength() > 0 ?
	source->displayName.getValue() : summary.sourceName;
    summary.geometryName = summary.sourceName;
    summary.sourceIdentity = source_record_identity(source, path);
    summary.cacheIdentity = record_identity_with_revision(
	summary.sourceIdentity.getString(), sourceId);
    summary.databaseIntent = TRUE;
    summary.localSource = FALSE;
    summary.sharedSource = FALSE;
    summary.nonDatabaseSource = FALSE;
    summary.drawMode = source_record_draw_mode(source);
    summary.recordRole = "database";
    summary.geometryKind = geometryKind ? geometryKind : "";
    summary.visible = source ? source->visible.getValue() : TRUE;
    summary.selectable = TRUE;
    summary.selected = source ? source->selected.getValue() : FALSE;
    summary.highlighted = source ? source->highlighted.getValue() : FALSE;
    summary.hiddenLine = summary.drawMode == BOBOL_LOD_DRAW_HIDDEN_LINE;
    summary.lineStyle = source ? source->lineStyle.getValue() : 0;
    summary.lineWidth = source ? source->lineWidth.getValue() : 0;
    summary.transparency = source ? source->transparency.getValue() : 0.0f;
    summary.colorOverride = source ? source->colorOverride.getValue() : FALSE;
    summary.color = source ? source->color.getValue() :
	SbColor(1.0f, 1.0f, 1.0f);
    summary.materialColorValid = FALSE;
    summary.materialColor = SbColor(1.0f, 1.0f, 1.0f);
    summary.materialRevision = source ?
	source->materialRevision.getValue() : 0;
    if (source && source->databaseMetadataValid.getValue()) {
	summary.regionId = source->databaseRegionId.getValue();
	summary.airCode = source->databaseAirCode.getValue();
	summary.materialId = source->databaseMaterialId.getValue();
	summary.los = source->databaseLos.getValue();
	summary.materialColorValid =
	    source->databaseMaterialColorValid.getValue();
	if (summary.materialColorValid)
	    summary.materialColor = source->databaseMaterialColor.getValue();
	summary.materialShader = source->databaseMaterialShader.getValue();
    }
    if (source) {
	summary.ownerSourcePath = source->path.getValue();
	summary.ownerSourceInstanceKey = source_effective_instance_key(source);
	summary.ownerDrawMode = source->drawMode.getValue();
	summary.ownerSourceRevision = source->sourceRevision.getValue();
	summary.ownerInputsRevision = source->inputsRevision.getValue();
	summary.ownerViewRevision = source->viewRevision.getValue();
    }
    return summary;
}

BObolRealizedShapeSummary
compact_occurrence_database_summary(const SoBRLDatabaseSource *source,
	const struct db_tree_state *tsp, const struct db_full_path *fullPath,
	const char *path,
	const char *sourceName, const char *sourceType,
	const char *geometryKind, uint32_t sourceId, int shapeKind,
	BObolMaterialColorSweep *materialSweep)
{
    BObolRealizedShapeSummary summary = compact_occurrence_summary(source,
	path, sourceName, sourceType, geometryKind, sourceId, shapeKind);
    if (tsp) {
	summary.regionId = tsp->ts_regionid;
	summary.airCode = tsp->ts_aircode;
	summary.materialId = tsp->ts_gmater;
	summary.los = tsp->ts_los;
	summary.materialColorValid = tsp->ts_mater.ma_color_valid ? TRUE : FALSE;
	summary.materialColor = SbColor(
	    static_cast<float>(tsp->ts_mater.ma_color[0]),
	    static_cast<float>(tsp->ts_mater.ma_color[1]),
	    static_cast<float>(tsp->ts_mater.ma_color[2]));
	summary.materialShader = tsp->ts_mater.ma_shader ?
	    tsp->ts_mater.ma_shader : "";
    }
    /* db_tree_state does not always contain the same effective color as
     * db_full_path_color (region-table fallback and some inherited BREP
     * colors are notable cases).  The prefix-cached sweep implements those
     * full-path rules without re-importing every combination for every leaf,
     * and retains the database color even while a display policy overrides it.
     * Direct primitive realization has no tree state but needs the same
     * full-path material semantics as a leaf reached through a combination. */
    if (source) {
	BObolMaterialPathState resolved;
	SbColor databaseColor;
	const bool haveColor = materialSweep ?
	    (fullPath ? materialSweep->resolve(fullPath, resolved) :
		materialSweep->resolve(path, resolved)) :
	    bobol_database_source_path_material_color(source->getDatabase(),
		path, databaseColor);
	if (haveColor) {
	    summary.materialColorValid = TRUE;
	    summary.materialColor = materialSweep ? resolved.color :
		databaseColor;
	    if (materialSweep && resolved.inRegion) {
		/* The sweep's absent-region sentinel is private to color lookup;
		 * it must not replace an ordinary primitive's region metadata. */
		summary.regionId = resolved.regionId;
		summary.airCode = resolved.airCode;
		summary.materialId = resolved.materialId;
		summary.los = resolved.los;
		summary.materialShader = resolved.shader.c_str();
	    }
	}
    }
    /* Compact entries represent individual database occurrences.  Source
     * metadata belongs to the aggregate and must not replace the occurrence's
     * full-path material state resolved above. */
    return summary;
}

void
compact_source_mesh_request_sync(BObolSourceMeshRequest &request,
	const BObolRealizedShapeSummary &summary)
{
    request.path = summary.path;
    request.sourceName = summary.sourceName;
    request.sourceType = summary.sourceType;
    request.sourceId = summary.sourceId;
    request.displayName = summary.displayName;
    request.geometryName = summary.geometryName;
    request.cacheIdentity = summary.cacheIdentity;
    request.sourceIdentity = summary.sourceIdentity;
    request.ownerSourceInstanceKey = summary.ownerSourceInstanceKey;
    request.databaseIntent = summary.databaseIntent;
    request.overlayIntent = summary.overlayIntent;
    request.hudIntent = summary.hudIntent;
    request.localSource = summary.localSource;
    request.sharedSource = summary.sharedSource;
    request.nonDatabaseSource = summary.nonDatabaseSource;
    request.drawMode = summary.drawMode;
    request.recordRole = summary.recordRole;
    request.geometryKind = summary.geometryKind;
    request.regionId = summary.regionId;
    request.airCode = summary.airCode;
    request.materialId = summary.materialId;
    request.los = summary.los;
    request.materialColorValid = summary.materialColorValid;
    request.materialColor = summary.materialColor;
    request.materialShader = summary.materialShader;
    request.selected = summary.selected;
    request.highlighted = summary.highlighted;
    request.ghosted = summary.ghosted;
    request.hiddenLine = summary.hiddenLine;
    request.editEmphasis = summary.editEmphasis;
    request.editIntentId = summary.editIntentId;
    request.editIntentRole = summary.editIntentRole;
    request.lodPolicy = summary.lodPolicy;
    request.colorOverride = summary.colorOverride;
    request.color = summary.color;
    request.transparency = summary.transparency;
}

void
compact_summary_lod_from_source_mesh_request(
	BObolRealizedShapeSummary &summary,
	const BObolSourceMeshRequest &request)
{
    summary.lodPolicy = request.lodPolicy;
    summary.lodAvailable = request.lodAvailable ? TRUE : FALSE;
    summary.lodActiveCut = request.lodActiveCut;
    summary.lodFaceCount = request.lodFaceCount;
    summary.lodPointCount = request.lodPointCount;
    summary.lodOriginalPointCount = request.lodOriginalPointCount;
    summary.lodNormalCount = request.lodNormalCount;
    summary.lodHasSnappedPoints = request.lodHasSnappedPoints ? TRUE : FALSE;
    summary.lodHasNormals = request.lodHasNormals ? TRUE : FALSE;
    summary.lodBoundsMin = request.lodBoundsMin;
    summary.lodBoundsMax = request.lodBoundsMax;
}

void
sync_realized_shape_owner_state_in_node(SoNode *node,
					const SoBRLDatabaseSource *source)
{
    if (!node || !source || (node != source && node->isOfType(SoBRLDatabaseSource::getClassTypeId())))
	return;

    if (node->isOfType(SoBRLVListShape::getClassTypeId())) {
	SoBRLVListShape *shape = static_cast<SoBRLVListShape *>(node);
	sync_shape_source_state(shape, source);
	return;
    }
    if (node->isOfType(SoBRLMeshShape::getClassTypeId())) {
	SoBRLMeshShape *shape = static_cast<SoBRLMeshShape *>(node);
	sync_shape_source_state(shape, source);
	return;
    }
    if (node->isOfType(SoGroup::getClassTypeId())) {
	SoGroup *group = static_cast<SoGroup *>(node);
	for (int i = 0; i < group->getNumChildren(); i++)
	    sync_realized_shape_owner_state_in_node(group->getChild(i), source);
    }
}


uint64_t
compact_next_revision(uint64_t revision)
{
    return bobol_identity_successor_or_terminate(revision);
}

bool
compact_style_equal(const Obol::InstanceStyle &a,
	const Obol::InstanceStyle &b)
{
    return a.hasColorOverride == b.hasColorOverride &&
	a.useGeometryColor == b.useGeometryColor &&
	(a.texture == b.texture || (a.texture && b.texture &&
	 a.texture->width == b.texture->width && a.texture->height == b.texture->height &&
	 a.texture->pixels == b.texture->pixels)) &&
	!database_source_float_different(a.color[0], b.color[0]) &&
	!database_source_float_different(a.color[1], b.color[1]) &&
	!database_source_float_different(a.color[2], b.color[2]) &&
	!database_source_float_different(a.color[3], b.color[3]) &&
	!database_source_float_different(a.lineWidth, b.lineWidth) &&
	a.linePattern == b.linePattern &&
	a.linePatternFactor == b.linePatternFactor;
}

bool
compact_semantic_equal(const SoBRLCadAssembly::InstanceSemantic &a,
    const SoBRLCadAssembly::InstanceSemantic &b)
{
    return a.path == b.path &&
	a.sourceInstanceKey == b.sourceInstanceKey &&
	a.sourceName == b.sourceName &&
	a.sourceType == b.sourceType &&
	a.materialShader == b.materialShader &&
	a.editIntentId == b.editIntentId &&
	a.editIntentRole == b.editIntentRole &&
	a.sourceId == b.sourceId && a.regionId == b.regionId &&
	a.airCode == b.airCode && a.materialId == b.materialId &&
	a.los == b.los &&
	a.materialColorValid == b.materialColorValid &&
	(!a.materialColorValid ||
	 database_source_color_equal(a.materialColor, b.materialColor)) &&
	a.primitiveKind == b.primitiveKind;
}

void
compact_note_semantic_change(BObolCompactInstanceEntry &entry)
{
    entry.semanticRevision = compact_next_revision(entry.semanticRevision);
}

Obol::InstanceStyle
compact_effective_style(const BObolCompactInstanceEntry &entry)
{
    return compact_presentation_style(entry);
}

bool
compact_retired_overview(const BObolCompactInstanceEntry &entry)
{
    return !entry.authoredVisible &&
	BU_STR_EQUAL(entry.shapeSummary.recordRole.getString(), "lod-overview");
}

SbBool
compact_effective_authored_visibility(
    const BObolCompactInstanceEntry &entry)
{
    return compact_presentation_visibility(entry, compact_retired_overview(entry));
}

SbBool
compact_effective_highlight(const BObolCompactInstanceEntry &entry)
{
    return compact_presentation_highlight(entry);
}

void
compact_sync_shape_display_summary(BObolCompactInstanceEntry &entry)
{
    auto &summary = entry.shapeSummary;
    summary.visible = entry.visible;
    summary.selectable = entry.selectable;
    summary.selected = entry.selected;
    summary.highlighted = entry.highlighted;
    summary.lineStyle = entry.style.linePattern == 0xffffu ? 0 : 1;
    summary.lineWidth = entry.style.lineWidth > 0.0f ?
	static_cast<int>(entry.style.lineWidth + 0.5f) : 0;
    summary.transparency = std::max(0.0f,
	std::min(1.0f, 1.0f - entry.style.color[3]));
}

void
compact_sync_shape_summary_state(BObolCompactInstanceEntry &entry)
{
    BObolRealizedShapeSummary &summary = entry.shapeSummary;
    summary.valid = TRUE;
    /* shapeKind describes the source primitive's semantic role, while the
     * geometry flags describe the channels that can be drawn right now.  A
     * progressive mesh initially owns only a wire proxy, but it must remain a
     * mesh for LoD submission, picking identity, and exact export. */
    summary.shapeKind = ((entry.meshGeometry &&
	!(entry.geometry && entry.geometry->shadedIsFill)) ||
	(entry.lodBacked && entry.sourceMeshRequestValid)) ?
	BObolRealizedShapeSummary::SHAPE_MESH :
	BObolRealizedShapeSummary::SHAPE_VLIST;
    summary.path = entry.semantic.path;
    summary.sourceName = entry.semantic.sourceName;
    summary.sourceType = entry.semantic.sourceType;
    summary.sourceId = entry.semantic.sourceId;
    summary.regionId = entry.semantic.regionId;
    summary.airCode = entry.semantic.airCode;
    summary.materialId = entry.semantic.materialId;
    summary.los = entry.semantic.los;
    summary.materialColorValid = entry.semantic.materialColorValid;
    summary.materialColor = entry.semantic.materialColor;
    summary.materialShader = entry.semantic.materialShader;
    summary.editIntentId = entry.semantic.editIntentId;
    summary.editIntentRole = entry.semantic.editIntentRole;
    compact_sync_shape_display_summary(entry);
}


SoBRLDatabaseSource::SoBRLDatabaseSource(void) :
    SoBRLDatabaseSource(FieldObservation::Observe)
{}

SoBRLDatabaseSource::SoBRLDatabaseSource(FieldObservation observation) :
    d(new Impl)
{
    SO_NODE_CONSTRUCTOR(SoBRLDatabaseSource);

    SO_NODE_DEFINE_ENUM_VALUE(DrawMode, WIREFRAME);
    SO_NODE_DEFINE_ENUM_VALUE(DrawMode, SHADED);
    SO_NODE_DEFINE_ENUM_VALUE(RealizationStatus, UNREALIZED);
    SO_NODE_DEFINE_ENUM_VALUE(RealizationStatus, REALIZED);
    SO_NODE_DEFINE_ENUM_VALUE(RealizationStatus, FAILED);
    SO_NODE_DEFINE_ENUM_VALUE(MaterialPolicy, MATERIAL_INHERIT);
    SO_NODE_DEFINE_ENUM_VALUE(MaterialPolicy, MATERIAL_DATABASE);

    SO_NODE_ADD_FIELD(instanceKey, (""));
    SO_NODE_ADD_FIELD(path, (""));
    SO_NODE_ADD_FIELD(parentInstanceKey, (""));
    SO_NODE_ADD_FIELD(occurrenceIndex, (0));
    SO_NODE_ADD_FIELD(booleanOperation, (BOOLEAN_UNION));
    SO_NODE_ADD_FIELD(displayName, (""));
    SO_NODE_ADD_FIELD(representationKey, (""));
    SO_NODE_ADD_FIELD(representationMode, (-1));
    SO_NODE_ADD_FIELD(shadedEdges, (TRUE));
    SO_NODE_ADD_FIELD(auxiliarySource, (FALSE));
    SO_NODE_ADD_FIELD(drawMode, (WIREFRAME));
    SO_NODE_SET_SF_ENUM_TYPE(drawMode, DrawMode);
    SO_NODE_ADD_FIELD(visible, (TRUE));
    SO_NODE_ADD_FIELD(selected, (FALSE));
    SO_NODE_ADD_FIELD(highlighted, (FALSE));
    SO_NODE_ADD_FIELD(lineStyle, (0));
    SO_NODE_ADD_FIELD(lineWidth, (0));
    SO_NODE_ADD_FIELD(transparency, (0.0f));
    SO_NODE_ADD_FIELD(materialColorValid, (FALSE));
    SO_NODE_ADD_FIELD(materialColor, (SbColor(1.0f, 1.0f, 1.0f)));
    SO_NODE_ADD_FIELD(materialRevision, (0));
    SO_NODE_ADD_FIELD(materialPolicy, (MATERIAL_INHERIT));
    SO_NODE_SET_SF_ENUM_TYPE(materialPolicy, MaterialPolicy);
    SO_NODE_ADD_FIELD(databaseMetadataValid, (FALSE));
    SO_NODE_ADD_FIELD(databaseRegionId, (0));
    SO_NODE_ADD_FIELD(databaseAirCode, (0));
    SO_NODE_ADD_FIELD(databaseMaterialId, (0));
    SO_NODE_ADD_FIELD(databaseLos, (0));
    SO_NODE_ADD_FIELD(databaseMaterialColorValid, (FALSE));
    SO_NODE_ADD_FIELD(databaseMaterialColor,
		      (SbColor(1.0f, 1.0f, 1.0f)));
    SO_NODE_ADD_FIELD(databaseMaterialShader, (""));
    SO_NODE_ADD_FIELD(colorOverride, (FALSE));
    SO_NODE_ADD_FIELD(color, (SbColor(1.0f, 1.0f, 1.0f)));
    SO_NODE_ADD_FIELD(selectedColor, (SbColor(1.0f, 1.0f, 1.0f)));
    SO_NODE_ADD_FIELD(highlightedColor, (SbColor(1.0f, 1.0f, 0.0f)));
    SO_NODE_ADD_FIELD(ghostedColor, (SbColor(0.55f, 0.55f, 0.55f)));
    SO_NODE_ADD_FIELD(drawMatrixValid, (FALSE));
    SO_NODE_ADD_FIELD(drawMatrix, (SbMatrix::identity()));
    SO_NODE_ADD_FIELD(drawCenterValid, (FALSE));
    SO_NODE_ADD_FIELD(drawCenter, (SbVec3f(0.0f, 0.0f, 0.0f)));
    SO_NODE_ADD_FIELD(drawSizeValid, (FALSE));
    SO_NODE_ADD_FIELD(drawSize, (0.0f));
    SO_NODE_ADD_FIELD(sourceBoundsValid, (FALSE));
    SO_NODE_ADD_FIELD(sourceBoundsExact, (FALSE));
    SO_NODE_ADD_FIELD(sourceBoundsMin, (SbVec3f(0.0f, 0.0f, 0.0f)));
    SO_NODE_ADD_FIELD(sourceBoundsMax, (SbVec3f(0.0f, 0.0f, 0.0f)));
    SO_NODE_ADD_FIELD(tessellationAbsTol, (0.0f));
    SO_NODE_ADD_FIELD(tessellationRelTol, (0.01f));
    SO_NODE_ADD_FIELD(tessellationNormTol, (0.0f));
    SO_NODE_ADD_FIELD(lodBotThreshold, (0));
    SO_NODE_ADD_FIELD(sourceRevision, (0));
    SO_NODE_ADD_FIELD(inputsRevision, (0));
    SO_NODE_ADD_FIELD(viewRevision, (0));
    SO_NODE_ADD_FIELD(realizedRevision, (0));
    SO_NODE_ADD_FIELD(realizedSourceRevision, (0));
    SO_NODE_ADD_FIELD(realizedInputsRevision, (0));
    SO_NODE_ADD_FIELD(realizedViewRevision, (0));
    SO_NODE_ADD_FIELD(realizationStatus, (UNREALIZED));
    SO_NODE_SET_SF_ENUM_TYPE(realizationStatus, RealizationStatus);
    SO_NODE_ADD_FIELD(realizationDiagnostic, (""));
    SO_NODE_ADD_FIELD(realizationIdentity, (""));
    SO_NODE_ADD_FIELD(realizationRoleFlags, (REALIZATION_ROLE_NONE));
    SO_NODE_ADD_FIELD(realizationViewDependent, (FALSE));
    SO_NODE_ADD_FIELD(realizationCsgLodEnabled, (FALSE));
    SO_NODE_ADD_FIELD(realizationMeshLodEnabled, (FALSE));
    SO_NODE_ADD_FIELD(realizationViewScale, (0.0f));
    SO_NODE_ADD_FIELD(realizationLodScale, (1.0f));
    SO_NODE_ADD_FIELD(realizationViewWidth, (0));
    SO_NODE_ADD_FIELD(realizationViewHeight, (0));
    SO_NODE_ADD_FIELD(realizationBotThreshold, (0));
    SO_NODE_ADD_FIELD(realizationCurveScale, (0.0f));
    SO_NODE_ADD_FIELD(realizationPointScale, (0.0f));
    SO_NODE_ADD_FIELD(stale, (TRUE));
    SO_NODE_ADD_FIELD(staleReason, (STALE_SOURCE));
    /* Field metadata is complete.  Do not carry Obol's class metadata lock
     * into auditor attachment, whose notification lock has its own order. */
    obol_node_constructor_lock.release();

    if (observation == FieldObservation::Observe) {
	this->d->observeFields = true;
	try { this->attachObservedFieldAuditors(); }
	catch (...) {
	    this->detachObservedFieldAuditors();
	    throw;
	}
    }
}

SoBRLDatabaseSource::~SoBRLDatabaseSource(void)
{
    this->d->observeFields = false;
    this->detachObservedFieldAuditors();
    this->clearCompiledAssembly();
    this->discardCompactInstanceHistory();
    this->clearMeshLod();
}

void
SoBRLDatabaseSource::initClass(void)
{
    SoCADAssembly::initClass();
    SoBRLCadAssembly::initClass();
    SoBRLCadRenderBatch::initClass();
    SO_NODE_INIT_CLASS(SoBRLDatabaseSource, SoSeparator, "Separator");
}

struct ObservedFieldChange {
    bool watched = false;
    uint32_t reason = SoBRLDatabaseSource::STALE_NONE;
};

bool
source_external_realization_supports_draw_mode(
    const SoBRLDatabaseSource &source, int mode)
{
    return (source.realizationRoleFlags.getValue() &
	    SoBRLDatabaseSource::REALIZATION_ROLE_EXTERNAL) &&
	source.realizationStatus.getValue() == SoBRLDatabaseSource::REALIZED &&
	!source.stale.getValue() &&
	((mode == SoBRLDatabaseSource::SHADED &&
	  source.hasRealizedMeshGeometry()) ||
	 (mode == SoBRLDatabaseSource::WIREFRAME &&
	  source.hasRealizedWireGeometry()));
}

static ObservedFieldChange
observed_field_change(const SoBRLDatabaseSource &source, const SoField *field)
{
    ObservedFieldChange change;
    change.watched = field == &source.path || field == &source.instanceKey ||
	field == &source.representationKey || field == &source.representationMode ||
	field == &source.drawMode || field == &source.tessellationAbsTol ||
	field == &source.tessellationRelTol || field == &source.tessellationNormTol ||
	field == &source.lodBotThreshold || field == &source.sourceRevision ||
	field == &source.inputsRevision || field == &source.viewRevision;
    if (!change.watched)
	return change;

    const int terminalEvaluated =
	source.representationMode.getValue() == SoBRLDatabaseSource::REPRESENTATION_EVAL_WIRE ||
	source.representationMode.getValue() == SoBRLDatabaseSource::REPRESENTATION_EVAL_POINTS;
    /* Evaluated sources own a complete terminal CSG result.  The camera and
     * draw-channel fields which drive progressive source production do not
     * change that result; configuration notifications for those fields must
	 * not send it back through the view-dependent pipeline. */
    if (terminalEvaluated &&
	(field == &source.viewRevision || field == &source.lodBotThreshold ||
	 field == &source.drawMode || field == &source.representationMode))
	return change;

    /* A delayed revision callback for an already realized epoch adds no
     * invalidation; configuration changes still synchronize their owners. */
    change.reason = SoBRLDatabaseSource::STALE_SOURCE;
    if (field == &source.inputsRevision) {
	change.reason = source.realizedInputsRevision.getValue() != source.inputsRevision.getValue() ?
	    SoBRLDatabaseSource::STALE_INPUTS : SoBRLDatabaseSource::STALE_NONE;
    } else if (field == &source.sourceRevision) {
	change.reason = source.realizedSourceRevision.getValue() != source.sourceRevision.getValue() ?
	    SoBRLDatabaseSource::STALE_SOURCE : SoBRLDatabaseSource::STALE_NONE;
    } else if (field == &source.viewRevision) {
	change.reason = source.realizedViewRevision.getValue() != source.viewRevision.getValue() ?
	    SoBRLDatabaseSource::STALE_VIEW : SoBRLDatabaseSource::STALE_NONE;
    } else if (field == &source.lodBotThreshold) {
	change.reason = SoBRLDatabaseSource::STALE_VIEW;
    } else if (field == &source.drawMode) {
	change.reason = source_external_realization_supports_draw_mode(
	    source, source.drawMode.getValue()) ?
	    SoBRLDatabaseSource::STALE_NONE : SoBRLDatabaseSource::STALE_DRAW;
    } else if (field == &source.representationMode) {
	change.reason = SoBRLDatabaseSource::STALE_DRAW;
    } else if (field == &source.tessellationAbsTol ||
	    field == &source.tessellationRelTol || field == &source.tessellationNormTol) {
	change.reason = SoBRLDatabaseSource::STALE_TESSELLATION;
    }
    return change;
}

void
SoBRLDatabaseSource::notify(SoNotList *list)
{
    SoField *field = list ? list->getLastField() : nullptr;
    const ObservedFieldChange change = this->d->observeFields ?
	observed_field_change(*this, field) : ObservedFieldChange();
    if (change.watched && !PreparedFieldNotificationScope::consume(field)) {
	if (change.reason)
	    this->failSafeObservedFieldChange(change.reason);
	this->publishObservedFieldChange(change.reason);
    }
    inherited::notify(list);
}

void
SoBRLDatabaseSource::attachObservedFieldAuditors(void)
{
    /* A quiet container suppresses its own inherited propagation, but Obol
     * skips the field notification path entirely when a field has no direct
     * auditors.  These no-op auditors keep that path live; notify() performs
     * the synchronous publication before any auditor is scheduled. */
    const std::array<SoField *, Impl::ObservedFieldCount> fields{{
	&this->path, &this->instanceKey, &this->representationKey,
	&this->representationMode, &this->drawMode, &this->tessellationAbsTol,
	&this->tessellationRelTol, &this->tessellationNormTol,
	&this->lodBotThreshold, &this->sourceRevision, &this->inputsRevision,
	&this->viewRevision
    }};
    for (size_t i = 0; i < fields.size(); ++i) {
	auto *auditor = new SoFieldSensor;
	this->d->observedFieldAuditors[i] = auditor;
	auditor->setPriority(0);
	auditor->attach(fields[i]);
    }
}

void
SoBRLDatabaseSource::detachObservedFieldAuditors(void) noexcept
{
    for (SoFieldSensor *&auditor : this->d->observedFieldAuditors) {
	if (auditor)
	    auditor->detach();
	delete auditor;
	auditor = nullptr;
    }
}

void
SoBRLDatabaseSource::clearCompiledAssembly(void)
{
    if (this->d->compiledAssembly) {
	const int childIndex = this->findChild(this->d->compiledAssembly);
	if (childIndex >= 0)
	    this->removeChild(childIndex);
	this->d->compiledAssembly->unref();
	this->d->compiledAssembly = NULL;
    }
    this->d->compiledAssemblyDirty = TRUE;
    this->d->compiledAssemblyActive = FALSE;
    this->d->compiledAssemblyNodeId = 0;
    this->d->clearCompiledCompactEvidence();
    this->markCadBatchDirty();
}

void
SoBRLDatabaseSource::ensureCompiledAssemblyChild(void)
{
    if (this->d->compiledAssembly && this->findChild(this->d->compiledAssembly) < 0)
	this->addChild(this->d->compiledAssembly);
}

void
SoBRLDatabaseSource::markCompiledAssemblyDirty(void)
{
    this->d->compiledAssemblyDirty = TRUE;
    this->d->compiledAssemblyActive = FALSE;
    this->d->compiledAssemblyNodeId = 0;
}

void
SoBRLDatabaseSource::markCadBatchDirty(void)
{
    bobol_identity_advance(this->d->cadBatchRevision);
    this->d->cadBatchDeltas.clear();
    this->d->cadBatchDeltaEntryCount = 0;
    this->d->cadBatchDeltaFloorRevision =
	this->d->cadBatchRevision;
}

/* Multiple views acknowledge independently. A journal allocation failure
 * must preserve the already-published mutation: discard sparse history and
 * force consumers below the new floor to read authoritative state once. */
template <typename Delta>
static void
database_source_record_compact_delta(uint64_t &revision,
    uint64_t &floorRevision, size_t &retainedEntryCount,
    std::deque<Delta> &deltas, const std::vector<size_t> &entryIndices,
    Delta delta)
{
    if (entryIndices.empty())
	return;
    bobol_identity_advance(revision);
    try {
	delta.revision = revision;
	delta.entryIndices = entryIndices;
	std::sort(delta.entryIndices.begin(), delta.entryIndices.end());
	delta.entryIndices.erase(std::unique(delta.entryIndices.begin(),
	    delta.entryIndices.end()), delta.entryIndices.end());
	deltas.push_back(std::move(delta));
    } catch (const std::bad_alloc &) {
	deltas.clear();
	retainedEntryCount = 0;
	floorRevision = revision;
	return;
    }
    retainedEntryCount += deltas.back().entryIndices.size();
    static const size_t maxDeltaBatches = 256;
    static const size_t maxDeltaEntries = 65536;
    while (deltas.size() > maxDeltaBatches || retainedEntryCount > maxDeltaEntries) {
	const Delta &front = deltas.front();
	retainedEntryCount -= front.entryIndices.size();
	floorRevision = std::max(floorRevision, front.revision);
	deltas.pop_front();
    }
}

void
SoBRLDatabaseSource::markCadBatchDirty(
    const std::vector<size_t> &entryIndices)
{
    database_source_record_compact_delta(this->d->cadBatchRevision,
	this->d->cadBatchDeltaFloorRevision, this->d->cadBatchDeltaEntryCount,
	this->d->cadBatchDeltas, entryIndices, Impl::CadBatchDelta());
}

SbBool
SoBRLDatabaseSource::getCadBatchChangedEntries(
    uint64_t revision, std::vector<size_t> &entryIndices) const
{
    entryIndices.clear();
    if (revision == this->d->cadBatchRevision)
	return TRUE;
    if (!revision || revision > this->d->cadBatchRevision ||
	revision < this->d->cadBatchDeltaFloorRevision)
	return FALSE;

    for (const Impl::CadBatchDelta &delta : this->d->cadBatchDeltas) {
	if (delta.revision <= revision)
	    continue;
	entryIndices.insert(entryIndices.end(), delta.entryIndices.begin(),
	    delta.entryIndices.end());
    }
    if (entryIndices.empty())
	return FALSE;
    std::sort(entryIndices.begin(), entryIndices.end());
    entryIndices.erase(std::unique(entryIndices.begin(),
	entryIndices.end()), entryIndices.end());
    return TRUE;
}

void
SoBRLDatabaseSource::markDisplayMeshLodDirty(void)
{
    bobol_identity_advance(this->d->displayMeshLodRevision);
    this->d->displayMeshLodDeltas.clear();
    this->d->displayMeshLodDeltaEntryCount = 0;
    this->d->displayMeshLodDeltaFloorRevision =
	this->d->displayMeshLodRevision;
}

void
SoBRLDatabaseSource::markDisplayMeshLodDirty(
    const std::vector<size_t> &entryIndices, SbBool coverageInvalidated)
{
    Impl::DisplayMeshLodDelta delta;
    delta.coverageInvalidated = coverageInvalidated;
    database_source_record_compact_delta(
	this->d->displayMeshLodRevision,
	this->d->displayMeshLodDeltaFloorRevision,
	this->d->displayMeshLodDeltaEntryCount,
	this->d->displayMeshLodDeltas, entryIndices, std::move(delta));
}

void
SoBRLDatabaseSource::markDisplayMeshLodVisibilityDirty(
    const std::vector<size_t> &entryIndices)
{
    database_source_record_compact_delta(
	this->d->displayMeshLodVisibilityRevision,
	this->d->displayMeshLodVisibilityDeltaFloorRevision,
	this->d->displayMeshLodVisibilityDeltaEntryCount,
	this->d->displayMeshLodVisibilityDeltas, entryIndices,
	Impl::DisplayMeshLodDelta());
}

uint64_t
SoBRLDatabaseSource::cadBatchRevisionGet(void) const
{
    return this->d->cadBatchRevision;
}

void
SoBRLDatabaseSource::clearCompactInstanceIndex(void)
{
    if (getenv("BOBOL_LOD_TRACE_SOURCE_CONTRACT") &&
	this->d->compactIndex &&
	this->d->compactIndex->sourceMeshRequestCount > 0)
	bu_log("BObol LoD source contract clearing compact index path=%s "
	       "entries=%zu requests=%zu\n",
	       this->path.getValue().getString(),
	       this->d->compactIndex->entries.size(),
	       this->d->compactIndex->sourceMeshRequestCount);
    if (this->d->compactIndex) {
	delete this->d->previousCompactIndex;
	this->d->previousCompactIndex = this->d->compactIndex;
    }
    this->d->compactIndex = NULL;
    bobol_identity_advance(this->d->compactPopulationEpoch);
    this->revokeCompactStreamAuthority();
    this->d->compactOverviewState =
	BObolCompactOccurrenceRegistryState::OverviewState::Absent;
    this->d->compactIndexActive = FALSE;
    this->d->compactOccurrenceRegistry = FALSE;
    this->d->displayMeshLodContractRevisionValid = FALSE;
    this->markCompiledAssemblyDirty();
    this->markCadBatchDirty();
    this->markDisplayMeshLodDirty();
}

void
SoBRLDatabaseSource::discardCompactInstanceHistory(void)
{
    delete this->d->compactIndex;
    this->d->compactIndex = NULL;
    bobol_identity_advance(this->d->compactPopulationEpoch);
    this->revokeCompactStreamAuthority();
    this->d->compactOverviewState =
	BObolCompactOccurrenceRegistryState::OverviewState::Absent;
    delete this->d->previousCompactIndex;
    this->d->previousCompactIndex = NULL;
    this->d->compactIndexActive = FALSE;
    this->d->compactOccurrenceRegistry = FALSE;
    this->d->displayMeshLodContractRevisionValid = FALSE;
    this->markCompiledAssemblyDirty();
    this->markCadBatchDirty();
    this->markDisplayMeshLodDirty();
}

void
SoBRLDatabaseSource::installCompactInstanceIndex(
    std::unique_ptr<BObolCompactInstanceIndex> candidate,
    SbBool occurrenceRegistry, uint64_t handleSourceId)
{
    if (!candidate)
	return;
    const BObolCompactInstanceIndex *previous = this->d->compactIndex ?
	this->d->compactIndex : this->d->previousCompactIndex;
    BObolCompactInstanceIndex *index = candidate.get();
    compact_prepare_installation(previous, *index, *this->d);
    SbBox3f bounds;
    (void)compact_index_source_bounds(*index, bounds);

    /* Every allocation above belongs to the candidate. From here, publish
     * the complete registry and release history before notifying observers. */
    this->clearCompactInstanceIndex();
    this->d->compactIndex = candidate.release();
    this->d->compactHandleSourceId = handleSourceId;
    this->d->compactIndexActive = TRUE;
    this->d->compactOccurrenceRegistry = occurrenceRegistry;
    this->d->compactExpectedInstanceCount = index->entries.size();
    for (const BObolCompactInstanceEntry &entry : index->entries) {
	if (!entry.visible || !BU_STR_EQUAL(
		entry.shapeSummary.recordRole.getString(), "lod-overview"))
	    continue;
	this->d->compactOverviewState =
	    BObolCompactOccurrenceRegistryState::OverviewState::Visible;
	break;
    }
    this->d->displayMeshLodContractRevisionValid =
	index->sourceMeshRequestCount > 0 ? TRUE : FALSE;
    this->d->displayMeshLodContractSourceRevision =
	this->sourceRevision.getValue();
    this->d->displayMeshLodContractInputsRevision =
	this->inputsRevision.getValue();
    if (getenv("BOBOL_LOD_TRACE_SOURCE_CONTRACT"))
	bu_log("BObol LoD source contract installed compact index path=%s "
	       "entries=%zu requests=%zu resident_progressive=%zu "
	       "targets=%zu registry=%d draw=%d threshold=%u "
	       "view_dependent=%d mesh_lod=%d\n",
	       this->path.getValue().getString(), index->entries.size(),
	       index->sourceMeshRequestCount,
	       index->residentProgressiveGeometryCount,
	       index->displayLodTargetCount,
	       occurrenceRegistry ? 1 : 0,
	       source_record_draw_mode(this),
	       this->lodBotThreshold.getValue(),
	       this->realizationViewDependent.getValue() ? 1 : 0,
	       this->realizationMeshLodEnabled.getValue() ? 1 : 0);
    delete this->d->previousCompactIndex;
    this->d->previousCompactIndex = NULL;

    const bool clearSelection = !index->entries.empty() &&
	!this->d->compactSelectedPaths.empty() && this->selected.getValue();
    const SbBool selectionNotifications = this->selected.enableNotify(FALSE);
    if (clearSelection)
	this->selected = FALSE;
    this->selected.enableNotify(selectionNotifications);
    if (!this->hasExactSourceBounds()) {
	if (!bounds.isEmpty())
	    (void)this->setSourceBoundsState(TRUE, bounds.getMin(), bounds.getMax(), FALSE);
	else
	    this->clearSourceBounds();
    }
    if (clearSelection && selectionNotifications)
	this->selected.touch();
}

void
SoBRLDatabaseSource::markStale(void)
{
    this->markStale(STALE_SOURCE);
}


int
SoBRLDatabaseSource::getEffectiveLodDrawMode(void) const
{
    switch (this->representationMode.getValue()) {
	case REPRESENTATION_SHADED_BOTS:
	    return BOBOL_LOD_DRAW_SHADED_BOTS;
	case REPRESENTATION_SHADED:
	    return BOBOL_LOD_DRAW_SHADED;
	case REPRESENTATION_HIDDEN_LINE:
	    return BOBOL_LOD_DRAW_HIDDEN_LINE;
	case REPRESENTATION_EVAL_POINTS:
	    return BOBOL_LOD_DRAW_POINTS;
	case REPRESENTATION_EVAL_WIRE:
	case REPRESENTATION_WIRE:
	    return BOBOL_LOD_DRAW_WIRE;
	default:
	    break;
    }

    return this->drawMode.getValue() == SHADED ?
	BOBOL_LOD_DRAW_SHADED : BOBOL_LOD_DRAW_WIRE;
}

static void
prepare_shape_realization(SoNode *node, const SourceRealizationValues &next,
    std::vector<std::unique_ptr<PreparedShapeRealization>> &shapes,
    std::unordered_set<SoNode *> &visited)
{
    if (!node || node->isOfType(SoBRLDatabaseSource::getClassTypeId()) ||
	!visited.insert(node).second)
	return;
    if (node->isOfType(SoBRLVListShape::getClassTypeId()))
	shapes.push_back(std::make_unique<PreparedShapeRealization>(
	    *static_cast<SoBRLVListShape *>(node), next));
    else if (node->isOfType(SoBRLMeshShape::getClassTypeId()))
	shapes.push_back(std::make_unique<PreparedShapeRealization>(
	    *static_cast<SoBRLMeshShape *>(node), next));
    else if (node->isOfType(SoGroup::getClassTypeId())) {
	auto *group = static_cast<SoGroup *>(node);
	for (int i = 0; i < group->getNumChildren(); ++i)
	    prepare_shape_realization(group->getChild(i), next, shapes, visited);
    }
}

static std::vector<std::unique_ptr<PreparedShapeRealization>>
prepare_owned_realizations(SoBRLDatabaseSource &source, const SourceRealizationValues &next)
{
    std::vector<std::unique_ptr<PreparedShapeRealization>> shapes;
    std::unordered_set<SoNode *> visited;
    for (int i = 0; i < source.getNumChildren(); ++i)
	prepare_shape_realization(source.getChild(i), next, shapes, visited);
    return shapes;
}

int
SoBRLDatabaseSource::setRealizationState(int nextStatus,
	uint32_t nextRealizedSourceRevision,
	uint32_t nextRealizedInputsRevision,
	uint32_t nextStaleReason,
	const char *diagnostic)
{
    return this->publishRealizationState(nextStatus, nextRealizedSourceRevision,
	nextRealizedInputsRevision, nextStaleReason, diagnostic, nullptr);
}

int
SoBRLDatabaseSource::publishRealizationState(int nextStatus,
	uint32_t nextRealizedSourceRevision, uint32_t nextRealizedInputsRevision,
	uint32_t nextStaleReason, const char *diagnostic,
	BObolSourceRealizationEffects *effects, PublicationCommit committed, void *context)
{
    return this->publishRealizationStateWithRoles(nextStatus,
	nextRealizedSourceRevision, nextRealizedInputsRevision,
	nextStaleReason, diagnostic, this->realizationRoleFlags.getValue(),
	effects, committed, context);
}

int
SoBRLDatabaseSource::publishRealizationStateWithRoles(int nextStatus,
	uint32_t nextRealizedSourceRevision, uint32_t nextRealizedInputsRevision,
	uint32_t nextStaleReason, const char *diagnostic, int nextRoleFlags,
	BObolSourceRealizationEffects *effects, PublicationCommit committed,
	void *context)
{
    const SbBool wasBatchEligible =
	this->realizationStatus.getValue() == REALIZED &&
	!this->stale.getValue();
    if (nextStatus != REALIZED && nextStatus != UNREALIZED &&
	nextStatus != FAILED)
	nextStatus = UNREALIZED;

    const SbBool realized = nextStatus == REALIZED ? TRUE : FALSE;
    if (realized) {
	nextRealizedSourceRevision = nextRealizedSourceRevision ?
				     nextRealizedSourceRevision : this->sourceRevision.getValue();
	nextRealizedInputsRevision = nextRealizedInputsRevision ?
				     nextRealizedInputsRevision : this->inputsRevision.getValue();
	nextStaleReason = STALE_NONE;
    } else if (!nextStaleReason) {
	nextStaleReason = STALE_SOURCE;
    }

    const SbBool nextStale = realized ? FALSE : TRUE;
    const SourceRealizationValues next{{{
	realized ? nextRealizedSourceRevision : this->realizedRevision.getValue(),
	realized ? nextRealizedSourceRevision : this->realizedSourceRevision.getValue(),
	realized ? nextRealizedInputsRevision : this->realizedInputsRevision.getValue(),
	realized ? this->viewRevision.getValue() : this->realizedViewRevision.getValue()}},
	nextStatus, diagnostic ? diagnostic : "", nextStale, nextStaleReason};
    const int validRoleFlags = REALIZATION_ROLE_CSG |
	REALIZATION_ROLE_MESH | REALIZATION_ROLE_EXTERNAL;
    nextRoleFlags &= validRoleFlags;
    const bool rolesChanged =
	this->realizationRoleFlags.getValue() != nextRoleFlags;
    PreparedRealizationFields<SoSFEnum, 1> publication(*this,
	{{&this->realizedRevision, &this->realizedSourceRevision,
	    &this->realizedInputsRevision, &this->realizedViewRevision}},
	this->realizationStatus, this->realizationDiagnostic, this->stale,
	this->staleReason, next,
	{{{&this->realizationRoleFlags, rolesChanged}}});
    if (!publication.changed())
	return 0;
    auto shapes = prepare_owned_realizations(*this, next);

    publication.commit();
    if (rolesChanged)
	this->realizationRoleFlags = nextRoleFlags;
    for (auto &shape : shapes)
	shape->fields.commit();
    const SbBool isBatchEligible = realized && !nextStale;
    if (wasBatchEligible != isBatchEligible || rolesChanged)
	this->markCadBatchDirty();
    this->markCompiledAssemblyDirty();
    if (effects) effects->commit(true);
    if (committed) committed(context);
    publication.restore();
    for (auto &shape : shapes)
	shape->fields.restore();
    std::exception_ptr failure;
    publication.notify(failure);
    for (auto &shape : shapes)
	shape->fields.notify(failure);
    if (effects) effects->notify(failure);
    if (failure)
	std::rethrow_exception(failure);
    return 1;
}

bool
invalidation_revokes_source_contract(uint32_t reason)
{
    return (reason & (SoBRLDatabaseSource::STALE_SOURCE | SoBRLDatabaseSource::STALE_INPUTS |
	SoBRLDatabaseSource::STALE_DATABASE)) != 0;
}

void
SoBRLDatabaseSource::markStale(uint32_t reason)
{
    if (!reason) return;
    const SbBool hadCurrentDisplayMeshLodContract = this->hasDisplayMeshLodRequests();
    /* Only source identity changes revoke immutable producer data. View and
     * presentation changes retain that data for the existing LoD planner. */
    const bool revokeSourceContract = invalidation_revokes_source_contract(reason);
    const bool retainExternalFailure = reason == STALE_VIEW &&
	(this->realizationRoleFlags.getValue() & REALIZATION_ROLE_EXTERNAL) &&
	this->realizationStatus.getValue() == FAILED;
    const SourceRealizationValues next{{{this->realizedRevision.getValue(),
	this->realizedSourceRevision.getValue(), this->realizedInputsRevision.getValue(),
	this->realizedViewRevision.getValue()}}, retainExternalFailure ? FAILED : UNREALIZED,
	retainExternalFailure ? this->realizationDiagnostic.getValue().getString() : "",
	TRUE, this->staleReason.getValue() | reason};
    PreparedRealizationFields<SoSFEnum, 1> publication(*this,
	{{&this->realizedRevision, &this->realizedSourceRevision,
	    &this->realizedInputsRevision, &this->realizedViewRevision}},
	this->realizationStatus, this->realizationDiagnostic, this->stale, this->staleReason,
	next, {{{&this->sourceBoundsExact, revokeSourceContract && this->sourceBoundsExact.getValue()}}});
    auto shapes = prepare_owned_realizations(*this, next);

    publication.commit();
    for (auto &shape : shapes) shape->fields.commit();
    if (revokeSourceContract) {
	this->revokeSourceResourceAuthority();
	this->sourceBoundsExact = FALSE;
    }
    this->markCompiledAssemblyDirty();
    this->markCadBatchDirty();
    publication.restore();
    for (auto &shape : shapes) shape->fields.restore();
    std::exception_ptr failure;
    publication.notify(failure);
    for (auto &shape : shapes) shape->fields.notify(failure);
    try {
	if (getenv("BOBOL_LOD_TRACE_SOURCE_CONTRACT") && hadCurrentDisplayMeshLodContract &&
	    !this->hasDisplayMeshLodRequests())
	    bu_log("BObol LoD source contract invalidated path=%s reason=%u "
		"source_revision=%u inputs_revision=%u requests=%zu\n",
		this->path.getValue().getString(), reason, this->sourceRevision.getValue(),
		this->inputsRevision.getValue(), this->d->compactIndex ?
		    this->d->compactIndex->sourceMeshRequestCount : 0);
    } catch (...) { if (!failure) failure = std::current_exception(); }
    if (failure) std::rethrow_exception(failure);
}

int
SoBRLDatabaseSource::setRealizationRoleFlags(int roleFlags)
{
    return this->setRealizationRoleFlags(roleFlags, nullptr, nullptr);
}

int
SoBRLDatabaseSource::setRealizationRoleFlags(int roleFlags, PublicationCommit committed, void *context)
{
    const int validFlags = REALIZATION_ROLE_CSG | REALIZATION_ROLE_MESH |
			   REALIZATION_ROLE_EXTERNAL;
    roleFlags &= validFlags;
    if (this->realizationRoleFlags.getValue() == roleFlags)
	return 0;

    PreparedFieldNotifications<1> publication(*this, {{{&this->realizationRoleFlags, true}}});
    this->realizationRoleFlags = roleFlags;
    // Role flags affect source admission; owned geometry and appearance stay intact.
    this->markCompiledAssemblyDirty();
    this->markCadBatchDirty();
    if (committed) committed(context);
    std::exception_ptr failure;
    publication.notify(failure);
    if (failure) std::rethrow_exception(failure);
    return 1;
}

int
SoBRLDatabaseSource::setSourceBoundsState(SbBool nextBoundsValid,
	const SbVec3f &nextBoundsMin,
	const SbVec3f &nextBoundsMax,
	SbBool nextBoundsExact)
{
    return this->setSourceBoundsState(nextBoundsValid, nextBoundsMin, nextBoundsMax,
	nextBoundsExact, nullptr, nullptr);
}

int
SoBRLDatabaseSource::setSourceBoundsState(SbBool nextBoundsValid,
	const SbVec3f &nextBoundsMin, const SbVec3f &nextBoundsMax,
	SbBool nextBoundsExact, PublicationCommit committed, void *context)
{
    SbVec3f sanitizedMin(0.0f, 0.0f, 0.0f);
    SbVec3f sanitizedMax(0.0f, 0.0f, 0.0f);
    if (nextBoundsValid) {
	const SbBox3f bounds =
	    database_source_box_from_minmax(nextBoundsMin, nextBoundsMax);
	sanitizedMin = bounds.getMin();
	sanitizedMax = bounds.getMax();
    }

    nextBoundsExact = nextBoundsValid && nextBoundsExact;
    const std::array<SoField *, 4> fields = {{&this->sourceBoundsValid,
	&this->sourceBoundsExact, &this->sourceBoundsMin, &this->sourceBoundsMax}};
    const std::array<bool, fields.size()> differences = {{
	this->sourceBoundsValid.getValue() != nextBoundsValid,
	this->sourceBoundsExact.getValue() != nextBoundsExact,
	!database_source_vec3f_equal(this->sourceBoundsMin.getValue(), sanitizedMin),
	!database_source_vec3f_equal(this->sourceBoundsMax.getValue(), sanitizedMax)}};
    std::array<SbBool, fields.size()> notifications;
    for (size_t i = 0; i < fields.size(); ++i)
	notifications[i] = fields[i]->enableNotify(FALSE);
    /* Observers must see one coherent bound even if notification allocation
     * fails. Numeric field assignment with notifications disabled allocates
     * nothing; restore every notification flag before invoking any observer. */
    if (differences[0])
	this->sourceBoundsValid = nextBoundsValid;
    if (differences[1])
	this->sourceBoundsExact = nextBoundsExact;
    if (differences[2])
	this->sourceBoundsMin = sanitizedMin;
    if (differences[3])
	this->sourceBoundsMax = sanitizedMax;
    for (size_t i = 0; i < fields.size(); ++i)
	fields[i]->enableNotify(notifications[i]);
    const bool changed = std::any_of(differences.begin(), differences.end(), [](bool value) { return value; });
    if (changed && committed) committed(context);
    std::exception_ptr failure;
    for (size_t i = 0; i < fields.size(); ++i) {
	if (!differences[i] || !notifications[i])
	    continue;
	try { fields[i]->touch(); }
	catch (...) { if (!failure) failure = std::current_exception(); }
    }
    if (failure) std::rethrow_exception(failure);
    return changed;
}

int
SoBRLDatabaseSource::setSourceBoundsExactState(SbBool nextBoundsExact)
{
    nextBoundsExact = nextBoundsExact && this->sourceBoundsValid.getValue();
    if (this->sourceBoundsExact.getValue() == nextBoundsExact)
	return 0;
    this->sourceBoundsExact = nextBoundsExact;
    return 1;
}

void
SoBRLDatabaseSource::clearSourceBounds(void)
{
    (void)this->setSourceBoundsState(FALSE,
				     SbVec3f(0.0f, 0.0f, 0.0f),
				     SbVec3f(0.0f, 0.0f, 0.0f), FALSE);
}

SbBool
SoBRLDatabaseSource::getSourceBounds(SbBox3f &bounds) const
{
    bounds.makeEmpty();
    if (!this->sourceBoundsValid.getValue())
	return FALSE;

    bounds = database_source_box_from_minmax(
		 this->sourceBoundsMin.getValue(),
		 this->sourceBoundsMax.getValue());
    return bounds.isEmpty() ? FALSE : TRUE;
}

SbBool
SoBRLDatabaseSource::getEffectiveSourceBounds(SbBox3f &bounds) const
{
    if (!this->getSourceBounds(bounds))
	return FALSE;

    const SoMatrixTransform *transform = source_placement_transform(this);
    if (transform) {
	bounds = database_source_transform_bounds(bounds,
		 transform->matrix.getValue());
    } else if (this->drawMatrixValid.getValue()) {
	bounds = database_source_transform_bounds(bounds,
		 this->drawMatrix.getValue());
    }

    return bounds.isEmpty() ? FALSE : TRUE;
}

SbBool
SoBRLDatabaseSource::hasExactSourceBounds(void) const
{
    return this->sourceBoundsValid.getValue() &&
	this->sourceBoundsExact.getValue();
}

bool
BObolCadSourceState::setDatabaseBinding(struct db_i *database)
{
    if (this->dbip == database)
	return false;
    this->dbip = database;
    bobol_identity_advance(this->databaseBindingEpoch);
    return true;
}

void
SoBRLDatabaseSource::setDatabase(struct db_i *database)
{
    if (this->d->setDatabaseBinding(database))
	this->markStale(STALE_DATABASE);
}

struct db_i *
SoBRLDatabaseSource::getDatabase(void) const {
    return this->d->dbip;
}

static bool
database_source_mesh_lod_bounds_valid(const SbVec3f &bmin,
	const SbVec3f &bmax)
{
    for (int axis = 0; axis < 3; ++axis) {
	if (!std::isfinite(bmin[axis]) || !std::isfinite(bmax[axis]) ||
		bmin[axis] > bmax[axis])
	    return false;
    }
    return true;
}

int
SoBRLDatabaseSource::adoptMeshLod(
    const BObolSourceRealizationStamp &stamp,
    struct BObolMeshLod *lod,
    const SbVec3f &bmin,
    const SbVec3f &bmax)
{
    if (!lod || lod == this->d->meshLod ||
	!this->matchesRealizationStamp(stamp) ||
	!database_source_mesh_lod_bounds_valid(bmin, bmax))
	return 0;

    struct BObolMeshLod *retired = this->d->meshLod;
    this->d->meshLod = lod;
    this->d->meshLodBoundsMin = bmin;
    this->d->meshLodBoundsMax = bmax;
    this->d->meshLodBoundsValid = TRUE;
    if (retired)
	bobol_mesh_lod_destroy(retired);
    return 1;
}

struct BObolMeshLod *
SoBRLDatabaseSource::getMeshLod(void) const {
    return this->d->meshLod;
}

void
SoBRLDatabaseSource::clearMeshLod(void)
{
    struct BObolMeshLod *retired = this->d->meshLod;
    this->d->meshLod = NULL;
    this->d->meshLodBoundsValid = FALSE;
    this->d->meshLodBoundsMin.setValue(0.0f, 0.0f, 0.0f);
    this->d->meshLodBoundsMax.setValue(0.0f, 0.0f, 0.0f);
    if (retired)
	bobol_mesh_lod_destroy(retired);
}

SbBool
SoBRLDatabaseSource::getMeshLodBounds(SbVec3f &bmin,
				      SbVec3f &bmax) const
{
    if (!this->d->meshLodBoundsValid)
	return FALSE;

    bmin = this->d->meshLodBoundsMin;
    bmax = this->d->meshLodBoundsMax;
    return TRUE;
}

void
SoBRLDatabaseSource::revokeCompactStreamAuthority(void)
{
    this->d->compactExpectedInstanceCount = 0;
    this->d->compactExpectedInstanceCountCertified = FALSE;
    this->d->compactSourceProfile = BObolCompactSourceProfile();
    this->d->compactStagedSourceStream.reset();
}

void
SoBRLDatabaseSource::revokeSourceResourceAuthority(void)
{
    this->d->displayMeshLodContractRevisionValid = FALSE;
    this->revokeCompactStreamAuthority();
    this->clearMeshLod();
}

void
SoBRLDatabaseSource::configureDatabaseSource(const char *sourcePath,
	struct db_i *database,
	int mode,
	uint32_t revision)
{
    this->configureDatabaseSourceInstance(sourcePath, sourcePath, database,
					  mode, revision);
}

void
SoBRLDatabaseSource::configureDatabaseSourceInstance(
    const char *sourceInstanceKey,
    const char *sourcePath,
    struct db_i *database,
    int mode,
    uint32_t revision)
{
    this->configureDatabaseSourceInstanceRepresentation(sourceInstanceKey,
	    sourcePath, NULL, -1, database, mode, revision);
}


/* Prepare strings and notification state before changing the source. The fixed
 * field set is the terminal realization record, not another scene snapshot. */
int
SoBRLDatabaseSource::adoptDetachedCompactRealization(
    const BObolSourceRealizationStamp &stamp,
    SoBRLDatabaseSource *detached,
    SbBool authoritativeStreamDrained,
    const std::shared_ptr<BObolCompactOccurrenceStream> &stagedSourceStream)
{
    return this->adoptDetachedCompactRealization(stamp, detached,
	authoritativeStreamDrained, stagedSourceStream, nullptr);
}

int
SoBRLDatabaseSource::adoptDetachedCompactRealization(
    const BObolSourceRealizationStamp &stamp,
    SoBRLDatabaseSource *detached,
    SbBool authoritativeStreamDrained,
    const std::shared_ptr<BObolCompactOccurrenceStream> &stagedSourceStream,
    BObolSourceRealizationEffects *effects)
{
    if (!detached || !this->matchesRealizationStamp(stamp) ||
	!stamp.matchesConfiguration(*detached))
	return 0;

    SbModernUtils::SoNodeRef sourceOwner(this);
    SbModernUtils::SoNodeRef detachedOwner(detached);

    /*
     * A progressive worker publishes every authoritative occurrence through
     * the hand-off stream before it reaches COMPLETE.  When that stream has
     * been drained, the live index already is the detached realization; its
     * only possible extra is the temporary whole-target overview.  Preserve
     * the live index and compiled assembly in that common case.  Replacing
     * the index here used to invalidate every retained part generation and
     * turn the final hand-off of a 5k/50k draw into one unbounded rebuild.
     */
    BObolCompactInstanceIndex *current = this->d->compactIndex;
    BObolCompactInstanceIndex *authoritative = detached->d->compactIndex;
    if (!current || current->entries.empty() ||
	(!authoritative && !authoritativeStreamDrained))
	return 0;
    size_t overviewCount = 0;
    for (BObolCompactInstanceEntry &entry : current->entries) {
	if (BU_STR_EQUAL(entry.shapeSummary.recordRole.getString(),
		"lod-overview"))
	    overviewCount++;
    }
    const size_t streamedAuthoritativeCount =
	current->entries.size() - overviewCount;
    const size_t authoritativeCount = authoritative ?
	authoritative->entries.size() : streamedAuthoritativeCount;
    const bool certifiedEmpty = authoritativeStreamDrained &&
	authoritative && authoritative->entries.empty() &&
	stagedSourceStream && stagedSourceStream->hasCoverageBoundsComplete() &&
	stagedSourceStream->getExpectedCount() == 0;
    /* An empty registry can retire the overview only when the completed
     * stream explicitly certifies zero occurrences.  Deferred producers can
     * otherwise finish bookkeeping before a drawable leaf reaches the stream. */
    /* Only the caller that merged the complete authoritative stream can
     * certify reuse.  Matching paths, tiers and transforms can still name
     * different immutable geometry or provider requests after a source edit.
     * Without that certificate, install the detached registry below. */
    const bool streamedComplete = authoritativeStreamDrained &&
	streamedAuthoritativeCount > 0 &&
	(!authoritative || streamedAuthoritativeCount == authoritativeCount);
    if (!streamedComplete && !certifiedEmpty &&
	(!authoritative || authoritative->entries.empty()))
	return 0;
    if (bobol_transaction_fault_requested(
	    BObolTransactionFaultPoint::SOURCE_TERMINAL_PREPARATION))
	throw std::bad_alloc();

    SbBox3f bounds;
    SbBool boundsExact = FALSE;
    SbBox3f streamBounds;
    const bool haveStreamBounds = stagedSourceStream &&
	stagedSourceStream->getCoverageBounds(streamBounds) &&
	!streamBounds.isEmpty();
    /* Producer-certified whole-root coverage survives display-derived bounds
     * and belongs to this terminal publication, not a later setter call. */
    if (haveStreamBounds) {
	bounds = streamBounds;
	boundsExact = stagedSourceStream->hasCoverageBoundsComplete() ? TRUE : FALSE;
    } else if (this->hasExactSourceBounds() && this->getSourceBounds(bounds))
	boundsExact = TRUE;
    else if (detached->getSourceBounds(bounds))
	boundsExact = detached->hasExactSourceBounds();
    else if (streamedComplete && this->getSourceBounds(bounds))
	boundsExact = this->hasExactSourceBounds();
    const std::shared_ptr<BObolCompactOccurrenceStream> nextStaging =
	stagedSourceStream && stagedSourceStream->stagedSourceByteCount() ?
	stagedSourceStream : std::shared_ptr<BObolCompactOccurrenceStream>();
    BObolCompactSourceProfile streamProfile;
    const bool haveStreamProfile = stagedSourceStream &&
	stagedSourceStream->getSourceProfile(streamProfile);
    const size_t streamExpectedCount = stagedSourceStream ?
	stagedSourceStream->getExpectedCount() : 0;
    if ((haveStreamProfile && !streamExpectedCount) ||
	(streamExpectedCount && !this->acceptsCompactStreamCertification(
	    streamExpectedCount, haveStreamProfile ? &streamProfile : nullptr)))
	return 0;
    std::vector<SoNode *> nextChildren;
    nextChildren.reserve(size_t(this->getNumChildren()));
    for (int i = 0; i < this->getNumChildren(); ++i) {
	SoNode *child = this->getChild(i);
	if (source_retains_realized_child(child))
	    nextChildren.push_back(child);
    }
    auto childRemoval = prepare_non_auxiliary_child_removal(this);
    PreparedSourceRealization publication(*this, bounds, boundsExact,
	!this->d->compactSelectedPaths.empty(), this->realizationRoleFlags.getValue());
    if (effects) {
	const std::vector<SoNode *> changedNodes;
	effects->prepare(*this, true, SbString(), nextChildren, changedNodes);
    }
    if (streamedComplete) {
	/* Once the complete source index has been adopted, all leaf coverage is
	 * available for the next retained assembly update.  Retire the temporary
	 * whole-target extent here as well as at presentation time: headless
	 * clients have no assembly callback, and leaving it visible there makes a
	 * completed draw permanently report a structural fallback. */
	std::vector<size_t> retiredOverviewEntries;
	retiredOverviewEntries.reserve(overviewCount);
	for (size_t i = 0; i < current->entries.size(); ++i) {
	    const BObolCompactInstanceEntry &entry = current->entries[i];
	    if ((entry.authoredVisible || entry.visible) &&
		BU_STR_EQUAL(entry.shapeSummary.recordRole.getString(),
		    "lod-overview"))
		retiredOverviewEntries.push_back(i);
	}
	current->hiddenInstances.reserve(current->hiddenInstances.size() +
	    retiredOverviewEntries.size());
	for (size_t i : retiredOverviewEntries) {
	    BObolCompactInstanceEntry &entry = current->entries[i];
	    if (entry.visible)
		current->hiddenInstances.push_back(entry.instance);
	    entry.authoredVisible = FALSE;
	    entry.visible = FALSE;
	    entry.visibilityRevision = compact_next_revision(entry.visibilityRevision);
	    compact_sync_shape_summary_state(entry);
	}
	if (!retiredOverviewEntries.empty()) {
	    this->markCompiledAssemblyDirty();
	    this->markCadBatchDirty(retiredOverviewEntries);
	}
	this->d->compactOverviewState =
	    BObolCompactOccurrenceRegistryState::OverviewState::Retired;
	/*
	 * The live compact registry is now the authoritative detached result.
	 * A source/input/database invalidation which started this realization
	 * may have revoked its request epoch while validated batches were being
	 * merged.  Successful adoption must publish a current epoch again;
	 * otherwise all request-bearing entries remain present but
	 * hasDisplayMeshLodRequests() reports false forever.  Wireframe then has
	 * no shaded fallback source and can never refine past the prefixes which
	 * happened to arrive before this handoff.
	 */
	const SbBool hadCurrentLodContract =
	    this->hasDisplayMeshLodRequests();
	this->d->displayMeshLodContractRevisionValid =
	    current->sourceMeshRequestCount > 0 ? TRUE : FALSE;
	this->d->displayMeshLodContractSourceRevision =
	    this->sourceRevision.getValue();
	this->d->displayMeshLodContractInputsRevision =
	    this->inputsRevision.getValue();
	if (!hadCurrentLodContract &&
	    this->d->displayMeshLodContractRevisionValid)
	    this->markDisplayMeshLodDirty();
	if (getenv("BOBOL_LOD_TRACE_SOURCE_CONTRACT"))
	    bu_log("BObol LoD source contract authoritative adoption path=%s "
		   "entries=%zu requests=%zu restored=%d\n",
		   this->path.getValue().getString(), current->entries.size(),
		   current->sourceMeshRequestCount,
		   (!hadCurrentLodContract &&
		    this->d->displayMeshLodContractRevisionValid) ? 1 : 0);

    } else {
	/*
	 * Camera revision is not source-content identity.  A user commonly moves
	 * the view while this worker replaces a structural frontier with retained
	 * native/PoP-backed occurrences.  Rejecting that valid result strands
	 * depth-capped combination boxes; the active PoP prefix is selected from
	 * the current view independently after adoption.
	 */
	std::unique_ptr<BObolCompactInstanceIndex> next(detached->d->compactIndex);
	detached->d->compactIndex = NULL;
	if (getenv("BOBOL_DRAW_TIMING")) {
	    const bool verbose = getenv("BOBOL_DRAW_TIMING_VERBOSE") != NULL;
	    size_t unresolved = 0;
	    for (const BObolCompactInstanceEntry &entry : next->entries) {
		if (!BU_STR_EQUAL(entry.shapeSummary.geometryKind.getString(),
			"aabb") &&
		    !BU_STR_EQUAL(entry.shapeSummary.geometryKind.getString(),
			"obb"))
		    continue;
		unresolved++;
		if (verbose)
		    bu_log("[obol-timing] deferred terminal proxy: path=%s "
			"mesh-request=%d lod-backed=%d\n",
			entry.semantic.path.getString(),
			entry.sourceMeshRequestValid ? 1 : 0,
			entry.lodBacked ? 1 : 0);
	    }
	    if (unresolved)
		bu_log("[obol-timing] deferred terminal proxies: n=%zu\n",
		    unresolved);
	}
	this->installCompactInstanceIndex(std::move(next), TRUE,
	    detached->d->compactHandleSourceId);
    }
    this->d->compactStagedSourceStream = nextStaging;
    if (streamExpectedCount)
	(void)this->certifyCompactStream(streamExpectedCount,
	    haveStreamProfile ? &streamProfile : nullptr);
    publication.commit();
    if (childRemoval)
	childRemoval->commit();
    if (effects)
	effects->commit(true);
    std::exception_ptr notificationFailure;
    publication.notify(notificationFailure);
    try {
	if (childRemoval)
	    childRemoval->notify();
    } catch (...) {
	if (!notificationFailure)
	    notificationFailure = std::current_exception();
    }
    if (effects)
	effects->notify(notificationFailure);
    if (notificationFailure)
	std::rethrow_exception(notificationFailure);
    if (getenv("BOBOL_DRAW_TIMING") && streamedComplete)
	bu_log("[obol-timing] deferred adoption preserved streamed index: n=%zu overview=%zu\n",
	    authoritativeCount, overviewCount);
    if (certifiedEmpty)
	return 1;
    return authoritativeCount > static_cast<size_t>(INT_MAX) ? INT_MAX :
	static_cast<int>(authoritativeCount);
}

int
SoBRLDatabaseSource::retargetDatabaseSource(const char *sourcePath,
	uint32_t revision)
{
    return this->retargetDatabaseSourceInstance(sourcePath, sourcePath,
	    revision);
}

SbBool
SoBRLDatabaseSource::needsRealization(void) const
{
    return this->stale.getValue() ||
	   this->realizedSourceRevision.getValue() != this->sourceRevision.getValue() ||
	   this->realizedInputsRevision.getValue() != this->inputsRevision.getValue() ||
	   this->realizedViewRevision.getValue() != this->viewRevision.getValue();
}

static int
source_has_view_lod_payload(SoAction *action, SoNode *node)
{
    if (!action || !node)
	return 0;

    /* A compact source is rendered and picked from its occurrence registry.
     * Per-shape payloads may still be present in the view state while the LoD
     * controller transitions to aggregate payloads, but traversing those
     * shapes would discard the compact representation and recreate the large
     * Coin render graph it is intended to replace.  A source-level payload is
     * handled by cad_view_lod_assembly_for_action before this query. */
    if (node->isOfType(SoBRLDatabaseSource::getClassTypeId())) {
	SoBRLDatabaseSource *source =
	    static_cast<SoBRLDatabaseSource *>(node);
	if (source->hasCompactInstanceIndex())
	    return 0;
    }

    if (node->isOfType(SoBRLMeshShape::getClassTypeId())) {
	SoBRLMeshShape *mesh = static_cast<SoBRLMeshShape *>(node);
	return bobol_view_lod_mesh_for_action(action, mesh) ||
	       bobol_view_lod_proxy_for_action(action, mesh);
    }
    if (!node->isOfType(SoGroup::getClassTypeId()))
	return 0;

    SoGroup *group = static_cast<SoGroup *>(node);
    for (int i = 0; i < group->getNumChildren(); i++) {
	if (source_has_view_lod_payload(action, group->getChild(i)))
	    return 1;
    }
    return 0;
}

void
SoBRLDatabaseSource::GLRender(SoGLRenderAction *action)
{
    if (bobol_cad_batch_source_suppressed(this))
	return;
    if (SoBRLCadAssembly *viewCad =
	    cad_view_lod_assembly_for_action(action, this)) {
	viewCad->render(action);
	return;
    }

    if (source_has_view_lod_payload(action, this)) {
	inherited::GLRender(action);
	return;
    }

    if (this->syncCompiledAssembly() && this->d->compiledAssembly) {
	this->d->compiledAssembly->render(action);
	return;
    }

    inherited::GLRender(action);
}

void
SoBRLDatabaseSource::GLRenderBelowPath(SoGLRenderAction *action)
{
    if (bobol_cad_batch_source_suppressed(this))
	return;
    if (SoBRLCadAssembly *viewCad =
	    cad_view_lod_assembly_for_action(action, this)) {
	viewCad->render(action);
	return;
    }

    if (source_has_view_lod_payload(action, this)) {
	inherited::GLRenderBelowPath(action);
	return;
    }

    if (this->syncCompiledAssembly() && this->d->compiledAssembly) {
	this->d->compiledAssembly->render(action);
	return;
    }

    inherited::GLRenderBelowPath(action);
}

void
SoBRLDatabaseSource::callback(SoCallbackAction *action)
{
    /* Non-GL renderers traverse the retained aggregate through its one node. */
    if (this->hasCompactInstanceIndex())
	(void)this->syncCompiledAssembly();
    inherited::callback(action);
}

void
SoBRLDatabaseSource::getBoundingBox(SoGetBoundingBoxAction *action)
{
    if (SoBRLCadAssembly *viewCad =
	    cad_view_lod_assembly_for_action(action, this)) {
	viewCad->getBounds(action);
	return;
    }

    if (this->hasCompactInstanceIndex()) {
	SbBox3f bounds;
	bounds.makeEmpty();
	if (this->visible.getValue()) {
	    for (const BObolCompactInstanceEntry &entry :
		 this->d->compactIndex->entries) {
		if (!entry.visible || !entry.geometry)
		    continue;
		if (entry.geometry->displayPlane) {
		    SoState *state = action->getState();
		    SbMatrix rootToClip = SoModelMatrixElement::get(state);
		    rootToClip.multRight(SoViewVolumeElement::get(state).getMatrix());
		    SbMatrix projected;
		    if (Obol::cadDisplayPlaneTransform(*entry.geometry->displayPlane,
			    entry.localToSource, rootToClip,
			    SoViewportRegionElement::get(state).getViewportSizePixels(),
			    projected)) {
			SbBox3f projectedBounds = Obol::cadPartGeometryBounds(*entry.geometry);
			projectedBounds.transform(projected);
			bounds.extendBy(projectedBounds);
		    }
		    continue;
		}
		bounds.extendBy(database_source_transform_bounds(
		    compact_part_geometry_bounds(entry.geometry),
		    entry.localToSource));
	    }
	}
	if (!bounds.isEmpty()) {
	    action->extendBy(bounds);
	    action->setCenter(bounds.getCenter(), TRUE);
	}
	return;
    }

    inherited::getBoundingBox(action);
}

void
SoBRLDatabaseSource::rayPick(SoRayPickAction *action)
{
    if (SoBRLCadAssembly *viewCad =
	    cad_view_lod_assembly_for_action(action, this)) {
	viewCad->pickRay(action);
	return;
    }

    if (this->hasCompactInstanceIndex() &&
	this->syncCompiledAssembly() && this->d->compiledAssembly) {
	this->d->compiledAssembly->pickRay(action);
	return;
    }

    inherited::rayPick(action);
}

SbBool
SoBRLDatabaseSource::realizeDatabaseWireframe(void)
{
    return this->realizeDatabaseWireframe(NULL);
}
SbBool
SoBRLDatabaseSource::realizeDatabaseWireframe(
    BObolCompactOccurrenceStream *stream)
{
    return this->realizeDatabaseWireframe(stream, nullptr);
}

SbBool
SoBRLDatabaseSource::realizeDatabaseWireframe(
    BObolCompactOccurrenceStream *stream,
    BObolSourceRealizationEffects *effects)
{
    BObolDatabaseSourceRealizationCache cache;
    if (source_uses_evaluated_wire_realization(this))
	return bobol_database_source_realize_wireframe_with_cache(
	    this, &cache, effects);
    return bobol_database_source_realize_wireframe_compact_with_cache(
	this, &cache, stream, effects) > 0 ? TRUE : FALSE;
}

