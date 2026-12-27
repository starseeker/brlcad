/*  M E S H _ L O D _ S U B M I T _ A C T I O N _ P R I V A T E . H
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 */

#ifndef BOBOL_MESH_LOD_SUBMIT_ACTION_PRIVATE_H
#define BOBOL_MESH_LOD_SUBMIT_ACTION_PRIVATE_H

#include "bu/log.h"
#include "bu/hash.h"
#include "bu/str.h"
#include "bu/datetime.h"

#include "BObol/BDatabaseSource.h"
#include "BObol/BLodService.h"
#include "BObol/BMeshLodCache.h"
#include "BObol/BMeshLodSubmitAction.h"
#include "BObol/BMeshShape.h"
#include "BObol/BViewLod.h"

#include "lod_coordinator_private.h"
#include "lod_presentation_private.h"
#include "lod_visual_importance_private.h"

#include "raytrace.h"

#include <Inventor/SbString.h>
#include <Inventor/nodes/SoGroup.h>
#include <Inventor/nodes/SoNode.h>
#include <Obol/cad/CadProjectedProxy.h>

#include <algorithm>
#include <cfloat>
#include <climits>
#include <cmath>
#include <errno.h>
#include <limits>
#include <stdlib.h>
#include <string.h>
#include <unordered_map>



inline SbVec2s
mesh_lod_viewport_size(const struct bvs_view_info &view)
{
    return SbVec2s(
	static_cast<short>(std::min<int>(SHRT_MAX,
	    std::max(1, view.width))),
	static_cast<short>(std::min<int>(SHRT_MAX,
	    std::max(1, view.height))));
}

inline size_t
mesh_lod_saturating_scaled_add(size_t total, uint64_t count, size_t scale)
{
    if (total == SIZE_MAX || !count || !scale)
	return total;
    if (count > static_cast<uint64_t>(SIZE_MAX / scale))
	return SIZE_MAX;
    const size_t bytes = static_cast<size_t>(count) * scale;
    return bytes > SIZE_MAX - total ? SIZE_MAX : total + bytes;
}

inline uint64_t
mesh_lod_saturating_multiply_u64(uint64_t value, uint64_t scale)
{
    return value && scale > UINT64_MAX / value ?
	UINT64_MAX : value * scale;
}

inline bool
mesh_lod_terminal_draw_mode_supported(int drawMode)
{
    return drawMode == BOBOL_LOD_DRAW_WIRE ||
	drawMode == BOBOL_LOD_DRAW_SHADED ||
	drawMode == BOBOL_LOD_DRAW_SHADED_BOTS ||
	drawMode == BOBOL_LOD_DRAW_HIDDEN_LINE;
}

inline SbBool
mesh_lod_request_has_presentation_normals(
    const BObolLodRequest &request, SbBool authoredNormals)
{
    const bool shaded = request.drawMode == BOBOL_LOD_DRAW_SHADED ||
	request.drawMode == BOBOL_LOD_DRAW_SHADED_BOTS ||
	request.drawMode == BOBOL_LOD_DRAW_HIDDEN_LINE;
    if (!shaded || request.normalStyle == BOBOL_LOD_NORMAL_FLAT)
	return FALSE;
    return request.normalStyle == BOBOL_LOD_NORMAL_SMOOTH ?
	TRUE : authoredNormals;
}

inline bool
mesh_lod_resident_progressive_wire_satisfies_mode(
    const BObolCompactLodPlanningSummary &summary, int drawMode)
{
    if (!summary.residentProgressiveGeometry)
	return false;
    /* The compact resident-progressive contract currently describes the
     * authored WireRep only.  When a source-mesh request also exists, that
     * wire cannot satisfy a shaded or hidden-line occurrence by itself; those
     * modes must continue to the provider for their shaded channel.  A source
     * with no provider has no richer route and retains its authored geometry
     * for every supported presentation mode. */
    return !summary.sourceMeshRequestValid ||
	drawMode == BOBOL_LOD_DRAW_WIRE;
}

inline BObolLodCounts
mesh_lod_terminal_admission_counts(uint64_t faceCount,
	uint64_t pointCount, int drawMode)
{
    static constexpr uint64_t triangleCornerCount = 3;
    BObolLodCounts counts;
    const uint64_t cornerCount =
	mesh_lod_saturating_multiply_u64(faceCount, triangleCornerCount);
    counts.faceCount = faceCount;
    counts.pointCount = std::max(pointCount, cornerCount);
    counts.originalPointCount = pointCount;
    if (drawMode == BOBOL_LOD_DRAW_WIRE)
	counts.lineCount = cornerCount;
    if (drawMode == BOBOL_LOD_DRAW_SHADED ||
	drawMode == BOBOL_LOD_DRAW_SHADED_BOTS)
	counts.normalCount = cornerCount;
    if (drawMode == BOBOL_LOD_DRAW_HIDDEN_LINE) {
	counts.normalCount = cornerCount;
	counts.lineCount = cornerCount;
    }
    return counts;
}

inline BObolLodCounts
mesh_lod_box_proxy_counts(int drawMode)
{
    BObolLodCounts counts;
    const bool wire = drawMode == BOBOL_LOD_DRAW_WIRE ||
	drawMode == BOBOL_LOD_DRAW_HIDDEN_LINE;
    const bool shaded = drawMode == BOBOL_LOD_DRAW_SHADED ||
	drawMode == BOBOL_LOD_DRAW_SHADED_BOTS ||
	drawMode == BOBOL_LOD_DRAW_HIDDEN_LINE;
    if (wire) {
	counts.lineCount = Obol::CadAggregateProxyBoxLineCount;
	counts.pointCount = Obol::CadAggregateProxyBoxPositionCount;
    }
    if (shaded) {
	static constexpr uint64_t indexedBoxCornerCount = 8;
	counts.faceCount = Obol::CadAggregateProxyBoxTriangleCount;
	/* The retained box is indexed, unlike the aggregate proxy batch. */
	counts.pointCount += indexedBoxCornerCount;
    }
    return counts;
}

inline bool
mesh_lod_obb_from_binary_corners(BObolLodProxy &proxy,
	const std::array<SbVec3f, 8> &corners)
{
    SbVec3f center(0.0f, 0.0f, 0.0f);
    SbBox3f bounds;
    bounds.makeEmpty();
    for (const SbVec3f &corner : corners) {
	if (!std::isfinite(corner[0]) || !std::isfinite(corner[1]) ||
	    !std::isfinite(corner[2]))
	    return false;
	center += corner;
	bounds.extendBy(corner);
    }
    center /= static_cast<float>(corners.size());

    SbVec3f axes[3] = {
	corners[1] - corners[0],
	corners[2] - corners[0],
	corners[4] - corners[0]
    };
    SbVec3f halfExtents(
	axes[0].length() * 0.5f,
	axes[1].length() * 0.5f,
	axes[2].length() * 0.5f);
    if (halfExtents[0] <= 0.0f && halfExtents[1] <= 0.0f &&
	halfExtents[2] <= 0.0f)
	return false;
    const SbVec3f defaults[3] = {
	SbVec3f(1.0f, 0.0f, 0.0f),
	SbVec3f(0.0f, 1.0f, 0.0f),
	SbVec3f(0.0f, 0.0f, 1.0f)
    };
    for (size_t axis = 0; axis < 3; ++axis) {
	if (axes[axis].length() > 0.0f)
	    axes[axis].normalize();
	else
	    axes[axis] = defaults[axis];
    }

    proxy.clear();
    proxy.kind = BOBOL_LOD_PROXY_OBB;
    proxy.center = center;
    proxy.axisX = axes[0];
    proxy.axisY = axes[1];
    proxy.axisZ = axes[2];
    proxy.halfExtents = halfExtents;
    proxy.bounds = bounds;
    return proxy.isValid() != FALSE;
}

inline bool
mesh_lod_terminal_proxy_from_summary(BObolLodProxy &proxy,
	const BObolCompactLodPlanningSummary &summary)
{
    if (summary.presentationCornersValid &&
	mesh_lod_obb_from_binary_corners(proxy, summary.presentationCorners))
	return true;
    if (summary.presentationLocalBounds.isEmpty())
	return false;

    std::array<SbVec3f, 8> corners;
    const SbVec3f minimum = summary.presentationLocalBounds.getMin();
    const SbVec3f maximum = summary.presentationLocalBounds.getMax();
    for (size_t corner = 0; corner < corners.size(); ++corner)
	corners[corner].setValue(
	    (corner & 1u) ? maximum[0] : minimum[0],
	    (corner & 2u) ? maximum[1] : minimum[1],
	    (corner & 4u) ? maximum[2] : minimum[2]);
    return mesh_lod_obb_from_binary_corners(proxy, corners);
}

inline bool
mesh_lod_current_terminal_proxy(
	const BObolViewLodState::CadPayload *payload,
	const BObolLodRequest &request)
{
    return payload && payload->resultKind == BOBOL_LOD_RESULT_PROXY &&
	payload->proxy.kind == BOBOL_LOD_PROXY_OBB &&
	payload->databaseRevision == request.databaseRevision.value() &&
	payload->sourceRevision == request.sourceRevision.value() &&
	payload->sourceContentHash == request.sourceContentHash &&
	payload->viewRevision == request.viewRevision.value() &&
	payload->policyRevision == request.policyRevision.value() &&
	payload->drawMode == request.drawMode;
}

inline bool
mesh_lod_make_terminal_request(BObolLodRequest &terminalRequest,
    const BObolLodRequest &displayRequest,
    const BObolCompactLodInstanceSummary &identity)
{
    BObolSourceMeshRequest sourceRequest;
    sourceRequest.path = identity.path;
    sourceRequest.sourceName = identity.sourceName;
    sourceRequest.sourceType = "bot";
    sourceRequest.meshAssetPath = identity.meshAssetPath;
    sourceRequest.meshAssetName = identity.meshAssetName;
    sourceRequest.bounds = identity.localBounds;
    sourceRequest.meshAssetBounds = identity.meshAssetBounds;
    sourceRequest.meshAssetContentHash = identity.sourceContentHash;
    sourceRequest.faceCount = identity.sourceFaceCount;
    sourceRequest.pointCount = identity.sourcePointCount;
    if (!bobol_lod_rt_source_full_detail_request_from_source_mesh_request(
	    terminalRequest, sourceRequest, &displayRequest))
	return false;
    terminalRequest.addProviderParam(
	BOBOL_LOD_PREPARED_CAD_ONLY_PARAM, "1");
    terminalRequest.coalesceAssetProducer = TRUE;
    return true;
}

struct MeshLodBrepVariantDemand {
    uint64_t contentHash = 0;
    double absTol = 0.0;
    double relTol = 0.0;
    double normTol = 0.0;
    size_t estimatedWorkingSetBytes = 0;
    unsigned int band = 0;
    SbBool generate = FALSE;
    SbBool memoryLimited = FALSE;
};

inline uint64_t
mesh_lod_brep_variant_hash(uint64_t canonicalHash, unsigned int band)
{
    if (!canonicalHash || !band)
	return canonicalHash;
    struct bu_data_hash_state *state = bu_data_hash_create();
    static const char contract[] = "BObol-BREP-tessellation-band-v1";
    bu_data_hash_update(state, contract, sizeof(contract));
    bu_data_hash_update(state, BOBOL_MESH_LOD_PROVIDER_VERSION,
	strlen(BOBOL_MESH_LOD_PROVIDER_VERSION));
    bu_data_hash_update(state, &canonicalHash, sizeof(canonicalHash));
    bu_data_hash_update(state, &band, sizeof(band));
    uint64_t hash = bu_data_hash_val(state);
    bu_data_hash_destroy(state);
    return hash ? hash : 1;
}

inline size_t
mesh_lod_brep_variant_working_set(uint64_t canonicalFaces,
	unsigned int band)
{
    /* Halving a surface tolerance can grow a two-dimensional tessellation by
     * four.  Include detached face-set arrays, corner normals, PoP build
     * scratch, and one immutable publication.  This is deliberately
     * conservative: admission serializes a large refinement before the
     * tessellator can exhaust the host. */
    uint64_t faces = std::max<uint64_t>(1, canonicalFaces);
    for (unsigned int i = 0; i < band; ++i) {
	if (faces > UINT64_MAX / 4)
	    return SIZE_MAX;
	faces *= 4;
    }
    return mesh_lod_saturating_scaled_add(
	64ULL * 1024ULL * 1024ULL, faces, 512);
}

inline MeshLodBrepVariantDemand
mesh_lod_brep_variant_demand(
    const BObolCompactLodPlanningSummary &sourceSummary,
    const BObolLodRequest &projectedRequest,
    const BObolViewLodState::CadPayload *activePayload,
    const BObolLodService *service, SbBool allowGeneration)
{
    MeshLodBrepVariantDemand demand;
    demand.contentHash = sourceSummary.sourceContentHash;
    demand.absTol = sourceSummary.meshAssetTessellationAbsTol;
    demand.relTol = sourceSummary.meshAssetTessellationRelTol;
    demand.normTol = sourceSummary.meshAssetTessellationNormTol;
    const bool validTolerances =
	std::isfinite(demand.absTol) && demand.absTol >= 0.0 &&
	std::isfinite(demand.relTol) && demand.relTol >= 0.0 &&
	std::isfinite(demand.normTol) && demand.normTol >= 0.0 &&
	(demand.absTol > 0.0 || demand.relTol > 0.0 ||
	 demand.normTol > 0.0);
    const bool brep = sourceSummary.brepSource &&
	demand.contentHash && validTolerances;
    if (!brep)
	return demand;

    /* Source tessellation is the reusable canonical representation.  It is
     * intentionally sized to remain pixel-faithful through a normal
     * full-window view; only close-ups beyond that reference generate a new
     * immutable band.  Powers of two prevent smooth wheel zoom from creating
     * a continuum of cache variants. */
    static const double canonicalPixelDiameter = 1024.0;
    const double targetError = std::max(0.125,
	static_cast<double>(projectedRequest.targetPixelError));
    const double ratio = static_cast<double>(
	projectedRequest.projectedPixelDiameter) /
	(canonicalPixelDiameter * targetError);
    unsigned int wantedBand = ratio > 1.0 ?
	static_cast<unsigned int>(std::ceil(std::log2(ratio))) : 0;
    wantedBand = std::min<unsigned int>(wantedBand, 15);

    if (!allowGeneration) {
	/* Interaction never launches a finer BREP refinement band when a
	 * representation is already presented.  A cold band-0 B-Rep with no
	 * active payload still needs its canonical tessellation on cache miss. */
	if (activePayload && activePayload->sourceContentHash) {
	    demand.contentHash = activePayload->sourceContentHash;
	    return demand;
	}
	demand.estimatedWorkingSetBytes =
	    mesh_lod_brep_variant_working_set(
		sourceSummary.sourceFaceCount, 0);
	demand.generate = TRUE;
	return demand;
    }

    unsigned int admittedBand = wantedBand;
    const size_t workingLimit = service ? service->getWorkingSetLimit() :
	SIZE_MAX;
    const size_t generationLimit = workingLimit == SIZE_MAX ? SIZE_MAX :
	workingLimit - workingLimit / 4;
    while (admittedBand > 0 &&
	mesh_lod_brep_variant_working_set(
	    sourceSummary.sourceFaceCount, admittedBand) > generationLimit)
	--admittedBand;
    demand.memoryLimited = admittedBand < wantedBand ? TRUE : FALSE;
    demand.band = admittedBand;
    demand.contentHash = mesh_lod_brep_variant_hash(
	sourceSummary.sourceContentHash, admittedBand);
    const double scale = std::ldexp(1.0, -static_cast<int>(admittedBand));
    demand.absTol = demand.absTol > 0.0 ? demand.absTol * scale : 0.0;
    demand.relTol *= scale;
    demand.normTol = demand.normTol > 0.0 ? demand.normTol * scale : 0.0;
    demand.estimatedWorkingSetBytes =
	mesh_lod_brep_variant_working_set(
	    sourceSummary.sourceFaceCount, admittedBand);
    /* Allow on-demand generation for both finer close-up bands and cold
     * canonical (band 0) B-Rep contracts that have not yet been cached. */
    demand.generate = (admittedBand > 0 || !activePayload) ? TRUE : FALSE;
    return demand;
}

/*
 * A retained/warm task does not build PoP topology.  It reads one cumulative
 * cache prefix, converts it to an immutable float/index generation, and
 * prepares the requested renderer channels.  Reserve that bounded population
 * instead of charging the cold full-source topology estimate.
 *
 * The coefficients include the cache's double/int prefix, its immutable Obol
 * conversion, the renderer snapshot, vector growth, and a fixed transaction /
 * allocator allowance.  Authored corner normals are intentionally expensive:
 * converting them to Obol's indexed position/normal contract may split every
 * triangle corner.  Wire geometry expands every triangle to three segments.
 */
inline size_t
mesh_lod_resident_working_set_estimate(uint64_t pointCount,
	uint64_t faceCount, SbBool hasNormals, int drawMode)
{
    size_t estimate = 8ULL * 1024ULL * 1024ULL;
    estimate = mesh_lod_saturating_scaled_add(estimate, pointCount, 64);
    size_t faceBytes = 48;
    if (hasNormals)
	faceBytes += 320;
    if (drawMode == BOBOL_LOD_DRAW_WIRE ||
	drawMode == BOBOL_LOD_DRAW_HIDDEN_LINE)
	faceBytes += 84;
    return mesh_lod_saturating_scaled_add(estimate, faceCount, faceBytes);
}

inline size_t
mesh_lod_resident_task_estimate(
    const BObolLodProgressiveMeshPtr &mesh, int targetCut,
    const std::vector<uint32_t> &requiredChunks, SbBool hasNormals,
    int drawMode)
{
    if (!mesh || targetCut < mesh->minimumCut())
	return 0;
    targetCut = std::min(targetCut, mesh->maximumCut());
    BObolLodCounts chunkCounts;
    if (!requiredChunks.empty() &&
	mesh->hierarchyCountsForChunksAtCut(requiredChunks, targetCut,
	    hasNormals, &chunkCounts)) {
	return mesh_lod_resident_working_set_estimate(
	    chunkCounts.pointCount, chunkCounts.faceCount, hasNormals,
	    drawMode);
    }
    return mesh_lod_resident_working_set_estimate(
	mesh->hierarchyPointCountAtCut(targetCut),
	mesh->hierarchyFaceCountAtCut(targetCut), hasNormals, drawMode);
}

inline int
mesh_lod_resident_task_cut_limit(
    const BObolLodProgressiveMeshPtr &mesh, int targetCut,
    const std::vector<uint32_t> &requiredChunks, SbBool hasNormals,
    int drawMode, size_t workingSetLimit)
{
    if (!mesh || targetCut < mesh->minimumCut() ||
	workingSetLimit == SIZE_MAX)
	return targetCut;
    const int maximumCut = std::min(targetCut, mesh->maximumCut());
    for (int cut = maximumCut; cut >= mesh->minimumCut(); --cut) {
	if (mesh_lod_resident_task_estimate(mesh, cut, requiredChunks,
		hasNormals, drawMode) <= workingSetLimit)
	    return cut;
    }
    return mesh->minimumCut() - 1;
}

inline size_t
mesh_lod_warm_source_task_estimate(
    const BObolCompactLodProviderSummary &sourceRequest,
    const BObolLodRequest &request)
{
    if (!sourceRequest.lodAvailable ||
	sourceRequest.lodActiveCut < 0 ||
	!sourceRequest.lodFaceCount || !sourceRequest.lodPointCount)
	return 0;

    /*
     * The foreground source loaded this cache cut for the same view.  If the
     * request asks beyond it and there is not yet a retained hierarchy, the
     * target population is unknown; fall back to the cold-safe source-count
     * estimator.  Once the first generation is retained, exact hierarchy
     * counts drive every subsequent reservation.
     */
    if (request.requestedCut > sourceRequest.lodActiveCut)
	return 0;
    return mesh_lod_resident_working_set_estimate(
	sourceRequest.lodPointCount, sourceRequest.lodFaceCount,
	mesh_lod_request_has_presentation_normals(request,
	    sourceRequest.lodHasNormals ? TRUE : FALSE), request.drawMode);
}



void
mesh_lod_merge_cold_preview_candidate(
    std::vector<BObolLodColdPreviewPolicy::Candidate> &candidates,
    std::unordered_map<uint64_t, size_t> &assetCandidates,
    const BObolLodColdPreviewPolicy::Candidate &candidate);
bool
mesh_lod_cold_preview_candidate_eligible(
    const BObolLodColdPreviewPolicy::Candidate &candidate);
bool
mesh_lod_cold_preview_source(const BObolCompactLodPlanningSummary &summary);
SbBool
mesh_lod_can_draw_request(
    const BObolLodProgressiveMeshPtr &progressiveMesh,
    const BObolLodRequest &request, int cut);
BObolLodCounts
mesh_lod_request_counts(
    const BObolLodProgressiveMeshPtr &progressiveMesh,
    const BObolLodRequest &request, int cut, SbBool hasNormals,
    bool hierarchy);
int
mesh_lod_bounded_resident_prefetch_cut(
    const BObolLodProgressiveMeshPtr &progressiveMesh,
    const std::vector<uint32_t> &chunkIds, int requestedCut,
    SbBool hasNormals, int drawMode, BObolLodService *service,
    SbBool transitionLimited);
int
mesh_lod_visible_first_delivery_cut(
    const BObolLodProgressiveMeshPtr &progressiveMesh,
    const std::vector<uint32_t> &chunkIds, int currentPresentationCut,
    int admittedPresentationCut, int desiredResidentCut, SbBool hasNormals,
    int drawMode);
SbBool
mesh_lod_mesh_payload_has_same_source(
	const BObolViewLodState::MeshPayload *payload,
	const BObolLodRequest &request);
void
mesh_lod_retarget_mesh_demand_if_changed(
    BObolViewLodState *state,
    const BObolViewLodState::MeshPayload *payload,
    const BObolLodRequest &request);
int
mesh_lod_available_mesh_retarget_cut(
	const BObolViewLodState::MeshPayload *payload,
	const BObolLodRequest &request,
	SbBool incrementalRefinement);


SbBool
mesh_lod_request_has_empty_spatial_demand(
    const BObolLodProgressiveMeshPtr &progressiveMesh,
    const BObolLodRequest &request);
SbBool
mesh_lod_can_draw_chunks(
    const BObolLodProgressiveMeshPtr &progressiveMesh,
    const std::vector<uint32_t> &chunkIds, int cut);
int
mesh_lod_next_population_cut(
    const BObolLodProgressiveMeshPtr &progressiveMesh,
    const std::vector<uint32_t> &chunkIds, int activeCut, int preferredCut);

#endif /* BOBOL_MESH_LOD_SUBMIT_ACTION_PRIVATE_H */

// Local Variables:
// tab-width: 8
// mode: C++
// c-basic-offset: 4
// indent-tabs-mode: t
// c-file-style: "stroustrup"
// End:
// ex: shiftwidth=4 tabstop=8
