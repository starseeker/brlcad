/*      V I E W _ C O N T R O L L E R _ L O D _ S U B M I T . C P P
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 */

/** @file view_controller_lod_submit.cpp
 *
 * LoD demand planning, request submission, and result application for
 * BObolViewController.
 */

#include "common.h"

#include "bu/assert.h"
#include "bu/log.h"
#include "bu/str.h"
#include "bu/datetime.h"

#include "bv.h"
#include "BObol/BDatabaseSource.h"
#include "BObol/BEditPreview.h"
#include "BObol/BHUDLabelOverlay.h"
#include "BObol/BLineLayerOverlay.h"
#include "BObol/BLodService.h"
#include "BObol/BLodUpdateAction.h"
#include "BObol/BMeshLodSubmitAction.h"
#include "BObol/BPickDetail.h"
#include "BObol/BSceneController.h"
#include "BObol/BViewAttachment.h"
#include "BObol/BViewController.h"
#include "BObol/BViewLod.h"
#include "BObol/BViewStore.h"
#include "cad_assembly_private.h"
#include "lod_coordinator_private.h"
#include "lod_control_private.h"
#include "lod_result_authentication_private.h"
#include "retained_allocation_private.h"
#include "view_controller_private.h"
#include "raytrace.h"
#include "rt/view.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <cstdint>
#include <limits>
#include <memory>
#include <mutex>
#include <queue>
#include <string>
#include <string.h>
#include <type_traits>
#include <unordered_map>
#include <utility>
#include <vector>

#include <Inventor/SbName.h>
#include <Inventor/SbPlane.h>
#include <Inventor/SoDB.h>
#include <Inventor/nodes/SoCamera.h>
#include <Inventor/nodes/SoClipPlane.h>
#include <Inventor/nodes/SoDepthBuffer.h>
#include <Inventor/nodes/SoDirectionalLight.h>
#include <Inventor/nodes/SoEnvironment.h>
#include <Inventor/nodes/SoGroup.h>
#include <Inventor/nodes/SoLight.h>
#include <Inventor/nodes/SoLightModel.h>
#include <Inventor/nodes/SoOrthographicCamera.h>
#include <Inventor/nodes/SoPointLight.h>
#include <Inventor/nodes/SoSpotLight.h>
#include <Inventor/nodes/SoPerspectiveCamera.h>
#include <Inventor/nodes/SoSeparator.h>



/* A normal live PoP preview is built only after global classification.  For a
 * sole source it therefore has complete object coverage and may replace the
 * structural overview before persistence finishes.  This is deliberately not
 * permission for the serialized spatial bootstrap: its seed page is local
 * cache work only and must remain behind structural coverage. */
static bool
controller_lod_global_preview_requested(size_t sourceMeshRequests)
{
    return sourceMeshRequests == 1;
}


static uint64_t
controller_lod_chunk_set_hash(const std::vector<uint32_t> &chunks)
{
    if (chunks.empty())
	return 0;
    uint64_t hash = UINT64_C(1469598103934665603);
    for (uint32_t chunk : chunks) {
	for (unsigned int byte = 0; byte < 4; ++byte) {
	    hash ^= static_cast<uint8_t>((chunk >> (byte * 8)) & 0xffu);
	    hash *= UINT64_C(1099511628211);
	}
    }
    return hash;
}

static bool
controller_lod_payload_can_draw_request(
    const BObolViewLodState::CadPayload *payload,
    const BObolLodRequest &request, int cut)
{
    if (!payload || !payload->progressiveMesh || cut < 0)
	return false;
    if (request.requiredChunks.empty() &&
	payload->progressiveMesh->hasSpatialClusters())
	return true;
    return request.requiredChunks.empty() ?
	payload->progressiveMesh->canDrawCut(cut) != FALSE :
	payload->progressiveMesh->canDrawChunksAtCut(
	    request.requiredChunks, cut) != FALSE;
}

static void
controller_lod_capture_result_sample_before(
    BObolLodPublicationTelemetryRecord::ResultSample &sample,
    const BObolLodResult &result,
    const BObolViewLodState::CadPayload *payload)
{
    sample.sourceRoutingId = result.request.sourceRoutingId.value();
    sample.sourceEntryIndex = result.request.sourceEntryIndex;
    sample.submissionReason = result.request.submissionReason;
    sample.drawMode = result.request.drawMode;
    sample.normalStyle = result.request.normalStyle;
    sample.requestCut = result.request.requestedCut;
    sample.resolvedCut = result.resolvedCut;
    sample.incomingActiveCut = result.geometry.activeCut;
    sample.incomingResidentCut = result.residentCut;
    sample.incomingPresentationAdmissionCut =
	result.presentationAdmissionCut;
    sample.requestChunkCount = result.request.requiredChunks.size();
    sample.requestChunkHash = controller_lod_chunk_set_hash(
	result.request.requiredChunks);
    sample.incomingLayerCount = result.presentationLayers.size();
    sample.incomingMeshRevision = result.progressiveMesh ?
	result.progressiveMesh->revision() : 0;
    sample.incomingPreparedRevision = result.preparedCadGeometryRevision;
    sample.incomingPreparedGeometry =
	result.preparedCadGeometry.get() != NULL;
    sample.incomingFaceCount = result.counts.faceCount;
    sample.incomingPointCount = result.counts.pointCount;
    sample.incomingTerminal = result.terminal != FALSE;
    sample.incomingMemoryLimited = result.memoryLimited != FALSE;
    sample.residentBefore = payload != NULL;
    if (!payload)
	return;

    sample.beforeActiveCut = payload->activeCut;
    sample.beforeResidentCut = payload->residentCut;
    sample.beforeRequestedCut = payload->requestedCut;
    sample.beforeAllocatedCut = payload->allocatedCut;
    sample.beforeNormalStyle = payload->normalStyle;
    sample.beforeRequiredChunkCount = payload->requiredChunks.size();
    sample.beforeRequiredChunkHash = controller_lod_chunk_set_hash(
	payload->requiredChunks);
    sample.beforePresentedChunkCount = payload->presentedChunks.size();
    sample.beforePresentedChunkHash = controller_lod_chunk_set_hash(
	payload->presentedChunks);
    sample.beforeLayerCount = payload->presentationLayers.size();
    sample.beforeMeshRevision = payload->progressiveMesh ?
	payload->progressiveMesh->revision() : 0;
    sample.beforePreparedRevision = payload->preparedCadGeometryRevision;
    sample.beforePreparedGeometry =
	payload->preparedCadGeometry.get() != NULL;
    sample.beforeFaceCount = payload->counts.faceCount;
    sample.beforePointCount = payload->counts.pointCount;
    sample.beforeNormalPresentationMatches =
	payload->normalPresentationMatches(result.request.normalStyle,
	    result.request.normalCreaseAngle) != FALSE;
    sample.beforeRequestedCutDrawable =
	controller_lod_payload_can_draw_request(
	    payload, result.request, payload->requestedCut);
    sample.beforeAllocatedCutDrawable =
	controller_lod_payload_can_draw_request(
	    payload, result.request, payload->allocatedCut);
    sample.sameProgressiveAsset = result.progressiveMesh &&
	payload->progressiveMesh == result.progressiveMesh;
}

static void
controller_lod_capture_result_sample_after(
    BObolLodPublicationTelemetryRecord::ResultSample &sample,
    const BObolLodResult &result,
    const BObolViewLodState::CadPayload *payload)
{
    sample.residentAfter = payload != NULL;
    if (payload) {
	sample.afterActiveCut = payload->activeCut;
	sample.afterResidentCut = payload->residentCut;
	sample.afterRequestedCut = payload->requestedCut;
	sample.afterAllocatedCut = payload->allocatedCut;
	sample.afterNormalStyle = payload->normalStyle;
	sample.afterRequiredChunkCount = payload->requiredChunks.size();
	sample.afterRequiredChunkHash = controller_lod_chunk_set_hash(
	    payload->requiredChunks);
	sample.afterPresentedChunkCount = payload->presentedChunks.size();
	sample.afterPresentedChunkHash = controller_lod_chunk_set_hash(
	    payload->presentedChunks);
	sample.afterLayerCount = payload->presentationLayers.size();
	sample.afterMeshRevision = payload->progressiveMesh ?
	    payload->progressiveMesh->revision() : 0;
	sample.afterPreparedRevision = payload->preparedCadGeometryRevision;
	sample.afterPreparedGeometry =
	    payload->preparedCadGeometry.get() != NULL;
	sample.afterFaceCount = payload->counts.faceCount;
	sample.afterPointCount = payload->counts.pointCount;
	sample.afterNormalPresentationMatches =
	    payload->normalPresentationMatches(result.request.normalStyle,
		result.request.normalCreaseAngle) != FALSE;
	sample.afterRequestedCutDrawable =
	    controller_lod_payload_can_draw_request(
		payload, result.request, payload->requestedCut);
	sample.afterAllocatedCutDrawable =
	    controller_lod_payload_can_draw_request(
		payload, result.request, payload->allocatedCut);
    }

    sample.semanticStateChanged =
	sample.residentBefore != sample.residentAfter ||
	sample.beforeActiveCut != sample.afterActiveCut ||
	sample.beforeResidentCut != sample.afterResidentCut ||
	sample.beforeRequestedCut != sample.afterRequestedCut ||
	sample.beforeAllocatedCut != sample.afterAllocatedCut ||
	sample.beforeNormalStyle != sample.afterNormalStyle ||
	sample.beforeRequiredChunkCount != sample.afterRequiredChunkCount ||
	sample.beforeRequiredChunkHash != sample.afterRequiredChunkHash ||
	sample.beforePresentedChunkCount != sample.afterPresentedChunkCount ||
	sample.beforePresentedChunkHash != sample.afterPresentedChunkHash ||
	sample.beforeLayerCount != sample.afterLayerCount ||
	sample.beforeMeshRevision != sample.afterMeshRevision ||
	sample.beforePreparedRevision != sample.afterPreparedRevision ||
	sample.beforePreparedGeometry != sample.afterPreparedGeometry ||
	sample.beforeFaceCount != sample.afterFaceCount ||
	sample.beforePointCount != sample.afterPointCount ||
	sample.beforeNormalPresentationMatches !=
	    sample.afterNormalPresentationMatches ||
	sample.beforeRequestedCutDrawable !=
	    sample.afterRequestedCutDrawable ||
	sample.beforeAllocatedCutDrawable !=
	    sample.afterAllocatedCutDrawable;
}

/* Decide only whether a complete scene may begin bounded mesh admission in
 * parallel with structural coverage.  Every source-backed mesh participates
 * in one aggregate profile so many individually small roots cannot bypass the
 * large-scene path.  This does not authorize a full-detail cut or reserve any
 * memory/render budget. */
bool
controller_lod_mesh_first_scene_safe(
    const std::vector<SoBRLDatabaseSource *> &sources)
{
    uint64_t occurrenceCount = 0;
    uint64_t uniqueAssetCount = 0;
    uint64_t encodedSourceBytes = 0;
    uint64_t largestAssetBytes = 0;
    uint64_t meshRequestCount = 0;
    bool haveMeshSource = false;

    for (SoBRLDatabaseSource *source : sources) {
	if (!source)
	    continue;
	const size_t requests = source->getDisplayMeshLodRequestCount();
	if (!requests)
	    continue;
	BObolCompactSourceProfile profile;
	if (!source->getCompactSourceProfile(profile) || !profile.valid)
	    return false;
	haveMeshSource = true;
	occurrenceCount = controller_lod_saturating_add_u64(
	    occurrenceCount, profile.occurrenceCount);
	uniqueAssetCount = controller_lod_saturating_add_u64(
	    uniqueAssetCount, profile.uniqueAssetCount);
	encodedSourceBytes = controller_lod_saturating_add_u64(
	    encodedSourceBytes, profile.encodedSourceBytes);
	largestAssetBytes = std::max(
	    largestAssetBytes, profile.largestAssetBytes);
	meshRequestCount = controller_lod_saturating_add_u64(
	    meshRequestCount, static_cast<uint64_t>(requests));
    }
    return haveMeshSource &&
	BObolLodSourceProfilePolicy::safeMeshFirstPreview(
	    true, occurrenceCount, uniqueAssetCount, encodedSourceBytes,
	    largestAssetBytes, meshRequestCount);
}

bool
controller_lod_adaptive_point_aggregation_allowed(
    const BObolViewController *controller,
    bool staticQualityCapacityRejected)
{
    return BObolLodAdmissionPlanner::adaptivePointAggregationAllowed(
	controller_lod_mesh_first_scene_safe(
	    controller_render_database_source_roots(controller)),
	staticQualityCapacityRejected);
}

/* Large-scene traces can execute thousands of bounded discovery passes before
 * reaching the camera epoch under investigation.  Let a diagnostic opt in to
 * a minimum view revision without changing the ordinary boolean trace knobs.
 * An absent or malformed threshold preserves their historical behavior. */
bool
controller_lod_trace_enabled(const char *name, uint64_t viewRevision)
{
    if (!name || !getenv(name))
	return false;
    const char *minimum = getenv("BOBOL_LOD_TRACE_MIN_VIEW_REVISION");
    if (!minimum || !minimum[0])
	return true;
    char *end = NULL;
    const unsigned long long parsed = strtoull(minimum, &end, 10);
    if (end == minimum || (end && end[0]))
	return true;
    return viewRevision >= static_cast<uint64_t>(parsed);
}
static double
controller_lod_visual_footprint(
    const BObolViewLodState::CadPayload *payload)
{
    if (!payload)
	return 0.0;
    return std::max(
	std::sqrt(std::max(0.0,
	    static_cast<double>(payload->projectedPixelArea))),
	std::max(
	    static_cast<double>(payload->projectedPixelPerimeter) * 0.25,
	    static_cast<double>(payload->projectedPixelDiameter) * 0.25));
}
static double
controller_lod_projected_error(
    const BObolViewLodState::CadPayload *payload, int cut)
{
    if (!payload || cut < 0 ||
	!std::isfinite(payload->projectedPixelDiameter) ||
	payload->projectedPixelDiameter <= 0.0f)
	return std::numeric_limits<double>::infinity();
    const double target = std::max(
	static_cast<double>(std::numeric_limits<float>::min()),
	static_cast<double>(payload->targetPixelError));
    if (!payload->progressiveMesh)
	return std::numeric_limits<double>::infinity();
    return payload->progressiveMesh->projectedErrorAtCut(
	cut, payload->projectedPixelDiameter) / target;
}

static int
controller_lod_log_bucket(double value)
{
    if (!std::isfinite(value))
	return 15;
    if (value <= 1.0)
	return 0;
    return std::max(0, std::min(15,
	static_cast<int>(std::floor(std::log2(value))) + 1));
}


void
controller_lod_effective_population_cost(
    const BObolViewLodState *viewState, size_t &activeCost,
    size_t &minimumCost)
{
    activeCost = 0;
    minimumCost = 0;
    if (!viewState)
	return;

    /* CadPayload mutation maintains exact occurrence costs incrementally.
     * Reprojecting every retained spatial hierarchy merely to initialize a
     * new budget pass made an otherwise O(1) subpath draw pause for more than
     * 100 ms at 50k leaves, and source aliases could revisit the same retained
     * table.  A new camera epoch deliberately begins with the preceding
     * presentation as its continuity seed; the bounded demand census updates
     * each occurrence to the new visible page set afterward. */
    activeCost = viewState->activeRenderCost();
    minimumCost = viewState->minimumActiveRenderCost();

    /* The retained counters describe occurrence meshes, while the renderer
     * may have replaced many subpixel occurrences with one aggregate point
     * channel.  Prefer its last exact completed-frame CAD work record without
     * losing any non-CAD contribution.  This is a proven presentation cost,
     * not a prediction; live frame deadlines and later census results remain
     * authoritative if the new view costs more. */
    size_t presentedCadCost = 0;
    size_t presentedSubpixelOccurrences = 0;
    size_t presentedStructuralBoxes = 0;
    const SbBool haveCoverageClassification =
	viewState->lastCadPresentationOccurrenceCoverage(
	    presentedSubpixelOccurrences, presentedStructuralBoxes);
    if (viewState->lastCadPresentationFrameExact() &&
	haveCoverageClassification &&
	viewState->lastCadPresentedRenderCost(presentedCadCost)) {
	const size_t retainedCadCost = viewState->activeCadRenderCost();
	const size_t retainedCadMinimum =
	    viewState->minimumActiveCadRenderCost();
	const size_t nonCadCost = activeCost >= retainedCadCost ?
	    activeCost - retainedCadCost : 0;
	const size_t nonCadMinimum = minimumCost >= retainedCadMinimum ?
	    minimumCost - retainedCadMinimum : 0;
	activeCost = presentedCadCost > SIZE_MAX - nonCadCost ?
	    SIZE_MAX : nonCadCost + presentedCadCost;
	/* The exact presentation can contain structural boxes which have not yet
	 * acquired a mesh, and can omit retained meshes replaced by the aggregate
	 * point channel.  Neither retained counter is therefore a valid lower
	 * bound for this frame.  The completed work is a conservative temporary
	 * floor until the next allocation replaces a box or changes a mesh cut. */
	const size_t effectiveCadMinimum =
	    std::min(retainedCadMinimum, presentedCadCost);
	minimumCost = effectiveCadMinimum > SIZE_MAX - nonCadMinimum ?
	    SIZE_MAX : nonCadMinimum + effectiveCadMinimum;
    }
}

/* Resolve retained payload metadata through the compact index captured when
 * its request was submitted.  A matching population epoch authenticates the
 * cheap position directly.  After registry replacement the occurrence string
 * remains authoritative, so fall back to its keyed lookup rather than letting
 * a recycled position affect visibility or quality allocation. */
static bool
controller_lod_planning_summary(SoBRLDatabaseSource *source,
	const BObolViewLodState::CadPayload *payload,
	BObolCompactLodPlanningSummary &summary, size_t *entryIndex = NULL)
{
    summary = BObolCompactLodPlanningSummary();
    if (entryIndex)
	*entryIndex = 0;
    if (!source || !payload ||
	payload->sourceInstanceKey.getLength() == 0)
	return false;

    size_t index = static_cast<size_t>(payload->sourceEntryIndex);
    if (payload->sourceEntryIndex != UINT32_MAX &&
	payload->sourcePopulationEpoch ==
	    source->getCompactPopulationEpoch() &&
	index <= static_cast<size_t>(std::numeric_limits<int>::max()) &&
	source->getCompactLodPlanningSummary(static_cast<int>(index), summary) &&
	summary.valid) {
	if (entryIndex)
	    *entryIndex = index;
	return true;
    }

    if (!source->getCompactInstanceIndex(
	    payload->sourceInstanceKey.getString(), index) ||
	index > static_cast<size_t>(std::numeric_limits<int>::max()) ||
	!source->getCompactLodPlanningSummary(static_cast<int>(index), summary) ||
	!summary.valid)
	return false;
    if (entryIndex)
	*entryIndex = index;
    return true;
}

/* Build the large-scene retained frontier without projecting or sorting every
 * occurrence on the GUI thread.  requestedCut is the last exact projected
 * demand recorded for the payload; requested-active is therefore a
 * conservative logarithmic screen-error estimate.  A fixed bucket table
 * makes construction O(frontier) while ensuring severe quality deficits and
 * explicit user emphasis are visited before cheap, already-smooth details.
 * The bounded submit action recomputes exact projection for each consumed
 * wave, so this retained estimate is only an ordering seed. */
static void
controller_prioritize_lod_frontier(SoBRLDatabaseSource *source,
	const BObolViewLodState *viewState,
	const std::vector<SbString> &occurrenceKeys,
	std::vector<size_t> &entryIndices, bool soleSelectedOccurrence)
{
    static const size_t emphasisBuckets = 3;
    static const size_t errorBuckets = 16;
    static const size_t valueBuckets = 16;
    static const size_t bucketCount =
	emphasisBuckets * errorBuckets * valueBuckets;
    std::array<std::vector<size_t>, bucketCount> buckets;
    entryIndices.clear();
    entryIndices.reserve(occurrenceKeys.size());
    if (!source || !viewState)
	return;

    for (const SbString &key : occurrenceKeys) {
	size_t entryIndex = 0;
	if (!source->getCompactInstanceIndex(key.getString(), entryIndex))
	    continue;
	BObolCompactLodPlanningSummary summary;
	const bool haveSummary = source->getCompactLodPlanningSummary(
	    static_cast<int>(entryIndex), summary) && summary.valid;
	const BObolViewLodState::CadPayload *payload =
	    viewState->findCadForSourceEntry(source,
		static_cast<uint32_t>(entryIndex), key);
	if (!payload)
	    payload = viewState->findCadForOccurrence(source, key);
	const int emphasis = haveSummary && summary.selected &&
	    soleSelectedOccurrence ? 2 :
	    (haveSummary && summary.highlighted ? 1 : 0);
	const int activeCut = payload ? payload->activeCut : -1;
	const int requestedCut = payload ? payload->requestedCut : -1;
	const double retainedError = controller_lod_projected_error(
	    payload, activeCut);
	const int errorBucket = controller_lod_log_bucket(retainedError);

	/* Secondary marginal value uses retained hierarchy counts but no mesh
	 * scan.  The requested cut also supplies a bounded approximation of
	 * projected footprint for ties at the same worst-error tier. */
	double value = static_cast<double>(errorBucket + 1);
	if (payload && payload->progressiveMesh && activeCut >= 0 &&
	    requestedCut > activeCut) {
	    const size_t activeFaces = payload->progressiveMesh->
		hierarchyFaceCountAtCut(activeCut);
	    int nextCut = requestedCut;
	    for (int cut = activeCut + 1; cut <= requestedCut;
		 ++cut) {
		if (payload->progressiveMesh->hierarchyFaceCountAtCut(cut) >
			activeFaces) {
		    nextCut = cut;
		    break;
		}
	    }
	    const size_t nextFaces = payload->progressiveMesh->
		hierarchyFaceCountAtCut(nextCut);
	    const size_t addedFaces = nextFaces > activeFaces ?
		nextFaces - activeFaces : 1;
	    double footprint = controller_lod_visual_footprint(payload);
	    if (footprint <= 0.0)
		footprint = 1.0;
	    double currentError = controller_lod_projected_error(
		payload, activeCut);
	    double nextError = controller_lod_projected_error(
		payload, nextCut);
	    double errorReduction = 0.0;
	    if (std::isfinite(currentError) && std::isfinite(nextError))
		errorReduction = std::max(0.0, currentError - nextError);
	    else if (!std::isfinite(currentError) && std::isfinite(nextError))
		errorReduction = std::numeric_limits<double>::infinity();
	    value = footprint * errorReduction /
		static_cast<double>(addedFaces);
	}
	int valueBucket = 0;
	if (std::isfinite(value) && value > 0.0)
	    valueBucket = std::max(0, std::min(15,
		static_cast<int>(std::floor(std::log2(value))) + 8));
	else if (!std::isfinite(value))
	    valueBucket = 15;
	const size_t bucket =
	    (static_cast<size_t>(emphasis) * errorBuckets +
	     static_cast<size_t>(errorBucket)) * valueBuckets +
	    static_cast<size_t>(valueBucket);
	buckets[bucket].push_back(entryIndex);
    }
    for (size_t bucket = bucketCount; bucket > 0; --bucket)
	entryIndices.insert(entryIndices.end(),
	    buckets[bucket - 1].begin(), buckets[bucket - 1].end());
}

/* Order the cuts which differ from a committed retained allocation by what
 * must remain recognizable, not by compact registry insertion order.
 * requestedCut is the last exact screen-space demand retained on each view
 * payload, so both the current projected error and the affected screen
 * footprint are available without a fresh scene projection.  Fixed buckets
 * keep construction O(retained payloads) and avoid the comparison sort which
 * made large-scene recovery a GUI-thread hotspot.  The returned application
 * plan is sparse: point-aggregated or already-matching occurrences must not
 * make every capacity candidate scan the complete source population again.
 * Exact projection is still recomputed by each bounded action window. */
static void
controller_prioritize_lod_recovery(SoBRLDatabaseSource *source,
	const BObolViewLodState *viewState,
	std::vector<size_t> &entryIndices, bool soleSelectedOccurrence)
{
    static const size_t emphasisBuckets = 3;
    static const size_t footprintBuckets = 16;
    static const size_t qualityBuckets = 16;
    static const size_t bucketCount =
	emphasisBuckets * footprintBuckets * qualityBuckets;
    std::array<std::vector<size_t>, bucketCount> buckets;
    entryIndices.clear();
    if (!source || !viewState)
	return;

    std::vector<const BObolViewLodState::CadPayload *> payloads;
    viewState->findCadPayloadsUnordered(source, payloads);
    entryIndices.reserve(payloads.size());
    for (const BObolViewLodState::CadPayload *payload : payloads) {
	if (!payload || !payload->presentationActive)
	    continue;
	const int allocatedCut = viewState->currentCadAllocatedCut(
	    payload, payload->viewRevision, payload->policyRevision,
	    source->getEffectiveLodDrawMode());
	const bool presentationApplied = allocatedCut >= 0 &&
	    viewState->cadAllocatedPresentationApplied(
		payload, payload->viewRevision, payload->policyRevision,
		source->getEffectiveLodDrawMode());
	if (allocatedCut < 0 || presentationApplied)
	    continue;
	const char *recoveryTrace = getenv("BOBOL_LOD_TRACE_RECOVERY_PLAN");
	if (recoveryTrace) {
	    static std::atomic<unsigned int> recoveryTraceCount(0);
	    const unsigned int traceIndex = recoveryTraceCount.fetch_add(1);
	    if (BU_STR_EQUAL(recoveryTrace, "all") || traceIndex < 64)
		bu_log("BObol LoD recovery occurrence path=%s active=%d "
		       "allocated=%d chunks=%zu/%zu prepared=%d "
		       "prepared_revision=%llu mesh_revision=%llu layers=%zu\n",
		       payload->sourcePath.getString(), payload->activeCut,
		       allocatedCut, payload->presentedChunks.size(),
		       payload->requiredChunks.size(),
		       payload->preparedCadGeometry ? 1 : 0,
		       static_cast<unsigned long long>(
			   payload->preparedCadGeometryRevision),
		       static_cast<unsigned long long>(payload->progressiveMesh ?
			   payload->progressiveMesh->revision() : 0),
		       payload->presentationLayers.size());
	}
	size_t entryIndex = 0;
	BObolCompactLodPlanningSummary summary;
	const bool haveSummary = controller_lod_planning_summary(
	    source, payload, summary, &entryIndex) && summary.visible;
	if (!haveSummary)
	    continue;
	const int emphasis = summary.selected && soleSelectedOccurrence ? 2 :
	    (summary.highlighted ? 1 : 0);
	double visualFootprint = controller_lod_visual_footprint(payload);
	if (visualFootprint <= 0.0)
	    visualFootprint = 1.0;
	double projectedError = controller_lod_projected_error(
	    payload, payload->activeCut);
	const int footprint = controller_lod_log_bucket(visualFootprint);
	const int quality = controller_lod_log_bucket(projectedError);
	const size_t bucket =
	    (static_cast<size_t>(emphasis) * qualityBuckets +
	     static_cast<size_t>(quality)) * footprintBuckets +
	    static_cast<size_t>(footprint);
	buckets[bucket].push_back(entryIndex);
    }
    for (size_t bucket = bucketCount; bucket > 0; --bucket)
	entryIndices.insert(entryIndices.end(),
	    buckets[bucket - 1].begin(), buckets[bucket - 1].end());
}

static SbBool
controller_lod_trace_result(const BObolLodResult &result)
{
    const char *filter = getenv("BOBOL_LOD_TRACE_OBJECT");
    if (!filter || !filter[0])
	return FALSE;
    return (result.request.objectName.getLength() > 0 &&
	    strstr(result.request.objectName.getString(), filter)) ||
	   (result.request.objectPath.getLength() > 0 &&
	    strstr(result.request.objectPath.getString(), filter)) ?
	   TRUE : FALSE;
}


static int
size_to_int_saturated(size_t value)
{
    return value > static_cast<size_t>(std::numeric_limits<int>::max()) ?
	   std::numeric_limits<int>::max() : static_cast<int>(value);
}

static void
append_controller_lod_diagnostic(SbString &diagnostics,
				 const SbString &target,
				 const char *message)
{
    if (diagnostics.getLength() > 0)
	diagnostics += "\n";

    diagnostics += target.getLength() > 0 ? target : SbString("<unknown>");
    diagnostics += ": ";
    diagnostics += message ? message : "LoD controller diagnostic";
}

const char *
controller_database_id(const struct db_i *dbip)
{
    return dbip && dbip->dbi_filename ? dbip->dbi_filename : "";
}

static bool
controller_lod_source_changed_entries(
    const BObolLodSourceSnapshot &current,
    const BObolLodSourceSnapshot &previous,
    std::vector<size_t> &entryIndices, SbBool &coverageInvalidated)
{
    entryIndices.clear();
    coverageInvalidated = FALSE;
    if (!current.source || !current.sameIdentity(previous))
	return false;

    if (current.inventoryRevision != previous.inventoryRevision) {
	std::vector<size_t> inventoryEntries;
	if (!previous.inventoryRevision.value() ||
	    !current.source->getDisplayMeshLodChangedEntries(
		previous.inventoryRevision.value(), inventoryEntries,
		&coverageInvalidated))
	    return false;
	entryIndices.insert(entryIndices.end(), inventoryEntries.begin(),
	    inventoryEntries.end());
    }
    if (current.visibilityRevision != previous.visibilityRevision) {
	std::vector<size_t> visibilityEntries;
	if (!previous.visibilityRevision ||
	    !current.source->getDisplayMeshLodVisibilityChangedEntries(
		previous.visibilityRevision, visibilityEntries))
	    return false;
	entryIndices.insert(entryIndices.end(), visibilityEntries.begin(),
	    visibilityEntries.end());
    }
    if (entryIndices.empty())
	return false;
    std::sort(entryIndices.begin(), entryIndices.end());
    entryIndices.erase(std::unique(entryIndices.begin(), entryIndices.end()),
	entryIndices.end());
    return true;
}

/* Keep every consumer of source-population counts on the same domain as the
 * submission planner.  Ordinary analytic/wire sources may have a compact
 * scene index for picking and tree synchronization without owning any mesh
 * LoD work; counting those entries in convergence creates a denominator no
 * LoD action can satisfy. */
bool
controller_lod_source_has_planning_contract(
    const SoBRLDatabaseSource *source)
{
    if (!source || !source->getDatabase())
	return false;
    return source->hasDisplayLodTargets() ||
	(source->realizationStatus.getValue() ==
	     SoBRLDatabaseSource::REALIZED &&
	 !source->needsRealization() && source->hasRealizedMeshGeometry());
}

/*
 * Keep source identity separate from the source's growing display-LoD
 * inventory.  Compact leaf coverage is append-only while a cold/warm
 * realization stream is active: each merge advances displayMeshLodRevision,
 * but it does not replace the source or invalidate the already-consumed
 * prefix of a pinned submission plan.
 *
 * Conflating the two made every arriving box/request batch look like source
 * replacement.  The controller consequently restarted at compact entry zero
 * on every GUI pump and could not begin mesh work until discovery was nearly
 * complete.  Inventory changes instead request/extend a bounded rescan; only
 * an identity/policy change resets the scan.
 */

int
BObolViewController::submitLodRequestsIfNeeded(SbBool refreshMissing,
	SbBool resetExisting)
{
    if (!this->d->lodService || !this->d->lodService->isRunning())
	return 0;
    if (!this->d->activeCamera ||
	(!this->getSceneRoot() && !this->getRenderSceneRoot()))
	return 0;

    this->syncLodViewSignature(TRUE);

    const BObolLodSourceSnapshotSet signatures =
	controller_lod_source_signature(this);
    (void)this->d->observeLodSources(signatures);
    if (signatures.empty()) {
	if (!this->d->lodSourceEvidence.submitted().empty())
	    this->d->lodPerformanceResetPending = true;
	/*
	 * No current source can consume a submission cursor.  This is a valid
	 * transient while a source is replaced, and a terminal state when the
	 * scene has no LoD-backed meshes.  Leaving the old cursor armed creates
	 * a zero-progress GUI pump: submitLodRequestsIfNeeded() returns here on
	 * every turn while hasPendingLodSubmissions() prevents convergence.
	 *
	 * Forget the old source epoch as well.  If a contract reappears after
	 * streaming or editing, even with the same identity text, it must start
	 * one fresh authoritative pass.
	 */
	this->d->rewindLodSubmissionCursor();
	this->d->lodSubmissionPass.retire();
	this->d->lodSubmissionDelta.reset();
	this->d->lodStructuralRepair.reset();
	/* The empty-contract edge retires the source identity domain, not merely
	 * the current submission cursor.  A Z/redraw may pass through this state
	 * before publishing a replacement source; preserving the old dense census
	 * then adds the replacement population to an unreachable source entry. */
	this->d->lodCoveragePolicy.reset();
	this->d->clearLodConvergenceCandidates();
	this->d->lodProjectedDemandCache.clear();
	this->d->lodAvailabilityLedger.resetResidentGrowth();
	this->d->lodAvailabilityLedger.commitInventoryDelta();
	this->d->lodAvailabilityLedger.resetProvisionalAllocation();
	this->d->lodPlanningObligations.reset();
	this->d->lodViewDemandPolicy.clearDemandRefresh();
	this->d->lodSourceEvidence.reset();
	return 0;
    }

    if (this->d->lodPerformanceResetPending)
	this->d->resetRendererPerformanceEvidence();

    if (this->d->lodLastSubmittedViewRevision == this->d->lodViewRevision &&
	this->d->lodLastSubmittedPolicyRevision == this->d->lodPolicyRevision &&
	signatures.samePlanningInputs(this->d->lodSourceEvidence.submitted())) {
	if (!this->d->lodSubmissionPass.active() &&
	    this->d->lodSubmissionPass.rescanPending()) {
	    const std::vector<SoBRLDatabaseSource *> sources =
		controller_render_database_source_roots(this);
	    const bool inventorySettled =
		this->d->lodAvailabilityLedger.providerPendingCount() == 0 &&
		!controller_lod_compact_inventory_incomplete(sources);
	    if (inventorySettled &&
		this->d->lodSubmissionPass.beginPendingRescan()) {
		this->d->rewindLodSubmissionCursor();
		this->d->lodSubmissionDelta.reset();
		this->d->resetRetainedPassAnnotations();
		if (this->d->lodCoveragePolicy.active())
		    this->d->lodCoveragePolicy.clearPassCounters();
	    }
	}
	const BObolLodViewDemandPolicy::DemandPassInputs demandPassInputs =
	    this->d->lodDemandPassInputs();
	if (this->d->lodViewDemandPolicy.demandPassRequired(demandPassInputs)) {
	    /* A demand refresh is a complete ordinary current-view pass.  It may
	     * outlive the policy-revision edge which first armed it when a stronger
	     * presentation transaction retires that pass.  Recreate the runnable
	     * cursor here instead of waiting for an unrelated camera/source change.
	     * Do not manufacture a new evidence epoch: the existing policy revision
	     * is precisely the domain this pass must prove. */
	    this->d->rewindLodSubmissionCursor();
	    this->d->resetRetainedPassAnnotations();
	    this->d->lodSubmissionIntent.configure(
		refreshMissing != FALSE, resetExisting != FALSE);
	    this->d->lodSubmissionPass.beginFresh();
	}
	if (this->d->lodPlanningObligations.
		exactVisibilityReallocationReady(
		    this->d->lodSubmissionPass.active(),
		    this->d->exactPresentationFramePending(),
		    this->d->lodStructuralRepair.active(),
		    this->d->lodAdmissionEvidence.capacity().
			capacityTransactionPending(),
		    this->d->lodPresentationTransaction.barrierPending())) {
	    /* The selective source pass and its exact successor frame must publish
	     * and classify the new hidden-instance set before minimax examines the
	     * population.  Run exactly one complete allocation afterward; starting
	     * it on the revision edge sees the predecessor visibility state and can
	     * strand restored entries. */
	    this->d->lodPlanningObligations.
		retireExactVisibilityReallocation();
	    this->d->requestRetainedReallocation();
	    this->beginSceneWideCapacitySubmission();
	}
	if (this->d->lodSubmissionPass.active()) {
	    /* A pending cursor is not meaningful without an owned generation.
	     * Scene replacement normally clears both together, but a late
	     * resident-growth/coverage edge can legitimately re-arm submission
	     * after cancellation.  The unchanged-signature fast path formerly
	     * returned forever in that state: no task, result, frame, or camera
	     * event remained to create another generation. */
	    if (this->d->lodActiveGeneration == 0) {
		this->d->lodActiveGeneration =
		    this->d->lodService->beginGeneration();
		this->d->lodAvailabilityLedger.resetResultQueueObservation();
		if (this->d->lodActiveGeneration == 0)
		    return 0;
	    }
	    return this->submitLodRequests(this->d->lodService,
		this->d->lodActiveGeneration,
		this->d->lodSubmissionIntent.refreshMissing() ? TRUE : FALSE,
		this->d->lodSubmissionIntent.resetExisting() ? TRUE : FALSE);
	}
	return 0;
    }

    /* A view or LoD-policy epoch does not invalidate source geometry.  Keep
     * useful cold-cache work alive and submit only newly demanded geometry
     * into the same cancellation domain.  In particular, do not restart an
     * in-progress compact-index scan at entry zero on every mouse event.
     * Doing so starves high-index leaves during view interaction and leaves
     * isolated structural boxes on screen.  Finish the current scan using
     * the newest view, then make one complete current-view rescan so entries
     * visited before the change also reach the stable pixel target.  Source
     * replacement paths call cancelActiveLodGeneration explicitly. */
    uint64_t generation = this->d->lodActiveGeneration;
    if (generation == 0)
	generation = this->d->lodService->beginGeneration();
    const bool sourceSetChanged =
	!this->d->lodSourceEvidence.submitted().empty() &&
	!signatures.sameIdentities(this->d->lodSourceEvidence.submitted());
    const bool newPerformanceEpoch = sourceSetChanged &&
	signatures.startsNewPerformanceEpoch(
	    this->d->lodSourceEvidence.submitted());
    const bool inventoryChanged =
	!this->d->lodSourceEvidence.submitted().empty() &&
	!signatures.sameInventories(this->d->lodSourceEvidence.submitted());
    const bool visibilityChanged =
	!this->d->lodSourceEvidence.submitted().empty() &&
	!signatures.sameVisibilityInputs(this->d->lodSourceEvidence.submitted());
    const bool planningInputsChanged =
	!this->d->lodSourceEvidence.submitted().empty() &&
	!signatures.samePlanningInputs(this->d->lodSourceEvidence.submitted());
    const bool viewOrPolicyChanged =
	this->d->lodLastSubmittedViewRevision != this->d->lodViewRevision ||
	this->d->lodLastSubmittedPolicyRevision !=
	    this->d->lodPolicyRevision;
    if (newPerformanceEpoch)
	this->d->resetRendererPerformanceEvidence();
    const bool visibilitySupersedesRetainedAllocation = visibilityChanged &&
	!sourceSetChanged && !inventoryChanged && !viewOrPolicyChanged &&
	this->d->lodSubmissionPass.active() &&
	this->d->lodSubmissionIntent.retainedAdmission();
    if (visibilitySupersedesRetainedAllocation) {
	/* A retained allocation publishes only at its final epoch-checked commit.
	 * Supersede that unpublished plan so the sparse visibility journal is
	 * consumed first.  The successor allocation then observes the newest
	 * hidden-instance set; allowing the old plan to finish can omit entries
	 * restored by a second edit. */
	this->d->lodSubmissionPass.retire();
	this->d->lodSubmissionIntent.setRetainedAdmission(false);
	this->d->lodRetainedAllocationTransaction.reset();
	this->d->resetRetainedPassAnnotations();
    }
    /* A contract appearing after the explicit empty-source state has no
     * predecessor against which sourceSetChanged can compare.  Re-arm the
     * authoritative coverage pass here; initial service setup is already
     * active, so this is idempotent before the first observation. */
    if (this->d->lodSourceEvidence.submitted().empty() &&
	this->d->lodCoveragePolicy.required() &&
	!this->d->lodCoveragePolicy.active())
	this->d->lodCoveragePolicy.activate(true);
    if (sourceSetChanged || planningInputsChanged || viewOrPolicyChanged)
	this->d->lodAvailabilityLedger.interruptResidencyDrain();
    /* The first source contract is submitted immediately.  Once that
     * time-to-first-mesh edge exists, allow an append-only producer to build
     * a bounded inventory wave before starting another owner-thread LoD
     * transaction.  All semantic invalidations and the producer's final edge
     * bypass this gate.  Because the submitted source evidence is unchanged
     * while deferred, the source journal supplies the complete accumulated
     * delta when the deadline expires. */
    const bool deferInventoryDelta =
	!sourceSetChanged && !viewOrPolicyChanged && inventoryChanged &&
	!visibilityChanged &&
	this->d->lodAvailabilityLedger.deferInventoryDelta(
	    true, this->d->lodAvailabilityLedger.providerPendingCount() > 0,
	    this->d->lodSubmissionPass.active() != FALSE,
	    !this->d->lodSourceEvidence.submitted().empty(),
	    this->d->lodInteractionSession.active() != FALSE, bu_gettime());
    if (deferInventoryDelta) {
	this->markProgressiveWorkPending();
	return 0;
    }
    this->d->lodAvailabilityLedger.commitInventoryDelta();
    if (sourceSetChanged || planningInputsChanged || viewOrPolicyChanged)
	this->d->lodPlanningObligations.retireResidentAdmissionRetry();
    bool useSourceDelta = false;
    bool extendedPendingDelta = false;
    bool pendingDeltaNeedsFullRescan = false;
    bool sourceDeltaInvalidatesCoverage = false;
    const bool priorCoverageComplete =
	this->d->lodCoveragePolicy.coverageComplete();
    size_t sourceDeltaFirst = signatures.sources().size();
    /*
     * A source can append another structural batch while an exact delta plan
     * is only partly consumed.  Extend that pinned plan in place.  Replacing
     * it restarts at zero; merely setting rescanPending while leaving delta
     * mode active repeats the old delta forever and never visits the new
     * tail.
     *
     * Keep appended indices at the tail rather than sorting the whole plan:
     * lodSubmissionEntryOffset is a cursor into this exact ordering.  A
     * repeated changed index is harmless and necessary when an entry already
     * consumed by this pass is upgraded again.
     */
    if ((sourceSetChanged || planningInputsChanged) &&
	!viewOrPolicyChanged &&
	this->d->lodSubmissionPass.active() &&
	this->d->lodSubmissionDelta.active() &&
	!this->d->lodSourceEvidence.submitted().empty()) {
	for (size_t currentIndex = 0;
	     currentIndex < signatures.sources().size(); ++currentIndex) {
	    const BObolLodSourceRoutingId routingId =
		signatures.sources()[currentIndex].routingId;
	    size_t previousIndex =
		this->d->lodSourceEvidence.submitted().size();
	    for (size_t candidate = 0;
		 candidate <
		    this->d->lodSourceEvidence.submitted().size();
		 ++candidate) {
		if (this->d->lodSourceEvidence.submitted()[candidate].routingId ==
			routingId) {
		    previousIndex = candidate;
		    break;
		}
	    }
	    const bool knownSource =
		previousIndex <
		    this->d->lodSourceEvidence.submitted().size();
	    const bool sameIdentity = knownSource &&
		signatures.sources()[currentIndex].sameIdentity(
		    this->d->lodSourceEvidence.submitted()[previousIndex]);
	    const BObolLodSourceSnapshot &currentSource =
		signatures.sources()[currentIndex];
	    const BObolLodSourceSnapshot *previousSource =
		knownSource ?
		    &this->d->lodSourceEvidence.submitted()[previousIndex] : NULL;
	    if (sameIdentity && previousSource &&
		currentSource.inventoryRevision ==
		    previousSource->inventoryRevision &&
		currentSource.visibilityRevision ==
		    previousSource->visibilityRevision)
		continue;
	    if (!sameIdentity || !previousSource) {
		pendingDeltaNeedsFullRescan = true;
		continue;
	    }

	    SoBRLDatabaseSource *changedSource = currentSource.source;
	    std::vector<size_t> changedEntries;
	    SbBool coverageInvalidated = FALSE;
	    if (!controller_lod_source_changed_entries(
		    currentSource, *previousSource, changedEntries,
		    coverageInvalidated) ||
		changedEntries.empty()) {
		pendingDeltaNeedsFullRescan = true;
		continue;
	    }
	    if (coverageInvalidated) {
		sourceDeltaInvalidatesCoverage = true;
		pendingDeltaNeedsFullRescan = true;
	    }
	    std::vector<size_t> *existingEntries =
		this->d->lodSubmissionDelta.selectiveEntries(changedSource);
	    if (!existingEntries) {
		/* No selective plan means this source is already being scanned
		 * in full.  Its identity plan is extended from compactCount in
		 * submitLodRequests below. */
		const bool alreadyTargeted =
		    this->d->lodSubmissionDelta.targets(changedSource);
		if (!alreadyTargeted)
		    pendingDeltaNeedsFullRescan = true;
		else
		    extendedPendingDelta = true;
		continue;
	    }
	    existingEntries->insert(existingEntries->end(),
		changedEntries.begin(), changedEntries.end());
	    if (this->d->lodSubmissionSourcePlan.validFor(changedSource))
		this->d->lodSubmissionSourcePlan.entries().insert(
		    this->d->lodSubmissionSourcePlan.entries().end(),
		    changedEntries.begin(), changedEntries.end());
	    extendedPendingDelta = true;
	}
    }
    if ((sourceSetChanged || planningInputsChanged) &&
	!viewOrPolicyChanged &&
	!this->d->lodSubmissionPass.active() &&
	!this->d->lodSourceEvidence.submitted().empty()) {
	for (size_t currentIndex = 0;
	     currentIndex < signatures.sources().size(); currentIndex++) {
	    const BObolLodSourceRoutingId routingId =
		signatures.sources()[currentIndex].routingId;
	    size_t previousIndex =
		this->d->lodSourceEvidence.submitted().size();
	    for (size_t candidate = 0;
		 candidate <
		    this->d->lodSourceEvidence.submitted().size();
		 candidate++) {
		if (this->d->lodSourceEvidence.submitted()[candidate].routingId ==
			routingId) {
		    previousIndex = candidate;
		    break;
		}
	    }
	    const bool knownSource =
		previousIndex <
		    this->d->lodSourceEvidence.submitted().size();
	    const bool sameIdentity = knownSource &&
		signatures.sources()[currentIndex].sameIdentity(
		    this->d->lodSourceEvidence.submitted()[previousIndex]);
	    const BObolLodSourceSnapshot &currentSource =
		signatures.sources()[currentIndex];
	    const BObolLodSourceSnapshot *previousSource =
		knownSource ?
		    &this->d->lodSourceEvidence.submitted()[previousIndex] : NULL;
	    const bool planningDiffers = !previousSource ||
		currentSource.inventoryRevision !=
		    previousSource->inventoryRevision ||
		currentSource.visibilityRevision !=
		    previousSource->visibilityRevision;
	    if (sameIdentity && !planningDiffers)
		continue;

	    SoBRLDatabaseSource *changedSource = currentSource.source;
	    const bool alreadyTargeted =
		this->d->lodSubmissionDelta.targets(changedSource);
	    sourceDeltaFirst = std::min(sourceDeltaFirst, currentIndex);
	    if (sameIdentity && previousSource) {
		std::vector<size_t> changedEntries;
		SbBool coverageInvalidated = FALSE;
		if (controller_lod_source_changed_entries(
			currentSource, *previousSource, changedEntries,
			coverageInvalidated) &&
		    !changedEntries.empty()) {
		    if (coverageInvalidated)
			sourceDeltaInvalidatesCoverage = true;
		    std::vector<size_t> *existingEntries =
			this->d->lodSubmissionDelta.selectiveEntries(
			    changedSource);
		    /* An existing target without a delta plan already requires
		     * a full source scan; a later selective update must not
		     * accidentally narrow it. */
		    if (existingEntries) {
			existingEntries->insert(existingEntries->end(),
			    changedEntries.begin(), changedEntries.end());
			std::sort(existingEntries->begin(),
			    existingEntries->end());
			existingEntries->erase(std::unique(
			    existingEntries->begin(), existingEntries->end()),
			    existingEntries->end());
		    } else if (!alreadyTargeted) {
			(void)this->d->lodSubmissionDelta.targetSelective(
			    changedSource, std::move(changedEntries));
		    }
		} else {
		    sourceDeltaInvalidatesCoverage = true;
		    this->d->lodSubmissionDelta.targetFull(changedSource);
		}
	    } else {
		this->d->lodSubmissionDelta.targetFull(changedSource);
	    }
	}
	useSourceDelta = this->d->lodSubmissionDelta.active();
    } else if ((sourceSetChanged || planningInputsChanged) &&
	!this->d->lodSubmissionPass.active()) {
	this->d->lodSubmissionDelta.reset();
    }
    const bool hasExactSourceDelta =
	useSourceDelta || this->d->lodSubmissionDelta.active();
    const bool exactVisibilityDelta = visibilityChanged &&
	!sourceSetChanged && !inventoryChanged && !viewOrPolicyChanged &&
	hasExactSourceDelta && !sourceDeltaInvalidatesCoverage &&
	!pendingDeltaNeedsFullRescan && priorCoverageComplete;
    if (visibilityChanged && getenv("BOBOL_LOD_TRACE_VISIBILITY"))
	bu_log("BObol LoD visibility delta exact=%d source_set=%d inventory=%d "
	       "view_policy=%d source_delta=%d invalidates_coverage=%d "
	       "full_rescan=%d prior_coverage=%d\n",
	       exactVisibilityDelta ? 1 : 0, sourceSetChanged ? 1 : 0,
	       inventoryChanged ? 1 : 0, viewOrPolicyChanged ? 1 : 0,
	       hasExactSourceDelta ? 1 : 0,
	       sourceDeltaInvalidatesCoverage ? 1 : 0,
	       pendingDeltaNeedsFullRescan ? 1 : 0,
	       priorCoverageComplete ? 1 : 0);
    const bool sourceCoverageInvalidated = sourceSetChanged ||
	(planningInputsChanged &&
	 (!hasExactSourceDelta || sourceDeltaInvalidatesCoverage ||
	  pendingDeltaNeedsFullRescan || !priorCoverageComplete));
    if (this->d->lodStructuralRepair.pointRelaxationPending() &&
	BObolLodStructuralRepair::pointRelaxationDomainChanged(
	    viewOrPolicyChanged, visibilityChanged,
	    sourceCoverageInvalidated)) {
	/* A private candidate belongs to one exact occurrence and projection
	 * domain.  Keep immutable resident results produced by its own preload,
	 * including their inventory revisions, but cancel it when that semantic
	 * domain changes underneath the transaction. */
	this->d->lodStructuralRepair.cancelPointRelaxation();
    }
    if (sourceSetChanged || planningInputsChanged) {
	if (sourceSetChanged)
	    this->d->lodProjectedDemandCache.clear();
	this->d->resetLodViewQualityHistory();
	/* A population mutation invalidates the complete-scene denominator.  An
	 * exact visibility/edit delta does not: scanning its changed entries is
	 * sufficient, and re-proving every unchanged occurrence makes a one-path
	 * redraw O(scene size). */
	if (sourceCoverageInvalidated)
	    this->d->lodCoveragePolicy.activate(true);
	/* Source coverage can defer physical demand, but cannot discharge it.
	 * Preserve the ordinary census across source and presentation work. */
	this->d->lodPublicationScheduler.clearContinuityHandoff();
	this->d->lodPlanningObligations.retireImportanceCensus();
	this->d->applyAdmissionEvidenceAction(
	    BObolLodAdmissionPlanner::EvidenceAction::CLEAR_RETAINED_QUALITY_FLOOR);
	/* A structural append invalidates the old coverage proof, but it does not
	 * invalidate an already observed richer immutable prefix.  Carry that
	 * allocation edge through the new complete coverage pass; clearing it here
	 * made cold convergence depend on whether the last source-inventory batch
	 * raced the last resident-result batch. */
	/* A new occurrence population invalidates both sides of the measured
	 * small-part bracket.  Do not, however, discard the obligation to relax a
	 * coarse presentation-only threshold installed while that population was
	 * streaming.  The final unchanged replay must prove the finest sustainable
	 * cut before convergence may become stable. */
	this->d->applyAdmissionEvidenceAction(
	    BObolLodAdmissionPlanner::EvidenceAction::RESET_POINT_PROXY);
	const SbBool pointRelaxationRequired =
	    this->d->lodPresentationPointProxyPixelThreshold > 1.01f ?
		TRUE : FALSE;
	if (this->d->lodPointQualityPhase.triangleRecoveryPending()) {
	    /* Structural streaming extended the population during the bounded
	     * recovery.  Keep its terminal obligation and its evidence provenance
	     * when restarting the complete-source pass.  Converting a one-pass
	     * handoff normalization into a persistent measured ceiling freezes a
	     * warm cache at whichever tiny prefix happened to arrive first. */
	    if (this->d->lodAdmissionEvidence.capacity().retainedRecoveryCeilingActive())
		this->d->requestRetainedRecovery(
		    this->d->lodAdmissionEvidence.capacity().currentBudget());
	    else
		this->d->requestRetainedNormalization(
		    this->d->lodAdmissionEvidence.capacity().currentBudget());
	} else {
	    if (pointRelaxationRequired) {
		/* The source population changed, so the retained point cut first
		 * needs a classifier frame for the new structural occurrence set.
		 * Stable timing of the preceding population is not transferable. */
		this->requestStructuralPointAdmissionFrame(
		    "lod-source-point-reclassification");
	    } else {
		this->d->lodPointQualityPhase.completeCalibration();
	    }
	}
	/* Preserve the completed per-entry visibility census for an exact
	 * visibility/edit delta.  The bounded action below updates only its changed
	 * entries and republishes the denominator in O(delta) time.  Population or
	 * identity changes still discard the proof and perform one authoritative
	 * all-source census. */
	if (sourceCoverageInvalidated)
	    this->d->clearLodConvergenceCandidates();
	this->d->resetLodConvergenceFraction();
    }

    /* Source callbacks and owner-thread scene publication may be coalesced.
     * Reconcile the dense convergence census with the authoritative source
     * signature after all ordinary invalidation handling, so an old draw-mode
     * source can never survive merely because no empty scene was observed. */
    this->d->lodConvergenceCandidateCensus.beginSourceSetUpdate();
    bool convergenceSourceDomainChanged = false;
    for (const BObolLodSourceSnapshot &source :
	    signatures.sources()) {
	if (this->d->lodConvergenceCandidateCensus.retainSource(
		this->d->lodConvergenceSourceKey(source.source)))
	    convergenceSourceDomainChanged = true;
    }
    if (this->d->lodConvergenceCandidateCensus.endSourceSetUpdate())
	convergenceSourceDomainChanged = true;
    if (convergenceSourceDomainChanged) {
	if (this->d->lodCoveragePolicy.hasCompleteVisibleCount())
	    this->d->lodCoveragePolicy.setCompleteVisibleCount(
		this->d->lodConvergenceCandidateCensusTotal());
	/* A camera revision also empties this census.  Its replacement already
	 * has the correct coverage owner; newly inserted census keys do not turn
	 * a view refresh into cold source admission.  Actual source changes were
	 * classified above before the census was reconciled. */
	if (!this->d->lodCoveragePolicy.active())
	    this->d->lodCoveragePolicy.activate(true);
	this->d->resetLodConvergenceFraction();
    }
    if (sourceSetChanged || useSourceDelta ||
	!this->d->lodSubmissionPass.active()) {
	this->d->positionLodSubmissionCursor(
	    useSourceDelta ? sourceDeltaFirst : 0);
	/*
	 * A population-changing delta is a latency optimization, not a proof that
	 * the complete current view is covered.  In particular, a cold compact
	 * source may publish several large, overlapping append deltas while its
	 * structural registry is still growing.  Declaring coverage from only the
	 * last append made completion timing-dependent: untouched ranges remained
	 * structural boxes until the next camera change.
	 *
	 * Consume such an exact delta first so newly arrived leaves become useful,
	 * then perform one bounded all-source pass.  Pure visibility or in-place
	 * request changes retain the existing complete coverage proof and finish
	 * after their exact entry plan.
	 */
	this->d->lodSubmissionPass.setRescanPending(
	    useSourceDelta && sourceCoverageInvalidated);
	this->d->resetRetainedPassAnnotations();
	if (exactVisibilityDelta) {
	    /* Visibility changes the occurrence allocation, not the immutable
	     * scene or the renderer's measured cost capacity.  The changed compact
	     * instance set must nevertheless reach one exact framebuffer before
	     * minimax can use its point/box classification.  An erase-time
	     * allocation may have retired meshes which become visible again on
	     * redraw; allocating directly from the selective census sees neither
	     * those missing meshes nor their structural presentation and can leave
	     * a nonterminal view with no producer.
	     *
	     * Keep a terminal capacity certificate, require the presentation
	     * prerequisite, and reallocate its budget only after that frame.  A
	     * missing or stale delta journal never reaches this branch and retains
	     * the conservative full invalidation below. */
	    this->d->lodPublicationScheduler.beginStableMutationContinuity(
		this->getActiveLodMeshPayloadCount() > 0);
	    this->d->requireExactPresentationFrame();
	    this->d->lodPlanningObligations.
		requestExactVisibilityReallocation();
	} else {
	    this->d->lodPlanningObligations.
		retireExactVisibilityReallocation();
	    this->d->applyAdmissionEvidenceAction(
		BObolLodAdmissionPlanner::EvidenceAction::
		    INVALIDATE_CAPACITY_MEASUREMENT);
	}
	if (useSourceDelta)
	    this->d->lodCoveragePolicy.clearPassCounters();
	if (sourceSetChanged || planningInputsChanged)
	    this->d->applyAdmissionEvidenceAction(
	        BObolLodAdmissionPlanner::EvidenceAction::RESET_CAPACITY_OVERLOAD);
    } else if (!extendedPendingDelta) {
	if (this->d->lodSubmissionSourceIndex != 0 ||
	    this->d->lodSubmissionEntryOffset != 0) {
	    this->d->lodSubmissionPass.requestRescan();
	} else {
	    /* A newly opened pass has not consumed the predecessor inputs.
	     * Rebuild its source-local plan for this retarget, without adding a
	     * whole-scene replay.  Keeping an old sparse plan here would omit
	     * entries newly required by the changed policy.  An already owed
	     * rescan remains owned by lodSubmissionPass. */
	    this->d->clearLodSubmissionSourceState();
	    this->d->resetRetainedPassAnnotations();
	}
    }
    if (pendingDeltaNeedsFullRescan)
	this->d->lodSubmissionPass.requestRescan();
    this->d->lodSubmissionPass.activate();
    if (!exactVisibilityDelta)
	this->d->applyAdmissionEvidenceAction(
	    BObolLodAdmissionPlanner::EvidenceAction::CLEAR_CAPACITY_LIMIT);
    this->d->lodSubmissionIntent.configure(
	refreshMissing != FALSE, resetExisting != FALSE);
    /* A visibility restore may reuse an immutable payload whose requested
     * suffix was already denied by the current resident-memory epoch.  The
     * ordinary provider pass correctly suppresses that impossible request,
     * but it would otherwise have no geometry mutation with which to rebind
     * the newly visible occurrence.  Make the exact visibility delta a
     * presentation-repair transaction: retained drawable payloads are
     * re-journaled before provider suppression, and the completed pass owns
     * the exact successor frame.  This changes neither the PoP cut nor the
     * resident hierarchy and remains O(delta).
     */
    if (exactVisibilityDelta)
	this->d->lodSubmissionIntent.setPresentationRepair(true);
    int submitted = this->submitLodRequests(this->d->lodService, generation,
					    refreshMissing, resetExisting);
    if (submitted >= 0 && this->d->lodSourceEvidence.consume(signatures)) {
	this->d->lodActiveGeneration = generation;
	this->d->lodLastSubmittedViewRevision = this->d->lodViewRevision;
	this->d->lodLastSubmittedPolicyRevision = this->d->lodPolicyRevision;
    }
    return submitted;
}

int
BObolViewController::submitLodRequests(BObolLodService *service,
	uint64_t generation,
	SbBool refreshMissing,
	SbBool resetExisting)
{
    if (!service)
	service = this->d->lodService;

    this->d->lastLodVisitedMeshCount = 0;
    this->d->lastLodSubmittedTaskCount = 0;
    this->d->lastLodUpdatedCutCount = 0;
    this->d->lastLodSkippedMeshCount = 0;
    this->d->lastLodDiagnostics = "";

    if (!service || !service->isRunning()) {
	this->d->lastLodDiagnostics = "LoD service is not running";
	return -1;
    }
    if (service != this->d->lodService) {
	this->d->lastLodDiagnostics =
	    "LoD submission service is not owned by this controller";
	return -1;
    }
    if (generation == 0) {
	this->d->lastLodDiagnostics =
	    "LoD submission requires an owned generation";
	return -1;
    }
    if (this->d->lodActiveGeneration != 0 &&
	this->d->lodActiveGeneration != generation) {
	this->d->lastLodDiagnostics =
	    "LoD submission generation is not owned by this controller";
	return -1;
    }
    this->d->lodActiveGeneration = generation;

    struct bv_view_info view = BV_VIEW_INFO_INIT;
    if (!this->getViewInfo(&view)) {
	this->d->lastLodDiagnostics = "LoD submission requires an active camera";
	return -1;
    }

    if (!this->getSceneRoot() && !this->getRenderSceneRoot()) {
	this->d->lastLodDiagnostics = "LoD submission requires a scene root";
	return -1;
    }

    /* Source-signature reconciliation in submitLodRequestsIfNeeded() runs
     * before this gate.  A real source/inventory change therefore retires an
     * obsolete sample first, while an unchanged population remains frozen for
     * its presentation-owned measurement. */

    const BObolViewLodState *submissionPresentationState =
	this->d->viewAttachment ?
	    this->d->viewAttachment->getViewLodState() : NULL;
    if (BObolLodAdmissionPlanner::presentationPausesSubmission(
	    this->d->lodPublicationScheduler.pointAdmissionFramePending(),
	    this->d->lodPointQualityPhase.presentationPending(),
	    this->d->lodAdmissionEvidence.capacity().capacityAllocationPending(),
	    this->d->lodAdmissionEvidence.capacity().presentationFramePending(),
	    this->d->lodAdmissionEvidence.headroom().retryPending(),
	    submissionPresentationState &&
		submissionPresentationState->hasCadPresentationAssemblies())) {
	/* This is an ordinary producer barrier, not a submission failure.  The
	 * convergence snapshot and HUD carry its live status; diagnostics are
	 * reserved for actionable failures or terminal constraints. */
	return 0;
    }

    if (!this->d->lodSubmissionPass.active()) {
	this->d->rewindLodSubmissionCursor();
	this->d->resetRetainedPassAnnotations();
	this->d->advanceAdmissionRevision(
	    BObolLodAdmissionRevisionDomain::CAPACITY);
	this->d->lodCoveragePolicy.clearPassCounters();
	this->d->lodSubmissionPass.beginFresh();
	this->d->lodSubmissionIntent.configure(
	    refreshMissing != FALSE, resetExisting != FALSE);
    }

    /* Convert observed aggregate throughput into one total scene population
     * budget.  Per-object projected error remains the quality demand, but it
     * cannot be the admission policy: ten thousand individually modest cuts
     * can collectively be unusable.  The seed makes an all-box scene bounded
     * before any calibration sample exists; later frames learn this exact
     * renderer/draw-mode/viewport's capacity.
     *
     * Quiet views use a lower, still finite FPS target.  Pixel exactness is
     * reached whenever it fits that budget; otherwise the stable state is the
     * richest view-prioritized cut the machine can sustain.  Offline and
     * deterministic callers explicitly request the unbounded policy. */
    std::vector<SoBRLDatabaseSource *> sources =
	controller_render_database_source_roots(this);
    const bool meshFirstSceneSafe =
	controller_lod_mesh_first_scene_safe(sources);
    const bool adaptivePointAggregationAllowed =
	BObolLodAdmissionPlanner::adaptivePointAggregationAllowed(
	    meshFirstSceneSafe,
	    this->d->lodStaticQualityTrial.capacityRejected());
    /* Selection is normally a presentation-only transaction.  The one
     * intentional exception is a sole effective occurrence, which may become
     * a primitive-edit target and needs full Coin interaction geometry.  Use
     * the compact sources' retained selection populations and saturate at
     * two; this remains O(source count), not O(selected leaves). */
    size_t selectedOccurrenceCount = 0;
    for (SoBRLDatabaseSource *selectionSource : sources) {
	const int sourceSelected = selectionSource ?
	    selectionSource->getCompactSelectedInstanceCount() : 0;
	if (sourceSelected <= 0)
	    continue;
	if (sourceSelected > 1 || selectedOccurrenceCount != 0) {
	    selectedOccurrenceCount = 2;
	    break;
	}
	selectedOccurrenceCount = 1;
    }
    double lodAspect = controller_aspect_from_region(this->d->viewportRegion);
    if (lodAspect <= SMALL_FASTF)
	lodAspect = 1.0;
    const SbViewVolume lodViewVolume =
	this->d->activeCamera->getViewVolume(static_cast<float>(lodAspect));
    const SbMatrix lodViewProjection = lodViewVolume.getMatrix();
    /* See the allocation gate below.  Keep this witness outside the
     * admission-plan block: one retained transaction spans many bounded source
     * windows, and its completion/handoff uses the same producer state. */
    const bool retainedCompactInventoryComplete =
	!controller_lod_compact_inventory_incomplete(sources);
    const bool retainedProviderInventorySettled =
	this->d->lodAvailabilityLedger.providerPendingCount() == 0 &&
	retainedCompactInventoryComplete;
    const BObolLodGenerationWorkStatus retainedGenerationWork = service ?
	service->generationWorkStatus(generation) :
	BObolLodGenerationWorkStatus();
    const bool retainedServiceStreamIdle =
	!retainedGenerationWork.hasResultWork();
    const bool retainedResultDeliveryIdle =
	retainedGenerationWork.queuedResults == 0 &&
	!this->d->lodPresentationTransaction.publicationPending();
    const bool retainedPopulationSettled =
	BObolLodAvailabilityScheduler::allocationPopulationSettled(
	    retainedProviderInventorySettled, retainedServiceStreamIdle,
	    retainedResultDeliveryIdle,
	    this->d->lodAvailabilityLedger.residentGrowthPending(),
	    this->d->lodAvailabilityLedger.residencyDrainActive());
    const bool capacitySearchOwnsAllocation =
	this->d->lodAdmissionEvidence.capacity().capacitySearch().
	    awaitingSample();
    const size_t presentationReconciliationBudget =
	this->d->lodPresentationPolicy.allocationReconciliationBudget(
	    capacitySearchOwnsAllocation);

    /* Source discovery and immutable mesh publication are independent.  A
     * large source can close its complete compact inventory long before the
     * worker results which replace those boxes have populated the view.  At a
     * quiet result boundary, interrupt an ordinary index-order traversal and
     * spend one geometrically rate-limited pass on the resident population's
     * actual visual importance.  Stronger selective, repair, presentation,
     * and capacity owners retain the shared cursor until they finish. */
    const bool demandCensusCurrent =
	this->d->lodCoveragePolicy.hasCompleteVisibleCount() &&
	!this->d->lodCoveragePolicy.demandCensusRequired() &&
	!this->d->lodCoveragePolicy.demandCensusProviderParked();
    const BObolLodAdmissionRevisionStamp provisionalRevision =
	this->d->admissionRevisionStamp();
    BObolLodAvailabilityLedger::ProvisionalAllocationInputs
	provisionalInputs;
    provisionalInputs.providerPending =
	this->d->lodAvailabilityLedger.providerPendingCount() > 0;
    provisionalInputs.compactInventoryComplete =
	retainedCompactInventoryComplete;
    provisionalInputs.serviceStreamIdle = retainedServiceStreamIdle;
    provisionalInputs.resultDeliveryIdle = retainedResultDeliveryIdle;
    provisionalInputs.residentGrowthPending =
	this->d->lodAvailabilityLedger.residentGrowthPending();
    provisionalInputs.residencyDrainActive =
	this->d->lodAvailabilityLedger.residencyDrainActive();
    provisionalInputs.coverageCensusComplete =
	this->d->lodCoveragePolicy.hasCompleteVisibleCount();
    provisionalInputs.demandCensusCurrent = demandCensusCurrent;
    provisionalInputs.quietView =
	this->d->lodInteractionSession.active() == FALSE;
    provisionalInputs.activeMeshPopulation =
	this->getActiveLodMeshPayloadCount();
    provisionalInputs.residentPopulationRevision =
	this->d->lodAvailabilityLedger.residentPopulationRevision();
    provisionalInputs.inventoryRevision =
	provisionalRevision.inventory().value();
    provisionalInputs.availabilityRevision =
	provisionalRevision.availability().value();
    provisionalInputs.visibilityRevision =
	provisionalRevision.visibility().value();
    provisionalInputs.viewRevision = provisionalRevision.view().value();
    provisionalInputs.policyRevision = provisionalRevision.policy().value();
    provisionalInputs.nowMicroseconds = bu_gettime();

    const bool ordinaryCheckpointOwnerAvailable =
	this->automaticLodControlEnabled() &&
	!this->d->forceTerminalLodRefinement &&
	this->d->lodSubmissionPass.active() &&
	!this->d->lodSubmissionPass.rescanPending() &&
	!this->d->lodSubmissionIntent.retainedAdmission() &&
	!this->d->lodSubmissionIntent.presentationRepair() &&
	!this->d->lodSubmissionDelta.active() &&
	!this->d->lodStructuralRepair.active() &&
	!this->d->lodCoveragePolicy.active() &&
	!this->d->lodPublicationScheduler.visibilityCensusDeferred() &&
	!this->d->lodPlanningObligations.importanceCensusPending() &&
	!this->d->lodPlanningObligations.residentAdmissionRetryPending() &&
	!this->d->lodPlanningObligations.
	    exactVisibilityReallocationPending() &&
	!this->d->lodAdmissionEvidence.capacity().capacityTransactionPending() &&
	presentationReconciliationBudget == 0 &&
	!this->d->lodPresentationPolicy.handoffPending() &&
	!this->d->lodPresentationTransaction.barrierPending() &&
	!this->d->lodPublicationScheduler.pointAdmissionFramePending() &&
	!this->d->lodPointQualityPhase.pending() &&
	!this->d->lodAdmissionEvidence.headroom().retryPending() &&
	!this->d->exactPresentationFramePending();
    bool provisionalAllocationRequested = ordinaryCheckpointOwnerAvailable &&
	this->d->lodAvailabilityLedger.beginProvisionalAllocationIfReady(
	    provisionalInputs);
    if (provisionalAllocationRequested) {
	/* An active residency drain remains debt, but its index-order traversal
	 * yields to this importance checkpoint.  Re-arm current demand as the
	 * explicit successor so neither the drain nor the interrupted ordinary
	 * pass can be lost after the retained allocation is applied. */
	this->d->lodAvailabilityLedger.interruptResidencyDrain();
	this->d->lodViewDemandPolicy.requestDemandRefresh();
	this->d->requestRetainedReallocation();
	this->d->rewindLodSubmissionCursor();
	this->d->resetRetainedPassAnnotations();
	this->d->lodSubmissionPass.beginFresh();
    }
    if (!this->d->lodAdmissionCursor.initialized()) {
	if (presentationReconciliationBudget)
	    this->d->requestPresentationReconciliation(
		presentationReconciliationBudget);
	this->d->lodRetainedPass.clearMissingMeshBudgetBlocked();
	/* A retained minimax allocation is one complete occurrence-plan
	 * transaction, even when result publication or an endpoint deadline
	 * inserts a presentation between bounded planning slices.  Those frames
	 * reset the per-frame allowance, but they must not silently turn the
	 * unconsumed tail of the plan into an ordinary first-come refinement
	 * pass.  Re-arm the same measured-budget allocation until completedPass
	 * retires the mode below. */
	if (this->d->lodSubmissionIntent.retainedAdmission() &&
	    this->d->lodSubmissionPass.active())
	    this->d->requestRetainedReallocation();
	const BObolViewLodState *lodState =
	    this->d->viewAttachment->getViewLodState();
	const size_t activeFaces = lodState ? lodState->activeFaceCount() : 0;
	size_t activeCost = 0;
	size_t minimumActiveCost = 0;
	controller_lod_effective_population_cost(lodState, activeCost,
	    minimumActiveCost);
	const SbBool scaleQualityProbe =
	    this->d->lodInteractionSession.active() &&
	    this->d->lodViewDemandPolicy.qualityBudgetActive() ? TRUE : FALSE;
	/* A zoom quality frame deliberately has a lower cadence target than the
	 * ordinary motion frame: coherent PoP populations are discrete, and the
	 * next useful cut can be just beyond either ordinary cadence.  Use the
	 * same 10 Hz hard floor which decides whether that cut remains visible.
	 * Exact hierarchy costs still prevent an unexpectedly huge cut jump. */
	/* The global progressive-ordinal staircase is valid only for one visible
	 * occurrence, but the static frame allowance is not single-object policy.
	 * A many-part scene spends that allowance through the occurrence-local
	 * importance allocator.  Keeping its target at the ordinary quiet cadence
	 * made an accepted static phase recompute the identical constrained plan
	 * indefinitely instead of using (or rejecting) its bounded static budget. */
	const bool retainedStaticPresentation =
	    this->d->lodPublicationScheduler.startCapacityAtStatic();
	const SbBool hardDeadlinePresentation =
	    !this->d->lodInteractionSession.active() &&
	    (this->d->lodStructuralRepair.active() ||
	     this->d->lodStaticQualityTrial.blocksNewTrial() ||
	     retainedStaticPresentation) ? TRUE : FALSE;
	const float targetFps =
	    scaleQualityProbe ?
		BObolLodViewDemandPolicy::
		    qualityTargetFramesPerSecond() :
		(this->d->lodInteractionSession.active() ?
		    this->d->lodInteractiveTargetFps :
		    (hardDeadlinePresentation ?
			this->d->staticQualityTargetFps() :
			this->d->quietAllocationTargetFps()));
	const long double calibratedCostPerSecond =
	    scaleQualityProbe ?
		this->d->lodStableCalibratedRenderCostPerSecond :
		(this->d->lodInteractionSession.active() ?
		    this->d->lodInteractiveCalibratedRenderCostPerSecond :
		    this->d->lodStableCalibratedRenderCostPerSecond);
	/* The asynchronous GPU query describes the exact work record captured
	 * with that query, not necessarily sceneActiveCost after a later result
	 * or cut update.  It already contributes a correctly paired
	 * cost-per-second sample in completeRenderTiming().  Pairing its duration
	 * with the current population here manufactured false overloads and made
	 * large scenes oscillate between coarse and rich cuts. */
	const uint64_t observedStableNanoseconds =
	    this->d->lodFrameBudget.cadPresentationNanosecondsAt(
		this->d->lodPresentationPointProxyPixelThreshold);
	BObolLodCapacityEvidence::Inputs budgetInputs;
	budgetInputs.activeCost = activeCost;
	budgetInputs.minimumActiveCost = minimumActiveCost;
	budgetInputs.targetFps = targetFps;
	budgetInputs.calibratedCostPerSecond = calibratedCostPerSecond;
	budgetInputs.observedStableNanoseconds = observedStableNanoseconds;
	budgetInputs.hardPresentationDeadlineNanoseconds =
	    hardDeadlinePresentation ?
		this->d->staticQualityPresentationDeadline() :
		this->d->stablePresentationFrameDeadlineNanoseconds;
	budgetInputs.lastRenderNanoseconds =
	    this->d->lastRenderTimeNanoseconds;
	budgetInputs.smoothedRenderNanoseconds =
	    this->d->smoothedRenderTimeNanoseconds;
	budgetInputs.interactive = this->d->lodInteractionSession.active() != FALSE;
	budgetInputs.scaleQualityProbe = scaleQualityProbe != FALSE;
	size_t sourceLodTargetCount = 0;
	size_t sourceLogicalOccurrenceCount = 0;
	for (SoBRLDatabaseSource *source : sources) {
	    if (!source)
		continue;
	    const size_t count = source->getDisplayLodTargetCount();
	    sourceLodTargetCount = count > SIZE_MAX - sourceLodTargetCount ?
		SIZE_MAX : sourceLodTargetCount + count;
	    const int compactCount = source->getCompactInstanceCount();
	    const size_t logicalCount = compactCount > 0 ?
		static_cast<size_t>(compactCount) : count;
	    sourceLogicalOccurrenceCount = logicalCount >
		SIZE_MAX - sourceLogicalOccurrenceCount ? SIZE_MAX :
		sourceLogicalOccurrenceCount + logicalCount;
	}
	this->d->observeLodSourceLogicalOccurrenceCount(
	    sourceLogicalOccurrenceCount);
	budgetInputs.coldSingleOccurrence =
	    activeCost == 0 &&
	    !controller_lod_compact_inventory_incomplete(sources) &&
	    (this->d->lodConvergenceCandidateCount() == 1 ||
	     sourceLodTargetCount == 1);
	budgetInputs.hardDeadlinePresentation =
	    hardDeadlinePresentation != FALSE;
	budgetInputs.preserveActivePopulation =
	    this->d->lodPublicationScheduler.retainOccurrenceCuts() ||
	    retainedStaticPresentation;
	budgetInputs.structuralCoverageRepair =
	    this->d->lodStructuralRepair.active();
	budgetInputs.forceTerminal =
	    this->d->forceTerminalLodRefinement != FALSE;
	/* Zero visible cost is normally an incomplete cold-start observation.
	 * Once the dense visibility census is complete, however, it is an exact
	 * population in its own right.  Let a pending handoff run the retained
	 * allocator so it can publish the zero-cost certificate which retires the
	 * handoff, rather than repeatedly falling back to an empty ordinary pass. */
	budgetInputs.exactEmptyView =
	    this->d->lodCoveragePolicy.hasCompleteVisibleCount() &&
	    this->d->lodConvergenceCandidateCount() == 0;
	budgetInputs.releaseCutFloor =
	    this->d->lodInteractionSession.releaseCutFloorActive();
	budgetInputs.stablePresentationHandoff =
	    this->d->lodPresentationPolicy.handoffPending();
	budgetInputs.stablePresentationCostFloor = std::max(
	    this->d->lodPresentationPolicy.handoffCostFloor(),
	    std::max(
		this->d->lodStaticQualityTrial.acceptedPresentationCostFor(
		    this->d->admissionRevisionStamp()),
		this->d->lodStaticQualityTrial.constrainedPresentationBudgetFor(
		    this->d->admissionRevisionStamp())));
	if (controller_lod_trace_enabled("BOBOL_LOD_TRACE_PASS",
		this->d->lodViewRevision.value())) {
	    const BObolLodCapacitySearchCertificate &search =
		this->d->lodAdmissionEvidence.capacity().capacitySearch();
	    bu_log("BObol LoD admission input phase=%u candidate=%zu "
		   "samples_remaining=%u current_budget=%zu cursor=%d "
		   "cursor_refinement=%zu cursor_retained=%d "
		   "target_fps=%.3f hard_deadline=%d retain_cuts=%d "
		   "retained_static=%d\n",
		   static_cast<unsigned int>(search.phase()),
		   search.candidateBudget(), search.samplesRemaining(),
		   this->d->lodAdmissionEvidence.capacity().currentBudget(),
		   this->d->lodAdmissionCursor.initialized() ? 1 : 0,
		   this->d->lodAdmissionCursor.refinementRemaining(),
		   this->d->lodAdmissionCursor.retainedAdmission() ? 1 : 0,
		   targetFps, hardDeadlinePresentation ? 1 : 0,
		   this->d->lodPublicationScheduler.retainOccurrenceCuts() ? 1 : 0,
		   retainedStaticPresentation ? 1 : 0);
	}
	const BObolLodAdmissionPlan admissionPlan =
	    BObolLodAdmissionPlanner::plan(
		this->d->lodAdmissionEvidence, this->d->lodAdmissionCursor,
		this->d->admissionRevisionStamp(), budgetInputs);
	this->d->commitAdmissionPlan(admissionPlan);
	const BObolLodCapacityEvidence::Decision &budget =
	    admissionPlan.capacityDecision;
	if (this->d->lodStructuralRepair.active())
	    this->d->lodStructuralRepair.reserveCoverageCost(
		BObolLodAdmissionPlanner::structuralPerOccurrenceReservation(
		    budget.totalBudget, this->d->lodAdmissionCursor.activeCost(),
		    this->d->lodStructuralRepair.frontierCount()));
	/* An append-only database producer already publishes useful structural
	 * and minimum-mesh deltas.  Its momentarily idle mesh-service queue is
	 * not a complete scene population: running the global importance
	 * allocator after every append batch serializes discovery behind repeated
	 * O(scene) work and makes the HUD alternate BALANCING/REFINING.
	 *
	 * Once the compact inventory and current projected-demand census are
	 * complete, however, a small tail of expensive source jobs must not hold
	 * every available mesh at its incidental first-arrival cut.  Permit a
	 * provisional allocation at geometrically spaced population checkpoints.
	 * The ledger rate-limits interrupted attempts, while the settled predicate
	 * below remains the exclusive authority for final allocation and handoff. */
	const bool retainedAdmissionRequested =
	    budget.retainedAdmission &&
	    ((retainedPopulationSettled &&
	      !this->d->lodCoveragePolicy.demandCensusRequired()) ||
	     provisionalAllocationRequested);
	const bool retainAdmissionMode =
	    this->d->lodSubmissionIntent.retainedAdmissionForPass(
		retainedAdmissionRequested,
		this->d->lodSubmissionPass.active());
	/* A sparse unsatisfied-refinement plan is not a retained-recovery plan.
	 * Reusing it lets its first subset consume the complete upgrade allowance;
	 * the later all-occurrence pass then sees zero and normalizes everything
	 * else to minimum.  Give an idle mode transition an explicit plan epoch
	 * and restart at the first source.  Once that retained cursor starts, its
	 * mode is immutable until completion or explicit semantic invalidation. */
	if (retainAdmissionMode &&
	    !this->d->lodSubmissionIntent.retainedAdmission()) {
	    this->d->rewindLodSubmissionCursor();
	    this->d->lodSubmissionIntent.setRetainedAdmission(true);
	} else if (!retainAdmissionMode &&
	    this->d->lodSubmissionIntent.retainedAdmission()) {
	    this->d->rewindLodSubmissionCursor();
	    this->d->lodSubmissionIntent.setRetainedAdmission(false);
	    /* A sparse producer/recovery pass can temporarily own submission
	     * without changing the certified occurrence population.  Preserve the
	     * immutable certificate across that mode handoff; its revision, active
	     * plan, CAD-population, and resident-demand checks reject it if the pass
	     * actually changes any semantic input.  Clearing it eagerly caused a
	     * no-op delta to rebuild the same plan under the same input tuple. */
	}
	if (getenv("BOBOL_LOD_TRACE_BUDGET"))
	    bu_log("BObol LoD frame budget active_faces=%zu active_cost=%zu "
		   "minimum_cost=%zu "
		   "last_render_ms=%.3f smooth_render_ms=%.3f target_fps=%.3f "
		   "calibrated_mcost_s=%.3f total_cost=%zu "
		   "additional_cost=%zu%s\n",
		   activeFaces, activeCost, minimumActiveCost,
		   this->d->lastRenderTimeNanoseconds / 1000000.0,
		   this->d->smoothedRenderTimeNanoseconds / 1000000.0,
		   targetFps,
		   static_cast<double>(
		       calibratedCostPerSecond / 1000000.0L),
		   budget.totalBudget, budget.refinementBudget,
		   budget.totalBudget == SIZE_MAX ? " unbounded" : "");
    }

    /* Population settlement gates the start of a retained allocation above.
     * Once started, that allocation owns one complete bounded traversal.  A
     * suffix becoming resident during the traversal queues a successor; it
     * must not reinterpret the unconsumed tail as an ordinary first-come
     * pass. */
    const bool effectiveRetainedAdmission =
	this->d->lodAdmissionCursor.retainedAdmission() &&
	this->d->lodSubmissionIntent.retainedAdmission();

    /* The ordinary quiet path reaches the raster-stable tier through measured
     * 1.0 -> 0.75/0.5 -> 0.25 pixel admissions.  A deterministic terminal
     * caller has deliberately removed those capacity ceilings, so select the
     * same final physical target directly.  This remains view-dependent and
     * does not imply loading the hierarchy's full topology. */
    const BObolViewLodState *sceneLodState =
	this->d->viewAttachment->getViewLodState();
    const size_t sceneActiveFaces = sceneLodState ?
	sceneLodState->activeFaceCount() : 0;
    /* One admission plan owns a complete population census.  Reuse its frozen
     * currencies across every bounded compact window; rescanning all retained
     * occurrences here made a 150k scene spend roughly three quarters of its
     * CPU in point-proxy cost discovery instead of publishing geometry. */
    const size_t sceneActiveCost =
	this->d->lodAdmissionCursor.activeCost();
    const size_t sceneMinimumActiveCost =
	this->d->lodAdmissionCursor.minimumActiveCost();
    const SbBool retainedAllocationPass =
	effectiveRetainedAdmission &&
	!this->d->lodInteractionSession.active() ? TRUE : FALSE;
    float scenePixelError = this->d->forceTerminalLodRefinement ?
	std::min(this->d->lodTargetPixelError, 0.25f) :
	this->d->lodTargetPixelError;
    if (!this->d->lodForcedCut &&
	!retainedAllocationPass &&
	this->d->lodAdmissionEvidence.capacity().currentBudget() != SIZE_MAX &&
	this->d->lodAdmissionEvidence.capacity().currentBudget() > 0 &&
	sceneActiveCost > this->d->lodAdmissionEvidence.capacity().currentBudget()) {
	const long double over =
	    static_cast<long double>(sceneActiveCost) /
	    static_cast<long double>(this->d->lodAdmissionEvidence.capacity().currentBudget());
	scenePixelError *= static_cast<float>(std::sqrt(over));
    }

	/* Active motion uses the renderer's O(1) aggregate ceiling and leaves
     * occurrence cuts intact while zoom prefetches missing resident suffixes.
     * A complete minimax reallocation is stable-view policy: running it in
     * the first wheel callback blocked input for hundreds of milliseconds at
     * 50k leaves and duplicated work the quiet demand census must perform
     * against the final camera anyway. */
    if (retainedAllocationPass &&
	this->d->lodSubmissionSourceIndex == 0 &&
	this->d->lodSubmissionEntryOffset == 0) {
	const BObolLodCapacitySearchCertificate &capacitySearch =
	    this->d->lodAdmissionEvidence.capacity().capacitySearch();
	/* A bounded search owns a frozen numeric population domain from its first
	 * candidate through its terminal certificate.  Timing EMA updates are
	 * observations used by that search, not permission to manufacture another
	 * allocation under the same admission revision. */
	const bool capacitySearchOwnsAllowances =
	    capacitySearch.phase() !=
		BObolLodCapacitySearchCertificate::Phase::INACTIVE;
	const size_t activeProtectedFloorBudget =
	    this->d->lodAdmissionEvidence.capacity().
		retainedQualityFloorBudget();
	size_t maximumProtectedBudget =
	    std::max(this->d->lodAdmissionEvidence.capacity().currentBudget(),
		activeProtectedFloorBudget);
	size_t maximumMarginalBudget = maximumProtectedBudget;
	if (!this->d->lodInteractionSession.active() &&
	    !capacitySearchOwnsAllowances &&
	    !this->d->lodAdmissionEvidence.capacity().retainedQualityFloorRejected() &&
	    this->d->lodStableCalibratedRenderCostPerSecond > 0.0L) {
	    const long double hardQualityFps =
		static_cast<long double>(
		    this->d->prominentQualityTargetFps());
	    const long double affordable = hardQualityFps > 0.0L ?
		this->d->lodStableCalibratedRenderCostPerSecond * 0.80L /
		    hardQualityFps : 0.0L;
	    const size_t hardQualityBudget =
		affordable >= static_cast<long double>(SIZE_MAX) ? SIZE_MAX :
		(affordable > 0.0L ? static_cast<size_t>(affordable) : 0);
	    maximumProtectedBudget = std::max(
		maximumProtectedBudget, hardQualityBudget);
	    /* A complete mesh-first profile has already bounded source count,
	     * encoded bytes, largest asset, and aggregate working set.  Let its
	     * ordinary marginal tail use the same one-shot static allowance as an
	     * atomic prominent floor.  Restricting that allowance to prominent
	     * candidates can leave a handful of inexpensive ordinary cuts below
	     * pixel demand with no legal successor, even though their completed
	     * frame fits the retained static-image contract. */
	    if (meshFirstSceneSafe)
		maximumMarginalBudget = std::max(
		    maximumMarginalBudget, hardQualityBudget);
	}
	/* The atomic protected floor may be larger than the measured static-frame
	 * allowance even though many valuable marginal improvements fit.  During
	 * the bounded static phase, let the occurrence-local allocator spend that
	 * allowance instead of falling back to the ordinary quiet-frame budget.
	 * After a rejected floor, the same path keeps the floor disabled while the
	 * deadline ceiling prevents a retry of the failed population. */
	if (!this->d->lodInteractionSession.active() &&
	    !capacitySearchOwnsAllowances &&
	    BObolLodAdmissionPlanner::marginalStaticCapacityAllowed(
		this->d->lodStaticQualityTrial.inProgress(),
		this->d->lodStaticQualityTrial.capacityRejected(),
		this->d->lodAdmissionEvidence.capacity().retainedQualityFloorRejected()) &&
	    this->d->lodStableCalibratedRenderCostPerSecond > 0.0L) {
	    constexpr long double staticMarginalSafetyFactor = 0.80L;
	    const long double hardQualityFps =
		static_cast<long double>(this->d->staticQualityTargetFps());
	    const long double affordable = hardQualityFps > 0.0L ?
		this->d->lodStableCalibratedRenderCostPerSecond *
		    staticMarginalSafetyFactor / hardQualityFps : 0.0L;
	    size_t safeBudget =
		affordable >= static_cast<long double>(SIZE_MAX) ? SIZE_MAX :
		(affordable > 0.0L ? static_cast<size_t>(affordable) : 0);
	    const size_t deadlineCeiling =
		this->d->lodAdmissionEvidence.capacity().
		    staticDeadlineCapacityCeiling();
	    safeBudget = BObolLodAdmissionPlanner::capBudgetAtDeadlineCeiling(
		safeBudget, deadlineCeiling);
	    maximumMarginalBudget = std::max(maximumMarginalBudget, safeBudget);
	}
	size_t protectedFloorBudget = 0;
	uint64_t protectedFloorIdentity = 0;
	const int64_t retainedAllocationStarted = bu_gettime();
	BObolViewLodState *retainedViewState =
	    this->d->viewAttachment->getViewLodState();
	BObolRetainedAllocationInputs inputs;
	inputs.sources = &sources;
	inputs.viewState = retainedViewState;
	/* Charge retained work outside occurrence-local allocation, including
	 * compact progressive cuts selected by the bounded source pass.  Deriving
	 * this value from a completed frame feeds point aggregation and renderer
	 * ceilings back into the next allocation key.  View state updates total and
	 * managed occurrence cost together, so their difference stays invariant as
	 * this plan changes active cuts.  Compact-cut mutations invalidate coverage,
	 * preventing the certificate from outliving a real external-cost change. */
	inputs.externalPresentationCost = retainedViewState ?
	    retainedViewState->allocationUnmanagedRenderCost() : 0;
	inputs.sceneBudget = this->d->lodAdmissionEvidence.capacity().currentBudget();
	inputs.maximumMarginalBudget = maximumMarginalBudget;
	const bool protectedFloorEligibleForSearch =
	    capacitySearch.phase() ==
		BObolLodCapacitySearchCertificate::Phase::INACTIVE ||
	    capacitySearch.goal() ==
		BObolLodCapacitySearchCertificate::Goal::STATIC;
	inputs.allowProtectedFloor = !this->d->lodInteractionSession.active() &&
	    protectedFloorEligibleForSearch &&
	    !this->d->lodAdmissionEvidence.capacity().retainedQualityFloorRejected() &&
	    this->d->lodPresentationPolicy.
		handoffReconciliationBudget() == 0;
	inputs.maximumProtectedBudget = inputs.allowProtectedFloor ?
	    maximumProtectedBudget : 0;
	if (presentationReconciliationBudget)
	    inputs.setPresentationReconciliationBudget(
		presentationReconciliationBudget);
	inputs.revisionStamp = this->d->admissionRevisionStamp();
    inputs.residentAdmissionRevision =
	bobol_retained_allocation_resident_admission_revision(
	    retainedViewState, this->d->lodService ?
		this->d->lodService->residentMeshAdmissionRevision() : 0);
	inputs.pointProxyPixelThreshold =
	    this->d->lodPresentationPointProxyPixelThreshold;
	BObolRetainedAllocationResult allocation;
	const uint64_t allocationSliceMicroseconds = retainedViewState &&
	    retainedViewState->cadMeshPayloadCount() > 4096 &&
	    !this->d->forceTerminalLodRefinement ? 3000 : 0;
	/* A completed allocation is an immutable plan for its exact inputs.  A
	 * measured-frame barrier may request another application pass without
	 * changing any of those inputs.  Re-running minimax in that case is both
	 * O(scene) waste and numerically unsafe near a discrete budget boundary:
	 * a few equal-value cuts can alternate between two equally affordable
	 * plans forever.  Reapply the already committed plan until its occurrence
	 * cuts are unchanged; population, residency, budget, or policy mutations
	 * invalidate this certificate explicitly below. */
	const BObolRetainedAllocationResult &priorAllocation =
	    this->d->lodRetainedAllocationCertificate;
	const bool reuseCommittedSerial = retainedViewState &&
	    priorAllocation.allocationPlanSerial != 0 &&
	    priorAllocation.allocationPlanSerial ==
		retainedViewState->activeCadAllocationPlan();
	const bool reuseAllocationInputs =
	    priorAllocation.inputKey() == inputs.inputKey() ||
	    priorAllocation.pixelDemandInputEquivalent(inputs);
	const bool reuseCommittedAllocation = reuseCommittedSerial &&
	    reuseAllocationInputs;
	const bool allocationPopulationCurrent = retainedViewState &&
	    priorAllocation.allocationPlanSerial != 0 &&
	    retainedViewState->cadAllocationPlanCoversCurrentPopulation(
		priorAllocation.allocationPlanSerial,
		inputs.viewRevision(), inputs.policyRevision(),
		priorAllocation.fixedCadPresentationCost);
	const bool reuseCoveredAllocation = reuseCommittedAllocation &&
	    allocationPopulationCurrent;
	BObolRetainedAllocationStatus allocationStatus;
	if (reuseCoveredAllocation) {
	    allocation = priorAllocation;
	    allocationStatus = BOBOL_RETAINED_ALLOCATION_COMPLETE;
	} else {
	    allocationStatus = bobol_retained_allocation_advance(
		this->d->lodRetainedAllocationTransaction, inputs,
		allocationSliceMicroseconds, allocation);
	}
	if (controller_lod_trace_enabled("BOBOL_LOD_TRACE_PASS",
		this->d->lodViewRevision.value())) {
	    static std::atomic<unsigned int> allocationTraceCount(0);
	    const unsigned int traceIndex = allocationTraceCount.fetch_add(1);
	    if (traceIndex < 256)
		bu_log("BObol LoD retained allocation status=%u reused=%d "
		       "serial_current=%d inputs_current=%d population_current=%d "
		       "budget=%zu/%zu marginal=%zu/%zu protected=%zu/%zu "
		       "allow_protected=%d/%d external=%zu/%zu "
		       "selected=%zu demand=%zu unresolved=%zu "
		       "point_threshold=%.3f/%.3f resident_admission=%llu/%llu "
		       "plan=%llu active_plan=%llu "
		       "search_phase=%u search_goal=%u floor_rejected=%d "
		       "trial_rejected=%d reconciliation=%zu "
		       "view=%llu policy=%llu\n",
		       static_cast<unsigned int>(allocationStatus),
		       reuseCoveredAllocation ? 1 : 0,
		       reuseCommittedSerial ? 1 : 0,
		       reuseAllocationInputs ? 1 : 0,
		       allocationPopulationCurrent ? 1 : 0,
		       inputs.sceneBudget, priorAllocation.requestedSceneBudget,
		       inputs.maximumMarginalBudget,
		       priorAllocation.maximumMarginalBudget,
		       inputs.maximumProtectedBudget,
		       priorAllocation.maximumProtectedBudget,
		       inputs.allowProtectedFloor ? 1 : 0,
		       priorAllocation.allowProtectedFloor ? 1 : 0,
		       inputs.externalPresentationCost,
		       priorAllocation.externalPresentationCost,
		       allocation.selectedPresentationCost,
		       allocation.pixelDemandPresentationCost,
		       allocation.unresolvedViewDependentPayloadCount,
		       static_cast<double>(inputs.pointProxyPixelThreshold),
		       static_cast<double>(
			   priorAllocation.pointProxyPixelThreshold),
		       static_cast<unsigned long long>(
			   inputs.residentAdmissionRevision),
		       static_cast<unsigned long long>(
			   priorAllocation.residentAdmissionRevision),
		       static_cast<unsigned long long>(
			   allocation.allocationPlanSerial),
		       static_cast<unsigned long long>(retainedViewState ?
			   retainedViewState->activeCadAllocationPlan() : 0),
		       static_cast<unsigned int>(capacitySearch.phase()),
		       static_cast<unsigned int>(capacitySearch.goal()),
		       this->d->lodAdmissionEvidence.capacity().
			   retainedQualityFloorRejected() ? 1 : 0,
		       this->d->lodStaticQualityTrial.capacityRejected() ? 1 : 0,
		       presentationReconciliationBudget,
		       static_cast<unsigned long long>(inputs.viewRevision()),
		       static_cast<unsigned long long>(inputs.policyRevision()));
	}
	if (allocationStatus == BOBOL_RETAINED_ALLOCATION_PENDING ||
	    allocationStatus == BOBOL_RETAINED_ALLOCATION_STALE) {
	    /* Preserve the prior coherent presentation while this unpublished
	     * plan advances.  The ordinary progressive pump owns the timer edge;
	     * no render is needed merely to calculate another slice. */
	    this->d->lodSubmissionPass.activate();
	    this->markProgressiveWorkPending();
	    return 0;
	}
	if (allocationStatus == BOBOL_RETAINED_ALLOCATION_FAILED) {
	    this->d->lodRetainedAllocationTransaction.reset();
	    this->d->lodRetainedAllocationCertificate =
		BObolRetainedAllocationResult();
	    append_controller_lod_diagnostic(
		this->d->lastLodDiagnostics, SbString("retained-allocation"),
		"unable to reserve the bounded stable-view allocation plan; "
		"using the conservative scalar quality floor");
	} else if (allocation.unresolvedViewDependentPayloadCount > 0) {
	    /* Allocation is downstream of the current-view projection census.  A
	     * policy edge can invalidate those stamps without removing the useful
	     * retained meshes.  Keep the typed refresh frontier across bounded
	     * source windows, but not as a valid presentation certificate.  Accepting
	     * the partial population would starve the source pass; discarding it
	     * would rescan the scene merely to rediscover the same stale records.
	     *
	     * The current retained pass consumes projectionRefreshPlans below.  Its
	     * result cannot itself be the terminal allocation: it was calculated
	     * before those payloads acquired current projection evidence.  Preserve
	     * one explicit successor obligation so the completed refresh pass is
	     * followed by exactly one allocation over the refreshed population.
	     * Without this edge, a large visibility-only redraw can retire the
	     * mechanical pass with every queue empty while the controller still has
	     * no current terminal-quality certificate. */
	    this->d->lodRetainedAllocationCertificate = allocation;
	    /* COMPLETE freezes a transaction's discovery result.  The payload
	     * refresh does not change the allocator input key, so retaining this
	     * object would replay the same refresh request instead of discovering
	     * the newly current projections.  The typed frontier above remains the
	     * durable request; retire only its completed discovery transaction. */
	    this->d->lodRetainedAllocationTransaction.reset();
	    this->d->lodPlanningObligations.
		requestExactVisibilityReallocation();
	} else {
	    /* A discovery-time pressure sample may raise the point threshold
	     * before the complete retained population is known.  Once the allocator
	     * and an exact renderer census prove that no occurrence can use that
	     * representation, canonicalize the inert control immediately.  The
	     * allocation alone sees only mesh-backed candidates; resetting while
	     * structural fallbacks are aggregated re-exposes those boxes and
	     * restarts the same structural-distribution transaction indefinitely. */
	    BObolViewLodState::CadStructuralProjectionHistogram
		structuralProjection;
	    const bool exactStructuralProjection = retainedViewState &&
		retainedViewState->lastCadStructuralProjectionHistogram(
		    structuralProjection);
	    const size_t terminalFailureCount = retainedViewState ?
		retainedViewState->cadOccurrenceTerminalFailureCount() : 0;
	    if (BObolLodAdmissionPlanner::pointProxyThresholdInert(
		    allocation.pointProxyCandidateCount,
		    exactStructuralProjection,
		    structuralProjection.visibleCount, terminalFailureCount) &&
		this->d->lodPresentationPointProxyPixelThreshold > 1.01f) {
		this->d->publishCadPointProxyThreshold(
		    BObolViewController::Impl::
			POINT_PROXY_PIXEL_THRESHOLD_MINIMUM);
		this->d->applyAdmissionEvidenceAction(
		    BObolLodAdmissionPlanner::EvidenceAction::RESET_POINT_PROXY);
		this->d->lodPointQualityPhase.reset();
		allocation.pointProxyPixelThreshold = 1.0f;
		this->d->lodRetainedAllocationTransaction.reset();
	    }
	    this->d->lodRetainedAllocationCertificate = allocation;
	    protectedFloorBudget = allocation.protectedFloorBudget;
	    protectedFloorIdentity = allocation.protectedFloorIdentity;
	    if (!reuseCoveredAllocation &&
		getenv("BOBOL_LOD_TRACE_ALLOCATOR") &&
		this->d->lodRetainedAllocationTransaction)
		bobol_retained_allocation_trace(
		    this->d->lodRetainedAllocationTransaction);
	}
	const int64_t retainedAllocationCompleted = bu_gettime();
	const int64_t retainedAllocationElapsed =
	    retainedAllocationCompleted >= retainedAllocationStarted ?
		retainedAllocationCompleted - retainedAllocationStarted : 0;
	const bool allocationSucceeded =
	    allocationStatus != BOBOL_RETAINED_ALLOCATION_FAILED &&
	    allocation.unresolvedViewDependentPayloadCount == 0;
	if (allocationSucceeded)
	    this->d->lodAvailabilityLedger.completeProvisionalAllocation(
		provisionalInputs);
	this->d->lodFrameBudget.rememberRetainedQuality(
	    allocationSucceeded ? allocation.maximumNormalizedError :
		std::numeric_limits<double>::infinity(),
	    allocationSucceeded ? allocation.maximumProjectedErrorPixels :
		std::numeric_limits<double>::infinity(),
	    this->d->lodViewRevision.value(), this->d->lodPolicyRevision.value(),
	    this->d->lodPresentationPointProxyPixelThreshold);
	this->d->setRetainedQualityFloor(
	    protectedFloorBudget, protectedFloorIdentity, sceneActiveCost,
	    sceneMinimumActiveCost);
	if (getenv("BOBOL_LOD_TRACE_BUDGET") ||
	    getenv("BOBOL_LOD_TRACE_ALLOCATOR"))
	    bu_log("BObol LoD retained importance ceiling=%.6f "
		   "budget=%zu selected=%zu certified=%zu "
		   "marginal_limit=%zu protected_limit=%zu reused=%d "
		   "elapsed_us=%lld\n",
		   this->d->lodFrameBudget.
		       maximumNormalizedError(),
		   this->d->lodAdmissionEvidence.capacity().currentBudget(),
		   this->d->lodRetainedAllocationCertificate.
		       selectedPresentationCost,
		   this->d->lodRetainedAllocationCertificate.
		       certifiedPresentationBudget,
		   maximumMarginalBudget,
		   inputs.effectiveMaximumProtectedBudget(),
		   reuseCoveredAllocation ? 1 : 0,
		   static_cast<long long>(retainedAllocationElapsed));
    }
    SbBool boundedScenePass = FALSE;
    /* The time allowance belongs to the complete controller pump, not to
     * each database source.  Giving every source a fresh allowance allowed
     * a multi-source scene to hold the owner thread for tens of milliseconds
     * even though every individual action honored its local deadline. */
    const uint64_t submissionPassTimeLimitMicroseconds =
	this->d->forceTerminalLodRefinement ? 0 :
	(this->d->lodInteractionSession.active() ? 3000 : 8000);
    const int64_t submissionPassStarted = bu_gettime();
    if (!this->d->lodInteractionSession.active() &&
	this->d->lodPublicationScheduler.visibilityCensusDeferred()) {
	/* The motion fast path may have advanced the source cursor to its end
	 * without projecting any occurrences.  Start the first quiet pass from
	 * the beginning and discard any partial coverage counters so its terminal
	 * denominator belongs wholly to this camera. */
	this->d->rewindLodSubmissionCursor();
	this->d->lodCoveragePolicy.clearPassCounters();
	this->d->lodPublicationScheduler.completeVisibilityCensus();
    }
    for (size_t i = this->d->lodSubmissionSourceIndex;
	 i < sources.size();) {
	if (submissionPassTimeLimitMicroseconds) {
	    const int64_t elapsed = bu_gettime() - submissionPassStarted;
	    if (elapsed >= 0 && static_cast<uint64_t>(elapsed) >=
		    submissionPassTimeLimitMicroseconds)
		break;
	}
	const size_t capacity = service->availableResultTaskCapacity();
	if (!capacity) {
	    break;
	}
	SoBRLDatabaseSource *source = sources[i];
	if (!source) {
	    this->d->positionLodSubmissionCursor(++i);
	    continue;
	}
	if (this->d->lodSubmissionDelta.active() &&
	    !this->d->lodSubmissionDelta.targets(source)) {
	    this->d->positionLodSubmissionCursor(++i);
	    continue;
	}
	/* A compact source records its source-backed PoP requests explicitly,
	 * making absence authoritative and cheap to test.  Non-compact sources
	 * may still contain direct SoBRLMeshShape children whose request
	 * metadata is owned by the shape, so let the submit action inspect those
	 * sources.  This preserves the custom scene-node boundary
	 * without rescanning terminal compact analytic meshes on every view. */
	if (source->hasCompactInstanceIndex() &&
	    !source->hasDisplayLodTargets()) {
	    this->d->positionLodSubmissionCursor(++i);
	    continue;
	}

	struct db_i *dbip = source->getDatabase();
	if (!dbip) {
	    append_controller_lod_diagnostic(this->d->lastLodDiagnostics,
					     source->path.getValue(),
					     "database source has no database for LoD submission");
	    this->d->positionLodSubmissionCursor(++i);
	    continue;
	}

	BObolViewLodState *viewLodState =
	    this->d->viewAttachment->getViewLodState();
	const size_t sourceMeshRequests =
	    source->getDisplayMeshLodRequestCount();
	const size_t sourceLodTargets = source->getDisplayLodTargetCount();
	/*
	 * Rotation/translation deliberately keeps existing per-occurrence
	 * prefixes.  When every current source-backed mesh occurrence already
	 * has a mesh payload, the renderer's bounded prepared-frame refresh
	 * handles exact frustum visibility and there is no LoD work to discover.
	 * The quiet policy revision performs the new-view pixel-exact pass;
	 * inventory deltas and incomplete coverage always use the normal path.
	 */
	const SbBool scaleInteraction =
	    this->d->lodViewDemandPolicy.scaleChangingInteraction(
		this->d->lodInteractionSession.active() != FALSE) ? TRUE : FALSE;
	const SbBool poseOnlyFullyResident =
	    this->d->lodInteractionSession.active() &&
	    !scaleInteraction &&
	    !this->d->lodSubmissionDelta.active() &&
	    sourceMeshRequests > 0 && viewLodState &&
	    viewLodState->cadMeshPayloadCountForSource(source) >=
		sourceMeshRequests;
	if (poseOnlyFullyResident) {
	    /* Reusing the retained presentation during motion is intentionally
	     * O(1), but resident payload count is not a visibility census.  One
	     * shared mesh payload may represent several visible occurrences, and
	     * point aggregation may leave other visible occurrences without a mesh
	     * payload at all.  Substituting that count for projected visibility let
	     * a pose-only frame publish a false terminal proof (709 resident Generic
	     * Twin payloads versus 1235 visible occurrences) and made exact-view
	     * history quality depend on timing.
	     *
	     * Keep the responsive retained frame, leave coverage active, and let the
	     * first quiet policy pass perform the authoritative camera census before
	     * convergence or quality history can become terminal. */
	    this->d->lodPublicationScheduler.deferVisibilityCensus();
	    this->d->positionLodSubmissionCursor(++i);
	    continue;
	}

	SoBRLMeshLodSubmitAction action;
	action.setService(service);
	action.setDatabase(dbip, controller_database_id(dbip),
			   source->sourceRevision.getValue());
	action.setViewInfo(&view);
	/* Motion-time pixel error is a presentation response, not a residency
	 * target.  During zoom, keep requesting at least the ordinary one-pixel
	 * physical demand so workers can read the needed suffix while input is
	 * still arriving.  The aggregate cost allocator and renderer ceiling below
	 * remain authoritative over which resident cut is exposed in a frame.
	 * Without this split, a retained mesh was merely magnified at the 3-4 pixel
	 * interaction target and then walked through several blocky prefixes only
	 * after button-up. */
	const float residentPixelError = scaleInteraction ?
	    std::min(scenePixelError, 1.0f) : scenePixelError;
	action.setViewVolume(&lodViewVolume, residentPixelError);
	action.setPointProxyPixelThreshold(
	    this->d->lodPresentationPointProxyPixelThreshold);
	action.setAllowTerminalMeshAdmission(
	    meshFirstSceneSafe ? TRUE : FALSE);
	/* Source/inventory discovery already supplied a leaf proxy.  Complete the
	 * useful-coverage census without launching one PoP build per visible leaf;
	 * a fresh budgeted quality pass follows immediately.  A zoom census keeps
	 * existing cuts and is therefore not structural-only.  A sole normal PoP
	 * source can publish its globally classified preview while persistence
	 * continues; multi-leaf scenes still establish their complete structural
	 * frontier first. */
	const SbBool globalColdPreview =
	    (meshFirstSceneSafe ||
	     controller_lod_global_preview_requested(sourceLodTargets)) ?
		TRUE : FALSE;
	size_t presentedSubpixelOccurrences = 0;
	size_t presentedStructuralBoxes = 0;
	const bool exactStructuralPresentation = viewLodState &&
	    viewLodState->lastCadPresentationFrameExact() &&
	    viewLodState->lastCadPresentationOccurrenceCoverage(
		presentedSubpixelOccurrences, presentedStructuralBoxes);
	const size_t terminalOccurrenceFailures = viewLodState ?
	    viewLodState->cadOccurrenceTerminalFailureCount() : 0;
	const bool deferStructuralFallbackAdmission =
	    BObolLodAdmissionPlanner::structuralFallbackAdmissionDeferred(
		!this->d->lodInteractionSession.active(),
		this->d->lodCoveragePolicy.coverageComplete(),
		exactStructuralPresentation, presentedStructuralBoxes,
		terminalOccurrenceFailures, globalColdPreview,
		this->d->lodStructuralRepair.active());
	const bool demandRefinementAllowed =
	    this->d->lodCoveragePolicy.demandRefinementAllowed(
		this->d->lodViewDemandPolicy.demandRefreshActive());
	const SbBool structuralCoverageOnly =
	    BObolLodAdmissionPlanner::structuralCoverageOnly(
		this->d->forceTerminalLodRefinement != FALSE,
		this->d->lodCoveragePolicy.active(),
		demandRefinementAllowed,
		globalColdPreview != FALSE,
		deferStructuralFallbackAdmission) ?
		TRUE : FALSE;
	action.setStructuralCoverageOnly(
	    this->d->lodSubmissionIntent.presentationRepair() ? FALSE :
	    structuralCoverageOnly);
	action.setStructuralPresentationRepair(
	    (this->d->lodStructuralRepair.active() ||
	     this->d->lodSubmissionIntent.presentationRepair()) ? TRUE : FALSE);
	action.setStructuralTerminalProxy(
	    this->d->lodStructuralRepair.terminalProxy() ? TRUE : FALSE);
	action.setPointRelaxationPreload(
	    this->d->lodStructuralRepair.active() &&
	    this->d->lodStructuralRepair.pointRelaxationPending() ?
		TRUE : FALSE);
	if (this->d->lodStructuralRepair.active())
	    action.setStructuralCoverageCostReservation(
		this->d->lodStructuralRepair.coverageCostReservation());
	action.setSelectedOccurrenceCount(selectedOccurrenceCount);
	action.setGeneration(generation);
	action.setRevisions(this->d->lodViewRevision.value(),
	    this->d->lodPolicyRevision.value());
	action.setRefreshMissing(refreshMissing);
    action.setReset(resetExisting);
	action.setViewLodState(viewLodState);
	action.setProjectedDemandCache(&this->d->lodProjectedDemandCache);
	action.setRefinementCutCeiling(
	    this->d->lodInteractionSession.active() ?
		this->d->lodInteractiveProgressiveCeiling : -1);
	/* Coarsening a retained prefix only changes the draw count/snap level;
	 * it does not rebuild or reread the mesh.  Permit it during motion so a
	 * previously settled, expensive cut cannot pin interactive FPS. */
	const SbBool scaleDemandChanged =
	    (!this->d->lodInteractionSession.active() &&
	     !this->d->lodPublicationScheduler.retainOccurrenceCuts()) ||
	    scaleInteraction;
	/*
	 * A pose-only interaction already has the assembly-wide render ceiling
	 * as its instantaneous FPS control.  Rewriting hundreds of retained
	 * occurrence cuts underneath that same ceiling cannot reduce submitted
	 * geometry, but it invalidates the prepared command record and turns
	 * rotation into repeated 40-50 ms rebuilds.  Preserve the resident
	 * per-occurrence cuts until zoom, stable view allocation, or later
	 * memory compaction genuinely requires them to change.
	 */
	const SbBool applyRetainedAdmission = retainedAllocationPass;
	/* Keep occurrence cuts monotonic throughout active camera input.  The
	 * renderer-wide ceiling is the O(1), reversible FPS control; rewriting
	 * every retained cut on each wheel event causes visible regression and
	 * invalidates prepared commands.  A quiet scale pass may move directly to
	 * its new pixel target, but a presentation handoff by itself is not
	 * retained-admission authority.  Only explicit recovery or measured
	 * overload may force a broad downgrade. */
	action.setAllowCutDowngrade(
	    BObolLodAvailabilityScheduler::
		presentationCutDowngradeAllowed(
		    this->d->lodInteractionSession.active() != FALSE,
		    this->d->lodInteractionSession.gestureActive() != FALSE,
		    this->d->lodAvailabilityLedger.residencyDrainActive(),
		    scaleDemandChanged != FALSE,
		    applyRetainedAdmission != FALSE));
	/* Pose-only orthographic interaction preserves every existing prefix while
	 * the camera is moving.  Once the view is quiet, however, a newly visible
	 * occurrence still has to reach its current projected demand, and a
	 * measured overload recovery must be able to spend the stable budget after
	 * its coherent cheaper cut is presented.  Treating "preserve existing" as
	 * "forbid every upward retarget" left Hubble at its minimum PoP prefixes
	 * after a rotation even though the resident data and quiet budget could
	 * afford the pre-motion quality.  Downgrade permission above remains the
	 * independent guard which prevents pose changes from needlessly making an
	 * already useful cut coarser. */
	const SbBool retainedRefinementAllowed =
	    (this->d->forceTerminalLodRefinement ||
	     !this->d->lodInteractionSession.active() || scaleDemandChanged) &&
	    !this->d->lodAvailabilityLedger.residencyDrainActive() &&
	    !this->d->lodPresentationTransaction.barrierPending() ? TRUE : FALSE;
	action.setAllowRetainedRefinement(retainedRefinementAllowed);
	/* A Schmitt boundary is useful while successive input events perturb the
	 * projection by fractions of a pixel.  It must not redefine the quiet
	 * view's convergence target: the first post-gesture pass recomputes the
	 * exact producer cut and either presents it or records genuine budget /
	 * residency debt. */
	action.setCutHysteresisEnabled(
	    this->d->lodInteractionSession.active());
	/* Once coverage is proven, residency follows pixel demand independently
	 * of the calibrated draw allowance.  This applies during zoom and during
	 * quiet warm-cache convergence: one worker read may append the complete
	 * demanded immutable suffix while the currently affordable cut remains on
	 * screen.  Working-set and resident-byte admission remain authoritative. */
    const SbBool quietCoveredPrefetch =
	!this->d->lodInteractionSession.active() &&
	this->d->lodCoveragePolicy.coverageComplete() ? TRUE : FALSE;
    action.setAllowResidentPrefetch(
	    (scaleInteraction || quietCoveredPrefetch) &&
	    !this->d->lodPresentationTransaction.barrierPending() ? TRUE : FALSE);
	const bool residentAdmissionRetry =
	    this->d->lodPlanningObligations.residentAdmissionRetryPending();
	action.setAllowResidentPrefetchPastAllocation(
	    BObolLodAvailabilityScheduler::
		residentPrefetchPastAllocationAllowed(
		    scaleInteraction != FALSE, residentAdmissionRetry));
	const SbBool representationRefinementAllowed =
	    (scaleDemandChanged || residentAdmissionRetry) &&
	    !this->d->lodAvailabilityLedger.residencyDrainActive() &&
	    !this->d->lodPresentationTransaction.barrierPending() ? TRUE : FALSE;
	action.setAllowRepresentationRefinement(
	    representationRefinementAllowed);
	/* A calibrated face budget governs richness above the minimum drawable
	 * mesh floor.  Returning a visible resident PoP payload to its box is
	 * both a visual regression and a false economy: the renderer can batch
	 * tiny minimum prefixes into the aggregate point channel without
	 * discarding the useful retained asset. */
	action.setPreserveMeshCoverage(TRUE);
	size_t refinementBudget = this->d->lodAdmissionCursor.refinementRemaining();
	/* Structural proxies occupy the same view while their first useful mesh
	 * replacements are planned, but they are not retained mesh population.
	 * Charging their estimated draw cost against the only initial-mesh
	 * allowance can reduce that allowance to zero and leave a cold view at
	 * boxes forever.  Admit one bounded replacement wave from the current
	 * scene allowance; normal result publication and the next measured frame
	 * immediately return to the ordinary refinement remainder. */
	const SbBool structuralReplacementBootstrap =
	    refinementBudget == 0 &&
	    viewLodState && this->getActiveLodMeshPayloadCount() == 0 &&
	    !this->d->lodStructuralRepair.active();
	if (structuralReplacementBootstrap)
	    refinementBudget = std::min(
		this->d->lodAdmissionEvidence.capacity().currentBudget(),
		BObolLodCapacityEvidence::singleOccurrenceBootstrapBudget());
	action.setRefinementCostBudget(refinementBudget);
	if (this->d->lodAdmissionCursor.singleOccurrenceBootstrap())
	    action.setInitialProviderCostBudget(
		this->d->lodAdmissionCursor.refinementRemaining());
	if (this->d->lodFrameBudget.discreteTrialAvailable()) {
	    size_t discreteAllowance =
		BObolLodQualityPolicy::discreteTrialOverBudgetAllowance(
		    sceneActiveCost,
		    this->d->lodAdmissionEvidence.capacity().currentBudget());
	    action.setOneOverBudgetRefinementLimit(discreteAllowance);
	}
	/* Every bounded window owns a disjoint part of the pinned occurrence
	 * plan and consumes from this carried scene-wide remainder.  The action
	 * deliberately skips its full priority recovery when a finite window is
	 * configured, avoiding an O(scene size) input stall. */
	if (applyRetainedAdmission)
	    action.setRetainedSceneUpgradeCostBudget(
		this->d->lodAdmissionCursor.retainedAdmissionRemaining());
	if (applyRetainedAdmission)
	    action.setRetainedSceneMaximumNormalizedError(
		this->d->lodFrameBudget.
		    maximumNormalizedError());
	action.setSubmissionTaskLimit(capacity);
	/* Planning and request construction execute on the host thread.  Give
	 * this source only the remainder of the pump-wide allowance. */
	/* The Qt host deliberately spaces ordinary progressive pumps by one
	 * 16 ms event-loop interval.  Applying the same 3 ms planning slice to a
	 * quiet many-leaf view leaves the worker pool empty for most of that
	 * interval: a 50k warm-cache scene then spends more wall time waiting for
	 * the next owner-thread planning slice than reading or publishing meshes.
	 *
	 * Preserve the short motion slice, where input latency is the primary
	 * contract.  A quiet view may spend a bounded 8 ms slice filling
	 * the already byte- and result-bounded service queue.  This does not admit
	 * additional memory or rendering work; the service working-set governor,
	 * result reservations, scene budget, and presentation deadline remain the
	 * independent authorities.  Offline callers continue to request an
	 * unbounded deterministic slice explicitly. */
	uint64_t sourceSubmissionTimeLimitMicroseconds = 0;
	if (submissionPassTimeLimitMicroseconds) {
	    const int64_t elapsed = bu_gettime() - submissionPassStarted;
	    const uint64_t consumed = elapsed > 0 ?
		static_cast<uint64_t>(elapsed) : 0;
	    sourceSubmissionTimeLimitMicroseconds =
		consumed < submissionPassTimeLimitMicroseconds ?
		submissionPassTimeLimitMicroseconds - consumed : 1;
	}
	action.setSubmissionTimeLimit(
	    sourceSubmissionTimeLimitMicroseconds);
	/* Never make a complete many-leaf projection/sort one GUI operation.
	 * Initial mesh coverage has no user-visible ordering contract; consume
	 * compact-index order in bounded waves and project each occurrence
	 * against the newest camera when its wave is reached.  Already-retained
	 * payloads are independently re-admitted by screen priority above, so
	 * coarsening still protects the visibly important population.
	 *
	 * This applies to quiet views too.  The former "stable full sort" reached
	 * 66 ms at only 14k leaves and would exceed 200 ms at 50k, making console
	 * input and renewed motion wait behind an LoD planning frame. */
	static const size_t quietCompactWave = 2048;
	static const size_t interactiveCompactWave = 512;
	const size_t compactWave = this->d->lodInteractionSession.active() ?
	    interactiveCompactWave : quietCompactWave;
	const int compactCount = source->getCompactInstanceCount();
	const SbBool boundedLargeCompact =
	    compactCount > static_cast<int>(compactWave) ?
	    TRUE : FALSE;
	if (boundedLargeCompact)
	    boundedScenePass = TRUE;
	BObolLodColdPreviewPolicy::Inputs coldPreviewInputs;
	coldPreviewInputs.structuralCoverageOnly =
	    structuralCoverageOnly != FALSE;
	coldPreviewInputs.boundedSource = boundedLargeCompact != FALSE;
	coldPreviewInputs.quietView =
	    this->d->lodInteractionSession.active() == FALSE;
	coldPreviewInputs.ordinaryDensePass =
	    !this->d->lodSubmissionDelta.active() &&
	    !this->d->lodStructuralRepair.active() &&
	    !this->d->lodSubmissionIntent.presentationRepair() &&
	    !applyRetainedAdmission;
	const BObolLodGenerationWorkStatus coldPreviewGenerationWork =
	    service->generationWorkStatus(generation);
	/* Apply a completed preview before opening another one so the current
	 * presentation and render allowance remain authoritative.  An active
	 * shared-producer lease is not itself a publication barrier: count its
	 * producer below and refill the other bounded preview slot when idle. */
	coldPreviewInputs.resultPublicationPending =
	    coldPreviewGenerationWork.queuedResults != 0;
	coldPreviewInputs.activeServiceTasks =
	    coldPreviewGenerationWork.activeTasks;
	coldPreviewInputs.activeProducerCount =
	    coldPreviewGenerationWork.activeProducerCount;
	coldPreviewInputs.serviceWorkerCount =
	    service->workerCountForDiagnostics();
	coldPreviewInputs.activeMeshOccurrenceCount =
	    this->getActiveLodMeshPayloadCount();
	coldPreviewInputs.remainingRenderCost = refinementBudget;
	const size_t coldPreviewAdmissionLimit =
	    BObolLodColdPreviewPolicy::admissionLimit(coldPreviewInputs);
	action.setStructuralCoveragePreviewScanEnabled(
	    BObolLodColdPreviewPolicy::candidateScanEnabled(
		coldPreviewInputs) ? TRUE : FALSE);
	action.setStructuralCoveragePreviewLimit(coldPreviewAdmissionLimit);
	const bool usingMemoryAdmissionFrontier =
	    residentAdmissionRetry &&
	    !this->d->lodSubmissionDelta.active() && viewLodState;
	const bool currentViewSourceCensusComplete =
	    this->d->hasCompleteLodConvergenceCandidateCensus(source);
	const bool currentViewIsExactlyEmpty =
	    currentViewSourceCensusComplete &&
	    this->d->lodConvergenceCandidateCount() == 0;
	/* Point-proxy aggregation deliberately leaves subpixel occurrences without
	 * mesh payloads.  Comparing the mesh-payload count with the source request
	 * count can therefore never prove readiness in precisely the large scenes
	 * which need the sparse path: every refinement pass falls back to another
	 * complete source projection.
	 *
	 * The dense per-entry visibility census is the correct authority.  It is
	 * cleared by camera/population revisions, rebuilt by the required full
	 * demand pass, and preserved only across exact source deltas.  Once that
	 * proof and useful-coverage proof are both current, payloads absent from the
	 * unsatisfied set are either satisfied meshes or valid point
	 * representations; structural boxes have their own exact-frame repair
	 * frontier.  A stricter pixel target first activates a coverage/demand pass,
	 * so point occurrences which become mesh-worthy cannot be skipped here. */
    const bool usingUnsatisfiedFrontier =
	    (boundedLargeCompact || usingMemoryAdmissionFrontier) &&
	    !this->d->lodSubmissionIntent.presentationRepair() &&
	    !this->d->lodViewDemandPolicy.demandRefreshActive() &&
	    !this->d->lodCoveragePolicy.demandCensusRequired() &&
	    !this->d->lodSubmissionDelta.active() &&
	    !this->d->lodStructuralRepair.active() &&
	    !this->d->lodCoveragePolicy.active() &&
	    this->d->lodCoveragePolicy.coverageComplete() &&
	    !this->d->lodAdmissionCursor.retainedAdmission() &&
	    viewLodState &&
	    (viewLodState->hasCadPresentationAssemblies() ||
	     currentViewIsExactlyEmpty) &&
	    sourceMeshRequests > 0 &&
	    (usingMemoryAdmissionFrontier ||
	     currentViewSourceCensusComplete);
	bool selectiveDeltaPlan = false;
	if (this->d->lodSubmissionDelta.active() &&
	    !this->d->lodSubmissionSourcePlan.validFor(source)) {
	    for (const auto &deltaPlan : this->d->lodSubmissionDelta.plans()) {
		if (deltaPlan.first != source)
		    continue;
		selectiveDeltaPlan = true;
		this->d->lodSubmissionSourcePlan.assign(
		    source, deltaPlan.second);
		break;
	    }
	} else if (this->d->lodSubmissionDelta.active()) {
	    selectiveDeltaPlan =
		this->d->lodSubmissionDelta.selectiveEntries(source) != NULL;
	}
	bool projectionRefreshPlan = false;
	if (applyRetainedAdmission &&
	    !this->d->lodSubmissionSourcePlan.validFor(source)) {
	    const BObolRetainedAllocationResult &retainedAllocation =
		this->d->lodRetainedAllocationCertificate;
	    for (const BObolRetainedProjectionRefreshPlan &refresh :
		    retainedAllocation.projectionRefreshPlans) {
		if (refresh.source != source)
		    continue;
		if (!refresh.denseRefreshRequired) {
		    this->d->lodSubmissionSourcePlan.begin(source);
		    std::vector<size_t> &entries =
			this->d->lodSubmissionSourcePlan.entries();
		    entries.reserve(refresh.compactEntryIndices.size());
		    for (uint32_t entry : refresh.compactEntryIndices)
			entries.push_back(static_cast<size_t>(entry));
		    projectionRefreshPlan = true;
		}
		break;
	    }
	}
	if (boundedLargeCompact && applyRetainedAdmission &&
	    !this->d->lodSubmissionSourcePlan.validFor(source)) {
	    this->d->lodSubmissionSourcePlan.begin(source);
	    controller_prioritize_lod_recovery(source, viewLodState,
		this->d->lodSubmissionSourcePlan.entries(),
		selectedOccurrenceCount == 1);
	}
	if (usingUnsatisfiedFrontier &&
	    !this->d->lodSubmissionSourcePlan.validFor(source)) {
	    std::vector<SbString> unsatisfiedKeys;
	    const uint64_t admissionRevision = this->d->lodService ?
		this->d->lodService->residentMeshAdmissionRevision() : 0;
	    if (usingMemoryAdmissionFrontier) {
		viewLodState->retriableMemoryLimitedCadOccurrenceKeys(
		    source, admissionRevision, unsatisfiedKeys);
	    } else {
		viewLodState->unsatisfiedCadOccurrenceKeys(
		    source, admissionRevision, unsatisfiedKeys);
	    }
	    this->d->lodSubmissionSourcePlan.begin(source);
	    controller_prioritize_lod_frontier(source, viewLodState,
		unsatisfiedKeys, this->d->lodSubmissionSourcePlan.entries(),
		selectedOccurrenceCount == 1);
	    if (usingMemoryAdmissionFrontier &&
		getenv("BOBOL_LOD_TRACE_COMPACTION"))
		bu_log("BObol resident admission frontier source=%s "
		       "revision=%llu keys=%zu entries=%zu\n",
		       source->path.getValue().getString(),
		       static_cast<unsigned long long>(admissionRevision),
		       unsatisfiedKeys.size(),
		       this->d->lodSubmissionSourcePlan.entries().size());
	    /* Unsatisfied residency is deliberately retained while an occurrence
	     * leaves the frustum so a later camera pose can reuse its immutable
	     * mesh.  It is not actionable work in the current view, however.  The
	     * exact dense census is already the authority which enabled this sparse
	     * frontier; intersect with it here.  Otherwise an off-screen occurrence
	     * is projected, skipped, and reconstructed as the same one-entry plan
	     * on every GUI pump, preventing a quiet view from ever converging. */
	    this->d->lodSubmissionSourcePlan.entries().erase(
		std::remove_if(
		    this->d->lodSubmissionSourcePlan.entries().begin(),
		    this->d->lodSubmissionSourcePlan.entries().end(),
		    [this, source](size_t entryIndex) {
			return !this->d->isVisibleLodConvergenceCandidate(
			    source, entryIndex);
		    }),
		this->d->lodSubmissionSourcePlan.entries().end());
	}
	/* Transition pacing is an input-time latency tool.  During active zoom it
	 * prevents one exceptional leaf (Lucy is the canonical case) from making
	 * the whole gesture wait for a very large suffix.  Once the view is quiet,
	 * the retained allocator has already established the scene-global,
	 * significance-ordered budget.  Walking every occurrence through one PoP
	 * transition per complete scene pass at that point adds no fairness: it
	 * serializes immutable residency, rebuilds the same many-leaf command
	 * record between tiny result waves, and makes a pose-only restore look like
	 * cold convergence.  Jump directly to each allocated target after input
	 * stops; working-set admission and the hard presentation deadline remain
	 * the independent memory and responsiveness bounds. */
	if (scaleInteraction)
	    action.setTransitionLimitedRefinement(TRUE);
	if (this->d->lodCoveragePolicy.active()) {
	    /*
	     * A bounded index-order window cannot know whether a later window
	     * still contains an uncovered visible leaf.  For cold/source coverage,
	     * count the already-published structural proxy and defer mesh creation
	     * until a complete projected pass proves useful coverage.  A scale
	     * refresh keeps its preceding mesh cuts and refines them in place while
	     * the same scan verifies visibility.
	     */
	    if (!demandRefinementAllowed)
		action.setAllowRetainedRefinement(FALSE);
	    if (boundedLargeCompact)
		this->d->lodCoveragePolicy.markBoundedSource();
	}
	if (boundedLargeCompact &&
	    !this->d->lodSubmissionSourcePlan.validFor(source)) {
	    this->d->lodSubmissionSourcePlan.begin(source);
	    this->d->lodSubmissionSourcePlan.entries().resize(
		static_cast<size_t>(compactCount));
	    for (size_t planIndex = 0;
		 planIndex < this->d->lodSubmissionSourcePlan.size();
		 planIndex++)
		this->d->lodSubmissionSourcePlan.entries()[planIndex] =
		    planIndex;
	} else if (boundedLargeCompact && !applyRetainedAdmission &&
	    !usingUnsatisfiedFrontier &&
	    (!this->d->lodSubmissionDelta.active() || !selectiveDeltaPlan) &&
	    this->d->lodSubmissionSourcePlan.validFor(source) &&
	    this->d->lodSubmissionSourcePlan.size() <
		static_cast<size_t>(compactCount)) {
	    /* Structural streaming appends leaves while a dense pinned scan is in
	     * flight.  Extend that plan tail without restarting the consumed
	     * prefix; restarting at zero on every batch starves late leaves.  A
	     * retained-allocation plan is intentionally sparse and complete: its
	     * omitted point-presented and already-matching occurrences must never
	     * be reintroduced as a synthetic dense tail. */
	    const size_t oldCount =
		this->d->lodSubmissionSourcePlan.size();
	    this->d->lodSubmissionSourcePlan.entries().resize(
		static_cast<size_t>(compactCount));
	    for (size_t planIndex = oldCount;
		 planIndex < this->d->lodSubmissionSourcePlan.size();
		 planIndex++)
		this->d->lodSubmissionSourcePlan.entries()[planIndex] =
		    planIndex;
	}
	if (this->d->lodSubmissionSourcePlan.validFor(source))
	    action.setCompactEntryPlanView(
		&this->d->lodSubmissionSourcePlan.entries());
	if (coldPreviewAdmissionLimit > 0 &&
	    this->d->lodSubmissionSourcePlan.validFor(source)) {
	    std::vector<size_t> previewEntries;
	    this->d->lodSubmissionSourcePlan.takeColdPreviewCandidates(
		coldPreviewAdmissionLimit, previewEntries);
	    action.setStructuralCoveragePreviewEntries(previewEntries);
	}
	if (this->d->lodSubmissionEntryOffset == 0 &&
	    controller_lod_trace_enabled("BOBOL_LOD_TRACE_PASS",
		this->d->lodViewRevision.value()))
	    bu_log("BObol LoD pass start path=%s retained=%d intent=%d repair=%d "
		   "capacity_allocation=%d point_recovery=%d "
		   "unsatisfied=%d delta=%d selective=%d plan=%zu\n",
		   source->path.getValue().getString(),
		   retainedAllocationPass ? 1 : 0,
		   this->d->lodSubmissionIntent.retainedAdmission() ? 1 : 0,
		   this->d->lodSubmissionIntent.presentationRepair() ? 1 : 0,
		   this->d->lodAdmissionEvidence.capacity().
		       capacityAllocationPending() ? 1 : 0,
		   this->d->lodPointQualityPhase.triangleRecoveryPending() ? 1 : 0,
		   usingUnsatisfiedFrontier ? 1 : 0,
		   this->d->lodSubmissionDelta.active() ? 1 : 0,
		   selectiveDeltaPlan ? 1 : 0,
		   this->d->lodSubmissionSourcePlan.validFor(source) ?
		       this->d->lodSubmissionSourcePlan.size() : 0);
	action.setCompactEntryRange(this->d->lodSubmissionEntryOffset,
	    boundedLargeCompact ? compactWave : SIZE_MAX);
	if (this->d->lodForcedCut)
	    action.setForcedCut(*this->d->lodForcedCut);
	/* Only a dense all-entry projection may replace the authoritative
	 * visibility census.  Retained allocation deliberately uses a sparse plan
	 * containing only occurrences whose cuts differ from its certificate.  If
	 * that plan resets and then completes the dense census, every omitted
	 * already-matching or point-presented occurrence becomes falsely invisible;
	 * an empty sparse plan can consequently prove an occupied view empty. */
	const bool denseViewCandidatePass =
	    !retainedAllocationPass &&
	    !projectionRefreshPlan &&
	    !usingUnsatisfiedFrontier &&
	    !this->d->lodSubmissionDelta.active();
	if (denseViewCandidatePass && source->hasCompactInstanceIndex() &&
	    this->d->lodSubmissionEntryOffset == 0)
	    this->d->beginLodConvergenceCandidateCensus(source,
		static_cast<size_t>(std::max(0, compactCount)));
	const int64_t sourceActionStarted = bu_gettime();
	action.apply(source);
	if (action.getDeferredMeshDemandCount() > 0)
	    this->d->lodCoveragePolicy.noteDemandDeferred();
	const int64_t sourceActionCompleted = bu_gettime();
	if (this->d->lodSubmissionSourcePlan.validFor(source)) {
	    const size_t previewCandidateCount =
		action.getStructuralCoveragePreviewCandidateCount();
	    for (size_t candidateIndex = 0;
		 candidateIndex < previewCandidateCount; ++candidateIndex) {
		size_t previewEntry = SIZE_MAX;
		uint64_t previewAsset = 0;
		unsigned int previewEmphasis = 0;
		double previewFootprint = 0.0;
		double previewAggregateFootprint = 0.0;
		uint64_t previewPopulation = 0;
		if (!action.getStructuralCoveragePreviewCandidate(
			candidateIndex, previewEntry, previewAsset,
			previewEmphasis, previewFootprint,
			previewAggregateFootprint, previewPopulation))
		    continue;
		this->d->lodSubmissionSourcePlan.considerColdPreviewCandidate(
		    previewEntry, previewAsset, previewEmphasis,
		    previewFootprint, previewAggregateFootprint,
		    previewPopulation);
	    }
	}
	const int64_t sourceActionElapsed =
	    sourceActionCompleted >= sourceActionStarted ?
		sourceActionCompleted - sourceActionStarted : 0;
	if (getenv("BOBOL_LOD_TRACE_SLOW_SUBMISSION") &&
	    sourceActionElapsed >= 10000)
	    bu_log("BObol slow LoD source action path=%s elapsed_us=%lld "
		"entries=%d range_first=%zu range_count=%zu plan=%zu "
		"visited=%u tasks=%u cuts=%u deferred=%d next=%zu "
		"time_limit_us=%llu force_terminal=%d\n",
		source->path.getValue().getString(),
		static_cast<long long>(sourceActionElapsed), compactCount,
		this->d->lodSubmissionEntryOffset,
		boundedLargeCompact ? compactWave : SIZE_MAX,
		this->d->lodSubmissionSourcePlan.size(),
		action.getVisitedMeshCount(), action.getSubmittedTaskCount(),
		action.getUpdatedCutCount(),
		action.hasDeferredCompactEntries() ? 1 : 0,
		action.getCompactEntryNext(),
		static_cast<unsigned long long>(
		    sourceSubmissionTimeLimitMicroseconds),
		this->d->forceTerminalLodRefinement ? 1 : 0);
	if (action.getOneOverBudgetRefinementUsed())
	    this->d->lodFrameBudget.consumeDiscreteTrial();
	if (source->hasCompactInstanceIndex())
	    this->d->observeLodConvergenceCandidateVisibility(source,
		static_cast<size_t>(std::max(0, compactCount)),
		action.getCompactEntryVisibilityObservations());
	if (denseViewCandidatePass) {
	    this->d->lodSubmissionVisibleCount.observe(
		source, action.getVisibleMeshCount());
	}
	if (this->d->lodCoveragePolicy.active()) {
	    const size_t visible = action.getVisibleMeshCount();
	    const size_t covered = action.getCoveredVisibleMeshCount();
	    this->d->lodCoveragePolicy.observe(visible, covered);
	}
	const bool sparseFrontierTrace =
	    getenv("BOBOL_LOD_TRACE_SPARSE_FRONTIER") &&
	    this->d->lodSubmissionSourcePlan.validFor(source) &&
	    this->d->lodSubmissionSourcePlan.size() <= 512;
	if (sparseFrontierTrace || controller_lod_trace_enabled(
		"BOBOL_LOD_TRACE_SUBMISSION",
		this->d->lodViewRevision.value())) {
	    static std::atomic<unsigned int> submissionTraceCount(0);
	    const unsigned int traceIndex =
		submissionTraceCount.fetch_add(1);
	    if (traceIndex < 512)
		bu_log("BObol LoD submission at=%lld path=%s entries=%d "
		       "offset=%zu visited=%u visible=%zu covered=%zu "
		       "tasks=%u cuts=%u skipped=%u deferred=%d next=%zu "
		       "coverage_pass=%d resident_pending=%u retained_pending=%u "
		       "refinement_blocked=%u missing_blocked=%u "
		       "quality_limited=%u admission_blocked=%u plan_size=%zu "
		       "diagnostics=%s\n",
		       static_cast<long long>(bu_gettime()),
		       source->path.getValue().getString(), compactCount,
		       this->d->lodSubmissionEntryOffset,
		       action.getVisitedMeshCount(),
		       action.getVisibleMeshCount(),
		       action.getCoveredVisibleMeshCount(),
		       action.getSubmittedTaskCount(),
		       action.getUpdatedCutCount(),
		       action.getSkippedMeshCount(),
		       action.hasDeferredCompactEntries() ? 1 : 0,
		       action.getCompactEntryNext(),
		       this->d->lodCoveragePolicy.active() ? 1 : 0,
		       action.getPendingResidentRefinementCount(),
		       action.getPendingRetainedRefinementCount(),
		       action.getRefinementBudgetBlockedCount(),
		       action.getMissingMeshBudgetBlockedCount(),
		       action.getRetainedQualityLimitedCount(),
		       action.getRetainedAdmissionBlockedCount(),
		       this->d->lodSubmissionSourcePlan.size(),
		       action.getDiagnostics().getString());
	}
	if (denseViewCandidatePass &&
	    !action.hasDeferredCompactEntries()) {
	    if (source->hasCompactInstanceIndex())
		this->d->completeLodConvergenceCandidateCensus(source);
	    else
		this->d->setLodConvergenceCandidateCount(source,
		    this->d->lodSubmissionVisibleCount.valueFor(source));
	}
	if (!this->d->lodSubmissionSourcePlan.valid() &&
	    source->hasCompactInstanceIndex()) {
	    this->d->lodSubmissionSourcePlan.begin(source);
	    action.getCompactEntryPlan(
		this->d->lodSubmissionSourcePlan.entries());
	}

	this->d->lastLodVisitedMeshCount += action.getVisitedMeshCount();
	this->d->lastLodSubmittedTaskCount += action.getSubmittedTaskCount();
	this->d->lastLodUpdatedCutCount += action.getUpdatedCutCount();
	if (action.getSubmittedTaskCount() > 0 ||
	    action.getUpdatedCutCount() > 0)
	    this->d->lodRetainedPass.noteAdmittedWork();
	/* Accumulate every cut mutation across the complete pass.  Large compact
	 * sources need this across several bounded windows, but the presentation
	 * contract is identical for a small source completed by one action: a
	 * retained allocation which changed a cut must publish that population
	 * before its certificate can release a renderer-wide handoff ceiling. */
	if (action.getUpdatedCutCount() > 0)
	    this->d->lodRetainedPass.noteCutAdvanced();
	if (action.getPendingRetainedRefinementCount() > 0)
	    this->d->lodRetainedPass.noteRefinementPending();
	if (action.getPendingResidentRefinementCount() > 0)
	    this->d->lodRetainedPass.noteResidencyPending();
	if (action.getRefinementBudgetBlockedCount() > 0) {
	    /* A minimax quality ceiling is a terminal allocation for the current
	     * allowance, but it is still the witness which says that allowance
	     * prevented pixel-target convergence.  Route both an unreachable
	     * allocated cut and a deliberately coarser minimax cut through the
	     * same bounded unchanged-frame calibration.  BObolLodCapacityEvidence's
	     * three-sample series and the one-shot headroom witness make a truly
	     * saturated population terminal; suppressing the pure quality case
	     * here instead stranded conservative cold seeds forever (most visibly
	     * a one-leaf Lucy view at its first few thousand faces). */
	    this->d->lodRetainedPass.noteBudgetBlocked();
	}
	if (getenv("BOBOL_LOD_TRACE_BUDGET") &&
	    (action.getRefinementCostBudgetUsed() > 0 ||
	     action.getRefinementBudgetBlockedCount() > 0))
	    bu_log("BObol LoD frame budget source=%s used_faces=%zu "
		   "blocked=%u cuts=%u tasks=%u remaining_before=%zu\n",
		   source->path.getValue().getString(),
		   action.getRefinementCostBudgetUsed(),
		   action.getRefinementBudgetBlockedCount(),
		   action.getUpdatedCutCount(), action.getSubmittedTaskCount(),
		   this->d->lodAdmissionCursor.refinementRemaining());
	if (usingMemoryAdmissionFrontier &&
	    getenv("BOBOL_LOD_TRACE_COMPACTION"))
	    bu_log("BObol resident admission action source=%s visited=%u "
		   "skipped=%u tasks=%u cuts=%u budget_used=%zu "
		   "budget_blocked=%u pending_refinement=%u "
		   "allow_refinement=%d allow_representation=%d\n",
		   source->path.getValue().getString(),
		   action.getVisitedMeshCount(), action.getSkippedMeshCount(),
		   action.getSubmittedTaskCount(), action.getUpdatedCutCount(),
		   action.getRefinementCostBudgetUsed(),
		   action.getRefinementBudgetBlockedCount(),
		   action.getPendingRetainedRefinementCount(),
		   retainedRefinementAllowed ? 1 : 0,
		   representationRefinementAllowed ? 1 : 0);
	this->d->lodAdmissionCursor.consumeRefinement(
	    action.getRefinementCostBudgetUsed());
	if (applyRetainedAdmission) {
	    this->d->lodAdmissionCursor.consumeRetainedAdmission(
		action.getRetainedSceneUpgradeCostBudgetUsed());
	}
	this->d->lastLodSkippedMeshCount += action.getSkippedMeshCount();
	const size_t missingMeshBlocked =
	    action.getMissingMeshBudgetBlockedCount();
	if (missingMeshBlocked > 0) {
	    SbString diagnostic;
	    diagnostic.sprintf("%zu visible mesh requests await the current "
		"scene budget", missingMeshBlocked);
	    append_controller_lod_diagnostic(this->d->lastLodDiagnostics,
		 source->path.getValue(), diagnostic.getString());
	}
	this->d->lodRetainedPass.addMissingMeshBudgetBlocked(
	    missingMeshBlocked);
	if (action.getDiagnostics().getLength() > 0)
	    append_controller_lod_diagnostic(this->d->lastLodDiagnostics,
					     source->path.getValue(),
					     action.getDiagnostics().getString());
	if (action.hasDeferredCompactEntries()) {
	    this->d->lodSubmissionEntryOffset = action.getCompactEntryNext();
	    this->d->lodSubmissionSourceIndex = i;
	    break;
	}
	this->d->positionLodSubmissionCursor(++i);
    }

    const bool completedPass =
	this->d->lodSubmissionSourceIndex >= sources.size();
    const bool completedSelectivePass = completedPass &&
	this->d->lodSubmissionDelta.active();

    /* A physical-demand policy change cannot use the sparse frontier built
     * for its predecessor epoch: payloads which satisfied the old target are
     * precisely the entries which may need a richer cut now.  The gate above
     * therefore forces one dense, bounded pass.  Retire the level-triggered
     * obligation only after that pass has consumed every source.  Structural
     * and presentation repair may rebind an existing cut without evaluating
     * richer demand; neither they nor a selective or retained-allocation pass
     * can supply that proof. */
    const bool demandEvaluationDeferred =
	this->d->lodStructuralRepair.active() ||
	this->d->lodSubmissionIntent.presentationRepair() ||
	this->d->lodCoveragePolicy.sourceCoverageActive();
    const bool completedViewDemandRefresh =
	this->d->lodViewDemandPolicy.completeDemandRefresh(
	completedPass,
	completedSelectivePass,
	this->d->lodSubmissionPass.demandRescanPending(),
	demandEvaluationDeferred,
	this->d->lodSubmissionIntent.retainedAdmission());
    if (completedPass)
	this->d->lodPlanningObligations.retireResidentAdmissionRetry();
    const bool completedStructuralRepair =
	completedPass && this->d->lodStructuralRepair.active();
    const bool completedPresentationRepair = completedPass &&
	this->d->lodSubmissionIntent.presentationRepair();
    const bool completedTerminalProxyRepair = completedStructuralRepair &&
	this->d->lodStructuralRepair.terminalProxy();
    const bool completedPointRelaxation = completedStructuralRepair &&
	this->d->lodStructuralRepair.pointRelaxationPending();
    const size_t completedMissingMeshBudgetBlockedCount = completedPass ?
	this->d->lodRetainedPass.missingMeshBudgetBlockedCount() : 0;
    const bool completedPassRetainedAllocation =
	completedPass &&
	this->d->lodSubmissionIntent.retainedAdmission();
    const bool completedPassChangedCut = completedPass &&
	this->d->lodRetainedPass.cutAdvanced();
    /* Point-threshold relaxation is a private preload transaction.  Its
     * existing cut may hit the current scene allowance while the old coherent
     * point presentation remains on screen; that annotation belongs to the
     * candidate's later framebuffer, not to the current capacity certificate.
     * Letting it enter CALIBRATE_CAPACITY resets a terminal static proof
     * before the candidate threshold is committed and alternates the same
     * coarse/fine populations indefinitely. */
    const bool completedPassBudgetBlocked = completedPass &&
	!completedPointRelaxation && this->d->lodRetainedPass.budgetBlocked();
    const bool completedPassRefinementPending = completedPass &&
	!completedPointRelaxation &&
	this->d->lodRetainedPass.refinementPending();
    const bool completedCapacityAllocation = completedPass &&
	this->d->lodAdmissionEvidence.capacity().capacityAllocationPending();
    const BObolLodGenerationWorkStatus residentGenerationWork = service ?
	service->generationWorkStatus(generation) :
	BObolLodGenerationWorkStatus();
    const bool residentWorkPending = completedPass && service &&
	residentGenerationWork.hasResultWork();
    const bool structuralRepairFutureProgressPending =
	residentGenerationWork.isIdle() == FALSE ||
	this->d->lodAvailabilityLedger.providerPendingCount() != 0 ||
	this->d->lodAvailabilityLedger.residentGrowthPending() ||
	this->d->lodAvailabilityLedger.residencyDrainActive() ||
	this->d->lodPresentationTransaction.publicationPending() ||
	this->d->lodPresentationTransaction.barrierPending();
    if (this->d->restartNoProgressStructuralRepairAsTerminalProxy(
	    completedSelectivePass,
	    structuralRepairFutureProgressPending)) {
	/* The exact framebuffer selected this closed occurrence frontier, and a
	 * complete ordinary repair found neither a presentation mutation nor a
	 * producer capable of making one later.  Keep the selective plan and run
	 * it immediately through the terminal path.  That path republishes an
	 * already-resident mesh before considering a persistent bounds proxy, so
	 * this is also the deterministic recovery for a stale renderer binding.
	 * Requesting another frame here would only classify the same boxes and
	 * reconstruct this same no-op ordinary pass. */
	if (this->d->lastLodDiagnostics.getLength() > 0)
	    this->d->lastLodDiagnostics += "\n";
	this->d->lastLodDiagnostics +=
	    "structural repair made no progress; retrying retained frontier";
	this->markProgressiveWorkPending();
	return 0;
    }
    if (completedPointRelaxation) {
	if (completedMissingMeshBudgetBlockedCount > 0) {
	    /* The current point cut remains a coherent, fully presented image.
	     * If the sparse preload cannot fit its finite scene allowance, retain
	     * that image and record the capacity boundary rather than exposing
	     * boxes or replaying the same unsuccessful preload forever. */
	    const BObolLodAdmissionPlan structuralLimitPlan =
		BObolLodAdmissionPlanner::settlePointAtStructuralLimit(
		    this->d->lodAdmissionEvidence,
		    this->d->lodAdmissionCursor,
		    BObolLodPointCalibrationGoal::RESPONSIVE,
		    this->d->lodPresentationPointProxyPixelThreshold);
	    this->d->commitAdmissionPlan(structuralLimitPlan);
	    this->d->lodStructuralRepair.reset();
	} else {
	    /* Keep the candidate threshold private until an exact presentation
	     * proves that every structural occurrence it would reveal has been
	     * replaced.  Worker results may arrive after this submission pass, so
	     * the completed framebuffer—not task completion—is the commit edge. */
	    this->d->lodStructuralRepair.completePointRelaxationAdmission();
	    this->requestLodCapacityRender("lod-point-prefetch-publication");
	}
    } else if (completedStructuralRepair) {
	if (retainedProviderInventorySettled &&
	    completedMissingMeshBudgetBlockedCount == 0 &&
	    !completedTerminalProxyRepair) {
	    /* Structural first-wave thresholds bound provider admission; they are
	     * not renderer-unsafe timing samples.  Once every selected fallback has
	     * acquired a mesh, discard that startup bracket so completed mesh
	     * frames alone decide how far the point population may relax.
	     * A batch of ready meshes can finish while other boxes still wait
	     * for the provider, so keep the bracket until preparation settles. A
	     * terminal-proxy pass preserves its point cut: resetting it would expose
	     * the smaller structural occurrences which that same capacity witness
	     * deliberately left in the aggregate channel. */
	    this->d->applyAdmissionEvidenceAction(
		BObolLodAdmissionPlanner::EvidenceAction::RESET_POINT_PROXY);
	}
	this->d->lodStructuralRepair.reset();
    }
    if (completedPass)
	this->d->lodRetainedPass.clearMissingMeshBudgetBlocked();
    if (completedPointRelaxation)
	/* Private preload annotations describe a hidden candidate, not the
	 * displayed point population.  Its publication/frame transaction owns the
	 * only successor after this mechanical pass. */
	this->d->resetRetainedPassAnnotations();
    const BObolLodAvailabilityScheduler::CompletedPassSuccessor
	completedPassSuccessor =
	    BObolLodAvailabilityScheduler::completedPassSuccessor(
		completedPass,
		this->d->lodAvailabilityLedger.residencyDrainActive(),
		this->d->lodAvailabilityLedger.residentGrowthPending(),
		this->d->lodRetainedPass.residencyPending(),
		residentWorkPending,
		this->d->lodPointQualityPhase.triangleRecoveryPending(),
		this->d->lodPointQualityPhase.presentationPending(),
		completedPassBudgetBlocked || completedCapacityAllocation);
    if (completedPass && controller_lod_trace_enabled(
	    "BOBOL_LOD_TRACE_PASS", this->d->lodViewRevision.value())) {
	static std::atomic<unsigned int> completedPassTraceCount(0);
	const unsigned int traceIndex =
	    completedPassTraceCount.fetch_add(1);
	if (traceIndex < 512)
		    bu_log("BObol LoD completed pass coverage=%d "
			   "bounded_seen=%d coverage_complete=%d delta=%d "
		   "source_rescan=%d "
		   "handoff=%d refinement_pending=%d residency_pending=%d "
		   "structural_repair=%d cut_advanced=%d "
		   "budget_rescan=%d active_faces=%zu active_cost=%zu "
		   "cost_budget=%zu "
		   "visited=%u cuts=%u\n",
		   this->d->lodCoveragePolicy.active() ? 1 : 0,
		   this->d->lodCoveragePolicy.sawBoundedSource() ? 1 : 0,
		   this->d->lodCoveragePolicy.coverageComplete() ? 1 : 0,
		   completedSelectivePass ? 1 : 0,
		   this->d->lodSubmissionPass.rescanPending() ? 1 : 0,
		   this->d->lodPresentationPolicy.handoffPending() ? 1 : 0,
		   this->d->lodRetainedPass.refinementPending() ? 1 : 0,
		   this->d->lodRetainedPass.residencyPending() ? 1 : 0,
		   completedStructuralRepair ? 1 : 0,
		   this->d->lodRetainedPass.cutAdvanced() ? 1 : 0,
		   this->d->lodAdmissionEvidence.capacity().capacityTransactionPending() ? 1 : 0,
		   sceneActiveFaces, sceneActiveCost,
		   this->d->lodAdmissionEvidence.capacity().currentBudget(),
		   this->d->lastLodVisitedMeshCount,
		   this->d->lastLodUpdatedCutCount);
    }
    const BObolLodCoveragePolicy::Completion coverageCompletion =
	this->d->lodCoveragePolicy.completeIfReady(
	    completedPass &&
		!this->d->lodPublicationScheduler.visibilityCensusDeferred(),
	    this->d->lodSubmissionPass.rescanPending());
    BObolLodCoveragePolicy::ProviderWaitInputs providerWaitInputs;
    providerWaitInputs.completedPass = completedPass;
    providerWaitInputs.providerPending =
	this->d->lodAvailabilityLedger.providerPendingCount() > 0;
    providerWaitInputs.serviceIdle = !service || residentGenerationWork.isIdle();
    providerWaitInputs.resultDeliveryIdle =
	residentGenerationWork.queuedResults == 0 &&
	!this->d->lodPresentationTransaction.publicationPending();
    providerWaitInputs.passAdmittedWork =
	this->d->lodRetainedPass.admittedWork();
    providerWaitInputs.passChangedCut = completedPassChangedCut;
    providerWaitInputs.passResidencyPending =
	this->d->lodRetainedPass.residencyPending() ||
	this->d->lodAvailabilityLedger.residentGrowthPending() ||
	this->d->lodAvailabilityLedger.residencyDrainActive();
    providerWaitInputs.passBudgetBlocked = completedPassBudgetBlocked;
    providerWaitInputs.rescanPending =
	this->d->lodSubmissionPass.rescanPending();
    providerWaitInputs.selectiveOwnerPending = completedSelectivePass;
    /* A completed no-effect structural repair has already retired above.  A
     * point-relaxation or replacement repair which remains live is still a
     * distinct producer and must not be hidden behind provider parking. */
    providerWaitInputs.structuralOwnerPending =
	this->d->lodStructuralRepair.active() ||
	this->d->lodStructuralRepair.pointRelaxationPending();
    providerWaitInputs.retainedAllocationOwnerPending =
	completedPassRetainedAllocation ||
	bobol_retained_allocation_pending(
	    this->d->lodRetainedAllocationTransaction);
    providerWaitInputs.capacityOwnerPending =
	this->d->lodAdmissionEvidence.capacity().capacityTransactionPending();
    providerWaitInputs.presentationOwnerPending =
	completedPresentationRepair || this->d->lodPresentationFramePending();
    providerWaitInputs.planningOwnerPending =
	this->d->lodViewDemandPolicy.demandRefreshActive() ||
	this->d->lodPlanningObligations.importanceCensusPending() ||
	this->d->lodPlanningObligations.residentAdmissionRetryPending() ||
	this->d->lodPlanningObligations.
	    exactVisibilityReallocationPending();
    const bool parkDemandForProvider =
	this->d->lodCoveragePolicy.shouldParkDemandCensusForProvider(
	    providerWaitInputs);
    const bool completedDemandCensus =
	completedPass && !coverageCompletion.completed &&
	!completedPassRetainedAllocation && !demandEvaluationDeferred &&
	!completedSelectivePass &&
	!this->d->lodSubmissionPass.rescanPending() &&
	!parkDemandForProvider &&
	this->d->lodCoveragePolicy.completeDemandCensus();
    if (completedDemandCensus && controller_lod_trace_enabled(
	    "BOBOL_LOD_TRACE_PASS", this->d->lodViewRevision.value()))
	bu_log("BObol LoD completed dense demand census view=%llu "
	       "policy=%llu\n",
	       static_cast<unsigned long long>(
		   this->d->lodViewRevision.value()),
	       static_cast<unsigned long long>(
		   this->d->lodPolicyRevision.value()));
    if (parkDemandForProvider) {
	/* Source preparation is the only remaining effect-producing owner.  Move
	 * dense demand off the runnable cursor until a real availability or
	 * provider-settlement edge releases it.  Keeping the handoff and source
	 * obligations intact preserves both the current coherent presentation and
	 * the eventual exact allocation. */
	(void)this->d->lodCoveragePolicy.parkDemandCensusForProvider();
	this->d->rewindLodSubmissionCursor();
	this->d->lodSubmissionPass.retire();
	this->d->resetRetainedPassAnnotations();
	this->d->lodSubmissionIntent.setRetainedAdmission(false);
	this->d->lodSubmissionIntent.setPresentationRepair(false);
	this->d->lodFrameBudget.revokeDiscreteTrial();
	return 0;
    }
    const bool retainedImportanceCensusCompleted =
	this->d->lodPlanningObligations.importanceCensusPending() &&
	((coverageCompletion.completed && !coverageCompletion.missing) ||
	 completedViewDemandRefresh);
    if (completedSelectivePass) {
	/* The selective target set is the cursor's mode, not a successor-frame
	 * obligation.  Once that cursor has consumed every target, later exact
	 * presentation or capacity work owns its own state.  Keeping the target
	 * set alive makes an ordinary demand refresh appear selective and prevents
	 * its required scene-wide pass from ever starting. */
	this->d->lodSubmissionDelta.reset();
    }
    if (retainedImportanceCensusCompleted) {
	/* The pass which just finished recorded exact projected demand without
	 * discarding the useful retained population.  Reallocate that population
	 * once inside the already measured scene allowance.  This is neither an
	 * overload witness nor a cache/residency operation. */
	this->d->lodPlanningObligations.retireImportanceCensus();
	this->d->requestRetainedReallocation();
	if (controller_lod_trace_enabled("BOBOL_LOD_TRACE_PASS",
		this->d->lodViewRevision.value()))
	    bu_log("BObol LoD completed importance census view=%llu "
		   "policy=%llu active_cost=%zu budget=%zu\n",
		   (unsigned long long)this->d->lodViewRevision.value(),
		   (unsigned long long)this->d->lodPolicyRevision.value(),
		   sceneActiveCost,
		   this->d->lodAdmissionEvidence.capacity().currentBudget());
    }
    if (coverageCompletion.completed) {
	/* A targeted delta may address a small compact source.  Its single
	 * synchronous action is already a complete coverage pass; bounded and
	 * unbounded sources publish the same authoritative visible denominator.
	 * Only the bounded case needs the extra capacity/presentation wave below.
	 *
	 * Coverage completion must not retire physical-demand refresh.  The same
	 * cursor may have run as retained allocation or structural repair, neither
	 * of which proves a current-view importance census.  completeDemandRefresh()
	 * above is the sole retirement edge for that level-triggered obligation;
	 * clearing it here left the importance census producerless until another
	 * pump happened to recreate the ordinary pass. */
	if (coverageCompletion.missing) {
	    this->d->publishCadCameraMotionFrameReuse(FALSE);
	}
    }
    bool capacityOwnsCompletedPass = false;
    bool capacitySuccessorDeferredByHandoff = false;
    BObolLodCapacityEvidence::CalibrationInputs deferredCalibrationInputs;
    const auto applyCapacityCalibrationDecision =
	[this](const BObolLodCapacityEvidence::CalibrationDecision &decision) {
	    if (decision.searchTerminal &&
		(decision.searchResult ==
		    BObolLodCapacitySearchCertificate::Result::CERTIFIED ||
		 decision.searchResult == BObolLodCapacitySearchCertificate::
		    Result::MINIMUM_REQUIRED)) {
		/* A bounded pass may consume the final exact sample instead of the
		 * render-completion path.  Retire the same superseded handoff at
		 * either refinement boundary. */
		this->d->lodPresentationPolicy.acceptCapacityCertificate();
	    }
	    if (decision.restartSubmission) {
		if (decision.candidateReallocation)
		    (void)this->d->lodAvailabilityLedger.
			transferResidentGrowthToCapacityCandidate();
		/* A capacity candidate starts a distinct pass.  No completed-pass
		 * annotation may cross this ownership boundary. */
		this->beginSceneWideCapacitySubmission();
		this->markProgressiveWorkPending();
	    }
	    if (decision.requestFrame) {
		const char *frameReason = decision.sampleFrame ?
		    "lod-budget-sample" : "lod-population-barrier";
		this->requestLodCapacityRender(frameReason);
	    }
	};
    if (coverageCompletion.completed && coverageCompletion.bounded) {
	if (controller_lod_trace_enabled("BOBOL_LOD_TRACE_PASS",
		this->d->lodViewRevision.value()))
	    bu_log("BObol LoD completed coverage pass visible=%zu "
		   "covered=%zu missing=%d admitted=%d "
		   "budget_blocked=%d rescan_pending=%d\n",
		   coverageCompletion.visibleCount,
		   coverageCompletion.coveredCount,
		   coverageCompletion.missing ? 1 : 0,
		   this->d->lodRetainedPass.admittedWork() ? 1 : 0,
		   this->d->lodRetainedPass.budgetBlocked() ? 1 : 0,
		   this->d->lodSubmissionPass.rescanPending() ? 1 : 0);
	this->d->rewindLodSubmissionCursor();
	this->d->lodRetainedPass.clearAdmittedWork();
	this->d->applyAdmissionEvidenceAction(
	    BObolLodAdmissionPlanner::EvidenceAction::CLEAR_CAPACITY_LIMIT);
	this->d->retireRetainedRefinementObservation();
	this->d->advanceAdmissionRevision(
	    BObolLodAdmissionRevisionDomain::CAPACITY);
	if (coverageCompletion.missing) {
	    const bool residentGrowthOwnsSuccessor =
		BObolLodAvailabilityScheduler::residentGrowthOwnsSuccessor(
		    completedPassSuccessor);
	    /*
	     * Capacity for the next promotion wave must be learned from a
	     * presented frame, just like ordinary scene-budget admission.
	     * completeRenderTiming() restarts this coverage pass with the new
	     * allowance.  Until then, pending provider work may continue on the
	     * worker pool without turning the GUI loop into a busy rescan.
	     *
	     * A richer prefix which arrived during this pass is the stronger
	     * successor: it can satisfy the missing occurrence without increasing
	     * the scene budget.  Do not put a capacity-frame barrier in front of
	     * that resident-growth transaction.  The growth scheduler first
	     * rechecks coverage using the new prefix, then drains and reallocates
	     * the settled population.  Reversing those owners leaves each waiting
	     * for the other and alternates an unchanged coverage pass with an
	     * unchanged capacity sample.
	     */
	    this->d->lodSubmissionPass.retire();
	    if (residentGrowthOwnsSuccessor) {
		if (completedPassSuccessor ==
			BObolLodAvailabilityScheduler::CompletedPassSuccessor::
			    COMPLETE_RESIDENCY_DRAIN)
		    (void)this->d->lodAvailabilityLedger.
			completeResidencyDrain();
		this->markProgressiveWorkPending();
	    } else {
		this->d->requestCapacityRescan();
		this->requestLodCapacityRender("lod-coverage-admission");
	    }
	} else if (this->d->lodPresentationPolicy.handoffPending() &&
	    sceneLodState &&
	    sceneLodState->activeRenderCost() <=
		sceneLodState->minimumActiveRenderCost()) {
	    /* Coverage has established a useful presentation for every visible
	     * occurrence.  A deadline-created renderer ceiling may
	     * have protected the cold stream, but it also makes every refinement
	     * behind that ceiling look artificially cheap.  End the stale handoff
	     * and measure one ceiling-free minimum frame before spending any
	     * headroom on richer PoP prefixes. */
	    this->d->lodPresentationPolicy.cancelHandoff();
	    this->d->publishCadProgressiveCeiling(-1);
	    this->d->lodSubmissionPass.retire();
	    this->d->requestCapacityRescan();
	    this->requestLodCapacityRender("lod-coverage-minimum-calibration");
	} else {
	    /* Every projected leaf has a useful structural or mesh presentation. Begin a
	     * fresh bounded pass which may now spend the remaining scene budget
	     * on screen-value-ordered PoP refinement. */
	    this->d->lodSubmissionPass.beginFresh();
	    this->markProgressiveWorkPending();
	}
    } else if (BObolLodCoveragePolicy::needsDeferredQualitySuccessor(
	coverageCompletion.completed, coverageCompletion.missing,
	this->d->lodRetainedPass.refinementPending(),
	completedPassRetainedAllocation ||
	    this->d->lodPointQualityPhase.triangleRecoveryPending() ||
	    this->d->lodPresentationPolicy.handoffPending())) {
	/*
	 * Coverage-first suppression applies to every source, not only compact
	 * sources large enough to need several owner-thread windows.  A small or
	 * single-mesh source completes its coverage census in one action, but an
	 * already-present partial PoP prefix may still have been held back to
	 * preserve the same minimum-mesh-first contract.  Consume that explicit
	 * deferred-quality witness with one fresh pass now that the complete
	 * visible denominator is known.
	 *
	 * This pass begins from the retained prefix and the measured scene budget.
	 * It may retarget resident data immediately or schedule only the missing
	 * suffix; it does not rebuild geometry or return the occurrence to a box.
	 *
	 * A retained-allocation pass, point recovery, or presentation handoff is
	 * already that authoritative successor.  Routing its residual quality
	 * annotation through this branch starts an ordinary pass before the owner
	 * below can consume the allocation proof.  The ordinary pass then asks for
	 * another allocation, creating an allocation -> ordinary -> allocation
	 * loop over the complete scene.
	 */
	this->d->rewindLodSubmissionCursor();
	this->d->lodSubmissionPass.beginFresh(!sources.empty());
	this->d->resetRetainedPassAnnotations();
	this->d->advanceAdmissionRevision(
	    BObolLodAdmissionRevisionDomain::CAPACITY);
	if (this->d->lodSubmissionPass.active())
	    this->markProgressiveWorkPending();
    } else if (retainedImportanceCensusCompleted) {
	/* Small sources do not take the bounded-coverage successor branch above,
	 * so explicitly start their one-shot importance allocation here. */
	this->d->rewindLodSubmissionCursor();
	this->d->lodSubmissionPass.beginFresh(!sources.empty());
	this->d->lodRetainedPass.clearAdmittedWork();
	this->d->retireRetainedRefinementObservation();
	this->d->advanceAdmissionRevision(
	    BObolLodAdmissionRevisionDomain::CAPACITY);
	if (this->d->lodSubmissionPass.active())
	    this->markProgressiveWorkPending();
    } else if (completedPass && this->d->lodSubmissionPass.rescanPending()) {
	/*
	 * A rescan requested while consuming an exact source delta is a full
	 * current-view coverage obligation.  Handle it before refinement and
	 * budget barriers: either of those paths may legitimately wait for a
	 * frame, but neither may erase an inventory-coverage obligation.  The
	 * old ordering made cold completion depend on whether the final delta
	 * also changed a retained cut.
	 *
	 * Leaving delta mode armed reconstructs the old selective plan after the
	 * source-local cursor state is cleared and can loop over that prefix
	 * forever while newly appended leaves remain boxes.
	 */
	const bool compactInventoryIncomplete =
	    controller_lod_compact_inventory_incomplete(sources);
	if (compactInventoryIncomplete) {
	    this->d->rewindLodSubmissionCursor();
	    /* The exact append delta is complete, but the producer says more
	     * entries are coming.  Preserve accumulated coverage and the final
	     * rescan obligation, then go idle on the LoD cursor until the next
	     * inventory revision.  The progressive source provider owns that wake
	     * edge.  Starting a full scan here repeatedly revisits [0,current) and
	     * dominates cold 50k/150k discovery. */
	    this->d->lodSubmissionPass.deactivate();
	} else {
	    if (this->d->lodCoveragePolicy.active())
		this->d->lodCoveragePolicy.clearPassCounters();
	    this->d->beginCurrentDemandRescan(!sources.empty());
	}
	this->d->applyAdmissionEvidenceAction(
	    BObolLodAdmissionPlanner::EvidenceAction::CLEAR_CAPACITY_LIMIT);
    } else if (completedPass &&
	this->d->lodRetainedPass.refinementPending() &&
	this->d->lodRetainedPass.cutAdvanced() &&
	!this->d->lodRetainedPass.budgetBlocked()) {
	/* The just-completed pass selected the next resident cut using the
	 * newest view already.  Present it before any requested rescan; the
	 * post-frame submission is itself a full current-view pass.
	 *
	 * A budget-blocked retained allocation is deliberately excluded.  Its
	 * changed cut is also a calibration population: finishBlockedPass()
	 * must retain the post-frame reallocation obligation so measured
	 * headroom is consumed by another minimax pass.  Handling that case here
	 * used to present the better cut but then declare the scene idle with the
	 * larger calibrated allowance unused.
	 *
	 * This branch also applies the final cut selected by a terminal bounded
	 * capacity certificate.  Retire only the mechanical measurement in that
	 * case.  Clearing the terminal evidence and its budget-limited witness
	 * makes the next blocked pass restart the identical search, visibly
	 * alternating between the same coarse and rich Lucy populations. */
	const BObolRetainedAllocationResult &completedAllocation =
	    this->d->lodRetainedAllocationCertificate;
	BObolLodCapacityEvidence::CompletedAllocationInputs completion;
	completion.revisionStamp = this->d->admissionRevisionStamp();
	completion.requestedSceneBudget =
	    completedAllocation.requestedSceneBudget;
	completion.certifiedPresentationBudget =
	    completedAllocation.certifiedPresentationBudget;
	completion.allocationCertificateCurrent =
	    completedPassRetainedAllocation &&
	    this->d->retainedAllocationCertificateCurrent(sceneLodState);
	completion.allocationCutsApplied =
	    this->d->retainedAllocationCutsApplied(sceneLodState);
	this->d->rewindLodSubmissionCursor();
	this->d->lodSubmissionPass.retire();
	this->d->lodRetainedPass.clearAdmittedWork();
	this->d->completeAppliedAllocation(completion);
    } else if (completedPassSuccessor ==
	    BObolLodAvailabilityScheduler::CompletedPassSuccessor::
		COMPLETE_RESIDENCY_DRAIN ||
	completedPassSuccessor ==
	    BObolLodAvailabilityScheduler::CompletedPassSuccessor::
		YIELD_TO_RESIDENT_GROWTH) {
	/* A completed pass cannot calibrate capacity while resident growth owns
	 * the shared cursor.  An active drain advances its typed transaction; an
	 * ordinary pass merely yields so the progressive pump can start that
	 * drain.  Both successors preserve the growth debt and leave exactly one
	 * scheduler responsible for the next pass. */
	const bool completeResidencyDrain = completedPassSuccessor ==
	    BObolLodAvailabilityScheduler::CompletedPassSuccessor::
		COMPLETE_RESIDENCY_DRAIN;
	this->d->rewindLodSubmissionCursor();
	this->d->lodSubmissionPass.retire();
	this->d->resetRetainedPassAnnotations();
	if (completeResidencyDrain)
	    (void)this->d->lodAvailabilityLedger.completeResidencyDrain();
    } else if (BObolLodAvailabilityScheduler::
	residentRefinementOwnsSuccessor(completedPassSuccessor)) {
	/* A resident suffix is availability work, not another capacity sample.
	 * Reallocating the unchanged occurrence population while its task is in
	 * flight spins the owner thread and cannot make a cut drawable.  Yield to
	 * the result edge when a producer exists; otherwise run one ordinary pass
	 * which can submit the missing request. */
	const bool submitResidentRequests = completedPassSuccessor ==
	    BObolLodAvailabilityScheduler::CompletedPassSuccessor::
		SUBMIT_RESIDENT_REQUESTS;
	this->d->rewindLodSubmissionCursor();
	this->d->lodSubmissionPass.beginFresh(
	    submitResidentRequests && !sources.empty());
	this->d->resetRetainedPassAnnotations();
	if (this->d->lodSubmissionPass.active()) {
	    this->d->advanceAdmissionRevision(
		BObolLodAdmissionRevisionDomain::AVAILABILITY);
	    this->markProgressiveWorkPending();
	}
    } else if (completedPassSuccessor ==
	BObolLodAvailabilityScheduler::CompletedPassSuccessor::
	    PRESENT_POINT_CALIBRATION) {
	/* A capacity search which was already active may finish before a point
	 * calibration consumes its frame, but it may not reproduce itself behind
	 * that waiting owner.  The completed reallocation is now the exact
	 * population which the point frame must measure. */
	this->d->rewindLodSubmissionCursor();
	this->d->lodSubmissionPass.retire();
	this->d->resetRetainedPassAnnotations();
	this->markProgressiveWorkPending();
	this->requestLodCapacityRender("lod-point-calibration-successor");
    } else if (completedPassSuccessor ==
	BObolLodAvailabilityScheduler::CompletedPassSuccessor::
	    CALIBRATE_CAPACITY) {
	/* A finite scene budget is a stable policy, not a timer to an eventual
	 * unbounded frame.  If this pass admitted a first wave, re-plan only
	 * after that wave renders and calibrates throughput.
	 *
	 * A quiet cut with substantial measured frame headroom gets another
	 * unchanged calibration frame even when this pass admitted nothing.
	 * The stable throughput EMA otherwise receives only one sample at each
	 * population and can stop at an artificially coarse fixed point (for
	 * example Generic Twin's tail at ~50k faces despite a 25 ms software
	 * frame and a 50 ms stable target).  These probes are bounded by the
	 * actual stable frame target and never relax the pixel-error demand. */
	const uint64_t stableTargetNanoseconds =
	    this->d->quietAllocationTargetFps() > 0.0f ?
	    static_cast<uint64_t>(1000000000.0L /
		static_cast<long double>(
		    this->d->quietAllocationTargetFps())) : 0;
	const BObolLodCapacitySearchCertificate &capacitySearch =
	    this->d->lodAdmissionEvidence.capacity().capacitySearch();
	const bool capacitySearchActive = capacitySearch.awaitingSample();
	/* Stable pass decisions require a duration for this retained cut.  GPU
	 * query latency is handled by the paired throughput calibration above;
	 * reusing that duration after the occurrence population changes is not a
	 * current-cut deadline measurement. */
	const uint64_t observedStableNanoseconds =
	    this->d->lodFrameBudget.cadPresentationNanosecondsAt(
		this->d->lodPresentationPointProxyPixelThreshold);
	/* A probe is useful only while it can establish a larger affordable cut.
	 * Three unchanged samples reject one-time setup noise.  Capacity growth is
	 * then tested by the next distinct admitted population; repeating the same
	 * cut further cannot prove that a richer cut is affordable. */
	/* Never classify a newly reached quiet cut from a single frame.  OSMesa
	 * in particular can pay shader/cache/setup work in the first traversal,
	 * while a compositor stall can perturb System GL.  Three samples remain
	 * a small bounded cost at the stable target and let subsequent ordinary
	 * traversal cost govern the retained budget. */
	BObolLodCapacityEvidence::CalibrationInputs calibrationInputs;
	calibrationInputs.observedNanoseconds = observedStableNanoseconds;
	calibrationInputs.passAdmittedWork =
	    this->d->lodRetainedPass.admittedWork();
	const BObolRetainedAllocationResult &capacityAllocation =
	    this->d->lodRetainedAllocationCertificate;
	const uint64_t activeAllocationPlan = sceneLodState ?
	    sceneLodState->activeCadAllocationPlan() : 0;
	const bool allocationPlanCurrent =
	    capacityAllocation.allocationPlanSerial != 0 &&
	    capacityAllocation.allocationPlanSerial == activeAllocationPlan;
	const bool allocationRevisionCurrent =
	    capacityAllocation.revisionStamp.same(
		this->d->admissionRevisionStamp());
	const bool allocationThresholdCurrent =
	    std::isfinite(capacityAllocation.pointProxyPixelThreshold) &&
	    std::fabs(capacityAllocation.pointProxyPixelThreshold -
		this->d->lodPresentationPointProxyPixelThreshold) <= 1.0e-6f;
	const bool allocationCostsValid =
	    capacityAllocation.selectedPresentationCost > 0 &&
	    capacityAllocation.pixelDemandPresentationCost > 0;
	const bool allocationBudgetCurrent =
	    capacityAllocation.requestedSceneBudget ==
		this->d->lodAdmissionEvidence.capacity().currentBudget();
	const bool allocationBudgetCertified =
	    allocationBudgetCurrent &&
	    capacityAllocation.certifiedPresentationBudget >=
		capacityAllocation.selectedPresentationCost;
	const bool allocationPopulationCurrent = sceneLodState &&
	    sceneLodState->cadAllocationPlanCoversCurrentPopulation(
		capacityAllocation.allocationPlanSerial,
		capacityAllocation.viewRevision(),
		capacityAllocation.policyRevision(),
		capacityAllocation.fixedCadPresentationCost);
	const bool allocationCutsApplied =
	    this->d->retainedAllocationCutsApplied(sceneLodState);
	const bool capacityBudgetFinite =
	    this->d->lodAdmissionEvidence.capacity().currentBudget() != SIZE_MAX;
	/* A renderer-wide ceiling may be the only difference between the richer
	 * retained occurrence cuts and the allocation currently on screen.  The
	 * allocation certificate is realized when that exact ceiling presents its
	 * selected cost; comparing only with the hidden retained cost makes a
	 * completed, drawable plan look perpetually stale.  The resulting
	 * zero-work capacity pass otherwise resubmits forever because no occurrence
	 * mutation can make those two currencies equal while the ceiling remains
	 * authoritative. */
	const bool allocationPresentationRealized =
	    this->d->retainedAllocationPresentationRealized(sceneLodState);
	const size_t allocationPresentationCost =
	    allocationPresentationRealized ?
		capacityAllocation.selectedPresentationCost : sceneActiveCost;
	size_t completedSubpixelOccurrences = 0;
	size_t completedStructuralBoxes = 0;
	const bool completedOccurrenceCoverageExact = sceneLodState &&
	    sceneLodState->lastCadPresentationFrameExact() &&
	    sceneLodState->lastCadPresentationOccurrenceCoverage(
		completedSubpixelOccurrences, completedStructuralBoxes);
	const size_t completedTerminalFailures = sceneLodState ?
	    sceneLodState->cadOccurrenceTerminalFailureCount() : 0;
	/* The projection histogram includes structural source records already
	 * represented by the exact frame's subpixel aggregate.  Those records are
	 * valid terminal presentations at the current view.  Only uncollapsed
	 * fallbacks in the framebuffer belong to structural repair. */
	const bool structuralFrontierPending =
	    BObolLodPresentationPolicy::nonterminalStructuralFrontier(
		completedOccurrenceCoverageExact, completedStructuralBoxes,
		completedTerminalFailures);
	const bool overBudgetAllocationClaimed =
	    !structuralFrontierPending &&
	    !this->d->lodStaticQualityTrial.capacityRejected() &&
	    this->d->lodPresentationPolicy.claimOverBudgetAllocation(
		allocationPlanCurrent && allocationRevisionCurrent &&
		    allocationThresholdCurrent && allocationCostsValid &&
		    allocationBudgetCurrent && allocationPopulationCurrent &&
		    capacityBudgetFinite,
		allocationCutsApplied,
		capacityAllocation.selectedPresentationCost,
		capacityAllocation.certifiedPresentationBudget,
		allocationPresentationCost);

	/* Select the effect-producing owner from one immutable completed-pass
	 * snapshot.  In particular, a current occurrence allocation may prove that
	 * a pending capacity sample first needs a ceiling-free handoff.  That
	 * normalization must happen before capacity calibration can alter evidence
	 * or install its own retained-allocation request. */
	BObolLodPresentationPolicy::CompletedPassInputs capacityHandoffInputs;
	capacityHandoffInputs.completed = completedPass != FALSE;
	/* The source cursor has reached its end.  Its mechanical retirement below
	 * is part of this transaction and is not a successor submission. */
	capacityHandoffInputs.submissionPending = false;
	capacityHandoffInputs.capacityTransactionPending =
	    this->d->lodAdmissionEvidence.capacity().capacityTransactionPending();
	capacityHandoffInputs.structuralFrontierPending =
	    structuralFrontierPending;
	capacityHandoffInputs.changedCut = completedPassChangedCut != FALSE;
	const BObolLodGenerationWorkStatus handoffGenerationWork = service ?
	    service->generationWorkStatus(generation) :
	    BObolLodGenerationWorkStatus();
	const bool handoffServiceQuiescent = !service ||
	    !handoffGenerationWork.hasResultWork();
	const bool handoffPopulationQuiescent =
	    handoffServiceQuiescent && retainedPopulationSettled &&
	    !this->d->lodPresentationTransaction.barrierPending() &&
	    !this->d->lodPresentationTransaction.publicationPending() &&
	    !this->d->lodAvailabilityLedger.residentGrowthPending();
	capacityHandoffInputs.populationQuiescent = handoffPopulationQuiescent;
	const size_t handoffReconciliationBudget =
	    this->d->lodPresentationPolicy.handoffReconciliationBudget();
	const bool allocationCertificateCurrent =
	    this->d->retainedAllocationCertificateCurrent(sceneLodState);
	capacityHandoffInputs.retainedAllocationCompleted =
	    allocationCertificateCurrent;
	capacityHandoffInputs.retainedAllocationCertified = allocationCutsApplied;
	capacityHandoffInputs.presentationLimitsReconciled =
	    BObolLodPresentationPolicy::presentationLimitsReconciled(
		capacityHandoffInputs.retainedAllocationCompleted,
		allocationCutsApplied,
		capacityAllocation.selectedPresentationCost,
		capacityAllocation.certifiedPresentationBudget,
		handoffReconciliationBudget);
	capacityHandoffInputs.retainedRefinementPending =
	    completedPassRefinementPending;
	capacityHandoffInputs.retainedRefinementBudgetBlocked =
	    completedPassBudgetBlocked;
	/* The allocation certificate belongs to the applied occurrence plan, not
	 * to the mechanical pass which happened to create it.  An unchanged
	 * presentation/barrier pass must continue the same bounded search using
	 * that certificate.  Requiring this pass to recompute the allocation made
	 * a terminal search alternate forever with a redundant reallocation. */
	const bool currentCapacityAllocation =
	    allocationPlanCurrent &&
	    allocationRevisionCurrent && allocationThresholdCurrent &&
	    allocationCostsValid &&
	    allocationBudgetCertified && allocationCutsApplied &&
	    capacityBudgetFinite;
	const bool pendingCapacitySample = BObolLodPresentationPolicy::
	    capacitySamplePending(
		this->d->lodAdmissionEvidence.capacity().capacitySearch().
		    awaitingSample(),
		currentCapacityAllocation, allocationPresentationRealized);
	const BObolLodPresentationPolicy::CompletedPassSelection
	    capacityPassSelection =
	this->d->lodPresentationPolicy.completedPassSelection(
	    capacityHandoffInputs, !overBudgetAllocationClaimed,
	    pendingCapacitySample,
	    pendingCapacitySample && !allocationPresentationRealized,
	    this->d->lodInteractiveProgressiveCeiling);
	if (capacityPassSelection.structuralFrontierOwns()) {
	    /* Any capacity sample describes a mesh/point occurrence population.
	     * Structural-only records make that population inexact, so retire only
	     * its measurement transaction.  The current budget remains available
	     * to the finite structural successor selected below. */
	    this->d->applyAdmissionEvidenceAction(
		BObolLodAdmissionPlanner::EvidenceAction::
		    INVALIDATE_CAPACITY_MEASUREMENT);
	}
	capacityOwnsCompletedPass = capacityPassSelection.capacityOwns();
	const BObolLodPresentationPolicy::CompletedPassOwner completedPassOwner =
	    capacityPassSelection.owner;
	calibrationInputs.allocationCutsApplied = currentCapacityAllocation;
	calibrationInputs.allocationPresentationRealized =
	    allocationPresentationRealized;
	calibrationInputs.activeCost =
	    BObolLodAdmissionPlanner::capacitySearchPresentedCost(
		allocationPresentationRealized, sceneActiveCost,
		capacityAllocation.selectedPresentationCost);
	calibrationInputs.boundedSearch = currentCapacityAllocation;
	calibrationInputs.candidateBudget = currentCapacityAllocation ?
	    capacityAllocation.certifiedPresentationBudget : 0;
	calibrationInputs.populationDigest = currentCapacityAllocation ?
	    capacityAllocation.selectedPopulationDigest : 0;
	calibrationInputs.populationIdentity = currentCapacityAllocation ?
	    capacityAllocation.selectedPopulationIdentity :
	    0;
	calibrationInputs.populationMinimumBudget = currentCapacityAllocation ?
	    capacityAllocation.selectedPresentationCost : 0;
	calibrationInputs.nextDistinctPopulationBudget =
	    currentCapacityAllocation ?
		capacityAllocation.nextDistinctPresentationBudget : 0;
	calibrationInputs.nextDistinctPopulationBudgetKnown =
	    currentCapacityAllocation &&
	    capacityAllocation.nextDistinctPresentationBudgetKnown;
	calibrationInputs.maximumCandidateBudget = currentCapacityAllocation ?
	    (capacitySearchActive ?
		capacitySearch.key().maximumCandidateBudget :
		capacityAllocation.maximumCapacitySearchBudget()) : 0;
	if (capacitySearchActive) {
	    /* Candidate budgets are coordinates in one frozen search domain.  The
	     * current retained allocation was built with that candidate as its
	     * marginal allowance, so deriving a new domain from the allocation
	     * would shrink maximumCandidateBudget after every miss.  That rekeys
	     * the certificate, loses its steady bracket, and can certify before the
	     * independently bounded static goal is ever attempted. */
	    calibrationInputs.searchKey = capacitySearch.key();
	} else {
	    const size_t capacityMinimumBudget =
		this->d->lodAdmissionEvidence.capacity().
		    capacitySearchMinimumBudget(std::max(
			sceneMinimumActiveCost,
			capacityAllocation.minimumPresentationCost),
			capacityAllocation.protectedFloorBudget,
			capacityAllocation.protectedFloorIdentity);
	    calibrationInputs.searchKey = this->d->capacitySearchKey(
		calibrationInputs.maximumCandidateBudget, capacityMinimumBudget,
		currentCapacityAllocation &&
		    !this->d->lodAdmissionEvidence.resources().anyPressure());
	}
	const uint64_t capacitySearchInitialTargetNanoseconds =
	    capacitySearchActive ? capacitySearch.activeTargetNanoseconds() :
	    (calibrationInputs.searchKey.startAtStatic ?
		calibrationInputs.searchKey.maximumTargetNanoseconds :
		calibrationInputs.searchKey.preferredTargetNanoseconds);
	/* The lower bracket belongs to the certificate's first target.  Seed only
	 * from this exact completed frame when its measured duration proves that
	 * target directly; evidence from a different deadline is not transferable. */
	calibrationInputs.knownSafeBudget =
	    allocationPresentationRealized && observedStableNanoseconds > 0 &&
	    observedStableNanoseconds <= capacitySearchInitialTargetNanoseconds ?
		calibrationInputs.activeCost : 0;
	capacitySuccessorDeferredByHandoff =
	    capacityPassSelection.deferredCapacitySuccessor;
	if (capacitySuccessorDeferredByHandoff)
	    deferredCalibrationInputs = calibrationInputs;
	/* An applied over-budget certificate is already the result of the
	 * capacity candidate named by this pass.  Its typed handoff below owns the
	 * only valid successors: local point aggregation, one bounded static
	 * attempt, or a terminal constraint.  Sending it through the generic
	 * fallback merely requests the same allocation again. */
	const BObolLodCapacityEvidence::CalibrationDecision calibration =
	    completedPassOwner !=
		BObolLodPresentationPolicy::CompletedPassOwner::CAPACITY ?
		    BObolLodCapacityEvidence::CalibrationDecision() :
		this->d->finishBlockedCapacityPass(calibrationInputs);
	/* A structural repair is already ordered by projected importance.  If its
	 * finite scene allowance cannot replace the entire exact box frontier,
	 * preserve the admitted prominent meshes and aggregate the remaining
	 * small-object tail before another pass.  This avoids tens of thousands of
	 * individually affordable frames while retaining immutable resident data
	 * for later views and faster renderers. */
	BObolLodPointProxyEvidence::Decision structuralAggregation;
	const size_t structuralTailBlockedCount =
	    completedStructuralRepair && !completedPointRelaxation ?
		completedMissingMeshBudgetBlockedCount : 0;
	const float structuralPointThresholdBefore =
	    this->d->lodPresentationPointProxyPixelThreshold;
	if (capacityPassSelection.structuralFrontierOwns() &&
	    structuralTailBlockedCount > 0 &&
	    !this->d->lodInteractionSession.active() &&
	    /* Structural coverage is discovered before the occurrence batch is
	     * necessarily installed.  Point aggregation only changes that batch;
	     * arming its completed-frame barrier before one exists blocks the very
	     * source admission which creates it.  Hidden-line and other direct
	     * presentation paths exposed this as an infinite "calibrating
	     * small-part aggregation" loop containing only structural boxes. */
	    sceneLodState && sceneLodState->hasCadPresentationAssemblies() &&
	    adaptivePointAggregationAllowed &&
	    this->d->pointProxyAggregationApplicable() &&
	    this->d->structuralPointAggregationRequiredForBudget(
		this->d->lodAdmissionEvidence.capacity().currentBudget())) {
	    const BObolLodAdmissionPlan structuralPlan =
		BObolLodAdmissionPlanner::planPointStructuralCoverageBlocked(
		    this->d->lodAdmissionEvidence, this->d->lodAdmissionCursor,
		    this->d->lodPresentationPointProxyPixelThreshold,
		    structuralTailBlockedCount);
	    this->d->commitAdmissionPlan(structuralPlan);
	    structuralAggregation = structuralPlan.pointProxyDecision;
	    if (structuralAggregation.changed) {
		this->d->publishCadPointProxyThreshold(
		    structuralAggregation.threshold);
		this->requestStructuralPointAdmissionFrame(
		    "lod-structural-tail-aggregation");
	    }
	}
	if (getenv("BOBOL_LOD_TRACE_STRUCTURAL_BUDGET") &&
	    structuralTailBlockedCount > 0)
	    bu_log("BObol LoD structural allocation tail=%zu "
		   "interactive=%d applicable=%d threshold=%.6g "
		   "next=%.6g changed=%d\n",
		   structuralTailBlockedCount,
		   this->d->lodInteractionSession.active() ? 1 : 0,
		   this->d->pointProxyAggregationApplicable() ? 1 : 0,
		   structuralPointThresholdBefore,
		   structuralAggregation.threshold,
		   structuralAggregation.changed ? 1 : 0);
	if (controller_lod_trace_enabled("BOBOL_LOD_TRACE_PASS",
		this->d->lodViewRevision.value())) {
	    static std::atomic<unsigned int> passTraceCount(0);
	    const unsigned int traceIndex = passTraceCount.fetch_add(1);
	    if (traceIndex < 256)
		bu_log("BObol LoD completed budget pass "
		       "owner=%u consume_annotations=%d "
		       "active_faces=%zu active_cost=%zu cost_budget=%zu admitted=%d "
		       "retained=%d start_static=%d demanded=%zu "
		       "preferred_ms=%.3f maximum_ms=%.3f "
		       "candidate_reallocation=%d search_active=%d "
		       "sample_frame=%d restart=%d result=%u phase=%u goal=%u "
		       "samples_remaining=%u candidates=%u total_candidates=%u "
		       "observed_ms=%.3f target_ms=%.3f "
		       "calibrated_mcost_s=%.3f allocation_current=%d "
		       "plan_current=%d revision_current=%d threshold_current=%d "
		       "costs_valid=%d "
		       "budget_certified=%d population_current=%d cuts_applied=%d "
		       "presentation_realized=%d presentation_cost=%zu "
		       "budget_finite=%d selected=%zu pixel_demand=%zu "
		       "certified_budget=%zu requested_budget=%zu "
		       "plan=%llu active_plan=%llu\n",
		       static_cast<unsigned int>(capacityPassSelection.owner),
		       capacityPassSelection.consumePassAnnotations ? 1 : 0,
		       sceneActiveFaces, sceneActiveCost,
		       this->d->lodAdmissionEvidence.capacity().currentBudget(),
		       this->d->lodRetainedPass.admittedWork() ? 1 : 0,
		       completedPassRetainedAllocation ? 1 : 0,
		       calibrationInputs.searchKey.startAtStatic ? 1 : 0,
		       calibrationInputs.maximumCandidateBudget,
		       calibrationInputs.searchKey.preferredTargetNanoseconds /
			   1000000.0,
		       calibrationInputs.searchKey.maximumTargetNanoseconds /
			   1000000.0,
		       calibration.candidateReallocation ? 1 : 0,
		       calibration.searchActive ? 1 : 0,
		       calibration.sampleFrame ? 1 : 0,
		       calibration.restartSubmission ? 1 : 0,
		       static_cast<unsigned int>(calibration.searchResult),
		       static_cast<unsigned int>(this->d->lodAdmissionEvidence.
			   capacity().capacitySearch().phase()),
		       static_cast<unsigned int>(this->d->lodAdmissionEvidence.
			   capacity().capacitySearch().goal()),
		       this->d->lodAdmissionEvidence.capacity().capacitySearch().
			   samplesRemaining(),
		       this->d->lodAdmissionEvidence.capacity().capacitySearch().
			   measuredCandidateCount(),
		       this->d->lodAdmissionEvidence.capacity().capacitySearch().
			   totalMeasuredCandidateCount(),
		       observedStableNanoseconds / 1000000.0,
		       stableTargetNanoseconds / 1000000.0,
		       static_cast<double>(
			   this->d->lodStableCalibratedRenderCostPerSecond /
			       1000000.0L),
		       currentCapacityAllocation ? 1 : 0,
		       allocationPlanCurrent ? 1 : 0,
		       allocationRevisionCurrent ? 1 : 0,
		       allocationThresholdCurrent ? 1 : 0,
		       allocationCostsValid ? 1 : 0,
		       allocationBudgetCertified ? 1 : 0,
		       allocationPopulationCurrent ? 1 : 0,
		       allocationCutsApplied ? 1 : 0,
		       allocationPresentationRealized ? 1 : 0,
		       allocationPresentationCost,
		       capacityBudgetFinite ? 1 : 0,
		       capacityAllocation.selectedPresentationCost,
		       capacityAllocation.pixelDemandPresentationCost,
		       capacityAllocation.certifiedPresentationBudget,
		       capacityAllocation.requestedSceneBudget,
		       static_cast<unsigned long long>(
			   capacityAllocation.allocationPlanSerial),
		       static_cast<unsigned long long>(activeAllocationPlan));
	}
	this->d->rewindLodSubmissionCursor();
	this->d->lodSubmissionPass.retire();
	applyCapacityCalibrationDecision(calibration);
	/*
	 * The per-occurrence minimum PoP prefix is a real lower bound on the
	 * triangle allocator.  In a scene with tens of thousands of tiny parts
	 * that floor can remain several times larger than the measured renderer
	 * budget even after every admissible cut has been coarsened.  Do not
	 * declare that 100-300 ms presentation stable merely because another
	 * provider scan cannot lower it.  Raise the existing camera-local point
	 * aggregation threshold and measure the resulting one-call batch.
	 *
	 * This is presentation-only: immutable meshes and their desired cuts
	 * remain resident, so a later view or faster renderer restores them
	 * without cache I/O or geometry rebuilding.
	 */
	if (capacityPassSelection.capacityOwns() &&
	    !structuralAggregation.changed &&
	    !this->d->lodAdmissionEvidence.capacity().capacityTransactionPending() &&
	    this->d->lodAdmissionEvidence.capacity().stableBudgetLimited() &&
	    !this->d->lodInteractionSession.active() &&
	    adaptivePointAggregationAllowed &&
	    this->d->retainedPointProxyAggregationApplicable() &&
	    sceneLodState && sceneLodState->hasCadPresentationAssemblies() &&
	    sceneActiveCost <= (sceneLodState ?
		sceneLodState->minimumActiveRenderCost() : sceneActiveCost) &&
	    sceneActiveCost > this->d->lodAdmissionEvidence.capacity().currentBudget() &&
	    stableTargetNanoseconds > 0 &&
	    observedStableNanoseconds >
		static_cast<long double>(stableTargetNanoseconds) * 1.20L) {
	    const BObolLodAdmissionPlan pressurePlan =
		BObolLodAdmissionPlanner::planPointInterrupted(
		    this->d->lodAdmissionEvidence, this->d->lodAdmissionCursor,
		    BObolLodPointCalibrationGoal::RESPONSIVE,
		    this->d->lodPresentationPointProxyPixelThreshold,
		    static_cast<uint64_t>(observedStableNanoseconds),
		    this->d->pointCalibrationTargetFps(
			BObolLodPointCalibrationGoal::RESPONSIVE));
	    this->d->commitAdmissionPlan(pressurePlan);
	    const BObolLodPointProxyEvidence::Decision &pressure =
		pressurePlan.pointProxyDecision;
	    if (pressure.changed) {
		this->d->publishCadPointProxyThreshold(pressure.threshold);
		this->d->lodPointQualityPhase.requestCalibration();
		/* The multiplicative pressure correction intentionally lands on
		 * the safe side of the target.  Its next unchanged frame continues
		 * the bounded bracket search, so terminal quality is the finest cut
		 * which meets the stable FPS contract. */
		this->requestLodCapacityRender("lod-stable-point-calibration");
	    }
	}
	/* Capacity progress is typed control state, not a diagnostic.  Publishing
	 * it here left the final report saying "measuring" after a later frame had
	 * certified the search.  QgProgressiveDiagnostics derives the current HUD
	 * label from the convergence snapshot instead. */
	this->d->lodRetainedPass.clearAdmittedWork();
	this->d->retireRetainedRefinementObservation();
	/* The capacity revision names a candidate population, not a completed
	 * mechanical scan.  Preserve it while a frame samples that candidate or
	 * while a terminal decision consumes its current allocation certificate.
	 * Advancing it after every no-op blocked pass invalidates the certificate
	 * which the handoff below must consume, reopening the same allocation and
	 * compaction forever. */
	if (calibration.restartSubmission)
	    this->d->advanceAdmissionRevision(
		BObolLodAdmissionRevisionDomain::CAPACITY);
    } else {
	this->d->lodSubmissionPass.setActive(!completedPass);
	if (completedPass)
	    this->d->lodRetainedPass.clearAdmittedWork();
	/* Completing an ordinary or handoff-owned mechanical pass is not a new
	 * capacity problem.  In particular, a presentation reconciliation may
	 * finish immediately after a bounded search reaches TERMINAL; clearing the
	 * limit here leaves the terminal certificate in place but lets the generic
	 * throughput planner exceed it.  Only the explicit view, policy,
	 * inventory, availability, or coverage transitions invalidate capacity
	 * evidence. */
    }

    /* A retained-admission allowance belongs to exactly one complete scene
     * pass.  Once that pass changes any cut, its carried remainder has been
     * consumed against the complete population selected by the minimax
     * ceiling.  No coverage/handoff successor is permitted to start another
     * all-occurrence allocation before that population is presented and the
     * policy pass is reset.  Doing so recomputed a fresh full-budget ceiling
     * while passing only the old few-unit remainder to the action; late
     * Hubble occurrences were consequently demoted from valid cut 4 to cut
     * 0. */
    if (completedPass && this->d->lodAdmissionCursor.retainedAdmission() &&
	completedPassChangedCut) {
	this->d->rewindLodSubmissionCursor();
	this->d->lodSubmissionPass.retire();
    }

    /* A single-occurrence static-quality allocation is deliberately hidden
     * behind the last completed renderer ceiling.  Changing the occurrence
     * cut therefore need not alter the currently submitted prefix, so the
     * ordinary presentation barrier may have no reason to request a frame.
     * Wake one exact replay explicitly; its completion advances the bounded
     * staircase from the already measured baseline.  Keeping this edge
     * render-serial based also makes GUI-idle detection wait for the actual
     * quality transition instead of reporting ready with richer geometry
     * stranded behind the ceiling. */
    if (completedPass && completedPassRetainedAllocation &&
	this->d->lodStaticQualityTrial.probing() &&
	this->d->lodInteractiveProgressiveCeiling >= 0 && sceneLodState &&
	sceneLodState->maximumActiveProgressiveCut() >
	    this->d->lodInteractiveProgressiveCeiling &&
	!this->d->lodSubmissionPass.active() &&
	!this->d->lodPresentationTransaction.barrierPending()) {
	this->markProgressiveWorkPending();
	this->requestLodCapacityRender("lod-static-overscan-allocation");
    }

    /*
     * Finish a motion-to-stable handoff only after a complete retained pass
     * made no further occurrence-cut changes.  Until this point the
     * renderer-wide ceiling is the only thing preventing the hidden retained
     * population from appearing in one unbounded frame.
     *
     * Keep the small-part aggregation threshold for the first ceiling-free
     * frame.  Its measured calibration below will relax or tighten that
     * threshold without touching the immutable mesh generations.
     */
    /* A retained-allocation commit proves the owner-thread CAD revision it
     * observed, but it cannot predict a provider result which is still in
     * flight.  Releasing the global deadline ceiling while that stream was
     * growing made each newly installed batch invalidate the measured
     * population, producing an exact constrained -> release -> deadline
     * cycle on 50k warm-cache scenes.  Finish handoff only after both the
     * immutable-result stream and its presentation/coalescing edges are
     * quiet.  The resident-growth policy below supplies the eventual
     * scene-wide retry rather than busy-scanning while workers run. */
    BObolLodPresentationPolicy::CompletedPassInputs handoffInputs;
    handoffInputs.completed = completedPass != FALSE;
    handoffInputs.submissionPending =
	this->d->lodSubmissionPass.active() != FALSE;
    handoffInputs.capacityTransactionPending =
	this->d->lodAdmissionEvidence.capacity().capacityTransactionPending();
    handoffInputs.changedCut = completedPassChangedCut != FALSE;
    const BObolLodGenerationWorkStatus handoffGenerationWork = service ?
	service->generationWorkStatus(generation) :
	BObolLodGenerationWorkStatus();
    const bool handoffServiceQuiescent = !service ||
	!handoffGenerationWork.hasResultWork();
    handoffInputs.populationQuiescent =
	handoffServiceQuiescent && retainedPopulationSettled &&
	!this->d->lodPresentationTransaction.barrierPending() &&
	!this->d->lodPresentationTransaction.publicationPending() &&
	!this->d->lodAvailabilityLedger.residentGrowthPending();
    const size_t handoffReconciliationBudget =
	this->d->lodPresentationPolicy.handoffReconciliationBudget();
    const BObolRetainedAllocationResult &allocationCertificate =
	this->d->lodRetainedAllocationCertificate;
    const bool allocationCertificateCurrent =
	this->d->retainedAllocationCertificateCurrent(sceneLodState);
    const bool handoffAllocationCutsApplied =
	this->d->retainedAllocationCutsApplied(sceneLodState);
    handoffInputs.retainedAllocationCompleted =
	allocationCertificateCurrent;
    handoffInputs.retainedAllocationCertified =
	handoffAllocationCutsApplied;
    handoffInputs.presentationLimitsReconciled =
	BObolLodPresentationPolicy::presentationLimitsReconciled(
	    handoffInputs.retainedAllocationCompleted,
	    handoffAllocationCutsApplied,
	    allocationCertificate.selectedPresentationCost,
	    allocationCertificate.certifiedPresentationBudget,
	    handoffReconciliationBudget);
    handoffInputs.retainedRefinementPending =
	completedPassRefinementPending;
    handoffInputs.retainedRefinementBudgetBlocked =
	completedPassBudgetBlocked;
    size_t handoffSubpixelOccurrences = 0;
    size_t handoffStructuralBoxes = 0;
    const bool handoffOccurrenceCoverageExact = sceneLodState &&
	sceneLodState->lastCadPresentationFrameExact() &&
	sceneLodState->lastCadPresentationOccurrenceCoverage(
	    handoffSubpixelOccurrences, handoffStructuralBoxes);
    const size_t handoffTerminalFailures = sceneLodState ?
	sceneLodState->cadOccurrenceTerminalFailureCount() : 0;
    handoffInputs.structuralFrontierPending =
	BObolLodPresentationPolicy::nonterminalStructuralFrontier(
	    handoffOccurrenceCoverageExact, handoffStructuralBoxes,
	    handoffTerminalFailures);
    BObolLodPresentationPolicy::CompletedPassSelection handoffSelection;
    if (!capacityOwnsCompletedPass) {
	const bool handoffCapacitySamplePending =
	    BObolLodPresentationPolicy::capacitySamplePending(
		this->d->lodAdmissionEvidence.capacity().capacitySearch().
		    awaitingSample(),
		allocationCertificateCurrent && handoffAllocationCutsApplied,
		this->d->retainedAllocationPresentationRealized(sceneLodState));
	handoffSelection =
	    this->d->lodPresentationPolicy.completedPassSelection(
		handoffInputs, false,
		handoffCapacitySamplePending,
		handoffCapacitySamplePending &&
		    !this->d->retainedAllocationPresentationRealized(
			sceneLodState),
		this->d->lodInteractiveProgressiveCeiling);
	if (handoffSelection.consumePassAnnotations) {
	    handoffInputs.capacityTransactionPending = false;
	    handoffInputs.changedCut = false;
	}
    }
    BObolLodPresentationPolicy::CompletedPassDecision handoff;
    /* A capacity-owned completion may retire unrelated observation data, but
     * it may not run the handoff reducer after changing capacity evidence.
     * Selection already normalized the one case where the handoff must
     * precede a pending sample.  Structural ownership still runs completePass:
     * that operation consumes the ordinary pass's richer-cut observation so
     * advanceStableLodReducerIfReady() can start the finite structural
     * successor below. */
    if (!capacityOwnsCompletedPass)
	handoff = this->d->lodPresentationPolicy.completePass(handoffInputs);
    if (completedPass && controller_lod_trace_enabled(
	    "BOBOL_LOD_TRACE_PASS", this->d->lodViewRevision.value())) {
	static std::atomic<unsigned int> handoffTraceCount(0);
	const unsigned int traceIndex = handoffTraceCount.fetch_add(1);
	if (traceIndex < 512)
	    bu_log("BObol LoD handoff pass owner=%u consume_annotations=%d "
		   "pending=%d rescan=%d changed=%d "
	       "reconciled=%d structural=%d "
	       "allocation=%d certified=%d selected=%zu budget=%zu "
	       "quiescent=%d "
	       "retained=%d blocked=%d presentation_pending=%d "
	       "finish=%d request_allocation=%d request_rescan=%d "
		   "request_local_reduction=%d retire=%d\n",
		   static_cast<unsigned int>(capacityOwnsCompletedPass ?
		       BObolLodPresentationPolicy::CompletedPassOwner::CAPACITY :
		       handoffSelection.owner),
		   handoffSelection.consumePassAnnotations ? 1 : 0,
		   handoffInputs.submissionPending ? 1 : 0,
	       handoffInputs.capacityTransactionPending ? 1 : 0,
	       handoffInputs.changedCut ? 1 : 0,
	       handoffInputs.presentationLimitsReconciled ? 1 : 0,
	       handoffInputs.structuralFrontierPending ? 1 : 0,
	       handoffInputs.retainedAllocationCompleted ? 1 : 0,
	       handoffInputs.retainedAllocationCertified ? 1 : 0,
	       allocationCertificate.selectedPresentationCost,
	       allocationCertificate.certifiedPresentationBudget,
	       handoffInputs.populationQuiescent ? 1 : 0,
	       handoffInputs.retainedRefinementPending ? 1 : 0,
	       handoffInputs.retainedRefinementBudgetBlocked ? 1 : 0,
	       this->d->lodPresentationPolicy.handoffPresentationPending() ? 1 : 0,
	       handoff.finishHandoff ? 1 : 0,
	       handoff.requestRetainedAllocation ? 1 : 0,
		   handoff.requestRetainedRescan ? 1 : 0,
		   handoff.requestLocalPresentationReduction ? 1 : 0,
		   handoff.retireRetainedObservation ? 1 : 0);
    }

    const bool handoffResidentPopulationPending =
	!handoffServiceQuiescent ||
	this->d->lodPresentationTransaction.publicationPending();
    const bool handoffNeedsIndependentResidentGrowth =
	BObolLodAvailabilityScheduler::needsIndependentResidentGrowth(
	    handoffResidentPopulationPending,
	    this->d->lodAdmissionEvidence.capacity().capacitySearch().
		awaitingSample(), true);
    if (completedPass && completedPassRetainedAllocation &&
	this->d->lodPresentationPolicy.handoffPending() &&
	handoffNeedsIndependentResidentGrowth) {
	/* Coalesce every late completion/publication into one new allocation
	 * after the stream becomes idle.  This is a liveness witness as well as
	 * a debounce: without it the handoff can remain armed after the last
	 * worker result, while immediately restarting here wastes an O(scene)
	 * pass for every result batch.  A capacity candidate's suffix producer and
	 * a retained cut's own presentation barrier are not resident growth.
	 * Treating either as a separate population edge
	 * scheduled another allocation after every coherent frame and replayed a
	 * tiny set of cuts forever. */
	this->d->lodAvailabilityLedger.noteRicherPrefixAvailable();
	this->markProgressiveWorkPending();
    }

    const auto beginSceneWideHandoffAllocation =
	[this, &sources, sceneLodState](size_t reconciliationBudget) {
	    const bool applyCurrentCertificate =
		this->d->retainedAllocationApplicationPending(sceneLodState);
	    /* Stamp the replacement problem before deriving its allocation
	     * certificate.  Reversing this order invalidates the certificate in
	     * the same transition and leaves ALLOCATION_REQUIRED self-enabling.
	     * A current certificate whose cuts have not yet reached the retained
	     * population is already the authoritative problem, however.  Advancing
	     * CAPACITY while starting its application pass invalidates that plan
	     * before the action can consume its occurrence stamps and rebuilds the
	     * same certificate indefinitely. */
	    if (!applyCurrentCertificate)
		this->d->advanceAdmissionRevision(
		    BObolLodAdmissionRevisionDomain::CAPACITY);
	    if (reconciliationBudget > 0)
		this->d->requestPresentationReconciliation(
		    reconciliationBudget);
	    else
		this->d->requestRetainedReallocation();

	    this->beginSceneWideCapacitySubmission(
		sources.empty() ? FALSE : TRUE);
	    if (this->d->lodSubmissionPass.active())
		this->markProgressiveWorkPending();
	};

    if (handoff.requestRetainedAllocation) {
	/* A targeted source/result delta may be the last pass after the worker
	 * stream becomes quiet.  It cannot release the presentation handoff, but
	 * no external edge remains to request the authoritative allocation.  Start
	 * that transaction now and keep the existing constrained framebuffer on
	 * screen while its bounded owner-thread slices advance. */
	const size_t reconciliationBudget =
	    this->d->lodPresentationPolicy.handoffReconciliationBudget();
	beginSceneWideHandoffAllocation(reconciliationBudget);
    }
    if (handoff.requestLocalPresentationReduction) {
	/* The occurrence allocator has proved that its current point/mesh split
	 * cannot replace the temporary global cut inside the handoff budget.
	 * Coarsen only the independently submitted, visually insignificant tail,
	 * then build another complete importance allocation.  Prominent/selected
	 * occurrences are excluded by the point-proxy classifier, so this retains
	 * their local PoP priority instead of uniformly clipping the whole scene. */
	size_t activePayloads = 0;
	size_t satisfiedPayloads = 0;
	size_t memoryLimitedPayloads = 0;
	if (sceneLodState)
	    sceneLodState->convergencePayloadCounts(activePayloads,
		satisfiedPayloads, memoryLimitedPayloads);
	const size_t unresolved = std::max<size_t>(
	    1, activePayloads > satisfiedPayloads ?
		activePayloads - satisfiedPayloads : activePayloads);
	BObolLodPointProxyEvidence::Decision reduction;
	if (adaptivePointAggregationAllowed &&
	    this->d->retainedPointProxyAggregationApplicable()) {
	    const BObolLodAdmissionPlan reductionPlan =
		BObolLodAdmissionPlanner::planPointStructuralCoverageBlocked(
		    this->d->lodAdmissionEvidence,
		    this->d->lodAdmissionCursor,
		    this->d->lodPresentationPointProxyPixelThreshold,
		    unresolved);
	    this->d->commitAdmissionPlan(reductionPlan);
	    reduction = reductionPlan.pointProxyDecision;
	}
	if (reduction.changed) {
	    this->d->publishCadPointProxyThreshold(reduction.threshold);
	    this->d->resetRetainedAdmissionQualityProof();
	    const size_t retryBudget = handoffReconciliationBudget > 0 ?
		handoffReconciliationBudget :
		allocationCertificate.certifiedPresentationBudget;
	    beginSceneWideHandoffAllocation(retryBudget);
	} else {
	    /* The ordinary quiet budget is not the final fidelity limit for an
	     * event-driven static view.  If no small-part representation can reduce
	     * the occurrence-local minimum, try that minimum exactly once under the
	     * longer static deadline while retaining the completed constrained
	     * framebuffer. */
	    size_t presentedCost = handoffReconciliationBudget;
	    if (sceneLodState &&
		this->d->lodInteractiveProgressiveCeiling >= 0) {
		const size_t presentedCadCost = sceneLodState->
		    cadRenderCostAtProgressiveCutCeiling(
			this->d->lodInteractiveProgressiveCeiling);
		presentedCost = BObolLodAdmissionPlanner::
		    canonicalSceneCostAtCadCeiling(
			sceneLodState->activeRenderCost(),
			sceneLodState->activeCadRenderCost(),
			presentedCadCost);
	    }
	    const uint64_t currentCadSampleNanoseconds =
		this->d->lodFrameBudget.
		    cadPresentationNanosecondsAt(
			this->d->lodPresentationPointProxyPixelThreshold);
	    const size_t staticBudget = BObolLodQualityPolicy::
		staticLocalMinimumRetryBudget(
		    presentedCost,
		    allocationCertificate.selectedPresentationCost,
		    allocationCertificate.pixelDemandPresentationCost,
		    currentCadSampleNanoseconds,
		    this->d->prominentQualityPresentationDeadline());
	    if (!this->d->lodStaticQualityTrial.blocksNewTrial() &&
		staticBudget > handoffReconciliationBudget) {
		this->d->lodStaticQualityTrial.begin(
		    this->d->lodPresentationPointProxyPixelThreshold);
		this->d->lodPresentationPolicy.armHandoff(
		    false, presentedCost, staticBudget);
		beginSceneWideHandoffAllocation(staticBudget);
		if (controller_lod_trace_enabled("BOBOL_LOD_TRACE_HEADROOM",
			this->d->lodViewRevision.value()))
		    bu_log("BObol LoD static local-minimum trial "
			   "presented=%zu selected=%zu budget=%zu "
			   "elapsed_ms=%.3f deadline_ms=%.3f\n",
			   presentedCost,
			   allocationCertificate.selectedPresentationCost,
			   staticBudget,
			   currentCadSampleNanoseconds / 1000000.0,
			   this->d->prominentQualityPresentationDeadline() /
			       1000000.0);
	    } else {
		/* The bounded static attempt also could not encode a complete local
		 * population.  Preserve the last completed framebuffer and wait for a
		 * real view, resource, or user-policy edge instead of retrying it. */
		append_controller_lod_diagnostic(
		    this->d->lastLodDiagnostics,
		    SbString("retained-allocation"),
		    "protected visible minimum exceeds the measured static frame "
		    "budget; retaining the last completed frame");
		if (controller_lod_trace_enabled("BOBOL_LOD_TRACE_HEADROOM",
			this->d->lodViewRevision.value()))
		    bu_log("BObol LoD static overscan local reduction saturated "
			   "active=%d rejected=%d ceiling=%d\n",
			   this->d->lodStaticQualityTrial.inProgress() ? 1 : 0,
			   this->d->lodStaticQualityTrial.capacityRejected() ? 1 : 0,
			   this->d->lodInteractiveProgressiveCeiling);
		this->d->lodPresentationPolicy.cancelHandoff();
		BObolLodStaticQualityTrial::Constraint constraint;
		constraint.reason =
		    BObolLodStaticQualityTrial::ConstraintReason::
			PROTECTED_MINIMUM;
		constraint.revisionStamp = this->d->admissionRevisionStamp();
		constraint.committedCeiling =
		    this->d->lodInteractiveProgressiveCeiling;
		constraint.candidateCeiling =
		    this->d->lodInteractiveProgressiveCeiling;
		constraint.candidateCost = std::max<size_t>(1,
		    allocationCertificate.selectedPresentationCost);
		constraint.allowedCost = handoffReconciliationBudget;
		(void)this->d->lodStaticQualityTrial.
		    constrainPresented(constraint);
	    }
	}
    }
    /* The policy distinguishes an unsatisfied quality observation from an
     * actual progress witness.  Retiring only the former prevents a
     * performance-limited terminal cut from becoming an endless compaction
     * defer/BACKGROUND loop.  A later result, camera/policy epoch, or capacity
     * edge starts a fresh pass from the retained cut. */
    if (handoff.retireRetainedObservation)
	this->d->lodRetainedPass.clearRefinementPending();
    if (handoff.finishHandoff) {
	BObolViewLodState *presentationState =
	    this->d->viewAttachment->getViewLodState();
	const BObolLodStaticQualityTrial::HandoffCompletion staticHandoff =
	    this->d->lodStaticQualityTrial.completeOccurrenceHandoff(
		this->d->admissionRevisionStamp(),
		this->d->lodInteractiveProgressiveCeiling);
	if (staticHandoff.completedRejectedConstraint) {
	    const size_t constrainedBudget = this->d->lodStaticQualityTrial.
		constrainedPresentationBudgetFor(
		    this->d->admissionRevisionStamp());
	    this->d->acceptStaticPresentationConstraint(constrainedBudget);
	}
	/* Retained occurrence cuts and their immutable PoP suffix are the
	 * continuity baseline across camera epochs.  The former normalization
	 * path rewrote every cut to its minimum merely because a renderer-only
	 * ceiling had protected one handoff frame.  It then walked the same
	 * resident data upward again, producing the conspicuous coarse flash after
	 * every zoom and invalidating otherwise reusable command records.
	 *
	 * Remove only the reversible ceiling and measure the existing cut when the
	 * completed pass actually reconciled the retained occurrences.  The
	 * revision-bound reconciliation budget prevents a deadline recovery from
	 * treating its cheaper constrained frame as permission to retry the richer
	 * cut immediately.
	 *
	 * The endpoint render remains deadline-bounded and double buffered.  An
	 * explicit later capacity/view edge can relax a preserved presentation cut;
	 * memory-pressure compaction remains the sole authority for shrinking the
	 * retained occurrence prefixes. */
	if (staticHandoff.releaseRendererCeiling) {
	    this->d->publishCadProgressiveCeiling(-1);
	}
	const size_t progressivePayloadCount = presentationState ?
	    presentationState->cadProgressivePayloadCount() : 0;
	if (BObolLodPresentationPolicy::
		capacityProducerRequiredAfterHandoff(
		    capacitySuccessorDeferredByHandoff, handoff.finishHandoff,
		    progressivePayloadCount)) {
	    /* The handoff consumed the allocation pass because its exact sample
	     * first required a ceiling-free presentation.  Recreate that one
	     * displaced producer now; the search begins in PRESENTING and consumes
	     * the same frame requested below, so no second owner or repaint is
	     * introduced. */
	    const BObolLodCapacityEvidence::CalibrationDecision deferred =
		this->d->finishBlockedCapacityPass(deferredCalibrationInputs);
	    applyCapacityCalibrationDecision(deferred);
	    if (deferred.restartSubmission)
		this->d->advanceAdmissionRevision(
		    BObolLodAdmissionRevisionDomain::CAPACITY);
	}
	/* A rejected richer cut completes the search, but the predecessor is still
	 * a valid event-driven static frame.  Retain that phase after occurrence
	 * reconciliation so unrelated HUD, selection, or screenshot redraws use
	 * the same deadline which proved it.  Camera/resource/capacity transitions
	 * explicitly invalidate the phase elsewhere. */
	if (presentationState)
	    this->d->publishCadCameraMotionFrameReuse(FALSE);
	if (presentationState &&
	    presentationState->hasCadPresentationAssemblies() &&
	    this->d->lodPresentationPointProxyPixelThreshold > 1.01f)
	    this->d->lodPointQualityPhase.requestHandoffConfirmation();
	else
	    this->d->lodPointQualityPhase.completeCalibration();
	/* The motion-time renderer ceiling may have prevented an otherwise
	 * resident occurrence from advancing at all.  That leaves a real richer
	 * demand but no changed cut, worker, or result which could schedule the
	 * next pass.  Preserve the bounded first ceiling-free presentation, then
	 * turn that demand into the existing post-frame rescan witness.  Leaving
	 * the raw retained-pending annotation armed here creates an unwitnessed
	 * progressive/compaction loop; submitting immediately would skip the
	 * handoff frame and could expose an unbounded population. */
	if (handoff.requestRetainedRescan) {
	    this->d->lodRetainedPass.clearRefinementPending();
	    this->d->requestCapacityRescan();
	}
	/* The handoff population was a reversible safety presentation, not the
	 * bounded search's successor allocation.  If the search still owns an
	 * ALLOCATING candidate, create that producer explicitly now.  Treating the
	 * certificate's broad "active" predicate as a render request only repaints
	 * the safe population forever without applying the candidate. */
	(void)this->scheduleCapacityCandidateAllocationIfReady();
	this->requestLodCapacityRender(staticHandoff.measureCeilingFreeCandidate ?
	    "lod-static-ceiling-free-candidate" : "lod-stable-handoff");
    }

    /* A retained-prefix recovery can discover that the current occurrence
     * population is already at its minimum cut.  No geometry changes in that
     * case, so no presentation barrier is requested and completeRenderTiming()
     * will not be called merely to retire this planning latch.  Complete the
     * no-op recovery here; recoveries which did change a cut still pass
     * through the render barrier below and are retired by the measured-frame
     * path. */
    if (completedPass && !completedPassChangedCut)
	(void)this->completePointTriangleRecoveryIfReady();
    const bool recoveryPresentationRequired =
	this->d->lodPointQualityPhase.requiresRecoveryPresentation(
	    completedPass, completedPassChangedCut,
	    this->d->lodSubmissionPass.active() != FALSE,
	    this->d->lodPresentationTransaction.barrierPending());
    const BObolRetainedAllocationResult &completedAllocation =
	this->d->lodRetainedAllocationCertificate;
    const bool pointProtectionPresentationRequired =
	completedPass && completedPassRetainedAllocation && sceneLodState &&
	completedAllocation.pointProxyProtectionChanged &&
	(!sceneLodState->cadPointProxyProtectionClassified() ||
	 !sceneLodState->lastCadPresentationFrameExact());
    if (!this->d->lodSubmissionPass.active() &&
	(this->d->lodRetainedPass.cutAdvanced() ||
	 recoveryPresentationRequired ||
	 pointProtectionPresentationRequired) &&
	(boundedScenePass || recoveryPresentationRequired ||
	 pointProtectionPresentationRequired ||
	 completedPresentationRepair ||
	 this->d->lodRetainedPass.refinementPending() ||
	 this->d->lodPresentationPolicy.handoffPending())) {
	/* Richer prefixes selected by the completed pass are already in memory;
	 * expose that coherent budgeted wave in one completed frame.  This
	 * presentation barrier is also required when
	 * the just-completed pass reached every requested cut: in that case
     * retained-pass refinement pending is false, but the motion-to-stable
	 * handoff still needs one frame with the newly selected cuts before a
	 * second unchanged pass may remove its renderer-wide ceiling.  Gating
	 * this on "pending" stranded the handoff forever at large-scene scale.
	 * Retargeting is metadata/draw-count only; no provider task, cache read,
	 * or geometry rebuild is involved. */
	this->d->retireRetainedRefinementObservation();
	/* Applying a certified occurrence allocation does not change the capacity
	 * problem which produced it.  Keep that plan current until the requested
	 * frame presents it; the frame is the measurement witness for the same
	 * candidate.  An ordinary cut mutation has no such complete-population
	 * certificate and must still invalidate prior capacity evidence. */
	if (!this->d->retainedAllocationCutsApplied(sceneLodState))
	    this->d->advanceAdmissionRevision(
		BObolLodAdmissionRevisionDomain::CAPACITY);
	this->scheduleLodRefinementFrame(
	    pointProtectionPresentationRequired ?
		"lod-point-protection" :
	    (completedPresentationRepair ?
		"lod-presentation-repair" : "lod-cut"));
    }
    /* The bounded calibration series may end before its first unchanged,
     * reusable CAD replay.  Request one explicit terminal probe now, while
     * this pass still owns the progress edge.  Its exact view/policy/budget
     * witness is one-shot; no later selection or HUD repaint may substitute
     * for this frame or reopen a view which already reported stable. */
    if (completedPass)
	this->advanceStableLodReducerIfReady();
    if (completedPass && !this->d->lodSubmissionPass.active())
	this->d->lodFrameBudget.revokeDiscreteTrial();
    if (completedPass)
	this->d->lodSubmissionIntent.setRetainedAdmission(false);
    if (completedPass)
	this->d->lodSubmissionIntent.setPresentationRepair(false);
    if (this->d->lodSubmissionPass.active())
	this->markProgressiveWorkPending();

    /* Large compact passes are intentionally consumed in small GUI work
	 * slices.  Rebuilding the complete command plan after every 3 ms slice
	 * turns a sub-second metadata scan into minutes of interrupted frames.
	 * The accumulated cut-advanced latch above installs one coherent barrier
	 * after the pass completes. */
    if (this->d->lastLodUpdatedCutCount > 0 &&
	(!boundedScenePass || completedPass)) {
	this->d->lodCompactionPolicy.requestAfter(bu_gettime(), 750000);
	this->requestLodCapacityRender("lod-cut");
    }
    return size_to_int_saturated(
	       static_cast<size_t>(this->d->lastLodSubmittedTaskCount));
}

int
BObolViewController::applyLodResults(BObolLodService *service,
			       size_t maxResults,
			       size_t maxEstimatedBytes,
			       uint64_t generation)
{
    if (!service)
	service = this->d->lodService;

    this->d->lastLodResultCount = 0;
    this->d->lastLodMatchedResultCount = 0;
    this->d->lastLodAppliedResultCount = 0;
    this->d->lastLodRejectedResultCount = 0;
    this->d->lastLodUnmatchedResultCount = 0;
    this->d->lastLodDiagnostics = "";

    if (!service) {
	this->d->lastLodDiagnostics = "LoD service is not configured";
	return -1;
    }

    const uint64_t drainGeneration = generation != 0 ? generation :
	this->d->lodActiveGeneration;
    if (drainGeneration == 0) {
	this->d->lastLodDiagnostics =
	    "LoD result drain requires an owned generation";
	return 0;
    }

    std::vector<BObolLodResult> drained;
    this->d->lastLodResultCount = service->drainGenerationResults(
	drained, drainGeneration,
	maxResults, maxEstimatedBytes);
    if (this->d->lastLodResultCount == 0)
	return 0;

    BObolLodPublicationTelemetryRecord publicationTelemetry;
    publicationTelemetry.processed = this->d->lastLodResultCount;

    BObolViewLodState *viewState =
	this->d->viewAttachment->getViewLodState();
    SoBRLLodUpdateAction update;
    update.setViewLodState(viewState);
    /*
     * Compact results already carry both the retained source token and their
     * exact occurrence key.  Resolve the token through the scene controller's
     * structural index and mutate the view payload map directly.  The index
     * is rebuilt only after a genuine structural scene mutation; the steady
     * box->mesh and PoP-cut path is O(1) per result.
     *
     * Keep the action only for non-compact SoBRLMeshShape results.  There is
     * no extra traversal cost on the compact CAD path and no duplicated source
     * geometry or presentation state.
     */
    unsigned int directMatched = 0;
    unsigned int directApplied = 0;
    unsigned int directRejected = 0;
    unsigned int directRetainedPresentationCount = 0;
    size_t directResidentPopulationAdvancedCount = 0;
    size_t genericResidentPopulationCandidateCount = 0;
    SbBool partialRefinementCandidate = FALSE;
    SbBool currentDemandReplayCandidate = FALSE;
    SbBool residentGrowthAdmissionCandidate = FALSE;
    /*
     * GED views render the shared CAD scene plus a view-local scene.  The
     * view controller's sceneController indexes only the latter, so asking it
     * to resolve a shared sourceRoutingId misses and sends every result
     * through a full action traversal.  Build the tiny top-level source route
     * table once for this drained batch.  Source nodes terminate collection,
     * so this does not walk their compact occurrence populations.
     */
    std::unordered_map<uint64_t, SoBRLDatabaseSource *> renderSourceRoutes;
    {
	const std::vector<SoBRLDatabaseSource *> renderSources =
	    controller_render_database_source_roots(this);
	renderSourceRoutes.reserve(renderSources.size());
	for (SoBRLDatabaseSource *source : renderSources) {
	    if (!source)
		continue;
	    const uint64_t routingId = source->getCompactSourceRoutingId();
	    if (routingId)
		renderSourceRoutes[routingId] = source;
	}
    }
    for (size_t i = 0; i < drained.size(); i++) {
	/* Capture the provider's actual completion status before authentication
	 * can normalize an obsolete result to SUPERSEDED.  This aggregate is
	 * intentionally identity-free and is safe in sanitized telemetry. */
	publicationTelemetry.noteProviderStatus(drained[i].providerStatus);
	/*
	 * Resolve a compact result's retained source token once.  In particular,
	 * stale-epoch arbitration must not use the source-agnostic generic
	 * lookup: that lookup scans every resident occurrence and made a burst of
	 * 2,048 warm results quadratic on a 50,000-leaf scene.
	 */
	SoBRLDatabaseSource *route = NULL;
	if (drained[i].request.sourceRoutingId != 0 &&
	    drained[i].request.occurrenceKey.getLength() > 0) {
	    const auto renderRoute = renderSourceRoutes.find(
		drained[i].request.sourceRoutingId.value());
	    if (renderRoute != renderSourceRoutes.end())
		route = renderRoute->second;
	    else
		route = this->d->sceneController.findDatabaseSourceRoutingId(
		    drained[i].request.sourceRoutingId.value());
	}
	if (getenv("BOBOL_LOD_TRACE_REJECTIONS") &&
	    drained[i].request.sourceRoutingId != 0 &&
	    drained[i].request.occurrenceKey.getLength() > 0 &&
	    !route) {
	    static std::atomic<unsigned int> routeMissTraceCount(0);
	    const unsigned int traceIndex =
		routeMissTraceCount.fetch_add(1);
	    if (traceIndex < 64)
		bu_log("BObol LoD rejection route-miss object=%s "
		       "occurrence=%s routing=%llu\n",
		       drained[i].request.objectName.getString(),
		       drained[i].request.occurrenceKey.getString(),
		       static_cast<unsigned long long>(
			   drained[i].request.sourceRoutingId.value()));
	}
	const auto findResidentCad = [&]() {
	    if (!viewState)
		return static_cast<const BObolViewLodState::CadPayload *>(NULL);
	    if (drained[i].request.sourceRoutingId != 0) {
		if (!route || drained[i].request.sourcePopulationEpoch == 0 ||
		    drained[i].request.sourcePopulationEpoch.value() !=
			route->getCompactPopulationEpoch())
		    return static_cast<const
			BObolViewLodState::CadPayload *>(NULL);
		return viewState->findCadForResult(route, drained[i]);
	    }
	    return viewState->findCadForResult(drained[i]);
	};
	const BObolViewLodState::CadPayload *residentCadBefore =
	    findResidentCad();
	const BObolViewLodState::MeshPayload *residentMeshBefore = viewState ?
	    viewState->findMeshForResult(drained[i]) : NULL;
	BObolLodPublicationTelemetryRecord::ResultSample resultSample;
	const bool captureResultSample = this->d->lodTelemetry &&
	    drained[i].request.sourceRoutingId != 0 &&
	    drained[i].request.occurrenceKey.getLength() > 0;
	if (captureResultSample)
	    controller_lod_capture_result_sample_before(
		resultSample, drained[i], residentCadBefore);
	/*
	 * A resident PoP asset is cumulative and independent of the camera
	 * epoch which asked the worker to append its newest suffix.  Continuous
	 * wheel/trackpad input can advance the view several times while one large
	 * suffix is being read.  Rejecting that completed generation merely
	 * because the occurrence metadata has already been retargeted to the
	 * newest view makes refinement possible only after input stops.
	 *
	 * Rebase only an unambiguously identical retained asset: pointer identity
	 * proves that the worker updated the same service-owned progressive mesh,
	 * while the source identities protect edits/replacements.  The retained
	 * occurrence does not have to carry the current camera epoch: continuous
	 * input can advance that metadata faster than a suffix read, which is the
	 * very case this rebase handles.  Preserve a
	 * budget-coarsened active cut.  A stale result may expose only the draw cut
	 * which its provider actually reserved—not its richer resident high-water
	 * mark—and the current renderer ceiling remains authoritative.  The next
	 * bounded view pass handles every other admission decision.
	 */
	const bool incomingProgressiveMesh =
	    drained[i].providerStatus == BOBOL_LOD_PROVIDER_READY &&
	    drained[i].resultKind == BOBOL_LOD_RESULT_MESH &&
	    drained[i].progressiveMesh &&
	    drained[i].progressiveMesh->isValid();
	const bool currentDemandWitness = residentCadBefore &&
	    residentCadBefore->viewRevision ==
		this->d->lodViewRevision.value() &&
	    residentCadBefore->policyRevision ==
		this->d->lodPolicyRevision.value();
	const bool sameCumulativeCadAsset =
	    incomingProgressiveMesh && residentCadBefore &&
	    residentCadBefore->progressiveMesh == drained[i].progressiveMesh &&
	    residentCadBefore->databaseRevision ==
		drained[i].request.databaseRevision.value() &&
	    residentCadBefore->sourceContentHash ==
		drained[i].request.sourceContentHash &&
	    (drained[i].request.sourceContentHash != 0 ||
	     residentCadBefore->sourceRevision ==
		drained[i].request.sourceRevision.value()) &&
	    residentCadBefore->drawMode == drained[i].request.drawMode;
	const bool extendsCumulativeCadAsset =
	    sameCumulativeCadAsset &&
	    (drained[i].residentCut > residentCadBefore->residentCut ||
	     (drained[i].preparedCadGeometryRevision &&
	      drained[i].preparedCadGeometryRevision >
		residentCadBefore->preparedCadGeometryRevision));
	/* A worker completion publishes residency, not a coarsening decision.
	 * The current aggregate allocator may already have selected a richer cut
	 * from the same cumulative asset while this suffix was in flight.  Keep
	 * that cut; camera/policy retargeting is the sole authority which lowers
	 * presentation.  A genuine suffix extension necessarily contains the
	 * older drawable prefix. */
	const bool resultCanPreserveRicherActiveCut =
	    extendsCumulativeCadAsset &&
	    drained[i].geometry.activeCut < residentCadBefore->activeCut &&
	    (residentCadBefore->presentedChunks.empty() ?
		drained[i].progressiveMesh->canDrawCut(
		    residentCadBefore->activeCut) :
		drained[i].progressiveMesh->canDrawChunksAtCut(
		    residentCadBefore->presentedChunks,
		    residentCadBefore->activeCut));
	/* A provider completion owns immutable residency, not the occurrence's
	 * draw budget.  A coalesced worker may return geometry beyond the cut
	 * selected while it was in flight.  The current allocation may admit some
	 * or all of that result, however: clamping to the allocated cut lets a
	 * prepared suffix become visible without either exceeding the scene plan
	 * or waiting for another identical provider request. */
	const int currentAllocatedCut = viewState && residentCadBefore ?
	    viewState->currentCadAllocatedCut(residentCadBefore,
		residentCadBefore->viewRevision,
		residentCadBefore->policyRevision,
		residentCadBefore->drawMode) : -1;
	const int authorizedProviderCut =
	    BObolLodDeliveryPolicy::authorizedPresentationCut(
		currentAllocatedCut,
		drained[i].presentationAdmissionCertified,
		drained[i].presentationAdmissionViewRevision.value(),
		drained[i].presentationAdmissionPolicyRevision.value(),
		drained[i].presentationAdmissionCut,
		this->d->lodViewRevision.value(),
		this->d->lodPolicyRevision.value(),
		drained[i].geometry.activeCut);
	const bool allocationCoversProviderAdvance = residentCadBefore &&
	    authorizedProviderCut > residentCadBefore->activeCut;
	const int admittedProviderActiveCut = allocationCoversProviderAdvance ?
	    std::min(drained[i].geometry.activeCut,
		authorizedProviderCut) :
	    (residentCadBefore ? residentCadBefore->activeCut : -1);
	const bool providerResultNeedsAllocationClamp =
	    sameCumulativeCadAsset &&
	    drained[i].geometry.activeCut > residentCadBefore->activeCut &&
	    drained[i].request.requiredChunks ==
		residentCadBefore->requiredChunks &&
	    (residentCadBefore->requiredChunks.empty() ?
		drained[i].progressiveMesh->canDrawCut(
		    residentCadBefore->activeCut) :
		drained[i].progressiveMesh->canDrawChunksAtCut(
		    residentCadBefore->requiredChunks,
		    residentCadBefore->activeCut));
	if (resultCanPreserveRicherActiveCut ||
	    providerResultNeedsAllocationClamp) {
	    drained[i].geometry.activeCut = resultCanPreserveRicherActiveCut ?
		residentCadBefore->activeCut : admittedProviderActiveCut;
	    if (residentCadBefore->requiredChunks.empty()) {
		drained[i].counts.faceCount =
		    drained[i].progressiveMesh->faceCount(
			drained[i].geometry.activeCut);
		drained[i].counts.pointCount =
		    drained[i].progressiveMesh->pointCount(
			drained[i].geometry.activeCut);
		drained[i].counts.originalPointCount =
		    drained[i].counts.pointCount;
		drained[i].counts.normalCount = drained[i].hasNormals ?
		    drained[i].counts.faceCount * 3 : 0;
	    } else {
		(void)drained[i].progressiveMesh->countsForChunksAtCut(
		    residentCadBefore->requiredChunks,
		    drained[i].geometry.activeCut, drained[i].hasNormals,
		    &drained[i].counts);
	    }
	    for (BObolLodPresentationLayer &layer :
		 drained[i].presentationLayers)
		layer.activeCut = drained[i].geometry.activeCut;
	}
	const bool staleViewOrPolicy =
	    drained[i].request.viewRevision !=
		this->d->lodViewRevision.value() ||
	    drained[i].request.policyRevision !=
		this->d->lodPolicyRevision.value();
	if (staleViewOrPolicy && incomingProgressiveMesh && residentCadBefore &&
	    getenv("BOBOL_LOD_TRACE_REJECTIONS"))
	    bu_log("BObol LoD cumulative rebase candidate object=%s "
		   "routing=%llu current_demand=%d "
		   "same_mesh=%d database=%llu/%llu source=%llu/%llu "
		   "content=%llu/%llu mode=%d/%d resident=%d/%d\n",
		   drained[i].request.objectName.getString(),
		   static_cast<unsigned long long>(
		       drained[i].request.sourceRoutingId.value()),
		   currentDemandWitness ? 1 : 0,
		   residentCadBefore->progressiveMesh ==
		       drained[i].progressiveMesh ? 1 : 0,
		   static_cast<unsigned long long>(
		       residentCadBefore->databaseRevision),
		   static_cast<unsigned long long>(
		       drained[i].request.databaseRevision.value()),
		   static_cast<unsigned long long>(
		       residentCadBefore->sourceRevision),
		   static_cast<unsigned long long>(
		       drained[i].request.sourceRevision.value()),
		   static_cast<unsigned long long>(
		       residentCadBefore->sourceContentHash),
		   static_cast<unsigned long long>(
		       drained[i].request.sourceContentHash),
		   residentCadBefore->drawMode, drained[i].request.drawMode,
		   residentCadBefore->residentCut, drained[i].residentCut);
	if (staleViewOrPolicy && extendsCumulativeCadAsset) {
	    int activeCut = residentCadBefore->activeCut;
	    const bool waitingForResidentSuffix =
		residentCadBefore->requestedCut >
		    residentCadBefore->residentCut &&
		residentCadBefore->activeCut >=
		    residentCadBefore->residentCut;
	    if (waitingForResidentSuffix) {
		int admittedCut = std::min(
		    residentCadBefore->requestedCut,
		    std::min(drained[i].residentCut,
			drained[i].geometry.activeCut));
		if (this->d->lodInteractiveProgressiveCeiling >= 0)
		    admittedCut = std::min(admittedCut,
			this->d->lodInteractiveProgressiveCeiling);
		activeCut = std::max(activeCut, admittedCut);
	    }
	    if (!(residentCadBefore->presentedChunks.empty() ?
		drained[i].progressiveMesh->canDrawCut(activeCut) :
		drained[i].progressiveMesh->canDrawChunksAtCut(
		    residentCadBefore->presentedChunks, activeCut)))
		activeCut = residentCadBefore->activeCut;

	    /* Rebase one immutable presentation transaction, not only its cut.
	     * The provider task's projection and page census belong to its old
	     * camera.  Publishing those fields under the current epoch made an
	     * equal cut appear satisfied while its HUD error and visible population
	     * still described the prior close view.  A resident compaction may also
	     * complete after the provider result was queued; only the exact prepared
	     * generation may witness the current page set. */
	    const bool preparedGenerationCurrent =
		drained[i].preparedCadGeometry &&
		drained[i].preparedCadGeometryRevision != 0 &&
		drained[i].preparedCadGeometryRevision ==
		    drained[i].progressiveMesh->revision();
	    const bool currentPagesDrawable =
		residentCadBefore->requiredChunks.empty() ?
		drained[i].progressiveMesh->canDrawCut(activeCut) :
		drained[i].progressiveMesh->canDrawChunksAtCut(
		    residentCadBefore->requiredChunks, activeCut);
	    BObolLodCounts currentCounts;
	    bool currentCountsValid = currentPagesDrawable;
	    if (currentCountsValid &&
		residentCadBefore->requiredChunks.empty()) {
		currentCounts.faceCount =
		    drained[i].progressiveMesh->faceCount(activeCut);
		currentCounts.pointCount =
		    drained[i].progressiveMesh->pointCount(activeCut);
		currentCounts.originalPointCount = currentCounts.pointCount;
	    } else if (currentCountsValid) {
		currentCountsValid =
		    drained[i].progressiveMesh->countsForChunksAtCut(
			residentCadBefore->requiredChunks, activeCut,
			drained[i].hasNormals, &currentCounts) ? true : false;
	    }
	    if (preparedGenerationCurrent && currentCountsValid) {
		drained[i].request.viewRevision =
		    this->d->lodViewRevision.value();
		drained[i].request.policyRevision =
		    this->d->lodPolicyRevision.value();
		drained[i].request.visualEmphasis =
		    residentCadBefore->visualEmphasis;
		drained[i].request.projectedPixelDiameter =
		    residentCadBefore->projectedPixelDiameter;
		drained[i].request.projectedPixelArea =
		    residentCadBefore->projectedPixelArea;
		drained[i].request.projectedPixelPerimeter =
		    residentCadBefore->projectedPixelPerimeter;
		drained[i].request.projectedBoundsContained =
		    residentCadBefore->projectedBoundsContained;
		drained[i].request.targetPixelError =
		    residentCadBefore->targetPixelError;
		drained[i].request.requestedCut =
		    residentCadBefore->requestedCut;
		drained[i].request.requiredChunks =
		    residentCadBefore->requiredChunks;
		/* The retained payload does not own the full camera matrices.  The
		 * exact current chunk list and counts above are sufficient for this
		 * publication; invalidate the old task's spatial projection so it
		 * cannot manufacture a stale projected per-cut census. */
		drained[i].request.spatialProjectionValid = FALSE;
		drained[i].resolvedCut = residentCadBefore->requestedCut;
		drained[i].cacheKey = bobol_lod_cache_key(drained[i].request);
		drained[i].geometry.activeCut = activeCut;
		drained[i].counts = currentCounts;
		drained[i].counts.normalCount = drained[i].hasNormals ?
		    drained[i].counts.faceCount * 3 : 0;
		drained[i].terminal =
		    drained[i].resolvedCut < 0 ||
		    activeCut >= drained[i].resolvedCut ? TRUE : FALSE;
		drained[i].stale = FALSE;
	    } else if (getenv("BOBOL_LOD_TRACE_REJECTIONS")) {
		bu_log("BObol LoD cumulative rebase deferred object=%s "
		       "prepared_current=%d pages_drawable=%d counts_valid=%d "
		       "prepared_revision=%llu mesh_revision=%llu\n",
		       drained[i].request.objectName.getString(),
		       preparedGenerationCurrent ? 1 : 0,
		       currentPagesDrawable ? 1 : 0,
		       currentCountsValid ? 1 : 0,
		       static_cast<unsigned long long>(
			   drained[i].preparedCadGeometryRevision),
		       static_cast<unsigned long long>(
			   drained[i].progressiveMesh->revision()));
	    }
	}
	const SbBool traceResult = controller_lod_trace_result(drained[i]);
	if (traceResult) {
	    const BObolViewLodState::CadPayload *resident =
		findResidentCad();
	    bu_log("BObol LoD apply trace object=%s request_cut=%d "
		   "loaded_cut=%d incoming_view=%llu incoming_policy=%llu "
		   "current_view=%llu current_policy=%llu resident_cut=%d "
		   "resident_view=%llu resident_policy=%llu\n",
		   drained[i].request.objectName.getString(),
		   drained[i].resolvedCut,
		   drained[i].geometry.activeCut,
		   static_cast<unsigned long long>(
		       drained[i].request.viewRevision.value()),
		   static_cast<unsigned long long>(
		       drained[i].request.policyRevision.value()),
		   static_cast<unsigned long long>(
		       this->d->lodViewRevision.value()),
		   static_cast<unsigned long long>(
		       this->d->lodPolicyRevision.value()),
		   resident ? resident->activeCut : -1,
		   static_cast<unsigned long long>(
		       resident ? resident->viewRevision : 0),
		   static_cast<unsigned long long>(
		       resident ? resident->policyRevision : 0));
	}
	/* A reusable immutable generation may be rebased above only after its
	 * current page set, counts, and prepared renderer generation have all been
	 * reconstructed.  Every result which still carries an obsolete compact
	 * route, population, or demand at this point is superseded.  Publishing a
	 * stale mesh as a first-view bootstrap used to bypass that rule and could
	 * make an older camera's projection visible until unrelated input woke the
	 * planner. */
	if (drained[i].request.occurrenceKey.getLength() > 0) {
	    BObolLodResultAuthenticationContext authenticationContext;
	    if (route) {
		authenticationContext.sourceRoutingId =
		    route->getCompactSourceRoutingId();
		authenticationContext.sourcePopulationEpoch =
		    route->getCompactPopulationEpoch();
	    }
	    authenticationContext.viewRevision = this->d->lodViewRevision;
	    authenticationContext.policyRevision = this->d->lodPolicyRevision;
	    const BObolLodResultAuthentication authentication =
		BObolLodResultAuthenticationContract::evaluate(
		    drained[i].request, drained[i].providerStatus,
		    authenticationContext);
	    if (authentication.mismatches(
		    BObolLodResultIdentityDomain::SOURCE_ROUTE))
		publicationTelemetry.sourceRouteMismatchCount++;
	    if (authentication.mismatches(
		    BObolLodResultIdentityDomain::SOURCE_POPULATION))
		publicationTelemetry.sourcePopulationMismatchCount++;
	    if (authentication.mismatches(
		    BObolLodResultIdentityDomain::DEMAND))
		publicationTelemetry.demandMismatchCount++;
	    switch (authentication.disposition) {
		case BObolLodResultDisposition::PUBLISH:
		    publicationTelemetry.authenticationPublishCount++;
		    break;
		case BObolLodResultDisposition::RECORD_TERMINAL_FAILURE:
		    publicationTelemetry.authenticationTerminalFailureCount++;
		    break;
		case BObolLodResultDisposition::RETRY_CURRENT_DEMAND:
		    publicationTelemetry.authenticationRetryCount++;
		    break;
		case BObolLodResultDisposition::SUPERSEDE:
		    publicationTelemetry.authenticationSupersedeCount++;
		    break;
	    }
	    if (!authentication.identityCurrent()) {
		drained[i].providerStatus = BOBOL_LOD_PROVIDER_SUPERSEDED;
		drained[i].stale = TRUE;
		drained[i].terminal = TRUE;
		if (drained[i].diagnostic.getLength() == 0)
		    drained[i].diagnostic =
			"LoD result identity was superseded before publication";
		if (traceResult || getenv("BOBOL_LOD_TRACE_REJECTIONS"))
		    bu_log("BObol LoD rejection reason=authentication "
			   "object=%s occurrence=%s mismatch_mask=%u\n",
			   drained[i].request.objectName.getString(),
			   drained[i].request.occurrenceKey.getString(),
			   static_cast<unsigned int>(
			       authentication.identityMismatchMask));
		directRejected++;
		/* SUPERSEDE rejects obsolete work; it does not by itself create
		 * current-view demand.  Replaying unconditionally made a late result
		 * reopen an already satisfied terminal view.  A genuinely cold
		 * occurrence still needs a bootstrap pass, while an existing
		 * unsatisfied payload is handled by the aggregate quality-debt check
		 * below. */
		if (!residentCadBefore) {
		    currentDemandReplayCandidate = TRUE;
		    publicationTelemetry.replayFromAuthentication = true;
		    publicationTelemetry.noteRetryEntry(
			drained[i].request.sourceEntryIndex);
		}
		append_controller_lod_diagnostic(
		    this->d->lastLodDiagnostics,
		    drained[i].request.objectPath,
		    "superseded LoD result identity rejected");
		continue;
	    }
	}
	const int priorActiveCut = residentCadBefore ?
	    residentCadBefore->activeCut : drained[i].geometry.activeCut;
	const int availableActiveCut = std::max(
	    priorActiveCut, drained[i].geometry.activeCut);
	const bool residentAvailabilityAdvanced =
	    BObolLodAvailabilityScheduler::residentAvailabilityAdvanced(
		residentCadBefore != NULL, sameCumulativeCadAsset,
		residentCadBefore ? residentCadBefore->residentCut : -1,
		drained[i].residentCut);
	/* Residency and presentation are separate contracts.  A worker may append
	 * the complete requested suffix while preserving the allocator's old
	 * active cut.  Remember that newly usable range only after this result is
	 * accepted; the coalesced scene allocator consumes it below.  An equal
	 * resident cut on the same asset is only a renderer-page repair, even when
	 * it makes the allocated cut drawable for the first time. */
	const SbBool resultOffersRicherResidentPrefix =
	    incomingProgressiveMesh &&
	    residentAvailabilityAdvanced &&
	    drained[i].residentCut > availableActiveCut &&
	    (drained[i].resolvedCut > availableActiveCut ||
	     (residentCadBefore &&
	      residentCadBefore->requestedCut > availableActiveCut)) ?
		TRUE : FALSE;
	/* Spatial residency is shared by the asset, but an occurrence whose
	 * current projected page set is empty has no view-local presentation to
	 * improve.  A terminal zero-page publication must therefore not create a
	 * resident-growth/reallocation transaction of its own.  Other occurrences
	 * which need pages submit and account for their own demand. */
	const bool resultHasViewLocalDrawPopulation =
	    !incomingProgressiveMesh ||
	    !drained[i].progressiveMesh->hasSpatialClusters() ||
	    !drained[i].request.requiredChunks.empty();
	const bool resultNeedsIndependentResidentGrowth =
	    BObolLodAvailabilityScheduler::needsIndependentResidentGrowth(
		resultOffersRicherResidentPrefix != FALSE,
		this->d->lodAdmissionEvidence.capacity().capacitySearch().
		    awaitingSample(), resultHasViewLocalDrawPopulation);
	const SbBool partialRefinementResult =
	    drained[i].providerStatus == BOBOL_LOD_PROVIDER_READY &&
	    drained[i].resultKind == BOBOL_LOD_RESULT_MESH &&
	    drained[i].geometry.activeCut >= 0 &&
	    drained[i].resolvedCut >
		drained[i].geometry.activeCut &&
	    !drained[i].terminal &&
	    (drained[i].request.sourceRoutingId == 0 ||
	     !residentCadBefore ||
	     residentCadBefore->activeCut <
		 drained[i].geometry.activeCut ||
	     (residentMeshBefore &&
	      residentMeshBefore->activeCut <
		  drained[i].geometry.activeCut)) ?
	    TRUE : FALSE;
	const bool retainPresentationForResidentGrowth =
	    BObolLodAvailabilityScheduler::canRetainPresentation(
		this->d->lodAvailabilityLedger.residencyDrainActive(),
		residentCadBefore != NULL,
		incomingProgressiveMesh && residentCadBefore &&
		    residentCadBefore->progressiveMesh ==
			drained[i].progressiveMesh,
		residentCadBefore &&
		    residentCadBefore->activeCut ==
			drained[i].geometry.activeCut,
		resultOffersRicherResidentPrefix != FALSE);
	if (drained[i].request.sourceRoutingId != 0 &&
	    drained[i].request.occurrenceKey.getLength() > 0) {
	    if (route && route->hasCompactInstanceKey(
		    drained[i].request.occurrenceKey.getString())) {
		directMatched++;
		const BObolViewLodState::SourceResultDisposition disposition =
		    viewState ? viewState->consumeSourceResult(
			route, drained[i]) :
		    BObolViewLodState::SourceResultDisposition::
			RETRY_CURRENT_DEMAND;
		if (captureResultSample) {
		    resultSample.accepted = disposition != BObolViewLodState::
			SourceResultDisposition::RETRY_CURRENT_DEMAND;
		    resultSample.unchanged = disposition == BObolViewLodState::
			SourceResultDisposition::UNCHANGED;
		    resultSample.retryCurrentDemand =
			disposition == BObolViewLodState::
			    SourceResultDisposition::RETRY_CURRENT_DEMAND;
		    controller_lod_capture_result_sample_after(
			resultSample, drained[i], findResidentCad());
		    publicationTelemetry.noteResultSample(resultSample);
		}
		if (disposition == BObolViewLodState::
			SourceResultDisposition::ACCEPTED) {
		    directApplied++;
		    publicationTelemetry.sourceAcceptedCount++;
		    if (incomingProgressiveMesh && residentAvailabilityAdvanced)
			directResidentPopulationAdvancedCount++;
		    if (retainPresentationForResidentGrowth)
			directRetainedPresentationCount++;
		    if (resultNeedsIndependentResidentGrowth)
			residentGrowthAdmissionCandidate = TRUE;
		    /*
		     * The first useful compact result is normally the minimum
		     * PoP prefix.  Absence of an older payload does not make that
		     * result terminal: publishing it must install the same
		     * render/refinement barrier as every later prefix.  Otherwise
		     * a cold single-mesh scene can go idle at its coarsest cut and
		     * refine only after an unrelated camera or paint event.
		     */
		    if (partialRefinementResult)
			partialRefinementCandidate = TRUE;
		} else if (disposition == BObolViewLodState::
			SourceResultDisposition::UNCHANGED) {
		    publicationTelemetry.sourceAcceptedCount++;
		    publicationTelemetry.sourceUnchangedCount++;
		} else {
		    directRejected++;
		    publicationTelemetry.sourceRejectedCount++;
		    if (disposition == BObolViewLodState::
			    SourceResultDisposition::RETRY_CURRENT_DEMAND) {
			currentDemandReplayCandidate = TRUE;
			publicationTelemetry.sourceRetryCount++;
			publicationTelemetry.replayFromSource = true;
			publicationTelemetry.noteRetryEntry(
			    drained[i].request.sourceEntryIndex);
		    }
		    if (getenv("BOBOL_LOD_TRACE_REJECTIONS")) {
			static std::atomic<unsigned int>
			    sourceRejectionTraceCount(0);
			const unsigned int traceIndex =
			    sourceRejectionTraceCount.fetch_add(1);
			if (traceIndex < 64)
			    bu_log("BObol LoD rejection reason=source "
				   "object=%s occurrence=%s cut=%d "
				   "requested=%d progressive=%d valid=%d "
				   "route=%p diagnostic=%s\n",
				   drained[i].request.objectName.getString(),
				   drained[i].request.occurrenceKey.getString(),
				   drained[i].geometry.activeCut,
				   drained[i].resolvedCut,
				   drained[i].progressiveMesh ? 1 : 0,
				   drained[i].progressiveMesh &&
					   drained[i].progressiveMesh->isValid() ?
				       1 : 0,
				   static_cast<void *>(route),
				   drained[i].diagnostic.getString());
		    }
		    append_controller_lod_diagnostic(
			this->d->lastLodDiagnostics,
			drained[i].request.objectPath,
			viewState ?
			    "view-local compact CAD LoD result rejected by source" :
			    "view-local compact CAD LoD update requires a view state");
		}
		continue;
	    }
	    /* A source replacement may legitimately invalidate the token while a
	     * cancellation races a completed result.  Let the generic action
	     * diagnose or match that exceptional stale result by key. */
	}
	if (partialRefinementResult)
	    partialRefinementCandidate = TRUE;
	if (resultNeedsIndependentResidentGrowth)
	    residentGrowthAdmissionCandidate = TRUE;
	if (incomingProgressiveMesh && residentAvailabilityAdvanced)
	    genericResidentPopulationCandidateCount++;
	update.addResult(std::move(drained[i]));
    }

    unsigned int rootlessFallbackCount = 0;
    if (update.getResultCount() > 0) {
	SoNode *root = this->getRenderSceneRoot();
	if (!root)
	    root = this->getSceneRoot();
	if (root) {
	    update.apply(root);
	} else {
	    rootlessFallbackCount = static_cast<unsigned int>(
		std::min<size_t>(update.getResultCount(),
		    std::numeric_limits<unsigned int>::max()));
	    append_controller_lod_diagnostic(
		this->d->lastLodDiagnostics, SbString(""),
		"direct-node LoD result application requires a scene root");
	}
    }
    this->d->lastLodMatchedResultCount =
	directMatched + update.getMatchedResultCount();
    this->d->lastLodAppliedResultCount =
	directApplied + update.getAppliedResultCount();
    this->d->lastLodRejectedResultCount +=
	directRejected + update.getRejectedResultCount();
    this->d->lastLodUnmatchedResultCount =
	rootlessFallbackCount + update.getUnmatchedResultCount();
    /* Compact results expose their exact acceptance disposition above.  The
     * traversal fallback does not expose per-result dispositions, so bound
     * its candidate count by the action's accepted total.  This can only
     * postpone a checkpoint for an unusual mixed generic batch; it cannot
     * manufacture more resident publications than were actually accepted. */
    const size_t genericResidentPopulationAdvancedCount = std::min(
	genericResidentPopulationCandidateCount,
	static_cast<size_t>(update.getAppliedResultCount()));
    const size_t residentPopulationAdvancedCount =
	directResidentPopulationAdvancedCount >
		SIZE_MAX - genericResidentPopulationAdvancedCount ?
	    SIZE_MAX : directResidentPopulationAdvancedCount +
		genericResidentPopulationAdvancedCount;
    if (residentPopulationAdvancedCount)
	this->d->lodAvailabilityLedger.noteResidentPopulationAdvanced(
	    residentPopulationAdvancedCount);
    publicationTelemetry.updateRetryCount =
	update.getCurrentDemandRetryResultCount();
    if (update.getCurrentDemandRetryResultCount() > 0) {
	currentDemandReplayCandidate = TRUE;
	publicationTelemetry.replayFromUpdate = true;
    }

    /* A bounded quiet residency drain deliberately publishes only immutable
     * array growth while retaining every occurrence's current active cut.
     * Do not turn the resulting quality debt into a per-batch presentation
     * barrier.  ResidentGrowthPolicy owns the liveness witness and schedules
     * one aggregate allocation after the complete worker/result wave. */
    const bool retainedPresentationBatch =
	this->d->lastLodAppliedResultCount > 0 &&
	directApplied == directRetainedPresentationCount &&
	update.getAppliedResultCount() == 0;

    /* Provider terminality describes the task snapshot, not necessarily the
     * owner-thread demand which survived its publication.  A coalesced wheel
     * stream or exact-view history recall can leave the newly published
     * occurrence deliberately unsatisfied.  Arm one bounded replay from the
     * authoritative view-state counters so an older terminal result cannot
     * make that current quality debt go idle.  The ordinary allocator remains
     * responsible for deciding whether the replay is drawable,
     * performance-limited, or memory-limited. */
    if (viewState && this->d->lastLodResultCount > 0) {
	size_t activePayloads = 0;
	size_t satisfiedPayloads = 0;
	size_t memoryLimitedPayloads = 0;
	viewState->convergencePayloadCounts(
	    activePayloads, satisfiedPayloads, memoryLimitedPayloads);
	const size_t unsatisfiedPayloads = activePayloads > satisfiedPayloads ?
	    activePayloads - satisfiedPayloads : 0;
	const bool actionableQualityDebt =
	    unsatisfiedPayloads > memoryLimitedPayloads;
	/* A manually begun generation owns only the submitted request.  Its result
	 * may still require a presentation barrier, but it cannot manufacture the
	 * automatic demand cursor whose terminality contract is disabled. */
	const bool automaticQualityDebt =
	    this->automaticLodControlEnabled() && actionableQualityDebt;
	publicationTelemetry.actionableQualityDebt = automaticQualityDebt;
	/* A result changes immutable residency, not physical camera demand.  Its
	 * presentation barrier, resident-growth transaction, or explicit replay
	 * below owns the successor.  Marking every small result batch as a demand
	 * refresh disables the current-census unsatisfied frontier and turns warm
	 * convergence into repeated complete source scans. */
	const bool retainedPublicationSuccessorOwned =
	    residentGrowthAdmissionCandidate ||
	    this->d->lodAdmissionEvidence.capacity().
		capacityTransactionPending();
	if (BObolLodAvailabilityScheduler::
		retainedPublicationRequiresDemandReplay(
		    retainedPresentationBatch, automaticQualityDebt,
		    retainedPublicationSuccessorOwned)) {
	    /* A retained publication which neither presents the newly resident
	     * population nor creates a resident-growth transaction has not
	     * discharged the current view demand.  Recreate its finite source
	     * cursor now; otherwise the HUD can remain in REFINING with no task,
	     * frame, or planning owner. */
	    currentDemandReplayCandidate = TRUE;
	    publicationTelemetry.replayFromRetainedPublication = true;
	} else if (this->d->lastLodAppliedResultCount > 0 &&
	    !retainedPresentationBatch && automaticQualityDebt) {
	    partialRefinementCandidate = TRUE;
	}
    }
    if (update.getResultCount() > 0 &&
	update.getDiagnostics().getLength() > 0) {
	if (this->d->lastLodDiagnostics.getLength() > 0)
	    this->d->lastLodDiagnostics += "\n";
	this->d->lastLodDiagnostics += update.getDiagnostics();
    }
    const auto restartCurrentQuality = [this, &publicationTelemetry]() {
	publicationTelemetry.replayRequested = true;
	publicationTelemetry.submissionActiveBeforeReplay =
	    this->d->lodSubmissionPass.active();
	publicationTelemetry.submissionSourceIndexBeforeReplay =
	    this->d->lodSubmissionSourceIndex;
	publicationTelemetry.submissionEntryOffsetBeforeReplay =
	    this->d->lodSubmissionEntryOffset;
	this->d->requestCurrentQualityReplay();
	publicationTelemetry.submissionActiveAfterReplay =
	    this->d->lodSubmissionPass.active();
	publicationTelemetry.rescanPendingAfterReplay =
	    this->d->lodSubmissionPass.rescanPending();
	publicationTelemetry.submissionSourceIndexAfterReplay =
	    this->d->lodSubmissionSourceIndex;
	publicationTelemetry.submissionEntryOffsetAfterReplay =
	    this->d->lodSubmissionEntryOffset;
	this->markProgressiveWorkPending();
    };
    if (currentDemandReplayCandidate && this->d->lodAutoSubmit) {
	restartCurrentQuality();
	this->requestLodCapacityRender("lod-current-quality-replay");
    }

    if (this->d->lastLodAppliedResultCount > 0) {
	const size_t applied =
	    static_cast<size_t>(this->d->lastLodAppliedResultCount);
	/* A coalesced resident-growth task may finish after the camera/policy
	 * pass which tried to reserve its next draw cut.  The stale result above
	 * deliberately publishes only its provider-admitted presentation level;
	 * once its richer immutable prefix is installed, invalidate the completed
	 * demand pass so the current aggregate allocator can retarget it without
	 * another cache read, camera event, or quiet transition. */
	if (residentGrowthAdmissionCandidate && this->d->lodAutoSubmit) {
	    this->d->lodAvailabilityLedger.noteRicherPrefixAvailable();
	    if (controller_lod_trace_enabled("BOBOL_LOD_TRACE_PASS",
		    this->d->lodViewRevision.value()))
		bu_log("BObol LoD resident growth noted applied=%zu "
		       "interactive=%d scale_changed=%d\n",
		       applied, this->d->lodInteractionSession.active() ? 1 : 0,
		       this->d->lodViewDemandPolicy.interactionScaleChanged() ?
			   1 : 0);
	    /* The missing suffix may complete after this scale epoch has already
	     * spent its one quality probe.  Residency alone is not a visible
	     * improvement, so rearm exactly one bounded probe for the newly
	     * available population.  An ordinary interactive/first-useful result
	     * publishes below; a quiet residency-only wave retains the coherent
	     * frame until its aggregate reallocation consumes this latch. */
	    (void)this->d->lodViewDemandPolicy.rearmAfterResidentGrowth(
		this->d->lodInteractionSession.active() != FALSE);
	    this->markProgressiveWorkPending();
	}
	const int64_t now = bu_gettime();
	/* Residency-only batches do not change the selected presentation.  Their
	 * resident-growth edge above keeps the pump alive and eventually requests
	 * one scene-wide allocation/frame, so recording them as unpresented pixels
	 * would only serialize the worker stream behind repeated whole-scene
	 * renders. */
	if (!retainedPresentationBatch) {
	    /* The queue may already have waited for a complete drain wave.  Preserve
	     * that first-ready timestamp as the publication batch's age origin so a
	     * 250 ms drain bound is not followed by a second 250 ms frame bound. */
	    const int64_t firstReady =
		this->d->lodAvailabilityLedger.firstResultReadyMicroseconds();
	    this->d->lodPresentationTransaction.noteApplied(
		applied, firstReady > 0 ? firstReady : now,
		this->d->lodViewRevision.value(),
		this->d->lodPolicyRevision.value());
	}
	const bool firstUsefulMesh = !retainedPresentationBatch &&
	    this->getActiveLodMeshPayloadCount() <= applied;
	const BObolLodGenerationWorkStatus generationWork =
	    service->generationWorkStatus(this->d->lodActiveGeneration);
	const bool serviceProducer = generationWork.hasResultWork();
    const bool submissionPausedByPresentation =
	BObolLodAdmissionPlanner::presentationPausesSubmission(
	    this->d->lodPublicationScheduler.pointAdmissionFramePending(),
	    this->d->lodPointQualityPhase.presentationPending(),
	    this->d->lodAdmissionEvidence.capacity().capacityAllocationPending(),
	    this->d->lodAdmissionEvidence.capacity().presentationFramePending(),
	    this->d->lodAdmissionEvidence.headroom().retryPending(),
	    viewState && viewState->hasCadPresentationAssemblies());
	const bool streamIdle =
	    !BObolLodProducerPolicy::canProduceGeometry(
		this->d->lodSubmissionPass.active() != FALSE,
		submissionPausedByPresentation,
		this->d->lodAvailabilityLedger.providerPendingCount() > 0,
		serviceProducer);
	BObolLodPresentationTransaction::Inputs publicationInputs;
	publicationInputs.nowMicroseconds = now;
	publicationInputs.observedRenderNanoseconds = std::max(
	    this->d->lastSceneRenderTimeNanoseconds,
	    this->d->lastRenderTimeNanoseconds);
	publicationInputs.interactive = this->d->lodInteractionSession.active() != FALSE;
	publicationInputs.firstUseful = firstUsefulMesh;
	publicationInputs.streamIdle = streamIdle;
	const BObolLodPresentationTransaction::Decision publicationDecision =
	    this->d->lodPresentationTransaction.decide(publicationInputs);
	const bool publishNow =
	    this->d->lodPresentationTransaction.publicationFramePending();
	if (partialRefinementCandidate &&
	    !this->d->lodPresentationTransaction.barrierPending()) {
	    /*
	     * Hold the next prefix immediately, but allow independent coverage
	     * results to accumulate until the adaptive publication deadline.
	     * scheduleLodRefinementFrame() below supplies the host wakeup once
	     * that deadline is reached.
	     */
	    (void)this->d->lodPresentationTransaction.arm(
		BObolLodPresentationTransaction::REASON_RESULT_PUBLICATION,
		this->d->renderCompletionSerial,
		this->d->lodViewRevision.value(),
		this->d->lodPolicyRevision.value());
	}
	if (publicationDecision.requestFrame) {
	    /* Every requested result publication needs an exact successor
	     * identity, including the final non-partial batch.  Relying only on
	     * publicationFramePending lets a later completion clear the batch
	     * without proving that its render serial follows this publication. */
	    (void)this->d->lodPresentationTransaction.arm(
		BObolLodPresentationTransaction::REASON_RESULT_PUBLICATION,
		this->d->renderCompletionSerial,
		this->d->lodViewRevision.value(),
		this->d->lodPolicyRevision.value());
	    this->requestLodCapacityRender("lod-result");
	}
	this->d->lodCompactionPolicy.requestAfter(bu_gettime(), 750000);
	(void)this->enforceMeshResidencyBudget();
	if (partialRefinementCandidate && publishNow)
	    this->scheduleLodRefinementFrame("lod-result");
    } else if (partialRefinementCandidate && this->d->lodAutoSubmit &&
	!currentDemandReplayCandidate) {
	/* A cumulative result may extend the shared resident asset yet be
	 * overtaken by the compact source population or current view demand.
	 * Draining it releases the service's coalescing key, so immediately
	 * restart one authoritative pass.  Waiting for an applied presentation
	 * here leaves no worker, frame barrier, or input edge capable of resolving
	 * the current occurrence. */
	publicationTelemetry.replayFromPartialRefinement = true;
	restartCurrentQuality();
	this->requestLodCapacityRender("lod-current-quality-replay");
    }

    publicationTelemetry.matched = this->d->lastLodMatchedResultCount;
    publicationTelemetry.applied = this->d->lastLodAppliedResultCount;
    publicationTelemetry.rejected = this->d->lastLodRejectedResultCount;
    publicationTelemetry.unmatched = this->d->lastLodUnmatchedResultCount;
    if (this->d->lodTelemetry)
	this->d->lodTelemetry->recordPublication(publicationTelemetry);

    return size_to_int_saturated(
	       static_cast<size_t>(this->d->lastLodAppliedResultCount));
}

