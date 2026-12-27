/*  V I E W _ C O N T R O L L E R _ L O D _ A P P L Y . C P P
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
  * LoD demand planning, request submission, and result application for
 * BObolViewController.
 */

#include "common.h"

#include "bu/assert.h"
#include "bu/log.h"
#include "bu/str.h"
#include "bu/datetime.h"

#include "bvs.h"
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

void
append_controller_lod_diagnostic(SbString &diagnostics,
				 const SbString &target,
				 const char *message);
void
controller_lod_capture_result_sample_after(
    BObolLodPublicationTelemetryRecord::ResultSample &sample,
    const BObolLodResult &result,
    const BObolViewLodState::CadPayload *payload);
void
controller_lod_capture_result_sample_before(
    BObolLodPublicationTelemetryRecord::ResultSample &sample,
    const BObolLodResult &result,
    const BObolViewLodState::CadPayload *payload);
SbBool
controller_lod_trace_result(const BObolLodResult &result);
int
size_to_int_saturated(size_t value);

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
