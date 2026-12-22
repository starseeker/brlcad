/*      V I E W _ C O N T R O L L E R _ L O D _ S T A T U S . C P P
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 */

/** @file view_controller_lod_status.cpp
 *
 * LoD convergence status reporting and progress presentation formatting for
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


BObolLodConvergenceStatus::BObolLodConvergenceStatus(void)
{
    this->clear();
}

BObolLodProgressDisplayStatus
BObolLodConvergenceStatus::progressDisplayStatus(void) const
{
    BObolLodProgressDisplayStatus display;
    /* Idle is an internal phase.  A client may claim readiness only from the
     * complete terminal observation, so a partial snapshot remains visibly
     * finalizing instead of producing a false completion claim. */
    display.terminalReady = this->hasLodState &&
	this->phase == BOBOL_LOD_CONVERGENCE_IDLE && this->terminal &&
	this->viewReady && !this->backgroundPending && this->fraction >= 1.0f;
    /* Selection and manipulator changes owe one exact frame but do not
     * rebalance LoD.  Suppress the progress display for that sole obligation. */
    display.visible = this->hasLodState &&
	!this->semanticPresentationFramePending &&
	(this->phase != BOBOL_LOD_CONVERGENCE_IDLE ||
	 this->backgroundPending || this->performanceLimited ||
	 this->memoryLimited || this->gpuMemoryPressure ||
	 this->failedSourceCount > 0 || !display.terminalReady);

    switch (this->phase) {
    case BOBOL_LOD_CONVERGENCE_IDLE:
	display.publicationClass = BOBOL_LOD_PROGRESS_DISPLAY_IDLE;
	break;
    case BOBOL_LOD_CONVERGENCE_DISCOVERING:
	display.publicationClass = BOBOL_LOD_PROGRESS_DISPLAY_DISCOVERING;
	break;
    case BOBOL_LOD_CONVERGENCE_PREPARING:
	display.publicationClass = BOBOL_LOD_PROGRESS_DISPLAY_PREPARING;
	break;
    case BOBOL_LOD_CONVERGENCE_INTERACTIVE:
	display.publicationClass = BOBOL_LOD_PROGRESS_DISPLAY_INTERACTIVE;
	break;
    case BOBOL_LOD_CONVERGENCE_REFINING:
    case BOBOL_LOD_CONVERGENCE_CALIBRATING:
	/* Both phases are internal owners of one visible settling episode. */
	display.publicationClass = BOBOL_LOD_PROGRESS_DISPLAY_SETTLING;
	break;
    case BOBOL_LOD_CONVERGENCE_BACKGROUND:
	/* A provider handoff can briefly report background while the foreground
	 * view remains unfinished.  Do not turn that handoff into another HUD
	 * transaction. */
	display.publicationClass = this->viewReady ?
	    BOBOL_LOD_PROGRESS_DISPLAY_BACKGROUND :
	    BOBOL_LOD_PROGRESS_DISPLAY_SETTLING;
	break;
    case BOBOL_LOD_CONVERGENCE_ERROR:
	display.publicationClass = this->terminalError ?
	    BOBOL_LOD_PROGRESS_DISPLAY_TERMINAL_ERROR :
	    BOBOL_LOD_PROGRESS_DISPLAY_ERROR;
	break;
    default:
	display.publicationClass = BOBOL_LOD_PROGRESS_DISPLAY_ERROR;
	break;
    }
    return display;
}

static const char *
lod_progress_producer_activity(int stage)
{
    switch (stage) {
	case BOBOL_LOD_PRODUCER_STAGE_ASSET_SERIALIZATION:
	    return "Waiting for shared geometry";
	case BOBOL_LOD_PRODUCER_STAGE_CACHE_LOOKUP:
	    return "Checking the geometry cache";
	case BOBOL_LOD_PRODUCER_STAGE_SOURCE_PREPARATION:
	    return "Preparing source geometry";
	case BOBOL_LOD_PRODUCER_STAGE_COVERAGE_PREVIEW:
	    return "Sampling visible coverage";
	case BOBOL_LOD_PRODUCER_STAGE_SOURCE_HASHING:
	    return "Identifying source geometry";
	case BOBOL_LOD_PRODUCER_STAGE_BOUNDS_ANALYSIS:
	    return "Analyzing object bounds";
	case BOBOL_LOD_PRODUCER_STAGE_FACE_CLASSIFICATION:
	    return "Classifying mesh faces";
	case BOBOL_LOD_PRODUCER_STAGE_PREFIX_MATERIALIZATION:
	    return "Building drawable meshes";
	case BOBOL_LOD_PRODUCER_STAGE_SPATIAL_CONSTRUCTION:
	    return "Building spatial detail pages";
	case BOBOL_LOD_PRODUCER_STAGE_CACHE_PERSISTENCE:
	    return "Saving reusable geometry";
	default:
	    return NULL;
    }
}

static SbString
lod_progress_count_detail(uint64_t completed, uint64_t total,
	const char *unit)
{
    SbString detail;
    detail.sprintf("%llu/%llu %s complete",
	static_cast<unsigned long long>(std::min(completed, total)),
	static_cast<unsigned long long>(total), unit);
    return detail;
}

BObolLodProgressPresentationStatus
BObolLodConvergenceStatus::progressPresentationStatus(void) const
{
    BObolLodProgressPresentationStatus result;
    const BObolLodProgressDisplayStatus display =
	this->progressDisplayStatus();
    result.visible = display.visible;
    result.terminal = this->terminal;
    result.terminalReady = display.terminalReady;
    result.publicationClass = display.publicationClass;
    if (!result.visible)
	return result;

    if (this->terminalError || this->failedSourceCount > 0) {
	result.title = "Geometry preparation failed";
	result.color = SbColor(1.0f, 0.35f, 0.31f);
	if (this->failedSourceCount > 0)
	    result.detail.sprintf("%u source%s failed", this->failedSourceCount,
		this->failedSourceCount == 1 ? "" : "s");
	return result;
    }
    if (this->terminal && (this->memoryLimited || this->gpuMemoryPressure)) {
	result.title = "Detail limited by memory";
	result.detail = "Showing the best geometry available within the memory limit";
	result.color = SbColor(1.0f, 0.67f, 0.25f);
	return result;
    }
    if (this->terminal && this->performanceLimited) {
	result.title = "Detail limited by the frame budget";
	result.detail = "Showing the best detail that remains responsive";
	result.color = SbColor(0.44f, 0.92f, 0.53f);
	return result;
    }
    if (display.terminalReady) {
	result.title = "View ready";
	result.color = SbColor(0.44f, 0.92f, 0.53f);
	return result;
    }

    const char *producerActivity =
	lod_progress_producer_activity(this->producerStage);
    if (producerActivity)
	result.title = producerActivity;
    else if (this->rendererPreparationPreparingTargetCount > 0)
	result.title = "Preparing geometry for display";
    else if (this->capacitySearchPhase != BOBOL_LOD_CAPACITY_SEARCH_INACTIVE &&
	this->capacitySearchPhase != BOBOL_LOD_CAPACITY_SEARCH_TERMINAL)
	result.title = "Measuring available render capacity";
    else if (this->sourcePreparationPending)
	result.title = "Preparing source geometry";
    else if (this->queuedResults > 0 || this->publicationFramePending)
	result.title = "Publishing refined geometry";
    else if (this->episode.stableViewReached)
	result.title = "Finalizing the view";
    else if (!this->episode.firstMeshReached)
	result.title = "Preparing visible geometry";
    else if (display.publicationClass == BOBOL_LOD_PROGRESS_DISPLAY_INTERACTIVE)
	result.title = "Adjusting visible detail";
    else
	result.title = "Refining visible detail";

    result.color = display.publicationClass ==
	BOBOL_LOD_PROGRESS_DISPLAY_PREPARING ||
	display.publicationClass == BOBOL_LOD_PROGRESS_DISPLAY_DISCOVERING ?
	SbColor(0.38f, 0.75f, 1.0f) : SbColor(1.0f, 0.75f, 0.28f);

    if (this->producerStageTotalUnits > 0) {
	result.detail = lod_progress_count_detail(
	    this->producerStageCompletedUnits,
	    this->producerStageTotalUnits, "work units");
    } else if (this->sourcePreparationTotalUnits > 0 &&
	this->sourcePreparationPending) {
	result.detail = lod_progress_count_detail(
	    this->sourcePreparationCompletedUnits,
	    this->sourcePreparationTotalUnits, "sources");
    } else if (this->rendererPreparationTotalUnits > 0 &&
	this->rendererPreparationPreparingTargetCount > 0) {
	result.detail = lod_progress_count_detail(
	    this->rendererPreparationCompletedUnits,
	    this->rendererPreparationTotalUnits, "render units");
    } else if (this->queuedResults > 0) {
	result.detail.sprintf("%llu completed result%s ready to publish",
	    static_cast<unsigned long long>(this->queuedResults),
	    this->queuedResults == 1 ? "" : "s");
    } else if (this->inFlight > 0) {
	result.detail.sprintf("%llu geometry task%s running",
	    static_cast<unsigned long long>(this->inFlight),
	    this->inFlight == 1 ? "" : "s");
    } else if (this->pendingTasks > 0) {
	result.detail.sprintf("%llu geometry task%s queued",
	    static_cast<unsigned long long>(this->pendingTasks),
	    this->pendingTasks == 1 ? "" : "s");
    } else if (this->activePayloadCount > this->satisfiedPayloadCount) {
	const size_t unresolved =
	    this->activePayloadCount - this->satisfiedPayloadCount;
	result.detail.sprintf("%llu visible item%s still refining",
	    static_cast<unsigned long long>(unresolved),
	    unresolved == 1 ? "" : "s");
    }

    return result;
}

void
BObolLodConvergenceStatus::clear(void)
{
    this->phase = BOBOL_LOD_CONVERGENCE_IDLE;
    this->outcome = BOBOL_LOD_PRESENTATION_READY;
    this->controlObligationMask = BOBOL_LOD_CONTROL_OBLIGATION_NONE;
    this->controlOwner = BOBOL_LOD_CONTROL_OWNER_NONE;
    this->controlViolationMask = BOBOL_LOD_CONTROL_VIOLATION_NONE;
    this->controlPresentationWitnessMask =
	BOBOL_LOD_PRESENTATION_WITNESS_NONE;
    this->constraintEvidenceMask = BOBOL_LOD_CONSTRAINT_NONE;
    this->viewQualityHistoryEntryCount = 0;
    this->viewQualityHistoryRememberCount = 0;
    this->viewQualityHistoryRecallCount = 0;
    this->inventoryRevision = 0;
    this->availabilityRevision = 0;
    this->visibilityRevision = 0;
    this->viewRevision = 0;
    this->policyRevision = 0;
    this->episodeRevision = 0;
    this->capacityRevision = 0;
    this->cadRevision = 0;
    this->residentDemandRevision = 0;
    this->serviceResidentAdmissionRevision = 0;
    this->observedResidentAdmissionRevision = 0;
    this->capacitySearchPhase = 0;
    this->capacitySearchGoal = 0;
    this->capacitySearchSamplesRemaining = 0;
    this->capacitySearchMeasuredCandidates = 0;
    this->capacitySearchTotalMeasuredCandidates = 0;
    this->capacitySearchCandidateLimit = 0;
    this->capacitySearchMaximumCandidates = 0;
    this->capacitySearchSampleLimit = 0;
    this->capacitySearchInvalidFrameAttempts = 0;
    this->capacitySearchInvalidFrameAttemptLimit = 0;
    this->capacitySearchCompletedUnits = 0;
    this->capacitySearchTotalUnits = 0;
    this->currentAllocationPlanSerial = 0;
    this->presentationTransactionSerial = 0;
    this->presentationRequiredRenderSerial = 0;
    this->presentedFrameSerial = 0;
    this->activeGeneration = 0;
    this->submissionSourceIndex = 0;
    this->submissionEntryOffset = 0;
    this->expectedLeafCount = 0;
    this->availableLeafCount = 0;
    this->visibleTargetCount = 0;
    this->activePayloadCount = 0;
    this->satisfiedPayloadCount = 0;
    this->presentedSubpixelOccurrenceCount = 0;
    this->presentedStructuralBoxCount = 0;
    this->proxyReasons = BObolLodProxyReasonStatus();
    this->episode = BObolLodEpisodeStatus();
    this->terminalProxyOccurrenceCount = 0;
    this->terminalOccurrenceFailureCount = 0;
    this->pendingTasks = 0;
    this->inFlight = 0;
    this->queuedResults = 0;
    this->queuedCacheWrites = 0;
    this->sharedProducerLeases = 0;
    this->runnableQueuedTasks = 0;
    this->dependencyBlockedTasks = 0;
    this->transientMemoryBlockedTasks = 0;
    this->cpuAdmissionWaitingTasks = 0;
    this->taskSubmissionCapacityBlocked = FALSE;
    this->resultSubmissionCapacityBlocked = FALSE;
    this->producerStageMask = 0;
    this->producerStage = BOBOL_LOD_PRODUCER_STAGE_NONE;
    memset(this->producerStageTaskCounts, 0,
	sizeof(this->producerStageTaskCounts));
    this->producerStageTaskCount = 0;
    this->activeProducerCount = 0;
    this->producerStageCompletedUnits = 0;
    this->producerStageTotalUnits = 0;
    this->oldestPendingTaskAgeMicroseconds = 0;
    this->maximumProducerQueueWaitMicroseconds = 0;
    this->maximumProducerElapsedMicroseconds = 0;
    this->producerStageElapsedMicroseconds = 0;
    this->activeProducerSourceFaceCount = 0;
    this->activeProducerSourcePointCount = 0;
    this->activeProducerSourceByteCount = 0;
    this->rendererPreparationTargetSignature = 0;
    this->rendererPreparationTotalUnits = 0;
    this->rendererPreparationCompletedUnits = 0;
    this->rendererPreparationRemainingUnits = 0;
    this->rendererPreparationReservedBytes = 0;
    this->rendererPreparationTargetCount = 0;
    this->rendererPreparationPreparingTargetCount = 0;
    this->rendererPreparationConstrainedTargetCount = 0;
    this->rendererPreparationFailedTargetCount = 0;
    this->rendererPreparationInvalidTargetCount = 0;
    this->presentedPrimitiveCountValid = FALSE;
    this->presentedPrimitiveCount = 0;
    this->activeFaces = 0;
    this->activeSourceFaces = 0;
    this->sourceMeshOccurrenceCount = 0;
    this->temporaryCoverageOccurrenceCount = 0;
    this->activeRenderCost = 0;
    this->renderCostBudget = 0;
    this->interactiveEntryRenderCostBudget = 0;
    this->selectedPresentationCost = 0;
    this->allocationUnmanagedRenderCost = 0;
    this->presentedRenderCost = 0;
    this->certifiedPresentationBudget = 0;
    this->pixelDemandPresentationCost = 0;
    this->requestedPresentationBudget = 0;
    this->maximumMarginalPresentationBudget = 0;
    this->maximumProtectedPresentationBudget = 0;
    this->allocationExternalPresentationCost = 0;
    this->allocationResidentAdmissionRevision = 0;
    this->allocationPointProxyPixelThreshold = 0.0f;
    this->allocationProtectedFloorAllowed = FALSE;
    this->pointProxyCandidateCount = 0;
    this->reachablePointProxyCandidateCount = 0;
    this->selectedPointProxyCount = 0;
    this->maximumActiveProgressiveCut = -1;
    this->maximumNonAggregatedProgressiveCut = -1;
    this->maximumNonAggregatedProgressiveCutKnown = FALSE;
    this->allocationCertificateCurrent = FALSE;
    this->allocationCutsApplied = FALSE;
    this->allocationPresentationRealized = FALSE;
    this->prominentCandidateCount = 0;
    this->prominentQualityFloorViolationCount = 0;
    this->maximumNormalizedVisualError =
	std::numeric_limits<double>::infinity();
    this->visualImportanceDebt = 0.0;
    this->committedAllocationPlanSerial = 0;
    this->residentMeshBytes = 0;
    this->stableResidentMeshBytes = 0;
    this->reservedResidentMeshGrowthBytes = 0;
    this->residentMeshLimitBytes = 0;
    this->memoryLimitedPayloadCount = 0;
    this->activeWorkingSetBytes = 0;
    this->peakWorkingSetBytes = 0;
    this->residentCompactionCount = 0;
    this->residentCompactionPlanRevision = 0;
    this->residentCompactionCandidateCount = 0;
    this->residentCompactionPlanCurrent = FALSE;
    this->gpuTrackedBufferBytes = 0;
    this->gpuOrdinaryPartBufferBytes = 0;
    this->gpuProgressiveCutBufferBytes = 0;
    this->gpuProgressiveActiveCutBytes = 0;
    this->gpuBatchBufferBytes = 0;
    this->gpuTriangleAtlasAllocatedBytes = 0;
    this->gpuTriangleAtlasLiveBytes = 0;
    this->gpuTriangleAtlasConfiguredCapacityBytes = 0;
    this->gpuTriangleAtlasPartCount = 0;
    this->gpuTriangleAtlasPageCount = 0;
    this->gpuOrdinaryPartFullUploadBytes = 0;
    this->gpuOrdinaryPartSuffixUploadBytes = 0;
    this->gpuOrdinaryPartGpuCopyBytes = 0;
    this->gpuOrdinaryPartLineageReuseCount = 0;
    this->gpuOrdinaryPartLineageReplacementCount = 0;
    this->gpuTriangleAtlasFullUploadBytes = 0;
    this->gpuTriangleAtlasSuffixUploadBytes = 0;
    this->gpuTriangleAtlasLineageReuseCount = 0;
    this->gpuPressureProxyCount = 0;
    this->gpuProgressiveEvictionCount = 0;
    this->gpuTriangleAtlasReclamationCount = 0;
    this->gpuResourceSampleSerial = 0;
    this->progressEstimateAvailable = FALSE;
    this->estimatedFraction = 0.0f;
    this->estimatedRemainingMilliseconds = 0;
    this->fraction = 0.0f;
    this->terminal = TRUE;
    this->terminalError = FALSE;
    this->viewReady = FALSE;
    this->hasLodState = FALSE;
    this->backgroundPending = FALSE;
    this->performanceLimited = FALSE;
    this->memoryLimited = FALSE;
    this->gpuMemoryPressure = FALSE;
    this->refinementFramePending = FALSE;
    this->budgetCalibrationPending = FALSE;
    this->stablePresentationHandoffPending = FALSE;
    this->pointProxyCalibrationPending = FALSE;
    this->pointProxyAdmissionFramePending = FALSE;
    this->stablePointProxyCalibrationPending = FALSE;
    this->pointProxyTriangleRecoveryPending = FALSE;
    this->residentGrowthReallocationPending = FALSE;
    this->publicationFramePending = FALSE;
    this->semanticPresentationFramePending = FALSE;
    this->sourcePreparationPending = FALSE;
    this->sourcePreparationProviderCount = 0;
    this->sourcePreparationCompletedUnits = 0;
    this->sourcePreparationTotalUnits = 0;
    this->failedSourceCount = 0;
}

BObolProgressiveProviderRecord::BObolProgressiveProviderRecord(void) :
    token(0),
    callback(NULL),
    userData(NULL),
    userDataFree(NULL),
    sourcePreparationCompletedUnits(0),
    sourcePreparationTotalUnits(0)
{
}


void
BObolViewController::getLodConvergenceStatus(
	BObolLodConvergenceStatus &status) const
{
    status.clear();
    status.viewQualityHistoryEntryCount =
	this->d->lodViewQualityHistory.size();
    status.viewQualityHistoryRememberCount =
	this->d->lodViewQualityHistory.rememberCount();
    status.viewQualityHistoryRecallCount =
	this->d->lodViewQualityHistory.recallCount();
    const BObolLodAdmissionRevisionStamp revisionStamp =
	this->d->admissionRevisionStamp();
    status.inventoryRevision = revisionStamp.inventory().value();
    status.availabilityRevision = revisionStamp.availability().value();
    status.visibilityRevision = revisionStamp.visibility().value();
    status.viewRevision = revisionStamp.view().value();
    status.policyRevision = revisionStamp.policy().value();
    status.episodeRevision = this->d->lodEpisodeRevision;
    status.capacityRevision = revisionStamp.capacity().value();
    const BObolLodCapacitySearchCertificate &capacitySearch =
	this->d->lodAdmissionEvidence.capacity().capacitySearch();
    status.capacitySearchPhase = static_cast<int>(capacitySearch.phase());
    status.capacitySearchGoal = static_cast<int>(capacitySearch.goal());
    status.capacitySearchSamplesRemaining = capacitySearch.samplesRemaining();
    status.capacitySearchMeasuredCandidates =
	capacitySearch.measuredCandidateCount();
    status.capacitySearchTotalMeasuredCandidates =
	capacitySearch.totalMeasuredCandidateCount();
    status.capacitySearchCandidateLimit =
	BObolLodCapacitySearchCertificate::candidateLimit();
    status.capacitySearchMaximumCandidates =
	capacitySearch.maximumCandidateCount();
    status.capacitySearchSampleLimit =
	BObolLodCapacitySearchCertificate::sampleLimit();
    status.capacitySearchInvalidFrameAttempts =
	capacitySearch.invalidSampleCount();
    status.capacitySearchInvalidFrameAttemptLimit =
	BObolLodCapacitySearchCertificate::invalidSampleLimit();
    status.capacitySearchCompletedUnits =
	capacitySearch.progressCompletedUnits();
    status.capacitySearchTotalUnits = capacitySearch.progressTotalUnits();
    status.presentationTransactionSerial =
	this->d->lodPresentationTransaction.sequence();
    status.presentationRequiredRenderSerial =
	this->d->lodPresentationTransaction.requiredRenderSerial();
    {
	std::lock_guard<std::mutex> lock(this->d->presentationTimingMutex);
	status.presentedFrameSerial = this->d->presentedFrameSerial;
    }
    status.visibleTargetCount =
	this->d->lodConvergenceCandidateCount();
    status.activeFaces = this->getActiveLodFaceCount();
    status.activeRenderCost = this->getActiveLodRenderCost();
    status.renderCostBudget = this->getCurrentLodRenderCostBudget();
    status.interactiveEntryRenderCostBudget =
	this->d->lodInteractiveEntryRenderCostBudget;
    const BObolRetainedAllocationResult &allocation =
	this->d->lodRetainedAllocationCertificate;
    status.selectedPresentationCost = allocation.selectedPresentationCost;
    status.certifiedPresentationBudget =
	allocation.certifiedPresentationBudget;
    status.pixelDemandPresentationCost =
	allocation.pixelDemandPresentationCost;
    status.requestedPresentationBudget = allocation.requestedSceneBudget;
    status.maximumMarginalPresentationBudget =
	allocation.maximumMarginalBudget;
    status.maximumProtectedPresentationBudget =
	allocation.maximumProtectedBudget;
    status.allocationExternalPresentationCost =
	allocation.externalPresentationCost;
    status.allocationResidentAdmissionRevision =
	allocation.residentAdmissionRevision;
    status.allocationPointProxyPixelThreshold =
	allocation.pointProxyPixelThreshold;
    status.allocationProtectedFloorAllowed =
	allocation.allowProtectedFloor ? TRUE : FALSE;
    status.pointProxyCandidateCount = allocation.pointProxyCandidateCount;
    status.reachablePointProxyCandidateCount =
	allocation.reachablePointProxyCandidateCount;
    status.selectedPointProxyCount = allocation.selectedPointProxyCount;
    status.maximumNonAggregatedProgressiveCut =
	allocation.maximumNonAggregatedProgressiveCut;
    status.maximumNonAggregatedProgressiveCutKnown =
	allocation.maximumNonAggregatedProgressiveCutKnown ? TRUE : FALSE;
    status.prominentCandidateCount = allocation.prominentCandidateCount;
    status.prominentQualityFloorViolationCount =
	allocation.prominentQualityFloorViolationCount;
    status.maximumNormalizedVisualError =
	allocation.maximumNormalizedError;
    status.visualImportanceDebt = allocation.visualImportanceDebt;
    status.committedAllocationPlanSerial = allocation.allocationPlanSerial;

    const std::vector<SoBRLDatabaseSource *> sources =
	controller_render_database_source_roots(
	    const_cast<BObolViewController *>(this));
    bool structuralPending = false;
    for (const SoBRLDatabaseSource *source : sources) {
	const bool failed = source && source->realizationStatus.getValue() ==
	    SoBRLDatabaseSource::FAILED;
	/* The last synchronous realization action does not observe asynchronous
	 * publication failures or their later removal/replacement. */
	if (failed && status.failedSourceCount < UINT_MAX)
	    status.failedSourceCount++;
	if (!controller_lod_source_has_planning_contract(source))
	    continue;
	const size_t available = static_cast<size_t>(
	    std::max(0, source->getCompactInstanceCount()));
	const size_t expected =
	    source->getCompactExpectedInstanceCount();
	structuralPending = structuralPending || (!failed && expected > available);
	const size_t denominator = std::max(available, expected);
	status.availableLeafCount =
	    available > SIZE_MAX - status.availableLeafCount ?
	    SIZE_MAX : status.availableLeafCount + available;
	status.expectedLeafCount =
	    denominator > SIZE_MAX - status.expectedLeafCount ?
	    SIZE_MAX : status.expectedLeafCount + denominator;
    }

    const BObolViewLodState *viewState =
	this->d->viewAttachment->getViewLodState();
    if (viewState) {
	status.allocationUnmanagedRenderCost =
	    viewState->allocationUnmanagedRenderCost();
	(void)viewState->lastCadPresentedRenderCost(
	    status.presentedRenderCost);
	status.maximumActiveProgressiveCut =
	    viewState->maximumActiveProgressiveCut();
	status.allocationCertificateCurrent =
	    this->d->retainedAllocationCertificateCurrent(viewState) ?
		TRUE : FALSE;
	status.allocationCutsApplied =
	    this->d->retainedAllocationCutsApplied(viewState) ? TRUE : FALSE;
	status.allocationPresentationRealized =
	    this->d->retainedAllocationPresentationRealized(viewState) ?
		TRUE : FALSE;
	status.activeSourceFaces = viewState->activeSourceFaceCount();
	status.sourceMeshOccurrenceCount =
	    viewState->activeSourceMeshOccurrenceCount();
	status.temporaryCoverageOccurrenceCount =
	    viewState->temporaryCoverageOccurrenceCount();
	status.presentedPrimitiveCountValid =
	    viewState->lastCadPresentedPrimitiveCount(
		status.presentedPrimitiveCount);
	status.cadRevision = viewState->cadRevision();
	status.residentDemandRevision =
	    viewState->residentMeshDemandRevision();
	status.currentAllocationPlanSerial = allocation.currentPlanSerial(
	    revisionStamp, viewState->activeCadAllocationPlan());
	viewState->convergencePayloadCounts(status.activePayloadCount,
	    status.satisfiedPayloadCount,
	    status.memoryLimitedPayloadCount);
	size_t subpixelOccurrences = 0;
	size_t structuralBoxes = 0;
	if (viewState->lastCadPresentationOccurrenceCoverage(
		subpixelOccurrences, structuralBoxes)) {
	    status.presentedSubpixelOccurrenceCount = subpixelOccurrences;
	    status.presentedStructuralBoxCount = structuralBoxes;
	}
	status.terminalOccurrenceFailureCount =
	    viewState->cadOccurrenceTerminalFailureCount();
	status.terminalProxyOccurrenceCount =
	    viewState->cadProxyPayloadCount(BOBOL_LOD_PROXY_OBB);
	const BObolViewLodState::CadPresentationPreparationStatus preparation =
	    viewState->cadPresentationPreparationStatus();
	status.rendererPreparationTargetSignature =
	    preparation.targetSignature;
	status.rendererPreparationTotalUnits = preparation.totalUnits;
	status.rendererPreparationCompletedUnits = preparation.completedUnits;
	status.rendererPreparationRemainingUnits = preparation.remainingUnits;
	status.rendererPreparationReservedBytes = preparation.reservedBytes;
	status.rendererPreparationTargetCount = preparation.targetCount;
	status.rendererPreparationPreparingTargetCount =
	    preparation.preparingTargetCount;
	status.rendererPreparationConstrainedTargetCount =
	    preparation.constrainedTargetCount;
	status.rendererPreparationFailedTargetCount =
	    preparation.failedTargetCount;
	status.rendererPreparationInvalidTargetCount =
	    preparation.invalidTargetCount;
	BObolViewLodState::CadGpuResourceStatus gpu;
	if (viewState->cadGpuResourceStatus(gpu)) {
	    status.gpuTrackedBufferBytes = gpu.trackedBufferBytes;
	    status.gpuOrdinaryPartBufferBytes =
		gpu.ordinaryPartBufferBytes;
	    status.gpuProgressiveCutBufferBytes =
		gpu.progressiveCutBufferBytes;
	    status.gpuProgressiveActiveCutBytes =
		gpu.progressiveActiveCutBytes;
	    status.gpuBatchBufferBytes = gpu.batchBufferBytes;
	    status.gpuTriangleAtlasAllocatedBytes =
		gpu.triangleAtlasAllocatedBytes;
	    status.gpuTriangleAtlasLiveBytes =
		gpu.triangleAtlasLiveBytes;
	    status.gpuTriangleAtlasConfiguredCapacityBytes =
		gpu.triangleAtlasConfiguredCapacityBytes;
	    status.gpuTriangleAtlasPartCount =
		gpu.triangleAtlasPartCount;
	    status.gpuTriangleAtlasPageCount =
		gpu.triangleAtlasPageCount;
	    status.gpuOrdinaryPartFullUploadBytes =
		gpu.ordinaryPartFullUploadBytes;
	    status.gpuOrdinaryPartSuffixUploadBytes =
		gpu.ordinaryPartSuffixUploadBytes;
	    status.gpuOrdinaryPartGpuCopyBytes =
		gpu.ordinaryPartGpuCopyBytes;
	    status.gpuOrdinaryPartLineageReuseCount =
		gpu.ordinaryPartLineageReuseCount;
	    status.gpuOrdinaryPartLineageReplacementCount =
		gpu.ordinaryPartLineageReplacementCount;
	    status.gpuTriangleAtlasFullUploadBytes =
		gpu.triangleAtlasFullUploadBytes;
	    status.gpuTriangleAtlasSuffixUploadBytes =
		gpu.triangleAtlasSuffixUploadBytes;
	    status.gpuTriangleAtlasLineageReuseCount =
		gpu.triangleAtlasLineageReuseCount;
	    status.gpuPressureProxyCount = gpu.pressureProxyCount;
	    status.gpuProgressiveEvictionCount =
		gpu.progressiveEvictionCount;
	    status.gpuTriangleAtlasReclamationCount =
		gpu.triangleAtlasReclamationCount;
	    status.gpuResourceSampleSerial = gpu.sampleSerial;
	    status.gpuMemoryPressure = gpu.memoryPressure;
	}
    }

    BObolLodGenerationWorkStatus generationWork;
    if (this->d->lodService) {
	generationWork = this->d->lodService->generationWorkStatus(
	    this->d->lodActiveGeneration);
	const BObolLodQueueStatus queueStatus =
	    this->d->lodService->generationQueueStatusForDiagnostics(
		this->d->lodActiveGeneration);
	status.pendingTasks = generationWork.pendingTasks;
	status.pendingTasks = generationWork.delayedTasks >
		SIZE_MAX - status.pendingTasks ?
	    SIZE_MAX : status.pendingTasks + generationWork.delayedTasks;
	status.inFlight = generationWork.executingTasks;
	status.cpuAdmissionWaitingTasks =
	    generationWork.cpuAdmissionWaitingTasks;
	status.queuedResults = generationWork.queuedResults;
	status.queuedCacheWrites = generationWork.queuedCacheWrites;
	status.sharedProducerLeases = generationWork.sharedProducerLeases;
	status.runnableQueuedTasks = queueStatus.runnableTasks;
	status.dependencyBlockedTasks = queueStatus.dependencyBlockedTasks;
	status.transientMemoryBlockedTasks =
	    generationWork.transientMemoryAdmissionWaitingTasks >
		    SIZE_MAX - queueStatus.transientMemoryBlockedTasks ?
		SIZE_MAX : queueStatus.transientMemoryBlockedTasks +
		    generationWork.transientMemoryAdmissionWaitingTasks;
	status.taskSubmissionCapacityBlocked =
	    queueStatus.taskCapacityBlocked;
	status.resultSubmissionCapacityBlocked =
	    queueStatus.resultCapacityBlocked;
	status.producerStageMask = generationWork.producerStageMask;
	status.producerStage = generationWork.producerStage;
	memcpy(status.producerStageTaskCounts,
	    generationWork.producerStageTaskCounts,
	    sizeof(status.producerStageTaskCounts));
	status.producerStageTaskCount = generationWork.producerStageTaskCount;
	status.activeProducerCount = generationWork.activeProducerCount;
	status.producerStageCompletedUnits =
	    generationWork.producerStageCompletedUnits;
	status.producerStageTotalUnits =
	    generationWork.producerStageTotalUnits;
	status.oldestPendingTaskAgeMicroseconds =
	    generationWork.oldestPendingTaskAgeMicroseconds;
	status.maximumProducerQueueWaitMicroseconds =
	    generationWork.maximumProducerQueueWaitMicroseconds;
	status.maximumProducerElapsedMicroseconds =
	    generationWork.maximumProducerElapsedMicroseconds;
	status.producerStageElapsedMicroseconds =
	    generationWork.producerStageElapsedMicroseconds;
	status.activeProducerSourceFaceCount =
	    generationWork.activeProducerSourceFaceCount;
	status.activeProducerSourcePointCount =
	    generationWork.activeProducerSourcePointCount;
	status.activeProducerSourceByteCount =
	    generationWork.activeProducerSourceByteCount;
	status.residentMeshBytes =
	    this->d->lodService->residentMeshBytesForDiagnostics();
	const BObolLodResidentCapacityStatus residentCapacity =
	    this->d->lodService->residentCapacityStatus();
	status.stableResidentMeshBytes =
	    residentCapacity.stableResidentBytes;
	status.reservedResidentMeshGrowthBytes =
	    residentCapacity.reservedGrowthBytes;
	status.residentMeshLimitBytes =
	    residentCapacity.residentLimitBytes;
	status.activeWorkingSetBytes =
	    this->d->lodService->activeWorkingSetBytesForDiagnostics();
	status.peakWorkingSetBytes =
	    this->d->lodService->peakWorkingSetBytesForDiagnostics();
	status.residentCompactionCount =
	    this->d->lodService->
		residentMeshCompactionCountForDiagnostics();
	status.residentCompactionPlanCurrent =
	    this->d->lodService->residentMeshCompactionPlanForDiagnostics(
		this->d->residentMeshConsumerId(),
		&status.residentCompactionPlanRevision,
		&status.residentCompactionCandidateCount);
    }

    const bool sharedProducerPending =
	generationWork.sharedProducerLeases > 0 &&
	generationWork.activeTasks == 0 && generationWork.queuedResults == 0;
    const SbBool sourcePreparationPending =
	this->d->lodAvailabilityLedger.providerPendingCount() > 0 ||
	controller_lod_compact_inventory_incomplete(sources) ||
	sharedProducerPending;
    const SbBool structuralDiscovery =
	!structuralPending &&
	status.visibleTargetCount == 0 &&
	status.activePayloadCount == 0 &&
	this->d->lodAvailabilityLedger.providerPendingCount() > 0 &&
	this->hasProgressiveWorkPending();
    const SbBool resultPending = status.queuedResults > 0 ? TRUE : FALSE;
    /* Applied immutable results are not converged until a completed frame has
     * actually presented their batch.  The publication policy owns the
     * corresponding timer-or-frame liveness witness; expose that state here
     * so the HUD cannot report a ready view while richer data is resident but
     * still unpresented. */
    const SbBool publicationPending =
	this->d->lodPresentationTransaction.publicationPending();
    const BObolHostWorkSnapshot hostWork = this->getHostWorkSnapshot();
    /* The render request is the presentation transaction's level-triggered
     * host obligation.  A capacity-relevant request has not yet produced the
     * completed-frame evidence for the current retained controls, even when
     * no source, allocator, or publication cursor remains.  Omitting this
     * edge let waiters observe READY between a fractional-cut request and its
     * frame, then watch the supposedly fixed framebuffer refine during the
     * hold interval.  Presentation-only HUD repaints are intentionally not a
     * LoD obligation. */
    const SbBool capacityFramePending =
	hostWork.capacitySampleRequested() || hostWork.capacitySampleClaimed();
    /* synchronizePresentation() may observe a changed compact-source journal
     * and wake the owner-thread pump before advanceProgressiveWork() has begun
     * the replacement submission pass.  The source revision is already the
     * level-triggered work fact during that handoff.  Project it as planning
     * here; otherwise the public state briefly reports a nonterminal pump with
     * no owner even though its next transition is deterministic. */
    const bool sourceInputsPending =
	this->automaticLodControlEnabled() &&
	controller_lod_source_inputs_unsubmitted(
	    sources, this->d->lodSourceEvidence.submitted());
    BObolLodViewStatusReducer::Inputs reducerInputs;
    reducerInputs.viewEpoch = this->d->lodViewRevision;
    reducerInputs.policyEpoch = this->d->lodPolicyRevision;
    reducerInputs.enabled = this->automaticLodControlEnabled() != FALSE;
    reducerInputs.control = this->d->lodControllerControlInputs(
	generationWork.queuedResults != 0);
    reducerInputs.control.submission = reducerInputs.control.submission ||
	sourceInputsPending;
    const bool presentationQualityPending =
	this->d->rendererCeilingQualityPending();
    /* This level-triggered fact bridges resident suffix publication to the
     * terminal-quality reducer.  Without it a background compaction owner can
     * conceal an unproven coarse ceiling from both readiness and liveness. */
    reducerInputs.control.qualityProbe = reducerInputs.control.qualityProbe ||
	presentationQualityPending;
    /* Coverage is an inventory proof, not compaction state.  Keep its active
     * census in the finite work ledger even when an older retained framebuffer
     * still supplies a useful visual. */
    reducerInputs.control.inventory = reducerInputs.control.inventory ||
	structuralPending || structuralDiscovery;
    reducerInputs.control.availability = sourcePreparationPending != FALSE;
    reducerInputs.control.result =
	reducerInputs.control.result || resultPending != FALSE;
    reducerInputs.control.publication =
	reducerInputs.control.publication || publicationPending != FALSE;
    reducerInputs.control.structuralFrontier =
	reducerInputs.control.structuralFrontier ||
	status.presentedStructuralBoxCount >
	    status.terminalOccurrenceFailureCount;
    reducerInputs.control.capacityFrame = capacityFramePending != FALSE;
    reducerInputs.control.cacheWrite = status.queuedCacheWrites > 0;

    BObolLodAdmissionPlanner::PointCalibrationProducerInputs
	pointProducerInputs;
    pointProducerInputs.submissionPending =
	this->d->lodSubmissionPass.active() != FALSE;
    pointProducerInputs.discoveryCalibrationPending =
	this->d->lodPublicationScheduler.pointAdmissionFramePending();
    pointProducerInputs.stableCalibrationPending =
	this->d->lodPointQualityPhase.presentationPending();
    pointProducerInputs.capacityAllocationPending =
	this->d->lodAdmissionEvidence.capacity().capacityAllocationPending();
    pointProducerInputs.capacitySamplePending =
	this->d->lodAdmissionEvidence.capacity().presentationFramePending();
    pointProducerInputs.headroomProbePending =
	this->d->lodAdmissionEvidence.headroom().retryPending();
    const BObolViewLodState *witnessPresentationState =
	this->d->viewAttachment ?
	    this->d->viewAttachment->getViewLodState() : NULL;
    pointProducerInputs.stablePresentationAvailable =
	witnessPresentationState &&
	witnessPresentationState->hasCadPresentationAssemblies();
    pointProducerInputs.providerPending =
	this->d->lodAvailabilityLedger.providerPendingCount() > 0;
    pointProducerInputs.servicePending = status.pendingTasks > 0 ||
	status.inFlight > 0 || status.queuedResults > 0;
    pointProducerInputs.publicationAwaitingFrameRequest =
	this->d->lodPresentationTransaction.
	    publicationAwaitingFrameRequest();
    const bool pointProducerOwnsFrame =
	BObolLodAdmissionPlanner::pointProducerOwnsCalibrationFrame(
	    pointProducerInputs);
    reducerInputs.presentationProgress.renderPending =
	hostWork.renderPending();
    reducerInputs.presentationProgress.controllerPumpPending =
	hostWork.pumpPending() &&
	this->d->lodControllerPresentationPumpPending(
	    hostWork.renderPending());
    reducerInputs.presentationProgress.finiteTimerPending =
	this->d->lodPresentationTransaction.
	    publicationAwaitingFrameRequest();
    reducerInputs.presentationProgress.independentProducerPending =
	this->d->lodPointQualityPhase.presentationPending() &&
	pointProducerOwnsFrame;
    reducerInputs.presentationProgress.claimedFramePending =
	hostWork.frameClaimed() != FALSE;

    status.refinementFramePending =
	(this->d->lodPresentationTransaction.barrierPending() ||
	 capacityFramePending) ? TRUE : FALSE;
    status.activeGeneration = this->d->lodActiveGeneration;
    status.submissionSourceIndex = this->d->lodSubmissionSourceIndex;
    status.submissionEntryOffset = this->d->lodSubmissionEntryOffset;
    status.budgetCalibrationPending =
	this->d->lodAdmissionEvidence.capacity().capacityTransactionPending() ||
	this->d->lodAdmissionEvidence.headroom().retryPending();
    status.stablePresentationHandoffPending =
	this->d->lodPresentationPolicy.handoffPending() ? TRUE : FALSE;
    status.pointProxyCalibrationPending =
	(this->d->lodPublicationScheduler.pointAdmissionFramePending() ||
	 this->d->lodPointQualityPhase.pending() ||
	 this->d->lodStructuralRepair.pointRelaxationPending()) ? TRUE : FALSE;
    status.pointProxyAdmissionFramePending =
	this->d->lodPublicationScheduler.pointAdmissionFramePending() ? TRUE : FALSE;
    status.stablePointProxyCalibrationPending =
	this->d->lodPointQualityPhase.presentationPending() ? TRUE : FALSE;
    status.pointProxyTriangleRecoveryPending =
	this->d->lodPointQualityPhase.triangleRecoveryPending() ? TRUE : FALSE;
    status.residentGrowthReallocationPending =
	this->d->lodAvailabilityLedger.residentGrowthPending() ? TRUE : FALSE;
    status.publicationFramePending = publicationPending;
    status.sourcePreparationPending = sourcePreparationPending;
    status.sourcePreparationProviderCount =
	this->d->lodAvailabilityLedger.providerPendingCount();
    for (const BObolProgressiveProviderRecord &provider :
	 this->d->progressiveProviders) {
	status.sourcePreparationCompletedUnits =
	    controller_lod_saturating_add_u64(
		status.sourcePreparationCompletedUnits,
		provider.sourcePreparationCompletedUnits);
	status.sourcePreparationTotalUnits = controller_lod_saturating_add_u64(
	    status.sourcePreparationTotalUnits,
	    provider.sourcePreparationTotalUnits);
    }

    if (this->automaticLodControlEnabled() && this->d->lodService) {
	status.serviceResidentAdmissionRevision =
	    this->d->lodService->residentMeshAdmissionRevision();
	status.observedResidentAdmissionRevision =
	    this->d->lodResidentAdmissionRevision.load(
		std::memory_order_acquire);
    }
    const bool residentAdmissionPending =
	status.serviceResidentAdmissionRevision !=
	    status.observedResidentAdmissionRevision;
    size_t presentedPrimitiveCount = 0;
    const bool allocationPresentationRealized = viewState &&
	this->d->retainedAllocationPresentationRealized(viewState);
    const bool stableBudgetLimited =
	!this->d->forceTerminalLodRefinement &&
	this->d->lodAdmissionEvidence.capacity().stableBudgetLimited();
    const bool allocationConstraintPresented =
	stableBudgetLimited && allocationPresentationRealized;
    const bool staticDeadlineConstraintPresented =
	this->d->lodStaticQualityTrial.rejectedFor(revisionStamp) ||
	this->d->lodStaticQualityTrial.acceptedRendererCeilingFor(
	    revisionStamp, this->d->lodInteractiveProgressiveCeiling,
	    viewState ?
		viewState->cadPresentationProgressiveCutNextFraction() : 0.0f);

    reducerInputs.expectedLeafCount = status.expectedLeafCount;
    reducerInputs.availableLeafCount = status.availableLeafCount;
    reducerInputs.visibleTargetCount = status.visibleTargetCount;
    reducerInputs.activePayloadCount = status.activePayloadCount;
    reducerInputs.satisfiedPayloadCount = status.satisfiedPayloadCount;
    reducerInputs.presentedSubpixelOccurrenceCount =
	status.presentedSubpixelOccurrenceCount;
    reducerInputs.presentedStructuralBoxCount =
	status.presentedStructuralBoxCount;
    reducerInputs.terminalProxyOccurrenceCount =
	status.terminalProxyOccurrenceCount;
    reducerInputs.terminalOccurrenceFailureCount =
	status.terminalOccurrenceFailureCount;
    reducerInputs.memoryLimitedPayloadCount = status.memoryLimitedPayloadCount;
    reducerInputs.missingMeshBudgetBlockedCount =
	this->d->lodRetainedPass.missingMeshBudgetBlockedCount();
    reducerInputs.pendingTasks = status.pendingTasks;
    reducerInputs.inFlight = status.inFlight;
    reducerInputs.queuedResults = status.queuedResults;
    reducerInputs.sharedProducerLeases = status.sharedProducerLeases;
    reducerInputs.queuedCacheWrites = status.queuedCacheWrites;
    reducerInputs.stableResidentMeshBytes = status.stableResidentMeshBytes;
    reducerInputs.residentMeshLimitBytes = status.residentMeshLimitBytes;
    reducerInputs.gpuTrackedBufferBytes = status.gpuTrackedBufferBytes;
    reducerInputs.failedSourceCount = status.failedSourceCount;
    reducerInputs.structuralDiscovery = structuralDiscovery != FALSE;
    reducerInputs.visibilityCensusComplete =
	this->d->lodCoveragePolicy.hasCompleteVisibleCount();
    reducerInputs.sourcePreparationCompletedUnits =
	status.sourcePreparationCompletedUnits;
    reducerInputs.sourcePreparationTotalUnits =
	status.sourcePreparationTotalUnits;
    reducerInputs.rendererPreparationRemainingUnits =
	status.rendererPreparationRemainingUnits;
    reducerInputs.rendererPreparationPreparingTargetCount =
	status.rendererPreparationPreparingTargetCount;
    reducerInputs.presentationQualityPending = presentationQualityPending;
    reducerInputs.capacitySearchCompletedUnits =
	status.capacitySearchCompletedUnits;
    reducerInputs.capacitySearchTotalUnits = status.capacitySearchTotalUnits;
    reducerInputs.progressiveWorkPending =
	this->hasProgressiveWorkPending() != FALSE || residentAdmissionPending;
    reducerInputs.gpuMemoryPressure = status.gpuMemoryPressure != FALSE;
    reducerInputs.stableBudgetLimited = stableBudgetLimited;
    reducerInputs.currentPresentationProven = viewState &&
	viewState->lastCadPresentationFrameExact() &&
	viewState->cadMeshPresentationsReady() &&
	viewState->lastCadPresentedPrimitiveCount(presentedPrimitiveCount) &&
	presentedPrimitiveCount > 0;
    reducerInputs.pixelDemandPresentationProven =
	status.currentAllocationPlanSerial != 0 &&
	status.visibleTargetCount > 0 &&
	allocationPresentationRealized && allocation.selectsPixelDemand();
    reducerInputs.constrainedPresentationProven =
	allocationConstraintPresented || staticDeadlineConstraintPresented ||
	status.terminalProxyOccurrenceCount > 0;
    reducerInputs.presentationLimited =
	!this->d->forceTerminalLodRefinement &&
	(this->d->lodInteractiveProgressiveCeiling >= 0 ||
	 this->d->lodPresentationPointProxyPixelThreshold > 1.01f ||
	 this->d->lodStaticQualityTrial.capacityRejected() ||
	 status.terminalProxyOccurrenceCount > 0);
    reducerInputs.externalProgressWitness = status.pendingTasks > 0 ||
	status.inFlight > 0 || status.queuedResults > 0 ||
	status.sharedProducerLeases > 0 ||
	hostWork.pumpPending() || hostWork.renderPending() ||
	hostWork.frameClaimed();
    if (this->d->lodAdmissionEvidence.capacity().stableBudgetLimited())
	reducerInputs.baseConstraintEvidenceMask |=
	    BOBOL_LOD_CONSTRAINT_STABLE_BUDGET;
    if (this->d->lodInteractiveProgressiveCeiling >= 0)
	reducerInputs.baseConstraintEvidenceMask |=
	    BOBOL_LOD_CONSTRAINT_PROGRESSIVE_CEILING;
    if (this->d->lodPresentationPointProxyPixelThreshold > 1.01f)
	reducerInputs.baseConstraintEvidenceMask |=
	    BOBOL_LOD_CONSTRAINT_SUBPIXEL_AGGREGATION;
    if (this->d->lodStaticQualityTrial.accepted() ||
	this->d->lodStaticQualityTrial.capacityRejected())
	reducerInputs.baseConstraintEvidenceMask |=
	    BOBOL_LOD_CONSTRAINT_STATIC_DEADLINE;

    const BObolLodViewStatusReducer::Result reduced =
	BObolLodViewStatusReducer::evaluate(
	    this->d->lodConvergencePolicy, reducerInputs);
    const BObolLodConvergencePolicy::Decision &convergence =
	reduced.convergence;
    const BObolLodControlRefinement::Snapshot &effectiveControl =
	reduced.effectiveControl;

    static_assert(
	static_cast<int>(BObolLodConvergencePolicy::Phase::IDLE) ==
	    BOBOL_LOD_CONVERGENCE_IDLE &&
	static_cast<int>(BObolLodConvergencePolicy::Phase::DISCOVERING) ==
	    BOBOL_LOD_CONVERGENCE_DISCOVERING &&
	static_cast<int>(BObolLodConvergencePolicy::Phase::INTERACTIVE) ==
	    BOBOL_LOD_CONVERGENCE_INTERACTIVE &&
	static_cast<int>(BObolLodConvergencePolicy::Phase::REFINING) ==
	    BOBOL_LOD_CONVERGENCE_REFINING &&
	static_cast<int>(BObolLodConvergencePolicy::Phase::CALIBRATING) ==
	    BOBOL_LOD_CONVERGENCE_CALIBRATING &&
	static_cast<int>(BObolLodConvergencePolicy::Phase::BACKGROUND) ==
	    BOBOL_LOD_CONVERGENCE_BACKGROUND &&
	static_cast<int>(BObolLodConvergencePolicy::Phase::CONVERROR) ==
	    BOBOL_LOD_CONVERGENCE_ERROR &&
	static_cast<int>(BObolLodConvergencePolicy::Phase::PREPARING) ==
	    BOBOL_LOD_CONVERGENCE_PREPARING,
	"public and private LoD convergence phases must agree");
    static_assert(
	static_cast<int>(BObolLodConvergencePolicy::Outcome::ACTIVE) ==
	    BOBOL_LOD_PRESENTATION_ACTIVE &&
	static_cast<int>(BObolLodConvergencePolicy::Outcome::READY) ==
	    BOBOL_LOD_PRESENTATION_READY &&
	static_cast<int>(BObolLodConvergencePolicy::Outcome::CONSTRAINED) ==
	    BOBOL_LOD_PRESENTATION_CONSTRAINED &&
	static_cast<int>(BObolLodConvergencePolicy::Outcome::FAILED) ==
	    BOBOL_LOD_PRESENTATION_ERROR,
	"public and private LoD presentation outcomes must agree");
    static_assert(
	BObolLodControlRefinement::bit(
	    BObolLodControlRefinement::Work::INTERACTION) ==
	    BOBOL_LOD_CONTROL_OBLIGATION_INTERACTION &&
	BObolLodControlRefinement::bit(
	    BObolLodControlRefinement::Work::INVENTORY) ==
	    BOBOL_LOD_CONTROL_OBLIGATION_INVENTORY &&
	BObolLodControlRefinement::bit(
	    BObolLodControlRefinement::Work::AVAILABILITY) ==
	    BOBOL_LOD_CONTROL_OBLIGATION_AVAILABILITY &&
	BObolLodControlRefinement::bit(
	    BObolLodControlRefinement::Work::PUBLICATION) ==
	    BOBOL_LOD_CONTROL_OBLIGATION_PUBLICATION &&
	BObolLodControlRefinement::bit(
	    BObolLodControlRefinement::Work::PLANNING) ==
	    BOBOL_LOD_CONTROL_OBLIGATION_PLANNING &&
	BObolLodControlRefinement::bit(
	    BObolLodControlRefinement::Work::PRESENTATION) ==
	    BOBOL_LOD_CONTROL_OBLIGATION_PRESENTATION &&
	BObolLodControlRefinement::bit(
	    BObolLodControlRefinement::Work::HANDOFF) ==
	    BOBOL_LOD_CONTROL_OBLIGATION_HANDOFF &&
	BObolLodControlRefinement::bit(
	    BObolLodControlRefinement::Work::COMPACTION) ==
	    BOBOL_LOD_CONTROL_OBLIGATION_COMPACTION &&
	BObolLodControlRefinement::bit(
	    BObolLodControlRefinement::Work::CACHE_WRITE) ==
	    BOBOL_LOD_CONTROL_OBLIGATION_CACHE_WRITE,
	"public and private LoD work ledgers must agree");
    static_assert(
	static_cast<int>(BObolLodControlRefinement::Owner::NONE) ==
	    BOBOL_LOD_CONTROL_OWNER_NONE &&
	static_cast<int>(BObolLodControlRefinement::Owner::INTERACTION) ==
	    BOBOL_LOD_CONTROL_OWNER_INTERACTION &&
	static_cast<int>(BObolLodControlRefinement::Owner::INVENTORY) ==
	    BOBOL_LOD_CONTROL_OWNER_INVENTORY &&
	static_cast<int>(BObolLodControlRefinement::Owner::AVAILABILITY) ==
	    BOBOL_LOD_CONTROL_OWNER_AVAILABILITY &&
	static_cast<int>(BObolLodControlRefinement::Owner::PUBLICATION) ==
	    BOBOL_LOD_CONTROL_OWNER_PUBLICATION &&
	static_cast<int>(BObolLodControlRefinement::Owner::PLANNING) ==
	    BOBOL_LOD_CONTROL_OWNER_PLANNING &&
	static_cast<int>(BObolLodControlRefinement::Owner::PRESENTATION) ==
	    BOBOL_LOD_CONTROL_OWNER_PRESENTATION &&
	static_cast<int>(BObolLodControlRefinement::Owner::HANDOFF) ==
	    BOBOL_LOD_CONTROL_OWNER_HANDOFF &&
	static_cast<int>(BObolLodControlRefinement::Owner::COMPACTION) ==
	    BOBOL_LOD_CONTROL_OWNER_COMPACTION &&
	static_cast<int>(BObolLodControlRefinement::Owner::CACHE_WRITE) ==
	    BOBOL_LOD_CONTROL_OWNER_CACHE_WRITE,
	"public and private LoD control owners must agree");
    static_assert(
	BObolLodControlRefinement::bit(
	    BObolLodControlRefinement::Violation::OWNERLESS_WORK) ==
	    BOBOL_LOD_CONTROL_VIOLATION_OWNERLESS_WORK &&
	BObolLodControlRefinement::bit(
	    BObolLodControlRefinement::Violation::TERMINAL_WITH_WORK) ==
	    BOBOL_LOD_CONTROL_VIOLATION_TERMINAL_WITH_WORK &&
	BObolLodControlRefinement::bit(
	    BObolLodControlRefinement::Violation::INVALID_READINESS) ==
	    BOBOL_LOD_CONTROL_VIOLATION_INVALID_READINESS &&
	BObolLodControlRefinement::bit(
	    BObolLodControlRefinement::Violation::INVALID_OWNER) ==
	    BOBOL_LOD_CONTROL_VIOLATION_INVALID_OWNER &&
	BObolLodControlRefinement::bit(
	    BObolLodControlRefinement::Violation::UNWITNESSED_PRESENTATION) ==
	    BOBOL_LOD_CONTROL_VIOLATION_UNWITNESSED_PRESENTATION &&
	BObolLodControlRefinement::bit(
	    BObolLodControlRefinement::Violation::UNWITNESSED_CONSTRAINT) ==
	    BOBOL_LOD_CONTROL_VIOLATION_UNWITNESSED_CONSTRAINT &&
	BObolLodControlRefinement::bit(
	    BObolLodControlRefinement::Violation::UNWITNESSED_PLANNING) ==
	    BOBOL_LOD_CONTROL_VIOLATION_UNWITNESSED_PLANNING &&
	BObolLodControlRefinement::bit(
	    BObolLodControlRefinement::Violation::
		NONTERMINAL_WITHOUT_PROGRESS) ==
	    BOBOL_LOD_CONTROL_VIOLATION_NONTERMINAL_WITHOUT_PROGRESS,
	"public and private LoD refinement violations must agree");
    static_assert(
	BObolLodControlRefinement::bit(
	    BObolLodControlRefinement::PresentationWitness::RENDER) ==
	    BOBOL_LOD_PRESENTATION_WITNESS_RENDER &&
	BObolLodControlRefinement::bit(
	    BObolLodControlRefinement::PresentationWitness::CONTROLLER_PUMP) ==
	    BOBOL_LOD_PRESENTATION_WITNESS_CONTROLLER_PUMP &&
	BObolLodControlRefinement::bit(
	    BObolLodControlRefinement::PresentationWitness::TIMER) ==
	    BOBOL_LOD_PRESENTATION_WITNESS_TIMER &&
	BObolLodControlRefinement::bit(
	    BObolLodControlRefinement::PresentationWitness::
		INDEPENDENT_PRODUCER) ==
	    BOBOL_LOD_PRESENTATION_WITNESS_INDEPENDENT_PRODUCER &&
	BObolLodControlRefinement::bit(
	    BObolLodControlRefinement::PresentationWitness::CLAIMED_FRAME) ==
	    BOBOL_LOD_PRESENTATION_WITNESS_CLAIMED_FRAME,
	"public and private presentation witnesses must agree");

    status.phase = static_cast<int>(convergence.phase);
    status.outcome = static_cast<int>(convergence.outcome);
    status.controlObligationMask = effectiveControl.obligations;
    status.controlOwner = static_cast<int>(effectiveControl.owner);
    status.constraintEvidenceMask = reduced.constraintEvidenceMask;
    status.controlViolationMask = reduced.controlViolationMask;
    status.controlPresentationWitnessMask = reduced.presentationWitnessMask;
    status.fraction = convergence.fraction;
    status.terminal = convergence.terminal ? TRUE : FALSE;
    status.terminalError = convergence.terminalError ? TRUE : FALSE;
    status.viewReady = convergence.viewReady ? TRUE : FALSE;
    status.hasLodState = convergence.hasLodState ? TRUE : FALSE;
    status.backgroundPending =
	convergence.backgroundPending ? TRUE : FALSE;
    status.semanticPresentationFramePending =
	effectiveControl.owner == BObolLodControlRefinement::Owner::PRESENTATION &&
	effectiveControl.obligations == BObolLodControlRefinement::bit(
	    BObolLodControlRefinement::Work::PRESENTATION) &&
	!status.budgetCalibrationPending &&
	!status.pointProxyCalibrationPending &&
	!status.publicationFramePending &&
	!status.backgroundPending ? TRUE : FALSE;
    status.memoryLimited = convergence.memoryLimited ? TRUE : FALSE;
    status.performanceLimited =
	convergence.performanceLimited ? TRUE : FALSE;
    status.proxyReasons = reduced.proxyReasons;

    const int64_t observationMicroseconds = bu_gettime();
    BObolLodEpisodeTracker::Inputs episodeInputs;
    episodeInputs.episodeRevision = this->d->lodEpisodeRevision;
    episodeInputs.episodeStartMicroseconds =
	this->d->lodEpisodeEpochStartMicroseconds;
    episodeInputs.observationMicroseconds = observationMicroseconds;
    episodeInputs.hasLodState = status.hasLodState != FALSE;
    episodeInputs.exactPresentation = viewState &&
	viewState->lastCadPresentationFrameExact();
    episodeInputs.populationComplete =
	this->d->lodCoveragePolicy.hasCompleteVisibleCount() &&
	status.sourcePreparationPending == FALSE;
    episodeInputs.proxyPresented =
	status.proxyReasons.reasonMask != BOBOL_LOD_PROXY_REASON_NONE;
    /* Generated voxel/point coverage is intentionally a mesh-shaped draw
     * payload, but it is not the source-geometry milestone the operator is
     * waiting for.  Use the representation-neutral occurrence count rather
     * than total faces so coverage triangles cannot end the pending state
     * early and genuine wire meshes can still satisfy it. */
    episodeInputs.meshPresented = episodeInputs.exactPresentation &&
	status.presentedPrimitiveCountValid != FALSE &&
	status.presentedPrimitiveCount > 0 &&
	status.sourceMeshOccurrenceCount > 0;
    episodeInputs.stableView = status.terminal != FALSE &&
	status.viewReady != FALSE && status.terminalError == FALSE;
    episodeInputs.structuralProxyCount =
	status.presentedStructuralBoxCount;
    status.episode = this->d->lodEpisodeTracker.observe(episodeInputs);

    BObolLodProgressEstimator::Inputs estimateInputs;
    estimateInputs.episodeRevision = this->d->lodEpisodeRevision;
    estimateInputs.refinementTierEpoch = this->d->lodPolicyRevision;
    estimateInputs.renderCompletionSerial =
	this->d->renderCompletionSerial;
    estimateInputs.episodeStartMicroseconds =
	this->d->lodEpisodeEpochStartMicroseconds;
    estimateInputs.observationMicroseconds = observationMicroseconds;
    estimateInputs.terminal = convergence.terminal;

    BObolLodProgressEstimator::WorkRank &discoveryRank =
	estimateInputs.rank(BObolLodProgressEstimator::Rank::DISCOVERY);
    discoveryRank.present = status.expectedLeafCount > 0;
    discoveryRank.completed = static_cast<uint64_t>(std::min(
	status.availableLeafCount, status.expectedLeafCount));
    discoveryRank.total = static_cast<uint64_t>(status.expectedLeafCount);

    BObolLodProgressEstimator::WorkRank &sourceRank =
	estimateInputs.rank(
	    BObolLodProgressEstimator::Rank::SOURCE_PREPARATION);
    sourceRank.present = status.sourcePreparationTotalUnits > 0;
    sourceRank.completed = status.sourcePreparationCompletedUnits;
    sourceRank.total = status.sourcePreparationTotalUnits;

    BObolLodProgressEstimator::WorkRank &rendererRank =
	estimateInputs.rank(
	    BObolLodProgressEstimator::Rank::RENDERER_PREPARATION);
    rendererRank.present = status.rendererPreparationTotalUnits > 0;
    rendererRank.completed = status.rendererPreparationCompletedUnits;
    rendererRank.total = status.rendererPreparationTotalUnits;

    BObolLodProgressEstimator::WorkRank &visualRank =
	estimateInputs.rank(
	    BObolLodProgressEstimator::Rank::VISIBLE_RESOLUTION);
    visualRank.present = this->d->lodCoveragePolicy.hasCompleteVisibleCount() &&
	status.activePayloadCount > 0;
    const uint64_t visiblySatisfied = controller_lod_saturating_add_u64(
	static_cast<uint64_t>(status.satisfiedPayloadCount),
	static_cast<uint64_t>(status.memoryLimitedPayloadCount));
    visualRank.completed = std::min(visiblySatisfied,
	static_cast<uint64_t>(status.activePayloadCount));
    visualRank.total = static_cast<uint64_t>(status.activePayloadCount);

    BObolLodProgressEstimator::WorkRank &capacityRank =
	estimateInputs.rank(
	    BObolLodProgressEstimator::Rank::CAPACITY_SEARCH);
    capacityRank.present = status.capacitySearchTotalUnits > 0;
    capacityRank.completed = status.capacitySearchCompletedUnits;
    capacityRank.total = status.capacitySearchTotalUnits;

    bool hasIncompleteFiniteRank = false;
    for (const BObolLodProgressEstimator::WorkRank &rank :
	 estimateInputs.ranks) {
	if (rank.present && rank.completed < rank.total) {
	    hasIncompleteFiniteRank = true;
	    break;
	}
    }
    const bool sourceRankUnknown = sourcePreparationPending != FALSE &&
	status.sourcePreparationTotalUnits == 0;
    const bool rendererRankUnknown =
	status.rendererPreparationPreparingTargetCount > 0 &&
	status.rendererPreparationTotalUnits == 0;
    const bool visibilityRankUnknown = convergence.visualPending &&
	!this->d->lodCoveragePolicy.hasCompleteVisibleCount();
    const bool unrankedControlWork = convergence.visualPending &&
	!hasIncompleteFiniteRank &&
	effectiveControl.owner != BObolLodControlRefinement::Owner::PRESENTATION &&
	effectiveControl.owner != BObolLodControlRefinement::Owner::HANDOFF;
    estimateInputs.unknownForegroundWork =
	this->d->lodInteractionSession.active() || sourceRankUnknown ||
	rendererRankUnknown || visibilityRankUnknown || unrankedControlWork;

    if (!convergence.terminal) {
	static constexpr uint64_t nanosecondsPerMicrosecond = 1000;
	static constexpr long double microsecondsPerSecond = 1000000.0L;
	const uint64_t observedFrameMicroseconds = std::max(
	    this->d->lastSceneRenderTimeNanoseconds,
	    this->d->lastRenderTimeNanoseconds) / nanosecondsPerMicrosecond;
	const long double stableFps = std::max<long double>(1.0L,
	    static_cast<long double>(this->d->lodStableTargetFps));
	const uint64_t targetFrameMicroseconds = static_cast<uint64_t>(
	    microsecondsPerSecond / stableFps);
	estimateInputs.finalPresentationMicroseconds = std::max(
	    observedFrameMicroseconds, targetFrameMicroseconds);
    }
    const BObolLodProgressEstimator::Estimate estimate =
	this->d->lodProgressEstimator.evaluate(estimateInputs);
    status.progressEstimateAvailable = estimate.available ? TRUE : FALSE;
    status.estimatedFraction = estimate.fraction;
    status.estimatedRemainingMilliseconds = estimate.remainingMilliseconds;
}

double
BObolViewController::getCalibratedLodRenderCostPerSecond(void) const
{
    const long double value = this->d->lodInteractionSession.active() ?
	this->d->lodInteractiveCalibratedRenderCostPerSecond :
	this->d->lodStableCalibratedRenderCostPerSecond;
    return value >= static_cast<long double>(
	std::numeric_limits<double>::max()) ?
	std::numeric_limits<double>::max() : static_cast<double>(value);
}

double
BObolViewController::getInteractiveCalibratedLodRenderCostPerSecond(void) const
{
    const long double value =
	this->d->lodInteractiveCalibratedRenderCostPerSecond;
    return value >= static_cast<long double>(
	std::numeric_limits<double>::max()) ?
	std::numeric_limits<double>::max() : static_cast<double>(value);
}

double
BObolViewController::getStableCalibratedLodRenderCostPerSecond(void) const
{
    const long double value =
	this->d->lodStableCalibratedRenderCostPerSecond;
    return value >= static_cast<long double>(
	std::numeric_limits<double>::max()) ?
	std::numeric_limits<double>::max() : static_cast<double>(value);
}

