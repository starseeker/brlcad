/* V I E W _ C O N T R O L L E R _ R E N D E R _ R E C O V E R Y . C P P
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
  * Executes bounded render passes and owns frame interruption, timing,
 * static-frame reuse, image readback, and render-request bookkeeping.
 */

#include "common.h"

#include "bu/log.h"
#include "bu/str.h"
#include "bu/datetime.h"

#include "bvs.h"
#include "BObol/BDatabaseSource.h"
#include "BObol/BEditPreview.h"
#include "BObol/BExportAction.h"
#include "BObol/BHUDLabelOverlay.h"
#include "BObol/BLineLayerOverlay.h"
#include "BObol/BLodService.h"
#include "BObol/BLodUpdateAction.h"
#include "BObol/BMeasureAction.h"
#include "BObol/BMeshLodSubmitAction.h"
#include "BObol/BMeshResidencyAction.h"
#include "BObol/BMeshShape.h"
#include "BObol/BPickDetail.h"
#include "BObol/BSceneController.h"
#include "BObol/BSnapAction.h"
#include "BObol/BViewAttachment.h"
#include "BObol/BViewController.h"
#include "BObol/BViewLod.h"
#include "BObol/BViewStore.h"
#include "cad_assembly_private.h"
#include "lod_coordinator_private.h"
#include "presentation_preparation_private.h"
#include "retained_allocation_private.h"
#include "view_controller_private.h"
#include "raytrace.h"
#include "rt/view.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <climits>
#include <cmath>
#include <condition_variable>
#include <cstdlib>
#include <cstdint>
#include <deque>
#include <limits>
#include <memory>
#include <mutex>
#include <new>
#include <queue>
#include <string.h>
#include <type_traits>
#include <unordered_map>
#include <utility>
#include <vector>

#include <Inventor/SbName.h>
#include <Inventor/SbPlane.h>
#include <Inventor/SoDB.h>
#include <Inventor/SoRenderManager.h>
#include <Inventor/SoViewport.h>
#include <Inventor/SoOffscreenRenderer.h>
#include <Inventor/actions/SoGLRenderAction.h>
#include <Inventor/elements/SoGLCacheContextElement.h>
#include <Inventor/gl.h>
#include <Inventor/nodes/SoCamera.h>
#include <Inventor/nodes/SoClipPlane.h>
#include <Inventor/nodes/SoDepthBuffer.h>
#include <Inventor/nodes/SoDirectionalLight.h>
#include <Inventor/nodes/SoEnvironment.h>
#include <Inventor/nodes/SoGroup.h>
#include <Inventor/nodes/SoLight.h>
#include <Inventor/nodes/SoLightModel.h>
#include <Inventor/nodes/SoOrthographicCamera.h>
#include <Inventor/nodes/SoPerspectiveCamera.h>
#include <Inventor/nodes/SoPointLight.h>
#include <Inventor/nodes/SoSpotLight.h>

ControllerStructuralSelection
controller_select_structural_occurrences(
    BObolViewController *controller, const BObolViewLodState *viewLodState,
    ControllerStructuralSelectionMode mode, float pixelThreshold = 1.0f,
    size_t maximumPlannedOccurrences = SIZE_MAX);
uint64_t
controller_structural_frontier_identity(
    const BObolViewLodState::CadStructuralProjectionHistogram &projection,
    const std::vector<std::pair<SoBRLDatabaseSource *, std::vector<size_t>>>
	&plans);

void
BObolViewController::requestStructuralPointAdmissionFrame(const char *reason)
{
    /* A structural classifier frame and a stable mesh-quality sample cannot
     * own the same presentation.  In particular, stable calibration may
     * pause an already installed CAD assembly while structural admission is
     * the producer which can replace its boxes.  Transfer ownership before
     * publishing the level-triggered render request, so there is always one
     * enabled successor and one frame consumer. */
    this->d->lodPointQualityPhase.completeCalibration();
    this->d->lodPublicationScheduler.requestPointAdmissionFrame();
    this->requestLodCapacityRender(reason);
}

void
BObolViewController::advanceStableLodReducerIfReady(void)
{
    if (!this->automaticLodControlEnabled())
	return;

    /* Deterministic/offline convergence already owns an unbounded, pixel-
     * exact admission policy.  Static headroom probing is the interactive
     * policy's bounded attempt to exceed its preferred frame cadence; arming
     * that finite-policy transaction while terminal mode is active creates an
     * impossible successor.  The terminal allocator deliberately cannot
     * produce the finite retained-allocation certificate which a handoff
     * requires, so the cursor otherwise repeats an unchanged scene pass
     * forever.  Treat this as a mode-domain guard at the producer, rather than
     * repeatedly cancelling the invalid handoff in the consumer. */
    if (this->d->forceTerminalLodRefinement)
	return;

    /* A threshold mutation is not authoritative until the renderer has
     * classified one exact frame at that threshold.  Provider pumping may
     * continue behind this barrier, but neither another threshold change nor
     * mesh admission may consume the preceding classifier result.  This
     * includes a one-pixel trial armed while completing a coarse structural
     * seed: the histogram below still describes the coarse frame and must not
     * overwrite the successor trial before it reaches the renderer. */

    const bool saturatedPointCalibration =
	this->d->lodPointQualityPhase.presentationPending() &&
	BObolLodAdmissionPlanner::pointAtMaximumPixelThreshold(
	    this->d->lodPresentationPointProxyPixelThreshold);

    const bool pointReducerMayAdvance =
	BObolLodAdmissionPlanner::maySeedPointStructuralDistribution(
	    this->d->lodPublicationScheduler.pointAdmissionFramePending(),
	    this->d->lodPointQualityPhase.presentationPending(),
	    this->d->lodPointQualityPhase.triangleRecoveryPending()) ||
	saturatedPointCalibration;

    const BObolViewLodState *viewLodState = this->d->viewAttachment ?
	this->d->viewAttachment->getViewLodState() : NULL;
    const size_t activePopulationCost = viewLodState ?
	viewLodState->activeRenderCost() : 0;
    size_t presentedRenderCost = 0;
    const bool presentedRenderCostObserved = viewLodState &&
	viewLodState->lastCadPresentedRenderCost(presentedRenderCost);
    const bool exactCompletedFrame = presentedRenderCostObserved &&
	presentedRenderCost > 0 &&
	viewLodState->lastCadPresentationFrameExact();
    /* Retained CAD work records outlive the host traversal which produced
     * them.  Point threshold alone is not a presentation identity: provider
     * publication or a renderer-route change can alter submitted work while
     * retaining that threshold.  Consume time only with the exact backend
     * cost reported by the same frame. */
    const uint64_t reusableCadSampleNanoseconds =
	presentedRenderCostObserved ?
	this->d->lodFrameBudget.cadPresentationNanosecondsAt(
	    this->d->lodPresentationPointProxyPixelThreshold,
	    presentedRenderCost) : 0;
    const uint64_t structuralSampleNanoseconds =
	presentedRenderCostObserved ?
	this->d->lodFrameBudget.
	    structuralPresentationNanosecondsAt(
		this->d->lodPresentationPointProxyPixelThreshold,
		presentedRenderCost) : 0;
    const uint64_t currentCadSampleNanoseconds =
	reusableCadSampleNanoseconds ? reusableCadSampleNanoseconds :
	structuralSampleNanoseconds;
    const BObolLodGenerationWorkStatus generationWork =
	this->d->lodService ?
	    this->d->lodService->generationWorkStatus(
		this->d->lodActiveGeneration) :
	    BObolLodGenerationWorkStatus();
    const size_t activeTasks = generationWork.activeTasks;
    const size_t queuedResults = generationWork.queuedResults;
    size_t activePayloads = 0;
    size_t satisfiedPayloads = 0;
    size_t memoryLimitedPayloads = 0;
    if (viewLodState)
	viewLodState->convergencePayloadCounts(activePayloads,
	    satisfiedPayloads, memoryLimitedPayloads);
    const size_t progressivePayloads = viewLodState ?
	viewLodState->cadProgressivePayloadCount() : 0;

    size_t presentedSubpixelOccurrences = 0;
    size_t presentedStructuralBoxes = 0;
    const bool exactOccurrenceCoverage = viewLodState &&
	viewLodState->lastCadPresentationOccurrenceCoverage(
	    presentedSubpixelOccurrences, presentedStructuralBoxes);
    const size_t terminalOccurrenceFailures = viewLodState ?
	viewLodState->cadOccurrenceTerminalFailureCount() : 0;

    const bool externalProducersSettled =
	this->d->lodAvailabilityLedger.providerPendingCount() == 0;
    const bool terminalAllocationPopulationSettled =
	BObolLodAvailabilityScheduler::allocationPopulationSettled(
	    externalProducersSettled,
	    !generationWork.hasResultWork(),
	    generationWork.queuedResults == 0 &&
		!this->d->lodPresentationTransaction.publicationPending(),
	    this->d->lodAvailabilityLedger.residentGrowthPending(),
	    this->d->lodAvailabilityLedger.residencyDrainActive());

    /* Selective structural repair intentionally does not replay the complete
     * source census.  Once its exact, quiet framebuffer contains one useful
     * presentation (mesh, subpixel representative, or explicit terminal
     * failure) for every occurrence in the saved census, publish the stronger
     * coverage proof.  This enables resident suffix prefetch and the retained
     * allocator without manufacturing another source traversal. */
    const size_t usefulWithSubpixels = presentedSubpixelOccurrences >
	SIZE_MAX - activePayloads ? SIZE_MAX :
	activePayloads + presentedSubpixelOccurrences;
    const size_t usefulPresentationCount = terminalOccurrenceFailures >
	SIZE_MAX - usefulWithSubpixels ? SIZE_MAX :
	usefulWithSubpixels + terminalOccurrenceFailures;
    const bool rendererCoverageProofReady = exactOccurrenceCoverage &&
	presentedStructuralBoxes <= terminalOccurrenceFailures &&
	externalProducersSettled &&
	!this->d->lodPresentationTransaction.barrierPending() &&
	!generationWork.hasResultWork();
    if (rendererCoverageProofReady)
	(void)this->d->lodCoveragePolicy.confirmPresentedCoverage(
	    usefulPresentationCount);

    /* Initial structural coverage and terminal presentation coverage are
     * deliberately different proofs.  The former gets a complete model on
     * screen quickly; the latter permits only meshes, camera-valid subpixel
     * points, or an explicit provider failure.  A bounded source scan can
     * finish its box-first pass and later exhaust a refinement window without
     * visiting every remaining box.  If an exact quiet frame observes that
     * state, resume a normal (not structural-only) current-view pass from the
     * retained population.  No source data or PoP prefix is discarded.
     *
     * This is also the resize recovery edge: a resize may change which boxes
     * are physically subpixel while preserving the view/source epochs.  The
     * completed framebuffer is the authoritative classification, so it must
     * be able to re-arm admission without waiting for another mouse event. */
    const bool unresolvedStructuralPresentation =
	exactOccurrenceCoverage &&
	presentedStructuralBoxes > terminalOccurrenceFailures;
    /* Point calibration and structural coverage share this stable-frame
     * reducer, but neither is a prerequisite for the other.  In particular,
     * the completed-pass policy gives an exact structural frontier priority
     * even when no point phase is active.  Returning on point eligibility here
     * made that legal owner have no enabled successor; whether one or two final
     * boxes disappeared then depended on worker/frame timing. */
    if (!pointReducerMayAdvance && !unresolvedStructuralPresentation)
	return;
    /* The renderer has already projected every structural fallback in order
     * to draw this frame.  Reuse its exact cumulative size distribution to
     * bound first-mesh provider work before a cold/warm scene loads thousands
     * of tiny meshes which its eventual point presentation will not submit.
     * Obol owns view classification; libBObol owns this admission decision. */
    BObolViewLodState::CadStructuralProjectionHistogram structuralProjection;
    const bool exactStructuralProjection = viewLodState &&
	viewLodState->lastCadStructuralProjectionHistogram(
	    structuralProjection);
    const size_t sceneBudget = this->d->lodAdmissionEvidence.capacity().currentBudget();
    const size_t maximumFirstWaveOccurrences =
	BObolLodAdmissionPlanner::structuralFirstWaveOccurrenceLimit(
	    sceneBudget);
    const std::vector<SoBRLDatabaseSource *> structuralSources =
	controller_render_database_source_roots(this);
    const bool structuralPopulationSettled =
	controller_lod_structural_population_settled(
	    structuralSources, externalProducersSettled);
    const bool meshFirstSceneSafe =
	controller_lod_mesh_first_scene_safe(structuralSources);
    const bool haveStructuralProjectionPopulation =
	exactStructuralProjection &&
	structuralProjection.visibleCount > terminalOccurrenceFailures;
    const bool pointAggregationOwnsStructuralFrontier =
	!meshFirstSceneSafe &&
	BObolLodAdmissionPlanner::pointAggregationApplicable(
	    exactStructuralProjection ? structuralProjection.visibleCount : 0) &&
	this->d->structuralPointAggregationRequired(
	    maximumFirstWaveOccurrences) &&
	maximumFirstWaveOccurrences != SIZE_MAX;

    /* A framebuffer histogram is exact for the occurrences installed when
     * that frame began, but it is not a whole-scene population proof while a
     * provider is still appending leaves.  Reseeding from each partial
     * population restarts the source cursor and turns parallel discovery into
     * a serial threshold/frame staircase.  The structural proxies already
     * provide immediate useful coverage during discovery; seed the first
     * mesh wave once, from the settled inventory which it is meant to bound. */
    if (haveStructuralProjectionPopulation &&
	structuralPopulationSettled &&
	!this->d->lodInteractionSession.active() &&
	pointAggregationOwnsStructuralFrontier) {
	const BObolLodAdmissionPlan seedPlan =
	    BObolLodAdmissionPlanner::planPointStructuralDistribution(
		this->d->lodAdmissionEvidence, this->d->lodAdmissionCursor,
		this->d->lodPresentationPointProxyPixelThreshold,
		structuralProjection.cumulativeCount,
		structuralProjection.visibleCount,
		maximumFirstWaveOccurrences);
	this->d->commitAdmissionPlan(seedPlan);
	const BObolLodPointProxyEvidence::Decision &seed =
	    seedPlan.pointProxyDecision;
	if (seed.changed) {
	    if (controller_lod_trace_enabled("BOBOL_LOD_TRACE_POINT",
		    this->d->lodViewRevision.value()))
		bu_log("BObol LoD structural point seed stable=%.3f "
		       "discovery=%.3f next=%.3f visible=%zu limit=%zu\n",
		       this->d->lodPresentationPointProxyPixelThreshold,
		       this->d->lodDiscoveryPointProxyPixelThreshold,
		       seed.threshold, structuralProjection.visibleCount,
		       maximumFirstWaveOccurrences);
	    const float oldEffectivePointThreshold = std::max(
		this->d->lodPresentationPointProxyPixelThreshold,
		this->d->lodDiscoveryPointProxyPixelThreshold);
	    this->d->publishCadPointProxyThresholds(
		seed.threshold, BObolViewController::Impl::
		    POINT_PROXY_PIXEL_THRESHOLD_MINIMUM);
	    const float newEffectivePointThreshold = seed.threshold;
	    const bool classifierChanged = std::fabs(
		newEffectivePointThreshold - oldEffectivePointThreshold) >
		1.0e-6f;
	    /* The old cursor was admitted against a different point/mesh split.
	     * Keep resident results, but restart planning from the new exact
	     * presentation after its bounded classifier frame completes. */
	    this->d->rewindLodSubmissionCursor();
	    this->d->lodSubmissionDelta.reset();
	    this->d->advanceAdmissionRevision(
	        BObolLodAdmissionRevisionDomain::CAPACITY);
	    /* This frame classifies which structural occurrences may enter the
	     * first mesh wave.  It is an admission barrier, not a stable timing
	     * calibration: the scene owns no mesh population to time yet.  Once
	     * completeRenderTiming() consumes the exact classifier frame,
     * advanceStableLodReducerIfReady() routes its remaining box frontier
	     * into the importance-ordered repair pass. */
	    this->d->lodPointQualityPhase.completeCalibration();
	    if (classifierChanged) {
		this->requestStructuralPointAdmissionFrame(
		    "lod-structural-distribution-seed");
		return;
	    }
	    /* Discovery already presented this effective threshold.  Moving it
	     * into the stable-policy bracket is an ownership transfer, not a
	     * framebuffer mutation; fall through and admit the exact structural
	     * frontier without spending or waiting for a duplicate frame. */
	}
    }
    if (structuralPopulationSettled &&
	this->d->lodDiscoveryPointProxyPixelThreshold > 1.01f) {
	const float oldEffective = std::max(
	    this->d->lodPresentationPointProxyPixelThreshold,
	    this->d->lodDiscoveryPointProxyPixelThreshold);
	this->d->publishCadDiscoveryPointProxyThreshold(
	    BObolViewController::Impl::POINT_PROXY_PIXEL_THRESHOLD_MINIMUM);
	const float newEffective =
	    this->d->lodPresentationPointProxyPixelThreshold;
	if (newEffective + 1.0e-6f < oldEffective) {
	    if (controller_lod_trace_enabled("BOBOL_LOD_TRACE_POINT",
		    this->d->lodViewRevision.value()))
		bu_log("BObol LoD discovery point release old=%.3f new=%.3f\n",
		       oldEffective, newEffective);
	    this->requestStructuralPointAdmissionFrame(
		"lod-discovery-point-release");
	    return;
	}
    }

    /* Structural repair owns an exact fallback frontier once point
     * aggregation has no useful successor.  This is true at the maximum
     * threshold, when every remaining proxy projects above that threshold, or
     * when the complete occurrence population already fits the scene
     * allowance and therefore should not be aggregated in the first place. */
    const bool maximumPointAggregation =
	BObolLodAdmissionPlanner::pointAtMaximumPixelThreshold(
	    this->d->lodPresentationPointProxyPixelThreshold);
    const size_t unresolvedStructuralCount =
	presentedStructuralBoxes > terminalOccurrenceFailures ?
	    presentedStructuralBoxes - terminalOccurrenceFailures : 0;
    const size_t unaggregatableStructuralCount = exactStructuralProjection ?
	BObolLodAdmissionPlanner::unaggregatableStructuralCount(
	    structuralProjection.cumulativeCount,
	    structuralProjection.visibleCount) : 0;
    /* Once first-wave seeding has already reduced the unresolved structural
     * frontier within maximumFirstWaveOccurrences and no completed capacity
     * search has proven that bounded tail unaffordable, let structural repair
     * admit those meshes instead of ratcheting the point threshold up to 64 px
     * and poisoning unsafeThreshold before any mesh is loaded. */
    const bool structuralFrontierExceedsFirstWave =
	maximumFirstWaveOccurrences != SIZE_MAX &&
	(unresolvedStructuralCount > maximumFirstWaveOccurrences ||
	 this->d->lodAdmissionEvidence.capacity().stableBudgetLimited());
    bool pointPolicyExhausted = BObolLodAdmissionPlanner::
	pointPolicyExhaustedForStructuralFrontier(
	    maximumPointAggregation,
	    pointAggregationOwnsStructuralFrontier &&
		structuralFrontierExceedsFirstWave,
	    exactStructuralProjection, unresolvedStructuralCount,
	    unaggregatableStructuralCount);
    /* A retained-refinement observation is intentionally absent from these
     * readiness gates.  It is produced by planning against the incomplete
     * mesh population and is consumed when the exact structural owner starts
     * below.  Letting that subordinate observation block repair creates the
     * cycle structural -> allocation -> structural without changing a cut. */
    const bool structuralSuccessorBaseReady =
	unresolvedStructuralPresentation && exactStructuralProjection &&
	this->d->lodAutoSubmit && this->d->lodService &&
	!this->d->lodInteractionSession.active() &&
	this->d->lodCoveragePolicy.hasCompleteVisibleCount() &&
	!this->d->lodSubmissionPass.active() &&
	!this->d->lodPresentationTransaction.barrierPending() &&
	!this->d->lodPointQualityPhase.triangleRecoveryPending() &&
	BObolLodAvailabilityScheduler::structuralRepairMayOwn(
	    this->d->lodAvailabilityLedger.residentGrowthPending(),
	    this->d->lodAvailabilityLedger.residencyDrainActive()) &&
	structuralPopulationSettled &&
	!generationWork.hasResultWork();
    const bool pointCalibrationBlocksStructuralRepair =
	this->d->lodPointQualityPhase.presentationPending() &&
	!pointPolicyExhausted;
    const bool budgetCalibrationBlocksStructuralRepair =
	this->d->lodAdmissionEvidence.capacity().capacityTransactionPending() &&
	!pointPolicyExhausted;

    /* The first-wave histogram bounds provider admission, but a completed
     * capacity search may prove that even that bounded tail does not fit.
     * With no producer, calibration, or frame owner left, advance the point
     * bracket from the exact unresolved frontier.  Previously this state had
     * no enabled transition: convergence remained below 100 percent with
     * thousands of boxes while every worker and control obligation was idle. */
    const bool pointSuccessorOwnerPending =
	pointCalibrationBlocksStructuralRepair ||
	budgetCalibrationBlocksStructuralRepair;
    if (structuralSuccessorBaseReady &&
	BObolLodAdmissionPlanner::
	    pointSuccessorRequiredForStructuralFrontier(
		exactStructuralProjection, unresolvedStructuralCount,
		pointPolicyExhausted, pointSuccessorOwnerPending)) {
	const BObolLodAdmissionPlan pointPlan =
	    BObolLodAdmissionPlanner::planPointStructuralCoverageBlocked(
		this->d->lodAdmissionEvidence, this->d->lodAdmissionCursor,
		this->d->lodPresentationPointProxyPixelThreshold,
		unresolvedStructuralCount);
	this->d->commitAdmissionPlan(pointPlan);
	const BObolLodPointProxyEvidence::Decision &pointSuccessor =
	    pointPlan.pointProxyDecision;
	if (pointSuccessor.changed) {
	    if (controller_lod_trace_enabled("BOBOL_LOD_TRACE_POINT",
		    this->d->lodViewRevision.value()))
		bu_log("BObol LoD structural point successor current=%.3f "
		       "next=%.3f unresolved=%zu\n",
		       this->d->lodPresentationPointProxyPixelThreshold,
		       pointSuccessor.threshold, unresolvedStructuralCount);
	    this->d->publishCadPointProxyThreshold(pointSuccessor.threshold);
	    /* This threshold still classifies a structural-only population.  It
	     * must complete the admission-frame contract before source loading can
	     * use the new point/mesh split, but it cannot produce a stable mesh
	     * timing sample because no mesh has been admitted yet.  Assigning it to
	     * lodPointQualityPhase pauses the loader while waiting for evidence the
	     * paused loader alone can create. */
	    this->requestStructuralPointAdmissionFrame(
		"lod-structural-frontier-point-successor");
	    return;
	}
	/* A saturated point bracket has no further aggregation transition.  The
	 * same exact frontier now belongs to bounded structural repair. */
	pointPolicyExhausted = true;
    }
    const bool structuralRepairReady = structuralSuccessorBaseReady &&
	pointPolicyExhausted &&
	!budgetCalibrationBlocksStructuralRepair &&
	!pointCalibrationBlocksStructuralRepair;
    if (unresolvedStructuralPresentation && pointPolicyExhausted &&
	!structuralRepairReady) {
	SbString diagnostic;
	diagnostic.sprintf("structural repair waiting "
	    "(coverage=%d submit=%d budget=%d frame=%d retained=%d "
	    "producer=%d)",
	    this->d->lodCoveragePolicy.coverageComplete() ? 1 : 0,
	    this->d->lodSubmissionPass.active() ? 1 : 0,
	    this->d->lodAdmissionEvidence.capacity().capacityTransactionPending() ? 1 : 0,
	    this->d->lodPresentationTransaction.barrierPending() ? 1 : 0,
	    this->d->lodRetainedPass.refinementPending() ? 1 : 0,
	    externalProducersSettled ? 0 : 1);
	if (this->d->lastLodDiagnostics.getLength() > 0)
	    this->d->lastLodDiagnostics += "\n";
	this->d->lastLodDiagnostics += diagnostic;
    }
    /* A presentation handoff cannot reconcile its renderer-wide ceiling while
     * visible structural boxes are absent from the retained occurrence
     * population.  Structural repair therefore precedes, rather than waits
     * for, handoff completion.  The existing ceiling remains installed while
     * the closed repair transaction runs, so continuity and its hard frame
     * deadline are preserved.  Making both phases wait on each other forced a
     * warm 150k view to admit the residual boxes through one ordinary provider
     * wave at a time before either phase could finish. */
    if (getenv("BOBOL_LOD_TRACE_STRUCTURAL_REPAIR") &&
	(exactOccurrenceCoverage || presentedStructuralBoxes))
	bu_log("BObol LoD structural repair unresolved=%d ready=%d "
	       "exact=%d boxes=%zu failures=%zu interactive=%d gesture=%d "
	       "coverage=%d submit=%d rescan=%d refinement_frame=%d "
	       "retained=%d handoff=%d point=%d point_exhausted=%d "
	       "recovery=%d results=%d "
	       "active_tasks=%zu queued_results=%zu\n",
	       unresolvedStructuralPresentation ? 1 : 0,
	       structuralRepairReady ? 1 : 0,
	       exactOccurrenceCoverage ? 1 : 0,
	       presentedStructuralBoxes, terminalOccurrenceFailures,
	       this->d->lodInteractionSession.active() ? 1 : 0,
	       this->d->lodInteractionSession.gestureActive() ? 1 : 0,
	       this->d->lodCoveragePolicy.coverageComplete() ? 1 : 0,
	       this->d->lodSubmissionPass.active() ? 1 : 0,
	       this->d->lodAdmissionEvidence.capacity().capacityTransactionPending() ? 1 : 0,
	       this->d->lodPresentationTransaction.barrierPending() ? 1 : 0,
	       this->d->lodRetainedPass.refinementPending() ? 1 : 0,
	       this->d->lodPresentationPolicy.handoffPending() ? 1 : 0,
	       this->d->lodPointQualityPhase.presentationPending() ? 1 : 0,
	       pointPolicyExhausted ? 1 : 0,
	       this->d->lodPointQualityPhase.triangleRecoveryPending() ? 1 : 0,
	       queuedResults > 0 ? 1 : 0, activeTasks, queuedResults);

    /* Once point aggregation has no useful successor, every remaining
     * uncollapsed box is a structural coverage obligation.  Transfer the
     * immediately preceding exact frame's hard-deadline headroom into one
     * structural admission transaction.  The policy rejects an unchanged
     * population after that attempt, preventing the preferred quiet budget
     * from replaying the same sparse frontier indefinitely. */
    size_t structuralPresentedCost = 0;
    const bool structuralPresentationFrameExact =
	exactOccurrenceCoverage && viewLodState &&
	viewLodState->lastCadPresentationFrameExact();
    const bool structuralRenderCostObserved = viewLodState &&
	viewLodState->lastCadPresentedRenderCost(structuralPresentedCost);
    const uint64_t structuralCadSampleNanoseconds =
	structuralRenderCostObserved ?
	    this->d->lodFrameBudget.
		cadPresentationNanosecondsAt(
		    this->d->lodPresentationPointProxyPixelThreshold,
		    structuralPresentedCost) : 0;
    const uint64_t structuralFallbackSampleNanoseconds =
	structuralRenderCostObserved ?
	    this->d->lodFrameBudget.
		structuralPresentationNanosecondsAt(
		    this->d->lodPresentationPointProxyPixelThreshold,
		    structuralPresentedCost) : 0;
    const uint64_t pairedStructuralSampleNanoseconds =
	structuralCadSampleNanoseconds ? structuralCadSampleNanoseconds :
	structuralFallbackSampleNanoseconds;
    const uint64_t structuralRepairDeadline =
	BObolLodAdmissionPlanner::structuralRepairPresentationDeadline(
	    meshFirstSceneSafe,
	    this->d->stablePresentationFrameDeadlineNanoseconds,
	    this->d->prominentQualityPresentationDeadline(),
	    controller_structural_repair_deadline_multiplier);
    const bool exactStructuralCapacityFrame =
	BObolLodAdmissionPlanner::structuralCapacityFrameApplicable(
	    structuralPresentationFrameExact,
	    structuralRenderCostObserved,
	    pairedStructuralSampleNanoseconds, structuralRepairDeadline);
    if (getenv("BOBOL_LOD_TRACE_STRUCTURAL_REPAIR") &&
	unresolvedStructuralPresentation)
	bu_log("BObol LoD structural frame exact=%d cost_observed=%d "
	       "cost=%zu render_ms=%.3f deadline_ms=%.3f applicable=%d\n",
	       structuralPresentationFrameExact ? 1 : 0,
	       structuralRenderCostObserved ? 1 : 0,
	       structuralPresentedCost,
	       pairedStructuralSampleNanoseconds / 1000000.0,
	       structuralRepairDeadline / 1000000.0,
	       exactStructuralCapacityFrame ? 1 : 0);
    size_t structuralCertifiedBudget = 0;
    if (exactStructuralCapacityFrame) {
	/* Structural placeholders are a time-to-first-image mechanism, never a
	 * stable-view representation.  A compact, fully profiled scene receives
	 * the existing one-shot prominent-quality allowance; an unbounded scene
	 * keeps the shorter finite-census allowance.  Admission and presentation
	 * consume the same deadline selected above. */
	const size_t presentationLimit =
	    BObolLodQualityPolicy::staticPresentationRenderCostLimit(
		structuralPresentedCost,
		pairedStructuralSampleNanoseconds,
		structuralRepairDeadline);
	const size_t additionalCapacity =
	    presentationLimit > structuralPresentedCost ?
		presentationLimit - structuralPresentedCost : 0;
	structuralCertifiedBudget =
	    additionalCapacity > SIZE_MAX - activePopulationCost ? SIZE_MAX :
		activePopulationCost + additionalCapacity;
	structuralCertifiedBudget = std::max(
	    structuralCertifiedBudget,
	    this->d->lodAdmissionEvidence.capacity().currentBudget());
    }
    /* The renderer's projection revision also changes when source metadata is
     * patched without changing the visible fallback population.  It is
     * therefore not a legal retry identity: keying admission to that revision
     * let a no-op source pass re-arm itself before the pending framebuffer was
     * presented.  Key admission to the occurrence frontier. While source
     * preparation is live, omit boxes that cannot yet submit mesh work so new
     * requests can advance the frontier without changing the projected boxes.
     * This same plan is transferred to submission below, so collection and
     * admission cannot disagree about which boxes the transaction owns. */
    ControllerStructuralSelection structuralRepairSelection;
    if (structuralRepairReady)
	structuralRepairSelection = controller_select_structural_occurrences(
	    this, viewLodState,
	    externalProducersSettled ?
		ControllerStructuralSelectionMode::UNCOLLAPSED :
		ControllerStructuralSelectionMode::READY_UNCOLLAPSED);
    const bool exactStructuralFrontier =
	structuralRepairSelection.exact &&
	structuralRepairSelection.totalOccurrenceCount ==
	    presentedStructuralBoxes &&
	structuralRepairSelection.totalOccurrenceCount > 0;
    if (structuralRepairReady && !externalProducersSettled &&
	(!exactStructuralFrontier || !structuralRepairSelection.plannedOccurrenceCount)) {
	(void)this->d->lodCoveragePolicy.parkDemandCensusForProvider();
	this->d->retireRetainedRefinementObservation();
	return;
    }
    const size_t structuralRepairCount = externalProducersSettled ?
	unresolvedStructuralCount : structuralRepairSelection.plannedOccurrenceCount;
    const uint64_t structuralFrontierIdentity =
	controller_structural_frontier_identity(
	    structuralProjection, structuralRepairSelection.plans);
    BObolLodStructuralAdmissionEvidence::Decision structuralAdmission;
    bool terminalProxyRepair = false;
    if (structuralRepairReady && exactStructuralCapacityFrame) {
	/* The exact structural repair transaction supersedes any point
	 * calibration or ordinary capacity sample which cannot change this
	 * frontier.  Consume those observations before installing the exclusive
	 * repair owner below. */
	if (this->d->lodPointQualityPhase.presentationPending())
	    this->d->lodPointQualityPhase.completeCalibration();
	this->d->applyAdmissionEvidenceAction(
	    BObolLodAdmissionPlanner::EvidenceAction::INVALIDATE_CAPACITY_MEASUREMENT);
	this->d->lodStructuralRepair.clearCoverageCostReservation();
	BObolLodStructuralAdmissionEvidence::Inputs inputs;
	inputs.viewRevision = this->d->lodViewRevision.value();
	inputs.policyRevision = this->d->lodPolicyRevision.value();
	inputs.frontierIdentity = structuralFrontierIdentity;
	inputs.unresolvedCount = structuralRepairCount;
	inputs.activeCost = activePopulationCost;
	inputs.currentBudget = this->d->lodAdmissionEvidence.capacity().currentBudget();
	inputs.certifiedBudget = structuralCertifiedBudget;
	inputs.exactProjection = exactStructuralProjection;
	inputs.pointPolicyExhausted = pointPolicyExhausted;
	const BObolLodAdmissionPlan structuralPlan =
	    BObolLodAdmissionPlanner::planStructural(
		this->d->lodAdmissionEvidence, this->d->lodAdmissionCursor, inputs);
	this->d->commitAdmissionPlan(structuralPlan);
	structuralAdmission = structuralPlan.structuralDecision;
	if (structuralAdmission.ownsFrontier) {
	    size_t admittedBudget = 0;
	    if (structuralAdmission.requestAdmission)
		admittedBudget = this->d->requestCoverageCompletion(
		    activePopulationCost, structuralAdmission.budget);
	    const size_t provisionalReservation =
		BObolLodAdmissionPlanner::structuralPerOccurrenceReservation(
		    admittedBudget, activePopulationCost,
		    structuralRepairCount);
	    if (getenv("BOBOL_LOD_TRACE_STRUCTURAL_BUDGET"))
		bu_log("BObol LoD structural capacity boxes=%zu "
		       "unaggregatable=%zu active=%zu current=%zu "
		       "certified=%zu admitted=%zu reservation=%zu "
		       "duplicate=%d limited=%d\n",
		       unresolvedStructuralCount,
		       unaggregatableStructuralCount, activePopulationCost,
		       inputs.currentBudget, structuralCertifiedBudget,
		       admittedBudget,
		       provisionalReservation,
		       structuralAdmission.duplicateRejected ? 1 : 0,
		       structuralAdmission.capacityLimited ? 1 : 0);
	    if (!structuralAdmission.requestAdmission || !admittedBudget ||
		!provisionalReservation) {
		if (this->d->lastLodDiagnostics.getLength() > 0)
		    this->d->lastLodDiagnostics += "\n";
		this->d->lastLodDiagnostics += "structural-admission: ";
		this->d->lastLodDiagnostics +=
		    structuralAdmission.duplicateRejected ?
			"scene LoD rejected an unchanged structural admission frontier" :
			"scene LoD structural coverage reached static-frame capacity";
		/* This exact, unchanged frontier has exhausted both point
		 * aggregation and mesh admission.  It still needs a legal terminal
		 * representation: convert the selected temporary AABBs to persistent
		 * OBBs in one bounded owner-thread pass.  An inexact selection cannot
		 * safely publish an occurrence-scoped constraint. */
		if (!exactStructuralFrontier)
		    return;
		/* A certified compact population is sufficient to spend a bounded
		 * mesh-repair allowance, but it cannot prove that a still-live
		 * provider will never publish a richer representation.  Keep the
		 * temporary structural image and wait for that provider edge instead
		 * of converting it into a terminal proxy prematurely. */
		if (!externalProducersSettled) {
		    (void)this->d->lodCoveragePolicy.
			parkDemandCensusForProvider();
		    this->d->retireRetainedRefinementObservation();
		    return;
		}
		terminalProxyRepair = true;
	    }
	}
    }
    if (structuralRepairReady) {
	/* The exact structural frontier is the higher-priority successor.  A
	 * richer-cut observation produced while discovering that frontier cannot
	 * survive into the closed repair transaction: it describes an incomplete
	 * occurrence population and otherwise re-arms ordinary allocation before
	 * repair can replace the boxes. */
	this->d->retireRetainedRefinementObservation();
	this->d->rewindLodSubmissionCursor();
	/* The completed framebuffer already performed the exact camera/frustum
	 * classification.  Route only its visible, uncollapsed structural
	 * occurrences back to the source loader.  A full compact scan here loads
	 * thousands of meshes whose subpixel point representations already satisfy
	 * the view and can turn a 293-box repair into 47k unnecessary payloads.
	 * Fall back to the complete scan if any retained identity cannot be mapped;
	 * incomplete selective repair would violate the no-box terminal contract. */
	if (exactStructuralFrontier)
	    this->d->lodSubmissionDelta.replaceSelectivePlans(
		std::move(structuralRepairSelection.plans));
	else
	    this->d->lodSubmissionDelta.reset();
	if (getenv("BOBOL_LOD_TRACE_STRUCTURAL_REPAIR"))
	bu_log("BObol LoD structural repair frontier boxes=%zu "
	       "mapped=%zu planned=%zu exact=%d sources=%zu\n",
	       presentedStructuralBoxes,
	       structuralRepairSelection.totalOccurrenceCount,
	       structuralRepairSelection.plannedOccurrenceCount,
	       exactStructuralFrontier ? 1 : 0,
	       this->d->lodSubmissionDelta.planCount());
	this->d->lodSubmissionIntent.configure(true, false);
	if (terminalProxyRepair)
	    this->d->lodStructuralRepair.beginTerminalProxy(
		structuralRepairCount);
	else
	    this->d->lodStructuralRepair.begin(structuralRepairCount);
	/* This accumulator belongs to the newly closed repair transaction.  A
	 * prior coverage/demand pass may have exhausted its budget while the
	 * renderer was still classifying boxes; carrying that debt into this exact
	 * frontier spuriously re-entered point aggregation after every box had
	 * already been replaced. */
	this->d->lodRetainedPass.clearMissingMeshBudgetBlocked();
	this->d->lodSubmissionPass.beginFresh();
	this->d->lodRetainedPass.clearAdmittedWork();
	if (!terminalProxyRepair)
	    this->d->applyAdmissionEvidenceAction(
		BObolLodAdmissionPlanner::EvidenceAction::CLEAR_CAPACITY_LIMIT);
	this->d->advanceAdmissionRevision(
	    BObolLodAdmissionRevisionDomain::CAPACITY);
	this->markProgressiveWorkPending();
	this->requestLodCapacityRender("lod-structural-presentation-repair");
	return;
    }

    /* A complete one-pixel image is the first stable result.  When that exact
     * retained population uses less than one quarter of both the measured
     * scene allowance and resident-memory allowance, continue once to the
     * next subpixel tier.  This is intentionally distinct from the
     * budget-debt retry below: every current request is satisfied, so there is
     * no blocked occurrence capable of arming that mechanism.
     *
     * Honor an explicit LoD scale setting as the user's quality decision.
     * The automatic tier is only the default-scale policy; a scale above one
     * already requests subpixel data, while a scale below one deliberately
     * trades fidelity for capacity. */
    struct bvs_lod_policy viewPolicy;
    bvs_lod_policy_init(&viewPolicy);
    this->d->viewAttachment->getLodPolicy(&viewPolicy);
    const bool defaultQualityScale = std::isfinite(viewPolicy.scale) &&
	std::fabs(viewPolicy.scale - 1.0) <= 1.0e-6;
    bool residentMemoryHeadroom = false;
    if (this->d->lodService) {
	const BObolLodResidentCapacityStatus capacity =
	    this->d->lodService->residentCapacityStatus();
	residentMemoryHeadroom = capacity.fitsWithinLimitFraction(
	    controller_quiet_resident_headroom_divisor);
    }
    const bool quietTerminalBoundaryContext = this->d->lodAutoSubmit &&
	this->d->lodService && !this->d->lodInteractionSession.active() &&
	!this->d->lodInteractionSession.gestureActive() && defaultQualityScale &&
	!this->d->lodForcedCut &&
	this->d->lodCoveragePolicy.coverageComplete() &&
	activePayloads > 0 &&
	!this->d->lodViewDemandPolicy.demandRefreshActive() &&
	!this->d->lodSubmissionPass.active() &&
	!this->d->lodAdmissionEvidence.capacity().capacityTransactionPending() &&
	!this->d->lodPresentationTransaction.barrierPending() &&
	!this->d->lodRetainedPass.refinementPending() &&
	!this->d->lodPresentationPolicy.handoffPending() &&
	!this->d->lodPointQualityPhase.pending() &&
	terminalAllocationPopulationSettled;
    const bool stableTerminalContext = quietTerminalBoundaryContext &&
	memoryLimitedPayloads == 0;
    const bool stableSubpixelContext = stableTerminalContext &&
	activePayloads == satisfiedPayloads &&
	this->d->lodInteractiveProgressiveCeiling < 0;

    const auto schedulePointStructuralPreload =
	[this](ControllerStructuralSelection &&selection,
	    const char *renderReason) {
	    this->d->rewindLodSubmissionCursor();
	    this->d->lodSubmissionDelta.replaceSelectivePlans(
		std::move(selection.plans));
	    this->d->lodSubmissionIntent.configure(true, false);
	    this->d->lodRetainedPass.clearMissingMeshBudgetBlocked();
	    this->d->lodSubmissionPass.beginFresh();
	    this->d->lodRetainedPass.clearAdmittedWork();
	    this->markProgressiveWorkPending();
	    this->requestLodCapacityRender(renderReason);
	};

    /* Point relaxation is a two-phase presentation transaction.  The sparse
     * admission pass first replaces every structural occurrence which the
     * candidate threshold could reveal, while the renderer keeps drawing the
     * preceding coherent point image.  Only an exact post-publication frame
     * may commit the candidate threshold. */
    if (this->d->lodStructuralRepair.pointRelaxationPending() &&
	!this->d->lodStructuralRepair.active()) {
	const bool pointRelaxationFinalizeReady = this->d->lodAutoSubmit &&
	    this->d->lodService &&
	    !this->d->lodInteractionSession.active() &&
	    !this->d->lodInteractionSession.gestureActive() &&
	    this->d->lodCoveragePolicy.coverageComplete() &&
	    !this->d->lodSubmissionPass.active() &&
	    !this->d->lodPresentationTransaction.barrierPending() &&
	    !this->d->lodRetainedPass.refinementPending() &&
	    !this->d->lodPresentationPolicy.handoffPending() &&
	    externalProducersSettled &&
	    !generationWork.hasResultWork();
	if (this->d->lodStructuralRepair.
		pointRelaxationPresentationPending() ||
	    !pointRelaxationFinalizeReady || !exactOccurrenceCoverage ||
	    !exactCompletedFrame)
	    return;

	const float relaxationTarget =
	    this->d->lodStructuralRepair.pointRelaxationTarget();
	ControllerStructuralSelection remaining =
	    controller_select_structural_occurrences(
		this, viewLodState,
		ControllerStructuralSelectionMode::ABOVE_PIXEL_THRESHOLD,
		relaxationTarget, maximumFirstWaveOccurrences);
	if (remaining.exact && remaining.totalOccurrenceCount == 0) {
	    this->d->lodStructuralRepair.reset();
	    this->d->publishCadPointProxyThreshold(relaxationTarget);
	    /* The candidate was private during preload.  Committing its point/mesh
	     * split is the semantic capacity edge: invalidate the old threshold's
	     * terminal certificate exactly here, after structural safety is proven,
	     * rather than while the preceding coherent image is still active. */
	    this->d->applyAdmissionEvidenceAction(
		BObolLodAdmissionPlanner::EvidenceAction::
		    INVALIDATE_CAPACITY_MEASUREMENT);
	    this->d->applyAdmissionEvidenceAction(
		BObolLodAdmissionPlanner::EvidenceAction::
		    CANCEL_HEADROOM_RETRY);
	    this->d->advanceAdmissionRevision(
		BObolLodAdmissionRevisionDomain::CAPACITY);
	    this->d->lodPointQualityPhase.requestStaticCalibration();
	    this->requestLodCapacityRender("lod-point-prefetch-handoff");
	    return;
	}
	const size_t precedingRemainingRank = this->d->lodStructuralRepair.
	    pointRelaxationRemainingRank();
	const bool retryAdmission = remaining.exact &&
	    this->d->lodStructuralRepair.retryPointRelaxationAdmission(
		remaining.plannedOccurrenceCount,
		remaining.totalOccurrenceCount);
	if (controller_lod_trace_enabled("BOBOL_LOD_TRACE_POINT",
		this->d->lodViewRevision.value()))
	    bu_log("BObol LoD point preload finalize threshold=%.3f "
		   "preceding_rank=%zu remaining=%zu batch=%zu "
		   "exact=%d retry=%d\n",
		   relaxationTarget, precedingRemainingRank,
		   remaining.totalOccurrenceCount,
		   remaining.plannedOccurrenceCount,
		   remaining.exact ? 1 : 0,
		   retryAdmission ? 1 : 0);
	if (retryAdmission) {
	    schedulePointStructuralPreload(std::move(remaining),
		"lod-point-structural-prefetch-retry");
	    return;
	}

	/* Missing identity routing or a provider which could not replace its
	 * selected structural record makes the finer cut unsafe.  Preserve the
	 * current complete image and record a terminal capacity witness instead
	 * of exposing boxes or retrying an unchanged frontier indefinitely. */
	const BObolLodAdmissionPlan structuralLimitPlan =
	    BObolLodAdmissionPlanner::settlePointAtStructuralLimit(
		this->d->lodAdmissionEvidence, this->d->lodAdmissionCursor,
		BObolLodPointCalibrationGoal::STATIC,
		this->d->lodPresentationPointProxyPixelThreshold);
	this->d->commitAdmissionPlan(structuralLimitPlan);
	this->d->lodStructuralRepair.reset();
	if (this->d->lastLodDiagnostics.getLength() > 0)
	    this->d->lastLodDiagnostics += "\n";
	this->d->lastLodDiagnostics += remaining.exact ?
	    "point relaxation retained its preceding cut because selected "
	    "structural geometry was unavailable" :
	    "point relaxation retained its preceding cut because structural "
	    "occurrence identity routing was incomplete";
	return;
    }

    /* Structural repair may consume the classifier frame which originally
     * carried a coarse point threshold, leaving a box-free presentation with
     * no quality-phase owner.  Whether cache hits or worker publication happen
     * to supply another frame must not decide final fidelity.  Require one
     * reusable sample of the exact coarse threshold; the point policy records
     * the settled witness and either selects a finer cut or proves this one is
     * terminal for the measured cadence. */
    const bool terminalPointWitnessRequired = exactCompletedFrame &&
	exactOccurrenceCoverage && presentedStructuralBoxes == 0 &&
	terminalOccurrenceFailures == 0 &&
	BObolLodAdmissionPlanner::pointTerminalReplayRequired(
	    this->d->lodAdmissionEvidence,
	    BObolLodPointCalibrationGoal::STATIC,
	    this->d->lodPresentationPointProxyPixelThreshold);

    BObolLodTerminalQualityReducer::Inputs terminalQualityInputs;
    terminalQualityInputs.stableTerminalContext = stableTerminalContext;
    terminalQualityInputs.exactCompletedFrame = exactCompletedFrame;
    terminalQualityInputs.progressiveCeiling =
	this->d->lodInteractiveProgressiveCeiling;
    terminalQualityInputs.progressivePayloadCount = progressivePayloads;
    terminalQualityInputs.staticPhaseActive =
	this->d->lodStaticQualityTrial.inProgress();
    terminalQualityInputs.staticPhaseRejected =
	this->d->lodStaticQualityTrial.capacityRejected();
    const BObolRetainedAllocationResult &terminalAllocation =
	this->d->lodRetainedAllocationCertificate;
    const bool terminalAllocationCurrent =
	this->d->retainedAllocationCertificateCurrent(viewLodState);
    const bool terminalAllocationPresentationRealized =
	this->d->retainedAllocationPresentationRealized(viewLodState);
    terminalQualityInputs.retainedCeilingConstraint =
	this->d->lodStaticQualityTrial.retainsRendererCeilingFor(
	    this->d->admissionRevisionStamp(),
	    this->d->lodInteractiveProgressiveCeiling);
    terminalQualityInputs.retainedAllocationReplacesCeiling =
	terminalAllocationCurrent && terminalAllocationPresentationRealized &&
	terminalAllocation.selectedPresentationCost > 0 &&
	terminalAllocation.selectedPresentationCost <=
	    terminalAllocation.certifiedPresentationBudget;
    terminalQualityInputs.structuralFrontierPending =
	unresolvedStructuralPresentation;
    terminalQualityInputs.pointPresentationRequired =
	terminalPointWitnessRequired;
    const bool terminalConstraintRecorded =
	BObolLodTerminalQualityReducer::allocationConstraintPresented(
	    this->d->lodAdmissionEvidence.capacity().stableBudgetLimited() ||
		this->d->lodStaticQualityTrial.blocksNewTrial(),
	    terminalAllocationCurrent,
	    terminalAllocationPresentationRealized);
    terminalQualityInputs.allocationPlanningRequired =
	BObolLodTerminalQualityReducer::allocationDemandNeedsPlanning(
	    progressivePayloads, terminalAllocationCurrent,
	    terminalAllocationPresentationRealized,
	    activePayloads > satisfiedPayloads,
	    terminalConstraintRecorded);
    terminalQualityInputs.allocationCapacityRequired =
	BObolLodTerminalQualityReducer::allocationDemandNeedsCapacity(
	    progressivePayloads, terminalAllocationCurrent,
	    terminalAllocationPresentationRealized,
	    terminalAllocation.selectedPresentationCost,
	    terminalAllocation.pixelDemandPresentationCost,
	    terminalAllocation.certifiedPresentationBudget,
	    terminalConstraintRecorded);
    const BObolLodTerminalQualityReducer::Decision terminalQualityDecision =
	BObolLodTerminalQualityReducer::reduce(terminalQualityInputs);

    if (terminalQualityDecision.owner ==
	    BObolLodTerminalQualityReducer::Owner::STATIC_QUALITY &&
	this->d->lodInteractiveProgressiveCeiling >= 0) {
	const int activeMaximum = viewLodState ?
	    viewLodState->maximumActiveProgressiveCut() : -1;
	if (activeMaximum >= 0 && activeMaximum <=
		this->d->lodInteractiveProgressiveCeiling) {
	    /* The cumulative resident population has caught the static trial's
	     * renderer guard.  The guard is now inert, but removing it changes the
	     * exact presentation identity and must be followed by one ceiling-free
	     * frame before the trial can commit.  Leaving the PROBING state behind
	     * an equal ceiling allowed waiters to report a performance-limited
	     * terminal view without ever reaching the existing ceiling-free commit
	     * edge below. */
	    this->d->publishCadProgressiveCeiling(-1);
	    this->requestLodCapacityRender(
		"lod-static-overscan-ceiling-release");
	    return;
	}
    }

    if (terminalQualityDecision.owner ==
	    BObolLodTerminalQualityReducer::Owner::STATIC_QUALITY &&
	this->d->lodInteractiveProgressiveCeiling < 0) {
	/* A completed ceiling-free frame is the commit edge for the static
	 * trial.  Reaching this reducer means every producer and presentation
	 * barrier is already quiet.  The former code handled every other reducer
	 * owner but left this one in PROBING, which stranded an unsatisfied
	 * single-mesh allocation with no enabled successor.
	 *
	 * If the active population meets demand, no performance constraint is
	 * needed.  Otherwise the preceding static allocation and this exact frame
	 * jointly prove the terminal cut: keep its resident suffix, record the
	 * current-revision constraint, and let a future view/resource/policy edge
	 * reopen the problem. */
	if (activePayloads <= satisfiedPayloads) {
	    this->d->lodStaticQualityTrial.deactivate();
	} else {
	    BObolLodStaticQualityTrial::Constraint constraint;
	    constraint.reason = BObolLodStaticQualityTrial::ConstraintReason::
		ALLOCATION_SATURATED;
	    constraint.revisionStamp = this->d->admissionRevisionStamp();
	    constraint.committedCeiling = -1;
	    constraint.committedCost = presentedRenderCost;
	    const int activeMaximum = viewLodState ?
		viewLodState->maximumActiveProgressiveCut() : -1;
	    constraint.candidateCeiling = activeMaximum >= 0 ?
		std::min(activeMaximum + 1,
		    BOBOL_MESH_LOD_CUT_COUNT_MAX - 1) : -1;
	    const size_t selectedCost =
		terminalAllocation.selectedPresentationCost;
	    const size_t minimumRicherCost = selectedCost == SIZE_MAX ? SIZE_MAX :
		selectedCost + 1;
	    constraint.candidateCost = std::max(
		terminalAllocation.pixelDemandPresentationCost,
		minimumRicherCost);
	    constraint.allowedCost = std::max(
		terminalAllocation.certifiedPresentationBudget,
		this->d->lodAdmissionEvidence.capacity().currentBudget());
	    if (!this->d->lodStaticQualityTrial.constrainPresented(constraint)) {
		if (this->d->lastLodDiagnostics.getLength() > 0)
		    this->d->lastLodDiagnostics += "\n";
		this->d->lastLodDiagnostics +=
		    "static-quality: could not record the exact terminal allocation constraint";
		return;
	    }
	    if (controller_lod_trace_enabled("BOBOL_LOD_TRACE_HEADROOM",
		    this->d->lodViewRevision.value()))
		bu_log("BObol LoD static allocation settled active=%zu "
		       "satisfied=%zu selected=%zu demand=%zu allowed=%zu\n",
		       activePayloads, satisfiedPayloads, selectedCost,
		       constraint.candidateCost, constraint.allowedCost);
	    return;
	}
    }

    if (quietTerminalBoundaryContext && memoryLimitedPayloads > 0 &&
	terminalPointWitnessRequired) {
	/* No finer point cut can be made coherent while its required mesh
	 * population is refused by the resident-memory boundary.  The current
	 * box-free frame is still a valid terminal presentation.  Record that
	 * resource witness once so READY remains reachable without pretending the
	 * missing population was affordable or replaying an unchanged frame. */
	const BObolLodAdmissionPlan structuralLimitPlan =
	    BObolLodAdmissionPlanner::settlePointAtStructuralLimit(
		this->d->lodAdmissionEvidence, this->d->lodAdmissionCursor,
		BObolLodPointCalibrationGoal::STATIC,
		this->d->lodPresentationPointProxyPixelThreshold);
	this->d->commitAdmissionPlan(structuralLimitPlan);
	if (this->d->lastLodDiagnostics.getLength() > 0)
	    this->d->lastLodDiagnostics += "\n";
	this->d->lastLodDiagnostics +=
	    "point relaxation retained its current cut at the resident-memory boundary";
	return;
    }
    const bool terminalPointReplayRequired =
	terminalQualityDecision.owner ==
	    BObolLodTerminalQualityReducer::Owner::POINT_QUALITY;
    if (terminalPointReplayRequired) {
	if (controller_lod_trace_enabled("BOBOL_LOD_TRACE_POINT",
		this->d->lodViewRevision.value())) {
	    static std::atomic<unsigned int> terminalPointTraceCount(0);
	    const unsigned int traceIndex =
		terminalPointTraceCount.fetch_add(1);
	    if (traceIndex < 64)
		bu_log("BObol LoD terminal point replay threshold=%.3f "
		       "active=%zu satisfied=%zu cost=%zu render_ms=%.3f\n",
		       this->d->lodPresentationPointProxyPixelThreshold,
		       activePayloads, satisfiedPayloads,
		       activePopulationCost,
		       currentCadSampleNanoseconds / 1000000.0);
	}
	const bool reusablePointSample =
	    this->d->lodFrameBudget.
		reusableCadPresentationAt(
		    this->d->lodPresentationPointProxyPixelThreshold) &&
	    currentCadSampleNanoseconds > 0;
	if (!reusablePointSample) {
	    this->d->lodPointQualityPhase.requestCalibration();
	    this->requestLodCapacityRender("lod-terminal-point-replay");
	    return;
	}

	/* Evaluate timing with a zero unresolved count deliberately: the
	 * resulting candidate is not exposed yet.  Its structural population is
	 * instead the sparse preload frontier installed below. */
	const BObolLodAdmissionPlan relaxationPlan =
	    BObolLodAdmissionPlanner::planPointCompleted(
		this->d->lodAdmissionEvidence, this->d->lodAdmissionCursor,
		BObolLodPointCalibrationGoal::STATIC,
		this->d->lodPresentationPointProxyPixelThreshold,
		currentCadSampleNanoseconds,
		this->d->pointCalibrationTargetFps(
		    BObolLodPointCalibrationGoal::STATIC),
		true, true, 0);
	this->d->commitAdmissionPlan(relaxationPlan);
	const BObolLodPointProxyEvidence::Decision &relaxation =
	    relaxationPlan.pointProxyDecision;
	if (!relaxation.changed)
	    return;

	/* The projection inventory is bucketed at powers of two.  Every candidate
	 * within one bucket has the same conservative preload frontier, so commit
	 * its lower boundary directly rather than spending several unchanged
	 * calibration frames walking through that bucket. */
	const float preloadThreshold = structuralProjection.visibleCount > 0 ?
	    BObolLodAdmissionPlanner::pointStructuralPreloadThreshold(
		this->d->lodPresentationPointProxyPixelThreshold,
		relaxation.threshold) : relaxation.threshold;
	if (std::fabs(preloadThreshold -
		this->d->lodPresentationPointProxyPixelThreshold) <= 0.01f) {
	    /* A changed policy candidate must change the renderer control vector.
	     * Keep this runtime refinement guard even though the pure mapper is
	     * exhaustively tested: requesting the same threshold leaves the formal
	     * point-step rank unchanged and turns a finite calibration into an
	     * unbounded identical-frame loop. */
	    const BObolLodAdmissionPlan noProgressPlan =
		BObolLodAdmissionPlanner::settlePointAtStructuralLimit(
		    this->d->lodAdmissionEvidence,
		    this->d->lodAdmissionCursor,
		    BObolLodPointCalibrationGoal::STATIC,
		    this->d->lodPresentationPointProxyPixelThreshold);
	    this->d->commitAdmissionPlan(noProgressPlan);
	    if (this->d->lastLodDiagnostics.getLength() > 0)
		this->d->lastLodDiagnostics += "\n";
	    this->d->lastLodDiagnostics +=
		"point quality candidate retired because projection mapping "
		"did not change the presented threshold";
	    return;
	}
	ControllerStructuralSelection preload =
	    controller_select_structural_occurrences(
		this, viewLodState,
		ControllerStructuralSelectionMode::ABOVE_PIXEL_THRESHOLD,
		preloadThreshold, maximumFirstWaveOccurrences);
	if (!preload.exact) {
	    const BObolLodAdmissionPlan structuralLimitPlan =
		BObolLodAdmissionPlanner::settlePointAtStructuralLimit(
		    this->d->lodAdmissionEvidence,
		    this->d->lodAdmissionCursor,
		    BObolLodPointCalibrationGoal::STATIC,
		    this->d->lodPresentationPointProxyPixelThreshold);
	    this->d->commitAdmissionPlan(structuralLimitPlan);
	    if (this->d->lastLodDiagnostics.getLength() > 0)
		this->d->lastLodDiagnostics += "\n";
	    this->d->lastLodDiagnostics +=
		"point relaxation could not map its structural preload frontier";
	    return;
	}
	if (preload.totalOccurrenceCount == 0) {
	    this->d->publishCadPointProxyThreshold(preloadThreshold);
	    this->d->lodPointQualityPhase.requestStaticCalibration();
	    this->requestLodCapacityRender("lod-point-relaxation");
	    return;
	}
	const uint64_t staticPresentationDeadline =
	    this->d->pointCalibrationPresentationDeadline(
		BObolLodPointCalibrationGoal::STATIC);
	if (!BObolLodAdmissionPlanner::pointRelaxationFitsDeadline(
		activePayloads, preload.totalOccurrenceCount,
		currentCadSampleNanoseconds, staticPresentationDeadline)) {
	    const BObolLodAdmissionPlan structuralLimitPlan =
		BObolLodAdmissionPlanner::settlePointAtStructuralLimit(
		    this->d->lodAdmissionEvidence,
		    this->d->lodAdmissionCursor,
		    BObolLodPointCalibrationGoal::STATIC,
		    this->d->lodPresentationPointProxyPixelThreshold);
	    const bool terminalWitnessCommitted =
		this->d->commitAdmissionPlan(structuralLimitPlan);
	    if (controller_lod_trace_enabled("BOBOL_LOD_TRACE_POINT",
		    this->d->lodViewRevision.value())) {
		bu_log("BObol LoD point preload rejected threshold=%.3f "
		       "candidate=%.3f active=%zu additional=%zu "
		       "render_ms=%.3f deadline_ms=%.3f "
		       "witness_committed=%d replay_after=%d\n",
		       this->d->lodPresentationPointProxyPixelThreshold,
		       preloadThreshold, activePayloads,
		       preload.totalOccurrenceCount,
		       currentCadSampleNanoseconds / 1000000.0,
		       staticPresentationDeadline / 1000000.0,
		       terminalWitnessCommitted ? 1 : 0,
		       BObolLodAdmissionPlanner::pointTerminalReplayRequired(
			   this->d->lodAdmissionEvidence,
			   BObolLodPointCalibrationGoal::STATIC,
			   this->d->lodPresentationPointProxyPixelThreshold) ? 1 : 0);
	    }
	    return;
	}

	if (!this->d->lodStructuralRepair.beginPointRelaxation(
		preload.plannedOccurrenceCount,
		preload.totalOccurrenceCount, preloadThreshold)) {
	    const BObolLodAdmissionPlan invalidPlan =
		BObolLodAdmissionPlanner::settlePointAtStructuralLimit(
		    this->d->lodAdmissionEvidence,
		    this->d->lodAdmissionCursor,
		    BObolLodPointCalibrationGoal::STATIC,
		    this->d->lodPresentationPointProxyPixelThreshold);
	    this->d->commitAdmissionPlan(invalidPlan);
	    if (this->d->lastLodDiagnostics.getLength() > 0)
		this->d->lastLodDiagnostics += "\n";
	    this->d->lastLodDiagnostics +=
		"point relaxation produced an invalid bounded preload batch";
	    return;
	}
	/* Preload is deliberately invisible: the current threshold and its
	 * capacity certificate remain authoritative until the exact handoff above
	 * proves that lowering the threshold cannot reveal a box. */
	schedulePointStructuralPreload(std::move(preload),
	    "lod-point-structural-prefetch");
	return;
    }

    if (controller_lod_trace_enabled("BOBOL_LOD_TRACE_HEADROOM",
	    this->d->lodViewRevision.value()) &&
	this->d->lodTargetPixelError > 0.5001f &&
	this->d->lodTargetPixelError <= 1.01f)
	bu_log("BObol LoD subpixel arm eligible=%d exact=%d default=%d "
	       "coverage=%d submit=%d rescan=%d refinement_frame=%d "
	       "retained=%d handoff=%d point=%d recovery=%d ceiling=%d "
	       "results=%d active_tasks=%zu queued_results=%zu "
	       "active_cost=%zu budget=%zu active_payloads=%zu "
	       "satisfied=%zu memory_limited=%zu memory_headroom=%d "
	       "last_ms=%.3f\n",
	       stableSubpixelContext ? 1 : 0, exactCompletedFrame ? 1 : 0,
	       defaultQualityScale ? 1 : 0,
	       this->d->lodCoveragePolicy.coverageComplete() ? 1 : 0,
	       this->d->lodSubmissionPass.active() ? 1 : 0,
	       this->d->lodAdmissionEvidence.capacity().capacityTransactionPending() ? 1 : 0,
	       this->d->lodPresentationTransaction.barrierPending() ? 1 : 0,
	       this->d->lodRetainedPass.refinementPending() ? 1 : 0,
	       this->d->lodPresentationPolicy.handoffPending() ? 1 : 0,
	       this->d->lodPointQualityPhase.presentationPending() ? 1 : 0,
	       this->d->lodPointQualityPhase.triangleRecoveryPending() ? 1 : 0,
	       this->d->lodInteractiveProgressiveCeiling,
	       queuedResults > 0 ? 1 : 0, activeTasks, queuedResults,
	       activePopulationCost, this->d->lodAdmissionEvidence.capacity().currentBudget(),
	       activePayloads, satisfiedPayloads, memoryLimitedPayloads,
	       residentMemoryHeadroom ? 1 : 0,
	       currentCadSampleNanoseconds / 1000000.0);

    /* A renderer-wide prefix ceiling is an O(1) interruption mechanism, not
     * a stable scene policy.  A deadline/static path can occasionally retire
     * its handoff after exhausting point aggregation while the last coherent
     * ceiling remains installed.  Do not report that state ready or remember
     * it as exact-view quality.  Convert the exact presented population into
     * occurrence-local cuts under the work budget which the completed frame
     * itself proved, then remove the ceiling through the normal certified
     * handoff.  This is a single bounded minimax transaction; the static
     * rejected/headroom witnesses prevent the failed richer population from
     * being retried afterward. */
    if (terminalQualityDecision.owner ==
	    BObolLodTerminalQualityReducer::Owner::CEILING_RECONCILIATION) {
	const std::vector<SoBRLDatabaseSource *> sources =
	    controller_render_database_source_roots(this);
	if (!sources.empty()) {
	    const size_t cadCeilingCost = viewLodState->
		cadRenderCostAtProgressiveCutCeiling(
		    this->d->lodInteractiveProgressiveCeiling);
	    const size_t reconciliationBudget = std::max<size_t>(1,
		BObolLodAdmissionPlanner::canonicalSceneCostAtCadCeiling(
		    viewLodState->activeRenderCost(),
		    viewLodState->activeCadRenderCost(), cadCeilingCost));
	    this->d->lodPresentationPolicy.armHandoff(
		false, presentedRenderCost, reconciliationBudget);
	    this->d->requestPresentationReconciliation(
		reconciliationBudget);
	    this->d->rewindLodSubmissionCursor();
	    this->d->lodSubmissionPass.beginFresh();
	    this->d->resetRetainedPassAnnotations();
	    this->d->advanceAdmissionRevision(
	        BObolLodAdmissionRevisionDomain::CAPACITY);
	    /* Keep the terminal static-quality phase active while its occurrence
	     * allocation is translated from the renderer guard.  Releasing it here
	     * changes the next unchanged repaint back to the ordinary refinement
	     * deadline and coarsens a framebuffer which already met the explicit
	     * event-driven contract. */
	    if (controller_lod_trace_enabled("BOBOL_LOD_TRACE_HEADROOM",
		    this->d->lodViewRevision.value()))
		bu_log("BObol LoD terminal ceiling reconciliation "
		       "active=%d rejected=%d ceiling=%d budget=%zu\n",
		       this->d->lodStaticQualityTrial.inProgress() ? 1 : 0,
		       this->d->lodStaticQualityTrial.capacityRejected() ? 1 : 0,
		       this->d->lodInteractiveProgressiveCeiling,
		       reconciliationBudget);
	    this->markProgressiveWorkPending();
	    this->requestLodCapacityRender("lod-terminal-ceiling-reconciliation");
	    return;
	}
    }

    if (terminalQualityDecision.owner ==
	    BObolLodTerminalQualityReducer::Owner::ALLOCATION_PLANNING) {
	/* Point refinement invalidates the occurrence-allocation certificate by
	 * design.  Rebuild it once for the settled point population before asking
	 * the bounded capacity search to certify or constrain the remaining pixel
	 * demand.  Starting the complete scene cursor here gives this debt an
	 * executable owner instead of leaving an exact 99-percent view idle. */
	this->d->requestRetainedReallocation();
	this->beginSceneWideCapacitySubmission();
	this->markProgressiveWorkPending();
	this->requestLodCapacityRender("lod-terminal-allocation-planning");
	return;
    }

    if (terminalQualityDecision.owner ==
	    BObolLodTerminalQualityReducer::Owner::ALLOCATION_CAPACITY) {
	/* The exact occurrence allocation exhausted its certified allowance before
	 * reaching resident pixel demand.  Give that debt to the bounded capacity
	 * search.  Without this completed-frame edge, a zero-cut allocation pass
	 * can retire before its presentation becomes exact and leave no producer
	 * capable of either improving the cut or publishing a terminal constraint. */
	this->d->requestCapacityRescan();
	this->markProgressiveWorkPending();
	this->requestLodCapacityRender("lod-terminal-allocation-capacity");
	return;
    }

    /* Preserve only an exact, terminal presentation which actually met the
     * hard static-frame contract.  This evidence is keyed by the complete
     * camera/viewport/LoD signature and the controller's source-policy
     * domain.  It may seed a later return to this exact view, but the live
     * allocator and deadline recovery still own admission and correction. */
    if (stableTerminalContext && exactCompletedFrame &&
	this->d->lodViewSignature) {
	BObolLodViewQualityHistory::RememberInputs remembered;
	remembered.view = *this->d->lodViewSignature;
	remembered.domainRevision =
	    this->d->lodViewQualityDomainRevision;
	remembered.sceneAvailable = viewLodState && activePayloads > 0;
	remembered.quality.targetPixelError =
	    this->d->lodTargetPixelError;
	remembered.quality.progressiveCeiling =
	    this->d->lodInteractiveProgressiveCeiling;
	remembered.quality.progressiveNextFraction = viewLodState ?
	    viewLodState->cadPresentationProgressiveCutNextFraction() : 0.0f;
	remembered.quality.pointProxyPixelThreshold =
	    this->d->lodPresentationPointProxyPixelThreshold;
	remembered.quality.maximumProjectedErrorPixels =
	    this->d->lodFrameBudget.
		maximumProjectedErrorPixelsFor(
		    this->d->lodViewRevision.value(),
		    this->d->lodPolicyRevision.value(),
		    this->d->lodPresentationPointProxyPixelThreshold);
	remembered.quality.presentedRenderCost = presentedRenderCost;
	remembered.exactCompletedFrame = true;
	remembered.terminalPresentationComplete =
	    exactOccurrenceCoverage && presentedStructuralBoxes == 0 &&
	    terminalOccurrenceFailures == 0;
	remembered.producersSettled = externalProducersSettled;
	remembered.presentationDeadlineMet =
	    currentCadSampleNanoseconds > 0 &&
	    (!this->d->staticQualityPresentationDeadline() ||
	    currentCadSampleNanoseconds <=
		BObolLodViewDemandPolicy::staticHistoryDeadlineNanoseconds(
		    this->d->staticQualityPresentationDeadline()));
	remembered.resourcePressure =
	    this->d->lodAdmissionEvidence.resources().anyPressure();
	(void)this->d->lodViewQualityHistory.remember(remembered);
    }

    /* The ordinary allocator budget may have been calibrated against an
     * early streaming frame and can lag far behind the exact terminal
     * presentation.  That made provider batching change final fidelity: the
     * same warm 150k scene stopped at one pixel when it discovered leaves
     * quickly, but reached one quarter pixel when slower publication happened
     * to produce more calibration frames.  An exact presentation of the
     * current active population is direct, schedule-independent evidence of
     * how much the hard static deadline can draw.  Use that proof to choose
     * the next tier, then raise the allocator only to the cost floor of the
     * tier actually selected below. */
    size_t staticQualityBudget =
	this->d->lodAdmissionEvidence.capacity().currentBudget();
    if (stableSubpixelContext && exactCompletedFrame &&
	currentCadSampleNanoseconds > 0) {
	const size_t demonstratedPresentationLimit =
	    BObolLodQualityPolicy::staticPresentationRenderCostLimit(
		presentedRenderCost, currentCadSampleNanoseconds,
		this->d->pointCalibrationPresentationDeadline(
		    BObolLodPointCalibrationGoal::STATIC));
	const size_t demonstratedStaticBudget =
	    BObolLodQualityPolicy::incrementalSceneCostBudget(
		activePopulationCost, presentedRenderCost,
		demonstratedPresentationLimit);
	staticQualityBudget = std::max(
	    staticQualityBudget, demonstratedStaticBudget);
    }
    if (controller_lod_trace_enabled("BOBOL_LOD_TRACE_HEADROOM",
	    this->d->lodViewRevision.value()) && stableSubpixelContext)
	bu_log("BObol LoD static budget proof exact=%d "
	       "presented_cost=%zu active_cost=%zu "
	       "current_budget=%zu static_budget=%zu deadline_ms=%.3f "
	       "last_ms=%.3f\n",
	       exactCompletedFrame ? 1 : 0, presentedRenderCost,
	       activePopulationCost,
	       this->d->lodAdmissionEvidence.capacity().currentBudget(), staticQualityBudget,
	       this->d->pointCalibrationPresentationDeadline(
		   BObolLodPointCalibrationGoal::STATIC) /
		   1000000.0,
	       currentCadSampleNanoseconds / 1000000.0);

    /* The first exact retained frame can still contain one-time VBO/atlas
     * preparation.  It establishes presentation correctness, but not the
     * reusable CAD timing sample needed to decide whether a finer pixel tier
     * fits.  In an event-driven viewport no later CAD traversal is implied by
     * that terminal-looking frame: HUD and screenshot repaints are explicitly
     * excluded from capacity evidence.  Give the existing point-quality owner
     * one unchanged replay so preparation/reuse accounting and asynchronous
     * GPU queries can advance.  The phase is consumed by completeRenderTiming
     * and cannot be rearmed once a threshold-matched reusable sample exists. */
    if (BObolLodQualityPolicy::staticQualityTimingReplayRequired(
	    stableSubpixelContext, exactCompletedFrame,
	    currentCadSampleNanoseconds)) {
	this->d->lodPointQualityPhase.requestCalibration();
	this->requestLodCapacityRender("lod-static-quality-timing-replay");
	return;
    }

    const float stablePixelError = stableSubpixelContext ?
	BObolLodQualityPolicy::stablePixelError(
	    this->d->lodTargetPixelError, activePopulationCost,
	    staticQualityBudget,
	    currentCadSampleNanoseconds,
	    this->d->pointCalibrationTargetFps(
		BObolLodPointCalibrationGoal::STATIC),
	    exactCompletedFrame, residentMemoryHeadroom) :
	this->d->lodTargetPixelError;
    if (stablePixelError + 1.0e-6f < this->d->lodTargetPixelError) {
	const size_t nextTierBudget =
	    BObolLodQualityPolicy::pixelErrorRenderCostFloor(
		activePopulationCost, this->d->lodTargetPixelError,
		stablePixelError);
	if (nextTierBudget <= staticQualityBudget)
	    this->d->raiseCapacityBudget(nextTierBudget);
	this->d->lodTargetPixelError = stablePixelError;
	this->advanceLodPolicyRevision(
	    LodPolicyTransition::CONTINUE_STATIC_QUALITY);
	this->d->lodLastSubmittedPolicyRevision.reset();
	this->d->rewindLodSubmissionCursor();
	this->d->lodSubmissionPass.beginFresh();
	this->markProgressiveWorkPending();
	this->requestLodCapacityRender("lod-stable-subpixel");
	return;
    }
    const int activeMaximumProgressiveCut = viewLodState ?
	viewLodState->maximumActiveProgressiveCut() : -1;
    const bool presentationQualityDebt = BObolLodAdmissionPlanner::
	progressivePresentationQualityDebt(activeMaximumProgressiveCut,
	    this->d->lodInteractiveProgressiveCeiling);
    const bool actionableQualityDebt = BObolLodAdmissionPlanner::
	actionableProgressiveQualityDebt(activePayloads, satisfiedPayloads,
	    memoryLimitedPayloads, activeMaximumProgressiveCut,
	    this->d->lodInteractiveProgressiveCeiling);

    /* The preferred quiet cadence is an initial convergence target, not a
     * permanent fidelity ceiling for an event-driven static image.  Once the
     * ordinary allocation is terminal, exact, fully covered, and free of
     * memory pressure, recompute the scene-wide importance allocation using
     * the separate hard static-frame deadline.  The completed framebuffer is
     * retained without redraw; any later input immediately leaves this mode
     * and restores the motion budget from the existing occurrence cuts.
     *
     * This is one phase transition, not an open-ended headroom probe.  The
     * ordinary deadline recovery bounds a discrete PoP jump which turns out
     * to be too expensive, while pixel demand and resident-memory limits
     * remain authoritative terminal conditions. */
    const uint64_t preferredQuietNanoseconds =
	this->d->lodStableTargetFps > 0.0f ?
	    static_cast<uint64_t>(1000000000.0L /
		static_cast<long double>(this->d->lodStableTargetFps)) : 0;
    /* The bounded capacity certificate already searches both the preferred
     * and event-driven static deadlines for a multi-occurrence allocation.
     * Re-entering the older renderer-ceiling trial afterward creates a second
     * owner for the same quality debt and can alternate a scene-wide coarse
     * prefix with the occurrence-local plan.  Keep the ordinal staircase only
     * for its valid domain: one progressive payload. */
    const bool staticOverscanEligible = BObolLodAdmissionPlanner::
	staticOrdinalOverscanApplicable(progressivePayloads) &&
	stableTerminalContext &&
	exactCompletedFrame && actionableQualityDebt &&
	!this->d->lodStaticQualityTrial.blocksNewTrial() &&
	!this->d->lodAdmissionEvidence.resources().anyPressure() &&
	this->d->pointCalibrationPresentationDeadline(
	    BObolLodPointCalibrationGoal::STATIC) >
	    preferredQuietNanoseconds;
    if (controller_lod_trace_enabled("BOBOL_LOD_TRACE_HEADROOM",
	    this->d->lodViewRevision.value()) &&
	(actionableQualityDebt || presentationQualityDebt ||
	 this->d->lodStaticQualityTrial.blocksNewTrial()))
	bu_log("BObol LoD static overscan eligible=%d terminal=%d exact=%d "
	       "actionable=%d presentation_debt=%d limited=%d active=%d "
	       "rejected=%d pressure=%d active_max=%d ceiling=%d "
	       "active_payloads=%zu satisfied=%zu memory_limited=%zu "
	       "deadline_ms=%.3f preferred_ms=%.3f\n",
	       staticOverscanEligible ? 1 : 0,
	       stableTerminalContext ? 1 : 0,
	       exactCompletedFrame ? 1 : 0,
	       actionableQualityDebt ? 1 : 0,
	       presentationQualityDebt ? 1 : 0,
	       this->d->lodAdmissionEvidence.capacity().stableBudgetLimited() ? 1 : 0,
	       this->d->lodStaticQualityTrial.inProgress() ? 1 : 0,
	       this->d->lodStaticQualityTrial.capacityRejected() ? 1 : 0,
	       this->d->lodAdmissionEvidence.resources().anyPressure() ? 1 : 0,
	       activeMaximumProgressiveCut,
	       this->d->lodInteractiveProgressiveCeiling,
	       activePayloads, satisfiedPayloads, memoryLimitedPayloads,
	       this->d->pointCalibrationPresentationDeadline(
		   BObolLodPointCalibrationGoal::STATIC) / 1000000.0,
	       preferredQuietNanoseconds / 1000000.0);
    if (staticOverscanEligible) {
	this->d->lodStaticQualityTrial.begin(
	    this->d->lodPresentationPointProxyPixelThreshold);
	BObolViewLodState *presentationState =
	    this->d->viewAttachment->getViewLodState();
	const int priorCeiling =
	    this->d->lodInteractiveProgressiveCeiling;
	const int activeMaximum = presentationState ? presentationState->
	    maximumActiveProgressiveCut() : -1;
	const int baselineCeiling =
	    BObolLodAdmissionPlanner::staticProgressiveBaselineCeiling(
		priorCeiling, activeMaximum, progressivePayloads);
	if (baselineCeiling >= 0) {
	    this->d->publishCadProgressiveCeiling(baselineCeiling);
	    this->d->publishCadCameraMotionFrameReuse(FALSE);
	}
	const int stagedCeiling =
	    BObolLodAdmissionPlanner::stagedProgressiveCeiling(
		priorCeiling,
		activeMaximum,
		this->d->lodPresentationPointProxyPixelThreshold,
		progressivePayloads);
	const bool retainAggregatedPresentation =
	    BObolLodAdmissionPlanner::retainAggregatedPresentation(
		priorCeiling,
		this->d->lodPresentationPointProxyPixelThreshold,
		activePayloads,
		exactStructuralProjection &&
		    structuralProjection.visibleCount > 0);
	if (stagedCeiling >= 0) {
	    /* The calibrated point population is part of the current exact frame,
	     * not a fidelity failure to undo before improving its visible meshes.
	     * Raise only the renderer prefix.  Successful frames continue this
	     * staircase in completeRenderTiming(); the first hard miss falls back
	     * to the preceding exact ceiling and reconciles that cost into the
	     * occurrence-local importance allocation. */
	    this->d->publishCadProgressiveCeiling(stagedCeiling);
	    this->d->publishCadCameraMotionFrameReuse(FALSE);
	    this->d->applyAdmissionEvidenceAction(
	        BObolLodAdmissionPlanner::EvidenceAction::CANCEL_HEADROOM_RETRY);
	    this->d->lodFrameBudget.grantDiscreteTrial();
	    this->markProgressiveWorkPending();
	    this->requestLodCapacityRender("lod-static-overscan-staged");
	    return;
	}
	/* A quiet handoff may have retained a responsive presentation ceiling.
	 * Multi-occurrence quality belongs to the allocator, so release that
	 * renderer-wide ordinal before its static pass.  A single occurrence keeps
	 * the exact baseline installed above while richer cuts are allocated behind
	 * it; completed frames will advance that ceiling through the bounded
	 * staircase. */
	if (!retainAggregatedPresentation && baselineCeiling < 0) {
	    this->d->publishCadProgressiveCeiling(-1);
	}
	if (presentationState)
	    this->d->publishCadCameraMotionFrameReuse(FALSE);
	/* The preferred-cadence point bracket is likewise a reversible
	 * presentation limit, not immutable geometry or a static fidelity policy.
	 * Test the one-pixel occurrence population directly under the interruptible
	 * hard static deadline.  If it is too expensive, the deadline handler keeps
	 * the preceding complete framebuffer and establishes the unsafe side of the
	 * point bracket in one observation.  Walking 64 -> 48 -> ... -> 1 after
	 * button-up is both slower and visibly distracting, and can strand a view at
	 * the ordinary quiet cut even when its full one-pixel frame fits inside
	 * the 100 ms event-driven allowance. */
	const SbBool restoredOnePixelPopulation =
	    !retainAggregatedPresentation &&
	    presentationState &&
	    presentationState->hasCadPresentationAssemblies() &&
	    BObolLodAdmissionPlanner::onePixelTrialRequired(
		this->d->lodPresentationPointProxyPixelThreshold) ?
		TRUE : FALSE;
	if (restoredOnePixelPopulation) {
	    this->d->publishCadPointProxyThreshold(
		BObolViewController::Impl::
		    POINT_PROXY_PIXEL_THRESHOLD_MINIMUM);
	    this->d->applyAdmissionEvidenceAction(
	        BObolLodAdmissionPlanner::EvidenceAction::RESET_POINT_PROXY);
	    this->d->lodPointQualityPhase.requestCalibration();
	}
	if (retainAggregatedPresentation)
	    this->d->lodPresentationPolicy.armHandoff(
		false, presentedRenderCost);
	else
	    this->d->lodPresentationPolicy.cancelHandoff();
	this->d->applyAdmissionEvidenceAction(
	    BObolLodAdmissionPlanner::EvidenceAction::CANCEL_HEADROOM_RETRY);
	this->d->applyAdmissionEvidenceAction(
	    BObolLodAdmissionPlanner::EvidenceAction::CLEAR_CAPACITY_LIMIT);
	this->d->applyAdmissionEvidenceAction(
	    BObolLodAdmissionPlanner::EvidenceAction::INVALIDATE_CAPACITY_MEASUREMENT);
	this->d->applyAdmissionEvidenceAction(
	    BObolLodAdmissionPlanner::EvidenceAction::RESET_CAPACITY_OVERLOAD);
	this->d->advanceAdmissionRevision(
	    BObolLodAdmissionRevisionDomain::CAPACITY);
	this->d->requestRetainedReallocation(false);
	/* This is another pass in the same camera/policy/source epoch.  The
	 * explicit pending cursor is sufficient to bypass the completed-pass fast
	 * path.  Clearing the epoch witness as well makes the wrapper classify the
	 * already-pending cursor as a view change during submission and append an
	 * unnecessary full rescan after every allocation. */
	this->d->rewindLodSubmissionCursor();
	this->d->lodSubmissionPass.beginFresh();
	this->d->lodFrameBudget.grantDiscreteTrial();
	if (controller_lod_trace_enabled("BOBOL_LOD_TRACE_HEADROOM",
		this->d->lodViewRevision.value()))
	    bu_log("BObol LoD static overscan armed prior_ceiling=%d "
		   "active_max=%d active_cost=%zu budget=%zu "
		   "target_fps=%.3f last_ms=%.3f\n",
		   priorCeiling,
		   activeMaximum,
		   activePopulationCost,
		   this->d->lodAdmissionEvidence.capacity().currentBudget(),
		   this->d->quietAllocationTargetFps(),
		   currentCadSampleNanoseconds / 1000000.0);
	this->markProgressiveWorkPending();
	this->requestLodCapacityRender("lod-static-overscan");
	return;
    }
    /* A terminal planning pass can finish while the motion-to-stable or
     * small-part presentation barrier still owns the next frame.  Arm one
     * exact, unchanged replay from either side of that barrier.  The
     * headroom policy makes the (view, policy, active population) witness
     * one-shot, so an actually capacity-limited population cannot repaint in
     * a loop. */
    const bool eligible = this->d->lodAutoSubmit && this->d->lodService &&
	!this->d->lodInteractionSession.active() &&
	BObolLodAdmissionPlanner::ordinaryHeadroomAllowed(
	    this->d->lodStaticQualityTrial.blocksNewTrial()) &&
	this->d->lodAdmissionEvidence.capacity().stableBudgetLimited() &&
	!this->d->lodSubmissionPass.active() &&
	!this->d->lodAdmissionEvidence.capacity().capacityTransactionPending() &&
	!this->d->lodPresentationTransaction.barrierPending() &&
	!this->d->lodRetainedPass.refinementPending() &&
	!this->d->lodPresentationPolicy.handoffPending() &&
	!this->d->lodPointQualityPhase.pending() &&
	externalProducersSettled &&
	this->d->lodInteractiveProgressiveCeiling < 0 &&
	this->d->lodAdmissionEvidence.capacity().currentBudget() != SIZE_MAX &&
	actionableQualityDebt &&
	!generationWork.hasResultWork();
    if (controller_lod_trace_enabled("BOBOL_LOD_TRACE_HEADROOM",
	    this->d->lodViewRevision.value()))
	bu_log("BObol LoD headroom arm eligible=%d interactive=%d gesture=%d "
	       "limited=%d submit=%d rescan=%d refinement_frame=%d "
	       "retained=%d handoff=%d point=%d recovery=%d ceiling=%d "
	       "results=%d active_tasks=%zu queued_results=%zu active_cost=%zu "
	       "budget=%zu quality_debt=%d active_payloads=%zu satisfied=%zu "
	       "memory_limited=%zu pending=%d\n",
	       eligible ? 1 : 0, this->d->lodInteractionSession.active() ? 1 : 0,
	       this->d->lodInteractionSession.gestureActive() ? 1 : 0,
	       this->d->lodAdmissionEvidence.capacity().stableBudgetLimited() ? 1 : 0,
	       this->d->lodSubmissionPass.active() ? 1 : 0,
	       this->d->lodAdmissionEvidence.capacity().capacityTransactionPending() ? 1 : 0,
	       this->d->lodPresentationTransaction.barrierPending() ? 1 : 0,
	       this->d->lodRetainedPass.refinementPending() ? 1 : 0,
	       this->d->lodPresentationPolicy.handoffPending() ? 1 : 0,
	       this->d->lodPointQualityPhase.presentationPending() ? 1 : 0,
	       this->d->lodPointQualityPhase.triangleRecoveryPending() ? 1 : 0,
	       this->d->lodInteractiveProgressiveCeiling,
	       queuedResults > 0 ? 1 : 0, activeTasks, queuedResults,
	       activePopulationCost, this->d->lodAdmissionEvidence.capacity().currentBudget(),
	       actionableQualityDebt ? 1 : 0, activePayloads,
	       satisfiedPayloads, memoryLimitedPayloads,
	       this->d->lodAdmissionEvidence.headroom().retryPending() ? 1 : 0);
    if (!eligible)
	return;

    if (!activePopulationCost)
	return;
    const BObolLodAdmissionPlan headroomPlan =
	BObolLodAdmissionPlanner::planHeadroomRetry(
	    this->d->lodAdmissionEvidence, this->d->lodAdmissionCursor, this->d->lodViewRevision,
	    this->d->lodPolicyRevision, activePopulationCost,
	    this->d->lodAdmissionEvidence.capacity().currentBudget());
    this->d->commitAdmissionPlan(headroomPlan);
    if (!headroomPlan.headroomAccepted)
	return;

    if (controller_lod_trace_enabled("BOBOL_LOD_TRACE_HEADROOM",
	    this->d->lodViewRevision.value()))
	bu_log("BObol LoD headroom armed view=%llu policy=%llu "
	       "active_cost=%zu budget=%zu\n",
	       (unsigned long long)this->d->lodViewRevision.value(),
	       (unsigned long long)this->d->lodPolicyRevision.value(),
	       activePopulationCost, this->d->lodAdmissionEvidence.capacity().currentBudget());

    this->markProgressiveWorkPending();
    this->requestLodCapacityRender("lod-calibrated-headroom-probe");
}

void
BObolViewController::finishLodRetainedRecovery(void)
{
    if (!this->automaticLodControlEnabled())
	return;

    if (!this->d->confirmRetainedRecoveryPresentation(true))
	return;

    BObolViewLodState *presentationState = this->d->viewAttachment ?
	this->d->viewAttachment->getViewLodState() : NULL;
    const BObolRetainedAllocationResult &allocation =
	this->d->lodRetainedAllocationCertificate;
    const bool allocationPresentationReady =
	this->d->retainedAllocationPresentationRealized(presentationState) &&
	allocation.certifiedPresentationBudget >=
	    allocation.selectedPresentationCost;
    if (allocationPresentationReady) {
	/* The recovery transaction already installed and presented the complete
	 * occurrence allocation which fits its certified allowance.  Remaining
	 * richer demand is quality debt beyond that allowance, not another
	 * recovery pass.  Re-admitting it here recomputes the scene budget from
	 * the just-completed frame, invalidates this certificate, and makes a
	 * large static scene alternate between the same two allocations. */
	this->d->retireRetainedRefinementObservation();
	return;
    }

    /* The recovery ceiling is a one-frame guard, not a fidelity policy.  A
     * changed classifier or population has made the prior allocation stale,
     * so rebuild it once from the coherent recovered presentation. */
    this->d->rewindLodSubmissionCursor();
    this->d->lodSubmissionPass.beginFresh();
    this->markProgressiveWorkPending();
}

SbBool
BObolViewController::completePointTriangleRecoveryIfReady(void)
{
    if (!this->automaticLodControlEnabled() ||
	!this->d->lodPointQualityPhase.triangleRecoveryPending() ||
	this->d->lodInteractionSession.active() ||
	this->d->lodSubmissionPass.active() ||
	this->d->lodSubmissionPass.rescanPending() ||
	this->d->lodAdmissionEvidence.capacity().capacityTransactionPending() ||
	this->d->lodPresentationPolicy.handoffPending() ||
	this->d->lodPresentationTransaction.barrierPending() ||
	this->d->lodPresentationTransaction.publicationPending())
	return FALSE;

    BObolViewLodState *presentationState = this->d->viewAttachment ?
	this->d->viewAttachment->getViewLodState() : NULL;
    const BObolRetainedAllocationResult &recoveryAllocation =
	this->d->lodRetainedAllocationCertificate;
    const bool recoveryAllocationCurrent =
	this->d->retainedAllocationCertificateCurrent(presentationState);
    if (controller_lod_trace_enabled("BOBOL_LOD_TRACE_POINT",
	    this->d->lodViewRevision.value())) {
	static std::atomic<unsigned int> recoveryCompletionTraceCount(0);
	static constexpr unsigned int recoveryCompletionTraceLimit = 256;
	const unsigned int traceIndex =
	    recoveryCompletionTraceCount.fetch_add(1);
	if (traceIndex < recoveryCompletionTraceLimit)
	    bu_log("BObol LoD triangle recovery completion retained_pending=%d "
		   "allocation_current=%d plan=%llu active_plan=%llu\n",
		   this->d->lodRetainedPass.refinementPending() ? 1 : 0,
		   recoveryAllocationCurrent ? 1 : 0,
		   static_cast<unsigned long long>(
		       recoveryAllocation.allocationPlanSerial),
		   static_cast<unsigned long long>(presentationState ?
		       presentationState->activeCadAllocationPlan() : 0));
    }
    if (this->d->lodPointQualityPhase.recoveryAdmissionPending(
	    this->d->lodRetainedPass.refinementPending(),
	    recoveryAllocationCurrent))
	return FALSE;
    BObolViewLodState::CadStructuralProjectionHistogram structuralProjection;
    const SbBool exactStructuralProjection = presentationState &&
	presentationState->lastCadStructuralProjectionHistogram(
	    structuralProjection);
    const float recoveredPointThreshold =
	BObolLodAdmissionPlanner::triangleRecoveryPointThreshold(
	    this->d->lodPresentationPointProxyPixelThreshold,
	    exactStructuralProjection != FALSE,
	    exactStructuralProjection ? structuralProjection.visibleCount :
		SIZE_MAX);
    const SbBool pointCutChanged =
	!BObolLodFrameBudgetController::pointThresholdMatches(
	    recoveredPointThreshold,
	    this->d->lodPresentationPointProxyPixelThreshold) ? TRUE : FALSE;

    this->d->lodPointQualityPhase.completeTriangleRecovery(
	recoveryAllocationCurrent ? recoveryAllocation.allocationPlanSerial : 0);
    this->d->publishCadPresentationLimits(
	-1, 0.0f, recoveredPointThreshold);
    this->d->applyAdmissionEvidenceAction(
	BObolLodAdmissionPlanner::EvidenceAction::RESET_POINT_PROXY);
    if (pointCutChanged && presentationState &&
	presentationState->hasCadPresentationAssemblies())
	this->d->lodPointQualityPhase.requestCalibration();
    if (this->d->lodPointQualityPhase.presentationPending())
	this->requestLodCapacityRender("lod-stable-point-restore");
    else
	this->finishLodRetainedRecovery();
    return TRUE;
}

void
BObolViewController::beginSceneWideCapacitySubmission(SbBool active)
{
    /* Capacity evidence and retained-allocation certificates describe the
     * complete current occurrence population.  A selective source delta is a
     * latency optimization for inventory or structural repair and cannot
     * apply such a certificate.  Retire that scope together with every
     * predecessor-pass annotation before exposing the new cursor. */
    this->d->lodSubmissionDelta.reset();
    this->d->rewindLodSubmissionCursor();
    this->d->resetRetainedPassAnnotations();
    this->d->lodSubmissionPass.beginFresh(active != FALSE);
}

void
BObolViewController::restartLodCapacitySubmission(
	SbBool capacityCandidateChanged)
{
    if (capacityCandidateChanged) {
	(void)this->d->lodAvailabilityLedger.
	    transferResidentGrowthToCapacityCandidate();
	this->d->advanceAdmissionRevision(
	    BObolLodAdmissionRevisionDomain::CAPACITY);
    }
    this->beginSceneWideCapacitySubmission();
    /* A missing bounded coverage census retires its counter pass while
     * waiting for capacity evidence.  Its successor is another complete
     * current-view census, not merely a quality pass. */
    if (this->d->lodCoveragePolicy.required() &&
	!this->d->lodCoveragePolicy.coverageComplete() &&
	!this->d->lodCoveragePolicy.active())
	this->d->lodCoveragePolicy.activate(false);
    if (this->d->lodCoveragePolicy.active())
	this->d->lodCoveragePolicy.clearPassCounters();
    this->markProgressiveWorkPending();
}

SbBool
BObolViewController::scheduleCapacityCandidateAllocationIfReady(void)
{
    if (!this->automaticLodControlEnabled() || !this->d->lodService ||
	!this->d->lodAdmissionEvidence.capacity().capacityAllocationPending() ||
	this->d->lodSubmissionPass.active() ||
	this->d->lodSubmissionPass.rescanPending() ||
	this->d->lodPresentationTransaction.barrierPending() ||
	this->d->lodPresentationTransaction.publicationPending())
	return FALSE;

    const std::vector<SoBRLDatabaseSource *> sources =
	controller_render_database_source_roots(this);
    if (sources.empty() || !this->d->resumeCapacityCandidateAllocation())
	return FALSE;

    (void)this->d->lodAvailabilityLedger.
	transferResidentGrowthToCapacityCandidate();
    this->beginSceneWideCapacitySubmission();
    if (!this->d->lodSubmissionPass.active())
	return FALSE;
    this->markProgressiveWorkPending();
    return TRUE;
}

SbBool
BObolViewController::schedulePendingLodHandoffAllocationIfReady(void)
{
    if (!this->automaticLodControlEnabled())
	return FALSE;

    /* A handoff can become runnable at either of two asynchronous edges: its
     * last result-publication frame can complete, or background compaction can
     * release the service stream after that frame.  Keep the readiness test
     * and transition in one place so neither edge can strand allocation debt
     * behind an unchanged framebuffer. */
    const BObolLodGenerationWorkStatus handoffGenerationWork =
	this->d->lodService ?
	    this->d->lodService->generationWorkStatus(
		this->d->lodActiveGeneration) :
	    BObolLodGenerationWorkStatus();
    const bool handoffServiceQuiescent = !this->d->lodService ||
	!handoffGenerationWork.hasResultWork();
    const bool handoffPlanningReady =
	this->d->lodPresentationPolicy.handoffPending() &&
	!this->d->lodPresentationPolicy.handoffPresentationPending() &&
	!this->d->lodSubmissionPass.active() &&
	!this->d->lodSubmissionPass.rescanPending() &&
	!this->d->lodPresentationTransaction.barrierPending() &&
	!this->d->lodPresentationTransaction.publicationPending() &&
	!this->d->lodAvailabilityLedger.residentGrowthPending() &&
	!this->d->lodAdmissionEvidence.capacity().capacityTransactionPending() &&
	handoffServiceQuiescent;
    if (!handoffPlanningReady)
	return FALSE;
    const std::vector<SoBRLDatabaseSource *> sources =
	controller_render_database_source_roots(this);
    if (sources.empty())
	return FALSE;
    const size_t delayedReconciliationBudget =
	this->d->lodPresentationPolicy.handoffReconciliationBudget();
	BObolViewLodState *sceneLodState = this->d->viewAttachment ?
	    this->d->viewAttachment->getViewLodState() : NULL;
	const bool applyCurrentCertificate =
	    this->d->retainedAllocationApplicationPending(sceneLodState);
	/* The capacity epoch is part of the allocation certificate's identity.
	 * Advance it before constructing the successor; advancing afterward
	 * immediately makes the new plan stale and can resubmit the identical
	 * handoff forever.  If a current certificate still has unapplied cuts,
	 * however, this is its delayed application pass rather than a successor
	 * problem; preserve its revision until those stamps are consumed. */
	if (!applyCurrentCertificate)
	    this->d->advanceAdmissionRevision(
		BObolLodAdmissionRevisionDomain::CAPACITY);
    if (delayedReconciliationBudget > 0)
	this->d->requestPresentationReconciliation(
	    delayedReconciliationBudget);
    else
	this->d->requestRetainedReallocation();
    this->beginSceneWideCapacitySubmission();
    this->markProgressiveWorkPending();
    return TRUE;
}

void
BObolViewController::scheduleLodRefinementFrame(const char *reason)
{
    if (!this->automaticLodControlEnabled())
	return;

    /* This gate is useful only if a host presentation is guaranteed to
     * follow it.  Merely latching requestLodCapacityRender() is insufficient: a result
     * can be drained while progressiveWorkPending is already set, after
     * which the same advance clears that edge-triggered latch.  With no
     * unrelated Qt event, the controller would then wait forever for a frame
     * it never asked the host to schedule.
     *
     * Latch the render before invoking the callback so synchronous hosts also
     * observe a renderable request.  Do not move an existing gate forward;
     * every cut selected before the pending presentation belongs to the same
     * next frame. */
    const BObolLodPresentationTransaction::Reason obligationReason =
	this->d->lodRetainedPass.residencyPending() ?
	    BObolLodPresentationTransaction::REASON_RESIDENT_REFINEMENT :
	    BObolLodPresentationTransaction::REASON_CUT_PRESENTATION;
    (void)this->d->lodPresentationTransaction.arm(obligationReason,
	this->d->renderCompletionSerial,
	this->d->lodViewRevision.value(),
	this->d->lodPolicyRevision.value());
    const char *frameReason = reason ? reason : "lod-refinement-frame";
    /* Preserve a more specific render reason already installed by result
     * application side effects such as residency eviction. */
    if (!this->isRenderRequested())
	this->requestLodCapacityRender(frameReason);
}

void
BObolViewController::scheduleResidentGrowthReallocationIfReady(void)
{
    if (!this->automaticLodControlEnabled() ||
	!this->d->lodService ||
	!this->d->lodAvailabilityLedger.residentGrowthPending())
	return;

    const BObolLodGenerationWorkStatus generationWork =
	this->d->lodService->generationWorkStatus(
	    this->d->lodActiveGeneration);
    const bool streamIdle = !generationWork.hasResultWork();
    /* Do not interrupt a structural/occurrence census or consume this edge
     * behind a presentation barrier.  The next progressive pump retries it
     * after the complete result wave and its coherent frame are visible. */
    const bool presentationReady =
	!this->d->lodSubmissionPass.active() &&
	!this->d->lodPresentationTransaction.barrierPending() &&
	!this->d->lodPresentationTransaction.publicationPending() &&
	!this->d->lodAdmissionEvidence.capacity().capacityTransactionPending();
    /* Pose-only motion owns a reversible renderer ceiling and deliberately
     * preserves retained occurrence cuts.  A zoom may spend newly available
     * residency during its bounded quality probes; otherwise retain this
     * obligation until the quiet transition. */
    const bool allocationAllowed =
	!this->d->lodInteractionSession.active() ||
	this->d->lodViewDemandPolicy.interactionScaleChanged();
    if (controller_lod_trace_enabled("BOBOL_LOD_TRACE_PASS",
	    this->d->lodViewRevision.value())) {
	static std::atomic<unsigned int> residentGrowthTraceCount(0);
	const unsigned int traceIndex = residentGrowthTraceCount.fetch_add(1);
	if (traceIndex < 256)
	    bu_log("BObol LoD resident growth pending stream_idle=%d "
		   "scene_ready=%d automatic=%d allocation_allowed=%d "
		   "submission=%d coverage=%d refinement_frame=%d "
		   "publication=%d budget_frame=%d\n",
		   streamIdle ? 1 : 0,
		   (presentationReady &&
		    this->d->lodCoveragePolicy.effectiveComplete()) ? 1 : 0,
		   this->d->lodAutoSubmit ? 1 : 0,
		   allocationAllowed ? 1 : 0,
		   this->d->lodSubmissionPass.active() ? 1 : 0,
		   this->d->lodCoveragePolicy.effectiveComplete() ? 1 : 0,
		   this->d->lodPresentationTransaction.barrierPending() ? 1 : 0,
		   this->d->lodPresentationTransaction.publicationPending() ? 1 : 0,
		   this->d->lodAdmissionEvidence.capacity().capacityTransactionPending() ? 1 : 0);
    }

    /* A newly resident suffix can be the fact which makes coverage possible.
     * Coverage therefore cannot guard the drain itself: doing so makes an
     * incomplete coverage pass yield to resident growth while resident growth
     * restarts that same pass forever.  Drain the immutable suffix first;
     * after it reaches REALLOCATION_READY, consume the growth edge and hand
     * incomplete coverage to one ordinary successor below. */
    const bool residentWorkReady = streamIdle && presentationReady;
    if (this->d->lodAvailabilityLedger.beginResidencyDrainIfReady(
	    this->d->lodAutoSubmit != FALSE, residentWorkReady,
	    allocationAllowed)) {
	/* Request every still-needed immutable suffix before recomputing the
	 * scene-wide cut distribution.  This pass uses the current unsatisfied
	 * frontier and preserves every visible cut; a bounded worker queue may
	 * require several such waves, but none performs an O(scene) allocation or
	 * invalidates the last complete framebuffer. */
	this->d->rewindLodSubmissionCursor();
	/* A residency drain is an ordinary suffix-request pass.  Carrying the
	 * preceding retained-admission mode through resetPass() immediately
	 * re-armed the O(scene) minimax allocator and turned every result batch
	 * into another BALANCING/REFINING cycle. */
	this->d->lodSubmissionIntent.setRetainedAdmission(false);
	this->d->resetRetainedPassAnnotations();
	this->d->advanceAdmissionRevision(
	    BObolLodAdmissionRevisionDomain::CAPACITY);
	this->d->lodSubmissionPass.beginFresh();
	if (controller_lod_trace_enabled("BOBOL_LOD_TRACE_PASS",
		this->d->lodViewRevision.value()))
	    bu_log("BObol LoD resident growth scheduled residency drain "
		   "view=%llu policy=%llu\n",
		   (unsigned long long)this->d->lodViewRevision.value(),
		   (unsigned long long)this->d->lodPolicyRevision.value());
	this->markProgressiveWorkPending();
	return;
    }
    if (!this->d->lodAvailabilityLedger.consumeResidentGrowthIfReady(
	    this->d->lodAutoSubmit != FALSE,
	    residentWorkReady,
	    allocationAllowed))
	return;

    this->d->rewindLodSubmissionCursor();
    this->d->resetRetainedPassAnnotations();
    this->d->advanceAdmissionRevision(
        BObolLodAdmissionRevisionDomain::CAPACITY);
    const BObolLodAvailabilityScheduler::ResidentGrowthSuccessor successor =
	BObolLodAvailabilityScheduler::residentGrowthSuccessor(
	    this->d->lodCoveragePolicy.effectiveComplete());
    if (successor == BObolLodAvailabilityScheduler::
	    ResidentGrowthSuccessor::RETRY_COVERAGE) {
	this->d->lodCoveragePolicy.activate(false);
	this->d->lodSubmissionPass.beginFresh();
	this->markProgressiveWorkPending();
	return;
    }
    this->d->requestRetainedReallocation();
    /* This is an explicit pass in the current epoch.  Preserve the submitted
     * epoch witness so the wrapper cannot turn it into a view-change rescan. */
    this->d->lodSubmissionPass.beginFresh();
    this->d->resetLodConvergenceFraction();
    if (controller_lod_trace_enabled("BOBOL_LOD_TRACE_PASS",
	    this->d->lodViewRevision.value()))
	bu_log("BObol LoD resident growth scheduled scene-wide reallocation "
	       "view=%llu policy=%llu budget=%zu\n",
	       (unsigned long long)this->d->lodViewRevision.value(),
	       (unsigned long long)this->d->lodPolicyRevision.value(),
	       this->d->lodAdmissionEvidence.capacity().currentBudget());
    this->markProgressiveWorkPending();
}


// Local Variables:
// tab-width: 8
// mode: C++
// c-basic-offset: 4
// indent-tabs-mode: t
// c-file-style: "stroustrup"
// End:
// ex: shiftwidth=4 tabstop=8
