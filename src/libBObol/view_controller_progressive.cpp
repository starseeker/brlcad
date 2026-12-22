/*     V I E W _ C O N T R O L L E R _ P R O G R E S S I V E . C P P
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 */
/** @file view_controller_progressive.cpp
 *
 * Progressive-provider scheduling and host-work state for a view controller.
 */

#include "common.h"

#include "BObol/BDatabaseSource.h"
#include "BObol/BLodService.h"
#include "BObol/BViewController.h"
#include "BObol/BViewLod.h"
#include "lod_coordinator_private.h"
#include "retained_allocation_private.h"
#include "view_controller_private.h"

#include "bu/datetime.h"

#include <algorithm>
#include <limits>
#include <mutex>
#include <string>
#include <vector>

#include <Inventor/nodes/SoCamera.h>
#include <Inventor/nodes/SoOrthographicCamera.h>

static uint64_t
controller_saturating_add(uint64_t lhs, uint64_t rhs)
{
    return rhs > UINT64_MAX - lhs ? UINT64_MAX : lhs + rhs;
}

static void
controller_accumulate_progressive_status(BObolProgressiveStatus &dst,
	const BObolProgressiveStatus &src)
{
    dst.providerCount += src.providerCount;
    dst.providerAdvanced += src.providerAdvanced;
    dst.lodResultsProcessed += src.lodResultsProcessed;
    dst.lodResultsApplied += src.lodResultsApplied;
    dst.submitted += src.submitted;
    dst.alreadyCached += src.alreadyCached;
    dst.expanded += src.expanded;
    dst.existing += src.existing;
    dst.remaining += src.remaining;
    dst.proxyPublished += src.proxyPublished;
    dst.metadataApplied += src.metadataApplied;
    dst.pendingTasks += src.pendingTasks;
    dst.inFlight += src.inFlight;
    dst.queuedResults += src.queuedResults;
    dst.queuedCacheWrites += src.queuedCacheWrites;
    dst.sourcePreparationCompletedUnits = controller_saturating_add(
	dst.sourcePreparationCompletedUnits,
	src.sourcePreparationCompletedUnits);
    dst.sourcePreparationTotalUnits = controller_saturating_add(
	dst.sourcePreparationTotalUnits, src.sourcePreparationTotalUnits);
    if (src.sourceAvailabilityChanged)
	dst.sourceAvailabilityChanged = 1;
    if (src.changed)
	dst.changed = 1;
    if (src.hasMore)
	dst.hasMore = 1;
}

static bool
controller_has_cad_presentation(const BObolViewAttachment *attachment)
{
    const BObolViewLodState *state = attachment ?
	attachment->getViewLodState() : NULL;
    return state && state->hasCadPresentationAssemblies();
}

uint64_t
BObolViewController::registerProgressiveProvider(
    BObolProgressiveAdvanceCallback callback,
    void *userData,
    BObolProgressiveUserDataFreeCallback userDataFree)
{
    BObolLodControlTransitionScope controlTransition(
	this, BOBOL_LOD_CONTROL_TRANSITION_EXTERNAL_INPUT);
    if (!callback)
	return 0;

    const uint64_t token = bobol_nonzero_identity_take(
	this->d->progressiveProviderNextToken);

    BObolProgressiveProviderRecord record;
    record.token = token;
    record.callback = callback;
    record.userData = userData;
    record.userDataFree = userDataFree;
    this->d->progressiveProviders.push_back(record);
    this->d->lodAvailabilityLedger.setProviderPendingCount(
	this->d->progressiveProviders.size());
    this->markProgressiveWorkPending();
    this->requestLodCapacityRender("progressive-provider");
    /* Registration composes into the standing host work level.  A conforming
     * host keeps its bounded service loop scheduled until that level drains. */
    return token;
}

void
BObolViewController::unregisterProgressiveProvider(uint64_t token)
{
    BObolLodControlTransitionScope controlTransition(
	this, BOBOL_LOD_CONTROL_TRANSITION_EXTERNAL_INPUT);
    if (!token)
	return;

    for (std::vector<BObolProgressiveProviderRecord>::iterator it =
	 this->d->progressiveProviders.begin();
	 it != this->d->progressiveProviders.end(); ++it) {
	if (it->token != token)
	    continue;
	if (it->userDataFree)
	    (*it->userDataFree)(it->userData);
	this->d->progressiveProviders.erase(it);
	break;
    }
    this->d->lodAvailabilityLedger.setProviderPendingCount(std::min(
	this->d->lodAvailabilityLedger.providerPendingCount(),
	this->d->progressiveProviders.size()));
    if (this->d->progressiveProviders.empty()) {
	this->d->lodAvailabilityLedger.setProviderPendingCount(0);
	this->resetDiscoveryPointProxyFloor(TRUE);
	this->synchronizeProgressiveWorkPending();
    }
}

void
BObolViewController::clearProgressiveProviders(void)
{
    BObolLodControlTransitionScope controlTransition(
	this, BOBOL_LOD_CONTROL_TRANSITION_EXTERNAL_INPUT);
    for (const BObolProgressiveProviderRecord &record :
	 this->d->progressiveProviders)
	if (record.userDataFree)
	    (*record.userDataFree)(record.userData);
    this->d->progressiveProviders.clear();
    this->d->lodAvailabilityLedger.setProviderPendingCount(0);
    this->resetDiscoveryPointProxyFloor(TRUE);
    this->synchronizeProgressiveWorkPending();
}

void *
BObolViewController::findProgressiveProviderData(
    BObolProgressiveAdvanceCallback callback) const
{
    if (!callback)
	return NULL;
    for (const BObolProgressiveProviderRecord &record :
	 this->d->progressiveProviders)
	if (record.callback == callback)
	    return record.userData;
    return NULL;
}

uint64_t
BObolViewController::findProgressiveProviderToken(
    BObolProgressiveAdvanceCallback callback) const
{
    if (!callback)
	return 0;
    for (const BObolProgressiveProviderRecord &record :
	 this->d->progressiveProviders)
	if (record.callback == callback)
	    return record.token;
    return 0;
}

SbBool
BObolViewController::hasProgressiveProviders(void) const
{
    return this->d->progressiveProviders.empty() ? FALSE : TRUE;
}

void
BObolViewController::setDefaultProgressiveOptions(
    const BObolProgressiveOptions *options)
{
    BObolLodControlTransitionScope controlTransition(
	this, BOBOL_LOD_CONTROL_TRANSITION_EXTERNAL_INPUT);
    if (options)
	this->d->defaultProgressiveOptions = *options;
    else
	this->d->defaultProgressiveOptions = BObolProgressiveOptions();
    this->markProgressiveWorkPending();
    this->requestLodCapacityRender("progressive-options");
}

const BObolProgressiveOptions &
BObolViewController::getDefaultProgressiveOptions(void) const
{
    return this->d->defaultProgressiveOptions;
}

int
BObolViewController::advanceProgressiveWork(
    const BObolProgressiveOptions *options,
    BObolProgressiveStatus *status)
{
    if (this->hasForegroundActivity()) {
	BObolProgressiveStatus deferredStatus;
	deferredStatus.hasMore = this->hasProgressiveWorkPending();
	if (status)
	    *status = deferredStatus;
	return deferredStatus.hasMore ? 1 : 0;
    }

    BObolLodControlTransitionScope controlTransition(this);
    const uint64_t advanceStarted = this->beginRenderTiming();

    const bool controllerOwnedDefault = options == NULL;
    if (!options)
	options = &this->d->defaultProgressiveOptions;
    BObolProgressiveOptions pacedOptions;
    SbBool terminalModeEntered = FALSE;
    if (controllerOwnedDefault) {
	pacedOptions = *options;
	/* A render initiated by a deterministic caller performs an internal
	 * controller-owned pump before traversing the scene.  Preserve the
	 * explicitly entered terminal mode across that pump; only another explicit
	 * options call may leave it. */
	if (this->d->forceTerminalLodRefinement)
	    pacedOptions.forceTerminalLodRefinement = TRUE;
	pacedOptions.maxProviderMicroseconds =
	    BObolLodAvailabilityScheduler::effectiveMicroseconds(
		options->maxProviderMicroseconds, true,
		this->d->lodInteractionSession.active() != FALSE);
	options = &pacedOptions;
    } else {
	terminalModeEntered =
	    !this->d->forceTerminalLodRefinement &&
	    options->forceTerminalLodRefinement ? TRUE : FALSE;
	const SbBool terminalModeChanged =
	    this->d->forceTerminalLodRefinement !=
	    options->forceTerminalLodRefinement ? TRUE : FALSE;
	this->d->forceTerminalLodRefinement =
	    options->forceTerminalLodRefinement;
	if (terminalModeChanged) {
	    /* The effective physical error target changes without changing the
	     * user's stored LoD policy.  Give that transient mode its own policy
	     * epoch so an already-settled view cannot take the unchanged-signature
	     * fast path and skip the terminal (or restored ordinary) demand pass.
	     * Do not arm a submission cursor directly: the policy may currently be
	     * disabled, in which case no legal consumer exists.  An enabled policy
	     * observes the new epoch and initializes its own cursor below. */
	    this->advanceLodPolicyRevision(
		LodPolicyTransition::PRESERVE_SCALE_DEMAND);
	    this->markProgressiveWorkPending();
	}
    }

    BObolProgressiveStatus localStatus;
    if (terminalModeEntered) {
	/* A deterministic/offline pump asks for the same view-dependent,
	 * pixel-exact terminal cut as an interactive host, but without waiting
	 * through responsiveness debounce tiers.  It also cannot inherit a
	 * temporary interaction/deadline presentation ceiling.  Such a handoff
	 * normally ends by certifying a finite occurrence-local allocation, while
	 * terminal mode deliberately installs an unbounded budget and therefore
	 * never enters retained allocation.  Leaving both policies active creates
	 * a closed no-work loop: the handoff repeatedly requests a certificate
	 * which the terminal budget can never produce.
	 *
	 * This is an entry action, not a mode invariant.  Repeating it on every
	 * host pump manufactures capacity revisions and discards the evidence
	 * needed to finish a finite allocation pass.
	 *
	 * Retire only renderer-local presentation constraints.  Resident PoP
	 * prefixes, occurrence cuts, source coverage, and provider work remain in
	 * place, so terminal refinement still starts from the useful retained
	 * scene and requests only missing suffixes. */
	this->d->lodRefinementNotBeforeMicroseconds = 0;
	this->d->advanceAdmissionRevision(
	    BObolLodAdmissionRevisionDomain::CAPACITY);
	this->d->applyAdmissionEvidenceAction(
	    BObolLodAdmissionPlanner::EvidenceAction::INVALIDATE_CAPACITY_MEASUREMENT);
	this->d->lodPresentationPolicy.cancelHandoff();
	this->d->resetCadPresentationLimits();
	this->d->lodPointQualityPhase.reset();
	this->d->applyAdmissionEvidenceAction(
	    BObolLodAdmissionPlanner::EvidenceAction::RESET_POINT_PROXY);
    }
    this->d->lastLodResultProcessingTimeNanoseconds = 0;
    this->d->lastProgressiveProviderTimeNanoseconds = 0;
    this->d->lastLodSubmissionTimeNanoseconds = 0;

    /* A deadline-interrupted CAD traversal is a closed presentation
     * transaction.  The renderer may have retained a resumable command-plan
     * cursor, so applying a provider batch, worker result, compaction, or cut
     * update here would invalidate work between replay slices.  Keep worker
     * queues bounded by their existing backpressure and let the already
     * requested successor frame commit before publishing more scene state. */
    if (this->d->lodPublicationScheduler.interruptedReplayPending()) {
	localStatus.hasMore = 1;
	/* The host consumes a render edge before traversal.  An abort can then
	 * leave this closed replay transaction pending after that edge has gone,
	 * particularly when a point-calibration transition simultaneously pauses
	 * the retained submission cursor.  Replay ownership is level-triggered:
	 * while no other scene mutation may proceed, its exact successor frame must
	 * remain requested. */
	if (!this->isRenderRequested())
	    this->requestLodCapacityRender("lod-interrupted-presentation-replay");
	this->synchronizeProgressiveWorkPending();
	if (status)
	    *status = localStatus;
	const uint64_t advanceCompleted = this->beginRenderTiming();
	this->d->lastProgressiveAdvanceTimeNanoseconds =
	    advanceCompleted > advanceStarted ?
		advanceCompleted - advanceStarted : 0;
	return 1;
    }

    /* Camera motion keeps a responsive aggregate cut.  A completed scale
     * frame may nevertheless spend one bounded quality step immediately;
     * this keeps continuous zoom progressive rather than magnifying one
     * coarse image until input stops.  Ordinary stable convergence still
     * begins after the 150 ms quiet debounce. */
    if (this->d->lodAutoSubmit && this->d->lodInteractionSession.active()) {
	const int64_t now = bu_gettime();
	/* An unbracketed camera change normally retires its motion-frame latch in
	 * completePresentationBarrier().  A deadline-aborted frame has no such
	 * completion edge, and the renderer may then have no reason to run again.
	 * The progressive timer is the interaction session's remaining scheduler
	 * edge, so let it consume the same bounded timeout before testing
	 * quietReady().  Leaving this transition exclusively in render completion
	 * stranded wheel zoom in DEBOUNCING with an empty renderer queue. */
	(void)this->d->lodInteractionSession.releaseExpiredMotionFrame(
	    now, BObolLodViewDemandPolicy::
		unbracketedQuietDebounceMicroseconds());
	if (this->d->lodViewDemandPolicy.qualityProbePending()) {
	    BObolViewLodState *viewState =
		this->d->viewAttachment->getViewLodState();
	    const int activeMaximum = viewState ?
		viewState->maximumActiveProgressiveCut() : -1;
	    BObolLodViewDemandPolicy::QualityProbeInputs probeInputs;
	    probeInputs.activeMaximum = activeMaximum;
	    probeInputs.presentationCeiling =
		this->d->lodInteractiveProgressiveCeiling;
	    size_t presentedWork = 0;
	    if (viewState && viewState->lastCadPresentationFrameExact() &&
		viewState->lastCadPresentedRenderCost(presentedWork))
		probeInputs.presentedWork = presentedWork;
	    probeInputs.refinementFramePending =
		this->d->lodPresentationTransaction.barrierPending();
	    probeInputs.publicationFramePending =
		this->d->lodPresentationTransaction.publicationFramePending();
	    probeInputs.motionFramePending =
		this->d->lodInteractionSession.settleAfterRenderSerial() != 0;
	    const BObolLodViewDemandPolicy::QualityProbeDecision probe =
		this->d->lodViewDemandPolicy.beginQualityProbe(probeInputs);
	    if (controller_lod_trace_enabled("BOBOL_LOD_TRACE_HEADROOM",
		    this->d->lodViewRevision.value()))
		bu_log("BObol LoD scale probe view=%llu active_max=%d ceiling=%d "
		       "floor=%d limit=%d failed_work=%llu presented_work=%llu "
		       "consumed=%d begin=%d next_ceiling=%d\n",
		       static_cast<unsigned long long>(this->d->lodViewRevision.value()),
		       activeMaximum, probeInputs.presentationCeiling,
		       this->d->lodViewDemandPolicy.qualityFloor(),
		       this->d->lodViewDemandPolicy.qualityCeilingLimit(),
		       static_cast<unsigned long long>(
			   this->d->lodViewDemandPolicy.qualityCeilingFailedWork()),
		       static_cast<unsigned long long>(probeInputs.presentedWork),
		       probe.consumed ? 1 : 0, probe.begin ? 1 : 0,
		       probe.progressiveCeiling);
	    if (probe.begin) {
		/* Offer one useful population per completed-frame witness.  Resident
		 * data may already be much richer, but opening the ceiling directly to
		 * that maximum makes a missed software frame back down through every
		 * ordinal and permits later repaint edges to repeat the staircase. */
		this->d->publishCadProgressiveCeiling(
		    probe.progressiveCeiling);
		this->advanceLodPolicyRevision(
		    LodPolicyTransition::PRESERVE_SCALE_DEMAND);
		this->d->lodFrameBudget.grantDiscreteTrial();
		this->markProgressiveWorkPending();
		this->requestLodCapacityRender("lod-scale-interaction-refine");
	    }
	}
	if (this->d->lodInteractionSession.quietReady(now,
		BObolLodViewDemandPolicy::
		    unbracketedQuietDebounceMicroseconds())) {
	    BObolViewLodState *viewState =
		this->d->viewAttachment->getViewLodState();
	    const bool returnedToStartingScale =
		this->d->lodViewDemandPolicy.interactionScaleChanged() &&
		this->d->lodInteractionSession.returnedToStartScale(
		    this->d->lodViewScaleSignature);
	    const bool scaleChanged =
		this->d->lodViewDemandPolicy.interactionScaleChanged() &&
		!returnedToStartingScale;
	    const bool haveRetainedMeshPayloads =
		this->getActiveLodMeshPayloadCount() > 0;
	    BObolLodPresentationPolicy::RestoreInputs restoreInputs;
	    restoreInputs.orthographic = this->d->activeCamera &&
		this->d->activeCamera->isOfType(
		    SoOrthographicCamera::getClassTypeId());
	    restoreInputs.scaleChanged = scaleChanged;
	    restoreInputs.retainedMeshPayloads = haveRetainedMeshPayloads;
	    restoreInputs.viewEpoch = this->d->lodViewRevision;
	    restoreInputs.population =
		controller_lod_presentation_population(viewState,
		    this->d->lodViewQualityDomainRevision);
	    restoreInputs.currentTargetPixelError =
		this->d->lodTargetPixelError;
	    restoreInputs.currentProgressiveCeiling =
		this->d->lodInteractiveProgressiveCeiling;
	    restoreInputs.currentProgressiveNextFraction = viewState ?
		viewState->cadPresentationProgressiveCutNextFraction() : 0.0f;
	    restoreInputs.currentPointProxyPixelThreshold =
		this->d->lodPresentationPointProxyPixelThreshold;
	    BObolLodViewQualityHistory::Quality recalledViewQuality;
	    BObolLodViewQualityHistory::RecallInputs recallInputs;
	    recallInputs.view = this->d->lodViewSignature.value_or(
		BObolLodViewSnapshot());
	    recallInputs.domainRevision =
		this->d->lodViewQualityDomainRevision;
	    /* History is also useful after resident-memory compaction has reduced
	     * a still-valid scene to proxies.  Source-domain identity proves which
	     * scene the entry belongs to; live provider and memory admission decide
	     * how much of the remembered target can be restored. */
	    recallInputs.sceneAvailable = viewState &&
		this->d->lodViewSignature &&
		(haveRetainedMeshPayloads ||
		 this->getActiveLodCadPayloadCount() > 0 ||
		 !this->d->lodSourceEvidence.submitted().empty());
	    recallInputs.resourcePressure =
		this->d->lodAdmissionEvidence.resources().anyPressure();
	    const bool recalledExactView =
		this->d->lodViewQualityHistory.recall(
		    recallInputs, recalledViewQuality);
	    /* Preserve exact cuts for an orthographic pose-only change.  For every
	     * ready retained handoff, including zoom, begin capacity calibration at
	     * the static deadline so the useful presentation is the lower bound
	     * rather than an avoidable coarse calibration stage. */
	    this->d->lodPublicationScheduler.beginQuietContinuity(
		restoreInputs.orthographic, scaleChanged,
		this->d->lodInteractionSession.startedFromReadyView(),
		haveRetainedMeshPayloads);
	    /* Orthographic depth is irrelevant, but rotation still changes
	     * projected area and silhouette.  Perspective pose and scale changes
	     * can move importance as well.  Finish one exact demand census before
	     * authorizing a single redistribution of the retained scene budget. */
	    const bool importanceCensusRequired =
		!this->d->forceTerminalLodRefinement &&
		this->d->lodInteractionSession.
		    startedFromReadyView() &&
		haveRetainedMeshPayloads;
	    if (this->d->forceTerminalLodRefinement) {
		this->d->lodTargetPixelError =
		    std::min(this->d->lodTargetPixelError, 0.25f);
		restoreInputs.currentTargetPixelError =
		    this->d->lodTargetPixelError;
	    }
	    BObolLodPresentationPolicy::QuietInputs quietInputs;
	    quietInputs.presentation = restoreInputs;
	    quietInputs.unboundedTerminal =
		this->d->forceTerminalLodRefinement != FALSE;
	    if (recalledExactView && !quietInputs.unboundedTerminal) {
		quietInputs.exactView.valid = true;
		quietInputs.exactView.targetPixelError =
		    recalledViewQuality.targetPixelError;
		quietInputs.exactView.progressiveCeiling =
		    recalledViewQuality.progressiveCeiling;
		quietInputs.exactView.progressiveNextFraction =
		    recalledViewQuality.progressiveNextFraction;
		quietInputs.exactView.pointProxyPixelThreshold =
		    recalledViewQuality.pointProxyPixelThreshold;
		quietInputs.exactView.presentedRenderCost =
		    recalledViewQuality.presentedRenderCost;
		quietInputs.exactView.provenRenderCostCapacity =
		    recalledViewQuality.provenRenderCostCapacity;
	    }
	    const BObolLodPresentationPolicy::RestoreDecision restore =
		this->d->lodPresentationPolicy.beginQuiet(quietInputs);
	    if (restore.apply) {
		this->d->lodTargetPixelError = restore.targetPixelError;
		this->d->publishCadPresentationLimits(
		    restore.progressiveCeiling,
		    restore.progressiveNextFraction,
		    restore.pointProxyPixelThreshold);
	    }
	    this->d->lodInteractionSession.finishQuiet();
	    const SbBool completedScaleInteraction =
		this->d->lodViewDemandPolicy.finishQuietInteraction(
		    returnedToStartingScale) ?
		    TRUE : FALSE;
	    /* Motion calibration targets the interactive cadence and may lower the
	     * aggregate allowance behind a renderer-only ceiling.  Stable drawing
	     * uses the quieter cadence; seed its handoff from the last proven scene
	     * budget, not from the transient motion floor.  Genuine quiet-frame
	     * overload evidence may still reduce this restored value. */
	    if (!this->d->forceTerminalLodRefinement &&
		this->d->lodInteractionSession.startCaptured())
		this->d->commitAdmissionPlan(
		    BObolLodAdmissionPlanner::raiseCapacityBudget(
			this->d->lodAdmissionEvidence,
			this->d->lodAdmissionCursor,
			this->d->lodInteractionSession.
			    startStableBudget()));
	    if (restore.restoredExactView)
		this->d->commitAdmissionPlan(
		    BObolLodAdmissionPlanner::raiseCapacityBudget(
			this->d->lodAdmissionEvidence,
			this->d->lodAdmissionCursor,
			restore.provenRenderCostCapacity));
	    this->d->lodInteractionSession.resetStart();
	    this->d->lodFrameBudget.revokeDiscreteTrial();
	    /* A motion ceiling also applies to native progressive wire stored in
	     * the standing CAD assembly.  It has no view-state mesh payload and
	     * therefore no occurrence pass capable of completing the mesh
	     * handoff below.  Restore its stable range directly; the policy
	     * revision already requests the one frame needed to present it. */
	    this->d->applyAdmissionEvidenceAction(
	        BObolLodAdmissionPlanner::EvidenceAction::INVALIDATE_CAPACITY_MEASUREMENT);
	    this->d->applyAdmissionEvidenceAction(
	        BObolLodAdmissionPlanner::EvidenceAction::RESET_CAPACITY_OVERLOAD);
	    this->d->lodPointQualityPhase.reset();
	    if (viewState) {
		this->d->publishCadCameraMotionFrameReuse(FALSE);
		/*
		 * activeFaceCount() is the retained occurrence population, not
		 * necessarily the cut just presented under the motion ceiling.
		 * Promoting the stable budget to that value authorized the hidden
		 * rich population before the first quiet capacity check.  Keep the
		 * measured presentation and reconcile the retained cuts first.
		 */
	    }
	    /* Moving from the responsive pixel target to the stable target is a
	     * continuation of zoom demand, not a new cold-coverage epoch. */
	    /* An importance census is a complete current-view demand pass even
	     * when orthographic pose motion did not change physical mesh demand.
	     * Arm that producer with the obligation: a pending one-shot without a
	     * demand cursor has no transition capable of retiring it. */
	    this->advanceLodPolicyRevision(
		(completedScaleInteraction || importanceCensusRequired) ?
		LodPolicyTransition::PRESERVE_SCALE_DEMAND :
		LodPolicyTransition::ORDINARY);
	    this->d->lodPlanningObligations.setImportanceCensus(
		importanceCensusRequired &&
		this->d->lodViewDemandPolicy.demandRefreshActive());
	} else {
	    /* Keep the host frame pump alive through the idle debounce. */
	    localStatus.hasMore = 1;
	}
    }

    const uint64_t residentConsumerId =
	this->d->residentMeshConsumerId();
    const size_t queuedCompactionResults = this->d->lodService ?
	this->d->lodService->
	    queuedResidentMeshCompactionResultCountForDiagnostics(
		residentConsumerId) : 0;
    if (queuedCompactionResults) {
	if (this->d->lodInteractionSession.active()) {
	    /* Keep the last complete rich generation drawable while the user is
	     * moving.  The bounded completion queue back-pressures compaction
	     * workers until the quiet-view publication phase resumes. */
	    localStatus.hasMore = 1;
	} else {
	    const size_t applyLimit = options->maxLodResults ?
		std::min<size_t>(options->maxLodResults, 1024) : 1024;
	    std::vector<BObolLodResidentCompaction> compacted;
	    this->d->lodService->drainResidentMeshCompactions(
		residentConsumerId, compacted, applyLimit);
	    BObolViewLodState *viewState =
		this->d->viewAttachment->getViewLodState();
	    size_t published = 0;
	    SbBool allocationInvalidated = FALSE;
	    if (viewState) {
		for (const BObolLodResidentCompaction &result : compacted) {
		    const BObolViewLodState::ResidentMeshCompactionAdoption
			adoption =
			    viewState->applyResidentMeshCompaction(result);
		    published += adoption.publishedSourceCount;
		    allocationInvalidated = allocationInvalidated ||
			adoption.allocationInvalidated;
		}
	    }
	    localStatus.lodResultsProcessed += compacted.size();
	    localStatus.lodResultsApplied += published;
	    if (published && !allocationInvalidated) {
		/* The visible cuts are unchanged, but the retained CAD nodes must
		 * adopt the compact backing before the superseded arrays can be
		 * released.  This is a maintenance presentation, not new capacity
		 * evidence and not foreground convergence work. */
		this->requestPresentationRender("lod-resident-compaction");
	    }
	    if (allocationInvalidated) {
		/* Compaction normally changes only the resident backing store.  If
		 * it did retire geometry required by the allocated presentation,
		 * create one explicit repair successor rather than leaving an
		 * invalid certificate with no producer. */
		this->d->requestRetainedReallocation();
		this->d->rewindLodSubmissionCursor();
		this->d->lodSubmissionPass.beginFresh();
		this->d->resetRetainedPassAnnotations();
		this->markProgressiveWorkPending();
		localStatus.changed = 1;
		localStatus.hasMore = 1;
	    }
	    if (this->d->lodService->
		    queuedResidentMeshCompactionResultCountForDiagnostics(
			residentConsumerId) > 0)
		localStatus.hasMore = 1;
	}
    }

    /* Resident compaction may replace immutable backing while preserving the
     * exact active cuts.  The retained framebuffer is still current in that
     * case, so do not turn this background memory operation into a capacity
     * sample.  An invalidated allocation starts its own typed repair pass;
     * drawable result/provider publication is handled below. */
    const size_t queuedLodResults = this->d->lodService ?
	this->d->lodService->queuedResultCountForGeneration(
	    this->d->lodActiveGeneration) : 0;
    const SbBool havePendingLodResults =
	queuedLodResults > 0 ? TRUE : FALSE;
    const SbBool holdRicherResultsDuringInteraction =
	havePendingLodResults && this->d->lodInteractionSession.active() &&
	!this->d->lodViewDemandPolicy.interactionScaleChanged() &&
	this->d->lodCoveragePolicy.coverageComplete() &&
	this->getActiveLodMeshPayloadCount() > 0;
    if (holdRicherResultsDuringInteraction) {
	/*
	 * Worker-produced arrays are immutable and the result queue is bounded
	 * and coalescing (currently 2048 slots).  Keeping richer generations
	 * there preserves the renderer's last prepared generation during
	 * pose-only camera input.  Scale-changing input is different: zoom must
	 * publish newly loaded suffixes as bounded result waves so detail improves
	 * under the pointer rather than only after the quiet debounce.  Coverage
	 * is reset on every view revision, so a newly exposed box-only leaf is
	 * never held behind this optimization.
	 */
	localStatus.hasMore = 1;
    } else if (havePendingLodResults) {
	/* Publish immutable worker results into the retained scene as soon as an
	 * owner-thread slice is available.  BObolLodPresentationTransaction, not
	 * the result queue, owns visual batching: it lets independent asset results
	 * accumulate behind one bounded frame deadline while preserving an
	 * immediate first-useful and final-stream presentation.
	 *
	 * Delaying both result application and presentation by the same adaptive
	 * interval made the first applied result immediately request a frame.  On a
	 * many-leaf scene that transferred host ownership to a costly traversal
	 * after each worker-width result wave and starved the remaining submission
	 * cursor.  Applying now changes no displayed pixels until the transaction
	 * requests its frame, but it frees result capacity and allows unrelated
	 * missing meshes to join that frame. */
	const uint64_t resultStarted = this->beginRenderTiming();
	(void)this->processPendingLodResults(options->maxLodResults,
	    options->maxLodApplyMicroseconds);
	const uint64_t resultCompleted = this->beginRenderTiming();
	this->d->lastLodResultProcessingTimeNanoseconds =
	    resultCompleted > resultStarted ? resultCompleted - resultStarted : 0;
	localStatus.lodResultsProcessed += this->d->lastLodResultCount;
	localStatus.lodResultsApplied += this->d->lastLodAppliedResultCount;
	if (this->d->lastLodAppliedResultCount > 0)
	    localStatus.changed = 1;
	if (!this->d->lodService ||
	    this->d->lodService->queuedResultCountForGeneration(
		this->d->lodActiveGeneration) == 0) {
	    this->d->lodAvailabilityLedger.clearFirstResultReady();
	    /* A result can race the empty observation without producing another
	     * empty->non-empty callback.  Recheck after clearing and install a
	     * fresh age origin if necessary. */
	    if (this->d->lodService &&
		this->d->lodService->queuedResultCountForGeneration(
		    this->d->lodActiveGeneration) > 0) {
		this->d->lodAvailabilityLedger.noteResultQueueReady(bu_gettime());
	    }
	}
    }

    const size_t priorProviderPendingCount =
	this->d->lodAvailabilityLedger.providerPendingCount();
    SbBool providerPresentationChanged = FALSE;
    SbBool providerAvailabilityChanged = FALSE;
    size_t providerLimit = options->maxProviders;
    size_t providerIndex = 0;
    size_t providerPendingCount = 0;
    const uint64_t providerStarted = this->beginRenderTiming();
    for (BObolProgressiveProviderRecord &record :
	 this->d->progressiveProviders) {
	if (!record.callback)
	    continue;
	if (providerLimit && providerIndex >= providerLimit) {
	    providerPendingCount +=
		this->d->progressiveProviders.size() - providerIndex;
	    localStatus.hasMore = 1;
	    break;
	}

	BObolProgressiveStatus providerStatus;
	providerStatus.providerCount = 1;
	int providerRet = (*record.callback)(this, record.userData, options,
			 &providerStatus);
	if (providerRet > 0) {
	    providerStatus.providerAdvanced++;
	} else if (providerRet < 0) {
	    providerStatus.hasMore = 0;
	}
	record.sourcePreparationCompletedUnits =
	    providerStatus.sourcePreparationCompletedUnits;
	record.sourcePreparationTotalUnits =
	    providerStatus.sourcePreparationTotalUnits;
	controller_accumulate_progressive_status(localStatus,
		providerStatus);
	if (providerStatus.sourceAvailabilityChanged)
	    providerAvailabilityChanged = TRUE;
	if (providerStatus.changed) {
	    providerPresentationChanged = TRUE;
	    /*
	     * A provider mutation is already installed in the retained scene, but
	     * it does not require one presentation per bounded merge slice.  Feed
	     * it through the same owner-thread publication gate as immutable LoD
	     * results.  The host's independent progressive timer keeps draining
	     * providers while this gate coalesces several cheap mutations into one
	     * frame.  A standing render request (notably provider registration)
	     * still presents the first useful batch immediately, and the idle edge
	     * below publishes the last batch without waiting for the deadline.
	     */
	    this->d->lodPresentationTransaction.noteApplied(1, bu_gettime(),
		this->d->lodViewRevision.value(),
		this->d->lodPolicyRevision.value());
	}
	if (providerStatus.hasMore)
	    providerPendingCount++;
	providerIndex++;
    }
    this->d->lodAvailabilityLedger.setProviderPendingCount(
	providerPendingCount);
    const bool providerSettledEdge =
	priorProviderPendingCount > 0 && providerPendingCount == 0;
    const bool releasedProviderParkedDemand =
	(providerAvailabilityChanged || providerSettledEdge) &&
	this->d->lodCoveragePolicy.releaseProviderParkedDemandCensus();
    if (providerAvailabilityChanged) {
	/* The formal availability epoch advances when a producer publishes new
	 * source representations, not merely when its pending count changes.
	 * Without this edge, a finite stream alternates Availability and
	 * Publication under one semantic tuple and is observationally identical
	 * to a nonprogress control loop.  Coalesce all providers in this bounded
	 * pass into one epoch so large streams do not multiply invalidations. */
	this->d->advanceAdmissionRevision(
	    BObolLodAdmissionRevisionDomain::AVAILABILITY);
    }

    /* A producer may publish its final geometry in one pass and retire its
     * staging lease in a later no-op pass.  That pending->settled edge can be
     * the last missing premise for terminal structural repair and exact-view
     * history.  Re-evaluate it here when the current pass did not mutate the
     * scene; a mutating pass first needs the ordinary requested presentation
     * to establish an exact completed-frame witness.  Without this edge the
     * host can correctly observe no more background work and go idle while
     * the last proven presentation still contains boxes. */
    if (providerSettledEdge && !providerPresentationChanged)
	this->advanceStableLodReducerIfReady();
    if (releasedProviderParkedDemand && providerSettledEdge &&
	!this->d->lodStructuralRepair.active() &&
	!this->d->lodSubmissionPass.active() && !this->isRenderRequested()) {
	/* The terminal provider edge may reveal that the saved framebuffer is
	 * not yet exact enough for structural reduction.  Restore the parked
	 * dense census as the sole fallback owner in that case. */
	this->d->rewindLodSubmissionCursor();
	this->d->lodSubmissionPass.beginFresh();
	this->d->resetRetainedPassAnnotations();
	this->markProgressiveWorkPending();
    }
    const uint64_t providerCompleted = this->beginRenderTiming();
    this->d->lastProgressiveProviderTimeNanoseconds =
	providerCompleted > providerStarted ?
	providerCompleted - providerStarted : 0;

    /* Providers publish the latest compact occurrences and their source-mesh
     * requests during this pump.  Submit view demand afterward so a provider
     * that completes in one pass cannot leave a newly published model at its
     * boxes forever simply because there is no reason to schedule a second
     * pass. */
    struct bv_lod_policy lodPolicy;
    bv_lod_policy_init(&lodPolicy);
    this->d->viewAttachment->getLodPolicy(&lodPolicy);
    const bool automaticLod =
	this->automaticLodControlEnabled() != FALSE && this->d->lodService;
    this->d->lodCoveragePolicy.setRequired(automaticLod);
    /* An exact census may be paused while pose-only input reuses the retained
     * framebuffer, or while a stronger presentation owner completes.  Once
     * the view is quiet and the database producer has closed, an active census
     * must own a bounded submission cursor.  Re-arm that level-triggered
     * producer rather than relying on another camera or source edge. */
    if (automaticLod && this->d->lodCoveragePolicy.shouldResumeSubmission(
	    this->d->lodInteractionSession.active() != FALSE,
	    this->d->lodSubmissionPass.active(), providerPendingCount > 0)) {
	this->d->rewindLodSubmissionCursor();
	this->d->lodCoveragePolicy.clearPassCounters();
	this->d->lodSubmissionPass.beginFresh();
	this->markProgressiveWorkPending();
    }
    if (automaticLod) {
	const uint64_t admissionRevision =
	    this->d->lodService->residentMeshAdmissionRevision();
	const uint64_t observedAdmissionRevision =
	    this->d->lodResidentAdmissionRevision.load(
		std::memory_order_acquire);
	BObolViewLodState *viewState =
	    this->d->viewAttachment->getViewLodState();
	const bool admissionRevisionChanged =
	    observedAdmissionRevision != 0 &&
	    admissionRevision != observedAdmissionRevision;
	/* A compaction worker can advance the service epoch before the owner
	 * adopts the result which records the corresponding memory denial.  The
	 * edge is then already consumed when that older denial becomes visible.
	 * Keep compact CAD recovery level-triggered by the retained denial epoch;
	 * consult legacy direct shapes only on a genuine service edge. */
	const bool staleCadMemoryDenial = viewState &&
	    viewState->hasRetriableMemoryLimitedCadPayload(admissionRevision);
	const bool retryableMemoryDenial = staleCadMemoryDenial ||
	    (admissionRevisionChanged && viewState &&
	     viewState->hasRetriableMemoryLimitedPayload(admissionRevision));
	/* A stale level remains visible until its retry result is adopted.  Once
	 * the original task/result wave is quiet it is safe to start exactly one
	 * sparse retry pass; pending service work prevents repeated rescans while
	 * that retry is in flight. */
	const BObolLodGenerationWorkStatus generationWork =
	    this->d->lodService->generationWorkStatus(
		this->d->lodActiveGeneration);
	const bool serviceWorkQuiescent = generationWork.isIdle();
	/* A resident drain owns the population until its compaction/application
	 * transaction retires.  Starting the sparse retry during that interval
	 * makes the submit action correctly suppress growth but incorrectly spends
	 * the capacity epoch's one retry token.  Leave the stale denial
	 * level-triggered; drain completion supplies the next owner-thread pump. */
	const bool residencyDrainActive =
	    this->d->lodAvailabilityLedger.residencyDrainActive();
	const bool presentationBarrierPending =
	    this->d->lodPresentationTransaction.barrierPending();
	const bool retryMayStart = !residencyDrainActive &&
	    !presentationBarrierPending &&
	    (admissionRevisionChanged || serviceWorkQuiescent);
	const bool retryNotAttempted = admissionRevision !=
	    this->d->lodResidentAdmissionRetryRevision;
	if (getenv("BOBOL_LOD_TRACE_COMPACTION") &&
	    (admissionRevisionChanged || staleCadMemoryDenial))
	    bu_log("BObol resident admission observation service=%llu "
		   "observed=%llu edge=%d stale_cad=%d retryable=%d "
		   "quiescent=%d drain=%d barrier=%d submission=%d coverage=%d "
		   "obligation=%d\n",
		   static_cast<unsigned long long>(admissionRevision),
		   static_cast<unsigned long long>(
		       observedAdmissionRevision),
		   admissionRevisionChanged ? 1 : 0,
		   staleCadMemoryDenial ? 1 : 0,
		   retryableMemoryDenial ? 1 : 0,
		   serviceWorkQuiescent ? 1 : 0,
		   residencyDrainActive ? 1 : 0,
		   presentationBarrierPending ? 1 : 0,
		   this->d->lodSubmissionPass.active() ? 1 : 0,
		   this->d->lodCoveragePolicy.effectiveComplete() ? 1 : 0,
		   this->d->lodPlanningObligations.
		       residentAdmissionRetryPending() ? 1 : 0);
	if (retryableMemoryDenial && retryMayStart && retryNotAttempted &&
	    !this->d->lodSubmissionPass.active()) {
	    this->d->advanceAdmissionRevision(
		BObolLodAdmissionRevisionDomain::AVAILABILITY);
	    this->d->rewindLodSubmissionCursor();
	    this->d->lodPlanningObligations.setResidentAdmissionRetry(
		this->d->lodCoveragePolicy.effectiveComplete());
	    this->d->lodSubmissionPass.beginFresh();
	    this->d->lodResidentAdmissionRetryRevision = admissionRevision;
	    if (getenv("BOBOL_LOD_TRACE_COMPACTION"))
		bu_log("BObol resident admission retry started service=%llu\n",
		       static_cast<unsigned long long>(admissionRevision));
	    this->markProgressiveWorkPending();
	}
	/* This is an observation cursor, not the retry proof.  The retained
	 * payload-revision map above keeps a missed edge actionable. */
	this->d->lodResidentAdmissionRevision.store(
	    admissionRevision, std::memory_order_release);
    }
    this->scheduleResidentGrowthReallocationIfReady();
    /* A bounded search in ALLOCATING has no framebuffer to measure yet.  Its
     * immutable certificate is a level-triggered producer obligation: rebuild
     * the retained-allocation cursor before weaker point or handoff phases can
     * pause admission. */
    (void)this->scheduleCapacityCandidateAllocationIfReady();
    /* Recovery can become enabled when its final capacity or handoff owner
     * retires without requesting another frame.  Treat the typed phase as a
     * level-triggered obligation so an idle renderer cannot strand it. */
    (void)this->completePointTriangleRecoveryIfReady();
    const int64_t refinementNow = bu_gettime();
    const bool refinementCooling =
	!options->forceTerminalLodRefinement &&
	this->d->lodRefinementNotBeforeMicroseconds > refinementNow &&
	!this->d->lodInteractionSession.active() && !localStatus.changed;
    if (refinementCooling)
	localStatus.hasMore = 1;
    else if (this->d->lodRefinementNotBeforeMicroseconds > 0 &&
	     refinementNow >=
		this->d->lodRefinementNotBeforeMicroseconds)
	this->d->lodRefinementNotBeforeMicroseconds = 0;

    if (automaticLod && !refinementCooling) {
	const uint64_t submissionStarted = this->beginRenderTiming();
	(void)this->submitLodRequestsIfNeeded();
	/* A residency-drain cursor can retire in submitLodRequestsIfNeeded().
	 * Reevaluate its level-triggered handoff before deciding whether this pump
	 * has more work; otherwise no task, result, frame, or cursor may remain to
	 * wake the one retained reallocation which consumes the resident-growth
	 * debt. */
	this->scheduleResidentGrowthReallocationIfReady();
	const uint64_t submissionCompleted = this->beginRenderTiming();
	this->d->lastLodSubmissionTimeNanoseconds =
	    submissionCompleted > submissionStarted ?
	    submissionCompleted - submissionStarted : 0;
	/* A bounded compact-entry scan can have no worker tasks or results at
	 * the boundary between two chunks.  The submission cursor itself is
	 * pending work and must keep the frame pump alive.  Relying on
	 * submitLodRequests() calling markProgressiveWorkPending() is not
	 * sufficient: the status-based epilogue below otherwise clears that
	 * latch in the same advance.  The resulting scene refines only when an
	 * unrelated paint, checkpoint, or input event happens to arrive. */
	if (this->d->lodSubmissionPass.active())
	    localStatus.hasMore = 1;
	/* A capacity edge observed during an in-flight complete pass is
	 * deliberately coalesced rather than resetting that cursor.  If the pass
	 * completed in this same pump, retain one timer edge so the next pump can
	 * consume the newest admission revision and construct its sparse retry
	 * frontier. */
	if (this->d->lodService &&
	    this->d->lodService->residentMeshAdmissionRevision() !=
		this->d->lodResidentAdmissionRevision.load(
		    std::memory_order_acquire))
	    localStatus.hasMore = 1;
	/* A budget-limited quiet cut may intentionally request one unchanged
	 * frame to improve its throughput estimate.  Keep the host pump alive
	 * until completeRenderTiming() turns that presented probe into a new
	 * admission pass. */
	if (this->d->lodAdmissionEvidence.capacity().capacityTransactionPending())
	    localStatus.hasMore = 1;
    }

    /* Provider status describes database streaming.  Mesh refinement runs on
     * the controller-owned service and is independent of any one provider, so
     * sample it here.  Previously these fields remained zero and the common
     * host pump could declare a frame stable while a PoP task was still
     * queued or running. */
    BObolLodGenerationWorkStatus generationWork;
    if (this->d->lodService) {
	generationWork = this->d->lodService->generationWorkStatus(
	    this->d->lodActiveGeneration);
	localStatus.pendingTasks += generationWork.pendingTasks;
	localStatus.pendingTasks += generationWork.delayedTasks;
	localStatus.inFlight += generationWork.executingTasks;
	localStatus.queuedResults += generationWork.queuedResults;
	localStatus.queuedCacheWrites += generationWork.queuedCacheWrites;
	/* Resident compaction planning is owner-thread work scoped to one view.
	 * lodCompactionPolicy below owns this controller's plan, and completed
	 * worker results wake only consumers which receive them.  The service's
	 * aggregate diagnostic also includes plans belonging to inactive sibling
	 * views; treating it as this controller's task kept an otherwise terminal
	 * view pumping forever while no local transition could retire that work. */
	localStatus.queuedResults +=
	    this->d->lodService->
		queuedResidentMeshCompactionResultCountForDiagnostics(
		    residentConsumerId);
    }

    const int pending_service_work =
	(localStatus.pendingTasks > 0 || localStatus.inFlight > 0 ||
	 localStatus.queuedResults > 0 || localStatus.queuedCacheWrites > 0) ?
	1 : 0;
    if (pending_service_work)
	localStatus.hasMore = 1;
    const int pending_lod_realization_work =
	this->d->lodService && !generationWork.isIdle() ? 1 : 0;

    /* Refinement and reclamation are separate phases.  A quiet view first
     * reaches its fast 1 px display target and may then enter the bounded
     * subpixel tiers when exact timing and memory witnesses prove sufficient
     * headroom.  Only after that terminal quality decision and a longer quiet
     * interval do we replace this consumer's complete demand snapshot and
     * trim shared CPU prefixes to the aggregate maximum. */
    const int64_t compactionNow = bu_gettime();
    BObolLodCompactionPolicy::Inputs compactionInputs;
    compactionInputs.automatic = automaticLod;
    compactionInputs.interactive = this->d->lodInteractionSession.active() != FALSE;
    compactionInputs.coverageRequired =
	lodPolicy.policy != BV_LOD_OFF && lodPolicy.mesh_enabled;
    compactionInputs.coverageComplete =
	this->d->lodCoveragePolicy.coverageComplete();
    compactionInputs.coverageProgressPending = localStatus.hasMore != 0;
    compactionInputs.settlingPending =
	compactionInputs.coverageRequired &&
	(this->d->lodCoveragePolicy.active() ||
	 this->d->lodViewDemandPolicy.demandRefreshActive() ||
	 this->d->lodSubmissionPass.rescanPending() ||
	 this->d->lodRetainedPass.refinementPending() ||
	 this->d->lodRetainedPass.residencyPending() ||
	 this->d->lodAdmissionEvidence.capacity().capacityTransactionPending() ||
	 this->d->lodPresentationPolicy.handoffPending() ||
	 this->d->lodPresentationTransaction.barrierPending() ||
	 this->d->lodPresentationTransaction.publicationPending() ||
	 this->d->lodPublicationScheduler.pointAdmissionFramePending() ||
	 this->d->lodPointQualityPhase.pending() ||
	 this->d->lodAvailabilityLedger.residentGrowthPending() ||
	 this->d->lodAdmissionEvidence.headroom().retryPending());
    compactionInputs.nowMicroseconds = compactionNow;
    compactionInputs.realizationPending =
	pending_lod_realization_work != 0;
    compactionInputs.submissionPending =
	this->d->lodSubmissionPass.active() != FALSE;
    compactionInputs.serviceAvailable = this->d->lodService != NULL;
    compactionInputs.residentDataAvailable = this->d->lodService &&
	this->d->lodService->residentMeshBytesForDiagnostics() > 0;
    const BObolLodCompactionPolicy::Decision compactionDecision =
	this->d->lodCompactionPolicy.decide(compactionInputs);
    if (getenv("BOBOL_LOD_TRACE_COMPACTION") &&
	this->d->lodCompactionPolicy.pending()) {
	static std::atomic<unsigned int> compactionAdmissionTraceCount(0);
	const unsigned int traceIndex =
	    compactionAdmissionTraceCount.fetch_add(1);
	if (traceIndex < 256)
	    bu_log("BObol resident compaction admission=%u keep_pump=%d "
		   "now=%lld deadline=%lld interactive=%d coverage=%d/%d "
		   "progress=%d settling=%d realization=%d submission=%d "
		   "service=%d planning=%d demand_revision=%llu\n",
		   static_cast<unsigned int>(compactionDecision.admission),
		   compactionDecision.keepPumpAlive ? 1 : 0,
		   static_cast<long long>(compactionInputs.nowMicroseconds),
		   static_cast<long long>(
		       this->d->lodCompactionPolicy.deadlineMicroseconds()),
		   compactionInputs.interactive ? 1 : 0,
		   compactionInputs.coverageComplete ? 1 : 0,
		   compactionInputs.coverageRequired ? 1 : 0,
		   compactionInputs.coverageProgressPending ? 1 : 0,
		   compactionInputs.settlingPending ? 1 : 0,
		   compactionInputs.realizationPending ? 1 : 0,
		   compactionInputs.submissionPending ? 1 : 0,
		   compactionInputs.serviceAvailable ? 1 : 0,
		   this->d->lodCompactionPolicy.planning() ? 1 : 0,
		   static_cast<unsigned long long>(
		       this->d->lodCompactionPolicy.demandRevision()));
    }
    if (compactionDecision.retiredRequest &&
	this->d->lodAdmissionEvidence.resources().recoveryPending()) {
	/* The coverage producer disappeared (source erase, cancellation, LoD
	 * disable, or empty view).  Retiring compaction is the complete response
	 * to this pressure revision; leaving the resource edge unacknowledged
	 * otherwise advertises background work with no task, cursor, timer, or
	 * frame capable of discharging it. */
	this->d->applyAdmissionEvidenceAction(
	    BObolLodAdmissionPlanner::EvidenceAction::MARK_RESOURCE_RECOVERY_HANDLED);
    }
    if (compactionDecision.keepPumpAlive)
	localStatus.hasMore = 1;
    if (compactionDecision.admission ==
	BObolLodCompactionPolicy::Admission::PLAN) {
	    std::vector<BObolLodResidentDemand> demands;
	    BObolViewLodState *viewState =
		this->d->viewAttachment->getViewLodState();
	    const uint64_t demandRevision = viewState ?
		viewState->residentMeshDemandRevision() :
		this->d->lodViewRevision.value();
	    const SbBool continuePlanning =
		this->d->lodCompactionPolicy.continues(demandRevision) ?
		    TRUE : FALSE;
	    if (viewState && !continuePlanning)
		viewState->residentMeshDemands(demands);
	    SbBool planningComplete = FALSE;
	    const size_t queued =
		this->d->lodService->scheduleResidentMeshCompaction(
		    residentConsumerId,
		    demandRevision, demands,
		    &planningComplete);
	    this->d->lodCompactionPolicy.finishPlanning(
		planningComplete != FALSE, demandRevision, bu_gettime());
	    if (planningComplete &&
		this->d->lodAdmissionEvidence.resources().recoveryPending()) {
		/* One complete demand snapshot has now been admitted to the
		 * worker service for this pressure edge.  Persistent pressure can
		 * legitimately describe a visible working set larger than the
		 * configured limit; do not reschedule the identical compaction on
		 * every frame.  A falling/rising completed-frame edge starts a new
		 * recovery revision. */
		this->d->applyAdmissionEvidenceAction(
		    BObolLodAdmissionPlanner::EvidenceAction::MARK_RESOURCE_RECOVERY_HANDLED);
	    }
	    if (queued || !planningComplete)
		localStatus.hasMore = 1;
    }

    BObolLodPresentationTransaction::Inputs publicationInputs;
    publicationInputs.nowMicroseconds = bu_gettime();
    publicationInputs.observedRenderNanoseconds = std::max(
	this->d->lastSceneRenderTimeNanoseconds,
	this->d->lastRenderTimeNanoseconds);
    publicationInputs.interactive = this->d->lodInteractionSession.active() != FALSE;
    const BObolLodGenerationWorkStatus publicationGenerationWork =
	this->d->lodService ?
	    this->d->lodService->generationWorkStatus(
		this->d->lodActiveGeneration) :
	    BObolLodGenerationWorkStatus();
    const bool publicationServiceProducer =
	publicationGenerationWork.hasResultWork();
    const bool publicationSubmissionPaused =
	BObolLodAdmissionPlanner::presentationPausesSubmission(
	    this->d->lodPublicationScheduler.pointAdmissionFramePending(),
	    this->d->lodPointQualityPhase.presentationPending(),
	    this->d->lodAdmissionEvidence.capacity().capacityAllocationPending(),
	    this->d->lodAdmissionEvidence.capacity().presentationFramePending(),
	    this->d->lodAdmissionEvidence.headroom().retryPending(),
	    controller_has_cad_presentation(this->d->viewAttachment));
    publicationInputs.streamIdle =
	!BObolLodProducerPolicy::canProduceGeometry(
	    this->d->lodSubmissionPass.active() != FALSE,
	    publicationSubmissionPaused,
	    providerPendingCount > 0, publicationServiceProducer);
    const BObolLodPresentationTransaction::Decision publicationDecision =
	this->d->lodPresentationTransaction.decide(publicationInputs);
    if (publicationDecision.keepPumpAlive)
	localStatus.hasMore = 1;
    if (publicationDecision.requestFrame) {
	/* The transaction remains unfinished for the caller even though host
	 * ownership transfers from PUMP to the requested RENDER below. */
	localStatus.hasMore = 1;
	this->requestLodCapacityRender("lod-result-batch");
	if (this->d->lodPresentationTransaction.barrierPending())
	    this->scheduleLodRefinementFrame("lod-result-batch");
    }

    /*
     * A refinement/calibration barrier is, by definition, waiting for a
     * completed presentation.  Result publication and Qt paint coalescing
     * can consume the request which originally installed the barrier before
     * the barrier's target render serial is reached.  Never allow that state
     * to advertise an idle pump with no frame request: reasserting the edge
     * is idempotent, and requestLodCapacityRender() wakes the host only on false->true.
     */
    if (this->hasPendingLodRefinementFrame()) {
	/* hasMore describes the unfinished progressive transaction to callers;
	 * the host PUMP level is synchronized separately below and transfers to
	 * RENDER once the frame request owns this debt. */
	localStatus.hasMore = 1;
	const SbBool exactFrameRequestPending =
	    this->d->exactPresentationFrameRequestPending() ? TRUE : FALSE;
	const SbBool nonExactFramePending =
	    this->d->lodPresentationTransaction.barrierPending() ||
	    this->d->lodAdmissionEvidence.capacity().presentationFramePending() ||
	    this->d->lodPresentationPolicy.handoffPresentationPending() ||
	    this->d->lodPublicationScheduler.pointAdmissionFramePending() ||
	    this->d->lodPointQualityPhase.presentationPending() ||
	    this->d->lodAdmissionEvidence.headroom().retryPending();
	/* A partial result installs its presentation barrier as soon as its
	 * immutable binding is applied, but sparse publication deliberately does
	 * not request that frame until the batch deadline.  Treating the barrier
	 * itself as a due frame collapses every batch to one result and restores
	 * the expensive whole-scene repaint stream this policy exists to avoid.
	 * The publication timer remains the liveness witness until decide()
	 * atomically replaces it with framePending(). */
	const SbBool publicationDeadlinePending =
	    this->d->lodPresentationTransaction.barrierPending() &&
	    this->d->lodPresentationTransaction.publicationAwaitingFrameRequest();
	/* Point aggregation calibration may remain logically pending while a
	 * source/result wave is still changing the population.  Those producers
	 * own their publication frames; forcing an additional unchanged render on
	 * each progressive timer tick serializes realization behind rasterization.
	 * When they become quiet, the still-pending latch reaches this branch on
	 * the next pump and requests its one explicit reusable replay. */
	const SbBool pointCalibrationPending =
	    this->d->lodPointQualityPhase.presentationPending();
	BObolLodAdmissionPlanner::PointCalibrationProducerInputs producerInputs;
	producerInputs.submissionPending =
	    this->d->lodSubmissionPass.active() != FALSE;
	producerInputs.discoveryCalibrationPending =
	    this->d->lodPublicationScheduler.pointAdmissionFramePending();
	producerInputs.stableCalibrationPending =
	    this->d->lodPointQualityPhase.presentationPending();
	producerInputs.capacityAllocationPending =
	    this->d->lodAdmissionEvidence.capacity().capacityAllocationPending();
	producerInputs.capacitySamplePending =
	    this->d->lodAdmissionEvidence.capacity().presentationFramePending();
	producerInputs.headroomProbePending =
	    this->d->lodAdmissionEvidence.headroom().retryPending();
	producerInputs.stablePresentationAvailable =
	    controller_has_cad_presentation(this->d->viewAttachment);
	producerInputs.providerPending = providerPendingCount > 0;
	producerInputs.servicePending = pending_service_work != 0;
	producerInputs.publicationAwaitingFrameRequest =
	    this->d->lodPresentationTransaction.
		publicationAwaitingFrameRequest();
	const SbBool pointCalibrationProducerOwnsFrame =
	    BObolLodAdmissionPlanner::pointProducerOwnsCalibrationFrame(
		producerInputs) ? TRUE : FALSE;
	const SbBool nonExactFrameRequestDue = nonExactFramePending &&
	    !publicationDeadlinePending &&
	    !(pointCalibrationPending &&
	      pointCalibrationProducerOwnsFrame);
	/* An exact request must pass through the render-request reducer even when
	 * a host render is already standing.  The call then coalesces without
	 * another wakeup while attaching the newly superseded exact-frame debt to
	 * that request.  Exactness is a presentation ordering requirement, not
	 * renderer-capacity evidence; only LoD-owned non-exact barriers request a
	 * capacity sample. */
    if (exactFrameRequestPending) {
	if (nonExactFramePending)
	    this->requestLodPresentationRender("lod-refinement-pending");
	else
	    this->requestPresentationRender("lod-refinement-pending");
    } else if (nonExactFrameRequestDue && !this->isRenderRequested()) {
	this->requestLodCapacityRender("lod-refinement-pending");
    }
    }
    if (this->scheduleCapacityCandidateAllocationIfReady())
	localStatus.hasMore = 1;
    if (this->schedulePendingLodHandoffAllocationIfReady())
	localStatus.hasMore = 1;
    this->synchronizeProgressiveWorkPending();

    /* Pending background work needs a host timer, not a duplicate render of
     * unchanged pixels.  This distinction is especially important for
     * OSMesa, where merely repainting a multi-million-triangle stable cut can
     * consume seconds.  The Qt host pumps pending work independently and
     * actual result/cut changes install their own render requests. */
    if (localStatus.changed &&
	this->d->lodPresentationTransaction.publicationFramePending())
	this->requestLodCapacityRender("progressive-update");

    if (status)
	*status = localStatus;

    const uint64_t advanceCompleted = this->beginRenderTiming();
    this->d->lastProgressiveAdvanceTimeNanoseconds =
	advanceCompleted > advanceStarted ? advanceCompleted - advanceStarted : 0;
    return (localStatus.changed || localStatus.hasMore) ? 1 : 0;
}

void
BObolViewController::markProgressiveWorkPending(void)
{
    /* Result-ready and host-wakeup edges may arrive on a worker thread.  They
     * must only publish the atomic event kind and the mutex-protected PUMP
     * level: full transition capture walks Coin scene state and belongs to
     * the owner thread.  The next owner-thread transition (or journal drain)
     * records the pending producer edge.  Keeping this path tail-only after
     * notifyFrameRequest() also lets endpoint teardown safely release an
     * owned controller as soon as its in-flight callback has returned. */
    this->d->lodControlPendingExternalEvent.store(
	BOBOL_LOD_CONTROL_TRANSITION_PRODUCER_PROGRESS,
	std::memory_order_release);
    this->publishProgressiveWorkPending();
}

void
BObolViewController::notifyProgressiveSourceInputsChanged(void)
{
    /* The application has already committed its source journal before it can
     * notify the controller.  Publish the corresponding admission revision
     * before opening the trace scope, and label that pre-entry state delta as
     * the external event.  This makes journal mutation + revision one semantic
     * edge to observers instead of exposing a transient nonterminal state in
     * the preceding revision. */
    this->d->lodControlPendingExternalEvent.store(
	BOBOL_LOD_CONTROL_TRANSITION_EXTERNAL_INPUT,
	std::memory_order_release);
    /* Scene edits still change retained presentation and error outcomes with
     * automatic LoD disabled.  Trace their publication without admitting
     * automatic planning work. */
    const SbBool changed = this->automaticLodControlEnabled() &&
	this->publishPendingLodSourceRevision();
    BObolLodControlTransitionScope controlTransition(
	this, BOBOL_LOD_CONTROL_TRANSITION_EXTERNAL_INPUT);
    if (!changed)
	return;
    this->d->lodPresentationTransaction.noteApplied(1, bu_gettime(),
	this->d->lodViewRevision.value(),
	this->d->lodPolicyRevision.value());
    this->publishProgressiveWorkPending();
}

void
BObolViewController::beginCadPresentationRepairPass(void)
{
    this->d->rewindLodSubmissionCursor();
    this->d->lodSubmissionDelta.reset();
    this->d->resetRetainedPassAnnotations();
    this->d->lodSubmissionIntent.configure(true, false);
    this->d->lodSubmissionIntent.setPresentationRepair(true);
    this->d->lodSubmissionPass.beginFresh();
    this->markProgressiveWorkPending();
}

void
BObolViewController::publishProgressiveWorkPending(void)
{
    this->publishProgressiveWorkPending(TRUE);
}

void
BObolViewController::publishProgressiveWorkPending(SbBool notifyEndpoint)
{
    SbBool wakeEndpoint = FALSE;
    {
	std::lock_guard<std::mutex> lock(this->d->renderRequestMutex);
	if (!this->d->progressiveWorkPending) {
	    this->d->progressiveWorkPending = TRUE;
	    bobol_identity_advance(this->d->hostWorkRevision);
	    wakeEndpoint = TRUE;
	}
    }
    if (wakeEndpoint && notifyEndpoint)
	this->notifyFrameRequest("progressive-work");
}

void
BObolViewController::clearProgressiveWorkPending(void)
{
    BObolLodControlTransitionScope controlTransition(this);
    std::lock_guard<std::mutex> lock(this->d->renderRequestMutex);
    if (!this->d->progressiveWorkPending)
	return;
    this->d->progressiveWorkPending = FALSE;
    bobol_identity_advance(this->d->hostWorkRevision);
}

bool
BObolViewController::computePendingPumpWork(void) const
{
    const BObolLodGenerationWorkStatus generationWork =
	this->d->lodService ?
	    this->d->lodService->generationWorkStatus(
		this->d->lodActiveGeneration) :
	    BObolLodGenerationWorkStatus();
    const bool servicePending = !generationWork.isIdle();
    const bool renderPending =
	this->getHostWorkSnapshot().renderPending();
    const std::vector<SoBRLDatabaseSource *> roots =
	controller_render_database_source_roots(this);
    const bool sourceInputsPending =
	this->automaticLodControlEnabled() &&
	controller_lod_source_inputs_unsubmitted(
	    roots,
	    this->d->lodSourceEvidence.submitted());
    const bool compactInventoryPending =
	controller_lod_compact_inventory_incomplete(roots);
    const uint64_t residentAdmissionRevision = this->d->lodService ?
	this->d->lodService->residentMeshAdmissionRevision() : 0;
    const BObolViewLodState *viewState = this->d->viewAttachment ?
	this->d->viewAttachment->getViewLodState() : NULL;
    /* Capacity availability is a level-triggered producer input.  A worker
     * may reclaim an obsolete asset while progressiveWorkPending is already
     * true; its callback then needs no second host wake.  Include both the
     * unobserved epoch and an already-adopted stale denial in the final
     * clear-and-recheck so that edge cannot be erased at the end of the
     * current owner-thread pump. */
    const bool residentAdmissionPending =
	this->automaticLodControlEnabled() && this->d->lodService &&
	(residentAdmissionRevision !=
	     this->d->lodResidentAdmissionRevision.load(
		 std::memory_order_acquire) ||
	 (viewState &&
	  residentAdmissionRevision !=
	      this->d->lodResidentAdmissionRetryRevision &&
	  viewState->hasRetriableMemoryLimitedPayload(
	      residentAdmissionRevision)));
    const bool controllerPending = this->d->lodControllerPumpPending(
	renderPending, generationWork.queuedResults != 0,
	viewState && viewState->hasCadPresentationAssemblies());
    const size_t providerPending =
	this->d->lodAvailabilityLedger.providerPendingCount();
    return controllerPending || providerPending > 0 ||
	compactInventoryPending || servicePending || sourceInputsPending ||
	residentAdmissionPending;
}

void
BObolViewController::synchronizeProgressiveWorkPending(void)
{
    BObolLodControlTransitionScope controlTransition(this);

    /* A cumulative suffix may become active behind the exact frame's
     * renderer ceiling after the preceding planning pass has already retired.
     * Compaction is background work and used to make workPending() return
     * before the static-quality reducer could observe that new gap.  Re-arm
     * the bounded quality owner first; this is level-triggered by the retained
     * cut and its revision-bound presentation proof, so repeated background
     * pumps cannot manufacture another trial. */
    const bool presentationQualityPending =
	this->d->rendererCeilingQualityPending();
    if (presentationQualityPending &&
	!this->d->lodStaticQualityTrial.blocksNewTrial())
	this->advanceStableLodReducerIfReady();

    /* The trial can already be PROBING when a worker publishes a richer
     * cumulative suffix behind its current ceiling.  That publication makes
     * the preceding exact frame obsolete but does not itself owe a
     * framebuffer once its publication barrier retires.  Give the existing
     * trial one exact successor; completeRenderTiming() will either advance,
     * accept, or constrain it.  Account for a claimed traversal as well as a
     * queued one so an owner-thread pump cannot enqueue an unbounded replay
     * chain while the renderer is executing.  A submission or publication
     * owner must finish first: the trial cannot consume its frame yet, so
     * requesting one would cycle without advancing any finite work. */
    const BObolHostWorkSnapshot hostWork = this->getHostWorkSnapshot();

    if (this->d->staticQualityPresentationReady() &&
	this->d->lodStaticQualityTrial.rendererCeilingReplayRequired(
	    presentationQualityPending, hostWork.renderPending(),
	    hostWork.frameClaimed(),
	    this->d->lodPublicationScheduler.interruptedReplayPending()))
	this->requestLodCapacityRender(
	    "lod-static-overscan-resident-growth");

    if (this->computePendingPumpWork()) {
	this->publishProgressiveWorkPending();
	return;
    }

    /* A retained occurrence or classifier mutation can supersede the last
     * exact CAD report without creating provider work.  Recover that seam
     * here, after all population producers are quiet, so publication batching
     * remains effective and an invalid historical frame cannot leave an
     * ownerless Balancing state. */
    const BObolViewLodState *presentationState =
	this->d->viewAttachment ?
	    this->d->viewAttachment->getViewLodState() : NULL;
    size_t activePayloads = 0;
    size_t satisfiedPayloads = 0;
    size_t memoryLimitedPayloads = 0;
    size_t presentedPrimitives = 0;
    if (presentationState)
	presentationState->convergencePayloadCounts(activePayloads,
	    satisfiedPayloads, memoryLimitedPayloads);
    const bool primitivePresentationCurrent = presentationState &&
	presentationState->cadMeshPresentationsReady() &&
	presentationState->lastCadPresentedPrimitiveCount(
	    presentedPrimitives) && presentedPrimitives > 0;
    if (BObolLodPublicationScheduler::payloadRepairRequired(
	    this->automaticLodControlEnabled() != FALSE,
	    presentationState &&
		presentationState->hasCadPresentationAssemblies(),
	    presentationState &&
		presentationState->lastCadPresentationFrameExact(),
	    primitivePresentationCurrent,
	    this->d->lodConvergenceCandidateCount(), activePayloads,
	    this->d->exactPresentationFramePending())) {
	const std::vector<SoBRLDatabaseSource *> sources =
	    controller_render_database_source_roots(this);
	if (!sources.empty()) {
	    bool presentationBindingsCurrent = true;
	    for (const SoBRLDatabaseSource *source : sources) {
		if (!source ||
		    !source->currentCompactViewLodAssembly(presentationState)) {
		    presentationBindingsCurrent = false;
		    break;
		}
	    }
	    if (presentationBindingsCurrent) {
		/* The source visibility/payload journals have already reached the
		 * retained assembly.  An exact zero-work observation at this point
		 * belongs to the renderer's prepared-plan transition (for example,
		 * showing instances which were absent from its packed submission
		 * while hidden).  Re-journaling the identical payload advances the
		 * CAD revision after every frame and prevents that preparation from
		 * ever targeting a stable revision.  Replay the current assembly
		 * unchanged; Obol will patch or rebuild its packed plan exactly once.
		 */
		this->d->requireExactPresentationFrame();
		this->requestPresentationRender(
		    "lod-exact-payload-replay");
		return;
	    }
	    /* Revisit the current retained payloads so the submission action can
	     * prepare a newly visible spatial page set at the already allocated
	     * cut.  This does not reset, reread, or coarsen the immutable PoP
	     * hierarchy. */
	    this->beginCadPresentationRepairPass();
	    return;
	}
    }
    if (BObolLodPublicationScheduler::exactRecoveryRequired(
	    this->automaticLodControlEnabled() != FALSE,
	    presentationState &&
		presentationState->hasCadPresentationAssemblies(),
	    presentationState &&
		presentationState->lastCadPresentationFrameExact(),
	    this->d->exactPresentationFramePending())) {
	this->d->requireExactPresentationFrame();
	/* Repairing a stale presentation record does not test renderer capacity.
	 * In particular, a selection/style change must never reopen geometry
	 * calibration merely because its exact successor was discovered here. */
	this->requestPresentationRender("lod-exact-presentation-recovery");
	return;
    }

    /* Result publication may race the owner-thread idle observation.  Clear
     * the level first and then recheck all producer and presentation debt so
     * a concurrent result-ready edge cannot be lost. */
    this->clearProgressiveWorkPending();
    if (this->computePendingPumpWork())
	this->publishProgressiveWorkPending();
}

SbBool
BObolViewController::hasProgressiveWorkPending(void) const
{
    std::lock_guard<std::mutex> lock(this->d->renderRequestMutex);
    return this->d->progressiveWorkPending;
}

void
BObolViewController::beginForegroundActivity(void)
{
    uint64_t serial = 0;
    {
	std::lock_guard<std::mutex> lock(this->d->renderRequestMutex);
	if (this->d->foregroundActivityDepth++ == 0) {
	    bobol_identity_advance(this->d->hostWorkRevision);
	    this->d->foregroundActivityStartedMicroseconds = bu_gettime();
	    this->d->foregroundActivityActiveSerial =
		bobol_nonzero_identity_take(
		    this->d->foregroundActivitySerial);
	    serial = this->d->foregroundActivityActiveSerial;
	}
    }
    if (serial && this->d->lodTelemetry)
	this->d->lodTelemetry->recordForegroundCommand(
	    *this, serial, FALSE, 0, FALSE);
}

void
BObolViewController::endForegroundActivity(void)
{
    SbBool wakeEndpoint = FALSE;
    uint64_t serial = 0;
    uint64_t durationMicroseconds = 0;
    {
	std::lock_guard<std::mutex> lock(this->d->renderRequestMutex);
	if (!this->d->foregroundActivityDepth)
	    return;
	if (--this->d->foregroundActivityDepth == 0) {
	    const int64_t completedMicroseconds = bu_gettime();
	    if (completedMicroseconds >=
		this->d->foregroundActivityStartedMicroseconds)
		durationMicroseconds = static_cast<uint64_t>(
		    completedMicroseconds -
		    this->d->foregroundActivityStartedMicroseconds);
	    serial = this->d->foregroundActivityActiveSerial;
	    this->d->foregroundActivityActiveSerial = 0;
	    this->d->foregroundActivityStartedMicroseconds = 0;
	    bobol_identity_advance(this->d->hostWorkRevision);
	    wakeEndpoint = this->d->progressiveWorkPending;
	}
    }
    if (serial && this->d->lodTelemetry)
	this->d->lodTelemetry->recordForegroundCommand(
	    *this, serial, TRUE, durationMicroseconds, wakeEndpoint);
    if (wakeEndpoint)
	this->notifyFrameRequest("foreground-activity-complete");
}

SbBool
BObolViewController::hasForegroundActivity(void) const
{
    std::lock_guard<std::mutex> lock(this->d->renderRequestMutex);
    return this->d->foregroundActivityDepth ? TRUE : FALSE;
}

void
BObolViewController::noteEventLoopHeartbeat(
    uint64_t expectedIntervalMicroseconds)
{
    if (!this->d->lodTelemetry)
	return;
    const int64_t now = bu_gettime();
    uint64_t serial = 0;
    uint64_t actualIntervalMicroseconds = 0;
    SbBool foregroundActivity = FALSE;
    {
	std::lock_guard<std::mutex> lock(this->d->renderRequestMutex);
	serial = bobol_nonzero_identity_take(
	    this->d->eventLoopHeartbeatSerial);
	if (this->d->lastEventLoopHeartbeatMicroseconds > 0 &&
	    now >= this->d->lastEventLoopHeartbeatMicroseconds)
	    actualIntervalMicroseconds = static_cast<uint64_t>(
		now - this->d->lastEventLoopHeartbeatMicroseconds);
	this->d->lastEventLoopHeartbeatMicroseconds = now;
	foregroundActivity = this->d->foregroundActivityDepth ? TRUE : FALSE;
    }
    const uint64_t latenessMicroseconds =
	actualIntervalMicroseconds > expectedIntervalMicroseconds ?
	actualIntervalMicroseconds - expectedIntervalMicroseconds : 0;
    this->d->lodTelemetry->recordEventLoopHeartbeat(serial,
	expectedIntervalMicroseconds, actualIntervalMicroseconds,
	latenessMicroseconds, foregroundActivity);
}
