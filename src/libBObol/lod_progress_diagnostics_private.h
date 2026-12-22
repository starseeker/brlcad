/*   L O D _ P R O G R E S S _ D I A G N O S T I C S _ P R I V A T E . H
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 */

#ifndef LIBBOBOL_LOD_PROGRESS_DIAGNOSTICS_PRIVATE_H
#define LIBBOBOL_LOD_PROGRESS_DIAGNOSTICS_PRIVATE_H

#include "common.h"

#include "BObol/BViewController.h"
#include "lod_control_private.h"
#include "lod_scene_evidence_private.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>

/* Diagnostic interpretation of the currently presented proxy population.
 * This is deliberately downstream of scheduling: UI vocabulary must not
 * become another admission policy. */
class BObolLodProxyReasonClassifier {
public:
    struct Inputs {
	size_t presentedSubpixelOccurrenceCount = 0;
	size_t presentedStructuralBoxCount = 0;
	size_t terminalProxyOccurrenceCount = 0;
	size_t terminalOccurrenceFailureCount = 0;
	size_t missingMeshBudgetBlockedCount = 0;
	bool sourcePreparationPending = false;
	bool visibilityPlanningPending = false;
	bool geometryPreparationPending = false;
	bool rendererPreparationPending = false;
	bool frameBudgetLimited = false;
	bool memoryBudgetLimited = false;
    };

    static BObolLodProxyReasonStatus classify(const Inputs &inputs)
    {
	BObolLodProxyReasonStatus result;
	result.intentionalSubpixelOccurrenceCount =
	    inputs.presentedSubpixelOccurrenceCount;

	size_t unassigned = inputs.presentedStructuralBoxCount;
	/* Terminal OBB payloads are rendered structural boxes, not an
	 * additional proxy population.  Remove them from the exact structural
	 * population before assigning the remaining boxes to another cause. */
	result.frameBudgetOccurrenceCount = std::min(
	    unassigned, inputs.terminalProxyOccurrenceCount);
	unassigned -= result.frameBudgetOccurrenceCount;

	result.terminalFailureOccurrenceCount = std::min(
	    unassigned, inputs.terminalOccurrenceFailureCount);
	unassigned -= result.terminalFailureOccurrenceCount;

	const size_t explicitlyBudgetBlocked = std::min(
	    unassigned, inputs.missingMeshBudgetBlockedCount);
	result.frameBudgetOccurrenceCount = saturatingAdd(
	    result.frameBudgetOccurrenceCount, explicitlyBudgetBlocked);
	unassigned -= explicitlyBudgetBlocked;

	if (inputs.sourcePreparationPending) {
	    result.sourcePreparationOccurrenceCount = unassigned;
	} else if (inputs.visibilityPlanningPending) {
	    result.visibilityPlanningOccurrenceCount = unassigned;
	} else if (inputs.geometryPreparationPending) {
	    result.geometryPreparationOccurrenceCount = unassigned;
	} else if (inputs.rendererPreparationPending) {
	    result.rendererPreparationOccurrenceCount = unassigned;
	} else if (inputs.memoryBudgetLimited) {
	    result.memoryBudgetOccurrenceCount = unassigned;
	} else if (inputs.frameBudgetLimited) {
	    result.frameBudgetOccurrenceCount = saturatingAdd(
		result.frameBudgetOccurrenceCount, unassigned);
	} else {
	    result.unclassifiedOccurrenceCount = unassigned;
	}

	if (result.sourcePreparationOccurrenceCount)
	    result.reasonMask |= BOBOL_LOD_PROXY_REASON_SOURCE_PREPARATION;
	if (result.visibilityPlanningOccurrenceCount)
	    result.reasonMask |= BOBOL_LOD_PROXY_REASON_VISIBILITY_PLANNING;
	if (result.geometryPreparationOccurrenceCount)
	    result.reasonMask |= BOBOL_LOD_PROXY_REASON_GEOMETRY_PREPARATION;
	if (result.rendererPreparationOccurrenceCount)
	    result.reasonMask |= BOBOL_LOD_PROXY_REASON_RENDERER_PREPARATION;
	if (result.intentionalSubpixelOccurrenceCount)
	    result.reasonMask |= BOBOL_LOD_PROXY_REASON_INTENTIONAL_SUBPIXEL;
	if (result.frameBudgetOccurrenceCount)
	    result.reasonMask |= BOBOL_LOD_PROXY_REASON_FRAME_BUDGET;
	if (result.memoryBudgetOccurrenceCount)
	    result.reasonMask |= BOBOL_LOD_PROXY_REASON_MEMORY_BUDGET;
	if (result.terminalFailureOccurrenceCount)
	    result.reasonMask |= BOBOL_LOD_PROXY_REASON_TERMINAL_FAILURE;
	if (result.unclassifiedOccurrenceCount)
	    result.reasonMask |= BOBOL_LOD_PROXY_REASON_UNCLASSIFIED;
	return result;
    }

private:
    static size_t saturatingAdd(size_t left, size_t right)
    {
	const size_t maximum = (std::numeric_limits<size_t>::max)();
	return right > maximum - left ? maximum : left + right;
    }
};

/* Presentation-only episode history.  Milestones are latched from exact
 * frame observations and can neither schedule work nor alter convergence. */
class BObolLodEpisodeTracker {
public:
    struct Inputs {
	uint64_t episodeRevision = 0;
	int64_t episodeStartMicroseconds = 0;
	int64_t observationMicroseconds = 0;
	bool hasLodState = false;
	bool exactPresentation = false;
	bool populationComplete = false;
	bool proxyPresented = false;
	bool meshPresented = false;
	bool stableView = false;
	size_t structuralProxyCount = 0;
    };

    BObolLodEpisodeStatus observe(const Inputs &inputs)
    {
	if (!inputs.hasLodState) {
	    this->reset();
	    return BObolLodEpisodeStatus();
	}
	if (!this->active ||
	    this->episodeRevision != inputs.episodeRevision)
	    this->begin(inputs);

	const uint64_t elapsed = this->elapsedMilliseconds(
	    inputs.observationMicroseconds);
	this->status.elapsedMilliseconds = elapsed;
	if (inputs.exactPresentation && inputs.proxyPresented &&
	    !this->status.firstProxyReached) {
	    this->status.firstProxyReached = TRUE;
	    this->status.firstProxyMilliseconds = elapsed;
	}
	if (inputs.exactPresentation && inputs.meshPresented &&
	    !this->status.firstMeshReached) {
	    this->status.firstMeshReached = TRUE;
	    this->status.firstMeshMilliseconds = elapsed;
	}
	if (inputs.exactPresentation && !this->baselineCaptured)
	    this->maximumStructuralProxyCount = std::max(
		this->maximumStructuralProxyCount,
		inputs.structuralProxyCount);
	if (inputs.exactPresentation && inputs.populationComplete &&
	    this->maximumStructuralProxyCount > 0 && !this->baselineCaptured) {
	    this->baselineCaptured = true;
	    this->status.structuralProxyBaselineCount =
		this->maximumStructuralProxyCount;
	}
	if (inputs.exactPresentation && this->baselineCaptured &&
	    !this->status.halfStructuralProxiesReplaced &&
	    inputs.structuralProxyCount <=
		this->status.structuralProxyBaselineCount / 2) {
	    this->status.halfStructuralProxiesReplaced = TRUE;
	    this->status.halfStructuralProxyReplacementMilliseconds = elapsed;
	}
	if (inputs.stableView && !this->status.stableViewReached) {
	    this->status.stableViewReached = TRUE;
	    this->status.stableViewMilliseconds = elapsed;
	}
	return this->status;
    }

    void reset(void)
    {
	this->active = false;
	this->episodeRevision = 0;
	this->episodeStartMicroseconds = 0;
	this->baselineCaptured = false;
	this->maximumStructuralProxyCount = 0;
	this->status = BObolLodEpisodeStatus();
    }

private:
    void begin(const Inputs &inputs)
    {
	this->active = true;
	this->episodeRevision = inputs.episodeRevision;
	this->episodeStartMicroseconds =
	    inputs.episodeStartMicroseconds > 0 &&
	    inputs.episodeStartMicroseconds <= inputs.observationMicroseconds ?
	    inputs.episodeStartMicroseconds : inputs.observationMicroseconds;
	this->baselineCaptured = false;
	this->maximumStructuralProxyCount = 0;
	this->status = BObolLodEpisodeStatus();
    }

    uint64_t elapsedMilliseconds(int64_t observationMicroseconds) const
    {
	static constexpr uint64_t microsecondsPerMillisecond = 1000;
	if (observationMicroseconds <= this->episodeStartMicroseconds)
	    return 0;
	return static_cast<uint64_t>(observationMicroseconds -
	    this->episodeStartMicroseconds) / microsecondsPerMillisecond;
    }

    bool active = false;
    uint64_t episodeRevision = 0;
    int64_t episodeStartMicroseconds = 0;
    bool baselineCaptured = false;
    size_t maximumStructuralProxyCount = 0;
    BObolLodEpisodeStatus status;
};

/* Single authoritative status reducer unifying control refinement,
 * convergence classification, invariant validation, and proxy-reason
 * diagnostics into one evaluation pass so phase, readiness, control owner,
 * and HUD diagnostics cannot disagree. */
class BObolLodViewStatusReducer {
public:
    enum class Stage : uint8_t {
	IDLE = 0,
	DISCOVERING,
	PLANNING,
	PRESENTING,
	BACKGROUND
    };

    struct Inputs {
	BObolLodViewEpoch viewEpoch;
	BObolLodPolicyEpoch policyEpoch;
	bool enabled = true;
	BObolLodControlRefinement::Inputs control;
	BObolLodControlRefinement::PresentationProgress presentationProgress;
	size_t expectedLeafCount = 0;
	size_t availableLeafCount = 0;
	size_t visibleTargetCount = 0;
	size_t activePayloadCount = 0;
	size_t satisfiedPayloadCount = 0;
	size_t presentedSubpixelOccurrenceCount = 0;
	size_t presentedStructuralBoxCount = 0;
	size_t terminalProxyOccurrenceCount = 0;
	size_t terminalOccurrenceFailureCount = 0;
	size_t memoryLimitedPayloadCount = 0;
	size_t missingMeshBudgetBlockedCount = 0;
	size_t pendingTasks = 0;
	size_t inFlight = 0;
	size_t queuedResults = 0;
	size_t sharedProducerLeases = 0;
	size_t queuedCacheWrites = 0;
	size_t stableResidentMeshBytes = 0;
	size_t residentMeshLimitBytes = SIZE_MAX;
	size_t gpuTrackedBufferBytes = 0;
	unsigned int failedSourceCount = 0;
	bool structuralDiscovery = false;
	bool visibilityCensusComplete = false;
	uint64_t sourcePreparationCompletedUnits = 0;
	uint64_t sourcePreparationTotalUnits = 0;
	uint64_t rendererPreparationRemainingUnits = 0;
	size_t rendererPreparationPreparingTargetCount = 0;
	bool presentationQualityPending = false;
	uint64_t capacitySearchCompletedUnits = 0;
	uint64_t capacitySearchTotalUnits = 0;
	bool progressiveWorkPending = false;
	bool gpuMemoryPressure = false;
	bool stableBudgetLimited = false;
	bool currentPresentationProven = false;
	bool pixelDemandPresentationProven = false;
	bool constrainedPresentationProven = false;
	bool presentationLimited = false;
	bool externalProgressWitness = false;
	uint32_t baseConstraintEvidenceMask = BOBOL_LOD_CONSTRAINT_NONE;
    };

    struct Result {
	Stage stage = Stage::IDLE;
	BObolLodConvergencePolicy::Decision convergence;
	BObolLodControlRefinement::Snapshot rawControl;
	BObolLodControlRefinement::Snapshot effectiveControl;
	uint32_t controlFactMask = 0;
	uint32_t controlViolationMask = 0;
	uint32_t presentationWitnessMask = 0;
	uint32_t constraintEvidenceMask = BOBOL_LOD_CONSTRAINT_NONE;
	BObolLodProxyReasonStatus proxyReasons;
    };

    static Result evaluate(BObolLodConvergencePolicy &policy,
	const Inputs &inputs)
    {
	Result result;
	result.rawControl = BObolLodControlRefinement::evaluate(inputs.control);

	/* Result delivery may be background work when the current view is
	 * already completely represented.  Exclude the result edge from the
	 * convergence ledger here and let convergence classify it from the
	 * complete presentation counts. */
	BObolLodControlRefinement::Inputs nonResultControlInputs =
	    inputs.control;
	nonResultControlInputs.result = false;
	const BObolLodControlRefinement::Snapshot nonResultControl =
	    BObolLodControlRefinement::evaluate(nonResultControlInputs);

	BObolLodConvergencePolicy::Inputs convergenceInputs;
	convergenceInputs.viewEpoch = inputs.viewEpoch;
	convergenceInputs.policyEpoch = inputs.policyEpoch;
	convergenceInputs.enabled = inputs.enabled;
	convergenceInputs.expectedLeafCount = inputs.expectedLeafCount;
	convergenceInputs.availableLeafCount = inputs.availableLeafCount;
	convergenceInputs.visibleTargetCount = inputs.visibleTargetCount;
	convergenceInputs.activePayloadCount = inputs.activePayloadCount;
	convergenceInputs.satisfiedPayloadCount = inputs.satisfiedPayloadCount;
	convergenceInputs.presentedSubpixelOccurrenceCount =
	    inputs.presentedSubpixelOccurrenceCount;
	convergenceInputs.presentedStructuralBoxCount =
	    inputs.presentedStructuralBoxCount;
	convergenceInputs.terminalProxyOccurrenceCount =
	    inputs.terminalProxyOccurrenceCount;
	convergenceInputs.terminalOccurrenceFailureCount =
	    inputs.terminalOccurrenceFailureCount;
	convergenceInputs.memoryLimitedPayloadCount =
	    inputs.memoryLimitedPayloadCount;
	convergenceInputs.pendingTasks = inputs.pendingTasks;
	convergenceInputs.inFlight = inputs.inFlight;
	convergenceInputs.queuedCacheWrites = inputs.queuedCacheWrites;
	convergenceInputs.stableResidentMeshBytes =
	    inputs.stableResidentMeshBytes;
	convergenceInputs.residentMeshLimitBytes =
	    inputs.residentMeshLimitBytes;
	convergenceInputs.gpuTrackedBufferBytes = inputs.gpuTrackedBufferBytes;
	convergenceInputs.failedSourceCount = inputs.failedSourceCount;
	convergenceInputs.structuralDiscovery = inputs.structuralDiscovery;
	convergenceInputs.visibilityCensusComplete =
	    inputs.visibilityCensusComplete;
	convergenceInputs.sourcePreparationPending =
	    inputs.control.availability;
	convergenceInputs.sourcePreparationCompletedUnits =
	    inputs.sourcePreparationCompletedUnits;
	convergenceInputs.sourcePreparationTotalUnits =
	    inputs.sourcePreparationTotalUnits;
	convergenceInputs.submissionPending =
	    inputs.control.submission || inputs.control.demandRefresh;
	convergenceInputs.resultPending = inputs.control.result;
	convergenceInputs.publicationPending = inputs.control.publication;
	convergenceInputs.calibrationPending =
	    result.rawControl.calibrationPending();
	convergenceInputs.presentationQualityPending =
	    inputs.presentationQualityPending;
	convergenceInputs.capacitySearchCompletedUnits =
	    inputs.capacitySearchCompletedUnits;
	convergenceInputs.capacitySearchTotalUnits =
	    inputs.capacitySearchTotalUnits;
	convergenceInputs.controlPending =
	    nonResultControl.foregroundPending();
	convergenceInputs.interactive = inputs.control.interaction;
	convergenceInputs.compactionPending = inputs.control.compaction;
	convergenceInputs.progressiveWorkPending =
	    inputs.progressiveWorkPending;
	convergenceInputs.gpuMemoryPressure = inputs.gpuMemoryPressure;
	convergenceInputs.stableBudgetLimited = inputs.stableBudgetLimited;
	convergenceInputs.currentPresentationProven =
	    inputs.currentPresentationProven;
	convergenceInputs.pixelDemandPresentationProven =
	    inputs.pixelDemandPresentationProven;
	convergenceInputs.constrainedPresentationProven =
	    inputs.constrainedPresentationProven;
	convergenceInputs.presentationLimited = inputs.presentationLimited;

	result.convergence = policy.evaluate(convergenceInputs);

	const BObolLodControlRefinement::Inputs &effectiveControlInputs =
	    result.convergence.terminal ?
		nonResultControlInputs : inputs.control;
	result.effectiveControl = result.convergence.terminal ?
	    nonResultControl : result.rawControl;

	if (result.convergence.terminal) {
	    result.stage = result.convergence.backgroundPending ?
		Stage::BACKGROUND : Stage::IDLE;
	} else if (result.effectiveControl.has(
		       BObolLodControlRefinement::Work::INVENTORY) ||
	    result.effectiveControl.has(
		BObolLodControlRefinement::Work::AVAILABILITY) ||
	    inputs.structuralDiscovery) {
	    result.stage = Stage::DISCOVERING;
	} else if (result.effectiveControl.has(
		       BObolLodControlRefinement::Work::PLANNING)) {
	    result.stage = Stage::PLANNING;
	} else {
	    result.stage = Stage::PRESENTING;
	}

	result.controlFactMask =
	    BObolLodControlRefinement::factMask(effectiveControlInputs);
	result.presentationWitnessMask =
	    inputs.presentationProgress.witnessMask();
	result.constraintEvidenceMask = inputs.baseConstraintEvidenceMask;
	if (result.convergence.memoryLimited)
	    result.constraintEvidenceMask |= BOBOL_LOD_CONSTRAINT_MEMORY;
	if (inputs.terminalProxyOccurrenceCount > 0)
	    result.constraintEvidenceMask |=
		BOBOL_LOD_CONSTRAINT_TERMINAL_PROXY;

	result.controlViolationMask = BObolLodControlRefinement::validate(
	    result.effectiveControl, result.convergence.terminal,
	    result.convergence.viewReady, result.convergence.terminalError,
	    inputs.presentationProgress.witnessed(),
	    result.convergence.performanceLimited,
	    result.constraintEvidenceMask != BOBOL_LOD_CONSTRAINT_NONE);
	result.controlViolationMask |=
	    BObolLodControlRefinement::validateLiveness(
		result.effectiveControl, result.convergence.terminal,
		result.convergence.hasLodState, inputs.externalProgressWitness);
	result.controlViolationMask |=
	    BObolLodControlRefinement::validateProducers(
		effectiveControlInputs);

	BObolLodProxyReasonClassifier::Inputs proxyInputs;
	proxyInputs.presentedSubpixelOccurrenceCount =
	    inputs.presentedSubpixelOccurrenceCount;
	proxyInputs.presentedStructuralBoxCount =
	    inputs.presentedStructuralBoxCount;
	proxyInputs.terminalProxyOccurrenceCount =
	    inputs.terminalProxyOccurrenceCount;
	proxyInputs.terminalOccurrenceFailureCount =
	    inputs.terminalOccurrenceFailureCount;
	proxyInputs.missingMeshBudgetBlockedCount =
	    inputs.missingMeshBudgetBlockedCount;
	proxyInputs.sourcePreparationPending = inputs.control.availability;
	proxyInputs.visibilityPlanningPending =
	    !inputs.visibilityCensusComplete ||
	    result.effectiveControl.has(
		BObolLodControlRefinement::Work::INVENTORY) ||
	    result.effectiveControl.has(
		BObolLodControlRefinement::Work::PLANNING);
	proxyInputs.geometryPreparationPending = inputs.pendingTasks > 0 ||
	    inputs.inFlight > 0 || inputs.queuedResults > 0 ||
	    inputs.sharedProducerLeases > 0;
	proxyInputs.rendererPreparationPending =
	    inputs.rendererPreparationRemainingUnits > 0 ||
	    inputs.rendererPreparationPreparingTargetCount > 0 ||
	    inputs.control.publication;
	proxyInputs.frameBudgetLimited = result.convergence.performanceLimited;
	proxyInputs.memoryBudgetLimited =
	    result.convergence.memoryLimited || inputs.gpuMemoryPressure;
	result.proxyReasons =
	    BObolLodProxyReasonClassifier::classify(proxyInputs);
	return result;
    }
};

#endif /* LIBBOBOL_LOD_PROGRESS_DIAGNOSTICS_PRIVATE_H */
