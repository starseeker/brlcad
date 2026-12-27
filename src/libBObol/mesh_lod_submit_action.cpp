/*         M E S H _ L O D _ S U B M I T _ A C T I O N . C P P
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 */

#include "common.h"
#include "mesh_lod_submit_action_private.h"

SO_ACTION_SOURCE(SoBRLMeshLodSubmitAction);

SoBRLMeshLodSubmitAction::SoBRLMeshLodSubmitAction(void) :
    service(NULL),
    dbip(NULL),
    databaseId(""),
    databaseRevision(0),
    viewVolume(),
    useViewVolume(FALSE),
    targetPixelError(1.0f),
    pointProxyPixelThreshold(1.0f),
    structuralCoverageOnly(FALSE),
    structuralCoveragePreviewLimit(0),
    structuralCoveragePreviewCount(0),
    structuralCoveragePreviewScanEnabled(FALSE),
    allowTerminalMeshAdmission(FALSE),
    structuralPresentationRepair(FALSE),
    structuralTerminalProxy(FALSE),
    pointRelaxationPreload(FALSE),
    structuralCoverageCostReservation(0),
    selectedOccurrenceCount(0),
    generation(0),
    viewRevision(0),
    policyRevision(0),
    providerId("bobol_mesh_lod"),
    providerVersion(BOBOL_MESH_LOD_PROVIDER_VERSION),
    qualityTier(BOBOL_LOD_QUALITY_FAST_DISPLAY),
    refreshMissing(TRUE),
    resetExisting(FALSE),
    useForcedCut(FALSE),
    forcedCut(0),
    requireLodBacked(TRUE),
    allowCutDowngrade(FALSE),
    allowRetainedRefinement(TRUE),
    cutHysteresisEnabled(FALSE),
    allowResidentPrefetch(FALSE),
    allowResidentPrefetchPastAllocation(FALSE),
    refinementCutCeiling(-1),
    allowRepresentationRefinement(TRUE),
    preserveMeshCoverage(FALSE),
    refinementCostBudget(SIZE_MAX),
    refinementCostBudgetUsed(0),
    initialProviderCostBudget(0),
    refinementBudgetBlockedCount(0),
    missingMeshBudgetBlockedCount(0),
    retainedQualityLimitedCount(0),
    retainedAdmissionBlockedCount(0),
    oneOverBudgetRefinementLimit(0),
    oneOverBudgetRefinementUsed(FALSE),
    transitionLimitedRefinement(FALSE),
    viewState(NULL),
    projectedDemandCache(NULL),
    compactEntryFirst(0),
    compactEntryLimit(SIZE_MAX),
    compactEntryNext(0),
    compactEntryTotal(0),
    compactEntryPlan(),
    compactEntryPlanView(NULL),
    compactEntryPlanSupplied(FALSE),
    submissionTaskLimit(SIZE_MAX),
    submissionTimeLimitMicroseconds(0),
    retainedSceneCostBudget(SIZE_MAX),
    retainedSceneCostBudgetUsed(0),
    retainedSceneUpgradeCostBudget(SIZE_MAX),
    retainedSceneUpgradeCostBudgetUsed(0),
    retainedSceneMaximumNormalizedError(
	std::numeric_limits<double>::infinity()),
    retainedRecoveredOccurrences(),
    deferredCompactEntries(FALSE),
    visitedMeshCount(0),
    submittedTaskCount(0),
    updatedCutCount(0),
    pendingRetainedRefinementCount(0),
    deferredMeshDemandCount(0),
    pendingResidentRefinementCount(0),
    skippedMeshCount(0),
    visibleMeshCount(0),
    coveredVisibleMeshCount(0),
    compactEntryVisibilityObservations(),
    diagnosticCount(0),
    suppressedDiagnosticCount(0),
    diagnostics("")
{
    SO_ACTION_CONSTRUCTOR(SoBRLMeshLodSubmitAction);
    bvs_view_info_init(&this->view);
}

void
SoBRLMeshLodSubmitAction::setAllowTerminalMeshAdmission(SbBool allow)
{
    this->allowTerminalMeshAdmission = allow;
}

SbBool
SoBRLMeshLodSubmitAction::getAllowTerminalMeshAdmission(void) const
{
    return this->allowTerminalMeshAdmission;
}

void
SoBRLMeshLodSubmitAction::setAllowRepresentationRefinement(SbBool allow)
{
    this->allowRepresentationRefinement = allow;
}

SbBool
SoBRLMeshLodSubmitAction::getAllowRepresentationRefinement(void) const
{
    return this->allowRepresentationRefinement;
}

SoBRLMeshLodSubmitAction::~SoBRLMeshLodSubmitAction(void)
{
}

void
SoBRLMeshLodSubmitAction::initClass(void)
{
    SO_ACTION_INIT_CLASS(SoBRLMeshLodSubmitAction, SoAction);
    SO_ACTION_ADD_METHOD(SoNode, SoBRLMeshLodSubmitAction::nodeAction);
    SO_ACTION_ADD_METHOD(SoGroup, SoBRLMeshLodSubmitAction::nodeAction);
    SO_ACTION_ADD_METHOD(SoBRLDatabaseSource,
			 SoBRLMeshLodSubmitAction::databaseSourceAction);
    SO_ACTION_ADD_METHOD(SoBRLMeshShape,
			 SoBRLMeshLodSubmitAction::meshShapeAction);
}

void
SoBRLMeshLodSubmitAction::setService(BObolLodService *newService)
{
    this->service = newService;
}

BObolLodService *
SoBRLMeshLodSubmitAction::getService(void) const
{
    return this->service;
}

void
SoBRLMeshLodSubmitAction::setDatabase(struct db_i *newDbip,
				      const char *newDatabaseId, uint64_t newDatabaseRevision)
{
    this->dbip = newDbip;
    this->databaseId = newDatabaseId ? newDatabaseId : "";
    this->databaseRevision = newDatabaseRevision;
}

void
SoBRLMeshLodSubmitAction::setViewInfo(const struct bvs_view_info *info)
{
    if (info)
	this->view = *info;
    else
	bvs_view_info_init(&this->view);
    bvs_view_info_sanitize(&this->view);
}

const struct bvs_view_info &
SoBRLMeshLodSubmitAction::getViewInfo(void) const {
    return this->view;
}

void
SoBRLMeshLodSubmitAction::setViewVolume(const SbViewVolume *volume,
	float newTargetPixelError)
{
    if (volume) {
	this->viewVolume = *volume;
	this->useViewVolume = TRUE;
    } else {
	this->useViewVolume = FALSE;
    }
    this->targetPixelError =
	(std::isfinite(newTargetPixelError) && newTargetPixelError > 0.0f) ?
	newTargetPixelError : 1.0f;
}

void
SoBRLMeshLodSubmitAction::setPointProxyPixelThreshold(float pixels)
{
    this->pointProxyPixelThreshold =
	std::isfinite(pixels) && pixels > 0.0f ? pixels : 1.0f;
}

void
SoBRLMeshLodSubmitAction::setStructuralCoverageOnly(SbBool coverageOnly)
{
    this->structuralCoverageOnly = coverageOnly ? TRUE : FALSE;
}

void
mesh_lod_merge_cold_preview_candidate(
    std::vector<BObolLodColdPreviewPolicy::Candidate> &candidates,
    std::unordered_map<uint64_t, size_t> &assetCandidates,
    const BObolLodColdPreviewPolicy::Candidate &candidate)
{
    if (!candidate.assetIdentity) {
	candidates.push_back(candidate);
	return;
    }

    const auto found = assetCandidates.find(candidate.assetIdentity);
    if (found == assetCandidates.end()) {
	assetCandidates.emplace(candidate.assetIdentity, candidates.size());
	candidates.push_back(candidate);
	return;
    }

    BObolLodColdPreviewPolicy::Candidate &existing =
	candidates[found->second];
    const double added = std::max(0.0,
	candidate.aggregateVisualFootprint);
    const double aggregate = added >
	    std::numeric_limits<double>::max() -
		existing.aggregateVisualFootprint ?
	std::numeric_limits<double>::max() :
	existing.aggregateVisualFootprint + added;
    if (BObolLodColdPreviewPolicy::heroBetter(candidate, existing))
	existing = candidate;
    existing.aggregateVisualFootprint = aggregate;
}

bool
mesh_lod_cold_preview_candidate_eligible(
    const BObolLodColdPreviewPolicy::Candidate &candidate)
{
    return candidate.emphasis != BOBOL_LOD_VISUAL_ORDINARY ||
	bobol_lod_visual_prominent(candidate.visualFootprint) ||
	(candidate.assetIdentity && bobol_lod_visual_prominent(
	    candidate.aggregateVisualFootprint));
}

bool
mesh_lod_cold_preview_source(const BObolCompactLodPlanningSummary &summary)
{
    /* A BREP publishes its keyed mesh contract after the tessellation is
     * cached. Such a preview reads a ready prefix, even during discovery. */
    return summary.sourceFaceCount > 0 &&
	(summary.botSource || (summary.brepSource && summary.sourceContentHash));
}

void
SoBRLMeshLodSubmitAction::setStructuralCoveragePreviewLimit(
	size_t occurrenceCount)
{
    this->structuralCoveragePreviewLimit = occurrenceCount;
}

size_t
SoBRLMeshLodSubmitAction::getStructuralCoveragePreviewCount(void) const
{
    return this->structuralCoveragePreviewCount;
}

void
SoBRLMeshLodSubmitAction::setStructuralCoveragePreviewScanEnabled(
	SbBool enabled)
{
    this->structuralCoveragePreviewScanEnabled = enabled ? TRUE : FALSE;
}

void
SoBRLMeshLodSubmitAction::setStructuralCoveragePreviewEntry(size_t entryIndex)
{
    this->structuralCoveragePreviewEntries.clear();
    if (entryIndex != SIZE_MAX)
	this->structuralCoveragePreviewEntries.push_back(entryIndex);
}

void
SoBRLMeshLodSubmitAction::setStructuralCoveragePreviewEntries(
	const std::vector<size_t> &entryIndices)
{
    this->structuralCoveragePreviewEntries.clear();
    const size_t limit = std::min(entryIndices.size(),
	this->structuralCoveragePreviewLimit);
    this->structuralCoveragePreviewEntries.reserve(limit);
    for (size_t index : entryIndices) {
	if (this->structuralCoveragePreviewEntries.size() >= limit)
	    break;
	if (index == SIZE_MAX || std::find(
		this->structuralCoveragePreviewEntries.begin(),
		this->structuralCoveragePreviewEntries.end(), index) !=
		this->structuralCoveragePreviewEntries.end())
	    continue;
	this->structuralCoveragePreviewEntries.push_back(index);
    }
}

SbBool
SoBRLMeshLodSubmitAction::getStructuralCoveragePreviewCandidate(
	size_t &entryIndex, unsigned int &visualEmphasis,
	double &visualFootprint, uint64_t &sourcePopulation) const
{
    if (this->structuralCoveragePreviewCandidates.empty())
	return FALSE;
    const StructuralCoveragePreviewCandidateRecord &candidate =
	this->structuralCoveragePreviewCandidates.front();
    entryIndex = candidate.entryIndex;
    visualEmphasis = candidate.visualEmphasis;
    visualFootprint = candidate.visualFootprint;
    sourcePopulation = candidate.sourcePopulation;
    return TRUE;
}

size_t
SoBRLMeshLodSubmitAction::getStructuralCoveragePreviewCandidateCount(void) const
{
    return this->structuralCoveragePreviewCandidates.size();
}

SbBool
SoBRLMeshLodSubmitAction::getStructuralCoveragePreviewCandidate(
	size_t candidateIndex, size_t &entryIndex, uint64_t &assetIdentity,
	unsigned int &visualEmphasis, double &visualFootprint,
	double &aggregateVisualFootprint, uint64_t &sourcePopulation) const
{
    if (candidateIndex >= this->structuralCoveragePreviewCandidates.size())
	return FALSE;
    const StructuralCoveragePreviewCandidateRecord &candidate =
	this->structuralCoveragePreviewCandidates[candidateIndex];
    entryIndex = candidate.entryIndex;
    assetIdentity = candidate.assetIdentity;
    visualEmphasis = candidate.visualEmphasis;
    visualFootprint = candidate.visualFootprint;
    aggregateVisualFootprint = candidate.aggregateVisualFootprint;
    sourcePopulation = candidate.sourcePopulation;
    return TRUE;
}

void
SoBRLMeshLodSubmitAction::setStructuralPresentationRepair(SbBool repair)
{
    this->structuralPresentationRepair = repair ? TRUE : FALSE;
}

void
SoBRLMeshLodSubmitAction::setStructuralTerminalProxy(SbBool terminalProxy)
{
    this->structuralTerminalProxy = terminalProxy ? TRUE : FALSE;
}

void
SoBRLMeshLodSubmitAction::setPointRelaxationPreload(SbBool preload)
{
    this->pointRelaxationPreload = preload ? TRUE : FALSE;
}

void
SoBRLMeshLodSubmitAction::setStructuralCoverageCostReservation(size_t cost)
{
    this->structuralCoverageCostReservation = cost;
}

void
SoBRLMeshLodSubmitAction::setSelectedOccurrenceCount(size_t count)
{
    this->selectedOccurrenceCount = count;
}

size_t
SoBRLMeshLodSubmitAction::getSelectedOccurrenceCount(void) const
{
    return this->selectedOccurrenceCount;
}

void
SoBRLMeshLodSubmitAction::setGeneration(uint64_t newGeneration)
{
    this->generation = newGeneration;
}

uint64_t
SoBRLMeshLodSubmitAction::getGeneration(void) const
{
    return this->generation;
}

void
SoBRLMeshLodSubmitAction::setRevisions(uint64_t newViewRevision,
				       uint64_t newPolicyRevision)
{
    this->viewRevision = newViewRevision;
    this->policyRevision = newPolicyRevision;
}

void
SoBRLMeshLodSubmitAction::setProvider(const char *newProviderId,
				      const char *newProviderVersion)
{
    this->providerId = newProviderId ? newProviderId : "";
    this->providerVersion = newProviderVersion ? newProviderVersion : "";
}

void
SoBRLMeshLodSubmitAction::setQualityTier(int newQualityTier)
{
    this->qualityTier = newQualityTier;
}

void
SoBRLMeshLodSubmitAction::setRefreshMissing(SbBool newRefreshMissing)
{
    this->refreshMissing = newRefreshMissing ? TRUE : FALSE;
}

void
SoBRLMeshLodSubmitAction::setReset(SbBool newResetExisting)
{
    this->resetExisting = newResetExisting ? TRUE : FALSE;
}

void
SoBRLMeshLodSubmitAction::setForcedCut(int cut)
{
    this->useForcedCut = TRUE;
    this->forcedCut = cut < 0 ? 0 : cut;
}

void
SoBRLMeshLodSubmitAction::clearForcedCut(void)
{
    this->useForcedCut = FALSE;
    this->forcedCut = 0;
}

SbBool
SoBRLMeshLodSubmitAction::hasForcedCut(void) const
{
    return this->useForcedCut;
}

int
SoBRLMeshLodSubmitAction::getForcedCut(void) const
{
    return this->forcedCut;
}

void
SoBRLMeshLodSubmitAction::setRequireLodBacked(SbBool newRequireLodBacked)
{
    this->requireLodBacked = newRequireLodBacked ? TRUE : FALSE;
}

SbBool
SoBRLMeshLodSubmitAction::getRequireLodBacked(void) const
{
    return this->requireLodBacked;
}

void
SoBRLMeshLodSubmitAction::setAllowCutDowngrade(SbBool allow)
{
    this->allowCutDowngrade = allow ? TRUE : FALSE;
}

SbBool
SoBRLMeshLodSubmitAction::getAllowCutDowngrade(void) const
{
    return this->allowCutDowngrade;
}

void
SoBRLMeshLodSubmitAction::setAllowRetainedRefinement(SbBool allow)
{
    this->allowRetainedRefinement = allow ? TRUE : FALSE;
}

SbBool
SoBRLMeshLodSubmitAction::getAllowRetainedRefinement(void) const
{
    return this->allowRetainedRefinement;
}

void
SoBRLMeshLodSubmitAction::setCutHysteresisEnabled(SbBool enabled)
{
    this->cutHysteresisEnabled = enabled ? TRUE : FALSE;
}

SbBool
SoBRLMeshLodSubmitAction::getCutHysteresisEnabled(void) const
{
    return this->cutHysteresisEnabled;
}

void
SoBRLMeshLodSubmitAction::setAllowResidentPrefetch(SbBool allow)
{
    this->allowResidentPrefetch = allow ? TRUE : FALSE;
}

SbBool
SoBRLMeshLodSubmitAction::getAllowResidentPrefetch(void) const
{
    return this->allowResidentPrefetch;
}

void
SoBRLMeshLodSubmitAction::setAllowResidentPrefetchPastAllocation(SbBool allow)
{
    this->allowResidentPrefetchPastAllocation = allow ? TRUE : FALSE;
}

SbBool
SoBRLMeshLodSubmitAction::getAllowResidentPrefetchPastAllocation(void) const
{
    return this->allowResidentPrefetchPastAllocation;
}

void
SoBRLMeshLodSubmitAction::setRefinementCutCeiling(int cut)
{
    this->refinementCutCeiling = cut;
}

int
SoBRLMeshLodSubmitAction::getRefinementCutCeiling(void) const
{
    return this->refinementCutCeiling;
}

void
SoBRLMeshLodSubmitAction::setPreserveMeshCoverage(SbBool preserve)
{
    this->preserveMeshCoverage = preserve ? TRUE : FALSE;
}

SbBool
SoBRLMeshLodSubmitAction::getPreserveMeshCoverage(void) const
{
    return this->preserveMeshCoverage;
}

void
SoBRLMeshLodSubmitAction::setRefinementCostBudget(size_t additionalCost)
{
    this->refinementCostBudget = additionalCost;
}

size_t
SoBRLMeshLodSubmitAction::getRefinementCostBudget(void) const
{
    return this->refinementCostBudget;
}

size_t
SoBRLMeshLodSubmitAction::getRefinementCostBudgetUsed(void) const
{
    return this->refinementCostBudgetUsed;
}

void
SoBRLMeshLodSubmitAction::setInitialProviderCostBudget(size_t cost)
{
    this->initialProviderCostBudget = cost;
}

size_t
SoBRLMeshLodSubmitAction::getInitialProviderCostBudget(void) const
{
    return this->initialProviderCostBudget;
}

unsigned int
SoBRLMeshLodSubmitAction::getRefinementBudgetBlockedCount(void) const
{
    return this->refinementBudgetBlockedCount;
}

unsigned int
SoBRLMeshLodSubmitAction::getMissingMeshBudgetBlockedCount(void) const
{
    return this->missingMeshBudgetBlockedCount;
}

unsigned int
SoBRLMeshLodSubmitAction::getRetainedQualityLimitedCount(void) const
{
    return this->retainedQualityLimitedCount;
}

unsigned int
SoBRLMeshLodSubmitAction::getRetainedAdmissionBlockedCount(void) const
{
    return this->retainedAdmissionBlockedCount;
}

void
SoBRLMeshLodSubmitAction::setOneOverBudgetRefinementLimit(size_t excessCost)
{
    this->oneOverBudgetRefinementLimit = excessCost;
}

size_t
SoBRLMeshLodSubmitAction::getOneOverBudgetRefinementLimit(void) const
{
    return this->oneOverBudgetRefinementLimit;
}

SbBool
SoBRLMeshLodSubmitAction::getOneOverBudgetRefinementUsed(void) const
{
    return this->oneOverBudgetRefinementUsed;
}

void
SoBRLMeshLodSubmitAction::setTransitionLimitedRefinement(SbBool limited)
{
    this->transitionLimitedRefinement = limited ? TRUE : FALSE;
}

SbBool
SoBRLMeshLodSubmitAction::getTransitionLimitedRefinement(void) const
{
    return this->transitionLimitedRefinement;
}

SbBool
mesh_lod_can_draw_chunks(
    const BObolLodProgressiveMeshPtr &progressiveMesh,
    const std::vector<uint32_t> &chunkIds, int cut)
{
    if (!progressiveMesh)
	return FALSE;
    return chunkIds.empty() ? progressiveMesh->canDrawCut(cut) :
	progressiveMesh->canDrawChunksAtCut(chunkIds, cut);
}

/* An empty chunk list has two distinct meanings.  Before view projection it
 * means "use the complete hierarchy"; after an exact spatial projection it
 * means that this occurrence has no visible pages.  Keep that distinction at
 * every retained-residency decision so a culled occurrence cannot fall back
 * to the whole-mesh prefix and enqueue work which has no view-local output. */
SbBool
mesh_lod_request_has_empty_spatial_demand(
    const BObolLodProgressiveMeshPtr &progressiveMesh,
    const BObolLodRequest &request)
{
    return progressiveMesh && progressiveMesh->hasSpatialClusters() &&
	request.spatialProjectionValid && request.requiredChunks.empty() ?
	TRUE : FALSE;
}

SbBool
mesh_lod_can_draw_request(
    const BObolLodProgressiveMeshPtr &progressiveMesh,
    const BObolLodRequest &request, int cut)
{
    if (mesh_lod_request_has_empty_spatial_demand(progressiveMesh, request))
	return TRUE;
    return mesh_lod_can_draw_chunks(
	progressiveMesh, request.requiredChunks, cut);
}

static BObolLodCounts
mesh_lod_chunk_counts(
    const BObolLodProgressiveMeshPtr &progressiveMesh,
    const std::vector<uint32_t> &chunkIds, int cut, SbBool hasNormals,
    bool hierarchy)
{
    BObolLodCounts counts;
    if (!progressiveMesh)
	return counts;
    if (!chunkIds.empty()) {
	const SbBool available = hierarchy ?
	    progressiveMesh->hierarchyCountsForChunksAtCut(
		chunkIds, cut, hasNormals, &counts) :
	    progressiveMesh->countsForChunksAtCut(
		chunkIds, cut, hasNormals, &counts);
	if (available)
	    return counts;
    }
    return bobol_lod_progressive_counts(
	progressiveMesh, cut, hasNormals);
}

BObolLodCounts
mesh_lod_request_counts(
    const BObolLodProgressiveMeshPtr &progressiveMesh,
    const BObolLodRequest &request, int cut, SbBool hasNormals,
    bool hierarchy)
{
    if (mesh_lod_request_has_empty_spatial_demand(progressiveMesh, request))
	return BObolLodCounts();
    return mesh_lod_chunk_counts(progressiveMesh, request.requiredChunks,
	cut, hasNormals, hierarchy);
}

/* Return the next transition which changes the cumulative face population.
 * Quantization-only cuts preceding that transition are free and are folded
 * into it.  If no later population exists, the richest requested snap cut
 * is itself the useful (zero-face-cost) transition. */
int
mesh_lod_next_population_cut(
    const BObolLodProgressiveMeshPtr &progressiveMesh,
    const std::vector<uint32_t> &chunkIds, int activeCut, int preferredCut)
{
    if (!progressiveMesh || preferredCut <= activeCut)
	return activeCut;
    preferredCut = std::min(preferredCut,
	progressiveMesh->maximumCut());
    const size_t activeFaces = activeCut >= 0 ?
	mesh_lod_chunk_counts(progressiveMesh, chunkIds,
	    activeCut, FALSE, true).faceCount : 0;
    for (int cut = activeCut + 1; cut <= preferredCut; ++cut)
	if (mesh_lod_chunk_counts(progressiveMesh, chunkIds,
		cut, FALSE, true).faceCount > activeFaces)
	    return cut;
    return preferredCut;
}

/* Active zoom has two independent obligations: keep the current frame inside
 * its measured presentation allowance, and make newly demanded data resident
 * soon enough for a later quality frame to use it.  Loading the complete
 * requested suffix in one task satisfies the second obligation eventually,
 * but a single large asset (Lucy is the canonical example) may then publish
 * nothing for several seconds.  Conversely, advancing exactly one populated
 * cut at a time makes a modest suffix walk through several visibly blocky
 * frames even when it fits comfortably in the worker memory allowance.
 *
 * Admit the richest prefix whose complete preparation working set fits one
 * bounded prefetch quantum.  If the current population already exceeds that
 * quantum, the next population-bearing cut is still allowed so exceptional
 * assets cannot deadlock.  Quantization-only cuts remain free.
 *
 * Quiet convergence deliberately does not use this helper: once input has
 * stopped, a direct admitted prefetch avoids whole-scene level walking. */
int
mesh_lod_bounded_resident_prefetch_cut(
    const BObolLodProgressiveMeshPtr &progressiveMesh,
    const std::vector<uint32_t> &chunkIds, int requestedCut,
    SbBool hasNormals, int drawMode, BObolLodService *service,
    SbBool transitionLimited)
{
    if (!progressiveMesh || requestedCut < 0 || !transitionLimited)
	return requestedCut;
    const int residentCut = progressiveMesh->residentCut();
    if (residentCut < progressiveMesh->minimumCut() ||
	requestedCut <= residentCut)
	return requestedCut;

    constexpr size_t minimumQuantum = 64ULL * 1024ULL * 1024ULL;
    constexpr size_t maximumQuantum = 512ULL * 1024ULL * 1024ULL;
    size_t quantum = maximumQuantum;
    if (service) {
	const size_t workingLimit = service->getWorkingSetLimit();
	if (workingLimit != SIZE_MAX) {
	    const size_t half = workingLimit / 2;
	    quantum = std::min(maximumQuantum,
		std::max(half, std::min(workingLimit, minimumQuantum)));
	}
    }
    for (int cut = requestedCut; cut > residentCut; --cut) {
	const BObolLodCounts counts = mesh_lod_chunk_counts(
	    progressiveMesh, chunkIds, cut, hasNormals, true);
	const size_t estimate = mesh_lod_resident_working_set_estimate(
	    counts.pointCount, counts.faceCount, hasNormals, drawMode);
	if (estimate <= quantum)
	    return cut;
    }
    return mesh_lod_next_population_cut(
	progressiveMesh, chunkIds, residentCut, requestedCut);
}

/* Publishing an admitted cut before a speculative resident suffix prevents
 * one exceptional mesh from remaining unchanged for several seconds.  The
 * same split is actively harmful for a many-leaf scene: it turns one batched
 * cache wave into two owner-thread results per small object.  Only split a
 * delivery whose complete prepared generation is large enough to have
 * material worker latency.  The existing bounded-prefetch helper remains the
 * memory authority; this threshold only chooses one atomic result or two. */
int
mesh_lod_visible_first_delivery_cut(
    const BObolLodProgressiveMeshPtr &progressiveMesh,
    const std::vector<uint32_t> &chunkIds, int currentPresentationCut,
    int admittedPresentationCut, int desiredResidentCut, SbBool hasNormals,
    int drawMode)
{
    if (!progressiveMesh || desiredResidentCut < 0)
	return desiredResidentCut;

    constexpr size_t visibleFirstWorkingSetThreshold =
	64ULL * 1024ULL * 1024ULL;
    const BObolLodCounts counts = mesh_lod_chunk_counts(
	progressiveMesh, chunkIds, desiredResidentCut, hasNormals, true);
    const size_t workingSet = mesh_lod_resident_working_set_estimate(
	counts.pointCount, counts.faceCount, hasNormals, drawMode);
    return BObolLodDeliveryPolicy::visibleFirstCut(
	currentPresentationCut, admittedPresentationCut, desiredResidentCut,
	workingSet > visibleFirstWorkingSetThreshold);
}

SbBool
SoBRLMeshLodSubmitAction::reserveRefinementCost(
    const BObolLodProgressiveMeshPtr &progressiveMesh,
    const std::vector<uint32_t> &chunkIds, int activeCut, int nextCut,
    int drawMode, SbBool hasNormals)
{
    if (!progressiveMesh || nextCut <= activeCut)
	return TRUE;

    const BObolLodCounts activeCounts = activeCut >= 0 ?
	mesh_lod_chunk_counts(progressiveMesh, chunkIds, activeCut,
	    hasNormals, false) : BObolLodCounts();
    const BObolLodCounts nextCounts = mesh_lod_chunk_counts(
	progressiveMesh, chunkIds, nextCut, hasNormals, false);
    const size_t activeCost = bobol_lod_render_cost_units(
	activeCounts, drawMode, 0);
    const size_t nextCost = bobol_lod_render_cost_units(
	nextCounts, drawMode, 0);
    const size_t additionalCost = nextCost > activeCost ?
	nextCost - activeCost : 0;
    if (!additionalCost)
	return TRUE;

    if (this->refinementCostBudget != SIZE_MAX &&
	(this->refinementCostBudgetUsed > this->refinementCostBudget ||
	 additionalCost >
	    this->refinementCostBudget - this->refinementCostBudgetUsed)) {
	if (getenv("BOBOL_LOD_TRACE_BUDGET"))
	    bu_log("BObol LoD refinement cost reservation blocked "
		   "active_cut=%d next_cut=%d active_faces=%zu "
		   "next_faces=%zu added_cost=%zu used_cost=%zu "
		   "budget_cost=%zu\n",
		   activeCut, nextCut,
		   static_cast<size_t>(activeCounts.faceCount),
		   static_cast<size_t>(nextCounts.faceCount),
		   additionalCost, this->refinementCostBudgetUsed,
		   this->refinementCostBudget);
	this->refinementBudgetBlockedCount++;
	return FALSE;
    }

    this->refinementCostBudgetUsed =
	additionalCost > SIZE_MAX - this->refinementCostBudgetUsed ?
	SIZE_MAX : this->refinementCostBudgetUsed + additionalCost;
    return TRUE;
}

int
SoBRLMeshLodSubmitAction::reserveRefinementCut(
    const BObolLodProgressiveMeshPtr &progressiveMesh,
    const std::vector<uint32_t> &chunkIds, int activeCut, int preferredCut,
    int drawMode, SbBool hasNormals)
{
    if (preferredCut <= activeCut)
	return activeCut;

    /* The renderer-wide ceiling is reversible FPS state, not permission for
     * the occurrence allocator to advance invisibly behind it.  Keep an
     * already richer retained cut intact, but admit no new cut above the
     * presentation frontier. */
    if (this->refinementCutCeiling >= 0) {
	if (activeCut >= this->refinementCutCeiling)
	    return activeCut;
	preferredCut = std::min(
	    preferredCut, this->refinementCutCeiling);
	if (preferredCut <= activeCut)
	    return activeCut;
    }

    /*
     * A PoP cut is not necessarily a useful scheduling quantum: adjacent cuts
     * may add no population at all, while another step may add millions of
     * faces.  Select the richest cumulative prefix whose complete marginal
     * cost fits the remaining measured scene allowance.  This preserves the
     * frame budget but avoids manufacturing one provider task, publication,
     * and whole-scene rediscovery pass per cut.
     */
    if (!progressiveMesh)
	return activeCut;
    if (this->transitionLimitedRefinement &&
	this->refinementCostBudget != SIZE_MAX)
	preferredCut = mesh_lod_next_population_cut(
	    progressiveMesh, chunkIds, activeCut, preferredCut);
    const BObolLodCounts activeCounts = activeCut >= 0 ?
	mesh_lod_chunk_counts(progressiveMesh, chunkIds, activeCut,
	    hasNormals, false) : BObolLodCounts();
    const size_t activeCost = bobol_lod_render_cost_units(
	activeCounts, drawMode, 0);
    if (this->refinementCostBudget == SIZE_MAX) {
	(void)this->reserveRefinementCost(
	    progressiveMesh, chunkIds, activeCut, preferredCut, drawMode,
	    hasNormals);
	return preferredCut;
    }
    const size_t remaining =
	this->refinementCostBudgetUsed >= this->refinementCostBudget ?
	    0 : this->refinementCostBudget -
		this->refinementCostBudgetUsed;
    for (int cut = preferredCut; cut > activeCut; --cut) {
	const BObolLodCounts cutCounts = mesh_lod_chunk_counts(
	    progressiveMesh, chunkIds, cut, hasNormals, false);
	const size_t cutCost = bobol_lod_render_cost_units(
	    cutCounts, drawMode, 0);
	const size_t additionalCost = cutCost > activeCost ?
	    cutCost - activeCost : 0;
	if (additionalCost > remaining)
	    continue;
	this->refinementCostBudgetUsed =
	    additionalCost >
		    SIZE_MAX - this->refinementCostBudgetUsed ?
		SIZE_MAX :
		this->refinementCostBudgetUsed + additionalCost;
	return cut;
    }

    /* The ordinary predictor cannot learn a discontinuous PoP transition it
     * never renders.  A controller may grant one bounded scene-global trial:
     * select only the next populated prefix, consume all ordinary remainder,
     * and admit no more than the explicitly bounded excess.  Keeping the
     * complete marginal charge in refinementCostBudgetUsed makes subsequent
     * scene-wide accounting conservative even though it exceeds the nominal
     * action budget. */
    if (this->oneOverBudgetRefinementLimit > 0 &&
	!this->oneOverBudgetRefinementUsed) {
	const int trialCut = mesh_lod_next_population_cut(
	    progressiveMesh, chunkIds, activeCut, preferredCut);
	if (trialCut > activeCut) {
	    const BObolLodCounts trialCounts = mesh_lod_chunk_counts(
		progressiveMesh, chunkIds, trialCut, hasNormals, false);
	    const size_t trialCost = bobol_lod_render_cost_units(
		trialCounts, drawMode, 0);
	    const size_t additionalCost = trialCost > activeCost ?
		trialCost - activeCost : 0;
	    const size_t excessCost = additionalCost > remaining ?
		additionalCost - remaining : 0;
	    if (additionalCost && excessCost > 0 &&
		excessCost <= this->oneOverBudgetRefinementLimit) {
		this->refinementCostBudgetUsed =
		    additionalCost >
			    SIZE_MAX - this->refinementCostBudgetUsed ?
			SIZE_MAX :
			this->refinementCostBudgetUsed + additionalCost;
		this->oneOverBudgetRefinementUsed = TRUE;
		return trialCut;
	    }
	}
    }
    this->refinementBudgetBlockedCount++;
    return activeCut;
}

int
SoBRLMeshLodSubmitAction::reserveResidentProgressiveCut(
    const BObolCompactResidentProgressiveSummary &progressive,
    int activeCut, int preferredCut, int drawMode)
{
    if (!progressive.valid || activeCut < progressive.minimumCut ||
	activeCut > progressive.residentCut ||
	preferredCut < progressive.minimumCut ||
	preferredCut > progressive.residentCut)
	return activeCut;
    if (preferredCut <= activeCut)
	return preferredCut;

    if (this->refinementCutCeiling >= 0) {
	if (activeCut >= this->refinementCutCeiling)
	    return activeCut;
	preferredCut = std::min(preferredCut,
	    this->refinementCutCeiling);
	if (preferredCut <= activeCut)
	    return activeCut;
    }

    const auto renderCost = [&progressive, drawMode](int cut) {
	BObolLodCounts counts;
	const size_t primitives = progressive.primitiveCounts[
	    static_cast<size_t>(cut)];
	counts.lineCount = primitives;
	counts.pointCount = primitives > SIZE_MAX / 2 ? SIZE_MAX :
	    primitives * 2;
	return bobol_lod_render_cost_units(counts, drawMode, 0);
    };
    const size_t activeCost = renderCost(activeCut);
    if (this->refinementCostBudget == SIZE_MAX)
	return preferredCut;

    const size_t remaining = this->refinementCostBudgetUsed >=
	this->refinementCostBudget ? 0 :
	this->refinementCostBudget - this->refinementCostBudgetUsed;
    if (this->transitionLimitedRefinement) {
	const size_t activePopulation =
	    progressive.primitiveCounts[static_cast<size_t>(activeCut)];
	for (int cut = activeCut + 1; cut < preferredCut; ++cut) {
	    if (progressive.primitiveCounts[static_cast<size_t>(cut)] >
		    activePopulation) {
		preferredCut = cut;
		break;
	    }
	}
    }
    for (int cut = preferredCut; cut > activeCut; --cut) {
	const size_t cutCost = renderCost(cut);
	const size_t additionalCost = cutCost > activeCost ?
	    cutCost - activeCost : 0;
	if (additionalCost > remaining)
	    continue;
	this->refinementCostBudgetUsed =
	    additionalCost > SIZE_MAX - this->refinementCostBudgetUsed ?
		SIZE_MAX : this->refinementCostBudgetUsed + additionalCost;
	return cut;
    }
    this->refinementBudgetBlockedCount++;
    return activeCut;
}

int
SoBRLMeshLodSubmitAction::admitAllocatedRefinementCut(
    const BObolLodProgressiveMeshPtr &progressiveMesh,
    const std::vector<uint32_t> &chunkIds, int activeCut, int preferredCut,
    int drawMode, SbBool hasNormals, SbBool allocationCoversCut)
{
    /* A committed occurrence allocation has already charged this complete
     * marginal cost.  A later presentation/provider pass may make the cut
     * drawable after a resident suffix arrives, but must not charge the
     * ordinary per-pass allowance a second time. */
    if (allocationCoversCut)
	return preferredCut;
    return this->reserveRefinementCut(progressiveMesh, chunkIds, activeCut,
	preferredCut, drawMode, hasNormals);
}

SbBool
SoBRLMeshLodSubmitAction::reserveInitialCost(
    uint64_t sourceFaces, uint64_t sourcePoints, int drawMode,
    size_t &providerCostAllowance)
{
    providerCostAllowance = 0;
    if (this->pointRelaxationPreload) {
	/* The old point cut still hides this prefix.  Ask the provider for its
	 * minimum drawable population; the candidate's exact framebuffer and
	 * retained allocation price presentation only after threshold commit.
	 * Service working-set and resident-memory admission remain authoritative
	 * over this bounded selective preload. */
	static constexpr size_t minimumPrefixCostAllowance = 1;
	providerCostAllowance = minimumPrefixCostAllowance;
	return TRUE;
    }
    if (this->refinementCostBudget == SIZE_MAX)
	return TRUE;

    /* The exact minimum populated prefix is not known until the provider has
     * read the PoP hierarchy.  Reserve a conservative first-cut estimate here
     * so a warm many-leaf scene can admit a useful wave without either
     * scheduling every mesh at once or walking only a handful of leaves per
     * frame.  The result's exact face count becomes the next frame's measured
     * active population. */
    /* A first PoP mesh must be recognizable, not merely nonempty.  About
     * eight thousand faces corresponds to a deliberately coarse screen-error
     * band for a prominent large mesh such as Lucy, while the aggregate scene
     * reservation below limits how many such prefixes may enter one wave.
     * Small assets are still charged at their exact source population. */
    static const size_t recognizableBootstrapFaces = 8192;
    const size_t provisionalFirstCutFaces = recognizableBootstrapFaces;
    const size_t knownFaces =
	sourceFaces > static_cast<uint64_t>(SIZE_MAX) ? SIZE_MAX :
	static_cast<size_t>(sourceFaces);
    const size_t reserveFaces = knownFaces ?
	std::min(knownFaces, provisionalFirstCutFaces) :
	provisionalFirstCutFaces;
    const size_t knownPoints = sourcePoints > static_cast<uint64_t>(SIZE_MAX) ?
	SIZE_MAX : static_cast<size_t>(sourcePoints);
    BObolLodCounts provisionalCounts;
    provisionalCounts.faceCount = reserveFaces;
    provisionalCounts.pointCount = knownPoints ?
	std::min(knownPoints, reserveFaces * 2) : reserveFaces;
    const size_t estimatedReserveCost = bobol_lod_render_cost_units(
	provisionalCounts, drawMode, 1);
    /* A structural repair owns an exact, closed occurrence frontier.  Split
     * the framebuffer-proven marginal allowance across that population
     * instead of guessing a face count.  Guessing made convergence depend on
     * producer cut density: an overestimate serialized box replacement while
     * an underestimate admitted an unbounded wave.  The provider may need to
     * exceed its share to produce its indivisible minimum prefix; that exact
     * population is measured by the hard frame deadline after publication. */
    if (this->structuralPresentationRepair &&
	!this->structuralCoverageCostReservation) {
	this->refinementBudgetBlockedCount++;
	return FALSE;
    }
    /* A complete compact source profile permits direct mesh admission.  Its
     * source counts give the shared scene budget a materially better price
     * than an equal per-occurrence split: small parts return unused capacity
     * to the same pass and prominent larger parts may spend it.  Unknown or
     * large scenes retain the equal share so no one cold asset can monopolize
     * the bounded structural wave. */
    const bool directMeshStructuralRepair =
	this->structuralPresentationRepair &&
	this->allowTerminalMeshAdmission;
    const size_t reserveCost = this->structuralPresentationRepair &&
	!directMeshStructuralRepair ?
	    this->structuralCoverageCostReservation : estimatedReserveCost;

    /*
     * Structural leaf proxies are the coverage guarantee.  A minimum PoP
     * mesh is richer data and must obey the same aggregate scene budget as
     * every later prefix.  Exempting first meshes admitted one minimum cut
     * for every visible leaf: thousands of modest meshes then exceeded the
     * calibrated population by orders of magnitude and caused a single
     * multi-hundred-millisecond upload frame.
     *
     * Mark the blocked wave so the controller presents and calibrates what it
     * admitted, then resumes with a larger measured allowance.  Preserving an
     * already active mesh never grants permission to create a new mesh beyond
     * this budget.
     */
    const size_t remaining = this->refinementCostBudgetUsed >=
	this->refinementCostBudget ? 0 :
	this->refinementCostBudget - this->refinementCostBudgetUsed;
    if (reserveCost > remaining) {
	this->refinementBudgetBlockedCount++;
	return FALSE;
    }

    size_t admittedCost = reserveCost;
    if (this->initialProviderCostBudget) {
	/* One uncovered visible occurrence may use the renderer's complete
	 * first-pass allowance.  Cap it at an estimated full source cost so a
	 * modest mesh does not consume budget which later sources can use.  PoP
	 * hierarchy metadata is the final authority in the worker. */
	BObolLodCounts sourceCounts;
	sourceCounts.faceCount = knownFaces;
	sourceCounts.pointCount = knownPoints;
	sourceCounts.normalCount = knownPoints;
	const size_t sourceCost = bobol_lod_render_cost_units(
	    sourceCounts, drawMode, 1);
	const size_t remainingAfterReservation =
	    this->refinementCostBudgetUsed >=
		this->refinementCostBudget ? 0 :
	    this->refinementCostBudget - this->refinementCostBudgetUsed;
	admittedCost = std::max(reserveCost,
	    std::min(this->initialProviderCostBudget,
		std::min(sourceCost, remainingAfterReservation)));
    }
    this->refinementCostBudgetUsed =
	admittedCost > SIZE_MAX - this->refinementCostBudgetUsed ?
	    SIZE_MAX : this->refinementCostBudgetUsed + admittedCost;
    providerCostAllowance = admittedCost;
    return TRUE;
}

SbBool
SoBRLMeshLodSubmitAction::reserveInitialCost(
    const BObolLodCounts &counts, int drawMode)
{
    const size_t cost = bobol_lod_render_cost_units(counts, drawMode, 1);
    if (this->refinementCostBudget != SIZE_MAX &&
	(this->refinementCostBudgetUsed > this->refinementCostBudget ||
	 cost >
	    this->refinementCostBudget - this->refinementCostBudgetUsed)) {
	this->refinementBudgetBlockedCount++;
	return FALSE;
    }
    this->refinementCostBudgetUsed =
	cost > SIZE_MAX - this->refinementCostBudgetUsed ?
	SIZE_MAX : this->refinementCostBudgetUsed + cost;
    return TRUE;
}

SbBool
SoBRLMeshLodSubmitAction::reserveReplacementCost(
    const BObolLodCounts &currentCounts,
    const BObolLodCounts &replacementCounts, int drawMode)
{
    const size_t currentCost = bobol_lod_render_cost_units(
	currentCounts, drawMode, 1);
    const size_t replacementCost = bobol_lod_render_cost_units(
	replacementCounts, drawMode, 1);
    const size_t additionalCost = replacementCost > currentCost ?
	replacementCost - currentCost : 0;
    if (this->refinementCostBudget != SIZE_MAX &&
	(this->refinementCostBudgetUsed > this->refinementCostBudget ||
	 additionalCost > this->refinementCostBudget -
	    this->refinementCostBudgetUsed)) {
	this->refinementBudgetBlockedCount++;
	return FALSE;
    }
    this->refinementCostBudgetUsed =
	additionalCost > SIZE_MAX - this->refinementCostBudgetUsed ?
	    SIZE_MAX : this->refinementCostBudgetUsed + additionalCost;
    return TRUE;
}

void
SoBRLMeshLodSubmitAction::setViewLodState(
    BObolViewLodState *newViewState)
{
    this->viewState = newViewState;
}

void
SoBRLMeshLodSubmitAction::setProjectedDemandCache(
    BObolLodProjectedDemandCache *cache)
{
    this->projectedDemandCache = cache;
}

const BObolViewLodState *
SoBRLMeshLodSubmitAction::getViewLodState(void) const
{
    return this->viewState;
}

void
SoBRLMeshLodSubmitAction::setCompactEntryRange(size_t first, size_t count)
{
    this->compactEntryFirst = first;
    this->compactEntryLimit = count;
}

void
SoBRLMeshLodSubmitAction::setCompactEntryPlan(
    const std::vector<size_t> &entryIndices)
{
    this->compactEntryPlan = entryIndices;
    this->compactEntryPlanView = NULL;
    this->compactEntryPlanSupplied = TRUE;
}

void
SoBRLMeshLodSubmitAction::setCompactEntryPlanView(
    const std::vector<size_t> *entryIndices)
{
    this->compactEntryPlanView = entryIndices;
    this->compactEntryPlanSupplied = entryIndices ? TRUE : FALSE;
}

void
SoBRLMeshLodSubmitAction::getCompactEntryPlan(
    std::vector<size_t> &entryIndices) const
{
    entryIndices = this->compactEntryPlanView ?
	*this->compactEntryPlanView : this->compactEntryPlan;
}

void
SoBRLMeshLodSubmitAction::setSubmissionTaskLimit(size_t taskCount)
{
    this->submissionTaskLimit = taskCount;
}

void
SoBRLMeshLodSubmitAction::setSubmissionTimeLimit(uint64_t microseconds)
{
    this->submissionTimeLimitMicroseconds = microseconds;
}

void
SoBRLMeshLodSubmitAction::setRetainedSceneCostBudget(size_t totalCost)
{
    this->retainedSceneCostBudget = totalCost;
}

size_t
SoBRLMeshLodSubmitAction::getRetainedSceneCostBudgetUsed(void) const
{
    return this->retainedSceneCostBudgetUsed;
}

void
SoBRLMeshLodSubmitAction::setRetainedSceneUpgradeCostBudget(
    size_t additionalCost)
{
    this->retainedSceneUpgradeCostBudget = additionalCost;
}

size_t
SoBRLMeshLodSubmitAction::getRetainedSceneUpgradeCostBudgetUsed(void) const
{
    return this->retainedSceneUpgradeCostBudgetUsed;
}

void
SoBRLMeshLodSubmitAction::setRetainedSceneMaximumNormalizedError(double error)
{
    this->retainedSceneMaximumNormalizedError =
	std::isfinite(error) && error > 0.0 ? error :
	std::numeric_limits<double>::infinity();
}

double
SoBRLMeshLodSubmitAction::getRetainedSceneMaximumNormalizedError(void) const
{
    return this->retainedSceneMaximumNormalizedError;
}

size_t
SoBRLMeshLodSubmitAction::getCompactEntryNext(void) const
{
    return this->compactEntryNext;
}

size_t
SoBRLMeshLodSubmitAction::getCompactEntryTotal(void) const
{
    return this->compactEntryTotal;
}

SbBool
SoBRLMeshLodSubmitAction::hasDeferredCompactEntries(void) const
{
    return this->deferredCompactEntries;
}

unsigned int
SoBRLMeshLodSubmitAction::getVisitedMeshCount(void) const
{
    return this->visitedMeshCount;
}

unsigned int
SoBRLMeshLodSubmitAction::getSubmittedTaskCount(void) const
{
    return this->submittedTaskCount;
}

unsigned int
SoBRLMeshLodSubmitAction::getUpdatedCutCount(void) const
{
    return this->updatedCutCount;
}

unsigned int
SoBRLMeshLodSubmitAction::getPendingRetainedRefinementCount(void) const
{
    return this->pendingRetainedRefinementCount;
}

unsigned int
SoBRLMeshLodSubmitAction::getDeferredMeshDemandCount(void) const
{
    return this->deferredMeshDemandCount;
}

unsigned int
SoBRLMeshLodSubmitAction::getPendingResidentRefinementCount(void) const
{
    return this->pendingResidentRefinementCount;
}

unsigned int
SoBRLMeshLodSubmitAction::getSkippedMeshCount(void) const
{
    return this->skippedMeshCount;
}

size_t
SoBRLMeshLodSubmitAction::getVisibleMeshCount(void) const
{
    return this->visibleMeshCount;
}

size_t
SoBRLMeshLodSubmitAction::getCoveredVisibleMeshCount(void) const
{
    return this->coveredVisibleMeshCount;
}

const std::vector<std::pair<size_t, SbBool>> &
SoBRLMeshLodSubmitAction::getCompactEntryVisibilityObservations(void) const
{
    return this->compactEntryVisibilityObservations;
}

const SbString &
SoBRLMeshLodSubmitAction::getDiagnostics(void) const
{
    return this->diagnostics;
}

void
SoBRLMeshLodSubmitAction::beginTraversal(SoNode *node)
{
    this->visitedMeshCount = 0;
    this->submittedTaskCount = 0;
    this->updatedCutCount = 0;
    this->pendingRetainedRefinementCount = 0;
    this->deferredMeshDemandCount = 0;
    this->pendingResidentRefinementCount = 0;
    this->refinementCostBudgetUsed = 0;
    this->refinementBudgetBlockedCount = 0;
    this->missingMeshBudgetBlockedCount = 0;
    this->retainedQualityLimitedCount = 0;
    this->retainedAdmissionBlockedCount = 0;
    this->oneOverBudgetRefinementUsed = FALSE;
    this->retainedSceneCostBudgetUsed = 0;
    this->retainedSceneUpgradeCostBudgetUsed = 0;
    this->retainedRecoveredOccurrences.clear();
    this->skippedMeshCount = 0;
    this->visibleMeshCount = 0;
    this->coveredVisibleMeshCount = 0;
    this->structuralCoveragePreviewCount = 0;
    this->structuralCoveragePreviewCandidates.clear();
    this->compactEntryVisibilityObservations.clear();
    this->diagnosticCount = 0;
    this->suppressedDiagnosticCount = 0;
    this->diagnostics = "";
    this->compactEntryNext = this->compactEntryFirst;
    this->compactEntryTotal = 0;
    this->deferredCompactEntries = FALSE;
    this->traverse(node);
    if (this->suppressedDiagnosticCount > 0) {
	if (this->diagnostics.getLength() > 0)
	    this->diagnostics += "\n";
	SbString summary;
	summary.sprintf("<summary>: %u additional per-occurrence diagnostics "
	    "suppressed", this->suppressedDiagnosticCount);
	this->diagnostics += summary;
    }
    this->deferredCompactEntries =
	this->compactEntryNext < this->compactEntryTotal ? TRUE : FALSE;
}

void
SoBRLMeshLodSubmitAction::nodeAction(SoAction *action, SoNode *node)
{
    if (node->isOfType(SoGroup::getClassTypeId()))
	node->doAction(action);
}


void
SoBRLMeshLodSubmitAction::appendDiagnostic(const SbString &target,
	const char *message)
{
    /* Diagnostics are evidence, not a per-leaf event log.  A resident
     * 100,000-leaf scene used to allocate and copy megabytes of identical
     * text on every camera epoch. */
    static const unsigned int diagnosticLimit = 32;
    if (this->diagnosticCount >= diagnosticLimit) {
	this->suppressedDiagnosticCount++;
	return;
    }
    this->diagnosticCount++;
    if (this->diagnostics.getLength() > 0)
	this->diagnostics += "\n";

    this->diagnostics += target.getLength() > 0 ? target : SbString("<unknown>");
    this->diagnostics += ": ";
    this->diagnostics += message ? message : "LoD submit diagnostic";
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
