/*           V I E W _ L O D _ Q U E R I E S . C P P              
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 */

#include "common.h"
#include "view_lod_private.h"

size_t
BObolViewLodState::bindingCount(void) const
{
    return this->meshBindings.size() + this->proxyBindings.size() +
	   this->cadBindings.size();
}

static std::vector<BObolViewLodState::MeshPayloadPtr>
view_lod_unique_payloads(
    const std::unordered_map<std::string,
    BObolViewLodState::MeshPayloadPtr> &bindings)
{
    std::vector<BObolViewLodState::MeshPayloadPtr> payloads;
    std::unordered_set<const BObolViewLodState::MeshPayload *> seen;
    seen.reserve(bindings.size());
    for (std::unordered_map<std::string,
	 BObolViewLodState::MeshPayloadPtr>::const_iterator it =
	     bindings.begin(); it != bindings.end(); ++it) {
	if (!it->second)
	    continue;
	if (seen.insert(it->second.get()).second)
	    payloads.push_back(it->second);
    }

    return payloads;
}

static std::vector<BObolViewLodState::ProxyPayloadPtr>
view_lod_unique_proxy_payloads(
    const std::unordered_map<std::string,
    BObolViewLodState::ProxyPayloadPtr> &bindings)
{
    std::vector<BObolViewLodState::ProxyPayloadPtr> payloads;
    std::unordered_set<const BObolViewLodState::ProxyPayload *> seen;
    seen.reserve(bindings.size());
    for (std::unordered_map<std::string,
	 BObolViewLodState::ProxyPayloadPtr>::const_iterator it =
	     bindings.begin(); it != bindings.end(); ++it) {
	if (!it->second)
	    continue;
	if (seen.insert(it->second.get()).second)
	    payloads.push_back(it->second);
    }

    return payloads;
}

size_t
BObolViewLodState::payloadCount(void) const
{
    return view_lod_unique_payloads(this->meshBindings).size() +
	   view_lod_unique_proxy_payloads(this->proxyBindings).size() +
	   this->cadPayloadCount();
}

size_t
BObolViewLodState::meshPayloadCount(void) const
{
    return view_lod_unique_payloads(this->meshBindings).size();
}

size_t
BObolViewLodState::proxyPayloadCount(int proxyKind) const
{
    std::vector<ProxyPayloadPtr> payloads =
	view_lod_unique_proxy_payloads(this->proxyBindings);
    size_t count = 0;
    for (size_t i = 0; i < payloads.size(); i++) {
	if (!payloads[i] || !payloads[i]->isValid())
	    continue;
	if (proxyKind == BOBOL_LOD_PROXY_NONE ||
	    payloads[i]->proxy.kind == proxyKind)
	    count++;
    }

    return count;
}

size_t
BObolViewLodState::cadPayloadCount(void) const
{
    return this->cadValidPayloadCount;
}

size_t
BObolViewLodState::cadPayloadCountForSource(
    const SoBRLDatabaseSource *source) const
{
    if (!source)
	return 0;
    const auto payloads = this->cadSourceBindings.find(
	view_lod_source_primary_key(source));
    return payloads == this->cadSourceBindings.end() ?
	0 : payloads->second.size();
}

size_t
BObolViewLodState::cadMeshPayloadCount(void) const
{
    return this->cadMeshPayloadCountValue;
}

size_t
BObolViewLodState::cadProgressivePayloadCount(void) const
{
    return view_lod_saturating_add(
	this->cadProgressivePayloadCountValue,
	this->residentCadProgressiveCountValue);
}

SbBool
BObolViewLodState::cadMeshPresentationsReady(void) const
{
    return this->cadPresentableMeshPayloadCount ==
	this->cadMeshPayloadCountValue ? TRUE : FALSE;
}

size_t
BObolViewLodState::residentCadProgressiveCount(void) const
{
    return this->residentCadProgressiveCountValue;
}

int
BObolViewLodState::minimumResidentCadProgressiveActiveCut(void) const
{
    for (size_t cut = 0; cut < Obol::ProgressiveCutLimit; ++cut)
	if (this->residentCadProgressiveActiveCutCounts[cut])
	    return static_cast<int>(cut);
    return -1;
}

int
BObolViewLodState::maximumResidentCadProgressiveActiveCut(void) const
{
    for (size_t cut = Obol::ProgressiveCutLimit; cut > 0; --cut)
	if (this->residentCadProgressiveActiveCutCounts[cut - 1])
	    return static_cast<int>(cut - 1);
    return -1;
}

int
BObolViewLodState::minimumResidentCadProgressiveRequestedCut(void) const
{
    for (size_t cut = 0; cut < Obol::ProgressiveCutLimit; ++cut)
	if (this->residentCadProgressiveRequestedCutCounts[cut])
	    return static_cast<int>(cut);
    return -1;
}

int
BObolViewLodState::maximumResidentCadProgressiveRequestedCut(void) const
{
    for (size_t cut = Obol::ProgressiveCutLimit; cut > 0; --cut)
	if (this->residentCadProgressiveRequestedCutCounts[cut - 1])
	    return static_cast<int>(cut - 1);
    return -1;
}

SbBool
BObolViewLodState::hasCadProgressivePayload(void) const
{
    return this->cadProgressivePayloadCount() > 0 ? TRUE : FALSE;
}

size_t
BObolViewLodState::cadMeshPayloadCountForSource(
    const SoBRLDatabaseSource *source) const
{
    if (!source)
	return 0;
    const auto count = this->cadMeshPayloadCountsBySource.find(
	view_lod_source_primary_key(source));
    return count == this->cadMeshPayloadCountsBySource.end() ?
	0 : count->second;
}

void
BObolViewLodState::unsatisfiedCadOccurrenceKeys(
    const SoBRLDatabaseSource *source,
    uint64_t residentAdmissionRevision,
    std::vector<SbString> &occurrenceKeys) const
{
    occurrenceKeys.clear();
    if (!source)
	return;
    const auto found = this->cadUnsatisfiedOccurrencesBySource.find(
	view_lod_source_primary_key(source));
    if (found == this->cadUnsatisfiedOccurrencesBySource.end())
	return;
    const std::string sourceKey = view_lod_source_primary_key(source);
    const auto sourcePayloads = this->cadSourceBindings.find(sourceKey);
    occurrenceKeys.reserve(found->second.size());
    for (const std::string &key : found->second) {
	/* A resident-memory denial is authoritative only for the capacity
	 * epoch which produced it.  Omitting that occurrence from the sparse
	 * frontier makes hard pressure a stable terminal condition instead of
	 * an idle rescan loop.  Reclamation or a configured-limit increase
	 * advances the service epoch and makes the occurrence actionable again. */
	if (residentAdmissionRevision &&
	    sourcePayloads != this->cadSourceBindings.end()) {
	    const auto payload = sourcePayloads->second.find(key);
	    if (payload != sourcePayloads->second.end() && payload->second &&
		payload->second->memoryLimited &&
		payload->second->residentAdmissionRevision ==
		    residentAdmissionRevision)
		continue;
	}
	occurrenceKeys.push_back(key.c_str());
    }
}

void
BObolViewLodState::retriableMemoryLimitedCadOccurrenceKeys(
    const SoBRLDatabaseSource *source,
    uint64_t residentAdmissionRevision,
    std::vector<SbString> &occurrenceKeys) const
{
    occurrenceKeys.clear();
    if (!source)
	return;
    const std::string sourceKey = view_lod_source_primary_key(source);
    const auto unsatisfied = this->cadUnsatisfiedOccurrencesBySource.find(
	sourceKey);
    const auto sourcePayloads = this->cadSourceBindings.find(sourceKey);
    if (unsatisfied == this->cadUnsatisfiedOccurrencesBySource.end() ||
	sourcePayloads == this->cadSourceBindings.end())
	return;

    occurrenceKeys.reserve(unsatisfied->second.size());
    for (const std::string &key : unsatisfied->second) {
	const auto payload = sourcePayloads->second.find(key);
	if (payload == sourcePayloads->second.end() || !payload->second ||
	    !payload->second->memoryLimited)
	    continue;
	/* A denial from this exact capacity epoch is terminal until the service
	 * reports another genuine reclamation/limit-growth edge. */
	if (residentAdmissionRevision &&
	    payload->second->residentAdmissionRevision ==
		residentAdmissionRevision)
	    continue;
	occurrenceKeys.push_back(key.c_str());
    }
}

SbBool
BObolViewLodState::hasRetriableMemoryLimitedCadPayload(
    uint64_t residentAdmissionRevision) const
{
    if (this->cadUnsatisfiedMemoryLimitedAdmissionRevisionCounts.empty())
	return FALSE;
    if (!residentAdmissionRevision)
	return TRUE;
    return
	this->cadUnsatisfiedMemoryLimitedAdmissionRevisionCounts.size() > 1 ||
	this->cadUnsatisfiedMemoryLimitedAdmissionRevisionCounts.begin()->first !=
	    residentAdmissionRevision ? TRUE : FALSE;
}

SbBool
BObolViewLodState::hasRetriableMemoryLimitedPayload(
    uint64_t residentAdmissionRevision) const
{
    if (this->hasRetriableMemoryLimitedCadPayload(
	    residentAdmissionRevision))
	return TRUE;

    std::unordered_set<const MeshPayload *> visited;
    visited.reserve(this->meshBindings.size());
    for (const auto &binding : this->meshBindings) {
	const MeshPayload *payload = binding.second.get();
	if (!payload || !visited.insert(payload).second ||
	    !payload->memoryLimited)
	    continue;
	if (!residentAdmissionRevision ||
	    payload->residentAdmissionRevision != residentAdmissionRevision)
	    return TRUE;
    }
    return FALSE;
}

size_t
BObolViewLodState::cadProxyPayloadCount(int proxyKind) const
{
    if (proxyKind == BOBOL_LOD_PROXY_NONE)
	return this->cadProxyPayloadCountValue;
    if (proxyKind < 0 ||
	proxyKind >= static_cast<int>(sizeof(this->cadProxyKindCounts) /
	    sizeof(this->cadProxyKindCounts[0])))
	return 0;
    return this->cadProxyKindCounts[proxyKind];
}

void
BObolViewLodState::convergencePayloadCounts(size_t &active,
	size_t &satisfied, size_t &memoryLimited) const
{
    active = 0;
    satisfied = 0;
    memoryLimited = 0;

    const std::vector<MeshPayloadPtr> meshPayloads =
	view_lod_unique_payloads(this->meshBindings);
    for (const MeshPayloadPtr &payload : meshPayloads) {
	if (!payload || !payload->isValid() ||
	    payload->resultKind != BOBOL_LOD_RESULT_MESH)
	    continue;
	active++;
	if (payload->requestedCut < 0 ||
	    payload->activeCut >= payload->requestedCut)
	    satisfied++;
	if (payload->memoryLimited)
	    memoryLimited++;
    }

    active = view_lod_saturating_add(
	active, this->cadMeshPayloadCountValue);
    satisfied = view_lod_saturating_add(
	satisfied, this->cadSatisfiedMeshPayloadCount);
    memoryLimited = view_lod_saturating_add(
	memoryLimited, this->cadMemoryLimitedMeshPayloadCount);
    active = view_lod_saturating_add(
	active, this->residentCadProgressiveCountValue);
    for (const auto &source : this->residentCadProgressiveCuts)
	for (const auto &entry : source.second.cuts)
	    if (entry.second.activeCut >= entry.second.requestedCut)
		satisfied = view_lod_saturating_add(satisfied, 1);
}

size_t
BObolViewLodState::memoryLimitedPayloadCount(void) const
{
    size_t count = this->cadMemoryLimitedMeshPayloadCount;
    const std::vector<MeshPayloadPtr> meshPayloads =
	view_lod_unique_payloads(this->meshBindings);
    for (const MeshPayloadPtr &payload : meshPayloads)
	if (payload && payload->isValid() && payload->memoryLimited)
	    count = view_lod_saturating_add(count, 1);
    return count;
}

size_t
BObolViewLodState::activeFaceCount(void) const
{
    size_t faces = 0;
    const std::vector<MeshPayloadPtr> meshPayloads =
	view_lod_unique_payloads(this->meshBindings);
    for (const MeshPayloadPtr &payload : meshPayloads) {
	if (!payload || !payload->isValid() ||
	    payload->resultKind != BOBOL_LOD_RESULT_MESH)
	    continue;
	faces = view_lod_saturating_add(faces, payload->counts.faceCount);
    }

    return view_lod_saturating_add(faces, this->cadActiveFaceCount);
}

size_t
BObolViewLodState::activeSourceFaceCount(void) const
{
    size_t faces = 0;
    const std::vector<MeshPayloadPtr> meshPayloads =
	view_lod_unique_payloads(this->meshBindings);
    for (const MeshPayloadPtr &payload : meshPayloads) {
	if (!payload || !payload->isValid() ||
	    payload->resultKind != BOBOL_LOD_RESULT_MESH)
	    continue;
	faces = view_lod_saturating_add(faces, payload->counts.faceCount);
    }
    return view_lod_saturating_add(faces, this->cadActiveSourceFaceCount);
}

size_t
BObolViewLodState::activeSourceMeshOccurrenceCount(void) const
{
    size_t occurrences = 0;
    const std::vector<MeshPayloadPtr> meshPayloads =
	view_lod_unique_payloads(this->meshBindings);
    for (const MeshPayloadPtr &payload : meshPayloads) {
	if (payload && payload->isValid() &&
	    payload->resultKind == BOBOL_LOD_RESULT_MESH)
	    occurrences = view_lod_saturating_add(occurrences, 1);
    }
    occurrences = view_lod_saturating_add(
	occurrences, this->cadSourceMeshOccurrenceCount);
    return view_lod_saturating_add(
	occurrences, this->residentCadProgressiveCountValue);
}

size_t
BObolViewLodState::temporaryCoverageOccurrenceCount(void) const
{
    return this->cadTemporaryCoverageOccurrenceCount;
}

size_t
BObolViewLodState::activeRenderCost(void) const
{
    size_t cost = 0;
    const std::vector<MeshPayloadPtr> meshPayloads =
	view_lod_unique_payloads(this->meshBindings);
    for (const MeshPayloadPtr &payload : meshPayloads) {
	if (!payload || !payload->isValid() ||
	    payload->resultKind != BOBOL_LOD_RESULT_MESH)
	    continue;
	cost = view_lod_saturating_add(cost,
	    bobol_lod_render_cost_units(
		payload->counts, BOBOL_LOD_DRAW_SHADED, 1));
    }
    return view_lod_saturating_add(cost,
	view_lod_saturating_add(this->cadActiveRenderCost,
	    this->residentCadProgressiveActiveRenderCost));
}

size_t
BObolViewLodState::activeCadRenderCost(void) const
{
    return view_lod_saturating_add(this->cadActiveRenderCost,
	this->residentCadProgressiveActiveRenderCost);
}

size_t
BObolViewLodState::allocationManagedCadRenderCost(void) const
{
    return this->cadActiveRenderCost;
}

size_t
BObolViewLodState::allocationUnmanagedRenderCost(void) const
{
    const size_t total = this->activeRenderCost();
    const size_t managed = this->allocationManagedCadRenderCost();
    return total >= managed ? total - managed : 0;
}

size_t
BObolViewLodState::minimumActiveRenderCost(void) const
{
    size_t cost = 0;
    const std::vector<MeshPayloadPtr> meshPayloads =
	view_lod_unique_payloads(this->meshBindings);
    for (const MeshPayloadPtr &payload : meshPayloads) {
	if (!payload || !payload->isValid() ||
	    payload->resultKind != BOBOL_LOD_RESULT_MESH)
	    continue;
	BObolLodCounts counts = payload->counts;
	if (payload->progressiveMesh &&
	    payload->progressiveMesh->isValid()) {
	    const int minimumCut =
		payload->progressiveMesh->minimumCut();
	    if (minimumCut >= 0 &&
		view_lod_progressive_can_draw(payload->progressiveMesh,
		    payload->requiredChunks, minimumCut)) {
		counts = view_lod_progressive_counts(
		    payload->progressiveMesh, payload->requiredChunks,
		    minimumCut, payload->hasNormals);
	    }
	}
	cost = view_lod_saturating_add(cost,
	    bobol_lod_render_cost_units(
		counts, BOBOL_LOD_DRAW_SHADED, 1));
    }
    return view_lod_saturating_add(cost,
	view_lod_saturating_add(this->cadMinimumActiveRenderCost,
	    this->residentCadProgressiveMinimumRenderCost));
}

size_t
BObolViewLodState::minimumActiveCadRenderCost(void) const
{
    return view_lod_saturating_add(this->cadMinimumActiveRenderCost,
	this->residentCadProgressiveMinimumRenderCost);
}

SbBool
BObolViewLodState::lastCadPresentedPrimitiveCount(size_t &primitives) const
{
    if (!this->cadPresentationFrameStatusValid)
	this->refreshCadPresentationFrameStatus();
    primitives = this->cadLastPresentedPrimitiveCount;
    return this->cadLastPresentedPrimitiveCountValid;
}

SbBool
BObolViewLodState::lastCadPresentedRenderCost(size_t &cost) const
{
    if (!this->cadPresentationFrameStatusValid)
	this->refreshCadPresentationFrameStatus();
    cost = this->cadLastPresentedRenderCost;
    return this->cadLastPresentedRenderCostValid;
}

SbBool
BObolViewLodState::lastCadPresentationFrameExact(void) const
{
    if (!this->cadPresentationFrameStatusValid)
	this->refreshCadPresentationFrameStatus();
    return this->cadLastPresentationFrameExact;
}

SbBool
BObolViewLodState::lastCadPresentationFrameExecuted(void) const
{
    if (!this->cadPresentationFrameStatusValid)
	this->refreshCadPresentationFrameStatus();
    return this->cadLastPresentationFrameExecuted;
}

SbBool
BObolViewLodState::lastCadPresentationOccurrenceCoverage(
    size_t &subpixelOccurrences, size_t &structuralBoxes) const
{
    if (!this->cadPresentationFrameStatusValid)
	this->refreshCadPresentationFrameStatus();
    subpixelOccurrences = this->cadLastSubpixelProxyCount;
    structuralBoxes = this->cadLastUncollapsedStructuralProxyCount;
    return this->cadLastPresentationFrameExact;
}

SbBool
BObolViewLodState::cadPointProxyProtectionClassified(void) const
{
    for (const auto &entry : this->cadPresentationAssemblyUseCounts) {
	const SoCADAssembly *assembly = entry.first;
	if (!assembly || !entry.second || !assembly->instanceCount())
	    continue;
	if (assembly->pointProxyProtectionRevision() !=
		assembly->lastClassifiedPointProxyProtectionRevision())
	    return FALSE;
    }
    return TRUE;
}

SbBool
BObolViewLodState::lastCadStructuralProjectionHistogram(
    CadStructuralProjectionHistogram &histogram) const
{
    if (!this->cadPresentationFrameStatusValid)
	this->refreshCadPresentationFrameStatus();
    histogram = this->cadLastStructuralProjectionHistogram;
    return histogram.exact;
}

SbBool
BObolViewLodState::lastCadGpuMeasurement(
	size_t &faces, uint64_t &nanoseconds, uint64_t &serial,
	float &pointProxyPixelThreshold) const
{
    if (!this->cadPresentationFrameStatusValid)
	this->refreshCadPresentationFrameStatus();
    faces = this->cadLastGpuFaces;
    nanoseconds = this->cadLastGpuNanoseconds;
    serial = this->cadLastGpuSerial;
    pointProxyPixelThreshold = this->cadLastGpuPointProxyPixelThreshold;
    return this->cadLastGpuMeasurementValid;
}

SbBool
BObolViewLodState::hasCadPresentationAssemblies(void) const
{
    for (const auto &entry : this->cadPresentationAssemblyUseCounts) {
	if (entry.first && entry.second && entry.first->instanceCount())
	    return TRUE;
    }
    return FALSE;
}

uint64_t
BObolViewLodState::cadPresentationExecutionSerial(void) const
{
    BObolExactSampleIdentity::Entries sources;
    sources.reserve(this->cadPresentationAssemblyUseCounts.size());
    for (const auto &entry : this->cadPresentationAssemblyUseCounts) {
	const SoCADAssembly *assembly = entry.first;
	if (!assembly || !entry.second || !assembly->instanceCount())
	    continue;
	sources.push_back({assembly->assemblyIdentity(),
	    assembly->renderExecutionSerial()});
    }
    if (sources.empty()) {
	this->cadPresentationExecutionIdentity->invalidate();
	return 0;
    }
    return this->cadPresentationExecutionIdentity->intern(
	std::move(sources));
}

void
BObolViewLodState::beginCadPresentationFrame(void) const
{
    this->cadPresentationFrameStartExecutionSerials.clear();
    this->cadPresentationFrameStartPreparationSnapshots.clear();
    this->cadPresentationFrameStartExecutionSerials.reserve(
	this->cadPresentationAssemblyUseCounts.size());
    this->cadPresentationFrameStartPreparationSnapshots.reserve(
	this->cadPresentationAssemblyUseCounts.size());
    for (const auto &entry : this->cadPresentationAssemblyUseCounts) {
	const SoCADAssembly *assembly = entry.first;
	if (!assembly || !entry.second || !assembly->instanceCount())
	    continue;
	this->cadPresentationFrameStartExecutionSerials.emplace(
	    assembly, assembly->renderExecutionSerial());
	this->cadPresentationFrameStartPreparationSnapshots.emplace(
	    assembly, assembly->presentationPreparationSnapshot());
    }
    this->cadPresentationFrameObservationArmed = TRUE;
    this->cadPresentationFrameStartBindingsRevision =
	this->cadBindingsRevision;
    this->cadPresentationFrameStatusValid = FALSE;
}

void
BObolViewLodState::refreshCadPresentationFrameStatus(void) const
{
    this->cadLastPresentedPrimitiveCount = 0;
    this->cadLastPresentedRenderCost = 0;
    this->cadLastGpuFaces = 0;
    this->cadLastGpuNanoseconds = 0;
    this->cadLastGpuSerial = 0;
    this->cadLastGpuPointProxyPixelThreshold = 1.0f;
    this->cadLastPresentationFrameExact =
	this->cadPresentationFrameObservationArmed &&
	this->cadPresentationFrameStartBindingsRevision ==
	    this->cadBindingsRevision ? TRUE : FALSE;
    this->cadLastPresentationFrameExecuted = FALSE;
    this->cadLastSubpixelProxyCount = 0;
    this->cadLastUncollapsedStructuralProxyCount = 0;
    this->cadLastStructuralProjectionHistogram =
	CadStructuralProjectionHistogram();
    this->cadLastStructuralProjectionHistogram.exact = TRUE;
    this->cadLastStructuralProjectionHistogram.revision =
	1469598103934665603ULL;
    this->cadGpuResourceStatusValue = CadGpuResourceStatus();
    this->cadLastPreparationProgress = BOBOL_CAD_PREPARATION_NONE;
    this->cadLastPreparationStatus = CadPresentationPreparationStatus();

    SbBool haveAssembly = FALSE;
    SbBool presentedValid = TRUE;
    SbBool presentedRenderCostValid = TRUE;
    SbBool gpuMeasurementValid = TRUE;
    SbBool haveGpuPointProxyPixelThreshold = FALSE;
    SbBool preparedReplay = TRUE;
    SbBool resourceSampled = FALSE;
    BObolExactSampleIdentity::Entries gpuMeasurementSources;
    BObolExactSampleIdentity::Entries gpuResourceSources;
    gpuMeasurementSources.reserve(
	this->cadPresentationAssemblyUseCounts.size());
    gpuResourceSources.reserve(
	this->cadPresentationAssemblyUseCounts.size());
    const Obol::CadViewState requestedView =
	this->cadPresentationViewState();

    if (getenv("BOBOL_LOD_TRACE_PREPARATION") &&
	this->cadPresentationFrameObservationArmed &&
	this->cadPresentationFrameStartBindingsRevision !=
	    this->cadBindingsRevision)
	bu_log("BObol CAD presentation inexact: retained bindings changed "
	       "during/after observed frame (start=%llu current=%llu)\n",
	       static_cast<unsigned long long>(
		   this->cadPresentationFrameStartBindingsRevision),
	       static_cast<unsigned long long>(this->cadBindingsRevision));

    /* lastRenderedWork() belongs to an assembly, not to the host traversal.
     * If Coin stops between assemblies, an unvisited assembly still reports
     * the preceding frame's exact record.  Require every non-empty assembly
     * present at frame start to have entered its renderer during this frame. */
    if (this->cadPresentationFrameObservationArmed) {
	for (const auto &entry :
		this->cadPresentationFrameStartExecutionSerials) {
	    if (entry.first &&
		entry.first->renderExecutionSerial() != entry.second) {
		this->cadLastPresentationFrameExecuted = TRUE;
		continue;
	    }
	    if (getenv("BOBOL_LOD_TRACE_PREPARATION"))
		bu_log("BObol CAD presentation inexact: assembly=%p "
		       "did not execute in the observed frame\n",
		       static_cast<const void *>(entry.first));
	    this->cadLastPresentationFrameExact = FALSE;
	    /* Execution means "at least one" while exactness means "every".
	     * Keep scanning so unordered assembly iteration cannot change the
	     * former result after the latter has already failed. */
	}
    }

    for (const auto &entry : this->cadPresentationAssemblyUseCounts) {
	const SoCADAssembly *assembly = entry.first;
	/* Streaming and edit transactions may retain a presentation object while
	 * its occurrence set is empty.  Such an assembly is deliberately absent
	 * from the frame-start execution snapshot above and contributes no draw
	 * work, resource sample, or exactness requirement here.  Counting it only
	 * at completion made a valid non-empty frame permanently inexact. */
	if (!assembly || !entry.second || !assembly->instanceCount())
	    continue;
	const auto prior =
	    this->cadPresentationFrameStartPreparationSnapshots.find(assembly);
	const Obol::CadPresentationPreparationSnapshot before =
	    prior != this->cadPresentationFrameStartPreparationSnapshots.end() ?
		prior->second :
		Obol::CadPresentationPreparationSnapshot();
	const Obol::CadPresentationPreparationSnapshot after =
	    assembly->presentationPreparationSnapshot();
	const BObolCadPreparationProgress preparationProgress =
	    BObolCadPreparationPolicy::classify(before, after);
	if (getenv("BOBOL_LOD_TRACE_PREPARATION") && after.hasTarget()) {
	    const bool sameTarget = before.hasTarget() &&
		before.target == after.target;
	    bu_log("BObol CAD preparation assembly=%p same=%d progress=%d "
		   "state=%d kind=%d obligation=%llu plan=%llu geometry=%llu "
		   "ceiling=%d units=%llu/%llu prior=%llu/%llu bytes=%llu\n",
		   static_cast<const void *>(assembly), sameTarget ? 1 : 0,
		   static_cast<int>(preparationProgress),
		   static_cast<int>(after.state),
		   static_cast<int>(after.target.kind),
		   static_cast<unsigned long long>(
		       after.target.obligationRevision),
		   static_cast<unsigned long long>(after.target.planRevision),
		   static_cast<unsigned long long>(
		       after.target.geometryRevision),
		   after.target.progressiveCutCeiling,
		   static_cast<unsigned long long>(after.completedUnits),
		   static_cast<unsigned long long>(after.totalUnits),
		   static_cast<unsigned long long>(before.completedUnits),
		   static_cast<unsigned long long>(before.totalUnits),
		   static_cast<unsigned long long>(after.reservedBytes));
	}
	this->cadLastPreparationProgress =
	    BObolCadPreparationPolicy::combine(
		this->cadLastPreparationProgress,
		preparationProgress);
	if (after.hasTarget()) {
	    CadPresentationPreparationStatus &status =
		this->cadLastPreparationStatus;
	    status.targetSignature += view_lod_preparation_multiset_hash(
		view_lod_preparation_target_hash(after.target));
	    status.targetCount = view_lod_saturating_add(
		status.targetCount, 1);
	    status.totalUnits = view_lod_saturating_add_u64(
		status.totalUnits, after.totalUnits);
	    status.completedUnits = view_lod_saturating_add_u64(
		status.completedUnits,
		std::min(after.completedUnits, after.totalUnits));
	    status.reservedBytes = view_lod_saturating_add_u64(
		status.reservedBytes, after.reservedBytes);
	    using PreparationState =
		Obol::CadPresentationPreparationState;
	    switch (after.state) {
		case PreparationState::Preparing:
		    status.preparingTargetCount = view_lod_saturating_add(
			status.preparingTargetCount, 1);
		    break;
		case PreparationState::Constrained:
		    status.constrainedTargetCount = view_lod_saturating_add(
			status.constrainedTargetCount, 1);
		    break;
		case PreparationState::Failed:
		    status.failedTargetCount = view_lod_saturating_add(
			status.failedTargetCount, 1);
		    break;
		case PreparationState::NoPreparation:
		case PreparationState::Complete:
		    break;
	    }
	    if ((preparationProgress == BOBOL_CAD_PREPARATION_FAILED &&
		    after.state != PreparationState::Failed) ||
		(after.state == PreparationState::Complete &&
		    after.completedUnits != after.totalUnits)) {
		status.invalidTargetCount = view_lod_saturating_add(
		    status.invalidTargetCount, 1);
	    }
	}
	haveAssembly = TRUE;
	const int tier = assembly->lastRenderTier();
	const Obol::CadRenderedWork work = assembly->lastRenderedWork();
	/* A retained presentation report is an immutable historical sample.  Its
	 * LoD controls must match the controls requested by this view, not merely
	 * its stable view identity.  Point aggregation and progressive ceilings
	 * can change without replacing an assembly; accepting the preceding work
	 * record in that interval can strand a visibly coarse frame with no owner
	 * for a successor render.  Draw/pick/software-wire modes are supplied by
	 * the assembly action itself and are therefore outside this view-local LoD
	 * certificate. */
	const bool requestedControlsPresented =
	    work.viewState.viewId == requestedView.viewId &&
	    work.viewState.progressiveCutCeiling ==
		requestedView.progressiveCutCeiling &&
	    std::fabs(work.viewState.progressiveCutNextFraction -
		requestedView.progressiveCutNextFraction) <=
		VIEW_LOD_PRESENTATION_CONTROL_EPSILON &&
	    std::fabs(work.viewState.pointProxyPixelThreshold -
		requestedView.pointProxyPixelThreshold) <=
		VIEW_LOD_PRESENTATION_CONTROL_EPSILON &&
	    /* cameraMotionFrameReuse permits reusing a prepared motion frame,
	     * so never accept an unrequested reuse, but never reject a freshly
	     * prepared exact frame merely because reuse was permitted. */
	    (!work.viewState.cameraMotionFrameReuse ||
		requestedView.cameraMotionFrameReuse);
	if (!requestedControlsPresented) {
	    if (getenv("BOBOL_LOD_TRACE_PREPARATION"))
		bu_log("BObol CAD presentation inexact: assembly=%p "
		       "requested view=%llu ceiling=%d fraction=%.9g "
		       "point=%.9g reuse=%d; presented view=%llu ceiling=%d "
		       "fraction=%.9g point=%.9g reuse=%d exact=%d\n",
		       static_cast<const void *>(assembly),
		       static_cast<unsigned long long>(requestedView.viewId),
		       requestedView.progressiveCutCeiling,
		       requestedView.progressiveCutNextFraction,
		       requestedView.pointProxyPixelThreshold,
		       requestedView.cameraMotionFrameReuse ? 1 : 0,
		       static_cast<unsigned long long>(work.viewState.viewId),
		       work.viewState.progressiveCutCeiling,
		       work.viewState.progressiveCutNextFraction,
		       work.viewState.pointProxyPixelThreshold,
		       work.viewState.cameraMotionFrameReuse ? 1 : 0,
		       work.exact ? 1 : 0);
	    this->cadLastPresentationFrameExact = FALSE;
	    presentedValid = FALSE;
	    presentedRenderCostValid = FALSE;
	    gpuMeasurementValid = FALSE;
	    preparedReplay = FALSE;
	    continue;
	}
	const size_t subpixel = assembly->lastSubpixelProxyCount();
	const size_t structural =
	    assembly->lastUncollapsedStructuralProxyCount();
	const Obol::CadStructuralProxyProjectionHistogram projection =
	    assembly->lastStructuralProxyProjectionHistogram();
	this->cadLastSubpixelProxyCount = view_lod_saturating_add(
	    this->cadLastSubpixelProxyCount, subpixel);
	this->cadLastUncollapsedStructuralProxyCount =
	    view_lod_saturating_add(
		    this->cadLastUncollapsedStructuralProxyCount, structural);
	if (!projection.exact) {
	    this->cadLastStructuralProjectionHistogram.exact = FALSE;
	} else {
	    this->cadLastStructuralProjectionHistogram.visibleCount =
		view_lod_saturating_add(
		    this->cadLastStructuralProjectionHistogram.visibleCount,
		    projection.visibleCount > static_cast<uint64_t>(SIZE_MAX) ?
			SIZE_MAX : static_cast<size_t>(projection.visibleCount));
	    for (size_t bucket = 0;
		    bucket < CadStructuralProjectionHistogram::BucketCount;
		    ++bucket) {
		const uint64_t count = projection.cumulativeCount[bucket];
		this->cadLastStructuralProjectionHistogram.cumulativeCount[bucket] =
		    view_lod_saturating_add(
			this->cadLastStructuralProjectionHistogram.
			    cumulativeCount[bucket],
			count > static_cast<uint64_t>(SIZE_MAX) ?
			    SIZE_MAX : static_cast<size_t>(count));
	    }
	    this->cadLastStructuralProjectionHistogram.revision ^=
		projection.revision;
	    this->cadLastStructuralProjectionHistogram.revision *=
		1099511628211ULL;
	}
	if (!work.exact) {
	    if (getenv("BOBOL_LOD_TRACE_PREPARATION"))
		bu_log("BObol CAD presentation inexact: assembly=%p "
		       "reported partial work\n",
		       static_cast<const void *>(assembly));
	    this->cadLastPresentationFrameExact = FALSE;
	}
	const uint64_t presented = work.triangleCount >
	    UINT64_MAX - work.lineCount ? UINT64_MAX :
	    work.triangleCount + work.lineCount;
	/* Exact culling contributes zero. Rejecting that contribution makes a
	 * completed visible assembly lose its aggregate observation merely
	 * because another assembly is outside the view. */
	if (tier < 0 || tier > 6 || !work.exact) {
	    presentedValid = FALSE;
	} else {
	    this->cadLastPresentedPrimitiveCount =
		presented > static_cast<uint64_t>(
		    SIZE_MAX - this->cadLastPresentedPrimitiveCount) ?
		SIZE_MAX : this->cadLastPresentedPrimitiveCount +
		    static_cast<size_t>(presented);
	}

	BObolLodCounts counts;
	int costDrawMode = BOBOL_LOD_DRAW_SHADED;
	if (work.viewState.drawMode == Obol::CadDrawMode::Wireframe) {
	    counts.lineCount = work.lineCount;
	    costDrawMode = BOBOL_LOD_DRAW_WIRE;
	} else if (work.viewState.drawMode == Obol::CadDrawMode::Shaded) {
	    counts.faceCount = work.triangleCount;
	} else if (work.viewState.drawMode ==
		Obol::CadDrawMode::ShadedWithEdges ||
		work.viewState.drawMode == Obol::CadDrawMode::HiddenLine) {
	    counts.faceCount = work.triangleCount;
	    counts.lineCount = work.lineCount;
	    costDrawMode = BOBOL_LOD_DRAW_HIDDEN_LINE;
	} else {
	    presentedRenderCostValid = FALSE;
	}
	counts.pointCount = work.positionCount;
	counts.normalCount = work.normalCount;
	/* Structural boxes are deliberately excluded from mesh-cost accounting:
	 * they are the transient baseline against which the first mesh wave is
	 * admitted.  An exact all-structural frame therefore has an observed mesh
	 * cost of zero; it is not a missing observation. Fully culled assemblies
	 * likewise contribute exact zero. Empty assemblies are excluded above;
	 * policy decides whether the aggregate is useful capacity evidence. */
	if (!work.exact) {
	    presentedRenderCostValid = FALSE;
	} else {
	    const size_t occurrences = work.occurrenceCount >
		static_cast<uint64_t>(SIZE_MAX) ? SIZE_MAX :
		static_cast<size_t>(work.occurrenceCount);
	    this->cadLastPresentedRenderCost = view_lod_saturating_add(
		this->cadLastPresentedRenderCost,
		bobol_lod_render_cost_units(
		    counts, costDrawMode, occurrences));
	}

	if (tier != 6) {
	    gpuMeasurementValid = FALSE;
	} else {
	    const uint64_t timerSerial = assembly->gpuTimerSampleSerial();
	    const uint64_t timerNanoseconds =
		assembly->lastGpuRenderNanoseconds();
	    if (!timerSerial || !timerNanoseconds) {
		gpuMeasurementValid = FALSE;
	    } else {
		const float timerPointThreshold =
		    assembly->lastGpuPointProxyPixelThreshold();
		if (!std::isfinite(timerPointThreshold)) {
		    gpuMeasurementValid = FALSE;
		} else if (!haveGpuPointProxyPixelThreshold) {
		    this->cadLastGpuPointProxyPixelThreshold =
			timerPointThreshold;
		    haveGpuPointProxyPixelThreshold = TRUE;
		} else if (std::fabs(
			this->cadLastGpuPointProxyPixelThreshold -
			timerPointThreshold) > 0.01f) {
		    /* Multiple assemblies share one point-cut policy.  A mixed
		     * asynchronous sample has no single cut which can update it. */
		    gpuMeasurementValid = FALSE;
		}
		const uint64_t triangles =
		    assembly->lastGpuRenderedTriangleCount();
		this->cadLastGpuFaces =
		    triangles > static_cast<uint64_t>(
			SIZE_MAX - this->cadLastGpuFaces) ?
		    SIZE_MAX : this->cadLastGpuFaces +
			static_cast<size_t>(triangles);
		this->cadLastGpuNanoseconds =
		    timerNanoseconds >
			UINT64_MAX - this->cadLastGpuNanoseconds ?
		    UINT64_MAX : this->cadLastGpuNanoseconds +
			timerNanoseconds;
		gpuMeasurementSources.push_back({
		    assembly->assemblyIdentity(), timerSerial});
	    }
	}

	/* Retained GPU VBO/instanced tiers (1, 2) and flattened tiers (3, 4)
	 * replay resident buffers directly.  Tier 6 must report exact prepared
	 * replay before its timing is reusable calibration. */
	if (tier != 1 && tier != 2 && tier != 3 && tier != 4 &&
	    (tier != 6 || !assembly->lastRenderUsedPreparedReplay()))
	    preparedReplay = FALSE;

	const Obol::CadGpuResourceSnapshot snapshot =
	    assembly->gpuResourceSnapshot();
	if (!snapshot.frameSerial)
	    continue;
	CadGpuResourceStatus &status = this->cadGpuResourceStatusValue;
	status.trackedBufferBytes = view_lod_saturating_add(
	    status.trackedBufferBytes, snapshot.trackedBufferBytes);
	status.ordinaryPartBufferBytes = view_lod_saturating_add(
	    status.ordinaryPartBufferBytes,
	    snapshot.ordinaryPartBufferBytes);
	status.progressiveCutBufferBytes = view_lod_saturating_add(
	    status.progressiveCutBufferBytes,
	    snapshot.progressiveCutBufferBytes);
	status.progressiveActiveCutBytes = view_lod_saturating_add(
	    status.progressiveActiveCutBytes,
	    snapshot.progressiveActiveCutBytes);
	status.batchBufferBytes = view_lod_saturating_add(
	    status.batchBufferBytes, snapshot.batchBufferBytes);
	status.triangleAtlasAllocatedBytes = view_lod_saturating_add(
	    status.triangleAtlasAllocatedBytes,
	    snapshot.triangleAtlasAllocatedBytes);
	status.triangleAtlasLiveBytes = view_lod_saturating_add(
	    status.triangleAtlasLiveBytes,
	    snapshot.triangleAtlasLiveBytes);
	status.triangleAtlasConfiguredCapacityBytes = view_lod_saturating_add(
	    status.triangleAtlasConfiguredCapacityBytes,
	    snapshot.triangleAtlasBudgetBytes);
	status.triangleAtlasPartCount = view_lod_saturating_add(
	    status.triangleAtlasPartCount,
	    snapshot.triangleAtlasPartCount);
	status.triangleAtlasPageCount = view_lod_saturating_add(
	    status.triangleAtlasPageCount,
	    snapshot.triangleAtlasPageCount);
	status.ordinaryPartFullUploadBytes = view_lod_saturating_add_u64(
	    status.ordinaryPartFullUploadBytes,
	    snapshot.ordinaryPartFullUploadBytes);
	status.ordinaryPartSuffixUploadBytes = view_lod_saturating_add_u64(
	    status.ordinaryPartSuffixUploadBytes,
	    snapshot.ordinaryPartSuffixUploadBytes);
	status.ordinaryPartGpuCopyBytes = view_lod_saturating_add_u64(
	    status.ordinaryPartGpuCopyBytes,
	    snapshot.ordinaryPartGpuCopyBytes);
	status.ordinaryPartLineageReuseCount = view_lod_saturating_add_u64(
	    status.ordinaryPartLineageReuseCount,
	    snapshot.ordinaryPartLineageReuseCount);
	status.ordinaryPartLineageReplacementCount =
	    view_lod_saturating_add_u64(
		status.ordinaryPartLineageReplacementCount,
		snapshot.ordinaryPartLineageReplacementCount);
	status.triangleAtlasFullUploadBytes = view_lod_saturating_add_u64(
	    status.triangleAtlasFullUploadBytes,
	    snapshot.triangleAtlasFullUploadBytes);
	status.triangleAtlasSuffixUploadBytes = view_lod_saturating_add_u64(
	    status.triangleAtlasSuffixUploadBytes,
	    snapshot.triangleAtlasSuffixUploadBytes);
	status.triangleAtlasLineageReuseCount = view_lod_saturating_add_u64(
	    status.triangleAtlasLineageReuseCount,
	    snapshot.triangleAtlasLineageReuseCount);
	status.pressureProxyCount = view_lod_saturating_add(
	    status.pressureProxyCount, snapshot.pressureProxyCount);
	status.progressiveEvictionCount = view_lod_saturating_add_u64(
	    status.progressiveEvictionCount,
	    snapshot.progressiveEvictionCount);
	status.triangleAtlasReclamationCount =
	    view_lod_saturating_add_u64(
		status.triangleAtlasReclamationCount,
		snapshot.triangleAtlasReclamationCount);
	if (snapshot.atlasAdmissionPressure)
	    status.memoryPressure = TRUE;

	gpuResourceSources.push_back({
	    assembly->assemblyIdentity(), snapshot.frameSerial});
	resourceSampled = TRUE;
    }

    if (this->cadLastPreparationStatus.targetCount) {
	/* Keep zero reserved for "no retained preparation target" and fit the
	 * token in qged's signed JSON integer representation. */
	this->cadLastPreparationStatus.targetSignature &= INT64_MAX;
	if (!this->cadLastPreparationStatus.targetSignature)
	    this->cadLastPreparationStatus.targetSignature = 1;
	this->cadLastPreparationStatus.remainingUnits =
	    this->cadLastPreparationStatus.totalUnits -
	    std::min(this->cadLastPreparationStatus.completedUnits,
		this->cadLastPreparationStatus.totalUnits);
    }

    if (!haveAssembly || !this->cadLastPresentationFrameExact)
	this->cadLastStructuralProjectionHistogram.exact = FALSE;

    this->cadLastPresentedPrimitiveCountValid =
	haveAssembly && presentedValid;
    this->cadLastPresentedRenderCostValid =
	haveAssembly && presentedRenderCostValid;
    this->cadLastGpuMeasurementValid =
	haveAssembly && gpuMeasurementValid &&
	haveGpuPointProxyPixelThreshold;
    if (!this->cadLastGpuMeasurementValid) {
	this->cadLastGpuSerial = 0;
	this->cadGpuMeasurementIdentity->invalidate();
    } else {
	this->cadLastGpuSerial = this->cadGpuMeasurementIdentity->intern(
	    std::move(gpuMeasurementSources));
    }
    this->cadLastPreparedReplay = haveAssembly && preparedReplay;
    this->cadGpuResourceStatusValid = resourceSampled;
    /* qged diagnostics carry this exact change identity through a signed
     * 64-bit JSON integer.  Its allocator fails stop before leaving that
     * representation; zero remains reserved for "no sample". */
    if (resourceSampled) {
	this->cadGpuResourceStatusValue.sampleSerial =
	    this->cadGpuResourceSampleIdentity->intern(
		std::move(gpuResourceSources));
    } else {
	this->cadGpuResourceSampleIdentity->invalidate();
    }
    this->cadPresentationFrameStatusValid = TRUE;
}

BObolCadPreparationProgress
BObolViewLodState::cadPresentationPreparationProgress(void) const
{
    if (!this->cadPresentationFrameStatusValid)
	this->refreshCadPresentationFrameStatus();
    return this->cadLastPreparationProgress;
}

BObolViewLodState::CadPresentationPreparationStatus
BObolViewLodState::cadPresentationPreparationStatus(void) const
{
    if (!this->cadPresentationFrameStatusValid)
	this->refreshCadPresentationFrameStatus();
    return this->cadLastPreparationStatus;
}

SbBool
BObolViewLodState::cadGpuResourceStatus(
	CadGpuResourceStatus &status) const
{
    if (!this->cadPresentationFrameStatusValid)
	this->refreshCadPresentationFrameStatus();
    status = this->cadGpuResourceStatusValue;
    return this->cadGpuResourceStatusValid;
}

SbBool
BObolViewLodState::lastCadPresentationUsedPreparedReplay(void) const
{
    if (!this->cadPresentationFrameStatusValid)
	this->refreshCadPresentationFrameStatus();
    return this->cadLastPreparedReplay;
}

int
BObolViewLodState::maximumActiveProgressiveCut(void) const
{
    const int maximumCut = static_cast<int>(std::max(
	sizeof(this->cadProgressiveCutCounts) /
	    sizeof(this->cadProgressiveCutCounts[0]),
	sizeof(this->residentCadProgressiveActiveCutCounts) /
	    sizeof(this->residentCadProgressiveActiveCutCounts[0])));
    for (int cut = maximumCut - 1;
	cut >= 0; --cut)
	if ((static_cast<size_t>(cut) <
		sizeof(this->cadProgressiveCutCounts) /
		    sizeof(this->cadProgressiveCutCounts[0]) &&
	     this->cadProgressiveCutCounts[cut]) ||
	    (static_cast<size_t>(cut) < Obol::ProgressiveCutLimit &&
	     this->residentCadProgressiveActiveCutCounts[cut]))
	    return cut;
    return -1;
}

size_t
BObolViewLodState::cadRenderCostAtProgressiveCutCeiling(int cut) const
{
    if (cut < 0)
	return this->activeCadRenderCost();
    const int boundedCut = std::min<int>(
	BOBOL_MESH_LOD_CUT_COUNT_MAX - 1, cut);
    const size_t directCut = std::min<size_t>(
	static_cast<size_t>(std::max(0, cut)),
	Obol::ProgressiveCutLimit - 1);
    return view_lod_saturating_add(
	this->cadProgressiveCeilingRenderCosts[boundedCut],
	this->residentCadProgressiveCeilingRenderCosts[directCut]);
}

int
BObolViewLodState::cadProgressiveCutWithinRenderCost(
    size_t renderCost, int maximumCut) const
{
    if (!renderCost ||
	(!this->cadMeshPayloadCountValue &&
	 !this->residentCadProgressiveCountValue))
	return -1;

    int boundedMaximum = maximumCut < 0 ?
	this->maximumActiveProgressiveCut() :
	std::min<int>(BOBOL_MESH_LOD_CUT_COUNT_MAX - 1, maximumCut);
    if (boundedMaximum < 0)
	return -1;
    for (int cut = boundedMaximum; cut >= 0; --cut)
	if (this->cadRenderCostAtProgressiveCutCeiling(cut) <= renderCost)
	    return cut;
    return -1;
}

int
BObolViewLodState::singleCadProgressiveCutWithinRenderCost(
	size_t renderCost) const
{
    if (!renderCost || this->cadProgressivePayloadCount() != 1)
	return -1;

    /* cadProgressiveCeilingRenderCosts is populated by the same layered-
     * presentation metrics used by the renderer and retained allocator.  The
     * former duplicate walk queried only the monolithic chunk set; a spatial
     * mesh could consequently render a rich page-layer population while this
     * method claimed no cut above its global minimum was drawable. */
    return this->cadProgressiveCutWithinRenderCost(renderCost);
}

float
BObolViewLodState::singleCadProgressiveNextFractionWithinRenderCost(
	size_t renderCost, int baseCut) const
{
    if (!renderCost || this->cadProgressivePayloadCount() != 1 ||
	this->cadLayeredProgressivePayloadCount != 1 || baseCut < 0 ||
	baseCut >= BOBOL_MESH_LOD_CUT_COUNT_MAX - 1)
	return 0.0f;

    const size_t baseCost = this->cadProgressiveCeilingRenderCosts[baseCut];
    const size_t nextCost =
	this->cadProgressiveCeilingRenderCosts[baseCut + 1];
    if (renderCost <= baseCost || nextCost <= baseCost)
	return 0.0f;
    if (renderCost >= nextCost)
	return 1.0f;

    const long double fraction =
	static_cast<long double>(renderCost - baseCost) /
	static_cast<long double>(nextCost - baseCost);
    return static_cast<float>(std::max<long double>(0.0L,
	std::min<long double>(1.0L, fraction)));
}

void
BObolViewLodState::setCadPresentationProgressiveCutCeiling(
    int cut, float nextFraction) const
{
    cut = cut < 0 ? -1 : std::min<int>(
	Obol::ProgressiveCutLimit - 1, cut);
    nextFraction = cut < 0 || !std::isfinite(nextFraction) ? 0.0f :
	std::max(0.0f, std::min(1.0f, nextFraction));
    if (this->cadPresentationProgressiveLodCeiling == cut &&
	std::fabs(this->cadPresentationProgressiveLodNextFraction -
	    nextFraction) <= VIEW_LOD_PRESENTATION_CONTROL_EPSILON)
	return;
    this->cadPresentationProgressiveLodCeiling = cut;
    this->cadPresentationProgressiveLodNextFraction = nextFraction;
    this->cadPresentationFrameStatusValid = FALSE;
}

float
BObolViewLodState::cadPresentationProgressiveCutNextFraction(void) const
{
    return this->cadPresentationProgressiveLodNextFraction;
}

void
BObolViewLodState::setCadPresentationPointProxyPixelThreshold(
    float pixels) const
{
    pixels = std::isfinite(pixels) ?
	std::max(1.0f, std::min(64.0f, pixels)) : 1.0f;
    if (std::fabs(this->cadPresentationPointProxyPixelThreshold - pixels) <=
	    1.0e-6f)
	return;
    const float oldEffective = std::max(
	this->cadPresentationPointProxyPixelThreshold,
	this->cadPresentationDiscoveryPointProxyPixelThreshold);
    this->cadPresentationPointProxyPixelThreshold = pixels;
    if (std::fabs(oldEffective - std::max(
	    this->cadPresentationPointProxyPixelThreshold,
	    this->cadPresentationDiscoveryPointProxyPixelThreshold)) >
	    VIEW_LOD_PRESENTATION_CONTROL_EPSILON)
	this->cadPresentationFrameStatusValid = FALSE;
}

void
BObolViewLodState::setCadPresentationDiscoveryPointProxyPixelThreshold(
    float pixels) const
{
    pixels = std::isfinite(pixels) ?
	std::max(1.0f, std::min(64.0f, pixels)) : 1.0f;
    if (std::fabs(
	    this->cadPresentationDiscoveryPointProxyPixelThreshold - pixels) <=
	    1.0e-6f)
	return;
    const float oldEffective = std::max(
	this->cadPresentationPointProxyPixelThreshold,
	this->cadPresentationDiscoveryPointProxyPixelThreshold);
    this->cadPresentationDiscoveryPointProxyPixelThreshold = pixels;
    if (std::fabs(oldEffective - std::max(
	    this->cadPresentationPointProxyPixelThreshold,
	    this->cadPresentationDiscoveryPointProxyPixelThreshold)) >
	    VIEW_LOD_PRESENTATION_CONTROL_EPSILON)
	this->cadPresentationFrameStatusValid = FALSE;
}

void
BObolViewLodState::setCadPresentationCameraMotionFrameReuse(
    SbBool enabled) const
{
    enabled = enabled ? TRUE : FALSE;
    if (this->cadPresentationCameraMotionFrameReuse == enabled)
	return;
    this->cadPresentationCameraMotionFrameReuse = enabled;
    this->cadPresentationFrameStatusValid = FALSE;
}

size_t
BObolViewLodState::estimateDisplayMeshBytes(void) const
{
    std::vector<MeshPayloadPtr> payloads =
	view_lod_unique_payloads(this->meshBindings);
    size_t bytes = 0;
    for (size_t i = 0; i < payloads.size(); i++)
	bytes += payloads[i]->estimateBytes();
    std::vector<ProxyPayloadPtr> proxyPayloads =
	view_lod_unique_proxy_payloads(this->proxyBindings);
    for (size_t i = 0; i < proxyPayloads.size(); i++)
	bytes += proxyPayloads[i]->estimateBytes();
    return view_lod_saturating_add(bytes, this->cadDisplayMeshBytes);
}

void
BObolViewLodState::residentMeshDemands(
    std::vector<BObolLodResidentDemand> &demands) const
{
    demands = this->cadResidentDemands;
    if (this->meshBindings.empty())
	return;

    struct DemandAggregate {
	int cut = -1;
	unsigned int channelMask = 0;
	std::vector<uint32_t> chunkIds;
    };
    std::unordered_map<std::string, DemandAggregate> richestCuts;
    richestCuts.reserve(
	demands.size() + this->meshBindings.size());
    for (const BObolLodResidentDemand &demand : demands) {
	DemandAggregate &aggregate =
	    richestCuts[demand.assetKey.getString()];
	aggregate.cut = std::max(aggregate.cut, demand.cut);
	aggregate.channelMask |= demand.channelMask;
	std::vector<uint32_t> merged;
	merged.reserve(aggregate.chunkIds.size() + demand.chunkIds.size());
	std::set_union(aggregate.chunkIds.begin(), aggregate.chunkIds.end(),
	    demand.chunkIds.begin(), demand.chunkIds.end(),
	    std::back_inserter(merged));
	aggregate.chunkIds.swap(merged);
    }

    std::vector<MeshPayloadPtr> meshPayloads =
	view_lod_unique_payloads(this->meshBindings);
    for (const MeshPayloadPtr &payload : meshPayloads) {
	if (!payload || !payload->progressiveMesh ||
	    !payload->progressiveMesh->isValid() ||
	    payload->cacheKey.getLength() == 0)
	    continue;
	const int demandCut = view_lod_resident_demand_cut(
	    payload->activeCut, payload->requestedCut,
	    payload->progressiveMesh->residentCut());
	if (demandCut < 0)
	    continue;
	DemandAggregate &aggregate =
	    richestCuts[payload->cacheKey.getString()];
	aggregate.cut = std::max(aggregate.cut, demandCut);
	std::vector<uint32_t> merged;
	merged.reserve(aggregate.chunkIds.size() +
	    payload->requiredChunks.size());
	std::set_union(aggregate.chunkIds.begin(), aggregate.chunkIds.end(),
	    payload->requiredChunks.begin(), payload->requiredChunks.end(),
	    std::back_inserter(merged));
	aggregate.chunkIds.swap(merged);
    }

    demands.clear();
    demands.reserve(richestCuts.size());
    for (const auto &entry : richestCuts) {
	BObolLodResidentDemand demand;
	demand.assetKey = entry.first.c_str();
	demand.cut = entry.second.cut;
	demand.channelMask = entry.second.channelMask;
	demand.chunkIds = entry.second.chunkIds;
	demands.push_back(demand);
    }
}

uint64_t
BObolViewLodState::residentMeshDemandRevision(void) const
{
    return this->cadResidentDemandRevision;
}

BObolViewLodState::ResidentMeshCompactionAdoption
BObolViewLodState::applyResidentMeshCompaction(
    const BObolLodResidentCompaction &result)
{
    ResidentMeshCompactionAdoption adoption;
    if (result.assetKey.getLength() == 0 || !result.progressiveMesh ||
	!result.progressiveMesh->isValid() || result.residentCut < 0 ||
	!result.consumerDemandRevision ||
	result.consumerDemandRevision != this->cadResidentDemandRevision)
	return adoption;
    /* Another view may have extended the shared asset after this completion
     * was queued.  Never publish an older prepared generation over that
     * richer replacement; its next stable snapshot will compact again if
     * the aggregate demand permits it. */
    if (result.progressiveMesh->residentCut() != result.residentCut ||
	(result.preparedCadGeometryRevision &&
	 result.preparedCadGeometryRevision !=
	    result.progressiveMesh->revision()))
	return adoption;
    const auto indexed = this->cadPayloadsByAssetKey.find(
	result.assetKey.getString());
    if (indexed == this->cadPayloadsByAssetKey.end())
	return adoption;

    /*
     * Every occurrence retains the same progressive asset, but each source
     * has its own SoCADAssembly and part namespace.  Update the cheap payload
     * handles for all occurrences, then journal one representative per source
     * so each assembly replaces the shared part exactly once.
     */
    struct SourcePublication {
	SbString occurrenceKey;
	bool fullResync = false;
	bool preservesAllocation = true;
    };
    std::unordered_map<std::string, SourcePublication> publications;
    const bool hadCurrentAllocation =
	this->cadActiveAllocationPlanSerial != 0 &&
	this->cadActiveAllocationPlanSerial ==
	    this->cadNextAllocationPlanSerial &&
	this->cadCertifiedAllocationPopulationRevision ==
	    this->cadAllocationPopulationRevision;
    size_t uncoveredPayloadCount = 0;
    size_t unavailableActiveCutCount = 0;
    size_t unavailableAllocatedCutCount = 0;
    for (CadPayload *payload : indexed->second) {
	if (!payload || payload->progressiveMesh != result.progressiveMesh)
	    continue;
	/*
	 * The resident-demand table is an incremental index over mutable payload
	 * state.  The worker has already changed the shared mesh revision/resident
	 * cut by the time this completion reaches the presentation owner; the
	 * payload's residentCut is therefore the authoritative installed-generation
	 * snapshot needed to remove the old contribution.  Remove it before
	 * adopting the result, otherwise a retired high-water cut can survive in
	 * cadResidentDemands and schedule another, incoherent trim after a zoom.
	 */
	const bool wasSatisfied =
	    view_lod_cad_payload_is_satisfied(payload);
	const bool hadCurrentPresentation =
	    view_lod_cad_payload_has_current_presentation(payload, *this);
	const bool priorAllocationCovered =
	    this->cadPayloadCoveredByActiveAllocation(payload);
	const bool priorAllocationMismatch = priorAllocationCovered &&
	    !view_lod_cad_payload_realizes_allocated_presentation(payload);
	this->removeCadResidentDemand(payload);
	payload->residentCut = result.residentCut;
	const unsigned int needed =
	    view_lod_cad_payload_channel_mask(payload);
	if (!result.presentationLayers.empty() &&
	    (result.channelMask & needed) == needed) {
	    std::vector<BObolLodPresentationLayer> selected;
	    const bool completeLayers = bobol_lod_select_prepared_layers(
		result.presentationLayers, payload->requiredChunks,
		payload->progressiveMesh, payload->drawMode,
		payload->activeCut, selected);
	    if (completeLayers &&
		view_lod_progressive_can_draw(
		    payload->progressiveMesh, payload->requiredChunks,
		    payload->activeCut)) {
		payload->presentationLayers = std::move(selected);
		payload->preparedCadGeometry.reset();
		payload->preparedCadGeometryRevision = 0;
		payload->presentedChunks = payload->requiredChunks;
	    } else {
		payload->presentationLayers.clear();
		payload->presentedChunks.clear();
	    }
	} else if (result.preparedCadGeometry &&
	    (result.channelMask & needed) == needed) {
	    payload->preparedCadGeometry = result.preparedCadGeometry;
	    payload->preparedCadGeometryRevision =
		result.preparedCadGeometryRevision;
	    payload->presentationLayers.clear();
	    if (view_lod_progressive_can_draw(
		    payload->progressiveMesh, payload->requiredChunks,
		    payload->activeCut))
		payload->presentedChunks = payload->requiredChunks;
	} else if (!payload->presentationLayers.empty() &&
	    view_lod_progressive_can_draw(
		payload->progressiveMesh, payload->requiredChunks,
		payload->activeCut)) {
	    /*
	     * Page layers own their renderer arrays.  A resident trim therefore
	     * cannot invalidate a still-admitted view presentation, and preserving
	     * it avoids both a box fallback and an accidental normal-style change.
	     */
	    payload->preparedCadGeometry.reset();
	    payload->preparedCadGeometryRevision = 0;
	} else {
	    payload->preparedCadGeometry.reset();
	    payload->preparedCadGeometryRevision = 0;
	    payload->presentationLayers.clear();
	    payload->presentedChunks.clear();
	}
	const bool isSatisfied =
	    view_lod_cad_payload_is_satisfied(payload);
	if (wasSatisfied != isSatisfied) {
	    if (isSatisfied)
		this->cadSatisfiedMeshPayloadCount = view_lod_saturating_add(
		    this->cadSatisfiedMeshPayloadCount, 1);
	    else
		this->cadSatisfiedMeshPayloadCount =
		    view_lod_saturating_subtract(
			this->cadSatisfiedMeshPayloadCount, 1);
	}
	const bool hasCurrentPresentation =
	    view_lod_cad_payload_has_current_presentation(payload, *this);
	if (hadCurrentPresentation != hasCurrentPresentation) {
	    if (hasCurrentPresentation)
		this->cadPresentableMeshPayloadCount =
		    view_lod_saturating_add(
			this->cadPresentableMeshPayloadCount, 1);
	    else
		this->cadPresentableMeshPayloadCount =
		    view_lod_saturating_subtract(
			this->cadPresentableMeshPayloadCount, 1);
	}
	if (payload->sourceInstanceKey.getLength() > 0) {
	    const std::string sourceKey =
		payload->sourceBindingKey.getString();
	    const std::string occurrenceKey =
		payload->sourceInstanceKey.getString();
	    if (isSatisfied) {
		const auto unsatisfied =
		    this->cadUnsatisfiedOccurrencesBySource.find(sourceKey);
		if (unsatisfied !=
			this->cadUnsatisfiedOccurrencesBySource.end()) {
		    unsatisfied->second.erase(occurrenceKey);
		    if (unsatisfied->second.empty())
			this->cadUnsatisfiedOccurrencesBySource.erase(
			    unsatisfied);
		}
	    } else {
		this->cadUnsatisfiedOccurrencesBySource[sourceKey].insert(
		    occurrenceKey);
	    }
	}
	this->addCadResidentDemand(payload);
	const char *traceFilter = getenv("BOBOL_LOD_TRACE_OBJECT");
	if (getenv("BOBOL_LOD_TRACE_COMPACTION") && traceFilter &&
	    traceFilter[0] &&
	    (strstr(payload->sourceName.getString(), traceFilter) ||
	     strstr(payload->sourcePath.getString(), traceFilter))) {
	    const SbVec3f qmin = payload->progressiveMesh->quantizationMinimum();
	    const SbVec3f qmax = payload->progressiveMesh->quantizationMaximum();
	    BObolMeshLodCutInfo cutInfo = {};
	    (void)payload->progressiveMesh->cutInfo(
		payload->activeCut, &cutInfo);
	    bu_log("BObol resident compaction adopt object=%s active=%d "
		   "requested=%d pixels=%.9g target=%.9g error=%.9g "
		   "object_error=%.17g q=[%.9g %.9g %.9g]-"
		   "[%.9g %.9g %.9g] revision=%llu chunks=%zu/%zu\n",
		   payload->sourceName.getString(), payload->activeCut,
		   payload->requestedCut, payload->projectedPixelDiameter,
		   payload->targetPixelError,
		   payload->progressiveMesh->projectedErrorAtCut(
		       payload->activeCut, payload->projectedPixelDiameter),
		   cutInfo.object_error,
		   qmin[0], qmin[1], qmin[2], qmax[0], qmax[1], qmax[2],
		   static_cast<unsigned long long>(
		       payload->progressiveMesh->revision()),
		   payload->requiredChunks.size(),
		   payload->presentedChunks.size());
	}

	const std::string sourceKey = payload->sourceBindingKey.getString();
	SourcePublication &publication = publications[sourceKey];
	if (publication.occurrenceKey.getLength() == 0 &&
	    payload->sourceInstanceKey.getLength() > 0)
	    publication.occurrenceKey = payload->sourceInstanceKey;
	if (payload->sourceInstanceKey.getLength() == 0)
	    publication.fullResync = true;
	const bool allocationCovered =
	    this->cadPayloadCoveredByActiveAllocation(payload);
	const bool activeCutDrawable =
	    view_lod_cad_payload_has_drawable_presentation_at(
		payload, payload->activeCut);
	const bool allocatedCutDrawable = allocationCovered &&
	    view_lod_cad_payload_has_drawable_presentation_at(
		payload, payload->allocatedCut);
	if (priorAllocationCovered && allocationCovered) {
	    const bool mismatch =
		!view_lod_cad_payload_realizes_allocated_presentation(payload);
	    if (priorAllocationMismatch != mismatch) {
		this->cadActiveAllocationMismatchCount = mismatch ?
		    view_lod_saturating_add(
			this->cadActiveAllocationMismatchCount, 1) :
		    view_lod_saturating_subtract(
			this->cadActiveAllocationMismatchCount, 1);
	    }
	}
	if (!allocationCovered)
	    uncoveredPayloadCount++;
	if (!activeCutDrawable)
	    unavailableActiveCutCount++;
	if (allocationCovered && !allocatedCutDrawable)
	    unavailableAllocatedCutCount++;
	publication.preservesAllocation =
	    publication.preservesAllocation &&
	    allocationCovered && activeCutDrawable && allocatedCutDrawable;
    }

    if (getenv("BOBOL_LOD_TRACE_COMPACTION"))
	bu_log("BObol resident compaction publish asset=%s resident=%d "
	       "payloads=%zu sources=%zu allocation_current=%d uncovered=%zu "
	       "active_unavailable=%zu allocated_unavailable=%zu\n",
	       result.assetKey.getString(), result.residentCut,
	       indexed->second.size(), publications.size(),
	       hadCurrentAllocation ? 1 : 0, uncoveredPayloadCount,
	       unavailableActiveCutCount, unavailableAllocatedCutCount);

    for (const auto &entry : publications) {
	const SourcePublication &publication = entry.second;
	if (publication.fullResync) {
	    this->noteResidentMeshesChanged(
		"legacy-resident-prefix-compaction");
	} else {
	    this->noteCadOccurrenceChanged(
		entry.first, publication.occurrenceKey,
		publication.preservesAllocation ? FALSE : TRUE);
	}
	if (hadCurrentAllocation &&
	    (publication.fullResync || !publication.preservesAllocation))
	    adoption.allocationInvalidated = TRUE;
	adoption.publishedSourceCount++;
    }
    return adoption;
}

uint64_t
BObolViewLodState::cadRevision(void) const
{
    return this->cadBindingsRevision;
}

void
BObolViewLodState::cadOccurrenceChangesSince(
    const SoBRLDatabaseSource *source, uint64_t revision,
    std::vector<SbString> &occurrenceKeys, SbBool &fullResync) const
{
    occurrenceKeys.clear();
    fullResync = revision < this->cadFullResyncRevision ? TRUE : FALSE;
    if (fullResync || !source)
	return;

    const std::string sourceKey = view_lod_source_primary_key(source);
    const auto changes = this->cadOccurrenceChanges.find(sourceKey);
    if (changes == this->cadOccurrenceChanges.end())
	return;

    std::unordered_set<std::string> seen;
    for (const CadOccurrenceChange &change : changes->second) {
	if (change.revision <= revision ||
	    change.occurrenceKey.getLength() == 0)
	    continue;
	if (seen.insert(change.occurrenceKey.getString()).second)
	    occurrenceKeys.push_back(change.occurrenceKey);
    }
}

void
BObolViewLodState::acknowledgeCadOccurrenceChanges(
    const SoBRLDatabaseSource *source, uint64_t revision) const
{
    if (!source)
	return;
    const std::string sourceKey = view_lod_source_primary_key(source);
    auto changes = this->cadOccurrenceChanges.find(sourceKey);
    if (changes == this->cadOccurrenceChanges.end())
	return;
    std::vector<CadOccurrenceChange> &entries = changes->second;
    entries.erase(std::remove_if(entries.begin(), entries.end(),
	[revision](const CadOccurrenceChange &change) {
	    return change.revision <= revision;
	}), entries.end());
    if (entries.empty())
	this->cadOccurrenceChanges.erase(changes);
}

void
BObolViewLodState::invalidateCadAllocationCoverage(const char *reason)
{
    if (getenv("BOBOL_LOD_TRACE_ALLOCATION_INVALIDATION") &&
	this->cadActiveAllocationPlanSerial != 0 &&
	this->cadActiveAllocationPlanSerial ==
	    this->cadNextAllocationPlanSerial &&
	this->cadCertifiedAllocationPopulationRevision ==
	    this->cadAllocationPopulationRevision)
	bu_log("BObol LoD allocation invalidated reason=%s plan=%llu "
	       "population=%llu cad_revision=%llu demand_revision=%llu\n",
	       reason ? reason : "unspecified",
	       static_cast<unsigned long long>(
		   this->cadActiveAllocationPlanSerial),
	       static_cast<unsigned long long>(
		   this->cadAllocationPopulationRevision),
	       static_cast<unsigned long long>(this->cadBindingsRevision),
	       static_cast<unsigned long long>(
		   this->cadResidentDemandRevision));
    bobol_identity_advance(this->cadAllocationPopulationRevision);
}

SbBool
BObolViewLodState::cadPayloadCoveredByActiveAllocation(
    const BObolViewLodState::CadPayload *payload) const
{
    if (!payload || !payload->isValid() || !payload->presentationActive ||
	!payload->progressiveMesh ||
	!payload->progressiveMesh->isValid() ||
	!this->cadActiveAllocationPlanSerial ||
	this->cadActiveAllocationPlanSerial !=
	    this->cadNextAllocationPlanSerial ||
	payload->allocationPlanSerial !=
	    this->cadActiveAllocationPlanSerial ||
	payload->allocationViewRevision != payload->viewRevision ||
	payload->allocationPolicyRevision != payload->policyRevision ||
	payload->allocationDrawMode != payload->drawMode ||
	payload->allocatedCut < payload->progressiveMesh->minimumCut() ||
	payload->allocatedCut > payload->progressiveMesh->maximumCut())
	return FALSE;
    return TRUE;
}

void
BObolViewLodState::noteCadOccurrenceChanged(
    const std::string &sourceBindingKey, const SbString &occurrenceKey,
    SbBool invalidateAllocation)
{
    /* Every occurrence mutation supersedes the cached renderer/classifier
     * report, even when it preserves the occurrence-allocation certificate.
     * The next exact frame will republish current structural and aggregate
     * projection evidence. */
    this->cadPresentationFrameStatusValid = FALSE;
    if (sourceBindingKey.empty()) {
	this->noteResidentMeshesChanged("invalid-occurrence-change");
	return;
    }
    if (occurrenceKey.getLength() == 0) {
	if (invalidateAllocation)
	    this->invalidateCadAllocationCoverage(
		"source-presentation-change");
	bobol_identity_advance(this->cadBindingsRevision);
	this->cadFullResyncRevision = this->cadBindingsRevision;
	this->cadOccurrenceChanges.clear();
	return;
    }
    if (invalidateAllocation) {
	this->invalidateCadAllocationCoverage("occurrence-presentation-change");
    }
    bobol_identity_advance(this->cadBindingsRevision);
    CadOccurrenceChange change;
    change.revision = this->cadBindingsRevision;
    change.occurrenceKey = occurrenceKey;
    this->cadOccurrenceChanges[sourceBindingKey].push_back(
	std::move(change));
}

void
BObolViewLodState::noteResidentMeshesChanged(const char *reason)
{
    this->cadPresentationFrameStatusValid = FALSE;
    this->invalidateCadAllocationCoverage(reason);
    bobol_identity_advance(this->cadBindingsRevision);
    this->cadFullResyncRevision = this->cadBindingsRevision;
    this->cadOccurrenceChanges.clear();
    if (getenv("BOBOL_COMPACT_PRESENTATION_TIMING"))
	bu_log("BObol compact presentation full-resync reason=%s "
	       "revision=%llu payloads=%zu meshes=%zu\n",
	       reason ? reason : "unknown",
	       static_cast<unsigned long long>(this->cadBindingsRevision),
	       this->cadValidPayloadCount, this->cadMeshPayloadCountValue);
}

size_t
BObolViewLodState::evictDisplayMeshes(unsigned int *evictedMeshCount)
{
    std::vector<MeshPayloadPtr> payloads =
	view_lod_unique_payloads(this->meshBindings);
    size_t bytes = 0;
    for (size_t i = 0; i < payloads.size(); i++)
	bytes += payloads[i]->estimateBytes();
    std::vector<ProxyPayloadPtr> proxyPayloads =
	view_lod_unique_proxy_payloads(this->proxyBindings);
    for (size_t i = 0; i < proxyPayloads.size(); i++)
	bytes += proxyPayloads[i]->estimateBytes();
    size_t cadPayloadCount = 0;
    for (const auto &source : this->cadSourceBindings)
	for (const auto &binding : source.second) {
	    if (!binding.second || !binding.second->isValid())
		continue;
	    bytes += binding.second->estimateBytes();
	    cadPayloadCount++;
	}

    if (evictedMeshCount)
	*evictedMeshCount = static_cast<unsigned int>(
	    payloads.size() + proxyPayloads.size() + cadPayloadCount);
    this->meshBindings.clear();
    this->proxyBindings.clear();
    this->cadSourceBindings.clear();
    this->cadSourceEntryBindings.clear();
    this->cadAssetBindings.clear();
    this->cadBindings.clear();
    this->clearCadPayloadMetrics();
    this->noteResidentMeshesChanged("display-evict-all");
    return bytes;
}

size_t
BObolViewLodState::evictDisplayMeshPayloads(
    unsigned int *evictedMeshCount)
{
    std::vector<MeshPayloadPtr> meshPayloads =
	view_lod_unique_payloads(this->meshBindings);
    std::vector<CadPayloadPtr> cadMeshPayloads;
    for (const auto &source : this->cadSourceBindings)
	for (const auto &binding : source.second) {
	    const CadPayloadPtr &payload = binding.second;
	    if (payload && payload->isValid() &&
		(payload->resultKind == BOBOL_LOD_RESULT_MESH ||
		 payload->resultKind == BOBOL_LOD_RESULT_FULL_DETAIL))
		cadMeshPayloads.push_back(payload);
	}

    size_t bytes = 0;
    for (const MeshPayloadPtr &payload : meshPayloads)
	bytes += payload->estimateBytes();
    for (const CadPayloadPtr &payload : cadMeshPayloads)
	bytes += payload->estimateBytes();
    for (const CadPayloadPtr &payload : cadMeshPayloads) {
	if (payload->presentationActive)
	    this->removeCadPayloadMetrics(payload.get());
	else
	    this->cadDisplayMeshBytes = view_lod_saturating_subtract(
		this->cadDisplayMeshBytes, payload->estimateBytes());
    }

    if (evictedMeshCount)
	*evictedMeshCount = static_cast<unsigned int>(
	    meshPayloads.size() + cadMeshPayloads.size());
    this->meshBindings.clear();
    this->cadAssetBindings.clear();
    this->cadSourceEntryBindings.clear();
    for (auto source = this->cadSourceBindings.begin();
	 source != this->cadSourceBindings.end();) {
	for (auto binding = source->second.begin();
	     binding != source->second.end();) {
	    const CadPayloadPtr &payload = binding->second;
	    if (payload &&
		(payload->resultKind == BOBOL_LOD_RESULT_MESH ||
		 payload->resultKind == BOBOL_LOD_RESULT_FULL_DETAIL))
		binding = source->second.erase(binding);
	    else
		++binding;
	}
	if (source->second.empty())
	    source = this->cadSourceBindings.erase(source);
	else
	    ++source;
    }
    for (const auto &source : this->cadSourceBindings) {
	std::vector<CadPayload *> *indexed = NULL;
	for (const auto &binding : source.second) {
	    const CadPayloadPtr &payload = binding.second;
	    if (!payload || !payload->sourceRoutingId ||
		payload->sourceEntryIndex == UINT32_MAX)
		continue;
	    if (!indexed)
		indexed = &this->cadSourceEntryBindings[
		    payload->sourceRoutingId];
	    const size_t entryIndex = static_cast<size_t>(
		payload->sourceEntryIndex);
	    if (indexed->size() <= entryIndex)
		indexed->resize(entryIndex + 1, NULL);
	    (*indexed)[entryIndex] = payload.get();
	}
    }
    for (auto binding = this->cadBindings.begin();
	 binding != this->cadBindings.end();) {
	const CadPayloadPtr &payload = binding->second;
	if (payload &&
	    (payload->resultKind == BOBOL_LOD_RESULT_MESH ||
	     payload->resultKind == BOBOL_LOD_RESULT_FULL_DETAIL)) {
	    binding = this->cadBindings.erase(binding);
	    continue;
	}
	++binding;
    }
    if (!cadMeshPayloads.empty())
	this->noteResidentMeshesChanged("display-mesh-evict");

    return bytes;
}

SoBRLViewLodElement::~SoBRLViewLodElement(void)
{
}

void
SoBRLViewLodElement::initClass(void)
{
    SO_ELEMENT_INIT_CLASS(SoBRLViewLodElement, SoElement);
}

void
SoBRLViewLodElement::init(SoState *state)
{
    inherited::init(state);
    this->viewState = NULL;
}

void
SoBRLViewLodElement::push(SoState *state)
{
    const SoBRLViewLodElement *prev =
	static_cast<const SoBRLViewLodElement *>(
	    this->getNextInStack());
    this->viewState = prev ? prev->viewState : NULL;
    inherited::push(state);
}

SbBool
SoBRLViewLodElement::matches(const SoElement *element) const
{
    const SoBRLViewLodElement *other =
	static_cast<const SoBRLViewLodElement *>(element);
    return other && this->viewState == other->viewState ? TRUE : FALSE;
}

SoElement *
SoBRLViewLodElement::copyMatchInfo(void) const
{
    SoBRLViewLodElement *element = new SoBRLViewLodElement;
    element->viewState = this->viewState;
    return element;
}

void
SoBRLViewLodElement::set(SoState *state,
			 SoNode *UNUSED(node),
			 const BObolViewLodState *newViewState)
{
    if (!state || !state->isElementEnabled(SoBRLViewLodElement::getClassStackIndex()))
	return;

    SoBRLViewLodElement *element =
	static_cast<SoBRLViewLodElement *>(
	    SoElement::getElement(state,
				  SoBRLViewLodElement::getClassStackIndex()));
    element->viewState = newViewState;
}

const BObolViewLodState *
SoBRLViewLodElement::get(SoState *state)
{
    if (!state || !state->isElementEnabled(SoBRLViewLodElement::getClassStackIndex()))
	return NULL;

    const SoBRLViewLodElement *element =
	static_cast<const SoBRLViewLodElement *>(
	    SoElement::getConstElement(state,
				       SoBRLViewLodElement::getClassStackIndex()));
    return element ? element->viewState : NULL;
}

SoBRLViewLodGroup::SoBRLViewLodGroup(void) :
    viewState(NULL),
    softwareWireMode(SoCADViewState::SOFTWARE_WIRE_AUTO)
{
    SO_NODE_CONSTRUCTOR(SoBRLViewLodGroup);
}

SoBRLViewLodGroup::~SoBRLViewLodGroup(void)
{
}

void
SoBRLViewLodGroup::initClass(void)
{
    SO_NODE_INIT_CLASS(SoBRLViewLodGroup, SoGroup, "Group");
    SO_ENABLE(SoGLRenderAction, SoBRLViewLodElement);
    SO_ENABLE(SoGetBoundingBoxAction, SoBRLViewLodElement);
    SO_ENABLE(SoRayPickAction, SoBRLViewLodElement);
}

void
SoBRLViewLodGroup::setViewLodState(BObolViewLodState *newViewState)
{
    this->viewState = newViewState;
}

BObolViewLodState *
SoBRLViewLodGroup::getViewLodState(void) const
{
    return this->viewState;
}

void
SoBRLViewLodGroup::setSoftwareWireMode(int mode)
{
    if (mode < SoCADViewState::SOFTWARE_WIRE_AUTO ||
	mode > SoCADViewState::SOFTWARE_WIRE_FAST)
	mode = SoCADViewState::SOFTWARE_WIRE_AUTO;
    this->softwareWireMode = mode;
}

int
SoBRLViewLodGroup::getSoftwareWireMode(void) const
{
    return this->softwareWireMode;
}

SbBool
SoBRLViewLodGroup::pushViewState(SoAction *action)
{
    if (!action || !this->viewState)
	return FALSE;

    SoState *state = action->getState();
    if (!state || !state->isElementEnabled(SoBRLViewLodElement::getClassStackIndex()))
	return FALSE;

    state->push();
    SoBRLViewLodElement::set(state, this, this->viewState);
    if (state->isElementEnabled(
	    SoCADViewStateElement::getClassStackIndex())) {
	Obol::CadViewState cadState =
	    this->viewState->cadPresentationViewState();
	cadState.softwareWireMode =
	    static_cast<Obol::CadSoftwareWireMode>(this->softwareWireMode);
	SoCADViewStateElement::set(state, cadState);
    }
    return TRUE;
}

void
SoBRLViewLodGroup::popViewState(SoAction *action, SbBool pushed)
{
    if (!pushed || !action)
	return;

    SoState *state = action->getState();
    if (state)
	state->pop();
}

void
SoBRLViewLodGroup::doAction(SoAction *action)
{
    const SbBool pushed = this->pushViewState(action);
    inherited::doAction(action);
    this->popViewState(action, pushed);
}

void
SoBRLViewLodGroup::GLRender(SoGLRenderAction *action)
{
    const SbBool pushed = this->pushViewState(action);
    inherited::GLRender(action);
    this->popViewState(action, pushed);
}

void
SoBRLViewLodGroup::callback(SoCallbackAction *action)
{
    const SbBool pushed = this->pushViewState(action);
    inherited::callback(action);
    this->popViewState(action, pushed);
}

void
SoBRLViewLodGroup::getBoundingBox(SoGetBoundingBoxAction *action)
{
    const SbBool pushed = this->pushViewState(action);
    inherited::getBoundingBox(action);
    this->popViewState(action, pushed);
}

void
SoBRLViewLodGroup::pick(SoPickAction *action)
{
    const SbBool pushed = this->pushViewState(action);
    inherited::pick(action);
    this->popViewState(action, pushed);
}

const BObolViewLodState::MeshPayload *
bobol_view_lod_mesh_for_action(SoAction *action,
				 const SoBRLMeshShape *shape)
{
    if (!action || !shape)
	return NULL;

    const BObolViewLodState *viewState =
	SoBRLViewLodElement::get(action->getState());
    return viewState ? viewState->findMesh(shape) : NULL;
}

const BObolViewLodState *
bobol_view_lod_state_for_action(SoAction *action)
{
    return action ? SoBRLViewLodElement::get(action->getState()) : NULL;
}

const BObolViewLodState::ProxyPayload *
bobol_view_lod_proxy_for_action(SoAction *action,
				  const SoBRLMeshShape *shape)
{
    if (!action || !shape)
	return NULL;

    const BObolViewLodState *viewState =
	SoBRLViewLodElement::get(action->getState());
    return viewState ? viewState->findProxy(shape) : NULL;
}

const BObolViewLodState::CadPayload *
bobol_view_lod_cad_for_action(SoAction *action,
				const SoBRLDatabaseSource *source)
{
    if (!action || !source)
	return NULL;

    const BObolViewLodState *viewState =
	SoBRLViewLodElement::get(action->getState());
    return viewState ? viewState->findCad(source) : NULL;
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
