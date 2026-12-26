/*          V I E W _ L O D _ R E T A R G E T . C P P             
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 */

#include "common.h"
#include "view_lod_private.h"

const BObolViewLodState::MeshPayload *
BObolViewLodState::findMesh(const SoBRLMeshShape *shape) const
{
    if (this->meshBindings.empty())
	return NULL;

    std::vector<std::string> keys;
    view_lod_shape_keys(keys, shape);
    for (size_t i = 0; i < keys.size(); i++) {
	std::unordered_map<std::string, MeshPayloadPtr>::const_iterator it =
	    this->meshBindings.find(keys[i]);
	if (it != this->meshBindings.end() && it->second &&
	    it->second->isValid())
	    return it->second.get();
    }

    return NULL;
}

const BObolViewLodState::MeshPayload *
BObolViewLodState::findMeshForResult(
    const BObolLodResult &result) const
{
    if (this->meshBindings.empty())
	return NULL;

    std::vector<std::string> keys;
    view_lod_result_keys(keys, result);
    for (size_t i = 0; i < keys.size(); i++) {
	std::unordered_map<std::string, MeshPayloadPtr>::const_iterator it =
	    this->meshBindings.find(keys[i]);
	if (it != this->meshBindings.end() && it->second &&
	    it->second->isValid())
	    return it->second.get();
    }

    return NULL;
}

const BObolViewLodState::ProxyPayload *
BObolViewLodState::findProxy(const SoBRLMeshShape *shape) const
{
    if (this->proxyBindings.empty())
	return NULL;

    std::vector<std::string> keys;
    view_lod_shape_keys(keys, shape);
    for (size_t i = 0; i < keys.size(); i++) {
	std::unordered_map<std::string, ProxyPayloadPtr>::const_iterator it =
	    this->proxyBindings.find(keys[i]);
	if (it != this->proxyBindings.end() && it->second &&
	    it->second->isValid())
	    return it->second.get();
    }

    return NULL;
}

const BObolViewLodState::ProxyPayload *
BObolViewLodState::findProxyForResult(
    const BObolLodResult &result) const
{
    if (this->proxyBindings.empty())
	return NULL;

    std::vector<std::string> keys;
    view_lod_result_keys(keys, result);
    for (size_t i = 0; i < keys.size(); i++) {
	std::unordered_map<std::string, ProxyPayloadPtr>::const_iterator it =
	    this->proxyBindings.find(keys[i]);
	if (it != this->proxyBindings.end() && it->second &&
	    it->second->isValid())
	    return it->second.get();
    }

    return NULL;
}

const BObolViewLodState::CadPayload *
BObolViewLodState::findCad(const SoBRLDatabaseSource *source) const
{
    if (this->cadBindings.empty())
	return NULL;

    std::vector<std::string> keys;
    view_lod_source_keys(keys, source);
    for (size_t i = 0; i < keys.size(); i++) {
	std::unordered_map<std::string, CadPayloadPtr>::const_iterator it =
	    this->cadBindings.find(keys[i]);
	if (it != this->cadBindings.end() && it->second &&
	    it->second->isValid())
	    return it->second.get();
    }

    return NULL;
}

void
BObolViewLodState::findCadPayloadsUnordered(
    const SoBRLDatabaseSource *source,
    std::vector<const CadPayload *> &payloads) const
{
    payloads.clear();
    if (!source || this->cadSourceBindings.empty())
	return;

    const std::string sourceKey = view_lod_source_primary_key(source);
    const auto sourcePayloads = this->cadSourceBindings.find(sourceKey);
    if (sourcePayloads == this->cadSourceBindings.end())
	return;

    payloads.reserve(sourcePayloads->second.size());
    for (const auto &binding : sourcePayloads->second) {
	const CadPayloadPtr &payload = binding.second;
	/*
	 * cadSourceBindings is the authoritative, validated occurrence table.
	 * Payloads enter it only through applySourceResultInternal after complete
	 * validation and are erased rather than invalidated.  Revalidating every
	 * progressive mesh here performs an atomic shared-generation retain for
	 * every occurrence in a full scene synchronization.
	 */
	if (payload)
	    payloads.push_back(payload.get());
    }
}

void
BObolViewLodState::findCadPayloads(
    const SoBRLDatabaseSource *source,
    std::vector<const CadPayload *> &payloads) const
{
    this->findCadPayloadsUnordered(source, payloads);
    std::sort(payloads.begin(), payloads.end(),
	[](const CadPayload *a, const CadPayload *b) {
	    /* The compact source registry already assigns a deterministic order
	     * within one population epoch.  Prefer its integer key: comparing
	     * three path strings O(N log N) was measurable during large-scene
	     * allocation.  Stale/legacy records retain the canonical string
	     * fallback, so ordering remains total while a source is repopulated. */
	    if (a->sourcePopulationEpoch != 0 &&
		a->sourcePopulationEpoch == b->sourcePopulationEpoch &&
		a->sourceEntryIndex != UINT32_MAX &&
		b->sourceEntryIndex != UINT32_MAX &&
		a->sourceEntryIndex != b->sourceEntryIndex)
		return a->sourceEntryIndex < b->sourceEntryIndex;
	    const int instanceOrder = bu_strcmp(a->sourceInstanceKey.getString(),
		b->sourceInstanceKey.getString());
	    if (instanceOrder != 0)
		return instanceOrder < 0;
	    const int pathOrder = bu_strcmp(a->sourcePath.getString(),
		b->sourcePath.getString());
	    if (pathOrder != 0)
		return pathOrder < 0;
	    return bu_strcmp(a->cacheKey.getString(),
		b->cacheKey.getString()) < 0;
	});
}

const BObolViewLodState::CadPayload *
BObolViewLodState::findCadForOccurrence(
    const SoBRLDatabaseSource *source,
    const SbString &occurrenceKey) const
{
    if (!source || occurrenceKey.getLength() == 0 ||
	this->cadSourceBindings.empty())
	return NULL;
    const auto sourcePayloads = this->cadSourceBindings.find(
	view_lod_source_primary_key(source));
    if (sourcePayloads == this->cadSourceBindings.end())
	return NULL;
    const auto payload =
	sourcePayloads->second.find(occurrenceKey.getString());
    return payload != sourcePayloads->second.end() && payload->second ?
	payload->second.get() : NULL;
}

const BObolViewLodState::CadPayload *
BObolViewLodState::findCadForSourceEntry(
    const SoBRLDatabaseSource *source, uint32_t sourceEntryIndex,
    const SbString &occurrenceKey) const
{
    if (!source || sourceEntryIndex == UINT32_MAX ||
	occurrenceKey.getLength() == 0 ||
	this->cadSourceEntryBindings.empty())
	return NULL;
    const auto sourceEntries = this->cadSourceEntryBindings.find(
	source->getCompactSourceRoutingId());
    if (sourceEntries == this->cadSourceEntryBindings.end() ||
	static_cast<size_t>(sourceEntryIndex) >= sourceEntries->second.size())
	return NULL;
    const CadPayload *payload = sourceEntries->second[
	static_cast<size_t>(sourceEntryIndex)];
    if (!payload || payload->sourceEntryIndex != sourceEntryIndex ||
	payload->sourcePopulationEpoch !=
	    source->getCompactPopulationEpoch() ||
	bu_strcmp(payload->sourceInstanceKey.getString(),
	    occurrenceKey.getString()) != 0)
	return NULL;
    return payload;
}

const BObolViewLodState::CadPayload *
BObolViewLodState::findCadForAsset(
    const SoBRLDatabaseSource *source,
    const SbString &assetPath) const
{
    if (!source || assetPath.getLength() == 0 ||
	this->cadAssetBindings.empty())
	return NULL;
    const auto sourceAssets = this->cadAssetBindings.find(
	view_lod_source_primary_key(source));
    if (sourceAssets == this->cadAssetBindings.end())
	return NULL;
    const auto payload = sourceAssets->second.find(assetPath.getString());
    if (payload == sourceAssets->second.end() || !payload->second)
	return NULL;
    const CadPayload *resident = payload->second.get();
    const bool progressive = resident->progressiveMesh &&
	resident->progressiveMesh->isValid();
    const bool terminal =
	resident->resultKind == BOBOL_LOD_RESULT_FULL_DETAIL &&
	resident->preparedCadGeometry;
    return progressive || terminal ? resident : NULL;
}

void
BObolViewLodState::removeResidentCadProgressiveMetrics(
    const ResidentCadProgressiveCut &binding)
{
    if (binding.activeCut >= 0 &&
	static_cast<size_t>(binding.activeCut) < Obol::ProgressiveCutLimit &&
	this->residentCadProgressiveActiveCutCounts[binding.activeCut] > 0)
	this->residentCadProgressiveActiveCutCounts[binding.activeCut]--;
    if (binding.requestedCut >= 0 &&
	static_cast<size_t>(binding.requestedCut) < Obol::ProgressiveCutLimit &&
	this->residentCadProgressiveRequestedCutCounts[binding.requestedCut] > 0)
	this->residentCadProgressiveRequestedCutCounts[binding.requestedCut]--;
    this->residentCadProgressiveCountValue = view_lod_saturating_subtract(
	this->residentCadProgressiveCountValue, 1);
    this->residentCadProgressiveActiveRenderCost =
	view_lod_saturating_subtract(
	    this->residentCadProgressiveActiveRenderCost,
	    binding.activeRenderCost);
    this->residentCadProgressiveMinimumRenderCost =
	view_lod_saturating_subtract(
	    this->residentCadProgressiveMinimumRenderCost,
	    binding.minimumRenderCost);
    for (size_t ceiling = 0; ceiling < Obol::ProgressiveCutLimit; ++ceiling)
	this->residentCadProgressiveCeilingRenderCosts[ceiling] =
	    view_lod_saturating_subtract(
		this->residentCadProgressiveCeilingRenderCosts[ceiling],
		binding.ceilingRenderCosts[ceiling]);
}

int
BObolViewLodState::residentCadProgressiveCut(
    const SoBRLDatabaseSource *source, uint32_t sourceEntryIndex,
    const SbString &occurrenceKey, uint64_t geometryRevision) const
{
    if (!source || sourceEntryIndex == UINT32_MAX ||
	occurrenceKey.getLength() == 0)
	return -1;
    const auto sourceCuts = this->residentCadProgressiveCuts.find(
	source->getCompactSourceRoutingId());
    if (sourceCuts == this->residentCadProgressiveCuts.end() ||
	sourceCuts->second.populationEpoch !=
	    source->getCompactPopulationEpoch())
	return -1;
    const auto binding = sourceCuts->second.cuts.find(sourceEntryIndex);
    if (binding == sourceCuts->second.cuts.end() ||
	binding->second.geometryRevision != geometryRevision ||
	bu_strcmp(binding->second.occurrenceKey.getString(),
	    occurrenceKey.getString()) != 0)
	return -1;
    return binding->second.activeCut;
}

size_t
BObolViewLodState::synchronizeResidentCadProgressiveSource(
    const SoBRLDatabaseSource *source)
{
    if (!source)
	return 0;
    const uint64_t routingId = source->getCompactSourceRoutingId();
    auto sourceCuts = this->residentCadProgressiveCuts.find(routingId);
    if (sourceCuts == this->residentCadProgressiveCuts.end())
	return 0;

    const uint64_t populationEpoch = source->getCompactPopulationEpoch();
    const uint64_t inventoryRevision = source->getDisplayMeshLodRevision();
    ResidentCadProgressiveSource &bindings = sourceCuts->second;
    if (bindings.populationEpoch == populationEpoch &&
	bindings.inventoryRevision == inventoryRevision)
	return 0;

    std::vector<uint32_t> candidates;
    if (bindings.populationEpoch != populationEpoch) {
	candidates.reserve(bindings.cuts.size());
	for (const auto &binding : bindings.cuts)
	    candidates.push_back(binding.first);
    } else {
	std::vector<size_t> changedEntries;
	if (bindings.inventoryRevision == 0 ||
	    !source->getDisplayMeshLodChangedEntries(
		bindings.inventoryRevision, changedEntries)) {
	    candidates.reserve(bindings.cuts.size());
	    for (const auto &binding : bindings.cuts)
		candidates.push_back(binding.first);
	} else {
	    candidates.reserve(changedEntries.size());
	    for (size_t entry : changedEntries)
		if (entry <= UINT32_MAX)
		    candidates.push_back(static_cast<uint32_t>(entry));
	}
    }

    size_t removed = 0;
    const std::string sourceKey = view_lod_source_primary_key(source);
    for (uint32_t entryIndex : candidates) {
	auto binding = bindings.cuts.find(entryIndex);
	if (binding == bindings.cuts.end())
	    continue;
	BObolCompactLodPlanningSummary planning;
	const bool current = bindings.populationEpoch == populationEpoch &&
	    entryIndex <= static_cast<uint32_t>(INT_MAX) &&
	    source->getCompactLodPlanningSummary(
		static_cast<int>(entryIndex), planning) &&
	    planning.valid && planning.residentProgressiveGeometry &&
	    planning.geometryRevision == binding->second.geometryRevision &&
	    bu_strcmp(planning.sourceInstanceKey.getString(),
		binding->second.occurrenceKey.getString()) == 0;
	if (current)
	    continue;
	const SbString occurrenceKey = binding->second.occurrenceKey;
	this->removeResidentCadProgressiveMetrics(binding->second);
	bindings.cuts.erase(binding);
	this->noteCadOccurrenceChanged(sourceKey, occurrenceKey);
	removed++;
    }
    bindings.populationEpoch = populationEpoch;
    bindings.inventoryRevision = inventoryRevision;
    if (bindings.cuts.empty())
	this->residentCadProgressiveCuts.erase(sourceCuts);
    return removed;
}

SbBool
BObolViewLodState::retargetResidentCadProgressiveCut(
    const SoBRLDatabaseSource *source, uint32_t sourceEntryIndex,
    const SbString &occurrenceKey, int activeCut, int requestedCut,
    uint64_t viewRevision, uint64_t policyRevision)
{
    if (!source || sourceEntryIndex == UINT32_MAX ||
	occurrenceKey.getLength() == 0 ||
	sourceEntryIndex > static_cast<uint32_t>(INT_MAX))
	return FALSE;
    (void)this->synchronizeResidentCadProgressiveSource(source);
    BObolCompactLodPlanningSummary planning;
    BObolCompactResidentProgressiveSummary progressive;
    if (!source->getCompactLodPlanningSummary(
	    static_cast<int>(sourceEntryIndex), planning) ||
	!planning.valid || !planning.residentProgressiveGeometry ||
	bu_strcmp(planning.sourceInstanceKey.getString(),
	    occurrenceKey.getString()) != 0 ||
	!source->getCompactResidentProgressiveSummary(
	    static_cast<int>(sourceEntryIndex), progressive) ||
	!progressive.valid || activeCut < progressive.minimumCut ||
	activeCut > progressive.residentCut ||
	requestedCut < progressive.minimumCut ||
	requestedCut > progressive.residentCut)
	return FALSE;

    const uint64_t routingId = source->getCompactSourceRoutingId();
    const uint64_t populationEpoch = source->getCompactPopulationEpoch();
    ResidentCadProgressiveSource &sourceCuts =
	this->residentCadProgressiveCuts[routingId];
    sourceCuts.populationEpoch = populationEpoch;
    sourceCuts.inventoryRevision = source->getDisplayMeshLodRevision();

    ResidentCadProgressiveCut &binding = sourceCuts.cuts[sourceEntryIndex];
    const bool initialized = binding.activeCut >= 0;
    if (initialized &&
	bu_strcmp(binding.occurrenceKey.getString(),
	    occurrenceKey.getString()) != 0)
	return FALSE;
    const int previousRequestedCut = binding.requestedCut;
    const bool activeChanged = !initialized || binding.activeCut != activeCut;
    const bool requestedChanged = !initialized ||
	previousRequestedCut != requestedCut;
    const bool metadataChanged = requestedChanged ||
	binding.viewRevision != viewRevision ||
	binding.policyRevision != policyRevision;
    if (!activeChanged && !metadataChanged)
	return TRUE;
    if (activeChanged && initialized) {
	if (static_cast<size_t>(binding.activeCut) <
		Obol::ProgressiveCutLimit &&
	    this->residentCadProgressiveActiveCutCounts[
		binding.activeCut] > 0)
	    this->residentCadProgressiveActiveCutCounts[
		binding.activeCut]--;
	this->residentCadProgressiveActiveRenderCost =
	    view_lod_saturating_subtract(
		this->residentCadProgressiveActiveRenderCost,
		binding.activeRenderCost);
	this->residentCadProgressiveMinimumRenderCost =
	    view_lod_saturating_subtract(
		this->residentCadProgressiveMinimumRenderCost,
		binding.minimumRenderCost);
	for (size_t ceiling = 0;
	     ceiling < Obol::ProgressiveCutLimit; ++ceiling)
	    this->residentCadProgressiveCeilingRenderCosts[ceiling] =
		view_lod_saturating_subtract(
		    this->residentCadProgressiveCeilingRenderCosts[ceiling],
		    binding.ceilingRenderCosts[ceiling]);
    }
    if (requestedChanged && initialized && previousRequestedCut >= 0 &&
	static_cast<size_t>(previousRequestedCut) <
	    Obol::ProgressiveCutLimit &&
	this->residentCadProgressiveRequestedCutCounts[
	    previousRequestedCut] > 0)
	this->residentCadProgressiveRequestedCutCounts[previousRequestedCut]--;
    binding.occurrenceKey = occurrenceKey;
    binding.activeCut = activeCut;
    binding.requestedCut = requestedCut;
    binding.viewRevision = viewRevision;
    binding.policyRevision = policyRevision;
    binding.geometryRevision = planning.geometryRevision;
    if (requestedChanged)
	this->residentCadProgressiveRequestedCutCounts[requestedCut]++;
    if (activeChanged) {
	const auto cutCost = [&progressive, source](int cut) {
	    BObolLodCounts counts;
	    const size_t primitives = progressive.primitiveCounts[
		static_cast<size_t>(cut)];
	    counts.lineCount = primitives;
	    counts.pointCount = primitives > SIZE_MAX / 2 ? SIZE_MAX :
		primitives * 2;
	    return bobol_lod_render_cost_units(
		counts, source->getEffectiveLodDrawMode(), 1);
	};
	binding.activeRenderCost = cutCost(activeCut);
	binding.minimumRenderCost = cutCost(progressive.minimumCut);
	for (size_t ceiling = 0;
	     ceiling < Obol::ProgressiveCutLimit; ++ceiling) {
	    const int selectedCut = std::max(progressive.minimumCut,
		std::min(activeCut, static_cast<int>(ceiling)));
	    binding.ceilingRenderCosts[ceiling] = cutCost(selectedCut);
	}
	if (!initialized)
	    this->residentCadProgressiveCountValue = view_lod_saturating_add(
		this->residentCadProgressiveCountValue, 1);
	this->residentCadProgressiveActiveCutCounts[activeCut]++;
	this->residentCadProgressiveActiveRenderCost =
	    view_lod_saturating_add(
		this->residentCadProgressiveActiveRenderCost,
		binding.activeRenderCost);
	this->residentCadProgressiveMinimumRenderCost =
	    view_lod_saturating_add(
		this->residentCadProgressiveMinimumRenderCost,
		binding.minimumRenderCost);
	for (size_t ceiling = 0;
	     ceiling < Obol::ProgressiveCutLimit; ++ceiling)
	    this->residentCadProgressiveCeilingRenderCosts[ceiling] =
		view_lod_saturating_add(
		    this->residentCadProgressiveCeilingRenderCosts[ceiling],
		    binding.ceilingRenderCosts[ceiling]);
	this->noteCadOccurrenceChanged(
	    view_lod_source_primary_key(source), occurrenceKey);
    }
    return TRUE;
}

SbBool
BObolViewLodState::refreshResidentCadProgressivePresentation(
    const SoBRLDatabaseSource *source, uint32_t sourceEntryIndex,
    const SbString &occurrenceKey, uint64_t geometryRevision)
{
    if (!source || sourceEntryIndex == UINT32_MAX ||
	occurrenceKey.getLength() == 0)
	return FALSE;

    const auto sourceCuts = this->residentCadProgressiveCuts.find(
	source->getCompactSourceRoutingId());
    if (sourceCuts == this->residentCadProgressiveCuts.end() ||
	sourceCuts->second.populationEpoch !=
	    source->getCompactPopulationEpoch() ||
	sourceCuts->second.inventoryRevision !=
	    source->getDisplayMeshLodRevision())
	return FALSE;

    const auto binding = sourceCuts->second.cuts.find(sourceEntryIndex);
    if (binding == sourceCuts->second.cuts.end() ||
	binding->second.geometryRevision != geometryRevision ||
	bu_strcmp(binding->second.occurrenceKey.getString(),
	    occurrenceKey.getString()) != 0)
	return FALSE;

    this->noteCadOccurrenceChanged(
	view_lod_source_primary_key(source), binding->second.occurrenceKey,
	FALSE);
    return TRUE;
}

const BObolViewLodState::CadPayload *
BObolViewLodState::findCadForResult(
    const SoBRLDatabaseSource *source,
    const BObolLodResult &result) const
{
    if (!source || this->cadSourceBindings.empty())
	return NULL;

    const std::string sourceKey = view_lod_source_primary_key(source);
    const auto sourcePayloads = this->cadSourceBindings.find(sourceKey);
    if (sourcePayloads == this->cadSourceBindings.end())
	return NULL;
    const std::string occurrenceKey =
	view_lod_cad_occurrence_key(result.request.occurrenceKey);
    const auto payload = sourcePayloads->second.find(occurrenceKey);
    if (payload == sourcePayloads->second.end() || !payload->second ||
	!payload->second->isValid())
	return NULL;

    if (result.request.occurrenceKey.getLength() > 0)
	return payload->second.get();
    if (view_lod_paths_equal(payload->second->sourcePath,
	    result.request.objectPath) ||
	(payload->second->sourceName.getLength() > 0 &&
	 result.request.objectName.getLength() > 0 &&
	 bu_strcmp(payload->second->sourceName.getString(),
	    result.request.objectName.getString()) == 0))
	return payload->second.get();
    return NULL;
}

SbBool
BObolViewLodState::hasCadOccurrenceTerminalFailure(
    const SoBRLDatabaseSource *source,
    const BObolLodRequest &request) const
{
    if (!source)
	return FALSE;
    const auto sourceFailures = this->cadOccurrenceFailures.find(
	view_lod_source_primary_key(source));
    if (sourceFailures == this->cadOccurrenceFailures.end())
	return FALSE;
    const auto failed = sourceFailures->second.find(
	view_lod_cad_occurrence_key(request.occurrenceKey));
    if (failed == sourceFailures->second.end())
	return FALSE;
    const CadOccurrenceFailure &failure = failed->second;
    const SbBool matches = failure.databaseRevision == request.databaseRevision &&
	failure.sourceRevision == request.sourceRevision &&
	failure.sourceContentHash == request.sourceContentHash &&
	failure.viewRevision == request.viewRevision &&
	failure.policyRevision == request.policyRevision &&
	/* A cold traversal intentionally carries -1 until the provider resolves
	 * physical pixel demand against the retained hierarchy.  The failure
	 * stores that resolved ordinal.  Equal view/policy/source epochs make the
	 * unresolved request the same demand; requiring -1 == resolvedCut caused
	 * an otherwise terminal miss to be resubmitted every quiet frame. */
	(request.requestedCut < 0 ||
	 failure.requestedCut == request.requestedCut) &&
	failure.drawMode == request.drawMode &&
	failure.qualityTier == request.qualityTier &&
	view_lod_provider_status_is_terminal_failure(
	    failure.providerStatus) ? TRUE : FALSE;
    if (!matches && getenv("BOBOL_CHUNK_DEBUG"))
	bu_log("BObol terminal failure mismatch db=%llu/%llu source=%llu/%llu "
	    "hash=%llu/%llu view=%llu/%llu policy=%llu/%llu cut=%d/%d "
	    "mode=%d/%d tier=%d/%d status=%d\n",
	    static_cast<unsigned long long>(failure.databaseRevision),
	    static_cast<unsigned long long>(request.databaseRevision.value()),
	    static_cast<unsigned long long>(failure.sourceRevision),
	    static_cast<unsigned long long>(request.sourceRevision.value()),
	    static_cast<unsigned long long>(failure.sourceContentHash),
	    static_cast<unsigned long long>(request.sourceContentHash),
	    static_cast<unsigned long long>(failure.viewRevision),
	    static_cast<unsigned long long>(request.viewRevision.value()),
	    static_cast<unsigned long long>(failure.policyRevision),
	    static_cast<unsigned long long>(request.policyRevision.value()),
	    failure.requestedCut, request.requestedCut,
	    failure.drawMode, request.drawMode,
	    failure.qualityTier, request.qualityTier,
	    failure.providerStatus);
    return matches;
}

size_t
BObolViewLodState::cadOccurrenceTerminalFailureCount(void) const
{
    size_t count = 0;
    for (const auto &source : this->cadOccurrenceFailures)
	count = source.second.size() > SIZE_MAX - count ?
	    SIZE_MAX : count + source.second.size();
    return count;
}

size_t
BObolViewLodState::cadOccurrenceTerminalFailureCountForSource(
    const SoBRLDatabaseSource *source) const
{
    if (!source)
	return 0;
    const auto failures = this->cadOccurrenceFailures.find(
	view_lod_source_primary_key(source));
    return failures == this->cadOccurrenceFailures.end() ?
	0 : failures->second.size();
}

void
BObolViewLodState::clearCadOccurrenceTerminalFailures(void)
{
    this->cadOccurrenceFailures.clear();
}

const BObolViewLodState::CadPayload *
BObolViewLodState::findCadForResult(
    const BObolLodResult &result) const
{
    if (this->cadSourceBindings.empty())
	return NULL;

    for (const auto &source : this->cadSourceBindings) {
	for (const auto &binding : source.second) {
	    const CadPayloadPtr &payload = binding.second;
	    if (!payload || !payload->isValid())
		continue;
	if (result.request.occurrenceKey.getLength() > 0) {
	    if (bu_strcmp(payload->sourceInstanceKey.getString(),
		result.request.occurrenceKey.getString()) == 0)
		return payload.get();
	    continue;
	}
	if (view_lod_paths_equal(payload->sourcePath,
		result.request.objectPath) ||
	    (payload->sourceName.getLength() > 0 &&
	     result.request.objectName.getLength() > 0 &&
	     bu_strcmp(payload->sourceName.getString(),
		result.request.objectName.getString()) == 0))
	    return payload.get();
	}
    }

    return NULL;
}

SbBool
BObolViewLodState::retargetMeshPayload(
    const BObolViewLodState::MeshPayload *target,
    int activeCut,
    int requestedCut,
    uint64_t viewRevision,
    uint64_t policyRevision)
{
    if (!target || !target->progressiveMesh ||
	!view_lod_progressive_can_draw(target->progressiveMesh,
	    target->requiredChunks, activeCut) ||
	requestedCut < 0)
	return FALSE;

    MeshPayloadPtr payload;
    for (const auto &binding : this->meshBindings) {
	if (binding.second && binding.second.get() == target) {
	    payload = binding.second;
	    break;
	}
    }
    if (!payload)
	return FALSE;

    payload->activeCut = activeCut;
    payload->requestedCut = requestedCut;
    /* residentCut is the last population-bearing PoP cut published for
     * this payload.  A coordinate-only plateau may make a finer activeCut
     * drawable without changing that population high-water mark, so do not
     * overwrite it from the selected cut or from a newer worker generation. */
    payload->residentAdmissionRevision = 0;
    payload->memoryLimited = FALSE;
    payload->viewRevision = viewRevision;
    payload->policyRevision = policyRevision;
    payload->counts = view_lod_progressive_counts(
	payload->progressiveMesh, payload->requiredChunks,
	activeCut, payload->hasNormals);
    return TRUE;
}

SbBool
BObolViewLodState::retargetCadPayload(
    const BObolViewLodState::CadPayload *target,
    int activeCut,
    const BObolLodRequest &demand)
{
    if (!target || target->ownerState != this)
	return FALSE;

    CadPayloadPtr payload;
    const auto source = this->cadSourceBindings.find(
	target->sourceBindingKey.getString());
    if (source != this->cadSourceBindings.end()) {
	const auto occurrence = source->second.find(
	    view_lod_cad_occurrence_key(target->sourceInstanceKey));
	if (occurrence != source->second.end() &&
	    occurrence->second.get() == target)
	    payload = occurrence->second;
    }
    if (!payload)
	return FALSE;

    const int requestedCut = demand.requestedCut;
    /* Full-detail source meshes have no PoP prefix to change, but their
     * projected footprint and visual emphasis remain view-local allocator
     * inputs.  Retaining stale camera epochs here causes the scene allocator
     * to reject otherwise valid exact meshes as non-candidates and can leave
     * the controller manufacturing empty replacement plans forever.  Update
     * demand metadata in place without journaling a geometry mutation. */
    if (!payload->progressiveMesh) {
	if (payload->resultKind != BOBOL_LOD_RESULT_FULL_DETAIL ||
	    payload->drawMode != demand.drawMode ||
	    activeCut != payload->activeCut || requestedCut >= 0 ||
	    demand.viewRevision.value() == 0 ||
	    demand.policyRevision.value() == 0)
	    return FALSE;

	const uint64_t viewRevision = demand.viewRevision.value();
	const uint64_t policyRevision = demand.policyRevision.value();
	if (payload->requestedCut == requestedCut &&
	    payload->requiredChunks == demand.requiredChunks &&
	    view_lod_float_bits_equal(payload->projectedPixelDiameter,
		demand.projectedPixelDiameter) &&
	    view_lod_float_bits_equal(payload->projectedPixelArea,
		demand.projectedPixelArea) &&
	    view_lod_float_bits_equal(payload->projectedPixelPerimeter,
		demand.projectedPixelPerimeter) &&
	    payload->projectedBoundsContained ==
		demand.projectedBoundsContained &&
	    view_lod_float_bits_equal(payload->targetPixelError,
		demand.targetPixelError) &&
	    payload->viewRevision == viewRevision &&
	    payload->policyRevision == policyRevision &&
	    payload->visualEmphasis == demand.visualEmphasis)
	    return TRUE;

	const bool allocationEpochChanged =
	    payload->viewRevision != viewRevision ||
	    payload->policyRevision != policyRevision;
	const bool wasSatisfied =
	    view_lod_cad_payload_is_satisfied(payload.get());
	const size_t priorBytes = payload->estimateBytes();

	if (payload->allocationViewRevision != viewRevision ||
	    payload->allocationPolicyRevision != policyRevision ||
	    payload->allocationDrawMode != demand.drawMode) {
	    payload->allocatedCut = -1;
	    payload->allocationDrawMode = BOBOL_LOD_DRAW_UNKNOWN;
	    payload->allocationViewRevision = 0;
	    payload->allocationPolicyRevision = 0;
	    payload->allocationPlanSerial = 0;
	}
	payload->requestedCut = requestedCut;
	payload->requiredChunks = demand.requiredChunks;
	/* Exact geometry contains the complete source mesh, so every spatial
	 * subset requested by this view is already present. */
	payload->presentedChunks = demand.requiredChunks;
	payload->projectedPixelDiameter = demand.projectedPixelDiameter;
	payload->projectedPixelArea = demand.projectedPixelArea;
	payload->projectedPixelPerimeter = demand.projectedPixelPerimeter;
	payload->projectedBoundsContained =
	    demand.projectedBoundsContained;
	payload->targetPixelError = demand.targetPixelError;
	payload->viewRevision = viewRevision;
	payload->policyRevision = policyRevision;
	payload->visualEmphasis = demand.visualEmphasis;
	(void)view_lod_update_projected_cut_counts(payload.get(), demand);

	const size_t currentBytes = payload->estimateBytes();
	if (currentBytes >= priorBytes)
	    this->cadDisplayMeshBytes = view_lod_saturating_add(
		this->cadDisplayMeshBytes, currentBytes - priorBytes);
	else
	    this->cadDisplayMeshBytes = view_lod_saturating_subtract(
		this->cadDisplayMeshBytes, priorBytes - currentBytes);

	const bool isSatisfied =
	    view_lod_cad_payload_is_satisfied(payload.get());
	if (wasSatisfied != isSatisfied) {
	    this->cadSatisfiedMeshPayloadCount = isSatisfied ?
		view_lod_saturating_add(
		    this->cadSatisfiedMeshPayloadCount, 1) :
		view_lod_saturating_subtract(
		    this->cadSatisfiedMeshPayloadCount, 1);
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
	}
	if (allocationEpochChanged)
	    this->invalidateCadAllocationCoverage("terminal-retarget-epoch");
	return TRUE;
    }

    /* A cold large-mesh preview is a valid CAD presentation, but it does not
     * acquire a progressive asset until the background hierarchy build
     * publishes one.  Camera input may legitimately revisit that preview in
     * the meantime.  It cannot be retargeted by cut; leave it unchanged and
     * let the submit action retain it while requesting the new view demand. */
    if (requestedCut < 0)
	return FALSE;
    const bool layeredPresentation = target &&
	!target->presentationLayers.empty();
    const bool normalPresentationMismatch = layeredPresentation &&
	!target->normalPresentationMatches(
	    demand.normalStyle, demand.normalCreaseAngle);
    /* Page geometry is canonicalized for one normal policy.  A cut-only
     * retarget may select a prefix of those immutable arrays, but it must not
     * relabel them as a different flat/smooth presentation.  The provider
     * prepares and atomically publishes the requested variant. */
    if (normalPresentationMismatch)
	return FALSE;
    const bool retainedPageSet = target &&
	target->requiredChunks == demand.requiredChunks;
    /* A lower prefix of the currently presented cumulative PoP generation
     * requires no new geometry or spatial pages.  This remains true when the
     * payload lacks a worker-authored page certificate: the existing Obol
     * part already draws the richer cut over this exact page set, and only
     * its instance cut changes.  Do not use this exception for an upward cut
     * or a new page set; both still require explicit prepared data below. */
    const bool retainedPresentationDowngrade = target && retainedPageSet &&
	target->presentedChunks == demand.requiredChunks &&
	activeCut >= 0 && activeCut < target->activeCut;
    /* The shared progressive asset may already contain a worker-built
     * generation whose result has not reached this view.  The immutable
     * prepared PartGeometry is the authoritative presentation snapshot; its
     * progressive channel frontier also preserves coordinate-only cuts
     * above the last population-bearing residentCut. */
    const auto preparedChannelCut = [target](bool wire) {
	if (!target || !target->progressiveMesh ||
	    !target->preparedCadGeometry)
	    return -1;
	if (wire) {
	    if (!target->preparedCadGeometry->wire)
		return -1;
	    const Obol::WireRep &prepared =
		*target->preparedCadGeometry->wire;
	    return prepared.isProgressive() ?
		static_cast<int>(prepared.progressiveResidentCut) :
		target->progressiveMesh->maximumCut();
	}
	if (!target->preparedCadGeometry->shaded)
	    return -1;
	const Obol::TriMesh &prepared =
	    *target->preparedCadGeometry->shaded;
	return prepared.isProgressive() ?
	    static_cast<int>(prepared.progressiveResidentCut) :
	    target->progressiveMesh->maximumCut();
    };
    /* The immutable progressive asset may be retained across a representation
     * switch.  Validate the channel demanded now, not the channel which last
     * published the payload. */
    const bool needsWire = target &&
	(demand.drawMode == BOBOL_LOD_DRAW_WIRE ||
	 demand.drawMode == BOBOL_LOD_DRAW_HIDDEN_LINE);
    const bool needsShaded = target &&
	(demand.drawMode == BOBOL_LOD_DRAW_SHADED ||
	 demand.drawMode == BOBOL_LOD_DRAW_SHADED_BOTS ||
	 demand.drawMode == BOBOL_LOD_DRAW_HIDDEN_LINE);
    int preparedDrawableCut = target ? target->residentCut : -1;
    if (target && target->preparedCadGeometry) {
	if (needsWire)
	    preparedDrawableCut = preparedChannelCut(true);
	if (needsShaded) {
	    const int shadedCut = preparedChannelCut(false);
	    preparedDrawableCut = needsWire ?
		std::min(preparedDrawableCut, shadedCut) : shadedCut;
	}
    }
    if (layeredPresentation) {
	preparedDrawableCut = target->progressiveMesh->maximumCut();
	for (const BObolLodPresentationLayer &layer :
		target->presentationLayers) {
	    if (!layer.geometry) {
		preparedDrawableCut = -1;
		break;
	    }
	    int layerCut = target->progressiveMesh->maximumCut();
	    if (needsWire) {
		if (!layer.geometry->wire) {
		    layerCut = -1;
		} else if (layer.geometry->wire->isProgressive()) {
		    layerCut = layer.geometry->wire->progressiveResidentCut;
		}
	    }
	    if (needsShaded) {
		int shadedCut = target->progressiveMesh->maximumCut();
		if (!layer.geometry->shaded)
		    shadedCut = -1;
		else if (layer.geometry->shaded->isProgressive())
		    shadedCut = layer.geometry->shaded->progressiveResidentCut;
		layerCut = needsWire ? std::min(layerCut, shadedCut) :
		    shadedCut;
	    }
	    preparedDrawableCut = std::min(preparedDrawableCut, layerCut);
	}
    }

    const bool preparedGenerationCurrent = target &&
	target->progressiveMesh &&
	target->preparedCadGeometry &&
	target->preparedCadGeometryRevision ==
	    target->progressiveMesh->revision();
    const bool demandActiveCutDrawable = target &&
	view_lod_progressive_can_draw(target->progressiveMesh,
	    demand.requiredChunks, activeCut);
    bool exactDemandPresentationAvailable = demand.requiredChunks.empty();
    if (!exactDemandPresentationAvailable && layeredPresentation) {
	std::vector<BObolLodPresentationLayer> selected;
	exactDemandPresentationAvailable = bobol_lod_select_prepared_layers(
	    target->presentationLayers, demand.requiredChunks,
	    target->progressiveMesh, demand.drawMode, activeCut, selected);
    } else if (!exactDemandPresentationAvailable) {
	exactDemandPresentationAvailable = preparedGenerationCurrent &&
	    demandActiveCutDrawable &&
	    bobol_lod_presentation_geometry_supports_cut(
		target->preparedCadGeometry, demand.drawMode, activeCut);
    }

    /* A representation-only retarget does not expose a new cut.  The CAD
     * assembly owns preparation of the newly selected renderer channel and may
     * already have cached it on the shared progressive generation even though
     * this occurrence's historical preparedCadGeometry handle names the prior
     * channel.  Require a prepared frontier only when the cut itself advances. */
    const bool layeredModeUnavailable =
	layeredPresentation && target->drawMode != demand.drawMode;
    const bool preparedCutUnavailable = activeCut != target->activeCut &&
	activeCut > preparedDrawableCut;
    const bool demandPresentationUnavailable =
	activeCut != target->activeCut &&
	!retainedPresentationDowngrade &&
	!exactDemandPresentationAvailable;
    if (layeredModeUnavailable || preparedCutUnavailable ||
	demandPresentationUnavailable) {
	const char *traceFilter = getenv("BOBOL_LOD_TRACE_OBJECT");
	const bool traceAll =
	    getenv("BOBOL_LOD_TRACE_PRESENTATION_REJECTION") != NULL;
	if (traceAll ||
	    (traceFilter && traceFilter[0] &&
	     (strstr(target->sourceName.getString(), traceFilter) ||
	      strstr(target->sourcePath.getString(), traceFilter))))
	    bu_log("BObol retained presentation rejected object=%s "
		   "active=%d target=%d requested=%d prepared=%d "
		   "resident=%d mesh_revision=%llu prepared_revision=%llu "
		   "layered_mode=%d page_set=%d generation=%d drawable=%d\n",
		   target->sourceName.getString(), target->activeCut, activeCut,
		   requestedCut, preparedDrawableCut, target->residentCut,
		   static_cast<unsigned long long>(
		       target->progressiveMesh->revision()),
		   static_cast<unsigned long long>(
		       target->preparedCadGeometryRevision),
		   layeredModeUnavailable ? 1 : 0,
		   exactDemandPresentationAvailable ? 1 : 0,
		   preparedGenerationCurrent ? 1 : 0,
		   demandActiveCutDrawable ? 1 : 0);
	return FALSE;
    }

    /* A bounded scene plan may revisit an already-admitted occurrence in
     * several quiet-frame windows.  Once every presentation and demand field
     * already names the same immutable state, do not remove/re-add aggregate
     * metrics, rebuild string-keyed satisfaction sets, or invalidate a valid
     * allocation certificate.  In particular, an unchanged retarget must not
     * clear a current memory-denial witness.  A newly drawable spatial page
     * set and a grown progressive generation deliberately bypass this fast
     * path so their population census can be adopted below. */
    const uint64_t progressiveRevision = target->progressiveMesh ?
	target->progressiveMesh->revision() : 0;
    const bool projectedPopulationCurrent =
	target->projectedCutCountsViewRevision == demand.viewRevision.value() &&
	target->projectedCutCountsPolicyRevision == demand.policyRevision.value() &&
	target->projectedCutCountsMeshRevision == progressiveRevision;
    if (target->activeCut == activeCut &&
	target->requestedCut == requestedCut &&
	target->drawMode == demand.drawMode &&
	target->requiredChunks == demand.requiredChunks &&
	target->presentedChunks == demand.requiredChunks &&
	view_lod_float_bits_equal(target->projectedPixelDiameter,
	    demand.projectedPixelDiameter) &&
	view_lod_float_bits_equal(target->projectedPixelArea,
	    demand.projectedPixelArea) &&
	view_lod_float_bits_equal(target->projectedPixelPerimeter,
	    demand.projectedPixelPerimeter) &&
	target->projectedBoundsContained == demand.projectedBoundsContained &&
	view_lod_float_bits_equal(target->targetPixelError,
	    demand.targetPixelError) &&
	target->viewRevision == demand.viewRevision.value() &&
	target->policyRevision == demand.policyRevision.value() &&
	target->visualEmphasis == demand.visualEmphasis &&
	projectedPopulationCurrent)
	return TRUE;

    /* A completed plan owns the view/policy/channel epoch.  Projected demand
     * and the selected cut are its bounded application data: the source action
     * refreshes those fields occurrence-by-occurrence while applying one
     * coherent plan, so treating them as population identity restarts the
     * allocator at every compact window. */
    const bool allocationEpochChanged =
	payload->drawMode != demand.drawMode ||
	payload->viewRevision != demand.viewRevision.value() ||
	payload->policyRevision != demand.policyRevision.value();
    /* A private-page set is renderer state even when its common PoP cut is
     * unchanged.  A visibility edit can replace an empty (culled) page set
     * with an already-resident visible set without producing a worker result.
     * Preserve that distinction from ordinary camera metadata so the retained
     * assembly receives an exact occurrence publication below. */
    const bool presentationPageSetChanged =
	payload->requiredChunks != demand.requiredChunks;
    /* A memory-denial witness owns only the unavailable suffix.  Applying a
     * certified same-or-coarser resident presentation for the identical
     * demand must not erase that witness and immediately retry the suffix. */
    const bool preserveMemoryDenial = payload->memoryLimited &&
	!allocationEpochChanged &&
	payload->requestedCut == requestedCut &&
	payload->requiredChunks == demand.requiredChunks &&
	activeCut < requestedCut;
    const uint64_t retainedResidentAdmissionRevision =
	preserveMemoryDenial ? payload->residentAdmissionRevision : 0;
    const SbBool retainedMemoryLimited =
	preserveMemoryDenial ? TRUE : FALSE;
    const bool activeAllocationCovered =
	this->cadPayloadCoveredByActiveAllocation(payload.get());
    const bool activeAllocationMismatch = activeAllocationCovered &&
	!view_lod_cad_payload_realizes_allocated_presentation(payload.get());

    /* A scene allocation is valid only for the exact demand epoch and
     * renderer channel it priced.  The controller installs a matching new
     * allocation before its bounded application pass; ordinary camera/policy
     * retargets invalidate an older decision without touching presentation. */
    if (payload->allocationViewRevision != demand.viewRevision.value() ||
	payload->allocationPolicyRevision != demand.policyRevision.value() ||
	payload->allocationDrawMode != demand.drawMode) {
	payload->allocatedCut = -1;
	payload->allocationDrawMode = BOBOL_LOD_DRAW_UNKNOWN;
	payload->allocationViewRevision = 0;
	payload->allocationPolicyRevision = 0;
	payload->allocationPlanSerial = 0;
    }
    const bool projectedPopulationChanged =
	view_lod_update_projected_cut_counts(payload.get(), demand);

    /*
     * A camera-only demand update often changes requestedCut/revisions
     * while deliberately retaining the current drawable prefix.  That is
     * metadata, not a presentation mutation: keep aggregate face/resident
     * metrics and the assembly occurrence journal untouched.  Publishing a
     * false geometry change here made every pose-only motion frame repack
     * hundreds of otherwise identical occurrences.
     */
    if (payload->activeCut == activeCut) {
	/* drawMode is render-cost currency, not only descriptive result
	 * provenance.  A progressive shaded/wire switch needs no provider result,
	 * so update the aggregate metrics in place even when the cut itself is
	 * unchanged. */
	if (payload->drawMode != demand.drawMode) {
	    const BObolLodCounts priorPresentationCounts = payload->counts;
	    this->removeCadPayloadMetrics(payload.get());
	    payload->drawMode = demand.drawMode;
	    payload->requestedCut = requestedCut;
	    payload->requiredChunks = demand.requiredChunks;
	    if (exactDemandPresentationAvailable)
		payload->presentedChunks = demand.requiredChunks;
	    payload->projectedPixelDiameter = demand.projectedPixelDiameter;
	    payload->projectedPixelArea = demand.projectedPixelArea;
	    payload->projectedPixelPerimeter = demand.projectedPixelPerimeter;
	    payload->projectedBoundsContained =
		demand.projectedBoundsContained;
	    payload->targetPixelError = demand.targetPixelError;
	    payload->residentAdmissionRevision =
		retainedResidentAdmissionRevision;
	    payload->memoryLimited = retainedMemoryLimited;
	    payload->viewRevision = demand.viewRevision.value();
	    payload->policyRevision = demand.policyRevision.value();
	    payload->visualEmphasis = demand.visualEmphasis;
	    payload->counts = exactDemandPresentationAvailable ?
		view_lod_cad_counts_at_cut(payload.get(), activeCut) :
		priorPresentationCounts;
	    this->addCadPayloadMetrics(payload.get());
	    this->invalidateCadAllocationCoverage("progressive-draw-mode");
	    this->noteCadOccurrenceChanged(
		payload->sourceBindingKey.getString(),
		payload->sourceInstanceKey, FALSE);
	    return TRUE;
	}
	const bool wasSatisfied =
	    view_lod_cad_payload_is_satisfied(payload.get());
	/* requestedCut contributes to the retained view demand even when the
	 * presented cut is unchanged.  Update that O(1) aggregate in place. */
	const bool populationChanged = projectedPopulationChanged ||
	    payload->requiredChunks != demand.requiredChunks;
	const BObolLodCounts priorPresentationCounts = payload->counts;
	if (populationChanged)
	    this->removeCadPayloadMetrics(payload.get());
	else {
	    this->removeCadResidentDemand(payload.get());
	    this->removeCadMemoryLimitedMetric(payload.get());
	}
	payload->requestedCut = requestedCut;
	payload->requiredChunks = demand.requiredChunks;
	if (exactDemandPresentationAvailable)
	    payload->presentedChunks = demand.requiredChunks;
	payload->projectedPixelDiameter = demand.projectedPixelDiameter;
	payload->projectedPixelArea = demand.projectedPixelArea;
	payload->projectedPixelPerimeter = demand.projectedPixelPerimeter;
	payload->projectedBoundsContained = demand.projectedBoundsContained;
	payload->targetPixelError = demand.targetPixelError;
	payload->residentAdmissionRevision =
	    retainedResidentAdmissionRevision;
	payload->memoryLimited = retainedMemoryLimited;
	payload->viewRevision = demand.viewRevision.value();
	payload->policyRevision = demand.policyRevision.value();
	payload->visualEmphasis = demand.visualEmphasis;
	if (populationChanged) {
	    payload->counts = exactDemandPresentationAvailable ?
		view_lod_cad_counts_at_cut(payload.get(), activeCut) :
		priorPresentationCounts;
	    this->addCadPayloadMetrics(payload.get());
	} else {
	    const bool isSatisfied =
		view_lod_cad_payload_is_satisfied(payload.get());
	    if (wasSatisfied != isSatisfied) {
		if (isSatisfied)
		    this->cadSatisfiedMeshPayloadCount =
			view_lod_saturating_add(
			    this->cadSatisfiedMeshPayloadCount, 1);
		else
		    this->cadSatisfiedMeshPayloadCount =
			view_lod_saturating_subtract(
			    this->cadSatisfiedMeshPayloadCount, 1);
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
	    this->addCadMemoryLimitedMetric(payload.get());
	    this->addCadResidentDemand(payload.get());
	}
	if (allocationEpochChanged)
	    this->invalidateCadAllocationCoverage("progressive-retarget-epoch");
	else if (activeAllocationCovered &&
	    this->cadPayloadCoveredByActiveAllocation(payload.get())) {
	    const bool mismatch =
		!view_lod_cad_payload_realizes_allocated_presentation(
		    payload.get());
	    if (activeAllocationMismatch != mismatch) {
		this->cadActiveAllocationMismatchCount = mismatch ?
		    view_lod_saturating_add(
			this->cadActiveAllocationMismatchCount, 1) :
		    view_lod_saturating_subtract(
			this->cadActiveAllocationMismatchCount, 1);
	    }
	}
	if (presentationPageSetChanged)
	    this->noteCadOccurrenceChanged(
		payload->sourceBindingKey.getString(),
		payload->sourceInstanceKey, FALSE);
	return TRUE;
    }

    this->removeCadPayloadMetrics(payload.get());
    const std::vector<uint32_t> priorPresentedChunks =
	payload->presentedChunks;
    payload->activeCut = activeCut;
    payload->drawMode = demand.drawMode;
    payload->requestedCut = requestedCut;
    payload->requiredChunks = demand.requiredChunks;
    payload->presentedChunks = exactDemandPresentationAvailable ?
	demand.requiredChunks : priorPresentedChunks;
    payload->projectedPixelDiameter = demand.projectedPixelDiameter;
    payload->projectedPixelArea = demand.projectedPixelArea;
    payload->projectedPixelPerimeter = demand.projectedPixelPerimeter;
    payload->projectedBoundsContained = demand.projectedBoundsContained;
    payload->targetPixelError = demand.targetPixelError;
    payload->residentAdmissionRevision = retainedResidentAdmissionRevision;
    payload->memoryLimited = retainedMemoryLimited;
    payload->viewRevision = demand.viewRevision.value();
    payload->policyRevision = demand.policyRevision.value();
    payload->visualEmphasis = demand.visualEmphasis;
    payload->counts = view_lod_cad_counts_at_cut(payload.get(), activeCut);
    for (BObolLodPresentationLayer &layer : payload->presentationLayers)
	layer.activeCut = activeCut;
    this->addCadPayloadMetrics(payload.get());
    if (activeAllocationCovered &&
	this->cadPayloadCoveredByActiveAllocation(payload.get())) {
	const bool mismatch =
	    !view_lod_cad_payload_realizes_allocated_presentation(payload.get());
	if (activeAllocationMismatch != mismatch) {
	    this->cadActiveAllocationMismatchCount = mismatch ?
		view_lod_saturating_add(
		    this->cadActiveAllocationMismatchCount, 1) :
		view_lod_saturating_subtract(
		    this->cadActiveAllocationMismatchCount, 1);
	}
    }
    this->noteCadOccurrenceChanged(
	payload->sourceBindingKey.getString(), payload->sourceInstanceKey,
	allocationEpochChanged ||
	    !this->cadPayloadCoveredByActiveAllocation(payload.get()));
    return TRUE;
}

SbBool
BObolViewLodState::refreshCadPayloadPresentation(
    const BObolViewLodState::CadPayload *payload)
{
    if (!payload || payload->ownerState != this ||
	payload->sourceBindingKey.getLength() == 0)
	return FALSE;

    this->noteCadOccurrenceChanged(
	payload->sourceBindingKey.getString(), payload->sourceInstanceKey,
	FALSE);
    return TRUE;
}

SbBool
BObolViewLodState::retargetCadProxyPayload(
    const BObolViewLodState::CadPayload *target,
    const BObolLodRequest &demand,
    const BObolLodCounts &presentationCounts)
{
    if (!target || target->ownerState != this ||
	target->resultKind != BOBOL_LOD_RESULT_PROXY ||
	target->proxy.kind != BOBOL_LOD_PROXY_OBB ||
	!target->proxy.isValid() || demand.viewRevision.value() == 0 ||
	demand.policyRevision.value() == 0 ||
	target->databaseRevision != demand.databaseRevision.value() ||
	target->sourceRevision != demand.sourceRevision.value() ||
	target->sourceContentHash != demand.sourceContentHash)
	return FALSE;

    CadPayloadPtr payload;
    const auto source = this->cadSourceBindings.find(
	target->sourceBindingKey.getString());
    if (source != this->cadSourceBindings.end()) {
	const auto occurrence = source->second.find(
	    view_lod_cad_occurrence_key(target->sourceInstanceKey));
	if (occurrence != source->second.end() &&
	    occurrence->second.get() == target)
	    payload = occurrence->second;
    }
    if (!payload)
	return FALSE;

    const uint64_t viewRevision = demand.viewRevision.value();
    const uint64_t policyRevision = demand.policyRevision.value();
    if (payload->drawMode == demand.drawMode &&
	payload->requestedCut == demand.requestedCut &&
	payload->requiredChunks == demand.requiredChunks &&
	view_lod_float_bits_equal(payload->projectedPixelDiameter,
	    demand.projectedPixelDiameter) &&
	view_lod_float_bits_equal(payload->projectedPixelArea,
	    demand.projectedPixelArea) &&
	view_lod_float_bits_equal(payload->projectedPixelPerimeter,
	    demand.projectedPixelPerimeter) &&
	payload->projectedBoundsContained == demand.projectedBoundsContained &&
	view_lod_float_bits_equal(payload->targetPixelError,
	    demand.targetPixelError) &&
	payload->viewRevision == viewRevision &&
	payload->policyRevision == policyRevision &&
	payload->visualEmphasis == demand.visualEmphasis &&
	payload->counts.faceCount == presentationCounts.faceCount &&
	payload->counts.pointCount == presentationCounts.pointCount &&
	payload->counts.originalPointCount ==
	    presentationCounts.originalPointCount &&
	payload->counts.normalCount == presentationCounts.normalCount &&
	payload->counts.lineCount == presentationCounts.lineCount &&
	payload->counts.byteCount == presentationCounts.byteCount)
	return TRUE;

    const bool allocationEpochChanged =
	payload->drawMode != demand.drawMode ||
	payload->viewRevision != viewRevision ||
	payload->policyRevision != policyRevision;
    this->removeCadPayloadMetrics(payload.get());
    payload->drawMode = demand.drawMode;
    payload->requestedCut = demand.requestedCut;
    payload->requiredChunks = demand.requiredChunks;
    payload->presentedChunks.clear();
    payload->projectedPixelDiameter = demand.projectedPixelDiameter;
    payload->projectedPixelArea = demand.projectedPixelArea;
    payload->projectedPixelPerimeter = demand.projectedPixelPerimeter;
    payload->projectedBoundsContained = demand.projectedBoundsContained;
    payload->targetPixelError = demand.targetPixelError;
    payload->viewRevision = viewRevision;
    payload->policyRevision = policyRevision;
    payload->visualEmphasis = demand.visualEmphasis;
    payload->counts = presentationCounts;
    if (payload->allocationViewRevision != viewRevision ||
	payload->allocationPolicyRevision != policyRevision ||
	payload->allocationDrawMode != demand.drawMode) {
	payload->allocatedCut = -1;
	payload->allocationDrawMode = BOBOL_LOD_DRAW_UNKNOWN;
	payload->allocationViewRevision = 0;
	payload->allocationPolicyRevision = 0;
	payload->allocationPlanSerial = 0;
    }
    this->addCadPayloadMetrics(payload.get());
    if (allocationEpochChanged)
	this->invalidateCadAllocationCoverage("terminal-proxy-retarget-epoch");
    return TRUE;
}

SbBool
BObolViewLodState::setCadAllocatedCut(
    const BObolViewLodState::CadPayload *target,
    int allocatedCut,
    uint64_t viewRevision,
    uint64_t policyRevision,
    int drawMode)
{
    if (!target || !target->progressiveMesh ||
	!target->progressiveMesh->isValid() || allocatedCut < 0 ||
	allocatedCut < target->progressiveMesh->minimumCut() ||
	allocatedCut > target->progressiveMesh->maximumCut() ||
	viewRevision == 0 || policyRevision == 0)
	return FALSE;

    if (target->ownerState != this)
	return FALSE;

    CadPayload *payload = const_cast<CadPayload *>(target);
    payload->allocatedCut = allocatedCut;
    payload->allocationDrawMode = drawMode;
    payload->allocationViewRevision = viewRevision;
    payload->allocationPolicyRevision = policyRevision;
    payload->allocationPlanSerial = 0;
    this->invalidateCadAllocationCoverage("direct-allocation-publication");
    return TRUE;
}

int
BObolViewLodState::currentCadAllocatedCut(
    const BObolViewLodState::CadPayload *payload,
    uint64_t viewRevision, uint64_t policyRevision, int drawMode) const
{
    if (!payload || payload->ownerState != this ||
	payload->allocatedCut < 0 ||
	(payload->allocationPlanSerial != 0 &&
	 payload->allocationPlanSerial != this->activeCadAllocationPlan()) ||
	payload->allocationViewRevision != viewRevision ||
	payload->allocationPolicyRevision != policyRevision ||
	payload->allocationDrawMode != drawMode)
	return -1;
    return payload->allocatedCut;
}

uint64_t
BObolViewLodState::beginCadAllocationPlan(void)
{
    bobol_identity_advance(this->cadNextAllocationPlanSerial);
    this->cadStagedAllocationMismatchCount = 0;
    return this->cadNextAllocationPlanSerial;
}

SbBool
BObolViewLodState::stageCadAllocatedCut(
    const BObolViewLodState::CadPayload *target,
    int allocatedCut,
    uint64_t viewRevision,
    uint64_t policyRevision,
    int drawMode,
    uint64_t planSerial)
{
    if (!target || target->ownerState != this || !target->progressiveMesh ||
	!target->progressiveMesh->isValid() || allocatedCut < 0 ||
	allocatedCut < target->progressiveMesh->minimumCut() ||
	allocatedCut > target->progressiveMesh->maximumCut() ||
	viewRevision == 0 || policyRevision == 0 || planSerial == 0 ||
	planSerial != this->cadNextAllocationPlanSerial)
	return FALSE;

    CadPayload *payload = const_cast<CadPayload *>(target);
    if (payload->allocationPlanSerial == planSerial &&
	!view_lod_cad_payload_realizes_allocated_presentation(payload))
	this->cadStagedAllocationMismatchCount =
	    view_lod_saturating_subtract(
		this->cadStagedAllocationMismatchCount, 1);
    payload->allocatedCut = allocatedCut;
    payload->allocationDrawMode = drawMode;
    payload->allocationViewRevision = viewRevision;
    payload->allocationPolicyRevision = policyRevision;
    payload->allocationPlanSerial = planSerial;
    if (!view_lod_cad_payload_realizes_allocated_presentation(payload))
	this->cadStagedAllocationMismatchCount = view_lod_saturating_add(
	    this->cadStagedAllocationMismatchCount, 1);
    return TRUE;
}

SbBool
BObolViewLodState::commitCadAllocationPlan(
    uint64_t planSerial, uint64_t cadRevision,
    uint64_t residentDemandRevision, uint64_t viewRevision,
    uint64_t policyRevision,
    size_t fixedCadPresentationCost)
{
    if (!planSerial || planSerial != this->cadNextAllocationPlanSerial ||
	cadRevision != this->cadBindingsRevision ||
	residentDemandRevision != this->cadResidentDemandRevision ||
	!viewRevision || !policyRevision)
	return FALSE;
    this->cadActiveAllocationPlanSerial = planSerial;
    this->cadCertifiedAllocationPopulationRevision =
	this->cadAllocationPopulationRevision;
    this->cadCertifiedAllocationViewRevision = viewRevision;
    this->cadCertifiedAllocationPolicyRevision = policyRevision;
    this->cadCertifiedFixedPresentationCost = fixedCadPresentationCost;
    this->cadActiveAllocationMismatchCount =
	this->cadStagedAllocationMismatchCount;
    return TRUE;
}

SbBool
BObolViewLodState::isCadAllocationPlanCurrent(uint64_t planSerial) const
{
    return planSerial != 0 &&
	planSerial == this->cadNextAllocationPlanSerial ? TRUE : FALSE;
}

uint64_t
BObolViewLodState::activeCadAllocationPlan(void) const
{
    return this->cadActiveAllocationPlanSerial;
}

SbBool
BObolViewLodState::cadAllocationPlanCoversCurrentPopulation(
    uint64_t planSerial, uint64_t viewRevision,
    uint64_t policyRevision, size_t fixedCadPresentationCost) const
{
    return planSerial && viewRevision && policyRevision &&
	planSerial == this->cadActiveAllocationPlanSerial &&
	planSerial == this->cadNextAllocationPlanSerial &&
	this->cadCertifiedAllocationPopulationRevision ==
	    this->cadAllocationPopulationRevision &&
	this->cadCertifiedAllocationViewRevision == viewRevision &&
	this->cadCertifiedAllocationPolicyRevision == policyRevision &&
	this->cadCertifiedFixedPresentationCost == fixedCadPresentationCost ?
	TRUE : FALSE;
}

SbBool
BObolViewLodState::cadAllocationPlanCutsApplied(
    uint64_t planSerial, uint64_t viewRevision,
    uint64_t policyRevision, size_t fixedCadPresentationCost) const
{
    const bool coverageCurrent = this->cadAllocationPlanCoversCurrentPopulation(
	planSerial, viewRevision, policyRevision,
	fixedCadPresentationCost);
    const bool cutsApplied = coverageCurrent &&
	!this->cadActiveAllocationMismatchCount;
    if (!cutsApplied && getenv("BOBOL_LOD_TRACE_ALLOCATION_MISMATCH")) {
	constexpr size_t maximumTracedPayloads = 32;
	static std::atomic<unsigned int> traceCount(0);
	constexpr unsigned int maximumTraceCalls = 128;
	if (traceCount.fetch_add(1) < maximumTraceCalls) {
	    bu_log("BObol LoD allocation mismatch plan=%llu active=%llu "
		   "next=%llu coverage=%d mismatches=%zu population=%llu/%llu "
		   "view=%llu/%llu policy=%llu/%llu fixed=%zu/%zu\n",
		   static_cast<unsigned long long>(planSerial),
		   static_cast<unsigned long long>(
		       this->cadActiveAllocationPlanSerial),
		   static_cast<unsigned long long>(
		       this->cadNextAllocationPlanSerial),
		   coverageCurrent ? 1 : 0,
		   this->cadActiveAllocationMismatchCount,
		   static_cast<unsigned long long>(
		       this->cadCertifiedAllocationPopulationRevision),
		   static_cast<unsigned long long>(
		       this->cadAllocationPopulationRevision),
		   static_cast<unsigned long long>(
		       this->cadCertifiedAllocationViewRevision),
		   static_cast<unsigned long long>(viewRevision),
		   static_cast<unsigned long long>(
		       this->cadCertifiedAllocationPolicyRevision),
		   static_cast<unsigned long long>(policyRevision),
		   this->cadCertifiedFixedPresentationCost,
		   fixedCadPresentationCost);
	    size_t tracedPayloads = 0;
	    for (const auto &source : this->cadSourceBindings) {
		for (const auto &occurrence : source.second) {
		    const CadPayload *payload = occurrence.second.get();
		    if (!payload ||
			payload->allocationPlanSerial != planSerial ||
			view_lod_cad_payload_realizes_allocated_presentation(
			    payload))
			continue;
		    bu_log("BObol LoD allocation payload source=%s occurrence=%s "
			   "active=%d allocated=%d requested=%d chunks=%zu/%zu "
			   "prepared=%d layers=%zu drawable=%d "
			   "prepared_revision=%llu mesh_revision=%llu "
			   "draw=%d/%d view=%llu/%llu policy=%llu/%llu\n",
			   payload->sourceName.getString(),
			   payload->sourceInstanceKey.getString(),
			   payload->activeCut, payload->allocatedCut,
			   payload->requestedCut,
			   payload->presentedChunks.size(),
			   payload->requiredChunks.size(),
			   payload->preparedCadGeometry ? 1 : 0,
			   payload->presentationLayers.size(),
			   view_lod_cad_payload_has_drawable_presentation_at(
			       payload, payload->allocatedCut) ? 1 : 0,
			   static_cast<unsigned long long>(
			       payload->preparedCadGeometryRevision),
			   static_cast<unsigned long long>(
			       payload->progressiveMesh ?
				   payload->progressiveMesh->revision() : 0),
			   payload->drawMode, payload->allocationDrawMode,
			   static_cast<unsigned long long>(payload->viewRevision),
			   static_cast<unsigned long long>(
			       payload->allocationViewRevision),
			   static_cast<unsigned long long>(payload->policyRevision),
			   static_cast<unsigned long long>(
			       payload->allocationPolicyRevision));
		    if (++tracedPayloads >= maximumTracedPayloads)
			break;
		}
		if (tracedPayloads >= maximumTracedPayloads)
		    break;
	    }
	}
    }
    return cutsApplied ? TRUE : FALSE;
}

size_t
BObolViewLodState::cadAllocationMismatchCount(void) const
{
    return this->cadActiveAllocationMismatchCount;
}

SbBool
BObolViewLodState::cadAllocatedPresentationApplied(
    const BObolViewLodState::CadPayload *payload,
    uint64_t viewRevision, uint64_t policyRevision, int drawMode) const
{
    if (!payload || payload->ownerState != this ||
	!this->cadPayloadCoveredByActiveAllocation(payload) ||
	payload->allocationViewRevision != viewRevision ||
	payload->allocationPolicyRevision != policyRevision ||
	payload->allocationDrawMode != drawMode)
	return FALSE;
    return view_lod_cad_payload_realizes_allocated_presentation(payload) ?
	TRUE : FALSE;
}

SbBool
BObolViewLodState::setCadPayloadActive(
    const BObolViewLodState::CadPayload *target, SbBool active)
{
    if (!target || target->ownerState != this ||
	target->sourceBindingKey.getLength() == 0 ||
	target->sourceInstanceKey.getLength() == 0)
	return FALSE;

    const auto source = this->cadSourceBindings.find(
	target->sourceBindingKey.getString());
    if (source == this->cadSourceBindings.end())
	return FALSE;
    const auto occurrence = source->second.find(
	target->sourceInstanceKey.getString());
    if (occurrence == source->second.end() ||
	occurrence->second.get() != target ||
	target->presentationActive == active)
	return FALSE;

    CadPayload *payload = occurrence->second.get();
    if (active) {
	this->cadDisplayMeshBytes = view_lod_saturating_subtract(
	    this->cadDisplayMeshBytes, payload->estimateBytes());
	payload->presentationActive = TRUE;
	this->addCadPayloadMetrics(payload);
    } else {
	this->removeCadPayloadMetrics(payload);
	payload->presentationActive = FALSE;
	this->cadDisplayMeshBytes = view_lod_saturating_add(
	    this->cadDisplayMeshBytes, payload->estimateBytes());
    }
    this->noteCadOccurrenceChanged(
	payload->sourceBindingKey.getString(), payload->sourceInstanceKey);
    return TRUE;
}

SbBool
BObolViewLodState::removeCadPayload(
    const BObolViewLodState::CadPayload *target)
{
    if (!target)
	return FALSE;
    SbBool removed = FALSE;
    CadPayloadPtr removedPayload;
    const std::string sourceKey = target->sourceBindingKey.getString();
    const std::string occurrenceKey =
	view_lod_cad_occurrence_key(target->sourceInstanceKey);
    auto source = this->cadSourceBindings.find(sourceKey);
    if (source != this->cadSourceBindings.end()) {
	auto occurrence = source->second.find(occurrenceKey);
	if (occurrence != source->second.end() &&
	    occurrence->second.get() == target) {
	    removedPayload = occurrence->second;
	    if (target->sourceEntryIndex != UINT32_MAX) {
		auto indexedSource = this->cadSourceEntryBindings.find(
		    target->sourceRoutingId);
		const size_t entryIndex = static_cast<size_t>(
		    target->sourceEntryIndex);
		if (indexedSource != this->cadSourceEntryBindings.end() &&
		    entryIndex < indexedSource->second.size() &&
		    indexedSource->second[entryIndex] == target)
		    indexedSource->second[entryIndex] = NULL;
	    }
	    if (occurrence->second->presentationActive)
		this->removeCadPayloadMetrics(occurrence->second.get());
	    else
		this->cadDisplayMeshBytes = view_lod_saturating_subtract(
		    this->cadDisplayMeshBytes,
		    occurrence->second->estimateBytes());
	    source->second.erase(occurrence);
	    if (source->second.empty()) {
		this->cadSourceBindings.erase(source);
		this->cadSourceEntryBindings.erase(
		    removedPayload->sourceRoutingId);
	    }
	    removed = TRUE;
	}
    }

    const CadPayload *removedTarget = removedPayload ?
	removedPayload.get() : target;
    if (removedTarget->sourceInstanceKey.getLength() == 0) {
	for (auto binding = this->cadBindings.begin();
	     binding != this->cadBindings.end();) {
	    if (binding->second && binding->second.get() == removedTarget)
		binding = this->cadBindings.erase(binding);
	    else
		++binding;
	}
    }
    if (removed) {
	if (removedTarget->sourceInstanceKey.getLength() > 0)
	    this->noteCadOccurrenceChanged(
		sourceKey, removedTarget->sourceInstanceKey);
	else {
	    this->noteResidentMeshesChanged("source-wide-remove");
	    this->clearCadPresentations();
	}
    }
    return removed;
}

SbBool
BObolViewLodState::removeMeshPayload(
    const BObolViewLodState::MeshPayload *target)
{
    if (!target)
	return FALSE;
    SbBool removed = FALSE;
    for (auto binding = this->meshBindings.begin();
	 binding != this->meshBindings.end();) {
	if (binding->second && binding->second.get() == target) {
	    binding = this->meshBindings.erase(binding);
	    removed = TRUE;
	} else {
	    ++binding;
	}
    }
    return removed;
}


// Local Variables:
// tab-width: 8
// mode: C++
// c-basic-offset: 4
// indent-tabs-mode: t
// c-file-style: "stroustrup"
// End:
// ex: shiftwidth=4 tabstop=8
