/*       L O D _ S E R V I C E _ R E S I D E N T . C P P
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 */

#include "common.h"
#include "lod_service_private.h"

static void
lod_resident_mesh_bytes_replace(std::atomic<size_t> &total,
    size_t priorBytes, size_t currentBytes)
{
    size_t observed = total.load(std::memory_order_relaxed);
    while (true) {
	size_t next = observed;
	if (priorBytes > next)
	    next = 0;
	else
	    next -= priorBytes;
	if (currentBytes > std::numeric_limits<size_t>::max() - next)
	    next = std::numeric_limits<size_t>::max();
	else
	    next += currentBytes;
	if (total.compare_exchange_weak(observed, next,
		std::memory_order_relaxed, std::memory_order_relaxed))
	    return;
    }
}

static size_t
lod_resident_asset_stable_bytes(size_t total, size_t backing)
{
    return backing >= total ? 0 : total - backing;
}

static void
lod_resident_mesh_accounting_replace(BObolLodServicePrivate *service,
    size_t priorBytes, size_t currentBytes,
    size_t priorBackingBytes, size_t currentBackingBytes)
{
    if (!service)
	return;
    lod_resident_mesh_bytes_replace(
	service->residentMeshBytes, priorBytes, currentBytes);
    lod_resident_mesh_bytes_replace(
	service->residentMeshBackingBytes,
	priorBackingBytes, currentBackingBytes);
    lod_resident_mesh_bytes_replace(
	service->residentMeshStableBytes,
	lod_resident_asset_stable_bytes(priorBytes, priorBackingBytes),
	lod_resident_asset_stable_bytes(currentBytes, currentBackingBytes));
}

void
lod_resident_mesh_revision_advance(std::atomic<uint64_t> &revision)
{
    (void)bobol_atomic_identity_advance(revision);
}

bool
lod_resident_consumer_snapshot_current(
    const BObolResidentMeshConsumerDemand &consumer)
{
    return consumer.revision != 0 &&
	consumer.snapshotRevision == consumer.revision;
}

static void
lod_resident_demand_epoch_advance(BObolLodServicePrivate *p)
{
    if (!p)
	return;
    bobol_identity_advance(p->residentMeshDemandEpoch);
}

static void
lod_discard_resident_compaction_results_unlocked(
    BObolLodServicePrivate *p, uint64_t consumerId)
{
    if (!p || !consumerId)
	return;
    const auto found = p->residentMeshCompactionResults.find(consumerId);
    if (found == p->residentMeshCompactionResults.end())
	return;
    const size_t count = found->second.size();
    p->residentMeshCompactionResultCount =
	count >= p->residentMeshCompactionResultCount ?
	0 : p->residentMeshCompactionResultCount - count;
    p->residentMeshCompactionResults.erase(found);
}

size_t
lod_resident_stable_bytes(const BObolLodServicePrivate *p)
{
    if (!p)
	return 0;
    return p->residentMeshStableBytes.load(std::memory_order_relaxed);
}

static size_t
lod_resident_cut_stable_bytes(
    const BObolResidentMeshAsset &resident,
    const struct BObolMeshLodHierarchyInfo &hierarchy,
    int cut)
{
    if (!resident.lod || cut < hierarchy.min_cut ||
	cut > hierarchy.max_cut ||
	cut >= BOBOL_MESH_LOD_CUT_COUNT_MAX)
	return SIZE_MAX;

    const size_t cacheBytes =
	bobol_mesh_lod_resident_bytes(resident.lod);
    const size_t prefixBytes =
	bobol_mesh_lod_resident_prefix_bytes(resident.lod);
    size_t bytes = prefixBytes >= cacheBytes ?
	0 : cacheBytes - prefixBytes;
    const size_t points = hierarchy.cuts[cut].point_count;
    const size_t faces = hierarchy.cuts[cut].face_count;
    const auto addScaled = [&bytes](size_t count, size_t stride) {
	if (bytes == SIZE_MAX || (count && stride > SIZE_MAX / count)) {
	    bytes = SIZE_MAX;
	    return;
	}
	const size_t amount = count * stride;
	bytes = amount > SIZE_MAX - bytes ? SIZE_MAX : bytes + amount;
    };

    if (hierarchy.has_normals) {
	/* Authored corner normals may split every triangle corner into a
	 * distinct renderer vertex.  Count the larger of the source prefix
	 * and that worst-case split, then one 32-bit index per corner. */
	const size_t corners =
	    faces > SIZE_MAX / 3 ? SIZE_MAX : faces * 3;
	const size_t rendererVertices = std::max(points, corners);
	addScaled(rendererVertices, sizeof(SbVec3f) * 2);
	addScaled(corners, sizeof(uint32_t));
    } else {
	addScaled(points, sizeof(SbVec3f));
	addScaled(faces, sizeof(uint32_t) * 3);
    }
    return bytes;
}

class BObolResidentMeshGrowthReservation {
public:
    explicit BObolResidentMeshGrowthReservation(
	BObolLodServicePrivate *service) : p(service)
    {
    }

    ~BObolResidentMeshGrowthReservation()
    {
	release();
    }

    int admit(const BObolResidentMeshAsset &resident,
	const struct BObolMeshLodHierarchyInfo &hierarchy,
	int desiredCut, int publishedCut, size_t priorStableBytes,
	SbBool &limited,
	const std::vector<uint32_t> *requiredChunks = NULL)
    {
	limited = FALSE;
	if (!p || desiredCut < hierarchy.min_cut)
	    return desiredCut;
	desiredCut = std::min(desiredCut, hierarchy.max_cut);
	if (publishedCut >= desiredCut) {
	    /* This is still an admission decision.  A transient working-set cap
	     * can deliberately present a poorer cut from an already-richer
	     * immutable resident mesh.  Its terminal result must carry the current
	     * capacity epoch, or the owner cannot distinguish a durable denial from
	     * an unstamped result and will resubmit the identical no-load task on
	     * every pump. */
	    decisionRevision = p->residentMeshAdmissionRevision.load(
		std::memory_order_relaxed);
	    return desiredCut;
	}

	const int floorCut = publishedCut >= hierarchy.min_cut ?
	    publishedCut : hierarchy.min_cut;
	int admittedCut = floorCut;
	const auto estimateAtCut = [&](int cut) -> size_t {
	    if (!requiredChunks || requiredChunks->empty() ||
		!hierarchy.chunks)
		return lod_resident_cut_stable_bytes(resident, hierarchy, cut);
	    size_t estimate = 0;
	    for (uint32_t chunk : *requiredChunks) {
		if (chunk >= hierarchy.chunk_count)
		    return SIZE_MAX;
		const uint64_t chunkBytes =
		    hierarchy.chunks[chunk].cuts[cut].resident_bytes;
		const size_t value = chunkBytes > SIZE_MAX ? SIZE_MAX :
		    static_cast<size_t>(chunkBytes);
		estimate = value > SIZE_MAX - estimate ? SIZE_MAX :
		    estimate + value;
	    }
	    return estimate;
	};
	size_t admittedEstimate =
	    publishedCut >= hierarchy.min_cut ?
		priorStableBytes :
		estimateAtCut(floorCut);

	/* Realization owns resident.mutex here.  Admission accounting has its own
	 * leaf lock so a worker never waits for the outer service lock in the
	 * inverse of the documented service -> resident order. */
	std::lock_guard<std::mutex> lock(p->residentMeshAdmissionMutex);
	decisionRevision =
	    p->residentMeshAdmissionRevision.load(
		std::memory_order_relaxed);
	const size_t stableBytes = lod_resident_stable_bytes(p);
	const size_t occupied =
	    p->residentMeshGrowthReservationBytes >
		    SIZE_MAX - stableBytes ?
		SIZE_MAX :
		stableBytes + p->residentMeshGrowthReservationBytes;
	const size_t limit = p->maxResidentMeshBytes;
	for (int cut = floorCut + 1;
	    cut <= desiredCut; ++cut) {
	    const size_t estimate = estimateAtCut(cut);
	    const size_t growth = estimate > priorStableBytes ?
		estimate - priorStableBytes : 0;
	    const SbBool fits =
		limit == SIZE_MAX ||
		(occupied <= limit && growth <= limit - occupied);
	    if (!fits)
		break;
	    admittedCut = cut;
	    admittedEstimate = estimate;
	}

	/* A first useful mesh is a visual correctness floor.  Reserve it even
	 * when all visible minima collectively exceed the soft target; optional
	 * suffixes observe that overage and are denied. */
	const size_t growth = admittedEstimate > priorStableBytes ?
	    admittedEstimate - priorStableBytes : 0;
	p->residentMeshGrowthReservationBytes =
	    growth > SIZE_MAX - p->residentMeshGrowthReservationBytes ?
		SIZE_MAX :
		p->residentMeshGrowthReservationBytes + growth;
	bytes = growth;
	limited = admittedCut < desiredCut ? TRUE : FALSE;
	return admittedCut;
    }

    uint64_t revision(void) const
    {
	return decisionRevision;
    }

    void release(void)
    {
	if (!p || !bytes)
	    return;
	{
	    std::lock_guard<std::mutex> lock(
		p->residentMeshAdmissionMutex);
	    p->residentMeshGrowthReservationBytes =
		bytes >= p->residentMeshGrowthReservationBytes ?
		    0 : p->residentMeshGrowthReservationBytes - bytes;
	    bytes = 0;
	}
	p->workerCv.notify_all();
    }

private:
    BObolLodServicePrivate *p = NULL;
    size_t bytes = 0;
    uint64_t decisionRevision = 0;
};

static size_t
lod_resident_asset_bytes(const BObolResidentMeshAsset &resident)
{
    const size_t meshBytes =
	resident.mesh ? resident.mesh->estimateBytes() : 0;
    const size_t backingBytes =
	bobol_mesh_lod_resident_bytes(resident.lod);
    size_t bytes = backingBytes > SIZE_MAX - meshBytes ?
	SIZE_MAX : meshBytes + backingBytes;
    std::unordered_set<const Obol::PartGeometry *> countedGeometry;
    for (const BObolLodPresentationLayer &layer :
	 resident.limitedSpatialLayers) {
	if (!layer.geometry ||
	    !countedGeometry.emplace(layer.geometry.get()).second)
	    continue;
	const size_t geometryBytes =
	    bobol_database_part_geometry_estimate_bytes(*layer.geometry);
	bytes = geometryBytes > SIZE_MAX - bytes ?
	    SIZE_MAX : bytes + geometryBytes;
    }
    return bytes;
}


static SbBool
lod_compaction_working_set_available(
    const BObolLodServicePrivate *p,
    size_t estimate)
{
    if (!p || p->maxActiveWorkingSetBytes == SIZE_MAX || !estimate)
	return TRUE;
    if (!p->activeWorkingSetBytes)
	return TRUE;
    if (p->activeWorkingSetBytes >= p->maxActiveWorkingSetBytes)
	return FALSE;
    return estimate <=
	p->maxActiveWorkingSetBytes - p->activeWorkingSetBytes ? TRUE : FALSE;
}

SbBool
lod_take_resident_compaction_unlocked(
    BObolLodServicePrivate *p,
    BObolResidentMeshCompactionWork &work)
{
    if (!p || p->residentMeshCompactionWork.empty())
	return FALSE;

    BObolResidentMeshCompactionWork &candidate =
	p->residentMeshCompactionWork.front();
    candidate.estimatedWorkingSetBytes =
	candidate.resident ?
	    candidate.resident->publishedBytes.load(
		std::memory_order_relaxed) : 0;
    if (!lod_compaction_working_set_available(
	    p, candidate.estimatedWorkingSetBytes))
	return FALSE;

    candidate.consumers.clear();
    for (const auto &consumer : p->residentMeshConsumerDemands) {
	if (!lod_resident_consumer_snapshot_current(consumer.second))
	    continue;
	if (consumer.second.assets.find(candidate.assetKey) !=
	    consumer.second.assets.end())
	    candidate.consumers.push_back(consumer.first);
    }
    const size_t occupied =
	p->residentMeshCompactionResultCount +
	p->residentMeshCompactionResultReservations;
    const size_t reservations = candidate.consumers.size();
    if (reservations > p->maxQueuedResults - std::min(
	    p->maxQueuedResults, occupied) &&
	occupied != 0)
	return FALSE;

    const auto target = p->residentMeshCompactionTargets.find(
	candidate.assetKey);
    if (target == p->residentMeshCompactionTargets.end() ||
	target->second.demandEpoch != p->residentMeshDemandEpoch) {
	p->residentMeshCompactionQueuedAssets.erase(candidate.assetKey);
	if (target != p->residentMeshCompactionTargets.end())
	    p->residentMeshCompactionTargets.erase(target);
	p->residentMeshCompactionWork.pop_front();
	return FALSE;
    }
    candidate.target = target->second;

    work = std::move(candidate);
    p->residentMeshCompactionWork.pop_front();
    p->residentMeshCompactionResultReservations =
	reservations > SIZE_MAX -
	    p->residentMeshCompactionResultReservations ?
	SIZE_MAX :
	p->residentMeshCompactionResultReservations + reservations;
    p->residentMeshCompactionsInFlight++;
    p->executingTasks++;
    p->activeWorkingSetBytes =
	work.estimatedWorkingSetBytes > SIZE_MAX -
	    p->activeWorkingSetBytes ?
	SIZE_MAX :
	p->activeWorkingSetBytes + work.estimatedWorkingSetBytes;
    p->peakWorkingSetBytes = std::max(
	p->peakWorkingSetBytes, p->activeWorkingSetBytes);
    p->peakExecutingTasks = std::max(
	p->peakExecutingTasks, p->executingTasks);
    return TRUE;
}

BObolLodResidentCompaction
lod_execute_resident_compaction(
    BObolLodServicePrivate *p,
    const BObolResidentMeshCompactionWork &work)
{
    BObolLodResidentCompaction result;
    if (!p || !work.resident || !work.target.revision)
	return result;

    const std::shared_ptr<BObolResidentMeshAsset> &resident = work.resident;
    const auto targetIsCurrent = [&]() {
	const auto found =
	    p->residentMeshCompactionTargets.find(work.assetKey);
	return found != p->residentMeshCompactionTargets.end() &&
	    found->second.demandEpoch == p->residentMeshDemandEpoch &&
	    found->second.revision == work.target.revision &&
	    found->second.useRevision == work.target.useRevision &&
	    found->second.cut == work.target.cut &&
	    found->second.channelMask == work.target.channelMask &&
	    found->second.chunkCuts == work.target.chunkCuts &&
	    found->second.evict == work.target.evict;
    };

    if (work.target.evict) {
	/* Commit removal under the documented service->asset lock order.  A
	 * provider increments useRevision while holding the service lock, so it
	 * is impossible for an old eviction to win after renewed use. */
	std::unique_lock<std::mutex> serviceLock(p->mutex);
	if (!targetIsCurrent() ||
	    resident->useRevision.load(std::memory_order_relaxed) !=
		work.target.useRevision)
	    return result;
	for (const auto &consumer : p->residentMeshConsumerDemands) {
	    if (!lod_resident_consumer_snapshot_current(consumer.second))
		continue;
	    if (consumer.second.assets.find(work.assetKey) !=
		    consumer.second.assets.end())
		return result;
	}
	const auto found = p->residentMeshes.find(work.assetKey);
	if (found == p->residentMeshes.end() || found->second != resident)
	    return result;
	std::unique_lock<std::mutex> residentLock(
	    resident->mutex, std::try_to_lock);
	if (!residentLock.owns_lock() || !resident->lod || !resident->mesh)
	    return result;
	const size_t priorBytes =
	    resident->publishedBytes.load(std::memory_order_relaxed);
	const size_t priorBackingBytes =
	    resident->publishedBackingPrefixBytes.load(
		std::memory_order_relaxed);
	p->residentMeshes.erase(found);
	if (resident->orderIndex < p->residentMeshOrder.size()) {
	    auto &ordered = p->residentMeshOrder[resident->orderIndex];
	    if (ordered.first == work.assetKey && ordered.second == resident)
		ordered.second.reset();
	}
	p->residentMeshEvictions++;
	serviceLock.unlock();

	result.priorBytes = priorBytes;
	result.residentBytes = 0;
	resident->publishedBytes.store(0, std::memory_order_relaxed);
	resident->publishedBackingPrefixBytes.store(
	    0, std::memory_order_relaxed);
	resident->publishedMinimumCut.store(-1, std::memory_order_relaxed);
	resident->publishedResidentCut.store(-1, std::memory_order_relaxed);
	resident->mesh.reset();
	if (resident->lod)
	    bobol_mesh_lod_destroy(resident->lod);
	resident->lod = NULL;
	lod_resident_mesh_accounting_replace(
	    p, priorBytes, 0, priorBackingBytes, 0);
	lod_resident_mesh_revision_advance(p->residentMeshRevision);
	if (priorBytes > priorBackingBytes)
	    lod_resident_mesh_revision_advance(
		p->residentMeshAdmissionRevision);
	return result;
    }

    BObolLodProgressiveMeshPtr mesh;
    BObolLodProgressiveMeshTrimPtr preparedTrim;
    struct BObolMeshLodHierarchyInfo hierarchy =
	BOBOL_MESH_LOD_HIERARCHY_INFO_INIT;
    int preparedTargetCut = -1;
    SbBool preparedWorkingSetChanged = FALSE;
    {
	/* Retain an immutable source generation while constructing the shorter
	 * candidate.  No shared mesh state changes in this phase. */
	std::lock_guard<std::mutex> residentLock(resident->mutex);
	if (!resident->lod || !resident->mesh)
	    return result;
	mesh = resident->mesh;
	const int currentCut = mesh->residentCut();
	const int minimumCut = mesh->minimumCut();
	const int maximumCut = mesh->maximumCut();
	if (currentCut < 0 || minimumCut < 0 ||
	    maximumCut < minimumCut)
	    return result;
	if (!work.target.chunkCuts.empty()) {
	    std::vector<BObolLodChunkCut> residentChunkCuts;
	    mesh->residentChunkCuts(residentChunkCuts);
	    preparedWorkingSetChanged =
		residentChunkCuts != work.target.chunkCuts ? TRUE : FALSE;
	    for (const BObolLodChunkCut &chunk : work.target.chunkCuts)
		preparedTargetCut = std::max(preparedTargetCut, chunk.cut);
	} else {
	    preparedTargetCut = std::min(currentCut,
		std::max(minimumCut, std::min(maximumCut,
		    work.target.cut < 0 ? minimumCut : work.target.cut)));
	    preparedWorkingSetChanged =
		preparedTargetCut < currentCut ? TRUE : FALSE;
	}
	if (preparedWorkingSetChanged) {
	    if (!bobol_mesh_lod_hierarchy_info_get(
		    resident->lod, &hierarchy))
		return result;
	}
    }
    if (preparedWorkingSetChanged) {
	preparedTrim = work.target.chunkCuts.empty() ?
	    mesh->prepareTrim(preparedTargetCut) :
	    mesh->prepareTrim(work.target.chunkCuts);
	if (!preparedTrim)
	    return result;
    }

    /* Publish only after revalidating the exact target and provider-use
     * epoch.  Holding the short service lock through commit makes the check
     * and immutable-generation swap atomic with respect to new requests;
     * the expensive prefix copy above occurs without either service lock. */
    std::unique_lock<std::mutex> serviceLock(p->mutex);
    if (!targetIsCurrent() ||
	resident->useRevision.load(std::memory_order_relaxed) !=
	    work.target.useRevision)
	return result;
    const auto indexed = p->residentMeshes.find(work.assetKey);
    if (indexed == p->residentMeshes.end() || indexed->second != resident)
	return result;
    std::unique_lock<std::mutex> residentLock(
	resident->mutex, std::try_to_lock);
    if (!residentLock.owns_lock() || !resident->lod ||
	resident->mesh != mesh)
	return result;
    const int currentCut = mesh->residentCut();
    const int minimumCut = mesh->minimumCut();
    const int maximumCut = mesh->maximumCut();
    if (currentCut < 0 || minimumCut < 0 ||
	maximumCut < minimumCut)
	return result;
    int targetCut = -1;
    if (!work.target.chunkCuts.empty()) {
	for (const BObolLodChunkCut &chunk : work.target.chunkCuts)
	    targetCut = std::max(targetCut, chunk.cut);
    } else {
	targetCut = std::min(currentCut,
	    std::max(minimumCut, std::min(maximumCut,
		work.target.cut < 0 ? minimumCut : work.target.cut)));
    }
    if (targetCut != preparedTargetCut)
	return result;
    const size_t priorBytes =
	resident->publishedBytes.load(std::memory_order_relaxed);
    const size_t priorBackingBytes =
	resident->publishedBackingPrefixBytes.load(
	    std::memory_order_relaxed);

    if (targetCut >= currentCut && !preparedTrim) {
	/* Stable demand already matches the immutable prefix.  Release only the
	 * reloadable cache-reader duplicate after the same revision guard. */
	if (!bobol_mesh_lod_resident_prefix_bytes(resident->lod))
	    return result;
	serviceLock.unlock();
	result.priorBytes = priorBytes;
	bobol_mesh_lod_memshrink(resident->lod);
	result.residentBytes = lod_resident_asset_bytes(*resident);
	resident->publishedBytes.store(
	    result.residentBytes, std::memory_order_relaxed);
	resident->publishedBackingPrefixBytes.store(
	    0, std::memory_order_relaxed);
	if (result.residentBytes != priorBytes)
	    lod_resident_mesh_revision_advance(p->residentMeshRevision);
	lod_resident_mesh_accounting_replace(
	    p, priorBytes, result.residentBytes, priorBackingBytes, 0);
	return result;
    }

    if (!preparedTrim || !mesh->commitTrim(preparedTrim) ||
	mesh->residentCut() != targetCut)
	return BObolLodResidentCompaction();
    resident->publishedMinimumCut.store(
	hierarchy.min_cut, std::memory_order_relaxed);
    resident->publishedResidentCut.store(
	targetCut, std::memory_order_relaxed);
    serviceLock.unlock();

    result.assetKey = work.assetKey.c_str();
    result.progressiveMesh = mesh;
    result.residentCut = targetCut;
    result.channelMask = work.target.channelMask & 3u;
    /* The replacement immutable generation is self-contained.  Release the
     * duplicate cache-reader prefix before publishing its byte accounting. */
    bobol_mesh_lod_memshrink(resident->lod);
    result.residentBytes = lod_resident_asset_bytes(*resident);
    resident->publishedBytes.store(
	result.residentBytes, std::memory_order_relaxed);
    resident->publishedBackingPrefixBytes.store(
	0, std::memory_order_relaxed);
    lod_resident_mesh_accounting_replace(
	p, priorBytes, result.residentBytes, priorBackingBytes, 0);
    lod_resident_mesh_revision_advance(p->residentMeshRevision);
    const size_t priorStableBytes =
	lod_resident_asset_stable_bytes(priorBytes, priorBackingBytes);
    if (result.residentBytes < priorStableBytes)
	lod_resident_mesh_revision_advance(p->residentMeshAdmissionRevision);
    residentLock.unlock();

    if (result.channelMask) {
	const int drawMode = result.channelMask == 3u ?
	    BOBOL_LOD_DRAW_HIDDEN_LINE :
	    (result.channelMask & 1u ?
		BOBOL_LOD_DRAW_WIRE : BOBOL_LOD_DRAW_SHADED);
	if (work.target.chunkCuts.empty()) {
	    result.preparedCadGeometry = mesh->prepareCadGeometry(
		drawMode, &result.preparedCadGeometryRevision);
	}
	/*
	 * Spatial presentation layers are immutable view products, not resident
	 * hierarchy storage.  Rebuilding them here would require choosing one
	 * normal policy for every view sharing this asset, and historically let a
	 * quiet compaction replace smooth or flat shading with authored shading.
	 * The owner keeps any still-drawable layer set across the trim.  Its normal
	 * request prepares a replacement on a worker only when the cut, visible
	 * pages, or presentation policy actually changes.
	 */
    }
    if (getenv("BOBOL_LOD_TRACE_COMPACTION")) {
	std::vector<BObolLodChunkCut> retained;
	mesh->residentChunkCuts(retained);
	SbBool demandedWorkingSetDrawable = TRUE;
	for (const BObolLodChunkCut &chunk : work.target.chunkCuts) {
	    const std::vector<uint32_t> oneChunk = {chunk.chunkId};
	    if (!mesh->canDrawChunksAtCut(oneChunk, chunk.cut))
		demandedWorkingSetDrawable = FALSE;
	}
	size_t preparedFaces = 0;
	if (result.preparedCadGeometry &&
	    result.preparedCadGeometry->shaded) {
	    for (const Obol::ProgressiveTriangleCluster &cluster :
		    result.preparedCadGeometry->shaded->progressiveClusters)
		for (const Obol::ProgressiveTriangleClusterRange &range :
			cluster.ranges)
		    if (range.activationCut <= preparedTargetCut)
			preparedFaces += range.indexCount / 3;
	}
	for (const BObolLodPresentationLayer &layer :
		result.presentationLayers)
	    if (layer.geometry && layer.geometry->shaded)
		preparedFaces += layer.geometry->shaded->indexCountAtCut(
		    static_cast<uint8_t>(std::max(0, layer.activeCut))) / 3;
	bu_log("BObol resident compaction publish asset=%s cut=%d "
	       "target_chunks=%zu retained_chunks=%zu drawable=%d "
	       "revision=%llu prepared_revision=%llu prepared_faces=%zu\n",
	       work.assetKey.c_str(), targetCut, work.target.chunkCuts.size(),
	       retained.size(),
	       work.target.chunkCuts.empty() ? 0 :
		   (demandedWorkingSetDrawable ? 1 : 0),
	       static_cast<unsigned long long>(mesh->revision()),
	       static_cast<unsigned long long>(
		   result.preparedCadGeometryRevision),
	       preparedFaces);
    }
    return result;
}

void
lod_finish_resident_compaction(
    BObolLodServicePrivate *p,
    const BObolResidentMeshCompactionWork &work,
    BObolLodResidentCompaction &&result)
{
    SbBool notifyResultReady = FALSE;
    const bool completed = result.assetKey.getLength() > 0 &&
	result.progressiveMesh && result.residentCut >= 0;
    const bool reclaimedStorage =
	result.priorBytes > result.residentBytes;
    {
	std::lock_guard<std::mutex> lock(p->mutex);
	if (p->residentMeshCompactionsInFlight > 0)
	    p->residentMeshCompactionsInFlight--;
	if (p->executingTasks > 0)
	    p->executingTasks--;
	p->activeWorkingSetBytes =
	    work.estimatedWorkingSetBytes >= p->activeWorkingSetBytes ?
	    0 : p->activeWorkingSetBytes -
		work.estimatedWorkingSetBytes;
	p->residentMeshCompactionResultReservations =
	    work.consumers.size() >=
		p->residentMeshCompactionResultReservations ?
	    0 : p->residentMeshCompactionResultReservations -
		work.consumers.size();
	/* A newer complete demand snapshot may replace this target while the
	 * worker is constructing its immutable candidate.  Do not let the old
	 * completion erase that newer obligation; keep the per-asset queue token
	 * and immediately requeue one work item for the latest target. */
	const auto currentTarget =
	    p->residentMeshCompactionTargets.find(work.assetKey);
	const bool superseded =
	    currentTarget != p->residentMeshCompactionTargets.end() &&
	    currentTarget->second.revision != work.target.revision;
	const auto currentResident = p->residentMeshes.find(work.assetKey);
	if (superseded && !p->stopping &&
	    currentResident != p->residentMeshes.end() &&
	    currentResident->second == work.resident) {
	    BObolResidentMeshCompactionWork successor;
	    successor.assetKey = work.assetKey;
	    successor.resident = work.resident;
	    p->residentMeshCompactionWork.push_back(std::move(successor));
	} else {
	    p->residentMeshCompactionQueuedAssets.erase(work.assetKey);
	    if (currentTarget == p->residentMeshCompactionTargets.end() ||
		currentTarget->second.revision == work.target.revision)
		p->residentMeshCompactionTargets.erase(work.assetKey);
	}

	if ((completed || reclaimedStorage) && !p->stopping)
	    p->residentMeshCompactions++;
	if (completed && !p->stopping) {
	    const size_t resultCountBefore =
		p->residentMeshCompactionResultCount;
	for (uint64_t consumerId : work.consumers) {
		const auto consumer =
		    p->residentMeshConsumerDemands.find(consumerId);
		if (consumer == p->residentMeshConsumerDemands.end())
		    continue;
		if (!lod_resident_consumer_snapshot_current(
			consumer->second))
		    continue;
		const auto demand =
		    consumer->second.assets.find(work.assetKey);
		if (demand == consumer->second.assets.end())
		    continue;
		const SbBool demandDrawable =
		    !demand->second.chunkIds.empty() && result.progressiveMesh ?
		    result.progressiveMesh->canDrawChunksAtCut(
			demand->second.chunkIds, demand->second.cut) :
		    (demand->second.cut <= result.residentCut ? TRUE : FALSE);
		if (!demandDrawable)
		    continue;
		BObolLodResidentCompaction consumerResult = result;
		consumerResult.consumerDemandRevision =
		    consumer->second.revision;
		p->residentMeshCompactionResults[consumerId].push_back(
		    std::move(consumerResult));
		p->residentMeshCompactionResultCount++;
	    }
	    notifyResultReady =
		resultCountBefore == 0 &&
		p->residentMeshCompactionResultCount > 0 ? TRUE : FALSE;
	}
    }
    p->workerCv.notify_all();
    /* An obsolete asset has no current consumer and therefore produces no
     * presentation result, but freeing its stable bytes advances the
     * admission epoch.  Notify subscribers so memory-limited current assets
     * can consume that capacity edge; otherwise a quiet view can terminate
     * with ample reclaimed headroom and no event capable of starting its
     * sparse retry pass. */
    if (reclaimedStorage)
	notifyResultReady = TRUE;
    if (notifyResultReady)
	lod_notify_result_ready(p);
}


static size_t
lod_refinement_growth_budget(size_t current, size_t initial,
			     double growth)
{
    if (!current)
	return initial;
    if (!std::isfinite(growth) || growth <= 1.0)
	growth = 1.0;
    const long double grown =
	static_cast<long double>(current) * static_cast<long double>(growth);
    const size_t growthBudget =
	grown >= static_cast<long double>(
	    std::numeric_limits<size_t>::max()) ?
	std::numeric_limits<size_t>::max() :
	static_cast<size_t>(std::ceil(grown));
    return std::max(initial, growthBudget);
}

static BObolLodCounts
lod_progressive_delivery_counts(
    const struct BObolMeshLodHierarchyInfo &hierarchy,
    const std::vector<uint32_t> *requiredChunks, int cut)
{
    BObolLodCounts counts;
    if (cut < hierarchy.min_cut || cut > hierarchy.max_cut)
	return counts;

    if (!hierarchy.chunks || !requiredChunks || requiredChunks->empty()) {
	counts.faceCount = hierarchy.cuts[cut].face_count;
	counts.pointCount = hierarchy.cuts[cut].point_count;
    } else {
	for (uint32_t chunk : *requiredChunks) {
	    if (chunk >= hierarchy.chunk_count) {
		counts.clear();
		return counts;
	    }
	    const BObolMeshLodChunkCutInfo &population =
		hierarchy.chunks[chunk].cuts[cut];
	    counts.faceCount = population.face_count >
		    UINT64_MAX - counts.faceCount ?
		UINT64_MAX : counts.faceCount + population.face_count;
	    counts.pointCount = population.point_count >
		    UINT64_MAX - counts.pointCount ?
		UINT64_MAX : counts.pointCount + population.point_count;
	}
    }
    counts.originalPointCount = counts.pointCount;
    /* Preserve the existing delivery-price convention.  Renderer admission
     * accounts for any later corner-normal expansion from exact prepared
     * geometry; this estimate only bounds one progressive worker step. */
    counts.normalCount = hierarchy.has_normals ? counts.pointCount : 0;
    return counts;
}

/* Select one bounded presentation step toward the producer-resolved
 * screen-error target.  This helper only prevents a first box->mesh
 * replacement from allocating and uploading an arbitrarily large cumulative
 * prefix; it does not mutate asynchronous request identity. */
static int
lod_progressive_delivery_cut(
    const struct BObolMeshLodHierarchyInfo &hierarchy,
    int requestedCut, int currentCut, int drawMode,
    const BObolMeshLodProvider &provider,
    const std::vector<uint32_t> *requiredChunks)
{
    int target = std::max(hierarchy.min_cut,
	std::min(hierarchy.max_cut, requestedCut));
    if (provider.useDeliveryCutLimit &&
	provider.deliveryCutLimit >= hierarchy.min_cut)
	target = std::min(target, provider.deliveryCutLimit);
    if (!provider.progressiveDelivery || provider.useForcedCut ||
	provider.resetExisting || currentCut >= target)
	return target;

    const BObolLodCounts currentCounts = lod_progressive_delivery_counts(
	hierarchy, requiredChunks, currentCut);
    const size_t currentCost = bobol_lod_render_cost_units(
	currentCounts, drawMode, 1);
    const size_t costBudget = lod_refinement_growth_budget(currentCost,
	provider.initialRefinementCostBudget,
	provider.refinementGrowthFactor);

    int selected = hierarchy.min_cut;
    bool selectedPopulatedCut = false;
    for (int cut = hierarchy.min_cut; cut <= target; ++cut) {
	const BObolLodCounts counts = lod_progressive_delivery_counts(
	    hierarchy, requiredChunks, cut);
	const bool populated = counts.faceCount && counts.pointCount;
	if (!populated) {
	    if (!selectedPopulatedCut)
		selected = cut;
	    continue;
	}
	if (bobol_lod_render_cost_units(counts, drawMode, 1) >
	    costBudget) {
	    /* A page set's first drawable population is indivisible.  The scene
	     * reservation estimates rather than opens every cold hierarchy on the
	     * owner thread; when that estimate is low, publish the smallest useful
	     * prefix and let the next measured frame correct the allowance.
	     * Returning the preceding empty cut turns a valid hierarchy into a
	     * terminal provider failure. */
	    if (!selectedPopulatedCut)
		selected = cut;
	    break;
	}
	selected = cut;
	selectedPopulatedCut = true;
    }

    /*
     * Return the richest population that fits the provider's render-cost
     * growth allowance.  Nominal cut adjacency is deliberately irrelevant:
     * one cut may add no arrays while the next adds millions.  The budget is
     * the bounded work contract, not "+1 cut".
     */
    if (currentCut >= hierarchy.min_cut && selected <= currentCut)
	selected = std::min(target, currentCut + 1);
    return std::min(selected, target);
}

struct BObolColdMeshPreviewContext {
    BObolLodService *service = NULL;
    BObolLodServicePrivate *serviceState = NULL;
    uint64_t generation = 0;
    BObolLodRequest request;
    BObolLodCacheKey assetKey;
    BObolLodProgressiveMeshPtr progressiveMesh;
    /* The submit action partitions one scene-wide first-pass allowance
     * between tasks.  A cold cache callback runs before the ordinary result
     * path, so it must carry that same per-task share explicitly rather than
     * treating a hierarchy minimum as a free preview. */
    size_t renderCostAllowance = 0;
    std::vector<BObolLodPresentationLayer> presentationLayers;
    size_t presentationRenderCost = 0;
    size_t publishedPageCount = 0;
    BObolViewEpoch publishedViewRevision;
    BObolPolicyEpoch publishedPolicyRevision;
    SbString publishedOccurrenceKey;
    uint32_t publishedSourceEntryIndex = UINT32_MAX;
    SbBool spatialLeafProducer = FALSE;
    SbBool spatialCoverageAdmitted = FALSE;
    std::atomic<bool> cancelled {false};
    std::shared_ptr<BObolLodProducerProgressRecord> progress;
};

static void
lod_cold_preview_refresh_demand(BObolColdMeshPreviewContext *context)
{
    if (!context || !context->serviceState)
	return;
    const SbString key = lod_request_active_key(context->request);
    /* Cache callbacks run while the producer owns resident.mutex.  A demand
     * refresh is opportunistic, so never wait for the outer service lock in
     * the inverse direction.  The next page callback (or final result
     * normalization) observes any update missed by this probe. */
    std::unique_lock<std::mutex> lock(
	context->serviceState->mutex, std::try_to_lock);
    if (!lock.owns_lock())
	return;
    const BObolSharedProducer *producer = lod_shared_producer_unlocked(
	context->serviceState, key);
    if (producer) {
	const auto lease = producer->leases.find(context->generation);
	if (lease != producer->leases.end())
	    context->request = lease->second.demand;
	return;
    }
    const auto found = context->serviceState->latestActiveRequests.find(
	key.getString());
    if (found != context->serviceState->latestActiveRequests.end())
	context->request = found->second;
}

static SbBool
lod_cold_preview_demand_unpublished(
    const BObolColdMeshPreviewContext *context)
{
    if (!context)
	return FALSE;
    return context->publishedViewRevision != context->request.viewRevision ||
	context->publishedPolicyRevision != context->request.policyRevision ||
	context->publishedOccurrenceKey != context->request.occurrenceKey ||
	context->publishedSourceEntryIndex != context->request.sourceEntryIndex ?
	    TRUE : FALSE;
}

static void
lod_cold_preview_note_published(BObolColdMeshPreviewContext *context)
{
    if (!context)
	return;
    context->publishedViewRevision = context->request.viewRevision;
    context->publishedPolicyRevision = context->request.policyRevision;
    context->publishedOccurrenceKey = context->request.occurrenceKey;
    context->publishedSourceEntryIndex = context->request.sourceEntryIndex;
}

/* Page callbacks are synchronous on the cold producer worker.  Publishing
 * every completed page would copy an ever-growing descriptor vector and
 * wake the owner thread O(page_count) times.  Preserve immediate first-page
 * feedback, then amortize later publication into bounded waves. */
static constexpr size_t lod_cold_spatial_publication_page_batch = 8;

static void
lod_counts_accumulate(BObolLodCounts &total,
    const BObolLodCounts &addition)
{
    const auto add = [](uint64_t left, uint64_t right) {
	return right > UINT64_MAX - left ? UINT64_MAX : left + right;
    };
    total.faceCount = add(total.faceCount, addition.faceCount);
    total.pointCount = add(total.pointCount, addition.pointCount);
    total.originalPointCount = add(total.originalPointCount,
	addition.originalPointCount);
    total.normalCount = add(total.normalCount, addition.normalCount);
    total.lineCount = add(total.lineCount, addition.lineCount);
    total.byteCount = add(total.byteCount, addition.byteCount);
}

static void
lod_use_limited_spatial_layers(BObolLodResult &result,
    const std::vector<BObolLodPresentationLayer> &layers)
{
    result.presentationLayers = layers;
    result.preparedCadGeometry.reset();
    result.preparedCadGeometryRevision = 0;
    result.counts.clear();
    for (const BObolLodPresentationLayer &layer : result.presentationLayers) {
	result.geometry.activeCut = std::max(
	    result.geometry.activeCut, layer.activeCut);
	result.residentCut = std::max(result.residentCut, layer.activeCut);
	if (layer.geometry)
	    lod_counts_accumulate(result.counts,
		bobol_cad_geometry_counts(*layer.geometry));
    }
}

static int
lod_cold_mesh_preview_cancelled(void *callbackData)
{
    auto *context = static_cast<BObolColdMeshPreviewContext *>(callbackData);
    if (!context || !context->serviceState || !context->generation)
	return 1;
    if (context->cancelled.load(std::memory_order_relaxed))
	return 1;
    /* This callback also runs below resident.mutex.  Missing one cancellation
     * observation is safe and bounded by the producer's next callback; a
     * blocking service-lock acquisition here can instead stop both the
     * producer and its owner-thread progress pump. */
    std::unique_lock<std::mutex> lock(
	context->serviceState->mutex, std::try_to_lock);
    if (lock.owns_lock() && (context->serviceState->stopping ||
	lod_producer_cancelled_unlocked(context->serviceState,
	    context->generation, context->request)))
	context->cancelled.store(true, std::memory_order_relaxed);
    return context->cancelled.load(std::memory_order_relaxed);
}

static void
lod_cold_mesh_progress(int stage, uint64_t completedUnits,
	uint64_t totalUnits, void *callbackData)
{
    BObolColdMeshPreviewContext *context =
	static_cast<BObolColdMeshPreviewContext *>(callbackData);
    if (context && context->progress)
	context->progress->publish(stage, completedUnits, totalUnits);
}

static size_t
lod_cold_preview_render_cost(
    const struct BObolMeshLodHierarchyInfo &hierarchy, int cut,
    int drawMode)
{
    if (cut < hierarchy.min_cut || cut > hierarchy.max_cut ||
	cut < 0 || static_cast<uint32_t>(cut) >= hierarchy.cut_count)
	return SIZE_MAX;

    BObolLodCounts counts;
    counts.faceCount = hierarchy.cuts[cut].face_count;
    counts.pointCount = hierarchy.cuts[cut].point_count;
    counts.normalCount = hierarchy.has_normals ? counts.pointCount : 0;
    return bobol_lod_render_cost_units(counts, drawMode, 1);
}

static void
lod_publish_cold_coverage_preview(
    unsigned long long cacheKey, const struct BObolMeshLodData *data,
    const struct BObolMeshLodHierarchyInfo *hierarchy,
    BObolColdMeshPreviewContext *context)
{
    if (!context || !context->service || !context->generation || !data ||
	!hierarchy || data->faces || data->face_count || !data->points ||
	!data->point_count)
	return;
    const SbBox3f bounds = context->request.bounds.isEmpty() ?
	SbBox3f(SbVec3f(static_cast<float>(data->bmin[X]),
		static_cast<float>(data->bmin[Y]),
		static_cast<float>(data->bmin[Z])),
	    SbVec3f(static_cast<float>(data->bmax[X]),
		static_cast<float>(data->bmax[Y]),
		static_cast<float>(data->bmax[Z]))) : context->request.bounds;
    const int coverageDrawMode = context->spatialLeafProducer ?
	BOBOL_LOD_DRAW_WIRE : context->request.drawMode;
    BObolLodCoveragePreviewBuild preview;
    if (!bobol_lod_build_coverage_preview(*data, bounds, coverageDrawMode,
	    context->renderCostAllowance, preview))
        return;
    std::shared_ptr<const Obol::PartGeometry> geometry =
	bobol_cad_build_geometry(std::move(preview.geometry),
	    "cold coverage preview");
    if (!geometry)
	return;
    const BObolLodCounts coverageCounts = preview.counts;
    const size_t coverageCost = preview.renderCost;

    BObolLodResult result;
    result.request = context->request;
    result.cacheKey = bobol_lod_cache_key(context->request);
    result.geometry.kind = BOBOL_LOD_GEOMETRY_MESH_LOD_CACHE;
    result.geometry.providerId = context->request.providerId;
    result.geometry.providerVersion = context->request.providerVersion;
    result.geometry.cacheKey = context->assetKey;
    result.geometry.providerToken = cacheKey;
    result.geometry.activeCut = -1;
    result.resultKind = BOBOL_LOD_RESULT_MESH;
    result.qualityTier = context->request.qualityTier;
    result.providerStatus = BOBOL_LOD_PROVIDER_READY;
    result.bounds = bounds;
    result.counts = coverageCounts;
    result.preparedCadGeometry = geometry;
    /* This preview has no mutable progressive generation.  Nonzero revision
     * identifies an immutable direct PartGeometry handoff without suggesting
     * that it is a PoP resident-cut revision. */
    result.preparedCadGeometryRevision = 1;
    BObolLodPresentationLayer coverageLayer;
    coverageLayer.layerKey = "coverage";
    coverageLayer.geometry = geometry;
    coverageLayer.geometryRevision = 1;
    coverageLayer.coverage = TRUE;
    /* Keep the direct prepared handle for legacy/noncompact consumers, but
     * always carry the semantic layer marker as well.  Without it, ordinary
     * cold previews are indistinguishable from genuine source triangles in
     * convergence diagnostics. */
    result.presentationLayers.push_back(coverageLayer);
    if (context->spatialLeafProducer) {
	context->presentationLayers.clear();
	context->presentationLayers.push_back(coverageLayer);
	context->presentationRenderCost = coverageCost;
	context->publishedPageCount = 0;
	context->spatialCoverageAdmitted = TRUE;
    }
    result.terminal = FALSE;
    std::string diagnostic("cold temporary coverage preview: ");
    if (preview.pointFallback) {
	diagnostic += "points";
    } else {
	diagnostic += std::to_string(preview.cellAxis);
	diagnostic += "^3 voxels";
    }
    result.diagnostic = diagnostic.c_str();
    result.canonicalizePayload();
    if (!result.payloadIsConsistent())
	return;
    const SbBool published = context->service->tryPublishIntermediateResult(
	context->generation, std::move(result));
    if (published)
	lod_cold_preview_note_published(context);
    if (getenv("BOBOL_DRAW_TIMING_VERBOSE"))
	bu_log("[obol-timing] cold coverage preview: source_points=%zu "
	       "representation=%s grid=%zu cost=%zu allowance=%zu "
	       "published=%d\n", data->point_count,
	       preview.pointFallback ? "points" : "voxels",
	       preview.cellAxis, coverageCost, context->renderCostAllowance,
	       published ? 1 : 0);
}

static void
lod_publish_cold_spatial_layers(
    BObolColdMeshPreviewContext *context, unsigned long long cacheKey,
    int activeCut, const char *diagnostic)
{
    if (!context || !context->service || !cacheKey || activeCut < 0 ||
	context->presentationLayers.empty())
	return;

    BObolLodResult result;
    result.request = context->request;
    result.cacheKey = bobol_lod_cache_key(context->request);
    result.geometry.kind = BOBOL_LOD_GEOMETRY_MESH_LOD_CACHE;
    result.geometry.providerId = context->request.providerId;
    result.geometry.providerVersion = context->request.providerVersion;
    result.geometry.cacheKey = context->assetKey;
    result.geometry.providerToken = cacheKey;
    result.geometry.activeCut = activeCut;
    result.resultKind = BOBOL_LOD_RESULT_MESH;
    result.qualityTier = context->request.qualityTier;
    result.providerStatus = BOBOL_LOD_PROVIDER_READY;
    result.bounds = context->request.bounds;
    for (const BObolLodPresentationLayer &publishedLayer :
	 context->presentationLayers)
	lod_counts_accumulate(result.counts,
	    bobol_cad_geometry_counts(*publishedLayer.geometry));
    result.presentationLayers = context->presentationLayers;
    result.terminal = FALSE;
    result.diagnostic = diagnostic ? diagnostic :
	"cold validated spatial pages; cache generation continues";
    result.canonicalizePayload();
    if (!result.payloadIsConsistent())
	return;

    if (!context->service->tryPublishIntermediateResult(
	    context->generation, std::move(result)))
	return;
    context->publishedPageCount = context->presentationLayers.size() -
	(context->presentationLayers.front().coverage ? 1u : 0u);
    lod_cold_preview_note_published(context);
}

static int
lod_cold_spatial_latest_cut(const BObolColdMeshPreviewContext *context)
{
    if (!context)
	return -1;
    for (auto layer = context->presentationLayers.rbegin();
	 layer != context->presentationLayers.rend(); ++layer)
	if (!layer->coverage && layer->activeCut >= 0)
	    return layer->activeCut;
    return -1;
}

static void
lod_publish_cold_spatial_page_impl(
    unsigned long long cacheKey,
    const struct BObolMeshLodSpatialPage *page, void *callbackData)
{
    BObolColdMeshPreviewContext *context =
	static_cast<BObolColdMeshPreviewContext *>(callbackData);
    if (!context || !context->service || !context->generation || !page ||
	!cacheKey || !context->spatialLeafProducer ||
	!context->spatialCoverageAdmitted ||
	lod_cold_mesh_preview_cancelled(context) ||
	page->cut < page->hierarchy.min_cut ||
	page->cut > page->hierarchy.max_cut || !page->data.faces ||
	!page->data.points_orig || !page->data.face_count ||
	!page->data.point_orig_count)
	return;

    lod_cold_preview_refresh_demand(context);
    const SbBool demandPublicationPending =
	lod_cold_preview_demand_unpublished(context);

    const size_t remainingAllowance =
	context->presentationRenderCost >= context->renderCostAllowance ? 0 :
	context->renderCostAllowance - context->presentationRenderCost;
    int selectedCut = -1;
    size_t selectedCost = SIZE_MAX;
    for (int cut = page->cut; cut >= page->hierarchy.min_cut; --cut) {
	const size_t candidateCost = lod_cold_preview_render_cost(
	    page->hierarchy, cut, context->request.drawMode);
	if (candidateCost <= remainingAllowance) {
	    selectedCut = cut;
	    selectedCost = candidateCost;
	    break;
	}
    }
    if (selectedCut < page->hierarchy.min_cut || selectedCost == SIZE_MAX) {
	if (demandPublicationPending)
	    lod_publish_cold_spatial_layers(context, cacheKey,
		lod_cold_spatial_latest_cut(context),
		"cold spatial pages rebound to current view");
	if (getenv("BOBOL_DRAW_TIMING_VERBOSE"))
	    bu_log("[obol-timing] cold spatial page deferred: page=%u "
		   "cut=%d minimum=%d allowance=%zu used=%zu\n",
		   page->page_id, page->cut, page->hierarchy.min_cut,
		   context->renderCostAllowance,
		   context->presentationRenderCost);
	return;
    }

    struct BObolMeshLodData selectedData = page->data;
    struct BObolMeshLodHierarchyInfo selectedHierarchy = page->hierarchy;
    selectedHierarchy.resident_cut = selectedCut;
    selectedData.face_count =
	selectedHierarchy.cuts[selectedCut].face_count;
    selectedData.point_count =
	selectedHierarchy.cuts[selectedCut].point_count;
    selectedData.point_orig_count = selectedData.point_count;
    if (selectedData.face_count > SIZE_MAX / 3u)
	return;
    selectedData.normal_count = selectedData.normals ?
	selectedData.face_count * 3u : 0;

    BObolLodProgressiveMesh pageMesh;
    if (!pageMesh.update(selectedData, selectedHierarchy, selectedCut,
	    selectedHierarchy.shaded_cull_backfaces ? TRUE : FALSE)) {
	if (getenv("BOBOL_DRAW_TIMING_VERBOSE"))
	    bu_log("[obol-timing] cold spatial page rejected: page=%u "
		   "cut=%d faces=%zu points=%zu\n", page->page_id,
		   selectedCut, selectedData.face_count,
		   selectedData.point_orig_count);
	return;
    }
    uint64_t geometryRevision = 0;
    std::shared_ptr<const Obol::PartGeometry> geometry =
	pageMesh.prepareCadGeometry(
	    context->request.drawMode, &geometryRevision);
    if (!geometry || !geometryRevision)
	return;

    BObolLodPresentationLayer layer;
    std::string layerKey("page:");
    layerKey += std::to_string(page->page_id);
    layer.layerKey = layerKey.c_str();
    layer.geometry = std::move(geometry);
    layer.geometryRevision = geometryRevision;
    layer.activeCut = selectedCut;
    layer.coverage = FALSE;
    context->presentationLayers.push_back(std::move(layer));
    context->presentationRenderCost += selectedCost;

    const size_t pageCount = context->presentationLayers.size() -
	(context->presentationLayers.front().coverage ? 1u : 0u);
    if (!demandPublicationPending && pageCount != 1 &&
	pageCount - context->publishedPageCount <
	    lod_cold_spatial_publication_page_batch)
	return;

    const size_t priorPublishedPageCount = context->publishedPageCount;
    const SbBool demandWasPending =
	lod_cold_preview_demand_unpublished(context);
    lod_publish_cold_spatial_layers(context, cacheKey, selectedCut,
	"cold validated spatial pages; cache generation continues");
    const SbBool published =
	context->publishedPageCount != priorPublishedPageCount ||
	(demandWasPending && !lod_cold_preview_demand_unpublished(context));
    if (getenv("BOBOL_DRAW_TIMING_VERBOSE"))
	bu_log("[obol-timing] cold spatial page: page=%u cut=%d "
	       "faces=%zu points=%zu layers=%zu cost=%zu published=%d\n",
	       page->page_id, selectedCut, selectedData.face_count,
	       selectedData.point_orig_count,
	       context->presentationLayers.size(), selectedCost,
	       published ? 1 : 0);
}

static void
lod_publish_cold_spatial_page(
    unsigned long long cacheKey,
    const struct BObolMeshLodSpatialPage *page, void *callbackData)
{
    try {
	lod_publish_cold_spatial_page_impl(cacheKey, page, callbackData);
    } catch (const std::bad_alloc &) {
	/* Live publication is opportunistic; durable cache generation remains
	 * authoritative under transient memory pressure. */
	return;
    }
}

static void
lod_publish_cold_mesh_preview_impl(
    int previewKind, unsigned long long cacheKey,
    const struct BObolMeshLodData *data,
    const struct BObolMeshLodHierarchyInfo *hierarchy,
    void *callbackData)
{
	BObolColdMeshPreviewContext *context =
	static_cast<BObolColdMeshPreviewContext *>(callbackData);
    if (previewKind == BOBOL_MESH_LOD_PREVIEW_COVERAGE_POINTS) {
	lod_publish_cold_coverage_preview(cacheKey, data, hierarchy, context);
	return;
    }
    if (previewKind != BOBOL_MESH_LOD_PREVIEW_MESH_PREFIX)
	return;
    if (!context || !context->service || !context->generation || !data ||
	!context->progressiveMesh || !hierarchy || hierarchy->min_cut < 0 ||
	!data->faces ||
	!data->points_orig || !data->face_count || !data->point_orig_count)
	return;
    const BObolLodProgressiveMeshPtr &mesh = context->progressiveMesh;
    const int residentPreviewCut =
	hierarchy->resident_cut >= hierarchy->min_cut ?
	hierarchy->resident_cut : hierarchy->min_cut;
    int previewCut = -1;
    size_t previewCost = SIZE_MAX;
    /* The cache producer materializes one globally ordered prefix before it
     * knows the renderer's current capacity.  Do not discard that complete
     * whole-object evidence merely because its richest prepared cut exceeds a
     * software renderer's first-frame allowance: select the richest contained
     * cut the same scene reservation can draw.  This is safe because every
     * lower cut is a prefix of the immutable global PoP order; it is not the
     * source-order spatial bootstrap, which has incomplete coverage. */
    for (int cut = residentPreviewCut; cut >= hierarchy->min_cut; --cut) {
	const size_t candidateCost = lod_cold_preview_render_cost(
	    *hierarchy, cut, context->request.drawMode);
	if (candidateCost <= context->renderCostAllowance) {
	    previewCut = cut;
	    previewCost = candidateCost;
	    break;
	}
    }
	if (previewCut < hierarchy->min_cut || previewCost == SIZE_MAX) {
	if (getenv("BOBOL_DRAW_TIMING_VERBOSE"))
	    bu_log("[obol-timing] cold PoP preview deferred: resident_cut=%d "
		   "allowance=%zu\n", residentPreviewCut,
		   context->renderCostAllowance);
	return;
    }
    /* The callback borrows arrays sized for residentPreviewCut.  A lower
     * selected cut is still the leading contiguous range of those arrays, but
     * the progressive-mesh validator deliberately requires the data counts to
     * match the active hierarchy cut.  Narrow the borrowed view; do not copy
     * or rebuild the prefix on the worker. */
    struct BObolMeshLodData previewData = *data;
    struct BObolMeshLodHierarchyInfo previewHierarchy = *hierarchy;
    previewHierarchy.resident_cut = previewCut;
    previewData.face_count = hierarchy->cuts[previewCut].face_count;
    previewData.point_count = hierarchy->cuts[previewCut].point_count;
    previewData.point_orig_count = previewData.point_count;
    if (previewData.normals &&
	previewData.face_count > std::numeric_limits<size_t>::max() / 3)
	return;
    previewData.normal_count = previewData.normals ?
	previewData.face_count * 3 : 0;
    if (!previewData.face_count || !previewData.point_count ||
	(previewData.normals && !previewData.normal_count))
	return;

    if (!mesh || !mesh->update(previewData, previewHierarchy, previewCut,
	hierarchy->shaded_cull_backfaces ? TRUE : FALSE)) {
	if (getenv("BOBOL_DRAW_TIMING_VERBOSE"))
	    bu_log("[obol-timing] cold PoP preview rejected by mesh "
		   "materialization: cut=%d faces=%zu points=%zu\n",
		   previewCut, previewData.face_count,
		   previewData.point_orig_count);
	return;
	}

    struct BObolMeshLodInfo info = BOBOL_MESH_LOD_INFO_INIT;
    info.active_cut = previewCut;
    info.face_count = hierarchy->cuts[previewCut].face_count;
    info.point_count = hierarchy->cuts[previewCut].point_count;
    info.point_orig_count = info.point_count;
    info.normal_count = hierarchy->has_normals ? info.face_count * 3 : 0;
    info.has_faces = data->faces && info.face_count ? 1 : 0;
    info.has_points = data->points && info.point_count ? 1 : 0;
    info.has_original_points =
	previewData.points_orig && previewData.point_orig_count ? 1 : 0;
    info.has_snapped_points =
	data->points && data->points_orig != data->points ? 1 : 0;
    info.has_normals =
	previewData.normals && previewData.normal_count ? 1 : 0;
    info.shaded_cull_backfaces = hierarchy->shaded_cull_backfaces;
    VMOVE(info.bmin, data->bmin);
    VMOVE(info.bmax, data->bmax);

    int requestedCut = context->request.requestedCut;
    if (context->request.projectedPixelDiameter > 0.0f &&
	context->request.targetPixelError > 0.0f)
	requestedCut = bobol_mesh_lod_select_cut(
	    hierarchy, context->request.projectedPixelDiameter,
	    context->request.targetPixelError);
    requestedCut = std::max(hierarchy->min_cut,
	std::min(hierarchy->max_cut, requestedCut));

    BObolLodResult result = bobol_lod_result_from_mesh_lod_info(
	context->request, info, NULL);
    result.geometry.providerToken = cacheKey;
    result.geometry.cacheKey = context->assetKey;
    result.geometry.activeCut = previewCut;
    result.resolvedCut = requestedCut;
    result.residentCut = previewCut;
    result.progressiveMesh = mesh;
    result.counts.faceCount = info.face_count;
    result.counts.pointCount = info.point_count;
    result.counts.originalPointCount = info.point_orig_count;
    result.counts.normalCount = info.normal_count;
    result.bounds = mesh->bounds();
    result.hasSnappedPoints = FALSE;
    result.hasNormals = hierarchy->has_normals ? TRUE : FALSE;
    result.shadedCullBackfaces = mesh->cullBackfaces();
    /* This result replaces structural coverage while the authoritative
     * spatial cache is still being built.  It cannot satisfy convergence,
     * even when the cold request's provisional target happens to equal the
     * minimum prefix: the final result supplies the chunk visibility and
     * residency contract. */
    result.terminal = FALSE;
    result.preparedCadGeometry = mesh->prepareCadGeometry(
	context->request.drawMode, &result.preparedCadGeometryRevision);
	if (!result.preparedCadGeometry) {
	if (getenv("BOBOL_DRAW_TIMING_VERBOSE"))
	    bu_log("[obol-timing] cold PoP preview could not prepare CAD "
		   "geometry: cut=%d\n", previewCut);
	return;
	}
    result.diagnostic =
	"cold minimum PoP prefix; spatial cache generation continues";
    const SbBool published =
	context->service->tryPublishIntermediateResult(
	    context->generation, std::move(result));
    if (getenv("BOBOL_DRAW_TIMING_VERBOSE"))
	bu_log("[obol-timing] cold PoP preview: cut=%d/%d faces=%zu "
	       "points=%zu cost=%zu published=%d\n", previewCut,
	       residentPreviewCut, info.face_count, info.point_count,
	       previewCost, published ? 1 : 0);
}

static void
lod_publish_cold_mesh_preview(
    int previewKind, unsigned long long cacheKey,
    const struct BObolMeshLodData *data,
    const struct BObolMeshLodHierarchyInfo *hierarchy,
    void *callbackData)
{
    try {
	lod_publish_cold_mesh_preview_impl(
	    previewKind, cacheKey, data, hierarchy, callbackData);
    } catch (const std::bad_alloc &) {
	/* The preview is an early-presentation optimization.  Under memory
	 * pressure, leave its reserved task slot untouched and let the same
	 * worker finish the authoritative spatial cache result. */
	return;
    }
}

/* Return true when no later request needs to retry.  Failure to persist this
 * optional presentation metadata must never turn a usable PoP hierarchy into
 * a provider failure. */
static bool
lod_publish_draw_asset_oriented_bounds(
    struct db_i *dbip, const char *name, const BObolLodRequest &request,
    const struct BObolMeshLodHierarchyInfo &hierarchy)
{
    if (!dbip || !name || !name[0] ||
	hierarchy.oriented_bounds_valid != 1 ||
	!bobol_mesh_lod_oriented_bounds_validate(&hierarchy))
	return true;

    const int maximumCut = hierarchy.max_cut;
    const bool cutValid = maximumCut >= 0 &&
	static_cast<uint32_t>(maximumCut) < hierarchy.cut_count &&
	maximumCut < BOBOL_MESH_LOD_CUT_COUNT_MAX;
    const uint64_t faceCount = request.sourceCounts.faceCount ?
	request.sourceCounts.faceCount :
	(cutValid ? hierarchy.cuts[maximumCut].face_count : 0);
    const uint64_t pointCount = request.sourceCounts.pointCount ?
	request.sourceCounts.pointCount :
	(cutValid ? hierarchy.cuts[maximumCut].point_count : 0);
    if (!faceCount || !pointCount)
	return false;
    return bobol_draw_lod_asset_oriented_bounds_publish(
	dbip, name, faceCount, pointCount, hierarchy.quantization_min,
	hierarchy.quantization_max, hierarchy.oriented_bounds) == BRLCAD_OK;
}

BObolLodResult
BObolLodService::realizeResidentMeshLod(
    const BObolLodRequest &submittedRequest,
    const BObolMeshLodProvider &provider)
{
    /* Asset preparation is stable across camera epochs, but the final chunk
     * selection and result stamp are not.  A cold producer may run long enough
     * for the camera to move several times, so retain a mutable demand copy and
     * refresh it after the immutable hierarchy has been constructed. */
    BObolLodRequest request = submittedRequest;
    struct db_i *dbip = provider.getDatabase();
    if (!dbip)
	return lod_provider_status_result(request, BOBOL_LOD_PROVIDER_ERROR,
	    "resident mesh provider has no database");
    const std::string databaseIdentity =
	request.databaseId.getLength() > 0 ?
	    request.databaseId.getString() :
	    (dbip->dbi_filename ? dbip->dbi_filename : "");
    const char *name = lod_request_object_name(request);
    if (!name)
	return lod_provider_status_result(request, BOBOL_LOD_PROVIDER_ERROR,
	    "resident mesh provider request has no object name");

    const BObolLodCacheKey assetKey = bobol_lod_asset_cache_key(request);
    if (!assetKey.isValid())
	return lod_provider_status_result(request, BOBOL_LOD_PROVIDER_ERROR,
	    "resident mesh provider could not form an asset key");

    std::shared_ptr<BObolResidentMeshAsset> resident;
    {
	std::lock_guard<std::mutex> lock(this->p->mutex);
	auto found = this->p->residentMeshes.find(assetKey.value.getString());
	if (found == this->p->residentMeshes.end()) {
	    resident = std::make_shared<BObolResidentMeshAsset>();
	    resident->databaseIdentity = databaseIdentity;
	    resident->name = name;
	    resident->mesh = std::make_shared<BObolLodProgressiveMesh>();
	    this->p->residentMeshes[assetKey.value.getString()] = resident;
	    resident->orderIndex = this->p->residentMeshOrder.size();
	    this->p->residentMeshOrder.push_back(std::make_pair(
		std::string(assetKey.value.getString()), resident));
	} else {
	    resident = found->second;
	}
	(void)bobol_atomic_identity_advance(resident->useRevision);
    }

    /* Publish before acquiring the resident lock.  Cache generation and
     * prefix publication deliberately serialize per asset, and on a cold
     * start that wait can otherwise look like an idle or stalled worker. */
    const std::shared_ptr<BObolLodProducerProgressRecord> producerProgress =
	lod_producer_progress_begin(this->p, provider.generation, request);
    BObolLodProducerProgressScope producerProgressScope(producerProgress);
    std::lock_guard<std::mutex> residentLock(resident->mutex);
    if (producerProgress)
	producerProgress->publish(
	    BOBOL_LOD_PRODUCER_STAGE_CACHE_LOOKUP, 0, 1);
    if (resident->databaseIdentity != databaseIdentity ||
	resident->name != name)
	return lod_provider_status_result(request, BOBOL_LOD_PROVIDER_STALE,
	    "resident mesh asset identity collision");

    if (!resident->lod) {
	/*
	 * Compact requests captured the validated immutable content key while
	 * their source records were streamed.  Open that payload directly.
	 * Falling back to the named API preserves the non-compact/legacy path.
	 * At distinct-asset scale this avoids one database lookup, one name-cache
	 * lookup, and one LMDB read transaction per successful warm task.
	 */
	const bool exactVariant = provider.meshAssetContentHash != 0;
	BObolColdMeshPreviewContext previewContext;
	previewContext.service = provider.service;
	previewContext.serviceState = this->p;
	previewContext.generation = provider.generation;
	previewContext.request = request;
	previewContext.assetKey = assetKey;
	previewContext.progressiveMesh = resident->mesh;
	previewContext.progress = producerProgress;
	previewContext.renderCostAllowance =
	    provider.initialRefinementCostBudget;
	struct BObolMeshLodPreviewRequest previewRequest =
	    BOBOL_MESH_LOD_PREVIEW_REQUEST_INIT;
	previewRequest.requested_cut = request.requestedCut;
	previewRequest.projected_pixel_diameter =
	    request.projectedPixelDiameter;
	previewRequest.target_pixel_error = request.targetPixelError;
	previewRequest.cancellation_callback = lod_cold_mesh_preview_cancelled;
	previewRequest.cancellation_data = &previewContext;
	previewRequest.progress_callback = lod_cold_mesh_progress;
	previewRequest.progress_data = &previewContext;
	const bool spatialLeafProducer =
	    provider.useSerializedSpatialSource ? true : false;
	previewRequest.spatial_leaf_producer = spatialLeafProducer ? 1 : 0;
	/* The producer applies the large-source threshold using its authoritative
	 * face count.  Keeping this an explicit request prevents utility/cache API
	 * callers from acquiring presentation behavior they did not ask for. */
	previewRequest.coverage_preview = 1;
	previewContext.spatialLeafProducer =
	    spatialLeafProducer ? TRUE : FALSE;
	if (spatialLeafProducer) {
	    previewRequest.spatial_page_callback =
		lod_publish_cold_spatial_page;
	    previewRequest.spatial_page_data = &previewContext;
	}
	if (!request.bounds.isEmpty()) {
	    const SbVec3f minimum = request.bounds.getMin();
	    const SbVec3f maximum = request.bounds.getMax();
	    for (size_t axis = 0; axis < 3; ++axis) {
		previewRequest.coverage_bmin[axis] = minimum[axis];
		previewRequest.coverage_bmax[axis] = maximum[axis];
	    }
	    previewRequest.coverage_bounds_valid = 1;
	}
	if (exactVariant)
	    resident->lod = bobol_mesh_lod_get_cached_prefix(
		dbip, provider.meshAssetContentHash);
	if (!resident->lod && !exactVariant)
	    resident->lod = bobol_mesh_lod_get_named_cached_prefix(
		dbip, name);
	if (producerProgress)
	    producerProgress->publish(
		BOBOL_LOD_PRODUCER_STAGE_CACHE_LOOKUP, 1, 1);
	if (!resident->lod && exactVariant && provider.generateBrepVariant) {
	    if (producerProgress)
		producerProgress->publish(
		    BOBOL_LOD_PRODUCER_STAGE_SOURCE_PREPARATION, 0, 1);
	    const int64_t variantStarted = bu_gettime();
	    struct bg_tess_tol ttol = BG_TESS_TOL_INIT_TOL;
	    ttol.abs = std::max(0.0, provider.brepTessellationAbsTol);
	    ttol.rel = std::max(0.0, provider.brepTessellationRelTol);
	    ttol.norm = std::max(0.0, provider.brepTessellationNormTol);
	    BObolSourceMeshRequest generatedRequest;
	    const auto cancel = previewContext.generation ?
		lod_cold_mesh_preview_cancelled : nullptr;
	    std::shared_ptr<BObolStagedSourceMesh> generated =
		bobol_database_brep_staged_mesh_variant(
		    dbip, name, &ttol,
		    provider.meshAssetContentHash,
		    request.sourceRevision.value(), generatedRequest,
		    cancel, &previewContext);
	    const bool cancelled = cancel && cancel(&previewContext);
	    if (!cancelled && generated && generated->isValid() &&
		bobol_mesh_lod_cache_store_mesh_variant(
		    dbip, name, generated->points,
		    generated->pointCount, generated->normals,
		    generated->faces, generated->faceCount,
		    provider.meshAssetContentHash,
		    generated->shadedCullBackfaces,
		    &resident->status) == BRLCAD_OK) {
		if (generated->featureEdgePoints &&
		    generated->featureEdgePointCount >= 2)
		    (void)bobol_mesh_lod_cache_store_feature_edges(
			dbip, provider.meshAssetContentHash,
			generated->featureEdgePoints,
			generated->featureEdgePointCount);
		resident->lod = bobol_mesh_lod_get_cached_prefix(
		    dbip, provider.meshAssetContentHash);
	    }
	    if (getenv("BOBOL_DRAW_TIMING"))
		bu_log("BObol BREP variant object=%s content=%llu "
		       "rel_tol=%.17g faces=%zu elapsed_ms=%.3f status=%s\n",
		       name,
		       static_cast<unsigned long long>(
			   provider.meshAssetContentHash),
		       ttol.rel,
		       generated ? generated->faceCount : 0,
		       static_cast<double>(bu_gettime() - variantStarted) /
			   1000.0,
		       cancelled ? "cancelled" :
		       (resident->lod ? "ready" : "failed"));
	    if (cancelled)
		return lod_provider_status_result(request,
		    BOBOL_LOD_PROVIDER_CANCELLED,
		    "BREP variant tessellation cancelled");
	    if (producerProgress)
		producerProgress->publish(
		    BOBOL_LOD_PRODUCER_STAGE_SOURCE_PREPARATION, 1, 1);
	}
	if (resident->lod) {
	    struct directory *assetDirectory = db_lookup(dbip, name,
		LOOKUP_QUIET);
	    resident->status.directory_found = assetDirectory ? 1 : 0;
	    resident->status.is_bot = assetDirectory &&
		assetDirectory->d_minor_type == DB5_MINORTYPE_BRLCAD_BOT ? 1 : 0;
	    resident->status.has_cache_key = 1;
	    resident->status.has_cached_payload = 1;
	    resident->status.stale_cache_entry = 0;
	    resident->status.cache_key =
		bobol_mesh_lod_cache_key_get(resident->lod);
	} else {
	    if (bobol_mesh_lod_cache_status(dbip, name,
		    &resident->status) != BRLCAD_OK)
		return lod_provider_status_result(request,
		    BOBOL_LOD_PROVIDER_ERROR,
		    "resident mesh provider could not query cache status");
	    if ((exactVariant || !resident->status.has_cache_key ||
		 !resident->status.has_cached_payload ||
		 resident->status.stale_cache_entry) &&
		provider.refreshMissing) {
		const int64_t refreshStarted = bu_gettime();
		const std::shared_ptr<const BObolStagedSourceMesh> &staged =
		    provider.stagedSource;
		const uint64_t stagedFaceCount = staged ?
		    (staged->faceCount ? staged->faceCount :
		     (staged->bot ? staged->bot->num_faces : 0)) : 0;
		const uint64_t stagedPointCount = staged ?
		    (staged->pointCount ? staged->pointCount :
		     (staged->bot ? staged->bot->num_vertices : 0)) : 0;
		const bool stagedMatches =
		    staged && staged->isValid() &&
		    staged->sourceRevision == request.sourceRevision &&
		    bu_strcmp(staged->assetName.getString(), name) == 0 &&
		    (!request.sourceCounts.faceCount ||
		     request.sourceCounts.faceCount == stagedFaceCount) &&
		    (!request.sourceCounts.pointCount ||
		     request.sourceCounts.pointCount == stagedPointCount);
		int refreshResult = BRLCAD_ERROR;
		if (producerProgress)
		    producerProgress->publish(
			BOBOL_LOD_PRODUCER_STAGE_SOURCE_PREPARATION, 0, 1);
		if (stagedMatches && staged->bot) {
		    resident->lod =
			bobol_mesh_lod_cache_refresh_open(
			    dbip, name, staged->bot, &resident->status,
			    &previewRequest,
			    lod_publish_cold_mesh_preview,
			    &previewContext);
		    refreshResult = resident->lod ?
			BRLCAD_OK : BRLCAD_ERROR;
		} else if (stagedMatches) {
		    refreshResult = bobol_mesh_lod_cache_store_mesh_variant(
			dbip, name, staged->points,
			staged->pointCount, staged->normals, staged->faces,
			staged->faceCount, staged->contentKey,
			staged->shadedCullBackfaces, &resident->status);
		    if (refreshResult == BRLCAD_OK &&
			resident->status.has_cache_key) {
			if (staged->featureEdgePoints &&
			    staged->featureEdgePointCount >= 2)
			    (void)bobol_mesh_lod_cache_store_feature_edges(
				dbip, resident->status.cache_key,
				staged->featureEdgePoints,
				staged->featureEdgePointCount);
			resident->lod = bobol_mesh_lod_get_cached_prefix(
			    dbip, resident->status.cache_key);
		    }
	} else if (!exactVariant) {
	    if (spatialLeafProducer ||
		!lod_raw_import_fits_address_space(request)) {
		/* Do not cross librt's bu_bomb allocation boundary merely because
		 * a cache is cold.  The explicit spatial producer and an address-space
		 * refusal both require V5's checked serialized source; an unavailable
		 * source remains a diagnosable constrained fallback rather than a
		 * provider error. */
		resident->lod = bobol_mesh_lod_cache_refresh_serialized_open(
		    dbip, name, &resident->status, &previewRequest,
		    lod_publish_cold_mesh_preview, &previewContext);
		if (!resident->lod)
		    return lod_provider_status_result(request,
			BOBOL_LOD_PROVIDER_FALLBACK,
			"resident mesh provider could not admit a checked serialized BoT import");
	    } else {
		resident->lod = bobol_mesh_lod_cache_refresh_open(
		    dbip, name, NULL, &resident->status,
		    &previewRequest,
		    lod_publish_cold_mesh_preview, &previewContext);
	    }
		    refreshResult = resident->lod ?
			BRLCAD_OK : BRLCAD_ERROR;
		} else {
		    return lod_provider_status_result(request,
			BOBOL_LOD_PROVIDER_CACHE_MISS,
			"resident mesh provider has no exact staged variant");
		}
		if (producerProgress &&
		    producerProgress->stage.load(std::memory_order_acquire) ==
			BOBOL_LOD_PRODUCER_STAGE_SOURCE_PREPARATION)
		    producerProgress->publish(
			BOBOL_LOD_PRODUCER_STAGE_SOURCE_PREPARATION, 1, 1);
		if (refreshResult != BRLCAD_OK)
		    return lod_provider_status_result(request,
			BOBOL_LOD_PROVIDER_CACHE_MISS,
			"resident mesh provider could not refresh cache entry");
		if (getenv("BOBOL_DRAW_TIMING_VERBOSE"))
		    bu_log("[obol-timing] pop cache: refresh %-24s %8.1f ms "
			   "staged=%d\n", name,
			   (bu_gettime() - refreshStarted) / 1000.0,
			   stagedMatches ? 1 : 0);
	    }
	    if (!resident->lod && exactVariant)
		resident->lod = bobol_mesh_lod_get_cached_prefix(
		    dbip, provider.meshAssetContentHash);
	    if (!resident->lod && !exactVariant &&
		resident->status.has_cache_key)
		resident->lod = bobol_mesh_lod_get_cached_prefix(
		    dbip, resident->status.cache_key);
	    if (!resident->lod && !exactVariant)
		resident->lod = bobol_mesh_lod_get_named_cached_prefix(
		    dbip, name);
	    lod_cold_preview_refresh_demand(&previewContext);
	    request = previewContext.request;
	    resident->limitedSpatialLayers =
		std::move(previewContext.presentationLayers);
	}
	if (!resident->lod)
	    return lod_provider_status_result(request,
		resident->status.stale_cache_entry ?
		    BOBOL_LOD_PROVIDER_STALE :
		    BOBOL_LOD_PROVIDER_CACHE_MISS,
		"resident mesh provider has no cache payload");
    }
	if (producerProgress &&
	    producerProgress->stage.load(std::memory_order_acquire) ==
		BOBOL_LOD_PRODUCER_STAGE_CACHE_LOOKUP)
	    producerProgress->publish(
		BOBOL_LOD_PRODUCER_STAGE_CACHE_LOOKUP, 1, 1);

    struct BObolMeshLodHierarchyInfo hierarchy =
	BOBOL_MESH_LOD_HIERARCHY_INFO_INIT;
    if (!bobol_mesh_lod_hierarchy_info_get(resident->lod, &hierarchy))
	return lod_provider_status_result(request,
	    BOBOL_LOD_PROVIDER_CACHE_MISS,
	    "resident mesh provider loaded no hierarchy metadata");
    if (!resident->orientedBoundsPublished)
	resident->orientedBoundsPublished =
	    lod_publish_draw_asset_oriented_bounds(
		dbip, name, request, hierarchy);
    int requestedCut = provider.useForcedCut ?
	provider.forcedCut : request.requestedCut;
    if (!provider.useForcedCut && request.projectedPixelDiameter > 0.0f &&
	request.targetPixelError > 0.0f)
	requestedCut = bobol_mesh_lod_select_cut(&hierarchy,
	    request.projectedPixelDiameter, request.targetPixelError);
    if (requestedCut < hierarchy.min_cut)
	requestedCut = hierarchy.min_cut;
    if (requestedCut > hierarchy.max_cut)
	requestedCut = hierarchy.max_cut;
    const bool sourceLimited = bobol_mesh_lod_source_limited(resident->lod);
    std::vector<uint32_t> requiredChunks = request.requiredChunks;
    const bool chunked = hierarchy.chunks && hierarchy.chunk_count;
    if (chunked && requiredChunks.empty()) {
	if (!request.spatialProjectionValid ||
	    !bobol_lod_visible_chunks(hierarchy, request.localToRoot,
		request.viewProjection, requiredChunks)) {
	    /* Non-view API consumers conservatively request the complete leaf. */
	    requiredChunks.resize(hierarchy.chunk_count);
	    for (uint32_t chunk = 0; chunk < hierarchy.chunk_count; ++chunk)
		requiredChunks[chunk] = chunk;
	}
    }
    for (size_t i = 0; chunked && i < requiredChunks.size(); ++i) {
	if (requiredChunks[i] >= hierarchy.chunk_count ||
	    (i && requiredChunks[i] <= requiredChunks[i - 1]))
	    return lod_provider_status_result(request,
		BOBOL_LOD_PROVIDER_ERROR,
		"resident mesh provider received an invalid chunk set");
    }
    if (chunked && requiredChunks.empty()) {
	BObolLodResult result;
	result.request = request;
	result.request.requiredChunks.clear();
	result.cacheKey = bobol_lod_cache_key(request);
	result.geometry.kind = BOBOL_LOD_GEOMETRY_MESH_LOD_CACHE;
	result.geometry.providerId = request.providerId;
	result.geometry.providerVersion = request.providerVersion;
	result.geometry.cacheKey = assetKey;
	result.geometry.providerToken =
	    bobol_mesh_lod_cache_key_get(resident->lod);
	result.resultKind = BOBOL_LOD_RESULT_MESH;
	result.qualityTier = request.qualityTier;
	result.providerStatus = BOBOL_LOD_PROVIDER_READY;
	result.bounds = request.bounds;
	result.resolvedCut = requestedCut;
	result.hasNormals = hierarchy.has_normals ? TRUE : FALSE;
	result.shadedCullBackfaces =
	    hierarchy.shaded_cull_backfaces ? TRUE : FALSE;
	result.terminal = TRUE;
	if (sourceLimited && !resident->limitedSpatialLayers.empty()) {
	    result.residentCut = hierarchy.resident_cut;
	    result.memoryLimited = TRUE;
	    result.diagnostic =
		"bounded spatial coverage retained; no resident page is visible";
	    lod_use_limited_spatial_layers(
		result, resident->limitedSpatialLayers);
	} else if (resident->mesh && resident->mesh->isValid() &&
	    resident->mesh->hasSpatialClusters()) {
	    /* An empty visible-page set is an exact view-local population.  It is
	     * not cancellation: returning CANCELLED asks authentication to replay
	     * the same current demand forever.  Reuse the retained hierarchy as
	     * proof that this is a spatial asset, but publish no renderer layers
	     * and charge no triangles. */
	    if (resident->mesh && !resident->mesh->featureEdgesChecked()) {
	float *edgePoints = NULL;
	size_t edgePointCount = 0;
	if (resident->status.has_cache_key && resident->status.cache_key &&
	    bobol_mesh_lod_cache_load_feature_edges(dbip,
		resident->status.cache_key, &edgePoints, &edgePointCount)) {
	    resident->mesh->setFeatureEdgeWire(edgePoints, edgePointCount);
	    bu_free(edgePoints, "feature edge cache points");
	} else {
	    resident->mesh->setFeatureEdgeWire(NULL, 0);
	}
    }
    result.progressiveMesh = resident->mesh;
	    result.geometry.activeCut = requestedCut;
	    result.residentCut = resident->mesh->residentCut();
	    result.bounds = resident->mesh->bounds();
	    result.counts.clear();
	    result.presentationLayers.clear();
	    result.diagnostic = "view-local spatial page demand is empty";
	} else {
	    /* A cold asset without a retained spatial generation cannot yet prove
	     * the empty-page interpretation.  Make the exceptional condition
	     * terminal for this exact demand rather than reporting cancellation,
	     * whose retry disposition has no state change capable of succeeding. */
	    return lod_provider_status_result(request,
		BOBOL_LOD_PROVIDER_ERROR,
		"resident mesh provider cannot certify empty spatial demand");
	}
	result.presentationAdmissionCertified =
	    provider.presentationAdmissionCertified;
	result.presentationAdmissionViewRevision =
	    provider.presentationAdmissionViewRevision;
	result.presentationAdmissionPolicyRevision =
	    provider.presentationAdmissionPolicyRevision;
	result.presentationAdmissionCut = result.geometry.activeCut;
	result.canonicalizePayload();
	return result;
    }
    resident->publishedMinimumCut.store(
	hierarchy.min_cut, std::memory_order_relaxed);

    const size_t priorResidentBytes =
	resident->publishedBytes.load(std::memory_order_relaxed);
    const size_t priorBackingBytes =
	resident->publishedBackingPrefixBytes.load(
	    std::memory_order_relaxed);
    const size_t priorStableBytes = lod_resident_asset_stable_bytes(
	priorResidentBytes, priorBackingBytes);
    int currentCut = bobol_mesh_lod_current_cut(resident->lod);
    const int publishedCut =
	resident->mesh && resident->mesh->isValid() ?
	    (chunked ? resident->mesh->residentCutForChunks(requiredChunks) :
		resident->mesh->residentCut()) : -1;
    const int deliveryCut = provider.useCurrentDrawCut ?
	provider.currentDrawCut :
	(publishedCut >= 0 ? publishedCut : currentCut);
    int residentTarget = requestedCut;
    if (requestedCut >= 0)
	residentTarget = lod_progressive_delivery_cut(hierarchy, requestedCut,
	    deliveryCut, request.drawMode, provider,
	    chunked ? &requiredChunks : NULL);
    if (residentTarget < hierarchy.min_cut)
	residentTarget = hierarchy.min_cut;
    if (residentTarget > hierarchy.max_cut)
	residentTarget = hierarchy.max_cut;
    /* Ordinary first publication keeps the bounded useful prefix selected
     * above.  Only replacement of an already visible adaptive representation
     * bypasses that staging and realizes the complete requested handoff. */
    const bool atomicFirstHandoff =
	provider.atomicRepresentationHandoff &&
	publishedCut < hierarchy.min_cut &&
	!provider.resetExisting && !provider.useForcedCut &&
	requestedCut >= hierarchy.min_cut;
    if (atomicFirstHandoff)
	residentTarget = std::min(hierarchy.max_cut, requestedCut);

    /*
     * Changing the visible page set is an atomic presentation transition.
     * In particular, zooming out may add pages which are not resident yet
     * even though the occurrence is already being drawn at a rich cut.  A
     * stale delivery limit must not add those pages at the hierarchy minimum:
     * residentCutForChunks() would then make that minimum the common frontier
     * and the owner thread would briefly replace the whole mesh by a handful
     * of slab-like triangles.
     *
     * Preserve the poorer of the incumbent draw cut and the new physical
     * pixel target.  This still permits a deliberate interactive downgrade,
     * but requires every newly demanded page to reach that downgrade cut
     * before the shared generation is changed.  The old immutable prepared
     * geometry remains drawable until this worker can make the transition in
     * one publication.
     */
    int presentationContinuityCut = hierarchy.min_cut - 1;
    if (!provider.resetExisting && !provider.useForcedCut &&
	provider.useCurrentDrawCut &&
	provider.currentDrawCut >= hierarchy.min_cut) {
	presentationContinuityCut = std::min(
	    provider.currentDrawCut, requestedCut);
	/* A current scene allocation may deliberately choose a coarser cut
	 * while changing the visible spatial page set.  That allocation is the
	 * authority which makes the atomic replacement affordable; continuity
	 * preserves the old framebuffer until publication, not its more
	 * expensive scalar cut in the replacement generation. */
	if (provider.presentationAdmissionCertified &&
	    provider.usePresentationCutLimit &&
	    provider.presentationCutLimit >= hierarchy.min_cut)
	    presentationContinuityCut = std::min(
		presentationContinuityCut,
		provider.presentationCutLimit);
	residentTarget = std::max(
	    residentTarget, presentationContinuityCut);
    }
    /* Publish the exact prefix this task loaded.  First publication uses the
     * scene-admitted useful-prefix allowance; representation replacement uses
     * the atomic handoff above. */
    int drawTarget = residentTarget;
    if (provider.usePresentationCutLimit &&
	provider.presentationCutLimit >= hierarchy.min_cut)
	drawTarget = std::min(drawTarget,
	    provider.presentationCutLimit);
    if (presentationContinuityCut >= hierarchy.min_cut)
	drawTarget = std::max(drawTarget, presentationContinuityCut);
    int loadTarget = residentTarget;
    if (provider.compactResident && publishedCut >= 0 &&
	residentTarget < publishedCut) {
	/* A cut is not a bounded unit of memory: one Lucy hierarchy step can
	 * add millions of faces.  Stable reclamation therefore retains exactly
	 * the pixel-demanded prefix. */
	loadTarget = residentTarget;
    } else if (publishedCut >= 0 && residentTarget <= publishedCut &&
	!provider.resetExisting) {
	loadTarget = publishedCut;
    }

    BObolResidentMeshGrowthReservation growthReservation(this->p);
    SbBool memoryLimited = FALSE;
    loadTarget = growthReservation.admit(*resident, hierarchy,
	loadTarget, publishedCut, priorStableBytes, memoryLimited,
	chunked ? &requiredChunks : NULL);
    if (presentationContinuityCut >= hierarchy.min_cut &&
	loadTarget < presentationContinuityCut) {
	return lod_provider_status_result(request,
	    BOBOL_LOD_PROVIDER_CANCELLED,
	    "resident mesh provider could not admit an atomic page-set transition");
    }
    if (drawTarget > loadTarget)
	drawTarget = loadTarget;

    /*
     * The immutable renderer generation is authoritative residency.  Stable
     * maintenance intentionally drops the cache reader's duplicate prefix;
     * reloading that prefix merely to return an already drawable cut defeats
     * compaction and can produce a load/shrink retry cycle.
     */
    const bool retainedTargetDrawable =
	resident->mesh && resident->mesh->isValid() &&
	(chunked ? resident->mesh->canDrawChunksAtCut(
	    requiredChunks, loadTarget) :
	    resident->mesh->canDrawCut(loadTarget));
    const bool loadNeeded =
	provider.resetExisting || !retainedTargetDrawable ||
	(publishedCut >= 0 && loadTarget != publishedCut);
	if (producerProgress && loadNeeded)
	    producerProgress->publish(
		BOBOL_LOD_PRODUCER_STAGE_PREFIX_MATERIALIZATION, 0,
		1);
    int64_t prefixLoadMicroseconds = 0;
    int64_t generationBuildMicroseconds = 0;
    int64_t preparedGeometryMicroseconds = 0;
    int64_t directPayloadMicroseconds = 0;
    int residentCut = publishedCut;
    struct BObolMeshLodInfo info = BOBOL_MESH_LOD_INFO_INIT;
    const auto populateInfoFromRetainedMesh = [&]() {
	bobol_mesh_lod_info_init(&info);
	info.active_cut = residentCut;
	if (chunked) {
	    uint64_t faces = 0;
	    uint64_t points = 0;
	    for (uint32_t chunk : requiredChunks) {
		faces += hierarchy.chunks[chunk].cuts[residentCut].face_count;
		points += hierarchy.chunks[chunk].cuts[residentCut].point_count;
	    }
	    info.face_count = static_cast<size_t>(std::min<uint64_t>(
		faces, SIZE_MAX));
	    info.point_count = static_cast<size_t>(std::min<uint64_t>(
		points, SIZE_MAX));
	} else {
	    info.face_count = resident->mesh->faceCount(residentCut);
	    info.point_count = resident->mesh->pointCount(residentCut);
	}
	info.point_orig_count = info.point_count;
	info.normal_count = hierarchy.has_normals ?
	    info.face_count * 3 : 0;
	info.has_faces = info.face_count ? 1 : 0;
	info.has_points = info.point_count ? 1 : 0;
	info.has_original_points = info.has_points;
	info.has_snapped_points = 0;
	info.has_normals = hierarchy.has_normals;
	info.shaded_cull_backfaces =
	    hierarchy.shaded_cull_backfaces;
	const SbBox3f bounds = resident->mesh->bounds();
	const SbVec3f minimum = bounds.getMin();
	const SbVec3f maximum = bounds.getMax();
	VSET(info.bmin, minimum[0], minimum[1], minimum[2]);
	VSET(info.bmax, maximum[0], maximum[1], maximum[2]);
    };
    if (loadNeeded) {
	if (chunked) {
	    const int64_t generationBuildStarted = bu_gettime();
	    if (!resident->mesh->updateChunksFromCache(
		    resident->lod, hierarchy, requiredChunks, loadTarget,
		    hierarchy.shaded_cull_backfaces ? TRUE : FALSE))
		return lod_provider_status_result(request,
		    BOBOL_LOD_PROVIDER_ERROR,
		    "resident mesh provider could not publish chunk prefixes");
	    generationBuildMicroseconds = std::max<int64_t>(
		0, bu_gettime() - generationBuildStarted);
	    residentCut = resident->mesh->residentCutForChunks(requiredChunks);
	    if (residentCut < hierarchy.min_cut)
		return lod_provider_status_result(request,
		    BOBOL_LOD_PROVIDER_ERROR,
		    "resident mesh provider published an incomplete chunk set");
	    populateInfoFromRetainedMesh();
	}
	/* Persistent PoP records are already split by activation cut.  Once a
	 * quiet compaction has released the cache reader's duplicate prefix, grow
	 * the immutable renderer generation from only the missing cache suffix.
	 * Corner-normal vertex splitting still needs whole-prefix context and uses
	 * the conservative cumulative fallback. */
	SbBool suffixExtended = FALSE;
	if (!chunked && !provider.resetExisting &&
		publishedCut >= hierarchy.min_cut &&
	    loadTarget > publishedCut && !hierarchy.has_normals &&
	    resident->mesh && resident->mesh->isValid()) {
	    const int64_t generationBuildStarted = bu_gettime();
	    suffixExtended = resident->mesh->extendFromCache(
		resident->lod, hierarchy, loadTarget,
		hierarchy.shaded_cull_backfaces ? TRUE : FALSE);
	    generationBuildMicroseconds = std::max<int64_t>(
		0, bu_gettime() - generationBuildStarted);
	    if (suffixExtended) {
		residentCut = loadTarget;
		populateInfoFromRetainedMesh();
	    }
	}
	if (!chunked && !suffixExtended) {
	    const int64_t prefixLoadStarted = bu_gettime();
	    residentCut = bobol_mesh_lod_load_resident_cut(
		resident->lod, loadTarget,
		provider.resetExisting ? 1 : 0);
	    prefixLoadMicroseconds = std::max<int64_t>(
		0, bu_gettime() - prefixLoadStarted);
	    if (residentCut < 0)
		return lod_provider_status_result(request,
		    BOBOL_LOD_PROVIDER_CACHE_MISS,
		    "resident mesh provider could not load the requested prefix");
	    /* hierarchy_info includes the cache handle's current resident cut.
	     * Loading a cheaper prefix changes that value; retaining the snapshot
	     * taken before the load makes an otherwise valid immutable generation
	     * fail its cut-consistency check.  This is common when a shared warm
	     * cache handle last served a richer view and a new consumer first asks
	     * for coverage minimum. */
	    if (!bobol_mesh_lod_hierarchy_info_get(
		    resident->lod, &hierarchy) ||
		hierarchy.resident_cut != residentCut)
		return lod_provider_status_result(request,
		    BOBOL_LOD_PROVIDER_ERROR,
		    "resident mesh provider could not refresh loaded hierarchy metadata");
	    struct BObolMeshLodData data;
	    if (!bobol_mesh_lod_info_get(resident->lod, &info) ||
		!bobol_mesh_lod_data_get(resident->lod, &data))
		return lod_provider_status_result(request,
		    BOBOL_LOD_PROVIDER_CACHE_MISS,
		    "resident mesh provider loaded no mesh data");
	    const int64_t generationBuildStarted = bu_gettime();
	    if (!resident->mesh->update(data, hierarchy, residentCut,
		    hierarchy.shaded_cull_backfaces ? TRUE : FALSE))
		return lod_provider_status_result(request,
		    BOBOL_LOD_PROVIDER_ERROR,
		    "resident mesh provider could not publish the retained asset");
	    generationBuildMicroseconds = std::max<int64_t>(
		0, bu_gettime() - generationBuildStarted);
	}
	if (publishedCut < residentCut) {
	    this->p->residentMeshCacheLoads.fetch_add(
		1, std::memory_order_relaxed);
	}
    } else {
	this->p->residentMeshHits.fetch_add(
	    1, std::memory_order_relaxed);
	populateInfoFromRetainedMesh();
    }
	if (producerProgress && loadNeeded)
	    producerProgress->publish(
		BOBOL_LOD_PRODUCER_STAGE_PREFIX_MATERIALIZATION,
		1, 1);
    resident->publishedResidentCut.store(
	residentCut, std::memory_order_relaxed);

    int drawCut = drawTarget;
    if (drawCut < hierarchy.min_cut)
	drawCut = hierarchy.min_cut;
    if (drawCut > residentCut)
	drawCut = residentCut;

    BObolLodResult result =
	bobol_lod_result_from_mesh_lod_info(request, info, &resident->status);
    result.request.requiredChunks = requiredChunks;
    result.resolvedCut = requestedCut;
    result.geometry.cacheKey = assetKey;
    result.geometry.activeCut = drawCut;
    if (resident->mesh && !resident->mesh->featureEdgesChecked()) {
	float *edgePoints = NULL;
	size_t edgePointCount = 0;
	if (resident->status.has_cache_key && resident->status.cache_key &&
	    bobol_mesh_lod_cache_load_feature_edges(dbip,
		resident->status.cache_key, &edgePoints, &edgePointCount)) {
	    resident->mesh->setFeatureEdgeWire(edgePoints, edgePointCount);
	    bu_free(edgePoints, "feature edge cache points");
	} else {
	    resident->mesh->setFeatureEdgeWire(NULL, 0);
	}
    }
    result.progressiveMesh = resident->mesh;
    result.residentCut = residentCut;
    result.residentAdmissionRevision =
	growthReservation.revision();
    if (chunked) {
	result.counts.clear();
	for (uint32_t chunk : requiredChunks) {
	    result.counts.faceCount +=
		hierarchy.chunks[chunk].cuts[drawCut].face_count;
	    result.counts.pointCount +=
		hierarchy.chunks[chunk].cuts[drawCut].point_count;
	}
    } else {
	result.counts.faceCount = resident->mesh->faceCount(drawCut);
	result.counts.pointCount = resident->mesh->pointCount(drawCut);
    }
    result.counts.originalPointCount = result.counts.pointCount;
    result.counts.normalCount = info.has_normals ?
	result.counts.faceCount * 3 : 0;
    result.bounds = resident->mesh->bounds();
    result.hasSnappedPoints = FALSE;
    result.hasNormals = hierarchy.has_normals ? TRUE : FALSE;
    result.shadedCullBackfaces = resident->mesh->cullBackfaces();
    const bool transientLimitReached = provider.transientMemoryLimited &&
	provider.useDeliveryCutLimit &&
	drawCut >= provider.deliveryCutLimit;
    result.terminal = drawCut >= std::max(hierarchy.min_cut,
	std::min(hierarchy.max_cut, requestedCut)) || transientLimitReached ?
	TRUE : FALSE;
    /* A representation-band admission cap is not a reason to stop walking
     * the admitted band's PoP prefix.  Publish it only on that band's
     * terminal result; treating it as an immediate resident-memory failure
     * would strand a BREP at its first coarse cut. */

    result.memoryLimited = memoryLimited || sourceLimited ||
	provider.transientMemoryLimited ||
	(provider.brepVariantMemoryLimited && result.terminal);
    if (transientLimitReached)
	result.diagnostic =
	    "view detail constrained by transient working-set limit";

    /*
     * Prepare the renderer target on this worker for every CAD consumer, not
     * only compact occurrences.  Source-wide database nodes can adopt the
     * same immutable allocation and avoid rebuilding/copying mesh vectors on
     * the GUI thread.  The vector payload remains populated for direct
     * SoBRLMeshShape clients, which are a supported custom-scene API rather
     * than part of the compact CAD occurrence route.
     */
    const int64_t preparedGeometryStarted = bu_gettime();
    if (chunked) {
	std::vector<BObolLodChunkCut> presentationCuts;
	presentationCuts.reserve(requiredChunks.size());
	for (uint32_t chunkId : requiredChunks)
	    presentationCuts.push_back({chunkId, drawCut});
	if (!resident->mesh->prepareCadPresentationLayers(
		request.drawMode, presentationCuts, request.normalStyle,
		request.normalCreaseAngle,
		result.presentationLayers))
	    return lod_provider_status_result(request,
		BOBOL_LOD_PROVIDER_ERROR,
		"resident mesh provider could not prepare spatial renderer pages");
	if (result.presentationLayers.empty()) {
	    std::vector<uint32_t> populatedChunks;
	    if (!resident->mesh->populatedChunkIdsAtCut(
		    requiredChunks, drawCut, populatedChunks) ||
		!populatedChunks.empty())
		return lod_provider_status_result(request,
		    BOBOL_LOD_PROVIDER_ERROR,
		    "resident mesh provider omitted populated spatial renderer pages");
	    /* bobol_lod_result_from_mesh_lod_info() conservatively classifies a
	     * zero-count mesh as a cache miss.  For a spatial hierarchy, however,
	     * zero view-local faces at this global cut are an exact drawable state.
	     * The retained progressive generation proves the distinction. */
	    result.providerStatus = BOBOL_LOD_PROVIDER_READY;
	    result.diagnostic =
		"view-local spatial page population is empty at the active cut";
	    result.canonicalizePayload();
	}
    } else {
	result.preparedCadGeometry =
	    resident->mesh->prepareCadGeometry(
		request.drawMode, &result.preparedCadGeometryRevision);
    }
    if (request.normalStyle == BOBOL_LOD_NORMAL_FLAT) {
	result.counts.normalCount = 0;
	result.hasNormals = FALSE;
    } else if (request.normalStyle == BOBOL_LOD_NORMAL_SMOOTH && chunked) {
	uint64_t normalCount = 0;
	for (const BObolLodPresentationLayer &layer :
		result.presentationLayers) {
	    if (!layer.geometry || !layer.geometry->shaded)
		continue;
	    const size_t count = layer.geometry->shaded->normals.size();
	    normalCount = count > UINT64_MAX - normalCount ?
		UINT64_MAX : normalCount + static_cast<uint64_t>(count);
	}
	result.counts.normalCount = normalCount;
	result.hasNormals = normalCount ? TRUE : FALSE;
    }
    preparedGeometryMicroseconds = std::max<int64_t>(
	0, bu_gettime() - preparedGeometryStarted);
    /* A capacity-limited spatial cache contains independently valid local
     * pages but not complete source coverage.  Preserve the coverage layer
     * and every page admitted by this task; replacing them with the resident
     * seed page alone would turn a recognizable whole-object preview into a
     * visibly chopped mesh at task completion. */
    if (sourceLimited && !resident->limitedSpatialLayers.empty()) {
	lod_use_limited_spatial_layers(
	    result, resident->limitedSpatialLayers);
	result.terminal = TRUE;
	result.diagnostic =
	    "bounded spatial coverage and validated pages; durable cache capacity limited";
    }
    result.presentationAdmissionCertified =
	provider.presentationAdmissionCertified;
    result.presentationAdmissionViewRevision =
	provider.presentationAdmissionViewRevision;
    result.presentationAdmissionPolicyRevision =
	provider.presentationAdmissionPolicyRevision;
    result.presentationAdmissionCut = result.geometry.activeCut;
    /* The renderer generation above is self-contained.  Keeping the cache
     * reader's cumulative arrays duplicates every point/index and previously
     * required one background compaction job per asset merely to release
     * them.  Suffix growth reads its missing ranges directly from persistent
     * storage, so eager release preserves progressive extension while making
     * first publication the final backing-storage cleanup step. */
    if (provider.shrinkAfterCopy && resident->lod)
	bobol_mesh_lod_memshrink(resident->lod);

    const size_t residentBytes = lod_resident_asset_bytes(*resident);
    const size_t backingBytes =
	bobol_mesh_lod_resident_prefix_bytes(resident->lod);
    resident->publishedBytes.store(
	residentBytes, std::memory_order_relaxed);
    resident->publishedBackingPrefixBytes.store(
	backingBytes,
	std::memory_order_relaxed);
    if (residentBytes != priorResidentBytes)
	lod_resident_mesh_revision_advance(
	    this->p->residentMeshRevision);
    lod_resident_mesh_accounting_replace(this->p,
	priorResidentBytes, residentBytes,
	priorBackingBytes, backingBytes);
    const size_t stableBytes =
	lod_resident_asset_stable_bytes(residentBytes, backingBytes);
    if (stableBytes < priorStableBytes)
	lod_resident_mesh_revision_advance(
	    this->p->residentMeshAdmissionRevision);
    /* Publish exact totals before making this reservation available to a
     * peer.  Otherwise many workers can briefly admit against the gap
     * between estimated release and exact accounting. */
    growthReservation.release();

    if (request.occurrenceKey.getLength() == 0) {
	const int64_t directPayloadStarted = bu_gettime();
	if (!resident->mesh->copyCut(result.mesh, drawCut)) {
	    return lod_provider_status_result(request,
		BOBOL_LOD_PROVIDER_ERROR,
		"resident mesh provider could not materialize direct shape payload");
	}
	directPayloadMicroseconds = std::max<int64_t>(
	    0, bu_gettime() - directPayloadStarted);
    }

    if (loadNeeded && getenv("BOBOL_DRAW_TIMING_VERBOSE"))
	bu_log("[obol-timing] resident prefix %-24s cut=%d->%d "
	       "load=%8.1f ms generation=%8.1f ms prepare=%8.1f ms "
	       "direct=%8.1f ms\n",
	       name, publishedCut, residentCut,
	       prefixLoadMicroseconds / 1000.0,
	       generationBuildMicroseconds / 1000.0,
	       preparedGeometryMicroseconds / 1000.0,
	       directPayloadMicroseconds / 1000.0);

    const char *traceFilter = getenv("BOBOL_LOD_TRACE_OBJECT");
    if (traceFilter && traceFilter[0] &&
	(strstr(name, traceFilter) ||
	 (request.objectPath.getLength() > 0 &&
	  strstr(request.objectPath.getString(), traceFilter)))) {
	bu_log("BObol resident LoD trace object=%s submitted_cut=%d "
	       "resolved_cut=%d draw_cut=%d resident_cut=%d "
	       "pixels=%.9g target_error=%.9g faces=%zu points=%zu "
	       "memory_limited=%d admission=%llu "
	       "asset_revision=%llu load=%d compact=%d terminal=%d\n",
	       name, request.requestedCut, result.resolvedCut, drawCut,
	       residentCut, request.projectedPixelDiameter,
	       request.targetPixelError,
	       result.counts.faceCount, result.counts.pointCount,
	       result.memoryLimited ? 1 : 0,
	       static_cast<unsigned long long>(
		   result.residentAdmissionRevision),
	       static_cast<unsigned long long>(resident->mesh->revision()),
	       loadNeeded ? 1 : 0, provider.compactResident ? 1 : 0,
	       result.terminal ? 1 : 0);
	if (getenv("BOBOL_LOD_TRACE_HIERARCHY")) {
	    for (int cut = hierarchy.min_cut;
		 cut <= hierarchy.max_cut; ++cut)
		bu_log("BObol resident hierarchy object=%s cut=%d "
		       "faces=%zu points=%zu object_error=%.17g%s\n",
		       name, cut, hierarchy.cuts[cut].face_count,
		       hierarchy.cuts[cut].point_count,
		       hierarchy.cuts[cut].object_error,
		       cut == hierarchy.max_cut ? " terminal" : "");
	}
    }
    return result;
}

size_t
BObolLodService::scheduleResidentMeshCompaction(
    uint64_t consumerId,
    uint64_t demandRevision,
    const std::vector<BObolLodResidentDemand> &demands,
    SbBool *planningComplete)
{
    if (planningComplete)
	*planningComplete = FALSE;
    if (!consumerId)
	return 0;

    const uint64_t residentRevisionAtEntry =
	this->p->residentMeshRevision.load(std::memory_order_relaxed);
    SbBool continuingPlan = FALSE;
    {
	std::lock_guard<std::mutex> lock(this->p->mutex);
	const auto current =
	    this->p->residentMeshConsumerDemands.find(consumerId);
	if (current != this->p->residentMeshConsumerDemands.end() &&
	    current->second.revision == demandRevision &&
	    lod_resident_consumer_snapshot_current(current->second)) {
	    if (current->second.planning) {
		continuingPlan = TRUE;
	    } else if (current->second.residentRevision != 0 &&
		current->second.residentRevision ==
		    residentRevisionAtEntry) {
		if (planningComplete)
		    *planningComplete = TRUE;
		return 0;
	    }
	}
    }

    BObolResidentMeshConsumerDemand snapshot;
    if (!continuingPlan) {
	snapshot.revision = demandRevision;
	snapshot.snapshotRevision = demandRevision;
	for (const BObolLodResidentDemand &demand : demands) {
	    if (demand.assetKey.getLength() == 0 || demand.cut < 0)
		continue;
	    BObolResidentMeshDemandValue &value =
		snapshot.assets[demand.assetKey.getString()];
	    value.cut = std::max(value.cut, demand.cut);
	    value.channelMask |= demand.channelMask & 3u;
	    std::vector<uint32_t> merged;
	    merged.reserve(value.chunkIds.size() + demand.chunkIds.size());
	    std::set_union(value.chunkIds.begin(), value.chunkIds.end(),
		demand.chunkIds.begin(), demand.chunkIds.end(),
		std::back_inserter(merged));
	    value.chunkIds.swap(merged);
	}
	snapshot.planning = TRUE;
	snapshot.planningCursor = 0;
	snapshot.planningProjectedResidentBytes =
	    lod_resident_stable_bytes(this->p);
	snapshot.planningCandidateCount = 0;
	snapshot.completedCandidateCount = 0;
	snapshot.completedPlanRevision = 0;
	snapshot.planningResidentRevision = residentRevisionAtEntry;
    }

    size_t queued = 0;
    {
	std::lock_guard<std::mutex> lock(this->p->mutex);
	BObolResidentMeshConsumerDemand &current =
	    this->p->residentMeshConsumerDemands[consumerId];
	if (demandRevision < current.revision)
	    return 0;
	if (!continuingPlan || current.revision != demandRevision ||
	    !current.planning) {
	    const bool snapshotChanged =
		!lod_resident_consumer_snapshot_current(current) ||
		current.revision != demandRevision ||
		current.assets != snapshot.assets;
	    current = std::move(snapshot);
	    current.residentRevision = 0;
	    if (snapshotChanged)
		lod_resident_demand_epoch_advance(this->p);
	}

	/* Record the complete demand while refinement is active, but wait to
	 * queue trims.  A completed provider result remains part of that active
	 * transaction until its owner drains it: its immutable geometry was built
	 * from the preceding demand and may still be rebased to the current one.
	 * Trimming the shared asset between completion and publication made the
	 * rebase validate one generation and publish another.  A subsequent stable
	 * pump observes the changed resident revision and constructs the plan from
	 * the newly installed demand. */
	if (!this->p->pending.empty() || this->p->inFlight != 0 ||
	    !this->p->results.empty())
	    return 0;

	/* Planning itself is owner-thread bookkeeping, so bound it just like
	 * result publication.  The append-only resident order makes the cursor
	 * stable while normal workers add later assets. */
	static const size_t planningQuantum = 2048;
	const size_t begin = current.planningCursor;
	const size_t end = std::min(
	    this->p->residentMeshOrder.size(),
	    begin + planningQuantum);
	for (size_t i = begin; i < end; ++i) {
	    const auto &residentEntry = this->p->residentMeshOrder[i];
	    const std::shared_ptr<BObolResidentMeshAsset> &resident =
		residentEntry.second;
	    if (!resident)
		continue;
	    const int residentCut =
		resident->publishedResidentCut.load(
		    std::memory_order_relaxed);
	    const int minimumCut =
		resident->publishedMinimumCut.load(
		    std::memory_order_relaxed);
	    const bool hasReloadableBacking =
		resident->publishedBackingPrefixBytes.load(
		    std::memory_order_relaxed) > 0;
	    if (residentCut < 0 || minimumCut < 0)
		continue;
	    BObolResidentMeshDemandValue aggregate;
	    std::map<uint32_t, int> aggregateChunkCuts;
	    SbBool demanded = FALSE;
	    for (const auto &consumer :
		    this->p->residentMeshConsumerDemands) {
		if (!lod_resident_consumer_snapshot_current(consumer.second))
		    continue;
		const auto demand =
		    consumer.second.assets.find(residentEntry.first);
		if (demand == consumer.second.assets.end())
		    continue;
		demanded = TRUE;
		aggregate.cut = std::max(
		    aggregate.cut, demand->second.cut);
		aggregate.channelMask |=
		    demand->second.channelMask;
		for (uint32_t chunkId : demand->second.chunkIds) {
		    const auto found = aggregateChunkCuts.find(chunkId);
		    if (found == aggregateChunkCuts.end())
			aggregateChunkCuts.emplace(
			    chunkId, demand->second.cut);
		    else
			found->second = std::max(
			    found->second, demand->second.cut);
		}
	    }
	    const SbBool residentMemoryPressure =
		this->p->maxResidentMeshBytes != SIZE_MAX &&
		current.planningProjectedResidentBytes >
		    this->p->maxResidentMeshBytes ? TRUE : FALSE;
	    const SbBool evict =
		!demanded && residentMemoryPressure ? TRUE : FALSE;
	    const int demandedCut = aggregate.cut < 0 ?
		minimumCut : std::max(minimumCut, aggregate.cut);
	    /* Resident geometry is also the latency cache for a later camera
	     * expansion.  Presentation demand may choose a cheaper active cut,
	     * but only actual capacity pressure authorizes shortening the shared
	     * immutable prefix.  Backing arrays remain independently reclaimable
	     * below because they can be re-read without rebuilding that prefix. */
	    const int targetCut = residentMemoryPressure ?
		demandedCut : residentCut;
	    std::vector<BObolLodChunkCut> residentChunkCuts;
	    if (resident->mesh)
		resident->mesh->residentChunkCuts(residentChunkCuts);
	    std::vector<BObolLodChunkCut> targetChunkCuts;
	    if (!residentChunkCuts.empty()) {
		if (!residentMemoryPressure) {
		    targetChunkCuts = residentChunkCuts;
		} else {
		/* A resident-memory trim is admissible only after every currently
		 * demanded page has reached its requested cut.  Provider growth owns
		 * missing pages and suffixes.  Compacting the intersection while that
		 * growth was pending produced an internally valid but non-drawable
		 * generation, which later replaced a coherent visible frame. */
		SbBool demandedWorkingSetComplete = TRUE;
		for (const auto &desired : aggregateChunkCuts) {
		    const auto residentChunk = std::lower_bound(
			residentChunkCuts.begin(), residentChunkCuts.end(),
			desired.first,
			[](const BObolLodChunkCut &entry, uint32_t id) {
			    return entry.chunkId < id;
			});
		    if (residentChunk == residentChunkCuts.end() ||
			residentChunk->chunkId != desired.first ||
			residentChunk->cut < desired.second) {
			demandedWorkingSetComplete = FALSE;
			break;
		    }
		}
		/* Compaction can only discard or shorten resident pages; a provider
		 * request performs growth.  Under pressure, preserve independently
		 * demanded pages and keep every previously seen page at a recognizable
		 * coverage floor until an entirely undemanded asset must be evicted. */
		if (!demanded) {
		    for (const BObolLodChunkCut &residentChunk :
			residentChunkCuts)
			aggregateChunkCuts[residentChunk.chunkId] = minimumCut;
		} else if (aggregateChunkCuts.empty()) {
		    /* Empty page lists are invalid for chunked consumer demands.  Fail
		     * conservatively instead of turning an integration bug into an
		     * accidental whole-leaf eviction. */
		    for (const BObolLodChunkCut &residentChunk :
			residentChunkCuts)
			aggregateChunkCuts[residentChunk.chunkId] =
			    residentChunk.cut;
		} else {
		    /* The pressure floor is intentionally richer than the mathematical
		     * minimum, whose isolated spatial cells may be slab-like rather than
		     * a recognizable whole-surface approximation. */
		    static const double pressureCoverageReferencePixels = 128.0;
		    static const double coverageTargetPixelError = 1.0;
		    int coverageFloorCut = resident->mesh->cutForScreenError(
			pressureCoverageReferencePixels,
			coverageTargetPixelError);
		    coverageFloorCut = std::max(minimumCut,
			coverageFloorCut < 0 ? minimumCut : coverageFloorCut);
		    for (const BObolLodChunkCut &residentChunk :
			residentChunkCuts) {
			const int retainedCut =
			    std::min(residentChunk.cut, coverageFloorCut);
			aggregateChunkCuts.emplace(
			    residentChunk.chunkId, retainedCut);
		    }
		}
		for (const auto &desired : aggregateChunkCuts) {
		    const auto residentChunk = std::lower_bound(
			residentChunkCuts.begin(), residentChunkCuts.end(),
			desired.first,
			[](const BObolLodChunkCut &entry, uint32_t id) {
			    return entry.chunkId < id;
			});
		    if (residentChunk == residentChunkCuts.end() ||
			residentChunk->chunkId != desired.first)
			continue;
		    BObolLodCounts population;
		    const std::vector<uint32_t> oneChunk = {desired.first};
		    int desiredCut = std::max(minimumCut, desired.second);
		    /* A page may begin after the hierarchy-wide minimum.  Its
		     * coverage floor is the first populated cut, not necessarily
		     * minimumCut. */
		    while (desiredCut <= residentChunk->cut &&
			resident->mesh->hierarchyCountsForChunksAtCut(
			    oneChunk, desiredCut, FALSE, &population) &&
			!population.faceCount)
			desiredCut++;
		    if (desiredCut > residentChunk->cut ||
			!resident->mesh->hierarchyCountsForChunksAtCut(
			    oneChunk, desiredCut, FALSE, &population) ||
			!population.faceCount) {
			/* Keep the page identity and its prior prefix.  A page which
			 * contributes no faces at this common cut is still part of the
			 * coherent spatial working set and may begin at a later cut. */
			targetChunkCuts.push_back(*residentChunk);
			continue;
		    }
		    targetChunkCuts.push_back({desired.first,
			std::min(residentChunk->cut, desiredCut)});
		}
		if (!demandedWorkingSetComplete)
		    targetChunkCuts = residentChunkCuts;
		/* An empty retained set cannot form a drawable immutable generation;
		 * visibility withdrawal should remove the demand instead. */
		if (targetChunkCuts.empty())
		    targetChunkCuts = residentChunkCuts;
		}
	    }
	    const SbBool workingSetChanged = !residentChunkCuts.empty() ?
		residentChunkCuts != targetChunkCuts : targetCut < residentCut;
	    if (getenv("BOBOL_LOD_TRACE_COMPACTION")) {
		BObolLodCounts demandedCounts;
		std::vector<uint32_t> targetChunks;
		targetChunks.reserve(aggregateChunkCuts.size());
		for (const auto &entry : aggregateChunkCuts)
		    targetChunks.push_back(entry.first);
		const SbBool counted = resident->mesh &&
		    !targetChunks.empty() ?
		    resident->mesh->hierarchyCountsForChunksAtCut(
			targetChunks, targetCut, FALSE,
			&demandedCounts) : FALSE;
		bu_log("BObol resident compaction plan asset=%s "
		       "demand_revision=%llu demanded=%d cut=%d "
		       "demand_chunks=%zu resident_chunks=%zu "
		       "target_chunks=%zu faces=%zu counted=%d changed=%d\n",
		       residentEntry.first.c_str(),
		       static_cast<unsigned long long>(demandRevision),
		       demanded ? 1 : 0, targetCut,
		       aggregateChunkCuts.size(), residentChunkCuts.size(),
		       targetChunkCuts.size(), demandedCounts.faceCount,
		       counted ? 1 : 0, workingSetChanged ? 1 : 0);
	    }
	    if (!evict && !workingSetChanged &&
		targetCut >= residentCut && !hasReloadableBacking) {
		this->p->residentMeshCompactionTargets.erase(
		    residentEntry.first);
		continue;
	    }
	    if (current.planningCandidateCount != SIZE_MAX)
		current.planningCandidateCount++;
	    BObolResidentMeshCompactionTarget &target =
		this->p->residentMeshCompactionTargets[
		    residentEntry.first];
	    target.cut = targetCut;
	    target.channelMask = aggregate.channelMask;
	    target.chunkCuts = std::move(targetChunkCuts);
	    target.evict = evict;
	    target.useRevision = resident->useRevision.load(
		std::memory_order_relaxed);
	    target.demandEpoch = this->p->residentMeshDemandEpoch;
	    target.revision = bobol_nonzero_identity_take(
		this->p->nextResidentMeshCompactionTargetRevision);
	    if (!this->p->residentMeshCompactionQueuedAssets.insert(
		    residentEntry.first).second)
		continue;
	    if (evict) {
		const size_t bytes = resident->publishedBytes.load(
		    std::memory_order_relaxed);
		const size_t backing =
		    resident->publishedBackingPrefixBytes.load(
			std::memory_order_relaxed);
		const size_t stableBytes =
		    backing >= bytes ? 0 : bytes - backing;
		current.planningProjectedResidentBytes =
		    stableBytes >=
			    current.planningProjectedResidentBytes ?
			0 : current.planningProjectedResidentBytes -
			    stableBytes;
	    }
	    BObolResidentMeshCompactionWork work;
	    work.assetKey = residentEntry.first;
	    work.resident = resident;
	    this->p->residentMeshCompactionWork.push_back(
		std::move(work));
	    queued++;
	}
	current.planningCursor = end;
	if (end >= this->p->residentMeshOrder.size()) {
	    current.planning = FALSE;
	    current.residentRevision = current.planningResidentRevision;
	    current.completedCandidateCount = current.planningCandidateCount;
	    current.completedPlanRevision = current.revision;
	    if (planningComplete)
		*planningComplete = TRUE;
	}
    }
    if (queued)
	this->p->workerCv.notify_all();
    return queued;
}

size_t
BObolLodService::drainResidentMeshCompactions(
    uint64_t consumerId,
    std::vector<BObolLodResidentCompaction> &results,
    size_t maxResults)
{
    if (!consumerId)
	return 0;
    std::lock_guard<std::mutex> lock(this->p->mutex);
    const auto found =
	this->p->residentMeshCompactionResults.find(consumerId);
    if (found == this->p->residentMeshCompactionResults.end())
	return 0;
    std::deque<BObolLodResidentCompaction> &queued = found->second;
    const size_t count = maxResults ?
	std::min(maxResults, queued.size()) : queued.size();
    results.reserve(results.size() + count);
    for (size_t i = 0; i < count; ++i) {
	results.push_back(std::move(queued.front()));
	queued.pop_front();
    }
    this->p->residentMeshCompactionResultCount =
	count >= this->p->residentMeshCompactionResultCount ?
	0 : this->p->residentMeshCompactionResultCount - count;
    if (queued.empty())
	this->p->residentMeshCompactionResults.erase(found);
    this->p->workerCv.notify_all();
    return count;
}

void
BObolLodService::invalidateResidentMeshConsumer(uint64_t consumerId)
{
    if (!consumerId)
	return;
    std::lock_guard<std::mutex> lock(this->p->mutex);
    const auto consumer =
	this->p->residentMeshConsumerDemands.find(consumerId);
    if (consumer == this->p->residentMeshConsumerDemands.end() ||
	!lod_resident_consumer_snapshot_current(consumer->second))
	return;

    consumer->second.snapshotRevision = 0;
    consumer->second.residentRevision = 0;
    consumer->second.planning = FALSE;
    consumer->second.planningCursor = 0;
    consumer->second.planningProjectedResidentBytes = 0;
    consumer->second.planningCandidateCount = 0;
    consumer->second.completedCandidateCount = 0;
    consumer->second.completedPlanRevision = 0;
    consumer->second.planningResidentRevision = 0;
    lod_resident_demand_epoch_advance(this->p);
    lod_discard_resident_compaction_results_unlocked(this->p, consumerId);
    this->p->workerCv.notify_all();
}

void
BObolLodService::noteResidentMeshUse(const BObolLodCacheKey &assetKey)
{
    if (!assetKey.isValid())
	return;
    std::lock_guard<std::mutex> lock(this->p->mutex);
    const auto found = this->p->residentMeshes.find(
	assetKey.value.getString());
    if (found == this->p->residentMeshes.end() || !found->second)
	return;
    (void)bobol_atomic_identity_advance(found->second->useRevision);
}

void
BObolLodService::releaseResidentMeshConsumer(uint64_t consumerId)
{
    if (!consumerId)
	return;
    std::lock_guard<std::mutex> lock(this->p->mutex);
    if (this->p->residentMeshConsumerDemands.erase(consumerId))
	lod_resident_demand_epoch_advance(this->p);
    lod_discard_resident_compaction_results_unlocked(this->p, consumerId);
    this->p->workerCv.notify_all();
}


// Local Variables:
// tab-width: 8
// mode: C++
// c-basic-offset: 4
// indent-tabs-mode: t
// c-file-style: "stroustrup"
// End:
// ex: shiftwidth=4 tabstop=8
