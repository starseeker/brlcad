/*                L O D _ S E R V I C E . C P P
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 */

#include "common.h"
#include "lod_service_private.h"

struct BObolGlobalWorkingSetGovernor {
    BObolGlobalWorkingSetGovernor(void) :
	limit(lod_default_working_set_limit()),
	activeBytes(0),
	activeTasks(0),
	peakBytes(0),
	peakTasks(0)
    {
    }

    std::mutex mutex;
    std::condition_variable cv;
    size_t limit;
    size_t activeBytes;
    size_t activeTasks;
    size_t peakBytes;
    size_t peakTasks;
};

static BObolGlobalWorkingSetGovernor &
lod_global_working_set_governor(void)
{
    static BObolGlobalWorkingSetGovernor governor;
    return governor;
}

SbBool
bobol_lod_working_set_acquire(size_t estimatedBytes)
{
    if (!estimatedBytes)
	return TRUE;
    BObolGlobalWorkingSetGovernor &governor =
	lod_global_working_set_governor();
    std::unique_lock<std::mutex> lock(governor.mutex);
    if (governor.limit != SIZE_MAX && estimatedBytes > governor.limit)
	return FALSE;
    governor.cv.wait(lock, [&]() {
	if (governor.limit == SIZE_MAX)
	    return true;
	const size_t occupied = std::min(governor.activeBytes,
	    governor.limit);
	return estimatedBytes <= governor.limit - occupied;
    });
    governor.activeBytes =
	estimatedBytes > SIZE_MAX - governor.activeBytes ?
	SIZE_MAX : governor.activeBytes + estimatedBytes;
    governor.activeTasks++;
    governor.peakBytes = std::max(governor.peakBytes,
	governor.activeBytes);
    governor.peakTasks = std::max(governor.peakTasks,
	governor.activeTasks);
    return TRUE;
}

void
bobol_lod_working_set_release(size_t estimatedBytes)
{
    if (!estimatedBytes)
	return;
    BObolGlobalWorkingSetGovernor &governor =
	lod_global_working_set_governor();
    {
	std::lock_guard<std::mutex> lock(governor.mutex);
	governor.activeBytes =
	    estimatedBytes >= governor.activeBytes ?
	    0 : governor.activeBytes - estimatedBytes;
	if (governor.activeTasks > 0)
	    governor.activeTasks--;
    }
    governor.cv.notify_all();
}

size_t
bobol_lod_working_set_global_limit(void)
{
    BObolGlobalWorkingSetGovernor &governor =
	lod_global_working_set_governor();
    std::lock_guard<std::mutex> lock(governor.mutex);
    return governor.limit;
}

size_t
bobol_lod_working_set_global_active_bytes(void)
{
    BObolGlobalWorkingSetGovernor &governor =
	lod_global_working_set_governor();
    std::lock_guard<std::mutex> lock(governor.mutex);
    return governor.activeBytes;
}

size_t
bobol_lod_working_set_global_peak_bytes(void)
{
    BObolGlobalWorkingSetGovernor &governor =
	lod_global_working_set_governor();
    std::lock_guard<std::mutex> lock(governor.mutex);
    return governor.peakBytes;
}

size_t
bobol_lod_working_set_global_active_tasks(void)
{
    BObolGlobalWorkingSetGovernor &governor =
	lod_global_working_set_governor();
    std::lock_guard<std::mutex> lock(governor.mutex);
    return governor.activeTasks;
}

size_t
bobol_lod_working_set_global_peak_tasks(void)
{
    BObolGlobalWorkingSetGovernor &governor =
	lod_global_working_set_governor();
    std::lock_guard<std::mutex> lock(governor.mutex);
    return governor.peakTasks;
}

static SbBool
lod_generation_cancelled_unlocked(const BObolLodServicePrivate *p,
				  uint64_t generation)
{
    return p->cancelledGenerations.find(generation) !=
	   p->cancelledGenerations.end() ? TRUE : FALSE;
}

static void
lod_prune_cancelled_generations_unlocked(BObolLodServicePrivate *p)
{
    static const size_t maxHistory = 1024;
    if (!p || p->cancelledGenerationOrder.size() <= maxHistory)
	return;
    for (auto it = p->cancelledGenerationOrder.begin();
	it != p->cancelledGenerationOrder.end() &&
	p->cancelledGenerationOrder.size() > maxHistory;) {
	if (p->generationTaskCounts.find(*it) !=
	    p->generationTaskCounts.end()) {
	    ++it;
	    continue;
	}
	p->cancelledGenerations.erase(*it);
	it = p->cancelledGenerationOrder.erase(it);
    }
}

static void
lod_generation_task_finished_unlocked(BObolLodServicePrivate *p,
	uint64_t generation)
{
    auto found = p->generationTaskCounts.find(generation);
    if (found != p->generationTaskCounts.end()) {
	if (found->second > 1)
	    found->second--;
	else
	    p->generationTaskCounts.erase(found);
    }
    lod_prune_cancelled_generations_unlocked(p);
}

static void
lod_generation_count_add_unlocked(
    std::unordered_map<uint64_t, size_t> &counts, uint64_t generation)
{
    counts[generation]++;
}

static void
lod_generation_pending_time_add_unlocked(BObolLodServicePrivate *p,
	uint64_t generation, int64_t submittedMicroseconds)
{
    if (!p || !generation || submittedMicroseconds <= 0)
	return;
    p->generationPendingTaskTimes[generation].insert(
	submittedMicroseconds);
}

static void
lod_generation_pending_time_remove_unlocked(BObolLodServicePrivate *p,
	uint64_t generation, int64_t submittedMicroseconds)
{
    if (!p || !generation || submittedMicroseconds <= 0)
	return;
    auto generationTimes = p->generationPendingTaskTimes.find(generation);
    if (generationTimes == p->generationPendingTaskTimes.end())
	return;
    const auto timestamp = generationTimes->second.find(
	submittedMicroseconds);
    if (timestamp != generationTimes->second.end())
	generationTimes->second.erase(timestamp);
    if (generationTimes->second.empty())
	p->generationPendingTaskTimes.erase(generationTimes);
}

static void
lod_generation_count_remove_unlocked(
    std::unordered_map<uint64_t, size_t> &counts, uint64_t generation)
{
    const auto found = counts.find(generation);
    if (found == counts.end())
	return;
    if (found->second > 1)
	found->second--;
    else
	counts.erase(found);
}

size_t
lod_generation_count_unlocked(
    const std::unordered_map<uint64_t, size_t> &counts,
    uint64_t generation)
{
    const auto found = counts.find(generation);
    return found == counts.end() ? 0 : found->second;
}

static SbBool
lod_request_has_identity(const BObolLodRequest &request)
{
    return request.databaseId.getLength() > 0 ||
	   request.objectPath.getLength() > 0 ||
	   request.objectName.getLength() > 0 ||
	   request.sourceRevision != 0 ||
	   request.sourceContentHash != 0 ? TRUE : FALSE;
}

SbString
lod_request_active_key(const BObolLodRequest &request)
{
    /* Camera and policy epochs identify demand observations, not geometry.
     * Coalesce all in-flight levels for one occurrence.  Resident PoP growth
     * is serialized by asset, so queuing levels 10, 11, and 12 during a wheel
     * burst cannot execute useful work in parallel; it only loads obsolete
     * prefixes, publishes stale results, and consumes working-set slots.  A
     * completion wakes the bounded planner, which then submits the newest
     * demand if the resident high-water mark is still insufficient.
     *
     * Compact occurrences remain distinct consumers.  For an explicitly
     * asset-coalesced request, the owner-thread planner binds siblings from
     * the published resident asset (or submits their still-missing spatial
     * pages) after this producer completes.  This serializes expensive cold
     * hierarchy construction without conflating occurrence presentation. */
    SbString key = bobol_lod_geometry_cache_key(request).value;
    if (request.occurrenceKey.getLength() > 0 &&
	!request.coalesceAssetProducer) {
	key += "|occurrence=";
	key += request.occurrenceKey;
    }
    /*
     * Two live database sources may legitimately request the same database
     * occurrence.  Results are delivered back to a sourceRoutingId, so
     * treating those requests as one active task would strand one source.
     */
    if (request.sourceRoutingId != 0) {
	key += "|route=";
	key += SbString(std::to_string(request.sourceRoutingId.value()).c_str());
    }
    if (request.sourcePopulationEpoch != 0) {
	key += "|population=";
	key += SbString(std::to_string(
	    request.sourcePopulationEpoch.value()).c_str());
    }
    return key;
}

/* Set by the worker around one realize() call.  Direct provider invocations
 * leave these zero and are correctly reported as having no scheduler wait. */
static thread_local int64_t lod_task_submitted_microseconds = 0;
static thread_local int64_t lod_task_started_microseconds = 0;

std::shared_ptr<BObolLodProducerProgressRecord>
lod_producer_progress_begin(BObolLodServicePrivate *p,
	uint64_t generation, const BObolLodRequest &request)
{
    if (!p || !generation)
	return std::shared_ptr<BObolLodProducerProgressRecord>();
    try {
	std::shared_ptr<BObolLodProducerProgressRecord> record =
	    std::make_shared<BObolLodProducerProgressRecord>();
	record->ownerGeneration = generation;
	record->activeKey = lod_request_active_key(request).getString();
	const int64_t now = std::max<int64_t>(1, bu_gettime());
	record->taskStartedMicroseconds =
	    lod_task_started_microseconds > 0 ?
		lod_task_started_microseconds : now;
	record->queueWaitMicroseconds =
	    lod_task_submitted_microseconds > 0 &&
	    record->taskStartedMicroseconds > lod_task_submitted_microseconds ?
		static_cast<uint64_t>(record->taskStartedMicroseconds -
		    lod_task_submitted_microseconds) : 0;
	record->sourceFaceCount = request.sourceCounts.faceCount;
	record->sourcePointCount = request.sourceCounts.pointCount;
	record->sourceByteCount = request.sourceCounts.byteCount;
	record->publish(BOBOL_LOD_PRODUCER_STAGE_ASSET_SERIALIZATION, 0, 0);
	std::lock_guard<std::mutex> lock(p->producerProgressMutex);
	const uint64_t id = bobol_nonzero_identity_take(
	    p->nextProducerProgressId);
	p->producerProgress.emplace(id, record);
	return record;
    } catch (const std::bad_alloc &) {
	/* Diagnostics must never make an otherwise admissible mesh fail. */
	return std::shared_ptr<BObolLodProducerProgressRecord>();
    }
}

/* Public stage values are stable diagnostics, not an execution-order
 * encoding.  Later stages were appended for ABI compatibility, so rank them
 * by execution order when choosing the one stage summarized by a progress
 * bar. */
int
lod_producer_stage_display_priority(int stage)
{
    switch (stage) {
	case BOBOL_LOD_PRODUCER_STAGE_ASSET_SERIALIZATION: return 0;
	case BOBOL_LOD_PRODUCER_STAGE_CACHE_LOOKUP: return 1;
	case BOBOL_LOD_PRODUCER_STAGE_SOURCE_PREPARATION: return 2;
	case BOBOL_LOD_PRODUCER_STAGE_BOUNDS_ANALYSIS: return 3;
	case BOBOL_LOD_PRODUCER_STAGE_COVERAGE_PREVIEW: return 4;
	case BOBOL_LOD_PRODUCER_STAGE_SOURCE_HASHING: return 5;
	case BOBOL_LOD_PRODUCER_STAGE_FACE_CLASSIFICATION: return 6;
	case BOBOL_LOD_PRODUCER_STAGE_PREFIX_MATERIALIZATION: return 7;
	case BOBOL_LOD_PRODUCER_STAGE_SPATIAL_CONSTRUCTION: return 8;
	case BOBOL_LOD_PRODUCER_STAGE_CACHE_PERSISTENCE: return 9;
	default: return INT_MAX;
    }
}

static void
lod_producer_progress_prune(BObolLodServicePrivate *p)
{
    if (!p)
	return;
    std::lock_guard<std::mutex> lock(p->producerProgressMutex);
    for (auto it = p->producerProgress.begin();
	 it != p->producerProgress.end();) {
	if (!it->second ||
	    !it->second->active.load(std::memory_order_acquire))
	    it = p->producerProgress.erase(it);
	else
	    ++it;
    }
}

static SbBool
lod_active_request_key_recorded_unlocked(const BObolLodServicePrivate *p,
	const SbString &key)
{
    if (!p || key.getLength() == 0)
	return FALSE;

    return p->activeRequestKeyCounts.find(key.getString()) !=
	   p->activeRequestKeyCounts.end() ? TRUE : FALSE;
}

BObolSharedProducer *
lod_shared_producer_unlocked(BObolLodServicePrivate *p,
	const SbString &key)
{
    if (!p || key.getLength() == 0)
	return NULL;
    const auto found = p->sharedProducers.find(key.getString());
    return found == p->sharedProducers.end() ? NULL : &found->second;
}

const BObolSharedProducer *
lod_shared_producer_unlocked(const BObolLodServicePrivate *p,
	const SbString &key)
{
    if (!p || key.getLength() == 0)
	return NULL;
    const auto found = p->sharedProducers.find(key.getString());
    return found == p->sharedProducers.end() ? NULL : &found->second;
}

static SbBool
lod_request_demand_is_older(const BObolLodRequest &candidate,
	const BObolLodRequest &current)
{
    return candidate.databaseRevision < current.databaseRevision ||
	candidate.sourceRevision < current.sourceRevision ||
	candidate.viewRevision < current.viewRevision ||
	(candidate.viewRevision == current.viewRevision &&
	 candidate.policyRevision < current.policyRevision) ? TRUE : FALSE;
}

static SbBool
lod_shared_producer_record_lease_unlocked(BObolLodServicePrivate *p,
	const SbString &key, const BObolLodRequest &request,
	uint64_t generation, SbBool *replayReady)
{
    BObolSharedProducer *producer = lod_shared_producer_unlocked(p, key);
    if (!producer)
	return FALSE;
    if (!generation)
	generation = producer->producerGeneration;
    if (!generation || lod_generation_cancelled_unlocked(p, generation))
	return FALSE;

    auto found = producer->leases.find(generation);
    if (found == producer->leases.end() &&
	producer->state == BObolSharedProducerState::RESULT &&
	!p->queuedResultRequestKeyCounts.count(key.getString())) {
	/* Remaining leases carry replay notices for work that has already
	 * finished. An arrival after the payload was drained needs a task
	 * that can service its own demand. */
	return FALSE;
    }
    if (found != producer->leases.end() &&
	lod_request_demand_is_older(request, found->second.demand))
	return TRUE;

    /* One generation owns one producer payload.  Other occurrences of the
     * same asset are consumers which the next owner-thread pass binds from
     * that resident asset; they must not steal the producer's result slot.
     * The same occurrence, however, may be revisited under a newer camera or
     * policy epoch while the task is still queued, and that demand must
     * replace its obsolete predecessor. */
    if (found != producer->leases.end() &&
	request.occurrenceKey != found->second.demand.occurrenceKey)
	return TRUE;

    if (found == producer->leases.end()) {
	BObolSharedProducerLease lease;
	lease.demand = request;
	found = producer->leases.emplace(generation, std::move(lease)).first;
    } else {
	const SbBool demandChanged = !bobol_lod_request_keys_equal(
	    request, found->second.demand);
	found->second.demand = request;
	/* A queued payload was stamped for the earlier demand.  Preserve it
	 * for ordinary stale-result accounting and add a current replay edge. */
	if (demandChanged && producer->publication)
	    found->second.deliveredPublication = producer->publication - 1;
    }

    if (generation == producer->producerGeneration)
	p->latestActiveRequests[key.getString()] = request;
    if (replayReady && producer->publication &&
	found->second.deliveredPublication < producer->publication)
	*replayReady = TRUE;
    return TRUE;
}

static SbBool
lod_shared_producer_has_leases_unlocked(
	const BObolLodServicePrivate *p, const BObolLodRequest &request)
{
    if (!request.coalesceAssetProducer)
	return FALSE;
    const BObolSharedProducer *producer = lod_shared_producer_unlocked(
	p, lod_request_active_key(request));
    return producer && !producer->leases.empty() ? TRUE : FALSE;
}

SbBool
lod_producer_cancelled_unlocked(const BObolLodServicePrivate *p,
	uint64_t generation, const BObolLodRequest &request)
{
    if (lod_shared_producer_has_leases_unlocked(p, request))
	return FALSE;
    return lod_generation_cancelled_unlocked(p, generation);
}

static SbBool
lod_producer_cancelled_or_stopping(BObolLodServicePrivate *p,
	uint64_t generation, const BObolLodRequest &request)
{
    std::lock_guard<std::mutex> lock(p->mutex);
    return p->stopping ||
	lod_producer_cancelled_unlocked(p, generation, request) ? TRUE : FALSE;
}

static SbBool
lod_request_key_recorded_unlocked(const BObolLodServicePrivate *p,
	const SbString &key)
{
    if (lod_active_request_key_recorded_unlocked(p, key))
	return TRUE;
    if (!p || key.getLength() == 0)
	return FALSE;
    const BObolSharedProducer *producer =
	lod_shared_producer_unlocked(p, key);
    if (producer && producer->state == BObolSharedProducerState::BUILDING &&
	!producer->leases.empty())
	return TRUE;
    return p->queuedResultRequestKeyCounts.find(key.getString()) !=
	p->queuedResultRequestKeyCounts.end() ? TRUE : FALSE;
}

static void
lod_active_request_key_remove_unlocked(BObolLodServicePrivate *p,
				       const SbString &key)
{
    if (!p || key.getLength() == 0)
	return;

    auto found = p->activeRequestKeyCounts.find(key.getString());
    if (found == p->activeRequestKeyCounts.end())
	return;
    if (found->second > 1)
	found->second--;
    else {
	p->activeRequestKeyCounts.erase(found);
	p->latestActiveRequests.erase(key.getString());
    }
}

static SbBool
lod_update_active_request_demand_unlocked(BObolLodServicePrivate *p,
	const SbString &key, const BObolLodRequest &request,
	uint64_t generation, SbBool *replayReady = NULL)
{
    if (!p || key.getLength() == 0)
	return FALSE;
    if (lod_shared_producer_record_lease_unlocked(
	    p, key, request, generation, replayReady))
	return TRUE;
    if (p->activeRequestKeyCounts.find(key.getString()) ==
	p->activeRequestKeyCounts.end())
	return FALSE;

    auto found = p->latestActiveRequests.find(key.getString());
    if (found == p->latestActiveRequests.end()) {
	p->latestActiveRequests.emplace(key.getString(), request);
	return TRUE;
    }
    const BObolLodRequest &current = found->second;
    if (lod_request_demand_is_older(request, current))
	return TRUE;
    found->second = request;
    return TRUE;
}

static void
lod_queued_result_request_key_add_unlocked(BObolLodServicePrivate *p,
	const BObolLodRequest &request)
{
    if (!p)
	return;
    const SbString key = lod_request_active_key(request);
    if (key.getLength() > 0)
	p->queuedResultRequestKeyCounts[key.getString()]++;
}

static void
lod_queued_result_request_key_remove_unlocked(BObolLodServicePrivate *p,
	const BObolLodRequest &request)
{
    if (!p)
	return;
    const SbString key = lod_request_active_key(request);
    if (key.getLength() == 0)
	return;
    auto found = p->queuedResultRequestKeyCounts.find(key.getString());
    if (found == p->queuedResultRequestKeyCounts.end())
	return;
    if (found->second > 1)
	found->second--;
    else
	p->queuedResultRequestKeyCounts.erase(found);
}

static BObolLodResult
lod_service_status_result(const BObolLodTask &task, int status,
			  const char *diagnostic)
{
    BObolLodResult result;

    result.generation = task.generation;
    result.request = task.request;
    result.cacheKey = bobol_lod_cache_key(task.request);
    result.qualityTier = task.request.qualityTier;
    result.providerStatus = status;
    result.terminal = TRUE;
    result.diagnostic = diagnostic ? diagnostic : "";
    if (status == BOBOL_LOD_PROVIDER_CANCELLED ||
	status == BOBOL_LOD_PROVIDER_STALE ||
	status == BOBOL_LOD_PROVIDER_SUPERSEDED)
	result.stale = TRUE;

    return result;
}

static void
lod_delayed_task_count_add(BObolLodServicePrivate *p,
	uint64_t generation, int delta)
{
    std::lock_guard<std::mutex> lock(p->mutex);

    if (delta > 0) {
	p->delayedTasks += (size_t)delta;
	lod_generation_count_add_unlocked(
	    p->generationDelayedTaskCounts, generation);
	return;
    }

    size_t decrement = (size_t)(-delta);
    p->delayedTasks = decrement > p->delayedTasks ?
		      0 : p->delayedTasks - decrement;
    lod_generation_count_remove_unlocked(
	p->generationDelayedTaskCounts, generation);
}

static SbBool
lod_wait_for_debug_delay(BObolLodServicePrivate *p,
			 const BObolLodTask &task)
{
    if (task.debugDelayMilliseconds == 0)
	return TRUE;

    lod_delayed_task_count_add(p, task.generation, 1);

    uint32_t remaining = task.debugDelayMilliseconds;
    while (remaining > 0) {
	if (lod_producer_cancelled_or_stopping(
		p, task.generation, task.request)) {
	    lod_delayed_task_count_add(p, task.generation, -1);
	    return FALSE;
	}

	uint32_t slice = remaining > 10 ? 10 : remaining;
	std::this_thread::sleep_for(std::chrono::milliseconds(slice));
	remaining -= slice;
    }

    lod_delayed_task_count_add(p, task.generation, -1);
    return !lod_producer_cancelled_or_stopping(
	p, task.generation, task.request);
}

static void
lod_normalize_result(BObolLodResult &result,
	const BObolLodRequest &expectedRequest)
{
    if (!result.cacheKey.isValid()) {
	if (lod_request_has_identity(result.request)) {
	    result.cacheKey = bobol_lod_cache_key(result.request);
	} else {
	    result.request = expectedRequest;
	    result.cacheKey = bobol_lod_cache_key(expectedRequest);
	}
    }

    if (!lod_request_has_identity(result.request))
	result.request = expectedRequest;

    if (!bobol_lod_result_matches_request(result, expectedRequest)) {
	result.providerStatus = BOBOL_LOD_PROVIDER_SUPERSEDED;
	result.stale = TRUE;
	result.terminal = TRUE;
	if (result.diagnostic.getLength() == 0)
	    result.diagnostic = "LoD task was superseded by current demand";
    }
    result.canonicalizePayload();
}

SbBool
lod_task_dependencies_ready(const BObolLodServicePrivate *p,
			    const BObolLodTask &task)
{
    if (lod_producer_cancelled_unlocked(
	    p, task.generation, task.request))
	return TRUE;

    for (size_t i = 0; i < task.dependencies.size(); i++) {
	if (p->completed.find(task.dependencies[i]) == p->completed.end())
	    return FALSE;
    }

    return TRUE;
}

static size_t
lod_task_estimated_working_set_bytes(const BObolLodTask &task)
{
    if (task.estimatedWorkingSetBytes)
	return task.estimatedWorkingSetBytes;
    const BObolLodCounts &counts = task.request.sourceCounts;
    size_t estimate = static_cast<size_t>(std::min<uint64_t>(
	counts.byteCount, static_cast<uint64_t>(SIZE_MAX)));
    const auto addScaled = [&estimate](uint64_t count, size_t scale) {
	if (!count || estimate == SIZE_MAX)
	    return;
	if (count > static_cast<uint64_t>(SIZE_MAX / scale) ||
	    static_cast<size_t>(count) * scale > SIZE_MAX - estimate)
	    estimate = SIZE_MAX;
	else
	    estimate += static_cast<size_t>(count) * scale;
    };
    /* PoP construction temporarily owns source arrays, sorted topology
     * records, cumulative prefixes, and publication buffers.  These
     * deliberately conservative coefficients are scheduling reservations,
     * not resident-size accounting. */
    addScaled(counts.faceCount, 192);
    addScaled(counts.pointCount, 128);
    return estimate;
}

/* librt's database import API reports allocation failure with bu_bomb.  That
 * is appropriate for its historical synchronous callers, but a background
 * display worker must never cross that boundary when an explicit address-space
 * cap has already made the conservative import estimate impossible. */
bool
lod_raw_import_fits_address_space(const BObolLodRequest &request)
{
#if !defined(__linux__)
    (void)request;
    return true;
#else
    struct rlimit limit;
    if (getrlimit(RLIMIT_AS, &limit) != 0 ||
	limit.rlim_cur == RLIM_INFINITY)
	return true;

    const long pageSize = sysconf(_SC_PAGESIZE);
    if (pageSize <= 0)
	return false;
    FILE *statm = fopen("/proc/self/statm", "r");
    if (!statm)
	return false;
    unsigned long long pages = 0;
    const int read = fscanf(statm, "%llu", &pages);
    fclose(statm);
    if (read != 1 || pages >
	static_cast<unsigned long long>(SIZE_MAX / pageSize))
	return false;
    const size_t used = static_cast<size_t>(pages) *
	static_cast<size_t>(pageSize);
    const size_t cap = limit.rlim_cur > SIZE_MAX ? SIZE_MAX :
	static_cast<size_t>(limit.rlim_cur);
    if (used >= cap)
	return false;

    BObolLodTask estimateTask;
    estimateTask.request = request;
    const size_t estimate = lod_task_estimated_working_set_bytes(estimateTask);
    const size_t remaining = cap - used;
    /* Import holds source arrays beside topology and output state.  Retain
     * half of the remaining address space for librt, GUI, and renderer state. */
    return estimate <= remaining / 2;
#endif
}

SbBool
bobol_lod_spatial_source_enabled(const BObolLodRequest &request,
	size_t workingSetLimit)
{
    const char *requested = getenv("BOBOL_LOD_SPATIAL_LEAVES");
    if (requested && requested[0])
	return BU_STR_EQUAL(requested, "0") ? FALSE : TRUE;
    if (workingSetLimit == SIZE_MAX)
	return FALSE;
    BObolLodTask estimateTask;
    estimateTask.request = request;
    return lod_task_estimated_working_set_bytes(estimateTask) >
	workingSetLimit ? TRUE : FALSE;
}

size_t
bobol_lod_spatial_task_working_set_bytes(void)
{
    /* One 64K-face page owns bounded local vertex maps, cumulative page
     * arrays, immutable publication geometry, and at most 64 MiB of live
     * cache spill.  Reserve substantial allocator/hash-table headroom while
     * remaining well below the ordinary 1 GiB service ceiling. */
    static const size_t bytes = 256ULL * 1024ULL * 1024ULL;
    return bytes;
}

SbBool
lod_task_working_set_available(const BObolLodServicePrivate *p,
	const BObolLodTask &task)
{
    if (!p || p->maxActiveWorkingSetBytes == SIZE_MAX)
	return TRUE;
    const size_t estimate = lod_task_estimated_working_set_bytes(task);
    if (!estimate)
	return TRUE;
    /* Let an oversized task reach the worker only so it can publish the
     * bounded terminal constraint there.  The worker must not invoke its
     * provider or charge an impossible reservation. */
    if (p->activeWorkingSetBytes == 0)
	return TRUE;
    const size_t occupied = std::min(
	p->activeWorkingSetBytes, p->maxActiveWorkingSetBytes);
    return estimate <= p->maxActiveWorkingSetBytes - occupied ? TRUE : FALSE;
}

static void
lod_pending_quality_remove(BObolLodServicePrivate *p, int qualityTier)
{
    const auto found = p->pendingQualityCounts.find(qualityTier);
    if (found == p->pendingQualityCounts.end())
	return;
    if (found->second > 1)
	--found->second;
    else
	p->pendingQualityCounts.erase(found);
}

static void
lod_pending_dispatch_remove(BObolLodServicePrivate *p, int dispatchClass)
{
    const auto found = p->pendingDispatchCounts.find(dispatchClass);
    if (found == p->pendingDispatchCounts.end())
	return;
    if (found->second > 1)
	--found->second;
    else
	p->pendingDispatchCounts.erase(found);
}

static std::deque<BObolLodWorkItem>::iterator
lod_find_ready_task(BObolLodServicePrivate *p)
{
    /* First-visible previews are latency work: let them pass queued ordinary
     * refinement without changing request identity or pretending they are a
     * coarser quality tier.  Dependencies and working-set admission are still
     * tested before a candidate can run.  Within one dispatch class, prefer
     * the coarsest ready task (lowest quality tier) so the cheap proxy /
     * bounding-box stages for the whole scene drain ahead of the expensive mesh
     * stages.  Plain FIFO selection picks an object's mesh task (which became
     * ready as soon as its own proxies finished) before a later object's proxy,
     * so bounding boxes trickle in interleaved with long mesh stalls.  Selecting
     * by tier instead yields a fast "all bounding boxes first, then refine to
     * meshes" frontier.  Ties keep FIFO (submission) order, preserving each
     * an object's explicitly declared dependency order.  The normal display
     * frontier is AABB -> view-selected PoP mesh; OBB remains an optional
     * provider capability rather than a mandatory intermediate stage. */
    std::deque<BObolLodWorkItem>::iterator best = p->pending.end();

    /*
     * Normal compact waves contain one quality tier and no dependencies.
     * Return their FIFO head in constant time.  The ordered count retains the
     * original global tier preference; mixed/blocked queues take the complete
     * correctness path below.
     */
    if (!p->pending.empty() && !p->pendingDispatchCounts.empty() &&
	p->pending.front().task.dispatchClass ==
	    p->pendingDispatchCounts.rbegin()->first &&
	!p->pendingQualityCounts.empty() &&
	p->pending.front().task.request.qualityTier ==
	    p->pendingQualityCounts.begin()->first &&
	lod_task_dependencies_ready(p, p->pending.front().task) &&
	lod_task_working_set_available(p, p->pending.front().task))
	return p->pending.begin();

    for (std::deque<BObolLodWorkItem>::iterator it = p->pending.begin();
	 it != p->pending.end(); ++it) {
	if (!lod_task_dependencies_ready(p, it->task))
	    continue;
	if (!lod_task_working_set_available(p, it->task))
	    continue;
	if (best == p->pending.end() ||
	    it->task.dispatchClass > best->task.dispatchClass ||
	    (it->task.dispatchClass == best->task.dispatchClass &&
	     it->task.request.qualityTier < best->task.request.qualityTier))
	    best = it;
    }

    return best;
}

/* Provider callbacks intentionally do not receive scheduler-private work-item
 * metadata.  A worker-local timing scope bridges only the enqueue/start times
 * needed when a mesh provider opens its diagnostic progress record. */
class BObolLodTaskTimingScope {
public:
    explicit BObolLodTaskTimingScope(int64_t submittedMicroseconds) :
	priorSubmitted(lod_task_submitted_microseconds),
	priorStarted(lod_task_started_microseconds)
    {
	lod_task_submitted_microseconds = submittedMicroseconds;
	lod_task_started_microseconds = 0;
    }

    void markStarted(void)
    {
	lod_task_started_microseconds = std::max<int64_t>(1, bu_gettime());
    }

    ~BObolLodTaskTimingScope()
    {
	lod_task_submitted_microseconds = priorSubmitted;
	lod_task_started_microseconds = priorStarted;
    }

private:
    int64_t priorSubmitted;
    int64_t priorStarted;
};

/* A service worker has selected this task, but useful provider execution does
 * not begin until the process-wide CPU gate admits it.  Keep that interval
 * explicit: counting it as producer execution hid cross-service contention
 * and made the progress overlay diagnose a stalled mesh build. */
class BObolCpuAdmissionWaitScope {
public:
    BObolCpuAdmissionWaitScope(BObolLodServicePrivate *service,
	const BObolLodWorkItem &work) : p(service), item(work)
    {
	if (!p)
	    return;
	std::lock_guard<std::mutex> lock(p->mutex);
	p->cpuAdmissionWaitingTasks++;
	lod_generation_count_add_unlocked(
	    p->generationCpuAdmissionWaitingTaskCounts,
	    item.task.generation);
	BObolSharedProducer *shared = lod_shared_producer_unlocked(
	    p, lod_request_active_key(item.task.request));
	if (shared && shared->taskId == item.id)
	    shared->cpuAdmissionWaiting = true;
	active = true;
    }

    ~BObolCpuAdmissionWaitScope(void)
    {
	finish(false);
    }

    void admitted(void)
    {
	finish(true);
    }

private:
    void finish(bool admitted)
    {
	if (!active || !p)
	    return;
	std::lock_guard<std::mutex> lock(p->mutex);
	if (p->cpuAdmissionWaitingTasks > 0)
	    p->cpuAdmissionWaitingTasks--;
	lod_generation_count_remove_unlocked(
	    p->generationCpuAdmissionWaitingTaskCounts,
	    item.task.generation);
	BObolSharedProducer *shared = lod_shared_producer_unlocked(
	    p, lod_request_active_key(item.task.request));
	if (shared && shared->taskId == item.id) {
	    shared->cpuAdmissionWaiting = false;
	    if (admitted)
		shared->executionStartedMicroseconds =
		    std::max<int64_t>(1, bu_gettime());
	}
	active = false;
    }

    BObolLodServicePrivate *p = NULL;
    const BObolLodWorkItem &item;
    bool active = false;
};

/* A task which has passed the service-local byte check can still lose the
 * race for the process-wide transient-memory allowance.  Keep that wait
 * distinct from useful provider execution and from pending-queue pressure so
 * a cold view can explain why its first mesh has not started. */
class BObolTransientMemoryAdmissionWaitScope {
public:
    BObolTransientMemoryAdmissionWaitScope(BObolLodServicePrivate *service,
	const BObolLodWorkItem *work, size_t estimatedBytes) :
	p(service), item(work)
    {
	if (!p || !estimatedBytes)
	    return;
	std::lock_guard<std::mutex> lock(p->mutex);
	p->transientMemoryAdmissionWaitingTasks++;
	if (item) {
	    lod_generation_count_add_unlocked(
		p->generationTransientMemoryAdmissionWaitingTaskCounts,
		item->task.generation);
	    BObolSharedProducer *shared = lod_shared_producer_unlocked(
		p, lod_request_active_key(item->task.request));
	    if (shared && shared->taskId == item->id)
		shared->transientMemoryAdmissionWaiting = true;
	}
	active = true;
    }

    ~BObolTransientMemoryAdmissionWaitScope(void)
    {
	finish();
    }

    void admitted(void)
    {
	finish();
    }

private:
    void finish(void)
    {
	if (!active || !p)
	    return;
	std::lock_guard<std::mutex> lock(p->mutex);
	if (p->transientMemoryAdmissionWaitingTasks > 0)
	    p->transientMemoryAdmissionWaitingTasks--;
	if (item) {
	    lod_generation_count_remove_unlocked(
		p->generationTransientMemoryAdmissionWaitingTaskCounts,
		item->task.generation);
	    BObolSharedProducer *shared = lod_shared_producer_unlocked(
		p, lod_request_active_key(item->task.request));
	    if (shared && shared->taskId == item->id)
		shared->transientMemoryAdmissionWaiting = false;
	}
	active = false;
    }

    BObolLodServicePrivate *p = NULL;
    const BObolLodWorkItem *item = NULL;
    bool active = false;
};

class BObolWorkingSetLease {
public:
    ~BObolWorkingSetLease(void)
    {
	if (bytes)
	    bobol_lod_working_set_release(bytes);
    }

    SbBool acquire(size_t estimatedBytes)
    {
	if (!estimatedBytes)
	    return TRUE;
	if (!bobol_lod_working_set_acquire(estimatedBytes))
	    return FALSE;
	bytes = estimatedBytes;
	return TRUE;
    }

private:
    size_t bytes = 0;
};

BObolSharedProducer *
lod_shared_producer_for_task_unlocked(BObolLodServicePrivate *p,
	uint64_t taskId);

static BObolLodResult
lod_execute_task(BObolLodServicePrivate *p, const BObolLodWorkItem &item,
	BObolParallelBudgetLease &cpuBudget,
	BObolWorkingSetLease &workingSet)
{
    const BObolLodTask &task = item.task;
    BObolLodTaskTimingScope timing(item.submittedMicroseconds);
    if (lod_producer_cancelled_or_stopping(
	    p, task.generation, task.request))
	return lod_service_status_result(task, BOBOL_LOD_PROVIDER_CANCELLED,
					 "LoD task generation cancelled");

    if (!lod_wait_for_debug_delay(p, task))
	return lod_service_status_result(task, BOBOL_LOD_PROVIDER_CANCELLED,
					 "LoD task generation cancelled during debug delay");

    if (!task.realize)
	return lod_service_status_result(task, BOBOL_LOD_PROVIDER_ERROR,
					 "LoD task has no realization callback");

    /* Every source and LoD path acquires process CPU before transient memory.
     * A reversed pair here can deadlock with source realization, whose outer
     * CPU lease covers coverage/detail workers that acquire transient memory.
     * The cancellable debug delay remains outside both reservations. */
    BObolCpuAdmissionWaitScope cpuWait(p, item);
    cpuBudget.acquireOuter(task.dispatchClass);
    cpuWait.admitted();

    const size_t estimatedBytes = lod_task_estimated_working_set_bytes(task);
    if (item.exceedsServiceWorkingSetLimit)
	return lod_service_status_result(task, BOBOL_LOD_PROVIDER_ERROR,
	    "LoD task exceeds service transient working-set limit");
    BObolTransientMemoryAdmissionWaitScope memoryWait(p, &item,
	estimatedBytes);
    const SbBool admitted = workingSet.acquire(estimatedBytes);
    memoryWait.admitted();
    if (!admitted)
	return lod_service_status_result(task, BOBOL_LOD_PROVIDER_ERROR,
	    "LoD task exceeds process transient working-set limit");

    timing.markStarted();
    if (lod_producer_cancelled_or_stopping(
	    p, task.generation, task.request))
	return lod_service_status_result(task, BOBOL_LOD_PROVIDER_CANCELLED,
					 "LoD task generation cancelled");

    /* Queue age is not demand identity.  A bounded 50k-occurrence scan can
     * leave otherwise cheap tasks queued for many seconds while wheel input
     * advances the camera epoch.  Active-key coalescing records the newest
     * demand, so snapshot it immediately before provider execution.  Cold
     * providers then perform their expensive source work once and construct
     * the view-local result for the newest known occurrence demand instead
     * of completing an obsolete request which the owner must discard.
     *
     * Shared producers retain one payload owner per generation.  Sibling
     * occurrences are deliberately replay consumers and therefore never
     * replace that owner's request in the lease table. */
    BObolLodRequest executionRequest = task.request;
    {
	std::lock_guard<std::mutex> lock(p->mutex);
	const SbString activeKey = lod_request_active_key(task.request);
	const BObolSharedProducer *producer =
	    lod_shared_producer_for_task_unlocked(p, item.id);
	if (producer) {
	    const auto lease = producer->leases.find(task.generation);
	    if (lease != producer->leases.end())
		executionRequest = lease->second.demand;
	} else if (item.retargetActiveDemand) {
	    const auto latest = p->latestActiveRequests.find(
		activeKey.getString());
	    if (latest != p->latestActiveRequests.end())
		executionRequest = latest->second;
	}
    }

    BObolLodResult result = (*task.realize)(
	executionRequest, task.realizeData);

    if (lod_producer_cancelled_or_stopping(
	    p, task.generation, task.request))
	return lod_service_status_result(task, BOBOL_LOD_PROVIDER_CANCELLED,
					 "LoD task generation cancelled");

    BObolLodRequest expectedRequest = task.request;
    {
	/* An asset producer may deliberately finish against a newer camera or
	 * policy demand than the one which launched its immutable hierarchy work.
	 * Validate that result against the service-owned latest demand.  If the
	 * camera moved again after the provider's final refresh, the mismatch is
	 * superseded work and the resident hierarchy will satisfy the next pass. */
	std::lock_guard<std::mutex> lock(p->mutex);
	const SbString activeKey = lod_request_active_key(task.request);
	const BObolSharedProducer *producer =
	    lod_shared_producer_unlocked(p, activeKey);
	if (producer) {
	    const auto lease = producer->leases.find(task.generation);
	    if (lease != producer->leases.end())
		expectedRequest = lease->second.demand;
	} else {
	    const auto latest =
		p->latestActiveRequests.find(activeKey.getString());
	    if (latest != p->latestActiveRequests.end())
		expectedRequest = latest->second;
	}
    }
    lod_normalize_result(result, expectedRequest);
    return result;
}

static void
lod_task_free_realize_data(BObolLodTask &task)
{
    if (task.realizeDataFree && task.realizeData) {
	(*task.realizeDataFree)(task.realizeData);
	task.realizeData = NULL;
	task.realizeDataFree = NULL;
    }
}

struct BObolLodSubscriberCall {
    BObolLodSubscriberId id;
    BObolLodResultReadyCB callback;
    void *userData;
};

/* Result-ready callbacks run on a worker thread.  Track the entire collected
 * dispatch so a callback can also remove a later callback without waiting on
 * the reservation held by this same dispatch. */
static thread_local BObolLodServicePrivate *lod_callback_service = NULL;
static thread_local const std::vector<BObolLodSubscriberCall> *
    lod_callback_dispatch = NULL;

static size_t
lod_callback_dispatch_reservations(const BObolLodServicePrivate *p,
				   BObolLodSubscriberId id)
{
    if (lod_callback_service != p || !lod_callback_dispatch)
	return 0;

    size_t reservations = 0;
    for (size_t i = 0; i < lod_callback_dispatch->size(); i++) {
	if ((*lod_callback_dispatch)[i].id == id)
	    reservations++;
    }

    return reservations;
}

static std::vector<BObolLodSubscriberCall>
lod_collect_result_ready_callbacks(BObolLodServicePrivate *p)
{
    std::vector<BObolLodSubscriberCall> calls;
    std::lock_guard<std::mutex> lock(p->mutex);

    for (size_t i = 0; i < p->subscribers.size(); i++) {
	BObolLodSubscriber &subscriber = p->subscribers[i];
	if (!subscriber.active || !subscriber.callback)
	    continue;

	BObolLodSubscriberCall call;
	call.id = subscriber.id;
	call.callback = subscriber.callback;
	call.userData = subscriber.userData;
	subscriber.inFlight++;
	calls.push_back(call);
    }

    return calls;
}

static void
lod_complete_result_ready_callback(BObolLodServicePrivate *p,
					   BObolLodSubscriberId id)
{
    std::lock_guard<std::mutex> lock(p->mutex);

    for (size_t i = 0; i < p->subscribers.size(); i++) {
	if (p->subscribers[i].id != id)
	    continue;
	if (p->subscribers[i].inFlight > 0)
	    p->subscribers[i].inFlight--;
	break;
    }

    p->subscriberCv.notify_all();
}

static SbBool
lod_result_ready_callback_active(BObolLodServicePrivate *p,
				 BObolLodSubscriberId id)
{
    std::lock_guard<std::mutex> lock(p->mutex);

    for (size_t i = 0; i < p->subscribers.size(); i++) {
	if (p->subscribers[i].id == id)
	    return p->subscribers[i].active;
    }

    return FALSE;
}

void
lod_notify_result_ready(BObolLodServicePrivate *p)
{
    std::vector<BObolLodSubscriberCall> calls =
	lod_collect_result_ready_callbacks(p);

    for (size_t i = 0; i < calls.size(); i++) {
	BObolLodServicePrivate *previous_service = lod_callback_service;
	const std::vector<BObolLodSubscriberCall> *previous_dispatch =
	    lod_callback_dispatch;
	lod_callback_service = p;
	lod_callback_dispatch = &calls;
	if (calls[i].callback &&
	    lod_result_ready_callback_active(p, calls[i].id))
	    (*calls[i].callback)(p->owner, calls[i].userData);
	lod_callback_service = previous_service;
	lod_callback_dispatch = previous_dispatch;
	lod_complete_result_ready_callback(p, calls[i].id);
    }
}

static bool
lod_result_supersedes(const BObolLodResult &candidate,
	const BObolLodResult &current)
{
    if (candidate.request.databaseRevision != current.request.databaseRevision)
	return candidate.request.databaseRevision > current.request.databaseRevision;
    if (candidate.request.sourceRevision != current.request.sourceRevision)
	return candidate.request.sourceRevision > current.request.sourceRevision;
    if (candidate.request.viewRevision != current.request.viewRevision)
	return candidate.request.viewRevision > current.request.viewRevision;
    if (candidate.request.policyRevision != current.request.policyRevision)
	return candidate.request.policyRevision > current.request.policyRevision;
    if (candidate.qualityTier != current.qualityTier)
	return candidate.qualityTier > current.qualityTier;
    if (candidate.providerStatus == BOBOL_LOD_PROVIDER_READY &&
	current.providerStatus != BOBOL_LOD_PROVIDER_READY)
	return true;
    if (candidate.providerStatus != BOBOL_LOD_PROVIDER_READY &&
	current.providerStatus == BOBOL_LOD_PROVIDER_READY)
	return false;
    return true;
}

size_t
lod_shared_pending_replay_count_unlocked(
    const BObolSharedProducer &producer, uint64_t generation)
{
    size_t count = 0;
    for (const auto &entry : producer.leases) {
	if (generation && entry.first != generation)
	    continue;
	if (entry.second.deliveredPublication < producer.publication)
	    ++count;
    }
    return count;
}

static SbBool
lod_shared_producer_publish_unlocked(BObolSharedProducer &producer,
	SbBool finalPublication, SbBool ownerPayloadQueued)
{
    bobol_identity_advance(producer.publication);
    producer.state = finalPublication ? BObolSharedProducerState::RESULT :
	BObolSharedProducerState::BUILDING;

    if (ownerPayloadQueued) {
	const auto owner = producer.leases.find(
	    producer.producerGeneration);
	if (owner != producer.leases.end())
	    owner->second.deliveredPublication = producer.publication;
    }
    return lod_shared_pending_replay_count_unlocked(producer) ? TRUE : FALSE;
}

enum class BObolIntermediatePublishStatus {
    REJECTED,
    PUBLISHED,
    CAPACITY_BLOCKED
};

static BObolDeferredIntermediateKey
lod_deferred_intermediate_key(uint64_t generation,
    const BObolLodRequest &request)
{
    BObolDeferredIntermediateKey key;
    key.generation = generation;
    key.activeKey = lod_request_active_key(request).getString();
    return key;
}

/* Take ownership without acquiring the service mutex.  Preview callbacks may
 * hold a resident-asset mutex, so waiting for the outer service lock here
 * would invert the documented lock order.  Success means the latest preview
 * is durably retained for promotion, not necessarily that it is already in
 * the presentation result queue. */
static bool
lod_defer_intermediate_result(BObolLodServicePrivate *p,
    uint64_t generation, BObolLodResult &&result)
{
    if (!p || !generation)
	return false;
    BObolDeferredIntermediateKey key = lod_deferred_intermediate_key(
	generation, result.request);
    if (key.activeKey.empty())
	return false;
    result.generation = generation;

    BObolLodResult retired;
    bool accepted = false;
    try {
	std::lock_guard<std::mutex> lock(p->deferredIntermediateMutex);
	const auto found = p->deferredIntermediateResults.find(key);
	if (found != p->deferredIntermediateResults.end()) {
	    if (lod_result_supersedes(result, found->second)) {
		retired = std::move(found->second);
		found->second = std::move(result);
	    }
	    accepted = true;
	} else if (p->deferredIntermediateResults.size() <
		p->maxDeferredIntermediateResults.load(
		    std::memory_order_relaxed)) {
	    p->deferredIntermediateResults.emplace(
		std::move(key), std::move(result));
	    p->deferredIntermediateResultCount.store(
		p->deferredIntermediateResults.size(),
		std::memory_order_release);
	    accepted = true;
	}
    } catch (const std::bad_alloc &) {
	return false;
    }
    return accepted;
}

/* A capacity-blocked value came from an earlier mailbox snapshot.  If its
 * producer published again while that snapshot was being validated, the
 * value now in the mailbox is necessarily newer and must win even when its
 * demand revisions compare equal. */
static void
lod_restore_capacity_blocked_intermediate(BObolLodServicePrivate *p,
    BObolLodResult &&result)
{
    if (!p || !result.generation)
	return;
    BObolDeferredIntermediateKey key = lod_deferred_intermediate_key(
	result.generation, result.request);
    if (key.activeKey.empty())
	return;
    try {
	std::lock_guard<std::mutex> lock(p->deferredIntermediateMutex);
	if (p->deferredIntermediateResults.find(key) !=
		p->deferredIntermediateResults.end() ||
	    p->deferredIntermediateResults.size() >=
		p->maxDeferredIntermediateResults.load(
		    std::memory_order_relaxed))
	    return;
	p->deferredIntermediateResults.emplace(
	    std::move(key), std::move(result));
	p->deferredIntermediateResultCount.store(
	    p->deferredIntermediateResults.size(),
	    std::memory_order_release);
    } catch (const std::bad_alloc &) {
	/* The ordinary final task result remains authoritative. */
    }
}

static void
lod_shared_owner_result_drained_unlocked(BObolLodServicePrivate *p,
	const BObolLodResult &result);

/* Validate and publish one mailbox value while the service mutex is held.
 * CAPACITY_BLOCKED leaves result intact so the caller can return it to the
 * bounded mailbox after dropping the service lock. */
static BObolIntermediatePublishStatus
lod_publish_intermediate_result_unlocked(BObolLodServicePrivate *p,
    uint64_t generation, BObolLodResult &result, SbBool &notifyResultReady)
{
    const SbString activeKey = lod_request_active_key(result.request);
    BObolSharedProducer *shared = lod_shared_producer_unlocked(p, activeKey);
    if (p->stopping ||
	lod_producer_cancelled_unlocked(p, generation, result.request) ||
	lod_generation_count_unlocked(
	    p->generationExecutingTaskCounts, generation) == 0 ||
	(!lod_active_request_key_recorded_unlocked(p, activeKey) &&
	 !(shared && !shared->leases.empty())))
	return BObolIntermediatePublishStatus::REJECTED;

    if (shared) {
	const auto owner = shared->leases.find(generation);
	if (owner != shared->leases.end())
	    lod_normalize_result(result, owner->second.demand);
	else
	    lod_normalize_result(result, result.request);
    } else {
	lod_normalize_result(result, result.request);
    }
    result.generation = generation;
    const SbBool queueOwnerPayload = !shared ||
	shared->leases.find(generation) != shared->leases.end();

    if (queueOwnerPayload) {
	const BObolLodResultSlotMapKey slot =
	    lod_result_slot_map_key(result);
	const auto existing = p->resultSlots.find(slot);
	    if (existing != p->resultSlots.end()) {
		if (lod_result_supersedes(result, *existing->second)) {
		    /* Replacing the queued final payload is equivalent to draining it
		     * for shared-owner lifetime accounting. */
		    lod_shared_owner_result_drained_unlocked(
			p, *existing->second);
		const SbString oldRequestKey = lod_request_active_key(
		    existing->second->request);
		const SbString newRequestKey = lod_request_active_key(
		    result.request);
		if (oldRequestKey != newRequestKey) {
		    lod_queued_result_request_key_remove_unlocked(
			p, existing->second->request);
		    lod_queued_result_request_key_add_unlocked(
			p, result.request);
		}
		*existing->second = std::move(result);
	    }
	    p->coalescedResults++;
	} else {
	    if (p->results.size() >= p->maxQueuedResults)
		return BObolIntermediatePublishStatus::CAPACITY_BLOCKED;
	    notifyResultReady = lod_generation_count_unlocked(
		p->generationResultCounts, generation) == 0 ? TRUE :
		    notifyResultReady;
	    lod_queued_result_request_key_add_unlocked(p, result.request);
	    p->results.push_back(std::move(result));
	    p->resultSlots.emplace(slot, std::prev(p->results.end()));
	    lod_generation_count_add_unlocked(
		p->generationResultCounts, generation);
	}
    }
    if (shared && lod_shared_producer_publish_unlocked(
	    *shared, FALSE, queueOwnerPayload))
	notifyResultReady = TRUE;
    return BObolIntermediatePublishStatus::PUBLISHED;
}

/* Promote all currently deferred values.  A provider uses the try-lock form;
 * worker and presentation threads use the blocking form only when they hold
 * no resident asset.  Subscriber notification is handed to a safe service
 * worker rather than invoked from a possibly resident-locked callback. */
static bool
lod_promote_deferred_intermediate_results(BObolLodServicePrivate *p,
    bool waitForServiceLock, bool dispatchNotification)
{
    if (!p)
	return false;

    const auto dispatchPending = [p, dispatchNotification]() {
	if (!dispatchNotification ||
	    !p->deferredIntermediateNotificationPending.exchange(
		false, std::memory_order_acq_rel))
	    return;
	lod_notify_result_ready(p);
    };
    if (!p->deferredIntermediateResultCount.load(std::memory_order_acquire)) {
	dispatchPending();
	return true;
    }

    std::unique_lock<std::mutex> serviceLock(p->mutex, std::defer_lock);
    if (waitForServiceLock) {
	serviceLock.lock();
    } else if (!serviceLock.try_lock()) {
	return false;
    }

    std::unordered_map<BObolDeferredIntermediateKey, BObolLodResult,
	BObolDeferredIntermediateKeyHash> pending;
    {
	std::lock_guard<std::mutex> mailboxLock(
	    p->deferredIntermediateMutex);
	pending.swap(p->deferredIntermediateResults);
	p->deferredIntermediateResultCount.store(0,
	    std::memory_order_release);
    }

    SbBool notifyResultReady = FALSE;
    std::vector<BObolLodResult> capacityBlocked;
    capacityBlocked.reserve(pending.size());
    for (auto &entry : pending) {
	BObolIntermediatePublishStatus status =
	    lod_publish_intermediate_result_unlocked(
		p, entry.first.generation, entry.second,
		notifyResultReady);
	if (status == BObolIntermediatePublishStatus::CAPACITY_BLOCKED)
	    capacityBlocked.push_back(std::move(entry.second));
    }
    serviceLock.unlock();

    for (BObolLodResult &blocked : capacityBlocked)
	lod_restore_capacity_blocked_intermediate(p, std::move(blocked));
    if (notifyResultReady)
	p->deferredIntermediateNotificationPending.store(
	    true, std::memory_order_release);
    dispatchPending();
    return true;
}

static BObolLodResult
lod_shared_producer_replay_result(uint64_t generation,
	const BObolLodRequest &request)
{
    BObolLodResult result;
    result.generation = generation;
    result.request = request;
    result.cacheKey = bobol_lod_cache_key(request);
    result.resultKind = BOBOL_LOD_RESULT_DIAGNOSTIC;
    result.qualityTier = request.qualityTier;
    result.providerStatus = BOBOL_LOD_PROVIDER_SUPERSEDED;
    result.terminal = TRUE;
    result.stale = TRUE;
    result.diagnostic =
	"shared asset producer completed; replay current consumer demand";
    result.canonicalizePayload();
    return result;
}

static std::unordered_map<std::string, BObolSharedProducer>::iterator
lod_shared_producer_erase_unlocked(
    BObolLodServicePrivate *p,
    std::unordered_map<std::string, BObolSharedProducer>::iterator producer)
{
    if (!p || producer == p->sharedProducers.end())
	return producer;
    const uint64_t taskId = producer->second.taskId;
    if (lod_generation_cancelled_unlocked(
	    p, producer->second.producerGeneration)) {
	p->taskGenerations.erase(taskId);
	p->completed.erase(taskId);
    }
    p->sharedProducerTaskKeys.erase(taskId);
    return p->sharedProducers.erase(producer);
}

static void
lod_shared_producer_retire_if_unowned_unlocked(
    BObolLodServicePrivate *p,
    std::unordered_map<std::string, BObolSharedProducer>::iterator producer)
{
    if (!p || producer == p->sharedProducers.end() ||
	!producer->second.leases.empty())
	return;
    (void)lod_shared_producer_erase_unlocked(p, producer);
}

static void
lod_shared_owner_result_drained_unlocked(BObolLodServicePrivate *p,
	const BObolLodResult &result)
{
    if (!p || !result.request.coalesceAssetProducer)
	return;
    const SbString key = lod_request_active_key(result.request);
    auto producer = p->sharedProducers.find(key.getString());
    if (producer == p->sharedProducers.end() ||
	producer->second.state != BObolSharedProducerState::RESULT ||
	result.generation != producer->second.producerGeneration)
	return;
    const auto lease = producer->second.leases.find(result.generation);
    if (lease != producer->second.leases.end() &&
	lease->second.deliveredPublication >= producer->second.publication)
	producer->second.leases.erase(lease);
    lod_shared_producer_retire_if_unowned_unlocked(p, producer);
}

BObolSharedProducer *
lod_shared_producer_for_task_unlocked(BObolLodServicePrivate *p,
	uint64_t taskId)
{
    if (!p || !taskId)
	return NULL;
    const auto key = p->sharedProducerTaskKeys.find(taskId);
    if (key == p->sharedProducerTaskKeys.end())
	return NULL;
    const auto producer = p->sharedProducers.find(key->second);
    return producer == p->sharedProducers.end() ? NULL : &producer->second;
}

static void
lod_finish_task(BObolLodServicePrivate *p, const BObolLodWorkItem &item,
		BObolLodResult &&result)
{
    /* The provider has returned and therefore owns no resident-asset lock.
     * Give any callback-deferred preview one final promotion opportunity
     * before its authoritative completion is coalesced into the same queue. */
    (void)lod_promote_deferred_intermediate_results(p, true, false);
    SbBool notifyResultReady = FALSE;
    BObolLodResult completedResult = std::move(result);
    completedResult.generation = item.task.generation;
    BObolLodResult cacheResult;
    const bool duplicateForCache = item.task.publishResult &&
	item.task.writeCache && item.task.cacheWrite;
    if (duplicateForCache)
	cacheResult = completedResult;
    /* The cache writer serializes source PoP data, not renderer presentation
     * snapshots.  Do not let a slow disk queue retain a second strong
     * reference to large GPU-ready arrays. */
    if (duplicateForCache) {
	cacheResult.preparedCadGeometry.reset();
	cacheResult.preparedCadGeometryRevision = 0;
    }

    {
	std::lock_guard<std::mutex> lock(p->mutex);

	const SbString activeKey = lod_request_active_key(item.task.request);
	auto sharedEntry = p->sharedProducers.find(activeKey.getString());
	const SbBool sharedTask = sharedEntry != p->sharedProducers.end() &&
	    sharedEntry->second.taskId == item.id ? TRUE : FALSE;
	BObolSharedProducer *shared = sharedTask ?
	    &sharedEntry->second : NULL;
	const SbBool discardResult = p->stopping ||
	    (shared ? shared->leases.empty() :
	     lod_generation_cancelled_unlocked(p, item.task.generation));
	const SbBool queueOwnerPayload = !shared ||
	    shared->leases.find(shared->producerGeneration) !=
		shared->leases.end();
	if (!discardResult)
	    p->completed.insert(item.id);
	else
	    p->taskGenerations.erase(item.id);
	if (p->inFlight > 0)
	    p->inFlight--;
	if (p->executingTasks > 0)
	    p->executingTasks--;
	lod_generation_count_remove_unlocked(
	    p->generationExecutingTaskCounts, item.task.generation);
	p->activeWorkingSetBytes =
	    item.reservedWorkingSetBytes >= p->activeWorkingSetBytes ?
	    0 : p->activeWorkingSetBytes - item.reservedWorkingSetBytes;
	lod_producer_progress_prune(p);
	lod_active_request_key_remove_unlocked(p, activeKey);

	if (item.task.publishResult) {
	    if (p->resultReservations > 0)
		p->resultReservations--;
	    if (discardResult) {
		p->discardedStaleResults++;
	    } else {
		if (shared && lod_shared_producer_publish_unlocked(
			*shared, TRUE, queueOwnerPayload))
		    notifyResultReady = TRUE;
		if (queueOwnerPayload) {
		    /* The final worker publication supersedes every undrained
		     * preview for this producer/consumer.  Keeping an older slot of
		     * another result kind would make lease retirement depend on drain
		     * order rather than the final publication witness. */
		    if (shared) {
			for (auto queued = p->results.begin();
			     queued != p->results.end();) {
			    if (queued->generation !=
				    shared->producerGeneration ||
				lod_request_active_key(queued->request) !=
				    activeKey) {
				++queued;
				continue;
			    }
			    lod_queued_result_request_key_remove_unlocked(
				p, queued->request);
			    p->resultSlots.erase(
				lod_result_slot_map_key(*queued));
			    lod_generation_count_remove_unlocked(
				p->generationResultCounts,
				queued->generation);
			    queued = p->results.erase(queued);
			}
		    }
		    const BObolLodResultSlotMapKey slot =
			lod_result_slot_map_key(completedResult);
		    const auto existing = p->resultSlots.find(slot);
		    if (existing != p->resultSlots.end()) {
			if (lod_result_supersedes(
				completedResult, *existing->second)) {
			    /* A newer occurrence-local presentation may overtake an
			     * undrained shared-owner result in the same result slot. */
			    lod_shared_owner_result_drained_unlocked(
				p, *existing->second);
			    const SbString oldRequestKey =
				lod_request_active_key(
				    existing->second->request);
			    const SbString newRequestKey =
				lod_request_active_key(
				    completedResult.request);
			    if (oldRequestKey != newRequestKey) {
				lod_queued_result_request_key_remove_unlocked(
				    p, existing->second->request);
				lod_queued_result_request_key_add_unlocked(
				    p, completedResult.request);
			    }
			    *existing->second = std::move(completedResult);
			}
			p->coalescedResults++;
		    } else {
			if (lod_generation_count_unlocked(
				p->generationResultCounts,
				completedResult.generation) == 0)
			    notifyResultReady = TRUE;
			lod_queued_result_request_key_add_unlocked(
			    p, completedResult.request);
			p->results.push_back(std::move(completedResult));
			p->resultSlots.emplace(
			    slot, std::prev(p->results.end()));
			lod_generation_count_add_unlocked(
			    p->generationResultCounts,
			    p->results.back().generation);
		    }
		}
	    }
	}

	if (p->cacheWriterEnabled && item.task.writeCache &&
	    item.task.cacheWrite) {
	    if (p->cacheWriteReservations > 0)
		p->cacheWriteReservations--;
	    if (!discardResult) {
		BObolLodCacheWriteItem writeItem;
		writeItem.result = duplicateForCache ? std::move(cacheResult) :
		    std::move(completedResult);
		if (shared && !shared->leases.empty())
		    writeItem.result.generation = shared->leases.begin()->first;
		writeItem.write = item.task.cacheWrite;
		writeItem.writeData = item.task.cacheWriteData;
		const BObolLodResultSlotMapKey slot =
		    lod_result_slot_map_key(writeItem.result);
		const auto existing = p->cacheWriteSlots.find(slot);
		if (existing != p->cacheWriteSlots.end()) {
		    if (lod_result_supersedes(writeItem.result,
			    existing->second->result))
			*existing->second = std::move(writeItem);
		    p->coalescedCacheWrites++;
		} else {
		    p->cacheWrites.push_back(std::move(writeItem));
		    p->cacheWriteSlots.emplace(
			slot, std::prev(p->cacheWrites.end()));
		    lod_generation_count_add_unlocked(
			p->generationCacheWriteCounts,
			p->cacheWrites.back().result.generation);
		}
	    }
	}
	lod_generation_task_finished_unlocked(p, item.task.generation);
	if (shared && discardResult)
	    lod_shared_producer_retire_if_unowned_unlocked(p, sharedEntry);
    }

    p->workerCv.notify_all();
    p->cacheWriterCv.notify_one();
    if (notifyResultReady ||
	p->deferredIntermediateNotificationPending.exchange(
	    false, std::memory_order_acq_rel))
	lod_notify_result_ready(p);
}


static void
lod_worker_loop(BObolLodServicePrivate *p)
{
    /* Display LoD is background work even when it is CPU intensive.  In
     * particular, a cold topology audit may sort hundreds of millions of
     * half-edges before a richer PoP cut is available.  Keep the host/UI
     * thread eligible to present the already-published coarse proxy.  On
     * platforms without per-thread nice support this is a harmless no-op. */
    bu_nice_set(5);

    for (;;) {
	/* A producer which could not acquire the service lock left its newest
	 * immutable preview in the side mailbox.  An idle peer promotes and
	 * announces it without extending the inverted resident-lock interval. */
	(void)lod_promote_deferred_intermediate_results(p, true, true);
	BObolLodWorkItem item;
	BObolResidentMeshCompactionWork compaction;
	SbBool runCompaction = FALSE;
	SbBool dispatchDeferred = FALSE;

	{
	    std::unique_lock<std::mutex> lock(p->mutex);

	    std::deque<BObolLodWorkItem>::iterator ready = p->pending.end();
	    for (;;) {
		if (p->stopping)
		    return;
		/* A full presentation queue leaves a capacity-blocked preview in
		 * the mailbox.  Do not spin retrying it until a drain wakes us;
		 * pending subscriber notification does not consume queue space. */
		const bool deferredCapacityAvailable =
		    p->results.size() < p->maxQueuedResults;
		if ((deferredCapacityAvailable &&
		     p->deferredIntermediateResultCount.load(
			 std::memory_order_acquire)) ||
		    p->deferredIntermediateNotificationPending.load(
			std::memory_order_acquire)) {
		    dispatchDeferred = TRUE;
		    break;
		}
		ready = lod_find_ready_task(p);
		if (ready != p->pending.end())
		    break;
		if (lod_take_resident_compaction_unlocked(
			p, compaction)) {
		    runCompaction = TRUE;
		    break;
		}
		p->workerCv.wait(lock);
	    }

	    if (dispatchDeferred) {
		/* No queue item was selected.  Promote outside the service lock. */
	    } else if (runCompaction) {
		/* Counters and reservations were installed by the take helper. */
	    } else {
		const int qualityTier = ready->task.request.qualityTier;
		const int dispatchClass = ready->task.dispatchClass;
		item = std::move(*ready);
		p->pending.erase(ready);
		lod_generation_count_remove_unlocked(
		    p->generationPendingTaskCounts,
		    item.task.generation);
		lod_generation_pending_time_remove_unlocked(
		    p, item.task.generation,
		    item.submittedMicroseconds);
		lod_generation_count_add_unlocked(
		    p->generationExecutingTaskCounts,
		    item.task.generation);
		lod_pending_quality_remove(p, qualityTier);
		lod_pending_dispatch_remove(p, dispatchClass);
		const size_t workingBytes =
		    lod_task_estimated_working_set_bytes(item.task);
		/* Let a known-over-limit task leave the queue and publish an explicit
		 * terminal constraint below.  Charging it to the active tally would
		 * falsely report an impossible reservation and can block unrelated
		 * affordable work while no provider has started. */
		const bool exceedsServiceLimit =
		    p->maxActiveWorkingSetBytes != SIZE_MAX &&
		    workingBytes > p->maxActiveWorkingSetBytes;
		const size_t accountedBytes = exceedsServiceLimit ? 0 : workingBytes;
		item.exceedsServiceWorkingSetLimit = exceedsServiceLimit;
		item.reservedWorkingSetBytes = accountedBytes;
		p->activeWorkingSetBytes =
		    accountedBytes > SIZE_MAX - p->activeWorkingSetBytes ?
		    SIZE_MAX : p->activeWorkingSetBytes + accountedBytes;
		p->executingTasks++;
		p->peakWorkingSetBytes = std::max(
		    p->peakWorkingSetBytes, p->activeWorkingSetBytes);
		p->peakExecutingTasks = std::max(
		    p->peakExecutingTasks, p->executingTasks);
	    }
	}
	if (dispatchDeferred)
	    continue;

	if (runCompaction) {
	    /* Match source and ordinary LoD execution: never retain transient
	     * memory while waiting for the process CPU gate. */
	    BObolParallelBudgetLease cpuBudget;
	    cpuBudget.acquireOuter();
	    BObolTransientMemoryAdmissionWaitScope memoryWait(
		p, NULL, compaction.estimatedWorkingSetBytes);
	    BObolWorkingSetLease workingSet;
	    const SbBool admitted = workingSet.acquire(
		compaction.estimatedWorkingSetBytes);
	    memoryWait.admitted();
	    BObolLodResidentCompaction result;
	    if (admitted)
		result = lod_execute_resident_compaction(p, compaction);
	    lod_finish_resident_compaction(
		p, compaction, std::move(result));
	    continue;
	}

	/* Keep the transient reservation through result publication and provider
	 * payload cleanup, matching its estimate's complete task lifetime.  CPU
	 * admission only covers provider execution; queue bookkeeping is short and
	 * must not occupy a scarce background execution slot. */
	BObolParallelBudgetLease cpuBudget;
	BObolWorkingSetLease workingSet;
	BObolLodResult result = lod_execute_task(
	    p, item, cpuBudget, workingSet);
	cpuBudget.release();
	lod_finish_task(p, item, std::move(result));
	lod_task_free_realize_data(item.task);
    }
}

static void
lod_cache_writer_loop(BObolLodServicePrivate *p)
{
    /* Compression and cache persistence must not delay user input or frame
     * presentation either. */
    bu_nice_set(5);

    for (;;) {
	BObolLodCacheWriteItem item;

	{
	    std::unique_lock<std::mutex> lock(p->mutex);

	    while (!p->cacheWriterStopping && p->cacheWrites.empty())
		p->cacheWriterCv.wait(lock);

	    if (p->cacheWrites.empty() && p->cacheWriterStopping)
		return;

	    if (p->cacheWrites.empty())
		continue;

	    p->cacheWriteSlots.erase(
		lod_result_slot_map_key(p->cacheWrites.front().result));
	    item = std::move(p->cacheWrites.front());
	    p->cacheWrites.pop_front();
	    p->cacheWriteInFlight++;
	}

	/* A cancellation can arrive after this item leaves the queue.  Do not
	 * persist a result that became stale while it was waiting for the cache
	 * writer.  A callback already in progress remains intentionally
	 * non-preemptible. */
	if (item.write && !lod_producer_cancelled_or_stopping(
		p, item.result.generation, item.result.request)) {
	    BObolParallelBudgetLease cpuBudget;
	    cpuBudget.acquireOuter();
	    if (!lod_producer_cancelled_or_stopping(
		    p, item.result.generation, item.result.request))
		(*item.write)(item.result, item.writeData);
	}

	{
	    std::lock_guard<std::mutex> lock(p->mutex);
	    if (p->cacheWriteInFlight > 0)
		p->cacheWriteInFlight--;
	    lod_generation_count_remove_unlocked(
		p->generationCacheWriteCounts, item.result.generation);
	}
	p->cacheWriterCv.notify_all();
    }
}

BObolLodService::BObolLodService(void) :
    p(new BObolLodServicePrivate(this))
{
}

BObolLodService::~BObolLodService(void)
{
    this->stop();
    delete this->p;
    this->p = NULL;
}

SbBool
BObolLodService::start(size_t workerCount, SbBool startCacheWriter)
{
    if (workerCount == 0)
	workerCount = 1;

    {
	std::lock_guard<std::mutex> lock(this->p->mutex);
	if (this->p->running)
	    return TRUE;

	this->p->stopping = FALSE;
	this->p->cacheWriterStopping = FALSE;
	this->p->cacheWriterEnabled = startCacheWriter ? TRUE : FALSE;
	this->p->peakWorkingSetBytes = 0;
	this->p->peakExecutingTasks = 0;
	this->p->maxDeferredIntermediateResults.store(
	    std::max<size_t>(1, std::min(
		this->p->maxQueuedResults, workerCount)),
	    std::memory_order_relaxed);
	this->p->running = TRUE;
    }

    try {
	if (startCacheWriter)
	    this->p->cacheWriter =
		std::thread(lod_cache_writer_loop, this->p);

	for (size_t i = 0; i < workerCount; i++)
	    this->p->workers.push_back(std::thread(lod_worker_loop, this->p));
    } catch (...) {
	this->stop();
	return FALSE;
    }

    return TRUE;
}

SbBool
BObolLodService::ensureWorkerCount(size_t workerCount)
{
    if (workerCount == 0)
	workerCount = 1;

    std::lock_guard<std::mutex> lock(this->p->mutex);
    if (!this->p->running || this->p->stopping)
	return FALSE;
    try {
	while (this->p->workers.size() < workerCount)
	    this->p->workers.push_back(
		std::thread(lod_worker_loop, this->p));
	this->p->maxDeferredIntermediateResults.store(
	    std::max<size_t>(1, std::min(
		this->p->maxQueuedResults, this->p->workers.size())),
	    std::memory_order_relaxed);
    } catch (...) {
	return FALSE;
    }
    return TRUE;
}

void
BObolLodService::stop(void)
{
    std::vector<std::thread> workers;
    std::thread cacheWriter;
    std::deque<BObolLodWorkItem> pending;
    std::unordered_map<std::string,
	std::shared_ptr<BObolResidentMeshAsset>> residentMeshes;

    {
	std::lock_guard<std::mutex> lock(this->p->mutex);
	if (!this->p->running && this->p->workers.empty() &&
	    !this->p->cacheWriter.joinable())
	    return;
	this->p->stopping = TRUE;
	this->p->deferredIntermediateNotificationPending.store(
	    false, std::memory_order_release);
    }
    this->p->workerCv.notify_all();

    workers.swap(this->p->workers);
    for (size_t i = 0; i < workers.size(); i++) {
	if (workers[i].joinable())
	    workers[i].join();
    }

    {
	std::lock_guard<std::mutex> lock(
	    this->p->deferredIntermediateMutex);
	this->p->deferredIntermediateResults.clear();
	this->p->deferredIntermediateResultCount.store(
	    0, std::memory_order_release);
	this->p->deferredIntermediateNotificationPending.store(
	    false, std::memory_order_release);
    }

    {
	std::lock_guard<std::mutex> lock(this->p->mutex);
	pending.swap(this->p->pending);
	this->p->pendingDispatchCounts.clear();
	this->p->pendingQualityCounts.clear();
	this->p->inFlight = 0;
	this->p->activeWorkingSetBytes = 0;
	this->p->executingTasks = 0;
	this->p->cpuAdmissionWaitingTasks = 0;
	this->p->transientMemoryAdmissionWaitingTasks = 0;
	this->p->resultReservations = 0;
	this->p->cacheWriteReservations = 0;
	this->p->activeRequestKeyCounts.clear();
	this->p->latestActiveRequests.clear();
	this->p->sharedProducers.clear();
	this->p->sharedProducerTaskKeys.clear();
	this->p->cacheWriterStopping = TRUE;
    }
    for (size_t i = 0; i < pending.size(); i++)
	lod_task_free_realize_data(pending[i].task);
    this->p->cacheWriterCv.notify_all();

    if (this->p->cacheWriter.joinable())
	cacheWriter.swap(this->p->cacheWriter);
    if (cacheWriter.joinable())
	cacheWriter.join();

    {
	std::lock_guard<std::mutex> lock(this->p->mutex);
	this->p->cacheWrites.clear();
	this->p->results.clear();
	this->p->queuedResultRequestKeyCounts.clear();
	this->p->cacheWriteSlots.clear();
	this->p->resultSlots.clear();
	this->p->completed.clear();
	this->p->taskGenerations.clear();
	this->p->cancelledGenerations.clear();
	this->p->cancelledGenerationOrder.clear();
	this->p->generationTaskCounts.clear();
	this->p->generationPendingTaskCounts.clear();
	this->p->generationPendingTaskTimes.clear();
	this->p->generationExecutingTaskCounts.clear();
	this->p->generationCpuAdmissionWaitingTaskCounts.clear();
	this->p->generationTransientMemoryAdmissionWaitingTaskCounts.clear();
	this->p->generationDelayedTaskCounts.clear();
	this->p->generationResultCounts.clear();
	this->p->generationCacheWriteCounts.clear();
	{
	    std::lock_guard<std::mutex> progressLock(
		this->p->producerProgressMutex);
	    this->p->producerProgress.clear();
	    this->p->nextProducerProgressId = 1;
	}
	this->p->residentMeshConsumerDemands.clear();
	this->p->residentMeshOrder.clear();
	this->p->residentMeshCompactionWork.clear();
	this->p->residentMeshCompactionQueuedAssets.clear();
	this->p->residentMeshCompactionTargets.clear();
	this->p->residentMeshDemandEpoch = 1;
	this->p->residentMeshCompactionResults.clear();
	this->p->residentMeshCompactionsInFlight = 0;
	this->p->residentMeshCompactionResultCount = 0;
	this->p->residentMeshCompactionResultReservations = 0;
	residentMeshes.swap(this->p->residentMeshes);
	this->p->residentMeshBytes.store(0, std::memory_order_relaxed);
	this->p->residentMeshBackingBytes.store(
	    0, std::memory_order_relaxed);
	this->p->residentMeshStableBytes.store(
	    0, std::memory_order_relaxed);
	{
	    std::lock_guard<std::mutex> admissionLock(
		this->p->residentMeshAdmissionMutex);
	    this->p->residentMeshGrowthReservationBytes = 0;
	}
	lod_resident_mesh_revision_advance(
	    this->p->residentMeshAdmissionRevision);
	this->p->activeGeneration = 0;
	this->p->cacheWriteInFlight = 0;
	this->p->delayedTasks = 0;
	this->p->running = FALSE;
	this->p->stopping = FALSE;
	this->p->cacheWriterStopping = FALSE;
	this->p->cacheWriterEnabled = FALSE;
    }
    /* Destroy cache handles after dropping the service mutex. */
    residentMeshes.clear();
}

SbBool
BObolLodService::isRunning(void) const
{
    std::lock_guard<std::mutex> lock(this->p->mutex);
    return this->p->running;
}

size_t
BObolLodService::workerCountForDiagnostics(void) const
{
    std::lock_guard<std::mutex> lock(this->p->mutex);
    return this->p->workers.size();
}

uint64_t
BObolLodService::beginGeneration(void)
{
    std::lock_guard<std::mutex> lock(this->p->mutex);

    bobol_identity_advance(this->p->nextGeneration);
    this->p->activeGeneration = this->p->nextGeneration;
    return this->p->activeGeneration;
}

uint64_t
BObolLodService::currentGeneration(void) const
{
    std::lock_guard<std::mutex> lock(this->p->mutex);
    return this->p->activeGeneration;
}

void
BObolLodService::cancelGeneration(uint64_t generation)
{
    if (generation == 0)
	return;

    std::deque<BObolLodWorkItem> cancelled;
    {
	std::lock_guard<std::mutex> lock(this->p->mutex);
	if (this->p->cancelledGenerations.insert(generation).second)
	    this->p->cancelledGenerationOrder.push_back(generation);
	if (this->p->activeGeneration == generation)
	    this->p->activeGeneration = 0;

	for (auto producer = this->p->sharedProducers.begin();
	     producer != this->p->sharedProducers.end();) {
	    producer->second.leases.erase(generation);
	    if (!producer->second.leases.empty() ||
		producer->second.state == BObolSharedProducerState::BUILDING) {
		++producer;
		continue;
	    }
	    const uint64_t taskId = producer->second.taskId;
	    this->p->sharedProducerTaskKeys.erase(taskId);
	    this->p->taskGenerations.erase(taskId);
	    this->p->completed.erase(taskId);
	    producer = this->p->sharedProducers.erase(producer);
	}

	for (std::deque<BObolLodWorkItem>::iterator it =
		 this->p->pending.begin(); it != this->p->pending.end();) {
	    BObolSharedProducer *shared =
		lod_shared_producer_for_task_unlocked(this->p, it->id);
	    const SbBool sharedSurvives =
		shared && !shared->leases.empty() ? TRUE : FALSE;
	    const SbBool sharedUnowned =
		shared && shared->leases.empty() ? TRUE : FALSE;
	    if ((it->task.generation != generation && !sharedUnowned) ||
		(it->task.generation == generation && sharedSurvives)) {
		++it;
		continue;
	    }
	    const uint64_t taskId = it->id;
	    const uint64_t taskGeneration = it->task.generation;
	    this->p->completed.insert(taskId);
	    if (this->p->inFlight > 0)
		this->p->inFlight--;
	    lod_generation_count_remove_unlocked(
		this->p->generationPendingTaskCounts, taskGeneration);
	    lod_generation_pending_time_remove_unlocked(
		this->p, taskGeneration, it->submittedMicroseconds);
	    lod_generation_task_finished_unlocked(
		this->p, taskGeneration);
	    if (it->task.publishResult && this->p->resultReservations > 0)
		this->p->resultReservations--;
	    if (this->p->cacheWriterEnabled && it->task.writeCache &&
		it->task.cacheWrite && this->p->cacheWriteReservations > 0)
		this->p->cacheWriteReservations--;
	    lod_active_request_key_remove_unlocked(this->p,
		lod_request_active_key(it->task.request));
	    lod_pending_quality_remove(
		this->p, it->task.request.qualityTier);
	    lod_pending_dispatch_remove(
		this->p, it->task.dispatchClass);
	    cancelled.push_back(std::move(*it));
	    it = this->p->pending.erase(it);
	    const auto producerKey =
		this->p->sharedProducerTaskKeys.find(taskId);
	    if (producerKey != this->p->sharedProducerTaskKeys.end()) {
		this->p->sharedProducers.erase(producerKey->second);
		this->p->sharedProducerTaskKeys.erase(producerKey);
	    }
	    this->p->taskGenerations.erase(taskId);
	    this->p->completed.erase(taskId);
	}
	lod_prune_cancelled_generations_unlocked(this->p);

	for (std::list<BObolLodResult>::iterator it =
		 this->p->results.begin(); it != this->p->results.end();) {
	    if (it->generation == generation) {
		lod_queued_result_request_key_remove_unlocked(
		    this->p, it->request);
		this->p->resultSlots.erase(lod_result_slot_map_key(*it));
		lod_generation_count_remove_unlocked(
		    this->p->generationResultCounts, generation);
		it = this->p->results.erase(it);
	    } else {
		++it;
	    }
	}
	for (std::list<BObolLodCacheWriteItem>::iterator it =
		 this->p->cacheWrites.begin(); it != this->p->cacheWrites.end();) {
	    if (it->result.generation == generation &&
		!lod_shared_producer_has_leases_unlocked(
		    this->p, it->result.request)) {
		this->p->cacheWriteSlots.erase(
		    lod_result_slot_map_key(it->result));
		lod_generation_count_remove_unlocked(
		    this->p->generationCacheWriteCounts, generation);
		it = this->p->cacheWrites.erase(it);
	    } else {
		++it;
	    }
	}
	for (auto it = this->p->taskGenerations.begin();
	     it != this->p->taskGenerations.end();) {
	    if (it->second != generation) {
		++it;
		continue;
	    }
	    BObolSharedProducer *shared =
		lod_shared_producer_for_task_unlocked(this->p, it->first);
	    if (shared && !shared->leases.empty()) {
		++it;
		continue;
	    }
	    this->p->completed.erase(it->first);
	    it = this->p->taskGenerations.erase(it);
	}
    }
    for (size_t i = 0; i < cancelled.size(); i++)
	lod_task_free_realize_data(cancelled[i].task);
    this->p->workerCv.notify_all();
    this->p->cacheWriterCv.notify_all();
}

SbBool
BObolLodService::isGenerationCancelled(uint64_t generation) const
{
    std::lock_guard<std::mutex> lock(this->p->mutex);
    return this->p->stopping ||
	lod_generation_cancelled_unlocked(this->p, generation);
}

SbBool
BObolLodService::isProducerCancelled(
    uint64_t generation, const BObolLodRequest &request) const
{
    std::lock_guard<std::mutex> lock(this->p->mutex);
    return this->p->stopping || lod_producer_cancelled_unlocked(
	this->p, generation, request) ? TRUE : FALSE;
}

void
BObolLodService::setQueueLimits(size_t maxActiveTasks,
	size_t maxQueuedResults, size_t maxQueuedCacheWrites)
{
    std::lock_guard<std::mutex> lock(this->p->mutex);
    this->p->maxActiveTasks = maxActiveTasks > 0 ? maxActiveTasks : 1;
    this->p->maxQueuedResults = maxQueuedResults > 0 ? maxQueuedResults : 1;
    this->p->maxDeferredIntermediateResults.store(
	std::max<size_t>(1, std::min(this->p->maxQueuedResults,
	    this->p->workers.empty() ? static_cast<size_t>(1) :
		this->p->workers.size())), std::memory_order_relaxed);
    this->p->maxQueuedCacheWrites =
	maxQueuedCacheWrites > 0 ? maxQueuedCacheWrites : 1;
}

void
BObolLodService::getQueueLimits(size_t &maxActiveTasks,
	size_t &maxQueuedResults, size_t &maxQueuedCacheWrites) const
{
    std::lock_guard<std::mutex> lock(this->p->mutex);
    maxActiveTasks = this->p->maxActiveTasks;
    maxQueuedResults = this->p->maxQueuedResults;
    maxQueuedCacheWrites = this->p->maxQueuedCacheWrites;
}

void
BObolLodService::setWorkingSetLimit(size_t maxActiveBytes)
{
    std::lock_guard<std::mutex> lock(this->p->mutex);
    if (maxActiveBytes > 0) {
	this->p->maxActiveWorkingSetBytes = maxActiveBytes;
    } else {
	this->p->maxActiveWorkingSetBytes =
	    lod_default_working_set_limit();
    }
    this->p->workerCv.notify_all();
}

size_t
BObolLodService::getWorkingSetLimit(void) const
{
    std::lock_guard<std::mutex> lock(this->p->mutex);
    return this->p->maxActiveWorkingSetBytes;
}

void
BObolLodService::setResidentMeshLimit(size_t maxResidentBytes)
{
    {
	std::lock_guard<std::mutex> lock(this->p->mutex);
	std::lock_guard<std::mutex> admissionLock(
	    this->p->residentMeshAdmissionMutex);
	const size_t prior = this->p->maxResidentMeshBytes;
	const size_t next = maxResidentBytes > 0 ?
	    maxResidentBytes : lod_default_resident_mesh_limit();
	this->p->maxResidentMeshBytes = next;
	this->p->residentMeshLimitPercent = 0.0;
	this->p->residentMeshLimitBasisBytes = 0;
	if (next > prior)
	    lod_resident_mesh_revision_advance(
		this->p->residentMeshAdmissionRevision);
    }
    this->p->workerCv.notify_all();
}

size_t
BObolLodService::getResidentMeshLimit(void) const
{
    std::lock_guard<std::mutex> lock(this->p->mutex);
    return this->p->maxResidentMeshBytes;
}

SbBool
BObolLodService::setResidentMeshAvailableMemoryPercent(
	double availableMemoryPercent)
{
    if (!std::isfinite(availableMemoryPercent) ||
	availableMemoryPercent <= 0.0 ||
	availableMemoryPercent > LOD_MAX_RESIDENT_AVAILABLE_MEMORY_PERCENT)
	return FALSE;

    size_t availableBytes = 0;
    if (bu_mem(BU_MEM_AVAIL, &availableBytes) < 0 || availableBytes == 0)
	return FALSE;

    const long double scaled =
	static_cast<long double>(availableBytes) *
	static_cast<long double>(availableMemoryPercent) / 100.0L;
    const size_t next = scaled >= static_cast<long double>(SIZE_MAX) ?
	SIZE_MAX : std::max<size_t>(1, static_cast<size_t>(scaled));
    {
	std::lock_guard<std::mutex> lock(this->p->mutex);
	std::lock_guard<std::mutex> admissionLock(
	    this->p->residentMeshAdmissionMutex);
	const size_t prior = this->p->maxResidentMeshBytes;
	this->p->maxResidentMeshBytes = next;
	this->p->residentMeshLimitPercent = availableMemoryPercent;
	this->p->residentMeshLimitBasisBytes = availableBytes;
	if (next > prior)
	    lod_resident_mesh_revision_advance(
		this->p->residentMeshAdmissionRevision);
    }
    this->p->workerCv.notify_all();
    return TRUE;
}

double
BObolLodService::getResidentMeshAvailableMemoryPercent(void) const
{
    std::lock_guard<std::mutex> lock(this->p->mutex);
    return this->p->residentMeshLimitPercent;
}

size_t
BObolLodService::getResidentMeshAvailableMemoryBasisBytes(void) const
{
    std::lock_guard<std::mutex> lock(this->p->mutex);
    return this->p->residentMeshLimitBasisBytes;
}

double
BObolLodService::getMaximumResidentMeshAvailableMemoryPercent(void)
{
    return LOD_MAX_RESIDENT_AVAILABLE_MEMORY_PERCENT;
}

size_t
BObolLodService::activeWorkingSetBytesForDiagnostics(void) const
{
    std::lock_guard<std::mutex> lock(this->p->mutex);
    return this->p->activeWorkingSetBytes;
}

size_t
BObolLodService::executingTaskCountForDiagnostics(void) const
{
    std::lock_guard<std::mutex> lock(this->p->mutex);
    return this->p->executingTasks;
}

size_t
BObolLodService::peakWorkingSetBytesForDiagnostics(void) const
{
    std::lock_guard<std::mutex> lock(this->p->mutex);
    return this->p->peakWorkingSetBytes;
}

size_t
BObolLodService::peakExecutingTaskCountForDiagnostics(void) const
{
    std::lock_guard<std::mutex> lock(this->p->mutex);
    return this->p->peakExecutingTasks;
}

size_t
BObolLodService::availableResultTaskCapacity(void) const
{
    std::lock_guard<std::mutex> lock(this->p->mutex);
    const size_t active = this->p->inFlight < this->p->maxActiveTasks ?
	this->p->maxActiveTasks - this->p->inFlight : 0;
    const size_t reserved = this->p->results.size() +
	this->p->resultReservations;
    const size_t results = reserved < this->p->maxQueuedResults ?
	this->p->maxQueuedResults - reserved : 0;
    return std::min(active, results);
}

static uint64_t
lod_service_submit_task_unlocked(BObolLodServicePrivate *p,
				 const BObolLodTask &task,
				 const SbString &activeKey,
				 SbBool skipActiveDuplicate,
				 SbBool *replayReady)
{
    if (!p->running || p->stopping)
	return 0;

    BObolLodWorkItem item;
    item.id = bobol_nonzero_identity_take(p->nextTaskId);
    item.task = task;
    item.submittedMicroseconds = std::max<int64_t>(1, bu_gettime());
    item.retargetActiveDemand = skipActiveDuplicate ? true : false;
    if (item.task.generation == 0) {
	if (p->activeGeneration == 0) {
	    bobol_identity_advance(p->nextGeneration);
	    p->activeGeneration = p->nextGeneration;
	}
	item.task.generation = p->activeGeneration;
    }


    if (skipActiveDuplicate &&
	(lod_update_active_request_demand_unlocked(p, activeKey,
	    task.request, item.task.generation, replayReady) ||
	 lod_request_key_recorded_unlocked(p, activeKey))) {
	return 0;
    }

    if (lod_generation_cancelled_unlocked(
	    p, item.task.generation) ||
	p->inFlight >= p->maxActiveTasks ||
	(task.publishResult &&
	 p->results.size() + p->resultReservations >=
	    p->maxQueuedResults) ||
	(p->cacheWriterEnabled && task.writeCache && task.cacheWrite &&
	 p->cacheWrites.size() + p->cacheWriteInFlight +
	    p->cacheWriteReservations >= p->maxQueuedCacheWrites)) {
	p->rejectedTasks++;
	return 0;
    }

    const uint64_t id = item.id;
    const uint64_t generation = item.task.generation;
    const SbBool publishResult = item.task.publishResult;
    const SbBool reserveCacheWrite =
	p->cacheWriterEnabled && item.task.writeCache && item.task.cacheWrite;
    const int qualityTier = item.task.request.qualityTier;
    const int dispatchClass = item.task.dispatchClass;
    const int64_t submittedMicroseconds = item.submittedMicroseconds;
    p->pending.push_back(std::move(item));
    p->pendingDispatchCounts[dispatchClass]++;
    p->pendingQualityCounts[qualityTier]++;
    p->activeRequestKeyCounts[activeKey.getString()]++;
    if (skipActiveDuplicate && publishResult &&
	task.request.coalesceAssetProducer &&
	activeKey.getLength() > 0) {
	BObolSharedProducer producer;
	producer.taskId = id;
	producer.producerGeneration = generation;
	producer.submittedMicroseconds = submittedMicroseconds;
	const auto previous = p->sharedProducers.find(activeKey.getString());
	if (previous != p->sharedProducers.end()) {
	    /* Preserve wakeups owed to other generations while the new task
	     * resolves demand that arrived after the previous payload. */
	    producer.publication = previous->second.publication;
	    producer.leases = std::move(previous->second.leases);
	    lod_shared_producer_erase_unlocked(p, previous);
	}
	BObolSharedProducerLease lease;
	lease.demand = task.request;
	lease.deliveredPublication = producer.publication;
	producer.leases.emplace(generation, std::move(lease));
	p->sharedProducers[activeKey.getString()] = std::move(producer);
	p->sharedProducerTaskKeys[id] = activeKey.getString();
    }
    (void)lod_update_active_request_demand_unlocked(
	p, activeKey, task.request, generation);
    p->generationTaskCounts[generation]++;
    p->generationPendingTaskCounts[generation]++;
    lod_generation_pending_time_add_unlocked(
	p, generation, submittedMicroseconds);
    p->taskGenerations[id] = generation;
    if (publishResult)
	p->resultReservations++;
    if (reserveCacheWrite)
	p->cacheWriteReservations++;
    p->inFlight++;
    return id;
}

static uint64_t
lod_service_submit_task(BObolLodServicePrivate *p,
			const BObolLodTask &task,
			SbBool skipActiveDuplicate)
{
    const SbString activeKey = lod_request_active_key(task.request);
    uint64_t id = 0;
    SbBool replayReady = FALSE;
    {
	std::lock_guard<std::mutex> lock(p->mutex);
	id = lod_service_submit_task_unlocked(
	    p, task, activeKey, skipActiveDuplicate, &replayReady);
    }

    if (id)
	p->workerCv.notify_all();
    if (replayReady)
	lod_notify_result_ready(p);
    return id;
}

uint64_t
BObolLodService::submit(const BObolLodTask &task)
{
    return lod_service_submit_task(this->p, task, FALSE);
}

uint64_t
BObolLodService::submitIfNotActive(const BObolLodTask &task)
{
    return lod_service_submit_task(this->p, task, TRUE);
}

SbBool
BObolLodService::tryPublishIntermediateResult(
    uint64_t generation, BObolLodResult &&result)
{
    if (!generation || !lod_defer_intermediate_result(
	    this->p, generation, std::move(result)))
	return FALSE;

    /* Opportunistically publish without waiting for the outer lock.  If it is
     * busy, the mailbox remains authoritative and an idle worker or the next
     * presentation drain will promote it. */
    (void)lod_promote_deferred_intermediate_results(
	this->p, false, false);
    this->p->workerCv.notify_all();
    return TRUE;
}

size_t
BObolLodService::submitBatch(
    const std::vector<BObolLodTask> &tasks,
    std::vector<uint64_t> &taskIds,
    SbBool skipActiveDuplicates)
{
    taskIds.assign(tasks.size(), 0);
    if (tasks.empty())
	return 0;

    /*
     * Stable request keys are pure task data.  Build them before taking the
     * shared queue lock so workers can keep completing prior requests while
     * the producer prepares this wave.
     */
    std::vector<SbString> activeKeys;
    activeKeys.reserve(tasks.size());
    for (const BObolLodTask &task : tasks)
	activeKeys.push_back(lod_request_active_key(task.request));

    size_t accepted = 0;
    SbBool replayReady = FALSE;
    {
	std::lock_guard<std::mutex> lock(this->p->mutex);
	this->p->activeRequestKeyCounts.reserve(
	    this->p->activeRequestKeyCounts.size() + tasks.size());
	this->p->taskGenerations.reserve(
	    this->p->taskGenerations.size() + tasks.size());
	for (size_t i = 0; i < tasks.size(); ++i) {
	    taskIds[i] = lod_service_submit_task_unlocked(
		this->p, tasks[i], activeKeys[i],
		skipActiveDuplicates ? TRUE : FALSE, &replayReady);
	    if (taskIds[i])
		++accepted;
	}
    }

    if (accepted)
	this->p->workerCv.notify_all();
    if (replayReady)
	lod_notify_result_ready(this->p);
    return accepted;
}

SbBool
BObolLodService::updateActiveRequestDemand(
    const BObolLodRequest &request, uint64_t generation)
{
    const SbString key = lod_request_active_key(request);

    SbBool replayReady = FALSE;
    SbBool recorded = FALSE;
    {
	std::lock_guard<std::mutex> lock(this->p->mutex);
	recorded = lod_update_active_request_demand_unlocked(
	    this->p, key, request, generation, &replayReady);
    }
    if (replayReady)
	lod_notify_result_ready(this->p);
    return recorded;
}

SbBool
BObolLodService::hasActiveRequest(
    const BObolLodRequest &request) const
{
    const SbString key = lod_request_active_key(request);

    std::lock_guard<std::mutex> lock(this->p->mutex);
    return lod_request_key_recorded_unlocked(this->p, key);
}

static size_t
lod_result_estimated_presentation_bytes(const BObolLodResult &result)
{
    if (result.resultKind != BOBOL_LOD_RESULT_MESH &&
	result.resultKind != BOBOL_LOD_RESULT_FULL_DETAIL)
	return 0;
    const auto saturatingAdd = [](size_t left, size_t right) {
	return right > SIZE_MAX - left ? SIZE_MAX : left + right;
    };
    const auto saturatingMultiply = [](size_t left, size_t right) {
	return left && right > SIZE_MAX / left ? SIZE_MAX : left * right;
    };
    size_t bytes = 0;
    bytes = saturatingAdd(bytes,
	saturatingMultiply(result.mesh.points.size(), sizeof(SbVec3f)));
    bytes = saturatingAdd(bytes,
	saturatingMultiply(result.mesh.normals.size(), sizeof(SbVec3f)));
    bytes = saturatingAdd(bytes,
	saturatingMultiply(result.mesh.coordIndex.size(), sizeof(int32_t)));
    bytes = saturatingAdd(bytes,
	saturatingMultiply(result.mesh.faceIndex.size(), sizeof(int32_t)));
    bytes = saturatingAdd(bytes,
	saturatingMultiply(result.mesh.vertexIndex.size(), sizeof(int32_t)));
    if (!result.progressiveMesh && result.preparedCadGeometry)
	bytes = saturatingAdd(bytes,
	    bobol_database_part_geometry_estimate_bytes(
		*result.preparedCadGeometry));
    size_t counted = 0;
    counted = saturatingAdd(counted,
	saturatingMultiply(static_cast<size_t>(
	    std::min<uint64_t>(result.counts.pointCount, SIZE_MAX)),
	    sizeof(SbVec3f)));
    counted = saturatingAdd(counted,
	saturatingMultiply(static_cast<size_t>(
	    std::min<uint64_t>(result.counts.faceCount, SIZE_MAX)),
	    3u * sizeof(int32_t)));
    counted = saturatingAdd(counted,
	saturatingMultiply(static_cast<size_t>(
	    std::min<uint64_t>(result.counts.normalCount, SIZE_MAX)),
	    sizeof(SbVec3f)));
    counted = std::max(counted, static_cast<size_t>(
	std::min<uint64_t>(result.counts.byteCount, SIZE_MAX)));
    return std::max(bytes, counted);
}

enum class BObolSharedReplayFilter : uint8_t {
    ANY = 0,
    GENERATION,
    MATCHING
};

static size_t
lod_drain_shared_replays_unlocked(BObolLodServicePrivate *p,
	std::vector<BObolLodResult> &results, BObolSharedReplayFilter filter,
	uint64_t generation, const std::vector<BObolLodRequest> *requests,
	size_t maxResults)
{
    if (!p || !maxResults)
	return 0;

    size_t count = 0;
    for (auto producer = p->sharedProducers.begin();
	 producer != p->sharedProducers.end() && count < maxResults;) {
	BObolSharedProducer &state = producer->second;
	for (auto lease = state.leases.begin();
	     lease != state.leases.end() && count < maxResults;) {
	    if (lease->second.deliveredPublication >= state.publication ||
		(filter == BObolSharedReplayFilter::GENERATION &&
		 lease->first != generation)) {
		++lease;
		continue;
	    }

	    BObolLodResult replay = lod_shared_producer_replay_result(
		lease->first, lease->second.demand);
	    if (filter == BObolSharedReplayFilter::MATCHING) {
		SbBool matched = FALSE;
		if (requests) {
		    for (const BObolLodRequest &request : *requests) {
			if (bobol_lod_result_matches_request(replay, request)) {
			    matched = TRUE;
			    break;
			}
		    }
		}
		if (!matched) {
		    ++lease;
		    continue;
		}
	    }

	    results.push_back(std::move(replay));
	    lease->second.deliveredPublication = state.publication;
	    ++count;
	    if (state.state == BObolSharedProducerState::RESULT)
		lease = state.leases.erase(lease);
	    else
		++lease;
	}

	if (state.state == BObolSharedProducerState::RESULT &&
	    state.leases.empty()) {
	    producer = lod_shared_producer_erase_unlocked(p, producer);
	} else {
	    ++producer;
	}
    }
    return count;
}

size_t
BObolLodService::drainResults(std::vector<BObolLodResult> &results,
				size_t maxResults,
				size_t maxEstimatedBytes)
{
    this->p->deferredIntermediateNotificationPending.store(
	false, std::memory_order_release);
    (void)lod_promote_deferred_intermediate_results(this->p, true, false);
    size_t count = 0;
    size_t estimatedBytes = 0;
    std::lock_guard<std::mutex> lock(this->p->mutex);

    while (!this->p->results.empty() &&
	   (maxResults == 0 || count < maxResults)) {
	const size_t frontBytes = lod_result_estimated_presentation_bytes(
	    this->p->results.front());
	if (count && maxEstimatedBytes &&
	    (estimatedBytes >= maxEstimatedBytes ||
	     frontBytes > maxEstimatedBytes - estimatedBytes))
	    break;
	lod_queued_result_request_key_remove_unlocked(
	    this->p, this->p->results.front().request);
	this->p->resultSlots.erase(
	    lod_result_slot_map_key(this->p->results.front()));
	lod_generation_count_remove_unlocked(
	    this->p->generationResultCounts,
	    this->p->results.front().generation);
	lod_shared_owner_result_drained_unlocked(
	    this->p, this->p->results.front());
	results.push_back(std::move(this->p->results.front()));
	this->p->results.pop_front();
	estimatedBytes = frontBytes > SIZE_MAX - estimatedBytes ?
	    SIZE_MAX : estimatedBytes + frontBytes;
	count++;
    }

    const size_t replayLimit = maxResults ? maxResults - count : SIZE_MAX;
    count += lod_drain_shared_replays_unlocked(
	this->p, results, BObolSharedReplayFilter::ANY, 0, NULL,
	replayLimit);
    if (count)
	this->p->workerCv.notify_all();

    return count;
}

size_t
BObolLodService::drainGenerationResults(
    std::vector<BObolLodResult> &results, uint64_t generation,
    size_t maxResults, size_t maxEstimatedBytes)
{
    if (generation == 0)
	return 0;

    this->p->deferredIntermediateNotificationPending.store(
	false, std::memory_order_release);
    (void)lod_promote_deferred_intermediate_results(this->p, true, false);
    size_t count = 0;
    size_t estimatedBytes = 0;
    std::lock_guard<std::mutex> lock(this->p->mutex);

    for (std::list<BObolLodResult>::iterator it =
	     this->p->results.begin(); it != this->p->results.end();) {
	if (maxResults != 0 && count >= maxResults)
	    break;
	if (it->generation != generation) {
	    ++it;
	    continue;
	}

	const size_t resultBytes =
	    lod_result_estimated_presentation_bytes(*it);
	if (count && maxEstimatedBytes &&
	    (estimatedBytes >= maxEstimatedBytes ||
	     resultBytes > maxEstimatedBytes - estimatedBytes))
	    break;

	lod_queued_result_request_key_remove_unlocked(
	    this->p, it->request);
	this->p->resultSlots.erase(lod_result_slot_map_key(*it));
	lod_generation_count_remove_unlocked(
	    this->p->generationResultCounts, generation);
	lod_shared_owner_result_drained_unlocked(this->p, *it);
	results.push_back(std::move(*it));
	it = this->p->results.erase(it);
	estimatedBytes = resultBytes > SIZE_MAX - estimatedBytes ?
	    SIZE_MAX : estimatedBytes + resultBytes;
	count++;
    }

    const size_t replayLimit = maxResults ? maxResults - count : SIZE_MAX;
    count += lod_drain_shared_replays_unlocked(
	this->p, results, BObolSharedReplayFilter::GENERATION, generation,
	NULL, replayLimit);
    if (count)
	this->p->workerCv.notify_all();

    return count;
}

size_t
BObolLodService::drainMatchingResults(
    std::vector<BObolLodResult> &results,
    const std::vector<BObolLodRequest> &requests,
    size_t maxResults)
{
    if (requests.empty())
	return 0;

    this->p->deferredIntermediateNotificationPending.store(
	false, std::memory_order_release);
    (void)lod_promote_deferred_intermediate_results(this->p, true, false);
    size_t count = 0;
    std::lock_guard<std::mutex> lock(this->p->mutex);

    for (std::list<BObolLodResult>::iterator it =
	     this->p->results.begin(); it != this->p->results.end();) {
	if (maxResults != 0 && count >= maxResults)
	    break;

	SbBool matched = FALSE;
	for (size_t i = 0; i < requests.size(); i++) {
	    if (bobol_lod_result_matches_request(*it, requests[i])) {
		matched = TRUE;
		break;
	    }
	}
	if (!matched) {
	    ++it;
	    continue;
	}

	lod_queued_result_request_key_remove_unlocked(
	    this->p, it->request);
	this->p->resultSlots.erase(lod_result_slot_map_key(*it));
	lod_generation_count_remove_unlocked(
	    this->p->generationResultCounts, it->generation);
	lod_shared_owner_result_drained_unlocked(this->p, *it);
	results.push_back(std::move(*it));
	it = this->p->results.erase(it);
	count++;
    }

    const size_t replayLimit = maxResults ? maxResults - count : SIZE_MAX;
    count += lod_drain_shared_replays_unlocked(
	this->p, results, BObolSharedReplayFilter::MATCHING, 0, &requests,
	replayLimit);
    if (count)
	this->p->workerCv.notify_all();

    return count;
}

BObolLodSubscriberId
BObolLodService::subscribeResultReady(BObolLodResultReadyCB callback,
					void *userData)
{
    if (!callback)
	return 0;

    std::lock_guard<std::mutex> lock(this->p->mutex);

    BObolLodSubscriber subscriber;
    subscriber.id = bobol_nonzero_identity_take(
	this->p->nextSubscriberId);
    subscriber.callback = callback;
    subscriber.userData = userData;
    subscriber.active = TRUE;
    this->p->subscribers.push_back(subscriber);

    return subscriber.id;
}

void
BObolLodService::unsubscribeResultReady(BObolLodSubscriberId id)
{
    if (id == 0)
	return;

    std::unique_lock<std::mutex> lock(this->p->mutex);

    for (size_t i = 0; i < this->p->subscribers.size(); i++) {
	if (this->p->subscribers[i].id != id)
	    continue;

	this->p->subscribers[i].active = FALSE;
	const size_t localReservations =
	    lod_callback_dispatch_reservations(this->p, id);
	this->p->subscriberCv.wait(lock, [this, id, localReservations] {
		for (size_t j = 0; j < this->p->subscribers.size(); j++) {
		    if (this->p->subscribers[j].id == id)
			return this->p->subscribers[j].inFlight <=
			    localReservations;
		}
		return true;
	});
	for (size_t j = 0; j < this->p->subscribers.size(); j++) {
	    if (this->p->subscribers[j].id == id) {
		this->p->subscribers.erase(
		    this->p->subscribers.begin() + (long)j);
		break;
	    }
	}
	return;
    }
}


// Local Variables:
// tab-width: 8
// mode: C++
// c-basic-offset: 4
// indent-tabs-mode: t
// c-file-style: "stroustrup"
// End:
// ex: shiftwidth=4 tabstop=8
