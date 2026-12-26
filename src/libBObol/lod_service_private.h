/*              L O D _ S E R V I C E _ P R I V A T E . H
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 */

#ifndef BOBOL_LOD_SERVICE_PRIVATE_H
#define BOBOL_LOD_SERVICE_PRIVATE_H

#include "bu/env.h"
#include "bu/log.h"
#include "bu/parallel.h"
#include "bu/str.h"
#include "bu/datetime.h"

#include "BObol/BDrawCache.h"
#include "BObol/BLodService.h"
#include "BObol/BMeshLodCache.h"

#include "database_source_realization.h"
#include "cad_publication_private.h"
#include "draw_cache_private.h"
#include "identity_counter_private.h"
#include "lod_coverage_preview_private.h"
#include "lod_coordinator_private.h"
#include "lod_service_providers_private.h"
#include "parallel_budget_private.h"

#include "raytrace.h"
#include "rt/db_io.h"
#include "rt/view.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <condition_variable>
#include <deque>
#include <iomanip>
#include <list>
#include <limits>
#include <map>
#include <mutex>
#include <new>
#include <set>
#include <sstream>
#include <string.h>
#include <thread>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#if !defined(_WIN32)
#  include <sys/resource.h>
#  include <unistd.h>
#endif


struct BObolLodWorkItem {
    uint64_t id;
    BObolLodTask task;
    int64_t submittedMicroseconds = 0;
    /* Only submitIfNotActive work has a mutable demand record.  Plain submit
     * may intentionally enqueue several stages with one stable key, and must
     * continue executing each stage against its own request. */
    bool retargetActiveDemand = false;
    /* Service-local admission is reserved when the worker dequeues the task.
     * Preserve the exact charge so a later limit change or an oversized task
     * cannot subtract bytes which this item never reserved. */
    size_t reservedWorkingSetBytes = 0;
    bool exceedsServiceWorkingSetLimit = false;
};

struct BObolLodCacheWriteItem {
    BObolLodResult result;
    BObolLodCacheWriteProc write;
    void *writeData;
};

enum class BObolSharedProducerState : uint8_t {
    BUILDING = 0,
    RESULT
};

struct BObolSharedProducerLease {
    BObolLodRequest demand;
    uint64_t deliveredPublication = 0;
};

struct BObolSharedProducer {
    uint64_t taskId = 0;
    uint64_t producerGeneration = 0;
    uint64_t publication = 0;
    int64_t submittedMicroseconds = 0;
    int64_t executionStartedMicroseconds = 0;
    bool cpuAdmissionWaiting = false;
    bool transientMemoryAdmissionWaiting = false;
    BObolSharedProducerState state = BObolSharedProducerState::BUILDING;
    std::unordered_map<uint64_t, BObolSharedProducerLease> leases;
};

/* Worker-owned progress is published without taking the service mutex.  A
 * cold mesh producer holds its resident-asset mutex for most of realization,
 * so acquiring the outer service lock from a cache callback would invert the
 * service -> resident lock order.  The short record-local transition mutex
 * makes each stage/timing snapshot coherent without entering that hierarchy. */
struct BObolLodProducerProgressRecord {
    uint64_t ownerGeneration = 0;
    std::string activeKey;
    int64_t taskStartedMicroseconds = 0;
    uint64_t queueWaitMicroseconds = 0;
    uint64_t sourceFaceCount = 0;
    uint64_t sourcePointCount = 0;
    uint64_t sourceByteCount = 0;
    std::atomic<bool> active {true};
    std::atomic<int> stage {BOBOL_LOD_PRODUCER_STAGE_NONE};
    std::atomic<uint64_t> completedUnits {0};
    std::atomic<uint64_t> totalUnits {0};
    mutable std::mutex transitionMutex;
    int64_t stageStartedMicroseconds = 0;

    struct Snapshot {
	SbBool active = FALSE;
	int stage = BOBOL_LOD_PRODUCER_STAGE_NONE;
	uint64_t completedUnits = 0;
	uint64_t totalUnits = 0;
	uint64_t queueWaitMicroseconds = 0;
	uint64_t elapsedMicroseconds = 0;
	uint64_t stageElapsedMicroseconds = 0;
	uint64_t sourceFaceCount = 0;
	uint64_t sourcePointCount = 0;
	uint64_t sourceByteCount = 0;
    };

    static uint64_t elapsed(int64_t started, int64_t now)
    {
	return started > 0 && now > started ?
	    static_cast<uint64_t>(now - started) : 0;
    }

    void publish(int nextStage, uint64_t completed, uint64_t total)
    {
	if (nextStage <= BOBOL_LOD_PRODUCER_STAGE_NONE ||
	    nextStage >= BOBOL_LOD_PRODUCER_STAGE_COUNT)
	    return;
	if (total && completed > total)
	    completed = total;
	std::lock_guard<std::mutex> lock(this->transitionMutex);
	const int current = stage.load(std::memory_order_acquire);
	if (current != nextStage) {
	    completedUnits.store(completed, std::memory_order_relaxed);
	    totalUnits.store(total, std::memory_order_relaxed);
	    stageStartedMicroseconds = bu_gettime();
	    stage.store(nextStage, std::memory_order_release);
	    return;
	}
	/* A bounded parallel classifier may finish ranges out of order.  Never
	 * let a late callback move the visible counter backwards. */
	totalUnits.store(total, std::memory_order_relaxed);
	uint64_t observed = completedUnits.load(std::memory_order_relaxed);
	while (observed < completed &&
	       !completedUnits.compare_exchange_weak(observed, completed,
		   std::memory_order_release, std::memory_order_relaxed)) {
	}
    }

    void finish(void)
    {
	std::lock_guard<std::mutex> lock(this->transitionMutex);
	active.store(false, std::memory_order_release);
    }

    Snapshot snapshot(int64_t now) const
    {
	Snapshot result;
	std::lock_guard<std::mutex> lock(this->transitionMutex);
	result.active = active.load(std::memory_order_acquire) ? TRUE : FALSE;
	result.stage = stage.load(std::memory_order_acquire);
	result.totalUnits = totalUnits.load(std::memory_order_relaxed);
	result.completedUnits = std::min(
	    result.totalUnits ? result.totalUnits : UINT64_MAX,
	    completedUnits.load(std::memory_order_acquire));
	result.queueWaitMicroseconds = queueWaitMicroseconds;
	result.elapsedMicroseconds = elapsed(taskStartedMicroseconds, now);
	result.stageElapsedMicroseconds = elapsed(stageStartedMicroseconds, now);
	result.sourceFaceCount = sourceFaceCount;
	result.sourcePointCount = sourcePointCount;
	result.sourceByteCount = sourceByteCount;
	return result;
    }
};

class BObolLodProducerProgressScope {
public:
    explicit BObolLodProducerProgressScope(
	const std::shared_ptr<BObolLodProducerProgressRecord> &value) :
	record(value)
    {
    }

    ~BObolLodProducerProgressScope()
    {
	if (record)
	    record->finish();
    }

private:
    std::shared_ptr<BObolLodProducerProgressRecord> record;
};

struct BObolLodResultSlotMapKey {
    std::string databaseId;
    std::string occurrence;
    std::string providerId;
    uint64_t generation = 0;
    uint64_t sourceRoutingId = 0;
    uint64_t sourcePopulationEpoch = 0;
    int drawMode = 0;
    int resultKind = 0;
    int proxyKind = 0;

    bool operator==(const BObolLodResultSlotMapKey &other) const
    {
	return generation == other.generation &&
	    sourceRoutingId == other.sourceRoutingId &&
	    sourcePopulationEpoch == other.sourcePopulationEpoch &&
	    drawMode == other.drawMode &&
	    resultKind == other.resultKind &&
	    proxyKind == other.proxyKind &&
	    databaseId == other.databaseId &&
	    occurrence == other.occurrence &&
	    providerId == other.providerId;
    }
};

struct BObolLodResultSlotMapKeyHash {
    size_t operator()(const BObolLodResultSlotMapKey &key) const
    {
	size_t hash = std::hash<std::string>()(key.databaseId);
	const auto combine = [&hash](size_t value) {
	    hash ^= value + static_cast<size_t>(0x9e3779b9U) +
		(hash << 6) + (hash >> 2);
	};
	combine(std::hash<std::string>()(key.occurrence));
	combine(std::hash<std::string>()(key.providerId));
	combine(std::hash<uint64_t>()(key.generation));
	combine(std::hash<uint64_t>()(key.sourceRoutingId));
	combine(std::hash<uint64_t>()(key.sourcePopulationEpoch));
	combine(std::hash<int>()(key.drawMode));
	combine(std::hash<int>()(key.resultKind));
	combine(std::hash<int>()(key.proxyKind));
	return hash;
    }
};

/* An intermediate publication is owned by one active producer, regardless of
 * whether successive callbacks describe temporary coverage, a growing
 * spatial page set, or a global mesh prefix.  Keeping one deferred value per
 * producer bounds lock-contention recovery without retaining every transient
 * geometry snapshot. */
struct BObolDeferredIntermediateKey {
    uint64_t generation = 0;
    std::string activeKey;

    bool operator==(const BObolDeferredIntermediateKey &other) const
    {
	return generation == other.generation && activeKey == other.activeKey;
    }
};

struct BObolDeferredIntermediateKeyHash {
    size_t operator()(const BObolDeferredIntermediateKey &key) const
    {
	size_t hash = std::hash<std::string>()(key.activeKey);
	hash ^= std::hash<uint64_t>()(key.generation) +
	    static_cast<size_t>(0x9e3779b9U) + (hash << 6) + (hash >> 2);
	return hash;
    }
};

inline BObolLodResultSlotMapKey
lod_result_slot_map_key(const BObolLodResult &result)
{
    const BObolLodRequest &request = result.request;
    BObolLodResultSlotMapKey key;
    key.databaseId = request.databaseId.getString();
    if (request.occurrenceKey.getLength() > 0)
	key.occurrence = request.occurrenceKey.getString();
    else if (request.objectPath.getLength() > 0)
	key.occurrence = request.objectPath.getString();
    else
	key.occurrence = request.objectName.getString();
    key.providerId = request.providerId.getString();
    key.generation = result.generation;
    key.sourceRoutingId = request.sourceRoutingId.value();
    key.sourcePopulationEpoch = request.sourcePopulationEpoch.value();
    key.drawMode = request.drawMode;
    key.resultKind = result.resultKind;
    key.proxyKind = result.resultKind == BOBOL_LOD_RESULT_PROXY ?
	result.proxy.kind : 0;
    return key;
}

struct BObolLodSubscriber {
    BObolLodSubscriber(void) :
	id(0),
	callback(NULL),
	userData(NULL),
	active(FALSE),
	inFlight(0)
    {
    }

    BObolLodSubscriberId id;
    BObolLodResultReadyCB callback;
    void *userData;
    SbBool active;
    size_t inFlight;
};

static size_t
lod_default_working_set_limit(void)
{
    const size_t mebibyte = 1024ULL * 1024ULL;
    const size_t gibibyte = 1024ULL * mebibyte;
    size_t totalBytes = 0;
    size_t availableBytes = 0;
    const bool haveTotal = bu_mem(BU_MEM_ALL, &totalBytes) >= 0 &&
	totalBytes > 0;
    const bool haveAvailable = bu_mem(BU_MEM_AVAIL, &availableBytes) >= 0 &&
	availableBytes > 0;
    size_t allowance = gibibyte;
    if (haveTotal)
	allowance = std::min(allowance,
	    std::max(mebibyte, totalBytes / 8));
    if (haveAvailable)
	allowance = std::min(allowance,
	    std::max(mebibyte, availableBytes / 4));
    return std::max(mebibyte, allowance);
}

static size_t
lod_default_resident_mesh_limit(void)
{
    const size_t mebibyte = 1024ULL * 1024ULL;
    const size_t gibibyte = 1024ULL * mebibyte;
    const size_t floor = 256ULL * mebibyte;
    const char *configured = getenv("BOBOL_LOD_RESIDENT_LIMIT_BYTES");
    if (configured && configured[0]) {
	char *end = NULL;
	const unsigned long long value = strtoull(configured, &end, 10);
	if (end && end != configured && *end == '\0') {
	    if (value > static_cast<unsigned long long>(SIZE_MAX))
		return SIZE_MAX;
	    return static_cast<size_t>(value);
	}
    }
    size_t totalBytes = 0;
    const bool haveTotal = bu_mem(BU_MEM_ALL, &totalBytes) >= 0 &&
	totalBytes > 0;

    /*
     * Retained CPU geometry coexists with the database, persistent-cache
     * mappings, transient topology work, GUI state, and a GPU-side copy.
     * Reserve most host memory for those consumers while still allowing a
     * realistic multi-gigabyte vehicle working set on a capable machine.
     */
    size_t allowance = 4 * gibibyte;
    if (haveTotal)
	allowance = std::min(allowance,
	    std::max(floor, totalBytes / 8));
    size_t availableBytes = 0;
    if (bu_mem(BU_MEM_AVAIL, &availableBytes) >= 0 && availableBytes > 0)
	allowance = std::min(allowance,
	    std::max(floor, availableBytes / 3));
    /* This is the durable resident ceiling, not the transient admission
     * governor above.  Installed capacity supplies the normal share, while
     * the startup available-memory sample prevents concurrent viewers from
     * each claiming that same share.  Concurrent topology work remains
     * bounded by the separate working-set governor.  The conservative
     * one-eighth-RAM capacity share accounts for the fact that one logical
     * prefix may also be referenced by a prepared renderer record and a GL
     * driver allocation.  The available-memory cap prevents a second viewer
     * or another application from independently spending the same physical
     * headroom. */
    return std::max(floor, allowance);
}

/* A retained prefix may coexist with its renderer allocation and, on OSMesa,
 * software graphics storage in the same physical-memory pool.  Reserving at
 * least half of the available-memory snapshot for those consumers is the
 * highest explicit user override we can offer without presenting an OOM knob. */
static constexpr double LOD_MAX_RESIDENT_AVAILABLE_MEMORY_PERCENT = 50.0;

SbBool bobol_lod_working_set_acquire(size_t estimatedBytes);
void bobol_lod_working_set_release(size_t estimatedBytes);
size_t bobol_lod_working_set_global_limit(void);
size_t bobol_lod_working_set_global_active_bytes(void);
size_t bobol_lod_working_set_global_peak_bytes(void);
size_t bobol_lod_working_set_global_active_tasks(void);
size_t bobol_lod_working_set_global_peak_tasks(void);

struct BObolResidentMeshAsset {
    BObolResidentMeshAsset(void) :
	publishedMinimumCut(-1),
	publishedResidentCut(-1),
	publishedBytes(0),
	publishedBackingPrefixBytes(0),
	useRevision(0),
	orderIndex(SIZE_MAX),
	orientedBoundsPublished(false)
    {
    }

    ~BObolResidentMeshAsset()
    {
	if (lod)
	    bobol_mesh_lod_destroy(lod);
	lod = NULL;
    }

    std::mutex mutex;
    std::string databaseIdentity;
    std::string name;
    struct BObolMeshLod *lod = NULL;
    BObolLodProgressiveMeshPtr mesh;
    struct BObolMeshLodCacheStatus status =
	BOBOL_MESH_LOD_CACHE_STATUS_INIT;
    /* A source-limited spatial build owns complete whole-object coverage plus
     * any locally validated pages here.  The result queue only borrows shared
     * immutable geometry; retaining ownership at the asset level prevents a
     * later view request from falling back to an empty page set. */
    std::vector<BObolLodPresentationLayer> limitedSpatialLayers;
    /* Planner-side summaries avoid retaining every immutable source
     * generation merely to decide whether a stable trim is necessary. */
    std::atomic<int> publishedMinimumCut;
    std::atomic<int> publishedResidentCut;
    /* Total service-owned CPU bytes for this asset: the renderer-neutral
     * immutable prefix plus the opened cache handle and any reloadable cache
     * prefix arrays. */
    std::atomic<size_t> publishedBytes;
    /* Reloadable arrays duplicated temporarily by the cache reader.  Stable
     * maintenance releases these after the immutable generation is
     * published; fixed hierarchy/header state remains in publishedBytes. */
    std::atomic<size_t> publishedBackingPrefixBytes;
    /* An eviction plan is valid only while no later realization has acquired
     * this asset.  This prevents a quiet-view reclamation queued just before
     * renewed input from retiring the asset underneath that new request. */
    std::atomic<uint64_t> useRevision;
    size_t orderIndex;
    /* The draw-asset record is the coverage path's O(1) metadata carrier.
     * Publish the hierarchy OBB there once; never make discovery reopen the
     * much larger PoP payload merely to improve a terminal proxy. */
    bool orientedBoundsPublished;
};

struct BObolResidentMeshDemandValue {
    int cut = -1;
    unsigned int channelMask = 0;
    std::vector<uint32_t> chunkIds;

    bool operator==(const BObolResidentMeshDemandValue &other) const
    {
	return cut == other.cut && channelMask == other.channelMask &&
	    chunkIds == other.chunkIds;
    }
};

struct BObolResidentMeshConsumerDemand {
    uint64_t revision = 0;
    /* assets describe revision only while these values match.  Separating
     * observed revision from snapshot revision makes invalidation O(1)
     * without pretending the prior asset map is current. */
    uint64_t snapshotRevision = 0;
    // Resident-asset mutation epoch for which this snapshot was fully
    // compacted.  Zero means the snapshot was recorded while workers were
    // active and must be retried.
    uint64_t residentRevision = 0;
    std::unordered_map<std::string, BObolResidentMeshDemandValue> assets;
    size_t planningCursor = 0;
    size_t planningProjectedResidentBytes = 0;
    size_t planningCandidateCount = 0;
    size_t completedCandidateCount = 0;
    uint64_t completedPlanRevision = 0;
    uint64_t planningResidentRevision = 0;
    SbBool planning = FALSE;
};

struct BObolResidentMeshCompactionTarget {
    int cut = -1;
    unsigned int channelMask = 0;
    /* Exact stable working set for a chunked asset.  Empty retains the
     * ordinary unchunked-prefix interpretation of cut. */
    std::vector<BObolLodChunkCut> chunkCuts;
    SbBool evict = FALSE;
    uint64_t useRevision = 0;
    uint64_t demandEpoch = 0;
    uint64_t revision = 0;
};

struct BObolResidentMeshCompactionWork {
    std::string assetKey;
    std::shared_ptr<BObolResidentMeshAsset> resident;
    BObolResidentMeshCompactionTarget target;
    std::vector<uint64_t> consumers;
    size_t estimatedWorkingSetBytes = 0;
};

/*
 * BObolLodService concurrency contract
 * ------------------------------------
 *
 * Lock order:
 *   1. BObolLodServicePrivate::mutex (queue/generation/subscriber/service
 *      residency maps)
 *   2. BObolResidentMeshAsset::mutex (one retained asset)
 *   3. BObolLodServicePrivate::residentMeshAdmissionMutex (short stable-byte
 *      reservation accounting)
 *
 * Code which needs both must acquire them in that order.  Expensive provider,
 * cache, mesh-preparation, Coin/presentation, and subscriber callbacks execute
 * with neither lock held.  The callback collector reserves subscribers under
 * the service lock, drops it, invokes callbacks, and reacquires it only to
 * release each reservation.
 *
 * Ownership:
 *   - pending/completed/cache queues and generation tables are pump/service
 *     mutex owned;
 *   - deferred intermediate results are protected by
 *     deferredIntermediateMutex.  No code may acquire the service mutex while
 *     holding that mailbox lock; promotion takes service then mailbox;
 *   - realization callbacks and task-local payloads are worker owned;
 *   - diagnostic byte/count summaries used without the service lock are
 *     atomic;
 *   - resident growth reservations are protected by the admission mutex.
 *     It is a leaf lock: code holding it must not acquire either the service
 *     or a resident-asset mutex;
 *   - resident mesh arrays are guarded by the resident mutex and published as
 *     immutable shared objects;
 *   - Coin nodes and fields are never mutated by this service and remain
 *     presentation-owner-thread only.
 */
struct BObolLodServicePrivate {
    explicit BObolLodServicePrivate(BObolLodService *newOwner) :
	owner(newOwner),
	running(FALSE),
	stopping(FALSE),
	cacheWriterStopping(FALSE),
	cacheWriterEnabled(FALSE),
	nextTaskId(1),
	nextSubscriberId(1),
	nextGeneration(0),
	activeGeneration(0),
	/*
	 * Large compact sources are planned in 2048-occurrence quiet-view
	 * windows.  Keeping only 256 result reservations forced every such
	 * window through eight producer/publication barriers and, more
	 * importantly, eight whole-scene update traversals.  Pending tasks and
	 * result handles are lightweight; actual concurrent mesh construction
	 * remains independently bounded by worker count and the byte governor.
	 */
	maxActiveTasks(4096),
	maxQueuedResults(2048),
	maxDeferredIntermediateResults(1),
	maxQueuedCacheWrites(2048),
	maxActiveWorkingSetBytes(0),
	maxResidentMeshBytes(0),
	residentMeshLimitPercent(0.0),
	residentMeshLimitBasisBytes(0),
	activeWorkingSetBytes(0),
	executingTasks(0),
	cpuAdmissionWaitingTasks(0),
	transientMemoryAdmissionWaitingTasks(0),
	peakWorkingSetBytes(0),
	peakExecutingTasks(0),
	resultReservations(0),
	cacheWriteReservations(0),
	rejectedTasks(0),
	coalescedResults(0),
	coalescedCacheWrites(0),
	discardedStaleResults(0),
	residentMeshCacheLoads(0),
	residentMeshHits(0),
	residentMeshCompactions(0),
	residentMeshEvictions(0),
	residentMeshBytes(0),
	residentMeshBackingBytes(0),
	residentMeshStableBytes(0),
	residentMeshGrowthReservationBytes(0),
	residentMeshRevision(1),
	residentMeshAdmissionRevision(1),
	deferredIntermediateResultCount(0),
	deferredIntermediateNotificationPending(false),
	residentMeshCompactionsInFlight(0),
	residentMeshCompactionResultCount(0),
	residentMeshCompactionResultReservations(0),
	inFlight(0),
	cacheWriteInFlight(0),
	delayedTasks(0)
    {
	/* This is a concurrent transient-work allowance, not a promise that an
	 * individual mesh can be realized in bounded memory.  The latter needs
	 * streaming/external construction in the provider.  Size the aggregate
	 * allowance from both installed and currently available RAM so adding
	 * CPU workers on a small or already-busy host cannot multiply several
	 * very large topology builds into an avoidable OOM. */
	maxActiveWorkingSetBytes = lod_default_working_set_limit();
	maxResidentMeshBytes = lod_default_resident_mesh_limit();
    }

    BObolLodService *owner;
    mutable std::mutex mutex;
    mutable std::mutex residentMeshAdmissionMutex;
    mutable std::mutex deferredIntermediateMutex;
    mutable std::mutex producerProgressMutex;
    std::condition_variable workerCv;
    std::condition_variable cacheWriterCv;
    std::condition_variable subscriberCv;
    std::vector<std::thread> workers;
    std::thread cacheWriter;
    SbBool running;
    SbBool stopping;
    SbBool cacheWriterStopping;
    SbBool cacheWriterEnabled;
    uint64_t nextTaskId;
    BObolLodSubscriberId nextSubscriberId;
    uint64_t nextGeneration;
    uint64_t activeGeneration;
    size_t maxActiveTasks;
    size_t maxQueuedResults;
    std::atomic<size_t> maxDeferredIntermediateResults;
    size_t maxQueuedCacheWrites;
    size_t maxActiveWorkingSetBytes;
    size_t maxResidentMeshBytes;
    double residentMeshLimitPercent;
    size_t residentMeshLimitBasisBytes;
    size_t activeWorkingSetBytes;
    size_t executingTasks;
    size_t cpuAdmissionWaitingTasks;
    size_t transientMemoryAdmissionWaitingTasks;
    size_t peakWorkingSetBytes;
    size_t peakExecutingTasks;
    size_t resultReservations;
    size_t cacheWriteReservations;
    uint64_t rejectedTasks;
    uint64_t coalescedResults;
    uint64_t coalescedCacheWrites;
    uint64_t discardedStaleResults;
    std::atomic<uint64_t> residentMeshCacheLoads;
    std::atomic<uint64_t> residentMeshHits;
    uint64_t residentMeshCompactions;
    uint64_t residentMeshEvictions;
    /* Updated only when a retained progressive buffer is published or
     * compacted.  Diagnostics/HUD reads must not walk and try-lock every
     * resident asset on the presentation thread. */
    std::atomic<size_t> residentMeshBytes;
    /* Reloadable cache-reader prefix bytes are part of live diagnostics but
     * not the quiet-state residency target.  The transient working-set
     * governor already bounds their concurrent construction. */
    std::atomic<size_t> residentMeshBackingBytes;
    /* Stable immutable renderer bytes are published as one scalar.  Deriving
     * this value from separate total/backing loads allowed a policy reader to
     * observe half of a concurrent accounting replacement. */
    std::atomic<size_t> residentMeshStableBytes;
    /* Protected by residentMeshAdmissionMutex.  Workers reserve optional
     * stable-prefix growth before loading so independent assets cannot all
     * observe the same free capacity.  Minimum useful prefixes are permitted
     * to exceed the soft target, but are still reserved and therefore
     * constrain richer peers. */
    size_t residentMeshGrowthReservationBytes;
    std::atomic<uint64_t> residentMeshRevision;
    std::atomic<uint64_t> residentMeshAdmissionRevision;
    std::deque<BObolLodWorkItem> pending;
    std::map<int, size_t> pendingDispatchCounts;
    std::map<int, size_t> pendingQualityCounts;
    std::list<BObolLodResult> results;
    std::unordered_map<BObolDeferredIntermediateKey, BObolLodResult,
	BObolDeferredIntermediateKeyHash> deferredIntermediateResults;
    std::atomic<size_t> deferredIntermediateResultCount;
    std::atomic<bool> deferredIntermediateNotificationPending;
    std::list<BObolLodCacheWriteItem> cacheWrites;
    std::unordered_map<BObolLodResultSlotMapKey,
	std::list<BObolLodResult>::iterator,
	BObolLodResultSlotMapKeyHash> resultSlots;
    std::unordered_map<BObolLodResultSlotMapKey,
	std::list<BObolLodCacheWriteItem>::iterator,
	BObolLodResultSlotMapKeyHash> cacheWriteSlots;
    std::vector<BObolLodSubscriber> subscribers;
    std::unordered_map<std::string, size_t> activeRequestKeyCounts;
    /* View and policy epochs are demand, not asset identity.  One coalesced
     * cold producer retains the newest request for its stable active key so
     * view-independent page publications do not become stale merely because
     * the camera moved while source preparation continued. */
    std::unordered_map<std::string, BObolLodRequest> latestActiveRequests;
    /* A shared producer has one immutable worker and one explicit lease per
     * interested generation.  Non-owner generations receive a lightweight
     * replay result after each producer publication; the owner alone may
     * receive the demand-specific payload it prepared. */
    std::unordered_map<std::string, BObolSharedProducer> sharedProducers;
    std::unordered_map<uint64_t, std::string> sharedProducerTaskKeys;
    /* A completed producer still owns its request identity until the queued
     * presentation result is drained.  This prevents a fast cache hit from
     * being resubmitted while the GUI intentionally coalesces result waves. */
    std::unordered_map<std::string, size_t> queuedResultRequestKeyCounts;
    std::unordered_map<std::string, std::shared_ptr<BObolResidentMeshAsset>>
	residentMeshes;
    /* Append-only while the service is running.  Stable planning advances a
     * bounded cursor through this vector; unordered_map rehashing therefore
     * cannot invalidate a GUI-frame-spanning plan. */
    std::vector<std::pair<std::string,
	std::shared_ptr<BObolResidentMeshAsset>>> residentMeshOrder;
    std::unordered_map<uint64_t, BObolResidentMeshConsumerDemand>
	residentMeshConsumerDemands;
    std::deque<BObolResidentMeshCompactionWork>
	residentMeshCompactionWork;
    std::unordered_set<std::string> residentMeshCompactionQueuedAssets;
    std::unordered_map<std::string, BObolResidentMeshCompactionTarget>
	residentMeshCompactionTargets;
    uint64_t residentMeshDemandEpoch = 1;
    uint64_t nextResidentMeshCompactionTargetRevision = 1;
    std::unordered_map<uint64_t,
	std::deque<BObolLodResidentCompaction>>
	residentMeshCompactionResults;
    size_t residentMeshCompactionsInFlight;
    size_t residentMeshCompactionResultCount;
    size_t residentMeshCompactionResultReservations;
    std::set<uint64_t> completed;
    std::unordered_map<uint64_t, uint64_t> taskGenerations;
    std::set<uint64_t> cancelledGenerations;
    std::deque<uint64_t> cancelledGenerationOrder;
    std::unordered_map<uint64_t, size_t> generationTaskCounts;
    std::unordered_map<uint64_t, size_t> generationPendingTaskCounts;
    /* Exact enqueue timestamps make queue latency observable without an
     * O(pending task count) scan on every GUI progress sample. */
    std::unordered_map<uint64_t, std::multiset<int64_t>>
	generationPendingTaskTimes;
    std::unordered_map<uint64_t, size_t> generationExecutingTaskCounts;
    std::unordered_map<uint64_t, size_t>
	generationCpuAdmissionWaitingTaskCounts;
    std::unordered_map<uint64_t, size_t>
	generationTransientMemoryAdmissionWaitingTaskCounts;
    std::unordered_map<uint64_t, size_t> generationDelayedTaskCounts;
    std::unordered_map<uint64_t, size_t> generationResultCounts;
    std::unordered_map<uint64_t, size_t> generationCacheWriteCounts;
    uint64_t nextProducerProgressId = 1;
    std::unordered_map<uint64_t,
	std::shared_ptr<BObolLodProducerProgressRecord>> producerProgress;
    size_t inFlight;
    size_t cacheWriteInFlight;
    size_t delayedTasks;
};

/* Cross-TU helpers shared across lod_service*.cpp */
void lod_resident_mesh_revision_advance(std::atomic<uint64_t> &revision);
bool lod_resident_consumer_snapshot_current(
    const BObolResidentMeshConsumerDemand &consumer);
size_t lod_resident_stable_bytes(const BObolLodServicePrivate *p);
SbBool lod_take_resident_compaction_unlocked(
    BObolLodServicePrivate *p, BObolResidentMeshCompactionWork &work);
BObolLodResidentCompaction lod_execute_resident_compaction(
    BObolLodServicePrivate *p, const BObolResidentMeshCompactionWork &work);
void lod_finish_resident_compaction(
    BObolLodServicePrivate *p, const BObolResidentMeshCompactionWork &work,
    BObolLodResidentCompaction &&result);

size_t lod_generation_count_unlocked(
    const std::unordered_map<uint64_t, size_t> &counts, uint64_t generation);
SbString lod_request_active_key(const BObolLodRequest &request);
std::shared_ptr<BObolLodProducerProgressRecord> lod_producer_progress_begin(
    BObolLodServicePrivate *p, uint64_t generation,
    const BObolLodRequest &request);
int lod_producer_stage_display_priority(int stage);
BObolSharedProducer *lod_shared_producer_unlocked(
    BObolLodServicePrivate *p, const SbString &key);
const BObolSharedProducer *lod_shared_producer_unlocked(
    const BObolLodServicePrivate *p, const SbString &key);
BObolSharedProducer *lod_shared_producer_for_task_unlocked(
    BObolLodServicePrivate *p, uint64_t taskId);
SbBool lod_producer_cancelled_unlocked(
    const BObolLodServicePrivate *p, uint64_t generation,
    const BObolLodRequest &request);
SbBool lod_task_dependencies_ready(
    const BObolLodServicePrivate *p, const BObolLodTask &task);
bool lod_raw_import_fits_address_space(const BObolLodRequest &request);
SbBool lod_task_working_set_available(
    const BObolLodServicePrivate *p, const BObolLodTask &task);
void lod_notify_result_ready(BObolLodServicePrivate *p);
size_t lod_shared_pending_replay_count_unlocked(
    const BObolSharedProducer &producer, uint64_t generation = 0);

#endif /* BOBOL_LOD_SERVICE_PRIVATE_H */

// Local Variables:
// tab-width: 8
// mode: C++
// c-basic-offset: 4
// indent-tabs-mode: t
// c-file-style: "stroustrup"
// End:
// ex: shiftwidth=4 tabstop=8
