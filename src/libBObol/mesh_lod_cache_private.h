/*    M E S H _ L O D _ C A C H E _ P R I V A T E . H
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 *
 * Based off of code from https://github.com/bhaettasch/pop-buffer-demo
 * Copyright (c) 2016 Benjamin Hattasch and X3DOM
 * The MIT License (MIT)
 */

#ifndef BOBOL_MESH_LOD_CACHE_PRIVATE_H
#define BOBOL_MESH_LOD_CACHE_PRIVATE_H

#include "identity_counter_private.h"
#include "parallel_budget_private.h"
#include "transaction_fault_private.h"

#include "bvs.h"
#include "BObol/BDrawCache.h"
#include "BObol/BMeshLodCache.h"
#include "draw_cache_private.h"
#include "serialized_bot_source_private.h"

#include "bg/trimesh.h"
#include "bg/pca.h"
#include "bu/app.h"
#include "bu/cache.h"
#include "bu/cv.h"
#include "bu/file.h"
#include "bu/hash.h"
#include "bu/malloc.h"
#include "bu/mapped_file.h"
#include "bu/parallel.h"
#include "bu/path.h"
#include "bu/str.h"
#include "bu/datetime.h"
#include "bu/vls.h"
#include "raytrace.h"

#include <algorithm>
#include <atomic>
#include <array>
#include <cfloat>
#include <charconv>
#include <climits>
#include <cmath>
#include <condition_variable>
#include <cstdlib>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <exception>
#include <fstream>
#include <functional>
#include <limits>
#include <mutex>
#include <shared_mutex>
#include <sstream>
#include <string>
#include <system_error>
#include <thread>
#include <unordered_map>
#include <vector>

#if defined(__linux__)
#  include <sys/resource.h>
#endif

#define POP_CUT_COUNT_MAX BOBOL_MESH_LOD_CUT_COUNT_MAX
#define POP_CACHEDIR BOBOL_DRAW_CACHE_DIR
#define CACHE_CURRENT_FORMAT 24

/* A spatial-cache seed page is an interruption-safe local mesh diagnostic,
 * not a complete source presentation.  Keep it small; the separately
 * generated coverage-point preview is the whole-object cold representation. */
#define BOBOL_MESH_LOD_SPATIAL_SEED_FACE_TARGET 4096u
/* Keep the 24-cells-per-axis preview under the former 16^3 x 32 sampling
 * envelope.  Occupancy, rather than dense local point retention, determines
 * the coverage surface, so nine representatives per cell are sufficient. */
#define BOBOL_MESH_LOD_COVERAGE_PREVIEW_POINTS_PER_CELL 9u
#define BOBOL_MESH_LOD_COVERAGE_PREVIEW_PARALLEL_VERTEX_THRESHOLD 1000000u
#define BOBOL_MESH_LOD_COVERAGE_PREVIEW_MAX_WORKERS 8u
/* Serialized spatial classification uses a bounded scatter/gather batch.
 * Three compact classification bytes plus the cell-grouped spool records for
 * one million faces stay well below the task working-set allowance, while a
 * 128K-face minimum keeps thread setup insignificant for smaller tails. */
#define BOBOL_MESH_LOD_SPATIAL_CLASSIFICATION_BATCH_FACE_COUNT 1048576u
#define BOBOL_MESH_LOD_SPATIAL_CLASSIFICATION_FACES_PER_WORKER 131072u
#define BOBOL_MESH_LOD_SPATIAL_CLASSIFICATION_MAX_WORKERS 8u
/* Spatial pages are independent once face classification is complete.  Four
 * concurrent 64K-face preparations keep a typical wave below the service's
 * 256 MiB transient allowance (including hash tables and encoded records),
 * while the owner thread retains deterministic, single-writer publication. */
#define BOBOL_MESH_LOD_SPATIAL_PAGE_MAX_WORKERS 4u
/* LMDB retains dirty copy-on-write pages until commit.  A 64 MiB spatial
 * batch amortizes transaction setup and read-back validation without letting
 * one multi-gigabyte hierarchy become a single unbounded transaction. */
#define BOBOL_MESH_LOD_SPATIAL_WRITE_TRANSACTION_BYTES (64u * 1024u * 1024u)
/* Check cooperative cancellation every 16,384 source records: frequent
 * enough for responsive view replacement, while avoiding a callback/mutex
 * operation on every decoded point or face. */
#define BOBOL_MESH_LOD_CANCELLATION_POLL_MASK 0x3fffu
#define BOBOL_MESH_LOD_COVERAGE_PREVIEW_CELL_COUNT \
    (BOBOL_MESH_LOD_COVERAGE_PREVIEW_CELL_AXIS * \
     BOBOL_MESH_LOD_COVERAGE_PREVIEW_CELL_AXIS * \
     BOBOL_MESH_LOD_COVERAGE_PREVIEW_CELL_AXIS)

#define CACHE_POP_MAX_CUT "max"
#define CACHE_POP_MIN_CUT "min"
#define CACHE_VERTEX_COUNT "vc"
#define CACHE_TRI_COUNT "tc"
#define CACHE_OBJ_BOUNDS "bb"
#define CACHE_OBJ_ORIENTED_BOUNDS "ob"
#define CACHE_SHADED_CULL_BACKFACES "cb"
#define CACHE_HAS_NORMALS "hn"
#define CACHE_CUT_QUANTIZATION "qb"
#define CACHE_VERT_CUT "v"
#define CACHE_VERTNORM_CUT "vn"
#define CACHE_TRI_CUT "t"
#define CACHE_CLUSTER_GRID "cg"
#define CACHE_CLUSTER_IDS "gi"
#define CACHE_CLUSTER_BOUNDS "gb"
#define CACHE_CLUSTER_RANGE_OFFSETS "go"
#define CACHE_CLUSTER_RANGES "gr"
#define CACHE_CHUNK_COUNT "kc"
#define CACHE_CHUNK_BOUNDS "kb"
#define CACHE_CHUNK_MINMAX "km"
#define CACHE_CHUNK_FACE_COUNTS "kf"
#define CACHE_CHUNK_POINT_COUNTS "kp"
#define CACHE_CHUNK_RESIDENT_BYTES "kx"

/* PCA bounds must be visibly tighter before they justify cache space and a
 * more complex proxy silhouette.  Near-equivalent boxes retain the cheaper,
 * deterministic AABB fallback. */
static constexpr double
    BOBOL_MESH_LOD_ORIENTED_BOUNDS_MINIMUM_RELATIVE_IMPROVEMENT = 0.05;
#define CACHE_CHUNK_DATA_PREFIX "k"

/* Reuse one bounded worker population across the classification and page
 * preparation waves of a large spatial hierarchy.  Constructing and joining
 * a fresh std::thread group for every one-million-face classification batch
 * and every four-page preparation wave created hundreds of operating-system
 * threads for Lucy even though no more than eight could do useful work at
 * once.  This executor owns no work queue beyond the current synchronous
 * wave, so the caller's existing memory bound and deterministic publication
 * order remain unchanged. */
class BObolBoundedParallelExecutor
{
public:
    explicit BObolBoundedParallelExecutor(size_t maximumWorkers)
    {
	const size_t availableWorkers = static_cast<size_t>(
	    std::max<size_t>(1, bu_avail_cpus()));
	const size_t workerCount = std::min(maximumWorkers, availableWorkers);
	if (workerCount <= 1)
	    return;

	try {
	    workers.reserve(workerCount);
	    for (size_t worker = 0; worker < workerCount; ++worker)
		workers.emplace_back(&BObolBoundedParallelExecutor::workerLoop,
		    this, worker);
	} catch (const std::system_error &) {
	    stopWorkers();
	} catch (const std::bad_alloc &) {
	    stopWorkers();
	}
    }

    ~BObolBoundedParallelExecutor()
    {
	stopWorkers();
    }

    BObolBoundedParallelExecutor(const BObolBoundedParallelExecutor &) =
	delete;
    BObolBoundedParallelExecutor &operator=(
	const BObolBoundedParallelExecutor &) = delete;

    void run(size_t workCount, const std::function<void(size_t)> &work)
    {
	if (!workCount)
	    return;
	if (workers.empty()) {
	    for (size_t item = 0; item < workCount; ++item)
		work(item);
	    return;
	}
	BObolParallelBudgetLease helperBudget;
	const size_t admittedWorkers = helperBudget.tryAcquireHelpers(
	    std::min(workCount, workers.size()));
	if (admittedWorkers <= 1) {
	    helperBudget.release();
	    for (size_t item = 0; item < workCount; ++item)
		work(item);
	    return;
	}

	std::unique_lock<std::mutex> lock(stateMutex);
	currentWork = &work;
	nextItem = 0;
	totalItems = workCount;
	remainingItems = workCount;
	activeWorkerCount = admittedWorkers;
	workerFailure = nullptr;
	bobol_identity_advance(generation);
	workReady.notify_all();
	workComplete.wait(lock, [this]() { return remainingItems == 0; });
	currentWork = nullptr;
	activeWorkerCount = 0;
	if (workerFailure)
	    std::rethrow_exception(workerFailure);
    }

private:
    void workerLoop(size_t workerIndex)
    {
	uint64_t observedGeneration = 0;
	std::unique_lock<std::mutex> lock(stateMutex);
	for (;;) {
	    workReady.wait(lock, [this, observedGeneration]() {
		return stopping || generation != observedGeneration;
	    });
	    if (stopping)
		return;
	    observedGeneration = generation;
	    if (workerIndex >= activeWorkerCount)
		continue;
	    while (nextItem < totalItems) {
		const size_t item = nextItem++;
		const std::function<void(size_t)> *work = currentWork;
		lock.unlock();
		std::exception_ptr failure;
		try {
		    (*work)(item);
		} catch (...) {
		    failure = std::current_exception();
		}
		lock.lock();
		if (failure && !workerFailure)
		    workerFailure = failure;
		--remainingItems;
		if (!remainingItems)
		    workComplete.notify_one();
	    }
	}
    }

    void stopWorkers(void)
    {
	{
	    std::lock_guard<std::mutex> lock(stateMutex);
	    stopping = true;
	}
	workReady.notify_all();
	for (std::thread &worker : workers)
	    if (worker.joinable())
		worker.join();
	workers.clear();
    }

    std::mutex stateMutex;
    std::condition_variable workReady;
    std::condition_variable workComplete;
    std::vector<std::thread> workers;
    const std::function<void(size_t)> *currentWork = nullptr;
    std::exception_ptr workerFailure;
    size_t nextItem = 0;
    size_t totalItems = 0;
    size_t remainingItems = 0;
    size_t activeWorkerCount = 0;
    uint64_t generation = 0;
    bool stopping = false;
};

static const uint8_t meshLodChunkMagic[8] = {
    'B', 'O', 'B', 'C', 'H', 'N', 'K', '1'
};


bool bobol_mesh_lod_oriented_bounds_valid_for_domain(
    const point_t quantizationMinimum,
    const point_t quantizationMaximum,
    const point_t orientedBounds[8]);

/* Serialized cache records must not inherit compiler ABI padding or size_t
 * width.  Keep this format explicitly fixed so a hierarchy produced on one
 * supported host cannot turn a range offset into a wild mesh index on
 * another. */
struct BObolMeshLodClusterRangeDisk {
    uint32_t firstIndex;
    uint32_t indexCount;
    uint8_t activationCut;
    uint8_t reserved[3];
};
static_assert(sizeof(BObolMeshLodClusterRangeDisk) == 12,
    "cluster range cache record must have a fixed width");

struct BObolSpatialFaceDisk {
    uint32_t sourceFace;
    uint8_t activationCut;
    uint8_t reserved[3];
};
static_assert(sizeof(BObolSpatialFaceDisk) == 8,
    "spatial leaf spool record must have a fixed width");

struct BObolPreparedMeshLodChunk {
    struct BObolMeshLodChunkInfo info = {};
    std::vector<fastf_t> points;
    std::vector<uint32_t> sourceVertexIds;
    std::vector<uint32_t> faces;
    std::vector<fastf_t> normals;
    std::vector<unsigned char> bytes;
};

struct BObolMeshLodContextInternal {
    struct bu_cache *lodCache;
    struct bu_cache *nameCache;
    struct bu_vls *fname;
    char *registryKey;
    std::shared_mutex *accessMutex;
    std::shared_mutex *nameMutex;
    std::unordered_map<std::string, unsigned long long> *nameKeys;
};

struct BObolMeshLodContext {
    struct BObolMeshLodContextInternal *i;
    size_t refs;
};

class BObolPopState;
class BObolPopSourceReader;

enum class BObolPopPointAccess {
    Indexed,
    Sequential
};

enum class BObolPopFaceAccess {
    Indexed,
    Sequential
};

struct BObolMeshLod {
    struct BObolMeshLodContext *context;
    BObolPopState *state;

    int fcnt;
    const uint32_t *faces;
    int pcnt;
    const point_t *points;
    int porig_cnt;
    const point_t *points_orig;
    const vect_t *normals;
    point_t bmin;
    point_t bmax;
};

class BObolPopRec
{
public:
    unsigned short x = 0;
    unsigned short y = 0;
    unsigned short z = 0;
};

struct BObolPopCut {
    uint8_t bits[3] = {0, 0, 0};
    double objectError = 0.0;
};


int mesh_lod_cache_write_semaphore(void);
size_t mesh_lod_live_spatial_bytes(void);
int mesh_lod_size_to_int(size_t count, int *out);
void mesh_lod_active_data_clear(struct BObolMeshLod *lod);

class BObolPopState
{
public:
    BObolPopState(struct BObolMeshLodContext *ctx,
		    const point_t *vertices,
		    size_t vertexCount,
		    const vect_t *normals,
		    const int *faces,
		    size_t faceCount,
		    unsigned long long userKey,
		    bool cullBackfaces,
		    const struct BObolMeshLodPreviewRequest *previewRequest = NULL,
		    BObolMeshLodPreviewCallback preview = NULL,
		    void *previewData = NULL);
    BObolPopState(struct BObolMeshLodContext *ctx,
		    const BObolSerializedBotView &serialized,
		    struct bu_mapped_file *sourceMap,
		    unsigned long long userKey,
		    bool cullBackfaces,
		    const struct BObolMeshLodPreviewRequest *previewRequest = NULL,
		    BObolMeshLodPreviewCallback preview = NULL,
		    void *previewData = NULL);
    BObolPopState(struct BObolMeshLodContext *ctx,
		    unsigned long long key);
    ~BObolPopState();

    bool setCut(int cut, bool materializeSnapped = true);
    bool materializeInitialPrefix(int cut);
    void releaseGenerationScratch(void);
    void releaseCachePublicationScratch(void);
    bool readSuffix(int residentCut, int targetCut,
	BObolMeshLodSuffixCallback callback, void *callbackData);
    bool readChunks(const uint32_t *chunkIds, size_t chunkCount, int cut,
	BObolMeshLodChunkCallback callback, void *callbackData);
    void shrinkMemory(void);
    size_t residentBytes(void) const;
    size_t residentPrefixBytes(void) const;
    void cutPoint(point_t *out, const point_t *point, int cut);
    void hierarchyInfo(struct BObolMeshLodHierarchyInfo *info) const;
    const char *generationFailure() const { return generationFailureReason; }
    bool sourceLimited() const { return sourceLimitedPrefix; }
    bool spatialLeafPayload() const { return spatialLeafCache; }
    int maximumAvailableCut() const {
	return sourceLimitedPrefix ? sourceLimitedCut : maxPopCut;
    }

    std::vector<uint32_t> lodTris;
    std::vector<fastf_t> lodTriPoints;
    std::vector<fastf_t> lodTriPointsSnapped;
    std::vector<fastf_t> lodTriNormals;

    int currCut = -1;
    bool forceUpdate = false;
    int minPopCut = 0;
    int maxPopCut = 0;
    uint32_t cutCount = 0;
    bool isValid = false;
    bool shadedCullBackfaces = false;
    bool hasNormals = false;
    unsigned long long hash = 0;
    point_t bbmin = VINIT_ZERO;
    point_t bbmax = VINIT_ZERO;
    bool orientedBoundsValid = false;
    point_t orientedBounds[8] = {
	VINIT_ZERO, VINIT_ZERO, VINIT_ZERO, VINIT_ZERO,
	VINIT_ZERO, VINIT_ZERO, VINIT_ZERO, VINIT_ZERO
    };
    struct bg_pca_accumulator sourcePcaMoments =
	BG_PCA_ACCUMULATOR_INIT;
    struct BObolMeshLod *lod = NULL;

private:
    friend class BObolPopSourceReader;
    void configurePreview(
	const struct BObolMeshLodPreviewRequest *previewRequest,
	BObolMeshLodPreviewCallback preview, void *previewData);
    bool publishRequestedCoveragePreview(void);
    void initializeGeneration(unsigned long long userKey,
	const struct BObolMeshLodPreviewRequest *previewRequest,
	BObolMeshLodPreviewCallback preview, void *previewData);
    void buildCutSchedule(void);
    bool triProcess(void);
    bool buildClusters(void);
    bool buildChunks(void);
    bool cacheSpatialLeaves(void);
    bool scanSourceBounds(void);
    bool buildOrientedBounds(const struct bg_pca_accumulator &moments);
    void reportProgress(int stage, uint64_t completed,
	uint64_t total) const;
    bool publishCoveragePreview(void);
    int activationCutForTriangle(const BObolPopRec triangle[3]) const;
    bool classifySpatialFace(BObolPopSourceReader &reader,
	uint32_t sourceFace, uint8_t &activation, uint16_t &cell) const;
    bool cacheChunks(void);
    bool cacheChunk(uint32_t chunkId,
	const std::vector<uint32_t> &sourceFaces,
	const std::vector<uint8_t> &activationCuts);
    bool prepareChunk(uint32_t chunkId,
	const std::vector<uint32_t> &sourceFaces,
	const std::vector<uint8_t> &activationCuts,
	BObolPreparedMeshLodChunk &prepared) const;
    bool publishChunk(BObolPreparedMeshLodChunk &&prepared);
    bool cacheChunkMetadata(void);
    bool generationCancelled(void) const;
    fastf_t snap(fastf_t value, fastf_t min, fastf_t max, uint8_t bits);
    bool cache(void);
    bool cacheTri(void);
    bool cacheWrite(const char *component, std::stringstream &stream);
    bool cacheWriteData(const char *component, const void *data, size_t size);
    bool cacheWriteSpatialData(const char *component, const void *data,
	size_t size);
    bool flushSpatialWrites(void);
    void abortSpatialWrites(void);
    size_t cacheGet(void **data, const char *component);
    void cacheDone(void);
    bool triPopLoad(int startCut, int cut, bool materializeSnapped);
    void triPopTrim(int cut, bool materializeSnapped);
    void updateSnappedPoints(int cut);
    bool loadCachedHeader(void);
    void initializeCacheKeyPrefix(void);
    bool cacheComponentKey(char *buffer, size_t bufferSize,
	const char *component) const;

    fastf_t minx = std::numeric_limits<fastf_t>::max();
    fastf_t miny = std::numeric_limits<fastf_t>::max();
    fastf_t minz = std::numeric_limits<fastf_t>::max();
    fastf_t maxx = -std::numeric_limits<fastf_t>::max();
    fastf_t maxy = -std::numeric_limits<fastf_t>::max();
    fastf_t maxz = -std::numeric_limits<fastf_t>::max();
    BObolPopCut cuts[POP_CUT_COUNT_MAX];
    uint8_t firstCutForBits[3][BOBOL_MESH_LOD_QUANTIZATION_BITS + 1] = {{0}};
    size_t cutVertexCount[POP_CUT_COUNT_MAX + 1] = {0};
    size_t cutTriangleCount[POP_CUT_COUNT_MAX + 1] = {0};

    /* Every source vertex and face belongs to exactly one activation cut.
     * Dense cut vectors are substantially cheaper than the old
     * map<cut, unordered_set<vertex>> representation on scan meshes: Lucy's
     * 14 million vertices otherwise spent more memory on hash nodes than on
     * the source coordinates themselves.  BoT indices are int-sized by
     * contract, so 32-bit remap entries are sufficient. */
    std::vector<uint32_t> triIndexMap;
    std::vector<uint8_t> vertexTriMinCut;
    std::vector<uint8_t> faceActivationCut;
    std::vector<uint16_t> faceClusterCell;
    std::vector<std::vector<uint32_t>> cutTriVerts;
    std::vector<std::vector<uint32_t>> cutTris;
    std::vector<struct BObolMeshLodClusterInfo> clusterInfos;
    std::vector<struct BObolMeshLodClusterRange> clusterRanges;
    std::vector<std::vector<uint32_t>> chunkFaces;
    std::vector<struct BObolMeshLodChunkInfo> chunkInfos;

    size_t vertexCount = 0;
    const point_t *vertexArray = NULL;
    const vect_t *normalArray = NULL;
    size_t faceCount = 0;
    const int *faceArray = NULL;
    BObolSerializedBotView serializedSource;
    struct bu_mapped_file *serializedSourceMap = NULL;
    bool hasSerializedSource = false;
    bool serializedFlipWinding = false;
    /* A durable-cache failure is not a geometry failure.  Retain the bounded
     * prefix prepared for first presentation as a stable, memory-limited
     * asset rather than repeatedly rebuilding it. */
    bool sourceLimitedPrefix = false;
    int sourceLimitedCut = -1;
    bool spatialLeafRequested = false;
    bool coveragePreviewRequested = false;
    bool coveragePreviewAttempted = false;
    bool previewConfigured = false;
    bool sourceBoundsScanned = false;
    bool coveragePreviewBoundsKnown = false;
    bool coveragePreviewBoundsMismatch = false;
    point_t coveragePreviewMinimum = VINIT_ZERO;
    point_t coveragePreviewMaximum = VINIT_ZERO;
    bool spatialLeafCache = false;
    bool spatialPublicationLimited = false;
    size_t liveSpatialChunkBytes = 0;
    std::unordered_map<uint32_t, std::vector<unsigned char>>
	liveSpatialChunks;
    BObolMeshLodPreviewCallback previewCallback = NULL;
    void *previewCallbackData = NULL;
    BObolMeshLodSpatialPageCallback spatialPageCallback = NULL;
    void *spatialPageCallbackData = NULL;
    BObolMeshLodCancellationCallback cancellationCallback = NULL;
    void *cancellationCallbackData = NULL;
    BObolMeshLodProgressCallback progressCallback = NULL;
    void *progressCallbackData = NULL;
    const char *generationFailureReason = "generation was not started";
    /* Authored BoTs may contain zero-area faces with a repeated vertex
     * index.  They contribute no pixels, but retaining them in a progressive
     * prefix can make the immutable mesh payload reject its own index stream.
     * Allocate normalized storage only for that exceptional input; ordinary
     * production meshes continue to borrow the staged arrays directly. */
    std::vector<int> normalizedFaceArray;
    std::vector<fastf_t> normalizedNormalArray;

    struct BObolMeshLodContext *context = NULL;
    struct bu_cache_txn *readTxn = NULL;
    bool batchWriteTxn = false;
    struct bu_cache_txn *activeWriteTxn = NULL;
    struct bu_cache_txn *spatialWriteTxn = NULL;
    size_t spatialWriteBytes = 0;
    std::shared_lock<std::shared_mutex> readLock;
    char cacheKeyPrefix[32] = {0};
    size_t cacheKeyPrefixLength = 0;
};

/* Serialized V5 source records are immutable database bytes.  Each producer
 * reader decodes only its current contiguous point and face pages, avoiding a
 * full native source copy while keeping the normal native-array path a direct
 * indexed load.  Readers are stack-owned by the phase/worker that uses them:
 * no thread-local page can pin a large database after a task completes. */
class BObolPopSourceReader
{
public:
    explicit BObolPopSourceReader(const BObolPopState &state,
	BObolPopPointAccess pointAccess = BObolPopPointAccess::Indexed,
	BObolPopFaceAccess faceAccess = BObolPopFaceAccess::Sequential) :
	source(state), pointAccessPattern(pointAccess),
	faceAccessPattern(faceAccess)
    {
    }

    bool point(size_t index, point_t out)
    {
	if (!out || index >= source.vertexCount)
	    return false;
	if (!source.hasSerializedSource) {
	    if (!source.vertexArray)
		return false;
	    VMOVE(out, source.vertexArray[index]);
	    return true;
	}
	if (pointAccessPattern == BObolPopPointAccess::Indexed) {
	    const unsigned char *encoded = source.serializedSource.vertices +
		index * source.serializedSource.vertexStride;
	    bu_cv_ntohd(reinterpret_cast<unsigned char *>(out), encoded,
		ELEMENTS_PER_POINT);
	    return std::isfinite(out[X]) && std::isfinite(out[Y]) &&
		std::isfinite(out[Z]);
	}
	if (!loadPointPage(index))
	    return false;
	VMOVE(out, &pointPage[(index - pointPageFirst) *
	    ELEMENTS_PER_POINT]);
	return true;
    }

    bool face(size_t index, int out[3])
    {
	if (!out || index >= source.faceCount)
	    return false;
	if (!source.hasSerializedSource) {
	    if (!source.faceArray)
		return false;
	    out[0] = source.faceArray[index * 3 + 0];
	    out[1] = source.faceArray[index * 3 + 1];
	    out[2] = source.faceArray[index * 3 + 2];
	    return true;
	}
	int indexedValues[faceCornerCount] = {};
	const int *values = indexedValues;
	if (faceAccessPattern == BObolPopFaceAccess::Indexed) {
	    if (!decodeFace(index, indexedValues))
		return false;
	} else {
	    if (!loadFacePage(index))
		return false;
	    values = &facePage[(index - facePageFirst) * faceCornerCount];
	}
	out[0] = values[0];
	out[1] = source.serializedFlipWinding ? values[2] : values[1];
	out[2] = source.serializedFlipWinding ? values[1] : values[2];
	return true;
    }

    bool normal(size_t faceIndex, size_t corner, vect_t out) const
    {
	if (!out || corner >= 3 || !source.normalArray ||
	    faceIndex >= source.faceCount)
	    return false;
	VMOVE(out, source.normalArray[faceIndex * 3 + corner]);
	return true;
    }

private:
    static constexpr size_t pageRecordCount = 16384;
    static constexpr size_t faceCornerCount = 3;

    bool decodeFace(size_t index, int out[faceCornerCount]) const
    {
	if (!out || index >= source.faceCount)
	    return false;
	const unsigned char *encoded = source.serializedSource.faces +
	    index * source.serializedSource.faceStride;
	for (size_t corner = 0; corner < faceCornerCount; ++corner) {
	    const uint32_t value = static_cast<uint32_t>(BU_GLONG(
		encoded + corner * SIZEOF_NETWORK_LONG));
	    if (value >= source.vertexCount ||
		value > static_cast<uint32_t>(
		    std::numeric_limits<int>::max()))
		return false;
	    out[corner] = static_cast<int>(value);
	}
	return true;
    }

    bool loadPointPage(size_t index)
    {
	if (index >= pointPageFirst &&
	    index - pointPageFirst < pointPageCount)
	    return true;
	const size_t first = (index / pageRecordCount) * pageRecordCount;
	const size_t count = std::min(pageRecordCount,
	    source.vertexCount - first);
	try {
	    pointPage.resize(count * ELEMENTS_PER_POINT);
	} catch (const std::bad_alloc &) {
	    pointPage.clear();
	    return false;
	}
	bu_cv_ntohd(reinterpret_cast<unsigned char *>(pointPage.data()),
	    source.serializedSource.vertices +
	    first * source.serializedSource.vertexStride,
	    count * ELEMENTS_PER_POINT);
	for (size_t pointIndex = 0; pointIndex < count; ++pointIndex) {
	    const fastf_t *point = &pointPage[pointIndex * ELEMENTS_PER_POINT];
	    if (!std::isfinite(point[X]) || !std::isfinite(point[Y]) ||
		!std::isfinite(point[Z])) {
		pointPage.clear();
		return false;
	    }
	}
	pointPageFirst = first;
	pointPageCount = count;
	return true;
    }

    bool loadFacePage(size_t index)
    {
	if (index >= facePageFirst && index - facePageFirst < facePageCount)
	    return true;
	const size_t first = (index / pageRecordCount) * pageRecordCount;
	const size_t count = std::min(pageRecordCount,
	    source.faceCount - first);
	try {
	    facePage.resize(count * faceCornerCount);
	} catch (const std::bad_alloc &) {
	    facePage.clear();
	    return false;
	}
	for (size_t faceIndex = 0; faceIndex < count; ++faceIndex)
	    if (!decodeFace(first + faceIndex,
		    &facePage[faceIndex * faceCornerCount])) {
		facePage.clear();
		return false;
	    }
	facePageFirst = first;
	facePageCount = count;
	return true;
    }

    const BObolPopState &source;
    BObolPopPointAccess pointAccessPattern;
    BObolPopFaceAccess faceAccessPattern;
    std::vector<fastf_t> pointPage;
    std::vector<int> facePage;
    size_t pointPageFirst = 0;
    size_t pointPageCount = 0;
    size_t facePageFirst = 0;
    size_t facePageCount = 0;
};


#endif /* BOBOL_MESH_LOD_CACHE_PRIVATE_H */

// Local Variables:
// tab-width: 8
// mode: C++
// c-basic-offset: 4
// indent-tabs-mode: t
// c-file-style: "stroustrup"
// End:
// ex: shiftwidth=4 tabstop=8
