/*        D A T A B A S E _ S O U R C E _ C O V E R A G E . C P P
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 *
 * This library is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public License
 * version 2.1 as published by the Free Software Foundation.
 *
 * This library is distributed in the hope that it will be useful, but
 * WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 * Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public
 * License along with this file; see the file named COPYING for more
 * information.
 */

#include "common.h"

#include "BObol/BDrawCache.h"
#include "BObol/BLodRealization.h"
#include "BObol/BLodService.h"
#include "BObol/BMeshLodCache.h"
#include "cad_assembly_private.h"
#include "cad_publication_private.h"
#include "database_source_material_color_private.h"
#include "database_source_mesh_geometry_private.h"
#include "database_source_realization_private.h"
#include "parallel_budget_private.h"
#include "performance_private.h"
#include "serialized_bot_source_private.h"

#include "bg/trimesh.h"
#include "bu/cv.h"
#include "bu/datetime.h"
#include "bu/hash.h"
#include "bu/log.h"
#include "bu/malloc.h"
#include "bu/mapped_file.h"
#include "bu/parallel.h"
#include "bu/str.h"
#include "raytrace.h"
#include "rt/db4.h"
#include "rt/db_fullpath.h"
#include "rt/display_bounds.h"
#include "rt/primitives/brep.h"
#include "rt/tree.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <condition_variable>
#include <cstdint>
#include <cstring>
#include <limits>
#include <memory>
#include <mutex>
#include <numeric>
#include <string>
#include <thread>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace {

struct compact_coverage_occurrence {
    SbMatrix localTransform = SbMatrix::identity();
    BObolRealizedShapeSummary summary;
    std::string assetPath;
    uint32_t occurrenceIndex = 0;
    int booleanOperation = SoBRLDatabaseSource::BOOLEAN_UNION;
};

struct compact_coverage_asset {
    struct directory *dp = NULL;
    std::string cacheKey;
    std::string assetPath;
    size_t estimatedWorkingSetBytes = 1;
    SbBox3f coverageBounds;
    std::shared_ptr<const Obol::PartGeometry> coverageGeometry;
    std::shared_ptr<const Obol::PartGeometry> geometry;
    SbMatrix proxyGeometryTransform = SbMatrix::identity();
    BObolSourceMeshRequest sourceMeshRequest;
    uint64_t sampleFingerprint = 0;
    bool sampleFingerprintValid = false;
    size_t vertexCount = 0;
    size_t faceCount = 0;
    unsigned char mode = 0;
    unsigned char orientation = 0;
    unsigned char flags = 0;
    bool coverageReady = false;
    bool lodEligible = false;
    /* True only when geometry is the standing proxy for a source-backed
     * triangle PoP asset.  BREP wire drawing has its own immutable
     * progressive line representation and must not also submit the shaded
     * tessellation as a wire overlay. */
    bool sourceMeshReady = false;
    /* A persisted canonical mapping is already an exact-reuse proof for this
     * asset.  It may supply a warm source contract immediately, but it must
     * not become the representative of a new cold proof group: its request
     * transform maps the canonical asset to this object, not this object to
     * another candidate.  Treating it as a representative without composing
     * those transforms can write a non-identity self mapping for the
     * canonical object and draw later warm meshes at the wrong location. */
    bool sourceMeshMappingCached = false;
    /* A syntactically valid BoT with no faces has no drawable occurrence.
     * Distinguish that terminal no-op from malformed nonempty data: the
     * former is excluded from the producer's final drawable census, while
     * the latter must still prevent authoritative stream adoption. */
    bool terminalEmpty = false;
    std::string realizedSourceType;
    std::string realizedGeometryKind;
    bool viewDependentCsgGeometry = false;
    /* A later asset with the same cheap rigid-invariant signature must not
     * launch its own potentially enormous PoP build until exact serialized
     * comparison has either proved reuse or rejected it. */
    bool deferSourceMeshContract = false;
    std::vector<compact_coverage_occurrence> deferredOccurrences;
    bool ready = false;
    std::once_flag coverageOnce;
    std::once_flag realizeOnce;
};

struct compact_coverage_work_item {
    compact_coverage_asset *asset = NULL;
    compact_coverage_occurrence occurrence;
    double projectedAreaUpperBound = 0.0;
};

/* The detached producer has no current camera. Source-space box face area
 * still ranks prominent occurrences ahead of traversal-order detail without
 * tying the preparation queue to a camera that can move while it runs. */
static double
compact_coverage_detail_priority(const SbBox3f &bounds)
{
    if (bounds.isEmpty())
	return 0.0;
    const SbVec3f size = bounds.getSize();
    const double x = size[0];
    const double y = size[1];
    const double z = size[2];
    const double area = x * y + y * z + z * x;
    return std::isfinite(area) ? area : 0.0;
}

/* Amortize the producer/consumer mutex without delaying useful feedback by
 * more than a tiny fraction of one frame.  Discovery order is not a rendering
 * contract; semantic identity is assigned before an item enters this queue. */
static const size_t compact_coverage_work_batch_size = 128;

struct compact_coverage_collect {
    SoBRLDatabaseSource *source = NULL;
    BObolDatabaseSourceRealizationCache *cache = NULL;
    BObolCompactOccurrenceStream *stream = NULL;
    BObolMaterialColorSweep *materialSweep = NULL;
    uint32_t revision = 0;
    std::vector<std::unique_ptr<compact_coverage_asset>> assets;
    /* A directory entry is the canonical object identity for the lifetime of
     * this detached realization database.  Hashing the complete persistent
     * cache key again for every occurrence duplicated librt's name lookup and
     * string work on the serial discovery path.  Assets retain cacheKey for
     * persistence; only this walk-local index uses the stable pointer. */
    std::unordered_map<struct directory *, size_t> assetIndices;
    std::unordered_set<std::string> seenInstances;
    size_t occurrenceCount = 0;
    /* A complete union of leaf boxes is an exact source bound only when each
     * leaf bbox is itself tight and Boolean evaluation cannot shrink it.
     * BRep GetBBox may include untrimmed surface extent, while subtract and
     * intersect operations may remove an extremum.  Keep publishing the
     * conservative aggregate for immediate visual feedback, but require a
     * semantic librt bound before releasing the autoview/cache contract. */
    bool aggregateBoundsExact = true;
    std::mutex workMutex;
    std::condition_variable workReady;
    std::deque<compact_coverage_work_item> work;
    /* Written only by the hierarchy-walk producer, then transferred as one
     * bounded queue operation. */
    std::vector<compact_coverage_work_item> producerWork;
    /* When the process-wide budget supplies no helper, the hierarchy-walk
     * producer uses this nonblocking one-batch pump after each queue flush.
     * This preserves streaming on one/two-core budgets without consuming the
     * second outer producer lane. */
    std::function<void(void)> producerAssist;
    std::vector<compact_coverage_work_item> producerAssistItems;
    std::vector<BObolCompactOccurrence> producerAssistPublications;
    /* Coverage is the latency-critical phase.  Retain its completed work
     * records here, then import full BoTs only after every leaf box and the
     * exact target extent have been published. */
    std::deque<compact_coverage_work_item> detailWork;
    /* BOT copies and BREP providers have their own thread-safe paths.  The
     * remaining primitive conversion stack may enter NMG/plot code with
     * process-global error state, so only that small portion is serialized
     * while imports and publication remain parallel. */
    std::mutex primitiveGeometryMutex;
    std::mutex reuseMutex;
    std::unordered_map<std::string,
	std::vector<compact_coverage_asset *>> reuseGroups;
    bool producerDone = false;
};

static size_t
compact_coverage_working_set_estimate(const struct db_i *dbip,
	const struct directory *dp)
{
    const bool brep = dp &&
	dp->d_minor_type == DB5_MINORTYPE_BRLCAD_BREP;
    const size_t fixedBytes = brep ?
	64ULL * 1024ULL * 1024ULL : 8ULL * 1024ULL * 1024ULL;
    if (!dp)
	return fixedBytes;
    size_t encodedBytes = dp->d_len;
    if (dbip && db_version(dbip) < 5) {
	if (encodedBytes > SIZE_MAX / sizeof(union record))
	    return SIZE_MAX;
	encodedBytes *= sizeof(union record);
    }
    /*
     * A BoT coverage worker transiently owns the database read buffer, the
     * decoded rt_bot_internal arrays, and modest import bookkeeping.  The
     * previous 16x multiplier charged Lucy as 10.8 GiB for roughly 675 MiB of
     * source arrays.  Since the global governor permits an oversized task
     * only when it runs alone, that estimate also serialized ordinary
     * tens-of-megabytes vehicle parts despite ample RAM and CPUs.
     *
     * Three serialized copies plus fixed overhead conservatively covers the
     * encoded record, decoded arrays, and decode scratch for current v5 BoTs.
     * The retained source arrays then move into the separately bounded staged
     * lease window; downstream PoP construction takes its own face/point
     * reservation before it can overlap another import.
     */
    const size_t copyFactor = brep ? 8 : 3;
    if (encodedBytes > (SIZE_MAX - fixedBytes) / copyFactor)
	return SIZE_MAX;
    return encodedBytes * copyFactor + fixedBytes;
}

struct compact_coverage_vertex_bounds {
    point_t minimum = {INFINITY, INFINITY, INFINITY};
    point_t maximum = {-INFINITY, -INFINITY, -INFINITY};
    size_t finiteVertices = 0;
};

/* Keep nested large-mesh scans from multiplying the ordinary coverage worker
 * pool.  A small collection of large BoTs still uses otherwise-idle CPUs,
 * while a 50k/150k collection of ordinary leaves retains outer parallelism. */
static constexpr size_t compact_coverage_parallel_vertex_threshold =
    1024 * 1024;
static constexpr size_t compact_coverage_parallel_vertex_workers = 4;
static constexpr size_t compact_coverage_parallel_vertex_scans = 2;
static std::atomic<size_t> compact_coverage_active_vertex_scans(0);

static compact_coverage_vertex_bounds
compact_coverage_scan_serialized_vertices(const unsigned char *verticesBody,
	 size_t firstVertex, size_t vertexCount, size_t vertexStride)
{
    compact_coverage_vertex_bounds result;
    if (!verticesBody || !vertexCount)
	return result;

    static constexpr size_t vertexBlock = 256;
    double decoded[vertexBlock * ELEMENTS_PER_POINT];
    const unsigned char *point = verticesBody + firstVertex * vertexStride;
    for (size_t first = 0; first < vertexCount; first += vertexBlock) {
	const size_t count = std::min(vertexBlock, vertexCount - first);
	bu_cv_ntohd(reinterpret_cast<unsigned char *>(decoded), point,
	    count * ELEMENTS_PER_POINT);
	point += count * vertexStride;
	for (size_t i = 0; i < count; ++i) {
	    const double *value = decoded + i * ELEMENTS_PER_POINT;
	    if (!std::isfinite(value[X]) || !std::isfinite(value[Y]) ||
		!std::isfinite(value[Z]))
		continue;
	    for (int axis = 0; axis < 3; ++axis) {
		result.minimum[axis] = std::min(result.minimum[axis],
		    value[axis]);
		result.maximum[axis] = std::max(result.maximum[axis],
		    value[axis]);
	    }
	    result.finiteVertices++;
	}
    }
    return result;
}

static void
compact_coverage_merge_vertex_bounds(compact_coverage_vertex_bounds &result,
	const compact_coverage_vertex_bounds &candidate)
{
    if (!candidate.finiteVertices)
	return;
    if (!result.finiteVertices) {
	result = candidate;
	return;
    }
    for (int axis = 0; axis < 3; ++axis) {
	result.minimum[axis] = std::min(result.minimum[axis],
	    candidate.minimum[axis]);
	result.maximum[axis] = std::max(result.maximum[axis],
	    candidate.maximum[axis]);
    }
    result.finiteVertices += candidate.finiteVertices;
}

static bool
compact_coverage_try_acquire_parallel_vertex_scan(void)
{
    size_t active = compact_coverage_active_vertex_scans.load();
    while (active < compact_coverage_parallel_vertex_scans) {
	if (compact_coverage_active_vertex_scans.compare_exchange_weak(active,
		active + 1))
	    return true;
    }
    return false;
}

/*
 * Decode only the fixed BoT header and vertex array needed for an AABB.
 *
 * rt_db_get_internal necessarily allocates and converts faces, thickness,
 * normals, UVs, and their index arrays as well.  That is appropriate for the
 * later PoP source contract, but it made first visual coverage of a many-part
 * database wait behind essentially the whole mesh import.  V5 keeps vertices
 * first in the BoT body, so this bounded decoder can publish every leaf box
 * and the exact draw-target extent before the detail phase pays those costs.
 *
 * A detached read-only realization database normally supplies a borrowed
 * memory-mapped record, so this pass scans the serialized vertices in place
 * without allocating or copying the faces which follow them.  Non-mapped v5
 * databases retain the db_get_external fallback.  V4 retains the complete
 * import fallback because its record layout does not offer the same compact
 * body contract.
 */
enum class CompactCoverageBotStatus : uint8_t {
    INVALID = 0,
    EMPTY,
    READY
};

static CompactCoverageBotStatus
compact_coverage_bot_bounds(struct db_i *dbip, struct directory *dp,
	SbBox3f &bounds, size_t &vertexCount, size_t &faceCount,
	unsigned char &mode, unsigned char &orientation, unsigned char &flags,
	uint64_t &sampleFingerprint, bool &sampleFingerprintValid,
	const struct bu_mapped_file *mappedFile = NULL)
{
    bounds.makeEmpty();
    vertexCount = 0;
    faceCount = 0;
    mode = 0;
    orientation = 0;
    flags = 0;
    sampleFingerprint = 0;
    sampleFingerprintValid = false;
    if (!dbip || !dp ||
	dp->d_minor_type != DB5_MINORTYPE_BRLCAD_BOT)
	return CompactCoverageBotStatus::INVALID;

    if (db_version(dbip) != 5) {
	struct rt_db_internal intern;
	RT_DB_INTERNAL_INIT(&intern);
	if (rt_db_get_internal(&intern, dp, dbip, NULL) < 0)
	    return CompactCoverageBotStatus::INVALID;
	const struct rt_bot_internal *bot =
	    intern.idb_type == ID_BOT && intern.idb_ptr ?
	    static_cast<const struct rt_bot_internal *>(intern.idb_ptr) :
	    NULL;
	CompactCoverageBotStatus status = CompactCoverageBotStatus::INVALID;
	if (bot) {
	    vertexCount = bot->num_vertices;
	    faceCount = bot->num_faces;
	    mode = bot->mode;
	    orientation = bot->orientation;
	    flags = bot->bot_flags;
	    if (!faceCount) {
		status = CompactCoverageBotStatus::EMPTY;
	    } else if (vertexCount) {
		BObolSourceMeshRequest request;
		if (cad_source_mesh_request_from_bot(request, bot)) {
		    bounds = request.bounds;
		    sampleFingerprintValid =
			compact_stream_lod_sample_fingerprint(
			    sampleFingerprint, bot);
		    status = bounds.isEmpty() ?
			CompactCoverageBotStatus::INVALID :
			CompactCoverageBotStatus::READY;
		}
	    }
	}
	rt_db_free_internal(&intern);
	return status;
    }

    struct bu_external external;
    BU_EXTERNAL_INIT(&external);
    size_t serializedBytes = 0;
    const unsigned char *serialized = db_external_view(
	dbip, dp, &serializedBytes);
    bool borrowed = serialized != NULL;
    if (!serialized && mappedFile && mappedFile->buf && dp->d_addr >= 0 &&
	static_cast<size_t>(dp->d_addr) <= mappedFile->buflen &&
	dp->d_len <= mappedFile->buflen - static_cast<size_t>(dp->d_addr)) {
	serialized = static_cast<const unsigned char *>(mappedFile->buf) +
	    static_cast<size_t>(dp->d_addr);
	serializedBytes = dp->d_len;
	borrowed = true;
    }
    if (!borrowed) {
	if (db_get_external(&external, dp, dbip) < 0)
	    return CompactCoverageBotStatus::INVALID;
	serialized = external.ext_buf;
	serializedBytes = external.ext_nbytes;
    }

    const size_t headerBytes = sizeof(struct db5_ondisk_header);
    size_t encodedObjectUnits = 0;
    size_t objectLengthBytes = 0;
    bool serializedEnvelopeValid = serializedBytes >= headerBytes;
    if (serializedEnvelopeValid) {
	const int width = (serialized[1] &
	    DB5HDR_HFLAGS_OBJECT_WIDTH_MASK) >>
	    DB5HDR_HFLAGS_OBJECT_WIDTH_SHIFT;
	const size_t widthBytes = static_cast<size_t>(1) << width;
	serializedEnvelopeValid = width >= DB5HDR_WIDTHCODE_8BIT &&
	    width <= DB5HDR_WIDTHCODE_64BIT &&
	    headerBytes <= serializedBytes &&
	    widthBytes <= serializedBytes - headerBytes;
	if (serializedEnvelopeValid) {
	    (void)db5_decode_length(&encodedObjectUnits,
		serialized + headerBytes, width);
	    serializedEnvelopeValid =
		encodedObjectUnits <= SIZE_MAX / 8;
	    objectLengthBytes = serializedEnvelopeValid ?
		encodedObjectUnits * 8 : 0;
	    serializedEnvelopeValid = objectLengthBytes >= headerBytes &&
		objectLengthBytes <= serializedBytes;
	}
    }

    struct db5_raw_internal raw;
    const bool rawValid =
	serializedEnvelopeValid &&
	db5_get_raw_internal_ptr(&raw, serialized) != NULL &&
	raw.object_length == objectLengthBytes &&
	raw.major_type == DB5_MAJORTYPE_BRLCAD &&
	raw.minor_type == DB5_MINORTYPE_BRLCAD_BOT &&
	raw.body.ext_buf && raw.body.ext_nbytes >=
	    2 * SIZEOF_NETWORK_LONG + 3 &&
	raw.body.ext_buf >= serialized &&
	static_cast<size_t>(raw.body.ext_buf - serialized) <
	    raw.object_length &&
	raw.body.ext_nbytes <= raw.object_length -
	    static_cast<size_t>(raw.body.ext_buf - serialized) - 1;
    if (!rawValid) {
	if (!borrowed)
	    bu_free_external(&external);
	return CompactCoverageBotStatus::INVALID;
    }

    const unsigned char *body = raw.body.ext_buf;
    const size_t vertices = static_cast<size_t>(BU_GLONG(body));
    const size_t faces = static_cast<size_t>(
	BU_GLONG(body + SIZEOF_NETWORK_LONG));
    vertexCount = vertices;
    faceCount = faces;
    const size_t fixedBytes = 2 * SIZEOF_NETWORK_LONG + 3;
    const size_t vertexStride =
	SIZEOF_NETWORK_DOUBLE * ELEMENTS_PER_POINT;
    const size_t faceStride = 3 * SIZEOF_NETWORK_LONG;
    if (!faces) {
	if (!borrowed)
	    bu_free_external(&external);
	return CompactCoverageBotStatus::EMPTY;
    }
    if (!vertices || vertices > (SIZE_MAX - fixedBytes) / vertexStride ||
	fixedBytes + vertices * vertexStride > raw.body.ext_nbytes ||
	faces > (raw.body.ext_nbytes -
	    (fixedBytes + vertices * vertexStride)) / faceStride) {
	if (!borrowed)
	    bu_free_external(&external);
	return CompactCoverageBotStatus::INVALID;
    }

    orientation = body[2 * SIZEOF_NETWORK_LONG];
    mode = body[2 * SIZEOF_NETWORK_LONG + 1];
    flags = body[2 * SIZEOF_NETWORK_LONG + 2];
    const unsigned char *verticesBody = body + fixedBytes;
    const unsigned char *facesBody =
	verticesBody + vertices * vertexStride;
    compact_coverage_vertex_bounds vertexBounds;
    const bool parallelBounds =
	vertices >= compact_coverage_parallel_vertex_threshold &&
	compact_coverage_try_acquire_parallel_vertex_scan();
    if (parallelBounds) {
	const size_t requestedWorkerCount = std::min(
	    compact_coverage_parallel_vertex_workers,
	    std::max<size_t>(1, bu_avail_cpus()));
	BObolParallelBudgetLease boundsBudget;
	const size_t workerCount =
	    boundsBudget.tryAcquireHelpers(requestedWorkerCount);
	std::array<compact_coverage_vertex_bounds,
	    compact_coverage_parallel_vertex_workers> partialBounds;
	std::array<std::thread, compact_coverage_parallel_vertex_workers> workers;
	size_t launched = 0;
	try {
	    for (size_t worker = 0; worker < workerCount; ++worker) {
		const size_t first = vertices / workerCount * worker;
		const size_t last = vertices / workerCount * (worker + 1);
		workers[worker] = std::thread([&, worker, first, last]() {
		    partialBounds[worker] = compact_coverage_scan_serialized_vertices(
			verticesBody, first, last - first, vertexStride);
		});
		launched++;
	    }
	} catch (const std::exception &) {
	}
	for (size_t worker = 0; worker < launched; ++worker)
	    workers[worker].join();
	boundsBudget.release();
	compact_coverage_active_vertex_scans.fetch_sub(1);
	if (workerCount && launched == workerCount) {
	    for (size_t worker = 0; worker < workerCount; ++worker)
		compact_coverage_merge_vertex_bounds(vertexBounds,
		    partialBounds[worker]);
	} else {
	    vertexBounds = compact_coverage_scan_serialized_vertices(
		verticesBody, 0, vertices, vertexStride);
	}
    } else {
	vertexBounds = compact_coverage_scan_serialized_vertices(
	    verticesBody, 0, vertices, vertexStride);
    }
    if (vertexBounds.finiteVertices && faces) {
	const size_t sampleCount = std::min<size_t>(32, faces);
	uint64_t hash = 1469598103934665603ULL;
	const auto mix = [&hash](uint64_t word) {
	    hash ^= word;
	    hash *= 1099511628211ULL;
	};
	mix(static_cast<uint64_t>(vertices));
	mix(static_cast<uint64_t>(faces));
	bool valid = true;
	for (size_t sample = 0; sample < sampleCount && valid; ++sample) {
	    const size_t face = sampleCount > 1 ?
		sample * (faces - 1) / (sampleCount - 1) : 0;
	    const unsigned char *indices = facesBody + face * faceStride;
	    uint32_t vertex[3] = {
		static_cast<uint32_t>(BU_GLONG(indices)),
		static_cast<uint32_t>(BU_GLONG(
		    indices + SIZEOF_NETWORK_LONG)),
		static_cast<uint32_t>(BU_GLONG(
		    indices + 2 * SIZEOF_NETWORK_LONG))
	    };
	    for (size_t edge = 0; edge < 3; ++edge) {
		const size_t first = vertex[edge];
		const size_t second = vertex[(edge + 1) % 3];
		if (first >= vertices || second >= vertices) {
		    valid = false;
		    break;
		}
		double a[ELEMENTS_PER_POINT];
		double b[ELEMENTS_PER_POINT];
		bu_cv_ntohd(reinterpret_cast<unsigned char *>(a),
		    verticesBody + first * vertexStride,
		    ELEMENTS_PER_POINT);
		bu_cv_ntohd(reinterpret_cast<unsigned char *>(b),
		    verticesBody + second * vertexStride,
		    ELEMENTS_PER_POINT);
		const double dx = a[X] - b[X];
		const double dy = a[Y] - b[Y];
		const double dz = a[Z] - b[Z];
		const double lengthSquared = dx * dx + dy * dy + dz * dz;
		if (!std::isfinite(lengthSquared) || lengthSquared < 0.0) {
		    valid = false;
		    break;
		}
		int64_t quantized = std::numeric_limits<int64_t>::min();
		if (lengthSquared > SMALL_FASTF) {
		    const double scaled = log2(lengthSquared) * 262144.0;
		    if (!std::isfinite(scaled) ||
			scaled > static_cast<double>(
			    std::numeric_limits<int64_t>::max()) ||
			scaled < static_cast<double>(
			    std::numeric_limits<int64_t>::min())) {
			valid = false;
			break;
		    }
		    quantized = static_cast<int64_t>(llround(scaled));
		}
		mix(static_cast<uint64_t>(quantized));
	    }
	}
	if (valid) {
	    sampleFingerprint = hash;
	    sampleFingerprintValid = true;
	}
    }
    if (!borrowed)
	bu_free_external(&external);
    if (!vertexBounds.finiteVertices)
	return CompactCoverageBotStatus::INVALID;

    bounds = SbBox3f(
	SbVec3f(static_cast<float>(vertexBounds.minimum[X]),
	    static_cast<float>(vertexBounds.minimum[Y]),
	    static_cast<float>(vertexBounds.minimum[Z])),
	SbVec3f(static_cast<float>(vertexBounds.maximum[X]),
	    static_cast<float>(vertexBounds.maximum[Y]),
	    static_cast<float>(vertexBounds.maximum[Z])));
    return bounds.isEmpty() ? CompactCoverageBotStatus::INVALID :
	CompactCoverageBotStatus::READY;
}

struct compact_coverage_mapped_database {
    struct bu_mapped_file *file = NULL;
    ~compact_coverage_mapped_database(void)
    {
	if (file)
	    bu_close_mapped_file(file);
    }
};

/* The mapped coverage path is a latency optimization for ordinary databases,
 * not a residency contract.  Mapping a multi-gigabyte editable database a
 * second time during startup competes with the directory, worker, cache, and
 * renderer working sets.  Large sources already have a bounded per-object
 * external-view fallback, which is the correct path when whole-file virtual
 * reservation would make an otherwise cheap coverage pass fail. */
static bool
compact_coverage_can_map_database(const struct db_i *dbip)
{
    static const int maximumMappedDatabaseBytes = 512 * 1024 * 1024;
    if (!dbip || !dbip->dbi_filename || !dbip->dbi_filename[0])
	return false;
    const int databaseBytes = bu_file_size(dbip->dbi_filename);
    return databaseBytes >= 0 &&
	databaseBytes <= maximumMappedDatabaseBytes;
}

static bool
compact_coverage_serialized_point(
	const BObolSerializedBotView &view, size_t index,
	point_t point)
{
    if (!view.vertices || index >= view.vertexCount)
	return false;
    double decoded[ELEMENTS_PER_POINT];
    bu_cv_ntohd(reinterpret_cast<unsigned char *>(decoded),
	view.vertices + index * view.vertexStride, ELEMENTS_PER_POINT);
    if (!std::isfinite(decoded[X]) || !std::isfinite(decoded[Y]) ||
	!std::isfinite(decoded[Z]))
	return false;
    VMOVE(point, decoded);
    return true;
}

/* Prove that candidate is a rigid transform of representative without
 * allocating either authored mesh.  Xpush preserves vertex and face order,
 * so corresponding well-separated vertices define the candidate transform;
 * every vertex and the complete topology must then verify.  A reordered or
 * numerically ambiguous mesh is a safe false negative and loads independently.
 */
static bool
compact_coverage_serialized_rigid_match(struct db_i *dbip,
	struct directory *representativeDp, struct directory *candidateDp,
	SbMatrix &representativeToCandidate,
	const struct bu_mapped_file *mappedFile)
{
    const bool verbose = getenv("BOBOL_DRAW_TIMING_VERBOSE") != NULL;
    const char *representativeName = representativeDp &&
	representativeDp->d_namep ? representativeDp->d_namep : "?";
    const char *candidateName = candidateDp && candidateDp->d_namep ?
	candidateDp->d_namep : "?";
#define COVERAGE_REUSE_REJECT(reason) do { \
    if (verbose) \
        bu_log("[obol-timing] serialized reuse reject: %s -> %s: %s\n", \
            candidateName, representativeName, reason); \
    return false; \
} while (0)
    representativeToCandidate = SbMatrix::identity();
    BObolSerializedBotView representative;
    BObolSerializedBotView candidate;
    if (!bobol_serialized_bot_view(dbip, representativeDp,
	representative, mappedFile) ||
	!bobol_serialized_bot_view(dbip, candidateDp, candidate, mappedFile))
	COVERAGE_REUSE_REJECT("serialized view");
    if (representative.vertexCount != candidate.vertexCount ||
	representative.faceCount != candidate.faceCount)
	COVERAGE_REUSE_REJECT("count mismatch");
    if (memcmp(representative.faces, candidate.faces,
	representative.faceCount * representative.faceStride) != 0)
	COVERAGE_REUSE_REJECT("topology mismatch");

    point_t rp0;
    point_t cp0;
    if (!compact_coverage_serialized_point(representative, 0, rp0) ||
	!compact_coverage_serialized_point(candidate, 0, cp0))
	COVERAGE_REUSE_REJECT("invalid first point");

    size_t p1Index = 0;
    double farthestSquared = 0.0;
    for (size_t i = 1; i < representative.vertexCount; ++i) {
	point_t point;
	if (!compact_coverage_serialized_point(representative, i, point))
	    COVERAGE_REUSE_REJECT("invalid representative point");
	vect_t delta;
	VSUB2(delta, point, rp0);
	const double lengthSquared = MAGSQ(delta);
	if (lengthSquared > farthestSquared) {
	    farthestSquared = lengthSquared;
	    p1Index = i;
	}
    }
    if (p1Index == 0 || farthestSquared <= SMALL_FASTF)
	COVERAGE_REUSE_REJECT("degenerate primary axis");

    point_t rp1;
    point_t cp1;
    if (!compact_coverage_serialized_point(representative, p1Index, rp1) ||
	!compact_coverage_serialized_point(candidate, p1Index, cp1))
	COVERAGE_REUSE_REJECT("invalid primary correspondence");
    vect_t rx;
    vect_t cx;
    VSUB2(rx, rp1, rp0);
    VSUB2(cx, cp1, cp0);
    const double characteristicExtent = MAGNITUDE(rx);
    const double candidateExtent = MAGNITUDE(cx);
    const double tolerance = std::max(static_cast<double>(VUNITIZE_TOL),
	characteristicExtent * 1.0e-9);
    if (fabs(characteristicExtent - candidateExtent) > tolerance)
	COVERAGE_REUSE_REJECT("primary extent mismatch");
    VUNITIZE(rx);
    VUNITIZE(cx);

    size_t p2Index = 0;
    double farthestNormalSquared = 0.0;
    for (size_t i = 1; i < representative.vertexCount; ++i) {
	point_t point;
	if (!compact_coverage_serialized_point(representative, i, point))
	    COVERAGE_REUSE_REJECT("invalid normal search point");
	vect_t delta;
	vect_t normal;
	VSUB2(delta, point, rp0);
	VCROSS(normal, rx, delta);
	const double lengthSquared = MAGSQ(normal);
	if (lengthSquared > farthestNormalSquared) {
	    farthestNormalSquared = lengthSquared;
	    p2Index = i;
	}
    }
    if (p2Index == 0 ||
	farthestNormalSquared <= tolerance * tolerance)
	COVERAGE_REUSE_REJECT("degenerate secondary axis");

    point_t rp2;
    point_t cp2;
    if (!compact_coverage_serialized_point(representative, p2Index, rp2) ||
	!compact_coverage_serialized_point(candidate, p2Index, cp2))
	COVERAGE_REUSE_REJECT("invalid secondary correspondence");
    vect_t rdelta;
    vect_t cdelta;
    vect_t rz;
    vect_t cz;
    vect_t ry;
    vect_t cy;
    VSUB2(rdelta, rp2, rp0);
    VSUB2(cdelta, cp2, cp0);
    VCROSS(rz, rx, rdelta);
    VCROSS(cz, cx, cdelta);
    if (MAGNITUDE(rz) <= tolerance || MAGNITUDE(cz) <= tolerance)
	COVERAGE_REUSE_REJECT("secondary extent mismatch");
    VUNITIZE(rz);
    VUNITIZE(cz);
    VCROSS(ry, rz, rx);
    VCROSS(cy, cz, cx);
    VUNITIZE(ry);
    VUNITIZE(cy);

    struct bg_pca_frame sourceFrame = {};
    struct bg_pca_frame targetFrame = {};
    VMOVE(sourceFrame.center, rp0);
    VMOVE(sourceFrame.xaxis, rx);
    VMOVE(sourceFrame.yaxis, ry);
    VMOVE(sourceFrame.zaxis, rz);
    VMOVE(targetFrame.center, cp0);
    VMOVE(targetFrame.xaxis, cx);
    VMOVE(targetFrame.yaxis, cy);
    VMOVE(targetFrame.zaxis, cz);
    VSETALL(sourceFrame.singular_values, 1.0);
    VSETALL(targetFrame.singular_values, 1.0);
    mat_t relative;
    if (bg_pca_frame_relative_matrix(relative, &sourceFrame,
	&targetFrame) != BRLCAD_OK)
	COVERAGE_REUSE_REJECT("relative matrix");

    static const size_t vertexBlock = 256;
    double sourcePoints[vertexBlock * ELEMENTS_PER_POINT];
    double targetPoints[vertexBlock * ELEMENTS_PER_POINT];
    for (size_t first = 0; first < representative.vertexCount;
	 first += vertexBlock) {
	const size_t count = std::min(vertexBlock,
	    representative.vertexCount - first);
	bu_cv_ntohd(reinterpret_cast<unsigned char *>(sourcePoints),
	    representative.vertices + first * representative.vertexStride,
	    count * ELEMENTS_PER_POINT);
	bu_cv_ntohd(reinterpret_cast<unsigned char *>(targetPoints),
	    candidate.vertices + first * candidate.vertexStride,
	    count * ELEMENTS_PER_POINT);
	for (size_t i = 0; i < count; ++i) {
	    point_t transformed;
	    MAT4X3PNT(transformed, relative,
		sourcePoints + i * ELEMENTS_PER_POINT);
	    const double *target = targetPoints + i * ELEMENTS_PER_POINT;
	    if (!std::isfinite(target[X]) || !std::isfinite(target[Y]) ||
		!std::isfinite(target[Z]) ||
		fabs(transformed[X] - target[X]) > tolerance ||
		fabs(transformed[Y] - target[Y]) > tolerance ||
		fabs(transformed[Z] - target[Z]) > tolerance)
		COVERAGE_REUSE_REJECT("all-vertex verification");
	}
    }
    representativeToCandidate = mat_to_sbmatrix(relative);
#undef COVERAGE_REUSE_REJECT
    return true;
}

static bool
compact_coverage_primitive_bounds(struct db_i *dbip, struct directory *dp,
	SbBox3f &bounds, const struct bu_mapped_file *mappedFile = NULL)
{
    bounds.makeEmpty();
    if (!dbip || !dp)
	return false;
    if (db_version(dbip) == 5 &&
	dp->d_minor_type == DB5_MINORTYPE_BRLCAD_BREP) {
	struct bu_external external;
	BU_EXTERNAL_INIT(&external);
	size_t serializedBytes = 0;
	const unsigned char *serialized = db_external_view(
	    dbip, dp, &serializedBytes);
	bool borrowed = serialized != NULL;
	if (!serialized && mappedFile && mappedFile->buf && dp->d_addr >= 0 &&
	    static_cast<size_t>(dp->d_addr) <= mappedFile->buflen &&
	    dp->d_len <= mappedFile->buflen - static_cast<size_t>(dp->d_addr)) {
	    serialized = static_cast<const unsigned char *>(mappedFile->buf) +
		static_cast<size_t>(dp->d_addr);
	    serializedBytes = dp->d_len;
	    borrowed = true;
	}
	if (!borrowed && db_get_external(&external, dp, dbip) >= 0) {
	    serialized = external.ext_buf;
	    serializedBytes = external.ext_nbytes;
	}
	if (serialized && serializedBytes) {
	    struct db5_raw_internal raw;
	    if (db5_get_raw_internal_ptr(&raw, serialized) != NULL &&
		raw.body.ext_buf && raw.body.ext_nbytes) {
		point_t bmin = VINIT_ZERO;
		point_t bmax = VINIT_ZERO;
		if (rt_brep_external_bbox(&raw.body, bmin, bmax) == 0) {
		    bounds.setBounds(
			SbVec3f(static_cast<float>(bmin[X]),
			    static_cast<float>(bmin[Y]),
			    static_cast<float>(bmin[Z])),
			SbVec3f(static_cast<float>(bmax[X]),
			    static_cast<float>(bmax[Y]),
			    static_cast<float>(bmax[Z])));
		    if (!borrowed)
			bu_free_external(&external);
		    return !bounds.isEmpty();
		}
	    }
	}
	if (!borrowed)
	    bu_free_external(&external);
    }
    struct rt_db_internal intern;
    RT_DB_INTERNAL_INIT(&intern);
    if (rt_db_get_internal(&intern, dp, dbip, NULL) < 0)
	return false;
    const bool valid = local_bounds_from_internal(&intern, bounds);
    rt_db_free_internal(&intern);
    return valid && !bounds.isEmpty();
}

static size_t
compact_coverage_bot_source_bytes(const struct rt_bot_internal *bot)
{
    if (!bot)
	return 0;
    size_t bytes = sizeof(*bot);
    const auto add = [&bytes](size_t count, size_t elementSize) {
	if (bytes == SIZE_MAX || !count || !elementSize)
	    return;
	if (count > (SIZE_MAX - bytes) / elementSize)
	    bytes = SIZE_MAX;
	else
	    bytes += count * elementSize;
    };
    add(bot->num_vertices, 3 * sizeof(fastf_t));
    add(bot->num_faces, 3 * sizeof(int));
    if (bot->thickness)
	add(bot->num_faces, sizeof(fastf_t));
    add(bot->num_normals, 3 * sizeof(fastf_t));
    add(bot->num_face_normals, 3 * sizeof(int));
    add(bot->num_uvs, 3 * sizeof(fastf_t));
    add(bot->num_face_uvs, 3 * sizeof(int));
    return bytes;
}

static union tree *
compact_coverage_collect_leaf(struct db_tree_state *tsp,
	const struct db_full_path *pathp, struct directory *dp,
	void *clientData)
{
    compact_coverage_collect *collect =
	static_cast<compact_coverage_collect *>(clientData);
    if (!collect || !collect->source || !collect->cache ||
	!collect->stream || !tsp || !tsp->ts_dbip || !pathp || !dp)
	return TREE_NULL;
    if (collect->stream->isCancelled())
	return make_nop_tree();

    BObolDrawingPath drawing(*tsp, *pathp, collect->materialSweep);
    tsp = &drawing.state;
    pathp = &drawing.path;

    const std::string instanceIdentity =
	realize_walk_instance_identity(tsp, pathp);
    if (instanceIdentity.empty() ||
	!collect->seenInstances.insert(instanceIdentity).second)
	return make_nop_tree();

    char *rawPath = db_path_to_string(pathp);
    if (!rawPath || !rawPath[0]) {
	if (rawPath)
	    bu_free(rawPath, "compact coverage path");
	return make_nop_tree();
    }

    SbBox3f unusedBounds;
    std::string cacheKey = realize_geometry_cache_key(dp);
    source_lod_cache_key_append(cacheKey, collect->source, unusedBounds,
	dp->d_minor_type == DB5_MINORTYPE_BRLCAD_BREP);
    size_t assetIndex = 0;
    auto foundAsset = collect->assetIndices.find(dp);
    if (foundAsset == collect->assetIndices.end()) {
	assetIndex = collect->assets.size();
	std::unique_ptr<compact_coverage_asset> asset(
	    new compact_coverage_asset);
	asset->dp = dp;
	asset->cacheKey = cacheKey;
	asset->assetPath = rawPath;
	asset->estimatedWorkingSetBytes =
	    compact_coverage_working_set_estimate(tsp->ts_dbip, dp);
	collect->assets.push_back(std::move(asset));
	collect->assetIndices[dp] = assetIndex;
	if (collect->stream)
	    collect->stream->addPreparationWorkCount(1);
    } else {
	assetIndex = foundAsset->second;
    }

    compact_coverage_occurrence occurrence;
    occurrence.localTransform = mat_to_sbmatrix(tsp->ts_mat);
    occurrence.assetPath = rawPath;
    const char *sourceType =
	dp->d_minor_type == DB5_MINORTYPE_BRLCAD_BREP ? "brep" :
	(dp->d_minor_type == DB5_MINORTYPE_BRLCAD_BOT ? "bot" :
	 "primitive");
    occurrence.summary = compact_occurrence_database_summary(
	collect->source, tsp, pathp, rawPath, dp->d_namep,
	sourceType,
	"aabb", collect->revision,
	BObolRealizedShapeSummary::SHAPE_MESH, collect->materialSweep);
    occurrence.occurrenceIndex = pathp->fp_cinst && pathp->fp_len ?
	static_cast<uint32_t>(DB_FULL_PATH_GET_COMB_INST(pathp,
		pathp->fp_len - 1)) : 0;
    occurrence.booleanOperation = (tsp->ts_sofar & TS_SOFAR_MINUS) ?
	SoBRLDatabaseSource::BOOLEAN_SUBTRACT :
	((tsp->ts_sofar & TS_SOFAR_INTER) ?
	 SoBRLDatabaseSource::BOOLEAN_INTERSECT :
	 SoBRLDatabaseSource::BOOLEAN_UNION);
    if (occurrence.booleanOperation !=
	    SoBRLDatabaseSource::BOOLEAN_UNION)
	collect->aggregateBoundsExact = false;
    compact_coverage_work_item work;
    work.asset = collect->assets[assetIndex].get();
    work.occurrence = std::move(occurrence);
    collect->producerWork.push_back(std::move(work));
    collect->occurrenceCount++;
    /* The first leaf is latency-critical: it can supply both the expanding
     * scene overview and the first useful leaf box while the hierarchy walk
     * continues.  Waiting for a full producer batch accidentally made a
     * one-leaf database (and any slow first branch with fewer than 16 leaves)
     * wait for the complete walk before a coverage worker could start.  Keep
     * batching for throughput after that first publication. */
    bool queuedCoverage = false;
    if (collect->occurrenceCount == 1 ||
	collect->producerWork.size() >= compact_coverage_work_batch_size) {
	{
	    std::lock_guard<std::mutex> guard(collect->workMutex);
	    collect->work.insert(collect->work.end(),
		std::make_move_iterator(collect->producerWork.begin()),
		std::make_move_iterator(collect->producerWork.end()));
	    collect->producerWork.clear();
	}
	collect->workReady.notify_one();
	queuedCoverage = true;
    }
    bu_free(rawPath, "compact coverage path");
    if (queuedCoverage && collect->producerAssist)
	collect->producerAssist();
    return make_nop_tree();
}

static std::string
compact_coverage_broad_key(const compact_coverage_asset &asset)
{
    if (!asset.coverageReady || !asset.sampleFingerprintValid ||
	asset.flags != 0 || asset.mode == RT_BOT_PLATE ||
	asset.mode == RT_BOT_PLATE_NOCOS)
	return std::string();
    char key[192] = {0};
	snprintf(key, sizeof(key), "%zu:%zu:%u:%u:%u:%016llx",
	asset.vertexCount, asset.faceCount,
	static_cast<unsigned int>(asset.mode),
	static_cast<unsigned int>(asset.orientation),
	static_cast<unsigned int>(asset.flags),
	static_cast<unsigned long long>(asset.sampleFingerprint));
    return std::string(key);
}

static bool
compact_coverage_lod_asset_oriented_bounds(
	struct db_i *dbip, const BObolDrawLodAssetRecord &mapping,
	std::array<SbVec3f, 8> &objectBounds)
{
    if (!dbip || !mapping.assetName[0])
	return false;

    const BObolDrawLodAssetRecord *metadata = &mapping;
    BObolDrawLodAssetRecord canonical;
    if (mapping.assetOrientedBoundsValid != 1) {
	if (bobol_draw_lod_asset_cache_get(dbip, mapping.assetName,
		&canonical) != BRLCAD_OK ||
	    canonical.assetOrientedBoundsValid != 1 ||
	    !BU_STR_EQUAL(canonical.assetName, mapping.assetName))
	    return false;
	metadata = &canonical;
    }

    const SbMatrix assetToObject = mat_to_sbmatrix(mapping.assetToObject);
    for (size_t corner = 0; corner < objectBounds.size(); ++corner) {
	const point_t &point = metadata->assetOrientedBounds[corner];
	const SbVec3f source(
	    static_cast<float>(point[X]), static_cast<float>(point[Y]),
	    static_cast<float>(point[Z]));
	assetToObject.multVecMatrix(source, objectBounds[corner]);
	if (!std::isfinite(objectBounds[corner][0]) ||
	    !std::isfinite(objectBounds[corner][1]) ||
	    !std::isfinite(objectBounds[corner][2]))
	    return false;
    }
    return true;
}

static std::shared_ptr<const Obol::PartGeometry>
compact_coverage_overview_geometry(const SbBox3f &bounds)
{
    Obol::PartGeometryBuilder geometry;
    if (!cad_wire_part_geometry_from_aabb(bounds, geometry))
	return std::shared_ptr<const Obol::PartGeometry>();
    /* The overview is already one aggregate for the complete target.  It must
     * remain a visible extent, not enter the leaf subpixel-point classifier. */
    geometry.subpixelProxyEligible = false;
    geometry.structuralProxy = true;
    return bobol_cad_build_geometry(
	std::move(geometry), "coverage overview");
}

static BObolCompactOccurrence
compact_coverage_leaf_occurrence(const compact_coverage_asset &asset,
	const compact_coverage_occurrence &leaf, bool includeSourceRequest)
{
    BObolCompactOccurrence occurrence;
    occurrence.geometry = asset.coverageGeometry;
    occurrence.geometryTransform = asset.proxyGeometryTransform;
    occurrence.localTransform = leaf.localTransform;
    occurrence.lodBacked = asset.lodEligible ? TRUE : FALSE;
    occurrence.summary = leaf.summary;
    occurrence.sourceMeshRequestValid =
	includeSourceRequest && asset.sourceMeshReady ? TRUE : FALSE;
    if (occurrence.sourceMeshRequestValid) {
	occurrence.sourceMeshRequest = asset.sourceMeshRequest;
	compact_source_mesh_request_sync(
	    occurrence.sourceMeshRequest, occurrence.summary);
	compact_summary_lod_from_source_mesh_request(
	    occurrence.summary, occurrence.sourceMeshRequest);
    }
    occurrence.occurrenceIndex = leaf.occurrenceIndex;
    occurrence.booleanOperation = leaf.booleanOperation;
    occurrence.summary.lodAvailable = asset.lodEligible ? TRUE : FALSE;
    occurrence.summary.lodActiveCut = BOBOL_LOD_QUALITY_PROXY;
    occurrence.summary.lodFaceCount = asset.faceCount;
    occurrence.summary.lodPointCount = asset.vertexCount;
    occurrence.summary.lodOriginalPointCount = asset.vertexCount;
    occurrence.summary.lodBoundsMin = asset.coverageBounds.getMin();
    occurrence.summary.lodBoundsMax = asset.coverageBounds.getMax();
    /* The source request is a valid lazy refinement contract, but its current
     * presentation is an AABB rather than a resident PoP cut.  Do not encode
     * proxy quality enums and authored source counts in the provider's
     * resident-prefix fields: the submitter would treat them as a warm full
     * mesh and reserve whole-source conversion scratch before the cold
     * spatial producer can run. */
    if (occurrence.sourceMeshRequestValid) {
	occurrence.sourceMeshRequest.lodAvailable = 0;
	occurrence.sourceMeshRequest.lodActiveCut = -1;
	occurrence.sourceMeshRequest.lodFaceCount = 0;
	occurrence.sourceMeshRequest.lodPointCount = 0;
	occurrence.sourceMeshRequest.lodOriginalPointCount = 0;
	occurrence.sourceMeshRequest.lodBoundsMin =
	    asset.coverageBounds.getMin();
	occurrence.sourceMeshRequest.lodBoundsMax =
	    asset.coverageBounds.getMax();
    }
    occurrence.summary.boundsValid = TRUE;
    occurrence.summary.bounds = asset.coverageBounds;
    return occurrence;
}

/* Rehydrate only the terminal subset of a complete warm manifest.  Lazy mesh
 * records are already sufficient for view-driven LoD and must not be scanned
 * again.  Analytic/BREP records retain their semantic occurrence state in the
 * manifest, so this seed recreates the ordinary detail-work inputs without a
 * second hierarchy walk. */
static bool
compact_coverage_seed_warm_terminal_work(
	SoBRLDatabaseSource *source,
	BObolCompactOccurrenceStream *stream,
	compact_coverage_collect &collect,
	uint32_t revision)
{
    if (!source || !stream || !source->getDatabase() ||
	!stream->hasWarmCensusComplete() ||
	stream->hasWarmCoverageComplete())
	return false;

    std::vector<BObolCompactManifestOccurrence> records;
    if (!stream->takeWarmTerminalOccurrences(records) || records.empty())
	return false;
    const auto rejectWarmCensus = [stream]() {
	stream->setWarmCensusComplete(false);
	return false;
    };

    /* Validate the complete replay set before publishing it to collect.  A
     * stale or malformed record falls back to the ordinary hierarchy walk;
     * it must not leave partial assets or duplicate detail work behind. */
    std::vector<std::unique_ptr<compact_coverage_asset>> stagedAssets;
    stagedAssets.reserve(records.size());
    std::deque<compact_coverage_work_item> stagedWork;
    std::unordered_map<struct directory *, compact_coverage_asset *>
	assetsByDirectory;
    assetsByDirectory.reserve(records.size());
    for (const BObolCompactManifestOccurrence &record : records) {
	const char *sourceName = record.sourceName.getString();
	const char *path = record.path.getString();
	if (!sourceName || !sourceName[0] || !path || !path[0] ||
	    record.bounds.isEmpty() || record.sourceMeshRequestValid)
	    return rejectWarmCensus();
	struct directory *dp = db_lookup(source->getDatabase(), sourceName,
	    LOOKUP_QUIET);
	if (dp == RT_DIR_NULL ||
	    dp->d_minor_type == DB5_MINORTYPE_BRLCAD_BOT)
	    return rejectWarmCensus();

	compact_coverage_asset *asset = NULL;
	auto found = assetsByDirectory.find(dp);
	if (found == assetsByDirectory.end()) {
	    std::unique_ptr<compact_coverage_asset> owned(
		new compact_coverage_asset);
	    owned->dp = dp;
	    owned->cacheKey = realize_geometry_cache_key(dp);
	    SbBox3f unusedBounds;
	    source_lod_cache_key_append(owned->cacheKey, source,
		unusedBounds,
		dp->d_minor_type == DB5_MINORTYPE_BRLCAD_BREP);
	    owned->assetPath = path;
	    owned->estimatedWorkingSetBytes =
		compact_coverage_working_set_estimate(
		    source->getDatabase(), dp);
	    owned->coverageBounds = record.bounds;
	    owned->coverageGeometry = bobol_cad_structural_bounds_geometry(
		record.bounds, owned->proxyGeometryTransform);
	    owned->coverageReady = owned->coverageGeometry ? true : false;
	    owned->lodEligible = owned->coverageReady &&
		dp->d_minor_type == DB5_MINORTYPE_BRLCAD_BREP;
	    asset = owned.get();
	    stagedAssets.push_back(std::move(owned));
	    assetsByDirectory.emplace(dp, asset);
	} else {
	    asset = found->second;
	}
	if (!asset || !asset->coverageReady)
	    return rejectWarmCensus();

	compact_coverage_occurrence occurrence;
	occurrence.localTransform = record.localTransform;
	occurrence.assetPath = sourceName;
	occurrence.occurrenceIndex = record.occurrenceIndex;
	occurrence.booleanOperation = record.booleanOperation;
	const char *sourceType =
	    dp->d_minor_type == DB5_MINORTYPE_BRLCAD_BREP ?
	    "brep" : "primitive";
	occurrence.summary = compact_occurrence_summary(source, path,
	    sourceName, sourceType, "aabb", revision,
	    BObolRealizedShapeSummary::SHAPE_MESH);
	occurrence.summary.regionId = record.regionId;
	occurrence.summary.airCode = record.airCode;
	occurrence.summary.materialId = record.materialId;
	occurrence.summary.los = record.los;
	occurrence.summary.materialColorValid = record.materialColorValid;
	occurrence.summary.materialColor = record.materialColor;
	occurrence.summary.materialShader = record.materialShader;
	occurrence.summary.boundsValid = TRUE;
	occurrence.summary.bounds = record.bounds;

	compact_coverage_work_item item;
	item.asset = asset;
	item.occurrence = std::move(occurrence);
	item.projectedAreaUpperBound = compact_coverage_detail_priority(
	    database_source_transform_bounds(record.bounds,
		item.occurrence.localTransform));
	stagedWork.push_back(std::move(item));
    }

    const size_t occurrenceCount = stream->getExpectedCount();
    if (occurrenceCount == 0 || stagedWork.empty())
	return rejectWarmCensus();
    collect.assets = std::move(stagedAssets);
    collect.detailWork = std::move(stagedWork);
    collect.occurrenceCount = occurrenceCount;
    return true;
}

/* A shaded BREP may already have a persisted immutable PoP hierarchy even
 * when the independent leaf-manifest lookup missed or was invalidated.
 * Recover that exact representation from the BREP bytes and current
 * tessellation contract before importing the much larger rt_db_internal or
 * tessellating the boundary again. */
static bool
compact_coverage_recover_warm_brep_cache(
	SoBRLDatabaseSource *source, compact_coverage_asset &asset)
{
    if (!source || !source->getDatabase() || !asset.dp ||
	asset.dp->d_minor_type != DB5_MINORTYPE_BRLCAD_BREP ||
	source->getEffectiveLodDrawMode() == BOBOL_LOD_DRAW_WIRE)
	return false;

    const struct bg_tess_tol ttol = source_tess_tol(source);
    const struct bn_tol tol = BN_TOL_INIT_TOL;
    const unsigned long long key = cad_brep_shaded_asset_key(
	source->getDatabase(), asset.dp, &ttol, &tol);
    if (!key)
	return false;

    struct BObolMeshLod *lod = bobol_mesh_lod_get_cached_prefix(
	source->getDatabase(), key);
    if (!lod)
	return false;

    struct BObolMeshLodHierarchyInfo hierarchy =
	BOBOL_MESH_LOD_HIERARCHY_INFO_INIT;
    bool valid = bobol_mesh_lod_cache_key_get(lod) == key &&
	bobol_mesh_lod_hierarchy_info_get(lod, &hierarchy) &&
	hierarchy.min_cut >= 0 && hierarchy.max_cut >= hierarchy.min_cut &&
	hierarchy.max_cut < BOBOL_MESH_LOD_CUT_COUNT_MAX &&
	hierarchy.cut_count == static_cast<uint32_t>(hierarchy.max_cut + 1);
    uint64_t faceCount = 0;
    uint64_t pointCount = 0;
    SbBox3f bounds;
    bounds.makeEmpty();
    if (valid) {
	const BObolMeshLodCutInfo &terminal = hierarchy.cuts[hierarchy.max_cut];
	faceCount = terminal.face_count;
	pointCount = terminal.point_count;
	valid = terminal.exact && faceCount && pointCount &&
	    faceCount <= static_cast<uint64_t>(
		std::numeric_limits<size_t>::max()) &&
	    pointCount <= static_cast<uint64_t>(
		std::numeric_limits<size_t>::max());
	for (int axis = 0; valid && axis < 3; ++axis) {
	    valid = std::isfinite(hierarchy.quantization_min[axis]) &&
		std::isfinite(hierarchy.quantization_max[axis]) &&
		hierarchy.quantization_min[axis] <=
		    hierarchy.quantization_max[axis];
	}
	if (valid) {
	    bounds = SbBox3f(
		SbVec3f(
		    static_cast<float>(hierarchy.quantization_min[X]),
		    static_cast<float>(hierarchy.quantization_min[Y]),
		    static_cast<float>(hierarchy.quantization_min[Z])),
		SbVec3f(
		    static_cast<float>(hierarchy.quantization_max[X]),
		    static_cast<float>(hierarchy.quantization_max[Y]),
		    static_cast<float>(hierarchy.quantization_max[Z])));
	    valid = !bounds.isEmpty();
	}
    }

    std::shared_ptr<const Obol::PartGeometry> proxy;
    SbMatrix proxyTransform = SbMatrix::identity();
    if (valid)
	proxy = bobol_cad_structural_bounds_geometry(bounds, proxyTransform);
    bobol_mesh_lod_destroy(lod);
    if (!valid || !proxy)
	return false;

    BObolSourceMeshRequest request;
    request.sourceType = "brep";
    request.meshAssetPath = asset.assetPath.c_str();
    request.meshAssetName = asset.dp->d_namep ? asset.dp->d_namep : "";
    request.meshAssetBounds = bounds;
    request.meshAssetContentHash = key;
    request.meshAssetTessellationAbsTol = ttol.abs;
    request.meshAssetTessellationRelTol = ttol.rel;
    request.meshAssetTessellationNormTol = ttol.norm;
    request.meshAssetTransform = SbMatrix::identity();
    request.faceCount = faceCount;
    request.pointCount = pointCount;
    request.bounds = bounds;

    asset.sourceMeshRequest = request;
    asset.coverageBounds = bounds;
    asset.coverageGeometry = proxy;
    asset.geometry = proxy;
    asset.proxyGeometryTransform = proxyTransform;
    asset.vertexCount = static_cast<size_t>(pointCount);
    asset.faceCount = static_cast<size_t>(faceCount);
    asset.coverageReady = true;
    asset.lodEligible = true;
    asset.sourceMeshReady = true;
    asset.ready = true;
    asset.realizedSourceType = "brep";
    return true;
}

} /* anonymous namespace */

int
compact_stream_publish_parallel_coverage(
	SoBRLDatabaseSource *source,
	BObolDatabaseSourceRealizationCache *cache,
	const char *treeName,
	BObolCompactOccurrenceStream *stream,
	uint32_t revision,
	bool *authoritativeStreamOut)
{
    if (authoritativeStreamOut)
	*authoritativeStreamOut = false;
    if (!source || !cache || !treeName || !treeName[0] || !stream ||
	!source->getDatabase() || source->lodBotThreshold.getValue() == 0)
	return 0;

    const int64_t collectStart = bu_gettime();
    BObolMaterialColorSweep materialSweep(source->getDatabase(), treeName);
    compact_coverage_collect collect;
    collect.source = source;
    collect.cache = cache;
    collect.stream = stream;
    collect.materialSweep = &materialSweep;
    collect.revision = revision;
    const bool selectiveWarmReplay =
	compact_coverage_seed_warm_terminal_work(source, stream, collect,
	    revision);
    compact_coverage_mapped_database mappedDatabase;
    if (!selectiveWarmReplay &&
	compact_coverage_can_map_database(source->getDatabase())) {
	mappedDatabase.file = bu_open_mapped_file(
	    source->getDatabase()->dbi_filename,
	    "obol-coverage-reuse-v1");
    }
    std::atomic<size_t> publishedBoxes(0);
    std::atomic<size_t> publishedTerminalOnly(0);
    std::atomic<size_t> publishedContracts(0);
    std::atomic<size_t> terminalEmptyOccurrences(0);
    std::mutex aggregateMutex;
    SbBox3f aggregateBounds;
    aggregateBounds.makeEmpty();
    SbBox3f certifiedWarmBounds;
    const bool haveCertifiedWarmBounds =
	stream->hasCoverageBoundsComplete() &&
	stream->getCoverageBounds(certifiedWarmBounds) &&
	!certifiedWarmBounds.isEmpty();
    if (selectiveWarmReplay)
	publishedBoxes.store(collect.occurrenceCount);
    int64_t lastOverviewPublication = 0;
    size_t workerCount = bu_avail_cpus();
    workerCount = std::max<size_t>(1, std::min<size_t>(workerCount, 32));
    collect.producerWork.reserve(compact_coverage_work_batch_size);
    const auto coverageWorker = [&](bool waitForWork) {
	/* Bounds and the first useful overview are foreground draw latency, not
	 * speculative refinement.  Lowering these workers' priority let unrelated
	 * renderer/cache work starve a cold scene into several blank seconds.
	 * Full-array import below remains niced. */
	std::vector<compact_coverage_work_item> localItems;
	std::vector<BObolCompactOccurrence> localPublications;
	std::vector<compact_coverage_work_item> &items = waitForWork ?
	    localItems : collect.producerAssistItems;
	std::vector<BObolCompactOccurrence> &publications = waitForWork ?
	    localPublications : collect.producerAssistPublications;
	items.reserve(compact_coverage_work_batch_size);
	publications.reserve(compact_coverage_work_batch_size + 1);
	for (;;) {
	    items.clear();
	    publications.clear();
	    {
		std::unique_lock<std::mutex> lock(collect.workMutex);
		if (waitForWork) {
		    collect.workReady.wait(lock, [&]() {
			return collect.producerDone || !collect.work.empty() ||
			    stream->isCancelled();
		    });
		}
		if (stream->isCancelled())
		    break;
		if (collect.work.empty()) {
		    if (collect.producerDone || !waitForWork)
			break;
		    continue;
		}
		const size_t count = std::min(compact_coverage_work_batch_size,
		    collect.work.size());
		for (size_t i = 0; i < count; ++i) {
		    items.push_back(std::move(collect.work.front()));
		    collect.work.pop_front();
		}
	    }
	    for (compact_coverage_work_item &item : items) {
	    if (!item.asset)
		continue;
	    compact_coverage_asset &asset = *item.asset;
	    std::call_once(asset.coverageOnce, [&]() {
		size_t coverageWorkingSet = asset.estimatedWorkingSetBytes;
		if (db_version(source->getDatabase()) == 5 && asset.dp &&
		    asset.dp->d_minor_type == DB5_MINORTYPE_BRLCAD_BOT) {
		    const size_t fixedBytes = 1024ULL * 1024ULL;
		    size_t borrowedBytes = 0;
		    const bool zeroCopy = mappedDatabase.file || db_external_view(
			source->getDatabase(), asset.dp,
			&borrowedBytes) != NULL;
		    const size_t encodedBytes = zeroCopy ? 0 : asset.dp->d_len;
		    coverageWorkingSet =
			encodedBytes > SIZE_MAX - fixedBytes ?
			SIZE_MAX : encodedBytes + fixedBytes;
		}
		if (!bobol_lod_working_set_acquire(coverageWorkingSet))
		    return;
		if (!stream->isCancelled() && asset.dp &&
		    asset.dp->d_minor_type == DB5_MINORTYPE_BRLCAD_BOT) {
		    const CompactCoverageBotStatus coverageStatus =
			compact_coverage_bot_bounds(
			source->getDatabase(), asset.dp,
			asset.coverageBounds, asset.vertexCount,
			asset.faceCount, asset.mode, asset.orientation,
			asset.flags, asset.sampleFingerprint,
			asset.sampleFingerprintValid,
			mappedDatabase.file);
		    asset.coverageReady =
			coverageStatus == CompactCoverageBotStatus::READY;
		    asset.terminalEmpty =
			coverageStatus == CompactCoverageBotStatus::EMPTY;
		    asset.lodEligible = asset.coverageReady &&
			asset.faceCount >=
			    source->lodBotThreshold.getValue();
		} else if (!stream->isCancelled() && asset.dp) {
		    asset.coverageReady = compact_coverage_primitive_bounds(
			source->getDatabase(), asset.dp,
			asset.coverageBounds, mappedDatabase.file);
		    asset.lodEligible = asset.coverageReady &&
			asset.dp->d_minor_type ==
			    DB5_MINORTYPE_BRLCAD_BREP;
		}
		if (asset.coverageReady) {
		    asset.coverageGeometry = bobol_cad_structural_bounds_geometry(
			asset.coverageBounds, asset.proxyGeometryTransform);
		    asset.coverageReady =
			asset.coverageGeometry ? true : false;
		    /*
		     * A BoT's compact leaf contract needs identity, tight bounds and
		     * counts; it does not need the full authored arrays.  Publish that
		     * contract with the standing leaf box as soon as the v5 coverage
		     * decoder has supplied those facts.  The view-LoD provider can then
		     * open a warm PoP payload, or import/generate a cold one, only after
		     * projection and the scene allocator have admitted this occurrence.
		     *
		     * The previous second phase unconditionally decoded every BoT before
		     * any view decision.  On a 150k-part scene that made subpixel and
		     * offscreen leaves consume the same CPU, cache I/O and resident-memory
		     * path as prominent visible parts, preventing convergence even with a
		     * theoretically warm cache.
		     */
		    if (asset.coverageReady && asset.lodEligible && asset.dp &&
			asset.dp->d_minor_type == DB5_MINORTYPE_BRLCAD_BOT) {
			asset.sourceMeshRequest.clear();
			asset.sourceMeshRequest.meshAssetPath =
			    asset.assetPath.c_str();
			asset.sourceMeshRequest.meshAssetName =
			    asset.dp->d_namep ? asset.dp->d_namep : "";
			asset.sourceMeshRequest.meshAssetBounds =
			    asset.coverageBounds;
			asset.sourceMeshRequest.bounds = asset.coverageBounds;
			asset.sourceMeshRequest.faceCount = asset.faceCount;
			asset.sourceMeshRequest.pointCount = asset.vertexCount;
			asset.sourceMeshRequest.meshAssetTransform =
			    SbMatrix::identity();
			asset.sourceMeshReady = true;
			/* Exact transformed mappings are validated against both database
			 * objects by the draw cache.  Reapply one here so a warm draw can
			 * publish the canonical contract immediately and skip both the
			 * all-vertex proof and a duplicate PoP request. */
			BObolDrawLodAssetRecord cachedAsset;
			if (bobol_draw_lod_asset_cache_get(
				source->getDatabase(), asset.dp->d_namep,
				&cachedAsset) == BRLCAD_OK &&
			    cachedAsset.faceCount == asset.faceCount &&
			    cachedAsset.pointCount == asset.vertexCount) {
			    struct directory *assetDp = db_lookup(
				source->getDatabase(), cachedAsset.assetName,
				LOOKUP_QUIET);
			    if (assetDp != RT_DIR_NULL) {
				asset.sourceMeshRequest.meshAssetPath =
				    cachedAsset.assetName;
				asset.sourceMeshRequest.meshAssetName =
				    cachedAsset.assetName;
				asset.sourceMeshRequest.meshAssetBounds =
				    SbBox3f(SbVec3f(
					cachedAsset.assetBoundsMin[X],
					cachedAsset.assetBoundsMin[Y],
					cachedAsset.assetBoundsMin[Z]),
					SbVec3f(cachedAsset.assetBoundsMax[X],
					    cachedAsset.assetBoundsMax[Y],
					    cachedAsset.assetBoundsMax[Z]));
				asset.sourceMeshRequest.meshAssetTransform =
				    mat_to_sbmatrix(cachedAsset.assetToObject);
				asset.sourceMeshMappingCached = true;
				asset.deferSourceMeshContract = false;
				std::array<SbVec3f, 8> orientedBounds;
				if (compact_coverage_lod_asset_oriented_bounds(
					source->getDatabase(), cachedAsset,
					orientedBounds)) {
				    std::shared_ptr<const Obol::PartGeometry>
					orientedCoverage =
					    bobol_cad_structural_bounds_geometry(
						asset.coverageBounds,
						asset.proxyGeometryTransform,
						orientedBounds.data());
				    if (orientedCoverage)
					asset.coverageGeometry =
					    std::move(orientedCoverage);
				}
			    }
			}
			/* The first member of a rigid-invariant group may begin loading
			 * immediately.  Later members publish their boxes now but defer
			 * their source contracts until the exact serialized proof below,
			 * preventing duplicate giant PoP builds from racing that proof. */
			const std::string broadKey =
			    compact_coverage_broad_key(asset);
			if (!broadKey.empty() &&
			    !asset.sourceMeshMappingCached) {
			    std::lock_guard<std::mutex> guard(
				collect.reuseMutex);
			    std::vector<compact_coverage_asset *> &group =
				collect.reuseGroups[broadKey];
			    asset.deferSourceMeshContract =
				asset.sourceMeshRequest.meshAssetName ==
				    asset.dp->d_namep && !group.empty();
			    group.push_back(&asset);
			}
		    } else if (asset.coverageReady && asset.lodEligible &&
			asset.dp &&
			asset.dp->d_minor_type == DB5_MINORTYPE_BRLCAD_BREP &&
			source->getEffectiveLodDrawMode() !=
			    BOBOL_LOD_DRAW_WIRE) {
			/* Shaded B-Reps publish their keyed lazy mesh contract
			 * directly from coverage bounds (recovering warm PoP
			 * metadata when cached), letting BObolLodService
			 * tessellate only the visible, view-admitted parts on
			 * demand instead of eagerly tessellating every subpixel
			 * or occluded B-Rep during source preparation. */
			if (!compact_coverage_recover_warm_brep_cache(
				source, asset)) {
			    const struct bg_tess_tol ttol =
				source_tess_tol(source);
			    const struct bn_tol tol = BN_TOL_INIT_TOL;
			    const unsigned long long brepKey =
				cad_brep_shaded_asset_key(
				    source->getDatabase(), asset.dp,
				    &ttol, &tol);
			    if (brepKey) {
				asset.sourceMeshRequest.clear();
				asset.sourceMeshRequest.sourceType = "brep";
				asset.sourceMeshRequest.meshAssetPath =
				    asset.assetPath.c_str();
				asset.sourceMeshRequest.meshAssetName =
				    asset.dp->d_namep ? asset.dp->d_namep : "";
				asset.sourceMeshRequest.meshAssetBounds =
				    asset.coverageBounds;
				asset.sourceMeshRequest.bounds =
				    asset.coverageBounds;
				asset.sourceMeshRequest.meshAssetContentHash =
				    brepKey;
				asset.sourceMeshRequest.
				    meshAssetTessellationAbsTol = ttol.abs;
				asset.sourceMeshRequest.
				    meshAssetTessellationRelTol = ttol.rel;
				asset.sourceMeshRequest.
				    meshAssetTessellationNormTol = ttol.norm;
				asset.sourceMeshRequest.meshAssetTransform =
				    SbMatrix::identity();
				const uint64_t estimatedFaces =
				    std::max<uint64_t>(1,
					static_cast<uint64_t>(asset.dp->d_len) /
					    64);
				asset.sourceMeshRequest.faceCount =
				    estimatedFaces;
				asset.sourceMeshRequest.pointCount =
				    estimatedFaces;
				asset.vertexCount =
				    static_cast<size_t>(estimatedFaces);
				asset.faceCount =
				    static_cast<size_t>(estimatedFaces);
				asset.geometry = asset.coverageGeometry;
				asset.realizedSourceType = "brep";
				asset.sourceMeshReady = true;
				asset.ready = true;
			    }
			}
		    }
		}
		bobol_lod_working_set_release(coverageWorkingSet);
		stream->notePreparationWorkCompleted();
	    });

	    if (asset.terminalEmpty) {
		terminalEmptyOccurrences.fetch_add(1);
		continue;
	    }

	    if (asset.coverageReady && !stream->isCancelled()) {
		/*
		 * Publish a synthetic, unselectable draw-target extent before
		 * this asset's leaf box.  Autoview intentionally waits for the
		 * final exact snapshot below, so these monotonic intermediate
		 * extents improve cold visual feedback without moving the camera.
		 */
		SbBox3f overviewSnapshot;
		overviewSnapshot.makeEmpty();
		{
		    std::lock_guard<std::mutex> guard(aggregateMutex);
		    const SbBox3f occurrenceBounds =
			database_source_transform_bounds(
			    asset.coverageBounds,
			    item.occurrence.localTransform);
		    if (!occurrenceBounds.isEmpty()) {
			aggregateBounds.extendBy(occurrenceBounds);
			item.projectedAreaUpperBound =
			    compact_coverage_detail_priority(occurrenceBounds);
		    }
		    const int64_t now = bu_gettime();
		    if (!aggregateBounds.isEmpty() &&
			(lastOverviewPublication == 0 ||
			 now - lastOverviewPublication >= 100000)) {
			overviewSnapshot = aggregateBounds;
			lastOverviewPublication = now;
		    }
		}
		if (!haveCertifiedWarmBounds && !overviewSnapshot.isEmpty()) {
		    BObolCompactOccurrence overview =
			bobol_database_source_coverage_overview(source, treeName,
			    overviewSnapshot, revision);
		if (overview.geometry)
		    stream->pushPriority(overview);
		}

		const bool includeSourceRequest = asset.sourceMeshReady &&
		    !asset.deferSourceMeshContract;
		BObolCompactOccurrence occurrence =
		    compact_coverage_leaf_occurrence(asset, item.occurrence,
			includeSourceRequest);
		stream->recordManifestOccurrence(occurrence);
		publications.push_back(std::move(occurrence));
		publishedBoxes.fetch_add(1);
		if (asset.deferSourceMeshContract) {
		    std::lock_guard<std::mutex> guard(collect.reuseMutex);
		    asset.deferredOccurrences.push_back(item.occurrence);
		}
	    }

	    /* Only representations which cannot publish a complete lazy contract
	     * from coverage metadata need the deferred realization phase. */
	    if (item.asset && item.asset->dp &&
		!item.asset->sourceMeshReady &&
		item.asset->dp->d_minor_type != DB5_MINORTYPE_BRLCAD_BOT) {
		std::lock_guard<std::mutex> guard(collect.workMutex);
		collect.detailWork.push_back(std::move(item));
	    }
	    }
	    if (!publications.empty())
		stream->pushBatch(std::move(publications));
	    if (!waitForWork)
		break;
	}
    };
    const auto detailWorker = [&]() {
	bu_nice_set(5);
	std::vector<BObolCompactOccurrence> detailBatch;
	detailBatch.reserve(compact_coverage_work_batch_size);
	int64_t lastFlush = bu_gettime();
	const auto flushDetailBatch = [&]() {
	    if (!detailBatch.empty()) {
		stream->pushBatch(std::move(detailBatch));
		detailBatch.clear();
		lastFlush = bu_gettime();
	    }
	};
	for (;;) {
	    compact_coverage_work_item item;
	    {
		std::lock_guard<std::mutex> guard(collect.workMutex);
		if (collect.detailWork.empty())
		    break;
		item = std::move(collect.detailWork.front());
		collect.detailWork.pop_front();
	    }
	    if (!item.asset || stream->isCancelled()) {
		stream->notePreparationWorkCompleted();
		continue;
	    }
	    compact_coverage_asset &asset = *item.asset;
	    /* Authored BoTs already published a complete lazy source contract in
	     * the coverage phase.  Their arrays and PoP hierarchy are view-demand
	     * work and must not be imported merely because the leaf exists.  BREP
	     * and analytic primitives still need terminal representation here. */
	    if (asset.dp &&
		asset.dp->d_minor_type == DB5_MINORTYPE_BRLCAD_BOT) {
		stream->notePreparationWorkCompleted();
		continue;
	    }
	    std::call_once(asset.realizeOnce, [&]() {
		/* The content-addressed mesh cache and the structural manifest have
		 * independent lifetimes.  Requiring a manifest hit here caused a
		 * cold hierarchy census to re-tessellate every BREP even when its
		 * exact PoP payload was already reusable. */
		if (compact_coverage_recover_warm_brep_cache(source, asset))
		    return;
		if (!bobol_lod_working_set_acquire(
		    asset.estimatedWorkingSetBytes))
		    return;
		struct rt_db_internal intern;
		RT_DB_INTERNAL_INIT(&intern);
		bool ownsInternal = false;
		if (!stream->isCancelled() &&
		    rt_db_get_internal(&intern, asset.dp,
			source->getDatabase(), NULL) >= 0) {
		    ownsInternal = true;
		    const struct rt_bot_internal *bot =
			intern.idb_type == ID_BOT && intern.idb_ptr ?
			static_cast<const struct rt_bot_internal *>(
			    intern.idb_ptr) : NULL;
		    if (bot &&
			bot->num_faces >= source->lodBotThreshold.getValue() &&
			cad_source_mesh_request_from_bot(
			    asset.sourceMeshRequest, bot)) {
			asset.sourceMeshRequest.meshAssetPath =
			    asset.assetPath.c_str();
			asset.sourceMeshRequest.meshAssetName =
			    asset.dp->d_namep ? asset.dp->d_namep : "";
			asset.vertexCount = bot->num_vertices;
			asset.faceCount = bot->num_faces;
			asset.mode = bot->mode;
			asset.orientation = bot->orientation;
			asset.sampleFingerprintValid =
			    compact_stream_lod_sample_fingerprint(
				asset.sampleFingerprint, bot);
			if (asset.coverageReady && asset.coverageGeometry) {
			    asset.geometry = asset.coverageGeometry;
			} else {
			    asset.geometry = bobol_cad_structural_bounds_geometry(
				asset.sourceMeshRequest.bounds,
				asset.proxyGeometryTransform);
			}
			asset.ready = asset.geometry ? true : false;
			asset.sourceMeshReady = asset.ready;
			/* Transfer this already-paid cold import into a bounded,
			 * weakly referenced stream lease.  The first visible LoD
			 * task can build its PoP cache from these arrays instead of
			 * rereading and decoding the same multi-hundred-megabyte
			 * BoT.  If the stream window is disabled or immediately
			 * evicts it, the owner below frees it normally. */
			if (asset.ready && !stream->isCancelled()) {
			    struct rt_db_internal *owned =
				new (std::nothrow) struct rt_db_internal;
			    if (owned) {
				*owned = intern;
				RT_DB_INTERNAL_INIT(&intern);
				ownsInternal = false;
				std::shared_ptr<void> owner(owned,
				    [](void *pointer) {
					struct rt_db_internal *internal =
					    static_cast<struct rt_db_internal *>(
						pointer);
					if (internal) {
					    rt_db_free_internal(internal);
					    delete internal;
					}
				    });
				std::shared_ptr<BObolStagedSourceMesh> staged =
				    std::make_shared<BObolStagedSourceMesh>();
				staged->owner = owner;
				staged->bot =
				    static_cast<const struct rt_bot_internal *>(
					owned->idb_ptr);
				staged->assetName =
				    asset.dp->d_namep ? asset.dp->d_namep : "";
				staged->sourceRevision = revision;
				staged->byteCount =
				    compact_coverage_bot_source_bytes(staged->bot);
				if (stream->retainStagedSource(staged))
				    asset.sourceMeshRequest.stagedSource = staged;
			    }
			}
	    } else if (intern.idb_type == ID_BREP && intern.idb_ptr &&
		source->getEffectiveLodDrawMode() == BOBOL_LOD_DRAW_WIRE) {
		/* BREP wire is a first-class progressive representation.  Its
		 * ranges all reference one immutable line buffer and the renderer
		 * selects the view cut directly.  Building the shaded face-set PoP
		 * as well made one BREP appear twice: correct native curves plus a
		 * coarse triangulation overlay which looked like a lingering box. */
		Obol::PartGeometryBuilder wireGeometry;
		if (cad_progressive_wire_part_geometry_from_provider(
			&intern, source, wireGeometry) > 0 &&
		    wireGeometry.wire) {
		    asset.vertexCount = wireGeometry.wire->segmentCount() * 2;
		    asset.faceCount = 0;
		    asset.proxyGeometryTransform = SbMatrix::identity();
		    asset.geometry = bobol_cad_build_geometry(
			std::move(wireGeometry), "BREP wire asset");
		    asset.ready = asset.geometry ? true : false;
		}
	    } else if (intern.idb_type == ID_BREP && intern.idb_ptr &&
		intern.idb_meth && intern.idb_meth->ft_indexed_face_set) {
		const struct bg_tess_tol ttol = source_tess_tol(source);
		const struct bn_tol tol = BN_TOL_INIT_TOL;
		std::shared_ptr<BObolStagedSourceMesh> staged =
		    cad_staged_mesh_from_primitive_face_set(
			source->getDatabase(), asset.dp, &intern, &ttol, &tol,
			revision, asset.sourceMeshRequest, source_stream_cancelled,
			stream);
		if (staged && !stream->isCancelled()) {
		    asset.realizedSourceType = "brep";
		    asset.sourceMeshRequest.meshAssetPath =
			asset.assetPath.c_str();
		    asset.sourceMeshRequest.meshAssetName =
			asset.dp->d_namep ? asset.dp->d_namep : "";
		    asset.vertexCount = staged->pointCount;
		    asset.faceCount = staged->faceCount;
		    /* BREP tessellation is already detached and fully owned on this
		     * bounded worker.  Populate the representation-aware PoP cache
		     * here so eviction of the short staged lease cannot strand a
		     * standing box with no database-side BoT fallback. */
		    struct BObolMeshLodCacheStatus cacheStatus =
			BOBOL_MESH_LOD_CACHE_STATUS_INIT;
		    const int stored = bobol_mesh_lod_cache_store_mesh_variant(
			source->getDatabase(), staged->assetName.getString(),
			staged->points, staged->pointCount, staged->normals,
			staged->faces, staged->faceCount, staged->contentKey,
			staged->shadedCullBackfaces, &cacheStatus);
		    if (stored == BRLCAD_OK) {
			if (staged->featureEdgePoints &&
			    staged->featureEdgePointCount >= 2)
			    (void)bobol_mesh_lod_cache_store_feature_edges(
				source->getDatabase(), cacheStatus.cache_key,
				staged->featureEdgePoints,
				staged->featureEdgePointCount);
			asset.sourceMeshRequest.meshAssetContentHash =
			    cacheStatus.cache_key;
			asset.geometry = asset.coverageReady &&
			    asset.coverageGeometry ? asset.coverageGeometry :
			    bobol_cad_structural_bounds_geometry(
				asset.sourceMeshRequest.bounds,
				asset.proxyGeometryTransform);
			asset.ready = asset.geometry ? true : false;
			asset.sourceMeshReady = asset.ready;
		    }
		    if (!asset.ready) {
			/* Tessellation is presentation data; PoP derivation and cache
			 * persistence are optional accelerators.  Preserve a valid
			 * staged mesh if either operation is unavailable or fails.
			 * Discarding it made the compact stream non-authoritative and
			 * forced the fallback hierarchy walk to repeat the same
			 * expensive BREP tessellation before anything but boxes could
			 * be shown. */
			Obol::PartGeometryBuilder terminalGeometry;
			if (cad_mesh_part_geometry_from_staged_source(
				*staged, terminalGeometry)) {
			    asset.geometry = bobol_cad_build_geometry(
				std::move(terminalGeometry),
				"terminal BREP tessellation");
			    asset.ready = asset.geometry ? true : false;
			    asset.sourceMeshReady = false;
			    asset.lodEligible = false;
			}
		    }
		    if (asset.ready && !stream->isCancelled() &&
			stream->retainStagedSource(staged))
			asset.sourceMeshRequest.stagedSource = staged;
		} else if (!stream->isCancelled()) {
		    /* BREP CDT tessellation can fail on degenerate NURBS trims.
		     * Fall back to the BREP's native wireframe as a terminal
		     * representation instead of leaving the asset uncertified,
		     * which would invalidate the entire compact stream and
		     * force a serial hierarchy walk repeating the failing CDT. */
		    Obol::PartGeometryBuilder wireGeometry;
		    int generated =
			cad_progressive_wire_part_geometry_from_provider(
			    &intern, source, wireGeometry);
		    if (generated <= 0 || !wireGeometry.wire) {
			wireGeometry = Obol::PartGeometryBuilder();
			std::lock_guard<std::mutex> guard(
			    collect.primitiveGeometryMutex);
			generated = cad_wire_part_geometry_from_plot_internal(
			    &intern, source, wireGeometry);
		    }
		    if (generated > 0 && wireGeometry.wire) {
			asset.realizedSourceType = "brep";
			asset.realizedGeometryKind = "wire";
			asset.vertexCount =
			    wireGeometry.wire->segmentCount() * 2;
			asset.faceCount = 0;
			asset.proxyGeometryTransform = SbMatrix::identity();
			asset.geometry = bobol_cad_build_geometry(
			    std::move(wireGeometry), "BREP wire fallback");
			asset.ready = asset.geometry ? true : false;
			asset.sourceMeshReady = false;
			asset.lodEligible = false;
		    }
		}
	    } else if (intern.idb_ptr) {
		/* Ordinary analytic geometry is terminal at the compact-source
		 * layer.  Its conversion may reach legacy NMG/plot code, so keep
		 * that conversion serialized while the detached workers continue
		 * importing and publishing distinct occurrences concurrently. */
		Obol::PartGeometryBuilder geometry;
		const int internalType = intern.idb_type;
		const int drawMode = source_record_draw_mode(source);
		const bool wireGeometry =
		    primitive_uses_wire_in_mesh_mode(internalType) ||
		    ((drawMode == BOBOL_LOD_DRAW_WIRE ||
		      (drawMode == BOBOL_LOD_DRAW_SHADED_BOTS &&
		       (!intern.idb_meth ||
			!intern.idb_meth->ft_indexed_face_set))) &&
		     internalType != ID_BOT);
		int generated = 0;
		bool viewDependent = false;
		{
		    std::lock_guard<std::mutex> guard(
			collect.primitiveGeometryMutex);
		    if (internalType == ID_PNTS) {
			generated = cad_points_part_geometry_from_pnts(
			    static_cast<const struct rt_pnts_internal *>(
				intern.idb_ptr), geometry);
		    } else if (wireGeometry) {
			generated =
			    cad_wire_part_geometry_from_lod_realization_internal(
				&intern, source, asset.coverageBounds, geometry,
				&viewDependent);
			if (!generated)
			    generated = cad_wire_part_geometry_from_plot_internal(
				&intern, source, geometry);
		    } else {
			generated = cad_mesh_part_geometry_from_internal(
			    &intern, source, geometry);
		    }
		}
		if (generated) {
		    if (drawMode == BOBOL_LOD_DRAW_HIDDEN_LINE)
			(void)cad_mesh_append_hidden_line_edges(geometry);
		    asset.realizedSourceType = primitive_type_label(&intern);
		    asset.realizedGeometryKind = geometry.shaded ? "surface" :
			(geometry.points && !geometry.wire ? "point" : "wire");
		    asset.viewDependentCsgGeometry = viewDependent;
		    asset.vertexCount = geometry.shaded ?
			geometry.shaded->positions.size() :
			(geometry.points ? geometry.points->positions.size() :
			 (geometry.wire ? geometry.wire->segmentPoints.size() : 0));
		    asset.faceCount = geometry.shaded ?
			geometry.shaded->indices.size() / 3 : 0;
		    asset.proxyGeometryTransform = SbMatrix::identity();
		    asset.geometry = bobol_cad_build_geometry(
			std::move(geometry), "direct compact asset");
		    asset.ready = asset.geometry ? true : false;
		}
	    }
		}
		if (ownsInternal)
		    rt_db_free_internal(&intern);
		bobol_lod_working_set_release(
		    asset.estimatedWorkingSetBytes);
	    });

	    if (!asset.ready || stream->isCancelled()) {
		stream->notePreparationWorkCompleted();
		continue;
	    }

	    BObolCompactOccurrence occurrence;
	    occurrence.geometry = asset.geometry;
	    occurrence.geometryTransform =
		asset.proxyGeometryTransform;
	    occurrence.localTransform = item.occurrence.localTransform;
	    occurrence.viewDependentCsgGeometry =
		asset.viewDependentCsgGeometry ? TRUE : FALSE;
	    occurrence.lodBacked = asset.lodEligible ? TRUE : FALSE;
	    /*
	     * The coverage occurrence is not merely a visual AABB: it is the
	     * retained leaf that the view-LoD action will refine in place.  Keep
	     * the source contract discovered by this worker with that occurrence.
	     * Omitting it leaves a leaf marked lodBacked but with no request,
	     * which the submit action must skip.  The completed worker stream is
	     * normally adopted as authoritative, so a later serial realization
	     * cannot be relied upon to repair this metadata.
	     */
	    occurrence.sourceMeshRequestValid = asset.sourceMeshReady ?
		TRUE : FALSE;
	    if (occurrence.sourceMeshRequestValid)
		occurrence.sourceMeshRequest = asset.sourceMeshRequest;
	    occurrence.occurrenceIndex = item.occurrence.occurrenceIndex;
	    occurrence.booleanOperation = item.occurrence.booleanOperation;
	    occurrence.summary = item.occurrence.summary;
	    if (!asset.realizedSourceType.empty())
		occurrence.summary.sourceType =
		    asset.realizedSourceType.c_str();
	    if (occurrence.sourceMeshRequestValid) {
		compact_source_mesh_request_sync(occurrence.sourceMeshRequest,
		    occurrence.summary);
		compact_summary_lod_from_source_mesh_request(occurrence.summary,
		    occurrence.sourceMeshRequest);
		occurrence.summary.boundsValid = TRUE;
		occurrence.summary.bounds = asset.coverageBounds;
	    } else if (asset.geometry && asset.geometry->wire) {
		occurrence.summary.shapeKind =
		    BObolRealizedShapeSummary::SHAPE_VLIST;
		occurrence.summary.geometryKind =
		    asset.realizedGeometryKind.empty() ? "wire" :
		    asset.realizedGeometryKind.c_str();
		occurrence.summary.pointCount = asset.vertexCount;
		occurrence.summary.commandCount = asset.vertexCount;
		occurrence.summary.segmentCount =
		    asset.geometry->wire->segmentCount();
		occurrence.summary.boundsValid = TRUE;
		occurrence.summary.bounds = asset.geometry->wire->bounds;
	    } else if (asset.geometry && asset.geometry->points) {
		occurrence.summary.shapeKind =
		    BObolRealizedShapeSummary::SHAPE_VLIST;
		occurrence.summary.geometryKind = "point";
		occurrence.summary.pointCount = asset.vertexCount;
		occurrence.summary.commandCount = asset.vertexCount;
		occurrence.summary.pointPrimitiveCount = asset.vertexCount;
		occurrence.summary.boundsValid = TRUE;
		occurrence.summary.bounds = asset.geometry->points->bounds;
	    } else if (asset.geometry && asset.geometry->shaded) {
		occurrence.summary.shapeKind =
		    BObolRealizedShapeSummary::SHAPE_MESH;
		occurrence.summary.geometryKind = "surface";
		occurrence.summary.pointCount = asset.vertexCount;
		occurrence.summary.triangleCount = asset.faceCount;
		occurrence.summary.indexCount =
		    asset.geometry->shaded->indices.size();
		occurrence.summary.boundsValid = TRUE;
		occurrence.summary.bounds = asset.geometry->shaded->bounds;
	    }
	    stream->recordManifestOccurrence(occurrence);
	    detailBatch.push_back(std::move(occurrence));
	    if (!asset.coverageReady)
		publishedTerminalOnly.fetch_add(1);
	    publishedContracts.fetch_add(1);
	    stream->notePreparationWorkCompleted();
	    if (detailBatch.size() >= compact_coverage_work_batch_size ||
		bu_gettime() - lastFlush >= 50000)
		flushDetailBatch();
	}
	flushDetailBatch();
    };
    std::vector<std::thread> workers;
    BObolParallelBudgetLease coverageBudget;
    size_t coverageWorkerCount = 0;
    if (!selectiveWarmReplay) {
	coverageWorkerCount =
	    coverageBudget.tryAcquireHelpers(workerCount);
	try {
	    workers.reserve(coverageWorkerCount);
	    for (size_t i = 0; i < coverageWorkerCount; i++)
		workers.push_back(std::thread(coverageWorker, true));
	} catch (...) {
	    /* Successfully started consumers drain the complete queue.  If no
	     * helper could start, the producer thread drains it after enumeration
	     * below. */
	}
    }
    if (!selectiveWarmReplay && workers.empty()) {
	try {
	    collect.producerAssist = [&]() { coverageWorker(false); };
	} catch (const std::bad_alloc &) {
	    /* End-of-walk fallback below still guarantees completion. */
	}
    }

    /*
     * Enumeration is the producer, not a prerequisite.  The old two-phase
     * walk held every occurrence until the complete hierarchy was known,
     * creating seconds of blank UI on 50k+ cold scenes while all CPUs sat
     * idle.  Workers now import bounds and publish the expanding overview/
     * leaf boxes while db_walk_tree continues discovering later branches.
     */
    int walkResult = 0;
    if (!selectiveWarmReplay) {
	struct db_tree_state initialState;
	db_init_db_tree_state(&initialState, source->getDatabase());
	initialState.ts_stop_at_regions = 0;
	const char *treeNames[1] = {treeName};
	walkResult = db_walk_tree_leaf_instances(
	    source->getDatabase(), 1, treeNames, 1, &initialState, NULL, NULL,
	    compact_coverage_collect_leaf, &collect);
	db_free_db_tree_state(&initialState);
    }
    /* Accumulate the profile after enumeration, but keep it producer-local
     * until workers distinguish terminal-empty BoTs from invalid nonempty
     * records. Publishing the raw hierarchy count as a complete discovery
     * permanently stranded streams containing valid zero-face placeholders. */
    BObolCompactSourceProfile profile;
    if (walkResult >= 0 && !selectiveWarmReplay) {
	profile.valid = TRUE;
	profile.occurrenceCount = collect.occurrenceCount;
	profile.uniqueAssetCount = collect.assets.size();
	profile.reusedOccurrenceCount = profile.occurrenceCount >
	    profile.uniqueAssetCount ? profile.occurrenceCount -
	    profile.uniqueAssetCount : 0;
	for (const std::unique_ptr<compact_coverage_asset> &asset :
	     collect.assets) {
	    const uint64_t encodedBytes =
		database_source_encoded_source_bytes(source->getDatabase(),
		    asset ? asset->dp : NULL);
	    profile.largestAssetBytes = std::max(profile.largestAssetBytes,
		encodedBytes);
	    profile.encodedSourceBytes = encodedBytes >
		UINT64_MAX - profile.encodedSourceBytes ? UINT64_MAX :
		profile.encodedSourceBytes + encodedBytes;
	}
    }
    {
	std::lock_guard<std::mutex> guard(collect.workMutex);
	collect.work.insert(collect.work.end(),
	    std::make_move_iterator(collect.producerWork.begin()),
	    std::make_move_iterator(collect.producerWork.end()));
	collect.producerWork.clear();
	collect.producerDone = true;
    }
    collect.workReady.notify_all();
    if (!selectiveWarmReplay && workers.empty()) {
	coverageWorker(true);
    } else {
	for (std::thread &thread : workers)
	    thread.join();
    }
    coverageWorkerCount = workers.empty() && !selectiveWarmReplay ? 1 :
	workers.size();
    coverageBudget.release();
    if (walkResult < 0 || stream->isCancelled())
	return -1;
    const size_t emptyOccurrenceCount = terminalEmptyOccurrences.load();
    const size_t drawableOccurrenceCount =
	emptyOccurrenceCount >= collect.occurrenceCount ? 0 :
	collect.occurrenceCount - emptyOccurrenceCount;
    stream->setExpectedCount(drawableOccurrenceCount);
    if (collect.assets.empty())
	return 0;

    /* Coverage has now produced the exact finite terminal-representation
     * queue.  Add its denominator before reuse proof or detail workers begin
     * so progress advances monotonically across coverage and detail work. */
    stream->addPreparationWorkCount(collect.detailWork.size());

    /* Resolve only the ambiguous broad groups.  The proof scans borrowed
     * serialized arrays and therefore has a tiny, bounded working set even
     * for multi-gigabyte meshes.  Boxes have already reached the GUI, while
     * only one representative request per plausible group was allowed to
     * enter the expensive resident/PoP pipeline. */
    size_t transformedAssets = 0;
    size_t transformedOccurrences = 0;
    for (auto &groupEntry : collect.reuseGroups) {
	std::vector<compact_coverage_asset *> &group = groupEntry.second;
	if (group.size() < 2)
	    continue;
	std::vector<compact_coverage_asset *> representatives;
	compact_coverage_asset *primary = NULL;
	for (compact_coverage_asset *candidate : group) {
	    if (!candidate)
		continue;
	    if (!candidate->deferSourceMeshContract) {
		representatives.push_back(candidate);
		if (!primary)
		    primary = candidate;
	    }
	}
	if (!primary)
	    continue;

	/* The common expanded-instance case has one representative followed by
	 * many exact copies.  Prove those copies in parallel: each worker scans
	 * read-only mapped pages and owns only small decode blocks.  Candidates
	 * which fail the primary proof are resolved serially below, preserving
	 * correctness for a broad-key collision containing several distinct
	 * duplicate families. */
	std::vector<compact_coverage_asset *> candidates;
	for (compact_coverage_asset *candidate : group) {
	    if (candidate && candidate->deferSourceMeshContract)
		candidates.push_back(candidate);
	}
	std::vector<SbMatrix> primaryTransforms(candidates.size(),
	    SbMatrix::identity());
	std::vector<unsigned char> primaryMatches(candidates.size(), 0);
	std::atomic<size_t> nextCandidate(0);
	const size_t requestedProofWorkerCount = std::max<size_t>(1,
	    std::min(workerCount, candidates.size()));
	BObolParallelBudgetLease proofBudget;
	const size_t proofWorkerCount = proofBudget.tryAcquireHelpers(
	    requestedProofWorkerCount);
	const auto proofWorker = [&]() {
	    for (;;) {
		const size_t candidateIndex = nextCandidate.fetch_add(1);
		if (candidateIndex >= candidates.size())
		    break;
		primaryMatches[candidateIndex] =
		    compact_coverage_serialized_rigid_match(
			source->getDatabase(), primary->dp,
			candidates[candidateIndex]->dp,
			primaryTransforms[candidateIndex],
			mappedDatabase.file) ? 1 : 0;
	    }
	};
	std::vector<std::thread> proofWorkers;
	try {
	    proofWorkers.reserve(proofWorkerCount);
	    for (size_t i = 0; i < proofWorkerCount; ++i)
		proofWorkers.push_back(std::thread(proofWorker));
	} catch (...) {
	}
	if (proofWorkers.empty()) {
	    proofWorker();
	} else {
	    for (std::thread &worker : proofWorkers)
		worker.join();
	}
	proofBudget.release();

	for (size_t candidateIndex = 0;
	     candidateIndex < candidates.size(); ++candidateIndex) {
	    compact_coverage_asset *candidate = candidates[candidateIndex];
	    const BObolSourceMeshRequest objectRequest =
		candidate->sourceMeshRequest;
	    bool matched = primaryMatches[candidateIndex] != 0;
	    compact_coverage_asset *matchedRepresentative =
		matched ? primary : NULL;
	    SbMatrix transform = primaryTransforms[candidateIndex];
	    if (!matched) {
		for (compact_coverage_asset *representative : representatives) {
		    if (!representative || representative == primary ||
			!representative->sourceMeshReady)
			continue;
		    if (!compact_coverage_serialized_rigid_match(
			    source->getDatabase(), representative->dp,
			    candidate->dp, transform,
			    mappedDatabase.file))
			continue;
		    matchedRepresentative = representative;
		    matched = true;
		    break;
		}
	    }
	    if (matched && matchedRepresentative) {
		candidate->sourceMeshRequest.meshAssetPath =
		    matchedRepresentative->sourceMeshRequest.meshAssetPath;
		candidate->sourceMeshRequest.meshAssetName =
		    matchedRepresentative->sourceMeshRequest.meshAssetName;
		candidate->sourceMeshRequest.meshAssetBounds =
		    matchedRepresentative->sourceMeshRequest.meshAssetBounds;
		candidate->sourceMeshRequest.meshAssetContentHash =
		    matchedRepresentative->sourceMeshRequest.
			meshAssetContentHash;
		candidate->sourceMeshRequest.meshAssetTransform = transform;
		compact_stream_lod_asset_record_store(source->getDatabase(),
		    candidate->dp, objectRequest,
		    matchedRepresentative->sourceMeshRequest, transform);
		transformedAssets++;
	    }
	    if (!matched)
		representatives.push_back(candidate);

	    /* Whether reused or independently retained, release the source
	     * contract only after the ambiguity has been resolved.  Merging this
	     * richer record preserves the already-visible box, placement,
	     * selection state and semantic identity. */
	    candidate->deferSourceMeshContract = false;
	    for (const compact_coverage_occurrence &leaf :
		 candidate->deferredOccurrences) {
		BObolCompactOccurrence upgrade =
		    compact_coverage_leaf_occurrence(*candidate, leaf, true);
		stream->recordManifestOccurrence(upgrade);
		stream->push(std::move(upgrade));
		publishedContracts.fetch_add(1);
		transformedOccurrences++;
	    }
	    candidate->deferredOccurrences.clear();
	}
    }
    if (getenv("BOBOL_DRAW_TIMING") && transformedOccurrences)
	bu_log("[obol-timing] serialized transformed reuse: %zu assets, "
	       "%zu contracts\n", transformedAssets,
	       transformedOccurrences);

    /*
     * Leaf AABBs may already fill the producer queue faster than the GUI can
     * adopt them.  Once the parallel bound pass knows every occurrence,
     * publish one unselectable whole-target extent through the priority lane.
     * It is intentionally absent from the final authoritative compact index;
     * adoption therefore removes it atomically after all leaf boxes/meshes
     * are present.
     */
    if (!aggregateBounds.isEmpty()) {
	/* The aggregate overview remains useful even when it is conservative:
	 * it is the earliest complete visual scope of the draw target.  A warm
	 * exact extent is stronger evidence and must never be replaced by this
	 * provisional union. */
	if (!haveCertifiedWarmBounds) {
	    stream->setCoverageBounds(aggregateBounds);
	    BObolCompactOccurrence overview =
		bobol_database_source_coverage_overview(source, treeName,
		    aggregateBounds, revision);
	    if (overview.geometry)
		stream->pushPriority(overview);
	}

	SbBox3f terminalBounds = haveCertifiedWarmBounds ?
	    certifiedWarmBounds : aggregateBounds;
	bool terminalBoundsExact = haveCertifiedWarmBounds ||
	    collect.aggregateBoundsExact;
	if (!terminalBoundsExact) {
	    SbBox3f semanticBounds;
	    if (source_bounds_from_database_path(source, treeName,
		    semanticBounds, stream)) {
		terminalBounds = semanticBounds;
		terminalBoundsExact = true;
	    }
	}
	if (terminalBoundsExact) {
	    stream->setCoverageBounds(terminalBounds);
	    if (!haveCertifiedWarmBounds && terminalBounds != aggregateBounds) {
		BObolCompactOccurrence exactOverview =
		    bobol_database_source_coverage_overview(source, treeName,
			terminalBounds, revision);
		if (exactOverview.geometry)
		    stream->pushPriority(exactOverview);
	}
	    /* Completion means semantic exactness, not merely that every leaf
	     * contributed to a conservative aggregate.  The priority lane is
	     * drained first, so a consumer observing this flag will publish the
	     * terminal overview before applying the one-shot autoview. */
	    stream->setCoverageBoundsComplete(true);
	}
    }
    if (stream->isCancelled())
	return -1;
    const int64_t coverageCompleted = bu_gettime();
    if (getenv("BOBOL_DRAW_TIMING"))
	bu_log("[obol-timing] coverage bounds: %.1f ms; %zu occurrences, "
	       "%zu assets, %zu workers, %zu boxes\n",
	       static_cast<double>(coverageCompleted - collectStart) / 1000.0,
	       collect.occurrenceCount, collect.assets.size(),
	       coverageWorkerCount,
	       publishedBoxes.load());

    /* Bounds-first is a scheduling barrier, not a loss of parallelism.  Once
     * complete visual coverage and an exact target extent are available,
     * reuse the same bounded worker count to import the source arrays needed
     * by PoP and enrich each standing leaf in place. */
    std::stable_sort(collect.detailWork.begin(), collect.detailWork.end(),
	[](const compact_coverage_work_item &a,
	    const compact_coverage_work_item &b) {
	    return a.projectedAreaUpperBound > b.projectedAreaUpperBound;
	});
    workers.clear();
    BObolParallelBudgetLease detailBudget;
    const size_t detailWorkerCount =
	detailBudget.tryAcquireHelpers(workerCount);
    try {
	workers.reserve(detailWorkerCount);
	for (size_t i = 0; i < detailWorkerCount; i++)
	    workers.push_back(std::thread(detailWorker));
    } catch (...) {
    }
    if (workers.empty()) {
	detailWorker();
    } else {
	for (std::thread &thread : workers)
	    thread.join();
    }
    detailBudget.release();
    if (stream->isCancelled())
	return -1;
    if (profile.valid) {
	profile.occurrenceCount = drawableOccurrenceCount;
	profile.uniqueAssetCount = 0;
	profile.encodedSourceBytes = 0;
	profile.largestAssetBytes = 0;
	for (const std::unique_ptr<compact_coverage_asset> &asset :
	     collect.assets) {
	    if (!asset || asset->terminalEmpty)
		continue;
	    profile.uniqueAssetCount++;
	    const uint64_t encodedBytes =
		database_source_encoded_source_bytes(source->getDatabase(),
		    asset->dp);
	    profile.largestAssetBytes = std::max(
		profile.largestAssetBytes, encodedBytes);
	    profile.encodedSourceBytes = encodedBytes >
		UINT64_MAX - profile.encodedSourceBytes ? UINT64_MAX :
		profile.encodedSourceBytes + encodedBytes;
	}
	profile.reusedOccurrenceCount = profile.occurrenceCount >
	    profile.uniqueAssetCount ? profile.occurrenceCount -
	    profile.uniqueAssetCount : 0;
	profile.valid = profile.occurrenceCount > 0 &&
	    profile.uniqueAssetCount > 0 &&
	    profile.uniqueAssetCount <= profile.occurrenceCount &&
	    profile.encodedSourceBytes > 0 &&
	    profile.largestAssetBytes > 0;
	if (profile.isValid(drawableOccurrenceCount)) {
	    stream->setSourceProfile(profile);
	}
    }
    const int64_t detailCompleted = bu_gettime();

    /* A unique broad signature cannot be a rigid transformed copy of another
     * asset in this root.  Seed those self-assets into the realization cache,
     * allowing the authoritative serial identity walk below to avoid a second
     * import.  Ambiguous groups retain only their already-published boxes and
     * proceed through exact PCA verification before sharing geometry. */
    std::unordered_map<std::string, size_t> broadCounts;
    for (const std::unique_ptr<compact_coverage_asset> &asset :
	 collect.assets) {
	const std::string key = compact_coverage_broad_key(*asset);
	if (!key.empty())
	    broadCounts[key]++;
    }
    size_t seeded = 0;
    for (const std::unique_ptr<compact_coverage_asset> &assetPtr :
	 collect.assets) {
	compact_coverage_asset &asset = *assetPtr;
	const std::string broadKey = compact_coverage_broad_key(asset);
	const bool brepAsset = asset.dp &&
	    asset.dp->d_minor_type == DB5_MINORTYPE_BRLCAD_BREP;
	const bool nativeBrepWire = brepAsset && asset.geometry &&
	    asset.geometry->wire && !asset.sourceMeshReady;
	if ((!brepAsset &&
	     (broadKey.empty() || broadCounts[broadKey] != 1)) ||
	    !asset.geometry || !asset.ready ||
	    (!asset.sourceMeshReady && !nativeBrepWire))
	    continue;
	/* A self asset needs no transformed-reuse mapping record.  The completed
	 * leaf manifest persists its canonical source request directly; writing
	 * one LMDB record for every ordinary unique mesh made cold completion
	 * transaction-bound and inflated the draw cache by tens of megabytes.
	 *
	 * The cached geometry is the shared unit AABB used by cold coverage, not
	 * an object-coordinate box.  Preserve its geometry-to-asset transform.
	 * Storing identity here made the following authoritative walk install a
	 * 0..1 proxy while retaining the real mesh request bounds.  Autoview then
	 * framed the unit cube and view culling correctly rejected the actual
	 * (often million-unit) mesh forever.
	 */
	const SbBox3f &cachedBounds = asset.sourceMeshReady ?
	    asset.sourceMeshRequest.bounds : asset.geometry->wire->bounds;
	cache->storeMeshCadGeometryReference(asset.cacheKey, asset.geometry,
	    asset.proxyGeometryTransform, brepAsset ? "brep" : "bot",
	    nativeBrepWire ? "wire" : "aabb", &cachedBounds, true,
	    asset.sourceMeshReady ? &asset.sourceMeshRequest : NULL);
	seeded++;
    }
    if (getenv("BOBOL_DRAW_TIMING"))
	bu_log("[obol-timing] coverage prepass: %.1f ms "
	       "(bounds %.1f, detail %.1f); %zu occurrences, "
	       "%zu assets, %zu workers, %zu boxes, %zu contracts, "
	       "%zu unique assets seeded, "
	       "global peak=%zu bytes/%zu tasks\n",
	       static_cast<double>(bu_gettime() - collectStart) / 1000.0,
	       static_cast<double>(coverageCompleted - collectStart) / 1000.0,
	       static_cast<double>(detailCompleted - coverageCompleted) / 1000.0,
	       collect.occurrenceCount, collect.assets.size(), workerCount,
	       publishedBoxes.load(), publishedContracts.load(),
	       seeded,
	       bobol_lod_working_set_global_peak_bytes(),
	       bobol_lod_working_set_global_peak_tasks());

    /* Every occurrence now has either a lazy source-mesh contract or terminal
     * compact geometry.  When all assets reached one of those states, this
     * stream is the authoritative realization and a second serial hierarchy
     * walk would only repeat imports, tessellation, identity construction and
     * publication already completed above. */
    const size_t publishedOccurrenceCoverage =
	publishedBoxes.load() + publishedTerminalOnly.load();
    bool authoritativeStream = drawableOccurrenceCount > 0 &&
	publishedOccurrenceCoverage == drawableOccurrenceCount;
    size_t uncertifiedCoverage = 0;
    size_t uncertifiedRepresentation = 0;
    for (const std::unique_ptr<compact_coverage_asset> &asset :
	 collect.assets) {
	if (!asset || !asset->dp) {
	    uncertifiedCoverage++;
	    authoritativeStream = false;
	    continue;
	}
	if (asset->terminalEmpty)
	    continue;
	const bool lazyMesh = asset->lodEligible && asset->sourceMeshReady;
	const bool terminalGeometry = asset->ready && asset->geometry &&
	    !asset->geometry->structuralProxy;
	if (!asset->coverageReady && !terminalGeometry) {
	    uncertifiedCoverage++;
	    if (getenv("BOBOL_DRAW_TIMING_VERBOSE"))
		bu_log("[obol-timing] uncertified coverage asset: %s "
		       "minor=%d ready=%d\n",
		       asset->dp->d_namep ? asset->dp->d_namep : "?",
		       asset->dp->d_minor_type,
		       asset->coverageReady ? 1 : 0);
	    authoritativeStream = false;
	    continue;
	}
	if (!lazyMesh && !terminalGeometry) {
	    uncertifiedRepresentation++;
	    if (getenv("BOBOL_DRAW_TIMING_VERBOSE"))
		bu_log("[obol-timing] uncertified representation asset: %s "
		       "minor=%d lod=%d source=%d ready=%d geometry=%d "
		       "structural=%d\n",
		       asset->dp->d_namep ? asset->dp->d_namep : "?",
		       asset->dp->d_minor_type,
		       asset->lodEligible ? 1 : 0,
		       asset->sourceMeshReady ? 1 : 0,
		       asset->ready ? 1 : 0,
		       asset->geometry ? 1 : 0,
		       asset->geometry && asset->geometry->structuralProxy ? 1 : 0);
	    authoritativeStream = false;
	}
    }
    if (getenv("BOBOL_DRAW_TIMING"))
	bu_log("[obol-timing] coverage certification: authoritative=%d "
	       "occurrences=%zu drawable=%zu empty=%zu boxes=%zu "
	       "terminal_only=%zu assets=%zu "
	       "missing_bounds=%zu "
	       "missing_terminal=%zu\n", authoritativeStream ? 1 : 0,
	       collect.occurrenceCount, drawableOccurrenceCount,
	       emptyOccurrenceCount, publishedBoxes.load(),
	       publishedTerminalOnly.load(), collect.assets.size(),
	       uncertifiedCoverage,
	       uncertifiedRepresentation);
    if (authoritativeStreamOut)
	*authoritativeStreamOut = authoritativeStream;
    (void)stream->sealManifest(drawableOccurrenceCount);
    return publishedBoxes.load() > static_cast<size_t>(INT_MAX) ? INT_MAX :
	static_cast<int>(publishedBoxes.load());
}

BObolCompactOccurrence
bobol_database_source_coverage_overview(const SoBRLDatabaseSource *source,
	const char *treeName, const SbBox3f &bounds, uint32_t revision)
{
    BObolCompactOccurrence overview;
    if (!source || !treeName || !treeName[0] || bounds.isEmpty())
	return overview;

    overview.geometry = compact_coverage_overview_geometry(bounds);
    overview.geometryTransform = SbMatrix::identity();
    if (!overview.geometry)
	return overview;
    overview.summary = compact_occurrence_summary(source,
	treeName, treeName, "proxy", "overview-aabb", revision,
	BObolRealizedShapeSummary::SHAPE_VLIST);
    overview.summary.recordRole = "lod-overview";
    overview.summary.visible = TRUE;
    overview.summary.selectable = FALSE;
    overview.summary.lodAvailable = TRUE;
    overview.summary.lodActiveCut = BOBOL_LOD_QUALITY_PROXY;
    overview.summary.lodBoundsMin = bounds.getMin();
    overview.summary.lodBoundsMax = bounds.getMax();
    overview.summary.pointCount = 24;
    overview.summary.commandCount = 24;
    overview.summary.segmentCount = 12;
    overview.summary.boundsValid = TRUE;
    overview.summary.bounds = bounds;
    return overview;
}

bool
bobol_database_source_uses_serialized_bot_coverage(
    const SoBRLDatabaseSource *source, struct db_i *database)
{
    if (!source || !database || db_version(database) != 5 ||
	!source->usesMeshRealization() || source->lodBotThreshold.getValue() == 0 ||
	source_uses_evaluated_path_realization(source) ||
	source_has_auxiliary_children(source))
	return false;

    const std::string name = database_source_leaf_component(source->path.getValue());
    struct directory *dp = name.empty() ? RT_DIR_NULL :
	db_lookup(database, name.c_str(), LOOKUP_QUIET);
    return dp && !(dp->d_flags & RT_DIR_COMB) &&
	dp->d_major_type == DB5_MAJORTYPE_BRLCAD &&
	dp->d_minor_type == DB5_MINORTYPE_BRLCAD_BOT;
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
