/*          M E S H _ L O D _ P O P _ B U I L D . C P P
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 *
 * Based off of code from https://github.com/bhaettasch/pop-buffer-demo
 * Copyright (c) 2016 Benjamin Hattasch and X3DOM
 * The MIT License (MIT)
 */

#include "common.h"
#include "mesh_lod_cache_private.h"

void
BObolPopState::buildCutSchedule(void)
{
    const double extent[3] = {
	static_cast<double>(maxx - minx),
	static_cast<double>(maxy - miny),
	static_cast<double>(maxz - minz)
    };
    uint8_t bits[3] = {1, 1, 1};
    for (int axis = 0; axis < 3; ++axis)
	if (!(extent[axis] > 0.0))
	    bits[axis] = BOBOL_MESH_LOD_QUANTIZATION_BITS;

    cutCount = 0;
    while (cutCount < POP_CUT_COUNT_MAX) {
	BObolPopCut &cut = cuts[cutCount++];
	for (int axis = 0; axis < 3; ++axis)
	    cut.bits[axis] = bits[axis];
	if (bits[0] >= BOBOL_MESH_LOD_QUANTIZATION_BITS &&
	    bits[1] >= BOBOL_MESH_LOD_QUANTIZATION_BITS &&
	    bits[2] >= BOBOL_MESH_LOD_QUANTIZATION_BITS) {
	    cut.objectError = 0.0;
	    break;
	}

	double squaredError = 0.0;
	for (int axis = 0; axis < 3; ++axis) {
	    const double mask = std::ldexp(1.0,
		BOBOL_MESH_LOD_QUANTIZATION_BITS - bits[axis]);
	    const double axisError =
		0.5 * mask * extent[axis] / 65535.0;
	    squaredError += axisError * axisError;
	}
	cut.objectError = std::sqrt(squaredError);

	int refineAxis = -1;
	double largestAxisError = -1.0;
	for (int axis = 0; axis < 3; ++axis) {
	    if (bits[axis] >= BOBOL_MESH_LOD_QUANTIZATION_BITS)
		continue;
	    const double axisError =
		extent[axis] / std::ldexp(1.0, bits[axis]);
	    if (axisError > largestAxisError) {
		largestAxisError = axisError;
		refineAxis = axis;
	    }
	}
	if (refineAxis < 0)
	    break;
	++bits[refineAxis];
    }
    maxPopCut = cutCount ? static_cast<int>(cutCount) - 1 : 0;
    memset(firstCutForBits, UINT8_MAX, sizeof(firstCutForBits));
    for (int axis = 0; axis < 3; ++axis) {
	firstCutForBits[axis][0] = 0;
	for (uint32_t cut = 0; cut < cutCount; ++cut)
	    for (int bit = 1; bit <= cuts[cut].bits[axis]; ++bit)
		if (firstCutForBits[axis][bit] == UINT8_MAX)
		    firstCutForBits[axis][bit] = static_cast<uint8_t>(cut);
    }
}

int
BObolPopState::activationCutForTriangle(
    const BObolPopRec triangle[3]) const
{
    if (!triangle || !cutCount)
	return maxPopCut;

    const auto pairCut = [this](const BObolPopRec &a,
	const BObolPopRec &b) {
	const unsigned short av[3] = {a.x, a.y, a.z};
	const unsigned short bv[3] = {b.x, b.y, b.z};
	int cut = maxPopCut;
	bool distinguishable = false;
	for (int axis = 0; axis < 3; ++axis) {
	    const unsigned int differing =
		static_cast<unsigned int>(av[axis] ^ bv[axis]);
	    if (!differing)
		continue;
	    distinguishable = true;
#if defined(__GNUC__) || defined(__clang__)
	    const int mostSignificantBit = 31 - __builtin_clz(differing);
#else
	    int mostSignificantBit = 0;
	    for (unsigned int bits = differing; bits >>= 1;)
		++mostSignificantBit;
#endif
	    const int requiredBits =
		BOBOL_MESH_LOD_QUANTIZATION_BITS - mostSignificantBit;
	    const uint8_t firstCut = firstCutForBits[axis][requiredBits];
	    if (firstCut != UINT8_MAX)
		cut = std::min(cut, static_cast<int>(firstCut));
	}
	return distinguishable ? cut : maxPopCut;
    };

    /* A triangle cannot contribute an area until all three of its vertex
     * pairs are distinguishable.  Activating at the first distinct edge
     * floods a coarse spatial cut with collapsed triangles: they consume the
     * renderer budget while producing only a handful of visible facets. */
    return std::max(pairCut(triangle[0], triangle[1]),
	std::max(pairCut(triangle[1], triangle[2]),
	    pairCut(triangle[0], triangle[2])));
}

bool
BObolPopState::classifySpatialFace(BObolPopSourceReader &reader,
	uint32_t sourceFace,
	uint8_t &activation, uint16_t &cell) const
{
    if (sourceFace >= faceCount || !cutCount)
	return false;

    const fastf_t extent[3] = {maxx - minx, maxy - miny, maxz - minz};
    const fastf_t minimum[3] = {minx, miny, minz};
    int face[3] = {};
    if (!reader.face(sourceFace, face) || face[0] == face[1] ||
	face[1] == face[2] || face[0] == face[2])
	return false;

    BObolPopRec triangle[3];
    double centroid[3] = {0.0, 0.0, 0.0};
    for (size_t corner = 0; corner < 3; ++corner) {
	if (face[corner] < 0 ||
	    static_cast<size_t>(face[corner]) >= vertexCount)
	    return false;
	point_t point;
	if (!reader.point(static_cast<size_t>(face[corner]), point))
	    return false;
	for (int axis = 0; axis < 3; ++axis) {
	    if (extent[axis] > 0.0) {
		const double scaled = std::max(0.0, std::min(
		    static_cast<double>(USHRT_MAX),
		    (static_cast<double>(point[axis]) -
		     static_cast<double>(minimum[axis])) /
		    static_cast<double>(extent[axis]) * USHRT_MAX));
		const unsigned short quantized =
		    static_cast<unsigned short>(floor(scaled));
		if (axis == X)
		    triangle[corner].x = quantized;
		else if (axis == Y)
		    triangle[corner].y = quantized;
		else
		    triangle[corner].z = quantized;
	    }
	    centroid[axis] += point[axis];
	}
    }
    activation = static_cast<uint8_t>(activationCutForTriangle(triangle));

    constexpr size_t side = BOBOL_MESH_LOD_CLUSTER_GRID_RESOLUTION;
    size_t coordinate[3] = {0, 0, 0};
    for (int axis = 0; axis < 3; ++axis) {
	centroid[axis] /= 3.0;
	if (extent[axis] > 0.0) {
	    const double scaled = floor((centroid[axis] - minimum[axis]) /
		extent[axis] * side);
	    coordinate[axis] = scaled <= 0.0 ? 0 :
		static_cast<size_t>(std::min<double>(side - 1, scaled));
	}
    }
    cell = static_cast<uint16_t>(coordinate[X] +
	side * (coordinate[Y] + side * coordinate[Z]));
    return true;
}

bool
BObolPopState::triProcess(void)
{
    uint64_t progressTotal = static_cast<uint64_t>(faceCount) >
	UINT64_MAX / 2 ? UINT64_MAX : static_cast<uint64_t>(faceCount) * 2;
    progressTotal = static_cast<uint64_t>(vertexCount) >
	UINT64_MAX - progressTotal ? UINT64_MAX :
	progressTotal + static_cast<uint64_t>(vertexCount);
    reportProgress(BOBOL_LOD_PRODUCER_STAGE_FACE_CLASSIFICATION, 0,
	progressTotal);
    vertexTriMinCut.assign(vertexCount,
	UINT8_MAX);
    cutTriVerts.resize(cutCount);
    cutTris.resize(cutCount);

    /* Face activation is independent for every triangle.  The old loop did
     * nine floating-point divisions and all activation work serially before
     * any cold PoP cut could become usable.  Classify large meshes in bounded
     * disjoint ranges, recording only one byte per source face.  The merge
     * below remains serial and source ordered, preserving byte-for-byte
     * deterministic cache topology regardless of worker count. */
    faceActivationCut.assign(faceCount, UINT8_MAX);
    /* Spatial pages exist to make one large logical mesh independently
     * resident and drawable.  A mesh which fits in one page gains no spatial
     * selectivity from that representation: duplicating its global PoP
     * records into a one-page chunk instead adds a 512-cell classification,
     * another complete geometry record, and several cache lookups.  Hubble's
     * thousands of modest BoTs made that fixed per-asset tax dominate cold
     * and warm population. */
    const bool buildSpatialCells =
	faceCount > BOBOL_MESH_LOD_CHUNK_FACE_TARGET;
    if (buildSpatialCells)
	faceClusterCell.assign(faceCount, UINT16_MAX);
    else
	faceClusterCell.clear();
    const fastf_t extent[3] = {
	maxx - minx, maxy - miny, maxz - minz
    };
    const fastf_t minimum[3] = {minx, miny, minz};
    fastf_t quantizeScale[3] = {0.0, 0.0, 0.0};
    for (int axis = 0; axis < 3; ++axis) {
	if (extent[axis] > 0.0)
	    quantizeScale[axis] =
		static_cast<fastf_t>(USHRT_MAX) / extent[axis];
    }
    const auto quantize = [&minimum, &extent, &quantizeScale](
	    fastf_t value, int axis) -> unsigned short {
	if (!(extent[axis] > 0.0))
	    return 0;
	if (value <= minimum[axis])
	    return 0;
	if (value >= minimum[axis] + extent[axis])
	    return USHRT_MAX;
	return static_cast<unsigned short>(
	    floor((value - minimum[axis]) * quantizeScale[axis]));
    };
	std::atomic_bool cancelled(false);
	std::atomic<uint64_t> classifiedFaceCount(0);
    const auto classifyRange = [this, &quantize, &minimum,
	    &extent, &cancelled, &classifiedFaceCount, progressTotal,
	    buildSpatialCells](
	    size_t begin, size_t end) {
	BObolPopSourceReader reader(*this);
	size_t progressCursor = begin;
	for (size_t faceIndex = begin; faceIndex < end; ++faceIndex) {
	    if (((faceIndex - begin) &
		    BOBOL_MESH_LOD_CANCELLATION_POLL_MASK) == 0) {
		if (faceIndex > progressCursor) {
		    const uint64_t completed = classifiedFaceCount.fetch_add(
			static_cast<uint64_t>(faceIndex - progressCursor),
			std::memory_order_relaxed) +
			static_cast<uint64_t>(faceIndex - progressCursor);
		    reportProgress(BOBOL_LOD_PRODUCER_STAGE_FACE_CLASSIFICATION,
			completed, progressTotal);
		    progressCursor = faceIndex;
		}
		if (generationCancelled()) {
		    cancelled.store(true, std::memory_order_relaxed);
		    return;
		}
	    }
	BObolPopRec triangle[3];
	double centroid[3] = {0.0, 0.0, 0.0};
	bool badFace = false;
	int face[3] = {};
	if (!reader.face(faceIndex, face))
	    continue;
	if (face[0] == face[1] || face[1] == face[2] ||
	    face[0] == face[2])
	    continue;
	for (size_t cornerIndex = 0; cornerIndex < 3; cornerIndex++) {
	    const int faceVertex = face[cornerIndex];
	    if (faceVertex < 0 || static_cast<size_t>(faceVertex) >= vertexCount) {
		badFace = true;
		break;
	    }
	    point_t point;
	    if (!reader.point(static_cast<size_t>(faceVertex), point)) {
		badFace = true;
		break;
	    }
	    triangle[cornerIndex].x =
		quantize(point[X], X);
	    triangle[cornerIndex].y =
		quantize(point[Y], Y);
	    triangle[cornerIndex].z =
		quantize(point[Z], Z);
	    for (int axis = 0; axis < 3; ++axis)
		centroid[axis] += static_cast<double>(
		    point[axis]);
	}
	if (badFace)
	    continue;

	const int cut = activationCutForTriangle(triangle);
	faceActivationCut[faceIndex] = static_cast<uint8_t>(cut);
	if (buildSpatialCells) {
	    constexpr size_t side = BOBOL_MESH_LOD_CLUSTER_GRID_RESOLUTION;
	    size_t cell[3] = {0, 0, 0};
	    for (int axis = 0; axis < 3; ++axis) {
		centroid[axis] /= 3.0;
		if (extent[axis] > 0.0) {
		    const double scaled = floor(
			(centroid[axis] - minimum[axis]) /
			extent[axis] * side);
		    cell[axis] = scaled <= 0.0 ? 0 :
			static_cast<size_t>(std::min<double>(side - 1,
			    scaled));
		}
	    }
	    const size_t cluster = cell[X] +
		side * (cell[Y] + side * cell[Z]);
	    faceClusterCell[faceIndex] = static_cast<uint16_t>(cluster);
	}
	}
	if (end > progressCursor) {
	    const uint64_t completed = classifiedFaceCount.fetch_add(
		static_cast<uint64_t>(end - progressCursor),
		std::memory_order_relaxed) +
		static_cast<uint64_t>(end - progressCursor);
	    reportProgress(BOBOL_LOD_PRODUCER_STAGE_FACE_CLASSIFICATION,
		completed, progressTotal);
	}
    };

    size_t workerCount = 1;
    if (faceCount >= 1000000) {
	const size_t usefulWorkers =
	    std::max<size_t>(1, (faceCount + 999999) / 1000000);
	workerCount = std::min<size_t>(
	    std::max<size_t>(1, bu_avail_cpus()), usefulWorkers);
    }
    BObolParallelBudgetLease classificationBudget;
    if (workerCount > 1) {
	workerCount = classificationBudget.tryAcquireHelpers(workerCount);
	if (workerCount <= 1) {
	    classificationBudget.release();
	    workerCount = 1;
	}
    }
    if (workerCount <= 1) {
	classifyRange(0, faceCount);
    } else {
	std::vector<std::thread> workers;
	try {
	    workers.reserve(workerCount);
	    const size_t chunk = (faceCount + workerCount - 1) / workerCount;
	    for (size_t workerIndex = 0; workerIndex < workerCount;
		 workerIndex++) {
		const size_t begin = workerIndex * chunk;
		const size_t end = std::min(faceCount, begin + chunk);
		if (begin >= end)
		    break;
		workers.emplace_back(classifyRange, begin, end);
	    }
	} catch (...) {
	    for (std::thread &worker : workers)
		if (worker.joinable())
		    worker.join();
	    classificationBudget.release();
	    return false;
	}
	for (std::thread &worker : workers)
	    worker.join();
    }
    classificationBudget.release();
    if (cancelled.load(std::memory_order_relaxed))
	return false;
    reportProgress(BOBOL_LOD_PRODUCER_STAGE_FACE_CLASSIFICATION,
	static_cast<uint64_t>(faceCount), progressTotal);

    size_t cutFaceCounts[POP_CUT_COUNT_MAX] = {0};
    size_t badFaceCount = 0;
    for (uint8_t cut : faceActivationCut) {
	if (cut >= cutCount)
	    badFaceCount++;
	else
	    cutFaceCounts[cut]++;
    }
    for (uint32_t cut = 0; cut < cutCount; ++cut)
	cutTris[cut].reserve(cutFaceCounts[cut]);


    BObolPopSourceReader mergeReader(*this);
    for (size_t faceIndex = 0; faceIndex < faceCount; ++faceIndex) {
	if ((faceIndex & BOBOL_MESH_LOD_CANCELLATION_POLL_MASK) == 0) {
	    const uint64_t completed = static_cast<uint64_t>(faceCount) >
		UINT64_MAX - static_cast<uint64_t>(faceIndex) ? UINT64_MAX :
		static_cast<uint64_t>(faceCount) +
		    static_cast<uint64_t>(faceIndex);
	    reportProgress(BOBOL_LOD_PRODUCER_STAGE_FACE_CLASSIFICATION,
		completed, progressTotal);
	    if (generationCancelled())
		return false;
	}
	const uint8_t cut = faceActivationCut[faceIndex];
	if (cut >= cutCount)
	    continue;
	int face[3] = {};
	if (!mergeReader.face(faceIndex, face)) {
	    ++badFaceCount;
	    continue;
	}
	cutTris[cut].push_back(static_cast<uint32_t>(faceIndex));
	for (size_t cornerIndex = 0; cornerIndex < 3; cornerIndex++) {
	    const int faceVertex = face[cornerIndex];
	    if (faceVertex < 0 || static_cast<size_t>(faceVertex) >= vertexCount) {
		++badFaceCount;
		faceActivationCut[faceIndex] = UINT8_MAX;
		cutTris[cut].pop_back();
		break;
	    }
	    if (vertexTriMinCut[faceVertex] > cut)
		vertexTriMinCut[faceVertex] = cut;
	}
    }
    if (badFaceCount)
	bu_log("%zu invalid mesh faces skipped during PoP classification\n",
	       badFaceCount);

    for (size_t vertexIndex = 0; vertexIndex < vertexTriMinCut.size();
	 vertexIndex++) {
	if ((vertexIndex & BOBOL_MESH_LOD_CANCELLATION_POLL_MASK) == 0) {
	    uint64_t completed = static_cast<uint64_t>(faceCount) >
		UINT64_MAX / 2 ? UINT64_MAX :
		static_cast<uint64_t>(faceCount) * 2;
	    completed = static_cast<uint64_t>(vertexIndex) >
		UINT64_MAX - completed ? UINT64_MAX :
		completed + static_cast<uint64_t>(vertexIndex);
	    reportProgress(BOBOL_LOD_PRODUCER_STAGE_FACE_CLASSIFICATION,
		completed, progressTotal);
	    if (generationCancelled())
		return false;
	}
	const uint8_t activation = vertexTriMinCut[vertexIndex];
	/* Unreferenced vertices do not participate in any rendered triangle.
	 * Assigning them to the terminal global prefix while spatial chunks omit
	 * them violates the cache population conservation proof and wastes memory
	 * on authored construction debris. */
	if (activation < cutCount)
	    cutTriVerts[activation].push_back(
		static_cast<uint32_t>(vertexIndex));
    }

    for (uint32_t cut = 0; cut < cutCount; ++cut) {
	cutVertexCount[cut] = cutTriVerts[cut].size();
	cutTriangleCount[cut] = cutTris[cut].size();
    }

    triIndexMap.resize(vertexCount);

    uint32_t outputVertexIndex = 0;
    for (const std::vector<uint32_t> &cutVertices : cutTriVerts) {
	for (uint32_t sourceVertexIndex : cutVertices) {
	    if ((outputVertexIndex & BOBOL_MESH_LOD_CANCELLATION_POLL_MASK) == 0 &&
		generationCancelled())
		return false;
	    triIndexMap[sourceVertexIndex] = outputVertexIndex;
	    ++outputVertexIndex;
	}
    }

    int firstPopulatedCut = -1;
    for (size_t cut = 0; cut < cutTris.size(); ++cut) {
	if (!cutTris[cut].empty()) {
	    if (firstPopulatedCut < 0)
		firstPopulatedCut = static_cast<int>(cut);
	}
    }

    /* Face activation and coordinate precision are independent progress axes.
     * A mesh may have every face active at a low cut while its vertices are
     * still snapped to a visibly coarse grid.  The last topology cut is
     * therefore not a valid display terminal.  Persist the cumulative
     * topology through the full 16-bit precision range; cuts with no new
     * faces or vertices are cheap and still re-snap the resident coordinates
     * to a finer grid. */
    minPopCut = firstPopulatedCut >= 0 ? firstPopulatedCut : 0;
    reportProgress(BOBOL_LOD_PRODUCER_STAGE_FACE_CLASSIFICATION,
	progressTotal, progressTotal);
    return true;
}

bool
BObolPopState::buildClusters(void)
{
    constexpr size_t side = BOBOL_MESH_LOD_CLUSTER_GRID_RESOLUTION;
    constexpr size_t clusterCount = BOBOL_MESH_LOD_CLUSTER_COUNT;
    static_assert(side > 1 && side * side * side == clusterCount,
	"invalid fixed PoP cluster grid");

    clusterInfos.clear();
    clusterRanges.clear();
	if ((!vertexArray && !hasSerializedSource) || !faceCount ||
	faceCount > UINT32_MAX / 3 || cutTris.size() != cutCount)
	return false;

    if (faceClusterCell.size() != faceCount)
	return false;

    struct ClusterBuild {
	uint32_t id = 0;
	double minimum[3] = {
	    std::numeric_limits<double>::infinity(),
	    std::numeric_limits<double>::infinity(),
	    std::numeric_limits<double>::infinity()
	};
	double maximum[3] = {
	    -std::numeric_limits<double>::infinity(),
	    -std::numeric_limits<double>::infinity(),
	    -std::numeric_limits<double>::infinity()
	};
	std::vector<BObolMeshLodClusterRange> ranges;
    };
    std::array<int, clusterCount> activeIndex;
    activeIndex.fill(-1);
    std::vector<ClusterBuild> active;
    active.reserve(std::min(faceCount, clusterCount));
    const auto clusterBuild = [&activeIndex, &active](
	    size_t cluster) -> ClusterBuild & {
	int &index = activeIndex[cluster];
	if (index < 0) {
	    index = static_cast<int>(active.size());
	    active.emplace_back();
	    active.back().id = static_cast<uint32_t>(cluster);
	}
	return active[static_cast<size_t>(index)];
    };

    BObolPopSourceReader reader(*this);
    uint64_t cumulativeFaces = 0;
    for (uint32_t cut = 0; cut < cutCount; ++cut) {
	std::vector<uint32_t> &sourceFaces = cutTris[cut];
	std::array<size_t, clusterCount> counts = {};
	for (uint32_t sourceFace : sourceFaces) {
	    if (sourceFace >= faceCount)
		return false;
	    const size_t cluster = faceClusterCell[sourceFace];
	    if (cluster >= clusterCount)
		return false;
	    ++counts[cluster];
	    ClusterBuild &build = clusterBuild(cluster);
	    int face[3] = {};
	    if (!reader.face(sourceFace, face))
		return false;
	    for (size_t corner = 0; corner < 3; ++corner) {
		const int vertex = face[corner];
		if (vertex < 0 || static_cast<size_t>(vertex) >= vertexCount)
		    return false;
		point_t point;
		if (!reader.point(static_cast<size_t>(vertex), point))
		    return false;
		for (int axis = 0; axis < 3; ++axis) {
		    const double value = point[axis];
		    build.minimum[axis] =
			std::min(build.minimum[axis], value);
		    build.maximum[axis] =
			std::max(build.maximum[axis], value);
		}
	    }
	}

	std::array<size_t, clusterCount> offsets = {};
	size_t next = 0;
	for (size_t cluster = 0; cluster < clusterCount; ++cluster) {
	    offsets[cluster] = next;
	    if (counts[cluster]) {
		const uint64_t first = (cumulativeFaces + next) * 3;
		const uint64_t count = counts[cluster] * 3;
		if (first > UINT32_MAX || count > UINT32_MAX ||
		    first + count > UINT32_MAX)
		    return false;
		clusterBuild(cluster).ranges.push_back({
		    static_cast<uint32_t>(first),
		    static_cast<uint32_t>(count),
		    static_cast<uint8_t>(cut)
		});
	    }
	    next += counts[cluster];
	}
	if (next != sourceFaces.size())
	    return false;

	/* Counting-sort by cell within this activation cut.  Cut order, point
	 * activation order, and every cumulative prefix remain unchanged. */
	std::vector<uint32_t> ordered(sourceFaces.size());
	std::array<size_t, clusterCount> cursor = offsets;
	for (uint32_t sourceFace : sourceFaces) {
	    const size_t cluster = faceClusterCell[sourceFace];
	    ordered[cursor[cluster]++] = sourceFace;
	}
	sourceFaces.swap(ordered);
	cumulativeFaces += sourceFaces.size();
    }

    std::sort(active.begin(), active.end(),
	[](const ClusterBuild &a, const ClusterBuild &b) {
	    return a.id < b.id;
	});
    size_t totalRangeCount = 0;
    for (const ClusterBuild &build : active)
	totalRangeCount += build.ranges.size();
    if (!totalRangeCount || totalRangeCount > clusterCount * cutCount)
	return false;
    clusterRanges.reserve(totalRangeCount);
    clusterInfos.resize(active.size());
    for (size_t cluster = 0; cluster < active.size(); ++cluster) {
	const ClusterBuild &build = active[cluster];
	BObolMeshLodClusterInfo &info = clusterInfos[cluster];
	info.cluster_id = build.id;
	const size_t firstRange = clusterRanges.size();
	clusterRanges.insert(clusterRanges.end(),
	    build.ranges.begin(), build.ranges.end());
	info.range_count = static_cast<uint32_t>(
	    clusterRanges.size() - firstRange);
	if (!info.range_count || !std::isfinite(build.minimum[X]) ||
	    !std::isfinite(build.maximum[X]))
	    return false;
	VSET(info.bmin, build.minimum[X], build.minimum[Y], build.minimum[Z]);
	VSET(info.bmax, build.maximum[X], build.maximum[Y], build.maximum[Z]);
    }
    /* Assign borrowed pointers only after the flat vector has reached its
	 * final capacity. */
    size_t rangeOffset = 0;
    for (BObolMeshLodClusterInfo &info : clusterInfos) {
	if (info.range_count) {
	    info.ranges = clusterRanges.data() + rangeOffset;
	    rangeOffset += info.range_count;
	}
    }
    return rangeOffset == clusterRanges.size();
}

bool
BObolPopState::buildChunks(void)
{
    constexpr size_t cellCount = BOBOL_MESH_LOD_CLUSTER_COUNT;
    constexpr size_t faceTarget = BOBOL_MESH_LOD_CHUNK_FACE_TARGET;

    chunkFaces.clear();
    chunkInfos.clear();
	if ((!vertexArray && !hasSerializedSource) || !faceCount ||
	!faceTarget ||
	faceActivationCut.size() != faceCount || cutCount == 0)
	return false;

    size_t validFaces = 0;
    for (size_t face = 0; face < faceCount; ++face) {
	if (faceActivationCut[face] < cutCount)
	    ++validFaces;
    }
    if (!validFaces)
	return false;

    std::vector<uint32_t> orderedFaces;
    orderedFaces.reserve(validFaces);
    if (validFaces <= faceTarget) {
	/* A one-page leaf needs no 512-way staging structure. */
	for (size_t face = 0; face < faceCount; ++face)
	    if (faceActivationCut[face] < cutCount)
		orderedFaces.push_back(static_cast<uint32_t>(face));
    } else {
	if (faceClusterCell.size() != faceCount)
	    return false;
	std::array<size_t, cellCount> counts = {};
	for (size_t face = 0; face < faceCount; ++face) {
	    if (faceActivationCut[face] >= cutCount)
		continue;
	    const size_t cell = faceClusterCell[face];
	    if (cell >= cellCount)
		return false;
	    ++counts[cell];
	}
	std::array<size_t, cellCount + 1> offsets = {};
	for (size_t cell = 0; cell < cellCount; ++cell)
	    offsets[cell + 1] = offsets[cell] + counts[cell];
	if (offsets.back() != validFaces)
	    return false;
	orderedFaces.resize(validFaces);
	std::array<size_t, cellCount> cursor = {};
	std::copy(offsets.begin(), offsets.begin() + cellCount,
	    cursor.begin());
	for (size_t face = 0; face < faceCount; ++face) {
	    if (faceActivationCut[face] >= cutCount)
		continue;
	    const size_t cell = faceClusterCell[face];
	    orderedFaces[cursor[cell]++] = static_cast<uint32_t>(face);
	}
    }

    /* Preserve spatial cell order while packing bounded pages.  Page size is
     * the hard preparation/IO bound; occupied cells need no heap object of
     * their own. */
    for (size_t offset = 0; offset < orderedFaces.size();) {
	const size_t take = std::min(faceTarget,
	    orderedFaces.size() - offset);
	chunkFaces.emplace_back(orderedFaces.begin() + offset,
	    orderedFaces.begin() + offset + take);
	offset += take;
    }
    if (chunkFaces.empty() || chunkFaces.size() > UINT32_MAX)
	return false;

    chunkInfos.resize(chunkFaces.size());
    BObolPopSourceReader reader(*this);
    for (size_t chunkIndex = 0; chunkIndex < chunkFaces.size();
	 chunkIndex++) {
	BObolMeshLodChunkInfo &info = chunkInfos[chunkIndex];
	memset(&info, 0, sizeof(info));
	info.chunk_id = static_cast<uint32_t>(chunkIndex);
	info.min_cut = maxPopCut;
	info.max_cut = maxPopCut;
	double chunkMin[3] = {
	    std::numeric_limits<double>::infinity(),
	    std::numeric_limits<double>::infinity(),
	    std::numeric_limits<double>::infinity()
	};
	double chunkMax[3] = {
	    -std::numeric_limits<double>::infinity(),
	    -std::numeric_limits<double>::infinity(),
	    -std::numeric_limits<double>::infinity()
	};
	for (uint32_t sourceFace : chunkFaces[chunkIndex]) {
	    if (sourceFace >= faceCount ||
		faceActivationCut[sourceFace] >= cutCount)
		return false;
	    info.min_cut = std::min(info.min_cut,
		static_cast<int>(faceActivationCut[sourceFace]));
	    int face[3] = {};
	    if (!reader.face(sourceFace, face))
		return false;
	    for (size_t corner = 0; corner < 3; ++corner) {
		const int vertex = face[corner];
		if (vertex < 0 || static_cast<size_t>(vertex) >= vertexCount)
		    return false;
		point_t point;
		if (!reader.point(static_cast<size_t>(vertex), point))
		    return false;
		for (int axis = 0; axis < 3; ++axis) {
		    const double value = point[axis];
		    chunkMin[axis] = std::min(chunkMin[axis], value);
		    chunkMax[axis] = std::max(chunkMax[axis], value);
		}
	    }
	}
	if (!std::isfinite(chunkMin[X]) || !std::isfinite(chunkMax[X]))
	    return false;
	VSET(info.bmin, chunkMin[X], chunkMin[Y], chunkMin[Z]);
	VSET(info.bmax, chunkMax[X], chunkMax[Y], chunkMax[Z]);
    }
    return true;
}

void
BObolPopState::configurePreview(
    const struct BObolMeshLodPreviewRequest *previewRequest,
    BObolMeshLodPreviewCallback preview, void *previewData)
{
    if (previewConfigured)
	return;
    previewConfigured = true;
    previewCallback = preview;
    previewCallbackData = previewData;
    spatialPageCallback = previewRequest ?
	previewRequest->spatial_page_callback : NULL;
    spatialPageCallbackData = previewRequest ?
	previewRequest->spatial_page_data : NULL;
    cancellationCallback = previewRequest ?
	previewRequest->cancellation_callback : NULL;
    cancellationCallbackData = previewRequest ?
	previewRequest->cancellation_data : NULL;
    progressCallback = previewRequest ?
	previewRequest->progress_callback : NULL;
    progressCallbackData = previewRequest ?
	previewRequest->progress_data : NULL;
    spatialLeafRequested = hasSerializedSource && previewRequest &&
	previewRequest->spatial_leaf_producer != 0;
    coveragePreviewRequested = previewCallback && previewRequest &&
	(previewRequest->coverage_preview != 0 || spatialLeafRequested) &&
	(spatialLeafRequested || faceCount > BOBOL_MESH_LOD_CHUNK_FACE_TARGET);

    if (!coveragePreviewRequested || !previewRequest->coverage_bounds_valid)
	return;
    coveragePreviewBoundsKnown = true;
    for (size_t axis = 0; axis < 3; ++axis) {
	coveragePreviewMinimum[axis] = previewRequest->coverage_bmin[axis];
	coveragePreviewMaximum[axis] = previewRequest->coverage_bmax[axis];
	if (!std::isfinite(coveragePreviewMinimum[axis]) ||
	    !std::isfinite(coveragePreviewMaximum[axis]) ||
	    coveragePreviewMaximum[axis] < coveragePreviewMinimum[axis])
	    coveragePreviewBoundsKnown = false;
    }
}

bool
BObolPopState::publishRequestedCoveragePreview(void)
{
    if (!coveragePreviewRequested || coveragePreviewAttempted)
	return true;
    coveragePreviewAttempted = true;
    if (generationCancelled()) {
	generationFailureReason = "generation cancelled";
	return false;
    }
    if (!coveragePreviewBoundsKnown) {
	generationFailureReason = "coverage bounds scan";
	if (!scanSourceBounds())
	    return false;
    }

    coveragePreviewBoundsMismatch = false;
    (void)publishCoveragePreview();
    if (generationCancelled()) {
	generationFailureReason = "generation cancelled";
	return false;
    }
    if (!coveragePreviewBoundsMismatch)
	return true;

    /* Discovery bounds can race a source edit.  Never publish an occupancy
     * certificate against that stale extent: recover once from an
     * independently scanned source bound, then let canonical generation
     * remain authoritative if this optional preview cannot be built. */
    coveragePreviewBoundsKnown = false;
    generationFailureReason = "coverage bounds validation";
    if (!scanSourceBounds())
	return false;
    coveragePreviewBoundsMismatch = false;
    (void)publishCoveragePreview();
    if (generationCancelled()) {
	generationFailureReason = "generation cancelled";
	return false;
    }
    return true;
}

BObolPopState::BObolPopState(
    struct BObolMeshLodContext *ctx,
    const point_t *vertices,
    size_t inputVertexCount,
    const vect_t *normals,
    const int *faces,
    size_t inputFaceCount,
    unsigned long long userKey,
    bool cullBackfaces,
    const struct BObolMeshLodPreviewRequest *previewRequest,
    BObolMeshLodPreviewCallback preview,
    void *previewData)
{
    context = ctx;
    shadedCullBackfaces = cullBackfaces;
    hasNormals = normals != NULL;

    vertexCount = inputVertexCount;
    vertexArray = vertices;
    normalArray = normals;
    faceCount = inputFaceCount;
    faceArray = faces;

    configurePreview(previewRequest, preview, previewData);
    generationFailureReason = "source validation";
    if (!vertexArray || !vertexCount || !faceArray || !faceCount ||
	!publishRequestedCoveragePreview())
	return;

    size_t drawableFaceCount = 0;
    for (size_t faceIndex = 0; faces && faceIndex < inputFaceCount;
	 faceIndex++) {
	const int a = faces[3 * faceIndex];
	const int b = faces[3 * faceIndex + 1];
	const int c = faces[3 * faceIndex + 2];
	if (a != b && b != c && a != c)
	    drawableFaceCount++;
    }
    if (faces && drawableFaceCount != inputFaceCount) {
	normalizedFaceArray.reserve(drawableFaceCount * 3);
	if (normals)
	    normalizedNormalArray.reserve(drawableFaceCount * 9);
	for (size_t faceIndex = 0; faceIndex < inputFaceCount; faceIndex++) {
	    const int a = faces[3 * faceIndex];
	    const int b = faces[3 * faceIndex + 1];
	    const int c = faces[3 * faceIndex + 2];
	    if (a == b || b == c || a == c)
		continue;
	    normalizedFaceArray.push_back(a);
	    normalizedFaceArray.push_back(b);
	    normalizedFaceArray.push_back(c);
	    if (normals) {
		for (size_t corner = 0; corner < 3; corner++)
		    for (size_t axis = 0; axis < 3; axis++)
			normalizedNormalArray.push_back(
			    normals[3 * faceIndex + corner][axis]);
	    }
	}
	faceCount = drawableFaceCount;
	faceArray = normalizedFaceArray.empty() ? NULL :
	    normalizedFaceArray.data();
	if (normals)
	    normalArray = normalizedNormalArray.empty() ? NULL :
		reinterpret_cast<const vect_t *>(
		    normalizedNormalArray.data());
	if (getenv("BOBOL_DRAW_TIMING_VERBOSE"))
	    bu_log("[obol-timing] pop cache: discarded %zu "
		   "topologically degenerate faces\n",
		   inputFaceCount - drawableFaceCount);
    }
    if (!vertexArray || !vertexCount || !faceArray || !faceCount) {
	return;
    }

	initializeGeneration(userKey, previewRequest, preview, previewData);
}

BObolPopState::BObolPopState(
	struct BObolMeshLodContext *ctx,
	const BObolSerializedBotView &serialized,
	struct bu_mapped_file *sourceMap,
    unsigned long long userKey,
    bool cullBackfaces,
    const struct BObolMeshLodPreviewRequest *previewRequest,
    BObolMeshLodPreviewCallback preview,
    void *previewData)
{
	if (!serialized.vertices || !serialized.faces || !serialized.vertexCount ||
	    !serialized.faceCount) {
	    if (sourceMap)
		bu_close_mapped_file(sourceMap);
	return;
	}

    context = ctx;
    shadedCullBackfaces = cullBackfaces;
    vertexCount = serialized.vertexCount;
    faceCount = serialized.faceCount;
    serializedSource = serialized;
    serializedSourceMap = sourceMap;
    serializedFlipWinding = serialized.orientation == RT_BOT_CW;
    hasSerializedSource = true;

    configurePreview(previewRequest, preview, previewData);
    initializeGeneration(userKey, previewRequest, preview, previewData);
}

void
BObolPopState::reportProgress(int stage, uint64_t completed,
	uint64_t total) const
{
    if (!progressCallback)
	return;
    progressCallback(stage, total ? std::min(completed, total) : completed,
	total, progressCallbackData);
}

bool
BObolPopState::scanSourceBounds(void)
{
    if (sourceBoundsScanned)
	return true;
    const uint64_t progressTotal = static_cast<uint64_t>(vertexCount) >
	    UINT64_MAX / 2 ? UINT64_MAX :
	static_cast<uint64_t>(vertexCount) * 2;
    reportProgress(BOBOL_LOD_PRODUCER_STAGE_BOUNDS_ANALYSIS, 0,
	progressTotal);
    bg_pca_accumulator_init(&sourcePcaMoments);
    BObolPopSourceReader reader(*this, BObolPopPointAccess::Sequential);
    for (size_t vertexIndex = 0; vertexIndex < vertexCount; ++vertexIndex) {
	if ((vertexIndex & BOBOL_MESH_LOD_CANCELLATION_POLL_MASK) == 0) {
	    reportProgress(BOBOL_LOD_PRODUCER_STAGE_BOUNDS_ANALYSIS,
		static_cast<uint64_t>(vertexIndex), progressTotal);
	    if (generationCancelled())
		return false;
	}
	point_t point;
	if (!reader.point(vertexIndex, point) ||
	    bg_pca_accumulator_add(&sourcePcaMoments, point) != BRLCAD_OK)
	    return false;
	minx = std::min(minx, point[X]);
	miny = std::min(miny, point[Y]);
	minz = std::min(minz, point[Z]);
	maxx = std::max(maxx, point[X]);
	maxy = std::max(maxy, point[Y]);
	maxz = std::max(maxz, point[Z]);
    }
    if (!std::isfinite(maxx - minx) || !std::isfinite(maxy - miny) ||
	!std::isfinite(maxz - minz))
	return false;
    /* Native generation normally seeds these through bg_trimesh_aabb below,
     * but a stale caller-supplied preview extent can force this scan from the
     * constructor before that canonical path runs.  The independently read
     * source bounds are authoritative for both native and serialized inputs. */
    VSET(bbmin, minx, miny, minz);
    VSET(bbmax, maxx, maxy, maxz);
    sourceBoundsScanned = true;
    reportProgress(BOBOL_LOD_PRODUCER_STAGE_BOUNDS_ANALYSIS,
	static_cast<uint64_t>(vertexCount), progressTotal);
    return true;
}

bool
BObolPopState::buildOrientedBounds(
    const struct bg_pca_accumulator &moments)
{
    orientedBoundsValid = false;
    const uint64_t progressTotal = static_cast<uint64_t>(vertexCount) >
	    UINT64_MAX / 2 ? UINT64_MAX :
	static_cast<uint64_t>(vertexCount) * 2;
    struct bg_pca_frame frame;
    if (bg_pca_accumulator_frame(&frame, &moments) != BRLCAD_OK)
	return false;

    vect_t axes[3];
    VMOVE(axes[0], frame.xaxis);
    VMOVE(axes[1], frame.yaxis);
    VMOVE(axes[2], frame.zaxis);
    vect_t handedness;
    VCROSS(handedness, axes[0], axes[1]);
    if (VDOT(handedness, axes[2]) < 0.0)
	VREVERSE(axes[2], axes[2]);

    fastf_t projectionMinimum[3] = {
	std::numeric_limits<fastf_t>::max(),
	std::numeric_limits<fastf_t>::max(),
	std::numeric_limits<fastf_t>::max()
    };
    fastf_t projectionMaximum[3] = {
	-std::numeric_limits<fastf_t>::max(),
	-std::numeric_limits<fastf_t>::max(),
	-std::numeric_limits<fastf_t>::max()
    };
    BObolPopSourceReader reader(*this, BObolPopPointAccess::Sequential);
    for (size_t vertexIndex = 0; vertexIndex < vertexCount; ++vertexIndex) {
	if ((vertexIndex & BOBOL_MESH_LOD_CANCELLATION_POLL_MASK) == 0) {
	    const uint64_t completed = static_cast<uint64_t>(vertexCount) >
		UINT64_MAX - static_cast<uint64_t>(vertexIndex) ? UINT64_MAX :
		static_cast<uint64_t>(vertexCount) +
		    static_cast<uint64_t>(vertexIndex);
	    reportProgress(BOBOL_LOD_PRODUCER_STAGE_BOUNDS_ANALYSIS,
		completed, progressTotal);
	    if (generationCancelled())
		return false;
	}
	point_t point;
	if (!reader.point(vertexIndex, point))
	    return false;
	vect_t delta;
	VSUB2(delta, point, frame.center);
	for (size_t axis = 0; axis < 3; ++axis) {
	    const fastf_t projection = VDOT(delta, axes[axis]);
	    projectionMinimum[axis] = std::min(
		projectionMinimum[axis], projection);
	    projectionMaximum[axis] = std::max(
		projectionMaximum[axis], projection);
	}
    }
    reportProgress(BOBOL_LOD_PRODUCER_STAGE_BOUNDS_ANALYSIS,
	progressTotal, progressTotal);

    fastf_t orientedExtent[3] = {};
    const fastf_t axisAlignedExtent[3] = {
	maxx - minx, maxy - miny, maxz - minz
    };
    point_t center;
    VMOVE(center, frame.center);
    for (size_t axis = 0; axis < 3; ++axis) {
	if (!std::isfinite(projectionMinimum[axis]) ||
	    !std::isfinite(projectionMaximum[axis]) ||
	    projectionMinimum[axis] > projectionMaximum[axis])
	    return false;
	orientedExtent[axis] =
	    projectionMaximum[axis] - projectionMinimum[axis];
	const fastf_t offset =
	    (projectionMinimum[axis] + projectionMaximum[axis]) * 0.5;
	point_t shiftedCenter;
	VJOIN1(shiftedCenter, center, offset, axes[axis]);
	VMOVE(center, shiftedCenter);
    }

    const auto visualMeasure = [](const fastf_t extent[3]) {
	const double x = std::max<fastf_t>(0.0, extent[X]);
	const double y = std::max<fastf_t>(0.0, extent[Y]);
	const double z = std::max<fastf_t>(0.0, extent[Z]);
	const double area = x * y + x * z + y * z;
	return area > SMALL_FASTF ? area : x + y + z;
    };
    const double aabbMeasure = visualMeasure(axisAlignedExtent);
    const double obbMeasure = visualMeasure(orientedExtent);
    if (!(aabbMeasure > 0.0) ||
	obbMeasure > aabbMeasure *
	    (1.0 -
	     BOBOL_MESH_LOD_ORIENTED_BOUNDS_MINIMUM_RELATIVE_IMPROVEMENT))
	return false;

    vect_t halfAxis[3];
    for (size_t axis = 0; axis < 3; ++axis)
	VSCALE(halfAxis[axis], axes[axis], orientedExtent[axis] * 0.5);
    for (size_t corner = 0; corner < 8; ++corner) {
	VMOVE(orientedBounds[corner], center);
	for (size_t axis = 0; axis < 3; ++axis) {
	    if (corner & (1u << axis))
		VADD2(orientedBounds[corner], orientedBounds[corner],
		    halfAxis[axis]);
	    else
		VSUB2(orientedBounds[corner], orientedBounds[corner],
		    halfAxis[axis]);
	}
	if (!std::isfinite(orientedBounds[corner][X]) ||
	    !std::isfinite(orientedBounds[corner][Y]) ||
	    !std::isfinite(orientedBounds[corner][Z]))
	    return false;
    }
    point_t quantizationMinimum;
    point_t quantizationMaximum;
    VSET(quantizationMinimum, minx, miny, minz);
    VSET(quantizationMaximum, maxx, maxy, maxz);
    return bobol_mesh_lod_oriented_bounds_valid_for_domain(
	quantizationMinimum, quantizationMaximum, orientedBounds);
}

bool
BObolPopState::generationCancelled(void) const
{
    return cancellationCallback && cancellationCallback(cancellationCallbackData);
}

bool
BObolPopState::publishCoveragePreview(void)
{
    if (!previewCallback ||
	(!sourceBoundsScanned && !coveragePreviewBoundsKnown) || !vertexCount)
	return false;
    const int64_t started = bu_gettime();
    static constexpr size_t cellAxis = BOBOL_MESH_LOD_COVERAGE_PREVIEW_CELL_AXIS;
    constexpr size_t cellCount = BOBOL_MESH_LOD_COVERAGE_PREVIEW_CELL_COUNT;
    constexpr size_t pointsPerCell =
	BOBOL_MESH_LOD_COVERAGE_PREVIEW_POINTS_PER_CELL;
    constexpr size_t outputValuesPerCell = pointsPerCell * 3u;
    constexpr size_t outputSampleValueCount =
	cellCount * outputValuesPerCell;
    static_assert(cellCount == cellAxis * cellAxis * cellAxis,
	"coverage preview grid must be cubic");
    const fastf_t *previewMinimum = sourceBoundsScanned ?
	bbmin : coveragePreviewMinimum;
    const fastf_t *previewMaximum = sourceBoundsScanned ?
	bbmax : coveragePreviewMaximum;
    const fastf_t extent[3] = {
	previewMaximum[X] - previewMinimum[X],
	previewMaximum[Y] - previewMinimum[Y],
	previewMaximum[Z] - previewMinimum[Z]
    };
    static constexpr fastf_t boundRelativeTolerance = 1.0e-5;
    struct CoverageWorkerSamples {
	std::array<uint8_t, cellCount> population = {};
	std::vector<fastf_t> points;
	bool sourceValid = true;
	bool boundsMismatch = false;
    };
    size_t workerCount = 1;
    if (vertexCount >= BOBOL_MESH_LOD_COVERAGE_PREVIEW_PARALLEL_VERTEX_THRESHOLD) {
	workerCount = std::min<size_t>(
	    BOBOL_MESH_LOD_COVERAGE_PREVIEW_MAX_WORKERS,
	    std::max<size_t>(1, bu_avail_cpus()));
    }
    BObolParallelBudgetLease coverageBudget;
    if (workerCount > 1) {
	workerCount = coverageBudget.tryAcquireHelpers(workerCount);
	if (workerCount <= 1) {
	    coverageBudget.release();
	    workerCount = 1;
	}
    }
    /* Retain at most pointsPerCell representatives after merging all source
     * ranges.  Giving every helper that complete allowance multiplied the
     * nominal 3 MiB scratch buffer by the worker count even though the excess
     * samples were immediately discarded.  A ceiling share preserves the
     * same merged cap while bounding the parallel scratch footprint. */
    const size_t samplesPerWorkerCell =
	(pointsPerCell + workerCount - 1u) / workerCount;
    const size_t valuesPerCell = samplesPerWorkerCell * 3u;
    if (cellCount > std::numeric_limits<size_t>::max() / valuesPerCell)
	return false;
    const size_t sampleValueCount = cellCount * valuesPerCell;
    std::vector<CoverageWorkerSamples> workers;
    reportProgress(BOBOL_LOD_PRODUCER_STAGE_COVERAGE_PREVIEW, 0,
	static_cast<uint64_t>(vertexCount));
    try {
	workers.resize(workerCount);
	for (CoverageWorkerSamples &worker : workers)
	    worker.points.resize(sampleValueCount);
    } catch (const std::bad_alloc &) {
	return false;
    }

    std::atomic<uint64_t> sampledVertexCount(0);
    const auto sampleRange = [this, previewMinimum, previewMaximum,
	&extent, &workers, &sampledVertexCount, valuesPerCell,
	samplesPerWorkerCell](size_t workerIndex, size_t begin, size_t end) {
	CoverageWorkerSamples &worker = workers[workerIndex];
	BObolPopSourceReader reader(*this, BObolPopPointAccess::Sequential);
	size_t progressCursor = begin;
	for (size_t vertexIndex = begin; vertexIndex < end; ++vertexIndex) {
	    if (((vertexIndex - begin) &
		    BOBOL_MESH_LOD_CANCELLATION_POLL_MASK) == 0) {
		if (vertexIndex > progressCursor) {
		    const uint64_t completed = sampledVertexCount.fetch_add(
			static_cast<uint64_t>(vertexIndex - progressCursor),
			std::memory_order_relaxed) +
			static_cast<uint64_t>(vertexIndex - progressCursor);
		    reportProgress(BOBOL_LOD_PRODUCER_STAGE_COVERAGE_PREVIEW,
			completed, static_cast<uint64_t>(vertexCount));
		    progressCursor = vertexIndex;
		}
		if (generationCancelled()) {
		    worker.sourceValid = false;
		    return;
		}
	    }
	    point_t point;
	    if (!reader.point(vertexIndex, point)) {
		worker.sourceValid = false;
		return;
	    }
	    for (size_t axis = 0; axis < 3; ++axis) {
		const fastf_t tolerance = SMALL_FASTF +
		    std::fabs(extent[axis]) * boundRelativeTolerance;
		if (point[axis] < previewMinimum[axis] - tolerance ||
		    point[axis] > previewMaximum[axis] + tolerance) {
		    worker.boundsMismatch = true;
		    return;
		}
	    }
	    uint32_t coordinate[3] = {};
	    for (size_t axis = 0; axis < 3; ++axis) {
		if (extent[axis] <= SMALL_FASTF)
		    continue;
		const fastf_t normalized =
		    (point[axis] - previewMinimum[axis]) / extent[axis];
		const fastf_t scaled = normalized * static_cast<fastf_t>(cellAxis);
		coordinate[axis] = static_cast<uint32_t>(std::max<fastf_t>(0.0,
		    std::min<fastf_t>(static_cast<fastf_t>(cellAxis - 1), scaled)));
	    }
	    const size_t cell = coordinate[X] + cellAxis *
		(coordinate[Y] + cellAxis * coordinate[Z]);
	    if (cell >= worker.population.size() ||
		worker.population[cell] >= samplesPerWorkerCell)
		continue;
	    fastf_t *destination = worker.points.data() +
		cell * valuesPerCell + worker.population[cell] * 3u;
	    VMOVE(destination, point);
	    ++worker.population[cell];
	}
	if (end > progressCursor) {
	    const uint64_t completed = sampledVertexCount.fetch_add(
		static_cast<uint64_t>(end - progressCursor),
		std::memory_order_relaxed) +
		static_cast<uint64_t>(end - progressCursor);
	    reportProgress(BOBOL_LOD_PRODUCER_STAGE_COVERAGE_PREVIEW,
		completed, static_cast<uint64_t>(vertexCount));
	}
    };
    if (workerCount == 1) {
	sampleRange(0, 0, vertexCount);
    } else {
	std::vector<std::thread> sampleWorkers;
	try {
	    sampleWorkers.reserve(workerCount);
	    const size_t chunk = (vertexCount + workerCount - 1) / workerCount;
	    for (size_t worker = 0; worker < workerCount; ++worker) {
		const size_t begin = worker * chunk;
		const size_t end = std::min(vertexCount, begin + chunk);
		sampleWorkers.emplace_back(sampleRange, worker, begin, end);
	    }
	} catch (...) {
	    for (std::thread &worker : sampleWorkers)
		if (worker.joinable())
		    worker.join();
	    coverageBudget.release();
	    return false;
	}
	for (std::thread &worker : sampleWorkers)
	    worker.join();
    }
    coverageBudget.release();

    std::vector<fastf_t> points;
    try {
	points.reserve(outputSampleValueCount);
    } catch (const std::bad_alloc &) {
	return false;
    }
    for (const CoverageWorkerSamples &worker : workers) {
	if (!worker.sourceValid)
	    return false;
	if (worker.boundsMismatch) {
	    coveragePreviewBoundsMismatch = coveragePreviewBoundsKnown;
	    return false;
	}
    }
    reportProgress(BOBOL_LOD_PRODUCER_STAGE_COVERAGE_PREVIEW,
	static_cast<uint64_t>(vertexCount), static_cast<uint64_t>(vertexCount));
    /* The certificate is spatial occupancy.  Merge cell-local samples in
     * source-range order; their order within an occupied cell is irrelevant. */
    for (size_t cell = 0; cell < cellCount; ++cell) {
	size_t retained = 0;
	for (const CoverageWorkerSamples &worker : workers) {
	    const size_t available = worker.population[cell];
	    const size_t count = std::min(pointsPerCell - retained, available);
	    const fastf_t *source = worker.points.data() + cell * valuesPerCell;
	    points.insert(points.end(), source, source + count * 3u);
	    retained += count;
	    if (retained == pointsPerCell)
		break;
	}
    }
    if (points.empty())
	return false;

    struct BObolMeshLodData data = {};
    data.points = reinterpret_cast<const point_t *>(points.data());
    data.point_count = points.size() / 3;
    data.points_orig = data.points;
    data.point_orig_count = data.point_count;
    VMOVE(data.bmin, previewMinimum);
    VMOVE(data.bmax, previewMaximum);
    struct BObolMeshLodHierarchyInfo hierarchy =
	BOBOL_MESH_LOD_HIERARCHY_INFO_INIT;
    hierarchy.min_cut = 0;
    hierarchy.max_cut = 0;
    hierarchy.resident_cut = 0;
    hierarchy.cut_count = 1;
    VMOVE(hierarchy.quantization_min, previewMinimum);
    VMOVE(hierarchy.quantization_max, previewMaximum);
    hierarchy.cuts[0].point_count = data.point_count;
    hierarchy.cuts[0].resident_bytes =
	data.point_count * sizeof(point_t);
    const unsigned long long previewKey =
	static_cast<unsigned long long>(reinterpret_cast<uintptr_t>(this));
    previewCallback(BOBOL_MESH_LOD_PREVIEW_COVERAGE_POINTS, previewKey,
	&data, &hierarchy, previewCallbackData);
    if (getenv("BOBOL_DRAW_TIMING"))
	bu_log("[obol-timing] coverage preview: %8.1f ms "
	       "(points=%zu workers=%zu)\n",
	       (bu_gettime() - started) / 1000.0, data.point_count,
	       workerCount);
    return true;
}

void
BObolPopState::initializeGeneration(
	unsigned long long userKey,
	const struct BObolMeshLodPreviewRequest *previewRequest,
	BObolMeshLodPreviewCallback preview, void *previewData)
{
    configurePreview(previewRequest, preview, previewData);
    generationFailureReason = "source validation";
    if (generationCancelled()) {
	generationFailureReason = "generation cancelled";
	return;
    }
    if ((!vertexArray && !hasSerializedSource) || !vertexCount ||
	(!faceArray && !hasSerializedSource) || !faceCount) {
	return;
    }
    /* A source-order face prefix has no whole-object meaning.  Before content
     * hashing and PoP classification, publish a bounded spatially stratified
     * point representation when the caller explicitly requests it.  Native
     * sources normally completed this in their constructor before repeated-
     * index normalization; serialized sources arrive here directly. */
    if (!publishRequestedCoveragePreview())
	return;

    if (!userKey) {
	generationFailureReason = "source hashing";
	uint64_t hashTotal = static_cast<uint64_t>(vertexCount) >
		UINT64_MAX - static_cast<uint64_t>(faceCount) ? UINT64_MAX :
	    static_cast<uint64_t>(vertexCount) +
		static_cast<uint64_t>(faceCount);
	if (normalArray)
	    hashTotal = hashTotal > UINT64_MAX -
		    static_cast<uint64_t>(faceCount) ? UINT64_MAX :
		hashTotal + static_cast<uint64_t>(faceCount);
	reportProgress(BOBOL_LOD_PRODUCER_STAGE_SOURCE_HASHING, 0,
	    hashTotal);
	struct bu_data_hash_state *state = bu_data_hash_create();
	static const char prefixSemantics[] = "BObol-chunked-PoP-format-24";
	static const char spatialSemantics[] =
	    "BObol-spatial-leaf-producer-v3";
	bu_data_hash_update(state, prefixSemantics, sizeof(prefixSemantics));
	if (spatialLeafRequested)
	    bu_data_hash_update(state, spatialSemantics, sizeof(spatialSemantics));
	if (vertexArray && faceArray) {
	    /* Keep the digest byte-identical while exposing progress and bounded
	     * cancellation latency.  One monolithic update made a large native BoT
	     * look stuck at zero percent even though the producer was consuming CPU
	     * normally. */
	    const auto hashRecords = [this, state, hashTotal](const void *records,
		    size_t count, size_t stride, uint64_t completedBase) {
		const unsigned char *bytes = static_cast<const unsigned char *>(
		    records);
		const size_t recordsPerUpdate =
		    BOBOL_MESH_LOD_CANCELLATION_POLL_MASK + 1u;
		for (size_t first = 0; first < count;) {
		    reportProgress(BOBOL_LOD_PRODUCER_STAGE_SOURCE_HASHING,
			completedBase + static_cast<uint64_t>(first), hashTotal);
		    if (generationCancelled())
			return false;
		    const size_t amount = std::min(recordsPerUpdate,
			count - first);
		    bu_data_hash_update(state, bytes + first * stride,
			amount * stride);
		    first += amount;
		}
		return true;
	    };
	    if (!hashRecords(vertexArray, vertexCount, sizeof(point_t), 0) ||
		!hashRecords(faceArray, faceCount, 3 * sizeof(int),
		    static_cast<uint64_t>(vertexCount))) {
		bu_data_hash_destroy(state);
		generationFailureReason = "generation cancelled";
		return;
	    }
	} else {
	    BObolPopSourceReader reader(*this,
		BObolPopPointAccess::Sequential);
	    for (size_t index = 0; index < vertexCount; ++index) {
		if ((index & BOBOL_MESH_LOD_CANCELLATION_POLL_MASK) == 0) {
		    reportProgress(BOBOL_LOD_PRODUCER_STAGE_SOURCE_HASHING,
			static_cast<uint64_t>(index), hashTotal);
		    if (generationCancelled()) {
			bu_data_hash_destroy(state);
			generationFailureReason = "generation cancelled";
			return;
		    }
		}
		point_t point;
		if (!reader.point(index, point)) {
		    bu_data_hash_destroy(state);
		    return;
		}
		bu_data_hash_update(state, point, sizeof(point));
	    }
	    for (size_t index = 0; index < faceCount; ++index) {
		if ((index & BOBOL_MESH_LOD_CANCELLATION_POLL_MASK) == 0) {
		    const uint64_t completed = static_cast<uint64_t>(vertexCount) >
			UINT64_MAX - static_cast<uint64_t>(index) ? UINT64_MAX :
			static_cast<uint64_t>(vertexCount) +
			    static_cast<uint64_t>(index);
		    reportProgress(BOBOL_LOD_PRODUCER_STAGE_SOURCE_HASHING,
			completed, hashTotal);
		    if (generationCancelled()) {
			bu_data_hash_destroy(state);
			generationFailureReason = "generation cancelled";
			return;
		    }
		}
		int face[3] = {};
		if (!reader.face(index, face)) {
		    bu_data_hash_destroy(state);
		    return;
		}
		/* Match the native constructor's legacy sanitization without a
		 * replacement index array or a separate source validation pass. */
		if (face[0] == face[1] || face[1] == face[2] ||
		    face[0] == face[2])
		    continue;
		bu_data_hash_update(state, face, sizeof(face));
	    }
	}
	const unsigned char normalFlag = normalArray ? 1u : 0u;
	bu_data_hash_update(state, &normalFlag, sizeof(normalFlag));
	if (normalArray) {
	    const size_t recordsPerUpdate =
		BOBOL_MESH_LOD_CANCELLATION_POLL_MASK + 1u;
	    const unsigned char *normalBytes =
		static_cast<const unsigned char *>(
		    static_cast<const void *>(normalArray));
	    const uint64_t completedBase =
		static_cast<uint64_t>(vertexCount) > UINT64_MAX -
			static_cast<uint64_t>(faceCount) ? UINT64_MAX :
		    static_cast<uint64_t>(vertexCount) +
			static_cast<uint64_t>(faceCount);
	    for (size_t first = 0; first < faceCount;) {
		reportProgress(BOBOL_LOD_PRODUCER_STAGE_SOURCE_HASHING,
		    completedBase > UINT64_MAX - static_cast<uint64_t>(first) ?
			UINT64_MAX : completedBase + static_cast<uint64_t>(first),
		    hashTotal);
		if (generationCancelled()) {
		    bu_data_hash_destroy(state);
		    generationFailureReason = "generation cancelled";
		    return;
		}
		const size_t amount = std::min(recordsPerUpdate,
		    faceCount - first);
		bu_data_hash_update(state,
		    normalBytes + first * 3 * sizeof(vect_t),
		    amount * 3 * sizeof(vect_t));
		first += amount;
	    }
	}
	const unsigned char cullFlag = shadedCullBackfaces ? 1u : 0u;
	bu_data_hash_update(state, &cullFlag, sizeof(cullFlag));
	hash = bu_data_hash_val(state);
	bu_data_hash_destroy(state);
	reportProgress(BOBOL_LOD_PRODUCER_STAGE_SOURCE_HASHING,
	    hashTotal, hashTotal);
    } else {
	hash = userKey;
    }
    initializeCacheKeyPrefix();

    /* A content-identical hierarchy may already have been generated for a
     * different database name.  A marker proves only that some record is
     * present; it is not a usable hierarchy state.  Validate the complete
     * immutable header before reusing it so generate-and-open can materialize
     * its first prefix without reclassifying the mesh or publishing an
     * uninitialized shell. */
    reportProgress(BOBOL_LOD_PRODUCER_STAGE_CACHE_LOOKUP, 0, 1);
    void *cacheData = NULL;
    const size_t cacheSize = cacheGet(&cacheData, CACHE_POP_MAX_CUT);
    const bool cachedMarkerPresent = cacheSize && cacheData;
    cacheDone();
    reportProgress(BOBOL_LOD_PRODUCER_STAGE_CACHE_LOOKUP, 1, 1);
    if (cachedMarkerPresent && loadCachedHeader())
	return;

    /* A partial same-key cache must not leak metadata into the new producer
     * run.  Complete generation below rewrites the immutable records. */
    isValid = false;
    currCut = -1;
    minPopCut = 0;
    maxPopCut = 0;
    cutCount = 0;
    memset(cutVertexCount, 0, sizeof(cutVertexCount));
    memset(cutTriangleCount, 0, sizeof(cutTriangleCount));
    const int64_t buildStarted = bu_gettime();
    if (vertexArray && faceArray) {
	bg_trimesh_aabb(&bbmin, &bbmax, const_cast<int *>(faceArray), faceCount,
		    vertexArray, vertexCount);
    }

    generationFailureReason = "bounds and oriented-proxy scan";
    const uint64_t boundsTotal = static_cast<uint64_t>(vertexCount) >
	    UINT64_MAX / 2 ? UINT64_MAX :
	static_cast<uint64_t>(vertexCount) * 2;
    reportProgress(BOBOL_LOD_PRODUCER_STAGE_BOUNDS_ANALYSIS, 0,
	boundsTotal);
    if (!scanSourceBounds())
	return;
    reportProgress(BOBOL_LOD_PRODUCER_STAGE_BOUNDS_ANALYSIS,
	static_cast<uint64_t>(vertexCount), boundsTotal);
    orientedBoundsValid = buildOrientedBounds(sourcePcaMoments);
    reportProgress(BOBOL_LOD_PRODUCER_STAGE_BOUNDS_ANALYSIS,
	boundsTotal, boundsTotal);
    if (generationCancelled()) {
	generationFailureReason = "generation cancelled";
	return;
    }

    const int64_t classifyStarted = bu_gettime();
    generationFailureReason = "PoP classification";
    buildCutSchedule();
    currCut = maxPopCut;
    /* The spatial producer is staged behind an explicit diagnostic switch
     * until its constrained partial-publication path can replace the current
     * useful live-prefix fallback.  Keeping the switch here lets the same
     * serialized source exercise the bounded classifier without changing the
     * production cache contract prematurely. */
    if (spatialLeafRequested) {
	generationFailureReason = "spatial PoP classification";
	isValid = cache();
	generationFailureReason = isValid ? NULL : generationFailureReason;
	return;
    }
    if (!triProcess()) {
	generationFailureReason = generationCancelled() ?
	    "generation cancelled" : generationFailureReason;
	return;
    }
    if (getenv("BOBOL_DRAW_TIMING"))
	bu_log("[obol-timing] pop classify: %8.1f ms (faces=%zu points=%zu)\n",
	       (bu_gettime() - classifyStarted) / 1000.0,
	       faceCount, vertexCount);
    /* The global activation order is complete at this point.  Large-mesh
     * spatial partitioning and persistence may still take many seconds, but
     * neither can improve an already classified global prefix.  Publish the
     * cut the view actually requested, subject to a strict transient byte
     * ceiling.  Always publishing minPopCut made Lucy's cold preview only 44
     * faces even though its recognizable cut-19 prefix took under 100 ms to
     * materialize. */
    int initialLiveCut = minPopCut;
    if (faceCount > BOBOL_MESH_LOD_CHUNK_FACE_TARGET) {
	int requestedCut = previewRequest ? previewRequest->requested_cut :
	    minPopCut;
	if (previewRequest &&
	    previewRequest->projected_pixel_diameter > 0.0f &&
	    previewRequest->target_pixel_error > 0.0f) {
	    struct BObolMeshLodHierarchyInfo selectionHierarchy =
		BOBOL_MESH_LOD_HIERARCHY_INFO_INIT;
	    hierarchyInfo(&selectionHierarchy);
	    requestedCut = bobol_mesh_lod_select_cut(&selectionHierarchy,
		previewRequest->projected_pixel_diameter,
		previewRequest->target_pixel_error);
	}
	requestedCut = requestedCut < 0 ? minPopCut :
	    std::max(minPopCut, std::min(maxPopCut, requestedCut));
	static const uint64_t previewByteLimit = 64ULL * 1024ULL * 1024ULL;
	uint64_t previewPoints = 0;
	uint64_t previewFaces = 0;
	for (int cut = 0; cut <= requestedCut; ++cut) {
	    previewPoints += static_cast<uint64_t>(cutVertexCount[cut]);
	    previewFaces += static_cast<uint64_t>(cutTriangleCount[cut]);
	    uint64_t bytes = previewPoints >
		    UINT64_MAX / sizeof(point_t) ? UINT64_MAX :
		previewPoints * sizeof(point_t);
	    const uint64_t indexBytes = previewFaces >
		    UINT64_MAX / (3 * sizeof(uint32_t)) ? UINT64_MAX :
		previewFaces * 3 * sizeof(uint32_t);
	    bytes = indexBytes > UINT64_MAX - bytes ? UINT64_MAX :
		bytes + indexBytes;
	    if (normalArray) {
		const uint64_t normalBytes = previewFaces >
			UINT64_MAX / (3 * sizeof(vect_t)) ? UINT64_MAX :
		    previewFaces * 3 * sizeof(vect_t);
		bytes = normalBytes > UINT64_MAX - bytes ? UINT64_MAX :
		    bytes + normalBytes;
	    }
	    if (bytes > previewByteLimit)
		break;
	    if (cut >= minPopCut)
		initialLiveCut = cut;
	}
	if (preview) {
	    if (getenv("BOBOL_DRAW_TIMING_VERBOSE"))
		bu_log("[obol-timing] global PoP preview: requested_cut=%d "
		       "materialized_cut=%d faces=%llu callback=1\n",
		       requestedCut, initialLiveCut,
		       static_cast<unsigned long long>(previewFaces));
	isValid = true;
	if (materializeInitialPrefix(initialLiveCut)) {
	    struct BObolMeshLodData data = {};
	    data.faces = lodTris.data();
	    data.face_count = lodTris.size() / 3;
	    data.points = reinterpret_cast<const point_t *>(
		lodTriPoints.data());
	    data.point_count = lodTriPoints.size() / 3;
	    data.points_orig = data.points;
	    data.point_orig_count = data.point_count;
	    data.normals = lodTriNormals.empty() ? NULL :
		reinterpret_cast<const vect_t *>(lodTriNormals.data());
	    data.normal_count = data.normals ? data.face_count * 3 : 0;
	    VMOVE(data.bmin, bbmin);
	    VMOVE(data.bmax, bbmax);
	    struct BObolMeshLodHierarchyInfo hierarchy =
		BOBOL_MESH_LOD_HIERARCHY_INFO_INIT;
	    hierarchyInfo(&hierarchy);
	    preview(BOBOL_MESH_LOD_PREVIEW_MESH_PREFIX, hash, &data,
		&hierarchy, previewData);
	}
	std::vector<fastf_t>().swap(lodTriPoints);
	std::vector<fastf_t>().swap(lodTriPointsSnapped);
	std::vector<fastf_t>().swap(lodTriNormals);
	std::vector<uint32_t>().swap(lodTris);
	currCut = maxPopCut;
	isValid = false;
	}
    }
    if (faceCount > BOBOL_MESH_LOD_CHUNK_FACE_TARGET) {
	generationFailureReason = "spatial chunk construction";
	reportProgress(BOBOL_LOD_PRODUCER_STAGE_SPATIAL_CONSTRUCTION, 0, 2);
	if (!buildClusters())
	    return;
	reportProgress(BOBOL_LOD_PRODUCER_STAGE_SPATIAL_CONSTRUCTION, 1, 2);
	if (getenv("BOBOL_DRAW_TIMING"))
	    bu_log("[obol-timing] pop clusters: %8.1f ms\n",
		   (bu_gettime() - classifyStarted) / 1000.0);
	if (!buildChunks())
	    return;
	reportProgress(BOBOL_LOD_PRODUCER_STAGE_SPATIAL_CONSTRUCTION, 2, 2);
	if (getenv("BOBOL_DRAW_TIMING"))
	    bu_log("[obol-timing] pop chunks:   %8.1f ms\n",
		   (bu_gettime() - classifyStarted) / 1000.0);
    } else {
	clusterInfos.clear();
	clusterRanges.clear();
	chunkFaces.clear();
	chunkInfos.clear();
    }
    const int64_t cacheStarted = bu_gettime();

    generationFailureReason = "cache persistence";
    reportProgress(BOBOL_LOD_PRODUCER_STAGE_CACHE_PERSISTENCE, 0, 1);
    const bool cacheComplete = cache();
    reportProgress(BOBOL_LOD_PRODUCER_STAGE_CACHE_PERSISTENCE, 1, 1);
    releaseCachePublicationScratch();
    if (cacheComplete) {
	isValid = true;
	generationFailureReason = NULL;
    } else {
	/* A complete cache may not fit the process's constrained map even though
	 * the already-classified, bounded first prefix does.  Keep that prefix
	 * live and explicitly cap this transient asset at it.  No name mapping is
	 * published for this state, so a later capacity epoch can retry durable
	 * generation without any partial-cache ambiguity. */
	sourceLimitedPrefix = true;
	sourceLimitedCut = initialLiveCut;
	isValid = materializeInitialPrefix(sourceLimitedCut);
	generationFailureReason = isValid ? NULL : "initial prefix materialization";
	}
    if (getenv("BOBOL_DRAW_TIMING")) {
	const int64_t finished = bu_gettime();
	bu_log("[obol-timing] pop cache: bounds scan %8.1f ms "
	       "classify %8.1f ms write %8.1f ms total %8.1f ms "
	       "(faces=%zu points=%zu)\n",
	       (classifyStarted - buildStarted) / 1000.0,
	       (cacheStarted - classifyStarted) / 1000.0,
	       (finished - cacheStarted) / 1000.0,
	       (finished - buildStarted) / 1000.0,
	       faceCount, vertexCount);
    }
}


fastf_t
BObolPopState::snap(fastf_t value, fastf_t min, fastf_t max, uint8_t bits)
{
    if (!(max > min) || !bits)
	return value;
    const double mask = std::ldexp(
	1.0, BOBOL_MESH_LOD_QUANTIZATION_BITS -
	    std::min<int>(BOBOL_MESH_LOD_QUANTIZATION_BITS, bits));
    const double scaled = std::max(0.0, std::min(
	static_cast<double>(USHRT_MAX),
	(static_cast<double>(value) - min) /
	    (static_cast<double>(max) - min) * USHRT_MAX));
    /* triProcess assigns activation from the high-bit prefix of the floored
     * 16-bit code.  Render exactly that cell's representative.  The former
     * floor/ceil average selected a cell boundary when a source coordinate
     * lay exactly on one; the activation classifier selected the upper cell,
     * so an omitted face could nevertheless have distinct displayed
     * vertices.  That disagreement produced transient cracks at coarse
     * cuts. */
    const double code = floor(scaled);
    const double cell = floor(code / mask);
    const double snapped = std::min(
	static_cast<double>(USHRT_MAX), (cell + 0.5) * mask);
    return ((snapped / USHRT_MAX) * (max - min)) + min;
}

void
BObolPopState::cutPoint(point_t *out, const point_t *point, int cut)
{
    /* The terminal cut is the stable exact state.  All source vertices and
     * faces are already present in the cumulative cache at this point, so
     * retaining the original coordinate costs no additional I/O and avoids
     * imposing a permanent 16-bit quantization error on very large extents. */
    if (cut >= maxPopCut) {
	VMOVE(*out, *point);
	return;
    }
    cut = std::max(0, std::min(maxPopCut, cut));
    fastf_t nx = snap((*point)[X], minx, maxx, cuts[cut].bits[X]);
    fastf_t ny = snap((*point)[Y], miny, maxy, cuts[cut].bits[Y]);
    fastf_t nz = snap((*point)[Z], minz, maxz, cuts[cut].bits[Z]);
    VSET(*out, nx, ny, nz);
}


// Local Variables:
// tab-width: 8
// mode: C++
// c-basic-offset: 4
// indent-tabs-mode: t
// c-file-style: "stroustrup"
// End:
// ex: shiftwidth=4 tabstop=8
