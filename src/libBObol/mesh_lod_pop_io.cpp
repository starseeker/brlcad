/*             M E S H _ L O D _ P O P _ I O . C P P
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

BObolPopState::BObolPopState(struct BObolMeshLodContext *ctx,
				 unsigned long long key)
{
    context = ctx;
    if (!key)
	return;

    currCut = -1;
    hash = key;
    initializeCacheKeyPrefix();

    loadCachedHeader();
}

bool
BObolPopState::loadCachedHeader(void)
{
    isValid = false;

    /* These records form one immutable hierarchy header.  Read them through
     * one LMDB snapshot: besides cutting transaction churn, this prevents a
     * handle from accepting a mixture of records if an invalidation races
     * with construction. */
    const auto readMetadata = [this](const char *component, void *output,
	    size_t expected) -> bool {
	void *buffer = NULL;
	const size_t size = cacheGet(&buffer, component);
	if (size != expected || !buffer)
	    return false;
	memcpy(output, buffer, expected);
	return true;
    };
    const auto readCutCounts = [this](const char *component,
	size_t *output) -> bool {
	void *buffer = NULL;
	const size_t size = cacheGet(&buffer, component);
	if (!buffer || !output)
	    return false;
	const size_t count = POP_CUT_COUNT_MAX + 1;
	if (size == count * sizeof(uint64_t)) {
	    const unsigned char *bytes =
		static_cast<const unsigned char *>(buffer);
	    for (size_t cut = 0; cut < count; ++cut) {
		uint64_t diskCount = 0;
		memcpy(&diskCount, bytes + cut * sizeof(diskCount),
		    sizeof(diskCount));
		if (diskCount > static_cast<uint64_t>(SIZE_MAX))
		    return false;
		output[cut] = static_cast<size_t>(diskCount);
	    }
	    return true;
	}
	return false;
    };
    int32_t diskMaxCut = -1;
    int32_t diskMinCut = -1;
    uint8_t diskCutBits[POP_CUT_COUNT_MAX][3] = {{0}};
    uint8_t diskCullBackfaces = 0;
    uint8_t diskHasNormals = 0;
    if (!readMetadata(CACHE_POP_MAX_CUT, &diskMaxCut,
	    sizeof(diskMaxCut)) ||
	!readMetadata(CACHE_POP_MIN_CUT, &diskMinCut,
	    sizeof(diskMinCut)) ||
	!readMetadata(CACHE_CUT_QUANTIZATION, diskCutBits,
	    sizeof(diskCutBits)) ||
	!readMetadata(CACHE_SHADED_CULL_BACKFACES,
	    &diskCullBackfaces, sizeof(diskCullBackfaces)) ||
	!readMetadata(CACHE_HAS_NORMALS,
	    &diskHasNormals, sizeof(diskHasNormals)) ||
	!readCutCounts(CACHE_VERTEX_COUNT, cutVertexCount) ||
	!readCutCounts(CACHE_TRI_COUNT, cutTriangleCount)) {
	cacheDone();
	return false;
    }
    if (diskCullBackfaces > 1 || diskHasNormals > 1 ||
	diskMaxCut < 0 || diskMaxCut >= POP_CUT_COUNT_MAX ||
	diskMinCut < 0 || diskMinCut > diskMaxCut) {
	cacheDone();
	return false;
    }
    shadedCullBackfaces = diskCullBackfaces != 0;
    hasNormals = diskHasNormals != 0;

    {
	double diskBounds[12] = {};
	void *buffer = NULL;
	size_t bufferSize = cacheGet(&buffer, CACHE_OBJ_BOUNDS);
	if (bufferSize != sizeof(diskBounds) || !buffer) {
	    cacheDone();
	    return false;
	}
	memcpy(diskBounds, buffer, sizeof(diskBounds));
	VSET(bbmin, diskBounds[0], diskBounds[1], diskBounds[2]);
	VSET(bbmax, diskBounds[3], diskBounds[4], diskBounds[5]);
	minx = static_cast<fastf_t>(diskBounds[6]);
	miny = static_cast<fastf_t>(diskBounds[7]);
	minz = static_cast<fastf_t>(diskBounds[8]);
	maxx = static_cast<fastf_t>(diskBounds[9]);
	maxy = static_cast<fastf_t>(diskBounds[10]);
	maxz = static_cast<fastf_t>(diskBounds[11]);
    }
    {
	double diskOrientedBounds[25] = {};
	if (!readMetadata(CACHE_OBJ_ORIENTED_BOUNDS,
		diskOrientedBounds, sizeof(diskOrientedBounds))) {
	    cacheDone();
	    return false;
	}
	const bool validFlag = std::isfinite(diskOrientedBounds[0]) &&
	    (std::abs(diskOrientedBounds[0]) <= SMALL_FASTF ||
	     std::abs(diskOrientedBounds[0] - 1.0) <= SMALL_FASTF);
	orientedBoundsValid = validFlag && diskOrientedBounds[0] > 0.5;
	for (size_t corner = 0; corner < 8; ++corner) {
	    VSET(orientedBounds[corner],
		diskOrientedBounds[1 + corner * 3],
		diskOrientedBounds[2 + corner * 3],
		diskOrientedBounds[3 + corner * 3]);
	}
    }
    {
	const bool validBounds =
	    std::isfinite(minx) && std::isfinite(miny) &&
	    std::isfinite(minz) && std::isfinite(maxx) &&
	    std::isfinite(maxy) && std::isfinite(maxz) &&
	    minx <= maxx && miny <= maxy && minz <= maxz &&
	    std::isfinite(bbmin[X]) && std::isfinite(bbmin[Y]) &&
	    std::isfinite(bbmin[Z]) && std::isfinite(bbmax[X]) &&
	    std::isfinite(bbmax[Y]) && std::isfinite(bbmax[Z]) &&
	    bbmin[X] <= bbmax[X] && bbmin[Y] <= bbmax[Y] &&
	    bbmin[Z] <= bbmax[Z] &&
	    std::isfinite(maxx - minx) &&
	    std::isfinite(maxy - miny) &&
	    std::isfinite(maxz - minz);
	if (!validBounds) {
	    cacheDone();
	    return false;
	}
	if (orientedBoundsValid) {
	    point_t quantizationMinimum;
	    point_t quantizationMaximum;
	    VSET(quantizationMinimum, minx, miny, minz);
	    VSET(quantizationMaximum, maxx, maxy, maxz);
	    if (!bobol_mesh_lod_oriented_bounds_valid_for_domain(
		    quantizationMinimum, quantizationMaximum,
		    orientedBounds)) {
		orientedBoundsValid = false;
		memset(orientedBounds, 0, sizeof(orientedBounds));
	    }
	}

	/* This format has one canonical anisotropic schedule.  Rebuild it from
	 * the validated quantization domain and require the stored cut records
	 * to match exactly.  This rejects truncated, stale, or corrupt metadata
	 * before any ordinal can index fixed-size storage. */
	buildCutSchedule();
	bool validCuts = maxPopCut == static_cast<int>(diskMaxCut) &&
	    cutCount == static_cast<uint32_t>(diskMaxCut + 1);
	for (uint32_t cut = 0; validCuts && cut < cutCount; ++cut)
	    for (int axis = 0; axis < 3; ++axis)
		if (cuts[cut].bits[axis] != diskCutBits[cut][axis])
		    validCuts = false;
	minPopCut = static_cast<int>(diskMinCut);

	size_t totalPoints = 0;
	size_t totalFaces = 0;
	bool validCounts = cutVertexCount[POP_CUT_COUNT_MAX] == 0 &&
	    cutTriangleCount[POP_CUT_COUNT_MAX] == 0;
	for (int cut = 0; validCounts && cut < POP_CUT_COUNT_MAX; ++cut) {
	    if (cutVertexCount[cut] > SIZE_MAX - totalPoints ||
		cutTriangleCount[cut] > SIZE_MAX - totalFaces) {
		validCounts = false;
		break;
	    }
	    totalPoints += cutVertexCount[cut];
	    totalFaces += cutTriangleCount[cut];
	    if (cut < minPopCut &&
		(cutVertexCount[cut] || cutTriangleCount[cut]))
		validCounts = false;
	    if (cut > maxPopCut &&
		(cutVertexCount[cut] || cutTriangleCount[cut]))
		validCounts = false;
	}
	if (!validCuts || !validCounts ||
	    !totalPoints || !totalFaces ||
	    !cutVertexCount[minPopCut] || !cutTriangleCount[minPopCut] ||
	    totalPoints > static_cast<size_t>(
		std::numeric_limits<int>::max()) ||
	    totalFaces > static_cast<size_t>(
		std::numeric_limits<int>::max())) {
	    cacheDone();
	    return false;
	}
    }
    {
	uint16_t diskGrid = 0;
	if (!readMetadata(CACHE_CLUSTER_GRID, &diskGrid,
		sizeof(diskGrid)) ||
	    (diskGrid != 0 &&
	     diskGrid != BOBOL_MESH_LOD_CLUSTER_GRID_RESOLUTION)) {
	    cacheDone();
	    return false;
	}
	clusterInfos.clear();
	clusterRanges.clear();
	if (diskGrid != 0) {
	void *idBytes = NULL;

	void *boundsBytes = NULL;
	void *offsetBytes = NULL;
	void *rangeBytes = NULL;
	const size_t idsSize = cacheGet(&idBytes, CACHE_CLUSTER_IDS);
	if (!idBytes || !idsSize || idsSize % sizeof(uint16_t) != 0) {
	    cacheDone();
	    return false;
	}
	const size_t clusterCount = idsSize / sizeof(uint16_t);
	const size_t boundsSize = cacheGet(&boundsBytes,
	    CACHE_CLUSTER_BOUNDS);
	const size_t offsetsSize = cacheGet(&offsetBytes,
	    CACHE_CLUSTER_RANGE_OFFSETS);
	const size_t rangesSize = cacheGet(&rangeBytes,
	    CACHE_CLUSTER_RANGES);
	if (!clusterCount || clusterCount > BOBOL_MESH_LOD_CLUSTER_COUNT ||
	    !boundsBytes || !offsetBytes || !rangeBytes ||
	    boundsSize != clusterCount * 6 * sizeof(double) ||
	    offsetsSize != (clusterCount + 1) * sizeof(uint32_t) ||
	    rangesSize == 0 ||
	    rangesSize % sizeof(BObolMeshLodClusterRangeDisk) != 0) {
	    cacheDone();
	    return false;
	}
	const size_t rangeCount =
	    rangesSize / sizeof(BObolMeshLodClusterRangeDisk);
	if (rangeCount > clusterCount * cutCount) {
	    cacheDone();
	    return false;
	}

	std::vector<uint32_t> offsets(clusterCount + 1);
	memcpy(offsets.data(), offsetBytes, offsetsSize);
	if (offsets[0] != 0 || offsets.back() != rangeCount) {
	    cacheDone();
	    return false;
	}
	for (size_t cluster = 0; cluster < clusterCount; ++cluster) {
	    if (offsets[cluster] > offsets[cluster + 1]) {
		cacheDone();
		return false;
	    }
	}

	size_t totalFaces = 0;
	std::array<uint64_t, POP_CUT_COUNT_MAX + 1> cutEnds = {};
	for (uint32_t cut = 0; cut < cutCount; ++cut) {
	    totalFaces += cutTriangleCount[cut];
	    cutEnds[cut + 1] = static_cast<uint64_t>(totalFaces) * 3;
	}
	const uint64_t totalIndices = static_cast<uint64_t>(totalFaces) * 3;
	clusterRanges.resize(rangeCount);
	const unsigned char *diskRanges =
	    static_cast<const unsigned char *>(rangeBytes);
	for (size_t range = 0; range < rangeCount; ++range) {
	    BObolMeshLodClusterRangeDisk disk = {};
	    memcpy(&disk,
		diskRanges + range * sizeof(disk), sizeof(disk));
	    const uint64_t end = static_cast<uint64_t>(disk.firstIndex) +
		disk.indexCount;
	    if (disk.reserved[0] || disk.reserved[1] || disk.reserved[2] ||
		disk.activationCut >= cutCount ||
		disk.firstIndex % 3 || disk.indexCount < 3 ||
		disk.indexCount % 3 || end > totalIndices ||
		disk.firstIndex < cutEnds[disk.activationCut] ||
		end > cutEnds[disk.activationCut + 1]) {
		cacheDone();
		return false;
	    }
	    clusterRanges[range] = {
		disk.firstIndex, disk.indexCount, disk.activationCut
	    };
	}

	clusterInfos.resize(clusterCount);
	const unsigned char *diskIds =
	    static_cast<const unsigned char *>(idBytes);
	const unsigned char *diskBounds =
	    static_cast<const unsigned char *>(boundsBytes);
	for (size_t cluster = 0; cluster < clusterCount; ++cluster) {
	    uint16_t diskId = 0;
	    memcpy(&diskId, diskIds + cluster * sizeof(diskId),
		sizeof(diskId));
	    if (diskId >= BOBOL_MESH_LOD_CLUSTER_COUNT ||
		(cluster && diskId <= clusterInfos[cluster - 1].cluster_id)) {
		cacheDone();
		return false;
	    }
	    double values[6] = {};
	    memcpy(values, diskBounds + cluster * sizeof(values),
		 sizeof(values));
	    BObolMeshLodClusterInfo &info = clusterInfos[cluster];
	    info.cluster_id = diskId;
	    info.range_count = offsets[cluster + 1] - offsets[cluster];
	    info.ranges = info.range_count ?
		clusterRanges.data() + offsets[cluster] : NULL;
	    bool valid = info.range_count != 0;
	    for (double value : values)
		valid = valid && std::isfinite(value);
	    valid = valid && values[0] <= values[3] &&
		values[1] <= values[4] && values[2] <= values[5] &&
		values[0] >= minx && values[1] >= miny &&
		values[2] >= minz && values[3] <= maxx &&
		values[4] <= maxy && values[5] <= maxz;
	    if (!valid) {
		cacheDone();
		return false;
	    }
	    VSET(info.bmin, values[0], values[1], values[2]);
	    VSET(info.bmax, values[3], values[4], values[5]);
	}
	}
    }
    {
	const auto chunkHeaderFailure = [this](const char *reason) {
	    if (getenv("BOBOL_CHUNK_DEBUG"))
		bu_log("BObol chunk header validation failed: %s\n", reason);
	    cacheDone();
	    return false;
	};
	uint32_t diskChunkCount = 0;
	if (!readMetadata(CACHE_CHUNK_COUNT, &diskChunkCount,
		sizeof(diskChunkCount)) ||
	    diskChunkCount > static_cast<uint32_t>(
		std::numeric_limits<int>::max())) {
	    return chunkHeaderFailure("count");
	}
	chunkInfos.clear();
	if (diskChunkCount) {
	    void *boundsBytes = NULL;
	    void *minmaxBytes = NULL;
	    void *faceBytes = NULL;
	    void *pointBytes = NULL;
	    void *residentBytes = NULL;
	    const size_t chunkCount = diskChunkCount;
	    if (chunkCount > SIZE_MAX /
		    (POP_CUT_COUNT_MAX * sizeof(uint64_t)) ||
	    cacheGet(&boundsBytes, CACHE_CHUNK_BOUNDS) !=
		chunkCount * 6 * sizeof(double) ||
	    cacheGet(&minmaxBytes, CACHE_CHUNK_MINMAX) !=
		chunkCount * 2 * sizeof(uint8_t) ||
	    cacheGet(&faceBytes, CACHE_CHUNK_FACE_COUNTS) !=
		chunkCount * POP_CUT_COUNT_MAX * sizeof(uint32_t) ||
	    cacheGet(&pointBytes, CACHE_CHUNK_POINT_COUNTS) !=
		chunkCount * POP_CUT_COUNT_MAX * sizeof(uint32_t) ||
	    cacheGet(&residentBytes, CACHE_CHUNK_RESIDENT_BYTES) !=
		chunkCount * POP_CUT_COUNT_MAX * sizeof(uint64_t) ||
	    !boundsBytes || !minmaxBytes || !faceBytes || !pointBytes ||
		!residentBytes) {
		return chunkHeaderFailure("arrays");
	    }
	    chunkInfos.resize(chunkCount);
	    std::array<uint64_t, POP_CUT_COUNT_MAX> summedFaces = {};
	    std::array<uint64_t, POP_CUT_COUNT_MAX> summedPoints = {};
	    const unsigned char *diskBounds =
		static_cast<const unsigned char *>(boundsBytes);
	    const uint8_t *diskMinmax =
		static_cast<const uint8_t *>(minmaxBytes);
	    const unsigned char *diskFaces =
		static_cast<const unsigned char *>(faceBytes);
	    const unsigned char *diskPoints =
		static_cast<const unsigned char *>(pointBytes);
	    const unsigned char *diskResident =
		static_cast<const unsigned char *>(residentBytes);
	    for (size_t chunk = 0; chunk < chunkCount; ++chunk) {
	    BObolMeshLodChunkInfo &info = chunkInfos[chunk];
	    memset(&info, 0, sizeof(info));
	    info.chunk_id = static_cast<uint32_t>(chunk);
	    info.min_cut = diskMinmax[chunk * 2 + 0];
	    info.max_cut = diskMinmax[chunk * 2 + 1];
	    double values[6] = {};
	    memcpy(values, diskBounds + chunk * sizeof(values),
		sizeof(values));
	    bool valid = info.min_cut >= minPopCut &&
		info.min_cut <= info.max_cut && info.max_cut == maxPopCut;
	    for (double value : values)
		valid = valid && std::isfinite(value);
	    valid = valid && values[0] <= values[3] &&
		values[1] <= values[4] && values[2] <= values[5] &&
		values[0] >= minx && values[1] >= miny &&
		values[2] >= minz && values[3] <= maxx &&
		values[4] <= maxy && values[5] <= maxz;
	    if (!valid) {
		return chunkHeaderFailure("bounds");
	    }
	    VSET(info.bmin, values[0], values[1], values[2]);
	    VSET(info.bmax, values[3], values[4], values[5]);
	    uint32_t priorFaces = 0;
	    uint32_t priorPoints = 0;
	    uint64_t priorResident = 0;
	    for (uint32_t cut = 0; cut < POP_CUT_COUNT_MAX; ++cut) {
		const size_t offset = chunk * POP_CUT_COUNT_MAX + cut;
		uint32_t faces = 0;
		uint32_t points = 0;
		uint64_t resident = 0;
		memcpy(&faces, diskFaces + offset * sizeof(faces),
		    sizeof(faces));
		memcpy(&points, diskPoints + offset * sizeof(points),
		    sizeof(points));
		memcpy(&resident, diskResident + offset * sizeof(resident),
		    sizeof(resident));
		if ((cut <= static_cast<uint32_t>(info.max_cut) &&
		     (faces < priorFaces || points < priorPoints ||
		      resident < priorResident)) ||
		    (cut < static_cast<uint32_t>(info.min_cut) &&
		     (faces || points || resident)) ||
		    (cut > static_cast<uint32_t>(info.max_cut) &&
		     (faces || points || resident))) {
		    if (getenv("BOBOL_CHUNK_DEBUG"))
			bu_log("chunk=%zu cut=%u min=%d max=%d "
			       "faces=%u/%u points=%u/%u bytes=%llu/%llu\n",
			       chunk, cut, info.min_cut, info.max_cut,
			       faces, priorFaces, points, priorPoints,
			       static_cast<unsigned long long>(resident),
			       static_cast<unsigned long long>(priorResident));
		    return chunkHeaderFailure("monotonic counts");
		}
		info.cuts[cut].face_count = faces;
		info.cuts[cut].point_count = points;
		info.cuts[cut].resident_bytes = resident;
		if (cut <= static_cast<uint32_t>(info.max_cut)) {
		    priorFaces = faces;
		    priorPoints = points;
		    priorResident = resident;
		}
		if (cut < cutCount) {
		    summedFaces[cut] += faces;
		    summedPoints[cut] += points;
		}
	    }
	    if (!priorFaces || !priorPoints) {
		return chunkHeaderFailure("empty terminal");
	    }
	    }
	    uint64_t globalFaces = 0;
	    uint64_t globalPoints = 0;
	    for (uint32_t cut = 0; cut < cutCount; ++cut) {
	    globalFaces += cutTriangleCount[cut];
	    globalPoints += cutVertexCount[cut];
	    /* Vertices shared by chunks are duplicated by design, so only the
	     * face population is conserved exactly. */
		if (summedFaces[cut] != globalFaces ||
		    summedPoints[cut] < globalPoints) {
		    return chunkHeaderFailure("global population sums");
		}
	    }
	}
    }
    spatialLeafCache = clusterInfos.empty() && !chunkInfos.empty();
    if (getenv("BOBOL_LOD_TRACE_SERIALIZED_SOURCE")) {
	uint64_t minimumFaces = 0;
	uint64_t minimumPoints = 0;
	for (const BObolMeshLodChunkInfo &chunk : chunkInfos) {
	    minimumFaces += chunk.cuts[minPopCut].face_count;
	    minimumPoints += chunk.cuts[minPopCut].point_count;
	}
	bu_log("BObol PoP hierarchy %llu: pages=%zu cuts=%d..%d "
	       "minimum=%llu faces/%llu points\n", hash, chunkInfos.size(),
	       minPopCut, maxPopCut,
	       static_cast<unsigned long long>(minimumFaces),
	       static_cast<unsigned long long>(minimumPoints));
    }
    /* Do not carry the cache access lock beyond metadata validation.  Prefix
     * realization has its own serialization, and retaining this lock would
     * make its order depend on whether a handle had already served a read. */
    cacheDone();

    /* Metadata validation must not also read geometry.  The caller supplies
     * the view-selected target immediately after opening the handle, so
     * eagerly loading the minimum cut here doubled cache I/O for every
     * request above that cut. */
    isValid = true;
    return true;
}

BObolPopState::~BObolPopState()
{
    abortSpatialWrites();
    if (readTxn || readLock.owns_lock())
	cacheDone();
    if (serializedSourceMap)
	bu_close_mapped_file(serializedSourceMap);
}

bool
BObolPopState::materializeInitialPrefix(int cut)
{
    if (!isValid)
	return false;
    /* Generate-and-open may discover an immutable hierarchy already produced
     * for identical content under another source name.  Reuse its cache;
     * only a genuinely new hierarchy has producer scratch for direct
     * materialization. */
    if ((!vertexArray && !hasSerializedSource) || cutTriVerts.empty() ||
	cutTris.empty() || triIndexMap.size() != vertexCount) {
	reportProgress(BOBOL_LOD_PRODUCER_STAGE_PREFIX_MATERIALIZATION, 0, 0);
	const bool loaded = setCut(cut);
	reportProgress(BOBOL_LOD_PRODUCER_STAGE_PREFIX_MATERIALIZATION,
	    loaded ? 1 : 0, loaded ? 1 : 0);
	return loaded;
    }
    cut = std::max(minPopCut, std::min(maxPopCut, cut));

    size_t pointCount = 0;
    size_t triangleCount = 0;
    for (int cutIndex = 0; cutIndex <= cut; ++cutIndex) {
	pointCount += cutVertexCount[cutIndex];
	triangleCount += cutTriangleCount[cutIndex];
    }
    if (!pointCount || !triangleCount ||
	pointCount > SIZE_MAX / 3 || triangleCount > SIZE_MAX / 3)
	return false;
    const uint64_t progressTotal = static_cast<uint64_t>(pointCount) >
	UINT64_MAX - static_cast<uint64_t>(triangleCount) ? UINT64_MAX :
	static_cast<uint64_t>(pointCount) +
	    static_cast<uint64_t>(triangleCount);
    uint64_t progressCompleted = 0;
    reportProgress(BOBOL_LOD_PRODUCER_STAGE_PREFIX_MATERIALIZATION, 0,
	progressTotal);

    lodTriPoints.clear();
    lodTriPoints.reserve(pointCount * 3);
    BObolPopSourceReader reader(*this);
    for (int cutIndex = 0; cutIndex <= cut; ++cutIndex) {
	for (uint32_t sourceVertex : cutTriVerts[cutIndex]) {
	    if ((progressCompleted & BOBOL_MESH_LOD_CANCELLATION_POLL_MASK) == 0)
		reportProgress(BOBOL_LOD_PRODUCER_STAGE_PREFIX_MATERIALIZATION,
		    progressCompleted, progressTotal);
	    if (sourceVertex >= vertexCount)
		return false;
	    point_t point;
	    if (!reader.point(sourceVertex, point))
		return false;
	    lodTriPoints.push_back(point[X]);
	    lodTriPoints.push_back(point[Y]);
	    lodTriPoints.push_back(point[Z]);
	    ++progressCompleted;
    }
    }

    lodTris.clear();
    lodTris.reserve(triangleCount * 3);
    if (normalArray) {
	if (triangleCount > SIZE_MAX / 9)
	    return false;
	lodTriNormals.clear();
	lodTriNormals.reserve(triangleCount * 9);
    }
    for (int cutIndex = 0; cutIndex <= cut; ++cutIndex) {
	for (uint32_t sourceFace : cutTris[cutIndex]) {
	    if ((progressCompleted & BOBOL_MESH_LOD_CANCELLATION_POLL_MASK) == 0)
		reportProgress(BOBOL_LOD_PRODUCER_STAGE_PREFIX_MATERIALIZATION,
		    progressCompleted, progressTotal);
	    if (sourceFace >= faceCount)
		return false;
	    int face[3] = {};
	    if (!reader.face(sourceFace, face))
		return false;
	    for (size_t corner = 0; corner < 3; ++corner) {
		const int sourceVertex = face[corner];
		if (sourceVertex < 0 ||
		    static_cast<size_t>(sourceVertex) >=
			triIndexMap.size())
		    return false;
		lodTris.push_back(triIndexMap[sourceVertex]);
		if (normalArray) {
		    vect_t normal;
		    if (!reader.normal(sourceFace, corner, normal))
			return false;
		    lodTriNormals.push_back(normal[X]);
		    lodTriNormals.push_back(normal[Y]);
		    lodTriNormals.push_back(normal[Z]);
		}
	    }
	    ++progressCompleted;
	}
    }
    lodTriPointsSnapped.clear();
    currCut = cut;
    reportProgress(BOBOL_LOD_PRODUCER_STAGE_PREFIX_MATERIALIZATION,
	progressTotal, progressTotal);
    return true;
}

void
BObolPopState::releaseGenerationScratch(void)
{
    triIndexMap.clear();
    triIndexMap.shrink_to_fit();
    vertexTriMinCut.clear();
    vertexTriMinCut.shrink_to_fit();
    faceActivationCut.clear();
    faceActivationCut.shrink_to_fit();
    faceClusterCell.clear();
    faceClusterCell.shrink_to_fit();
    cutTriVerts.clear();
    cutTriVerts.shrink_to_fit();
    cutTris.clear();
    cutTris.shrink_to_fit();
    chunkFaces.clear();
    chunkFaces.shrink_to_fit();
    /* Degenerate-face normalization is producer scratch too.  The resident
     * hierarchy has already persisted and materialized its first valid prefix
     * before this release; retaining these authored-size arrays for every cold
     * asset made a many-mesh cache population grow independently of the
     * resident-prefix budget. */
    normalizedFaceArray.clear();
    normalizedFaceArray.shrink_to_fit();
    normalizedNormalArray.clear();
    normalizedNormalArray.shrink_to_fit();
    vertexCount = 0;
    vertexArray = NULL;
    normalArray = NULL;
    faceCount = 0;
    faceArray = NULL;
    serializedSource = BObolSerializedBotView();
    if (serializedSourceMap) {
	bu_close_mapped_file(serializedSourceMap);
	serializedSourceMap = NULL;
	}
    hasSerializedSource = false;
    serializedFlipWinding = false;
}

void
BObolPopState::releaseCachePublicationScratch(void)
{
    /* These arrays route source faces into persistent chunk records.  Once
     * cacheTri has returned, both successful and constrained publication have
     * consumed them; retained hierarchy metadata lives in chunkInfos and the
     * global prefix still has its cut vectors. */
    faceActivationCut.clear();
    faceActivationCut.shrink_to_fit();
    faceClusterCell.clear();
    faceClusterCell.shrink_to_fit();
    chunkFaces.clear();
    chunkFaces.shrink_to_fit();
}

void
BObolPopState::updateSnappedPoints(int cut)
{
    lodTriPointsSnapped.clear();
    lodTriPointsSnapped.reserve(lodTriPoints.size());
    for (size_t pointIndex = 0; pointIndex < lodTriPoints.size() / 3;
	 pointIndex++) {
	point_t point;
	point_t snapped;
	VSET(point, lodTriPoints[3 * pointIndex + 0],
	     lodTriPoints[3 * pointIndex + 1],
	     lodTriPoints[3 * pointIndex + 2]);
	cutPoint(&snapped, &point, cut);
	for (int coordIndex = 0; coordIndex < 3; coordIndex++)
	    lodTriPointsSnapped.push_back(snapped[coordIndex]);
    }
}

bool
BObolPopState::triPopLoad(int startCut, int cut,
			  bool materializeSnapped)
{
    char component[8] = {0};
    const auto cutComponent = [&component](const char *prefix,
	    int cutIndex) -> const char * {
	char *out = component;
	const size_t prefixLength = strlen(prefix);
	memcpy(out, prefix, prefixLength);
	out += prefixLength;
	const std::to_chars_result converted =
	    std::to_chars(out, component + sizeof(component) - 1, cutIndex);
	if (converted.ec != std::errc()) {
	    component[0] = '\0';
	    return component;
	}
	*converted.ptr = '\0';
	return component;
    };

    /* A requested PoP prefix is one immutable cache snapshot.  Keep the LMDB
     * read transaction open while copying every vertex, triangle, and normal
     * chunk in the prefix.  Finishing a transaction after every component
     * made a 50k-asset warm scene perform hundreds of thousands of tiny read
     * transactions and reduced an otherwise memory-resident cache to roughly
     * a hundred meshes per second. */
    for (int cutIndex = startCut + 1; cutIndex <= cut; ++cutIndex) {
	if (!cutVertexCount[cutIndex])
	    continue;
	void *buffer = NULL;
	const size_t bufferSize = cacheGet(&buffer,
	    cutComponent(CACHE_VERT_CUT, cutIndex));
	const size_t scalarCount = cutVertexCount[cutIndex] * 3;
	if (bufferSize != scalarCount * sizeof(fastf_t) || !buffer ||
	    scalarCount > lodTriPoints.max_size() - lodTriPoints.size()) {
	    cacheDone();
	    return false;
	}
	const size_t offset = lodTriPoints.size();
	lodTriPoints.resize(offset + scalarCount);
	memcpy(lodTriPoints.data() + offset, buffer, bufferSize);
	const fastf_t minimum[3] = {minx, miny, minz};
	const fastf_t maximum[3] = {maxx, maxy, maxz};
	for (size_t scalar = offset; scalar < offset + scalarCount; ++scalar) {
	    const int axis = static_cast<int>(scalar % 3);
	    if (!std::isfinite(lodTriPoints[scalar]) ||
		lodTriPoints[scalar] < minimum[axis] ||
		lodTriPoints[scalar] > maximum[axis]) {
		cacheDone();
		return false;
	    }
	}
    }

    if (materializeSnapped)
	updateSnappedPoints(cut);
    else
	lodTriPointsSnapped.clear();

    for (int cutIndex = startCut + 1; cutIndex <= cut; ++cutIndex) {
	if (!cutTriangleCount[cutIndex])
	    continue;
	void *buffer = NULL;
	const size_t bufferSize = cacheGet(&buffer,
	    cutComponent(CACHE_TRI_CUT, cutIndex));
	const size_t indexCount = cutTriangleCount[cutIndex] * 3;
	if (bufferSize != indexCount * sizeof(uint32_t) || !buffer ||
	    indexCount > lodTris.max_size() - lodTris.size()) {
	    cacheDone();
	    return false;
	}
	const size_t offset = lodTris.size();
	lodTris.resize(offset + indexCount);
	memcpy(lodTris.data() + offset, buffer, bufferSize);
	const size_t cumulativePointCount = lodTriPoints.size() / 3;
	for (size_t index = offset; index < offset + indexCount; ++index) {
	    if (static_cast<size_t>(lodTris[index]) >= cumulativePointCount) {
		cacheDone();
		return false;
	    }
	}
    }

    for (int cutIndex = startCut + 1; cutIndex <= cut; ++cutIndex) {
	if (!cutTriangleCount[cutIndex])
	    continue;
	void *buffer = NULL;
	const size_t bufferSize = cacheGet(&buffer,
	    cutComponent(CACHE_VERTNORM_CUT, cutIndex));
	const size_t scalarCount = cutTriangleCount[cutIndex] * 9;
	const size_t expectedSize = hasNormals ?
	    scalarCount * sizeof(fastf_t) : 0;
	if (bufferSize != expectedSize ||
	    (expectedSize && (!buffer || scalarCount >
		lodTriNormals.max_size() - lodTriNormals.size()))) {
	    cacheDone();
	    return false;
	}
	if (bufferSize) {
	    const size_t offset = lodTriNormals.size();
	    lodTriNormals.resize(offset + scalarCount);
	    memcpy(lodTriNormals.data() + offset, buffer, bufferSize);
	    for (size_t scalar = offset; scalar < offset + scalarCount; ++scalar) {
		if (!std::isfinite(lodTriNormals[scalar])) {
		    cacheDone();
		    return false;
		}
	    }
	}
    }

    cacheDone();
    return true;
}

bool
BObolPopState::readSuffix(int residentCut, int targetCut,
	BObolMeshLodSuffixCallback callback, void *callbackData)
{
    if (!isValid || !callback || residentCut < minPopCut ||
	targetCut <= residentCut || targetCut > maxPopCut)
	return false;

    char component[16] = {0};
    const auto cutComponent = [&component](const char *prefix,
	int cutIndex) -> const char * {
	const size_t prefixLength = strlen(prefix);
	if (prefixLength >= sizeof(component)) {
	    component[0] = '\0';
	    return component;
	}
	memcpy(component, prefix, prefixLength);
	char *out = component + prefixLength;
	const std::to_chars_result converted =
	    std::to_chars(out, component + sizeof(component) - 1, cutIndex);
	if (converted.ec != std::errc()) {
	    component[0] = '\0';
	    return component;
	}
	*converted.ptr = '\0';
	return component;
    };

    /* LMDB values are byte records and need not satisfy point_t, vect_t, or
     * uint32_t alignment.  Copy one cut at a time into reusable aligned
     * scratch before exposing typed callback pointers.  This keeps transient
     * memory bounded by the largest activation chunk rather than the whole
     * cumulative prefix. */
    std::vector<fastf_t> pointStorage;
    std::vector<uint32_t> faceStorage;
    std::vector<fastf_t> normalStorage;
    const fastf_t minimum[3] = {minx, miny, minz};
    const fastf_t maximum[3] = {maxx, maxy, maxz};
    for (int cutIndex = residentCut + 1;
	 cutIndex <= targetCut; ++cutIndex) {
	const size_t pointCount = cutVertexCount[cutIndex];
	const size_t chunkFaceCount = cutTriangleCount[cutIndex];
	if (pointCount > SIZE_MAX / sizeof(point_t) ||
	    chunkFaceCount > SIZE_MAX / 3 ||
	    chunkFaceCount * 3 > SIZE_MAX / sizeof(uint32_t) ||
	    (hasNormals &&
	     chunkFaceCount * 3 > SIZE_MAX / sizeof(vect_t))) {
	    cacheDone();
	    return false;
	}
	pointStorage.resize(pointCount * 3);
	faceStorage.resize(chunkFaceCount * 3);
	normalStorage.resize(hasNormals ? chunkFaceCount * 9 : 0);
	if (pointCount) {
	    void *bytesData = NULL;
	    const size_t bytes = cacheGet(&bytesData,
		cutComponent(CACHE_VERT_CUT, cutIndex));
	    if (bytes != pointStorage.size() * sizeof(fastf_t) ||
		!bytesData) {
		cacheDone();
		return false;
	    }
	    memcpy(pointStorage.data(), bytesData, bytes);
	    for (size_t point = 0; point < pointCount; ++point) {
		for (int axis = 0; axis < 3; ++axis) {
		    const fastf_t value = pointStorage[point * 3 + axis];
		    if (!std::isfinite(value) || value < minimum[axis] ||
			value > maximum[axis]) {
			cacheDone();
			return false;
		    }
		}
	    }
	}
	if (chunkFaceCount) {
	    void *bytesData = NULL;
	    size_t bytes = cacheGet(&bytesData,
		cutComponent(CACHE_TRI_CUT, cutIndex));
	    if (bytes != faceStorage.size() * sizeof(uint32_t) ||
		!bytesData) {
		cacheDone();
		return false;
	    }
	    memcpy(faceStorage.data(), bytesData, bytes);
	    const size_t finalPointCount =
		static_cast<size_t>(cutVertexCount[0]);
	    size_t cumulativePointCount = finalPointCount;
	    for (int priorCut = 1; priorCut <= cutIndex; ++priorCut)
		cumulativePointCount += cutVertexCount[priorCut];
	    for (uint32_t index : faceStorage) {
		if (static_cast<size_t>(index) >= cumulativePointCount) {
		    cacheDone();
		    return false;
		}
	    }
	    if (hasNormals) {
		bytesData = NULL;
		bytes = cacheGet(&bytesData,
		    cutComponent(CACHE_VERTNORM_CUT, cutIndex));
		if (bytes != normalStorage.size() * sizeof(fastf_t) ||
		    !bytesData) {
		    cacheDone();
		    return false;
		}
		memcpy(normalStorage.data(), bytesData, bytes);
		for (fastf_t value : normalStorage) {
		    if (!std::isfinite(value)) {
			cacheDone();
			return false;
		    }
		}
	    }
	}
	const point_t *points = pointStorage.empty() ? NULL :
	    reinterpret_cast<const point_t *>(pointStorage.data());
	const uint32_t *faces = faceStorage.empty() ? NULL :
	    faceStorage.data();
	const vect_t *normals = normalStorage.empty() ? NULL :
	    reinterpret_cast<const vect_t *>(normalStorage.data());
	if (!callback(cutIndex, points, pointCount, faces, chunkFaceCount,
		normals, normals ? chunkFaceCount * 3 : 0, callbackData)) {
	    cacheDone();
	    return false;
	}
    }
    cacheDone();
    return true;
}

bool
BObolPopState::readChunks(const uint32_t *chunkIds, size_t requestedCount,
	int cut, BObolMeshLodChunkCallback callback, void *callbackData)
{
    if (!isValid || !chunkIds || !requestedCount || !callback ||
	cut < minPopCut || cut > maxPopCut || chunkInfos.empty())
	return false;
    for (size_t i = 0; i < requestedCount; ++i) {
	if (chunkIds[i] >= chunkInfos.size() ||
	    (i && chunkIds[i] <= chunkIds[i - 1]))
	    return false;
    }

    std::vector<fastf_t> pointStorage;
    std::vector<uint32_t> sourceVertexIdStorage;
    std::vector<uint32_t> faceStorage;
    std::vector<fastf_t> normalStorage;
    for (size_t requested = 0; requested < requestedCount; ++requested) {
	const uint32_t chunkId = chunkIds[requested];
	const BObolMeshLodChunkInfo &info = chunkInfos[chunkId];
	if (cut < info.min_cut) {
	    if (!callback(chunkId, cut, NULL, 0, NULL, 0, NULL, 0,
		    NULL, 0, callbackData)) {
		cacheDone();
		return false;
	    }
	    continue;
	}
	const BObolMeshLodChunkCutInfo &selected = info.cuts[cut];
	const BObolMeshLodChunkCutInfo &terminal = info.cuts[info.max_cut];
	if (!selected.point_count || !selected.face_count ||
	    selected.point_count > terminal.point_count ||
	    selected.face_count > terminal.face_count)
	    return false;

	char component[32] = {0};
	snprintf(component, sizeof(component), "%s%08x",
	    CACHE_CHUNK_DATA_PREFIX, chunkId);
	void *recordData = NULL;
	size_t recordSize = cacheGet(&recordData, component);
	if ((!recordData || !recordSize) && spatialLeafCache) {
	    const auto live = liveSpatialChunks.find(chunkId);
	    if (live != liveSpatialChunks.end()) {
		recordData = live->second.data();
		recordSize = live->second.size();
	    }
	}
	if (!recordData || recordSize < 88u +
		POP_CUT_COUNT_MAX * 2u * sizeof(uint32_t)) {
	    cacheDone();
	    return false;
	}
	const unsigned char *record =
	    static_cast<const unsigned char *>(recordData);
	size_t offset = 0;
	const auto read = [&record, recordSize, &offset](void *value,
		size_t size) -> bool {
	    if (!value || size > recordSize - std::min(recordSize, offset))
		return false;
	    memcpy(value, record + offset, size);
	    offset += size;
	    return true;
	};
	uint8_t magic[8] = {};
	uint32_t version = 0;
	uint32_t diskChunk = UINT32_MAX;
	uint32_t diskCutCount = 0;
	uint32_t flags = 0;
	uint32_t fullPoints = 0;
	uint32_t fullFaces = 0;
	uint32_t sourceVertexCount = 0;
	uint32_t reserved = 1;
	double bounds[6] = {};
	if (!read(magic, sizeof(magic)) ||
	    !read(&version, sizeof(version)) ||
	    !read(&diskChunk, sizeof(diskChunk)) ||
	    !read(&diskCutCount, sizeof(diskCutCount)) ||
	    !read(&flags, sizeof(flags)) ||
	    !read(&fullPoints, sizeof(fullPoints)) ||
	    !read(&fullFaces, sizeof(fullFaces)) ||
	    !read(&sourceVertexCount, sizeof(sourceVertexCount)) ||
	    !read(&reserved, sizeof(reserved)) ||
	    !read(bounds, sizeof(bounds)) ||
	    memcmp(magic, meshLodChunkMagic, sizeof(magic)) != 0 ||
	    version != 2 || diskChunk != chunkId ||
	    diskCutCount != cutCount || flags > 1 ||
	    (flags != 0) != hasNormals || !sourceVertexCount || reserved ||
	    fullPoints != terminal.point_count ||
	    fullFaces != terminal.face_count)
	    goto chunk_read_failed;
	{
	    uint32_t diskPoints[POP_CUT_COUNT_MAX] = {};
	    uint32_t diskFaces[POP_CUT_COUNT_MAX] = {};
	    if (!read(diskPoints, sizeof(diskPoints)) ||
		!read(diskFaces, sizeof(diskFaces)))
		goto chunk_read_failed;
	    for (uint32_t c = 0; c < POP_CUT_COUNT_MAX; ++c) {
		if (diskPoints[c] != info.cuts[c].point_count ||
		    diskFaces[c] != info.cuts[c].face_count)
		    goto chunk_read_failed;
	    }
	}
	{
	    const uint64_t pointBytes =
		static_cast<uint64_t>(fullPoints) * 3u * sizeof(double);
	    const uint64_t sourceVertexIdBytes =
		static_cast<uint64_t>(fullPoints) * sizeof(uint32_t);
	    const uint64_t indexBytes =
		static_cast<uint64_t>(fullFaces) * 3u * sizeof(uint32_t);
	    const uint64_t normalBytes = hasNormals ?
		static_cast<uint64_t>(fullFaces) * 9u * sizeof(double) : 0;
	    const uint64_t expected = static_cast<uint64_t>(offset) +
		pointBytes + sourceVertexIdBytes + indexBytes + normalBytes;
	    if (expected != recordSize || expected > SIZE_MAX)
		goto chunk_read_failed;
	    const size_t pointOffset = offset;
	    const size_t sourceVertexIdOffset = pointOffset +
		static_cast<size_t>(pointBytes);
	    const size_t indexOffset = sourceVertexIdOffset +
		static_cast<size_t>(sourceVertexIdBytes);
	    const size_t normalOffset = indexOffset +
		static_cast<size_t>(indexBytes);
	    pointStorage.resize(static_cast<size_t>(selected.point_count) * 3);
	    sourceVertexIdStorage.resize(selected.point_count);
	    faceStorage.resize(static_cast<size_t>(selected.face_count) * 3);
	    normalStorage.resize(hasNormals ?
		static_cast<size_t>(selected.face_count) * 9 : 0);
	    for (size_t scalar = 0; scalar < pointStorage.size(); ++scalar) {
		double value = 0.0;
		memcpy(&value, record + pointOffset + scalar * sizeof(value),
		    sizeof(value));
		const int axis = static_cast<int>(scalar % 3);
		if (!std::isfinite(value) || value < info.bmin[axis] ||
		    value > info.bmax[axis])
		    goto chunk_read_failed;
		pointStorage[scalar] = static_cast<fastf_t>(value);
	    }
	    memcpy(sourceVertexIdStorage.data(),
		record + sourceVertexIdOffset,
		sourceVertexIdStorage.size() * sizeof(sourceVertexIdStorage[0]));
	    for (uint32_t sourceVertexId : sourceVertexIdStorage)
		if (static_cast<size_t>(sourceVertexId) >= sourceVertexCount)
		    goto chunk_read_failed;
	    memcpy(faceStorage.data(), record + indexOffset,
		faceStorage.size() * sizeof(faceStorage[0]));
	    for (uint32_t index : faceStorage)
		if (index >= selected.point_count)
		    goto chunk_read_failed;
	    for (size_t scalar = 0; scalar < normalStorage.size(); ++scalar) {
		double value = 0.0;
		memcpy(&value, record + normalOffset +
		    scalar * sizeof(value), sizeof(value));
		if (!std::isfinite(value))
		    goto chunk_read_failed;
		normalStorage[scalar] = static_cast<fastf_t>(value);
	    }
	}
	if (!callback(chunkId, cut,
		reinterpret_cast<const point_t *>(pointStorage.data()),
		selected.point_count, sourceVertexIdStorage.data(),
		sourceVertexIdStorage.size(), faceStorage.data(),
		selected.face_count,
		normalStorage.empty() ? NULL :
		    reinterpret_cast<const vect_t *>(normalStorage.data()),
		normalStorage.empty() ? 0 :
		    static_cast<size_t>(selected.face_count) * 3,
		callbackData)) {
	    cacheDone();
	    return false;
	}
	continue;

chunk_read_failed:
	cacheDone();
	return false;
    }
    cacheDone();
    return true;
}

void
BObolPopState::shrinkMemory(void)
{
    lodTriPoints.clear();
    lodTriPoints.shrink_to_fit();
    lodTriNormals.clear();
    lodTriNormals.shrink_to_fit();
    lodTris.clear();
    lodTris.shrink_to_fit();
    lodTriPointsSnapped.clear();
    lodTriPointsSnapped.shrink_to_fit();
}

static size_t
mesh_lod_saturating_bytes_add(size_t current, size_t count, size_t stride)
{
    if (count && stride > SIZE_MAX / count)
	return SIZE_MAX;
    const size_t amount = count * stride;
    return amount > SIZE_MAX - current ? SIZE_MAX : current + amount;
}

size_t
BObolPopState::residentPrefixBytes(void) const
{
    size_t bytes = 0;
    bytes = mesh_lod_saturating_bytes_add(
	bytes, lodTris.capacity(), sizeof(lodTris[0]));
    bytes = mesh_lod_saturating_bytes_add(
	bytes, lodTriPoints.capacity(), sizeof(lodTriPoints[0]));
    bytes = mesh_lod_saturating_bytes_add(
	bytes, lodTriPointsSnapped.capacity(),
	sizeof(lodTriPointsSnapped[0]));
    bytes = mesh_lod_saturating_bytes_add(
	bytes, lodTriNormals.capacity(), sizeof(lodTriNormals[0]));
    return bytes;
}

size_t
BObolPopState::residentBytes(void) const
{
    size_t bytes = sizeof(*this);
    bytes = mesh_lod_saturating_bytes_add(
	bytes, triIndexMap.capacity(), sizeof(triIndexMap[0]));
    bytes = mesh_lod_saturating_bytes_add(
	bytes, vertexTriMinCut.capacity(), sizeof(vertexTriMinCut[0]));
    bytes = mesh_lod_saturating_bytes_add(
	bytes, faceActivationCut.capacity(), sizeof(faceActivationCut[0]));
    bytes = mesh_lod_saturating_bytes_add(
	bytes, faceClusterCell.capacity(), sizeof(faceClusterCell[0]));
    bytes = mesh_lod_saturating_bytes_add(
	bytes, cutTriVerts.capacity(), sizeof(cutTriVerts[0]));
    bytes = mesh_lod_saturating_bytes_add(
	bytes, cutTris.capacity(), sizeof(cutTris[0]));
    bytes = mesh_lod_saturating_bytes_add(
	bytes, clusterInfos.capacity(), sizeof(clusterInfos[0]));
    bytes = mesh_lod_saturating_bytes_add(
	bytes, clusterRanges.capacity(), sizeof(clusterRanges[0]));
    bytes = mesh_lod_saturating_bytes_add(
	bytes, chunkInfos.capacity(), sizeof(chunkInfos[0]));
    bytes = mesh_lod_saturating_bytes_add(
	bytes, chunkFaces.capacity(), sizeof(chunkFaces[0]));
    for (const std::vector<uint32_t> &cut : cutTriVerts)
	bytes = mesh_lod_saturating_bytes_add(
	    bytes, cut.capacity(), sizeof(cut[0]));
    for (const std::vector<uint32_t> &cut : cutTris)
	bytes = mesh_lod_saturating_bytes_add(
	    bytes, cut.capacity(), sizeof(cut[0]));
    for (const std::vector<uint32_t> &chunk : chunkFaces) {
	bytes = mesh_lod_saturating_bytes_add(
	    bytes, chunk.capacity(), sizeof(chunk[0]));
	}
	bytes = mesh_lod_saturating_bytes_add(bytes, liveSpatialChunkBytes, 1);
    const size_t prefix = residentPrefixBytes();
    return prefix > SIZE_MAX - bytes ? SIZE_MAX : bytes + prefix;
}

void
BObolPopState::triPopTrim(int cut, bool materializeSnapped)
{
    size_t keepVertexCount = 0;
    size_t keepFaceCount = 0;
    for (size_t cutIndex = 0; cutIndex <= static_cast<size_t>(cut);
	 ++cutIndex) {
	keepVertexCount += cutVertexCount[cutIndex];
	keepFaceCount += cutTriangleCount[cutIndex];
    }

    lodTriPoints.resize(keepVertexCount * 3);
    lodTriPoints.shrink_to_fit();
    lodTriNormals.resize(keepFaceCount * 3 * 3);
    lodTriNormals.shrink_to_fit();
    lodTris.resize(keepFaceCount * 3);
    lodTris.shrink_to_fit();

    if (materializeSnapped)
	updateSnappedPoints(cut);
    else
	lodTriPointsSnapped.clear();
}

void
BObolPopState::hierarchyInfo(struct BObolMeshLodHierarchyInfo *info) const
{
    if (!info)
	return;
    info->min_cut = minPopCut;
    const int availableMaxCut = maximumAvailableCut();
    info->max_cut = availableMaxCut;
    info->resident_cut = currCut;
    info->cut_count = static_cast<uint32_t>(availableMaxCut + 1);
    info->has_normals = hasNormals ? 1 : 0;
    info->shaded_cull_backfaces = shadedCullBackfaces ? 1 : 0;
    VSET(info->quantization_min, minx, miny, minz);
    VSET(info->quantization_max, maxx, maxy, maxz);
    info->cluster_grid_resolution = clusterInfos.empty() ? 0 :
	BOBOL_MESH_LOD_CLUSTER_GRID_RESOLUTION;
    info->cluster_count = static_cast<uint32_t>(clusterInfos.size());
    info->clusters = clusterInfos.empty() ? NULL : clusterInfos.data();
    info->chunk_count = static_cast<uint32_t>(chunkInfos.size());
    info->chunks = chunkInfos.empty() ? NULL : chunkInfos.data();
    info->oriented_bounds_valid = orientedBoundsValid ? 1 : 0;
    if (orientedBoundsValid)
	for (size_t corner = 0; corner < 8; ++corner)
	    VMOVE(info->oriented_bounds[corner], orientedBounds[corner]);
    uint64_t points = 0;
    uint64_t faces = 0;
    for (uint32_t cut = 0; cut <= static_cast<uint32_t>(availableMaxCut);
	 ++cut) {
	points += static_cast<uint64_t>(cutVertexCount[cut]);
	faces += static_cast<uint64_t>(cutTriangleCount[cut]);
	struct BObolMeshLodCutInfo &cutInfo = info->cuts[cut];
	cutInfo.point_count = points;
	cutInfo.face_count = faces;
	uint64_t bytes = points > UINT64_MAX / sizeof(point_t) ? UINT64_MAX :
	    points * sizeof(point_t);
	const uint64_t indexBytes = faces >
	    UINT64_MAX / (3 * sizeof(uint32_t)) ? UINT64_MAX :
	    faces * 3 * sizeof(uint32_t);
	bytes = indexBytes > UINT64_MAX - bytes ? UINT64_MAX :
	    bytes + indexBytes;
	if (hasNormals) {
	    const uint64_t normalBytes = faces >
		UINT64_MAX / (3 * sizeof(vect_t)) ? UINT64_MAX :
		faces * 3 * sizeof(vect_t);
	    bytes = normalBytes > UINT64_MAX - bytes ? UINT64_MAX :
		bytes + normalBytes;
	}
	cutInfo.resident_bytes = bytes;
	cutInfo.object_error = cuts[cut].objectError;
	for (int axis = 0; axis < 3; ++axis)
	    cutInfo.quantization_bits[axis] = cuts[cut].bits[axis];
	cutInfo.exact = !sourceLimitedPrefix &&
	    cut == static_cast<uint32_t>(maxPopCut) ? 1 : 0;
    }
}

bool
BObolPopState::setCut(int cut, bool materializeSnapped)
{
    cut = std::max(minPopCut, std::min(maximumAvailableCut(), cut));

    if (cut == currCut && !forceUpdate) {
	if (materializeSnapped && lodTriPointsSnapped.empty() &&
	    !lodTriPoints.empty())
	    updateSnappedPoints(cut);
	return true;
    }

    if (forceUpdate) {
	forceUpdate = false;
	mesh_lod_active_data_clear(lod);
	shrinkMemory();
	currCut = -1;
	return setCut(cut, materializeSnapped);
    }

    if (cut > currCut && cut <= maxPopCut) {
	if (!lodTriPoints.size()) {
	    if (!triPopLoad(-1, cut, materializeSnapped))
		return false;
	} else if (!triPopLoad(currCut, cut, materializeSnapped)) {
	    return false;
	}
	/* A retained exact-coordinate load may be followed by a snapped-display
	 * request at the same or a higher cut.  Populate that derived array on demand
	 * without reopening any cache chunks. */
	if (materializeSnapped && lodTriPointsSnapped.empty())
	    updateSnappedPoints(cut);
    }

    if (cut < currCut && cut <= maxPopCut &&
	currCut <= maxPopCut) {
	if (!lodTriPoints.size()) {
	    if (!triPopLoad(-1, cut, materializeSnapped))
		return false;
	} else {
	    triPopTrim(cut, materializeSnapped);
	}
    }

    currCut = cut;
    return true;
}

bool
BObolPopState::cacheWrite(const char *component, std::stringstream &stream)
{
    std::string buffer = stream.str();
    return cacheWriteData(component, buffer.data(), buffer.size());
}

bool
BObolPopState::cacheWriteData(const char *component, const void *data,
			      size_t size)
{
    if (!component || !data || !size)
	return false;
    char keystr[64] = {0};
    if (!cacheComponentKey(keystr, sizeof(keystr), component))
	return false;
    /* Keep a true-cold multi-gigabyte cache build bounded.  LMDB holds dirty
     * copy-on-write pages for the lifetime of a transaction; retaining every
     * chunk until the hierarchy completes can exceed the display process's
     * address-space budget even though every individual record fits.  Records
     * are immutable and CACHE_POP_MAX_CUT is committed last, so no reader can
     * discover this partial generation through the name map. */
    if (bobol_transaction_fault_requested(
	    BObolTransactionFaultPoint::DURABLE_CACHE_WRITE))
	return false;
    if (this->batchWriteTxn) {
	const size_t written = bu_cache_write(const_cast<void *>(data), size,
	    keystr, context->i->lodCache, &this->activeWriteTxn);
	if (written != size || !this->activeWriteTxn) {
	    bu_cache_write_abort(&this->activeWriteTxn);
	    return false;
	}
	return true;
    }
    struct bu_cache_txn *transaction = NULL;
    const size_t written = bu_cache_write(const_cast<void *>(data), size,
	keystr, context->i->lodCache, &transaction);
    if (written != size || !transaction) {
	bu_cache_write_abort(&transaction);
	return false;
    }
    if (bobol_transaction_fault_requested(
	    BObolTransactionFaultPoint::DURABLE_CACHE_COMMIT)) {
	bu_cache_write_abort(&transaction);
	return false;
    }
    return bu_cache_write_commit(context->i->lodCache, &transaction) ==
	BRLCAD_OK;
}

bool
BObolPopState::cacheWriteSpatialData(const char *component, const void *data,
				    size_t size)
{
    if (!component || !data || !size || !context || !context->i ||
	!context->i->lodCache)
	return false;
    char keystr[64] = {0};
    if (!cacheComponentKey(keystr, sizeof(keystr), component))
	return false;
    if (bobol_transaction_fault_requested(
	    BObolTransactionFaultPoint::DURABLE_CACHE_WRITE)) {
	abortSpatialWrites();
	return false;
    }
    const size_t written = bu_cache_write(const_cast<void *>(data), size,
	keystr, context->i->lodCache, &spatialWriteTxn);
    if (written != size || !spatialWriteTxn) {
	abortSpatialWrites();
	return false;
    }
    spatialWriteBytes = size > SIZE_MAX - spatialWriteBytes ?
	SIZE_MAX : spatialWriteBytes + size;
    return spatialWriteBytes <
	BOBOL_MESH_LOD_SPATIAL_WRITE_TRANSACTION_BYTES ||
	flushSpatialWrites();
}

bool
BObolPopState::flushSpatialWrites(void)
{
    if (!spatialWriteTxn) {
	spatialWriteBytes = 0;
	return true;
    }
    if (bobol_transaction_fault_requested(
	    BObolTransactionFaultPoint::DURABLE_CACHE_COMMIT)) {
	abortSpatialWrites();
	return false;
    }
    const int committed = bu_cache_write_commit(
	context->i->lodCache, &spatialWriteTxn);
    spatialWriteBytes = 0;
    return committed == BRLCAD_OK;
}

void
BObolPopState::abortSpatialWrites(void)
{
    if (spatialWriteTxn)
	bu_cache_write_abort(&spatialWriteTxn);
    spatialWriteBytes = 0;
}

void
BObolPopState::initializeCacheKeyPrefix(void)
{
    cacheKeyPrefixLength = 0;
    const std::to_chars_result converted =
	std::to_chars(cacheKeyPrefix,
	    cacheKeyPrefix + sizeof(cacheKeyPrefix) - 2, hash);
    if (converted.ec != std::errc())
	return;
    *converted.ptr = ':';
    cacheKeyPrefixLength =
	static_cast<size_t>(converted.ptr - cacheKeyPrefix) + 1;
    cacheKeyPrefix[cacheKeyPrefixLength] = '\0';
}

bool
BObolPopState::cacheComponentKey(char *buffer, size_t bufferSize,
				 const char *component) const
{
    if (!buffer || !component || !cacheKeyPrefixLength)
	return false;
    const size_t componentLength = strlen(component);
    if (cacheKeyPrefixLength >= bufferSize ||
	componentLength >= bufferSize - cacheKeyPrefixLength)
	return false;
    memcpy(buffer, cacheKeyPrefix, cacheKeyPrefixLength);
    memcpy(buffer + cacheKeyPrefixLength, component, componentLength + 1);
    return true;
}

size_t
BObolPopState::cacheGet(void **data, const char *component)
{
    if (context && context->i && context->i->accessMutex &&
	!readLock.owns_lock())
	readLock =
	    std::shared_lock<std::shared_mutex>(*context->i->accessMutex);
    char keystr[64] = {0};
    if (!cacheComponentKey(keystr, sizeof(keystr), component))
	return 0;
    return bu_cache_get(data, keystr, context->i->lodCache,
	&readTxn);
}

void
BObolPopState::cacheDone(void)
{
    bu_cache_get_done(&readTxn);
    if (readLock.owns_lock())
	readLock.unlock();
}

static bool
mesh_lod_chunk_append(std::vector<unsigned char> &bytes,
	const void *data, size_t size)
{
    if (!data || !size || size > SIZE_MAX - bytes.size())
	return false;
    const size_t offset = bytes.size();
    bytes.resize(offset + size);
    memcpy(bytes.data() + offset, data, size);
    return true;
}

static bool
mesh_lod_chunk_append_vectors(std::vector<unsigned char> &bytes,
	const std::vector<fastf_t> &values)
{
    if (values.size() % ELEMENTS_PER_VECT ||
	values.size() > SIZE_MAX / sizeof(double))
	return false;
    const size_t byteCount = values.size() * sizeof(double);
    if (byteCount > SIZE_MAX - bytes.size())
	return false;
    const size_t offset = bytes.size();
    bytes.resize(offset + byteCount);
    unsigned char *destination = bytes.data() + offset;
    for (size_t value = 0; value < values.size();
	 value += ELEMENTS_PER_VECT) {
	const double vector[ELEMENTS_PER_VECT] = {
	    static_cast<double>(values[value + X]),
	    static_cast<double>(values[value + Y]),
	    static_cast<double>(values[value + Z])
	};
	memcpy(destination + value * sizeof(double), vector,
	    sizeof(vector));
    }
    return true;
}

bool
BObolPopState::cacheSpatialLeaves(void)
{
    constexpr size_t cellCount = BOBOL_MESH_LOD_CLUSTER_COUNT;
    constexpr size_t leafFaceCount = BOBOL_MESH_LOD_CHUNK_FACE_TARGET;
	constexpr size_t seedFaceCount =
	BOBOL_MESH_LOD_SPATIAL_SEED_FACE_TARGET;
    if (!hasSerializedSource || !faceCount || !leafFaceCount ||
	faceCount > UINT32_MAX || !cutCount)
	return false;
    const int64_t started = bu_gettime();
    reportProgress(BOBOL_LOD_PRODUCER_STAGE_FACE_CLASSIFICATION, 0,
	static_cast<uint64_t>(faceCount));
    BObolBoundedParallelExecutor spatialWorkers(
	BOBOL_MESH_LOD_SPATIAL_CLASSIFICATION_MAX_WORKERS);

    std::array<FILE *, cellCount> spools = {};
    const auto closeSpools = [&spools]() {
	for (FILE *spool : spools)
	    if (spool)
		fclose(spool);
    };
    const auto fail = [this, &closeSpools]() {
	closeSpools();
	abortSpatialWrites();
	return false;
    };

    BObolPopSourceReader reader(*this);
    chunkInfos.clear();
    memset(cutVertexCount, 0, sizeof(cutVertexCount));
    memset(cutTriangleCount, 0, sizeof(cutTriangleCount));
    int firstCut = -1;
    std::vector<BObolSpatialFaceDisk> records;
    records.reserve(leafFaceCount);
    uint64_t spatialPageTotal = 0;

    struct SpatialPageWork {
	uint32_t chunkId = 0;
	std::vector<uint32_t> sourceFaces;
	std::vector<uint8_t> activationCuts;
	BObolPreparedMeshLodChunk prepared;
	bool ready = false;
    };

    const auto makePageWork = [this](
	const std::vector<BObolSpatialFaceDisk> &pageRecords,
	uint32_t chunkId, SpatialPageWork &work) {
	if (pageRecords.empty())
	    return false;
	work.chunkId = chunkId;
	work.sourceFaces.reserve(pageRecords.size());
	work.activationCuts.reserve(pageRecords.size());
	for (const BObolSpatialFaceDisk &entry : pageRecords) {
	    if (entry.sourceFace >= faceCount ||
		entry.activationCut >= cutCount || entry.reserved[0] ||
		entry.reserved[1] || entry.reserved[2])
		return false;
	    work.sourceFaces.push_back(entry.sourceFace);
	    work.activationCuts.push_back(entry.activationCut);
	}
	return true;
    };

    const auto publishPage = [this, &firstCut,
	&spatialPageTotal](SpatialPageWork &work) {
	if (!work.ready || work.prepared.info.chunk_id != chunkInfos.size())
	    return false;
	chunkInfos.push_back(work.prepared.info);
	if (!publishChunk(std::move(work.prepared)))
	    return false;
	const BObolMeshLodChunkInfo &cached = chunkInfos.back();
	uint32_t priorPoints = 0;
	uint32_t priorFaces = 0;
	for (uint32_t cut = 0; cut < cutCount; ++cut) {
	    const BObolMeshLodChunkCutInfo &current = cached.cuts[cut];
	    if (current.point_count < priorPoints ||
		current.face_count < priorFaces ||
		cutVertexCount[cut] > SIZE_MAX -
		(current.point_count - priorPoints) ||
		cutTriangleCount[cut] > SIZE_MAX -
		(current.face_count - priorFaces))
		return false;
	    cutVertexCount[cut] += current.point_count - priorPoints;
	    cutTriangleCount[cut] += current.face_count - priorFaces;
	    priorPoints = current.point_count;
	    priorFaces = current.face_count;
	}
	firstCut = firstCut < 0 ? cached.min_cut :
	    std::min(firstCut, cached.min_cut);
	reportProgress(BOBOL_LOD_PRODUCER_STAGE_SPATIAL_CONSTRUCTION,
	    static_cast<uint64_t>(chunkInfos.size()), spatialPageTotal);
	return true;
    };

    const auto prepareWave = [this, &publishPage, &spatialWorkers](
	std::vector<SpatialPageWork> &wave) {
	if (wave.empty())
	    return true;
	const size_t workerCount = std::min<size_t>(wave.size(),
	    std::min<size_t>(BOBOL_MESH_LOD_SPATIAL_PAGE_MAX_WORKERS,
		std::max<size_t>(1, bu_avail_cpus())));
	const auto prepareAt = [this, &wave](size_t index) {
	    try {
		SpatialPageWork &work = wave[index];
		work.ready = prepareChunk(work.chunkId, work.sourceFaces,
		    work.activationCuts, work.prepared);
	    } catch (const std::bad_alloc &) {
		wave[index].ready = false;
	    }
	};
	if (workerCount == 1) {
	    for (size_t index = 0; index < wave.size(); ++index)
		prepareAt(index);
	} else {
	    try {
		spatialWorkers.run(wave.size(), prepareAt);
	    } catch (const std::exception &) {
		return false;
	    }
	}
	for (SpatialPageWork &work : wave)
	    if (!publishPage(work))
		return false;
	return true;
    };

    const auto cachePage = [this, &records, &makePageWork, &prepareWave]() {
	if (records.empty() || chunkInfos.size() >= UINT32_MAX)
	    return false;
	std::vector<SpatialPageWork> wave(1);
	if (!makePageWork(records, static_cast<uint32_t>(chunkInfos.size()),
		wave.front()))
	    return false;
	return prepareWave(wave);
    };

    const auto constrainedPreview = [this, &closeSpools, started, &firstCut]() {
	closeSpools();
	abortSpatialWrites();
	minPopCut = firstCut;
	spatialLeafCache = true;
	sourceLimitedPrefix = true;
	sourceLimitedCut = maxPopCut;
	if (getenv("BOBOL_DRAW_TIMING"))
	    bu_log("[obol-timing] spatial PoP constrained preview: "
		   "%8.1f ms (%zu pages, %zu bytes)\n",
		   (bu_gettime() - started) / 1000.0, chunkInfos.size(),
		   liveSpatialChunkBytes);
	return true;
    };

    /* Materialize one bounded source-order page before the complete spatial
     * scan.  This only seeds the resumable spatial cache: a local page cannot
     * represent the whole source and is therefore never a presentation. */
    uint32_t firstUnclassifiedFace = 0;
    for (; firstUnclassifiedFace < faceCount &&
	 records.size() < seedFaceCount; ++firstUnclassifiedFace) {
	if ((firstUnclassifiedFace & BOBOL_MESH_LOD_CANCELLATION_POLL_MASK) == 0) {
	    reportProgress(BOBOL_LOD_PRODUCER_STAGE_FACE_CLASSIFICATION,
		static_cast<uint64_t>(firstUnclassifiedFace),
		static_cast<uint64_t>(faceCount));
	    if (generationCancelled())
		return fail();
	}
	uint8_t activation = UINT8_MAX;
	uint16_t cell = UINT16_MAX;
	if (!classifySpatialFace(reader, firstUnclassifiedFace, activation, cell))
	    continue;
	if (cell >= cellCount || activation >= cutCount)
	    return fail();
	records.push_back({firstUnclassifiedFace, activation, {0, 0, 0}});
    }
    if (records.empty() || !cachePage())
	return fail();
    reportProgress(BOBOL_LOD_PRODUCER_STAGE_FACE_CLASSIFICATION,
	static_cast<uint64_t>(firstUnclassifiedFace),
	static_cast<uint64_t>(faceCount));
    minPopCut = firstCut;
    spatialLeafCache = true;
    if (spatialPublicationLimited)
	return constrainedPreview();

    /* The spool is bounded to one fixed-width record per valid face and is
     * anonymous: it cannot become another persistent cache format or leave
     * a test-directory artifact.  Classification is independent per face;
     * merge each bounded parallel batch in source order so cache contents do
     * not depend on scheduling.  Grouping writes by cell also avoids one
     * stdio call per source triangle. */
    std::vector<uint8_t> batchActivations;
    std::vector<uint16_t> batchCells;
    std::array<std::vector<BObolSpatialFaceDisk>, cellCount>
	batchCellRecords;
    std::array<uint64_t, cellCount> spooledFaceCounts = {};
    for (uint32_t batchBegin = firstUnclassifiedFace;
	 batchBegin < faceCount;) {
	const uint32_t batchEnd = static_cast<uint32_t>(std::min<uint64_t>(
	    faceCount, static_cast<uint64_t>(batchBegin) +
		BOBOL_MESH_LOD_SPATIAL_CLASSIFICATION_BATCH_FACE_COUNT));
	const size_t batchCount = batchEnd - batchBegin;
	try {
	    batchActivations.assign(batchCount, UINT8_MAX);
	    batchCells.assign(batchCount, UINT16_MAX);
	} catch (const std::bad_alloc &) {
	    return fail();
	}

	std::atomic_bool batchCancelled(false);
	const auto classifyRange = [this, batchBegin, &batchActivations,
		&batchCells, &batchCancelled](size_t begin, size_t end) {
	    BObolPopSourceReader batchReader(*this);
	    for (size_t offset = begin; offset < end; ++offset) {
		if ((offset & BOBOL_MESH_LOD_CANCELLATION_POLL_MASK) == 0 &&
		    generationCancelled()) {
		    batchCancelled.store(true, std::memory_order_relaxed);
		    return;
		}
		uint8_t activation = UINT8_MAX;
		uint16_t cell = UINT16_MAX;
		if (classifySpatialFace(batchReader,
			static_cast<uint32_t>(batchBegin + offset),
			activation, cell)) {
		    batchActivations[offset] = activation;
		    batchCells[offset] = cell;
		}
	    }
	};
	const size_t usefulWorkers = std::max<size_t>(1,
	    (batchCount +
		BOBOL_MESH_LOD_SPATIAL_CLASSIFICATION_FACES_PER_WORKER - 1) /
		BOBOL_MESH_LOD_SPATIAL_CLASSIFICATION_FACES_PER_WORKER);
	const size_t workerCount = std::min<size_t>(
	    BOBOL_MESH_LOD_SPATIAL_CLASSIFICATION_MAX_WORKERS,
	    std::min<size_t>(std::max<size_t>(1, bu_avail_cpus()),
		usefulWorkers));
	if (workerCount == 1) {
	    classifyRange(0, batchCount);
	} else {
	    const size_t workerFaces =
		(batchCount + workerCount - 1) / workerCount;
	    const auto classifyWorker = [workerFaces, batchCount,
		&classifyRange](size_t worker) {
		const size_t begin = worker * workerFaces;
		const size_t end = std::min(batchCount, begin + workerFaces);
		if (begin < end)
		    classifyRange(begin, end);
	    };
	    try {
		spatialWorkers.run(workerCount, classifyWorker);
	    } catch (const std::exception &) {
		return fail();
	    }
	}
	if (batchCancelled.load(std::memory_order_relaxed) ||
	    generationCancelled())
	    return fail();

	for (std::vector<BObolSpatialFaceDisk> &cellRecords :
	     batchCellRecords)
	    cellRecords.clear();
	for (size_t offset = 0; offset < batchCount; ++offset) {
	    const uint8_t activation = batchActivations[offset];
	    const uint16_t cell = batchCells[offset];
	    if (activation == UINT8_MAX && cell == UINT16_MAX)
		continue;
	    if (cell >= cellCount || activation >= cutCount)
		return fail();
	    batchCellRecords[cell].push_back({
		static_cast<uint32_t>(batchBegin + offset), activation,
		{0, 0, 0}
	    });
	}
	for (size_t cell = 0; cell < cellCount; ++cell) {
	    const std::vector<BObolSpatialFaceDisk> &cellRecords =
		batchCellRecords[cell];
	    if (cellRecords.empty())
		continue;
	    if (!spools[cell])
		spools[cell] = tmpfile();
	    if (!spools[cell] || fwrite(cellRecords.data(),
		    sizeof(BObolSpatialFaceDisk), cellRecords.size(),
		    spools[cell]) != cellRecords.size())
		return fail();
	    spooledFaceCounts[cell] +=
		static_cast<uint64_t>(cellRecords.size());
	}
	batchBegin = batchEnd;
	reportProgress(BOBOL_LOD_PRODUCER_STAGE_FACE_CLASSIFICATION,
	    static_cast<uint64_t>(batchEnd), static_cast<uint64_t>(faceCount));
    }
    reportProgress(BOBOL_LOD_PRODUCER_STAGE_FACE_CLASSIFICATION,
	static_cast<uint64_t>(faceCount), static_cast<uint64_t>(faceCount));
    if (getenv("BOBOL_DRAW_TIMING"))
	bu_log("[obol-timing] spatial PoP partition: %8.1f ms "
	       "(faces=%zu)\n", (bu_gettime() - started) / 1000.0,
	       faceCount);

    spatialPageTotal = 1;
    for (uint64_t cellFaces : spooledFaceCounts) {
	if (!cellFaces)
	    continue;
	const uint64_t pages = (cellFaces + leafFaceCount - 1) / leafFaceCount;
	spatialPageTotal = pages > UINT64_MAX - spatialPageTotal ? UINT64_MAX :
	    spatialPageTotal + pages;
    }
    reportProgress(BOBOL_LOD_PRODUCER_STAGE_SPATIAL_CONSTRUCTION,
	static_cast<uint64_t>(chunkInfos.size()), spatialPageTotal);
    std::vector<SpatialPageWork> pageWave;
    pageWave.reserve(BOBOL_MESH_LOD_SPATIAL_PAGE_MAX_WORKERS);
    for (size_t cell = 0; cell < cellCount; ++cell) {
	FILE *spool = spools[cell];
	if (!spool)
	    continue;
	if (fflush(spool) != 0 || fseek(spool, 0, SEEK_SET) != 0)
	    return fail();
	for (;;) {
	    records.clear();
	    BObolSpatialFaceDisk record = {};
	    while (records.size() < leafFaceCount &&
		   fread(&record, sizeof(record), 1, spool) == 1) {
		records.push_back(record);
	    }
	    if (ferror(spool))
		return fail();
	    if (records.empty())
		break;
	    if (chunkInfos.size() + pageWave.size() >= UINT32_MAX)
		return fail();
	    pageWave.emplace_back();
	    if (!makePageWork(records, static_cast<uint32_t>(
		    chunkInfos.size() + pageWave.size() - 1u),
		    pageWave.back()))
		return fail();
	    if (pageWave.size() ==
		    BOBOL_MESH_LOD_SPATIAL_PAGE_MAX_WORKERS) {
		if (!prepareWave(pageWave))
		    return fail();
		pageWave.clear();
		if (spatialPublicationLimited)
		    return constrainedPreview();
	    }
	}
    }
    if (!pageWave.empty()) {
	if (!prepareWave(pageWave))
	    return fail();
	if (spatialPublicationLimited)
	    return constrainedPreview();
    }
    closeSpools();
    if (chunkInfos.empty() || firstCut < 0) {
	abortSpatialWrites();
	return false;
    }
    if (!flushSpatialWrites())
	return false;
    minPopCut = firstCut;
    spatialLeafCache = true;
    const bool metadataCached = cacheChunkMetadata();
    if (metadataCached)
	reportProgress(BOBOL_LOD_PRODUCER_STAGE_SPATIAL_CONSTRUCTION,
	    spatialPageTotal, spatialPageTotal);
    if (metadataCached && getenv("BOBOL_DRAW_TIMING"))
	bu_log("[obol-timing] spatial PoP pages:     %8.1f ms "
	       "(%zu pages)\n", (bu_gettime() - started) / 1000.0,
	       chunkInfos.size());
    return metadataCached;
}

bool
BObolPopState::prepareChunk(uint32_t chunkId,
	const std::vector<uint32_t> &sourceFaces,
	const std::vector<uint8_t> &activationCuts,
	BObolPreparedMeshLodChunk &prepared) const
{
    if (sourceFaces.empty() ||
	sourceFaces.size() != activationCuts.size())
	return false;

    /* Chunk serialization is deliberately local.  Allocating a vertex-sized
     * lookup table here defeated spatial paging for a large source mesh: a
     * 14M-point BoT paid the table cost even while writing a 64K-face leaf.
     * The source id is only an implementation detail of this one record, so
     * retain it in a bounded leaf map instead. */
    struct LocalVertexState {
	uint32_t localIndex;
	uint8_t activationCut;
    };
    std::unordered_map<uint32_t, LocalVertexState> localVertices;
    std::vector<uint32_t> touchedVertices;
    std::array<std::vector<uint32_t>, POP_CUT_COUNT_MAX> cutVertices;
    std::array<std::vector<uint32_t>, POP_CUT_COUNT_MAX> chunkCutFaces;
    /* Spatial membership deliberately reorders source faces.  A sequential
     * reader would decode a 16K-face block for almost every lookup, so keep
     * both face and point access direct and bounded to the requested records. */
    BObolPopSourceReader reader(*this, BObolPopPointAccess::Indexed,
	BObolPopFaceAccess::Indexed);

	BObolMeshLodChunkInfo info = {};
	info.chunk_id = chunkId;
	info.min_cut = maxPopCut;
	info.max_cut = maxPopCut;
	for (std::vector<uint32_t> &values : cutVertices)
	    values.clear();
	for (std::vector<uint32_t> &values : chunkCutFaces)
	    values.clear();
	touchedVertices.clear();
	localVertices.clear();
	/* A manifold 64K-face leaf normally has fewer than three unique points
	 * per face.  Reserving this bounded upper limit avoids repeated hash-table
	 * growth without reserving against the full authored mesh. */
	if (sourceFaces.size() > SIZE_MAX / 3)
	    return false;
	const size_t leafVertexLimit = sourceFaces.size() * 3;
	if (leafVertexLimit > localVertices.max_size())
	    return false;
	localVertices.reserve(leafVertexLimit);

	for (size_t faceIndex = 0; faceIndex < sourceFaces.size(); ++faceIndex) {
	    if ((faceIndex & BOBOL_MESH_LOD_CANCELLATION_POLL_MASK) == 0 &&
		generationCancelled())
		return false;
	    const uint32_t sourceFace = sourceFaces[faceIndex];
	    if (sourceFace >= faceCount)
		return false;
	    const uint8_t activation = activationCuts[faceIndex];
	    if (activation >= cutCount)
		return false;
	    info.min_cut = std::min(info.min_cut,
		static_cast<int>(activation));
	    chunkCutFaces[activation].push_back(sourceFace);
	    int face[3] = {};
	    if (!reader.face(sourceFace, face))
		return false;
	    for (size_t corner = 0; corner < 3; ++corner) {
		const int vertex = face[corner];
		if (vertex < 0 || static_cast<size_t>(vertex) >= vertexCount)
		    return false;
		const uint32_t sourceVertex = static_cast<uint32_t>(vertex);
		auto inserted = localVertices.emplace(sourceVertex,
		    LocalVertexState{UINT32_MAX, activation});
		if (inserted.second) {
		    touchedVertices.push_back(sourceVertex);
		} else {
		    inserted.first->second.activationCut = std::min(
			inserted.first->second.activationCut, activation);
		}
	    }
	}
	for (uint32_t sourceVertex : touchedVertices) {
	    const auto found = localVertices.find(sourceVertex);
	    if (found == localVertices.end() ||
		found->second.activationCut >= cutCount)
		return false;
	    cutVertices[found->second.activationCut].push_back(sourceVertex);
	}

	uint64_t cumulativePoints = 0;
	uint64_t cumulativeFaces = 0;
	uint32_t nextLocalVertex = 0;
	for (uint32_t cut = 0; cut < cutCount; ++cut) {
	    for (uint32_t sourceVertex : cutVertices[cut]) {
		auto found = localVertices.find(sourceVertex);
		if (found == localVertices.end() ||
		    found->second.localIndex != UINT32_MAX)
		    return false;
		found->second.localIndex = nextLocalVertex++;
	    }
	    cumulativePoints += cutVertices[cut].size();
	    cumulativeFaces += chunkCutFaces[cut].size();
	    if (cumulativePoints > UINT32_MAX || cumulativeFaces > UINT32_MAX)
		return false;
	    BObolMeshLodChunkCutInfo &cutInfo = info.cuts[cut];
	    cutInfo.point_count = static_cast<uint32_t>(cumulativePoints);
	    cutInfo.face_count = static_cast<uint32_t>(cumulativeFaces);
	    uint64_t bytes = cumulativePoints * 3u * sizeof(float) +
		cumulativePoints * sizeof(uint32_t) +
		cumulativeFaces * 3u * sizeof(uint32_t);
	    if (hasNormals)
		bytes += cumulativeFaces * 9u * sizeof(float);
	    cutInfo.resident_bytes = bytes;
	}
	if (!cumulativePoints || !cumulativeFaces ||
	    cumulativePoints != touchedVertices.size() ||
	    cumulativeFaces != sourceFaces.size())
	    return false;

	/* Decode each source record once into the page's cumulative PoP order.
	 * These same validated arrays supply bounds, fixed-width persistence, and
	 * the optional live callback.  The former three independent passes were
	 * the dominant serial cost after spatial classification was parallelized. */
	std::vector<fastf_t> pagePoints;
	std::vector<uint32_t> pageSourceVertexIds;
	std::vector<uint32_t> pageFaces;
	std::vector<fastf_t> pageNormals;
	if (cumulativePoints > SIZE_MAX / 3u ||
	    cumulativeFaces > SIZE_MAX / 3u ||
	    (hasNormals && cumulativeFaces > SIZE_MAX / 9u))
	    return false;
	try {
	    pagePoints.reserve(static_cast<size_t>(cumulativePoints) * 3u);
	    pageSourceVertexIds.reserve(static_cast<size_t>(cumulativePoints));
	    pageFaces.reserve(static_cast<size_t>(cumulativeFaces) * 3u);
	    if (hasNormals)
		pageNormals.reserve(static_cast<size_t>(cumulativeFaces) * 9u);
	} catch (const std::bad_alloc &) {
	    return false;
	}
	double pageMinimum[3] = {
	    std::numeric_limits<double>::infinity(),
	    std::numeric_limits<double>::infinity(),
	    std::numeric_limits<double>::infinity()
	};
	double pageMaximum[3] = {
	    -std::numeric_limits<double>::infinity(),
	    -std::numeric_limits<double>::infinity(),
	    -std::numeric_limits<double>::infinity()
	};
	for (uint32_t cut = 0; cut < cutCount; ++cut) {
	    for (uint32_t sourceVertex : cutVertices[cut]) {
		point_t point;
		if (!reader.point(sourceVertex, point))
		    return false;
		pageSourceVertexIds.push_back(sourceVertex);
		for (size_t axis = 0; axis < 3; ++axis) {
		    pageMinimum[axis] = std::min(pageMinimum[axis],
			static_cast<double>(point[axis]));
		    pageMaximum[axis] = std::max(pageMaximum[axis],
			static_cast<double>(point[axis]));
		    pagePoints.push_back(point[axis]);
		}
	    }
	}
	if (!std::isfinite(pageMinimum[X]) ||
	    !std::isfinite(pageMaximum[X]))
	    return false;
	VSET(info.bmin, pageMinimum[X], pageMinimum[Y], pageMinimum[Z]);
	VSET(info.bmax, pageMaximum[X], pageMaximum[Y], pageMaximum[Z]);

	for (uint32_t cut = 0; cut < cutCount; ++cut) {
	    for (uint32_t sourceFace : chunkCutFaces[cut]) {
		int face[3] = {};
		if (!reader.face(sourceFace, face))
		    return false;
		for (size_t corner = 0; corner < 3; ++corner) {
		    const auto localVertex = localVertices.find(
			static_cast<uint32_t>(face[corner]));
		    if (localVertex == localVertices.end() ||
			localVertex->second.localIndex >= cumulativePoints)
			return false;
		    pageFaces.push_back(localVertex->second.localIndex);
		}
		if (hasNormals) {
		    if (!normalArray)
			return false;
		    for (size_t corner = 0; corner < 3; ++corner) {
			vect_t normal;
			if (!reader.normal(sourceFace, corner, normal))
			    return false;
			pageNormals.push_back(normal[X]);
			pageNormals.push_back(normal[Y]);
			pageNormals.push_back(normal[Z]);
		    }
		}
	    }
	}
	if (pagePoints.size() != static_cast<size_t>(cumulativePoints) * 3u ||
	    pageSourceVertexIds.size() !=
		static_cast<size_t>(cumulativePoints) ||
	    pageFaces.size() != static_cast<size_t>(cumulativeFaces) * 3u ||
	    (hasNormals && pageNormals.size() !=
		static_cast<size_t>(cumulativeFaces) * 9u))
	    return false;

	/* Fixed-width record.  Header size is deliberately a multiple of eight:
	 * cache readers may validate/copy the IEEE doubles without relying on
	 * compiler packing or size_t width. */
	std::vector<unsigned char> bytes;
	const uint64_t pointScalarCount = cumulativePoints * 3u;
	const uint64_t indexCount = cumulativeFaces * 3u;
	const uint64_t normalScalarCount = hasNormals ? cumulativeFaces * 9u : 0;
	const uint64_t expected = 88u +
	    static_cast<uint64_t>(POP_CUT_COUNT_MAX) * 2u * sizeof(uint32_t) +
	    pointScalarCount * sizeof(double) +
	    cumulativePoints * sizeof(uint32_t) +
	    indexCount * sizeof(uint32_t) +
	    normalScalarCount * sizeof(double);
	if (expected > SIZE_MAX)
	    return false;
	bytes.reserve(static_cast<size_t>(expected));
	const uint32_t diskVersion = 2;
	const uint32_t diskChunk = chunkId;
	const uint32_t diskCutCount = cutCount;
	const uint32_t diskFlags = hasNormals ? 1u : 0u;
	const uint32_t diskPointCount = static_cast<uint32_t>(cumulativePoints);
	const uint32_t diskFaceCount = static_cast<uint32_t>(cumulativeFaces);
	if (vertexCount > UINT32_MAX)
	    return false;
	const uint32_t diskSourceVertexCount =
	    static_cast<uint32_t>(vertexCount);
	const uint32_t reserved = 0;
	const double bounds[6] = {
	    static_cast<double>(info.bmin[X]),
	    static_cast<double>(info.bmin[Y]),
	    static_cast<double>(info.bmin[Z]),
	    static_cast<double>(info.bmax[X]),
	    static_cast<double>(info.bmax[Y]),
	    static_cast<double>(info.bmax[Z])
	};
	if (!mesh_lod_chunk_append(bytes, meshLodChunkMagic,
		sizeof(meshLodChunkMagic)) ||
	    !mesh_lod_chunk_append(bytes, &diskVersion, sizeof(diskVersion)) ||
	    !mesh_lod_chunk_append(bytes, &diskChunk, sizeof(diskChunk)) ||
	    !mesh_lod_chunk_append(bytes, &diskCutCount, sizeof(diskCutCount)) ||
	    !mesh_lod_chunk_append(bytes, &diskFlags, sizeof(diskFlags)) ||
	    !mesh_lod_chunk_append(bytes, &diskPointCount,
		sizeof(diskPointCount)) ||
	    !mesh_lod_chunk_append(bytes, &diskFaceCount,
		sizeof(diskFaceCount)) ||
	    !mesh_lod_chunk_append(bytes, &diskSourceVertexCount,
		sizeof(diskSourceVertexCount)) ||
	    !mesh_lod_chunk_append(bytes, &reserved, sizeof(reserved)) ||
	    !mesh_lod_chunk_append(bytes, bounds, sizeof(bounds)))
	    return false;
	for (uint32_t cut = 0; cut < POP_CUT_COUNT_MAX; ++cut) {
	    const uint32_t value = info.cuts[cut].point_count;
	    if (!mesh_lod_chunk_append(bytes, &value, sizeof(value)))
		return false;
	}
	for (uint32_t cut = 0; cut < POP_CUT_COUNT_MAX; ++cut) {
	    const uint32_t value = info.cuts[cut].face_count;
	    if (!mesh_lod_chunk_append(bytes, &value, sizeof(value)))
		return false;
	}
	if (!mesh_lod_chunk_append_vectors(bytes, pagePoints))
	    return false;
	if (!mesh_lod_chunk_append(bytes, pageSourceVertexIds.data(),
		pageSourceVertexIds.size() * sizeof(pageSourceVertexIds[0])))
	    return false;
	if (!mesh_lod_chunk_append(bytes, pageFaces.data(),
		pageFaces.size() * sizeof(uint32_t)))
	    return false;
	if (!pageNormals.empty() &&
	    !mesh_lod_chunk_append_vectors(bytes, pageNormals))
	    return false;
	if (bytes.size() != expected)
	    return false;

    prepared.info = info;
    prepared.points = std::move(pagePoints);
    prepared.sourceVertexIds = std::move(pageSourceVertexIds);
    prepared.faces = std::move(pageFaces);
    prepared.normals = std::move(pageNormals);
    prepared.bytes = std::move(bytes);
    return true;
}

bool
BObolPopState::publishChunk(BObolPreparedMeshLodChunk &&prepared)
{
    const uint32_t diskChunk = prepared.info.chunk_id;
    const size_t pagePointCount = prepared.points.size() / 3u;
    const size_t pageFaceCount = prepared.faces.size() / 3u;
    if (!pagePointCount || !pageFaceCount || prepared.points.size() % 3u ||
	prepared.sourceVertexIds.size() != pagePointCount ||
	prepared.faces.size() % 3u ||
	(hasNormals && prepared.normals.size() != pageFaceCount * 9u) ||
	prepared.bytes.empty())
	return false;

    char component[32] = {0};
    snprintf(component, sizeof(component), "%s%08x",
	    CACHE_CHUNK_DATA_PREFIX, diskChunk);
	const char *forceLive = getenv("BOBOL_LOD_SPATIAL_FORCE_LIVE");
	const bool cacheStored = spatialLeafRequested && forceLive &&
	    forceLive[0] ? false :
	    (spatialLeafRequested ?
		cacheWriteSpatialData(component, prepared.bytes.data(),
		    prepared.bytes.size()) :
		cacheWriteData(component, prepared.bytes.data(),
		    prepared.bytes.size()));
	if (!cacheStored) {
	    const size_t liveLimit = mesh_lod_live_spatial_bytes();
	    if (!spatialLeafRequested || prepared.bytes.size() > liveLimit ||
		liveSpatialChunkBytes > liveLimit - prepared.bytes.size())
		return false;
	    try {
		liveSpatialChunks.emplace(diskChunk,
		    std::move(prepared.bytes));
	    } catch (const std::bad_alloc &) {
		return false;
	    }
	    liveSpatialChunkBytes += liveSpatialChunks[diskChunk].size();
	    spatialPublicationLimited = true;
	}

	/* A serialized page may become useful before the complete hierarchy is
	 * durable, but never before its local stream and cumulative counts are
	 * validated and its record is accepted by the bounded cache transaction.
	 * The callback is deliberately page-local: coverage remains the only
	 * whole-object representation until final hierarchy publication. */
	if (spatialPageCallback) {
	    if (generationCancelled())
		return false;

	    struct BObolMeshLodSpatialPage page = {};
	    page.page_id = diskChunk;
	    page.cut = maxPopCut;
	    page.info = prepared.info;
	    page.data.faces = prepared.faces.data();
	    page.data.face_count = pageFaceCount;
	    page.data.points = reinterpret_cast<const point_t *>(
		prepared.points.data());
	    page.data.point_count = pagePointCount;
	    page.data.points_orig = page.data.points;
	    page.data.point_orig_count = page.data.point_count;
	    page.data.source_vertex_ids = prepared.sourceVertexIds.data();
	    page.data.source_vertex_id_count = pagePointCount;
	    page.data.normals = hasNormals ?
		reinterpret_cast<const vect_t *>(prepared.normals.data()) : NULL;
	    page.data.normal_count = hasNormals ? pageFaceCount * 3u : 0;
	    VMOVE(page.data.bmin, prepared.info.bmin);
	    VMOVE(page.data.bmax, prepared.info.bmax);
	    page.hierarchy = BOBOL_MESH_LOD_HIERARCHY_INFO_INIT;
	    page.hierarchy.min_cut = prepared.info.min_cut;
	    page.hierarchy.max_cut = prepared.info.max_cut;
	    page.hierarchy.resident_cut = page.cut;
	    page.hierarchy.cut_count = cutCount;
	    page.hierarchy.has_normals = hasNormals ? 1 : 0;
	    page.hierarchy.shaded_cull_backfaces = shadedCullBackfaces ? 1 : 0;
	    VMOVE(page.hierarchy.quantization_min, bbmin);
	    VMOVE(page.hierarchy.quantization_max, bbmax);
	    page.hierarchy.chunk_count = 1;
	    page.hierarchy.chunks = &page.info;
	    for (uint32_t cut = 0; cut < cutCount; ++cut) {
		page.hierarchy.cuts[cut].face_count =
		    prepared.info.cuts[cut].face_count;
		page.hierarchy.cuts[cut].point_count =
		    prepared.info.cuts[cut].point_count;
		page.hierarchy.cuts[cut].resident_bytes =
		    prepared.info.cuts[cut].resident_bytes;
		page.hierarchy.cuts[cut].object_error = cuts[cut].objectError;
		for (size_t axis = 0; axis < 3; ++axis)
		    page.hierarchy.cuts[cut].quantization_bits[axis] =
			cuts[cut].bits[axis];
		page.hierarchy.cuts[cut].exact =
		    cut == static_cast<uint32_t>(maxPopCut) ? 1 : 0;
	    }
	    spatialPageCallback(hash, &page, spatialPageCallbackData);
	}

    return true;
}

bool
BObolPopState::cacheChunk(uint32_t chunkId,
	const std::vector<uint32_t> &sourceFaces,
	const std::vector<uint8_t> &activationCuts)
{
    if (chunkId >= chunkInfos.size())
	return false;
    BObolPreparedMeshLodChunk prepared;
    if (!prepareChunk(chunkId, sourceFaces, activationCuts, prepared))
	return false;
    chunkInfos[chunkId] = prepared.info;
    return publishChunk(std::move(prepared));
}

bool
BObolPopState::cacheChunkMetadata(void)
{

    const uint32_t diskChunkCount = static_cast<uint32_t>(chunkInfos.size());
    if (!cacheWriteData(CACHE_CHUNK_COUNT, &diskChunkCount,
	    sizeof(diskChunkCount)))
	return false;
    std::vector<double> bounds(chunkInfos.size() * 6);
    std::vector<uint8_t> minmax(chunkInfos.size() * 2);
    std::vector<uint32_t> faceCounts(
	chunkInfos.size() * POP_CUT_COUNT_MAX);
    std::vector<uint32_t> pointCounts(
	chunkInfos.size() * POP_CUT_COUNT_MAX);
    std::vector<uint64_t> residentBytes(
	chunkInfos.size() * POP_CUT_COUNT_MAX);
    for (size_t chunk = 0; chunk < chunkInfos.size(); ++chunk) {
	const BObolMeshLodChunkInfo &info = chunkInfos[chunk];
	bounds[chunk * 6 + 0] = info.bmin[X];
	bounds[chunk * 6 + 1] = info.bmin[Y];
	bounds[chunk * 6 + 2] = info.bmin[Z];
	bounds[chunk * 6 + 3] = info.bmax[X];
	bounds[chunk * 6 + 4] = info.bmax[Y];
	bounds[chunk * 6 + 5] = info.bmax[Z];
	minmax[chunk * 2 + 0] = static_cast<uint8_t>(info.min_cut);
	minmax[chunk * 2 + 1] = static_cast<uint8_t>(info.max_cut);
	for (uint32_t cut = 0; cut < POP_CUT_COUNT_MAX; ++cut) {
	    const size_t offset = chunk * POP_CUT_COUNT_MAX + cut;
	    faceCounts[offset] = info.cuts[cut].face_count;
	    pointCounts[offset] = info.cuts[cut].point_count;
	    residentBytes[offset] = info.cuts[cut].resident_bytes;
	}
    }
    return cacheWriteData(CACHE_CHUNK_BOUNDS, bounds.data(),
	       bounds.size() * sizeof(bounds[0])) &&
	cacheWriteData(CACHE_CHUNK_MINMAX, minmax.data(),
	       minmax.size() * sizeof(minmax[0])) &&
	cacheWriteData(CACHE_CHUNK_FACE_COUNTS, faceCounts.data(),
	       faceCounts.size() * sizeof(faceCounts[0])) &&
	cacheWriteData(CACHE_CHUNK_POINT_COUNTS, pointCounts.data(),
	       pointCounts.size() * sizeof(pointCounts[0])) &&
	cacheWriteData(CACHE_CHUNK_RESIDENT_BYTES, residentBytes.data(),
	       residentBytes.size() * sizeof(residentBytes[0]));
}

bool
BObolPopState::cacheChunks(void)
{
    if (chunkFaces.empty() || chunkFaces.size() != chunkInfos.size() ||
	faceActivationCut.size() != faceCount)
	return false;

    std::vector<uint8_t> activationCuts;
    for (size_t chunk = 0; chunk < chunkFaces.size(); ++chunk) {
	const std::vector<uint32_t> &sourceFaces = chunkFaces[chunk];
	activationCuts.clear();
	activationCuts.reserve(sourceFaces.size());
	for (uint32_t sourceFace : sourceFaces) {
	    if (sourceFace >= faceActivationCut.size())
		return false;
	    activationCuts.push_back(faceActivationCut[sourceFace]);
	}
	if (!cacheChunk(static_cast<uint32_t>(chunk), sourceFaces,
		activationCuts))
	    return false;
    }
    return cacheChunkMetadata();
}

bool
BObolPopState::cacheTri(void)
{
    if (spatialLeafCache) {
	/* Cluster ranges identify offsets in the global index stream, which a
	 * leaf-native hierarchy intentionally does not publish. */
	clusterInfos.clear();
	clusterRanges.clear();
    }
    {
	const int32_t diskMinCut = static_cast<int32_t>(minPopCut);
	std::stringstream stream;
	stream.write(reinterpret_cast<const char *>(&diskMinCut),
		     sizeof(diskMinCut));
	if (!cacheWrite(CACHE_POP_MIN_CUT, stream))
	    return false;
    }

    {
	uint8_t diskCutBits[POP_CUT_COUNT_MAX][3] = {{0}};
	for (uint32_t cut = 0; cut < cutCount; ++cut)
	    for (int axis = 0; axis < 3; ++axis)
		diskCutBits[cut][axis] = cuts[cut].bits[axis];
	if (!cacheWriteData(CACHE_CUT_QUANTIZATION, diskCutBits,
		sizeof(diskCutBits)))
	    return false;
    }

    {
	const uint8_t diskCullBackfaces = shadedCullBackfaces ? 1u : 0u;
	std::stringstream stream;
	stream.write(reinterpret_cast<const char *>(&diskCullBackfaces),
		     sizeof(diskCullBackfaces));
	if (!cacheWrite(CACHE_SHADED_CULL_BACKFACES, stream))
	    return false;
    }

    {
	const uint8_t diskHasNormals = hasNormals ? 1u : 0u;
	std::stringstream stream;
	stream.write(reinterpret_cast<const char *>(&diskHasNormals),
		     sizeof(diskHasNormals));
	if (!cacheWrite(CACHE_HAS_NORMALS, stream))
	    return false;
    }

    if (clusterInfos.size() > BOBOL_MESH_LOD_CLUSTER_COUNT ||
	(clusterInfos.empty() != clusterRanges.empty()))
	return false;
    {
	const uint16_t diskGrid = clusterInfos.empty() ? 0 :
	    BOBOL_MESH_LOD_CLUSTER_GRID_RESOLUTION;
	if (!cacheWriteData(CACHE_CLUSTER_GRID, &diskGrid,
		sizeof(diskGrid)))
	    return false;
    }
    if (!clusterInfos.empty()) {
	std::vector<uint16_t> diskIds(clusterInfos.size());
	std::vector<double> diskBounds(clusterInfos.size() * 6, 0.0);
	for (size_t cluster = 0; cluster < clusterInfos.size(); ++cluster) {
	    const BObolMeshLodClusterInfo &info = clusterInfos[cluster];
	    if (!info.range_count ||
		info.cluster_id >= BOBOL_MESH_LOD_CLUSTER_COUNT ||
		(cluster && info.cluster_id <=
		 clusterInfos[cluster - 1].cluster_id))
		return false;
	    diskIds[cluster] = static_cast<uint16_t>(info.cluster_id);
	    diskBounds[cluster * 6 + 0] = info.bmin[X];
	    diskBounds[cluster * 6 + 1] = info.bmin[Y];
	    diskBounds[cluster * 6 + 2] = info.bmin[Z];
	    diskBounds[cluster * 6 + 3] = info.bmax[X];
	    diskBounds[cluster * 6 + 4] = info.bmax[Y];
	    diskBounds[cluster * 6 + 5] = info.bmax[Z];
	}
	if (!cacheWriteData(CACHE_CLUSTER_IDS, diskIds.data(),
		diskIds.size() * sizeof(diskIds[0])) ||
	    !cacheWriteData(CACHE_CLUSTER_BOUNDS, diskBounds.data(),
		diskBounds.size() * sizeof(diskBounds[0])))
	    return false;

	std::vector<uint32_t> offsets(clusterInfos.size() + 1, 0);
	for (size_t cluster = 0; cluster < clusterInfos.size(); ++cluster) {
	    const uint64_t next = static_cast<uint64_t>(offsets[cluster]) +
		clusterInfos[cluster].range_count;
	    if (next > UINT32_MAX)
		return false;
	    offsets[cluster + 1] = static_cast<uint32_t>(next);
	}
	if (offsets.back() != clusterRanges.size() ||
	    !cacheWriteData(CACHE_CLUSTER_RANGE_OFFSETS, offsets.data(),
		offsets.size() * sizeof(offsets[0])))
	    return false;

	std::vector<BObolMeshLodClusterRangeDisk> diskRanges(
	    clusterRanges.size());
	for (size_t range = 0; range < clusterRanges.size(); ++range) {
	    diskRanges[range].firstIndex = clusterRanges[range].first_index;
	    diskRanges[range].indexCount = clusterRanges[range].index_count;
	    diskRanges[range].activationCut =
		clusterRanges[range].activation_cut;
	    memset(diskRanges[range].reserved, 0,
		sizeof(diskRanges[range].reserved));
	}
	if (!cacheWriteData(CACHE_CLUSTER_RANGES, diskRanges.data(),
		diskRanges.size() * sizeof(diskRanges[0])))
	    return false;
    }

    {
	std::stringstream stream;
	for (size_t cutIndex = 0; cutIndex <= POP_CUT_COUNT_MAX; ++cutIndex) {
	    uint64_t count = 0;
	    if (!spatialLeafCache && cutIndex >= cutTriVerts.size()) {
		stream.write(reinterpret_cast<const char *>(&count),
			     sizeof(count));
		continue;
	    }
	    if (static_cast<int>(cutIndex) > maxPopCut ||
		(!spatialLeafCache && cutTriVerts[cutIndex].empty())) {
		stream.write(reinterpret_cast<const char *>(&count),
			     sizeof(count));
		continue;
	    }
	    count = static_cast<uint64_t>(spatialLeafCache ?
		cutVertexCount[cutIndex] : cutTriVerts[cutIndex].size());
	    stream.write(reinterpret_cast<const char *>(&count), sizeof(count));
	}
	if (!cacheWrite(CACHE_VERTEX_COUNT, stream))
	    return false;
    }

    {
	std::stringstream stream;
	for (size_t cutIndex = 0; cutIndex <= POP_CUT_COUNT_MAX; ++cutIndex) {
	    uint64_t count = 0;
	    if ((!spatialLeafCache && cutIndex >= cutTris.size()) ||
		static_cast<int>(cutIndex) > maxPopCut ||
		(!spatialLeafCache && !cutTris[cutIndex].size())) {
		stream.write(reinterpret_cast<const char *>(&count),
			     sizeof(count));
		continue;
	    }
	    count = static_cast<uint64_t>(spatialLeafCache ?
		cutTriangleCount[cutIndex] : cutTris[cutIndex].size());
	    stream.write(reinterpret_cast<const char *>(&count), sizeof(count));
	}
	if (!cacheWrite(CACHE_TRI_COUNT, stream))
	    return false;
    }

    struct bu_vls keyBuffer = BU_VLS_INIT_ZERO;
    BObolPopSourceReader reader(*this);

    for (int cutIndex = 0; !spatialLeafCache &&
	 cutIndex <= maxPopCut; ++cutIndex) {
	if (cutIndex >= static_cast<int>(cutTriVerts.size()) ||
	    cutTriVerts[cutIndex].empty())
	    continue;
	std::vector<fastf_t> points;
	points.resize(cutTriVerts[cutIndex].size() * 3);
	size_t outputIndex = 0;
	for (uint32_t sourceVertexIndex : cutTriVerts[cutIndex]) {
	    point_t point;
	    if (!reader.point(sourceVertexIndex, point)) {
		bu_vls_free(&keyBuffer);
		return false;
	    }
	    points[outputIndex++] = point[X];
	    points[outputIndex++] = point[Y];
	    points[outputIndex++] = point[Z];
	}
	bu_vls_sprintf(&keyBuffer, "%s%d", CACHE_VERT_CUT, cutIndex);
	if (!cacheWriteData(bu_vls_cstr(&keyBuffer), points.data(),
		points.size() * sizeof(fastf_t))) {
	    bu_vls_free(&keyBuffer);
	    return false;
	}
    }

    for (int cutIndex = 0; !spatialLeafCache &&
	 cutIndex <= maxPopCut; ++cutIndex) {
	if (cutTris[cutIndex].empty())
	    continue;
	std::vector<uint32_t> triangles;
	triangles.resize(cutTris[cutIndex].size() * 3);
	size_t outputIndex = 0;
	for (uint32_t sourceFaceIndex : cutTris[cutIndex]) {
	    int face[3] = {};
	    if (!reader.face(sourceFaceIndex, face) || face[0] < 0 ||
		face[1] < 0 || face[2] < 0) {
		bu_vls_free(&keyBuffer);
		return false;
	    }
	    triangles[outputIndex++] = triIndexMap[face[0]];
	    triangles[outputIndex++] = triIndexMap[face[1]];
	    triangles[outputIndex++] = triIndexMap[face[2]];
	}
	bu_vls_sprintf(&keyBuffer, "%s%d", CACHE_TRI_CUT, cutIndex);
	if (!cacheWriteData(bu_vls_cstr(&keyBuffer), triangles.data(),
		triangles.size() * sizeof(uint32_t))) {
	    bu_vls_free(&keyBuffer);
	    return false;
	}
    }

	if (!spatialLeafCache && normalArray) {
	for (int cutIndex = 0; cutIndex <= maxPopCut; ++cutIndex) {
	    if (cutTris[cutIndex].empty())
		continue;
	    std::vector<fastf_t> normals;
	    normals.resize(cutTris[cutIndex].size() * 9);
	    size_t outputIndex = 0;
	    for (uint32_t sourceFaceIndex : cutTris[cutIndex]) {
		for (int cornerIndex = 0; cornerIndex < 3; cornerIndex++) {
		    vect_t normal;
		    if (!reader.normal(sourceFaceIndex, cornerIndex, normal)) {
			bu_vls_free(&keyBuffer);
			return false;
		    }
		    normals[outputIndex++] = normal[X];
		    normals[outputIndex++] = normal[Y];
		    normals[outputIndex++] = normal[Z];
		}
	    }
	    bu_vls_sprintf(&keyBuffer, "%s%d", CACHE_VERTNORM_CUT,
			   cutIndex);
	    if (!cacheWriteData(bu_vls_cstr(&keyBuffer), normals.data(),
		    normals.size() * sizeof(fastf_t))) {
		bu_vls_free(&keyBuffer);
		return false;
	    }
	}
    }

    bu_vls_free(&keyBuffer);
	bool chunksCached = spatialLeafCache;
	if (chunksCached) {
	    /* The bounded producer already wrote each record and its table. */
	} else if (chunkInfos.empty()) {
	const uint32_t diskChunkCount = 0;
	chunksCached = cacheWriteData(CACHE_CHUNK_COUNT, &diskChunkCount,
	    sizeof(diskChunkCount));
    } else {
	chunksCached = cacheChunks();
    }
    if (!chunksCached)
	return false;

    /* This is the cache-completeness witness.  It is deliberately committed
     * only after every immutable hierarchy and payload record is available. */
    const int32_t diskMaxCut = static_cast<int32_t>(maxPopCut);
    std::stringstream stream;
    stream.write(reinterpret_cast<const char *>(&diskMaxCut),
	 sizeof(diskMaxCut));
    return cacheWrite(CACHE_POP_MAX_CUT, stream);
}

bool
BObolPopState::cache(void)
{
    if (!hash)
	return false;

    int writeSem = mesh_lod_cache_write_semaphore();
    bu_semaphore_acquire(writeSem);
    std::unique_lock<std::shared_mutex> cacheLock(
	*context->i->accessMutex);
    /* Ordinary non-chunked meshes fit easily in a single LMDB write
     * transaction, avoiding a dozen separate commit cycles per B-Rep while
     * keeping multi-gigabyte chunked BoTs on per-record commits. */
    const bool useBatchTxn = chunkInfos.empty() && !spatialLeafRequested;
    batchWriteTxn = useBatchTxn;
    activeWriteTxn = NULL;
    const auto finishBatch = [&](bool ok) {
	if (useBatchTxn && activeWriteTxn) {
	    if (ok && !bobol_transaction_fault_requested(
		    BObolTransactionFaultPoint::DURABLE_CACHE_COMMIT))
		ok = bu_cache_write_commit(context->i->lodCache,
		    &activeWriteTxn) == BRLCAD_OK;
	    else {
		bu_cache_write_abort(&activeWriteTxn);
		ok = false;
	    }
	}
	batchWriteTxn = false;
	activeWriteTxn = NULL;
	return ok;
    };

    {
	const double diskBounds[12] = {
	    static_cast<double>(bbmin[X]),
	    static_cast<double>(bbmin[Y]),
	    static_cast<double>(bbmin[Z]),
	    static_cast<double>(bbmax[X]),
	    static_cast<double>(bbmax[Y]),
	    static_cast<double>(bbmax[Z]),
	    static_cast<double>(minx),
	    static_cast<double>(miny),
	    static_cast<double>(minz),
	    static_cast<double>(maxx),
	    static_cast<double>(maxy),
	    static_cast<double>(maxz)
	};
	std::stringstream stream;
	stream.write(reinterpret_cast<const char *>(diskBounds),
	    sizeof(diskBounds));
	if (!cacheWrite(CACHE_OBJ_BOUNDS, stream)) {
	    (void)finishBatch(false);
	    cacheLock.unlock();
	    bu_semaphore_release(writeSem);
	    return false;
	}
    }
    {
	double diskOrientedBounds[25] = {};
	diskOrientedBounds[0] = orientedBoundsValid ? 1.0 : 0.0;
	for (size_t corner = 0; corner < 8; ++corner) {
	    diskOrientedBounds[1 + corner * 3] =
		static_cast<double>(orientedBounds[corner][X]);
	    diskOrientedBounds[2 + corner * 3] =
		static_cast<double>(orientedBounds[corner][Y]);
	    diskOrientedBounds[3 + corner * 3] =
		static_cast<double>(orientedBounds[corner][Z]);
	}
	std::stringstream stream;
	stream.write(reinterpret_cast<const char *>(diskOrientedBounds),
	    sizeof(diskOrientedBounds));
	if (!cacheWrite(CACHE_OBJ_ORIENTED_BOUNDS, stream)) {
	    (void)finishBatch(false);
	    cacheLock.unlock();
	    bu_semaphore_release(writeSem);
	    return false;
	}
    }

    const bool leavesComplete = !spatialLeafRequested || cacheSpatialLeaves();
    reportProgress(BOBOL_LOD_PRODUCER_STAGE_CACHE_PERSISTENCE, 0, 1);
    const bool complete = finishBatch(leavesComplete &&
	(spatialPublicationLimited || cacheTri()));
    reportProgress(BOBOL_LOD_PRODUCER_STAGE_CACHE_PERSISTENCE,
	complete ? 1 : 0, 1);

    cacheLock.unlock();
    bu_semaphore_release(writeSem);
    if (!complete && getenv("BOBOL_LOD_TRACE_SERIALIZED_SOURCE"))
	bu_log("BObol PoP cache publication failed for %llu\n", hash);
    return complete;
}


// Local Variables:
// tab-width: 8
// mode: C++
// c-basic-offset: 4
// indent-tabs-mode: t
// c-file-style: "stroustrup"
// End:
// ex: shiftwidth=4 tabstop=8
