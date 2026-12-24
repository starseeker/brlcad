/*            M E S H _ L O D _ C A C H E . C P P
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

int
bobol_mesh_lod_oriented_bounds_validate(
    const struct BObolMeshLodHierarchyInfo *info)
{
    if (!info || info->oriented_bounds_valid == 0)
	return info ? 1 : 0;
    if (info->oriented_bounds_valid != 1)
	return 0;

    point_t proxyMinimum = {
	std::numeric_limits<fastf_t>::max(),
	std::numeric_limits<fastf_t>::max(),
	std::numeric_limits<fastf_t>::max()
    };
    point_t proxyMaximum = {
	-std::numeric_limits<fastf_t>::max(),
	-std::numeric_limits<fastf_t>::max(),
	-std::numeric_limits<fastf_t>::max()
    };
    for (size_t corner = 0; corner < 8; ++corner) {
	for (size_t axis = 0; axis < 3; ++axis) {
	    const fastf_t value = info->oriented_bounds[corner][axis];
	    if (!std::isfinite(value))
		return 0;
	    proxyMinimum[axis] = std::min(proxyMinimum[axis], value);
	    proxyMaximum[axis] = std::max(proxyMaximum[axis], value);
	}
    }

    vect_t axes[3];
    VSUB2(axes[0], info->oriented_bounds[1], info->oriented_bounds[0]);
    VSUB2(axes[1], info->oriented_bounds[2], info->oriented_bounds[0]);
    VSUB2(axes[2], info->oriented_bounds[4], info->oriented_bounds[0]);
    const fastf_t scale = std::max<fastf_t>(1.0,
	std::max(MAGNITUDE(axes[0]),
	    std::max(MAGNITUDE(axes[1]), MAGNITUDE(axes[2]))));
    const fastf_t tolerance = 128.0 *
	std::numeric_limits<fastf_t>::epsilon() * scale;
    for (size_t corner = 0; corner < 8; ++corner) {
	point_t expected;
	VMOVE(expected, info->oriented_bounds[0]);
	for (size_t axis = 0; axis < 3; ++axis)
	    if (corner & (1u << axis))
		VADD2(expected, expected, axes[axis]);
	if (DIST_PNT_PNT(expected, info->oriented_bounds[corner]) > tolerance)
	    return 0;
    }
    for (size_t left = 0; left < 3; ++left)
	for (size_t right = left + 1; right < 3; ++right)
	    if (std::abs(VDOT(axes[left], axes[right])) > tolerance * scale)
		return 0;

    for (size_t axis = 0; axis < 3; ++axis) {
	if (!std::isfinite(info->quantization_min[axis]) ||
	    !std::isfinite(info->quantization_max[axis]) ||
	    info->quantization_min[axis] > info->quantization_max[axis])
	    return 0;
	const fastf_t boundScale = std::max<fastf_t>(1.0,
	    std::max(std::abs(proxyMinimum[axis]),
		std::max(std::abs(proxyMaximum[axis]),
		    proxyMaximum[axis] - proxyMinimum[axis])));
	const fastf_t boundTolerance = 128.0 *
	    std::numeric_limits<fastf_t>::epsilon() * boundScale;
	if (info->quantization_min[axis] <
		proxyMinimum[axis] - boundTolerance ||
	    info->quantization_max[axis] >
		proxyMaximum[axis] + boundTolerance)
	    return 0;
    }
    return 1;
}

bool
bobol_mesh_lod_oriented_bounds_valid_for_domain(
    const point_t quantizationMinimum,
    const point_t quantizationMaximum,
    const point_t orientedBounds[8])
{
    struct BObolMeshLodHierarchyInfo proxyInfo =
	BOBOL_MESH_LOD_HIERARCHY_INFO_INIT;
    VMOVE(proxyInfo.quantization_min, quantizationMinimum);
    VMOVE(proxyInfo.quantization_max, quantizationMaximum);
    proxyInfo.oriented_bounds_valid = 1;
    for (size_t corner = 0; corner < 8; ++corner)
	VMOVE(proxyInfo.oriented_bounds[corner], orientedBounds[corner]);
    return bobol_mesh_lod_oriented_bounds_validate(&proxyInfo) != 0;
}


int
mesh_lod_cache_write_semaphore(void)
{
    static int sem = 0;
    if (!sem)
	sem = bu_semaphore_register("BOBOL_MESH_LOD_CACHE_WRITE");
    return sem;
}

static std::mutex &
mesh_lod_context_registry_mutex(void)
{
    static std::mutex m;
    return m;
}

/*
 * A PoP cache for one real vehicle database can legitimately exceed libbu's
 * generic 4 GiB cache default.  LMDB's map size is an address-space ceiling,
 * not an eager disk allocation, so give mesh payloads a production-scale
 * ceiling while retaining an explicit deployment override.  Name->asset-key
 * records remain in the small generic cache below.
 */
static size_t
mesh_lod_cache_max_bytes(void)
{
    static const size_t bytes = []() {
	const size_t gibibyte = 1024ULL * 1024ULL * 1024ULL;
	const char *configured = getenv("BOBOL_MESH_LOD_CACHE_GB");
	if (configured && configured[0]) {
	    char *end = NULL;
	    const unsigned long long value = strtoull(configured, &end, 10);
	    if (end && end != configured && *end == '\0' && value > 0) {
		if (value > SIZE_MAX / gibibyte)
		    return SIZE_MAX - (SIZE_MAX % 4096u);
		return static_cast<size_t>(value) * gibibyte;
	    }
	}
	const unsigned long long defaultGibibytes = 64;
	if (defaultGibibytes > SIZE_MAX / gibibyte)
	    return SIZE_MAX - (SIZE_MAX % 4096u);
	return static_cast<size_t>(defaultGibibytes) * gibibyte;
    }();

#if defined(__linux__)
    /* An LMDB map is virtual-address space even before it grows on disk.
     * Respect a caller-imposed process cap before opening the map: otherwise
     * an apparently harmless cache override can leave too little address
     * space for the mapped database, source pages, and renderer allocations.
     * The cache is reconstructible, so under a cap it receives at most one
     * quarter; the smaller normal retry path below remains available. */
    struct rlimit addressSpace;
    if (getrlimit(RLIMIT_AS, &addressSpace) == 0 &&
	addressSpace.rlim_cur != RLIM_INFINITY) {
	const size_t cap = addressSpace.rlim_cur > SIZE_MAX ? SIZE_MAX :
	    static_cast<size_t>(addressSpace.rlim_cur);
	return std::min(bytes, cap / 4);
    }
#endif
    return bytes;
}

/*
 * LMDB reserves its configured map in virtual address space.  A normal
 * production process benefits from the 64 GiB map above, but a process with
 * a deliberately small address-space limit must still be able to use a
 * meaningful cache.  A multi-gigabyte database can already occupy most of a
 * deliberately small address-space limit, so the fallback must leave room
 * for live source and renderer state as well as the mapped cache.  This is a
 * retry floor, not the normal cache policy.
 */
static size_t
mesh_lod_cache_constrained_map_bytes(void)
{
    static const size_t bytes = 512ULL * 1024ULL * 1024ULL;
    return bytes;
}

/* The first constrained retry still accommodates a useful working cache for
 * multi-gigabyte sources.  GUI drivers can reserve substantial address space
 * of their own, however, so a low-limit interactive process needs a final
 * small-map retry.  Cache capacity affects reuse, never source correctness. */
static size_t
mesh_lod_cache_minimum_map_bytes(void)
{
    static const size_t bytes = 64ULL * 1024ULL * 1024ULL;
    return bytes;
}

size_t
mesh_lod_live_spatial_bytes(void)
{
    /* This is a presentation bridge after durable cache capacity is reached,
     * not a second unbounded cache.  It holds a small useful leaf set while
     * leaving enough headroom for the GUI and source pages. */
    static const size_t bytes = 64ULL * 1024ULL * 1024ULL;
    return bytes;
}

static std::map<std::string, struct BObolMeshLodContext *> &
mesh_lod_context_registry(void)
{
    static std::map<std::string, struct BObolMeshLodContext *> registry;
    return registry;
}

struct BObolMeshLodDatabaseContextHint {
    std::string databaseIdentity;
    std::string registryKey;
};

/*
 * These hints do not own contexts; the registry remains authoritative.  They
 * only avoid normalizing, hashing, and basename-formatting the same database
 * path for every asset opened by a many-leaf worker stream.  Bound the table
 * so applications which cycle through many transient databases cannot grow a
 * process-lifetime optimization cache without limit.
 */
static std::unordered_map<const struct db_i *,
    BObolMeshLodDatabaseContextHint> &
mesh_lod_database_context_hints(void)
{
    static std::unordered_map<const struct db_i *,
	BObolMeshLodDatabaseContextHint> hints;
    return hints;
}

/* See bobol_draw_cache_runtime_prepare.  The source-realization coordinator
 * invokes this internal barrier before it starts workers, guaranteeing that
 * its destructor joins them before these cache registries are destroyed. */
void
bobol_mesh_lod_cache_runtime_prepare(void)
{
    (void)mesh_lod_context_registry_mutex();
    (void)mesh_lod_context_registry();
    (void)mesh_lod_database_context_hints();
}

int
mesh_lod_size_to_int(size_t count, int *out)
{
    if (!out || count > static_cast<size_t>(std::numeric_limits<int>::max()))
	return 0;

    *out = static_cast<int>(count);
    return 1;
}

static int
mesh_lod_arrays_validate(const int *faces,
			 size_t faceCountIn,
			 const point_t *points,
			 size_t pointCountIn,
			 const point_t *pointsOrig,
			 size_t pointOrigCountIn,
			 int *faceCount,
			 int *pointCount,
			 int *pointOrigCount,
			 const char **failure = NULL)
{
    int fcnt = 0;
    int pcnt = 0;
    int porigCnt = 0;

    if (failure)
	*failure = NULL;

    if (!mesh_lod_size_to_int(faceCountIn, &fcnt) ||
	!mesh_lod_size_to_int(pointCountIn, &pcnt) ||
	!mesh_lod_size_to_int(pointOrigCountIn, &porigCnt)) {
	if (failure)
	    *failure = "array count exceeds the fixed-width PoP index domain";
	return 0;
    }
    if (!faces || fcnt <= 0 || !points || pcnt <= 0 ||
	!pointsOrig || porigCnt <= 0) {
	if (failure)
	    *failure = "required face or point array is empty";
	return 0;
    }
    if (faceCountIn > ((size_t)-1) / 3) {
	if (failure)
	    *failure = "face index count overflows size_t";
	return 0;
    }

    for (size_t pointIndex = 0; pointIndex < pointCountIn; ++pointIndex) {
	for (size_t axis = 0; axis < 3; ++axis) {
	    if (!std::isfinite(points[pointIndex][axis])) {
		if (failure)
		    *failure = "display point array contains a non-finite value";
		return 0;
	    }
	}
    }
    for (size_t pointIndex = 0; pointIndex < pointOrigCountIn;
	 pointIndex++) {
	for (size_t axis = 0; axis < 3; ++axis) {
	    if (!std::isfinite(pointsOrig[pointIndex][axis])) {
		if (failure)
		    *failure = "source point array contains a non-finite value";
		return 0;
	    }
	}
    }

    const size_t indexCount = faceCountIn * 3;
    for (size_t index = 0; index < indexCount; index++) {
	if (faces[index] < 0 || faces[index] >= pcnt ||
	    faces[index] >= porigCnt) {
	    if (failure)
		*failure = "face array contains an out-of-domain vertex index";
	    return 0;
	}
    }

    if (faceCount)
	*faceCount = fcnt;
    if (pointCount)
	*pointCount = pcnt;
    if (pointOrigCount)
	*pointOrigCount = porigCnt;
    return 1;
}

/* librt's importer deliberately aborts through bu_bomb on allocation
 * failure.  Background display preparation instead borrows validated V5
 * records and lets the page reader own only bounded decode buffers. */
static bool
mesh_lod_serialized_bot_open(struct db_i *dbip, struct directory *dp,
	BObolSerializedBotView &source, struct bu_mapped_file **sourceMap)
{
	if (sourceMap)
	    *sourceMap = NULL;
	struct bu_mapped_file *mapped = NULL;
	bool opened = bobol_serialized_bot_view(dbip, dp, source);
	if (!opened && dbip && dbip->dbi_filename && dbip->dbi_filename[0]) {
	    mapped = bu_open_mapped_file(dbip->dbi_filename,
		"obol-serialized-bot-source");
	    opened = mapped && bobol_serialized_bot_view(dbip, dp, source, mapped);
	}
	if (!opened) {
	    if (mapped)
		bu_close_mapped_file(mapped);
	    if (getenv("BOBOL_LOD_TRACE_SERIALIZED_SOURCE"))
		bu_log("BObol serialized BoT source view is unavailable: %s\n",
		       dp && dp->d_namep ? dp->d_namep : "<unnamed>");
	    return false;
	}
    /* The ordinary import derives per-corner normals from these optional
     * records.  Until the bounded source contract pages those records too,
     * declining the optimized path is preferable to silently changing the
     * shading contract of an authored mesh. */
	if ((source.flags & RT_BOT_HAS_SURFACE_NORMALS) &&
	    (source.flags & RT_BOT_USE_NORMALS)) {
	    if (mapped)
		bu_close_mapped_file(mapped);
	if (getenv("BOBOL_LOD_TRACE_SERIALIZED_SOURCE"))
	    bu_log("BObol serialized BoT source has active authored normals: %s\n",
		   dp && dp->d_namep ? dp->d_namep : "<unnamed>");
	return false;
	}
	if (sourceMap)
	    *sourceMap = mapped;
	return true;
}

static bool
mesh_lod_bot_authored_normals(std::vector<fastf_t> &normalStorage,
			      const struct rt_bot_internal *bot,
			      const int *displayFaces,
			      bool flippedWinding)
{
    normalStorage.clear();
    if (!bot || !(bot->bot_flags & RT_BOT_HAS_SURFACE_NORMALS) ||
	!(bot->bot_flags & RT_BOT_USE_NORMALS) || !bot->normals ||
	!bot->face_normals || bot->num_face_normals < bot->num_faces ||
	!displayFaces)
	return false;

    normalStorage.reserve(bot->num_faces * 9);
    for (size_t faceIndex = 0; faceIndex < bot->num_faces; ++faceIndex) {
	vect_t edgeA;
	vect_t edgeB;
	vect_t faceNormal;
	const int *face = &displayFaces[faceIndex * 3];
	VSUB2(edgeA, &bot->vertices[face[1] * 3],
	    &bot->vertices[face[0] * 3]);
	VSUB2(edgeB, &bot->vertices[face[2] * 3],
	    &bot->vertices[face[0] * 3]);
	VCROSS(faceNormal, edgeA, edgeB);
	if (MAGNITUDE(faceNormal) <= SMALL_FASTF) {
	    normalStorage.clear();
	    return false;
	}
	VUNITIZE(faceNormal);
	for (size_t corner = 0; corner < 3; ++corner) {
	    const size_t sourceCorner =
		(flippedWinding && corner > 0) ?
		3 - corner : corner;
	    const int normalIndex =
		bot->face_normals[faceIndex * 3 + sourceCorner];
	    if (normalIndex < 0 ||
		static_cast<size_t>(normalIndex) >= bot->num_normals) {
		normalStorage.clear();
		return false;
	    }
	    vect_t normal;
	    VMOVE(normal, &bot->normals[static_cast<size_t>(normalIndex) * 3]);
	    if (MAGNITUDE(normal) <= SMALL_FASTF) {
		normalStorage.clear();
		return false;
	    }
	    VUNITIZE(normal);
	    /* Normalize authored normals to the exterior-CCW display winding.
	     * A declared-CW BoT commonly stores normals in its source winding,
	     * while imported unoriented solids are less predictable. */
	    if (VDOT(normal, faceNormal) < 0.0)
		VREVERSE(normal, normal);
	    normalStorage.push_back(normal[X]);
	    normalStorage.push_back(normal[Y]);
	    normalStorage.push_back(normal[Z]);
	}
    }
    return true;
}

void
mesh_lod_active_data_clear(struct BObolMeshLod *lod)
{
    if (!lod)
	return;

    lod->fcnt = 0;
    lod->faces = NULL;
    lod->pcnt = 0;
    lod->points = NULL;
    lod->porig_cnt = 0;
    lod->points_orig = NULL;
    lod->normals = NULL;
}

static void
mesh_lod_context_close(struct BObolMeshLodContext *context)
{
    if (!context)
	return;

    if (context->i) {
	if (context->i->nameCache)
	    bu_cache_close(context->i->nameCache);
	if (context->i->lodCache)
	    bu_cache_close(context->i->lodCache);
	if (context->i->fname) {
	    bu_vls_free(context->i->fname);
	    BU_PUT(context->i->fname, struct bu_vls);
	}
	if (context->i->registryKey)
	    bu_free(context->i->registryKey, "mesh lod context registry key");
	delete context->i->nameKeys;
	delete context->i->nameMutex;
	delete context->i->accessMutex;
	BU_PUT(context->i, struct BObolMeshLodContextInternal);
    }
    BU_PUT(context, struct BObolMeshLodContext);
}

static void
mesh_lod_context_destroy(struct BObolMeshLodContext *context)
{
    if (!context)
	return;

    std::lock_guard<std::mutex> guard(mesh_lod_context_registry_mutex());
    if (context->refs > 1) {
	context->refs--;
	return;
    }
    if (context->i && context->i->registryKey)
	mesh_lod_context_registry().erase(context->i->registryKey);
    context->refs = 0;
    /* Keep creation serialized until the final LMDB handles are fully
     * closed.  Releasing the registry lock first lets another worker open
     * the same cache while the previous context is still closing, which is
     * an intermittent failure on Windows. */
    mesh_lod_context_close(context);
}

static void
mesh_lod_cache_clear_context(struct BObolMeshLodContext *context);

static struct BObolMeshLodContext *
mesh_lod_context_create(const char *name)
{
    if (!name)
	return NULL;

    /* bu_path_normalize returns one process-global scratch buffer.  Context
     * creation is already registry-serialized; normalize and copy inside that
     * critical section so concurrent LoD workers cannot corrupt one another's
     * cache identity before the registry lookup. */
    std::lock_guard<std::mutex> guard(mesh_lod_context_registry_mutex());
    const std::string normalizedPath(bu_path_normalize(name));
    struct bu_vls fname = BU_VLS_INIT_ZERO;
    bu_vls_sprintf(&fname, "%s", normalizedPath.c_str());
    if (bu_vls_strlen(&fname) < 10)
	bu_vls_printf(&fname, "GGGGGGGGGGGGG");
    unsigned long long hash = bu_data_hash(bu_vls_cstr(&fname),
					   bu_vls_strlen(&fname) * sizeof(char));
    bu_path_component(&fname, normalizedPath.c_str(),
	BU_PATH_BASENAME_EXTLESS);
    bu_vls_printf(&fname, "_%llu", hash);

    std::string registryKey(bu_vls_cstr(&fname));
    {
	auto it = mesh_lod_context_registry().find(registryKey);
	if (it != mesh_lod_context_registry().end()) {
	    it->second->refs++;
	    bu_vls_free(&fname);
	    return it->second;
	}
    }

    struct BObolMeshLodContext *context;
    BU_GET(context, struct BObolMeshLodContext);
    BU_GET(context->i, struct BObolMeshLodContextInternal);
    context->refs = 1;
    struct BObolMeshLodContextInternal *internal = context->i;
    BU_GET(internal->fname, struct bu_vls);
    bu_vls_init(internal->fname);
    bu_vls_sprintf(internal->fname, "%s", bu_vls_cstr(&fname));
    internal->registryKey = bu_strdup(registryKey.c_str());
    internal->lodCache = NULL;
    internal->nameCache = NULL;
    internal->nameKeys = NULL;
    internal->nameMutex = NULL;
    internal->accessMutex = new (std::nothrow) std::shared_mutex;
    if (!internal->accessMutex) {
	mesh_lod_context_close(context);
	bu_vls_free(&fname);
	return NULL;
    }
    internal->nameMutex = new (std::nothrow) std::shared_mutex;
    if (!internal->nameMutex) {
	mesh_lod_context_close(context);
	bu_vls_free(&fname);
	return NULL;
    }
    internal->nameKeys =
	new (std::nothrow) std::unordered_map<std::string,
	    unsigned long long>;
    if (!internal->nameKeys) {
	mesh_lod_context_close(context);
	bu_vls_free(&fname);
	return NULL;
    }

    char dir[MAXPATHLEN];
    bu_dir(dir, MAXPATHLEN, BU_DIR_CACHE, NULL);
    if (dir[0] && !bu_file_exists(dir, NULL))
	bu_mkdir(dir);
    bu_dir(dir, MAXPATHLEN, BU_DIR_CACHE, POP_CACHEDIR, NULL);
    if (!bu_file_exists(dir, NULL))
	bu_mkdir(dir);

    {
	char formatPath[MAXPATHLEN];
	bu_dir(formatPath, MAXPATHLEN, BU_DIR_CACHE, POP_CACHEDIR,
	       "mesh_lod.format", NULL);
	long diskFormatVersion = -1;
	{
	    std::ifstream formatFile(formatPath);
	    if (formatFile.is_open())
		formatFile >> diskFormatVersion;
	}
	if (diskFormatVersion > 0 && diskFormatVersion != CACHE_CURRENT_FORMAT) {
	    bu_log("Old mesh lod cache version (%ld) found in format file at %s - clearing\n",
		   diskFormatVersion, formatPath);
	    mesh_lod_cache_clear_context(NULL);
	    bu_dir(dir, MAXPATHLEN, BU_DIR_CACHE, POP_CACHEDIR, NULL);
	    if (!bu_file_exists(dir, NULL))
		bu_mkdir(dir);
	}
	FILE *fp = fopen(formatPath, "w");
	if (fp) {
	    fprintf(fp, "%d\n", CACHE_CURRENT_FORMAT);
	    fclose(fp);
	}
    }

    struct bu_vls lodCachePath = BU_VLS_INIT_ZERO;
    struct bu_vls nameCachePath = BU_VLS_INIT_ZERO;
    bu_vls_sprintf(&lodCachePath, "%s/%s", POP_CACHEDIR, bu_vls_cstr(&fname));
    bu_vls_sprintf(&nameCachePath, "%s/%s_namekey", POP_CACHEDIR,
		   bu_vls_cstr(&fname));

    if (bobol_transaction_fault_requested(
	    BObolTransactionFaultPoint::DURABLE_CACHE_OPEN)) {
	bu_vls_free(&lodCachePath);
	bu_vls_free(&nameCachePath);
	bu_vls_free(&fname);
	mesh_lod_context_close(context);
	return NULL;
    }

    /*
     * View scheduling opens unrelated asset prefixes in screen-value order,
     * not LMDB page order.  Kernel readahead on a multi-gigabyte PoP cache
     * therefore loads speculative pages and can evict anonymous scene data
     * while a large database is also being streamed.  Both databases are
     * reconstructible caches, so make commits visible immediately but defer
     * physical durability to their clean close.  A cold many-asset build
     * otherwise forces two filesystem syncs per asset (payload plus name
     * mapping), serializing an otherwise parallel preparation pipeline.
     */
    const size_t configuredCacheBytes = mesh_lod_cache_max_bytes();
    if (configuredCacheBytes) {
	internal->lodCache = bu_cache_open_with_options(
	    bu_vls_cstr(&lodCachePath), 1, configuredCacheBytes,
	    BU_CACHE_OPEN_NORDAHEAD | BU_CACHE_OPEN_DEFER_SYNC);
    }
    if (!internal->lodCache &&
	configuredCacheBytes > mesh_lod_cache_constrained_map_bytes()) {
	internal->lodCache = bu_cache_open_with_options(
	    bu_vls_cstr(&lodCachePath), 1,
	    mesh_lod_cache_constrained_map_bytes(),
	    BU_CACHE_OPEN_NORDAHEAD | BU_CACHE_OPEN_DEFER_SYNC);
    }
    if (!internal->lodCache &&
	mesh_lod_cache_constrained_map_bytes() >
	mesh_lod_cache_minimum_map_bytes()) {
	internal->lodCache = bu_cache_open_with_options(
	    bu_vls_cstr(&lodCachePath), 1,
	    mesh_lod_cache_minimum_map_bytes(),
	    BU_CACHE_OPEN_NORDAHEAD | BU_CACHE_OPEN_DEFER_SYNC);
    }
    internal->nameCache = bu_cache_open_with_options(
	bu_vls_cstr(&nameCachePath), 1, 0, BU_CACHE_OPEN_DEFER_SYNC);

    bu_vls_free(&lodCachePath);
    bu_vls_free(&nameCachePath);
    bu_vls_free(&fname);

    if (!internal->lodCache || !internal->nameCache) {
	mesh_lod_context_close(context);
	return NULL;
    }

    mesh_lod_context_registry()[registryKey] = context;
    return context;
}

static struct BObolMeshLodContext *
mesh_lod_context_create_for_db(struct db_i *dbip)
{
    if (!dbip)
	return NULL;

    char ctxName[MAXPATHLEN] = {0};
    if (dbip->dbi_filename) {
	/* One database file must have one cache namespace regardless of whether
	 * the client opened it through a relative or absolute spelling.  Path
	 * normalization alone does not resolve the current directory. */
	(void)bu_file_realpath(dbip->dbi_filename, ctxName);
    } else {
	snprintf(ctxName, sizeof(ctxName), "bobol_inmem_mesh_lod_%p",
		 (void *)dbip);
    }

    {
	std::lock_guard<std::mutex> guard(mesh_lod_context_registry_mutex());
	const auto hint = mesh_lod_database_context_hints().find(dbip);
	if (hint != mesh_lod_database_context_hints().end() &&
	    hint->second.databaseIdentity == ctxName) {
	    const auto context =
		mesh_lod_context_registry().find(hint->second.registryKey);
	    if (context != mesh_lod_context_registry().end()) {
		context->second->refs++;
		return context->second;
	    }
	}
    }

    struct BObolMeshLodContext *context =
	mesh_lod_context_create(ctxName);
    if (!context || !context->i || !context->i->registryKey)
	return context;
    {
	std::lock_guard<std::mutex> guard(mesh_lod_context_registry_mutex());
	auto &hints = mesh_lod_database_context_hints();
	if (hints.size() >= 256 && hints.find(dbip) == hints.end())
	    hints.clear();
	BObolMeshLodDatabaseContextHint &hint = hints[dbip];
	hint.databaseIdentity = ctxName;
	hint.registryKey = context->i->registryKey;
    }
    return context;
}

static bool
mesh_lod_name_cache_key(char *buffer, size_t bufferSize, const char *name)
{
    if (!buffer || !bufferSize || !name)
	return false;

    const size_t nameLength = strlen(name);
    unsigned long long hash = 0;
    if (nameLength >= 10) {
	hash = bu_data_hash(name, nameLength);
    } else {
	char padded[32] = {0};
	static const char padding[] = "GGGGGGGGGGGGG";
	memcpy(padded, name, nameLength);
	memcpy(padded + nameLength, padding, sizeof(padding) - 1);
	hash = bu_data_hash(
	    padded, nameLength + sizeof(padding) - 1);
    }

    const std::to_chars_result converted =
	std::to_chars(buffer, buffer + bufferSize, hash);
    static const char suffix[] = ":namekey";
    if (converted.ec != std::errc() ||
	static_cast<size_t>(buffer + bufferSize - converted.ptr) <
	    sizeof(suffix))
	return false;
    memcpy(converted.ptr, suffix, sizeof(suffix));
    return true;
}

static unsigned long long
mesh_lod_key_get(struct BObolMeshLodContext *context, const char *name)
{
    if (!context || !name)
	return 0;

    try {
	std::shared_lock<std::shared_mutex> lock(*context->i->nameMutex);
	const auto found = context->i->nameKeys->find(name);
	if (found != context->i->nameKeys->end())
	    return found->second;
    } catch (const std::bad_alloc &) {
	/* The process map is only a hint.  Continue to the authoritative disk
	 * lookup when even its temporary string key cannot be allocated. */
    }

    char keystr[32] = {0};
    if (!mesh_lod_name_cache_key(keystr, sizeof(keystr), name))
	return 0;

    void *data = NULL;
    std::shared_lock<std::shared_mutex> lock(*context->i->accessMutex);
    size_t dsize = bu_cache_get(&data, keystr,
				context->i->nameCache, NULL);
    lock.unlock();
    if (dsize != sizeof(uint64_t) || !data) {
	if (data)
	    bu_free(data, "invalid lod key data");
	return 0;
    }

    uint64_t diskKey = 0;
    memcpy(&diskKey, data, sizeof(diskKey));
    bu_free(data, "lod key data");

    const unsigned long long meshKey =
	static_cast<unsigned long long>(diskKey);
    /*
     * The on-disk name map is authoritative.  Caching a first lookup in the
     * process map is optional; never stall seven other cache readers merely
     * to install one hint while a 100k-asset warm scene is fanning out.
     */
    std::unique_lock<std::shared_mutex> memoryLock(
	*context->i->nameMutex, std::try_to_lock);
    if (memoryLock.owns_lock()) {
	try {
	    (*context->i->nameKeys)[name] = meshKey;
	} catch (const std::bad_alloc &) {
	    /* Never leave a possibly stale hint after reading the authoritative
	     * mapping.  A later lookup can repopulate the optional map. */
	    context->i->nameKeys->clear();
	}
    }
    return meshKey;
}

static int
mesh_lod_key_put(struct BObolMeshLodContext *context,
		 const char *name,
		 unsigned long long key)
{
    if (!context || !name || !key)
	return -1;

    char keystr[32] = {0};
    if (!mesh_lod_name_cache_key(keystr, sizeof(keystr), name))
	return -1;

    if (bobol_transaction_fault_requested(
	    BObolTransactionFaultPoint::DURABLE_CACHE_WRITE) ||
	bobol_transaction_fault_requested(
	    BObolTransactionFaultPoint::DURABLE_CACHE_COMMIT))
	return -1;

    const uint64_t diskKey = static_cast<uint64_t>(key);
    std::unique_lock<std::shared_mutex> lock(*context->i->accessMutex);
    size_t wsize = bu_cache_write((void *)&diskKey, sizeof(diskKey),
				  keystr,
				  context->i->nameCache, NULL);
    if (wsize > 0) {
	std::unique_lock<std::shared_mutex> memoryLock(
	    *context->i->nameMutex);
	try {
	    (*context->i->nameKeys)[name] = key;
	} catch (const std::bad_alloc &) {
	    /* Disk publication has committed.  Emptying the optional hints makes
	     * the next reader consult that authoritative mapping instead of a
	     * predecessor which happened to share this name. */
	    context->i->nameKeys->clear();
	}
    }
    lock.unlock();
    return (wsize > 0) ? 0 : -1;
}


static void
mesh_lod_active_pop_data_publish(struct BObolMeshLod *lod,
				 BObolPopState *state)
{
    if (!lod || !state)
	return;

    lod->fcnt = static_cast<int>(state->lodTris.size() / 3);
    lod->faces = state->lodTris.data();
    lod->points_orig = reinterpret_cast<const point_t *>(
			   state->lodTriPoints.data());
    lod->porig_cnt = static_cast<int>(state->lodTriPoints.size() / 3);
    lod->normals = (state->lodTriNormals.size() >=
		    state->lodTris.size() * 3) ?
		   reinterpret_cast<const vect_t *>(state->lodTriNormals.data()) : NULL;
    const std::vector<fastf_t> &displayPoints =
	state->lodTriPointsSnapped.empty() ?
	state->lodTriPoints : state->lodTriPointsSnapped;
    lod->points = reinterpret_cast<const point_t *>(displayPoints.data());
    lod->pcnt = static_cast<int>(displayPoints.size() / 3);
}

static unsigned long long
mesh_lod_cache_generate(struct BObolMeshLodContext *context,
			const point_t *vertices,
			size_t vertexCount,
			const vect_t *normals,
			const int *faces,
			size_t faceCount,
			unsigned long long userKey,
			bool shadedCullBackfaces,
			BObolMeshLodPreviewCallback preview = NULL,
			void *previewData = NULL,
			struct BObolMeshLodHierarchyInfo *generatedHierarchy = NULL)
{
    if (!context || !vertices || !vertexCount || !faces || !faceCount)
	return 0;

    BObolPopState state(context, vertices, vertexCount, normals, faces,
		  faceCount, userKey, shadedCullBackfaces,
		  NULL, preview, previewData);
    if (!state.isValid && getenv("BOBOL_DRAW_TIMING_VERBOSE"))
	bu_log("[obol-timing] pop cache generation failed: %s "
	       "(faces=%zu points=%zu)\n",
	       state.generationFailure() ? state.generationFailure() :
	       "unspecified generation failure", faceCount, vertexCount);
    if (state.isValid && generatedHierarchy)
	state.hierarchyInfo(generatedHierarchy);
    return state.isValid ? state.hash : 0;
}

static struct BObolMeshLod *
mesh_lod_create(struct BObolMeshLodContext *context,
		unsigned long long key)
{
    if (!context || !key)
	return NULL;

    BObolPopState *state = new (std::nothrow) BObolPopState(context, key);
    if (!state)
	return NULL;

    if (!state->isValid) {
	delete state;
	return NULL;
    }

    struct BObolMeshLod *lod;
    BU_GET(lod, struct BObolMeshLod);
    lod->context = context;
    lod->state = state;
    mesh_lod_active_data_clear(lod);
    VMOVE(lod->bmin, state->bbmin);
    VMOVE(lod->bmax, state->bbmax);
    state->lod = lod;
    return lod;
}

static struct BObolMeshLod *
mesh_lod_adopt_generated_state(struct BObolMeshLodContext *context,
			       BObolPopState *state)
{
    if (!context || !state || !state->isValid)
	return NULL;
    struct BObolMeshLod *lod;
    BU_GET(lod, struct BObolMeshLod);
    lod->context = context;
    lod->state = state;
    mesh_lod_active_data_clear(lod);
    VMOVE(lod->bmin, state->bbmin);
    VMOVE(lod->bmax, state->bbmax);
    state->lod = lod;
    return lod;
}

static int
mesh_lod_cut(struct BObolMeshLod *lod, int cut, int reset,
	       bool materializeSnapped = true)
{
    if (!lod || !lod->state)
	return -1;
    BObolPopState *state = lod->state;
    if (cut < 0)
	return state->currCut;

    if (reset)
	state->forceUpdate = true;
    if (!state->setCut(cut, materializeSnapped)) {
	mesh_lod_active_data_clear(lod);
	return -1;
    }

    if (state->currCut <= state->maxPopCut)
	mesh_lod_active_pop_data_publish(lod, state);

    return state->currCut;
}

static int
mesh_lod_payload_available(struct BObolMeshLodContext *context,
			   unsigned long long key)
{
    if (!context || !key)
	return 0;

    struct BObolMeshLod *lod = mesh_lod_create(context, key);
    if (!lod)
	return 0;

    lod->context = NULL;
    bobol_mesh_lod_destroy(lod);
    return 1;
}

static void
mesh_lod_status_current(struct db_i *dbip,
			struct BObolMeshLodContext *context,
			const char *name,
			struct BObolMeshLodCacheStatus *status)
{
    if (!status)
	return;

    bobol_mesh_lod_cache_status_init(status);
    if (!dbip || !name)
	return;

    struct directory *dp = db_lookup(dbip, name, LOOKUP_QUIET);
    status->directory_found = (dp != RT_DIR_NULL) ? 1 : 0;
    status->is_bot = (dp != RT_DIR_NULL &&
		      dp->d_minor_type == DB5_MINORTYPE_BRLCAD_BOT) ? 1 : 0;

    if (!context)
	return;

    status->cache_key = mesh_lod_key_get(context, name);
    status->has_cache_key = status->cache_key ? 1 : 0;
    status->has_cached_payload = mesh_lod_payload_available(
				     context, status->cache_key);
    status->stale_cache_entry = (status->has_cache_key &&
				 !status->has_cached_payload) ? 1 : 0;
}

static void
mesh_lod_cache_clear_context(struct BObolMeshLodContext *context)
{
    char dir[MAXPATHLEN];
    std::unique_lock<std::shared_mutex> lock;
    std::unique_lock<std::shared_mutex> nameLock;

    if (context && context->i && context->i->accessMutex) {
	lock =
	    std::unique_lock<std::shared_mutex>(*context->i->accessMutex);
	if (context->i->nameMutex)
	    nameLock =
		std::unique_lock<std::shared_mutex>(*context->i->nameMutex);
    }

    if (context) {
	context->i->nameKeys->clear();
	(void)bu_cache_clear_all(context->i->lodCache);
	(void)bu_cache_clear_all(context->i->nameCache);
	return;
    }

    bu_dir(dir, MAXPATHLEN, BU_DIR_CACHE, POP_CACHEDIR, NULL);
    bu_dirclear((const char *)dir);
}

static void
mesh_lod_name_cache_del(struct BObolMeshLodContext *context,
			const char *name)
{
    if (!context || !name)
	return;

    char keystr[32] = {0};
    if (!mesh_lod_name_cache_key(keystr, sizeof(keystr), name))
	return;

    /* Payloads are immutable and content-addressed.  Invalidating one edited
     * database name must therefore remove only its publication mapping: an
     * identical mesh under another name may still be using the same payload.
     * The old implementation scanned every payload and name-map key, deleted
     * the shared hierarchy, and invalidated all aliases. */
    std::unique_lock<std::shared_mutex> lock(*context->i->accessMutex);
    std::unique_lock<std::shared_mutex> nameLock(*context->i->nameMutex);
    if (bu_cache_remove(keystr, context->i->nameCache, NULL) == BRLCAD_OK)
	context->i->nameKeys->erase(name);
}

void
bobol_mesh_lod_cache_init(struct db_i *dbip, int verbose)
{
    if (!dbip)
	return;

    int completed = 0;
    int target = 0;
    struct directory *dp = RT_DIR_NULL;
    FOR_ALL_DIRECTORY_START(dp, dbip)
    if (dp->d_addr == RT_DIR_PHONY_ADDR)
	continue;
    if (dp->d_minor_type == DB5_MINORTYPE_BRLCAD_BOT)
	target++;
    FOR_ALL_DIRECTORY_END;

    int64_t start = bu_gettime();
    int64_t overallStart = start;
    FOR_ALL_DIRECTORY_START(dp, dbip)
    if (dp->d_addr == RT_DIR_PHONY_ADDR)
	continue;
    if (dp->d_minor_type != DB5_MINORTYPE_BRLCAD_BOT)
	continue;

    struct BObolMeshLodCacheStatus status =
	    BOBOL_MESH_LOD_CACHE_STATUS_INIT;
    if (bobol_mesh_lod_cache_status(dbip, dp->d_namep, &status) == BRLCAD_OK &&
	status.has_cache_key && status.has_cached_payload)
	continue;

    if (verbose > 1)
	bu_log("Processing(%d):  %s\n", completed + 1, dp->d_namep);

    (void)bobol_mesh_lod_cache_update(dbip, dp->d_namep);
    completed++;

    int64_t elapsed = bu_gettime() - start;
    fastf_t seconds = elapsed / 1000000.0;
    if (verbose > 1)
	bu_log("Completed. (%g seconds)", seconds);
    if (seconds > 5.0) {
	if (verbose) {
	    elapsed = bu_gettime() - overallStart;
	    seconds = elapsed / 1000000.0;
	    bu_log("LoD cache processing (%g seconds): completed %d of %d BoTs\n",
		   seconds, completed, target);
	}
	start = bu_gettime();
    }
    FOR_ALL_DIRECTORY_END;

    int64_t elapsed = bu_gettime() - overallStart;
    int totalSeconds = static_cast<int>(elapsed / 1000000);
    int totalMinutes = totalSeconds / 60;
    int totalHours = totalMinutes / 60;
    totalMinutes = totalMinutes % 60;
    totalSeconds = totalSeconds % 60;
    bu_log("Mesh LoD caching complete (Elapsed time: %02d:%02d:%02d)\n",
	   totalHours, totalMinutes, totalSeconds);
}

void
bobol_mesh_lod_cache_clear_database(struct db_i *dbip)
{
    struct BObolMeshLodContext *context = mesh_lod_context_create_for_db(dbip);
    if (!context)
	return;
    mesh_lod_cache_clear_context(context);
    mesh_lod_context_destroy(context);
}

void
bobol_mesh_lod_cache_clear_all(void)
{
    mesh_lod_cache_clear_context(NULL);
}

int
bobol_mesh_lod_cache_update(struct db_i *dbip, const char *name)
{
    return bobol_mesh_lod_cache_refresh(dbip, name, NULL);
}

void
bobol_mesh_lod_cache_status_init(struct BObolMeshLodCacheStatus *status)
{
    struct BObolMeshLodCacheStatus defaults =
	    BOBOL_MESH_LOD_CACHE_STATUS_INIT;
    if (status)
	*status = defaults;
}

int
bobol_mesh_lod_cache_status(struct db_i *dbip,
			      const char *name,
			      struct BObolMeshLodCacheStatus *status)
{
    if (!dbip || !name || !status)
	return BRLCAD_ERROR;

    struct BObolMeshLodContext *context = mesh_lod_context_create_for_db(dbip);

    if (!context)
	return BRLCAD_ERROR;

    mesh_lod_status_current(dbip, context, name, status);
    mesh_lod_context_destroy(context);
    return BRLCAD_OK;
}

int
bobol_mesh_lod_cache_summary(struct db_i *dbip,
			       struct BObolMeshLodCacheSummary *summary)
{
    if (summary) {
	const struct BObolMeshLodCacheSummary defaults =
	    BOBOL_MESH_LOD_CACHE_SUMMARY_INIT;
	*summary = defaults;
    }
    if (!dbip || !summary)
	return BRLCAD_ERROR;

    struct BObolMeshLodContext *context =
	mesh_lod_context_create_for_db(dbip);
    if (!context) {
	/* Cache storage may be intentionally disabled or unavailable.  Coverage
	 * remains a meaningful database query in that state: every BoT is simply
	 * missing rather than the status operation itself failing. */
	struct directory *dp = RT_DIR_NULL;
	FOR_ALL_DIRECTORY_START(dp, dbip)
	if (dp->d_addr != RT_DIR_PHONY_ADDR &&
	    dp->d_minor_type == DB5_MINORTYPE_BRLCAD_BOT)
	    summary->database_bot_count++;
	FOR_ALL_DIRECTORY_END;
	summary->missing_bot_count = summary->database_bot_count;
	summary->all_bots_mapped =
	    summary->database_bot_count == 0 ? 1 : 0;
	return BRLCAD_OK;
    }

    /* One immutable LMDB snapshot turns a 150k-object readiness query from
     * 150k transactions plus 150k hierarchy opens into lightweight indexed
     * name lookups.  Retain the context access lock so a concurrent database
     * cache clear cannot invalidate the cache handle under this operation. */
    struct bu_cache_txn *transaction = NULL;
    std::shared_lock<std::shared_mutex> lock(*context->i->accessMutex);
    struct directory *dp = RT_DIR_NULL;
    FOR_ALL_DIRECTORY_START(dp, dbip)
    if (dp->d_addr == RT_DIR_PHONY_ADDR ||
	dp->d_minor_type != DB5_MINORTYPE_BRLCAD_BOT)
	continue;

    summary->database_bot_count++;
    char keystr[32] = {0};
    if (!mesh_lod_name_cache_key(keystr, sizeof(keystr), dp->d_namep))
	continue;
    void *data = NULL;
    const size_t dsize = bu_cache_get(&data, keystr,
	context->i->nameCache, &transaction);
    if (dsize == sizeof(uint64_t) && data) {
	uint64_t key = 0;
	memcpy(&key, data, sizeof(key));
	if (key)
	    summary->mapped_bot_count++;
    }
    FOR_ALL_DIRECTORY_END;
    bu_cache_get_done(&transaction);
    lock.unlock();

    summary->missing_bot_count = summary->database_bot_count -
	summary->mapped_bot_count;
    summary->all_bots_mapped = summary->missing_bot_count == 0 ? 1 : 0;
    mesh_lod_context_destroy(context);
    return BRLCAD_OK;
}

int
bobol_mesh_lod_cache_invalidate(struct db_i *dbip,
				  const char *name,
				  struct BObolMeshLodCacheStatus *status)
{
    struct BObolMeshLodCacheStatus current =
	    BOBOL_MESH_LOD_CACHE_STATUS_INIT;

    if (status)
	bobol_mesh_lod_cache_status_init(status);
    if (!dbip || !name)
	return BRLCAD_ERROR;

    struct BObolMeshLodContext *context = mesh_lod_context_create_for_db(dbip);
    if (!context) {
	if (getenv("BOBOL_DRAW_TIMING_VERBOSE"))
	    bu_log("[obol-timing] pop cache invalidate unavailable for %s: "
		   "cache context is unavailable\n", name);
	return BRLCAD_ERROR;
    }

    mesh_lod_status_current(dbip, context, name, &current);
    if (current.has_cache_key) {
	current.cleared_cache_entry = 1;
	current.cleared_cache_key = current.cache_key;
	mesh_lod_name_cache_del(context, name);
	current.cache_key = 0;
	current.has_cache_key = 0;
	current.has_cached_payload = 0;
	current.stale_cache_entry = 0;
    }

    if (status)
	*status = current;
    mesh_lod_context_destroy(context);
    return BRLCAD_OK;
}

static int
mesh_lod_cache_refresh_impl(struct db_i *dbip, const char *name,
			    const struct rt_bot_internal *stagedBot,
			    bool preferSerializedSource,
			    bool forceRefresh,
			    struct BObolMeshLodCacheStatus *status,
			    struct BObolMeshLod **generatedLod,
			    const struct BObolMeshLodPreviewRequest *previewRequest,
			    BObolMeshLodPreviewCallback preview,
			    void *previewData)
{
    struct BObolMeshLodCacheStatus current =
	    BOBOL_MESH_LOD_CACHE_STATUS_INIT;

    if (status)
	bobol_mesh_lod_cache_status_init(status);
    if (generatedLod)
	*generatedLod = NULL;
    if (!dbip || !name)
	return BRLCAD_ERROR;

    struct BObolMeshLodContext *context = mesh_lod_context_create_for_db(dbip);
    if (!context) {
	if (getenv("BOBOL_DRAW_TIMING_VERBOSE"))
	    bu_log("[obol-timing] pop cache refresh unavailable for %s: "
		   "cache context is unavailable\n", name);
	return BRLCAD_ERROR;
    }

    mesh_lod_status_current(dbip, context, name, &current);
    if (getenv("BOBOL_DRAW_TIMING_VERBOSE"))
	bu_log("[obol-timing] pop cache refresh begin for %s: "
	       "force=%d serialized=%d mapped=%d payload=%d stale=%d\n",
	       name, forceRefresh ? 1 : 0, preferSerializedSource ? 1 : 0,
	       current.has_cache_key, current.has_cached_payload,
	       current.stale_cache_entry);
    if (!forceRefresh && current.has_cache_key &&
	current.has_cached_payload && !current.stale_cache_entry) {
	if (status)
	    *status = current;
	mesh_lod_context_destroy(context);
	return BRLCAD_OK;
    }
    struct directory *dp = db_lookup(dbip, name, LOOKUP_QUIET);
    current.directory_found = (dp != RT_DIR_NULL) ? 1 : 0;
    current.is_bot = (dp != RT_DIR_NULL &&
		      dp->d_minor_type == DB5_MINORTYPE_BRLCAD_BOT) ? 1 : 0;
    if (dp == RT_DIR_NULL || dp->d_minor_type != DB5_MINORTYPE_BRLCAD_BOT) {
	if (getenv("BOBOL_DRAW_TIMING_VERBOSE"))
	    bu_log("[obol-timing] pop cache refresh unavailable for %s: "
		   "directory=%d bot=%d\n", name,
		   dp != RT_DIR_NULL ? 1 : 0,
		   dp != RT_DIR_NULL &&
		   dp->d_minor_type == DB5_MINORTYPE_BRLCAD_BOT ? 1 : 0);
	if (current.has_cache_key) {
	    current.cleared_cache_entry = 1;
	    current.cleared_cache_key = current.cache_key;
	    mesh_lod_name_cache_del(context, name);
	    current.cache_key = 0;
	    current.has_cache_key = 0;
	    current.has_cached_payload = 0;
	    current.stale_cache_entry = 0;
	}
	if (status)
	    *status = current;
	mesh_lod_context_destroy(context);
	return BRLCAD_OK;
    }

    struct rt_db_internal dbintern;
    RT_DB_INTERNAL_INIT(&dbintern);
    bool ownsInternal = false;
    const struct rt_bot_internal *bot = stagedBot;
    BObolSerializedBotView serializedSource;
    struct bu_mapped_file *serializedSourceMap = NULL;
    const bool useSerializedSource = !bot && preferSerializedSource;
    if (useSerializedSource &&
	!mesh_lod_serialized_bot_open(dbip, dp, serializedSource,
	    &serializedSourceMap)) {
	if (getenv("BOBOL_DRAW_TIMING_VERBOSE"))
	    bu_log("[obol-timing] pop cache refresh unavailable for %s: "
		   "checked serialized source view is unavailable\n", name);
	if (status)
	    *status = current;
	mesh_lod_context_destroy(context);
	return BRLCAD_ERROR;
    }
    if (!bot && !useSerializedSource) {
	if (rt_db_get_internal(&dbintern, dp, dbip, NULL) < 0) {
	    if (getenv("BOBOL_DRAW_TIMING_VERBOSE"))
		bu_log("[obol-timing] pop cache refresh unavailable for %s: "
		       "source import failed\n", name);
	    mesh_lod_context_destroy(context);
	    return BRLCAD_ERROR;
	}
	ownsInternal = true;
	if (dbintern.idb_minor_type != DB5_MINORTYPE_BRLCAD_BOT) {
	    if (getenv("BOBOL_DRAW_TIMING_VERBOSE"))
		bu_log("[obol-timing] pop cache refresh unavailable for %s: "
		       "imported source is not a BoT\n", name);
	    rt_db_free_internal(&dbintern);
	    mesh_lod_context_destroy(context);
	    return BRLCAD_ERROR;
	}
	bot = static_cast<const struct rt_bot_internal *>(dbintern.idb_ptr);
    }
    if (bot)
	RT_BOT_CK_MAGIC(bot);

    BObolPopState *generatedState = NULL;
    struct BObolMeshLodHierarchyInfo generatedHierarchy =
	BOBOL_MESH_LOD_HIERARCHY_INFO_INIT;
    unsigned long long key = 0;
    bool sourceLimited = false;
    if (useSerializedSource) {
	const bool cullBackfaces =
	    serializedSource.mode == RT_BOT_SOLID &&
	    serializedSource.orientation != RT_BOT_UNORIENTED;
	try {
	    generatedState = new (std::nothrow) BObolPopState(context,
		serializedSource, serializedSourceMap, 0, cullBackfaces,
		previewRequest, preview,
		previewData);
	    if (generatedState)
		serializedSourceMap = NULL;
	    if (!generatedState && getenv("BOBOL_LOD_TRACE_SERIALIZED_SOURCE"))
		bu_log("BObol serialized BoT preparation could not allocate its "
		       "initial state: %s\n", name);
	    if (!generatedState && serializedSourceMap) {
		bu_close_mapped_file(serializedSourceMap);
		serializedSourceMap = NULL;
	    }
	    if (generatedState && !generatedState->isValid &&
		getenv("BOBOL_LOD_TRACE_SERIALIZED_SOURCE"))
		bu_log("BObol serialized BoT preparation declined %s: %s\n",
		       name, generatedState->generationFailure() ?
		       generatedState->generationFailure() : "unknown reason");
	    key = generatedState && generatedState->isValid ?
		generatedState->hash : 0;
	    if (generatedState && generatedState->isValid)
		generatedState->hierarchyInfo(&generatedHierarchy);
	    sourceLimited = generatedState && generatedState->isValid &&
		generatedState->sourceLimited();
	} catch (const std::bad_alloc &) {
	    if (getenv("BOBOL_LOD_TRACE_SERIALIZED_SOURCE"))
		bu_log("BObol serialized BoT preparation exhausted allocation "
		       "budget: %s\n", name);
	    delete generatedState;
	    generatedState = NULL;
	    if (serializedSourceMap)
		bu_close_mapped_file(serializedSourceMap);
	    serializedSourceMap = NULL;
	}
    } else {
	const point_t *sourceVertices =
	    reinterpret_cast<const point_t *>(bot->vertices);
	const int *sourceFaces = bot->faces;
	const size_t sourceVertexCount = bot->num_vertices;
	const size_t sourceFaceCount = bot->num_faces;
	const unsigned char sourceMode = bot->mode;
	const unsigned char sourceOrientation = bot->orientation;
	if (!mesh_lod_arrays_validate(sourceFaces, sourceFaceCount,
			  sourceVertices, sourceVertexCount,
			  sourceVertices, sourceVertexCount, NULL, NULL, NULL)) {
	    if (getenv("BOBOL_DRAW_TIMING_VERBOSE"))
		bu_log("[obol-timing] pop cache refresh unavailable for %s: "
		       "source mesh arrays are invalid\n", name);
	    if (ownsInternal)
		rt_db_free_internal(&dbintern);
	    if (status)
		*status = current;
	    mesh_lod_context_destroy(context);
	    return BRLCAD_ERROR;
	}

    /* Obol's cull-safe contract is exterior CCW.  The BoT's authored
     * mode/orientation is the source of that semantic fact; proving it again
     * with bg_trimesh_solid2 sorts every half edge and used roughly 40% of
     * Lucy's true-cold CPU before any usable PoP prefix could be published.
     *
     * An explicitly oriented solid may therefore opt into culling directly.
     * An unoriented or non-solid BoT remains two-sided.  Topology validation
     * belongs in authoring/validation workflows (and may populate these
     * properties ahead of drawing), not on the interactive display critical
     * path. */
    std::vector<int> normalizedFaces;
    const int *cacheFaces = sourceFaces;
    bool flippedWinding = sourceOrientation == RT_BOT_CW;
    const auto applyWinding = [&]() {
	if (!flippedWinding) {
	    normalizedFaces.clear();
	    cacheFaces = sourceFaces;
	    return;
	}
	normalizedFaces.resize(sourceFaceCount * 3);
	for (size_t faceIndex = 0; faceIndex < sourceFaceCount; faceIndex++) {
	    normalizedFaces[3 * faceIndex] = sourceFaces[3 * faceIndex];
	    normalizedFaces[3 * faceIndex + 1] =
		sourceFaces[3 * faceIndex + 2];
	    normalizedFaces[3 * faceIndex + 2] =
		sourceFaces[3 * faceIndex + 1];
	}
	cacheFaces = normalizedFaces.data();
    };
    applyWinding();

    const bool cullBackfaces =
	sourceMode == RT_BOT_SOLID &&
	sourceOrientation != RT_BOT_UNORIENTED;

    std::vector<fastf_t> authoredNormals;
    const vect_t *botNormals =
	mesh_lod_bot_authored_normals(
	    authoredNormals, bot, cacheFaces, flippedWinding) ?
	reinterpret_cast<const vect_t *>(authoredNormals.data()) : NULL;

    try {
	if (generatedLod) {
	    generatedState = new (std::nothrow) BObolPopState(
		context, sourceVertices, sourceVertexCount,
		botNormals, cacheFaces, sourceFaceCount, 0,
		cullBackfaces, previewRequest, preview, previewData);
	    key = generatedState && generatedState->isValid ?
		generatedState->hash : 0;
	    if (generatedState && generatedState->isValid)
		generatedState->hierarchyInfo(&generatedHierarchy);
	    sourceLimited = generatedState && generatedState->isValid &&
		generatedState->sourceLimited();
	    if (generatedState && !generatedState->isValid &&
		getenv("BOBOL_DRAW_TIMING_VERBOSE"))
		bu_log("[obol-timing] pop cache generation declined %s: %s\n",
		       name, generatedState->generationFailure() ?
		       generatedState->generationFailure() : "unknown reason");
	} else {
	    key = mesh_lod_cache_generate(
		context, sourceVertices, sourceVertexCount,
		botNormals, cacheFaces, sourceFaceCount, 0,
		cullBackfaces, preview, previewData, &generatedHierarchy);
	}
    } catch (const std::bad_alloc &) {
	/* A display cache miss is recoverable.  In particular, do not turn a
	 * serialized-source admission into an uncaught allocator failure while
	 * building its temporary PoP classification. */
	if (getenv("BOBOL_DRAW_TIMING_VERBOSE"))
	    bu_log("[obol-timing] pop cache generation exhausted allocation "
		   "budget for %s\n", name);
	delete generatedState;
	generatedState = NULL;
	key = 0;
    }
    }
	if (!key || (!sourceLimited &&
		     mesh_lod_key_put(context, dp->d_namep, key) != 0)) {
	if (getenv("BOBOL_DRAW_TIMING_VERBOSE"))
	    bu_log("[obol-timing] pop cache refresh failed for %s: %s\n",
		   name, key ? "mapping write failed" :
		   "generation produced no cache key");
	delete generatedState;
	if (ownsInternal)
	    rt_db_free_internal(&dbintern);
	if (status)
	    *status = current;
	mesh_lod_context_destroy(context);
	return BRLCAD_ERROR;
    }

    if (!sourceLimited && current.has_cache_key &&
	current.cache_key != key) {
	current.cleared_cache_entry = 1;
	current.cleared_cache_key = current.cache_key;
    }

    const uint64_t generatedPointCount = useSerializedSource ?
	static_cast<uint64_t>(serializedSource.vertexCount) :
	static_cast<uint64_t>(bot->num_vertices);
    const uint64_t generatedFaceCount = useSerializedSource ?
	static_cast<uint64_t>(serializedSource.faceCount) :
	static_cast<uint64_t>(bot->num_faces);
    if (generatedHierarchy.oriented_bounds_valid == 1 &&
	bobol_mesh_lod_oriented_bounds_validate(&generatedHierarchy))
	(void)bobol_draw_lod_asset_oriented_bounds_publish(
	    dbip, name, generatedFaceCount, generatedPointCount,
	    generatedHierarchy.quantization_min,
	    generatedHierarchy.quantization_max,
	    generatedHierarchy.oriented_bounds);

    if (generatedState) {
	struct BObolMeshLod *lod =
	    mesh_lod_adopt_generated_state(context, generatedState);
	const int initialCut = generatedState->sourceLimited() ?
	    generatedState->maximumAvailableCut() : generatedState->minPopCut;
	const bool prefixReady = lod &&
	    (generatedState->spatialLeafPayload() ||
	     generatedState->materializeInitialPrefix(initialCut));
	if (!prefixReady) {
	    if (getenv("BOBOL_DRAW_TIMING_VERBOSE"))
		bu_log("[obol-timing] pop cache refresh failed for %s: "
		       "adopted=%d spatial=%d initial_cut=%d min_cut=%d "
		       "max_cut=%d source_limited=%d reason=%s\n",
		       name, lod ? 1 : 0,
		       generatedState->spatialLeafPayload() ? 1 : 0,
		       initialCut, generatedState->minPopCut,
		       generatedState->maximumAvailableCut(),
		       generatedState->sourceLimited() ? 1 : 0,
		       generatedState->generationFailure() ?
		       generatedState->generationFailure() : "none");
	    if (lod) {
		lod->context = NULL;
		bobol_mesh_lod_destroy(lod);
	    } else {
		delete generatedState;
	    }
	    if (ownsInternal)
		rt_db_free_internal(&dbintern);
	    if (status)
		*status = current;
	    mesh_lod_context_destroy(context);
	    return BRLCAD_ERROR;
	}
	mesh_lod_active_pop_data_publish(lod, generatedState);
	generatedState->releaseGenerationScratch();
	*generatedLod = lod;
    }

    if (ownsInternal)
	rt_db_free_internal(&dbintern);

    current.cache_key = key;
    current.has_cache_key = 1;
    current.has_cached_payload = generatedLod && *generatedLod ?
	1 : (!sourceLimited && mesh_lod_payload_available(context, key));
    current.stale_cache_entry = current.has_cached_payload ? 0 : 1;
    current.generated_cache_entry = current.has_cached_payload ? 1 : 0;
    if (status)
	*status = current;

    if (!generatedLod || !*generatedLod)
	mesh_lod_context_destroy(context);
    return current.has_cached_payload ? BRLCAD_OK : BRLCAD_ERROR;
}

int
bobol_mesh_lod_cache_refresh(struct db_i *dbip,
			       const char *name,
			       struct BObolMeshLodCacheStatus *status)
{
    return mesh_lod_cache_refresh_impl(
	dbip, name, NULL, false, true, status, NULL, NULL, NULL, NULL);
}

struct BObolMeshLod *
bobol_mesh_lod_cache_refresh_open(
    struct db_i *dbip,
    const char *name,
    const struct rt_bot_internal *bot,
    struct BObolMeshLodCacheStatus *status,
    const struct BObolMeshLodPreviewRequest *previewRequest,
    BObolMeshLodPreviewCallback preview,
    void *previewData)
{
    struct BObolMeshLod *lod = NULL;
    if (mesh_lod_cache_refresh_impl(
	    dbip, name, bot, false, false, status, &lod,
	    previewRequest, preview, previewData) != BRLCAD_OK) {
	if (lod)
	    bobol_mesh_lod_destroy(lod);
	return NULL;
    }
    if (lod)
	return lod;
    if (status && status->has_cache_key)
	return bobol_mesh_lod_get_cached_prefix(
	    dbip, status->cache_key);
    return bobol_mesh_lod_get_named_cached_prefix(dbip, name);
}

struct BObolMeshLod *
bobol_mesh_lod_cache_refresh_serialized_open(
    struct db_i *dbip,
    const char *name,
    struct BObolMeshLodCacheStatus *status,
    const struct BObolMeshLodPreviewRequest *previewRequest,
    BObolMeshLodPreviewCallback preview,
    void *previewData)
{
    struct BObolMeshLod *lod = NULL;
    if (mesh_lod_cache_refresh_impl(
	    dbip, name, NULL, true, false, status, &lod,
	    previewRequest, preview, previewData) != BRLCAD_OK) {
	if (lod)
	    bobol_mesh_lod_destroy(lod);
	return NULL;
    }
    if (lod)
	return lod;
    if (status && status->has_cache_key)
	return bobol_mesh_lod_get_cached_prefix(dbip, status->cache_key);
    return bobol_mesh_lod_get_named_cached_prefix(dbip, name);
}

static int
mesh_lod_cache_store_mesh_impl(
    struct db_i *dbip,
    const char *name,
    const point_t *vertices,
    size_t vertexCount,
    const vect_t *normals,
    const int *faces,
    size_t faceCount,
    unsigned long long userKey,
    int shadedCullBackfaces,
    struct BObolMeshLodCacheStatus *status,
    bool preserveVariants)
{
    struct BObolMeshLodCacheStatus current =
	    BOBOL_MESH_LOD_CACHE_STATUS_INIT;

    if (status)
	bobol_mesh_lod_cache_status_init(status);
    if (!dbip || !name)
	return BRLCAD_ERROR;

    struct BObolMeshLodContext *context = mesh_lod_context_create_for_db(dbip);
    if (!context) {
	if (getenv("BOBOL_DRAW_TIMING_VERBOSE"))
	    bu_log("[obol-timing] pop cache store unavailable for %s: "
		   "cache context is unavailable\n", name);
	return BRLCAD_ERROR;
	}

    mesh_lod_status_current(dbip, context, name, &current);
    const char *arrayFailure = NULL;
    const bool arraysValid = vertices && vertexCount && faces && faceCount &&
	mesh_lod_arrays_validate(faces, faceCount, vertices, vertexCount,
	    vertices, vertexCount, NULL, NULL, NULL, &arrayFailure);
    if (!current.directory_found || !arraysValid) {
	if (getenv("BOBOL_DRAW_TIMING_VERBOSE")) {
	    if (!current.directory_found)
		bu_log("[obol-timing] pop cache store unavailable for %s: "
		       "database object was not found\n", name);
	    else
		bu_log("[obol-timing] pop input rejected for %s: %s "
		       "(faces=%zu points=%zu)\n", name,
		       arrayFailure ? arrayFailure : "invalid mesh arrays",
		       faceCount, vertexCount);
	}
	if (status)
	    *status = current;
	mesh_lod_context_destroy(context);
	return BRLCAD_ERROR;
    }

    if (current.has_cache_key && current.has_cached_payload &&
	current.cache_key == userKey) {
	if (status)
	    *status = current;
	mesh_lod_context_destroy(context);
	return BRLCAD_OK;
    }

    /* The caller owns the cull-safety decision.  Re-running a complete
     * half-edge manifold proof here makes cache population scale as a second
     * full topology build and defeats progressive time-to-first-content. */
    const bool cullBackfaces = shadedCullBackfaces != 0;

    struct BObolMeshLodHierarchyInfo generatedHierarchy =
	BOBOL_MESH_LOD_HIERARCHY_INFO_INIT;
    unsigned long long key = mesh_lod_cache_generate(
				 context, vertices, vertexCount, normals, faces,
				 faceCount, userKey, cullBackfaces, NULL, NULL,
				 &generatedHierarchy);
    const int keyStored = key ? mesh_lod_key_put(context, name, key) : -1;
    if (!key || keyStored != 0) {
	if (getenv("BOBOL_DRAW_TIMING_VERBOSE"))
	    bu_log("[obol-timing] pop cache %s for %s "
		   "(faces=%zu points=%zu)\n",
		   key ? "mapping write failed" : "generation failed", name,
		   faceCount, vertexCount);
	if (status)
	    *status = current;
	mesh_lod_context_destroy(context);
	return BRLCAD_ERROR;
    }

    if (!preserveVariants && current.has_cache_key &&
	current.cache_key != key) {
	current.cleared_cache_entry = 1;
	current.cleared_cache_key = current.cache_key;
    }

    current.cache_key = key;
    current.has_cache_key = 1;
    current.has_cached_payload = mesh_lod_payload_available(context, key);
    current.stale_cache_entry = current.has_cached_payload ? 0 : 1;
    current.generated_cache_entry = current.has_cached_payload ? 1 : 0;
    if (current.has_cached_payload &&
	generatedHierarchy.oriented_bounds_valid == 1 &&
	bobol_mesh_lod_oriented_bounds_validate(&generatedHierarchy))
	(void)bobol_draw_lod_asset_oriented_bounds_publish(
	    dbip, name, static_cast<uint64_t>(faceCount),
	    static_cast<uint64_t>(vertexCount),
	    generatedHierarchy.quantization_min,
	    generatedHierarchy.quantization_max,
	    generatedHierarchy.oriented_bounds);
    if (status)
	*status = current;

    if (!current.has_cached_payload && getenv("BOBOL_DRAW_TIMING_VERBOSE"))
	bu_log("[obol-timing] pop cache store failed for %s: "
	       "generated hierarchy could not be reopened\n", name);

    mesh_lod_context_destroy(context);
    return current.has_cached_payload ? BRLCAD_OK : BRLCAD_ERROR;
}

int
bobol_mesh_lod_cache_store_mesh(
    struct db_i *dbip,
    const char *name,
    const point_t *vertices,
    size_t vertexCount,
    const vect_t *normals,
    const int *faces,
    size_t faceCount,
    unsigned long long userKey,
    int shadedCullBackfaces,
    struct BObolMeshLodCacheStatus *status)
{
    return mesh_lod_cache_store_mesh_impl(dbip, name, vertices, vertexCount,
	normals, faces, faceCount, userKey, shadedCullBackfaces, status,
	false);
}

int
bobol_mesh_lod_cache_store_mesh_variant(
    struct db_i *dbip,
    const char *name,
    const point_t *vertices,
    size_t vertexCount,
    const vect_t *normals,
    const int *faces,
    size_t faceCount,
    unsigned long long userKey,
    int shadedCullBackfaces,
    struct BObolMeshLodCacheStatus *status)
{
    return mesh_lod_cache_store_mesh_impl(dbip, name, vertices, vertexCount,
	normals, faces, faceCount, userKey, shadedCullBackfaces, status,
	true);
}

int
bobol_mesh_lod_cache_store_feature_edges(
    struct db_i *dbip,
    unsigned long long cacheKey,
    const float *segmentPoints,
    size_t segmentPointCount)
{
    if (!dbip || !cacheKey || !segmentPoints || segmentPointCount < 2 ||
	(segmentPointCount & 1u) != 0)
	return BRLCAD_ERROR;

    struct BObolMeshLodContext *context = mesh_lod_context_create_for_db(dbip);
    if (!context)
	return BRLCAD_ERROR;

    char keystr[40] = {0};
    snprintf(keystr, sizeof(keystr), "fedge:%016llx", cacheKey);
    const size_t byteSize = segmentPointCount * 3 * sizeof(float);
    std::unique_lock<std::shared_mutex> lock(*context->i->accessMutex);
    const size_t written = bu_cache_write(
	const_cast<float *>(segmentPoints), byteSize, keystr,
	context->i->nameCache, NULL);
    lock.unlock();
    mesh_lod_context_destroy(context);
    return written == byteSize ? BRLCAD_OK : BRLCAD_ERROR;
}

int
bobol_mesh_lod_cache_load_feature_edges(
    struct db_i *dbip,
    unsigned long long cacheKey,
    float **segmentPointsOut,
    size_t *segmentPointCountOut)
{
    if (segmentPointsOut)
	*segmentPointsOut = NULL;
    if (segmentPointCountOut)
	*segmentPointCountOut = 0;
    if (!dbip || !cacheKey || !segmentPointsOut || !segmentPointCountOut)
	return 0;

    struct BObolMeshLodContext *context = mesh_lod_context_create_for_db(dbip);
    if (!context)
	return 0;

    char keystr[40] = {0};
    snprintf(keystr, sizeof(keystr), "fedge:%016llx", cacheKey);
    void *data = NULL;
    std::shared_lock<std::shared_mutex> lock(*context->i->accessMutex);
    const size_t dsize = bu_cache_get(&data, keystr,
	context->i->nameCache, NULL);
    lock.unlock();
    mesh_lod_context_destroy(context);
    if (!data || dsize < 6 * sizeof(float) ||
	(dsize % (6 * sizeof(float))) != 0) {
	if (data)
	    bu_free(data, "invalid feature edge cache data");
	return 0;
    }

    *segmentPointsOut = static_cast<float *>(data);
    *segmentPointCountOut = dsize / (3 * sizeof(float));
    return 1;
}

struct BObolMeshLod *
bobol_mesh_lod_get(struct db_i *dbip, const char *name)
{
    if (!dbip || !name)
	return NULL;

    struct BObolMeshLodContext *context = mesh_lod_context_create_for_db(dbip);
    if (!context)
	return NULL;

    struct directory *dp = db_lookup(dbip, name, LOOKUP_QUIET);
    if (dp == RT_DIR_NULL) {
	mesh_lod_context_destroy(context);
	return NULL;
    }

    unsigned long long key = mesh_lod_key_get(context, name);
    if (!key) {
	mesh_lod_context_destroy(context);
	return NULL;
    }

    struct BObolMeshLod *lod = mesh_lod_create(context, key);
    if (!lod) {
	mesh_lod_context_destroy(context);
	return NULL;
    }

    return lod;
}

struct BObolMeshLod *
bobol_mesh_lod_get_named_cached_prefix(struct db_i *dbip,
				       const char *name)
{
    if (!dbip || !name || !name[0])
	return NULL;

    struct BObolMeshLodContext *context =
	mesh_lod_context_create_for_db(dbip);
    if (!context)
	return NULL;

    const unsigned long long key = mesh_lod_key_get(context, name);
    if (!key) {
	mesh_lod_context_destroy(context);
	return NULL;
    }

    struct BObolMeshLod *lod = mesh_lod_create(context, key);
    if (!lod) {
	mesh_lod_context_destroy(context);
	return NULL;
    }
    return lod;
}

struct BObolMeshLod *
bobol_mesh_lod_get_cached_prefix(struct db_i *dbip,
				 unsigned long long cacheKey)
{
    if (!dbip || !cacheKey)
	return NULL;

    struct BObolMeshLodContext *context =
	mesh_lod_context_create_for_db(dbip);
    if (!context)
	return NULL;

    struct BObolMeshLod *lod = mesh_lod_create(context, cacheKey);
    if (!lod) {
	mesh_lod_context_destroy(context);
	return NULL;
    }
    return lod;
}

unsigned long long
bobol_mesh_lod_cache_key_get(const struct BObolMeshLod *lod)
{
    return lod && lod->state ? lod->state->hash : 0;
}

int
bobol_mesh_lod_load_cut(struct BObolMeshLod *lod, int cut, int reset)
{
    if (!lod || !lod->state || cut < lod->state->minPopCut ||
	cut > lod->state->maxPopCut)
	return -1;
    return mesh_lod_cut(lod, cut, reset);
}

int
bobol_mesh_lod_load_resident_cut(struct BObolMeshLod *lod, int cut,
	int reset)
{
    if (!lod || !lod->state || cut < lod->state->minPopCut ||
	cut > lod->state->maxPopCut)
	return -1;
    return mesh_lod_cut(lod, cut, reset, false);
}

int
bobol_mesh_lod_read_resident_suffix(struct BObolMeshLod *lod,
	int residentCut, int targetCut,
	BObolMeshLodSuffixCallback callback, void *callbackData)
{
    if (!lod || !lod->state || !callback)
	return 0;
    residentCut = std::max(residentCut, lod->state->minPopCut);
    targetCut = std::min(targetCut, lod->state->maxPopCut);
    return lod->state->readSuffix(
	residentCut, targetCut, callback, callbackData) ? 1 : 0;
}

int
bobol_mesh_lod_read_chunk_prefixes(struct BObolMeshLod *lod,
	const uint32_t *chunkIds, size_t chunkCount, int cut,
	BObolMeshLodChunkCallback callback, void *callbackData)
{
    if (!lod || !lod->state || !chunkIds || !chunkCount || !callback ||
	cut < lod->state->minPopCut || cut > lod->state->maxPopCut)
	return 0;
    return lod->state->readChunks(
	chunkIds, chunkCount, cut, callback, callbackData) ? 1 : 0;
}

struct BObolMeshLod *
bobol_mesh_lod_clone_reader(const struct BObolMeshLod *lod)
{
    if (!lod || !lod->state || !lod->context || !lod->state->isValid ||
	!lod->state->hash)
	return NULL;

    BObolMeshLodContext *context = lod->context;
    {
	/* mesh_lod_create() consumes one context reference.  Retain it while the
	 * source handle is known alive, then perform cache/header I/O outside the
	 * registry critical section. */
	std::lock_guard<std::mutex> guard(mesh_lod_context_registry_mutex());
	if (!context->refs)
	    return NULL;
	context->refs++;
    }
    BObolMeshLod *reader = mesh_lod_create(context, lod->state->hash);
    if (!reader)
	mesh_lod_context_destroy(context);
    return reader;
}

int
bobol_mesh_lod_current_cut(const struct BObolMeshLod *lod)
{
    return (lod && lod->state) ? lod->state->currCut : -1;
}

int
bobol_mesh_lod_has_active_data(const struct BObolMeshLod *lod)
{
    return (lod && lod->faces && lod->fcnt > 0 &&
	    lod->points && lod->pcnt > 0 &&
	    lod->points_orig && lod->porig_cnt > 0) ? 1 : 0;
}

int
bobol_mesh_lod_data_get(const struct BObolMeshLod *lod,
			  struct BObolMeshLodData *data)
{
    if (!data)
	return 0;

    memset(data, 0, sizeof(*data));
    if (!lod)
	return 0;

    data->faces = lod->faces;
    data->face_count = (lod->fcnt > 0) ? static_cast<size_t>(lod->fcnt) : 0;
    data->points = lod->points;
    data->point_count = (lod->pcnt > 0) ? static_cast<size_t>(lod->pcnt) : 0;
    data->points_orig = lod->points_orig;
    data->point_orig_count = (lod->porig_cnt > 0) ?
			     static_cast<size_t>(lod->porig_cnt) : 0;
    data->normals = lod->normals;
    data->normal_count = (lod->normals && data->face_count) ?
			 data->face_count * 3 : 0;
    VMOVE(data->bmin, lod->bmin);
    VMOVE(data->bmax, lod->bmax);

    return bobol_mesh_lod_has_active_data(lod);
}

void
bobol_mesh_lod_info_init(struct BObolMeshLodInfo *info)
{
    struct BObolMeshLodInfo defaults = BOBOL_MESH_LOD_INFO_INIT;
    if (info)
	*info = defaults;
}

int
bobol_mesh_lod_info_get(const struct BObolMeshLod *lod,
			  struct BObolMeshLodInfo *info)
{
    if (!info)
	return 0;

    bobol_mesh_lod_info_init(info);
    if (!lod || !lod->state)
	return 0;

    info->active_cut = lod->state->currCut;
    info->face_count = (lod->fcnt > 0) ? static_cast<size_t>(lod->fcnt) : 0;
    info->point_count = (lod->pcnt > 0) ? static_cast<size_t>(lod->pcnt) : 0;
    info->point_orig_count = (lod->porig_cnt > 0) ?
			     static_cast<size_t>(lod->porig_cnt) : 0;
    info->normal_count = (lod->normals && info->face_count) ?
			 info->face_count * 3 : 0;
    info->has_faces = (lod->faces && info->face_count) ? 1 : 0;
    info->has_points = (lod->points && info->point_count) ? 1 : 0;
    info->has_original_points =
	(lod->points_orig && info->point_orig_count) ? 1 : 0;
    info->has_snapped_points =
	(info->has_points && info->has_original_points &&
	 lod->points != lod->points_orig) ? 1 : 0;
    info->has_normals = (lod->normals && info->normal_count) ? 1 : 0;
    info->shaded_cull_backfaces =
	(lod->state->shadedCullBackfaces &&
	 lod->state->currCut <= lod->state->maxPopCut) ? 1 : 0;
    VMOVE(info->bmin, lod->bmin);
    VMOVE(info->bmax, lod->bmax);

    return info->has_faces && info->has_points && info->has_original_points;
}

void
bobol_mesh_lod_hierarchy_info_init(
    struct BObolMeshLodHierarchyInfo *info)
{
    struct BObolMeshLodHierarchyInfo defaults =
	BOBOL_MESH_LOD_HIERARCHY_INFO_INIT;
    if (info)
	*info = defaults;
}

int
bobol_mesh_lod_hierarchy_info_get(
    const struct BObolMeshLod *lod,
    struct BObolMeshLodHierarchyInfo *info)
{
    if (!info)
	return 0;
    bobol_mesh_lod_hierarchy_info_init(info);
    if (!lod || !lod->state)
	return 0;

    lod->state->hierarchyInfo(info);
    return info->min_cut >= 0 && info->max_cut >= info->min_cut;
}

int
bobol_mesh_lod_source_limited(const struct BObolMeshLod *lod)
{
    return lod && lod->state && lod->state->sourceLimited() ? 1 : 0;
}

int
bobol_mesh_lod_select_cut(
    const struct BObolMeshLodHierarchyInfo *hierarchy,
    double projectedPixelDiameter,
    double targetPixelError)
{
    if (!hierarchy || hierarchy->min_cut < 0 ||
	hierarchy->max_cut < hierarchy->min_cut ||
	hierarchy->cut_count !=
	    static_cast<uint32_t>(hierarchy->max_cut + 1) ||
	!std::isfinite(projectedPixelDiameter) ||
	!std::isfinite(targetPixelError) ||
	projectedPixelDiameter <= 0.0 || targetPixelError <= 0.0)
	return -1;
    double extentSquared = 0.0;
    for (int axis = 0; axis < 3; ++axis) {
	const double extent = hierarchy->quantization_max[axis] -
	    hierarchy->quantization_min[axis];
	if (!std::isfinite(extent) || extent < 0.0)
	    return -1;
	extentSquared += extent * extent;
    }
    const double extent = std::sqrt(extentSquared);
    if (!(extent > 0.0))
	return hierarchy->max_cut;
    const double maximumObjectError =
	targetPixelError * extent / projectedPixelDiameter;
    int low = hierarchy->min_cut;
    int high = hierarchy->max_cut;
    while (low < high) {
	const int middle = low + (high - low) / 2;
	if (hierarchy->cuts[middle].object_error <= maximumObjectError)
	    high = middle;
	else
	    low = middle + 1;
    }
    return low;
}

void
bobol_mesh_lod_memshrink(struct BObolMeshLod *lod)
{
    if (!lod || !lod->state)
	return;

    if (lod->state->currCut > lod->state->maxPopCut)
	return;

    lod->state->shrinkMemory();
    lod->state->forceUpdate = true;
    mesh_lod_active_data_clear(lod);
}

size_t
bobol_mesh_lod_resident_bytes(const struct BObolMeshLod *lod)
{
    if (!lod || !lod->state)
	return 0;
    const size_t stateBytes = lod->state->residentBytes();
    return stateBytes > SIZE_MAX - sizeof(*lod) ?
	SIZE_MAX : sizeof(*lod) + stateBytes;
}

size_t
bobol_mesh_lod_resident_prefix_bytes(const struct BObolMeshLod *lod)
{
    return lod && lod->state ?
	lod->state->residentPrefixBytes() : 0;
}

void
bobol_mesh_lod_destroy(struct BObolMeshLod *lod)
{
    if (!lod)
	return;

    BObolMeshLodContext *context = lod->context;
    delete lod->state;
    lod->state = NULL;
    lod->context = NULL;
    BU_PUT(lod, struct BObolMeshLod);
    mesh_lod_context_destroy(context);
}
