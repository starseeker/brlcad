/*    D A T A B A S E _ S O U R C E _ M E S H _ P R E F I L L . C P P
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

#include "BObol/BMeshLodCache.h"
#include "database_source_mesh_geometry_private.h"
#include "database_source_realization_private.h"
#include "parallel_budget_private.h"
#include "performance_private.h"

#include "bg/pca.h"
#include "bu/datetime.h"
#include "bu/parallel.h"
#include "bu/str.h"
#include "raytrace.h"
#include "rt/db_fullpath.h"
#include "rt/tree.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <limits>
#include <memory>
#include <string>
#include <thread>
#include <unordered_map>
#include <unordered_set>
#include <vector>

struct compact_mesh_prefill_job {
    compact_mesh_prefill_job(void) :
	ownsInternal(false),
	lodBacked(false),
	geometryTransform(SbMatrix::identity()),
	representative(NULL),
	success(false)
    {
	RT_DB_INTERNAL_INIT(&intern);
    }

    ~compact_mesh_prefill_job(void)
    {
	if (ownsInternal)
	    rt_db_free_internal(&intern);
    }

    struct directory *dp = NULL;
    struct rt_db_internal intern;
    bool ownsInternal;
    std::string cacheKey;
    std::string path;
    std::string sourceType;
    Obol::PartGeometryBuilder geometry;
    bool lodBacked;
    BObolSourceMeshRequest sourceMeshRequest;
    /* A non-null representative means this job reuses its immutable geometry
     * under geometryTransform rather than building a second mesh payload. */
    SbMatrix geometryTransform;
    compact_mesh_prefill_job *representative;
    bool success;
};

struct compact_mesh_prefill_collect {
    SoBRLDatabaseSource *source = NULL;
    BObolDatabaseSourceRealizationCache *cache = NULL;
    std::vector<std::unique_ptr<compact_mesh_prefill_job>> jobs;
    std::unordered_set<std::string> seen;
    SbString diagnostic;
    int failed = 0;
    /* Optional cancel handle: when set and cancelled, the walk stops gathering
     * new leaves so a cancelled deferred realization job aborts promptly. */
    const BObolCompactOccurrenceStream *cancel = NULL;
};

/* True when a streaming realization has been cancelled -- used to bail out of the
 * prefill's parallel phases promptly instead of finishing the whole batch. */
static inline bool
compact_mesh_prefill_cancelled(const BObolCompactOccurrenceStream *cancel)
{
    return cancel && cancel->isCancelled();
}

static union tree *
compact_mesh_prefill_collect_leaf(struct db_tree_state *tsp,
	const struct db_full_path *pathp, struct directory *dp,
	void *clientData)
{
    compact_mesh_prefill_collect *collect =
	static_cast<compact_mesh_prefill_collect *>(clientData);
    if (!collect || !collect->source || !collect->cache || !tsp ||
	!tsp->ts_dbip || !pathp || !dp)
	return TREE_NULL;

    if (compact_mesh_prefill_cancelled(collect->cancel))
	return make_nop_tree();

    SbBox3f cacheBounds;
    std::string cacheKey = realize_geometry_cache_key(dp);
    source_lod_cache_key_append(cacheKey, collect->source, cacheBounds,
	dp->d_minor_type == DB5_MINORTYPE_BRLCAD_BREP);
    if (!collect->seen.insert(cacheKey).second)
	return make_nop_tree();
    if (collect->cache->findMeshVListCadGeometry(cacheKey) ||
	collect->cache->findMeshCadGeometry(cacheKey))
	return make_nop_tree();

    /* Only record the unique leaf here; the expensive rt_db_get_internal import
     * (and the type-dependent wire/special filter that needs it) is deferred to
     * a parallel pass in compact_mesh_prefill_cache, since concurrent reads of
     * the in-memory realization snapshot are lock-free. */
    std::unique_ptr<compact_mesh_prefill_job> job(
	new compact_mesh_prefill_job);
    job->dp = dp;
    job->cacheKey = cacheKey;
    char *path = db_path_to_string(pathp);
    if (path) {
	job->path = path;
	bu_free(path, "compact mesh prefill path");
    }
    collect->jobs.push_back(std::move(job));
    return make_nop_tree();
}

static const struct rt_bot_internal *
compact_mesh_prefill_bot(const compact_mesh_prefill_job &job)
{
    if (job.intern.idb_type != ID_BOT || !job.intern.idb_ptr)
	return NULL;
    return static_cast<const struct rt_bot_internal *>(job.intern.idb_ptr);
}

bool
database_source_terminal_empty_bot(const struct rt_db_internal *intern)
{
    if (!intern || intern->idb_type != ID_BOT || !intern->idb_ptr)
	return false;
    const struct rt_bot_internal *bot =
	static_cast<const struct rt_bot_internal *>(intern->idb_ptr);
    /* A zero-face BoT has no drawable surface.  It is a valid no-op leaf,
     * commonly produced when a partial conversion cannot facetize one source
     * component.  A face-bearing BoT with missing vertices remains malformed
     * and follows the ordinary hard-failure path. */
    return bot->num_faces == 0;
}

static bool
compact_mesh_prefill_bot_cacheable(const struct rt_bot_internal *bot)
{
    /* Authored corner normals are geometry data.  A future extension can
     * transform and verify them, but never substitute them silently. */
    return bot && bot->vertices && bot->faces && bot->num_vertices > 0 &&
	bot->num_faces > 0 &&
	!(bot->bot_flags & (RT_BOT_HAS_SURFACE_NORMALS | RT_BOT_HAS_TEXTURE_UVS));
}

static bool
compact_mesh_prefill_bot_semantics_match(const struct rt_bot_internal *first,
	const struct rt_bot_internal *second)
{
    return compact_mesh_prefill_bot_cacheable(first) &&
	compact_mesh_prefill_bot_cacheable(second) &&
	first->mode == second->mode && first->orientation == second->orientation;
}


static bool
compact_mesh_prefill_pca_bucket(std::array<int64_t, 3> &bucket,
	const struct bg_pca_frame &frame)
{
    for (size_t i = 0; i < bucket.size(); i++) {
	const double value = static_cast<double>(frame.singular_values[i]);
	if (value <= SMALL_FASTF) {
	    bucket[i] = std::numeric_limits<int64_t>::min();
	    continue;
	}
	const double scaled = log2(value) * 4096.0;
	if (!std::isfinite(scaled) ||
	    scaled > static_cast<double>(std::numeric_limits<int64_t>::max()) ||
	    scaled < static_cast<double>(std::numeric_limits<int64_t>::min()))
	    return false;
	bucket[i] = static_cast<int64_t>(llround(scaled));
    }
    return true;
}

static std::string
compact_mesh_prefill_pca_bucket_key(const struct rt_bot_internal *bot,
	const std::array<int64_t, 3> &bucket)
{
    char key[256] = {0};
    snprintf(key, sizeof(key), "%zu:%zu:%u:%u:%" PRId64 ":%" PRId64 ":%" PRId64,
	bot->num_vertices, bot->num_faces, static_cast<unsigned int>(bot->mode),
	static_cast<unsigned int>(bot->orientation), bucket[0], bucket[1],
	bucket[2]);
    return key;
}

/* Per-job PCA data, precomputed in parallel (phase 1) so the serial match pass
 * (phase 2) never recomputes a signature. */
struct compact_mesh_prefill_pca {
    struct bg_trimesh_pca_signature signature;
    std::array<int64_t, 3> bucket;
    fastf_t comparisonTolerance;
    bool eligible;
};

static void
compact_mesh_prefill_find_transformed_reuse(
	std::vector<std::unique_ptr<compact_mesh_prefill_job>> &jobs,
	const BObolCompactOccurrenceStream *cancel)
{
    const size_t jobCount = jobs.size();
    if (!jobCount)
	return;

    /* Phase 1 (parallel): PCA signature + bucket per job.  Each entry is written
     * by exactly one thread and bg_trimesh_pca_get_signature only reads its
     * input mesh, so this parallelizes safely across distinct jobs. */
    std::vector<compact_mesh_prefill_pca> pca(jobCount);
    const auto computeSignature = [&](size_t i) {
	compact_mesh_prefill_pca &entry = pca[i];
	entry.eligible = false;
	entry.comparisonTolerance = VUNITIZE_TOL;
	const compact_mesh_prefill_job *job = jobs[i].get();
	const struct rt_bot_internal *bot = job ?
	    compact_mesh_prefill_bot(*job) : NULL;
	if (!compact_mesh_prefill_bot_cacheable(bot))
	    return;
	if (bg_trimesh_pca_get_signature(&entry.signature, bot->faces,
		bot->num_faces, reinterpret_cast<const point_t *>(bot->vertices),
		bot->num_vertices, VUNITIZE_TOL, 1.0e-6) != BRLCAD_OK)
	    return;
	if (!compact_mesh_prefill_pca_bucket(entry.bucket, entry.signature.frame))
	    return;
	/* PCA accumulation and a baked xpush transform both incur floating-point
	 * error proportional to object scale.  VUNITIZE_TOL alone is far too
	 * strict for million-unit meshes.  Validate every vertex and identical
	 * topology, but allow one part per billion of characteristic extent. */
	const double characteristicExtent =
	    static_cast<double>(entry.signature.frame.singular_values[0]) /
	    sqrt(static_cast<double>(bot->num_vertices));
	if (std::isfinite(characteristicExtent) && characteristicExtent > 0.0)
	    entry.comparisonTolerance = static_cast<fastf_t>(std::max(
		static_cast<double>(VUNITIZE_TOL),
		characteristicExtent * 1.0e-9));
	entry.eligible = true;
    };

    size_t threadCount = bu_avail_cpus();
    if (threadCount < 1)
	threadCount = 1;
    if (threadCount > jobCount)
	threadCount = jobCount;
    BObolParallelBudgetLease pcaBudget;
    if (threadCount > 1)
	threadCount = 1 + pcaBudget.tryAcquireHelpers(threadCount - 1);
    if (threadCount > 1) {
	std::atomic<size_t> cursor(0);
	auto poolWorker = [&]() {
	    for (size_t i = cursor.fetch_add(1); i < jobCount;
		 i = cursor.fetch_add(1)) {
		if (compact_mesh_prefill_cancelled(cancel))
		    return;
		computeSignature(i);
	    }
	};
	std::vector<std::thread> pool;
	try {
	    pool.reserve(threadCount - 1);
	    for (size_t t = 0; t + 1 < threadCount; t++)
		pool.emplace_back(poolWorker);
	} catch (...) {
	    /* The caller participates below and drains any work not claimed by
	     * successfully started helpers. */
	}
	poolWorker();
	for (std::thread &thread : pool)
	    thread.join();
    } else {
	for (size_t i = 0; i < jobCount &&
	     !compact_mesh_prefill_cancelled(cancel); i++)
	    computeSignature(i);
    }
    pcaBudget.release();
    if (compact_mesh_prefill_cancelled(cancel))
	return;

    /* Phase 2 (serial): match each eligible job against earlier representatives
     * using the precomputed signatures; identity of a representative is its job
     * index.  Processing in job order keeps the result deterministic and
     * identical to the former single-pass form. */
    std::unordered_map<unsigned long long, std::vector<size_t>> candidates;
    std::unordered_map<std::string, std::vector<size_t>> broadCandidates;
    for (size_t i = 0; i < jobCount; i++) {
	if (!pca[i].eligible)
	    continue;
	compact_mesh_prefill_job *job = jobs[i].get();
	const struct rt_bot_internal *bot = compact_mesh_prefill_bot(*job);
	const struct bg_trimesh_pca_signature &signature = pca[i].signature;
	const std::array<int64_t, 3> &bucket = pca[i].bucket;

	const auto matchesCandidate = [&](size_t candidateJob) {
	    compact_mesh_prefill_job *representative = jobs[candidateJob].get();
	    const struct rt_bot_internal *representativeBot =
		compact_mesh_prefill_bot(*representative);
	    const struct bg_trimesh_pca_signature &representativeSignature =
		pca[candidateJob].signature;
	    if (representative->lodBacked != job->lodBacked ||
		!compact_mesh_prefill_bot_semantics_match(representativeBot, bot) ||
		bg_trimesh_pca_equal(&representativeSignature,
		    representativeBot->faces, representativeBot->num_faces,
		    reinterpret_cast<const point_t *>(representativeBot->vertices),
		    representativeBot->num_vertices, &signature, bot->faces,
		    bot->num_faces, reinterpret_cast<const point_t *>(bot->vertices),
		    bot->num_vertices, std::max(pca[candidateJob].
			comparisonTolerance, pca[i].comparisonTolerance)) != 0)
		return false;

	    mat_t representativeToCandidate;
	    if (bg_pca_frame_relative_matrix(representativeToCandidate,
		&representativeSignature.frame, &signature.frame) != BRLCAD_OK)
		return false;
	    job->representative = representative;
	    job->geometryTransform = mat_to_sbmatrix(representativeToCandidate);
	    return true;
	};

	bool reused = false;
	const auto found = candidates.find(signature.hash);
	if (found != candidates.end()) {
	    for (size_t candidateJob : found->second) {
		if (matchesCandidate(candidateJob)) {
		    reused = true;
		    break;
		}
	    }
	}
	if (!reused) {
	    for (int xoffset = -1; xoffset <= 1 && !reused; xoffset++) {
		for (int yoffset = -1; yoffset <= 1 && !reused; yoffset++) {
		    for (int zoffset = -1; zoffset <= 1 && !reused; zoffset++) {
			std::array<int64_t, 3> nearby = bucket;
			const int offsets[3] = {xoffset, yoffset, zoffset};
			bool valid = true;
			for (size_t axis = 0; axis < nearby.size(); axis++) {
			    if (nearby[axis] == std::numeric_limits<int64_t>::min())
				continue;
			    if ((offsets[axis] > 0 && nearby[axis] >
				std::numeric_limits<int64_t>::max() - offsets[axis]) ||
				(offsets[axis] < 0 && nearby[axis] <
				std::numeric_limits<int64_t>::min() - offsets[axis])) {
				valid = false;
				break;
			    }
			    nearby[axis] += offsets[axis];
			}
			if (!valid)
			    continue;
			const auto broadFound = broadCandidates.find(
			    compact_mesh_prefill_pca_bucket_key(bot, nearby));
			if (broadFound == broadCandidates.end())
			    continue;
			for (size_t candidateJob : broadFound->second) {
			    if (matchesCandidate(candidateJob)) {
				reused = true;
				break;
			    }
			}
		    }
		}
	    }
	}
	if (reused)
	    continue;

	candidates[signature.hash].push_back(i);
	broadCandidates[compact_mesh_prefill_pca_bucket_key(bot, bucket)].push_back(
	    i);
    }
}

static void
compact_mesh_prefill_release_internal(compact_mesh_prefill_job &job)
{
    if (!job.ownsInternal)
	return;
    rt_db_free_internal(&job.intern);
    RT_DB_INTERNAL_INIT(&job.intern);
    job.ownsInternal = false;
}

/* Importing every xpush-expanded copy before matching defeats reuse on the
 * models where it matters most: the temporary internals alone may exceed
 * memory.  This bounded path imports one candidate at a time, retains only
 * unmatched static representatives, and releases every LoD-backed internal
 * once its canonical source identity and rigid placement are known. */
static void
compact_mesh_prefill_import_filter_reuse_bounded(
	compact_mesh_prefill_collect &collect, struct db_i *dbip)
{
    std::vector<std::unique_ptr<compact_mesh_prefill_job>> &jobs =
	collect.jobs;
    if (jobs.empty() || !dbip)
	return;

    const int drawMode = source_record_draw_mode(collect.source);
    std::vector<std::unique_ptr<compact_mesh_prefill_job>> kept;
    kept.reserve(jobs.size());
    std::vector<compact_mesh_prefill_pca> pca;
    pca.reserve(jobs.size());
    std::unordered_map<unsigned long long, std::vector<size_t>> candidates;
    std::unordered_map<std::string, std::vector<size_t>> broadCandidates;

    for (std::unique_ptr<compact_mesh_prefill_job> &jobPtr : jobs) {
	if (compact_mesh_prefill_cancelled(collect.cancel))
	    break;
	compact_mesh_prefill_job &imported = *jobPtr;
	if (rt_db_get_internal(&imported.intern, imported.dp, dbip, NULL) < 0 ||
	    !internal_payload_magic_valid(&imported.intern)) {
	    collect.failed = 1;
	    if (collect.diagnostic.getLength() == 0)
		collect.diagnostic.sprintf(
		    "%s: compact mesh internal fetch failed",
		    imported.path.empty() ?
			(imported.dp ? imported.dp->d_namep : "?") :
			imported.path.c_str());
	    continue;
	}
	imported.ownsInternal = true;
	imported.sourceType = primitive_type_label(&imported.intern);

	const int internalType = imported.intern.idb_type;
	if (database_source_terminal_empty_bot(&imported.intern)) {
	    compact_mesh_prefill_release_internal(imported);
	    continue;
	}
	const bool wireInstead =
	    (drawMode == BOBOL_LOD_DRAW_WIRE ||
	     (drawMode == BOBOL_LOD_DRAW_SHADED_BOTS &&
	      (!imported.intern.idb_meth ||
	       !imported.intern.idb_meth->ft_indexed_face_set))) &&
	    internalType != ID_BOT;
	const bool special = internalType == ID_MATERIAL ||
	    internalType == ID_PNTS ||
	    primitive_uses_wire_in_mesh_mode(internalType);
	if (wireInstead || special) {
	    compact_mesh_prefill_release_internal(imported);
	    continue;
	}
	if (internalType == ID_BOT &&
	    collect.source->lodBotThreshold.getValue() > 0) {
	    const struct rt_bot_internal *bot =
		static_cast<const struct rt_bot_internal *>(
		    imported.intern.idb_ptr);
	    if (bot && bot->num_faces >=
		collect.source->lodBotThreshold.getValue() &&
		cad_source_mesh_request_from_bot(imported.sourceMeshRequest, bot) &&
		cad_wire_part_geometry_from_aabb(
		    imported.sourceMeshRequest.bounds, imported.geometry)) {
		imported.sourceMeshRequest.meshAssetPath =
		    imported.path.c_str();
		imported.sourceMeshRequest.meshAssetName =
		    imported.dp && imported.dp->d_namep ?
			imported.dp->d_namep : "";
		imported.lodBacked = true;
		imported.success = true;
	    }
	}

	kept.push_back(std::move(jobPtr));
	const size_t i = kept.size() - 1;
	compact_mesh_prefill_job *job = kept[i].get();
	pca.emplace_back();
	compact_mesh_prefill_pca &entry = pca.back();
	entry.eligible = false;
	entry.comparisonTolerance = VUNITIZE_TOL;
	const struct rt_bot_internal *bot = compact_mesh_prefill_bot(*job);
	if (!compact_mesh_prefill_bot_cacheable(bot) ||
	    bg_trimesh_pca_get_signature(&entry.signature, bot->faces,
		bot->num_faces,
		reinterpret_cast<const point_t *>(bot->vertices),
		bot->num_vertices, VUNITIZE_TOL, 1.0e-6) != BRLCAD_OK ||
	    !compact_mesh_prefill_pca_bucket(entry.bucket,
		entry.signature.frame)) {
	    if (job->lodBacked)
		compact_mesh_prefill_release_internal(*job);
	    continue;
	}
	const double characteristicExtent =
	    static_cast<double>(entry.signature.frame.singular_values[0]) /
	    sqrt(static_cast<double>(bot->num_vertices));
	if (std::isfinite(characteristicExtent) && characteristicExtent > 0.0)
	    entry.comparisonTolerance = static_cast<fastf_t>(std::max(
		static_cast<double>(VUNITIZE_TOL),
		characteristicExtent * 1.0e-9));
	entry.eligible = true;

	const auto matchesCandidate = [&](size_t candidateJob) {
	    compact_mesh_prefill_job *representative =
		kept[candidateJob].get();
	    bool releaseRepresentative = false;
	    if (representative && !representative->ownsInternal) {
		if (rt_db_get_internal(&representative->intern,
			representative->dp, dbip, NULL) < 0 ||
		    !internal_payload_magic_valid(&representative->intern))
		    return false;
		representative->ownsInternal = true;
		releaseRepresentative = true;
	    }
	    const struct rt_bot_internal *representativeBot =
		compact_mesh_prefill_bot(*representative);
	    bool matched = representativeBot &&
		representative->lodBacked == job->lodBacked &&
		compact_mesh_prefill_bot_semantics_match(representativeBot,
		    bot) &&
		bg_trimesh_pca_equal(&pca[candidateJob].signature,
		    representativeBot->faces, representativeBot->num_faces,
		    reinterpret_cast<const point_t *>(
			representativeBot->vertices),
		    representativeBot->num_vertices, &entry.signature,
		    bot->faces, bot->num_faces,
		    reinterpret_cast<const point_t *>(bot->vertices),
		    bot->num_vertices, std::max(
			pca[candidateJob].comparisonTolerance,
			entry.comparisonTolerance)) == 0;
	    if (!matched) {
		if (releaseRepresentative)
		    compact_mesh_prefill_release_internal(*representative);
		return false;
	    }
	    mat_t representativeToCandidate;
	    matched = bg_pca_frame_relative_matrix(representativeToCandidate,
		&pca[candidateJob].signature.frame,
		&entry.signature.frame) == BRLCAD_OK;
	    if (releaseRepresentative)
		compact_mesh_prefill_release_internal(*representative);
	    if (!matched)
		return false;
	    job->representative = representative;
	    job->geometryTransform =
		mat_to_sbmatrix(representativeToCandidate);
	    return true;
	};

	bool reused = false;
	const auto found = candidates.find(entry.signature.hash);
	if (found != candidates.end()) {
	    for (size_t candidateJob : found->second) {
		if (matchesCandidate(candidateJob)) {
		    reused = true;
		    break;
		}
	    }
	}
	if (!reused) {
	    for (int xoffset = -1; xoffset <= 1 && !reused; xoffset++) {
		for (int yoffset = -1; yoffset <= 1 && !reused; yoffset++) {
		    for (int zoffset = -1; zoffset <= 1 && !reused;
			 zoffset++) {
			std::array<int64_t, 3> nearby = entry.bucket;
			const int offsets[3] = {xoffset, yoffset, zoffset};
			for (size_t axis = 0; axis < nearby.size(); axis++)
			    if (nearby[axis] !=
				std::numeric_limits<int64_t>::min())
				nearby[axis] += offsets[axis];
			const auto broadFound = broadCandidates.find(
			    compact_mesh_prefill_pca_bucket_key(bot, nearby));
			if (broadFound == broadCandidates.end())
			    continue;
			for (size_t candidateJob : broadFound->second) {
			    if (matchesCandidate(candidateJob)) {
				reused = true;
				break;
			    }
			}
		    }
		}
	    }
	}
	if (reused) {
	    job->success = true;
	    compact_mesh_prefill_release_internal(*job);
	    continue;
	}
	candidates[entry.signature.hash].push_back(i);
	broadCandidates[compact_mesh_prefill_pca_bucket_key(
	    bot, entry.bucket)].push_back(i);
	if (job->lodBacked)
	    compact_mesh_prefill_release_internal(*job);
    }

    jobs.swap(kept);
    /* Progressive jobs have already produced their box and canonical source
     * request.  The managed provider will import only the one representative
     * whose PoP cache is actually requested. */
    for (std::unique_ptr<compact_mesh_prefill_job> &job : jobs)
	if (job && job->lodBacked)
	    compact_mesh_prefill_release_internal(*job);
}

struct compact_mesh_prefill_workers {
    std::vector<std::unique_ptr<compact_mesh_prefill_job>> *jobs = NULL;
    struct bg_tess_tol ttol = BG_TESS_TOL_INIT_ZERO;
    struct bn_tol tol = BN_TOL_INIT_TOL;
    const BObolCompactOccurrenceStream *cancel = NULL;
};


/* Convert one collected prefill job's in-memory internal to compact geometry.
 * Only reads job.intern and writes job.geometry/job.success -- no shared state,
 * so BOT jobs run safely in parallel.  NMG tessellation (rt_obj_tess, used for
 * non-BOT non-indexed primitives) is NOT thread-safe (BU_SETJUMP/NMG globals),
 * so those jobs must stay on one thread (see compact_mesh_prefill_realize). */
static void
compact_mesh_prefill_realize_job(compact_mesh_prefill_job &job,
	const compact_mesh_prefill_workers *workers)
{
    if (job.lodBacked && job.success)
	return;
    if (job.representative) {
	job.success = true;
	return;
    }
    if (job.intern.idb_type == ID_BOT) {
	job.success = cad_mesh_part_geometry_from_bot(
	    static_cast<const struct rt_bot_internal *>(job.intern.idb_ptr),
	    job.geometry) != 0;
	return;
    }
    if (job.intern.idb_meth && job.intern.idb_meth->ft_indexed_face_set)
	job.success = cad_mesh_part_geometry_from_primitive_face_set(
	    &job.intern, &workers->ttol, &workers->tol, job.geometry) != 0;
    if (!job.success)
	job.success = cad_mesh_part_geometry_from_tessellated_internal(
	    &job.intern, &workers->ttol, &workers->tol, job.geometry) != 0;
}

static void
compact_mesh_prefill_realize(compact_mesh_prefill_workers *workers)
{
    if (!workers || !workers->jobs)
	return;
    std::vector<std::unique_ptr<compact_mesh_prefill_job>> &jobs =
	*workers->jobs;

    /* BOT-copy jobs are pure in-memory transforms and parallelize safely;
     * everything else (NMG tessellation, indexed-face-set) stays serial for
     * thread-safety.  Representatives carry no work. */
    std::vector<size_t> parallelJobs;
    std::vector<size_t> serialJobs;
    parallelJobs.reserve(jobs.size());
    for (size_t i = 0; i < jobs.size(); i++) {
	compact_mesh_prefill_job &job = *jobs[i];
	if (!job.representative && job.intern.idb_type == ID_BOT)
	    parallelJobs.push_back(i);
	else
	    serialJobs.push_back(i);
    }

    size_t threadCount = bu_avail_cpus();
    if (threadCount < 1)
	threadCount = 1;
    if (threadCount > parallelJobs.size())
	threadCount = parallelJobs.size();
    BObolParallelBudgetLease realizationBudget;
    if (threadCount > 1)
	threadCount = 1 +
	    realizationBudget.tryAcquireHelpers(threadCount - 1);

    if (threadCount > 1) {
	std::atomic<size_t> cursor(0);
	auto poolWorker = [&]() {
	    for (size_t k = cursor.fetch_add(1); k < parallelJobs.size();
		 k = cursor.fetch_add(1)) {
		if (compact_mesh_prefill_cancelled(workers->cancel))
		    return;
		compact_mesh_prefill_realize_job(*jobs[parallelJobs[k]],
		    workers);
	    }
	};
	std::vector<std::thread> pool;
	try {
	    pool.reserve(threadCount - 1);
	    for (size_t t = 0; t + 1 < threadCount; t++)
		pool.emplace_back(poolWorker);
	} catch (...) {
	}
	poolWorker();
	for (std::thread &thread : pool)
	    thread.join();
    } else {
	for (size_t idx : parallelJobs) {
	    if (compact_mesh_prefill_cancelled(workers->cancel))
		return;
	    compact_mesh_prefill_realize_job(*jobs[idx], workers);
	}
    }
    realizationBudget.release();

    for (size_t idx : serialJobs) {
	if (compact_mesh_prefill_cancelled(workers->cancel))
	    return;
	compact_mesh_prefill_realize_job(*jobs[idx], workers);
    }
}

/* Import each gathered unique leaf's internal in parallel (concurrent reads of
 * the in-memory realization snapshot are lock-free), then serially drop the
 * jobs the main walk handles instead (wire/special primitives) and flag any
 * import failure.  Imports are the bulk of the former serial collect. */
static void
compact_mesh_prefill_import_and_filter(compact_mesh_prefill_collect &collect,
	struct db_i *dbip)
{
    std::vector<std::unique_ptr<compact_mesh_prefill_job>> &jobs = collect.jobs;
    const size_t jobCount = jobs.size();
    if (!jobCount || !dbip)
	return;

    const auto importJob = [&](size_t i) {
	compact_mesh_prefill_job &job = *jobs[i];
	if (rt_db_get_internal(&job.intern, job.dp, dbip, NULL) >= 0 &&
	    internal_payload_magic_valid(&job.intern)) {
	    job.ownsInternal = true;
	    job.sourceType = primitive_type_label(&job.intern);
	}
    };

    size_t threadCount = bu_avail_cpus();
    if (threadCount < 1)
	threadCount = 1;
    if (threadCount > jobCount)
	threadCount = jobCount;
    BObolParallelBudgetLease importBudget;
    if (threadCount > 1)
	threadCount = 1 + importBudget.tryAcquireHelpers(threadCount - 1);
    if (threadCount > 1) {
	std::atomic<size_t> cursor(0);
	auto poolWorker = [&]() {
	    for (size_t i = cursor.fetch_add(1); i < jobCount;
		 i = cursor.fetch_add(1)) {
		if (compact_mesh_prefill_cancelled(collect.cancel))
		    return;
		importJob(i);
	    }
	};
	std::vector<std::thread> pool;
	try {
	    pool.reserve(threadCount - 1);
	    for (size_t t = 0; t + 1 < threadCount; t++)
		pool.emplace_back(poolWorker);
	} catch (...) {
	}
	poolWorker();
	for (std::thread &thread : pool)
	    thread.join();
    } else {
	for (size_t i = 0; i < jobCount; i++) {
	    if (compact_mesh_prefill_cancelled(collect.cancel))
		return;
	    importJob(i);
	}
    }
    importBudget.release();
    if (compact_mesh_prefill_cancelled(collect.cancel))
	return;

    /* A failed import is a hard failure (matches the former inline behavior).
     * Otherwise drop wire/special leaves -- the main walk realizes those as
     * wireframe/points so the prefill must not cache them as meshes. */
    const int drawMode = source_record_draw_mode(collect.source);
    std::vector<std::unique_ptr<compact_mesh_prefill_job>> kept;
    kept.reserve(jobCount);
    for (std::unique_ptr<compact_mesh_prefill_job> &jobPtr : jobs) {
	compact_mesh_prefill_job &job = *jobPtr;
	if (!job.ownsInternal) {
	    collect.failed = 1;
	    if (collect.diagnostic.getLength() == 0)
		collect.diagnostic.sprintf(
		    "%s: compact mesh internal fetch failed",
		    job.path.empty() ? (job.dp ? job.dp->d_namep : "?") :
		    job.path.c_str());
	    continue;
	}
	const int internalType = job.intern.idb_type;
	if (database_source_terminal_empty_bot(&job.intern))
	    continue;
	const bool wireInstead =
	    (drawMode == BOBOL_LOD_DRAW_WIRE ||
	     (drawMode == BOBOL_LOD_DRAW_SHADED_BOTS &&
	      (!job.intern.idb_meth ||
	       !job.intern.idb_meth->ft_indexed_face_set))) &&
	    internalType != ID_BOT;
	const bool special = internalType == ID_MATERIAL ||
	    internalType == ID_PNTS ||
	    primitive_uses_wire_in_mesh_mode(internalType);
	if (wireInstead || special)
	    continue;
	if (internalType == ID_BOT &&
	    collect.source->lodBotThreshold.getValue() > 0) {
	    const struct rt_bot_internal *bot =
		static_cast<const struct rt_bot_internal *>(job.intern.idb_ptr);
	    if (bot && bot->num_faces >=
		collect.source->lodBotThreshold.getValue() &&
		cad_source_mesh_request_from_bot(job.sourceMeshRequest, bot) &&
		cad_wire_part_geometry_from_aabb(job.sourceMeshRequest.bounds,
		    job.geometry)) {
		job.sourceMeshRequest.meshAssetPath = job.path.c_str();
		job.sourceMeshRequest.meshAssetName =
		    job.dp && job.dp->d_namep ? job.dp->d_namep : "";
		/* The compact realization keeps only a box until the managed
		 * service loads the view-selected PoP cut. */
		job.lodBacked = true;
		job.success = true;
	    }
	}
	kept.push_back(std::move(jobPtr));
    }
    jobs.swap(kept);
}

int
compact_mesh_prefill_cache(SoBRLDatabaseSource *source,
	BObolDatabaseSourceRealizationCache *cache, const char *treeName,
	const BObolCompactOccurrenceStream *cancel)
{
    struct db_i *dbip = source ? source->getDatabase() : NULL;
    if (!source || !cache || !dbip || !treeName || !treeName[0])
	return 0;

    const int prefillTiming = getenv("BOBOL_DRAW_TIMING") ? 1 : 0;
    const int64_t collectStart = prefillTiming ? bu_gettime() : 0;
    compact_mesh_prefill_collect collect;
    collect.source = source;
    collect.cache = cache;
    collect.cancel = cancel;
    struct db_tree_state initState;
    db_init_db_tree_state(&initState, dbip);
    initState.ts_stop_at_regions = 0;
    const char *av[1] = {treeName};
    const int walkRet = db_walk_tree_leaf_instances(dbip, 1, av, 1,
	&initState, NULL, NULL, compact_mesh_prefill_collect_leaf, &collect);
    db_free_db_tree_state(&initState);
    if (walkRet < 0) {
	SbString diagnostic;
	diagnostic.sprintf("%s: compact mesh occurrence discovery failed",
	    treeName);
	source->realizationDiagnostic = diagnostic;
	return -1;
    }
    if (compact_mesh_prefill_cancelled(cancel))
	return -1;
    if (collect.jobs.empty())
	return 0;

    /* Parallel import of the gathered unique leaves (formerly serial in the
     * walk), then drop the wire/special leaves the main walk handles. */
    const int64_t importStart = prefillTiming ? bu_gettime() : 0;
    uint64_t encodedLeafBytes = 0;
    for (const std::unique_ptr<compact_mesh_prefill_job> &job : collect.jobs) {
	const uint64_t leafBytes = job && job->dp && job->dp->d_len > 0 ?
	    static_cast<uint64_t>(job->dp->d_len) : 0;
	encodedLeafBytes = UINT64_MAX - encodedLeafBytes < leafBytes ?
	    UINT64_MAX : encodedLeafBytes + leafBytes;
    }
    const bool boundedReuse =
	collect.jobs.size() > 1 &&
	encodedLeafBytes > 512ULL * 1024ULL * 1024ULL;
    if (boundedReuse)
	compact_mesh_prefill_import_filter_reuse_bounded(collect, dbip);
    else
	compact_mesh_prefill_import_and_filter(collect, dbip);
    if (compact_mesh_prefill_cancelled(cancel))
	return -1;
    if (collect.failed) {
	source->realizationDiagnostic = collect.diagnostic.getLength() > 0 ?
	    collect.diagnostic : SbString("compact mesh internal fetch failed");
	return -1;
    }
    if (collect.jobs.empty())
	return 0;

    const int64_t reuseStart = prefillTiming ? bu_gettime() : 0;
    if (!boundedReuse)
	compact_mesh_prefill_find_transformed_reuse(collect.jobs, cancel);
    if (compact_mesh_prefill_cancelled(cancel))
	return -1;
    if (prefillTiming) {
	size_t reused = 0;
	for (const std::unique_ptr<compact_mesh_prefill_job> &jobPtr :
	     collect.jobs)
	    if (jobPtr && jobPtr->representative)
		reused++;
	bu_log("[obol-timing] prefill: walk %.1f ms, import %.1f ms, "
	    "find_reuse %.1f ms; %zu unique jobs, %zu reused via PCA%s\n",
	    (double)(importStart - collectStart) / 1000.0,
	    (double)(reuseStart - importStart) / 1000.0,
	    (double)(bu_gettime() - reuseStart) / 1000.0,
	    collect.jobs.size(), reused,
	    boundedReuse ? " (bounded import)" : "");
    }
    compact_mesh_prefill_workers workers;
    workers.jobs = &collect.jobs;
    workers.ttol = source_tess_tol(source);
    workers.cancel = cancel;
    const int64_t realizeStart = prefillTiming ? bu_gettime() : 0;
    compact_mesh_prefill_realize(&workers);
    if (compact_mesh_prefill_cancelled(cancel))
	return -1;
    if (prefillTiming)
	bu_log("[obol-timing] prefill: realize %.1f ms\n",
	    (double)(bu_gettime() - realizeStart) / 1000.0);

    for (std::unique_ptr<compact_mesh_prefill_job> &job : collect.jobs) {
	if (!job->success) {
	    SbString diagnostic;
	    diagnostic.sprintf(
		"%s: compact mesh conversion/tessellation failed for primitive type '%s'",
		job->path.empty() ? job->dp->d_namep : job->path.c_str(),
		job->sourceType.c_str());
	    source->realizationDiagnostic = diagnostic;
	    return -1;
	}
	if (job->representative) {
	    const BObolCachedPartGeometry *representative =
		cache->findMeshCadGeometry(job->representative->cacheKey);
	    if (!representative || !representative->geometry) {
		source->realizationDiagnostic =
		    "compact mesh transformed-geometry representative is unavailable";
		return -1;
	    }
	    const SbBox3f bounds = database_source_transform_bounds(
		representative->bounds, job->geometryTransform);
	    const bool lodBacked = job->lodBacked &&
		representative->sourceMeshRequestValid;
	    BObolSourceMeshRequest sourceMeshRequest =
		representative->sourceMeshRequest;
	    sourceMeshRequest.meshAssetTransform = job->geometryTransform;
	    cache->storeMeshCadGeometryReference(job->cacheKey,
		representative->geometry, job->geometryTransform,
		job->sourceType.c_str(), lodBacked ? "aabb" : "surface",
		&bounds, lodBacked,
		lodBacked ? &sourceMeshRequest : NULL);
	    continue;
	}
	BObolSourceMeshRequest sourceMeshRequest = job->sourceMeshRequest;
	bool lodBacked = job->lodBacked;
	SbBox3f bounds;
	bounds.makeEmpty();
	if (job->geometry.points)
	    bounds.extendBy(job->geometry.points->bounds);
	if (job->geometry.wire)
	    bounds.extendBy(job->geometry.wire->bounds);
	if (job->geometry.shaded)
	    bounds.extendBy(job->geometry.shaded->bounds);
	cache->storeMeshCadGeometry(job->cacheKey, std::move(job->geometry),
	    job->sourceType.c_str(), lodBacked ? "aabb" : "surface",
	    &bounds, lodBacked,
	    lodBacked ? &sourceMeshRequest : NULL);
    }
    return static_cast<int>(collect.jobs.size());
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
