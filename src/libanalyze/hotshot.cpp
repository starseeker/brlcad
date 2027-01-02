/*                      H O T S H O T . C P P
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
/** @file libanalyze/hotshot.cpp
 * Merge direct work at Crofton batch boundaries on the calling thread.
 */

#include "common.h"

#include <algorithm>
#include <chrono>
#include <climits>
#include <set>
#include <tuple>
#include <cmath>
#include <cstring>
#include <exception>
#include <map>
#include <string>
#include "rt/db_fullpath.h"
#include <vector>

#include "bu/log.h"
#include "bu/parallel.h"
#include "raytrace.h"
#include "rt/db4.h"
#include "analyze/hotshot.h"
#include "hotshot_ranking.h"
#include "../librt/shot_profile.h"

namespace {

using Clock = std::chrono::steady_clock;

using hotshot_detail::Candidate;
using hotshot_detail::Ranking;
using hotshot_detail::Ray;


static void
record_ray(void *data, size_t id, uint64_t ns, const fastf_t *origin, const fastf_t *direction)
{
    static_cast<Ranking *>(data)->add(id, ns, origin, direction);
}


static int
collect_segments(struct application *ap, struct partition *head, struct seg *)
{
    Candidate *c = static_cast<Candidate *>(ap->a_uptr);
    try {
	for (auto *p = head->pt_forw; p != head; p = p->pt_forw) {
	    /* Match NIRT's absolute incidence angle. Evaluate normals only
	     * when reconstructing finalists, outside the ranked trace. */
	    vect_t normal = VINIT_ZERO;
	    RT_HIT_NORMAL(normal, p->pt_inhit, p->pt_inseg->seg_stp,
		    &ap->a_ray, p->pt_inflip);
	    double scale = MAGNITUDE(normal) * MAGNITUDE(ap->a_ray.r_dir);
	    double angle = -1;
	    if (std::isfinite(scale) && scale > SMALL_FASTF) {
		double cosine = std::abs(VDOT(normal, ap->a_ray.r_dir)) / scale;
		angle = std::acos(std::min(1.0, cosine)) * RAD2DEG;
	    }
	    c->segments.push_back({(size_t)p->pt_regionp->reg_bit,
			p->pt_inhit->hit_dist, p->pt_outhit->hit_dist, angle});
	}
    } catch (...) {
	return -1;
    }
    return 1;
}


static int
miss(struct application *)
{
    return 0;
}


struct SolidWorker {
    std::vector<Ranking> solids;
    std::vector<size_t> touched;
};

static void
record_solid(void *data, size_t solid, size_t id, uint64_t ns,
	const fastf_t *origin, const fastf_t *direction, const struct seg *segments)
{
    auto &worker = *static_cast<SolidWorker *>(data);
    auto &ranking = worker.solids[solid];
    if (ranking.add(id, ns, origin, direction)) {
	auto candidate = std::find_if(ranking.heap.begin(), ranking.heap.end(),
		[id](const auto &c) { return c.ray.id == id; });
	const struct seg *segment;
	for (BU_LIST_FOR(segment, seg, &segments->l))
	    candidate->segments.push_back({(size_t)-1, segment->seg_in.hit_dist, segment->seg_out.hit_dist, -1});
	worker.touched.push_back(solid);
	if (ranking.heap.size() == ranking.limit) {
	    ranking.full = true;
	    ranking.cutoff = ranking.heap.front().ray.elapsed_ns;
	}
    }
}

static void
finish_solid_ray(void *data, size_t id, uint64_t ns)
{
    auto &worker = *static_cast<SolidWorker *>(data);
    for (auto solid : worker.touched)
	for (auto &candidate : worker.solids[solid].heap)
	    if (candidate.ray.id == id)
		candidate.overall_ns = ns;
    worker.touched.clear();
}

struct HotshotRun {
    struct rt_i *scene = nullptr;
    Ranking ranking;
    std::vector<Ranking> local;
    std::vector<Ray> slow;
    std::vector<SolidWorker> solid_workers;
    std::vector<struct soltab *> prepared;
    using SolidKey = std::pair<size_t, size_t>;
    std::map<SolidKey, Candidate> solid_cache;
    std::map<size_t, uint64_t> solid_detail_ns;
    std::vector<std::tuple<size_t, size_t, bool>> solid_signature;
    size_t solid_live_ms = 0;
    Clock::time_point next_solid_update = Clock::time_point::min();
    std::map<size_t, std::string> solid_paths;
    std::vector<struct analyze_hotshot_solid_ray> solid_rays;
    size_t top_solids = 0, rays_per_solid = 0;
    struct analyze_hotshot_snapshot view = {};
    std::vector<struct analyze_hotshot_solid> solids;
    std::vector<struct analyze_hotshot_region> regions;
    std::vector<struct rt_shot_profile> profiles;
    std::vector<struct rt_work_count> shots;
    std::vector<struct rt_region_work> tests;
    Clock::time_point start;
    size_t budget;
    analyze_hotshot_observer observer;
    void *context;
    bool failed = false;
};


static void
merge_cost(struct analyze_hotshot_cost &cost, const struct rt_work_count &work)
{
    cost.calls += work.calls;
    cost.positive += work.positive;
    if (work.timed && (!cost.timed_calls || work.min_ns < cost.min_ns))
	cost.min_ns = work.min_ns;
    cost.max_ns = std::max(cost.max_ns, work.max_ns);
    cost.timed_calls += work.timed;
    cost.elapsed_ns += work.ns;
}


/* Only the first N in each worker can enter the global first N. The pool
 * is parked here, so we can reuse its first resource for plain shots on
 * the same prepared geometry without touching any profiling counters. */
static bool
rank_batch(HotshotRun &run)
{
    if (!run.ranking.merge(run.local))
	return true;
    auto &best = run.ranking.heap;
    run.slow.clear();
    for (auto &c : best) {
	auto &r = c.ray;
	if (!c.resolved) {
	    struct application ap;
	    RT_APPLICATION_INIT(&ap);
	    ap.a_rt_i = run.scene;
	    ap.a_resource = (struct resource *)BU_PTBL_GET(&run.scene->rti_resources, 0);
	    ap.a_hit = collect_segments;
	    ap.a_miss = miss;
	    ap.a_logoverlap = rt_silent_logoverlap;
	    ap.a_uptr = &c;
	    VMOVE(ap.a_ray.r_pt, r.origin);
	    VMOVE(ap.a_ray.r_dir, r.direction);
	    auto start = Clock::now();
	    if (rt_shootray(&ap) < 0)
		return false;
	    r.repeat_ns = std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now() - start).count();
	    c.resolved = true;
	}
	r.segment_count = c.segments.size();
	r.segments = c.segments.data();
	run.slow.push_back(r);
    }
    run.view.slow_count = run.slow.size();
    run.view.slow_rays = run.slow.data();
    return true;
}


/* Current winners are selected with bounded coordinator storage. Worker
 * heaps remain intact, so later changes in solid cost retain earlier rays. */
static std::vector<size_t>
solid_order(const HotshotRun &run)
{
    std::vector<size_t> order;
    order.reserve(run.top_solids);
    auto more = [&](size_t a, size_t b) {
        uint64_t x = run.solids[a].shot.elapsed_ns, y = run.solids[b].shot.elapsed_ns;
        return x != y ? x > y : a < b;
    };
    for (size_t i = 0; i < run.solids.size(); ++i) {
        if (!run.solids[i].shot.timed_calls)
            continue;
        if (order.size() == run.top_solids) {
            if (!more(i, order.front()))
                continue;
            std::pop_heap(order.begin(), order.end(), more);
            order.pop_back();
        }
        order.push_back(i);
        std::push_heap(order.begin(), order.end(), more);
    }
    std::sort_heap(order.begin(), order.end(), more);
    return order;
}

static void
reconstruct_solid(HotshotRun &run, size_t solid, Candidate &candidate)
{
    struct application ap;
    RT_APPLICATION_INIT(&ap);
    ap.a_rt_i = run.scene;
    ap.a_resource = (struct resource *)BU_PTBL_GET(&run.scene->rti_resources, 0);
    ap.a_ray.magic = RT_RAY_MAGIC;
    VMOVE(ap.a_ray.r_pt, candidate.ray.origin);
    VMOVE(ap.a_ray.r_dir, candidate.ray.direction);
    vect_t inverse;
    for (int axis = 0; axis < 3; ++axis)
        inverse[axis] = NEAR_ZERO(ap.a_ray.r_dir[axis], SQRT_SMALL_FASTF) ? INFINITY : 1.0 / ap.a_ray.r_dir[axis];
    auto *stp = run.prepared[solid];
    rt_in_rpp(&ap.a_ray, inverse, stp->st_min, stp->st_max);
    struct seg segments;
    BU_LIST_INIT(&segments.l);
    struct Release {
        struct seg *head;
        struct resource *resource;
        ~Release() { RT_FREE_SEG_LIST(head, resource); }
    } release{&segments, ap.a_resource};
    auto start = Clock::now();
    stp->st_meth->ft_shot(stp, &ap.a_ray, &ap, &segments);
    candidate.ray.repeat_ns = std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now() - start).count();
    std::vector<hotshot_detail::Segment> repeated;
    struct seg *segment;
    for (BU_LIST_FOR(segment, seg, &segments.l)) {
        segment->seg_in.hit_rayp = segment->seg_out.hit_rayp = &ap.a_ray;
        vect_t normal = VINIT_ZERO;
        RT_HIT_NORMAL(normal, &segment->seg_in, stp, &ap.a_ray, 0);
        double scale = MAGNITUDE(normal) * MAGNITUDE(ap.a_ray.r_dir);
        double angle = std::isfinite(scale) && scale > SMALL_FASTF ?
            std::acos(std::min(1.0, std::abs(VDOT(normal, ap.a_ray.r_dir)) / scale)) * RAD2DEG : -1;
        repeated.push_back({(size_t)-1, segment->seg_in.hit_dist, segment->seg_out.hit_dist, angle});
    }
    std::sort(repeated.begin(), repeated.end(), [](const auto &a, const auto &b) { return a.in_mm < b.in_mm; });
    /* Original intervals remain immutable for pinned selections. A repeat
     * supplies normals only where its intervals match the observed solve. */
    if (repeated.size() == candidate.segments.size()) {
        for (size_t i = 0; i < repeated.size(); ++i) {
            const auto &a = repeated[i];
            auto &b = candidate.segments[i];
            if (NEAR_EQUAL(a.in_mm, b.in_mm, run.scene->rti_tol.dist) &&
                NEAR_EQUAL(a.out_mm, b.out_mm, run.scene->rti_tol.dist))
                b.obliq_in_deg = a.obliq_in_deg;
        }
    }
    candidate.resolved = true;
    ++run.view.solid_ray_reconstructions;
}

/* Live detail work is bounded between sampling batches. Numeric intervals
 * already come from admitted solves, so expensive repeats can wait. */
static void
update_solids(HotshotRun &run, bool terminal)
{
    if (!run.top_solids || run.solid_workers.empty())
        return;
    constexpr size_t live_repeats = 8;
    const auto budget = std::chrono::milliseconds(2);
    auto start = Clock::now(), deadline = start + budget;
    size_t repeated = 0;
    auto order = solid_order(run);
    std::set<HotshotRun::SolidKey> retained;
    std::vector<std::tuple<size_t, size_t, bool>> signature;
    run.solid_rays.clear();
    for (size_t solid : order) {
        auto *primitive = run.prepared[solid];
        if (!run.solid_paths.count(solid)) {
            char *path = primitive->st_path.magic == DB_FULL_PATH_MAGIC ? db_path_to_string(&primitive->st_path) : nullptr;
            std::string representative = path ? path : std::string("/") + primitive->st_name;
            if (BU_PTBL_LEN(&primitive->st_regions)) {
                auto *region = (struct region *)BU_PTBL_GET(&primitive->st_regions, 0);
                std::string parent = region->reg_name;
                if (parent != representative && representative.compare(0, parent.size() + 1, parent + "/"))
                    representative = parent + representative;
            }
            run.solid_paths.emplace(solid, std::move(representative));
            if (path) bu_free(path, "primitive path");
        }
        std::vector<const Candidate *> candidates;
        candidates.reserve(run.solid_workers.size() * run.rays_per_solid);
        for (const auto &worker : run.solid_workers)
            for (const auto &candidate : worker.solids[solid].heap)
                candidates.push_back(&candidate);
        size_t count = std::min(run.rays_per_solid, candidates.size());
        std::partial_sort(candidates.begin(), candidates.begin() + count, candidates.end(),
                [](auto a, auto b) { return hotshot_detail::slower(*a, *b); });
        for (size_t i = 0; i < count; ++i) {
            const auto &source = *candidates[i];
            HotshotRun::SolidKey key{solid, source.ray.id};
            retained.insert(key);
            auto found = run.solid_cache.find(key);
            if (found == run.solid_cache.end()) {
                found = run.solid_cache.emplace(key, source).first;
                auto &segments = found->second.segments;
                std::sort(segments.begin(), segments.end(),
                        [](const auto &a, const auto &b) { return a.in_mm < b.in_mm; });
            }
            auto &saved = found->second;
            if (!saved.resolved) {
                auto now = Clock::now();
                uint64_t estimate = std::max(saved.ray.elapsed_ns, run.solid_detail_ns[solid]);
                if (terminal || (repeated < live_repeats && now < deadline &&
                            estimate < (uint64_t)std::chrono::duration_cast<std::chrono::nanoseconds>(deadline - now).count())) {
                    reconstruct_solid(run, solid, saved);
                    uint64_t cost = std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now() - now).count();
                    run.solid_detail_ns[solid] = std::max(run.solid_detail_ns[solid], cost);
                    ++repeated;
                }
            }
            saved.ray.segment_count = saved.segments.size();
            saved.ray.segments = saved.segments.data();
            run.solid_rays.push_back({solid, saved.overall_ns, saved.ray,
                    run.solid_paths.at(solid).c_str(), saved.resolved ? 1 : 0});
            signature.emplace_back(solid, saved.ray.id, saved.resolved);
        }
    }
    for (auto i = run.solid_cache.begin(); i != run.solid_cache.end();) {
        if (!retained.count(i->first))
            i = run.solid_cache.erase(i);
        else
            ++i;
    }
    if (signature != run.solid_signature) {
        ++run.view.solid_ray_revision;
        run.solid_signature = std::move(signature);
    }
    run.view.solid_ray_count = run.solid_rays.size();
    run.view.solid_rays = run.solid_rays.data();
    run.view.solid_ray_rays = run.view.rays;
    ++run.view.solid_ray_updates;
    run.view.solid_ray_seconds += std::chrono::duration<double>(Clock::now() - start).count();
    run.next_solid_update = Clock::now() + std::chrono::milliseconds(run.solid_live_ms);
}


static int
publish(void *data, size_t rays, size_t crossings, double area, double volume)
{
    HotshotRun &run = *static_cast<HotshotRun *>(data);
    struct analyze_hotshot_snapshot &view = run.view;
    if (!std::isfinite(area) || !std::isfinite(volume)) {
	run.failed = true;
	return 1;
    }

    /* Drain each worker's deltas once. Keep labels and cumulative values
     * in stable storage owned by this call, never in the traced scene. */
    for (auto &p : run.profiles) {
	view.timed_rays += p.timed_rays;
	p.timed_rays = 0;
	for (size_t i = 0; i < view.solid_count; ++i) {
	    merge_cost(run.solids[i].shot, p.solids[i]);
	    p.solids[i] = {};
	}
	for (size_t i = 0; i < view.region_count; ++i) {
	    auto &region = run.regions[i];
	    auto &work = p.regions[i];
	    merge_cost(region.boolean_eval, work.eval);
	    region.union_claims += work.unions;
	    region.partitions += work.partitions;
	    region.chord_mm += work.chord;
	    work = {};
	}
    }

    view.batch++;
    view.rays = rays;
    view.crossings = crossings;
    view.area_mm2 = area;
    view.volume_mm3 = volume;
    view.elapsed_seconds = std::chrono::duration<double>(Clock::now() - run.start).count();
    view.state = rays == run.budget ? ANALYZE_HOTSHOT_COMPLETE : ANALYZE_HOTSHOT_RUNNING;
    try {
	if (run.ranking.limit && !rank_batch(run)) {
	    run.failed = true;
	    return 1;
	}
	if (view.state == ANALYZE_HOTSHOT_COMPLETE)
	    update_solids(run, true);
	else if (run.solid_live_ms && Clock::now() >= run.next_solid_update)
	    update_solids(run, false);
	int stop = run.observer(&view, run.context);
	if (stop && view.state == ANALYZE_HOTSHOT_RUNNING) {
	    view.state = ANALYZE_HOTSHOT_CANCELLED;
	    update_solids(run, true);
	    run.observer(&view, run.context);
	    return 1;
	}
    } catch (...) {
	/* Let librt join the pool and restore resources before returning. */
	run.failed = true;
	return 1;
    }
    return 0;
}


/* Use directory lengths once at setup. Loading external representations
 * would copy the largest solids just to determine their size. */
static size_t
disk_bytes(const struct directory *dp, size_t granule)
{
    if (!dp || (dp->d_flags & RT_DIR_INMEM) || dp->d_addr == RT_DIR_PHONY_ADDR ||
	    dp->d_len > SIZE_MAX / granule)
	return 0;
    return dp->d_len * granule;
}


static bool
init_profile(HotshotRun &run, struct rt_i *scene, size_t workers)
{
    size_t ns = scene->stats.nsolids;
    size_t nr = scene->stats.nregions;
    if (!ns || !nr || ns > run.shots.max_size() / workers ||
	nr > run.tests.max_size() / workers)
	return false;

    struct db_i *dbip = scene->rti_dbip;
    size_t granule = db_version(dbip) < 5 ? sizeof(union record) : 1;
    run.solids.resize(ns);
    run.prepared.resize(ns);
    run.regions.resize(nr);
    struct soltab *stp;
    RT_VISIT_ALL_SOLTABS_START(stp, scene) {
	if (stp->st_bit < 0 || (size_t)stp->st_bit >= ns)
	    return false;
	run.prepared[stp->st_bit] = stp;
	auto &solid = run.solids[stp->st_bit];
	solid.name = stp->st_name;
	solid.type = stp->st_meth->ft_label;
	solid.disk_bytes = disk_bytes(stp->st_dp, granule);
    } RT_VISIT_ALL_SOLTABS_END;

    struct region *regp;
    for (BU_LIST_FOR(regp, region, &scene->HeadRegion)) {
	if (regp->reg_bit < 0 || (size_t)regp->reg_bit >= nr)
	    return false;
	auto &entry = run.regions[regp->reg_bit];
	entry.path = regp->reg_name;
	entry.tree_leaves = db_tree_nleaves(regp->reg_treetop);
	/* Resolve instance suffixes with the path parser. In the common
	 * case the leaf name suffices and avoids another tree walk. */
	const char *leaf = std::strrchr(entry.path, '/');
	leaf = leaf ? leaf + 1 : entry.path;
	const struct directory *dp = db_lookup(dbip,
		std::strchr(leaf, '@') ? entry.path : leaf, LOOKUP_QUIET);
	if (dp && (dp->d_flags & RT_DIR_COMB))
	    entry.disk_bytes = disk_bytes(dp, granule);
    }
    run.view.solid_count = ns;
    run.view.region_count = nr;
    run.view.solids = run.solids.data();
    run.view.regions = run.regions.data();
    run.profiles.resize(workers);
    run.shots.resize(ns * workers);
    run.tests.resize(nr * workers);
    for (size_t i = 0; i < workers; ++i) {
	run.profiles[i].solids = run.shots.data() + ns * i;
	run.profiles[i].regions = run.tests.data() + nr * i;
    }
    return true;
}

} /* namespace */


int
analyze_hotshot_run(struct rt_i *scene, const struct analyze_hotshot_options *opts,
	analyze_hotshot_observer observer, void *context)
{
    if (!scene || scene->needprep || !opts || !observer || !opts->rays ||
	!opts->batch_size || opts->workers > MAX_PSW ||
	opts->top_rays > ANALYZE_HOTSHOT_MAX_RAYS || opts->top_solids > ANALYZE_HOTSHOT_MAX_SOLIDS || opts->rays_per_solid > ANALYZE_HOTSHOT_MAX_SOLID_RAYS || opts->solid_live_ms > INT_MAX)
	return -1;

    vect_t span;
    VSUB2(span, scene->mdl_max, scene->mdl_min);
    double diagonal = MAGNITUDE(span);
    if (!std::isfinite(diagonal) || diagonal <= SMALL_FASTF ||
	span[X] < 0 || span[Y] < 0 || span[Z] < 0)
	return -1;

    size_t batch = std::min(opts->batch_size, opts->rays);
    size_t workers = opts->workers ? opts->workers : bu_avail_cpus();
    workers = std::min(workers, std::min(batch, (size_t)MAX_PSW));
    if (!workers)
	return -1;

    try {
	HotshotRun run;
	run.start = Clock::now();
	run.budget = opts->rays;
	run.observer = observer;
	run.context = context;
	if (!init_profile(run, scene, workers))
	    return -1;
	run.scene = scene;
	VMOVE(run.view.bounds_min, scene->mdl_min);
	VMOVE(run.view.bounds_max, scene->mdl_max);
	if (opts->time_one_in && opts->top_rays) {
	    size_t limit = std::min(opts->rays, opts->top_rays);
	    run.ranking.init(limit);
	    run.slow.reserve(limit);
	    run.local.resize(workers);
	    for (size_t i = 0; i < workers; ++i) {
		run.local[i].init(std::min(limit, batch));
		run.profiles[i].ranking = &run.local[i];
		run.profiles[i].record_ray = record_ray;
	    }
	}
	if (opts->time_one_in && opts->top_solids && opts->rays_per_solid) {
	    run.solid_live_ms = opts->solid_live_ms;
	    run.top_solids = opts->top_solids;
	    run.rays_per_solid = opts->rays_per_solid;
	    run.solid_workers.resize(workers);
	    for (size_t i = 0; i < workers; ++i) {
		auto &worker = run.solid_workers[i];
		worker.solids.resize(run.solids.size());
		for (auto &ranking : worker.solids)
		    ranking.limit = run.rays_per_solid;
		run.profiles[i].solid_ranking = &worker;
		run.profiles[i].record_solid = record_solid;
		run.profiles[i].finish_solid_ray = finish_solid_ray;
	    }
	}
	struct rt_crofton_monitor monitor = {
	    workers, batch, opts->time_one_in, run.profiles.data(), publish, &run
	};
	if (rt_crofton_monitor_run(scene, run.budget, &monitor) < 0 || run.failed)
	    return -1;
	return run.view.state == ANALYZE_HOTSHOT_CANCELLED ? 1 : 0;
    } catch (const std::exception &e) {
	bu_log("analyze_hotshot_run: %s\n", e.what());
	return -1;
    }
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
