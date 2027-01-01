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
#include <cmath>
#include <exception>
#include <vector>

#include "bu/log.h"
#include "bu/parallel.h"
#include "raytrace.h"
#include "analyze/hotshot.h"
#include "../librt/shot_profile.h"

namespace {

using Clock = std::chrono::steady_clock;

struct HotshotRun {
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
    cost.timed_calls += work.timed;
    cost.elapsed_ns += work.ns;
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
	int stop = run.observer(&view, run.context);
	if (stop && view.state == ANALYZE_HOTSHOT_RUNNING) {
	    view.state = ANALYZE_HOTSHOT_CANCELLED;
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


static bool
init_profile(HotshotRun &run, struct rt_i *scene, size_t workers)
{
    size_t ns = scene->stats.nsolids;
    size_t nr = scene->stats.nregions;
    if (!ns || !nr || ns > run.shots.max_size() / workers ||
	nr > run.tests.max_size() / workers)
	return false;

    run.solids.resize(ns);
    run.regions.resize(nr);
    struct soltab *stp;
    RT_VISIT_ALL_SOLTABS_START(stp, scene) {
	if (stp->st_bit < 0 || (size_t)stp->st_bit >= ns)
	    return false;
	run.solids[stp->st_bit].name = stp->st_name;
    } RT_VISIT_ALL_SOLTABS_END;

    struct region *regp;
    for (BU_LIST_FOR(regp, region, &scene->HeadRegion)) {
	if (regp->reg_bit < 0 || (size_t)regp->reg_bit >= nr)
	    return false;
	run.regions[regp->reg_bit].path = regp->reg_name;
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
	!opts->batch_size || opts->workers > MAX_PSW)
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
