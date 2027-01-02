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
/** @file libanalyze/tests/hotshot.cpp
 * Check an observed trace against the ordinary ray sequence.
 */

#include "common.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <thread>
#include <set>

#include "bu/app.h"
#include "bu/path.h"
#include "raytrace.h"
#include "wdb.h"
#include "analyze/hotshot.h"
#include "../hotshot_ranking.h"

namespace {

static bool
check_ranking()
{
    const size_t limit = 17;
    hotshot_detail::Ranking global;
    global.init(limit);
    std::vector<hotshot_detail::Ranking> workers(4);
    for (auto &w : workers)
	w.init(limit);
    point_t pt = VINIT_ZERO;
    vect_t dir = {1, 0, 0};
    std::vector<std::pair<uint64_t, size_t>> all;
    for (size_t batch = 0; batch < 12; ++batch) {
	for (size_t k = 0; k < 137; ++k) {
	    size_t id = all.size();
	    uint64_t ns = (id * 17 + batch) % 23;
	    workers[id % workers.size()].add(id, ns, pt, dir);
	    all.emplace_back(ns, id);
	}
	global.merge(workers);
	std::sort(all.begin(), all.end(), [](const auto &a, const auto &b) {
	    return a.first == b.first ? a.second < b.second : a.first > b.first;
	});
	if (global.heap.size() != limit)
	    return false;
	for (size_t i = 0; i < limit; ++i) {
	    const auto &r = global.heap[i].ray;
	    if (r.id != all[i].second || r.elapsed_ns != all[i].first)
		return false;
	}
    }
    return true;
}


struct Check {
    size_t batch_size;
    size_t budget;
    size_t cancel_after;
    size_t batches = 0;
    size_t terminal = 0;
    size_t timed = 0;
    size_t rays = 0;
    size_t crossings = 0;
    double area = 0;
    double volume = 0;
    uint64_t shots = 0;
    uint64_t hits = 0;
    uint64_t evals = 0;
    uint64_t claims = 0;
    uint64_t shortcuts = 0;
    uint64_t measured = 0;
    uint64_t ns = 0;
    uint64_t solid_times = 0;
    uint64_t region_times = 0;
    size_t limit = 0;
    bool gap = false;
    bool miss = false;
    bool sphere = false;
    bool translated = false;
    bool ok = true;
    std::thread::id caller;
};


static bool
valid_times(const struct analyze_hotshot_cost &cost)
{
    if (!cost.timed_calls)
	return !cost.elapsed_ns && !cost.min_ns && !cost.max_ns;
    return cost.timed_calls <= cost.calls &&
	cost.min_ns * cost.timed_calls <= cost.elapsed_ns &&
	cost.max_ns * cost.timed_calls >= cost.elapsed_ns;
}


static int
observe(const struct analyze_hotshot_snapshot *s, void *data)
{
    Check &c = *static_cast<Check *>(data);
    bool cancelled = s->state == ANALYZE_HOTSHOT_CANCELLED;
    if (!cancelled)
	++c.batches;
    if (c.caller != std::this_thread::get_id() || c.terminal ||
	s->batch != c.batches || s->rays != std::min(c.batches * c.batch_size, c.budget) ||
	s->timed_rays > s->rays || s->crossings < c.crossings ||
	s->elapsed_seconds < 0 || !std::isfinite(s->volume_mm3))
	c.ok = false;

    std::set<size_t> ids;
    if (s->slow_count != std::min(c.limit, s->timed_rays))
	c.ok = false;
    for (size_t i = 0; i < s->slow_count; ++i) {
	const auto &ray = s->slow_rays[i];
	if (!ids.insert(ray.id).second || ray.id >= s->rays ||
		!NEAR_EQUAL(MAGNITUDE(ray.direction), 1, 1.0e-8))
	    c.ok = false;
	if (i) {
	    const auto &prev = s->slow_rays[i-1];
	    if (prev.elapsed_ns < ray.elapsed_ns ||
		    (prev.elapsed_ns == ray.elapsed_ns && prev.id > ray.id))
		c.ok = false;
	}
	if (!ray.segment_count)
	    c.miss = true;
	for (size_t j = 0; j < ray.segment_count; ++j) {
	    const auto &seg = ray.segments[j];
	    if (seg.region >= s->region_count || seg.out_mm <= seg.in_mm)
		return 1;
	    bool shell = bu_path_match("*/shell.r", s->regions[seg.region].path, 0) == 0;
	    if (j && seg.region == ray.segments[j-1].region && seg.in_mm > ray.segments[j-1].out_mm)
		c.gap = true;
	    for (double t : {seg.in_mm, seg.out_mm}) {
		point_t p;
		VJOIN1(p, ray.origin, t, ray.direction);
		if (!shell) {
		    if (bu_path_match("*/copy/sphere.r", s->regions[seg.region].path, 0) == 0) {
			c.translated = true;
			p[Y] -= 14;
		    } else {
			c.sphere = true;
		    }
		    p[X] -= 20;
		}
		double radius = MAGNITUDE(p);
		if (NEAR_EQUAL(t, seg.in_mm, SMALL_FASTF) &&
			!NEAR_EQUAL(std::cos(seg.obliq_in_deg * DEG2RAD),
			    std::abs(VDOT(p, ray.direction)) / radius, 1.0e-6))
		    c.ok = false;
		if (!NEAR_EQUAL(radius, shell ? 10 : 5, 1.0e-6) &&
			!(shell && NEAR_EQUAL(radius, 6, 1.0e-6)))
		    c.ok = false;
	    }
	}
    }
    uint64_t shots = 0, hits = 0, evals = 0, claims = 0, shortcuts = 0;
    uint64_t measured = 0, ns = 0, partitions = 0;
    uint64_t solid_times = 0, region_times = 0;
    for (size_t i = 0; i < s->solid_count; ++i) {
	const auto &solid = s->solids[i];
	const auto &cost = solid.shot;
	if ((cost.calls && !solid.name) || cost.positive > cost.calls ||
	    !valid_times(cost) || (solid.name && !solid.type))
	    c.ok = false;
	shots += cost.calls;
	solid_times += cost.elapsed_ns;
	hits += cost.positive;
	measured += cost.timed_calls;
	ns += cost.elapsed_ns;
    }
    for (size_t i = 0; i < s->region_count; ++i) {
	const auto &region = s->regions[i];
	const auto &cost = region.boolean_eval;
	if ((region.partitions && (!region.path || region.chord_mm <= 0)) ||
	    cost.positive > cost.calls || !valid_times(cost) ||
	    (region.path && !region.tree_leaves))
	    c.ok = false;
	partitions += region.partitions;
	if (region.path && (bu_path_match("*/shell.r", region.path, 0) == 0 ?
		region.union_claims != 0 : cost.calls != 0))
	    c.ok = false;
	region_times += cost.elapsed_ns;
	evals += cost.calls;
	claims += cost.positive;
	shortcuts += region.union_claims;
	measured += cost.timed_calls;
	ns += cost.elapsed_ns;
    }
    if (2 * partitions != s->crossings || shots < c.shots || evals < c.evals ||
	shortcuts < c.shortcuts || ns < c.ns || measured < c.measured)
	c.ok = false;
    c.rays = s->rays;
    c.crossings = s->crossings;
    c.area = s->area_mm2;
    c.volume = s->volume_mm3;
    c.shots = shots;
    c.hits = hits;
    c.evals = evals;
    c.claims = claims;
    c.shortcuts = shortcuts;
    c.measured = measured;
    c.ns = ns;
    c.solid_times = solid_times;
    c.region_times = region_times;
    c.timed = s->timed_rays;
    if (s->state != ANALYZE_HOTSHOT_RUNNING) {
	++c.terminal;
	if (cancelled != (c.cancel_after != 0) || (!cancelled && s->rays != c.budget))
	    c.ok = false;
    }
    return c.cancel_after && c.batches == c.cancel_after;
}


static bool
scene_setup(struct rt_wdb *wdbp)
{
    point_t center = VINIT_ZERO;
    if (mk_sph(wdbp, "outer.s", center, 10) < 0 ||
	mk_sph(wdbp, "hole.s", center, 6) < 0)
	return false;
    center[X] = 20;
    if (mk_sph(wdbp, "sphere.s", center, 5) < 0)
	return false;

    mat_t shift;
    MAT_IDN(shift);
    MAT_DELTAS(shift, 0, 14, 0);
    struct wmember members;
    BU_LIST_INIT(&members.l);
    return mk_addmember("outer.s", &members.l, NULL, WMOP_UNION) &&
	mk_addmember("hole.s", &members.l, NULL, WMOP_SUBTRACT) &&
	!mk_lcomb(wdbp, "shell.r", &members, 1, NULL, NULL, NULL, 0) &&
	mk_addmember("sphere.s", &members.l, NULL, WMOP_UNION) &&
	!mk_lcomb(wdbp, "sphere.r", &members, 1, NULL, NULL, NULL, 0) &&
	mk_addmember("sphere.r", &members.l, shift, WMOP_UNION) &&
	!mk_lcomb(wdbp, "copy", &members, 0, NULL, NULL, NULL, 0) &&
	mk_addmember("copy", &members.l, NULL, WMOP_UNION) &&
	mk_addmember("shell.r", &members.l, NULL, WMOP_UNION) &&
	mk_addmember("sphere.r", &members.l, NULL, WMOP_UNION) &&
	!mk_lcomb(wdbp, "all", &members, 0, NULL, NULL, NULL, 0);
}


static bool
exercise(struct rt_i *scene)
{
    /* Force a partial last batch and multiple scheduling configurations. */
    const size_t budget = 16391;
    const size_t batch = 2048;
    struct analyze_hotshot_options opts = {budget, batch, 1, 0, 0};
    if (analyze_hotshot_run(scene, &opts, observe, NULL) != -1)
	return false; /* unprepared */
    rt_prep_parallel(scene, 1);
    if (analyze_hotshot_run(scene, &opts, NULL, NULL) != -1)
	return false;
    opts.batch_size = 0;
    if (analyze_hotshot_run(scene, &opts, observe, NULL) != -1)
	return false;

    opts.rays = opts.batch_size = SIZE_MAX;
    if (analyze_hotshot_run(scene, &opts, observe, NULL) != -1)
	return false;

    struct rt_crofton_params params = {budget, 0, 0};
    double area = 0, volume = 0;
    int crossings = rt_crofton_shoot(&area, &volume, NULL, NULL, NULL, NULL, NULL,
	    scene, &params, scene->mdl_min, scene->mdl_max);
    if (crossings <= 0)
	return false;

    Check reference = {};
    struct resource external = {};
    rt_init_resource(&external, 0, scene);
    bool ok = true;
    for (size_t trial = 0; trial < 5; ++trial) {
	const size_t rates[] = {0, 1, 8, 8, 1};
	opts = {budget, batch, trial % 2 + 1, rates[trial], 50};
	if (trial == 3)
	    opts.top_rays = 0;
	if (trial == 1)
	    opts.top_rays = 4096; /* keep the whole cancelled sample, including misses */
	Check c = {};
	c.limit = opts.top_rays;
	c.budget = budget;
	c.batch_size = batch;
	c.cancel_after = trial == 1 ? 2 : 0;
	int status = -1;
	std::thread job([&]() {
	    c.caller = std::this_thread::get_id();
	    status = analyze_hotshot_run(scene, &opts, observe, &c);
	});
	job.join();
	if (!c.ok || c.terminal != 1 || !c.shots || c.shots <= c.hits ||
	    !c.evals || !c.claims || !c.shortcuts ||
	    BU_PTBL_GET(&scene->rti_resources, 0) != (long *)&external)
	    ok = false;
	if (c.cancel_after) {
	    if (status != 1 || c.rays != batch * c.cancel_after ||
		    !c.sphere || !c.translated || !c.gap || !c.miss)
		ok = false;
	} else {
	    if (status || c.crossings != (size_t)crossings ||
		!NEAR_EQUAL(c.area, area, SMALL_FASTF) ||
		!NEAR_EQUAL(c.volume, volume, 1.0e-7))
		ok = false;
	    if (!trial)
		reference = c;
	    if (reference.shots != c.shots || reference.hits != c.hits ||
		reference.evals != c.evals || reference.shortcuts != c.shortcuts)
		ok = false;
	}
	if (!opts.time_one_in && (c.measured || c.ns || c.timed))
	    ok = false;
	if (opts.time_one_in == 1 && (c.measured != c.shots + c.evals ||
		c.timed != c.rays || !c.solid_times || !c.region_times))
	    ok = false;
	if (opts.time_one_in > 1 && (!c.timed || c.timed >= c.rays ||
		!c.measured || c.measured >= c.shots + c.evals))
	    ok = false;
	if (!ok) {
	    std::fprintf(stderr, "trial %zu status %d rays %zu shots %llu evals %llu unions %llu\n",
		    trial, status, c.rays, (unsigned long long)c.shots,
		    (unsigned long long)c.evals, (unsigned long long)c.shortcuts);
	    break;
	}
    }
    rt_clean_resource_basic(scene, &external);
    BU_PTBL_SET(&scene->rti_resources, 0, NULL);
    return ok;
}

} /* namespace */


int
main(int UNUSED(argc), char **argv)
{
    bu_setprogname(argv[0]);
    struct db_i *dbip = db_create_inmem();
    struct rt_wdb *wdbp = dbip ? wdb_dbopen(dbip, RT_WDB_TYPE_DB_INMEM) : NULL;
    if (!wdbp || !scene_setup(wdbp))
	return 1;
    db_update_nref(dbip);
    struct rt_i *scene = rt_i_create(dbip);
    bool ok = check_ranking() && scene && !rt_gettree(scene, "all") && exercise(scene);
    if (scene)
	rt_i_destroy(scene);
    wdb_close(wdbp);
    return ok ? 0 : 1;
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
