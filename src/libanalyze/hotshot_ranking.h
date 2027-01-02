/*                      H O T S H O T _ R A N K I N G . H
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
/** @file libanalyze/hotshot_ranking.h
 * Private bounded per-worker ray rankings and batch merge.
 */
#ifndef LIBANALYZE_HOTSHOT_RANKING_H
#define LIBANALYZE_HOTSHOT_RANKING_H

#include "common.h"

#include <algorithm>
#include <utility>
#include <vector>

#include "vmath.h"
#include "analyze/hotshot.h"

namespace hotshot_detail {

using Ray = struct analyze_hotshot_ray;
using Segment = struct analyze_hotshot_segment;

struct Candidate {
    Ray ray = {};
    std::vector<Segment> segments;
    bool resolved = false;
    uint64_t overall_ns = 0;
};


/* The heap root is the first entry to evict. Ties favor earlier rays. */
inline bool
slower(const Candidate &a, const Candidate &b)
{
    if (a.ray.elapsed_ns != b.ray.elapsed_ns)
	return a.ray.elapsed_ns > b.ray.elapsed_ns;
    return a.ray.id < b.ray.id;
}


struct Ranking {
    size_t limit = 0;
    uint64_t cutoff = 0;
    bool full = false;
    std::vector<Candidate> heap;

    void init(size_t n)
    {
	limit = n;
	heap.reserve(n);
    }

    bool add(size_t id, uint64_t ns, const fastf_t *origin, const fastf_t *direction, uint64_t overall = 0)
    {
	/* Later batches always have larger IDs, so ties at the previous
	 * global cutoff cannot survive the merge. */
	if (full && ns <= cutoff)
	    return false;
	Candidate c;
	c.ray.id = id;
	c.ray.elapsed_ns = ns;
	c.overall_ns = overall;
	if (heap.size() == limit) {
	    if (!slower(c, heap.front()))
		return false;
	    std::pop_heap(heap.begin(), heap.end(), slower);
	    c.segments.swap(heap.back().segments);
	    c.segments.clear();
	    heap.pop_back();
	}
	VMOVE(c.ray.origin, origin);
	VMOVE(c.ray.direction, direction);
	heap.push_back(std::move(c));
	std::push_heap(heap.begin(), heap.end(), slower);
	return true;
    }

    /* Called only on the parked pool. Keep the sorted result intact if
     * no worker exceeded the last global cutoff. */
    bool merge(std::vector<Ranking> &workers)
    {
	if (std::all_of(workers.begin(), workers.end(),
		    [](const Ranking &r) { return r.heap.empty(); }))
	    return false;
	std::make_heap(heap.begin(), heap.end(), slower);
	for (auto &worker : workers) {
	    for (const auto &candidate : worker.heap) {
		const auto &r = candidate.ray;
		add(r.id, r.elapsed_ns, r.origin, r.direction, candidate.overall_ns);
	    }
	    worker.heap.clear();
	}
	std::sort_heap(heap.begin(), heap.end(), slower);
	if (heap.size() == limit) {
	    for (auto &worker : workers) {
		worker.full = true;
		worker.cutoff = heap.back().ray.elapsed_ns;
	    }
	}
	return true;
    }
};

} /* namespace hotshot_detail */

#endif
/*
 * Local Variables:
 * tab-width: 8
 * mode: C++
 * indent-tabs-mode: t
 * c-file-style: "stroustrup"
 * End:
 * ex: shiftwidth=4 tabstop=8
 */
