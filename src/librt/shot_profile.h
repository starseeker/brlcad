/*                      S H O T _ P R O F I L E . H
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
/** @file librt/shot_profile.h
 * Private interface between Crofton sampling and libanalyze.  Never
 * installed on an rt_i, resource or application used by ordinary callers.
 */

#ifndef LIBRT_SHOT_PROFILE_H
#define LIBRT_SHOT_PROFILE_H

#include "raytrace.h"

__BEGIN_DECLS

struct rt_work_count {
    uint64_t calls;
    uint64_t positive;
    uint64_t timed;
    uint64_t ns;
    uint64_t min_ns;
    uint64_t max_ns;
};

/* Keep extrema local to the timing worker. Zero is a valid measurement
 * for calls shorter than the clock's resolution. */
static inline void
rt_profile_record(struct rt_work_count *work, uint64_t elapsed)
{
    if (!work->timed || elapsed < work->min_ns)
	work->min_ns = elapsed;
    if (elapsed > work->max_ns)
	work->max_ns = elapsed;
    work->ns += elapsed;
    work->timed++;
}

struct rt_region_work {
    struct rt_work_count eval;
    uint64_t unions;
    uint64_t partitions;
    double chord;
};

/* One writer per worker until the batch barrier. */
struct rt_shot_profile {
    struct rt_work_count *solids;
    struct rt_region_work *regions;
    size_t timed_rays;
    int timing;
    size_t ray_id;
    void *solid_ranking;
    void (*record_solid)(void *, size_t, size_t, uint64_t, const fastf_t *, const fastf_t *, const struct seg *);
    void (*finish_solid_ray)(void *, size_t, uint64_t);
    void *ranking;
    void (*record_ray)(void *, size_t, uint64_t, const fastf_t *, const fastf_t *);
};

struct rt_crofton_monitor {
    size_t cpu_count;
    size_t batch_size;
    size_t time_one_in;
    struct rt_shot_profile *profiles;
    int (*publish)(void *, size_t, size_t, double, double);
    void *context;
};

extern uint64_t rt_profile_clock(void);
extern int rt_profile_shootray(struct application *, struct rt_shot_profile *);
extern int rt_profile_boolfinal(struct partition *, struct partition *, fastf_t, fastf_t,
	struct bu_ptbl *, struct application *, const struct bu_bitv *, struct rt_shot_profile *);

RT_EXPORT extern int rt_crofton_monitor_run(struct rt_i *, size_t, struct rt_crofton_monitor *);

__END_DECLS

#endif

/*
 * Local Variables:
 * tab-width: 8
 * mode: C
 * indent-tabs-mode: t
 * c-file-style: "stroustrup"
 * End:
 * ex: shiftwidth=4 tabstop=8
 */
