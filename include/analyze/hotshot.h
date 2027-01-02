/*                      H O T S H O T . H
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
/** @file analyze/hotshot.h
 * Live work measurements for a Crofton trace of a prepared scene.
 */

#ifndef ANALYZE_HOTSHOT_H
#define ANALYZE_HOTSHOT_H

#include <stddef.h>
#include <stdint.h>
#include "analyze/defines.h"

__BEGIN_DECLS

struct rt_i;

#define ANALYZE_HOTSHOT_MAX_RAYS 4096 /**< Maximum retained slow rays. */

#define ANALYZE_HOTSHOT_OBLIQUITY 1
#define ANALYZE_HOTSHOT_SOLID_RAYS 1
#define ANALYZE_HOTSHOT_LIVE_SOLID_RAYS 1
#define ANALYZE_HOTSHOT_MAX_SOLIDS 100
#define ANALYZE_HOTSHOT_MAX_SOLID_RAYS 64

struct analyze_hotshot_segment {
    size_t region; /**< Index into the prepared region catalog. */
    double in_mm, out_mm;
    double obliq_in_deg; /**< Acute entry angle to the normal, or -1 if unavailable. */
};

struct analyze_hotshot_ray {
    size_t id; /**< Zero-based Crofton stream index, including misses. */
    uint64_t elapsed_ns;
    double origin[3], direction[3];
    uint64_t repeat_ns; /**< Separate unprofiled reconstruction, including the hit callback. */
    size_t segment_count;
    const struct analyze_hotshot_segment *segments;
};

/** One timed primitive attempt. shot.segments are raw primitive segments,
 * before region Boolean evaluation. Their region indices are unused.
 * The ray origin is the adjusted origin passed to the primitive solver. */
struct analyze_hotshot_solid_ray {
    size_t solid;
    uint64_t overall_ns; /**< Complete profiled ray time, including other solids. */
    struct analyze_hotshot_ray shot;
    const char *path; /**< Representative display occurrence for visualization. */
    int reconstructed; /**< Repeat timing and entry normals have been evaluated. */
};

struct analyze_hotshot_options {
    size_t rays;        /**< Fixed ray budget, including misses. */
    size_t batch_size;  /**< Maximum rays between observer calls. */
    size_t workers;     /**< Zero selects available CPUs. */
    size_t time_one_in; /**< Zero counts only. One times every ray. */
    size_t top_rays;    /**< Slowest timed rays to retain. Zero disables collection. */
    size_t top_solids;  /**< Solids ranked by cumulative sampled solve time. */
    size_t rays_per_solid; /**< Slowest sampled attempts per solid. Zero disables. */
    size_t solid_live_ms; /**< Live solid refresh interval. Zero selects terminal-only updates. */
};

/** Direct elapsed time on sampled rays, summed across workers. Positive
 * counts include unmeasured calls. A mean requires timed_calls > 0.
 * Sampling applies to whole rays, with probability 1 / time_one_in.
 * Wall times include clock overhead and are not exclusive CPU times. */
struct analyze_hotshot_cost {
    uint64_t calls;
    uint64_t positive;
    uint64_t timed_calls;
    uint64_t elapsed_ns;
    uint64_t min_ns; /**< Observed individual calls, valid if timed_calls > 0. */
    uint64_t max_ns;
};

struct analyze_hotshot_solid {
    const char *name; /**< Definition name. Prepared instances may share a name. */
    size_t disk_bytes; /**< Own database record only. Zero if unavailable. */
    const char *type; /**< Prepared primitive label. */
    struct analyze_hotshot_cost shot; /**< ft_shot attempts and hits after pruning. */
};

struct analyze_hotshot_region {
    const char *path;
    size_t disk_bytes; /**< Region combination record, excluding children. Zero if unavailable. */
    size_t tree_leaves; /**< Leaf occurrences in the prepared Boolean tree. */
    struct analyze_hotshot_cost boolean_eval; /**< Tree tests and claims before overlaps. */
    uint64_t union_claims; /**< All-union shortcuts, not timed tree evaluations. */
    uint64_t partitions; /**< Final partitions after overlap resolution. */
    double chord_mm;
};

enum analyze_hotshot_state {
    ANALYZE_HOTSHOT_RUNNING,
    ANALYZE_HOTSHOT_COMPLETE,
    ANALYZE_HOTSHOT_CANCELLED
};

/** Cumulative, borrowed snapshot. Arrays are indexed by prepared st_bit
 * and reg_bit, local to this scene. Unused slots have NULL names.
 * Copy any data needed after returning, including names and paths. */
struct analyze_hotshot_snapshot {
    enum analyze_hotshot_state state;
    size_t batch;
    size_t rays;
    size_t timed_rays;
    size_t crossings;
    double area_mm2;
    double volume_mm3;
    double elapsed_seconds; /**< Includes previous observer calls. */
    size_t solid_count;
    const struct analyze_hotshot_solid *solids;
    size_t region_count;
    const struct analyze_hotshot_region *regions;
    double bounds_min[3], bounds_max[3];
    size_t slow_count;
    const struct analyze_hotshot_ray *slow_rays; /**< Descending elapsed time, then ascending ID. */
    size_t solid_ray_count; /**< Latest bounded per-solid ranking. */
    const struct analyze_hotshot_solid_ray *solid_rays;
    uint64_t solid_ray_revision; /**< Changes only with ranking or detail content. */
    size_t solid_ray_rays; /**< Sampling progress when this ranking was refreshed. */
    size_t solid_ray_updates, solid_ray_reconstructions;
    double solid_ray_seconds; /**< Coordinator time spent updating solid rankings. */
};

/** Called synchronously by the thread running the analysis, with workers
 * parked. Return nonzero during RUNNING to stop at this batch boundary.
 * A final COMPLETE or CANCELLED notification closes a successful run. */
typedef int (*analyze_hotshot_observer)(const struct analyze_hotshot_snapshot *, void *);

/** Run on an exclusively owned, prepared and bounded scene. May be called
 * on a background thread. Do not trace, edit or free that scene concurrently
 * or reenter it from the observer. Keep callbacks short and do not throw.
 * Storage grows with workers times prepared solids and regions, plus one
 * batch of rays and up to top_rays candidates per worker. Only retained
 * slow rays have reconstructed partitions. Per-solid retention additionally
 * uses workers times prepared solids times rays_per_solid candidate storage.
 * Numeric intervals are captured only for admitted candidates. Live
 * rankings use cumulative sampled cost and bounded, cached detail work.
 * Completion and cancellation finish all selected details. Returns 0 on completion,
 * 1 on observer cancellation and -1 on invalid input or failure. The return
 * value is authoritative on failure, which may preclude notification. */
ANALYZE_EXPORT int analyze_hotshot_run(struct rt_i *scene,
	const struct analyze_hotshot_options *options,
	analyze_hotshot_observer observer, void *context);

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
