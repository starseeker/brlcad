/*                 D R A W . H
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
/** @file rt/draw.h
 * Caller-owned display geometry, independent of scene and view lifetimes.
 */

#ifndef RT_DRAW_H
#define RT_DRAW_H

#include "common.h"

#include <stdint.h>
#include "bg/vlist.h"
#include "rt/defines.h"

struct bg_tess_tol;
struct bn_tol;
struct bvs_view_info;
struct rt_db_internal;
union tree;

__BEGIN_DECLS

/**
 * Visit database leaves in tree order with their effective drawing Boolean
 * operation.  Complemented leaves are reported as OP_SUBTRACT; nested
 * subtraction restores positive leaves to OP_UNION.  The input tree is not
 * modified, and matrix storage is borrowed for the duration of the callback.
 */
typedef void (*rt_tree_draw_leaf_func_t)(const char *name,
	const matp_t matrix, int bool_op, void *data);
RT_EXPORT extern void rt_tree_draw_leaves(const union tree *tp, int bool_op,
	int complemented, rt_tree_draw_leaf_func_t leaf, void *data);

/** Whether this internal has a native indexed mesh provider. */
RT_EXPORT extern int rt_obj_has_indexed_face_set(struct rt_db_internal *ip);

/**
 * Faces are runs of point indices terminated by -1. When present, normals
 * are in corner order, excluding delimiters. Source identity is an opaque
 * token for the live internal, never a persistent database key.
 */
struct rt_primitive_indexed_face_set {
    point_t *points;
    size_t point_count;
    vect_t *normals;
    size_t normal_count;
    int *indices;
    size_t index_count;
    /* Optional triangle-edge index pairs (2 * feature_edge_count ints into
     * points) corresponding to exact B-Rep 3-D topological edges. */
    int *feature_edges;
    size_t feature_edge_count;
    /* Optional authoritative bounds of the represented source object.  These
     * are deliberately distinct from the bounds of the emitted vertices:
     * sampled, clipped, or otherwise approximate display geometry need not
     * contain every source extremum. */
    int source_bounds_valid;
    point_t source_bounds_min;
    point_t source_bounds_max;
    uint64_t source_identity;
    uint64_t geometry_revision;
};

/**
 * Zero-initialize before first use. Success replaces the previous arrays
 * and increments geometry_revision. Failure leaves the result untouched.
 * Returns zero on success, -4 for unsupported drawing methods and another
 * negative value for invalid arguments or geometry.
 */
RT_EXPORT extern int
rt_obj_indexed_face_set(struct rt_primitive_indexed_face_set *out,
	struct rt_db_internal *ip, const struct bg_tess_tol *ttol,
	const struct bn_tol *tol);

/**
 * As above, with cooperative cancellation. The callback may run on worker
 * threads and must keep returning nonzero once cancellation is requested.
 * Cancellation leaves the previous result intact.
 */
RT_EXPORT extern int
rt_obj_indexed_face_set_cancellable(struct rt_primitive_indexed_face_set *out,
	struct rt_db_internal *ip, const struct bg_tess_tol *ttol,
	const struct bn_tol *tol, int (*cancel)(void *), void *data);

/**
 * Sample a raytraceable object as oriented triangles. Combinations must
 * retain their source database and name. Output uses object coordinates
 * and includes the source bounds before sampling. The same ownership and
 * replacement rules as rt_obj_indexed_face_set apply.
 */
RT_EXPORT extern int
rt_obj_sampled_face_set(struct rt_primitive_indexed_face_set *out,
	struct rt_db_internal *ip);

/** Release arrays in the allocating library and reset the result. */
RT_EXPORT extern void
rt_primitive_indexed_face_set_free(struct rt_primitive_indexed_face_set *face_set);

/* Keep command encodings aligned with BG line-layer and vlist streams. */
enum rt_primitive_line_command {
    RT_PRIMITIVE_LINE_MOVE = BG_VLIST_LINE_MOVE,
    RT_PRIMITIVE_LINE_DRAW = BG_VLIST_LINE_DRAW,
    RT_PRIMITIVE_POINT_DRAW = BG_VLIST_POINT_DRAW
};

struct rt_primitive_lod_realization {
    point_t *line_points;
    int *line_commands;
    size_t line_count;
    size_t line_capacity;
    int has_line_set;
    uint64_t source_identity;
    uint64_t geometry_revision;
};

/**
 * Return model-space line and point commands. The same initialization
 * and replacement rules as rt_obj_indexed_face_set apply. A plot needing
 * additional vlist state cannot be represented and returns -4.
 */
RT_EXPORT extern int
rt_obj_wireframe_line_set(struct rt_primitive_lod_realization *out,
	struct rt_db_internal *ip, const struct bg_tess_tol *ttol,
	const struct bn_tol *tol);

/** Use the primitive's adaptive plot with an independent view snapshot. */
RT_EXPORT extern int
rt_obj_lod_realize(struct rt_primitive_lod_realization *out,
	struct rt_db_internal *ip, const struct bn_tol *tol,
	const struct bvs_view_info *info, fastf_t s_size);

RT_EXPORT extern void
rt_primitive_lod_realization_free(struct rt_primitive_lod_realization *out);

__END_DECLS

#endif /* RT_DRAW_H */
