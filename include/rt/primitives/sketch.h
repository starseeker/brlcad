/*                        S K E T C H . H
 * BRL-CAD
 *
 * Copyright (c) 1993-2026 United States Government as represented by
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
/** @addtogroup rt_sketch */
/** @{ */
/** @file rt/primitives/sketch.h */

#ifndef RT_PRIMITIVES_SKETCH_H
#define RT_PRIMITIVES_SKETCH_H

#include "common.h"
#include "vmath.h"
#include "bg/polygon_types.h"
#include "bu/color.h"
#include "bu/list.h"
#include "bu/vls.h"
#include "bn/tol.h"
#include "rt/defines.h"
#include "rt/directory.h"
#include "rt/db_instance.h"

__BEGIN_DECLS

struct bg_tess_tol;
struct bn_tol;
struct rt_db_internal;
struct rt_primitive_lod_realization;
struct rt_sketch_polygon;

#define RT_SKETCH_POLYGON_GENERAL   0
#define RT_SKETCH_POLYGON_CIRCLE    1
#define RT_SKETCH_POLYGON_ELLIPSE   2
#define RT_SKETCH_POLYGON_RECTANGLE 3
#define RT_SKETCH_POLYGON_SQUARE    4

/**
 * Public value representation of view-polygon data stored in a SKETCH.
 *
 * The bg_polygon memory is caller-owned.  Initialize with
 * rt_sketch_polygon_data_init, release with rt_sketch_polygon_data_free, and
 * use rt_sketch_polygon_data_copy for deep copies.
 */
struct rt_sketch_polygon_data {
    int type;
    int fill_flag;
    vect2d_t fill_dir;
    fastf_t fill_delta;
    struct bu_color fill_color;
    point_t origin_point;
    plane_t vp;
    fastf_t vZ;
    struct bg_polygon polygon;

    int have_edge_color;
    struct bu_color edge_color;
};

/* SKETCH specific editing info */
struct rt_sketch_edit {
    int curr_vert;  /* index of the currently selected vertex (-1 = none) */
    int curr_seg;   /* index of the currently selected curve segment (-1 = none) */
    /* Mouse-proximity pick: ft_edit_xy stores cursor here; ft_edit reads it */
    point_t v_pos;      /* view-space cursor position set by ft_edit_xy */
    int v_pos_valid;    /* non-zero when v_pos holds a pending proximity query */
    vect2d_t last_segment_delta; /* last applied segment motion, base units */
    int last_segment_delta_valid;
};

/** An independently owned polynomial or rational Bezier span.
 *
 * Control points are Euclidean.  A NULL weights array denotes a polynomial
 * span; otherwise every weight is finite, positive, and normalized by a
 * common scale.
 */
struct rt_sketch_bezier_span {
    int degree;
    point2d_t *ctl_points;
    fastf_t *weights;
};

/** The non-empty knot spans of a NURBS curve in exact Bezier form. */
struct rt_sketch_bezier_curve {
    size_t count;
    struct rt_sketch_bezier_span *spans;
};

/** Stable semantic kinds reported for edit-display sketch segments. */
enum rt_sketch_edit_segment_type {
    RT_SKETCH_EDIT_SEGMENT_UNKNOWN = 0,
    RT_SKETCH_EDIT_SEGMENT_LINE,
    RT_SKETCH_EDIT_SEGMENT_ARC,
    RT_SKETCH_EDIT_SEGMENT_BEZIER,
    RT_SKETCH_EDIT_SEGMENT_NURB
};

/**
 * Caller-owned retained edit geometry for a sketch.
 *
 * vertices contains the exact 3-D model-space position of every sketch
 * vertex.  line_points/line_commands contain a tessellated presentation of
 * all curve segments.  line_segments maps every line command to its stable
 * source segment index, allowing a renderer to present many line pieces as
 * one selectable feature.  segment_types has segment_count entries.
 *
 * Initialize to zero, populate with rt_sketch_edit_geometry_get, and release
 * with rt_sketch_edit_geometry_free.  Memory is allocated and released by
 * librt so the contract is safe across Windows CRT boundaries.
 */
struct rt_sketch_edit_geometry {
    point_t *vertices;
    size_t vertex_count;
    point_t *line_points;
    int *line_commands;
    int *line_segments;
    size_t line_count;
    int *segment_types;
    size_t segment_count;
};

RT_EXPORT extern void
rt_sketch_edit_geometry_free(struct rt_sketch_edit_geometry *geometry);

RT_EXPORT extern int
rt_sketch_edit_geometry_get(struct rt_sketch_edit_geometry *geometry,
	struct rt_db_internal *ip, const struct bg_tess_tol *ttol);

RT_EXPORT extern int rt_check_curve(const struct rt_curve *crv,
				    const struct rt_sketch_internal *skt,
				    int noisy);

RT_EXPORT extern void rt_sketch_bounds(struct rt_sketch_internal *sketch,
				       fastf_t *bounds);

/**
 * Convert a sketch NURBS segment into exact polynomial or rational Bezier
 * spans.  Rational sketch vertices are interpreted as homogeneous numerator
 * coordinates and returned as Euclidean controls with separate weights.
 *
 * Returns zero on success.  The result is initialized to empty on entry and
 * must be released with rt_sketch_bezier_curve_free() after success.
 */
RT_EXPORT extern int rt_sketch_nurb_to_beziers(
	struct rt_sketch_bezier_curve *result,
	const struct rt_sketch_internal *sketch,
	const struct nurb_seg *segment);

/** Convert any supported sketch segment into exact Bezier spans.
 *
 * Lines and polynomial Beziers map to one span, circular arcs map to exact
 * rational quadratic spans, and NURBS map one-to-one with their non-empty
 * knot spans.  Segment traversal direction does not change the geometric
 * spans.  The initialized result must be released with
 * rt_sketch_bezier_curve_free() after success.
 */
RT_EXPORT extern int rt_sketch_segment_to_beziers(
	struct rt_sketch_bezier_curve *result,
	const struct rt_sketch_internal *sketch,
	size_t segment_index);

/** Recover the exact center, radius, and directed angular interval of a
 * circular sketch segment. */
RT_EXPORT extern int rt_sketch_arc_parameters(
	point2d_t center,
	fastf_t *radius,
	fastf_t *start_angle,
	fastf_t *sweep_angle,
	const struct rt_sketch_internal *sketch,
	const struct carc_seg *segment);

/** Release all storage owned by a mapped Bezier curve and reset it. */
RT_EXPORT extern void rt_sketch_bezier_curve_free(
	struct rt_sketch_bezier_curve *curve);

RT_EXPORT extern void rt_curve_reverse_segment(uint32_t *lng);
RT_EXPORT extern void rt_curve_order_segments(struct rt_curve *crv);

RT_EXPORT extern void rt_copy_curve(struct rt_curve *crv_out,
				    const struct rt_curve *crv_in);

RT_EXPORT extern void rt_curve_free(struct rt_curve *crv);
RT_EXPORT extern void rt_copy_curve(struct rt_curve *crv_out,
				    const struct rt_curve *crv_in);
RT_EXPORT extern struct rt_sketch_internal *rt_copy_sketch(const struct rt_sketch_internal *sketch_ip);

RT_EXPORT extern int rt_sketch_wireframe_line_set(struct rt_primitive_lod_realization *realization, struct rt_db_internal *ip, const struct bg_tess_tol *ttol, const struct bn_tol *tol);

RT_EXPORT extern void rt_sketch_polygon_data_init(struct rt_sketch_polygon_data *poly);

RT_EXPORT extern void rt_sketch_polygon_data_free(struct rt_sketch_polygon_data *poly);

RT_EXPORT extern int rt_sketch_polygon_data_copy(struct rt_sketch_polygon_data *dest,
						 const struct rt_sketch_polygon_data *src);

RT_EXPORT extern int
db_sketch_to_polygon_data(struct rt_sketch_polygon_data *poly,
			  const char *sname,
			  struct db_i *dbip,
			  struct directory *dp);

RT_EXPORT extern struct directory *
db_sketch_polygon_data_to_sketch(struct db_i *dbip,
				 const char *sname,
				 const struct rt_sketch_polygon_data *poly);

/**
 * Replace an existing sketch with polygon data.
 *
 * Unlike db_sketch_polygon_data_to_sketch(), this routine requires @p sname
 * to identify an existing sketch.  It will not replace an object of another
 * type and it will not create a missing object.
 */
RT_EXPORT extern struct directory *
db_sketch_polygon_data_update_sketch(struct db_i *dbip,
				     const char *sname,
				     const struct rt_sketch_polygon_data *poly);

RT_EXPORT extern struct directory *
db_sketch_polygon_to_sketch(struct db_i *dbip, const char *sname, const struct rt_sketch_polygon *poly, const unsigned char edge_rgb[3]);

RT_EXPORT extern struct rt_sketch_polygon *
db_sketch_to_polygon(const char *sname, struct db_i *dbip, struct directory *dp);

RT_EXPORT extern const struct bg_polygon *
rt_sketch_polygon_bg_polygon(const struct rt_sketch_polygon *poly);

RT_EXPORT extern void
rt_sketch_polygon_destroy(struct rt_sketch_polygon *poly);

__END_DECLS

/** @} */

#endif /* RT_PRIMITIVES_SKETCH_H */

/*
 * Local Variables:
 * tab-width: 8
 * mode: C
 * indent-tabs-mode: t
 * c-file-style: "stroustrup"
 * End:
 * ex: shiftwidth=4 tabstop=8
 */
