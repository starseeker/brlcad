/*                    B V S / N A V I G A T I O N . H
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
/** @file bvs/navigation.h
 *
 * Navigation, pointer input and snapping.
 */

#ifndef BVS_NAVIGATION_H
#define BVS_NAVIGATION_H

#include "bvs/defines.h"
#include "vmath.h"
#include "bu/hash.h"

__BEGIN_DECLS

#define BVS_ADJUST_IDLE      0x000ULL
#define BVS_ADJUST_ROT       0x001ULL
#define BVS_ADJUST_TRANS     0x002ULL
#define BVS_ADJUST_SCALE     0x004ULL
#define BVS_ADJUST_CENTER    0x008ULL
#define BVS_ADJUST_CON_X     0x010ULL
#define BVS_ADJUST_CON_Y     0x020ULL
#define BVS_ADJUST_CON_Z     0x040ULL
#define BVS_ADJUST_CON_GRID  0x080ULL
#define BVS_ADJUST_CON_LINES 0x100ULL

#define BVS_SNAP_SHARED 0x1
#define BVS_SNAP_LOCAL  0x2
#define BVS_SNAP_DB     0x4
#define BVS_SNAP_VIEW   0x8
#define BVS_SNAP_TCL    0x10

#define BVS_SNAP_KIND_GRID           0x01ULL
#define BVS_SNAP_KIND_ENDPOINT       0x02ULL
#define BVS_SNAP_KIND_MIDPOINT       0x04ULL
#define BVS_SNAP_KIND_INTERSECTION   0x08ULL
#define BVS_SNAP_KIND_PERPENDICULAR  0x10ULL
#define BVS_SNAP_KIND_TANGENT        0x20ULL
#define BVS_SNAP_KIND_OVERLAY_HANDLE 0x40ULL
#define BVS_SNAP_KIND_DEFAULT_MASK (BVS_SNAP_KIND_GRID | BVS_SNAP_KIND_ENDPOINT | \
	BVS_SNAP_KIND_MIDPOINT | BVS_SNAP_KIND_INTERSECTION | \
	BVS_SNAP_KIND_PERPENDICULAR | BVS_SNAP_KIND_TANGENT | \
	BVS_SNAP_KIND_OVERLAY_HANDLE)

#define BVS_SNAP_STATE_INIT { 0, 0, BVS_SNAP_KIND_DEFAULT_MASK, 10.0 }
#define BVS_MOUSE_DELTA_SETTINGS_INIT { 0.0, 0.0, 0.0, 0.0 }

enum bvs_knobs_category {
    BVS_KNOBS_ALL = 0,
    BVS_KNOBS_RATE = 1,
    BVS_KNOBS_ABS = 2
};

struct bvs_knobs {
    vect_t rot_model;
    int rot_model_active;
    char rot_model_origin;
    void *rot_model_data;

    vect_t rot_object;
    int rot_object_active;
    char rot_object_origin;
    void *rot_object_data;

    vect_t rot_view;
    int rot_view_active;
    char rot_view_origin;
    void *rot_view_data;

    fastf_t scale_rate;
    int scale_rate_active;
    void *scale_rate_data;

    vect_t trans_model;
    int trans_model_active;
    void *trans_model_data;

    vect_t trans_view;
    int trans_view_active;
    void *trans_view_data;

    vect_t abs_rot_model;
    vect_t abs_rot_model_last;
    vect_t abs_rot_object;
    vect_t abs_rot_object_last;
    vect_t abs_rot_view;
    vect_t abs_rot_view_last;

    fastf_t abs_scale;

    vect_t abs_trans_model;
    vect_t abs_trans_model_last;
    vect_t abs_trans_view;
    vect_t abs_trans_view_last;
};

struct bvs_knob_values {
    vect_t rate_rotation;
    vect_t rate_translation;
    fastf_t rate_scale;
    vect_t absolute_rotation;
    vect_t absolute_translation;
    fastf_t absolute_scale;
};

struct bvs_snap_state {
    int lines;
    int source_flags;
    unsigned long long kind_mask;
    double tolerance_factor;
};

struct bvs_mouse_delta_settings {
    fastf_t min_delta;
    fastf_t max_delta;
    fastf_t rotate_scale;
    fastf_t scale_scale;
};

BVS_EXPORT extern void bvs_snap_defaults(struct bvs_view *v);

BVS_EXPORT extern int bvs_snap_state_get(struct bvs_snap_state *record, const struct bvs_view *v);
BVS_EXPORT extern int bvs_snap_state_set(struct bvs_view *v, const struct bvs_snap_state *record);
BVS_EXPORT extern int bvs_snap_lines_get(const struct bvs_view *v);
BVS_EXPORT extern int bvs_snap_lines_set(struct bvs_view *v, int enabled);
BVS_EXPORT extern int bvs_snap_source_flags_get(const struct bvs_view *v);
BVS_EXPORT extern int bvs_snap_source_flags_set(struct bvs_view *v, int flags);
BVS_EXPORT extern unsigned long long bvs_snap_kind_mask_get(const struct bvs_view *v);
BVS_EXPORT extern int bvs_snap_kind_mask_set(struct bvs_view *v, unsigned long long mask);
BVS_EXPORT extern double bvs_snap_tolerance_factor_get(const struct bvs_view *v);
BVS_EXPORT extern int bvs_snap_tolerance_factor_set(struct bvs_view *v, double factor);

BVS_EXPORT extern int bvs_snap_grid_2d(const struct bvs_view *v, fastf_t *vx, fastf_t *vy);

BVS_EXPORT extern int bvs_view_previous_mouse_get(fastf_t *x, fastf_t *y, const struct bvs_view *v);
BVS_EXPORT extern int bvs_view_previous_mouse_set(struct bvs_view *v, fastf_t x, fastf_t y);
BVS_EXPORT extern int bvs_mouse_delta_settings_get(struct bvs_mouse_delta_settings *settings, const struct bvs_view *v);
/** Set validated, passive pointer-delta navigation policy for one view. */
BVS_EXPORT extern int bvs_mouse_delta_settings_set(struct bvs_view *v, const struct bvs_mouse_delta_settings *settings);
/** Clamp a signed pointer delta according to the view's navigation policy. */
BVS_EXPORT extern int bvs_mouse_delta_clamp(fastf_t *dx, fastf_t *dy, const struct bvs_view *v);
/** Apply a normalized pointer drag using the view's navigation policy. */
BVS_EXPORT extern int bvs_mouse_delta_adjust(struct bvs_view *v, int dx, int dy, const point_t keypoint, unsigned long long flags);
BVS_EXPORT extern int bvs_mouse_state_set(struct bvs_view *v, int x, int y);
BVS_EXPORT extern int bvs_view_adjust(struct bvs_view *v, int dx, int dy, const point_t keypoint, int mode, unsigned long long flags);

BVS_EXPORT extern int bvs_knobs_reset(struct bvs_knobs *knobs, int category);
BVS_EXPORT extern unsigned long long bvs_knobs_hash(const struct bvs_knobs *knobs, struct bu_data_hash_state *state);
BVS_EXPORT extern int bvs_knobs_cmd_process(vect_t *rvec, int *do_rot, vect_t *tvec, int *do_tran, struct bvs_view *v, const char *cmd, fastf_t factor, char origin, int model_flag, int incr_flag);
BVS_EXPORT extern int bvs_knobs_translate(struct bvs_view *v, const vect_t tvec, int model_flag);
BVS_EXPORT extern int bvs_knobs_rotate(struct bvs_view *v, const vect_t rvec, char origin, char coords, const matp_t obj_rot, const pointp_t pvt_pt);
BVS_EXPORT extern int bvs_knobs_update_rate_flags(struct bvs_view *v);
BVS_EXPORT extern int bvs_knob_values_get(struct bvs_knob_values *values, const struct bvs_view *v);
BVS_EXPORT extern int bvs_knobs_calibrate(struct bvs_view *v);

__END_DECLS

#endif /* BVS_NAVIGATION_H */

/*
 * Local Variables:
 * mode: C
 * tab-width: 8
 * indent-tabs-mode: t
 * c-file-style: "stroustrup"
 * End:
 * ex: shiftwidth=4 tabstop=8
 */
