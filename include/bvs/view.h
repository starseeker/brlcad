/*                    B V S / V I E W . H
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
/** @file bvs/view.h
 *
 * Passive view state and coordinate transforms.  A view owns its
 * name.  User data and set membership are non-owning.
 */

#ifndef BVS_VIEW_H
#define BVS_VIEW_H

#include <stdint.h>

#include "bu/ptbl.h"
#include "bu/vls.h"
#include "bvs/faceplate.h"
#include "bvs/lod.h"
#include "bvs/navigation.h"

__BEGIN_DECLS

#define BVS_VIEW_MAGIC 0x42565657u
#define BVS_VIEW_SET_MAGIC 0x42565653u

#define BVS_DEFAULT_SCALE 500.0
#define BVS_MIN_SIZE 0.0001
#define BVS_MIN_SCALE 0.00005
#define BVS_AUTOVIEW_SCALE_DEFAULT -1.0

#define BVS_REFRESH_VIEW        0x00000001u
#define BVS_REFRESH_DRAW        0x00000002u
#define BVS_REFRESH_EDIT        0x00000004u
#define BVS_REFRESH_FRAMEBUFFER 0x00000008u
#define BVS_REFRESH_OVERLAY     0x00000010u
#define BVS_REFRESH_FORCE       0x80000000u
#define BVS_REFRESH_ALL         0xffffffffu

enum bvs_framebuffer_mode {
    BVS_FRAMEBUFFER_MODE_OFF = 0,
    BVS_FRAMEBUFFER_MODE_OVERLAY = 1,
    BVS_FRAMEBUFFER_MODE_UNDERLAY = 2,
    /* Above model geometry but below view-local screen features. */
    BVS_FRAMEBUFFER_MODE_INTERLAY = 3
};

struct bvs_view_set;

struct bvs_view {
    uint32_t magic;
    struct bu_vls name;
    void *user_data;
    struct bvs_view_set *view_set;

    int width;
    int height;
    fastf_t scale;
    fastf_t initial_scale;
    fastf_t absolute_scale;
    fastf_t size;
    fastf_t inverse_size;
    fastf_t perspective;
    fastf_t local2base;
    fastf_t base2local;
    uint64_t frame_revision;
    uint32_t refresh_dirty;
    int refresh_enabled;
    int refresh_suppressed;
    int refresh_drawn_count;
    uint64_t frametime;
    int zclip;
    int framebuffer_mode;
    int cleared;
    struct bvs_lod_policy lod_policy;

    vect_t aet;
    point_t eye_pos;
    point_t keypoint;
    point_t current_point;
    int mouse_x;
    int mouse_y;
    fastf_t previous_mouse_x;
    fastf_t previous_mouse_y;
    char coord_mode;
    char rotate_about;

    fastf_t min_mouse_delta;
    fastf_t max_mouse_delta;
    fastf_t rotate_scale;
    fastf_t scale_scale;

    mat_t rotation;
    mat_t center;
    mat_t model2view;
    mat_t pmodel2view;
    mat_t view2model;
    mat_t pmat;

    point_t obb_center;
    vect_t obb_extent1;
    vect_t obb_extent2;
    vect_t obb_extent3;
    fastf_t radius;

    struct bvs_knobs knobs;
    struct bvs_interactive_rect_state interactive_rect;
    struct bvs_adc_state adc;
    struct bvs_grid_state grid;
    struct bvs_lighting_state lighting;
    struct bvs_shading_state shading;
    struct bvs_axes_state model_axes;
    struct bvs_axes_state view_axes;
    struct bvs_other_state center_dot;
    struct bvs_other_state scale_overlay;
    struct bvs_params_state params;
    struct bvs_background_state background;
    struct bvs_snap_state snap;
};

struct bvs_view_set {
    uint32_t magic;
    struct bu_ptbl views;
};

/** Pair create/destroy for heap views, init/clear for caller storage. */

BVS_EXPORT extern struct bvs_view *bvs_view_create(void);
BVS_EXPORT extern void bvs_view_destroy(struct bvs_view *v);
BVS_EXPORT extern void bvs_view_init(struct bvs_view *v);
BVS_EXPORT extern void bvs_view_clear(struct bvs_view *v);
BVS_EXPORT extern int bvs_view_is_valid(const struct bvs_view *v);

/** Copy state, name and borrowed user data, retaining destination set membership. */

BVS_EXPORT extern int bvs_view_copy(struct bvs_view *dst, const struct bvs_view *src);

BVS_EXPORT extern int bvs_view_name_set(struct bvs_view *v, const char *name);
BVS_EXPORT extern const char *bvs_view_name_get(const struct bvs_view *v);
BVS_EXPORT extern int bvs_view_user_data_set(struct bvs_view *v, void *user_data);
BVS_EXPORT extern void *bvs_view_user_data_get(const struct bvs_view *v);
/**
 * Copy sampling parameters for use after the view changes or is released.
 * Set dimensions before requesting a snapshot. Returns zero without
 * changing info if the view or viewport is invalid.
 */
BVS_EXPORT extern int bvs_view_info_get(struct bvs_view_info *info, const struct bvs_view *v);
BVS_EXPORT extern int bvs_view_dimensions_set(struct bvs_view *v, int width, int height);
BVS_EXPORT extern int bvs_view_width_get(const struct bvs_view *v);
BVS_EXPORT extern int bvs_view_height_get(const struct bvs_view *v);
BVS_EXPORT extern fastf_t bvs_view_scale_get(const struct bvs_view *v);
BVS_EXPORT extern fastf_t *bvs_view_scale_storage_get(struct bvs_view *v);
BVS_EXPORT extern fastf_t bvs_view_initial_scale_get(const struct bvs_view *v);
BVS_EXPORT extern int bvs_view_initial_scale_set(struct bvs_view *v, fastf_t scale);
BVS_EXPORT extern fastf_t bvs_view_absolute_scale_get(const struct bvs_view *v);
BVS_EXPORT extern int bvs_view_absolute_scale_set(struct bvs_view *v, fastf_t scale);
BVS_EXPORT extern fastf_t bvs_view_size_get(const struct bvs_view *v);
BVS_EXPORT extern fastf_t bvs_view_inverse_size_get(const struct bvs_view *v);
BVS_EXPORT extern fastf_t bvs_view_radius_get(const struct bvs_view *v);
BVS_EXPORT extern fastf_t bvs_view_perspective_get(const struct bvs_view *v);
BVS_EXPORT extern int bvs_view_perspective_set(struct bvs_view *v, fastf_t perspective);
BVS_EXPORT extern fastf_t bvs_view_local2base_get(const struct bvs_view *v);
BVS_EXPORT extern fastf_t bvs_view_base2local_get(const struct bvs_view *v);
BVS_EXPORT extern int bvs_view_unit_conversion_set(struct bvs_view *v, fastf_t local2base, fastf_t base2local);
BVS_EXPORT extern char bvs_view_coord_get(const struct bvs_view *v);
BVS_EXPORT extern int bvs_view_coord_set(struct bvs_view *v, char coord);
BVS_EXPORT extern char bvs_view_rotate_about_get(const struct bvs_view *v);
BVS_EXPORT extern int bvs_view_rotate_about_set(struct bvs_view *v, char rotate_about);

BVS_EXPORT extern int bvs_refresh_request(struct bvs_view *v, uint32_t flags);
BVS_EXPORT extern int bvs_refresh_dirty_get(const struct bvs_view *v);
BVS_EXPORT extern uint32_t bvs_refresh_consume(struct bvs_view *v);
BVS_EXPORT extern int bvs_refresh_complete(struct bvs_view *v);
BVS_EXPORT extern int bvs_refresh_enabled_get(const struct bvs_view *v);
BVS_EXPORT extern int bvs_refresh_enabled_set(struct bvs_view *v, int enabled);
BVS_EXPORT extern int bvs_refresh_suppressed_get(const struct bvs_view *v);
BVS_EXPORT extern int bvs_refresh_suppress_begin(struct bvs_view *v);
BVS_EXPORT extern int bvs_refresh_suppress_end(struct bvs_view *v);
BVS_EXPORT extern int bvs_refresh_drawn_count_get(const struct bvs_view *v);
BVS_EXPORT extern int bvs_refresh_drawn_count_set(struct bvs_view *v, int count);
BVS_EXPORT extern uint64_t bvs_view_frame_revision_get(const struct bvs_view *v);
BVS_EXPORT extern uint64_t bvs_view_frame_revision_bump(struct bvs_view *v);
BVS_EXPORT extern unsigned long long bvs_view_hash(const struct bvs_view *v);
BVS_EXPORT extern int bvs_view_frametime_set(struct bvs_view *v, uint64_t frametime);
BVS_EXPORT extern uint64_t bvs_view_frametime_get(const struct bvs_view *v);
BVS_EXPORT extern int bvs_view_zclip_get(const struct bvs_view *v);
BVS_EXPORT extern int bvs_view_zclip_set(struct bvs_view *v, int zclip);
BVS_EXPORT extern int bvs_framebuffer_mode_get(const struct bvs_view *v);
BVS_EXPORT extern int bvs_framebuffer_mode_set(struct bvs_view *v, int mode);
BVS_EXPORT extern int bvs_view_cleared_get(const struct bvs_view *v);
BVS_EXPORT extern int bvs_view_cleared_set(struct bvs_view *v, int cleared);

BVS_EXPORT extern int bvs_view_update(struct bvs_view *v);
BVS_EXPORT extern int bvs_view_model2view_get(mat_t model2view, const struct bvs_view *v);
BVS_EXPORT extern int bvs_view_model2view_set(struct bvs_view *v, const mat_t model2view);
BVS_EXPORT extern int bvs_view_view2model_get(mat_t view2model, const struct bvs_view *v);
BVS_EXPORT extern int bvs_view_view2model_set(struct bvs_view *v, const mat_t view2model);
BVS_EXPORT extern int bvs_view_pmodel2view_get(mat_t pmodel2view, const struct bvs_view *v);
BVS_EXPORT extern int bvs_view_pmodel2view_set(struct bvs_view *v, const mat_t pmodel2view);
BVS_EXPORT extern int bvs_view_pmat_get(mat_t pmat, const struct bvs_view *v);
BVS_EXPORT extern int bvs_view_pmat_set(struct bvs_view *v, const mat_t pmat);
BVS_EXPORT extern int bvs_view_rotation_get(mat_t rotation, const struct bvs_view *v);
BVS_EXPORT extern int bvs_view_rotation_set(struct bvs_view *v, const mat_t rotation);
BVS_EXPORT extern int bvs_view_orientation_quat_get(quat_t orientation, const struct bvs_view *v);
BVS_EXPORT extern int bvs_view_center_mat_get(mat_t center, const struct bvs_view *v);
BVS_EXPORT extern int bvs_view_center_mat_set(struct bvs_view *v, const mat_t center);
BVS_EXPORT extern int bvs_view_center_get(point_t center, const struct bvs_view *v);
BVS_EXPORT extern int bvs_view_center_set(struct bvs_view *v, const point_t center);
BVS_EXPORT extern int bvs_view_scale_set(struct bvs_view *v, fastf_t scale);
BVS_EXPORT extern int bvs_view_scale_state_set(struct bvs_view *v, fastf_t scale, fastf_t initial_scale, fastf_t absolute_scale, fastf_t size, fastf_t inverse_size);
BVS_EXPORT extern int bvs_view_size_set(struct bvs_view *v, fastf_t size);
BVS_EXPORT extern int bvs_view_aet_get(vect_t aet, const struct bvs_view *v);
BVS_EXPORT extern int bvs_view_aet_set(struct bvs_view *v, const vect_t aet);
BVS_EXPORT extern int bvs_view_aet_state_set(struct bvs_view *v, const vect_t aet);
BVS_EXPORT extern int bvs_view_eye_pos_get(point_t eye_pos, const struct bvs_view *v);
BVS_EXPORT extern int bvs_view_eye_pos_set(struct bvs_view *v, const point_t eye_pos);
BVS_EXPORT extern int bvs_view_keypoint_get(point_t keypoint, const struct bvs_view *v);
BVS_EXPORT extern int bvs_view_keypoint_set(struct bvs_view *v, const point_t keypoint);
BVS_EXPORT extern int bvs_view_current_point_get(point_t current_point, const struct bvs_view *v);
BVS_EXPORT extern int bvs_view_current_point_set(struct bvs_view *v, const point_t current_point);

/** Center on min/max and fit their rotation-invariant bounding sphere.
 *
 * The resulting horizontal view span also accounts for the current viewport
 * aspect ratio, so every orientation of the supplied bounds remains visible.
 */
BVS_EXPORT extern int bvs_view_autoview_bounds(struct bvs_view *v, fastf_t scale, const point_t min, const point_t max);
BVS_EXPORT extern int bvs_view_screen_to_view(fastf_t *vx, fastf_t *vy, const struct bvs_view *v, fastf_t sx, fastf_t sy);

BVS_EXPORT extern int bvs_view_screen_to_model(point_t model_point, const struct bvs_view *v, fastf_t sx, fastf_t sy);
BVS_EXPORT extern int bvs_view_plane_get(plane_t *plane, const struct bvs_view *v);

/** Sets track views without taking ownership of their storage. */

BVS_EXPORT extern struct bvs_view_set *bvs_view_set_create(void);
BVS_EXPORT extern void bvs_view_set_destroy(struct bvs_view_set *s);
BVS_EXPORT extern void bvs_view_set_init(struct bvs_view_set *s);
BVS_EXPORT extern void bvs_view_set_clear(struct bvs_view_set *s);
BVS_EXPORT extern int bvs_view_set_add(struct bvs_view_set *s, struct bvs_view *v);
BVS_EXPORT extern int bvs_view_set_remove(struct bvs_view_set *s, struct bvs_view *v);
BVS_EXPORT extern struct bu_ptbl *bvs_view_set_views(struct bvs_view_set *s);
BVS_EXPORT extern struct bvs_view *bvs_view_set_find(struct bvs_view_set *s, const char *name);

__END_DECLS

#endif /* BVS_VIEW_H */

/*
 * Local Variables:
 * mode: C
 * tab-width: 8
 * indent-tabs-mode: t
 * c-file-style: "stroustrup"
 * End:
 * ex: shiftwidth=4 tabstop=8
 */
