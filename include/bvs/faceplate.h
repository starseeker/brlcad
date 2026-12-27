/*                    B V S / F A C E P L A T E . H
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
/** @file bvs/faceplate.h
 *
 * View decorations and display settings.
 */

#ifndef BVS_FACEPLATE_H
#define BVS_FACEPLATE_H

#include "bvs/defines.h"
#include "vmath.h"

__BEGIN_DECLS

/* Historical normalized view-coordinate range used by ADC/grid style tools. */
#define BVS_VIEW_MAX 2047.0
#define BVS_VIEW_MIN -2048.0
#define BVS_VIEW_RANGE 4095.0
#define BVS_INV_VIEW 0.00048828125
#define BVS_INV_4096 0.000244140625

enum bvs_normal_style {
    BVS_NORMAL_AUTHORED = 0, /**< authored normals, geometric-flat fallback */
    BVS_NORMAL_FLAT = 1,     /**< force one geometric normal per triangle */
    BVS_NORMAL_SMOOTH = 2    /**< synthesize crease-aware presentation normals */
};

/** Camera-relative lighting presets shared by every display client. */
enum bvs_lighting_profile {
    BVS_LIGHTING_STUDIO = 0, /**< asymmetric key/fill/rim inspection lighting */
    BVS_LIGHTING_MGED = 1    /**< historical straight-on MGED headlight */
};

#define BVS_INTERACTIVE_RECT_STATE_INIT { 0, 0, 0, 0, {0, 0}, {0, 0}, 0.0, 0.0, 0.0, 0.0, {0, 0, 0}, {0, 0, 0}, {0, 0}, 0.0 }
#define BVS_MEASURE_RESULT_INIT { 0.0, 0.0, 0.0, 0 }
#define BVS_ADC_STATE_INIT { 0, 0, 0, 0, 0, 0, VINIT_ZERO, VINIT_ZERO, VINIT_ZERO, 0.0, 0.0, 0.0, 0, 0, 0, 0, VINIT_ZERO, VINIT_ZERO, VINIT_ZERO, {0, 0, 0}, {0, 0, 0}, 0 }
#define BVS_GRID_STATE_INIT { 0, 0, 0, 0, VINIT_ZERO, 0.0, 0.0, 0, 0, {0, 0, 0} }
/* Studio camera rig on, scene lights off, and camera tracking enabled.  The
 * primary light travels obliquely from the viewer's upper-left into the scene;
 * the renderer supplies the complementary fill and rim directions. */
#define BVS_LIGHTING_STATE_INIT { 0, BVS_LIGHTING_STUDIO, 1, 0, 1, {0.35, -0.25, -1.0} }
#define BVS_SHADING_STATE_INIT { 0, BVS_NORMAL_AUTHORED, 60.0 }
#define BVS_AXES_STATE_INIT { 0, VINIT_ZERO, 0.0, 0, {0, 0, 0}, 0, 0, {0, 0, 0}, 0, 0, 0, 0, 0.0, 0, 0, {0, 0, 0}, {0, 0, 0} }
#define BVS_OTHER_STATE_INIT { 0, {0, 0, 0}, {0, 0, 0}, 0 }
#define BVS_PARAMS_STATE_INIT { 0, 0, 0, 0, 0, 0, 0, {0, 0, 0}, 0 }

struct bvs_interactive_rect_state {
    int active;
    int draw;
    int line_width;
    int line_style;
    int pos[2];
    int dim[2];
    fastf_t x;
    fastf_t y;
    fastf_t width;
    fastf_t height;
    int bg[3];
    int color[3];
    int cdim[2];
    fastf_t aspect;
};

struct bvs_measure_result {
    fastf_t distance;
    fastf_t projection;
    fastf_t normal_alignment;
    int valid;
};

struct bvs_adc_state {
    int         draw;
    int         dv_x;
    int         dv_y;
    int         dv_a1;
    int         dv_a2;
    int         dv_dist;
    fastf_t     pos_model[3];
    fastf_t     pos_view[3];
    fastf_t     pos_grid[3];
    fastf_t     a1;
    fastf_t     a2;
    fastf_t     dst;
    int         anchor_pos;
    int         anchor_a1;
    int         anchor_a2;
    int         anchor_dst;
    fastf_t     anchor_pt_a1[3];
    fastf_t     anchor_pt_a2[3];
    fastf_t     anchor_pt_dst[3];
    int         line_color[3];
    int         tick_color[3];
    int         line_width;
};

struct bvs_grid_state {
    int       rc;
    int       draw;
    int       adaptive;
    int       snap;
    fastf_t   anchor[3];
    fastf_t   res_h;
    fastf_t   res_v;
    int       res_major_h;
    int       res_major_v;
    int       color[3];
};

struct bvs_lighting_state {
    int       rc;
    int       profile;                /**< enum bvs_lighting_profile */
    int       headlight_enabled;      /**< camera-driven headlight on/off */
    int       scene_lights_enabled;   /**< in-scene (database) lights on/off */
    int       headlight_tracks_camera;/**< headlight follows camera vs scene-fixed */
    fastf_t   headlight_offset[3];    /**< eye-space headlight direction offset */
};

struct bvs_shading_state {
    int       rc;
    int       normal_style;
    fastf_t   normal_crease_angle;
};

struct bvs_axes_state {
    int       draw;
    point_t   axes_pos;
    fastf_t   axes_size;
    int       line_width;
    int       axes_color[3];
    int       pos_only;
    int       label_flag;
    int       label_color[3];
    int       triple_color;
    int       tick_enabled;
    int       tick_length;
    int       tick_major_length;
    fastf_t   tick_interval;
    int       ticks_per_major;
    int       tick_threshold;
    int       tick_color[3];
    int       tick_major_color[3];
};

struct bvs_other_state {
    int gos_draw;
    int gos_line_color[3];
    int gos_text_color[3];
    int gos_font_size;
};

struct bvs_params_state {
    int draw;
    int draw_size;
    int draw_center;
    int draw_az;
    int draw_el;
    int draw_tw;
    int draw_fps;
    int color[3];
    int font_size;
};

#define BVS_BACKGROUND_STATE_INIT {{0, 0, 0}, {0, 0, 0}}
struct bvs_background_state {
    int bottom[3];
    int top[3];
};

BVS_EXPORT extern void bvs_faceplate_defaults(struct bvs_view *v);

BVS_EXPORT extern int bvs_interactive_rect_state_get(struct bvs_interactive_rect_state *record, const struct bvs_view *v);
BVS_EXPORT extern int bvs_interactive_rect_state_set(struct bvs_view *v, const struct bvs_interactive_rect_state *record);
BVS_EXPORT extern int bvs_adc_state_get(struct bvs_adc_state *record, const struct bvs_view *v);
BVS_EXPORT extern int bvs_adc_state_set(struct bvs_view *v, const struct bvs_adc_state *record);
BVS_EXPORT extern void bvs_adc_model_to_view(struct bvs_adc_state *adcs, mat_t model2view, fastf_t amax);
BVS_EXPORT extern void bvs_adc_grid_to_view(struct bvs_adc_state *adcs, mat_t model2view, fastf_t amax);
BVS_EXPORT extern void bvs_adc_view_to_grid(struct bvs_adc_state *adcs, mat_t model2view);
BVS_EXPORT extern void bvs_adc_reset(struct bvs_adc_state *adcs, mat_t view2model, mat_t model2view);
BVS_EXPORT extern int bvs_grid_state_get(struct bvs_grid_state *record, const struct bvs_view *v);
BVS_EXPORT extern int bvs_grid_state_set(struct bvs_view *v, const struct bvs_grid_state *record);
BVS_EXPORT extern int bvs_lighting_state_get(struct bvs_lighting_state *record, const struct bvs_view *v);
BVS_EXPORT extern int bvs_lighting_state_set(struct bvs_view *v, const struct bvs_lighting_state *record);
BVS_EXPORT extern int bvs_shading_state_get(struct bvs_shading_state *record, const struct bvs_view *v);
BVS_EXPORT extern int bvs_shading_state_set(struct bvs_view *v, const struct bvs_shading_state *record);
BVS_EXPORT extern int bvs_model_axes_state_get(struct bvs_axes_state *record, const struct bvs_view *v);
BVS_EXPORT extern int bvs_model_axes_state_set(struct bvs_view *v, const struct bvs_axes_state *record);
BVS_EXPORT extern int bvs_view_axes_state_get(struct bvs_axes_state *record, const struct bvs_view *v);
BVS_EXPORT extern int bvs_view_axes_state_set(struct bvs_view *v, const struct bvs_axes_state *record);
BVS_EXPORT extern int bvs_center_dot_state_get(struct bvs_other_state *record, const struct bvs_view *v);
BVS_EXPORT extern int bvs_center_dot_state_set(struct bvs_view *v, const struct bvs_other_state *record);
BVS_EXPORT extern int bvs_scale_overlay_state_get(struct bvs_other_state *record, const struct bvs_view *v);
BVS_EXPORT extern int bvs_scale_overlay_state_set(struct bvs_view *v, const struct bvs_other_state *record);
BVS_EXPORT extern int bvs_params_state_get(struct bvs_params_state *record, const struct bvs_view *v);
BVS_EXPORT extern int bvs_params_state_set(struct bvs_view *v, const struct bvs_params_state *record);
BVS_EXPORT extern int bvs_background_state_get(struct bvs_background_state *record, const struct bvs_view *v);
BVS_EXPORT extern int bvs_background_state_set(struct bvs_view *v, const struct bvs_background_state *record);

__END_DECLS

#endif /* BVS_FACEPLATE_H */

/*
 * Local Variables:
 * mode: C
 * tab-width: 8
 * indent-tabs-mode: t
 * c-file-style: "stroustrup"
 * End:
 * ex: shiftwidth=4 tabstop=8
 */
