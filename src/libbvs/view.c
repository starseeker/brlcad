/*                    B V S / V I E W . C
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
/** @file libbvs/view.c
 *
 * Scene-graph-free view mechanics.
 */

#include "common.h"

#include <math.h>
#include <string.h>

#include "vmath.h"
#include "bg/plane.h"
#include "bn/mat.h"
#include "bn/qmath.h"
#include "bu/malloc.h"
#include "bu/str.h"
#include "bvs.h"

struct bvs_context_callback_record {
    bvs_context_callback_t callback;
    void *client_data;
};

struct bvs_context_owner_data_record {
    const void *key;
    void *data;
};

static void
bvs_view_mat_aet(struct bvs_view *v)
{
    mat_t tmat;
    fastf_t twist;
    fastf_t c_twist;
    fastf_t s_twist;

    if (!v)
	return;

    bn_mat_angles(v->rotation, 270.0 + v->aet[Y], 0.0, 270.0 - v->aet[X]);
    twist = -v->aet[Z] * DEG2RAD;
    c_twist = cos(twist);
    s_twist = sin(twist);
    bn_mat_zrot(tmat, s_twist, c_twist);
    bn_mat_mul2(tmat, v->rotation);
}

struct bvs_view *
bvs_view_create(void)
{
    struct bvs_view *v = NULL;
    BU_ALLOC(v, struct bvs_view);
    bvs_view_init(v);
    return v;
}

void
bvs_view_destroy(struct bvs_view *v)
{
    if (!v)
	return;

    bvs_view_clear(v);
    bu_free(v, "bvs_view");
}

void
bvs_view_init(struct bvs_view *v)
{
    if (!v)
	return;

    memset(v, 0, sizeof(*v));
    v->magic = BVS_VIEW_MAGIC;
    bu_vls_init(&v->name);
    v->scale = BVS_DEFAULT_SCALE;
    v->initial_scale = v->scale;
    v->absolute_scale = 0.0;
    v->size = 2.0 * v->scale;
    v->inverse_size = 1.0 / v->size;
    v->local2base = 1.0;
    v->base2local = 1.0;
    v->refresh_enabled = 1;
    bvs_lod_policy_init(&v->lod_policy);
    VSET(v->aet, 35.0, 25.0, 0.0);
    VSET(v->eye_pos, 0.0, 0.0, 1.0);
    v->coord_mode = 'v';
    v->rotate_about = 'v';
    v->min_mouse_delta = -20.0;
    v->max_mouse_delta = 20.0;
    v->rotate_scale = 0.4;
    v->scale_scale = 2.0;
    MAT_IDN(v->rotation);
    MAT_IDN(v->center);
    MAT_IDN(v->model2view);
    MAT_IDN(v->pmodel2view);
    MAT_IDN(v->view2model);
    MAT_IDN(v->pmat);
    v->radius = 1.0;
    bvs_knobs_reset(&v->knobs, BVS_KNOBS_ALL);
    bvs_faceplate_defaults(v);
    bvs_snap_defaults(v);
    bvs_view_mat_aet(v);
    bvs_view_update(v);
}

void
bvs_view_clear(struct bvs_view *v)
{
    if (!bvs_view_is_valid(v))
	return;

    if (v->view_set)
	bvs_view_set_remove(v->view_set, v);
    bu_vls_free(&v->name);
    v->magic = 0;
}

int
bvs_view_is_valid(const struct bvs_view *v)
{
    return (v && v->magic == BVS_VIEW_MAGIC);
}

void
bvs_view_info_init(struct bvs_view_info *info)
{
    struct bvs_view_info defaults = BVS_VIEW_INFO_INIT;
    if (info)
	*info = defaults;
}

static fastf_t
sampling_scale(fastf_t scale)
{
    return isfinite(scale) && scale > SMALL_FASTF ? scale : 1.0;
}

void
bvs_view_info_sanitize(struct bvs_view_info *info)
{
    if (!info)
	return;

    if (info->width <= 0)
	info->width = 1;
    if (info->height <= 0)
	info->height = 1;
    info->size = sampling_scale(info->size);
    info->lod.scale = sampling_scale(info->lod.scale);
    info->lod.curve_scale = sampling_scale(info->lod.curve_scale);
    info->lod.point_scale = sampling_scale(info->lod.point_scale);
}

void
bvs_lod_policy_init(struct bvs_lod_policy *policy)
{
    struct bvs_lod_policy defaults = BVS_LOD_POLICY_INIT;
    if (policy)
	*policy = defaults;
}

void
bvs_lod_policy_sanitize(struct bvs_lod_policy *policy)
{
    if (!policy)
	return;

    policy->scale = sampling_scale(policy->scale);
    policy->curve_scale = sampling_scale(policy->curve_scale);
    policy->point_scale = sampling_scale(policy->point_scale);
}

int
bvs_lod_policy_equal(const struct bvs_lod_policy *left,
    const struct bvs_lod_policy *right)
{
    return left && right && left->policy == right->policy &&
	left->forced_level == right->forced_level &&
	left->mesh_enabled == right->mesh_enabled &&
	left->csg_enabled == right->csg_enabled &&
	left->zoom_refresh == right->zoom_refresh &&
	left->bot_threshold == right->bot_threshold &&
	EQUAL(left->scale, right->scale) &&
	EQUAL(left->curve_scale, right->curve_scale) &&
	EQUAL(left->point_scale, right->point_scale);
}

int
bvs_view_lod_policy_get(struct bvs_lod_policy *policy, const struct bvs_view *v)
{
    if (!policy || !bvs_view_is_valid(v))
	return 0;

    *policy = v->lod_policy;
    bvs_lod_policy_sanitize(policy);
    return 1;
}

int
bvs_view_lod_policy_set(struct bvs_view *v, const struct bvs_lod_policy *policy)
{
    struct bvs_lod_policy sanitized;

    if (!bvs_view_is_valid(v) || !policy)
	return 0;

    sanitized = *policy;
    bvs_lod_policy_sanitize(&sanitized);
    if (bvs_lod_policy_equal(&v->lod_policy, &sanitized))
	return 1;

    v->lod_policy = sanitized;
    v->frame_revision++;
    (void)bvs_refresh_request(v, BVS_REFRESH_DRAW);
    return 1;
}

fastf_t
bvs_view_lod_curve_scale(const struct bvs_view_info *info)
{
    return info ? sampling_scale(info->lod.curve_scale) : 1.0;
}

size_t
bvs_view_lod_bot_threshold(const struct bvs_view_info *info)
{
    return info ? info->lod.bot_threshold : 0;
}

static fastf_t
bvs_view_avg_size(const struct bvs_view_info *info)
{
    fastf_t view_aspect, x_size, y_size;

    if (!info || info->width <= 0 || info->height <= 0 || info->size <= SMALL_FASTF)
	return 1.0;

    view_aspect = (fastf_t)info->width / info->height;
    x_size = info->size;
    y_size = x_size / view_aspect;

    return (x_size + y_size) / 2.0;
}

fastf_t
bvs_view_avg_sample_spacing(const struct bvs_view_info *info)
{
    fastf_t avg_view_size, avg_view_samples;

    if (!info || info->width <= 0 || info->height <= 0)
	return 1.0;

    avg_view_size = bvs_view_avg_size(info);
    avg_view_samples = ((fastf_t)info->width + info->height) / 2.0;

    return avg_view_size / avg_view_samples;
}

fastf_t
bvs_view_solid_point_spacing(const struct bvs_view_info *info, fastf_t solid_width)
{
    if (solid_width < SQRT_SMALL_FASTF)
	solid_width = SQRT_SMALL_FASTF;

    /* Model a typical curve as a circle half as wide as the visible
     * solid. The chord from the apex down one pixel has length
     * sqrt(2 * radius * drop). Stop at the equator for subpixel
     * curves so the spacing used as a divisor never drops to zero. */
    fastf_t radius = fmin(solid_width, bvs_view_avg_size(info)) / 4.0;
    fastf_t drop = fmin(radius, bvs_view_avg_sample_spacing(info));
    fastf_t scale = info ? sampling_scale(info->lod.point_scale) : 1.0;
    return sqrt(2.0 * radius * drop) / scale;
}

int
bvs_view_copy(struct bvs_view *dst, const struct bvs_view *src)
{
    if (!bvs_view_is_valid(dst) || !bvs_view_is_valid(src))
	return 0;

    if (dst == src)
	return 1;

    /* Name storage and membership belong to each view independently. */
    struct bu_vls name = dst->name;
    struct bvs_view_set *set = dst->view_set;
    *dst = *src;
    dst->view_set = set;
    dst->name = name;
    bu_vls_strcpy(&dst->name, bu_vls_cstr(&src->name));
    return 1;
}

int
bvs_view_name_set(struct bvs_view *v, const char *name)
{
    if (!bvs_view_is_valid(v))
	return 0;

    bu_vls_sprintf(&v->name, "%s", name ? name : "");
    return 1;
}

const char *
bvs_view_name_get(const struct bvs_view *v)
{
    return (bvs_view_is_valid(v) && bu_vls_strlen(&v->name)) ?
	bu_vls_cstr(&v->name) : NULL;
}

int
bvs_view_user_data_set(struct bvs_view *v, void *user_data)
{
    if (!bvs_view_is_valid(v))
	return 0;

    v->user_data = user_data;
    return 1;
}

void *
bvs_view_user_data_get(const struct bvs_view *v)
{
    return bvs_view_is_valid(v) ? v->user_data : NULL;
}

int
bvs_view_info_get(struct bvs_view_info *info, const struct bvs_view *v)
{
    if (!info || !bvs_view_is_valid(v) || v->width <= 0 || v->height <= 0 ||
	    !isfinite(v->size) || v->size <= SMALL_FASTF)
	return 0;

    info->width = v->width;
    info->height = v->height;
    info->size = v->size;
    info->lod.scale = v->lod_policy.scale;
    info->lod.curve_scale = v->lod_policy.curve_scale;
    info->lod.point_scale = v->lod_policy.point_scale;
    info->lod.bot_threshold = v->lod_policy.bot_threshold;
    bvs_view_info_sanitize(info);
    return 1;
}

int
bvs_view_dimensions_set(struct bvs_view *v, int width, int height)
{
    if (!bvs_view_is_valid(v))
	return 0;

    if (v->width == width && v->height == height)
	return 1;

    v->width = width;
    v->height = height;
    v->frame_revision++;
    return 1;
}

int
bvs_view_width_get(const struct bvs_view *v)
{
    return bvs_view_is_valid(v) ? v->width : 0;
}

int
bvs_view_height_get(const struct bvs_view *v)
{
    return bvs_view_is_valid(v) ? v->height : 0;
}

fastf_t
bvs_view_scale_get(const struct bvs_view *v)
{
    return bvs_view_is_valid(v) ? v->scale : 1.0;
}

fastf_t *
bvs_view_scale_storage_get(struct bvs_view *v)
{
    return bvs_view_is_valid(v) ? &v->scale : NULL;
}

fastf_t
bvs_view_initial_scale_get(const struct bvs_view *v)
{
    return bvs_view_is_valid(v) ? v->initial_scale : 1.0;
}

int
bvs_view_initial_scale_set(struct bvs_view *v, fastf_t scale)
{
    if (!bvs_view_is_valid(v))
	return 0;

    v->initial_scale = scale;
    v->frame_revision++;
    return 1;
}

fastf_t
bvs_view_absolute_scale_get(const struct bvs_view *v)
{
    return bvs_view_is_valid(v) ? v->absolute_scale : 0.0;
}

int
bvs_view_absolute_scale_set(struct bvs_view *v, fastf_t scale)
{
    if (!bvs_view_is_valid(v))
	return 0;

    v->absolute_scale = scale;
    v->frame_revision++;
    return 1;
}

fastf_t
bvs_view_size_get(const struct bvs_view *v)
{
    return bvs_view_is_valid(v) ? v->size : 0.0;
}

fastf_t
bvs_view_inverse_size_get(const struct bvs_view *v)
{
    return bvs_view_is_valid(v) ? v->inverse_size : 1.0;
}

fastf_t
bvs_view_radius_get(const struct bvs_view *v)
{
    return bvs_view_is_valid(v) ? v->radius : 1.0;
}

fastf_t
bvs_view_perspective_get(const struct bvs_view *v)
{
    return bvs_view_is_valid(v) ? v->perspective : 0.0;
}

int
bvs_view_perspective_set(struct bvs_view *v, fastf_t perspective)
{
    if (!bvs_view_is_valid(v))
	return 0;

    v->perspective = perspective;
    v->frame_revision++;
    return 1;
}

fastf_t
bvs_view_local2base_get(const struct bvs_view *v)
{
    return bvs_view_is_valid(v) ? v->local2base : 1.0;
}

fastf_t
bvs_view_base2local_get(const struct bvs_view *v)
{
    return bvs_view_is_valid(v) ? v->base2local : 1.0;
}

int
bvs_view_unit_conversion_set(struct bvs_view *v, fastf_t local2base, fastf_t base2local)
{
    if (!bvs_view_is_valid(v))
	return 0;

    v->local2base = local2base;
    v->base2local = base2local;
    v->frame_revision++;
    return 1;
}

char
bvs_view_coord_get(const struct bvs_view *v)
{
    return bvs_view_is_valid(v) ? v->coord_mode : 'v';
}

int
bvs_view_coord_set(struct bvs_view *v, char coord)
{
    if (!bvs_view_is_valid(v))
	return 0;

    v->coord_mode = coord;
    v->frame_revision++;
    return 1;
}

char
bvs_view_rotate_about_get(const struct bvs_view *v)
{
    return bvs_view_is_valid(v) ? v->rotate_about : 'v';
}

int
bvs_view_rotate_about_set(struct bvs_view *v, char rotate_about)
{
    if (!bvs_view_is_valid(v))
	return 0;

    v->rotate_about = rotate_about;
    v->frame_revision++;
    return 1;
}

int
bvs_refresh_request(struct bvs_view *v, uint32_t flags)
{
    if (!bvs_view_is_valid(v))
	return 0;

    if (v->refresh_enabled && !v->refresh_suppressed)
	v->refresh_dirty |= flags;
    return 1;
}

int
bvs_refresh_dirty_get(const struct bvs_view *v)
{
    return (bvs_view_is_valid(v) && v->refresh_dirty) ? 1 : 0;
}

uint32_t
bvs_refresh_consume(struct bvs_view *v)
{
    uint32_t dirty;

    if (!bvs_view_is_valid(v))
	return 0;

    dirty = v->refresh_dirty;
    v->refresh_dirty = 0;
    return dirty;
}

int
bvs_refresh_complete(struct bvs_view *v)
{
    if (!bvs_view_is_valid(v))
	return 0;

    v->refresh_dirty = 0;
    return 1;
}

int
bvs_refresh_enabled_get(const struct bvs_view *v)
{
    return bvs_view_is_valid(v) ? v->refresh_enabled : 0;
}

int
bvs_refresh_enabled_set(struct bvs_view *v, int enabled)
{
    if (!bvs_view_is_valid(v))
	return 0;

    v->refresh_enabled = enabled ? 1 : 0;
    return 1;
}

int
bvs_refresh_suppressed_get(const struct bvs_view *v)
{
    return (bvs_view_is_valid(v) && v->refresh_suppressed > 0) ? 1 : 0;
}

int
bvs_refresh_suppress_begin(struct bvs_view *v)
{
    if (!bvs_view_is_valid(v))
	return 0;

    v->refresh_suppressed++;
    return 1;
}

int
bvs_refresh_suppress_end(struct bvs_view *v)
{
    if (!bvs_view_is_valid(v))
	return 0;

    if (v->refresh_suppressed > 0)
	v->refresh_suppressed--;
    return 1;
}

int
bvs_refresh_drawn_count_get(const struct bvs_view *v)
{
    return bvs_view_is_valid(v) ? v->refresh_drawn_count : 0;
}

int
bvs_refresh_drawn_count_set(struct bvs_view *v, int count)
{
    if (!bvs_view_is_valid(v))
	return 0;

    v->refresh_drawn_count = count;
    return 1;
}

uint64_t
bvs_view_frame_revision_get(const struct bvs_view *v)
{
    return bvs_view_is_valid(v) ? v->frame_revision : 0;
}

uint64_t
bvs_view_frame_revision_bump(struct bvs_view *v)
{
    if (!bvs_view_is_valid(v))
	return 0;

    v->frame_revision++;
    return v->frame_revision;
}

unsigned long long
bvs_view_hash(const struct bvs_view *v)
{
    struct bu_data_hash_state *state;
    unsigned long long hv;

    if (!bvs_view_is_valid(v))
	return 0ULL;

    state = bu_data_hash_create();
    if (!state)
	return 0ULL;

    bu_data_hash_update(state, &v->width, sizeof(v->width));
    bu_data_hash_update(state, &v->height, sizeof(v->height));
    bu_data_hash_update(state, &v->scale, sizeof(v->scale));
    bu_data_hash_update(state, &v->size, sizeof(v->size));
    bu_data_hash_update(state, &v->perspective, sizeof(v->perspective));
    bu_data_hash_update(state, &v->aet, sizeof(v->aet));
    bu_data_hash_update(state, &v->rotation, sizeof(v->rotation));
    bu_data_hash_update(state, &v->center, sizeof(v->center));
    bu_data_hash_update(state, &v->model2view, sizeof(v->model2view));
    bu_data_hash_update(state, &v->lod_policy.policy, sizeof(v->lod_policy.policy));
    bu_data_hash_update(state, &v->lod_policy.forced_level, sizeof(v->lod_policy.forced_level));
    bu_data_hash_update(state, &v->lod_policy.mesh_enabled, sizeof(v->lod_policy.mesh_enabled));
    bu_data_hash_update(state, &v->lod_policy.csg_enabled, sizeof(v->lod_policy.csg_enabled));
    bu_data_hash_update(state, &v->lod_policy.zoom_refresh, sizeof(v->lod_policy.zoom_refresh));
    bu_data_hash_update(state, &v->lod_policy.bot_threshold, sizeof(v->lod_policy.bot_threshold));
    bu_data_hash_update(state, &v->lod_policy.scale, sizeof(v->lod_policy.scale));
    bu_data_hash_update(state, &v->lod_policy.curve_scale, sizeof(v->lod_policy.curve_scale));
    bu_data_hash_update(state, &v->lod_policy.point_scale, sizeof(v->lod_policy.point_scale));
    hv = bu_data_hash_val(state);
    bu_data_hash_destroy(state);
    return hv;
}

int
bvs_view_frametime_set(struct bvs_view *v, uint64_t frametime)
{
    if (!bvs_view_is_valid(v))
	return 0;

    v->frametime = frametime;
    return 1;
}

uint64_t
bvs_view_frametime_get(const struct bvs_view *v)
{
    return bvs_view_is_valid(v) ? v->frametime : 0;
}

int
bvs_view_zclip_get(const struct bvs_view *v)
{
    return bvs_view_is_valid(v) ? v->zclip : 0;
}

int
bvs_view_zclip_set(struct bvs_view *v, int zclip)
{
    const int enabled = zclip ? 1 : 0;

    if (!bvs_view_is_valid(v))
	return 0;

    if (v->zclip == enabled)
	return 1;

    v->zclip = enabled;
    v->frame_revision++;
    return 1;
}

int
bvs_framebuffer_mode_get(const struct bvs_view *v)
{
    return bvs_view_is_valid(v) ? v->framebuffer_mode : 0;
}

int
bvs_framebuffer_mode_set(struct bvs_view *v, int mode)
{
    if (!bvs_view_is_valid(v))
	return 0;

    if (v->framebuffer_mode == mode)
	return 1;

    v->framebuffer_mode = mode;
    v->frame_revision++;
    return 1;
}

int
bvs_view_cleared_get(const struct bvs_view *v)
{
    return bvs_view_is_valid(v) ? v->cleared : 0;
}

int
bvs_view_cleared_set(struct bvs_view *v, int cleared)
{
    const int is_cleared = cleared ? 1 : 0;

    if (!bvs_view_is_valid(v))
	return 0;

    if (v->cleared == is_cleared)
	return 1;

    v->cleared = is_cleared;
    v->frame_revision++;
    return 1;
}

void
bvs_faceplate_defaults(struct bvs_view *v)
{
    struct bvs_interactive_rect_state rect = BVS_INTERACTIVE_RECT_STATE_INIT;
    struct bvs_adc_state adc = BVS_ADC_STATE_INIT;
    struct bvs_grid_state grid = BVS_GRID_STATE_INIT;
    struct bvs_lighting_state lighting = BVS_LIGHTING_STATE_INIT;
    struct bvs_shading_state shading = BVS_SHADING_STATE_INIT;
    struct bvs_axes_state model_axes = BVS_AXES_STATE_INIT;
    struct bvs_axes_state view_axes = BVS_AXES_STATE_INIT;
    struct bvs_other_state center_dot = BVS_OTHER_STATE_INIT;
    struct bvs_other_state scale_overlay = BVS_OTHER_STATE_INIT;
    struct bvs_params_state params = BVS_PARAMS_STATE_INIT;

    if (!bvs_view_is_valid(v))
	return;

    VSET(rect.color, 255, 255, 255);

    grid.res_h = 1.0;
    grid.res_v = 1.0;
    grid.res_major_h = 5;
    grid.res_major_v = 5;
    VSET(grid.color, 255, 255, 255);

    VSET(adc.line_color, 255, 255, 0);
    VSET(adc.tick_color, 255, 255, 255);
    adc.line_width = 1;

    VSET(view_axes.axes_pos, 0.80, -0.80, 0.0);
    view_axes.axes_size = 0.2;
    view_axes.pos_only = 1;
    view_axes.label_flag = 1;
    view_axes.triple_color = 1;
    VSET(view_axes.axes_color, 255, 255, 255);
    VSET(view_axes.label_color, 255, 255, 0);

    model_axes.axes_size = 2.0;
    model_axes.label_flag = 1;
    model_axes.tick_enabled = 1;
    model_axes.tick_length = 4;
    model_axes.tick_major_length = 8;
    model_axes.tick_interval = 100.0;
    model_axes.ticks_per_major = 10;
    model_axes.tick_threshold = 8;
    VSET(model_axes.axes_color, 255, 255, 255);
    VSET(model_axes.label_color, 255, 255, 0);
    VSET(model_axes.tick_color, 255, 255, 0);
    VSET(model_axes.tick_major_color, 255, 0, 0);

    center_dot.gos_font_size = 20;
    VSET(center_dot.gos_line_color, 255, 255, 0);

    scale_overlay.gos_font_size = 20;
    VSET(scale_overlay.gos_line_color, 255, 255, 0);
    VSET(scale_overlay.gos_text_color, 255, 255, 0);

    /* FPS is part of the default faceplate, so the parameter group itself
     * must be visible as well as its individual FPS flag. */
    params.draw = 1;
    params.draw_size = 1;
    params.draw_center = 1;
    params.draw_az = 1;
    params.draw_el = 1;
    params.draw_tw = 1;
    params.draw_fps = 1;
    VSET(params.color, 255, 255, 0);
    params.font_size = 20;

    v->interactive_rect = rect;
    v->adc = adc;
    v->grid = grid;
    v->lighting = lighting;
    v->shading = shading;
    v->model_axes = model_axes;
    v->view_axes = view_axes;
    v->center_dot = center_dot;
    v->scale_overlay = scale_overlay;
    v->params = params;
    v->frame_revision++;
}

void
bvs_snap_defaults(struct bvs_view *v)
{
    struct bvs_snap_state snap = BVS_SNAP_STATE_INIT;

    if (!bvs_view_is_valid(v))
	return;

    v->snap = snap;
}

#define BVS_STATE_GET(_type, _init, _member) \
int \
bvs_ ## _member ## _state_get(struct _type *record, const struct bvs_view *v) \
{ \
    if (!record) \
	return 0; \
    if (!bvs_view_is_valid(v)) { \
	struct _type zero = _init; \
	*record = zero; \
	return 0; \
    } \
    *record = v->_member; \
    return 1; \
}

#define BVS_STATE_SET(_type, _member) \
int \
bvs_ ## _member ## _state_set(struct bvs_view *v, const struct _type *record) \
{ \
    if (!bvs_view_is_valid(v) || !record) \
	return 0; \
    v->_member = *record; \
    v->frame_revision++; \
    return 1; \
}

BVS_STATE_GET(bvs_adc_state, BVS_ADC_STATE_INIT, adc)
BVS_STATE_SET(bvs_adc_state, adc)

void
bvs_adc_model_to_view(struct bvs_adc_state *adcs, mat_t model2view, fastf_t amax)
{
    if (!adcs || !model2view)
	return;

    MAT4X3PNT(adcs->pos_view, model2view, adcs->pos_model);
    adcs->dv_x = adcs->pos_view[X] * amax;
    adcs->dv_y = adcs->pos_view[Y] * amax;
}

void
bvs_adc_grid_to_view(struct bvs_adc_state *adcs, mat_t model2view, fastf_t amax)
{
    point_t model_pt = VINIT_ZERO;
    point_t view_pt;

    if (!adcs || !model2view)
	return;

    MAT4X3PNT(view_pt, model2view, model_pt);
    VADD2(adcs->pos_view, view_pt, adcs->pos_grid);
    adcs->dv_x = adcs->pos_view[X] * amax;
    adcs->dv_y = adcs->pos_view[Y] * amax;
}

void
bvs_adc_view_to_grid(struct bvs_adc_state *adcs, mat_t model2view)
{
    point_t model_pt = VINIT_ZERO;
    point_t view_pt;

    if (!adcs || !model2view)
	return;

    MAT4X3PNT(view_pt, model2view, model_pt);
    VSUB2(adcs->pos_grid, adcs->pos_view, view_pt);
}

void
bvs_adc_reset(struct bvs_adc_state *adcs, mat_t view2model, mat_t model2view)
{
    if (!adcs || !view2model || !model2view)
	return;

    adcs->dv_x = adcs->dv_y = 0;
    adcs->dv_a1 = adcs->dv_a2 = 0;
    adcs->dv_dist = 0;

    VSETALL(adcs->pos_view, 0.0);
    MAT4X3PNT(adcs->pos_model, view2model, adcs->pos_view);
    adcs->dst = (adcs->dv_dist * BVS_INV_VIEW + 1.0) * M_SQRT1_2;
    adcs->a1 = adcs->a2 = 45.0;
    bvs_adc_view_to_grid(adcs, model2view);

    VSETALL(adcs->anchor_pt_a1, 0.0);
    VSETALL(adcs->anchor_pt_a2, 0.0);
    VSETALL(adcs->anchor_pt_dst, 0.0);

    adcs->anchor_pos = 0;
    adcs->anchor_a1 = 0;
    adcs->anchor_a2 = 0;
    adcs->anchor_dst = 0;
}

BVS_STATE_GET(bvs_grid_state, BVS_GRID_STATE_INIT, grid)
BVS_STATE_SET(bvs_grid_state, grid)
BVS_STATE_GET(bvs_lighting_state, BVS_LIGHTING_STATE_INIT, lighting)
BVS_STATE_SET(bvs_lighting_state, lighting)
BVS_STATE_GET(bvs_shading_state, BVS_SHADING_STATE_INIT, shading)
BVS_STATE_SET(bvs_shading_state, shading)
BVS_STATE_GET(bvs_params_state, BVS_PARAMS_STATE_INIT, params)
BVS_STATE_SET(bvs_params_state, params)
BVS_STATE_GET(bvs_background_state, BVS_BACKGROUND_STATE_INIT, background)
BVS_STATE_SET(bvs_background_state, background)

#undef BVS_STATE_GET
#undef BVS_STATE_SET

int
bvs_interactive_rect_state_get(struct bvs_interactive_rect_state *record, const struct bvs_view *v)
{
    if (!record)
	return 0;
    if (!bvs_view_is_valid(v)) {
	struct bvs_interactive_rect_state zero = BVS_INTERACTIVE_RECT_STATE_INIT;
	*record = zero;
	return 0;
    }
    *record = v->interactive_rect;
    return 1;
}

int
bvs_interactive_rect_state_set(struct bvs_view *v, const struct bvs_interactive_rect_state *record)
{
    if (!bvs_view_is_valid(v) || !record)
	return 0;
    v->interactive_rect = *record;
    v->frame_revision++;
    return 1;
}

int
bvs_model_axes_state_get(struct bvs_axes_state *record, const struct bvs_view *v)
{
    if (!record)
	return 0;
    if (!bvs_view_is_valid(v)) {
	struct bvs_axes_state zero = BVS_AXES_STATE_INIT;
	*record = zero;
	return 0;
    }
    *record = v->model_axes;
    return 1;
}

int
bvs_model_axes_state_set(struct bvs_view *v, const struct bvs_axes_state *record)
{
    if (!bvs_view_is_valid(v) || !record)
	return 0;
    v->model_axes = *record;
    v->frame_revision++;
    return 1;
}

int
bvs_view_axes_state_get(struct bvs_axes_state *record, const struct bvs_view *v)
{
    if (!record)
	return 0;
    if (!bvs_view_is_valid(v)) {
	struct bvs_axes_state zero = BVS_AXES_STATE_INIT;
	*record = zero;
	return 0;
    }
    *record = v->view_axes;
    return 1;
}

int
bvs_view_axes_state_set(struct bvs_view *v, const struct bvs_axes_state *record)
{
    if (!bvs_view_is_valid(v) || !record)
	return 0;
    v->view_axes = *record;
    v->frame_revision++;
    return 1;
}

int
bvs_center_dot_state_get(struct bvs_other_state *record, const struct bvs_view *v)
{
    if (!record)
	return 0;
    if (!bvs_view_is_valid(v)) {
	struct bvs_other_state zero = BVS_OTHER_STATE_INIT;
	*record = zero;
	return 0;
    }
    *record = v->center_dot;
    return 1;
}

int
bvs_center_dot_state_set(struct bvs_view *v, const struct bvs_other_state *record)
{
    if (!bvs_view_is_valid(v) || !record)
	return 0;
    v->center_dot = *record;
    v->frame_revision++;
    return 1;
}

int
bvs_scale_overlay_state_get(struct bvs_other_state *record, const struct bvs_view *v)
{
    if (!record)
	return 0;
    if (!bvs_view_is_valid(v)) {
	struct bvs_other_state zero = BVS_OTHER_STATE_INIT;
	*record = zero;
	return 0;
    }
    *record = v->scale_overlay;
    return 1;
}

int
bvs_scale_overlay_state_set(struct bvs_view *v, const struct bvs_other_state *record)
{
    if (!bvs_view_is_valid(v) || !record)
	return 0;
    v->scale_overlay = *record;
    v->frame_revision++;
    return 1;
}

int
bvs_snap_state_get(struct bvs_snap_state *record, const struct bvs_view *v)
{
    if (!record)
	return 0;
    if (!bvs_view_is_valid(v)) {
	struct bvs_snap_state zero = BVS_SNAP_STATE_INIT;
	*record = zero;
	return 0;
    }
    *record = v->snap;
    return 1;
}

int
bvs_snap_state_set(struct bvs_view *v, const struct bvs_snap_state *record)
{
    if (!bvs_view_is_valid(v) || !record)
	return 0;

    v->snap = *record;
    v->snap.lines = v->snap.lines ? 1 : 0;
    if (v->snap.tolerance_factor <= 0.0)
	v->snap.tolerance_factor = 1.0;
    return 1;
}

int
bvs_snap_lines_get(const struct bvs_view *v)
{
    return bvs_view_is_valid(v) ? v->snap.lines : 0;
}

int
bvs_snap_lines_set(struct bvs_view *v, int enabled)
{
    if (!bvs_view_is_valid(v))
	return 0;

    v->snap.lines = enabled ? 1 : 0;
    return 1;
}

int
bvs_snap_source_flags_get(const struct bvs_view *v)
{
    return bvs_view_is_valid(v) ? v->snap.source_flags : 0;
}

int
bvs_snap_source_flags_set(struct bvs_view *v, int flags)
{
    if (!bvs_view_is_valid(v))
	return 0;

    v->snap.source_flags = flags;
    return 1;
}

unsigned long long
bvs_snap_kind_mask_get(const struct bvs_view *v)
{
    return bvs_view_is_valid(v) ? v->snap.kind_mask : 0ULL;
}

int
bvs_snap_kind_mask_set(struct bvs_view *v, unsigned long long mask)
{
    if (!bvs_view_is_valid(v))
	return 0;

    v->snap.kind_mask = mask;
    return 1;
}

double
bvs_snap_tolerance_factor_get(const struct bvs_view *v)
{
    return bvs_view_is_valid(v) ? v->snap.tolerance_factor : 1.0;
}

int
bvs_snap_tolerance_factor_set(struct bvs_view *v, double factor)
{
    if (!bvs_view_is_valid(v))
	return 0;

    v->snap.tolerance_factor = (factor > 0.0) ? factor : 1.0;
    return 1;
}

int
bvs_view_update(struct bvs_view *v)
{
    vect_t work;
    vect_t work1;
    vect_t temp;
    vect_t temp1;

    if (!bvs_view_is_valid(v))
	return 0;

    bn_mat_mul(v->model2view, v->rotation, v->center);
    v->model2view[15] = v->scale;
    bn_mat_inv(v->view2model, v->model2view);

    VSET(work, 0.0, 0.0, 1.0);
    MAT4X3VEC(temp, v->view2model, work);
    VSET(work1, 1.0, 0.0, 0.0);
    MAT4X3VEC(temp1, v->view2model, work1);
    bn_aet_vec(&v->aet[X], &v->aet[Y], &v->aet[Z], temp, temp1,
	    (fastf_t)0.005);

    if ((NEAR_EQUAL(v->aet[Y], 90.0, (fastf_t)0.005) ||
		NEAR_EQUAL(v->aet[Y], -90.0, (fastf_t)0.005)) &&
	    v->aet[X] < 0.0 && !NEAR_ZERO(v->aet[X], (fastf_t)0.005))
	v->aet[X] += 360.0;
    else if (NEAR_ZERO(v->aet[X], (fastf_t)0.005))
	v->aet[X] = 0.0;

    bn_mat_mul(v->pmodel2view, v->pmat, v->model2view);
    v->frame_revision++;
    return 1;
}

int
bvs_view_model2view_get(mat_t model2view, const struct bvs_view *v)
{
    if (!model2view)
	return 0;
    if (!bvs_view_is_valid(v)) {
	MAT_IDN(model2view);
	return 0;
    }
    MAT_COPY(model2view, v->model2view);
    return 1;
}

int
bvs_view_model2view_set(struct bvs_view *v, const mat_t model2view)
{
    if (!bvs_view_is_valid(v) || !model2view)
	return 0;

    MAT_COPY(v->model2view, model2view);
    v->frame_revision++;
    return 1;
}

int
bvs_view_view2model_get(mat_t view2model, const struct bvs_view *v)
{
    if (!view2model)
	return 0;
    if (!bvs_view_is_valid(v)) {
	MAT_IDN(view2model);
	return 0;
    }
    MAT_COPY(view2model, v->view2model);
    return 1;
}

int
bvs_view_view2model_set(struct bvs_view *v, const mat_t view2model)
{
    if (!bvs_view_is_valid(v) || !view2model)
	return 0;

    MAT_COPY(v->view2model, view2model);
    v->frame_revision++;
    return 1;
}

int
bvs_view_pmodel2view_get(mat_t pmodel2view, const struct bvs_view *v)
{
    if (!pmodel2view)
	return 0;
    if (!bvs_view_is_valid(v)) {
	MAT_IDN(pmodel2view);
	return 0;
    }
    MAT_COPY(pmodel2view, v->pmodel2view);
    return 1;
}

int
bvs_view_pmodel2view_set(struct bvs_view *v, const mat_t pmodel2view)
{
    if (!bvs_view_is_valid(v) || !pmodel2view)
	return 0;

    MAT_COPY(v->pmodel2view, pmodel2view);
    v->frame_revision++;
    return 1;
}

int
bvs_view_pmat_get(mat_t pmat, const struct bvs_view *v)
{
    if (!pmat)
	return 0;
    if (!bvs_view_is_valid(v)) {
	MAT_IDN(pmat);
	return 0;
    }
    MAT_COPY(pmat, v->pmat);
    return 1;
}

int
bvs_view_pmat_set(struct bvs_view *v, const mat_t pmat)
{
    if (!bvs_view_is_valid(v) || !pmat)
	return 0;

    MAT_COPY(v->pmat, pmat);
    bn_mat_mul(v->pmodel2view, v->pmat, v->model2view);
    v->frame_revision++;
    return 1;
}

int
bvs_view_rotation_get(mat_t rotation, const struct bvs_view *v)
{
    if (!rotation)
	return 0;
    if (!bvs_view_is_valid(v)) {
	MAT_IDN(rotation);
	return 0;
    }
    MAT_COPY(rotation, v->rotation);
    return 1;
}

int
bvs_view_rotation_set(struct bvs_view *v, const mat_t rotation)
{
    if (!bvs_view_is_valid(v) || !rotation)
	return 0;

    MAT_COPY(v->rotation, rotation);
    return bvs_view_update(v);
}

int
bvs_view_orientation_quat_get(quat_t orientation, const struct bvs_view *v)
{
    if (!orientation)
	return 0;
    if (!bvs_view_is_valid(v)) {
	mat_t identity;
	MAT_IDN(identity);
	quat_mat2quat(orientation, identity);
	return 0;
    }

    quat_mat2quat(orientation, v->rotation);
    return 1;
}

int
bvs_view_center_mat_get(mat_t center, const struct bvs_view *v)
{
    if (!center)
	return 0;
    if (!bvs_view_is_valid(v)) {
	MAT_IDN(center);
	return 0;
    }
    MAT_COPY(center, v->center);
    return 1;
}

int
bvs_view_center_mat_set(struct bvs_view *v, const mat_t center)
{
    if (!bvs_view_is_valid(v) || !center)
	return 0;

    MAT_COPY(v->center, center);
    v->frame_revision++;
    return 1;
}

int
bvs_view_center_get(point_t center, const struct bvs_view *v)
{
    if (!center)
	return 0;
    if (!bvs_view_is_valid(v)) {
	VSETALL(center, 0.0);
	return 0;
    }
    MAT_DELTAS_GET_NEG(center, v->center);
    return 1;
}

int
bvs_view_center_set(struct bvs_view *v, const point_t center)
{
    if (!bvs_view_is_valid(v) || !center)
	return 0;

    MAT_DELTAS_VEC_NEG(v->center, center);
    return bvs_view_update(v);
}

int
bvs_view_scale_set(struct bvs_view *v, fastf_t scale)
{
    if (!bvs_view_is_valid(v))
	return 0;

    v->scale = (scale < BVS_MIN_SCALE) ? BVS_MIN_SCALE : scale;
    v->size = 2.0 * v->scale;
    v->inverse_size = (v->size > 0.0) ? 1.0 / v->size : 0.0;
    return bvs_view_update(v);
}

int
bvs_view_scale_state_set(struct bvs_view *v,
		   fastf_t scale,
		   fastf_t initial_scale,
		   fastf_t absolute_scale,
		   fastf_t size,
		   fastf_t inverse_size)
{
    if (!bvs_view_is_valid(v))
	return 0;

    v->scale = scale;
    v->initial_scale = initial_scale;
    v->absolute_scale = absolute_scale;
    v->size = size;
    v->inverse_size = inverse_size;
    v->frame_revision++;
    return 1;
}

int
bvs_view_size_set(struct bvs_view *v, fastf_t size)
{
    if (!bvs_view_is_valid(v))
	return 0;

    v->size = (size < BVS_MIN_SIZE) ? BVS_MIN_SIZE : size;
    v->scale = 0.5 * v->size;
    if (v->scale < BVS_MIN_SCALE)
	v->scale = BVS_MIN_SCALE;
    v->inverse_size = (v->size > 0.0) ? 1.0 / v->size : 0.0;
    return bvs_view_update(v);
}

int
bvs_view_aet_get(vect_t aet, const struct bvs_view *v)
{
    if (!aet)
	return 0;
    if (!bvs_view_is_valid(v)) {
	VSETALL(aet, 0.0);
	return 0;
    }
    VMOVE(aet, v->aet);
    return 1;
}

int
bvs_view_aet_set(struct bvs_view *v, const vect_t aet)
{
    if (!bvs_view_is_valid(v) || !aet)
	return 0;

    VMOVE(v->aet, aet);
    bvs_view_mat_aet(v);
    return bvs_view_update(v);
}

int
bvs_view_aet_state_set(struct bvs_view *v, const vect_t aet)
{
    if (!bvs_view_is_valid(v) || !aet)
	return 0;

    VMOVE(v->aet, aet);
    v->frame_revision++;
    return 1;
}

int
bvs_view_eye_pos_get(point_t eye_pos, const struct bvs_view *v)
{
    if (!eye_pos)
	return 0;
    if (!bvs_view_is_valid(v)) {
	VSET(eye_pos, 0.0, 0.0, 1.0);
	return 0;
    }
    VMOVE(eye_pos, v->eye_pos);
    return 1;
}

int
bvs_view_eye_pos_set(struct bvs_view *v, const point_t eye_pos)
{
    if (!bvs_view_is_valid(v) || !eye_pos)
	return 0;

    VMOVE(v->eye_pos, eye_pos);
    v->frame_revision++;
    return 1;
}

int
bvs_view_keypoint_get(point_t keypoint, const struct bvs_view *v)
{
    if (!keypoint)
	return 0;
    if (!bvs_view_is_valid(v)) {
	VSETALL(keypoint, 0.0);
	return 0;
    }
    VMOVE(keypoint, v->keypoint);
    return 1;
}

int
bvs_view_keypoint_set(struct bvs_view *v, const point_t keypoint)
{
    if (!bvs_view_is_valid(v) || !keypoint)
	return 0;

    VMOVE(v->keypoint, keypoint);
    v->frame_revision++;
    return 1;
}

int
bvs_view_current_point_get(point_t current_point, const struct bvs_view *v)
{
    if (!current_point)
	return 0;
    if (!bvs_view_is_valid(v)) {
	VSETALL(current_point, 0.0);
	return 0;
    }

    VMOVE(current_point, v->current_point);
    return 1;
}

int
bvs_view_current_point_set(struct bvs_view *v, const point_t current_point)
{
    if (!bvs_view_is_valid(v) || !current_point)
	return 0;

    VMOVE(v->current_point, current_point);
    v->frame_revision++;
    return 1;
}

int
bvs_view_autoview_bounds(struct bvs_view *v, fastf_t scale, const point_t min, const point_t max)
{
    vect_t center = VINIT_ZERO;
    vect_t radial;
    vect_t sqrt_small;
    fastf_t aspect;

    if (!bvs_view_is_valid(v) || !min || !max)
	return 0;

    if (scale < SQRT_SMALL_FASTF)
	scale = 2.0;

    VSETALL(sqrt_small, SQRT_SMALL_FASTF);
    VADD2SCALE(center, max, min, 0.5);
    VSUB2(radial, max, center);
    VMAX(radial, sqrt_small);
    if (VNEAR_ZERO(radial, SQRT_SMALL_FASTF))
	VSETALL(radial, 1.0);

    MAT_IDN(v->center);
    MAT_DELTAS_VEC_NEG(v->center, center);

    /* Autoview is expected to remain valid when the user rotates the view.
     * Fitting only the largest axis of an AABB is not rotation invariant: a
     * later oblique view can project the box diagonal outside the viewport.
     * Historical display-list bounds usually hid this defect by supplying
     * per-object bounding spheres.  Retained scenes correctly publish tight
     * bounds, so establish the sphere contract here where all callers receive
     * it.  Account for the view convention in which size is the horizontal
     * span and the vertical span is size/aspect. */
    v->scale = MAGNITUDE(radial);
    aspect = (v->width > 0 && v->height > 0) ?
	(fastf_t)v->width / (fastf_t)v->height : 1.0;
    if (aspect > 1.0)
	v->scale *= aspect;
    v->size = scale * v->scale;
    v->inverse_size = (v->size > 0.0) ? 1.0 / v->size : 0.0;
    return bvs_view_update(v);
}

int
bvs_view_screen_to_view(fastf_t *vx, fastf_t *vy, const struct bvs_view *v, fastf_t sx, fastf_t sy)
{
    fastf_t aspect;

    if (vx)
	*vx = 0.0;
    if (vy)
	*vy = 0.0;
    if (!vx || !vy || !bvs_view_is_valid(v) || !v->width || !v->height)
	return 0;

    *vx = sx / (fastf_t)v->width * 2.0 - 1.0;
    aspect = (fastf_t)v->width / (fastf_t)v->height;
    *vy = (sy / (fastf_t)v->height * -2.0 + 1.0) / aspect;
    return 1;
}

int
bvs_snap_grid_2d(const struct bvs_view *v, fastf_t *vx, fastf_t *vy)
{
    point_t anchor_view = VINIT_ZERO;
    fastf_t sf = 0.0;
    fastf_t step_h = 0.0;
    fastf_t step_v = 0.0;
    fastf_t qx = 0.0;
    fastf_t qy = 0.0;
    fastf_t ax = 0.0;
    fastf_t ay = 0.0;

    if (!bvs_view_is_valid(v) || !vx || !vy)
	return 0;
    if (ZERO(v->grid.res_h) || ZERO(v->grid.res_v))
	return 0;

    sf = v->scale * v->base2local;
    if (ZERO(sf))
	return 0;

    step_h = v->grid.res_h * v->base2local;
    step_v = v->grid.res_v * v->base2local;
    if (ZERO(step_h) || ZERO(step_v))
	return 0;

    MAT4X3PNT(anchor_view, v->model2view, v->grid.anchor);

    qx = (*vx) * sf;
    qy = (*vy) * sf;
    ax = anchor_view[X] * sf;
    ay = anchor_view[Y] * sf;

    *vx = (ax + round((qx - ax) / step_h) * step_h) / sf;
    *vy = (ay + round((qy - ay) / step_v) * step_v) / sf;
    return 1;
}

int
bvs_view_screen_to_model(point_t model_point, const struct bvs_view *v, fastf_t sx, fastf_t sy)
{
    fastf_t vx = 0.0;
    fastf_t vy = 0.0;
    point_t vpt = VINIT_ZERO;

    if (model_point)
	VSETALL(model_point, 0.0);
    if (!model_point || !bvs_view_screen_to_view(&vx, &vy, v, sx, sy))
	return 0;

    VSET(vpt, vx, vy, 0.0);
    MAT4X3PNT(model_point, v->view2model, vpt);
    return 1;
}

int
bvs_view_plane_get(plane_t *plane, const struct bvs_view *v)
{
    point_t center;
    vect_t normal;

    if (!plane || !bvs_view_is_valid(v))
	return -1;

    MAT_DELTAS_GET_NEG(center, v->center);
    VMOVEN(normal, v->rotation + 8, 3);
    VUNITIZE(normal);
    VSCALE(normal, normal, -1.0);
    return bg_plane_pt_nrml(plane, center, normal);
}

int
bvs_view_previous_mouse_get(fastf_t *x, fastf_t *y, const struct bvs_view *v)
{
    if (x)
	*x = 0.0;
    if (y)
	*y = 0.0;
    if (!x || !y || !bvs_view_is_valid(v))
	return 0;

    *x = v->previous_mouse_x;
    *y = v->previous_mouse_y;
    return 1;
}

int
bvs_view_previous_mouse_set(struct bvs_view *v, fastf_t x, fastf_t y)
{
    if (!bvs_view_is_valid(v))
	return 0;

    v->previous_mouse_x = x;
    v->previous_mouse_y = y;
    return 1;
}

int
bvs_mouse_delta_settings_get(struct bvs_mouse_delta_settings *settings,
	const struct bvs_view *v)
{
    struct bvs_mouse_delta_settings zero = BVS_MOUSE_DELTA_SETTINGS_INIT;

    if (!settings)
	return 0;

    *settings = zero;
    if (!bvs_view_is_valid(v))
	return 0;

    settings->min_delta = v->min_mouse_delta;
    settings->max_delta = v->max_mouse_delta;
    settings->rotate_scale = v->rotate_scale;
    settings->scale_scale = v->scale_scale;
    return 1;
}

int
bvs_mouse_delta_settings_set(struct bvs_view *v,
	const struct bvs_mouse_delta_settings *settings)
{
    if (!bvs_view_is_valid(v) || !settings ||
	!isfinite(settings->min_delta) || !isfinite(settings->max_delta) ||
	!isfinite(settings->rotate_scale) || !isfinite(settings->scale_scale) ||
	settings->min_delta > 0.0 || settings->max_delta < 0.0 ||
	settings->min_delta > settings->max_delta ||
	settings->rotate_scale <= 0.0 || settings->scale_scale <= 0.0)
	return 0;

    v->min_mouse_delta = settings->min_delta;
    v->max_mouse_delta = settings->max_delta;
    v->rotate_scale = settings->rotate_scale;
    v->scale_scale = settings->scale_scale;
    return 1;
}

int
bvs_mouse_delta_clamp(fastf_t *dx, fastf_t *dy, const struct bvs_view *v)
{
    struct bvs_mouse_delta_settings settings = BVS_MOUSE_DELTA_SETTINGS_INIT;

    if (!dx || !dy || !bvs_mouse_delta_settings_get(&settings, v))
	return 0;

    if (*dx < settings.min_delta)
	*dx = settings.min_delta;
    else if (*dx > settings.max_delta)
	*dx = settings.max_delta;
    if (*dy < settings.min_delta)
	*dy = settings.min_delta;
    else if (*dy > settings.max_delta)
	*dy = settings.max_delta;
    return 1;
}

static int
bvs_view_adjust_rotation(struct bvs_view *v, fastf_t dx, fastf_t dy,
	const point_t keypoint, fastf_t rotate_scale)
{
    point_t rot_pt;
    point_t new_origin;
    mat_t viewchg;
    mat_t viewchginv;
    point_t new_cent_view;
    point_t new_cent_model;
    mat_t newrot;

    if (!keypoint)
	return 0;
    bn_mat_angles(newrot, dy * rotate_scale, dx * rotate_scale, 0.0);
    MAT4X3PNT(rot_pt, v->model2view, keypoint);
    bn_mat_xform_about_pnt(viewchg, newrot, rot_pt);
    bn_mat_inv(viewchginv, viewchg);
    VSET(new_origin, 0.0, 0.0, 0.0);
    MAT4X3PNT(new_cent_view, viewchginv, new_origin);
    MAT4X3PNT(new_cent_model, v->view2model, new_cent_view);
    MAT_DELTAS_VEC_NEG(v->center, new_cent_model);
    bn_mat_mul2(newrot, v->rotation);
    return bvs_view_update(v);
}

static int
bvs_view_adjust_translation(struct bvs_view *v, fastf_t dx, fastf_t dy)
{
    fastf_t aspect;
    fastf_t fx;
    fastf_t fy;
    vect_t tt;
    point_t delta;
    point_t work;
    point_t vc;
    point_t nvc;

    if (!v->width || !v->height)
	return 0;
    aspect = (fastf_t)v->width / (fastf_t)v->height;
    fx = dx / (fastf_t)v->width * 2.0;
    fy = -dy / (fastf_t)v->height / aspect * 2.0;
    VSET(tt, fx, fy, 0.0);
    MAT4X3PNT(work, v->view2model, tt);
    MAT_DELTAS_GET_NEG(vc, v->center);
    VSUB2(delta, work, vc);
    VSUB2(nvc, vc, delta);
    MAT_DELTAS_VEC_NEG(v->center, nvc);
    return bvs_view_update(v);
}

static int
bvs_view_adjust_scale_factor(struct bvs_view *v, double factor)
{
    if (NEAR_ZERO(factor, SQRT_SMALL_FASTF))
	return 0;
    v->scale /= factor;
    if (v->scale < BVS_MIN_SCALE)
	v->scale = BVS_MIN_SCALE;
    v->size = 2.0 * v->scale;
    v->inverse_size = (v->size > 0.0) ? 1.0 / v->size : 0.0;
    return bvs_view_update(v);
}

int
bvs_mouse_delta_adjust(struct bvs_view *v, int dx, int dy, const point_t keypoint,
	unsigned long long flags)
{
    struct bvs_mouse_delta_settings settings = BVS_MOUSE_DELTA_SETTINGS_INIT;
    fastf_t mouse_dx = (fastf_t)dx;
    fastf_t mouse_dy = (fastf_t)dy;

    if (!bvs_view_is_valid(v) || flags == BVS_ADJUST_IDLE ||
	!(flags & (BVS_ADJUST_ROT | BVS_ADJUST_TRANS | BVS_ADJUST_SCALE)) ||
	!bvs_mouse_delta_settings_get(&settings, v) ||
	!bvs_mouse_delta_clamp(&mouse_dx, &mouse_dy, v))
	return 0;

    if (flags & BVS_ADJUST_ROT)
	return bvs_view_adjust_rotation(v, mouse_dx, mouse_dy, keypoint,
	    settings.rotate_scale);
    if (flags & BVS_ADJUST_TRANS)
	return bvs_view_adjust_translation(v, mouse_dx, mouse_dy);

    const fastf_t delta = fabs(mouse_dx) > fabs(mouse_dy) ? mouse_dx :
	-mouse_dy;
    if (!v->height || NEAR_ZERO(delta, SQRT_SMALL_FASTF))
	return 0;
    const double factor = 1.0 + (double)delta *
	(double)settings.scale_scale / (double)v->height;
    if (!isfinite(factor) || factor <= SQRT_SMALL_FASTF)
	return 0;
    return bvs_view_adjust_scale_factor(v, factor);
}

int
bvs_mouse_state_set(struct bvs_view *v, int x, int y)
{
    if (!bvs_view_is_valid(v))
	return 0;

    v->previous_mouse_x = (fastf_t)v->mouse_x;
    v->previous_mouse_y = (fastf_t)v->mouse_y;
    v->mouse_x = x;
    v->mouse_y = y;
    return bvs_view_screen_to_model(v->current_point, v, (fastf_t)x, (fastf_t)y);
}

int
bvs_view_adjust(struct bvs_view *v, int dx, int dy, const point_t keypoint, int UNUSED(mode), unsigned long long flags)
{
    if (!bvs_view_is_valid(v) || flags == BVS_ADJUST_IDLE)
	return 0;

    if (flags & BVS_ADJUST_ROT)
	return bvs_view_adjust_rotation(v, (fastf_t)dx, (fastf_t)dy, keypoint, 0.25);

    if (flags & BVS_ADJUST_TRANS)
	return bvs_view_adjust_translation(v, (fastf_t)dx, (fastf_t)dy);

    if (flags & BVS_ADJUST_SCALE) {
	if (!dx || !dy)
	    return 0;
	return bvs_view_adjust_scale_factor(v, (double)dy / (double)dx);
    }

    if (flags & BVS_ADJUST_CENTER) {
	point_t center;
	if (!bvs_view_screen_to_model(center, v, (fastf_t)dx, (fastf_t)dy))
	    return 0;
	MAT_DELTAS_VEC_NEG(v->center, center);
	return bvs_view_update(v);
    }

    return 0;
}

int
bvs_knobs_reset(struct bvs_knobs *knobs, int category)
{
    if (!knobs)
	return 0;

    if (!category || category == BVS_KNOBS_RATE) {
	knobs->rot_model_active = 0;
	VSETALL(knobs->rot_model, 0.0);
	knobs->rot_object_active = 0;
	VSETALL(knobs->rot_object, 0.0);
	knobs->rot_view_active = 0;
	VSETALL(knobs->rot_view, 0.0);
	knobs->trans_model_active = 0;
	VSETALL(knobs->trans_model, 0.0);
	knobs->trans_view_active = 0;
	VSETALL(knobs->trans_view, 0.0);
	knobs->scale_rate_active = 0;
	knobs->scale_rate = 0.0;
    }

    if (!category || category == BVS_KNOBS_ABS) {
	VSETALL(knobs->abs_rot_model, 0.0);
	VSETALL(knobs->abs_rot_model_last, 0.0);
	VSETALL(knobs->abs_rot_object, 0.0);
	VSETALL(knobs->abs_rot_object_last, 0.0);
	VSETALL(knobs->abs_rot_view, 0.0);
	VSETALL(knobs->abs_rot_view_last, 0.0);
	VSETALL(knobs->abs_trans_model, 0.0);
	VSETALL(knobs->abs_trans_model_last, 0.0);
	VSETALL(knobs->abs_trans_view, 0.0);
	VSETALL(knobs->abs_trans_view_last, 0.0);
	knobs->abs_scale = 0.0;
    }

    return 1;
}

unsigned long long
bvs_knobs_hash(const struct bvs_knobs *knobs, struct bu_data_hash_state *state)
{
    int own_state = 0;
    unsigned long long hv;

    if (!knobs)
	return 0ULL;

    if (!state) {
	state = bu_data_hash_create();
	if (!state)
	    return 0ULL;
	own_state = 1;
    }

    bu_data_hash_update(state, &knobs->rot_model, sizeof(knobs->rot_model));
    bu_data_hash_update(state, &knobs->rot_model_active, sizeof(knobs->rot_model_active));
    bu_data_hash_update(state, &knobs->rot_model_origin, sizeof(knobs->rot_model_origin));
    bu_data_hash_update(state, &knobs->rot_object, sizeof(knobs->rot_object));
    bu_data_hash_update(state, &knobs->rot_object_active, sizeof(knobs->rot_object_active));
    bu_data_hash_update(state, &knobs->rot_object_origin, sizeof(knobs->rot_object_origin));
    bu_data_hash_update(state, &knobs->rot_view, sizeof(knobs->rot_view));
    bu_data_hash_update(state, &knobs->rot_view_active, sizeof(knobs->rot_view_active));
    bu_data_hash_update(state, &knobs->rot_view_origin, sizeof(knobs->rot_view_origin));
    bu_data_hash_update(state, &knobs->scale_rate, sizeof(knobs->scale_rate));
    bu_data_hash_update(state, &knobs->scale_rate_active, sizeof(knobs->scale_rate_active));
    bu_data_hash_update(state, &knobs->trans_model, sizeof(knobs->trans_model));
    bu_data_hash_update(state, &knobs->trans_model_active, sizeof(knobs->trans_model_active));
    bu_data_hash_update(state, &knobs->trans_view, sizeof(knobs->trans_view));
    bu_data_hash_update(state, &knobs->trans_view_active, sizeof(knobs->trans_view_active));
    bu_data_hash_update(state, &knobs->abs_rot_model, sizeof(knobs->abs_rot_model));
    bu_data_hash_update(state, &knobs->abs_rot_model_last, sizeof(knobs->abs_rot_model_last));
    bu_data_hash_update(state, &knobs->abs_rot_object, sizeof(knobs->abs_rot_object));
    bu_data_hash_update(state, &knobs->abs_rot_object_last, sizeof(knobs->abs_rot_object_last));
    bu_data_hash_update(state, &knobs->abs_rot_view, sizeof(knobs->abs_rot_view));
    bu_data_hash_update(state, &knobs->abs_rot_view_last, sizeof(knobs->abs_rot_view_last));
    bu_data_hash_update(state, &knobs->abs_scale, sizeof(knobs->abs_scale));
    bu_data_hash_update(state, &knobs->abs_trans_model, sizeof(knobs->abs_trans_model));
    bu_data_hash_update(state, &knobs->abs_trans_model_last, sizeof(knobs->abs_trans_model_last));
    bu_data_hash_update(state, &knobs->abs_trans_view, sizeof(knobs->abs_trans_view));
    bu_data_hash_update(state, &knobs->abs_trans_view_last, sizeof(knobs->abs_trans_view_last));

    if (!own_state)
	return 0ULL;

    hv = bu_data_hash_val(state);
    bu_data_hash_destroy(state);
    return hv;
}

/* Absolute translations measure the model origin relative to the view
 * center, in units of view scale.  Preserve the requested axes when
 * translating, and refresh both sets after changing the camera basis. */
static void
knobs_view_translation(struct bvs_view *v)
{
    const point_t origin = VINIT_ZERO;
    MAT4X3PNT(v->knobs.abs_trans_view, v->model2view, origin);
    VMOVE(v->knobs.abs_trans_view_last, v->knobs.abs_trans_view);
}

static void
knobs_model_translation(struct bvs_view *v)
{
    vect_t offset;
    MAT_DELTAS_GET(offset, v->center);
    VSCALE(v->knobs.abs_trans_model, offset, 1.0 / v->scale);
    VMOVE(v->knobs.abs_trans_model_last, v->knobs.abs_trans_model);
}

int
bvs_knobs_cmd_process(vect_t *rvec, int *do_rot, vect_t *tvec, int *do_tran, struct bvs_view *v, const char *cmd, fastf_t factor, char origin, int model_flag, int incr_flag)
{
    struct bvs_knobs *k;
    int ind = -1;
    char c;

    if (!bvs_view_is_valid(v) || !cmd || !rvec || !do_rot || !tvec || !do_tran)
	return BRLCAD_ERROR;

    k = &v->knobs;
    c = (cmd[1] == '\0') ? cmd[0] : cmd[1];
    switch (c) {
	case 'x':
	case 'X':
	    ind = X;
	    break;
	case 'y':
	case 'Y':
	    ind = Y;
	    break;
	case 'z':
	case 'Z':
	    ind = Z;
	    break;
	case 'S':
	    ind = 0;
	    break;
	default:
	    return BRLCAD_ERROR;
    }

    if (cmd[1] == '\0') {
	if (cmd[0] == 'x' || cmd[0] == 'y' || cmd[0] == 'z') {
	    fastf_t *coord = model_flag ? &k->rot_model[ind] : &k->rot_view[ind];
	    if (incr_flag)
		*coord += factor;
	    else
		*coord = factor;
	    if (model_flag)
		k->rot_model_origin = origin;
	    else
		k->rot_view_origin = origin;
	    return BRLCAD_OK;
	}
	if (cmd[0] == 'X' || cmd[0] == 'Y' || cmd[0] == 'Z') {
	    fastf_t *coord = model_flag ? &k->trans_model[ind] : &k->trans_view[ind];
	    if (incr_flag)
		*coord += factor;
	    else
		*coord = factor;
	    return BRLCAD_OK;
	}
	if (cmd[0] == 'S') {
	    if (incr_flag)
		k->scale_rate += factor;
	    else
		k->scale_rate = factor;
	    return BRLCAD_OK;
	}
	return BRLCAD_ERROR;
    }

    if (cmd[0] == 'a' && strlen(cmd) == 2) {
	if (cmd[1] == 'x' || cmd[1] == 'y' || cmd[1] == 'z') {
	    fastf_t *abs_rot = model_flag ? k->abs_rot_model : k->abs_rot_view;
	    fastf_t *last = model_flag ? k->abs_rot_model_last : k->abs_rot_view_last;
	    if (incr_flag) {
		abs_rot[ind] += factor;
		(*rvec)[ind] = factor;
	    } else {
		(*rvec)[ind] = factor - last[ind];
		abs_rot[ind] = factor;
	    }
	    if (abs_rot[ind] < -180.0)
		abs_rot[ind] += 360.0;
	    else if (abs_rot[ind] > 180.0)
		abs_rot[ind] -= 360.0;
	    last[ind] = abs_rot[ind];
	    *do_rot = 1;
	    return BRLCAD_OK;
	}
	if (cmd[1] == 'X' || cmd[1] == 'Y' || cmd[1] == 'Z') {
	    fastf_t *abs_tran = model_flag ? k->abs_trans_model : k->abs_trans_view;
	    fastf_t *last = model_flag ? k->abs_trans_model_last : k->abs_trans_view_last;
	    fastf_t scale = (v->scale > SMALL_FASTF) ? v->scale : 1.0;
	    fastf_t sf = factor * v->local2base / scale;
	    if (incr_flag) {
		abs_tran[ind] += sf;
		last[ind] = abs_tran[ind];
		(*tvec)[ind] = factor;
	    } else {
		(*tvec)[ind] = factor - last[ind] * v->scale * v->base2local;
		abs_tran[ind] = sf;
		last[ind] = abs_tran[ind];
	    }
	    *do_tran = 1;
	    return BRLCAD_OK;
	}
	if (cmd[1] == 'S') {
	    if (incr_flag)
		v->absolute_scale += factor;
	    else
		v->absolute_scale = factor;
	    if (-SMALL_FASTF < v->absolute_scale && v->absolute_scale < SMALL_FASTF)
		v->scale = v->initial_scale;
	    else if (v->absolute_scale > 0.0)
		v->scale = v->initial_scale * (1.0 - v->absolute_scale);
	    else
		v->scale = v->initial_scale * (1.0 + (v->absolute_scale * -9.0));
	    if (v->scale < BVS_MIN_SCALE)
		v->scale = BVS_MIN_SCALE;
	    v->size = 2.0 * v->scale;
	    v->inverse_size = (v->size > 0.0) ? 1.0 / v->size : 0.0;
	    if (!bvs_view_update(v))
		return BRLCAD_ERROR;
	    if (!VNEAR_ZERO(k->abs_trans_view, SMALL_FASTF)) {
		knobs_view_translation(v);
		knobs_model_translation(v);
	    }
	    return BRLCAD_OK;
	}
    }

    return BRLCAD_ERROR;
}

int
bvs_knobs_translate(struct bvs_view *v, const vect_t tvec, int model_flag)
{
    point_t vc;
    point_t nvc;

    if (!bvs_view_is_valid(v) || !tvec)
	return 0;

    if (model_flag || v->coord_mode == 'o') {
	point_t delta;
	VSCALE(delta, tvec, v->local2base);
	MAT_DELTAS_GET_NEG(vc, v->center);
	VSUB2(nvc, vc, delta);
    } else {
	vect_t tt;
	point_t delta;
	point_t work;
	fastf_t scale = (v->scale > SMALL_FASTF) ? v->scale : 1.0;
	VSCALE(tt, tvec, v->local2base / scale);
	MAT4X3PNT(work, v->view2model, tt);
	MAT_DELTAS_GET_NEG(vc, v->center);
	VSUB2(delta, work, vc);
	VSUB2(nvc, vc, delta);
    }
    MAT_DELTAS_VEC_NEG(v->center, nvc);
    if (!bvs_view_update(v))
	return 0;
    if (model_flag || v->coord_mode == 'o')
	knobs_view_translation(v);
    else
	knobs_model_translation(v);
    return 1;
}

int
bvs_knobs_rotate(struct bvs_view *v, const vect_t rvec, char origin, char coords, const matp_t obj_rot, const pointp_t pvt_pt)
{
    mat_t base;
    mat_t view_rot;
    point_t pivot_view;
    int recenter = 0;

    if (!bvs_view_is_valid(v) || !rvec)
	return 0;

    MAT_IDN(base);
    bn_mat_angles(base, rvec[X], rvec[Y], rvec[Z]);
    MAT_IDN(view_rot);

    if (coords == 'm') {
	mat_t t1;
	mat_t rvinv;
	bn_mat_inv(rvinv, v->rotation);
	bn_mat_mul(t1, v->rotation, base);
	bn_mat_mul(view_rot, t1, rvinv);
    } else if (coords == 'o' && obj_rot) {
	mat_t obj_inv;
	mat_t model_rot;
	mat_t t1;
	mat_t t2;
	mat_t rvinv;
	bn_mat_inv(obj_inv, obj_rot);
	bn_mat_mul(t2, obj_rot, base);
	bn_mat_mul(model_rot, t2, obj_inv);
	bn_mat_inv(rvinv, v->rotation);
	bn_mat_mul(t1, v->rotation, model_rot);
	bn_mat_mul(view_rot, t1, rvinv);
    } else {
	MAT_COPY(view_rot, base);
    }

    switch (origin) {
	case 'e':
	    VSET(pivot_view, 0.0, 0.0, 1.0);
	    recenter = 1;
	    break;
	case 'm': {
	    point_t mzero = VINIT_ZERO;
	    MAT4X3PNT(pivot_view, v->model2view, mzero);
	    recenter = 1;
	    break;
	}
	case 'k': {
	    point_t mp;
	    if (pvt_pt)
		VMOVE(mp, pvt_pt);
	    else
		VSETALL(mp, 0.0);
	    MAT4X3PNT(pivot_view, v->model2view, mp);
	    recenter = 1;
	    break;
	}
	case 'v':
	default:
	    VSETALL(pivot_view, 0.0);
	    break;
    }

    if (recenter) {
	mat_t about;
	mat_t about_inv;
	point_t new_origin = VINIT_ZERO;
	point_t new_cent_view;
	point_t new_cent_model;
	bn_mat_xform_about_pnt(about, view_rot, pivot_view);
	bn_mat_inv(about_inv, about);
	MAT4X3PNT(new_cent_view, about_inv, new_origin);
	MAT4X3PNT(new_cent_model, v->view2model, new_cent_view);
	MAT_DELTAS_VEC_NEG(v->center, new_cent_model);
    }

    bn_mat_mul2(view_rot, v->rotation);
    if (!bvs_view_update(v))
	return 0;
    knobs_view_translation(v);
    knobs_model_translation(v);
    return 1;
}

int
bvs_knobs_update_rate_flags(struct bvs_view *v)
{
    struct bvs_knobs *k;

    if (!bvs_view_is_valid(v))
	return 0;

    k = &v->knobs;
    k->rot_model_active = (!ZERO(k->rot_model[X]) || !ZERO(k->rot_model[Y]) || !ZERO(k->rot_model[Z]));
    k->trans_model_active = (!ZERO(k->trans_model[X]) || !ZERO(k->trans_model[Y]) || !ZERO(k->trans_model[Z]));
    k->rot_view_active = (!ZERO(k->rot_view[X]) || !ZERO(k->rot_view[Y]) || !ZERO(k->rot_view[Z]));
    k->trans_view_active = (!ZERO(k->trans_view[X]) || !ZERO(k->trans_view[Y]) || !ZERO(k->trans_view[Z]));
    k->scale_rate_active = !ZERO(k->scale_rate);
    return 1;
}

int
bvs_knob_values_get(struct bvs_knob_values *values, const struct bvs_view *v)
{
    if (!values)
	return 0;

    memset(values, 0, sizeof(*values));
    if (!bvs_view_is_valid(v))
	return 0;

    VMOVE(values->rate_rotation, v->knobs.rot_view);
    VMOVE(values->rate_translation, v->knobs.trans_view);
    values->rate_scale = v->knobs.scale_rate;
    VMOVE(values->absolute_rotation, v->knobs.abs_rot_view);
    VMOVE(values->absolute_translation, v->knobs.abs_trans_view);
    values->absolute_scale = v->absolute_scale;
    return 1;
}

int
bvs_knobs_calibrate(struct bvs_view *v)
{
    if (!bvs_view_is_valid(v))
	return 0;

    VSETALL(v->knobs.abs_trans_view, 0.0);
    VSETALL(v->knobs.abs_trans_view_last, 0.0);
    VSETALL(v->knobs.abs_trans_model, 0.0);
    VSETALL(v->knobs.abs_trans_model_last, 0.0);
    return 1;
}

struct bvs_context *
bvs_context_create(void)
{
    struct bvs_context *ctx = NULL;

    BU_ALLOC(ctx, struct bvs_context);
    bvs_context_init(ctx, NULL);
    return ctx;
}

void
bvs_context_destroy(struct bvs_context *ctx)
{
    if (!ctx)
	return;

    bvs_context_clear(ctx);
    bu_free(ctx, "bvs_context");
}

void
bvs_context_init(struct bvs_context *ctx, struct bvs_view *view)
{
    if (!ctx)
	return;

    memset(ctx, 0, sizeof(*ctx));
    ctx->magic = BVS_CONTEXT_MAGIC;
    if (view) {
	ctx->view_ptr = view;
	ctx->owns_view = 0;
    } else {
	bvs_view_init(&ctx->view);
	ctx->view_ptr = &ctx->view;
	ctx->owns_view = 1;
    }
    BU_PTBL_INIT(&ctx->callbacks);
    BU_PTBL_INIT(&ctx->owner_data);
}

void
bvs_context_clear(struct bvs_context *ctx)
{
    if (!ctx || ctx->magic != BVS_CONTEXT_MAGIC)
	return;

    if (ctx->view_set)
	bvs_context_set_remove(ctx->view_set, ctx);
    bvs_context_callbacks_clear(ctx);
    bu_ptbl_free(&ctx->callbacks);
    for (size_t i = 0; i < BU_PTBL_LEN(&ctx->owner_data); i++) {
	struct bvs_context_owner_data_record *record =
	    (struct bvs_context_owner_data_record *)BU_PTBL_GET(
		&ctx->owner_data, i);
	if (record)
	    BU_PUT(record, struct bvs_context_owner_data_record);
    }
    bu_ptbl_free(&ctx->owner_data);
    if (ctx->owns_view && ctx->view_ptr == &ctx->view)
	bvs_view_clear(&ctx->view);
    ctx->view_ptr = NULL;
    ctx->owns_view = 0;
    ctx->view_set = NULL;
    ctx->magic = 0;
}

int
bvs_context_is_valid(const struct bvs_context *ctx)
{
    return (ctx && ctx->magic == BVS_CONTEXT_MAGIC &&
	    bvs_view_is_valid(ctx->view_ptr));
}

struct bvs_view *
bvs_context_view(struct bvs_context *ctx)
{
    return bvs_context_is_valid(ctx) ? ctx->view_ptr : NULL;
}

const struct bvs_view *
bvs_context_view_const(const struct bvs_context *ctx)
{
    return bvs_context_is_valid(ctx) ? ctx->view_ptr : NULL;
}

int
bvs_context_name_set(struct bvs_context *ctx, const char *name)
{
    return bvs_view_name_set(bvs_context_view(ctx), name);
}

const char *
bvs_context_name_get(const struct bvs_context *ctx)
{
    return bvs_view_name_get(bvs_context_view_const(ctx));
}

int
bvs_context_user_data_set(struct bvs_context *ctx, void *user_data)
{
    return bvs_view_user_data_set(bvs_context_view(ctx), user_data);
}

void *
bvs_context_user_data_get(const struct bvs_context *ctx)
{
    return bvs_view_user_data_get(bvs_context_view_const(ctx));
}

int
bvs_context_owner_data_set(struct bvs_context *ctx, const void *owner_key,
	void *data)
{
    if (!bvs_context_is_valid(ctx) || !owner_key)
	return 0;

    for (size_t i = 0; i < BU_PTBL_LEN(&ctx->owner_data); i++) {
	struct bvs_context_owner_data_record *record =
	    (struct bvs_context_owner_data_record *)BU_PTBL_GET(
		&ctx->owner_data, i);
	if (!record || record->key != owner_key)
	    continue;
	if (data) {
	    record->data = data;
	    return 1;
	}
	bu_ptbl_rm(&ctx->owner_data, (long *)record);
	BU_PUT(record, struct bvs_context_owner_data_record);
	return 1;
    }

    if (!data)
	return 0;

    struct bvs_context_owner_data_record *record;
    BU_GET(record, struct bvs_context_owner_data_record);
    record->key = owner_key;
    record->data = data;
    bu_ptbl_ins(&ctx->owner_data, (long *)record);
    return 1;
}

void *
bvs_context_owner_data_get(const struct bvs_context *ctx,
	const void *owner_key)
{
    if (!bvs_context_is_valid(ctx) || !owner_key)
	return NULL;
    for (size_t i = 0; i < BU_PTBL_LEN(&ctx->owner_data); i++) {
	const struct bvs_context_owner_data_record *record =
	    (const struct bvs_context_owner_data_record *)BU_PTBL_GET(
		&ctx->owner_data, i);
	if (record && record->key == owner_key)
	    return record->data;
    }
    return NULL;
}

int
bvs_context_dimensions_set(struct bvs_context *ctx, int width, int height)
{
    return bvs_view_dimensions_set(bvs_context_view(ctx), width, height);
}

int
bvs_context_width_get(const struct bvs_context *ctx)
{
    return bvs_view_width_get(bvs_context_view_const(ctx));
}

int
bvs_context_height_get(const struct bvs_context *ctx)
{
    return bvs_view_height_get(bvs_context_view_const(ctx));
}

int
bvs_context_refresh_request(struct bvs_context *ctx, uint32_t flags)
{
    return bvs_refresh_request(bvs_context_view(ctx), flags);
}

int
bvs_context_refresh_complete(struct bvs_context *ctx)
{
    return bvs_refresh_complete(bvs_context_view(ctx));
}

int
bvs_context_callback_add(struct bvs_context *ctx, bvs_context_callback_t callback,
	void *client_data)
{
    struct bvs_context_callback_record *record = NULL;

    if (!bvs_context_is_valid(ctx) || !callback)
	return 0;

    for (size_t i = 0; i < BU_PTBL_LEN(&ctx->callbacks); i++) {
	record = (struct bvs_context_callback_record *)BU_PTBL_GET(&ctx->callbacks, i);
	if (record && record->callback == callback &&
		record->client_data == client_data)
	    return 1;
    }

    BU_ALLOC(record, struct bvs_context_callback_record);
    record->callback = callback;
    record->client_data = client_data;
    bu_ptbl_ins(&ctx->callbacks, (long *)record);
    return 1;
}

int
bvs_context_callback_remove(struct bvs_context *ctx,
	bvs_context_callback_t callback,
	void *client_data)
{
    int removed = 0;

    if (!ctx || ctx->magic != BVS_CONTEXT_MAGIC || !callback)
	return 0;

    for (size_t i = BU_PTBL_LEN(&ctx->callbacks); i > 0; i--) {
	struct bvs_context_callback_record *record =
	    (struct bvs_context_callback_record *)BU_PTBL_GET(&ctx->callbacks,
		    i - 1);
	if (!record || record->callback != callback ||
		record->client_data != client_data)
	    continue;

	bu_ptbl_rm(&ctx->callbacks, (long *)record);
	BU_PUT(record, struct bvs_context_callback_record);
	removed = 1;
    }

    return removed;
}

void
bvs_context_callbacks_clear(struct bvs_context *ctx)
{
    if (!ctx || ctx->magic != BVS_CONTEXT_MAGIC)
	return;

    for (size_t i = 0; i < BU_PTBL_LEN(&ctx->callbacks); i++) {
	struct bvs_context_callback_record *record =
	    (struct bvs_context_callback_record *)BU_PTBL_GET(&ctx->callbacks, i);
	if (record)
	    BU_PUT(record, struct bvs_context_callback_record);
    }
    bu_ptbl_reset(&ctx->callbacks);
}

int
bvs_context_notify(struct bvs_context *ctx, uint64_t changed_flags)
{
    struct bvs_context_callback_record *snapshot = NULL;
    size_t count;

    if (!bvs_context_is_valid(ctx))
	return 0;

    count = BU_PTBL_LEN(&ctx->callbacks);
    if (!count)
	return 1;

    snapshot = (struct bvs_context_callback_record *)bu_calloc(count,
	    sizeof(struct bvs_context_callback_record),
	    "bvs_context callback snapshot");
    for (size_t i = 0; i < count; i++) {
	struct bvs_context_callback_record *record =
	    (struct bvs_context_callback_record *)BU_PTBL_GET(&ctx->callbacks, i);
	if (record)
	    snapshot[i] = *record;
    }

    for (size_t i = 0; i < count; i++) {
	if (snapshot[i].callback)
	    snapshot[i].callback(ctx, changed_flags, snapshot[i].client_data);
    }

    bu_free(snapshot, "bvs_context callback snapshot");
    return 1;
}

int
bvs_context_update(struct bvs_context *ctx, uint64_t changed_flags)
{
    if (!bvs_context_is_valid(ctx))
	return 0;

    if (!bvs_view_update(ctx->view_ptr))
	return 0;

    return bvs_context_notify(ctx, changed_flags ? changed_flags :
	    BVS_CONTEXT_CHANGED_VIEW);
}

int
bvs_context_settings_shared(const struct bvs_context *a,
	const struct bvs_context *b)
{
    return (bvs_context_is_valid(a) && bvs_context_is_valid(b) &&
	    a->view_set && a->view_set == b->view_set) ? 1 : 0;
}

struct bvs_context_set *
bvs_context_set_create(void)
{
    struct bvs_context_set *s = NULL;
    BU_ALLOC(s, struct bvs_context_set);
    bvs_context_set_init(s);
    return s;
}

void
bvs_context_set_destroy(struct bvs_context_set *s)
{
    if (!s)
	return;

    bvs_context_set_clear(s);
    bu_free(s, "bvs_context_set");
}

void
bvs_context_set_init(struct bvs_context_set *s)
{
    if (!s)
	return;

    memset(s, 0, sizeof(*s));
    s->magic = BVS_CONTEXT_SET_MAGIC;
    bvs_view_set_init(&s->bvset);
    BU_PTBL_INIT(&s->views);
    BU_PTBL_INIT(&s->attached);
    BU_PTBL_INIT(&s->recycle_pool);
}

static void
bvs_context_set_detach_all(struct bvs_context_set *s)
{
    for (size_t i = 0; i < BU_PTBL_LEN(&s->attached); i++) {
	struct bvs_context *ctx = (struct bvs_context *)BU_PTBL_GET(&s->attached, i);
	ctx->view_set = NULL;
    }
    bu_ptbl_reset(&s->attached);
    bu_ptbl_reset(&s->views);
    bvs_view_set_clear(&s->bvset);
}

void
bvs_context_set_clear(struct bvs_context_set *s)
{
    if (!s || s->magic != BVS_CONTEXT_SET_MAGIC)
	return;

    bvs_context_set_detach_all(s);
    bu_ptbl_free(&s->attached);
    bu_ptbl_free(&s->views);
    bu_ptbl_free(&s->recycle_pool);
    s->magic = 0;
}

struct bu_ptbl *
bvs_context_set_views(struct bvs_context_set *s)
{
    return (s && s->magic == BVS_CONTEXT_SET_MAGIC) ? &s->views : NULL;
}

void *
bvs_context_set_recycle_pool(struct bvs_context_set *s)
{
    return (s && s->magic == BVS_CONTEXT_SET_MAGIC) ? &s->recycle_pool : NULL;
}

struct bvs_context *
bvs_context_set_find(struct bvs_context_set *s, const char *name)
{
    if (!s || s->magic != BVS_CONTEXT_SET_MAGIC || !name)
	return NULL;

    for (size_t i = 0; i < BU_PTBL_LEN(&s->views); i++) {
	struct bvs_context *ctx =
	    (struct bvs_context *)BU_PTBL_GET(&s->views, i);
	const char *vname = bvs_view_name_get(bvs_context_view_const(ctx));
	if (vname && BU_STR_EQUAL(vname, name))
	    return ctx;
    }

    return NULL;
}

int
bvs_context_set_attach(struct bvs_context_set *s, struct bvs_context *ctx)
{
    if (!bvs_context_is_valid(ctx))
	return 0;
    if (s && s->magic != BVS_CONTEXT_SET_MAGIC)
	return 0;

    if (ctx->view_set && ctx->view_set != s)
	bvs_context_set_remove(ctx->view_set, ctx);
    if (s)
	bu_ptbl_ins_unique(&s->attached, (long *)ctx);
    ctx->view_set = s;
    return 1;
}

int
bvs_context_set_add(struct bvs_context_set *s, struct bvs_context *ctx)
{
    struct bvs_view *view = bvs_context_view(ctx);
    if (!s || !bvs_context_set_attach(s, ctx))
	return 0;

    bu_ptbl_ins_unique(&s->views, (long *)ctx);
    bvs_view_set_add(&s->bvset, view);
    return 1;
}

int
bvs_context_set_remove(struct bvs_context_set *s, struct bvs_context *ctx)
{
    if (!s || s->magic != BVS_CONTEXT_SET_MAGIC)
	return 0;

    if (!ctx) {
	bvs_context_set_detach_all(s);
	bvs_view_set_init(&s->bvset);
	return 1;
    }

    if (!bvs_context_is_valid(ctx) || ctx->view_set != s)
	return 0;

    ctx->view_set = NULL;
    bu_ptbl_rm(&s->attached, (long *)ctx);
    if (bu_ptbl_rm(&s->views, (long *)ctx))
	bvs_view_set_remove(&s->bvset, bvs_context_view(ctx));
    return 1;
}

struct bvs_view_set *
bvs_view_set_create(void)
{
    struct bvs_view_set *s = NULL;
    BU_ALLOC(s, struct bvs_view_set);
    bvs_view_set_init(s);
    return s;
}

void
bvs_view_set_destroy(struct bvs_view_set *s)
{
    if (!s)
	return;

    bvs_view_set_clear(s);
    bu_free(s, "bvs_view_set");
}

void
bvs_view_set_init(struct bvs_view_set *s)
{
    if (!s)
	return;

    memset(s, 0, sizeof(*s));
    s->magic = BVS_VIEW_SET_MAGIC;
    BU_PTBL_INIT(&s->views);
}

void
bvs_view_set_clear(struct bvs_view_set *s)
{
    if (!s || s->magic != BVS_VIEW_SET_MAGIC)
	return;

    for (size_t i = 0; i < BU_PTBL_LEN(&s->views); i++) {
	struct bvs_view *v = (struct bvs_view *)BU_PTBL_GET(&s->views, i);
	if (v->view_set == s)
	    v->view_set = NULL;
    }
    bu_ptbl_free(&s->views);
    s->magic = 0;
}

int
bvs_view_set_add(struct bvs_view_set *s, struct bvs_view *v)
{
    if (!s || s->magic != BVS_VIEW_SET_MAGIC || !bvs_view_is_valid(v))
	return 0;

    if (v->view_set && v->view_set != s)
	bvs_view_set_remove(v->view_set, v);

    bu_ptbl_ins_unique(&s->views, (long *)v);
    v->view_set = s;
    return 1;
}

int
bvs_view_set_remove(struct bvs_view_set *s, struct bvs_view *v)
{
    if (!s || s->magic != BVS_VIEW_SET_MAGIC || !v)
	return 0;

    if (v->view_set == s)
	v->view_set = NULL;
    (void)bu_ptbl_rm(&s->views, (long *)v);
    return 1;
}

struct bu_ptbl *
bvs_view_set_views(struct bvs_view_set *s)
{
    return (s && s->magic == BVS_VIEW_SET_MAGIC) ? &s->views : NULL;
}

struct bvs_view *
bvs_view_set_find(struct bvs_view_set *s, const char *name)
{
    if (!s || s->magic != BVS_VIEW_SET_MAGIC || !name)
	return NULL;

    for (size_t i = 0; i < BU_PTBL_LEN(&s->views); i++) {
	struct bvs_view *v = (struct bvs_view *)BU_PTBL_GET(&s->views, i);
	const char *vname = bvs_view_name_get(v);
	if (vname && BU_STR_EQUAL(vname, name))
	    return v;
    }

    return NULL;
}

/*
 * Local Variables:
 * mode: C
 * tab-width: 8
 * indent-tabs-mode: t
 * c-file-style: "stroustrup"
 * End:
 * ex: shiftwidth=4 tabstop=8
 */
