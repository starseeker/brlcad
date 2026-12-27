/*                    B V S / L O D . H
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
/** @file bvs/lod.h
 *
 * View sampling parameters for geometry consumers.  A view info
 * snapshot contains no live view or renderer references.
 */

#ifndef BVS_LOD_H
#define BVS_LOD_H

#include "bvs/defines.h"
#include "vmath.h"

__BEGIN_DECLS

struct bvs_lod_settings {
    fastf_t scale;
    fastf_t curve_scale;
    fastf_t point_scale;
    size_t bot_threshold;
};

enum bvs_lod_policy_mode {
    BVS_LOD_OFF = 0,
    BVS_LOD_AUTO = 1,
    BVS_LOD_FORCE_LEVEL = 2
};

struct bvs_lod_policy {
    int policy;
    int forced_level;
    int mesh_enabled;
    int csg_enabled;
    int zoom_refresh;
    size_t bot_threshold;
    fastf_t scale;
    fastf_t curve_scale;
    fastf_t point_scale;
};

struct bvs_view_info {
    int width;
    int height;
    fastf_t size;
    struct bvs_lod_settings lod;
};

#define BVS_LOD_SETTINGS_INIT { 1.0, 1.0, 1.0, 0 }
#define BVS_LOD_POLICY_INIT { BVS_LOD_AUTO, 0, 1, 1, 1, 0, 1.0, 1.0, 1.0 }
#define BVS_VIEW_INFO_INIT { 1, 1, 1.0, BVS_LOD_SETTINGS_INIT }

BVS_EXPORT extern void bvs_view_info_init(struct bvs_view_info *info);
BVS_EXPORT extern void bvs_view_info_sanitize(struct bvs_view_info *info);
BVS_EXPORT extern void bvs_lod_policy_init(struct bvs_lod_policy *policy);
BVS_EXPORT extern void bvs_lod_policy_sanitize(struct bvs_lod_policy *policy);
/** Compare policy values using the view's existing scale tolerance. */
BVS_EXPORT extern int bvs_lod_policy_equal(const struct bvs_lod_policy *left, const struct bvs_lod_policy *right);
/** Copy the complete, sanitized LoD policy retained by a view. */
BVS_EXPORT extern int bvs_view_lod_policy_get(struct bvs_lod_policy *policy, const struct bvs_view *v);
/** Sanitize and retain a complete LoD policy on a view. */
BVS_EXPORT extern int bvs_view_lod_policy_set(struct bvs_view *v, const struct bvs_lod_policy *policy);
BVS_EXPORT extern fastf_t bvs_view_lod_curve_scale(const struct bvs_view_info *info);
BVS_EXPORT extern size_t bvs_view_lod_bot_threshold(const struct bvs_view_info *info);
BVS_EXPORT extern fastf_t bvs_view_avg_sample_spacing(const struct bvs_view_info *info);
BVS_EXPORT extern fastf_t bvs_view_solid_point_spacing(const struct bvs_view_info *info, fastf_t solid_width);

__END_DECLS

#endif /* BVS_LOD_H */

/*
 * Local Variables:
 * mode: C
 * tab-width: 8
 * indent-tabs-mode: t
 * c-file-style: "stroustrup"
 * End:
 * ex: shiftwidth=4 tabstop=8
 */
