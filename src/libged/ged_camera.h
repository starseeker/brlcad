/*                    G E D _ C A M E R A . H
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 *
 * This library is free software; you can redistribute it and/or modify it
 * under the terms of the GNU Lesser General Public License version 2.1.
 */
/** @file ged_camera.h */

#ifndef LIBGED_GED_CAMERA_H
#define LIBGED_GED_CAMERA_H

#include "bu/log.h"
#include "ged/defines.h"

__BEGIN_DECLS

/* Command-local values in base units. A read takes a snapshot. Writes
 * consume only the named fields, so a center change cannot reset an
 * orientation chosen by the host. Derived matrices are read-only. */
struct ged_camera {
    point_t center;
    vect_t aet;
    mat_t rotation;
    mat_t model2view;
    mat_t view2model;
    fastf_t size;
    fastf_t scale;
    fastf_t perspective;
    mat_t projection;
    point_t eye_pos;
    int zclip;
    point_t keypoint;
    char rotate_about;
    char coord;
};

enum ged_camera_field {
    GED_CAMERA_READ = 0,
    GED_CAMERA_CENTER = 1 << 0,
    GED_CAMERA_AET = 1 << 1,
    GED_CAMERA_ROTATION = 1 << 2,
    GED_CAMERA_SIZE = 1 << 3,
    GED_CAMERA_PERSPECTIVE = 1 << 4,
    GED_CAMERA_KEYPOINT = 1 << 5,
    GED_CAMERA_ROTATE_ABOUT = 1 << 6,
    GED_CAMERA_PROJECTION = 1 << 7,
    GED_CAMERA_EYE_POS = 1 << 8
};

GED_EXPORT int ged_camera_exec(struct ged *, struct ged_camera *, unsigned int fields);

/* Command-local values. The selected renderer owns the persistent
 * settings and receives a write only after successful parsing. */
struct ged_faceplate {
    struct bv_other_state center_dot;
    struct bv_other_state scale_overlay;
    struct bv_params_state params;
    struct bv_grid_state grid;
    struct bv_axes model_axes;
    struct bv_axes view_axes;
    struct bv_interactive_rect_state interactive_rect;
    int framebuffer_mode;
};

enum ged_faceplate_op { GED_FACEPLATE_READ, GED_FACEPLATE_WRITE };
GED_EXPORT int ged_camera_faceplate(struct ged *, struct ged_faceplate *, enum ged_faceplate_op);

enum ged_knob_op { GED_KNOB_SET, GED_KNOB_RESET, GED_KNOB_CALIBRATE };

struct ged_knob_change {
    enum ged_knob_op op;
    const char *name;
    fastf_t value;
};

/* A zero-length request reads the current values. The backend owns all
 * persistent rates, pivot state and calibration baselines. */
struct ged_knob_request {
    struct ged_knob_change *changes;
    size_t count;
    char origin;
    int model;
    int increment;
    fastf_t local2base;
    fastf_t base2local;
    vect_t rotation;
    vect_t translation;
    fastf_t scale;
    vect_t absolute_rotation;
    vect_t absolute_translation;
    fastf_t absolute_scale;
};

GED_EXPORT int ged_camera_knobs(struct ged *, struct ged_knob_request *);

/* bn_decode_vect only stores a complete triple. Both ae and slew also
 * accept a grouped pair, with the omitted third component set to zero. */
static inline int
ged_camera_vector(vect_t v, const char *arg)
{
    double x, y, z = 0.0;
    if (bu_sscanf(arg[0] == '{' ? arg + 1 : arg, "%lf %lf %lf", &x, &y, &z) < 2)
	return 0;
    VSET(v, x, y, z);
    return 1;
}

__END_DECLS

#endif
