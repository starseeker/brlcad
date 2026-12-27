/*                  G E D _ C A M E R A . C P P
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 *
 * This library is free software; you can redistribute it and/or modify it
 * under the terms of the GNU Lesser General Public License version 2.1.
 */
/** @file ged_camera.cpp */

#include "common.h"

#include <cmath>
#include <exception>

#include "ged.h"
#include "./dbi.h"
#include "./ged_camera.h"
#include "./ged_private.h"

static bool
classic_camera(struct bview *v, ged_camera &cam, unsigned int fields)
{
    if (fields == GED_CAMERA_READ) {
	MAT_DELTAS_GET_NEG(cam.center, v->gv_center);
	VMOVE(cam.aet, v->gv_aet);
	MAT_COPY(cam.rotation, v->gv_rotation);
	MAT_COPY(cam.model2view, v->gv_model2view);
	MAT_COPY(cam.view2model, v->gv_view2model);
	cam.size = v->gv_size;
	cam.scale = v->gv_scale;
	cam.perspective = v->gv_perspective;
	MAT_COPY(cam.projection, v->gv_pmat);
	VMOVE(cam.keypoint, v->gv_keypoint);
	cam.rotate_about = v->gv_rotate_about;
	cam.coord = v->gv_coord;
	return true;
    }

    if (fields & GED_CAMERA_KEYPOINT)
	VMOVE(v->gv_keypoint, cam.keypoint);
    if (fields & GED_CAMERA_ROTATE_ABOUT)
	v->gv_rotate_about = cam.rotate_about;
    if (fields & GED_CAMERA_CENTER)
	MAT_DELTAS_VEC_NEG(v->gv_center, cam.center);
    if (fields & GED_CAMERA_ROTATION)
	MAT_COPY(v->gv_rotation, cam.rotation);
    if (fields & GED_CAMERA_AET) {
	VMOVE(v->gv_aet, cam.aet);
	bv_mat_aet(v);
    }
    if (fields & GED_CAMERA_SIZE) {
	v->gv_size = cam.size;
	v->gv_scale = 0.5 * cam.size;
	v->gv_isize = 1.0 / cam.size;
    }
    if (fields & GED_CAMERA_PERSPECTIVE) {
	v->gv_perspective = cam.perspective;
	MAT_COPY(v->gv_pmat, cam.projection);
    }
    if (fields & ~(GED_CAMERA_KEYPOINT | GED_CAMERA_ROTATE_ABOUT))
	bv_update(v);
    return true;
}

bool
DbiState::camera(ged_view_context *v, ged_camera &cam, unsigned int fields)
{
    return classic_camera(v, cam, fields);
}

static bool
valid_camera_change(const ged_camera &cam, unsigned int fields)
{
    if ((fields & GED_CAMERA_ROTATION) && (fields & GED_CAMERA_AET))
	return false;
    if ((fields & GED_CAMERA_SIZE) && !std::isfinite(cam.size))
	return false;
    if ((fields & GED_CAMERA_PERSPECTIVE) && !std::isfinite(cam.perspective))
	return false;
    for (int i = X; i <= Z; ++i) {
	if (((fields & GED_CAMERA_CENTER) && !std::isfinite(cam.center[i])) ||
	    ((fields & GED_CAMERA_AET) && !std::isfinite(cam.aet[i])) ||
	    ((fields & GED_CAMERA_KEYPOINT) && !std::isfinite(cam.keypoint[i])))
	    return false;
    }
    if (fields & GED_CAMERA_ROTATION) {
	for (auto value : cam.rotation)
	    if (!std::isfinite(value))
		return false;
    }
    return true;
}

int
ged_camera_exec(struct ged *gedp, struct ged_camera *cam, unsigned int fields)
{
    GED_CHECK_VIEW(gedp, BRLCAD_ERROR);
    if (!cam || !valid_camera_change(*cam, fields)) {
	bu_vls_sprintf(gedp->ged_result_str, "Invalid camera parameters");
	return BRLCAD_ERROR;
    }
    if ((fields & GED_CAMERA_SIZE) && cam->size < BV_MINVIEWSIZE)
	cam->size = BV_MINVIEWSIZE;

    if (fields & GED_CAMERA_PERSPECTIVE) {
	// The GED projection uses a square viewport and the classic clipping distances.
	constexpr double near_plane = 0.01;
	constexpr double far_plane = 1.0e10;
	if (cam->perspective > SMALL_FASTF) {
	    persp_mat(cam->projection, cam->perspective, 1.0, near_plane, far_plane, 1.0);
	} else {
	    MAT_IDN(cam->projection);
	}
    }

    auto *owner = gedp->i ? gedp->i->i : nullptr;
    auto *view = gedp->ged_gvp;
    try {
	// Classic sessions can operate without an open database. A hosted
	// session has no camera between databases, only a GED view identity.
	if (owner && owner->scene_renderer) {
	    if (owner->scene_renderer->camera(view, *cam, fields))
		return BRLCAD_OK;
	} else if (!owner || !owner->scene_factory) {
	    if (classic_camera(view, *cam, fields))
		return BRLCAD_OK;
	}
    } catch (const std::exception &e) {
	bu_vls_sprintf(gedp->ged_result_str, "Camera operation failed: %s", e.what());
	return BRLCAD_ERROR;
    }
    bu_vls_sprintf(gedp->ged_result_str, "No usable camera for the selected view");
    return BRLCAD_ERROR;
}
