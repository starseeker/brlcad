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
	cam.zclip = v->gv_s && v->gv_s->gv_zclip;
	VMOVE(cam.eye_pos, v->gv_eye_pos);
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
    if (fields & GED_CAMERA_PERSPECTIVE)
	v->gv_perspective = cam.perspective;
    if (fields & GED_CAMERA_EYE_POS)
	VMOVE(v->gv_eye_pos, cam.eye_pos);
    if (fields & (GED_CAMERA_PROJECTION | GED_CAMERA_PERSPECTIVE | GED_CAMERA_EYE_POS))
	MAT_COPY(v->gv_pmat, cam.projection);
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
	    ((fields & GED_CAMERA_EYE_POS) && !std::isfinite(cam.eye_pos[i])) ||
	    ((fields & GED_CAMERA_AET) && !std::isfinite(cam.aet[i])) ||
	    ((fields & GED_CAMERA_KEYPOINT) && !std::isfinite(cam.keypoint[i])))
	    return false;
    }
    if (fields & GED_CAMERA_PROJECTION) {
	for (auto value : cam.projection)
	    if (!std::isfinite(value))
		return false;
    }
    if (fields & GED_CAMERA_ROTATION) {
	for (auto value : cam.rotation)
	    if (!std::isfinite(value))
		return false;
	if (ZERO(bn_mat_det3(cam.rotation)) || ZERO(bn_mat_determinant(cam.rotation)))
	    return false;
    }
    return true;
}

template <typename Apply>
static int
with_camera(struct ged *gedp, Apply apply)
{
    auto *owner = gedp->i ? gedp->i->i : nullptr;
    auto *view = gedp->ged_gvp;
    try {
	// Classic sessions can operate without an open database. A hosted
	// session has no camera between databases, only a GED view identity.
	if (owner && owner->scene_renderer) {
	    if (apply(owner->scene_renderer, view))
		return BRLCAD_OK;
	} else if ((!owner || !owner->scene_factory) && apply(nullptr, view)) {
	    return BRLCAD_OK;
	}
    } catch (const std::exception &e) {
	bu_vls_sprintf(gedp->ged_result_str, "Camera operation failed: %s", e.what());
	return BRLCAD_ERROR;
    }
    bu_vls_sprintf(gedp->ged_result_str, "No usable camera for the selected view");
    return BRLCAD_ERROR;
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

    if (fields & GED_CAMERA_EYE_POS)
	mike_persp_mat(cam->projection, cam->eye_pos);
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

    return with_camera(gedp, [&](GedSceneBackend *renderer, struct bview *view) {
	return renderer ? renderer->camera(view, *cam, fields) : classic_camera(view, *cam, fields);
    });
}

static bool
classic_knobs(struct bview *v, ged_knob_request &req)
{
    if (!req.count) {
	VMOVE(req.rotation, v->k.rot_v);
	VMOVE(req.translation, v->k.tra_v);
	req.scale = v->k.sca;
	VMOVE(req.absolute_rotation, v->k.rot_v_abs);
	VMOVE(req.absolute_translation, v->k.tra_v_abs);
	req.absolute_scale = v->gv_a_scale;
	return true;
    }
    v->gv_local2base = req.local2base;
    v->gv_base2local = req.base2local;
    vect_t rot = VINIT_ZERO, tra = VINIT_ZERO;
    int rotate = 0, translate = 0;
    for (size_t i = 0; i < req.count; ++i) {
	const auto &change = req.changes[i];
	if (change.op == GED_KNOB_RESET) {
	    bv_knobs_reset(&v->k, BV_KNOBS_RATE);
	} else if (change.op == GED_KNOB_CALIBRATE) {
	    VSETALL(v->k.tra_v_abs, 0.0);
	    VSETALL(v->k.tra_v_abs_last, 0.0);
	    VSETALL(v->k.tra_m_abs, 0.0);
	    VSETALL(v->k.tra_m_abs_last, 0.0);
	} else if (bv_knobs_cmd_process(&rot, &rotate, &tra, &translate, v, change.name,
		change.value, req.origin, req.model, req.increment) != BRLCAD_OK) {
	    return false;
	}
    }
    if (translate)
	bv_knobs_tran(v, tra, req.model);
    if (rotate)
	bv_knobs_rot(v, rot, req.origin, req.model ? 'm' : 'v', nullptr,
		req.origin == 'k' ? v->gv_keypoint : nullptr);
    bv_update_rate_flags(v);
    return true;
}

bool
DbiState::knobs(ged_view_context *view, ged_knob_request &req)
{
    return classic_knobs(view, req);
}

int
ged_camera_knobs(struct ged *gedp, struct ged_knob_request *req)
{
    GED_CHECK_VIEW(gedp, BRLCAD_ERROR);
    req->local2base = gedp->dbip ? gedp->dbip->dbi_local2base : 1.0;
    req->base2local = gedp->dbip ? gedp->dbip->dbi_base2local : 1.0;
    return with_camera(gedp, [&](GedSceneBackend *renderer, struct bview *view) {
	return renderer ? renderer->knobs(view, *req) : classic_knobs(view, *req);
    });
}

static bool
classic_faceplate(struct bview *v, ged_faceplate &fp, ged_faceplate_op op)
{
    auto *settings = v->gv_s;
    if (!settings)
	return false;
    auto transfer = [op](auto &state, auto &value) {
	if (op == GED_FACEPLATE_READ)
	    value = state;
	else
	    state = value;
    };
    transfer(settings->gv_center_dot, fp.center_dot);
    transfer(settings->gv_view_scale, fp.scale_overlay);
    transfer(settings->gv_view_params, fp.params);
    transfer(settings->gv_grid, fp.grid);
    transfer(settings->gv_model_axes, fp.model_axes);
    transfer(settings->gv_view_axes, fp.view_axes);
    transfer(settings->gv_rect, fp.interactive_rect);
    transfer(settings->gv_fb_mode, fp.framebuffer_mode);
    return true;
}

bool
DbiState::faceplate(ged_view_context *view, ged_faceplate &fp, ged_faceplate_op op)
{
    return classic_faceplate(view, fp, op);
}

int
ged_camera_faceplate(struct ged *gedp, struct ged_faceplate *fp, enum ged_faceplate_op op)
{
    GED_CHECK_VIEW(gedp, BRLCAD_ERROR);
    return with_camera(gedp, [&](GedSceneBackend *renderer, struct bview *view) {
	return renderer ? renderer->faceplate(view, *fp, op) : classic_faceplate(view, *fp, op);
    });
}
