/*              D R A W _ O B O L _ O V E R L A Y . C P P
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 */
/** @file draw_obol_overlay.cpp
 *
 * Obol overlay publication and GED/Inventor value-boundary conversions.
 */

#include "common.h"

#include "ged/display_obol_private.h"

#include "BObol/BSceneController.h"
#include "BObol/BViewController.h"
#include "ged.h"
#include "vmath.h"

#include "./draw_obol_bridge_private.hpp"
#include "./draw_obol_overlay_private.hpp"
#include "./ged_bobol_private.hpp"
#include "./ged_draw_private.h"

#include <Inventor/SbMatrix.h>
#include <Inventor/SbVec3f.h>
#include <math.h>
#include <stdint.h>
#include <string>

static unsigned char
ged_obol_rgb_channel(float value)
{
    if (value <= 0.0f)
	return 0;
    if (value >= 1.0f)
	return 255;
    return static_cast<unsigned char>(value * 255.0f + 0.5f);
}

void
ged_obol_rgb_from_color(const SbColor &color, unsigned char rgb[3])
{
    rgb[0] = ged_obol_rgb_channel(color.getValue()[0]);
    rgb[1] = ged_obol_rgb_channel(color.getValue()[1]);
    rgb[2] = ged_obol_rgb_channel(color.getValue()[2]);
}

void
ged_obol_mat_from_sbmatrix(const SbMatrix &matrix, mat_t mat)
{
    const SbMat &m = matrix.getValue();
    mat[0] = m[0][0];
    mat[4] = m[0][1];
    mat[8] = m[0][2];
    mat[12] = m[0][3];
    mat[1] = m[1][0];
    mat[5] = m[1][1];
    mat[9] = m[1][2];
    mat[13] = m[1][3];
    mat[2] = m[2][0];
    mat[6] = m[2][1];
    mat[10] = m[2][2];
    mat[14] = m[2][3];
    mat[3] = m[3][0];
    mat[7] = m[3][1];
    mat[11] = m[3][2];
    mat[15] = m[3][3];
}

SbMatrix
ged_obol_sbmatrix_from_mat(const mat_t mat)
{
    return SbMatrix(
	       static_cast<float>(mat[0]), static_cast<float>(mat[4]),
	       static_cast<float>(mat[8]), static_cast<float>(mat[12]),
	       static_cast<float>(mat[1]), static_cast<float>(mat[5]),
	       static_cast<float>(mat[9]), static_cast<float>(mat[13]),
	       static_cast<float>(mat[2]), static_cast<float>(mat[6]),
	       static_cast<float>(mat[10]), static_cast<float>(mat[14]),
	       static_cast<float>(mat[3]), static_cast<float>(mat[7]),
	       static_cast<float>(mat[11]), static_cast<float>(mat[15]));
}

SbColor
ged_obol_color_from_rgb(const unsigned char rgb[3])
{
    return SbColor(
	       static_cast<float>(rgb[0]) / 255.0f,
	       static_cast<float>(rgb[1]) / 255.0f,
	       static_cast<float>(rgb[2]) / 255.0f);
}

/* ged_draw_appearance_settings predates the retained scene and calls its
 * opacity field "transparency".  Keep that command-facing contract at this
 * boundary; Obol display state uses conventional transparency. */
float
ged_obol_transparency_from_appearance_opacity(fastf_t opacity)
{
    if (opacity <= 0.0)
	return 1.0f;
    if (opacity >= 1.0)
	return 0.0f;
    return 1.0f - static_cast<float>(opacity);
}

fastf_t
ged_obol_appearance_opacity_from_transparency(float transparency)
{
    if (transparency <= 0.0f)
	return 1.0;
    if (transparency >= 1.0f)
	return 0.0;
    return static_cast<fastf_t>(1.0f - transparency);
}

fastf_t
ged_obol_reported_transparency(float transparency)
{
    const double scaled = (double)transparency * 1000000.0;
    return (fastf_t)(floor(scaled + 0.5) / 1000000.0);
}

static BObolViewController *
ged_obol_view_controller_for_context(struct ged_view_context *view_ctx)
{
    return ged_bobol_view_controller(view_ctx);
}

static BObolViewController *
ged_obol_view_controller_ensure_for_context(struct ged_view_context *view_ctx,
	int sync_current_scene)
{
    struct ged *gedp = view_ctx ?
			   ged_view_context_owner(view_ctx) :
		       NULL;
    if (!gedp)
	return NULL;
    BObolViewController *controller = ged_bobol_view_controller(view_ctx);
    if (controller)
	return controller;
    if (!ged_draw_obol_render_endpoint_ensure_for_view(gedp, view_ctx,
	    sync_current_scene))
	return NULL;
    return ged_bobol_view_controller(view_ctx);
}

static BObolViewController *
ged_obol_shared_view_controller_ensure_for_context(struct ged_view_context *view_ctx,
	int sync_current_scene)
{
    struct ged *gedp = view_ctx ?
			   ged_view_context_owner(view_ctx) :
		       NULL;
    if (!gedp)
	return NULL;
    BObolViewController *controller = ged_draw_obol_controller(gedp);
    if (controller)
	return controller;
    if (!ged_draw_obol_scene_controller_ensure_owned(gedp, sync_current_scene))
	return NULL;
    return ged_draw_obol_controller(gedp);
}

BObolViewController *
ged_obol_view_controller_for_scope(struct ged_view_context *view_ctx,
				   int local,
				   int sync_current_scene)
{
    return local ?
	   ged_obol_view_controller_ensure_for_context(view_ctx,
		   sync_current_scene) :
	   ged_obol_shared_view_controller_ensure_for_context(view_ctx,
		   sync_current_scene);
}


static std::string
ged_obol_overlay_group_path_for_name(const char *name)
{
    std::string path("_overlays");
    if (name && name[0]) {
	path += "/";
	path += name;
    }
    return path;
}

extern "C" int
ged_draw_obol_overlay_erase_name_context(
    struct ged *gedp,
    struct ged_view_context *view_ctx,
    const char *name)
{
    BObolViewController *controller =
	ged_obol_view_controller_for_context(view_ctx);
    if (!controller || !name || !name[0])
	return 0;

    BObolSceneController *scene = controller->getSceneController();
    if (!scene)
	return 0;

    const std::string overlay_path = ged_obol_overlay_group_path_for_name(name);
    const int removed = scene->removeGroup(overlay_path.c_str());
    if (scene->getGroupChildCount("_overlays") == 0)
	(void)scene->removeGroup("_overlays");
    if (removed > 0) {
	scene->realizePending();
	controller->requestLodCapacityRender("overlay-remove");
    }
    (void)gedp;
    return removed > 0 ? 1 : 0;
}
