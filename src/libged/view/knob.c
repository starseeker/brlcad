/*                         K N O B . C
 * BRL-CAD
 *
 * Copyright (c) 2008-2026 United States Government as represented by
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
/** @file libged/view/knob.c
 *
 * The view knob subcommand.
 *
 */

#include "common.h"

#include <string.h>
#include "../ged_camera.h"
#include "../ged_private.h"
#include "./ged_view.h"

static void
print_knob_vals(struct bu_vls *o, const struct ged_knob_request *req)
{
    bu_vls_printf(o, "rate - rotation:\n x = %f\n y = %f\n z = %f\n", V3ARGS(req->rotation));
    bu_vls_printf(o, "rate - translation (skew):\n X = %f\n Y = %f\n Z = %f\n", V3ARGS(req->translation));
    bu_vls_printf(o, "rate - scale:\n S = %f\n", req->scale);
    bu_vls_printf(o, "absolute - rotation:\n ax = %f\n ay = %f\n az = %f\n", V3ARGS(req->absolute_rotation));
    bu_vls_printf(o, "absolute - translation (skew):\n aX = %f\n aY = %f\n aZ = %f\n", V3ARGS(req->absolute_translation));
    bu_vls_printf(o, "absolute - scale:\n aS = %f\n", req->absolute_scale);
}

/* Parse the entire batch before either renderer changes its baselines. */
static int
knob_changes(struct ged *gedp, struct ged_knob_request *req, int argc, const char **argv)
{
    for (int i = 0; i < argc; ++i) {
	const char *name = argv[i];
	struct ged_knob_change *change = &req->changes[req->count++];
	if (BU_STR_EQUAL(name, "zap") || BU_STR_EQUAL(name, "zero") ||
		BU_STR_EQUAL(name, "clear") || BU_STR_EQUAL(name, "stop") ||
		BU_STR_EQUAL(name, "reset")) {
	    change->op = GED_KNOB_RESET;
	    continue;
	}
	if (BU_STR_EQUAL(name, "calibrate")) {
	    change->op = GED_KNOB_CALIBRATE;
	    continue;
	}

	const char *axis = name[0] == 'a' ? name + 1 : name;
	if (!axis[0] || axis[1] || !strchr("xyzXYZS", axis[0]) || i + 1 >= argc ||
		bu_opt_fastf_t(NULL, 1, &argv[i + 1], &change->value) != 1 || !isfinite(change->value)) {
	    bu_vls_printf(gedp->ged_result_str, "Invalid knob or missing numeric value for '%s'\n", name);
	    return BRLCAD_ERROR;
	}
	change->op = GED_KNOB_SET;
	change->name = name;
	++i;
    }
    return ged_camera_knobs(gedp, req);
}

int
ged_knob_core(struct ged *gedp, int argc, const char *argv[])
{
    GED_CHECK_ARGC_GT_0(gedp, argc, BRLCAD_ERROR);
    GED_CHECK_VIEW(gedp, BRLCAD_ERROR);

    static const char *usage =
	"knob [options] x # y # z # for rotation in degrees (may specify one or more of x, y, z)\n"
	"knob [options] S # for scale\n"
	"knob [options] X # Y # Z # for translation (a.k.a slew) (rates, range -1..+1, may specify one or more of X, Y, Z)\n"
	"knob [options] ax # ay # az # for absolute rotation in degrees (may specify one or more of ax, ay, az)\n"
	"knob [options] aS # for absolute scale.\n"
	"knob [options] aX # aY # aZ # for absolute translation (may specify one or more of aX, aY, aZ)\n"
	"knob calibrate to set current absolute translate (a.k.a slew) to 0\n"
	"knob zero|clear|reset to cancel motion\n";

    int print_help = 0;
    int incr_flag = 0;  /* interpret values as increments */
    int view_flag = 0;  /* manipulate view using view coords */
    int model_flag = 0; /* manipulate view using model coords */
    char origin = 'v';

    /* initialize result */
    bu_vls_trunc(gedp->ged_result_str, 0);

    struct bu_opt_desc d[7];
    BU_OPT(d[0], "h", "help",         "",        NULL,          &print_help,   "Print help and exit");
    BU_OPT(d[1], "?", "",             "",        NULL,          &print_help,   "");
    BU_OPT(d[2], "i", "incr",         "",        NULL,          &incr_flag,    "Interpret values as increments");
    BU_OPT(d[3], "v", "view-coords",  "",        NULL,          &view_flag,    "Manipulate view using view coordinates.  Conflicts with 'm' If neither v or m options are specified, the camera coordinate system is used.");
    BU_OPT(d[4], "m", "model-coords", "",        NULL,          &model_flag,   "Manipulate view using model coordinates.  Conflicts with 'v'");
    BU_OPT(d[5], "o", "origin",       "<char>",  &bu_opt_char,  &origin,       "Specify origin mode - may be 'e' (eye_pt), 'm' (model origin), 'v' (view origin - default), or 'k' (keypoint - set by keypoint cmd).");
    BU_OPT_NULL(d[6]);

    argc = bu_opt_parse(gedp->ged_result_str, argc, argv, d);
    if (argc < 1)
	return BRLCAD_ERROR;
    if (print_help || (model_flag && view_flag) || !origin || !strchr("emvk", origin)) {
	_ged_cmd_help(gedp, usage, d);
	return print_help ? BRLCAD_OK : BRLCAD_ERROR;
    }

    struct ged_knob_request req = {0};
    if (argc == 1) {
	if (ged_camera_knobs(gedp, &req) != BRLCAD_OK)
	    return BRLCAD_ERROR;
	print_knob_vals(gedp->ged_result_str, &req);
	return BRLCAD_OK;
    }
    if (!model_flag && !view_flag) {
	struct ged_camera cam;
	if (ged_camera_exec(gedp, &cam, GED_CAMERA_READ) != BRLCAD_OK)
	    return BRLCAD_ERROR;
	model_flag = cam.coord == 'm';
    }
    req.model = model_flag;
    req.increment = incr_flag;
    req.origin = origin;
    req.changes = (struct ged_knob_change *)bu_calloc(argc - 1, sizeof(*req.changes), "knob changes");
    int ret = knob_changes(gedp, &req, argc - 1, argv + 1);
    bu_free(req.changes, "knob changes");
    return ret;
}

/*
 * Local Variables:
 * tab-width: 8
 * mode: C
 * indent-tabs-mode: t
 * c-file-style: "stroustrup"
 * End:
 * ex: shiftwidth=4 tabstop=8
 */
