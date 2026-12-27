/*                      F A C E P L A T E . C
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
/** @file libged/faceplate/faceplate.c
 *
 * Controls for view elements (center dot, model axes, view axes,
 * etc.) that are built into BRL-CAD views.
 *
 */

#include "common.h"

#include <stdlib.h>
#include <ctype.h>
#include <string.h>

#include "bu/cmd.h"
#include "bu/color.h"
#include "bu/opt.h"
#include "bu/vls.h"
#include "bv.h"

#include "../../ged_private.h"
#include "../ged_view.h"
#include "./faceplate.h"

#define HELPFLAG "--print-help"
#define PURPOSEFLAG "--print-purpose"

int
_fp_cmd_msgs(void *bs, int argc, const char **argv, const char *us, const char *ps)
{
    struct _ged_fp_info *gd = (struct _ged_fp_info *)bs;
    if (argc == 2 && BU_STR_EQUAL(argv[1], HELPFLAG)) {
	bu_vls_printf(gd->gedp->ged_result_str, "%s\n%s\n", us, ps);
	return 1;
    }
    if (argc == 2 && BU_STR_EQUAL(argv[1], PURPOSEFLAG)) {
	bu_vls_printf(gd->gedp->ged_result_str, "%s\n", ps);
	return 1;
    }
    return 0;
}


static int
fp_toggle(struct ged *gedp, int *flag, const char *arg)
{
    if (!BU_STR_EQUAL(arg, "0") && !BU_STR_EQUAL(arg, "1")) {
	bu_vls_printf(gedp->ged_result_str, "expected 0 or 1, got %s\n", arg);
	return BRLCAD_ERROR;
    }
    *flag = BU_STR_EQUAL(arg, "1");
    return BRLCAD_OK;
}

static int
fp_color(struct ged *gedp, int *rgb, int argc, const char **argv)
{
    struct bu_color color;
    if (!argc || bu_opt_color(NULL, argc, argv, &color) != argc) {
	bu_vls_printf(gedp->ged_result_str, "invalid color specification\n");
	return BRLCAD_ERROR;
    }
    bu_color_to_rgb_ints(&color, &rgb[0], &rgb[1], &rgb[2]);
    return BRLCAD_OK;
}

static int
fp_indicator(struct _ged_fp_info *gd, struct bv_other_state *state, int argc, const char **argv)
{
    struct ged *gedp = gd->gedp;
    if (argc == 1) {
	bu_vls_printf(gedp->ged_result_str, "%d", state->gos_draw);
	if (gd->verbosity)
	    bu_vls_printf(gedp->ged_result_str, " (%d/%d/%d)", V3ARGS(state->gos_line_color));
	return BRLCAD_OK;
    }
    if (argc == 2)
	return fp_toggle(gedp, &state->gos_draw, argv[1]);
    if (BU_STR_EQUAL("color", argv[1]))
	return fp_color(gedp, state->gos_line_color, argc - 2, argv + 2);
    bu_vls_printf(gedp->ged_result_str, "unknown subcommand %s\n", argv[1]);
    return BRLCAD_ERROR;
}

static int
_fp_cmd_center_dot(void *ds, int argc, const char **argv)
{
    struct _ged_fp_info *gd = (struct _ged_fp_info *)ds;
    if (_fp_cmd_msgs(ds, argc, argv, "faceplate [options] center_dot [0|1] [color r/g/b]",
		"Enable/disable center dot and set its color."))
	return BRLCAD_OK;
    return fp_indicator(gd, &gd->state.center_dot, argc, argv);
}

static int
_fp_cmd_scale(void *ds, int argc, const char **argv)
{
    struct _ged_fp_info *gd = (struct _ged_fp_info *)ds;
    if (_fp_cmd_msgs(ds, argc, argv, "faceplate [options] scale [0|1] [color r/g/b]",
		"Enable/disable scale and set its color."))
	return BRLCAD_OK;
    return fp_indicator(gd, &gd->state.scale_overlay, argc, argv);
}

static int
_fp_cmd_fb(void *ds, int argc, const char **argv)
{
    struct _ged_fp_info *gd = (struct _ged_fp_info *)ds;
    if (_fp_cmd_msgs(ds, argc, argv, "faceplate [options] fb [0|1|2]", "Report/set framebuffer mode"))
	return BRLCAD_OK;
    if (argc == 1) {
	bu_vls_printf(gd->gedp->ged_result_str, "%d", gd->state.framebuffer_mode);
	return BRLCAD_OK;
    }
    int mode;
    if (argc != 2 || bu_opt_int(NULL, 1, argv + 1, &mode) != 1 || mode < 0 || mode > 2) {
	bu_vls_printf(gd->gedp->ged_result_str, "expected framebuffer mode 0, 1 or 2\n");
	return BRLCAD_ERROR;
    }
    gd->state.framebuffer_mode = mode;
    return BRLCAD_OK;
}

static int
_fp_cmd_params(void *ds, int argc, const char **argv)
{
    struct _ged_fp_info *gd = (struct _ged_fp_info *)ds;
    struct ged *gedp = gd->gedp;
    struct bv_params_state *params = &gd->state.params;
    const char *usage = "faceplate [options] params [0|1] [size|center|az|el|tw|fps [0|1]] "
	"[color r/g/b] [font_size #|auto]";
    if (_fp_cmd_msgs(ds, argc, argv, usage, "Enable/disable params and set color/font size."))
	return BRLCAD_OK;
    if (argc == 1) {
	bu_vls_printf(gedp->ged_result_str, "%d", params->draw);
	if (gd->verbosity)
	    bu_vls_printf(gedp->ged_result_str, "[%d] (%d/%d/%d) [%d %d %d %d %d %d]",
		    params->font_size, V3ARGS(params->color), params->draw_size, params->draw_center,
		    params->draw_az, params->draw_el, params->draw_tw, params->draw_fps);
	return BRLCAD_OK;
    }

    if (BU_STR_EQUAL(argv[1], "color"))
	return fp_color(gedp, params->color, argc - 2, argv + 2);
    if (argc > 3) {
	bu_vls_printf(gedp->ged_result_str, "Usage: %s\n", usage);
	return BRLCAD_ERROR;
    }
    if (BU_STR_EQUAL(argv[1], "font_size")) {
	if (argc == 2) {
	    bu_vls_printf(gedp->ged_result_str, "%d", params->font_size);
	    return BRLCAD_OK;
	}
	int size = 0;
	if (!BU_STR_EQUAL(argv[2], "auto") &&
		(bu_opt_int(NULL, 1, argv + 2, &size) != 1 || size < 0)) {
	    bu_vls_printf(gedp->ged_result_str, "font size must be auto or a nonnegative integer\n");
	    return BRLCAD_ERROR;
	}
	params->font_size = size;
	return BRLCAD_OK;
    }
    const struct { const char *name; int *flag; } fields[] = {
	{"size", &params->draw_size}, {"center", &params->draw_center},
	{"az", &params->draw_az}, {"el", &params->draw_el},
	{"tw", &params->draw_tw}, {"fps", &params->draw_fps}
    };
    for (size_t i = 0; i < sizeof(fields)/sizeof(fields[0]); ++i) {
	if (!BU_STR_EQUAL(fields[i].name, argv[1]))
	    continue;
	if (argc == 3)
	    return fp_toggle(gedp, fields[i].flag, argv[2]);
	bu_vls_printf(gedp->ged_result_str, "%d", *fields[i].flag);
	return BRLCAD_OK;
    }
    if (argc == 2)
	return fp_toggle(gedp, &params->draw, argv[1]);
    bu_vls_printf(gedp->ged_result_str, "unknown subcommand %s\n", argv[1]);
    return BRLCAD_ERROR;
}

const struct bu_cmdtab _fp_cmds[] = {
    { "center_dot",      _fp_cmd_center_dot},
    { "fb",              _fp_cmd_fb},
    { "grid",            _fp_cmd_grid},
    { "irect",           _fp_cmd_irect},
    { "model_axes",      _fp_cmd_model_axes},
    { "params",          _fp_cmd_params},
    { "scale",           _fp_cmd_scale},
    { "view_axes",       _fp_cmd_view_axes},
    { (char *)NULL,      NULL}
};

int
ged_faceplate_core(struct ged *gedp, int argc, const char *argv[])
{
    int help = 0;
    struct _ged_fp_info gd = {0};
    gd.gedp = gedp;

    // Sanity
    if (UNLIKELY(!gedp || !argc || !argv)) {
	return BRLCAD_ERROR;
    }

    /* initialize result */
    bu_vls_trunc(gedp->ged_result_str, 0);

    // We know we're the faceplate command - start processing args
    argc--; argv++;

    // See if we have any high level options set
    struct bu_opt_desc d[3];
    BU_OPT(d[0], "h", "help",    "",  NULL,               &help,         "Print help");
    BU_OPT(d[1], "v", "verbose", "",  &bu_opt_incr_long,  &gd.verbosity, "Verbose output");
    BU_OPT_NULL(d[2]);

    int ac = bu_opt_parse_leading(NULL, argc, argv, d);
    if (ac < 0)
	return BRLCAD_ERROR;

    /* Verbosity has also been accepted after the subcommand.  Retain that
     * spelling while leaving help options for the appropriate child. */
    if (ac > 1) {
	struct bu_opt_desc verbose_opts[2] = {d[1], BU_OPT_DESC_NULL};
	int child_ac = bu_opt_parse(NULL, ac - 1, argv + 1, verbose_opts);
	if (child_ac < 0)
	    return BRLCAD_ERROR;
	ac = child_ac + 1;
    }

    if (!ac || help) {
	_ged_subcmd_help(gedp, (struct bu_opt_desc *)d, (const struct bu_cmdtab *)_fp_cmds,
	       	"view faceplate", "[options] subcommand [args]", &gd, 0, NULL);
	return BRLCAD_OK;
    }

    if (!gedp->ged_gvp) {
	bu_vls_printf(gedp->ged_result_str, ": no current view set");
	return BRLCAD_ERROR;
    }

    if (ged_camera_faceplate(gedp, &gd.state, GED_FACEPLATE_READ) != BRLCAD_OK)
	return BRLCAD_ERROR;
    /* Compare the same storage before and after parsing. Queries and
     * unchanged values must not request another presentation. */
    struct ged_faceplate before;
    memcpy(&before, &gd.state, sizeof(before));
    int ret;
    if (bu_cmd(_fp_cmds, ac, argv, 0, (void *)&gd, &ret) == BRLCAD_OK) {
	if (ret == BRLCAD_OK && memcmp(&before, &gd.state, sizeof(before)))
	    return ged_camera_faceplate(gedp, &gd.state, GED_FACEPLATE_WRITE);
	return ret;
    } else {
	bu_vls_printf(gedp->ged_result_str, "subcommand %s not defined", argv[0]);
    }

    return BRLCAD_ERROR;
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
