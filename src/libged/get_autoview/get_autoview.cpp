/*                         G E T _ A U T O V I E W . C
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
/** @file libged/get_autoview.c
 *
 * The get_autoview command.
 *
 */

#include "BObol/BMeasureAction.h"
#include "BObol/BSceneController.h"
#include "BObol/BViewController.h"
#include <Inventor/SoViewport.h>
#include "bu/getopt.h"
#include "ged.h"

#include "../ged_bobol_private.hpp"
#include "../ged_owner_private.h"
#include "../ged_draw_private.h"
#include "../ged_private.h"

/*
 * Get the view size and center such that all displayed solids would be in view
 *
 * Usage:
 * get_autoview
 *
 */
extern "C" int
ged_get_autoview_core(struct ged *gedp, int argc, const char *argv[])
{
    int is_empty = 1;
    vect_t min, max;
    vect_t center = VINIT_ZERO;
    vect_t radial;
    fastf_t size;
    int pflag = 0;
    int c;
    double sval = (gedp->dbip) ? gedp->dbip->dbi_base2local : 1.0;

    GED_CHECK_DRAWABLE(gedp, BRLCAD_ERROR);
    GED_CHECK_ARGC_GT_0(gedp, argc, BRLCAD_ERROR);

    /* initialize result */
    bu_vls_trunc(gedp->ged_result_str, 0);

    /* must be wanting help */
    if (argc != 1) {
	bu_vls_printf(gedp->ged_result_str, "Usage: %s", argv[0]);
	return GED_HELP;
    }

    /* Parse options. */
    bu_optind = 1;
    while ((c = bu_getopt(argc, (char * const *)argv, "p")) != -1) {
	switch (c) {
	    case 'p':
		pflag = 1;
		break;
	    default: {
		bu_vls_printf(gedp->ged_result_str, "Usage: %s", argv[0]);
		return BRLCAD_ERROR;
	    }
	}
    }

    SbBox3f bounds;
    bounds.makeEmpty();
    if (pflag) {
	struct ged_view_context *view_ctx = ged_view_active_ctx(gedp);
	BObolViewController *controller = ged_bobol_view_controller(view_ctx);
	if (controller && controller->getViewport() &&
	    controller->getViewport()->getRoot()) {
	    SoBRLMeasureAction measure;
	    measure.setGeometryPolicy(SoBRLMeasureAction::DISPLAY_LEVEL);
	    measure.apply(controller->getViewport()->getRoot());
	    bounds = measure.getBounds();
	}
    } else {
	int obol_empty = 1;
	if (ged_draw_obol_scene_database_autoview_bounds(gedp, &min, &max,
		&obol_empty, 1) && !obol_empty) {
	    bounds.setBounds(SbVec3f(min[X], min[Y], min[Z]),
		SbVec3f(max[X], max[Y], max[Z]));
	}
    }

    is_empty = bounds.isEmpty() ? 1 : 0;
    if (!is_empty) {
	const SbVec3f bmin = bounds.getMin();
	const SbVec3f bmax = bounds.getMax();
	VSET(min, bmin[0], bmin[1], bmin[2]);
	VSET(max, bmax[0], bmax[1], bmax[2]);
    }

    if (is_empty) {
	/* Nothing is in view */
	VSETALL(radial, 1000.0);	/* 1 meter */
    } else {
	VADD2SCALE(center, max, min, 0.5);
	VSUB2(radial, max, center);
    }

    if (VNEAR_ZERO(radial, SQRT_SMALL_FASTF))
	VSETALL(radial, 1.0);

    VSCALE(center, center, sval);
    VSCALE(radial, radial, sval * 2.0);
    size = radial[X];
    V_MAX(size, radial[Y]);
    V_MAX(size, radial[Z]);
    bu_vls_printf(gedp->ged_result_str, "center {%g %g %g} size %g", V3ARGS(center), size);

    return BRLCAD_OK;
}

#include "../include/plugin.h"

static int
_get_autoview_owner_core(struct ged *gedp, int argc, const char *argv[])
{
    return ged_owner_invoke_status(gedp, [&]() {
	return ged_get_autoview_core(gedp, argc, argv);
    });
}

#define GED_GET_AUTOVIEW_COMMANDS(X, XID) \
    X(get_autoview, _get_autoview_owner_core, GED_CMD_DEFAULT) \

GED_DECLARE_COMMAND_SET(GED_GET_AUTOVIEW_COMMANDS)
GED_DECLARE_PLUGIN_MANIFEST("libged_get_autoview", 1, GED_GET_AUTOVIEW_COMMANDS)

/*
 * Local Variables:
 * mode: C
 * tab-width: 8
 * indent-tabs-mode: t
 * c-file-style: "stroustrup"
 * End:
 * ex: shiftwidth=4 tabstop=8
 */
