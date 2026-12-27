/*                         C E N T E R . C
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
/** @file libged/center.c
 *
 * The center command.
 *
 */

#include "common.h"

#include <iomanip>
#include <limits>
#include <sstream>
#include <string>

#include <stdlib.h>
#include <ctype.h>
#include <string.h>

#include "../ged_camera.h"
#include "../ged_private.h"
#include "./ged_view.h"

int
ged_center_core(struct ged *gedp, int argc, const char *argv[])
{
    point_t center;
    static const char *usage = "[-v] | [x y z] | object";

    GED_CHECK_VIEW(gedp, BRLCAD_ERROR);
    GED_CHECK_ARGC_GT_0(gedp, argc, BRLCAD_ERROR);

    /* initialize result */
    bu_vls_trunc(gedp->ged_result_str, 0);

    struct ged_camera cam;
    if (argc == 1 || (argc == 2 && BU_STR_EQUAL(argv[1], "-v"))) {
	if (ged_camera_exec(gedp, &cam, GED_CAMERA_READ) != BRLCAD_OK)
	    return BRLCAD_ERROR;
	if (gedp->dbip)
	    VSCALE(cam.center, cam.center, gedp->dbip->dbi_base2local);
	if (argc == 1) {
	    bn_encode_vect(gedp->ged_result_str, cam.center, 1);
	} else {
	    std::ostringstream ss;
	    ss << std::fixed << std::setprecision(std::numeric_limits<fastf_t>::max_digits10)
	       << cam.center[X] << " " << cam.center[Y] << " " << cam.center[Z];
	    bu_vls_printf(gedp->ged_result_str, "%s", ss.str().c_str());
	}
	return BRLCAD_OK;
    }

    if (argc != 2 && argc != 4) {
	bu_vls_printf(gedp->ged_result_str, "Usage: %s %s", argv[0], usage);
	return BRLCAD_ERROR;
    }

    /* set view center */
    if (argc == 2) {
	bool success = bn_decode_vect(center, argv[1]) == 3;
	if (!success) {
	    std::string triple(argv[1]);
	    for (char &c : triple)
		if (c == ',' || c == ':')
		    c = ' ';
	    std::istringstream values(triple);
	    char extra;
	    success = (values >> center[X] >> center[Y] >> center[Z]) && !(values >> extra);
	}
	if (!success && gedp->dbip) {
	    /* Not a coordinate triple; try resolving argv[1] as an object
	     * name and recenter on the midpoint of its bounding box.  This
	     * mirrors the bounds machinery used by the ocenter command.
	     */
	    struct _ged_trace_data gtd;
	    struct directory *dp;
	    point_t rpp_min, rpp_max;

	    if (_ged_get_obj_bounds2(gedp, 1, &argv[1], &gtd, rpp_min, rpp_max) & BRLCAD_ERROR)
		return BRLCAD_ERROR;

	    dp = gtd.gtd_obj[gtd.gtd_objpos-1];
	    if (!(dp->d_flags & RT_DIR_SOLID)) {
		if (rt_obj_bounds(gedp->ged_result_str, gedp->dbip, 1, &argv[1], 1, rpp_min, rpp_max) == BRLCAD_ERROR)
		    return BRLCAD_ERROR;
	    }

	    // Database bounds are already in base units.
	    VADD2SCALE(cam.center, rpp_min, rpp_max, 0.5);
	    return ged_camera_exec(gedp, &cam, GED_CAMERA_CENTER);
	}
	if (!success) {
	    bu_vls_printf(gedp->ged_result_str, "Usage: %s %s", argv[0], usage);
	    return BRLCAD_ERROR;
	}
    } else {
	double scan[3];

	if (sscanf(argv[1], "%lf", &scan[X]) != 1) {
	    bu_vls_printf(gedp->ged_result_str, "ged_center: bad X value - %s\n", argv[1]);
	    return BRLCAD_ERROR;
	}

	if (sscanf(argv[2], "%lf", &scan[Y]) != 1) {
	    bu_vls_printf(gedp->ged_result_str, "ged_center: bad Y value - %s\n", argv[2]);
	    return BRLCAD_ERROR;
	}

	if (sscanf(argv[3], "%lf", &scan[Z]) != 1) {
	    bu_vls_printf(gedp->ged_result_str, "ged_center: bad Z value - %s\n", argv[3]);
	    return BRLCAD_ERROR;
	}

	/* convert from double to fastf_t */
	VMOVE(center, scan);
    }

    if (gedp->dbip)
	VSCALE(center, center, gedp->dbip->dbi_local2base);
    VMOVE(cam.center, center);
    return ged_camera_exec(gedp, &cam, GED_CAMERA_CENTER);
}


// Local Variables:
// tab-width: 8
// mode: C++
// c-basic-offset: 4
// indent-tabs-mode: t
// c-file-style: "stroustrup"
// End:
// ex: shiftwidth=4 tabstop=8

