/*                   V I E W _ R E C T . C P P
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

#include "common.h"

#include "bu/app.h"
#include "bu/log.h"
#include "bv.h"
#include "ged.h"


static int
run(struct ged *gedp, int argc, const char **argv)
{
    int ret = ged_exec(gedp, argc, argv);
    if (ret != BRLCAD_OK)
	bu_log("%s failed: %s\n", argv[0], bu_vls_cstr(gedp->ged_result_str));
    return ret;
}


int
main(int argc, char **argv)
{
    bu_setprogname(argv[0]);
    if (argc != 1)
	return 1;

    struct ged session;
    ged_init(&session);
    struct ged_view_context *vctx = ged_view_active_ctx(&session);
    struct bv *view = vctx ? bv_context_view(ged_view_context_bv(vctx)) : NULL;
    if (!view) {
	ged_free(&session);
	return 1;
    }

    const char *canvas[] = {"view", "rect", "canvas", "640", "480"};
    const char *pos[] = {"view", "rect", "pos", "160", "120"};
    const char *dim[] = {"view", "rect", "dim", "320", "240"};
    struct bv_interactive_rect_state rect;
    int result = 0;
    if (run(&session, 5, canvas) != BRLCAD_OK ||
	run(&session, 5, pos) != BRLCAD_OK ||
	run(&session, 5, dim) != BRLCAD_OK ||
	bv_interactive_rect_state_get(&rect, view) != 0 ||
	rect.pos[X] != 160 || rect.pos[Y] != 120 ||
	rect.dim[X] != 320 || rect.dim[Y] != 240 ||
	!EQUAL(rect.x, -0.5) || !EQUAL(rect.y, -0.375) ||
	!EQUAL(rect.width, 1.0) || !EQUAL(rect.height, 0.75)) {
	bu_log("pixel-to-view rectangle synchronization failed: %s\n",
	    bu_vls_cstr(session.ged_result_str));
	result = 1;
    }

    const char *x[] = {"view", "rect", "x", "0.25"};
    const char *y[] = {"view", "rect", "y", "-0.25"};
    const char *width[] = {"view", "rect", "width", "0.5"};
    const char *height[] = {"view", "rect", "height", "0.25"};
    if (run(&session, 4, x) != BRLCAD_OK || run(&session, 4, y) != BRLCAD_OK ||
	run(&session, 4, width) != BRLCAD_OK || run(&session, 4, height) != BRLCAD_OK ||
	bv_interactive_rect_state_get(&rect, view) != 0 ||
	rect.pos[X] != 400 || rect.pos[Y] != 160 ||
	rect.dim[X] != 160 || rect.dim[Y] != 80) {
	bu_log("view-to-pixel rectangle synchronization failed: %s\n",
	    bu_vls_cstr(session.ged_result_str));
	result = 1;
    }

    const fastf_t initial_size = view.gv_size;
    const char *zoom[] = {"view", "rect", "zoom"};
    if (run(&session, 3, zoom) != BRLCAD_OK || view.gv_size >= initial_size ||
	!EQUAL(view.gv_size, 2.0 * view.gv_scale) ||
	!NEAR_EQUAL(view.gv_isize * view.gv_size, 1.0, VUNITIZE_TOL)) {
	bu_log("rectangle zoom did not synchronize the view size: %s\n",
	    bu_vls_cstr(session.ged_result_str));
	result = 1;
    }

    const char *irect[] = {"view", "faceplate", "irect", "1"};
    const char *legacy[] = {"rect", "lstyle", "dashed"};
    if (run(&session, 4, irect) != BRLCAD_OK ||
	bv_interactive_rect_state_get(&rect, view) != 0 || !rect.draw ||
	run(&session, 3, legacy) != BRLCAD_OK ||
	bv_interactive_rect_state_get(&rect, view) != 0 || !rect.line_style) {
	bu_log("rectangle compatibility adapter failed: %s\n",
	    bu_vls_cstr(session.ged_result_str));
	result = 1;
    }

    ged_free(&session);
    return result;
}


/*
 * Local Variables:
 * mode: C++
 * tab-width: 8
 * indent-tabs-mode: t
 * c-file-style: "stroustrup"
 * End:
 * ex: shiftwidth=4 tabstop=8
 */
