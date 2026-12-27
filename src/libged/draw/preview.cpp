/*                       P R E V I E W . C P P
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
/** @file libged/preview.cpp
 *
 * The preview command.
 *
 */

#include "common.h"

#include <stdlib.h>
#include <ctype.h>
#include <string.h>
#include <time.h>
#include "bsocket.h"

#include "bu/cmd.h"
#include "bu/getopt.h"

#include "../ged_private.h"
extern "C" {
#include "./ged_draw.h"
}

struct ged_preview_state {
    struct bv_vlblock *eye_path = nullptr;
    double delay = 0;
    int mode = 1; // wireframe
    int first = 0;
    int last = 0;
    int current = 0;
    bool redraw = false;
    char **paths = nullptr;
    int path_count = 0;

    bool selected() const
    {
	return current >= first && (!last || current <= last);
    }
};

static int
ged_cm_anim(struct ged *gedp, ged_view_frame *frame, const int argc, const char **argv)
{

    if (gedp->dbip == DBI_NULL)
	return 0;

    if (db_parse_anim(gedp->dbip, argc, (const char **)argv) < 0) {
	bu_vls_printf(gedp->ged_result_str, "cm_anim:  %s %s failed\n", argv[1], argv[2]);
	return -1;		/* BAD */
    }

    frame->preview->redraw = true;

    return 0;
}


static int
ged_cm_clean(struct ged *gedp, ged_view_frame *frame, const int UNUSED(argc), const char **UNUSED(argv))
{
    if (gedp->dbip == DBI_NULL)
	return 0;

    /* Free animation structures */
    db_free_anim(gedp->dbip);

    frame->preview->redraw = false;
    return 0;
}


static int
ged_cm_end(struct ged *gedp, ged_view_frame *frame, const int UNUSED(argc), const char **UNUSED(argv))
{
    auto &preview = *frame->preview;
    if (_ged_cm_end(gedp, frame, 0, nullptr) != BRLCAD_OK)
	return -1;
    if (!preview.selected())
	return 0;

    if (ged_camera_exec(gedp, &frame->camera, GED_CAMERA_SIZE | GED_CAMERA_ROTATION | GED_CAMERA_CENTER) != BRLCAD_OK)
	return -1;

    if (preview.eye_path) {
	// The two orientation marks are view vectors based at the eye.
	struct bu_list *vhead = &preview.eye_path->head[0];
	const int op = BU_LIST_IS_EMPTY(vhead) ? BV_VLIST_LINE_MOVE : BV_VLIST_LINE_DRAW;
	BV_ADD_VLIST(&rt_vlfree, vhead, frame->eye, op);
	ged_camera cam;
	if (ged_camera_exec(gedp, &cam, GED_CAMERA_READ) != BRLCAD_OK)
	    return -1;
	constexpr double mark_length = 0.05;
	for (int axis : {X, Y}) {
	    vect_t mark = VINIT_ZERO;
	    mark[axis] = mark_length;
	    point_t tip;
	    MAT4X3VEC(tip, cam.view2model, mark);
	    VADD2(tip, tip, frame->eye);
	    BV_ADD_VLIST(&rt_vlfree, vhead, tip, BV_VLIST_LINE_DRAW);
	    BV_ADD_VLIST(&rt_vlfree, vhead, frame->eye, BV_VLIST_LINE_MOVE);
	}
    }

    if (preview.redraw) {
	if (gedp->new_cmd_forms) {
	    if (ged_restore_scene_paths(gedp, preview.paths, preview.path_count) != BRLCAD_OK)
		return -1;
	} else {
	    const char *av[] = {"zap"};
	    if (ged_exec_zap(gedp, 1, av) != BRLCAD_OK)
		return -1;
	    _ged_drawtrees(gedp, preview.path_count, (const char **)preview.paths,
		    preview.mode, (struct _ged_client_data *)0);
	}
    }

    ged_refresh_cb(gedp);

    if (preview.delay > 0) {
	struct timeval tv;
	fd_set readfds;

	FD_ZERO(&readfds);
	FD_SET(fileno(stdin), &readfds);
	tv.tv_sec = (long)preview.delay;
	tv.tv_usec = (long)((preview.delay - tv.tv_sec) * 1000000);
	select(fileno(stdin)+1, &readfds, (fd_set *)0, (fd_set *)0, &tv);
    }

    return 0;
}


static int
ged_cm_multiview(struct ged *UNUSED(gedp), ged_view_frame *UNUSED(frame), const int UNUSED(argc), const char **UNUSED(argv))
{
    return -1;
}


static int
ged_cm_start(struct ged *UNUSED(gedp), ged_view_frame *frame, const int argc, const char **argv)
{
    if (argc < 2)
	return -1;
    frame->preview->current = atoi(argv[1]);
    frame->preview->redraw = false;

    return 0;
}


static int
ged_cm_tree(struct ged *UNUSED(gedp), ged_view_frame *frame, const int argc, const char **argv)
{
    auto &preview = *frame->preview;
    bu_argv_free(preview.path_count, preview.paths);
    preview.path_count = argc - 1;
    preview.paths = bu_argv_dup(preview.path_count, argv + 1);
    preview.redraw = true;

    return 0;
}


static const struct ged_command_tab ged_preview_cmdtab[] = {
    {"start", "frame number", "start a new frame",
	ged_cm_start,	2, 2},
    {"viewsize", "size in mm", "set view size",
	_ged_cm_vsize,	2, 2},
    {"eye_pt", "xyz of eye", "set eye point",
	_ged_cm_eyept,	4, 4},
    {"lookat_pt", "x y z [yflip]", "set eye look direction, in X-Y plane",
	_ged_cm_lookat_pt,	4, 5},
    {"orientation", "quaternion", "set view direction from quaternion",
	_ged_cm_orientation,	5, 5},
    {"viewrot", "4x4 matrix", "set view direction from matrix",
	_ged_cm_vrot,	17, 17},
    {"end", 	"", "end of frame setup, begin raytrace",
	ged_cm_end,		1, 1},
    {"multiview", "", "produce stock set of views",
	ged_cm_multiview,	1, 1},
    {"anim", 	"path type args", "specify articulation animation",
	ged_cm_anim,	4, 999},
    {"tree", 	"treetop(s)", "specify alternate list of tree tops",
	ged_cm_tree,	1, 999},
    {"clean", "", "clean articulation from previous frame",
	ged_cm_clean,	1, 1},
    {"set", 	"", "show or set parameters",
	_ged_cm_set,		1, 999},
    {"ae", "azim elev", "specify view as azim and elev, in degrees",
	_ged_cm_null,		3, 3},
    {"opt", "-flags", "set flags, like on command line",
	_ged_cm_null,		2, 999},
    {(char *)0, (char *)0, (char *)0,
	0,		0, 0}	/* END */
};


enum class FrameResult { Ready, Done, Error };

static FrameResult
load_frame(struct ged *gedp, ged_view_frame *frame, FILE *fp)
{
    frame->complete = 0;
    while (char *cmd = rt_read_cmd(fp)) {
	int ret = ged_do_cmd(gedp, frame, cmd, ged_preview_cmdtab);
	if (ret != BRLCAD_OK)
	    bu_vls_printf(gedp->ged_result_str, "command failed: %s\n", cmd);
	bu_free(cmd, "preview cmd");
	if (ret != BRLCAD_OK)
	    return FrameResult::Error;
	if (frame->complete && frame->preview->selected())
	    return FrameResult::Ready;
    }
    return ferror(fp) ? FrameResult::Error : FrameResult::Done;
}


/* Preview an RT animation script using its native command syntax. */
int
ged_preview_core(struct ged *gedp, int argc, const char *argv[])
{
    static const char *usage = "[-v] [-e] [-o image_name.ext]  [-d sec_delay] [-D start frame] [-K last frame] rt_script_file";

    FILE *fp;
    int c;
    vect_t temp;
    struct bu_vls extension = BU_VLS_INIT_ZERO;
    struct bu_vls name = BU_VLS_INIT_ZERO;
    const char *dot;
    ged_view_frame frame = {};
    int ret = BRLCAD_OK;

    GED_CHECK_DATABASE_OPEN(gedp, BRLCAD_ERROR);
    GED_CHECK_DRAWABLE(gedp, BRLCAD_ERROR);
    GED_CHECK_VIEW(gedp, BRLCAD_ERROR);

    /* initialize result */
    bu_vls_trunc(gedp->ged_result_str, 0);

    /* must be wanting help */
    if (argc == 1) {
	bu_vls_printf(gedp->ged_result_str, "Usage: %s %s", argv[0], usage);
	return GED_HELP;
    }

    if (argc < 2) {
	bu_vls_printf(gedp->ged_result_str, "Usage: %s %s", argv[0], usage);
	return BRLCAD_ERROR;
    }

    ged_preview_state preview;
    frame.preview = &preview;
    bool draw_eye_path = false;
    const char *image_name = nullptr;

    /* Parse options */
    bu_optind = 1;			/* re-init bu_getopt() */
    while ((c=bu_getopt(argc, (char * const *)argv, "d:evD:K:o:")) != -1) {
	switch (c) {
	    case 'd':
		preview.delay = atof(bu_optarg);
		break;
	    case 'D':
		preview.first = atof(bu_optarg);
		break;
	    case 'e':
		draw_eye_path = true;
		break;
	    case 'K':
		preview.last = atof(bu_optarg);
		break;
	    case 'o':
		image_name = bu_optarg;
		break;
	    case 'v':
		preview.mode = 3;	/* Like "ev" */
		break;
	    default: {
			 bu_vls_printf(gedp->ged_result_str, "option '%c' unknown\n", c);
			 bu_vls_printf(gedp->ged_result_str, "        -d#     inter-frame delay\n");
			 bu_vls_printf(gedp->ged_result_str, "        -e      overlay plot of eye path\n");
			 bu_vls_printf(gedp->ged_result_str, "        -v      polygon rendering (visual)\n");
			 bu_vls_printf(gedp->ged_result_str, "        -D#     desired starting frame\n");
			 bu_vls_printf(gedp->ged_result_str, "        -K#     final frame\n");
			 bu_vls_printf(gedp->ged_result_str, "        -o image_name.ext     output frame to file typed by extension(defaults to PIX)\n");
			 return BRLCAD_ERROR;
		     }

		     break;
	}
    }
    argc -= bu_optind-1;
    argv += bu_optind-1;

    if (argc != 2) {
	bu_vls_printf(gedp->ged_result_str, "Usage: %s %s", argv[0], usage);
	return BRLCAD_ERROR;
    }
    if (ged_camera_exec(gedp, &frame.camera, GED_CAMERA_READ) != BRLCAD_OK)
	return BRLCAD_ERROR;
    if (gedp->i->i->scene_factory && (draw_eye_path || image_name)) {
	bu_vls_printf(gedp->ged_result_str, "Preview eye paths and screenshots require a classic display");
	return BRLCAD_ERROR;
    }
    fp = fopen(argv[1], "r");
    if (fp == NULL) {
	perror(argv[1]);
	return BRLCAD_ERROR;
    }

    const size_t capacity = ged_who_argc(gedp) + 1;
    preview.paths = (char **)bu_calloc(capacity, sizeof(char *), "preview paths");
    preview.path_count = ged_who_argv(gedp, preview.paths, (const char **)(preview.paths + capacity));
    bu_vls_printf(gedp->ged_result_str, "tree");
    for (int i = 0; i < preview.path_count; ++i)
	bu_vls_printf(gedp->ged_result_str, " %s", preview.paths[i]);
    bu_vls_printf(gedp->ged_result_str, "\n");

    if (draw_eye_path)
	preview.eye_path = bv_vlblock_init(&rt_vlfree, 32);

    bu_vls_printf(gedp->ged_result_str, "eyepoint at (0, 0, 1) viewspace\n");

    VSET(temp, 0.0, 0.0, 1.0);
    MAT4X3PNT(frame.eye, frame.camera.view2model, temp);

    if (image_name) {
	/* parse file name and possible extension */
	if ((dot = strrchr(image_name, '.')) != (char *) NULL) {
	    bu_vls_strncpy(&name, image_name, dot - image_name);
	    bu_vls_strcpy(&extension, dot);
	} else {
	    bu_vls_strcpy(&extension, "");
	    bu_vls_strcpy(&name, image_name);
	}
    }
    FrameResult status;
    while ((status = load_frame(gedp, &frame, fp)) == FrameResult::Ready) {
	if (image_name) {
	    struct bu_vls fullname = BU_VLS_INIT_ZERO;
	    const char *screengrab_args[2] = {"screengrab", NULL};
	    bu_vls_sprintf(&fullname, "%s%05d%s", bu_vls_cstr(&name),
		    preview.current, bu_vls_cstr(&extension));
	    screengrab_args[1] = bu_vls_cstr(&fullname);
	    int screengrab_ret = ged_exec(gedp, 2, screengrab_args);
	    if (screengrab_ret != BRLCAD_OK) {
		if (screengrab_ret & GED_UNKNOWN) {
		    bu_vls_printf(gedp->ged_result_str,
			    "\npreview: image output requires the screengrab command from the ged-dm plugin\n");
		} else {
		    bu_vls_printf(gedp->ged_result_str,
			    "\npreview: screengrab failed while writing %s\n",
			    bu_vls_cstr(&fullname));
		}
		ret = screengrab_ret;
		bu_vls_free(&fullname);
		break;
	    }

	    bu_vls_free(&fullname);
	}
    }

    if (status == FrameResult::Error)
	ret = BRLCAD_ERROR;

    if (image_name) {
	bu_vls_free(&name);
	bu_vls_free(&extension);
    }

    fclose(fp);
    fp = NULL;

    if (preview.eye_path) {
	if (gedp->new_cmd_forms) {
	    struct bview *view = gedp->ged_gvp;
	    bv_vlblock_obj(preview.eye_path, view, "preview::eye_path");
	} else {
	    _ged_cvt_vlblock_to_solids(gedp, preview.eye_path, "EYE_PATH", 0);
	}
    }

    if (preview.eye_path)
	bv_vlblock_free(preview.eye_path);
    db_free_anim(gedp->dbip);	/* Forget any anim commands */

    bu_argv_free(preview.path_count, preview.paths);
    return ret;
}


// Local Variables:
// tab-width: 8
// mode: C++
// c-basic-offset: 4
// indent-tabs-mode: t
// c-file-style: "stroustrup"
// End:
// ex: shiftwidth=4 tabstop=8 cino=N-s
