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

#include "bg/line_layer.h"
#include "bv.h"
#include "ged/draw.h"

#include "../ged_private.h"
extern "C" {
#include "./ged_draw.h"
}

struct preview_line_data {
    point_t *points;
    int *cmds;
    size_t count;
    size_t capacity;
};
static struct preview_line_data preview_eye_path;
static double preview_delay;
static int preview_mode;
static int preview_desiredframe;
static int preview_finalframe;
static int preview_currentframe;
static int preview_tree_walk_needed;
static int draw_eye_path;
static char *image_name = NULL;

static int
preview_line_append(struct preview_line_data *lines, const point_t pt, int cmd)
{
    if (!lines)
	return 0;

    if (lines->count + 1 > lines->capacity) {
	size_t ncap = lines->capacity ? lines->capacity * 2 : 64;
	lines->points = (point_t *)bu_realloc(lines->points,
		ncap * sizeof(point_t), "preview eye path points");
	lines->cmds = (int *)bu_realloc(lines->cmds,
		ncap * sizeof(int), "preview eye path commands");
	lines->capacity = ncap;
    }

    VMOVE(lines->points[lines->count], pt);
    lines->cmds[lines->count] = cmd;
    lines->count++;
    return 1;
}

static void
preview_lines_free(struct preview_line_data *lines)
{
    if (!lines)
	return;

    if (lines->points)
	bu_free(lines->points, "preview eye path points");
    if (lines->cmds)
	bu_free(lines->cmds, "preview eye path commands");
    lines->points = NULL;
    lines->cmds = NULL;
    lines->count = 0;
    lines->capacity = 0;
}


static int
preview_draw_mode_to_ged_mode(int mode)
{
    return (mode == _GED_DRAW_NMG_POLY) ? GED_DRAW_MODE_EVAL_WIRE :
	GED_DRAW_MODE_WIRE;
}


static int
preview_draw_paths(struct ged *gedp, struct ged_view_context *view_ctx, int path_count,
		   const char **paths)
{
    if (!gedp || !view_ctx || path_count <= 0 || !paths)
	return BRLCAD_OK;

    struct ged_scene_draw_request request;
    ged_scene_draw_request_init(&request);
    request.view = view_ctx;
    request.paths = paths;
    request.path_count = (size_t)path_count;
    request.style.draw_mode = (enum ged_scene_draw_mode)
	preview_draw_mode_to_ged_mode(preview_mode);
    request.realization.mode = GED_SCENE_REALIZE_EAGER;

    return ged_scene_draw(gedp, &request, NULL) == GED_SCENE_OK ?
	BRLCAD_OK : BRLCAD_ERROR;
}


/* FIXME: this shouldn't exist as a static array and doesn't even seem
 * to be necessary.  gd_rt_cmd points into it as an argv, but the
 * elements can probably be dup'd strings and released by the caller.
 */
#define MAXARGS 9000
static char rt_cmd_storage[MAXARGS*9];


int
ged_cm_anim(struct ged *gedp, vect_t *UNUSED(v), mat_t *UNUSED(m), const int argc, const char **argv)
{

    if (gedp->dbip == DBI_NULL)
	return 0;

    if (db_parse_anim(gedp->dbip, argc, (const char **)argv) < 0) {
	bu_vls_printf(gedp->ged_result_str, "cm_anim:  %s %s failed\n", argv[1], argv[2]);
	return -1;		/* BAD */
    }

    preview_tree_walk_needed = 1;

    return 0;
}


int
ged_cm_clean(struct ged *gedp, vect_t *UNUSED(v), mat_t *UNUSED(m), const int UNUSED(argc), const char **UNUSED(argv))
{
    if (gedp->dbip == DBI_NULL)
	return 0;

    /*f_zap(NULL, interp, 0, (char **)0);*/

    /* Free animation structures */
    db_free_anim(gedp->dbip);

    preview_tree_walk_needed = 0;
    return 0;
}


int
ged_cm_end(struct ged *gedp, vect_t *v, mat_t *m, const int UNUSED(argc), const char **UNUSED(argv))
{
    vect_t xlate;
    vect_t new_cent;
    vect_t xv, yv;			/* view x, y */
    vect_t xm, ym;			/* model x, y */

    /* Only display the frames the user is interested in */
    if (preview_currentframe < preview_desiredframe) return 0;
    if (preview_finalframe && preview_currentframe > preview_finalframe) return 0;
    struct ged_view_context *view_ctx = ged_view_active_ctx(gedp);
    if (!view_ctx)
	return -1;

    /* Record eye path as a polyline.  Move, then draws */
    if (draw_eye_path) {
	int cmd = preview_eye_path.count ? BG_GEOMETRY_LINE_DRAW : BG_GEOMETRY_LINE_MOVE;
	(void)preview_line_append(&preview_eye_path, (*v), cmd);
    }

    /* First step:  put eye at view center (view 0, 0, 0) */
    struct bv *view = bv_context_view((struct bv_context *)view_ctx);
    bv_rotation_set(view, (*m));
    bv_center_set(view, (*v));
    ged_view_context_update(view_ctx);
    mat_t view2model;
    bv_view2model_get(view2model, view);

    /*
     * Compute camera orientation notch to right (+X) and up (+Y)
     * Done here, with eye in center of view.
     */
    VSET(xv, 0.05, 0.0, 0.0);
    VSET(yv, 0.0, 0.05, 0.0);
    MAT4X3PNT(xm, view2model, xv);
    MAT4X3PNT(ym, view2model, yv);
    if (draw_eye_path) {
	(void)preview_line_append(&preview_eye_path, xm, BG_GEOMETRY_LINE_DRAW);
	(void)preview_line_append(&preview_eye_path, (*v), BG_GEOMETRY_LINE_MOVE);
	(void)preview_line_append(&preview_eye_path, ym, BG_GEOMETRY_LINE_DRAW);
	(void)preview_line_append(&preview_eye_path, (*v), BG_GEOMETRY_LINE_MOVE);
    }

    /* Second step:  put eye at view 0, 0, 1.
     * For eye to be at 0, 0, 1, the old 0, 0, -1 needs to become 0, 0, 0.
    */
    VSET(xlate, 0.0, 0.0, -1.0);	/* correction factor */
    MAT4X3PNT(new_cent, view2model, xlate);
    bv_center_set(view, new_cent);
    ged_view_context_update(view_ctx);

    /* If new treewalk is needed, get new objects into view. */
    if (preview_tree_walk_needed) {
	const char *av[1] = {"zap"};
	(void)ged_exec_zap(gedp, 1, av);

	int *gd_rt_cmd_len = (int *)BU_PTBL_GET(&gedp->ged_uptrs, 0);
	char ***gd_rt_cmd = (char ***)BU_PTBL_GET(&gedp->ged_uptrs, 1);
	if (preview_draw_paths(gedp, view_ctx, *gd_rt_cmd_len,
		(const char **)&((*gd_rt_cmd)[1])) != BRLCAD_OK)
	    return -1;
    }

    ged_refresh_cb(gedp);

    if (preview_delay > 0) {
	struct timeval tv;
	fd_set readfds;

	FD_ZERO(&readfds);
	FD_SET(fileno(stdin), &readfds);
	tv.tv_sec = (long)preview_delay;
	tv.tv_usec = (long)((preview_delay - tv.tv_sec) * 1000000);
	select(fileno(stdin)+1, &readfds, (fd_set *)0, (fd_set *)0, &tv);
    }

    return 0;
}


int
ged_cm_multiview(struct ged *UNUSED(gedp), vect_t *UNUSED(v), mat_t *UNUSED(m), const int UNUSED(argc), const char **UNUSED(argv))
{
    return -1;
}


int
ged_cm_start(struct ged *UNUSED(gedp), vect_t *UNUSED(v), mat_t *UNUSED(m), const int argc, const char **argv)
{
    if (argc < 2)
	return -1;
    preview_currentframe = atoi(argv[1]);
    preview_tree_walk_needed = 0;

    return 0;
}


int
ged_cm_tree(struct ged *gedp, vect_t *UNUSED(v), mat_t *UNUSED(m), const int argc, const char **argv)
{
    int i = 1;
    char *cp = rt_cmd_storage;
    int *gd_rt_cmd_len = (int *)BU_PTBL_GET(&gedp->ged_uptrs, 0);
    char ***gd_rt_cmd = (char ***)BU_PTBL_GET(&gedp->ged_uptrs, 1);

    for (i = 1;  i < argc && i < MAXARGS; i++) {
	bu_strlcpy(cp, argv[i], MAXARGS*9);
	(*gd_rt_cmd)[i] = cp;
	cp += strlen(cp) + 1;
    }

    (*gd_rt_cmd)[i] = (char *)0;
    (*gd_rt_cmd_len) = i-1;

    preview_tree_walk_needed = 1;

    return 0;
}


struct ged_command_tab ged_preview_cmdtab[] = {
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


static int
_loadframe(struct ged *gedp, vect_t *v, mat_t *m, FILE *fp)
{
    char *cmd;

    int end = 0;
    while (!end && ((cmd = rt_read_cmd(fp)) != NULL)) {
	/* Hack to prevent running framedone scripts prematurely */
	if (cmd[0] == '!') {
	    if (preview_currentframe < preview_desiredframe ||
		    (preview_finalframe && preview_currentframe > preview_finalframe)) {
		bu_free((void *)cmd, "preview ! cmd");
		continue;
	    }
	}

	if (cmd[0] == 'e' && bu_strncmp(cmd, "end", 3) == 0) {
	    end = 1;
	}

	if (ged_do_cmd(gedp, v, m, cmd, ged_preview_cmdtab) < 0)
	    bu_vls_printf(gedp->ged_result_str, "command failed: %s\n", cmd);
	bu_free((void *)cmd, "preview cmd");
    }

    if (end) {
	return BRLCAD_OK; /* possible more frames */
    }
    return BRLCAD_ERROR; /* end of frames */
}


/**
 * Preview a new style RT animation script.
 * Note that the RT command parser code is used, rather than the
 * MGED command parser, because of the differences in format.
 * The RT parser expects command handlers of the form "ged_cm_xxx()",
 * and all communications are done via global variables.
 *
 * For the moment, the only preview mode is the normal one,
 * moving the eyepoint as directed.
 * However, as a bonus, the eye path is left behind as a vector plot.
 */
int
ged_preview_core(struct ged *gedp, int argc, const char *argv[])
{
    static const char *usage = "[-v] [-e] [-o image_name.ext]  [-d sec_delay] [-D start frame] [-K last frame] rt_script_file";

    FILE *fp;
    int c;
    vect_t temp;
    char **vp;
    size_t args = 0;
    struct bu_vls extension = BU_VLS_INIT_ZERO;
    struct bu_vls name = BU_VLS_INIT_ZERO;
    char *dot;
    vect_t *ged_eye_model = &gedp->i->i->ged_eye_model;
    mat_t *ged_viewrot = &gedp->i->i->ged_viewrot;
    char **gd_rt_cmd = NULL;
    int gd_rt_cmd_len = 0;
    int ret = BRLCAD_OK;

    GED_CHECK_DATABASE_OPEN(gedp, BRLCAD_ERROR);
    GED_CHECK_DRAWABLE(gedp, BRLCAD_ERROR);
    GED_CHECK_VIEW(gedp, BRLCAD_ERROR);
    struct ged_view_context *view_ctx = ged_view_active_ctx(gedp);
    if (!view_ctx)
	return BRLCAD_ERROR;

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

    preview_delay = 0;			/* Full speed, by default */
    preview_mode = 1;			/* wireframe drawing */
    preview_desiredframe = 0;
    preview_finalframe = 0;
    draw_eye_path = 0;
    image_name = NULL;

    /* Parse options */
    bu_optind = 1;			/* re-init bu_getopt() */
    while ((c=bu_getopt(argc, (char * const *)argv, "d:evD:K:o:")) != -1) {
	switch (c) {
	    case 'd':
		preview_delay = atof(bu_optarg);
		break;
	    case 'D':
		preview_desiredframe = atof(bu_optarg);
		break;
	    case 'e':
		draw_eye_path = 1;
		break;
	    case 'K':
		preview_finalframe = atof(bu_optarg);
		break;
	    case 'o':
		image_name = bu_optarg;
		break;
	    case 'v':
		preview_mode = 3;	/* Like "ev" */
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

    fp = fopen(argv[1], "r");
    if (fp == NULL) {
	perror(argv[1]);
	return BRLCAD_ERROR;
    }

    args = argc + 2 + ged_who_argc(gedp);
    gd_rt_cmd = (char **)bu_calloc(args, sizeof(char *), "alloc gd_rt_cmd");
    vp = &gd_rt_cmd[0];
    *vp++ = bu_strdup("tree");

    /* Build list of top-level objects in view, in gd_rt_cmd[] */
    gd_rt_cmd_len = ged_who_argv(gedp, vp, (const char **)&gd_rt_cmd[args]);
    /* Print out the command we are about to run */
    vp = &gd_rt_cmd[0];
    while ((vp != NULL) && (*vp))
	bu_vls_printf(gedp->ged_result_str, "%s ", *vp++);

    bu_vls_printf(gedp->ged_result_str, "\n");

    preview_lines_free(&preview_eye_path);

    bu_vls_printf(gedp->ged_result_str, "eyepoint at (0, 0, 1) viewspace\n");

    /* Assign the rt command and length pointers to the ged user pointer
     * container */
    struct bu_ptbl ged_tmp_uptrs = BU_PTBL_INIT_ZERO;
    bu_ptbl_cat(&ged_tmp_uptrs, &gedp->ged_uptrs);
    bu_ptbl_reset(&gedp->ged_uptrs);
    bu_ptbl_ins(&gedp->ged_uptrs, (long *)&gd_rt_cmd_len);
    bu_ptbl_ins(&gedp->ged_uptrs, (long *)&gd_rt_cmd);

    /*
     * Initialize the view to the current one provided by the ged
     * structure in case a view specification is never given.
     */
    bv_rotation_get(*ged_viewrot,
	    bv_context_view_const((const struct bv_context *)view_ctx));
    VSET(temp, 0.0, 0.0, 1.0);
    mat_t view2model;
    bv_view2model_get(view2model,
	    bv_context_view_const((const struct bv_context *)view_ctx));
    MAT4X3PNT(*ged_eye_model, view2model, temp);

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
    while (_loadframe(gedp, ged_eye_model, ged_viewrot, fp) == BRLCAD_OK) {
	if (image_name) {
	    struct bu_vls fullname = BU_VLS_INIT_ZERO;
	    const char *screengrab_args[2] = {"screengrab", NULL};
	    bu_vls_sprintf(&fullname, "%s%05d%s", bu_vls_cstr(&name),
		    preview_currentframe, bu_vls_cstr(&extension));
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

    if (image_name) {
	bu_vls_free(&name);
	bu_vls_free(&extension);
    }

    fclose(fp);
    fp = NULL;

    if (draw_eye_path) {
	struct ged_view_feature_style style =
	    ged_view_feature_style_default();
	style.color_valid = 1;
	VSET(style.color, 255, 255, 0);
	(void)_ged_view_feature_batch_publish_line_set(gedp,
		"preview::eye_path",
		(const point_t *)preview_eye_path.points,
		preview_eye_path.cmds,
		preview_eye_path.count,
		&style,
		"preview",
		"command-result",
		"preview::eye_path",
		"eye-path",
		0);
    }

    preview_lines_free(&preview_eye_path);
    db_free_anim(gedp->dbip);	/* Forget any anim commands */

    // Restore app ged_uptrs
    bu_ptbl_reset(&gedp->ged_uptrs);
    bu_ptbl_cat(&gedp->ged_uptrs, &ged_tmp_uptrs);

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
