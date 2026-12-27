/*                    L O A D V I E W . C P P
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
/** @file libged/loadview.cpp
 *
 * The loadview command.
 *
 */

#include "common.h"

#include <cmath>
#include <memory>
#include <string>
#include <vector>
#include <stdlib.h>
#include <ctype.h>
#include <string.h>

#include "ged/db_index.h"
#include "ged/scene.h"
#include "../ged_private.h"
extern "C" {
#include "./ged_draw.h"
}

static bool
read_numbers(fastf_t *values, int count, const char **argv)
{
    for (int i = 0; i < count; ++i)
	if (bu_opt_fastf_t(nullptr, 1, &argv[i], &values[i]) != 1 || !std::isfinite(values[i]))
	    return false;
    return true;
}

int
_ged_cm_vsize(struct ged *UNUSED(gedp), ged_view_frame *frame, int argc, const char **argv)
{
    if (argc != 2 || !read_numbers(&frame->camera.size, 1, argv + 1) || frame->camera.size <= 0)
	return -1;
    return 0;
}

int
_ged_cm_eyept(struct ged *UNUSED(gedp), ged_view_frame *frame, int argc, const char **argv)
{
    return argc == 4 && read_numbers(frame->eye, 3, argv + 1) ? 0 : -1;
}

int
_ged_cm_lookat_pt(struct ged *gedp, ged_view_frame *frame, int argc, const char **argv)
{
    point_t pt;
    vect_t dir;
    if (argc < 4 || !read_numbers(pt, 3, argv + 1))
	return -1;
    VSUB2(dir, pt, frame->eye);
    if (VNEAR_ZERO(dir, VUNITIZE_TOL))
	return -1;
    VUNITIZE(dir);
    // bn_mat_fromto also handles directions parallel to the Z axis.
    const vect_t neg_z = {0.0, 0.0, -1.0};
    auto *writer = wdb_dbopen(gedp->dbip, RT_WDB_TYPE_DB_DEFAULT);
    bn_mat_fromto(frame->camera.rotation, dir, neg_z, &writer->wdb_tol);
    return 0;
}

int
_ged_cm_vrot(struct ged *UNUSED(gedp), ged_view_frame *frame, int argc, const char **argv)
{
    if (argc != 17 || !read_numbers(frame->camera.rotation, 16, argv + 1))
	return -1;
    return ZERO(bn_mat_det3(frame->camera.rotation)) || bn_mat_ck("viewrot", frame->camera.rotation) ? -1 : 0;
}

int
_ged_cm_orientation(struct ged *UNUSED(gedp), ged_view_frame *frame, int argc, const char **argv)
{
    quat_t quat;
    if (argc != 5 || !read_numbers(quat, 4, argv + 1))
	return -1;
    quat_quat2mat(frame->camera.rotation, quat);
    return 0;
}

int
_ged_cm_set(struct ged *UNUSED(gedp), ged_view_frame *UNUSED(frame), int UNUSED(argc), const char **UNUSED(argv))
{
    return -1;
}

int
_ged_cm_null(struct ged *UNUSED(gedp), ged_view_frame *UNUSED(frame), int UNUSED(argc), const char **UNUSED(argv))
{
    return 0;
}

int
_ged_cm_end(struct ged *UNUSED(gedp), ged_view_frame *frame, int UNUSED(argc), const char **UNUSED(argv))
{
    // RT stores both eye and view size in mm. Applying a local-unit eye
    // command here would convert the coordinates a second time.
    auto &cam = frame->camera;
    VJOIN1(cam.center, frame->eye, -0.5 * cam.size, cam.rotation + 8);
    frame->complete = 1;
    return 0;
}

static const struct ged_command_tab ged_loadview_cmdtab[] = {
    {"viewsize", "size in mm", "set view size",
	_ged_cm_vsize,	2, 2},
    {"eye_pt", "xyz of eye", "set eye point",
	_ged_cm_eyept,	4, 4},
    {"lookat_pt", "x y z [yflip]", "set eye look direction, in X-Y plane",
	_ged_cm_lookat_pt,	4, 5},
    {"viewrot", "4x4 matrix", "set view direction from matrix",
	_ged_cm_vrot,	17, 17},
    {"orientation", "quaternion", "set view direction from quaternion",
	_ged_cm_orientation,	5, 5},
    {"set", 	"", "show or set parameters",
	_ged_cm_set,		1, 999},

    /* begin unsupported commands (for view loading) */

    {"start", "frame number", "start a new frame",
	_ged_cm_null,	2, 2},
    {"clean", "", "clean articulation from previous frame",
	_ged_cm_null,	1, 1},
    {"end", 	"", "end of frame setup, begin raytrace",
	_ged_cm_end,		1, 1},

    /* not output, by default in saveview */

    {"multiview", "", "produce stock set of views",
	_ged_cm_null,	1, 1},
    {"anim", 	"path type args", "specify articulation animation",
	_ged_cm_null,	4, 999},
    {"tree", 	"treetop(s)", "specify alternate list of tree tops",
	_ged_cm_null,	1, 999},
    {"ae", "azim elev", "specify view as azim and elev, in degrees",
	_ged_cm_null,		3, 3},
    {"opt", "-flags", "set flags, like on command line",
	_ged_cm_null,		2, 999},

    /* this is a quick hack used for quietly parsing the EOF delimiter in the
     * script files.
     */
    {"EOF", "", "End of file delimiter",
	_ged_cm_null,		1, 1},

    /* XXX support for the ae command is not included, though it probably should */
    {(char *)0, (char *)0, (char *)0,
	0,		0, 0	/* END */}
};


int
ged_do_cmd(struct ged *gedp, ged_view_frame *frame, const char *ilp, const struct ged_command_tab *tp)
{
    int nwords;        /* number of words seen */
    char *cmd_args[MAXPATHLEN+1]; /* array of ptrs to args */
    char *lp;
    int retval;

    if (ilp[0] == '{') {
	int tcl_argc;
	const char **tcl_argv = nullptr;
	if (bu_argv_from_tcl_list(ilp, &tcl_argc, &tcl_argv) || tcl_argc != 1) {
	    bu_vls_printf(gedp->ged_result_str, "ged_do_cmd:  invalid input %s\n", ilp);
	    bu_free(tcl_argv, "script arguments");
	    return BRLCAD_ERROR;
	} else {
	    lp = bu_strdup(tcl_argv[0]);
	    bu_free(tcl_argv, "script arguments");
	}
    } else {
	lp = bu_strdup(ilp);
    }

    nwords = bu_argv_from_string(cmd_args, MAXPATHLEN, lp);
    if (nwords <= 0) {
	bu_free(lp, "ged_do_cmd lp");
	return BRLCAD_OK;
    }


    for (; tp->ct_cmd != (char *)0; tp++) {
	if (cmd_args[0][0] != tp->ct_cmd[0] ||
		/* length of "n" is not significant, just needs to be big
		 * enough
		 */
		bu_strncmp(cmd_args[0], tp->ct_cmd, MAXPATHLEN) != 0)
	    continue;
	if ((nwords >= tp->ct_min)
		&& ((tp->ct_max < 0) || (nwords <= tp->ct_max)))
	{
	    retval = tp->ct_func(gedp, frame, nwords, (const char **)cmd_args);
	    bu_free(lp, "ged_do_cmd lp");
	    return retval;
	}
	bu_vls_printf(gedp->ged_result_str, "ged_do_cmd Usage: %s %s\n\t%s\n",
		tp->ct_cmd, tp->ct_parms, tp->ct_comment);
	bu_free(lp, "ged_do_cmd lp");
	return BRLCAD_ERROR;
    }
    bu_vls_printf(gedp->ged_result_str, "ged_do_cmd(%s):  command not found\n", cmd_args[0]);
    bu_free(lp, "ged_do_cmd lp");
    return BRLCAD_ERROR;
}

int
ged_restore_scene_paths(struct ged *gedp, const char *const *paths, size_t count)
{
    // Reject missing paths before clearing the selected drawing scope.
    for (size_t i = 0; i < count; ++i) {
	if (!ged_db_index_path_exists(gedp, paths[i])) {
	    bu_vls_printf(gedp->ged_result_str, "Unable to load object: %s\n", paths[i]);
	    return BRLCAD_ERROR;
	}
    }

    ged_scene_clear_request clear;
    ged_scene_clear_request_init(&clear);
    clear.view = gedp->ged_gvp;
    clear.scope = GED_SCENE_CLEAR_VIEW;
    if (ged_scene_clear(gedp, &clear, nullptr) != GED_SCENE_OK)
	return BRLCAD_ERROR;
    if (!count)
	return BRLCAD_OK;

    ged_scene_draw_request draw;
    ged_scene_draw_request_init(&draw);
    draw.view = gedp->ged_gvp;
    draw.paths = paths;
    draw.path_count = count;
    return ged_scene_draw(gedp, &draw, nullptr) == GED_SCENE_OK ? BRLCAD_OK : BRLCAD_ERROR;
}

// Read the word quoting and line continuations emitted by saveview.
// The script is data. No shell expansions or commands are evaluated.
static bool
script_word(FILE *fp, std::string &word)
{
    bool quoted = false;
    word.clear();
    int c;
    while ((c = fgetc(fp)) != EOF) {
	if (c == '\'') {
	    quoted = !quoted;
	} else if (!quoted && c == '\\') {
	    c = fgetc(fp);
	    if (c == EOF)
		return false;
	    if (c != '\n')
		word += static_cast<char>(c);
	} else if (!quoted && isspace(c)) {
	    if (!word.empty())
		return true;
	} else {
	    word += static_cast<char>(c);
	}
    }
    return !quoted && !word.empty();
}

int
ged_loadview_core(struct ged *gedp, int argc, const char *argv[])
{
    GED_CHECK_DATABASE_OPEN(gedp, BRLCAD_ERROR);
    GED_CHECK_VIEW(gedp, BRLCAD_ERROR);
    GED_CHECK_ARGC_GT_0(gedp, argc, BRLCAD_ERROR);

    bu_vls_trunc(gedp->ged_result_str, 0);
    if (argc != 2) {
	bu_vls_printf(gedp->ged_result_str, "Usage: %s filename", argv[0]);
	return argc == 1 ? GED_HELP : BRLCAD_ERROR;
    }

    std::unique_ptr<FILE, int (*)(FILE *)> input(fopen(argv[1], "r"), fclose);
    if (!input) {
	bu_vls_printf(gedp->ged_result_str, "Cannot read view script %s", argv[1]);
	return BRLCAD_ERROR;
    }
    FILE *fp = input.get();
    ged_view_frame frame = {};
    if (ged_camera_exec(gedp, &frame.camera, GED_CAMERA_READ) != BRLCAD_OK)
	return BRLCAD_ERROR;
    frame.camera.perspective = 0.0;
    const point_t eye = {0.0, 0.0, 1.0};
    MAT4X3PNT(frame.eye, frame.camera.view2model, eye);

    std::string word;
    std::vector<std::string> objects;
    bool have_database = false;
    bool reading_paths = false;
    while (script_word(fp, word)) {
	if (word == "<<EOF")
	    break;
	if (word == "$*") {
	    if (!script_word(fp, word))
		return BRLCAD_ERROR;
	    if (!bu_file_same(gedp->dbip->dbi_filename, word.c_str()))
		bu_log("WARNING: view script references a different database (%s)\n", word.c_str());
	    reading_paths = have_database = true;
	} else if (reading_paths) {
	    if (word == "2>>")
		reading_paths = false;
	    else
		objects.push_back(word);
	} else if (!have_database && word.compare(0, 2, "-p") == 0) {
	    const char *angle = word.c_str() + 2;
	    if (!read_numbers(&frame.camera.perspective, 1, &angle)) {
		bu_vls_printf(gedp->ged_result_str, "Invalid perspective: %s", angle);
		return BRLCAD_ERROR;
	    }
	}
    }
    while (char *cmd = rt_read_cmd(fp)) {
	int ret = ged_do_cmd(gedp, &frame, cmd, ged_loadview_cmdtab);
	if (ret != BRLCAD_OK)
	    bu_vls_printf(gedp->ged_result_str, "command failed: %s\n", cmd);
	bu_free(cmd, "view command");
	if (ret != BRLCAD_OK)
	    return BRLCAD_ERROR;
    }
    if (!frame.complete || ferror(fp)) {
	bu_vls_printf(gedp->ged_result_str, "Incomplete view script %s", argv[1]);
	return BRLCAD_ERROR;
    }

    if (have_database) {
	if (gedp->new_cmd_forms) {
	    std::vector<const char *> paths;
	    for (const auto &object : objects)
		paths.push_back(object.c_str());
	    if (ged_restore_scene_paths(gedp, paths.data(), paths.size()) != BRLCAD_OK)
		return BRLCAD_ERROR;
	} else {
	    const char *zap[] = {"Z"};
	    if (ged_exec_Z(gedp, 1, zap) != BRLCAD_OK)
		return BRLCAD_ERROR;
	    for (const auto &object : objects) {
		const char *draw[] = {"draw", object.c_str()};
		if (ged_exec_draw(gedp, 2, draw) != BRLCAD_OK)
		    return BRLCAD_ERROR;
	    }
	}
    }
    return ged_camera_exec(gedp, &frame.camera, GED_CAMERA_PERSPECTIVE |
	    GED_CAMERA_SIZE | GED_CAMERA_ROTATION | GED_CAMERA_CENTER);
}


// Local Variables:
// tab-width: 8
// mode: C++
// c-basic-offset: 4
// indent-tabs-mode: t
// c-file-style: "stroustrup"
// End:
// ex: shiftwidth=4 tabstop=8 cino=N-s
