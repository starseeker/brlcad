/*                         S A V E V I E W . C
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
/** @file libged/saveview.c
 *
 * The saveview command.
 *
 */

#include "common.h"

#include <stdlib.h>
#include <ctype.h>
#include <string.h>

#include "bu/app.h"
#include "bu/file.h"
#include "bu/getopt.h"
#include "bu/path.h"
#include "ged/scene.h"

#include "../ged_camera.h"
#include "../ged_private.h"


/* Keep object paths and database names single shell arguments. */
static void
saveview_path(const char *path, FILE *fp)
{
    fputc('\'', fp);
    for (; *path; ++path) {
	if (*path == '\'')
	    fputs("'\\''", fp);
	else
	    fputc(*path, fp);
    }
    fputc('\'', fp);
}

static int
saveview_object(const char *path, void *data)
{
    FILE *fp = (FILE *)data;
    saveview_path(path, fp);
    return fputc(' ', fp) != EOF;
}

int
ged_saveview_core(struct ged *gedp, int argc, const char *argv[])
{
    int i;
    FILE *fp;
    char *base;
    int c;
    const char *rtcmd = "rt";
    const char *outlog = NULL;
    const char *outpix = NULL;
    const char *inputg = NULL;
    const char *cmdname = argv[0];
    static const char *usage = "[-e] [-i] [-l] [-o] filename [args]";

    GED_CHECK_DATABASE_OPEN(gedp, BRLCAD_ERROR);
    GED_CHECK_VIEW(gedp, BRLCAD_ERROR);
    GED_CHECK_ARGC_GT_0(gedp, argc, BRLCAD_ERROR);

    /* initialize result */
    bu_vls_trunc(gedp->ged_result_str, 0);

    /* must be wanting help */
    if (argc == 1) {
	bu_vls_printf(gedp->ged_result_str, "Usage: %s %s", cmdname, usage);
	return GED_HELP;
    }

    bu_optind = 1;
    while ((c = bu_getopt(argc, (char * const *)argv, "e:i:l:o:")) != -1) {
	switch (c) {
	    case 'e':
		rtcmd = bu_optarg;
		break;
	    case 'l':
		outlog = bu_optarg;
		break;
	    case 'o':
		outpix = bu_optarg;
		break;
	    case 'i':
		inputg = bu_optarg;
		break;
	    default: {
		bu_vls_printf(gedp->ged_result_str, "Option '%c' unknown\n", c);
		bu_vls_printf(gedp->ged_result_str, "help saveview");
		return BRLCAD_ERROR;
	    }
	}
    }
    argc -= bu_optind-1;
    argv += bu_optind-1;

    if (argc < 2) {
	bu_vls_printf(gedp->ged_result_str, "Usage: %s %s", cmdname, usage);
	return BRLCAD_ERROR;
    }

    struct ged_camera cam;
    if (ged_camera_exec(gedp, &cam, GED_CAMERA_READ) != BRLCAD_OK)
	return BRLCAD_ERROR;
    fp = fopen(argv[1], "a");
    if (fp == NULL) {
	perror(argv[1]);
	return BRLCAD_ERROR;
    }
    (void)bu_fchmod(fileno(fp), 0755);	/* executable */

    if (!gedp->dbip->dbi_filename) {
	bu_log("Error: geometry file is not specified\n");
	fclose(fp);
	return BRLCAD_ERROR;
    }

    if (!bu_file_exists(gedp->dbip->dbi_filename, NULL)) {
	bu_log("Error: %s does not exist\n", gedp->dbip->dbi_filename);
	fclose(fp);
	return BRLCAD_ERROR;
    }

    base = bu_path_basename(argv[1], NULL);
    size_t len = strlen(base);
    if (len >= 3 && BU_STR_EQUAL(base + len - 3, ".sh"))
	base[len - 3] = '\0';
    /* Do not specify -v option to rt; batch jobs must print everything. -Mike */
    fprintf(fp, "#!/bin/sh\n%s -M ", rtcmd);
    if (cam.perspective > 0)
	fprintf(fp, "-p%.15g ", cam.perspective);
    for (i = 2; i < argc; i++)
	fprintf(fp, "%s ", argv[i]);

    if (bu_strncmp(rtcmd, "nirt", 4) != 0) {
	fprintf(fp, "\\\n -o ");
	saveview_path(outpix ? outpix : base, fp);
	if (!outpix)
	    fputs(".pix", fp);
	fprintf(fp, "\\\n $*\\\n");
    }

    fputc(' ', fp);
    saveview_path(inputg ? inputg : gedp->dbip->dbi_filename, fp);
    fprintf(fp, "\\\n ");

    if (gedp->new_cmd_forms) {
	ged_scene_paths_visit(gedp, gedp->ged_gvp, GED_SCENE_DRAW_DEFAULT,
		GED_SCENE_PATHS_DRAW_INTENTS, saveview_object, fp);
    } else {
	struct display_list *gdlp;
	for (BU_LIST_FOR(gdlp, display_list, gedp->i->ged_gdp->gd_headDisplay))
	    saveview_object(bu_vls_cstr(&gdlp->dl_path), fp);
    }

    fprintf(fp, "\\\n 2>> ");
    saveview_path(outlog ? outlog : base, fp);
    if (!outlog)
	fputs(".log", fp);
    bu_free(base, "view script basename");
    fprintf(fp, "\\\n <<EOF\n");

    {
	vect_t eye_model;

	_ged_rt_set_eye_model(gedp, eye_model);
	_ged_rt_write(gedp, fp, eye_model, -1, NULL);
    }

    fprintf(fp, "\nEOF\n");
    int failed = ferror(fp);
    if (fclose(fp) || failed) {
	bu_vls_printf(gedp->ged_result_str, "Failed to write view script %s", argv[1]);
	return BRLCAD_ERROR;
    }

    return BRLCAD_OK;
}

/*
 * Local Variables:
 * mode: C
 * tab-width: 8
 * indent-tabs-mode: t
 * c-file-style: "stroustrup"
 * End:
 * ex: shiftwidth=4 tabstop=8
 */
