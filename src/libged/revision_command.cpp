/*            R E V I S I O N _ C O M M A N D . C P P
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
 * You should have received a copy of the GNU Lesser General Public License
 * along with this file; see the file named COPYING for more information.
 */
/** @file libged/revision_command.cpp */

#include "common.h"

#include <memory>

#include "ged.h"
#include "rt/db_revision.h"

int
ged_revision_command(const char *name)
{
#ifdef BRLCAD_ENABLE_GED_REVISIONS
    /* Only synchronous database commands. In particular, do not dispatch
     * scripts, arbitrary plugins, file operations or subprocesses here. */
    static const char *const commands[] = {
	"make", "in", "put", "adjust", "attr", "mv", "move",
	"mvall", "move_all", "cp", "copy",
	"comb", "g", "r", "kill", "title", "units", "color"
    };
    if (name) {
	for (auto command : commands)
	    if (BU_STR_EQUAL(name, command))
		return 1;
    }
#else
    (void)name;
#endif
    return 0;
}

int
ged_revision_prepare(struct ged *g, int argc, const char *argv[], struct db_batch **out)
{
    if (!out)
	return BRLCAD_ERROR;
    *out = nullptr;
    if (!g || !g->dbip || !g->ged_result_str || argc <= 0 || !argv)
	return BRLCAD_ERROR;
    auto result = g->ged_result_str;
    bu_vls_trunc(result, 0);
    if (!ged_revision_command(argv[0])) {
	bu_vls_strcat(result, "Command does not support revision transactions");
	return BRLCAD_ERROR;
    }
#ifdef BRLCAD_ENABLE_GED_REVISIONS
    if (BU_STR_EQUAL(argv[0], "mvall") || BU_STR_EQUAL(argv[0], "move_all")) {
	if (argc > 1 && argv[1][0] == '-' && !BU_STR_EQUAL(argv[1], "-n")) {
	    bu_vls_strcat(result, "Revision rename accepts a single name pair");
	    return BRLCAD_ERROR;
	}
    }
    std::unique_ptr<ged, decltype(&ged_close)> task(ged_create(), ged_close);
    db_i *view = nullptr;
    if (!task || db_revision_view_open(g->dbip, &view, result) != DB_BATCH_OK) {
	bu_vls_strcat(result, " Cannot open revision command view");
	return BRLCAD_ERROR;
    }
    if (ged_db_attach(task.get(), view) != BRLCAD_OK) {
	db_close(view);
	bu_vls_strcat(result, "Cannot attach revision command view");
	return BRLCAD_ERROR;
    }

    /* Nested calls see the same private database. GED_MORE discards this
     * attempt so the caller can retry with the complete argument list. */
    int status = ged_exec(task.get(), argc, argv);
    bu_vls_vlscat(result, task->ged_result_str);
    if (status != BRLCAD_OK)
	return status;
    if (db_revision_view_prepare(view, out, result) != DB_BATCH_OK) {
	bu_vls_strcat(result, " Cannot stage revision command");
	return BRLCAD_ERROR;
    }
    return BRLCAD_OK;
#else
    return BRLCAD_ERROR;
#endif
}
