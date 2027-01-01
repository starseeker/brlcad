/*                 I N I T _ P L U G I N . C P P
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

#include <cstdlib>

#include "bu/env.h"
#include "bu/str.h"
#include "../include/plugin.h"


static int
fixture_command(struct ged *, int, const char **)
{
    return BRLCAD_OK;
}

static int
fixture_reader(struct ged *gedp, int argc, const char **)
{
    if (!gedp->dbip)
	return BRLCAD_ERROR;
    if (argc == 1)
	return BRLCAD_OK;
    const char *args[] = {"loader-test", nullptr};
    /* Deliberately swallow a nested writer's failure. */
    (void)ged_exec(gedp, 1, args);
    return BRLCAD_OK;
}

static const bu_plugin_cmd commands[] = {
    {"loader-test", fixture_command}, {"loader-reader", fixture_reader},
    {"loader-default", fixture_reader}, {"loader-conflict", fixture_reader}
};
static const unsigned long long options[] = {
    GED_CMD_MAY_WRITE_DB, GED_CMD_READ_ONLY, GED_CMD_DEFAULT,
    GED_CMD_MAY_WRITE_DB | GED_CMD_READ_ONLY
};
static ged_plugin_manifest manifest = {{
    "libged_loader_test", 1,
    static_cast<unsigned int>(sizeof(commands)/sizeof(commands[0])),
    commands, BU_PLUGIN_ABI_VERSION,
    sizeof(ged_plugin_manifest)
}, GED_OPTIONS_TAG, options};

struct reentrant_plugin {
    reentrant_plugin()
    {
	const bool ready = !ged_cmd_exists("loader-test") &&
	    ged_load_plugins() == BRLCAD_ERROR;
	bu_setenv("GED_TEST_PLUGIN_STATE", ready ? "loaded" : "failed", 1);
	if (BU_STR_EQUAL(getenv("GED_TEST_INVALID_PLUGIN"), "1"))
	    manifest.base.abi_version = BU_PLUGIN_ABI_VERSION + 1;
    }
};

static reentrant_plugin plugin;

BU_PLUGIN_DECLARE_MANIFEST(manifest.base)


/*
 * Local Variables:
 * mode: C++
 * tab-width: 8
 * indent-tabs-mode: t
 * c-file-style: "stroustrup"
 * End:
 * ex: shiftwidth=4 tabstop=8
 */
