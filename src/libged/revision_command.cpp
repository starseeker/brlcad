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
#include <string>
#include <vector>

#include "ged.h"
#include "ged/debug.h"
#include "rt/db_revision.h"

size_t
ged_revision_commands(const struct ged_revision_rule **out)
{
#ifdef BRLCAD_ENABLE_GED_REVISIONS
    /* A null subcommand admits the database command as a whole. Mixed
     * plugins require an exact first subcommand, without leading options.
     * Never infer safety from a writable-database check in a plugin. */
    static const struct ged_revision_rule rules[] = {
	{"make", nullptr}, {"in", nullptr}, {"put", nullptr}, {"adjust", nullptr},
	{"attr", nullptr}, {"hide", nullptr}, {"unhide", nullptr},
	{"mv", nullptr}, {"move", nullptr}, {"mvall", nullptr}, {"move_all", nullptr},
	{"cp", nullptr}, {"copy", nullptr}, {"copyeval", nullptr}, {"cpi", nullptr},
	{"comb", nullptr}, {"g", nullptr}, {"r", nullptr}, {"region", nullptr},
	{"c", nullptr}, {"comb_std", nullptr}, {"i", nullptr}, {"instance", nullptr},
	{"comb_color", nullptr}, {"edcomb", nullptr}, {"item", nullptr},
	{"arced", nullptr}, {"putmat", nullptr}, {"copymat", nullptr},
	{"kill", nullptr}, {"killall", nullptr}, {"killrefs", nullptr},
	{"killtree", nullptr}, {"rm", nullptr},
	{"ocenter", nullptr}, {"otranslate", nullptr}, {"orotate", nullptr}, {"oscale", nullptr},
	{"pscale", nullptr}, {"protate", nullptr}, {"ptranslate", nullptr}, {"pset", nullptr},
	{"arb", nullptr}, {"edarb", nullptr}, {"move_arb_edge", nullptr},
	{"move_arb_face", nullptr}, {"rotate_arb_face", nullptr},
	{"title", nullptr}, {"units", nullptr}, {"color", nullptr},
	{"bot", "condense"}, {"bot", "face-fuse"}, {"bot", "flip"},
	{"bot", "fuse"}, {"bot", "merge"}, {"bot", "normals"},
	{"bot", "set"}, {"bot", "sort"}, {"bot", "split"},
	{"bot", "sync"}, {"bot", "vertex-fuse"}
    };
    if (out)
	*out = rules;
    return sizeof(rules)/sizeof(rules[0]);
#else
    if (out)
	*out = nullptr;
    return 0;
#endif
}

static bool
revision_match(const char *name, const char *subcommand)
{
    if (!name)
	return false;
    const struct ged_revision_rule *rules = nullptr;
    size_t count = ged_revision_commands(&rules);
    for (size_t i = 0; i < count; ++i) {
	if (!BU_STR_EQUAL(name, rules[i].name))
	    continue;
	if (!rules[i].subcommand || (subcommand && BU_STR_EQUAL(subcommand, rules[i].subcommand)))
	    return true;
    }
    return false;
}

int
ged_revision_command(const char *name)
{
    return revision_match(name, nullptr);
}

int
ged_revision_accepts(int argc, const char *argv[])
{
    if (argc < 1 || !argv)
	return 0;
    for (int i = 0; i < argc; ++i)
	if (!argv[i])
	    return 0;
    if (!revision_match(argv[0], argc > 1 ? argv[1] : nullptr))
	return 0;
    /* copyeval uses the fixed GED trace stack for the source path. */
    if (BU_STR_EQUAL(argv[0], "copyeval") && argc > 1) {
	int levels = 0;
	for (const char *p = argv[1]; *p; ++p)
	    if (*p != '/' && (p == argv[1] || p[-1] == '/') && ++levels > _GED_TRACE_MAX_LEVELS)
		return 0;
    }
    /* Exclude the file-driven variant of the rename command. */
    if (BU_STR_EQUAL(argv[0], "mvall") || BU_STR_EQUAL(argv[0], "move_all"))
	return argc < 2 || argv[1][0] != '-' ||
	    (BU_STR_EQUAL(argv[1], "-n") && (argc < 3 || argv[2][0] != '-'));
    return 1;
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
    if (!ged_revision_accepts(argc, argv)) {
	bu_vls_strcat(result, "Command does not support revision transactions");
	return BRLCAD_ERROR;
    }
#ifdef BRLCAD_ENABLE_GED_REVISIONS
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
    /* Some legacy commands tokenize paths in place or rearrange argv.
     * Keep the caller's arguments intact for continuation and retry. */
    std::vector<std::string> storage;
    std::vector<const char *> args;
    try {
	storage.assign(argv, argv + argc);
	for (auto &arg : storage)
	    args.push_back(arg.data());
	args.push_back(nullptr);
    } catch (const std::bad_alloc &) {
	bu_vls_strcat(result, "Cannot copy command arguments");
	return BRLCAD_ERROR;
    }
    int status = ged_exec(task.get(), argc, args.data());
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
