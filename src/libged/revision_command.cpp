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
#include <new>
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
	{"search", "-exec"}, {"make", nullptr}, {"in", nullptr}, {"put", nullptr}, {"adjust", nullptr},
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
	{"group", nullptr}, {"clone", nullptr}, {"combmem", nullptr},
	{"prefix", nullptr}, {"put_comb", nullptr}, {"mirror", nullptr},
	{"push", nullptr}, {"pull", nullptr}, {"npush", nullptr},
	{"unpush", nullptr}, {"xpush", nullptr}, {"shader", nullptr},
	{"mater", nullptr}, {"inside", nullptr}, {"cc", nullptr},
	{"constraint", nullptr}, {"pipe", nullptr}, {"pipe_move_pnt", nullptr},
	{"pipe_delete_pnt", nullptr}, {"metaball_move_pnt", nullptr}, {"metaball_delete_pnt", nullptr},
	{"bot_condense", nullptr}, {"bot_face_fuse", nullptr}, {"bot_face_sort", nullptr},
	{"bot_flip", nullptr}, {"bot_fuse", nullptr}, {"bot_merge", nullptr},
	{"bot_smooth", nullptr}, {"bot_split", nullptr}, {"bot_sync", nullptr},
	{"bot_vertex_fuse", nullptr}, {"db", "adjust"}, {"db", "arced"},
	{"db", "attr"}, {"db", "bot_face_sort"}, {"db", "bot_smooth"},
	{"db", "c"}, {"db", "cc"}, {"db", "color"},
	{"db", "comb"}, {"db", "comb_color"}, {"db", "copyeval"},
	{"db", "cp"}, {"db", "edcomb"}, {"db", "g"},
	{"db", "hide"}, {"db", "i"}, {"db", "item"},
	{"db", "kill"}, {"db", "killall"}, {"db", "killtree"},
	{"db", "make"}, {"db", "mater"}, {"db", "mirror"},
	{"db", "move_arb_edge"}, {"db", "move_arb_face"}, {"db", "mv"},
	{"db", "mvall"}, {"db", "ocenter"}, {"db", "orotate"},
	{"db", "oscale"}, {"db", "otranslate"}, {"db", "push"},
	{"db", "put"}, {"db", "r"}, {"db", "rm"},
	{"db", "rotate_arb_face"}, {"db", "shader"}, {"db", "title"},
	{"db", "unhide"}, {"db", "units"}, {"db", "xpush"},
	{"db", "touch"}, {"bot", "chull"}, {"bot", "decimate"},
	{"bot", "extrude"}, {"bot", "smooth"}, {"bot", "subd"},
	{"bot", "strip"}, {"bot", "vertex"}, {"bot", "repair"},
	{"3ptarb", nullptr}, {"rfarb", nullptr}, {"bb", nullptr},
	{"sphgroup", nullptr}, {"nmg_mm", nullptr}, {"nmg_collapse", nullptr},
	{"nmg_fix_normals", nullptr}, {"nmg_simplify", nullptr}, {"fracture", nullptr},
	{"decompose", nullptr}, {"shells", nullptr}, {"repair", nullptr},
	{"bot_exterior", nullptr}, {"interior", nullptr}, {"voxelize", nullptr},
	{"shrinkwrap", nullptr}, {"heal", nullptr}, {"nmg", "mm"},
	{"nmg", "make"}, {"nmg", "move"}, {"nmg", "kill"},
	{"nmg", "cmface"}, {"bot", "exterior"}, {"db", "timestamp"},
	{"db", "nmg_collapse"}, {"db", "shells"},
	{"material", "create"}, {"material", "get"}, {"material", "set"},
	{"material", "remove"}, {"material", "assign"}, {"material", "destroy"},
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

#ifdef BRLCAD_ENABLE_GED_REVISIONS
namespace {
/* Keep directory identities and the traversal topology stable. In particular,
 * do not permit deletion, renaming, recursive search or arbitrary scripts. */
bool
search_action(const char *name)
{
    return BU_STR_EQUAL(name, "attr") || BU_STR_EQUAL(name, "otranslate") ||
	BU_STR_EQUAL(name, "orotate") || BU_STR_EQUAL(name, "oscale");
}

bool
search_actions(int argc, const char **argv)
{
    bool found = false;
    for (int i = 1; i < argc; ++i) {
	if (!BU_STR_EQUAL(argv[i], "-exec"))
	    continue;
	found = true;
	if (++i == argc || !search_action(argv[i]))
	    return false;
	while (i < argc && !BU_STR_EQUAL(argv[i], ";"))
	    ++i;
	if (i == argc)
	    return false;
    }
    return found;
}

}
#endif

int
ged_revision_accepts(int argc, const char *argv[])
{
    if (argc < 1 || !argv)
	return 0;
    for (int i = 0; i < argc; ++i)
	if (!argv[i])
	    return 0;
#ifdef BRLCAD_ENABLE_GED_REVISIONS
    if (BU_STR_EQUAL(argv[0], "search") && argc > 2)
	return search_actions(argc, argv);
#endif
    if (!revision_match(argv[0], argc > 1 ? argv[1] : nullptr))
	return 0;
    /* Validate the forwarded arguments too. In particular, db mvall
     * must not re-enable file-driven rename through the dispatcher. */
    if (BU_STR_EQUAL(argv[0], "db") && !BU_STR_EQUAL(argv[1], "touch") &&
	    !BU_STR_EQUAL(argv[1], "timestamp"))
	return ged_revision_accepts(argc - 1, argv + 1);
    if (BU_STR_EQUAL(argv[0], "mater") && argc > 1)
	return !BU_STR_EQUAL(argv[1], "density") && !BU_STR_EQUAL(argv[1], "-d");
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

struct ged_revision_scope {
    using context = std::unique_ptr<ged, decltype(&ged_close)>;
    context task{nullptr, ged_close};
    std::vector<context> saved;
    bu_vls *result = nullptr;
    bool failed = false;
    bool finished = false;
};

void
ged_revision_scope_free(ged_revision_scope *scope)
{
    delete scope;
}

int
ged_revision_scope_open(ged *g, ged_revision_scope **out)
{
    if (!out)
	return BRLCAD_ERROR;
    *out = nullptr;
    if (!g || !g->dbip || !g->ged_result_str)
	return BRLCAD_ERROR;
#ifdef BRLCAD_ENABLE_GED_REVISIONS
    auto result = g->ged_result_str;
    bu_vls_trunc(result, 0);
    std::unique_ptr<ged_revision_scope> scope(new(std::nothrow) ged_revision_scope);
    if (!scope)
	return BRLCAD_ERROR;
    scope->result = result;
    scope->task.reset(ged_create());
    db_i *view = nullptr;
    if (!scope->task || db_revision_view_open(g->dbip, &view, result) != DB_BATCH_OK) {
	bu_vls_strcat(result, " Cannot open revision command view");
	return BRLCAD_ERROR;
    }
    if (ged_db_attach(scope->task.get(), view) != BRLCAD_OK) {
	db_close(view);
	bu_vls_strcat(result, "Cannot attach revision command view");
	return BRLCAD_ERROR;
    }
    *out = scope.release();
    return BRLCAD_OK;
#else
    return BRLCAD_ERROR;
#endif
}

int
ged_revision_scope_savepoint(ged_revision_scope *scope)
{
    if (!scope || scope->finished || scope->failed)
	return BRLCAD_ERROR;
    ged_revision_scope *fork = nullptr;
    if (ged_revision_scope_open(scope->task.get(), &fork) != BRLCAD_OK)
	return BRLCAD_ERROR;
    std::unique_ptr<ged_revision_scope> snapshot(fork);
    try {
	scope->saved.push_back(std::move(snapshot->task));
    } catch (...) {
	return BRLCAD_ERROR;
    }
    return BRLCAD_OK;
}

int
ged_revision_scope_rollback(ged_revision_scope *scope)
{
    if (!scope || scope->finished || scope->saved.empty())
	return BRLCAD_ERROR;
    scope->task = std::move(scope->saved.back());
    scope->saved.pop_back();
    scope->failed = false;
    return BRLCAD_OK;
}

int
ged_revision_scope_release(ged_revision_scope *scope)
{
    if (!scope || scope->finished || scope->failed || scope->saved.empty())
	return BRLCAD_ERROR;
    scope->saved.pop_back();
    return BRLCAD_OK;
}

#ifdef BRLCAD_ENABLE_GED_REVISIONS
/* Keep read-only lookups local to the scope. The ordinary dispatcher
 * should not start opening disposable views for standalone queries. */
static bool
scope_query(int argc, const char **argv)
{
    if (argc < 1 || !argv)
	return false;
    for (int i = 0; i < argc; ++i)
	if (!argv[i])
	    return false;
    static const char *queries[] = {
	"get", "get_type", "get_comb", "exists", "ls", "tops", "l", "list",
	"cat", "tree", "paths", "pathlist", "pathsum", "find", "dbfind",
	"whatid", "whichair", "whichid", "stat", "lt", "prcolor", "showmats"
    };
    for (auto name : queries)
	if (BU_STR_EQUAL(argv[0], name))
	    return true;
    if (!BU_STR_EQUAL(argv[0], "search"))
	return false;
    for (int i = 1; i < argc; ++i)
	if (BU_STR_EQUAL(argv[i], "-exec"))
	    return false;
    return true;
}

/* Copy arguments since GED plugins may tokenize strings or rearrange argv.
 * Each nested execution gets its own output buffer on the shared context. */
static int
execute_in_scope(ged_revision_scope *scope, int argc, const char **argv)
{
    auto task = scope->task.get();
    bu_vls output = BU_VLS_INIT_ZERO;
    auto saved = task->ged_result_str;
    task->ged_result_str = &output;
    int status = BRLCAD_ERROR;
    try {
	std::vector<std::string> storage(argv, argv + argc);
	std::vector<const char *> args;
	for (auto &arg : storage)
	    args.push_back(arg.data());
	args.push_back(nullptr);
	status = ged_exec(task, argc, args.data());
    } catch (...) {
	bu_vls_strcat(&output, "Cannot execute revision command");
    }
    task->ged_result_str = saved;
    bu_vls_vlscat(scope->result, &output);
    bu_vls_free(&output);
    if (status != BRLCAD_OK)
	scope->failed = true;
    return status;
}

/* Predicate false is not a GED error. Latch errors independently so -o,
 * negation or quiet mode cannot turn partial edits into a successful batch. */
static int
run_action(int argc, const char **argv, void *context, void *data)
{
    auto scope = static_cast<ged_revision_scope *>(data);
    if (scope->failed)
	return 0;
    if (context != scope->task.get() || argc < 1 || !search_action(argv[0]) ||
	    !ged_revision_accepts(argc, argv) || execute_in_scope(scope, argc, argv) != BRLCAD_OK) {
	scope->failed = true;
	bu_vls_strcat(scope->result, " search -exec failed; all actions discarded");
	return 0;
    }
    return 1;
}
#endif

int
ged_revision_scope_exec(ged_revision_scope *scope, int argc, const char *argv[])
{
    if (!scope || scope->finished || scope->failed)
	return BRLCAD_ERROR;
#ifdef BRLCAD_ENABLE_GED_REVISIONS
    bu_vls_trunc(scope->result, 0);
    if (!ged_revision_accepts(argc, argv) && !scope_query(argc, argv)) {
	scope->failed = true;
	bu_vls_strcat(scope->result, "Command does not support revision transactions");
	return BRLCAD_ERROR;
    }
    if (BU_STR_EQUAL(argv[0], "search") &&
	    (ged_clbk_set(scope->task.get(), "search", BU_CLBK_DURING, run_action, scope) & BRLCAD_ERROR)) {
	scope->failed = true;
	bu_vls_strcat(scope->result, "Cannot install search action callback");
	return BRLCAD_ERROR;
    }
    int status = execute_in_scope(scope, argc, argv);
    return status == BRLCAD_OK && scope->failed ? BRLCAD_ERROR : status;
#else
    (void)argc;
    (void)argv;
    return BRLCAD_ERROR;
#endif
}

int
ged_revision_scope_prepare(ged_revision_scope *scope, db_batch **out)
{
    if (!out)
	return BRLCAD_ERROR;
    *out = nullptr;
    if (!scope || scope->failed || scope->finished || !scope->saved.empty())
	return BRLCAD_ERROR;
    scope->finished = true;
#ifdef BRLCAD_ENABLE_GED_REVISIONS
    if (db_revision_view_prepare(scope->task->dbip, out, scope->result) != DB_BATCH_OK) {
	bu_vls_strcat(scope->result, " Cannot stage revision command");
	return BRLCAD_ERROR;
    }
    return BRLCAD_OK;
#else
    return BRLCAD_ERROR;
#endif
}

int
ged_revision_prepare(struct ged *g, int argc, const char *argv[], struct db_batch **out)
{
    if (!out)
	return BRLCAD_ERROR;
    *out = nullptr;
    if (!g || !g->ged_result_str)
	return BRLCAD_ERROR;
    if (!ged_revision_accepts(argc, argv)) {
	bu_vls_sprintf(g->ged_result_str, "Command does not support revision transactions");
	return BRLCAD_ERROR;
    }
    ged_revision_scope *scope = nullptr;
    if (ged_revision_scope_open(g, &scope) != BRLCAD_OK)
	return BRLCAD_ERROR;
    int status = ged_revision_scope_exec(scope, argc, argv);
    if (status == BRLCAD_OK)
	status = ged_revision_scope_prepare(scope, out);
    ged_revision_scope_free(scope);
    return status;
}
