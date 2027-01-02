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

#include <atomic>
#include <cmath>
#include "bu/units.h"
#include <cstdlib>
#include <cstring>
#include <initializer_list>
#include <memory>
#include <new>
#include <string>
#include <vector>
#include <fstream>
#include <iomanip>
#include <map>
#include <sstream>
#include "rt/mater.h"
#include "rt/wdb.h"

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
	{"coil", nullptr}, {"track", nullptr}, {"human", nullptr},
	{"tire", nullptr}, {"importFg4Section", nullptr}, {"nmg_make_v", nullptr},
	{"nmg_move_v", nullptr}, {"nmg_kill_v", nullptr}, {"nmg_kill_f", nullptr},
	{"nmg_cmface", nullptr},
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
	{"3ptarb", nullptr}, {"rfarb", nullptr}, {"bb", "-c"},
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
	{"bot", "sync"}, {"bot", "vertex-fuse"},
	{"bot_decimate", nullptr}, {"bev", nullptr},
	{"pipe_append_pnt", nullptr}, {"pipe_prepend_pnt", nullptr},
	{"mouse_append_pipe_pnt", nullptr}, {"mouse_prepend_pipe_pnt", nullptr},
	{"mouse_move_pipe_pnt", nullptr}, {"mouse_move_metaball_pnt", nullptr},
	{"mouse_add_metaball_pnt", nullptr},
	{"pnts", "gen"}, {"pnts", "tri"},
	{"annotate", "text"}, {"annotate", "leader"},
	{"annotate", "dimension"}, {"annotate", "autodim"}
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

namespace {
/* These rules constrain revision routing only. Registration and enumeration
 * belong to the plugin loader. A missing review never hides a command. */
struct review {
    const char *route;
    unsigned flags;
    const char *reason;
    std::initializer_list<const char *> names;
};

const review reviews[] = {
    {"mixed", GED_CAP_DB_READ | GED_CAP_DB_WRITE | GED_CAP_FILE_INPUT | GED_CAP_FILE_OUTPUT, "",
	{"bot", "mater", "pnts"}},
    {"mixed", GED_CAP_DB_READ | GED_CAP_DB_WRITE | GED_CAP_DISPATCH | GED_CAP_FILE_INPUT | GED_CAP_FILE_OUTPUT, "",
	{"db"}},
    {"mixed", GED_CAP_DB_READ | GED_CAP_DB_WRITE | GED_CAP_FILE_INPUT, "",
	{"material"}},
    {"mixed", GED_CAP_DB_READ | GED_CAP_DB_WRITE, "",
	{"nmg", "bb"}},
    {"mixed", GED_CAP_DB_READ | GED_CAP_DB_WRITE | GED_CAP_VIEW, "",
	{"annotate"}},
    {"mixed", GED_CAP_DB_READ | GED_CAP_DB_WRITE | GED_CAP_DISPATCH, "",
	{"search"}},
    {"query", GED_CAP_DB_READ, "",
	{"?", "ae2dir", "apropos", "db_glob", "dbversion", "dir2ae", "echo", "expand",
	 "find_arb_edge", "find_bot_edge", "find_bot_pnt", "find_metaball_pnt", "find_pipe_pnt",
	 "form", "get_autoview", "get_bot_edges", "get_eyemodel", "glob", "grid2model_lu",
	 "grid2view_lu", "help", "how", "info", "isize", "lc", "listeval", "m2v_point",
	 "make_name", "mat4x3pnt", "mat_ae", "mat_mul", "mat_scale_about_pnt", "match",
	 "model2grid_lu", "model2view", "model2view_lu", "pmodel2view", "rmap", "solid_report",
	 "solids_on_ray", "summary", "t", "v2m_point", "version", "view2grid_lu", "view2model",
	 "view2model_lu", "view2model_vec", "viewdir", "which", "which_shader", "who", "x"}},
    {"query", GED_CAP_DB_READ | GED_CAP_SCOPE, "",
	{"cat", "dbfind", "dsp", "exists", "find", "get", "get_comb", "get_type", "l", "list", "ls", "lt",
	 "pathlist", "paths", "pathsum", "prcolor", "showmats", "stat", "tops", "tree", "whatid",
	 "whichair", "whichid"}},
    {"display", GED_CAP_DB_READ | GED_CAP_VIEW, "",
	{"adc", "ae", "aet", "arot", "autoview", "center", "clear", "data_lines", "eye",
	 "eye_pos", "eye_pt", "grid", "keypoint", "label", "lookat", "mrot", "orient",
	 "orientation", "perspective", "pmat", "print", "quat", "qvrot", "rect", "rmat", "rot",
	 "rot_about", "rot_point", "rselect", "sca", "scale", "sdata_lines", "select",
	 "set_transparency", "setview", "shaded_mode", "size", "slew", "tra", "vrot", "vslew",
	 "ypr", "zoom", "lod", "qray", "set_uplotOutputMode", "sv"}},
    /* Legacy display lists can add or remove temporary directory entries. */
    {"display", GED_CAP_DB_READ | GED_CAP_VIEW | GED_CAP_DB_WRITE, "",
	{"B", "E", "Z", "blast", "d", "draw", "e", "eac", "erase", "ev", "illum", "labelface",
	 "labelvert", "redraw", "vdraw", "view", "view2", "view_func", "zap"}},
    {"document", GED_CAP_DB_READ | GED_CAP_FILE_INPUT | GED_CAP_FILE_OUTPUT, "",
	{"close", "closedb", "open", "opendb", "reopen"}},
    {"job", GED_CAP_DB_READ | GED_CAP_PROCESS, "",
	{"ert"}},
    {"unsupported", GED_CAP_DB_READ | GED_CAP_DB_WRITE | GED_CAP_FILE_INPUT | GED_CAP_FILE_OUTPUT, "Mixed and expensive operations",
	{"analyze", "arrange", "brep", "facetize", "make_pnts", "simulate"}},
    {"unsupported", GED_CAP_DB_READ | GED_CAP_VIEW | GED_CAP_PROCESS | GED_CAP_FILE_OUTPUT | GED_CAP_STAGED_FILE,
	"Snapshot ray analysis", {"rtarea", "rtcheck", "rtweight"}},
    {"unsupported", GED_CAP_DB_READ | GED_CAP_PROCESS | GED_CAP_VIEW | GED_CAP_INTERACTIVE, "Host job controls",
	{"process", "rtabort"}},
    {"unsupported", GED_CAP_DB_READ | GED_CAP_VIEW | GED_CAP_PROCESS | GED_CAP_FILE_OUTPUT | GED_CAP_STAGED_FILE,
	"Snapshot renderers", {"art", "rrt", "rt", "rtedge", "rtwizard"}},
    {"unsupported", GED_CAP_DB_READ | GED_CAP_VIEW | GED_CAP_PROCESS | GED_CAP_STAGED_FILE, "Snapshot ray queries",
	{"nirt", "query_ray", "vnirt", "vquery_ray"}},
    {"unsupported", GED_CAP_DB_READ | GED_CAP_DB_WRITE | GED_CAP_FILE_INPUT, "Database and text inputs",
	{"bo", "concat", "dbconcat", "rcodes", "rmater"}},
    {"unsupported", GED_CAP_DB_READ | GED_CAP_FILE_INPUT, "Compare external database", {"dup"}},
    {"unsupported", GED_CAP_DB_READ | GED_CAP_FILE_OUTPUT, "File and image outputs",
	{"bot_dump", "dbot_dump", "dump", "fb2pix", "graph", "idents", "keep", "plot", "png",
	 "pngwf", "postscript", "ps", "regions", "savekey", "saveview", "screen_grab",
	 "screengrab", "solids", "tables", "wcodes", "wmater"}},
    {"unsupported", GED_CAP_DB_READ | GED_CAP_DB_WRITE | GED_CAP_FILE_OUTPUT, "Analysis and reports",
	{"check", "gdiff", "gqa", "lint"}},
    {"unsupported", GED_CAP_DB_READ | GED_CAP_DISPATCH, "Host-specific interfaces",
	{"dbip", "get_dbip", "set_output_script"}},
    {"unsupported", GED_CAP_DB_READ | GED_CAP_INTERACTIVE, "Defaults, diagnostics and host services",
	{"debug", "debugbu", "debugdir", "debuglib", "debugnmg", "delay", "env", "log", "man",
	 "regdef", "tol"}},
    {"unsupported", GED_CAP_DB_READ | GED_CAP_VIEW | GED_CAP_INTERACTIVE, "Host display manager",
	{"dm", "fbclear"}},
    {"unsupported", GED_CAP_DB_READ | GED_CAP_VIEW | GED_CAP_FILE_INPUT | GED_CAP_STAGED_FILE, "Host display input",
	{"dplot", "overlay", "pix2fb", "png2fb", "loadview", "preview"}},
    {"unsupported", GED_CAP_DB_READ | GED_CAP_DB_WRITE | GED_CAP_FILE_INPUT | GED_CAP_FILE_OUTPUT | GED_CAP_PROCESS | GED_CAP_INTERACTIVE, "Editor round trips",
	{"edcodes", "edcolor", "edmater", "red"}},
    {"unsupported", GED_CAP_DB_READ | GED_CAP_DB_WRITE | GED_CAP_INTERACTIVE, "Stateful modeling",
	{"edit", "joint", "joint2"}},
    {"unsupported", GED_CAP_DB_READ | GED_CAP_DB_WRITE | GED_CAP_FILE_OUTPUT, "Document lifecycle",
	{"sync"}},
    {"unsupported", GED_CAP_DB_READ | GED_CAP_DB_WRITE | GED_CAP_FILE_OUTPUT | GED_CAP_INTERACTIVE,
	"Host storage maintenance", {"garbage_collect"}},
    {"unsupported", GED_CAP_INTERACTIVE, "Host shutdown", {"exit", "quit", "q"}},
    {"unsupported", GED_CAP_FILE_INPUT | GED_CAP_FILE_OUTPUT | GED_CAP_PROCESS | GED_CAP_INTERACTIVE,
	"External editor", {"editit"}},
};

bool
contains_name(std::initializer_list<const char *> names, const char *name)
{
    for (auto item : names)
	if (BU_STR_EQUAL(item, name))
	    return true;
    return false;
}
}

/* All other bb switches are flags. -c accepts a separate or attached
 * name and may occur at the end of a short bundle. Both ordinary and
 * revision dispatch must make the same permission decision. */
bool
ged_bb_writes(int argc, const char **argv)
{
    for (int i = 1; i < argc && !BU_STR_EQUAL(argv[i], "--"); ++i)
	if (argv[i][0] == '-' && strchr(argv[i]+1, 'c'))
	    return true;
    return false;
}

static bool
eligible_action(const char *name)
{
    return name && contains_name({"attr", "otranslate", "orotate", "oscale"}, name);
}

extern unsigned ged_registered_effects(const char *name);

static ged_command_info
command_policy(const char *name)
{
    ged_command_info info = {name, "unsupported", GED_CAP_UNREVIEWED, "No revision review"};
    for (const auto &review : reviews) {
	if (contains_name(review.names, name)) {
	    info = {name, review.route, review.flags, review.reason};
	    break;
	}
    }
    if (ged_revision_command(name) && !BU_STR_EQUAL(info.route, "mixed"))
	info = {name, "transaction", GED_CAP_DB_READ | GED_CAP_DB_WRITE, ""};
    if (contains_name({"human", "tire"}, name))
	info.flags |= GED_CAP_FILE_INPUT | GED_CAP_FILE_OUTPUT;
    if (contains_name({"mvall", "move_all", "rtweight"}, name))
	info.flags |= GED_CAP_FILE_INPUT;
    if (contains_name({"pipe_append_pnt", "pipe_prepend_pnt", "mouse_append_pipe_pnt",
		"mouse_prepend_pipe_pnt", "mouse_add_metaball_pnt"}, name))
	info.flags |= GED_CAP_VIEW;
    if (contains_name({"bo", "dup", "make_pnts", "rcodes", "rmater", "wcodes", "wmater", "keep", "dump",
		"concat", "dbconcat", "tree", "lc", "stat", "edcodes", "edmater",
		"edcolor", "red", "editit", "graph", "idents", "regions", "solids",
		"tables", "bot_dump", "dbot_dump"}, name))
	info.flags |= GED_CAP_STAGED_FILE;
    /* A revision scope has no live display. The host captures an owned
     * view snapshot and stages its output before publication. */
    if (contains_name({"fb2pix", "plot", "png", "pngwf", "postscript", "ps",
		"savekey", "saveview", "screen_grab", "screengrab"}, name))
	info.flags |= GED_CAP_STAGED_FILE | GED_CAP_VIEW;
    /* Managed analyses run against a private snapshot in a worker. No
     * raw argument vector acquires permission to write the live view. */
    if (contains_name({"analyze", "lint", "check", "gqa", "gdiff"}, name))
	info.flags |= GED_CAP_STAGED_FILE | GED_CAP_PROCESS;
    if (contains_name({"joint2", "edit", "arrange", "facetize", "brep", "simulate"}, name))
	info.flags |= GED_CAP_STAGED_FILE | GED_CAP_PROCESS;
    if (BU_STR_EQUAL(name, "joint"))
	info.flags |= GED_CAP_STAGED_FILE | GED_CAP_PROCESS | GED_CAP_FILE_INPUT | GED_CAP_FILE_OUTPUT;
    if (eligible_action(name))
	info.flags |= GED_CAP_SEARCH_ACTION;
    bool reviewed_write = (info.flags & GED_CAP_DB_WRITE) != 0;
    info.flags |= GED_CAP_DB_READ | ged_registered_effects(name);
    /* A declaration alone never promotes a new plugin to an executable route. */
    if ((info.flags & GED_CAP_APPLICATION_STATE) && !(info.flags & GED_CAP_DB_WRITE) &&
	    contains_name({"env", "debug", "tol", "log", "delay", "set_output_script",
		"exit", "quit", "q", "man"}, name)) {
	info.route = "application";
	info.reason = "Application service outside database undo";
	if (BU_STR_EQUAL(name, "man"))
	    info.flags |= GED_CAP_PROCESS | GED_CAP_FILE_INPUT;
    }
    if ((BU_STR_EQUAL(info.route, "transaction") || BU_STR_EQUAL(info.route, "mixed")) &&
	    !(info.flags & GED_CAP_DECLARED_WRITE)) {
	info.route = "unsupported";
	info.reason = "Plugin has not declared database writes";
	info.flags &= ~(GED_CAP_SCOPE | GED_CAP_SEARCH_ACTION);
    }
    if ((info.flags & GED_CAP_DECLARED_READ_ONLY) && (info.flags & GED_CAP_DB_WRITE)) {
	info.route = "unsupported";
	info.reason = "Conflicting read-only and write capabilities";
	info.flags &= ~(GED_CAP_SCOPE | GED_CAP_SEARCH_ACTION);
    }
    if ((info.flags & GED_CAP_DB_WRITE) &&
	    (BU_STR_EQUAL(info.route, "query") || (BU_STR_EQUAL(info.route, "display") && !reviewed_write))) {
	info.route = "unsupported";
	info.reason = "Plugin declares a potential database write";
	info.flags &= ~GED_CAP_SCOPE;
    }
#ifndef BRLCAD_ENABLE_GED_REVISIONS
    info.flags &= ~(GED_CAP_SCOPE | GED_CAP_SEARCH_ACTION | GED_CAP_STAGED_FILE);
#endif
    return info;
}

size_t
ged_command_catalog(ged_command_visitor_t visit, void *data)
{
    const char * const *names = nullptr;
    size_t count = ged_cmd_list(&names);
    for (size_t i = 0; i < count; ++i) {
	if (visit) {
	    const auto info = command_policy(names[i]);
	    visit(&info, data);
	}
	bu_free((void *)names[i], "command");
    }
    bu_free((void *)names, "command list");
    return count;
}

int
ged_command_describe(int argc, const char **argv, struct ged_command_info *out)
{
    if (!out)
	return 0;
    *out = {"", "unsupported", 0, "Unknown command or invalid arguments"};
    if (!argv || argc < 1)
	return 0;
    for (int i = 0; i < argc; ++i)
	if (!argv[i])
	    return 0;
    if (!ged_cmd_exists(argv[0]))
	return 0;
    *out = command_policy(argv[0]);
    if (argc > 1 && BU_STR_EQUAL(argv[0], "bot") && BU_STR_EQUAL(argv[1], "dump") &&
	    (command_policy("bot_dump").flags & GED_CAP_STAGED_FILE))
	out->flags |= GED_CAP_STAGED_FILE | GED_CAP_FILE_OUTPUT;
#ifdef BRLCAD_ENABLE_GED_REVISIONS
    /* A staged transfer owns its pathname. Raw execution in a revision
     * group (including nested actions) must still reject these forms. */
    int start = BU_STR_EQUAL(argv[0], "db") ? 1 : 0;
    if (argc >= start + 3 && (out->flags & GED_CAP_DECLARED_WRITE) &&
	    !BU_STR_EQUAL(out->route, "unsupported")) {
	const char **args = argv + start;
	int n = argc - start;
	bool rename = BU_STR_EQUAL(args[0], "mvall") || (!start && BU_STR_EQUAL(args[0], "move_all"));
	bool pairs = rename && ((n == 3 && contains_name({"-f", "-fn", "-nf"}, args[1])) ||
		(n == 4 && ((BU_STR_EQUAL(args[1], "-n") && BU_STR_EQUAL(args[2], "-f")) ||
			    (BU_STR_EQUAL(args[1], "-f") && BU_STR_EQUAL(args[2], "-n")))));
	bool density = BU_STR_EQUAL(args[0], "mater") && contains_name({"-d", "density"}, args[1]);
	bool input = density && BU_STR_EQUAL(args[2], "import") &&
		(n == 4 || (n == 5 && BU_STR_EQUAL(args[3], "-v")));
	bool output = density && n == 4 && BU_STR_EQUAL(args[2], "export");
	if (pairs || input || output) {
	    out->route = "unsupported";
	    out->reason = "Requires private file transfer";
	    out->flags &= ~(GED_CAP_SCOPE | GED_CAP_FILE_INPUT | GED_CAP_FILE_OUTPUT);
	    out->flags |= GED_CAP_STAGED_FILE | (output ? GED_CAP_FILE_OUTPUT : GED_CAP_FILE_INPUT);
	    if (output || (pairs && !BU_STR_EQUAL(args[1], "-f")) || (pairs && n == 4))
		out->flags &= ~GED_CAP_DB_WRITE;
	    return 1;
	}
    }
#endif
    /* view_func can delegate to legacy file and command handlers. Only
     * expose camera controls. Cache administration is not a view edit. */
    if ((BU_STR_EQUAL(argv[0], "view_func") && (argc < 2 ||
		!contains_name({"ae", "aet", "center", "eye", "size", "quat", "ypr"}, argv[1]))) ||
	    (BU_STR_EQUAL(argv[0], "lod") && argc > 1 &&
	     !contains_name({"on", "off", "enabled", "csg", "mesh", "scale", "point_scale",
		     "curve_scale", "texture_error", "bot_threshold"}, argv[1]))) {
	out->route = "unsupported";
	out->reason = "Unreviewed camera or level of detail operation";
	return 1;
    }
    /* File reports leave the database unchanged. They are standalone
     * queries, but a group rollback cannot retract their output. */
    if (contains_name({"tree", "stat", "lc"}, argv[0])) {
	bool stat_cmd = BU_STR_EQUAL(argv[0], "stat");
	const char output = BU_STR_EQUAL(argv[0], "lc") ? 'f' : 'o';
	for (int i = 1; i < argc; ++i) {
	    const char *arg = argv[i];
	    if (BU_STR_EQUAL(arg, "--"))
		break;
	    if (arg[0] != '-')
		continue;
	    const char *opt = arg + 1;
	    if (*opt == '-')
		++opt;
	    /* Filter expressions such as "-name foo" are single operands,
	     * not bundles containing the output switch. */
	    if (stat_cmd && (BU_STR_EQUAL(opt, "filter") ||
		    BU_STR_EQUAL(opt + strspn(opt, "vqr"), "F"))) {
		if (i+1 < argc && strchr(argv[i+1], ' ') &&
			bu_strncmp(argv[i+1], "-o", 2) && bu_strncmp(argv[i+1], "--output-file", 13))
		    ++i;
		continue;
	    }
	    if (stat_cmd && !bu_strncmp(opt, "filter=", 7))
		continue;
	    if (stat_cmd && !bu_strncmp(opt, "columns", 7))
		continue;
	    if (stat_cmd && (!bu_strncmp(opt, "sort-order", 10) || BU_STR_EQUAL(opt, "verbosity")))
		continue;
	    for (; *opt; ++opt) {
		if (*opt == output) {
		    out->flags |= GED_CAP_FILE_OUTPUT;
		    out->flags &= ~GED_CAP_SCOPE;
		    out->reason = "Report files are outside group rollback";
		    return 1;
		}
		if ((stat_cmd && strchr("FCS", *opt)) ||
			(BU_STR_EQUAL(argv[0], "tree") && strchr("di", *opt)))
		    break;
	    }
	}
    }
    /* Evaluated shading creates and deletes a temporary database BREP.
     * Account for attached, separate and bundled getopt arguments. */
    if (contains_name({"draw", "e", "E", "B", "blast", "redraw"}, argv[0])) {
	for (int i = 1; i < argc; ++i) {
	    if (argv[i][0] != '-')
		continue;
	    const char *value = nullptr;
	    if (BU_STR_EQUAL(argv[i], "--mode") || !bu_strncmp(argv[i], "--mode=", 7))
		value = argv[i] + strlen("--mode");
	    else if (argv[i][1] != '-') {
		const char *mode = strchr(argv[i]+1, 'm');
		if (mode)
		    value = mode + 1;
	    }
	    if (!value)
		continue;
	    if (!*value && i+1 < argc)
		value = argv[i+1];
	    if (*value == '=')
		++value;
	    if (strtol(value, nullptr, 10) == 3) {
		out->flags |= GED_CAP_DB_WRITE | GED_CAP_DISPATCH;
		out->route = "unsupported";
		out->reason = "Evaluated shading requires temporary geometry";
		return 1;
	    }
	}
    }
    if (BU_STR_EQUAL(out->route, "unsupported"))
	return 1;
    if (ged_revision_accepts(argc, argv)) {
	out->route = "transaction";
	out->flags |= GED_CAP_SCOPE;
	if (BU_STR_EQUAL(argv[0], "search"))
	    out->flags |= GED_CAP_SEARCH_ACTION;
	out->flags &= ~(GED_CAP_FILE_INPUT | GED_CAP_FILE_OUTPUT);
    } else if (BU_STR_EQUAL(argv[0], "bb")) {
	out->route = "query";
	out->flags &= ~GED_CAP_DB_WRITE;
#ifdef BRLCAD_ENABLE_GED_REVISIONS
	out->flags |= GED_CAP_SCOPE;
#endif
    } else if (BU_STR_EQUAL(argv[0], "search")) {
	bool action = false;
	for (int i = 1; i < argc; ++i)
	    if (BU_STR_EQUAL(argv[i], "-exec"))
		action = true;
	if (!action) {
	    out->route = "query";
	    out->flags &= ~(GED_CAP_DB_WRITE | GED_CAP_DISPATCH);
#ifdef BRLCAD_ENABLE_GED_REVISIONS
	    out->flags |= GED_CAP_SCOPE;
#endif
	}
    }
    if (BU_STR_EQUAL(out->route, "mixed") ||
	    (BU_STR_EQUAL(out->route, "transaction") && !(out->flags & GED_CAP_SCOPE))) {
	out->route = "unsupported";
	out->reason = "No reviewed transaction for this invocation";
	out->flags &= ~(GED_CAP_SCOPE | GED_CAP_SEARCH_ACTION);
    }
    return 1;
}

#ifdef BRLCAD_ENABLE_GED_REVISIONS
namespace {
/* A semicolon closes one action. Compile nested search actions into a
 * private callback table so librt only sees its ordinary flat grammar.
 * A {} in the nested search predicates belongs to the caller. Placeholders
 * in its actions must survive until that search visits its own matches. */
using search_table = std::map<std::string, std::vector<std::string>>;

static bool
search_action(int argc, const char **argv)
{
    if (argc < 1)
	return false;
    if (BU_STR_EQUAL(argv[0], "db"))
	return argc > 1 && eligible_action(argv[1]) && revision_match("db", argv[1]);
    return eligible_action(argv[0]);
}

static bool
search_plan(int argc, const char **argv, int &i, unsigned depth,
	search_table *table, std::vector<std::string> *plan)
{
    if (depth > 4)
	return false;
    bool found = false;
    while (i < argc && !BU_STR_EQUAL(argv[i], ";")) {
	if (plan)
	    plan->emplace_back(argv[i]);
	if (!BU_STR_EQUAL(argv[i++], "-exec"))
	    continue;
	if (i >= argc)
	    return false;
	found = true;
	if (BU_STR_EQUAL(argv[i], "search")) {
	    if (plan) {
		std::string id = std::to_string(table->size());
		plan->emplace_back("search");
		plan->push_back(id);
		while (i < argc && !BU_STR_EQUAL(argv[i], "-exec") && !BU_STR_EQUAL(argv[i], ";"))
		    plan->emplace_back(argv[i++]);
		auto &nested = (*table)[id];
		if (!search_plan(argc, argv, i, depth+1, table, &nested))
		    return false;
	    } else if (!search_plan(argc, argv, i, depth+1, nullptr, nullptr)) {
		return false;
	    }
	} else {
	    if (!search_action(argc-i, argv+i))
		return false;
	    while (i < argc && !BU_STR_EQUAL(argv[i], ";")) {
		if (BU_STR_EQUAL(argv[i], "-exec"))
		    return false;
		if (plan)
		    plan->emplace_back(argv[i]);
		++i;
	    }
	}
	if (i >= argc || !BU_STR_EQUAL(argv[i], ";"))
	    return false;
	if (plan)
	    plan->emplace_back(";");
	++i;
    }
    return found;
}

bool
search_actions(int argc, const char **argv)
{
    int i = 0;
    return search_plan(argc, argv, i, 1, nullptr, nullptr) && i == argc;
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
    if (BU_STR_EQUAL(argv[0], "bb"))
	return ged_bb_writes(argc, argv);
    if (BU_STR_EQUAL(argv[0], "search") && argc > 2)
	return search_actions(argc, argv);
#endif
    if (!revision_match(argv[0], argc > 1 ? argv[1] : nullptr))
	return 0;
    /* The human builder also offers stdin prompts, random crowds, and
     * local file options. Only admit a single automatic figure. */
    if (BU_STR_EQUAL(argv[0], "human") && argc > 1) {
	if (!BU_STR_EQUAL(argv[1], "-A") && !BU_STR_EQUAL(argv[1], "-H"))
	    return 0;
	int end = BU_STR_EQUAL(argv[1], "-A") ? 2 : 3;
	if (argc < end || (end == 3 && argv[2][0] == '-'))
	    return 0;
	return argc == end || (argc == end+1 && argv[end][0] != '-');
    }
    if (BU_STR_EQUAL(argv[0], "tire")) {
	for (int i = 1; i < argc; ++i)
	    if (argv[i][0] == '-' && strstr(argv[i], "file"))
		return 0;
    }
    /* Creating an annotation normally draws it too. Only admit the
     * explicit database-only form with the switch before any operands. */
    if (BU_STR_EQUAL(argv[0], "annotate") && argc > 2) {
	int option = BU_STR_EQUAL(argv[1], "dimension") ? 3 : 2;
	return option < argc && (BU_STR_EQUAL(argv[option], "-D") ||
		BU_STR_EQUAL(argv[option], "--no-draw"));
    }
    /* Validate the forwarded arguments too. In particular, db mvall
     * must not re-enable file-driven rename through the dispatcher. */
    if (BU_STR_EQUAL(argv[0], "db") && !BU_STR_EQUAL(argv[1], "touch") &&
	    !BU_STR_EQUAL(argv[1], "timestamp"))
	return ged_revision_accepts(argc - 1, argv + 1);
    if (BU_STR_EQUAL(argv[0], "mater") && argc > 1)
	return !contains_name({"density", "-d"}, argv[1]) ||
	    (argc == 3 && BU_STR_EQUAL(argv[2], "clear")) ||
	    (argc >= 4 && BU_STR_EQUAL(argv[2], "set"));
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
    uint64_t worker = 0;
#ifdef BRLCAD_ENABLE_GED_REVISIONS
    search_table searches;
#endif
};

void
ged_revision_scope_free(ged_revision_scope *scope)
{
    delete scope;
}

static void
copy_projection(ged *task, ged *g)
{
    /* Tolerances are application settings. Inherit them in each private
     * context without including them in the published DB5 records. */
    auto *source = wdb_dbopen(g->dbip, RT_WDB_TYPE_DB_DEFAULT);
    auto *dest = wdb_dbopen(task->dbip, RT_WDB_TYPE_DB_DEFAULT);
    if (source && dest) {
	dest->wdb_tol = source->wdb_tol;
	dest->wdb_ttol = source->wdb_ttol;
    }
    /* Point placement consumes the caller's projection. Copy only the
     * numerical inputs, never the display manager, scene or live view.
     * Savepoints fork this same snapshot. */
    if (g->ged_gvp && task->ged_gvp) {
	auto dst = task->ged_gvp;
	auto src = g->ged_gvp;
	MAT_COPY(dst->gv_model2view, src->gv_model2view);
	MAT_COPY(dst->gv_view2model, src->gv_view2model);
	dst->gv_scale = src->gv_scale;
	dst->gv_width = src->gv_width;
	dst->gv_height = src->gv_height;
    }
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
    copy_projection(scope->task.get(), g);
    *out = scope.release();
    return BRLCAD_OK;
#else
    return BRLCAD_ERROR;
#endif
}

int
ged_revision_scope_snapshot(ged_revision_scope *scope, const char *path, uint64_t *token)
{
    if (!token)
	return BRLCAD_ERROR;
    *token = 0;
    if (!scope || scope->finished || scope->failed || scope->worker)
	return BRLCAD_ERROR;
    if (db_revision_export(scope->task->dbip, path) != DB_BATCH_OK)
	return BRLCAD_ERROR;
    static std::atomic<uint64_t> serial{0};
    do {
	scope->worker = ++serial;
    } while (!scope->worker);
    *token = scope->worker;
    return BRLCAD_OK;
}

int
ged_revision_scope_cancel_worker(ged_revision_scope *scope, uint64_t token)
{
    if (!scope || !token || scope->worker != token)
	return BRLCAD_ERROR;
    scope->worker = 0;
    return BRLCAD_OK;
}

int
ged_revision_scope_merge(ged_revision_scope *scope, uint64_t token, const char *path,
	size_t count, const char * const *outputs)
{
    if (ged_revision_scope_cancel_worker(scope, token) != BRLCAD_OK)
	return BRLCAD_ERROR;
    scope->failed = true;
    bu_vls_trunc(scope->result, 0);
    db_i *view = nullptr;
    if (db_revision_view_merge(scope->task->dbip, path, count, outputs, &view,
		scope->result) != DB_BATCH_OK)
	return BRLCAD_ERROR;
    ged_revision_scope::context next(ged_create(), ged_close);
    if (!next || ged_db_attach(next.get(), view) != BRLCAD_OK) {
	db_close(view);
	return BRLCAD_ERROR;
    }
    copy_projection(next.get(), scope->task.get());
    scope->task.swap(next);
    scope->failed = false;
    return BRLCAD_OK;
}

int
ged_revision_scope_savepoint(ged_revision_scope *scope)
{
    if (!scope || scope->worker || scope->finished || scope->failed)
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
    if (!scope || scope->worker || scope->finished || scope->saved.empty())
	return BRLCAD_ERROR;
    scope->task = std::move(scope->saved.back());
    scope->saved.pop_back();
    scope->failed = false;
    return BRLCAD_OK;
}

int
ged_revision_scope_release(ged_revision_scope *scope)
{
    if (!scope || scope->worker || scope->finished || scope->failed || scope->saved.empty())
	return BRLCAD_ERROR;
    scope->saved.pop_back();
    return BRLCAD_OK;
}

#ifdef BRLCAD_ENABLE_GED_REVISIONS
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

/* The legacy row readers deliberately skip some invalid records. A staged
 * import must instead fail the whole group, including earlier valid rows. */
static bool
revision_rows(ged_revision_scope *scope, const char *path, const std::string &op)
{
    auto db = scope->task->dbip;
    std::ifstream input(path);
    std::string line;
    std::map<std::string, std::string> seen;
    std::ostringstream colors;
    int last = -1;
    size_t row = 0;
    while (std::getline(input, line)) {
	++row;
	std::istringstream in(line);
	in >> std::ws;
	if (in.eof())
	    continue;
	bu_vls_trunc(scope->result, 0);
	bu_vls_printf(scope->result, "Invalid %s row %zu", op.c_str(), row);
	if (line.find('\0') != std::string::npos)
	    return false;
	std::string name, shader, extra;
	int a, b, c, d, e = 0;
	if (op == "rcodes") {
	    if (!(in >> a >> b >> c >> d))
		return false;
	    std::getline(in >> std::ws, name);
	    if (name.empty())
		return false;
	    name.erase(0, name.rfind('/') + 1);
	} else {
	    if (op == "rmater" && !(in >> std::quoted(name) >> std::quoted(shader)))
		return false;
	    if (!(in >> a >> b >> c >> d >> e) || in >> extra)
		return false;
	    if (op == "rcolors") {
		if (a <= last || b < a || c < 0 || c > 255 || d < 0 || d > 255 || e < 0 || e > 255)
		    return false;
		colors << "{" << a << " " << b << " " << c << " " << d << " " << e << "} ";
		last = b;
		continue;
	    }
	    if (a < 0 || a > 255 || b < 0 || b > 255 || c < 0 || c > 255 ||
		    d < 0 || d > 1 || e < 0 || e > 1)
		return false;
	}
	if (name.empty())
	    return false;
	std::ostringstream values;
	values << a << ' ' << b << ' ' << c << ' ' << d << ' ' << e << ' ' << shader;
	auto prior = seen.emplace(name, values.str());
	if (!prior.second) {
	    if (prior.first->second != values.str())
		return false;
	    continue;
	}
	auto dp = db_lookup(db, name.c_str(), LOOKUP_QUIET);
	if (!dp || !(dp->d_flags & RT_DIR_COMB))
	    return false;
	rt_db_internal intern;
	RT_DB_INTERNAL_INIT(&intern);
	if (rt_db_get_internal(&intern, dp, db, nullptr) < 0)
	    return false;
	if (intern.idb_type != ID_COMBINATION) {
	    rt_db_free_internal(&intern);
	    return false;
	}
	auto comb = static_cast<rt_comb_internal *>(intern.idb_ptr);
	if (op == "rcodes") {
	    if (!comb->region_flag) {
		rt_db_free_internal(&intern);
		return false;
	    }
	    comb->region_id = a;
	    comb->aircode = b;
	    comb->GIFTmater = c;
	    comb->los = d;
	} else {
	    bu_vls_strcpy(&comb->shader, shader == "-" ? "" : shader.c_str());
	    comb->rgb[0] = (unsigned char)a;
	    comb->rgb[1] = (unsigned char)b;
	    comb->rgb[2] = (unsigned char)c;
	    comb->rgb_valid = d;
	    comb->inherit = e;
	}
	if (rt_db_put_internal(dp, db, &intern) < 0)
	    return false;
    }
    bu_vls_trunc(scope->result, 0);
    if (!input.eof() || input.bad())
	return false;
    if (op != "rcolors")
	return !seen.empty();
    if (last < 0 || db5_update_attribute("_GLOBAL", "regionid_colortable", colors.str().c_str(), db))
	return false;
    db_mater_free(db);
    auto table = colors.str();
    db5_import_color_table(db, table.data());
    return true;
}

/* Inspect only the reachable combination graph. Do not make full database
 * snapshots or revalidate unrelated geometry for a text tree edit. */
static bool
revision_graph(db_i *db, directory *root, std::ostream *targets = nullptr)
{
    std::map<directory *, int> state;
    std::vector<std::pair<directory *, bool>> stack{{root, false}};
    while (!stack.empty()) {
	auto frame = stack.back();
	stack.pop_back();
	auto dp = frame.first;
	if (!dp)
	    return false;
	if (targets && !frame.second) {
	    /* Motion is stored on the parent edge, velocity on the body
	     * definition. Do not leak either change into another occurrence. */
	    if (dp->d_nref != (dp == root ? 0 : 1) || strchr(dp->d_namep, '\n') ||
		    strchr(dp->d_namep, '\r') || !(dp->d_flags & (RT_DIR_COMB | RT_DIR_SOLID)))
		return false;
	    *targets << dp->d_namep << '\n';
	}
	if (!(dp->d_flags & RT_DIR_COMB))
	    continue;
	int &mark = state[dp];
	if (frame.second) {
	    mark = 2;
	    continue;
	}
	if (mark == 1)
	    return false;
	if (mark == 2)
	    continue;
	mark = 1;
	stack.emplace_back(dp, true);
	rt_db_internal intern;
	RT_DB_INTERNAL_INIT(&intern);
	if (rt_db_get_internal(&intern, dp, db, nullptr) < 0)
	    return false;
	std::unique_ptr<rt_db_internal, decltype(&rt_db_free_internal)> guard(&intern, rt_db_free_internal);
	if (intern.idb_type != ID_COMBINATION)
	    return false;
	auto comb = static_cast<rt_comb_internal *>(intern.idb_ptr);
	if (targets && dp != root) {
	    const char *role = bu_avs_get(&intern.idb_avs, "simulate::type");
	    if (role && BU_STR_EQUAL(role, "region"))
		continue;
	}
	if (!comb->tree)
	    continue;
	auto collect = [](db_i *source, rt_comb_internal *, union tree *leaf,
		void *data, void *, void *, void *) {
	    auto pending = static_cast<decltype(stack) *>(data);
	    pending->emplace_back(db_lookup(source, leaf->tr_l.tl_name, LOOKUP_QUIET), false);
	};
	db_tree_funcleaf(db, comb, comb->tree, collect, &stack, nullptr, nullptr, nullptr);
    }
    return true;
}

/* Point reader conversion accepts non-numeric text as zero. Check the
 * captured file before handing it to the legacy importer. */
static bool
revision_points(const char *path, const char *format, const char *units, const char *size)
{
    std::string fmt(format);
    if (fmt.size() > 10 || fmt.find_first_not_of("xyzijksrgb") != std::string::npos)
	return false;
    for (char field : fmt)
	if (fmt.find(field) != fmt.rfind(field))
	    return false;
    char *end = nullptr;
    double radius = strtod(size, &end);
    if (*end || !std::isfinite(radius) || radius < 0)
	return false;
    double scale = strtod(units, &end);
    if (*end)
	scale = bu_mm_value(units);
    if (!std::isfinite(scale) || scale <= 0)
	return false;
    std::ifstream input(path);
    std::string line;
    size_t count = 0;
    while (std::getline(input, line)) {
	std::istringstream row(line);
	row >> std::ws;
	if (row.eof())
	    continue;
	for (char field : fmt) {
	    std::string token;
	    if (!(row >> token) || token.find('\0') != std::string::npos)
		return false;
	    double value = strtod(token.c_str(), &end);
	    if (*end || !std::isfinite(value) || !std::isfinite(value * scale) ||
		    (field == 's' && value < 0))
		return false;
	}
	row >> std::ws;
	if (!row.eof())
	    return false;
	++count;
    }
    return count && input.eof() && !input.bad();
}

static bool
revision_binary(ged_revision_scope *scope, const char *path, int argc, const char **argv)
{
    auto db = scope->task->dbip;
    if (argc == 3 && BU_STR_EQUAL(argv[1], "out") && !bu_file_exists(path, nullptr)) {
	auto dp = db_lookup(db, argv[2], LOOKUP_QUIET);
	if (!dp || dp->d_major_type != DB5_MAJORTYPE_BINARY_UNIF)
	    return false;
	rt_db_internal intern;
	RT_DB_INTERNAL_INIT(&intern);
	if (rt_db_get_internal(&intern, dp, db, nullptr) < 0)
	    return false;
	std::unique_ptr<rt_db_internal, decltype(&rt_db_free_internal)> guard(&intern, rt_db_free_internal);
	auto binary = static_cast<rt_binunif_internal *>(intern.idb_ptr);
	size_t stride = db5_type_sizeof_h_binu(binary->type);
	if (!stride || !binary->count || binary->count > SIZE_MAX / stride)
	    return false;
	std::ofstream output(path, std::ios::binary);
	output.write(reinterpret_cast<const char *>(binary->u.int8), binary->count * stride);
	output.close();
	return output.good();
    }
    if (argc != 4 || !BU_STR_EQUAL(argv[1], "in"))
	return false;
    std::string type(argv[2]);
    if (type.size() == 2 && (type[0] == 'h' || type[0] == 'n'))
	type.erase(0, 1);
    if (type.size() != 1 || !strchr("cCsSiIlLfd", type[0]))
	return false;
    size_t stride = strchr("cC", type[0]) ? 1 : strchr("sS", type[0]) ? 2 :
	strchr("iIf", type[0]) ? 4 : 8;
    std::ifstream input(path, std::ios::binary | std::ios::ate);
    std::streamoff length = input.tellg();
    if (length <= 0 || length % stride)
	return false;
    input.close();
    const char *args[] = {"bo", "-i", "u", argv[2], argv[3], path};
    return execute_in_scope(scope, 6, args) == BRLCAD_OK && db_lookup(db, argv[3], LOOKUP_QUIET);
}

static bool
revision_transfer(ged_revision_scope *scope, const char *path, int argc, const char **argv)
{
    if (!path || !*path || *path == '-' || !argv || argc < 1)
	return false;
    /* Only accept canonical options from the host. Never forward a second
     * destination, including bundled switches, to the raw report plugin. */
    if (argv[0] && contains_name({"tree", "lc", "stat"}, argv[0])) {
	bool tree = BU_STR_EQUAL(argv[0], "tree");
	bool lc = BU_STR_EQUAL(argv[0], "lc");
	const char *flags = tree ? "cav" : lc ? "dmsrz012345" : "vqr";
	const char *values = tree ? "di" : lc ? "" : "FCS";
	std::vector<const char *> args{argv[0], lc ? "-f" : "-o", path};
	int objects = 0;
	for (int i = 1; i < argc; ++i) {
	    const char *arg = argv[i];
	    if (!arg || !*arg)
		return false;
	    args.push_back(arg);
	    if (*arg != '-') {
		++objects;
		auto dp = db_lookup(scope->task->dbip, arg, LOOKUP_QUIET);
		if ((lc && !dp) || (tree && (!dp || !revision_graph(scope->task->dbip, dp))))
		    return false;
		continue;
	    }
	    if (objects || !arg[1] || arg[2])
		return false;
	    if (strchr(flags, arg[1]))
		continue;
	    if (!strchr(values, arg[1]) || ++i == argc || !argv[i] || !*argv[i])
		return false;
	    const char *value = argv[i];
	    if (tree && (strspn(value, "0123456789") != strlen(value) || strlen(value) > 5 ||
			(arg[1] == 'i' && strtol(value, nullptr, 10) > 256)))
		return false;
	    if (*value == '-' && (arg[1] != 'F' || !strchr(value, ' ')))
		return false;
	    args.push_back(value);
	}
	return objects && (!lc || objects == 1) &&
	    execute_in_scope(scope, (int)args.size(), args.data()) == BRLCAD_OK &&
	    bu_file_exists(path, nullptr);
    }
    for (int i = 0; i < argc; ++i)
	if (!argv[i] || !*argv[i] || *argv[i] == '-')
	    return false;
    auto db = scope->task->dbip;
    std::string op(argv[0]);
    if (op == "mvall" && (argc == 1 || (argc == 2 && BU_STR_EQUAL(argv[1], "preview")))) {
	/* The legacy file reader skips malformed rows and truncates long
	 * lines. A revision must account for every requested rename. */
	std::ifstream input(path);
	std::string line;
	bool any = false;
	while (std::getline(input, line)) {
	    std::istringstream row(line.substr(0, line.find('#')));
	    std::string from, to, extra;
	    if (!(row >> from))
		continue;
	    if (!(row >> to) || (row >> extra) || from[0] == '-' || to[0] == '-' ||
		    line.find('\0') != std::string::npos) {
		bu_vls_strcat(scope->result, "Expected two names per rename row");
		return false;
	    }
	    std::vector<const char *> args{"mvall"};
	    if (argc == 2)
		args.push_back("-n");
	    args.push_back(from.c_str());
	    args.push_back(to.c_str());
	    if (execute_in_scope(scope, (int)args.size(), args.data()) != BRLCAD_OK)
		return false;
	    any = true;
	}
	return any && input.eof() && !input.bad();
    }
    if (op == "mater" && argc == 2 && contains_name({"import", "export"}, argv[1])) {
	const char *args[] = {"mater", "-d", argv[1], path};
	return execute_in_scope(scope, 4, args) == BRLCAD_OK;
    }
    if (op == "mater" && argc == 2 && BU_STR_EQUAL(argv[1], "validated")) {
	const char *args[] = {"mater", "-d", "import", "-v", path};
	return execute_in_scope(scope, 5, args) == BRLCAD_OK;
    }
    if (op == "rcodes" || op == "rmater" || op == "rcolors")
	return argc == 1 && revision_rows(scope, path, op);
    if (op == "bo")
	return revision_binary(scope, path, argc, argv);
    if (op == "dup" && argc <= 2) {
	const char *args[] = {"dup", path, argc == 2 ? argv[1] : nullptr};
	return execute_in_scope(scope, argc + 1, args) == BRLCAD_OK;
    }
    if (op == "make_pnts" && argc == 5 && revision_points(path, argv[2], argv[3], argv[4])) {
	const char *args[] = {"make_pnts", argv[1], path, argv[2], argv[3], argv[4]};
	return execute_in_scope(scope, 6, args) == BRLCAD_OK && db_lookup(db, argv[1], LOOKUP_QUIET);
    }
    if (op == "simulation_targets") {
	if (argc != 2 || bu_file_exists(path, nullptr))
	    return false;
	auto root = db_lookup(db, argv[1], LOOKUP_QUIET);
	if (!root || !(root->d_flags & RT_DIR_COMB) || !revision_graph(db, root))
	    return false;
	db_update_nref(db);
	std::ofstream targets(path);
	if (!targets || !revision_graph(db, root, &targets)) {
	    bu_vls_strcat(scope->result, "Simulation needs a top-level assembly with unshared parents and bodies");
	    return false;
	}
	targets.close();
	return targets.good();
    }
    if (op == "rtree") {
	auto dp = argc == 2 ? db_lookup(db, argv[1], LOOKUP_QUIET) : nullptr;
	if (!dp || !(dp->d_flags & RT_DIR_COMB))
	    return false;
	std::ifstream input(path);
	std::string tree_text;
	if (!std::getline(input, tree_text, '\0') || !input.eof() || input.bad())
	    return false;
	const char *args[] = {"adjust", argv[1], "tree", tree_text.c_str()};
	if (execute_in_scope(scope, 4, args) != BRLCAD_OK)
	    return false;
	if (!revision_graph(db, db_lookup(db, argv[1], LOOKUP_QUIET))) {
	    bu_vls_strcat(scope->result, "Combination contains a cycle or missing reference");
	    return false;
	}
	return true;
    }
    if (op == "concat" || op == "dbconcat") {
	if (argc > 2 || (argc == 2 && strchr(argv[1], '/')))
	    return false;
	const char *args[] = {"concat", "-p", path, argc == 2 ? argv[1] : nullptr};
	return execute_in_scope(scope, argc+2, args) == BRLCAD_OK;
    }
    if (bu_file_exists(path, nullptr))
	return false;
    if (op == "dump")
	return argc == 1 && db_revision_export(db, path) == DB_BATCH_OK;
    if (op == "wcolors") {
	if (argc != 1)
	    return false;
	std::ofstream output(path);
	for (auto m = db_mater_head(db); m; m = m->mt_forw)
	    output << m->mt_low << ' ' << m->mt_high << ' ' << int(m->mt_r)
		<< ' ' << int(m->mt_g) << ' ' << int(m->mt_b) << '\n';
	output.close();
	return output.good();
    }
    if (op == "graph" || op == "bot_dump") {
	/* Rebuild options from data, never forward user-selected output
	 * switches, directories, material sidecars or display callbacks. */
	bool graph = op == "graph";
	if (argc < 3)
	    return false;
	std::vector<const char *> args;
	if (graph) {
	    if (!contains_name({"json", "svg", "ascii", "plain"}, argv[1]))
		return false;
	    args = {"graph", "--format", argv[1]};
	    if (!BU_STR_EQUAL(argv[2], "all")) {
		if (strspn(argv[2], "0123456789") != strlen(argv[2]) || strlen(argv[2]) > 6)
		    return false;
		args.insert(args.end(), {"--depth", argv[2]});
	    }
	} else {
	    if (!contains_name({"stl", "obj", "glb", "gltf", "dxf", "sat"}, argv[1]) ||
		    !contains_name({"ascii", "binary"}, argv[2]))
		return false;
	    args = {"bot", "dump", "--no-materials", "-t", argv[1], "-o", path};
	    if (BU_STR_EQUAL(argv[2], "binary")) {
		if (!BU_STR_EQUAL(argv[1], "stl"))
		    return false;
		args.push_back("-b");
	    }
	}
	for (int i = 3; i < argc; ++i) {
	    auto dp = db_lookup(db, argv[i], LOOKUP_QUIET);
	    if (!dp || !revision_graph(db, dp))
		return false;
	    if (graph)
		args.push_back("--root-obj");
	    args.push_back(argv[i]);
	}
	if (graph)
	    args.push_back(path);
	return execute_in_scope(scope, (int)args.size(), args.data()) == BRLCAD_OK &&
	    bu_file_exists(path, nullptr);
    }
    bool table = contains_name({"idents", "regions", "solids"}, argv[0]);
    if (argc < 2 || (!table && !contains_name({"wmater", "wcodes", "keep"}, argv[0])))
	return false;
    std::vector<const char *> args{argv[0]};
    args.push_back(path);
    for (int i = 1; i < argc; ++i) {
	auto dp = db_lookup(db, argv[i], LOOKUP_QUIET);
	if (!dp || ((table || op == "keep" || op == "wcodes") && !revision_graph(db, dp)))
	    return false;
	args.push_back(argv[i]);
    }
    int status = execute_in_scope(scope, (int)args.size(), args.data());
    if (op == "keep")
	db_update_nref(db);
    return status == BRLCAD_OK && bu_file_exists(path, nullptr);
}

/* Predicate false is not a GED error. Latch errors independently so -o,
 * negation or quiet mode cannot turn partial edits into a successful batch. */
static int
run_action(int argc, const char **argv, void *context, void *data)
{
    auto scope = static_cast<ged_revision_scope *>(data);
    if (scope->failed)
	return 0;
    if (context == scope->task.get() && argc >= 3 && BU_STR_EQUAL(argv[0], "search")) {
	try {
	    auto it = scope->searches.find(argv[1]);
	    if (it != scope->searches.end() && BU_STR_EQUAL(argv[2], "search")) {
		/* In a nested action -Q must not convert an invalid path or
		 * expression into success after earlier writes. Preserve other
		 * leading search flags and the outer command's quiet behavior. */
		std::vector<const char *> args{argv[2]};
		std::vector<std::string> flags;
		flags.reserve(argc);
		int j = 3;
		for (; j < argc; ++j) {
		    const char *arg = argv[j];
		    if (*arg != '-' || !arg[1] || strspn(arg+1, "aQv") != strlen(arg+1))
			break;
		    std::string flag("-");
		    for (++arg; *arg; ++arg)
			if (*arg != 'Q')
			    flag += *arg;
		    if (flag.size() > 1) {
			flags.push_back(flag);
			args.push_back(flags.back().c_str());
		    }
		}
		args.insert(args.end(), argv+j, argv+argc);
		for (auto &a : it->second)
		    args.push_back(a.c_str());
		if (execute_in_scope(scope, (int)args.size(), args.data()) == BRLCAD_OK && !scope->failed)
		    return 1;
	    }
	} catch (...) {
	    /* Keep errors latched across predicate negation and short circuiting. */
	}
    } else if (context == scope->task.get() && search_action(argc, argv) &&
	    ged_revision_accepts(argc, argv) && execute_in_scope(scope, argc, argv) == BRLCAD_OK) {
	return 1;
    }
    scope->failed = true;
    bu_vls_strcat(scope->result, " search -exec failed; all actions discarded");
    return 0;
}
#endif

int
ged_revision_scope_file(ged_revision_scope *scope, const char *path, int argc, const char **argv)
{
#ifdef BRLCAD_ENABLE_GED_REVISIONS
    if (!scope || scope->worker || scope->finished || scope->failed)
	return BRLCAD_ERROR;
    bu_vls_trunc(scope->result, 0);
    try {
	if (revision_transfer(scope, path, argc, argv))
	    return BRLCAD_OK;
    } catch (...) {
	/* No C++ exception may escape the C API. */
    }
    scope->failed = true;
    if (!bu_vls_strlen(scope->result))
	bu_vls_strcat(scope->result, "Invalid or failed private file transfer");
#else
    (void)scope; (void)path; (void)argc; (void)argv;
#endif
    return BRLCAD_ERROR;
}

int
ged_revision_scope_exec(ged_revision_scope *scope, int argc, const char *argv[])
{
    if (!scope || scope->worker || scope->finished || scope->failed)
	return BRLCAD_ERROR;
#ifdef BRLCAD_ENABLE_GED_REVISIONS
    bu_vls_trunc(scope->result, 0);
    ged_command_info info;
    if (!ged_command_describe(argc, argv, &info) || !(info.flags & GED_CAP_SCOPE)) {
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
    if (BU_STR_EQUAL(argv[0], "search") && BU_STR_EQUAL(info.route, "transaction")) {
	scope->searches.clear();
	try {
	    int i = 0;
	    std::vector<std::string> plan;
	    if (search_plan(argc, argv, i, 1, &scope->searches, &plan) && i == argc) {
		std::vector<const char *> args;
		for (auto &a : plan)
		    args.push_back(a.c_str());
		int ret = execute_in_scope(scope, (int)args.size(), args.data());
		scope->searches.clear();
		return scope->failed ? BRLCAD_ERROR : ret;
	    }
	} catch (...) {
	    bu_vls_strcat(scope->result, "Cannot prepare nested search");
	}
	scope->failed = true;
	return BRLCAD_ERROR;
    }
    /* Legacy reviewed queries must not modify the staged view either. */
    db_read_scope *read = nullptr;
    if (BU_STR_EQUAL(info.route, "query") && !(info.flags & GED_CAP_DECLARED_READ_ONLY) &&
	    db_read_scope_begin(scope->task->dbip, &read) != DB_BATCH_OK) {
	scope->failed = true;
	bu_vls_strcat(scope->result, "Cannot establish read scope");
	return BRLCAD_ERROR;
    }
    int status = execute_in_scope(scope, argc, argv);
    if (read && db_read_scope_end(read) != DB_BATCH_OK) {
	scope->failed = true;
	bu_vls_strcat(scope->result, "Database write denied during staged query");
    }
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
    if (!scope || scope->worker || scope->failed || scope->finished || !scope->saved.empty())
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
