/*                       C O M M A N D S . H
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
/** @addtogroup libged
 *
 * Geometry EDiting Library Commands
 *
 */
/** @{ */
/** @file ged/commands.h */
/** @} */

#ifndef GED_COMMANDS_H
#define GED_COMMANDS_H

#include "common.h"
#include "ged/defines.h"


__BEGIN_DECLS

/** @addtogroup ged_plugins */
/** @{ */
/** Unit of work requested on the application owner's thread. */
typedef int (*ged_exec_owner_task_t)(void *task_data);

/**
 * Run the task exactly once, synchronously, and return its result. Run it
 * inline if already on the owner thread. Never retain the task or its data.
 */
typedef int (*ged_exec_owner_dispatch_t)(void *client_data,
	ged_exec_owner_task_t task, void *task_data);

/** Potential effects and reviewed permissions. GED enforces read-only
 * access to the attached database unless the plugin declares writes.
 * Only reviewed commands are eligible for revision dispatch. */
#define GED_COMMAND_EFFECT_METADATA 1
enum ged_command_capability {
    GED_CAP_DB_READ = 1,
    GED_CAP_DB_WRITE = 2,
    GED_CAP_VIEW = 4,
    GED_CAP_FILE_INPUT = 8,
    GED_CAP_FILE_OUTPUT = 16,
    GED_CAP_PROCESS = 32,
    GED_CAP_INTERACTIVE = 64,
    GED_CAP_DISPATCH = 128,
    GED_CAP_SCOPE = 256,
    GED_CAP_SEARCH_ACTION = 512,
    GED_CAP_DECLARED_WRITE = 1024,
    GED_CAP_DECLARED_READ_ONLY = 2048,
    /** Discovered without a revision routing decision in this build. */
    GED_CAP_UNREVIEWED = 4096,
    GED_CAP_STAGED_FILE = 8192,
    GED_CAP_APPLICATION_STATE = 16384,
    GED_CAP_DEPRECATED = 32768
};

struct ged_command_info {
    const char *name;
    const char *route;
    unsigned flags;
    const char *reason;
};

/** Visit each discovered public command once, including unreviewed plugins.
 * The entry and name are valid only during the callback. Resolve mixed
 * commands with the actual arguments before dispatch. */
typedef void (*ged_command_visitor_t)(const struct ged_command_info *, void *);
GED_EXPORT extern size_t ged_command_catalog(ged_command_visitor_t visit, void *data);

/** Resolve a spelling and arguments, including installed plugin declarations.
 * Returns zero for unknown or malformed input. Always initializes a supplied
 * output. The name borrows argv[0]. Other strings are static. Does not validate syntax. */
GED_EXPORT extern int ged_command_describe(int argc, const char **argv, struct ged_command_info *out);

struct db_batch;
/** One supported routing prefix. A null subcommand denotes a standalone
 * command. Entries describe this build's transaction policy, independent
 * of plugin availability and argument validation by individual commands. */
struct ged_revision_rule {
    const char *name;
    const char *subcommand;
};

/** Return the number of rules and optionally a borrowed static array.
 * A build without revision command support returns zero and NULL. */
GED_EXPORT extern size_t ged_revision_commands(const struct ged_revision_rule **out);

/** Test an invocation for revision routing before dispatch. This does
 * not validate syntax, object names or eligibility of the live database. */
GED_EXPORT extern int ged_revision_accepts(int argc, const char *argv[]);

/** Test standalone command names. For mixed plugins use ged_revision_accepts. */
GED_EXPORT extern int ged_revision_command(const char *name);

/** Owner-thread group of GED calls on one disposable revision view.
 * The source context and database must stay open and idle until free.
 * Each successful exec sees all previous writes. Read the command result
 * on the source context. Any command error or GED_MORE
 * poisons the group until rollback to a prior savepoint.
 * Prepare at most once, then free the scope before committing the returned
 * batch. Free without preparing to abort. No host or file side effects
 * can be rolled back. This does not change ordinary ged_exec semantics. */
struct ged_revision_scope;
GED_EXPORT extern int ged_revision_scope_open(struct ged *, struct ged_revision_scope **);
GED_EXPORT extern int ged_revision_scope_exec(struct ged_revision_scope *, int, const char **);
/** Owner-thread LIFO savepoints. A successful push stores an independent
 * directory and the detached DB5 records only. Rollback consumes the top
 * savepoint and clears a latched command error. Release consumes the top
 * savepoint and keeps the writes. Resolve all savepoints before prepare.
 * Failed stack operations leave both the view and stack unchanged.
 * Only database state is covered. No shell or external effects are saved. */
GED_EXPORT extern int ged_revision_scope_savepoint(struct ged_revision_scope *);
GED_EXPORT extern int ged_revision_scope_rollback(struct ged_revision_scope *);
GED_EXPORT extern int ged_revision_scope_release(struct ged_revision_scope *);

GED_EXPORT extern int ged_revision_scope_prepare(struct ged_revision_scope *, struct db_batch **);
/** Transfer data to/from an application-owned private path. Never pass
 * a public destination. Inputs must remain immutable, outputs must be new.
 * argv is the operation followed by its object names or concat prefix.
 * The caller publishes outputs only after successful database commit. */
#define GED_REVISION_FILES 1
GED_EXPORT extern int ged_revision_scope_file(struct ged_revision_scope *,
	const char *path, int argc, const char **argv);

/** Freeze an unfinished scope and export its unpublished state to a new
 * DB5 path. Only the owner thread may use these calls. The caller owns
 * the file and must keep worker output immutable during merge. A token
 * belongs to exactly one snapshot. Cancel releases the freeze without
 * changing the scope. A failed merge requires rollback or abort. */
#define GED_REVISION_WORKERS 1
GED_EXPORT extern int ged_revision_scope_snapshot(struct ged_revision_scope *,
	const char *path, uint64_t *token);
GED_EXPORT extern int ged_revision_scope_cancel_worker(struct ged_revision_scope *, uint64_t token);
GED_EXPORT extern int ged_revision_scope_merge(struct ged_revision_scope *, uint64_t token,
	const char *result, size_t count, const char * const *outputs);

GED_EXPORT extern void ged_revision_scope_free(struct ged_revision_scope *);

/** Execute on an isolated DB5 revision view and return the normal GED
 * result and status. A successful edit returns an unpublished batch.
 * Commit it once with db_batch_commit or discard it with db_batch_free.
 * Queries, errors and GED_MORE return no batch. Retry GED_MORE with the
 * full command. As for ged_exec, supply a null-terminated argv array. */
GED_EXPORT extern int ged_revision_prepare(struct ged *gedp, int argc,
	const char *argv[], struct db_batch **out);

/** Execute plugin based command */
#if !defined(GED_PLUGIN) && !defined(GED_EXEC_NORAW)
GED_EXPORT extern int ged_exec(struct ged *gedp, int argc, const char *argv[]);
#endif

/** Install or clear the dispatcher while GED is idle. The application owns
 * client_data until the dispatcher is cleared. Command bodies still execute
 * on the calling thread; callbacks and dispatched services run on the owner. */
GED_EXPORT extern int ged_exec_owner_dispatch_set(struct ged *gedp,
	ged_exec_owner_dispatch_t dispatch, void *client_data);

/** Report whether an application owner dispatcher is installed. */
GED_EXPORT extern int ged_exec_owner_dispatch_configured(const struct ged *gedp);

/** Return the task result, running inline if no dispatcher is installed.
 * Return BRLCAD_ERROR if dispatch fails to execute the task. */
GED_EXPORT extern int ged_exec_owner_invoke(struct ged *gedp,
	ged_exec_owner_task_t task, void *task_data);

/** Request cooperative cancellation of the active outer GED command. */
GED_EXPORT extern int ged_exec_cancel_request(struct ged *gedp);

/** Report whether the active GED command has been asked to stop. */
GED_EXPORT extern int ged_exec_cancel_requested(const struct ged *gedp);

/** Report whether an outer GED command is executing. */
GED_EXPORT extern int ged_exec_active(const struct ged *gedp);
/** @} */

/* LIBGED maintains this list - callers should regard it as read only.  This
 * list will change (size and pointers to individual command strings if
 * commands are added or removed - caller is responsible for performing a new
 * call to get an updated list and size if commands are altered.  */
GED_EXPORT size_t ged_cmd_list(const char * const **cmd_list);

/**
 * Discover dynamic GED commands once, even when BRLCAD_NO_PLUGIN_SCAN=1 or
 * GED_NO_PLUGIN_SCAN=1 suppresses automatic discovery. Call after
 * initialization, when ready to load plugins and their shared-library
 * dependencies. Other threads must not execute GED commands or query the
 * registry during this call.
 *
 * Returns BRLCAD_OK if all discovered plugins loaded, or BRLCAD_ERROR if any
 * failed. Repeated calls return the original result without rescanning.
 * A recursive call from a plugin being loaded returns BRLCAD_ERROR.
 * Diagnostics are available through ged_init_msgs().
 *
 * Loading plugins from a static host can load a second core-library copy.
 * Prefer shared core linkage when using plugins. Supported ELF linkers
 * accept -Wl,--exclude-libs,ALL on the host's final link to hide archive
 * symbols and reduce interposition. This also hides intentional archive
 * exports; it does not unify core state or make mixed linkage generally safe.
 */
GED_EXPORT int ged_load_plugins(void);

/* Report whether a string identifies a valid LIBGED command.
 *
 * Returns 1 if cmd is a valid GED command, else returns 0.
 */
GED_EXPORT int ged_cmd_exists(const char *cmd);

/* Determine whether cmd1 and cmd2 both refer to the same function pointer
 * (i.e., they are aliases for the same command.)
 *
 * Returns 1 if both cmd1 and cmd2 invoke the same LIBGED function, else
 * returns 0
 */
GED_EXPORT int ged_cmd_same(const char *cmd1, const char *cmd2);

/* Report whether a string identifies a valid LIBGED command.  If func is
 * non-NULL, check that cmd and func both refer to the same function pointer
 * (i.e., they are aliases for the same command.)
 *
 * If func is NULL, a 0 return indicates an valid GED command and non-zero
 * indicates an invalid command.
 *
 * If func is non-null:
 * 0 indicates both cmd and func strings invoke the same LIBGED function
 * 1 indicates that either or both of cmd and func were invalid GED commands
 * 2 indicates that both were valid commands, but they did not match.
 *
 * DEPRECATED - use ged_cmd_same and ged_cmd_exists instead.
 */
DEPRECATED GED_EXPORT int ged_cmd_valid(const char *cmd, const char *func);

/* Given a candidate cmd name, find the closest match to it among defined
 * GED commands.  Returns the bu_editdist distance between cmd and *ncmd
 * (0 if they match exactly - i.e. cmd does define a command.)
 *
 * Useful for suggesting corrections to commands which are not found.
 */
GED_EXPORT extern int
ged_cmd_lookup(const char **ncmd, const char *cmd);


/* Given a partial command string, analyze it and return possible command
 * completions of the seed string.  Typically this functionality is used to
 * implement "tab completion" or "tab expansion" features in applications.  The
 * possible completions are returned in the completions array, and the returned
 * value is the count of possible completions found.
 *
 * If completions array returned is non-NULL, caller is responsible for freeing
 * it using bu_argv_free.
 */
GED_EXPORT extern int
ged_cmd_completions(const char ***completions, const char *seed);

/* Given a object name or path string, analyze it and return possible
 * object-based completions.  Typically this functionality is used to implement
 * "tab completion" or "tab expansion" features in applications.  The possible
 * completions are returned in the completions array, and the returned value is
 * the count of possible completions found.
 *
 * If completions array returned is non-NULL, caller is responsible for freeing
 * it using bu_argv_free.
 */
GED_EXPORT extern int
ged_geom_completions(const char ***completions, struct bu_vls *cprefix, struct db_i *dbip, const char *seed);


/**
 * Use bu_editor to set up an editor for use with GED
 * commands that require launching a text editor.
 *
 * Will first try to respect environment variables (including looking for
 * terminal options to launch text editors normally used only in graphical
 * mode) and then fall back to lookups.
 *
 * Applications may supply their own argv array of editors to check using
 * app_editors_cnt and app_editors in the ged struct - see bu_editor
 * documentation for more details.
 */
GED_EXPORT extern int ged_set_editor(struct ged *gedp, int non_gui);

/**
 * Clear editor data set by ged_set_editor.  User specified app_editors data
 * is left unchanged.
 */
GED_EXPORT extern void ged_clear_editor(struct ged *gedp);


/* defined in track.c */
GED_EXPORT extern int ged_track2(struct bu_vls *log_str, struct rt_wdb *wdbp, const char *argv[]);


/* defined in wdb_importFg4Section.c */
GED_EXPORT int wdb_importFg4Section_cmd(void *data, int argc, const char *argv[]);


/* defined in inside.c */
GED_EXPORT extern int ged_inside_internal(struct ged *gedp,
					  struct rt_db_internal *ip,
					  int argc,
					  const char *argv[],
					  int arg,
					  char *o_name);


GED_EXPORT void draw_scene(struct bv_scene_obj *s, struct bview *v);


/** @} */


__END_DECLS


#endif /* GED_COMMANDS_H */

/*
 * Local Variables:
 * tab-width: 8
 * mode: C
 * indent-tabs-mode: t
 * c-file-style: "stroustrup"
 * End:
 * ex: shiftwidth=4 tabstop=8
 */
