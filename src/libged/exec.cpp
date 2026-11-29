/*                        E X E C . C P P
 * BRL-CAD
 *
 * Copyright (c) 2020-2026 United States Government as represented by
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

#include <string>
#include <mutex>

#include "bu/datetime.h"
#include "bu/path.h"
#include "bu/vls.h"
#include "ged.h"
#include "./ged_private.h"
#include "ged/event.h"
#include "./ged_event_private.h"
#include "./include/plugin.h"

extern "C" void libged_init(void);

extern "C" int
ged_exec_owner_dispatch_set(struct ged *gedp,
    ged_exec_owner_dispatch_t dispatch, void *client_data)
{
    if (!gedp || !gedp->i || !gedp->i->i)
	return 0;
    Ged_Internal *gedip = gedp->i->i;
    gedip->owner_dispatch = dispatch;
    gedip->owner_dispatch_data = dispatch ? client_data : NULL;
    return 1;
}

extern "C" int
ged_exec_owner_dispatch_configured(const struct ged *gedp)
{
    return gedp && gedp->i && gedp->i->i &&
	gedp->i->i->owner_dispatch;
}

extern "C" int
ged_exec_owner_invoke(struct ged *gedp, ged_exec_owner_task_t task,
    void *task_data)
{
    if (!task)
	return 0;
    if (!gedp || !gedp->i || !gedp->i->i)
	return task(task_data);
    Ged_Internal *gedip = gedp->i->i;
    return gedip->owner_dispatch ?
	gedip->owner_dispatch(gedip->owner_dispatch_data, task, task_data) :
	task(task_data);
}

extern "C" int
ged_exec_cancel_request(struct ged *gedp)
{
    if (!gedp || !gedp->i || !gedp->i->i ||
	!gedp->i->i->exec_active.load(std::memory_order_acquire))
	return 0;
    gedp->i->i->exec_cancel_requested.store(true,
	std::memory_order_release);
    return 1;
}

extern "C" int
ged_exec_cancel_requested(const struct ged *gedp)
{
    return gedp && gedp->i && gedp->i->i &&
	gedp->i->i->exec_active.load(std::memory_order_acquire) &&
	gedp->i->i->exec_cancel_requested.load(std::memory_order_acquire);
}

struct ged_exec_callback_context {
    struct bu_vls *result;
    bu_clbk_t callback;
    int argc;
    const char **argv;
    struct ged *gedp;
    void *client_data;
    bool completed;
};

static int
ged_exec_callback_on_owner(void *data)
{
    struct ged_exec_callback_context *context =
	(struct ged_exec_callback_context *)data;
    const int result = ged_clbk_exec(context->result, context->gedp,
	GED_CMD_RECURSION_LIMIT, context->callback, context->argc,
	context->argv, context->gedp, context->client_data);
    context->completed = true;
    return result;
}

static int
ged_exec_callback(struct ged *gedp, bu_clbk_t callback, void *client_data,
	int argc, const char *argv[])
{
    struct ged_exec_callback_context context = {
	gedp->ged_result_str, callback, argc, argv, gedp, client_data, false
    };
    const int result = ged_exec_owner_invoke(gedp, ged_exec_callback_on_owner, &context);
    if (!context.completed) {
	bu_vls_printf(gedp->ged_result_str, "owner-context command callback dispatch failed\n");
	return BRLCAD_ERROR;
    }
    return result;
}

extern "C" int
ged_exec_active(const struct ged *gedp)
{
    return gedp && gedp->i && gedp->i->i &&
	gedp->i->i->exec_active.load(std::memory_order_acquire);
}

extern "C" int
ged_exec(struct ged *gedp, int argc, const char *argv[])
{
    int cret = BRLCAD_OK;

    if (!gedp || !gedp->ged_results || !argc || !argv) {
	return BRLCAD_ERROR;
    }

    /* make sure argc and argv agree, no NULL args */
    for (int i = 0; i < argc; i++) {
	if (!argv[i]) {
	    if (i == (argc -1)) {
		// NULL termination, decrement argc and move on
		argc--;
	    } else {
		bu_log("INTERNAL ERROR: ged_exec() argv[%d] is NULL (argc=%d)\n", i, argc);
		return BRLCAD_ERROR;
	    }
	}
    }

    /* Ensure registry is initialized exactly once (thread-safe). */
    ged_ensure_initialized();

    double start = 0.0;
    const char *tstr = getenv("GED_EXEC_TIME");
    if (tstr) {
	start = bu_gettime();
    }

    /* Until we are successful, return an error */
    gedp->ged_results->ret = BRLCAD_ERROR;

    /* Normalize command name to basename */
    struct bu_vls cmdvls = BU_VLS_INIT_ZERO;
    bu_path_component(&cmdvls, argv[0], BU_PATH_BASENAME);
    std::string cmdname = bu_vls_cstr(&cmdvls);
    bu_vls_free(&cmdvls);

    /* Lookup command via generalized registry */
    bu_plugin_cmd_impl fn = bu_plugin_cmd_get(cmdname.c_str());
    if (!fn) {
        bu_vls_printf(gedp->ged_result_str, "unknown command: %s", cmdname.c_str());
	gedp->ged_results->ret = (BRLCAD_ERROR | GED_UNKNOWN);
	return gedp->ged_results->ret;
    }

    GED_CK_MAGIC(gedp);
    Ged_Internal *gedip = gedp->i->i;
    const bool outer_command = gedip->exec_stack.empty();
    if (outer_command) {
	gedip->exec_cancel_requested.store(false, std::memory_order_release);
	gedip->exec_active.store(true, std::memory_order_release);
    }
    gedip->exec_stack.push(cmdname);
    gedip->cmd_recursion_depth_cnt[cmdname]++;

    if (gedip->cmd_recursion_depth_cnt[cmdname] > GED_CMD_RECURSION_LIMIT) {
	bu_vls_printf(gedp->ged_result_str, "Recursion limit %d exceeded for command %s - aborted.  ged_exec call stack:\n", GED_CMD_RECURSION_LIMIT, cmdname.c_str());
	std::stack<std::string> lexec_stack = gedip->exec_stack;
	while (!lexec_stack.empty()) {
	    bu_vls_printf(gedp->ged_result_str, "%s\n", lexec_stack.top().c_str());
	    lexec_stack.pop();
	}
	gedp->ged_results->ret = BRLCAD_ERROR;
	gedip->cmd_recursion_depth_cnt[cmdname]--;
	gedip->exec_stack.pop();
	if (outer_command)
	    gedip->exec_active.store(false, std::memory_order_release);
	return gedp->ged_results->ret;
    }

    int event_batch_started = (ged_event_batch_begin(gedp) == GED_EVENT_OK);

    // Check for a pre-exec callback.
    bu_clbk_t f = NULL;
    void *d = NULL;
    if (!gedp->ged_skip_clbks && (ged_clbk_get(&f, &d, gedp, cmdname.c_str(), BU_CLBK_PRE) == BRLCAD_OK) && f) {
	cret = ged_exec_callback(gedp, f, d, argc, argv);
	if (cret != BRLCAD_OK) {
	    bu_log("error running %s pre-execution callback\n", cmdname.c_str());
	    gedp->ged_results->ret = cret;
	}
    }

    // TODO - if interactive command via cmd->i->interactive, don't execute
    // unless we have the necessary callbacks defined in gedp

    // Preliminaries complete - if the setup succeeded or wasn't needed, do the
    // actual command execution call
    if (cret == BRLCAD_OK)
	gedp->ged_results->ret = fn(gedp, argc, argv);

    // Command execution complete - check for a post command callback.  Note:
    // even in an error situation, there may be cases where a caller needs to
    // execute the post run hook.  (Cleanup, etc.)  Because this is application
    // specific, the responsibility for calling or not calling based on error
    // codes rests with the application's registered callback function - it can
    // check the return code with ged_results_ret(gedp->results) to learn what
    // it is.
    if (!gedp->ged_skip_clbks && (ged_clbk_get(&f, &d, gedp, cmdname.c_str(), BU_CLBK_POST) == BRLCAD_OK) && f) {
	cret = ged_exec_callback(gedp, f, d, argc, argv);
	if (cret != BRLCAD_OK) {
	    bu_log("error running %s post-execution callback\n", cmdname.c_str());
	    gedp->ged_results->ret = cret;
	}
    }

    if (event_batch_started) {
	struct ged_event_result events;
	if (ged_event_batch_end(gedp, &events) != GED_EVENT_OK) {
	    if (!events.diagnostic.empty())
		bu_vls_printf(gedp->ged_result_str, "%s%s\n",
		    bu_vls_strlen(gedp->ged_result_str) ? "\n" : "",
		    events.diagnostic.c_str());
	    gedp->ged_results->ret |= BRLCAD_ERROR;
	}
    }

    if (tstr)
	bu_log("%s time: %g\n", cmdname.c_str(), (bu_gettime() - start)/1e6);

    gedip->cmd_recursion_depth_cnt[cmdname]--;
    gedip->exec_stack.pop();
    if (outer_command)
	gedip->exec_active.store(false, std::memory_order_release);
    return gedp->ged_results->ret;
}

// Local Variables:
// tab-width: 8
// mode: C++
// c-basic-offset: 4
// indent-tabs-mode: t
// c-file-style: "stroustrup"
// End:
// ex: shiftwidth=4 tabstop=8
