/*                 T E S T _ E X E C _ O W N E R . C P P
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 *
 * This library is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public License
 * version 2.1 as published by the Free Software Foundation.
 */
/** @file test_exec_owner.cpp */
#include "common.h"
#include <string>
#include "bu/app.h"
#include "bu/log.h"
#include "ged.h"
#include "ged/commands.h"
#include "ged/event.h"

static int failures = 0;
#define CHECK(condition, message) do { \
    if (!(condition)) { bu_log("FAIL: %s\n", message); ++failures; } \
} while (0)

struct owner_state {
    bool dispatching = false;
    bool execute_tasks = true;
    bool request_cancel = true;
    int pre_count = 0;
    int post_count = 0;
    int batches = 0;
};

static int
owner_dispatch(void *data, ged_exec_owner_task_t task, void *task_data)
{
    owner_state *state = static_cast<owner_state *>(data);
    if (!state->execute_tasks)
	return 0;
    const bool previous = state->dispatching;
    state->dispatching = true;
    const int result = task(task_data);
    state->dispatching = previous;
    return result;
}

static int
return_value(void *data)
{
    return *static_cast<int *>(data);
}

static int
publish_marker(struct ged *gedp, const char *name)
{
    struct ged_event event;
    ged_event_init(&event);
    event.kind = GED_EVENT_OBJECT_MODIFIED;
    event.name = name;
    return ged_event_publish(gedp, &event, 1, NULL) == GED_EVENT_OK ?
	BRLCAD_OK : BRLCAD_ERROR;
}

static int
before_command(int UNUSED(argc), const char **UNUSED(argv), void *owner, void *data)
{
    struct ged *gedp = static_cast<struct ged *>(owner);
    owner_state *state = static_cast<owner_state *>(data);
    ++state->pre_count;
    CHECK(state->dispatching && ged_exec_active(gedp), "pre-callback runs through the active owner dispatcher");
    CHECK(!ged_exec_cancel_requested(gedp), "a new outer command clears cancellation");
    if (state->request_cancel)
	CHECK(ged_exec_cancel_request(gedp), "active command accepts cancellation");
    return publish_marker(gedp, "before.s");
}

static int
after_command(int UNUSED(argc), const char **UNUSED(argv), void *owner, void *data)
{
    struct ged *gedp = static_cast<struct ged *>(owner);
    owner_state *state = static_cast<owner_state *>(data);
    ++state->post_count;
    CHECK(state->dispatching && ged_exec_active(gedp), "post-callback runs through the active owner dispatcher");
    CHECK(ged_exec_cancel_requested(gedp) == static_cast<int>(state->request_cancel),
	"cancellation remains visible until the outer command completes");
    return publish_marker(gedp, "after.s");
}

static void
observe_command(struct ged *gedp, const struct ged_event *UNUSED(events), size_t count,
    const struct ged_event_result *result, void *data)
{
    owner_state *state = static_cast<owner_state *>(data);
    ++state->batches;
    CHECK(state->dispatching && !ged_exec_active(gedp), "an explicit outer batch dispatches on the owner after its commands finish");
    CHECK(count == 2 && ged_event_result_coalesced_count(result) == 2,
	"pre and post mutations arrive in one command batch");
}

static int
incomplete_event_dispatch(struct ged *UNUSED(gedp), ged_event_work_func_t UNUSED(work),
    void *UNUSED(work_data), void *UNUSED(client_data))
{
    return 0;
}

int
main(int UNUSED(argc), const char *argv[])
{
    bu_setprogname(argv[0]);
    struct db_i *dbip = db_open_inmem();
    if (!dbip)
	return 1;
    struct bu_vls address = BU_VLS_INIT_ZERO;
    bu_vls_sprintf(&address, "%p", (void *)dbip);
    struct ged *gedp = ged_open("inmem", bu_vls_cstr(&address), 0);
    bu_vls_free(&address);
    if (!gedp) {
	db_close(dbip);
	return 1;
    }
    owner_state state;
    CHECK(!ged_exec_owner_dispatch_configured(gedp), "owner dispatch starts unconfigured");
    CHECK(ged_exec_owner_dispatch_set(gedp, owner_dispatch, &state), "owner dispatcher installs");
    const int expected = 37;
    int value = expected;
    CHECK(ged_exec_owner_invoke(gedp, return_value, &value) == expected,
	"owner invocation preserves the task result rather than converting it to a boolean");
    CHECK(!ged_exec_cancel_request(gedp), "an idle context rejects cancellation");
    CHECK(ged_clbk_set(gedp, "ls", BU_CLBK_PRE, before_command, &state) == BRLCAD_OK &&
	ged_clbk_set(gedp, "ls", BU_CLBK_POST, after_command, &state) == BRLCAD_OK,
	"command callbacks install");
    const ged_event_observer_token observer = ged_event_observer_add(gedp,
	GED_EVENT_OBSERVER_POST_RECONCILE, observe_command, &state);
    CHECK(observer != 0, "command observer installs");
    const char *command[] = {"ls"};
    CHECK(ged_event_batch_begin(gedp) == GED_EVENT_OK, "an application batch begins");
    CHECK(ged_exec(gedp, 1, command) == BRLCAD_OK, "command callbacks complete");
    CHECK(!ged_exec_active(gedp) && !ged_exec_cancel_requested(gedp), "completion clears active cancellation state");
    CHECK(ged_event_batch_end(gedp, NULL) == GED_EVENT_OK, "the application dispatches its command batch");
    state.request_cancel = false;
    CHECK(ged_event_batch_begin(gedp) == GED_EVENT_OK, "the next application batch begins");
    CHECK(ged_exec(gedp, 1, command) == BRLCAD_OK, "the next command does not inherit cancellation");
    CHECK(ged_event_batch_end(gedp, NULL) == GED_EVENT_OK, "the next command batch completes");
    CHECK(state.pre_count == 2 && state.post_count == 2 && state.batches == 2,
	"each command invokes both callbacks and its application publishes one batch");
    CHECK(ged_event_dispatch_set(gedp, incomplete_event_dispatch, NULL) == GED_EVENT_OK,
	"an explicit event dispatcher installs while idle");
    CHECK(ged_event_batch_begin(gedp) == GED_EVENT_OK, "a deferred application batch begins");
    CHECK(ged_exec(gedp, 1, command) == BRLCAD_OK,
	"command execution completes before its enclosing application batch");
    struct ged_event_result *result = ged_event_result_create();
    CHECK(ged_event_batch_end(gedp, result) == GED_EVENT_ERROR,
	"application batch completion reports an event dispatch failure");
    CHECK(std::string(ged_event_result_diagnostic(result)).find("owner-context event dispatch failed") != std::string::npos,
	"the failed batch retains its dispatch diagnostic");
    ged_event_result_destroy(result);
    CHECK(!ged_exec_active(gedp) && !ged_exec_cancel_requested(gedp) && state.batches == 2,
	"failed dispatch leaves command state clear without invoking observers");
    CHECK(ged_event_dispatch_set(gedp, NULL, NULL) == GED_EVENT_OK,
	"the explicit event dispatcher can be cleared after failure");
    state.execute_tasks = false;
    CHECK(ged_exec(gedp, 1, command) & BRLCAD_ERROR,
	"command callbacks cannot be silently skipped by an incomplete dispatcher");
    CHECK(!ged_exec_active(gedp) && state.batches == 2,
	"incomplete callback dispatch leaves no active command or delivered events");
    state.execute_tasks = true;
    CHECK(ged_exec_owner_dispatch_set(gedp, NULL, NULL) && !ged_exec_owner_dispatch_configured(gedp),
	"owner dispatch can be cleared");
    ged_event_observer_remove(gedp, observer);
    ged_close(gedp);
    return failures ? 1 : 0;
}
