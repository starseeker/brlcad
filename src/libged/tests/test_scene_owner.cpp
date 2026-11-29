/*                 T E S T _ S C E N E _ O W N E R . C P P
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 *
 * This library is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public License
 * version 2.1 as published by the Free Software Foundation.
 */
/** @file test_scene_owner.cpp */
#include "common.h"
#include <atomic>
#include <condition_variable>
#include <deque>
#include <future>
#include <mutex>
#include <thread>
#include "bu/app.h"
#include "bu/log.h"
#include "ged.h"
#include "ged/commands.h"
#include "ged/database.h"
#include "ged/event.h"
#include "ged/scene.h"
#include "ged/view.h"

static std::atomic<int> failures{0};
#define CHECK(condition, message) do { \
    if (!(condition)) { bu_log("FAIL: %s\n", message); ++failures; } \
} while (0)

struct owner_job {
    ged_exec_owner_task_t task;
    void *data;
    std::promise<int> result;
};

struct owner_loop {
    std::thread::id owner = std::this_thread::get_id();
    std::mutex mutex;
    std::condition_variable ready;
    std::deque<owner_job *> jobs;
    std::atomic<bool> execute{true};
    bool done = false;
    size_t scene_events = 0;
    size_t database_events = 0;
    size_t command_callbacks = 0;
    size_t visits = 0;
};

static int
dispatch(void *data, ged_exec_owner_task_t task, void *task_data)
{
    owner_loop *loop = static_cast<owner_loop *>(data);
    if (!loop->execute)
	return 0;
    if (std::this_thread::get_id() == loop->owner)
	return task(task_data);
    owner_job job{task, task_data, {}};
    std::future<int> result = job.result.get_future();
    {
	std::lock_guard<std::mutex> guard(loop->mutex);
	loop->jobs.push_back(&job);
    }
    loop->ready.notify_one();
    return result.get();
}

static void
scene_changed(struct ged *UNUSED(gedp), const struct ged_scene_delta *UNUSED(delta), void *data)
{
    owner_loop *loop = static_cast<owner_loop *>(data);
    CHECK(std::this_thread::get_id() == loop->owner, "scene observer runs on the owner thread");
    ++loop->scene_events;
}

static void
database_changed(struct ged *UNUSED(gedp), const struct ged_event *UNUSED(events),
    size_t UNUSED(count), const struct ged_event_result *UNUSED(result), void *data)
{
    owner_loop *loop = static_cast<owner_loop *>(data);
    CHECK(std::this_thread::get_id() == loop->owner, "database observer runs on the owner thread");
    ++loop->database_events;
}

static int
before_command(int UNUSED(argc), const char **UNUSED(argv), void *UNUSED(gedp), void *data)
{
    owner_loop *loop = static_cast<owner_loop *>(data);
    CHECK(std::this_thread::get_id() == loop->owner, "command callback runs on the owner thread");
    ++loop->command_callbacks;
    return BRLCAD_OK;
}

static int
visit_path(const char *UNUSED(path), void *data)
{
    owner_loop *loop = static_cast<owner_loop *>(data);
    CHECK(std::this_thread::get_id() == loop->owner, "path visitor runs on the owner thread");
    ++loop->visits;
    return 1;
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
    owner_loop loop;
    ged_view_context *view = ged_view_active_ctx(gedp);
    CHECK(ged_exec_owner_dispatch_set(gedp, dispatch, &loop), "owner dispatcher installs");
    CHECK(ged_clbk_set(gedp, "in", BU_CLBK_PRE, before_command, &loop) == BRLCAD_OK,
	"command callback installs");
    const ged_event_observer_token event_observer = ged_event_observer_add(gedp,
	GED_EVENT_OBSERVER_POST_RECONCILE, database_changed, &loop);
    CHECK(event_observer != 0, "database observer installs");
    std::thread worker([&]() {
	CHECK(ged_scene_initialize(gedp), "worker initializes the scene through the owner");
	const ged_scene_observer_token scene_observer = ged_scene_observer_add(gedp, scene_changed, &loop);
	CHECK(scene_observer != 0, "worker registers a scene observer");
	const char *command[] = {"in", "sphere.s", "sph", "0", "0", "0", "1"};
	CHECK(ged_exec(gedp, 7, command) == BRLCAD_OK, "worker command delivers owner callbacks and events");
	CHECK(!(ged_db_change_reconcile(gedp) & GED_DB_CHANGE_EFFECT_ERROR),
	    "worker reconciles the new geometry on the owner without consuming history");
	const char *paths[] = {"sphere.s"};
	struct ged_scene_draw_request request;
	ged_scene_draw_request_init(&request);
	request.view = view;
	request.paths = paths;
	request.path_count = 1;
	struct ged_scene_result *result = ged_scene_result_create();
	CHECK(ged_scene_draw(gedp, &request, result) == GED_SCENE_OK,
	    "worker draw completes on the owner");
	CHECK(ged_scene_path_state_get(gedp, view, "sphere.s", GED_SCENE_DRAW_DEFAULT) !=
	    GED_SCENE_PATH_NOT_DRAWN, "worker scene query sees the drawn path");
	CHECK(ged_scene_paths_visit(gedp, view, GED_SCENE_DRAW_DEFAULT,
	    GED_SCENE_PATHS_DRAW_INTENTS, visit_path, &loop) == 1,
	    "worker visits scene paths on the owner");
	struct ged_scene_clear_request clear;
	ged_scene_clear_request_init(&clear);
	CHECK(ged_scene_clear(gedp, &clear, result) == GED_SCENE_OK,
	    "worker clears the scene on the owner");
	struct ged_db_change_set *changes = ged_db_change_set_create(gedp, 0);
	const uint64_t pending = ged_db_change_set_revision(changes);
	ged_db_change_set_destroy(changes);
	CHECK(pending != 0, "command leaves pending journal changes");
	loop.execute = false;
	CHECK(ged_scene_draw(gedp, &request, result) == GED_SCENE_ERROR &&
	    ged_scene_result_status(result) == GED_SCENE_ERROR,
	    "incomplete dispatch fails the scene operation explicitly");
	CHECK(ged_db_change_update(gedp) & GED_DB_CHANGE_EFFECT_ERROR,
	    "incomplete dispatch fails reconciliation explicitly");
	changes = ged_db_change_set_create(gedp, 0);
	CHECK(ged_db_change_set_revision(changes) == pending,
	    "failed reconciliation does not consume pending changes");
	ged_db_change_set_destroy(changes);
	loop.execute = true;
	CHECK(!(ged_db_change_update(gedp) & GED_DB_CHANGE_EFFECT_ERROR),
	    "owner reconciliation can be retried");
	changes = ged_db_change_set_create(gedp, 0);
	CHECK(ged_db_change_set_revision(changes) == 0, "successful retry consumes reconciled changes");
	ged_db_change_set_destroy(changes);
	CHECK(ged_scene_observer_remove(gedp, scene_observer), "worker unregisters the scene observer");
	ged_scene_result_destroy(result);
	{
	    std::lock_guard<std::mutex> guard(loop.mutex);
	    loop.done = true;
	}
	loop.ready.notify_one();
    });
    for (;;) {
	owner_job *job = nullptr;
	{
	    std::unique_lock<std::mutex> guard(loop.mutex);
	    loop.ready.wait(guard, [&]() { return loop.done || !loop.jobs.empty(); });
	    if (loop.jobs.empty() && loop.done)
		break;
	    job = loop.jobs.front();
	    loop.jobs.pop_front();
	}
	job->result.set_value(job->task(job->data));
    }
    worker.join();
    CHECK(loop.scene_events >= 2 && loop.database_events >= 1 &&
	loop.command_callbacks == 1 && loop.visits == 1,
	"real worker execution exercised scene, database, command and path callbacks");
    ged_exec_owner_dispatch_set(gedp, NULL, NULL);
    ged_event_observer_remove(gedp, event_observer);
    ged_close(gedp);
    return failures ? 1 : 0;
}

/*
 * Local Variables:
 * mode: C++
 * tab-width: 8
 * indent-tabs-mode: t
 * c-file-style: "stroustrup"
 * End:
 * ex: shiftwidth=4 tabstop=8
 */
