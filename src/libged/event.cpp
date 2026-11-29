/*                         E V E N T . C P P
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
/** @file libged/event.cpp
 *
 * GED semantic database mutation/reconciliation events.
 */

#include "common.h"

#include <algorithm>
#include <cstring>
#include <iterator>
#include <mutex>
#include <string>
#include <unordered_set>
#include <vector>

#include "ged/event.h"
#include "rt/db5.h"

#include "./ged_private.h"
#include "./ged_event_private.h"


struct ged_event_observer_entry {
    ged_event_observer_token token = 0;
    enum ged_event_observer_phase phase = GED_EVENT_OBSERVER_POST_RECONCILE;
    ged_event_observer_func_t func = nullptr;
    void *client_data = nullptr;
    int removed = 0;
};


struct ged_event_service {
    struct ged *gedp = nullptr;
    struct db_i *callback_dbip = nullptr;
    std::mutex state_mutex;
    bool processing = false;
    ged_event_dispatch_func_t dispatch = nullptr;
    void *dispatch_data = nullptr;
    ged_event_reconcile_func_t reconcile = nullptr;
    void *reconcile_data = nullptr;
    ged_event_has_consumers_func_t has_consumers = nullptr;
    ged_event_observer_token next_token = 1;
    int suspended = 0;
    int bulk_depth = 0;
    int bulk_dirty = 0;
    int bulk_callbacks_were_enabled = 0;
    int bulk_refresh_pending = 0;
    int batch_depth = 0;
    int dispatch_depth = 0;
    std::vector<ged_event_owned> queued_events;
    std::vector<ged_event_owned> followup_events;
    std::vector<ged_event_observer_entry> observers;
};


static struct ged_event_service *
ged_event_service_get(struct ged *gedp)
{
    return (gedp && gedp->i) ? gedp->i->ged_event_servicep : nullptr;
}


static const char *
ged_event_string_or_null(const std::string &s)
{
    return s.empty() ? nullptr : s.c_str();
}


static struct ged_event
ged_event_view(const ged_event_owned &owned)
{
    struct ged_event ev;
    ev.kind = owned.kind;
    ev.name = ged_event_string_or_null(owned.name);
    ev.new_name = ged_event_string_or_null(owned.new_name);
    ev.parent_name = ged_event_string_or_null(owned.parent_name);
    ev.child_name = ged_event_string_or_null(owned.child_name);
    ev.path = ged_event_string_or_null(owned.path);
    ev.redraw = owned.redraw;
    return ev;
}


static ged_event_owned
ged_event_own(const struct ged_event &ev)
{
    ged_event_owned owned;
    owned.kind = ev.kind;
    if (ev.name)
	owned.name = ev.name;
    if (ev.new_name)
	owned.new_name = ev.new_name;
    if (ev.parent_name)
	owned.parent_name = ev.parent_name;
    if (ev.child_name)
	owned.child_name = ev.child_name;
    if (ev.path)
	owned.path = ev.path;
    owned.redraw = ev.redraw ? 1 : 0;
    return owned;
}


static void
ged_event_queue(std::vector<ged_event_owned> &queue,
		const struct ged_event *events,
		size_t event_count,
		int librt = 0)
{
    if (!events || !event_count)
	return;
    queue.reserve(queue.size() + event_count);
    for (size_t i = 0; i < event_count; i++) {
	if (events[i].kind == GED_EVENT_NONE)
	    continue;
	ged_event_owned owned = ged_event_own(events[i]);
	owned.librt = librt ? 1 : 0;
	queue.push_back(owned);
    }
}


static int
ged_event_same(const ged_event_owned &a, const ged_event_owned &b)
{
    return a.kind == b.kind &&
	a.name == b.name &&
	a.new_name == b.new_name &&
	a.parent_name == b.parent_name &&
	a.child_name == b.child_name &&
	a.path == b.path &&
	a.redraw == b.redraw;
}


static int
ged_event_contains_batch_rebuild(const std::vector<ged_event_owned> &events)
{
    for (const ged_event_owned &event : events) {
	if (event.kind == GED_EVENT_BATCH_REBUILD)
	    return 1;
    }
    return 0;
}


static std::unordered_set<std::string>
ged_event_librt_fallback_cover_names(const std::vector<ged_event_owned> &events)
{
    std::unordered_set<std::string> names;
    for (const ged_event_owned &event : events) {
	if (event.librt || event.name.empty())
	    continue;
	if (event.kind == GED_EVENT_ATTRIBUTE_CHANGED ||
		event.kind == GED_EVENT_MATERIAL_CHANGED ||
		event.kind == GED_EVENT_OBJECT_VISIBILITY_CHANGED)
	    names.insert(event.name);
    }
    return names;
}


static std::unordered_set<std::string>
ged_event_added_cover_names(const std::vector<ged_event_owned> &events)
{
    std::unordered_set<std::string> names;
    for (const ged_event_owned &event : events) {
	if (event.name.empty())
	    continue;
	if (event.kind == GED_EVENT_OBJECT_ADDED)
	    names.insert(event.name);
    }
    return names;
}


static std::unordered_set<std::string>
ged_event_rename_cover_names(const std::vector<ged_event_owned> &events)
{
    std::unordered_set<std::string> names;
    for (const ged_event_owned &event : events) {
	if (event.librt || event.new_name.empty())
	    continue;
	if (event.kind == GED_EVENT_OBJECT_RENAMED)
	    names.insert(event.new_name);
    }
    return names;
}


static std::unordered_set<std::string>
ged_event_comb_instance_cover_parent_names(const std::vector<ged_event_owned> &events)
{
    std::unordered_set<std::string> names;
    for (const ged_event_owned &event : events) {
	if (event.librt || event.parent_name.empty())
	    continue;
	if (event.kind == GED_EVENT_COMB_INSTANCE_REMOVED ||
		event.kind == GED_EVENT_OBJECT_REFERENCES_REMOVED)
	    names.insert(event.parent_name);
    }
    return names;
}


static int
ged_event_database_metadata_covers_librt(const std::vector<ged_event_owned> &events)
{
    for (const ged_event_owned &event : events) {
	if (!event.librt &&
		event.kind == GED_EVENT_DATABASE_METADATA_CHANGED)
	    return 1;
    }
    return 0;
}


static int
ged_event_librt_named_structural_fallback_covered(
	const ged_event_owned &event,
	const std::unordered_set<std::string> &names)
{
    return event.librt && !event.name.empty() &&
	(event.kind == GED_EVENT_OBJECT_MODIFIED ||
	 event.kind == GED_EVENT_COMB_TREE_CHANGED) &&
	names.find(event.name) != names.end();
}


static int
ged_event_librt_fallback_covered(const ged_event_owned &event,
				 const std::unordered_set<std::string> &names)
{
    return ged_event_librt_named_structural_fallback_covered(event, names);
}


static int
ged_event_librt_database_metadata_covered(const ged_event_owned &event,
					  int metadata_cover)
{
    return metadata_cover && event.librt &&
	(event.kind == GED_EVENT_OBJECT_MODIFIED ||
	 event.kind == GED_EVENT_DATABASE_METADATA_CHANGED) &&
	event.name == DB5_GLOBAL_OBJECT_NAME;
}


static int
ged_event_librt_add_final_state_covered(const ged_event_owned &event,
					const std::unordered_set<std::string> &names)
{
    return ged_event_librt_named_structural_fallback_covered(event, names);
}


static std::vector<ged_event_owned>
ged_event_coalesce(const std::vector<ged_event_owned> &events)
{
    std::unordered_set<std::string> fallback_cover_names =
	ged_event_librt_fallback_cover_names(events);
    std::unordered_set<std::string> added_cover_names =
	ged_event_added_cover_names(events);
    std::unordered_set<std::string> rename_cover_names =
	ged_event_rename_cover_names(events);
    std::unordered_set<std::string> comb_instance_cover_parent_names =
	ged_event_comb_instance_cover_parent_names(events);
    int metadata_cover = ged_event_database_metadata_covers_librt(events);
    std::vector<ged_event_owned> coalesced;
    for (const ged_event_owned &event : events) {
	if (ged_event_librt_fallback_covered(event, fallback_cover_names))
	    continue;
	if (ged_event_librt_database_metadata_covered(event, metadata_cover))
	    continue;
	if (ged_event_librt_add_final_state_covered(event, added_cover_names))
	    continue;
	if (ged_event_librt_named_structural_fallback_covered(event,
		rename_cover_names))
	    continue;
	if (ged_event_librt_named_structural_fallback_covered(event,
		comb_instance_cover_parent_names))
	    continue;

	bool found = false;
	for (ged_event_owned &cevent : coalesced) {
	    if (ged_event_same(event, cevent)) {
		cevent.librt = cevent.librt && event.librt;
		found = true;
		break;
	    }
	    if ((event.kind == GED_EVENT_OBJECT_MODIFIED ||
		 event.kind == GED_EVENT_COMB_TREE_CHANGED ||
		 event.kind == GED_EVENT_ATTRIBUTE_CHANGED) &&
		    event.kind == cevent.kind &&
		    event.name == cevent.name &&
		    event.new_name == cevent.new_name &&
		    event.parent_name == cevent.parent_name &&
		     event.child_name == cevent.child_name &&
		     event.path == cevent.path) {
		cevent.redraw = cevent.redraw || event.redraw;
		cevent.librt = cevent.librt && event.librt;
		found = true;
		break;
	    }
	}
	if (!found)
	    coalesced.push_back(event);
    }
    return coalesced;
}


static void
ged_event_add_unique(std::vector<std::string> &values,
		     const std::string &value)
{
    if (!value.empty() &&
	std::find(values.begin(), values.end(), value) == values.end())
	values.push_back(value);
}

static void
ged_event_result_set(struct ged_event_result *result,
		     const std::vector<ged_event_owned> &events,
		     size_t input_count)
{
    if (!result)
	return;
    ged_event_result_clear(result);
    result->event_count = input_count;
    result->coalesced_count = events.size();
    for (const ged_event_owned &event : events) {
	ged_event_add_unique(result->names, event.name);
	ged_event_add_unique(result->names, event.new_name);
	ged_event_add_unique(result->names, event.parent_name);
	ged_event_add_unique(result->names, event.child_name);
	ged_event_add_unique(result->paths, event.path);
    }
}


static void
ged_event_prune_observers(struct ged_event_service *state)
{
    if (!state || state->dispatch_depth > 0)
	return;
    state->observers.erase(
	    std::remove_if(state->observers.begin(), state->observers.end(),
		[](const ged_event_observer_entry &entry) {
		    return entry.removed || !entry.func;
		}),
	    state->observers.end());
}


static int
ged_event_observer_count(struct ged_event_service *state)
{
    if (!state)
	return 0;

    int count = 0;
    for (const ged_event_observer_entry &entry : state->observers) {
	if (!entry.removed && entry.func)
	    count++;
    }
    return count;
}


static int
ged_event_service_has_live_consumers(struct ged_event_service *state)
{
    return state && state->gedp && (ged_event_observer_count(state) > 0 ||
	state->gedp->ged_refresh_handler != GED_REFRESH_FUNC_NULL ||
	(state->reconcile && (!state->has_consumers ||
	 state->has_consumers(state->gedp, state->reconcile_data))));
}


static ged_event_observer_entry *
ged_event_observer_find(struct ged_event_service *service,
			ged_event_observer_token token)
{
    for (ged_event_observer_entry &entry : service->observers) {
	if (entry.token == token)
	    return &entry;
    }
    return nullptr;
}

static void
ged_event_dispatch_phase(struct ged_event_service *service,
			 enum ged_event_observer_phase phase,
			 const std::vector<struct ged_event> &events,
			 const struct ged_event_result *result)
{
    std::vector<ged_event_observer_token> tokens;
    {
	std::lock_guard<std::mutex> guard(service->state_mutex);
	for (const ged_event_observer_entry &entry : service->observers) {
	    if (!entry.removed && entry.phase == phase)
		tokens.push_back(entry.token);
	}
    }

    for (ged_event_observer_token token : tokens) {
	ged_event_observer_func_t func = nullptr;
	void *client_data = nullptr;
	{
	    std::lock_guard<std::mutex> guard(service->state_mutex);
	    ged_event_observer_entry *entry =
		ged_event_observer_find(service, token);
	    if (entry && !entry->removed) {
		func = entry->func;
		client_data = entry->client_data;
	    }
	}
	if (!func)
	    continue;
	func(service->gedp, events.data(), events.size(), result, client_data);
    }
}

static enum ged_event_status ged_event_publish_impl(
    struct ged *gedp, const struct ged_event *events, size_t event_count,
    struct ged_event_result *result, int librt);

struct ged_event_process_context {
    struct ged_event_service *service;
    const std::vector<ged_event_owned> *events;
    size_t input_count;
    struct ged_event_result *result;
    bool completed;
};

static void
ged_event_process_work(void *work_data)
{
    ged_event_process_context *context =
	static_cast<ged_event_process_context *>(work_data);
    struct ged_event_service *service = context->service;
    std::vector<ged_event_owned> coalesced =
	ged_event_coalesce(*context->events);
    ged_event_result_set(context->result, coalesced, context->input_count);

    std::vector<struct ged_event> views;
    views.reserve(coalesced.size());
    for (const ged_event_owned &event : coalesced)
	views.push_back(ged_event_view(event));

    ged_event_reconcile_func_t reconcile = nullptr;
    void *reconcile_data = nullptr;
    {
	std::lock_guard<std::mutex> guard(service->state_mutex);
	service->dispatch_depth++;
	reconcile = service->reconcile;
	reconcile_data = service->reconcile_data;
    }
    ged_db_change_record_private(service->gedp, views.data(), views.size());
    ged_event_dispatch_phase(service, GED_EVENT_OBSERVER_INTERNAL, views,
	context->result);
    if (reconcile)
	context->result->status = reconcile(service->gedp, coalesced,
	    context->result, reconcile_data);
    ged_event_dispatch_phase(service, GED_EVENT_OBSERVER_POST_RECONCILE, views,
	context->result);
    {
	std::lock_guard<std::mutex> guard(service->state_mutex);
	service->dispatch_depth--;
	if (!service->dispatch_depth)
	    ged_event_prune_observers(service);
    }
    bool refresh = false;
    {
	std::lock_guard<std::mutex> guard(service->state_mutex);
	if (service->bulk_refresh_pending && ged_event_contains_batch_rebuild(coalesced)) {
	    service->bulk_refresh_pending = 0;
	    refresh = true;
	}
    }
    if (refresh && service->gedp->ged_refresh_handler != GED_REFRESH_FUNC_NULL)
	ged_refresh_cb(service->gedp);
    context->completed = true;
}

static int
ged_event_process_on_owner(void *data)
{
    ged_event_process_work(data);
    return 0;
}

static enum ged_event_status
ged_event_process(struct ged_event_service *service,
		  const std::vector<ged_event_owned> &events,
		  size_t input_count, struct ged_event_result *result)
{
    struct ged_event_result local_result;
    struct ged_event_result *dispatch_result = result ? result : &local_result;
    ged_event_process_context context = {
	service, &events, input_count, dispatch_result, false
    };
    ged_event_dispatch_func_t dispatch = nullptr;
    void *dispatch_data = nullptr;
    {
	std::lock_guard<std::mutex> guard(service->state_mutex);
	dispatch = service->dispatch;
	dispatch_data = service->dispatch_data;
    }
    const int dispatch_status = dispatch ?
	dispatch(service->gedp, ged_event_process_work, &context, dispatch_data) :
	ged_exec_owner_invoke(service->gedp, ged_event_process_on_owner, &context);
    if (dispatch_status != 0 || !context.completed) {
	ged_event_result_clear(dispatch_result);
	dispatch_result->status = GED_EVENT_ERROR;
	dispatch_result->diagnostic = "owner-context event dispatch failed";
	return GED_EVENT_ERROR;
    }
    return dispatch_result->status;
}

static enum ged_event_status
ged_event_drain(struct ged_event_service *service,
		std::vector<ged_event_owned> &events, size_t input_count,
		struct ged_event_result *result)
{
    enum ged_event_status status =
	ged_event_process(service, events, input_count, result);
    while (status == GED_EVENT_OK) {
	std::vector<ged_event_owned> followups;
	{
	    std::lock_guard<std::mutex> guard(service->state_mutex);
	    followups.swap(service->followup_events);
	    if (followups.empty()) {
		service->processing = false;
		break;
	    }
	}
	status = ged_event_process(service, followups, followups.size(), nullptr);
    }
    if (status != GED_EVENT_OK) {
	std::lock_guard<std::mutex> guard(service->state_mutex);
	service->followup_events.clear();
	service->processing = false;
    }
    return status;
}

static void
ged_event_librt_changed_cb(struct db_i *UNUSED(dbip),
			   struct directory *dp,
			   int mode,
			   void *u_data)
{
    struct ged *gedp = (struct ged *)u_data;
    if (!gedp || !dp || !dp->d_namep)
	return;

    struct ged_event ev;
    std::memset(&ev, 0, sizeof(ev));
    ev.name = dp->d_namep;
    if (BU_STR_EQUAL(dp->d_namep, DB5_GLOBAL_OBJECT_NAME)) {
	ev.kind = GED_EVENT_DATABASE_METADATA_CHANGED;
	(void)ged_event_publish_impl(gedp, &ev, 1, nullptr, 1);
	return;
    }

    switch (mode) {
	case 0:
	    ev.kind = (dp->d_flags & RT_DIR_COMB) ?
		GED_EVENT_COMB_TREE_CHANGED : GED_EVENT_OBJECT_MODIFIED;
	    ev.redraw = 0;
	    ged_event_publish_impl(gedp, &ev, 1, nullptr, 1);
	    break;
	case 1:
	    ev.kind = GED_EVENT_OBJECT_ADDED;
	    ged_event_publish_impl(gedp, &ev, 1, nullptr, 1);
	    break;
	case 2:
	    ev.kind = GED_EVENT_OBJECT_REMOVED;
	    ged_event_publish_impl(gedp, &ev, 1, nullptr, 1);
	    break;
	default:
	    break;
    }
}


struct ged_event_service *
ged_event_service_create(struct ged *gedp)
{
    struct ged_event_service *state = new ged_event_service;
    state->gedp = gedp;
    return state;
}


void
ged_event_service_destroy(struct ged_event_service *state)
{
    if (!state)
	return;
    if (state->callback_dbip)
	db_rm_changed_clbk(state->callback_dbip, ged_event_librt_changed_cb,
	    (void *)state->gedp);
    delete state;
}


int
ged_event_available(struct ged *gedp)
{
    struct ged_event_service *state = ged_event_service_get(gedp);
    return (state && !state->suspended) ? 1 : 0;
}


enum ged_event_status
ged_event_disable(struct ged *gedp)
{
    struct ged_event_service *state = ged_event_service_get(gedp);
    if (!state)
	return GED_EVENT_UNAVAILABLE;

    state->suspended++;
    state->bulk_depth = 0;
    state->bulk_dirty = 0;
    state->bulk_callbacks_were_enabled = 0;
    state->bulk_refresh_pending = 0;
    state->batch_depth = 0;
    state->queued_events.clear();
    state->followup_events.clear();
    if (state->callback_dbip)
	ged_event_librt_callbacks_disable(gedp);
    return GED_EVENT_OK;
}


enum ged_event_status
ged_event_bulk_begin(struct ged *gedp)
{
    struct ged_event_service *state = ged_event_service_get(gedp);
    if (!state || state->suspended)
	return GED_EVENT_UNAVAILABLE;

    if (state->bulk_depth == 0) {
	state->bulk_callbacks_were_enabled = (state->callback_dbip != nullptr);
	if (state->callback_dbip)
	    ged_event_librt_callbacks_disable(gedp);
	state->bulk_dirty = 1;
	state->bulk_refresh_pending = 0;
    }

    state->bulk_depth++;
    return GED_EVENT_OK;
}


enum ged_event_status
ged_event_bulk_end(struct ged *gedp, struct ged_event_result *result)
{
    struct ged_event_service *state = ged_event_service_get(gedp);
    if (!state || state->bulk_depth <= 0)
	return state ? GED_EVENT_INVALID : GED_EVENT_UNAVAILABLE;

    state->bulk_depth--;
    if (state->bulk_depth > 0)
	return GED_EVENT_OK;

    int dirty = state->bulk_dirty;
    int live = ged_event_service_has_live_consumers(state);
    int restore_callbacks = state->bulk_callbacks_were_enabled;

    state->bulk_dirty = 0;
    state->bulk_callbacks_were_enabled = 0;

    if (restore_callbacks && !state->suspended && gedp && gedp->dbip)
	ged_event_librt_callbacks_enable(gedp);

    if (!dirty || !live)
	return GED_EVENT_OK;

    if (gedp && gedp->ged_refresh_handler != GED_REFRESH_FUNC_NULL)
	state->bulk_refresh_pending = 1;

    return ged_event_notify_batch_rebuild(gedp, result);
}


int
ged_event_bulk_active(struct ged *gedp)
{
    struct ged_event_service *state = ged_event_service_get(gedp);
    return (state && !state->suspended && state->bulk_depth > 0) ? 1 : 0;
}


int
ged_event_has_live_consumers(struct ged *gedp)
{
    return ged_event_service_has_live_consumers(ged_event_service_get(gedp));
}


enum ged_event_status
ged_event_enable(struct ged *gedp)
{
    struct ged_event_service *state = ged_event_service_get(gedp);
    if (!state || state->suspended <= 0)
	return state ? GED_EVENT_INVALID : GED_EVENT_UNAVAILABLE;

    state->suspended--;
    if (!state->suspended && gedp->dbip)
	ged_event_librt_callbacks_enable(gedp);
    return GED_EVENT_OK;
}


enum ged_event_status
ged_event_librt_callbacks_enable(struct ged *gedp)
{
    struct ged_event_service *state = ged_event_service_get(gedp);
    if (!state || !gedp || !gedp->dbip || state->suspended ||
	    state->bulk_depth > 0)
	return GED_EVENT_UNAVAILABLE;

    if (state->callback_dbip == gedp->dbip)
	return GED_EVENT_OK;

    if (state->callback_dbip)
	db_rm_changed_clbk(state->callback_dbip, ged_event_librt_changed_cb,
	    (void *)gedp);

    if (db_add_changed_clbk(gedp->dbip, ged_event_librt_changed_cb,
	    (void *)gedp) != 0) {
	state->callback_dbip = nullptr;
	return GED_EVENT_ERROR;
    }

    state->callback_dbip = gedp->dbip;
    return GED_EVENT_OK;
}


enum ged_event_status
ged_event_librt_callbacks_disable(struct ged *gedp)
{
    struct ged_event_service *state = ged_event_service_get(gedp);
    if (!state)
	return GED_EVENT_UNAVAILABLE;
    if (!state->callback_dbip)
	return GED_EVENT_OK;

    int ret = db_rm_changed_clbk(state->callback_dbip,
	ged_event_librt_changed_cb, (void *)gedp);
    state->callback_dbip = nullptr;
    return ret > 0 ? GED_EVENT_OK : GED_EVENT_ERROR;
}


void
ged_event_database_close_private(struct ged *gedp)
{
    struct ged_event_service *state = ged_event_service_get(gedp);
    if (state) {
	std::lock_guard<std::mutex> lock(state->state_mutex);
	(void)ged_event_librt_callbacks_disable(gedp);
	// Queued mutations belong to the database that produced them.
	state->queued_events.clear();
	state->followup_events.clear();
	state->bulk_refresh_pending = 0;
    }
    ged_db_change_database_reset_private(gedp);
    ged_db_index_database_set_private(gedp, NULL);
    ged_selection_database_reset_private(gedp);
}


void
ged_event_init(struct ged_event *event)
{
    if (!event)
	return;
    std::memset(event, 0, sizeof(*event));
}


struct ged_event_result *
ged_event_result_create(void)
{
    return new ged_event_result;
}


void
ged_event_result_clear(struct ged_event_result *result)
{
    if (!result)
	return;
    result->status = GED_EVENT_OK;
    result->event_count = 0;
    result->coalesced_count = 0;
    result->draw_change_count = 0;
    result->db_index_change_count = 0;
    result->selection_changed = 0;
    result->scene_revision_before = 0;
    result->scene_revision_after = 0;
    result->names.clear();
    result->paths.clear();
    result->diagnostic.clear();
}


void
ged_event_result_destroy(struct ged_event_result *result)
{
    delete result;
}


enum ged_event_status
ged_event_result_status(const struct ged_event_result *result)
{
    return result ? result->status : GED_EVENT_INVALID;
}


size_t
ged_event_result_event_count(const struct ged_event_result *result)
{
    return result ? result->event_count : 0;
}


size_t
ged_event_result_coalesced_count(const struct ged_event_result *result)
{
    return result ? result->coalesced_count : 0;
}


size_t
ged_event_result_draw_change_count(const struct ged_event_result *result)
{
    return result ? result->draw_change_count : 0;
}


size_t
ged_event_result_db_index_change_count(
    const struct ged_event_result *result)
{
    return result ? result->db_index_change_count : 0;
}


int
ged_event_result_selection_changed(const struct ged_event_result *result)
{
    return result ? result->selection_changed : 0;
}


uint64_t
ged_event_result_scene_revision_before(const struct ged_event_result *result)
{
    return result ? result->scene_revision_before : 0;
}


uint64_t
ged_event_result_scene_revision_after(const struct ged_event_result *result)
{
    return result ? result->scene_revision_after : 0;
}


size_t
ged_event_result_path_count(const struct ged_event_result *result)
{
    return result ? result->paths.size() : 0;
}


const char *
ged_event_result_path_at(const struct ged_event_result *result, size_t index)
{
    return (result && index < result->paths.size()) ?
	result->paths[index].c_str() : nullptr;
}


const char *
ged_event_result_diagnostic(const struct ged_event_result *result)
{
    return result ? result->diagnostic.c_str() : "";
}


size_t
ged_event_result_name_count(const struct ged_event_result *result)
{
    return result ? result->names.size() : 0;
}

const char *
ged_event_result_name_at(const struct ged_event_result *result, size_t index)
{
    return (result && index < result->names.size()) ?
	result->names[index].c_str() : nullptr;
}

void
ged_event_reconciler_set_private(struct ged *gedp,
    ged_event_reconcile_func_t reconcile, void *data,
    ged_event_has_consumers_func_t has_consumers)
{
    struct ged_event_service *service = ged_event_service_get(gedp);
    if (!service)
	return;
    std::lock_guard<std::mutex> guard(service->state_mutex);
    service->reconcile = reconcile;
    service->reconcile_data = reconcile ? data : nullptr;
    service->has_consumers = reconcile ? has_consumers : nullptr;
}

enum ged_event_status
ged_event_dispatch_set(struct ged *gedp, ged_event_dispatch_func_t dispatch,
		       void *client_data)
{
    struct ged_event_service *service = ged_event_service_get(gedp);
    if (!service)
	return GED_EVENT_UNAVAILABLE;
    std::lock_guard<std::mutex> guard(service->state_mutex);
    if (service->processing || service->batch_depth)
	return GED_EVENT_INVALID;
    service->dispatch = dispatch;
    service->dispatch_data = client_data;
    return GED_EVENT_OK;
}

enum ged_event_status
ged_event_batch_begin(struct ged *gedp)
{
    struct ged_event_service *state = ged_event_service_get(gedp);
    if (!state)
	return GED_EVENT_UNAVAILABLE;
    std::lock_guard<std::mutex> lock(state->state_mutex);
    if (state->suspended)
	return GED_EVENT_UNAVAILABLE;
    state->batch_depth++;
    return GED_EVENT_OK;
}


enum ged_event_status
ged_event_batch_end(struct ged *gedp, struct ged_event_result *result)
{
    struct ged_event_service *state = ged_event_service_get(gedp);
    if (!state)
	return GED_EVENT_UNAVAILABLE;

    std::vector<ged_event_owned> events;
    {
	std::lock_guard<std::mutex> lock(state->state_mutex);
	if (state->batch_depth <= 0)
	    return GED_EVENT_INVALID;

	state->batch_depth--;
	if (state->batch_depth > 0)
	    return GED_EVENT_OK;

	if (state->bulk_depth > 0) {
	    if (!state->queued_events.empty()) {
		state->bulk_dirty = 1;
		state->queued_events.clear();
	    }
	    state->followup_events.clear();
	    return GED_EVENT_OK;
	}

	events.swap(state->queued_events);
	if (events.empty()) {
	    if (result)
		ged_event_result_clear(result);
	    return GED_EVENT_OK;
	}
	if (state->processing) {
	    state->followup_events.insert(state->followup_events.end(),
		std::make_move_iterator(events.begin()),
		std::make_move_iterator(events.end()));
	    return GED_EVENT_OK;
	}
	state->processing = true;
    }

    return ged_event_drain(state, events, events.size(), result);
}


static enum ged_event_status
ged_event_publish_impl(struct ged *gedp,
		       const struct ged_event *events,
		       size_t event_count,
		       struct ged_event_result *result,
		       int librt)
{
    struct ged_event_service *state = ged_event_service_get(gedp);
    if (!state)
	return GED_EVENT_UNAVAILABLE;
    if (!events || !event_count)
	return GED_EVENT_INVALID;

    std::vector<ged_event_owned> owned;
    {
	std::lock_guard<std::mutex> lock(state->state_mutex);
	if (state->suspended)
	    return GED_EVENT_UNAVAILABLE;
	if (state->bulk_depth > 0) {
	    state->bulk_dirty = 1;
	    return GED_EVENT_OK;
	}
	if (state->batch_depth > 0) {
	    ged_event_queue(state->queued_events, events, event_count, librt);
	    return GED_EVENT_OK;
	}
	if (state->processing) {
	    ged_event_queue(state->followup_events, events, event_count, librt);
	    return GED_EVENT_OK;
	}
	ged_event_queue(owned, events, event_count, librt);
	if (owned.empty()) {
	    ged_event_result_clear(result);
	    return GED_EVENT_OK;
	}
	state->processing = true;
    }

    return ged_event_drain(state, owned, owned.size(), result);
}


enum ged_event_status
ged_event_publish(struct ged *gedp,
		  const struct ged_event *events,
		  size_t event_count,
		  struct ged_event_result *result)
{
    return ged_event_publish_impl(gedp, events, event_count, result, 0);
}


enum ged_event_status
ged_event_notify_object_added(struct ged *gedp,
			      const char *name,
			      struct ged_event_result *result)
{
    struct ged_event ev;
    std::memset(&ev, 0, sizeof(ev));
    ev.kind = GED_EVENT_OBJECT_ADDED;
    ev.name = name;
    return ged_event_publish(gedp, &ev, 1, result);
}


enum ged_event_status
ged_event_notify_object_removed(struct ged *gedp,
				const char *name,
				struct ged_event_result *result)
{
    struct ged_event ev;
    std::memset(&ev, 0, sizeof(ev));
    ev.kind = GED_EVENT_OBJECT_REMOVED;
    ev.name = name;
    return ged_event_publish(gedp, &ev, 1, result);
}


enum ged_event_status
ged_event_notify_object_renamed(struct ged *gedp,
				const char *old_name,
				const char *new_name,
				struct ged_event_result *result)
{
    struct ged_event ev;
    std::memset(&ev, 0, sizeof(ev));
    ev.kind = GED_EVENT_OBJECT_RENAMED;
    ev.name = old_name;
    ev.new_name = new_name;
    return ged_event_publish(gedp, &ev, 1, result);
}


enum ged_event_status
ged_event_notify_object_modified(struct ged *gedp,
				 const char *name,
				 int redraw,
				 struct ged_event_result *result)
{
    struct ged_event ev;
    std::memset(&ev, 0, sizeof(ev));
    ev.kind = GED_EVENT_OBJECT_MODIFIED;
    ev.name = name;
    ev.redraw = redraw ? 1 : 0;
    return ged_event_publish(gedp, &ev, 1, result);
}


enum ged_event_status
ged_event_notify_object_visibility_changed(struct ged *gedp,
					   const char *name,
					   struct ged_event_result *result)
{
    struct ged_event ev;
    std::memset(&ev, 0, sizeof(ev));
    ev.kind = GED_EVENT_OBJECT_VISIBILITY_CHANGED;
    ev.name = name;
    return ged_event_publish(gedp, &ev, 1, result);
}


enum ged_event_status
ged_event_notify_comb_tree_changed(struct ged *gedp,
				   const char *name,
				   int redraw,
				   struct ged_event_result *result)
{
    struct ged_event ev;
    std::memset(&ev, 0, sizeof(ev));
    ev.kind = GED_EVENT_COMB_TREE_CHANGED;
    ev.name = name;
    ev.redraw = redraw ? 1 : 0;
    return ged_event_publish(gedp, &ev, 1, result);
}


enum ged_event_status
ged_event_notify_comb_instance_removed(struct ged *gedp,
				       const char *parent_name,
				       const char *child_name,
				       const char *path,
				       struct ged_event_result *result)
{
    struct ged_event ev;
    std::memset(&ev, 0, sizeof(ev));
    ev.kind = GED_EVENT_COMB_INSTANCE_REMOVED;
    ev.parent_name = parent_name;
    ev.child_name = child_name;
    ev.path = path;
    return ged_event_publish(gedp, &ev, 1, result);
}


enum ged_event_status
ged_event_notify_object_references_removed(struct ged *gedp,
					   const char *name,
					   struct ged_event_result *result)
{
    return ged_event_notify_object_reference_removed_from_parent(gedp, name,
	    nullptr, nullptr, result);
}


enum ged_event_status
ged_event_notify_object_reference_removed_from_parent(struct ged *gedp,
						      const char *name,
						      const char *parent_name,
						      const char *path,
						      struct ged_event_result *result)
{
    struct ged_event ev;
    std::memset(&ev, 0, sizeof(ev));
    ev.kind = GED_EVENT_OBJECT_REFERENCES_REMOVED;
    ev.name = name;
    ev.parent_name = parent_name;
    ev.child_name = name;
    ev.path = path;
    return ged_event_publish(gedp, &ev, 1, result);
}


enum ged_event_status
ged_event_notify_attribute_changed(struct ged *gedp,
				   const char *name,
				   int redraw,
				   struct ged_event_result *result)
{
    struct ged_event ev;
    std::memset(&ev, 0, sizeof(ev));
    ev.kind = GED_EVENT_ATTRIBUTE_CHANGED;
    ev.name = name;
    ev.redraw = redraw ? 1 : 0;
    return ged_event_publish(gedp, &ev, 1, result);
}


enum ged_event_status
ged_event_notify_material_changed(struct ged *gedp,
				  struct ged_event_result *result)
{
    struct ged_event ev;
    std::memset(&ev, 0, sizeof(ev));
    ev.kind = GED_EVENT_MATERIAL_CHANGED;
    return ged_event_publish(gedp, &ev, 1, result);
}


enum ged_event_status
ged_event_notify_object_material_changed(struct ged *gedp,
					 const char *name,
					 struct ged_event_result *result)
{
    struct ged_event ev;
    std::memset(&ev, 0, sizeof(ev));
    ev.kind = GED_EVENT_MATERIAL_CHANGED;
    ev.name = name;
    return ged_event_publish(gedp, &ev, 1, result);
}


enum ged_event_status
ged_event_notify_batch_rebuild(struct ged *gedp,
			       struct ged_event_result *result)
{
    struct ged_event ev;
    std::memset(&ev, 0, sizeof(ev));
    ev.kind = GED_EVENT_BATCH_REBUILD;
    return ged_event_publish(gedp, &ev, 1, result);
}


enum ged_event_status
ged_event_notify_database_metadata_changed(struct ged *gedp,
					   struct ged_event_result *result)
{
    struct ged_event ev;
    std::memset(&ev, 0, sizeof(ev));
    ev.kind = GED_EVENT_DATABASE_METADATA_CHANGED;
    return ged_event_publish(gedp, &ev, 1, result);
}


ged_event_observer_token
ged_event_observer_add(struct ged *gedp,
		       enum ged_event_observer_phase phase,
		       ged_event_observer_func_t func,
		       void *client_data)
{
    struct ged_event_service *state = ged_event_service_get(gedp);
    if (!state || !func)
	return 0;
    if (phase != GED_EVENT_OBSERVER_INTERNAL &&
	phase != GED_EVENT_OBSERVER_POST_RECONCILE)
	return 0;

    std::lock_guard<std::mutex> lock(state->state_mutex);
    ged_event_observer_entry entry;
    entry.token = state->next_token++;
    if (!entry.token)
	entry.token = state->next_token++;
    entry.phase = phase;
    entry.func = func;
    entry.client_data = client_data;
    state->observers.push_back(entry);
    return entry.token;
}


int
ged_event_observer_remove(struct ged *gedp, ged_event_observer_token token)
{
    struct ged_event_service *state = ged_event_service_get(gedp);
    if (!state || !token)
	return 0;

    std::lock_guard<std::mutex> lock(state->state_mutex);
    for (ged_event_observer_entry &entry : state->observers) {
	if (entry.token != token || entry.removed)
	    continue;
	entry.removed = 1;
	if (state->dispatch_depth == 0)
	    ged_event_prune_observers(state);
	return 1;
    }

    return 0;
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
