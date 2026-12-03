/*                   D B _ C H A N G E . C P P
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 *
 * This library is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public License
 * version 2.1 as published by the Free Software Foundation.
 */
/** @file libged/db_change.cpp
 *
 * Public value-owned access to GED database change batches.
 */

#include "common.h"

#include <algorithm>
#include <deque>
#include <mutex>
#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "ged/database.h"

#include "./ged_private.h"
#include "./ged_db_change_private.h"
#include "./ged_owner_private.h"
#include "./ged_db_index_private.h"

struct ged_db_change_set {
    uint64_t revision = 0;
    unsigned int flags = 0;
    std::vector<std::string> added;
    std::vector<std::string> modified;
    std::vector<std::string> removed;
    std::vector<std::pair<std::string, std::string>> renamed;
    std::vector<std::string> paths;
};

/* Bound idle clients by both record overhead and retained string payload. */
static constexpr size_t GED_DB_CHANGE_MAX_RECORDS = 4096;
static constexpr size_t GED_DB_CHANGE_MAX_TEXT_BYTES = 1024 * 1024;

struct ged_db_change_usage {
    size_t records = 1;
    size_t text_bytes = 0;
};

static ged_db_change_usage
ged_db_change_batch_usage(const ged_db_change_batch &change)
{
    ged_db_change_usage usage;
    for (const auto *names : {&change.added, &change.modified,
	    &change.removed, &change.paths}) {
	usage.records += names->size();
	for (const std::string &name : *names)
	    usage.text_bytes += name.size();
    }
    usage.records += change.renamed.size();
    for (const auto &rename : change.renamed)
	usage.text_bytes += rename.first.size() + rename.second.size();
    return usage;
}

struct ged_db_change_service {
    std::mutex mutex;
    std::deque<ged_db_change_batch> history;
    size_t retained_records = 0;
    size_t retained_text_bytes = 0;
    uint64_t next_revision = 1;
    uint64_t reconciled_revision = 0;
    bool reconciling = false;
    bool nref_dirty = true;
    ged_db_change_reconcile_func_t reconcile = nullptr;
    void *data = nullptr;
};

ged_db_change_service *
ged_db_change_service_create(void)
{
    return new ged_db_change_service;
}

void
ged_db_change_service_destroy(ged_db_change_service *service)
{
    delete service;
}

static ged_db_change_service *
ged_db_change_state(struct ged *gedp)
{
    return gedp && gedp->i && gedp->i->i ? gedp->i->i->db_changes : nullptr;
}

void
ged_db_change_reconciler_set_private(struct ged *gedp,
    ged_db_change_reconcile_func_t reconcile, void *data)
{
    ged_db_change_service *state = ged_db_change_state(gedp);
    if (!state)
	return;
    std::lock_guard<std::mutex> guard(state->mutex);
    state->reconcile = reconcile;
    state->data = data;
}

void
ged_db_change_reconciler_clear_private(struct ged *gedp, void *data)
{
    ged_db_change_service *state = ged_db_change_state(gedp);
    if (!state)
	return;
    std::lock_guard<std::mutex> guard(state->mutex);
    if (state->data == data) {
	state->reconcile = nullptr;
	state->data = nullptr;
    }
}

void
ged_db_change_database_reset_private(struct ged *gedp)
{
    ged_db_change_service *state = ged_db_change_state(gedp);
    if (!state)
	return;
    std::lock_guard<std::mutex> guard(state->mutex);
    state->history.clear();
    state->retained_records = 0;
    state->retained_text_bytes = 0;
    state->next_revision = 1;
    state->reconciled_revision = 0;
    state->nref_dirty = true;
}

void
ged_db_change_record_private(struct ged *gedp,
    const struct ged_event *events, size_t count)
{
    ged_db_change_service *state = ged_db_change_state(gedp);
    if (!state || !gedp->dbip || !events || !count)
	return;
    ged_db_change_batch change;
    for (size_t i = 0; i < count; i++) {
	const struct ged_event &event = events[i];
	if (event.path)
	    change.paths.insert(event.path);
	switch (event.kind) {
	    case GED_EVENT_OBJECT_ADDED:
		if (event.name)
		    change.added.insert(event.name);
		change.structural = true;
		change.nref_dirty = true;
		break;
	    case GED_EVENT_OBJECT_REMOVED:
		if (event.name)
		    change.removed.insert(event.name);
		change.structural = true;
		change.nref_dirty = true;
		break;
	    case GED_EVENT_OBJECT_RENAMED:
		if (event.name && event.new_name)
		    change.renamed[event.name] = event.new_name;
		change.structural = true;
		change.nref_dirty = true;
		break;
	    case GED_EVENT_COMB_TREE_CHANGED:
		if (event.name)
		    change.modified.insert(event.name);
		change.structural = true;
		change.nref_dirty = true;
		break;
	    case GED_EVENT_COMB_INSTANCE_REMOVED:
	    case GED_EVENT_OBJECT_REFERENCES_REMOVED:
		if (event.parent_name)
		    change.modified.insert(event.parent_name);
		change.structural = true;
		change.nref_dirty = true;
		break;
	    case GED_EVENT_BATCH_REBUILD:
		change.structural = true;
		change.nref_dirty = true;
		change.rebuild = true;
		break;
	    case GED_EVENT_OBJECT_MODIFIED:
		if (event.name)
		    change.modified.insert(event.name);
		/* Replacing a combination with a primitive makes the completed
		 * librt notification look like an ordinary primitive edit. */
		if (ged_db_index_type_change_private(gedp, event.name)) {
		    change.structural = true;
		    change.nref_dirty = true;
		}
		break;
	    case GED_EVENT_OBJECT_VISIBILITY_CHANGED:
	    case GED_EVENT_ATTRIBUTE_CHANGED:
	    case GED_EVENT_MATERIAL_CHANGED:
		if (event.name)
		    change.modified.insert(event.name);
		break;
	    case GED_EVENT_DATABASE_METADATA_CHANGED:
	    case GED_EVENT_NONE:
		break;
	}
    }


    std::lock_guard<std::mutex> guard(state->mutex);
    change.revision = state->next_revision++;
    const ged_db_change_usage usage = ged_db_change_batch_usage(change);
    state->retained_records += usage.records;
    state->retained_text_bytes += usage.text_bytes;
    if (state->retained_records > GED_DB_CHANGE_MAX_RECORDS ||
	state->retained_text_bytes > GED_DB_CHANGE_MAX_TEXT_BYTES) {
	/* A rebuild supersedes lost detail without losing the latest revision. */
	const uint64_t revision = change.revision;
	state->history.clear();
	change = ged_db_change_batch{};
	change.revision = revision;
	change.structural = true;
	change.nref_dirty = true;
	change.rebuild = true;
	state->retained_records = 1;
	state->retained_text_bytes = 0;
    }
    state->nref_dirty = state->nref_dirty || change.nref_dirty;
    state->history.push_back(std::move(change));
}

uint64_t
ged_db_change_revision_private(struct ged *gedp)
{
    ged_db_change_service *state = ged_db_change_state(gedp);
    if (!state)
	return 0;
    std::lock_guard<std::mutex> guard(state->mutex);
    return state->next_revision - 1;
}

std::vector<ged_db_change_batch>
ged_db_change_snapshots_private(struct ged *gedp, uint64_t after_revision)
{
    std::vector<ged_db_change_batch> snapshots;
    ged_db_change_service *state = ged_db_change_state(gedp);
    if (!state)
	return snapshots;
    std::lock_guard<std::mutex> guard(state->mutex);
    for (const ged_db_change_batch &change : state->history) {
	if (change.revision > after_revision)
	    snapshots.push_back(change);
    }
    return snapshots;
}

static const std::vector<std::string> *
ged_db_change_objects(const struct ged_db_change_set *changes,
	enum ged_db_change_object_kind kind)
{
    if (!changes)
	return nullptr;

    switch (kind) {
	case GED_DB_CHANGE_OBJECT_ADDED:
	    return &changes->added;
	case GED_DB_CHANGE_OBJECT_MODIFIED:
	    return &changes->modified;
	case GED_DB_CHANGE_OBJECT_REMOVED:
	    return &changes->removed;
	default:
	    return nullptr;
    }
}

int
ged_db_change_available(struct ged *gedp)
{
    return gedp && gedp->dbip && ged_db_change_state(gedp) ? 1 : 0;
}

struct ged_db_change_set *
ged_db_change_set_create(struct ged *gedp, uint64_t after_revision)
{
    if (!ged_db_change_available(gedp))
	return nullptr;

    struct ged_db_change_set *changes = new ged_db_change_set;
    std::set<std::string> added;
    std::set<std::string> modified;
    std::set<std::string> removed;
    std::map<std::string, std::string> renamed;
    std::set<std::string> paths;

    for (const ged_db_change_batch &change :
	ged_db_change_snapshots_private(gedp, after_revision)) {
	changes->revision = change.revision;
	if (change.structural)
	    changes->flags |= GED_DB_CHANGE_STRUCTURAL;
	if (change.nref_dirty)
	    changes->flags |= GED_DB_CHANGE_NREF_DIRTY;
	if (change.rebuild)
	    changes->flags |= GED_DB_CHANGE_REBUILD;
	added.insert(change.added.begin(), change.added.end());
	modified.insert(change.modified.begin(), change.modified.end());
	removed.insert(change.removed.begin(), change.removed.end());
	for (const auto &rename : change.renamed)
	    renamed[rename.first] = rename.second;
	paths.insert(change.paths.begin(), change.paths.end());
    }

    changes->added.assign(added.begin(), added.end());
    changes->modified.assign(modified.begin(), modified.end());
    changes->removed.assign(removed.begin(), removed.end());
    changes->renamed.assign(renamed.begin(), renamed.end());
    changes->paths.assign(paths.begin(), paths.end());
    return changes;
}

void
ged_db_change_set_destroy(struct ged_db_change_set *changes)
{
    delete changes;
}

uint64_t
ged_db_change_set_revision(const struct ged_db_change_set *changes)
{
    return changes ? changes->revision : 0;
}

unsigned int
ged_db_change_set_flags(const struct ged_db_change_set *changes)
{
    return changes ? changes->flags : 0;
}

size_t
ged_db_change_set_object_count(const struct ged_db_change_set *changes,
	enum ged_db_change_object_kind kind)
{
    const std::vector<std::string> *objects =
	ged_db_change_objects(changes, kind);
    return objects ? objects->size() : 0;
}

const char *
ged_db_change_set_object_at(const struct ged_db_change_set *changes,
	enum ged_db_change_object_kind kind, size_t index)
{
    const std::vector<std::string> *objects =
	ged_db_change_objects(changes, kind);
    return (objects && index < objects->size()) ?
	(*objects)[index].c_str() : nullptr;
}

size_t
ged_db_change_set_rename_count(const struct ged_db_change_set *changes)
{
    return changes ? changes->renamed.size() : 0;
}

const char *
ged_db_change_set_rename_old_at(const struct ged_db_change_set *changes,
	size_t index)
{
    return (changes && index < changes->renamed.size()) ?
	changes->renamed[index].first.c_str() : nullptr;
}

const char *
ged_db_change_set_rename_new_at(const struct ged_db_change_set *changes,
	size_t index)
{
    return (changes && index < changes->renamed.size()) ?
	changes->renamed[index].second.c_str() : nullptr;
}

size_t
ged_db_change_set_path_count(const struct ged_db_change_set *changes)
{
    return changes ? changes->paths.size() : 0;
}

const char *
ged_db_change_set_path_at(const struct ged_db_change_set *changes,
	size_t index)
{
    return (changes && index < changes->paths.size()) ?
	changes->paths[index].c_str() : nullptr;
}

static unsigned int
ged_db_change_reconcile_on_owner(struct ged *gedp)
{
    ged_db_change_service *state = ged_db_change_state(gedp);
    if (!state)
	return GED_DB_CHANGE_EFFECT_NONE;

    std::vector<ged_db_change_batch> pending;
    ged_db_change_reconcile_func_t reconcile = nullptr;
    void *data = nullptr;
    bool update_nref = false;
    {
	std::lock_guard<std::mutex> guard(state->mutex);
	if (state->reconciling)
	    return GED_DB_CHANGE_EFFECT_NONE;
	if (!state->reconcile) {
	    state->reconciled_revision = state->next_revision - 1;
	    return GED_DB_CHANGE_EFFECT_NONE;
	}
	reconcile = state->reconcile;
	data = state->data;
	for (const ged_db_change_batch &change : state->history) {
	    if (change.revision > state->reconciled_revision)
		pending.push_back(change);
	}
	state->reconciling = true;
    }
    struct reconcile_guard {
	ged_db_change_service *service;
	~reconcile_guard()
	{
	    std::lock_guard<std::mutex> guard(service->mutex);
	    service->reconciling = false;
	}
    } reset{state};
    if (!pending.empty() && !ged_db_index_prepare_private(gedp))
	return GED_DB_CHANGE_EFFECT_ERROR;
    if (!pending.empty()) {
	std::lock_guard<std::mutex> guard(state->mutex);
	update_nref = state->nref_dirty;
	state->nref_dirty = false;
    }
    if (update_nref)
	ged_db_index_nref_private(gedp);
    unsigned int effects = GED_DB_CHANGE_EFFECT_NONE;
    for (const ged_db_change_batch &change : pending) {
	const unsigned int applied = reconcile(gedp, change, data);
	effects |= applied;
	if (applied & GED_DB_CHANGE_EFFECT_ERROR)
	    break;
	std::lock_guard<std::mutex> guard(state->mutex);
	state->reconciled_revision = change.revision;
    }
    return effects;
}

unsigned int
ged_db_change_reconcile(struct ged *gedp)
{
    unsigned int effects = GED_DB_CHANGE_EFFECT_NONE;
    if (!ged_owner_invoke_private(gedp, [&]() {
	effects = ged_db_change_reconcile_on_owner(gedp);
    }))
	return GED_DB_CHANGE_EFFECT_ERROR;
    return effects;
}

unsigned int
ged_db_change_update(struct ged *gedp)
{
    const unsigned int effects = ged_db_change_reconcile(gedp);
    if (!(effects & GED_DB_CHANGE_EFFECT_ERROR))
	(void)ged_db_change_acknowledge(gedp, ged_db_change_revision_private(gedp));
    return effects;
}

int
ged_db_change_acknowledge(struct ged *gedp, uint64_t revision)
{
    ged_db_change_service *state = ged_db_change_state(gedp);
    if (!state)
	return 0;
    std::lock_guard<std::mutex> guard(state->mutex);
    revision = std::min(revision, state->reconciled_revision);
    while (!state->history.empty() && state->history.front().revision <= revision) {
	const ged_db_change_usage usage = ged_db_change_batch_usage(state->history.front());
	state->retained_records -= usage.records;
	state->retained_text_bytes -= usage.text_bytes;
	state->history.pop_front();
    }
    return 1;
}

// Local Variables:
// tab-width: 8
// mode: C++
// c-basic-offset: 4
// indent-tabs-mode: t
// c-file-style: "stroustrup"
// End:
// ex: shiftwidth=4 tabstop=8
