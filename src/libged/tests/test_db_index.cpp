/*                   T E S T _ D B _ I N D E X . C P P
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
/** @file test_db_index.cpp */

#include "common.h"

#include <algorithm>
#include <cstdio>
#include <cstring>
#include <set>
#include <string>
#include <vector>

#include "bu/app.h"
#include "bu/file.h"
#include "bu/hash.h"
#include "ged.h"
#include "rt/db_batch.h"
#include "rt/db_revision.h"
#include "ged/database.h"
#include "ged/db_index.h"
#include "ged/isolate.h"
#include "ged/comb_edit.h"
#include "ged/event.h"
#include "ged/selection.h"
#include "wdb.h"

static int failures = 0;

#define CHECK(_condition, _message) do { \
	if (!(_condition)) { \
	    bu_log("FAIL [%s:%d] %s\n", __FILE__, __LINE__, (_message)); \
	    failures++; \
	} \
    } while (0)

static ged_db_index_id
name_id(const char *name)
{
    return bu_data_hash(name, std::strlen(name));
}

static int
create_fixture(const char *path)
{
    struct rt_wdb *wdbp = wdb_fopen(path);
    if (!wdbp)
	return 0;

    point_t center = VINIT_ZERO;
    struct wmember inner_members;
    struct wmember outer_members;
    mat_t first_matrix;
    mat_t second_matrix;
    BU_LIST_INIT(&inner_members.l);
    BU_LIST_INIT(&outer_members.l);
    MAT_IDN(first_matrix);
    MAT_IDN(second_matrix);
    MAT_DELTAS(first_matrix, 1.0, 2.0, 3.0);
    MAT_DELTAS(second_matrix, 4.0, 5.0, 6.0);

    int ok = (mk_sph(wdbp, "leaf.s", center, 1.0) == 0);
    ok = ok && (mk_addmember("leaf.s", &inner_members.l, first_matrix,
	WMOP_UNION) != NULL);
    ok = ok && (mk_addmember("leaf.s", &inner_members.l, second_matrix,
	WMOP_SUBTRACT) != NULL);
    ok = ok && (mk_addmember("missing.s", &inner_members.l, NULL,
	WMOP_UNION) != NULL);
    ok = ok && (mk_comb(wdbp, "inner.g", &inner_members.l, 0, NULL, NULL,
	NULL, 0, 0, 0, 0, 0, 0, 0) == 0);
    ok = ok && (mk_addmember("inner.g", &outer_members.l, NULL,
	WMOP_UNION) != NULL);
    ok = ok && (mk_addmember("inner.g", &outer_members.l, NULL,
	WMOP_UNION) != NULL);
    ok = ok && (mk_comb(wdbp, "outer.g", &outer_members.l, 0, NULL, NULL,
	NULL, 0, 0, 0, 0, 0, 0, 0) == 0);

    db_close(wdbp->dbip);
    return ok;
}

static void
check_children(struct ged *gedp)
{
    ged_db_index_id inner_id = name_id("inner.g");
    ged_db_index_id leaf_id = name_id("leaf.s");
    ged_db_index_id duplicate_leaf_id = 0;
    struct ged_db_index_record inner = {};
    CHECK(ged_db_index_record_get(gedp, inner_id, &inner) == 1,
	"inner combination record is available");
    CHECK(inner.is_comb == 1 && inner.child_count == 3,
	"inner combination reports all direct occurrences");

    for (size_t row = 0; row < inner.child_count; ++row) {
	struct ged_db_index_child child = {};
	CHECK(ged_db_index_child_at(gedp, inner_id, row, &child) == 1,
	    "child row is available");
	if (child.record.id == leaf_id) {
	    CHECK(!child.record.is_instance,
		"first child use retains the canonical id");
	    CHECK(child.matrix_valid && EQUAL(child.matrix[MDX], 1.0) &&
		EQUAL(child.matrix[MDY], 2.0) &&
		EQUAL(child.matrix[MDZ], 3.0),
		"first child use retains its matrix");
	}
	if (child.record.object_id == leaf_id && child.record.is_instance) {
	    duplicate_leaf_id = child.record.id;
	    CHECK(child.record.name && BU_STR_EQUAL(child.record.name,
		"leaf.s@1"), "duplicate child has an occurrence name");
	    CHECK(child.bool_op == DB_OP_SUBTRACT,
		"duplicate child retains its boolean operation");
	    CHECK(child.matrix_valid && EQUAL(child.matrix[MDX], 4.0) &&
		EQUAL(child.matrix[MDY], 5.0) &&
		EQUAL(child.matrix[MDZ], 6.0),
		"duplicate child retains its matrix");
	}
	if (child.record.name && BU_STR_EQUAL(child.record.name, "missing.s")) {
	    CHECK(child.record.valid && !child.record.dp,
		"invalid references remain queryable");
	}
    }
    CHECK(duplicate_leaf_id != 0,
	"duplicate child receives a distinct occurrence id");
    CHECK(ged_db_index_object_use_count(gedp, leaf_id) == 2,
	"reverse uses include both child occurrences");
    CHECK(ged_db_index_object_use_count(gedp, duplicate_leaf_id) == 2,
	"reverse use queries canonicalize occurrence ids");
}

static void
check_shared_chain(struct ged *g, int mode)
{
    struct rt_wdb *writer = wdb_dbopen(g->dbip, mode);
    point_t center = VINIT_ZERO;
    if (!writer || mk_sph(writer, "pin", center, 1.0)) {
	CHECK(false, "create isolated editing fixture");
	return;
    }
    const char *edges[][2] = {
	{"inner", "pin"}, {"other_pin", "pin"},
	{"shared", "inner"}, {"other_inner", "inner"},
	{"left", "shared"}, {"other_shared", "shared"},
	{"top", "left"}, {"other_left", "left"}
    };
    for (auto &edge : edges) {
	struct wmember members;
	BU_LIST_INIT(&members.l);
	CHECK(mk_addmember(edge[1], &members.l, NULL, WMOP_UNION) &&
	    !mk_lcomb(writer, edge[0], &members, 0, NULL, NULL, NULL, 0),
	    "attach a second parent at every level");
    }

    const char *target = "top/left/shared/inner/pin";
    const char *unchanged[] = {
	"other_left/left/shared/inner/pin", "other_shared/shared/inner/pin",
	"other_inner/inner/pin", "other_pin/pin"
    };
    struct rt_db_internal ip;
    RT_DB_INTERNAL_INIT(&ip);
    auto dp = db_lookup(g->dbip, "pin", LOOKUP_QUIET);
    if (!dp || rt_db_get_internal(&ip, dp, g->dbip, nullptr) != ID_ELL) {
	CHECK(false, "load primitive geometry");
	return;
    }
    const double shift = 25.0;
    static_cast<rt_ell_internal *>(ip.idb_ptr)->v[X] = shift;
    struct ged_isolation *plan = nullptr;
    CHECK(ged_isolation_plan(g, target, &ip, &plan) == GED_ISOLATION_OK,
	"plan a staged replacement under shared ancestors");
    rt_db_free_internal(&ip);
    if (!plan)
	return;
    CHECK(ged_isolation_count(plan) == 5 &&
	BU_STR_EQUAL(ged_isolation_destination(plan, 0), "top"),
	"only the top can be rewritten");
    for (auto path : unchanged)
	CHECK(ged_isolation_track(g, plan, path) > 0, "track incoming branch");
    size_t calls = 0;
    auto observer = mode == RT_WDB_TYPE_DB_INMEM ? ged_event_observer_add(g, GED_EVENT_OBSERVER_POST_RECONCILE,
	    [](struct ged *ctx, const struct ged_event *events, size_t n,
		    const struct ged_event_result *, void *data) {
		++*static_cast<size_t *>(data);
		CHECK(n == 5, "one event per record in the shared chain");
		for (size_t i = 0; i < n; ++i)
		    CHECK(db_lookup(ctx->dbip, events[i].name, LOOKUP_QUIET),
			    "observer sees the complete published chain");
	    }, &calls) : 0;
    CHECK(ged_isolation_apply(g, plan) == GED_ISOLATION_OK, "apply full path copy");
    if (observer)
	ged_event_observer_remove(g, observer);
    if (mode == RT_WDB_TYPE_DB_INMEM)
	CHECK(calls == 1, "one GED notification for five records");
    CHECK(BU_STR_EQUAL(ged_isolation_path(plan, 0), "top/left_ng1/shared_ng1/inner_ng1/pin_ng1"),
	"private path includes every shared level");
    size_t index = 1;
    for (auto path : unchanged) {
	CHECK(BU_STR_EQUAL(ged_isolation_path(plan, index), path) &&
	    ged_db_index_path_exists(g, path), "incoming branch retains its original path");
	++index;
    }
    for (auto name : {"pin", "pin_ng1"}) {
	RT_DB_INTERNAL_INIT(&ip);
	dp = db_lookup(g->dbip, name, LOOKUP_QUIET);
	if (!dp || rt_db_get_internal(&ip, dp, g->dbip, nullptr) != ID_ELL) {
	    CHECK(false, "load committed primitive");
	    continue;
	}
	double expected = BU_STR_EQUAL(name, "pin") ? 0.0 : shift;
	CHECK(EQUAL(static_cast<rt_ell_internal *>(ip.idb_ptr)->v[X], expected),
	    "only the private primitive has the new geometry");
	rt_db_free_internal(&ip);
    }
    CHECK(ged_isolation_undo(g, plan) == GED_ISOLATION_OK &&
	ged_db_index_path_exists(g, target), "restore the original full chain");
    ged_isolation_free(plan);

    const char *paths[] = {target, unchanged[0]};
    CHECK(ged_isolation_plan_paths(g, GED_ISOLATION_MEMBER, paths, 1, nullptr, &plan) == GED_ISOLATION_OK &&
	ged_isolation_count(plan) == 2, "member redirects just the immediate parent");
    CHECK(ged_isolation_apply(g, plan) == GED_ISOLATION_OK &&
	ged_db_index_path_exists(g, "other_inner/inner/pin_ng1") &&
	ged_db_index_path_exists(g, "other_pin/pin"), "all uses of inner follow the member");
    CHECK(ged_isolation_undo(g, plan) == GED_ISOLATION_OK, "undo member rewrite");
    ged_isolation_free(plan);
    if (mode != RT_WDB_TYPE_DB_INMEM)
	return;

    CHECK(ged_isolation_plan_paths(g, GED_ISOLATION_PATHS, paths, 2, nullptr, &plan) == GED_ISOLATION_OK &&
	ged_isolation_count(plan) == 4, "both uses of left can share a single rewrite");
    CHECK(ged_isolation_apply(g, plan) == GED_ISOLATION_OK &&
	BU_STR_EQUAL(ged_isolation_path(plan, 0), "top/left/shared_ng1/inner_ng1/pin_ng1") &&
	BU_STR_EQUAL(ged_isolation_path(plan, 1), "other_left/left/shared_ng1/inner_ng1/pin_ng1"),
	"shared variant, stable tracked input order");
    CHECK(ged_db_index_path_exists(g, unchanged[1]), "unselected branch stays independent");
    CHECK(ged_isolation_undo(g, plan) == GED_ISOLATION_OK, "undo grouped edit");
    ged_isolation_free(plan);
    paths[1] = target;
    CHECK(ged_isolation_plan_paths(g, GED_ISOLATION_PATHS, paths, 2, nullptr, &plan) == GED_ISOLATION_INVALID &&
	!plan, "reject duplicate paths");
}

static void
check_isolation(struct ged *g)
{
    const char *path = "outer.g/inner.g/leaf.s";
    const char *sibling = "outer.g/inner.g@1/leaf.s@1";
    struct ged_isolation *plan = nullptr;
    CHECK(ged_isolation_plan(g, "inner.g/leaf.s", nullptr, &plan) == GED_ISOLATION_INVALID,
	"partial paths cannot identify a unique occurrence");
    CHECK(ged_isolation_plan(g, path, nullptr, &plan) == GED_ISOLATION_OK,
	"shared path can be isolated");
    if (!plan)
	return;
    CHECK(ged_isolation_count(plan) == 3 &&
	BU_STR_EQUAL(ged_isolation_source(plan, 0), "outer.g") &&
	BU_STR_EQUAL(ged_isolation_destination(plan, 1), "inner.g_ng1"),
	"planner reports the existing parent and new records");
    CHECK(ged_isolation_track(g, plan, sibling) == 1 &&
	ged_isolation_track(g, plan, "outer.g/inner.g/leaf.s@1") == 2,
	"track duplicate members at both levels");
    CHECK(ged_isolation_apply(g, plan) == GED_ISOLATION_OK, "apply isolation");
    CHECK(BU_STR_EQUAL(ged_isolation_path(plan, 0), "outer.g/inner.g_ng1/leaf.s_ng1") &&
	BU_STR_EQUAL(ged_isolation_path(plan, 1), "outer.g/inner.g/leaf.s@1") &&
	BU_STR_EQUAL(ged_isolation_path(plan, 2), "outer.g/inner.g_ng1/leaf.s"),
	"both duplicate suffixes rebind by row");
    ged_db_index_child child{};
    CHECK(ged_db_index_child_at(g, name_id("inner.g_ng1"), 1, &child) &&
	child.bool_op == DB_OP_SUBTRACT && child.matrix_valid && EQUAL(child.matrix[MDX], 4.0),
	"subtraction and transform survive copying");
    CHECK(ged_isolation_undo(g, plan) == GED_ISOLATION_OK &&
	BU_STR_EQUAL(ged_isolation_path(plan, 1), sibling) &&
	!db_lookup(g->dbip, "leaf.s_ng1", LOOKUP_QUIET),
	"undo restores original rows and removes private objects");
    CHECK(ged_isolation_apply(g, plan) == GED_ISOLATION_OK &&
	ged_isolation_undo(g, plan) == GED_ISOLATION_OK, "redo isolation");
    ged_db_index_note_object_name_change(g, "leaf.s", GED_DB_INDEX_OBJECT_CHANGED);
    CHECK(ged_isolation_apply(g, plan) == GED_ISOLATION_STALE &&
	!db_lookup(g->dbip, "inner.g_ng1", LOOKUP_QUIET),
	"stale apply makes no changes");
    ged_isolation_free(plan);
}

static void
check_paths(struct ged *gedp)
{
    ged_db_index_id leaf_id = name_id("leaf.s");
    const char *path = "outer.g/inner.g@1/leaf.s@1";
    ged_db_index_id ids[3] = {0, 0, 0};
    CHECK(ged_db_index_path_resolve(gedp, path, NULL, 0) == 3,
	"occurrence-qualified path reports its depth");
    CHECK(ged_db_index_path_resolve(gedp, path, ids, 3) == 3,
	"occurrence-qualified path resolves to ids");
    CHECK(ids[1] != name_id("inner.g") && ids[2] != leaf_id,
	"resolved path preserves duplicate occurrence identity");

    struct bu_vls printed = BU_VLS_INIT_ZERO;
    CHECK(ged_db_index_path_print(gedp, &printed, ids, 3, 0, 0) == 1,
	"resolved path is printable");
    CHECK(BU_STR_EQUAL(bu_vls_cstr(&printed), path),
	"printed path preserves occurrence qualifiers");
    bu_vls_free(&printed);

    CHECK(ged_db_index_affected_path_count(gedp, leaf_id, 0) == 4,
	"affected paths include every nested duplicate occurrence");
    std::set<std::string> affected;
    for (size_t row = 0; row < 4; ++row) {
	size_t path_len = ged_db_index_affected_path_at(gedp, leaf_id, row,
	    NULL, 0, 0);
	std::vector<ged_db_index_id> affected_ids(path_len);
	CHECK(ged_db_index_affected_path_at(gedp, leaf_id, row,
	    affected_ids.data(), affected_ids.size(), 0) == path_len,
	    "affected path ids are available");
	struct bu_vls affected_path = BU_VLS_INIT_ZERO;
	CHECK(ged_db_index_path_print(gedp, &affected_path,
	    affected_ids.data(), affected_ids.size(), 0, 0) == 1,
	    "affected path is printable");
	affected.insert(bu_vls_cstr(&affected_path));
	bu_vls_free(&affected_path);
    }
    CHECK(affected.size() == 4,
	"affected paths retain independent duplicate identities");
}

static void
check_removed_record(struct ged *gedp, const struct ged_event *events,
	size_t count, const struct ged_event_result *UNUSED(result),
	void *UNUSED(client_data))
{
    for (size_t i = 0; i < count; i++) {
	if (events[i].kind != GED_EVENT_OBJECT_REMOVED)
	    continue;

	struct ged_db_index_record record = {};
	CHECK(ged_db_index_record_get(gedp, name_id(events[i].name), &record)
	    && !record.dp, "removal observer sees an invalid reference");
    }
}


static void
check_updates(struct ged *gedp)
{
    struct rt_wdb *wdbp = wdb_dbopen(gedp->dbip, RT_WDB_TYPE_DB_DISK);
    CHECK(wdbp != RT_WDB_NULL, "database writer is available");
    if (!wdbp)
	return;

    point_t center = {10.0, 0.0, 0.0};
    CHECK(mk_sph(wdbp, "added.s", center, 2.0) == 0,
	"direct librt addition succeeds");
    CHECK(ged_db_index_refresh_flags(gedp) & GED_DB_INDEX_REFRESH_DB_CHANGE,
	"GED events invalidate the hierarchy index after addition");
    struct ged_db_index_record added = {};
    CHECK(ged_db_index_record_get(gedp, name_id("added.s"), &added) == 1,
	"added object is visible after refresh");

    struct directory *added_dp = db_lookup(gedp->dbip, "added.s", LOOKUP_QUIET);
    CHECK(added_dp != RT_DIR_NULL &&
	db_rename(gedp->dbip, added_dp, "renamed.s") == 0,
	"direct librt rename succeeds");
    CHECK(ged_db_index_refresh_flags(gedp) & GED_DB_INDEX_REFRESH_DB_CHANGE,
	"rename bridge invalidates the hierarchy index");
    struct ged_db_index_record renamed = {};
    CHECK(ged_db_index_record_get(gedp, name_id("renamed.s"), &renamed) == 1,
	"renamed object is visible after refresh");
    CHECK(ged_db_index_record_get(gedp, name_id("added.s"), &added) == 1 &&
	!added.dp && added.name && BU_STR_EQUAL(added.name, "added.s"),
	"obsolete object id remains available as an invalid reference");

    const auto observer = ged_event_observer_add(gedp,
	GED_EVENT_OBSERVER_POST_RECONCILE, check_removed_record, nullptr);
    CHECK(observer != 0, "index removal observer registers");
    CHECK(renamed.dp && db_dirdelete(gedp->dbip, renamed.dp) == 0,
	"direct librt removal succeeds");
    CHECK(ged_db_index_record_get(gedp, name_id("renamed.s"), &renamed)
	&& !renamed.dp, "observer query cannot cache a removed directory entry");
    ged_event_observer_remove(gedp, observer);

    const auto revision = ged_db_index_refresh(gedp);
    CHECK(ged_db_index_path_resolve(gedp, "unknown.s", NULL, 0) == 0 &&
	ged_db_index_refresh(gedp) == revision,
	"a path miss does not rebuild a current index");
}

static void
check_failed_refresh(struct ged *gedp, enum ged_event_kind kind)
{
    const auto revision = ged_db_index_refresh(gedp);
    auto *parent = db_lookup(gedp->dbip, "inner.g", LOOKUP_QUIET);
    struct ged_db_index_record published = {};
    if (!parent || !ged_db_index_record_get(gedp, name_id("inner.g"), &published)) {
	CHECK(false, "failure fixture has a published combination");
	return;
    }

    const std::string original_name = published.name;
    const auto address = parent->d_addr;
    parent->d_addr = RT_DIR_PHONY_ADDR;
    struct ged_event event;
    ged_event_init(&event);
    event.kind = kind;
    event.name = original_name.c_str();
    CHECK(ged_event_publish(gedp, &event, 1, nullptr) == GED_EVENT_OK,
	"queue a combination with an unreadable address");
    CHECK(ged_db_change_update(gedp) == GED_DB_CHANGE_EFFECT_ERROR,
	"a failed index rebuild prevents journal reconciliation");
    auto *changes = ged_db_change_set_create(gedp, 0);
    CHECK(ged_db_change_set_revision(changes) != 0,
	"a failed reconciliation retains journal entries");
    ged_db_change_set_destroy(changes);
    const auto failed_revision = ged_db_index_refresh(gedp);
    CHECK(failed_revision == 0, "an unreadable combination prevents publication");
    if (!failed_revision) {
	CHECK(ged_db_index_refresh_flags(gedp) == 0, "failure does not report pending flags as consumed");
	CHECK(published.name && original_name == published.name,
	    "failure keeps the published name storage intact");
    }

    parent->d_addr = address;
    CHECK(ged_db_index_refresh_flags(gedp) & GED_DB_INDEX_REFRESH_DB_CHANGE,
	"repair retries the pending rebuild without another change notification");
    CHECK(ged_db_index_refresh(gedp) == revision + 1,
	"only successful publication advances the revision");
    CHECK(!(ged_db_change_update(gedp) & GED_DB_CHANGE_EFFECT_ERROR),
	"journal reconciliation succeeds after repair");
    changes = ged_db_change_set_create(gedp, 0);
    CHECK(changes && ged_db_change_set_revision(changes) == 0,
	"successful update acknowledges the repaired change");
    ged_db_change_set_destroy(changes);
    check_children(gedp);
    check_paths(gedp);
}

static void
check_incremental_refresh(struct ged *gedp)
{
    const auto leaf_id = name_id("leaf.s");
    const auto duplicate_id = name_id("leaf.s@1");
    const auto revision = ged_db_index_refresh(gedp);
    auto *unrelated = db_lookup(gedp->dbip, "outer.g", LOOKUP_QUIET);
    CHECK(unrelated, "incremental fixture has an unrelated combination");
    if (!unrelated)
	return;
    const auto address = unrelated->d_addr;
    unrelated->d_addr = RT_DIR_PHONY_ADDR;
    CHECK(ged_db_index_note_object_name_change(gedp, "leaf.s", GED_DB_INDEX_OBJECT_CHANGED),
	"primitive edit is queued");
    const auto next_revision = ged_db_index_refresh(gedp);
    unrelated->d_addr = address;
    CHECK(next_revision == revision + 1,
	"primitive refresh does not import an unrelated combination");

    auto *leaf = db_lookup(gedp->dbip, "leaf.s", LOOKUP_QUIET);
    CHECK(leaf && db_dirdelete(gedp->dbip, leaf) == 0,
	"remove an object with duplicate uses");
    struct ged_db_index_record duplicate = {};
    CHECK(ged_db_index_record_get(gedp, duplicate_id, &duplicate) && !duplicate.dp,
	"duplicate selector does not retain the removed directory pointer");

    struct rt_wdb *writer = wdb_dbopen(gedp->dbip, RT_WDB_TYPE_DB_DISK);
    const point_t center = VINIT_ZERO;
    CHECK(writer && mk_sph(writer, "leaf.s", center, 1.0) == 0,
	"recreate the same object name");
    auto *recreated = db_lookup(gedp->dbip, "leaf.s", LOOKUP_QUIET);
    CHECK(recreated && ged_db_index_record_get(gedp, duplicate_id, &duplicate) &&
	duplicate.dp == recreated && duplicate.object_id == leaf_id,
	"duplicate selector resolves to the recreated object");

    const char *remove[] = {"comb", "inner.g", "rm", "leaf.s"};
    CHECK(ged_exec(gedp, 4, remove) == BRLCAD_OK,
	"remove duplicate uses from the edited combination");
    CHECK(!ged_db_index_record_get(gedp, duplicate_id, &duplicate) &&
	!ged_db_index_object_use_count(gedp, leaf_id),
	"removed duplicate selectors and reverse uses are retired");
}

static void
check_inmem_writes(struct ged *gedp)
{
    struct rt_wdb *writer = wdb_dbopen(gedp->dbip, RT_WDB_TYPE_DB_INMEM);
    CHECK(writer != RT_WDB_NULL, "in-memory writer is available");
    if (!writer)
	return;

    const char *combination = "inmem.c";
    const char *children[] = {"leaf.s", "inner.g"};
    for (const char *child : children) {
	struct wmember members;
	BU_LIST_INIT(&members.l);
	CHECK(mk_addmember(child, &members.l, NULL, WMOP_UNION) != NULL &&
	    mk_lcomb(writer, combination, &members, 0, NULL, NULL, NULL, 0) == 0,
	    "in-memory combination write succeeds");
	struct ged_db_index_child record = {};
	CHECK(ged_db_index_child_at(gedp, name_id(combination), 0, &record) &&
	    record.record.object_id == name_id(child),
	    "index observes new in-memory combination contents");
    }
}


static void
check_primitive_reference_tops(struct ged *gedp)
{
    const char *sketch = "profile.skt";
    const char *extrusion = "profile_extrusion.s";
    const char *make[] = {"make", sketch, "sketch"};
    struct rt_wdb *writer = wdb_dbopen(gedp->dbip, RT_WDB_TYPE_DB_DISK);
    const point_t base = VINIT_ZERO;
    const vect_t height = {0.0, 0.0, 1.0};
    const vect_t u = {1.0, 0.0, 0.0};
    const vect_t v = {0.0, 1.0, 0.0};
    CHECK(writer && ged_exec(gedp, 3, make) == BRLCAD_OK &&
	mk_extrusion(writer, extrusion, sketch, base, height, u, v, 0) == 0,
	"create an extrusion with a sketch reference");
    std::vector<ged_db_index_id> tops(ged_db_index_tops(gedp, 0, NULL, 0));
    ged_db_index_tops(gedp, 0, tops.data(), tops.size());
    CHECK(std::find(tops.begin(), tops.end(), name_id(extrusion)) != tops.end() &&
	std::find(tops.begin(), tops.end(), name_id(sketch)) == tops.end(),
	"index tops account for non-combination references");
}


static void
check_index_lifecycle(struct ged *gedp, const char *path)
{
    struct ged_db_index_record record = {};
    CHECK(ged_db_index_record_get(gedp, name_id("outer.g"), &record) &&
	record.dp, "index contains a live directory entry before close");

    const char *close[] = {"closedb"};
    if (ged_exec(gedp, 1, close) != BRLCAD_OK) {
	CHECK(false, "database closes");
	return;
    }

    CHECK(!ged_db_index_available(gedp) &&
	!ged_db_index_record_get(gedp, name_id("outer.g"), &record) &&
	!record.dp && !record.name, "closed database exposes no stale index record");

    const char *open[] = {"opendb", path};
    CHECK(ged_exec(gedp, 2, open) == BRLCAD_OK, "database reopens");
    CHECK(!ged_db_index_record_get(gedp, name_id("renamed.s"), &record),
	"previous database's removed-name records are discarded");
}

static void
check_selection(struct ged *gedp)
{
    ged_db_index_id path[3] = {0, 0, 0};
    CHECK(ged_selection_state_available(gedp) == 1,
	"semantic selection service is available");
    CHECK(ged_db_index_path_resolve(gedp,
	"outer.g/inner.g@1/leaf.s@1", path, 3) == 3,
	"selection fixture path resolves");

    ged_db_index_id selected_hash =
	ged_db_index_path_hash(gedp, path, 3, 0);
    ged_db_index_id parent_hash =
	ged_db_index_path_hash(gedp, path, 3, 2);
    CHECK(ged_selection_batch_begin(gedp) == 1,
	"selection batch begins");
    CHECK(ged_selection_select_path_ids(gedp, NULL, path, 3, 0) == 1,
	"occurrence-qualified ids are selectable");
    CHECK(ged_selection_recompute(gedp, NULL) == 1,
	"selection hierarchy recomputes");
    CHECK(ged_selection_batch_end(gedp) == 1,
	"selection batch ends");
    CHECK(ged_selection_count(gedp, NULL) == 1,
	"default set contains one selected occurrence");
    CHECK(ged_selection_is_path_selected(gedp, NULL, selected_hash) == 1,
	"selected occurrence hash is retained");
    CHECK(ged_selection_is_path_active_parent(gedp, NULL, parent_hash) == 1,
	"selected occurrence marks its parent path active");
    CHECK(ged_selection_is_object_immediate_parent(gedp, NULL,
	name_id("inner.g")) == 1,
	"selected occurrence identifies its immediate parent object");
    CHECK(ged_selection_is_object_grand_parent(gedp, NULL,
	name_id("outer.g")) == 1,
	"selected occurrence identifies its grandparent object");

    CHECK(ged_selection_select_path(gedp, "qa_named",
	"outer.g/inner.g/leaf.s", 1) == 1,
	"named selection set accepts a canonical path");
    CHECK(ged_selection_set_match_count(gedp, "qa_*") == 1,
	"named selection sets support pattern matching");
    CHECK(ged_selection_clear_matching(gedp, "qa_*") == 1,
	"matching named selection sets clear together");
    CHECK(ged_selection_deselect_path_ids(gedp, NULL, path, 3, 1) == 1 &&
	ged_selection_count(gedp, NULL) == 0,
	"selected occurrence can be removed independently");
}

static struct ged *
memory_copy(struct db_i *source)
{
    auto db = db_open_inmem_ex(DB_OPEN_INMEM_COMB_INSTANCES);
    if (!db)
	return nullptr;
    if (db_dump(wdb_dbopen(db, RT_WDB_TYPE_DB_INMEM), source) < 0) {
	db_close(db);
	return nullptr;
    }
    auto g = ged_create();
    if (!g || ged_db_attach(g, db) != BRLCAD_OK) {
	if (g)
	    ged_close(g);
	db_close(db);
	return nullptr;
    }
    CHECK(ged_db_attach(g, source) == BRLCAD_ERROR && g->dbip == db,
	    "attach cannot displace an existing database");
    struct db_i *old = nullptr;
    auto tmp = db_create_inmem();
    CHECK(ged_db_exchange(g, db, &old) == BRLCAD_ERROR && !old && g->dbip == db,
	    "reject self exchange without transferring ownership");
    CHECK(ged_db_exchange(g, tmp, nullptr) == BRLCAD_ERROR && g->dbip == db,
	    "exchange requires storage for retained reference");
    auto view = g->ged_gvp;
    CHECK(ged_db_exchange(g, tmp, &old) == BRLCAD_OK && old == db &&
	    g->dbip == tmp && view == g->ged_gvp, "retain database and view");
    struct db_i *displaced = nullptr;
    CHECK(ged_db_exchange(g, old, &displaced) == BRLCAD_OK &&
	    displaced == tmp && g->dbip == db, "restore original database");
    if (displaced)
	db_close(displaced);
    return g;
}

static void
find_path(ged *g, std::vector<ged_db_index_id> &path,
	std::set<ged_db_index_id> &seen, std::vector<ged_db_index_id> &best)
{
    ged_db_index_record rec{};
    if (!ged_db_index_record_get(g, path.back(), &rec) || !rec.dp ||
	!seen.insert(rec.object_id).second)
	return;
    if (!rec.is_comb) {
	auto shared = [g](const std::vector<ged_db_index_id> &ids) {
	    for (auto id : ids)
		if (ged_db_index_object_use_count(g, id) > 1)
		    return true;
	    return false;
	};
	if ((rec.dp->d_flags & RT_DIR_SOLID) && path.size() > 1 &&
		(shared(path) != shared(best) ? shared(path) : path.size() > best.size()))
	    best = path;
	return;
    }
    size_t n = ged_db_index_child_count(g, path.back());
    for (size_t i = 0; i < n; ++i) {
	ged_db_index_child child{};
	if (ged_db_index_child_at(g, path.back(), i, &child)) {
	    path.push_back(child.record.id);
	    find_path(g, path, seen, best);
	    path.pop_back();
	}
    }
}

static void
check_model(const char *file)
{
    auto source = db_open(file, DB_OPEN_READONLY);
    if (!source || db_dirbuild(source) < 0) {
	CHECK(false, "open reference model");
	if (source)
	    db_close(source);
	return;
    }
    auto g = memory_copy(source);
    db_close(source);
    CHECK(g, "copy reference model into fileless DB5");
    if (!g)
	return;

    std::vector<ged_db_index_id> tops(ged_db_index_tops(g, 0, nullptr, 0));
    ged_db_index_tops(g, 0, tops.data(), tops.size());
    std::vector<ged_db_index_id> target;
    std::set<ged_db_index_id> seen;
    for (auto id : tops) {
	std::vector<ged_db_index_id> path{id};
	find_path(g, path, seen, target);
    }
    bu_vls name = BU_VLS_INIT_ZERO;
    ged_isolation *plan = nullptr;
    CHECK(target.size() > 1 &&
	ged_db_index_path_print(g, &name, target.data(), target.size(), 0, 0) &&
	ged_isolation_plan(g, bu_vls_cstr(&name), nullptr, &plan) == GED_ISOLATION_OK,
	"plan a real occurrence");
    if (plan) {
	const char *parent = ged_isolation_source(plan, 0);
	auto dp = db_lookup(g->dbip, parent, LOOKUP_QUIET);
	bu_external before = BU_EXTERNAL_INIT_ZERO;
	CHECK(dp && !db_get_external(&before, dp, g->dbip), "save original parent");
	db_stamp start{}, end{};
	db_stamp_get(g->dbip, &start);
	CHECK(ged_isolation_apply(g, plan) == GED_ISOLATION_OK, "apply model isolation");
	db_stamp_get(g->dbip, &end);
	CHECK(end.revision == start.revision + 1, "one revision for the entire path");
	const std::string mapped = ged_isolation_path(plan, 0);
	CHECK(mapped != bu_vls_cstr(&name) && ged_db_index_path_exists(g, mapped.c_str()),
		"resolve copied model path");
	bu_log("Isolated %s -> %s (%zu records)\n", bu_vls_cstr(&name), mapped.c_str(),
		ged_isolation_count(plan));
	for (int pass = 0; pass < 2; ++pass) {
	    CHECK(ged_isolation_undo(g, plan) == GED_ISOLATION_OK, "undo model isolation");
	    CHECK(ged_db_index_path_exists(g, bu_vls_cstr(&name)) &&
		!ged_db_index_path_exists(g, mapped.c_str()), "restore original occurrence");
	    CHECK(dp && db_lookup(g->dbip, parent, LOOKUP_QUIET) == dp &&
		dp->d_len == before.ext_nbytes &&
		!std::memcmp(dp->d_un.ptr, before.ext_buf, dp->d_len), "restore exact parent bytes");
	    if (!pass)
		CHECK(ged_isolation_apply(g, plan) == GED_ISOLATION_OK, "redo model isolation");
	}
	bu_free_external(&before);
	ged_isolation_free(plan);
    }
    bu_vls_free(&name);
    ged_close(g);
}

int
main(int argc, char **argv)
{
    bu_setprogname(argv[0]);
    std::set<std::string> names;
    size_t entries = ged_command_catalog([](const ged_command_info *entry, void *data) {
	auto seen = static_cast<std::set<std::string> *>(data);
	if (BU_STR_EQUAL(entry->route, "query")) {
	    CHECK(entry->flags & GED_CAP_DECLARED_READ_ONLY, "reviewed query lacks read declaration");
	    CHECK(!(entry->flags & GED_CAP_DB_WRITE), "query has conflicting effects");
	}
#ifdef BRLCAD_ENABLE_GED_REVISIONS
	if ((entry->flags & GED_CAP_UNREVIEWED) ||
		!!(entry->flags & GED_CAP_DB_WRITE) != !!(entry->flags & GED_CAP_DECLARED_WRITE)) {
	    bu_log("Review command capabilities for %s (%s)\n", entry->name, entry->reason);
	    ++failures;
	}
#endif
	CHECK(seen->insert(entry->name).second, "unique discovered name");
    }, &names);
    CHECK(entries == names.size(), "catalog enumeration");
    const char * const *installed = nullptr;
    size_t ncmd = ged_cmd_list(&installed);
    CHECK(ncmd > 0, "installed command list");
    for (size_t i = 0; i < ncmd; ++i) {
	if (!names.count(installed[i])) {
	    bu_log("Missing catalog entry for %s\n", installed[i]);
	    ++failures;
	}
	bu_free((void *)installed[i], "command");
    }
    bu_free((void *)installed, "command list");
    ged_command_info info;
    const char *unknown[] = {"_mged_make"};
    ged_command_describe(1, unknown, &info);
    CHECK(BU_STR_EQUAL(info.route, "unsupported"),
	    "no alias fallback");
    const char *make_args[] = {"make"};
    CHECK(ged_command_describe(1, make_args, &info) && (info.flags & GED_CAP_DECLARED_WRITE),
	    "plugin write declaration survives registration");
    const char *eval_draw[] = {"B", "-m", "3", "obj"};
    CHECK(ged_command_describe(4, eval_draw, &info) && BU_STR_EQUAL(info.route, "unsupported") &&
	    (info.flags & GED_CAP_DB_WRITE), "temporary evaluated BREP cannot use live view");
    const char *query[] = {"search", "/"};
    CHECK(ged_command_describe(2, query, &info) && BU_STR_EQUAL(info.route, "query") &&
	    !(info.flags & GED_CAP_DB_WRITE), "plain search is read only");
    if (argc > 1) {
	for (int i = 1; i < argc; ++i)
	    check_model(argv[i]);
	return failures ? 1 : 0;
    }

    char path[MAXPATHLEN] = {0};
    FILE *temp = bu_temp_file(path, MAXPATHLEN);
    if (!temp)
	return 1;
    std::fclose(temp);
    if (!create_fixture(path)) {
	bu_file_delete(path);
	return 1;
    }

    std::string journal = std::string(path) + ".revisions";
    db_i *view = nullptr;
    CHECK(db_revision_open(path, journal.c_str(), &view, nullptr) == DB_BATCH_OK, "open revision view");
    if (view) {
	auto ctx = ged_create();
	CHECK(ctx && ged_db_attach(ctx, view) == BRLCAD_OK, "attach revision view");
	if (ctx && ctx->dbip) {
#ifdef BRLCAD_ENABLE_GED_REVISIONS
	    check_isolation(ctx);
	    uint64_t head, latest;
	    CHECK(db_revision_info(view, &head, &latest) == DB_BATCH_OK &&
		    !head && latest == 1, "isolation undo and redo move the head");
	    CHECK(ged_revision_command("make") && !ged_revision_command("opendb"),
		    "revision command classification");
	    const struct ged_revision_rule *rules = nullptr;
	    size_t count = ged_revision_commands(&rules);
	    std::set<std::string> prefixes;
	    CHECK(count && rules, "revision catalog present");
	    for (size_t i = 0; i < count; ++i) {
		const char *args[] = {rules[i].name, rules[i].subcommand, nullptr};
		std::string key(args[0]);
		if (args[1])
		    key += std::string(" ") + args[1];
		CHECK(prefixes.insert(key).second, "unique routing prefix");
		CHECK(ged_command_describe(args[1] ? 2 : 1, args, &info) && (info.flags & GED_CAP_SCOPE) &&
			ged_revision_accepts(args[1] ? 2 : 1, args), "catalog agrees with dispatch");
	    }
	    const char *flip[] = {"bot", "flip", "mesh", nullptr};
	    const char *dump[] = {"bot", "dump", "mesh", nullptr};
	    const char *rename_file[] = {"mvall", "-n", "-f", "pairs", nullptr};
	    CHECK(!ged_revision_command("bot") && ged_revision_accepts(3, flip) &&
		    !ged_revision_accepts(3, dump) && !ged_revision_accepts(4, rename_file),
		    "mixed command and file option routing");
	    const char *nested[] = {"db", "make", "nested.s", "sph", nullptr};
	    const char *unsafe[] = {"db", "mvall", "-f", "pairs", nullptr};
	    const char *density[] = {"db", "mater", "-d", "export", "file", nullptr};
	    ged_command_info transfer;
	    CHECK(ged_command_describe(4, unsafe, &transfer) &&
		    (transfer.flags & GED_CAP_STAGED_FILE) && (transfer.flags & GED_CAP_FILE_INPUT) &&
		    !(transfer.flags & GED_CAP_SCOPE) &&
		    ged_command_describe(5, density, &transfer) &&
		    (transfer.flags & GED_CAP_STAGED_FILE) && (transfer.flags & GED_CAP_FILE_OUTPUT) &&
		    !(transfer.flags & (GED_CAP_DB_WRITE | GED_CAP_SCOPE)),
		    "forwarded transfers require private files");
	    db_batch *prepared = nullptr;
	    CHECK(!ged_revision_accepts(4, unsafe) && !ged_revision_accepts(5, density),
		    "forwarders respect operation-specific file restrictions");
	    CHECK(ged_revision_prepare(ctx, 4, nested, &prepared) == BRLCAD_OK && prepared &&
		    !db_lookup(view, "nested.s", LOOKUP_QUIET), "forwarded creation is private");
	    db_batch_free(prepared);
	    const char *make[] = {"make", "pending.s", "sph", nullptr};
	    db_batch *pending = nullptr;
	    CHECK(ged_revision_prepare(ctx, 3, make, &pending) == BRLCAD_OK && pending,
		    "stage without changing source");
	    CHECK(!db_lookup(view, "pending.s", LOOKUP_QUIET) &&
		    db_receipt_count(db_revision_preview(pending)) == 1, "preview new object");
	    db_batch_free(pending);
	    pending = nullptr;
	    const char *kill[] = {"kill", "-f", "leaf.s", "_GLOBAL", nullptr};
	    CHECK(ged_revision_prepare(ctx, 4, kill, &pending) == BRLCAD_ERROR && !pending &&
		    db_lookup(view, "leaf.s", LOOKUP_QUIET), "discard all writes on invalid global deletion");
	    CHECK(ged_revision_prepare(ctx, 3, make, &pending) == BRLCAD_OK && pending, "retry");
	    db_batch *stale = nullptr;
	    auto writer_id = db_revision_writer_id(view);
	    CHECK(writer_id && ged_revision_prepare(ctx, 3, make, &stale) == BRLCAD_ERROR &&
		    !stale && db_revision_writer_id(view) == writer_id,
		    "prepared command excludes a second writer");
	    db_receipt *receipt = nullptr;
	    CHECK(db_batch_commit(pending, &receipt, nullptr) == DB_BATCH_OK &&
		    db_lookup(view, "pending.s", LOOKUP_QUIET), "commit prepared command");
	    db_receipt_free(receipt);
	    db_batch_free(pending);
	    CHECK(!db_revision_writer_id(view), "release writer after publication");
	    pending = nullptr;
	    ged_revision_scope *scope = nullptr;
	    const char *measure_bb[] = {"bb", "-qdm", "pending.s", nullptr};
	    const char *create_bb[] = {"bb", "-qcbox.s", "pending.s", nullptr};
	    CHECK(ged_command_describe(3, measure_bb, &info) &&
		    BU_STR_EQUAL(info.route, "query") && !(info.flags & GED_CAP_DB_WRITE),
		    "bounding box query on a read-only view");
	    CHECK(ged_revision_scope_open(ctx, &scope) == BRLCAD_OK &&
		    ged_revision_scope_exec(scope, 3, measure_bb) == BRLCAD_OK &&
		    ged_revision_scope_exec(scope, 3, create_bb) == BRLCAD_OK &&
		    ged_revision_scope_exec(scope, 3, create_bb) == BRLCAD_ERROR &&
		    ged_revision_scope_prepare(scope, &pending) == BRLCAD_ERROR && !pending,
		    "duplicate box rolls back the creation");
	    ged_revision_scope_free(scope);
	    CHECK(!db_lookup(view, "box.s", LOOKUP_QUIET), "failed box creation remains private");
	    const char *set[] = {"attr", "set", "pending.s", "trail", "first", nullptr};
	    const char *append[] = {"attr", "append", "pending.s", "trail", "-second", nullptr};
	    const char *get[] = {"attr", "get", "pending.s", "trail", nullptr};
	    CHECK(ged_revision_scope_open(ctx, &scope) == BRLCAD_OK, "open shared command view");
	    CHECK(ged_revision_scope_exec(scope, 5, set) == BRLCAD_OK &&
		    ged_revision_scope_exec(scope, 5, append) == BRLCAD_OK &&
		    ged_revision_scope_exec(scope, 4, get) == BRLCAD_OK &&
		    strstr(bu_vls_cstr(ctx->ged_result_str), "first-second"), "read own writes");
	    CHECK(ged_revision_scope_prepare(scope, &pending) == BRLCAD_OK && pending &&
		    db_receipt_count(db_revision_preview(pending)) == 1, "coalesce writes");
	    ged_revision_scope_free(scope);
	    db_batch_free(pending);
	    pending = nullptr;
	    const char *actions[] = {"search", ".", "-name", "pending.s",
		"-exec", "attr", "set", "{}", "trail", "first", ";",
		"-exec", "attr", "append", "{}", "trail", "-second", ";", nullptr};
	    CHECK(ged_revision_scope_open(ctx, &scope) == BRLCAD_OK, "open search scope");
	    CHECK(ged_revision_scope_exec(scope, 18, actions) == BRLCAD_OK &&
		    ged_revision_scope_exec(scope, 4, get) == BRLCAD_OK &&
		    strstr(bu_vls_cstr(ctx->ged_result_str), "first-second"), "search actions share writes");
	    const char *nested_search[] = {"search", ".", "-name", "pending.s",
		"-exec", "search", ".", "-name", "{}",
		"-exec", "attr", "append", "{}", "trail", "-third", ";", ";", nullptr};
	    CHECK(ged_revision_scope_exec(scope, 17, nested_search) == BRLCAD_OK &&
		    ged_revision_scope_exec(scope, 4, get) == BRLCAD_OK &&
		    strstr(bu_vls_cstr(ctx->ged_result_str), "first-second-third"),
		    "nested search sees prior writes");
	    CHECK(ged_revision_scope_savepoint(scope) == BRLCAD_OK, "save before nested failure");
	    nested_search[10] = "kill";
	    CHECK(!ged_revision_accepts(17, nested_search), "nested topology changes must be refused");
	    nested_search[10] = "attr";
	    nested_search[12] = "missing-target.s";
	    CHECK(ged_revision_scope_exec(scope, 17, nested_search) == BRLCAD_ERROR &&
		    ged_revision_scope_rollback(scope) == BRLCAD_OK &&
		    ged_revision_scope_exec(scope, 4, get) == BRLCAD_OK &&
		    strstr(bu_vls_cstr(ctx->ged_result_str), "first-second-third"),
		    "nested failure rolls back to savepoint");
	    actions[14] = "missing-target.s";
	    CHECK(ged_revision_scope_exec(scope, 18, actions) == BRLCAD_ERROR &&
		    ged_revision_scope_prepare(scope, &pending) == BRLCAD_ERROR && !pending,
		    "a failed action aborts the entire scope");
	    ged_revision_scope_free(scope);
	    CHECK(ged_revision_scope_open(ctx, &scope) == BRLCAD_OK, "open savepoint scope");
	    const char *write_db[] = {"dump", nullptr};
	    std::string private_db = journal + ".export";
	    CHECK(ged_revision_scope_savepoint(scope) == BRLCAD_OK &&
		    ged_revision_scope_file(scope, private_db.c_str(), 1, write_db) == BRLCAD_OK &&
		    ged_revision_scope_file(scope, private_db.c_str(), 1, write_db) == BRLCAD_ERROR &&
		    ged_revision_scope_prepare(scope, &pending) == BRLCAD_ERROR && !pending &&
		    ged_revision_scope_rollback(scope) == BRLCAD_OK,
		    "output collision poisons file group until rollback");
	    bu_file_delete(private_db.c_str());
	    writer_id = db_revision_writer_id(view);
	    ged_revision_scope *other_scope = nullptr;
	    CHECK(writer_id && ged_revision_scope_open(ctx, &other_scope) == BRLCAD_ERROR &&
		    !other_scope, "reject independent scope on the same owner thread");
	    const char *rename[] = {"mv", "pending.s", "changed.s", nullptr};
	    const char *read[] = {"get_type", "pending.s", nullptr};
	    CHECK(ged_revision_scope_rollback(scope) == BRLCAD_ERROR &&
		    ged_revision_scope_exec(scope, 5, set) == BRLCAD_OK &&
		    ged_revision_scope_savepoint(scope) == BRLCAD_OK &&
		    ged_revision_scope_exec(scope, 5, append) == BRLCAD_OK &&
		    ged_revision_scope_savepoint(scope) == BRLCAD_OK &&
		    db_revision_writer_id(view) == writer_id &&
		    ged_revision_scope_exec(scope, 3, rename) == BRLCAD_OK &&
		    ged_revision_scope_exec(scope, 4, get) == BRLCAD_ERROR &&
		    ged_revision_scope_release(scope) == BRLCAD_ERROR &&
		    ged_revision_scope_prepare(scope, &pending) == BRLCAD_ERROR && !pending,
		    "failed inner edit cannot release or publish");
	    CHECK(ged_revision_scope_rollback(scope) == BRLCAD_OK &&
		    ged_revision_scope_exec(scope, 4, get) == BRLCAD_OK &&
		    strstr(bu_vls_cstr(ctx->ged_result_str), "first-second") &&
		    ged_revision_scope_prepare(scope, &pending) == BRLCAD_ERROR &&
		    ged_revision_scope_rollback(scope) == BRLCAD_OK &&
		    ged_revision_scope_exec(scope, 4, get) == BRLCAD_OK &&
		    BU_STR_EQUAL(bu_vls_cstr(ctx->ged_result_str), "first"),
		    "rollback restores directory and detached records independently");
	    CHECK(ged_revision_scope_savepoint(scope) == BRLCAD_OK &&
		    ged_revision_scope_exec(scope, 5, append) == BRLCAD_OK &&
		    ged_revision_scope_release(scope) == BRLCAD_OK &&
		    ged_revision_scope_exec(scope, 2, read) == BRLCAD_OK &&
		    ged_revision_scope_prepare(scope, &pending) == BRLCAD_OK && pending &&
		    db_receipt_count(db_revision_preview(pending)) == 1 &&
		    ged_revision_scope_savepoint(scope) == BRLCAD_ERROR, "release and prepare once");
	    ged_revision_scope_free(scope);
	    CHECK(db_revision_writer_id(view) == writer_id, "prepared batch inherits scope owner");
	    db_batch_free(pending);
	    CHECK(!db_revision_writer_id(view), "discard releases writer");
	    pending = nullptr;
	    const char *bad_face[] = {"nmg", "cmface", "pending.s",
		"0", "0", "0", "1", "0", "0", "1", "1", "0", nullptr};
	    CHECK(ged_revision_scope_open(ctx, &scope) == BRLCAD_OK &&
		    ged_revision_scope_exec(scope, 5, set) == BRLCAD_OK &&
		    ged_revision_scope_exec(scope, 12, bad_face) == BRLCAD_ERROR &&
		    ged_revision_scope_prepare(scope, &pending) == BRLCAD_ERROR && !pending,
		    "NMG child errors invalidate preceding edits");
	    ged_revision_scope_free(scope);
	    const char *material[] = {"material", "set", "pending.s", "name", "steel", nullptr};
	    const char *import_cmd[] = {"material", "import", "external", nullptr};
	    CHECK(!ged_revision_accepts(3, import_cmd) &&
		    ged_revision_prepare(ctx, 5, material, &pending) == BRLCAD_ERROR && !pending,
		    "material edits require material targets and exclude file import");
	    const char *dry[] = {"killall", "-n", "leaf.s", nullptr};
	    CHECK(ged_revision_prepare(ctx, 3, dry, &pending) == BRLCAD_OK && !pending &&
		    BU_STR_EQUAL(dry[0], "killall"), "nested dry run preserves caller and creates no batch");
	    const char *copy_path[] = {"copyeval", "inner.g/leaf.s", "evaluated.s", nullptr};
	    CHECK(ged_revision_prepare(ctx, 3, copy_path, &pending) == BRLCAD_OK && pending &&
		    BU_STR_EQUAL(copy_path[1], "inner.g/leaf.s"), "path tokenization stays private");
	    db_batch_free(pending);
	    pending = nullptr;
	    const char *translate[] = {"otranslate", "pending.s", "10", "0", "0", nullptr};
	    CHECK(ged_revision_prepare(ctx, 5, translate, &pending) == BRLCAD_OK && pending,
		    "stage a transform on the new solid");
	    if (pending) {
		CHECK(db_receipt_count(db_revision_preview(pending)) == 1,
			"transform replaces one record");
		db_batch_free(pending);
	    }
	    pending = nullptr;
	    CHECK(ged_revision_prepare(ctx, 3, dump, &pending) == BRLCAD_ERROR && !pending,
		    "file output not dispatched");
	    CHECK(ged_revision_prepare(ctx, 4, rename_file, &pending) == BRLCAD_ERROR && !pending,
		    "file rename not dispatched");
	    CHECK(db_revision_info(view, &head, &latest) == DB_BATCH_OK && head == latest && latest == 2,
		    "discard and refusal preserve history");
#else
	    CHECK(!ged_revision_commands(nullptr), "no rules in ordinary builds");
	    CHECK(!ged_revision_command("make"), "ordinary build keeps command transactions disabled");
	    ged_isolation *plan = nullptr;
	    CHECK(ged_isolation_plan(ctx, "outer.g/inner.g/leaf.s", nullptr, &plan) == GED_ISOLATION_INVALID &&
		    !plan, "revision views stay read-only in ordinary GED builds");
#endif
	} else {
	    db_close(view);
	}
	if (ctx)
	    ged_close(ctx);
    }
    bu_file_delete(journal.c_str());

    struct ged *gedp = ged_open("db", path, 1);
    CHECK(gedp != NULL, "fixture opens in a GED context");
    if (gedp) {
	auto attempt = [](int, const char **, void *context, void *data) -> int {
	    auto db = static_cast<struct ged *>(context)->dbip;
	    auto dp = db_lookup(db, "leaf.s", LOOKUP_QUIET);
	    *static_cast<bool *>(data) = db_read_scope_active(db) && dp &&
		db_rename(db, dp, "bad.s") < 0;
	    return BRLCAD_OK;
	};
	bool blocked = false;
	const char *get[] = {"get", "leaf.s", nullptr};
	CHECK(ged_clbk_set(gedp, "get", BU_CLBK_PRE, attempt, &blocked) == BRLCAD_OK,
		"install read-only callback");
	CHECK(ged_exec(gedp, 2, get) == BRLCAD_ERROR && blocked &&
		!db_read_scope_active(gedp->dbip), "ignored callback write fails the command");
	CHECK(ged_clbk_set(gedp, "get", BU_CLBK_PRE, nullptr, nullptr) == GED_OVERRIDE,
		"remove read-only callback");
	CHECK(ged_exec(gedp, 2, get) == BRLCAD_OK, "ordinary reader works after denial");
	/* Default plugins receive the same guard as explicit readers. */
	blocked = false;
	const char *camera[] = {"ae", nullptr};
	CHECK(ged_clbk_set(gedp, "ae", BU_CLBK_PRE, attempt, &blocked) == BRLCAD_OK,
		"install default plugin callback");
	CHECK(ged_exec(gedp, 1, camera) == BRLCAD_ERROR && blocked &&
		!db_read_scope_active(gedp->dbip), "default plugin cannot rename a record");
	CHECK(ged_clbk_set(gedp, "ae", BU_CLBK_PRE, nullptr, nullptr) == GED_OVERRIDE,
		"remove default plugin callback");
	db_read_scope *parent = nullptr;
	CHECK(db_read_scope_begin(gedp->dbip, &parent) == DB_BATCH_OK, "open parent read scope");
	if (parent) {
	    const char *plain[] = {"search", ".", "-name", "leaf.s", nullptr};
	    const char *action[] = {"search", ".", "-exec", "attr", "set", "{}", "test", "1", ";", nullptr};
	    CHECK(ged_exec(gedp, 4, plain) == BRLCAD_OK, "read parent allows plain search");
	    CHECK(ged_exec(gedp, 9, action) == BRLCAD_ERROR, "read parent blocks search actions");
	    CHECK(db_read_scope_end(parent) != DB_BATCH_OK, "parent observes search denial");
	}
	CHECK(ged_db_index_available(gedp) == 1,
	    "public database index is available");
	CHECK(ged_db_index_refresh(gedp) > 0,
	    "database index refresh reports a revision");
	std::vector<ged_db_index_id> tops(
	    ged_db_index_tops(gedp, 0, NULL, 0));
	CHECK(ged_db_index_tops(gedp, 0, tops.data(), tops.size()) == 1 &&
	    tops[0] == name_id("outer.g"),
	    "outer combination is the sole hierarchy top");
	check_children(gedp);
	{
	    const char *members[] = {"new.g", "new.g"};
	    const char *child[] = {"outer.g"};
	    ged_comb_members draft[] = {{"inner.g", members, 2}, {"new.g", child, 1}};
	    CHECK(ged_comb_members_check(gedp, draft, 2, nullptr) == BRLCAD_ERROR,
		    "cycle crosses a retained parent and two proposed definitions");
	    child[0] = "leaf.s";
	    CHECK(ged_comb_members_check(gedp, draft, 2, nullptr) == BRLCAD_OK,
		    "allow repeated references to a new child");
	    child[0] = "absent.s";
	    CHECK(ged_comb_members_check(gedp, draft, 2, nullptr) == BRLCAD_ERROR,
		    "reject a missing child");
	    ged_region_defaults saved{}, values{123, 7, 80, 5}, actual{};
	    CHECK(ged_region_defaults_get(gedp, &saved) == BRLCAD_OK &&
		    ged_region_defaults_set(gedp, &values) == BRLCAD_OK, "set region defaults");
	    values.los = 101;
	    CHECK(ged_region_defaults_set(gedp, &values) == BRLCAD_ERROR &&
		    ged_region_defaults_get(gedp, &actual) == BRLCAD_OK &&
		    !actual.ident && actual.air == 7 && actual.los == 80 && actual.material == 5,
		    "air clears ident and invalid defaults change nothing");
	    CHECK(ged_region_defaults_set(gedp, &saved) == BRLCAD_OK, "restore defaults");
	}
	check_paths(gedp);
	auto copy = memory_copy(gedp->dbip);
	CHECK(copy, "copy indexed fixture");
	if (copy) {
	    check_isolation(copy);
	    check_shared_chain(copy, RT_WDB_TYPE_DB_INMEM);
	    ged_close(copy);
	}
	check_isolation(gedp);
	check_selection(gedp);
	check_updates(gedp);
	check_failed_refresh(gedp, GED_EVENT_COMB_TREE_CHANGED);
	check_failed_refresh(gedp, GED_EVENT_BATCH_REBUILD);
	check_inmem_writes(gedp);
	check_primitive_reference_tops(gedp);
	CHECK(ged_selection_select_path(gedp, NULL, "leaf.s", 1) &&
	    ged_selection_select_path(gedp, "retained", "leaf.s", 1),
	    "default and named selections exist before switching databases");
	check_index_lifecycle(gedp, path);
	CHECK(!ged_selection_count(gedp, NULL) &&
	    !ged_selection_count(gedp, "retained"),
	    "selections are discarded even when the next database has the same paths");
	check_incremental_refresh(gedp);
	check_shared_chain(gedp, RT_WDB_TYPE_DB_DISK);
	ged_close(gedp);
    }

    bu_file_delete(path);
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
