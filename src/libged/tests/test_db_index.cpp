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
#include "ged/db_index.h"
#include "ged/event.h"
#include "ged/selection.h"
#include "wdb.h"
#include "../ged_db_index_tree_private.h"
#include "../ged_private.h"
#include "rt/db_discovery.h"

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
check_failed_refresh(struct ged *gedp)
{
    const auto revision = ged_db_index_refresh(gedp);
    auto *parent = db_lookup(gedp->dbip, "inner.g", LOOKUP_QUIET);
    if (!parent) {
	CHECK(false, "failure fixture has a live combination");
	return;
    }
    struct ged_db_index_record published;
    CHECK(ged_db_index_record_get(gedp, name_id("inner.g"), &published),
	"borrow a record before failed publication");
    const std::string original_name = published.name;
    const auto address = parent->d_addr;
    /* A phony on-disk address makes the standard importer return failure
     * without reading invalid memory or changing the fixture's bytes. */
    parent->d_addr = RT_DIR_PHONY_ADDR;
    CHECK(ged_db_index_note_object_name_change(gedp, "inner.g", GED_DB_INDEX_OBJECT_CHANGED) &&
	ged_db_index_note_object_name_change(gedp, "outer.g", GED_DB_INDEX_OBJECT_CHANGED),
	"queue a batch containing both readable and unreadable combinations");
    CHECK(ged_db_index_refresh(gedp) == 0 && ged_db_index_refresh_flags(gedp) == 0,
	"failed incremental refresh reports failure without acknowledging pending work");
    CHECK(published.name && original_name == published.name,
	"failed refresh leaves previously published record storage intact");
    parent->d_addr = address;
    CHECK(ged_db_index_refresh_flags(gedp) & GED_DB_INDEX_REFRESH_DB_CHANGE,
	"repair retries the pending batch without another change notification");
    CHECK(ged_db_index_refresh(gedp) == revision + 1,
	"only successful incremental publication advances the revision");
    check_children(gedp);
    check_paths(gedp);

    CHECK(ged_db_index_record_get(gedp, name_id("inner.g"), &published),
	"borrow a record before failed full rebuild");
    parent->d_addr = RT_DIR_PHONY_ADDR;
    struct ged_event event;
    ged_event_init(&event);
    event.kind = GED_EVENT_BATCH_REBUILD;
    (void)ged_event_publish(gedp, &event, 1, nullptr);
    CHECK(ged_db_index_refresh(gedp) == 0 && published.name && original_name == published.name,
	"failed full rebuild keeps the previous snapshot");
    parent->d_addr = address;
    CHECK((ged_db_index_refresh_flags(gedp) & GED_DB_INDEX_REFRESH_DB_CHANGE) &&
	ged_db_index_refresh(gedp) == revision + 2,
	"failed full rebuild remains pending and publishes once after repair");
    check_children(gedp);
    check_paths(gedp);
}

static union tree *
leaf_node(const char *name)
{
    union tree *node;
    BU_ALLOC(node, union tree);
    RT_TREE_INIT(node);
    node->tr_l.tl_op = OP_DB_LEAF;
    node->tr_l.tl_name = bu_strdup(name);
    return node;
}

static union tree *
operation_node(int operation, union tree *left, union tree *right = nullptr)
{
    union tree *node;
    BU_ALLOC(node, union tree);
    RT_TREE_INIT(node);
    node->tr_b.tb_op = operation;
    node->tr_b.tb_left = left;
    node->tr_b.tb_right = right;
    return node;
}

static void
check_boolean_labels(struct ged *gedp)
{
    const int expected[] = {DB_OP_UNION, DB_OP_SUBTRACT, DB_OP_UNION};
    CHECK(ged_db_index_child_count(gedp, name_id("polarity.g")) == 3,
	"index exposes all nested Boolean leaves");
    for (size_t row = 0; row < 3; ++row) {
	struct ged_db_index_child child = {};
	CHECK(ged_db_index_child_at(gedp, name_id("polarity.g"), row, &child) &&
	    child.bool_op == expected[row],
	    "drawing polarity handles nested complement parity");
    }
}

static void
check_boolean_contract(struct ged *gedp)
{
    struct rt_wdb *writer = wdb_dbopen(gedp->dbip, RT_WDB_TYPE_DB_DISK);
    struct rt_comb_internal *comb;
    BU_ALLOC(comb, struct rt_comb_internal);
    RT_COMB_INTERNAL_INIT(comb);
    comb->tree = operation_node(OP_SUBTRACT, leaf_node("leaf.s"),
	operation_node(OP_SUBTRACT, leaf_node("leaf.s"), leaf_node("leaf.s")));
    CHECK(wdb_export(writer, "polarity.g", comb, ID_COMBINATION, 1.0) == 0,
	"nested subtraction fixture writes its original Boolean grouping");
    check_boolean_labels(gedp);
    struct rt_db_internal intern = RT_DB_INTERNAL_INIT_ZERO;
    struct directory *dp = db_lookup(gedp->dbip, "polarity.g", LOOKUP_QUIET);
    CHECK(rt_db_get_internal(&intern, dp, gedp->dbip, nullptr) >= 0,
	"librt can still read the original Boolean expression");
    const auto *tree = static_cast<const struct rt_comb_internal *>(intern.idb_ptr)->tree;
    CHECK(tree->tr_op == OP_SUBTRACT && tree->tr_b.tb_left->tr_op == OP_DB_LEAF &&
	tree->tr_b.tb_right->tr_op == OP_SUBTRACT,
	"index queries preserve the complete right-nested Boolean expression");
    rt_db_free_internal(&intern);

    union tree *complement = operation_node(OP_NOT, leaf_node("leaf.s"));
    std::vector<ged_db_index_tree_leaf> leaves;
    ged_db_index_collect_leaves(complement, OP_UNION, false, leaves);
    CHECK(leaves.size() == 1 && leaves[0].bool_op == OP_SUBTRACT &&
	complement->tr_op == OP_NOT,
	"GED classifies unary complement without rewriting librt's tree");
    db_free_tree(complement);

    BU_ALLOC(comb, struct rt_comb_internal);
    RT_COMB_INTERNAL_INIT(comb);
    comb->tree = operation_node(OP_XOR, leaf_node("leaf.s"), leaf_node("leaf.s"));
    CHECK(wdb_export(writer, "exclusive.g", comb, ID_COMBINATION, 1.0) == 0,
	"exclusive-or fixture writes successfully");
    CHECK(ged_db_index_child_count(gedp, name_id("exclusive.g")) == 2,
	"index can describe exclusive-or leaves without evaluating their expression");
    dp = db_lookup(gedp->dbip, "exclusive.g", LOOKUP_QUIET);
    CHECK(rt_db_get_internal(&intern, dp, gedp->dbip, nullptr) >= 0,
	"exclusive-or expression remains readable");
    tree = static_cast<const struct rt_comb_internal *>(intern.idb_ptr)->tree;
    CHECK(tree->tr_op == OP_XOR, "index traversal preserves librt exclusive-or evaluation");
    rt_db_free_internal(&intern);
}

static void
check_name_lifetimes(struct ged *gedp)
{
    struct directory *parent = db_lookup(gedp->dbip, "inner.g", LOOKUP_QUIET);
    struct rt_db_internal original = RT_DB_INTERNAL_INIT_ZERO;
    CHECK(rt_db_get_internal(&original, parent, gedp->dbip, nullptr) >= 0,
	"save the original occurrence fixture");
    struct rt_wdb *writer = wdb_dbopen(gedp->dbip, RT_WDB_TYPE_DB_DISK);
    struct wmember members;
    BU_LIST_INIT(&members.l);
    CHECK(mk_addmember("leaf.s", &members.l, nullptr, WMOP_UNION) &&
	mk_comb(writer, "inner.g", &members.l, 0, nullptr, nullptr, nullptr,
	    0, 0, 0, 0, 0, 0, 0) == 0,
	"replace a parent with a single child occurrence");
    CHECK(ged_db_index_child_count(gedp, name_id("inner.g")) == 1,
	"changed parent replaces only its outgoing indexed uses");
    struct ged_db_index_record duplicate = {};
    CHECK((!ged_db_index_record_get(gedp, name_id("leaf.s@1"), &duplicate) || !duplicate.dp),
	"a retired numbered selector retains no live directory pointer");
    const char *kill[] = {"kill", "leaf.s"};
    CHECK(ged_exec(gedp, 2, kill) == BRLCAD_OK,
	"remove the formerly duplicated primitive");
    CHECK((!ged_db_index_record_get(gedp, name_id("leaf.s@1"), &duplicate) || !duplicate.dp),
	"retired instance records cannot retain a freed directory pointer");
    point_t center = {17.0, 0.0, 0.0};
    CHECK(mk_sph(writer, "leaf.s", center, 2.0) == 0,
	"recreate a symbolic object name with new geometry");
    struct ged_db_index_record leaf = {};
    CHECK(ged_db_index_record_get(gedp, name_id("leaf.s"), &leaf) && leaf.dp &&
	leaf.dp == db_lookup(gedp->dbip, "leaf.s", LOOKUP_QUIET),
	"name lookup resolves the current object incarnation");
    CHECK((!ged_db_index_record_get(gedp, name_id("leaf.s@1"), &duplicate) || !duplicate.dp),
	"recreating an object does not recreate an absent parent occurrence");
    CHECK(rt_db_put_internal(parent, gedp->dbip, &original) == 0,
	"restore the duplicate parent occurrences");
    CHECK(ged_db_index_record_get(gedp, name_id("leaf.s@1"), &duplicate) &&
	duplicate.dp == leaf.dp,
	"reinstated occurrence resolves to the current primitive incarnation");
    check_children(gedp);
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

static void
check_discovery_failure(const char *path)
{
    struct rt_db_hierarchy *hierarchy = nullptr;
    struct db_i *dbip = _ged_open_dbip_discover(path, 1, &hierarchy);
    if (!dbip || !hierarchy) {
	CHECK(false, "discover the hierarchy for atomic adoption");
	if (dbip)
	    db_close(dbip);
	rt_db_hierarchy_destroy(hierarchy);
	return;
    }
    struct bu_vls address = BU_VLS_INIT_ZERO;
    bu_vls_sprintf(&address, "%p", static_cast<void *>(dbip));
    struct ged *session = ged_open("disk", bu_vls_cstr(&address), 1);
    bu_vls_free(&address);
    if (!session) {
	CHECK(false, "open the discovered database without replacing its directory");
	rt_db_hierarchy_destroy(hierarchy);
	db_close(dbip);
	return;
    }
    const auto revision = ged_db_index_refresh(session);
    auto *parent = db_lookup(dbip, "inner.g", LOOKUP_QUIET);
    const auto readable_address = parent->d_addr;
    parent->d_addr = RT_DIR_PHONY_ADDR;
    CHECK(!ged_db_index_adopt_discovery(session, hierarchy) &&
	!ged_db_index_refresh(session),
	"failed explicit CSG import leaves hierarchy adoption pending");
    parent->d_addr = readable_address;
    CHECK(ged_db_index_refresh(session) == revision + 1,
	"ordinary refresh recovers failed adoption without another notification");
    check_children(session);
    check_paths(session);
    CHECK(ged_db_index_adopt_discovery(session, hierarchy) &&
	ged_db_index_refresh(session) == revision + 2,
	"a complete discovery snapshot publishes in one revision");
    check_children(session);
    rt_db_hierarchy_destroy(hierarchy);
    ged_close(session);
}

int
main(int argc, char **argv)
{
    bu_setprogname(argv[0]);
    if (argc != 1)
	return 1;

    char path[MAXPATHLEN] = {0};
    FILE *temp = bu_temp_file(path, MAXPATHLEN);
    if (!temp)
	return 1;
    std::fclose(temp);
    if (!create_fixture(path)) {
	bu_file_delete(path);
	return 1;
    }

    check_discovery_failure(path);
    struct ged *gedp = ged_open("db", path, 1);
    CHECK(gedp != NULL, "fixture opens in a GED context");
    if (gedp) {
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
	check_paths(gedp);
	check_selection(gedp);
	check_updates(gedp);
	check_failed_refresh(gedp);
	check_inmem_writes(gedp);
	check_primitive_reference_tops(gedp);
	check_name_lifetimes(gedp);
	check_boolean_contract(gedp);
	CHECK(ged_selection_select_path(gedp, NULL, "leaf.s", 1) &&
	    ged_selection_select_path(gedp, "retained", "leaf.s", 1),
	    "default and named selections exist before switching databases");
	check_index_lifecycle(gedp, path);
	check_boolean_labels(gedp);
	CHECK(!ged_selection_count(gedp, NULL) &&
	    !ged_selection_count(gedp, "retained"),
	    "selections are discarded even when the next database has the same paths");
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
