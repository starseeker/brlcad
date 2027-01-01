/*                       I S O L A T E . C P P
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
/** @file libged/isolate.cpp */

#include "common.h"

#include <algorithm>
#include <map>
#include <cstring>
#include <memory>
#include <string>
#include <unordered_set>
#include <vector>

#include "raytrace.h"
#include "rt/db_batch.h"
#ifdef BRLCAD_ENABLE_GED_REVISIONS
#  include "rt/db_revision.h"
#endif
#include "ged/db_index.h"
#include "ged/isolate.h"

namespace {
struct External {
    bu_external data = BU_EXTERNAL_INIT_ZERO;
    External() = default;
    External(const External &) = delete;
    External &operator=(const External &) = delete;
    ~External() { bu_free_external(&data); }
};

struct Record {
    std::string source, dest;
    int flags = 0, minor = 0;
    External before, after;
};

struct Tracked {
    ged_db_index_id root;
    std::vector<size_t> rows;
    std::string path;
};

bool
trace_path(ged *g, const char *path, Tracked &trace, std::vector<ged_db_index_id> &ids)
{
    if (!path || !*path)
	return false;
    size_t count = ged_db_index_path_resolve(g, path, nullptr, 0);
    if (!count || count > GED_ISOLATION_MAX_DEPTH)
	return false;
    ids.resize(count);
    if (ged_db_index_path_resolve(g, path, ids.data(), count) != count)
	return false;
    trace.root = ids.front();
    trace.path = path;
    for (size_t i = 1; i < count; ++i) {
	size_t n = ged_db_index_child_count(g, ids[i-1]);
	size_t row = 0;
	for (; row < n; ++row) {
	    ged_db_index_child child{};
	    if (!ged_db_index_child_at(g, ids[i-1], row, &child))
		return false;
	    if (child.record.id == ids[i])
		break;
	}
	if (row == n)
	    return false;
	trace.rows.push_back(row);
    }
    return true;
}

/* Match the index's left-to-right order without flattening a CSG tree.
 * Counting leaves rather than names distinguishes repeated operands. */
union tree *
operand_at(union tree *root, size_t row)
{
    std::vector<union tree *> stack{root};
    while (!stack.empty()) {
	union tree *node = stack.back();
	stack.pop_back();
	if (!node)
	    return nullptr;
	switch (node->tr_op) {
	    case OP_DB_LEAF:
		if (!row)
		    return node;
		--row;
		break;
	    case OP_UNION:
	    case OP_INTERSECT:
	    case OP_SUBTRACT:
	    case OP_XOR:
		stack.push_back(node->tr_b.tb_right);
		stack.push_back(node->tr_b.tb_left);
		break;
	    case OP_NOT:
	    case OP_GUARD:
	    case OP_XNOP:
		stack.push_back(node->tr_b.tb_left);
		break;
	    default:
		return nullptr;
	}
    }
    return nullptr;
}

bool
serialize(db_i *db, Record &record, const rt_db_internal *body)
{
    db5_raw_internal old{}, edited{};
    if (!db5_get_raw_internal_ptr(&old, record.before.data.ext_buf))
	return false;
    External converted;
    if (body) {
	if (!body->idb_ptr || body->idb_type != record.minor ||
	    body->idb_meth != &OBJ[record.minor] ||
	    rt_db_cvt_to_ext5(&converted.data, record.dest.c_str(), body, 1.0, db, old.major_type) < 0 ||
	    !db5_get_raw_internal_ptr(&edited, converted.data.ext_buf))
	    return false;
    }
    const auto &geometry = body ? edited : old;
    db5_export_object3(&record.after.data, old.h_dli, record.dest.c_str(),
	old.h_name_hidden, old.a_present ? &old.attributes : nullptr,
	&geometry.body, old.major_type, old.minor_type, old.a_zzz, geometry.b_zzz);
    return record.after.data.ext_nbytes != 0;
}
}

struct ged_isolation {
    ged *owner;
    db_i *db;
    unsigned long long revision;
    db_stamp stamp{};
    std::unique_ptr<db_receipt, decltype(&db_receipt_free)> receipt{nullptr, db_receipt_free};
#ifdef BRLCAD_ENABLE_GED_REVISIONS
    uint64_t before = 0, after = 0;
#endif
    bool applied = false;
    bool multiple = false;
    std::vector<std::unique_ptr<Record>> records;
    std::vector<Tracked> tracked;
};

static bool
editable(const db_i *db)
{
#ifdef BRLCAD_ENABLE_GED_REVISIONS
    if (db_revision_active(db))
	return true;
#endif
    return !db->dbi_read_only;
}

static bool
isolation_current(ged *g, const ged_isolation *plan)
{
    return g && plan && plan->revision && plan->owner == g && plan->db == g->dbip &&
	editable(g->dbip) && ged_db_index_refresh(g) == plan->revision;
}

namespace {
using Id = ged_db_index_id;
using Branches = std::map<size_t, size_t>;

struct Prefix {
    Id object = 0;
    directory *dp = nullptr;
    std::map<size_t, Prefix> children;
};

/* Count only up to one more than the selection. An unselected path,
 * even through a singly referenced child, needs the original definition. */
struct Planner {
    ged *g;
    ged_isolation &plan;
    size_t limit;
    Id leaf = 0;
    std::map<Id, size_t> selected, counts;
    std::map<Id, std::map<Branches, size_t>> variants;
    std::unordered_set<std::string> reserved;
    std::vector<std::unique_ptr<Record>> writes;

    Planner(ged *ctx, ged_isolation &p, size_t paths) : g(ctx), plan(p), limit(paths+1) {}

    size_t count(Id id, size_t depth)
    {
	if (depth > GED_ISOLATION_MAX_DEPTH)
	    return 0;
	auto entry = counts.emplace(id, 0);
	auto &total = entry.first->second;
	if (!entry.second)
	    return total;
	size_t n = ged_db_index_object_use_count(g, id);
	size_t paths = n ? 0 : 1;
	for (size_t i = 0; i < n; ++i) {
	    ged_db_index_use use{};
	    if (!ged_db_index_object_use_at(g, id, i, &use))
		return 0;
	    auto above = count(use.parent.object_id, depth+1);
	    if (!above)
		return 0;
	    paths = std::min(limit, paths+above);
	}
	return total = paths;
    }

    bool add(std::map<Id, Prefix> &roots, const char *path, bool member)
    {
	Tracked trace;
	std::vector<Id> ids;
	if (!trace_path(g, path, trace, ids) || ids.size() < 2 ||
	    ids.size() > GED_ISOLATION_MAX_DEPTH || ged_db_index_object_use_count(g, ids.front()))
	    return false;
	std::unordered_set<Id> seen;
	Prefix *node = nullptr;
	for (size_t i = 0; i < ids.size(); ++i) {
	    ged_db_index_record rec{};
	    if (!ged_db_index_record_get(g, ids[i], &rec) || !rec.dp ||
		rec.dp->d_major_type != DB5_MAJORTYPE_BRLCAD ||
		!seen.insert(rec.object_id).second ||
		(i+1 < ids.size() ? !rec.is_comb : !(rec.dp->d_flags & RT_DIR_SOLID)))
		return false;
	    if (member && i+2 < ids.size())
		continue;
	    node = node ? &node->children[trace.rows[i-1]] : &roots[rec.object_id];
	    if (!node->dp) {
		node->dp = rec.dp;
		node->object = rec.object_id;
		++selected[node->object];
	    } else if (node->object != rec.object_id || i+1 == ids.size()) {
		return false;
	    }
	}
	if (leaf && leaf != node->object)
	    return false;
	leaf = node->object;
	plan.tracked.push_back(std::move(trace));
	return true;
    }

    /* A variant is identified by its definition and exact row-to-child
     * rewrites. Equal variants can share a copy across unrelated roots.
     * Zero denotes an unchanged name, including an in-place rewrite. */
    bool build(const Prefix &node, const rt_db_internal *replacement, bool member, size_t &result)
    {
	Branches edits;
	for (const auto &child : node.children) {
	    size_t id = 0;
	    if (!build(child.second, replacement, member, id))
		return false;
	    if (id)
		edits.emplace(child.first, id);
	}
	result = 0;
	auto &patterns = variants[node.object];
	auto existing = patterns.find(edits);
	if (existing != patterns.end()) {
	    result = existing->second;
	    return true;
	}
	bool reuse = member && node.object != leaf;
	if (!member && node.object != leaf && patterns.empty()) {
	    size_t all = count(node.object, 1);
	    if (!all || all < selected[node.object])
		return false;
	    reuse = all == selected[node.object];
	}
	if (reuse && edits.empty()) {
	    patterns.emplace(std::move(edits), 0);
	    return true;
	}
	std::unique_ptr<Record> item(new Record);
	item->source = item->dest = node.dp->d_namep;
	if (!reuse) {
	    size_t serial = 0;
	    do {
		item->dest = item->source + "_ng" + std::to_string(++serial);
	    } while (db_lookup(g->dbip, item->dest.c_str(), LOOKUP_QUIET) ||
		!reserved.insert(item->dest).second);
	}
	item->flags = node.dp->d_flags & ~RT_DIR_INMEM;
	item->minor = node.dp->d_minor_type;
	if (db_get_external(&item->before.data, node.dp, g->dbip) < 0)
	    return false;
	if (node.object == leaf) {
	    if (!serialize(g->dbip, *item, replacement))
		return false;
	} else {
	    rt_db_internal ip;
	    RT_DB_INTERNAL_INIT(&ip);
	    if (rt_db_get_internal(&ip, node.dp, g->dbip, nullptr) != ID_COMBINATION)
		return false;
	    std::unique_ptr<rt_db_internal, decltype(&rt_db_free_internal)> cleanup(&ip, rt_db_free_internal);
	    auto comb = static_cast<rt_comb_internal *>(ip.idb_ptr);
	    for (const auto &edit : edits) {
		auto &child = *writes[edit.second-1];
		auto operand = operand_at(comb->tree, edit.first);
		if (!operand || child.source != operand->tr_l.tl_name)
		    return false;
		bu_free(operand->tr_l.tl_name, "old member");
		operand->tr_l.tl_name = bu_strdup(child.dest.c_str());
	    }
	    if (!serialize(g->dbip, *item, &ip))
		return false;
	}
	writes.push_back(std::move(item));
	result = reuse ? 0 : writes.size();
	patterns.emplace(std::move(edits), result);
	return true;
    }
};
}

enum ged_isolation_status
ged_isolation_plan_paths(ged *g, enum ged_isolation_scope scope, const char *const *paths,
	size_t n, const rt_db_internal *replacement, ged_isolation **out)
{
    if (!out)
	return GED_ISOLATION_INVALID;
    *out = nullptr;
    bool member = scope == GED_ISOLATION_MEMBER;
    if (!g || !g->dbip || !editable(g->dbip) || db_version(g->dbip) != 5 ||
	!paths || !n || n > GED_ISOLATION_MAX_PATHS || (member ? n != 1 : scope != GED_ISOLATION_PATHS))
	return GED_ISOLATION_INVALID;
    try {
	std::unique_ptr<ged_isolation> plan(new ged_isolation);
	if (db_stamp_get(g->dbip, &plan->stamp) != DB_BATCH_OK)
	    return GED_ISOLATION_INVALID;
	plan->owner = g;
	plan->multiple = n > 1;
	plan->db = g->dbip;
	plan->revision = ged_db_index_refresh(g);
	if (!plan->revision)
	    return GED_ISOLATION_INVALID;
	Planner planner(g, *plan, n);
	std::map<Id, Prefix> roots;
	for (size_t i = 0; i < n; ++i)
	    if (!planner.add(roots, paths[i], member))
		return GED_ISOLATION_INVALID;
	for (const auto &root : roots) {
	    size_t id;
	    if (!planner.build(root.second, replacement, member, id) || id)
		return GED_ISOLATION_INVALID;
	}
	std::reverse(planner.writes.begin(), planner.writes.end());
	plan->records.swap(planner.writes);
	db_stamp now;
	if (db_stamp_get(g->dbip, &now) != DB_BATCH_OK ||
	    now.session != plan->stamp.session || now.revision != plan->stamp.revision)
	    return GED_ISOLATION_STALE;
	*out = plan.release();
	return GED_ISOLATION_OK;
    } catch (...) {
	return GED_ISOLATION_INVALID;
    }
}

enum ged_isolation_status
ged_isolation_plan(ged *g, const char *path, const rt_db_internal *replacement, ged_isolation **out)
{
    return ged_isolation_plan_paths(g, GED_ISOLATION_PATHS, &path, 1, replacement, out);
}

size_t
ged_isolation_count(const ged_isolation *plan)
{
    return plan ? plan->records.size() : 0;
}

const char *
ged_isolation_source(const ged_isolation *plan, size_t row)
{
    return row < ged_isolation_count(plan) ? plan->records[row]->source.c_str() : nullptr;
}

const char *
ged_isolation_destination(const ged_isolation *plan, size_t row)
{
    return row < ged_isolation_count(plan) ? plan->records[row]->dest.c_str() : nullptr;
}

void
ged_isolation_free(ged_isolation *plan)
{
    delete plan;
}

int
ged_isolation_track(ged *g, ged_isolation *plan, const char *path)
{
    if (!isolation_current(g, plan) || plan->applied)
	return -1;
    std::vector<ged_db_index_id> ids;
    Tracked trace;
    if (!trace_path(g, path, trace, ids))
	return -1;
    plan->tracked.push_back(std::move(trace));
    return static_cast<int>(plan->tracked.size()-1);
}

const char *
ged_isolation_path(const ged_isolation *plan, size_t index)
{
    return plan && index < plan->tracked.size() ? plan->tracked[index].path.c_str() : nullptr;
}

namespace {
/* Row identity survives replacing an operand even when its former
 * siblings lose or change their duplicate-instance suffixes. */
bool
refresh_paths(ged *g, ged_isolation *plan)
{
    if (!plan->receipt)
	db_update_nref(g->dbip);
    plan->revision = ged_db_index_refresh(g);
    if (!plan->revision)
	return false;
    for (auto &trace : plan->tracked) {
	std::vector<ged_db_index_id> ids{trace.root};
	for (auto row : trace.rows) {
	    ged_db_index_child child{};
	    if (!ged_db_index_child_at(g, ids.back(), row, &child))
		return false;
	    ids.push_back(child.record.id);
	}
	bu_vls text = BU_VLS_INIT_ZERO;
	int ok = ged_db_index_path_print(g, &text, ids.data(), ids.size(), 0, 0);
	trace.path = bu_vls_cstr(&text);
	bu_vls_free(&text);
	if (!ok)
	    return false;
    }
    return true;
}

bool
matches(db_i *db, const std::string &name, const External &expected)
{
    External actual;
    auto dp = db_lookup(db, name.c_str(), LOOKUP_QUIET);
    return dp && db_get_external(&actual.data, dp, db) == 0 &&
	actual.data.ext_nbytes == expected.data.ext_nbytes &&
	!std::memcmp(actual.data.ext_buf, expected.data.ext_buf, expected.data.ext_nbytes);
}

bool
write_record(ged *g, Record &item, bool forward)
{
    auto db = g->dbip;
    auto name = item.dest.c_str();
    auto dp = db_lookup(db, name, LOOKUP_QUIET);
    if (!forward && item.source != item.dest) {
	if (!dp)
	    return true;
	if (dp->d_addr != RT_DIR_PHONY_ADDR && db_delete(db, dp) < 0)
	    return false;
	if (db_dirdelete(db, dp) < 0)
	    return false;
	return ged_db_index_note_object_name_change(g, name, GED_DB_INDEX_OBJECT_REMOVED) != 0;
    }
    int how = GED_DB_INDEX_OBJECT_CHANGED;
    if (!dp) {
	dp = db_diradd(db, name, RT_DIR_PHONY_ADDR, 0, item.flags, &item.minor);
	if (!dp)
	    return false;
	how = GED_DB_INDEX_OBJECT_ADDED;
    }
    External copy;
    bu_copy_external(&copy.data, forward ? &item.after.data : &item.before.data);
    if (db_put_external(&copy.data, dp, db) < 0)
	return false;
    /* librt may regenerate mtime during the write. Compare the next
     * transition against the actual serialized bytes. */
    auto &written = forward ? item.after : item.before;
    bu_free_external(&written.data);
    bu_copy_external(&written.data, &copy.data);
    return ged_db_index_note_object_name_change(g, name, how) != 0;
}

/* Atomic DB5 commits supply a byte-exact inverse, including generated
 * attributes.  Redo is the inverse of the last successful undo. */
enum ged_isolation_status
publish_batch(ged *g, ged_isolation *plan, bool forward, db_batch *batch)
{
    std::unique_ptr<db_batch, decltype(&db_batch_free)> release(batch, db_batch_free);
    db_batch_status status = DB_BATCH_OK;
    if (plan->receipt) {
	status = db_batch_inverse(batch, plan->receipt.get(), nullptr);
    } else {
	for (size_t i = plan->records.size(); i > 0 && status == DB_BATCH_OK; --i) {
	    const auto &item = *plan->records[i-1];
	    status = db_batch_stage(batch, item.source == item.dest ? DB_BATCH_REPLACE : DB_BATCH_ADD,
		    item.dest.c_str(), &item.after.data, nullptr);
	}
    }
    db_receipt *receipt = nullptr;
    if (status == DB_BATCH_OK)
	status = db_batch_commit(batch, &receipt, nullptr);
    if (status == DB_BATCH_STALE || status == DB_BATCH_CONFLICT)
	return GED_ISOLATION_STALE;
    if (status != DB_BATCH_OK)
	return GED_ISOLATION_WRITE_FAILED;

    plan->receipt.reset(receipt);
    plan->stamp = db_receipt_stamp(receipt);
    plan->applied = forward;
    /* A display/index refresh failure cannot roll back a published batch. */
    if (!refresh_paths(g, plan)) {
	plan->revision = 0;
	return GED_ISOLATION_REFRESH_FAILED;
    }
    return GED_ISOLATION_OK;
}

enum ged_isolation_status
transition(ged *g, ged_isolation *plan, bool forward, const db_revision_writer *writer = nullptr)
{
    if (!plan || plan->applied == forward || (writer && plan->receipt))
	return GED_ISOLATION_INVALID;
    if (!isolation_current(g, plan))
	return GED_ISOLATION_STALE;
    db_batch *batch = nullptr;
    const db_batch_options options = {sizeof(options), DB_BATCH_SESSION, SIZE_MAX};
#ifdef BRLCAD_ENABLE_GED_REVISIONS
    if (db_revision_active(g->dbip)) {
	uint64_t latest;
	if (plan->receipt) {
	    auto result = db_revision_checkout(g->dbip, plan->stamp,
		    forward ? plan->after : plan->before, nullptr);
	    if (result != DB_BATCH_OK)
		return result == DB_BATCH_STALE ? GED_ISOLATION_STALE : GED_ISOLATION_WRITE_FAILED;
	    db_stamp_get(g->dbip, &plan->stamp);
	    plan->applied = forward;
	    if (!refresh_paths(g, plan)) {
		plan->revision = 0;
		return GED_ISOLATION_REFRESH_FAILED;
	    }
	    return GED_ISOLATION_OK;
	}
	db_revision_info(g->dbip, &plan->before, &latest);
	auto result = db_revision_begin_owned(g->dbip, writer, plan->stamp, &options, &batch, nullptr);
	if (result != DB_BATCH_OK)
	    return result == DB_BATCH_STALE ? GED_ISOLATION_STALE : GED_ISOLATION_WRITE_FAILED;
	auto applied = publish_batch(g, plan, forward, batch);
	db_revision_info(g->dbip, &plan->after, &latest);
	return applied;
    }
#endif
    if (writer)
	return GED_ISOLATION_INVALID;
    auto status = db_batch_begin(g->dbip, plan->stamp, &options, &batch, nullptr);
    if (status == DB_BATCH_OK)
	return publish_batch(g, plan, forward, batch);
    if (status == DB_BATCH_STALE)
	return GED_ISOLATION_STALE;
    /* Only the existing file-backed path uses compensating writes. */
    if (status != DB_BATCH_UNSUPPORTED || plan->receipt || plan->multiple)
	return GED_ISOLATION_WRITE_FAILED;

    for (const auto &item : plan->records) {
	if (forward) {
	    if (!matches(plan->db, item->source, item->before) ||
		(item->source != item->dest && db_lookup(plan->db, item->dest.c_str(), LOOKUP_QUIET)))
		return GED_ISOLATION_STALE;
	} else if (!matches(plan->db, item->dest, item->after)) {
	    return GED_ISOLATION_STALE;
	}
    }

    /* Add copies leaf first and redirect a single existing operand
     * last. Undo detaches that operand before removing any copies. */
    std::vector<Record *> touched;
    touched.reserve(plan->records.size());
    const size_t count = plan->records.size();
    bool ok = true;
    for (size_t i = 0; i < count; ++i) {
	auto &item = plan->records[forward ? count-1-i : i];
	touched.push_back(item.get());
	if (!write_record(g, *item, forward)) {
	    ok = false;
	    break;
	}
    }
    if (ok && refresh_paths(g, plan)) {
	plan->applied = forward;
	return GED_ISOLATION_OK;
    }
    for (auto i = touched.rbegin(); i != touched.rend(); ++i) {
	if (!write_record(g, **i, !forward)) {
	    plan->revision = 0;
	    return GED_ISOLATION_ROLLBACK_FAILED;
	}
    }
    if (!refresh_paths(g, plan))
	return GED_ISOLATION_ROLLBACK_FAILED;
    return GED_ISOLATION_WRITE_FAILED;
}
}

enum ged_isolation_status
ged_isolation_apply_owned(ged *g, ged_isolation *plan, const db_revision_writer *writer)
{
    return transition(g, plan, true, writer);
}

enum ged_isolation_status
ged_isolation_apply(ged *g, ged_isolation *plan)
{
    return transition(g, plan, true);
}

enum ged_isolation_status
ged_isolation_undo(ged *g, ged_isolation *plan)
{
    return transition(g, plan, false);
}
