/* db_revision.cpp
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
#include "common.h"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <string>
#include <thread>
#include <vector>

#include "bu/app.h"
#include "raytrace.h"
#include "rt/db_revision.h"
#include "wdb.h"
#include "../librt_private.h"

#define CHECK(expr) do { if (!(expr)) bu_exit(1, "line %d: %s\n", __LINE__, #expr); } while (0)

namespace {
constexpr size_t samples = 7;
const db_batch_options options{sizeof(options), DB_BATCH_RESTORE, SIZE_MAX};

struct Temporary {
    std::string name;
    Temporary()
    {
	char path[MAXPATHLEN];
	auto fp = bu_temp_file(path, sizeof(path));
	CHECK(fp);
	fclose(fp);
	name = path;
    }
    ~Temporary() { bu_file_delete(name.c_str()); }
    const char *path() const { return name.c_str(); }
};

struct External {
    bu_external data = BU_EXTERNAL_INIT_ZERO;
    ~External() { bu_free_external(&data); }
};

db_stamp
stamp(db_i *db)
{
    db_stamp result{};
    CHECK(db_stamp_get(db, &result) == DB_BATCH_OK);
    return result;
}

uint64_t
head(db_i *db)
{
    uint64_t current, latest;
    CHECK(db_revision_info(db, &current, &latest) == DB_BATCH_OK && current <= latest);
    return current;
}

db_i *
open_view(const char *source, const char *journal)
{
    db_i *db = nullptr;
    CHECK(db_revision_open(source, journal, &db, nullptr) == DB_BATCH_OK);
    CHECK(db && db_revision_active(db) && db->dbi_read_only);
    return db;
}

db_batch *
begin(db_i *db)
{
    db_batch *batch = nullptr;
    auto start = db_revision_active(db) ? db_revision_begin : db_batch_begin;
    CHECK(start(db, stamp(db), &options, &batch, nullptr) == DB_BATCH_OK);
    return batch;
}

db_receipt *
commit(db_batch *batch)
{
    db_receipt *receipt = nullptr;
    CHECK(db_batch_commit(batch, &receipt, nullptr) == DB_BATCH_OK && receipt);
    db_batch_free(batch);
    return receipt;
}

void
verify(db_i *db, const char *name, const bu_external &expected)
{
    auto dp = db_lookup(db, name, LOOKUP_QUIET);
    if (db_revision_active(db))
	CHECK(dp && !(dp->d_flags & RT_DIR_INMEM));
    External actual;
    CHECK(dp && !db_get_external(&actual.data, dp, db));
    CHECK(actual.data.ext_nbytes == expected.ext_nbytes &&
	    !memcmp(actual.data.ext_buf, expected.ext_buf, expected.ext_nbytes));
}

void
make_model(const char *path, bool large, int chunks = 256)
{
    auto db = db_create(path, 5);
    CHECK(db);
    auto w = wdb_dbopen(db, RT_WDB_TYPE_DB_DISK);
    point_t center = VINIT_ZERO;
    CHECK(w && !mk_sph(w, "sphere.s", center, 1));
    CHECK(!mk_comb1(w, "first.c", "sphere.s", 0));
    if (!large)
	CHECK(!mk_sph(w, "other.s", center, 2));
    if (large) {
	constexpr int solids = 8192;
	constexpr size_t mib = 1024*1024;
	for (int i = 0; i < solids; ++i) {
	    center[X] = i;
	    auto name = "solid_" + std::to_string(i);
	    CHECK(!mk_sph(w, name.c_str(), center, 1));
	    auto parent = "comb_" + std::to_string(i);
	    CHECK(!mk_comb1(w, parent.c_str(), name.c_str(), 0));
	}
	std::vector<unsigned char> data(mib);
	for (int i = 0; i < chunks; ++i) {
	    for (size_t j = 0; j < mib; ++j)
		data[j] = (unsigned char)(j+i);
	    auto name = "binary_" + std::to_string(i);
	    CHECK(!mk_binunif(w, name.c_str(), data.data(), WDB_BINUNIF_UCHAR, (long)mib));
	}
    }
    db_close(db);
}

void
shift(db_i *db, const char *name, double dx, External &out)
{
    rt_db_internal ip;
    RT_DB_INTERNAL_INIT(&ip);
    auto dp = db_lookup(db, name, LOOKUP_QUIET);
    CHECK(dp && rt_db_get_internal(&ip, dp, db, nullptr) == ID_ELL);
    static_cast<rt_ell_internal *>(ip.idb_ptr)->v[X] += dx;
    CHECK(rt_db_cvt_to_ext5(&out.data, name, &ip, 1.0, db, dp->d_major_type) >= 0);
    rt_db_free_internal(&ip);
}

std::string
bytes(const char *path)
{
    std::ifstream stream(path, std::ios::binary);
    CHECK(stream.good());
    return {std::istreambuf_iterator<char>(stream), std::istreambuf_iterator<char>()};
}

void
live_pack()
{
    Temporary base, journal, packed;
    make_model(base.path(), false);
    CHECK(bu_file_delete(journal.path()) && bu_file_delete(packed.path()));
    auto db = open_view(base.path(), journal.path());
    const char *name = "sphere.s";
    auto dp = db_lookup(db, name, LOOKUP_QUIET);
    External first, second, third;
    shift(db, name, 1, first);
    shift(db, name, 2, second);

    shift(db, name, 3, third);
    auto replace = [&](External &ext) {
	auto b = begin(db);
	CHECK(db_batch_stage(b, DB_BATCH_REPLACE, name, &ext.data, nullptr) == DB_BATCH_OK);
	db_receipt_free(commit(b));
    };
    replace(first);
    replace(second);
    CHECK(db_revision_checkout(db, stamp(db), 1, nullptr) == DB_BATCH_OK);
    db_revision_pack *p = nullptr;
    CHECK(db_revision_pack_begin(db, 2, packed.path(), &p) == DB_BATCH_OK);
    replace(third);
    CHECK(db_revision_pack_run(p) == DB_BATCH_OK);
    CHECK(db_revision_pack_install(db, p) == DB_BATCH_STALE);
    db_revision_pack_free(p);
    CHECK(!bu_file_exists(packed.path(), nullptr));
    CHECK(db_revision_pack_begin(db, 2, packed.path(), &p) == DB_BATCH_INVALID && !p);
    CHECK(db_revision_checkout(db, stamp(db), 1, nullptr) == DB_BATCH_OK);
    db_revision_usage u{};
    CHECK(db_revision_measure(db, 3, &u) == DB_BATCH_OK && u.head_depth == 1 &&
	    u.retained_revisions == 2 && u.revisions == 3 && u.bytes > u.retained_bytes);
    const auto before = bytes(journal.path());
    const auto old = stamp(db);
    CHECK(db_revision_pack_begin(db, 3, journal.path(), &p) != DB_BATCH_OK && !p);
    for (size_t i = 1; i <= 3; ++i) {
	db->i->batch_fail_after = i;
	auto status = db_revision_pack_begin(db, 3, packed.path(), &p);
	if (status == DB_BATCH_OK) {
	    CHECK(db_revision_pack_run(p) == DB_BATCH_OK);
	    status = db_revision_pack_install(db, p);
	}
	db->i->batch_fail_after = 0;
	CHECK(status == DB_BATCH_IO);
	db_revision_pack_free(p);
	CHECK(!bu_file_exists(packed.path(), nullptr) && bytes(journal.path()) == before);
	CHECK(stamp(db).revision == old.revision && head(db) == 1);
	verify(db, name, first.data);
    }
    CHECK(db_revision_pack_begin(db, 3, packed.path(), &p) == DB_BATCH_OK);
    CHECK(db_revision_pack_run(p) == DB_BATCH_OK);
    auto staging = begin(db);
    CHECK(db_revision_pack_install(db, p) == DB_BATCH_BUSY);
    db_batch_free(staging);
    CHECK(db_revision_pack_install(db, p) == DB_BATCH_OK);
    db_revision_pack_free(p);
    CHECK(bytes(journal.path()) == before && bytes(packed.path()).size() == u.retained_bytes);
    CHECK(dp == db_lookup(db, name, LOOKUP_QUIET) && head(db) == 1);
    verify(db, name, first.data);
    CHECK(db_revision_checkout(db, old, 2, nullptr) == DB_BATCH_STALE);
    CHECK(db_revision_checkout(db, stamp(db), 2, nullptr) == DB_BATCH_OK);
    verify(db, name, third.data);
    CHECK(db_revision_checkout(db, stamp(db), 0, nullptr) == DB_BATCH_OK);
    db_close(db);
    db = open_view(base.path(), packed.path());
    CHECK(!head(db) && db_revision_checkout(db, stamp(db), 1, nullptr) == DB_BATCH_OK);
    verify(db, name, first.data);
    CHECK(db_revision_checkout(db, stamp(db), 2, nullptr) == DB_BATCH_OK);
    verify(db, name, third.data);
    db_close(db);
}

void
metadata()
{
    Temporary source, journal, updated;
    make_model(source.path(), false);
    CHECK(bu_file_delete(journal.path()));
    auto db = open_view(source.path(), journal.path());
    const std::string title(db->dbi_title);
    double scale = db->dbi_local2base;
    auto tmp = db_create(updated.path(), 5);
    CHECK(tmp && !db_update_ident(tmp, "Modified", 10.0));
    const char *name = DB5_GLOBAL_OBJECT_NAME;
    CHECK(!db5_update_attribute(name, "regionid_colortable", "{1 9 10 20 30}", tmp));
    External ext;
    CHECK(!db_get_external(&ext.data, db_lookup(tmp, name, LOOKUP_QUIET), tmp));
    db_close(tmp);
    auto b = begin(db);
    CHECK(db_batch_stage(b, DB_BATCH_REMOVE, name, nullptr, nullptr) == DB_BATCH_INVALID);
    db_batch_free(b);
    for (size_t step = 1; step <= 32; ++step) {
	b = begin(db);
	CHECK(db_batch_stage(b, DB_BATCH_REPLACE, name, &ext.data, nullptr) == DB_BATCH_OK);
	db->i->batch_fail_after = step;
	db_receipt *receipt = nullptr;
	auto status = db_batch_commit(b, &receipt, nullptr);
	db->i->batch_fail_after = 0;
	db_batch_free(b);
	if (status == DB_BATCH_OK) {
	    db_receipt_free(receipt);
	    break;
	}
	CHECK(!head(db) && !receipt && title == db->dbi_title && EQUAL(scale, db->dbi_local2base));
	CHECK(!db->i->material_head);
    }
    CHECK(head(db) == 1 && EQUAL(db->dbi_local2base, 10.0) && db->i->material_head);
    db_close(db);
    db = open_view(source.path(), journal.path());
    CHECK(BU_STR_EQUAL(db->dbi_title, "Modified") && EQUAL(db->dbi_base2local, 0.1));
    CHECK(db->i->material_head);
    CHECK(db_revision_checkout(db, stamp(db), 0, nullptr) == DB_BATCH_OK);
    CHECK(title == db->dbi_title && EQUAL(scale, db->dbi_local2base) && !db->i->material_head);
    db_close(db);
}

void
exercise()
{
    Temporary source, journal, exported;
    make_model(source.path(), false);
    auto base = bytes(source.path());
    CHECK(bu_file_delete(journal.path()));
    auto db = open_view(source.path(), journal.path());
    CHECK(!head(db));
    db_i *other = nullptr;
    CHECK(db_revision_open(source.path(), journal.path(), &other, nullptr) != DB_BATCH_OK && !other);
    CHECK(db_revision_open(source.path(), source.path(), &other, nullptr) == DB_BATCH_INVALID);
    db_batch *raw = nullptr;
    CHECK(db_batch_begin(db, stamp(db), &options, &raw, nullptr) == DB_BATCH_UNSUPPORTED && !raw);
    CHECK(db_revision_export(db, source.path()) != DB_BATCH_OK);
    CHECK(!db_revision_writer_id(db));
    db_revision_writer *owner = nullptr, *other_owner = nullptr;
    CHECK(db_revision_writer_acquire(db, &owner, nullptr) == DB_BATCH_OK);
    auto owner_id = db_revision_writer_id(db);
    Temporary independent;
    CHECK(bu_file_delete(independent.path()));
    auto second_db = open_view(source.path(), independent.path());
    CHECK(db_revision_begin_owned(second_db, owner, stamp(second_db), &options, &raw, nullptr)
	    == DB_BATCH_INVALID && !raw);
    auto separate = begin(second_db);
    CHECK(db_revision_writer_id(second_db) && db_revision_writer_id(second_db) != owner_id);
    db_batch_free(separate);
    db_close(second_db);
    CHECK(owner_id && db_revision_writer_acquire(db, &other_owner, nullptr) == DB_BATCH_BUSY && !other_owner);
    CHECK(db_revision_begin(db, stamp(db), &options, &raw, nullptr) == DB_BATCH_BUSY && !raw);
    CHECK(db_revision_checkout(db, stamp(db), 0, nullptr) == DB_BATCH_BUSY);
    CHECK(db_revision_view_open(db, &other, nullptr) == DB_BATCH_BUSY && !other);
    CHECK(db_revision_begin_owned(db, owner, stamp(db), &options, &raw, nullptr) == DB_BATCH_OK);
    db_batch *duplicate = nullptr;
    CHECK(db_revision_begin_owned(db, owner, stamp(db), &options, &duplicate, nullptr) == DB_BATCH_BUSY && !duplicate);
    db_batch_free(raw);
    CHECK(db_revision_writer_id(db) == owner_id);
    CHECK(db_revision_checkout_owned(db, owner, stamp(db), 0, nullptr) == DB_BATCH_OK);
    db_revision_writer_free(owner);
    CHECK(!db_revision_writer_id(db));
    db_i *parent_view = nullptr, *child_view = nullptr;
    CHECK(db_revision_view_open(db, &parent_view, nullptr) == DB_BATCH_OK);
    CHECK(db_revision_view_open(parent_view, &child_view, nullptr) == DB_BATCH_OK);
    CHECK(db_revision_writer_id(parent_view) == db_revision_writer_id(db) &&
	    db_revision_writer_id(child_view) == db_revision_writer_id(parent_view));
    db_read_scope *outer = nullptr, *inner = nullptr;
    CHECK(db_write_allowed(parent_view) && !db_write_allowed(db));
    CHECK(db_read_scope_begin(parent_view, &outer) == DB_BATCH_OK);
    CHECK(db_read_scope_active(db) && db_read_scope_active(child_view));
    CHECK(!db_write_allowed(child_view) && !child_view->dbi_read_only);
    CHECK(db_read_scope_begin(child_view, &inner) == DB_BATCH_OK);
    db_i alias = *parent_view;
    auto protected_dp = db_lookup(&alias, "sphere.s", LOOKUP_QUIET);
    CHECK(protected_dp && db_rename(&alias, protected_dp, "bad.s") < 0);
    CHECK(db_read_scope_end(inner) == DB_BATCH_READ_ONLY);
    CHECK(db_read_scope_active(parent_view));
    CHECK(db_read_scope_begin(db, &inner) == DB_BATCH_OK);
    std::thread worker([&]() {
	CHECK(db_dirdelete(parent_view, protected_dp) < 0);
    });
    worker.join();
    CHECK(db_read_scope_end(inner) == DB_BATCH_READ_ONLY);
    CHECK(db_delete(parent_view, protected_dp) < 0);
    CHECK(db_update_ident(parent_view, "bad", 2.0) < 0);
    auto colors = parent_view->i->material_head;
    db_mater_add(parent_view, 1, 10, 20, 30, 40, MATER_NO_ADDR);
    CHECK(parent_view->i->material_head == colors);
    unsigned char minor = ID_SPH;
    CHECK(!db_diradd(parent_view, "bad.s", RT_DIR_PHONY_ADDR, 0, RT_DIR_SOLID, &minor));
    CHECK(db5_update_attribute("sphere.s", "blocked", "yes", parent_view) < 0);
    CHECK(db_revision_view_open(child_view, &other, nullptr) == DB_BATCH_READ_ONLY && !other);
    CHECK(db_revision_writer_acquire(db, &other_owner, nullptr) == DB_BATCH_READ_ONLY && !other_owner);
    CHECK(db_revision_checkout(db, stamp(db), 0, nullptr) == DB_BATCH_READ_ONLY);
    CHECK(db_revision_begin(db, stamp(db), &options, &raw, nullptr) == DB_BATCH_READ_ONLY && !raw);
    CHECK(db_revision_view_prepare(parent_view, &raw, nullptr) == DB_BATCH_READ_ONLY && !raw);
    CHECK(db_lookup(parent_view, "sphere.s", LOOKUP_QUIET) == protected_dp);
    auto unrelated = db_create_inmem();
    CHECK(db_write_allowed(unrelated) && !db_update_ident(unrelated, "unrelated", 1.0));
    db_close(unrelated);
    CHECK(db_read_scope_end(outer) == DB_BATCH_READ_ONLY);
    CHECK(db_write_allowed(child_view) && !db_read_scope_active(db));
    CHECK(db_read_scope_begin(db, &outer) == DB_BATCH_OK);
    CHECK(db_read_scope_end(outer) == DB_BATCH_OK);
    /* Inject failures after each replacement in a worker result. The
     * disposable candidate must never leak changes into the source. */
    Temporary worker_file;
    CHECK(bu_file_delete(worker_file.path()));
    const char *outputs[] = {"sphere.s", "first.c"};
    for (auto name : outputs)
	CHECK(!db5_update_attribute(name, "worker", "updated", child_view));
    CHECK(db_revision_export(child_view, worker_file.path()) == DB_BATCH_OK);
    db_i *merged = nullptr;
    CHECK(db_revision_view_merge(parent_view, worker_file.path(), 1, outputs, &merged, nullptr)
	    == DB_BATCH_INVALID && !merged);
    for (size_t step = 1; step <= 2; ++step) {
	db->i->batch_fail_after = step;
	CHECK(db_revision_view_merge(parent_view, worker_file.path(), 2, outputs, &merged, nullptr)
		== DB_BATCH_LIMIT && !merged);
	db->i->batch_fail_after = 0;
	for (auto name : outputs) {
	    int equal = 0;
	    CHECK(db5_records_equal(parent_view, db, name, &equal) == DB_BATCH_OK && equal);
	}
    }
    CHECK(db_revision_view_merge(parent_view, worker_file.path(), 2, outputs, &merged, nullptr)
	    == DB_BATCH_OK && merged);
    for (auto name : outputs) {
	int equal = 0;
	CHECK(db5_records_equal(merged, child_view, name, &equal) == DB_BATCH_OK && equal);
    }
    db_close(merged);
    db_close(parent_view);
    CHECK(db_revision_writer_id(db) && db_revision_checkout(db, stamp(db), 0, nullptr) == DB_BATCH_BUSY);
    db_close(child_view);
    auto standalone = begin(db);
    CHECK(db_revision_writer_id(db) && db_revision_writer_id(db) != owner_id);
    CHECK(db_revision_writer_acquire(db, &other_owner, nullptr) == DB_BATCH_BUSY);
    db_batch_free(standalone);
    CHECK(!db_revision_writer_id(db));

    const char *name = "sphere.s";
    External prior, first, second, added;
    auto dp = db_lookup(db, name, LOOKUP_QUIET);
    CHECK(dp && dp->d_nref == 1 && !db_get_external(&prior.data, dp, db));
    shift(db, name, 1, first);
    shift(db, name, 2, second);
    auto pending = begin(db);
    auto pending_id = db_revision_writer_id(db);
    CHECK(db_read_scope_begin(db, &outer) == DB_BATCH_OK);
    CHECK(db_batch_stage(pending, DB_BATCH_REPLACE, name, &first.data, nullptr) == DB_BATCH_READ_ONLY);
    CHECK(db_read_scope_end(outer) == DB_BATCH_READ_ONLY);
    CHECK(db_batch_stage(pending, DB_BATCH_REPLACE, name, &first.data, nullptr) == DB_BATCH_OK);
    CHECK(db_read_scope_begin(db, &outer) == DB_BATCH_OK);
    db_receipt *denied = nullptr;
    CHECK(db_batch_commit(pending, &denied, nullptr) == DB_BATCH_READ_ONLY && !denied);
    CHECK(db_revision_writer_id(db) == pending_id && !head(db));
    CHECK(db_read_scope_end(outer) == DB_BATCH_READ_ONLY);
    db_batch_free(pending);
    verify(db, name, prior.data);
    auto mem = db_create_inmem();
    CHECK(!mk_comb1(wdb_dbopen(mem, RT_WDB_TYPE_DB_INMEM), "second.c", name, 0));
    CHECK(!db_get_external(&added.data, db_lookup(mem, "second.c", LOOKUP_QUIET), mem));
    db_close(mem);
    const auto initial = bytes(journal.path());
    /* Changing a combination must update both children atomically. */
    External replacement;
    auto other_leaf = db_lookup(db, "other.s", LOOKUP_QUIET);
    CHECK(other_leaf && !other_leaf->d_nref);
    mem = db_create_inmem();
    CHECK(!mk_comb1(wdb_dbopen(mem, RT_WDB_TYPE_DB_INMEM), "first.c", "other.s", 0));
    CHECK(!db_get_external(&replacement.data, db_lookup(mem, "first.c", LOOKUP_QUIET), mem));
    db_close(mem);
    for (size_t step = 1; step <= 32; ++step) {
	auto b = begin(db);
	CHECK(db_batch_stage(b, DB_BATCH_REPLACE, "first.c", &replacement.data, nullptr) == DB_BATCH_OK);
	db->i->batch_fail_after = step;
	db_receipt *receipt = nullptr;
	auto result = db_batch_commit(b, &receipt, nullptr);
	db->i->batch_fail_after = 0;
	db_batch_free(b);
	if (result == DB_BATCH_OK) {
	    db_receipt_free(receipt);
	    break;
	}
	CHECK(!receipt && !head(db) && dp->d_nref == 1 && !other_leaf->d_nref);
	CHECK(bytes(journal.path()) == initial);
    }
    auto parent_dp = db_lookup(db, "first.c", LOOKUP_QUIET);
    CHECK(parent_dp && !(parent_dp->d_flags & RT_DIR_INMEM));
    auto file_offset = parent_dp->d_addr;
    db->i->batch_fail_after = 1;
    CHECK(db_revision_checkout(db, stamp(db), 0, nullptr) != DB_BATCH_OK);
    db->i->batch_fail_after = 0;
    CHECK(parent_dp->d_addr == file_offset);
    verify(db, "first.c", replacement.data);
    CHECK(head(db) == 1 && !dp->d_nref && other_leaf->d_nref == 1);
    CHECK(db_revision_checkout(db, stamp(db), 0, nullptr) == DB_BATCH_OK);
    CHECK(dp->d_nref == 1 && !other_leaf->d_nref);
    db_close(db);
    CHECK(bu_file_delete(journal.path()));
    db = open_view(source.path(), journal.path());
    dp = db_lookup(db, name, LOOKUP_QUIET);
    CHECK(dp && dp->d_nref == 1);
    auto stale = stamp(db);
    Temporary edits_copy;
    CHECK(bu_file_delete(edits_copy.path()));
    CHECK(db_revision_mirror(db, edits_copy.path()) == DB_BATCH_OK);
    size_t failures = 0;
    for (size_t step = 1; step <= 32; ++step) {
	auto b = begin(db);
	CHECK(db_batch_stage(b, DB_BATCH_REPLACE, name, &first.data, nullptr) == DB_BATCH_OK);
	CHECK(db_batch_stage(b, DB_BATCH_REMOVE, "first.c", nullptr, nullptr) == DB_BATCH_OK);
	CHECK(db_batch_stage(b, DB_BATCH_ADD, "second.c", &added.data, nullptr) == DB_BATCH_OK);
	db->i->batch_fail_after = step;
	db_receipt *receipt = nullptr;
	auto result = db_batch_commit(b, &receipt, nullptr);
	CHECK(!db_revision_writer_id(db));
	db_batch_free(b);
	db->i->batch_fail_after = 0;
	if (result == DB_BATCH_OK) {
	    db_receipt_free(receipt);
	    break;
	}
	if (result == DB_BATCH_IO)
	    ++failures;
	CHECK(bytes(edits_copy.path()) == initial);
	CHECK(!receipt && !head(db) && stamp(db).revision == stale.revision);
	CHECK(bytes(journal.path()) == initial && bytes(source.path()) == base);
	verify(db, name, prior.data);
	CHECK(db_lookup(db, "first.c", LOOKUP_QUIET) && !db_lookup(db, "second.c", LOOKUP_QUIET));
    }
    const auto committed = bytes(journal.path());
    CHECK(bytes(edits_copy.path()) == committed);
    CHECK(db_revision_mirror(db, nullptr) == DB_BATCH_OK);
    CHECK(failures == 8 && head(db) == 1 && dp->d_nref == 1);
    CHECK(db_revision_checkout(db, stale, 0, nullptr) == DB_BATCH_STALE);
    CHECK(db_revision_checkout(db, stamp(db), 2, nullptr) == DB_BATCH_INVALID);
    verify(db, name, first.data);
    CHECK(db_revision_checkout(db, stamp(db), 0, nullptr) == DB_BATCH_OK);
    verify(db, name, prior.data);
    auto branch = begin(db);
    CHECK(db_batch_stage(branch, DB_BATCH_REPLACE, name, &second.data, nullptr) == DB_BATCH_OK);
    db_receipt_free(commit(branch));
    uint64_t parent;
    CHECK(head(db) == 2 && db_revision_parent(db, 2, &parent) == DB_BATCH_OK && !parent);
    CHECK(db_revision_checkout(db, stamp(db), 1, nullptr) == DB_BATCH_OK);
    db_close(db);
    db = open_view(source.path(), journal.path());
    CHECK(head(db) == 1);
    verify(db, name, first.data);
    CHECK(!db_lookup(db, "first.c", LOOKUP_QUIET) && db_lookup(db, "second.c", LOOKUP_QUIET));
    CHECK(db_revision_checkout(db, stamp(db), 2, nullptr) == DB_BATCH_OK);
    verify(db, name, second.data);
    Temporary compact, fresh, checkpoint;
    CHECK(bu_file_delete(compact.path()) && bu_file_delete(fresh.path()) && bu_file_delete(checkpoint.path()));
    auto history = bytes(journal.path());
    Temporary mirror, broken;
    CHECK(bu_file_delete(mirror.path()) && bu_file_delete(broken.path()));
    CHECK(db_revision_mirror(db, journal.path()) == DB_BATCH_IO);
    CHECK(db_revision_mirror(db, mirror.path()) == DB_BATCH_OK);
    CHECK(bytes(mirror.path()) == history);
    for (size_t step = 1; step <= 2; ++step) {
	db->i->batch_fail_after = step;
	CHECK(db_revision_mirror(db, broken.path()) == DB_BATCH_IO);
	CHECK(!bu_file_exists(broken.path(), nullptr));
    }
    size_t failed_moves = 0;
    for (size_t step = 1; step <= 32; ++step) {
	db->i->batch_fail_after = step;
	auto result = db_revision_checkout(db, stamp(db), 1, nullptr);
	db->i->batch_fail_after = 0;
	if (result == DB_BATCH_OK)
	    break;
	if (result == DB_BATCH_IO)
	    ++failed_moves;
	CHECK(head(db) == 2 && bytes(journal.path()) == history && bytes(mirror.path()) == history);
	verify(db, name, second.data);
    }
    CHECK(failed_moves == 8 && head(db) == 1);
    CHECK(db_revision_checkout(db, stamp(db), 2, nullptr) == DB_BATCH_OK);
    history = bytes(journal.path());
    CHECK(bytes(mirror.path()) == history);
    CHECK(db_revision_mirror(db, nullptr) == DB_BATCH_OK);
    other = open_view(source.path(), mirror.path());
    CHECK(head(other) == 2);
    verify(other, name, second.data);
    db_close(other);

    CHECK(db_revision_compact(db, journal.path()) != DB_BATCH_OK);
    CHECK(db_revision_checkpoint(db, checkpoint.path(), source.path()) != DB_BATCH_OK);
    for (size_t step = 1; step <= 2; ++step) {
	db->i->batch_fail_after = step;
	CHECK(db_revision_compact(db, compact.path()) == DB_BATCH_IO);
	db->i->batch_fail_after = step;
	CHECK(db_revision_checkpoint(db, checkpoint.path(), fresh.path()) == DB_BATCH_IO);
	db->i->batch_fail_after = 0;
	CHECK(!bu_file_exists(compact.path(), nullptr) && !bu_file_exists(checkpoint.path(), nullptr));
	CHECK(!bu_file_exists(fresh.path(), nullptr) && head(db) == 2 && bytes(journal.path()) == history);
	verify(db, name, second.data);
    }
    db->i->batch_fail_after = 3;
    CHECK(db_revision_compact(db, compact.path()) == DB_BATCH_IO);
    CHECK(!bu_file_exists(compact.path(), nullptr));
    CHECK(db_revision_compact(db, compact.path()) == DB_BATCH_OK);
    CHECK(bytes(compact.path()).size() < history.size());
    other = open_view(source.path(), compact.path());
    CHECK(head(other) == 1);
    verify(other, name, second.data);
    CHECK(db_revision_checkout(other, stamp(other), 0, nullptr) == DB_BATCH_OK);
    verify(other, name, prior.data);
    db_close(other);
    CHECK(db_revision_checkpoint(db, checkpoint.path(), fresh.path()) == DB_BATCH_OK);
    other = open_view(checkpoint.path(), fresh.path());
    CHECK(head(other) == 0);
    verify(other, name, second.data);
    db_close(other);
    CHECK(bytes(journal.path()) == history);
    CHECK(bu_file_delete(exported.path()));
    CHECK(db_revision_export(db, exported.path()) == DB_BATCH_OK);
    db_close(db);
    CHECK(bytes(source.path()) == base);
    db = db_open(exported.path(), DB_OPEN_READWRITE);
    CHECK(db && !db_dirbuild(db) && !db_revision_active(db));
    verify(db, name, second.data);
    CHECK(db_lookup(db, "first.c", LOOKUP_QUIET) && !db_lookup(db, "second.c", LOOKUP_QUIET));
    db_close(db);
    CHECK(db_revision_open(exported.path(), journal.path(), &other, nullptr) == DB_BATCH_CONFLICT);
    auto valid = bytes(journal.path());
    std::ofstream(journal.path(), std::ios::binary | std::ios::app).put('x');
    CHECK(db_revision_open(source.path(), journal.path(), &other, nullptr) == DB_BATCH_RECOVERY_REQUIRED);
    CHECK(bytes(journal.path()) == valid+"x");
    Temporary recovered;
    uint64_t lost = 0;
    CHECK(bu_file_delete(recovered.path()));
    CHECK(db_revision_recover(source.path(), journal.path(), recovered.path(), &lost) == DB_BATCH_OK);
    CHECK(db_revision_recover(source.path(), journal.path(), recovered.path(), &lost) == DB_BATCH_IO);
    CHECK(!lost && bytes(recovered.path()) == valid);
    CHECK(bu_file_delete(recovered.path()));
    CHECK(db_revision_recover(source.path(), journal.path(), recovered.path(), &lost) == DB_BATCH_OK);
    CHECK(lost == 1 && bytes(recovered.path()) == valid && bytes(journal.path()) == valid+"x");
    CHECK(bu_file_delete(recovered.path()));
    /* Lose the last byte of a head move. The prior branch must reopen. */
    std::ofstream(journal.path(), std::ios::binary).write(valid.data(), (std::streamsize)valid.size()-1);
    CHECK(db_revision_recover(source.path(), journal.path(), recovered.path(), &lost) == DB_BATCH_OK);
    constexpr uint64_t head_frame = 4*sizeof(uint64_t);
    CHECK(lost == head_frame-1);
    other = open_view(source.path(), recovered.path());
    CHECK(head(other) == 1);
    verify(other, name, first.data);
    db_close(other);
    CHECK(bu_file_delete(recovered.path()));
    /* Interrupt the prefix, payload and final byte of a multi-object edit. */
    for (size_t cut : {initial.size()+1, initial.size()+16, (initial.size()+committed.size())/2, committed.size()-1}) {
	std::ofstream(journal.path(), std::ios::binary).write(committed.data(), (std::streamsize)cut);
	CHECK(db_revision_recover(source.path(), journal.path(), recovered.path(), &lost) == DB_BATCH_OK);
	CHECK(lost == cut-initial.size() && bytes(recovered.path()) == initial);
	CHECK(bytes(journal.path()) == committed.substr(0, cut));
	CHECK(bu_file_delete(recovered.path()));
    }
    for (size_t cut = 1; cut < head_frame; ++cut) {
	size_t n = valid.size()-head_frame+cut;
	std::ofstream(journal.path(), std::ios::binary).write(valid.data(), (std::streamsize)n);
	CHECK(db_revision_recover(source.path(), journal.path(), recovered.path(), &lost) == DB_BATCH_OK);
	CHECK(lost == cut && bytes(recovered.path()) == valid.substr(0, valid.size()-head_frame));
	CHECK(bu_file_delete(recovered.path()));
    }
    valid.back() ^= 1;
    std::ofstream(journal.path(), std::ios::binary).write(valid.data(), (std::streamsize)valid.size());
    CHECK(db_revision_open(source.path(), journal.path(), &other, nullptr) == DB_BATCH_RECOVERY_REQUIRED);
    CHECK(db_revision_recover(source.path(), journal.path(), recovered.path(), &lost) == DB_BATCH_RECOVERY_REQUIRED);
    CHECK(!bu_file_exists(recovered.path(), nullptr));
    CHECK(db_revision_salvage(exported.path(), journal.path(), recovered.path(), &lost) == DB_BATCH_CONFLICT);
    CHECK(db_revision_salvage(source.path(), journal.path(), recovered.path(), &lost) == DB_BATCH_OK);
    CHECK(lost == head_frame && bytes(recovered.path()) == valid.substr(0, valid.size()-head_frame));
    CHECK(bytes(journal.path()) == valid);
    CHECK(bu_file_delete(recovered.path()));
    /* Never replay later frames across a damaged transaction. */
    valid.back() ^= 1;
    CHECK(valid.substr(0, committed.size()) == committed);
    valid[committed.size()-1] ^= 1;
    std::ofstream(journal.path(), std::ios::binary).write(valid.data(), (std::streamsize)valid.size());
    CHECK(db_revision_salvage(source.path(), journal.path(), recovered.path(), &lost) == DB_BATCH_OK);
    CHECK(lost == valid.size()-initial.size() && bytes(recovered.path()) == initial);
    CHECK(bytes(journal.path()) == valid && bytes(source.path()) == base);
    bu_log("Revision branches, rollback, checkpoint, compaction and recovery checks passed\n");
}

using Clock = std::chrono::steady_clock;

double
ms(Clock::time_point start)
{
    return std::chrono::duration<double, std::milli>(Clock::now()-start).count();
}

double
median(std::vector<double> &times)
{
    std::sort(times.begin(), times.end());
    return times[times.size()/2];
}

db_receipt *
inverse(db_i *db, db_receipt *previous)
{
    auto b = begin(db);
    CHECK(db_batch_inverse(b, previous, nullptr) == DB_BATCH_OK);
    db_receipt_free(previous);
    return commit(b);
}

/* Touch more than a single payload and verify the directory never owns
 * the accumulated data, including after replay. */
void
payloads(const char *path)
{
    constexpr size_t records = 16;
    Temporary log;
    auto db = open_view(path, log.path());
    for (size_t i = 0; i < records; ++i) {
	auto name = "binary_" + std::to_string(i);
	External next;
	CHECK(!db_get_external(&next.data, db_lookup(db, name.c_str(), LOOKUP_QUIET), db));
	db5_raw_internal raw;
	CHECK(db5_get_raw_internal_ptr(&raw, next.data.ext_buf) && raw.body.ext_nbytes);
	raw.body.ext_buf[raw.body.ext_nbytes-1] ^= 0xff;
	auto b = begin(db);
	CHECK(db_batch_stage(b, DB_BATCH_REPLACE, name.c_str(), &next.data, nullptr) == DB_BATCH_OK);
	db_receipt_free(commit(b));
	verify(db, name.c_str(), next.data);
    }
    db_close(db);
    db = open_view(path, log.path());
    CHECK(head(db) == records);
    Temporary exported;
    CHECK(bu_file_delete(exported.path()));
    CHECK(db_revision_export(db, exported.path()) == DB_BATCH_OK);
    db_i *original = nullptr, *saved = nullptr;
    CHECK(db5_open_stream(path, &original) == DB_BATCH_OK);
    CHECK(db5_open_stream(exported.path(), &saved) == DB_BATCH_OK);
    CHECK(!original->i->dbi_mf && !saved->i->dbi_mf && original->dbi_read_only);
    int equal = 0;
    CHECK(db5_records_equal(db, saved, "missing", &equal) == DB_BATCH_INVALID);
    CHECK(db5_records_equal(db, original, "binary_255", &equal) == DB_BATCH_OK && equal);
    for (size_t i = 0; i < records; ++i) {
	auto name = "binary_" + std::to_string(i);
	CHECK(db5_records_equal(db, original, name.c_str(), &equal) == DB_BATCH_OK && !equal);
	CHECK(db5_records_equal(db, saved, name.c_str(), &equal) == DB_BATCH_OK && equal);
    }
    db_close(original);
    db_close(saved);
    for (size_t i = 0; i < records; ++i) {
	auto name = "binary_" + std::to_string(i);
	auto dp = db_lookup(db, name.c_str(), LOOKUP_QUIET);
	CHECK(dp && !(dp->d_flags & RT_DIR_INMEM));
	External ext;
	CHECK(!db_get_external(&ext.data, dp, db));
	db5_raw_internal raw;
	CHECK(db5_get_raw_internal_ptr(&raw, ext.data.ext_buf) && raw.body.ext_nbytes);
	CHECK(raw.body.ext_buf[raw.body.ext_nbytes-1] == (unsigned char)((i+raw.body.ext_nbytes-1) ^ 0xff));
    }
    db_close(db);
    bu_log("Checked %zu changed binary records with no resident directory payloads\n", records);
}

void
benchmark(const char *path, bool revision)
{
    Temporary working;
    auto start = Clock::now();
    db_i *db;
    if (revision) {
	db = open_view(path, working.path());
    } else {
	CHECK(std::filesystem::copy_file(path, working.path(), std::filesystem::copy_options::overwrite_existing));
	db = db_open(working.path(), DB_OPEN_READWRITE);
	CHECK(db && !db_dirbuild(db) && db_batch_enable_disk(db) == DB_BATCH_OK);
    }
    double opening = ms(start);
    std::string name;
    size_t objects = 0;
    directory *dp;
    FOR_ALL_DIRECTORY_START(dp, db) {
	++objects;
	if (dp->d_major_type == DB5_MAJORTYPE_BRLCAD && dp->d_minor_type == ID_ELL &&
		(name.empty() || name > dp->d_namep))
	    name = dp->d_namep;
    } FOR_ALL_DIRECTORY_END;
    CHECK(!name.empty());
    std::vector<double> changes, undos, redos;
    int64_t written = 0;
    auto previous = bu_file_size(working.path());
    for (size_t i = 0; i <= samples; ++i) {
	External next, current;
	shift(db, name.c_str(), 1, next);
	CHECK(!db_get_external(&current.data, db_lookup(db, name.c_str(), LOOKUP_QUIET), db));
	auto parent = revision ? head(db) : 0;
	start = Clock::now();
	auto b = begin(db);
	CHECK(db_batch_stage(b, DB_BATCH_REPLACE, name.c_str(), &next.data, nullptr) == DB_BATCH_OK);
	auto receipt = commit(b);
	double edit = ms(start);
	auto child = revision ? head(db) : 0;
	if (revision) {
	    db_receipt_free(receipt);
	    receipt = nullptr;
	}
	int64_t emitted = bu_file_size(working.path());
	start = Clock::now();
	if (revision)
	    CHECK(db_revision_checkout(db, stamp(db), parent, nullptr) == DB_BATCH_OK);
	else
	    receipt = inverse(db, receipt);
	double undo = ms(start);
	verify(db, name.c_str(), current.data);
	emitted += bu_file_size(working.path());
	start = Clock::now();
	if (revision)
	    CHECK(db_revision_checkout(db, stamp(db), child, nullptr) == DB_BATCH_OK);
	else
	    receipt = inverse(db, receipt);
	double redo = ms(start);
	db_receipt_free(receipt);
	verify(db, name.c_str(), next.data);
	auto now = bu_file_size(working.path());
	if (i) {
	    changes.push_back(edit);
	    undos.push_back(undo);
	    redos.push_back(redo);
	    written += revision ? now-previous : emitted+now;
	}
	previous = now;
    }
    db_close(db);
    double reopen = 0, exporting = 0;
    if (revision) {
	start = Clock::now();
	db = open_view(path, working.path());
	reopen = ms(start);
	CHECK(head(db) == samples+1);
	Temporary exported;
	CHECK(bu_file_delete(exported.path()));
	start = Clock::now();
	CHECK(db_revision_export(db, exported.path()) == DB_BATCH_OK);
	exporting = ms(start);
	auto snapshot = db_open(exported.path(), DB_OPEN_READWRITE);
	CHECK(snapshot && !db_dirbuild(snapshot));
	size_t checked = 0;
	FOR_ALL_DIRECTORY_START(dp, db) {
	    External expected;
	    CHECK(!db_get_external(&expected.data, dp, db));
	    verify(snapshot, dp->d_namep, expected.data);
	    ++checked;
	} FOR_ALL_DIRECTORY_END;
	CHECK(checked == objects);
	db_close(snapshot);
	Temporary compact, checkpoint, fresh;
	CHECK(bu_file_delete(compact.path()) && bu_file_delete(checkpoint.path()) && bu_file_delete(fresh.path()));
	start = Clock::now();
	CHECK(db_revision_compact(db, compact.path()) == DB_BATCH_OK);
	auto compacting = ms(start);
	start = Clock::now();
	CHECK(db_revision_checkpoint(db, checkpoint.path(), fresh.path()) == DB_BATCH_OK);
	auto checkpointing = ms(start);
	External expected;
	CHECK(!db_get_external(&expected.data, db_lookup(db, name.c_str(), LOOKUP_QUIET), db));
	auto clean = open_view(checkpoint.path(), fresh.path());
	CHECK(head(clean) == 0);
	verify(clean, name.c_str(), expected.data);
	db_close(clean);
	clean = open_view(path, compact.path());
	CHECK(head(clean) == head(db));
	verify(clean, name.c_str(), expected.data);
	db_close(clean);
	bu_log("MAINT records=%zu compact_ms=%.3f checkpoint_ms=%.3f bytes_before=%lld bytes_after=%lld\n",
		objects, compacting, checkpointing, (long long)bu_file_size(working.path()),
		(long long)bu_file_size(compact.path()));
	db_close(db);
    }
    bu_log("BENCH backend=%s records=%zu bytes=%lld open_ms=%.3f commit_ms=%.3f undo_ms=%.3f redo_ms=%.3f bytes_per_cycle=%lld reopen_ms=%.3f export_ms=%.3f\n",
	    revision ? "revision" : "disk", objects, (long long)bu_file_size(path), opening,
	    median(changes), median(undos), median(redos), (long long)(written/(int64_t)samples), reopen, exporting);
}
}

int
main(int argc, char **argv)
{
    bu_setprogname(argv[0]);
    live_pack();
    metadata();
    exercise();
    if (argc == 3 && BU_STR_EQUAL(argv[1], "--generate-large")) {
	CHECK(!bu_file_exists(argv[2], nullptr));
	/* Cross the former 512 MiB whole-database job limit. */
	constexpr int stress_chunks = 640;
	make_model(argv[2], true, stress_chunks);
	payloads(argv[2]);
	return 0;
    }
    if (argc > 1 && BU_STR_EQUAL(argv[1], "--benchmark")) {
	for (int i = 2; i < argc; ++i) {
	    bu_log("Model %s\n", argv[i]);
	    benchmark(argv[i], false);
	    benchmark(argv[i], true);
	}
	Temporary model;
	bu_log("Synthetic large DB5\n");
	make_model(model.path(), true);
	benchmark(model.path(), false);
	benchmark(model.path(), true);
	payloads(model.path());
    }
    return 0;
}
