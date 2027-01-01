/*                       D B _ B A T C H . C P P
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

#include <cstring>
#include <fstream>
#include <iterator>
#include <string>
#include "bu/app.h"
#include "raytrace.h"
#include "rt/db_batch.h"
#include "wdb.h"
#include "../librt_private.h"

#define CHECK(expr) do { if (!(expr)) bu_exit(1, "line %d: %s\n", __LINE__, #expr); } while (0)

static db_batch_options opts = {sizeof(opts), DB_BATCH_SESSION, 65536};
static int events, commits, cycles, first_only;

static db_stamp
stamp(db_i *db)
{
    db_stamp result;
    CHECK(db_stamp_get(db, &result) == DB_BATCH_OK);
    return result;
}

static db_batch *
begin_batch(db_i *db)
{
    db_batch *batch;
    CHECK(db_batch_begin(db, stamp(db), &opts, &batch, NULL) == DB_BATCH_OK);
    return batch;
}

static void
changed(db_i *db, directory *dp, int, void *)
{
    CHECK(db_receipt_count(db_batch_notification(db)) == 2);
    ++events;
    auto leaf = db_lookup(db, "leaf", LOOKUP_QUIET);
    CHECK(!leaf || leaf->d_nref == 1);
    db_batch *nested;
    CHECK(db_batch_begin(db, stamp(db), &opts, &nested, NULL) == DB_BATCH_BUSY);
    CHECK(db_dirdelete(db, dp) < 0);
}

static void
unsubscribe(db_i *db, directory *, int, void *)
{
    if (!first_only++)
	db_rm_changed_clbk(db, unsubscribe, NULL);
}

static void
refs(db_i *, directory *parent, directory *, const char *, db_op_t op, matp_t, void *)
{
    if (!parent && op == DB_OP_UNION)
	++cycles;
}

static void
committed(db_i *db, const db_receipt *r, void *)
{
    CHECK(db_receipt_count(r) == 2 && !db_receipt_at(r, 2));
    CHECK(db_receipt_stamp(r).revision == stamp(db).revision);
    ++commits;
}

static db_receipt *
invert(db_i *db, db_receipt *r)
{
    auto b = begin_batch(db);
    CHECK(db_batch_inverse(b, r, NULL) == DB_BATCH_OK);
    db_receipt *undo;
    CHECK(db_batch_commit(b, &undo, NULL) == DB_BATCH_OK);
    db_batch_free(b);
    return undo;
}

static bool
equal_record(db_i *db, directory *dp, const bu_external &expected)
{
    bu_external ext = BU_EXTERNAL_INIT_ZERO;
    CHECK(dp && !db_get_external(&ext, dp, db));
    bool same = ext.ext_nbytes == expected.ext_nbytes &&
	!memcmp(ext.ext_buf, expected.ext_buf, ext.ext_nbytes);
    bu_free_external(&ext);
    return same;
}

static std::string
image(const char *path)
{
    std::ifstream in(path, std::ios::binary);
    CHECK(in.good());
    return std::string(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
}

static void
exercise(const char *path)
{
    events = commits = cycles = first_only = 0;
    auto db = path ? db_create(path, 5) : db_create_inmem();
    CHECK(db);
    if (path)
	CHECK(db_batch_enable_disk(db) == DB_BATCH_OK);
    auto source = db_create_inmem();
    point_t center = VINIT_ZERO;
    auto writer = wdb_dbopen(source, RT_WDB_TYPE_DB_INMEM);
    CHECK(!mk_sph(writer, "leaf", center, 5));
    CHECK(!mk_comb1(writer, "parent", "leaf", 0));
    auto live = wdb_dbopen(db, path ? RT_WDB_TYPE_DB_DISK : RT_WDB_TYPE_DB_INMEM);
    CHECK(!mk_sph(live, "original", center, 1));
    CHECK(!mk_comb1(live, "parent", "original", 0));
    db_update_nref(db);
    auto parent = db_lookup(db, "parent", LOOKUP_QUIET);
    auto original = db_lookup(db, "original", LOOKUP_QUIET);
    bu_external prior = BU_EXTERNAL_INIT_ZERO;
    bu_external leaf = BU_EXTERNAL_INIT_ZERO;
    bu_external comb = BU_EXTERNAL_INIT_ZERO;
    CHECK(!db_get_external(&prior, parent, db));
    CHECK(!db_get_external(&leaf, db_lookup(source, "leaf", LOOKUP_QUIET), source));
    CHECK(!db_get_external(&comb, db_lookup(source, "parent", LOOKUP_QUIET), source));
    db_close(source);

    auto stale = begin_batch(db);
    CHECK(!db_rename(db, original, "tmp"));
    CHECK(!db_rename(db, original, "original"));
    CHECK(db_batch_stage(stale, DB_BATCH_ADD, "leaf", &leaf, NULL) == DB_BATCH_STALE);
    db_batch_free(stale);
    db_batch *b;
    opts.mode = DB_BATCH_DURABLE;
    CHECK(db_batch_begin(db, stamp(db), &opts, &b, NULL) == DB_BATCH_UNSUPPORTED);
    opts.mode = DB_BATCH_SESSION;
    opts.byte_limit = leaf.ext_nbytes-1;
    b = begin_batch(db);
    CHECK(db_batch_stage(b, DB_BATCH_ADD, "leaf", &leaf, NULL) == DB_BATCH_LIMIT);
    db_batch_free(b);
    opts.byte_limit = 65536;
    b = begin_batch(db);
    leaf.ext_nbytes -= 8;
    CHECK(db_batch_stage(b, DB_BATCH_ADD, "leaf", &leaf, NULL) == DB_BATCH_INVALID);
    leaf.ext_nbytes += 8;
    db_receipt *r = NULL;
    CHECK(db_batch_commit(b, &r, NULL) == DB_BATCH_INVALID && !r);
    db_batch_free(b);
    b = begin_batch(db);
    CHECK(db_batch_stage(b, DB_BATCH_ADD, "leaf", &leaf, NULL) == DB_BATCH_OK);
    CHECK(db_batch_stage(b, DB_BATCH_ADD, "leaf", &leaf, NULL) == DB_BATCH_CONFLICT);
    CHECK(db_batch_commit(b, &r, NULL) == DB_BATCH_INVALID && !r);
    db_batch_free(b);

    b = begin_batch(db);
    CHECK(db_batch_stage(b, DB_BATCH_ADD, "wrong", &leaf, NULL) == DB_BATCH_INVALID);
    db_batch_free(b);
    b = begin_batch(db);
    CHECK(db_batch_stage(b, DB_BATCH_ADD, "leaf", &leaf, NULL) == DB_BATCH_OK);
    CHECK(!db_rename(db, original, "tmp"));
    CHECK(!db_rename(db, original, "original"));
    CHECK(db_batch_commit(b, &r, NULL) == DB_BATCH_STALE && !r);
    db_batch_free(b);
    db_add_changed_clbk(db, unsubscribe, NULL);
    db_add_changed_clbk(db, changed, NULL);
    db_add_update_nref_clbk(db, refs, NULL);
    CHECK(db_committed_add(db, committed, NULL) == DB_BATCH_OK);
    db_sync(db);
    auto initial = stamp(db);
    auto original_bytes = path ? image(path) : std::string();
    size_t failures = 0;
    for (size_t step = 1; step < 32; ++step) {
	db->i->batch_fail_after = step;
	b = begin_batch(db);
	auto status = db_batch_stage(b, DB_BATCH_REPLACE, "parent", &comb, NULL);
	if (status == DB_BATCH_OK)
	    status = db_batch_stage(b, DB_BATCH_ADD, "leaf", &leaf, NULL);
	if (status == DB_BATCH_OK)
	    status = db_batch_commit(b, &r, NULL);
	db_batch_free(b);
	db->i->batch_fail_after = 0;
	if (status == DB_BATCH_OK)
	    break;
	++failures;
	if (path) {
	    CHECK(image(path) == original_bytes);
	    auto verify = db_open(path, DB_OPEN_READWRITE);
	    CHECK(verify && !db_dirbuild(verify));
	    CHECK(!db_lookup(verify, "leaf", LOOKUP_QUIET));
	    CHECK(equal_record(verify, db_lookup(verify, "parent", LOOKUP_QUIET), prior));
	    db_close(verify);
	}
	CHECK((status == DB_BATCH_LIMIT || (path && status == DB_BATCH_IO)) && !r && !events && !commits && !cycles);
	CHECK(stamp(db).revision == initial.revision);
	CHECK(!db_lookup(db, "leaf", LOOKUP_QUIET) && original->d_nref == 1);
	CHECK(parent == db_lookup(db, "parent", LOOKUP_QUIET));
	CHECK(equal_record(db, parent, prior));
    }
    CHECK(failures >= (path ? 14u : 8u) && r && events == 2 && commits == 1 && cycles == 1);
    CHECK(stamp(db).revision == initial.revision+1);
    CHECK(parent == db_lookup(db, "parent", LOOKUP_QUIET) && !original->d_nref);
    bu_free_external(&comb);
    bu_free_external(&leaf);
    auto undo = invert(db, r);
    CHECK(!db_lookup(db, "leaf", LOOKUP_QUIET) && original->d_nref == 1);
    CHECK(equal_record(db, parent, prior));
    auto redo = invert(db, undo);
    CHECK(events == 6 && commits == 3 && cycles == 3);
    CHECK(first_only == 2 && !db_batch_notification(db));
    db_rm_changed_clbk(db, changed, NULL);
    db_rm_update_nref_clbk(db, refs, NULL);
    CHECK(db_committed_remove(db, committed, NULL) == DB_BATCH_OK);
    CHECK(!mk_comb1(live, "unrelated", "leaf", 0));
    b = begin_batch(db);
    CHECK(db_batch_inverse(b, redo, NULL) == DB_BATCH_OK);
    db_receipt *blocked;
    CHECK(db_batch_commit(b, &blocked, NULL) == DB_BATCH_CONFLICT && !blocked);
    CHECK(db_lookup(db, "leaf", LOOKUP_QUIET));
    db_batch_free(b);
    db_close(db);
    if (path) {
	auto reopened = db_open(path, DB_OPEN_READWRITE);
	CHECK(reopened);
	CHECK(db_batch_enable_disk(reopened) == DB_BATCH_UNSUPPORTED);
	CHECK(!db_dirbuild(reopened));
	CHECK(db_batch_begin(reopened, stamp(reopened), &opts, &b, NULL) == DB_BATCH_UNSUPPORTED);
	CHECK(!b);
	CHECK(equal_record(reopened, db_lookup(reopened, "parent", LOOKUP_QUIET), *db_receipt_at(redo, 0)->after));
	CHECK(db_lookup(reopened, "unrelated", LOOKUP_QUIET));
	db_close(reopened);
    }
    CHECK(BU_STR_EQUAL(db_receipt_at(r, 1)->name, "leaf"));
    db_receipt_free(r);
    db_receipt_free(undo);
    db_receipt_free(redo);
    bu_free_external(&prior);
    bu_log("DB5 batch passed %zu injected failures\n", failures);
}

int
main(int, char **argv)
{
    bu_setprogname(argv[0]);
    exercise(nullptr);
    char path[MAXPATHLEN];
    FILE *tmp = bu_temp_file(path, sizeof(path));
    CHECK(tmp);
    fclose(tmp);
    exercise(path);
    bu_file_delete(path);
    return 0;
}
