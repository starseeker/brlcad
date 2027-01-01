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

#include <atomic>
#include <cstring>
#include <deque>
#include <memory>
#include <string>
#include <unordered_map>
#include <vector>

#include "raytrace.h"
#include "rt/db_batch.h"
#include "librt_private.h"

struct subscriber {
    db_committed_cb fn;
    void *data;
};

struct db_batch_observers {
    std::vector<subscriber> list;
};

struct batch_record {
    std::string name;
    bu_external before = BU_EXTERNAL_INIT_ZERO;
    bu_external after = BU_EXTERNAL_INIT_ZERO;
    db_change change = {};

    ~batch_record()
    {
	bu_free_external(&before);
	bu_free_external(&after);
    }
};

struct db_receipt {
    db_stamp stamp;
    std::deque<batch_record> records;
};

struct db_batch {
    db_i *db;
    db_stamp expected;
    size_t remaining;
    bool finished = false;
    bool inverse = false;
    std::unique_ptr<db_receipt> receipt;
    std::unordered_map<std::string, batch_record *> writes;
};

void
db_batch_cleanup(db_i_internal *i)
{
    delete i->batch_observers;
}

static db_batch_status
problem(bu_vls *why, db_batch_status code, const char *message)
{
    if (why)
	bu_vls_strcat(why, message);
    return code;
}

static bool
checkpoint(db_i *db)
{
    size_t &n = db->i->batch_fail_after;
    return n && !--n;
}

db_batch_status
db_stamp_get(db_i *db, db_stamp *out)
{
    if (!out)
	return DB_BATCH_INVALID;
    *out = {};
    if (!db || !db->i)
	return DB_BATCH_INVALID;
    static std::atomic<uint64_t> next{1};
    if (!db->i->batch_session)
	db->i->batch_session = next++;
    *out = {db->i->batch_session, db->i->batch_revision};
    return DB_BATCH_OK;
}

static db_batch_status
current(db_i *db, db_stamp expected, bu_vls *why)
{
    db_stamp now;
    if (db_stamp_get(db, &now) != DB_BATCH_OK)
	return DB_BATCH_INVALID;
    if (db->i->batch_busy)
	return problem(why, DB_BATCH_BUSY, "Batch publication in progress");
    if (db->i->dbi_fp || db->i->dbi_mf || db_version(db) != 5)
	return problem(why, DB_BATCH_UNSUPPORTED, "A fileless DB5 database is required");
    if (db->dbi_read_only)
	return DB_BATCH_READ_ONLY;
    if (expected.session != now.session || expected.revision != now.revision)
	return problem(why, DB_BATCH_STALE, "Database changed since planning");
    return DB_BATCH_OK;
}

db_batch_status
db_batch_begin(db_i *db, db_stamp stamp, const db_batch_options *opts,
	db_batch **out, bu_vls *why)
{
    if (!out)
	return DB_BATCH_INVALID;
    *out = nullptr;
    if (!opts || opts->struct_size < sizeof(*opts) || !opts->byte_limit)
	return DB_BATCH_INVALID;
    if (opts->mode != DB_BATCH_SESSION)
	return DB_BATCH_UNSUPPORTED;
    auto status = current(db, stamp, why);
    if (status != DB_BATCH_OK)
	return status;
    try {
	std::unique_ptr<db_batch> b(new db_batch);
	b->db = db;
	b->expected = stamp;
	b->remaining = opts->byte_limit;
	b->receipt.reset(new db_receipt);
	*out = b.release();
	return DB_BATCH_OK;
    } catch (...) {
	return DB_BATCH_LIMIT;
    }
}

/* db5_get_raw_internal_ptr has no end pointer.  Bound every variable
 * width field before passing a record to it, including optional AVs. */
static bool
length_field(const unsigned char *&p, const unsigned char *end, unsigned width, size_t &n)
{
    size_t bytes = (size_t)1 << width;
    if (bytes > sizeof(n) || bytes > (size_t)(end-p))
	return false;
    n = 0;
    while (bytes--)
	n = (n << 8) | *p++;
    return true;
}

static bool
frame(const bu_external *ext, const char *name, db5_raw_internal &raw)
{
    if (!ext || ext->ext_magic != BU_EXTERNAL_MAGIC || !ext->ext_buf || ext->ext_nbytes < 8 || ext->ext_nbytes % 8)
	return false;
    const unsigned char *p = ext->ext_buf;
    const unsigned char *end = p + ext->ext_nbytes - 1;
    const auto *h = (const db5_ondisk_header *)p;
    const unsigned flags = h->db5h_hflags;
    if (h->db5h_magic1 != DB5HDR_MAGIC1 || *end != DB5HDR_MAGIC2 ||
	(flags & DB5HDR_HFLAGS_DLI_MASK) || !(flags & DB5HDR_HFLAGS_NAME_PRESENT) ||
	h->db5h_major_type != DB5_MAJORTYPE_BRLCAD || !h->db5h_minor_type ||
	h->db5h_minor_type > ID_MAXIMUM || !(h->db5h_bflags & DB5HDR_BFLAGS_PRESENT) ||
	(h->db5h_aflags & DB5HDR_AFLAGS_ZZZ_MASK) || (h->db5h_bflags & DB5HDR_BFLAGS_ZZZ_MASK))
	return false;
    p += sizeof(*h);
    size_t n;
    if (!length_field(p, end, flags >> DB5HDR_HFLAGS_OBJECT_WIDTH_SHIFT, n) ||
	n != ext->ext_nbytes / 8 ||
	!length_field(p, end, (flags & DB5HDR_HFLAGS_NAME_WIDTH_MASK) >> DB5HDR_HFLAGS_NAME_WIDTH_SHIFT, n) ||
	n > (size_t)(end-p) || n != strlen(name)+1 || memcmp(p, name, n))
	return false;
    p += n;
    if (h->db5h_aflags & DB5HDR_AFLAGS_PRESENT) {
	if (!length_field(p, end, h->db5h_aflags >> DB5HDR_AFLAGS_WIDTH_SHIFT, n) ||
	    n > (size_t)(end-p) || !n || p[n-1])
	    return false;
	const unsigned char *stop = p+n-1;
	while (p < stop) {
	    for (int k = 0; k < 2; ++k) {
		const auto *zero = (const unsigned char *)memchr(p, 0, stop-p);
		if (!zero || (!k && zero == p))
		    return false;
		p = zero+1;
	    }
	}
	++p;
    }
    return length_field(p, end, h->db5h_bflags >> DB5HDR_BFLAGS_WIDTH_SHIFT, n) &&
	n && n <= (size_t)(end-p) && (size_t)(end-p)-n < 8 &&
	db5_get_raw_internal_ptr(&raw, ext->ext_buf) == end+1;
}

db_batch_status
db_batch_stage(db_batch *b, db_batch_op op, const char *name,
	const bu_external *ext, bu_vls *why)
{
    if (!b || b->finished)
	return DB_BATCH_INVALID;
    b->finished = true;
    if (!name || !*name || BU_STR_EQUAL(name, DB5_GLOBAL_OBJECT_NAME) ||
	(op != DB_BATCH_ADD && op != DB_BATCH_REPLACE && op != DB_BATCH_REMOVE) ||
	(op == DB_BATCH_REMOVE) != !ext)
	return DB_BATCH_INVALID;
    auto status = current(b->db, b->expected, why);
    if (status != DB_BATCH_OK)
	return status;
    try {
	directory *old = _db_lookup_exact(b->db, name);
	if ((op == DB_BATCH_ADD) != !old || b->writes.count(name))
	    return problem(why, DB_BATCH_CONFLICT, "Conflicting record operation");
	if (old && (!(old->d_flags & RT_DIR_INMEM) || !old->d_un.ptr ||
		    old->d_major_type != DB5_MAJORTYPE_BRLCAD))
	    return DB_BATCH_UNSUPPORTED;
	if (old && op == DB_BATCH_REMOVE && (old->d_uses || old->d_animate || !BU_LIST_IS_EMPTY(&old->d_use_hd)))
	    return DB_BATCH_BUSY;
	size_t prior = old ? old->d_len : 0;
	size_t next = ext ? ext->ext_nbytes : 0;
	if (prior > b->remaining || next > b->remaining-prior || checkpoint(b->db))
	    return DB_BATCH_LIMIT;
	db5_raw_internal raw;
	if (ext && (!frame(ext, name, raw) || (old && old->d_minor_type != raw.minor_type)))
	    return problem(why, DB_BATCH_INVALID, "Invalid DB5 record or object type");
	b->receipt->records.emplace_back();
	batch_record &r = b->receipt->records.back();
	r.name = name;
	if (old && db_get_external(&r.before, old, b->db) < 0)
	    return DB_BATCH_IO;
	if (ext)
	    bu_copy_external(&r.after, ext);
	r.change = {op, r.name.c_str(), old ? &r.before : nullptr, ext ? &r.after : nullptr};
	b->writes.emplace(r.name, &r);
	b->remaining -= prior + next;
	if (checkpoint(b->db))
	    return DB_BATCH_LIMIT;
	b->finished = false;
	return DB_BATCH_OK;
    } catch (...) {
	return DB_BATCH_LIMIT;
    }
}

struct reference {
    directory *parent;
    directory *child;
    std::string name;
    db_op_t op;
    bool transformed;
    mat_t matrix;
};

struct patch {
    directory *live = nullptr;
    directory *pending = nullptr;
    db_batch_op op;
};

struct prepared {
    db_i *db;
    db_i *view;
    std::vector<patch> changes;
    std::vector<directory *> borrowed;
    std::vector<subscriber> subscribers;
    std::vector<dbi_changed_clbk> changed;
    std::vector<dbi_update_nref_clbk> refs;
    std::deque<reference> edges;
    bool failed = false;
    bool published = false;

    explicit prepared(db_i *d) : db(d), view(db_open_inmem_ex(
		db_uses_instance_specifiers(d) ? DB_OPEN_INMEM_COMB_INSTANCES : DB_OPEN_INMEM_DEFAULT))
    {
    }

    ~prepared()
    {
	for (auto &p : changes) {
	    if (p.live && ((!published && p.op == DB_BATCH_ADD) ||
			    (published && p.op == DB_BATCH_REMOVE))) {
		if (published)
		    bu_free(p.live->d_un.ptr, "removed record");
		RT_DIR_FREE_NAMEP(p.live);
		p.live->d_forw = db->i->dbi_directory_hd;
		db->i->dbi_directory_hd = p.live;
	    }
	}
	for (auto dp : borrowed)
	    dp->d_un.ptr = nullptr;
	if (view) {
	    db_rm_update_nref_clbk(view, collect, this);
	    db_close(view);
	}
    }

    static void collect(db_i *, directory *parent, directory *child,
	    const char *name, db_op_t op, matp_t matrix, void *data)
    {
	auto &self = *static_cast<prepared *>(data);
	if (self.failed)
	    return;
	try {
	    self.edges.emplace_back();
	    auto &e = self.edges.back();
	    e.parent = parent ? static_cast<directory *>(parent->u_data) : nullptr;
	    e.child = child ? static_cast<directory *>(child->u_data) : nullptr;
	    if (name)
		e.name = name;
	    e.op = op;
	    e.transformed = matrix != nullptr;
	    if (matrix)
		MAT_COPY(e.matrix, matrix);
	} catch (...) {
	    self.failed = true;
	}
    }

    db_batch_status prepare(db_batch *b)
    {
	if (!view)
	    return DB_BATCH_LIMIT;
	view->dbi_local2base = db->dbi_local2base;
	view->dbi_base2local = db->dbi_base2local;
	changes.reserve(b->writes.size());
	if (db->i->batch_observers)
	    subscribers = db->i->batch_observers->list;
	auto &mods = db->i->dbi_changed_clbks;
	auto &counts = db->i->dbi_update_nref_clbks;
	for (size_t i = 0; i < BU_PTBL_LEN(&mods); ++i)
	    changed.push_back(*(dbi_changed_clbk *)BU_PTBL_GET(&mods, i));
	for (size_t i = 0; i < BU_PTBL_LEN(&counts); ++i)
	    refs.push_back(*(dbi_update_nref_clbk *)BU_PTBL_GET(&counts, i));

	/* The private directory borrows unchanged records.  Only modified
	 * objects need new payload storage.  u_data maps back to the final
	 * live directory entries, including unpublished additions. */
	directory *dp;
	FOR_ALL_DIRECTORY_START(dp, db) {
	    if (b->writes.count(dp->d_namep))
		continue;
	    if (!(dp->d_flags & RT_DIR_INMEM) || !dp->d_un.ptr)
		return DB_BATCH_INVALID;
	    auto copy = db_diradd(view, dp->d_namep, 0, dp->d_len, dp->d_flags, &dp->d_minor_type);
	    if (!copy)
		return DB_BATCH_INVALID;
	    borrowed.push_back(copy);
	    copy->d_major_type = dp->d_major_type;
	    copy->d_flags = dp->d_flags;
	    copy->d_un.ptr = dp->d_un.ptr;
	    copy->u_data = dp;
	} FOR_ALL_DIRECTORY_END;
	if (checkpoint(db))
	    return DB_BATCH_LIMIT;

	for (auto &r : b->receipt->records) {
	    changes.emplace_back();
	    auto &p = changes.back();
	    p.op = r.change.op;
	    p.live = _db_lookup_exact(db, r.name.c_str());
	    if (p.op == DB_BATCH_REMOVE)
		continue;
	    size_t original = r.after.ext_nbytes;
	    if (!b->inverse && db5_update_mtime(&r.after, db) < 0)
		return DB_BATCH_IO;
	    b->remaining += original;
	    if (r.after.ext_nbytes > b->remaining || checkpoint(db))
		return DB_BATCH_LIMIT;
	    b->remaining -= r.after.ext_nbytes;
	    db5_raw_internal raw;
	    if (!frame(&r.after, r.name.c_str(), raw))
		return DB_BATCH_INVALID;
	    int inmem = 1;
	    p.pending = db5_diradd(view, &raw, 0, &inmem);
	    if (!p.pending)
		return DB_BATCH_INVALID;
	    p.pending->d_un.ptr = bu_malloc(r.after.ext_nbytes, "pending record");
	    memcpy(p.pending->d_un.ptr, r.after.ext_buf, r.after.ext_nbytes);
	    if (p.op == DB_BATCH_ADD) {
		RT_GET_DIR(p.live, db);
		memset(p.live, 0, sizeof(*p.live));
		p.live->d_magic = RT_DIR_MAGIC;
		RT_DIR_SET_NAMEP(p.live, r.name.c_str());
		BU_LIST_INIT(&p.live->d_use_hd);
	    }
	    p.pending->u_data = p.live;
	    if (checkpoint(db))
		return DB_BATCH_LIMIT;
	}

	if (!refs.empty() || b->inverse)
	    db_add_update_nref_clbk(view, collect, this);
	if (db_update_nref_checked(view) < 0)
	    return DB_BATCH_INVALID;
	if (failed || checkpoint(db))
	    return DB_BATCH_LIMIT;
	if (b->inverse) {
	    for (const auto &e : edges) {
		if (e.parent && !e.child && b->writes.count(e.name))
		    return DB_BATCH_CONFLICT;
	    }
	}
	return DB_BATCH_OK;
    }

    void publish(db_receipt &receipt)
    {
	for (auto &p : changes) {
	    auto live = p.live;
	    directory **link = &db->i->dbi_Head[db_dirhash(live->d_namep)];
	    if (p.op == DB_BATCH_REMOVE) {
		while (*link != live)
		    link = &(*link)->d_forw;
		*link = live->d_forw;
		live->d_forw = nullptr;
	    } else {
		if (p.op == DB_BATCH_ADD) {
		    live->d_forw = *link;
		    *link = live;
		}
		std::swap(live->d_un.ptr, p.pending->d_un.ptr);
		live->d_len = p.pending->d_len;
		live->d_flags = p.pending->d_flags;
		live->d_major_type = p.pending->d_major_type;
		live->d_minor_type = p.pending->d_minor_type;
	    }
	    db_timestamp_cache_invalidate(db, live);
	}
	directory *dp;
	FOR_ALL_DIRECTORY_START(dp, view) {
	    static_cast<directory *>(dp->u_data)->d_nref = dp->d_nref;
	} FOR_ALL_DIRECTORY_END;
	published = true;
	++db->i->batch_revision;
	db_stamp_get(db, &receipt.stamp);
    }

    void notify(const db_receipt *receipt)
    {
	for (const auto &p : changes) {
	    int kind = p.op == DB_BATCH_ADD ? 1 : (p.op == DB_BATCH_REMOVE ? 2 : 0);
	    for (auto &cb : changed)
		cb.f(db, p.live, kind, cb.u_data);
	}
	for (auto &e : edges) {
	    for (auto &cb : refs)
		cb.f(db, e.parent, e.child, e.parent ? e.name.c_str() : nullptr,
			e.op, e.transformed ? e.matrix : nullptr, cb.u_data);
	}
	for (const auto &cb : subscribers)
	    cb.fn(db, receipt, cb.data);
    }
};

db_batch_status
db_batch_commit(db_batch *b, db_receipt **out, bu_vls *why)
{
    if (!out)
	return DB_BATCH_INVALID;
    *out = nullptr;
    if (!b || b->finished)
	return DB_BATCH_INVALID;
    b->finished = true;
    if (b->writes.empty())
	return DB_BATCH_INVALID;
    auto status = current(b->db, b->expected, why);
    if (status != DB_BATCH_OK)
	return status;
    b->db->i->batch_busy = 1;
    try {
	prepared next(b->db);
	status = next.prepare(b);
	if (status == DB_BATCH_OK) {
	    next.publish(*b->receipt);
	    *out = b->receipt.release();
	    b->db->i->batch_notification = *out;
	    next.notify(*out);
	}
    } catch (...) {
	/* Notification failures cannot undo a published commit. */
	status = *out ? DB_BATCH_OK : DB_BATCH_LIMIT;
    }
    b->db->i->batch_notification = nullptr;
    b->db->i->batch_busy = 0;
    if (status != DB_BATCH_OK)
	return problem(why, status, "Cannot prepare DB5 batch");
    return status;
}

const db_receipt *
db_batch_notification(const db_i *db)
{
    return db ? db->i->batch_notification : nullptr;
}

void db_batch_free(db_batch *b) { delete b; }
void db_receipt_free(db_receipt *r) { delete r; }
size_t db_receipt_count(const db_receipt *r) { return r ? r->records.size() : 0; }
const db_change *db_receipt_at(const db_receipt *r, size_t i)
{
    return i < db_receipt_count(r) ? &r->records[i].change : nullptr;
}
db_stamp db_receipt_stamp(const db_receipt *r) { return r ? r->stamp : db_stamp{}; }

db_batch_status
db_batch_inverse(db_batch *b, const db_receipt *r, bu_vls *why)
{
    if (!b || b->finished || !r || !b->writes.empty())
	return DB_BATCH_INVALID;
    b->finished = true;
    auto status = current(b->db, b->expected, why);
    if (status != DB_BATCH_OK)
	return status;
    if (r->stamp.session != b->expected.session)
	return DB_BATCH_STALE;
    b->inverse = true;
    for (auto it = r->records.rbegin(); it != r->records.rend(); ++it) {
	auto &c = it->change;
	auto dp = _db_lookup_exact(b->db, c.name);
	if (c.after ? (!dp || !(dp->d_flags & RT_DIR_INMEM) || !dp->d_un.ptr ||
		dp->d_len != c.after->ext_nbytes || memcmp(dp->d_un.ptr, c.after->ext_buf, dp->d_len)) : dp != nullptr)
	    return problem(why, DB_BATCH_CONFLICT, "Record changed since commit");
	auto op = c.op == DB_BATCH_REPLACE ? c.op :
	    (c.op == DB_BATCH_ADD ? DB_BATCH_REMOVE : DB_BATCH_ADD);
	b->finished = false;
	status = db_batch_stage(b, op, c.name, c.before, why);
	if (status != DB_BATCH_OK)
	    return status;
	b->finished = true;
    }
    b->finished = false;
    return DB_BATCH_OK;
}

db_batch_status
db_committed_add(db_i *db, db_committed_cb fn, void *data)
{
    if (!db || !fn)
	return DB_BATCH_INVALID;
    try {
	auto &obs = db->i->batch_observers;
	if (!obs)
	    obs = new db_batch_observers;
	obs->list.push_back({fn, data});
	return DB_BATCH_OK;
    } catch (...) {
	return DB_BATCH_LIMIT;
    }
}

db_batch_status
db_committed_remove(db_i *db, db_committed_cb fn, void *data)
{
    if (db && db->i->batch_observers) {
	auto &list = db->i->batch_observers->list;
	for (auto it = list.begin(); it != list.end(); ++it) {
	    if (it->fn == fn && it->data == data) {
		list.erase(it);
		return DB_BATCH_OK;
	    }
	}
    }
    return DB_BATCH_INVALID;
}
