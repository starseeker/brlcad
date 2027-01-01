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

#ifdef _WIN32
#  include <filesystem>
#  include <windows.h>
#  include <io.h>
#  include <fcntl.h>
#else
#  include <unistd.h>
#endif
#include <atomic>
#include <climits>
#include <cmath>
#include <cctype>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <memory>
#include <mutex>
#include <string>
#include <unordered_map>
#include <vector>

#include "raytrace.h"
#include "rt/db_batch.h"
#include "rt/db_revision.h"
#include "librt_private.h"
#include "db_revision_private.h"

struct subscriber {
    db_committed_cb fn;
    void *data;
};

/* Only live views, explicit reservations and pending batches hold strong
 * references. The root observes the owner without keeping it alive. */
struct revision_owner {
    uint64_t id;
    bool pending = false;
};

struct db_revision_writer {
    std::shared_ptr<revision_owner> owner;
};

struct writer_slot {
    std::shared_ptr<revision_owner> owner;
    ~writer_slot()
    {
	if (owner)
	    owner->pending = false;
    }
};

struct db_batch_observers {
    std::weak_ptr<revision_owner> active;
    db_revision_writer view_writer;
    db_i *source = nullptr;
    db_stamp origin{};
    revision_state *history = nullptr;
    bool borrowed_history = false;
    bool submodels = false;
    bool disk = false;
    db_disk_guard guard = nullptr;
    void *guard_data = nullptr;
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
    bool exact = false;
    std::deque<batch_record> records;
};

struct db_batch {
    writer_slot writer;
    db_i *db;
    db_stamp expected;
    size_t remaining;
    bool finished = false;
    bool inverse = false;
    bool exact = false;
    std::unique_ptr<db_receipt> receipt;
    std::unordered_map<std::string, batch_record *> writes;
};

void
db_batch_cleanup(db_i_internal *i)
{
    if (i->batch_observers && !i->batch_observers->borrowed_history)
	revision_destroy(i->batch_observers->history);
    delete i->batch_observers;
}

revision_state *
revision_get(const db_i *db)
{
    auto state = db && db->i ? db->i->batch_observers : nullptr;
    return state ? state->history : nullptr;
}

static bool
has_submodels(db_i *db)
{
    directory *dp;
    FOR_ALL_DIRECTORY_START(dp, db) {
	if (dp->d_major_type == DB5_MAJORTYPE_BRLCAD && dp->d_minor_type == ID_SUBMODEL)
	    return true;
    } FOR_ALL_DIRECTORY_END;
    return false;
}

void
revision_attach(db_i *db, revision_state *history)
{
    auto &state = db->i->batch_observers;
    if (!state)
	state = new db_batch_observers;
    state->history = history;
}

void
revision_refresh(db_i *db)
{
    db->i->batch_observers->submodels = has_submodels(db);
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

/* The owner opts in only for a private, exclusively managed file.  Keep
 * a usable stream on both sides of the rename: reopening after commit
 * would make an ordinary open failure impossible to roll back. */
#ifdef _WIN32
static FILE *
shared_stream(HANDLE h)
{
    if (h == INVALID_HANDLE_VALUE)
	return nullptr;
    int fd = _open_osfhandle((intptr_t)h, _O_RDWR | _O_BINARY);
    if (fd < 0) {
	CloseHandle(h);
	return nullptr;
    }
    FILE *fp = _fdopen(fd, "r+b");
    if (!fp)
	_close(fd);
    return fp;
}

static constexpr DWORD sharing = FILE_SHARE_READ | FILE_SHARE_WRITE | FILE_SHARE_DELETE;
static HANDLE
native_file(FILE *fp)
{
    return (HANDLE)_get_osfhandle(_fileno(fp));
}
#endif

db_batch_status
db_batch_enable_disk(db_i *db)
{
    if (!db || !db->i || !db->i->dbi_fp || !db->dbi_filename ||
	!db->i->dbi_dir_built || db->i->dbi_mf || db->i->dbi_inmem || db_version(db) != 5)
	return DB_BATCH_UNSUPPORTED;
    if (db->dbi_read_only)
	return DB_BATCH_READ_ONLY;
    if (db_read_scope_block_write(db))
	return DB_BATCH_READ_ONLY;
    if (db->i->batch_busy)
	return DB_BATCH_BUSY;
    auto &obs = db->i->batch_observers;
    if (!obs)
	obs = new (std::nothrow) db_batch_observers;
    if (!obs)
	return DB_BATCH_LIMIT;
    if (obs->disk)
	return DB_BATCH_OK;
#ifdef _WIN32
    auto &fp = db->i->dbi_fp;
    if (fflush(fp))
	return DB_BATCH_IO;
    auto stream = shared_stream(ReOpenFile(native_file(fp), GENERIC_READ | GENERIC_WRITE, sharing, 0));
    if (!stream)
	return DB_BATCH_IO;
    fclose(fp);
    fp = stream;
#endif
    obs->disk = true;
    return DB_BATCH_OK;
}

static bool
disk_enabled(db_i *db)
{
    return db->i->batch_observers && db->i->batch_observers->disk;
}

db_batch_status
db_batch_set_disk_guard(db_i *db, db_disk_guard guard, void *data)
{
    if (!db || !db->i || !disk_enabled(db))
	return DB_BATCH_UNSUPPORTED;
    if (db_read_scope_block_write(db))
	return DB_BATCH_READ_ONLY;
    if (db->i->batch_busy)
	return DB_BATCH_BUSY;
    db->i->batch_observers->guard = guard;
    db->i->batch_observers->guard_data = data;
    return DB_BATCH_OK;
}

struct disk_image {
    std::string path;
    FILE *fp = nullptr;
    std::vector<std::pair<directory *, b_off_t>> offsets;


    ~disk_image()
    {
	if (fp)
	    fclose(fp);
	if (!path.empty())
	    bu_file_delete(path.c_str());
    }

    bool create(const char *target)
    {
	std::string tmp = std::string(target) + ".batch-";
#ifdef _WIN32
	static std::atomic<unsigned long> serial{0};
	tmp += std::to_string(GetCurrentProcessId()) + "-" + std::to_string(++serial);
	auto h = CreateFileA(tmp.c_str(), GENERIC_READ | GENERIC_WRITE, sharing,
		nullptr, CREATE_NEW, FILE_ATTRIBUTE_NORMAL, nullptr);
	if (h == INVALID_HANDLE_VALUE)
	    return false;
	path.swap(tmp);
	fp = shared_stream(h);
#else
	tmp += "XXXXXX";
	int fd = mkstemp(&tmp[0]);
	if (fd < 0)
	    return false;
	path.swap(tmp);
	fp = fdopen(fd, "r+b");
	if (!fp)
	    close(fd);
#endif
	return fp != nullptr;
    }

    bool copy(db_i *db, b_off_t start, size_t bytes)
    {
	constexpr size_t chunk_size = 64 * 1024;
	unsigned char buffer[chunk_size];
	while (bytes) {
	    size_t n = bytes < sizeof(buffer) ? bytes : sizeof(buffer);
	    if (db_read(db, buffer, n, start) || fwrite(buffer, 1, n, fp) != n)
		return false;
	    bytes -= n;
	    start += n;
	}
	return true;
    }

    bool replace(const char *target)
    {
#ifdef _WIN32
	/* POSIX rename semantics permit replacing the open destination.
	 * Fail closed on systems that cannot supply them. */
	WCHAR name[MAX_PATH];
	DWORD count = GetFullPathNameW(std::filesystem::path(target).c_str(), MAX_PATH, name, nullptr);
	if (!count || count >= MAX_PATH)
	    return false;
	const DWORD bytes = count * sizeof(WCHAR);
	std::vector<unsigned char> storage(sizeof(FILE_RENAME_INFO) + bytes);
	auto info = reinterpret_cast<FILE_RENAME_INFO *>(storage.data());
	info->Flags = FILE_RENAME_FLAG_REPLACE_IF_EXISTS | FILE_RENAME_FLAG_POSIX_SEMANTICS;
	info->FileNameLength = bytes;
	memcpy(info->FileName, name, bytes);
	HANDLE h = ReOpenFile(native_file(fp), DELETE, sharing, 0);
	if (h == INVALID_HANDLE_VALUE)
	    return false;
	BOOL ok = SetFileInformationByHandle(h, FileRenameInfoEx, info, (DWORD)storage.size());
	CloseHandle(h);
	if (!ok)
	    return false;
#else
	if (rename(path.c_str(), target))
	    return false;
#endif
	path.clear();
	return true;
    }

    bool install(db_i *db, db_i *view)
    {
	/* DB5 starts with one eight-byte header. The directory includes
	 * _GLOBAL. Skip free records and rebuild offsets without holes. */
	constexpr size_t header = 8;
	if (fflush(db->i->dbi_fp) || checkpoint(db) || !create(db->dbi_filename) ||
	    !copy(db, 0, header) || checkpoint(db))
	    return false;
	b_off_t length = header;
	directory *dp;
	FOR_ALL_DIRECTORY_START(dp, view) {
	    offsets.emplace_back(static_cast<directory *>(dp->u_data), length);
	    if (dp->d_flags & RT_DIR_INMEM) {
		if (fwrite(dp->d_un.ptr, 1, dp->d_len, fp) != dp->d_len)
		    return false;
	    } else if (!copy(db, dp->d_addr, dp->d_len)) {
		return false;
	    }
	    length += dp->d_len;
	} FOR_ALL_DIRECTORY_END;
	if (checkpoint(db) || fflush(fp))
	    return false;
#ifdef _WIN32
	if (_commit(_fileno(fp)))
	    return false;
#else
	if (fsync(fileno(fp)))
	    return false;
#endif
	auto obs = db->i->batch_observers;
	if (checkpoint(db) || (obs->guard && !obs->guard(obs->guard_data)) ||
		!replace(db->dbi_filename))
	    return false;
	std::swap(fp, db->i->dbi_fp);
	db->i->dbi_eof = length;
	db->i->dbi_nrec = offsets.size();
	rt_mempurge(&db->i->dbi_freep);
	for (const auto &entry : offsets)
	    entry.first->d_addr = entry.second;
	return true;
    }
};

static db_batch_status
current(db_i *db, db_stamp expected, bu_vls *why)
{
    db_stamp now;
    if (db_stamp_get(db, &now) != DB_BATCH_OK)
	return DB_BATCH_INVALID;
    if (db_read_scope_block_write(db))
	return DB_BATCH_READ_ONLY;
    if (db->i->batch_busy)
	return problem(why, DB_BATCH_BUSY, "Batch publication in progress");
    if ((db->i->dbi_fp && !disk_enabled(db) && !revision_get(db)) || db->i->dbi_mf || db_version(db) != 5)
	return problem(why, DB_BATCH_UNSUPPORTED, "Use fileless DB5 or enable private disk transactions");
    if (db->dbi_read_only && !revision_get(db))
	return DB_BATCH_READ_ONLY;
    if (expected.session != now.session || expected.revision != now.revision)
	return problem(why, DB_BATCH_STALE, "Database changed since planning");
    return DB_BATCH_OK;
}

uint64_t
db_revision_writer_id(const db_i *db)
{
    auto state = db && db->i ? db->i->batch_observers : nullptr;
    if (!state)
	return 0;
    auto owner = state->active.lock();
    return owner ? owner->id : 0;
}

static db_batch_status
claim_writer(db_i *db, const db_revision_writer *parent,
	std::shared_ptr<revision_owner> &owner, bu_vls *why)
{
    auto state = db->i->batch_observers;
    auto active = state->active.lock();
    if (parent && (!active || active != parent->owner))
	return problem(why, DB_BATCH_INVALID, "Writer belongs to another database");
    if (active && (!parent || active->pending))
	return problem(why, DB_BATCH_BUSY, "Another revision writer is active");
    if (!active) {
	static std::atomic<uint64_t> serial{0};
	active = std::make_shared<revision_owner>();
	active->id = ++serial;
	state->active = active;
    }
    owner = active;
    return DB_BATCH_OK;
}

db_batch_status
db_revision_writer_acquire(db_i *db, db_revision_writer **out, bu_vls *why)
{
    if (!out)
	return DB_BATCH_INVALID;
    *out = nullptr;
    if (!revision_get(db))
	return DB_BATCH_UNSUPPORTED;
    if (db_read_scope_block_write(db))
	return DB_BATCH_READ_ONLY;
    if (db->i->batch_busy)
	return DB_BATCH_BUSY;
    try {
	std::unique_ptr<db_revision_writer> writer(new db_revision_writer);
	auto status = claim_writer(db, nullptr, writer->owner, why);
	if (status == DB_BATCH_OK)
	    *out = writer.release();
	return status;
    } catch (...) {
	return DB_BATCH_LIMIT;
    }
}

void
db_revision_writer_free(db_revision_writer *writer)
{
    delete writer;
}

static db_batch_status
begin_batch(bool revision, const db_revision_writer *parent, db_i *db, db_stamp stamp, const db_batch_options *opts,
	db_batch **out, bu_vls *why)
{
    if (!out)
	return DB_BATCH_INVALID;
    *out = nullptr;
    if (revision != (revision_get(db) != nullptr))
	return DB_BATCH_UNSUPPORTED;
    if (!opts || opts->struct_size < sizeof(*opts) || !opts->byte_limit)
	return DB_BATCH_INVALID;
    if (opts->mode != DB_BATCH_SESSION && opts->mode != DB_BATCH_RESTORE)
	return DB_BATCH_UNSUPPORTED;
    auto status = current(db, stamp, why);
    if (status != DB_BATCH_OK)
	return status;
    try {
	std::unique_ptr<db_batch> b(new db_batch);
	if (revision) {
	    status = claim_writer(db, parent, b->writer.owner, why);
	    if (status != DB_BATCH_OK)
		return status;
	    b->writer.owner->pending = true;
	}
	b->db = db;
	b->expected = stamp;
	b->exact = opts->mode == DB_BATCH_RESTORE;
	b->remaining = opts->byte_limit;
	b->receipt.reset(new db_receipt);
	b->receipt->exact = b->exact;
	*out = b.release();
	return DB_BATCH_OK;
    } catch (...) {
	return DB_BATCH_LIMIT;
    }
}

db_batch_status
db_batch_begin(db_i *db, db_stamp stamp, const db_batch_options *opts, db_batch **out, bu_vls *why)
{
    return begin_batch(false, nullptr, db, stamp, opts, out, why);
}

db_batch_status
db_revision_begin(db_i *db, db_stamp stamp, const db_batch_options *opts, db_batch **out, bu_vls *why)
{
    return begin_batch(true, nullptr, db, stamp, opts, out, why);
}

db_batch_status
db_revision_begin_owned(db_i *db, const db_revision_writer *writer, db_stamp stamp,
	const db_batch_options *opts, db_batch **out, bu_vls *why)
{
    return begin_batch(true, writer, db, stamp, opts, out, why);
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

bool
batch_frame(const bu_external *ext, const char *name, db5_raw_internal &raw, bool exact)
{
    if (!ext || ext->ext_magic != BU_EXTERNAL_MAGIC || !ext->ext_buf || ext->ext_nbytes < 8 || ext->ext_nbytes % 8)
	return false;
    const unsigned char *p = ext->ext_buf;
    const unsigned char *end = p + ext->ext_nbytes - 1;
    const auto *h = (const db5_ondisk_header *)p;
    const unsigned flags = h->db5h_hflags;
    bool global = BU_STR_EQUAL(name, DB5_GLOBAL_OBJECT_NAME);
    bool binary = h->db5h_major_type == DB5_MAJORTYPE_BINARY_UNIF ||
	h->db5h_major_type == DB5_MAJORTYPE_BINARY_MIME;
    if (global) {
	if (!exact || h->db5h_major_type != DB5_MAJORTYPE_ATTRIBUTE_ONLY ||
	    !(h->db5h_aflags & DB5HDR_AFLAGS_PRESENT) || (h->db5h_bflags & DB5HDR_BFLAGS_PRESENT))
	    return false;
    } else if (!(exact && binary) && (h->db5h_major_type != DB5_MAJORTYPE_BRLCAD ||
	!h->db5h_minor_type || h->db5h_minor_type > ID_MAXIMUM)) {
	return false;
    }
    if (h->db5h_magic1 != DB5HDR_MAGIC1 || *end != DB5HDR_MAGIC2 ||
	(flags & DB5HDR_HFLAGS_DLI_MASK) || !(flags & DB5HDR_HFLAGS_NAME_PRESENT) ||
	(!global && !(h->db5h_bflags & DB5HDR_BFLAGS_PRESENT)) ||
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
    if (global)
	return end-p < 8 && db5_get_raw_internal_ptr(&raw, ext->ext_buf) == end+1;
    return length_field(p, end, h->db5h_bflags >> DB5HDR_BFLAGS_WIDTH_SHIFT, n) &&
	n && n <= (size_t)(end-p) && (size_t)(end-p)-n < 8 &&
	db5_get_raw_internal_ptr(&raw, ext->ext_buf) == end+1;
}

static bool
valid_storage(db_i *db, const directory *dp)
{
    if (dp->d_flags & RT_DIR_INMEM)
	return dp->d_un.ptr && !db->i->dbi_fp;
    return db->i->dbi_fp && dp->d_addr >= 0;
}

db_batch_status
db_batch_stage(db_batch *b, db_batch_op op, const char *name,
	const bu_external *ext, bu_vls *why)
{
    if (!b || b->finished)
	return DB_BATCH_INVALID;
    if (db_read_scope_block_write(b->db))
	return DB_BATCH_READ_ONLY;
    b->finished = true;
    if (!name || !*name || (BU_STR_EQUAL(name, DB5_GLOBAL_OBJECT_NAME) &&
	    (!b->exact || op != DB_BATCH_REPLACE)) ||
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
	if (old && (!valid_storage(b->db, old) ||
		    (!b->exact && old->d_major_type != DB5_MAJORTYPE_BRLCAD)))
	    return DB_BATCH_UNSUPPORTED;
	if (old && op == DB_BATCH_REMOVE && (old->d_uses || old->d_animate || !BU_LIST_IS_EMPTY(&old->d_use_hd)))
	    return DB_BATCH_BUSY;
	size_t prior = old ? old->d_len : 0;
	size_t next = ext ? ext->ext_nbytes : 0;
	if (prior > b->remaining || next > b->remaining-prior || checkpoint(b->db))
	    return DB_BATCH_LIMIT;
	db5_raw_internal raw;
	if (ext && (!batch_frame(ext, name, raw, b->exact) || (!b->exact && old && old->d_minor_type != raw.minor_type)))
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

/* Prepare cached state in a private view before publishing the journal.
 * On checkout this also handles the transition back to revision zero. */
bool
revision_load_metadata(db_i *view, const db5_raw_internal &raw)
{
    struct bu_attribute_value_set avs = BU_AVS_INIT_ZERO;
    if (db5_import_attributes(&avs, &raw.attributes) < 0)
	return false;
    const char *units = bu_avs_get(&avs, "units");
    double scale = 1.0;
    if (units) {
	char *end = nullptr;
	scale = std::strtod(units, &end);
	while (*end && std::isspace((unsigned char)*end))
	    ++end;
	if (end == units || *end || !std::isfinite(scale) || scale <= VUNITIZE_TOL) {
	    bu_avs_free(&avs);
	    return false;
	}
    }
    const char *title = bu_avs_get(&avs, "title");
    if (view->dbi_title)
	bu_free(view->dbi_title, "old title");
    view->dbi_title = bu_strdup(title ? title : "Untitled BRL-CAD database");
    view->dbi_local2base = scale;
    view->dbi_base2local = 1.0 / scale;
    const char *colors = bu_avs_get(&avs, "regionid_colortable");
    db_mater_free(view);
    if (colors)
	db5_import_color_table(view, const_cast<char *>(colors));
    const char *mtime = bu_avs_get(&avs, DB_TIMESTAMP_ENABLE_ATTRIBUTE);
    view->i->dbi_store_mtime = mtime && BU_STR_EQUAL(mtime, DB_TIMESTAMP_ENABLE_VALUE);
    bu_avs_free(&avs);
    return true;
}

db_i *
db_revision_source(const db_i *view)
{
    auto state = view->i->batch_observers;
    return state ? state->source : nullptr;
}

struct db_read_scope {
    const db_i_internal *identity;
    db_read_scope *next;
    bool denied;
};

namespace {
struct read_guards {
    std::mutex mutex;
    std::atomic<db_read_scope *> first{nullptr};
};

read_guards &
guards()
{
    static read_guards state;
    return state;
}

const db_i_internal *
read_identity(const db_i *db)
{
    auto source = db_revision_source(db);
    return source ? source->i : db->i;
}

bool
restricted(const db_i *db, bool attempted)
{
    auto &state = guards();
    if (!state.first.load() || !db || !db->i)
	return false;
    auto id = read_identity(db);
    std::lock_guard<std::mutex> lock(state.mutex);
    bool found = false;
    for (auto guard = state.first.load(); guard; guard = guard->next) {
	if (guard->identity != id)
	    continue;
	if (!attempted)
	    return true;
	guard->denied = true;
	found = true;
    }
    return found;
}
}

db_batch_status
db_read_scope_begin(const db_i *db, db_read_scope **out)
{
    if (!out)
	return DB_BATCH_INVALID;
    *out = nullptr;
    if (!db || !db->i)
	return DB_BATCH_INVALID;
    auto &state = guards();
    std::lock_guard<std::mutex> lock(state.mutex);
    auto guard = new (std::nothrow) db_read_scope{read_identity(db), state.first.load(), false};
    if (!guard)
	return DB_BATCH_LIMIT;
    state.first.store(guard);
    *out = guard;
    return DB_BATCH_OK;
}

db_batch_status
db_read_scope_end(db_read_scope *scope)
{
    auto &state = guards();
    std::lock_guard<std::mutex> lock(state.mutex);
    db_read_scope *prev = nullptr;
    for (auto guard = state.first.load(); guard; guard = guard->next) {
	if (guard == scope) {
	    if (prev)
		prev->next = guard->next;
	    else
		state.first.store(guard->next);
	    bool denied = guard->denied;
	    delete guard;
	    return denied ? DB_BATCH_READ_ONLY : DB_BATCH_OK;
	}
	prev = guard;
    }
    return DB_BATCH_INVALID;
}

int
db_read_scope_active(const db_i *db)
{
    return restricted(db, false);
}

int
db_write_allowed(const db_i *db)
{
    return db && db->i && !db->dbi_read_only && !db_read_scope_active(db);
}

int
db_read_scope_block_write(const db_i *db)
{
    return restricted(db, true);
}

int
db_revision_view_active(const db_i *view)
{
    return view && view->i && db_revision_source(view);
}

/* A command view only borrows offsets. Even same-size replacements must
 * allocate storage, and deletes must never mark the source offset free. */
int
db_revision_detach(db_i *view, directory *dp)
{
    if (dp->d_flags & RT_DIR_INMEM || !db_revision_source(view) || dp->d_addr == RT_DIR_PHONY_ADDR)
	return 0;
    dp->d_addr = RT_DIR_PHONY_ADDR;
    dp->d_len = 0;
    return 1;
}

db_batch_status
db_revision_view_open(db_i *source, db_i **out, bu_vls *why)
{
    if (!out)
	return DB_BATCH_INVALID;
    *out = nullptr;
    bool fork = db_revision_view_active(source);
    auto root = fork ? db_revision_source(source) : source;
    if (!revision_get(root))
	return DB_BATCH_UNSUPPORTED;
    db_stamp stamp{};
    if (fork)
	stamp = source->i->batch_observers->origin;
    else if (db_stamp_get(root, &stamp) != DB_BATCH_OK)
	return DB_BATCH_INVALID;
    auto status = current(root, stamp, why);
    if (status != DB_BATCH_OK)
	return status;
    try {
	std::unique_ptr<db_i, decltype(&db_close)> view(db_open_inmem_ex(
		    db_uses_instance_specifiers(source) ? DB_OPEN_INMEM_COMB_INSTANCES : DB_OPEN_INMEM_DEFAULT), db_close);
	if (!view)
	    return DB_BATCH_LIMIT;
	auto &state = view->i->batch_observers;
	if (!state)
	    state = new db_batch_observers;
	auto parent = fork ? &source->i->batch_observers->view_writer : nullptr;
	status = claim_writer(root, parent, state->view_writer.owner, why);
	if (status != DB_BATCH_OK)
	    return status;
	state->active = state->view_writer.owner;
	state->source = root;
	state->origin = stamp;
	directory *dp;
	FOR_ALL_DIRECTORY_START(dp, source) {
	    /* A sibling view borrows unchanged offsets directly from the root.
	     * Detached bytes belong to the parent and must survive its close. */
	    bool detached = dp->d_flags & RT_DIR_INMEM;
	    if (!valid_storage(detached ? source : root, dp))
		return DB_BATCH_INVALID;
	    auto row = db_diradd(view.get(), dp->d_namep, detached ? RT_DIR_PHONY_ADDR : dp->d_addr,
		    dp->d_len, dp->d_flags & ~RT_DIR_INMEM, &dp->d_minor_type);
	    if (!row)
		return DB_BATCH_INVALID;
	    if (detached) {
		bu_external record = BU_EXTERNAL_INIT_ZERO;
		if (db_get_external(&record, dp, source))
		    return DB_BATCH_IO;
		row->d_un.ptr = record.ext_buf;
		row->d_len = record.ext_nbytes;
		row->d_flags |= RT_DIR_INMEM;
	    }
	    row->d_major_type = dp->d_major_type;
	    row->d_nref = dp->d_nref;
	} FOR_ALL_DIRECTORY_END;
	bu_external ext = BU_EXTERNAL_INIT_ZERO;
	auto global = _db_lookup_exact(source, DB5_GLOBAL_OBJECT_NAME);
	if (!global || db_get_external(&ext, global, source))
	    return DB_BATCH_IO;
	db5_raw_internal raw;
	bool ok = batch_frame(&ext, DB5_GLOBAL_OBJECT_NAME, raw, true) && revision_load_metadata(view.get(), raw);
	bu_free_external(&ext);
	if (!ok)
	    return DB_BATCH_INVALID;
	*out = view.release();
	return DB_BATCH_OK;
    } catch (...) {
	return DB_BATCH_LIMIT;
    }
}

db_batch_status
db_revision_view_merge(db_i *source, const char *path, size_t count,
	const char * const *outputs, db_i **out, bu_vls *why)
{
    if (!out)
	return DB_BATCH_INVALID;
    *out = nullptr;
    if (!db_revision_view_active(source) || !count || !outputs || !path)
	return DB_BATCH_INVALID;
    try {
	std::unordered_map<std::string, bool> expected;
	for (size_t i = 0; i < count; ++i) {
	    if (!outputs[i] || !*outputs[i] || BU_STR_EQUAL(outputs[i], DB5_GLOBAL_OBJECT_NAME) ||
		    !expected.emplace(outputs[i], false).second)
		return problem(why, DB_BATCH_INVALID, "Invalid worker output list");
	}
	db_i *raw = nullptr;
	auto status = db5_open_stream(path, &raw);
	if (status != DB_BATCH_OK)
	    return problem(why, status, "Cannot read worker database");
	std::unique_ptr<db_i, decltype(&db_close)> result(raw, db_close);
	/* A missing input might mean a truncated file. Require explicit
	 * deletions through GED after merge, never infer one from absence. */
	directory *dp;
	FOR_ALL_DIRECTORY_START(dp, source) {
	    if (!_db_lookup_exact(result.get(), dp->d_namep))
		return problem(why, DB_BATCH_INVALID, "Worker removed an input record");
	} FOR_ALL_DIRECTORY_END;
	status = db_revision_view_open(source, &raw, why);
	if (status != DB_BATCH_OK)
	    return status;
	std::unique_ptr<db_i, decltype(&db_close)> fork(raw, db_close);
	FOR_ALL_DIRECTORY_START(dp, result.get()) {
	    const char *name = dp->d_namep;
	    auto old = _db_lookup_exact(fork.get(), name);
	    int equal = 0;
	    if (old && db5_records_equal(source, result.get(), name, &equal) != DB_BATCH_OK)
		return DB_BATCH_IO;
	    if (equal)
		continue;
	    auto item = expected.find(name);
	    if (item == expected.end())
		return problem(why, DB_BATCH_INVALID, "Worker changed an undeclared record");
	    bu_external ext = BU_EXTERNAL_INIT_ZERO;
	    if (db_get_external(&ext, dp, result.get()) < 0)
		return DB_BATCH_IO;
	    db5_raw_internal record;
	    if (!batch_frame(&ext, name, record, true) ||
		    (old && db_dirdelete(fork.get(), old) < 0)) {
		bu_free_external(&ext);
		return problem(why, DB_BATCH_INVALID, "Invalid worker record");
	    }
	    int inmem = 1;
	    auto row = db5_diradd(fork.get(), &record, 0, &inmem);
	    if (!row) {
		bu_free_external(&ext);
		return DB_BATCH_INVALID;
	    }
	    row->d_un.ptr = ext.ext_buf;
	    item->second = true;
	    if (checkpoint(db_revision_source(source)))
		return DB_BATCH_LIMIT;
	} FOR_ALL_DIRECTORY_END;
	for (const auto &item : expected)
	    if (!item.second)
		return problem(why, DB_BATCH_INVALID, "Missing or unchanged worker output");
	if (db_update_nref_checked(fork.get()) < 0)
	    return problem(why, DB_BATCH_INVALID, "Invalid worker combination");
	*out = fork.release();
	return DB_BATCH_OK;
    } catch (...) {
	return DB_BATCH_LIMIT;
    }
}

db_batch_status
db_revision_view_prepare(db_i *view, db_batch **out, bu_vls *why)
{
    if (!out || !view)
	return DB_BATCH_INVALID;
    *out = nullptr;
    auto db = db_revision_source(view);
    if (!db)
	return DB_BATCH_UNSUPPORTED;
    db_batch *raw = nullptr;
    db_batch_options opts{sizeof(opts), DB_BATCH_RESTORE, SIZE_MAX};
    auto state = view->i->batch_observers;
    auto status = db_revision_begin_owned(db, &state->view_writer, state->origin, &opts, &raw, why);
    if (status != DB_BATCH_OK)
	return status;
    std::unique_ptr<db_batch, decltype(&db_batch_free)> batch(raw, db_batch_free);
    directory *dp;
    FOR_ALL_DIRECTORY_START(dp, view) {
	const char *name = dp->d_namep;
	auto old = _db_lookup_exact(db, name);
	if (!(dp->d_flags & RT_DIR_INMEM)) {
	    if (!old || old->d_addr != dp->d_addr || old->d_len != dp->d_len)
		return problem(why, DB_BATCH_INVALID, "Unwritten command record");
	    continue;
	}
	if (!dp->d_un.ptr || !dp->d_len)
	    return DB_BATCH_INVALID;
	bu_external ext = BU_EXTERNAL_INIT_ZERO;
	ext.ext_buf = static_cast<uint8_t *>(dp->d_un.ptr);
	ext.ext_nbytes = dp->d_len;
	if (old && old->d_len == dp->d_len) {
	    bu_external prior = BU_EXTERNAL_INIT_ZERO;
	    if (db_get_external(&prior, old, db))
		return DB_BATCH_IO;
	    bool same = !memcmp(prior.ext_buf, ext.ext_buf, ext.ext_nbytes);
	    bu_free_external(&prior);
	    if (same)
		continue;
	}
	status = db_batch_stage(raw, old ? DB_BATCH_REPLACE : DB_BATCH_ADD, name, &ext, why);
	if (status != DB_BATCH_OK)
	    return status;
    } FOR_ALL_DIRECTORY_END;
    FOR_ALL_DIRECTORY_START(dp, db) {
	if (_db_lookup_exact(view, dp->d_namep))
	    continue;
	status = db_batch_stage(raw, DB_BATCH_REMOVE, dp->d_namep, nullptr, why);
	if (status != DB_BATCH_OK)
	    return status;
    } FOR_ALL_DIRECTORY_END;
    if (!raw->writes.empty())
	*out = batch.release();
    return DB_BATCH_OK;
}

const db_receipt *
db_revision_preview(const db_batch *b)
{
    return b && !b->finished && revision_get(b->db) ? b->receipt.get() : nullptr;
}

struct prepared {
    bool metadata = false;
    db_i *db;
    db_i *view;
    std::vector<patch> changes;
    std::vector<b_off_t> addresses;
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
		if (published && (p.live->d_flags & RT_DIR_INMEM))
		    bu_free(p.live->d_un.ptr, "removed record");
		RT_DIR_FREE_NAMEP(p.live);
		p.live->d_forw = db->i->dbi_directory_hd;
		db->i->dbi_directory_hd = p.live;
	    }
	}
	for (auto dp : borrowed)
	    dp->d_un.ptr = nullptr;
	if (view) {
	    view->i->dbi_fp = nullptr;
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

    /* A stable namespace lets us resolve old and new combination leaves
     * against the same directory. A full notification cycle, a submodel
     * path, or a reference-bearing primitive needs the complete graph. */
    bool incremental = false;
    std::unordered_map<directory *, long> next_counts;
    long direction = 0;

    bool stable_names(db_batch *b)
    {
	if (!revision_get(db) || b->inverse || !refs.empty() || db->i->batch_observers->submodels)
	    return false;
	for (auto &r : b->receipt->records) {
	    if (r.change.op != DB_BATCH_REPLACE)
		return false;
	    auto dp = _db_lookup_exact(db, r.name.c_str());
	    db5_raw_internal raw;
	    if (!dp || !batch_frame(&r.after, r.name.c_str(), raw, b->exact) ||
		    dp->d_major_type != raw.major_type || dp->d_minor_type != raw.minor_type)
		return false;
	    if (dp->d_major_type == DB5_MAJORTYPE_BRLCAD &&
		    (dp->d_minor_type == ID_EXTRUDE || dp->d_minor_type == ID_REVOLVE ||
		     dp->d_minor_type == ID_DSP || dp->d_minor_type == ID_SUBMODEL))
		return false;
	}
	return true;
    }

    static void leaf(db_i *, rt_comb_internal *, union tree *node,
	    void *data, void *, void *, void *)
    {
	auto &self = *static_cast<prepared *>(data);
	auto child = db_lookup(self.db, node->tr_l.tl_name, LOOKUP_QUIET);
	if (!child || self.failed)
	    return;
	try {
	    auto &count = self.next_counts.emplace(child, child->d_nref).first->second;
	    if ((self.direction < 0 && !count) || (self.direction > 0 && count == LONG_MAX))
		self.failed = true;
	    else
		count += self.direction;
	} catch (...) {
	    self.failed = true;
	}
    }

    bool count_comb(db_i *source, directory *dp, long sign)
    {
	if (!(dp->d_flags & RT_DIR_COMB))
	    return true;
	rt_db_internal ip;
	RT_DB_INTERNAL_INIT(&ip);
	if (rt_db_get_internal(&ip, dp, source, nullptr) < 0)
	    return false;
	bool ok = ip.idb_type == ID_COMBINATION;
	if (ok) {
	    direction = sign;
	    auto comb = static_cast<rt_comb_internal *>(ip.idb_ptr);
	    db_tree_funcleaf(source, comb, comb->tree, leaf, this, nullptr, nullptr, nullptr);
	}
	rt_db_free_internal(&ip);
	return ok;
    }

    db_batch_status prepare(db_batch *b)
    {
	if (!view)
	    return DB_BATCH_LIMIT;
	view->dbi_local2base = db->dbi_local2base;
	view->dbi_base2local = db->dbi_base2local;
	changes.reserve(b->writes.size());
	view->i->dbi_fp = db->i->dbi_fp;
	view->i->dbi_eof = db->i->dbi_eof;
	if (db->i->batch_observers)
	    subscribers = db->i->batch_observers->list;
	auto &mods = db->i->dbi_changed_clbks;
	auto &counts = db->i->dbi_update_nref_clbks;
	for (size_t i = 0; i < BU_PTBL_LEN(&mods); ++i)
	    changed.push_back(*(dbi_changed_clbk *)BU_PTBL_GET(&mods, i));
	for (size_t i = 0; i < BU_PTBL_LEN(&counts); ++i)
	    refs.push_back(*(dbi_update_nref_clbk *)BU_PTBL_GET(&counts, i));

	if (auto s = revision_get(db)) {
	    addresses.resize(b->writes.size());
	    view->i->batch_observers = new db_batch_observers;
	    view->i->batch_observers->history = s;
	    view->i->batch_observers->borrowed_history = true;
	}
	incremental = stable_names(b);
	if (!incremental) {
	    /* The private directory borrows unchanged records.  Only modified
	     * objects need new payload storage.  u_data maps back to the final
	     * live directory entries, including unpublished additions. */
	    directory *dp;
	    FOR_ALL_DIRECTORY_START(dp, db) {
		if (b->writes.count(dp->d_namep))
		    continue;
		if (!valid_storage(db, dp))
		    return DB_BATCH_INVALID;
		auto copy = db_diradd(view, dp->d_namep, 0, dp->d_len, dp->d_flags, &dp->d_minor_type);
		if (!copy)
		    return DB_BATCH_INVALID;
		borrowed.push_back(copy);
		copy->d_major_type = dp->d_major_type;
		copy->d_flags = dp->d_flags;
		copy->d_un = dp->d_un;
		copy->u_data = dp;
	    } FOR_ALL_DIRECTORY_END;
	}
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
	    if (!b->inverse && !b->exact && db5_update_mtime(&r.after, db) < 0)
		return DB_BATCH_IO;
	    b->remaining += original;
	    if (r.after.ext_nbytes > b->remaining || checkpoint(db))
		return DB_BATCH_LIMIT;
	    b->remaining -= r.after.ext_nbytes;
	    db5_raw_internal raw;
	    if (!batch_frame(&r.after, r.name.c_str(), raw, b->exact))
		return DB_BATCH_INVALID;
	    if (revision_get(db) && r.name == DB5_GLOBAL_OBJECT_NAME) {
		if (!revision_load_metadata(view, raw))
		    return DB_BATCH_INVALID;
		metadata = true;
	    }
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

	if (incremental) {
	    for (auto &p : changes) {
		if (!count_comb(db, p.live, -1) || !count_comb(view, p.pending, 1))
		    return DB_BATCH_INVALID;
	    }
	    return failed || checkpoint(db) ? DB_BATCH_LIMIT : DB_BATCH_OK;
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
	size_t index = 0;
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
		if (revision_get(db))
		    live->d_addr = addresses[index];
		else if (!db->i->dbi_fp)
		    std::swap(live->d_un.ptr, p.pending->d_un.ptr);
		live->d_len = p.pending->d_len;
		live->d_flags = p.pending->d_flags;
		if (db->i->dbi_fp)
		    live->d_flags &= ~RT_DIR_INMEM;
		live->d_major_type = p.pending->d_major_type;
		live->d_minor_type = p.pending->d_minor_type;
	    }
	    ++index;
	    db_timestamp_cache_invalidate(db, live);
	}
	if (incremental) {
	    for (const auto &row : next_counts)
		row.first->d_nref = row.second;
	} else {
	    directory *dp;
	    FOR_ALL_DIRECTORY_START(dp, view) {
		static_cast<directory *>(dp->u_data)->d_nref = dp->d_nref;
	    } FOR_ALL_DIRECTORY_END;
	    if (revision_get(db))
		revision_refresh(db);
	}
	if (metadata) {
	    std::swap(db->dbi_title, view->dbi_title);
	    std::swap(db->dbi_local2base, view->dbi_local2base);
	    std::swap(db->dbi_base2local, view->dbi_base2local);
	    std::swap(db->i->material_head, view->i->material_head);
	    std::swap(db->i->dbi_store_mtime, view->i->dbi_store_mtime);
	}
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
    if (db_read_scope_block_write(b->db))
	return DB_BATCH_READ_ONLY;
    /* Hold ownership through callbacks, then release even if publication
     * fails and the caller retains the now-consumed batch. */
    writer_slot publishing;
    publishing.owner = std::move(b->writer.owner);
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
	disk_image image;
	if (status == DB_BATCH_OK && disk_enabled(b->db) && !image.install(b->db, next.view))
	    status = DB_BATCH_IO;
	if (status == DB_BATCH_OK && revision_get(b->db))
	    status = revision_publish(b->db, b->receipt.get(), next.addresses.data());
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
    if (db_read_scope_block_write(b->db))
	return DB_BATCH_READ_ONLY;
    b->finished = true;
    auto status = current(b->db, b->expected, why);
    if (status != DB_BATCH_OK)
	return status;
    if (r->stamp.session != b->expected.session)
	return DB_BATCH_STALE;
    b->inverse = true;
    b->receipt->exact = b->exact = r->exact;
    for (auto it = r->records.rbegin(); it != r->records.rend(); ++it) {
	auto &c = it->change;
	auto dp = _db_lookup_exact(b->db, c.name);
	bool matches = !dp && !c.after;
	if (dp && c.after && dp->d_len == c.after->ext_nbytes) {
	    bu_external ext = BU_EXTERNAL_INIT_ZERO;
	    if (db_get_external(&ext, dp, b->db) < 0)
		return DB_BATCH_IO;
	    matches = !memcmp(ext.ext_buf, c.after->ext_buf, dp->d_len);
	    bu_free_external(&ext);
	}
	if (!matches)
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
