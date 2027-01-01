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
#include <cstdio>
#include <cstring>
#include <map>
#include <limits>
#include <deque>
#include <memory>
#include <set>
#include <string>
#include <vector>
#ifdef _WIN32
#  include <io.h>
#  include <share.h>
#else
#  include <fcntl.h>
#  include <sys/file.h>
#  include <unistd.h>
#endif

#include "bu/hash.h"
#include "bu/path.h"
#include "raytrace.h"
#include "rt/db_batch.h"
#include "librt_private.h"
#include "db_revision_private.h"

namespace {
using Bytes = std::vector<unsigned char>;
using File = std::unique_ptr<FILE, decltype(&fclose)>;
constexpr size_t word = sizeof(uint64_t);
constexpr size_t block_size = 64 * 1024;
constexpr uint64_t no_move = UINT64_MAX;
constexpr unsigned char signature[] = {'B','R','L','R','E','V',1,0};

struct Location {
    b_off_t offset = 0;
    size_t length = 0; // zero is a tombstone
    bool baseline = false;
};

struct Commit {
    uint64_t depth = 0;
    uint64_t chain_bytes = 0;
    b_off_t frame = 0;
    uint64_t parent = 0;
    std::map<std::string, Location> records;
};

void
encode(Bytes &bytes, uint64_t value)
{
    for (size_t i = 0; i < word; ++i) {
	bytes.push_back((unsigned char)value);
	value >>= 8;
    }
}

uint64_t
decode(const unsigned char *p)
{
    uint64_t value = 0;
    for (size_t i = word; i; --i)
	value = (value << 8) | p[i-1];
    return value;
}

bool
sync_file(FILE *fp)
{
    if (fflush(fp))
	return false;
#ifdef _WIN32
    return _commit(_fileno(fp)) == 0;
#else
    return fsync(fileno(fp)) == 0;
#endif
}

/* A file sync alone need not persist a newly created directory entry. */
bool
sync_parent(const char *path)
{
#ifdef _WIN32
    /* Windows uses _commit on the file handle. */
    (void)path;
    return true;
#else
    char *parent = bu_path_dirname(path);
    if (!parent)
	return false;
    int fd = open(parent, O_RDONLY);
    bu_free(parent, "journal parent");
    if (fd < 0)
	return false;
    bool ok = !fsync(fd);
    return !close(fd) && ok;
#endif
}

bool
rollback(FILE *fp, b_off_t start)
{
    clearerr(fp);
#ifdef _WIN32
    if (_chsize_s(_fileno(fp), start))
#else
    if (ftruncate(fileno(fp), start))
#endif
	return false;
    return !bu_fseek(fp, start, SEEK_SET) && sync_file(fp);
}

bool
fingerprint(FILE *fp, Bytes &header)
{
    unsigned char chunk[block_size];
    std::unique_ptr<bu_data_hash_state, decltype(&bu_data_hash_destroy)>
	hash(bu_data_hash_create(), bu_data_hash_destroy);
    if (bu_fseek(fp, 0, SEEK_SET))
	return false;
    size_t n;
    while ((n = fread(chunk, 1, sizeof(chunk), fp)) != 0)
	bu_data_hash_update(hash.get(), chunk, n);
    auto length = bu_ftell(fp);
    if (length < 0 || ferror(fp))
	return false;
    header.assign(signature, signature + sizeof(signature));
    encode(header, (uint64_t)length);
    encode(header, bu_data_hash_val(hash.get()));
    return true;
}

bool
fail_point(db_i *db)
{
    if (!db)
	return false;
    auto &n = db->i->batch_fail_after;
    return n && !--n;
}

bool
write_frame(db_i *db, FILE *fp, const Bytes &body)
{
    Bytes prefix;
    encode(prefix, body.size());
    encode(prefix, bu_data_hash(body.data(), body.size()));
    if (fwrite(prefix.data(), 1, prefix.size(), fp) != prefix.size() || fail_point(db))
	return false;
    /* Exercise short writes without changing the normal I/O pattern. */
    size_t n = fail_point(db) ? body.size()/2 : body.size();
    return fwrite(body.data(), 1, n, fp) == body.size() && !fail_point(db);
}
}

struct revision_state {
    File log{nullptr, fclose};
    File mirror{nullptr, fclose};
    std::string path;
    Bytes header;

    db_batch_status open_log(const char *journal, const char *mode)
    {
	path = journal;
#ifdef _WIN32
	log.reset(_fsopen(journal, mode, _SH_DENYWR));
#else
	log.reset(fopen(journal, mode));
	if (log && flock(fileno(log.get()), LOCK_EX | LOCK_NB))
	    return DB_BATCH_BUSY;
#endif
	if (!log || setvbuf(log.get(), nullptr, _IONBF, 0))
	    return DB_BATCH_IO;
	return DB_BATCH_OK;
    }

    b_off_t end = 0;
    uint64_t head = 0;
    uint64_t moving = no_move;
    const std::map<std::string, Location> *destination = nullptr;
    bool loading = true;
    bool failed = false;
    std::deque<Commit> history{1};
    std::map<std::string, Location> original;

    /* Header: format signature, baseline length and fingerprint. Each
     * following frame has a length, checksum and payload. The payload
     * starts with a parent ID and row count. A zero-row frame is a head
     * move. All integers are little-endian 64-bit values. */
    db_batch_status append(db_i *db, const Bytes &body)
    {
	if (failed)
	    return DB_BATCH_RECOVERY_REQUIRED;
	auto fp = log.get();
	if (bu_fseek(fp, 0, SEEK_END) || bu_ftell(fp) != end)
	    return DB_BATCH_STALE;
	auto second = mirror.get();
	if (second && (bu_fseek(second, 0, SEEK_END) || bu_ftell(second) != end))
	    return DB_BATCH_STALE;
	/* Keep the primary authoritative until it is flushed. A failure
	 * writing the recovery copy rolls both files back to the same end. */
	bool primary_ok = write_frame(db, fp, body) && sync_file(fp) && !fail_point(db);
	if (!primary_ok || (second && (!write_frame(db, second, body) ||
		!sync_file(second) || fail_point(db)))) {
	    bool restored = !primary_ok || !second || rollback(second, end);
	    if (!rollback(fp, end) || !restored) {
		failed = true;
		return DB_BATCH_RECOVERY_REQUIRED;
	    }
	    return DB_BATCH_IO;
	}
	end += (b_off_t)(2*word + body.size());
	return DB_BATCH_OK;
    }

    void remember(db_i *db, const std::string &name)
    {
	if (original.count(name))
	    return;
	auto dp = _db_lookup_exact(db, name.c_str());
	original.emplace(name, dp ? Location{dp->d_addr, dp->d_len, true} : Location{});
    }

    void add(Commit &&commit, size_t body_size)
    {
	const auto &parent = history[(size_t)commit.parent];
	commit.depth = parent.depth + 1;
	commit.chain_bytes = parent.chain_bytes + 2*word + body_size;
	history.push_back(std::move(commit));
    }

    bool parse(db_i *db, const Bytes &body)
    {
	if (body.size() < 2*word)
	    return false;
	Commit commit;
	commit.frame = end;
	commit.parent = decode(body.data());
	if (commit.parent >= history.size())
	    return false;
	uint64_t count = decode(body.data()+word);
	size_t pos = 2*word;
	if (!count) {
	    head = commit.parent;
	    return pos == body.size();
	}
	if (commit.parent != head)
	    return false;
	while (count--) {
	    if (body.size()-pos < 2*word)
		return false;
	    uint64_t n = decode(body.data()+pos);
	    uint64_t length = decode(body.data()+pos+word);
	    pos += 2*word;
	    if (!n || n > body.size()-pos || memchr(body.data()+pos, 0, (size_t)n))
		return false;
	    std::string name((const char *)body.data()+pos, (size_t)n);
	    pos += (size_t)n;
	    if (length > body.size()-pos || (!length && name == DB5_GLOBAL_OBJECT_NAME))
		return false;
	    if (db)
		remember(db, name);
	    else
		original.try_emplace(name);
	    auto offset = end + (b_off_t)(2*word + pos);
	    if (!commit.records.emplace(name, Location{offset, (size_t)length, false}).second)
		return false;
	    pos += (size_t)length;
	}
	if (pos != body.size())
	    return false;
	add(std::move(commit), body.size());
	head = history.size()-1;
	return true;
    }

    db_batch_status load(db_i *db, uint64_t *omitted, bool salvage = false)
    {
	FILE *fp = log.get();
	if ((db && !fingerprint(db->i->dbi_fp, header)) || bu_fseek(fp, 0, SEEK_END))
	    return DB_BATCH_IO;
	auto length = bu_ftell(fp);
	if (length < 0 || bu_fseek(fp, 0, SEEK_SET))
	    return DB_BATCH_IO;
	end = (b_off_t)header.size();
	if (!length && !omitted)
	    return fwrite(header.data(), 1, header.size(), fp) == header.size() &&
		sync_file(fp) && sync_parent(path.c_str()) ? DB_BATCH_OK : DB_BATCH_IO;
	Bytes actual(header.size());
	if (fread(actual.data(), 1, actual.size(), fp) != actual.size())
	    return DB_BATCH_RECOVERY_REQUIRED;
	if (actual != header)
	    return DB_BATCH_CONFLICT;
	while (end < length) {
	    unsigned char prefix[2*word];
	    auto remaining = (uint64_t)(length-end);
	    if (omitted && remaining < sizeof(prefix)) {
		*omitted = remaining;
		break;
	    }
	    if (fread(prefix, 1, sizeof(prefix), fp) != sizeof(prefix))
		return DB_BATCH_RECOVERY_REQUIRED;
	    uint64_t n = decode(prefix);
	    if (omitted && n >= 2*word && n > remaining-sizeof(prefix)) {
		*omitted = remaining;
		break;
	    }
	    if (n < 2*word || n > SIZE_MAX || n > remaining-sizeof(prefix))
		return DB_BATCH_RECOVERY_REQUIRED;
	    Bytes body((size_t)n);
	    if (fread(body.data(), 1, body.size(), fp) != body.size())
		return DB_BATCH_IO;
	    if (decode(prefix+word) != bu_data_hash(body.data(), body.size())) {
		if (!salvage || !omitted)
		    return DB_BATCH_RECOVERY_REQUIRED;
		*omitted = remaining;
		break;
	    }
	    if (!parse(db, body))
		return DB_BATCH_RECOVERY_REQUIRED;
	    end += (b_off_t)(sizeof(prefix)+n);
	}
	return DB_BATCH_OK;
    }
};

/* Offsets below EOF always belong to the unchanged baseline. A private
 * preparation directory borrows the same journal for unchanged records. */
int
db_revision_read(const db_i *db, void *data, size_t count, b_off_t offset)
{
    auto s = revision_get(db);
    if (!s)
	return 1;
    if (offset < 0 || offset > s->end || count > (uint64_t)(s->end-offset))
	return -1;
    auto fp = s->log.get();
    bu_semaphore_acquire(BU_SEM_SYSCALL);
    bool ok = !bu_fseek(fp, offset, SEEK_SET) && fread(data, 1, count, fp) == count;
    bu_semaphore_release(BU_SEM_SYSCALL);
    return ok ? 0 : -1;
}

void
revision_destroy(revision_state *state)
{
    delete state;
}

int
db_revision_active(const db_i *db)
{
    return revision_get(db) != nullptr;
}

db_batch_status
db_revision_info(const db_i *db, uint64_t *head, uint64_t *latest)
{
    auto s = revision_get(db);
    if (!s || !head || !latest)
	return DB_BATCH_INVALID;
    *head = s->head;
    *latest = s->history.size()-1;
    return DB_BATCH_OK;
}

db_batch_status
db_revision_parent(const db_i *db, uint64_t id, uint64_t *parent)
{
    auto s = revision_get(db);
    if (!s || !parent || !id || id >= s->history.size())
	return DB_BATCH_INVALID;
    *parent = s->history[(size_t)id].parent;
    return DB_BATCH_OK;
}

/* Called only after preparing the entire new directory and reference
 * graph. Allocate the index entry before the last fallible I/O step. */
db_batch_status
revision_publish(db_i *db, const db_receipt *receipt, b_off_t *addresses)
{
    auto s = revision_get(db);
    const auto base = db->i->dbi_eof;
    const auto room = (std::numeric_limits<b_off_t>::max)() - base;
    if (s->end > room)
	return DB_BATCH_LIMIT;
    Bytes body;
    if (s->moving != no_move) {
	for (size_t i = 0; receipt && i < db_receipt_count(receipt); ++i) {
	    const auto &loc = s->destination->at(db_receipt_at(receipt, i)->name);
	    addresses[i] = loc.baseline ? loc.offset : base + loc.offset;
	}
	encode(body, s->moving);
	encode(body, 0);
	auto status = s->append(db, body);
	if (status == DB_BATCH_OK)
	    s->head = s->moving;
	return status;
    }

    Commit commit;
    commit.frame = s->end;
    commit.parent = s->head;
    encode(body, commit.parent);
    encode(body, db_receipt_count(receipt));
    for (size_t i = 0; i < db_receipt_count(receipt); ++i) {
	auto c = db_receipt_at(receipt, i);
	s->remember(db, c->name);
	size_t n = std::strlen(c->name);
	size_t len = c->after ? c->after->ext_nbytes : 0;
	encode(body, n);
	encode(body, len);
	body.insert(body.end(), c->name, c->name+n);
	if ((uint64_t)(room-s->end) < 2*word + body.size() + len)
	    return DB_BATCH_LIMIT;
	auto offset = s->end + (b_off_t)(2*word + body.size());
	addresses[i] = base + offset;
	commit.records.emplace(c->name, Location{offset, len, false});
	if (len)
	    body.insert(body.end(), c->after->ext_buf, c->after->ext_buf+len);
    }
    s->add(std::move(commit), body.size());
    struct Pending {
	revision_state *state;
	~Pending() { if (state) state->history.pop_back(); }
    } pending{s};
    auto status = s->append(db, body);
    if (status == DB_BATCH_OK) {
	pending.state = nullptr;
	s->head = s->history.size()-1;
    }
    return status;
}

db_batch_status
db_revision_checkout(db_i *db, db_stamp stamp, uint64_t target, bu_vls *why)
{
    return db_revision_checkout_owned(db, nullptr, stamp, target, why);
}

db_batch_status
db_revision_checkout_owned(db_i *db, const db_revision_writer *writer, db_stamp stamp,
	uint64_t target, bu_vls *why)
{
    auto s = revision_get(db);
    if (!s || target >= s->history.size())
	return DB_BATCH_INVALID;
    db_batch_options opts{sizeof(opts), DB_BATCH_RESTORE, SIZE_MAX};
    db_batch *raw = nullptr;
    auto status = db_revision_begin_owned(db, writer, stamp, &opts, &raw, why);
    if (status != DB_BATCH_OK)
	return status;
    std::unique_ptr<db_batch, decltype(&db_batch_free)> batch(raw, db_batch_free);
    if (s->head == target)
	return DB_BATCH_OK;
    try {
	/* IDs increase along every branch. Walk only the divergent suffixes,
	 * then find the nearest inherited value for each unresolved name. */
	std::set<std::string> names;
	std::map<std::string, Location> desired;
	auto from = s->head;
	auto to = target;
	while (from != to) {
	    bool returning = from > to;
	    auto &id = returning ? from : to;
	    const auto &commit = s->history[(size_t)id];
	    for (const auto &row : commit.records) {
		if (returning)
		    names.insert(row.first);
		else
		    desired.insert(row);
	    }
	    id = commit.parent;
	}
	for (const auto &name : names) {
	    if (desired.count(name))
		continue;
	    Location inherited = s->original.at(name);
	    for (auto id = to; id; id = s->history[(size_t)id].parent) {
		const auto &rows = s->history[(size_t)id].records;
		auto found = rows.find(name);
		if (found != rows.end()) {
		    inherited = found->second;
		    break;
		}
	    }
	    desired.emplace(name, inherited);
	}

	bool staged = false;
	for (const auto &row : desired) {
	    const char *name = row.first.c_str();
	    auto dp = _db_lookup_exact(db, name);
	    const auto &loc = row.second;
	    if (!loc.length && !dp)
		continue;
	    auto op = loc.length ? (dp ? DB_BATCH_REPLACE : DB_BATCH_ADD) : DB_BATCH_REMOVE;
	    Bytes data(loc.length);
	    bu_external ext = BU_EXTERNAL_INIT_ZERO;
	    if (loc.length) {
		FILE *fp = loc.baseline ? db->i->dbi_fp : s->log.get();
		if (bu_fseek(fp, loc.offset, SEEK_SET) ||
		    fread(data.data(), 1, loc.length, fp) != loc.length)
		    return DB_BATCH_IO;
		ext.ext_nbytes = loc.length;
		ext.ext_buf = data.data();
	    }
	    /* During open the directory is still private. Install offsets
	     * one object at a time without building a history-sized receipt. */
	    if (s->loading) {
		if (dp && db_dirdelete(db, dp))
		    return DB_BATCH_INVALID;
		if (loc.length) {
		    db5_raw_internal record;
		    if (!batch_frame(&ext, name, record, true) ||
			(BU_STR_EQUAL(name, DB5_GLOBAL_OBJECT_NAME) && !revision_load_metadata(db, record)) ||
			    !db5_diradd(db, &record, db->i->dbi_eof + loc.offset, nullptr))
			return DB_BATCH_RECOVERY_REQUIRED;
		}
		continue;
	    }
	    status = db_batch_stage(raw, op, name, loc.length ? &ext : nullptr, why);
	    if (status != DB_BATCH_OK)
		return status;
	    staged = true;
	}
	if (s->loading)
	    return DB_BATCH_OK;
	s->destination = &desired;
	s->moving = target;
	struct Reset {
	    revision_state *s;
	    ~Reset() { s->moving = no_move; s->destination = nullptr; }
	} reset{s};
	if (!staged) {
	    status = revision_publish(db, nullptr, nullptr);
	    if (status == DB_BATCH_OK)
		++db->i->batch_revision;
	    return status;
	}
	db_receipt *receipt = nullptr;
	status = db_batch_commit(raw, &receipt, why);
	db_receipt_free(receipt);
	return status;
    } catch (...) {
	return DB_BATCH_LIMIT;
    }
}

db_batch_status
db5_open_stream(const char *baseline, db_i **out)
{
    if (!out)
	return DB_BATCH_INVALID;
    *out = nullptr;
    if (!baseline || !*baseline)
	return DB_BATCH_INVALID;
    try {
	/* A private directory must not reuse db_open's shared read-only
	 * mapping. Never open the baseline with write permission. */
	std::unique_ptr<db_i, decltype(&db_close)> db(db_open_inmem(), db_close);
	if (!db)
	    return DB_BATCH_LIMIT;
	db->dbi_read_only = 1;
	db->dbi_filename = bu_file_realpath(baseline, nullptr);
	if (!db->dbi_filename)
	    return DB_BATCH_IO;
	db->dbi_filepath = (char **)bu_calloc(3, sizeof(char *), "revision DB search path");
	db->dbi_filepath[0] = bu_strdup(".");
	db->dbi_filepath[1] = bu_path_dirname(db->dbi_filename);
	db->i->dbi_fp = fopen(baseline, "rb");
	if (!db->i->dbi_fp)
	    return DB_BATCH_IO;
	bu_free(db->dbi_title, "default title");
	db->dbi_title = nullptr;
	if (db_dirbuild(db.get()) < 0 || db_version(db.get()) != 5 || db->i->dbi_eof < 0 || !_db_lookup_exact(db.get(), DB5_GLOBAL_OBJECT_NAME))
	    return DB_BATCH_INVALID;

	*out = db.release();
	return DB_BATCH_OK;
    } catch (...) {
	return DB_BATCH_LIMIT;
    }
}

static bool
record_chunk(const db_i *db, const directory *dp, size_t pos, unsigned char *buf, size_t n)
{
    if (dp->d_flags & RT_DIR_INMEM) {
	if (!dp->d_un.ptr)
	    return false;
	memcpy(buf, static_cast<const unsigned char *>(dp->d_un.ptr)+pos, n);
	return true;
    }
    if (dp->d_addr < 0 || pos > (size_t)((std::numeric_limits<b_off_t>::max)()-dp->d_addr))
	return false;
    return db_read(db, buf, n, dp->d_addr+(b_off_t)pos) == 0;
}

db_batch_status
db5_records_equal(const db_i *left, const db_i *right, const char *name, int *equal)
{
    if (!left || !right || !name || !*name || !equal || db_version(left) != 5 || db_version(right) != 5)
	return DB_BATCH_INVALID;
    *equal = 0;
    auto a = _db_lookup_exact(left, name);
    auto b = _db_lookup_exact(right, name);
    if (!a || !b || !a->d_len || !b->d_len)
	return DB_BATCH_INVALID;
    if (a->d_len != b->d_len)
	return DB_BATCH_OK;
    unsigned char x[block_size], y[block_size];
    for (size_t pos = 0; pos < a->d_len;) {
	size_t n = std::min(block_size, a->d_len-pos);
	if (!record_chunk(left, a, pos, x, n) || !record_chunk(right, b, pos, y, n))
	    return DB_BATCH_IO;
	if (memcmp(x, y, n))
	    return DB_BATCH_OK;
	pos += n;
    }
    *equal = 1;
    return DB_BATCH_OK;
}

static db_batch_status
open_history(const char *baseline, const char *journal, db_i **out, bu_vls *why, uint64_t *omitted, bool salvage = false)
{
    if (!out)
	return DB_BATCH_INVALID;
    *out = nullptr;
    if (!baseline || !*baseline || !journal || !*journal ||
	BU_STR_EQUAL(baseline, journal) || bu_file_same(baseline, journal))
	return DB_BATCH_INVALID;
    try {
	db_i *raw = nullptr;
	auto opened_db = db5_open_stream(baseline, &raw);
	if (opened_db != DB_BATCH_OK)
	    return opened_db;
	std::unique_ptr<db_i, decltype(&db_close)> db(raw, db_close);
	std::unique_ptr<revision_state> owned(new revision_state);
	auto s = owned.get();
	const char *mode = omitted ? "rb" : "a+b";
	auto opened = s->open_log(journal, mode);
	if (opened != DB_BATCH_OK)
	    return opened;
	/* A later maintenance worker opens an independent stream even if
	 * the host has changed its working directory since open. */
	char resolved[MAXPATHLEN] = {};
	if (bu_file_realpath(journal, resolved) && *resolved)
	    s->path = resolved;
	auto status = s->load(db.get(), omitted, salvage);
	if (status != DB_BATCH_OK)
	    return status;
	if (s->end > (std::numeric_limits<b_off_t>::max)() - db->i->dbi_eof)
	    return DB_BATCH_LIMIT;
	revision_attach(db.get(), s);
	owned.release();
	auto target = s->head;
	s->head = 0;
	db_stamp stamp{};
	db_stamp_get(db.get(), &stamp);
	status = db_revision_checkout(db.get(), stamp, target, why);
	if (status != DB_BATCH_OK)
	    return status;
	if (db_update_nref_checked(db.get()) < 0)
	    return DB_BATCH_INVALID;
	revision_refresh(db.get());
	s->head = target;
	s->loading = false;
	*out = db.release();
	return DB_BATCH_OK;
    } catch (...) {
	return DB_BATCH_LIMIT;
    }
}

db_batch_status
db_revision_open(const char *baseline, const char *journal, db_i **out, bu_vls *why)
{
    return open_history(baseline, journal, out, why, nullptr);
}

db_batch_status
db_revision_export(db_i *db, const char *path)
{
    if ((!revision_get(db) && !db_revision_view_active(db)) || !path || !*path)
	return DB_BATCH_INVALID;
    if (db->i->batch_busy)
	return DB_BATCH_BUSY;
    File out(fopen(path, "wbx"), fclose);
    if (!out)
	return DB_BATCH_IO;
    unsigned char header[8];
    bool ok = !db_read(db, header, sizeof(header), 0) &&
	fwrite(header, 1, sizeof(header), out.get()) == sizeof(header);
    unsigned char chunk[block_size];
    directory *dp;
    FOR_ALL_DIRECTORY_START(dp, db) {
	if (!dp->d_len)
	    ok = false;
	for (size_t pos = 0; ok && pos < dp->d_len;) {
	    size_t n = std::min(block_size, dp->d_len-pos);
	    ok = record_chunk(db, dp, pos, chunk, n) && fwrite(chunk, 1, n, out.get()) == n;
	    pos += n;
	}
    } FOR_ALL_DIRECTORY_END;
    ok = ok && sync_file(out.get());
    if (fclose(out.release()) || !ok || !sync_parent(path)) {
	bu_file_delete(path);
	return DB_BATCH_IO;
    }
    return DB_BATCH_OK;
}

/* Keep all maintenance operations out of place. A failed generation
 * must never truncate the user's only working journal. */
namespace {
struct Output {
    const char *path;
    File file;
    explicit Output(const char *name) : path(name), file(fopen(name, "wbx"), fclose) {}
    ~Output()
    {
	if (file) {
	    file.reset();
	    bu_file_delete(path);
	}
    }

    db_batch_status finish()
    {
	if (!sync_file(file.get()))
	    return DB_BATCH_IO;
	if (fclose(file.release()) || !sync_parent(path)) {
	    bu_file_delete(path);
	    return DB_BATCH_IO;
	}
	return DB_BATCH_OK;
    }
};

bool
copy_prefix(FILE *in, FILE *out, b_off_t length)
{
    unsigned char buf[block_size];
    if (bu_fseek(in, 0, SEEK_SET))
	return false;
    while (length > 0) {
	size_t n = (size_t)std::min<b_off_t>(length, sizeof(buf));
	if (fread(buf, 1, n, in) != n || fwrite(buf, 1, n, out) != n)
	    return false;
	length -= n;
    }
    return true;
}
}

db_batch_status
db_revision_mirror(db_i *db, const char *path)
{
    auto s = revision_get(db);
    if (!s || (path && !*path))
	return DB_BATCH_INVALID;
    if (db->i->batch_busy)
	return DB_BATCH_BUSY;
    if (!path) {
	s->mirror.reset();
	return DB_BATCH_OK;
    }
    if (s->failed)
	return DB_BATCH_RECOVERY_REQUIRED;
    try {
	revision_state candidate;
	auto status = candidate.open_log(path, "w+bx");
	if (status != DB_BATCH_OK || fail_point(db) ||
		!copy_prefix(s->log.get(), candidate.log.get(), s->end) ||
		!sync_file(candidate.log.get()) || !sync_parent(path) || fail_point(db)) {
	    if (candidate.log) {
		candidate.log.reset();
		bu_file_delete(path);
	    }
	    return DB_BATCH_IO;
	}
	s->mirror.swap(candidate.log);
	return DB_BATCH_OK;
    } catch (...) {
	return DB_BATCH_LIMIT;
    }
}

static db_batch_status
recover_history(const char *baseline, const char *source, const char *journal, uint64_t *omitted, bool salvage)
{
    if (!omitted || !journal || !*journal)
	return DB_BATCH_INVALID;
    *omitted = 0;
    uint64_t lost = 0;
    db_i *raw = nullptr;
    auto status = open_history(baseline, source, &raw, nullptr, &lost, salvage);
    if (status != DB_BATCH_OK)
	return status;
    std::unique_ptr<db_i, decltype(&db_close)> db(raw, db_close);
    auto s = revision_get(raw);
    Output out(journal);
    if (!out.file || !copy_prefix(s->log.get(), out.file.get(), s->end))
	return DB_BATCH_IO;
    status = out.finish();
    if (status == DB_BATCH_OK)
	*omitted = lost;
    return status;
}

db_batch_status
db_revision_recover(const char *baseline, const char *source, const char *journal, uint64_t *omitted)
{
    return recover_history(baseline, source, journal, omitted, false);
}

db_batch_status
db_revision_salvage(const char *baseline, const char *source, const char *journal, uint64_t *omitted)
{
    return recover_history(baseline, source, journal, omitted, true);
}

db_batch_status
db_revision_checkpoint(db_i *db, const char *baseline, const char *journal)
{
    if (!journal || !*journal)
	return DB_BATCH_INVALID;
    auto status = db_revision_export(db, baseline);
    if (status != DB_BATCH_OK)
	return status;
    try {
	Output out(journal);
	File in(fopen(baseline, "rb"), fclose);
	Bytes header;
	if (!out.file || !in || fail_point(db) || !fingerprint(in.get(), header) ||
		fwrite(header.data(), 1, header.size(), out.file.get()) != header.size() || fail_point(db))
	    status = DB_BATCH_IO;
	else
	    status = out.finish();
    } catch (...) {
	status = DB_BATCH_LIMIT;
    }
    if (status != DB_BATCH_OK)
	bu_file_delete(baseline);
    return status;
}

static db_batch_status
copy_chain(db_i *db, FILE *in, FILE *fp, b_off_t end, const std::vector<b_off_t> &frames)
{
    if (!fp || !copy_prefix(in, fp, sizeof(signature)+2*word) || fail_point(db))
	return DB_BATCH_IO;
    uint64_t parent = 0;
    for (auto it = frames.rbegin(); it != frames.rend(); ++it) {
	unsigned char prefix[2*word];
	if (bu_fseek(in, *it, SEEK_SET) || fread(prefix, 1, sizeof(prefix), in) != sizeof(prefix))
	    return DB_BATCH_IO;
	auto n = decode(prefix);
	if (n < 2*word || n > SIZE_MAX || n > (uint64_t)(end-*it)-sizeof(prefix))
	    return DB_BATCH_RECOVERY_REQUIRED;
	Bytes body((size_t)n);
	if (fread(body.data(), 1, body.size(), in) != body.size())
	    return DB_BATCH_IO;
	if (decode(prefix+word) != bu_data_hash(body.data(), body.size()))
	    return DB_BATCH_RECOVERY_REQUIRED;
	Bytes encoded;
	encode(encoded, parent++);
	std::copy(encoded.begin(), encoded.end(), body.begin());
	if (!write_frame(db, fp, body))
	    return DB_BATCH_IO;
    }
    return DB_BATCH_OK;
}

db_batch_status
db_revision_compact(db_i *db, const char *journal)
{
    auto s = revision_get(db);
    if (!s || !journal || !*journal)
	return DB_BATCH_INVALID;
    if (db_read_scope_block_write(db))
	return DB_BATCH_READ_ONLY;
    if (db->i->batch_busy)
	return DB_BATCH_BUSY;
    if (s->failed)
	return DB_BATCH_RECOVERY_REQUIRED;
    try {
	std::vector<b_off_t> frames;
	for (auto id = s->head; id; id = s->history[(size_t)id].parent)
	    frames.push_back(s->history[(size_t)id].frame);
	Output out(journal);
	auto in = s->log.get();
	auto fp = out.file.get();
	auto status = copy_chain(db, in, fp, s->end, frames);
	if (status != DB_BATCH_OK)
	    return status;
	return out.finish();
    } catch (...) {
	return DB_BATCH_LIMIT;
    }
}

db_batch_status
db_revision_measure(const db_i *db, uint64_t tip, db_revision_usage *usage)
{
    auto s = revision_get(db);
    if (!usage || !s || tip >= s->history.size())
	return DB_BATCH_INVALID;
    const auto &last = s->history[(size_t)tip];
    const auto depth = s->history[(size_t)s->head].depth;
    for (auto id = tip; id != s->head; id = s->history[(size_t)id].parent)
	if (id < s->head || !id)
	    return DB_BATCH_INVALID;
    usage->bytes = (uint64_t)s->end;
    usage->retained_bytes = s->header.size() + last.chain_bytes + (tip == s->head ? 0 : 4*word);
    usage->revisions = s->history.size()-1;
    usage->retained_revisions = last.depth;
    usage->head_depth = depth;
    return DB_BATCH_OK;
}

struct db_revision_pack {
    db_stamp stamp{};
    db_revision_usage usage{};
    File source{nullptr, fclose};
    std::vector<b_off_t> frames;
    revision_state candidate;
    std::map<std::string, Location> active;
    bool ready = false;
    bool owns_file = false;

    ~db_revision_pack()
    {
	if (owns_file) {
	    candidate.log.reset();
	    bu_file_delete(candidate.path.c_str());
	}
    }
};

void
db_revision_pack_free(db_revision_pack *pack)
{
    delete pack;
}

db_batch_status
db_revision_pack_begin(db_i *db, uint64_t tip, const char *journal, db_revision_pack **out)
{
    if (!out)
	return DB_BATCH_INVALID;
    *out = nullptr;
    auto s = revision_get(db);
    if (!s || !journal || !*journal)
	return DB_BATCH_INVALID;
    if (db_read_scope_block_write(db))
	return DB_BATCH_READ_ONLY;
    if (db->i->batch_busy)
	return DB_BATCH_BUSY;
    if (s->failed)
	return DB_BATCH_RECOVERY_REQUIRED;
    try {
	std::unique_ptr<db_revision_pack> plan(new db_revision_pack);
	if (db_revision_measure(db, tip, &plan->usage) != DB_BATCH_OK ||
		db_stamp_get(db, &plan->stamp) != DB_BATCH_OK)
	    return DB_BATCH_INVALID;
	for (auto id = tip; id; id = s->history[(size_t)id].parent)
	    plan->frames.push_back(s->history[(size_t)id].frame);
	plan->source.reset(fopen(s->path.c_str(), "rb"));
	if (!plan->source || fail_point(db))
	    return DB_BATCH_IO;
	plan->candidate.header = s->header;
	auto status = plan->candidate.open_log(journal, "w+bx");
	plan->owns_file = plan->candidate.log != nullptr;
	if (status != DB_BATCH_OK)
	    return status;
	if (fail_point(db))
	    return DB_BATCH_IO;
	*out = plan.release();
	return DB_BATCH_OK;
    } catch (...) {
	return DB_BATCH_LIMIT;
    }
}

db_batch_status
db_revision_pack_run(db_revision_pack *plan)
{
    if (!plan || !plan->source)
	return DB_BATCH_INVALID;
    try {
	auto &next = plan->candidate;
	auto fp = next.log.get();
	auto source = std::move(plan->source);
	auto status = copy_chain(nullptr, source.get(), fp, (b_off_t)plan->usage.bytes, plan->frames);
	if (status != DB_BATCH_OK)
	    return status;
	const auto head = plan->usage.head_depth;
	if (head != plan->frames.size()) {
	    Bytes move;
	    encode(move, head);
	    encode(move, 0);
	    if (!write_frame(nullptr, fp, move))
		return DB_BATCH_IO;
	}
	if (!sync_file(fp) || !sync_parent(next.path.c_str()))
	    return DB_BATCH_IO;

	/* Re-read the completed file without touching the live database.
	 * A single offset per changed name suffices to relocate the head. */
	status = next.load(nullptr, nullptr);
	if (status != DB_BATCH_OK)
	    return status;
	if (next.head != head || next.history.size()-1 != plan->frames.size() ||
		(uint64_t)next.end != plan->usage.retained_bytes)
	    return DB_BATCH_RECOVERY_REQUIRED;
	for (auto id = head; id; --id)
	    plan->active.insert(next.history[(size_t)id].records.begin(), next.history[(size_t)id].records.end());
	plan->ready = true;
	return DB_BATCH_OK;
    } catch (...) {
	return DB_BATCH_LIMIT;
    }
}

db_batch_status
db_revision_pack_install(db_i *db, db_revision_pack *plan)
{
    auto s = revision_get(db);
    db_stamp now{};
    if (!s || !plan || !plan->ready || db_stamp_get(db, &now) != DB_BATCH_OK)
	return DB_BATCH_INVALID;
    if (db_read_scope_block_write(db))
	return DB_BATCH_READ_ONLY;
    if (db->i->batch_busy || db_revision_writer_id(db))
	return DB_BATCH_BUSY;
    if (s->failed)
	return DB_BATCH_RECOVERY_REQUIRED;
    if (now.session != plan->stamp.session || now.revision != plan->stamp.revision ||
	    (uint64_t)s->end != plan->usage.bytes)
	return DB_BATCH_STALE;
    auto &next = plan->candidate;
    for (auto &row : next.original) {
	auto old = s->original.find(row.first);
	if (old == s->original.end())
	    return DB_BATCH_INVALID;
	row.second = old->second;
    }
    try {
	std::vector<std::pair<directory *, b_off_t>> offsets;
	offsets.reserve(plan->active.size());
	for (const auto &row : plan->active) {
	    auto dp = _db_lookup_exact(db, row.first.c_str());
	    const auto &loc = row.second;
	    if (!loc.length && !dp)
		continue;
	    if (!dp || !loc.length || dp->d_len != loc.length || (dp->d_flags & RT_DIR_INMEM))
		return DB_BATCH_INVALID;
	    offsets.emplace_back(dp, db->i->dbi_eof + loc.offset);
	}
	if (fail_point(db))
	    return DB_BATCH_IO;
	/* No fallible work past this point. Preserve directory identity and
	 * invalidate pending batches without emitting geometry changes. */
	for (const auto &row : offsets)
	    row.first->d_addr = row.second;
	s->mirror.reset();
	s->log.swap(next.log);
	s->path.swap(next.path);
	s->history.swap(next.history);
	s->original.swap(next.original);
	s->end = next.end;
	s->head = next.head;
	++db->i->batch_revision;
	plan->owns_file = false;
	plan->ready = false;
	return DB_BATCH_OK;
    } catch (...) {
	return DB_BATCH_LIMIT;
    }
}
