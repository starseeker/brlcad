/*                       D B _ B A T C H . H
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
#ifndef RT_DB_BATCH_H
#define RT_DB_BATCH_H

#include "rt/defines.h"
#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

struct db_i;
struct bu_external;
struct bu_vls;
struct db_batch;
struct db_receipt;

/* Record and directory mutations invalidate previous stamps.
 * Reopening the same path gives it a new session id. */
struct db_stamp {
    uint64_t session;
    uint64_t revision;
};

enum db_batch_status {
    DB_BATCH_OK,
    DB_BATCH_INVALID,
    DB_BATCH_UNSUPPORTED,
    DB_BATCH_BUSY,
    DB_BATCH_READ_ONLY,
    DB_BATCH_STALE,
    DB_BATCH_CONFLICT,
    DB_BATCH_LIMIT,
    DB_BATCH_IO,
    DB_BATCH_RECOVERY_REQUIRED
};

/** A temporary write restriction shared by aliases, revision views and
 * workers using the same database. Keep the database open, serialize
 * entry with writers and join workers before ending the scope. This is
 * a permission check, not a substitute for database synchronization.
 * Each successful begin needs one end. A rejected write marks every
 * enclosing scope even if its caller ignores the error. */
struct db_read_scope;
RT_EXPORT extern enum db_batch_status db_read_scope_begin(const struct db_i *, struct db_read_scope **);
RT_EXPORT extern enum db_batch_status db_read_scope_end(struct db_read_scope *);
RT_EXPORT extern int db_read_scope_active(const struct db_i *);
/** Query ordinary direct write permission without recording an attempt.
 * Revision roots always require a transaction even outside read scopes. */
RT_EXPORT extern int db_write_allowed(const struct db_i *);
/** Mutation entry points call this before changing state. Returns nonzero
 * and records a denial if a scope applies. Does not test file permissions. */
RT_EXPORT extern int db_read_scope_block_write(const struct db_i *);

enum db_batch_mode {
    DB_BATCH_SESSION,  /* fileless or opted-in private disk DB5 */
    DB_BATCH_DURABLE,  /* reject unless crash recovery is implemented */
    DB_BATCH_RESTORE   /* exact trusted DB5 snapshots, including type changes */
};

enum db_batch_op {
    DB_BATCH_ADD,      /* name must be absent */
    DB_BATCH_REPLACE,  /* same kind unless restoring exact snapshots */
    DB_BATCH_REMOVE    /* existing object, record must be NULL */
};

struct db_batch_options {
    size_t struct_size;
    enum db_batch_mode mode;
    size_t byte_limit; /* includes retained before and after images */
};

struct db_change {
    enum db_batch_op op;
    const char *name;
    const struct bu_external *before; /* NULL for add */
    const struct bu_external *after;  /* NULL for remove */
};

/* Enable atomic session batches on an exclusively owned, writable DB5
 * working file. Requires a private directory, no aliases, no concurrent
 * readers or writers, and atomic sibling replacement. Each commit streams
 * a compact file, synchronizes it and replaces the directory entry. File
 * identity changes. Not a durable journal or a multi-process lock. */
RT_EXPORT extern enum db_batch_status db_batch_enable_disk(struct db_i *);

/* Optional cancellation point after sync, immediately before rename.
 * Return nonzero to proceed. Do not access the database from the callback.
 * The caller owns data until the callback is replaced or the DB closes. */
typedef int (*db_disk_guard)(void *data);
RT_EXPORT extern enum db_batch_status db_batch_set_disk_guard(struct db_i *, db_disk_guard, void *);

/* Caller serializes all access, quiesces readers and
 * keeps the database open until free. Callbacks are read-only. Outputs are cleared on failure. Diagnostic text is
 * appended when supplied. No write lock is held across caller interaction. */
RT_EXPORT extern enum db_batch_status db_stamp_get(struct db_i *, struct db_stamp *);
RT_EXPORT extern enum db_batch_status db_batch_begin(struct db_i *, struct db_stamp expected,
        const struct db_batch_options *, struct db_batch **out, struct bu_vls *why);

/* Copy a complete DB5 BRL-CAD geometry external produced by librt.
 * Frame validation does not sanitize untrusted primitive payloads. Reject duplicate names, name/record mismatch,
 * unsupported metadata, malformed records and budget overflow. A failed
 * stage poisons the batch. Free it and begin again. */
RT_EXPORT extern enum db_batch_status db_batch_stage(struct db_batch *, enum db_batch_op,
        const char *name, const struct bu_external *record, struct bu_vls *why);

/* Commit is single-use. Always free the batch after the attempt.
 * A successful receipt is independent of the database and owned by caller. */
RT_EXPORT extern enum db_batch_status db_batch_commit(struct db_batch *, struct db_receipt **out,
        struct bu_vls *why);
RT_EXPORT extern void db_batch_free(struct db_batch *);
RT_EXPORT extern size_t db_receipt_count(const struct db_receipt *);
RT_EXPORT extern const struct db_change *db_receipt_at(const struct db_receipt *, size_t index);
RT_EXPORT extern struct db_stamp db_receipt_stamp(const struct db_receipt *);
RT_EXPORT extern void db_receipt_free(struct db_receipt *);

/* Stage a checked inverse. Caller supplies a fresh batch for the current
 * revision. Verify the current records match the receipt's after images,
 * including expected absences. The inverse commit returns the redo receipt. */
RT_EXPORT extern enum db_batch_status db_batch_inverse(struct db_batch *, const struct db_receipt *,
        struct bu_vls *why);

/* During legacy callbacks, the borrowed receipt identifies all records
 * in this publication. NULL for ordinary single-object writes. */
RT_EXPORT extern const struct db_receipt *db_batch_notification(const struct db_i *);

/* One borrowed receipt per commit. Subscribers observe final references.
 * A callback may read but cannot start a write or retain borrowed pointers. */
typedef void (*db_committed_cb)(struct db_i *, const struct db_receipt *, void *);
RT_EXPORT extern enum db_batch_status db_committed_add(struct db_i *, db_committed_cb, void *);
RT_EXPORT extern enum db_batch_status db_committed_remove(struct db_i *, db_committed_cb, void *);

#ifdef __cplusplus
}
#endif
#endif
