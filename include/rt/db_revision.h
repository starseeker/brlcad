/* db_revision.h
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
#ifndef RT_DB_REVISION_H
#define RT_DB_REVISION_H

#include "rt/db_batch.h"

#ifdef __cplusplus
extern "C" {
#endif

/** Experimental single-writer DB5 view. The baseline must remain immutable
 * for the lifetime of the revision store. Use a private journal path.
 * Open creates a new journal or checks and resumes the existing history.
 * The result owns both files. Release with db_close. Serialize all access
 * and quiesce readers before changing revisions. Use ordinary librt reads
 * on the returned directory. Only db_revision_begin may initiate writes.
 * No changes are made to the baseline or to ordinary db_open handles.
 * Trusted local input only. The journal format is experimental.
 */
RT_EXPORT extern enum db_batch_status db_revision_open(const char *baseline,
	const char *journal, struct db_i **out, struct bu_vls *why);
/** Install a synchronized, exclusive live journal copy at a NEW path.
 * Pass NULL to detach. A failed installation preserves the previous
 * mirror. Every subsequent commit and checkout flushes both logs before
 * success. Failed rollback requires offline inspection. Successful pack
 * installation detaches the old mirror (revision numbers have changed).
 * Pair with the same immutable baseline and use db_revision_recover
 * offline after a crash. Closing or detaching leaves the copy in place.
 */
RT_EXPORT extern enum db_batch_status db_revision_mirror(struct db_i *db,
	const char *path);

RT_EXPORT extern int db_revision_active(const struct db_i *db);

/** Revision zero is the baseline. Each edit receives the next positive
 * revision number. Checkout moves the persistent head without erasing
 * descendants. Get a fresh session stamp after a commit or checkout.
 */
RT_EXPORT extern enum db_batch_status db_revision_info(const struct db_i *db,
	uint64_t *head, uint64_t *latest);
RT_EXPORT extern enum db_batch_status db_revision_parent(const struct db_i *db,
	uint64_t revision, uint64_t *parent);

/** Exclusive logical writer per live revision database. As with the batch
 * API, callers serialize access. This is not a thread or file lock.
 * Ordinary begins and root command views reserve automatically. A fork
 * shares its parent's reservation. A prepared batch retains the writer
 * through publication or discard, including after the view is closed.
 * Competing writers fail immediately with DB_BATCH_BUSY.
 *
 * Reserve explicitly for a longer-lived draft. Only its opaque handle
 * may start a child batch on that database. Complete or free one child
 * before starting another. Free the handle on every exit. Passing NULL
 * to the owned variants requests a new independent writer. IDs are for
 * diagnostics only, never authorization. Zero means no active writer.
 */
struct db_revision_writer;
RT_EXPORT extern uint64_t db_revision_writer_id(const struct db_i *db);
RT_EXPORT extern enum db_batch_status db_revision_writer_acquire(struct db_i *db,
	struct db_revision_writer **out, struct bu_vls *why);
RT_EXPORT extern void db_revision_writer_free(struct db_revision_writer *writer);
RT_EXPORT extern enum db_batch_status db_revision_begin_owned(struct db_i *db,
	const struct db_revision_writer *writer, struct db_stamp expected,
	const struct db_batch_options *opts, struct db_batch **out, struct bu_vls *why);
RT_EXPORT extern enum db_batch_status db_revision_checkout_owned(struct db_i *db,
	const struct db_revision_writer *writer, struct db_stamp expected,
	uint64_t revision, struct bu_vls *why);

/** Stage and commit with db_batch_stage/commit/free as usual. Geometry
 * and binary records are supported. DB_BATCH_RESTORE may replace
 * _GLOBAL atomically, including its cached title, scale and colors.
 * A new edit after checkout creates a branch. A receipt inverse creates
 * another commit. Use checkout for history navigation without new commits.
 */
RT_EXPORT extern enum db_batch_status db_revision_begin(struct db_i *db,
	struct db_stamp expected, const struct db_batch_options *opts,
	struct db_batch **out, struct bu_vls *why);
RT_EXPORT extern enum db_batch_status db_revision_checkout(struct db_i *db,
	struct db_stamp expected, uint64_t revision, struct bu_vls *why);


/** Disposable, single-owner DB5 command view. Keep the revision source
 * open and unchanged until db_close(view). Directory entries are private,
 * record reads borrow the source and DB5 writes detach into memory.
 * Opening from another command view copies its detached records and
 * directory. Both views then independently borrow the same revision root
 * and retain its original stamp. The parent view may be closed first.
 * Only use normal DB5 record APIs, never raw block writes. */
RT_EXPORT extern enum db_batch_status db_revision_view_open(struct db_i *source,
	struct db_i **view, struct bu_vls *why);

/** True only on a disposable command view returned by db_revision_view_open. */
RT_EXPORT extern int db_revision_view_active(const struct db_i *view);

/** Produce an independent exact batch for changed records. A successful
 * no-op returns NULL. Close the view and use db_batch_commit/free as usual.
 * The preview receipt is borrowed until commit or free. */
RT_EXPORT extern enum db_batch_status db_revision_view_prepare(struct db_i *view,
	struct db_batch **out, struct bu_vls *why);
RT_EXPORT extern const struct db_receipt *db_revision_preview(const struct db_batch *);

/** Open an independent read-only DB5 directory without a whole-file mapping.
 * The caller must keep the input immutable until db_close. */
RT_EXPORT extern enum db_batch_status db5_open_stream(const char *path, struct db_i **out);

/** Compare serialized DB5 bytes, including timestamps, with bounded scratch
 * space. Both records must exist. A read failure is distinct from inequality. */
RT_EXPORT extern enum db_batch_status db5_records_equal(const struct db_i *left,
	const struct db_i *right, const char *name, int *equal);

/** Validate an immutable DB5 worker result against an unpublished view.
 * Return a new private view with only the specified additions/replacements.
 * All named outputs must change. Deletions, global metadata changes, and
 * undeclared changes are refused. The input is unaffected on failure.
 * The caller owns the returned view and closes it with db_close. */
RT_EXPORT extern enum db_batch_status db_revision_view_merge(struct db_i *source,
	const char *path, size_t count, const char * const *outputs,
	struct db_i **out, struct bu_vls *why);

/** Stream the current view to a NEW ordinary DB5 file. */
RT_EXPORT extern enum db_batch_status db_revision_export(struct db_i *db, const char *path);

/** Write a new standalone baseline and a fresh revision-zero journal.
 * The input pair stays live. Switch only after success. All maintenance
 * destinations must be new paths. Never reuse partial output after a crash.
 */
RT_EXPORT extern enum db_batch_status db_revision_checkpoint(struct db_i *db,
	const char *baseline, const char *journal);

/** Copy only the current head's ancestry into a new journal for the same
 * baseline. IDs are renumbered from one. The original keeps all branches.
 */
RT_EXPORT extern enum db_batch_status db_revision_compact(struct db_i *db,
	const char *journal);

/** Space required by the active undo/redo chain. The tip is the farthest
 * redo revision, or head if there is no redo. It must descend from head.
 * retained_bytes includes the header and any necessary final head move. */
struct db_revision_usage {
    uint64_t bytes, retained_bytes;
    uint64_t revisions, retained_revisions, head_depth;
};
RT_EXPORT extern enum db_batch_status db_revision_measure(const struct db_i *db,
	uint64_t tip, struct db_revision_usage *usage);

/** Live journal maintenance. Begin on the owner thread with a NEW private
 * absolute path. Run once, optionally on a worker. It reads only a fixed
 * prefix through an independent stream. Finish on the owner thread after
 * joining. Install rejects stale plans and preserves directory pointers.
 * Retained IDs become their depth from zero. The old journal stays intact
 * and can be removed after success. Release the plan in every case after
 * the worker stops. Free removes an uninstalled candidate. Keep the source
 * and its files alive for the duration of the operation. */
struct db_revision_pack;
RT_EXPORT extern enum db_batch_status db_revision_pack_begin(struct db_i *db,
	uint64_t tip, const char *journal, struct db_revision_pack **out);
RT_EXPORT extern enum db_batch_status db_revision_pack_run(struct db_revision_pack *);
RT_EXPORT extern enum db_batch_status db_revision_pack_install(struct db_i *db,
	struct db_revision_pack *);
RT_EXPORT extern void db_revision_pack_free(struct db_revision_pack *);

/** Copy a verified prefix to a new journal. Only an incomplete final
 * frame may be dropped. Reject checksum errors and incorrect baselines.
 * The source must be offline. Report the number of omitted bytes.
 */
RT_EXPORT extern enum db_batch_status db_revision_recover(const char *baseline,
	const char *source, const char *journal, uint64_t *omitted);

/** Explicit offline salvage. Like db_revision_recover, but stop before
 * the first checksum-damaged frame and omit ALL subsequent bytes, even
 * complete later transactions. Never modify the source. Baseline mismatch,
 * invalid headers, read failures and malformed decoded records still fail.
 * Inspect the omitted byte count before adopting the new journal. */
RT_EXPORT extern enum db_batch_status db_revision_salvage(const char *baseline,
	const char *source, const char *journal, uint64_t *omitted);

#ifdef __cplusplus
}
#endif
#endif
