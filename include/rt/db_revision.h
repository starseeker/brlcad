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
RT_EXPORT extern int db_revision_active(const struct db_i *db);

/** Revision zero is the baseline. Each edit receives the next positive
 * revision number. Checkout moves the persistent head without erasing
 * descendants. Get a fresh session stamp after a commit or checkout.
 */
RT_EXPORT extern enum db_batch_status db_revision_info(const struct db_i *db,
	uint64_t *head, uint64_t *latest);
RT_EXPORT extern enum db_batch_status db_revision_parent(const struct db_i *db,
	uint64_t revision, uint64_t *parent);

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
 * Only use normal DB5 record APIs, never raw block writes. */
RT_EXPORT extern enum db_batch_status db_revision_view_open(struct db_i *source,
	struct db_i **view, struct bu_vls *why);

/** Produce an independent exact batch for changed records. A successful
 * no-op returns NULL. Close the view and use db_batch_commit/free as usual.
 * The preview receipt is borrowed until commit or free. */
RT_EXPORT extern enum db_batch_status db_revision_view_prepare(struct db_i *view,
	struct db_batch **out, struct bu_vls *why);
RT_EXPORT extern const struct db_receipt *db_revision_preview(const struct db_batch *);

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

/** Copy a verified prefix to a new journal. Only an incomplete final
 * frame may be dropped. Reject checksum errors and incorrect baselines.
 * The source must be offline. Report the number of omitted bytes.
 */
RT_EXPORT extern enum db_batch_status db_revision_recover(const char *baseline,
	const char *source, const char *journal, uint64_t *omitted);

#ifdef __cplusplus
}
#endif
#endif
