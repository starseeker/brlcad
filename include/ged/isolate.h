/*                       I S O L A T E . H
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
/** @file ged/isolate.h
 * Copy-on-write isolation of a primitive occurrence in a GED database.
 */

#ifndef GED_ISOLATE_H
#define GED_ISOLATE_H

#include "ged/defines.h"
#include "bu/vls.h"

__BEGIN_DECLS

struct ged_isolation;
struct rt_db_internal;

enum ged_isolation_status {
    GED_ISOLATION_OK,
    GED_ISOLATION_INVALID,
    GED_ISOLATION_STALE,
    GED_ISOLATION_WRITE_FAILED,
    GED_ISOLATION_ROLLBACK_FAILED,
    GED_ISOLATION_REFRESH_FAILED /**< Commit succeeded, rebuild the index and discard this plan. */
};

/**
 * Prepare a private copy of the addressed primitive and any shared
 * suffix of its parent chain.  Use a complete indexed path from a top.
 * An optional replacement supplies geometry in database coordinates,
 * with the same primitive type.  Original attributes are retained.
 * The plan owns its snapshots and borrows no geometry.  No writes.
 */
GED_EXPORT extern enum ged_isolation_status
ged_isolation_plan(struct ged *gedp, const char *path,
	const struct rt_db_internal *replacement, struct ged_isolation **out);

#define GED_ISOLATION_MAX_DEPTH 256
#define GED_ISOLATION_MAX_PATHS 4096

enum ged_isolation_scope {
    GED_ISOLATION_MEMBER, /**< One Boolean operand, wherever its parent occurs. */
    GED_ISOLATION_PATHS   /**< Exact set of full occurrence paths. */
};

/** Plan one shared private primitive. Member takes exactly one full path.
 * Paths must be distinct, acyclic, start at tops and end at the same solid.
 * Multi-path publication requires atomic DB5 batch support. Original input
 * paths occupy tracked slots [0, count) in caller order.
 */
GED_EXPORT extern enum ged_isolation_status
ged_isolation_plan_paths(struct ged *gedp, enum ged_isolation_scope scope,
	const char *const *paths, size_t count, const struct rt_db_internal *replacement,
	struct ged_isolation **out);

/** Equal source/destination names are rewritten in place. Other rows
 * are copies. The last row is the single private primitive. Strings
 * returned by these queries belong to the plan. */
GED_EXPORT extern size_t ged_isolation_count(const struct ged_isolation *plan);
GED_EXPORT extern const char *ged_isolation_source(const struct ged_isolation *plan, size_t row);
GED_EXPORT extern const char *ged_isolation_destination(const struct ged_isolation *plan, size_t row);

/** Register additional sibling/selection paths before apply. The first slots
 * correspond to the input paths. A negative return means the path could not be tracked.
 * Query mapped paths after apply, including renumbered duplicate members.
 */
GED_EXPORT extern int ged_isolation_track(struct ged *gedp, struct ged_isolation *plan, const char *path);
GED_EXPORT extern const char *ged_isolation_path(const struct ged_isolation *plan, size_t index);

/**
 * Operate on the planning GED context with exclusive writer access.
 * Reject stale plans. Fileless DB5 and opted-in private disk databases
 * publish all objects, references and events together. Other disk
 * databases support single-path operations with compensating writes
 * only. A rollback failure requires database recovery.
 * After undo the plan may be applied again. Release with free below.
 */
GED_EXPORT extern enum ged_isolation_status
ged_isolation_apply(struct ged *gedp, struct ged_isolation *plan);
/** First apply for a draft that already owns a revision writer. */
struct db_revision_writer;
GED_EXPORT extern enum ged_isolation_status
ged_isolation_apply_owned(struct ged *gedp, struct ged_isolation *plan,
	const struct db_revision_writer *writer);
GED_EXPORT extern enum ged_isolation_status
ged_isolation_undo(struct ged *gedp, struct ged_isolation *plan);
GED_EXPORT extern void ged_isolation_free(struct ged_isolation *plan);

__END_DECLS

#endif
