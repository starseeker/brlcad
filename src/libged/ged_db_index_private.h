/*              G E D _ D B _ I N D E X _ P R I V A T E . H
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
 * You should have received a copy of the GNU Lesser General Public
 * License along with this file; see the file named COPYING for more
 * information.
 */
/** @file ged_db_index_private.h
 * Snapshot-based invalidation notification for derived database consumers.
 */
#ifndef LIBGED_DB_INDEX_PRIVATE_H
#define LIBGED_DB_INDEX_PRIVATE_H

#include "common.h"
#include <set>
#include <string>
#include <vector>
#include "ged/db_index.h"
#include "rt/op.h"

/* Borrowed records for owner-thread drawing walks.  Any index update ends
 * their lifetime; callers retain ids/names, never these pointers. */
struct ged_db_index_record_native {
    ged_db_index_id id = 0;
    ged_db_index_id object_id = 0;
    std::string name;
    struct directory *dp = nullptr;
    int valid = 0;
    int is_instance = 0;
    int is_comb = 0;
};

struct ged_db_index_child_native {
    ged_db_index_id id = 0;
    int bool_op = OP_UNION;
    size_t row = 0;
    bool matrix_valid = false;
    mat_t matrix = MAT_INIT_IDN;
};

/* Syntax-only keys for resolving retained intent after topology removal. */
std::vector<ged_db_index_id> ged_db_index_path_digest_private(const char *path);

bool ged_db_index_type_change_private(struct ged *gedp, const char *name);
void ged_db_index_nref_private(struct ged *gedp);
/* Reconcile without consuming another client's pending refresh flags. */
bool ged_db_index_prepare_private(struct ged *gedp);

const ged_db_index_record_native *ged_db_index_record_private(struct ged *gedp,
    ged_db_index_id id);
const std::vector<ged_db_index_child_native> &ged_db_index_children_private(
    struct ged *gedp, ged_db_index_id parent);
const ged_db_index_child_native *ged_db_index_child_private(struct ged *gedp,
    ged_db_index_id parent, ged_db_index_id child);

/* These values describe the old index, before a mutation is queued.
 * Ancestors use canonical names, including the changed object when indexed.
 * Consumers invalidate cached paths by their object-name dependencies.
 * Delivery neither rebuilds a dirty index nor opens geometry records. */
struct ged_db_index_change {
    const char *name;
    int kind;
    std::set<std::string> ancestors;
};
typedef void (*ged_db_index_change_func_t)(struct ged *,
    const ged_db_index_change &, void *);

/* Bulk edits suppress per-object notifications and require a full rebuild. */
void ged_db_index_invalidate_private(struct ged *gedp);

void ged_db_index_change_callback_set_private(struct ged *gedp,
    ged_db_index_change_func_t callback, void *data);

#endif /* LIBGED_DB_INDEX_PRIVATE_H */
