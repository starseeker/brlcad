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
#include "ged/db_index.h"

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

void ged_db_index_change_callback_set_private(struct ged *gedp,
    ged_db_index_change_func_t callback, void *data);

#endif /* LIBGED_DB_INDEX_PRIVATE_H */
