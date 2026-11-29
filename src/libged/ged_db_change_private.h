/*              G E D _ D B _ C H A N G E _ P R I V A T E . H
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
/** @file ged_db_change_private.h
 * GED-owned database change journal and reconciliation boundary.
 */
#ifndef LIBGED_DB_CHANGE_PRIVATE_H
#define LIBGED_DB_CHANGE_PRIVATE_H

#include "common.h"
#include <map>
#include <set>
#include <string>
#include <vector>
#include "ged/database.h"
#include "ged/event.h"

/** Value-owned description of one delivered database-change batch. */
struct ged_db_change_batch {
    uint64_t revision = 0;
    std::set<std::string> added;
    std::set<std::string> modified;
    std::set<std::string> removed;
    std::map<std::string, std::string> renamed;
    std::set<std::string> paths;
    bool structural = false;
    bool nref_dirty = false;
    bool rebuild = false;
};

struct ged_db_change_service;

/* A reconciler borrows its data until cleared and runs on the GED owner.
 * It returns ged_db_change_effect flags; journal storage never owns a renderer. */
typedef unsigned int (*ged_db_change_reconcile_func_t)(struct ged *,
    const ged_db_change_batch &, void *);

ged_db_change_service *ged_db_change_service_create(void);
void ged_db_change_service_destroy(ged_db_change_service *service);
void ged_db_change_reconciler_set_private(struct ged *gedp,
    ged_db_change_reconcile_func_t reconcile, void *data);
void ged_db_change_reconciler_clear_private(struct ged *gedp, void *data);
void ged_db_change_database_reset_private(struct ged *gedp);
void ged_db_change_record_private(struct ged *gedp,
    const struct ged_event *events, size_t count);
uint64_t ged_db_change_revision_private(struct ged *gedp);
std::vector<ged_db_change_batch> ged_db_change_snapshots_private(
    struct ged *gedp, uint64_t after_revision);

#endif /* LIBGED_DB_CHANGE_PRIVATE_H */
