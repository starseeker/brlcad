/*                         G E D _ E V E N T _ P R I V A T E . H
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
/** @file ged_event_private.h
 * Owned event payloads and the synchronous reconciliation boundary.
 */
#ifndef LIBGED_EVENT_PRIVATE_H
#define LIBGED_EVENT_PRIVATE_H
#include "common.h"
#include <string>
#include <vector>
#include "ged/event.h"

struct ged_event_owned {
    enum ged_event_kind kind = GED_EVENT_NONE;
    std::string name;
    std::string new_name;
    std::string parent_name;
    std::string child_name;
    std::string path;
    int redraw = 0;
};


struct ged_event_result {
    enum ged_event_status status = GED_EVENT_OK;
    size_t event_count = 0;
    size_t coalesced_count = 0;
    std::vector<std::string> names;
    std::vector<std::string> paths;
    std::string diagnostic;
};

/* The context borrows reconciler data until cleared. Transport owns payloads
 * and dispatches the reconciler before post-reconcile application observers. */
typedef enum ged_event_status (*ged_event_reconcile_func_t)(struct ged *,
    const std::vector<ged_event_owned> &, struct ged_event_result *, void *);

void ged_event_reconciler_set_private(struct ged *gedp,
    ged_event_reconcile_func_t reconcile, void *data);

#endif /* LIBGED_EVENT_PRIVATE_H */
