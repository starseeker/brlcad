/*                  G E D _ S C E N E _ S E R V I C E S . C P P
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 *
 * This library is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public License
 * version 2.1 as published by the Free Software Foundation.
 */
/** @file ged_scene_services.cpp
 * Owner-lifetime wiring for derived drawing consumers.
 */
#include "common.h"
#include "./ged_private.h"
#include "./ged_db_index_private.h"
#include "./ged_event_private.h"
#include "./ged_scene_services_private.h"

void ged_scene_cache_obol_invalidate_private(const char *, int,
    const std::unordered_set<unsigned long long> &, void *);
enum ged_event_status ged_scene_events_reconcile_private(struct ged *,
    const std::vector<ged_event_owned> &, struct ged_event_result *, void *);
int ged_scene_events_has_consumers_private(struct ged *, void *);
void ged_scene_selection_create_private(struct ged *);
void ged_scene_selection_destroy_private(struct ged *);

void
ged_scene_services_create_private(struct ged *gedp)
{
    if (!gedp || !gedp->i || !gedp->i->i)
	return;
    ged_db_index_change_callback_private(gedp,
	ged_scene_cache_obol_invalidate_private, gedp);
    ged_event_reconciler_set_private(gedp,
	ged_scene_events_reconcile_private, nullptr,
	ged_scene_events_has_consumers_private);
    ged_scene_selection_create_private(gedp);
}

void
ged_scene_services_destroy_private(struct ged *gedp)
{
    if (!gedp || !gedp->i || !gedp->i->i)
	return;
    ged_event_reconciler_set_private(gedp, nullptr, nullptr);
    ged_db_index_change_callback_private(gedp, nullptr, nullptr);
    ged_scene_selection_destroy_private(gedp);
}
