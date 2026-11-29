/*                 G E D _ S C E N E _ C A C H E _ O B O L . C P P
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 *
 * This library is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public License
 * version 2.1 as published by the Free Software Foundation.
 */
/** @file ged_scene_cache_obol.cpp
 * Invalidate derived drawing caches against the index's pre-mutation snapshot.
 */
#include "common.h"
#include "ged.h"
#include "./ged_db_index_private.h"
#include "BObol/BDrawCache.h"
#include "BObol/BLodRealization.h"
#include "BObol/BMeshLodCache.h"

static void
ged_scene_cache_invalidate_name(struct ged *gedp, const std::string &name, bool mesh)
{
    (void)bobol_draw_proxy_cache_invalidate(gedp->dbip, name.c_str(),
	BOBOL_LOD_PROXY_AABB, NULL);
    (void)bobol_draw_proxy_cache_invalidate(gedp->dbip, name.c_str(),
	BOBOL_LOD_PROXY_OBB, NULL);
    (void)bobol_draw_metadata_cache_invalidate(gedp->dbip, name.c_str(), NULL);
    (void)bobol_draw_path_metadata_cache_invalidate(gedp->dbip, name.c_str(), NULL);
    if (mesh)
	(void)bobol_mesh_lod_cache_invalidate(gedp->dbip, name.c_str(), NULL);
}

void
ged_scene_cache_obol_invalidate_private(struct ged *gedp,
    const ged_db_index_change &change, void *UNUSED(data))
{
    if (!gedp || !gedp->dbip || !change.name || !change.name[0])
	return;

    /* Manifests describe complete draw roots, so any hierarchy edit can
     * invalidate them.  Mesh payloads depend only on their own object. */
    (void)bobol_draw_manifest_cache_invalidate_database(gedp->dbip);
    (void)bobol_draw_path_metadata_cache_invalidate_object(gedp->dbip,
	change.name, NULL);
    ged_scene_cache_invalidate_name(gedp, change.name, true);
    for (const std::string &name : change.ancestors) {
	if (name != change.name)
	    ged_scene_cache_invalidate_name(gedp, name, false);
    }
}
