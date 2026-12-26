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
#include "bu/str.h"
#include "ged.h"
#include "ged/db_index.h"
#include <unordered_set>
#include "BObol/BDrawCache.h"
#include "BObol/BLodRealization.h"
#include "BObol/BMeshLodCache.h"

void ged_draw_obol_quiesce_deferred_realization(struct ged *gedp);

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
ged_scene_cache_obol_invalidate_private(const char *name, int UNUSED(kind),
    const std::unordered_set<unsigned long long> &dependencies,
    void *data)
{
    struct ged *gedp = static_cast<struct ged *>(data);
    if (!gedp || !gedp->dbip || !name || !name[0])
	return;

    /* Ensure no in-flight deferred realization worker holds a cloned db_i
     * lease while directory storage is mutated or recycled. */
    ged_draw_obol_quiesce_deferred_realization(gedp);

    /* Manifests describe complete draw roots, so any hierarchy edit can
     * invalidate them.  Mesh payloads depend only on their own object. */
    (void)bobol_draw_manifest_cache_invalidate_database(gedp->dbip);
    (void)bobol_draw_path_metadata_cache_invalidate_object(gedp->dbip,
	name, NULL);
    ged_scene_cache_invalidate_name(gedp, name, true);
    for (const unsigned long long id : dependencies) {
	struct ged_db_index_record record;
	if (ged_db_index_record_get(gedp, id, &record) && record.name &&
	    !BU_STR_EQUAL(record.name, name))
	    ged_scene_cache_invalidate_name(gedp, record.name, false);
    }
}
