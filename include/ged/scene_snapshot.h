/*              S C E N E _ S N A P S H O T . H
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 *
 * This library is free software; you can redistribute it and/or modify it
 * under the terms of the GNU Lesser General Public License version 2.1.
 */
/** @file ged/scene_snapshot.h */

#ifndef GED_SCENE_SNAPSHOT_H
#define GED_SCENE_SNAPSHOT_H

#include "ged/scene.h"

__BEGIN_DECLS

struct ged_scene_snapshot;

/** Capture a single drawing scope, including mode-specific appearance and
 * visibility. The caller owns the snapshot. It contains no borrowed geometry,
 * camera, selection or graphics resources. Use within the originating open
 * database only. For persistent storage use indexed paths and styles. */
GED_EXPORT struct ged_scene_snapshot *ged_scene_snapshot_create(
    struct ged *, ged_view_context *);

/** Replace the target drawing scope, preserving cameras. A shared target
 * affects its entire group. Unresolvable draw paths fail before replacement.
 * Structural editing clients must remap changed occurrences before replay. */
GED_EXPORT enum ged_scene_status ged_scene_snapshot_restore(
    struct ged *, ged_view_context *, const struct ged_scene_snapshot *,
    struct ged_scene_result *);
GED_EXPORT void ged_scene_snapshot_destroy(struct ged_scene_snapshot *);

__END_DECLS

#endif /* GED_SCENE_SNAPSHOT_H */
