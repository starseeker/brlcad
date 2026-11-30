/*                   G E D _ S C E N E _ L E G A C Y _ P R I V A T E . H
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 *
 * This library is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public License
 * version 2.1 as published by the Free Software Foundation.
 */
/** @file ged_scene_legacy_private.h
 * Opaque adapter for the current BV scene realization.
 */
#ifndef LIBGED_SCENE_LEGACY_PRIVATE_H
#define LIBGED_SCENE_LEGACY_PRIVATE_H
#include "common.h"
#include "ged/scene.h"

__BEGIN_DECLS
GED_EXPORT void ged_scene_legacy_create_private(struct ged *gedp);
GED_EXPORT void ged_scene_legacy_destroy_private(struct ged *gedp);
int ged_scene_legacy_available_private(const struct ged *gedp);
enum ged_scene_path_state ged_scene_legacy_path_state_private(struct ged *gedp,
    ged_view_context *view, const unsigned long long *ids, size_t count,
    enum ged_scene_draw_mode mode);
enum ged_scene_path_state ged_scene_legacy_path_state_name_private(struct ged *gedp,
    ged_view_context *view, const char *path, enum ged_scene_draw_mode mode);
size_t ged_scene_legacy_paths_visit_private(struct ged *gedp, ged_view_context *view,
    enum ged_scene_draw_mode mode, enum ged_scene_path_listing listing,
    ged_scene_path_func_t callback, void *data);
unsigned long long ged_scene_legacy_draw_private(struct ged *gedp,
    const struct ged_scene_draw_request *request);
void ged_scene_legacy_erase_private(struct ged *gedp,
    const struct ged_scene_erase_request *request);
unsigned long long ged_scene_legacy_redraw_private(struct ged *gedp,
    const struct ged_scene_redraw_request *request, int regenerate, size_t *group_count);
int ged_scene_legacy_clear_private(struct ged *gedp, ged_view_context *view);
__END_DECLS
#endif /* LIBGED_SCENE_LEGACY_PRIVATE_H */
