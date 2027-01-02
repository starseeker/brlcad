/*                         S C E N E . H
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 *
 * This library is free software; you can redistribute it and/or modify it
 * under the terms of the GNU Lesser General Public License version 2.1.
 */
/** @file ged/scene.h
 *
 * Renderer-neutral semantic scene operations. Scene state queries, requests
 * and callbacks run synchronously through the configured GED owner dispatcher.
 */

#ifndef GED_SCENE_H
#define GED_SCENE_H

#include "ged/defines.h"
#include "ged/scene_types.h"

struct bu_vls;

__BEGIN_DECLS

struct ged_scene_result;

#define GED_SCENE_PRESENTATION_API 1

enum ged_scene_path_match {
    GED_SCENE_PATH_MATCH_EXACT = 0,
    GED_SCENE_PATH_MATCH_SUBTREE,
    GED_SCENE_PATH_MATCH_OBJECT
};

struct ged_scene_path_request {
    ged_view_context *view;
    const char *path;
    enum ged_scene_draw_mode draw_mode;
    enum ged_scene_path_match match;
};

enum ged_scene_patch_field {
    GED_SCENE_PATCH_COLOR = 1,
    GED_SCENE_PATCH_OPACITY = 2,
    GED_SCENE_PATCH_VISIBILITY = 4
};

/** A zero color_override with PATCH_COLOR restores database color.
 * DEFAULT addresses all modes. A null path is allowed only in visit
 * and selects the whole scene. OBJECT matching is reserved. */
struct ged_scene_patch {
    struct ged_scene_path_request target;
    unsigned fields;
    struct ged_scene_style style;
    int visible;
};

/** Borrowed values, valid only during the callback. Return zero to stop.
 * Do not mutate the scene during enumeration. */
typedef int (*ged_scene_style_visitor)(const char *path,
    const struct ged_scene_style *style, int visible, void *data);

GED_EXPORT size_t ged_scene_styles_visit(struct ged *,
    const struct ged_scene_path_request *, ged_scene_style_visitor, void *);

/** Validate all targets in one scene before applying any changes.
 * Overlapping patches are applied in order. No geometry is regenerated. */
GED_EXPORT enum ged_scene_status ged_scene_styles_apply(struct ged *,
    const struct ged_scene_patch *, size_t, struct ged_scene_result *);
GED_EXPORT enum ged_scene_status ged_scene_opacity_set(struct ged *,
    const struct ged_scene_path_request *, double, struct ged_scene_result *);
GED_EXPORT enum ged_scene_status ged_scene_visibility_set(struct ged *,
    const struct ged_scene_path_request *, int, struct ged_scene_result *);

/** Change the scope used for subsequent draws. An independent scope
 * starts empty and is discarded when rejoining the shared scope. */
GED_EXPORT enum ged_scene_status ged_scene_scope_set(struct ged *,
    ged_view_context *, int independent, struct ged_scene_result *);
GED_EXPORT int ged_scene_scope_independent(struct ged *, ged_view_context *);

GED_EXPORT void ged_scene_style_init(struct ged_scene_style *style);
GED_EXPORT void ged_scene_realization_policy_init(
    struct ged_scene_realization_policy *policy);
GED_EXPORT void ged_scene_draw_request_init(
    struct ged_scene_draw_request *request);
GED_EXPORT void ged_scene_erase_request_init(
    struct ged_scene_erase_request *request);
GED_EXPORT void ged_scene_redraw_request_init(
    struct ged_scene_redraw_request *request);
GED_EXPORT void ged_scene_clear_request_init(
    struct ged_scene_clear_request *request);

GED_EXPORT struct ged_scene_result *ged_scene_result_create(void);
GED_EXPORT void ged_scene_result_clear(struct ged_scene_result *result);
GED_EXPORT void ged_scene_result_destroy(struct ged_scene_result *result);
GED_EXPORT enum ged_scene_status ged_scene_result_status(
    const struct ged_scene_result *result);
GED_EXPORT int ged_scene_result_changed(
    const struct ged_scene_result *result);
GED_EXPORT size_t ged_scene_result_path_count(
    const struct ged_scene_result *result);
GED_EXPORT const char *ged_scene_result_path_at(
    const struct ged_scene_result *result, size_t index);
GED_EXPORT size_t ged_scene_result_group_count(
    const struct ged_scene_result *result);
GED_EXPORT size_t ged_scene_result_shape_count(
    const struct ged_scene_result *result);
GED_EXPORT size_t ged_scene_result_conflict_count(
    const struct ged_scene_result *result);
GED_EXPORT uint64_t ged_scene_result_revision_before(
    const struct ged_scene_result *result);
GED_EXPORT uint64_t ged_scene_result_revision_after(
    const struct ged_scene_result *result);
GED_EXPORT const char *ged_scene_result_diagnostic(
    const struct ged_scene_result *result);

GED_EXPORT enum ged_scene_status ged_scene_draw(
    struct ged *gedp, const struct ged_scene_draw_request *request,
    struct ged_scene_result *result);
GED_EXPORT enum ged_scene_status ged_scene_erase(
    struct ged *gedp, const struct ged_scene_erase_request *request,
    struct ged_scene_result *result);
GED_EXPORT enum ged_scene_status ged_scene_redraw(
    struct ged *gedp, const struct ged_scene_redraw_request *request,
    struct ged_scene_result *result);
/** Regenerate geometry for all or the explicitly requested drawn paths. */
GED_EXPORT enum ged_scene_status ged_scene_refresh(
    struct ged *gedp, const struct ged_scene_redraw_request *request,
    struct ged_scene_result *result);
GED_EXPORT enum ged_scene_status ged_scene_clear(
    struct ged *gedp, const struct ged_scene_clear_request *request,
    struct ged_scene_result *result);

/**
 * Visit drawn paths in stable listing order.  A NULL callback counts paths
 * without copying or formatting them.  Returns the number counted or visited,
 * including the last path when a callback stops traversal by returning zero.
 */
GED_EXPORT size_t ged_scene_paths_visit(struct ged *gedp,
    ged_view_context *view, enum ged_scene_draw_mode mode,
    enum ged_scene_path_listing listing, ged_scene_path_func_t callback,
    void *client_data);

/** Append newline-delimited paths and return the number appended. */
GED_EXPORT size_t ged_scene_paths_append(struct ged *gedp,
    ged_view_context *view, enum ged_scene_draw_mode mode,
    enum ged_scene_path_listing listing, struct bu_vls *result);

GED_EXPORT uint64_t ged_scene_revision(const struct ged *gedp);
/** Return non-zero when semantic scene state is initialized. */
GED_EXPORT int ged_scene_available(const struct ged *gedp);
/** Initialize the current scene backend and enable typed drawing commands. */
GED_EXPORT int ged_scene_initialize(struct ged *gedp);
GED_EXPORT enum ged_scene_path_state ged_scene_path_state_get(
    struct ged *gedp, ged_view_context *view, const char *path,
    enum ged_scene_draw_mode mode);
GED_EXPORT enum ged_scene_path_state ged_scene_path_state_ids(
    struct ged *gedp, ged_view_context *view,
    const unsigned long long *ids, size_t count,
    enum ged_scene_draw_mode mode);

GED_EXPORT enum ged_scene_delta_kind ged_scene_delta_kind(
    const struct ged_scene_delta *delta);
GED_EXPORT ged_view_context *ged_scene_delta_view(
    const struct ged_scene_delta *delta);
GED_EXPORT size_t ged_scene_delta_path_count(
    const struct ged_scene_delta *delta);
GED_EXPORT const char *ged_scene_delta_path_at(
    const struct ged_scene_delta *delta, size_t index);
GED_EXPORT int ged_scene_delta_affects_all(
    const struct ged_scene_delta *delta);
GED_EXPORT size_t ged_scene_delta_group_count(
    const struct ged_scene_delta *delta);
GED_EXPORT size_t ged_scene_delta_shape_count(
    const struct ged_scene_delta *delta);
GED_EXPORT int ged_scene_delta_is_presentation_only(
    const struct ged_scene_delta *delta);
GED_EXPORT uint64_t ged_scene_delta_revision_before(
    const struct ged_scene_delta *delta);
GED_EXPORT uint64_t ged_scene_delta_revision_after(
    const struct ged_scene_delta *delta);
GED_EXPORT const char *ged_scene_delta_diagnostic(
    const struct ged_scene_delta *delta);

GED_EXPORT ged_scene_observer_token ged_scene_observer_add(
    struct ged *gedp, ged_scene_observer_func_t callback,
    void *client_data);
GED_EXPORT int ged_scene_observer_remove(
    struct ged *gedp, ged_scene_observer_token token);

__END_DECLS

#endif /* GED_SCENE_H */

/*
 * Local Variables:
 * mode: C
 * tab-width: 8
 * indent-tabs-mode: t
 * c-file-style: "stroustrup"
 * End:
 * ex: shiftwidth=4 tabstop=8
 */
