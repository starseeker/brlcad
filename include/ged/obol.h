/*                           O B O L . H
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 *
 * This library is free software; you can redistribute it and/or modify it
 * under the terms of the GNU Lesser General Public License version 2.1.
 */
/** @file ged/obol.h
 *
 * Configure with BRLCAD_ENABLE_OBOL and link BRLCAD::gedobol. After
 * ged_create(), call ged_obol_initialize() before opendb, or select it
 * immediately after ged_open(). The ordinary ged/scene.h operations and
 * second-generation drawing commands then use this session's Obol scene.
 *
 * The host supplies its rendering provider to the view controller.
 * Draw requests with subtraction style flags are unsupported and return
 * GED_SCENE_INVALID. No classic geometry is created as a fallback.
 */

#ifndef GED_OBOL_H
#define GED_OBOL_H

#include "common.h"
#include "ged/scene_types.h"

#if defined(GEDOBOL_DLL_EXPORTS)
#  define GEDOBOL_EXPORT COMPILER_DLLEXPORT
#elif defined(GEDOBOL_DLL_IMPORTS)
#  define GEDOBOL_EXPORT COMPILER_DLLIMPORT
#else
#  define GEDOBOL_EXPORT
#endif

struct bvs_context;
#ifdef __cplusplus
class BObolViewController;
#else
typedef struct BObolViewController BObolViewController;
#endif

__BEGIN_DECLS

/** Select Obol for this GED owner before the first ged_scene_initialize().
 * May be called before opening a database. Returns nonzero on success.
 * Repeating the selection is harmless. A live classic scene is rejected.
 * Database close releases all retained data but preserves the selection. */
GEDOBOL_EXPORT int ged_obol_initialize(struct ged *gedp);

/** Borrow the independent Obol view state and controller on the GED owner
 * thread. The GED view identifies the drawing scope and owns neither object.
 * Both expire on view release or database close. A null view selects the
 * current view. Returns NULL for an unavailable or non-Obol scene. */
GEDOBOL_EXPORT struct bvs_context *ged_obol_view_context(
	struct ged *gedp, ged_view_context *view);
GEDOBOL_EXPORT BObolViewController *ged_obol_view_controller(
	struct ged *gedp, ged_view_context *view);

/** Synchronize the selected controller with its camera, local units and
 * faceplate before presenting a frame. Call on the GED owner thread
 * after setting the physical viewport size. Returns nonzero on success.
 * A null view selects the current view. */
GEDOBOL_EXPORT int ged_obol_view_sync(struct ged *gedp, ged_view_context *view);

/** Visit displayed database paths at a point (equal corners) or overlapping
 * a rectangle, in physical pixels from the top left. A point returns at most
 * the nearest displayed occurrence. Rectangle hits use projected bounds and
 * are deduplicated across draw modes. The host must set the viewport first.
 * Return the count visited, or -1 if the view is unavailable or invalid.
 * A null view selects the current view. A null callback counts hits. */
GEDOBOL_EXPORT int ged_obol_view_pick(struct ged *gedp, ged_view_context *view,
	int x0, int y0, int x1, int y1, ged_scene_path_func_t callback, void *data);

__END_DECLS
#endif
