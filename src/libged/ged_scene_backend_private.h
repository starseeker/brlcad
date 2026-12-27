/*      G E D _ S C E N E _ B A C K E N D _ P R I V A T E . H
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 *
 * This library is free software; you can redistribute it and/or modify it
 * under the terms of the GNU Lesser General Public License version 2.1.
 */
/** @file ged_scene_backend_private.h */

#ifndef LIBGED_SCENE_BACKEND_PRIVATE_H
#define LIBGED_SCENE_BACKEND_PRIVATE_H

#include <map>
#include <set>
#include <string>

#include "ged/defines.h"
#include "ged/scene_types.h"

#include "./ged_camera.h"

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

/* One renderer per open database. Libged owns dispatch, validation,
 * revisions and observers. Mutations return negative on failure, zero
 * for a no-op and positive for a committed change. */
class GedSceneBackend {
    public:
	virtual ~GedSceneBackend() = default;
	virtual size_t visit(ged_view_context *, enum ged_scene_draw_mode,
		enum ged_scene_path_listing, ged_scene_path_func_t, void *) = 0;
	virtual enum ged_scene_path_state state(ged_view_context *, const char *, enum ged_scene_draw_mode) = 0;
	virtual enum ged_scene_path_state state_ids(ged_view_context *, const unsigned long long *,
		size_t, enum ged_scene_draw_mode) = 0;
	virtual unsigned int supported_style_flags() const { return 0; }
	virtual bool selection_sync() = 0;
	virtual bool camera(ged_view_context *, ged_camera &, unsigned int) = 0;
	virtual bool faceplate(ged_view_context *, ged_faceplate &, ged_faceplate_op) = 0;
	virtual bool knobs(ged_view_context *, ged_knob_request &) = 0;
	virtual bool bounds(ged_view_context *, point_t, point_t) = 0;
	/* Null bounds request a fit to the current drawing. */
	virtual bool autoview(ged_view_context *, double, bool, const point_t, const point_t) = 0;
	virtual int draw(const struct ged_scene_draw_request &) = 0;
	virtual int erase(const struct ged_scene_erase_request &) = 0;
	virtual int update(const struct ged_scene_redraw_request &, bool regenerate, size_t &groups) = 0;
	virtual int clear(ged_view_context *) = 0;
	virtual unsigned int database_changed(const ged_db_change_batch &) = 0;
	virtual int color(const char *, struct bu_color *) { return 0; }
};

/* Explicit paths across all semantic sets, without expanding assemblies. */
GED_EXPORT std::set<std::string> ged_selection_paths_private(struct ged *);

GedSceneBackend *ged_scene_classic_create_private(struct ged *gedp);
using GedSceneFactory = GedSceneBackend *(*)(struct ged *);

/* In-tree adapter boundary. A factory is bound to the GED owner, so an
 * open after closedb can reconstruct the same kind of scene. No live
 * renderer may be replaced, and there is no process-wide registration. */
GED_EXPORT int ged_scene_install_private(struct ged *, GedSceneFactory);
GED_EXPORT GedSceneBackend *ged_scene_get_private(struct ged *, GedSceneFactory);

#endif
