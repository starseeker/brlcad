/*                        S C E N E . C P P
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 *
 * This library is free software; you can redistribute it and/or modify it
 * under the terms of the GNU Lesser General Public License version 2.1.
 */
/** @file scene.cpp */

#include "common.h"

#include <algorithm>
#include <exception>
#include <iterator>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <tuple>
#include <vector>
#include <string>

#include "bu/vls.h"
#include "bvs/context.h"
#include "bvs/navigation.h"
#include "bvs/view.h"
#include "ged.h"
#include "ged/database.h"
#include "ged/db_index.h"
#include "ged/obol.h"
#include "ged/scene.h"
#include "ged/selection.h"
#include "BObol/BDatabaseSource.h"
#include "BObol/BInit.h"
#include "BObol/BSceneController.h"
#include "BObol/BSceneGroup.h"
#include "BObol/BViewController.h"
#include "BObol/BViewQuery.h"

#include "./faceplate.h"
#include "../libged/ged_camera.h"
#include "../libged/ged_scene_backend_private.h"

namespace {

using Mode = enum ged_scene_draw_mode;
struct Key {
    std::string path;
    Mode mode;

    bool operator<(const Key &other) const
    {
	return std::tie(path, mode) < std::tie(other.path, other.mode);
    }

    bool operator==(const Key &other) const
    {
	return path == other.path && mode == other.mode;
    }
};

using Intents = std::map<Key, ged_scene_style>;
using Paths = std::set<std::string>;

size_t
visit_paths(const Paths &paths, ged_scene_path_func_t callback, void *data)
{
    if (!callback)
	return paths.size();
    size_t count = 0;
    for (const auto &path : paths) {
	++count;
	if (!callback(path.c_str(), data))
	    break;
    }
    return count;
}

std::string
path_name(const char *path)
{
    while (*path == '/')
	++path;
    return path;
}

bool
covers(const std::string &root, const std::string &path)
{
    return root == path || (path.size() > root.size() && path[root.size()] == '/' &&
	    path.compare(0, root.size(), root) == 0);
}

bool
matches(Mode mode, const Key &key)
{
    return mode == GED_SCENE_DRAW_DEFAULT || mode == key.mode;
}

std::string
instance_key(const Key &key)
{
    return std::to_string(key.mode) + ":" + key.path;
}

bool
same_appearance(const ged_scene_style &a, const ged_scene_style &b)
{
    return EQUAL(a.opacity, b.opacity) && a.line_width == b.line_width &&
	a.color_override == b.color_override && (!a.color_override ||
	    std::equal(std::begin(a.color), std::end(a.color), b.color));
}

int
representation(Mode mode)
{
    switch (mode) {
	case GED_SCENE_DRAW_WIRE: return SoBRLDatabaseSource::REPRESENTATION_WIRE;
	case GED_SCENE_DRAW_SHADED_BOTS: return SoBRLDatabaseSource::REPRESENTATION_SHADED_BOTS;
	case GED_SCENE_DRAW_SHADED: return SoBRLDatabaseSource::REPRESENTATION_SHADED;
	case GED_SCENE_DRAW_EVALUATED_WIRE: return SoBRLDatabaseSource::REPRESENTATION_EVAL_WIRE;
	case GED_SCENE_DRAW_HIDDEN_LINE: return SoBRLDatabaseSource::REPRESENTATION_HIDDEN_LINE;
	case GED_SCENE_DRAW_EVALUATED_POINTS: return SoBRLDatabaseSource::REPRESENTATION_EVAL_POINTS;
	default: return SoBRLDatabaseSource::REPRESENTATION_DEFAULT;
    }
}

// Keep the command record independent of the layout of the BVS faceplate.
template <typename Dest, typename Source>
static void
copy_rectangle(Dest &dst, const Source &src)
{
    dst.active = src.active;
    dst.draw = src.draw;
    dst.line_width = src.line_width;
    dst.line_style = src.line_style;
    V2MOVE(dst.pos, src.pos);
    V2MOVE(dst.dim, src.dim);
    dst.x = src.x;
    dst.y = src.y;
    dst.width = src.width;
    dst.height = src.height;
    VMOVE(dst.bg, src.bg);
    VMOVE(dst.color, src.color);
    V2MOVE(dst.cdim, src.cdim);
    dst.aspect = src.aspect;
}

template <typename Dest, typename Source>
static void
copy_axes(Dest &dst, const Source &src)
{
    dst.draw = src.draw;
    VMOVE(dst.axes_pos, src.axes_pos);
    dst.axes_size = src.axes_size;
    dst.line_width = src.line_width;
    VMOVE(dst.axes_color, src.axes_color);
    dst.pos_only = src.pos_only;
    dst.label_flag = src.label_flag;
    VMOVE(dst.label_color, src.label_color);
    dst.triple_color = src.triple_color;
    dst.tick_enabled = src.tick_enabled;
    dst.tick_length = src.tick_length;
    dst.tick_major_length = src.tick_major_length;
    dst.tick_interval = src.tick_interval;
    dst.ticks_per_major = src.ticks_per_major;
    dst.tick_threshold = src.tick_threshold;
    VMOVE(dst.tick_color, src.tick_color);
    VMOVE(dst.tick_major_color, src.tick_major_color);
}

template <typename Dest, typename Source>
static void
copy_indicator(Dest &dst, const Source &src)
{
    dst.gos_draw = src.gos_draw;
    VMOVE(dst.gos_line_color, src.gos_line_color);
    VMOVE(dst.gos_text_color, src.gos_text_color);
    dst.gos_font_size = src.gos_font_size;
}

template <typename Dest, typename Source>
static void
copy_faceplate(Dest &dst, const Source &src)
{
    dst.framebuffer_mode = src.framebuffer_mode;
    dst.grid.rc = src.grid.rc;
    dst.grid.draw = src.grid.draw;
    dst.grid.adaptive = src.grid.adaptive;
    dst.grid.snap = src.grid.snap;
    VMOVE(dst.grid.anchor, src.grid.anchor);
    dst.grid.res_h = src.grid.res_h;
    dst.grid.res_v = src.grid.res_v;
    dst.grid.res_major_h = src.grid.res_major_h;
    dst.grid.res_major_v = src.grid.res_major_v;
    VMOVE(dst.grid.color, src.grid.color);
    dst.params.draw = src.params.draw;
    dst.params.draw_size = src.params.draw_size;
    dst.params.draw_center = src.params.draw_center;
    dst.params.draw_az = src.params.draw_az;
    dst.params.draw_el = src.params.draw_el;
    dst.params.draw_tw = src.params.draw_tw;
    dst.params.draw_fps = src.params.draw_fps;
    VMOVE(dst.params.color, src.params.color);
    dst.params.font_size = src.params.font_size;
    copy_axes(dst.view_axes, src.view_axes);
    copy_axes(dst.model_axes, src.model_axes);
    copy_indicator(dst.center_dot, src.center_dot);
    copy_indicator(dst.scale_overlay, src.scale_overlay);
    copy_rectangle(dst.interactive_rect, src.interactive_rect);
}

/* The GED view is only a scope and lifetime token. Cameras and modeled
 * geometry are owned entirely by libbvs and libBObol. */
struct View {
    std::unique_ptr<bvs_context, decltype(&bvs_context_destroy)> context{
	bvs_context_create(), bvs_context_destroy};
    BObolViewController controller;
    uint64_t faceplate_revision = 0;

    bool sync()
    {
	auto *v = bvs_context_view(context.get());
	if (!v || v->width <= 0 || v->height <= 0 ||
		!controller.syncCameraFromViewContext(context.get()))
	    return false;
	if (faceplate_revision == v->frame_revision)
	    return true;

	// Sample on changes only. Updating the FPS label must never
	// schedule a second frame just to measure the first one.
	bvs_view_frametime_set(v, controller.getDisplayedPresentationIntervalNanoseconds());
	if (!ged_obol_publish_faceplate(controller, context.get()))
	    return false;
	faceplate_revision = v->frame_revision;
	return true;
    }

    // Publish one frame for a compound command. Restore the camera and
    // knob baselines together if any step or controller preparation fails.
    template <typename Apply>
    bool edit_camera(bvs_view *v, Apply apply)
    {
	struct CameraEdit {
	    bvs_view *view;
	    bvs_view previous;
	    bool committed = false;
	    explicit CameraEdit(bvs_view *target) : view(target)
	    {
		bvs_view_init(&previous);
		bvs_view_copy(&previous, view);
	    }
	    ~CameraEdit()
	    {
		if (!committed)
		    bvs_view_copy(view, &previous);
		bvs_view_clear(&previous);
	    }
	} edit(v);

	if (!apply())
	    return false;
	edit.committed = controller.syncCameraFromViewContext(context.get());
	return edit.committed;
    }

    bool camera(ged_camera &cam, unsigned int fields)
    {
	auto *v = bvs_context_view(context.get());
	if (!v)
	    return false;
	if (fields == GED_CAMERA_READ) {
	    cam.size = bvs_view_size_get(v);
	    cam.scale = bvs_view_scale_get(v);
	    cam.perspective = bvs_view_perspective_get(v);
	    cam.zclip = bvs_view_zclip_get(v);
	    cam.rotate_about = bvs_view_rotate_about_get(v);
	    cam.coord = bvs_view_coord_get(v);
	    return bvs_view_center_get(cam.center, v) && bvs_view_aet_get(cam.aet, v) &&
		bvs_view_rotation_get(cam.rotation, v) && bvs_view_model2view_get(cam.model2view, v) &&
		bvs_view_view2model_get(cam.view2model, v) && bvs_view_keypoint_get(cam.keypoint, v) &&
		bvs_view_eye_pos_get(cam.eye_pos, v) && bvs_view_pmat_get(cam.projection, v);
	}

	return edit_camera(v, [&]() {
	    if ((fields & GED_CAMERA_KEYPOINT) && !bvs_view_keypoint_set(v, cam.keypoint))
		return false;
	    if ((fields & GED_CAMERA_ROTATE_ABOUT) && !bvs_view_rotate_about_set(v, cam.rotate_about))
		return false;
	    if ((fields & GED_CAMERA_CENTER) && !bvs_view_center_set(v, cam.center))
		return false;
	    if ((fields & GED_CAMERA_ROTATION) && !bvs_view_rotation_set(v, cam.rotation))
		return false;
	    if ((fields & GED_CAMERA_AET) && !bvs_view_aet_set(v, cam.aet))
		return false;
	    if ((fields & GED_CAMERA_SIZE) && !bvs_view_size_set(v, cam.size))
		return false;
	    if ((fields & GED_CAMERA_EYE_POS) && !bvs_view_eye_pos_set(v, cam.eye_pos))
		return false;
	    if ((fields & GED_CAMERA_PERSPECTIVE) && !bvs_view_perspective_set(v, cam.perspective))
		return false;
	    if (fields & (GED_CAMERA_PROJECTION | GED_CAMERA_PERSPECTIVE | GED_CAMERA_EYE_POS))
		return bvs_view_pmat_set(v, cam.projection) != 0;
	    return true;
	});
    }

    bool knobs(ged_knob_request &req)
    {
	auto *v = bvs_context_view(context.get());
	if (!v)
	    return false;
	if (!req.count) {
	    bvs_knob_values values;
	    if (!bvs_knob_values_get(&values, v))
		return false;
	    VMOVE(req.rotation, values.rate_rotation);
	    VMOVE(req.translation, values.rate_translation);
	    req.scale = values.rate_scale;
	    VMOVE(req.absolute_rotation, values.absolute_rotation);
	    VMOVE(req.absolute_translation, values.absolute_translation);
	    req.absolute_scale = values.absolute_scale;
	    return true;
	}

	return edit_camera(v, [&]() {
	    if (!bvs_view_unit_conversion_set(v, req.local2base, req.base2local))
		return false;
	    vect_t rot = VINIT_ZERO, tra = VINIT_ZERO;
	    int rotate = 0, translate = 0;
	    for (size_t i = 0; i < req.count; ++i) {
		const auto &change = req.changes[i];
		if (change.op == GED_KNOB_RESET) {
		    if (!bvs_knobs_reset(&v->knobs, BVS_KNOBS_RATE))
			return false;
		} else if (change.op == GED_KNOB_CALIBRATE) {
		    if (!bvs_knobs_calibrate(v))
			return false;
		} else if (bvs_knobs_cmd_process(&rot, &rotate, &tra, &translate, v, change.name,
			change.value, req.origin, req.model, req.increment) != BRLCAD_OK) {
		    return false;
		}
	    }
	    if (translate && !bvs_knobs_translate(v, tra, req.model))
		return false;
	    if (rotate && !bvs_knobs_rotate(v, rot, req.origin, req.model ? 'm' : 'v',
		    nullptr, req.origin == 'k' ? v->keypoint : nullptr))
		return false;
	    return bvs_knobs_update_rate_flags(v) != 0;
	});
    }

    bool fit(const point_t lo, const point_t hi, double scale)
    {
	return bvs_view_autoview_bounds(bvs_context_view(context.get()), scale, lo, hi) &&
	    controller.syncCameraFromViewContext(context.get());
    }

    bool fit(const SbBox3f &bounds, double scale = BVS_AUTOVIEW_SCALE_DEFAULT)
    {
	if (bounds.isEmpty())
	    return false;
	point_t lo, hi;
	VMOVE(lo, bounds.getMin());
	VMOVE(hi, bounds.getMax());
	return fit(lo, hi, scale);
    }
};

std::string
parent_path(const std::string &path)
{
    const auto slash = path.rfind('/');
    return slash == std::string::npos ? std::string() : path.substr(0, slash);
}

// Keep only the selection relevant to this draw intent. A selected parent
// covers the entire source, even if the child was drawn independently.
std::vector<SbString>
source_selection(const std::string &root, const Paths &selected)
{
    if (selected.empty())
	return {};
    for (auto path = root; !path.empty(); path = parent_path(path)) {
	if (selected.count(path))
	    return {SbString(root.c_str())};
    }

    std::vector<SbString> paths;
    for (auto it = selected.lower_bound(root + "/"); it != selected.end() && covers(root, *it); ++it)
	paths.emplace_back(it->c_str());
    return paths;
}

int
present_selection(BObolSceneController &scene, const Key &key, const std::vector<SbString> &paths)
{
    const std::string identity = instance_key(key);
    auto *node = scene.findDatabaseSourceInstance(identity.c_str());
    if (!node)
	return -1;
    if (node->getCompactInstanceCount())
	return scene.syncDatabaseSourceInstanceCompactSelectedPaths(identity.c_str(), paths);

    // Noncompact sources expose one display state for their entire draw.
    BObolDatabaseSourceDisplayPatch patch;
    patch.selectedValid = TRUE;
    patch.selected = !paths.empty();
    return scene.setDatabaseSourceInstanceDisplayPatch(identity.c_str(), patch);
}

struct Scope {
    BObolSceneController scene{new SoBRLSceneGroup};
    Intents intents;
    uint32_t revision = 0;

    SoBRLDatabaseSource *source(const Key &key) const
    {
	return scene.findDatabaseSourceInstance(instance_key(key).c_str());
    }

    // Walk the intent index by path rather than scanning every drawn
    // object when a user selects one occurrence in a large scene.
    std::set<Key> selection_targets(const Paths &delta) const
    {
	std::set<Key> targets;
	for (const auto &path : delta) {
	    // An assembly can be drawn through one or more ancestor roots.
	    for (auto root = path; !root.empty(); root = parent_path(root)) {
		auto it = intents.lower_bound({root, GED_SCENE_DRAW_DEFAULT});
		while (it != intents.end() && it->first.path == root) {
		    targets.insert(it->first);
		    ++it;
		}
	    }
	    // A selected parent also covers independently drawn children.
	    auto it = intents.lower_bound({path + "/", GED_SCENE_DRAW_DEFAULT});
	    while (it != intents.end() && covers(path, it->first.path)) {
		targets.insert(it->first);
		++it;
	    }
	}
	return targets;
    }

    bool contains(const Key &key, const std::string &path) const
    {
	auto *node = source(key);
	if (!node)
	    return false;
	if (node->getCompactInstanceCountForPath(path.c_str()))
	    return true;
	for (int i = 0; i < node->getRealizedShapeSummaryCount(); ++i) {
	    BObolRealizedShapeSummary summary;
	    if (node->getRealizedShapeSummary(i, summary) && covers(path, path_name(summary.path.getString())))
		return true;
	}
	return false;
    }

    /* Read the retained occurrence stream, including non-compact shapes.
     * A callback can edit the scene, so collect before invoking it. */
    std::set<std::string> occurrences(const Key &key) const
    {
	std::set<std::string> paths;
	auto *node = source(key);
	if (!node)
	    return paths;
	for (int i = 0; i < node->getCompactInstanceCount(); ++i) {
	    BObolCompactInstanceHandle handle;
	    BObolCompactInstanceSummary summary;
	    if (node->getCompactInstanceHandle(i, handle) &&
		    node->getCompactInstanceSummary(handle, summary))
		paths.insert(path_name(summary.path.getString()));
	}
	for (int i = 0; i < node->getRealizedShapeSummaryCount(); ++i) {
	    BObolRealizedShapeSummary summary;
	    if (node->getRealizedShapeSummary(i, summary))
		paths.insert(path_name(summary.path.getString()));
	}
	return paths;
    }
};

/* Walk reverse uses once per changed object, without expanding every
 * occurrence in a large assembly. Removed names may no longer have index
 * records, so reconcile all retained roots after removals and renames. */
bool
affected_roots(struct ged *gedp, const ged_db_change_batch &change, std::set<std::string> &roots)
{
    if (change.rebuild || !change.removed.empty() || !change.renamed.empty())
	return false;
    roots = change.modified;
    roots.insert(change.added.begin(), change.added.end());
    std::vector<ged_db_index_id> pending;
    for (const auto &name : roots) {
	ged_db_index_id id;
	if (!ged_db_index_path_resolve(gedp, name.c_str(), &id, 1))
	    return false;
	pending.push_back(id);
    }
    while (!pending.empty()) {
	const auto id = pending.back();
	pending.pop_back();
	const auto count = ged_db_index_object_use_count(gedp, id);
	for (size_t row = 0; row < count; ++row) {
	    ged_db_index_use use;
	    if (!ged_db_index_object_use_at(gedp, id, row, &use) || !use.parent.name)
		return false;
	    if (roots.insert(use.parent.name).second)
		pending.push_back(use.parent.id);
	}
    }
    return true;
}

class ObolScene final : public GedSceneBackend {
    public:
	explicit ObolScene(struct ged *owner) : gedp(owner), selected(ged_selection_paths_private(owner))
	{
	    bobol_init(nullptr);
	}

	~ObolScene() override
	{
	    for (auto &entry : views) {
		entry.first->gv_release_callback = nullptr;
		entry.first->gv_release_data = nullptr;
	    }
	}

	View *bind(ged_view_context *view)
	{
	    if (!view || view->vset != &gedp->ged_views ||
		(view->gv_release_callback && view->gv_release_data != this))
		return nullptr;

	    Scope &group = scopes[scope_key(view)];
	    auto it = views.find(view);
	    const bool first = it == views.end();
	    if (first) {
		it = views.emplace(view, std::make_unique<View>()).first;
		view->gv_release_callback = releasing;
		view->gv_release_data = this;
	    }
	    auto &slot = it->second;
	    if (slot->controller.getSceneRoot() != group.scene.getSceneRoot()) {
		slot->controller.getSceneController()->shareRealizationRepository(&group.scene);
		slot->controller.setSceneRoot(group.scene.getSceneRoot());
	    }
	    // A quadrant can join a populated scene after the initial draw.
	    if (first && !group.intents.empty()) {
		SbBox3f bounds;
		if (group.scene.getDatabaseSourceBounds(bounds, TRUE))
		    slot->fit(bounds);
	    }
	    return slot.get();
	}

	size_t visit(ged_view_context *view, Mode mode, enum ged_scene_path_listing listing,
		ged_scene_path_func_t callback, void *data) override
	{
	    const auto *group = find_scope(view);
	    if (!group)
		return 0;
	    std::set<std::string> paths;
	    for (const auto &entry : group->intents) {
		if (!matches(mode, entry.first))
		    continue;
		if (listing == GED_SCENE_PATHS_DRAW_INTENTS) {
		    paths.insert(entry.first.path);
		} else {
		    auto leaves = group->occurrences(entry.first);
		    paths.insert(leaves.begin(), leaves.end());
		}
	    }
	    return visit_paths(paths, callback, data);
	}

	enum ged_scene_path_state state(ged_view_context *view, const char *name, Mode mode) override
	{
	    const auto *group = find_scope(view);
	    if (!group)
		return GED_SCENE_PATH_NOT_DRAWN;
	    const std::string path = path_name(name);
	    bool partial = false;
	    for (const auto &entry : group->intents) {
		if (!matches(mode, entry.first))
		    continue;
		const auto &root = entry.first.path;
		if (root == path)
		    return GED_SCENE_PATH_DRAWN;
		if (covers(root, path) && group->contains(entry.first, path))
		    return GED_SCENE_PATH_DRAWN;
		partial |= covers(path, root);
	    }
	    return partial ? GED_SCENE_PATH_PARTIALLY_DRAWN : GED_SCENE_PATH_NOT_DRAWN;
	}

	enum ged_scene_path_state state_ids(ged_view_context *view, const unsigned long long *ids,
		size_t count, Mode mode) override
	{
	    struct bu_vls path = BU_VLS_INIT_ZERO;
	    const bool valid = ged_db_index_path_print(gedp, &path, ids, count, 0, 0);
	    const auto result = valid ? state(view, bu_vls_cstr(&path), mode) : GED_SCENE_PATH_NOT_DRAWN;
	    bu_vls_free(&path);
	    return result;
	}

	bool selection_sync() override
	{
	    auto next = ged_selection_paths_private(gedp);
	    Paths delta;
	    std::set_symmetric_difference(next.begin(), next.end(), selected.begin(), selected.end(),
		    std::inserter(delta, delta.end()));
	    if (delta.empty())
		return false;

	    bool changed = false;
	    for (auto &entry : scopes) {
		auto &group = entry.second;
		bool repaint = false;
		for (const auto &key : group.selection_targets(delta)) {
		    const int ret = present_selection(group.scene, key, source_selection(key.path, next));
		    if (ret < 0) {
			bu_log("Unable to present selection on %s\n", key.path.c_str());
			return false;
		    }
		    repaint |= ret > 0;
		}
		// The scope owns the shared scene, while each view owns its
		// own presentation queue and may have a completed frame cached.
		if (repaint) {
		    for (auto &view : views) {
			auto &controller = view.second->controller;
			if (controller.getSceneRoot() == group.scene.getSceneRoot())
			    controller.requestExactCadPresentationRender("ged-selection");
		    }
		    changed = true;
		}
	    }
	    selected.swap(next);
	    return changed;
	}

	bool camera(ged_view_context *view, ged_camera &cam, unsigned int fields) override
	{
	    auto *slot = bind(view);
	    return slot && slot->camera(cam, fields);
	}

	bool faceplate(ged_view_context *view, ged_faceplate &fp, ged_faceplate_op op) override
	{
	    auto *slot = bind(view);
	    if (!slot)
		return false;
	    auto *v = bvs_context_view(slot->context.get());
	    if (!v)
		return false;
	    if (op == GED_FACEPLATE_READ) {
		copy_faceplate(fp, *v);
	    } else {
		copy_faceplate(*v, fp);
		bvs_view_frame_revision_bump(v);
		slot->controller.requestPresentationRender("ged-faceplate");
	    }
	    return true;
	}

	bool knobs(ged_view_context *view, ged_knob_request &req) override
	{
	    auto *slot = bind(view);
	    return slot && slot->knobs(req);
	}

	bool bounds(ged_view_context *view, point_t lo, point_t hi) override
	{
	    auto *group = find_scope(view);
	    SbBox3f box;
	    if (!group || !group->scene.getDatabaseSourceBounds(box, TRUE) || box.isEmpty())
		return false;
	    VMOVE(lo, box.getMin());
	    VMOVE(hi, box.getMax());
	    return true;
	}

	bool autoview(ged_view_context *view, double scale, bool, const point_t lo, const point_t hi) override
	{
	    auto *slot = bind(view);
	    if (!slot)
		return false;
	    if (lo && hi)
		return slot->fit(lo, hi, scale);
	    SbBox3f bounds;
	    auto &group = scopes.at(scope_key(view));
	    return group.intents.empty() ||
		(group.scene.getDatabaseSourceBounds(bounds, TRUE) && slot->fit(bounds, scale));
	}

	int draw(const ged_scene_draw_request &request) override
	{
	    if (!bind(request.view))
		return -1;
	    auto &group = scopes.at(scope_key(request.view));
	    Intents next = group.intents;
	    for (size_t i = 0; i < request.path_count; ++i) {
		const auto path = path_name(request.paths[i]);
		if (!request.style.mixed_modes) {
		    auto it = next.lower_bound({path, GED_SCENE_DRAW_DEFAULT});
		    while (it != next.end() && it->first.path == path)
			it = next.erase(it);
		}
		next[{path, request.style.draw_mode}] = request.style;
	    }
	    return publish(group, next, {}, request.autoview && group.intents.empty());
	}

	int erase(const ged_scene_erase_request &request) override
	{
	    auto *group = find_scope(request.view);
	    if (!group)
		return request.view->vset == &gedp->ged_views ? 0 : -1;
	    const auto path = path_name(request.path);
	    Intents next;
	    for (const auto &entry : group->intents) {
		const auto &key = entry.first;
		if (matches(request.draw_mode, key)) {
		    if (key.path == path || (request.match == GED_SCENE_ERASE_SUBTREE &&
			    covers(path, key.path)))
			continue;
		    if (request.match == GED_SCENE_ERASE_SUBTREE && covers(key.path, path) &&
			    group->contains(key, path)) {
			for (const auto &leaf : group->occurrences(key))
			    if (!covers(path, leaf))
				next[{leaf, key.mode}] = entry.second;
			continue;
		    }
		}
		next.insert(entry);
	    }
	    return publish(*group, next, {}, false);
	}

	int clear(ged_view_context *view) override
	{
	    if (view && view->vset != &gedp->ged_views)
		return -1;
	    int changed = 0;
	    for (auto &entry : scopes) {
		if (view && scope_key(view) != entry.first)
		    continue;
		Intents empty;
		const int ret = publish(entry.second, empty, {}, false);
		if (ret < 0)
		    return ret;
		changed |= ret;
	    }
	    return changed;
	}

	int update(const ged_scene_redraw_request &request, bool regenerate, size_t &groups) override
	{
	    if (request.view && !bind(request.view))
		return -GED_SCENE_NOT_FOUND;
	    int changed = 0;
	    for (auto &entry : scopes) {
		if (request.view && scope_key(request.view) != entry.first)
		    continue;
		++groups;
		if (!regenerate && !request.path_count)
		    continue;
		auto next = entry.second.intents;
		std::set<Key> refresh;
		for (const auto &intent : next) {
		    if (!request.path_count)
			refresh.insert(intent.first);
		    for (size_t i = 0; i < request.path_count; ++i) {
			const auto path = path_name(request.paths[i]);
			if (covers(path, intent.first.path) || covers(intent.first.path, path))
			    refresh.insert(intent.first);
		    }
		}
		const int ret = publish(entry.second, next, refresh, false);
		if (ret < 0)
		    return ret;
		changed |= ret;
	    }
	    return changed;
	}

	unsigned int database_changed(const ged_db_change_batch &change) override
	{
	    unsigned int effects = GED_DB_CHANGE_EFFECT_DATABASE;
	    // Invalidate hierarchy indexes and prune stale paths before a
	    // replacement source can inherit selection from the old database.
	    if (!selected.empty()) {
		ged_selection_recompute(gedp, nullptr);
		ged_selection_recompute_matching(gedp, "*");
	    }
	    if (scopes.empty())
		return effects;
	    std::set<std::string> affected;
	    const bool indexed = affected_roots(gedp, change, affected);
	    for (auto &entry : scopes) {
		Intents next;
		std::set<Key> refresh;
		for (const auto &intent : entry.second.intents) {
		    auto key = intent.first;
		    const auto root = key.path.substr(0, key.path.find('/'));
		    if (indexed && !affected.count(root)) {
			next.insert(intent);
			continue;
		    }
		    const auto rename = change.renamed.find(root);
		    if (rename != change.renamed.end())
			key.path.replace(0, root.size(), rename->second);
		    /* A deleted root can remain indexed as a dangling child
		     * of another combination. Only live objects can be drawn. */
		    const auto &current = rename == change.renamed.end() ? root : rename->second;
		    if (!db_lookup(gedp->dbip, current.c_str(), LOOKUP_QUIET) ||
			    !ged_db_index_path_exists(gedp, key.path.c_str()))
			continue;
		    next.emplace(key, intent.second);
		    refresh.insert(key);
		}
		const int ret = publish(entry.second, next, refresh, false);
		if (ret < 0)
		    return effects | GED_DB_CHANGE_EFFECT_ERROR;
		if (ret)
		    effects |= GED_DB_CHANGE_EFFECT_VIEW;
	    }
	    return effects;
	}

    private:
	struct ged *gedp;
	Paths selected;
	std::map<ged_view_context *, Scope> scopes;
	std::map<ged_view_context *, std::unique_ptr<View>> views;

	static ged_view_context *scope_key(ged_view_context *view)
	{
	    return view->independent ? view : nullptr;
	}

	Scope *find_scope(ged_view_context *view)
	{
	    if (!view || view->vset != &gedp->ged_views)
		return nullptr;
	    auto it = scopes.find(scope_key(view));
	    return it == scopes.end() ? nullptr : &it->second;
	}

	static void releasing(struct bview *view, void *data)
	{
	    auto *owner = static_cast<ObolScene *>(data);
	    owner->views.erase(view);
	    owner->scopes.erase(view);
	}

	/* Realize the changed sources off the live graph. A failed batch leaves
	 * the published scene, its camera and GED revision untouched. */
	int publish(Scope &group, Intents &next, const std::set<Key> &refresh, bool fit)
	{
	    if (next.size() == group.intents.size() && refresh.empty() &&
		    std::equal(next.begin(), next.end(), group.intents.begin(),
			[](const Intents::value_type &a, const Intents::value_type &b) {
			    return a.first == b.first && same_appearance(a.second, b.second);
			}))
		return 0;
	    if (group.revision == std::numeric_limits<uint32_t>::max())
		return -1;
	    BObolSceneController staged(new SoBRLSceneGroup);
	    staged.shareRealizationRepository(&group.scene);
	    for (const auto &entry : next) {
		const auto &key = entry.first;
		const auto &style = entry.second;
		const auto old = group.intents.find(key);
		if (!refresh.count(key) && old != group.intents.end() &&
			same_appearance(old->second, style)) {
		    if (staged.appendChildToGroup("", group.source(key)) < 0)
			return -1;
		    continue;
		}

		BObolDatabaseSourcePublishState source;
		const std::string identity = instance_key(key);
		source.sourceInstanceKey = identity.c_str();
		source.sourcePath = key.path.c_str();
		source.database = gedp->dbip;
		source.sourceRevisionValid = TRUE;
		source.sourceRevision = group.revision + 1;
		source.drawMode = (key.mode == GED_SCENE_DRAW_SHADED ||
			key.mode == GED_SCENE_DRAW_SHADED_BOTS) ?
		    SoBRLDatabaseSource::SHADED : SoBRLDatabaseSource::WIREFRAME;
		source.representationMode = representation(key.mode);
		source.lineWidth = style.line_width;
		source.transparency = static_cast<float>(1.0 - style.opacity);
		source.colorOverride = style.color_override;
		if (style.color_override) {
		    constexpr float max_channel = std::numeric_limits<unsigned char>::max();
		    source.color.setValue(style.color[0] / max_channel,
			    style.color[1] / max_channel, style.color[2] / max_channel);
		}
		if (staged.publishDatabaseSourceInstance(source) < 0)
		    return -1;
	    }
	    if (!next.empty() && !staged.realizePending())
		return -1;

	    // Recreated sources inherit semantic selection before publication.
	    // Reused nodes still belong to the live graph and must stay untouched.
	    if (!selected.empty()) {
		for (const auto &entry : next) {
		    const auto &key = entry.first;
		    if (staged.findDatabaseSourceInstance(instance_key(key).c_str()) == group.source(key))
			continue;
		    auto paths = source_selection(key.path, selected);
		    if (!paths.empty() && present_selection(staged, key, paths) < 0)
			return -1;
		}
	    }

	    group.scene.setSceneRoot(staged.getSceneRoot());
	    group.intents.swap(next);
	    ++group.revision;
	    SbBox3f bounds;
	    if (fit)
		group.scene.getDatabaseSourceBounds(bounds, TRUE);
	    for (auto &entry : views) {
		if (find_scope(entry.first) != &group)
		    continue;
		entry.second->controller.setSceneRoot(group.scene.getSceneRoot());
		if (fit)
		    entry.second->fit(bounds);
	    }
	    return 1;
	}
};

GedSceneBackend *
make_scene(struct ged *gedp)
{
    return new ObolScene(gedp);
}

View *
lookup_view(struct ged *gedp, ged_view_context *view)
{
    auto *scene = static_cast<ObolScene *>(ged_scene_get_private(gedp, make_scene));
    try {
	if (!scene)
	    return nullptr;
	if (!view)
	    view = gedp->ged_gvp;
	auto *slot = scene->bind(view);
	auto *v = slot ? bvs_context_view(slot->context.get()) : nullptr;
	if (!v)
	    return nullptr;

	// Resolve session metadata when the host acquires the view. Internal
	// command lookups must leave the frame untouched on validation errors.
	if (!BU_STR_EQUAL(bu_vls_cstr(&v->name), bu_vls_cstr(&view->gv_name)))
	    bvs_view_name_set(v, bu_vls_cstr(&view->gv_name));
	const auto *dbip = gedp->dbip;
	if (dbip && (!EQUAL(v->local2base, dbip->dbi_local2base) ||
		    !EQUAL(v->base2local, dbip->dbi_base2local)))
	    bvs_view_unit_conversion_set(v, dbip->dbi_local2base, dbip->dbi_base2local);
	return slot;
    } catch (const std::exception &error) {
	bu_log("GED Obol view unavailable: %s\n", error.what());
	return nullptr;
    }
}

} // namespace

int
ged_obol_initialize(struct ged *gedp)
{
    return ged_scene_install_private(gedp, make_scene);
}

struct bvs_context *
ged_obol_view_context(struct ged *gedp, ged_view_context *view)
{
    auto *binding = lookup_view(gedp, view);
    return binding ? binding->context.get() : nullptr;
}

BObolViewController *
ged_obol_view_controller(struct ged *gedp, ged_view_context *view)
{
    auto *binding = lookup_view(gedp, view);
    return binding ? &binding->controller : nullptr;
}

int
ged_obol_view_sync(struct ged *gedp, ged_view_context *view)
{
    auto *binding = lookup_view(gedp, view);
    try {
	return binding && binding->sync();
    } catch (const std::exception &error) {
	bu_log("GED Obol view synchronization failed: %s\n", error.what());
	return 0;
    }
}

int
ged_obol_view_pick(struct ged *gedp, ged_view_context *view,
	int x0, int y0, int x1, int y1, ged_scene_path_func_t callback, void *data)
{
    auto *binding = lookup_view(gedp, view);
    try {
	if (!binding || !binding->sync())
	    return -1;
	auto *controller = &binding->controller;
	const auto size = controller->getViewportRegion().getViewportSizePixels();
	auto inside = [&](int x, int y) {
	    return x >= 0 && y >= 0 && x < size[0] && y < size[1];
	};
	if (!inside(x0, y0) || !inside(x1, y1))
	    return -1;

	// Display picks must never trigger exact mesh requests or librt prep.
	std::vector<BObolViewPickRecord> hits;
	if (x0 == x1 && y0 == y1) {
	    constexpr float radius_pixels = 1.0f;
	    bobol_view_pick_display_point(controller, x0, y0, radius_pixels, false, hits);
	} else {
	    bobol_view_pick_rectangle(controller, x0, y0, x1, y1, hits);
	    // A scene can mix compact occurrences and whole-source nodes.
	    std::vector<BObolViewPickRecord> sources;
	    bobol_view_pick_source_rectangle(controller, x0, y0, x1, y1, sources);
	    hits.insert(hits.end(), sources.begin(), sources.end());
	}

	// Exclude local features. Snapshot the paths before a callback is
	// allowed to change selection or replace the displayed scene.
	Paths paths;
	for (const auto &hit : hits) {
	    auto path = path_name(hit.detail.getPath().getString());
	    if (!path.empty() && ged_db_index_path_exists(gedp, path.c_str()))
		paths.insert(std::move(path));
	}
	return static_cast<int>(visit_paths(paths, callback, data));
    } catch (const std::exception &error) {
	bu_log("GED Obol pick failed: %s\n", error.what());
	return -1;
    }
}
