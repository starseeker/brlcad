/*            V I E W _ S T O R E _ P R I V A T E . H             
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 */

#ifndef BOBOL_VIEW_STORE_PRIVATE_H
#define BOBOL_VIEW_STORE_PRIVATE_H


#include "bu/str.h"

#include "BObol/BAxes.h"
#include "BObol/BEditPreview.h"
#include "BObol/BHUDLabelOverlay.h"
#include "BObol/BLineLayerOverlay.h"
#include "BObol/BLodRealization.h"
#include "BObol/BMeshShape.h"
#include "BObol/BSceneGroup.h"
#include "BObol/BViewController.h"
#include "BObol/BViewStore.h"
#include "BObol/BVListShape.h"
#include "identity_counter_private.h"
#include "view_controller_private.h"

#include "bg/line_layer.h"
#include "bg/plane.h"
#include "bg/polygon.h"
#include "bn/tol.h"
#include "rt/primitives/sketch.h"
#include "bu/malloc.h"

#include <Inventor/nodes/SoBaseColor.h>
#include <Inventor/nodes/SoDepthBuffer.h>
#include <Inventor/nodes/SoFont.h>
#include <Inventor/nodes/SoGroup.h>
#include <Inventor/nodes/SoSeparator.h>
#include <Inventor/nodes/SoText2.h>
#include <Inventor/nodes/SoTranslation.h>
#include <Inventor/annex/HUD/nodekits/SoHUDKit.h>
#include <Inventor/fields/SoMField.h>
#include <Inventor/misc/SoChildList.h>

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <exception>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>


inline std::atomic<uint64_t> store_reference_generation_counter(1);
inline constexpr const char *store_feature_controller_detach_reason =
    "view-feature-controller-detach";
inline constexpr const char *store_feature_controller_attach_reason =
    "view-feature-controller-attach";
inline constexpr const char *store_feature_publication_reason =
    "view-feature-store";
inline constexpr const char *store_feature_removal_reason =
    "view-feature-remove";
inline constexpr const char *store_feature_clear_reason =
    "view-feature-clear";
inline constexpr const char *store_feature_publication_command =
    "applyPublication";
inline constexpr const char *store_feature_custom_node_command =
    "publishCustomNode";
inline constexpr const char *store_feature_indexed_points_reason =
    "view-feature-indexed-face-points";
inline constexpr const char *store_feature_selected_primitives_reason =
    "view-feature-selected-primitives";
inline constexpr const char *store_feature_highlighted_primitives_reason =
    "view-feature-highlighted-primitives";
inline constexpr const char *store_feature_remove_command = "remove";
inline constexpr const char *store_feature_clear_command = "clear";

inline uint64_t
store_reference_generation_next(void)
{
    return bobol_atomic_nonzero_identity_take(
	store_reference_generation_counter);
}

inline void
store_revision_advance(uint64_t &revision)
{
    bobol_identity_advance(revision);
}

inline std::string
store_string(const SbString &s)
{
    const char *str = s.getString();
    return str ? std::string(str) : std::string();
}

inline std::string
store_owner_key(const BObolFeatureOwner *owner)
{
    if (!owner)
	return std::string();

    if (owner->ownerToken) {
	char buf[64] = {0};
	snprintf(buf, sizeof(buf), "T:%p", owner->ownerToken);
	return std::string(buf);
    }

    const char *id = owner->ownerId.getString();
    if (id && id[0])
	return std::string("I:") + id;

    return std::string();
}

inline std::string
store_owner_generation_key(const BObolFeatureOwner *owner)
{
    if (!owner)
	return std::string();

    if (owner->ownerToken) {
	char buf[64] = {0};
	snprintf(buf, sizeof(buf), "T:%p", owner->ownerToken);
	return std::string(buf);
    }

    const char *id = owner->ownerId.getString();
    const char *role = owner->ownerRole.getString();
    if ((id && id[0]) || (role && role[0]))
	return std::string("I:") + (id ? id : "") + "|R:" +
	       (role ? role : "");

    return std::string();
}

inline std::string
store_key(BObolFeatureScope scope,
	  const SbString &name,
	  const BObolFeatureOwner *owner = NULL)
{
    if (scope != BObolFeatureScope::Local)
	return std::string("S:") + store_string(name);

    return std::string("L:") + store_owner_key(owner) + ":" +
	   store_string(name);
}

inline SbBool
store_owner_matches(const BObolFeatureOwner &recordOwner,
		    const BObolFeatureOwner *queryOwner)
{
    if (!queryOwner)
	return TRUE;

    if (queryOwner->ownerToken)
	return recordOwner.ownerToken == queryOwner->ownerToken ? TRUE : FALSE;

    const char *queryId = queryOwner->ownerId.getString();
    if (queryId && queryId[0]) {
	const char *recordId = recordOwner.ownerId.getString();
	return recordId && bu_strcmp(recordId, queryId) == 0 ? TRUE : FALSE;
    }

    const char *queryRole = queryOwner->ownerRole.getString();
    if (queryRole && queryRole[0]) {
	const char *recordRole = recordOwner.ownerRole.getString();
	return recordRole && bu_strcmp(recordRole, queryRole) == 0 ? TRUE : FALSE;
    }

    return TRUE;
}

inline SbBool
store_overlay_equal(const BObolOverlayInfo &a, const BObolOverlayInfo &b)
{
    return a.isOverlay == b.isOverlay &&
	a.ownerToken == b.ownerToken &&
	a.role == b.role &&
	a.overlayClass == b.overlayClass &&
	a.lifecycle == b.lifecycle &&
	a.order == b.order &&
	a.sortOrder == b.sortOrder &&
	a.sourcePath == b.sourcePath ? TRUE : FALSE;
}

inline SbBool
store_selection_kind_matches(int recordKind, int queryKind)
{
    return queryKind == BOBOL_SELECTION_ALL || recordKind == queryKind ?
	   TRUE : FALSE;
}

inline int
store_selection_record_kind(int kind)
{
    return kind == BOBOL_SELECTION_ALL ?
	   BOBOL_SELECTION_SELECTED_PATH : kind;
}

inline unsigned int
store_scope_bit(BObolFeatureScope scope)
{
    return scope == BObolFeatureScope::Local ?
	   BOBOL_FEATURE_SCOPE_LOCAL : BOBOL_FEATURE_SCOPE_SHARED;
}

inline SbVec3f
store_vec3(const point_t p)
{
    return SbVec3f(static_cast<float>(p[X]),
		   static_cast<float>(p[Y]),
		   static_cast<float>(p[Z]));
}

inline void
store_point(point_t p, const SbVec3f &v)
{
    VSET(p, v[0], v[1], v[2]);
}

inline int32_t
store_shape_command(int32_t command)
{
    if (command == static_cast<int32_t>(BObolLineCommand::Point))
	return SoBRLVListShape::POINT;
    if (command == static_cast<int32_t>(BObolLineCommand::Draw))
	return SoBRLVListShape::DRAW;
    return SoBRLVListShape::MOVE;
}

inline std::vector<int32_t>
store_normalized_line_commands(const std::vector<SbVec3f> &points,
			       const std::vector<int32_t> &commands)
{
    std::vector<int32_t> normalized = commands;

    if (normalized.size() != points.size()) {
	normalized.assign(points.size(), static_cast<int32_t>(
			      BObolLineCommand::Draw));
	if (!normalized.empty())
	    normalized[0] = static_cast<int32_t>(BObolLineCommand::Move);
    }

    return normalized;
}

inline std::vector<int32_t>
store_shape_commands(const std::vector<int32_t> &commands)
{
    std::vector<int32_t> shapeCommands;
    shapeCommands.reserve(commands.size());
    for (size_t i = 0; i < commands.size(); i++)
	shapeCommands.push_back(store_shape_command(commands[i]));
    return shapeCommands;
}

inline int32_t
store_line_command_from_bg(int command, size_t pointIndex)
{
    switch (command) {
	case BG_GEOMETRY_LINE_MOVE:
	    return static_cast<int32_t>(BObolLineCommand::Move);
	case BG_GEOMETRY_LINE_DRAW:
	    return static_cast<int32_t>(BObolLineCommand::Draw);
	case BG_GEOMETRY_POINT_DRAW:
	    return static_cast<int32_t>(BObolLineCommand::Point);
	default:
	    break;
    }
    return pointIndex ? static_cast<int32_t>(BObolLineCommand::Draw) :
	   static_cast<int32_t>(BObolLineCommand::Move);
}

inline std::vector<BObolLineLayer>
store_line_layers_from_builder(const SbString &featureName,
			       const struct bg_line_layer_builder *builder)
{
    std::vector<BObolLineLayer> layers;
    const size_t layerCount = bg_line_layer_builder_layer_count(builder);
    layers.reserve(layerCount);

    for (size_t i = 0; i < layerCount; i++) {
	const struct bg_line_layer *bgLayer =
	    bg_line_layer_builder_layer_at(builder, i);
	const size_t pointCount = bg_line_layer_point_count(bgLayer);
	if (!bgLayer || !pointCount)
	    continue;

	BObolLineLayer layer;
	const char *layerName = bg_line_layer_name(bgLayer);
	std::string fullLayerName = store_string(featureName);
	if (layerName && layerName[0]) {
	    fullLayerName += "/";
	    fullLayerName += layerName;
	}
	layer.name = fullLayerName.c_str();
	layer.points.reserve(pointCount);
	layer.commands.reserve(pointCount);

	unsigned char r = 255;
	unsigned char g = 255;
	unsigned char b = 255;
	if (bg_line_layer_color(bgLayer, &r, &g, &b)) {
	    layer.style.hasColor = TRUE;
	    layer.style.color = SbColor(
				    static_cast<float>(r) / 255.0f,
				    static_cast<float>(g) / 255.0f,
				    static_cast<float>(b) / 255.0f);
	}

	const point_t *points = bg_line_layer_points(bgLayer);
	const int *commands = bg_line_layer_commands(bgLayer);
	for (size_t j = 0; j < pointCount; j++) {
	    if (points) {
		layer.points.push_back(SbVec3f(
					   static_cast<float>(points[j][0]),
					   static_cast<float>(points[j][1]),
					   static_cast<float>(points[j][2])));
	    }
	    const int command = commands ? commands[j] : -1;
	    layer.commands.push_back(store_line_command_from_bg(command, j));
	}

	if (!layer.points.empty())
	    layers.push_back(layer);
    }

    return layers;
}

inline void
store_apply_vlist_style(SoBRLVListShape *shape,
			const BObolFeatureStyle &style)
{
    if (!shape)
	return;
    if (style.hasVisible)
	shape->visible = style.visible;
    if (style.hasSelectable)
	shape->selectable = style.selectable;
    if (style.hasColor) {
	shape->colorOverride = TRUE;
	shape->color = style.color;
    }
    if (style.hasLineWidth)
	shape->lineWidth = style.lineWidth;
    if (style.hasLineStyle)
	shape->lineStyle = style.lineStyle;
    if (style.hasTransparency)
	shape->transparency = style.transparency;
}

inline void
store_apply_mesh_style(SoBRLMeshShape *shape,
		       const BObolFeatureStyle &style)
{
    if (!shape)
	return;
    if (style.hasVisible)
	shape->visible = style.visible;
    if (style.hasSelectable)
	shape->selectable = style.selectable;
    if (style.hasColor) {
	shape->colorOverride = TRUE;
	shape->color = style.color;
    }
    if (style.hasLineWidth)
	shape->lineWidth = style.lineWidth;
    if (style.hasLineStyle)
	shape->lineStyle = style.lineStyle;
    if (style.hasTransparency)
	shape->transparency = style.transparency;
}

inline void
store_apply_mesh_color(SoBRLMeshShape *shape, const SbColor &color)
{
    if (!shape)
	return;
    shape->colorOverride = TRUE;
    shape->color = color;
}

inline BObolFeatureStyle
store_merge_feature_style(const BObolFeatureStyle &base,
			  const BObolFeatureStyle &overrideStyle)
{
    BObolFeatureStyle out = base;
    if (overrideStyle.hasVisible) {
	out.hasVisible = TRUE;
	out.visible = overrideStyle.visible;
    }
    if (overrideStyle.hasSelectable) {
	out.hasSelectable = TRUE;
	out.selectable = overrideStyle.selectable;
    }
    if (overrideStyle.hasColor) {
	out.hasColor = TRUE;
	out.color = overrideStyle.color;
    }
    if (overrideStyle.hasLineWidth) {
	out.hasLineWidth = TRUE;
	out.lineWidth = overrideStyle.lineWidth;
    }
    if (overrideStyle.hasLineStyle) {
	out.hasLineStyle = TRUE;
	out.lineStyle = overrideStyle.lineStyle;
    }
    if (overrideStyle.hasTransparency) {
	out.hasTransparency = TRUE;
	out.transparency = overrideStyle.transparency;
    }
    if (overrideStyle.hasArrow) {
	out.hasArrow = TRUE;
	out.arrow = overrideStyle.arrow;
    }
    if (overrideStyle.hasArrowTip) {
	out.hasArrowTip = TRUE;
	out.arrowTipLength = overrideStyle.arrowTipLength;
	out.arrowTipWidth = overrideStyle.arrowTipWidth;
    }
    /* HUD is a whole-feature trait; a per-layer override can only turn it on. */
    if (overrideStyle.hud)
	out.hud = TRUE;
    return out;
}

inline void
store_sbcolor_to_bu(const SbColor &src, struct bu_color *dst)
{
    if (!dst)
	return;

    dst->buc_rgb[RED] = std::max(0.0f, std::min(1.0f, src[0]));
    dst->buc_rgb[GRN] = std::max(0.0f, std::min(1.0f, src[1]));
    dst->buc_rgb[BLU] = std::max(0.0f, std::min(1.0f, src[2]));
    dst->buc_rgb[ALP] = 0.0;
}

inline SbColor
store_bu_to_sbcolor(const struct bu_color &src)
{
    return SbColor(static_cast<float>(src.buc_rgb[RED]),
		   static_cast<float>(src.buc_rgb[GRN]),
		   static_cast<float>(src.buc_rgb[BLU]));
}

inline SoGroup *
store_controller_root_group(BObolViewController *controller)
{
    if (!controller)
	return NULL;

    SoNode *root = controller->getSceneRoot();
    if (!root || !root->isOfType(SoGroup::getClassTypeId()))
	return NULL;

    return static_cast<SoGroup *>(root);
}

inline void
store_detach_node(BObolViewController *controller, SoNode *node)
{
    SoGroup *group = store_controller_root_group(controller);
    if (!group || !node)
	return;

    for (int i = 0; i < group->getNumChildren(); i++) {
	if (group->getChild(i) == node) {
	    group->removeChild(i);
	    return;
	}
    }
}

inline void
store_attach_node(BObolViewController *controller, SoNode *node)
{
    SoGroup *group = store_controller_root_group(controller);
    if (group && node)
	group->addChild(node);
}

inline void
store_detach_node(SoGroup *group, SoNode *node)
{
    if (!group || !node)
	return;

    const int index = group->findChild(node);
    if (index >= 0)
	group->removeChild(index);
}

inline void
store_release_node(BObolViewController *controller, SoNode *node)
{
    if (!node)
	return;

    store_detach_node(controller, node);
    node->unref();
}

inline void
store_set_node(BObolViewController *controller, SoNode *&slot, SoNode *node)
{
    if (slot == node)
	return;

    if (slot)
	store_release_node(controller, slot);

    slot = node;
    if (slot) {
	slot->ref();
	store_attach_node(controller, slot);
    }
}




struct BObolFeatureStoreRecord {
    uint64_t id;
    uint64_t revision;
    SbString name;
    BObolFeatureKind kind;
    BObolFeatureScope scope;
    BObolFeatureStyle style;
    BObolFeatureOwner owner;
    BObolOverlayInfo overlay;
    std::vector<SbVec3f> points;
    std::vector<int32_t> commands;
    std::vector<int32_t> indices;
    std::vector<SbVec3f> normals;
    std::vector<BObolLabel> labels;
    std::vector<SbVec3f> axesCenters;
    float halfAxesSize;
    std::vector<BObolLineLayer> layers;
    std::vector<BObolFeatureMetadata> metadata;
    std::vector<BObolFeaturePrimitiveMetadata> primitiveMetadata;
    std::vector<int32_t> selectedPrimitives;
    std::vector<int32_t> highlightedPrimitives;
    SbString identity;
    SbString editIntentId;
    SbString editIntentRole;
    uint32_t sourceRevision;
    uint32_t inputsRevision;
    SbBool compactEdit;
    BObolCompactInstanceSummary compactSummary;
    SoNode *node;
    SoGroup *attachmentRoot;

    BObolFeatureStoreRecord(void) :
	id(0),
	revision(0),
	name(""),
	kind(BObolFeatureKind::Unknown),
	scope(BObolFeatureScope::Shared),
	style(),
	owner(),
	overlay(),
	points(),
	commands(),
	indices(),
	normals(),
	labels(),
	axesCenters(),
	halfAxesSize(1.0f),
	layers(),
	metadata(),
	primitiveMetadata(),
	selectedPrimitives(),
	highlightedPrimitives(),
	identity(""),
	editIntentId(""),
	editIntentRole(""),
	sourceRevision(0),
	inputsRevision(0),
	compactEdit(FALSE),
	compactSummary(),
	node(NULL),
	attachmentRoot(NULL)
    {
    }
};

SoBRLVListShape *store_vlist_node(const BObolFeatureStoreRecord &rec);

#endif /* BOBOL_VIEW_STORE_PRIVATE_H */

// Local Variables:
// tab-width: 8
// mode: C++
// c-basic-offset: 4
// indent-tabs-mode: t
// c-file-style: "stroustrup"
// End:
// ex: shiftwidth=4 tabstop=8
