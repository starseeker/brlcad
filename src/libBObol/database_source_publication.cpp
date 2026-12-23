/*      D A T A B A S E _ S O U R C E _ P U B L I C A T I O N . C P P
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 *
 * This library is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public License
 * version 2.1 as published by the Free Software Foundation.
 *
 * This library is distributed in the hope that it will be useful, but
 * WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 * Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public
 * License along with this file; see the file named COPYING for more
 * information.
 */

#include "common.h"
#include "scalar_publication_private.h"

#include "BObol/BDatabaseSource.h"
#include "BObol/BLodMeshShape.h"
#include "BObol/BMaterialObject.h"
#include "BObol/BMeshShape.h"
#include "BObol/BVListShape.h"
#include "cad_assembly_private.h"
#include "cad_normals_private.h"
#include "cad_publication_private.h"
#include "BObol/BMeshLodCache.h"
#include "database_source_mesh_geometry_private.h"
#include "database_source_compact_registry_private.h"
#include "database_source_material_color_private.h"
#include "database_source_presentation_private.h"
#include "database_source_realization_private.h"
#include "database_source_shape_sync_private.h"
#include "identity_counter_private.h"
#include "transaction_fault_private.h"

#include "bu/str.h"
#include "raytrace.h"
#include "rt/db_fullpath.h"
#include "rt/tree.h"

#include <Inventor/misc/SoChildList.h>
#include <Inventor/nodes/SoGroup.h>
#include <Inventor/nodes/SoMatrixTransform.h>
#include <Inventor/nodes/SoSeparator.h>
#include <Inventor/tools/SbModernUtils.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <exception>
#include <limits.h>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

static SbString
retarget_record_path(const SbString &path, const char *oldSourcePath, const char *newSourcePath)
{
    if (path.getLength() && BU_STR_EQUAL(oldSourcePath, newSourcePath)) return path;
    const std::string_view record(database_source_skip_leading_slash(path.getString()));
    const std::string_view previous(database_source_skip_leading_slash(oldSourcePath));
    if (record.empty() || record == previous) return newSourcePath;
    if (!previous.empty() && record.size() > previous.size() &&
	record.substr(0, previous.size()) == previous && record[previous.size()] == '/') {
	SbString next(newSourcePath);
	next += record.data() + previous.size();
	return next;
    }
    return path;
}

template <typename ShapeT>
static void
retarget_realized_shape_source(ShapeT *shape,
			       const SoBRLDatabaseSource *source,
			       const char *oldSourcePath,
			       const char *newSourcePath,
			       uint32_t revision)
{
    if (!shape || !newSourcePath)
	return;

    const std::string oldNameStorage =
	stable_name_from_path(oldSourcePath, 0);
    const char *oldName = oldNameStorage.empty() ? NULL :
			  oldNameStorage.c_str();
    const std::string newNameStorage =
	stable_name_from_path(newSourcePath, 1);
    const char *newName = newNameStorage.empty() ? newSourcePath :
			  newNameStorage.c_str();

    const std::string recordRole = shape->recordRole.getValue().getString();
    const int auxiliary = BU_STR_EQUAL(recordRole.c_str(), "auxiliary");
    const std::string shapeSourceName =
	shape->sourceName.getValue().getString();
    const std::string displayName = shape->displayName.getValue().getString();
    const std::string geometryName =
	shape->geometryName.getValue().getString();
    const std::string sourceDisplayName = source ?
					  source->displayName.getValue().getString() : "";

    const SbString nextPath = retarget_record_path(shape->sourcePath.getValue(), oldSourcePath, newSourcePath);
    database_source_assign_string(shape->sourcePath, nextPath);
    shape->sourceId = revision;
    if (!auxiliary &&
	(shapeSourceName.empty() ||
	 (oldName && BU_STR_EQUAL(shapeSourceName.c_str(), oldName)) ||
	 (oldSourcePath && BU_STR_EQUAL(shapeSourceName.c_str(), oldSourcePath))))
	database_source_assign_string(shape->sourceName, newName);
    if (!auxiliary && !sourceDisplayName.empty())
	database_source_assign_string(shape->displayName,
				      sourceDisplayName.c_str());
    else if (!auxiliary &&
	     (displayName.empty() ||
	      (oldName && BU_STR_EQUAL(displayName.c_str(), oldName)) ||
	      (oldSourcePath && BU_STR_EQUAL(displayName.c_str(), oldSourcePath))))
	database_source_assign_string(shape->displayName, newName);
    if (!auxiliary &&
	(geometryName.empty() ||
	 (oldName && BU_STR_EQUAL(geometryName.c_str(), oldName)) ||
	 (oldSourcePath && BU_STR_EQUAL(geometryName.c_str(), oldSourcePath))))
	database_source_assign_string(shape->geometryName, newName);

    SbString identity = source_record_identity(source, nextPath.getString());
    if (auxiliary) {
	const char *auxName = shape->geometryName.getValue().getString();
	if (auxName && auxName[0]) {
	    identity += "::";
	    identity += auxName;
	}
    }
    database_source_assign_string(shape->sourceIdentity, identity);
    database_source_assign_string(shape->cacheIdentity,
				  record_identity_with_revision(identity.getString(), revision));
    sync_shape_owner_state(shape, source);
}

static void
retarget_material_object_source(SoBRLMaterialObject *object,
				const char *oldSourcePath,
				const char *newSourcePath,
				uint32_t revision)
{
    if (!object || !newSourcePath)
	return;

    const std::string oldNameStorage =
	stable_name_from_path(oldSourcePath, 0);
    const char *oldName = oldNameStorage.empty() ? NULL :
			  oldNameStorage.c_str();
    const std::string newNameStorage =
	stable_name_from_path(newSourcePath, 1);
    const char *newName = newNameStorage.empty() ? newSourcePath :
			  newNameStorage.c_str();

    const char *sourceName = object->sourceName.getValue().getString();
    object->sourcePath = retarget_record_path(object->sourcePath.getValue(), oldSourcePath, newSourcePath);
    object->sourceId = revision;
    if (!sourceName || !sourceName[0] ||
	(oldName && BU_STR_EQUAL(sourceName, oldName)) ||
	(oldSourcePath && BU_STR_EQUAL(sourceName, oldSourcePath)))
	object->sourceName = newName;
}


static const char *
external_string_or_default(const char *value, const char *fallback)
{
    return value && value[0] ? value : fallback;
}

static const char *
external_source_leaf_name(const SoBRLDatabaseSource *source)
{
    if (!source)
	return "";

    const char *sourcePath = source->path.getValue().getString();
    const char *leaf = lookup_name_from_path(source->path.getValue());
    if (leaf && leaf[0])
	return leaf;
    return sourcePath ? sourcePath : "";
}

template <typename ShapeT>
static void
assign_external_primary_identity(ShapeT *shape,
				 const SoBRLDatabaseSource *source,
				 const char *sourceType,
				 const char *geometryKind)
{
    if (!shape || !source)
	return;

    const char *sourcePath = source->path.getValue().getString();
    const char *sourceName = external_source_leaf_name(source);
    assign_realized_identity(shape, NULL, sourcePath, sourceName, sourceType,
			     source->sourceRevision.getValue(), source);
    shape->geometryKind = geometryKind ? geometryKind : "";
    sync_shape_placement_state(shape, source);
}

static int
external_vlist_command_valid(int32_t command)
{
    return command == SoBRLVListShape::MOVE ||
	   command == SoBRLVListShape::DRAW ||
	   command == SoBRLVListShape::POINT;
}

static SbBool
external_bounds_from_points(const SbVec3f *points,
			    int count,
			    SbVec3f &boundsMin,
			    SbVec3f &boundsMax)
{
    if (!points || count <= 0)
	return FALSE;

    boundsMin = points[0];
    boundsMax = points[0];
    for (int i = 1; i < count; i++) {
	for (int axis = 0; axis < 3; axis++) {
	    if (points[i][axis] < boundsMin[axis])
		boundsMin[axis] = points[i][axis];
	    if (points[i][axis] > boundsMax[axis])
		boundsMax[axis] = points[i][axis];
	}
    }

    return TRUE;
}

template <typename Shape>
static void
prepare_realized_shape_owner(Shape &shape, const SoBRLDatabaseSource &source,
    uint32_t revision)
{
    sync_shape_source_state(&shape, &source);
    shape.ownerSourceRevision = revision;
    shape.ownerRealizationIdentity = source_realization_identity(&source, revision);
    const SourceRealizationValues values{{{revision,
	revision, source.inputsRevision.getValue(),
	source.viewRevision.getValue()}}, SoBRLDatabaseSource::REALIZED, "",
	FALSE, SoBRLDatabaseSource::STALE_NONE};
    PreparedShapeRealization publication(shape, values);
    publication.fields.commit();
}

template <typename Shape>
static void
prepare_realized_shape_owner(Shape &shape, const SoBRLDatabaseSource &source)
{
    prepare_realized_shape_owner(shape, source, source.sourceRevision.getValue());
}

static void
clear_external_shape_geometry(SoBRLVListShape &shape)
{
    shape.setLineSet(NULL, NULL, 0);
    shape.setPrecisePoints(NULL, 0);
}

static void
clear_external_shape_geometry(SoBRLMeshShape &shape)
{
    shape.setIndexedTriangles(NULL, 0, NULL, 0);
}

static std::vector<SoField *>
external_geometry_fields(SoBRLVListShape &shape)
{
    return {&shape.point, &shape.command, &shape.annotationPoint,
	&shape.annotationSegmentTextValid, &shape.annotationSegmentKind,
	&shape.annotationSegmentStart, &shape.annotationSegmentEnd,
	&shape.annotationTextRefPoint, &shape.annotationText,
	&shape.pointColorValid, &shape.pointColor, &shape.pointScaleValid,
	&shape.pointScale, &shape.pointNormalValid, &shape.pointNormal};
}

static std::vector<SoField *>
external_geometry_fields(SoBRLMeshShape &shape)
{
    return {&shape.point, &shape.coordIndex, &shape.normal};
}

enum class OwnedShapeState { Realized, Configured, DisplayName, MaterialPolicy, Placement, Owner };

/* Keep the public patch's field mapping in one place for filtering source
 * no-ops and applying the changed properties to detached source/shape fields. */
template <typename Node, typename Patch, typename Visit>
static void
visit_display_patch(Node &node, Patch &patch, Visit visit)
{
    visit(node.visible, patch.visibleValid, patch.visible);
    visit(node.selected, patch.selectedValid, patch.selected);
    visit(node.highlighted, patch.highlightedValid, patch.highlighted);
    visit(node.lineStyle, patch.lineStyleValid, patch.lineStyle);
    visit(node.lineWidth, patch.lineWidthValid, patch.lineWidth);
    visit(node.transparency, patch.transparencyValid, patch.transparency);
    visit(node.colorOverride, patch.colorOverrideValid, patch.colorOverride);
    visit(node.color, patch.colorValid, patch.color);
    visit(node.selectedColor, patch.selectedColorValid, patch.selectedColor);
    visit(node.highlightedColor, patch.highlightedColorValid, patch.highlightedColor);
    visit(node.ghostedColor, patch.ghostedColorValid, patch.ghostedColor);
}

template <typename T>
static bool publication_value_different(const T &a, const T &b) { return a != b; }
static bool publication_value_different(float a, float b) { return database_source_float_different(a, b); }
static bool publication_value_different(const SbColor &a, const SbColor &b) { return !database_source_color_equal(a, b); }

static bool
filter_display_patch(const SoBRLDatabaseSource &source, BObolDatabaseSourceDisplayPatch &patch)
{
    bool changed = false;
    visit_display_patch(source, patch, [&](const auto &field, SbBool &valid, const auto &value) {
	valid = valid && publication_value_different(field.getValue(), value);
	changed = changed || valid;
    });
    return changed;
}

template <typename Node>
static void
apply_display_patch(Node &node, const BObolDatabaseSourceDisplayPatch &patch)
{
    visit_display_patch(node, patch, [](auto &field, SbBool valid, const auto &value) {
	if (valid) field.setValue(value);
    });
}

struct SourceDisplayChanges {
    BObolDatabaseSourceDisplayPatch patch;
    const BObolDatabaseSourcePresentationPatch *presentation = nullptr;
    bool materialColor = false;
    bool materialRevision = false;
    uint32_t staleReason = SoBRLDatabaseSource::STALE_NONE;
};

template <typename Shape>
static void
apply_shape_material_policy(Shape &shape, const SoBRLDatabaseSource &source,
    const BObolMaterialPathState *resolved)
{
    if (resolved) {
	shape.materialColorValid = TRUE;
	shape.materialColor = resolved->color;
    } else if (source.databaseMetadataValid.getValue()) {
	shape.materialColorValid = source.databaseMaterialColorValid.getValue();
	shape.materialColor = source.databaseMaterialColor.getValue();
    }
    if (source.materialColorValid.getValue() &&
	(source.materialPolicy.getValue() != SoBRLDatabaseSource::MATERIAL_DATABASE ||
	 !shape.materialColorValid.getValue())) {
	shape.materialColorValid = TRUE;
	shape.materialColor = source.materialColor.getValue();
    }
    shape.materialRevision = source.materialRevision.getValue();
}

template <typename Shape>
static void
prepare_shape_material_policy(Shape &shape, const SoBRLDatabaseSource &source,
    BObolMaterialColorSweep &sweep)
{
    if (!shape.databaseIntent.getValue() && shape.nonDatabaseSource.getValue()) return;
    BObolMaterialPathState resolved;
    const bool found = sweep.resolve(shape.sourcePath.getValue().getString(), resolved);
    apply_shape_material_policy(shape, source, found ? &resolved : nullptr);
}

class PreparedOwnedMetadata {
public:
    template <typename Shape, typename Prepare>
    PreparedOwnedMetadata(Shape &shape, Prepare prepare) :
	node(&shape), candidate(new Shape), sharedGeometry(nullptr)
    {
	auto &next = *static_cast<Shape *>(this->candidate.get());
	copy_publication_scalar_fields(next, shape);
	prepare(next);
	this->prepareFields(shape);
    }

    template <typename Shape>
    PreparedOwnedMetadata(Shape &shape, const SoBRLDatabaseSource &source, bool clearGeometry) :
	PreparedOwnedMetadata(shape, source, source.sourceRevision.getValue(), clearGeometry)
    {}

    template <typename Shape>
    PreparedOwnedMetadata(Shape &shape, const SoBRLDatabaseSource &source,
	uint32_t revision, bool clearGeometry, OwnedShapeState state = OwnedShapeState::Realized,
	const char *oldSourcePath = nullptr, BObolMaterialColorSweep *materialSweep = nullptr) :
	node(&shape), candidate(new Shape),
	sharedGeometry(clearGeometry ? shape.sharedGeometry.getValue() : nullptr)
    {
	Shape &next = *static_cast<Shape *>(this->candidate.get());
	copy_publication_scalar_fields(next, shape);
	std::vector<SoField *> geometryFields;
	if (clearGeometry) {
	    const char *defaultType = std::is_same<Shape, SoBRLVListShape>::value ? "line-set" : "indexed-face-set";
	    const char *defaultKind = std::is_same<Shape, SoBRLVListShape>::value ? "line" : "surface";
	    assign_external_primary_identity(&next, &source,
		external_string_or_default(shape.sourceType.getValue().getString(), defaultType),
		external_string_or_default(shape.geometryKind.getValue().getString(), defaultKind));
	    clear_external_shape_geometry(next);
	    geometryFields = external_geometry_fields(shape);
	    this->clear = [](SoNode *target) { clear_external_shape_geometry(*static_cast<Shape *>(target)); };
	}
	if (state == OwnedShapeState::Realized)
	    prepare_realized_shape_owner(next, source, revision);
	else if (state == OwnedShapeState::Configured)
	    sync_shape_source_state(&next, &source);
	else if (state == OwnedShapeState::DisplayName)
	    sync_shape_display_name(&next, &source);
	else if (state == OwnedShapeState::Placement)
	    sync_shape_placement_state(&next, &source);
	else if (state == OwnedShapeState::Owner)
	    sync_shape_owner_state(&next, &source);
	else
	    prepare_shape_material_policy(next, source, *materialSweep);
	if (oldSourcePath)
	    retarget_realized_shape_source(&next, &source, oldSourcePath, source.path.getValue().getString(), revision);
	this->prepareFields(shape, geometryFields, clearGeometry ? &shape.sharedGeometry : nullptr);
    }
    PreparedOwnedMetadata(SoBRLMaterialObject &material, const char *oldSourcePath,
	const char *newSourcePath, uint32_t revision) :
	node(&material), candidate(new SoBRLMaterialObject), sharedGeometry(nullptr)
    {
	auto &next = *static_cast<SoBRLMaterialObject *>(this->candidate.get());
	copy_publication_scalar_fields(next, material);
	retarget_material_object_source(&next, oldSourcePath, newSourcePath, revision);
	this->prepareFields(material);
    }
    ~PreparedOwnedMetadata() { this->restore(); }
    bool changed() const { return this->notifications->changed(); }
    SoNode *target() const { return this->node.get(); }
    void commit()
    {
	if (this->clear) this->clear(this->node.get());
	this->values.commit();
    }
    void restore() { if (this->notifications) this->notifications->restore(); }
    void notify(std::exception_ptr &failure) { this->notifications->notify(failure); }
private:
    void prepareFields(SoNode &target, const std::vector<SoField *> &geometryFields = {},
	SoSFNode *clearedGeometry = nullptr)
    {
	const SoFieldData *data = static_cast<const SoFieldContainer &>(target).getFieldData();
	std::vector<PublicationFieldChange> changed;
	changed.reserve(size_t(data->getNumFields()));
	this->values.reserve(size_t(data->getNumFields()));
	for (int i = 0; i < data->getNumFields(); ++i) {
	    SoField *field = data->getField(&target, i);
	    const SoField *value = this->candidate->getField(data->getFieldName(i));
	    bool differs = this->values.prepare(*field, value);
	    if (!differs && std::find(geometryFields.begin(), geometryFields.end(), field) != geometryFields.end())
		differs = static_cast<SoMField *>(field)->getNum() != 0;
	    else if (!differs && field == clearedGeometry)
		differs = clearedGeometry->getValue() != nullptr;
	    changed.push_back({field, differs});
	}
	this->notifications = std::make_unique<PreparedNotifications<std::vector<PublicationFieldChange>>>(
	    target, std::move(changed));
    }
    SbModernUtils::SoNodeRef node;
    SbModernUtils::SoNodeRef candidate;
    SbModernUtils::SoNodeRef sharedGeometry;
    PreparedScalarValues values;
    std::unique_ptr<PreparedNotifications<std::vector<PublicationFieldChange>>> notifications;
    void (*clear)(SoNode *) = nullptr;
};

template <typename Visit>
static void
visit_owned_nodes(SoNode *node, std::unordered_set<SoNode *> &visited, Visit visit)
{
    if (!node || node->isOfType(SoBRLDatabaseSource::getClassTypeId()) || !visited.insert(node).second)
	return;
    visit(node);
    if (node->isOfType(SoGroup::getClassTypeId())) {
	auto *group = static_cast<SoGroup *>(node);
	for (int i = 0; i < group->getNumChildren(); ++i) visit_owned_nodes(group->getChild(i), visited, visit);
    }
}

static void
prepare_owned_shape_edit(SoNode *node, const SoBRLDatabaseSource &source,
    uint32_t revision, std::vector<std::unique_ptr<PreparedOwnedMetadata>> &shapes,
    std::unordered_set<SoNode *> &visited, OwnedShapeState state = OwnedShapeState::Realized,
    const char *oldSourcePath = nullptr, BObolMaterialColorSweep *materialSweep = nullptr)
{
    visit_owned_nodes(node, visited, [&](SoNode *owned) {
	if (owned->isOfType(SoBRLVListShape::getClassTypeId()))
	    shapes.push_back(std::make_unique<PreparedOwnedMetadata>(
		*static_cast<SoBRLVListShape *>(owned), source, revision, false, state, oldSourcePath, materialSweep));
	else if (owned->isOfType(SoBRLMeshShape::getClassTypeId()))
	    shapes.push_back(std::make_unique<PreparedOwnedMetadata>(
		*static_cast<SoBRLMeshShape *>(owned), source, revision, false, state, oldSourcePath, materialSweep));
	else if (oldSourcePath && owned->isOfType(SoBRLMaterialObject::getClassTypeId()))
	    shapes.push_back(std::make_unique<PreparedOwnedMetadata>(
		*static_cast<SoBRLMaterialObject *>(owned), oldSourcePath, source.path.getValue().getString(), revision));
    });
}

struct BObolSourceRenamePublication::Impl {
    Impl(SoBRLDatabaseSource &target, const char *oldObjectPath,
	const char *newObjectPath, const char *newSourceInstanceKey,
	const char *newSourcePath, uint32_t requestedRevision,
	const char *newParentInstanceKey) :
	source(target), retainedSource(&target), owner(new SoBRLDatabaseSource(
	    SoBRLDatabaseSource::FieldObservation::Detached)),
	next(*static_cast<SoBRLDatabaseSource *>(this->owner.get()))
    {
	this->next.copyFieldValues(&target, FALSE);

	if (newSourcePath && newSourcePath[0]) {
	    const char *nextInstance = newSourceInstanceKey &&
		newSourceInstanceKey[0] ? newSourceInstanceKey : newSourcePath;
	    const bool pathChanged = !database_source_string_equal(
		target.path.getValue(), newSourcePath);
	    const bool instanceChanged = !database_source_string_equal(
		target.instanceKey.getValue(), nextInstance);
	    uint32_t revision = requestedRevision;
	    if (!revision) {
		revision = target.sourceRevision.getValue();
		if (pathChanged || instanceChanged)
		    revision = bobol_identity_successor_or_terminate(revision);
	    }
	    const bool revisionChanged =
		target.sourceRevision.getValue() != revision;
	    this->identityChanged = pathChanged || instanceChanged ||
		revisionChanged;
	    if (this->identityChanged) {
		const SbString oldInstance = target.instanceKey.getValue();
		const SbString oldPath = target.path.getValue();
		this->next.instanceKey = nextInstance;
		this->next.path = newSourcePath;
		this->next.sourceRevision = revision;
		if (database_source_string_equal(
			target.representationKey.getValue(),
			oldInstance.getString()))
		    this->next.representationKey = nextInstance;
		else if (database_source_string_equal(
			target.representationKey.getValue(),
			oldPath.getString()))
		    this->next.representationKey = newSourcePath;
		this->next.markStale(SoBRLDatabaseSource::STALE_SOURCE);
		this->next.realizationIdentity =
		    source_realization_identity(&this->next);

		std::unordered_set<SoNode *> visited;
		for (int i = 0; i < target.getNumChildren(); ++i)
		    prepare_owned_shape_edit(target.getChild(i), this->next,
			revision, this->shapes, visited,
			OwnedShapeState::Configured, oldPath.getString());
	    }
	}
	if (newParentInstanceKey && !database_source_string_equal(
		target.parentInstanceKey.getValue(), newParentInstanceKey)) {
	    this->next.parentInstanceKey = newParentInstanceKey;
	    this->hierarchyChanged = true;
	}
	if (this->identityChanged || this->hierarchyChanged) {
	    this->fields = std::make_unique<PreparedScalarFields>(target,
		this->next);
	}

	if (target.d->compactIndex) {
	    auto candidate = std::make_unique<BObolCompactInstanceIndex>(
		*target.d->compactIndex);
	    this->compactChanges = compact_retarget_occurrence_paths(*candidate,
		oldObjectPath, newObjectPath);
	    if (this->hierarchyChanged) {
		const Obol::InstanceId parent = cad_source_parent_instance(
		    &this->next);
		for (auto &instance : candidate->instances)
		    instance.record.parent = parent;
	    }
	    if (this->compactChanges > 0 || this->hierarchyChanged) {
		this->compact = std::move(candidate);
		this->compactChanged = true;
	    }
	}

	if (this->compactChanged && !this->fields) {
	    this->nodeNotifications = std::make_unique<PreparedNotifications<
		std::vector<PublicationFieldChange>>>(target,
		std::vector<PublicationFieldChange>());
	}
    }

    bool changed() const
    {
	return this->identityChanged || this->hierarchyChanged ||
	    this->compactChanged;
    }
    int compactPathChangeCount() const { return this->compactChanges; }

    void commit() noexcept
    {
	if (!this->changed())
	    return;
	if (this->fields)
	    this->fields->commit();
	for (auto &shape : this->shapes)
	    shape->commit();
	if (this->compact) {
	    this->previousCompact.reset(this->source.d->compactIndex);
	    this->source.d->compactIndex = this->compact.release();
	}
	if (this->identityChanged)
	    this->source.revokeSourceResourceAuthority();
	if (this->hierarchyChanged)
	    this->source.d->clearCompiledCompactEvidence();
	this->source.markCompiledAssemblyDirty();
	this->source.markCadBatchDirty();
	this->source.markDisplayMeshLodDirty();
    }

    void restore()
    {
	if (this->fields)
	    this->fields->restore();
	if (this->nodeNotifications)
	    this->nodeNotifications->restore();
	for (auto &shape : this->shapes)
	    shape->restore();
    }

    void notify(std::exception_ptr &failure)
    {
	this->restore();
	if (this->fields)
	    this->fields->notify(failure);
	else if (this->nodeNotifications)
	    this->nodeNotifications->notify(failure);
	for (auto &shape : this->shapes)
	    shape->notify(failure);
    }

    SoBRLDatabaseSource &source;
    SbModernUtils::SoNodeRef retainedSource;
    SbModernUtils::SoNodeRef owner;
    SoBRLDatabaseSource &next;
    std::unique_ptr<PreparedScalarFields> fields;
    std::unique_ptr<PreparedNotifications<
	std::vector<PublicationFieldChange>>> nodeNotifications;
    std::vector<std::unique_ptr<PreparedOwnedMetadata>> shapes;
    std::unique_ptr<BObolCompactInstanceIndex> compact;
    std::unique_ptr<BObolCompactInstanceIndex> previousCompact;
    bool identityChanged = false;
    bool hierarchyChanged = false;
    bool compactChanged = false;
    int compactChanges = 0;
};

BObolSourceRenamePublication::BObolSourceRenamePublication(
    SoBRLDatabaseSource &source, const char *oldObjectPath,
    const char *newObjectPath, const char *newSourceInstanceKey,
    const char *newSourcePath, uint32_t sourceRevision,
    const char *newParentInstanceKey) :
    d(std::make_unique<Impl>(source, oldObjectPath, newObjectPath,
	newSourceInstanceKey, newSourcePath, sourceRevision,
	newParentInstanceKey))
{
}

BObolSourceRenamePublication::~BObolSourceRenamePublication() = default;

bool
BObolSourceRenamePublication::changed(void) const
{
    return this->d->changed();
}

int
BObolSourceRenamePublication::compactPathChangeCount(void) const
{
    return this->d->compactPathChangeCount();
}

void
BObolSourceRenamePublication::commit(void) noexcept
{
    this->d->commit();
}

void
BObolSourceRenamePublication::restore(void)
{
    this->d->restore();
}

void
BObolSourceRenamePublication::notify(std::exception_ptr &failure)
{
    this->d->notify(failure);
}

/* Database refresh changes intrinsic metadata and RGB only. Selection,
 * visibility, line styling and presentation opacity have separate owners. */
class PreparedCompactMaterials {
public:
    PreparedCompactMaterials(BObolCompactInstanceIndex *target, BObolMaterialColorSweep &sweep) : index(target)
    {
	if (!target) return;
	for (size_t i = 0; i < target->entries.size(); ++i) {
	    const auto &semantic = target->entries[i].semantic;
	    BObolMaterialPathState resolved;
	    if (!sweep.resolve(semantic.path.getString(), resolved)) continue;
	    if (semantic.regionId == resolved.regionId && semantic.airCode == resolved.airCode &&
		semantic.materialId == resolved.materialId && semantic.los == resolved.los &&
		semantic.materialColorValid && database_source_color_equal(semantic.materialColor, resolved.color) &&
		resolved.shader == semantic.materialShader.getString()) continue;
	    this->changes.push_back({i, BObolCompactMetadataEdit(semantic, resolved.regionId, resolved.airCode,
		resolved.materialId, resolved.los, TRUE, resolved.color, resolved.shader.c_str())});
	}
    }
    bool changed() const { return !this->changes.empty(); }
    void commit(const SoBRLDatabaseSource &source)
    {
	if (!this->index) return;
	for (auto &change : this->changes) change.metadata.commit(this->index->entries[change.ordinal]);
	size_t changedOrdinal = 0;
	for (size_t i = 0; i < this->index->entries.size(); ++i) {
	    auto &entry = this->index->entries[i];
	    const bool semanticChanged = changedOrdinal < this->changes.size() && this->changes[changedOrdinal].ordinal == i;
	    if (semanticChanged) ++changedOrdinal;
	    if (compact_set_material_styles(entry, source, true) || semanticChanged)
		entry.appearanceRevision = compact_next_revision(entry.appearanceRevision);
	    entry.shapeSummary.materialRevision = source.materialRevision.getValue();
	    entry.style = compact_effective_style(entry);
	    compact_sync_instance_style(*this->index, i);
	}
    }
private:
    struct Change {
	size_t ordinal;
	BObolCompactMetadataEdit metadata;
    };
    BObolCompactInstanceIndex *index;
    std::vector<Change> changes;
};

template <typename Prepare>
static std::vector<std::unique_ptr<PreparedOwnedMetadata>>
prepare_owned_metadata(SoBRLDatabaseSource &source, Prepare prepare)
{
    std::vector<std::unique_ptr<PreparedOwnedMetadata>> shapes;
    std::unordered_set<SoNode *> visited;
    for (int i = 0; i < source.getNumChildren(); ++i) {
	visit_owned_nodes(source.getChild(i), visited, [&](SoNode *owned) {
	    std::unique_ptr<PreparedOwnedMetadata> edit;
	    if (owned->isOfType(SoBRLVListShape::getClassTypeId()))
		edit = std::make_unique<PreparedOwnedMetadata>(*static_cast<SoBRLVListShape *>(owned), prepare);
	    else if (owned->isOfType(SoBRLMeshShape::getClassTypeId()))
		edit = std::make_unique<PreparedOwnedMetadata>(*static_cast<SoBRLMeshShape *>(owned), prepare);
	    if (edit && edit->changed()) shapes.push_back(std::move(edit));
	});
    }
    return shapes;
}

static bool
compact_presentation_rule_equal(
    const BObolCompactOccurrenceRegistryState::PresentationOverride &left,
    const BObolCompactOccurrenceRegistryState::PresentationOverride &right)
{
    using Rule = BObolCompactOccurrenceRegistryState::PresentationOverride;
    return compact_presentation_override_same_key(left, right) &&
	(left.property == Rule::TRANSPARENCY ?
	 !database_source_float_different(left.transparency,
	     right.transparency) : left.state == right.state);
}

static void
compact_presentation_rule_set(
    std::vector<BObolCompactOccurrenceRegistryState::PresentationOverride> &rules,
    const BObolCompactPresentationPatch &patch,
    BObolCompactOccurrenceRegistryState::PresentationOverride::Property property)
{
    using Rule = BObolCompactOccurrenceRegistryState::PresentationOverride;
    Rule next;
    next.property = property;
    next.path = database_source_skip_leading_slash(patch.path.getString());
    next.match = patch.match;
    next.state = property == Rule::VISIBILITY ? patch.visible :
	patch.highlighted;
    next.transparency = std::max(0.0f,
	std::min(1.0f, patch.transparency));
    if (!rules.empty() && compact_presentation_rule_equal(rules.back(), next))
	return;
    rules.erase(std::remove_if(rules.begin(), rules.end(),
	[&next](const Rule &rule) {
	    return compact_presentation_override_same_key(rule, next);
	}), rules.end());
    rules.push_back(std::move(next));
}

static bool
compact_presentation_rules_equal(
    const std::vector<BObolCompactOccurrenceRegistryState::PresentationOverride> &left,
    const std::vector<BObolCompactOccurrenceRegistryState::PresentationOverride> &right)
{
    return left.size() == right.size() &&
	std::equal(left.begin(), left.end(), right.begin(),
	    compact_presentation_rule_equal);
}

SbBool
SoBRLDatabaseSource::presentationPatchValid(
    const BObolDatabaseSourcePresentationPatch &patch)
{
    for (const auto &compact : patch.compactOverrides) {
	if (!compact.visibleValid && !compact.highlightedValid &&
	    !compact.transparencyValid)
	    continue;
	if (compact.match != BOBOL_COMPACT_PATH_EXACT &&
	    compact.match != BOBOL_COMPACT_PATH_SUBTREE &&
	    compact.match != BOBOL_COMPACT_PATH_OBJECT)
	    return false;
    }
    return true;
}

/* Only membership buffers, retained-rule strings and a frontier mask need
 * allocation. Style and selection changes commit in place without copying
 * geometry or the registry. */
class PreparedCompactDisplay {
public:
    PreparedCompactDisplay(BObolCompactInstanceIndex *target, const SoBRLDatabaseSource &next,
	const SourceDisplayChanges &edit, BObolCompactOccurrenceRegistryState &presentationState,
	bool registry) : index(target), source(next), changes(edit), presentation(presentationState),
	select(!registry && edit.patch.selectedValid),
	highlight(!registry && edit.patch.highlightedValid)
    {
	const auto *intent = edit.presentation;
	if (intent) {
	    this->rules = presentationState.compactPresentationOverrides;
	    if (intent->clearCompactHighlightOverrides) {
		using Rule = BObolCompactOccurrenceRegistryState::PresentationOverride;
		this->rules.erase(std::remove_if(this->rules.begin(), this->rules.end(),
		    [](const Rule &rule) { return rule.property == Rule::HIGHLIGHT; }),
		    this->rules.end());
	    }
	    for (const auto &patch : intent->compactOverrides) {
		if (patch.visibleValid) {
		    compact_presentation_rule_set(this->rules, patch,
			BObolCompactOccurrenceRegistryState::PresentationOverride::VISIBILITY);
		    this->visibilityRulesEdited = true;
		}
		if (patch.highlightedValid)
		    compact_presentation_rule_set(this->rules, patch,
			BObolCompactOccurrenceRegistryState::PresentationOverride::HIGHLIGHT);
		if (patch.transparencyValid)
		    compact_presentation_rule_set(this->rules, patch,
			BObolCompactOccurrenceRegistryState::PresentationOverride::TRANSPARENCY);
	    }
	    this->rulesChanged = !compact_presentation_rules_equal(this->rules,
		presentationState.compactPresentationOverrides);
	}
	if (!this->index) {
	    this->compactChanged = this->rulesChanged;
	    return;
	}
	this->evaluateVisibility = edit.patch.visibleValid ||
	    this->visibilityRulesEdited;
	if (this->evaluateVisibility) {
	    if (presentationState.compactVisibilityFrontierActive)
		this->allowed = compact_visibility_frontier_mask(*target, presentationState, 0);
	    this->hidden.reserve(target->entries.size());
	    this->visibilityChanges.reserve(target->entries.size());
	    for (size_t i = 0; i < target->entries.size(); ++i) {
		const auto &entry = target->entries[i];
		const BObolCompactPresentationOverrideState state =
		    this->nextPresentation(entry);
		const SbBool visible = this->nextVisible(entry, state, i);
		if (!visible) this->hidden.push_back(entry.instance);
		if (visible != entry.visible) {
		    this->visibilityChanges.push_back(i);
		    this->compactChanged = true;
		}
	    }
	}
	if (this->select && edit.patch.selected) {
	    this->selected.reserve(target->entries.size());
	    for (const auto &entry : target->entries) this->selected.push_back(entry.instance);
	}
	this->compactChanged = this->compactChanged || this->rulesChanged;
	if (intent && intent->allCompactHighlightedValid) {
	    for (const auto &entry : target->entries)
		this->compactChanged = this->compactChanged ||
		    entry.authoredHighlighted != intent->allCompactHighlighted;
	}
    }
    void commit()
    {
	if (this->rulesChanged) {
	    auto &current = this->presentation.compactPresentationOverrides;
	    current.swap(this->rules);
	}
	if (!this->index) return;
	const auto &patch = this->changes.patch;
	for (size_t i = 0; i < this->index->entries.size(); ++i) {
	    auto &entry = this->index->entries[i];
	    const SbBool oldTransparencyValid = entry.presentationTransparencyValid;
	    const float oldTransparency = entry.presentationTransparency;
	    if (this->rulesChanged) {
		const BObolCompactPresentationOverrideState state =
		    compact_presentation_override_state(entry,
			this->presentation.compactPresentationOverrides);
		entry.presentationVisibleValid = state.visibleValid;
		entry.presentationVisible = state.visible;
		entry.presentationHighlightedValid = state.highlightedValid;
		entry.presentationHighlighted = state.highlighted;
		entry.presentationTransparencyValid = state.transparencyValid;
		entry.presentationTransparency = state.transparency;
	    }
	    if (patch.visibleValid) {
		entry.authoredVisible = this->nextAuthoredVisible(entry);
	    }
	    if (this->evaluateVisibility) {
		BObolCompactPresentationOverrideState state;
		state.visibleValid = entry.presentationVisibleValid;
		state.visible = entry.presentationVisible;
		const SbBool visible = this->nextVisible(entry, state, i);
		if (entry.visible != visible) entry.visibilityRevision = compact_next_revision(entry.visibilityRevision);
		entry.visible = visible;
	    }
	    const SbBool previousSelected = entry.selected;
	    const SbBool previousHighlighted = entry.highlighted;
	    if (this->select) entry.selected = patch.selected;
	    if (this->highlight)
		entry.authoredHighlighted = patch.highlighted;
	    if (this->changes.presentation &&
		this->changes.presentation->allCompactHighlightedValid)
		entry.authoredHighlighted =
		    this->changes.presentation->allCompactHighlighted;
	    entry.highlighted = compact_effective_highlight(entry);
	    if (entry.selected != previousSelected || entry.highlighted != previousHighlighted)
		entry.selectionRevision = compact_next_revision(entry.selectionRevision);
	    bool appearanceChanged = this->updateStyle(entry.normalStyle, entry, FALSE, FALSE);
	    appearanceChanged = this->updateStyle(entry.selectedStyle, entry, TRUE, FALSE) || appearanceChanged;
	    appearanceChanged = this->updateStyle(entry.highlightedStyle, entry, FALSE, TRUE) || appearanceChanged;
	    const Obol::InstanceStyle effectiveStyle = compact_effective_style(entry);
	    appearanceChanged = !compact_style_equal(entry.style, effectiveStyle) ||
		oldTransparencyValid != entry.presentationTransparencyValid ||
		(oldTransparencyValid && entry.presentationTransparencyValid &&
		 database_source_float_different(oldTransparency,
		     entry.presentationTransparency)) || appearanceChanged;
	    if (appearanceChanged) entry.appearanceRevision = compact_next_revision(entry.appearanceRevision);
	    entry.style = effectiveStyle;
	    compact_sync_instance_style(*this->index, i);
	    compact_sync_shape_display_summary(entry);
	    if (patch.colorOverrideValid) entry.shapeSummary.colorOverride = patch.colorOverride;
	    if (patch.colorValid) entry.shapeSummary.color = patch.color;
	    if (this->changes.materialRevision) entry.shapeSummary.materialRevision = this->source.materialRevision.getValue();
	}
	if (this->evaluateVisibility) this->index->hiddenInstances.swap(this->hidden);
	if (this->select) this->index->selectedInstances.swap(this->selected);
    }
    bool changed() const { return this->compactChanged; }
    const std::vector<size_t> &visibilityChangedEntries() const { return this->visibilityChanges; }
private:
    SbBool nextAuthoredVisible(const BObolCompactInstanceEntry &entry) const
    {
	// Retired whole-target overviews cannot be resurrected by a display edit.
	if (compact_retired_overview(entry)) return FALSE;
	return this->changes.patch.visibleValid ? this->changes.patch.visible :
	    entry.authoredVisible;
    }
    BObolCompactPresentationOverrideState nextPresentation(
	const BObolCompactInstanceEntry &entry) const
    {
	return compact_presentation_override_state(entry,
	    this->changes.presentation ? this->rules :
	    this->presentation.compactPresentationOverrides);
    }
    SbBool nextVisible(const BObolCompactInstanceEntry &entry,
	const BObolCompactPresentationOverrideState &state,
	size_t ordinal) const
    {
	if (compact_retired_overview(entry)) return FALSE;
	return (state.visibleValid ? state.visible : this->nextAuthoredVisible(entry)) &&
	    (this->allowed.empty() || this->allowed[ordinal]);
    }
    bool updateStyle(Obol::InstanceStyle &style, const BObolCompactInstanceEntry &entry,
	SbBool selectedState, SbBool highlightedState) const
    {
	const auto &patch = this->changes.patch;
	bool colorChanged = patch.colorOverrideValid || patch.colorValid || this->changes.materialColor;
	if (highlightedState) colorChanged = patch.highlightedColorValid;
	else if (selectedState) colorChanged = patch.selectedColorValid;
	else if (entry.shapeSummary.ghosted) colorChanged = patch.ghostedColorValid;
	if (!colorChanged && !patch.transparencyValid && !patch.lineWidthValid && !patch.lineStyleValid) return false;
	const auto requested = compact_entry_style_from_source(&this->source, entry, selectedState, highlightedState);
	auto next = style;
	if (colorChanged) {
	    next.hasColorOverride = requested.hasColorOverride;
	    next.useGeometryColor = requested.useGeometryColor;
	    next.texture = requested.texture;
	    for (int axis = 0; axis < 3; ++axis) next.color[axis] = requested.color[axis];
	}
	if (patch.transparencyValid) next.color[3] = requested.color[3];
	if (patch.lineWidthValid) next.lineWidth = requested.lineWidth;
	if (patch.lineStyleValid) next.linePattern = requested.linePattern;
	if (compact_style_equal(style, next)) return false;
	style = next;
	return true;
    }
    BObolCompactInstanceIndex *index;
    const SoBRLDatabaseSource &source;
    const SourceDisplayChanges &changes;
    BObolCompactOccurrenceRegistryState &presentation;
    bool select, highlight;
    bool rulesChanged = false;
    bool visibilityRulesEdited = false;
    bool evaluateVisibility = false;
    bool compactChanged = false;
    std::vector<BObolCompactOccurrenceRegistryState::PresentationOverride> rules;
    std::vector<SbBool> allowed;
    std::vector<Obol::InstanceId> hidden, selected;
    std::vector<size_t> visibilityChanges;
};

static void
compact_sync_draw_mode(BObolCompactInstanceIndex *index, const SoBRLDatabaseSource &source)
{
    if (!index) return;
    const int mode = source_record_draw_mode(&source);
    for (auto &entry : index->entries) {
	entry.shapeSummary.drawMode = mode;
	entry.shapeSummary.hiddenLine = mode == BOBOL_LOD_DRAW_HIDDEN_LINE;
    }
}

static void
compact_sync_material_policy(BObolCompactInstanceIndex *index, const SoBRLDatabaseSource &source)
{
    if (!index) return;
    for (size_t i = 0; i < index->entries.size(); ++i) {
	auto &entry = index->entries[i];
	if (compact_set_material_styles(entry, source, true))
	    entry.appearanceRevision = compact_next_revision(entry.appearanceRevision);
	entry.style = compact_effective_style(entry);
	compact_sync_instance_style(*index, i);
    }
}

class SoBRLDatabaseSource::ConfigurationPublication {
public:
    explicit ConfigurationPublication(SoBRLDatabaseSource &target) :
	source(target), owner(new SoBRLDatabaseSource(FieldObservation::Detached)),
	next(*static_cast<SoBRLDatabaseSource *>(this->owner.get())), database(target.d->dbip)
    {
	this->next.copyFieldValues(&target, FALSE);
	(void)this->next.d->setDatabaseBinding(this->database);
	this->next.d->textures = target.d->textures;
	this->next.d->textureDatabase = target.d->textureDatabase;
    }
    void publish(uint32_t reason, bool retargetIdentity = false,
	PublicationCommit committed = nullptr, void *context = nullptr)
    {
	this->next.markStale(reason);
	if (retargetIdentity)
	    this->next.realizationIdentity = source_realization_identity(&this->next);
	std::vector<std::unique_ptr<PreparedOwnedMetadata>> shapes;
	std::unordered_set<SoNode *> visited;
	const char *oldPath = retargetIdentity ? this->source.path.getValue().getString() : nullptr;
	for (int i = 0; i < this->source.getNumChildren(); ++i)
	    prepare_owned_shape_edit(this->source.getChild(i), this->next, this->next.sourceRevision.getValue(),
		shapes, visited, OwnedShapeState::Configured, oldPath);
	PreparedScalarFields fields(this->source, this->next);

	(void)this->source.d->setDatabaseBinding(this->database);
	fields.commit();
	for (auto &shape : shapes) shape->commit();
	if (invalidation_revokes_source_contract(reason))
	    this->source.revokeSourceResourceAuthority();
	// Configuration changes draw channels, not occurrence identity or style.
	compact_sync_draw_mode(this->source.d->compactIndex, this->source);
	this->finish(fields, shapes, committed, context);
    }
    bool publishDisplay(const SourceDisplayChanges &changes, PublicationCommit committed, void *context)
    {
	this->next.markStale(changes.staleReason);
	BObolMaterialColorSweep sweep(this->database);
	const auto prepare = [&](auto &shape) {
	    if (changes.staleReason) sync_shape_owner_state(&shape, &this->next);
	    if (!shape.databaseIntent.getValue() && shape.nonDatabaseSource.getValue()) return;
	    apply_display_patch(shape, changes.patch);
	    if (changes.materialColor) prepare_shape_material_policy(shape, this->next, sweep);
	    else if (changes.materialRevision) shape.materialRevision = this->next.materialRevision.getValue();
	};
	auto shapes = prepare_owned_metadata(this->source, prepare);
	PreparedCompactDisplay compact(this->source.d->compactIndex, this->next, changes,
	    *this->source.d, this->source.isCompactOccurrenceRegistry());
	PreparedScalarFields fields(this->source, this->next);
	if (!fields.changed() && shapes.empty() && !compact.changed())
	    return false;
	fields.commit();
	for (auto &shape : shapes) shape->commit();
	compact.commit();
	if (invalidation_revokes_source_contract(changes.staleReason))
	    this->source.revokeSourceResourceAuthority();
	this->source.markDisplayMeshLodVisibilityDirty(compact.visibilityChangedEntries());
	this->finish(fields, shapes, committed, context);
	return true;
    }
    void publishDatabaseMetadata(PublicationCommit committed, void *context)
    {
	const std::string sourcePath = database_source_db_path_without_instance_suffixes(this->next.path.getValue().getString());
	auto shapes = prepare_owned_metadata(this->source, [&](auto &shape) {
	    if (!shape.databaseIntent.getValue() && shape.nonDatabaseSource.getValue()) return;
	    // Aggregate metadata cannot describe a different descendant's region or shader.
	    if (shape.sourcePath.getValue().getLength() &&
		database_source_db_path_without_instance_suffixes(shape.sourcePath.getValue().getString()) != sourcePath) return;
	    apply_source_database_metadata(&shape, &this->next);
	});
	PreparedScalarFields fields(this->source, this->next);
	fields.commit();
	for (auto &shape : shapes) shape->commit();
	this->finish(fields, shapes, committed, context);
    }
    int refreshMaterials(BObolMaterialColorSweep &sweep, uint32_t revision,
	PublicationCommit committed, void *context)
    {
	const bool compactSource = this->source.d->compactIndex != nullptr;
	BObolMaterialPathState resolved;
	const bool sourceResolved = sweep.resolve(this->next.path.getValue().getString(), resolved);
	if (!sourceResolved && !compactSource) return 0;
	bool changed = false;
	if (sourceResolved) {
	    changed = !this->next.materialColorValid.getValue() ||
		!database_source_color_equal(this->next.materialColor.getValue(), resolved.color);
	    this->next.materialColorValid = TRUE;
	    if (changed) this->next.materialColor = resolved.color;
	    if (!compactSource && resolved.inRegion) {
		this->next.databaseMetadataValid = TRUE;
		this->next.databaseRegionId = resolved.regionId;
		this->next.databaseAirCode = resolved.airCode;
		this->next.databaseMaterialId = resolved.materialId;
		this->next.databaseLos = resolved.los;
		this->next.databaseMaterialColorValid = TRUE;
		this->next.databaseMaterialColor = resolved.color;
		this->next.databaseMaterialShader = resolved.shader.c_str();
	    }
	}
	PreparedCompactMaterials compact(this->source.d->compactIndex, sweep);
	changed = changed || compact.changed();
	if (compactSource) {
	    for (const auto &entry : this->source.d->compactIndex->entries)
		if (!bobol_database_texture_object(entry.semantic.materialShader.getString()).empty()) {
		    changed = true;
		    break;
		}
	}
	this->next.materialRevision = revision;
	auto shapes = prepare_owned_metadata(this->source, [&](auto &shape) {
	    if (!shape.databaseIntent.getValue() && shape.nonDatabaseSource.getValue()) return;
	    BObolMaterialPathState material;
	    const SbString &shapePath = shape.sourcePath.getValue().getLength() ? shape.sourcePath.getValue() : this->next.path.getValue();
	    const bool found = sweep.resolve(shapePath.getString(), material);
	    if (found) {
		changed = changed || shape.regionId.getValue() != material.regionId || shape.airCode.getValue() != material.airCode ||
		    shape.materialId.getValue() != material.materialId || shape.los.getValue() != material.los ||
		    material.shader != shape.materialShader.getValue().getString();
		shape.regionId = material.regionId;
		shape.airCode = material.airCode;
		shape.materialId = material.materialId;
		shape.los = material.los;
		shape.materialShader = material.shader.c_str();
	    }
	    const SbBool colorValid = shape.materialColorValid.getValue();
	    const SbColor oldColor = shape.materialColor.getValue();
	    apply_shape_material_policy(shape, this->next, found ? &material : nullptr);
	    changed = changed || colorValid != shape.materialColorValid.getValue() ||
		!database_source_color_equal(oldColor, shape.materialColor.getValue());
	});
	// Compact stamp-only refreshes acknowledge the sweep without invalidating presentation.
	if (compactSource && !changed) {
	    shapes.clear();
	    PreparedFieldNotifications<1> fields(this->source, {{{&this->source.materialRevision, true}}});
	    this->source.materialRevision = revision;
	    std::exception_ptr failure;
	    fields.notify(failure);
	    if (failure) std::rethrow_exception(failure);
	    return 0;
	}
	PreparedScalarFields fields(this->source, this->next);
	fields.commit();
	for (auto &shape : shapes) shape->commit();
	compact.commit(this->next);
	this->finish(fields, shapes, committed, context);
	return 1;
    }
    void publishViewPolicy(PublicationCommit committed, void *context)
    {
	this->next.markStale(STALE_VIEW);
	std::vector<std::unique_ptr<PreparedOwnedMetadata>> shapes;
	std::unordered_set<SoNode *> visited;
	for (int i = 0; i < this->source.getNumChildren(); ++i)
	    prepare_owned_shape_edit(this->source.getChild(i), this->next, this->next.sourceRevision.getValue(),
		shapes, visited, OwnedShapeState::Owner);
	PreparedScalarFields fields(this->source, this->next);
	fields.commit();
	for (auto &shape : shapes) shape->commit();
	this->finish(fields, shapes, committed, context);
    }
    void publishMetadata(MetadataIntent intent, PublicationCommit committed, void *context)
    {
	std::vector<std::unique_ptr<PreparedOwnedMetadata>> shapes;
	if (intent != MetadataIntent::Hierarchy) {
	    std::unordered_set<SoNode *> visited;
	    BObolMaterialColorSweep sweep(this->database);
	    const OwnedShapeState state = intent == MetadataIntent::DisplayName ?
		OwnedShapeState::DisplayName : OwnedShapeState::MaterialPolicy;
	    for (int i = 0; i < this->source.getNumChildren(); ++i)
		prepare_owned_shape_edit(this->source.getChild(i), this->next, this->next.sourceRevision.getValue(),
		    shapes, visited, state, nullptr, &sweep);
	    shapes.erase(std::remove_if(shapes.begin(), shapes.end(),
		[](const std::unique_ptr<PreparedOwnedMetadata> &shape) { return !shape->changed(); }), shapes.end());
	}
	std::vector<std::pair<SbString *, SbString>> names;
	auto *index = this->source.d->compactIndex;
	if (index && intent == MetadataIntent::DisplayName) {
	    for (auto &entry : index->entries) {
		auto &summary = entry.shapeSummary;
		if (!summary.databaseIntent && summary.nonDatabaseSource) continue;
		const SbString &name = this->next.displayName.getValue().getLength() ?
		    this->next.displayName.getValue() : (summary.sourceName.getLength() ? summary.sourceName : summary.path);
		if (summary.displayName != name) names.emplace_back(&summary.displayName, name);
	    }
	}
	const Obol::InstanceId parent = index && intent == MetadataIntent::Hierarchy ?
	    cad_source_parent_instance(&this->next) : Obol::CadIdBuilder::rootInstance();
	PreparedScalarFields fields(this->source, this->next);
	fields.commit();
	for (auto &shape : shapes) shape->commit();
	for (auto &name : names) *name.first = std::move(name.second);
	if (intent == MetadataIntent::MaterialPolicy) compact_sync_material_policy(index, this->source);
	if (index && intent == MetadataIntent::Hierarchy) {
	    for (auto &instance : index->instances) instance.record.parent = parent;
	    // Parent identity is outside the per-leaf geometry/style stamps.
	    this->source.d->clearCompiledCompactEvidence();
	}
	this->finish(fields, shapes, committed, context);
    }
private:
    void finish(PreparedScalarFields &fields, std::vector<std::unique_ptr<PreparedOwnedMetadata>> &shapes,
	PublicationCommit committed, void *context)
    {
	if (!this->next.d->textures.empty()) {
	    this->source.d->textures = std::move(this->next.d->textures);
	    this->source.d->textureDatabase = this->next.d->textureDatabase;
	}
	this->source.markCompiledAssemblyDirty();
	this->source.markCadBatchDirty();
	if (committed) committed(context);
	fields.restore();
	for (auto &shape : shapes) shape->restore();
	std::exception_ptr failure;
	fields.notify(failure);
	for (auto &shape : shapes) shape->notify(failure);
	if (failure) std::rethrow_exception(failure);
    }
    SoBRLDatabaseSource &source;
    SbModernUtils::SoNodeRef owner;
public:
    SoBRLDatabaseSource &next;
    struct db_i *database;
};

int
SoBRLDatabaseSource::publishStaleState(uint32_t reason, uint32_t revision,
    PublicationCommit committed, void *context)
{
    if (!reason)
	return 0;

    const uint32_t nextReason = this->staleReason.getValue() | reason;
    const bool changed = this->sourceRevision.getValue() != revision ||
	!this->stale.getValue() || this->staleReason.getValue() != nextReason ||
	this->realizationStatus.getValue() != UNREALIZED ||
	this->realizationDiagnostic.getValue().getLength() > 0;
    if (!changed)
	return 0;

    ConfigurationPublication publication(*this);
    publication.next.sourceRevision = revision;
    publication.publish(reason, false, committed, context);
    return 1;
}

void
SoBRLDatabaseSource::failSafeObservedFieldChange(uint32_t reason) noexcept
{
    /* The public field has committed before notify() can prepare its dependent
     * publication.  Establish an allocation-free stale state first so a later
     * preparation failure cannot leave changed identity authorizing old
     * resources.  A repeated field notification completes the owned records. */
    const bool retainExternalFailure = reason == STALE_VIEW &&
	(this->realizationRoleFlags.getValue() & REALIZATION_ROLE_EXTERNAL) &&
	this->realizationStatus.getValue() == FAILED;
    const SbBool statusNotifications = this->realizationStatus.enableNotify(FALSE);
    const SbBool diagnosticNotifications = this->realizationDiagnostic.enableNotify(FALSE);
    const SbBool staleNotifications = this->stale.enableNotify(FALSE);
    const SbBool reasonNotifications = this->staleReason.enableNotify(FALSE);
    const SbBool boundsNotifications = this->sourceBoundsExact.enableNotify(FALSE);

    if (!retainExternalFailure) {
	this->realizationStatus = UNREALIZED;
	this->realizationDiagnostic.setValue(SbString());
    }
    this->stale = TRUE;
    this->staleReason = this->staleReason.getValue() | reason;
    if (invalidation_revokes_source_contract(reason)) {
	this->revokeSourceResourceAuthority();
	this->sourceBoundsExact = FALSE;
    }
    this->markCompiledAssemblyDirty();
    this->markCadBatchDirty();

    this->realizationStatus.enableNotify(statusNotifications);
    this->realizationDiagnostic.enableNotify(diagnosticNotifications);
    this->stale.enableNotify(staleNotifications);
    this->staleReason.enableNotify(reasonNotifications);
    this->sourceBoundsExact.enableNotify(boundsNotifications);
}

void
SoBRLDatabaseSource::publishObservedFieldChange(uint32_t reason)
{
    /* The triggering field has already changed. Complete every dependent
     * source and owned-shape record before that notification continues to
     * later auditors. Reusing the configuration publication also keeps
     * invalidation and resource retirement identical to explicit setters. */
    ConfigurationPublication publication(*this);
    publication.publish(reason);
}

int
SoBRLDatabaseSource::setDatabaseMetadataState(SbBool metadataValid, int regionId,
    int airCode, int materialId, int los, SbBool colorValid, const SbColor &metadataColor,
    const SbString &shader)
{
    return this->setDatabaseMetadataState(metadataValid, regionId, airCode, materialId,
	los, colorValid, metadataColor, shader, nullptr, nullptr);
}

int
SoBRLDatabaseSource::setDatabaseMetadataState(SbBool metadataValid, int regionId,
    int airCode, int materialId, int los, SbBool colorValid, const SbColor &metadataColor,
    const SbString &shader, PublicationCommit committed, void *context)
{
    const SbColor normalizedColor = colorValid ? metadataColor : SbColor(1.0f, 1.0f, 1.0f);
    const auto visit = [&](auto &node, auto field) {
	field(node.databaseMetadataValid, metadataValid);
	field(node.databaseRegionId, regionId);
	field(node.databaseAirCode, airCode);
	field(node.databaseMaterialId, materialId);
	field(node.databaseLos, los);
	field(node.databaseMaterialColorValid, colorValid);
	field(node.databaseMaterialColor, normalizedColor);
	field(node.databaseMaterialShader, shader);
    };
    bool changed = false;
    visit(*this, [&](const auto &field, const auto &value) {
	changed = publication_value_different(field.getValue(), value) || changed;
    });
    if (!changed) return 0;
    ConfigurationPublication publication(*this);
    visit(publication.next, [](auto &field, const auto &value) {
	if (publication_value_different(field.getValue(), value)) field.setValue(value);
    });
    publication.publishDatabaseMetadata(committed, context);
    return 1;
}

int
SoBRLDatabaseSource::setEvaluatedRegionForPath(const char *queryPath, SbBool evaluated)
{
    return this->setEvaluatedRegionForPath(queryPath, evaluated, nullptr, nullptr);
}

int
SoBRLDatabaseSource::setEvaluatedRegionForPath(const char *queryPath, SbBool evaluated,
    PublicationCommit committed, void *context)
{
    const int region = evaluated ? 1 : 0;
    if (this->hasCompactInstanceIndex())
	return this->setCompactInstanceRegionIdForPath(queryPath, TRUE, region, committed, context);

    struct RegionEdit {
	RegionEdit(SoNode &shape, SoSFInt32 &value) : owner(&shape), field(value),
	    notifications(shape, {{{&value, true}}})
	{}
	SbModernUtils::SoNodeRef owner;
	SoSFInt32 &field;
	PreparedFieldNotifications<1> notifications;
    };
    std::vector<std::unique_ptr<RegionEdit>> changes;
    const auto prepare = [&](auto &shape) {
	if (shape.regionId.getValue() == region)
	    return;
	const SbString &shapePath = shape.sourcePath.getValue().getLength() ?
	    shape.sourcePath.getValue() : this->path.getValue();
	if (database_source_path_matches_frontier(shapePath, queryPath))
	    changes.push_back(std::make_unique<RegionEdit>(shape, shape.regionId));
    };
    std::unordered_set<SoNode *> visited;
    for (int i = 0; i < this->getNumChildren(); ++i) {
	visit_owned_nodes(this->getChild(i), visited, [&](SoNode *owned) {
	    if (node_is_auxiliary_vlist(owned))
		return;
	    if (owned->isOfType(SoBRLVListShape::getClassTypeId()))
		prepare(*static_cast<SoBRLVListShape *>(owned));
	    else if (owned->isOfType(SoBRLMeshShape::getClassTypeId()))
		prepare(*static_cast<SoBRLMeshShape *>(owned));
	});
    }
    if (changes.empty())
	return 0;

    // Only the changed integer fields need prepared storage; scalar metadata
    // copies would duplicate unrelated strings for this one-field operation.
    PreparedFieldNotifications<0> sourceNotifications(*this, {});
    for (auto &change : changes)
	change->field = region;
    this->markCompiledAssemblyDirty();
    this->markCadBatchDirty();
    if (committed)
	committed(context);
    sourceNotifications.restore();
    for (auto &change : changes)
	change->notifications.restore();
    std::exception_ptr failure;
    sourceNotifications.notify(failure);
    for (auto &change : changes)
	change->notifications.notify(failure);
    if (failure)
	std::rethrow_exception(failure);
    return static_cast<int>(changes.size());
}

int
SoBRLDatabaseSource::refreshMaterialColorFromDatabase(uint32_t revision, struct db_i *database)
{
    return this->refreshMaterialColorFromDatabase(revision, database, nullptr, nullptr);
}

int
SoBRLDatabaseSource::refreshMaterialColorFromDatabase(uint32_t revision, struct db_i *database,
    PublicationCommit committed, void *context)
{
    if (this->materialRevision.getValue() == revision) return 0;
    if (!database) database = this->d->dbip;
    if (!database) return 0;
    SoBRLDatabaseSource *source = this;
    return refreshMaterialColors(&source, 1, revision, database, committed, context);
}

int
SoBRLDatabaseSource::refreshMaterialColors(SoBRLDatabaseSource *const *sources, size_t count,
    uint32_t revision, struct db_i *database, PublicationCommit committed, void *context,
    PublicationAccept accepted)
{
    if (!count) return 0;
    if (!sources) return -1;
    bool pending = false;
    for (size_t i = 0; i < count; ++i)
	pending = pending || (sources[i] && sources[i]->materialRevision.getValue() != revision);
    if (!pending) return 0;

    struct Target {
	SbModernUtils::SoNodeRef node;
	uint32_t revision;
	uint64_t cadRevision;
	SbUniqueId nodeId;
    };
    std::vector<Target> targets;
    targets.reserve(count);
    for (size_t i = 0; i < count; ++i) {
	auto *source = sources[i];
	if (source) targets.push_back({SbModernUtils::SoNodeRef(source), source->materialRevision.getValue(),
	    source->cadBatchRevisionGet(), source->getNodeId()});
    }
    struct Progress {
	PublicationCommit committed;
	void *context;
	bool changed = false;
    } progress{committed, context, false};
    const auto published = [](void *data) noexcept {
	auto &state = *static_cast<Progress *>(data);
	state.changed = true;
	if (state.committed) state.committed(state.context);
    };
    std::optional<BObolMaterialColorSweep> sweep;
    struct db_i *sweepDatabase = nullptr;
    for (auto &target : targets) {
	auto &source = *static_cast<SoBRLDatabaseSource *>(target.node.get());
	// A callback can replace a scene owner or make a later quiet edit without
	// changing its material revision. Neither authorizes this older sweep.
	if (source.materialRevision.getValue() == revision || source.materialRevision.getValue() != target.revision ||
	    source.cadBatchRevisionGet() != target.cadRevision || source.getNodeId() != target.nodeId ||
	    (accepted && !accepted(&source, context))) continue;
	auto *targetDatabase = database ? database : source.getDatabase();
	if (!targetDatabase) continue;
	// Reuse one cache while its database remains current. Switching databases
	// retires all path, combination and region-color evidence together.
	if (targetDatabase != sweepDatabase) {
	    sweep.emplace(targetDatabase);
	    sweepDatabase = targetDatabase;
	}
	ConfigurationPublication publication(source);
	publication.refreshMaterials(*sweep, revision, published, &progress);
    }
    return progress.changed ? 1 : 0;
}

int
SoBRLDatabaseSource::setRealizationViewPolicy(SbBool viewDependent, SbBool csgLodEnabled,
    SbBool meshLodEnabled, float viewScale, float lodScale, int viewWidth,
    int viewHeight, uint32_t botThreshold, float curveScale, float pointScale)
{
    return this->setRealizationViewPolicy(viewDependent, csgLodEnabled, meshLodEnabled,
	viewScale, lodScale, viewWidth, viewHeight, botThreshold, curveScale, pointScale,
	nullptr, nullptr);
}

int
SoBRLDatabaseSource::setRealizationViewPolicy(SbBool viewDependent, SbBool csgLodEnabled,
    SbBool meshLodEnabled, float viewScale, float lodScale, int viewWidth,
    int viewHeight, uint32_t botThreshold, float curveScale, float pointScale,
    PublicationCommit committed, void *context)
{
    if (lodScale <= 0.0f) lodScale = 1.0f;
    const auto visit = [&](auto &node, auto field) {
	field(node.realizationViewDependent, viewDependent);
	field(node.realizationCsgLodEnabled, csgLodEnabled);
	field(node.realizationMeshLodEnabled, meshLodEnabled);
	field(node.realizationViewScale, viewScale);
	field(node.realizationLodScale, lodScale);
	field(node.realizationViewWidth, viewWidth);
	field(node.realizationViewHeight, viewHeight);
	field(node.realizationBotThreshold, botThreshold);
	field(node.lodBotThreshold, botThreshold);
	field(node.realizationCurveScale, curveScale);
	field(node.realizationPointScale, pointScale);
    };
    bool changed = false;
    visit(*this, [&](const auto &field, const auto &value) {
	changed = publication_value_different(field.getValue(), value) || changed;
    });
    if (!changed) return 0;
    ConfigurationPublication publication(*this);
    visit(publication.next, [](auto &field, const auto &value) {
	if (publication_value_different(field.getValue(), value)) field.setValue(value);
    });
    publication.publishViewPolicy(committed, context);
    return 1;
}

int
SoBRLDatabaseSource::setDisplayState(SbBool sourceRevisionValid, uint32_t sourceRevisionValue,
    uint32_t inputsRevisionValue, SbBool visibleValue, SbBool selectedValue, SbBool highlightedValue,
    int lineStyleValue, int lineWidthValue, float transparencyValue, SbBool colorOverrideValue,
    const SbColor &colorValue, SbBool materialColorValidValue, const SbColor &materialColorValue,
    uint32_t materialRevisionValue)
{
    return this->setDisplayState(sourceRevisionValid, sourceRevisionValue, inputsRevisionValue,
	visibleValue, selectedValue, highlightedValue, lineStyleValue, lineWidthValue, transparencyValue,
	colorOverrideValue, colorValue, materialColorValidValue, materialColorValue, materialRevisionValue,
	nullptr, nullptr);
}

int
SoBRLDatabaseSource::setDisplayState(SbBool sourceRevisionValid, uint32_t sourceRevisionValue,
    uint32_t inputsRevisionValue, SbBool visibleValue, SbBool selectedValue, SbBool highlightedValue,
    int lineStyleValue, int lineWidthValue, float transparencyValue, SbBool colorOverrideValue,
    const SbColor &colorValue, SbBool materialColorValidValue, const SbColor &materialColorValue,
    uint32_t materialRevisionValue, PublicationCommit committed, void *context)
{
    SourceDisplayChanges changes;
    auto &patch = changes.patch;
    patch.visibleValid = patch.selectedValid = patch.highlightedValid = TRUE;
    patch.lineStyleValid = patch.lineWidthValid = patch.transparencyValid = patch.colorOverrideValid = TRUE;
    patch.visible = visibleValue; patch.selected = selectedValue; patch.highlighted = highlightedValue;
    patch.lineStyle = lineStyleValue; patch.lineWidth = lineWidthValue; patch.transparency = transparencyValue;
    patch.colorOverride = colorOverrideValue; patch.colorValid = colorOverrideValue; patch.color = colorValue;
    const bool displayChanged = filter_display_patch(*this, patch);
    const bool sourceChanged = sourceRevisionValid && this->sourceRevision.getValue() != sourceRevisionValue;
    const bool inputsChanged = this->inputsRevision.getValue() != inputsRevisionValue;
    const bool materialValueChanged = materialColorValidValue &&
	!database_source_color_equal(this->materialColor.getValue(), materialColorValue);
    changes.materialColor = this->materialColorValid.getValue() != materialColorValidValue || materialValueChanged;
    changes.materialRevision = this->materialRevision.getValue() != materialRevisionValue;
    if (!displayChanged && !sourceChanged && !inputsChanged && !changes.materialColor && !changes.materialRevision)
	return 0;
    if (sourceChanged || (this->materialColorValid.getValue() && !materialColorValidValue))
	changes.staleReason |= STALE_SOURCE;
    if (inputsChanged) changes.staleReason |= STALE_INPUTS;

    ConfigurationPublication publication(*this);
    auto &next = publication.next;
    apply_display_patch(next, patch);
    if (sourceChanged) next.sourceRevision = sourceRevisionValue;
    if (inputsChanged) next.inputsRevision = inputsRevisionValue;
    next.materialColorValid = materialColorValidValue;
    if (materialValueChanged) next.materialColor = materialColorValue;
    next.materialRevision = materialRevisionValue;
    return publication.publishDisplay(changes, committed, context) ? 1 : 0;
}

int
SoBRLDatabaseSource::applyDisplayPatch(const BObolDatabaseSourceDisplayPatch &patch)
{
    return this->applyDisplayPatch(patch, nullptr, nullptr);
}

int
SoBRLDatabaseSource::applyDisplayPatch(const BObolDatabaseSourceDisplayPatch &patch,
    PublicationCommit committed, void *context)
{
    SourceDisplayChanges changes;
    changes.patch = patch;
    if (!filter_display_patch(*this, changes.patch)) return 0;
    ConfigurationPublication publication(*this);
    apply_display_patch(publication.next, changes.patch);
    return publication.publishDisplay(changes, committed, context) ? 1 : 0;
}

int
SoBRLDatabaseSource::applyPresentationPatch(
    const BObolDatabaseSourcePresentationPatch &patch,
    PublicationCommit committed, void *context)
{
    if (!presentationPatchValid(patch))
	return -1;

    SourceDisplayChanges changes;
    changes.patch = patch.sourceDisplay;
    (void)filter_display_patch(*this, changes.patch);
    changes.presentation = &patch;

    ConfigurationPublication publication(*this);
    apply_display_patch(publication.next, changes.patch);
    return publication.publishDisplay(changes, committed, context) ? 1 : 0;
}

int
SoBRLDatabaseSource::setDisplayNameState(const char *name)
{
    return this->setDisplayNameState(name, nullptr, nullptr);
}

int
SoBRLDatabaseSource::setDisplayNameState(const char *name, PublicationCommit committed, void *context)
{
    const char *nextName = name ? name : "";
    if (database_source_string_equal(this->displayName.getValue(), nextName))
	return 0;

    ConfigurationPublication publication(*this);
    publication.next.displayName = nextName;
    publication.publishMetadata(MetadataIntent::DisplayName, committed, context);
    return 1;
}

int
SoBRLDatabaseSource::setHierarchyState(
    const char *sourceParentInstanceKey,
    uint32_t sourceOccurrenceIndex,
    int sourceBooleanOperation)
{
    return this->setHierarchyState(sourceParentInstanceKey, sourceOccurrenceIndex, sourceBooleanOperation, nullptr, nullptr);
}

int
SoBRLDatabaseSource::setHierarchyState(const char *sourceParentInstanceKey,
    uint32_t sourceOccurrenceIndex, int sourceBooleanOperation, PublicationCommit committed, void *context)
{
    const char *nextParent = sourceParentInstanceKey ?
	sourceParentInstanceKey : "";
    int nextOperation = sourceBooleanOperation;
    if (nextOperation != BOOLEAN_SUBTRACT &&
	nextOperation != BOOLEAN_INTERSECT)
	nextOperation = BOOLEAN_UNION;

    if (database_source_string_equal(this->parentInstanceKey.getValue(),
	    nextParent) &&
	this->occurrenceIndex.getValue() == sourceOccurrenceIndex &&
	this->booleanOperation.getValue() == nextOperation)
	return 0;

    ConfigurationPublication publication(*this);
    publication.next.parentInstanceKey = nextParent;
    publication.next.occurrenceIndex = sourceOccurrenceIndex;
    publication.next.booleanOperation = nextOperation;
    publication.publishMetadata(MetadataIntent::Hierarchy, committed, context);
    return 1;
}

int
SoBRLDatabaseSource::setMaterialPolicyState(int nextMaterialPolicy)
{
    return this->setMaterialPolicyState(nextMaterialPolicy, nullptr, nullptr);
}

int
SoBRLDatabaseSource::setMaterialPolicyState(int nextMaterialPolicy, PublicationCommit committed, void *context)
{
    if (nextMaterialPolicy != MATERIAL_DATABASE)
	nextMaterialPolicy = MATERIAL_INHERIT;
    if (this->materialPolicy.getValue() == nextMaterialPolicy)
	return 0;

    ConfigurationPublication publication(*this);
    publication.next.materialPolicy = nextMaterialPolicy;
    publication.publishMetadata(MetadataIntent::MaterialPolicy, committed, context);
    return 1;
}

int
SoBRLDatabaseSource::setDrawModeState(int nextDrawMode)
{
    const int mode = nextDrawMode == SHADED ? SHADED : WIREFRAME;
    return this->publishDrawRepresentationState(mode, this->representationKey.getValue().getString(),
	this->representationMode.getValue(), ConfigurationIntent::Draw, nullptr, nullptr);
}

int
SoBRLDatabaseSource::publishDrawRepresentationState(int mode, const char *key, int representation,
    ConfigurationIntent intent, PublicationCommit committed, void *context)
{
    const char *nextKey = key ? key : "";
    const bool drawChanged = this->drawMode.getValue() != mode;
    const bool representationChanged = !database_source_string_equal(this->representationKey.getValue(), nextKey) ||
	this->representationMode.getValue() != representation;
    if (!drawChanged && !representationChanged) return 0;
    const bool preserveExternalRealization = intent == ConfigurationIntent::Draw &&
	source_external_realization_supports_draw_mode(*this, mode);
    ConfigurationPublication publication(*this);
    publication.next.drawMode = mode;
    publication.next.representationKey = nextKey;
    publication.next.representationMode = representation;
    if (preserveExternalRealization)
	publication.next.realizationIdentity = source_realization_identity(&publication.next);
    publication.publish(preserveExternalRealization ? STALE_NONE : STALE_DRAW, representationChanged, committed, context);
    return 1;
}

int
SoBRLDatabaseSource::setRepresentationState(const char *sourceRepresentationKey, int sourceRepresentationMode)
{
    return this->publishDrawRepresentationState(this->drawMode.getValue(), sourceRepresentationKey,
	sourceRepresentationMode, ConfigurationIntent::Representation, nullptr, nullptr);
}

int
SoBRLDatabaseSource::retargetDatabaseSourceInstance(const char *sourceInstanceKey,
    const char *sourcePath, uint32_t revision)
{
    return this->retargetDatabaseSourceInstance(sourceInstanceKey, sourcePath, revision, nullptr, nullptr);
}

int
SoBRLDatabaseSource::retargetDatabaseSourceInstance(const char *sourceInstanceKey,
    const char *sourcePath, uint32_t revision, PublicationCommit committed, void *context)
{
    if (!sourcePath || !sourcePath[0]) return -1;
    const char *instance = sourceInstanceKey && sourceInstanceKey[0] ? sourceInstanceKey : sourcePath;
    const bool pathChanged = !database_source_string_equal(this->path.getValue(), sourcePath);
    const bool instanceChanged = !database_source_string_equal(this->instanceKey.getValue(), instance);
    if (!revision) {
	revision = this->sourceRevision.getValue();
	if (pathChanged || instanceChanged) revision = bobol_identity_successor_or_terminate(revision);
    }
    const bool revisionChanged = this->sourceRevision.getValue() != revision;
    if (!pathChanged && !instanceChanged && !revisionChanged) return 0;
    ConfigurationPublication publication(*this);
    publication.next.instanceKey = instance;
    publication.next.path = sourcePath;
    publication.next.sourceRevision = revision;
    publication.publish(pathChanged || revisionChanged ? STALE_SOURCE : STALE_NONE, true, committed, context);
    return 1;
}

static uint32_t
source_configuration_stale_reason(const SoBRLDatabaseSource &source, const char *instance,
    const char *path, const char *representation, int representationMode, struct db_i *database,
    int drawMode, uint32_t revision)
{
    path = path ? path : "";
    instance = instance && instance[0] ? instance : path;
    representation = representation && representation[0] ? representation : instance;
    drawMode = drawMode == SoBRLDatabaseSource::SHADED ? SoBRLDatabaseSource::SHADED : SoBRLDatabaseSource::WIREFRAME;
    uint32_t reason = SoBRLDatabaseSource::STALE_NONE;
    if (source.getDatabase() != database) reason |= SoBRLDatabaseSource::STALE_DATABASE;
    if (source.drawMode.getValue() != drawMode || source.representationMode.getValue() != representationMode)
	reason |= SoBRLDatabaseSource::STALE_DRAW;
    if (!database_source_string_equal(source.path.getValue(), path) ||
	!database_source_string_equal(source.instanceKey.getValue(), instance) ||
	!database_source_string_equal(source.representationKey.getValue(), representation) ||
	source.sourceRevision.getValue() != revision) reason |= SoBRLDatabaseSource::STALE_SOURCE;
    return reason;
}

void
SoBRLDatabaseSource::configureDatabaseSourceInstanceRepresentation(
    const char *sourceInstanceKey,
    const char *sourcePath,
    const char *sourceRepresentationKey,
    int sourceRepresentationMode,
    struct db_i *database,
    int mode,
    uint32_t revision)
{
    const int sanitizedMode = mode == SHADED ? SHADED : WIREFRAME;
    const char *effectivePath = sourcePath ? sourcePath : "";
    const char *effectiveInstanceKey = sourceInstanceKey && sourceInstanceKey[0] ? sourceInstanceKey : effectivePath;
    const char *effectiveRepresentationKey = sourceRepresentationKey && sourceRepresentationKey[0] ?
	sourceRepresentationKey : effectiveInstanceKey;
    const uint32_t reason = source_configuration_stale_reason(*this, effectiveInstanceKey,
	effectivePath, effectiveRepresentationKey, sourceRepresentationMode, database, sanitizedMode, revision);
    if (!reason && !this->auxiliarySource.getValue()) return;

    ConfigurationPublication publication(*this);
    // Arguments may borrow live fields: copy them all before publishing any value.
    publication.next.instanceKey = effectiveInstanceKey;
    publication.next.path = effectivePath;
    publication.next.representationKey = effectiveRepresentationKey;
    publication.next.representationMode = sourceRepresentationMode;
    publication.next.drawMode = sanitizedMode;
    publication.next.sourceRevision = revision;
    publication.next.auxiliarySource = FALSE;
    publication.database = database;
    publication.publish(reason);
}

/* Placement and child paths are one publication, whether replacing the primary
 * drawing or a named auxiliary. Existing unrelated children remain retained. */
class PreparedSourceChildren {
public:
    PreparedSourceChildren(SoBRLDatabaseSource &source, std::vector<SoNode *> next) :
	PreparedSourceChildren(source, source, std::move(next))
    {}
    PreparedSourceChildren(SoBRLDatabaseSource &source, const SoBRLDatabaseSource &configuration,
	std::vector<SoNode *> next) :
	matrix(configuration.drawMatrix.getValue()), placement(nullptr)
    {
	next.erase(std::remove_if(next.begin(), next.end(), node_is_source_placement_transform), next.end());
	/* Auxiliary source metadata describes the placement already inherited
	 * from its parent; another transform would move its geometry twice. */
	if (configuration.drawMatrixValid.getValue() && !configuration.auxiliarySource.getValue()) {
	    SoMatrixTransform *transform = source_placement_transform(&source);
	    if (!transform) {
		transform = new SoMatrixTransform;
		this->placement = SbModernUtils::SoNodeRef(transform);
		transform->setName(SbName(database_source_placement_transform_name()));
	    } else {
		this->placement = SbModernUtils::SoNodeRef(transform);
	    }
	    this->placementNotifications = std::make_unique<PreparedFieldNotifications<1>>(
		*transform, std::array<PublicationFieldChange, 1>{{{&transform->matrix,
		    (transform->matrix.getValue() != this->matrix) != FALSE}}});
	    next.insert(next.begin(), transform);
	}
	this->nextChildren = std::move(next);
	this->children = source.getChildren()->prepareReplacement(this->nextChildren);
    }
    ~PreparedSourceChildren() { this->restore(); }
    void commit()
    {
	if (this->placement)
	    static_cast<SoMatrixTransform *>(this->placement.get())->matrix = this->matrix;
	this->children->commit();
    }
    void restore()
    {
	if (this->placementNotifications) this->placementNotifications->restore();
    }
    void notify(std::exception_ptr &failure)
    {
	this->restore();
	if (this->placementNotifications) this->placementNotifications->notify(failure);
	try { this->children->notify(); }
	catch (...) { if (!failure) failure = std::current_exception(); }
    }
    void notify()
    {
	std::exception_ptr failure;
	this->notify(failure);
	if (failure) std::rethrow_exception(failure);
    }
    const std::vector<SoNode *> &order() const { return this->nextChildren; }
private:
    SbMatrix matrix;
    SbModernUtils::SoNodeRef placement;
    std::unique_ptr<PreparedFieldNotifications<1>> placementNotifications;
    std::vector<SoNode *> nextChildren;
    std::unique_ptr<SoChildList::Replacement> children;
};

/* Source state, owned metadata and placement commit together. A named auxiliary
 * inherits placement metadata, but never another transform; ordinary nested
 * sources retain their own state. Prepare every participant before committing. */
class SoBRLDatabaseSource::StatePublication {
public:
    explicit StatePublication(SoBRLDatabaseSource &target) : source(target), configuration(target) {}
    SoBRLDatabaseSource &next() { return this->configuration.next; }
    void prepare(std::unordered_set<SoNode *> &visited)
    {
	this->prepare(visited, [&](auto &shape) { sync_shape_placement_state(&shape, &this->next()); }, true);
    }
    template <typename Prepare>
    void prepare(std::unordered_set<SoNode *> &visited, Prepare prepareShape, bool placement)
    {
	std::vector<SoNode *> nextChildren;
	if (placement) nextChildren.reserve(size_t(this->source.getNumChildren()));
	for (int i = 0; i < this->source.getNumChildren(); ++i) {
	    SoNode *child = this->source.getChild(i);
	    if (placement) nextChildren.push_back(child);
	    this->prepareChild(child, visited, prepareShape, placement);
	}
	if (placement)
	    this->children = std::make_unique<PreparedSourceChildren>(this->source, this->next(), std::move(nextChildren));
	this->fields = std::make_unique<PreparedScalarFields>(this->source, this->next());
    }
    void publish(PublicationCommit committed, void *context)
    {
	this->commit();
	if (committed) committed(context);
	this->restore();
	std::exception_ptr failure;
	this->notify(failure);
	if (failure) std::rethrow_exception(failure);
    }
private:
    friend class SoBRLDatabaseSource;
    template <typename Prepare>
    void prepareChild(SoNode *child, std::unordered_set<SoNode *> &visited, Prepare prepareShape, bool placement)
    {
	if (!visited.insert(child).second) return;
	if (child->isOfType(SoBRLDatabaseSource::getClassTypeId())) {
	    auto &nested = *static_cast<SoBRLDatabaseSource *>(child);
	    if (!placement || !nested.auxiliarySource.getValue()) return;
	    auto edit = std::make_unique<StatePublication>(nested);
	    sync_shape_placement_state(&edit->next(), &this->next());
	    edit->prepare(visited);
	    this->auxiliaries.push_back(std::move(edit));
	} else if (child->isOfType(SoBRLVListShape::getClassTypeId())) {
	    this->prepareShape(*static_cast<SoBRLVListShape *>(child), prepareShape);
	} else if (child->isOfType(SoBRLMeshShape::getClassTypeId())) {
	    this->prepareShape(*static_cast<SoBRLMeshShape *>(child), prepareShape);
	} else if (child->isOfType(SoGroup::getClassTypeId())) {
	    auto &group = *static_cast<SoGroup *>(child);
	    for (int i = 0; i < group.getNumChildren(); ++i) this->prepareChild(group.getChild(i), visited, prepareShape, placement);
	}
    }
    template <typename Shape, typename Prepare>
    void prepareShape(Shape &shape, Prepare prepare)
    {
	auto edit = std::make_unique<PreparedOwnedMetadata>(shape, prepare);
	if (edit->changed()) this->shapes.push_back(std::move(edit));
    }
    void commit()
    {
	this->fields->commit();
	for (auto &shape : this->shapes) shape->commit();
	if (this->children) {
	    this->children->commit();
	    this->source.syncCompactInstancePlacementState();
	    this->source.markDisplayMeshLodDirty();
	}
	this->source.markCompiledAssemblyDirty();
	this->source.markCadBatchDirty();
	for (auto &auxiliary : this->auxiliaries) auxiliary->commit();
    }
    void restore()
    {
	this->fields->restore();
	for (auto &shape : this->shapes) shape->restore();
	if (this->children) this->children->restore();
	for (auto &auxiliary : this->auxiliaries) auxiliary->restore();
    }
    void notify(std::exception_ptr &failure)
    {
	this->fields->notify(failure);
	for (auto &shape : this->shapes) shape->notify(failure);
	if (this->children) this->children->notify(failure);
	for (auto &auxiliary : this->auxiliaries) auxiliary->notify(failure);
    }
    SoBRLDatabaseSource &source;
    ConfigurationPublication configuration;
    std::vector<std::unique_ptr<PreparedOwnedMetadata>> shapes;
    std::vector<std::unique_ptr<StatePublication>> auxiliaries;
    std::unique_ptr<PreparedSourceChildren> children;
    std::unique_ptr<PreparedScalarFields> fields;
};

static bool
source_placement_transform_matches(const SoBRLDatabaseSource &source, SbBool valid, const SbMatrix &matrix)
{
    const bool expected = valid && !source.auxiliarySource.getValue();
    bool found = false;
    for (int i = 0; i < source.getNumChildren(); ++i) {
	const SoNode *child = source.getChild(i);
	if (!node_is_source_placement_transform(child)) continue;
	if (!expected || found || i != 0 ||
	    !static_cast<const SoMatrixTransform *>(child)->matrix.getValue().equals(matrix, 0.000001f))
	    return false;
	found = true;
    }
    return found == expected;
}

static bool
source_placement_state_matches(const SoBRLDatabaseSource &source, SbBool matrixValid,
    const SbMatrix &matrix, SbBool centerValid, const SbVec3f &center, SbBool sizeValid, float size)
{
    return source.drawMatrixValid.getValue() == matrixValid &&
	source.drawMatrix.getValue().equals(matrix, 0.000001f) &&
	source.drawCenterValid.getValue() == centerValid &&
	database_source_vec3f_equal(source.drawCenter.getValue(), center) &&
	source.drawSizeValid.getValue() == sizeValid &&
	!database_source_float_different(source.drawSize.getValue(), size) &&
	source_placement_transform_matches(source, matrixValid, matrix);
}

int
SoBRLDatabaseSource::setPlacementState(SbBool matrixValid, const SbMatrix &matrix,
    SbBool centerValid, const SbVec3f &center, SbBool sizeValid, float size)
{
    return this->setPlacementState(matrixValid, matrix, centerValid, center, sizeValid, size, nullptr, nullptr);
}

int
SoBRLDatabaseSource::setPlacementState(SbBool matrixValid, const SbMatrix &matrix,
    SbBool centerValid, const SbVec3f &center, SbBool sizeValid, float size,
    PublicationCommit committed, void *context)
{
    const bool matrixChanged = !this->drawMatrix.getValue().equals(matrix, 0.000001f);
    const bool centerChanged = !database_source_vec3f_equal(this->drawCenter.getValue(), center);
    const bool sizeChanged = database_source_float_different(this->drawSize.getValue(), size);
    if (source_placement_state_matches(*this, matrixValid, matrix, centerValid, center, sizeValid, size))
	return 0;

    StatePublication publication(*this);
    auto &next = publication.next();
    next.drawMatrixValid = matrixValid;
    if (matrixChanged) next.drawMatrix = matrix;
    next.drawCenterValid = centerValid;
    if (centerChanged) next.drawCenter = center;
    next.drawSizeValid = sizeValid;
    if (sizeChanged) next.drawSize = size;
    std::unordered_set<SoNode *> visited{this};
    publication.prepare(visited);
    publication.publish(committed, context);
    return 1;
}

int
SoBRLDatabaseSource::publishState(const BObolDatabaseSourcePublishState &state, uint32_t revision,
    PublicationCommit committed, void *context)
{
    StatePublication publication(*this);
    auto &next = publication.next();
    (void)next.d->setDatabaseBinding(this->getDatabase());

    // Normalize through the existing setters on a private scalar candidate.
    // No live geometry, compact registry or external observers are copied.
    const bool policyChanged = state.materialPolicyValid && next.setMaterialPolicyState(state.materialPolicy) > 0;
    uint32_t reason = source_configuration_stale_reason(*this, state.sourceInstanceKey,
	state.sourcePath, state.sourceRepresentationKey, state.representationMode,
	state.database, state.drawMode, revision);
    const bool retiresExternalRealization = state.roleFlagsValid &&
	(this->realizationRoleFlags.getValue() & REALIZATION_ROLE_EXTERNAL) &&
	!(state.roleFlags & REALIZATION_ROLE_EXTERNAL);
    if (retiresExternalRealization)
	reason |= STALE_SOURCE;
    const bool configured = reason || this->auxiliarySource.getValue();
    next.configureDatabaseSourceInstanceRepresentation(state.sourceInstanceKey, state.sourcePath,
	state.sourceRepresentationKey, state.representationMode, state.database, state.drawMode, revision);
    if (retiresExternalRealization)
	next.markStale(STALE_SOURCE);

    bool displayChanged = false;
    if (state.sourceRevisionValid || state.inputsRevision != 0 ||
	next.visible.getValue() != state.visible || next.selected.getValue() != state.selected ||
	next.highlighted.getValue() != state.highlighted || next.lineStyle.getValue() != state.lineStyle ||
	next.lineWidth.getValue() != state.lineWidth ||
	database_source_float_different(next.transparency.getValue(), state.transparency) ||
	next.colorOverride.getValue() != state.colorOverride ||
	(state.colorOverride && !database_source_color_equal(next.color.getValue(), state.color)) ||
	next.materialColorValid.getValue() != state.materialColorValid ||
	(state.materialColorValid && !database_source_color_equal(next.materialColor.getValue(), state.materialColor)) ||
	next.materialRevision.getValue() != state.materialRevision) {
	if (next.inputsRevision.getValue() != state.inputsRevision) reason |= STALE_INPUTS;
	if (next.materialColorValid.getValue() && !state.materialColorValid) reason |= STALE_SOURCE;
	displayChanged = next.setDisplayState(state.sourceRevisionValid, revision, state.inputsRevision,
	    state.visible, state.selected, state.highlighted, state.lineStyle, state.lineWidth,
	    state.transparency, state.colorOverride, state.color, state.materialColorValid,
	    state.materialColor, state.materialRevision) > 0;
    }
    if (next.shadedEdges.getValue() != state.shadedEdges) {
	next.shadedEdges = state.shadedEdges;
	displayChanged = true;
    }
    const bool rolesChanged = state.roleFlagsValid && next.setRealizationRoleFlags(state.roleFlags) > 0;
    const bool viewChanged = state.viewPolicyValid && next.setRealizationViewPolicy(state.viewDependent,
	state.csgLodEnabled, state.meshLodEnabled, state.viewScale, state.lodScale, state.viewWidth,
	state.viewHeight, state.botThreshold, state.curveScale, state.pointScale) > 0;
    const bool realizationChanged = state.realizationStateValid &&
	next.setRealizationState(state.realizationStatus,
	    state.realizedSourceRevision, state.realizedInputsRevision,
	    state.staleReason, state.realizationDiagnostic) > 0;
    const bool placementChanged = state.placementValid &&
	!source_placement_state_matches(*this, state.drawMatrixValid, state.drawMatrix,
	    state.drawCenterValid, state.drawCenter, state.drawSizeValid, state.drawSize);
    if (placementChanged)
	next.setPlacementState(state.drawMatrixValid, state.drawMatrix, state.drawCenterValid,
	    state.drawCenter, state.drawSizeValid, state.drawSize);
    if (!configured && !policyChanged && !displayChanged && !rolesChanged &&
	!viewChanged && !realizationChanged && !placementChanged)
	return 0;

    SourceDisplayChanges display;
    visit_display_patch(next, display.patch, [](const auto &field, SbBool &valid, auto &value) {
	valid = TRUE;
	value = field.getValue();
    });
    (void)filter_display_patch(*this, display.patch);
    display.materialColor = this->materialColorValid.getValue() != next.materialColorValid.getValue() ||
	!database_source_color_equal(this->materialColor.getValue(), next.materialColor.getValue());
    display.materialRevision = this->materialRevision.getValue() != next.materialRevision.getValue();
    BObolMaterialColorSweep sweep(state.database);
    std::unordered_set<SoNode *> visited{this};
    publication.prepare(visited, [&](auto &shape) {
	if (configured) sync_shape_source_state(&shape, &next);
	else if (reason || viewChanged || realizationChanged)
	    sync_shape_owner_state(&shape, &next);
	if (placementChanged) sync_shape_placement_state(&shape, &next);
	if (!shape.databaseIntent.getValue() && shape.nonDatabaseSource.getValue()) return;
	apply_display_patch(shape, display.patch);
	if (policyChanged || display.materialColor) prepare_shape_material_policy(shape, next, sweep);
	else if (display.materialRevision) shape.materialRevision = next.materialRevision.getValue();
    }, placementChanged);
    PreparedCompactDisplay compact(this->d->compactIndex, next, display, *this->d, this->isCompactOccurrenceRegistry());

    (void)this->d->setDatabaseBinding(state.database);
    publication.commit();
    if (configured) compact_sync_draw_mode(this->d->compactIndex, *this);
    compact.commit();
    if (policyChanged) compact_sync_material_policy(this->d->compactIndex, *this);
    if (invalidation_revokes_source_contract(reason))
	this->revokeSourceResourceAuthority();
    this->markDisplayMeshLodVisibilityDirty(compact.visibilityChangedEntries());
    if (committed) committed(context);
    publication.restore();
    std::exception_ptr failure;
    publication.notify(failure);
    if (failure) std::rethrow_exception(failure);
    return 1;
}

class BObolPreparedSourcePublication {
public:
    BObolPreparedSourcePublication(SoBRLDatabaseSource &target,
	const std::vector<SoNode *> &primary, const SbBox3f &bounds,
	bool preserveAuxiliary = true) :
	BObolPreparedSourcePublication(target, target, primary, bounds, TRUE,
	    SoBRLDatabaseSource::REALIZATION_ROLE_EXTERNAL, false, preserveAuxiliary)
    {}

private:
    BObolPreparedSourcePublication(SoBRLDatabaseSource &target,
	const SoBRLDatabaseSource &next, const std::vector<SoNode *> &primary, const SbBox3f &bounds,
	SbBool exact, int roles, bool clearSelection, bool preserveAuxiliary) :
	source(target), realization(target, next.sourceRevision.getValue(), bounds, exact, clearSelection, roles)
    {
	std::vector<SoNode *> nextChildren;
	std::unordered_set<SoNode *> preparedAuxiliary;
	for (int i = 0; preserveAuxiliary && i < target.getNumChildren(); ++i) {
	    SoNode *child = target.getChild(i);
	    if (node_is_auxiliary_source(child)) {
		nextChildren.push_back(child);
	    } else if (node_is_auxiliary_vlist(child)) {
		nextChildren.push_back(child);
		if (preparedAuxiliary.insert(child).second) {
		    auto metadata = std::make_unique<PreparedOwnedMetadata>(
			*static_cast<SoBRLVListShape *>(child), target, next.sourceRevision.getValue(), false);
		    if (metadata->changed()) this->changedNodes.push_back(child);
		    this->auxiliary.push_back(std::move(metadata));
		}
	    }
	}
	nextChildren.insert(nextChildren.end(), primary.begin(), primary.end());
	this->children = std::make_unique<PreparedSourceChildren>(target, std::move(nextChildren));
    }
public:
    ~BObolPreparedSourcePublication() { this->restore(); }

    template <typename Construct>
    static int realize(SoBRLDatabaseSource *target, Construct construct,
	BObolSourceRealizationEffects *effects = nullptr)
    {
	if (!target)
	    return -1;
	auto owner = prepareCandidate(*target);
	auto *detached = static_cast<SoBRLDatabaseSource *>(owner.get());
	const int result = construct(detached);
	if (result <= 0) {
	    if (effects) {
		const std::vector<SoNode *> none;
		effects->prepare(*target, false, detached->realizationDiagnostic.getValue(), none, none);
	    }
	    const int changed = target->publishRealizationState(SoBRLDatabaseSource::FAILED, 0, 0,
		target->staleReason.getValue(), detached->realizationDiagnostic.getValue().getString(), effects);
	    if (effects && !changed) effects->commit(false);
	    return result;
	}
	publish(*target, *detached, effects);
	return result;
    }

    static int refreshWholeSource(SoBRLDatabaseSource &target, uint32_t requestedRevision)
    {
	const uint32_t revision = requestedRevision ? requestedRevision :
	    bobol_identity_successor_or_terminate(target.sourceRevision.getValue());
	BObolDatabaseSourceRealizationCache cache;
	target.seedCompactRealizationCache(&cache);
	auto owner = prepareCandidate(target);
	auto &detached = *static_cast<SoBRLDatabaseSource *>(owner.get());
	detached.sourceRevision = revision;
	/* The old exact bound describes the preceding source contents. */
	detached.clearSourceBounds();
	const int result = target.usesMeshRealization() ?
	    bobol_database_source_construct_mesh_compact_with_cache(&detached, &cache, nullptr) :
	    bobol_database_source_construct_wireframe_compact_with_cache(&detached, &cache, nullptr);
	/* A failed synchronous edit keeps its preceding drawing and revision.
	 * The caller owns subsequent invalidation or fallback realization. */
	if (result <= 0)
	    return -1;
	publish(target, detached);
	return target.getCompactInstanceCount();
    }

    static int publishCompactSnapshot(SoBRLDatabaseSource &target,
	const BObolSourceRealizationStamp &stamp,
	const std::vector<BObolCompactOccurrence> &occurrences,
	const SbBox3f *certifiedBounds,
	const BObolCompactSourceProfile *profile,
	BObolSourceRealizationEffects *effects)
    {
	if (occurrences.empty() || !target.matchesRealizationStamp(stamp))
	    return 0;
	auto owner = prepareCandidate(target);
	auto &detached = *static_cast<SoBRLDatabaseSource *>(owner.get());
	const int result = detached.setCompactOccurrenceRegistry(occurrences);
	if (result <= 0)
	    return result;
	if (certifiedBounds) {
	    (void)detached.setSourceBoundsState(TRUE,
		certifiedBounds->getMin(), certifiedBounds->getMax(), TRUE);
	}
	if (profile && detached.certifyCompactStream(
		static_cast<size_t>(profile->occurrenceCount), profile) < 0)
	    return 0;
	detached.realizationRoleFlags =
	    target.realizationRoleFlags.getValue() |
	    SoBRLDatabaseSource::REALIZATION_ROLE_EXTERNAL;
	/* Preparation is private and normally cannot dispatch a scene edit. Keep
	 * the admission check at the publication boundary so future constructors
	 * cannot accidentally weaken stamped acceptance. */
	if (!target.matchesRealizationStamp(stamp))
	    return 0;
	publish(target, detached, effects);
	return result;
    }

private:
    static SbModernUtils::SoNodeRef prepareCandidate(SoBRLDatabaseSource &target)
    {
	/* Existing geometry stays live; only configuration is copied. This
	 * owning-thread operation borrows the database for private construction. */
	SoBRLDatabaseSource *detached = target.createDetachedRealizationTemplate();
	SbModernUtils::SoNodeRef owner(detached);
	detached->unref();
	(void)detached->d->setDatabaseBinding(target.getDatabase());
	return owner;
    }

    static void publish(SoBRLDatabaseSource &target, SoBRLDatabaseSource &detached,
	BObolSourceRealizationEffects *effects = nullptr)
    {
	std::vector<SoNode *> primary;
	for (int i = 0; i < detached.getNumChildren(); ++i) {
	    SoNode *child = detached.getChild(i);
	    if (!node_is_source_placement_transform(child))
		primary.push_back(child);
	}
	SbBox3f bounds;
	(void)detached.getSourceBounds(bounds);
	BObolPreparedSourcePublication publication(target, detached, primary, bounds,
	    detached.hasExactSourceBounds(), detached.realizationRoleFlags.getValue(),
	    detached.d->compactIndex && !target.d->compactSelectedPaths.empty(), true);
	if (effects) effects->prepare(target, true, detached.realizationDiagnostic.getValue(),
	    publication.children->order(), publication.changedNodes);
	std::unique_ptr<BObolCompactInstanceIndex> index(detached.d->compactIndex);
	detached.d->compactIndex = nullptr;
	if (index) {
	    /* Installation prepares overrides and stable handles against the live
	     * registry before its first write. Remaining publication is quiet and
	     * does not allocate, including child/path and compiled retirement. */
	    target.installCompactInstanceIndex(std::move(index),
		detached.d->compactOccurrenceRegistry, detached.d->compactHandleSourceId);
	} else {
	    target.discardCompactInstanceHistory();
	}
	/* Installation binds the source-mesh contract to the published revision,
	 * which an edit may advance along with its new geometry. */
	target.d->displayMeshLodContractSourceRevision = detached.sourceRevision.getValue();
	target.d->compactExpectedInstanceCount = detached.d->compactExpectedInstanceCount;
	target.d->compactExpectedInstanceCountCertified = detached.d->compactExpectedInstanceCountCertified;
	target.d->compactSourceProfile = detached.d->compactSourceProfile;
	publication.commitFieldsAndChildren();
	if (effects) effects->commit(true);
	std::exception_ptr failure;
	publication.notify(failure);
	if (effects) effects->notify(failure);
	if (failure) std::rethrow_exception(failure);
    }

public:
    void stageEffects(BObolSourceChildEffects *effects) const
    {
	if (!effects) return;
	effects->stageChildOrder(this->source, this->children->order());
	for (auto *node : this->changedNodes) effects->stageFrameEffect(*node);
    }
    void commit()
    {
	this->source.discardCompactInstanceHistory();
	this->commitFieldsAndChildren();
    }
private:
    void commitFieldsAndChildren()
    {
	this->realization.commit();
	for (auto &shape : this->auxiliary) shape->commit();
	this->children->commit();
	/* Retire compiled children only after the prepared child edit removed them,
	 * so cleanup cannot dispatch a legacy partial-removal notification. */
	this->source.clearCompiledAssembly();
    }
public:
    void restore()
    {
	this->realization.restore();
	if (this->children) this->children->restore();
	for (auto &shape : this->auxiliary) shape->restore();
    }
    void notify(std::exception_ptr &failure)
    {
	this->restore();
	this->realization.notify(failure);
	for (auto &shape : this->auxiliary) shape->notify(failure);
	this->children->notify(failure);
    }
    void notify()
    {
	std::exception_ptr failure;
	this->notify(failure);
	if (failure) std::rethrow_exception(failure);
    }
private:
    SoBRLDatabaseSource &source;
    PreparedSourceRealization realization;
    std::vector<std::unique_ptr<PreparedOwnedMetadata>> auxiliary;
    std::vector<SoNode *> changedNodes;
    std::unique_ptr<PreparedSourceChildren> children;
};

int
SoBRLDatabaseSource::publishCompactSnapshot(
    const BObolSourceRealizationStamp &stamp,
    const std::vector<BObolCompactOccurrence> &occurrences,
    const SbBox3f *certifiedBounds,
    const BObolCompactSourceProfile *profile,
    BObolSourceRealizationEffects *effects)
{
    return BObolPreparedSourcePublication::publishCompactSnapshot(*this,
	stamp, occurrences, certifiedBounds, profile, effects);
}

SbBool
SoBRLDatabaseSource::realizePrototypeWireframe(void)
{
    return bobol_database_source_realize_prototype(this);
}

SbBool
bobol_database_source_realize_prototype(SoBRLDatabaseSource *source,
    BObolSourceRealizationEffects *effects)
{
    return BObolPreparedSourcePublication::realize(source,
	construct_prototype_wireframe, effects) > 0 ? TRUE : FALSE;
}

SbBool
bobol_database_source_realize_wireframe_with_cache(
    SoBRLDatabaseSource *source, BObolDatabaseSourceRealizationCache *cache,
    BObolSourceRealizationEffects *effects)
{
    return BObolPreparedSourcePublication::realize(source,
	[&](SoBRLDatabaseSource *detached) {
	    return bobol_database_source_construct_wireframe_with_cache(detached, cache);
	}, effects) > 0 ? TRUE : FALSE;
}

SbBool
bobol_database_source_realize_mesh_with_cache(
    SoBRLDatabaseSource *source, BObolDatabaseSourceRealizationCache *cache,
    BObolSourceRealizationEffects *effects)
{
    return BObolPreparedSourcePublication::realize(source,
	[&](SoBRLDatabaseSource *detached) {
	    return bobol_database_source_construct_mesh_with_cache(detached, cache);
	}, effects) > 0 ? TRUE : FALSE;
}

int
bobol_database_source_realize_wireframe_compact_with_cache(
    SoBRLDatabaseSource *source, BObolDatabaseSourceRealizationCache *cache,
    BObolCompactOccurrenceStream *stream, BObolSourceRealizationEffects *effects)
{
    if (source && source_uses_evaluated_path_realization(source))
	return 0;
    return BObolPreparedSourcePublication::realize(source,
	[&](SoBRLDatabaseSource *detached) {
	    return bobol_database_source_construct_wireframe_compact_with_cache(detached, cache, stream);
	}, effects);
}

int
bobol_database_source_realize_mesh_compact_with_cache(
    SoBRLDatabaseSource *source, BObolDatabaseSourceRealizationCache *cache,
    BObolCompactOccurrenceStream *stream, BObolSourceRealizationEffects *effects)
{
    if (source && source_uses_evaluated_path_realization(source))
	return 0;
    return BObolPreparedSourcePublication::realize(source,
	[&](SoBRLDatabaseSource *detached) {
	    return bobol_database_source_construct_mesh_compact_with_cache(detached, cache, stream);
	}, effects);
}

SbBool
bobol_database_source_construct_realization(SoBRLDatabaseSource *source,
    SbBool mesh, BObolCompactOccurrenceStream *stream)
{
    BObolDatabaseSourceRealizationCache cache;
    if (mesh) {
	if (source_uses_evaluated_points_realization(source))
	    return bobol_database_source_construct_mesh_with_cache(source, &cache);
	return bobol_database_source_construct_mesh_compact_with_cache(source, &cache, stream) > 0;
    }
    if (source_uses_evaluated_wire_realization(source))
	return bobol_database_source_construct_wireframe_with_cache(source, &cache);
    return bobol_database_source_construct_wireframe_compact_with_cache(source, &cache, stream) > 0;
}

static SbBox3f
external_bounds(const SbVec3f *points, int count)
{
    SbVec3f minimum, maximum;
    return external_bounds_from_points(points, count, minimum, maximum) ?
	SbBox3f(minimum, maximum) : SbBox3f();
}

template <typename Shape>
static int
publish_prepared_external_shape(SoBRLDatabaseSource &source, Shape &shape,
    const SbBox3f &bounds, BObolSourceChildEffects *effects)
{
    prepare_realized_shape_owner(shape, source);
    BObolPreparedSourcePublication publication(source, {&shape}, bounds);
    publication.stageEffects(effects);
    if (effects) effects->prepare();
    publication.commit();
    if (effects) effects->commit();
    publication.notify();
    return 1;
}

static SoBRLVListShape *
first_direct_primary_vlist_child(SoBRLDatabaseSource *source)
{
    if (!source)
	return NULL;

    for (int i = 0; i < source->getNumChildren(); i++) {
	SoNode *child = source->getChild(i);
	if (!child || !child->isOfType(SoBRLVListShape::getClassTypeId()))
	    continue;
	if (node_is_auxiliary_vlist(child))
	    continue;
	return static_cast<SoBRLVListShape *>(child);
    }

    return NULL;
}

static SoBRLMeshShape *
first_direct_primary_mesh_child(SoBRLDatabaseSource *source)
{
    if (!source)
	return NULL;

    for (int i = 0; i < source->getNumChildren(); i++) {
	SoNode *child = source->getChild(i);
	if (child && child->isOfType(SoBRLMeshShape::getClassTypeId()))
	    return static_cast<SoBRLMeshShape *>(child);
    }

    return NULL;
}

BObolSceneLightRealization::BObolSceneLightRealization(void) :
    kind(BOBOL_SCENE_LIGHT_POINT),
    position(0.0f, 0.0f, 0.0f),
    direction(0.0f, 0.0f, -1.0f),
    color(1.0f, 1.0f, 1.0f),
    intensity(1.0f),
    coneAngleDeg(180.0f)
{
}

int
SoBRLDatabaseSource::clearRealizedGeometry(SbBool preserveAuxiliary)
{
    std::vector<int> removedIndices;
    int removedRealizedGeometry = 0;
    for (int i = 0; i < this->getNumChildren(); ++i) {
	SoNode *child = this->getChild(i);
	const bool retained = node_is_source_placement_transform(child) ||
	    (preserveAuxiliary && source_retains_realized_child(child));
	if (retained)
	    continue;
	removedIndices.push_back(i);
	if (child != this->d->compiledAssembly)
	    removedRealizedGeometry = 1;
    }

    /* Prepare every path and lifetime change before touching live state.  The
     * compact registry and compiled assembly do not allocate while clearing,
     * so observers can run only after the complete retirement is visible. */
    auto removal = this->getChildren()->prepareRemoval(std::move(removedIndices));
    if (removal)
	removal->commit();
    this->discardCompactInstanceHistory();
    this->clearCompiledAssembly();
    if (removal)
	removal->notify();
    return removedRealizedGeometry;
}

class PreparedExternalPrimaryClear {
public:
    explicit PreparedExternalPrimaryClear(SoBRLDatabaseSource &source) : empty(nullptr)
    {
	SoBRLVListShape *wire = first_direct_primary_vlist_child(&source);
	SoBRLMeshShape *mesh = first_direct_primary_mesh_child(&source);
	if (!wire && !mesh) {
	    wire = new SoBRLVListShape;
	    this->empty = SbModernUtils::SoNodeRef(wire);
	    assign_external_primary_identity(wire, &source, "line-set", "line");
	    prepare_realized_shape_owner(*wire, source);
	    this->nodes.push_back(wire);
	    return;
	}
	if (wire) {
	    this->nodes.push_back(wire);
	    this->clearing.push_back(std::make_unique<PreparedOwnedMetadata>(*wire, source, true));
	}
	if (mesh) {
	    this->nodes.push_back(mesh);
	    this->clearing.push_back(std::make_unique<PreparedOwnedMetadata>(*mesh, source, true));
	}
    }
    void publish(BObolPreparedSourcePublication &publication,
	BObolSourceChildEffects *effects)
    {
	if (effects) {
	    for (const auto &shape : this->clearing)
		if (shape->changed()) effects->stageFrameEffect(*shape->target());
	    publication.stageEffects(effects);
	    effects->prepare();
	}
	for (auto &shape : this->clearing) shape->commit();
	publication.commit();
	if (effects) effects->commit();
	for (auto &shape : this->clearing) shape->restore();
	std::exception_ptr failure;
	publication.notify(failure);
	for (auto &shape : this->clearing) shape->notify(failure);
	if (failure) std::rethrow_exception(failure);
    }
    std::vector<SoNode *> nodes;
private:
    SbModernUtils::SoNodeRef empty;
    std::vector<std::unique_ptr<PreparedOwnedMetadata>> clearing;
};

static int
publish_external_primary_clear(SoBRLDatabaseSource &source,
    BObolSourceChildEffects *effects)
{
    PreparedExternalPrimaryClear empty(source);
    BObolPreparedSourcePublication publication(source, empty.nodes, SbBox3f());
    empty.publish(publication, effects);
    return 1;
}

int
SoBRLDatabaseSource::clearExternalPrimaryGeometry(void)
{
    return this->clearExternalPrimaryGeometry(nullptr);
}

int
SoBRLDatabaseSource::clearExternalPrimaryGeometry(
    BObolSourceChildEffects *effects)
{
    return publish_external_primary_clear(*this, effects);
}

int
SoBRLDatabaseSource::publishExternalLineSet(
    const BObolExternalLineSet &lineSet)
{
    return this->publishExternalLineSet(lineSet, nullptr);
}

int
SoBRLDatabaseSource::publishExternalLineSet(
    const BObolExternalLineSet &lineSet,
    BObolSourceChildEffects *effects)
{
    if (lineSet.count < 0 || (lineSet.count > 0 && !lineSet.points))
	return 0;

    std::vector<int32_t> fallbackCommands;
    const int32_t *commands = lineSet.commands;
    if (lineSet.count > 0) {
	if (!commands) {
	    fallbackCommands.reserve(lineSet.count);
	    for (int i = 0; i < lineSet.count; i++)
		fallbackCommands.push_back(i == 0 ? SoBRLVListShape::MOVE :
					   SoBRLVListShape::DRAW);
	    commands = fallbackCommands.data();
	}
	for (int i = 0; i < lineSet.count; i++) {
	    if (!external_vlist_command_valid(commands[i]))
		return 0;
	}
    }

    if (lineSet.count == 0)
	return this->clearExternalPrimaryGeometry(effects);

    SoBRLVListShape *shape = new SoBRLVListShape;
    SbModernUtils::SoNodeRef preparedShape(shape);

    assign_external_primary_identity(shape, this,
				     external_string_or_default(lineSet.sourceType, "line-set"),
				     external_string_or_default(lineSet.geometryKind, "line"));
    shape->setLineSet(lineSet.points, commands, lineSet.count);
    shape->setPrecisePoints(lineSet.precisePoints, lineSet.count);
    return publish_prepared_external_shape(*this, *shape,
	external_bounds(lineSet.points, lineSet.count), effects);
}

int
SoBRLDatabaseSource::publishExternalPointSet(
    const BObolExternalPointSet &pointSet)
{
    return this->publishExternalPointSet(pointSet, nullptr);
}

int
SoBRLDatabaseSource::publishExternalPointSet(
    const BObolExternalPointSet &pointSet,
    BObolSourceChildEffects *effects)
{
    if (pointSet.count < 0 || (pointSet.count > 0 && !pointSet.points))
	return 0;

    if (pointSet.count == 0)
	return this->clearExternalPrimaryGeometry(effects);

    std::vector<int32_t> commands;
    commands.reserve(pointSet.count);
    for (int i = 0; i < pointSet.count; i++)
	commands.push_back(SoBRLVListShape::POINT);

    BObolExternalLineSet lineSet;
    lineSet.points = pointSet.points;
    lineSet.commands = commands.data();
    lineSet.precisePoints = pointSet.precisePoints;
    lineSet.count = pointSet.count;
    lineSet.sourceType =
	external_string_or_default(pointSet.sourceType, "point-set");
    lineSet.geometryKind =
	external_string_or_default(pointSet.geometryKind, "point");
    return this->publishExternalLineSet(lineSet, effects);
}

int
SoBRLDatabaseSource::publishExternalTriangleMesh(
    const BObolExternalTriangleMesh &triangleMesh)
{
    return this->publishExternalTriangleMesh(triangleMesh, nullptr);
}

int
SoBRLDatabaseSource::publishExternalTriangleMesh(
    const BObolExternalTriangleMesh &triangleMesh,
    BObolSourceChildEffects *effects)
{
    if (triangleMesh.pointCount < 0 || triangleMesh.indexCount < 0 ||
	triangleMesh.normalCount < 0 ||
	(triangleMesh.pointCount > 0 && !triangleMesh.points) ||
	(triangleMesh.indexCount > 0 && !triangleMesh.indices) ||
	(triangleMesh.normalCount > 0 && !triangleMesh.normals) ||
	(triangleMesh.normalCount > 0 &&
	 triangleMesh.normalCount != triangleMesh.indexCount) ||
	(triangleMesh.indexCount % 3) != 0)
	return 0;

    if (triangleMesh.pointCount == 0 || triangleMesh.indexCount == 0)
	return this->clearExternalPrimaryGeometry(effects);

    for (int i = 0; i < triangleMesh.indexCount; i++) {
	const int32_t index = triangleMesh.indices[i];
	if (index < 0 || index >= triangleMesh.pointCount)
	    return 0;
    }

    SoBRLMeshShape *shape = triangleMesh.lodBacked ?
			    new SoBRLLodMeshShape : new SoBRLMeshShape;
    SbModernUtils::SoNodeRef preparedShape(shape);
    if (triangleMesh.lodBacked)
	shape->setLodBackedMesh(TRUE);

    assign_external_primary_identity(shape, this,
				     external_string_or_default(triangleMesh.sourceType,
					     "indexed-face-set"),
				     external_string_or_default(triangleMesh.geometryKind, "surface"));
    std::vector<SbVec3f> points(triangleMesh.points,
	triangleMesh.points + triangleMesh.pointCount);
    std::vector<int32_t> indices(triangleMesh.indices,
	triangleMesh.indices + triangleMesh.indexCount);
    std::vector<SbVec3f> normals;
    if (triangleMesh.normalCount > 0)
	normals.assign(triangleMesh.normals,
	    triangleMesh.normals + triangleMesh.normalCount);
    sanitize_triangle_normals(normals, points, indices);
    shape->setIndexedTriangles(points.data(), static_cast<int>(points.size()),
	indices.data(), static_cast<int>(indices.size()),
	normals.empty() ? NULL : normals.data(),
	static_cast<int>(normals.size()));
    return publish_prepared_external_shape(*this, *shape,
	external_bounds(triangleMesh.points, triangleMesh.pointCount), effects);
}

int
SoBRLDatabaseSource::publishExternalAnnotation(
    const BObolExternalAnnotation &annotation)
{
    return this->publishExternalAnnotation(annotation, nullptr);
}

int
SoBRLDatabaseSource::publishExternalAnnotation(
    const BObolExternalAnnotation &annotation,
    BObolSourceChildEffects *effects)
{
    if (annotation.linePointCount < 0 || annotation.annotationPointCount < 0 ||
	annotation.segmentCount < 0 ||
	(annotation.linePointCount > 0 && !annotation.linePoints) ||
	(annotation.annotationPointCount > 0 &&
	 !annotation.annotationPoints) ||
	(annotation.segmentCount > 0 && !annotation.segments))
	return 0;

    if (annotation.lineCommands) {
	for (int i = 0; i < annotation.linePointCount; i++) {
	    if (!external_vlist_command_valid(annotation.lineCommands[i]))
		return 0;
	}
    }

    std::vector<int32_t> fallbackCommands;
    const int32_t *lineCommands = annotation.lineCommands;
    if (annotation.linePointCount > 0 && !lineCommands) {
	fallbackCommands.reserve(annotation.linePointCount);
	for (int i = 0; i < annotation.linePointCount; i++)
	    fallbackCommands.push_back(i == 0 ? SoBRLVListShape::MOVE :
				       SoBRLVListShape::DRAW);
	lineCommands = fallbackCommands.data();
    }

    SoBRLVListShape *shape = new SoBRLVListShape;
    SbModernUtils::SoNodeRef preparedShape(shape);

    assign_external_primary_identity(shape, this,
				     external_string_or_default(annotation.sourceType, "annotation"),
				     external_string_or_default(annotation.geometryKind, "annotation"));
    shape->setLineSet(annotation.linePoints, lineCommands,
		      annotation.linePointCount);
    shape->setPrecisePoints(annotation.preciseLinePoints,
			    annotation.linePointCount);
    shape->annotationBasePoint = annotation.basePoint;
    if (annotation.annotationPointCount > 0)
	shape->annotationPoint.setValues(0, annotation.annotationPointCount,
					 annotation.annotationPoints);
    else
	shape->annotationPoint.setNum(0);
    if (annotation.preciseAnnotationPoints)
	shape->setPreciseAnnotationPoints(annotation.preciseAnnotationPoints,
					  annotation.annotationPointCount);

    shape->annotationSegmentKind.setNum(annotation.segmentCount);
    shape->annotationSegmentStart.setNum(annotation.segmentCount);
    shape->annotationSegmentEnd.setNum(annotation.segmentCount);
    shape->annotationTextRefPoint.setNum(annotation.segmentCount);
    shape->annotationText.setNum(annotation.segmentCount);
    shape->annotationSegmentTextValid.setNum(annotation.segmentCount);
    for (int i = 0; i < annotation.segmentCount; i++) {
	const BObolExternalAnnotationSegment &segment =
	    annotation.segments[i];
	int kind = SoBRLVListShape::ANNOTATION_SEGMENT_NONE;
	if (segment.kind == BObolExternalAnnotationSegment::SEGMENT_LINE)
	    kind = SoBRLVListShape::ANNOTATION_SEGMENT_LINE;
	else if (segment.kind == BObolExternalAnnotationSegment::SEGMENT_TEXT)
	    kind = SoBRLVListShape::ANNOTATION_SEGMENT_TEXT;
	shape->annotationSegmentKind.set1Value(i, kind);
	shape->annotationSegmentStart.set1Value(i, segment.lineStart);
	shape->annotationSegmentEnd.set1Value(i, segment.lineEnd);
	shape->annotationTextRefPoint.set1Value(i, segment.textRefPoint);
	shape->annotationText.set1Value(i,
					(segment.text && segment.text[0]) ? segment.text : "");
	shape->annotationSegmentTextValid.set1Value(i,
		(kind == SoBRLVListShape::ANNOTATION_SEGMENT_TEXT &&
		 segment.text && segment.text[0]) ? TRUE : FALSE);
    }

    return publish_prepared_external_shape(*this, *shape,
	external_bounds(annotation.linePoints, annotation.linePointCount), effects);
}

void
primitive_realization_line_set_free(
    struct rt_primitive_lod_realization *realization)
{
    rt_primitive_lod_realization_free(realization);
}

int32_t
primitive_realization_command_to_vlist_command(int command)
{
    switch (command) {
	case RT_PRIMITIVE_LINE_MOVE:
	    return SoBRLVListShape::MOVE;
	case RT_PRIMITIVE_LINE_DRAW:
	    return SoBRLVListShape::DRAW;
	case RT_PRIMITIVE_POINT_DRAW:
	    return SoBRLVListShape::POINT;
	default:
	    break;
    }
    return -1;
}

SoBRLVListShape *
vlist_from_primitive_realization_line_set(
    struct rt_primitive_lod_realization *realization,
    const char *geometryKind)
{
    if (!realization || !realization->has_line_set)
	return NULL;

    std::unique_ptr<rt_primitive_lod_realization, decltype(&primitive_realization_line_set_free)> storage(
	realization, primitive_realization_line_set_free);
    if (realization->line_count > static_cast<size_t>(INT_MAX)) {
	return NULL;
    }

    if (realization->line_count == 0 || !realization->line_points) {
	return NULL;
    }

    std::vector<SbVec3f> points;
    std::vector<int32_t> commands;
    std::vector<double> precisePoints;
    points.reserve(realization->line_count);
    commands.reserve(realization->line_count);
    precisePoints.reserve(realization->line_count * 3);
    for (size_t i = 0; i < realization->line_count; i++) {
	const int32_t command =
	    primitive_realization_command_to_vlist_command(
		realization->line_commands ? realization->line_commands[i] :
		RT_PRIMITIVE_LINE_DRAW);
	if (command < 0) {
	    return NULL;
	}
	points.push_back(SbVec3f(
			     static_cast<float>(realization->line_points[i][X]),
			     static_cast<float>(realization->line_points[i][Y]),
			     static_cast<float>(realization->line_points[i][Z])));
	commands.push_back(command);
	precisePoints.push_back(realization->line_points[i][X]);
	precisePoints.push_back(realization->line_points[i][Y]);
	precisePoints.push_back(realization->line_points[i][Z]);
    }

    SoBRLVListShape *shape = new SoBRLVListShape;
    SbModernUtils::SoNodeRef prepared(shape);
    shape->setLineSet(points.empty() ? NULL : points.data(),
		      commands.empty() ? NULL : commands.data(),
		      static_cast<int>(points.size()));
    shape->setPrecisePoints(precisePoints.empty() ? NULL :
			    precisePoints.data(),
			    static_cast<int>(points.size()));
    shape->geometryKind = geometryKind && geometryKind[0] ?
			  geometryKind : "line";
    prepared.release()->unrefNoDelete();
    return shape;
}

static int
publish_primitive_realization_line_set(
    SoBRLDatabaseSource *source,
    struct rt_primitive_lod_realization *realization,
    const char *sourceType,
    BObolSourceChildEffects *effects)
{
    if (!source || !realization || !realization->has_line_set)
	return 0;
    if (!realization->line_count) {
	primitive_realization_line_set_free(realization);
	return publish_external_primary_clear(*source, effects);
    }
    SoBRLVListShape *shape = vlist_from_primitive_realization_line_set(realization, "line");
    if (!shape)
	return -1;
    SbModernUtils::SoNodeRef prepared(shape);
    assign_external_primary_identity(shape, source,
	external_string_or_default(sourceType, "primitive-wireframe"), "line");
    const SoBRLVListShape *geometry = shape->getGeometrySource();
    return publish_prepared_external_shape(*source, *shape,
	external_bounds(geometry->point.getNum() ? geometry->point.getValues(0) : nullptr,
	    geometry->point.getNum()), effects);
}

static void
configure_auxiliary_line_set(SoBRLVListShape *shape,
    const SoBRLDatabaseSource *source, const char *name,
    const SbVec3f *points, const int32_t *commands, int count,
    const BObolAuxiliaryLineSetDisplayState *displayState)
{
    const char *sourcePath = source->path.getValue().getString();
    const uint32_t revision = source->sourceRevision.getValue();
    SbString identity = source_record_identity(source, sourcePath);
    if (identity.getLength() > 0)
	identity += "::";
    identity += name;

    shape->sourcePath = sourcePath ? sourcePath : "";
    shape->sourceName = name;
    shape->sourceType = "auxiliary-line-set";
    shape->sourceId = revision;
    shape->displayName = name;
    shape->geometryName = name;
    shape->sourceIdentity = identity;
    shape->cacheIdentity = record_identity_with_revision(identity.getString(),
			   revision);
    shape->databaseIntent = TRUE;
    shape->overlayIntent = FALSE;
    shape->hudIntent = FALSE;
    shape->localSource = FALSE;
    shape->sharedSource = FALSE;
    shape->nonDatabaseSource = FALSE;
    shape->drawMode = source_record_draw_mode(source);
    shape->recordRole = "auxiliary";
    shape->geometryKind = "line";
    if (displayState && displayState->valid) {
	shape->drawMode = displayState->drawMode;
	shape->visible = displayState->visible;
	shape->highlighted = displayState->highlighted;
	shape->lineStyle = displayState->lineStyle;
	shape->lineWidth = displayState->lineWidth;
	shape->transparency = displayState->transparency;
	shape->materialColorValid = displayState->materialColorValid;
	shape->materialColor = displayState->materialColor;
	shape->materialRevision = displayState->materialRevision;
	shape->colorOverride = FALSE;
	shape->color = displayState->materialColor;
    } else {
	sync_shape_display_state(shape, source);
    }
    sync_shape_placement_state(shape, source);
    shape->setLineSet(points, commands, count);
    sync_shape_owner_state(shape, source);
}

struct primitive_submodel_publish_ctx {
    SoBRLDatabaseSource *source = nullptr;
    std::vector<SbModernUtils::SoNodeRef> children;
    BObolMaterialColorSweep *materialSweep = nullptr;
    SbBox3f bounds;
    bool failed = false;
    std::exception_ptr failure;
};

static union tree *
primitive_submodel_wireframe_leaf(struct db_tree_state *tsp,
    const struct db_full_path *pathp, struct directory *dp, void *clientData)
{
    auto *ctx = static_cast<primitive_submodel_publish_ctx *>(clientData);
    if (!ctx || !ctx->source || ctx->failed || !tsp || !tsp->ts_dbip || !pathp || !dp)
	return TREE_NULL;
    /* Keep exceptions inside the C walk so it can retire traversal resources. */
    try {
	BObolDrawingPath drawing(*tsp, *pathp, ctx->materialSweep);
	tsp = &drawing.state;
	pathp = &drawing.path;
	std::unique_ptr<char, void (*)(char *)> pathName(
	    pathp && pathp->fp_len > 0 ? db_path_to_string(pathp) : nullptr,
	    [](char *name) { bu_free(name, "BObol submodel leaf path string"); });
	std::string name = pathName && pathName.get()[0] ? pathName.get() :
	    (dp->d_namep ? dp->d_namep : "submodel_leaf");
	struct rt_db_internal intern;
	RT_DB_INTERNAL_INIT(&intern);
	if (rt_db_get_internal(&intern, dp, tsp->ts_dbip, NULL) < 0) {
	    ctx->failed = true;
	    return TREE_NULL;
	}
	std::unique_ptr<rt_db_internal, decltype(&rt_db_free_internal)> imported(&intern, rt_db_free_internal);
	std::vector<SbVec3f> points;
	std::vector<int32_t> commands;
	if (!internal_payload_magic_valid(&intern) ||
	    plot_internal_to_vlist_geometry(points, commands, &intern, tsp->ts_ttol, tsp->ts_tol) < 0 ||
	    points.empty() || points.size() != commands.size() || points.size() > size_t(INT_MAX)) {
	    ctx->failed = true;
	    return TREE_NULL;
	}
	for (SbVec3f &point : points) {
	    point_t original, transformed;
	    VSET(original, point[X], point[Y], point[Z]);
	    MAT4X3PNT(transformed, tsp->ts_mat, original);
	    point.setValue(float(transformed[X]), float(transformed[Y]), float(transformed[Z]));
	    ctx->bounds.extendBy(point);
	}
	SoBRLVListShape *shape = new SoBRLVListShape;
	SbModernUtils::SoNodeRef prepared(shape);
	shape->setName(SbName(name.c_str()));
	configure_auxiliary_line_set(shape, ctx->source, name.c_str(), points.data(), commands.data(),
	    int(points.size()), nullptr);
	prepare_realized_shape_owner(*shape, *ctx->source);
	ctx->children.push_back(std::move(prepared));
	return make_nop_tree();
    } catch (...) {
	ctx->failed = true;
	ctx->failure = std::current_exception();
	return TREE_NULL;
    }
}

static int
publish_primitive_submodel_wireframe(SoBRLDatabaseSource *source,
    struct rt_db_internal *intern, const struct bg_tess_tol *ttol,
    const struct bn_tol *tol, BObolSourceChildEffects *effects)
{
    if (!source || !intern || intern->idb_type != ID_SUBMODEL || !intern->idb_ptr)
	return 0;
    auto *submodel = static_cast<struct rt_submodel_internal *>(intern->idb_ptr);
    RT_SUBMODEL_CK_MAGIC(submodel);
    struct db_i *dbip = DBI_NULL;
    std::unique_ptr<db_i, decltype(&db_close)> opened(nullptr, db_close);
    if (bu_vls_strlen(&submodel->file) != 0) {
	dbip = db_open(bu_vls_addr(&submodel->file), DB_OPEN_READONLY);
	if (dbip == DBI_NULL) return -1;
	opened.reset(dbip);
	if (!db_is_directory_non_empty(dbip) && db_dirbuild(dbip) < 0) return -1;
    } else {
	RT_CK_DBI(submodel->dbip);
	dbip = const_cast<struct db_i *>(submodel->dbip);
    }
    struct bn_tol localTol;
    if (!tol) {
	BN_TOL_INIT_SET_TOL(&localTol);
	tol = &localTol;
    }
    struct bg_tess_tol localTtol;
    if (!ttol) {
	BG_TESS_TOL_INIT_SET_TOL(&localTtol);
	ttol = &localTtol;
    }
    struct db_tree_state state;
    RT_DBTS_INIT(&state);
    state.ts_dbip = dbip;
    state.ts_ttol = ttol;
    state.ts_tol = tol;
    MAT_COPY(state.ts_mat, submodel->root2leaf);
    BObolMaterialColorSweep materialSweep(dbip, bu_vls_addr(&submodel->treetop));
    primitive_submodel_publish_ctx ctx;
    ctx.source = source;
    ctx.materialSweep = &materialSweep;
    const char *argv[] = {bu_vls_addr(&submodel->treetop), nullptr};
    const int ret = db_walk_tree_leaf_instances(dbip, 1, argv, 1, &state, 0, nullptr,
	primitive_submodel_wireframe_leaf, &ctx);
    if (ctx.failure) std::rethrow_exception(ctx.failure);
    if (ret < 0 || ctx.failed) return -1;
    PreparedExternalPrimaryClear empty(*source);
    std::vector<SoNode *> children = empty.nodes;
    for (const auto &child : ctx.children) children.push_back(child.get());
    BObolPreparedSourcePublication publication(*source, children, ctx.bounds, false);
    empty.publish(publication, effects);
    return ctx.children.empty() ? 0 : 1;
}

int
SoBRLDatabaseSource::publishPrimitiveWireframe(
    struct rt_db_internal *intern,
    const struct bg_tess_tol *ttol,
    const struct bn_tol *tol)
{
    return this->publishPrimitiveWireframe(intern, ttol, tol, nullptr);
}

int
SoBRLDatabaseSource::publishPrimitiveWireframe(
    struct rt_db_internal *intern,
    const struct bg_tess_tol *ttol,
    const struct bn_tol *tol,
    BObolSourceChildEffects *effects)
{
    if (!intern)
	return 0;
    if (!internal_payload_magic_valid(intern))
	return -1;

    if (intern->idb_type == ID_SUBMODEL)
	return publish_primitive_submodel_wireframe(this, intern, ttol, tol, effects);

    if (intern->idb_meth && intern->idb_meth->ft_wireframe_line_set) {
	struct rt_primitive_lod_realization realization;
	memset(&realization, 0, sizeof(realization));
	std::unique_ptr<rt_primitive_lod_realization, decltype(&primitive_realization_line_set_free)> storage(
	    &realization, primitive_realization_line_set_free);
	struct bn_tol localTol;
	const struct bn_tol *useTol = tol;
	if (!useTol) {
	    BN_TOL_INIT_SET_TOL(&localTol);
	    useTol = &localTol;
	}
	struct bg_tess_tol localTtol;
	const struct bg_tess_tol *useTtol = ttol;
	if (!useTtol) {
	    BG_TESS_TOL_INIT_SET_TOL(&localTtol);
	    useTtol = &localTtol;
	}
	int ret = intern->idb_meth->ft_wireframe_line_set(&realization,
	    intern, useTtol, useTol);
	if (ret < 0 || !realization.has_line_set) {
	    return -1;
	}
	return publish_primitive_realization_line_set(this, storage.release(),
		"line-set", effects);
    }

    SoBRLVListShape *shape =
	vlist_from_plot_internal(intern, this, ttol, tol);
    if (!shape)
	return -1;

    SbModernUtils::SoNodeRef prepared(shape);
    const bool annotation = primitive_is_annotation(intern->idb_type,
			    primitive_type_label(intern));
    assign_external_primary_identity(shape, this,
				     annotation ? "annotation" : "line-set",
				     annotation ? "annotation" : "line");
    const SoBRLVListShape *geometry = shape->getGeometrySource();
    return publish_prepared_external_shape(*this, *shape,
	external_bounds(geometry->point.getNum() ? geometry->point.getValues(0) : nullptr,
	    geometry->point.getNum()), effects);
}

void
SoBRLDatabaseSource::syncCompactInstanceDisplayState(void)
{
    this->rebuildCompactInstanceDisplayState(TRUE);
}

Obol::InstanceStyle
compact_entry_style_from_source(const SoBRLDatabaseSource *source,
	const BObolCompactInstanceEntry &entry, SbBool selected,
	SbBool highlighted)
{
    Obol::InstanceStyle style;
    if (!source)
	return style;

    const BObolRealizedShapeSummary &summary = entry.shapeSummary;
    const bool inheritColor = source->materialColorValid.getValue() &&
	(source->materialPolicy.getValue() != SoBRLDatabaseSource::MATERIAL_DATABASE ||
	 !entry.semantic.materialColorValid);
    style.hasColorOverride = true;
    style.useGeometryColor = !(selected || highlighted || summary.ghosted ||
	source->colorOverride.getValue());
    cad_shape_color(selected, source->selectedColor.getValue(), highlighted,
	source->highlightedColor.getValue(), summary.ghosted,
	source->ghostedColor.getValue(), source->colorOverride.getValue(),
	source->color.getValue(), inheritColor || entry.semantic.materialColorValid,
	inheritColor ? source->materialColor.getValue() : entry.semantic.materialColor, source->color.getValue(),
	source->transparency.getValue(), style.color);
    if (style.useGeometryColor)
	style.texture = source->textureImage(entry.semantic.materialShader);
    style.lineWidth = source->lineWidth.getValue() > 0 ?
	static_cast<float>(source->lineWidth.getValue()) : 1.0f;
    if (source->lineStyle.getValue() != 0)
	style.linePattern = 0xcf33u;
    return style;
}

bool
compact_set_material_styles(BObolCompactInstanceEntry &entry, const SoBRLDatabaseSource &source, bool colorsOnly)
{
    const auto nextStyle = [&](const Obol::InstanceStyle &current, SbBool selected, SbBool highlighted) {
	const auto appearance = compact_entry_style_from_source(&source, entry, selected, highlighted);
	if (!colorsOnly) return appearance;
	auto result = current;
	for (int axis = 0; axis < 3; ++axis) result.color[axis] = appearance.color[axis];
	result.texture = appearance.texture;
	return result;
    };
    const auto normal = nextStyle(entry.normalStyle, FALSE, FALSE);
    const auto selected = nextStyle(entry.selectedStyle, TRUE, FALSE);
    const auto highlighted = nextStyle(entry.highlightedStyle, FALSE, TRUE);
    const bool changed = !compact_style_equal(entry.normalStyle, normal) ||
	!compact_style_equal(entry.selectedStyle, selected) || !compact_style_equal(entry.highlightedStyle, highlighted);
    entry.normalStyle = normal;
    entry.selectedStyle = selected;
    entry.highlightedStyle = highlighted;
    return changed;
}

bool
compact_sync_entry_from_source(BObolCompactInstanceEntry &entry,
	const SoBRLDatabaseSource *source)
{
    if (!source) return false;

    // Display policy must not overwrite the occurrence's database semantics.
    BObolRealizedShapeSummary &summary = entry.shapeSummary;
    if (summary.databaseIntent || !summary.nonDatabaseSource)
	summary.displayName = source->displayName.getValue().getLength() ? source->displayName.getValue() :
	    (summary.sourceName.getLength() ? summary.sourceName : summary.path);
    summary.drawMode = source_record_draw_mode(source);
    summary.hiddenLine = summary.drawMode == BOBOL_LOD_DRAW_HIDDEN_LINE;
    summary.materialRevision = source->materialRevision.getValue();
    summary.colorOverride = source->colorOverride.getValue();
    summary.color = source->color.getValue();
    return compact_set_material_styles(entry, *source);
}

static Obol::InstanceUpdate *
compact_instance_update(BObolCompactInstanceIndex &index, size_t ordinal)
{
    const auto &entry = index.entries[ordinal];
    if (ordinal < index.instances.size() && index.instances[ordinal].instance == entry.instance)
	return &index.instances[ordinal];
    auto found = std::find_if(index.instances.begin(), index.instances.end(),
	[&entry](const Obol::InstanceUpdate &update) { return update.instance == entry.instance; });
    return found != index.instances.end() ? &*found : nullptr;
}

void
compact_sync_instance_style(BObolCompactInstanceIndex &index, size_t ordinal)
{
    if (auto *update = compact_instance_update(index, ordinal))
	update->record.style = index.entries[ordinal].style;
}

void
SoBRLDatabaseSource::rebuildCompactInstanceDisplayState(
    SbBool syncSourceState)
{
    if (!this->d->compactIndex)
	return;

    this->d->compactIndex->hiddenInstances.clear();
    this->d->compactIndex->selectedInstances.clear();
    this->d->compactIndex->unpickableInstances.clear();

    for (size_t i = 0; i < this->d->compactIndex->entries.size(); i++) {
	BObolCompactInstanceEntry &entry = this->d->compactIndex->entries[i];
	const SbBool previousVisible = entry.visible;
	const SbBool previousSelectable = entry.selectable;
	const SbBool previousSelected = entry.selected;
	const SbBool previousHighlighted = entry.highlighted;
	const bool appearanceChanged = syncSourceState && compact_sync_entry_from_source(entry, this);
	const SbString &sourceInstanceKey = compact_instance_identity(entry);
	if (entry.semantic.sourceInstanceKey != sourceInstanceKey) {
	    entry.semantic.sourceInstanceKey = sourceInstanceKey;
	    compact_note_semantic_change(entry);
	}

	if (entry.visible != previousVisible ||
	    entry.selectable != previousSelectable)
	    entry.visibilityRevision = compact_next_revision(
		entry.visibilityRevision);
	if (entry.selected != previousSelected ||
	    entry.highlighted != previousHighlighted)
	    entry.selectionRevision = compact_next_revision(
		entry.selectionRevision);
	if (appearanceChanged)
	    entry.appearanceRevision = compact_next_revision(
		entry.appearanceRevision);
	entry.style = compact_effective_style(entry);
	compact_sync_shape_summary_state(entry);
	if (!entry.visible)
	    this->d->compactIndex->hiddenInstances.push_back(entry.instance);
	if (entry.selected)
	    this->d->compactIndex->selectedInstances.push_back(entry.instance);
	if (!entry.selectable)
	    this->d->compactIndex->unpickableInstances.push_back(entry.instance);

	compact_sync_instance_style(*this->d->compactIndex, i);
    }
}

void
SoBRLDatabaseSource::syncCompactInstancePlacementState(void)
{
    if (!this->d->compactIndex)
	return;

    auto &index = *this->d->compactIndex;
    for (size_t ordinal = 0; ordinal < index.entries.size(); ++ordinal) {
	auto &entry = index.entries[ordinal];
	SbMatrix localTransform = entry.geometryTransform;
	localTransform.multRight(entry.placementTransform);
	entry.localTransform = localTransform;
	const SbMatrix nextMatrix = cad_instance_matrix(this,
	    entry.localTransform);
	if (!entry.localToSource.equals(nextMatrix, 0.000001f)) {
	    entry.localToSource = nextMatrix;
	    entry.placementRevision = compact_next_revision(
		entry.placementRevision);
	}
	if (auto *update = compact_instance_update(index, ordinal))
	    update->record.localToRoot = entry.localToSource;
    }
}

void
SoBRLDatabaseSource::syncRealizedShapeOwnerState(void)
{
    this->syncCompactInstanceDisplayState();
    this->markCompiledAssemblyDirty();
    sync_realized_shape_owner_state_in_node(this, this);
}

SoBRLVListShape *
SoBRLDatabaseSource::getRealizedShape(void) const
{
    return this->getRealizedShape(0);
}

static SoBRLVListShape *
find_shape_in_node(SoNode *node, int &index)
{
    if (!node)
	return NULL;

    if (node->isOfType(SoBRLVListShape::getClassTypeId())) {
	if (index == 0)
	    return static_cast<SoBRLVListShape *>(node);
	index--;
	return NULL;
    }

    if (node->isOfType(SoGroup::getClassTypeId()) &&
	!node->isOfType(SoBRLDatabaseSource::getClassTypeId())) {
	SoGroup *group = static_cast<SoGroup *>(node);
	for (int i = 0; i < group->getNumChildren(); i++) {
	    SoBRLVListShape *shape = find_shape_in_node(group->getChild(i), index);
	    if (shape)
		return shape;
	}
    }

    return NULL;
}

SoBRLVListShape *
SoBRLDatabaseSource::getRealizedShape(int index) const
{
    if (index < 0)
	return NULL;
    for (int i = 0; i < this->getNumChildren(); i++) {
	SoBRLVListShape *shape = find_shape_in_node(this->getChild(i), index);
	if (shape)
	    return shape;
    }
    return NULL;
}

static SbBool
vlist_shape_is_auxiliary(const SoBRLVListShape *shape)
{
    return shape &&
	   bu_strcmp(shape->recordRole.getValue().getString(), "auxiliary") == 0 ?
	   TRUE : FALSE;
}


SoBRLVListShape *
SoBRLDatabaseSource::findAuxiliaryVListShape(const char *name) const
{
    if (!name || !name[0])
	return NULL;

    for (int i = 0; i < this->getNumChildren(); i++) {
	SoNode *node = this->getChild(i);
	if (!node || !node->isOfType(SoBRLVListShape::getClassTypeId()))
	    continue;

	SoBRLVListShape *shape = static_cast<SoBRLVListShape *>(node);
	if (vlist_shape_is_auxiliary(shape) &&
	    bu_strcmp(shape->geometryName.getValue().getString(), name) == 0)
	    return shape;
    }

    return NULL;
}

SoBRLDatabaseSource *
SoBRLDatabaseSource::findAuxiliarySource(const char *sourcePath) const
{
    if (!sourcePath || !sourcePath[0])
	return NULL;

    for (int i = 0; i < this->getNumChildren(); i++) {
	SoNode *node = this->getChild(i);
	if (!node || !node->isOfType(SoBRLDatabaseSource::getClassTypeId()))
	    continue;

	SoBRLDatabaseSource *source = static_cast<SoBRLDatabaseSource *>(node);
	if (!source->auxiliarySource.getValue())
	    continue;

	const char *candidate = source->path.getValue().getString();
	if (bu_strcmp(candidate, sourcePath) == 0 ||
	    bu_strcmp(database_source_skip_leading_slash(candidate),
		   database_source_skip_leading_slash(sourcePath)) == 0)
	    return source;
    }

    return NULL;
}


static int
publish_auxiliary_removal(SoBRLDatabaseSource &source, std::vector<int> indices,
    BObolSourceChildEffects *effects)
{
    if (indices.empty()) return 0;
    const int removed = static_cast<int>(indices.size());
    auto removal = source.getChildren()->prepareRemoval(indices);
    std::vector<SoNode *> nextChildren;
    nextChildren.reserve(size_t(source.getNumChildren()) - indices.size());
    for (int i = 0; i < source.getNumChildren(); ++i)
	if (std::find(indices.begin(), indices.end(), i) == indices.end())
	    nextChildren.push_back(source.getChild(i));
    if (effects) {
	effects->stageChildOrder(source, nextChildren);
	effects->prepare();
    }
    removal->commit();
    if (effects) effects->commit();
    removal->notify();
    return removed;
}

static int
remove_auxiliary_child(SoBRLDatabaseSource &source, SoNode *child,
    BObolSourceChildEffects *effects)
{
    if (!child) return 0;
    const int index = source.findChild(child);
    if (index < 0) return 0;
    return publish_auxiliary_removal(source, {index}, effects);
}

static void
copy_auxiliary_shape_state(SoBRLVListShape &next, const SoBRLVListShape &previous)
{
    /* Copy semantic/display overrides, not geometry that this operation replaces.
     * In particular, primitive selection and edit intent survive named updates. */
    next.setName(previous.getName());
    const auto geometryFields = external_geometry_fields(next);
    const SoFieldData *data = static_cast<const SoFieldContainer &>(next).getFieldData();
    for (int i = 0; i < data->getNumFields(); ++i) {
	SoField *field = data->getField(&next, i);
	const SoField *old = previous.getField(data->getFieldName(i));
	if (field != &next.sharedGeometry &&
	    std::find(geometryFields.begin(), geometryFields.end(), field) == geometryFields.end())
	    field->copyFrom(*old);
	field->enableNotify(old->isNotifyEnabled());
    }
    next.enableNotify(previous.isNotifyEnabled());
}

class PreparedAuxiliaryLine {
public:
    PreparedAuxiliaryLine(SoBRLDatabaseSource &source, const SoBRLDatabaseSource &configuration,
	const char *name, const SbVec3f *points, const int32_t *commands, int count,
	const BObolAuxiliaryLineSetDisplayState *displayState) :
	previous(source.findAuxiliaryVListShape(name)), owner(new SoBRLVListShape)
    {
	auto &next = *static_cast<SoBRLVListShape *>(this->owner.get());
	next.setName(SbName(name));
	if (this->previous) copy_auxiliary_shape_state(next, *this->previous);
	std::vector<int32_t> fallbackCommands;
	if (!commands) {
	    fallbackCommands.assign(size_t(count), SoBRLVListShape::DRAW);
	    fallbackCommands.front() = SoBRLVListShape::MOVE;
	    commands = fallbackCommands.data();
	}
	configure_auxiliary_line_set(&next, &configuration, name, points, commands, count, displayState);
	std::vector<SoNode *> nextChildren;
	nextChildren.reserve(size_t(source.getNumChildren()) + (this->previous ? 0 : 1));
	for (int i = 0; i < source.getNumChildren(); ++i) {
	    SoNode *child = source.getChild(i);
	    nextChildren.push_back(child == this->previous ? &next : child);
	}
	if (!this->previous) nextChildren.push_back(&next);
	this->publication = std::make_unique<PreparedSourceChildren>(source, configuration, std::move(nextChildren));
    }
    SoBRLVListShape *replacedShape() const { return this->previous; }
    const std::vector<SoNode *> &order() const { return this->publication->order(); }
    void commit() { this->publication->commit(); }
    void restore() { this->publication->restore(); }
    void notify(std::exception_ptr &failure) { this->publication->notify(failure); }
    void notify() { this->publication->notify(); }
private:
    SoBRLVListShape *previous;
    SbModernUtils::SoNodeRef owner;
    std::unique_ptr<PreparedSourceChildren> publication;
};

int
SoBRLDatabaseSource::setAuxiliaryLineSet(const char *name,
    const SbVec3f *points, const int32_t *commands, int count,
    const BObolAuxiliaryLineSetDisplayState *displayState)
{
    return this->publishAuxiliaryLineSet(name, points, commands, count, displayState, nullptr);
}

int
SoBRLDatabaseSource::publishAuxiliaryLineSet(const char *name,
    const SbVec3f *points, const int32_t *commands, int count,
    const BObolAuxiliaryLineSetDisplayState *displayState,
    BObolSourceChildEffects *effects)
{
    if (!name || !name[0] || count < 0 || (count > 0 && !points))
	return 0;
    if (!count)
	return remove_auxiliary_child(*this, this->findAuxiliaryVListShape(name), effects);
    PreparedAuxiliaryLine publication(*this, *this, name, points, commands, count, displayState);
    if (effects) {
	effects->stageChildOrder(*this, publication.order());
	effects->prepare();
    }
    publication.commit();
    if (effects) effects->commit();
    publication.notify();
    return 1;
}


int
SoBRLDatabaseSource::setAuxiliarySourceLineSet(const char *sourcePath,
    const char *auxDisplayName, const SbVec3f *points, const int32_t *commands,
    int count, const BObolAuxiliaryLineSetDisplayState *displayState)
{
    return this->publishAuxiliarySourceLineSet(sourcePath, auxDisplayName, points,
	commands, count, displayState, nullptr);
}

int
SoBRLDatabaseSource::publishAuxiliarySourceLineSet(const char *sourcePath,
    const char *auxDisplayName, const SbVec3f *points, const int32_t *commands,
    int count, const BObolAuxiliaryLineSetDisplayState *displayState,
    BObolSourceChildEffects *effects)
{
    if (!sourcePath || !sourcePath[0] || count < 0 || (count > 0 && !points))
	return 0;
    SoBRLDatabaseSource *source = this->findAuxiliarySource(sourcePath);
    if (!count)
	return remove_auxiliary_child(*this, source, effects);

    const bool inserted = source == nullptr;
    SbModernUtils::SoNodeRef sourceOwner(source ? source : new SoBRLDatabaseSource);
    source = static_cast<SoBRLDatabaseSource *>(sourceOwner.get());
    const std::string sourceNameStorage = stable_name_from_path(sourcePath, 1);
    const char *sourceName = sourceNameStorage.empty() ? sourcePath : sourceNameStorage.c_str();
    if (inserted) source->setName(SbName(sourceName));

    auto *candidate = source->createDetachedRealizationTemplate();
    SbModernUtils::SoNodeRef candidateOwner(candidate);
    candidate->unref();
    auto &next = *candidate;
    /* Only configuration is copied. The named source retains its routing
     * identity and field sensors; no live field changes during preparation. */
    next.instanceKey = sourcePath;
    next.path = sourcePath;
    next.representationKey = sourcePath;
    next.representationMode = REPRESENTATION_DEFAULT;
    next.drawMode = this->drawMode.getValue() == SHADED ? SHADED : WIREFRAME;
    next.sourceRevision = this->sourceRevision.getValue();
    (void)next.d->setDatabaseBinding(this->d->dbip);
    next.auxiliarySource = TRUE;
    next.displayName = (auxDisplayName && auxDisplayName[0]) ?
			  auxDisplayName : sourceName;
    next.visible = this->visible.getValue();
    next.selected = this->selected.getValue();
    next.highlighted = this->highlighted.getValue();
    next.lineStyle = this->lineStyle.getValue();
    next.lineWidth = this->lineWidth.getValue();
    next.transparency = this->transparency.getValue();
    next.materialColorValid = this->materialColorValid.getValue();
    next.materialColor = this->materialColor.getValue();
    next.materialRevision = this->materialRevision.getValue();
    next.databaseMetadataValid = this->databaseMetadataValid.getValue();
    next.databaseRegionId = this->databaseRegionId.getValue();
    next.databaseAirCode = this->databaseAirCode.getValue();
    next.databaseMaterialId = this->databaseMaterialId.getValue();
    next.databaseLos = this->databaseLos.getValue();
    next.databaseMaterialColorValid =
	this->databaseMaterialColorValid.getValue();
    next.databaseMaterialColor = this->databaseMaterialColor.getValue();
    next.databaseMaterialShader =
	this->databaseMaterialShader.getValue();
    next.colorOverride = this->colorOverride.getValue();
    next.color = this->color.getValue();
    next.selectedColor = this->selectedColor.getValue();
    next.highlightedColor = this->highlightedColor.getValue();
    next.ghostedColor = this->ghostedColor.getValue();
    next.drawMatrixValid = this->drawMatrixValid.getValue();
    next.drawMatrix = this->drawMatrix.getValue();
    next.drawCenterValid = this->drawCenterValid.getValue();
    next.drawCenter = this->drawCenter.getValue();
    next.drawSizeValid = this->drawSizeValid.getValue();
    next.drawSize = this->drawSize.getValue();

    next.realizedRevision = next.sourceRevision.getValue();
    next.realizedSourceRevision = next.sourceRevision.getValue();
    next.realizedInputsRevision = next.inputsRevision.getValue();
    next.realizedViewRevision = next.viewRevision.getValue();
    next.realizationStatus = REALIZED;
    next.realizationDiagnostic = "";
    next.realizationIdentity = source_realization_identity(&next);
    next.stale = FALSE;
    next.staleReason = STALE_NONE;
    next.clearSourceBounds();

    const char *shapeName = (auxDisplayName && auxDisplayName[0]) ? auxDisplayName : sourceName;
    PreparedAuxiliaryLine line(*source, next, shapeName, points, commands, count, displayState);
    std::vector<std::unique_ptr<PreparedOwnedMetadata>> shapes;
    std::unordered_set<SoNode *> visited;
    for (int i = 0; i < source->getNumChildren(); ++i) {
	SoNode *child = source->getChild(i);
	if (child != line.replacedShape())
	    prepare_owned_shape_edit(child, next, next.sourceRevision.getValue(), shapes, visited);
    }
    PreparedScalarFields fields(*source, next);
    std::vector<SoNode *> nextChildren;
    nextChildren.reserve(size_t(this->getNumChildren()) + (inserted ? 1 : 0));
    for (int i = 0; i < this->getNumChildren(); ++i) nextChildren.push_back(this->getChild(i));
    if (inserted) nextChildren.push_back(source);
    PreparedSourceChildren parent(*this, std::move(nextChildren));
    const auto retiredStream = source->d->compactStagedSourceStream;

    const auto commitSourceState = [&] {
	(void)source->d->setDatabaseBinding(this->d->dbip);
	source->d->compactSourceProfile = BObolCompactSourceProfile();
	source->d->displayMeshLodContractRevisionValid = FALSE;
	source->d->compactStagedSourceStream.reset();
	bobol_identity_advance(source->d->compactPopulationEpoch);
	fields.commit();
    };
    /* The new source is still private, so expose its prepared identity to the
     * scene walk without exposing a partial publication to observers. */
    const bool preparedInsertedState = inserted && effects;
    if (preparedInsertedState) commitSourceState();

    if (effects) {
	effects->stageChildOrder(*source, line.order());
	if (inserted) effects->stageChildOrder(*this, parent.order());
	for (const auto &shape : shapes)
	    if (shape->changed()) effects->stageFrameEffect(*shape->target());
	effects->prepare();
    }

    if (!preparedInsertedState) commitSourceState();
    for (auto &shape : shapes) shape->commit();
    line.commit();
    source->markCompiledAssemblyDirty();
    source->markCadBatchDirty();
    parent.commit();
    if (effects) effects->commit();
    fields.restore();
    for (auto &shape : shapes) shape->restore();
    line.restore();
    parent.restore();
    std::exception_ptr failure;
    fields.notify(failure);
    for (auto &shape : shapes) shape->notify(failure);
    line.notify(failure);
    parent.notify(failure);
    if (failure) std::rethrow_exception(failure);
    return 1;
}


int
SoBRLDatabaseSource::clearAuxiliaryShapes(void)
{
    return this->removeAuxiliaryShapes(nullptr);
}

int
SoBRLDatabaseSource::removeAuxiliaryShapes(BObolSourceChildEffects *effects)
{
    std::vector<int> indices;
    for (int i = 0; i < this->getNumChildren(); ++i) {
	SoNode *child = this->getChild(i);
	if (node_is_auxiliary_source(child) || node_is_auxiliary_vlist(child))
	    indices.push_back(i);
    }
    return publish_auxiliary_removal(*this, std::move(indices), effects);
}

SoBRLMeshShape *
SoBRLDatabaseSource::getRealizedMesh(void) const
{
    return this->getRealizedMesh(0);
}

static SoBRLMeshShape *
find_mesh_in_node(SoNode *node, int &index)
{
    if (!node)
	return NULL;

    if (node->isOfType(SoBRLMeshShape::getClassTypeId())) {
	if (index == 0)
	    return static_cast<SoBRLMeshShape *>(node);
	index--;
	return NULL;
    }

    if (node->isOfType(SoGroup::getClassTypeId()) &&
	!node->isOfType(SoBRLDatabaseSource::getClassTypeId())) {
	SoGroup *group = static_cast<SoGroup *>(node);
	for (int i = 0; i < group->getNumChildren(); i++) {
	    SoBRLMeshShape *shape = find_mesh_in_node(group->getChild(i), index);
	    if (shape)
		return shape;
	}
    }

    return NULL;
}

SoBRLMeshShape *
SoBRLDatabaseSource::getRealizedMesh(int index) const
{
    if (index < 0)
	return NULL;
    for (int i = 0; i < this->getNumChildren(); i++) {
	SoBRLMeshShape *shape = find_mesh_in_node(this->getChild(i), index);
	if (shape)
	    return shape;
    }
    return NULL;
}

SoBRLMaterialObject *
SoBRLDatabaseSource::getRealizedMaterialObject(void) const
{
    return this->getRealizedMaterialObject(0);
}

static SoBRLMaterialObject *
find_material_object_in_node(SoNode *node, int &index)
{
    if (!node)
	return NULL;

    if (node->isOfType(SoBRLMaterialObject::getClassTypeId())) {
	if (index == 0)
	    return static_cast<SoBRLMaterialObject *>(node);
	index--;
	return NULL;
    }

    if (node->isOfType(SoGroup::getClassTypeId()) &&
	!node->isOfType(SoBRLDatabaseSource::getClassTypeId())) {
	SoGroup *group = static_cast<SoGroup *>(node);
	for (int i = 0; i < group->getNumChildren(); i++) {
	    SoBRLMaterialObject *object =
		find_material_object_in_node(group->getChild(i), index);
	    if (object)
		return object;
	}
    }

    return NULL;
}

SoBRLMaterialObject *
SoBRLDatabaseSource::getRealizedMaterialObject(int index) const
{
    for (int i = 0; i < this->getNumChildren(); i++) {
	SoBRLMaterialObject *object =
	    find_material_object_in_node(this->getChild(i), index);
	if (object)
	    return object;
    }
    return NULL;
}

static int
count_shapes_in_node(SoNode *node)
{
    if (!node)
	return 0;

    if (node->isOfType(SoBRLVListShape::getClassTypeId()))
	return 1;

    int ret = 0;
    if (node->isOfType(SoGroup::getClassTypeId())) {
	SoGroup *group = static_cast<SoGroup *>(node);
	for (int i = 0; i < group->getNumChildren(); i++)
	    ret += count_shapes_in_node(group->getChild(i));
    }

    return ret;
}

int
SoBRLDatabaseSource::getRealizedShapeCount(void) const
{
    int ret = 0;
    for (int i = 0; i < this->getNumChildren(); i++)
	ret += count_shapes_in_node(this->getChild(i));
    return ret;
}

SbBool
SoBRLDatabaseSource::hasRealizedWireGeometry(void) const
{
    /*
     * Compact indexes maintain these channel counts transactionally on every
     * append and in-place geometry replacement.  Scanning all occurrences
     * here made each LoD submission timer O(scene size); at 50k leaves this
     * single predicate dominated the otherwise idle owner thread.
     */
    if (this->d->compactIndexActive && this->d->compactIndex)
	return this->d->compactIndex->wireCount > 0 ? TRUE : FALSE;
    return this->getRealizedShapeCount() > 0 ? TRUE : FALSE;
}

static int
count_meshes_in_node(SoNode *node)
{
    if (!node)
	return 0;

    if (node->isOfType(SoBRLMeshShape::getClassTypeId()))
	return 1;

    int ret = 0;
    if (node->isOfType(SoGroup::getClassTypeId())) {
	SoGroup *group = static_cast<SoGroup *>(node);
	for (int i = 0; i < group->getNumChildren(); i++)
	    ret += count_meshes_in_node(group->getChild(i));
    }

    return ret;
}

int
SoBRLDatabaseSource::getRealizedMeshCount(void) const
{
    int ret = 0;
    for (int i = 0; i < this->getNumChildren(); i++)
	ret += count_meshes_in_node(this->getChild(i));
    return ret;
}

SbBool
SoBRLDatabaseSource::hasRealizedMeshGeometry(void) const
{
    if (this->d->compactIndexActive && this->d->compactIndex)
	return this->d->compactIndex->shadedCount > 0 ? TRUE : FALSE;
    return this->getRealizedMeshCount() > 0 ? TRUE : FALSE;
}

SbBool
SoBRLDatabaseSource::hasDisplayMeshLodRequests(void) const
{
    return (this->d->compactIndexActive && this->d->compactIndex &&
	    this->d->compactIndex->sourceMeshRequestCount > 0 &&
	    this->d->displayMeshLodContractRevisionValid &&
	    this->d->displayMeshLodContractSourceRevision ==
		this->sourceRevision.getValue() &&
	    this->d->displayMeshLodContractInputsRevision ==
	this->inputsRevision.getValue()) ? TRUE : FALSE;
}

SbBool
SoBRLDatabaseSource::hasDisplayLodTargets(void) const
{
    return this->getDisplayLodTargetCount() > 0 ? TRUE : FALSE;
}

size_t
SoBRLDatabaseSource::getDisplayLodTargetCount(void) const
{
    if (!this->d->compactIndexActive || !this->d->compactIndex)
	return 0;
    if (this->hasDisplayMeshLodRequests())
	return this->d->compactIndex->displayLodTargetCount;
    return this->d->compactIndex->residentProgressiveGeometryCount;
}

SbBool
SoBRLDatabaseSource::hasDisplayResidentProgressiveGeometry(void) const
{
    return this->getDisplayResidentProgressiveGeometryCount() > 0 ?
	TRUE : FALSE;
}

size_t
SoBRLDatabaseSource::getDisplayResidentProgressiveGeometryCount(void) const
{
    return this->d->compactIndexActive && this->d->compactIndex ?
	this->d->compactIndex->residentProgressiveGeometryCount : 0;
}

size_t
SoBRLDatabaseSource::getDisplayMeshLodRequestCount(void) const
{
    return this->hasDisplayMeshLodRequests() ?
	this->d->compactIndex->sourceMeshRequestCount : 0;
}

uint64_t
SoBRLDatabaseSource::getDisplayMeshLodRevision(void) const
{
    return this->d->displayMeshLodRevision;
}

template <typename Delta>
static SbBool
database_source_display_mesh_lod_changed_entries(
    uint64_t revision, uint64_t currentRevision, uint64_t floorRevision,
    const std::deque<Delta> &deltas, std::vector<size_t> &entryIndices,
    SbBool *coverageInvalidated)
{
    entryIndices.clear();
    if (coverageInvalidated)
	*coverageInvalidated = FALSE;
    if (revision == currentRevision)
	return TRUE;
    if (!revision || revision > currentRevision || revision < floorRevision)
	return FALSE;

    for (const Delta &delta : deltas) {
	if (delta.revision <= revision)
	    continue;
	entryIndices.insert(entryIndices.end(), delta.entryIndices.begin(),
	    delta.entryIndices.end());
	if (coverageInvalidated && delta.coverageInvalidated)
	    *coverageInvalidated = TRUE;
    }
    if (entryIndices.empty())
	return FALSE;
    std::sort(entryIndices.begin(), entryIndices.end());
    entryIndices.erase(std::unique(entryIndices.begin(),
	entryIndices.end()), entryIndices.end());
    return TRUE;
}

SbBool
SoBRLDatabaseSource::getDisplayMeshLodChangedEntries(
    uint64_t revision, std::vector<size_t> &entryIndices,
    SbBool *coverageInvalidated) const
{
    return database_source_display_mesh_lod_changed_entries(
	revision, this->d->displayMeshLodRevision,
	this->d->displayMeshLodDeltaFloorRevision,
	this->d->displayMeshLodDeltas, entryIndices, coverageInvalidated);
}

uint64_t
SoBRLDatabaseSource::getDisplayMeshLodVisibilityRevision(void) const
{
    return this->d->displayMeshLodVisibilityRevision;
}

SbBool
SoBRLDatabaseSource::getDisplayMeshLodVisibilityChangedEntries(
    uint64_t revision, std::vector<size_t> &entryIndices) const
{
    return database_source_display_mesh_lod_changed_entries(
	revision, this->d->displayMeshLodVisibilityRevision,
	this->d->displayMeshLodVisibilityDeltaFloorRevision,
	this->d->displayMeshLodVisibilityDeltas, entryIndices, NULL);
}



int
SoBRLDatabaseSource::refreshCompactObjectGeometry(
    const char *objectPath, uint32_t nextSourceRevision)
{
    if (!this->isCompactOccurrenceRegistry() || !this->d->compactIndex ||
	!this->d->dbip || !objectPath || !objectPath[0])
	return 0;

    const std::string databasePath =
	database_source_db_path_without_instance_suffixes(objectPath);
    const char *objectName = strrchr(databasePath.c_str(), '/');
    objectName = objectName && objectName[1] ? objectName + 1 : databasePath.c_str();
    if (!objectName[0])
	return 0;

    struct directory *dp = db_lookup(this->d->dbip, objectName, LOOKUP_QUIET);
    if (!dp)
	return -1;
    if (dp->d_flags & RT_DIR_COMB)
	return BObolPreparedSourcePublication::refreshWholeSource(*this, nextSourceRevision);

    std::vector<size_t> matching;
    const std::unordered_map<std::string, std::vector<size_t>>::const_iterator
	bySourceName = this->d->compactIndex->entryIndicesBySourceName.find(objectName);
    if (bySourceName != this->d->compactIndex->entryIndicesBySourceName.end())
	matching.insert(matching.end(), bySourceName->second.begin(),
	    bySourceName->second.end());
    const std::unordered_map<std::string, std::vector<size_t>>::const_iterator
	byLeaf = this->d->compactIndex->entryIndicesByLeaf.find(objectName);
    if (byLeaf != this->d->compactIndex->entryIndicesByLeaf.end())
	matching.insert(matching.end(), byLeaf->second.begin(), byLeaf->second.end());
    std::sort(matching.begin(), matching.end());
    matching.erase(std::unique(matching.begin(), matching.end()),
	matching.end());
    if (matching.empty())
	return 0;

    /* A root overview has coverage identity and an unselectable baseline.
     * Refresh its complete occurrence through the existing source publication
     * owner; a geometry-only edit would retain provisional interaction state. */
    for (size_t index : matching) {
	if (BU_STR_EQUAL(this->d->compactIndex->entries[index].shapeSummary.
		recordRole.getString(), "lod-overview"))
	    return BObolPreparedSourcePublication::refreshWholeSource(*this, nextSourceRevision);
    }

    owned_leaf_internal validInternal;
    if (rt_db_get_internal(&validInternal.local, dp, this->d->dbip, NULL) < 0 ||
	!internal_payload_magic_valid(&validInternal.local)) {
	if (validInternal.local.idb_ptr)
	    rt_db_free_internal(&validInternal.local);
	return -1;
    }
    validInternal.ownsLocal = true;

    const char *typeLabel = primitive_type_label(&validInternal.local);
    const int sourceDrawMode = source_record_draw_mode(this);
    const bool wantWire = sourceDrawMode == BOBOL_LOD_DRAW_WIRE;
    SoBRLVListShape *sharedWire = NULL;
    SoBRLMeshShape *sharedMesh = NULL;
    Obol::PartGeometryBuilder generated;
    bool geometryValid = false;
    bool directWire = false;
    bool directMesh = false;
    bool replacementViewDependentCsgGeometry = false;
    bool replacementLodBacked = false;
    bool replacementSourceMeshRequestValid = false;
    BObolSourceMeshRequest replacementSourceMeshRequest;
    SbBox3f localBounds;
    (void)local_bounds_from_internal(&validInternal.local, localBounds);
    if (wantWire) {
	if (validInternal.local.idb_type == ID_BOT)
	    geometryValid = cad_wire_part_geometry_from_bot(
		static_cast<const struct rt_bot_internal *>(
		    validInternal.local.idb_ptr), generated) != 0;
	else
	    geometryValid = cad_wire_part_geometry_from_lod_realization_internal(
		&validInternal.local, this, localBounds, generated,
		&replacementViewDependentCsgGeometry) != 0;
	if (!geometryValid)
	    geometryValid = cad_wire_part_geometry_from_plot_internal(
		&validInternal.local, this, generated) != 0;
	directWire = geometryValid;
	if (!geometryValid && validInternal.local.idb_type == ID_BOT)
	    sharedWire = vlist_from_bot_wireframe(
		static_cast<const struct rt_bot_internal *>(
		    validInternal.local.idb_ptr));
	else if (!geometryValid)
	    sharedWire = vlist_from_lod_realization_internal(
		&validInternal.local, this, localBounds);
	if (!geometryValid && !sharedWire)
	    sharedWire = vlist_from_plot_internal(&validInternal.local, this);
    } else {
	const struct rt_bot_internal *bot =
	    validInternal.local.idb_type == ID_BOT ?
	    static_cast<const struct rt_bot_internal *>(
		validInternal.local.idb_ptr) : NULL;
	if (bot && this->lodBotThreshold.getValue() > 0 &&
	    bot->num_faces >= this->lodBotThreshold.getValue() &&
	    cad_source_mesh_request_from_bot(replacementSourceMeshRequest,
		bot) &&
	    cad_wire_part_geometry_from_aabb(
		replacementSourceMeshRequest.bounds, generated)) {
	    geometryValid = true;
	    replacementLodBacked = true;
	    replacementSourceMeshRequestValid = true;
	} else {
	    geometryValid = cad_mesh_part_geometry_from_internal(
		&validInternal.local, this, generated) != 0;
	}
	if (geometryValid &&
	    sourceDrawMode == BOBOL_LOD_DRAW_HIDDEN_LINE)
	    (void)cad_mesh_append_hidden_line_edges(generated);
	directMesh = geometryValid;
	if (!geometryValid)
	    sharedMesh = mesh_from_internal(&validInternal.local, this);
	if (!geometryValid && !sharedMesh) {
	    sharedWire = vlist_from_lod_realization_internal(
		&validInternal.local, this, localBounds);
	    if (!sharedWire)
		sharedWire = vlist_from_plot_internal(&validInternal.local, this);
	}
    }
    if (!geometryValid && !sharedWire && !sharedMesh)
	return -1;

    SbModernUtils::SoNodeRef wireOwner(sharedWire), meshOwner(sharedMesh);
    const uint32_t revision = nextSourceRevision ? nextSourceRevision :
	bobol_identity_successor_or_terminate(
	    this->sourceRevision.getValue());
    if (sharedWire)
	assign_shared_geometry_identity(sharedWire, objectName, typeLabel,
	    revision, "line");
    if (sharedMesh)
	assign_shared_geometry_identity(sharedMesh, objectName, typeLabel,
	    revision, "surface");

    for (size_t index : matching) {
	const BObolCompactInstanceEntry &entry =
	    this->d->compactIndex->entries[index];
	if (((sharedWire || directWire) && !entry.wireGeometry &&
	     !entry.pointGeometry) ||
	    ((sharedMesh || directMesh) && !entry.meshGeometry &&
	     !entry.sourceMeshRequestValid)) {
	    return -1;
	}
    }
    if (!geometryValid && sharedWire) {
	SbModernUtils::SoNodeRef shapeOwner(new SoBRLVListShape);
	auto *geometryShape = static_cast<SoBRLVListShape *>(shapeOwner.get());
	geometryShape->setSharedGeometry(sharedWire);
	geometryValid = cad_vlist_part_geometry(geometryShape, generated) != 0;
    } else if (!geometryValid && sharedMesh) {
	SbModernUtils::SoNodeRef shapeOwner(new SoBRLMeshShape);
	auto *geometryShape = static_cast<SoBRLMeshShape *>(shapeOwner.get());
	geometryShape->setSharedGeometry(sharedMesh);
	geometryShape->hiddenLine =
	    sourceDrawMode == BOBOL_LOD_DRAW_HIDDEN_LINE ? TRUE : FALSE;
	geometryShape->drawMode = sourceDrawMode;
	geometryValid = cad_mesh_part_geometry(geometryShape, generated) != 0;
    }
    if (!geometryValid) {
	return -1;
    }

    std::string partKey;
    const char *partKind = compact_geometry_kind(generated);
    if (!cad_part_key_for_geometry(partKind,
	generated, partKey)) {
	return -1;
    }
    BObolCompactInstanceIndex &registry = *this->d->compactIndex;
    std::shared_ptr<const Obol::PartGeometry> geometry;
    const auto existingPart = registry.partIdByKey.find(partKey);
    if (existingPart != registry.partIdByKey.end()) {
	for (const auto &part : registry.parts)
	    if (part.part == existingPart->second) {
		geometry = part.geometry;
		break;
	    }
    }
    if (!geometry)
	geometry = bobol_cad_build_geometry(std::move(generated), "compact occurrence geometry");
    if (!geometry)
	return -1;
    CompactPartPublication preparedPart(registry, geometry);
    if (!preparedPart.valid())
	return -1;
    const Obol::PartId partId = preparedPart.part();
    CompactPublicationSlot newReference(registry.partReferenceCounts, partId);

    std::vector<BObolCompactInstanceEntry> replacements;
    replacements.reserve(matching.size());
    std::unordered_map<Obol::PartId, size_t, std::hash<Obol::PartId>> replacedPartCounts;
    bool rebuildBounds = registry.sourceBoundsDirty;
    for (size_t index : matching) {
	if (index >= registry.entries.size() || index >= registry.instances.size())
	    throw std::logic_error("compact edit has no matching instance record");
	const BObolCompactInstanceEntry &previous = registry.entries[index];
	++replacedPartCounts[previous.part];
	rebuildBounds = rebuildBounds ||
	    compact_bounds_removal_requires_rebuild(registry.sourceBounds, previous.sourceBounds);
	BObolCompactInstanceEntry entry = previous;
	/* The replacement is native object-local geometry.  Preserve the
	 * explicitly retained tree placement while discarding the old proxy/PCA
	 * geometry transform.  Inferring this with an inverse is invalid for
	 * degenerate boxes and needlessly couples replacement to payload shape. */
	entry.geometryTransform = SbMatrix::identity();
	entry.localTransform = entry.placementTransform;
	entry.localToSource = cad_instance_matrix(this, entry.localTransform);
	entry.part = partId;
	entry.geometry = geometry;
	entry.wireGeometry = geometry->wire ? TRUE : FALSE;
	entry.pointGeometry = geometry->points ? TRUE : FALSE;
	entry.meshGeometry = geometry->shaded ? TRUE : FALSE;
	entry.viewDependentCsgGeometry =
	    replacementViewDependentCsgGeometry ? TRUE : FALSE;
	entry.lodBacked = replacementLodBacked ? TRUE : FALSE;
	entry.shapeSummary.geometryKind =
	    replacementLodBacked ? "aabb" :
	    ((sharedWire || directWire) ? "line" : "surface");
	entry.sourceMeshRequestValid = replacementSourceMeshRequestValid ?
	    TRUE : FALSE;
	if (entry.sourceMeshRequestValid)
	    entry.sourceMeshRequest = replacementSourceMeshRequest;
	else
	    entry.sourceMeshRequest.clear();
	entry.geometryRevision = compact_next_revision(entry.geometryRevision);
	entry.semantic.sourceId = revision;
	compact_note_semantic_change(entry);
	compact_sync_shape_summary(entry);
	entry.shapeSummary.ownerSourceRevision = revision;
	entry.shapeSummary.cacheIdentity = record_identity_with_revision(
	    entry.shapeSummary.sourceIdentity.getString(), revision);
	if (entry.sourceMeshRequestValid) {
	    compact_source_mesh_request_sync(entry.sourceMeshRequest,
		entry.shapeSummary);
	    compact_summary_lod_from_source_mesh_request(entry.shapeSummary,
		entry.sourceMeshRequest);
	}
	entry.sourceBounds = database_source_transform_bounds(
	    compact_part_geometry_bounds(entry.geometry), entry.localTransform);
	replacements.push_back(std::move(entry));
    }

    std::unordered_set<Obol::PartId, std::hash<Obol::PartId>> releasedParts;
    for (const auto &replaced : replacedPartCounts) {
	const auto count = registry.partReferenceCounts.find(replaced.first);
	if (count == registry.partReferenceCounts.end() || count->second < replaced.second)
	    throw std::logic_error("compact edit has inconsistent part references");
	if (count->second == replaced.second && replaced.first != partId)
	    releasedParts.insert(replaced.first);
    }
    SbBox3f bounds = rebuildBounds ? SbBox3f() : registry.sourceBounds;
    if (rebuildBounds) {
	size_t replacement = 0;
	for (size_t i = 0; i < registry.entries.size(); ++i) {
	    const auto &entry = replacement < matching.size() && matching[replacement] == i ?
		replacements[replacement++] : registry.entries[i];
	    if (!entry.sourceBounds.isEmpty()) bounds.extendBy(entry.sourceBounds);
	}
    } else {
	for (const auto &entry : replacements)
	    if (!entry.sourceBounds.isEmpty()) bounds.extendBy(entry.sourceBounds);
    }
    PreparedSourceRealization publication(*this, revision, bounds, TRUE, false,
	this->realizationRoleFlags.getValue());
    std::vector<std::unique_ptr<PreparedOwnedMetadata>> shapes;
    std::unordered_set<SoNode *> visited;
    for (int i = 0; i < this->getNumChildren(); ++i)
	prepare_owned_shape_edit(this->getChild(i), *this, revision, shapes, visited);

    /* Commit only after entry, metadata and table preparation is complete.
     * Compiled presentation remains retained for its existing incremental
     * refresh; its active flag and all source facts change before callbacks. */
    preparedPart.commit();
    for (size_t i = 0; i < matching.size(); ++i)
	compact_commit_entry_geometry(registry, matching[i], std::move(replacements[i]));
    newReference.commit();
    for (const auto &released : releasedParts)
	registry.partReferenceCounts.erase(released);
    registry.parts.erase(
	std::remove_if(registry.parts.begin(),
	    registry.parts.end(),
	    [&](const BObolCompactPartReference &part) {
		return releasedParts.find(part.part) != releasedParts.end();
	    }), registry.parts.end());
    for (auto it = registry.partIdByKey.begin();
	 it != registry.partIdByKey.end();) {
	if (releasedParts.find(it->second) != releasedParts.end())
	    it = registry.partIdByKey.erase(it);
	else
	    ++it;
    }
    for (auto it = registry.partIdByGeometry.begin();
	 it != registry.partIdByGeometry.end();) {
	if (releasedParts.find(it->second.part) != releasedParts.end())
	    it = registry.partIdByGeometry.erase(it);
	else
	    ++it;
    }

    /* Encoded size and asset reuse were certified before this database edit. */
    this->d->compactSourceProfile = BObolCompactSourceProfile();
    registry.sourceBounds = bounds;
    registry.sourceBoundsDirty = false;
    this->d->displayMeshLodContractRevisionValid = registry.sourceMeshRequestCount > 0;
    this->d->displayMeshLodContractSourceRevision = revision;
    this->d->displayMeshLodContractInputsRevision = this->inputsRevision.getValue();
    publication.commit();
    for (auto &shape : shapes) shape->commit();
    this->markCompiledAssemblyDirty();
    this->markCadBatchDirty();
    this->markDisplayMeshLodDirty();
    publication.restore();
    for (auto &shape : shapes) shape->restore();
    std::exception_ptr failure;
    publication.notify(failure);
    for (auto &shape : shapes) shape->notify(failure);
    if (failure) std::rethrow_exception(failure);
    return static_cast<int>(matching.size());
}

/*
 * Local Variables:
 * tab-width: 8
 * mode: C++
 * indent-tabs-mode: t
 * c-file-style: "stroustrup"
 * End:
 * ex: shiftwidth=4 tabstop=8
 */
