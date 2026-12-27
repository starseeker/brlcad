/* D A T A B A S E _ S O U R C E _ P U B L I C A T I O N _ P R I V A T E . H
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 */

#ifndef BOBOL_DATABASE_SOURCE_PUBLICATION_PRIVATE_H
#define BOBOL_DATABASE_SOURCE_PUBLICATION_PRIVATE_H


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


inline const char *
external_string_or_default(const char *value, const char *fallback)
{
    return value && value[0] ? value : fallback;
}

inline const char *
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
inline void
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

inline int
external_vlist_command_valid(int32_t command)
{
    return command == SoBRLVListShape::MOVE ||
	   command == SoBRLVListShape::DRAW ||
	   command == SoBRLVListShape::POINT;
}

inline SbBool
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
inline void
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
inline void
prepare_realized_shape_owner(Shape &shape, const SoBRLDatabaseSource &source)
{
    prepare_realized_shape_owner(shape, source, source.sourceRevision.getValue());
}

inline void
clear_external_shape_geometry(SoBRLVListShape &shape)
{
    shape.setLineSet(NULL, NULL, 0);
    shape.setPrecisePoints(NULL, 0);
}

inline void
clear_external_shape_geometry(SoBRLMeshShape &shape)
{
    shape.setIndexedTriangles(NULL, 0, NULL, 0);
}

inline std::vector<SoField *>
external_geometry_fields(SoBRLVListShape &shape)
{
    return {&shape.point, &shape.command, &shape.annotationPoint,
	&shape.annotationSegmentTextValid, &shape.annotationSegmentKind,
	&shape.annotationSegmentStart, &shape.annotationSegmentEnd,
	&shape.annotationTextRefPoint, &shape.annotationText,
	&shape.pointColorValid, &shape.pointColor, &shape.pointScaleValid,
	&shape.pointScale, &shape.pointNormalValid, &shape.pointNormal};
}

inline std::vector<SoField *>
external_geometry_fields(SoBRLMeshShape &shape)
{
    return {&shape.point, &shape.coordIndex, &shape.normal};
}

#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

inline SbString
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
inline void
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

inline void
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



enum class OwnedShapeState { Realized, Configured, DisplayName, MaterialPolicy, Placement, Owner };

/* Keep the public patch's field mapping in one place for filtering source
 * no-ops and applying the changed properties to detached source/shape fields. */
template <typename Node, typename Patch, typename Visit>
inline void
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
inline bool publication_value_different(const T &a, const T &b) { return a != b; }
inline bool publication_value_different(float a, float b) { return database_source_float_different(a, b); }
inline bool publication_value_different(const SbColor &a, const SbColor &b) { return !database_source_color_equal(a, b); }

inline bool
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
inline void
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
inline void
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
inline void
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
inline void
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

inline void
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

#endif /* BOBOL_DATABASE_SOURCE_PUBLICATION_PRIVATE_H */

// Local Variables:
// tab-width: 8
// mode: C++
// c-basic-offset: 4
// indent-tabs-mode: t
// c-file-style: "stroustrup"
// End:
// ex: shiftwidth=4 tabstop=8
