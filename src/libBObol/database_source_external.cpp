/*   D A T A B A S E _ S O U R C E _ E X T E R N A L . C P P
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 */

#include "common.h"
#include "rt/draw.h"
#include "database_source_publication_private.h"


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
bobol_database_source_realize_evaluated_wire(
    SoBRLDatabaseSource *source,
    BObolSourceRealizationEffects *effects)
{
    return BObolPreparedSourcePublication::realize(source,
	[&](SoBRLDatabaseSource *detached) {
	    return bobol_database_source_construct_evaluated_wire(detached);
	}, effects) > 0 ? TRUE : FALSE;
}

SbBool
bobol_database_source_realize_evaluated_points(
    SoBRLDatabaseSource *source,
    BObolSourceRealizationEffects *effects)
{
    return BObolPreparedSourcePublication::realize(source,
	[&](SoBRLDatabaseSource *detached) {
	    return bobol_database_source_construct_evaluated_points(detached);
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
    if (mesh) {
	if (source_uses_evaluated_points_realization(source))
	    return bobol_database_source_construct_evaluated_points(source);
	BObolDatabaseSourceRealizationCache cache;
	return bobol_database_source_construct_mesh_compact_with_cache(source, &cache, stream) > 0;
    }
    if (source_uses_evaluated_wire_realization(source))
	return bobol_database_source_construct_evaluated_wire(source);
    BObolDatabaseSourceRealizationCache cache;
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

    if (intern->idb_type != ID_ANNOT) {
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
	int ret = rt_obj_wireframe_line_set(&realization,
	    intern, useTtol, useTol);
	if (!ret && realization.has_line_set)
	    return publish_primitive_realization_line_set(this, storage.release(),
		    "line-set", effects);
	/* Preserve commands that cannot be represented by a plain line set. */
	if (ret != -4)
	    return -1;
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

    /* Scan entries directly without building O(N) secondary hash tables so
     * editing a single leaf in a large assembly performs O(1) allocations. */
    std::vector<size_t> matching;
    const size_t objectNameLen = strlen(objectName);
    const auto &entries = this->d->compactIndex->entries;
    for (size_t i = 0; i < entries.size(); ++i) {
	const BObolCompactInstanceEntry &entry = entries[i];
	const char *srcName = entry.semantic.sourceName.getString();
	if (srcName && BU_STR_EQUAL(srcName, objectName)) {
	    matching.push_back(i);
	    continue;
	}
	const char *p = database_source_skip_leading_slash(
	    entry.semantic.path.getString());
	if (!p || !p[0])
	    continue;
	const char *slash = strrchr(p, '/');
	const char *leaf = (slash && slash[1]) ? slash + 1 : p;
	const char *at = strchr(leaf, '@');
	const size_t leafLen = at ? static_cast<size_t>(at - leaf) :
	    strlen(leaf);
	if (leafLen == objectNameLen &&
	    bu_strncmp(leaf, objectName, objectNameLen) == 0)
	    matching.push_back(i);
    }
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

    const int sourceDrawMode = source_record_draw_mode(this);
    const bool wantWire = sourceDrawMode == BOBOL_LOD_DRAW_WIRE;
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
    } else if (validInternal.local.idb_type == ID_PNTS) {
	geometryValid = cad_points_part_geometry_from_pnts(
	    static_cast<const struct rt_pnts_internal *>(
		validInternal.local.idb_ptr), generated) != 0;
	directWire = geometryValid;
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
	if (!geometryValid) {
	    geometryValid = cad_wire_part_geometry_from_lod_realization_internal(
		&validInternal.local, this, localBounds, generated,
		&replacementViewDependentCsgGeometry) != 0;
	    if (!geometryValid)
		geometryValid = cad_wire_part_geometry_from_plot_internal(
		    &validInternal.local, this, generated) != 0;
	    directWire = geometryValid;
	}
    }
    if (!geometryValid)
	return -1;

    const uint32_t revision = nextSourceRevision ? nextSourceRevision :
	bobol_identity_successor_or_terminate(
	    this->sourceRevision.getValue());

    for (size_t index : matching) {
	const BObolCompactInstanceEntry &entry =
	    this->d->compactIndex->entries[index];
	if ((directWire && !entry.wireGeometry && !entry.pointGeometry) ||
	    (directMesh && !entry.meshGeometry &&
	     !entry.sourceMeshRequestValid)) {
	    return -1;
	}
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
	    (directWire ? "line" : "surface");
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
