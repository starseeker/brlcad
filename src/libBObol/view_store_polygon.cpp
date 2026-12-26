/*          V I E W _ S T O R E _ P O L Y G O N . C P P           
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 */

#include "common.h"
#include "view_store_private.h"

struct BObolPolygonStoreRecord {
    uint64_t id;
    uint64_t revision;
    SbString name;
    BObolFeatureScope scope;
    BObolPolygonType type;
    SbBool selected;
    SbBool visible;
    BObolPolygonVisual visual;
    long currentContour;
    long currentPoint;
    SbVec3f originPoint;
    plane_t viewPlane;
    SbString sketchName;
    void *userData;
    struct bg_polygon polygon;
    SoNode *node;

    BObolPolygonStoreRecord(void) :
	id(0),
	revision(0),
	name(""),
	scope(BObolFeatureScope::Shared),
	type(BObolPolygonType::General),
	selected(FALSE),
	visible(TRUE),
	visual(),
	currentContour(-1),
	currentPoint(-1),
	originPoint(0.0f, 0.0f, 0.0f),
	sketchName(""),
	userData(NULL),
	polygon(),
	node(NULL)
    {
	HSET(viewPlane, 0.0, 0.0, 1.0, 0.0);
    }
};

static SoNode *
store_polygon_node(const BObolPolygonStoreRecord &rec);

struct BObolPolygonStore::Impl {
    BObolViewController *controller;
    uint64_t referenceGeneration;
    uint64_t presentationRevision;
    uint64_t nextId;
    std::map<uint64_t, BObolPolygonStoreRecord *> records;
    std::map<std::string, uint64_t> names;
    BObolPolygonHandle snapExclude;

    Impl(void) : controller(NULL),
	referenceGeneration(store_reference_generation_next()),
	presentationRevision(0), nextId(1),
	records(), names(), snapExclude()
    {
    }

    ~Impl(void)
    {
	clear();
    }

    void clear(void)
    {
	for (std::map<uint64_t, BObolPolygonStoreRecord *>::iterator it =
		 records.begin(); it != records.end(); ++it) {
	    if (it->second) {
		store_release_node(controller, it->second->node);
		bg_polygon_clear(&it->second->polygon);
		delete it->second;
	    }
	}
	records.clear();
	names.clear();
	snapExclude = BObolPolygonHandle();
    }

    BObolPolygonStoreRecord *record(BObolPolygonHandle handle) const
    {
	std::map<uint64_t, BObolPolygonStoreRecord *>::const_iterator it =
	    records.find(handle.id);
	if (it == records.end() || !it->second)
	    return NULL;
	return it->second;
    }

    BObolPolygonStoreRecord *recordByName(const SbString &name, unsigned int scopeMask) const
    {
	const std::string cleanName = store_string(name);
	if (cleanName.empty())
	    return NULL;

	for (std::map<uint64_t, BObolPolygonStoreRecord *>::const_iterator it =
		 records.begin(); it != records.end(); ++it) {
	    BObolPolygonStoreRecord *rec = it->second;
	    if (!rec)
		continue;
	    if (store_string(rec->name) != cleanName)
		continue;
	    if (!(store_scope_bit(rec->scope) & scopeMask))
		continue;
	    return rec;
	}
	return NULL;
    }

    BObolPolygonHandle handle(const BObolPolygonStoreRecord *rec) const
    {
	return rec ? BObolPolygonHandle(rec->id, rec->revision) :
	       BObolPolygonHandle();
    }

    void setNode(BObolPolygonStoreRecord *rec, SoNode *node)
    {
	if (!rec)
	    return;
	if (rec->node == node)
	    return;
	store_set_node(controller, rec->node, node);
	requestPresentation("view-polygon-store");
    }

    void requestPresentation(const char *reason)
    {
	store_revision_advance(presentationRevision);
	if (controller)
	    controller->requestPresentationRender(reason);
    }

    void realize(BObolPolygonStoreRecord *rec)
    {
	if (!rec)
	    return;
	SoNode *node = store_polygon_node(*rec);
	setNode(rec, node);
    }
};

static void
store_polygon_init_one_point(struct bg_polygon *poly, const SbVec3f &point)
{
    if (!poly)
	return;
    bg_polygon_clear(poly);
    poly->num_contours = 1;
    poly->hole = (int *)bu_calloc(1, sizeof(int), "BObol polygon hole");
    poly->contour = (struct bg_poly_contour *)bu_calloc(1,
		    sizeof(struct bg_poly_contour), "BObol polygon contour");
    poly->contour[0].num_points = 1;
    poly->contour[0].open = 1;
    poly->contour[0].point = (point_t *)bu_calloc(1, sizeof(point_t),
			     "BObol polygon point");
    store_point(poly->contour[0].point[0], point);
}

static size_t
store_polygon_point_count(const struct bg_polygon &poly)
{
    size_t count = 0;
    for (size_t i = 0; i < poly.num_contours; i++)
	count += poly.contour[i].num_points;
    return count;
}

static int
store_polygon_type_to_rt(BObolPolygonType type)
{
    switch (type) {
	case BObolPolygonType::Circle:
	    return RT_SKETCH_POLYGON_CIRCLE;
	case BObolPolygonType::Ellipse:
	    return RT_SKETCH_POLYGON_ELLIPSE;
	case BObolPolygonType::Rectangle:
	    return RT_SKETCH_POLYGON_RECTANGLE;
	case BObolPolygonType::Square:
	    return RT_SKETCH_POLYGON_SQUARE;
	default:
	    return RT_SKETCH_POLYGON_GENERAL;
    }
}

static BObolPolygonType
store_polygon_type_from_rt(int type)
{
    switch (type) {
	case RT_SKETCH_POLYGON_CIRCLE:
	    return BObolPolygonType::Circle;
	case RT_SKETCH_POLYGON_ELLIPSE:
	    return BObolPolygonType::Ellipse;
	case RT_SKETCH_POLYGON_RECTANGLE:
	    return BObolPolygonType::Rectangle;
	case RT_SKETCH_POLYGON_SQUARE:
	    return BObolPolygonType::Square;
	default:
	    return BObolPolygonType::General;
    }
}

static unsigned int
store_polygon_valid_fill_flags(unsigned int flags)
{
    return flags & (BOBOL_POLYGON_FILL_HATCH | BOBOL_POLYGON_FILL_MESH);
}

static unsigned int
store_polygon_fill_flags(const BObolPolygonVisual &visual)
{
    const unsigned int flags =
	store_polygon_valid_fill_flags(visual.fillFlags);
    if (flags)
	return flags;
    return visual.fill ? BOBOL_POLYGON_FILL_HATCH :
	   BOBOL_POLYGON_FILL_NONE;
}

static void
store_polygon_set_fill_flags(BObolPolygonVisual &visual, unsigned int flags)
{
    visual.fillFlags = store_polygon_valid_fill_flags(flags);
    visual.fill = (visual.fillFlags & BOBOL_POLYGON_FILL_HATCH) ?
		  TRUE : FALSE;
}

static SbVec3f
store_polygon_origin(const struct bg_polygon &poly, const point_t fallback)
{
    if (poly.num_contours > 0 && poly.contour && poly.contour[0].num_points > 0 &&
	poly.contour[0].point)
	return store_vec3(poly.contour[0].point[0]);
    return store_vec3(fallback);
}

static void
store_polygon_zplane(plane_t dst, const BObolPolygonStoreRecord *rec)
{
    if (!rec) {
	HSET(dst, 0.0, 0.0, 1.0, 0.0);
	return;
    }

    HMOVE(dst, rec->viewPlane);
    dst[3] += rec->visual.viewZ;
}

static void
store_polygon_plane_uv(fastf_t *u, fastf_t *v, const fastf_t *plane,
		       const SbVec3f &point)
{
    if (u)
	*u = 0.0;
    if (v)
	*v = 0.0;
    if (!u || !v || !plane)
	return;

    plane_t local_plane;
    point_t model_point;
    HMOVE(local_plane, plane);
    store_point(model_point, point);
    (void)bg_plane_closest_pt(u, v, &local_plane, &model_point);
}

static SbVec3f
store_polygon_plane_point(const fastf_t *plane, fastf_t u, fastf_t v)
{
    if (!plane)
	return SbVec3f(0.0f, 0.0f, 0.0f);

    plane_t local_plane;
    point_t model_point = VINIT_ZERO;
    HMOVE(local_plane, plane);
    (void)bg_plane_pt_at(&model_point, &local_plane, u, v);
    return store_vec3(model_point);
}

static SbVec3f
store_polygon_project_to_plane(const fastf_t *plane, const SbVec3f &point)
{
    fastf_t u = 0.0;
    fastf_t v = 0.0;
    store_polygon_plane_uv(&u, &v, plane, point);
    return store_polygon_plane_point(plane, u, v);
}

static SbVec3f
store_polygon_project_to_zplane(const BObolPolygonStoreRecord *rec,
				const SbVec3f &point)
{
    plane_t zplane;
    store_polygon_zplane(zplane, rec);
    return store_polygon_project_to_plane(zplane, point);
}

static void
store_polygon_canonical_hatch_slope(vect2d_t out, const SbVec2f &slope)
{
    V2SET(out, static_cast<fastf_t>(slope[0]),
	  static_cast<fastf_t>(slope[1]));
    if (MAG2SQ(out) < SMALL_FASTF)
	V2SET(out, 1.0, 0.0);
    V2UNITIZE(out);

    /* Hatch slopes are unoriented line families: d and -d are equivalent.
     * Canonicalize to one half-plane so small view/input changes do not flip
     * the generated perpendicular stepping direction. */
    if (out[X] < 0.0 || (NEAR_ZERO(out[X], SMALL_FASTF) && out[Y] < 0.0)) {
	out[X] = -out[X];
	out[Y] = -out[Y];
    }
}

static struct bg_polygon *
store_polygon_hatch_segments(
    const struct bg_polygon *poly,
    const plane_t *vp,
    const SbVec2f &slope,
    float spacing)
{
    vect2d_t line_slope;
    store_polygon_canonical_hatch_slope(line_slope, slope);
    struct bg_polygon *poly_fill = NULL;
    BU_GET(poly_fill, struct bg_polygon);
    bg_polygon_init(poly_fill);
    if (bg_polygon_hatch(poly_fill, poly, *vp, line_slope,
	    static_cast<fastf_t>(spacing)) || !poly_fill->num_contours) {
	bg_polygon_clear(poly_fill);
	BU_PUT(poly_fill, struct bg_polygon);
	return NULL;
    }
    return poly_fill;
}

static SoNode *
store_polygon_mesh_fill_node(const BObolPolygonStoreRecord &rec)
{
    if (!(store_polygon_fill_flags(rec.visual) & BOBOL_POLYGON_FILL_MESH) ||
	rec.polygon.num_contours == 0 ||
	!rec.polygon.contour || rec.polygon.contour[0].num_points < 3 ||
	rec.polygon.contour[0].open)
	return NULL;

    for (size_t i = 0; i < rec.polygon.num_contours; i++) {
	if (rec.polygon.contour[i].open)
	    return NULL;
    }

    std::vector<SbVec3f> points;
    std::vector<int32_t> indices;

    if (rec.polygon.num_contours == 1) {
	const struct bg_poly_contour &contour = rec.polygon.contour[0];
	points.reserve(contour.num_points);
	for (size_t i = 0; i < contour.num_points; i++)
	    points.push_back(store_vec3(contour.point[i]));

	point_t center;
	vect_t normal;
	plane_t plane;
	if (bg_fit_plane(&center, &normal, contour.num_points, contour.point) ||
	    bg_plane_pt_nrml(&plane, center, normal))
	    return NULL;

	point2d_t *projected = (point2d_t *)bu_calloc(contour.num_points,
			       sizeof(point2d_t), "BObol projected polygon fill points");
	for (size_t i = 0; i < contour.num_points; i++)
	    bg_plane_closest_pt(&projected[i][0], &projected[i][1],
				&plane, &contour.point[i]);

	int *faces = NULL;
	int numFaces = 0;
	int ret = bg_poly_triangulate(&faces, &numFaces, NULL, NULL, NULL, 0,
				      projected, contour.num_points, TRI_EAR_CLIPPING);
	bu_free(projected, "BObol projected polygon fill points");
	if (ret || numFaces <= 0 || !faces) {
	    if (faces)
		bu_free(faces, "BObol polygon fill faces");
	    return NULL;
	}

	indices.reserve(static_cast<size_t>(numFaces) * 3);
	for (int i = 0; i < numFaces * 3; i++)
	    indices.push_back(static_cast<int32_t>(faces[i]));
	bu_free(faces, "BObol polygon fill faces");
    } else {
	struct bg_polygon poly = BG_POLYGON_INIT_ZERO;
	(void)bg_polygon_copy(&poly, &rec.polygon);

	int *faces = NULL;
	int numFaces = 0;
	point_t *outPts = NULL;
	int numOutPts = 0;
	int ret = bg_polygon_triangulate(&faces, &numFaces, &outPts, &numOutPts,
					 &poly, TRI_EAR_CLIPPING);
	bg_polygon_clear(&poly);

	if (ret || numFaces <= 0 || numOutPts <= 0 || !faces || !outPts) {
	    if (faces)
		bu_free(faces, "BObol polygon fill faces");
	    if (outPts)
		bu_free(outPts, "BObol polygon fill points");
	    return NULL;
	}

	points.reserve(static_cast<size_t>(numOutPts));
	for (int i = 0; i < numOutPts; i++)
	    points.push_back(store_vec3(outPts[i]));

	indices.reserve(static_cast<size_t>(numFaces) * 3);
	for (int i = 0; i < numFaces * 3; i++)
	    indices.push_back(static_cast<int32_t>(faces[i]));

	bu_free(faces, "BObol polygon fill faces");
	bu_free(outPts, "BObol polygon fill points");
    }

    if (points.empty() || indices.empty())
	return NULL;

    SoBRLMeshShape *shape = new SoBRLMeshShape;
    shape->sourcePath = rec.name;
    shape->sourceName = rec.name;
    shape->sourceType = "view-polygon-mesh-fill";
    shape->displayName = rec.name;
    shape->geometryName = rec.name;
    shape->sourceIdentity = rec.name;
    shape->cacheIdentity = rec.name;
    shape->databaseIntent = FALSE;
    shape->overlayIntent = TRUE;
    shape->hudIntent = FALSE;
    shape->localSource = rec.scope == BObolFeatureScope::Local ? TRUE : FALSE;
    shape->sharedSource = rec.scope == BObolFeatureScope::Shared ? TRUE : FALSE;
    shape->nonDatabaseSource = TRUE;
    shape->drawMode = BOBOL_LOD_DRAW_SHADED;
    shape->recordRole = "view-polygon";
    shape->geometryKind = "surface";
    shape->sourceId = static_cast<uint32_t>(rec.revision);
    shape->transparency = 0.55f;
    store_apply_mesh_color(shape, rec.visual.fillColor);

    if (!points.empty() && !indices.empty())
	shape->setIndexedTriangles(&points[0], static_cast<int>(points.size()),
				   &indices[0], static_cast<int>(indices.size()));
    return shape;
}

static SoNode *
store_polygon_hatch_fill_node(const BObolPolygonStoreRecord &rec)
{
    if (!(store_polygon_fill_flags(rec.visual) & BOBOL_POLYGON_FILL_HATCH) ||
	rec.polygon.num_contours == 0 ||
	!rec.polygon.contour || rec.polygon.contour[0].num_points < 3 ||
	rec.polygon.contour[0].open)
	return NULL;

    plane_t zplane;
    store_polygon_zplane(zplane, &rec);
    struct bg_polygon *hatch = store_polygon_hatch_segments(&rec.polygon,
			       &zplane, rec.visual.fillSlope, rec.visual.fillSpacing);
    if (!hatch)
	return NULL;

    std::vector<SbVec3f> points;
    std::vector<int32_t> commands;
    for (size_t i = 0; i < hatch->num_contours; i++) {
	const struct bg_poly_contour &contour = hatch->contour[i];
	if (!contour.num_points || !contour.point)
	    continue;
	for (size_t j = 0; j < contour.num_points; j++) {
	    points.push_back(store_vec3(contour.point[j]));
	    commands.push_back(j == 0 ?
			       static_cast<int32_t>(BObolLineCommand::Move) :
			       static_cast<int32_t>(BObolLineCommand::Draw));
	}
    }

    bg_polygon_clear(hatch);
    BU_PUT(hatch, struct bg_polygon);

    if (points.empty())
	return NULL;

    BObolFeatureStoreRecord feature;
    const std::string hatchName = store_string(rec.name) + ":hatch";
    feature.name = hatchName.c_str();
    feature.scope = rec.scope;
    feature.kind = BObolFeatureKind::PolygonOverlay;
    feature.points = points;
    feature.commands = commands;
    feature.style.hasVisible = TRUE;
    feature.style.visible = TRUE;
    feature.style.hasColor = TRUE;
    feature.style.color = rec.visual.fillColor;
    feature.style.hasLineWidth = TRUE;
    feature.style.lineWidth = 1;
    SoBRLVListShape *shape = store_vlist_node(feature);
    shape->sourcePath = rec.name;
    shape->sourceType = "view-polygon-hatch-fill";
    shape->displayName = rec.name;
    shape->geometryName = rec.name;
    shape->sourceIdentity = rec.name;
    shape->cacheIdentity = rec.name;
    shape->recordRole = "view-polygon";
    shape->geometryKind = "line";
    shape->sourceId = static_cast<uint32_t>(rec.revision);
    return shape;
}

static SoNode *
store_polygon_node(const BObolPolygonStoreRecord &rec)
{
    if (!rec.visible)
	return new SoSeparator;

    std::vector<SbVec3f> points;
    std::vector<double> precisePoints;
    std::vector<int32_t> commands;
    for (size_t i = 0; i < rec.polygon.num_contours; i++) {
	const struct bg_poly_contour &contour = rec.polygon.contour[i];
	if (!contour.num_points || !contour.point)
	    continue;
	if (contour.num_points == 1) {
	    points.push_back(store_vec3(contour.point[0]));
	    precisePoints.push_back(contour.point[0][X]);
	    precisePoints.push_back(contour.point[0][Y]);
	    precisePoints.push_back(contour.point[0][Z]);
	    commands.push_back(static_cast<int32_t>(BObolLineCommand::Move));
	    continue;
	}

	/* Realize polygon outlines as independent edge pairs.  A repeated first
	 * vertex at the end of a chained line strip is not reliably preserved by
	 * all hosted rendering paths, and losing it drops the closure edge after
	 * interactive updates.  Explicit pairs are also a better match for
	 * per-edge picking and styling. */
	const bool closed = !contour.open ||
	    rec.type != BObolPolygonType::General;
	const size_t edgeCount = closed ? contour.num_points :
	    contour.num_points - 1;
	for (size_t j = 0; j < edgeCount; j++) {
	    const size_t next = (j + 1) % contour.num_points;
	    for (int endpoint = 0; endpoint < 2; endpoint++) {
		const size_t pointIndex = endpoint ? next : j;
		points.push_back(store_vec3(contour.point[pointIndex]));
		precisePoints.push_back(contour.point[pointIndex][X]);
		precisePoints.push_back(contour.point[pointIndex][Y]);
		precisePoints.push_back(contour.point[pointIndex][Z]);
		commands.push_back(endpoint ?
		    static_cast<int32_t>(BObolLineCommand::Draw) :
		    static_cast<int32_t>(BObolLineCommand::Move));
	    }
	}
    }

    BObolFeatureStoreRecord feature;
    feature.name = rec.name;
    feature.scope = rec.scope;
    feature.kind = BObolFeatureKind::PolygonOverlay;
    feature.points = points;
    feature.commands = commands;
    feature.style.hasVisible = TRUE;
    feature.style.visible = TRUE;
    feature.style.hasColor = TRUE;
    feature.style.color = rec.visual.edgeColor;
    feature.style.hasLineWidth = TRUE;
    feature.style.lineWidth = 1;
    SoBRLVListShape *shape = store_vlist_node(feature);
    shape->setPrecisePoints(precisePoints.empty() ? NULL :
			    precisePoints.data(), static_cast<int>(points.size()));
    shape->sourceType = "view-polygon-edge";
    shape->geometryKind = "line";
    shape->selected = rec.selected;

    SoBRLVListShape *handles = NULL;
    if (rec.type == BObolPolygonType::General &&
	(rec.selected || (rec.currentContour >= 0 && rec.currentPoint >= 0))) {
	std::vector<SbVec3f> handlePoints;
	std::vector<double> preciseHandlePoints;
	std::vector<int32_t> handleCommands;
	std::vector<int> colorValid;
	std::vector<SbColor> colors;
	std::vector<int> scaleValid;
	std::vector<float> scales;
	std::vector<int> normalValid;
	std::vector<SbVec3f> normals;
	for (size_t i = 0; i < rec.polygon.num_contours; i++) {
	    const struct bg_poly_contour &contour = rec.polygon.contour[i];
	    for (size_t j = 0; j < contour.num_points; j++) {
		const bool active = rec.currentContour == static_cast<long>(i) &&
		    rec.currentPoint == static_cast<long>(j);
		handlePoints.push_back(store_vec3(contour.point[j]));
		preciseHandlePoints.push_back(contour.point[j][X]);
		preciseHandlePoints.push_back(contour.point[j][Y]);
		preciseHandlePoints.push_back(contour.point[j][Z]);
		handleCommands.push_back(SoBRLVListShape::POINT);
		colorValid.push_back(1);
		colors.push_back(active ? SbColor(1.0f, 1.0f, 0.0f) :
		    SbColor(1.0f, 1.0f, 1.0f));
		scaleValid.push_back(1);
		scales.push_back(active ? 8.0f : 4.0f);
		normalValid.push_back(0);
		normals.push_back(SbVec3f(0.0f, 0.0f, 1.0f));
	    }
	}
	if (!handlePoints.empty()) {
	    handles = new SoBRLVListShape;
	    handles->setLineSet(handlePoints.data(), handleCommands.data(),
		static_cast<int>(handlePoints.size()));
	    handles->setPrecisePoints(preciseHandlePoints.data(),
		static_cast<int>(handlePoints.size()));
	    handles->setPointAttributes(colorValid.data(), colors.data(),
		scaleValid.data(), scales.data(), normalValid.data(),
		normals.data(), static_cast<int>(handlePoints.size()));
	    handles->sourcePath = rec.name;
	    handles->sourceName = rec.name;
	    handles->sourceType = "view-polygon-handle";
	    handles->displayName = rec.name;
	    handles->geometryName = rec.name;
	    handles->sourceIdentity = rec.name;
	    handles->cacheIdentity = rec.name;
	    handles->overlayIntent = TRUE;
	    handles->nonDatabaseSource = TRUE;
	    handles->localSource = rec.scope == BObolFeatureScope::Local;
	    handles->sharedSource = rec.scope == BObolFeatureScope::Shared;
	    handles->recordRole = "view-polygon";
	    handles->geometryKind = "point";
	    handles->sourceId = static_cast<uint32_t>(rec.revision);
	}
    }

    SoSeparator *sep = new SoSeparator;
    SoNode *meshFillNode = store_polygon_mesh_fill_node(rec);
    if (meshFillNode)
	sep->addChild(meshFillNode);
    SoNode *hatchFillNode = store_polygon_hatch_fill_node(rec);
    if (hatchFillNode)
	sep->addChild(hatchFillNode);
    sep->addChild(shape);
    if (handles)
	sep->addChild(handles);
    return sep;
}

static void
store_polygon_append_point(BObolPolygonStoreRecord *rec,
			   const SbVec3f &point)
{
    if (!rec)
	return;

    SbVec3f model_point = store_polygon_project_to_plane(rec->viewPlane,
			  point);
    if (rec->polygon.num_contours == 0)
	store_polygon_init_one_point(&rec->polygon, model_point);
    else {
	size_t contourIndex = rec->currentContour >= 0 ?
			      static_cast<size_t>(rec->currentContour) : 0;
	if (contourIndex >= rec->polygon.num_contours)
	    contourIndex = rec->polygon.num_contours - 1;

	point_t appended;
	store_point(appended, model_point);
	(void)bg_polygon_append_point(&rec->polygon, contourIndex, appended);
    }
}

static void
store_polygon_set_rectangle(BObolPolygonStoreRecord *rec,
			    const SbVec3f &corner,
			    SbBool square)
{
    if (!rec)
	return;

    plane_t zplane;
    store_polygon_zplane(zplane, rec);

    fastf_t pfx = 0.0;
    fastf_t pfy = 0.0;
    fastf_t fx = 0.0;
    fastf_t fy = 0.0;
    store_polygon_plane_uv(&pfx, &pfy, zplane, rec->originPoint);
    store_polygon_plane_uv(&fx, &fy, zplane, corner);

    point_t first_corner, opposite_corner;
    store_point(first_corner, store_polygon_plane_point(zplane, pfx, pfy));
    store_point(opposite_corner, store_polygon_plane_point(zplane, fx, fy));
    (void)bg_polygon_make_rectangle(&rec->polygon, zplane, first_corner,
	opposite_corner, square ? 1 : 0);
}

static void
store_polygon_set_ellipse(BObolPolygonStoreRecord *rec,
			  const SbVec3f &corner,
			  SbBool circle)
{
    if (!rec)
	return;

    const int nsegs = 64;
    plane_t zplane;
    store_polygon_zplane(zplane, rec);

    fastf_t pfx = 0.0;
    fastf_t pfy = 0.0;
    fastf_t fx = 0.0;
    fastf_t fy = 0.0;
    store_polygon_plane_uv(&pfx, &pfy, zplane, rec->originPoint);
    store_polygon_plane_uv(&fx, &fy, zplane, corner);

    point_t center, radius_point;
    store_point(center, store_polygon_plane_point(zplane, pfx, pfy));
    store_point(radius_point, store_polygon_plane_point(zplane,
	fx, fy));
    (void)bg_polygon_make_ellipse(&rec->polygon, zplane, center,
	radius_point, circle ? 1 : 0, nsegs);
}

BObolPolygonStore::BObolPolygonStore(void) : impl(new Impl)
{
}

BObolPolygonStore::BObolPolygonStore(BObolViewController *controller) :
    impl(new Impl)
{
    this->impl->controller = controller;
}

BObolPolygonStore::~BObolPolygonStore(void)
{
    delete this->impl;
    this->impl = NULL;
}

void
BObolPolygonStore::setController(BObolViewController *controller)
{
    this->impl->controller = controller;
}

BObolViewController *
BObolPolygonStore::controller(void) const
{
    return this->impl->controller;
}

uint64_t
BObolPolygonStore::referenceGeneration(void) const
{
    return this->impl->referenceGeneration;
}

uint64_t
BObolPolygonStore::presentationRevision(void) const
{
    return this->impl->presentationRevision;
}

const char *
BObolPolygonStore::name(BObolPolygonHandle handle) const
{
    BObolPolygonStoreRecord *rec = this->impl->record(handle);
    return rec ? rec->name.getString() : NULL;
}

void
BObolPolygonStore::clear(void)
{
    const bool changed = !this->impl->records.empty();
    this->impl->clear();
    if (changed)
	this->impl->requestPresentation("view-polygon-clear");
}

BObolPolygonHandle
BObolPolygonStore::create(const SbString &name,
			    BObolFeatureScope scope,
			    BObolPolygonType type,
			    const SbVec3f &originPoint,
			    const fastf_t *viewPlane,
			    float viewZ)
{
    if (store_string(name).empty())
	return BObolPolygonHandle();

    const std::string key = store_key(scope, name);
    if (this->impl->names.find(key) != this->impl->names.end())
	return BObolPolygonHandle();

    BObolPolygonStoreRecord *rec = new BObolPolygonStoreRecord;
    rec->id = bobol_nonzero_identity_take(this->impl->nextId);
    rec->revision = 1;
    rec->name = name;
    rec->scope = scope;
    rec->type = type;
    rec->originPoint = originPoint;
    rec->visual.viewZ = viewZ;
    if (viewPlane)
	HMOVE(rec->viewPlane, viewPlane);
    else
	HSET(rec->viewPlane, 0.0, 0.0, 1.0, originPoint[2]);
    store_polygon_init_one_point(&rec->polygon, originPoint);
    this->impl->records[rec->id] = rec;
    this->impl->names[key] = rec->id;
    this->impl->realize(rec);
    return this->impl->handle(rec);
}

BObolPolygonHandle
BObolPolygonStore::find(const SbString &name, unsigned int scopeMask) const
{
    return this->impl->handle(this->impl->recordByName(name, scopeMask));
}

BObolPolygonHandle
BObolPolygonStore::selectAtModelPoint(const SbVec3f &point) const
{
    double best = INFINITY;
    const BObolPolygonStoreRecord *bestRec = NULL;
    for (std::map<uint64_t, BObolPolygonStoreRecord *>::const_iterator it =
	     this->impl->records.begin(); it != this->impl->records.end(); ++it) {
	BObolPolygonStoreRecord *rec = it->second;
	if (!rec)
	    continue;
	for (size_t i = 0; i < rec->polygon.num_contours; i++) {
	    const struct bg_poly_contour &contour = rec->polygon.contour[i];
	    for (size_t j = 0; j < contour.num_points; j++) {
		SbVec3f p = store_vec3(contour.point[j]);
		const double dx = static_cast<double>(p[0] - point[0]);
		const double dy = static_cast<double>(p[1] - point[1]);
		const double dz = static_cast<double>(p[2] - point[2]);
		const double d = dx * dx + dy * dy + dz * dz;
		if (d < best) {
		    best = d;
		    bestRec = rec;
		}
	    }
	}
    }
    return this->impl->handle(bestRec);
}

BObolPolygonHandle
BObolPolygonStore::duplicate(BObolPolygonHandle handle,
			       const SbString &newName)
{
    BObolPolygonStoreRecord *src = this->impl->record(handle);
    if (!src || store_string(newName).empty())
	return BObolPolygonHandle();

    BObolPolygonHandle dstHandle = this->create(newName, src->scope,
				     src->type, src->originPoint, src->viewPlane, src->visual.viewZ);
    BObolPolygonStoreRecord *dst = this->impl->record(dstHandle);
    if (!dst)
	return BObolPolygonHandle();

    (void)bg_polygon_copy(&dst->polygon, &src->polygon);
    dst->visual = src->visual;
    dst->currentContour = src->currentContour;
    dst->currentPoint = src->currentPoint;
    store_revision_advance(dst->revision);
    this->impl->realize(dst);
    return this->impl->handle(dst);
}

SbBool
BObolPolygonStore::update(BObolPolygonHandle handle,
			    BObolPolygonUpdate update)
{
    BObolPolygonStoreRecord *rec = this->impl->record(handle);
    if (!rec)
	return FALSE;
    if (update == BObolPolygonUpdate::PointSelectClear) {
	rec->currentContour = -1;
	rec->currentPoint = -1;
    } else if (update == BObolPolygonUpdate::PointDelete) {
	if (rec->type != BObolPolygonType::General ||
	    rec->currentContour < 0 || rec->currentPoint < 0 ||
	    static_cast<size_t>(rec->currentContour) >=
		rec->polygon.num_contours)
	    return FALSE;
	struct bg_poly_contour &contour =
	    rec->polygon.contour[rec->currentContour];
	if (static_cast<size_t>(rec->currentPoint) >= contour.num_points)
	    return FALSE;
	/* Keep every interactive contour valid: an open contour represents at
	 * least one line segment, and a closed contour at least one triangle. */
	const size_t minimum = contour.open ? 2 : 3;
	if (contour.num_points <= minimum)
	    return FALSE;
	const size_t oldPoint = static_cast<size_t>(rec->currentPoint);
	if (bg_polygon_remove_point(&rec->polygon,
		static_cast<size_t>(rec->currentContour), oldPoint))
	    return FALSE;
	const struct bg_poly_contour &updated =
	    rec->polygon.contour[rec->currentContour];
	rec->currentPoint = static_cast<long>(
	    oldPoint < updated.num_points ? oldPoint : updated.num_points - 1);
    }
    store_revision_advance(rec->revision);
    this->impl->realize(rec);
    return TRUE;
}

SbBool
BObolPolygonStore::updateScreenPoint(BObolPolygonHandle handle,
				       int x,
				       int y,
				       BObolPolygonUpdate update)
{
    BObolPolygonStoreRecord *rec = this->impl->record(handle);
    if (!rec)
	return FALSE;

    return this->updateModelPoint(handle,
				  SbVec3f(static_cast<float>(x), static_cast<float>(y),
					  rec->originPoint[2]), update);
}

SbBool
BObolPolygonStore::updateModelPoint(BObolPolygonHandle handle,
				      const SbVec3f &point,
				      BObolPolygonUpdate update)
{
    BObolPolygonStoreRecord *rec = this->impl->record(handle);
    if (!rec)
	return FALSE;

    if (update == BObolPolygonUpdate::PointAppend) {
	store_polygon_append_point(rec, point);
	rec->currentPoint = -1;
    } else if (update == BObolPolygonUpdate::PointMove) {
	if (rec->currentContour < 0 || rec->currentPoint < 0)
	    return FALSE;
	struct bg_poly_contour &contour =
		rec->polygon.contour[rec->currentContour];
	if (static_cast<size_t>(rec->currentPoint) >= contour.num_points)
	    return FALSE;
	store_point(contour.point[rec->currentPoint],
		    store_polygon_project_to_zplane(rec, point));
    } else if (update == BObolPolygonUpdate::PointSelect) {
	SbVec3f model_point = store_polygon_project_to_zplane(rec, point);
	const long selected_contour = rec->currentContour;
	double best = INFINITY;
	rec->currentContour = -1;
	rec->currentPoint = -1;
	size_t start = 0;
	size_t end = rec->polygon.num_contours;
	if (selected_contour >= 0 &&
	    static_cast<size_t>(selected_contour) < end) {
	    start = static_cast<size_t>(selected_contour);
	    end = start + 1;
	}
	for (size_t i = start; i < end; i++) {
	    const struct bg_poly_contour &contour = rec->polygon.contour[i];
	    for (size_t j = 0; j < contour.num_points; j++) {
		SbVec3f p = store_vec3(contour.point[j]);
		const double dx = static_cast<double>(p[0] - model_point[0]);
		const double dy = static_cast<double>(p[1] - model_point[1]);
		const double dz = static_cast<double>(p[2] - model_point[2]);
		const double d = dx * dx + dy * dy + dz * dz;
		if (d < best) {
		    best = d;
		    rec->currentContour = static_cast<long>(i);
		    rec->currentPoint = static_cast<long>(j);
		}
	    }
	}
    } else if (rec->type == BObolPolygonType::Circle) {
	store_polygon_set_ellipse(rec, point, TRUE);
    } else if (rec->type == BObolPolygonType::Ellipse) {
	store_polygon_set_ellipse(rec, point, FALSE);
    } else if (rec->type == BObolPolygonType::Square) {
	store_polygon_set_rectangle(rec, point, TRUE);
    } else if (rec->type == BObolPolygonType::Rectangle) {
	store_polygon_set_rectangle(rec, point, FALSE);
    }

    store_revision_advance(rec->revision);
    this->impl->realize(rec);
    return TRUE;
}

SbBool
BObolPolygonStore::move(BObolPolygonHandle handle,
			  const SbVec3f &currentPoint,
			  const SbVec3f &previousPoint)
{
    BObolPolygonStoreRecord *rec = this->impl->record(handle);
    if (!rec)
	return FALSE;

    SbVec3f current = store_polygon_project_to_zplane(rec, currentPoint);
    SbVec3f previous = store_polygon_project_to_zplane(rec, previousPoint);
    SbVec3f delta = current - previous;
    vect_t translation = {delta[0], delta[1], delta[2]};
    (void)bg_polygon_translate(&rec->polygon, translation);
    rec->originPoint += delta;
    store_revision_advance(rec->revision);
    this->impl->realize(rec);
    return TRUE;
}

SbBool
BObolPolygonStore::rename(BObolPolygonHandle handle,
			    const SbString &newName)
{
    BObolPolygonStoreRecord *rec = this->impl->record(handle);
    if (!rec || store_string(newName).empty())
	return FALSE;

    const std::string newKey = store_key(rec->scope, newName);
    std::map<std::string, uint64_t>::const_iterator existing =
	this->impl->names.find(newKey);
    if (existing != this->impl->names.end() && existing->second != rec->id)
	return FALSE;

    this->impl->names.erase(store_key(rec->scope, rec->name));
    rec->name = newName;
    store_revision_advance(rec->revision);
    this->impl->names[newKey] = rec->id;
    this->impl->realize(rec);
    return TRUE;
}

SbBool
BObolPolygonStore::remove(BObolPolygonHandle handle)
{
    BObolPolygonStoreRecord *rec = this->impl->record(handle);
    if (!rec)
	return FALSE;

    if (this->impl->snapExclude.isValid() &&
	this->impl->snapExclude.id == handle.id)
	this->impl->snapExclude = BObolPolygonHandle();

    this->impl->names.erase(store_key(rec->scope, rec->name));
    store_release_node(this->impl->controller, rec->node);
    bg_polygon_clear(&rec->polygon);
    this->impl->records.erase(rec->id);
    delete rec;
    this->impl->requestPresentation("view-polygon-remove");
    return TRUE;
}

size_t
BObolPolygonStore::removeScope(unsigned int scopeMask)
{
    std::vector<BObolPolygonHandle> handles;
    for (std::map<uint64_t, BObolPolygonStoreRecord *>::const_iterator it =
	     this->impl->records.begin(); it != this->impl->records.end(); ++it) {
	if (!it->second)
	    continue;
	if (!(store_scope_bit(it->second->scope) & scopeMask))
	    continue;
	handles.push_back(this->impl->handle(it->second));
    }

    size_t removed = 0;
    for (size_t i = 0; i < handles.size(); i++)
	if (this->remove(handles[i]))
	    removed++;
    return removed;
}

SbBool
BObolPolygonStore::record(BObolPolygonHandle handle,
			    BObolPolygonRecord &recordOut) const
{
    BObolPolygonStoreRecord *rec = this->impl->record(handle);
    if (!rec)
	return FALSE;

    recordOut = BObolPolygonRecord();
    recordOut.handle = this->impl->handle(rec);
    recordOut.name = rec->name;
    recordOut.scope = rec->scope;
    recordOut.type = rec->type;
    recordOut.selected = rec->selected;
    recordOut.fillFlags = store_polygon_fill_flags(rec->visual);
    recordOut.fill = (recordOut.fillFlags & BOBOL_POLYGON_FILL_HATCH) ?
		     TRUE : FALSE;
    recordOut.fillSlope = rec->visual.fillSlope;
    recordOut.fillSpacing = rec->visual.fillSpacing;
    recordOut.fillColor = rec->visual.fillColor;
    recordOut.edgeColor = rec->visual.edgeColor;
    recordOut.currentContour = rec->currentContour;
    recordOut.currentPoint = rec->currentPoint;
    recordOut.contourCount = rec->polygon.num_contours;
    recordOut.pointCount = store_polygon_point_count(rec->polygon);
    recordOut.originPoint = rec->originPoint;
    HMOVE(recordOut.viewPlane, rec->viewPlane);
    recordOut.viewZ = rec->visual.viewZ;
    recordOut.sketchName = rec->sketchName;
    recordOut.userData = rec->userData;
    if (rec->polygon.num_contours > 0)
	recordOut.firstContourOpen = rec->polygon.contour[0].open ? TRUE : FALSE;
    return TRUE;
}

void
BObolPolygonStore::visitRecords(BObolPolygonRecordCallback callback,
				  void *userData) const
{
    if (!callback)
	return;
    for (std::map<uint64_t, BObolPolygonStoreRecord *>::const_iterator it =
	     this->impl->records.begin(); it != this->impl->records.end(); ++it) {
	BObolPolygonRecord rec;
	if (this->record(this->impl->handle(it->second), rec) &&
	    !callback(rec, userData))
	    return;
    }
}

SbBool
BObolPolygonStore::setCurrent(BObolPolygonHandle handle,
				long contour,
				long point)
{
    BObolPolygonStoreRecord *rec = this->impl->record(handle);
    if (!rec)
	return FALSE;
    if (contour >= static_cast<long>(rec->polygon.num_contours))
	return FALSE;
    if (contour >= 0 && point >= 0) {
	const struct bg_poly_contour &c = rec->polygon.contour[contour];
	if (point >= static_cast<long>(c.num_points))
	    return FALSE;
    }
    const SbBool presentationChanged = rec->currentPoint >= 0 || point >= 0;
    rec->currentContour = contour;
    rec->currentPoint = point;
    store_revision_advance(rec->revision);
    if (presentationChanged)
	this->impl->realize(rec);
    return TRUE;
}

SbBool
BObolPolygonStore::setSelected(BObolPolygonHandle handle, SbBool selected)
{
    BObolPolygonStoreRecord *rec = this->impl->record(handle);
    if (!rec)
	return FALSE;
    const SbBool normalized = selected ? TRUE : FALSE;
    if (rec->selected == normalized)
	return TRUE;
    rec->selected = normalized;
    store_revision_advance(rec->revision);
    this->impl->realize(rec);
    return TRUE;
}

SbBool
BObolPolygonStore::clearSelection(void)
{
    SbBool changed = FALSE;
    for (std::map<uint64_t, BObolPolygonStoreRecord *>::iterator it =
	    this->impl->records.begin(); it != this->impl->records.end(); ++it) {
	BObolPolygonStoreRecord *rec = it->second;
	if (!rec || !rec->selected)
	    continue;
	rec->selected = FALSE;
	store_revision_advance(rec->revision);
	this->impl->realize(rec);
	changed = TRUE;
    }
    return changed;
}

SbBool
BObolPolygonStore::setContourOpen(BObolPolygonHandle handle,
				    long contour,
				    SbBool open)
{
    BObolPolygonStoreRecord *rec = this->impl->record(handle);
    if (!rec || contour < 0 ||
	contour >= static_cast<long>(rec->polygon.num_contours))
	return FALSE;
    if (bg_polygon_contour_open_set(&rec->polygon,
	static_cast<size_t>(contour), open ? 1 : 0))
	return FALSE;
    store_revision_advance(rec->revision);
    this->impl->realize(rec);
    return TRUE;
}

SbBool
BObolPolygonStore::setAllContoursOpen(BObolPolygonHandle handle,
					SbBool open)
{
    BObolPolygonStoreRecord *rec = this->impl->record(handle);
    if (!rec)
	return FALSE;
    if (bg_polygon_contours_open_set(&rec->polygon, open ? 1 : 0))
	return FALSE;
    store_revision_advance(rec->revision);
    this->impl->realize(rec);
    return TRUE;
}

SbBool
BObolPolygonStore::clearSelectedPoint(BObolPolygonHandle handle)
{
    BObolPolygonStoreRecord *rec = this->impl->record(handle);
    if (!rec)
	return FALSE;
    if (rec->currentContour < 0 && rec->currentPoint < 0)
	return TRUE;
    rec->currentContour = -1;
    rec->currentPoint = -1;
    store_revision_advance(rec->revision);
    this->impl->realize(rec);
    return TRUE;
}

SbBool
BObolPolygonStore::clearAllPointSelections(void)
{
    for (std::map<uint64_t, BObolPolygonStoreRecord *>::iterator it =
	     this->impl->records.begin(); it != this->impl->records.end(); ++it) {
	if (it->second) {
	    if (it->second->currentContour < 0 &&
		it->second->currentPoint < 0)
		continue;
	    it->second->currentContour = -1;
	    it->second->currentPoint = -1;
	    store_revision_advance(it->second->revision);
	    this->impl->realize(it->second);
	}
    }
    return TRUE;
}

SbBool
BObolPolygonStore::setVisible(BObolPolygonHandle handle, SbBool visible)
{
    BObolPolygonStoreRecord *rec = this->impl->record(handle);
    if (!rec)
	return FALSE;
    rec->visible = visible;
    store_revision_advance(rec->revision);
    this->impl->realize(rec);
    return TRUE;
}

SbBool
BObolPolygonStore::isVisible(BObolPolygonHandle handle,
			       SbBool &visibleOut) const
{
    BObolPolygonStoreRecord *rec = this->impl->record(handle);
    if (!rec)
	return FALSE;
    visibleOut = rec->visible;
    return TRUE;
}

SbBool
BObolPolygonStore::setVisual(BObolPolygonHandle handle,
			       const BObolPolygonVisual &visual)
{
    BObolPolygonStoreRecord *rec = this->impl->record(handle);
    if (!rec)
	return FALSE;
    rec->visual = visual;
    store_polygon_set_fill_flags(rec->visual,
				 store_polygon_fill_flags(rec->visual));
    store_revision_advance(rec->revision);
    this->impl->realize(rec);
    return TRUE;
}

SbBool
BObolPolygonStore::visual(BObolPolygonHandle handle,
			    BObolPolygonVisual &visualOut) const
{
    BObolPolygonStoreRecord *rec = this->impl->record(handle);
    if (!rec)
	return FALSE;
    visualOut = rec->visual;
    return TRUE;
}

SbBool
BObolPolygonStore::setEdgeColor(BObolPolygonHandle handle,
				  const SbColor &edgeColor)
{
    BObolPolygonStoreRecord *rec = this->impl->record(handle);
    if (!rec)
	return FALSE;
    rec->visual.edgeColor = edgeColor;
    store_revision_advance(rec->revision);
    this->impl->realize(rec);
    return TRUE;
}

SbBool
BObolPolygonStore::edgeColor(BObolPolygonHandle handle,
			       SbColor &edgeColorOut) const
{
    BObolPolygonStoreRecord *rec = this->impl->record(handle);
    if (!rec)
	return FALSE;
    edgeColorOut = rec->visual.edgeColor;
    return TRUE;
}

SbBool
BObolPolygonStore::setFill(BObolPolygonHandle handle,
			     SbBool fill,
			     const SbVec2f &slope,
			     float spacing)
{
    BObolPolygonStoreRecord *rec = this->impl->record(handle);
    if (!rec)
	return FALSE;
    unsigned int flags = store_polygon_fill_flags(rec->visual);
    if (fill)
	flags |= BOBOL_POLYGON_FILL_HATCH;
    else
	flags &= ~BOBOL_POLYGON_FILL_HATCH;
    store_polygon_set_fill_flags(rec->visual, flags);
    rec->visual.fillSlope = slope;
    rec->visual.fillSpacing = spacing;
    store_revision_advance(rec->revision);
    this->impl->realize(rec);
    return TRUE;
}

SbBool
BObolPolygonStore::setFillFlags(BObolPolygonHandle handle,
				  unsigned int fillFlags)
{
    BObolPolygonStoreRecord *rec = this->impl->record(handle);
    if (!rec)
	return FALSE;
    store_polygon_set_fill_flags(rec->visual, fillFlags);
    store_revision_advance(rec->revision);
    this->impl->realize(rec);
    return TRUE;
}

SbBool
BObolPolygonStore::setFillColor(BObolPolygonHandle handle,
				  const SbColor &fillColor)
{
    BObolPolygonStoreRecord *rec = this->impl->record(handle);
    if (!rec)
	return FALSE;
    rec->visual.fillColor = fillColor;
    store_revision_advance(rec->revision);
    this->impl->realize(rec);
    return TRUE;
}

SbBool
BObolPolygonStore::fillColor(BObolPolygonHandle handle,
			       SbColor &fillColorOut) const
{
    BObolPolygonStoreRecord *rec = this->impl->record(handle);
    if (!rec)
	return FALSE;
    fillColorOut = rec->visual.fillColor;
    return TRUE;
}

SbBool
BObolPolygonStore::setGeometry(BObolPolygonHandle handle,
				 const struct bg_polygon *polygon)
{
    BObolPolygonStoreRecord *rec = this->impl->record(handle);
    if (!rec || !polygon)
	return FALSE;
    (void)bg_polygon_copy(&rec->polygon, polygon);
    store_revision_advance(rec->revision);
    this->impl->realize(rec);
    return TRUE;
}

const struct bg_polygon *
BObolPolygonStore::geometry(BObolPolygonHandle handle) const {
    BObolPolygonStoreRecord *rec = this->impl->record(handle);
    return rec ? &rec->polygon : NULL;
}

SbBool
BObolPolygonStore::setSketchName(BObolPolygonHandle handle,
	const SbString &sketchName)
{
    BObolPolygonStoreRecord *rec = this->impl->record(handle);
    if (!rec)
	return FALSE;
    rec->sketchName = sketchName;
    store_revision_advance(rec->revision);
    return TRUE;
}

const char *
BObolPolygonStore::sketchName(BObolPolygonHandle handle) const
{
    BObolPolygonStoreRecord *rec = this->impl->record(handle);
    return rec ? rec->sketchName.getString() : NULL;
}

SbBool
BObolPolygonStore::copyGeometry(BObolPolygonHandle handle,
				  struct bg_polygon *polygonOut) const
{
    BObolPolygonStoreRecord *rec = this->impl->record(handle);
    if (!rec || !polygonOut)
	return FALSE;
    return bg_polygon_copy(polygonOut, &rec->polygon) == 0 ? TRUE : FALSE;
}

SbBool
BObolPolygonStore::setUserData(BObolPolygonHandle handle, void *userData)
{
    BObolPolygonStoreRecord *rec = this->impl->record(handle);
    if (!rec)
	return FALSE;
    rec->userData = userData;
    store_revision_advance(rec->revision);
    return TRUE;
}

void *
BObolPolygonStore::userData(BObolPolygonHandle handle) const
{
    BObolPolygonStoreRecord *rec = this->impl->record(handle);
    return rec ? rec->userData : NULL;
}

double
BObolPolygonStore::area(BObolPolygonHandle handle, double viewScale) const
{
    BObolPolygonStoreRecord *rec = this->impl->record(handle);
    if (!rec)
	return 0.0;
    return static_cast<double>(bg_polygon_area(&rec->polygon,
			       CLIPPER_MAX, rec->viewPlane, viewScale));
}

SbBool
BObolPolygonStore::overlaps(BObolPolygonHandle a,
			      BObolPolygonHandle b,
			      const struct bn_tol &tol,
			      double viewScale) const
{
    BObolPolygonStoreRecord *ra = this->impl->record(a);
    BObolPolygonStoreRecord *rb = this->impl->record(b);
    if (!ra || !rb)
	return FALSE;
    return bg_polygon_overlaps(&ra->polygon, &rb->polygon, ra->viewPlane,
			       &tol, viewScale) ? TRUE : FALSE;
}

SbBool
BObolPolygonStore::csg(BObolPolygonHandle target,
			 BObolPolygonHandle stencil,
			 enum bg_polygon_boolean_op op)
{
    BObolPolygonStoreRecord *rt = this->impl->record(target);
    BObolPolygonStoreRecord *rs = this->impl->record(stencil);
    if (!rt || !rs)
	return FALSE;
    if (op == BG_POLYGON_BOOLEAN_NONE || rs->polygon.num_contours == 0)
	return FALSE;

    if (rt->polygon.num_contours == 0) {
	if (op != BG_POLYGON_BOOLEAN_UNION)
	    return FALSE;
	if (bg_polygon_copy(&rt->polygon, &rs->polygon))
	    return FALSE;
	rt->type = rs->type;
	rt->currentContour = rs->currentContour;
	rt->currentPoint = rs->currentPoint;
	rt->originPoint = rs->originPoint;
	HMOVE(rt->viewPlane, rs->viewPlane);
	rt->visual.viewZ = rs->visual.viewZ;
	store_revision_advance(rt->revision);
	this->impl->realize(rt);
	return TRUE;
    }

    const struct bn_tol tol = BN_TOL_INIT_TOL;
    if (!bg_polygon_overlaps(&rt->polygon, &rs->polygon, rt->viewPlane,
			     &tol, CLIPPER_MAX))
	return FALSE;

    struct bg_polygon result = BG_POLYGON_INIT_ZERO;
    if (bg_polygon_boolean(&result, op, &rt->polygon,
	    &rs->polygon, CLIPPER_MAX, rt->viewPlane))
	return FALSE;

    (void)bg_polygon_move(&rt->polygon, &result);
    rt->type = BObolPolygonType::General;
    store_revision_advance(rt->revision);
    this->impl->realize(rt);
    return TRUE;
}

BObolPolygonHandle
BObolPolygonStore::importSketch(const SbString &name,
				  BObolFeatureScope scope,
				  struct db_i *dbip,
				  struct directory *dp)
{
    if (store_string(name).empty() || !dbip || !dp)
	return BObolPolygonHandle();

    const std::string key = store_key(scope, name);
    if (this->impl->names.find(key) != this->impl->names.end())
	return BObolPolygonHandle();

    struct rt_sketch_polygon_data data;
    rt_sketch_polygon_data_init(&data);
    if (db_sketch_to_polygon_data(&data, store_string(name).c_str(),
				  dbip, dp) != 0) {
	rt_sketch_polygon_data_free(&data);
	return BObolPolygonHandle();
    }

    if (data.polygon.num_contours == 0 ||
	store_polygon_point_count(data.polygon) == 0) {
	rt_sketch_polygon_data_free(&data);
	return BObolPolygonHandle();
    }

    BObolPolygonStoreRecord *rec = new BObolPolygonStoreRecord;
    rec->id = bobol_nonzero_identity_take(this->impl->nextId);
    rec->revision = 1;
    rec->name = name;
    rec->scope = scope;
    rec->type = store_polygon_type_from_rt(data.type);
    rec->originPoint = store_polygon_origin(data.polygon, data.origin_point);
    HMOVE(rec->viewPlane, data.vp);
    store_polygon_set_fill_flags(rec->visual,
				 data.fill_flag ? BOBOL_POLYGON_FILL_HATCH :
				 BOBOL_POLYGON_FILL_NONE);
    rec->visual.fillSlope = SbVec2f(static_cast<float>(data.fill_dir[0]),
				    static_cast<float>(data.fill_dir[1]));
    rec->visual.fillSpacing = static_cast<float>(data.fill_delta);
    rec->visual.fillColor = store_bu_to_sbcolor(data.fill_color);
    if (data.have_edge_color)
	rec->visual.edgeColor = store_bu_to_sbcolor(data.edge_color);
    rec->visual.viewZ = static_cast<float>(data.vZ);
    rec->sketchName = dp->d_namep;
    (void)bg_polygon_copy(&rec->polygon, &data.polygon);

    rt_sketch_polygon_data_free(&data);

    this->impl->records[rec->id] = rec;
    this->impl->names[key] = rec->id;
    this->impl->realize(rec);
    return this->impl->handle(rec);
}

SbBool
BObolPolygonStore::exportSketch(BObolPolygonHandle handle,
				  struct db_i *dbip,
				  const SbString &name) const
{
    BObolPolygonStoreRecord *rec = this->impl->record(handle);
    if (!rec || !dbip || store_string(name).empty())
	return FALSE;

    struct rt_sketch_polygon_data data;
    rt_sketch_polygon_data_init(&data);
    data.type = store_polygon_type_to_rt(rec->type);
    data.fill_flag =
	(store_polygon_fill_flags(rec->visual) & BOBOL_POLYGON_FILL_HATCH) ?
	1 : 0;
    V2SET(data.fill_dir, rec->visual.fillSlope[0], rec->visual.fillSlope[1]);
    data.fill_delta = rec->visual.fillSpacing;
    store_sbcolor_to_bu(rec->visual.fillColor, &data.fill_color);
    store_point(data.origin_point, rec->originPoint);
    HMOVE(data.vp, rec->viewPlane);
    data.vZ = rec->visual.viewZ;
    data.have_edge_color = 1;
    store_sbcolor_to_bu(rec->visual.edgeColor, &data.edge_color);
    (void)bg_polygon_copy(&data.polygon, &rec->polygon);

    struct directory *dp = db_sketch_polygon_data_to_sketch(dbip,
			   store_string(name).c_str(), &data);
    rt_sketch_polygon_data_free(&data);
    return dp ? TRUE : FALSE;
}

SbBool
BObolPolygonStore::updateSketch(BObolPolygonHandle handle,
	struct db_i *dbip,
	const SbString &name) const
{
    BObolPolygonStoreRecord *rec = this->impl->record(handle);
    if (!rec || !dbip || store_string(name).empty())
	return FALSE;

    struct rt_sketch_polygon_data data;
    rt_sketch_polygon_data_init(&data);
    data.type = store_polygon_type_to_rt(rec->type);
    data.fill_flag =
	(store_polygon_fill_flags(rec->visual) & BOBOL_POLYGON_FILL_HATCH) ?
	1 : 0;
    V2SET(data.fill_dir, rec->visual.fillSlope[0], rec->visual.fillSlope[1]);
    data.fill_delta = rec->visual.fillSpacing;
    store_sbcolor_to_bu(rec->visual.fillColor, &data.fill_color);
    store_point(data.origin_point, rec->originPoint);
    HMOVE(data.vp, rec->viewPlane);
    data.vZ = rec->visual.viewZ;
    data.have_edge_color = 1;
    store_sbcolor_to_bu(rec->visual.edgeColor, &data.edge_color);
    (void)bg_polygon_copy(&data.polygon, &rec->polygon);

    struct directory *dp = db_sketch_polygon_data_update_sketch(dbip,
			   store_string(name).c_str(), &data);
    rt_sketch_polygon_data_free(&data);
    return dp ? TRUE : FALSE;
}

size_t
BObolPolygonStore::snapCount(BObolPolygonHandle exclude) const
{
    size_t count = 0;
    for (std::map<uint64_t, BObolPolygonStoreRecord *>::const_iterator it =
	     this->impl->records.begin(); it != this->impl->records.end(); ++it) {
	if (!it->second)
	    continue;
	BObolPolygonHandle handle = this->impl->handle(it->second);
	if (exclude.isValid() && handle.id == exclude.id)
	    continue;
	count++;
    }
    return count;
}

SbBool
BObolPolygonStore::setSnapExclude(BObolPolygonHandle handle)
{
    if (!handle.isValid()) {
	this->impl->snapExclude = BObolPolygonHandle();
	return TRUE;
    }
    BObolPolygonStoreRecord *rec = this->impl->record(handle);
    if (!rec)
	return FALSE;
    this->impl->snapExclude = this->impl->handle(rec);
    return TRUE;
}

BObolPolygonHandle
BObolPolygonStore::snapExclude(void) const
{
    return this->impl->snapExclude;
}

SoNode *
BObolPolygonStore::node(BObolPolygonHandle handle) const
{
    BObolPolygonStoreRecord *rec = this->impl->record(handle);
    return rec ? rec->node : NULL;
}


// Local Variables:
// tab-width: 8
// mode: C++
// c-basic-offset: 4
// indent-tabs-mode: t
// c-file-style: "stroustrup"
// End:
// ex: shiftwidth=4 tabstop=8
