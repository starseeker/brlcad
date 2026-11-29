/*                    T E S T _ P R O T O T Y P E . C P P
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 */

#include "common.h"

#include "bu/str.h"

#include "BObol.h"
#include "BObol/BADC.h"
#include "BObol/BAxes.h"
#include "BObol/BDrawCache.h"
#include "BObol/BEditPreview.h"
#include "BObol/BEvaluatedPoints.h"
#include "BObol/BGrid.h"
#include "BObol/BHUDLabelOverlay.h"
#include "BObol/BImagePlane.h"
#include "BObol/BImageSource.h"
#include "BObol/BInput.h"
#include "BObol/BLineLayerOverlay.h"
#include "BObol/BLodMeshShape.h"
#include "BObol/BLodRealization.h"
#include "BObol/BLodService.h"
#include "BObol/BLodUpdateAction.h"
#include "BObol/BMaterialObject.h"
#include "BObol/BMeshLodCache.h"
#include "BObol/BMeshLodSubmitAction.h"
#include "BObol/BMeshResidencyAction.h"
#include "BObol/BMeshShape.h"
#include "BObol/BPerformance.h"
#include "BObol/BRealizeAction.h"
#include "BObol/BViewAttachment.h"
#include "BObol/BVListShape.h"
#include "BObol/BViewLod.h"
#include "BObol/BViewportImage.h"
#include "../cad_assembly_private.h"

#include <Obol/cad/SoCADAssembly.h>

#include "bg/line_layer.h"
#include "bu/app.h"
#include "bu/color.h"
#include "bu/env.h"
#include "bu/file.h"
#include "bu/datetime.h"
#include "raytrace.h"
#include "rt/view.h"
#include "wdb.h"
#include "opennurbs_sphere.h"

#include <Inventor/SbMatrix.h>
#include <Inventor/SoPickedPoint.h>
#include <Inventor/SoDB.h>
#include <Inventor/SoRenderManager.h>
#include <Inventor/SoViewport.h>
#include <Inventor/SbViewportRegion.h>
#include <Inventor/actions/SoGetBoundingBoxAction.h>
#include <Inventor/actions/SoRayPickAction.h>
#include <Inventor/annex/HUD/nodekits/SoHUDKit.h>
#include <Inventor/annex/HUD/nodes/SoHUDLabel.h>
#include <Inventor/nodes/SoMatrixTransform.h>
#include <Inventor/nodes/SoOrthographicCamera.h>
#include <Inventor/nodes/SoPerspectiveCamera.h>
#include <Inventor/nodes/SoSeparator.h>
#include <Inventor/sensors/SoOneShotSensor.h>
#include <Inventor/sensors/SoSensorManager.h>

#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits>
#include <vector>

#define FAIL(_msg) \
    do { \
	fprintf(stderr, "FAIL: %s\n", _msg); \
	return 1; \
    } while (0)

class PrototypeTiming
{
public:
    PrototypeTiming()
    {
	const char *enabled_env = getenv("BOBOL_PROTOTYPE_TIMING");
	enabled = (enabled_env && enabled_env[0] && bu_strcmp(enabled_env, "0") != 0);
	last = bu_gettime();
	start = last;
    }

    void checkpoint(const char *label)
    {
	if (!enabled)
	    return;

	int64_t now = bu_gettime();
	fprintf(stderr, "TIMING prototype %-38s %7.3f s  total %7.3f s\n",
		label,
		(now - last) / 1000000.0,
		(now - start) / 1000000.0);
	last = now;
    }

private:
    int enabled;
    int64_t start;
    int64_t last;
};

static void
prototype_timing_checkpoint(PrototypeTiming &timing, const char *prefix,
			    const char *phase)
{
    char label[128] = {0};
    snprintf(label, sizeof(label), "%s %s", prefix, phase);
    timing.checkpoint(label);
}

class PrototypeContextManager : public SoDB::ContextManager
{
public:
    void *createOffscreenContext(unsigned int UNUSED(width), unsigned int UNUSED(height)) override
    {
	return NULL;
    }

    SbBool makeContextCurrent(void *UNUSED(context)) override
    {
	return FALSE;
    }

    void restorePreviousContext(void *UNUSED(context)) override
    {
    }

    void destroyContext(void *UNUSED(context)) override
    {
    }
};

static int
nearly_equal(float a, float b)
{
    return fabsf(a - b) < 0.0001f;
}

static int
mesh_summary_with_path(SoBRLDatabaseSource *source, const char *path,
	BObolRealizedShapeSummary &summary)
{
    if (!source || !path)
	return 0;
    for (int i = 0; i < source->getRealizedShapeSummaryCount(); i++) {
	BObolRealizedShapeSummary candidate;
	if (!source->getRealizedShapeSummary(i, candidate) ||
	    candidate.shapeKind != BObolRealizedShapeSummary::SHAPE_MESH ||
	    !BU_STR_EQUAL(candidate.path.getString(), path))
	    continue;
	summary = candidate;
	return 1;
    }
    return 0;
}

static int
small_source_triangle_count(SoBRLDatabaseSource *source)
{
    int ret = 0;
    for (int i = 0; source && i < source->getRealizedShapeSummaryCount(); i++) {
	BObolRealizedShapeSummary summary;
	if (source->getRealizedShapeSummary(i, summary) &&
	    summary.shapeKind == BObolRealizedShapeSummary::SHAPE_MESH)
	    ret += summary.triangleCount;
    }
    return ret;
}

static int
export_path_count(const SoBRLExportAction &exportAction, const char *path)
{
    int ret = 0;
    for (int i = 0; i < exportAction.getLineCount(); i++) {
	const SoBRLExportAction::LineRecord &line = exportAction.getLine(i);
	if (BU_STR_EQUAL(line.path.getString(), path))
	    ret++;
    }
    return ret;
}

static const SoBRLExportAction::LineRecord *
export_line_with_path(const SoBRLExportAction &exportAction, const char *path)
{
    for (int i = 0; i < exportAction.getLineCount(); i++) {
	const SoBRLExportAction::LineRecord &line = exportAction.getLine(i);
	if (BU_STR_EQUAL(line.path.getString(), path))
	    return &line;
    }
    return NULL;
}

static int
export_point_path_count(const SoBRLExportAction &exportAction, const char *path)
{
    int ret = 0;
    for (int i = 0; i < exportAction.getPointCount(); i++) {
	const SoBRLExportAction::PointRecord &point = exportAction.getPoint(i);
	if (BU_STR_EQUAL(point.path.getString(), path))
	    ret++;
    }
    return ret;
}

static const SoBRLExportAction::PointRecord *
export_point_with_path(const SoBRLExportAction &exportAction, const char *path)
{
    for (int i = 0; i < exportAction.getPointCount(); i++) {
	const SoBRLExportAction::PointRecord &point = exportAction.getPoint(i);
	if (BU_STR_EQUAL(point.path.getString(), path))
	    return &point;
    }
    return NULL;
}

static int
export_triangle_path_count(const SoBRLExportAction &exportAction, const char *path)
{
    int ret = 0;
    for (int i = 0; i < exportAction.getTriangleCount(); i++) {
	const SoBRLExportAction::TriangleRecord &triangle = exportAction.getTriangle(i);
	if (BU_STR_EQUAL(triangle.path.getString(), path))
	    ret++;
    }
    return ret;
}

static const SoBRLExportAction::TriangleRecord *
export_triangle_with_path(const SoBRLExportAction &exportAction, const char *path)
{
    for (int i = 0; i < exportAction.getTriangleCount(); i++) {
	const SoBRLExportAction::TriangleRecord &triangle = exportAction.getTriangle(i);
	if (BU_STR_EQUAL(triangle.path.getString(), path))
	    return &triangle;
    }
    return NULL;
}

struct source_sensor_update_data {
    SoBRLDatabaseSource *source;
    uint32_t sourceRevision;
    int fired;
};

static void
source_sensor_update_cb(void *client_data, SoSensor *UNUSED(sensor))
{
    struct source_sensor_update_data *data = static_cast<struct source_sensor_update_data *>(client_data);
    if (!data || !data->source)
	return;

    data->fired++;
    data->source->sourceRevision = data->sourceRevision;
}

static int
shape_extents_match(SoBRLVListShape *shape,
		    float xmin, float xmax,
		    float ymin, float ymax,
		    float zmin, float zmax)
{
    const SoBRLVListShape *geom = shape ? shape->getGeometrySource() : NULL;
    if (!geom || geom->point.getNum() <= 0)
	return 0;

    SbBox3f box;
    box.makeEmpty();
    for (int i = 0; i < geom->point.getNum(); i++)
	box.extendBy(geom->point[i]);

    if (box.isEmpty())
	return 0;

    return nearly_equal(box.getMin()[0], xmin) &&
	   nearly_equal(box.getMax()[0], xmax) &&
	   nearly_equal(box.getMin()[1], ymin) &&
	   nearly_equal(box.getMax()[1], ymax) &&
	   nearly_equal(box.getMin()[2], zmin) &&
	   nearly_equal(box.getMax()[2], zmax);
}

static fastf_t *
ars_make_ring(size_t n_sides, double r, double cx, double cy, double z)
{
    fastf_t *ring = (fastf_t *)bu_malloc((n_sides + 1) * 3 * sizeof(fastf_t), "ars ring");
    for (size_t i = 0; i <= n_sides; i++) {
	double a = M_2PI * (double)i / (double)n_sides;
	ring[i*3+0] = (fastf_t)(cx + r * cos(a));
	ring[i*3+1] = (fastf_t)(cy + r * sin(a));
	ring[i*3+2] = (fastf_t)z;
    }
    return ring;
}

static fastf_t *
ars_make_cap(size_t n_sides, double cx, double cy, double z)
{
    fastf_t *ring = (fastf_t *)bu_malloc((n_sides + 1) * 3 * sizeof(fastf_t), "ars cap");
    for (size_t i = 0; i <= n_sides; i++) {
	ring[i*3+0] = (fastf_t)cx;
	ring[i*3+1] = (fastf_t)cy;
	ring[i*3+2] = (fastf_t)z;
    }
    return ring;
}

static int
make_ars_cylinder(struct rt_wdb *wdbp, const char *name)
{
    const size_t ncurves = 4;
    const size_t n_sides = 8;
    const size_t ppc = n_sides + 1;
    fastf_t **curves = (fastf_t **)bu_calloc(ncurves, sizeof(fastf_t *), "ars curves");

    curves[0] = ars_make_cap(n_sides, 120.0, 20.0, 0.0);
    curves[1] = ars_make_ring(n_sides, 5.0, 120.0, 20.0, 0.0);
    curves[2] = ars_make_ring(n_sides, 5.0, 120.0, 20.0, 10.0);
    curves[3] = ars_make_cap(n_sides, 120.0, 20.0, 10.0);

    return mk_ars(wdbp, name, ncurves, ppc, curves) == 0;
}

static void
free_local_sketch(struct rt_sketch_internal *skt)
{
    if (!skt)
	return;

    if (skt->curve.segment) {
	for (size_t i = 0; i < skt->curve.count; i++) {
	    if (skt->curve.segment[i])
		bu_free(skt->curve.segment[i], "sketch line segment");
	}
	bu_free(skt->curve.segment, "sketch segments");
    }
    if (skt->curve.reverse)
	bu_free(skt->curve.reverse, "sketch reverse flags");
    if (skt->verts)
	bu_free(skt->verts, "sketch verts");

    memset(skt, 0, sizeof(*skt));
}

static int
make_rect_sketch(struct rt_wdb *wdbp, const char *name)
{
    struct rt_sketch_internal skt;
    memset(&skt, 0, sizeof(skt));
    skt.magic = RT_SKETCH_INTERNAL_MAGIC;
    VSET(skt.V, 140.0, 20.0, 0.0);
    VSET(skt.u_vec, 1.0, 0.0, 0.0);
    VSET(skt.v_vec, 0.0, 1.0, 0.0);

    skt.vert_count = 4;
    skt.verts = (point2d_t *)bu_calloc(skt.vert_count, sizeof(point2d_t), "sketch verts");
    V2SET(skt.verts[0], 1.0, 0.0);
    V2SET(skt.verts[1], 4.0, 0.0);
    V2SET(skt.verts[2], 4.0, 3.0);
    V2SET(skt.verts[3], 1.0, 3.0);

    skt.curve.count = 4;
    skt.curve.segment = (void **)bu_calloc(skt.curve.count, sizeof(void *), "sketch segments");
    skt.curve.reverse = (int *)bu_calloc(skt.curve.count, sizeof(int), "sketch reverse flags");
    for (size_t i = 0; i < skt.curve.count; i++) {
	struct line_seg *ls;
	BU_ALLOC(ls, struct line_seg);
	ls->magic = CURVE_LSEG_MAGIC;
	ls->start = (int)i;
	ls->end = (int)((i + 1) % skt.curve.count);
	skt.curve.segment[i] = (void *)ls;
    }

    int ret = (mk_sketch(wdbp, name, &skt) == 0);
    free_local_sketch(&skt);
    return ret;
}

static void
set_poly_face(struct rt_pg_face_internal *face,
	      const point_t a,
	      const point_t b,
	      const point_t c)
{
    vect_t ab;
    vect_t ac;
    vect_t normal;
    const fastf_t *pts[3] = {a, b, c};

    face->npts = 3;
    face->verts = (fastf_t *)bu_calloc(9, sizeof(fastf_t), "poly verts");
    face->norms = (fastf_t *)bu_calloc(9, sizeof(fastf_t), "poly norms");

    VSUB2(ab, b, a);
    VSUB2(ac, c, a);
    VCROSS(normal, ab, ac);
    VUNITIZE(normal);

    for (size_t i = 0; i < 3; i++) {
	VMOVE(&face->verts[i*3], pts[i]);
	VMOVE(&face->norms[i*3], normal);
    }
}

static int
make_poly_tet(struct rt_wdb *wdbp, const char *name)
{
    point_t p0 = {130.0, 40.0, 0.0};
    point_t p1 = {134.0, 40.0, 0.0};
    point_t p2 = {130.0, 44.0, 0.0};
    point_t p3 = {130.0, 40.0, 4.0};
    struct rt_pg_internal *pg;

    BU_ALLOC(pg, struct rt_pg_internal);
    pg->magic = RT_PG_INTERNAL_MAGIC;
    pg->npoly = 4;
    pg->poly = (struct rt_pg_face_internal *)bu_calloc(pg->npoly,
	       sizeof(struct rt_pg_face_internal), "poly faces");
    pg->max_npts = 3;

    set_poly_face(&pg->poly[0], p0, p1, p2);
    set_poly_face(&pg->poly[1], p0, p3, p1);
    set_poly_face(&pg->poly[2], p1, p3, p2);
    set_poly_face(&pg->poly[3], p2, p3, p0);

    return wdb_export(wdbp, name, (void *)pg, ID_POLY, 1.0) == 0;
}

static int
make_nmg_tet(struct rt_wdb *wdbp, const char *name)
{
    struct bn_tol tol = BN_TOL_INIT_TOL;
    struct model *m = nmg_mm();
    struct nmgregion *r = nmg_mrsv(m);
    struct shell *s = BU_LIST_FIRST(shell, &r->s_hd);
    struct vertex *verts[4] = {NULL, NULL, NULL, NULL};
    point_t pts[4] = {
	{150.0, 40.0, 0.0},
	{154.0, 40.0, 0.0},
	{150.0, 44.0, 0.0},
	{150.0, 40.0, 4.0}
    };
    struct vertex **fv0[3] = {&verts[0], &verts[1], &verts[2]};
    struct vertex **fv1[3] = {&verts[0], &verts[1], &verts[3]};
    struct vertex **fv2[3] = {&verts[0], &verts[2], &verts[3]};
    struct vertex **fv3[3] = {&verts[1], &verts[2], &verts[3]};
    struct faceuse *fu = NULL;

    if (!wdbp || !name || !m || !r || !s) {
	if (m)
	    nmg_km(m);
	return 0;
    }

    fu = nmg_cmface(s, fv0, 3);
    nmg_vertex_gv(verts[0], pts[0]);
    nmg_vertex_gv(verts[1], pts[1]);
    nmg_vertex_gv(verts[2], pts[2]);
    if (!fu || nmg_fu_planeeqn(fu, &tol) != 0) {
	nmg_km(m);
	return 0;
    }

    fu = nmg_cmface(s, fv1, 3);
    nmg_vertex_gv(verts[3], pts[3]);
    if (!fu || nmg_fu_planeeqn(fu, &tol) != 0) {
	nmg_km(m);
	return 0;
    }

    fu = nmg_cmface(s, fv2, 3);
    if (!fu || nmg_fu_planeeqn(fu, &tol) != 0) {
	nmg_km(m);
	return 0;
    }

    fu = nmg_cmface(s, fv3, 3);
    if (!fu || nmg_fu_planeeqn(fu, &tol) != 0) {
	nmg_km(m);
	return 0;
    }

    return mk_nmg(wdbp, name, m) == 0;
}

static int
make_revolve_rect(struct rt_wdb *wdbp, const char *name, const char *sketch_name)
{
    struct rt_revolve_internal *rip;

    BU_ALLOC(rip, struct rt_revolve_internal);
    rip->magic = RT_REVOLVE_INTERNAL_MAGIC;
    VSET(rip->v3d, 140.0, 20.0, 0.0);
    VSET(rip->axis3d, 0.0, 0.0, 1.0);
    V2SET(rip->v2d, 0.0, 0.0);
    V2SET(rip->axis2d, 0.0, 1.0);
    VSET(rip->r, 1.0, 0.0, 0.0);
    rip->ang = M_2PI;
    bu_vls_init(&rip->sketch_name);
    bu_vls_strcpy(&rip->sketch_name, sketch_name);
    rip->skt = NULL;

    return wdb_export(wdbp, name, (void *)rip, ID_REVOLVE, 1.0) == 0;
}

static int
make_superell_primitive(struct rt_wdb *wdbp, const char *name)
{
    struct rt_superell_internal *superell;

    BU_ALLOC(superell, struct rt_superell_internal);
    superell->magic = RT_SUPERELL_INTERNAL_MAGIC;
    VSET(superell->v, 160.0, 20.0, 3.0);
    VSET(superell->a, 4.0, 0.0, 0.0);
    VSET(superell->b, 0.0, 3.0, 0.0);
    VSET(superell->c, 0.0, 0.0, 2.0);
    superell->n = 1.0;
    superell->e = 1.0;

    return wdb_export(wdbp, name, (void *)superell, ID_SUPERELL, 1.0) == 0;
}

static int
make_script_object(struct rt_wdb *wdbp, const char *name)
{
    struct rt_script_internal *script;

    BU_ALLOC(script, struct rt_script_internal);
    script->script_magic = RT_SCRIPT_INTERNAL_MAGIC;
    bu_vls_init(&script->s_type);
    bu_vls_strcpy(&script->s_type, "test-obol-script");

    return mk_script(wdbp, name, script) == 0;
}

static int
make_constraint_object(struct rt_wdb *wdbp, const char *name)
{
    struct rt_constraint_internal *constraint;
    struct rt_db_internal intern;

    RT_DB_INTERNAL_INIT(&intern);
    BU_ALLOC(constraint, struct rt_constraint_internal);
    constraint->magic = RT_CONSTRAINT_MAGIC;
    constraint->id = 1432;
    constraint->type = 323;
    bu_vls_init(&constraint->expression);
    bu_vls_strcpy(&constraint->expression, "x=1");

    intern.idb_major_type = DB5_MAJORTYPE_BRLCAD;
    intern.idb_type = ID_CONSTRAINT;
    intern.idb_ptr = (void *)constraint;
    intern.idb_meth = &OBJ[ID_CONSTRAINT];

    return wdb_put_internal(wdbp, name, &intern, mk_conv2mm) == 0;
}

static int
make_line_annot(struct rt_wdb *wdbp, const char *name,
	const std::vector<fastf_t> &widths = {},
	const std::vector<uint32_t> &patterns = {},
	const std::vector<std::array<unsigned char, 4>> &colors = {})
{
    struct rt_annot_internal annot;
    memset(&annot, 0, sizeof(annot));
    annot.magic = RT_ANNOT_INTERNAL_MAGIC;
    VSET(annot.V, 180.0, 20.0, 0.0);
    annot.ant.count = std::max(
	size_t(1), std::max(widths.size(),
	    std::max(patterns.size(), colors.size())));
    if ((!widths.empty() && widths.size() != annot.ant.count) ||
	    (!patterns.empty() && patterns.size() != annot.ant.count) ||
	    (!colors.empty() && colors.size() != annot.ant.count))
	return 0;
    annot.vert_count = 2 * annot.ant.count;
    annot.verts = (point2d_t *)bu_calloc(annot.vert_count, sizeof(point2d_t), "annot verts");
    annot.ant.reverse = (int *)bu_calloc(annot.ant.count, sizeof(int), "annot reverse");
    annot.ant.segments = (void **)bu_calloc(annot.ant.count, sizeof(void *), "annot segments");
    std::vector<rt_annot_seg_style> styles(annot.ant.count);
    for (size_t i = 0; i < annot.ant.count; ++i) {
	V2SET(annot.verts[2 * i], 0.0, 4.0 * i);
	V2SET(annot.verts[2 * i + 1], 5.0, 3.0 + 4.0 * i);
	struct line_seg *ls;
	BU_ALLOC(ls, struct line_seg);
	ls->magic = CURVE_LSEG_MAGIC;
	ls->start = 2 * i;
	ls->end = 2 * i + 1;
	annot.ant.segments[i] = (void *)ls;
	if (!widths.empty() && widths[i] > 0.0) {
	    styles[i].flags |= RT_ANNOT_STYLE_WIDTH;
	    styles[i].line_width = widths[i];
	}
	if (!patterns.empty())
	    styles[i].line_pattern = patterns[i];
	if (!colors.empty()) {
	    styles[i].flags |= RT_ANNOT_STYLE_COLOR;
	    std::copy(colors[i].begin(), colors[i].end(), styles[i].color);
	}
    }
    if (!widths.empty() || !patterns.empty() || !colors.empty())
	annot.styles = styles.data();
    int ret = (mk_annot(wdbp, name, &annot) == 0);
    for (size_t i = 0; i < annot.ant.count; ++i)
	bu_free(annot.ant.segments[i], "annot line segment");
    bu_free(annot.ant.segments, "annot segments");
    bu_free(annot.ant.reverse, "annot reverse");
    bu_free(annot.verts, "annot verts");
    return ret;
}

static int
make_fill_annot(struct rt_wdb *wdbp, const char *name, bool withStroke = false,
	bool withColor = false, bool asMask = false)
{
    if (withColor && asMask)
	return 0;

    struct rt_annot_internal annot = {};
    annot.magic = RT_ANNOT_INTERNAL_MAGIC;
    annot.flags = RT_ANNOT_MODEL_SPACE;
    VSET(annot.V, 12.0, 8.0, 0.0);
    VSET(annot.u_vec, 1.0, 0.0, 0.0);
    VSET(annot.v_vec, 0.0, 1.0, 0.0);
    point2d_t vertices[] = {
	{-2.0, -2.0}, {2.0, -2.0}, {2.0, 2.0}, {-2.0, 2.0},
	{-1.0, -1.0}, {-1.0, 1.0}, {1.0, 1.0}, {1.0, -1.0}
    };
    int indices[] = {0, 1, 2, 3, 4, 5, 6, 7};
    int ends[] = {4, 8};
    struct fill_seg fill = {};
    fill.magic = ANN_FSEG_MAGIC;
    fill.loop_count = 2;
    fill.point_count = 8;
    fill.loop_ends = ends;
    fill.points = indices;
    struct line_seg outlines[8] = {};
    void *segments[10] = {};
    int reverse[10] = {};
    for (int i = 0; i < 8; ++i) {
	outlines[i].magic = CURVE_LSEG_MAGIC;
	outlines[i].start = i;
	outlines[i].end = (i / 4) * 4 + (i + 1) % 4;
	segments[i] = &outlines[i];
    }
    fill.legacy_start = 0;
    fill.legacy_count = 8;
    segments[8] = &fill;
    struct line_seg stroke = {};
    stroke.magic = CURVE_LSEG_MAGIC;
    stroke.start = 0;
    stroke.end = 2;
    if (withStroke)
	segments[9] = &stroke;
    annot.vert_count = 8;
    annot.verts = vertices;
    annot.ant.count = withStroke ? 10 : 9;
    annot.ant.segments = segments;
    annot.ant.reverse = reverse;
    struct rt_annot_seg_style styles[10] = {};
    if (withColor) {
	styles[8].flags = RT_ANNOT_STYLE_COLOR;
	styles[8].color[0] = 255;
	styles[8].color[3] = 128;
    }
    if (asMask)
	styles[8].role = RT_ANNOT_ROLE_MASK;
    if (withColor || asMask)
	annot.styles = styles;
    return mk_annot(wdbp, name, &annot) == 0;
}

static int
make_joint_object(struct rt_wdb *wdbp, const char *name)
{
    struct rt_joint_internal *joint;

    BU_ALLOC(joint, struct rt_joint_internal);
    joint->magic = RT_JOINT_INTERNAL_MAGIC;
    VSET(joint->location, 200.0, 20.0, 0.0);
    VSET(joint->vector1, 5.0, 0.0, 0.0);
    VSET(joint->vector2, 0.0, 5.0, 0.0);
    joint->value = 1.0;
    bu_vls_init(&joint->reference_path_1);
    bu_vls_init(&joint->reference_path_2);
    bu_vls_strcpy(&joint->reference_path_1, "box.s");
    bu_vls_strcpy(&joint->reference_path_2, "ball.s");

    return wdb_export(wdbp, name, (void *)joint, ID_JOINT, 1.0) == 0;
}

static int
make_datum_object(struct rt_wdb *wdbp, const char *name)
{
    struct rt_datum_internal *datum;

    BU_ALLOC(datum, struct rt_datum_internal);
    datum->magic = RT_DATUM_INTERNAL_MAGIC;
    VSET(datum->pnt, 190.0, 40.0, 0.0);
    VSET(datum->dir, 0.0, 0.0, 10.0);
    datum->w = 0.0;
    datum->next = NULL;

    return wdb_export(wdbp, name, (void *)datum, ID_DATUM, 1.0) == 0;
}

static int
make_hf_object(struct rt_wdb *wdbp, const char *name, const char *data_path)
{
    struct rt_hf_internal *hf;

    BU_ALLOC(hf, struct rt_hf_internal);
    hf->magic = RT_HF_INTERNAL_MAGIC;
    hf->cfile[0] = '\0';
    bu_strlcpy(hf->dfile, data_path, sizeof(hf->dfile));
    bu_strlcpy(hf->fmt, "hus", sizeof(hf->fmt));
    hf->w = 3;
    hf->n = 3;
    hf->shorts = 1;
    hf->file2mm = 1.0;
    VSET(hf->v, 250.0, 20.0, 0.0);
    VSET(hf->x, 1.0, 0.0, 0.0);
    VSET(hf->y, 0.0, 1.0, 0.0);
    hf->xlen = 4.0;
    hf->ylen = 4.0;
    hf->zscale = 0.1;
    hf->mp = NULL;

    return wdb_export(wdbp, name, (void *)hf, ID_HF, 1.0) == 0;
}

static int
make_brep_sphere(struct rt_wdb *wdbp, const char *name)
{
    ON_Sphere sphere(ON_3dPoint(260.0, 20.0, 2.0), 3.0);
    ON_Brep *brep = ON_BrepSphere(sphere);
    int ret = (brep && mk_brep(wdbp, name, (void *)brep) == 0);
    delete brep;
    return ret;
}

static int
make_empty_brep(struct rt_wdb *wdbp, const char *name)
{
    ON_Brep *brep = ON_Brep::New();
    int ret = (brep && mk_brep(wdbp, name, (void *)brep) == 0);
    delete brep;
    return ret;
}

static int
make_bspline_surface(struct rt_wdb *wdbp, const char *name)
{
    struct face_g_snurb *srf = nmg_nurb_new_snurb(
				   2, 2,
				   5, 5,
				   3, 3,
				   RT_NURB_MAKE_PT_TYPE(3, RT_NURB_PT_XYZ, RT_NURB_PT_NONRAT));
    if (!srf)
	return 0;

    srf->u.knots[0] = 0.0;
    srf->u.knots[1] = 0.0;
    srf->u.knots[2] = 1.0;
    srf->u.knots[3] = 2.0;
    srf->u.knots[4] = 2.0;

    srf->v.knots[0] = 0.0;
    srf->v.knots[1] = 0.0;
    srf->v.knots[2] = 1.0;
    srf->v.knots[3] = 2.0;
    srf->v.knots[4] = 2.0;

    fastf_t *cp = srf->ctl_points;
    VSET(cp +  0, 270.0, 20.0, 0.0);
    VSET(cp +  3, 275.0, 20.0, 0.0);
    VSET(cp +  6, 280.0, 20.0, 0.0);
    VSET(cp +  9, 270.0, 25.0, 0.0);
    VSET(cp + 12, 275.0, 25.0, 2.0);
    VSET(cp + 15, 280.0, 25.0, 0.0);
    VSET(cp + 18, 270.0, 30.0, 0.0);
    VSET(cp + 21, 275.0, 30.0, 0.0);
    VSET(cp + 24, 280.0, 30.0, 0.0);

    struct face_g_snurb **surfs = (struct face_g_snurb **)bu_calloc(2,
				  sizeof(struct face_g_snurb *), "bspline surfaces");
    surfs[0] = srf;
    surfs[1] = NULL;

    return mk_bspline(wdbp, name, surfs) == 0;
}

static int
make_pnts_attribute_variant(struct rt_wdb *wdbp,
			    const char *name,
			    rt_pnt_type point_type,
			    double defaultScale,
			    const fastf_t vertex[3],
			    const unsigned char *color,
			    const fastf_t *scale,
			    const fastf_t *normal)
{
    fastf_t vertices[3] = {
	vertex[X], vertex[Y], vertex[Z]
    };
    unsigned char colors[3] = {0, 0, 0};
    fastf_t scales[1] = {0.0};
    fastf_t normals[3] = {0.0, 0.0, 1.0};

    if (color) {
	colors[0] = color[0];
	colors[1] = color[1];
	colors[2] = color[2];
    }
    if (scale)
	scales[0] = *scale;
    if (normal) {
	normals[X] = normal[X];
	normals[Y] = normal[Y];
	normals[Z] = normal[Z];
    }

    return mk_pnts(wdbp, name, point_type, defaultScale, 1, vertices,
		   color ? colors : NULL,
		   scale ? scales : NULL,
		   normal ? normals : NULL) == 0;
}

static int
write_test_db(char *dbpath, size_t dbpath_len)
{
    FILE *fp = bu_temp_file(dbpath, dbpath_len);
    if (!fp)
	return 0;
    fclose(fp);

    struct rt_wdb *wdbp = wdb_fopen(dbpath);
    if (!wdbp)
	return 0;

    point_t min = {-2.0, -3.0, -4.0};
    point_t max = { 3.0,  4.0,  5.0};
    if (mk_rpp(wdbp, "box.s", min, max) != 0) {
	wdb_close(wdbp);
	return 0;
    }

    point_t sph_center = {0.0, 0.0, 0.0};
    if (mk_sph(wdbp, "ball.s", sph_center, 2.0) != 0) {
	wdb_close(wdbp);
	return 0;
    }

    point_t ell_center = {8.0, 0.0, 0.0};
    vect_t ell_a = {2.0, 0.0, 0.0};
    vect_t ell_b = {0.0, 1.0, 0.0};
    vect_t ell_c = {0.0, 0.0, 3.0};
    if (mk_ell(wdbp, "ell.s", ell_center, ell_a, ell_b, ell_c) != 0) {
	wdb_close(wdbp);
	return 0;
    }

    point_t tgc_base = {0.0, 8.0, 0.0};
    vect_t tgc_height = {0.0, 0.0, 4.0};
    vect_t tgc_a = {1.5, 0.0, 0.0};
    vect_t tgc_b = {0.0, 1.0, 0.0};
    vect_t tgc_c = {0.75, 0.0, 0.0};
    vect_t tgc_d = {0.0, 0.5, 0.0};
    if (mk_tgc(wdbp, "tgc.s", tgc_base, tgc_height, tgc_a, tgc_b, tgc_c, tgc_d) != 0) {
	wdb_close(wdbp);
	return 0;
    }

    point_t tor_center = {16.0, 0.0, 0.0};
    vect_t tor_norm = {0.0, 0.0, 1.0};
    if (mk_tor(wdbp, "tor.s", tor_center, tor_norm, 3.0, 0.75) != 0) {
	wdb_close(wdbp);
	return 0;
    }

    point_t rpc_V  = {0.0, 20.0, 0.0};
    vect_t  rpc_H  = {0.0, 0.0, 10.0};
    vect_t  rpc_B  = {5.0, 0.0, 0.0};
    if (mk_rpc(wdbp, "rpc.s", rpc_V, rpc_H, rpc_B, 4.0) != 0) {
	wdb_close(wdbp);
	return 0;
    }

    point_t rhc_V  = {20.0, 20.0, 0.0};
    vect_t  rhc_H  = {0.0, 0.0, 10.0};
    vect_t  rhc_B  = {5.0, 0.0, 0.0};
    if (mk_rhc(wdbp, "rhc.s", rhc_V, rhc_H, rhc_B, 4.0, 2.0) != 0) {
	wdb_close(wdbp);
	return 0;
    }

    point_t epa_V  = {40.0, 20.0, 0.0};
    vect_t  epa_H  = {0.0, 0.0, 10.0};
    vect_t  epa_A  = {1.0, 0.0, 0.0};
    if (mk_epa(wdbp, "epa.s", epa_V, epa_H, epa_A, 5.0, 4.0) != 0) {
	wdb_close(wdbp);
	return 0;
    }

    point_t ehy_V  = {60.0, 20.0, 0.0};
    vect_t  ehy_H  = {0.0, 0.0, 10.0};
    vect_t  ehy_A  = {1.0, 0.0, 0.0};
    if (mk_ehy(wdbp, "ehy.s", ehy_V, ehy_H, ehy_A, 4.0, 2.0, 1.0) != 0) {
	wdb_close(wdbp);
	return 0;
    }

    point_t eto_V  = {0.0, 40.0, 0.0};
    vect_t  eto_N  = {0.0, 0.0, 1.0};
    vect_t  eto_C  = {8.0, 0.0, 2.0};
    if (mk_eto(wdbp, "eto.s", eto_V, eto_N, eto_C, 12.0, 3.0) != 0) {
	wdb_close(wdbp);
	return 0;
    }

    point_t hyp_V  = {20.0, 40.0, 0.0};
    vect_t  hyp_H  = {0.0, 0.0, 10.0};
    vect_t  hyp_A  = {5.0, 0.0, 0.0};
    if (mk_hyp(wdbp, "hyp.s", hyp_V, hyp_H, hyp_A, 4.0, 0.4) != 0) {
	wdb_close(wdbp);
	return 0;
    }

    point_t part_V  = {40.0, 40.0, 0.0};
    vect_t  part_H  = {0.0, 0.0, 8.0};
    if (mk_particle(wdbp, "part.s", part_V, part_H, 5.0, 3.0) != 0) {
	wdb_close(wdbp);
	return 0;
    }

    point_t cline_V = {80.0, 40.0, 0.0};
    vect_t cline_H = {0.0, 0.0, 15.0};
    if (mk_cline(wdbp, "cline.s", cline_V, cline_H, 2.0, 0.2) != 0) {
	wdb_close(wdbp);
	return 0;
    }

    point_t hrt_V = {100.0, 20.0, 0.0};
    vect_t hrt_X = {4.0, 0.0, 0.0};
    vect_t hrt_Y = {0.0, 5.0, 0.0};
    vect_t hrt_Z = {0.0, 0.0, 6.0};
    if (mk_hrt(wdbp, "hrt.s", hrt_V, hrt_X, hrt_Y, hrt_Z, 2.0) != 0) {
	wdb_close(wdbp);
	return 0;
    }

    struct bu_list pipe_head;
    mk_pipe_init(&pipe_head);
    point_t pp0 = {100.0, 40.0, 0.0};
    point_t pp1 = {100.0, 40.0, 10.0};
    point_t pp2 = {108.0, 40.0, 16.0};
    mk_add_pipe_pnt(&pipe_head, pp0, 4.0, 2.0, 5.0);
    mk_add_pipe_pnt(&pipe_head, pp1, 4.0, 2.0, 5.0);
    mk_add_pipe_pnt(&pipe_head, pp2, 4.0, 2.0, 5.0);
    if (mk_pipe(wdbp, "pipe.s", &pipe_head) != 0) {
	mk_pipe_free(&pipe_head);
	wdb_close(wdbp);
	return 0;
    }
    mk_pipe_free(&pipe_head);

    plane_t arbn_eqn[6];
    VSET(arbn_eqn[0], 1.0, 0.0, 0.0);
    arbn_eqn[0][W] = 125.0;
    VSET(arbn_eqn[1], -1.0, 0.0, 0.0);
    arbn_eqn[1][W] = -115.0;
    VSET(arbn_eqn[2], 0.0, 1.0, 0.0);
    arbn_eqn[2][W] = 45.0;
    VSET(arbn_eqn[3], 0.0, -1.0, 0.0);
    arbn_eqn[3][W] = -35.0;
    VSET(arbn_eqn[4], 0.0, 0.0, 1.0);
    arbn_eqn[4][W] = 10.0;
    VSET(arbn_eqn[5], 0.0, 0.0, -1.0);
    arbn_eqn[5][W] = 0.0;
    if (mk_arbn(wdbp, "arbn.s", 6, (const plane_t *)arbn_eqn) != 0) {
	wdb_close(wdbp);
	return 0;
    }

    if (!make_ars_cylinder(wdbp, "ars.s")) {
	wdb_close(wdbp);
	return 0;
    }

    if (!make_nmg_tet(wdbp, "nmg.s")) {
	wdb_close(wdbp);
	return 0;
    }

    if (!make_rect_sketch(wdbp, "rect.sketch")) {
	wdb_close(wdbp);
	return 0;
    }

    point_t extrude_V = {140.0, 20.0, 0.0};
    vect_t extrude_H = {0.0, 0.0, 6.0};
    vect_t extrude_U = {1.0, 0.0, 0.0};
    vect_t extrude_Vvec = {0.0, 1.0, 0.0};
    if (mk_extrusion(wdbp, "extrude.s", "rect.sketch", extrude_V,
		     extrude_H, extrude_U, extrude_Vvec, 0) != 0) {
	wdb_close(wdbp);
	return 0;
    }

    if (!make_revolve_rect(wdbp, "revolve.s", "rect.sketch")) {
	wdb_close(wdbp);
	return 0;
    }

    if (!make_superell_primitive(wdbp, "superell.s")) {
	wdb_close(wdbp);
	return 0;
    }

    fastf_t metaball_p0[5] = {170.0, 20.0, 0.0, 2.0, 1.0};
    fastf_t metaball_p1[5] = {176.0, 20.0, 0.0, 2.0, 1.0};
    const fastf_t *metaball_points[5] = {
	metaball_p0, metaball_p1, NULL, NULL, NULL
    };
    if (mk_metaball(wdbp, "metaball.s", 2, METABALL_ISOPOTENTIAL,
		    1.0, metaball_points) != 0) {
	wdb_close(wdbp);
	return 0;
    }

    unsigned short dsp_data[9] = {
	0, 50, 0,
	50, 100, 50,
	0, 50, 0
    };
    if (mk_binunif(wdbp, "dsp.data", dsp_data,
		   WDB_BINUNIF_UINT16, 9) != 0) {
	wdb_close(wdbp);
	return 0;
    }
    mat_t dsp_mat;
    MAT_IDN(dsp_mat);
    MAT_DELTAS(dsp_mat, 220.0, 20.0, 0.0);
    if (mk_dsp_obj(wdbp, "dsp.s", "dsp.data", 3, 3, dsp_mat) != 0) {
	wdb_close(wdbp);
	return 0;
    }

    unsigned char ebm_data[16] = {
	0, 0, 0, 0,
	0, 1, 1, 0,
	0, 1, 1, 0,
	0, 0, 0, 0
    };
    if (mk_binunif(wdbp, "ebm.data", ebm_data,
		   WDB_BINUNIF_UINT8, 16) != 0) {
	wdb_close(wdbp);
	return 0;
    }
    mat_t ebm_mat;
    MAT_IDN(ebm_mat);
    MAT_DELTAS(ebm_mat, 230.0, 20.0, 0.0);
    if (mk_ebm_obj(wdbp, "ebm.s", "ebm.data", 4, 4, 5.0,
		   ebm_mat) != 0) {
	wdb_close(wdbp);
	return 0;
    }

    unsigned char vol_data[8] = {
	0, 0,
	0, 0,
	0, 1,
	0, 0
    };
    if (mk_binunif(wdbp, "vol.data", vol_data,
		   WDB_BINUNIF_UINT8, 8) != 0) {
	wdb_close(wdbp);
	return 0;
    }
    vect_t vol_cellsize = {2.0, 2.0, 2.0};
    mat_t vol_mat;
    MAT_IDN(vol_mat);
    MAT_DELTAS(vol_mat, 240.0, 20.0, 0.0);
    if (mk_vol(wdbp, "vol.s", RT_VOL_SRC_OBJ, "vol.data",
	       2, 2, 2, 1, 255, vol_cellsize, vol_mat) != 0) {
	wdb_close(wdbp);
	return 0;
    }

    if (!make_brep_sphere(wdbp, "brep.s")) {
	wdb_close(wdbp);
	return 0;
    }
    struct wmember brepAssembly;
    BU_LIST_INIT(&brepAssembly.l);
    if (!mk_addmember("brep.s", &brepAssembly.l, NULL, WMOP_UNION) ||
	mk_lcomb(wdbp, "brep_assembly.c", &brepAssembly, 0, NULL, NULL,
	    NULL, 0) != 0) {
	wdb_close(wdbp);
	return 0;
    }
    if (!make_empty_brep(wdbp, "empty.brep")) {
	wdb_close(wdbp);
	return 0;
    }
    if (!make_bspline_surface(wdbp, "bspline.s")) {
	wdb_close(wdbp);
	return 0;
    }

    char binunif_data[4] = {1, 2, 3, 4};
    if (mk_binunif(wdbp, "payload.binunif", binunif_data,
		   WDB_BINUNIF_INT8, 4) != 0) {
	wdb_close(wdbp);
	return 0;
    }

    if (!make_constraint_object(wdbp, "constraint.meta")) {
	wdb_close(wdbp);
	return 0;
    }

    struct bu_attribute_value_set physicalProperties;
    struct bu_attribute_value_set mechanicalProperties;
    struct bu_attribute_value_set opticalProperties;
    struct bu_attribute_value_set thermalProperties;
    bu_avs_init_empty(&physicalProperties);
    bu_avs_init_empty(&mechanicalProperties);
    bu_avs_init_empty(&opticalProperties);
    bu_avs_init_empty(&thermalProperties);
    bu_avs_add(&physicalProperties, "density", "1.0");
    if (mk_material(wdbp, "material.meta", "obol-test-material", "",
		    "test", &physicalProperties, &mechanicalProperties,
		    &opticalProperties, &thermalProperties) != 0) {
	bu_avs_free(&physicalProperties);
	bu_avs_free(&mechanicalProperties);
	bu_avs_free(&opticalProperties);
	bu_avs_free(&thermalProperties);
	wdb_close(wdbp);
	return 0;
    }
    bu_avs_free(&physicalProperties);
    bu_avs_free(&mechanicalProperties);
    bu_avs_free(&opticalProperties);
    bu_avs_free(&thermalProperties);

    if (!make_script_object(wdbp, "script.meta")) {
	wdb_close(wdbp);
	return 0;
    }

    fastf_t pnts_vertices[6] = {
	180.0, 40.0, 0.0,
	185.0, 42.0, 1.0
    };
    if (mk_pnts(wdbp, "pnts.s", RT_PNT_TYPE_PNT, 0.0, 2,
		pnts_vertices, NULL, NULL, NULL) != 0) {
	wdb_close(wdbp);
	return 0;
    }
    fastf_t pnts_attr_vertices[6] = {
	188.0, 46.0, 2.0,
	191.0, 49.0, 3.0
    };
    unsigned char pnts_attr_colors[6] = {
	255, 64, 32,
	16, 160, 255
    };
    fastf_t pnts_attr_scales[2] = {
	1.25, 2.5
    };
    fastf_t pnts_attr_normals[6] = {
	0.0, 0.0, 1.0,
	0.0, 0.6, 0.8
    };
    if (mk_pnts(wdbp, "pnts_attr.s", RT_PNT_TYPE_COL_SCA_NRM,
		0.0, 2, pnts_attr_vertices, pnts_attr_colors,
		pnts_attr_scales, pnts_attr_normals) != 0) {
	wdb_close(wdbp);
	return 0;
    }
    fastf_t pnts_col_vertex[3] = {194.0, 46.0, 2.0};
    unsigned char pnts_col_color[3] = {128, 64, 32};
    if (!make_pnts_attribute_variant(wdbp, "pnts_col.s",
				     RT_PNT_TYPE_COL, 0.0, pnts_col_vertex, pnts_col_color,
				     NULL, NULL)) {
	wdb_close(wdbp);
	return 0;
    }
    fastf_t pnts_sca_vertex[3] = {197.0, 46.0, 2.0};
    fastf_t pnts_sca_scale = 1.75;
    if (!make_pnts_attribute_variant(wdbp, "pnts_sca.s",
				     RT_PNT_TYPE_SCA, 0.0, pnts_sca_vertex, NULL,
				     &pnts_sca_scale, NULL)) {
	wdb_close(wdbp);
	return 0;
    }
    fastf_t pnts_nrm_vertex[3] = {200.0, 46.0, 2.0};
    fastf_t pnts_nrm_normal[3] = {0.0, 0.0, -1.0};
    if (!make_pnts_attribute_variant(wdbp, "pnts_nrm.s",
				     RT_PNT_TYPE_NRM, 0.0, pnts_nrm_vertex, NULL,
				     NULL, pnts_nrm_normal)) {
	wdb_close(wdbp);
	return 0;
    }
    fastf_t pnts_col_sca_vertex[3] = {203.0, 46.0, 2.0};
    unsigned char pnts_col_sca_color[3] = {32, 192, 96};
    fastf_t pnts_col_sca_scale = 2.25;
    if (!make_pnts_attribute_variant(wdbp, "pnts_col_sca.s",
				     RT_PNT_TYPE_COL_SCA, 0.0, pnts_col_sca_vertex,
				     pnts_col_sca_color, &pnts_col_sca_scale, NULL)) {
	wdb_close(wdbp);
	return 0;
    }
    fastf_t pnts_col_nrm_vertex[3] = {206.0, 46.0, 2.0};
    unsigned char pnts_col_nrm_color[3] = {32, 96, 224};
    fastf_t pnts_col_nrm_normal[3] = {1.0, 0.0, 0.0};
    if (!make_pnts_attribute_variant(wdbp, "pnts_col_nrm.s",
				     RT_PNT_TYPE_COL_NRM, 0.0, pnts_col_nrm_vertex,
				     pnts_col_nrm_color, NULL, pnts_col_nrm_normal)) {
	wdb_close(wdbp);
	return 0;
    }
    fastf_t pnts_sca_nrm_vertex[3] = {209.0, 46.0, 2.0};
    fastf_t pnts_sca_nrm_scale = 3.0;
    fastf_t pnts_sca_nrm_normal[3] = {0.0, -1.0, 0.0};
    if (!make_pnts_attribute_variant(wdbp, "pnts_sca_nrm.s",
				     RT_PNT_TYPE_SCA_NRM, 0.0, pnts_sca_nrm_vertex,
				     NULL, &pnts_sca_nrm_scale, pnts_sca_nrm_normal)) {
	wdb_close(wdbp);
	return 0;
    }
    fastf_t pnts_global_scale_vertex[3] = {212.0, 46.0, 2.0};
    unsigned char pnts_global_scale_color[3] = {240, 208, 32};
    fastf_t pnts_global_scale_normal[3] = {0.0, 0.0, 1.0};
    if (!make_pnts_attribute_variant(wdbp, "pnts_global_scale.s",
				     RT_PNT_TYPE_COL_NRM, 1.5, pnts_global_scale_vertex,
				     pnts_global_scale_color, NULL, pnts_global_scale_normal)) {
	wdb_close(wdbp);
	return 0;
    }
    fastf_t pnts_sca_precedence_vertex[3] = {215.0, 46.0, 2.0};
    fastf_t pnts_sca_precedence_scale = 0.5;
    if (!make_pnts_attribute_variant(wdbp, "pnts_sca_precedence.s",
				     RT_PNT_TYPE_SCA, 5.0, pnts_sca_precedence_vertex,
				     NULL, &pnts_sca_precedence_scale, NULL)) {
	wdb_close(wdbp);
	return 0;
    }

    if (!make_line_annot(wdbp, "annot.s") ||
	!make_line_annot(wdbp, "annot-width.s", {4.5, 0.0, 2.25}) ||
	!make_line_annot(wdbp, "annot-style.s", {1.0, 2.0, 1.0},
	    {RT_ANNOT_LINE_DOTTED, RT_ANNOT_LINE_CENTER,
	     RT_ANNOT_LINE_CONTINUOUS},
	    {{{255, 0, 0, 255}}, {{0, 255, 0, 192}},
	     {{0, 0, 255, 255}}}) ||
	!make_fill_annot(wdbp, "annot-fill.s") ||
	!make_fill_annot(wdbp, "annot-fill-mixed.s", true) ||
	!make_fill_annot(wdbp, "annot-fill-color.s", false, true) ||
	!make_fill_annot(wdbp, "annot-fill-mask.s", false, false, true)) {
	wdb_close(wdbp);
	return 0;
    }

    if (!make_datum_object(wdbp, "datum.s")) {
	wdb_close(wdbp);
	return 0;
    }

    if (!make_joint_object(wdbp, "joint.s")) {
	wdb_close(wdbp);
	return 0;
    }

    vect_t half_norm = {0.0, 0.0, 1.0};
    if (mk_half(wdbp, "half.s", half_norm, 210.0) != 0) {
	wdb_close(wdbp);
	return 0;
    }

    if (mk_submodel(wdbp, "submodel.s", NULL, "box.s", 0) != 0) {
	wdb_close(wdbp);
	return 0;
    }

    fastf_t bot_vertices[12] = {
	0.0, 0.0, 0.0,
	2.0, 0.0, 0.0,
	0.0, 2.0, 0.0,
	0.0, 0.0, 2.0
    };
    int bot_faces[12] = {
	0, 1, 2,
	0, 3, 1,
	1, 3, 2,
	2, 3, 0
    };
    if (mk_bot(wdbp, "tet.bot", RT_BOT_SOLID, RT_BOT_UNORIENTED, 0,
	       4, 4, bot_vertices, bot_faces, NULL, NULL) != 0) {
	wdb_close(wdbp);
	return 0;
    }

    /* Two separately stored BoTs with one baked rigid transform.  Their
     * compact shaded realization should share one immutable PartGeometry. */
    fastf_t pca_bot_a_vertices[12] = {
	0.0, 0.0, 0.0,
	4.0, 0.0, 0.0,
	0.0, 2.0, 0.0,
	0.0, 0.0, 1.0
    };
    fastf_t pca_bot_b_vertices[12] = {
	50.0, -10.0, 3.0,
	50.0, -6.0, 3.0,
	48.0, -10.0, 3.0,
	50.0, -10.0, 4.0
    };
    if (mk_bot(wdbp, "pca_a.bot", RT_BOT_SOLID, RT_BOT_CCW, 0,
	       4, 4, pca_bot_a_vertices, bot_faces, NULL, NULL) != 0 ||
	mk_bot(wdbp, "pca_b.bot", RT_BOT_SOLID, RT_BOT_CCW, 0,
	       4, 4, pca_bot_b_vertices, bot_faces, NULL, NULL) != 0) {
	wdb_close(wdbp);
	return 0;
	}
    struct wmember pcaPair;
    BU_LIST_INIT(&pcaPair.l);
    if (!mk_addmember("pca_a.bot", &pcaPair.l, NULL, WMOP_UNION) ||
	!mk_addmember("pca_b.bot", &pcaPair.l, NULL, WMOP_UNION) ||
	mk_lcomb(wdbp, "pca_pair.c", &pcaPair, 0, NULL, NULL, NULL, 0) != 0) {
	wdb_close(wdbp);
	return 0;
    }

    struct wmember left;
    BU_LIST_INIT(&left.l);
    mat_t left_mat;
    MAT_IDN(left_mat);
    MAT_DELTAS(left_mat, 10.0, 0.0, 0.0);
    unsigned char left_rgb[3] = {230, 26, 51};
    if (!mk_addmember("box.s", &left.l, left_mat, WMOP_UNION) ||
	mk_lrcomb(wdbp, "left.c", &left, 1, "plastic", "di=.8 sp=.2",
		  left_rgb, 101, 7, 42, 9, 0) != 0) {
	wdb_close(wdbp);
	return 0;
    }

    struct wmember right;
    BU_LIST_INIT(&right.l);
    mat_t right_mat;
    MAT_IDN(right_mat);
    MAT_DELTAS(right_mat, 30.0, 0.0, 0.0);
    unsigned char right_rgb[3] = {26, 77, 204};
    if (!mk_addmember("box.s", &right.l, right_mat, WMOP_UNION) ||
	mk_lrcomb(wdbp, "right.c", &right, 1, "plastic", "di=.5 sp=.1",
		  right_rgb, 102, 8, 43, 10, 0) != 0) {
	wdb_close(wdbp);
	return 0;
    }

    struct wmember assembly;
    BU_LIST_INIT(&assembly.l);
    if (!mk_addmember("left.c", &assembly.l, NULL, WMOP_UNION) ||
	!mk_addmember("right.c", &assembly.l, NULL, WMOP_UNION) ||
	mk_lcomb(wdbp, "assembly.c", &assembly, 0, NULL, NULL, NULL, 0) != 0) {
	wdb_close(wdbp);
	return 0;
    }

    /* A valid drawable member beside an empty subtree models real databases
     * whose evaluated CSG bound is unavailable even though their retained
     * presentation has an exact, useful extent. */
    struct wmember emptyAssembly;
    BU_LIST_INIT(&emptyAssembly.l);
    if (mk_lcomb(wdbp, "empty.c", &emptyAssembly, 0, NULL, NULL, NULL, 0) != 0) {
	wdb_close(wdbp);
	return 0;
    }
    struct wmember partialAssembly;
    BU_LIST_INIT(&partialAssembly.l);
    if (!mk_addmember("box.s", &partialAssembly.l, NULL, WMOP_UNION) ||
	!mk_addmember("empty.c", &partialAssembly.l, NULL, WMOP_UNION) ||
	mk_lcomb(wdbp, "partial_assembly.c", &partialAssembly, 0, NULL,
	    NULL, NULL, 0) != 0) {
	wdb_close(wdbp);
	return 0;
    }

    /* Exercise the compact registry with many occurrences of one shared part.
     * Distinct member transforms must remain independently addressable. */
    struct wmember largeAssembly;
    BU_LIST_INIT(&largeAssembly.l);
    for (int y = 0; y < 32; y++) {
	for (int x = 0; x < 32; x++) {
	    if (x == 31 && y == 31)
		continue;
	    mat_t member_mat;
	    MAT_IDN(member_mat);
	    MAT_DELTAS(member_mat, 10.0 * x, 10.0 * y, 0.0);
	    if (!mk_addmember("box.s", &largeAssembly.l, member_mat,
		    WMOP_UNION)) {
		wdb_close(wdbp);
		return 0;
	    }
	}
    }
    mat_t marker_mat;
    MAT_IDN(marker_mat);
    MAT_DELTAS(marker_mat, 310.0, 310.0, 0.0);
    if (!mk_addmember("ball.s", &largeAssembly.l, marker_mat,
	    WMOP_UNION)) {
	wdb_close(wdbp);
	return 0;
    }
    if (mk_lcomb(wdbp, "large_assembly.c", &largeAssembly, 0, NULL,
	NULL, NULL, 0) != 0) {
	wdb_close(wdbp);
	return 0;
    }

    wdb_close(wdbp);
    return 1;
}

static int
write_hf_v4_test_db(char *dbpath,
		    size_t dbpath_len,
		    char *datapath,
		    size_t datapath_len)
{
    FILE *datafp = bu_temp_file(datapath, datapath_len);
    if (!datafp)
	return 0;

    unsigned short hf_data[9] = {
	0, 10, 0,
	10, 30, 10,
	0, 10, 0
    };
    int data_ok = (fwrite(hf_data, sizeof(hf_data[0]), 9, datafp) == 9);
    fclose(datafp);
    if (!data_ok) {
	bu_file_delete(datapath);
	return 0;
    }

    FILE *fp = bu_temp_file(dbpath, dbpath_len);
    if (!fp) {
	bu_file_delete(datapath);
	return 0;
    }
    fclose(fp);

    struct rt_wdb *wdbp = wdb_fopen_v(dbpath, 4);
    if (!wdbp) {
	bu_file_delete(datapath);
	return 0;
    }

    if (!make_hf_object(wdbp, "hf.s", datapath)) {
	wdb_close(wdbp);
	bu_file_delete(datapath);
	return 0;
    }

    wdb_close(wdbp);
    return 1;
}

static int
write_poly_v4_test_db(char *dbpath, size_t dbpath_len)
{
    FILE *fp = bu_temp_file(dbpath, dbpath_len);
    if (!fp)
	return 0;
    fclose(fp);

    struct rt_wdb *wdbp = wdb_fopen_v(dbpath, 4);
    if (!wdbp)
	return 0;

    if (!make_poly_tet(wdbp, "poly.s")) {
	wdb_close(wdbp);
	return 0;
    }

    wdb_close(wdbp);
    return 1;
}

static int
open_database(const char *dbpath, struct db_i **dbipp)
{
    struct db_i *dbip = db_open(dbpath, DB_OPEN_READONLY);
    if (!dbip)
	return 0;
    if (db_dirbuild(dbip) < 0) {
	db_close(dbip);
	return 0;
    }
    *dbipp = dbip;
    return 1;
}

static int
exercise_required_hierarchy_model(const char *model_file,
				  const char *root_name,
				  int min_wire_shapes,
				  int min_wire_segments,
				  int min_mesh_shapes,
				  int min_mesh_triangles,
				  const SbViewportRegion &viewport)
{
    PrototypeTiming timing;

    char dbpath[MAXPATHLEN] = {0};
    const char *brlcadRoot = getenv("BRLCAD_ROOT");
    if (brlcadRoot) {
	snprintf(dbpath, MAXPATHLEN, "%s/share/db/%s", brlcadRoot, model_file);
    }
    if (!dbpath[0] || !bu_file_exists(dbpath, NULL)) {
	snprintf(dbpath, MAXPATHLEN, "build/share/db/%s", model_file);
    }
    if (!bu_file_exists(dbpath, NULL)) {
	snprintf(dbpath, MAXPATHLEN, "share/db/%s", model_file);
    }
    if (!bu_file_exists(dbpath, NULL)) {
	fprintf(stderr, "required Obol hierarchy model is missing: %s\n", dbpath);
	return 0;
    }

    struct db_i *dbip = NULL;
    if (!open_database(dbpath, &dbip)) {
	fprintf(stderr, "failed to open required Obol hierarchy model: %s\n", dbpath);
	return 0;
    }
    prototype_timing_checkpoint(timing, model_file, "open");

    SoSeparator *root = new SoSeparator;
    root->ref();

    SoBRLDatabaseSource *source = new SoBRLDatabaseSource;
    source->setDatabase(dbip);
    source->path = root_name;
    source->sourceRevision = 101;
    root->addChild(source);

    SoBRLRealizeAction hierarchyRealize;
    hierarchyRealize.apply(root);
    if (hierarchyRealize.getRealizedSourceCount() != 1 ||
	source->realizationStatus.getValue() != SoBRLDatabaseSource::REALIZED) {
	fprintf(stderr, "%s wire hierarchy realization failed: %s\n",
		model_file,
		hierarchyRealize.getDiagnostics().getLength() > 0 ?
		hierarchyRealize.getDiagnostics().getString() :
		source->realizationDiagnostic.getValue().getString());
	root->unref();
	db_close(dbip);
	return 0;
    }
    prototype_timing_checkpoint(timing, model_file, "wire realize");
    SoGetBoundingBoxAction hierarchyBBoxAction(viewport);
    hierarchyBBoxAction.apply(root);
    SbBox3f bbox = hierarchyBBoxAction.getBoundingBox();
    if (bbox.isEmpty()) {
	fprintf(stderr, "%s wire hierarchy produced an empty bounding box\n", model_file);
	root->unref();
	db_close(dbip);
	return 0;
    }

    SoBRLExportAction hierarchyExport;
    hierarchyExport.setRecordStorageEnabled(FALSE);
    hierarchyExport.apply(root);
    if (hierarchyExport.getLineCount() < min_wire_segments ||
	hierarchyExport.getBounds().isEmpty()) {
	fprintf(stderr, "%s wire hierarchy export did not match realized line geometry\n",
		model_file);
	root->unref();
	db_close(dbip);
	return 0;
    }
    prototype_timing_checkpoint(timing, model_file, "wire export");
    int wireSegmentCount = hierarchyExport.getLineCount();

    SoBRLMeasureAction hierarchyWireMeasure;
    hierarchyWireMeasure.setAngleComputationEnabled(FALSE);
    hierarchyWireMeasure.apply(root);
    if (!hierarchyWireMeasure.hasSegments() ||
	hierarchyWireMeasure.getShapeCount() < min_wire_shapes ||
	hierarchyWireMeasure.getSegmentCount() != wireSegmentCount) {
	fprintf(stderr, "%s wire measure did not report hierarchy line metrics\n",
		model_file);
	root->unref();
	db_close(dbip);
	return 0;
    }
    prototype_timing_checkpoint(timing, model_file, "wire measure");

    if (min_mesh_shapes > 0 || min_mesh_triangles > 0) {
	source->drawMode = SoBRLDatabaseSource::SHADED;
	source->sourceRevision = 102;
	source->tessellationRelTol = 0.2f;
	if (!source->needsRealization()) {
	    fprintf(stderr, "%s shaded mode change did not invalidate realization\n",
		    model_file);
	    root->unref();
	    db_close(dbip);
	    return 0;
	}

	SoBRLRealizeAction hierarchyMeshRealize;
	hierarchyMeshRealize.apply(root);
	if (hierarchyMeshRealize.getRealizedSourceCount() != 1 ||
	    source->realizationStatus.getValue() != SoBRLDatabaseSource::REALIZED) {
	    fprintf(stderr, "%s shaded hierarchy realization failed: %s\n",
		    model_file,
		    hierarchyMeshRealize.getDiagnostics().getLength() > 0 ?
		    hierarchyMeshRealize.getDiagnostics().getString() :
		    source->realizationDiagnostic.getValue().getString());
	    root->unref();
	    db_close(dbip);
	    return 0;
	}
	prototype_timing_checkpoint(timing, model_file, "shaded realize");

	SoBRLExportAction hierarchyMeshExport;
	hierarchyMeshExport.setRecordStorageEnabled(FALSE);
	hierarchyMeshExport.apply(root);
	if (hierarchyMeshExport.getLineCount() != 0 ||
	    hierarchyMeshExport.getTriangleCount() < min_mesh_triangles ||
	    hierarchyMeshExport.getBounds().isEmpty()) {
	    fprintf(stderr, "%s shaded export did not match realized mesh geometry\n",
		    model_file);
	    root->unref();
	    db_close(dbip);
	    return 0;
	}
	prototype_timing_checkpoint(timing, model_file, "shaded export");
	int hierarchyTriangleCount = hierarchyMeshExport.getTriangleCount();

	SoBRLMeasureAction hierarchyMeshMeasure;
	hierarchyMeshMeasure.apply(root);
	if (!hierarchyMeshMeasure.hasFaces() ||
	    hierarchyMeshMeasure.getShapeCount() < min_mesh_shapes ||
	    hierarchyMeshMeasure.getTriangleCount() != hierarchyTriangleCount ||
	    hierarchyMeshMeasure.getSurfaceArea() <= 0.0f) {
	    fprintf(stderr, "%s shaded measure did not report mesh face metrics\n",
		    model_file);
	    root->unref();
	    db_close(dbip);
	    return 0;
	}
	prototype_timing_checkpoint(timing, model_file, "shaded measure");
    }

    root->unref();
    db_close(dbip);
    prototype_timing_checkpoint(timing, model_file, "cleanup");
    return 1;
}

static int
exercise_generated_primitive(struct db_i *dbip,
			     const char *name,
			     int min_wire_segments,
			     int min_mesh_triangles,
			     const SbViewportRegion &viewport,
			     float shaded_rel_tol = 0.15f)
{
    if (!dbip || !name)
	return 0;

    SbString fullPath;
    fullPath.sprintf("/%s", name);

    SoSeparator *root = new SoSeparator;
    root->ref();

    SoBRLDatabaseSource *source = new SoBRLDatabaseSource;
    source->setDatabase(dbip);
    source->path = name;
    source->sourceRevision = 201;
    root->addChild(source);

    SoBRLRealizeAction wireRealize;
    wireRealize.apply(root);
    if (wireRealize.getRealizedSourceCount() != 1 ||
	source->realizationStatus.getValue() != SoBRLDatabaseSource::REALIZED) {
	fprintf(stderr, "%s wire realization failed: %s\n",
		name,
		wireRealize.getDiagnostics().getLength() > 0 ?
		wireRealize.getDiagnostics().getString() :
		source->realizationDiagnostic.getValue().getString());
	root->unref();
	return 0;
    }

    BObolRealizedShapeSummary wireSummary;
    if (!source->hasRealizedWireGeometry() ||
	source->getRealizedShapeCount() != 0 ||
	!source->getRealizedShapeSummary(0, wireSummary) ||
	wireSummary.segmentCount < min_wire_segments ||
	bu_strcmp(wireSummary.path.getString(), fullPath.getString()) != 0) {
	fprintf(stderr, "%s wire shape did not meet segment/path expectations\n", name);
	root->unref();
	return 0;
    }

    SoGetBoundingBoxAction wireBBoxAction(viewport);
    wireBBoxAction.apply(root);
    if (wireBBoxAction.getBoundingBox().isEmpty()) {
	fprintf(stderr, "%s wire realization produced an empty bounding box\n", name);
	root->unref();
	return 0;
    }

    SoBRLExportAction wireExport;
    wireExport.apply(root);
    if (wireExport.getLineCount() != wireSummary.segmentCount ||
	export_path_count(wireExport, fullPath.getString()) != wireSummary.segmentCount ||
	wireExport.getBounds().isEmpty()) {
	fprintf(stderr, "%s wire export did not preserve line geometry/path identity\n", name);
	root->unref();
	return 0;
    }

    SoBRLMeasureAction wireMeasure;
    wireMeasure.apply(root);
    if (!wireMeasure.hasSegments() ||
	wireMeasure.getShapeCount() != 1 ||
	wireMeasure.getSegmentCount() != wireSummary.segmentCount ||
	wireMeasure.getTotalLength() <= 0.0f ||
	wireMeasure.getBounds().isEmpty()) {
	fprintf(stderr, "%s wire measure did not report line metrics\n", name);
	root->unref();
	return 0;
    }

    if (min_mesh_triangles > 0) {
	source->drawMode = SoBRLDatabaseSource::SHADED;
	source->sourceRevision = 202;
	source->tessellationRelTol = shaded_rel_tol;
	if (!source->needsRealization()) {
	    fprintf(stderr, "%s shaded mode change did not invalidate realization\n", name);
	    root->unref();
	    return 0;
	}

	SoBRLRealizeAction meshRealize;
	meshRealize.apply(root);
	if (meshRealize.getRealizedSourceCount() != 1 ||
	    source->realizationStatus.getValue() != SoBRLDatabaseSource::REALIZED) {
	    fprintf(stderr, "%s shaded realization failed: %s\n",
		    name,
		    meshRealize.getDiagnostics().getLength() > 0 ?
		    meshRealize.getDiagnostics().getString() :
		    source->realizationDiagnostic.getValue().getString());
	    root->unref();
	    return 0;
	}
	BObolRealizedShapeSummary meshSummary;
	if (source->getRealizedShapeCount() != 0 ||
	    source->getRealizedMeshCount() != 0 ||
	    !mesh_summary_with_path(source, fullPath.getString(), meshSummary) ||
	    meshSummary.triangleCount < min_mesh_triangles) {
	    fprintf(stderr, "%s mesh did not meet triangle/path expectations\n", name);
	    root->unref();
	    return 0;
	}

	SoBRLExportAction meshExport;
	meshExport.apply(root);
	if (meshExport.getLineCount() != 0 ||
	    meshExport.getTriangleCount() != meshSummary.triangleCount ||
	    export_triangle_path_count(meshExport, fullPath.getString()) != meshSummary.triangleCount ||
	    meshExport.getBounds().isEmpty()) {
	    fprintf(stderr, "%s mesh export did not preserve triangle geometry/path identity\n", name);
	    root->unref();
	    return 0;
	}

	SoBRLMeasureAction meshMeasure;
	meshMeasure.apply(root);
	if (!meshMeasure.hasFaces() ||
	    meshMeasure.getShapeCount() != 1 ||
	    meshMeasure.getTriangleCount() != meshSummary.triangleCount ||
	    meshMeasure.getSurfaceArea() <= 0.0f ||
	    meshMeasure.getBounds().isEmpty()) {
	    fprintf(stderr, "%s mesh measure did not report face metrics\n", name);
	    root->unref();
	    return 0;
	}
    }

    root->unref();
    return 1;
}

static int
exercise_brep_lod_contract(struct db_i *dbip)
{
    if (!dbip)
	return 0;

    struct BObolMeshLodCacheStatus invalidated =
	BOBOL_MESH_LOD_CACHE_STATUS_INIT;
    (void)bobol_mesh_lod_cache_invalidate(dbip, "brep.s", &invalidated);

    SoSeparator *wireRoot = new SoSeparator;
    wireRoot->ref();
    SoBRLDatabaseSource *wireSource = new SoBRLDatabaseSource;
    wireSource->setDatabase(dbip);
    wireSource->path = "brep.s";
    wireSource->sourceRevision = 410;
    wireSource->drawMode = SoBRLDatabaseSource::WIREFRAME;
    wireSource->setRealizationViewPolicy(TRUE, TRUE, TRUE,
	100.0f, 1.0f, 512, 512, 1, 0.0f, 0.0f);
    wireRoot->addChild(wireSource);

    SoBRLRealizeAction wireRealize;
    wireRealize.apply(wireRoot);
    BObolCompactOccurrence wireOccurrence;
    bool wireValid = wireRealize.getRealizedSourceCount() == 1 &&
	wireSource->getCompactOccurrence(0, wireOccurrence) &&
	wireOccurrence.geometry && wireOccurrence.geometry->wire &&
	wireOccurrence.geometry->wire->isProgressive();
    if (wireValid) {
	const Obol::WireRep &wire = *wireOccurrence.geometry->wire;
	wireValid = wire.hasProgressiveErrorBounds();
	float previousError = std::numeric_limits<float>::infinity();
	for (uint8_t level = wire.progressiveMinimumCut;
	     wireValid && level <= wire.progressiveResidentCut; ++level) {
	    const size_t first = wire.segmentFirstAtCut(level);
	    const size_t count = wire.segmentCountAtCut(level);
	    const float error = wire.normalizedErrorAtCut(level);
	    if (first > wire.segmentCount() ||
		count > wire.segmentCount() - first ||
		error < 0.0f || error > previousError) {
		wireValid = false;
		break;
	    }
	    previousError = error;
	}
	wireValid = wireValid &&
	    wire.segmentCountAtCut(wire.progressiveResidentCut) > 0 &&
	    wire.normalizedErrorAtCut(wire.progressiveResidentCut) <=
		std::numeric_limits<float>::epsilon();

	BObolCompactLodPlanningSummary planning;
	BObolCompactResidentProgressiveSummary progressive;
	wireValid = wireValid &&
	    wireSource->getCompactLodPlanningSummary(0, planning) &&
	    planning.residentProgressiveGeometry &&
	    wireSource->hasDisplayLodTargets() &&
	    wireSource->getDisplayLodTargetCount() == 1 &&
	    wireSource->hasDisplayResidentProgressiveGeometry() &&
	    wireSource->getDisplayResidentProgressiveGeometryCount() == 1 &&
	    !wireSource->hasDisplayMeshLodRequests() &&
	    wireSource->getDisplayMeshLodRequestCount() == 0 &&
	    wireSource->getCompactResidentProgressiveSummary(0, progressive) &&
	    progressive.valid && progressive.wire &&
	    progressive.minimumCut == wire.progressiveMinimumCut &&
	    progressive.residentCut == wire.progressiveResidentCut;

	BObolViewLodState viewState;
	const uint64_t testViewRevision = 1;
	const uint64_t testPolicyRevision = 1;
	const std::vector<const BObolViewLodState::CadPayload *> noPayloads;
	SoBRLCadAssembly *assembly = wireValid ?
	    wireSource->compactViewLodAssembly(noPayloads, &viewState) : NULL;
	std::vector<Obol::InstanceId> instanceIds = assembly ?
	    assembly->instanceIds() : std::vector<Obol::InstanceId>();
	std::optional<Obol::InstanceRecord> record = instanceIds.size() == 1 ?
	    assembly->getInstanceRecord(instanceIds[0]) :
	    std::optional<Obol::InstanceRecord>();
	wireValid = wireValid && record &&
	    record->lodCut == progressive.minimumCut &&
	    viewState.residentCadProgressiveCount() == 0;
	if (wireValid) {
	    wireValid = viewState.retargetResidentCadProgressiveCut(
		wireSource, 0, planning.sourceInstanceKey,
		progressive.minimumCut, progressive.residentCut,
		testViewRevision, testPolicyRevision) &&
		viewState.residentCadProgressiveCut(wireSource, 0,
		    planning.sourceInstanceKey, planning.geometryRevision) ==
		    progressive.minimumCut &&
		viewState.residentCadProgressiveCount() == 1 &&
		viewState.minimumResidentCadProgressiveActiveCut() ==
		    progressive.minimumCut &&
		viewState.maximumResidentCadProgressiveActiveCut() ==
		    progressive.minimumCut &&
		viewState.minimumResidentCadProgressiveRequestedCut() ==
		    progressive.residentCut &&
		viewState.maximumResidentCadProgressiveRequestedCut() ==
		    progressive.residentCut &&
		wireSource->compactViewLodAssembly(noPayloads, &viewState) == assembly;
	}
	if (wireValid) {
	    SoBRLMeshLodSubmitAction submit;
	    submit.setViewLodState(&viewState);
	    submit.setRevisions(testViewRevision + 1, testPolicyRevision);
	    submit.setForcedCut(progressive.residentCut);
	    submit.apply(wireRoot);
	    wireValid = submit.getSubmittedTaskCount() == 0 &&
		submit.getUpdatedCutCount() == 1 &&
		viewState.residentCadProgressiveCut(wireSource, 0,
		    planning.sourceInstanceKey, planning.geometryRevision) ==
		    progressive.residentCut &&
		viewState.residentCadProgressiveCount() == 1 &&
		viewState.minimumResidentCadProgressiveActiveCut() ==
		    progressive.residentCut &&
		viewState.maximumResidentCadProgressiveActiveCut() ==
		    progressive.residentCut &&
		viewState.minimumResidentCadProgressiveRequestedCut() ==
		    progressive.residentCut &&
		viewState.maximumResidentCadProgressiveRequestedCut() ==
		    progressive.residentCut &&
		wireSource->compactViewLodAssembly(noPayloads, &viewState) == assembly;
	    record = assembly->getInstanceRecord(instanceIds[0]);
	    wireValid = wireValid && record &&
		record->lodCut == progressive.residentCut;
	}
	if (wireValid) {
	    Obol::WireRep replacementWire = wire;
	    replacementWire.progressiveCuts.clear();
	    replacementWire.progressiveMinimumCut =
		Obol::ProgressiveCutUnspecified;
	    replacementWire.progressiveResidentCut =
		Obol::ProgressiveCutUnspecified;
	    replacementWire.progressiveLineage = 0;
	    replacementWire.progressiveClusters.clear();
	    replacementWire.progressiveClusterGridResolution = 0;
	    Obol::PartGeometryBuilder replacementBuilder;
	    replacementBuilder.wire = std::move(replacementWire);
	    const Obol::CadGeometryAdmission replacementAdmission =
		Obol::cadAdmitPartGeometry(std::move(replacementBuilder));
	    BObolCompactOccurrence replacementOccurrence = wireOccurrence;
	    if (replacementAdmission)
		replacementOccurrence.geometry =
		    replacementAdmission.geometry.shared();
	    replacementOccurrence.lodBacked = FALSE;
	    replacementOccurrence.sourceMeshRequestValid = FALSE;
	    replacementOccurrence.sourceMeshRequest.clear();
	    wireValid = replacementAdmission &&
		wireSource->mergeCompactOccurrences(
		    {replacementOccurrence}, TRUE) == 1 &&
		viewState.synchronizeResidentCadProgressiveSource(wireSource) == 1 &&
		viewState.residentCadProgressiveCount() == 0 &&
		viewState.cadProgressivePayloadCount() == 0 &&
		viewState.minimumResidentCadProgressiveActiveCut() == -1 &&
		viewState.maximumResidentCadProgressiveRequestedCut() == -1 &&
		viewState.residentCadProgressiveCut(wireSource, 0,
		    planning.sourceInstanceKey, planning.geometryRevision) == -1;
	}
    }
    wireRoot->unref();
    if (!wireValid) {
	fprintf(stderr, "BREP LoD contract failed during wire realization\n");
	return 0;
    }

    const auto realizeShaded = [dbip](float relativeTolerance,
	uint32_t revision, uint64_t *cacheKey,
	BObolSourceMeshRequest *meshRequest) {
	SoSeparator *root = new SoSeparator;
	root->ref();
	SoBRLDatabaseSource *source = new SoBRLDatabaseSource;
	source->setDatabase(dbip);
	source->path = "brep.s";
	source->sourceRevision = revision;
	source->drawMode = SoBRLDatabaseSource::SHADED;
	source->tessellationRelTol = relativeTolerance;
	source->setRealizationViewPolicy(TRUE, FALSE, TRUE,
	    100.0f, 1.0f, 512, 512, 1, 0.0f, 0.0f);
	root->addChild(source);
	SoBRLRealizeAction realize;
	realize.apply(root);
	BObolCompactOccurrence occurrence;
	struct BObolMeshLodCacheStatus status =
	    BOBOL_MESH_LOD_CACHE_STATUS_INIT;
	const bool valid = realize.getRealizedSourceCount() == 1 &&
	    source->getCompactOccurrence(0, occurrence) &&
	    occurrence.lodBacked && occurrence.sourceMeshRequestValid &&
	    occurrence.sourceMeshRequest.faceCount > 0 &&
	    occurrence.sourceMeshRequest.pointCount > 0 &&
	    occurrence.geometry && occurrence.geometry->wire &&
	    bobol_mesh_lod_cache_status(dbip, "brep.s", &status) ==
		BRLCAD_OK && status.has_cache_key &&
	    status.has_cached_payload &&
	    occurrence.sourceMeshRequest.meshAssetContentHash ==
		status.cache_key;
	if (cacheKey)
	    *cacheKey = status.cache_key;
	if (meshRequest && valid)
	    *meshRequest = occurrence.sourceMeshRequest;
	root->unref();
	return valid;
    };

    uint64_t coarseKey = 0;
    uint64_t fineKey = 0;
    BObolSourceMeshRequest coarseRequest;
    if (!realizeShaded(0.15f, 411, &coarseKey, &coarseRequest) ||
	!coarseKey ||
	!realizeShaded(0.05f, 412, &fineKey, NULL) || !fineKey ||
	coarseKey == fineKey) {
	fprintf(stderr, "BREP LoD contract failed during shaded realization\n");
	return 0;
    }
    if (fabs(coarseRequest.meshAssetTessellationRelTol - 0.15) >
	1.0e-6) {
	fprintf(stderr, "BREP LoD contract lost the coarse tolerance\n");
	return 0;
    }

    struct BObolMeshLod *coarseVariant =
	bobol_mesh_lod_get_cached_prefix(dbip, coarseKey);
    struct BObolMeshLod *fineVariant =
	bobol_mesh_lod_get_cached_prefix(dbip, fineKey);
    const bool variantsCoexist = coarseVariant && fineVariant;
    if (coarseVariant)
	bobol_mesh_lod_destroy(coarseVariant);
    if (fineVariant)
	bobol_mesh_lod_destroy(fineVariant);
    if (!variantsCoexist) {
	fprintf(stderr, "BREP LoD contract did not retain sibling variants\n");
	return 0;
    }

    /* A mixed manifest can have captured this BREP while it was still a
     * structural box even though the detached producer subsequently finished
     * and persisted the exact PoP variant.  Replay the structural record at
     * the older coarse tolerance while the newer fine variant remains the
     * object's name-mapped payload.  Recovery must reopen the exact coarse
     * key from hierarchy metadata: retessellating would retain a staged mesh
     * and republish the coarse key as the current named entry. */
    {
	struct BObolMeshLodCacheStatus beforeWarm =
	    BOBOL_MESH_LOD_CACHE_STATUS_INIT;
	if (bobol_mesh_lod_cache_status(dbip, "brep.s", &beforeWarm) !=
		BRLCAD_OK || !beforeWarm.has_cached_payload ||
	    beforeWarm.cache_key != fineKey) {
	    fprintf(stderr, "BREP LoD contract cache did not retain the fine variant\n");
	    return 0;
	}

	SoBRLDatabaseSource *warmSource = new SoBRLDatabaseSource;
	warmSource->ref();
	warmSource->setDatabase(dbip);
	warmSource->path = "brep_assembly.c";
	warmSource->sourceRevision = 413;
	warmSource->drawMode = SoBRLDatabaseSource::SHADED;
	warmSource->tessellationRelTol = 0.15f;
	warmSource->setRealizationViewPolicy(TRUE, FALSE, TRUE,
	    100.0f, 1.0f, 512, 512, 1, 0.0f, 0.0f);

	BObolCompactOccurrenceStream warmStream;
	warmStream.setExpectedCount(1);
	warmStream.setCoverageBounds(coarseRequest.bounds);
	warmStream.setCoverageBoundsComplete(true);
	warmStream.setWarmCensusComplete(true);
	BObolCompactManifestOccurrence terminal;
	terminal.path = "/brep_assembly.c/brep.s";
	terminal.sourceName = "brep.s";
	terminal.sourceType = "brep";
	terminal.bounds = coarseRequest.bounds;
	warmStream.recordWarmTerminalOccurrence(terminal);

	const SbBool warmRealized = warmSource->realizeDatabaseMesh(&warmStream);
	std::vector<BObolCompactOccurrence> warmOccurrences;
	(void)warmStream.drain(warmOccurrences, 0);
	size_t completed = 0;
	size_t total = 0;
	warmStream.getPreparationWorkCount(completed, total);
	struct BObolMeshLodCacheStatus afterWarm =
	    BOBOL_MESH_LOD_CACHE_STATUS_INIT;
	const bool afterStatus = bobol_mesh_lod_cache_status(
	    dbip, "brep.s", &afterWarm) == BRLCAD_OK;
	const bool warmRecovered = warmRealized &&
	    warmStream.hasWarmCoverageComplete() && completed == 1 && total == 1 &&
	    warmStream.stagedSourceByteCount() == 0 &&
	    warmOccurrences.size() == 1 && warmOccurrences[0].lodBacked &&
	    warmOccurrences[0].sourceMeshRequestValid &&
	    warmOccurrences[0].geometry &&
	    warmOccurrences[0].geometry->structuralProxy &&
	    warmOccurrences[0].sourceMeshRequest.sourceType == "brep" &&
	    warmOccurrences[0].sourceMeshRequest.meshAssetPath ==
		"/brep_assembly.c/brep.s" &&
	    warmOccurrences[0].sourceMeshRequest.meshAssetName == "brep.s" &&
	    warmOccurrences[0].sourceMeshRequest.meshAssetContentHash ==
		coarseKey &&
	    warmOccurrences[0].sourceMeshRequest.faceCount ==
		coarseRequest.faceCount &&
	    warmOccurrences[0].sourceMeshRequest.pointCount ==
		coarseRequest.pointCount &&
	    fabs(warmOccurrences[0].sourceMeshRequest.
		meshAssetTessellationRelTol - 0.15) <= 1.0e-6 &&
	    afterStatus && afterWarm.has_cached_payload &&
	    afterWarm.cache_key == fineKey;
	warmSource->unref();
	if (!warmRecovered) {
	    fprintf(stderr, "BREP LoD contract warm recovery failed\n");
	    return 0;
	}
    }

    /* The content-addressed BREP hierarchy outlives the separate structural
     * manifest.  A cold census must still recover the exact cached PoP and
     * avoid retaining a newly tessellated source mesh. */
    {
	SoBRLDatabaseSource *coldCensusSource = new SoBRLDatabaseSource;
	coldCensusSource->ref();
	coldCensusSource->setDatabase(dbip);
	coldCensusSource->path = "brep_assembly.c";
	coldCensusSource->sourceRevision = 414;
	coldCensusSource->drawMode = SoBRLDatabaseSource::SHADED;
	coldCensusSource->tessellationRelTol = 0.15f;
	coldCensusSource->setRealizationViewPolicy(TRUE, FALSE, TRUE,
	    100.0f, 1.0f, 512, 512, 1, 0.0f, 0.0f);

	BObolCompactOccurrenceStream coldCensusStream;
	const SbBool coldCensusRealized =
	    coldCensusSource->realizeDatabaseMesh(&coldCensusStream);
	std::vector<BObolCompactOccurrence> coldCensusOccurrences;
	(void)coldCensusStream.drain(coldCensusOccurrences, 0);
	bool recoveredCachedBrep = false;
	for (const BObolCompactOccurrence &occurrence :
	     coldCensusOccurrences) {
	    if (occurrence.lodBacked &&
		occurrence.sourceMeshRequestValid &&
		occurrence.sourceMeshRequest.sourceType == "brep" &&
		occurrence.sourceMeshRequest.meshAssetContentHash == coarseKey)
		recoveredCachedBrep = true;
	}
	const bool coldCensusRecovered = coldCensusRealized &&
	    recoveredCachedBrep &&
	    coldCensusStream.stagedSourceByteCount() == 0;
	coldCensusSource->unref();
	if (!coldCensusRecovered) {
	    fprintf(stderr, "BREP LoD contract cold census recovery failed\n");
	    return 0;
	}
    }

    BObolLodService service;
    if (!service.start(1, TRUE)) {
	fprintf(stderr, "BREP LoD contract service startup failed\n");
	return 0;
    }
    BObolMeshLodProvider provider;
    provider.service = &service;
    provider.setDatabase(dbip);
    /* The fine variant is the current named payload.  Reopening the older
     * coarse key proves provider routing is exact rather than latest-by-name. */
    provider.meshAssetContentHash = coarseKey;
    provider.useForcedCut = TRUE;
    provider.forcedCut = 0;
    provider.refreshMissing = FALSE;
    BObolLodRequest request;
    request.objectPath = "/brep.s";
    request.objectName = "brep.s";
    request.sourceContentHash = coarseKey;
    request.drawMode = BOBOL_LOD_DRAW_SHADED;
    request.qualityTier = BOBOL_LOD_QUALITY_FAST_DISPLAY;
    BObolLodResult result =
	bobol_mesh_lod_provider_task(request, &provider);
    if (result.providerStatus != BOBOL_LOD_PROVIDER_READY ||
	!result.geometry.isValid() || !result.mesh.isValid() ||
	result.counts.faceCount == 0 || result.counts.pointCount == 0) {
	fprintf(stderr, "BREP LoD contract cached provider lookup failed\n");
	service.stop();
	return 0;
	}

    /* A view-selected BREP band has a deterministic identity distinct from
     * the canonical tessellation.  On an exact miss the provider must build,
     * persist, and reopen that immutable band without replacing either
     * sibling variant. */
    uint64_t adaptiveKey = coarseKey ^ 0x9e3779b97f4a7c15ULL;
    if (!adaptiveKey || adaptiveKey == coarseKey || adaptiveKey == fineKey)
	adaptiveKey = coarseKey + 17;
    provider.meshAssetContentHash = adaptiveKey;
    provider.generateBrepVariant = TRUE;
    provider.brepTessellationAbsTol =
	coarseRequest.meshAssetTessellationAbsTol > 0.0 ?
	coarseRequest.meshAssetTessellationAbsTol * 0.5 : 0.0;
    provider.brepTessellationRelTol =
	coarseRequest.meshAssetTessellationRelTol * 0.5;
    provider.brepTessellationNormTol =
	coarseRequest.meshAssetTessellationNormTol > 0.0 ?
	coarseRequest.meshAssetTessellationNormTol * 0.5 : 0.0;
    provider.refreshMissing = TRUE;
    request.sourceContentHash = adaptiveKey;
    BObolLodResult adaptiveResult =
	bobol_mesh_lod_provider_task(request, &provider);
    struct BObolMeshLod *adaptiveVariant =
	bobol_mesh_lod_get_cached_prefix(dbip, adaptiveKey);
    coarseVariant = bobol_mesh_lod_get_cached_prefix(dbip, coarseKey);
    fineVariant = bobol_mesh_lod_get_cached_prefix(dbip, fineKey);
    const bool adaptiveValid =
	adaptiveResult.providerStatus == BOBOL_LOD_PROVIDER_READY &&
	adaptiveResult.geometry.isValid() && adaptiveResult.mesh.isValid() &&
	adaptiveResult.counts.faceCount > 0 &&
	adaptiveResult.counts.pointCount > 0 && adaptiveVariant &&
	coarseVariant && fineVariant;
    if (adaptiveVariant)
	bobol_mesh_lod_destroy(adaptiveVariant);
    if (coarseVariant)
	bobol_mesh_lod_destroy(coarseVariant);
    if (fineVariant)
	bobol_mesh_lod_destroy(fineVariant);
    service.stop();
    if (!adaptiveValid)
	fprintf(stderr, "BREP LoD contract adaptive variant generation failed\n");
    return adaptiveValid;
}

static int
exercise_generated_primitive_wire_diagnostic(struct db_i *dbip,
	const char *name,
	const char *type_name,
	const SbViewportRegion &viewport)
{
    if (!dbip || !name || !type_name)
	return 0;

    SoSeparator *root = new SoSeparator;
    root->ref();

    SoBRLDatabaseSource *source = new SoBRLDatabaseSource;
    source->setDatabase(dbip);
    source->path = name;
    source->sourceRevision = 301;
    root->addChild(source);

    SoBRLRealizeAction wireRealize;
    wireRealize.apply(root);
    if (wireRealize.getFailedSourceCount() != 1 ||
	wireRealize.getRealizedSourceCount() != 0 ||
	source->realizationStatus.getValue() != SoBRLDatabaseSource::FAILED ||
	source->getRealizedMeshCount() != 0 ||
	source->getRealizedShapeCount() != 0 ||
	source->realizationDiagnostic.getValue().getLength() == 0 ||
	!strstr(source->realizationDiagnostic.getValue().getString(), name) ||
	!strstr(source->realizationDiagnostic.getValue().getString(), type_name) ||
	wireRealize.getDiagnostics().getLength() == 0 ||
	!strstr(wireRealize.getDiagnostics().getString(), type_name)) {
	fprintf(stderr, "%s wire diagnostic was not explicit: %s\n",
		name, source->realizationDiagnostic.getValue().getString());
	root->unref();
	return 0;
    }

    SoGetBoundingBoxAction bboxAction(viewport);
    bboxAction.apply(root);
    if (!bboxAction.getBoundingBox().isEmpty()) {
	fprintf(stderr, "%s failed wire realization left drawable scene content\n", name);
	root->unref();
	return 0;
    }

    root->unref();
    return 1;
}

static int
exercise_annotation_fill(struct db_i *dbip)
{
    for (bool withStroke : {false, true}) {
	for (bool shaded : {false, true}) {
	    SoBRLDatabaseSource *source = new SoBRLDatabaseSource;
	    source->ref();
	    const auto release = [](SoBRLDatabaseSource *node) { node->unref(); };
	    const std::unique_ptr<SoBRLDatabaseSource, decltype(release)> owner(source, release);
	    source->setDatabase(dbip);
	    source->path = withStroke ? "annot-fill-mixed.s" : "annot-fill.s";
	    source->drawMode = shaded ? SoBRLDatabaseSource::SHADED : SoBRLDatabaseSource::WIREFRAME;
	    if (!(shaded ? source->realizeDatabaseMesh() : source->realizeDatabaseWireframe()))
		return 0;
	    BObolRealizedShapeSummary summary;
	    if (!source->getRealizedShapeSummary(0, summary) ||
		summary.shapeKind != BObolRealizedShapeSummary::SHAPE_VLIST)
		return 0;
	    SoBRLExportAction exported;
	    exported.apply(source);
	    double area = 0.0;
	    for (int i = 0; i < exported.getTriangleCount(); ++i) {
		const auto &triangle = exported.getTriangle(i);
		area += (triangle.b - triangle.a).cross(triangle.c - triangle.a).length() * 0.5;
		if (triangle.backgroundMask)
		    return 0;
	    }
	    /* A four-by-four square minus its two-by-two hole. Triangulation
	     * diagonals and compatibility outlines must not become wire strokes. */
	    if (!EQUAL(area, 12.0) || exported.getLineCount() != (withStroke ? 1 : 0)) {
		fprintf(stderr, "annotation fill lost area/hole semantics: mode=%d area=%g lines=%d triangles=%d\n",
		    source->drawMode.getValue(), area, exported.getLineCount(), exported.getTriangleCount());
		return 0;
	    }
	}
    }

    SoBRLDatabaseSource *source = new SoBRLDatabaseSource;
    source->ref();
    const auto release = [](SoBRLDatabaseSource *node) { node->unref(); };
    const std::unique_ptr<SoBRLDatabaseSource, decltype(release)> owner(source,
	release);
    source->setDatabase(dbip);
    source->path = "annot-fill-color.s";
    if (!source->realizeDatabaseWireframe())
	return 0;
    SoBRLExportAction exported;
    exported.apply(source);
    const SbColor authoredColor(1.0f, 0.0f, 0.0f);
    if (!exported.getTriangleCount())
	return 0;
    for (int i = 0; i < exported.getTriangleCount(); ++i) {
	const auto &triangle = exported.getTriangle(i);
	const float expectedTransparency = 1.0f - 128.0f / 255.0f;
	if (!triangle.colorOverride || triangle.color != authoredColor ||
		!nearly_equal(triangle.transparency, expectedTransparency)) {
	    fprintf(stderr,
		"annotation export lost authored fill color: triangle=%d override=%d color=%g/%g/%g transparency=%g\n",
		i, triangle.colorOverride, double(triangle.color[0]),
		double(triangle.color[1]), double(triangle.color[2]),
		double(triangle.transparency));
	    return 0;
	}
    }
    BObolDatabaseSourceDisplayPatch patch;
    patch.selectedValid = TRUE;
    patch.selected = TRUE;
    patch.selectedColorValid = TRUE;
    patch.selectedColor.setValue(1.0f, 1.0f, 0.0f);
    if (source->applyDisplayPatch(patch) < 0)
	return 0;
    SoBRLExportAction selected;
    selected.apply(source);
    for (int i = 0; i < selected.getTriangleCount(); ++i) {
	if (selected.getTriangle(i).color != patch.selectedColor ||
		!ZERO(selected.getTriangle(i).transparency) ||
		selected.getTriangle(i).backgroundMask) {
	    fprintf(stderr,
		"annotation selection did not replace authored fill color: triangle=%d\n",
		i);
	    return 0;
	}
    }

    source->path = "annot-fill-mask.s";
    if (!source->realizeDatabaseWireframe())
	return 0;
    SoBRLExportAction maskExport;
    maskExport.apply(source);
    if (!maskExport.getTriangleCount())
	return 0;
    for (int i = 0; i < maskExport.getTriangleCount(); ++i) {
	const auto &triangle = maskExport.getTriangle(i);
	if (!triangle.backgroundMask || !ZERO(triangle.transparency)) {
	    fprintf(stderr,
		"annotation export lost background-mask semantics: triangle=%d mask=%d transparency=%g\n",
		i, triangle.backgroundMask, double(triangle.transparency));
	    return 0;
	}
    }
    if (source->applyDisplayPatch(patch) < 0)
	return 0;
    SoBRLExportAction selectedMask;
    selectedMask.apply(source);
    for (int i = 0; i < selectedMask.getTriangleCount(); ++i) {
	if (!selectedMask.getTriangle(i).backgroundMask ||
		!ZERO(selectedMask.getTriangle(i).transparency)) {
	    fprintf(stderr,
		"annotation selection changed background-mask semantics: triangle=%d\n",
		i);
	    return 0;
	}
    }
    return 1;
}

static int
exercise_annotation_width(struct db_i *dbip)
{
    const std::array<float, 3> authoredWidths = {{4.5f, 1.0f, 2.25f}};
    for (bool shaded : {false, true}) {
	SoBRLDatabaseSource *source = new SoBRLDatabaseSource;
	source->ref();
	const auto release = [](SoBRLDatabaseSource *node) { node->unref(); };
	const std::unique_ptr<SoBRLDatabaseSource, decltype(release)> owner(source, release);
	source->setDatabase(dbip);
	source->path = "annot-width.s";
	source->drawMode = shaded ? SoBRLDatabaseSource::SHADED : SoBRLDatabaseSource::WIREFRAME;
	if (!(shaded ? source->realizeDatabaseMesh() : source->realizeDatabaseWireframe()))
	    return 0;
	for (int baseWidth : {1, 3, 1}) {
	    BObolDatabaseSourceDisplayPatch patch;
	    patch.lineWidthValid = TRUE;
	    patch.lineWidth = baseWidth;
	    if (source->applyDisplayPatch(patch) < 0)
		return 0;
	    SoBRLExportAction exported;
	    exported.apply(source);
	    if (exported.getLineCount() != (int)authoredWidths.size())
		return 0;
	    for (size_t i = 0; i < authoredWidths.size(); ++i) {
		const float expected = authoredWidths[i] * baseWidth;
		if (!EQUAL(exported.getLine(i).lineWidth, expected)) {
		    fprintf(stderr, "annotation export lost authored fractional width: mode=%d line=%zu base=%d actual=%g expected=%g\n",
			source->drawMode.getValue(), i, baseWidth,
			double(exported.getLine(i).lineWidth), double(expected));
		    return 0;
		}
	    }
	}
    }
    return 1;
}

static int
exercise_annotation_style(struct db_i *dbip)
{
    const std::array<SbColor, 3> colors = {{
	SbColor(1.0f, 0.0f, 0.0f), SbColor(0.0f, 1.0f, 0.0f),
	SbColor(0.0f, 0.0f, 1.0f)}};
    const std::array<int, 3> patterned = {{1, 1, 0}};
    const std::array<uint16_t, 3> patterns = {{0x1111u, 0x18ffu, 0xffffu}};
    SoBRLDatabaseSource *source = new SoBRLDatabaseSource;
    source->ref();
    const auto release = [](SoBRLDatabaseSource *node) { node->unref(); };
    const std::unique_ptr<SoBRLDatabaseSource, decltype(release)> owner(
	source, release);
    source->setDatabase(dbip);
    source->path = "annot-style.s";
    if (!source->realizeDatabaseWireframe())
	return 0;

    SoBRLExportAction exported;
    exported.apply(source);
    if (exported.getLineCount() != 3)
	return 0;
    for (int i = 0; i < 3; ++i) {
	const auto &line = exported.getLine(i);
	const float expectedTransparency = i == 1 ? 1.0f - 192.0f / 255.0f : 0.0f;
	if (!line.colorOverride || line.color != colors[i] ||
		line.lineStyle != patterned[i] || line.linePattern != patterns[i] ||
		line.linePatternFactor != 1u ||
		!nearly_equal(line.transparency, expectedTransparency)) {
	    fprintf(stderr,
		"annotation export lost authored style: line=%d override=%d style=%d pattern=%04x/%u color=%g/%g/%g transparency=%g\n",
		i, line.colorOverride, line.lineStyle,
		static_cast<unsigned int>(line.linePattern),
		static_cast<unsigned int>(line.linePatternFactor),
		double(line.color[0]), double(line.color[1]),
		double(line.color[2]), double(line.transparency));
	    return 0;
	}
    }

    BObolDatabaseSourceDisplayPatch patch;
    patch.selectedValid = TRUE;
    patch.selected = TRUE;
    patch.selectedColorValid = TRUE;
    patch.selectedColor.setValue(1.0f, 1.0f, 0.0f);
    if (source->applyDisplayPatch(patch) < 0)
	return 0;
    SoBRLExportAction selected;
    selected.apply(source);
    for (int i = 0; i < selected.getLineCount(); ++i) {
	const auto &line = selected.getLine(i);
	if (line.color != patch.selectedColor || !ZERO(line.transparency)) {
	    fprintf(stderr,
		"annotation selection did not replace authored color: line=%d color=%g/%g/%g\n",
		i, double(line.color[0]), double(line.color[1]),
		double(line.color[2]));
	    return 0;
	}
    }
    return 1;
}

static int
exercise_annotation_view_queries(struct db_i *dbip,
	const SbViewportRegion &region)
{
    SoSeparator *scene = new SoSeparator;
    scene->ref();
    SoBRLDatabaseSource *source = new SoBRLDatabaseSource;
    source->setDatabase(dbip);
    source->path = "annot.s";
    scene->addChild(source);
    if (!source->realizeDatabaseWireframe()) {
	scene->unref();
	return 0;
    }

    BObolCompactOccurrence occurrence;
    if (!source->getCompactOccurrence(0, occurrence) || !occurrence.geometry ||
	!occurrence.geometry->displayPlane) {
	scene->unref();
	return 0;
    }
    const auto &plane = *occurrence.geometry->displayPlane;
    const SbVec2s viewportSize = region.getViewportSizePixels();
    SoOrthographicCamera *camera = new SoOrthographicCamera;
    camera->position = plane.anchor + SbVec3f(0.0f, 0.0f, 100.0f);
    camera->focalDistance = 100.0f;
    camera->nearDistance = 1.0f;
    camera->farDistance = 200.0f;
    /* Two world units per stored display unit makes accidental viewless
     * traversal observable while the displayed annotation stays fixed in
     * pixels. */
    camera->height = 2.0f * viewportSize[1] / plane.pixelsPerUnit;
    SoViewport viewport;
    viewport.setViewportRegion(region);
    viewport.setSceneGraph(scene);
    viewport.setCamera(camera);

    SoBRLExportAction viewlessExport;
    viewlessExport.apply(scene);
    SoBRLExportAction viewportExport;
    viewportExport.applyViewport(viewport);
    if (viewlessExport.getLineCount() != 1 ||
	viewportExport.getLineCount() != 1) {
	scene->unref();
	return 0;
    }
    const auto &viewlessLine = viewlessExport.getLine(0);
    const auto &viewportLine = viewportExport.getLine(0);
    const SbVec3f viewlessMidpoint = (viewlessLine.a + viewlessLine.b) * 0.5f;
    const SbVec3f viewportMidpoint = (viewportLine.a + viewportLine.b) * 0.5f;
    const float viewlessLength = (viewlessLine.b - viewlessLine.a).length();
    const float viewportLength = (viewportLine.b - viewportLine.a).length();
    if (viewlessMidpoint.equals(viewportMidpoint, 0.001f) ||
	!nearly_equal(viewportLength, 2.0f * viewlessLength)) {
	fprintf(stderr, "display-plane export fixture did not distinguish its camera\n");
	scene->unref();
	return 0;
    }

    SoBRLSnapAction snap;
    snap.setEnabledKinds(SoBRLSnapAction::LINE_NEAREST);
    snap.setTolerance(0.01f);
    snap.setQueryPoint(viewportMidpoint);
    snap.applyViewport(viewport);
    if (!snap.hasCandidate() ||
	!snap.getPoint().equals(viewportMidpoint, 0.001f)) {
	fprintf(stderr, "display-plane snap missed viewport geometry\n");
	scene->unref();
	return 0;
    }
    snap.setQueryPoint(viewlessMidpoint);
    snap.apply(scene);
    if (!snap.hasCandidate() ||
	!snap.getPoint().equals(viewlessMidpoint, 0.001f)) {
	fprintf(stderr, "display-plane snap retained a previous camera\n");
	scene->unref();
	return 0;
    }

    SoBRLMeasureAction measure;
    measure.setQueryPoint(viewportMidpoint);
    measure.applyViewport(viewport);
    if (measure.getSegmentCount() != 1 ||
	!nearly_equal(measure.getTotalLength(), viewportLength) ||
	!measure.hasNearestSegment() ||
	!measure.getNearestPoint().equals(viewportMidpoint, 0.001f)) {
	fprintf(stderr, "display-plane measurement missed viewport geometry\n");
	scene->unref();
	return 0;
    }
    measure.clearQueryPoint();
    measure.apply(scene);
    if (!nearly_equal(measure.getTotalLength(), viewlessLength)) {
	fprintf(stderr, "display-plane measurement retained a previous camera\n");
	scene->unref();
	return 0;
    }

    SoBRLMeasureAction localMeasure;
    localMeasure.setCoordinateSpace(SoBRLMeasureAction::PATH_LOCAL_SPACE);
    localMeasure.applyViewport(viewport);
    if (!nearly_equal(localMeasure.getTotalLength(), viewlessLength)) {
	fprintf(stderr, "display-plane local measurement did not retain stored coordinates\n");
	scene->unref();
	return 0;
    }

    scene->unref();
    return 1;
}

static int
exercise_screen_annotation_legacy_rejection(struct db_i *dbip)
{
    directory *dp = db_lookup(dbip, "annot.s", LOOKUP_QUIET);
    if (!dp)
	return 0;

    rt_db_internal intern;
    RT_DB_INTERNAL_INIT(&intern);
    if (rt_db_get_internal(&intern, dp, dbip, NULL) < 0)
	return 0;

    SoBRLDatabaseSource *source = new SoBRLDatabaseSource;
    source->ref();
    const int result = source->publishPrimitiveWireframe(&intern);
    const int realizedShapeCount = source->getRealizedShapeCount();
    const SbBool hasCompactIndex = source->hasCompactInstanceIndex();
    source->unref();
    rt_db_free_internal(&intern);

    if (result != -1 || realizedShapeCount != 0 || hasCompactIndex) {
	fprintf(stderr,
	    "legacy vlist path accepted screen annotation: result=%d shapes=%d compact=%d\n",
	    result, realizedShapeCount, int(hasCompactIndex));
	return 0;
    }
    return 1;
}

static int
exercise_generated_primitive_shaded_vlist(struct db_i *dbip,
	const char *name,
	int min_segments,
	const SbViewportRegion &viewport)
{
    if (!dbip || !name)
	return 0;

    SbString fullPath;
    fullPath.sprintf("/%s", name);

    SoSeparator *root = new SoSeparator;
    root->ref();

    SoBRLDatabaseSource *source = new SoBRLDatabaseSource;
    source->setDatabase(dbip);
    source->path = name;
    source->drawMode = SoBRLDatabaseSource::SHADED;
    source->sourceRevision = 302;
    root->addChild(source);

    SoBRLRealizeAction shadedRealize;
    shadedRealize.apply(root);
    if (shadedRealize.getRealizedSourceCount() != 1 ||
	source->realizationStatus.getValue() != SoBRLDatabaseSource::REALIZED) {
	fprintf(stderr, "%s shaded vlist realization failed: %s\n",
		name,
		shadedRealize.getDiagnostics().getLength() > 0 ?
		shadedRealize.getDiagnostics().getString() :
		source->realizationDiagnostic.getValue().getString());
	root->unref();
	return 0;
    }

    BObolRealizedShapeSummary shadedSummary;
    if (source->getRealizedMeshCount() != 0 ||
	source->getRealizedShapeCount() != 0 ||
	!source->getRealizedShapeSummary(0, shadedSummary) ||
	shadedSummary.segmentCount < min_segments ||
	bu_strcmp(shadedSummary.path.getString(), fullPath.getString()) != 0) {
	fprintf(stderr, "%s shaded vlist realization produced meshes=%d shapes=%d\n",
		name, source->getRealizedMeshCount(),
		source->getRealizedShapeCount());
	root->unref();
	return 0;
    }
    SoGetBoundingBoxAction bboxAction(viewport);
    bboxAction.apply(root);
    if (bboxAction.getBoundingBox().isEmpty()) {
	fprintf(stderr, "%s shaded vlist realization produced an empty bounding box\n",
		name);
	root->unref();
	return 0;
    }

    SoBRLExportAction shadedExport;
    shadedExport.apply(root);
    if (shadedExport.getLineCount() != shadedSummary.segmentCount ||
	shadedExport.getTriangleCount() != 0 ||
	export_path_count(shadedExport, fullPath.getString()) !=
	shadedSummary.segmentCount || shadedExport.getBounds().isEmpty()) {
	fprintf(stderr, "%s shaded vlist export did not preserve line geometry/path identity\n",
		name);
	root->unref();
	return 0;
    }
    const SoBRLExportAction::LineRecord &firstSegment = shadedExport.getLine(0);
    SbVec3f segmentA = firstSegment.a;
    SbVec3f segmentB = firstSegment.b;
    if (firstSegment.path != fullPath) {
	fprintf(stderr, "%s shaded vlist did not expose its first segment\n",
		name);
	root->unref();
	return 0;
    }
    SbVec3f segmentMidpoint(
	0.5f * (segmentA[0] + segmentB[0]),
	0.5f * (segmentA[1] + segmentB[1]),
	0.5f * (segmentA[2] + segmentB[2]));

    constexpr float pickHeight = 5.0f;
    BObolCompactOccurrence occurrence;
    if (source->getCompactOccurrence(0, occurrence) && occurrence.geometry &&
	occurrence.geometry->displayPlane) {
	/* Screen geometry needs a camera for picking. Choose one model unit
	 * per stored display unit so this primitive-identity check can use the
	 * same endpoints as viewless export. Separate pixel tests vary scale. */
	auto *camera = new SoOrthographicCamera;
	camera->height = viewport.getViewportSizePixels()[1] /
	    occurrence.geometry->displayPlane->pixelsPerUnit;
	camera->position = segmentMidpoint + SbVec3f(0.0f, 0.0f, pickHeight);
	root->insertChild(camera, 0);
    }
    SoRayPickAction pickAction(viewport);
    pickAction.setRay(
	SbVec3f(segmentMidpoint[0], segmentMidpoint[1],
		segmentMidpoint[2] + pickHeight),
	SbVec3f(0.0f, 0.0f, -1.0f));
    pickAction.apply(root);
    const SoPickedPoint *pickedPoint = pickAction.getPickedPoint();
    if (!pickedPoint) {
	fprintf(stderr, "%s shaded vlist pick did not hit line geometry\n",
		name);
	root->unref();
	return 0;
    }
    const SoDetail *rawDetail = pickedPoint->getDetail();
    if (!rawDetail || !rawDetail->isOfType(SoBRLPickDetail::getClassTypeId())) {
	fprintf(stderr, "%s shaded vlist pick did not return BRL-CAD detail\n",
		name);
	root->unref();
	return 0;
    }
    const SoBRLPickDetail *pickDetail =
	static_cast<const SoBRLPickDetail *>(rawDetail);
    if (pickDetail->getPrimitiveKind() != SoBRLPickDetail::LINE_SEGMENT ||
	bu_strcmp(pickDetail->getPath().getString(),
	       fullPath.getString()) != 0) {
	fprintf(stderr, "%s shaded vlist pick detail did not preserve line/path identity\n",
		name);
	root->unref();
	return 0;
    }

    SoBRLSnapAction snapAction;
    snapAction.setEnabledKinds(SoBRLSnapAction::LINE_NEAREST);
    snapAction.setQueryPoint(segmentMidpoint);
    snapAction.setTolerance(0.05f);
    snapAction.apply(root);
    if (!snapAction.hasCandidate() ||
	snapAction.getKind() != SoBRLSnapAction::LINE_NEAREST ||
	snapAction.getPrimitiveIndex() != 0 ||
	bu_strcmp(snapAction.getPath().getString(),
	       fullPath.getString()) != 0 ||
	!nearly_equal(snapAction.getPoint()[0], segmentMidpoint[0]) ||
	!nearly_equal(snapAction.getPoint()[1], segmentMidpoint[1]) ||
	!nearly_equal(snapAction.getPoint()[2], segmentMidpoint[2])) {
	fprintf(stderr, "%s shaded vlist snap did not preserve line/path identity\n",
		name);
	root->unref();
	return 0;
    }

    SoBRLMeasureAction shadedMeasure;
    shadedMeasure.apply(root);
    if (!shadedMeasure.hasSegments() ||
	shadedMeasure.hasFaces() ||
	shadedMeasure.getShapeCount() != 1 ||
	shadedMeasure.getSegmentCount() != shadedSummary.segmentCount ||
	shadedMeasure.getTotalLength() <= 0.0f ||
	shadedMeasure.getBounds().isEmpty()) {
	fprintf(stderr, "%s shaded vlist measure did not report line metrics\n",
		name);
	root->unref();
	return 0;
    }

    root->unref();
    return 1;
}

static int
exercise_generated_material_object(struct db_i *dbip,
				   const char *name,
				   SoBRLDatabaseSource::DrawMode drawMode,
				   const SbViewportRegion &viewport)
{
    if (!dbip || !name)
	return 0;

    SbString fullPath;
    fullPath.sprintf("/%s", name);
    const char *modeName =
	drawMode == SoBRLDatabaseSource::SHADED ? "shaded" : "wire";

    SoSeparator *root = new SoSeparator;
    root->ref();

    SoBRLDatabaseSource *source = new SoBRLDatabaseSource;
    source->setDatabase(dbip);
    source->path = name;
    source->drawMode = drawMode;
    source->sourceRevision = drawMode == SoBRLDatabaseSource::SHADED ? 308 : 307;
    root->addChild(source);

    SoBRLRealizeAction materialRealize;
    materialRealize.apply(root);
    if (materialRealize.getRealizedSourceCount() != 1 ||
	materialRealize.getFailedSourceCount() != 0 ||
	source->realizationStatus.getValue() != SoBRLDatabaseSource::REALIZED) {
	fprintf(stderr, "%s %s material realization failed: %s\n",
		name, modeName,
		materialRealize.getDiagnostics().getLength() > 0 ?
		materialRealize.getDiagnostics().getString() :
		source->realizationDiagnostic.getValue().getString());
	root->unref();
	return 0;
    }

    if (source->getRealizedShapeCount() != 0 ||
	source->getRealizedMeshCount() != 0 ||
	source->getRealizedMaterialObjectCount() != 1) {
	fprintf(stderr, "%s %s material realization produced shapes=%d meshes=%d materialObjects=%d\n",
		name, modeName, source->getRealizedShapeCount(),
		source->getRealizedMeshCount(),
		source->getRealizedMaterialObjectCount());
	root->unref();
	return 0;
    }

    SoBRLMaterialObject *material = source->getRealizedMaterialObject();
    SbString density;
    SbString group;
    SbString propertyName;
    SbString propertyValue;
    if (!material ||
	bu_strcmp(material->sourcePath.getValue().getString(),
	       fullPath.getString()) != 0 ||
	bu_strcmp(material->sourceName.getValue().getString(), name) != 0 ||
	bu_strcmp(material->sourceType.getValue().getString(),
	       "material") != 0 ||
	bu_strcmp(material->materialName.getValue().getString(),
	       "obol-test-material") != 0 ||
	material->parentName.getValue().getLength() != 0 ||
	bu_strcmp(material->materialSource.getValue().getString(),
	       "test") != 0 ||
	material->getPropertyCount() != 1 ||
	!material->getProperty(0, group, propertyName, propertyValue) ||
	bu_strcmp(group.getString(), "physical") != 0 ||
	bu_strcmp(propertyName.getString(), "density") != 0 ||
	bu_strcmp(propertyValue.getString(), "1.0") != 0 ||
	!material->findProperty("physical", "density", density) ||
	bu_strcmp(density.getString(), "1.0") != 0) {
	fprintf(stderr, "%s %s material object did not preserve metadata fields\n",
		name, modeName);
	root->unref();
	return 0;
    }

    SoGetBoundingBoxAction bboxAction(viewport);
    bboxAction.apply(root);
    if (!bboxAction.getBoundingBox().isEmpty()) {
	fprintf(stderr, "%s %s material object contributed drawable bounds\n",
		name, modeName);
	root->unref();
	return 0;
    }

    SoRayPickAction pickAction(viewport);
    pickAction.setRay(SbVec3f(0.0f, 0.0f, 5.0f),
		      SbVec3f(0.0f, 0.0f, -1.0f));
    pickAction.apply(root);
    if (pickAction.getPickedPoint()) {
	fprintf(stderr, "%s %s material object was pickable geometry\n",
		name, modeName);
	root->unref();
	return 0;
    }

    SoBRLSnapAction snapAction;
    snapAction.setQueryPoint(SbVec3f(0.0f, 0.0f, 0.0f));
    snapAction.setTolerance(1.0f);
    snapAction.apply(root);
    if (snapAction.hasCandidate()) {
	fprintf(stderr, "%s %s material object contributed snap geometry\n",
		name, modeName);
	root->unref();
	return 0;
    }

    SoBRLExportAction exportAction;
    exportAction.apply(root);
    if (exportAction.getLineCount() != 0 ||
	exportAction.getPointCount() != 0 ||
	exportAction.getTriangleCount() != 0 ||
	!exportAction.getBounds().isEmpty()) {
	fprintf(stderr, "%s %s material object contributed export geometry\n",
		name, modeName);
	root->unref();
	return 0;
    }

    SoBRLMeasureAction measureAction;
    measureAction.apply(root);
    if (measureAction.getShapeCount() != 0 ||
	measureAction.hasSegments() ||
	measureAction.hasFaces() ||
	!measureAction.getBounds().isEmpty()) {
	fprintf(stderr, "%s %s material object contributed measure geometry\n",
		name, modeName);
	root->unref();
	return 0;
    }

    root->unref();
    return 1;
}

static int
exercise_generated_primitive_mesh_diagnostic(struct db_i *dbip,
	const char *name,
	const char *type_name,
	const SbViewportRegion &viewport)
{
    if (!dbip || !name || !type_name)
	return 0;

    SoSeparator *root = new SoSeparator;
    root->ref();

    SoBRLDatabaseSource *source = new SoBRLDatabaseSource;
    source->setDatabase(dbip);
    source->path = name;
    source->drawMode = SoBRLDatabaseSource::SHADED;
    source->sourceRevision = 301;
    root->addChild(source);

    SoBRLRealizeAction meshRealize;
    meshRealize.apply(root);
    if (meshRealize.getFailedSourceCount() != 1 ||
	meshRealize.getRealizedSourceCount() != 0 ||
	source->realizationStatus.getValue() != SoBRLDatabaseSource::FAILED ||
	source->getRealizedMeshCount() != 0 ||
	source->getRealizedShapeCount() != 0 ||
	source->realizationDiagnostic.getValue().getLength() == 0 ||
	!strstr(source->realizationDiagnostic.getValue().getString(), name) ||
	!strstr(source->realizationDiagnostic.getValue().getString(), type_name) ||
	meshRealize.getDiagnostics().getLength() == 0 ||
	!strstr(meshRealize.getDiagnostics().getString(), type_name)) {
	fprintf(stderr, "%s shaded diagnostic was not explicit: %s\n",
		name, source->realizationDiagnostic.getValue().getString());
	root->unref();
	return 0;
    }

    SoGetBoundingBoxAction bboxAction(viewport);
    bboxAction.apply(root);
    if (!bboxAction.getBoundingBox().isEmpty()) {
	fprintf(stderr, "%s failed shaded realization left drawable scene content\n", name);
	root->unref();
	return 0;
    }

    root->unref();
    return 1;
}

static int
exercise_generated_pnts_shaded_points(struct db_i *dbip,
				      const char *name,
				      const SbViewportRegion &viewport)
{
    if (!dbip || !name)
	return 0;

    SbString fullPath;
    fullPath.sprintf("/%s", name);

    SoSeparator *root = new SoSeparator;
    root->ref();

    SoBRLDatabaseSource *source = new SoBRLDatabaseSource;
    source->setDatabase(dbip);
    source->path = name;
    source->drawMode = SoBRLDatabaseSource::SHADED;
    source->sourceRevision = 302;
    root->addChild(source);

    SoBRLRealizeAction pointRealize;
    pointRealize.apply(root);
    if (pointRealize.getRealizedSourceCount() != 1 ||
	source->realizationStatus.getValue() != SoBRLDatabaseSource::REALIZED) {
	fprintf(stderr, "%s shaded point realization failed: %s\n",
		name,
		pointRealize.getDiagnostics().getLength() > 0 ?
		pointRealize.getDiagnostics().getString() :
		source->realizationDiagnostic.getValue().getString());
	root->unref();
	return 0;
    }

    BObolCompactInstanceHandle pointHandle;
    BObolCompactInstanceSummary pointSummary;
    BObolRealizedShapeSummary shapeSummary;
    if (!source->hasCompactInstanceIndex() ||
	source->getCompactInstanceCount() != 1 ||
	!source->getCompactInstanceHandle(0, pointHandle) ||
	!source->getCompactInstanceSummary(pointHandle, pointSummary) ||
	!pointSummary.pointGeometry || pointSummary.wireGeometry ||
	pointSummary.meshGeometry || source->getRealizedShapeCount() != 0 ||
	source->getRealizedMeshCount() != 0 ||
	source->getRealizedShapeSummaryCount() != 1 ||
	!source->getRealizedShapeSummary(0, shapeSummary) ||
	shapeSummary.pointPrimitiveCount != 2 ||
	!BU_STR_EQUAL(shapeSummary.path.getString(), fullPath.getString()) ||
	!BU_STR_EQUAL(shapeSummary.sourceType.getString(), "pnts")) {
	fprintf(stderr, "%s shaded point realization did not publish one compact point occurrence\n", name);
	root->unref();
	return 0;
    }

    SoGetBoundingBoxAction bboxAction(viewport);
    bboxAction.apply(root);
    SbBox3f bbox = bboxAction.getBoundingBox();
    if (bbox.isEmpty() ||
	!nearly_equal(bbox.getMin()[0], 180.0f) ||
	!nearly_equal(bbox.getMin()[1], 40.0f) ||
	!nearly_equal(bbox.getMin()[2], 0.0f) ||
	!nearly_equal(bbox.getMax()[0], 185.0f) ||
	!nearly_equal(bbox.getMax()[1], 42.0f) ||
	!nearly_equal(bbox.getMax()[2], 1.0f)) {
	fprintf(stderr, "%s shaded point bounding box is wrong\n", name);
	root->unref();
	return 0;
    }

    SoRayPickAction pickAction(viewport);
    pickAction.setRay(SbVec3f(180.0f, 40.0f, 5.0f), SbVec3f(0.0f, 0.0f, -1.0f));
    pickAction.setRadius(15.0f);
    pickAction.apply(root);
    const SoPickedPoint *pickedPoint = pickAction.getPickedPoint();
    const SoDetail *rawDetail = pickedPoint ? pickedPoint->getDetail() : NULL;
    if (!rawDetail || !rawDetail->isOfType(SoBRLPickDetail::getClassTypeId())) {
	fprintf(stderr, "%s shaded point pick did not return BRL-CAD detail\n", name);
	root->unref();
	return 0;
    }
    const SoBRLPickDetail *pickDetail = static_cast<const SoBRLPickDetail *>(rawDetail);
    if (pickDetail->getPrimitiveKind() != SoBRLPickDetail::POINT ||
	pickDetail->getPrimitiveIndex() != 0 ||
	!BU_STR_EQUAL(pickDetail->getPath().getString(), fullPath.getString()) ||
	!BU_STR_EQUAL(pickDetail->getSourceType().getString(), "pnts") ||
	!nearly_equal(pickDetail->getModelPoint()[0], 180.0f) ||
	!nearly_equal(pickDetail->getModelPoint()[1], 40.0f) ||
	!nearly_equal(pickDetail->getModelPoint()[2], 0.0f)) {
	fprintf(stderr, "%s shaded point pick detail is wrong\n", name);
	root->unref();
	return 0;
    }

    SoBRLExportAction pointExport;
    pointExport.apply(root);
    if (pointExport.getLineCount() != 0 ||
	pointExport.getTriangleCount() != 0 ||
	pointExport.getPointCount() != 2 ||
	export_point_path_count(pointExport, fullPath.getString()) != 2 ||
	pointExport.getBounds().isEmpty()) {
	fprintf(stderr, "%s shaded point export did not preserve point geometry/path identity\n", name);
	root->unref();
	return 0;
    }
    const SoBRLExportAction::PointRecord *firstPoint =
	export_point_with_path(pointExport, fullPath.getString());
    const SoBRLExportAction::PointRecord &secondPoint = pointExport.getPoint(1);
    if (!firstPoint ||
	firstPoint->primitiveIndex != 0 ||
	!BU_STR_EQUAL(firstPoint->sourceType.getString(), "pnts") ||
	!nearly_equal(firstPoint->point[0], 180.0f) ||
	!nearly_equal(firstPoint->point[1], 40.0f) ||
	!nearly_equal(firstPoint->point[2], 0.0f) ||
	secondPoint.primitiveIndex != 1 ||
	!nearly_equal(secondPoint.point[0], 185.0f) ||
	!nearly_equal(secondPoint.point[1], 42.0f) ||
	!nearly_equal(secondPoint.point[2], 1.0f)) {
	fprintf(stderr, "%s shaded point export records are wrong\n", name);
	root->unref();
	return 0;
    }

    SoBRLSnapAction pointSnap;
    pointSnap.setEnabledKinds(SoBRLSnapAction::ENDPOINT);
    pointSnap.setQueryPoint(SbVec3f(180.1f, 40.0f, 0.0f));
    pointSnap.setTolerance(0.25f);
    pointSnap.apply(root);
    if (!pointSnap.hasCandidate() ||
	pointSnap.getKind() != SoBRLSnapAction::ENDPOINT ||
	pointSnap.getPrimitiveIndex() != 0 ||
	!BU_STR_EQUAL(pointSnap.getPath().getString(), fullPath.getString()) ||
	!nearly_equal(pointSnap.getPoint()[0], 180.0f) ||
	!nearly_equal(pointSnap.getPoint()[1], 40.0f) ||
	!nearly_equal(pointSnap.getPoint()[2], 0.0f)) {
	fprintf(stderr, "%s shaded point snap did not preserve endpoint identity\n", name);
	root->unref();
	return 0;
    }

    root->unref();
    return 1;
}

static int
exercise_generated_pnts_shaded_attributes(struct db_i *dbip,
	const char *name,
	const SbViewportRegion &viewport)
{
    if (!dbip || !name)
	return 0;

    SbString fullPath;
    fullPath.sprintf("/%s", name);

    SoSeparator *root = new SoSeparator;
    root->ref();

    SoBRLDatabaseSource *source = new SoBRLDatabaseSource;
    source->setDatabase(dbip);
    source->path = name;
    source->drawMode = SoBRLDatabaseSource::SHADED;
    source->sourceRevision = 303;
    root->addChild(source);

    SoBRLRealizeAction pointRealize;
    pointRealize.apply(root);
    if (pointRealize.getRealizedSourceCount() != 1 ||
	source->realizationStatus.getValue() != SoBRLDatabaseSource::REALIZED) {
	fprintf(stderr, "%s shaded point-attribute realization failed: %s\n",
		name,
		pointRealize.getDiagnostics().getLength() > 0 ?
		pointRealize.getDiagnostics().getString() :
		source->realizationDiagnostic.getValue().getString());
	root->unref();
	return 0;
    }

    BObolCompactInstanceHandle pointHandle;
    BObolCompactInstanceSummary pointSummary;
    if (!source->hasCompactInstanceIndex() ||
	source->getCompactInstanceCount() != 1 ||
	!source->getCompactInstanceHandle(0, pointHandle) ||
	!source->getCompactInstanceSummary(pointHandle, pointSummary) ||
	!pointSummary.pointGeometry || pointSummary.wireGeometry ||
	pointSummary.meshGeometry || source->getRealizedShapeCount() != 0) {
	fprintf(stderr, "%s shaded point attributes did not use compact point geometry\n", name);
	root->unref();
	return 0;
    }

    SoGetBoundingBoxAction bboxAction(viewport);
    bboxAction.apply(root);
    SbBox3f bbox = bboxAction.getBoundingBox();
    if (bbox.isEmpty() ||
	!nearly_equal(bbox.getMin()[0], 186.75f) ||
	!nearly_equal(bbox.getMin()[1], 44.75f) ||
	!nearly_equal(bbox.getMin()[2], 0.5f) ||
	!nearly_equal(bbox.getMax()[0], 193.5f) ||
	!nearly_equal(bbox.getMax()[1], 51.5f) ||
	!nearly_equal(bbox.getMax()[2], 5.5f)) {
	fprintf(stderr, "%s shaded point-attribute bounding box did not include point scale: min=(%g,%g,%g) max=(%g,%g,%g)\n",
		name, bbox.getMin()[0], bbox.getMin()[1], bbox.getMin()[2],
		bbox.getMax()[0], bbox.getMax()[1], bbox.getMax()[2]);
	root->unref();
	return 0;
    }

    SoBRLExportAction pointExport;
    pointExport.apply(root);
    if (pointExport.getLineCount() != 0 ||
	pointExport.getTriangleCount() != 0 ||
	pointExport.getPointCount() != 2 ||
	export_point_path_count(pointExport, fullPath.getString()) != 2 ||
	pointExport.getBounds().isEmpty()) {
	fprintf(stderr, "%s shaded point-attribute export did not preserve point identity\n", name);
	root->unref();
	return 0;
    }
    SbBox3f exportBounds = pointExport.getBounds();
    if (!nearly_equal(exportBounds.getMin()[0], 186.75f) ||
	!nearly_equal(exportBounds.getMin()[1], 44.75f) ||
	!nearly_equal(exportBounds.getMin()[2], 0.5f) ||
	!nearly_equal(exportBounds.getMax()[0], 193.5f) ||
	!nearly_equal(exportBounds.getMax()[1], 51.5f) ||
	!nearly_equal(exportBounds.getMax()[2], 5.5f)) {
	fprintf(stderr, "%s shaded point-attribute export bounds did not include point scale: min=(%g,%g,%g) max=(%g,%g,%g)\n",
		name, exportBounds.getMin()[0], exportBounds.getMin()[1],
		exportBounds.getMin()[2], exportBounds.getMax()[0],
		exportBounds.getMax()[1], exportBounds.getMax()[2]);
	root->unref();
	return 0;
    }

    const SoBRLExportAction::PointRecord &firstPoint = pointExport.getPoint(0);
    const SoBRLExportAction::PointRecord &secondPoint = pointExport.getPoint(1);
    if (firstPoint.primitiveIndex != 0 ||
	!firstPoint.pointColorValid ||
	!firstPoint.pointScaleValid ||
	!firstPoint.pointNormalValid ||
	!nearly_equal(firstPoint.pointColor[0], 1.0f) ||
	!nearly_equal(firstPoint.pointColor[1], 64.0f / 255.0f) ||
	!nearly_equal(firstPoint.pointColor[2], 32.0f / 255.0f) ||
	!nearly_equal(firstPoint.pointScale, 1.25f) ||
	!nearly_equal(firstPoint.pointNormal[0], 0.0f) ||
	!nearly_equal(firstPoint.pointNormal[1], 0.0f) ||
	!nearly_equal(firstPoint.pointNormal[2], 1.0f) ||
	secondPoint.primitiveIndex != 1 ||
	!secondPoint.pointColorValid ||
	!secondPoint.pointScaleValid ||
	!secondPoint.pointNormalValid ||
	!nearly_equal(secondPoint.pointColor[0], 16.0f / 255.0f) ||
	!nearly_equal(secondPoint.pointColor[1], 160.0f / 255.0f) ||
	!nearly_equal(secondPoint.pointColor[2], 1.0f) ||
	!nearly_equal(secondPoint.pointScale, 2.5f) ||
	!nearly_equal(secondPoint.pointNormal[0], 0.0f) ||
	!nearly_equal(secondPoint.pointNormal[1], 0.6f) ||
	!nearly_equal(secondPoint.pointNormal[2], 0.8f)) {
	fprintf(stderr, "%s shaded point-attribute export records are wrong\n", name);
	root->unref();
	return 0;
    }

    SoSeparator *transformedRoot = new SoSeparator;
    transformedRoot->ref();

    SoMatrixTransform *pointTransform = new SoMatrixTransform;
    SbMatrix pointMatrix;
    pointMatrix.setScale(SbVec3f(2.0f, 3.0f, 4.0f));
    pointTransform->matrix = pointMatrix;
    transformedRoot->addChild(pointTransform);

    SoBRLDatabaseSource *transformedSource = new SoBRLDatabaseSource;
    transformedSource->setDatabase(dbip);
    transformedSource->path = name;
    transformedSource->drawMode = SoBRLDatabaseSource::SHADED;
    transformedSource->sourceRevision = 305;
    transformedRoot->addChild(transformedSource);

    SoBRLRealizeAction transformedRealize;
    transformedRealize.apply(transformedRoot);
    if (transformedRealize.getRealizedSourceCount() != 1 ||
	transformedSource->realizationStatus.getValue() != SoBRLDatabaseSource::REALIZED) {
	fprintf(stderr, "%s transformed shaded point-attribute realization failed: %s\n",
		name,
		transformedRealize.getDiagnostics().getLength() > 0 ?
		transformedRealize.getDiagnostics().getString() :
		transformedSource->realizationDiagnostic.getValue().getString());
	transformedRoot->unref();
	root->unref();
	return 0;
    }

    SoBRLExportAction transformedExport;
    transformedExport.apply(transformedRoot);
    if (transformedExport.getLineCount() != 0 ||
	transformedExport.getTriangleCount() != 0 ||
	transformedExport.getPointCount() != 2 ||
	export_point_path_count(transformedExport, fullPath.getString()) != 2 ||
	transformedExport.getBounds().isEmpty()) {
	fprintf(stderr, "%s transformed shaded point-attribute export did not preserve point identity\n", name);
	transformedRoot->unref();
	root->unref();
	return 0;
    }

    const SoBRLExportAction::PointRecord &firstTransformedPoint =
	transformedExport.getPoint(0);
    const SoBRLExportAction::PointRecord &secondTransformedPoint =
	transformedExport.getPoint(1);
    const float firstTransformedScale = 5.0f;
    const float secondTransformedScale = 10.0f;
    const float transformedNormalComponent = 1.0f / sqrtf(2.0f);
    if (!firstTransformedPoint.pointScaleValid ||
	!firstTransformedPoint.pointNormalValid ||
	!secondTransformedPoint.pointScaleValid ||
	!secondTransformedPoint.pointNormalValid ||
	!nearly_equal(firstTransformedPoint.point[0], 376.0f) ||
	!nearly_equal(firstTransformedPoint.point[1], 138.0f) ||
	!nearly_equal(firstTransformedPoint.point[2], 8.0f) ||
	!nearly_equal(firstTransformedPoint.pointScale,
		      firstTransformedScale) ||
	!nearly_equal(firstTransformedPoint.pointNormal[0], 0.0f) ||
	!nearly_equal(firstTransformedPoint.pointNormal[1], 0.0f) ||
	!nearly_equal(firstTransformedPoint.pointNormal[2], 1.0f) ||
	!nearly_equal(secondTransformedPoint.point[0], 382.0f) ||
	!nearly_equal(secondTransformedPoint.point[1], 147.0f) ||
	!nearly_equal(secondTransformedPoint.point[2], 12.0f) ||
	!nearly_equal(secondTransformedPoint.pointScale,
		      secondTransformedScale) ||
	!nearly_equal(secondTransformedPoint.pointNormal[0], 0.0f) ||
	!nearly_equal(secondTransformedPoint.pointNormal[1],
		      transformedNormalComponent) ||
	!nearly_equal(secondTransformedPoint.pointNormal[2],
		      transformedNormalComponent)) {
	fprintf(stderr, "%s transformed shaded point-attribute export records are wrong\n", name);
	transformedRoot->unref();
	root->unref();
	return 0;
    }

    exportBounds = transformedExport.getBounds();
    if (!nearly_equal(exportBounds.getMin()[0],
		      376.0f - firstTransformedScale) ||
	!nearly_equal(exportBounds.getMin()[1],
		      138.0f - firstTransformedScale) ||
	!nearly_equal(exportBounds.getMin()[2],
		      12.0f - secondTransformedScale) ||
	!nearly_equal(exportBounds.getMax()[0],
		      382.0f + secondTransformedScale) ||
	!nearly_equal(exportBounds.getMax()[1],
		      147.0f + secondTransformedScale) ||
	!nearly_equal(exportBounds.getMax()[2],
		      12.0f + secondTransformedScale)) {
	fprintf(stderr, "%s transformed shaded point-attribute export bounds are wrong: min=(%g,%g,%g) max=(%g,%g,%g)\n",
		name, exportBounds.getMin()[0], exportBounds.getMin()[1],
		exportBounds.getMin()[2], exportBounds.getMax()[0],
		exportBounds.getMax()[1], exportBounds.getMax()[2]);
	transformedRoot->unref();
	root->unref();
	return 0;
    }

    transformedRoot->unref();
    root->unref();
    return 1;
}

static int
exercise_generated_pnts_attribute_variant(struct db_i *dbip,
	const char *name,
	const SbVec3f &expectedPoint,
	int expectColor,
	const SbColor &expectedColor,
	int expectScale,
	float expectedScale,
	int expectNormal,
	const SbVec3f &expectedNormal,
	const SbViewportRegion &viewport)
{
    if (!dbip || !name)
	return 0;

    SbString fullPath;
    fullPath.sprintf("/%s", name);

    SoSeparator *root = new SoSeparator;
    root->ref();

    SoBRLDatabaseSource *source = new SoBRLDatabaseSource;
    source->setDatabase(dbip);
    source->path = name;
    source->drawMode = SoBRLDatabaseSource::SHADED;
    source->sourceRevision = 304;
    root->addChild(source);

    SoBRLRealizeAction pointRealize;
    pointRealize.apply(root);
    if (pointRealize.getRealizedSourceCount() != 1 ||
	source->realizationStatus.getValue() != SoBRLDatabaseSource::REALIZED) {
	fprintf(stderr, "%s shaded point-attribute variant realization failed: %s\n",
		name,
		pointRealize.getDiagnostics().getLength() > 0 ?
		pointRealize.getDiagnostics().getString() :
		source->realizationDiagnostic.getValue().getString());
	root->unref();
	return 0;
    }

    BObolCompactInstanceHandle pointHandle;
    BObolCompactInstanceSummary pointSummary;
    if (!source->hasCompactInstanceIndex() ||
	source->getCompactInstanceCount() != 1 ||
	!source->getCompactInstanceHandle(0, pointHandle) ||
	!source->getCompactInstanceSummary(pointHandle, pointSummary) ||
	!pointSummary.pointGeometry || pointSummary.wireGeometry ||
	pointSummary.meshGeometry || source->getRealizedShapeCount() != 0) {
	fprintf(stderr, "%s shaded point-attribute variant did not use compact point geometry\n", name);
	root->unref();
	return 0;
	}

    const float extent = (expectScale && expectedScale > 0.0f) ?
			 expectedScale : 0.0f;
    SbVec3f expectedMin(expectedPoint[0] - extent,
			expectedPoint[1] - extent,
			expectedPoint[2] - extent);
    SbVec3f expectedMax(expectedPoint[0] + extent,
			expectedPoint[1] + extent,
			expectedPoint[2] + extent);

    SoGetBoundingBoxAction bboxAction(viewport);
    bboxAction.apply(root);
    SbBox3f bbox = bboxAction.getBoundingBox();
    if (bbox.isEmpty() ||
	!nearly_equal(bbox.getMin()[0], expectedMin[0]) ||
	!nearly_equal(bbox.getMin()[1], expectedMin[1]) ||
	!nearly_equal(bbox.getMin()[2], expectedMin[2]) ||
	!nearly_equal(bbox.getMax()[0], expectedMax[0]) ||
	!nearly_equal(bbox.getMax()[1], expectedMax[1]) ||
	!nearly_equal(bbox.getMax()[2], expectedMax[2])) {
	fprintf(stderr, "%s shaded point-attribute variant bounding box is wrong\n", name);
	root->unref();
	return 0;
    }

    SoBRLExportAction pointExport;
    pointExport.apply(root);
    if (pointExport.getLineCount() != 0 ||
	pointExport.getTriangleCount() != 0 ||
	pointExport.getPointCount() != 1 ||
	export_point_path_count(pointExport, fullPath.getString()) != 1 ||
	pointExport.getBounds().isEmpty()) {
	fprintf(stderr, "%s shaded point-attribute variant export did not preserve point identity\n", name);
	root->unref();
	return 0;
    }
    const SoBRLExportAction::PointRecord &record = pointExport.getPoint(0);
    if (record.primitiveIndex != 0 ||
	!BU_STR_EQUAL(record.path.getString(), fullPath.getString()) ||
	(record.pointColorValid ? 1 : 0) != expectColor ||
	(record.pointScaleValid ? 1 : 0) != expectScale ||
	(record.pointNormalValid ? 1 : 0) != expectNormal ||
	(expectColor &&
	 (!nearly_equal(record.pointColor[0], expectedColor[0]) ||
	  !nearly_equal(record.pointColor[1], expectedColor[1]) ||
	  !nearly_equal(record.pointColor[2], expectedColor[2]))) ||
	(expectScale && !nearly_equal(record.pointScale, expectedScale)) ||
	(expectNormal &&
	 (!nearly_equal(record.pointNormal[0], expectedNormal[0]) ||
	  !nearly_equal(record.pointNormal[1], expectedNormal[1]) ||
	  !nearly_equal(record.pointNormal[2], expectedNormal[2])))) {
	fprintf(stderr, "%s shaded point-attribute variant export record is wrong\n", name);
	root->unref();
	return 0;
    }

    SbBox3f exportBounds = pointExport.getBounds();
    if (!nearly_equal(exportBounds.getMin()[0], expectedMin[0]) ||
	!nearly_equal(exportBounds.getMin()[1], expectedMin[1]) ||
	!nearly_equal(exportBounds.getMin()[2], expectedMin[2]) ||
	!nearly_equal(exportBounds.getMax()[0], expectedMax[0]) ||
	!nearly_equal(exportBounds.getMax()[1], expectedMax[1]) ||
	!nearly_equal(exportBounds.getMax()[2], expectedMax[2])) {
	fprintf(stderr, "%s shaded point-attribute variant export bounds are wrong\n", name);
	root->unref();
	return 0;
    }

    root->unref();
    return 1;
}

int
main(int UNUSED(argc), const char **UNUSED(argv))
{
    bu_setprogname("test_bobol_prototype");
    PrototypeTiming timing;

    bobol_init(NULL);
    PrototypeContextManager prototypeManager;
    bobol_init(&prototypeManager);
    if (SoDB::getContextManager() != &prototypeManager)
	FAIL("bobol_init should update the context manager after null initialization");

    SoSeparator *root = new SoSeparator;
    root->ref();

    SoBRLDatabaseSource *source = new SoBRLDatabaseSource;
    source->path = "/prototype/arb8";
    source->sourceRevision = 3;
    root->addChild(source);

    if (!source->needsRealization())
	FAIL("new source should start stale");

    SoBRLRealizeAction realize;
    realize.apply(root);
    if (realize.getVisitedSourceCount() != 1)
	FAIL("realize action should visit one database source");
    if (realize.getRealizedSourceCount() != 1)
	FAIL("realize action should realize the stale source");
    if (source->needsRealization())
	FAIL("source should be clean after realization");
    if (source->realizationStatus.getValue() != SoBRLDatabaseSource::REALIZED)
	FAIL("source realization status should be REALIZED");

    SoBRLVListShape *shape = source->getRealizedShape();
    if (!shape)
	FAIL("source should own a realized Obol vlist shape child");
    if (shape->getSegmentCount() != 4)
	FAIL("prototype wireframe should have four line segments");
    if (!shape->isOfType(SoBRLVListShape::getClassTypeId()))
	FAIL("realized child should have native Obol type identity");

    const float halfExtent = 1.75f;
    SbViewportRegion viewport(100, 100);
    SoGetBoundingBoxAction bboxAction(viewport);
    bboxAction.apply(root);
    SbBox3f bbox = bboxAction.getBoundingBox();
    if (bbox.isEmpty())
	FAIL("realized source should contribute a bounding box");
    if (!nearly_equal(bbox.getMin()[0], -halfExtent) ||
	!nearly_equal(bbox.getMax()[0], halfExtent) ||
	!nearly_equal(bbox.getMin()[1], -halfExtent) ||
	!nearly_equal(bbox.getMax()[1], halfExtent))
	FAIL("bounding box should come from realized Obol geometry");

    SoRayPickAction pickAction(viewport);
    pickAction.setRay(SbVec3f(0.0f, -halfExtent, 5.0f), SbVec3f(0.0f, 0.0f, -1.0f));
    pickAction.apply(root);
    const SoPickedPoint *pickedPoint = pickAction.getPickedPoint();
    if (!pickedPoint)
	FAIL("ray pick should hit realized vlist shape");

    const SoDetail *rawDetail = pickedPoint->getDetail(shape);
    if (!rawDetail || !rawDetail->isOfType(SoBRLPickDetail::getClassTypeId()))
	FAIL("pick should return a BRL-CAD Obol pick detail");

    const SoBRLPickDetail *pickDetail = static_cast<const SoBRLPickDetail *>(rawDetail);
    if (bu_strcmp(pickDetail->getPath().getString(), "/prototype/arb8") != 0)
	FAIL("pick detail should preserve database path identity");
    if (pickDetail->getPrimitiveKind() != SoBRLPickDetail::LINE_SEGMENT)
	FAIL("pick detail should identify a line segment");

    SoBRLSnapAction snapAction;
    snapAction.setQueryPoint(SbVec3f(halfExtent, 0.2f, 0.0f));
    snapAction.setTolerance(0.3f);
    snapAction.apply(root);
    if (!snapAction.hasCandidate())
	FAIL("snap action should find a vlist line candidate");
    if (snapAction.getKind() != SoBRLSnapAction::LINE_NEAREST)
	FAIL("snap action should prefer nearest point on line for this query");
    if (bu_strcmp(snapAction.getPath().getString(), "/prototype/arb8") != 0)
	FAIL("snap action should preserve database path identity");
    if (!nearly_equal(snapAction.getPoint()[0], halfExtent) ||
	!nearly_equal(snapAction.getPoint()[1], 0.2f))
	FAIL("snap point should lie on the realized vertical segment");

    SoBRLSnapAction excludedSnap;
    excludedSnap.setExcludedPath(SbString("/prototype/arb8"));
    excludedSnap.setQueryPoint(SbVec3f(halfExtent, 0.2f, 0.0f));
    excludedSnap.setTolerance(0.3f);
    excludedSnap.apply(root);
    if (excludedSnap.hasCandidate() ||
	bu_strcmp(excludedSnap.getExcludedPath().getString(),
	    "/prototype/arb8") != 0)
	FAIL("snap action should exclude the active source path");
    excludedSnap.clearExcludedPath();
    excludedSnap.apply(root);
    if (!excludedSnap.hasCandidate())
	FAIL("clearing the excluded path should restore snap candidates");

    SoBRLSnapAction midpointSnap;
    midpointSnap.setEnabledKinds(SoBRLSnapAction::MIDPOINT);
    midpointSnap.setQueryPoint(SbVec3f(0.0f, -halfExtent, 0.0f));
    midpointSnap.setTolerance(0.1f);
    midpointSnap.apply(root);
    if (!midpointSnap.hasCandidate() ||
	midpointSnap.getKind() != SoBRLSnapAction::MIDPOINT ||
	bu_strcmp(midpointSnap.getPath().getString(), "/prototype/arb8") != 0 ||
	!nearly_equal(midpointSnap.getPoint()[0], 0.0f) ||
	!nearly_equal(midpointSnap.getPoint()[1], -halfExtent))
	FAIL("snap action should support explicit midpoint-only policy");

    SoBRLSnapAction centerSnap;
    centerSnap.setEnabledKinds(SoBRLSnapAction::CENTER);
    centerSnap.setQueryPoint(SbVec3f(0.0f, 0.0f, 0.0f));
    centerSnap.setTolerance(0.1f);
    centerSnap.apply(root);
    if (!centerSnap.hasCandidate() ||
	centerSnap.getKind() != SoBRLSnapAction::CENTER ||
	bu_strcmp(centerSnap.getPath().getString(), "/prototype/arb8") != 0 ||
	!nearly_equal(centerSnap.getPoint()[0], 0.0f) ||
	!nearly_equal(centerSnap.getPoint()[1], 0.0f))
	FAIL("snap action should support explicit center-only policy");

    SoBRLSnapAction planeSnap;
    planeSnap.setEnabledKinds(SoBRLSnapAction::CONSTRUCTION_PLANE);
    planeSnap.setConstructionPlane(SbVec3f(0.0f, 0.0f, 0.0f),
				   SbVec3f(0.0f, 0.0f, 1.0f),
				   SbString("construction::workplane"));
    planeSnap.setQueryPoint(SbVec3f(0.4f, 0.6f, 2.0f));
    planeSnap.setTolerance(2.1f);
    planeSnap.apply(root);
    if (!planeSnap.hasCandidate() ||
	planeSnap.getKind() != SoBRLSnapAction::CONSTRUCTION_PLANE ||
	bu_strcmp(planeSnap.getPath().getString(), "construction::workplane") != 0 ||
	!nearly_equal(planeSnap.getPoint()[0], 0.4f) ||
	!nearly_equal(planeSnap.getPoint()[1], 0.6f) ||
	!nearly_equal(planeSnap.getPoint()[2], 0.0f))
	FAIL("snap action should support opt-in construction-plane policy");

    SoBRLSnapAction prioritySnap;
    prioritySnap.setPriorityPolicy(SoBRLSnapAction::FEATURE_PRIORITY);
    prioritySnap.setQueryPoint(SbVec3f(0.0f, -halfExtent, 0.0f));
    prioritySnap.setTolerance(0.1f);
    prioritySnap.apply(root);
    if (!prioritySnap.hasCandidate() ||
	prioritySnap.getKind() != SoBRLSnapAction::MIDPOINT)
	FAIL("snap action should use feature priority to break equal-distance candidates");

    SoBRLMeasureAction measureAction;
    measureAction.setQueryPoint(SbVec3f(halfExtent, 0.2f, 0.0f));
    measureAction.apply(root);
    if (!measureAction.hasSegments())
	FAIL("measure action should find realized vlist segments");
    if (measureAction.getShapeCount() != 1 || measureAction.getSegmentCount() != 4)
	FAIL("measure action should count synthetic source geometry");
    if (!nearly_equal(measureAction.getTotalLength(), 14.0f))
	FAIL("measure action should total synthetic wireframe length");
    bbox = measureAction.getBounds();
    if (bbox.isEmpty() ||
	!nearly_equal(bbox.getMin()[0], -halfExtent) ||
	!nearly_equal(bbox.getMax()[0], halfExtent) ||
	!nearly_equal(bbox.getMin()[1], -halfExtent) ||
	!nearly_equal(bbox.getMax()[1], halfExtent))
	FAIL("measure action should report synthetic source bounds");
    if (!measureAction.hasNearestSegment() ||
	bu_strcmp(measureAction.getNearestPath().getString(), "/prototype/arb8") != 0 ||
	!nearly_equal(measureAction.getNearestPoint()[0], halfExtent) ||
	!nearly_equal(measureAction.getNearestPoint()[1], 0.2f))
	FAIL("measure action should report nearest synthetic segment identity and point");

    SoBRLExportAction summaryExport;
    summaryExport.setRecordStorageEnabled(FALSE);
    summaryExport.apply(root);
    if (summaryExport.isRecordStorageEnabled() ||
	summaryExport.getLineCount() != shape->getSegmentCount() ||
	summaryExport.getPointCount() != 0 ||
	summaryExport.getTriangleCount() != 0 ||
	summaryExport.getBounds().isEmpty())
	FAIL("export summary mode should count realized lines without storing records");

    SoBRLMeasureAction angleMeasure;
    angleMeasure.setQueryPoint(SbVec3f(halfExtent, halfExtent, 0.0f));
    angleMeasure.apply(root);
    if (!angleMeasure.hasAngle() ||
	bu_strcmp(angleMeasure.getAnglePath().getString(), "/prototype/arb8") != 0 ||
	!nearly_equal(angleMeasure.getAngleDegrees(), 90.0f) ||
	!nearly_equal(angleMeasure.getAnglePoint()[0], halfExtent) ||
	!nearly_equal(angleMeasure.getAnglePoint()[1], halfExtent) ||
	angleMeasure.getAnglePrimitiveIndexA() < 0 ||
	angleMeasure.getAnglePrimitiveIndexB() < 0)
	FAIL("measure action should report connected-segment corner angles");

    SoBRLMeasureAction noAngleMeasure;
    noAngleMeasure.setAngleComputationEnabled(FALSE);
    noAngleMeasure.setQueryPoint(SbVec3f(halfExtent, halfExtent, 0.0f));
    noAngleMeasure.apply(root);
    if (noAngleMeasure.isAngleComputationEnabled() ||
	!noAngleMeasure.hasSegments() ||
	noAngleMeasure.getSegmentCount() != 4 ||
	noAngleMeasure.hasAngle())
	FAIL("measure action should allow count-only callers to skip connected-angle search");

    {
	SoBRLDatabaseSource *clearSource = new SoBRLDatabaseSource;
	clearSource->ref();
	clearSource->path = "/prototype/clear-primary";
	SoBRLVListShape *primaryLine = new SoBRLVListShape;
	SbVec3f clearLinePoints[2] = {
	    SbVec3f(0.0f, 0.0f, 0.0f),
	    SbVec3f(1.0f, 0.0f, 0.0f)
	};
	int32_t clearLineCommands[2] = {
	    SoBRLVListShape::MOVE,
	    SoBRLVListShape::DRAW
	};
	primaryLine->recordRole = "database";
	primaryLine->setLineSet(clearLinePoints, clearLineCommands, 2);
	SoBRLMeshShape *primaryMesh = new SoBRLMeshShape;
	SbVec3f clearMeshPoints[3] = {
	    SbVec3f(0.0f, 0.0f, 0.0f),
	    SbVec3f(1.0f, 0.0f, 0.0f),
	    SbVec3f(0.0f, 1.0f, 0.0f)
	};
	int32_t clearMeshTriangles[3] = {0, 1, 2};
	primaryMesh->setIndexedTriangles(clearMeshPoints, 3,
					 clearMeshTriangles, 3);
	SoBRLVListShape *auxLine = new SoBRLVListShape;
	auxLine->recordRole = "auxiliary";
	auxLine->geometryName = "clear-aux";
	auxLine->setLineSet(clearLinePoints, clearLineCommands, 2);
	clearSource->addChild(primaryLine);
	clearSource->addChild(primaryMesh);
	clearSource->addChild(auxLine);

	if (clearSource->getRealizedShapeCount() != 2 ||
	    clearSource->getRealizedMeshCount() != 1)
	    FAIL("clear-geometry setup should have primary and auxiliary realized children");
	if (!clearSource->clearRealizedGeometry(TRUE) ||
	    clearSource->getRealizedShapeCount() != 1 ||
	    clearSource->getRealizedMeshCount() != 0 ||
	    !clearSource->findAuxiliaryVListShape("clear-aux"))
	    FAIL("clearRealizedGeometry should remove primary geometry and preserve auxiliary VLISTs");
	if (!clearSource->clearRealizedGeometry(FALSE) ||
	    clearSource->getNumChildren() != 0)
	    FAIL("clearRealizedGeometry should optionally remove auxiliary children");
	clearSource->unref();
    }

    {
	SoSeparator *publicationRoot = new SoSeparator;
	publicationRoot->ref();
	SoBRLDatabaseSource *publicationSource = new SoBRLDatabaseSource;
	publicationSource->configureDatabaseSourceInstance(
	    "external-primary-key", "/prototype/external-primary",
	    NULL, SoBRLDatabaseSource::WIREFRAME, 7);
	publicationRoot->addChild(publicationSource);
	BObolSceneController publicationScene(publicationRoot);

	SbVec3f auxPoints[2] = {
	    SbVec3f(10.0f, 0.0f, 0.0f),
	    SbVec3f(11.0f, 0.0f, 0.0f)
	};
	int32_t auxCommands[2] = {
	    SoBRLVListShape::MOVE,
	    SoBRLVListShape::DRAW
	};
	if (!publicationSource->setAuxiliaryLineSet("external-aux",
		auxPoints, auxCommands, 2, NULL))
	    FAIL("external publication setup should install auxiliary geometry");

	SbVec3f linePoints[2] = {
	    SbVec3f(-1.0f, -2.0f, 0.0f),
	    SbVec3f(3.0f, 4.0f, 0.0f)
	};
	int32_t lineCommands[2] = {
	    SoBRLVListShape::MOVE,
	    SoBRLVListShape::DRAW
	};
	double preciseLinePoints[6] = {
	    -1.0, -2.0, 0.0,
	    3.0, 4.0, 0.0
	};
	BObolExternalLineSet lineSet;
	lineSet.points = linePoints;
	lineSet.commands = lineCommands;
	lineSet.precisePoints = preciseLinePoints;
	lineSet.count = 2;
	const uint64_t lineStructuralRevision =
	    publicationScene.getStructuralRevision();
	const int linePublication =
	    publicationScene.publishDatabaseSourceInstanceExternalLineSet(
		"external-primary-key", lineSet);
	if (linePublication <= 0) {
	    fprintf(stderr, "external primary line publication: result=%d sources=%d "
		    "lookup=%d\n", linePublication,
		    publicationScene.getDatabaseSourceCount(),
		    publicationScene.findDatabaseSourceInstance(
			"external-primary-key") == publicationSource);
	    FAIL("controller should publish external primary line sets");
	}
	if (publicationScene.getStructuralRevision() <= lineStructuralRevision)
	    FAIL("external primary line publication should advance structural revision");
	if (!publicationSource->findAuxiliaryVListShape("external-aux") ||
	    publicationSource->getRealizedShapeCount() != 2 ||
	    publicationSource->getRealizedMeshCount() != 0)
	    FAIL("external line publication should preserve auxiliary lines and replace primary geometry");

	SoBRLVListShape *primaryLine = NULL;
	for (int i = 0; i < publicationSource->getRealizedShapeCount(); i++) {
	    SoBRLVListShape *candidateShape =
		publicationSource->getRealizedShape(i);
	    if (candidateShape && BU_STR_EQUAL(
		    candidateShape->recordRole.getValue().getString(),
		    "database"))
		primaryLine = candidateShape;
	}
	if (!primaryLine ||
	    !BU_STR_EQUAL(primaryLine->sourceType.getValue().getString(),
			  "line-set") ||
	    !BU_STR_EQUAL(primaryLine->geometryKind.getValue().getString(),
			  "line") ||
	    primaryLine->point.getNum() != 2)
	    FAIL("external line publication should configure primary VLIST metadata");

	BObolDatabaseSourceSummary publicationSummary;
	if (!publicationSource->getSummary(publicationSummary) ||
	    !publicationSummary.valid ||
	    publicationSummary.realizationStatus !=
	    SoBRLDatabaseSource::REALIZED ||
	    publicationSummary.stale ||
	    publicationSummary.realizationRoleFlags !=
	    SoBRLDatabaseSource::REALIZATION_ROLE_EXTERNAL ||
	    !publicationSummary.sourceBoundsValid ||
	    !nearly_equal(publicationSummary.sourceBounds.getMin()[0],
			  -1.0f) ||
	    !nearly_equal(publicationSummary.sourceBounds.getMax()[1],
			  4.0f))
	    FAIL("external line publication should own source bounds and realization state");

	SbVec3f meshPoints[3] = {
	    SbVec3f(0.0f, 0.0f, 1.0f),
	    SbVec3f(2.0f, 0.0f, 1.0f),
	    SbVec3f(0.0f, 2.0f, 1.0f)
	};
	int32_t meshIndices[3] = {0, 1, 2};
	BObolExternalTriangleMesh triangleMesh;
	triangleMesh.points = meshPoints;
	triangleMesh.pointCount = 3;
	triangleMesh.indices = meshIndices;
	triangleMesh.indexCount = 3;
	if (publicationScene.publishDatabaseSourceInstanceExternalTriangleMesh(
		"external-primary-key", triangleMesh) <= 0)
	    FAIL("controller should publish external primary triangle meshes");
	if (!publicationSource->findAuxiliaryVListShape("external-aux") ||
	    publicationSource->getRealizedShapeCount() != 1 ||
	    publicationSource->getRealizedMeshCount() != 1)
	    FAIL("external mesh publication should replace primary VLISTs and preserve auxiliary lines");

	SoBRLMeshShape *primaryMesh = publicationSource->getRealizedMesh();
	if (!primaryMesh ||
	    !BU_STR_EQUAL(primaryMesh->sourceType.getValue().getString(),
			  "indexed-face-set") ||
	    !BU_STR_EQUAL(primaryMesh->geometryKind.getValue().getString(),
			  "surface") ||
	    primaryMesh->getTriangleCount() != 1)
	    FAIL("external mesh publication should configure primary mesh metadata");

	if (publicationScene.clearDatabaseSourceInstanceExternalPrimaryGeometry(
		"external-primary-key") <= 0)
	    FAIL("controller should clear external primary geometry");
	if (!publicationSource->findAuxiliaryVListShape("external-aux") ||
	    publicationSource->getRealizedShapeCount() != 1 ||
	    publicationSource->getRealizedMeshCount() != 1)
	    FAIL("external primary clear should preserve auxiliary geometry");
	if (publicationSource->getRealizedMesh() != primaryMesh ||
	    primaryMesh->point.getNum() != 0 ||
	    primaryMesh->coordIndex.getNum() != 0)
	    FAIL("external primary clear should retain and empty primary mesh geometry");
	if (!publicationSource->getSummary(publicationSummary) ||
	    publicationSummary.sourceBoundsValid ||
	    publicationSummary.realizationStatus !=
	    SoBRLDatabaseSource::REALIZED ||
	    publicationSummary.realizationRoleFlags !=
	    SoBRLDatabaseSource::REALIZATION_ROLE_EXTERNAL)
	    FAIL("external primary clear should clear bounds and keep source current");
	publicationRoot->unref();
    }

    {
	SoSeparator *sparseAngleRoot = new SoSeparator;
	sparseAngleRoot->ref();
	SoBRLVListShape *sparseAngleShape = new SoBRLVListShape;
	sparseAngleShape->sourcePath = "/prototype/sparse-angle-bucket";

	std::vector<SbVec3f> sparseAnglePoints;
	std::vector<int32_t> sparseAngleCommands;
	const int disconnectedSegmentCount = 256;
	for (int i = 0; i < disconnectedSegmentCount; i++) {
	    float x = 100.0f + static_cast<float>(i) * 3.0f;
	    float y = static_cast<float>(i % 17) * 2.0f;
	    sparseAnglePoints.push_back(SbVec3f(x, y, 0.0f));
	    sparseAngleCommands.push_back(SoBRLVListShape::MOVE);
	    sparseAnglePoints.push_back(SbVec3f(x + 1.0f, y, 0.0f));
	    sparseAngleCommands.push_back(SoBRLVListShape::DRAW);
	}
	sparseAnglePoints.push_back(SbVec3f(0.0f, 0.0f, 0.0f));
	sparseAngleCommands.push_back(SoBRLVListShape::MOVE);
	sparseAnglePoints.push_back(SbVec3f(1.0f, 0.0f, 0.0f));
	sparseAngleCommands.push_back(SoBRLVListShape::DRAW);
	sparseAnglePoints.push_back(SbVec3f(1.0f, 1.0f, 0.0f));
	sparseAngleCommands.push_back(SoBRLVListShape::DRAW);

	sparseAngleShape->setLineSet(&sparseAnglePoints[0],
				     &sparseAngleCommands[0],
				     static_cast<int>(sparseAnglePoints.size()));
	sparseAngleRoot->addChild(sparseAngleShape);

	SoBRLMeasureAction sparseAngleMeasure;
	sparseAngleMeasure.setQueryPoint(SbVec3f(1.0f, 0.0f, 0.0f));
	sparseAngleMeasure.apply(sparseAngleRoot);
	if (!sparseAngleMeasure.hasSegments() ||
	    sparseAngleMeasure.getSegmentCount() != disconnectedSegmentCount + 2 ||
	    !sparseAngleMeasure.hasAngle() ||
	    bu_strcmp(sparseAngleMeasure.getAnglePath().getString(),
		   "/prototype/sparse-angle-bucket") != 0 ||
	    !nearly_equal(sparseAngleMeasure.getAngleDegrees(), 90.0f) ||
	    !nearly_equal(sparseAngleMeasure.getAnglePoint()[0], 1.0f) ||
	    !nearly_equal(sparseAngleMeasure.getAnglePoint()[1], 0.0f))
	    FAIL("sparse bucketed angle measure should find the connected corner");

	sparseAngleRoot->unref();
    }

    source->sourceRevision = 4;
    if (!source->needsRealization() ||
	source->realizationStatus.getValue() != SoBRLDatabaseSource::UNREALIZED ||
	!source->stale.getValue())
	FAIL("database source field changes should mark realized geometry stale");
    SoBRLRealizeAction reRealize;
    reRealize.apply(root);
    if (reRealize.getRealizedSourceCount() != 1 ||
	source->needsRealization() ||
	source->realizedRevision.getValue() != 4)
	FAIL("realize action should refresh a source invalidated by field sensors");

    {
	SoPerspectiveCamera *camera = new SoPerspectiveCamera;
	BObolViewController viewController(root, camera);
	if (viewController.getSceneRoot() != root ||
	    viewController.getRenderRoot() == NULL ||
	    viewController.getRenderSceneRoot() == NULL ||
	    viewController.getViewport()->getSceneGraph() != viewController.getRenderSceneRoot() ||
	    viewController.getRenderManager()->getSceneGraph() != viewController.getRenderRoot() ||
	    viewController.getRenderManager()->getCamera() != camera ||
	    viewController.getCamera() != camera ||
	    viewController.getViewport()->getCamera() != camera ||
	    viewController.getSceneController()->getSceneRoot() != root)
	    FAIL("view controller should expose the Obol scene root, viewport, and camera");
	viewController.clearRenderRequest();
	if (viewController.isRenderRequested())
	    FAIL("view controller should clear render requests");
	viewController.setViewportSize(320, 240);
	SbString renderReason;
	if (!viewController.isRenderRequested() ||
	    bu_strcmp(viewController.getRenderReason().getString(), "viewport-size") != 0 ||
	    viewController.getViewportRegion().getWindowSize()[0] != 320 ||
	    viewController.getViewportRegion().getWindowSize()[1] != 240 ||
	    viewController.getViewport()->getViewportRegion().getWindowSize()[0] != 320 ||
	    viewController.getViewport()->getViewportRegion().getWindowSize()[1] != 240 ||
	    viewController.getRenderManager()->getViewportRegion().getWindowSize()[0] != 320 ||
	    viewController.getRenderManager()->getViewportRegion().getWindowSize()[1] != 240)
	    FAIL("view controller should track viewport-driven render requests");
	if (!viewController.consumeRenderRequest(&renderReason) ||
	    bu_strcmp(renderReason.getString(), "viewport-size") != 0 ||
	    viewController.isRenderRequested() ||
	    viewController.consumeRenderRequest(NULL))
	    FAIL("view controller should consume render requests atomically");
	SbBool lodCapacityRelevant = TRUE;
	SbBool lodPlanningRelevant = TRUE;
	viewController.requestPresentationRender("selection-style");
	if (!viewController.consumeRenderRequest(&renderReason,
		&lodCapacityRelevant, &lodPlanningRelevant) ||
	    lodCapacityRelevant || lodPlanningRelevant ||
	    bu_strcmp(renderReason.getString(), "selection-style") != 0)
	    FAIL("presentation-only requests should not become LoD work");
	viewController.requestPresentationRender("selection-style");
	viewController.requestLodCapacityRender("lod-cut");
	if (!viewController.consumeRenderRequest(NULL,
		&lodCapacityRelevant, &lodPlanningRelevant) ||
	    !lodCapacityRelevant || !lodPlanningRelevant)
	    FAIL("a coalesced LoD request should preserve LoD relevance");
	viewController.requestLodCapacityRender("lod-cut");
	viewController.requestPresentationRender("selection-style");
	if (!viewController.consumeRenderRequest(NULL,
		&lodCapacityRelevant, &lodPlanningRelevant) ||
	    !lodCapacityRelevant || !lodPlanningRelevant)
	    FAIL("a presentation repaint should not mask pending LoD work");
	if (viewController.renderPending(FALSE, FALSE, NULL) ||
	    viewController.isRenderRequested())
	    FAIL("view controller renderPending should be a no-op without queued work");
	viewController.clearRenderRequest();
	source->sourceRevision = 8;
	if (!viewController.realizePending() ||
	    viewController.getLastVisitedSourceCount() != 1 ||
	    viewController.getLastRealizedSourceCount() != 1 ||
	    source->realizedSourceRevision.getValue() != 8 ||
	    !viewController.isRenderRequested())
	    FAIL("view controller should delegate realization and request redraws");
    }

    root->unref();
    timing.checkpoint("synthetic source/controller");

    root = new SoSeparator;
    root->ref();

    source = new SoBRLDatabaseSource;
    source->path = "/sensor/source";
    source->sourceRevision = 1;
    root->addChild(source);

    BObolSceneController sensorController(root);
    if (!sensorController.realizePending())
	FAIL("scene controller should realize sensor test source");
    if (source->needsRealization() ||
	source->realizedSourceRevision.getValue() != 1)
	FAIL("sensor test source should start realized");

    struct source_sensor_update_data sensorData;
    sensorData.source = source;
    sensorData.sourceRevision = 6;
    sensorData.fired = 0;

    SoOneShotSensor dynamicUpdate(source_sensor_update_cb, &sensorData);
    dynamicUpdate.schedule();
    SoDB::getSensorManager()->processDelayQueue(TRUE);
    SoDB::getSensorManager()->processDelayQueue(TRUE);

    if (sensorData.fired != 1 ||
	source->sourceRevision.getValue() != 6)
	FAIL("Obol one-shot sensor should mutate BRL-CAD scene node fields");
    if (!source->needsRealization() ||
	source->staleReason.getValue() != SoBRLDatabaseSource::STALE_SOURCE)
	FAIL("sensor-driven source field mutation should mark the source stale");
    if (!sensorController.realizePending() ||
	sensorController.getLastRealizedSourceCount() != 1 ||
	source->needsRealization() ||
	source->realizedSourceRevision.getValue() != 6)
	FAIL("scene controller should refresh sensor-invalidated source state");

    SoGetBoundingBoxAction sensorBBoxAction(viewport);
    sensorBBoxAction.apply(root);
    bbox = sensorBBoxAction.getBoundingBox();
    if (bbox.isEmpty() ||
	!nearly_equal(bbox.getMin()[0], -1.5f) ||
	!nearly_equal(bbox.getMax()[0], 1.5f) ||
	!nearly_equal(bbox.getMin()[1], -1.5f) ||
	!nearly_equal(bbox.getMax()[1], 1.5f))
	FAIL("sensor-driven realization should publish updated Obol geometry");

    root->unref();
    timing.checkpoint("scene controller refresh");

    root = new SoSeparator;
    root->ref();

    SoBRLDatabaseSource *leftSource = new SoBRLDatabaseSource;
    leftSource->path = "/controller/left";
    leftSource->sourceRevision = 1;
    root->addChild(leftSource);

    SoBRLDatabaseSource *rightSource = new SoBRLDatabaseSource;
    rightSource->path = "/controller/right";
    rightSource->sourceRevision = 2;
    root->addChild(rightSource);

    {
	BObolSceneController controller(root);
	if (!controller.realizePending())
	    FAIL("scene controller should realize a valid scene");
	if (controller.getLastVisitedSourceCount() != 2 ||
	    controller.getLastRealizedSourceCount() != 2 ||
	    controller.getLastFailedSourceCount() != 0)
	    FAIL("scene controller should report initial source realization diagnostics");
	if (leftSource->needsRealization() || rightSource->needsRealization())
	    FAIL("scene controller should leave realized sources current");
	if (leftSource->staleReason.getValue() != SoBRLDatabaseSource::STALE_NONE ||
	    rightSource->staleReason.getValue() != SoBRLDatabaseSource::STALE_NONE)
	    FAIL("scene controller realization should clear stale reasons");

	if (!controller.realizePending())
	    FAIL("scene controller should allow no-op update passes");
	if (controller.getLastVisitedSourceCount() != 2 ||
	    controller.getLastRealizedSourceCount() != 0)
	    FAIL("scene controller should not refresh clean sources");

	leftSource->inputsRevision = 5;
	if (!leftSource->needsRealization() ||
	    rightSource->needsRealization() ||
	    leftSource->staleReason.getValue() != SoBRLDatabaseSource::STALE_INPUTS)
	    FAIL("source input revision change should invalidate only that source");
	if (!controller.realizePending())
	    FAIL("scene controller should refresh field-invalidated source");
	if (controller.getLastVisitedSourceCount() != 2 ||
	    controller.getLastRealizedSourceCount() != 1 ||
	    controller.getLastFailedSourceCount() != 0)
	    FAIL("scene controller should report partial source refresh");
	if (leftSource->needsRealization() ||
	    leftSource->realizedInputsRevision.getValue() != 5 ||
	    rightSource->realizedInputsRevision.getValue() != 0)
	    FAIL("partial source refresh should update only the stale source revisions");
    }

    rightSource->viewRevision = 7;
    {
	BObolSceneController rebuiltController(root);
	if (!rebuiltController.realizePending())
	    FAIL("rebuilt scene controller should realize from the existing Obol scene");
	if (rebuiltController.getLastVisitedSourceCount() != 2 ||
	    rebuiltController.getLastRealizedSourceCount() != 1)
	    FAIL("rebuilt scene controller should use scene-node stale state, not controller side tables");
	if (rightSource->needsRealization() ||
	    rightSource->realizedViewRevision.getValue() != 7 ||
	    rightSource->staleReason.getValue() != SoBRLDatabaseSource::STALE_NONE)
	    FAIL("rebuilt scene controller should clear view-revision invalidation");
    }

    root->unref();
    timing.checkpoint("edit preview");

    root = new SoSeparator;
    root->ref();

    SoBRLEditPreview *preview = new SoBRLEditPreview;
    preview->previewId = "preview::drag-box";
    preview->markSourceRevision(4);
    preview->markInputsRevision(2);
    if (!preview->needsRealization())
	FAIL("edit preview should become stale after revision changes");

    SbVec3f previewPoints[5] = {
	SbVec3f(-1.0f, -1.0f, 0.0f),
	SbVec3f(1.0f, -1.0f, 0.0f),
	SbVec3f(1.0f,  1.0f, 0.0f),
	SbVec3f(-1.0f,  1.0f, 0.0f),
	SbVec3f(-1.0f, -1.0f, 0.0f)
    };
    int32_t previewCommands[5] = {
	SoBRLVListShape::MOVE,
	SoBRLVListShape::DRAW,
	SoBRLVListShape::DRAW,
	SoBRLVListShape::DRAW,
	SoBRLVListShape::DRAW
    };
    SbMatrix previewMatrix;
    previewMatrix.setTranslate(SbVec3f(40.0f, 0.0f, 0.0f));
    SoBRLVListShape *previewShape = preview->setTransformedLineSet(
					"preview::drag-box/outline", previewMatrix, previewPoints, previewCommands, 5);
    if (!previewShape)
	FAIL("edit preview should accept transformed line geometry");
    if (preview->needsRealization())
	FAIL("edit preview should be current after publishing geometry");
    if (preview->previewStatus.getValue() != SoBRLEditPreview::CURRENT)
	FAIL("edit preview status should be CURRENT after publishing geometry");
    if (preview->realizedSourceRevision.getValue() != 4 ||
	preview->realizedInputsRevision.getValue() != 2)
	FAIL("edit preview should synchronize realized revision fields");
    if (bu_strcmp(previewShape->editIntentId.getValue().getString(),
	       "preview::drag-box") != 0 ||
	bu_strcmp(previewShape->editIntentRole.getValue().getString(),
	       "preview") != 0 ||
	!previewShape->editEmphasis.getValue())
	FAIL("edit preview should publish typed edit-intent metadata");
    if (!shape_extents_match(previewShape, -1.0f, 1.0f, -1.0f, 1.0f, 0.0f, 0.0f))
	FAIL("edit preview shape should keep local coordinates under Obol transform nodes");
    root->addChild(preview);

    SoGetBoundingBoxAction previewBBoxAction(viewport);
    previewBBoxAction.apply(root);
    bbox = previewBBoxAction.getBoundingBox();
    if (bbox.isEmpty())
	FAIL("edit preview should contribute an Obol bounding box");
    if (!nearly_equal(bbox.getMin()[0], 39.0f) ||
	!nearly_equal(bbox.getMax()[0], 41.0f) ||
	!nearly_equal(bbox.getMin()[1], -1.0f) ||
	!nearly_equal(bbox.getMax()[1], 1.0f))
	FAIL("edit preview bounding box should reflect its Obol transform");

    SoRayPickAction previewPick(viewport);
    previewPick.setRay(SbVec3f(40.0f, -1.0f, 5.0f), SbVec3f(0.0f, 0.0f, -1.0f));
    previewPick.apply(root);
    pickedPoint = previewPick.getPickedPoint();
    if (!pickedPoint)
	FAIL("edit preview ray pick should hit transformed preview geometry");
    rawDetail = pickedPoint->getDetail(previewShape);
    if (!rawDetail || !rawDetail->isOfType(SoBRLPickDetail::getClassTypeId()))
	FAIL("edit preview pick should return a BRL-CAD Obol pick detail");
    pickDetail = static_cast<const SoBRLPickDetail *>(rawDetail);
    if (bu_strcmp(pickDetail->getPath().getString(), "preview::drag-box/outline") != 0 ||
	bu_strcmp(pickDetail->getEditIntentId().getString(),
	       "preview::drag-box") != 0 ||
	bu_strcmp(pickDetail->getEditIntentRole().getString(),
	       "preview") != 0)
	FAIL("edit preview pick should preserve preview and edit-intent identity");

    SoBRLSnapAction previewSnap;
    previewSnap.setQueryPoint(SbVec3f(41.0f, 0.2f, 0.0f));
    previewSnap.setTolerance(0.3f);
    previewSnap.apply(root);
    if (!previewSnap.hasCandidate())
	FAIL("edit preview snap should find transformed preview geometry");
    if (bu_strcmp(previewSnap.getPath().getString(), "preview::drag-box/outline") != 0)
	FAIL("edit preview snap should preserve preview identity");
    if (bu_strcmp(previewSnap.getEditIntentId().getString(), "preview::drag-box") != 0 ||
	bu_strcmp(previewSnap.getEditIntentRole().getString(), "preview") != 0)
	FAIL("edit preview snap should preserve edit-intent metadata");
    if (!nearly_equal(previewSnap.getPoint()[0], 41.0f) ||
	!nearly_equal(previewSnap.getPoint()[1], 0.2f))
	FAIL("edit preview snap point should be in transformed model coordinates");

    SoBRLMeasureAction previewMeasure;
    previewMeasure.setQueryPoint(SbVec3f(41.0f, 0.2f, 0.0f));
    previewMeasure.apply(root);
    if (!previewMeasure.hasSegments() ||
	previewMeasure.getShapeCount() != 1 ||
	previewMeasure.getSegmentCount() != 4)
	FAIL("edit preview measure should find transformed preview segments");
    if (!nearly_equal(previewMeasure.getTotalLength(), 8.0f))
	FAIL("edit preview measure should total transformed preview wire length");
    bbox = previewMeasure.getBounds();
    if (bbox.isEmpty() ||
	!nearly_equal(bbox.getMin()[0], 39.0f) ||
	!nearly_equal(bbox.getMax()[0], 41.0f) ||
	!nearly_equal(bbox.getMin()[1], -1.0f) ||
	!nearly_equal(bbox.getMax()[1], 1.0f))
	FAIL("edit preview measure should report transformed bounds");
    if (!previewMeasure.hasNearestSegment() ||
	bu_strcmp(previewMeasure.getNearestPath().getString(), "preview::drag-box/outline") != 0 ||
	!nearly_equal(previewMeasure.getNearestPoint()[0], 41.0f) ||
	!nearly_equal(previewMeasure.getNearestPoint()[1], 0.2f))
	FAIL("edit preview measure should report transformed preview identity");
    if (bu_strcmp(previewMeasure.getNearestEditIntentId().getString(), "preview::drag-box") != 0 ||
	bu_strcmp(previewMeasure.getNearestEditIntentRole().getString(), "preview") != 0)
	FAIL("edit preview measure should preserve edit-intent metadata");

    SoBRLExportAction previewExport;
    previewExport.apply(root);
    if (previewExport.getLineCount() != 4)
	FAIL("edit preview export should collect transformed line records");
    if (export_path_count(previewExport, "preview::drag-box/outline") != 4)
	FAIL("edit preview export should preserve preview line identity");
    if (!nearly_equal(previewExport.getLine(0).a[0], 39.0f) ||
	!nearly_equal(previewExport.getLine(0).b[0], 41.0f))
	FAIL("edit preview export should apply Obol transform state");
    if (!previewExport.getLine(0).editEmphasis ||
	bu_strcmp(previewExport.getLine(0).editIntentId.getString(),
	       "preview::drag-box") != 0 ||
	bu_strcmp(previewExport.getLine(0).editIntentRole.getString(),
	       "preview") != 0)
	FAIL("edit preview export should preserve edit-intent metadata");

    SbVec3f replacementPoints[5] = {
	SbVec3f(-2.0f, -0.5f, 0.0f),
	SbVec3f(2.0f, -0.5f, 0.0f),
	SbVec3f(2.0f,  0.5f, 0.0f),
	SbVec3f(-2.0f,  0.5f, 0.0f),
	SbVec3f(-2.0f, -0.5f, 0.0f)
    };
    int32_t replacementCommands[5] = {
	SoBRLVListShape::MOVE,
	SoBRLVListShape::DRAW,
	SoBRLVListShape::DRAW,
	SoBRLVListShape::DRAW,
	SoBRLVListShape::DRAW
    };
    SbMatrix replacementMatrix;
    replacementMatrix.setTranslate(SbVec3f(45.0f, 0.0f, 0.0f));
    SoBRLVListShape *replacementShape = preview->setTransformedLineSet(
					    "preview::drag-box/replacement-outline", replacementMatrix,
					    replacementPoints, replacementCommands, 5);
    if (!replacementShape)
	FAIL("edit preview should accept replacement geometry");
    if (preview->getNumChildren() != 1)
	FAIL("edit preview replacement should leave exactly one current child subtree");
    if (preview->needsRealization() ||
	preview->previewStatus.getValue() != SoBRLEditPreview::CURRENT)
	FAIL("edit preview replacement should publish current scene content");
    if (!shape_extents_match(replacementShape, -2.0f, 2.0f, -0.5f, 0.5f, 0.0f, 0.0f))
	FAIL("replacement preview shape should keep its own local coordinates");

    SoBRLExportAction replacementExport;
    replacementExport.apply(root);
    if (replacementExport.getLineCount() != 4)
	FAIL("edit preview replacement should not leave stale exported line records");
    if (export_path_count(replacementExport, "preview::drag-box/outline") != 0)
	FAIL("edit preview replacement export should not expose old preview identity");
    if (export_path_count(replacementExport, "preview::drag-box/replacement-outline") != 4)
	FAIL("edit preview replacement export should expose only the current identity");
    bbox = replacementExport.getBounds();
    if (bbox.isEmpty() ||
	!nearly_equal(bbox.getMin()[0], 43.0f) ||
	!nearly_equal(bbox.getMax()[0], 47.0f) ||
	!nearly_equal(bbox.getMin()[1], -0.5f) ||
	!nearly_equal(bbox.getMax()[1], 0.5f))
	FAIL("edit preview replacement export should use current transformed bounds");

    SoRayPickAction stalePreviewPick(viewport);
    stalePreviewPick.setRay(SbVec3f(40.0f, -1.0f, 5.0f), SbVec3f(0.0f, 0.0f, -1.0f));
    stalePreviewPick.apply(root);
    if (stalePreviewPick.getPickedPoint())
	FAIL("edit preview replacement should remove old pickable geometry from the scene");

    SoRayPickAction replacementPick(viewport);
    replacementPick.setRay(SbVec3f(45.0f, -0.5f, 5.0f), SbVec3f(0.0f, 0.0f, -1.0f));
    replacementPick.apply(root);
    pickedPoint = replacementPick.getPickedPoint();
    if (!pickedPoint)
	FAIL("edit preview replacement ray pick should hit current geometry");
    rawDetail = pickedPoint->getDetail(replacementShape);
    if (!rawDetail || !rawDetail->isOfType(SoBRLPickDetail::getClassTypeId()))
	FAIL("edit preview replacement pick should return a current BRL-CAD detail");
    pickDetail = static_cast<const SoBRLPickDetail *>(rawDetail);
    if (bu_strcmp(pickDetail->getPath().getString(), "preview::drag-box/replacement-outline") != 0)
	FAIL("edit preview replacement pick should preserve current preview identity");

    SoBRLSnapAction replacementSnap;
    replacementSnap.setQueryPoint(SbVec3f(47.0f, 0.25f, 0.0f));
    replacementSnap.setTolerance(0.3f);
    replacementSnap.apply(root);
    if (!replacementSnap.hasCandidate() ||
	bu_strcmp(replacementSnap.getPath().getString(), "preview::drag-box/replacement-outline") != 0)
	FAIL("edit preview replacement snap should use only current preview identity");
    if (bu_strcmp(replacementSnap.getEditIntentId().getString(), "preview::drag-box") != 0 ||
	bu_strcmp(replacementSnap.getEditIntentRole().getString(), "preview") != 0)
	FAIL("edit preview replacement snap should keep edit-intent metadata current");
    if (!nearly_equal(replacementSnap.getPoint()[0], 47.0f) ||
	!nearly_equal(replacementSnap.getPoint()[1], 0.25f))
	FAIL("edit preview replacement snap should use current transformed geometry");

    SoBRLMeasureAction replacementMeasure;
    replacementMeasure.setQueryPoint(SbVec3f(47.0f, 0.25f, 0.0f));
    replacementMeasure.apply(root);
    if (!replacementMeasure.hasSegments() ||
	replacementMeasure.getShapeCount() != 1 ||
	replacementMeasure.getSegmentCount() != 4 ||
	!nearly_equal(replacementMeasure.getTotalLength(), 10.0f))
	FAIL("edit preview replacement measure should not include stale segments");
    if (!replacementMeasure.hasNearestSegment() ||
	bu_strcmp(replacementMeasure.getNearestPath().getString(), "preview::drag-box/replacement-outline") != 0)
	FAIL("edit preview replacement measure should report current preview identity");
    if (bu_strcmp(replacementMeasure.getNearestEditIntentId().getString(), "preview::drag-box") != 0 ||
	bu_strcmp(replacementMeasure.getNearestEditIntentRole().getString(), "preview") != 0)
	FAIL("edit preview replacement measure should keep edit-intent metadata current");

    preview->setEditIntent("edit::box.s/scale-corner", "scale-handle");
    SoBRLVListShape *customIntentShape = preview->setLineSet(
	    "preview::drag-box/custom-intent-outline",
	    previewPoints, previewCommands, 5);
    if (!customIntentShape ||
	preview->needsRealization() ||
	bu_strcmp(preview->editIntentId.getValue().getString(),
	       "edit::box.s/scale-corner") != 0 ||
	bu_strcmp(preview->editIntentRole.getValue().getString(),
	       "scale-handle") != 0)
	FAIL("edit preview should publish explicit live edit intent fields");
    if (bu_strcmp(customIntentShape->editIntentId.getValue().getString(),
	       "edit::box.s/scale-corner") != 0 ||
	bu_strcmp(customIntentShape->editIntentRole.getValue().getString(),
	       "scale-handle") != 0)
	FAIL("edit preview geometry should use explicit edit intent instead of preview id fallback");

    SoBRLSnapAction customIntentSnap;
    customIntentSnap.setQueryPoint(SbVec3f(1.0f, 0.2f, 0.0f));
    customIntentSnap.setTolerance(0.3f);
    customIntentSnap.apply(root);
    if (!customIntentSnap.hasCandidate() ||
	bu_strcmp(customIntentSnap.getPath().getString(),
	       "preview::drag-box/custom-intent-outline") != 0 ||
	bu_strcmp(customIntentSnap.getEditIntentId().getString(),
	       "edit::box.s/scale-corner") != 0 ||
	bu_strcmp(customIntentSnap.getEditIntentRole().getString(),
	       "scale-handle") != 0)
	FAIL("edit preview snap should expose explicit live edit intent");

    SoBRLMeasureAction customIntentMeasure;
    customIntentMeasure.setQueryPoint(SbVec3f(1.0f, 0.2f, 0.0f));
    customIntentMeasure.apply(root);
    if (!customIntentMeasure.hasNearestSegment() ||
	bu_strcmp(customIntentMeasure.getNearestPath().getString(),
	       "preview::drag-box/custom-intent-outline") != 0 ||
	bu_strcmp(customIntentMeasure.getNearestEditIntentId().getString(),
	       "edit::box.s/scale-corner") != 0 ||
	bu_strcmp(customIntentMeasure.getNearestEditIntentRole().getString(),
	       "scale-handle") != 0)
	FAIL("edit preview measure should expose explicit live edit intent");

    SoBRLExportAction customIntentExport;
    customIntentExport.apply(root);
    if (customIntentExport.getLineCount() != 4 ||
	bu_strcmp(customIntentExport.getLine(0).editIntentId.getString(),
	       "edit::box.s/scale-corner") != 0 ||
	bu_strcmp(customIntentExport.getLine(0).editIntentRole.getString(),
	       "scale-handle") != 0)
	FAIL("edit preview export should expose explicit live edit intent");

    preview->inputsRevision = 3;
    if (!preview->needsRealization() ||
	preview->previewStatus.getValue() != SoBRLEditPreview::STALE)
	FAIL("edit preview field changes should mark published geometry stale");
    preview->setLineSet("preview::drag-box/final-outline", previewPoints, previewCommands, 5);
    if (preview->needsRealization() ||
	preview->realizedInputsRevision.getValue() != 3)
	FAIL("edit preview should become current after republishing field-invalidated geometry");
    if (preview->getNumChildren() != 1)
	FAIL("edit preview field republish should replace previous preview content");
    SoBRLExportAction finalPreviewExport;
    finalPreviewExport.apply(root);
    if (finalPreviewExport.getLineCount() != 4 ||
	export_path_count(finalPreviewExport, "preview::drag-box/replacement-outline") != 0 ||
	export_path_count(finalPreviewExport, "preview::drag-box/final-outline") != 4)
	FAIL("edit preview field republish should expose only final preview content");
    preview->previewId = "preview::drag-box-renamed";
    if (!preview->needsRealization() ||
	preview->previewStatus.getValue() != SoBRLEditPreview::STALE)
	FAIL("edit preview identity field changes should invalidate published geometry");
    preview->clearPreview();
    if (preview->needsRealization() ||
	preview->previewStatus.getValue() != SoBRLEditPreview::EMPTY ||
	preview->getNumChildren() != 0)
	FAIL("edit preview clear should remove transient scene content and become current-empty");

    root->unref();
    timing.checkpoint("mesh shape");

    root = new SoSeparator;
    root->ref();

    SoMatrixTransform *meshTransform = new SoMatrixTransform;
    SbMatrix meshMatrix;
    meshMatrix.setTranslate(SbVec3f(60.0f, 0.0f, 0.0f));
    meshTransform->matrix = meshMatrix;
    root->addChild(meshTransform);

    SoBRLMeshShape *mesh = new SoBRLMeshShape;
    mesh->sourcePath = "mesh::tri-test";
    mesh->sourceId = 77;
    SbVec3f meshPoints[4] = {
	SbVec3f(0.0f, 0.0f, 0.0f),
	SbVec3f(2.0f, 0.0f, 0.0f),
	SbVec3f(0.0f, 2.0f, 0.0f),
	SbVec3f(2.0f, 2.0f, 0.0f)
    };
    int32_t meshIndices[6] = {0, 1, 2, 1, 3, 2};
    mesh->setIndexedTriangles(meshPoints, 4, meshIndices, 6);
    if (mesh->getTriangleCount() != 2)
	FAIL("mesh shape should expose indexed triangle count");
    root->addChild(mesh);

    SoGetBoundingBoxAction meshBBoxAction(viewport);
    meshBBoxAction.apply(root);
    bbox = meshBBoxAction.getBoundingBox();
    if (bbox.isEmpty() ||
	!nearly_equal(bbox.getMin()[0], 60.0f) ||
	!nearly_equal(bbox.getMax()[0], 62.0f) ||
	!nearly_equal(bbox.getMin()[1], 0.0f) ||
	!nearly_equal(bbox.getMax()[1], 2.0f))
	FAIL("mesh shape should contribute transformed Obol bounds");

    SoRayPickAction meshPick(viewport);
    meshPick.setRay(SbVec3f(60.25f, 0.25f, 5.0f), SbVec3f(0.0f, 0.0f, -1.0f));
    meshPick.apply(root);
    pickedPoint = meshPick.getPickedPoint();
    if (!pickedPoint)
	FAIL("mesh ray pick should hit triangle geometry");
    rawDetail = pickedPoint->getDetail();
    if (!rawDetail || !rawDetail->isOfType(SoBRLPickDetail::getClassTypeId()))
	FAIL("mesh pick should return a BRL-CAD Obol pick detail");
    pickDetail = static_cast<const SoBRLPickDetail *>(rawDetail);
    if (bu_strcmp(pickDetail->getPath().getString(), "mesh::tri-test") != 0 ||
	pickDetail->getPrimitiveKind() != SoBRLPickDetail::FACE ||
	pickDetail->getSourceId() != 77)
	FAIL("mesh pick should preserve face identity");
    if (pickDetail->getPrimitiveIndex() != 0 ||
	pickDetail->getFaceVertexIndexA() != 0 ||
	pickDetail->getFaceVertexIndexB() != 1 ||
	pickDetail->getFaceVertexIndexC() != 2 ||
	pickDetail->getFaceVertexIndex(3) != -1)
	FAIL("mesh pick should preserve picked triangle vertex identity");
    if (pickDetail->getNearestFaceEdgeSlot() != 0 ||
	pickDetail->getNearestFaceEdgeVertexIndexA() != 0 ||
	pickDetail->getNearestFaceEdgeVertexIndexB() != 1 ||
	pickDetail->getNearestFaceVertexSlot() != 0 ||
	pickDetail->getNearestFaceVertexIndex() != 0)
	FAIL("mesh pick should preserve nearest edge and vertex identity");
    if (!nearly_equal(pickDetail->getModelPoint()[0], 0.25f) ||
	!nearly_equal(pickDetail->getModelPoint()[1], 0.25f) ||
	!nearly_equal(pickDetail->getModelPoint()[2], 0.0f))
	FAIL("mesh pick should preserve object-space hit point");

    SoBRLExportAction meshExport;
    meshExport.apply(root);
    if (meshExport.getLineCount() != 0 ||
	meshExport.getTriangleCount() != 2)
	FAIL("mesh export should collect triangle records without wire records");
    const SoBRLExportAction::TriangleRecord &tri = meshExport.getTriangle(0);
    if (bu_strcmp(tri.path.getString(), "mesh::tri-test") != 0 ||
	tri.sourceId != 77 ||
	tri.primitiveIndex != 0 ||
	tri.vertexIndexA != 0 ||
	tri.vertexIndexB != 1 ||
	tri.vertexIndexC != 2)
	FAIL("mesh export should preserve triangle identity");
    if (tri.lodAvailable ||
	tri.lodActiveCut != -1 ||
	tri.lodFaceCount != 0 ||
	tri.lodPointCount != 0 ||
	tri.lodOriginalPointCount != 0 ||
	tri.lodNormalCount != 0 ||
	tri.lodHasSnappedPoints ||
	tri.lodHasNormals)
	FAIL("mesh export should carry unavailable LoD metadata defaults");

    BObolLodRequest meshLodRequest;
    meshLodRequest.databaseId = "db://prototype";
    meshLodRequest.sourceRevision = 77;
    meshLodRequest.objectPath = "mesh::tri-test";
    meshLodRequest.objectName = "tri-test";
    meshLodRequest.viewRevision = 1;
    meshLodRequest.policyRevision = 1;
    meshLodRequest.drawMode = BOBOL_LOD_DRAW_SHADED;
    meshLodRequest.providerId = "prototype-provider";
    meshLodRequest.providerVersion = "1";
    meshLodRequest.qualityTier = BOBOL_LOD_QUALITY_PROXY;
    meshLodRequest.bounds = SbBox3f(SbVec3f(0.0f, 0.0f, 0.0f),
				    SbVec3f(2.0f, 2.0f, 1.0f));

    std::vector<BObolLodDependency> meshDependencies;
    BObolLodDependency meshDependency;
    meshDependency.objectPath = "mesh::tri-test/child";
    meshDependency.objectName = "child";
    meshDependency.sourceRevision = 123;
    meshDependency.sourceContentHash = 456;
    meshDependency.requiredQualityTier = BOBOL_LOD_QUALITY_PROXY;
    meshDependency.optional = TRUE;
    meshDependencies.push_back(meshDependency);
    BObolLodResult stagedResult =
	bobol_lod_directory_result(meshLodRequest, meshDependencies);
    if (!mesh->applyStagedLodResult(stagedResult, &meshLodRequest) ||
	!mesh->lodStagedAvailable.getValue() ||
	mesh->lodResultKind.getValue() != BOBOL_LOD_RESULT_DIRECTORY ||
	mesh->lodDependencyPath.getNum() != 1 ||
	bu_strcmp(mesh->lodDependencyPath[0].getString(),
	       "mesh::tri-test/child") != 0 ||
	bu_strcmp(mesh->lodDependencySourceRevision[0].getString(),
	       "123") != 0 ||
	!mesh->lodDependencyOptional[0])
	FAIL("mesh shape should consume staged LoD dependency results");

    std::vector<BObolLodAttribute> meshAttributes;
    BObolLodAttribute meshAttribute;
    meshAttribute.name = "display.color";
    meshAttribute.value = "255 0 0";
    meshAttributes.push_back(meshAttribute);
    stagedResult = bobol_lod_attributes_result(meshLodRequest,
		   meshAttributes);
    if (!mesh->applyStagedLodResult(stagedResult, &meshLodRequest) ||
	mesh->lodDependencyPath.getNum() != 0 ||
	mesh->lodAttributeName.getNum() != 1 ||
	bu_strcmp(mesh->lodAttributeName[0].getString(),
	       "display.color") != 0 ||
	bu_strcmp(mesh->lodAttributeValue[0].getString(), "255 0 0") != 0)
	FAIL("mesh shape should consume staged LoD attribute results");

    BObolLodProxy meshProxy;
    meshProxy.kind = BOBOL_LOD_PROXY_OBB;
    meshProxy.bounds = meshLodRequest.bounds;
    meshProxy.center.setValue(1.0f, 1.0f, 0.5f);
    meshProxy.axisX.setValue(1.0f, 0.0f, 0.0f);
    meshProxy.axisY.setValue(0.0f, 1.0f, 0.0f);
    meshProxy.axisZ.setValue(0.0f, 0.0f, 1.0f);
    meshProxy.halfExtents.setValue(1.0f, 1.0f, 0.5f);
    stagedResult = bobol_lod_proxy_result(meshLodRequest, meshProxy, NULL);
    if (!mesh->applyStagedLodResult(stagedResult, &meshLodRequest) ||
	mesh->lodProxyKind.getValue() != BOBOL_LOD_PROXY_OBB ||
	!nearly_equal(mesh->lodProxyCenter.getValue()[0], 1.0f) ||
	!nearly_equal(mesh->lodProxyHalfExtents.getValue()[1], 1.0f))
	FAIL("mesh shape should consume staged LoD proxy results");

    BObolLodResult supersededResult = stagedResult;
    supersededResult.request.viewRevision++;
    supersededResult.cacheKey = bobol_lod_cache_key(
	    supersededResult.request);
    if (mesh->applyStagedLodResult(supersededResult, &meshLodRequest) ||
	mesh->lodStagedAvailable.getValue() ||
	mesh->lodProviderStatus.getValue() !=
	    BOBOL_LOD_PROVIDER_SUPERSEDED ||
	mesh->lodAttributeName.getNum() != 0)
	FAIL("mesh shape should reject superseded staged LoD results");

    mesh->clearStagedLodResult();
    if (mesh->lodStagedAvailable.getValue() ||
	mesh->lodProxyKind.getValue() != BOBOL_LOD_PROXY_NONE ||
	mesh->lodAttributeName.getNum() != 0)
	FAIL("mesh shape should clear staged LoD result fields");

    if (!nearly_equal(tri.a[0], 60.0f) ||
	!nearly_equal(tri.b[0], 62.0f) ||
	!nearly_equal(tri.c[1], 2.0f))
	FAIL("mesh export should apply Obol transform state to triangle vertices");

    SoBRLMeasureAction meshMeasure;
    meshMeasure.setQueryPoint(SbVec3f(61.0f, 1.0f, 1.0f));
    meshMeasure.apply(root);
    if (!meshMeasure.hasFaces() ||
	meshMeasure.getShapeCount() != 1 ||
	meshMeasure.getTriangleCount() != 2 ||
	!nearly_equal(meshMeasure.getSurfaceArea(), 4.0f))
	FAIL("mesh measure should report transformed mesh face metrics");
    bbox = meshMeasure.getBounds();
    if (bbox.isEmpty() ||
	!nearly_equal(bbox.getMin()[0], 60.0f) ||
	!nearly_equal(bbox.getMax()[0], 62.0f) ||
	!nearly_equal(bbox.getMin()[1], 0.0f) ||
	!nearly_equal(bbox.getMax()[1], 2.0f))
	FAIL("mesh measure should report transformed mesh bounds");
    if (!meshMeasure.hasNearestPrimitive() ||
	meshMeasure.getNearestPrimitiveKind() != SoBRLMeasureAction::FACE ||
	bu_strcmp(meshMeasure.getNearestPath().getString(), "mesh::tri-test") != 0 ||
	meshMeasure.getNearestPrimitiveIndex() != 0 ||
	meshMeasure.getNearestFaceVertexIndexA() != 0 ||
	meshMeasure.getNearestFaceVertexIndexB() != 1 ||
	meshMeasure.getNearestFaceVertexIndexC() != 2 ||
	meshMeasure.getNearestFaceEdgeSlot() != 1 ||
	meshMeasure.getNearestFaceEdgeVertexIndexA() != 1 ||
	meshMeasure.getNearestFaceEdgeVertexIndexB() != 2 ||
	!nearly_equal(meshMeasure.getNearestPoint()[0], 61.0f) ||
	!nearly_equal(meshMeasure.getNearestPoint()[1], 1.0f) ||
	!nearly_equal(meshMeasure.getNearestPoint()[2], 0.0f))
	FAIL("mesh measure should report nearest transformed mesh face and sub-entity identity");

    SoBRLSnapAction meshFaceSnap;
    meshFaceSnap.setEnabledKinds(SoBRLSnapAction::FACE_NEAREST);
    meshFaceSnap.setQueryPoint(SbVec3f(61.0f, 1.0f, 1.0f));
    meshFaceSnap.setTolerance(1.1f);
    meshFaceSnap.apply(root);
    if (!meshFaceSnap.hasCandidate() ||
	meshFaceSnap.getKind() != SoBRLSnapAction::FACE_NEAREST ||
	bu_strcmp(meshFaceSnap.getPath().getString(), "mesh::tri-test") != 0 ||
	!nearly_equal(meshFaceSnap.getPoint()[0], 61.0f) ||
	!nearly_equal(meshFaceSnap.getPoint()[1], 1.0f) ||
	!nearly_equal(meshFaceSnap.getPoint()[2], 0.0f))
	FAIL("snap action should support mesh face-nearest policy");

    SoBRLSnapAction meshVertexSnap;
    meshVertexSnap.setEnabledKinds(SoBRLSnapAction::VERTEX);
    meshVertexSnap.setQueryPoint(SbVec3f(60.05f, 0.05f, 0.0f));
    meshVertexSnap.setTolerance(0.1f);
    meshVertexSnap.apply(root);
    if (!meshVertexSnap.hasCandidate() ||
	meshVertexSnap.getKind() != SoBRLSnapAction::VERTEX ||
	meshVertexSnap.getPrimitiveIndex() != 0 ||
	meshVertexSnap.getVertexIndex() != 0 ||
	meshVertexSnap.getEdgeSlot() != -1 ||
	bu_strcmp(meshVertexSnap.getPath().getString(), "mesh::tri-test") != 0 ||
	!nearly_equal(meshVertexSnap.getPoint()[0], 60.0f) ||
	!nearly_equal(meshVertexSnap.getPoint()[1], 0.0f) ||
	!nearly_equal(meshVertexSnap.getPoint()[2], 0.0f))
	FAIL("snap action should report mesh vertex identity");

    SoBRLSnapAction meshEdgeSnap;
    meshEdgeSnap.setEnabledKinds(SoBRLSnapAction::EDGE_NEAREST);
    meshEdgeSnap.setQueryPoint(SbVec3f(61.0f, -0.05f, 0.0f));
    meshEdgeSnap.setTolerance(0.1f);
    meshEdgeSnap.apply(root);
    if (!meshEdgeSnap.hasCandidate() ||
	meshEdgeSnap.getKind() != SoBRLSnapAction::EDGE_NEAREST ||
	meshEdgeSnap.getPrimitiveIndex() != 0 ||
	meshEdgeSnap.getEdgeSlot() != 0 ||
	meshEdgeSnap.getEdgeVertexIndexA() != 0 ||
	meshEdgeSnap.getEdgeVertexIndexB() != 1 ||
	meshEdgeSnap.getVertexIndex() != -1 ||
	bu_strcmp(meshEdgeSnap.getPath().getString(), "mesh::tri-test") != 0 ||
	!nearly_equal(meshEdgeSnap.getPoint()[0], 61.0f) ||
	!nearly_equal(meshEdgeSnap.getPoint()[1], 0.0f) ||
	!nearly_equal(meshEdgeSnap.getPoint()[2], 0.0f))
	FAIL("snap action should report mesh edge identity");

    SoBRLMeasureAction localMeshMeasure;
    localMeshMeasure.setCoordinateSpace(SoBRLMeasureAction::PATH_LOCAL_SPACE);
    localMeshMeasure.setQueryPoint(SbVec3f(1.0f, 1.0f, 1.0f));
    localMeshMeasure.apply(root);
    bbox = localMeshMeasure.getBounds();
    if (!localMeshMeasure.hasFaces() ||
	bbox.isEmpty() ||
	!nearly_equal(bbox.getMin()[0], 0.0f) ||
	!nearly_equal(bbox.getMax()[0], 2.0f) ||
	!localMeshMeasure.hasNearestPrimitive() ||
	!nearly_equal(localMeshMeasure.getNearestPoint()[0], 1.0f) ||
	!nearly_equal(localMeshMeasure.getNearestPoint()[1], 1.0f) ||
	!nearly_equal(localMeshMeasure.getNearestPoint()[2], 0.0f))
	FAIL("measure action should support path-local coordinate policy on transformed geometry");

    SoBRLSnapAction localMeshSnap;
    localMeshSnap.setCoordinateSpace(SoBRLSnapAction::PATH_LOCAL_SPACE);
    localMeshSnap.setEnabledKinds(SoBRLSnapAction::FACE_NEAREST);
    localMeshSnap.setQueryPoint(SbVec3f(1.0f, 1.0f, 1.0f));
    localMeshSnap.setTolerance(1.1f);
    localMeshSnap.apply(root);
    if (!localMeshSnap.hasCandidate() ||
	localMeshSnap.getKind() != SoBRLSnapAction::FACE_NEAREST ||
	bu_strcmp(localMeshSnap.getPath().getString(), "mesh::tri-test") != 0 ||
	!nearly_equal(localMeshSnap.getPoint()[0], 1.0f) ||
	!nearly_equal(localMeshSnap.getPoint()[1], 1.0f) ||
	!nearly_equal(localMeshSnap.getPoint()[2], 0.0f))
	FAIL("snap action should support path-local coordinate policy on transformed geometry");

    SoBRLSnapAction selectedOnlyMiss;
    selectedOnlyMiss.setEnabledKinds(SoBRLSnapAction::FACE_NEAREST);
    selectedOnlyMiss.setSelectionFilter(SoBRLSnapAction::SELECTED_ONLY);
    selectedOnlyMiss.setQueryPoint(SbVec3f(61.0f, 1.0f, 1.0f));
    selectedOnlyMiss.setTolerance(1.1f);
    selectedOnlyMiss.apply(root);
    if (selectedOnlyMiss.hasCandidate())
	FAIL("selected-only snap policy should ignore unselected mesh geometry");

    mesh->selectedPrimitive.set1Value(0, 1);
    mesh->highlightedPrimitive.set1Value(0, 1);
    SoBRLSnapAction selectedOnlySnap;
    selectedOnlySnap.setEnabledKinds(SoBRLSnapAction::FACE_NEAREST);
    selectedOnlySnap.setSelectionFilter(SoBRLSnapAction::SELECTED_ONLY);
    selectedOnlySnap.setQueryPoint(SbVec3f(61.5f, 1.5f, 1.0f));
    selectedOnlySnap.setTolerance(1.1f);
    selectedOnlySnap.apply(root);
    if (!selectedOnlySnap.hasCandidate() ||
	selectedOnlySnap.getKind() != SoBRLSnapAction::FACE_NEAREST ||
	selectedOnlySnap.getPrimitiveIndex() != 1 ||
	bu_strcmp(selectedOnlySnap.getPath().getString(), "mesh::tri-test") != 0)
	FAIL("selected-only snap policy should accept selected mesh face geometry");

    SoBRLMeasureAction selectedOnlyMeshMeasure;
    selectedOnlyMeshMeasure.setSelectionFilter(SoBRLMeasureAction::SELECTED_ONLY);
    selectedOnlyMeshMeasure.setQueryPoint(SbVec3f(61.5f, 1.5f, 1.0f));
    selectedOnlyMeshMeasure.apply(root);
    if (!selectedOnlyMeshMeasure.hasFaces() ||
	selectedOnlyMeshMeasure.getTriangleCount() != 1 ||
	selectedOnlyMeshMeasure.getNearestPrimitiveIndex() != 1 ||
	!nearly_equal(selectedOnlyMeshMeasure.getSurfaceArea(), 2.0f))
	FAIL("selected-only measure policy should accept selected mesh face geometry");

    SoBRLMeasureAction highlightedOnlyMeshMeasure;
    highlightedOnlyMeshMeasure.setHighlightFilter(SoBRLMeasureAction::HIGHLIGHTED_ONLY);
    highlightedOnlyMeshMeasure.setQueryPoint(SbVec3f(61.5f, 1.5f, 1.0f));
    highlightedOnlyMeshMeasure.apply(root);
    if (!highlightedOnlyMeshMeasure.hasFaces() ||
	highlightedOnlyMeshMeasure.getTriangleCount() != 1 ||
	highlightedOnlyMeshMeasure.getNearestPrimitiveIndex() != 1 ||
	!nearly_equal(highlightedOnlyMeshMeasure.getSurfaceArea(), 2.0f))
	FAIL("highlighted-only measure policy should accept highlighted mesh face geometry");

    SoBRLExportAction meshSubEntityExport;
    meshSubEntityExport.apply(root);
    if (meshSubEntityExport.getTriangleCount() != 2 ||
	meshSubEntityExport.getTriangle(0).selected ||
	meshSubEntityExport.getTriangle(0).highlighted ||
	!meshSubEntityExport.getTriangle(1).selected ||
	!meshSubEntityExport.getTriangle(1).highlighted)
	FAIL("mesh export should carry per-face selected and highlighted draw intent");

    mesh->selected = TRUE;
    mesh->highlighted = TRUE;
    mesh->ghosted = TRUE;
    mesh->hiddenLine = TRUE;
    mesh->editEmphasis = TRUE;
    mesh->lodPolicy = 3;
    mesh->colorOverride = TRUE;
    mesh->color = SbColor(0.2f, 0.4f, 0.9f);

    SoBRLExportAction meshIntentExport;
    meshIntentExport.apply(root);
    if (meshIntentExport.getTriangleCount() != 2 ||
	!meshIntentExport.getTriangle(0).selected ||
	!meshIntentExport.getTriangle(0).highlighted ||
	!meshIntentExport.getTriangle(0).ghosted ||
	!meshIntentExport.getTriangle(0).hiddenLine ||
	!meshIntentExport.getTriangle(0).editEmphasis ||
	meshIntentExport.getTriangle(0).lodPolicy != 3 ||
	!meshIntentExport.getTriangle(0).colorOverride ||
	!nearly_equal(meshIntentExport.getTriangle(0).color[0], 0.2f) ||
	!nearly_equal(meshIntentExport.getTriangle(0).color[1], 0.4f) ||
	!nearly_equal(meshIntentExport.getTriangle(0).color[2], 0.9f))
	FAIL("mesh export should carry complete draw intent");

    mesh->visible = FALSE;
    SoGetBoundingBoxAction hiddenMeshBBoxAction(viewport);
    hiddenMeshBBoxAction.apply(root);
    if (!hiddenMeshBBoxAction.getBoundingBox().isEmpty())
	FAIL("hidden mesh should not contribute an Obol bounding box");
    SoBRLExportAction hiddenMeshExport;
    hiddenMeshExport.apply(root);
    if (hiddenMeshExport.getTriangleCount() != 0)
	FAIL("hidden mesh should not be exported");
    SoBRLMeasureAction hiddenMeshMeasure;
    hiddenMeshMeasure.apply(root);
    if (hiddenMeshMeasure.hasFaces())
	FAIL("hidden mesh should not contribute face measurements");
    SoRayPickAction hiddenMeshPick(viewport);
    hiddenMeshPick.setRay(SbVec3f(60.25f, 0.25f, 5.0f), SbVec3f(0.0f, 0.0f, -1.0f));
    hiddenMeshPick.apply(root);
    if (hiddenMeshPick.getPickedPoint())
	FAIL("hidden mesh should not be pickable");
    SoBRLSnapAction hiddenMeshSnap;
    hiddenMeshSnap.setEnabledKinds(SoBRLSnapAction::FACE_NEAREST);
    hiddenMeshSnap.setQueryPoint(SbVec3f(61.0f, 1.0f, 1.0f));
    hiddenMeshSnap.setTolerance(1.1f);
    hiddenMeshSnap.apply(root);
    if (hiddenMeshSnap.hasCandidate())
	FAIL("hidden mesh should not contribute snap candidates");

    root->unref();

    root = new SoSeparator;
    root->ref();

    SoBRLGrid *grid = new SoBRLGrid;
    grid->overlayId = "overlay::work-grid";
    struct bv_grid_state gridState = BV_GRID_STATE_INIT;
    gridState.draw = 1;
    gridState.snap = 1;
    gridState.res_h = 1.0;
    gridState.res_v = 1.0;
    gridState.res_major_h = 5;
    gridState.res_major_v = 5;
    gridState.adaptive = 0;
    VSET(gridState.color, 255, 255, 255);
    mat_t gridModel2View;
    MAT_IDN(gridModel2View);
    mat_t gridSnapModel2View;
    MAT_IDN(gridSnapModel2View);
    MAT_SCALE(gridSnapModel2View, 1.0 / 20.0, 1.0 / 20.0, 1.0 / 20.0);
    if (!bobol_grid_configure_from_view(grid, &gridState, gridModel2View,
					  20.0, 1.0, 400, 200))
	FAIL("grid overlay should accept BV view grid state");
    if (grid->getMinorSegmentCount() <= 0 ||
	grid->getMajorSegmentCount() <= 0 ||
	grid->getAxisSegmentCount() != 2 ||
	grid->getTotalSegmentCount() !=
	grid->getMinorSegmentCount() + grid->getMajorSegmentCount() +
	grid->getAxisSegmentCount())
	FAIL("grid overlay should realize visible minor, major, and axis layers");
    const int wideGridSegments = grid->getTotalSegmentCount();
    const float widePixelSpacing = grid->pixelSpacingH.getValue();

    SoBRLGrid *squareGrid = new SoBRLGrid;
    squareGrid->ref();
    squareGrid->overlayId = "overlay::square-grid";
    if (!bobol_grid_configure_from_view(squareGrid, &gridState,
					  gridModel2View, 20.0, 1.0, 400, 400))
	FAIL("square grid should accept BV view grid state");
    if (squareGrid->getTotalSegmentCount() <= wideGridSegments)
	FAIL("grid overlay should account for viewport aspect in line counts");
    squareGrid->unref();

    gridState.adaptive = 1;
    if (!bobol_grid_configure_from_view(grid, &gridState, gridModel2View,
					  2000.0, 1.0, 400, 200))
	FAIL("adaptive grid overlay should rebuild from BV view grid state");
    if (grid->effectiveSpacingH.getValue() <= gridState.res_h ||
	grid->pixelSpacingH.getValue() <= widePixelSpacing)
	FAIL("adaptive grid overlay should coarsen visually dense grid spacing");
    gridState.adaptive = 0;
    if (!bobol_grid_configure_from_view(grid, &gridState, gridModel2View,
					  20.0, 1.0, 400, 200))
	FAIL("grid overlay should rebuild after adaptive spacing test");
    root->addChild(grid);

    (void)bobol_grid_configure_from_view(grid, &gridState,
					   gridSnapModel2View, 20.0, 1.0, 400, 200);
    SoBRLSnapAction gridSnap;
    gridSnap.setEnabledKinds(SoBRLSnapAction::GRID);
    gridSnap.setQueryPoint(SbVec3f(0.6f, 0.4f, 0.0f));
    gridSnap.setTolerance(0.75f);
    gridSnap.apply(root);
    if (!gridSnap.hasCandidate() ||
	gridSnap.getKind() != SoBRLSnapAction::GRID ||
	bu_strcmp(gridSnap.getPath().getString(), "overlay::work-grid") != 0 ||
	!nearly_equal(gridSnap.getPoint()[0], 1.0f) ||
	!nearly_equal(gridSnap.getPoint()[1], 0.0f))
	FAIL("grid snap should use semantic grid state rather than HUD line picking");

    gridState.draw = 0;
    gridState.snap = 1;
    if (!bobol_grid_configure_from_view(grid, &gridState, gridSnapModel2View,
					  20.0, 1.0, 400, 200) ||
	grid->getTotalSegmentCount() != 0)
	FAIL("snap-enabled hidden grid should stay published without visual segments");
    SoBRLSnapAction hiddenGridSnap;
    hiddenGridSnap.setEnabledKinds(SoBRLSnapAction::GRID);
    hiddenGridSnap.setQueryPoint(SbVec3f(2.2f, 2.7f, 0.0f));
    hiddenGridSnap.setTolerance(0.4f);
    hiddenGridSnap.apply(root);
    if (!hiddenGridSnap.hasCandidate() ||
	!nearly_equal(hiddenGridSnap.getPoint()[0], 2.0f) ||
	!nearly_equal(hiddenGridSnap.getPoint()[1], 3.0f))
	FAIL("grid snap should remain active when grid drawing is hidden");
    gridState.draw = 1;
    gridState.snap = 0;
    if (!bobol_grid_configure_from_view(grid, &gridState, gridModel2View,
					  20.0, 1.0, 400, 200))
	FAIL("grid overlay should restore visible geometry after hidden snap test");

    {
	SoSeparator *gridOnlyRoot = new SoSeparator;
	gridOnlyRoot->ref();
	SoBRLGrid *boundsGrid = new SoBRLGrid;
	boundsGrid->overlayId = "overlay::bounds-grid";
	(void)bobol_grid_configure_from_view(boundsGrid, &gridState,
					       gridModel2View, 20.0, 1.0, 400, 200);
	gridOnlyRoot->addChild(boundsGrid);
	BObolSceneController gridScene(gridOnlyRoot);
	SbBox3f gridSceneBounds;
	if (gridScene.getSceneSubtreeBounds("/", FALSE, gridSceneBounds))
	    FAIL("faceplate grid overlay should not contribute scene bounds");
	gridOnlyRoot->unref();
    }

    SoBRLAxes *axes = new SoBRLAxes;
    axes->overlayId = "overlay::model-axes";
    axes->origin = SbVec3f(10.0f, 0.0f, 0.0f);
    axes->size = 3.0f;
    SoBRLVListShape *axesShape = axes->rebuildGeometry();
    if (!axesShape)
	FAIL("axes overlay should build Obol line geometry");
    if (axesShape->getSegmentCount() != 3)
	FAIL("axes overlay should build three axis line segments");
    root->addChild(axes);

    SoBRLADC *adc = new SoBRLADC;
    adc->overlayId = "overlay::adc";
    adc->center = SbVec3f(20.0f, 0.0f, 0.0f);
    adc->angleDegrees = 0.0f;
    adc->distance = 4.0f;
    adc->crosshairSize = 1.0f;
    adc->tickSize = 0.5f;
    SoBRLVListShape *adcShape = adc->rebuildGeometry();
    if (!adcShape)
	FAIL("ADC overlay should build Obol line geometry");
    SoBRLVListShape *adcTickShape = adc->getTickGeometryShape();
    if (!adcTickShape || adcShape->getSegmentCount() != 3 ||
	adcTickShape->getSegmentCount() != 1)
	FAIL("ADC overlay should build separately styled crosshair and tick segments");
    root->addChild(adc);

    SoGetBoundingBoxAction overlayBBoxAction(viewport);
    overlayBBoxAction.apply(root);
    bbox = overlayBBoxAction.getBoundingBox();
    if (bbox.isEmpty())
	FAIL("overlay nodes should contribute Obol bounding boxes");

    SoRayPickAction overlayPick(viewport);
    overlayPick.setRay(SbVec3f(11.0f, 0.0f, 5.0f), SbVec3f(0.0f, 0.0f, -1.0f));
    overlayPick.apply(root);
    pickedPoint = overlayPick.getPickedPoint();
    if (!pickedPoint)
	FAIL("overlay ray pick should hit axes geometry");
    rawDetail = pickedPoint->getDetail(axesShape);
    if (!rawDetail || !rawDetail->isOfType(SoBRLPickDetail::getClassTypeId()))
	FAIL("overlay pick should return a BRL-CAD Obol pick detail");
    pickDetail = static_cast<const SoBRLPickDetail *>(rawDetail);
    if (bu_strcmp(pickDetail->getPath().getString(), "overlay::model-axes") != 0)
	FAIL("overlay pick should preserve axes identity");

    SoRayPickAction adcPick(viewport);
    adcPick.setRay(SbVec3f(22.0f, 0.0f, 5.0f), SbVec3f(0.0f, 0.0f, -1.0f));
    adcPick.apply(root);
    pickedPoint = adcPick.getPickedPoint();
    if (!pickedPoint)
	FAIL("ADC ray pick should hit angle-distance geometry");
    rawDetail = pickedPoint->getDetail(adcShape);
    if (!rawDetail || !rawDetail->isOfType(SoBRLPickDetail::getClassTypeId()))
	FAIL("ADC pick should return a BRL-CAD Obol pick detail");
    pickDetail = static_cast<const SoBRLPickDetail *>(rawDetail);
    if (bu_strcmp(pickDetail->getPath().getString(), "overlay::adc") != 0)
	FAIL("ADC pick should preserve overlay identity");

    SoBRLSnapAction adcSnap;
    adcSnap.setQueryPoint(SbVec3f(22.0f, 0.3f, 0.0f));
    adcSnap.setTolerance(0.4f);
    adcSnap.apply(root);
    if (!adcSnap.hasCandidate())
	FAIL("ADC snap should find angle-distance geometry");
    if (bu_strcmp(adcSnap.getPath().getString(), "overlay::adc") != 0)
	FAIL("ADC snap should preserve overlay identity");
    if (adcSnap.getKind() != SoBRLSnapAction::LINE_NEAREST ||
	!nearly_equal(adcSnap.getPoint()[0], 22.0f) ||
	!nearly_equal(adcSnap.getPoint()[1], 0.0f))
	FAIL("ADC snap should return nearest point on the angle-distance line");

    SoBRLMeasureAction overlayMeasure;
    overlayMeasure.setQueryPoint(SbVec3f(11.2f, 0.0f, 0.0f));
    overlayMeasure.apply(root);
    if (!overlayMeasure.hasSegments() ||
	overlayMeasure.getShapeCount() != 3 ||
	overlayMeasure.getSegmentCount() != 7)
	FAIL("overlay measure should count separately styled ADC segments");
    bbox = overlayMeasure.getBounds();
    if (bbox.isEmpty() || bbox.getMin()[0] < 8.0f ||
	bbox.getMax()[0] < 24.0f)
	FAIL("overlay measure should report axes and ADC bounds");
    if (!overlayMeasure.hasNearestSegment() ||
	bu_strcmp(overlayMeasure.getNearestPath().getString(), "overlay::model-axes") != 0 ||
	!nearly_equal(overlayMeasure.getNearestPoint()[0], 11.2f) ||
	!nearly_equal(overlayMeasure.getNearestPoint()[1], 0.0f))
	FAIL("overlay measure should report nearest overlay segment identity");

    SoBRLMeasureAction adcMeasure;
    adcMeasure.setQueryPoint(SbVec3f(22.0f, 0.3f, 0.0f));
    adcMeasure.apply(adc);
    if (!adcMeasure.hasSegments() ||
	adcMeasure.getShapeCount() != 2 ||
	adcMeasure.getSegmentCount() != 4)
	FAIL("ADC measure should count its separately styled field-derived segments");
    if (!adcMeasure.hasNearestSegment() ||
	bu_strcmp(adcMeasure.getNearestPath().getString(), "overlay::adc") != 0 ||
	!nearly_equal(adcMeasure.getNearestPoint()[0], 22.0f) ||
	!nearly_equal(adcMeasure.getNearestPoint()[1], 0.0f))
	FAIL("ADC measure should report nearest angle-distance segment identity");

    SoBRLExportAction overlayExport;
    overlayExport.apply(root);
    if (overlayExport.getLineCount() != 7)
	FAIL("overlay export should collect axes and ADC line records");
    if (export_path_count(overlayExport, "overlay::work-grid") != 0 ||
	export_path_count(overlayExport, "overlay::model-axes") != 3 ||
	export_path_count(overlayExport, "overlay::adc") != 4)
	FAIL("overlay export should preserve non-grid overlay identities");
    bbox = overlayExport.getBounds();
    if (bbox.isEmpty() ||
	!nearly_equal(bbox.getMax()[0], 24.0f))
	FAIL("overlay export should report transformed non-grid overlay bounds");

    gridState.res_h = 2.0;
    gridState.res_v = 2.0;
    if (!bobol_grid_configure_from_view(grid, &gridState, gridModel2View,
					  20.0, 1.0, 400, 200) ||
	grid->getTotalSegmentCount() >= wideGridSegments)
	FAIL("grid overlay should rebuild adaptive HUD geometry after field changes");

    root->unref();

    root = new SoSeparator;
    root->ref();

    struct bg_line_layer_builder *diagnosticBuilder = bg_line_layer_builder_create();
    if (!diagnosticBuilder)
	FAIL("failed to allocate diagnostic line-layer builder");

    point_t lp;
    VSET(lp, 100.0, 0.0, 0.0);
    if (!bg_line_layer_builder_add(diagnosticBuilder, 255, 0, 0, lp, BG_GEOMETRY_LINE_MOVE))
	FAIL("failed to add diagnostic red line-layer move");
    VSET(lp, 102.0, 0.0, 0.0);
    if (!bg_line_layer_builder_add(diagnosticBuilder, 255, 0, 0, lp, BG_GEOMETRY_LINE_DRAW))
	FAIL("failed to add diagnostic red line-layer draw");
    VSET(lp, 101.0, -1.0, 0.0);
    if (!bg_line_layer_builder_add(diagnosticBuilder, 255, 0, 0, lp, BG_GEOMETRY_LINE_MOVE))
	FAIL("failed to add diagnostic red vertical move");
    VSET(lp, 101.0, 1.0, 0.0);
    if (!bg_line_layer_builder_add(diagnosticBuilder, 255, 0, 0, lp, BG_GEOMETRY_LINE_DRAW))
	FAIL("failed to add diagnostic red vertical draw");
    VSET(lp, 101.0, 0.0, 0.0);
    if (!bg_line_layer_builder_add(diagnosticBuilder, 255, 0, 0, lp, BG_GEOMETRY_POINT_DRAW))
	FAIL("failed to add diagnostic red point");
    VSET(lp, 104.0, 0.0, 0.0);
    if (!bg_line_layer_builder_add(diagnosticBuilder, 0, 255, 255, lp, BG_GEOMETRY_LINE_MOVE))
	FAIL("failed to add diagnostic cyan line-layer move");
    VSET(lp, 106.0, 0.0, 0.0);
    if (!bg_line_layer_builder_add(diagnosticBuilder, 0, 255, 255, lp, BG_GEOMETRY_LINE_DRAW))
	FAIL("failed to add diagnostic cyan line-layer draw");

    SoBRLLineLayerOverlay *lineOverlay = new SoBRLLineLayerOverlay;
    lineOverlay->overlayId = "overlay::diagnostic";
    lineOverlay->sourceId = 55;
    if (lineOverlay->rebuildGeometry(diagnosticBuilder) != 2 ||
	lineOverlay->getLayerShapeCount() != 2 ||
	lineOverlay->getPointCount() != 7)
	FAIL("line-layer overlay should realize one Obol shape per color layer");
    SoBRLVListShape *redDiagnostic = lineOverlay->getLayerShape(0);
    SoBRLVListShape *cyanDiagnostic = lineOverlay->getLayerShape(1);
    if (!redDiagnostic || !cyanDiagnostic)
	FAIL("line-layer overlay should expose realized color-layer shapes");
    if (bu_strcmp(redDiagnostic->sourcePath.getValue().getString(),
	       "overlay::diagnostic/rgb_255_000_000") != 0 ||
	bu_strcmp(redDiagnostic->sourceName.getValue().getString(),
	       "rgb_255_000_000") != 0 ||
	bu_strcmp(redDiagnostic->sourceType.getValue().getString(), "line-layer") != 0 ||
	redDiagnostic->sourceId.getValue() != 55 ||
	redDiagnostic->getSegmentCount() != 2 ||
	!redDiagnostic->colorOverride.getValue() ||
	!nearly_equal(redDiagnostic->color.getValue()[0], 1.0f) ||
	!nearly_equal(redDiagnostic->color.getValue()[1], 0.0f) ||
	!nearly_equal(redDiagnostic->color.getValue()[2], 0.0f))
	FAIL("line-layer overlay should preserve red layer identity, color, and geometry");
    if (bu_strcmp(cyanDiagnostic->sourcePath.getValue().getString(),
	       "overlay::diagnostic/rgb_000_255_255") != 0 ||
	bu_strcmp(cyanDiagnostic->sourceName.getValue().getString(),
	       "rgb_000_255_255") != 0 ||
	bu_strcmp(cyanDiagnostic->sourceType.getValue().getString(), "line-layer") != 0 ||
	cyanDiagnostic->sourceId.getValue() != 55 ||
	cyanDiagnostic->getSegmentCount() != 1 ||
	!cyanDiagnostic->colorOverride.getValue() ||
	!nearly_equal(cyanDiagnostic->color.getValue()[0], 0.0f) ||
	!nearly_equal(cyanDiagnostic->color.getValue()[1], 1.0f) ||
	!nearly_equal(cyanDiagnostic->color.getValue()[2], 1.0f))
	FAIL("line-layer overlay should preserve cyan layer identity, color, and geometry");
    root->addChild(lineOverlay);

    SoGetBoundingBoxAction lineLayerBBoxAction(viewport);
    lineLayerBBoxAction.apply(root);
    bbox = lineLayerBBoxAction.getBoundingBox();
    if (bbox.isEmpty() ||
	!nearly_equal(bbox.getMin()[0], 100.0f) ||
	!nearly_equal(bbox.getMax()[0], 106.0f) ||
	!nearly_equal(bbox.getMin()[1], -1.0f) ||
	!nearly_equal(bbox.getMax()[1], 1.0f))
	FAIL("line-layer overlay should contribute Obol bounds from diagnostic geometry");

    SoRayPickAction lineLayerPick(viewport);
    lineLayerPick.setRay(SbVec3f(101.0f, 0.5f, 5.0f), SbVec3f(0.0f, 0.0f, -1.0f));
    lineLayerPick.apply(root);
    pickedPoint = lineLayerPick.getPickedPoint();
    if (!pickedPoint)
	FAIL("line-layer overlay should be pickable");
    rawDetail = pickedPoint->getDetail(redDiagnostic);
    if (!rawDetail || !rawDetail->isOfType(SoBRLPickDetail::getClassTypeId()))
	FAIL("line-layer overlay pick should return BRL-CAD Obol detail");
    pickDetail = static_cast<const SoBRLPickDetail *>(rawDetail);
    if (bu_strcmp(pickDetail->getPath().getString(),
	       "overlay::diagnostic/rgb_255_000_000") != 0 ||
	bu_strcmp(pickDetail->getSourceType().getString(), "line-layer") != 0 ||
	pickDetail->getSourceId() != 55 ||
	pickDetail->getPrimitiveKind() != SoBRLPickDetail::LINE_SEGMENT)
	FAIL("line-layer overlay pick should preserve layer and primitive identity");

    SoBRLSnapAction lineLayerSnap;
    lineLayerSnap.setQueryPoint(SbVec3f(104.5f, 0.25f, 0.0f));
    lineLayerSnap.setTolerance(0.3f);
    lineLayerSnap.apply(root);
    if (!lineLayerSnap.hasCandidate() ||
	bu_strcmp(lineLayerSnap.getPath().getString(),
	       "overlay::diagnostic/rgb_000_255_255") != 0 ||
	!nearly_equal(lineLayerSnap.getPoint()[0], 104.5f) ||
	!nearly_equal(lineLayerSnap.getPoint()[1], 0.0f))
	FAIL("line-layer overlay snap should preserve color-layer identity");

    SoBRLMeasureAction lineLayerMeasure;
    lineLayerMeasure.setQueryPoint(SbVec3f(104.5f, 0.25f, 0.0f));
    lineLayerMeasure.apply(root);
    if (!lineLayerMeasure.hasSegments() ||
	lineLayerMeasure.getShapeCount() != 2 ||
	lineLayerMeasure.getSegmentCount() != 3 ||
	!nearly_equal(lineLayerMeasure.getTotalLength(), 6.0f) ||
	bu_strcmp(lineLayerMeasure.getNearestPath().getString(),
	       "overlay::diagnostic/rgb_000_255_255") != 0)
	FAIL("line-layer overlay measure should traverse realized layer geometry");

    SoBRLExportAction lineLayerExport;
    lineLayerExport.apply(root);
    if (lineLayerExport.getLineCount() != 3 ||
	export_path_count(lineLayerExport, "overlay::diagnostic/rgb_255_000_000") != 2 ||
	export_path_count(lineLayerExport, "overlay::diagnostic/rgb_000_255_255") != 1)
	FAIL("line-layer overlay export should preserve color-layer paths");
    const SoBRLExportAction::LineRecord *redLine =
	export_line_with_path(lineLayerExport, "overlay::diagnostic/rgb_255_000_000");
    if (!redLine ||
	bu_strcmp(redLine->sourceType.getString(), "line-layer") != 0 ||
	redLine->sourceId != 55 ||
	!redLine->colorOverride ||
	!nearly_equal(redLine->color[0], 1.0f) ||
	!nearly_equal(redLine->color[1], 0.0f) ||
	!nearly_equal(redLine->color[2], 0.0f))
	FAIL("line-layer overlay export should carry layer color and identity");

    lineOverlay->selectable = FALSE;
    if (lineOverlay->rebuildGeometry(diagnosticBuilder) != 2)
	FAIL("line-layer overlay should rebuild after selectable field changes");
    redDiagnostic = lineOverlay->getLayerShape(0);
    SoRayPickAction unselectableLineLayerPick(viewport);
    unselectableLineLayerPick.setRay(SbVec3f(101.0f, 0.5f, 5.0f),
				     SbVec3f(0.0f, 0.0f, -1.0f));
    unselectableLineLayerPick.apply(root);
    if (unselectableLineLayerPick.getPickedPoint())
	FAIL("unselectable line-layer overlay should not be pickable");
    SoBRLExportAction unselectableLineLayerExport;
    unselectableLineLayerExport.apply(root);
    if (unselectableLineLayerExport.getLineCount() != 3)
	FAIL("unselectable line-layer overlay should remain exportable");

    lineOverlay->visible = FALSE;
    if (lineOverlay->rebuildGeometry(diagnosticBuilder) != 0 ||
	lineOverlay->getLayerShapeCount() != 0)
	FAIL("hidden line-layer overlay should clear realized geometry");
    SoGetBoundingBoxAction hiddenLineLayerBBoxAction(viewport);
    hiddenLineLayerBBoxAction.apply(root);
    if (!hiddenLineLayerBBoxAction.getBoundingBox().isEmpty())
	FAIL("hidden line-layer overlay should not contribute bounds");

    SoSeparator *controllerOverlayRoot = new SoSeparator;
    controllerOverlayRoot->ref();
    {
	BObolViewController overlayController(controllerOverlayRoot, NULL);
	overlayController.clearRenderRequest();
	if (overlayController.replaceLineLayerOverlay("gqa::overlaps",
		diagnosticBuilder, 88, FALSE) != 2 ||
	    controllerOverlayRoot->getNumChildren() != 1 ||
	    !overlayController.isRenderRequested() ||
	    bu_strcmp(overlayController.getRenderReason().getString(),
		   "line-layer-overlay") != 0)
	    FAIL("view controller should publish a line-layer overlay into the Obol scene");

	SoNode *overlayNode = controllerOverlayRoot->getChild(0);
	if (!overlayNode ||
	    !overlayNode->isOfType(SoBRLLineLayerOverlay::getClassTypeId()))
	    FAIL("view controller line-layer publication should create an Obol overlay node");
	SoBRLLineLayerOverlay *controllerOverlay =
	    static_cast<SoBRLLineLayerOverlay *>(overlayNode);
	if (bu_strcmp(controllerOverlay->overlayId.getValue().getString(),
		   "gqa::overlaps") != 0 ||
	    controllerOverlay->sourceId.getValue() != 88 ||
	    controllerOverlay->getLayerShapeCount() != 2 ||
	    controllerOverlay->getPointCount() != 7)
	    FAIL("view controller line-layer publication should preserve overlay identity");
	SoBRLVListShape *controllerLayer = controllerOverlay->getLayerShape(0);
	if (!controllerLayer ||
	    controllerLayer->selectable.getValue() ||
	    bu_strcmp(controllerLayer->sourcePath.getValue().getString(),
		   "gqa::overlaps/rgb_255_000_000") != 0)
	    FAIL("view controller line-layer publication should apply selectable state and layer paths");

	if (overlayController.replaceLineLayerOverlay("gqa::overlaps",
		diagnosticBuilder, 89, TRUE) != 2 ||
	    controllerOverlayRoot->getNumChildren() != 1)
	    FAIL("view controller line-layer publication should replace an existing overlay");
	controllerOverlay = static_cast<SoBRLLineLayerOverlay *>(
				controllerOverlayRoot->getChild(0));
	controllerLayer = controllerOverlay->getLayerShape(0);
	if (controllerOverlay->sourceId.getValue() != 89 ||
	    !controllerLayer ||
	    !controllerLayer->selectable.getValue())
	    FAIL("view controller line-layer replacement should refresh overlay fields");

	if (overlayController.replaceLineLayerOverlay("gqa::overlaps",
		NULL, 0, TRUE) != 0 ||
	    controllerOverlayRoot->getNumChildren() != 0)
	    FAIL("view controller line-layer publication should remove named overlays");
    }
    controllerOverlayRoot->unref();

    SoBRLHUDLabelOverlay *labelOverlay = new SoBRLHUDLabelOverlay;
    labelOverlay->ref();
    labelOverlay->labelId = "diagnostic::label";
    labelOverlay->sourceId = 77;
    labelOverlay->text = "overlap candidate";
    labelOverlay->position = SbVec2f(12.0f, 34.0f);
    labelOverlay->color = SbColor(0.25f, 0.5f, 0.75f);
    labelOverlay->fontSize = 13.0f;
    SoHUDLabel *hudLabel = labelOverlay->rebuildGeometry();
    if (!hudLabel ||
	!labelOverlay->getHUDKit() ||
	labelOverlay->getHUDLabel() != hudLabel)
	FAIL("HUD label overlay should rebuild direct Obol HUD nodes");
    if (bu_strcmp(labelOverlay->labelId.getValue().getString(),
	       "diagnostic::label") != 0 ||
	labelOverlay->sourceId.getValue() != 77 ||
	bu_strcmp(hudLabel->string[0].getString(), "overlap candidate") != 0 ||
	!nearly_equal(hudLabel->position.getValue()[0], 12.0f) ||
	!nearly_equal(hudLabel->position.getValue()[1], 34.0f) ||
	!nearly_equal(hudLabel->color.getValue()[0], 0.25f) ||
	!nearly_equal(hudLabel->color.getValue()[1], 0.5f) ||
	!nearly_equal(hudLabel->color.getValue()[2], 0.75f) ||
	!nearly_equal(hudLabel->fontSize.getValue(), 13.0f))
	FAIL("HUD label overlay should preserve label identity and presentation fields");
    labelOverlay->visible = FALSE;
    if (labelOverlay->rebuildGeometry() ||
	labelOverlay->getHUDKit() ||
	labelOverlay->getNumChildren() != 0)
	FAIL("hidden HUD label overlay should clear direct Obol HUD nodes");
    labelOverlay->unref();

    SoSeparator *controllerLabelRoot = new SoSeparator;
    controllerLabelRoot->ref();
    {
	BObolViewController labelController(controllerLabelRoot, NULL);
	labelController.clearRenderRequest();
	if (labelController.replaceHUDLabelOverlay("gqa::label",
		"overlap 1", SbVec2f(20.0f, 30.0f),
		SbColor(1.0f, 0.25f, 0.0f), 10.0f, 101) != 1 ||
	    controllerLabelRoot->getNumChildren() != 1 ||
	    !labelController.isRenderRequested() ||
	    bu_strcmp(labelController.getRenderReason().getString(),
		   "hud-label-overlay") != 0)
	    FAIL("view controller should publish a HUD label overlay into the Obol scene");

	SoNode *labelNode = controllerLabelRoot->getChild(0);
	if (!labelNode ||
	    !labelNode->isOfType(SoBRLHUDLabelOverlay::getClassTypeId()))
	    FAIL("view controller HUD label publication should create a BRL-CAD label node");
	SoBRLHUDLabelOverlay *controllerLabel =
	    static_cast<SoBRLHUDLabelOverlay *>(labelNode);
	hudLabel = controllerLabel->getHUDLabel();
	if (!hudLabel ||
	    controllerLabel->sourceId.getValue() != 101 ||
	    bu_strcmp(controllerLabel->labelId.getValue().getString(),
		   "gqa::label") != 0 ||
	    bu_strcmp(hudLabel->string[0].getString(), "overlap 1") != 0 ||
	    !nearly_equal(hudLabel->position.getValue()[0], 20.0f) ||
	    !nearly_equal(hudLabel->fontSize.getValue(), 10.0f))
	    FAIL("view controller HUD label should preserve identity, text, and placement");

	if (labelController.replaceHUDLabelOverlay("gqa::label",
		"overlap 2", SbVec2f(22.0f, 32.0f),
		SbColor(0.0f, 1.0f, 0.0f), 14.0f, 102) != 1 ||
	    controllerLabelRoot->getNumChildren() != 1)
	    FAIL("view controller HUD label publication should replace existing labels");
	controllerLabel = static_cast<SoBRLHUDLabelOverlay *>(
			      controllerLabelRoot->getChild(0));
	hudLabel = controllerLabel->getHUDLabel();
	if (!hudLabel ||
	    controllerLabel->sourceId.getValue() != 102 ||
	    bu_strcmp(hudLabel->string[0].getString(), "overlap 2") != 0 ||
	    !nearly_equal(hudLabel->position.getValue()[0], 22.0f) ||
	    !nearly_equal(hudLabel->fontSize.getValue(), 14.0f))
	    FAIL("view controller HUD label replacement should refresh fields");

	if (labelController.replaceHUDLabelOverlay("gqa::label",
		NULL, SbVec2f(0.0f, 0.0f), SbColor(1.0f, 1.0f, 1.0f)) != 1 ||
	    controllerLabelRoot->getNumChildren() != 0)
	    FAIL("view controller HUD label publication should remove named labels");
    }
    controllerLabelRoot->unref();

    bg_line_layer_builder_free(diagnosticBuilder);
    root->unref();
    timing.checkpoint("overlays");

    char dbpath[MAXPATHLEN] = {0};
    char lodCacheDir[MAXPATHLEN] = {0};
    bu_dir(lodCacheDir, MAXPATHLEN, BU_DIR_CURR, "bobol_prototype_lod_cache", NULL);
    bu_dirclear(lodCacheDir);
    bu_mkdir(lodCacheDir);
    bu_setenv("BU_DIR_CACHE", lodCacheDir, 1);

    if (!write_test_db(dbpath, MAXPATHLEN))
	FAIL("failed to create prototype test database");

    struct db_i *dbip = NULL;
    if (!open_database(dbpath, &dbip)) {
	bu_file_delete(dbpath);
	FAIL("failed to open prototype test database");
    }

    /* Direct primitive realization is also a progressive producer.  It must
     * publish its one compact occurrence to the detached-worker handoff just
     * like the general leaf walk; otherwise a qged draw root reaches COMPLETE
     * with a private detached registry and an empty live scene. */
    for (int drawMode : {SoBRLDatabaseSource::WIREFRAME,
	SoBRLDatabaseSource::SHADED}) {
	SoBRLDatabaseSource *streamSource = new SoBRLDatabaseSource;
	streamSource->ref();
	streamSource->setDatabase(dbip);
	streamSource->path = "box.s";
	streamSource->drawMode = drawMode;
	streamSource->sourceRevision = drawMode ==
	    SoBRLDatabaseSource::WIREFRAME ? 5 : 6;
	BObolCompactOccurrenceStream directStream;
	const SbBool streamRealized = drawMode ==
	    SoBRLDatabaseSource::WIREFRAME ?
	    streamSource->realizeDatabaseWireframe(&directStream) :
	    streamSource->realizeDatabaseMesh(&directStream);
	std::vector<BObolCompactOccurrence> streamed;
	(void)directStream.drain(streamed, 4);
	BObolCompactSourceProfile streamProfile;
	size_t preparationCompleted = 0;
	size_t preparationTotal = 0;
	directStream.getPreparationWorkCount(preparationCompleted,
	    preparationTotal);
	std::vector<BObolCompactManifestOccurrence> manifest;
	const bool manifestReady = directStream.takeManifest(manifest);
	if (!streamRealized || streamed.size() != 1 ||
	    !streamed[0].geometry ||
	    !BU_STR_EQUAL(streamed[0].summary.path.getString(), "/box.s") ||
	    directStream.getExpectedCount() != 1 ||
	    preparationCompleted != 1 || preparationTotal != 1 ||
	    !directStream.getSourceProfile(streamProfile) ||
	    !streamProfile.valid || streamProfile.occurrenceCount != 1 ||
	    streamProfile.uniqueAssetCount != 1 ||
	    streamProfile.encodedSourceBytes == 0 ||
	    streamProfile.largestAssetBytes != streamProfile.encodedSourceBytes ||
	    !manifestReady || manifest.size() != 1) {
	    streamSource->unref();
	    FAIL("direct primitive realization should close its one-occurrence stream contract");
	}
	streamSource->unref();
    }

    /* An empty combination can prevent librt from producing an evaluated CSG
     * bound.  The exact retained-presentation bound must still make the source
     * immediately usable for autoview in both drawing modes. */
    for (int drawMode : {SoBRLDatabaseSource::WIREFRAME,
	SoBRLDatabaseSource::SHADED}) {
	SoBRLDatabaseSource *partialSource = new SoBRLDatabaseSource;
	partialSource->ref();
	partialSource->setDatabase(dbip);
	partialSource->path = "partial_assembly.c";
	partialSource->drawMode = drawMode;
	partialSource->sourceRevision = drawMode ==
	    SoBRLDatabaseSource::WIREFRAME ? 10 : 11;
	BObolCompactOccurrenceStream stream;
	const SbBool realized = drawMode == SoBRLDatabaseSource::WIREFRAME ?
	    partialSource->realizeDatabaseWireframe(&stream) :
	    partialSource->realizeDatabaseMesh(&stream);
	SbBox3f bounds;
	if (!realized || !partialSource->hasExactSourceBounds() ||
	    !partialSource->getSourceBounds(bounds) || bounds.isEmpty() ||
	    !nearly_equal(bounds.getMin()[0], -2.0f) ||
	    !nearly_equal(bounds.getMax()[0], 3.0f) ||
	    !nearly_equal(bounds.getMin()[1], -3.0f) ||
	    !nearly_equal(bounds.getMax()[1], 4.0f) ||
	    !nearly_equal(bounds.getMin()[2], -4.0f) ||
	    !nearly_equal(bounds.getMax()[2], 5.0f)) {
	    partialSource->unref();
	    FAIL("partially drawable combinations should retain exact presentation bounds");
	}
	partialSource->unref();
    }

    /* The non-progressive shaded combination path learns its population only
     * after the serial leaf walk.  It must close the same stream contract as
     * direct leaves and progressive coverage rather than publishing geometry
     * with a zero denominator. */
    {
	SoBRLDatabaseSource *streamSource = new SoBRLDatabaseSource;
	streamSource->ref();
	streamSource->setDatabase(dbip);
	streamSource->path = "assembly.c";
	streamSource->drawMode = SoBRLDatabaseSource::SHADED;
	streamSource->sourceRevision = 9;
	BObolCompactOccurrenceStream stream;
	const SbBool realized = streamSource->realizeDatabaseMesh(&stream);
	std::vector<BObolCompactOccurrence> occurrences;
	(void)stream.drain(occurrences, 4);
	size_t preparationCompleted = 0;
	size_t preparationTotal = 0;
	stream.getPreparationWorkCount(preparationCompleted, preparationTotal);
	BObolCompactSourceProfile profile;
	std::vector<BObolCompactManifestOccurrence> manifest;
	if (!realized || occurrences.size() != 2 ||
	    stream.getExpectedCount() != 2 ||
	    preparationCompleted != 2 || preparationTotal != 2 ||
	    !stream.getSourceProfile(profile) || !profile.valid ||
	    profile.occurrenceCount != 2 || profile.uniqueAssetCount != 1 ||
	    profile.reusedOccurrenceCount != 1 ||
	    !stream.takeManifest(manifest) || manifest.size() != 2) {
	    streamSource->unref();
	    FAIL("non-progressive shaded combinations should close their compact stream contract");
	}
	streamSource->unref();
    }

    /* Exercise the exact qged failure regime: a bare top-level BoT whose
     * standing AABB carries a lazy PoP request.  The direct path must publish
     * both the drawable occurrence and its complete source/profile census;
     * wrapping the same BoT in a region must not be required for refinement. */
    constexpr float directBotViewScale = 100.0f;
    constexpr int directBotViewWidth = 100;
    constexpr int directBotViewHeight = 100;
    for (int drawMode : {SoBRLDatabaseSource::WIREFRAME,
	SoBRLDatabaseSource::SHADED}) {
	SoBRLDatabaseSource *botStreamSource = new SoBRLDatabaseSource;
	botStreamSource->ref();
	botStreamSource->setDatabase(dbip);
	botStreamSource->path = "tet.bot";
	botStreamSource->drawMode = drawMode;
	botStreamSource->lodBotThreshold = 1;
	botStreamSource->sourceRevision = drawMode ==
	    SoBRLDatabaseSource::WIREFRAME ? 7 : 8;
	botStreamSource->setRealizationViewPolicy(TRUE, TRUE, TRUE,
	    directBotViewScale, 1.0f, directBotViewWidth,
	    directBotViewHeight, 1, 0.0f, 0.0f);
	BObolCompactOccurrenceStream botStream;
	const SbBool realized = drawMode == SoBRLDatabaseSource::WIREFRAME ?
	    botStreamSource->realizeDatabaseWireframe(&botStream) :
	    botStreamSource->realizeDatabaseMesh(&botStream);
	std::vector<BObolCompactOccurrence> occurrences;
	(void)botStream.drain(occurrences, 0);
	/* Whole-target coverage is a priority record, not an authoritative
	 * leaf or part of the manifest's population denominator. */
	const BObolCompactOccurrence *leaf = NULL;
	bool validDelivery = true;
	size_t overviews = 0;
	for (const auto &entry : occurrences) {
	    if (entry.summary.geometryKind == "overview-aabb") {
		SbBox3f coverageBounds;
		overviews++;
		validDelivery = validDelivery && overviews == 1 && entry.geometry &&
		    !entry.lodBacked && !entry.sourceMeshRequestValid &&
		    botStream.hasCoverageBoundsComplete() &&
		    botStream.hasCoverageBoundsDrained() &&
		    botStream.getCoverageBounds(coverageBounds) && !coverageBounds.isEmpty();
	    } else if (leaf) {
		validDelivery = false;
	    } else {
		leaf = &entry;
	    }
	}
	BObolCompactSourceProfile profile;
	std::vector<BObolCompactManifestOccurrence> manifest;
	const bool haveProfile = botStream.getSourceProfile(profile);
	const bool haveManifest = botStream.takeManifest(manifest);
	if (!realized || !validDelivery || !leaf ||
	    (botStream.hasCoverageBoundsComplete() && overviews != 1) ||
	    !leaf->geometry || !leaf->lodBacked ||
	    !leaf->sourceMeshRequestValid ||
	    leaf->sourceMeshRequest.faceCount != 4 ||
	    !BU_STR_EQUAL(
		leaf->sourceMeshRequest.meshAssetPath.getString(),
		"/tet.bot") ||
	    !BU_STR_EQUAL(
		leaf->sourceMeshRequest.meshAssetName.getString(),
		"tet.bot") ||
	    botStream.getExpectedCount() != 1 ||
	    !haveProfile || !profile.valid ||
	    profile.occurrenceCount != 1 || profile.uniqueAssetCount != 1 ||
	    !haveManifest || manifest.size() != 1 ||
	    !manifest[0].sourceMeshRequestValid ||
	    !BU_STR_EQUAL(manifest[0].meshAssetPath.getString(), "/tet.bot") ||
	    !BU_STR_EQUAL(manifest[0].meshAssetName.getString(), "tet.bot")) {
	    fprintf(stderr, "direct BoT stream: mode=%d realized=%d occurrences=%zu "
		    "expected=%zu profile=%d/%d leaves=%llu assets=%llu manifest=%d/%zu\n",
		    drawMode, realized, occurrences.size(), botStream.getExpectedCount(),
		    haveProfile, profile.valid,
		    static_cast<unsigned long long>(profile.occurrenceCount),
		    static_cast<unsigned long long>(profile.uniqueAssetCount),
		    haveManifest, manifest.size());
	    botStreamSource->unref();
	    FAIL("bare top-level BoT should publish a complete progressive stream contract");
	}
	botStreamSource->unref();
    }

    /* A path ending in a primitive is still an assembled occurrence.  The
     * direct-leaf optimization must retain every parent member transform even
     * though it imports only the terminal primitive payload. */
    for (int drawMode : {SoBRLDatabaseSource::WIREFRAME,
	SoBRLDatabaseSource::SHADED}) {
	SoBRLDatabaseSource *transformedSource = new SoBRLDatabaseSource;
	transformedSource->ref();
	transformedSource->setDatabase(dbip);
	transformedSource->path = "assembly.c/left.c/box.s";
	transformedSource->drawMode = drawMode;
	transformedSource->sourceRevision = drawMode ==
	    SoBRLDatabaseSource::WIREFRAME ? 15 : 16;
	BObolCompactOccurrenceStream transformedStream;
	const SbBool transformedRealized = drawMode ==
	    SoBRLDatabaseSource::WIREFRAME ?
	    transformedSource->realizeDatabaseWireframe(&transformedStream) :
	    transformedSource->realizeDatabaseMesh(&transformedStream);
	std::vector<BObolCompactOccurrence> transformedOccurrences;
	(void)transformedStream.drain(transformedOccurrences, 4);
	SbVec3f transformedOrigin;
	if (transformedOccurrences.size() == 1)
	    transformedOccurrences[0].localTransform.multVecMatrix(
		SbVec3f(0.0f, 0.0f, 0.0f), transformedOrigin);
	SoGetBoundingBoxAction transformedBounds(viewport);
	transformedBounds.apply(transformedSource);
	const SbBox3f transformedBox = transformedBounds.getBoundingBox();
	if (!transformedRealized || transformedOccurrences.size() != 1 ||
	    !transformedOccurrences[0].geometry ||
	    !nearly_equal(transformedOrigin[0], 10.0f) ||
	    transformedBox.isEmpty() ||
	    !nearly_equal(transformedBox.getMin()[0], 8.0f) ||
	    !nearly_equal(transformedBox.getMax()[0], 13.0f)) {
	    transformedSource->unref();
	    FAIL("direct primitive realization should preserve its full-path transform");
	}
	transformedSource->unref();
    }

    root = new SoSeparator;
    root->ref();

    SoBRLDatabaseSource *missingSource = new SoBRLDatabaseSource;
    missingSource->setDatabase(dbip);
    missingSource->path = "missing.s";
    missingSource->drawMode = SoBRLDatabaseSource::SHADED;
    missingSource->sourceRevision = 1;
    root->addChild(missingSource);

    SoBRLRealizeAction failedRealize;
    failedRealize.apply(root);
    if (failedRealize.getFailedSourceCount() != 1 ||
	failedRealize.getRealizedSourceCount() != 0 ||
	missingSource->realizationStatus.getValue() != SoBRLDatabaseSource::FAILED)
	FAIL("database realization failure should be counted and mark the source failed");
    if (missingSource->realizationDiagnostic.getValue().getLength() == 0 ||
	!strstr(missingSource->realizationDiagnostic.getValue().getString(), "missing.s") ||
	failedRealize.getDiagnostics().getLength() == 0 ||
	!strstr(failedRealize.getDiagnostics().getString(), "missing.s"))
	FAIL("database realization failure should report source and action diagnostics");

    BObolSceneController failedController(root);
    if (failedController.realizePending() ||
	failedController.getLastFailedSourceCount() != 1 ||
	failedController.getLastDiagnostics().getLength() == 0 ||
	!strstr(failedController.getLastDiagnostics().getString(), "missing.s"))
	FAIL("scene controller should expose realization failure diagnostics");

    root->unref();

    root = new SoSeparator;
    root->ref();

    source = new SoBRLDatabaseSource;
    source->setDatabase(dbip);
    source->path = "box.s";
    source->sourceRevision = 7;
    root->addChild(source);

    if (source->getDatabase() != dbip)
	FAIL("database source should retain application-provided db_i pointer");

    SoBRLRealizeAction dbRealize;
    dbRealize.apply(root);
    if (dbRealize.getRealizedSourceCount() != 1)
	FAIL("database-backed realization should realize one source");
    if (source->realizationStatus.getValue() != SoBRLDatabaseSource::REALIZED)
	FAIL("database-backed source realization status should be REALIZED");
    if (!source->hasExactSourceBounds())
	FAIL("completed direct database realization should certify exact source bounds");

    /* Direct and grouped primitives use librt's effective color, including
     * its default when no attribute is present. Region identity is separate. */
    SbColor primitiveColor;
    {
	db_full_path path;
	db_full_path_init(&path);
	if (db_string_to_path(&path, dbip, "box.s") != 0) {
	    db_free_full_path(&path);
	    FAIL("primitive color reference path should resolve");
	}
	bu_color color;
	db_full_path_color(&color, &path, dbip);
	db_free_full_path(&path);
	fastf_t rgb[3];
	if (!bu_color_to_rgb_floats(&color, rgb))
	    FAIL("primitive color reference should be valid RGB");
	primitiveColor.setValue(float(rgb[0]), float(rgb[1]), float(rgb[2]));
    }
    BObolRealizedShapeSummary directWireSummary;
    if (!source->hasCompactInstanceIndex() ||
	source->getCompactInstanceCount() != 1 ||
	source->getRealizedShapeCount() != 0 ||
	!source->getRealizedShapeSummary(0, directWireSummary) ||
	!directWireSummary.valid)
	FAIL("database-backed source should produce one carrier-free wire occurrence");
    if (directWireSummary.segmentCount <= 4)
	FAIL("database-backed source should not fall back to the synthetic square");

    if (bu_strcmp(directWireSummary.path.getString(), "/box.s") != 0)
	FAIL("direct primitive shape should preserve its full database path");
    if (bu_strcmp(directWireSummary.sourceName.getString(), "box.s") != 0 ||
	bu_strcmp(directWireSummary.sourceType.getString(), "arb8") != 0 ||
	directWireSummary.sourceId != 7 ||
	!directWireSummary.materialColorValid ||
	!directWireSummary.materialColor.equals(primitiveColor, SMALL_FASTF) ||
	directWireSummary.regionId != 0)
	FAIL("direct primitive shape should preserve primitive identity fields");
    if (source->hasCompiledAssembly())
	FAIL("database source should not publish a compiled CAD assembly before render preparation");
    if (source->prepareCompiledAssembly() != 1 ||
	!source->hasCompiledAssembly() ||
	source->getCompiledAssemblyPartCount() != 1 ||
	source->getCompiledAssemblyInstanceCount() != 1)
	FAIL("direct primitive wire realization should prepare one compiled CAD part instance");

    SoGetBoundingBoxAction dbBBoxAction(viewport);
    dbBBoxAction.apply(root);
    bbox = dbBBoxAction.getBoundingBox();
    if (bbox.isEmpty())
	FAIL("database-backed source should contribute a bounding box");
    if (!nearly_equal(bbox.getMin()[0], -2.0f) ||
	!nearly_equal(bbox.getMax()[0], 3.0f) ||
	!nearly_equal(bbox.getMin()[1], -3.0f) ||
	!nearly_equal(bbox.getMax()[1], 4.0f) ||
	!nearly_equal(bbox.getMin()[2], -4.0f) ||
	!nearly_equal(bbox.getMax()[2], 5.0f))
	FAIL("database-backed bounding box should come from real .g wireframe geometry");

    SoSeparator *controllerDbRoot = new SoSeparator;
    controllerDbRoot->ref();
    controllerDbRoot->addChild(new SoSeparator);
    {
	BObolViewController dbController(controllerDbRoot, NULL);
	dbController.clearRenderRequest();
	if (dbController.replaceDatabaseSource("box.s", dbip,
					       SoBRLDatabaseSource::WIREFRAME, 71) != 1 ||
	    dbController.getDatabaseSourceCount() != 1 ||
	    controllerDbRoot->getNumChildren() != 2 ||
	    !dbController.isRenderRequested() ||
	    bu_strcmp(dbController.getRenderReason().getString(),
		   "database-source") != 0)
	    FAIL("view controller should publish database sources into the Obol scene");

	SoBRLDatabaseSource *controllerSource = dbController.getDatabaseSource(0);
	if (!controllerSource ||
	    controllerSource->getDatabase() != dbip ||
	    bu_strcmp(controllerSource->path.getValue().getString(), "box.s") != 0 ||
	    controllerSource->drawMode.getValue() != SoBRLDatabaseSource::WIREFRAME ||
	    controllerSource->sourceRevision.getValue() != 71 ||
	    !controllerSource->needsRealization())
	    FAIL("view controller database source should preserve path, database, mode, and revision");
	if (!dbController.realizePending() ||
	    controllerSource->realizationStatus.getValue() != SoBRLDatabaseSource::REALIZED ||
	    !controllerSource->hasRealizedWireGeometry() ||
	    controllerSource->getRealizedShapeCount() != 0)
	    FAIL("view controller database source should realize through the scene controller");
	SoDB::getSensorManager()->processDelayQueue(TRUE);
	if (controllerSource->needsRealization() ||
	    controllerSource->realizationStatus.getValue() != SoBRLDatabaseSource::REALIZED)
	    FAIL("view controller database source replacement should not leave delayed stale sensors after realization");
	if (dbController.prepareRtPickCaches() != 1 ||
	    dbController.getRtPickCacheCount() != 1 ||
	    !dbController.getRtPickCache(0) ||
	    !dbController.getRtPickCache(0)->isReady() ||
	    dbController.getRtPickCache(0)->getObjectPathCount() != 1)
	    FAIL("view controller should prepare controller-owned RT pick caches for database sources");
	BObolRtPickCache *rtPickCache = dbController.getRtPickCache(0);
	std::vector<BObolRtPickResult> controllerRtPicks;
	if (dbController.pickRtExactRay(controllerRtPicks,
					SbVec3f(0.0f, 0.0f, 10.0f),
					SbVec3f(0.0f, 0.0f, -1.0f), TRUE) != 1 ||
	    controllerRtPicks.size() != 1 ||
	    !controllerRtPicks[0].hit ||
	    bu_strcmp(controllerRtPicks[0].detail.getSourceName().getString(),
		   "box.s") != 0 ||
	    bu_strcmp(controllerRtPicks[0].detail.getSourceType().getString(),
		   "arb8") != 0 ||
	    !strstr(controllerRtPicks[0].detail.getPath().getString(),
		    "box.s"))
	    FAIL("view controller should expose cache-backed RT exact ray picks outside qtcad");
	std::vector<BObolRtPickResult> controllerRtMisses;
	if (dbController.pickRtExactRay(controllerRtMisses,
					SbVec3f(100.0f, 100.0f, 10.0f),
					SbVec3f(0.0f, 0.0f, -1.0f), TRUE) != 0 ||
	    !controllerRtMisses.empty())
	    FAIL("view controller cache-backed RT exact ray pick should report misses outside qtcad");
	if (dbController.prepareRtPickCaches() != 1 ||
	    dbController.getRtPickCache(0) != rtPickCache)
	    FAIL("view controller should reuse unchanged RT pick caches");
	controllerSource->sourceRevision = 99;
	if (dbController.prepareRtPickCaches() != 1 ||
	    dbController.getRtPickCacheSourceRevision(0) != 99)
	    FAIL("view controller should invalidate RT pick caches when source revisions change");

	if (dbController.replaceDatabaseSource("/box.s", dbip,
					       SoBRLDatabaseSource::WIREFRAME, 72) != 1 ||
	    dbController.getDatabaseSourceCount() != 1 ||
	    controllerDbRoot->getNumChildren() != 2 ||
	    dbController.getDatabaseSource(0)->sourceRevision.getValue() != 72 ||
	    dbController.getRtPickCacheCount() != 0)
	    FAIL("view controller database source replacement should match slash-equivalent paths");

	if (dbController.prepareRtPickCaches() != 1)
	    FAIL("view controller should rebuild RT pick caches after source replacement");
	if (dbController.removeDatabaseSource("box.s") != 1 ||
	    dbController.getDatabaseSourceCount() != 0 ||
	    controllerDbRoot->getNumChildren() != 1 ||
	    dbController.getRtPickCacheCount() != 0)
	    FAIL("view controller database source removal should leave non-source scene nodes");

	if (dbController.replaceDatabaseSource("box.s", dbip,
					       SoBRLDatabaseSource::WIREFRAME, 73) != 1 ||
	    dbController.replaceDatabaseSource("ball.s", dbip,
					       SoBRLDatabaseSource::SHADED, 74) != 1 ||
	    dbController.getDatabaseSourceCount() != 2 ||
	    dbController.prepareRtPickCaches() != 2 ||
	    dbController.clearDatabaseSources() != 2 ||
	    dbController.getDatabaseSourceCount() != 0 ||
	    controllerDbRoot->getNumChildren() != 1 ||
	    dbController.getRtPickCacheCount() != 0)
	    FAIL("view controller should clear only database source scene nodes");
    }
    controllerDbRoot->unref();

    source->drawMode = SoBRLDatabaseSource::SHADED;
    if (!source->needsRealization() ||
	source->staleReason.getValue() != SoBRLDatabaseSource::STALE_DRAW)
	FAIL("database source draw-mode change should invalidate only draw realization state");

    SoBRLRealizeAction dbMeshRealize;
    dbMeshRealize.apply(root);
    if (dbMeshRealize.getRealizedSourceCount() != 1)
	FAIL("database-backed shaded realization should realize one source");
    if (source->realizationStatus.getValue() != SoBRLDatabaseSource::REALIZED)
	FAIL("database-backed shaded source realization status should be REALIZED");
    if (source->getRealizedShapeCount() != 0)
	FAIL("database-backed shaded realization should replace stale wireframe children");
    BObolRealizedShapeSummary directMeshSummary;
    if (!source->hasRealizedMeshGeometry() ||
	source->getRealizedMeshCount() != 0 ||
	!source->getRealizedShapeSummary(0, directMeshSummary) ||
	!directMeshSummary.valid)
	FAIL("database-backed shaded realization should produce one carrier-free mesh occurrence");
    if (directMeshSummary.triangleCount != 12)
	FAIL("database-backed ARB mesh should contain triangulated faces");
    if (bu_strcmp(directMeshSummary.path.getString(), "/box.s") != 0)
	FAIL("database-backed mesh should preserve its full database path");
    if (bu_strcmp(directMeshSummary.sourceName.getString(), "box.s") != 0 ||
	bu_strcmp(directMeshSummary.sourceType.getString(), "arb8") != 0 ||
	directMeshSummary.sourceId != 7 || !directMeshSummary.materialColorValid ||
	!directMeshSummary.materialColor.equals(primitiveColor, SMALL_FASTF) ||
	directMeshSummary.regionId != 0)
	FAIL("database-backed mesh should preserve primitive identity fields");
    if (source->prepareCompiledAssembly() != 1 ||
	!source->hasCompiledAssembly() ||
	source->getCompiledAssemblyPartCount() != 1 ||
	source->getCompiledAssemblyInstanceCount() != 1)
	FAIL("direct primitive shaded realization should prepare one compiled CAD part instance");

    SoGetBoundingBoxAction dbMeshBBoxAction(viewport);
    dbMeshBBoxAction.apply(root);
    bbox = dbMeshBBoxAction.getBoundingBox();
    if (bbox.isEmpty() ||
	!nearly_equal(bbox.getMin()[0], -2.0f) ||
	!nearly_equal(bbox.getMax()[0], 3.0f) ||
	!nearly_equal(bbox.getMin()[1], -3.0f) ||
	!nearly_equal(bbox.getMax()[1], 4.0f) ||
	!nearly_equal(bbox.getMin()[2], -4.0f) ||
	!nearly_equal(bbox.getMax()[2], 5.0f))
	FAIL("database-backed mesh bounding box should come from Obol mesh fields");

    SoRayPickAction dbMeshPick(viewport);
    dbMeshPick.setRay(SbVec3f(0.0f, 0.0f, 10.0f), SbVec3f(0.0f, 0.0f, -1.0f));
    dbMeshPick.apply(root);
    pickedPoint = dbMeshPick.getPickedPoint();
    if (!pickedPoint)
	FAIL("database-backed mesh ray pick should hit shaded geometry");
    rawDetail = pickedPoint->getDetail();
    if (!rawDetail || !rawDetail->isOfType(SoBRLPickDetail::getClassTypeId()))
	FAIL("database-backed mesh pick should return a BRL-CAD Obol pick detail");
    pickDetail = static_cast<const SoBRLPickDetail *>(rawDetail);
    if (bu_strcmp(pickDetail->getPath().getString(), "/box.s") != 0 ||
	pickDetail->getPrimitiveKind() != SoBRLPickDetail::FACE)
	FAIL("database-backed mesh pick detail should preserve face identity");
    if (bu_strcmp(pickDetail->getSourceName().getString(), "box.s") != 0 ||
	bu_strcmp(pickDetail->getSourceType().getString(), "arb8") != 0 ||
	pickDetail->getSourceId() != 7 ||
	!pickDetail->hasMaterialColor() ||
	!pickDetail->getMaterialColor().equals(primitiveColor, SMALL_FASTF) ||
	pickDetail->getRegionId() != 0)
	FAIL("database-backed mesh pick detail should preserve primitive identity fields");

    SoBRLExportAction dbMeshExport;
    dbMeshExport.apply(root);
    if (dbMeshExport.getLineCount() != 0 ||
	dbMeshExport.getTriangleCount() != 12)
	FAIL("database-backed shaded export should collect mesh triangles, not wire lines");
    if (export_triangle_path_count(dbMeshExport, "/box.s") != 12)
	FAIL("database-backed shaded export should preserve mesh path identity");
    const SoBRLExportAction::TriangleRecord *boxTriangle =
	export_triangle_with_path(dbMeshExport, "/box.s");
    if (!boxTriangle ||
	bu_strcmp(boxTriangle->sourceName.getString(), "box.s") != 0 ||
	bu_strcmp(boxTriangle->sourceType.getString(), "arb8") != 0 ||
	boxTriangle->sourceId != 7 ||
	!boxTriangle->materialColorValid ||
	!boxTriangle->materialColor.equals(primitiveColor, SMALL_FASTF) ||
	boxTriangle->regionId != 0)
	FAIL("database-backed shaded export should preserve primitive identity");
    bbox = dbMeshExport.getBounds();
    if (bbox.isEmpty() ||
	!nearly_equal(bbox.getMin()[0], -2.0f) ||
	!nearly_equal(bbox.getMax()[0], 3.0f) ||
	!nearly_equal(bbox.getMin()[2], -4.0f) ||
	!nearly_equal(bbox.getMax()[2], 5.0f))
	FAIL("database-backed shaded export should report mesh bounds");

    SoBRLMeasureAction dbMeshMeasure;
    dbMeshMeasure.setQueryPoint(SbVec3f(0.0f, 0.0f, 10.0f));
    dbMeshMeasure.apply(root);
    if (!dbMeshMeasure.hasFaces() ||
	dbMeshMeasure.getShapeCount() != 1 ||
	dbMeshMeasure.getTriangleCount() != 12 ||
	!nearly_equal(dbMeshMeasure.getSurfaceArea(), 286.0f))
	FAIL("database-backed shaded measure should report mesh face metrics");
    bbox = dbMeshMeasure.getBounds();
    if (bbox.isEmpty() ||
	!nearly_equal(bbox.getMin()[0], -2.0f) ||
	!nearly_equal(bbox.getMax()[0], 3.0f) ||
	!nearly_equal(bbox.getMin()[1], -3.0f) ||
	!nearly_equal(bbox.getMax()[1], 4.0f) ||
	!nearly_equal(bbox.getMin()[2], -4.0f) ||
	!nearly_equal(bbox.getMax()[2], 5.0f))
	FAIL("database-backed shaded measure should report mesh field bounds");
    if (!dbMeshMeasure.hasNearestPrimitive() ||
	dbMeshMeasure.getNearestPrimitiveKind() != SoBRLMeasureAction::FACE ||
	bu_strcmp(dbMeshMeasure.getNearestPath().getString(), "/box.s") != 0 ||
	!nearly_equal(dbMeshMeasure.getNearestPoint()[0], 0.0f) ||
	!nearly_equal(dbMeshMeasure.getNearestPoint()[1], 0.0f) ||
	!nearly_equal(dbMeshMeasure.getNearestPoint()[2], 5.0f))
	FAIL("database-backed shaded measure should report nearest mesh face identity");

    source->path = "ball.s";
    source->sourceRevision = 17;
    if (!source->needsRealization() ||
	source->staleReason.getValue() == SoBRLDatabaseSource::STALE_NONE)
	FAIL("database source path change should invalidate shaded realization state");

    SoBRLRealizeAction sphereMeshRealize;
    sphereMeshRealize.apply(root);
    if (sphereMeshRealize.getRealizedSourceCount() != 1)
	FAIL("database-backed sphere shaded realization should realize one source");
    if (source->realizationStatus.getValue() != SoBRLDatabaseSource::REALIZED)
	FAIL("database-backed sphere shaded source realization status should be REALIZED");
    BObolRealizedShapeSummary sphereSummary;
    if (source->getRealizedMeshCount() != 0 ||
	!mesh_summary_with_path(source, "/ball.s", sphereSummary))
	FAIL("database-backed sphere shaded realization should produce one carrier-free mesh occurrence");
    if (sphereSummary.triangleCount <= 12)
	FAIL("database-backed sphere mesh should come from generalized tessellation, not ARB triangulation");
    int defaultSphereTriangleCount = sphereSummary.triangleCount;

    SoGetBoundingBoxAction sphereBBoxAction(viewport);
    sphereBBoxAction.apply(root);
    bbox = sphereBBoxAction.getBoundingBox();
    if (bbox.isEmpty() ||
	bbox.getMin()[0] > -1.9f ||
	bbox.getMax()[0] < 1.9f ||
	bbox.getMin()[1] > -1.9f ||
	bbox.getMax()[1] < 1.9f ||
	bbox.getMin()[2] > -1.9f ||
	bbox.getMax()[2] < 1.9f)
	FAIL("database-backed tessellated sphere mesh should report spherical bounds");

    SoRayPickAction spherePick(viewport);
    spherePick.setRay(SbVec3f(0.0f, 0.0f, 5.0f), SbVec3f(0.0f, 0.0f, -1.0f));
    spherePick.apply(root);
    pickedPoint = spherePick.getPickedPoint();
    if (!pickedPoint)
	FAIL("database-backed tessellated sphere pick should hit shaded geometry");
    rawDetail = pickedPoint->getDetail();
    if (!rawDetail || !rawDetail->isOfType(SoBRLPickDetail::getClassTypeId()))
	FAIL("database-backed tessellated sphere pick should return a BRL-CAD Obol pick detail");
    pickDetail = static_cast<const SoBRLPickDetail *>(rawDetail);
    if (bu_strcmp(pickDetail->getPath().getString(), "/ball.s") != 0 ||
	pickDetail->getPrimitiveKind() != SoBRLPickDetail::FACE)
	FAIL("database-backed tessellated sphere pick detail should preserve face identity");

    SoBRLExportAction sphereExport;
    sphereExport.apply(root);
    if (sphereExport.getLineCount() != 0 ||
	sphereExport.getTriangleCount() != sphereSummary.triangleCount ||
	export_triangle_path_count(sphereExport, "/ball.s") != sphereSummary.triangleCount)
	FAIL("database-backed tessellated sphere export should collect mesh triangles with path identity");

    SoBRLMeasureAction sphereMeasure;
    sphereMeasure.setQueryPoint(SbVec3f(0.0f, 0.0f, 3.0f));
    sphereMeasure.apply(root);
    if (!sphereMeasure.hasFaces() ||
	sphereMeasure.getShapeCount() != 1 ||
	sphereMeasure.getTriangleCount() != sphereSummary.triangleCount ||
	sphereMeasure.getSurfaceArea() <= 35.0f ||
	sphereMeasure.getSurfaceArea() >= 70.0f)
	FAIL("database-backed tessellated sphere measure should report mesh face metrics");
    if (!sphereMeasure.hasNearestPrimitive() ||
	sphereMeasure.getNearestPrimitiveKind() != SoBRLMeasureAction::FACE ||
	bu_strcmp(sphereMeasure.getNearestPath().getString(), "/ball.s") != 0 ||
	sphereMeasure.getNearestPoint()[2] < 1.8f ||
	sphereMeasure.getNearestPoint()[2] > 2.1f)
	FAIL("database-backed tessellated sphere measure should report nearest mesh face identity");

    SoBRLSnapAction sphereSnap;
    sphereSnap.setEnabledKinds(SoBRLSnapAction::FACE_NEAREST);
    sphereSnap.setQueryPoint(SbVec3f(0.0f, 0.0f, 3.0f));
    sphereSnap.setTolerance(1.25f);
    sphereSnap.apply(root);
    if (!sphereSnap.hasCandidate() ||
	sphereSnap.getKind() != SoBRLSnapAction::FACE_NEAREST ||
	bu_strcmp(sphereSnap.getPath().getString(), "/ball.s") != 0 ||
	sphereSnap.getPoint()[2] < 1.8f ||
	sphereSnap.getPoint()[2] > 2.1f)
	FAIL("database-backed tessellated sphere snap should report nearest mesh face identity");

    source->tessellationRelTol = 0.25f;
    if (!source->needsRealization() ||
	!(source->staleReason.getValue() & SoBRLDatabaseSource::STALE_TESSELLATION))
	FAIL("database source tessellation tolerance changes should invalidate shaded realization state");

    SoBRLRealizeAction coarseSphereRealize;
    coarseSphereRealize.apply(root);
    if (coarseSphereRealize.getRealizedSourceCount() != 1)
	FAIL("database-backed coarse sphere realization should realize one source");
    BObolRealizedShapeSummary coarseSphereSummary;
    if (!mesh_summary_with_path(source, "/ball.s", coarseSphereSummary) ||
	coarseSphereSummary.triangleCount <= 0)
	FAIL("database-backed coarse sphere realization should produce mesh geometry");
    if (coarseSphereSummary.triangleCount >= defaultSphereTriangleCount)
	FAIL("coarser tessellation tolerance should reduce generated sphere triangle count");

    SoBRLExportAction coarseSphereExport;
    coarseSphereExport.apply(root);
    if (coarseSphereExport.getTriangleCount() != coarseSphereSummary.triangleCount ||
	export_triangle_path_count(coarseSphereExport, "/ball.s") != coarseSphereSummary.triangleCount)
	FAIL("database-backed coarse sphere export should use re-realized mesh geometry");

    source->path = "ell.s";
    source->sourceRevision = 18;
    source->tessellationRelTol = 0.05f;
    if (!source->needsRealization() ||
	source->staleReason.getValue() == SoBRLDatabaseSource::STALE_NONE)
	FAIL("database source curved primitive/tolerance changes should invalidate realization state");

    SoBRLRealizeAction ellipsoidRealize;
    ellipsoidRealize.apply(root);
    if (ellipsoidRealize.getRealizedSourceCount() != 1)
	FAIL("database-backed ellipsoid shaded realization should realize one source");
    BObolRealizedShapeSummary ellipsoidSummary;
    if (!mesh_summary_with_path(source, "/ell.s", ellipsoidSummary) ||
	ellipsoidSummary.triangleCount <= 12)
	FAIL("database-backed ellipsoid mesh should come from generalized tessellation");

    SoGetBoundingBoxAction ellipsoidBBoxAction(viewport);
    ellipsoidBBoxAction.apply(root);
    bbox = ellipsoidBBoxAction.getBoundingBox();
    if (bbox.isEmpty() ||
	bbox.getMin()[0] > 6.1f ||
	bbox.getMax()[0] < 9.9f ||
	bbox.getMin()[1] > -0.9f ||
	bbox.getMax()[1] < 0.9f ||
	bbox.getMin()[2] > -2.9f ||
	bbox.getMax()[2] < 2.9f)
	FAIL("database-backed tessellated ellipsoid mesh should report ellipsoid bounds");

    SoBRLExportAction ellipsoidExport;
    ellipsoidExport.apply(root);
    if (ellipsoidExport.getTriangleCount() != ellipsoidSummary.triangleCount ||
	export_triangle_path_count(ellipsoidExport, "/ell.s") != ellipsoidSummary.triangleCount)
	FAIL("database-backed tessellated ellipsoid export should collect mesh triangles with path identity");

    SoBRLMeasureAction ellipsoidMeasure;
    ellipsoidMeasure.setQueryPoint(SbVec3f(8.0f, 0.0f, 5.0f));
    ellipsoidMeasure.apply(root);
    if (!ellipsoidMeasure.hasFaces() ||
	ellipsoidMeasure.getTriangleCount() != ellipsoidSummary.triangleCount ||
	ellipsoidMeasure.getSurfaceArea() <= 20.0f)
	FAIL("database-backed tessellated ellipsoid measure should report mesh face metrics");

    source->path = "tgc.s";
    source->sourceRevision = 19;
    if (!source->needsRealization())
	FAIL("database source TGC path change should invalidate shaded realization state");

    SoBRLRealizeAction tgcRealize;
    tgcRealize.apply(root);
    if (tgcRealize.getRealizedSourceCount() != 1)
	FAIL("database-backed TGC shaded realization should realize one source");
    BObolRealizedShapeSummary tgcSummary;
    if (!mesh_summary_with_path(source, "/tgc.s", tgcSummary) ||
	tgcSummary.triangleCount <= 12)
	FAIL("database-backed TGC mesh should come from generalized tessellation");

    SoBRLExportAction tgcExport;
    tgcExport.apply(root);
    bbox = tgcExport.getBounds();
    if (tgcExport.getTriangleCount() != tgcSummary.triangleCount ||
	export_triangle_path_count(tgcExport, "/tgc.s") != tgcSummary.triangleCount ||
	bbox.isEmpty() ||
	bbox.getMin()[0] > -1.4f ||
	bbox.getMax()[0] < 1.4f ||
	bbox.getMin()[1] > 7.1f ||
	bbox.getMax()[1] < 8.9f ||
	bbox.getMin()[2] > 0.1f ||
	bbox.getMax()[2] < 3.9f)
	FAIL("database-backed tessellated TGC export should report mesh identity and bounds");

    source->path = "tor.s";
    source->sourceRevision = 20;
    if (!source->needsRealization())
	FAIL("database source torus path change should invalidate shaded realization state");

    SoBRLRealizeAction torusRealize;
    torusRealize.apply(root);
    if (torusRealize.getRealizedSourceCount() != 1)
	FAIL("database-backed torus shaded realization should realize one source");
    BObolRealizedShapeSummary torusSummary;
    if (!mesh_summary_with_path(source, "/tor.s", torusSummary) ||
	torusSummary.triangleCount <= 24)
	FAIL("database-backed torus mesh should come from generalized tessellation");

    SoBRLMeasureAction torusMeasure;
    torusMeasure.setQueryPoint(SbVec3f(16.0f, 0.0f, 2.0f));
    torusMeasure.apply(root);
    bbox = torusMeasure.getBounds();
    if (!torusMeasure.hasFaces() ||
	torusMeasure.getTriangleCount() != torusSummary.triangleCount ||
	torusMeasure.getSurfaceArea() <= 70.0f ||
	bbox.isEmpty() ||
	bbox.getMin()[0] > 12.5f ||
	bbox.getMax()[0] < 19.5f ||
	bbox.getMin()[1] > -3.6f ||
	bbox.getMax()[1] < 3.3f ||
	bbox.getMin()[2] > -0.7f ||
	bbox.getMax()[2] < 0.7f)
	FAIL("database-backed tessellated torus measure should report mesh metrics and bounds");

    root->unref();
    timing.checkpoint("database base and curved mesh");

    if (!exercise_generated_primitive(dbip, "rpc.s", 1, 1, viewport))
	FAIL("database-backed RPC primitive coverage should pass");
    if (!exercise_generated_primitive(dbip, "rhc.s", 1, 1, viewport))
	FAIL("database-backed RHC primitive coverage should pass");
    if (!exercise_generated_primitive(dbip, "epa.s", 1, 1, viewport))
	FAIL("database-backed EPA primitive coverage should pass");
    if (!exercise_generated_primitive(dbip, "ehy.s", 1, 1, viewport))
	FAIL("database-backed EHY primitive coverage should pass");
    if (!exercise_generated_primitive(dbip, "eto.s", 1, 1, viewport))
	FAIL("database-backed ETO primitive coverage should pass");
    if (!exercise_generated_primitive(dbip, "hyp.s", 1, 1, viewport))
	FAIL("database-backed HYP primitive coverage should pass");
    if (!exercise_generated_primitive(dbip, "part.s", 1, 1, viewport))
	FAIL("database-backed particle primitive coverage should pass");
    if (!exercise_generated_primitive(dbip, "cline.s", 1, 1, viewport))
	FAIL("database-backed CLINE primitive coverage should pass");
    if (!exercise_generated_primitive(dbip, "hrt.s", 1, 0, viewport))
	FAIL("database-backed HRT wire primitive coverage should pass");
    if (!exercise_generated_primitive_mesh_diagnostic(dbip, "hrt.s", "hrt", viewport))
	FAIL("database-backed HRT shaded diagnostic coverage should pass");
    if (!exercise_generated_primitive(dbip, "pipe.s", 1, 1, viewport))
	FAIL("database-backed pipe primitive coverage should pass");
    if (!exercise_generated_primitive(dbip, "arbn.s", 1, 1, viewport))
	FAIL("database-backed ARBN primitive coverage should pass");
    if (!exercise_generated_primitive(dbip, "ars.s", 1, 1, viewport))
	FAIL("database-backed ARS primitive coverage should pass");
    if (!exercise_generated_primitive(dbip, "nmg.s", 1, 1, viewport))
	FAIL("database-backed NMG primitive coverage should pass");
    if (!exercise_generated_primitive(dbip, "ball.s", 48, 1, viewport))
	FAIL("database-backed sphere primitive coverage should pass");
    if (!exercise_generated_primitive(dbip, "ell.s", 48, 1, viewport))
	FAIL("database-backed ellipsoid primitive coverage should pass");

    char polydbpath[MAXPATHLEN] = {0};
    if (!write_poly_v4_test_db(polydbpath, MAXPATHLEN))
	FAIL("failed to create prototype v4 POLY test database");
    struct db_i *polydbip = NULL;
    if (!open_database(polydbpath, &polydbip)) {
	bu_file_delete(polydbpath);
	FAIL("failed to open prototype v4 POLY test database");
    }
    if (!exercise_generated_primitive(polydbip, "poly.s", 1, 1, viewport))
	FAIL("database-backed legacy POLY primitive coverage should pass");
    db_close(polydbip);
    bu_file_delete(polydbpath);

    char hfdbpath[MAXPATHLEN] = {0};
    char hfdatapath[MAXPATHLEN] = {0};
    if (!write_hf_v4_test_db(hfdbpath, MAXPATHLEN, hfdatapath, MAXPATHLEN))
	FAIL("failed to create prototype v4 HF test database");
    struct db_i *hfdbip = NULL;
    if (!open_database(hfdbpath, &hfdbip)) {
	bu_file_delete(hfdbpath);
	bu_file_delete(hfdatapath);
	FAIL("failed to open prototype v4 HF test database");
    }
    if (!exercise_generated_primitive(hfdbip, "hf.s", 1, 0, viewport))
	FAIL("database-backed legacy HF wire primitive coverage should pass");
    if (!exercise_generated_primitive_mesh_diagnostic(hfdbip, "hf.s", "hf", viewport))
	FAIL("database-backed legacy HF shaded diagnostic coverage should pass");
    db_close(hfdbip);
    bu_file_delete(hfdbpath);
    bu_file_delete(hfdatapath);

    if (!exercise_generated_primitive(dbip, "rect.sketch", 1, 0, viewport))
	FAIL("database-backed sketch wire primitive coverage should pass");
    if (!exercise_generated_primitive_shaded_vlist(dbip, "rect.sketch", 4, viewport))
	FAIL("database-backed sketch shaded vlist coverage should pass");
    if (!exercise_generated_primitive(dbip, "extrude.s", 1, 1, viewport))
	FAIL("database-backed extrude primitive coverage should pass");
    if (!exercise_generated_primitive(dbip, "revolve.s", 1, 0, viewport))
	FAIL("database-backed revolve wire primitive coverage should pass");
    if (!exercise_generated_primitive_mesh_diagnostic(dbip, "revolve.s", "revolve", viewport))
	FAIL("database-backed revolve shaded diagnostic coverage should pass");
    if (!exercise_generated_primitive(dbip, "metaball.s", 1, 1, viewport, 0.01f))
	FAIL("database-backed metaball primitive coverage should pass");
    if (!exercise_generated_primitive(dbip, "superell.s", 1, 0, viewport))
	FAIL("database-backed superell wire primitive coverage should pass");
    if (!exercise_generated_primitive_mesh_diagnostic(dbip, "superell.s", "superell", viewport))
	FAIL("database-backed superell shaded diagnostic coverage should pass");
    if (!exercise_generated_primitive(dbip, "dsp.s", 1, 1, viewport))
	FAIL("database-backed DSP object-data primitive coverage should pass");
    if (!exercise_generated_primitive(dbip, "ebm.s", 1, 1, viewport))
	FAIL("database-backed EBM object-data primitive coverage should pass");
    if (!exercise_generated_primitive(dbip, "vol.s", 1, 1, viewport))
	FAIL("database-backed VOL object-data primitive coverage should pass");
    if (!exercise_generated_primitive(dbip, "brep.s", 1, 0, viewport))
	FAIL("database-backed BREP wire primitive coverage should pass");
    if (!exercise_brep_lod_contract(dbip))
	FAIL("database-backed BREP shaded/wire LoD contract should pass");
    if (!exercise_generated_primitive_wire_diagnostic(dbip, "empty.brep", "brep", viewport))
	FAIL("database-backed empty BREP wire diagnostic coverage should pass");
    if (!exercise_generated_primitive_mesh_diagnostic(dbip, "empty.brep", "brep", viewport))
	FAIL("database-backed empty BREP shaded diagnostic coverage should pass");
    if (!exercise_generated_primitive(dbip, "bspline.s", 1, 0, viewport))
	FAIL("database-backed BSpline wire primitive coverage should pass");
    if (!exercise_generated_primitive_mesh_diagnostic(dbip, "bspline.s", "bspline", viewport))
	FAIL("database-backed BSpline shaded diagnostic coverage should pass");
    if (!exercise_generated_primitive_wire_diagnostic(dbip, "payload.binunif", "binunif", viewport))
	FAIL("database-backed binunif wire diagnostic coverage should pass");
    if (!exercise_generated_primitive_mesh_diagnostic(dbip, "payload.binunif", "binunif", viewport))
	FAIL("database-backed binunif shaded diagnostic coverage should pass");
    if (!exercise_generated_primitive_wire_diagnostic(dbip, "constraint.meta", "constrnt", viewport))
	FAIL("database-backed constraint wire diagnostic coverage should pass");
    if (!exercise_generated_primitive_mesh_diagnostic(dbip, "constraint.meta", "constrnt", viewport))
	FAIL("database-backed constraint shaded diagnostic coverage should pass");
    if (!exercise_generated_material_object(dbip, "material.meta",
					    SoBRLDatabaseSource::WIREFRAME, viewport))
	FAIL("database-backed material wire object coverage should pass");
    if (!exercise_generated_material_object(dbip, "material.meta",
					    SoBRLDatabaseSource::SHADED, viewport))
	FAIL("database-backed material shaded object coverage should pass");
    if (!exercise_generated_primitive_wire_diagnostic(dbip, "script.meta", "script", viewport))
	FAIL("database-backed script wire diagnostic coverage should pass");
    if (!exercise_generated_primitive_mesh_diagnostic(dbip, "script.meta", "script", viewport))
	FAIL("database-backed script shaded diagnostic coverage should pass");
    if (!exercise_generated_primitive(dbip, "pnts.s", 1, 0, viewport))
	FAIL("database-backed PNTS wire primitive coverage should pass");
    if (!exercise_generated_pnts_shaded_points(dbip, "pnts.s", viewport))
	FAIL("database-backed PNTS shaded point realization should pass");
    if (!exercise_generated_pnts_shaded_attributes(dbip, "pnts_attr.s", viewport))
	FAIL("database-backed PNTS shaded point attribute realization should pass");
    if (!exercise_generated_pnts_attribute_variant(dbip, "pnts_col.s",
	    SbVec3f(194.0f, 46.0f, 2.0f), 1,
	    SbColor(128.0f / 255.0f, 64.0f / 255.0f, 32.0f / 255.0f),
	    0, 0.0f, 0, SbVec3f(0.0f, 0.0f, 1.0f), viewport))
	FAIL("database-backed PNTS color attribute variant should pass");
    if (!exercise_generated_pnts_attribute_variant(dbip, "pnts_sca.s",
	    SbVec3f(197.0f, 46.0f, 2.0f), 0,
	    SbColor(1.0f, 1.0f, 1.0f),
	    1, 1.75f, 0, SbVec3f(0.0f, 0.0f, 1.0f), viewport))
	FAIL("database-backed PNTS scale attribute variant should pass");
    if (!exercise_generated_pnts_attribute_variant(dbip, "pnts_nrm.s",
	    SbVec3f(200.0f, 46.0f, 2.0f), 0,
	    SbColor(1.0f, 1.0f, 1.0f),
	    0, 0.0f, 1, SbVec3f(0.0f, 0.0f, -1.0f), viewport))
	FAIL("database-backed PNTS normal attribute variant should pass");
    if (!exercise_generated_pnts_attribute_variant(dbip, "pnts_col_sca.s",
	    SbVec3f(203.0f, 46.0f, 2.0f), 1,
	    SbColor(32.0f / 255.0f, 192.0f / 255.0f, 96.0f / 255.0f),
	    1, 2.25f, 0, SbVec3f(0.0f, 0.0f, 1.0f), viewport))
	FAIL("database-backed PNTS color-scale attribute variant should pass");
    if (!exercise_generated_pnts_attribute_variant(dbip, "pnts_col_nrm.s",
	    SbVec3f(206.0f, 46.0f, 2.0f), 1,
	    SbColor(32.0f / 255.0f, 96.0f / 255.0f, 224.0f / 255.0f),
	    0, 0.0f, 1, SbVec3f(1.0f, 0.0f, 0.0f), viewport))
	FAIL("database-backed PNTS color-normal attribute variant should pass");
    if (!exercise_generated_pnts_attribute_variant(dbip, "pnts_sca_nrm.s",
	    SbVec3f(209.0f, 46.0f, 2.0f), 0,
	    SbColor(1.0f, 1.0f, 1.0f),
	    1, 3.0f, 1, SbVec3f(0.0f, -1.0f, 0.0f), viewport))
	FAIL("database-backed PNTS scale-normal attribute variant should pass");
    if (!exercise_generated_pnts_attribute_variant(dbip, "pnts_global_scale.s",
	    SbVec3f(212.0f, 46.0f, 2.0f), 1,
	    SbColor(240.0f / 255.0f, 208.0f / 255.0f, 32.0f / 255.0f),
	    1, 1.5f, 1, SbVec3f(0.0f, 0.0f, 1.0f), viewport))
	FAIL("database-backed PNTS global scale fallback should pass");
    if (!exercise_generated_pnts_attribute_variant(dbip, "pnts_sca_precedence.s",
	    SbVec3f(215.0f, 46.0f, 2.0f), 0,
	    SbColor(1.0f, 1.0f, 1.0f),
	    1, 0.5f, 0, SbVec3f(0.0f, 0.0f, 1.0f), viewport))
	FAIL("database-backed PNTS per-point scale precedence should pass");
    if (!exercise_annotation_fill(dbip))
	bu_exit(EXIT_FAILURE, "FAIL: annotation fill must retain area and holes\n");

    if (!exercise_annotation_width(dbip))
	FAIL("annotation width must survive source compilation and export");
    if (!exercise_annotation_style(dbip))
	FAIL("annotation color and pattern must survive source compilation and export");
    if (!exercise_annotation_view_queries(dbip, viewport))
	FAIL("screen annotation snap and measurement must follow the active viewport");
    if (!exercise_screen_annotation_legacy_rejection(dbip))
	FAIL("legacy vlist publication must reject screen annotations");
    if (!exercise_generated_primitive(dbip, "annot.s", 1, 0, viewport))
	FAIL("database-backed annotation wire primitive coverage should pass");
    if (!exercise_generated_primitive_shaded_vlist(dbip, "annot.s", 1, viewport))
	FAIL("database-backed annotation shaded vlist coverage should pass");
    if (!exercise_generated_primitive(dbip, "datum.s", 1, 0, viewport))
	FAIL("database-backed datum wire primitive coverage should pass");
    if (!exercise_generated_primitive_mesh_diagnostic(dbip, "datum.s", "datum", viewport))
	FAIL("database-backed datum shaded diagnostic coverage should pass");
    if (!exercise_generated_primitive(dbip, "joint.s", 1, 0, viewport))
	FAIL("database-backed joint wire primitive coverage should pass");
    if (!exercise_generated_primitive_mesh_diagnostic(dbip, "joint.s", "joint", viewport))
	FAIL("database-backed joint shaded diagnostic coverage should pass");
    if (!exercise_generated_primitive(dbip, "half.s", 1, 0, viewport))
	FAIL("database-backed halfspace wire primitive coverage should pass");
    if (!exercise_generated_primitive_shaded_vlist(dbip, "half.s", 1, viewport))
	FAIL("database-backed halfspace shaded vlist coverage should pass");
    if (!exercise_generated_primitive(dbip, "submodel.s", 1, 0, viewport))
	FAIL("database-backed submodel wire primitive coverage should pass");
    if (!exercise_generated_primitive_mesh_diagnostic(dbip, "submodel.s", "submodel", viewport))
	FAIL("database-backed submodel shaded diagnostic coverage should pass");
    timing.checkpoint("generated primitive sweep");

    root = new SoSeparator;
    root->ref();

    source = new SoBRLDatabaseSource;
    source->setDatabase(dbip);
    source->path = "tet.bot";
    source->sourceRevision = 8;
    source->drawMode = SoBRLDatabaseSource::SHADED;
    if (source->lodBotThreshold.getValue() != 0)
	FAIL("database-backed BoT LoD threshold should default to the full-mesh path");
    const float prototypeViewScale = 100.0f;
    const int prototypeViewWidth = 100;
    const int prototypeViewHeight = 100;
    source->setRealizationViewPolicy(TRUE, FALSE, TRUE,
				     prototypeViewScale, 1.0f,
				     prototypeViewWidth, prototypeViewHeight,
				     8, 0.0f, 0.0f);
    root->addChild(source);

    SoBRLRealizeAction botBelowThresholdRealize;
    botBelowThresholdRealize.apply(root);
    if (botBelowThresholdRealize.getRealizedSourceCount() != 1)
	FAIL("database-backed BoT below LoD threshold should realize one source");
    BObolRealizedShapeSummary botBelowSummary;
    if (source->getRealizedMeshCount() != 0 ||
	!mesh_summary_with_path(source, "/tet.bot", botBelowSummary))
	FAIL("database-backed BoT below LoD threshold should produce one carrier-free mesh occurrence");
    BObolCompactInstanceHandle botBelowHandle;
    BObolCompactInstanceSummary botBelowInstance;
    if (!source->getCompactInstanceHandle(0, botBelowHandle) ||
	!source->getCompactInstanceSummary(botBelowHandle, botBelowInstance) ||
	botBelowInstance.lodBacked)
	FAIL("database-backed BoT below LoD threshold should keep full mesh geometry");
    BObolCompactOccurrence botBelowOccurrence;
    if (!source->getCompactOccurrence(0, botBelowOccurrence) ||
	!botBelowOccurrence.geometry || !botBelowOccurrence.geometry->shaded ||
	botBelowOccurrence.geometry->shaded->normals.size() !=
	botBelowOccurrence.geometry->shaded->positions.size())
	FAIL("database-backed BoT shaded geometry should publish indexed normals");

    root->unref();
    timing.checkpoint("BoT LoD source");

    root = new SoSeparator;
    root->ref();

    source = new SoBRLDatabaseSource;
    source->setDatabase(dbip);
    source->path = "tet.bot";
    source->sourceRevision = 8;
    source->drawMode = SoBRLDatabaseSource::SHADED;
    source->setRealizationViewPolicy(TRUE, FALSE, TRUE,
				     prototypeViewScale, 1.0f,
				     prototypeViewWidth, prototypeViewHeight,
				     4, 0.0f, 0.0f);
    if (bobol_mesh_lod_cache_update(dbip, "tet.bot") != BRLCAD_OK)
	FAIL("database-backed BoT LoD cache setup should pass");
    root->addChild(source);

    SoBRLRealizeAction botMeshRealize;
    botMeshRealize.apply(root);
    if (botMeshRealize.getRealizedSourceCount() != 1)
	FAIL("database-backed BoT mesh realization should realize one source");
    if (source->realizationStatus.getValue() != SoBRLDatabaseSource::REALIZED)
	FAIL("database-backed BoT mesh realization status should be REALIZED");
    BObolRealizedShapeSummary botProxySummary;
    if (source->getRealizedMeshCount() != 0 ||
	source->getRealizedShapeSummaryCount() != 1 ||
	!source->getRealizedShapeSummary(0, botProxySummary) ||
	botProxySummary.shapeKind != BObolRealizedShapeSummary::SHAPE_MESH ||
	!BU_STR_EQUAL(botProxySummary.path.getString(), "/tet.bot") ||
	botProxySummary.triangleCount != 0 ||
	botProxySummary.segmentCount != 12 ||
	!source->hasDisplayMeshLodRequests())
	FAIL("database-backed LoD BoT should publish one carrier-free structural proxy and mesh request");
    BObolCompactInstanceHandle botHandle;
    BObolCompactInstanceSummary botInstance;
    BObolCompactOccurrence botOccurrence;
    if (!source->getCompactInstanceHandle(0, botHandle) ||
	!source->getCompactInstanceSummary(botHandle, botInstance) ||
	!source->getCompactOccurrence(0, botOccurrence) ||
	!botInstance.lodBacked || !botInstance.sourceMeshRequestValid ||
	!botInstance.wireGeometry || botInstance.meshGeometry ||
	!BU_STR_EQUAL(botOccurrence.summary.geometryKind.getString(), "aabb") ||
	!botOccurrence.sourceMeshRequestValid ||
	botOccurrence.sourceMeshRequest.faceCount != 4 ||
	botOccurrence.sourceMeshRequest.pointCount != 4)
	FAIL("database-backed BoT at or above LoD threshold should retain its explicitly tiered AABB and exact source request");
    if (!source->hasRealizedWireGeometry() ||
	source->hasRealizedMeshGeometry())
	FAIL("database-backed LoD BoT proxy should expose only its currently drawable wire channel");
    if (!source->prepareCompiledAssembly())
	FAIL("database-backed LoD BoT proxy should compile its interim presentation");
    SoCADAssembly *botProxyAssembly = NULL;
    for (int childIndex = 0; childIndex < source->getNumChildren();
	 childIndex++) {
	SoNode *child = source->getChild(childIndex);
	if (child && child->isOfType(SoCADAssembly::getClassTypeId())) {
	    botProxyAssembly = static_cast<SoCADAssembly *>(child);
	    break;
	}
    }
    SoBRLCadAssembly *brlBotProxyAssembly =
	static_cast<SoBRLCadAssembly *>(botProxyAssembly);
    if (!brlBotProxyAssembly || brlBotProxyAssembly->presentationDrawMode() !=
	    Obol::CadDrawMode::Wireframe)
	FAIL("database-backed LoD BoT proxy should use a drawable wire presentation until mesh data arrives");
    const SbBox3f botRequestBounds = botOccurrence.sourceMeshRequest.bounds;
    if (botRequestBounds.isEmpty() ||
	!nearly_equal(botRequestBounds.getMin()[0], 0.0f) ||
	!nearly_equal(botRequestBounds.getMin()[1], 0.0f) ||
	!nearly_equal(botRequestBounds.getMin()[2], 0.0f) ||
	!nearly_equal(botRequestBounds.getMax()[0], 2.0f) ||
	!nearly_equal(botRequestBounds.getMax()[1], 2.0f) ||
	!nearly_equal(botRequestBounds.getMax()[2], 2.0f))
	FAIL("database-backed BoT source request should preserve exact source bounds");

    SoBRLExportAction botMeshExactExport;
    botMeshExactExport.apply(root);
    if (botMeshExactExport.getTriangleCount() != 0 ||
	botMeshExactExport.getSourceBackedFullDetailRequestCount() != 1 ||
	!BU_STR_EQUAL(botMeshExactExport.getSourceBackedFullDetailRequest(0).path.getString(),
		      "/tet.bot")) {
	fprintf(stderr, "BoT exact export counts: triangles=%d requests=%d skipped_lod=%u\n",
		botMeshExactExport.getTriangleCount(),
		botMeshExactExport.getSourceBackedFullDetailRequestCount(),
		botMeshExactExport.getSkippedLodDisplayMeshCount());
	FAIL("database-backed BoT exact export should request source-backed full detail");
    }

    SoBRLExportAction botMeshExport;
    botMeshExport.setGeometryPolicy(SoBRLExportAction::DISPLAY_LEVEL);
    botMeshExport.apply(root);
    if (botMeshExport.getTriangleCount() != 0 ||
	botMeshExport.getLineCount() != 12 ||
	!export_line_with_path(botMeshExport, "/tet.bot"))
	FAIL("database-backed BoT display export should expose the current structural proxy");
    bbox = botMeshExport.getBounds();
    if (bbox.isEmpty() ||
	!nearly_equal(bbox.getMin()[0], 0.0f) ||
	!nearly_equal(bbox.getMax()[0], 2.0f) ||
	!nearly_equal(bbox.getMin()[1], 0.0f) ||
	!nearly_equal(bbox.getMax()[1], 2.0f) ||
	!nearly_equal(bbox.getMin()[2], 0.0f) ||
	!nearly_equal(bbox.getMax()[2], 2.0f))
	FAIL("database-backed BoT export should report mesh field bounds");

    root->unref();

    root = new SoSeparator;
    root->ref();

    source = new SoBRLDatabaseSource;
    source->setDatabase(dbip);
    source->path = "assembly.c";
    source->sourceRevision = 9;
    root->addChild(source);

    SoBRLRealizeAction assemblyRealize;
    assemblyRealize.apply(root);
    if (assemblyRealize.getRealizedSourceCount() != 1)
	FAIL("assembly realization should realize one source");
    if (source->realizationStatus.getValue() != SoBRLDatabaseSource::REALIZED)
	FAIL("assembly source realization status should be REALIZED");
    if (!source->hasCompactInstanceIndex() ||
	source->getCompactInstanceCount() != 2 ||
	source->getRealizedShapeCount() != 0)
	FAIL("assembly realization should publish two carrier-free occurrences");


    root->unref();

    root = new SoSeparator;
    root->ref();

    source = new SoBRLDatabaseSource;
    source->setDatabase(dbip);
    source->path = "assembly.c";
    source->sourceRevision = 12;
    root->addChild(source);

    SoBRLRealizeAction compactAssemblyRealize;
    compactAssemblyRealize.apply(root);
    if (compactAssemblyRealize.getRealizedSourceCount() != 1 ||
	source->realizationStatus.getValue() != SoBRLDatabaseSource::REALIZED ||
	!source->hasCompactInstanceIndex() ||
	source->getCompactInstanceCount() != 2 ||
	source->getRealizedShapeCount() != 0)
	FAIL("database assembly realization should publish a compact occurrence registry directly");

    int compactLeftSegments = 0;
    int compactRightSegments = 0;
    for (int i = 0; i < source->getRealizedShapeSummaryCount(); i++) {
	BObolRealizedShapeSummary shapeSummary;
	if (!source->getRealizedShapeSummary(i, shapeSummary))
	    continue;
	if (shapeSummary.path == "/assembly.c/left.c/box.s")
	    compactLeftSegments = shapeSummary.segmentCount;
	if (shapeSummary.path == "/assembly.c/right.c/box.s")
	    compactRightSegments = shapeSummary.segmentCount;
    }
    const int compactTotalSegments = compactLeftSegments + compactRightSegments;
    if (compactLeftSegments <= 0 || compactRightSegments <= 0 ||
	source->setCompactInstanceDisplayStateForPath(
	    "/assembly.c/left.c/box.s", FALSE, 0, FALSE, 1, TRUE,
	    0, FALSE) != 1)
	FAIL("compact assembly summaries and path-addressed selection should be available");
    if (source->getCompactInstanceCountForPath("box.s", FALSE) != 2 ||
	source->getCompactInstanceCountForPath("/assembly.c/left.c", TRUE) != 1 ||
	source->getCompactInstanceCountForPath("/assembly.c/left.c", FALSE) != 0)
	FAIL("compact path index should preserve leaf and descendant query semantics");

    BObolCompactInstanceHandle compactHandle0;
    BObolCompactInstanceHandle compactHandle1;
    BObolCompactInstanceSummary compactSummary0;
    BObolCompactInstanceSummary compactSummary1;
    if (!source->getCompactInstanceHandle(0, compactHandle0) ||
	!source->getCompactInstanceHandle(1, compactHandle1) ||
	(compactHandle0.instanceWord0 == compactHandle1.instanceWord0 &&
	 compactHandle0.instanceWord1 == compactHandle1.instanceWord1) ||
	!source->getCompactInstanceSummary(compactHandle0, compactSummary0) ||
	!source->getCompactInstanceSummary(compactHandle1, compactSummary1) ||
	compactSummary0.path == compactSummary1.path)
	FAIL("compact assembly should expose distinct stable value handles");

    SbMatrix compactPlacement = SbMatrix::identity();
    compactPlacement.setTranslate(SbVec3f(100.0f, 0.0f, 0.0f));
    if (!source->setPlacementState(TRUE, compactPlacement,
	    FALSE, SbVec3f(0.0f, 0.0f, 0.0f), FALSE, 0.0f) ||
	!source->isCompactInstanceHandleValid(compactHandle0) ||
	!source->isCompactInstanceHandleValid(compactHandle1) ||
	source->prepareCompiledAssembly() != 1)
	FAIL("compact placement edits should preserve handles and rebuild the compiled assembly");
    SoGetBoundingBoxAction compactMovedBBoxAction(viewport);
    compactMovedBBoxAction.apply(root);
    bbox = compactMovedBBoxAction.getBoundingBox();
    if (bbox.isEmpty() ||
	!nearly_equal(bbox.getMin()[0], 108.0f) ||
	!nearly_equal(bbox.getMax()[0], 133.0f))
	FAIL("compact placement edits should update spatial queries");

    if (!source->setPlacementState(FALSE, SbMatrix::identity(),
	    FALSE, SbVec3f(0.0f, 0.0f, 0.0f), FALSE, 0.0f) ||
	!source->isCompactInstanceHandleValid(compactHandle0) ||
	!source->isCompactInstanceHandleValid(compactHandle1))
	FAIL("compact placement reset should preserve stable handles");
    if (source->prepareCompiledAssembly() != 1 ||
	!source->hasCompiledAssembly() ||
	source->getCompiledAssemblyPartCount() != 1 ||
	source->getCompiledAssemblyInstanceCount() != 2)
	FAIL("compact assembly should publish one CAD part with two instances");

    SoGetBoundingBoxAction compactAssemblyBBoxAction(viewport);
    compactAssemblyBBoxAction.apply(root);
    bbox = compactAssemblyBBoxAction.getBoundingBox();
    if (bbox.isEmpty() ||
	!nearly_equal(bbox.getMin()[0], 8.0f) ||
	!nearly_equal(bbox.getMax()[0], 33.0f) ||
	!nearly_equal(bbox.getMin()[1], -3.0f) ||
	!nearly_equal(bbox.getMax()[1], 4.0f) ||
	!nearly_equal(bbox.getMin()[2], -4.0f) ||
	!nearly_equal(bbox.getMax()[2], 5.0f))
	FAIL("compact assembly bounding box should preserve transformed instance bounds");

    SoRayPickAction compactAssemblyPick(viewport);
    compactAssemblyPick.setRay(SbVec3f(30.5f, -3.0f, 10.0f),
			       SbVec3f(0.0f, 0.0f, -1.0f));
    compactAssemblyPick.apply(root);
    pickedPoint = compactAssemblyPick.getPickedPoint();
    if (!pickedPoint)
	FAIL("compact CAD assembly should remain pickable");
    rawDetail = pickedPoint->getDetail();
    if (!rawDetail || !rawDetail->isOfType(SoBRLPickDetail::getClassTypeId()))
	FAIL("compact assembly pick should return a BRL-CAD Obol pick detail");
    pickDetail = static_cast<const SoBRLPickDetail *>(rawDetail);
    if (bu_strcmp(pickDetail->getPath().getString(),
	       "/assembly.c/right.c/box.s") != 0 ||
	pickDetail->getRegionId() != 102 ||
	pickDetail->getPrimitiveKind() != SoBRLPickDetail::LINE_SEGMENT)
	FAIL("compact assembly pick detail should preserve transformed instance identity");

    SoBRLSnapAction compactAssemblySnap;
    compactAssemblySnap.setQueryPoint(SbVec3f(13.0f, 0.0f, -4.0f));
    compactAssemblySnap.setTolerance(0.1f);
    compactAssemblySnap.apply(root);
    if (!compactAssemblySnap.hasCandidate() ||
	bu_strcmp(compactAssemblySnap.getPath().getString(),
	       "/assembly.c/left.c/box.s") != 0)
	FAIL("compact assembly snap should preserve source path identity");

    SoBRLMeasureAction compactSelectedMeasure;
    compactSelectedMeasure.setSelectionFilter(SoBRLMeasureAction::SELECTED_ONLY);
    compactSelectedMeasure.apply(root);
    if (!compactSelectedMeasure.hasSegments() ||
	compactSelectedMeasure.getShapeCount() != 1)
	FAIL("compact assembly selected-only measure should filter per instance");
    bbox = compactSelectedMeasure.getBounds();
    if (bbox.isEmpty() ||
	!nearly_equal(bbox.getMin()[0], 8.0f) ||
	!nearly_equal(bbox.getMax()[0], 13.0f))
	FAIL("compact assembly selected-only measure should bound only selected instances");
    SoBRLMeasureAction compactSelectedAngleMeasure;
    compactSelectedAngleMeasure.setSelectionFilter(
	SoBRLMeasureAction::SELECTED_ONLY);
    compactSelectedAngleMeasure.setQueryPoint(SbVec3f(13.0f, 4.0f, 5.0f));
    compactSelectedAngleMeasure.apply(root);
    if (!compactSelectedAngleMeasure.hasAngle() ||
	bu_strcmp(compactSelectedAngleMeasure.getAnglePath().getString(),
	       "/assembly.c/left.c/box.s") != 0 ||
	!nearly_equal(compactSelectedAngleMeasure.getAngleDegrees(), 90.0f) ||
	!nearly_equal(compactSelectedAngleMeasure.getAnglePoint()[0], 13.0f) ||
	!nearly_equal(compactSelectedAngleMeasure.getAnglePoint()[1], 4.0f) ||
	!nearly_equal(compactSelectedAngleMeasure.getAnglePoint()[2], 5.0f))
	FAIL("compact assembly selected-only measure should preserve connected wire angles");

    SoBRLExportAction compactAssemblyExport;
    compactAssemblyExport.apply(root);
    if (compactAssemblyExport.getLineCount() != compactTotalSegments ||
	export_path_count(compactAssemblyExport,
			  "/assembly.c/left.c/box.s") != compactLeftSegments ||
	export_path_count(compactAssemblyExport,
			  "/assembly.c/right.c/box.s") != compactRightSegments)
	FAIL("compact assembly export should preserve full hierarchy line records");
    const SoBRLExportAction::LineRecord *compactLeftLine =
	export_line_with_path(compactAssemblyExport,
			      "/assembly.c/left.c/box.s");
    const SoBRLExportAction::LineRecord *compactRightLine =
	export_line_with_path(compactAssemblyExport,
			      "/assembly.c/right.c/box.s");
    if (!compactLeftLine || !compactRightLine ||
	!compactLeftLine->selected || compactRightLine->selected)
	FAIL("compact assembly export should preserve selected/unselected instance grouping");

    if (source->setCompactInstanceSelectableForPath(
	    "/assembly.c/right.c/box.s", FALSE, FALSE) != 1 ||
	source->prepareCompiledAssembly() != 1)
	FAIL("compiled compact assembly should accept incremental pickability changes");
    SoRayPickAction compactSelectablePick(viewport);
    compactSelectablePick.setRay(SbVec3f(30.5f, -3.0f, 10.0f),
				 SbVec3f(0.0f, 0.0f, -1.0f));
    compactSelectablePick.apply(root);
    if (compactSelectablePick.getPickedPoint())
	FAIL("compiled compact assembly should apply incremental pickability changes");

    if (source->setCompactInstanceSelectableForPath(
	    "/assembly.c/right.c/box.s", FALSE, TRUE) != 1 ||
	source->prepareCompiledAssembly() != 1)
	FAIL("compiled compact assembly should restore incremental pickability");
    SoRayPickAction compactSelectableRestorePick(viewport);
    compactSelectableRestorePick.setRay(SbVec3f(30.5f, -3.0f, 10.0f),
				SbVec3f(0.0f, 0.0f, -1.0f));
    compactSelectableRestorePick.apply(root);
    if (!compactSelectableRestorePick.getPickedPoint())
	FAIL("compiled compact assembly should restore pickable occurrences");

    if (source->setCompactInstanceDisplayStateForPath(
	    "/assembly.c/right.c/box.s", FALSE, 1, FALSE, 0, FALSE,
	    0, FALSE) != 1 || source->prepareCompiledAssembly() != 1)
	FAIL("compiled compact assembly should accept incremental visibility changes");
    SoRayPickAction compactVisibilityPick(viewport);
    compactVisibilityPick.setRay(SbVec3f(30.5f, -3.0f, 10.0f),
				 SbVec3f(0.0f, 0.0f, -1.0f));
    compactVisibilityPick.apply(root);
    if (compactVisibilityPick.getPickedPoint())
	FAIL("compiled compact assembly should apply incremental visibility changes");

    if (source->setCompactInstanceDisplayStateForPath(
	    "/assembly.c/right.c/box.s", FALSE, 1, TRUE, 0, FALSE,
	    0, FALSE) != 1 || source->prepareCompiledAssembly() != 1)
	FAIL("compiled compact assembly should restore incremental visibility");
    SoRayPickAction compactMetadataPick(viewport);
    if (source->setCompactInstanceMetadataForPath(
	    "/assembly.c/right.c/box.s", FALSE, 303, 17, 29, 43, TRUE,
	    SbColor(0.25f, 0.50f, 0.75f), "plastic") != 1 ||
	source->prepareCompiledAssembly() != 1)
	FAIL("compiled compact assembly should accept incremental semantic metadata");
    compactMetadataPick.setRay(SbVec3f(30.5f, -3.0f, 10.0f),
				 SbVec3f(0.0f, 0.0f, -1.0f));
    compactMetadataPick.apply(root);
    pickedPoint = compactMetadataPick.getPickedPoint();
    rawDetail = pickedPoint ? pickedPoint->getDetail() : NULL;
    if (!rawDetail || !rawDetail->isOfType(SoBRLPickDetail::getClassTypeId()) ||
	static_cast<const SoBRLPickDetail *>(rawDetail)->getRegionId() != 303 ||
	static_cast<const SoBRLPickDetail *>(rawDetail)->getAirCode() != 17 ||
	static_cast<const SoBRLPickDetail *>(rawDetail)->getMaterialId() != 29 ||
	static_cast<const SoBRLPickDetail *>(rawDetail)->getLos() != 43)
	FAIL("compiled compact assembly should refresh incremental semantic pick detail");

    BObolCompactInstanceSummary wireRefreshBefore0;
    BObolCompactInstanceSummary wireRefreshBefore1;
    BObolCompactOccurrence wireRefreshOccurrenceBefore;
    BObolDatabaseSourceSummary wireRefreshSourceSummary;
    if (!source->getCompactInstanceSummary(compactHandle0, wireRefreshBefore0) ||
	!source->getCompactInstanceSummary(compactHandle1, wireRefreshBefore1) ||
	!source->getCompactOccurrence(0, wireRefreshOccurrenceBefore) ||
	!source->getSummary(wireRefreshSourceSummary) ||
	source->refreshCompactObjectGeometry("box.s", 30) != 2 ||
	source->getRealizedShapeCount() != 0)
	FAIL("compact wire primitive refresh should replace both occurrences without carriers");
    BObolCompactInstanceSummary wireRefreshAfter0;
    BObolCompactInstanceSummary wireRefreshAfter1;
    BObolCompactOccurrence wireRefreshOccurrenceAfter;
    if (!source->isCompactInstanceHandleValid(compactHandle0) ||
	!source->isCompactInstanceHandleValid(compactHandle1) ||
	!source->getCompactInstanceSummary(compactHandle0, wireRefreshAfter0) ||
	!source->getCompactInstanceSummary(compactHandle1, wireRefreshAfter1) ||
	!source->getCompactOccurrence(0, wireRefreshOccurrenceAfter))
	FAIL("compact wire primitive refresh should preserve stable occurrence handles");
    if (source->getCompactPartCount() != 1 ||
	source->prepareCompiledAssembly() != 1 ||
	source->getCompiledAssemblyPartCount() != 1 ||
	source->getCompiledAssemblyInstanceCount() != 2)
	FAIL("unchanged compact primitive refresh should retain one shared immutable part");
    SbBox3f refreshedCompactBounds;
    if (!source->getSourceBounds(refreshedCompactBounds) ||
	refreshedCompactBounds.isEmpty() ||
	!nearly_equal(refreshedCompactBounds.getMin()[0], 8.0f) ||
	!nearly_equal(refreshedCompactBounds.getMax()[0], 33.0f))
	FAIL("compact primitive refresh should maintain aggregate source bounds");
    /* View-dependent CSG is deliberately regenerated; allocator reuse may
     * still give the successor the same diagnostic address, so its revision
     * below is the authority.  Only immutable geometry promises pointer
     * identity across refresh. */
    if (!wireRefreshSourceSummary.hasViewDependentCsgGeometry &&
	(wireRefreshAfter0.geometryIdentity != wireRefreshBefore0.geometryIdentity ||
	 wireRefreshAfter1.geometryIdentity != wireRefreshBefore1.geometryIdentity))
	FAIL("compact wire primitive refresh should preserve immutable geometry identity");
    if (wireRefreshAfter0.geometryRevision <= wireRefreshBefore0.geometryRevision ||
	wireRefreshAfter1.geometryRevision <= wireRefreshBefore1.geometryRevision)
	FAIL("compact wire primitive refresh should advance only geometry revisions");
    if (wireRefreshAfter0.appearanceRevision != wireRefreshBefore0.appearanceRevision ||
	wireRefreshAfter1.appearanceRevision != wireRefreshBefore1.appearanceRevision ||
	wireRefreshAfter0.placementRevision != wireRefreshBefore0.placementRevision ||
	wireRefreshAfter1.placementRevision != wireRefreshBefore1.placementRevision ||
	wireRefreshAfter0.visibilityRevision != wireRefreshBefore0.visibilityRevision ||
	wireRefreshAfter1.visibilityRevision != wireRefreshBefore1.visibilityRevision ||
	wireRefreshAfter0.selectionRevision != wireRefreshBefore0.selectionRevision ||
	wireRefreshAfter1.selectionRevision != wireRefreshBefore1.selectionRevision)
	FAIL("compact wire primitive refresh should preserve nongeometry state");
    if (source->getCompactInstanceCountForPath("box.s", FALSE) != 2 ||
	source->getCompactInstanceCountForPath("/assembly.c/right.c", TRUE) != 1)
	FAIL("compact path index should rebuild after primitive geometry refresh");

    source->clearRealizedGeometry(FALSE);
    if (source->isCompactInstanceHandleValid(compactHandle0) ||
	source->isCompactInstanceHandleValid(compactHandle1))
	FAIL("compact instance handles should invalidate when their source geometry is cleared");

    root->unref();

    root = new SoSeparator;
    root->ref();

    source = new SoBRLDatabaseSource;
    source->setDatabase(dbip);
    source->path = "assembly.c";
    source->sourceRevision = 13;
    root->addChild(source);

    SoBRLRealizeAction compactIntentRealize;
    compactIntentRealize.apply(root);
    if (compactIntentRealize.getRealizedSourceCount() != 1 ||
	!source->hasCompactInstanceIndex() ||
	source->getCompactInstanceCount() != 2 ||
	source->getRealizedShapeCount() != 0)
	FAIL("compact draw-intent setup should realize one source");
    if (source->setCompactInstanceSelectableForPath(
	    "/assembly.c/left.c/box.s", FALSE, FALSE) != 1 ||
	source->setCompactInstanceDisplayStateForPath(
	    "/assembly.c/right.c/box.s", FALSE, 1, FALSE,
	    0, FALSE, 0, FALSE) != 1)
	FAIL("compact draw-intent source should accept whole-instance visibility/selectability");

    SoGetBoundingBoxAction compactIntentBBoxAction(viewport);
    compactIntentBBoxAction.apply(root);
    bbox = compactIntentBBoxAction.getBoundingBox();
    if (bbox.isEmpty() ||
	!nearly_equal(bbox.getMin()[0], 8.0f) ||
	!nearly_equal(bbox.getMax()[0], 13.0f))
	FAIL("compact hidden instance should not contribute bounding boxes");

    SoRayPickAction compactUnpickablePick(viewport);
    compactUnpickablePick.setRay(SbVec3f(10.5f, -3.0f, 10.0f),
				 SbVec3f(0.0f, 0.0f, -1.0f));
    compactUnpickablePick.apply(root);
    if (compactUnpickablePick.getPickedPoint())
	FAIL("compact unpickable visible instance should not be pickable");
    SoRayPickAction compactHiddenPick(viewport);
    compactHiddenPick.setRay(SbVec3f(30.5f, -3.0f, 10.0f),
			     SbVec3f(0.0f, 0.0f, -1.0f));
    compactHiddenPick.apply(root);
    if (compactHiddenPick.getPickedPoint())
	FAIL("compact hidden instance should not be pickable");

    SoBRLSnapAction compactUnpickableSnap;
    compactUnpickableSnap.setQueryPoint(SbVec3f(13.0f, 0.0f, -4.0f));
    compactUnpickableSnap.setTolerance(0.1f);
    compactUnpickableSnap.apply(root);
    if (compactUnpickableSnap.hasCandidate())
	FAIL("compact unpickable visible instance should not contribute snap candidates");

    SoBRLExportAction compactIntentExport;
    compactIntentExport.apply(root);
    if (export_path_count(compactIntentExport,
			  "/assembly.c/right.c/box.s") != 0 ||
	export_path_count(compactIntentExport,
			  "/assembly.c/left.c/box.s") <= 0)
	FAIL("compact visibility should filter export without suppressing unpickable visible instances");

    root->unref();

    root = new SoSeparator;
    root->ref();

    source = new SoBRLDatabaseSource;
    source->setDatabase(dbip);
    source->path = "assembly.c";
    source->sourceRevision = 15;
    root->addChild(source);

    BObolSceneController compactPolicyController(root);
    if (!compactPolicyController.realizePending() ||
	compactPolicyController.getLastVisitedSourceCount() != 1 ||
	compactPolicyController.getLastRealizedSourceCount() != 1 ||
	compactPolicyController.getLastFailedSourceCount() != 0 ||
	!source->hasCompactInstanceIndex() ||
	source->getCompactInstanceCount() != 2 ||
	source->getRealizedShapeCount() != 0)
	FAIL("scene controller compact CAD policy should compact eligible realized database sources");
    if (!source->hasExactSourceBounds())
	FAIL("completed compact database realization should certify exact source bounds");

    root->unref();

    BObolViewLodState compactViewLodState;
    SoBRLViewLodGroup *lodRoot = new SoBRLViewLodGroup;
    lodRoot->ref();
    lodRoot->setViewLodState(&compactViewLodState);

    source = new SoBRLDatabaseSource;
    source->setDatabase(dbip);
    source->path = "box.s";
    source->sourceRevision = 16;
    lodRoot->addChild(source);

    BObolSceneController compactProxyController(lodRoot);
    if (!compactProxyController.realizePending() ||
	!source->hasCompactInstanceIndex() ||
	source->getRealizedShapeCount() != 0)
	FAIL("compact view-LoD proxy setup should realize a compact source");

    BObolLodRequest proxyRequest;
    proxyRequest.objectPath = "box.s";
    proxyRequest.objectName = "box.s";
    proxyRequest.viewRevision = 1;
    proxyRequest.policyRevision = 1;
    proxyRequest.drawMode = BOBOL_LOD_DRAW_WIRE;
    proxyRequest.providerId = "unit-test-proxy";
    proxyRequest.providerVersion = "v1";
    proxyRequest.qualityTier = BOBOL_LOD_QUALITY_PROXY;
    SbBox3f proxyBounds(SbVec3f(-10.0f, -11.0f, -12.0f),
			SbVec3f(10.0f, 11.0f, 12.0f));
    BObolLodResult proxyResult =
	bobol_lod_aabb_result(proxyRequest, proxyBounds, NULL);

    SoBRLLodUpdateAction compactProxyUpdate;
    compactProxyUpdate.setViewLodState(&compactViewLodState);
    compactProxyUpdate.addResult(proxyResult);
    compactProxyUpdate.apply(lodRoot);
    if (compactProxyUpdate.getMatchedResultCount() != 1 ||
	compactProxyUpdate.getAppliedResultCount() != 1 ||
	compactViewLodState.cadPayloadCount() != 1 ||
	source->getRealizedShapeCount() != 0)
	FAIL("compact source should accept view-local CAD proxy LoD without materializing child nodes");

    SoGetBoundingBoxAction compactProxyBBox(viewport);
    compactProxyBBox.apply(lodRoot);
    bbox = compactProxyBBox.getBoundingBox();
    if (bbox.isEmpty() ||
	!nearly_equal(bbox.getMin()[0], -10.0f) ||
	!nearly_equal(bbox.getMax()[0], 10.0f) ||
	!nearly_equal(bbox.getMin()[1], -11.0f) ||
	!nearly_equal(bbox.getMax()[1], 11.0f) ||
	!nearly_equal(bbox.getMin()[2], -12.0f) ||
	!nearly_equal(bbox.getMax()[2], 12.0f))
	FAIL("compact view-local CAD proxy should drive view-specific bounds");

    SoRayPickAction compactProxyPick(viewport);
    compactProxyPick.setRay(SbVec3f(0.0f, -11.0f, 20.0f),
			    SbVec3f(0.0f, 0.0f, -1.0f));
    compactProxyPick.apply(lodRoot);
    pickedPoint = compactProxyPick.getPickedPoint();
    if (!pickedPoint)
	FAIL("compact view-local CAD proxy should be pickable");
    rawDetail = pickedPoint->getDetail();
    if (!rawDetail || !rawDetail->isOfType(SoBRLPickDetail::getClassTypeId()))
	FAIL("compact view-local CAD proxy pick should return a BRL-CAD detail");
    pickDetail = static_cast<const SoBRLPickDetail *>(rawDetail);
    if (bu_strcmp(pickDetail->getPath().getString(), "box.s") != 0 ||
	pickDetail->getPrimitiveKind() != SoBRLPickDetail::LINE_SEGMENT)
	FAIL("compact view-local CAD proxy pick should preserve source identity");

    lodRoot->setViewLodState(NULL);
    lodRoot->unref();

    compactViewLodState.clear();
    lodRoot = new SoBRLViewLodGroup;
    lodRoot->ref();
    lodRoot->setViewLodState(&compactViewLodState);

    source = new SoBRLDatabaseSource;
    source->setDatabase(dbip);
    source->path = "tet.bot";
    source->sourceRevision = 17;
    source->drawMode = SoBRLDatabaseSource::SHADED;
    source->realizationRoleFlags = SoBRLDatabaseSource::REALIZATION_ROLE_MESH;
    source->lodBotThreshold = 1;
    lodRoot->addChild(source);

    BObolSceneController compactMeshLodController(lodRoot);
    if (!compactMeshLodController.realizePending() ||
	!source->hasCompactInstanceIndex() ||
	source->getRealizedMeshCount() != 0)
	FAIL("compact view-LoD mesh setup should realize a compact shaded source");

    BObolCompactInstanceHandle compactMeshLodHandle;
    BObolCompactInstanceSummary compactMeshLodSummary;
    if (!source->getCompactInstanceHandle(0, compactMeshLodHandle) ||
	!source->getCompactInstanceSummary(compactMeshLodHandle,
	    compactMeshLodSummary) || !compactMeshLodSummary.lodBacked)
	FAIL("thresholded indexed-face compact source should retain LoD metadata");

    SoBRLExportAction compactMeshLodExactExport;
    compactMeshLodExactExport.setGeometryPolicy(
	SoBRLExportAction::FULL_DETAIL);
    compactMeshLodExactExport.apply(lodRoot);
    if (compactMeshLodExactExport.getSourceBackedFullDetailRequestCount() != 1 ||
	!BU_STR_EQUAL(compactMeshLodExactExport.getSourceBackedFullDetailRequest(0).
		path.getString(), "/tet.bot"))
	FAIL("thresholded indexed-face compact source should retain full-detail export request");

    BObolLodRequest meshRequest;
    meshRequest.objectPath = "tet.bot";
    meshRequest.objectName = "tet.bot";
    meshRequest.viewRevision = 2;
    meshRequest.policyRevision = 2;
    meshRequest.drawMode = BOBOL_LOD_DRAW_SHADED;
    meshRequest.providerId = "unit-test-mesh";
    meshRequest.providerVersion = "v1";
    meshRequest.qualityTier = BOBOL_LOD_QUALITY_FAST_DISPLAY;
    BObolLodResult meshResult;
    meshResult.request = meshRequest;
    meshResult.cacheKey = bobol_lod_cache_key(meshRequest);
    meshResult.resultKind = BOBOL_LOD_RESULT_MESH;
    meshResult.qualityTier = BOBOL_LOD_QUALITY_FAST_DISPLAY;
    meshResult.providerStatus = BOBOL_LOD_PROVIDER_READY;
    meshResult.geometry.activeCut = 3;
    meshResult.mesh.points.push_back(SbVec3f(-1.0f, -1.0f, 0.0f));
    meshResult.mesh.points.push_back(SbVec3f(1.0f, -1.0f, 0.0f));
    meshResult.mesh.points.push_back(SbVec3f(0.0f, 1.0f, 0.0f));
    meshResult.mesh.coordIndex.push_back(0);
    meshResult.mesh.coordIndex.push_back(1);
    meshResult.mesh.coordIndex.push_back(2);
    meshResult.bounds = SbBox3f(SbVec3f(-1.0f, -1.0f, 0.0f),
				SbVec3f(1.0f, 1.0f, 0.0f));
    meshResult.counts.faceCount = 1;
    meshResult.counts.pointCount = 3;

    SoBRLLodUpdateAction compactMeshUpdate;
    compactMeshUpdate.setViewLodState(&compactViewLodState);
    compactMeshUpdate.addResult(meshResult);
    compactMeshUpdate.apply(lodRoot);
    if (compactMeshUpdate.getMatchedResultCount() != 1 ||
	compactMeshUpdate.getAppliedResultCount() != 1 ||
	compactViewLodState.cadPayloadCount() != 1 ||
	source->getRealizedMeshCount() != 0)
	FAIL("compact source should accept view-local CAD mesh LoD without materializing child nodes");

    SoGetBoundingBoxAction compactMeshBBox(viewport);
    compactMeshBBox.apply(lodRoot);
    bbox = compactMeshBBox.getBoundingBox();
    if (bbox.isEmpty() ||
	!nearly_equal(bbox.getMin()[0], -1.0f) ||
	!nearly_equal(bbox.getMax()[0], 1.0f) ||
	!nearly_equal(bbox.getMin()[1], -1.0f) ||
	!nearly_equal(bbox.getMax()[1], 1.0f))
	FAIL("compact view-local CAD mesh should drive view-specific bounds");

    SoRayPickAction compactMeshPick(viewport);
    compactMeshPick.setRay(SbVec3f(0.0f, 0.0f, 5.0f),
			   SbVec3f(0.0f, 0.0f, -1.0f));
    compactMeshPick.apply(lodRoot);
    pickedPoint = compactMeshPick.getPickedPoint();
    if (!pickedPoint)
	FAIL("compact view-local CAD mesh should be pickable");
    rawDetail = pickedPoint->getDetail();
    if (!rawDetail || !rawDetail->isOfType(SoBRLPickDetail::getClassTypeId()))
	FAIL("compact view-local CAD mesh pick should return a BRL-CAD detail");
    pickDetail = static_cast<const SoBRLPickDetail *>(rawDetail);
    if (bu_strcmp(pickDetail->getPath().getString(), "tet.bot") != 0 ||
	pickDetail->getPrimitiveKind() != SoBRLPickDetail::FACE)
	FAIL("compact view-local CAD mesh pick should preserve source face identity");

    lodRoot->setViewLodState(NULL);
    lodRoot->unref();

    root = new SoSeparator;
    root->ref();

    source = new SoBRLDatabaseSource;
    source->setDatabase(dbip);
    source->path = "assembly.c";
    source->sourceRevision = 11;
    source->drawMode = SoBRLDatabaseSource::SHADED;
    source->lodBotThreshold = 1;
    root->addChild(source);

    SoBRLRealizeAction assemblyMeshRealize;
    assemblyMeshRealize.apply(root);
    if (assemblyMeshRealize.getRealizedSourceCount() != 1 ||
	source->realizationStatus.getValue() != SoBRLDatabaseSource::REALIZED)
	FAIL("shaded assembly realization should realize one source");
    BObolRealizedShapeSummary leftMeshSummary;
    BObolRealizedShapeSummary rightMeshSummary;
    if (source->getRealizedMeshCount() != 0 ||
	!mesh_summary_with_path(source, "/assembly.c/left.c/box.s",
	    leftMeshSummary) ||
	!mesh_summary_with_path(source, "/assembly.c/right.c/box.s",
	    rightMeshSummary) ||
	leftMeshSummary.triangleCount != 12 ||
	rightMeshSummary.triangleCount != 12 ||
	!leftMeshSummary.materialColorValid || leftMeshSummary.regionId != 101 ||
	!rightMeshSummary.materialColorValid || rightMeshSummary.regionId != 102)
	FAIL("shaded assembly should retain two carrier-free mesh occurrences with independent metadata");

    SoGetBoundingBoxAction assemblyMeshBBoxAction(viewport);
    assemblyMeshBBoxAction.apply(root);
    bbox = assemblyMeshBBoxAction.getBoundingBox();
    if (bbox.isEmpty() ||
	!nearly_equal(bbox.getMin()[0], 8.0f) ||
	!nearly_equal(bbox.getMax()[0], 33.0f) ||
	!nearly_equal(bbox.getMin()[1], -3.0f) ||
	!nearly_equal(bbox.getMax()[1], 4.0f) ||
	!nearly_equal(bbox.getMin()[2], -4.0f) ||
	!nearly_equal(bbox.getMax()[2], 5.0f))
	FAIL("shaded assembly bounding box should reflect per-instance member matrices");

    SoBRLExportAction assemblyMeshExport;
    assemblyMeshExport.setGeometryPolicy(SoBRLExportAction::DISPLAY_LEVEL);
    assemblyMeshExport.apply(root);
    if (assemblyMeshExport.getTriangleCount() != small_source_triangle_count(source) ||
	export_triangle_path_count(assemblyMeshExport,
		   "/assembly.c/left.c/box.s") <= 0 ||
	export_triangle_path_count(assemblyMeshExport,
		   "/assembly.c/right.c/box.s") <= 0)
	FAIL("shaded assembly export should preserve transformed mesh instance identity");

    SoBRLExportAction assemblyMeshExactExport;
    assemblyMeshExactExport.setGeometryPolicy(SoBRLExportAction::FULL_DETAIL);
    assemblyMeshExactExport.apply(root);
    if (assemblyMeshExactExport.getSourceBackedFullDetailRequestCount() != 0 ||
	assemblyMeshExactExport.getTriangleCount() !=
	    small_source_triangle_count(source))
	FAIL("a BoT threshold must not replace native analytic assembly meshes with source-backed PoP requests");

    BObolCompactInstanceHandle refreshHandle0;
    BObolCompactInstanceHandle refreshHandle1;
    BObolCompactInstanceSummary refreshBefore0;
    BObolCompactInstanceSummary refreshBefore1;
    if (!source->getCompactInstanceHandle(0, refreshHandle0) ||
	!source->getCompactInstanceHandle(1, refreshHandle1) ||
	!source->getCompactInstanceSummary(refreshHandle0, refreshBefore0) ||
	!source->getCompactInstanceSummary(refreshHandle1, refreshBefore1) ||
	source->refreshCompactObjectGeometry("box.s", 31) != 2 ||
	source->getRealizedShapeCount() != 0 ||
	source->getRealizedMeshCount() != 0)
	FAIL("compact shaded primitive refresh should replace both occurrences without carriers");
    BObolCompactInstanceSummary refreshAfter0;
    BObolCompactInstanceSummary refreshAfter1;
    if (!source->isCompactInstanceHandleValid(refreshHandle0) ||
	!source->isCompactInstanceHandleValid(refreshHandle1) ||
	!source->getCompactInstanceSummary(refreshHandle0, refreshAfter0) ||
	!source->getCompactInstanceSummary(refreshHandle1, refreshAfter1) ||
	refreshAfter0.geometryIdentity != refreshBefore0.geometryIdentity ||
	refreshAfter1.geometryIdentity != refreshBefore1.geometryIdentity ||
	refreshAfter0.geometryRevision <= refreshBefore0.geometryRevision ||
	refreshAfter1.geometryRevision <= refreshBefore1.geometryRevision ||
	refreshAfter0.appearanceRevision != refreshBefore0.appearanceRevision ||
	refreshAfter1.appearanceRevision != refreshBefore1.appearanceRevision ||
	refreshAfter0.placementRevision != refreshBefore0.placementRevision ||
	refreshAfter1.placementRevision != refreshBefore1.placementRevision)
	FAIL("compact shaded primitive refresh should preserve handles and nongeometry state");

    source->lodBotThreshold = 0;
    if (source->refreshCompactObjectGeometry("box.s", 32) != 2)
	FAIL("compact shaded refresh should accept an updated LoD policy");
    SoBRLExportAction refreshedMeshExactExport;
    refreshedMeshExactExport.setGeometryPolicy(SoBRLExportAction::FULL_DETAIL);
    refreshedMeshExactExport.apply(root);
    if (refreshedMeshExactExport.getSourceBackedFullDetailRequestCount() != 0 ||
	refreshedMeshExactExport.getTriangleCount() !=
	small_source_triangle_count(source))
	FAIL("compact shaded refresh should clear obsolete source-backed LoD export state");

    if (source->setCompactInstanceDisplayStateForPath(
	    "/assembly.c/right.c/box.s", FALSE, 1, FALSE,
	    0, FALSE, 0, FALSE) != 1)
	FAIL("shaded assembly should hide one compact mesh occurrence");
    SoGetBoundingBoxAction assemblyMeshVisibleBBoxAction(viewport);
    assemblyMeshVisibleBBoxAction.apply(root);
    bbox = assemblyMeshVisibleBBoxAction.getBoundingBox();
    if (bbox.isEmpty() ||
	!nearly_equal(bbox.getMin()[0], 8.0f) ||
	!nearly_equal(bbox.getMax()[0], 13.0f))
	FAIL("shaded assembly mesh visibility should remain per-instance");

    root->unref();

    root = new SoSeparator;
    root->ref();
    source = new SoBRLDatabaseSource;
    source->setDatabase(dbip);
    source->path = "pca_pair.c";
    source->sourceRevision = 14;
    source->drawMode = SoBRLDatabaseSource::SHADED;
    root->addChild(source);

    SoBRLRealizeAction pcaPairRealize;
    pcaPairRealize.apply(root);
    if (pcaPairRealize.getRealizedSourceCount() != 1 ||
	source->realizationStatus.getValue() != SoBRLDatabaseSource::REALIZED ||
	source->getCompactInstanceCount() != 2 || source->getCompactPartCount() != 1 ||
	source->prepareCompiledAssembly() != 1 ||
	source->getCompiledAssemblyPartCount() != 1 ||
	source->getCompiledAssemblyInstanceCount() != 2)
	FAIL("transformed duplicate BoTs should share one compact CAD part");
    SoGetBoundingBoxAction pcaPairBBoxAction(viewport);
    pcaPairBBoxAction.apply(root);
    bbox = pcaPairBBoxAction.getBoundingBox();
    if (bbox.isEmpty() || !nearly_equal(bbox.getMin()[0], 0.0f) ||
	!nearly_equal(bbox.getMax()[0], 50.0f) ||
	!nearly_equal(bbox.getMin()[1], -10.0f) ||
	!nearly_equal(bbox.getMax()[1], 2.0f) ||
	!nearly_equal(bbox.getMin()[2], 0.0f) ||
	!nearly_equal(bbox.getMax()[2], 4.0f))
	FAIL("transformed duplicate BoTs should retain their baked placement");
    if (source->refreshCompactObjectGeometry("pca_b.bot", 15) != 1 ||
	source->getCompactPartCount() != 2 ||
	source->prepareCompiledAssembly() != 1 ||
	source->getCompiledAssemblyPartCount() != 2)
	FAIL("refreshing a transformed duplicate should restore native geometry");
    SoGetBoundingBoxAction pcaPairRefreshBBoxAction(viewport);
    pcaPairRefreshBBoxAction.apply(root);
    bbox = pcaPairRefreshBBoxAction.getBoundingBox();
    if (bbox.isEmpty() || !nearly_equal(bbox.getMin()[0], 0.0f) ||
	!nearly_equal(bbox.getMax()[0], 50.0f) ||
	!nearly_equal(bbox.getMin()[1], -10.0f) ||
	!nearly_equal(bbox.getMax()[1], 2.0f) ||
	!nearly_equal(bbox.getMin()[2], 0.0f) ||
	!nearly_equal(bbox.getMax()[2], 4.0f))
	FAIL("refreshing a transformed duplicate should preserve placement");
    root->unref();

    root = new SoSeparator;
    root->ref();
    source = new SoBRLDatabaseSource;
    source->setDatabase(dbip);
    source->path = "pca_pair.c";
    source->sourceRevision = 16;
    source->drawMode = SoBRLDatabaseSource::SHADED;
    source->lodBotThreshold = 1;
    root->addChild(source);

    SoBRLRealizeAction pcaLodPairRealize;
    pcaLodPairRealize.apply(root);
    BObolCompactInstanceHandle pcaLodHandles[2];
    BObolCompactInstanceSummary pcaLodSummaries[2];
    if (pcaLodPairRealize.getRealizedSourceCount() != 1 ||
	source->realizationStatus.getValue() != SoBRLDatabaseSource::REALIZED ||
	source->getCompactInstanceCount() != 2 ||
	source->getCompactPartCount() != 1 ||
	!source->getCompactInstanceHandle(0, pcaLodHandles[0]) ||
	!source->getCompactInstanceHandle(1, pcaLodHandles[1]) ||
	!source->getCompactInstanceSummary(pcaLodHandles[0],
	    pcaLodSummaries[0]) ||
	!source->getCompactInstanceSummary(pcaLodHandles[1],
	    pcaLodSummaries[1]) ||
	!pcaLodSummaries[0].lodBacked || !pcaLodSummaries[1].lodBacked ||
	pcaLodSummaries[0].meshAssetName.getLength() == 0 ||
	pcaLodSummaries[0].meshAssetName != pcaLodSummaries[1].meshAssetName ||
	pcaLodSummaries[0].meshAssetBounds.isEmpty() ||
	pcaLodSummaries[0].meshAssetBounds != pcaLodSummaries[1].meshAssetBounds)
	FAIL("transformed LoD BoTs should share one canonical progressive asset");
    SbBox3f pcaLodSourceBounds;
    if (!source->getSourceBounds(pcaLodSourceBounds) ||
	pcaLodSourceBounds.isEmpty() ||
	!nearly_equal(pcaLodSourceBounds.getMin()[0], 0.0f) ||
	!nearly_equal(pcaLodSourceBounds.getMax()[0], 50.0f) ||
	!nearly_equal(pcaLodSourceBounds.getMin()[1], -10.0f) ||
	!nearly_equal(pcaLodSourceBounds.getMax()[1], 2.0f) ||
	!nearly_equal(pcaLodSourceBounds.getMin()[2], 0.0f) ||
	!nearly_equal(pcaLodSourceBounds.getMax()[2], 4.0f))
	FAIL("transformed LoD BoTs should publish their composed source bounds");
    SoGetBoundingBoxAction pcaLodPairBBoxAction(viewport);
    pcaLodPairBBoxAction.apply(root);
    bbox = pcaLodPairBBoxAction.getBoundingBox();
    if (bbox.isEmpty() || !nearly_equal(bbox.getMin()[0], 0.0f) ||
	!nearly_equal(bbox.getMax()[0], 50.0f) ||
	!nearly_equal(bbox.getMin()[1], -10.0f) ||
	!nearly_equal(bbox.getMax()[1], 2.0f) ||
	!nearly_equal(bbox.getMin()[2], 0.0f) ||
	!nearly_equal(bbox.getMax()[2], 4.0f))
	FAIL("transformed LoD BoTs should render at their baked placements");

    SoBRLExportAction pcaLodExactExport;
    pcaLodExactExport.setGeometryPolicy(SoBRLExportAction::FULL_DETAIL);
    pcaLodExactExport.apply(root);
    BObolLodRequest pcaLodExactRequests[2];
    if (pcaLodExactExport.getSourceBackedFullDetailRequestCount() != 2 ||
	!pcaLodExactExport.makeSourceBackedFullDetailLodRequest(
	    0, pcaLodExactRequests[0]) ||
	!pcaLodExactExport.makeSourceBackedFullDetailLodRequest(
	    1, pcaLodExactRequests[1]) ||
	pcaLodExactRequests[0].objectName != pcaLodExactRequests[1].objectName ||
	pcaLodExactRequests[0].objectPath != pcaLodExactRequests[1].objectPath)
	FAIL("transformed LoD exact requests should fetch their shared canonical asset");
    root->unref();

    /* The aggregate registry is the normal presentation for repeated
     * occurrences.  Exercise independent views and a source-local update at
     * a scale that exposes occurrence-path and source-indexing mistakes. */
    root = new SoSeparator;
    root->ref();
    const int largeOccurrenceCount = 32 * 32;
    SoBRLDatabaseSource *largeViews[3] = {NULL, NULL, NULL};
    for (int viewIndex = 0; viewIndex < 3; viewIndex++) {
	largeViews[viewIndex] = new SoBRLDatabaseSource;
	largeViews[viewIndex]->setDatabase(dbip);
	largeViews[viewIndex]->path = "large_assembly.c";
	largeViews[viewIndex]->sourceRevision = 100 + viewIndex;
	root->addChild(largeViews[viewIndex]);
    }
    SoBRLRealizeAction largeAssemblyRealize;
    largeAssemblyRealize.apply(root);
    if (largeAssemblyRealize.getRealizedSourceCount() != 3)
	FAIL("large compact assembly should realize independently in three views");
    for (int viewIndex = 0; viewIndex < 3; viewIndex++) {
	SoBRLDatabaseSource *viewSource = largeViews[viewIndex];
	if (viewSource->realizationStatus.getValue() !=
		SoBRLDatabaseSource::REALIZED ||
	    !viewSource->isCompactOccurrenceRegistry() ||
	    viewSource->getCompactInstanceCount() != largeOccurrenceCount ||
	    viewSource->getCompactPartCount() != 2 ||
	    viewSource->getRealizedShapeCount() != 0 ||
	    viewSource->prepareCompiledAssembly() != 1 ||
	    viewSource->getCompiledAssemblyPartCount() != 2 ||
	    viewSource->getCompiledAssemblyInstanceCount() !=
		largeOccurrenceCount)
	    FAIL("large compact assembly should retain shared geometry parts per view");
	SbBox3f viewBounds;
	if (!viewSource->getSourceBounds(viewBounds) || viewBounds.isEmpty() ||
	    !nearly_equal(viewBounds.getMin()[0], -2.0f) ||
	    !nearly_equal(viewBounds.getMax()[0], 313.0f) ||
	    !nearly_equal(viewBounds.getMin()[1], -3.0f) ||
	    !nearly_equal(viewBounds.getMax()[1], 314.0f))
	    FAIL("large compact assembly should retain aggregate transformed bounds");
    }

    BObolCompactInstanceHandle largeEditHandle;
    BObolCompactInstanceHandle largeOtherHandle;
    BObolCompactInstanceHandle largeMarkerHandle;
    BObolCompactInstanceSummary largeEditBefore;
    BObolCompactInstanceSummary largeOtherBefore;
    BObolCompactInstanceSummary largeMarkerBefore;
    for (int occurrence = 0; occurrence < largeOccurrenceCount; occurrence++) {
	BObolCompactInstanceHandle candidateHandle;
	BObolCompactInstanceSummary candidate;
	if (!largeViews[0]->getCompactInstanceHandle(occurrence,
		candidateHandle) || !largeViews[0]->getCompactInstanceSummary(
		candidateHandle, candidate))
	    FAIL("large compact assembly should expose every occurrence handle");
	const char *sourceName = candidate.sourceName.getString();
	const char *path = candidate.path.getString();
	if (BU_STR_EQUAL(sourceName, "ball.s")) {
	    largeMarkerHandle = candidateHandle;
	    largeMarkerBefore = candidate;
	} else if (BU_STR_EQUAL(sourceName, "box.s") && path &&
	    strchr(path, '@') && !largeEditHandle.isValid()) {
	    largeEditHandle = candidateHandle;
	    largeEditBefore = candidate;
	} else if (BU_STR_EQUAL(sourceName, "box.s") &&
	    !largeOtherHandle.isValid()) {
	    largeOtherHandle = candidateHandle;
	    largeOtherBefore = candidate;
	}
    }
    if (!largeEditHandle.isValid() || !largeOtherHandle.isValid() ||
	!largeMarkerHandle.isValid() || largeEditBefore.path.getLength() == 0)
	FAIL("large compact assembly should provide distinct occurrence paths");
    const int largeEditVisibilityChanged =
	largeViews[0]->setCompactInstanceDisplayStateForPath(
	    largeEditBefore.path.getString(), FALSE, 1, FALSE, 0, FALSE,
	    0, FALSE);
    const int largeEditSelectionChanged =
	largeViews[0]->setCompactInstanceDisplayStateForPath(
	    largeEditBefore.path.getString(), FALSE, 0, FALSE, 1, TRUE,
	    0, FALSE);
    if (largeEditVisibilityChanged != 1 || largeEditSelectionChanged != 1)
	FAIL("large compact assembly exact-path edit should affect one occurrence per field");
    if (largeViews[1]->getCompactInstanceCountForPath(
	largeEditBefore.path.getString(), FALSE) != 1)
	FAIL("large compact occurrence paths should remain consistent between views");

    BObolCompactInstanceSummary largeEditState;
    BObolCompactInstanceSummary largeOtherState;
    if (!largeViews[0]->getCompactInstanceSummary(largeEditHandle,
	    largeEditState) ||
	!largeViews[0]->getCompactInstanceSummary(largeOtherHandle,
	    largeOtherState) ||
	largeEditState.visible || !largeEditState.selected ||
	largeOtherState.visible != largeOtherBefore.visible ||
	largeOtherState.selected != largeOtherBefore.selected)
	FAIL("large compact display edits should preserve unrelated occurrence state");
    if (largeViews[0]->refreshCompactObjectGeometry("ball.s", 200) != 1 ||
	!largeViews[0]->isCompactInstanceHandleValid(largeEditHandle) ||
	!largeViews[0]->isCompactInstanceHandleValid(largeOtherHandle) ||
	!largeViews[0]->isCompactInstanceHandleValid(largeMarkerHandle) ||
	largeViews[0]->getCompactPartCount() != 2 ||
	largeViews[0]->getCompactInstanceCount() != largeOccurrenceCount ||
	largeViews[1]->getCompactInstanceCount() != largeOccurrenceCount ||
	largeViews[2]->getCompactInstanceCount() != largeOccurrenceCount ||
	largeViews[1]->sourceRevision.getValue() != 101 ||
	largeViews[2]->sourceRevision.getValue() != 102)
	FAIL("large compact primitive refresh should remain source-local and retain handles");

    BObolCompactInstanceSummary largeEditAfter;
    BObolCompactInstanceSummary largeOtherAfter;
    BObolCompactInstanceSummary largeMarkerAfter;
    if (!largeViews[0]->getCompactInstanceSummary(largeEditHandle,
	largeEditAfter) ||
	!largeViews[0]->getCompactInstanceSummary(largeOtherHandle,
	largeOtherAfter) || !largeViews[0]->getCompactInstanceSummary(
	largeMarkerHandle, largeMarkerAfter) ||
	largeEditAfter.geometryRevision != largeEditState.geometryRevision ||
	largeOtherAfter.geometryRevision != largeOtherState.geometryRevision ||
	largeMarkerAfter.geometryRevision <= largeMarkerBefore.geometryRevision ||
	largeEditAfter.visible != largeEditState.visible ||
	largeEditAfter.selected != largeEditState.selected ||
	largeOtherAfter.visible != largeOtherState.visible ||
	largeOtherAfter.selected != largeOtherState.selected)
	FAIL("large compact primitive refresh should change only geometry state");
    root->unref();

    db_close(dbip);
    bu_file_delete(dbpath);
    bu_dirclear(lodCacheDir);
    timing.checkpoint("assembly and draw intent");

    if (!exercise_required_hierarchy_model("pinewood.g", "pinewood",
					   2, 41, 21, 501, viewport))
	FAIL("required pinewood hierarchy coverage should pass");
    timing.checkpoint("pinewood hierarchy");

    /* pinewood.g covers shaded hierarchy; havoc.g stays wire-only to avoid
     * duplicating its expensive shaded realization in the prototype gate. */
    if (!exercise_required_hierarchy_model("havoc.g", "havoc",
					   10, 100, 0, 0, viewport))
	FAIL("required havoc hierarchy coverage should pass");
    timing.checkpoint("havoc hierarchy");

    return 0;
}
