/*                E V A L _ W I R E F R A M E _ E D G E S . C
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 */

#include "common.h"

#include "bu/app.h"
#include "bu/log.h"
#include "raytrace.h"
#include "rt/eval_wireframe.h"
#include "wdb.h"


static const fastf_t instance_offset = 4.0;

static int
intersect(struct rt_wdb *writer, const char *name, const char *left, const char *right)
{
    struct wmember members;
    BU_LIST_INIT(&members.l);
    if (!mk_addmember(left, &members.l, NULL, WMOP_UNION) ||
	!mk_addmember(right, &members.l, NULL, WMOP_INTERSECT)) {
	mk_freemembers(&members.l);
	return BRLCAD_ERROR;
    }
    return mk_lcomb(writer, name, &members, 1, NULL, NULL, NULL, 0);
}


/* The overlap is [1,2] on each axis.  Six edges come from clipping
 * existing edges and six require intersecting faces of different solids. */
static int
make_overlap(struct db_i *dbip)
{
    point_t a_min = {0, 0, 0}, a_max = {2, 2, 2};
    point_t b_min = {1, 1, 1}, b_max = {3, 3, 3};
    struct rt_wdb *writer = wdb_dbopen(dbip, RT_WDB_TYPE_DB_INMEM);
    struct wmember members;
    const point_t center = {2, 1, 1};
    if (!writer || mk_rpp(writer, "a.s", a_min, a_max) ||
	mk_rpp(writer, "b.s", b_min, b_max) ||
	mk_sph(writer, "left.s", b_min, 1) ||
	mk_sph(writer, "right.s", center, 1) ||
	intersect(writer, "overlap.r", "a.s", "b.s") ||
	intersect(writer, "lens.r", "left.s", "right.s") ||
	intersect(writer, "cap.r", "a.s", "right.s"))
	return BRLCAD_ERROR;

    mat_t translation = MAT_INIT_IDN;
    MAT_DELTAS(translation, instance_offset, 0, 0);
    BU_LIST_INIT(&members.l);
    if (!mk_addmember("overlap.r", &members.l, NULL, WMOP_UNION) ||
	!mk_addmember("overlap.r", &members.l, translation, WMOP_UNION)) {
	mk_freemembers(&members.l);
	return BRLCAD_ERROR;
    }
    return mk_lcomb(writer, "pair.c", &members, 0, NULL, NULL, NULL, 0);
}


static int
corner_index(const point_t p, fastf_t tolerance)
{
    int corner = 0;
    for (int axis = 0; axis < ELEMENTS_PER_POINT; ++axis) {
	if (NEAR_EQUAL(p[axis], 2.0, tolerance))
	    corner |= 1 << axis;
	else if (!NEAR_EQUAL(p[axis], 1.0, tolerance))
	    return -1;
    }
    return corner;
}


static int
check_edges(struct bu_list *head, fastf_t tolerance, int instances)
{
    /* Each edge is uniquely identified by its lower corner and axis,
     * independent of emission order, block boundaries and direction. */
    enum { corners = 1 << ELEMENTS_PER_POINT };
    int seen[2][corners] = {{0}};
    int start_instance = -1;
    int start = -1;
    struct bg_vlist *block;
    for (BU_LIST_FOR(block, bg_vlist, head)) {
	for (size_t i = 0; i < block->nused; ++i) {
	    point_t local;
	    VMOVE(local, block->pt[i]);
	    int instance = local[X] >= instance_offset;
	    if (instance >= instances)
		return BRLCAD_ERROR;
	    local[X] -= instance * instance_offset;
	    int end = corner_index(local, tolerance);
	    if (end < 0)
		return BRLCAD_ERROR;
	    if (block->cmd[i] == BG_VLIST_LINE_MOVE) {
		start = end;
		start_instance = instance;
		continue;
	    }
	    if (start < 0 || instance != start_instance || block->cmd[i] != BG_VLIST_LINE_DRAW)
		return BRLCAD_ERROR;
	    int axis = start ^ end;
	    int lower = start & end;
	    if (!axis || (axis & (axis - 1)) || (seen[instance][lower] & axis))
		return BRLCAD_ERROR;
	    seen[instance][lower] |= axis;
	    start = end;
	}
    }

    for (int instance = 0; instance < instances; ++instance) {
	for (int corner = 0; corner < corners; ++corner) {
	    if (seen[instance][corner] != ((corners - 1) ^ corner))
		return BRLCAD_ERROR;
	}
    }
    return BRLCAD_OK;
}


int
main(int UNUSED(argc), const char **argv)
{
    const uint32_t methods[] = {RT_EVAL_WIREFRAME_F_DEFAULT,
	RT_EVAL_WIREFRAME_F_BIGE, RT_EVAL_WIREFRAME_F_BOOLWEAVE};
    struct bn_tol tol = BN_TOL_INIT_TOL;
    struct bg_tess_tol ttol = BG_TESS_TOL_INIT_TOL;
    struct bu_list head, pool;

    bu_setprogname(argv[0]);
    struct db_i *dbip = db_create_inmem();
    if (!dbip)
	return BRLCAD_ERROR;
    int ret = make_overlap(dbip);
    BU_LIST_INIT(&head);
    BU_LIST_INIT(&pool);
    const char *paths[] = {"overlap.r", "/pair.c"};
    const point_t marker = VINIT_ZERO;
    BG_ADD_VLIST(&pool, &head, marker, BG_VLIST_LINE_MOVE);
    BG_FREE_VLIST(&pool, &head);

    for (size_t i = 0; !ret && i < sizeof(methods)/sizeof(methods[0]); ++i) {
	struct rt_eval_wireframe_opts opts = RT_EVAL_WIREFRAME_OPTS_INIT;
	opts.flags = methods[i];
	for (size_t j = 0; !ret && j < sizeof(paths)/sizeof(paths[0]); ++j) {
	    struct bg_vlist *chunk = BU_LIST_FIRST(bg_vlist, &pool);
	    ret = rt_eval_wireframe(&head, &pool, dbip, paths[j], &tol, &ttol, &opts);
	    if (ret || check_edges(&head, tol.dist, (int)j + 1) ||
		BU_LIST_FIRST(bg_vlist, &head) != chunk || !BU_LIST_IS_EMPTY(&rt_vlfree)) {
		bu_log("Invalid edges or pool for %s method %u\n", paths[j], (unsigned)opts.flags);
		ret = BRLCAD_ERROR;
	    }
	    BG_FREE_VLIST(&pool, &head);
	}
    }

    /* One or both tessellations have enough faces for spatial indexing.
     * Both intersections span [1,2] in X within tessellation tolerance. */
    const char *curved[] = {"lens.r", "cap.r"};
    for (size_t i = 0; !ret && i < sizeof(curved)/sizeof(curved[0]); ++i) {
	point_t minimum, maximum;
	VSETALL(minimum, INFINITY);
	VSETALL(maximum, -INFINITY);
	const fastf_t diameter = 2.0;
	if (rt_eval_wireframe(&head, &pool, dbip, curved[i], &tol, &ttol, NULL) ||
	    !bg_ck_vlist(&head) || bg_vlist_bbox(&head, &minimum, &maximum, NULL, NULL) ||
	    !NEAR_EQUAL(minimum[X], 1.0, ttol.rel * diameter) ||
	    !NEAR_EQUAL(maximum[X], 2.0, ttol.rel * diameter) ||
	    !BU_LIST_IS_EMPTY(&rt_vlfree)) {
	    bu_log("Unexpected evaluated bounds for %s (%g to %g)\n",
		    curved[i], minimum[X], maximum[X]);
	    ret = BRLCAD_ERROR;
	}
	BG_FREE_VLIST(&pool, &head);
    }

    /* Failed calls must leave previously appended commands untouched. */
    struct rt_eval_wireframe_opts invalid = {RT_EVAL_WIREFRAME_F_METHOD_MASK};
    BG_ADD_VLIST(&pool, &head, marker, BG_VLIST_LINE_MOVE);
    if (rt_eval_wireframe(&head, &pool, dbip, paths[0], &tol, &ttol, &invalid) != BRLCAD_ERROR ||
	rt_eval_wireframe(&head, &head, dbip, paths[0], &tol, &ttol, NULL) != BRLCAD_ERROR ||
	rt_eval_wireframe(&head, &pool, dbip, "/", &tol, &ttol, NULL) != BRLCAD_ERROR ||
	rt_eval_wireframe(&head, &pool, dbip, "missing.r", &tol, &ttol, NULL) != BRLCAD_ERROR ||
	bg_ck_vlist(&head) != 1 || !BU_LIST_IS_EMPTY(&rt_vlfree))
	ret = BRLCAD_ERROR;
    enum { cube_edges = 12, commands_per_edge = 2 };
    if (rt_eval_wireframe(&head, &pool, dbip, paths[0], &tol, &ttol, NULL) ||
	bg_ck_vlist(&head) != 1 + commands_per_edge * cube_edges || !BU_LIST_IS_EMPTY(&rt_vlfree))
	ret = BRLCAD_ERROR;
    BG_FREE_VLIST(&pool, &head);
    bg_vlist_cleanup(&pool);
    db_close(dbip);
    return ret;
}
