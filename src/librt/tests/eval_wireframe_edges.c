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


/* The overlap is [1,2] on each axis.  Six edges come from clipping
 * existing edges and six require intersecting faces of different solids. */
static int
make_overlap(struct db_i *dbip)
{
    point_t a_min = {0, 0, 0}, a_max = {2, 2, 2};
    point_t b_min = {1, 1, 1}, b_max = {3, 3, 3};
    struct rt_wdb *writer = wdb_dbopen(dbip, RT_WDB_TYPE_DB_INMEM);
    struct wmember members;
    if (!writer || mk_rpp(writer, "a.s", a_min, a_max) ||
	mk_rpp(writer, "b.s", b_min, b_max))
	return BRLCAD_ERROR;

    BU_LIST_INIT(&members.l);
    if (!mk_addmember("a.s", &members.l, NULL, WMOP_UNION) ||
	!mk_addmember("b.s", &members.l, NULL, WMOP_INTERSECT)) {
	mk_freemembers(&members.l);
	return BRLCAD_ERROR;
    }
    return mk_lcomb(writer, "overlap.r", &members, 1, NULL, NULL, NULL, 0);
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
check_edges(struct bu_list *head, fastf_t tolerance)
{
    /* Each edge is uniquely identified by its lower corner and axis,
     * independent of emission order, block boundaries and direction. */
    enum { corners = 1 << ELEMENTS_PER_POINT };
    int seen[corners] = {0};
    int start = -1;
    struct bg_vlist *block;
    for (BU_LIST_FOR(block, bg_vlist, head)) {
	for (size_t i = 0; i < block->nused; ++i) {
	    int end = corner_index(block->pt[i], tolerance);
	    if (end < 0)
		return BRLCAD_ERROR;
	    if (block->cmd[i] == RT_VLIST_LINE_MOVE) {
		start = end;
		continue;
	    }
	    if (start < 0 || block->cmd[i] != RT_VLIST_LINE_DRAW)
		return BRLCAD_ERROR;
	    int axis = start ^ end;
	    int lower = start & end;
	    if (!axis || (axis & (axis - 1)) || (seen[lower] & axis))
		return BRLCAD_ERROR;
	    seen[lower] |= axis;
	    start = end;
	}
    }

    for (int corner = 0; corner < corners; ++corner) {
	if (seen[corner] != ((corners - 1) ^ corner))
	    return BRLCAD_ERROR;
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
    for (size_t i = 0; !ret && i < sizeof(methods)/sizeof(methods[0]); ++i) {
	struct rt_eval_wireframe_opts opts = RT_EVAL_WIREFRAME_OPTS_INIT;
	opts.flags = methods[i];
	ret = rt_eval_wireframe(&head, &pool, dbip, "overlap.r", &tol, &ttol, &opts);
	if (!ret)
	    ret = check_edges(&head, tol.dist);
	if (ret)
	    bu_log("Wrong evaluated intersection edges for method %u\n", (unsigned)opts.flags);
	RT_FREE_VLIST(&pool, &head);
    }
    bg_vlist_cleanup(&pool);
    db_close(dbip);
    return ret;
}
