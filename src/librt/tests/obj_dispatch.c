/*                    O B J _ D I S P A T C H . C
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 */
/* Verify generic geometry dispatch honors the internal's runtime type. */

#include "common.h"

#include "bu/app.h"
#include "bvs/lod.h"
#include "raytrace.h"
#include "rt/geom.h"

/* Seed the private pool with a known chunk. A nested primitive using
 * rt_vlfree would leave that chunk untouched. */
static int
check_plot_pool(struct rt_db_internal *intern)
{
    struct bu_list vhead, pool;
    struct bg_tess_tol ttol = BG_TESS_TOL_INIT_TOL;
    struct bn_tol tol = BN_TOL_INIT_TOL;
    struct bvs_view_info info = BVS_VIEW_INFO_INIT;
    point_t origin = VINIT_ZERO;
    BU_LIST_INIT(&pool);
    BU_LIST_INIT(&vhead);
    BG_ADD_VLIST(&pool, &vhead, origin, BG_VLIST_LINE_MOVE);
    struct bg_vlist *chunk = BU_LIST_FIRST(bg_vlist, &vhead);
    BG_FREE_VLIST(&pool, &vhead);

    int failed = rt_obj_adaptive_plot_vlist(&vhead, &pool, intern, &tol, NULL, 1.0) != -1 ||
	rt_obj_adaptive_plot_vlist(&vhead, &pool, intern, &tol, &info, 0.0) != -1 ||
	(!intern->idb_meth->ft_adaptive_plot &&
	 rt_obj_adaptive_plot_vlist(&vhead, &pool, intern, &tol, &info, 1.0) != -4) ||
	!BU_LIST_IS_EMPTY(&vhead) ||
	rt_obj_plot_vlist(&vhead, &pool, intern, &ttol, &tol, NULL) ||
	BU_LIST_IS_EMPTY(&vhead) || BU_LIST_FIRST(bg_vlist, &vhead) != chunk ||
	!BU_LIST_IS_EMPTY(&rt_vlfree);

    bg_vlist_cleanup(&vhead);
    bg_vlist_cleanup(&pool);
    return failed;
}


static int
check_nested_plot(void)
{
    struct pnt head = {0}, point = {0};
    struct rt_pnts_internal points = {0};
    struct rt_db_internal intern = RT_DB_INTERNAL_INIT_ZERO;
    BU_LIST_INIT(&head.l);
    BU_LIST_APPEND(&head.l, &point.l);
    points.magic = RT_PNTS_INTERNAL_MAGIC;
    points.type = RT_PNT_TYPE_PNT;
    points.point = &head;
    points.count = 1;
    points.scale = 1.0; /* Plot an ellipsoid for the point. */
    intern.idb_major_type = DB5_MAJORTYPE_BRLCAD;
    intern.idb_type = ID_PNTS;
    intern.idb_ptr = &points;
    intern.idb_meth = &OBJ[ID_PNTS];
    return check_plot_pool(&intern);
}


static int
check_bot_plot(void)
{
    fastf_t vertices[] = {0, 0, 0, 1, 0, 0, 0, 1, 0};
    int indices[] = {0, 1, 2};
    struct rt_bot_internal bot = {0};
    struct rt_db_internal intern = RT_DB_INTERNAL_INIT_ZERO;
    struct bg_tess_tol ttol = BG_TESS_TOL_INIT_TOL;
    struct bn_tol tol = BN_TOL_INIT_TOL;
    struct bvs_view_info info = BVS_VIEW_INFO_INIT;
    struct bu_list vhead, classic, pool;
    int failed = 1;

    bot.magic = RT_BOT_INTERNAL_MAGIC;
    bot.num_faces = 1;
    bot.faces = indices;
    bot.num_vertices = 3;
    bot.vertices = vertices;
    intern.idb_major_type = DB5_MAJORTYPE_BRLCAD;
    intern.idb_type = ID_BOT;
    intern.idb_ptr = &bot;
    intern.idb_meth = &OBJ[ID_BOT];
    BU_LIST_INIT(&pool);
    BU_LIST_INIT(&vhead);
    BU_LIST_INIT(&classic);

    if (check_plot_pool(&intern) ||
	    rt_obj_plot_vlist(&vhead, NULL, &intern, &ttol, &tol, NULL) != -1 ||
	    rt_obj_plot_vlist(&vhead, &vhead, &intern, &ttol, &tol, NULL) != -1)
	goto done;

    if (rt_obj_plot(&classic, &intern, &ttol, &tol) ||
	    rt_obj_plot_vlist(&vhead, &pool, &intern, &ttol, &tol, &info))
	goto done;

    /* One closed triangle must match the classic output exactly. */
    struct bg_vlist *a = BU_LIST_FIRST(bg_vlist, &vhead);
    struct bv_vlist *b = BU_LIST_FIRST(bv_vlist, &classic);
    if (bg_ck_vlist(&vhead) != bot.num_vertices + 1 ||
	    bv_ck_vlist(&classic) != bg_ck_vlist(&vhead) || a->nused != b->nused)
	goto done;
    for (size_t i = 0; i < a->nused; i++) {
	if (a->cmd[i] != b->cmd[i] || !VEQUAL(a->pt[i], b->pt[i]))
	    goto done;
    }

    BG_FREE_VLIST(&pool, &vhead);
    info.lod.bot_threshold = bot.num_faces;
    if (rt_obj_plot_vlist(&vhead, &pool, &intern, &ttol, &tol, &info) ||
	    bg_ck_vlist(&vhead) <= bv_ck_vlist(&classic))
	goto done;
    failed = 0;

done:
    bg_vlist_cleanup(&vhead);
    bg_vlist_cleanup(&pool);
    bv_vlist_cleanup(&classic);
    return failed;
}


static int
check_polygon_plots(void)
{
    fastf_t vertices[] = {0, 0, 0, 1, 0, 0, 0, 1, 0};
    int indices[] = {0, 1, 2};
    struct rt_pg_face_internal face = {3, vertices, NULL};
    struct rt_pg_internal pg = {RT_PG_INTERNAL_MAGIC, 1, &face, 3};
    struct rt_bot_internal bot = {0};
    struct rt_db_internal intern = RT_DB_INTERNAL_INIT_ZERO;
    struct bg_tess_tol ttol = BG_TESS_TOL_INIT_TOL;
    struct bn_tol tol = BN_TOL_INIT_TOL;
    struct bu_list vhead, pool;
    struct bg_vlist *vp;
    size_t uv_count = 0;
    int have_uvs = 0;
    int failed = 1;

    bot.magic = RT_BOT_INTERNAL_MAGIC;
    bot.num_faces = bot.num_face_uvs = 1;
    bot.faces = bot.face_uvs = indices;
    bot.num_vertices = bot.num_uvs = face.npts;
    bot.vertices = bot.uvs = vertices;
    bot.bot_flags = RT_BOT_HAS_TEXTURE_UVS;
    intern.idb_major_type = DB5_MAJORTYPE_BRLCAD;
    intern.idb_type = ID_BOT;
    intern.idb_ptr = &bot;
    intern.idb_meth = &OBJ[ID_BOT];
    BU_LIST_INIT(&pool);
    BU_LIST_INIT(&vhead);

    if (rt_obj_plot_poly_vlist(&vhead, &pool, &intern, &ttol, &tol, &have_uvs) || !have_uvs)
	goto done;
    for (BU_LIST_FOR(vp, bg_vlist, &vhead)) {
	for (size_t i = 0; i < vp->nused; i++) {
	    if (vp->cmd[i] != BG_VLIST_TRI_UV)
		continue;
	    if (uv_count >= bot.num_uvs || !VEQUAL(vp->pt[i], &vertices[uv_count * 3]))
		goto done;
	    uv_count++;
	}
    }
    if (uv_count != face.npts)
	goto done;

    vp = BU_LIST_FIRST(bg_vlist, &vhead);
    BG_FREE_VLIST(&pool, &vhead);
    intern.idb_type = ID_POLY;
    intern.idb_ptr = &pg;
    intern.idb_meth = &OBJ[ID_POLY];
    if (rt_obj_plot_poly_vlist(&vhead, &pool, &intern, &ttol, &tol, &have_uvs) ||
	    have_uvs || BU_LIST_FIRST(bg_vlist, &vhead) != vp ||
	    vp->cmd[0] != BG_VLIST_POLY_START || !BU_LIST_IS_EMPTY(&rt_vlfree))
	goto done;
    failed = 0;
done:
    bg_vlist_cleanup(&vhead);
    bg_vlist_cleanup(&pool);
    return failed;
}


int
main(int UNUSED(argc), const char **argv)
{
    struct rt_db_internal intern;
    struct nmgregion *region = NULL;
    struct bu_list vhead, pool;
    struct bg_tess_tol ttol = BG_TESS_TOL_INIT_TOL;
    struct bn_tol tol = BN_TOL_INIT_TOL;

    bu_setprogname(argv[0]);

    RT_DB_INTERNAL_INIT(&intern);
    intern.idb_major_type = DB5_MAJORTYPE_BINARY_UNIF;
    intern.idb_minor_type = DB5_MINORTYPE_BINU_8BITINT_U;
    intern.idb_meth = &OBJ[ID_BINUNIF];
    BU_LIST_INIT(&vhead);
    BU_LIST_INIT(&pool);

    /* This binunif subtype's numeric value overlaps a geometry primitive.
     * All generic operations must reject the unsupported runtime method,
     * not reinterpret the payload according to that numeric coincidence. */
    if (rt_obj_tess(&region, NULL, &intern, NULL, NULL) != -4 || region ||
	rt_obj_plot(&vhead, &intern, NULL, NULL) != -4 ||
	rt_obj_plot_vlist(&vhead, &pool, &intern, &ttol, &tol, NULL) != -4 ||
	rt_obj_plot_poly_vlist(&vhead, &pool, &intern, &ttol, &tol, NULL) != -4 ||
	!BU_LIST_IS_EMPTY(&vhead))
	return 2;

    bu_avs_free(&intern.idb_avs);
    return check_nested_plot() || check_bot_plot() || check_polygon_plots();
}
