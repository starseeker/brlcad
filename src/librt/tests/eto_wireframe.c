/*                   E T O _ W I R E F R A M E . C
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 */
/* Exercise ETO plots with parallel cross-section and normal vectors. */

#include "common.h"

#include "bu/app.h"
#include "bvs/view.h"
#include "raytrace.h"
#include "rt/draw.h"
#include "rt/geom.h"

#include <math.h>
#include <string.h>

static int
check_plot(struct rt_db_internal *intern, const struct bg_tess_tol *ttol,
	const struct bn_tol *tol, struct bview *view,
	const struct bvs_view_info *info, fastf_t size)
{
    struct bu_list vhead, pool, plotted;
    struct bg_vlist *vp, *other;
    BU_LIST_INIT(&pool);
    BU_LIST_INIT(&plotted);
    int failed = 0;
    BU_LIST_INIT(&vhead);
    int result = view ?
	intern->idb_meth->ft_adaptive_plot(&vhead, intern, tol, view, size) :
	intern->idb_meth->ft_plot(&vhead, intern, ttol, tol, NULL);
    if (result != BRLCAD_OK || BU_LIST_IS_EMPTY(&vhead))
	failed = 1;
    result = info ?
	rt_obj_adaptive_plot_vlist(&plotted, &pool, intern, tol, info, size) :
	rt_obj_plot_vlist(&plotted, &pool, intern, ttol, tol, NULL);
    if (result != BRLCAD_OK)
	failed = 1;
    /* An empty global pool would hide an accidental classic allocation.
     * A known chunk must survive both array paths unchanged. */
    point_t origin = VINIT_ZERO;
    BG_ADD_VLIST(&pool, &rt_vlfree, origin, BG_VLIST_LINE_MOVE);
    struct bg_vlist *sentinel = BU_LIST_FIRST(bg_vlist, &rt_vlfree);
    struct rt_primitive_lod_realization lines = {0};
    size_t offset = 0;
    result = info ?
	rt_obj_lod_realize(&lines, intern, tol, info, size) :
	rt_obj_wireframe_line_set(&lines, intern, ttol, tol);
    if (result || !lines.has_line_set || !lines.line_count ||
	lines.line_count != lines.line_capacity || lines.geometry_revision != 1)
	failed = 1;
    if (!rt_obj_lod_realize(&lines, intern, tol, info, 0.0) ||
	lines.geometry_revision != 1)
	failed = 1;

    for (BU_LIST_FOR2(vp, other, bg_vlist, &vhead, &plotted)) {
	if (vp->nused != other->nused) {
	    failed = 1;
	    break;
	}
	for (size_t i = 0; i < vp->nused; i++) {
	    if (offset >= lines.line_count || lines.line_commands[offset] != vp->cmd[i] ||
		!VEQUAL(lines.line_points[offset], vp->pt[i]))
		failed = 1;
	    offset++;
	    if (vp->cmd[i] != other->cmd[i] || !VEQUAL(vp->pt[i], other->pt[i]) ||
		!isfinite(vp->pt[i][X]) || !isfinite(vp->pt[i][Y]) ||
		!isfinite(vp->pt[i][Z]))
		failed = 1;
	}
    }
    if (BU_LIST_NOT_HEAD(vp, &vhead) || BU_LIST_NOT_HEAD(other, &plotted))
	failed = 1;
    if (offset != lines.line_count)
	failed = 1;
    rt_primitive_lod_realization_free(&lines);
    if (lines.line_points || lines.line_commands || lines.has_line_set || lines.line_count)
	failed = 1;
    if (BU_LIST_FIRST(bg_vlist, &rt_vlfree) != sentinel ||
	BU_LIST_LAST(bg_vlist, &rt_vlfree) != sentinel || sentinel->nused != 1)
	failed = 1;
    bg_vlist_cleanup(&rt_vlfree);
    bg_vlist_cleanup(&plotted);
    bg_vlist_cleanup(&pool);
    bv_vlist_cleanup(&vhead);
    return failed;
}

int
main(int UNUSED(argc), const char **argv)
{
    struct rt_eto_internal eto;
    struct rt_db_internal intern;
    struct bg_tess_tol ttol = BG_TESS_TOL_INIT_ZERO;
    struct bn_tol tol = BN_TOL_INIT_TOL;
    struct bview view = {0};
    bu_setprogname(argv[0]);
    memset(&eto, 0, sizeof(eto));
    eto.eto_magic = RT_ETO_INTERNAL_MAGIC;
    VSET(eto.eto_V, 0.0, 0.0, 25.0);
    VSET(eto.eto_N, 0.0, 0.0, 0.98633320096251198);
    VSET(eto.eto_C, 0.0, 0.0, 4.93166600481256);
    eto.eto_r = 156.0;
    eto.eto_rd = 2.958999602887538;

    RT_DB_INTERNAL_INIT(&intern);
    intern.idb_major_type = DB5_MAJORTYPE_BRLCAD;
    intern.idb_type = ID_ETO;
    intern.idb_meth = &OBJ[ID_ETO];
    intern.idb_ptr = &eto;
    ttol.rel = 0.01;


    bv_init(&view, NULL);
    /* bv_init leaves the window size unset, but point spacing depends on it */
    view.gv_width = 512;
    view.gv_height = 384;
    view.gv_s->curve_scale = 2.0;
    view.gv_s->point_scale = 1.5;
    fastf_t size = 2.0 * (eto.eto_r + MAGNITUDE(eto.eto_C));
    int failed = check_plot(&intern, &ttol, &tol, NULL, NULL, size);

    struct bvs_view source;
    struct bvs_view_info info;
    struct bvs_lod_policy policy = BVS_LOD_POLICY_INIT;
    policy.curve_scale = view.gv_s->curve_scale;
    policy.point_scale = view.gv_s->point_scale;
    bvs_view_init(&source);
    int ready = bvs_view_dimensions_set(&source, view.gv_width, view.gv_height) &&
	bvs_view_scale_set(&source, view.gv_size / 2.0) &&
	bvs_view_lod_policy_set(&source, &policy) &&
	bvs_view_info_get(&info, &source);
    bvs_view_clear(&source);
    if (!ready || check_plot(&intern, &ttol, &tol, &view, &info, size))
	failed = 1;
    bv_free(&view);
    bu_avs_free(&intern.idb_avs);
    return failed;
}
