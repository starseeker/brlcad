/*                    O B J _ P L O T . C
 * BRL-CAD
 *
 * Copyright (c) 2010-2026 United States Government as represented by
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


#include <math.h>
#include <string.h>

#include "bn.h"
#include "raytrace.h"
#include "draw_private.h"

/* Keep drawing separate from the public OBJ layout.  Indexing by ID
 * is safe only after checking the runtime method and database major. */
struct rt_draw_functab {
    rt_plot_vlist_t *plot;
    rt_adaptive_plot_vlist_t *adaptive_plot;
    rt_plot_poly_vlist_t *plot_poly;
    rt_indexed_face_set_t *indexed_face_set;
};

static const struct rt_draw_functab rt_draw_table[ID_MAXIMUM + 1] = {
    [ID_TOR] = {rt_tor_plot_vlist, rt_tor_adaptive_plot_vlist, NULL, rt_tor_indexed_face_set},
    [ID_TGC] = {rt_tgc_plot_vlist, rt_tgc_adaptive_plot_vlist, NULL, rt_tgc_indexed_face_set},
    [ID_ELL] = {rt_ell_plot_vlist, rt_ell_adaptive_plot_vlist, NULL, rt_ell_indexed_face_set},
    [ID_ARB8] = {rt_arb_plot_vlist, NULL, NULL, rt_arb_indexed_face_set},
    [ID_ARS] = {rt_ars_plot_vlist, NULL, NULL, NULL},
    [ID_HALF] = {rt_hlf_plot_vlist, NULL, NULL, NULL},
    [ID_REC] = {rt_tgc_plot_vlist, rt_tgc_adaptive_plot_vlist, NULL, rt_tgc_indexed_face_set},
    [ID_POLY] = {rt_pg_plot_vlist, NULL, rt_pg_plot_poly_vlist, rt_pg_indexed_face_set},
    [ID_BSPLINE] = {rt_nurb_plot_vlist, NULL, NULL, NULL},
    [ID_SPH] = {rt_ell_plot_vlist, rt_ell_adaptive_plot_vlist, NULL, rt_ell_indexed_face_set},
    [ID_NMG] = {rt_nmg_plot_vlist, NULL, NULL, NULL},
    [ID_EBM] = {rt_ebm_plot_vlist, NULL, NULL, NULL},
    [ID_VOL] = {rt_vol_plot_vlist, NULL, NULL, rt_vol_indexed_face_set},
    [ID_ARBN] = {rt_arbn_plot_vlist, NULL, NULL, NULL},
    [ID_PIPE] = {rt_pipe_plot_vlist, rt_pipe_adaptive_plot_vlist, NULL, NULL},
    [ID_PARTICLE] = {rt_part_plot_vlist, NULL, NULL, NULL},
    [ID_RPC] = {rt_rpc_plot_vlist, rt_rpc_adaptive_plot_vlist, NULL, NULL},
    [ID_RHC] = {rt_rhc_plot_vlist, rt_rhc_adaptive_plot_vlist, NULL, NULL},
    [ID_EPA] = {rt_epa_plot_vlist, rt_epa_adaptive_plot_vlist, NULL, NULL},
    [ID_EHY] = {rt_ehy_plot_vlist, rt_ehy_adaptive_plot_vlist, NULL, NULL},
    [ID_ETO] = {rt_eto_plot_vlist, rt_eto_adaptive_plot_vlist, NULL, NULL},
    [ID_GRIP] = {rt_grp_plot_vlist, NULL, NULL, NULL},
    [ID_JOINT] = {rt_joint_plot_vlist, NULL, NULL, NULL},
    [ID_HF] = {rt_hf_plot_vlist, NULL, NULL, NULL},
    [ID_DSP] = {rt_dsp_plot_vlist, NULL, NULL, NULL},
    [ID_SKETCH] = {rt_sketch_plot_vlist, NULL, NULL, NULL},
    [ID_EXTRUDE] = {rt_extrude_plot_vlist, NULL, NULL, NULL},
    [ID_SUBMODEL] = {rt_submodel_plot_vlist, NULL, NULL, NULL},
    [ID_CLINE] = {rt_cline_plot_vlist, NULL, NULL, NULL},
    [ID_BOT] = {rt_bot_plot_vlist, rt_bot_adaptive_plot_vlist, rt_bot_plot_poly_vlist, rt_bot_indexed_face_set},
    [ID_SUPERELL] = {rt_superell_plot_vlist, NULL, NULL, NULL},
    [ID_METABALL] = {rt_metaball_plot_vlist, NULL, NULL, NULL},
    [ID_BREP] = {rt_brep_plot_vlist, rt_brep_adaptive_plot_vlist, rt_brep_plot_poly_vlist, rt_brep_indexed_face_set},
    [ID_HYP] = {rt_hyp_plot_vlist, NULL, NULL, NULL},
    [ID_REVOLVE] = {rt_revolve_plot_vlist, NULL, NULL, NULL},
    [ID_PNTS] = {rt_pnts_plot_vlist, NULL, NULL, NULL},
    [ID_ANNOT] = {rt_annot_plot_vlist, NULL, NULL, NULL},
    [ID_HRT] = {rt_hrt_plot_vlist, NULL, NULL, NULL},
    [ID_DATUM] = {rt_datum_plot_vlist, NULL, NULL, NULL},
    [ID_SCRIPT] = {rt_script_plot_vlist, NULL, NULL, NULL},
};


static int
rt_draw_validate(struct rt_db_internal *ip)
{
    if (!ip)
	return -1;
    RT_CK_DB_INTERNAL(ip);

    int id = ip->idb_minor_type;
    if (id < 0 || id > ID_MAXIMUM)
	return -2;
    if (!ip->idb_meth)
	return -3;
    if (ip->idb_major_type != DB5_MAJORTYPE_BRLCAD ||
	    ip->idb_meth != &OBJ[id])
	return -4;

    return 0;
}


static int
rt_draw_lookup(const struct rt_draw_functab **out, struct rt_db_internal *ip,
	const struct bn_tol *tol)
{
    int ret = rt_draw_validate(ip);
    if (ret)
	return ret;
    if (!tol)
	return -1;
    BN_CK_TOL(tol);
    *out = &rt_draw_table[ip->idb_minor_type];
    return 0;
}


static int
rt_vlist_lookup(const struct rt_draw_functab **out, struct bu_list *vhead,
	struct bu_list *vlfree, struct rt_db_internal *ip, const struct bn_tol *tol)
{
    if (!vhead || !vlfree || vhead == vlfree)
	return -1;
    BU_CK_LIST_HEAD(vhead);
    BU_CK_LIST_HEAD(vlfree);
    return rt_draw_lookup(out, ip, tol);
}


void
rt_primitive_indexed_face_set_free(struct rt_primitive_indexed_face_set *set)
{
    if (!set)
	return;
    bu_free(set->points, "indexed face points");
    bu_free(set->normals, "indexed face normals");
    bu_free(set->indices, "indexed face indices");
    bu_free(set->feature_edges, "indexed face feature edges");
    memset(set, 0, sizeof(*set));
}


int
rt_obj_has_indexed_face_set(struct rt_db_internal *ip)
{
    return !rt_draw_validate(ip) && rt_draw_table[ip->idb_minor_type].indexed_face_set;
}


static int
rt_draw_publish_mesh(struct rt_primitive_indexed_face_set *out,
	struct rt_primitive_indexed_face_set *mesh, const struct rt_db_internal *ip)
{
    mesh->source_identity = (uint64_t)(uintptr_t)ip->idb_ptr;
    mesh->geometry_revision = out->geometry_revision + 1;
    rt_primitive_indexed_face_set_free(out);
    *out = *mesh;
    return 0;
}


int
rt_obj_sampled_face_set(struct rt_primitive_indexed_face_set *out,
	struct rt_db_internal *ip)
{
    struct rt_primitive_indexed_face_set mesh = {0};
    int ret = rt_draw_validate(ip);
    if (ret)
	return ret;
    if (!out || !ip->idb_ptr)
	return -1;
    if (rt_sample_triangles(&mesh, NULL, NULL, ip) != BRLCAD_OK) {
	rt_primitive_indexed_face_set_free(&mesh);
	return -1;
    }
    return rt_draw_publish_mesh(out, &mesh, ip);
}


int
rt_obj_indexed_face_set(struct rt_primitive_indexed_face_set *out,
	struct rt_db_internal *ip, const struct bg_tess_tol *ttol,
	const struct bn_tol *tol)
{
    return rt_obj_indexed_face_set_cancellable(out, ip, ttol, tol, NULL, NULL);
}


int
rt_obj_indexed_face_set_cancellable(struct rt_primitive_indexed_face_set *out,
	struct rt_db_internal *ip, const struct bg_tess_tol *ttol,
	const struct bn_tol *tol, int (*cancel)(void *), void *data)
{
    const struct rt_draw_functab *ft;
    struct rt_primitive_indexed_face_set mesh = {0};
    const struct rt_draw_cancel stop = {cancel, data};
    if (!out || !ttol)
	return -1;
    BG_CK_TESS_TOL(ttol);
    int ret = rt_draw_lookup(&ft, ip, tol);
    if (ret)
	return ret;
    if (!ft->indexed_face_set)
	return -4;
    if (!ip->idb_ptr || rt_draw_cancelled(&stop))
	return -1;
    if (ft->indexed_face_set(&mesh, ip, ttol, tol, &stop) != BRLCAD_OK ||
	rt_draw_cancelled(&stop)) {
	rt_primitive_indexed_face_set_free(&mesh);
	return -1;
    }

    return rt_draw_publish_mesh(out, &mesh, ip);
}


int
rt_obj_plot_vlist(struct bu_list *vhead, struct bu_list *vlfree,
	struct rt_db_internal *ip, const struct bg_tess_tol *ttol,
	const struct bn_tol *tol, const struct bvs_view_info *info)
{
    const struct rt_draw_functab *ft;
    if (!ttol)
	return -1;
    BG_CK_TESS_TOL(ttol);
    int ret = rt_vlist_lookup(&ft, vhead, vlfree, ip, tol);
    if (ret)
	return ret;
    if (!ft->plot)
	return -4;
    return ft->plot(vhead, vlfree, ip, ttol, tol, info);
}


int
rt_obj_adaptive_plot_vlist(struct bu_list *vhead, struct bu_list *vlfree,
	struct rt_db_internal *ip, const struct bn_tol *tol,
	const struct bvs_view_info *info, fastf_t s_size)
{
    const struct rt_draw_functab *ft;
    if (!info || info->width <= 0 || info->height <= 0 ||
	    !isfinite(info->size) || info->size <= SMALL_FASTF ||
	    !isfinite(info->lod.point_scale) || !isfinite(info->lod.curve_scale) ||
	    !isfinite(s_size) || s_size <= SMALL_FASTF)
	return -1;

    int ret = rt_vlist_lookup(&ft, vhead, vlfree, ip, tol);
    if (ret)
	return ret;
    if (!ft->adaptive_plot)
	return -4;
    return ft->adaptive_plot(vhead, vlfree, ip, tol, info, s_size);
}


int
rt_obj_plot_poly_vlist(struct bu_list *vhead, struct bu_list *vlfree,
	struct rt_db_internal *ip, const struct bg_tess_tol *ttol,
	const struct bn_tol *tol, int *have_uvs)
{
    const struct rt_draw_functab *ft;
    if (have_uvs)
	*have_uvs = 0;
    if (!ttol)
	return -1;
    BG_CK_TESS_TOL(ttol);
    int ret = rt_vlist_lookup(&ft, vhead, vlfree, ip, tol);
    if (ret)
	return ret;
    if (!ft->plot_poly)
	return -4;
    return ft->plot_poly(vhead, vlfree, ip, ttol, tol, have_uvs);
}


void
rt_primitive_lod_realization_free(struct rt_primitive_lod_realization *out)
{
    if (!out)
	return;
    bu_free(out->line_points, "primitive line points");
    bu_free(out->line_commands, "primitive line commands");
    memset(out, 0, sizeof(*out));
}


static int
rt_draw_lines(struct rt_primitive_lod_realization *out,
	struct rt_db_internal *ip, const struct bg_tess_tol *ttol,
	const struct bn_tol *tol, const struct bvs_view_info *info, fastf_t s_size)
{
    struct bu_list head, pool;
    struct bg_vlist *vp;
    struct rt_primitive_lod_realization lines = {0};
    size_t count = 0;
    if (!out || !ip || !ip->idb_ptr)
	return -1;

    /* The plotters may recycle intermediate chunks. Keep their storage
     * local even on errors or when a command cannot be represented. */
    BU_LIST_INIT(&head);
    BU_LIST_INIT(&pool);
    int ret = info ?
	rt_obj_adaptive_plot_vlist(&head, &pool, ip, tol, info, s_size) :
	rt_obj_plot_vlist(&head, &pool, ip, ttol, tol, NULL);
    if (ret) {
	if (ret > 0)
	    ret = -1;
	goto cleanup;
    }

    for (BU_LIST_FOR(vp, bg_vlist, &head)) {
	for (size_t i = 0; i < vp->nused; i++) {
	    if (vp->cmd[i] != BG_VLIST_LINE_MOVE && vp->cmd[i] != BG_VLIST_LINE_DRAW &&
		vp->cmd[i] != BG_VLIST_POINT_DRAW) {
		ret = -4;
		goto cleanup;
	    }
	}
	count += vp->nused;
    }
    if (!count) {
	ret = -1;
	goto cleanup;
    }
    lines.line_points = (point_t *)bu_calloc(count, sizeof(point_t), "primitive line points");
    lines.line_commands = (int *)bu_calloc(count, sizeof(int), "primitive line commands");
    for (BU_LIST_FOR(vp, bg_vlist, &head)) {
	memcpy(lines.line_points + lines.line_count, vp->pt, vp->nused * sizeof(point_t));
	memcpy(lines.line_commands + lines.line_count, vp->cmd, vp->nused * sizeof(int));
	lines.line_count += vp->nused;
    }
    lines.line_capacity = count;
    lines.has_line_set = 1;
    lines.source_identity = (uint64_t)(uintptr_t)ip->idb_ptr;
    lines.geometry_revision = out->geometry_revision + 1;
    rt_primitive_lod_realization_free(out);
    *out = lines;

cleanup:
    bg_vlist_cleanup(&head);
    bg_vlist_cleanup(&pool);
    return ret;
}


int
rt_obj_wireframe_line_set(struct rt_primitive_lod_realization *out,
	struct rt_db_internal *ip, const struct bg_tess_tol *ttol,
	const struct bn_tol *tol)
{
    return rt_draw_lines(out, ip, ttol, tol, NULL, 0.0);
}


int
rt_obj_lod_realize(struct rt_primitive_lod_realization *out,
	struct rt_db_internal *ip, const struct bn_tol *tol,
	const struct bvs_view_info *info, fastf_t s_size)
{
    if (!info)
	return -1;
    return rt_draw_lines(out, ip, NULL, tol, info, s_size);
}


int
rt_obj_plot(struct bu_list *vhead, struct rt_db_internal *ip, const struct bg_tess_tol *ttol, const struct bn_tol *tol)
{
    const struct rt_functab *ft;

    if (!vhead || !ip)
	return -1;

    BU_CK_LIST_HEAD(vhead);
    RT_CK_DB_INTERNAL(ip);
    if (ttol) BG_CK_TESS_TOL(ttol);
    if (tol) BN_CK_TOL(tol);

    if (ip->idb_minor_type < 0)
	return -2;

    /* See rt_obj_tess: non-geometric database majors use idb_minor_type for
     * format subtypes, so only idb_meth is a safe callback authority. */
    ft = ip->idb_meth;
    if (!ft)
	return -3;
    if (!ft->ft_plot)
	return -4;

    return ft->ft_plot(vhead, ip, ttol, tol, NULL);
}


/*
 * Local Variables:
 * mode: C
 * tab-width: 8
 * indent-tabs-mode: t
 * c-file-style: "stroustrup"
 * End:
 * ex: shiftwidth=4 tabstop=8
 */
