/*                    D R A W _ P R I V A T E . H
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
/** @file draw_private.h
 * Private drawing callbacks. The caller supplies both lists. Never
 * fetch a process-wide free list in a primitive implementation.
 */

#ifndef LIBRT_DRAW_PRIVATE_H
#define LIBRT_DRAW_PRIVATE_H

#include "bg/vlist.h"
#include "bvs/lod.h"
#include "rt/draw.h"

__BEGIN_DECLS

struct rt_db_internal;
struct bg_tess_tol;
struct bn_tol;
struct bview;

extern void rt_plot_view_info(struct bvs_view_info *info, const struct bview *v);

extern int rt_sample_triangles(struct rt_primitive_indexed_face_set *mesh,
	struct bu_list *vhead, struct bu_list *vlfree, struct rt_db_internal *ip);

struct rt_draw_cancel {
    int (*test)(void *);
    void *data;
};

static inline int
rt_draw_cancelled(const struct rt_draw_cancel *cancel)
{
    return cancel->test && cancel->test(cancel->data);
}

typedef int rt_indexed_face_set_t(struct rt_primitive_indexed_face_set *out,
	struct rt_db_internal *ip, const struct bg_tess_tol *ttol,
	const struct bn_tol *tol, const struct rt_draw_cancel *cancel);

extern rt_indexed_face_set_t rt_arb_indexed_face_set;
extern rt_indexed_face_set_t rt_bot_indexed_face_set;
extern rt_indexed_face_set_t rt_brep_indexed_face_set;
extern rt_indexed_face_set_t rt_ell_indexed_face_set;
extern rt_indexed_face_set_t rt_pg_indexed_face_set;
extern rt_indexed_face_set_t rt_tgc_indexed_face_set;
extern rt_indexed_face_set_t rt_tor_indexed_face_set;
extern rt_indexed_face_set_t rt_vol_indexed_face_set;

typedef int rt_plot_vlist_t(struct bu_list *vhead, struct bu_list *vlfree,
	struct rt_db_internal *ip, const struct bg_tess_tol *ttol,
	const struct bn_tol *tol, const struct bvs_view_info *info);

extern rt_plot_vlist_t rt_annot_plot_vlist;
extern rt_plot_vlist_t rt_arb_plot_vlist;
extern rt_plot_vlist_t rt_arbn_plot_vlist;
extern rt_plot_vlist_t rt_ars_plot_vlist;
extern rt_plot_vlist_t rt_bot_plot_vlist;
extern rt_plot_vlist_t rt_brep_plot_vlist;
extern rt_plot_vlist_t rt_cline_plot_vlist;
extern rt_plot_vlist_t rt_datum_plot_vlist;
extern rt_plot_vlist_t rt_dsp_plot_vlist;
extern rt_plot_vlist_t rt_ebm_plot_vlist;
extern rt_plot_vlist_t rt_ehy_plot_vlist;
extern rt_plot_vlist_t rt_ell_plot_vlist;
extern rt_plot_vlist_t rt_epa_plot_vlist;
extern rt_plot_vlist_t rt_eto_plot_vlist;
extern rt_plot_vlist_t rt_extrude_plot_vlist;
extern rt_plot_vlist_t rt_grp_plot_vlist;
extern rt_plot_vlist_t rt_hf_plot_vlist;
extern rt_plot_vlist_t rt_hlf_plot_vlist;
extern rt_plot_vlist_t rt_hrt_plot_vlist;
extern rt_plot_vlist_t rt_hyp_plot_vlist;
extern rt_plot_vlist_t rt_joint_plot_vlist;
extern rt_plot_vlist_t rt_metaball_plot_vlist;
extern rt_plot_vlist_t rt_nmg_plot_vlist;
extern rt_plot_vlist_t rt_nurb_plot_vlist;
extern rt_plot_vlist_t rt_part_plot_vlist;
extern rt_plot_vlist_t rt_pg_plot_vlist;
extern rt_plot_vlist_t rt_pipe_plot_vlist;
extern rt_plot_vlist_t rt_pnts_plot_vlist;
extern rt_plot_vlist_t rt_revolve_plot_vlist;
extern rt_plot_vlist_t rt_rhc_plot_vlist;
extern rt_plot_vlist_t rt_rpc_plot_vlist;
extern rt_plot_vlist_t rt_script_plot_vlist;
extern rt_plot_vlist_t rt_sketch_plot_vlist;
extern rt_plot_vlist_t rt_submodel_plot_vlist;
extern rt_plot_vlist_t rt_superell_plot_vlist;
extern rt_plot_vlist_t rt_tgc_plot_vlist;
extern rt_plot_vlist_t rt_tor_plot_vlist;
extern rt_plot_vlist_t rt_vol_plot_vlist;

typedef int rt_adaptive_plot_vlist_t(struct bu_list *vhead, struct bu_list *vlfree,
	struct rt_db_internal *ip, const struct bn_tol *tol,
	const struct bvs_view_info *info, fastf_t s_size);

extern rt_adaptive_plot_vlist_t rt_bot_adaptive_plot_vlist;
extern rt_adaptive_plot_vlist_t rt_brep_adaptive_plot_vlist;
extern rt_adaptive_plot_vlist_t rt_ehy_adaptive_plot_vlist;
extern rt_adaptive_plot_vlist_t rt_ell_adaptive_plot_vlist;
extern rt_adaptive_plot_vlist_t rt_epa_adaptive_plot_vlist;
extern rt_adaptive_plot_vlist_t rt_eto_adaptive_plot_vlist;
extern rt_adaptive_plot_vlist_t rt_pipe_adaptive_plot_vlist;
extern rt_adaptive_plot_vlist_t rt_rhc_adaptive_plot_vlist;
extern rt_adaptive_plot_vlist_t rt_rpc_adaptive_plot_vlist;
extern rt_adaptive_plot_vlist_t rt_tgc_adaptive_plot_vlist;
extern rt_adaptive_plot_vlist_t rt_tor_adaptive_plot_vlist;

typedef int rt_plot_poly_vlist_t(struct bu_list *vhead, struct bu_list *vlfree,
	struct rt_db_internal *ip, const struct bg_tess_tol *ttol,
	const struct bn_tol *tol, int *have_uvs);

extern rt_plot_poly_vlist_t rt_bot_plot_poly_vlist;
extern rt_plot_poly_vlist_t rt_brep_plot_poly_vlist;
extern rt_plot_poly_vlist_t rt_pg_plot_poly_vlist;

__END_DECLS

#endif /* LIBRT_DRAW_PRIVATE_H */

/*
 * Local Variables:
 * mode: C
 * tab-width: 8
 * indent-tabs-mode: t
 * c-file-style: "stroustrup"
 * End:
 * ex: shiftwidth=4 tabstop=8
 */
