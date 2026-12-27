/*                        S A M P L E . C
 * BRL-CAD
 *
 * Copyright (c) 1997-2026 United States Government as represented by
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
/** @addtogroup librt */
/** @{ */
/** @file librt/primitives/sample.c
 *
 *  Pseudo-randomly ray sample an object to generate a point
 *  cloud and generate geometry for visualization.
 */
/** @} */

#include "common.h"

#include <limits.h>
#include <math.h>

#include "vmath.h"
#include "rt/defines.h"
#include "rt/geom.h"
#include "rt/db_internal.h"
#include "rt/func.h"
#include "rt/wdb.h"

#include "../librt_private.h"
#include "draw_private.h"

int
rt_sample_pnts(struct bv_scene_obj *s, struct rt_db_internal *ip)
{
    if (!s || !ip)
	return BRLCAD_OK; /* nothing to do is fine */

    int ret = rt_sample_triangles(NULL, &s->s_vlist, s->vlfree, ip);
    if (ret == BRLCAD_OK)
	bv_scene_obj_bound(s, NULL);
    return ret;
}


int
rt_sample_triangles(struct rt_primitive_indexed_face_set *mesh,
	struct bu_list *vhead, struct bu_list *vlfree, struct rt_db_internal *ip)
{
    /* If we were given a comb, use its internal info to set up for shooting.
     * Otherwise, we will need to provide an inmem database. */
    const char *oname = NULL;
    struct db_i* dbip = NULL;
    if (ip->idb_type == ID_COMBINATION) {
	// A comb can't be raytraced without its leaves, so we need to get the
	// actual parent dbip and obj info from the comb internal (which is
	// stored for cases exactly like this.)
	struct rt_comb_internal *comb = (struct rt_comb_internal *)ip->idb_ptr;
	RT_CK_COMB(comb);
	if (!comb->src_dbip || !comb->src_objname)
	    return BRLCAD_ERROR;
	RT_CK_DBI(comb->src_dbip);
	dbip = (struct db_i *)comb->src_dbip;
	oname = comb->src_objname;
    } else {
	/* Set up our non-comb object in an in-mem database so we can shoot it.
	 * (This lets us use the raytracer without having to know anything
	 * about ip's parent database.)*/
	oname = "tmp.s";
	dbip = db_open_inmem();
	if (!dbip)
	    return BRLCAD_ERROR;
	struct rt_wdb *wdbp = wdb_dbopen(dbip, RT_WDB_TYPE_DB_INMEM);
	if (!wdbp) {
	    db_close(dbip);
	    return BRLCAD_ERROR;
	}
	struct rt_db_internal copied_internal;
	RT_DB_INTERNAL_INIT(&copied_internal);
	mat_t identity;
	MAT_IDN(identity);
	if (rt_obj_xform(&copied_internal, identity, ip, 0, dbip) < 0) {
	    db_close(dbip);
	    return BRLCAD_ERROR;
	}
	if (wdb_put_internal(wdbp, oname, &copied_internal, 1.0) < 0) {
	    db_close(dbip);
	    return BRLCAD_ERROR;
	}
    }

    const char *oav[2] = {oname, NULL};
    point_t obj_min, obj_max;
    if (rt_obj_bounds(NULL, dbip, 1, oav, 0, obj_min, obj_max) == BRLCAD_ERROR) {
	if (ip->idb_type != ID_COMBINATION)
	    db_close(dbip);
	return BRLCAD_ERROR;
    }
    if (mesh) {
	mesh->source_bounds_valid = 1;
	VMOVE(mesh->source_bounds_min, obj_min);
	VMOVE(mesh->source_bounds_max, obj_max);
    }
    struct bn_tol btol = BN_TOL_INIT_TOL;
    const fastf_t spacing_fraction = 0.01;
    btol.dist = DIST_PNT_PNT(obj_max, obj_min) * spacing_fraction;
    btol.dist_sq = btol.dist * btol.dist;

    struct rt_db_internal internal;
    RT_DB_INTERNAL_INIT(&internal);
    internal.idb_major_type = DB5_MAJORTYPE_BRLCAD;
    internal.idb_type = ID_PNTS;
    internal.idb_meth = &OBJ[ID_PNTS];
    BU_ALLOC(internal.idb_ptr, struct rt_pnts_internal);
    struct rt_pnts_internal *pnts = (struct rt_pnts_internal *) internal.idb_ptr;
    pnts->magic = RT_PNTS_INTERNAL_MAGIC;
    pnts->scale = 0.0;
    pnts->type = RT_PNT_TYPE_NRM;

    const int max_samples = 100000;
    const int verbosity = mesh ? 0 : 2;
    int ret = rt_gen_obj_pnts(pnts, NULL, dbip, oname, &btol,
	RT_GEN_OBJ_PNTS_RAND, max_samples, 0, verbosity);
    if (ip->idb_type != ID_COMBINATION)
	db_close(dbip);
    if (ret || !pnts->point || !pnts->count || pnts->count > INT_MAX / 3) {
	rt_db_free_internal(&internal);
	return BRLCAD_ERROR;
    }

    if (mesh) {
	mesh->points = (point_t *)bu_calloc(pnts->count * 3, sizeof(point_t), "sample vertices");
	mesh->normals = (vect_t *)bu_calloc(pnts->count * 3, sizeof(vect_t), "sample normals");
	mesh->indices = (int *)bu_calloc(pnts->count * 4, sizeof(int), "sample indices");
    }

    /* Rotate an equilateral triangle centered at the sample into its
     * tangent plane. Its edge length matches the sample spacing. */
    struct bn_tol rotation_tol = BN_TOL_INIT_TOL;
    const fastf_t radius = btol.dist / sqrt(3.0);
    const fastf_t half_edge = 0.5 * btol.dist;
    const point_t corners[3] = {
	{0.0, radius, 0.0},
	{-half_edge, -0.5 * radius, 0.0},
	{half_edge, -0.5 * radius, 0.0}
    };
    const vect_t axis = {0.0, 0.0, 1.0};
    struct pnt_normal *pn;
    struct pnt_normal *head = (struct pnt_normal *)pnts->point;
    for (BU_LIST_FOR(pn, pnt_normal, &head->l)) {
	point_t tri[3];
	mat_t rot;
	bn_mat_fromto(rot, axis, pn->n, &rotation_tol);
	for (size_t i = 0; i < 3; i++) {
	    vect_t offset;
	    MAT4X3VEC(offset, rot, corners[i]);
	    VADD2(tri[i], offset, pn->v);
	}
	if (mesh) {
	    for (size_t i = 0; i < 3; i++) {
		VMOVE(mesh->points[mesh->point_count], tri[i]);
		VMOVE(mesh->normals[mesh->point_count], pn->n);
		mesh->indices[mesh->index_count++] = (int)mesh->point_count++;
	    }
	    mesh->indices[mesh->index_count++] = -1;
	} else {
	    BG_ADD_VLIST(vlfree, vhead, pn->n, BG_VLIST_TRI_START);
	    BG_ADD_VLIST(vlfree, vhead, tri[0], BG_VLIST_TRI_MOVE);
	    BG_ADD_VLIST(vlfree, vhead, tri[1], BG_VLIST_TRI_DRAW);
	    BG_ADD_VLIST(vlfree, vhead, tri[2], BG_VLIST_TRI_DRAW);
	    BG_ADD_VLIST(vlfree, vhead, tri[0], BG_VLIST_TRI_END);
	}
    }
    if (mesh)
	mesh->normal_count = mesh->point_count;
    rt_db_free_internal(&internal);
    return BRLCAD_OK;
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
