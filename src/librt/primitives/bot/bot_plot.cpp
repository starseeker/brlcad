/*                    B O T _ P L O T . C P P
 * BRL-CAD
 *
 * Copyright (c) 1999-2026 United States Government as represented by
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
/** @addtogroup primitives */
/** @{ */
/** @file primitives/bot/bot_plot.cpp
 *
 *
 */

#include "common.h"

#include <climits>

#include "../draw_private.h"

#include <cmath>

extern "C" {
#include "vds.h"

#include "bv/vlist.h"
#include "bg/trimesh.h" // needed for the call in rt_bot_bbox
#include "bg/tri_ray.h"
#include "vmath.h"

#include "rt/defines.h"
#include "rt/global.h"
#include "rt/db_internal.h"
#include "rt/primitives/bot.h"
}

static vdsNode *
build_vertex_tree(struct vdsState *s, struct rt_bot_internal *bot)
{
    size_t i, node_indices, tri_indices;
    vect_t normal = {1.0, 0.0, 0.0};
    unsigned char color[] = {255, 0 , 0};
    vdsNode *leaf_nodes;
    vdsNode **node_list;

    node_indices = bot->num_vertices * 3;
    tri_indices = bot->num_faces * 3;

    vdsBeginVertexTree(s);
    vdsBeginGeometry(s);

    /* create nodes */
    for (i = 0; i < node_indices; i += 3) {
	vdsAddNode(s, bot->vertices[i], bot->vertices[i + 1], bot->vertices[i + 2]);
    }

    /* create triangles */
    for (i = 0; i < tri_indices; i += 3) {
	vdsAddTri(s, bot->faces[i], bot->faces[i + 1], bot->faces[i + 2],
		normal, normal, normal, color, color, color);
    }

    leaf_nodes = vdsEndGeometry(s);

    node_list = (vdsNode **)bu_malloc(bot->num_vertices * sizeof(vdsNode *), "node_list");
    for (i = 0; i < bot->num_vertices; ++i) {
	node_list[i] = &leaf_nodes[i];
    }

    vdsClusterOctree(node_list, bot->num_vertices, 0);
    bu_free(node_list, "node_list");

    return vdsEndVertexTree(s);
}


struct bot_fold_data {
    double dmin;
    double dmax;
    vdsNode *root;
    fastf_t point_spacing;
};


static int
should_fold(const vdsNode *node, void *udata)
{
    int i;
    int num_edges = 0;
    int short_edges = 0;
    fastf_t dist_01, dist_12, dist_20;
    vdsNode *corner_nodes[3];
    struct bot_fold_data *fold_data = (struct bot_fold_data *)udata;

    if (node->nsubtris < 1) {
	return 0;
    }

    /* If it's really small, fold */
    if (fold_data->dmax < fold_data->point_spacing) return 1;

    /* Long, thin objects shouldn't disappear */
    if (fold_data->dmax/fold_data->dmin > 5.0 && node->nsubtris < 30) return 0;

    num_edges = node->nsubtris * 3;

    for (i = 0; i < node->nsubtris; ++i) {
	/* get the three nodes corresponding to the three corner */
	corner_nodes[0] = vdsFindNode(node->subtris[i].corners[0].id, fold_data->root);
	corner_nodes[1] = vdsFindNode(node->subtris[i].corners[1].id, fold_data->root);
	corner_nodes[2] = vdsFindNode(node->subtris[i].corners[2].id, fold_data->root);

	dist_01 = DIST_PNT_PNT(corner_nodes[0]->coord, corner_nodes[1]->coord);
	dist_12 = DIST_PNT_PNT(corner_nodes[1]->coord, corner_nodes[2]->coord);
	dist_20 = DIST_PNT_PNT(corner_nodes[2]->coord, corner_nodes[0]->coord);

	/* check triangle edge point spacing against target point spacing */
	if (dist_01 < fold_data->point_spacing) {
	    ++short_edges;
	}
	if (dist_12 < fold_data->point_spacing) {
	    ++short_edges;
	}
	if (dist_20 < fold_data->point_spacing) {
	    ++short_edges;
	}
    }

    if (((fastf_t)short_edges / num_edges) > .2 && node->nsubtris > 10) {
	return 1;
    }

    return 0;
}

struct node_data {
    struct bu_list *vhead;
    struct bu_list *vlfree;
};

static void
plot_node(const vdsNode *node, void *udata)
{
    if (!node)
	return;
    vdsTri *t = node->vistris;
    if (!t)
	return;
    struct node_data *nd = (struct node_data *)udata;
    struct bu_list *vhead = nd->vhead;
    struct bu_list *vlfree = nd->vlfree;

    while (t != NULL) {
	vdsUpdateTriProxies(t);
	BG_ADD_VLIST(vlfree, vhead, t->proxies[2]->coord, BG_VLIST_LINE_MOVE);
	BG_ADD_VLIST(vlfree, vhead, t->proxies[0]->coord, BG_VLIST_LINE_DRAW);
	BG_ADD_VLIST(vlfree, vhead, t->proxies[1]->coord, BG_VLIST_LINE_DRAW);
	BG_ADD_VLIST(vlfree, vhead, t->proxies[2]->coord, BG_VLIST_LINE_DRAW);
	t = t->next;
    }
}

extern "C" int
rt_bot_adaptive_plot(struct bu_list *vhead, struct rt_db_internal *ip,
	const struct bn_tol *tol, const struct bview *v, fastf_t s_size)
{
    struct bvs_view_info snapshot;
    rt_plot_view_info(&snapshot, v);
    return rt_bot_adaptive_plot_vlist(vhead, &rt_vlfree, ip, tol, &snapshot, s_size);
}

int
rt_bot_adaptive_plot_vlist(struct bu_list *vhead, struct bu_list *vlfree,
	struct rt_db_internal *ip, const struct bn_tol *UNUSED(tol), const struct bvs_view_info *v,
	fastf_t UNUSED(s_size))
{
    double d1, d2, d3;
    point_t min;
    point_t max;

    vdsNode *vertex_tree;
    struct vdsState vdss = VDS_STATE_INIT_ZERO;
    struct bot_fold_data fold_data;

    BU_CK_LIST_HEAD(vhead);
    RT_CK_DB_INTERNAL(ip);
    struct rt_bot_internal *bot = (struct rt_bot_internal *)ip->idb_ptr;
    RT_BOT_CK_MAGIC(bot);

    vertex_tree = build_vertex_tree(&vdss, bot);

    fold_data.root = vertex_tree;
    fold_data.point_spacing = bvs_view_avg_sample_spacing(v);
    if (v->lod.point_scale > SMALL_FASTF)
	fold_data.point_spacing /= v->lod.point_scale;
    bg_trimesh_aabb(&min, &max, bot->faces, bot->num_faces, (const point_t *)bot->vertices, bot->num_vertices);
    d1 = max[0] - min[0];
    d2 = max[1] - min[1];
    d3 = max[2] - min[2];
    fold_data.dmin = d1;
    if (d2 < fold_data.dmin) fold_data.dmin = d2;
    if (d3 < fold_data.dmin) fold_data.dmin = d3;
    fold_data.dmax = d1;
    if (d2 > fold_data.dmax) fold_data.dmax = d2;
    if (d3 > fold_data.dmax) fold_data.dmax = d3;

    vdsAdjustTreeTopDown(vertex_tree, should_fold, (void *)&fold_data);
    struct node_data nd;
    nd.vhead = vhead;
    nd.vlfree = vlfree;
    vdsRenderTree(vertex_tree, plot_node, NULL, (void *)&nd);
    vdsFreeTree(vertex_tree);

    return 0;
}

/* TODO - duplicated from brep_debug.cpp - probably should refactor into proper
 * internal API (maybe even libbn, if that makes sense) ... */
#define BOT_BBOX_ARB_FACE(valp, a, b, c, d)             \
    BG_ADD_VLIST(vlfree, vhead, valp[a], BG_VLIST_LINE_MOVE);   \
    BG_ADD_VLIST(vlfree, vhead, valp[b], BG_VLIST_LINE_DRAW);   \
    BG_ADD_VLIST(vlfree, vhead, valp[c], BG_VLIST_LINE_DRAW);   \
    BG_ADD_VLIST(vlfree, vhead, valp[d], BG_VLIST_LINE_DRAW);

#define BOT_BB_PLOT_VLIST(_min, _max) {             \
    fastf_t pt[8][3];                       \
    VSET(pt[0], _max[X], _min[Y], _min[Z]); \
    VSET(pt[1], _max[X], _max[Y], _min[Z]); \
    VSET(pt[2], _max[X], _max[Y], _max[Z]); \
    VSET(pt[3], _max[X], _min[Y], _max[Z]); \
    VSET(pt[4], _min[X], _min[Y], _min[Z]); \
    VSET(pt[5], _min[X], _max[Y], _min[Z]); \
    VSET(pt[6], _min[X], _max[Y], _max[Z]); \
    VSET(pt[7], _min[X], _min[Y], _max[Z]); \
    BOT_BBOX_ARB_FACE(pt, 0, 1, 2, 3);      \
    BOT_BBOX_ARB_FACE(pt, 4, 0, 3, 7);      \
    BOT_BBOX_ARB_FACE(pt, 5, 4, 7, 6);      \
    BOT_BBOX_ARB_FACE(pt, 1, 5, 6, 2);      \
}

// TODO - while this routine makes the vlists per the standard librt API, BoTs
// are a case where we probably should be passing the data directly to the
// drawing routines as face and vert arrays for the hot drawing paths WITHOUT
// making the vlist copies... this duplication results in massive additional
// memory usage for large BoTs.
extern "C" int
rt_bot_plot(struct bu_list *vhead, struct rt_db_internal *ip,
	const struct bg_tess_tol *ttol, const struct bn_tol *tol,
	const struct bview *info)
{
    struct bvs_view_info snapshot;
    rt_plot_view_info(&snapshot, info);
    return rt_bot_plot_vlist(vhead, &rt_vlfree, ip, ttol, tol, &snapshot);
}


static bool
bot_face_valid(const struct rt_bot_internal *bot, size_t face)
{
    for (size_t j = 0; j < 3; j++) {
	const int index = bot->faces[face * 3 + j];
	if (index < 0 || (size_t)index >= bot->num_vertices)
	    return false;
    }
    return true;
}


int
rt_bot_plot_vlist(struct bu_list *vhead, struct bu_list *vlfree,
	struct rt_db_internal *ip, const struct bg_tess_tol *UNUSED(ttol),
	const struct bn_tol *UNUSED(tol), const struct bvs_view_info *info)
{
    struct rt_bot_internal *bot_ip;
    size_t i;

    BU_CK_LIST_HEAD(vhead);
    RT_CK_DB_INTERNAL(ip);
    bot_ip = (struct rt_bot_internal *)ip->idb_ptr;
    RT_BOT_CK_MAGIC(bot_ip);

    if (bot_ip->num_vertices <= 0 || !bot_ip->vertices || bot_ip->num_faces <= 0 || !bot_ip->faces)
	return 0;

    const size_t threshold = bvs_view_lod_bot_threshold(info);
    if (!threshold || threshold > bot_ip->num_faces) {
	for (i = 0; i < bot_ip->num_faces; i++) {
	    if (!bot_face_valid(bot_ip, i))
		continue;

	    BG_ADD_VLIST(vlfree, vhead, &bot_ip->vertices[(size_t)bot_ip->faces[i*3+0]*3], BG_VLIST_LINE_MOVE);
	    BG_ADD_VLIST(vlfree, vhead, &bot_ip->vertices[(size_t)bot_ip->faces[i*3+1]*3], BG_VLIST_LINE_DRAW);
	    BG_ADD_VLIST(vlfree, vhead, &bot_ip->vertices[(size_t)bot_ip->faces[i*3+2]*3], BG_VLIST_LINE_DRAW);
	    BG_ADD_VLIST(vlfree, vhead, &bot_ip->vertices[(size_t)bot_ip->faces[i*3+0]*3], BG_VLIST_LINE_DRAW);
	}
    } else {
	/* too big - just draw the bbox */
	point_t min, max;
	bg_trimesh_aabb(&min, &max, bot_ip->faces, bot_ip->num_faces, (const point_t *)bot_ip->vertices, bot_ip->num_vertices);
	BOT_BB_PLOT_VLIST(min, max);
    }

    return 0;
}


extern "C" int
rt_bot_has_uvs(const struct rt_bot_internal *bot)
{
    if (!bot || !(bot->bot_flags & RT_BOT_HAS_TEXTURE_UVS) || !bot->uvs ||
	!bot->face_uvs || !bot->num_faces || bot->num_face_uvs != bot->num_faces)
	return 0;

    for (size_t i = 0; i < bot->num_faces * 3; i++) {
	int uv = bot->face_uvs[i];
	if (uv < 0 || (size_t)uv >= bot->num_uvs)
	    return 0;
	const fastf_t *coord = &bot->uvs[(size_t)uv * 3];
	if (!std::isfinite(coord[0]) || !std::isfinite(coord[1]))
	    return 0;
    }
    return 1;
}

/* Keep the winding, normal and texture slots together when reversing
 * clockwise triangles. A missing corner normal uses the face normal. */
struct bot_display_face {
    size_t corners[3];
    const fastf_t *vertices[3];
    const fastf_t *normals[3];
    vect_t normal;
    bool has_normals;
};


static void
bot_display_face_init(bot_display_face &face, const struct rt_bot_internal *bot, size_t i)
{
    face.has_normals = (bot->bot_flags & RT_BOT_HAS_SURFACE_NORMALS) &&
	(bot->bot_flags & RT_BOT_USE_NORMALS) && bot->normals && bot->face_normals
	&& i < bot->num_face_normals;
    const bool clockwise = bot->orientation == RT_BOT_CW;
    const size_t corners[3] = {0, clockwise ? 2u : 1u, clockwise ? 1u : 2u};
    for (size_t j = 0; j < 3; j++) {
	const size_t corner = i * 3 + corners[j];
	face.corners[j] = corner;
	face.vertices[j] = &bot->vertices[(size_t)bot->faces[corner] * 3];
	const int n = face.has_normals ? bot->face_normals[corner] : -1;
	face.normals[j] = n >= 0 && (size_t)n < bot->num_normals ?
	    &bot->normals[(size_t)n * 3] : face.normal;
    }
    vect_t ab, ac;
    VSUB2(ab, face.vertices[0], face.vertices[1]);
    VSUB2(ac, face.vertices[0], face.vertices[2]);
    VCROSS(face.normal, ab, ac);
    VUNITIZE(face.normal);
}


int
rt_bot_indexed_face_set(struct rt_primitive_indexed_face_set *mesh,
	struct rt_db_internal *ip, const struct bg_tess_tol *UNUSED(ttol),
	const struct bn_tol *UNUSED(tol), const struct rt_draw_cancel *cancel)
{
    const struct rt_bot_internal *bot = (const struct rt_bot_internal *)ip->idb_ptr;
    RT_BOT_CK_MAGIC(bot);
    if (!bot->vertices || !bot->faces || bot->num_vertices > INT_MAX ||
	bot->num_faces > SIZE_MAX / (3 * sizeof(vect_t)))
	return BRLCAD_ERROR;

    size_t valid = 0;
    for (size_t i = 0; i < bot->num_faces; i++)
	if (bot_face_valid(bot, i))
	    valid++;
    if (!valid)
	return BRLCAD_ERROR;

    mesh->point_count = bot->num_vertices;
    mesh->points = (point_t *)bu_calloc(mesh->point_count, sizeof(point_t), "BoT vertices");
    mesh->indices = (int *)bu_calloc(valid * 4, sizeof(int), "BoT indices");
    mesh->normals = (vect_t *)bu_calloc(valid * 3, sizeof(vect_t), "BoT corner normals");
    for (size_t i = 0; i < bot->num_vertices; i++)
	VMOVE(mesh->points[i], &bot->vertices[i * 3]);

    for (size_t i = 0; i < bot->num_faces; i++) {
	if (rt_draw_cancelled(cancel))
	    return BRLCAD_ERROR;
	if (!bot_face_valid(bot, i))
	    continue;
	bot_display_face face;
	bot_display_face_init(face, bot, i);
	for (size_t j = 0; j < 3; j++) {
	    mesh->indices[mesh->index_count++] = bot->faces[face.corners[j]];
	    VMOVE(mesh->normals[mesh->normal_count], face.normals[j]);
	    mesh->normal_count++;
	}
	mesh->indices[mesh->index_count++] = -1;
    }
    return BRLCAD_OK;
}


int
rt_bot_plot_poly_vlist(struct bu_list *vhead, struct bu_list *vlfree,
	struct rt_db_internal *ip, const struct bg_tess_tol *UNUSED(ttol),
	const struct bn_tol *UNUSED(tol), int *have_uvs)
{
    BU_CK_LIST_HEAD(vhead);
    RT_CK_DB_INTERNAL(ip);
    struct rt_bot_internal *bot_ip = (struct rt_bot_internal *)ip->idb_ptr;
    RT_BOT_CK_MAGIC(bot_ip);

    if (!bot_ip->num_vertices || !bot_ip->vertices || !bot_ip->num_faces || !bot_ip->faces)
	return 0;

    const bool texture = have_uvs && rt_bot_has_uvs(bot_ip);
    for (size_t i = 0; i < bot_ip->num_faces; i++) {
	if (!bot_face_valid(bot_ip, i))
	    continue;
	bot_display_face face;
	bot_display_face_init(face, bot_ip, i);
	BG_ADD_VLIST(vlfree, vhead, face.normal, BG_VLIST_TRI_START);

	for (size_t j = 0; j < 3; j++) {
	    const size_t corner = face.corners[j];
	    if (face.has_normals)
		BG_ADD_VLIST(vlfree, vhead, face.normals[j], BG_VLIST_TRI_VERTNORM);
	    if (texture) {
		*have_uvs = 1;
		const fastf_t *uv = &bot_ip->uvs[(size_t)bot_ip->face_uvs[corner] * 3];
		point_t coord = {uv[0], uv[1], 0};
		BG_ADD_VLIST(vlfree, vhead, coord, BG_VLIST_TRI_UV);
	    }
	    int cmd = (j == 0) ? BG_VLIST_TRI_MOVE : BG_VLIST_TRI_DRAW;
	    BG_ADD_VLIST(vlfree, vhead, face.vertices[j], cmd);
	}
	BG_ADD_VLIST(vlfree, vhead, face.vertices[0], BG_VLIST_TRI_END);
    }

    return 0;
}

extern "C" int
rt_bot_plot_poly(struct bu_list *vhead, struct rt_db_internal *ip,
	const struct bg_tess_tol *ttol, const struct bn_tol *tol)
{
    return rt_bot_plot_poly_vlist(vhead, &rt_vlfree, ip, ttol, tol, NULL);
}

extern "C" int
rt_bot_plot_poly_uv(struct bu_list *vhead, struct rt_db_internal *ip)
{
    int have_uvs = 0;
    rt_bot_plot_poly_vlist(vhead, &rt_vlfree, ip, NULL, NULL, &have_uvs);
    return have_uvs;
}



/** @} */


// Local Variables:
// tab-width: 8
// mode: C++
// c-basic-offset: 4
// indent-tabs-mode: t
// c-file-style: "stroustrup"
// End:
// ex: shiftwidth=4 tabstop=8 cino=N-s
