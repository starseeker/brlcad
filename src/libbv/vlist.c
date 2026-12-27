/*                        V L I S T . C
 * BRL-CAD
 *
 * Copyright (c) 2004-2026 United States Government as represented by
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

#include "bu/str.h"
#include "bv/vlist.h"
#include "bv/util.h"

/* Keep the classic entry points and scene conversion in libbv. */

size_t
bv_vlist_cmd_cnt(struct bv_vlist *vlist)
{
    return bg_vlist_cmd_cnt(vlist);
}

int
bv_vlist_bbox(struct bu_list *vlistp, point_t *bmin, point_t *bmax, size_t *length, int *dispmode)
{
    return bg_vlist_bbox(vlistp, bmin, bmax, length, dispmode);
}

void
bv_vlist_3string(struct bu_list *vhead, struct bu_list *free_hd, const char *string, const point_t origin, const mat_t rot, double scale)
{
    bg_vlist_3string(vhead, free_hd, string, origin, rot, scale);
}

void
bv_vlist_2string(struct bu_list *vhead, struct bu_list *free_hd, const char *string, double x, double y, double scale, double theta)
{
    bg_vlist_2string(vhead, free_hd, string, x, y, scale, theta);
}

const char *
bv_vlist_get_cmd_description(int cmd)
{
    return bg_vlist_get_cmd_description(cmd);
}

size_t
bv_ck_vlist(const struct bu_list *vhead)
{
    return bg_ck_vlist(vhead);
}

void
bv_vlist_copy(struct bu_list *vlists, struct bu_list *dest, const struct bu_list *src)
{
    bg_vlist_copy(vlists, dest, src);
}

void
bv_vlist_export(struct bu_vls *vls, struct bu_list *hp, const char *name)
{
    bg_vlist_export(vls, hp, name);
}

void
bv_vlist_import(struct bu_list *vlists, struct bu_list *hp, struct bu_vls *namevls, const unsigned char *buf)
{
    bg_vlist_import(vlists, hp, namevls, buf);
}

void
bv_vlist_cleanup(struct bu_list *hd)
{
    bg_vlist_cleanup(hd);
}

struct bv_vlblock *
bv_vlblock_init(struct bu_list *free_vlist_hd, int max_ent)
{
    return bg_vlblock_init(free_vlist_hd, max_ent);
}

void
bv_vlblock_free(struct bv_vlblock *vbp)
{
    bg_vlblock_free(vbp);
}

struct bu_list *
bv_vlblock_find(struct bv_vlblock *vbp, int r, int g, int b)
{
    return bg_vlblock_find(vbp, r, g, b);
}

void
bv_vlist_rpp(struct bu_list *vlists, struct bu_list *hd, const point_t minn, const point_t maxx)
{
    bg_vlist_rpp(vlists, hd, minn, maxx);
}

void
bv_plot_vlblock(FILE *fp, const struct bv_vlblock *vbp)
{
    bg_plot_vlblock(fp, vbp);
}

void
bv_vlist_to_uplot(FILE *fp, const struct bu_list *vhead)
{
    bg_vlist_to_uplot(fp, vhead);
}

#define GET_BV_SCENE_OBJ(p, fp) { \
    if (BU_LIST_IS_EMPTY(fp)) { \
	BU_ALLOC((p), struct bv_scene_obj); \
    } else { \
	p = BU_LIST_NEXT(bv_scene_obj, fp); \
	BU_LIST_DEQUEUE(&((p)->l)); \
    } \
    bu_vls_init(&(p)->s_name); \
    (p)->s_path = NULL; \
    BU_LIST_INIT( &((p)->s_vlist) ); }

#define FREE_BV_SCENE_OBJ(p, fp, vlf) { \
    BU_LIST_APPEND(fp, &((p)->l)); \
    BV_FREE_VLIST(vlf, &((p)->s_vlist)); }

void
bv_vlblock_to_objs(struct bu_ptbl *out, const char *name_root, struct bv_vlblock *vbp, struct bview *v, struct bv_scene_obj *f, struct bu_list *vlfree)
{
    if (!out || !vbp || !f)
	return;

    // Before we create new objects, check that the proposed names are
    // not already used.  If they are, we first remove the old versions
    struct bu_ptbl oobjs = BU_PTBL_INIT_ZERO;
    for (size_t i = 0; i < vbp->nused; i++) {
	if (!BU_LIST_IS_EMPTY(&(vbp->head[i]))) {
	    struct bu_vls cname = BU_VLS_INIT_ZERO;
	    bu_vls_sprintf(&cname, "%sobj%zd", name_root, i);
	    for (size_t j = 0; j < BU_PTBL_LEN(out); j++) {
		struct bv_scene_obj *s = (struct bv_scene_obj *)BU_PTBL_GET(out, j);
		if (BU_STR_EQUAL(bu_vls_cstr(&cname), bu_vls_cstr(&s->s_name))) {
		    bu_ptbl_ins_unique(&oobjs, (long *)s);
		}
	    }
	}
    }
    for (size_t i = 0; i < BU_PTBL_LEN(&oobjs); i++) {
	struct bv_scene_obj *s = (struct bv_scene_obj *)BU_PTBL_GET(&oobjs, i);
	bu_ptbl_rm(out, (long *)s);
	FREE_BV_SCENE_OBJ(s, &f->l, vlfree);
    }
    for (size_t i = 0; i < vbp->nused; i++) {
	if (!BU_LIST_IS_EMPTY(&(vbp->head[i]))) {
	    struct bv_scene_obj *s;
	    GET_BV_SCENE_OBJ(s, &f->l);
	    s->s_type_flags = BV_VIEWONLY;
	    s->s_v = v;
	    bu_vls_sprintf(&s->s_name, "%sobj%zd", name_root, i);
	    struct bv_vlist *bvl = (struct bv_vlist *)&vbp->head[i];
	    long int rgb = vbp->rgb[i];
	    s->s_vlen = bv_vlist_cmd_cnt(bvl);
	    BU_LIST_APPEND_LIST(&(s->s_vlist), &(bvl->l));
	    BU_LIST_INIT(&(bvl->l));
	    s->s_color[0] = (rgb>>16);
	    s->s_color[1] = (rgb>>8);
	    s->s_color[2] = (rgb) & 0xFF;
	    bu_ptbl_ins(out, (long *)s);
	}
    }
}

struct bv_scene_obj *
bv_vlblock_obj(struct bv_vlblock *vbp, struct bview *v, const char *name)
{
    if (!vbp || !v)
	return NULL;

    struct bv_scene_obj *s = bv_find_obj(v, name);
    if (s) {
	bv_obj_reset(s);
    } else {
	s = bv_obj_get(v, BV_VIEW_OBJS);
    }

    for (size_t i = 0; i < vbp->nused; i++) {
	if (!BU_LIST_IS_EMPTY(&(vbp->head[i]))) {
	    struct bv_scene_obj *sc = bv_obj_get_child(s);
	    struct bv_vlist *bvl = (struct bv_vlist *)&vbp->head[i];
	    long int rgb = vbp->rgb[i];
	    sc->s_vlen = bv_vlist_cmd_cnt(bvl);
	    BU_LIST_APPEND_LIST(&(sc->s_vlist), &(bvl->l));
	    BU_LIST_INIT(&(bvl->l));
	    sc->s_color[0] = (rgb>>16);
	    sc->s_color[1] = (rgb>>8);
	    sc->s_color[2] = (rgb) & 0xFF;
	    bu_vls_sprintf(&sc->s_name, "%s_%d_%d_%d", name, V3ARGS(sc->s_color));
	}
    }

    return s;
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
