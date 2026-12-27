/*                        V L I S T . H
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
/** @file bv/vlist.h
 * Classic view interfaces for geometry lists. Keep one underlying type
 * for callers using either struct tags or BU_LIST traversal macros.
 */

#ifndef BV_VLIST_H
#define BV_VLIST_H

#include "bg/vlist.h"
#include "bv/defines.h"

__BEGIN_DECLS

#define bv_vlist bg_vlist
#define bv_vlblock bg_vlblock
#define BV_VLIST_CHUNK BG_VLIST_CHUNK
#define BV_VLIST_NULL BG_VLIST_NULL
#define BV_CK_VLIST BG_CK_VLIST
#define BV_VLIST_LINE_MOVE BG_VLIST_LINE_MOVE
#define BV_VLIST_LINE_DRAW BG_VLIST_LINE_DRAW
#define BV_VLIST_POLY_START BG_VLIST_POLY_START
#define BV_VLIST_POLY_MOVE BG_VLIST_POLY_MOVE
#define BV_VLIST_POLY_DRAW BG_VLIST_POLY_DRAW
#define BV_VLIST_POLY_END BG_VLIST_POLY_END
#define BV_VLIST_POLY_VERTNORM BG_VLIST_POLY_VERTNORM
#define BV_VLIST_TRI_START BG_VLIST_TRI_START
#define BV_VLIST_TRI_MOVE BG_VLIST_TRI_MOVE
#define BV_VLIST_TRI_DRAW BG_VLIST_TRI_DRAW
#define BV_VLIST_TRI_END BG_VLIST_TRI_END
#define BV_VLIST_TRI_VERTNORM BG_VLIST_TRI_VERTNORM
#define BV_VLIST_POINT_DRAW BG_VLIST_POINT_DRAW
#define BV_VLIST_POINT_SIZE BG_VLIST_POINT_SIZE
#define BV_VLIST_LINE_WIDTH BG_VLIST_LINE_WIDTH
#define BV_VLIST_DISPLAY_MAT BG_VLIST_DISPLAY_MAT
#define BV_VLIST_MODEL_MAT BG_VLIST_MODEL_MAT
#define BV_VLIST_TRI_UV BG_VLIST_TRI_UV
#define BV_VLIST_CMD_MAX BG_VLIST_CMD_MAX
#define BV_GET_VLIST BG_GET_VLIST
#define BV_FREE_VLIST BG_FREE_VLIST
#define BV_ADD_VLIST BG_ADD_VLIST
#define BV_VLIST_SET_DISP_MAT BG_VLIST_SET_DISP_MAT
#define BV_VLIST_SET_MODEL_MAT BG_VLIST_SET_MODEL_MAT
#define BV_VLIST_SET_POINT_SIZE BG_VLIST_SET_POINT_SIZE
#define BV_VLIST_SET_LINE_WIDTH BG_VLIST_SET_LINE_WIDTH
#define BV_CK_VLBLOCK BG_CK_VLBLOCK

BV_EXPORT extern size_t bv_vlist_cmd_cnt(struct bv_vlist *vlist);
BV_EXPORT extern int bv_vlist_bbox(struct bu_list *vlistp, point_t *bmin, point_t *bmax, size_t *length, int *dispmode);

/**
 * Convert a string to a vlist.
 *
 * 'scale' is the width, in mm, of one character.
 *
 * @param vhead   vhead
 * @param free_hd source of free vlists
 * @param string  string of chars to be plotted
 * @param origin  lower left corner of 1st char
 * @param rot	  Transform matrix (WARNING: may xlate)
 * @param scale   scale factor to change 1x1 char sz
 *
 */
BV_EXPORT extern void bv_vlist_3string(struct bu_list *vhead,
				       struct bu_list *free_hd,
				       const char *string,
				       const point_t origin,
				       const mat_t rot,
				       double scale);

/**
 * Convert string to vlist in 2D
 *
 * A simpler interface, for those cases where the text lies in the X-Y
 * plane.
 *
 * @param vhead		vhead
 * @param free_hd	source of free vlists
 * @param string	string of chars to be plotted
 * @param x		lower left corner of 1st char
 * @param y		lower left corner of 1st char
 * @param scale		scale factor to change 1x1 char sz
 * @param theta 	degrees ccw from X-axis
 *
 */
BV_EXPORT extern void bv_vlist_2string(struct bu_list *vhead,
				       struct bu_list *free_hd,
				       const char *string,
				       double x,
				       double y,
				       double scale,
				       double theta);

/**
 * Return a borrowed, static description of the command.
 */
BV_EXPORT extern const char *bv_vlist_get_cmd_description(int cmd);

/**
 * Validate a bv_vlist chain for having reasonable values inside.
 * Calls bu_bomb() if not.
 *
 * Returns -
 * npts Number of point/command sets in use.
 */
BV_EXPORT extern size_t bv_ck_vlist(const struct bu_list *vhead);


/**
 * Duplicate the contents of a vlist.  Note that the copy may be more
 * densely packed than the source.
 */
BV_EXPORT extern void bv_vlist_copy(struct bu_list *vlists,
				    struct bu_list *dest,
				    const struct bu_list *src);


/**
 * Convert a vlist chain into a blob of network-independent binary,
 * for transmission to another machine.
 *
 * The result is stored in a vls string, so that both the address and
 * length are available conveniently.
 */
BV_EXPORT extern void bv_vlist_export(struct bu_vls *vls,
				      struct bu_list *hp,
				      const char *name);


/**
 * Convert a blob of network-independent binary prepared by
 * vls_vlist() and received from another machine, into a vlist chain.
 */
BV_EXPORT extern void bv_vlist_import(struct bu_list *vlists,
				      struct bu_list *hp,
				      struct bu_vls *namevls,
				      const unsigned char *buf);

BV_EXPORT extern void bv_vlist_cleanup(struct bu_list *hd);

BV_EXPORT extern struct bv_vlblock *bv_vlblock_init(struct bu_list *free_vlist_hd, /* where to get/put free vlists */
						    int max_ent);

BV_EXPORT extern void bv_vlblock_free(struct bv_vlblock *vbp);

BV_EXPORT extern struct bu_list *bv_vlblock_find(struct bv_vlblock *vbp,
						 int r,
						 int g,
						 int b);


BV_EXPORT void bv_vlist_rpp(struct bu_list *vlists, struct bu_list *hd, const point_t minn, const point_t maxx);

/**
 * Output a bv_vlblock object in extended UNIX-plot format, including
 * color.
 */
BV_EXPORT extern void bv_plot_vlblock(FILE *fp,
				      const struct bv_vlblock *vbp);

BV_EXPORT extern void bv_vlblock_to_objs(struct bu_ptbl *out,
                                     const char *name_root,
				     struct bv_vlblock *vbp,
				     struct bview *v,
				     struct bv_scene_obj *f,
				     struct bu_list *vlfree);


BV_EXPORT extern struct bv_scene_obj *
bv_vlblock_obj(struct bv_vlblock *vbp, struct bview *v, const char *name);

/**
 * Output a vlist as an extended 3-D floating point UNIX-Plot file.
 * You provide the file.  Uses libplot3 routines to create the
 * UNIX-Plot output.
 */
BV_EXPORT extern void bv_vlist_to_uplot(FILE *fp,
					const struct bu_list *vhead);

__END_DECLS

#endif  /* BV_VLIST_H */

/*
 * Local Variables:
 * mode: C
 * tab-width: 8
 * indent-tabs-mode: t
 * c-file-style: "stroustrup"
 * End:
 * ex: shiftwidth=4 tabstop=8
 */
