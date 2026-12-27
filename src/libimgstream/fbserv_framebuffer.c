/*              F B S E R V _ F R A M E B U F F E R . C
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
/** @file libimgstream/fbserv_framebuffer.c */

#include "common.h"

#include <limits.h>

#include "imgstream/fb_compat.h"
#include "imgstream/fbserv.h"


static int
imgstream_backend_info(void *ctx, struct imgstream_fbserv_fb_info *info)
{
    imgstream_fb_t *fb = (imgstream_fb_t *)ctx;
    if (!fb || !info)
	return -1;
    size_t width = imgstream_fb_width(fb);
    size_t height = imgstream_fb_height(fb);
    if (width > INT_MAX || height > INT_MAX)
	return -1;
    info->max_width = info->width = (int)width;
    info->max_height = info->height = (int)height;
    return 0;
}

static int imgstream_backend_clear(void *ctx, const unsigned char rgb[3]) { return imgstream_fb_clear((imgstream_fb_t *)ctx, rgb); }
static ssize_t imgstream_backend_read(void *ctx, int x, int y, unsigned char *rgb, size_t count) { return imgstream_fb_read((imgstream_fb_t *)ctx, x, y, rgb, count); }
static ssize_t imgstream_backend_write(void *ctx, int x, int y, const unsigned char *rgb, size_t count) { return imgstream_fb_write((imgstream_fb_t *)ctx, x, y, rgb, count); }
static int imgstream_backend_readrect(void *ctx, int x, int y, int width, int height, unsigned char *rgb) { return imgstream_fb_readrect((imgstream_fb_t *)ctx, x, y, width, height, rgb); }
static int imgstream_backend_writerect(void *ctx, int x, int y, int width, int height, const unsigned char *rgb) { return imgstream_fb_writerect((imgstream_fb_t *)ctx, x, y, width, height, rgb); }
static int imgstream_backend_bwreadrect(void *ctx, int x, int y, int width, int height, unsigned char *bw) { return imgstream_fb_bwreadrect((imgstream_fb_t *)ctx, x, y, width, height, bw); }
static int imgstream_backend_bwwriterect(void *ctx, int x, int y, int width, int height, const unsigned char *bw) { return imgstream_fb_bwwriterect((imgstream_fb_t *)ctx, x, y, width, height, bw); }
static int imgstream_backend_cursor(void *ctx, int mode, int x, int y) { return imgstream_fb_cursor((imgstream_fb_t *)ctx, mode, x, y); }
static int imgstream_backend_getcursor(void *ctx, int *mode, int *x, int *y) { return imgstream_fb_getcursor((imgstream_fb_t *)ctx, mode, x, y); }
static int imgstream_backend_setcursor(void *ctx, const unsigned char *bits, int xbits, int ybits, int xorig, int yorig) { return imgstream_fb_setcursor((imgstream_fb_t *)ctx, bits, xbits, ybits, xorig, yorig); }
static int imgstream_backend_scursor(void *ctx, int mode, int x, int y) { return imgstream_fb_scursor((imgstream_fb_t *)ctx, mode, x, y); }
static int imgstream_backend_window(void *ctx, int xcenter, int ycenter) { return imgstream_fb_window((imgstream_fb_t *)ctx, xcenter, ycenter); }
static int imgstream_backend_zoom(void *ctx, int xzoom, int yzoom) { return imgstream_fb_zoom((imgstream_fb_t *)ctx, xzoom, yzoom); }
static int imgstream_backend_view(void *ctx, int xcenter, int ycenter, int xzoom, int yzoom) { return imgstream_fb_view((imgstream_fb_t *)ctx, xcenter, ycenter, xzoom, yzoom); }
static int imgstream_backend_getview(void *ctx, int *xcenter, int *ycenter, int *xzoom, int *yzoom) { return imgstream_fb_getview((imgstream_fb_t *)ctx, xcenter, ycenter, xzoom, yzoom); }

static int
imgstream_backend_rmap(void *ctx, struct imgstream_fbserv_colormap *cmap)
{
    struct imgstream_fb_colormap map;
    int ret = imgstream_fb_rmap((imgstream_fb_t *)ctx, &map);
    if (ret != 0 || !cmap)
	return ret;
    for (int i = 0; i < 256; i++) {
	cmap->red[i] = map.red[i];
	cmap->green[i] = map.green[i];
	cmap->blue[i] = map.blue[i];
    }
    return 0;
}

static int
imgstream_backend_wmap(void *ctx, const struct imgstream_fbserv_colormap *cmap)
{
    if (!cmap)
	return imgstream_fb_wmap((imgstream_fb_t *)ctx, NULL);
    struct imgstream_fb_colormap map;
    for (int i = 0; i < 256; i++) {
	map.red[i] = cmap->red[i];
	map.green[i] = cmap->green[i];
	map.blue[i] = cmap->blue[i];
    }
    return imgstream_fb_wmap((imgstream_fb_t *)ctx, &map);
}

static int imgstream_backend_flush(void *ctx) { return imgstream_fb_flush((imgstream_fb_t *)ctx); }
static int imgstream_backend_poll(void *ctx) { return imgstream_fb_poll((imgstream_fb_t *)ctx); }
static int imgstream_backend_help(void *UNUSED(ctx)) { return 0; }

static const struct imgstream_fbserv_fb_ops imgstream_backend_ops = {
    imgstream_backend_info,
    imgstream_backend_clear,
    imgstream_backend_read,
    imgstream_backend_write,
    imgstream_backend_readrect,
    imgstream_backend_writerect,
    imgstream_backend_bwreadrect,
    imgstream_backend_bwwriterect,
    imgstream_backend_cursor,
    imgstream_backend_getcursor,
    imgstream_backend_setcursor,
    imgstream_backend_scursor,
    imgstream_backend_window,
    imgstream_backend_zoom,
    imgstream_backend_view,
    imgstream_backend_getview,
    imgstream_backend_rmap,
    imgstream_backend_wmap,
    imgstream_backend_flush,
    imgstream_backend_poll,
    imgstream_backend_help
};


int
imgstream_fbserv_set_framebuffer(struct imgstream_fbserv_obj *fbsp, imgstream_fb_t *fb)
{
    if (!fbsp)
	return BRLCAD_ERROR;
    if (!fb) {
	if (fbsp->imgstream_fbs_fb_ops == &imgstream_backend_ops)
	    imgstream_fbserv_clear_backend(fbsp);
	return BRLCAD_OK;
    }
    return imgstream_fbserv_set_backend(fbsp, &imgstream_backend_ops, fb);
}


static int
imgstream_fbserv_has_backend_op(const struct imgstream_fbserv_obj *fbsp)
{
    return fbsp && fbsp->imgstream_fbs_fb_ops && fbsp->imgstream_fbs_fb_ctx;
}


int
imgstream_fbserv_backend_op_installed(const struct imgstream_fbserv_obj *fbsp, enum imgstream_fbserv_backend_op op)
{
    const struct imgstream_fbserv_fb_ops *ops;

    if (!imgstream_fbserv_has_backend_op(fbsp))
	return 0;

    ops = fbsp->imgstream_fbs_fb_ops;
    switch (op) {
	case IMGSTREAM_FBSERV_BACKEND_OP_INFO:
	    return ops->info != NULL;
	case IMGSTREAM_FBSERV_BACKEND_OP_CLEAR:
	    return ops->clear != NULL;
	case IMGSTREAM_FBSERV_BACKEND_OP_READ:
	    return ops->read != NULL;
	case IMGSTREAM_FBSERV_BACKEND_OP_WRITE:
	    return ops->write != NULL;
	case IMGSTREAM_FBSERV_BACKEND_OP_READRECT:
	    return ops->readrect != NULL;
	case IMGSTREAM_FBSERV_BACKEND_OP_WRITERECT:
	    return ops->writerect != NULL;
	case IMGSTREAM_FBSERV_BACKEND_OP_BWREADRECT:
	    return ops->bwreadrect != NULL;
	case IMGSTREAM_FBSERV_BACKEND_OP_BWWRITERECT:
	    return ops->bwwriterect != NULL;
	case IMGSTREAM_FBSERV_BACKEND_OP_CURSOR:
	    return ops->cursor != NULL;
	case IMGSTREAM_FBSERV_BACKEND_OP_GETCURSOR:
	    return ops->getcursor != NULL;
	case IMGSTREAM_FBSERV_BACKEND_OP_SETCURSOR:
	    return ops->setcursor != NULL;
	case IMGSTREAM_FBSERV_BACKEND_OP_SCURSOR:
	    return ops->scursor != NULL;
	case IMGSTREAM_FBSERV_BACKEND_OP_WINDOW:
	    return ops->window != NULL;
	case IMGSTREAM_FBSERV_BACKEND_OP_ZOOM:
	    return ops->zoom != NULL;
	case IMGSTREAM_FBSERV_BACKEND_OP_VIEW:
	    return ops->view != NULL;
	case IMGSTREAM_FBSERV_BACKEND_OP_GETVIEW:
	    return ops->getview != NULL;
	case IMGSTREAM_FBSERV_BACKEND_OP_RMAP:
	    return ops->rmap != NULL;
	case IMGSTREAM_FBSERV_BACKEND_OP_WMAP:
	    return ops->wmap != NULL;
	case IMGSTREAM_FBSERV_BACKEND_OP_FLUSH:
	    return ops->flush != NULL;
	case IMGSTREAM_FBSERV_BACKEND_OP_POLL:
	    return ops->poll != NULL;
	case IMGSTREAM_FBSERV_BACKEND_OP_HELP:
	    return ops->help != NULL;
    }

    return 0;
}


int
imgstream_fbserv_backend_info(struct imgstream_fbserv_obj *fbsp, struct imgstream_fbserv_fb_info *info)
{
    if (imgstream_fbserv_has_backend_op(fbsp) && fbsp->imgstream_fbs_fb_ops->info)
	return fbsp->imgstream_fbs_fb_ops->info(fbsp->imgstream_fbs_fb_ctx, info);
    return IMGSTREAM_FBSERV_FRAMEBUFFER_UNHANDLED;
}


int
imgstream_fbserv_backend_clear(struct imgstream_fbserv_obj *fbsp, const unsigned char rgb[3])
{
    if (imgstream_fbserv_has_backend_op(fbsp) && fbsp->imgstream_fbs_fb_ops->clear)
	return fbsp->imgstream_fbs_fb_ops->clear(fbsp->imgstream_fbs_fb_ctx, rgb);
    return IMGSTREAM_FBSERV_FRAMEBUFFER_UNHANDLED;
}


ssize_t
imgstream_fbserv_backend_read(struct imgstream_fbserv_obj *fbsp,
	int x,
	int y,
	unsigned char *rgb,
	size_t count)
{
    if (imgstream_fbserv_has_backend_op(fbsp) && fbsp->imgstream_fbs_fb_ops->read)
	return fbsp->imgstream_fbs_fb_ops->read(fbsp->imgstream_fbs_fb_ctx, x, y, rgb, count);
    return IMGSTREAM_FBSERV_FRAMEBUFFER_UNHANDLED;
}


ssize_t
imgstream_fbserv_backend_write(struct imgstream_fbserv_obj *fbsp,
	int x,
	int y,
	const unsigned char *rgb,
	size_t count)
{
    if (imgstream_fbserv_has_backend_op(fbsp) && fbsp->imgstream_fbs_fb_ops->write)
	return fbsp->imgstream_fbs_fb_ops->write(fbsp->imgstream_fbs_fb_ctx, x, y, rgb, count);
    return IMGSTREAM_FBSERV_FRAMEBUFFER_UNHANDLED;
}


int
imgstream_fbserv_backend_readrect(struct imgstream_fbserv_obj *fbsp,
	int xmin,
	int ymin,
	int width,
	int height,
	unsigned char *rgb)
{
    if (imgstream_fbserv_has_backend_op(fbsp) && fbsp->imgstream_fbs_fb_ops->readrect)
	return fbsp->imgstream_fbs_fb_ops->readrect(fbsp->imgstream_fbs_fb_ctx, xmin, ymin,
	    width, height, rgb);
    return IMGSTREAM_FBSERV_FRAMEBUFFER_UNHANDLED;
}


int
imgstream_fbserv_backend_writerect(struct imgstream_fbserv_obj *fbsp,
	int xmin,
	int ymin,
	int width,
	int height,
	const unsigned char *rgb)
{
    if (imgstream_fbserv_has_backend_op(fbsp) && fbsp->imgstream_fbs_fb_ops->writerect)
	return fbsp->imgstream_fbs_fb_ops->writerect(fbsp->imgstream_fbs_fb_ctx, xmin, ymin,
	    width, height, rgb);
    return IMGSTREAM_FBSERV_FRAMEBUFFER_UNHANDLED;
}


int
imgstream_fbserv_backend_bwreadrect(struct imgstream_fbserv_obj *fbsp,
	int xmin,
	int ymin,
	int width,
	int height,
	unsigned char *bw)
{
    if (imgstream_fbserv_has_backend_op(fbsp) && fbsp->imgstream_fbs_fb_ops->bwreadrect)
	return fbsp->imgstream_fbs_fb_ops->bwreadrect(fbsp->imgstream_fbs_fb_ctx, xmin, ymin,
	    width, height, bw);
    return IMGSTREAM_FBSERV_FRAMEBUFFER_UNHANDLED;
}


int
imgstream_fbserv_backend_bwwriterect(struct imgstream_fbserv_obj *fbsp,
	int xmin,
	int ymin,
	int width,
	int height,
	const unsigned char *bw)
{
    if (imgstream_fbserv_has_backend_op(fbsp) && fbsp->imgstream_fbs_fb_ops->bwwriterect)
	return fbsp->imgstream_fbs_fb_ops->bwwriterect(fbsp->imgstream_fbs_fb_ctx, xmin, ymin,
	    width, height, bw);
    return IMGSTREAM_FBSERV_FRAMEBUFFER_UNHANDLED;
}


int
imgstream_fbserv_backend_cursor(struct imgstream_fbserv_obj *fbsp, int mode, int x, int y)
{
    if (imgstream_fbserv_has_backend_op(fbsp) && fbsp->imgstream_fbs_fb_ops->cursor)
	return fbsp->imgstream_fbs_fb_ops->cursor(fbsp->imgstream_fbs_fb_ctx, mode, x, y);
    return IMGSTREAM_FBSERV_FRAMEBUFFER_UNHANDLED;
}


int
imgstream_fbserv_backend_getcursor(struct imgstream_fbserv_obj *fbsp, int *mode, int *x, int *y)
{
    if (imgstream_fbserv_has_backend_op(fbsp) && fbsp->imgstream_fbs_fb_ops->getcursor)
	return fbsp->imgstream_fbs_fb_ops->getcursor(fbsp->imgstream_fbs_fb_ctx, mode, x, y);
    return IMGSTREAM_FBSERV_FRAMEBUFFER_UNHANDLED;
}


int
imgstream_fbserv_backend_setcursor(struct imgstream_fbserv_obj *fbsp,
	const unsigned char *bits,
	int xbits,
	int ybits,
	int xorig,
	int yorig)
{
    if (imgstream_fbserv_has_backend_op(fbsp) && fbsp->imgstream_fbs_fb_ops->setcursor)
	return fbsp->imgstream_fbs_fb_ops->setcursor(fbsp->imgstream_fbs_fb_ctx, bits, xbits,
	    ybits, xorig, yorig);
    return IMGSTREAM_FBSERV_FRAMEBUFFER_UNHANDLED;
}


int
imgstream_fbserv_backend_scursor(struct imgstream_fbserv_obj *fbsp, int mode, int x, int y)
{
    if (imgstream_fbserv_has_backend_op(fbsp) && fbsp->imgstream_fbs_fb_ops->scursor)
	return fbsp->imgstream_fbs_fb_ops->scursor(fbsp->imgstream_fbs_fb_ctx, mode, x, y);
    return IMGSTREAM_FBSERV_FRAMEBUFFER_UNHANDLED;
}


int
imgstream_fbserv_backend_window(struct imgstream_fbserv_obj *fbsp, int xcenter, int ycenter)
{
    if (imgstream_fbserv_has_backend_op(fbsp) && fbsp->imgstream_fbs_fb_ops->window)
	return fbsp->imgstream_fbs_fb_ops->window(fbsp->imgstream_fbs_fb_ctx, xcenter, ycenter);
    return IMGSTREAM_FBSERV_FRAMEBUFFER_UNHANDLED;
}


int
imgstream_fbserv_backend_zoom(struct imgstream_fbserv_obj *fbsp, int xzoom, int yzoom)
{
    if (imgstream_fbserv_has_backend_op(fbsp) && fbsp->imgstream_fbs_fb_ops->zoom)
	return fbsp->imgstream_fbs_fb_ops->zoom(fbsp->imgstream_fbs_fb_ctx, xzoom, yzoom);
    return IMGSTREAM_FBSERV_FRAMEBUFFER_UNHANDLED;
}


int
imgstream_fbserv_backend_view(struct imgstream_fbserv_obj *fbsp,
	int xcenter,
	int ycenter,
	int xzoom,
	int yzoom)
{
    if (imgstream_fbserv_has_backend_op(fbsp) && fbsp->imgstream_fbs_fb_ops->view)
	return fbsp->imgstream_fbs_fb_ops->view(fbsp->imgstream_fbs_fb_ctx, xcenter, ycenter,
	    xzoom, yzoom);
    return IMGSTREAM_FBSERV_FRAMEBUFFER_UNHANDLED;
}


int
imgstream_fbserv_backend_getview(struct imgstream_fbserv_obj *fbsp,
	int *xcenter,
	int *ycenter,
	int *xzoom,
	int *yzoom)
{
    if (imgstream_fbserv_has_backend_op(fbsp) && fbsp->imgstream_fbs_fb_ops->getview)
	return fbsp->imgstream_fbs_fb_ops->getview(fbsp->imgstream_fbs_fb_ctx, xcenter, ycenter,
	    xzoom, yzoom);
    return IMGSTREAM_FBSERV_FRAMEBUFFER_UNHANDLED;
}


int
imgstream_fbserv_backend_rmap(struct imgstream_fbserv_obj *fbsp, struct imgstream_fbserv_colormap *cmap)
{
    if (imgstream_fbserv_has_backend_op(fbsp) && fbsp->imgstream_fbs_fb_ops->rmap)
	return fbsp->imgstream_fbs_fb_ops->rmap(fbsp->imgstream_fbs_fb_ctx, cmap);
    return IMGSTREAM_FBSERV_FRAMEBUFFER_UNHANDLED;
}


int
imgstream_fbserv_backend_wmap(struct imgstream_fbserv_obj *fbsp,
	const struct imgstream_fbserv_colormap *cmap)
{
    if (imgstream_fbserv_has_backend_op(fbsp) && fbsp->imgstream_fbs_fb_ops->wmap)
	return fbsp->imgstream_fbs_fb_ops->wmap(fbsp->imgstream_fbs_fb_ctx, cmap);
    return IMGSTREAM_FBSERV_FRAMEBUFFER_UNHANDLED;
}


int
imgstream_fbserv_backend_flush(struct imgstream_fbserv_obj *fbsp)
{
    if (imgstream_fbserv_has_backend_op(fbsp) && fbsp->imgstream_fbs_fb_ops->flush)
	return fbsp->imgstream_fbs_fb_ops->flush(fbsp->imgstream_fbs_fb_ctx);
    return IMGSTREAM_FBSERV_FRAMEBUFFER_UNHANDLED;
}


int
imgstream_fbserv_backend_poll(struct imgstream_fbserv_obj *fbsp)
{
    if (imgstream_fbserv_has_backend_op(fbsp) && fbsp->imgstream_fbs_fb_ops->poll)
	return fbsp->imgstream_fbs_fb_ops->poll(fbsp->imgstream_fbs_fb_ctx);
    return IMGSTREAM_FBSERV_FRAMEBUFFER_UNHANDLED;
}


int
imgstream_fbserv_backend_help(struct imgstream_fbserv_obj *fbsp)
{
    if (imgstream_fbserv_has_backend_op(fbsp) && fbsp->imgstream_fbs_fb_ops->help)
	return fbsp->imgstream_fbs_fb_ops->help(fbsp->imgstream_fbs_fb_ctx);
    return IMGSTREAM_FBSERV_FRAMEBUFFER_UNHANDLED;
}


/*
 * Local Variables:
 * tab-width: 8
 * mode: C
 * indent-tabs-mode: t
 * c-file-style: "stroustrup"
 * End:
 * ex: shiftwidth=4 tabstop=8
 */
