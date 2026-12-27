/*                  V I E W . C
 * BRL-CAD
 *
 * Copyright (c) 2008-2026 United States Government as represented by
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
/** @file rt/view.c
 *
 * Information routines to support adaptive plotting.
 *
 */

#include "common.h"

#include "bv.h"
#include "primitives/draw_private.h"

void
rt_plot_view_info(struct bvs_view_info *info, const struct bview *v)
{
    bvs_view_info_init(info);
    if (!v)
	return;

    info->width = v->gv_width;
    info->height = v->gv_height;
    info->size = v->gv_size;
    if (v->gv_s) {
	info->lod.point_scale = v->gv_s->point_scale;
	info->lod.curve_scale = v->gv_s->curve_scale;
	info->lod.bot_threshold = v->gv_s->bot_threshold;
    }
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
