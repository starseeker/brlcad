/*                    G E D _ D R A W _ T R E E . C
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
/** @file libged/ged_draw_tree.c
 *
 * Draw-tree mutation and group path management.
 */

#include "common.h"

#include <stdlib.h>
#include <string.h>

#include "bu/color.h"
#include "bu/hash.h"
#include "bu/malloc.h"
#include "bu/str.h"
#include "bg/clip.h"

#include "ged.h"
#include "ged/draw.h"
#include "./ged_draw_private.h"
#include "./ged_private.h"


static void
_sg_erase_all_names(struct ged *gedp, const char *name)
{
    ged_draw_overlay_erase_name(gedp, name);
    (void)ged_draw_source_erase_groups_by_name_at_root(gedp, name);
}


static int
_sg_bounding_sph(struct ged *gedp, vect_t *min, vect_t *max, int pflag)
{
    return ged_draw_source_root_subtree_bounds(gedp, min, max, pflag);
}


void
ged_draw_erase_name(struct ged *gedp, const char *name)
{
    if (!gedp || !name)
	return;
    _sg_erase_all_names(gedp, name);
}


int
ged_draw_bounds(struct ged *gedp, vect_t *min, vect_t *max, int pflag)
{
    if (!gedp || !min || !max)
	return 1;
    return _sg_bounding_sph(gedp, min, max, pflag);
}


void
ged_draw_clear(struct ged *gedp)
{
    if (!gedp)
	return;

    (void)ged_draw_source_root_clear_all_scope_children(gedp);
    ged_draw_registry_free(gedp);

    gedp->i->ged_gdp->gd_draw_rev = 0;

    struct ged_drawable *gdp = gedp->i->ged_gdp;
    gdp->gd_highlight_token = 0;
    gdp->gd_highlight_scene_rev = 0;
    gdp->gd_highlight_rev++;
}


int
ged_draw_clear_view(struct ged *gedp, struct ged_view_context *view_ctx)
{
    if (!gedp)
	return 0;

    return ged_draw_source_clear_db_groups_in_scope(gedp, view_ctx);
}


int
ged_draw_has_groups(struct ged *gedp)
{
    if (!gedp || !gedp->i || !gedp->i->ged_gdp)
	return 0;

    return ged_draw_source_root_has_groups(gedp);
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
