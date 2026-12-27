/*                   C O E X I S T . C P P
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

#include "common.h"

#include "bvs.h"
#include "bv.h"

/* Reverse the C include order and exercise both libraries from C++. */
extern "C" int
check_views(struct bview *classic, struct bvs_view *view)
{
    const fastf_t initial = classic->gv_scale;
    const fastf_t scale = initial * 2.0;
    if (!bvs_view_scale_set(view, scale) || !EQUAL(classic->gv_scale, initial))
	return 1;

    bv_update(classic);
    return EQUAL(bvs_view_scale_get(view), scale) ? 0 : 1;
}

/*
 * Local Variables:
 * mode: C++
 * tab-width: 8
 * indent-tabs-mode: t
 * c-file-style: "stroustrup"
 * End:
 * ex: shiftwidth=4 tabstop=8
 */
