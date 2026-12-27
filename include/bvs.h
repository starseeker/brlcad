/*                        B V S . H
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
/** @file bvs.h
 *
 * View state and navigation independent of a display manager or scene.
 * Include bvs/lod.h alone for geometry routines that only need sampling
 * parameters.  Applications can own a bvs_view directly or wrap it in a
 * bvs_context to register callbacks and associate per-owner data.
 *
 * Initialize caller storage with bvs_view_init and release its resources
 * with bvs_view_clear.  For allocated storage pair bvs_view_create with
 * bvs_view_destroy.  Contexts and sets follow the same convention.
 * Setters and output-parameter queries return 1 on success and 0 on
 * failure unless documented otherwise.  A context update recalculates
 * the view matrices before notifying listeners.
 */

#ifndef BVS_H
#define BVS_H

#include "bvs/context.h"
#include "bvs/display.h"

#endif /* BVS_H */

/*
 * Local Variables:
 * mode: C
 * tab-width: 8
 * indent-tabs-mode: t
 * c-file-style: "stroustrup"
 * End:
 * ex: shiftwidth=4 tabstop=8
 */
