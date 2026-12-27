/*                     F A C E P L A T E . H
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 *
 * This library is free software; you can redistribute it and/or modify it
 * under the terms of the GNU Lesser General Public License version 2.1.
 */
/** @file faceplate.h */

#ifndef GEDOBOL_FACEPLATE_H
#define GEDOBOL_FACEPLATE_H

struct bvs_context;
class BObolViewController;

bool ged_obol_publish_faceplate(BObolViewController &controller, bvs_context *context);

#endif
