/*               G E D _ S C E N E _ S E R V I C E S _ P R I V A T E . H
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 *
 * This library is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public License
 * version 2.1 as published by the Free Software Foundation.
 */
/** @file ged_scene_services_private.h
 * Attach derived scene consumers to the GED owner's semantic services.
 */
#ifndef LIBGED_SCENE_SERVICES_PRIVATE_H
#define LIBGED_SCENE_SERVICES_PRIVATE_H
#include "common.h"

struct ged;
__BEGIN_DECLS
void ged_scene_services_create_private(struct ged *gedp);
void ged_scene_services_destroy_private(struct ged *gedp);
__END_DECLS
#endif /* LIBGED_SCENE_SERVICES_PRIVATE_H */
