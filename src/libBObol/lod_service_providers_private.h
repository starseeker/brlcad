/*      L O D _ S E R V I C E _ P R O V I D E R S _ P R I V A T E . H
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

#ifndef LIBBOBOL_LOD_SERVICE_PROVIDERS_PRIVATE_H
#define LIBBOBOL_LOD_SERVICE_PROVIDERS_PRIVATE_H

#include "BObol/BLodService.h"

const char *lod_request_object_name(const BObolLodRequest &request);
BObolLodResult lod_provider_status_result(const BObolLodRequest &request,
    int status, const char *diagnostic);

#endif /* LIBBOBOL_LOD_SERVICE_PROVIDERS_PRIVATE_H */

/*
 * Local Variables:
 * tab-width: 8
 * mode: C++
 * indent-tabs-mode: t
 * c-file-style: "stroustrup"
 * End:
 * ex: shiftwidth=4 tabstop=8
 */
