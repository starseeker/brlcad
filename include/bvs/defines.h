/*                    B V S / D E F I N E S . H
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
/** @file bvs/defines.h
 *
 * View state library visibility and forward declarations.
 */

#ifndef BVS_DEFINES_H
#define BVS_DEFINES_H

#include "bu/defines.h"

__BEGIN_DECLS

#ifndef BVS_EXPORT
#  if defined(BVS_DLL_EXPORTS) && defined(BVS_DLL_IMPORTS)
#    error "Only BVS_DLL_EXPORTS or BVS_DLL_IMPORTS can be defined, not both."
#  elif defined(BVS_DLL_EXPORTS)
#    define BVS_EXPORT COMPILER_DLLEXPORT
#  elif defined(BVS_DLL_IMPORTS)
#    define BVS_EXPORT COMPILER_DLLIMPORT
#  else
#    define BVS_EXPORT
#  endif
#endif

struct bvs_view;

__END_DECLS

#endif /* BVS_DEFINES_H */

/*
 * Local Variables:
 * mode: C
 * tab-width: 8
 * indent-tabs-mode: t
 * c-file-style: "stroustrup"
 * End:
 * ex: shiftwidth=4 tabstop=8
 */
