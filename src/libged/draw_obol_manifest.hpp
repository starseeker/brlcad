/*        D R A W _ O B O L _ M A N I F E S T . H P P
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
/** @file draw_obol_manifest.hpp
 * Internal identity shared by manifest producers and cache tests.
 */
#ifndef LIBGED_DRAW_OBOL_MANIFEST_HPP
#define LIBGED_DRAW_OBOL_MANIFEST_HPP

#include <cstdio>
#include <string>
#include "BObol/BDatabaseSource.h"

/* A final leaf registry is representation data, not merely hierarchy data.
 * Keep it out of the structural-manifest namespace and distinguish every
 * source policy which can change the immutable wire/shaded asset contract.
 * The draw-cache payload still carries and validates this complete identity,
 * so a hash collision remains a cache miss rather than a correctness risk. */
inline std::string
ged_obol_leaf_manifest_cache_identity(const SoBRLDatabaseSource *source,
    const std::string &rootPath)
{
    if (!source || rootPath.empty())
	return std::string();
    int cacheDrawMode = source->drawMode.getValue();
    int cacheRepresentationMode = source->representationMode.getValue();
    /* Hidden-line mode shares the exact same mesh realization, bounds, and PoP
     * asset contracts as shaded mode; only the GPU draw pass differs. */
    if (cacheRepresentationMode == SoBRLDatabaseSource::REPRESENTATION_HIDDEN_LINE) {
	cacheDrawMode = SoBRLDatabaseSource::SHADED;
	cacheRepresentationMode = SoBRLDatabaseSource::REPRESENTATION_SHADED;
    }
    char variant[320] = {0};
    snprintf(variant, sizeof(variant),
	"|leaf-v5|draw=%d|representation=%d|bot=%u|tess=%.17g,%.17g,%.17g",
	cacheDrawMode, cacheRepresentationMode,
	source->lodBotThreshold.getValue(),
	static_cast<double>(source->tessellationAbsTol.getValue()),
	static_cast<double>(source->tessellationRelTol.getValue()),
	static_cast<double>(source->tessellationNormTol.getValue()));
    return rootPath + variant;
}

#endif

/*
 * Local Variables:
 * tab-width: 8
 * mode: C++
 * indent-tabs-mode: t
 * c-file-style: "stroustrup"
 * End:
 * ex: shiftwidth=4 tabstop=8
 */
