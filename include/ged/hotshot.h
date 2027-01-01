/*                      H O T S H O T . H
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
/** @file ged/hotshot.h
 * Full-resolution access to analyze hotshot progress.
 */

#ifndef GED_HOTSHOT_H
#define GED_HOTSHOT_H

#include "common.h"
#include "ged/defines.h"
#include "analyze/hotshot.h"

__BEGIN_DECLS

struct ged_hotshot_update {
    const struct analyze_hotshot_options *options;
    const struct analyze_hotshot_snapshot *snapshot;
};

/** Inside the analyze hotshot BU_CLBK_DURING callback, borrow the complete
 * cumulative snapshot, including untimed and unranked entries. Returns NULL
 * outside that delivery or for a different session. The callback runs
 * synchronously on the command owner with tracing workers parked.
 *
 * Use prepared array indices as series IDs for this run. Copy labels once
 * and retain only needed counters before returning. Do not retain pointers,
 * reenter GED, or render synchronously. No extra trace is necessary.
 */
GED_EXPORT extern const struct ged_hotshot_update *ged_hotshot_current(const struct ged *gedp);

__END_DECLS

#endif

/*
 * Local Variables:
 * tab-width: 8
 * mode: C
 * indent-tabs-mode: t
 * c-file-style: "stroustrup"
 * End:
 * ex: shiftwidth=4 tabstop=8
 */
