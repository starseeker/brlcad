/*                   C O M B _ E D I T . H
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 *
 * This library is free software; you can redistribute it and/or modify it
 * under the terms of the GNU Lesser General Public License version 2.1.
 */
/** @file ged/comb_edit.h */

#ifndef GED_COMB_EDIT_H
#define GED_COMB_EDIT_H

#include "ged/defines.h"

__BEGIN_DECLS

struct ged_comb_members {
    const char *name;
    const char *const *members;
    size_t count;
};

/** Check the final dependency graph for a batch of complete replacements.
 * New combinations and repeated leaves are permitted. Call on the GED owner
 * after reconciliation. Does not validate Boolean syntax or matrices.
 * Returns BRLCAD_OK on success. No database objects are changed. */
GED_EXPORT int ged_comb_members_check(struct ged *, const struct ged_comb_members *,
    size_t count, struct bu_vls *diagnostic);

struct ged_region_defaults {
    int ident, air, los, material;
};

/** The current writer's regdef settings. These are session state.
 * Setting an air code forces ident to zero. Invalid inputs change nothing. */
GED_EXPORT int ged_region_defaults_get(struct ged *, struct ged_region_defaults *);
GED_EXPORT int ged_region_defaults_set(struct ged *, const struct ged_region_defaults *);

__END_DECLS
#endif /* GED_COMB_EDIT_H */
