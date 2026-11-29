/*              G E D _ S E L E C T I O N _ P R I V A T E . H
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
 * You should have received a copy of the GNU Lesser General Public License
 * along with this file; see the file named COPYING for more information.
 */
/** @file ged_selection_private.h
 * Semantic selection utilities and optional derived-path validation.
 */
#ifndef LIBGED_SELECTION_PRIVATE_H
#define LIBGED_SELECTION_PRIVATE_H
#include "common.h"
#include <set>
#include <string>
#include <vector>
#include "ged/defines.h"

typedef int (*ged_selection_path_validate_func_t)(struct ged *, const char *, void *);
void ged_selection_path_validator_set_private(struct ged *, ged_selection_path_validate_func_t, void *);
std::set<std::string> ged_selection_paths_collect_private(struct ged *);
std::string ged_selection_canonical_path_private(const char *);
void ged_selection_path_split_private(std::vector<std::string> &, const char *);
std::string ged_selection_strip_comb_instance_suffix_private(const std::string &);
std::string ged_selection_semantic_path_private(const char *);

#endif /* LIBGED_SELECTION_PRIVATE_H */
