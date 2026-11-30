/*              G E D _ S C E N E _ C O V E R A G E _ P R I V A T E . H
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 *
 * This library is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public License
 * version 2.1 as published by the Free Software Foundation.
 */
/** @file ged_scene_coverage_private.h
 * Value-owned native scene coverage, independent of renderer object lifetimes.
 */
#ifndef LIBGED_SCENE_COVERAGE_PRIVATE_H
#define LIBGED_SCENE_COVERAGE_PRIVATE_H

#include "common.h"
#include <map>
#include <set>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>
#include "ged/scene.h"
#include "ged/db_index.h"

class GedSceneCoverage {
public:
    using Id = ged_db_index_id;
    using Path = std::vector<Id>;
    std::unordered_map<Id, Path> paths;
    std::unordered_map<Id, std::set<int>> modes;
    struct Name {
	Id object;
	std::string text;
	bool is_comb;
    };
    std::unordered_map<Id, Name> names;
    std::vector<Path> staged;
    std::unordered_map<int, std::vector<Path>> roots;
    std::vector<Path> all_roots;
    std::unordered_map<int, std::unordered_set<Id>> drawn;
    std::unordered_set<Id> all_drawn;
    std::unordered_map<int, std::unordered_set<Id>> partial;
    std::unordered_set<Id> all_partial;

    void note(struct ged *gedp, const Path &path, int mode);
    void forget(Id path, int mode);
    bool set_style(const Path &path, int mode, const ged_scene_style &style);
    void erase_style(const Path &path, int mode);
    const ged_scene_style *style(const Path &path, int mode) const;
    void clear();
    void rename(struct ged *gedp, const std::string &from, const std::string &to);
    void recompute(struct ged *gedp);

private:
    std::map<Path, std::map<int, ged_scene_style>> appearances;
    void collapse_mode(struct ged *gedp, const std::unordered_set<Id> &selected,
	std::vector<Path> &collapsed, std::unordered_set<Id> &complete,
	std::unordered_set<Id> &incomplete) const;
};

#endif /* LIBGED_SCENE_COVERAGE_PRIVATE_H */
