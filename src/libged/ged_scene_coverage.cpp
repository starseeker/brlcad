/*              G E D _ S C E N E _ C O V E R A G E . C P P
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 *
 * This library is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public License
 * version 2.1 as published by the Free Software Foundation.
 */
/** @file ged_scene_coverage.cpp */
#include "common.h"
#include <algorithm>
#include <iterator>
#include <utility>
#include "./ged_scene_coverage_private.h"
#include "./ged_db_index_private.h"
#include "bu/hash.h"

static unsigned long long
coverage_path_hash(const std::vector<unsigned long long> &path, size_t depth)
{
    return ged_db_index_path_hash(nullptr, path.data(), path.size(), depth);
}

void
GedSceneCoverage::note(struct ged *gedp, const Path &path, int mode)
{
    const Id hash = coverage_path_hash(path, 0);
    paths[hash] = path;
    modes[hash].insert(mode);
    for (Id id : path) {
	const auto *record = ged_db_index_record_private(gedp, id);
	if (record)
	    names[id] = {record->object_id, record->name, record->is_comb != 0};
    }
}

static bool
coverage_prefix(const GedSceneCoverage::Path &prefix, const GedSceneCoverage::Path &path)
{
    return path.size() >= prefix.size() && std::equal(prefix.begin(), prefix.end(), path.begin());
}

void
GedSceneCoverage::forget(Id path, int mode)
{
    auto entry = modes.find(path);
    if (entry != modes.end()) {
	if (mode < 0)
	    entry->second.clear();
	else
	    entry->second.erase(mode);
	if (!entry->second.empty())
	    return;
	modes.erase(entry);
    }
    paths.erase(path);
}

void
GedSceneCoverage::erase_style(const Path &prefix, int mode)
{
    for (auto entry = appearances.lower_bound(prefix);
	entry != appearances.end() && coverage_prefix(prefix, entry->first);) {
	if (mode < 0)
	    entry->second.clear();
	else
	    entry->second.erase(mode);
	if (entry->second.empty())
	    entry = appearances.erase(entry);
	else
	    ++entry;
    }
}

static bool
coverage_same_style(const ged_scene_style &left, const ged_scene_style &right)
{
    return left.draw_mode == right.draw_mode && EQUAL(left.opacity, right.opacity) &&
	left.line_width == right.line_width && left.color_override == right.color_override &&
	std::equal(std::begin(left.color), std::end(left.color), std::begin(right.color)) &&
	left.flags == right.flags && left.mixed_modes == right.mixed_modes;
}

bool
GedSceneCoverage::set_style(const Path &path, int mode, const ged_scene_style &style)
{
    auto current = appearances.find(path);
    if (current != appearances.end()) {
	auto previous = current->second.find(mode);
	auto next = std::next(current);
	if (previous != current->second.end() && coverage_same_style(previous->second, style) &&
	    (style.mixed_modes || current->second.size() == 1) &&
	    (next == appearances.end() || !coverage_prefix(path, next->first)))
	    return false;
    }
    erase_style(path, style.mixed_modes ? mode : -1);
    appearances[path][mode] = style;
    return true;
}

const ged_scene_style *
GedSceneCoverage::style(const Path &path, int mode) const
{
    Path prefix = path;
    while (!prefix.empty()) {
	auto entry = appearances.find(prefix);
	if (entry != appearances.end()) {
	    auto style = entry->second.find(mode);
	    if (style != entry->second.end())
		return &style->second;
	}
	prefix.pop_back();
    }
    return nullptr;
}

void
GedSceneCoverage::rename(struct ged *gedp, const std::string &from, const std::string &to)
{
    const Id old_object = bu_data_hash(from.data(), from.size());
    const Id new_object = bu_data_hash(to.data(), to.size());
    auto retarget = [&](Path &path) {
	bool changed = false;
	for (size_t i = 0; i < path.size(); ++i) {
	    auto name = names.find(path[i]);
	    if (name == names.end() || name->second.object != old_object)
		continue;
	    const std::string text = to + name->second.text.substr(from.size());
	    const Id id = bu_data_hash(text.data(), text.size());
	    /* A directory rename alone does not rewrite combination leaves.
	     * Preserve a dangling old reference until its parent is rewritten. */
	    if (i && !ged_db_index_child_private(gedp, path[i-1], id))
		continue;
	    path[i] = id;
	    names[id] = {new_object, text, name->second.is_comb};
	    changed = true;
	}
	return changed;
    };
    auto previous_paths = std::move(paths);
    auto previous_modes = std::move(modes);
    paths.clear();
    modes.clear();
    std::vector<std::pair<Path, std::set<int>>> moved;
    for (auto &entry : previous_paths) {
	if (retarget(entry.second)) {
	    moved.emplace_back(std::move(entry.second), std::move(previous_modes[entry.first]));
	} else {
	    paths.emplace(entry.first, std::move(entry.second));
	    modes.emplace(entry.first, std::move(previous_modes[entry.first]));
	}
    }
    /* An already retained destination keeps its explicit style on a merge. */
    for (auto &entry : moved) {
	const Id hash = coverage_path_hash(entry.first, 0);
	paths[hash] = std::move(entry.first);
	modes[hash].insert(entry.second.begin(), entry.second.end());
    }
    auto previous_appearances = std::move(appearances);
    appearances.clear();
    std::vector<std::pair<Path, std::map<int, ged_scene_style>>> moved_appearances;
    for (auto &entry : previous_appearances) {
	Path path = entry.first;
	if (retarget(path))
	    moved_appearances.emplace_back(std::move(path), std::move(entry.second));
	else
	    appearances.emplace(std::move(path), std::move(entry.second));
    }
    for (auto &entry : moved_appearances)
	appearances[entry.first].insert(entry.second.begin(), entry.second.end());
    for (auto &path : staged)
	retarget(path);
    for (auto &mode : roots) {
	for (auto &path : mode.second)
	    retarget(path);
    }
    for (auto &path : all_roots)
	retarget(path);
}

void
GedSceneCoverage::clear()
{
    paths.clear();
    modes.clear();
    names.clear();
    appearances.clear();
    staged.clear();
    roots.clear();
    all_roots.clear();
    drawn.clear();
    all_drawn.clear();
    partial.clear();
    all_partial.clear();
}

void
GedSceneCoverage::collapse_mode(struct ged *gedp, const std::unordered_set<Id> &selected,
    std::vector<Path> &collapsed, std::unordered_set<Id> &complete,
    std::unordered_set<Id> &incomplete) const
{
    std::map<size_t, std::unordered_set<Id>> depths;
    for (Id id : selected)
	depths[paths.at(id).size()].insert(id);
    while (!depths.empty()) {
	auto deepest = std::prev(depths.end());
	const size_t depth = deepest->first;
	auto candidates = std::move(deepest->second);
	depths.erase(deepest);
	if (depth == 1) {
	    for (Id id : candidates) {
		collapsed.push_back({paths.at(id).front()});
		complete.insert(coverage_path_hash(paths.at(id), 1));
	    }
	    continue;
	}
	std::unordered_map<Id, std::vector<Id>> parents;
	for (Id id : candidates)
	    parents[coverage_path_hash(paths.at(id), depth - 1)].push_back(id);
	for (const auto &parent : parents) {
	    const Path &representative = paths.at(parent.second.front());
	    const auto &children = ged_db_index_children_private(gedp, representative[depth-2]);
	    std::unordered_set<Id> visible;
	    for (Id id : parent.second) {
		const Path &path = paths.at(id);
		visible.insert(path[depth-1]);
		complete.insert(coverage_path_hash(path, depth));
	    }
	    const bool full = visible.size() == children.size() &&
		std::all_of(children.begin(), children.end(), [&](const ged_db_index_child_native &child) {
		    return visible.count(child.id) != 0;
		});
	    if (full) {
		/* One retained leaf path supplies all shorter prefixes; no copies
		 * of database subtrees or unrequested occurrence paths are needed. */
		depths[depth-1].insert(parent.second.front());
		continue;
	    }
	    for (Id id : parent.second) {
		Path path = paths.at(id);
		path.resize(depth);
		collapsed.push_back(path);
		while (path.size() > 1) {
		    path.pop_back();
		    incomplete.insert(coverage_path_hash(path, 0));
		}
	    }
	}
    }
}

void
GedSceneCoverage::recompute(struct ged *gedp)
{
    std::unordered_set<Id> used;
    for (const auto &entry : paths)
	used.insert(entry.second.begin(), entry.second.end());
    for (auto name = names.begin(); name != names.end();) {
	if (!used.count(name->first))
	    name = names.erase(name);
	else
	    ++name;
    }
    std::map<int, std::unordered_set<Id>> selected_modes;
    std::unordered_set<Id> all;
    for (const auto &entry : modes) {
	for (int mode : entry.second)
	    selected_modes[mode].insert(entry.first);
	all.insert(entry.first);
    }
    roots.clear();
    drawn.clear();
    partial.clear();
    all_roots.clear();
    all_drawn.clear();
    all_partial.clear();
    for (const auto &mode : selected_modes)
	collapse_mode(gedp, mode.second, roots[mode.first], drawn[mode.first], partial[mode.first]);
    collapse_mode(gedp, all, all_roots, all_drawn, all_partial);
    for (auto entry = appearances.begin(); entry != appearances.end();) {
	const Id hash = coverage_path_hash(entry->first, 0);
	for (auto mode = entry->second.begin(); mode != entry->second.end();) {
	    if (!drawn[mode->first].count(hash) && !partial[mode->first].count(hash))
		mode = entry->second.erase(mode);
	    else
		++mode;
	}
	if (entry->second.empty())
	    entry = appearances.erase(entry);
	else
	    ++entry;
    }
}
