/*                      H O T S H O T . C P P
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

/** @file libged/analyze/hotshot.cpp
 *
 * Report a Crofton profile.  No view objects or GED callbacks enter the
 * tracing workers.  Snapshot storage belongs to libanalyze.
 */

#include "common.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <memory>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include "bu/opt.h"
#include "bu/parallel.h"
#include "ged.h"
#include "analyze/density.h"
#include "ged/hotshot.h"
#include "rt/db_fullpath.h"
#include "../ged_private.h"
#include "../../libbu/json.hpp"

namespace {

using Json = nlohmann::json;
using Snapshot = struct analyze_hotshot_snapshot;
using Cost = struct analyze_hotshot_cost;

constexpr size_t live_limit = 20;
constexpr size_t history_limit = 256;

struct Profile {
    struct ged *gedp;
    struct analyze_hotshot_options options = {};
    std::vector<std::string> roots;
    bool displayed = false;
    bool report = false;
    size_t top;
    double update_seconds;
    bu_clbk_t listener = nullptr;
    void *client = nullptr;
    bool dispatch_failed = false;
    double next_update = 0;
    struct rt_i *scene = nullptr;
    std::vector<Json> history;
    size_t stride = 1;
    std::string result;
};


static int
collect_display(void *data)
{
    Profile &p = *static_cast<Profile *>(data);
    size_t count = ged_who_argc(p.gedp);
    if (!count)
	return BRLCAD_ERROR;
    std::vector<char *> names(count + 1);
    int n = ged_who_argv(p.gedp, names.data(), (const char **)(names.data() + names.size()));
    for (int i = 0; i < n; ++i) {
	p.roots.emplace_back(names[i]);
	bu_free(names[i], "drawn path");
    }
    return n > 0 ? BRLCAD_OK : BRLCAD_ERROR;
}


static bool
select_roots(Profile &p, int argc, const char **argv)
{
    p.displayed = !argc;
    if (p.displayed) {
	if (ged_exec_owner_invoke(p.gedp, collect_display, &p) != BRLCAD_OK) {
	    bu_vls_printf(p.gedp->ged_result_str, "Specify an object or draw geometry first.\n");
	    return false;
	}
    } else {
	p.roots.assign(argv, argv + argc);
    }

    /* rt_gettrees can accept a partial selection. Check every path, including
     * its parent-child arcs, before reporting results for the requested set. */
    std::set<std::pair<size_t, std::string>> seen;
    std::vector<std::string> unique;
    for (const auto &root : p.roots) {
	struct db_full_path path = DB_FULL_PATH_INIT_ZERO;
	bool valid = !root.empty() && !db_string_to_path(&path, p.gedp->dbip, root.c_str()) && path.fp_len;
	size_t depth = path.fp_len;
	db_free_full_path(&path);
	if (!valid) {
	    bu_vls_printf(p.gedp->ged_result_str, "Invalid object path: %s\n", root.c_str());
	    return false;
	}
	/* A leading slash forces hierarchy parsing even if a literal
	 * slash-containing name exists. Keep distinct path depths. */
	if (seen.emplace(depth, root.substr(root.find_first_not_of('/'))).second)
	    unique.push_back(root);
    }
    p.roots.swap(unique);
    return true;
}


static double
mean_ns(const Cost &cost)
{
    return (double)cost.elapsed_ns / cost.timed_calls;
}


static Json
cost_json(const Cost &cost)
{
    return {{"calls", cost.calls}, {"positive", cost.positive},
	{"timed_calls", cost.timed_calls}, {"elapsed_ns", cost.elapsed_ns},
	{"min_ns", cost.timed_calls ? Json(cost.min_ns) : Json(nullptr)},
	{"max_ns", cost.timed_calls ? Json(cost.max_ns) : Json(nullptr)},
	{"mean_ns", cost.timed_calls ? Json(mean_ns(cost)) : Json(nullptr)}};
}


static Json
entry_json(const Snapshot &s, bool solids, size_t id)
{
    Json row = cost_json(solids ? s.solids[id].shot : s.regions[id].boolean_eval);
    row["id"] = id;
    size_t bytes = solids ? s.solids[id].disk_bytes : s.regions[id].disk_bytes;
    row["disk_bytes"] = bytes ? Json(bytes) : Json(nullptr);
    if (solids) {
	row["name"] = s.solids[id].name;
	row["type"] = s.solids[id].type;
    } else {
	row["path"] = s.regions[id].path;
	row["tree_leaves"] = s.regions[id].tree_leaves;
    }
    return row;
}


static Json
summary(const Snapshot &s)
{
    return {{"batch", s.batch}, {"rays", s.rays}, {"timed_rays", s.timed_rays},
	{"crossings", s.crossings}, {"area_mm2", s.area_mm2},
	{"volume_mm3", s.volume_mm3}, {"elapsed_seconds", s.elapsed_seconds}};
}


static const char *
state_name(const Snapshot &s)
{
    switch (s.state) {
	case ANALYZE_HOTSHOT_COMPLETE: return "complete";
	case ANALYZE_HOTSHOT_CANCELLED: return "cancelled";
	default: return "running";
    }
}


static std::string
encode(const Json &value)
{
    return value.dump(-1, ' ', false, Json::error_handler_t::replace);
}


struct Row {
    size_t id;
    const char *label;
    const Cost *cost;
};


static bool
more_work(const Row &a, const Row &b)
{
    if (a.cost->elapsed_ns != b.cost->elapsed_ns)
	return a.cost->elapsed_ns > b.cost->elapsed_ns;
    return a.id < b.id;
}


/* Keep only the requested leaders. A live event never sorts the entire
 * scene or constructs JSON for the other objects. */
static std::vector<Row>
leaders(const Snapshot &s, bool solids, size_t limit)
{
    std::vector<Row> rows;
    size_t count = solids ? s.solid_count : s.region_count;
    for (size_t i = 0; i < count; ++i) {
	const Cost &cost = solids ? s.solids[i].shot : s.regions[i].boolean_eval;
	if (!cost.timed_calls)
	    continue;
	Row row{i, solids ? s.solids[i].name : s.regions[i].path, &cost};
	if (rows.size() == limit) {
	    if (!more_work(row, rows.front()))
		continue;
	    std::pop_heap(rows.begin(), rows.end(), more_work);
	    rows.pop_back();
	}
	rows.push_back(row);
	std::push_heap(rows.begin(), rows.end(), more_work);
    }
    std::sort_heap(rows.begin(), rows.end(), more_work);
    return rows;
}


static std::string
text_report(const Profile &p, const Snapshot &s)
{
    std::ostringstream out;
    out << state_name(s) << ", " << s.rays << " rays (" << s.timed_rays
	<< " timed). Ranked by measured total time.\n";
    for (bool solids : {true, false}) {
	const char *heading = solids ? "Solid" : "Region (Boolean)";
	auto rows = leaders(s, solids, p.top);
	size_t width = std::string(heading).size();
	for (const auto &row : rows)
	    width = std::max(width, std::string(row.label).size());
	out << "\n" << std::left << std::setw((int)width) << heading << "  Mean ns/test\n";
	for (const auto &row : rows)
	    out << std::setw((int)width) << row.label << "  " << std::fixed
		<< std::setprecision(1) << mean_ns(*row.cost) << "\n";
	if (rows.empty())
	    out << "(no timed tests)\n";
    }
    return out.str();
}


static int
notify(Profile &p, const Snapshot &s)
{
    Json event = summary(s);
    event["schema"] = "brlcad.hotshot.progress.v1";
    event["state"] = state_name(s);
    event["ray_budget"] = p.options.rays;
    for (bool solids : {true, false}) {
	Json &rows = event[solids ? "solids" : "regions"] = Json::array();
	for (auto &row : leaders(s, solids, std::min(live_limit, p.top)))
	    rows.push_back(entry_json(s, solids, row.id));
    }
    std::string payload = encode(event);
    const char *args[] = {"analyze", "hotshot", state_name(s), payload.c_str(), nullptr};
    const struct ged_hotshot_update update{&p.options, &s};
    return ged_exec_callback(p.gedp, p.listener, p.client, 4, args, &update);
}


static std::string
full_report(Profile &p, const Snapshot &s)
{
    Json report = summary(s);
    report["schema"] = "brlcad.hotshot.v1";
    report["state"] = state_name(s);
    report["selection"] = p.displayed ? "display" : "explicit";
    report["roots"] = p.roots;
    report["options"] = {{"ray_budget", p.options.rays}, {"batch_size", p.options.batch_size},
	{"workers", p.options.workers}, {"time_one_in", p.options.time_one_in},
	{"top_rays", p.options.top_rays}};
    Json &rays = report["slow_rays"] = Json::array();
    for (size_t i = 0; i < s.slow_count; ++i) {
	const auto &r = s.slow_rays[i];
	Json segments = Json::array();
	for (size_t j = 0; j < r.segment_count; ++j) {
	    const auto &seg = r.segments[j];
	    segments.push_back({{"region", seg.region}, {"path", s.regions[seg.region].path},
		    {"in_mm", seg.in_mm}, {"out_mm", seg.out_mm},
		    {"obliq_in_deg", seg.obliq_in_deg < 0 ? Json(nullptr) : Json(seg.obliq_in_deg)}});
	}
	rays.push_back({{"id", r.id}, {"elapsed_ns", r.elapsed_ns}, {"repeat_ns", r.repeat_ns},
		{"origin_mm", {V3ARGS(r.origin)}}, {"direction", {V3ARGS(r.direction)}},
		{"reconstructed", true}, {"segments", std::move(segments)}});
    }

    Json &solid_rays = report["solid_slow_rays"] = Json::array();
    for (size_t i = 0; i < s.solid_ray_count; ++i) {
	const auto &candidate = s.solid_rays[i];
	const auto &r = candidate.shot;
	Json segments = Json::array();
	double length = 0;
	size_t entries = 0, exits = 0;
	for (size_t j = 0; j < r.segment_count; ++j) {
	    const auto &segment = r.segments[j];
	    entries += std::isfinite(segment.in_mm);
	    exits += std::isfinite(segment.out_mm);
	    length += std::max(0.0, segment.out_mm - segment.in_mm);
	    segments.push_back({{"in_mm", segment.in_mm}, {"out_mm", segment.out_mm},
		    {"obliq_in_deg", segment.obliq_in_deg < 0 ? Json(nullptr) : Json(segment.obliq_in_deg)}});
	}
	solid_rays.push_back({{"solid", candidate.solid}, {"name", s.solids[candidate.solid].name},
		{"path", candidate.path}, {"path_is_representative", true}, {"id", r.id}, {"elapsed_ns", r.elapsed_ns}, {"overall_ns", candidate.overall_ns},
		{"repeat_ns", r.repeat_ns}, {"origin_mm", {V3ARGS(r.origin)}}, {"direction", {V3ARGS(r.direction)}},
		{"hit", r.segment_count != 0}, {"length_mm", length}, {"entries", entries}, {"exits", exits},
		{"segments", std::move(segments)}, {"reconstructed", true}});
    }
    report["solid_live"] = {{"revision", s.solid_ray_revision}, {"rays", s.solid_ray_rays},
        {"updates", s.solid_ray_updates}, {"reconstructions", s.solid_ray_reconstructions},
        {"seconds", s.solid_ray_seconds}};
    report["options"]["solid_live_ms"] = p.options.solid_live_ms;
    report["options"]["top_solids"] = p.options.top_solids;
    report["options"]["rays_per_solid"] = p.options.rays_per_solid;
    report["history"] = std::move(p.history);
    report["bounds_mm"] = {{V3ARGS(p.scene->mdl_min)}, {V3ARGS(p.scene->mdl_max)}};

    Json &solids = report["solids"] = Json::array();
    struct soltab *stp;
    RT_VISIT_ALL_SOLTABS_START(stp, p.scene) {
	size_t id = stp->st_bit;
	Json row = entry_json(s, true, id);
	/* Membership is useful for filtering. It does not allocate the cost of
	 * shared work to individual regions. */
	Json &members = row["region_ids"] = Json::array();
	const struct region **rp;
	for (BU_PTBL_FOR(rp, (const struct region **), &stp->st_regions))
	    members.push_back((*rp)->reg_bit);
	solids.push_back(std::move(row));
    } RT_VISIT_ALL_SOLTABS_END;

    /* Use only the model's own table, never a machine-local .density file. */
    struct analyze_densities *table = nullptr;
    bool embedded = db_lookup(p.gedp->dbip, GED_DB_DENSITY_OBJECT, LOOKUP_QUIET) != nullptr;
    if (embedded && _ged_read_densities(&table, nullptr, p.gedp, nullptr, 0) != BRLCAD_OK)
	table = nullptr;
    std::unique_ptr<struct analyze_densities, decltype(&analyze_densities_destroy)>
	densities(table, analyze_densities_destroy);
    report["densities"] = table ? "embedded" : (embedded ? "invalid" : "absent");

    /* Crofton volume is linear in resolved chord length. Use the sampler's
     * own total so this breakdown stays consistent with its normalization. */
    double total_chord = 0;
    for (size_t i = 0; i < s.region_count; ++i)
	total_chord += s.regions[i].chord_mm;
    double scale = total_chord > 0 ? s.volume_mm3 / total_chord : 0;
    Json &regions = report["regions"] = Json::array();
    struct region *regp;
    for (BU_LIST_FOR(regp, region, &p.scene->HeadRegion)) {
	size_t id = regp->reg_bit;
	const auto &r = s.regions[id];
	Json row = entry_json(s, false, id);
	row["region_id"] = regp->reg_regionid;
	row["material_id"] = regp->reg_gmater;
	row["los_percent"] = regp->reg_los;
	row["all_unions"] = regp->reg_all_unions != 0;
	row["union_claims"] = r.union_claims;
	row["partitions"] = r.partitions;
	row["chord_mm"] = r.chord_mm;
	double volume = scale * r.chord_mm;
	row["volume_mm3"] = volume;
	double density = analyze_densities_density(table, regp->reg_gmater);
	row["density_g_mm3"] = density >= 0 ? Json(density) : Json(nullptr);
	row["mass_g"] = density >= 0 && regp->reg_los > 0 ?
	    Json(volume * density * regp->reg_los * 0.01) : Json(nullptr);
	regions.push_back(std::move(row));
    }
    return encode(report);
}


static int
observe_profile(const Snapshot *s, void *data)
{
    Profile &p = *static_cast<Profile *>(data);
    bool terminal = s->state != ANALYZE_HOTSHOT_RUNNING;
    if (p.report && (terminal || s->batch % p.stride == 0)) {
	/* A cancelled run repeats its last batch with a new state. */
	if (!p.history.empty() && p.history.back()["batch"] == s->batch)
	    p.history.pop_back();
	if (p.history.size() == history_limit) {
	    for (size_t i = 0; i < history_limit / 2; ++i)
		p.history[i] = std::move(p.history[2*i+1]);
	    p.history.resize(history_limit / 2);
	    p.stride *= 2;
	}
	if (terminal || s->batch % p.stride == 0)
	    p.history.push_back(summary(*s));
    }

    if (p.listener && !p.dispatch_failed && (terminal || s->elapsed_seconds >= p.next_update)) {
	p.next_update = s->elapsed_seconds + p.update_seconds;
	p.dispatch_failed = notify(p, *s) != BRLCAD_OK;
    }
    if (terminal && !p.dispatch_failed)
	p.result = p.report ? full_report(p, *s) : text_report(p, *s);
    return p.dispatch_failed || ged_exec_cancel_requested(p.gedp);
}


static int
run_profile(Profile &p)
{
    struct bu_vls *out = p.gedp->ged_result_str;
    if (!p.gedp->ged_skip_clbks)
	ged_clbk_get(&p.listener, &p.client, p.gedp, "analyze", BU_CLBK_DURING);

    if (ged_exec_cancel_requested(p.gedp)) {
	bu_vls_printf(out, "Cancelled before preparation.\n");
	return BRLCAD_ERROR;
    }
    std::unique_ptr<struct rt_i, decltype(&rt_i_destroy)> scene(rt_i_create(p.gedp->dbip), rt_i_destroy);
    p.scene = scene.get();
    std::vector<const char *> names;
    for (const auto &root : p.roots)
	names.push_back(root.c_str());
    if (!scene || rt_gettrees(scene.get(), (int)names.size(), names.data(), 1) < 0 ||
	    !scene->stats.nsolids || !scene->stats.nregions) {
	bu_vls_printf(out, "Unable to load traceable geometry.\n");
	return BRLCAD_ERROR;
    }
    rt_prep_parallel(scene.get(), 1);
    if (ged_exec_cancel_requested(p.gedp)) {
	bu_vls_printf(out, "Cancelled before sampling.\n");
	return BRLCAD_ERROR;
    }

    int status = analyze_hotshot_run(p.scene, &p.options, observe_profile, &p);
    if (status < 0 || p.dispatch_failed || p.result.empty()) {
	bu_vls_printf(out, "%s\n", p.dispatch_failed ?
		"Hotshot progress callback failed." : "Unable to profile the prepared scene.");
	return BRLCAD_ERROR;
    }
    bu_vls_strcpy(out, p.result.c_str());
    return status ? BRLCAD_ERROR : BRLCAD_OK;
}

} // namespace


int
analyze_hotshot_command(struct ged *gedp, int argc, const char **argv)
{
    int help = 0, report = 0, top = 10, rays = 65536, batch = 2048, workers = 0, rate = 1;
    int live_ms = 100;
    int top_rays = 50, top_solids = 10, solid_rays = 10, solid_live_ms = 250;
    struct bu_opt_desc d[13];
    BU_OPT(d[0], "h", "help", "", NULL, &help, "Show this help");
    BU_OPT(d[1], "", "report", "", NULL, &report, "Return the full JSON profile");
    BU_OPT(d[2], "n", "top", "N", bu_opt_int, &top, "Rows per text table (10)");
    BU_OPT(d[3], "", "rays", "N", bu_opt_int, &rays, "Crofton ray budget (65536)");
    BU_OPT(d[4], "", "batch", "N", bu_opt_int, &batch, "Rays per observer batch (2048)");
    BU_OPT(d[5], "P", "workers", "N", bu_opt_int, &workers, "Trace workers (0 selects available CPUs)");
    BU_OPT(d[6], "", "time-one-in", "N", bu_opt_int, &rate, "Time one ray in N (1 all, 0 counts only with --report)");
    BU_OPT(d[7], "", "live-ms", "N", bu_opt_int, &live_ms, "Minimum interval for live updates in ms (100, 0 every batch)");
    BU_OPT(d[8], "", "top-rays", "N", bu_opt_int, &top_rays, "Slowest timed rays to retain (50, 0 disables)");
    BU_OPT(d[9], "", "top-solids", "N", bu_opt_int, &top_solids, "Solids ranked by cumulative sampled solve time (10, 0 disables)");
    BU_OPT(d[10], "", "solid-rays", "N", bu_opt_int, &solid_rays, "Slowest sampled attempts per solid (10, 0 disables)");
    BU_OPT(d[11], "", "solid-live-ms", "N", bu_opt_int, &solid_live_ms, "Per-solid ranking refresh in ms (250, 0 terminal only)");
    BU_OPT_NULL(d[12]);

    /* bu_opt_parse reorders its input. Preserve the command for POST. */
    std::vector<const char *> args(argv + 1, argv + argc);
    args.push_back(nullptr);
    struct bu_vls *out = gedp->ged_result_str;
    int count = bu_opt_parse(out, argc - 1, args.data(), d);
    if (count < 0)
	return BRLCAD_ERROR;
    if (help) {
	char *desc = bu_opt_describe(d, nullptr);
	bu_vls_printf(out, "Usage: analyze hotshot [options] [object ...]\n"
		"With no objects, profile the displayed geometry.\n%s", desc ? desc : "");
	if (desc)
	    bu_free(desc, "hotshot help");
	return BRLCAD_OK;
    }
    GED_CHECK_DATABASE_OPEN(gedp, BRLCAD_ERROR);
    if (top_rays < 0 || top_rays > ANALYZE_HOTSHOT_MAX_RAYS) {
	bu_vls_printf(out, "Require --top-rays between 0 and %d.\n", ANALYZE_HOTSHOT_MAX_RAYS);
	return BRLCAD_ERROR;
    }
    if (top_solids < 0 || top_solids > ANALYZE_HOTSHOT_MAX_SOLIDS || solid_rays < 0 || solid_rays > ANALYZE_HOTSHOT_MAX_SOLID_RAYS) {
	bu_vls_printf(out, "Require --top-solids in 0..100 and --solid-rays in 0..64.\n");
	return BRLCAD_ERROR;
    }
    if (live_ms < 0 || solid_live_ms < 0) {
	bu_vls_printf(out, "Require a nonnegative live update interval.\n");
	return BRLCAD_ERROR;
    }
    if (top <= 0 || rays <= 0 || batch <= 0 || workers < 0 || workers > MAX_PSW ||
	    rate < 0 || (!rate && !report)) {
	bu_vls_printf(out, "Require positive top, rays and batch, 0..%d workers and a nonnegative timing interval (0 requires --report).\n", MAX_PSW);
	return BRLCAD_ERROR;
    }
    try {
	Profile p;
	p.gedp = gedp;
	p.report = report != 0;
	p.top = top;
	p.update_seconds = live_ms / 1000.0;
	p.options = {(size_t)rays, (size_t)batch, (size_t)workers, (size_t)rate, rate ? (size_t)top_rays : 0,
	    rate ? (size_t)top_solids : 0, rate ? (size_t)solid_rays : 0, (size_t)solid_live_ms};
	if (!select_roots(p, count, args.data()))
	    return BRLCAD_ERROR;
	return run_profile(p);
    } catch (const std::exception &e) {
	bu_vls_printf(out, "Hotshot failed: %s\n", e.what());
	return BRLCAD_ERROR;
    }
}

/*
 * Local Variables:
 * tab-width: 8
 * mode: C++
 * indent-tabs-mode: t
 * c-file-style: "stroustrup"
 * End:
 * ex: shiftwidth=4 tabstop=8
 */
