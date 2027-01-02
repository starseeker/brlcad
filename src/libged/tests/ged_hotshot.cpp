/*                      G E D _ H O T S H O T . C P P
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

/** @file libged/tests/ged_hotshot.cpp
 * Check reports and command-owner delivery on a subtractive region.
 */

#include "common.h"

#include <cmath>
#include <map>
#include <cstdio>
#include <string>
#include <thread>
#include <vector>

#include "bu/app.h"
#include "bu/file.h"
#include "bu/path.h"
#include "ged.h"
#include "ged/scene.h"
#include "ged/hotshot.h"
#include "wdb.h"
#include "../../libbu/json.hpp"

namespace {

using Json = nlohmann::json;

struct Events {
    std::thread::id owner;
    int pre = 0;
    int post = 0;
    int running = 0;
    int live_solids = 0, pending_solids = 0;
    int terminal = 0;
    int status = BRLCAD_ERROR;
    bool cancel = false;
    bool valid = true;
    std::string result;
    struct ged *session = nullptr;
    std::vector<std::string> names;
    std::vector<uint64_t> times;
    size_t previous_batch = 0;
    bool fail = false;
};


static int
dispatch(void *data, ged_exec_owner_task_t task, void *arg)
{
    auto &events = *static_cast<Events *>(data);
    int status = BRLCAD_ERROR;
    std::thread owner([&]() {
	events.owner = std::this_thread::get_id();
	status = task(arg);
	events.valid &= !ged_hotshot_current(events.session);
    });
    owner.join();
    events.owner = {};
    return status;
}


static int
before(int argc, const char **argv, void *context, void *data)
{
    auto &e = *static_cast<Events *>(data);
    ++e.pre;
    e.names.clear();
    e.times.clear();
    e.previous_batch = 0;
    e.valid &= !ged_hotshot_current(e.session);
    e.valid &= e.owner == std::this_thread::get_id() && argc >= 2 &&
	BU_STR_EQUAL(argv[1], "hotshot") && !ged_exec_cancel_requested(static_cast<struct ged *>(context));
    return BRLCAD_OK;
}


static int
progress(int argc, const char **argv, void *context, void *data)
{
    auto &e = *static_cast<Events *>(data);
    auto *gedp = static_cast<struct ged *>(context);
    if (e.owner != std::this_thread::get_id() || e.pre != e.post + 1 ||
	    argc != 4 || !BU_STR_EQUAL(argv[0], "analyze") || !BU_STR_EQUAL(argv[1], "hotshot"))
	return BRLCAD_ERROR;
    const auto event = Json::parse(argv[3], nullptr, false);
    if (event.is_discarded() || event.at("schema") != "brlcad.hotshot.progress.v1" ||
	    event.at("state") != argv[2] || event.at("solids").size() > 1)
	return BRLCAD_ERROR;
    /* The compact event has one leader. Even the other solid must be
     * present at every step, indexed independently of rank. */
    auto *update = ged_hotshot_current(gedp);
    if (!update || !update->snapshot || !update->options || ged_hotshot_current(nullptr))
	return BRLCAD_ERROR;
    const auto &s = *update->snapshot;
    if (s.solid_count != 2 || s.region_count != 1 || s.rays != event.at("rays") ||
	    update->options->rays != event.at("ray_budget") || s.batch != event.at("batch"))
	return BRLCAD_ERROR;
    if (e.previous_batch && s.state != ANALYZE_HOTSHOT_CANCELLED)
	e.valid &= s.batch == e.previous_batch + 1;
    e.previous_batch = s.batch;
    e.valid &= s.regions[0].tree_leaves == 2 && s.regions[0].disk_bytes > 0;
    for (size_t i = 0; i < s.solid_count; ++i) {
	const auto &solid = s.solids[i];
	if (e.names.size() == i) {
	    e.names.emplace_back(solid.name);
	    e.times.push_back(0);
	}
	e.valid &= e.names[i] == solid.name && e.times[i] <= solid.shot.elapsed_ns;
	e.valid &= solid.disk_bytes > 0 && solid.type && solid.shot.min_ns <= solid.shot.max_ns;
	e.times[i] = solid.shot.elapsed_ns;
    }
    if (s.state == ANALYZE_HOTSHOT_RUNNING && s.solid_ray_count) {
        ++e.live_solids;
        e.valid &= s.solid_ray_revision > 0 && s.solid_ray_rays <= s.rays;
        for (size_t i = 0; i < s.solid_ray_count; ++i) {
            const auto &candidate = s.solid_rays[i];
            e.valid &= candidate.solid < s.solid_count && candidate.shot.id < s.solid_ray_rays &&
                candidate.overall_ns >= candidate.shot.elapsed_ns;
            if (!candidate.reconstructed) {
                ++e.pending_solids;
                e.valid &= candidate.shot.repeat_ns == 0;
            }
            for (size_t j = 0; j < candidate.shot.segment_count; ++j) {
                const auto &segment = candidate.shot.segments[j];
                e.valid &= segment.in_mm < segment.out_mm;
                point_t entry;
                VJOIN1(entry, candidate.shot.origin, segment.in_mm, candidate.shot.direction);
                double radius = BU_STR_EQUAL(s.solids[candidate.solid].name, "outer.s") ? 10 : 6;
                e.valid &= NEAR_EQUAL(MAGNITUDE(entry), radius, 1.0e-6);
            }
        }
    }
    if (e.fail)
        return BRLCAD_ERROR;
    if (event.at("state") == "running") {
	++e.running;
	if (e.cancel)
	    e.valid &= ged_exec_cancel_request(gedp) != 0;
    } else {
	++e.terminal;
	e.valid &= event.at("state") == (e.cancel ? "cancelled" : "complete");
    }
    return BRLCAD_OK;
}


static int
after(int UNUSED(argc), const char **UNUSED(argv), void *context, void *data)
{
    auto &e = *static_cast<Events *>(data);
    auto *gedp = static_cast<struct ged *>(context);
    ++e.post;
    e.valid &= !ged_hotshot_current(gedp);
    e.valid &= e.owner == std::this_thread::get_id() && e.pre == e.post;
    e.status = ged_results_ret(gedp->ged_results);
    e.result = bu_vls_cstr(gedp->ged_result_str);
    return BRLCAD_OK;
}


static bool
fixture(struct rt_wdb *db)
{
    point_t center = VINIT_ZERO;
    const char densities[] = "7 2.0 Test material\n";
    struct wmember members;
    BU_LIST_INIT(&members.l);
    return !mk_sph(db, "outer.s", center, 10) && !mk_sph(db, "hole.s", center, 6) &&
	mk_addmember("outer.s", &members.l, nullptr, WMOP_UNION) &&
	mk_addmember("hole.s", &members.l, nullptr, WMOP_SUBTRACT) &&
	!mk_lrcomb(db, "shell.r", &members, 1, nullptr, nullptr, nullptr, 1, 0, 7, 50, 0) &&
	!mk_binunif(db, "_DENSITIES", densities, WDB_BINUNIF_UINT8, sizeof(densities) - 1);
}


#define CHECK(test) do { if (!(test)) { \
    std::fprintf(stderr, "hotshot check failed at line %d: %s\n%s\n", __LINE__, #test, \
	bu_vls_cstr(gedp->ged_result_str)); return false; } } while (0)

static bool
exercise(struct ged *gedp)
{
    Events e;
    e.session = gedp;
    CHECK(ged_exec_owner_dispatch_set(gedp, dispatch, &e));
    CHECK(!ged_clbk_set(gedp, "analyze", BU_CLBK_PRE, before, &e));
    CHECK(!ged_clbk_set(gedp, "analyze", BU_CLBK_DURING, progress, &e));
    CHECK(!ged_clbk_set(gedp, "analyze", BU_CLBK_POST, after, &e));
    auto run = [gedp](std::vector<const char *> args) {
	return ged_exec(gedp, (int)args.size(), args.data());
    };
    const std::vector<const char *> args = {"analyze", "hotshot", "--report", "--batch", "512",
	"--rays", "2049", "--live-ms", "0", "-n", "1", "-P", "2", "shell.r", "/shell.r"};
    e.cancel = true;
    CHECK(run(args) == BRLCAD_ERROR && e.status == BRLCAD_ERROR);
    CHECK(e.valid && e.pre == 1 && e.post == 1 && e.running == 1 && e.terminal == 1);
    auto report = Json::parse(e.result);
    CHECK(report.at("state") == "cancelled" && report.at("rays") == 512 && report.at("history").size() == 1);
    e.cancel = false;
    CHECK(run(args) == BRLCAD_OK && e.status == BRLCAD_OK);
    CHECK(e.valid && e.pre == 2 && e.post == 2 && e.running == 5 && e.terminal == 2);
    report = Json::parse(e.result);
    CHECK(report.at("schema") == "brlcad.hotshot.v1" && report.at("state") == "complete");
    CHECK(report.at("roots").size() == 1 && report.at("timed_rays") == 2049);
    CHECK(report.at("history").size() == 5 && report.at("history").back().at("rays") == 2049);
    CHECK(report.at("solids").size() == 2 && report.at("regions").size() == 1);
    CHECK(report.at("slow_rays").size() == 50 && report.at("options").at("top_rays") == 50);
    for (const auto &shot : report.at("slow_rays")) {
	CHECK(shot.at("id") < 2049 && shot.at("reconstructed") == true);
	CHECK(shot.at("origin_mm").size() == 3 && shot.at("direction").size() == 3);
	for (const auto &segment : shot.at("segments")) {
	    CHECK(segment.at("region") == 0 && segment.at("path") == "/shell.r");
	    CHECK(segment.at("in_mm") < segment.at("out_mm"));
	    CHECK(segment.at("obliq_in_deg") >= 0 && segment.at("obliq_in_deg") <= 90);
	}
    }
    CHECK(e.live_solids >= 2 && e.pending_solids > 0);
    CHECK(report.at("solid_live").at("updates") >= 2);
    CHECK(report.at("options").at("solid_live_ms") == 250);
    CHECK(report.at("solid_slow_rays").size() == 20);
    std::map<size_t, std::pair<uint64_t, size_t>> solid_order;
    for (const auto &shot : report.at("solid_slow_rays")) {
	size_t solid = shot.at("solid");
	uint64_t ns = shot.at("elapsed_ns");
	CHECK(shot.at("overall_ns").get<uint64_t>() >= ns);
	CHECK(shot.at("id") < 2049 && shot.at("reconstructed") == true);
	if (solid_order.count(solid)) CHECK(solid_order[solid].first >= ns);
	solid_order[solid].first = ns;
	++solid_order[solid].second;
	const auto &segments = shot.at("segments");
	CHECK(shot.at("hit") == !segments.empty());
	CHECK(shot.at("entries") == segments.size() && shot.at("exits") == segments.size());
	double length = 0;
	double radius = shot.at("name") == "outer.s" ? 10.0 : 6.0;
	for (const auto &segment : segments) {
	    double a = segment.at("in_mm"), b = segment.at("out_mm");
	    CHECK(a < b);
	    length += b - a;
	    for (double distance : {a, b}) {
		double squared = 0;
		for (size_t axis = 0; axis < 3; ++axis) {
		    double point = shot.at("origin_mm")[axis].get<double>() + distance * shot.at("direction")[axis].get<double>();
		    squared += point * point;
		}
		CHECK(std::abs(squared - radius * radius) < 1.0e-6);
	    }
	}
	CHECK(std::abs(shot.at("length_mm").get<double>() - length) < 1.0e-8);
    }
    CHECK(solid_order.size() == 2 && solid_order.begin()->second.second == 10);
    const auto &region_row = report.at("regions").front();
    CHECK(region_row.at("calls") > 0 && region_row.at("timed_calls") == region_row.at("calls"));
    CHECK(region_row.at("tree_leaves") == 2 && region_row.at("disk_bytes") > 0);
    CHECK(region_row.at("min_ns") <= region_row.at("mean_ns") && region_row.at("mean_ns") <= region_row.at("max_ns"));
    CHECK(region_row.at("mean_ns").is_number() && region_row.at("volume_mm3") > 0);
    CHECK(std::abs(region_row.at("mass_g").get<double>() - report.at("volume_mm3").get<double>() * 0.001) < 1e-9);
    for (const auto &row : report.at("solids")) {
	CHECK(row.at("region_ids").front() == region_row.at("id") && row.at("positive") > 0);
	CHECK(row.at("disk_bytes") > 0 && row.at("min_ns") <= row.at("mean_ns") && row.at("mean_ns") <= row.at("max_ns"));
	CHECK(row.at("elapsed_ns") == e.times.at(row.at("id").get<size_t>()));
    }

    CHECK(run({"analyze", "hotshot", "--rays", "1024", "-n", "1", "shell.r"}) == BRLCAD_OK);
    CHECK(e.result.find("Mean ns/test") != std::string::npos && e.result.find("shell.r") != std::string::npos);
    CHECK((e.result.find("outer.s") == std::string::npos) != (e.result.find("hole.s") == std::string::npos));
    CHECK(run({"analyze", "hotshot", "--batch", "0", "shell.r"}) == BRLCAD_ERROR);
    CHECK(run({"analyze", "hotshot", "shell.r", "missing"}) == BRLCAD_ERROR);
    CHECK(run({"analyze", "hotshot"}) == BRLCAD_ERROR);
    CHECK(e.valid && e.pre == 6 && e.post == 6 && e.terminal == 3);
    e.fail = true;
    CHECK(run(args) == BRLCAD_ERROR && e.result.find("callback failed") != std::string::npos);
    CHECK(e.valid && e.pre == 7 && e.post == 7 && e.terminal == 3);
    CHECK(ged_exec_owner_dispatch_set(gedp, nullptr, nullptr));
    gedp->ged_skip_clbks = 1;
    CHECK(run({"analyze", "hotshot", "--top-rays", "4097", "shell.r"}) == BRLCAD_ERROR);
    CHECK(run({"analyze", "hotshot", "--top-rays", "-1", "shell.r"}) == BRLCAD_ERROR);
    CHECK(run({"analyze", "hotshot", "--report", "--top-rays", "7", "--rays", "128", "shell.r"}) == BRLCAD_OK);
    report = Json::parse(bu_vls_cstr(gedp->ged_result_str));
    CHECK(report.at("slow_rays").size() == 7);
    CHECK(run({"analyze", "hotshot", "--report", "--top-rays", "0", "--top-solids", "1",
	    "--solid-rays", "3", "--rays", "128", "shell.r"}) == BRLCAD_OK);
    report = Json::parse(bu_vls_cstr(gedp->ged_result_str));
    CHECK(report.at("slow_rays").empty() && report.at("solid_slow_rays").size() == 3);
    for (const auto &row : report.at("solid_slow_rays"))
	CHECK(row.at("solid") == report.at("solid_slow_rays").front().at("solid"));
    CHECK(run({"analyze", "hotshot", "--report", "--solid-rays", "0", "--rays", "64", "shell.r"}) == BRLCAD_OK);
    CHECK(Json::parse(bu_vls_cstr(gedp->ged_result_str)).at("solid_slow_rays").empty());
    CHECK(run({"analyze", "hotshot", "--report", "--top-solids", "0", "--rays", "64", "shell.r"}) == BRLCAD_OK);
    CHECK(Json::parse(bu_vls_cstr(gedp->ged_result_str)).at("solid_slow_rays").empty());
    CHECK(run({"analyze", "hotshot", "--top-solids", "101", "shell.r"}) == BRLCAD_ERROR);
    CHECK(run({"analyze", "hotshot", "--solid-rays", "65", "shell.r"}) == BRLCAD_ERROR);
    CHECK(ged_scene_initialize(gedp));
    const char *paths[] = {"shell.r"};
    struct ged_scene_draw_request req;
    ged_scene_draw_request_init(&req);
    req.view = gedp->ged_gvp;
    req.paths = paths;
    req.path_count = 1;
    CHECK(ged_scene_draw(gedp, &req, nullptr) == GED_SCENE_OK);
    CHECK(run({"analyze", "hotshot", "--report", "--time-one-in", "0", "--rays", "513",
	    "--batch", "1", "-P", "1"}) == BRLCAD_OK);
    report = Json::parse(bu_vls_cstr(gedp->ged_result_str));
    CHECK(report.at("slow_rays").empty() && report.at("solid_slow_rays").empty());
    CHECK(report.at("selection") == "display" && report.at("roots").front() == "shell.r");
    CHECK(report.at("history").size() <= 256 && report.at("history").back().at("rays") == 513);
    CHECK(!report.at("timed_rays").get<size_t>() && report.at("solids").front().at("mean_ns").is_null());
    CHECK(report.at("solids").front().at("min_ns").is_null() && report.at("regions").front().at("max_ns").is_null());
    CHECK(e.pre == 7 && e.post == 7 && e.terminal == 3);
    return true;
}

} // namespace


int
main(int UNUSED(argc), char **argv)
{
    bu_setprogname(argv[0]);
    char path[MAXPATHLEN] = {};
    FILE *temp = bu_temp_file(path, sizeof(path));
    if (!temp)
	return 1;
    fclose(temp);
    struct rt_wdb *db = wdb_fopen(path);
    if (!db)
	return 1;
    bool ok = fixture(db);
    wdb_close(db);
    struct ged *gedp = ged_open("db", path, 1);
    ok = ok && gedp && exercise(gedp);
    if (gedp)
	ged_close(gedp);
    bu_file_delete(path);
    return ok ? 0 : 1;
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
