/*                      O B O L _ S T R E S S . C P P
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 *
 * SPDX-License-Identifier: LGPL-2.1-or-later
 */
/** @file obol_stress.cpp
 *
 * Exercise the production headless display with deterministic fixtures.
 * Run without arguments to retain process-wide state between scenarios.
 */

#include "common.h"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <limits>
#include <map>
#include <memory>
#include <string>
#include <thread>
#include <utility>
#include <vector>
#if defined(__linux__)
#  include <unistd.h>
#endif

#include "bu/app.h"
#include "bu/env.h"
#include "bu/process.h"
#include "bu/file.h"
#include "bu/log.h"
#include "bu/str.h"
#include "bu/vls.h"
#include "ged.h"
#include "ged/draw.h"
#include "ged/event.h"
#include "ged/selection.h"
#include "ged/view.h"
#include "rt/geom.h"
#include "wdb.h"

#include <Inventor/SbViewportRegion.h>
#include <Inventor/SoDB.h>
#include <Inventor/SoPickedPoint.h>
#include <Inventor/actions/SoRayPickAction.h>

#include "BObol/BDrawCache.h"
#include "BObol/BLodService.h"
#include "BObol/BMeshLodCache.h"
#include "BObol/BPickDetail.h"
#include "BObol/BDisplayEndpoint.h"
#include "BObol/BSceneController.h"
#include "BObol/BViewController.h"
#include "BObol/BViewLod.h"
#include "ged/display_obol_private.h"
#include "../../draw_obol_manifest.hpp"
#include "view_test_util.h"


static constexpr int STRESS_NUM_SUBASSEMBLIES = 12;
static constexpr int STRESS_LEAVES_PER_SUB = 20;
static constexpr int STRESS_RENDER_SIZE = 128;
static constexpr double ASSEMBLY_SPACING = 30.0;
static constexpr double ASSEMBLY_RISE = 10.0;
static constexpr double BOX_HALF_WIDTH = 1.4;
static constexpr size_t RSS_GROWTH_LIMIT = 64u * 1024u * 1024u;

extern "C" void
stress_changed_callback(struct db_i *dbip, struct directory *dp,
    int mode, void *u_data)
{
    struct ged *gedp = static_cast<struct ged *>(u_data);
    const char *name = dp ? dp->d_namep : NULL;

    if (dbip && dp && dp->d_minor_type == DB5_MINORTYPE_BRLCAD_BOT)
	(void)bobol_mesh_lod_cache_invalidate(dbip, dp->d_namep, NULL);

    switch (mode) {
	case 0:
	    ged_event_notify_object_modified(gedp, name, 1, NULL);
	    break;
	case 1:
	    ged_event_notify_object_added(gedp, name, NULL);
	    break;
	case 2:
	    ged_event_notify_object_removed(gedp, name, NULL);
	    break;
	default:
	    break;
    }
}

static void
close_monitored_database(struct ged *gedp)
{
    db_rm_changed_clbk(gedp->dbip, stress_changed_callback, gedp);
    ged_close(gedp);
}

static std::unique_ptr<struct ged, decltype(&ged_close)>
open_stress_database(const char *path, bool monitor_changes = false)
{
    auto *gedp = ged_open("db", path, 1);
    if (gedp && monitor_changes &&
	    db_add_changed_clbk(gedp->dbip, stress_changed_callback, gedp) != 0) {
	bu_log("FAIL cannot monitor database changes for %s\n", path);
	ged_close(gedp);
	gedp = NULL;
    }
    return {gedp, monitor_changes ? close_monitored_database : ged_close};
}

static int
run_cmd(struct ged *gedp, const std::vector<const char *> &args)
{
    std::vector<const char *> argv = args;
    argv.push_back(NULL);
    const int result = ged_exec(gedp, static_cast<int>(args.size()), argv.data());
    if (result != BRLCAD_OK) {
	bu_log("FAIL command:");
	for (const char *word : args)
	    bu_log(" %s", word);
	bu_log(" (%s)\n", bu_vls_cstr(gedp->ged_result_str));
    }
    return result;
}

static SoDB::ContextManager *
stress_context_manager(void)
{
    static SoDB::ContextManager *manager = SoDB::createOSMesaContextManager();
    return manager;
}

static BObolViewController *
stress_controller(struct ged_view_context *view)
{
    return static_cast<BObolViewController *>(bobol_display_endpoint_controller(
		ged_view_context_obol_endpoint_get(view)));
}

static bool
render_one_frame(struct ged *gedp, struct ged_view_context *view,
    size_t *nonzero_out = NULL, std::vector<unsigned char> *pixels = NULL)
{
    if (!gedp || !view)
	return false;
    BObolViewController *controller = stress_controller(view);
    if (!controller)
	return false;

    if (!controller->syncCameraFromViewContext(view))
	return false;

    const int width = STRESS_RENDER_SIZE;
    const int height = STRESS_RENDER_SIZE;
    unsigned char *rgb = NULL;
    BObolProgressiveStatus status;
    if (controller->renderToImage(&rgb, 0, 0, NULL,
	    stress_context_manager(), &status) != BRLCAD_OK) {
	if (rgb)
	    bu_free(rgb, "stress render rgb");
	bu_log("FAIL: renderToImage failed\n");
	return false;
    }
    size_t nonzero = 0;
    if (!rgb)
	return false;
    const size_t bytes = (size_t)width * height * 3;
    if (pixels)
	pixels->assign(rgb, rgb + bytes);
    for (size_t i = 0; i < bytes; i += 3) {
	if (rgb[i] || rgb[i + 1] || rgb[i + 2])
	    nonzero++;
    }
    bu_free(rgb, "stress render rgb");
    controller->noteFramePresented();
    if (nonzero_out)
	*nonzero_out = nonzero;
    return true;
}

static bool
drain_and_verify_nonempty(struct ged *gedp, struct ged_view_context *view,
    const char *label)
{
    if (!draw_test_obol_progressive_drain(gedp, view, 2000, 1)) {
	BObolViewController *controller = stress_controller(view);
	if (controller) {
	    const BObolHostWorkSnapshot snap = controller->getHostWorkSnapshot();
	    bu_log("FAIL [%s]: progressive realization did not converge "
		   "(host_flags=0x%x reason=\"%s\" pending_pump=%d pending_render=%d)\n",
		   label, snap.flags, controller->getRenderReason().getString(),
		   controller->hasProgressiveWorkPending() ? 1 : 0,
		   controller->isRenderRequested() ? 1 : 0);
	    if (controller->getRenderSceneRoot()) {
		BObolSceneController scene(controller->getRenderSceneRoot());
		const int sc = scene.getDatabaseSourceCount();
		for (int i = 0; i < sc; ++i) {
		    BObolDatabaseSourceSummary sum;
		    if (!scene.getDatabaseSourceSummary(i, sum))
			continue;
		    SoBRLDatabaseSource *src =
			scene.findDatabaseSourceInstance(sum.instanceKey.getString());
		    bu_log("  source[%d]: path=%s key=%s status=%d overview=%d count=%d expected=%zu\n",
			i, sum.path.getString(), sum.instanceKey.getString(),
			src ? src->realizationStatus.getValue() : -1,
			src ? (src->hasCompactOverviewPlaceholder() ? 1 : 0) : -1,
			src ? src->getCompactInstanceCount() : -1,
			src ? src->getCompactExpectedInstanceCount() : 0);
		}
	    }
	} else {
	    bu_log("FAIL [%s]: progressive realization did not converge\n", label);
	}
	return false;
    }
    size_t nonzero = 0;
    if (!render_one_frame(gedp, view, &nonzero)) {
	bu_log("FAIL [%s]: converged render failed\n", label);
	return false;
    }
    if (nonzero == 0) {
	bu_log("FAIL [%s]: converged render produced blank image\n", label);
	return false;
    }
    return true;
}

static int
count_realized_shapes(struct ged_view_context *view)
{
    BObolViewController *controller = stress_controller(view);
    if (!controller || !controller->getRenderSceneRoot())
	return -1;
    BObolSceneController scene(controller->getRenderSceneRoot());
    return scene.getRealizedShapeSummaryCount();
}

static bool
clear_and_verify(struct ged *gedp, struct ged_view_context *view)
{
    if (run_cmd(gedp, {"Z"}) != BRLCAD_OK ||
	    !draw_test_obol_progressive_drain(gedp, view, 2000, 1))
	return false;
    auto *controller = stress_controller(view);
    if (!controller || !controller->getViewLodState())
	return false;
    auto *service = controller->getLodService();
    auto *lod = controller->getViewLodState();
    if (count_realized_shapes(view) || lod->hasCadPresentationAssemblies() ||
	    lod->estimateDisplayMeshBytes() || (service && !service->workStatus().isIdle())) {
	bu_log("FAIL residual work after Z: shapes=%d presentations=%d bytes=%zu\n",
	    count_realized_shapes(view), (int)lod->hasCadPresentationAssemblies(),
	    lod->estimateDisplayMeshBytes());
	return false;
    }
    return true;
}

static bool
scene_contains_name(struct ged_view_context *view, const char *needle)
{
    BObolViewController *controller = stress_controller(view);
    if (!controller || !controller->getRenderSceneRoot() || !needle)
	return false;
    BObolSceneController scene(controller->getRenderSceneRoot());
    const int count = scene.getRealizedShapeSummaryCount();
    for (int i = 0; i < count; ++i) {
	BObolRealizedShapeSummary summary;
	if (!scene.getRealizedShapeSummary(i, summary) || !summary.valid)
	    continue;
	if (strstr(summary.path.getString(), needle) != NULL)
	    return true;
    }
    return false;
}

/* Small direct meshes exercise occurrence churn independently of PoP. */
static bool
make_box_bot(struct rt_wdb *wdbp, const char *name,
    double cx, double cy, double cz, double half)
{
    const fastf_t x0 = cx - half, x1 = cx + half;
    const fastf_t y0 = cy - half, y1 = cy + half;
    const fastf_t z0 = cz - half, z1 = cz + half;
    fastf_t verts[8 * 3] = {
	x0, y0, z0,  x1, y0, z0,  x1, y1, z0,  x0, y1, z0,
	x0, y0, z1,  x1, y0, z1,  x1, y1, z1,  x0, y1, z1
    };
    int faces[12 * 3] = {
	0, 2, 1,  0, 3, 2,
	4, 5, 6,  4, 6, 7,
	0, 1, 5,  0, 5, 4,
	2, 3, 7,  2, 7, 6,
	0, 4, 7,  0, 7, 3,
	1, 2, 6,  1, 6, 5
    };
    return mk_bot(wdbp, name, RT_BOT_SOLID, RT_BOT_CCW, 0,
	8, 12, verts, faces, NULL, NULL) == 0;
}

static bool
create_assembly(const char *path, bool reuse_mesh)
{
    std::unique_ptr<struct rt_wdb, decltype(&wdb_close)> wdb(
	wdb_fopen(path), wdb_close);
    if (!wdb)
	return false;

    struct wmember top_members;
    BU_LIST_INIT(&top_members.l);

    for (int s = 0; s < STRESS_NUM_SUBASSEMBLIES; ++s) {
	struct wmember sub_members;
	BU_LIST_INIT(&sub_members.l);
	char sub_name[32];
	snprintf(sub_name, sizeof(sub_name), "sub_%02d.c", s);

	for (int l = 0; l < STRESS_LEAVES_PER_SUB; ++l) {
	    char leaf_name[48];
	    const double cx = (s % 4) * ASSEMBLY_SPACING + (l % 5) * 4.5;
	    const double cy = (s / 4) * ASSEMBLY_SPACING + (l / 5) * 4.5;
	    const double cz = (s % 3) * ASSEMBLY_RISE + (l % 2) * 3.0;

	    mat_t placement = MAT_INIT_IDN;
	    const bool shared = reuse_mesh && s == 1 && l == 0;
	    if (shared) {
		/* Reflect a second occurrence of the edited mesh across YZ. */
		bu_strlcpy(leaf_name, "bot_00_00.s", sizeof(leaf_name));
		placement[0] = -1;
		MAT_DELTAS(placement, cx, cy, cz);
	    } else if (l < 16) {
		snprintf(leaf_name, sizeof(leaf_name), "bot_%02d_%02d.s", s, l);
		if (!make_box_bot(wdb.get(), leaf_name, cx, cy, cz, BOX_HALF_WIDTH)) {
		    mk_freemembers(&sub_members.l);
		    mk_freemembers(&top_members.l);
		    return false;
		}
	    } else {
		snprintf(leaf_name, sizeof(leaf_name), "sph_%02d_%02d.s", s, l);
		point_t center;
		VSET(center, cx, cy, cz);
		if (mk_sph(wdb.get(), leaf_name, center, 1.3) != 0) {
		    mk_freemembers(&sub_members.l);
		    mk_freemembers(&top_members.l);
		    return false;
		}
	    }
	    if (!mk_addmember(leaf_name, &sub_members.l, shared ? placement : NULL, WMOP_UNION)) {
		mk_freemembers(&sub_members.l);
		mk_freemembers(&top_members.l);
		return false;
	    }
	}

	unsigned char rgb[3] = {
	    static_cast<unsigned char>(60 + ((s * 37) % 180)),
	    static_cast<unsigned char>(80 + ((s * 53) % 160)),
	    static_cast<unsigned char>(100 + ((s * 71) % 140))
	};
	if (mk_comb(wdb.get(), sub_name, &sub_members.l, 1, NULL, NULL, rgb,
		1000 + s, 0, 1, 100, 0, 0, 0) != 0) {
	    mk_freemembers(&top_members.l);
	    return false;
	}
	if (!mk_addmember(sub_name, &top_members.l, NULL, WMOP_UNION)) {
	    mk_freemembers(&top_members.l);
	    return false;
	}
    }

    return mk_comb(wdb.get(), "all.g", &top_members.l, 0, NULL, NULL, NULL,
	0, 0, 0, 0, 0, 0, 0) == 0;
}

static bool
create_stress_fixture(const char *path)
{
    return create_assembly(path, false);
}

static bool
create_replay_fixture(const char *path)
{
    return create_assembly(path, true);
}

static bool
test_concurrent_db_mutations(const char *db_path)
{
    bu_log("RUN stress: concurrent_db_mutations\n");
    auto gedp = open_stress_database(db_path, true);
    if (!gedp) {
	bu_log("FAIL [concurrent_db_mutations]: could not open %s\n", db_path);
	return false;
    }


    struct ged_view_context *view = ged_view_active_ctx(gedp.get());
    if (draw_test_obol_view_init(gedp.get(), view,
	    STRESS_RENDER_SIZE, STRESS_RENDER_SIZE) != BRLCAD_OK)
	return false;

    if (run_cmd(gedp.get(), {"draw", "-m1", "all.g"}) != BRLCAD_OK ||
	    run_cmd(gedp.get(), {"autoview"}) != BRLCAD_OK)
	return false;
    /* Step a single frame so deferred realization & LoD workers are active. */
    if (!render_one_frame(gedp.get(), view))
	return false;

    /* Mutate live database while workers are mid-flight: mater, in, comb, mv, kill. */
    if (run_cmd(gedp.get(), {"mater", "sub_00.c", "plastic", "200", "40", "40", "0"}) != BRLCAD_OK)
	return false;
    if (!render_one_frame(gedp.get(), view))
	return false;

    if (run_cmd(gedp.get(), {"in", "added_live.s", "sph", "0", "0", "0", "5"}) != BRLCAD_OK)
	return false;
    if (run_cmd(gedp.get(), {"comb", "sub_01.c", "u", "added_live.s"}) != BRLCAD_OK)
	return false;
    if (!render_one_frame(gedp.get(), view))
	return false;

    if (run_cmd(gedp.get(), {"mv", "bot_02_00.s", "bot_02_00_renamed.s"}) != BRLCAD_OK)
	return false;
    if (!render_one_frame(gedp.get(), view))
	return false;

    if (run_cmd(gedp.get(), {"kill", "bot_03_00.s"}) != BRLCAD_OK)
	return false;
    if (run_cmd(gedp.get(), {"kill", "sub_11.c"}) != BRLCAD_OK)
	return false;
    if (!render_one_frame(gedp.get(), view))
	return false;

    if (!drain_and_verify_nonempty(gedp.get(), view, "concurrent_db_mutations"))
	return false;

    if (scene_contains_name(view, "sub_11.c") ||
	scene_contains_name(view, "bot_03_00.s")) {
	bu_log("FAIL [concurrent_db_mutations]: killed object remained in scene (sub_11=%d bot_03_00=%d)\n",
	    scene_contains_name(view, "sub_11.c") ? 1 : 0,
	    scene_contains_name(view, "bot_03_00.s") ? 1 : 0);
	return false;
    }

    if (!clear_and_verify(gedp.get(), view))
	return false;
    bu_log("PASS stress: concurrent_db_mutations\n");
    return true;
}

static bool
test_mode_and_transparency_churn(const char *db_path)
{
    bu_log("RUN stress: mode_and_transparency_churn\n");
    auto gedp = open_stress_database(db_path);
    if (!gedp)
	return false;

    struct ged_view_context *view = ged_view_active_ctx(gedp.get());
    if (draw_test_obol_view_init(gedp.get(), view,
	    STRESS_RENDER_SIZE, STRESS_RENDER_SIZE) != BRLCAD_OK)
	return false;

    const std::vector<std::vector<const char *>> transitions = {
	{"draw", "-m0", "all.g"},
	{"draw", "-m1", "all.g"},
	{"draw", "-m2", "all.g"},
	{"draw", "-m1", "-t", "0.35", "all.g"},
	{"draw", "-m1", "-t", "0.70", "all.g"},
	{"draw", "-m3", "sub_00.c", "sub_01.c"},
	{"draw", "-m1", "-t", "1.0", "all.g"}
    };

    for (size_t i = 0; i < transitions.size(); ++i) {
	if (run_cmd(gedp.get(), transitions[i]) != BRLCAD_OK) {
	    bu_log("FAIL [mode_and_transparency_churn]: transition %zu failed: %s\n",
		i, bu_vls_cstr(gedp->ged_result_str));
	    return false;
	}
	if (i == 0 && run_cmd(gedp.get(), {"autoview"}) != BRLCAD_OK)
	    return false;
	if (!render_one_frame(gedp.get(), view))
	    return false;
	if (!render_one_frame(gedp.get(), view))
	    return false;
    }

    if (!drain_and_verify_nonempty(gedp.get(), view, "mode_and_transparency_churn"))
	return false;

    if (!clear_and_verify(gedp.get(), view))
	return false;
    bu_log("PASS stress: mode_and_transparency_churn\n");
    return true;
}

static bool
test_quad_view_churn(const char *db_path)
{
    bu_log("RUN stress: quad_view_churn\n");
    auto gedp = open_stress_database(db_path);
    if (!gedp)
	return false;

    struct ged_view_set *view_set = ged_view_set_ctx(gedp.get());
    ged_view_set_context_remove(view_set, NULL);

    std::vector<struct ged_view_context *> views;
    for (int i = 0; i < 4; ++i) {
	char vname[16];
	snprintf(vname, sizeof(vname), "V%d", i);
	struct ged_view_context *v = ged_view_context_create_with_set(view_set);
	if (!v)
	    return false;
	if (i == 0)
	    ged_view_active_ctx_set(gedp.get(), v);
	bv_name_set(DRAW_TEST_BV(v), vname);
	ged_view_set_context_add(view_set, v);
	ged_view_context_owned_add(gedp.get(), v);
	if (draw_test_obol_view_init(gedp.get(), v,
		STRESS_RENDER_SIZE, STRESS_RENDER_SIZE) != BRLCAD_OK)
	    return false;
	views.push_back(v);
    }

    if (run_cmd(gedp.get(), {"view", "-V", "V0", "aet", "35", "25", "0"}) != BRLCAD_OK)
	return false;
    if (run_cmd(gedp.get(), {"view", "-V", "V1", "aet", "90", "0", "0"}) != BRLCAD_OK)
	return false;
    if (run_cmd(gedp.get(), {"view", "-V", "V2", "aet", "0", "90", "0"}) != BRLCAD_OK)
	return false;
    if (run_cmd(gedp.get(), {"view", "-V", "V3", "aet", "180", "25", "0"}) != BRLCAD_OK)
	return false;

    /* Shared-mode draw with interleaved mid-flight frames across all 4 views. */
    if (run_cmd(gedp.get(), {"draw", "-m1", "all.g"}) != BRLCAD_OK ||
	    run_cmd(gedp.get(), {"autoview"}) != BRLCAD_OK)
	return false;
    for (int round = 0; round < 3; ++round) {
	for (struct ged_view_context *v : views) {
	    if (!render_one_frame(gedp.get(), v))
		return false;
	}
    }

    /* Switch all 4 views to independent mode mid-flight and diverge content. */
    for (int i = 0; i < 4; ++i) {
	char vname[16];
	snprintf(vname, sizeof(vname), "V%d", i);
	if (run_cmd(gedp.get(), {"view", "independent", vname, "1"}) != BRLCAD_OK) {
	    bu_log("FAIL [quad_view_churn]: view independent %s 1 failed: %s\n",
		vname, bu_vls_cstr(gedp->ged_result_str));
	    return false;
	}
    }
    if (run_cmd(gedp.get(), {"Z", "-V", "V1"}) != BRLCAD_OK)
	return false;
    if (run_cmd(gedp.get(), {"draw", "-V", "V1", "-m0", "sub_00.c"}) != BRLCAD_OK)
	return false;
    if (run_cmd(gedp.get(), {"Z", "-V", "V2"}) != BRLCAD_OK)
	return false;
    if (run_cmd(gedp.get(), {"draw", "-V", "V2", "-m1", "-t", "0.4", "sub_01.c"}) != BRLCAD_OK)
	return false;
    for (struct ged_view_context *v : views) {
	if (!render_one_frame(gedp.get(), v))
	    return false;
    }

    /* Return to shared mode and converge all 4 views. */
    for (int i = 0; i < 4; ++i) {
	char vname[16];
	snprintf(vname, sizeof(vname), "V%d", i);
	if (run_cmd(gedp.get(), {"view", "independent", vname, "0"}) != BRLCAD_OK) {
	    bu_log("FAIL [quad_view_churn]: view independent %s 0 failed: %s\n",
		vname, bu_vls_cstr(gedp->ged_result_str));
	    return false;
	}
    }
    if (run_cmd(gedp.get(), {"Z"}) != BRLCAD_OK)
	return false;
    if (run_cmd(gedp.get(), {"draw", "-m1", "all.g"}) != BRLCAD_OK ||
	    run_cmd(gedp.get(), {"autoview"}) != BRLCAD_OK)
	return false;

    for (size_t i = 0; i < views.size(); ++i) {
	const std::string label = "quad_view_churn_V" + std::to_string(i);
	if (!drain_and_verify_nonempty(gedp.get(), views[i], label.c_str()))
	    return false;
    }

    if (run_cmd(gedp.get(), {"Z"}) != BRLCAD_OK)
	return false;
    for (struct ged_view_context *v : views) {
	if (!draw_test_obol_progressive_drain(gedp.get(), v, 2000, 1))
	    return false;
	if (count_realized_shapes(v) != 0) {
	    bu_log("FAIL [quad_view_churn]: leaked shapes after Z (%d)\n",
		count_realized_shapes(v));
	    return false;
	}
    }
    bu_log("PASS stress: quad_view_churn\n");
    return true;
}

static bool
test_cancellation_storms(const char *db_path)
{
    bu_log("RUN stress: cancellation_storms\n");
    auto gedp = open_stress_database(db_path);
    if (!gedp)
	return false;

    struct ged_view_context *view = ged_view_active_ctx(gedp.get());
    if (draw_test_obol_view_init(gedp.get(), view,
	    STRESS_RENDER_SIZE, STRESS_RENDER_SIZE) != BRLCAD_OK)
	return false;

    for (int cycle = 0; cycle < 10; ++cycle) {
	if (run_cmd(gedp.get(), {"draw", "-m1", "all.g"}) != BRLCAD_OK)
	    return false;
	if (cycle == 0 && run_cmd(gedp.get(), {"autoview"}) != BRLCAD_OK)
	    return false;
	if (!render_one_frame(gedp.get(), view))
	    return false;
	if (run_cmd(gedp.get(), {"erase", "sub_00.c", "sub_01.c"}) != BRLCAD_OK)
	    return false;
	if (!render_one_frame(gedp.get(), view))
	    return false;
	if (run_cmd(gedp.get(), {"Z"}) != BRLCAD_OK)
	    return false;
	if (!render_one_frame(gedp.get(), view))
	    return false;
    }

    if (run_cmd(gedp.get(), {"draw", "-m1", "all.g"}) != BRLCAD_OK ||
	    run_cmd(gedp.get(), {"autoview"}) != BRLCAD_OK)
	return false;
    if (!drain_and_verify_nonempty(gedp.get(), view, "cancellation_storms"))
	return false;

    if (!clear_and_verify(gedp.get(), view))
	return false;
    bu_log("PASS stress: cancellation_storms\n");
    return true;
}

static size_t
current_process_rss_bytes(void)
{
#if defined(__linux__)
    FILE *fp = std::fopen("/proc/self/statm", "r");
    if (!fp)
	return 0;
    unsigned long size_pages = 0;
    unsigned long resident_pages = 0;
    const int fields = std::fscanf(fp, "%lu %lu", &size_pages, &resident_pages);
    std::fclose(fp);
    if (fields != 2)
	return 0;
    const long page_size = sysconf(_SC_PAGESIZE);
    if (page_size <= 0)
	return 0;
    return static_cast<size_t>(resident_pages) * static_cast<size_t>(page_size);
#else
    return 0;
#endif
}

static bool
test_camera_zoom_and_selection_stress(const char *db_path)
{
    bu_log("RUN stress: camera_zoom_and_selection_stress\n");
    auto gedp = open_stress_database(db_path);
    if (!gedp)
	return false;

    struct ged_view_context *view = ged_view_active_ctx(gedp.get());
    if (draw_test_obol_view_init(gedp.get(), view,
	    STRESS_RENDER_SIZE, STRESS_RENDER_SIZE) != BRLCAD_OK)
	return false;

    BObolViewController *controller = stress_controller(view);
    if (!controller)
	return false;

    if (run_cmd(gedp.get(), {"draw", "-m1", "all.g"}) != BRLCAD_OK ||
	    run_cmd(gedp.get(), {"autoview"}) != BRLCAD_OK)
	return false;

    /* Drive continuous orbit and aggressive zoom-in/out inside an interactive
     * camera gesture while deferred realization and LoD cuts are mid-flight,
     * interleaved with selection/highlight mutations. */
    controller->beginLodInteraction();
    const struct {
	const char *az;
	const char *el;
	const char *size;
    } steps[] = {
	{"35", "25", "1200"},
	{"55", "30", "600"},
	{"80", "35", "200"},
	{"110", "40", "60"},
	{"145", "20", "25"},
	{"180", "15", "80"},
	{"215", "45", "250"},
	{"250", "35", "900"},
	{"290", "25", "120"},
	{"325", "10", "40"},
	{"15", "30", "300"},
	{"35", "25", "500"}
    };
    for (size_t i = 0; i < sizeof(steps) / sizeof(steps[0]); ++i) {
	const auto &step = steps[i];
	bool ok = run_cmd(gedp.get(), {"view", "aet", step.az, step.el, "0"}) == BRLCAD_OK &&
	    run_cmd(gedp.get(), {"view", "size", step.size}) == BRLCAD_OK;
	const char *branch = "all.g/sub_00.c";
	const char *leaf = "all.g/sub_01.c/bot_01_00.s";
	if (i == 2)
	    ok = ok && run_cmd(gedp.get(), {"select", "add", branch}) == BRLCAD_OK;
	else if (i == 5)
	    ok = ok && run_cmd(gedp.get(), {"select", "add", leaf}) == BRLCAD_OK;
	else if (i == 8)
	    ok = ok && run_cmd(gedp.get(), {"select", "rm", branch}) == BRLCAD_OK;
	else if (i == 10)
	    ok = ok && run_cmd(gedp.get(), {"select", "clear"}) == BRLCAD_OK;
	struct bu_vls listed = BU_VLS_INIT_ZERO;
	ged_selection_list_paths(gedp.get(), NULL, &listed);
	const bool group_selected = i >= 2 && i < 8;
	const bool leaf_selected = i >= 5 && i < 10;
	const size_t expected = group_selected + leaf_selected;
	ok = ok && (std::strstr(bu_vls_cstr(&listed), branch) != NULL) == group_selected &&
	    (std::strstr(bu_vls_cstr(&listed), leaf) != NULL) == leaf_selected;
	bu_vls_free(&listed);
	vect_t aet;
	bv_aet_get(aet, DRAW_TEST_BV(view));
	constexpr double tolerance = 1e-6;
	if (!ok || ged_selection_count(gedp.get(), NULL) != expected ||
		!NEAR_EQUAL(aet[0], std::atof(step.az), tolerance) ||
		!NEAR_EQUAL(aet[1], std::atof(step.el), tolerance) ||
		!NEAR_EQUAL(bv_size_get(DRAW_TEST_BV(view)), std::atof(step.size), tolerance) ||
		!render_one_frame(gedp.get(), view)) {
	    bu_log("FAIL camera/selection at step %zu (aet=%g,%g size=%g selected=%zu)\n",
		i, aet[0], aet[1], bv_size_get(DRAW_TEST_BV(view)), (size_t)ged_selection_count(gedp.get(), NULL));
	    controller->endLodInteraction();
	    return false;
	}
    }
    controller->endLodInteraction();

    if (run_cmd(gedp.get(), {"autoview"}) != BRLCAD_OK)
	return false;
    if (!drain_and_verify_nonempty(gedp.get(), view, "camera_zoom_and_selection_stress"))
	return false;

    if (!clear_and_verify(gedp.get(), view))
	return false;
    bu_log("PASS stress: camera_zoom_and_selection_stress\n");
    return true;
}

static bool
test_cross_session_cache_invalidation(const char *db_path)
{
    bu_log("RUN stress: cross_session_cache_invalidation\n");

    std::string identity;
    const auto manifest_present = [&](struct ged *gedp) {
	BObolDrawManifest description;
	bobol_draw_manifest_init(&description);
	return bobol_draw_manifest_cache_describe(gedp->dbip, identity.c_str(),
		&description) == BRLCAD_OK && description.coverageBoundsValid &&
	    description.occurrenceCount == STRESS_NUM_SUBASSEMBLIES * STRESS_LEAVES_PER_SUB;
    };
    /* Require a cold start before the owner can adopt the first draw. */
    {
	auto gedp = open_stress_database(db_path);
	if (!gedp || bobol_draw_manifest_cache_invalidate_database(gedp->dbip) != BRLCAD_OK)
	    return false;
	struct ged_view_context *view = ged_view_active_ctx(gedp.get());
	if (draw_test_obol_view_init(gedp.get(), view,
		STRESS_RENDER_SIZE, STRESS_RENDER_SIZE) != BRLCAD_OK)
	    return false;
	if (run_cmd(gedp.get(), {"draw", "-m1", "all.g"}) != BRLCAD_OK)
	    return false;
	auto *controller = stress_controller(view);
	BObolSceneController scene(controller->getRenderSceneRoot());
	BObolDatabaseSourceSummary summary;
	if (!scene.getDatabaseSourceSummary(0, summary))
	    return false;
	auto *source = scene.findDatabaseSourceInstance(summary.instanceKey.getString());
	identity = ged_obol_leaf_manifest_cache_identity(source, "all.g");
	if (run_cmd(gedp.get(), {"autoview"}) != BRLCAD_OK)
	    return false;
	if (!drain_and_verify_nonempty(gedp.get(), view,
		"cross_session_cache_invalidation_session1"))
	    return false;
	if (identity.empty() || !manifest_present(gedp.get())) {
	    bu_log("FAIL cold draw did not persist complete manifest %s\n", identity.c_str());
	    return false;
	}
	if (!scene_contains_name(view, "sub_11.c") ||
	    !scene_contains_name(view, "bot_03_00.s")) {
	    bu_log("FAIL [cross_session_cache_invalidation]: baseline objects missing in session 1\n");
	    return false;
	}
    }

    /* Session 2: mutate/kill descendants without directly modifying all.g,
     * interrupting warm-manifest streaming and closing immediately. */
    {
	auto gedp = open_stress_database(db_path, true);
	if (!gedp)
	    return false;
	if (!manifest_present(gedp.get())) {
	    bu_log("FAIL missing warm manifest on reopen\n");
	    return false;
	}

	struct ged_view_context *view = ged_view_active_ctx(gedp.get());
	if (draw_test_obol_view_init(gedp.get(), view,
		STRESS_RENDER_SIZE, STRESS_RENDER_SIZE) != BRLCAD_OK)
	    return false;
	if (run_cmd(gedp.get(), {"draw", "-m1", "all.g"}) != BRLCAD_OK)
	    return false;
	if (!render_one_frame(gedp.get(), view))
	    return false;
	if (run_cmd(gedp.get(), {"kill", "sub_11.c"}) != BRLCAD_OK)
	    return false;
	if (run_cmd(gedp.get(), {"kill", "bot_03_00.s"}) != BRLCAD_OK)
	    return false;
	if (run_cmd(gedp.get(), {"mater", "sub_00.c", "plastic", "250", "10", "10", "0"}) != BRLCAD_OK)
	    return false;
	if (run_cmd(gedp.get(), {"Z"}) != BRLCAD_OK)
	    return false;
    }

    /* Session 3: reopen and verify the warm manifest cache does not resurrect
     * deleted descendants from Session 1. */
    {
	auto gedp = open_stress_database(db_path);
	if (!gedp)
	    return false;
	struct ged_view_context *view = ged_view_active_ctx(gedp.get());
	if (draw_test_obol_view_init(gedp.get(), view,
		STRESS_RENDER_SIZE, STRESS_RENDER_SIZE) != BRLCAD_OK)
	    return false;
	if (manifest_present(gedp.get())) {
	    bu_log("FAIL stale manifest survived descendant edits\n");
	    return false;
	}
	if (run_cmd(gedp.get(), {"draw", "-m1", "all.g"}) != BRLCAD_OK)
	    return false;
	if (run_cmd(gedp.get(), {"autoview"}) != BRLCAD_OK)
	    return false;
	if (!drain_and_verify_nonempty(gedp.get(), view,
		"cross_session_cache_invalidation_session3"))
	    return false;
	if (scene_contains_name(view, "sub_11.c") ||
	    scene_contains_name(view, "bot_03_00.s")) {
	    bu_log("FAIL [cross_session_cache_invalidation]: stale warm cache "
		   "resurrected killed object (sub_11=%d bot_03_00=%d)\n",
		   scene_contains_name(view, "sub_11.c") ? 1 : 0,
		   scene_contains_name(view, "bot_03_00.s") ? 1 : 0);
	    return false;
	}
	/* Verify mater color change on sub_00.c (250/10/10) was not masked by
	 * a stale Session 1 warm leaf manifest. */
	BObolViewController *controller = stress_controller(view);
	BObolSceneController scene(controller->getRenderSceneRoot());
	size_t updated_count = 0;
	const SbColor expected_rgb(250.0f / 255.0f, 10.0f / 255.0f, 10.0f / 255.0f);
	for (int i = 0; i < scene.getRealizedShapeSummaryCount(); ++i) {
	    BObolRealizedShapeSummary sum;
	    if (!scene.getRealizedShapeSummary(i, sum) || !sum.valid)
		continue;
	    if (strstr(sum.path.getString(), "sub_00.c/") == NULL)
		continue;
	    if (sum.materialColorValid &&
		sum.materialColor.equals(expected_rgb, 0.02f)) {
		++updated_count;
	    }
	}
	if (updated_count != STRESS_LEAVES_PER_SUB) {
	    bu_log("FAIL [cross_session_cache_invalidation]: stale warm cache "
		   "masked updated mater color on sub_00.c\n");
	    return false;
	}
	if (!clear_and_verify(gedp.get(), view))
	    return false;
    }

    bu_log("PASS stress: cross_session_cache_invalidation\n");
    return true;
}

static bool
create_mixed_brep_csg_fixture(const char *path)
{
    std::unique_ptr<struct rt_wdb, decltype(&wdb_close)> wdb(
	wdb_fopen(path), wdb_close);
    if (!wdb)
	return false;

    struct wmember top_members;
    BU_LIST_INIT(&top_members.l);

    /* 12 closed 6-face BREPs + 12 BoTs + 12 CSG difference regions. */
    struct wmember brep_group, bot_group, csg_group, shell_group;
    BU_LIST_INIT(&brep_group.l);
    BU_LIST_INIT(&bot_group.l);
    BU_LIST_INIT(&csg_group.l);
    BU_LIST_INIT(&shell_group.l);

    for (int i = 0; i < 12; ++i) {
	const double ox = (i % 4) * 14.0;
	const double oy = (i / 4) * 14.0;

	/* Closed BREP box */
	ON_3dPoint corners[8] = {
	    ON_3dPoint(ox, oy, 0.0),       ON_3dPoint(ox + 4.0, oy, 0.0),
	    ON_3dPoint(ox + 4.0, oy + 4.0, 0.0), ON_3dPoint(ox, oy + 4.0, 0.0),
	    ON_3dPoint(ox, oy, 4.0),       ON_3dPoint(ox + 4.0, oy, 4.0),
	    ON_3dPoint(ox + 4.0, oy + 4.0, 4.0), ON_3dPoint(ox, oy + 4.0, 4.0)
	};
	std::unique_ptr<ON_Brep> brep(ON_BrepBox(corners));
	char brep_name[32];
	snprintf(brep_name, sizeof(brep_name), "brep_%02d.s", i);
	if (!brep || !brep->IsValid() ||
	    mk_brep(wdb.get(), brep_name, brep.get()) < 0 ||
	    !mk_addmember(brep_name, &brep_group.l, NULL, WMOP_UNION))
	    goto fail;

	/* BoT mesh */
	char bot_name[32];
	snprintf(bot_name, sizeof(bot_name), "mbot_%02d.s", i);
	if (!make_box_bot(wdb.get(), bot_name, ox + 2.0, oy + 2.0, 8.0, 1.8) ||
	    !mk_addmember(bot_name, &bot_group.l, NULL, WMOP_UNION))
	    goto fail;

	/* CSG subtraction region (box - sphere) */
	char box_name[32], hole_name[32], reg_name[32];
	snprintf(box_name, sizeof(box_name), "csg_box_%02d.s", i);
	snprintf(hole_name, sizeof(hole_name), "csg_hole_%02d.s", i);
	snprintf(reg_name, sizeof(reg_name), "csg_%02d.r", i);
	point_t rpp_min, rpp_max, sph_c;
	VSET(rpp_min, ox, oy, 12.0);
	VSET(rpp_max, ox + 4.0, oy + 4.0, 16.0);
	VSET(sph_c, ox + 2.0, oy + 2.0, 14.0);
	if (mk_rpp(wdb.get(), box_name, rpp_min, rpp_max) != 0 ||
	    mk_sph(wdb.get(), hole_name, sph_c, 1.6) != 0)
	    goto fail;
	struct wmember reg_members;
	BU_LIST_INIT(&reg_members.l);
	if (!mk_addmember(box_name, &reg_members.l, NULL, WMOP_UNION) ||
	    !mk_addmember(hole_name, &reg_members.l, NULL, WMOP_SUBTRACT)) {
	    mk_freemembers(&reg_members.l);
	    goto fail;
	}
	unsigned char csg_rgb[3] = {180, 120, 60};
	if (mk_comb(wdb.get(), reg_name, &reg_members.l, 1, NULL, NULL,
		csg_rgb, 2000 + i, 0, 1, 100, 0, 0, 0) != 0 ||
	    !mk_addmember(reg_name, &csg_group.l, NULL, WMOP_UNION))
	    goto fail;
    }

    /* Two overlapping outer translucent shells for WBOIT stress. */
    for (int s = 0; s < 2; ++s) {
	char shell_s[32], shell_r[32];
	snprintf(shell_s, sizeof(shell_s), "shell_%d.s", s);
	snprintf(shell_r, sizeof(shell_r), "shell_%d.r", s);
	const double pad = 2.0 + s * 3.0;
	point_t smin, smax;
	VSET(smin, -pad, -pad, -pad);
	VSET(smax, 50.0 + pad, 36.0 + pad, 18.0 + pad);
	if (mk_rpp(wdb.get(), shell_s, smin, smax) != 0)
	    goto fail;
	struct wmember sm;
	BU_LIST_INIT(&sm.l);
	if (!mk_addmember(shell_s, &sm.l, NULL, WMOP_UNION)) {
	    mk_freemembers(&sm.l);
	    goto fail;
	}
	unsigned char srgb[3] = {
	    static_cast<unsigned char>(s ? 80 : 120),
	    static_cast<unsigned char>(s ? 180 : 140),
	    220
	};
	if (mk_comb(wdb.get(), shell_r, &sm.l, 1, "glass { tr 0.65 }", NULL,
		srgb, 3000 + s, 0, 1, 100, 0, 0, 0) != 0 ||
	    !mk_addmember(shell_r, &shell_group.l, NULL, WMOP_UNION))
	    goto fail;
    }

    {
	unsigned char brep_rgb[3] = {90, 160, 210};
	unsigned char bot_rgb[3] = {120, 190, 110};
	if (mk_comb(wdb.get(), "breps.r", &brep_group.l, 1, NULL, NULL,
		brep_rgb, 1500, 0, 1, 100, 0, 0, 0) != 0 ||
	    mk_comb(wdb.get(), "bots.r", &bot_group.l, 1, NULL, NULL,
		bot_rgb, 1501, 0, 1, 100, 0, 0, 0) != 0 ||
	    mk_comb(wdb.get(), "csgs.c", &csg_group.l, 0, NULL, NULL,
		NULL, 0, 0, 0, 0, 0, 0, 0) != 0 ||
	    mk_comb(wdb.get(), "shells.c", &shell_group.l, 0, NULL, NULL,
		NULL, 0, 0, 0, 0, 0, 0, 0) != 0)
	    goto fail;
	if (!mk_addmember("breps.r", &top_members.l, NULL, WMOP_UNION) ||
	    !mk_addmember("bots.r", &top_members.l, NULL, WMOP_UNION) ||
	    !mk_addmember("csgs.c", &top_members.l, NULL, WMOP_UNION) ||
	    !mk_addmember("shells.c", &top_members.l, NULL, WMOP_UNION))
	    goto fail;
	return mk_comb(wdb.get(), "mixed_all.g", &top_members.l, 0, NULL, NULL,
	    NULL, 0, 0, 0, 0, 0, 0, 0) == 0;
    }

fail:
    mk_freemembers(&brep_group.l);
    mk_freemembers(&bot_group.l);
    mk_freemembers(&csg_group.l);
    mk_freemembers(&shell_group.l);
    mk_freemembers(&top_members.l);
    return false;
}

static bool
test_mixed_brep_csg_wboit_stress(const char *db_path)
{
    bu_log("RUN stress: mixed_brep_csg_wboit_stress\n");
    auto gedp = open_stress_database(db_path);
    if (!gedp)
	return false;

    struct ged_view_context *view = ged_view_active_ctx(gedp.get());
    if (draw_test_obol_view_init(gedp.get(), view,
	    STRESS_RENDER_SIZE, STRESS_RENDER_SIZE) != BRLCAD_OK)
	return false;

    const std::vector<std::vector<const char *>> transitions = {
	{"draw", "-m1", "mixed_all.g"},
	{"draw", "-m1", "-t", "0.35", "mixed_all.g"},
	{"draw", "-m2", "mixed_all.g"},
	{"draw", "-m3", "breps.r", "csgs.c"},
	{"draw", "-m1", "-t", "0.55", "mixed_all.g"}
    };
    for (size_t i = 0; i < transitions.size(); ++i) {
	if (run_cmd(gedp.get(), transitions[i]) != BRLCAD_OK) {
	    bu_log("FAIL [mixed_brep_csg_wboit_stress]: transition %zu failed: %s\n",
		i, bu_vls_cstr(gedp->ged_result_str));
	    return false;
	}
	if (i == 0 && run_cmd(gedp.get(), {"autoview"}) != BRLCAD_OK)
	    return false;
	if (i == 1) {
	    if (run_cmd(gedp.get(), {"view", "aet", "65", "30", "0"}) != BRLCAD_OK)
		return false;
	    if (run_cmd(gedp.get(), {"view", "size", "60"}) != BRLCAD_OK)
		return false;
	} else if (i == 4) {
	    if (run_cmd(gedp.get(), {"autoview"}) != BRLCAD_OK)
		return false;
	}
	if (!render_one_frame(gedp.get(), view))
	    return false;
    }

    if (!drain_and_verify_nonempty(gedp.get(), view, "mixed_brep_csg_wboit_stress"))
	return false;

    for (const char *name : {"brep_00.s", "mbot_00.s", "csg_box_00.s", "shell_0.s"}) {
	if (!scene_contains_name(view, name)) {
	    bu_log("FAIL missing mixed geometry: %s\n", name);
	    return false;
	}
    }
    std::vector<unsigned char> translucent, opaque;
    if (!render_one_frame(gedp.get(), view, NULL, &translucent) ||
	    run_cmd(gedp.get(), {"draw", "-R", "-m1", "-t", "0", "mixed_all.g"}) != BRLCAD_OK ||
	    !drain_and_verify_nonempty(gedp.get(), view, "mixed_opaque") ||
	    !render_one_frame(gedp.get(), view, NULL, &opaque) || opaque == translucent) {
	bu_log("FAIL opaque and translucent presentations did not differ\n");
	return false;
    }
    if (run_cmd(gedp.get(), transitions.back()) != BRLCAD_OK)
	return false;

    /* Zoom tightly onto brep_00.s after convergence to exercise BREP/CSG
     * close-up retargeting under translucency. */
    if (run_cmd(gedp.get(), {"view", "center", "2", "2", "2"}) != BRLCAD_OK)
	return false;
    if (run_cmd(gedp.get(), {"view", "size", "10"}) != BRLCAD_OK)
	return false;
    if (!drain_and_verify_nonempty(gedp.get(), view,
	    "mixed_brep_csg_wboit_zoom_in"))
	return false;

    if (!clear_and_verify(gedp.get(), view))
	return false;
    bu_log("PASS stress: mixed_brep_csg_wboit_stress\n");
    return true;
}

#if defined(__linux__)
static size_t
process_entry_count(const char *directory)
{
    std::error_code ec;
    size_t count = 0;
    for (std::filesystem::directory_iterator it(directory, ec), end;
	    !ec && it != end; it.increment(ec))
	++count;
    if (ec) {
	bu_log("FAIL cannot measure %s: %s\n", directory, ec.message().c_str());
	return 0;
    }
    return count;
}
#endif

static bool
test_long_session_memory_stability(const char *db_path)
{
    bu_log("RUN stress: long_session_memory_stability\n");

    /* Part A: 20 full draw -> converge -> Z cycles in a single session. */
    size_t rss_after_warmup = 0;
    size_t rss_after_cycles = 0;
    {
	auto gedp = open_stress_database(db_path);
	if (!gedp)
	    return false;
	struct ged_view_context *view = ged_view_active_ctx(gedp.get());
	if (draw_test_obol_view_init(gedp.get(), view,
		STRESS_RENDER_SIZE, STRESS_RENDER_SIZE) != BRLCAD_OK)
	    return false;

	for (int cycle = 0; cycle < 20; ++cycle) {
	    const char *mode = (cycle % 2 == 0) ? "-m1" : "-m0";
	    if (run_cmd(gedp.get(), {"draw", mode, "all.g"}) != BRLCAD_OK)
		return false;
	    if (cycle == 0 && run_cmd(gedp.get(), {"autoview"}) != BRLCAD_OK)
		return false;
	    if (!drain_and_verify_nonempty(gedp.get(), view,
		    "long_session_memory_stability"))
		return false;
	    if (!clear_and_verify(gedp.get(), view))
		return false;
	    constexpr int warmup_cycles = 4;
	    if (cycle + 1 == warmup_cycles)
		rss_after_warmup = current_process_rss_bytes();
	}
	rss_after_cycles = current_process_rss_bytes();
    }

    /* Compare resources at matching session boundaries, after destruction
     * of the view and its worker pool. */
#if defined(__linux__)
    const size_t warm_fds = process_entry_count("/proc/self/fd");
    const size_t warm_threads = process_entry_count("/proc/self/task");
#endif
    for (int session = 0; session < 5; ++session) {
	auto gedp = open_stress_database(db_path);
	if (!gedp)
	    return false;
	struct ged_view_context *view = ged_view_active_ctx(gedp.get());
	if (draw_test_obol_view_init(gedp.get(), view,
		STRESS_RENDER_SIZE, STRESS_RENDER_SIZE) != BRLCAD_OK)
	    return false;
	if (run_cmd(gedp.get(), {"draw", "-m1", "all.g"}) != BRLCAD_OK)
	    return false;
	if (run_cmd(gedp.get(), {"autoview"}) != BRLCAD_OK)
	    return false;
	if (!drain_and_verify_nonempty(gedp.get(), view,
		"long_session_reopen"))
	    return false;
	if (!clear_and_verify(gedp.get(), view))
	    return false;
    }
    const size_t rss_final = current_process_rss_bytes();

#if defined(__linux__)
    /* Linux can still list an exiting thread briefly after join. */
    const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(1);
    size_t final_threads = process_entry_count("/proc/self/task");
    while (final_threads > warm_threads && std::chrono::steady_clock::now() < deadline) {
	std::this_thread::sleep_for(std::chrono::milliseconds(10));
	final_threads = process_entry_count("/proc/self/task");
    }
    const size_t final_fds = process_entry_count("/proc/self/fd");
    bu_log("  descriptors=%zu->%zu threads=%zu->%zu\n",
	warm_fds, final_fds, warm_threads, final_threads);
    if (!warm_fds || !warm_threads || !final_fds || !final_threads ||
	    final_fds > warm_fds || final_threads > warm_threads) {
	bu_log("FAIL session resource counts did not return to baseline\n");
	return false;
    }
    if (!rss_after_warmup || !rss_after_cycles || !rss_final) {
	bu_log("FAIL missing Linux RSS measurements\n");
	return false;
    }
#endif
    if (rss_after_warmup > 0 && rss_after_cycles > 0 && rss_final > 0) {
	bu_log("  RSS warmup=%.1f MB after_20_cycles=%.1f MB final=%.1f MB\n",
	    rss_after_warmup / (1024.0 * 1024.0),
	    rss_after_cycles / (1024.0 * 1024.0),
	    rss_final / (1024.0 * 1024.0));
	if (rss_after_cycles > rss_after_warmup + RSS_GROWTH_LIMIT ||
	    rss_final > rss_after_warmup + RSS_GROWTH_LIMIT) {
	    bu_log("FAIL [long_session_memory_stability]: unbounded RSS growth\n");
	    return false;
	}
    }

    bu_log("PASS stress: long_session_memory_stability\n");
    return true;
}

/* Build a closed geodesic icosphere BoT at the requested subdivision depth:
 * depth 3 = 1,280 triangles, depth 4 = 5,120 triangles. */
static bool
make_icosphere_bot(struct rt_wdb *wdbp, const char *name,
    double cx, double cy, double cz, double radius, int subdivisions)
{
    const double phi = (1.0 + std::sqrt(5.0)) * 0.5;
    std::vector<double> vx = {
	-1,  1, -1,  1,  0,  0,  0,  0,  phi,  phi, -phi, -phi
    };
    std::vector<double> vy = {
	 phi,  phi, -phi, -phi, -1,  1, -1,  1,  0,  0,  0,  0
    };
    std::vector<double> vz = {
	 0,  0,  0,  0,  phi,  phi, -phi, -phi, -1,  1, -1,  1
    };
    for (size_t i = 0; i < vx.size(); ++i) {
	const double len = std::sqrt(vx[i] * vx[i] + vy[i] * vy[i] + vz[i] * vz[i]);
	vx[i] /= len;
	vy[i] /= len;
	vz[i] /= len;
    }

    std::vector<int> faces = {
	0, 11, 5,   0, 5, 1,    0, 1, 7,    0, 7, 10,   0, 10, 11,
	1, 5, 9,    5, 11, 4,   11, 10, 2,  10, 7, 6,   7, 1, 8,
	3, 9, 4,    3, 4, 2,    3, 2, 6,    3, 6, 8,    3, 8, 9,
	4, 9, 5,    2, 4, 11,   6, 2, 10,   8, 6, 7,    9, 8, 1
    };

    for (int s = 0; s < subdivisions; ++s) {
	std::map<std::pair<int, int>, int> midpoint_cache;
	auto midpoint = [&](int a, int b) -> int {
	    const std::pair<int, int> key = (a < b) ?
		std::make_pair(a, b) : std::make_pair(b, a);
	    const auto found = midpoint_cache.find(key);
	    if (found != midpoint_cache.end())
		return found->second;
	    double mx = 0.5 * (vx[a] + vx[b]);
	    double my = 0.5 * (vy[a] + vy[b]);
	    double mz = 0.5 * (vz[a] + vz[b]);
	    const double len = std::sqrt(mx * mx + my * my + mz * mz);
	    const int idx = static_cast<int>(vx.size());
	    vx.push_back(mx / len);
	    vy.push_back(my / len);
	    vz.push_back(mz / len);
	    midpoint_cache.emplace(key, idx);
	    return idx;
	};
	std::vector<int> next_faces;
	next_faces.reserve(faces.size() * 4);
	for (size_t i = 0; i < faces.size(); i += 3) {
	    const int v0 = faces[i];
	    const int v1 = faces[i + 1];
	    const int v2 = faces[i + 2];
	    const int a = midpoint(v0, v1);
	    const int b = midpoint(v1, v2);
	    const int c = midpoint(v2, v0);
	    next_faces.insert(next_faces.end(), {
		v0, a, c,  v1, b, a,  v2, c, b,  a, b, c
	    });
	}
	faces.swap(next_faces);
    }

    std::vector<fastf_t> verts(vx.size() * 3);
    for (size_t i = 0; i < vx.size(); ++i) {
	verts[i * 3 + 0] = static_cast<fastf_t>(cx + vx[i] * radius);
	verts[i * 3 + 1] = static_cast<fastf_t>(cy + vy[i] * radius);
	verts[i * 3 + 2] = static_cast<fastf_t>(cz + vz[i] * radius);
    }
    return mk_bot(wdbp, name, RT_BOT_SOLID, RT_BOT_CCW, 0,
	vx.size(), faces.size() / 3, verts.data(), faces.data(),
	NULL, NULL) == 0;
}

static bool
create_high_poly_bot_fixture(const char *path)
{
    std::unique_ptr<struct rt_wdb, decltype(&wdb_close)> wdb(
	wdb_fopen(path), wdb_close);
    if (!wdb)
	return false;

    struct wmember top_members;
    BU_LIST_INIT(&top_members.l);

    /* 4 groups x 4 BoTs: 3 at 1,280 tris + 1 at 5,120 tris = 35,840 tris total. */
    for (int g = 0; g < 4; ++g) {
	struct wmember grp_members;
	BU_LIST_INIT(&grp_members.l);
	char grp_name[32];
	snprintf(grp_name, sizeof(grp_name), "bot_grp_%d.c", g);

	for (int i = 0; i < 4; ++i) {
	    char bot_name[32];
	    snprintf(bot_name, sizeof(bot_name), "hibot_%d_%02d.s", g, i);
	    const double cx = (g % 2) * 24.0 + (i % 2) * 6.5;
	    const double cy = (g / 2) * 20.0 + (i / 2) * 6.5;
	    const double cz = (i % 2) * 4.0;
	    const int subdiv = (i == 0) ? 4 : 3;
	    if (!make_icosphere_bot(wdb.get(), bot_name, cx, cy, cz, 2.2, subdiv) ||
		!mk_addmember(bot_name, &grp_members.l, NULL, WMOP_UNION)) {
		mk_freemembers(&grp_members.l);
		mk_freemembers(&top_members.l);
		return false;
	    }
	}
	unsigned char rgb[3] = {
	    static_cast<unsigned char>(70 + g * 45),
	    static_cast<unsigned char>(120 + g * 25),
	    static_cast<unsigned char>(210 - g * 35)
	};
	if (mk_comb(wdb.get(), grp_name, &grp_members.l, 1, NULL, NULL, rgb,
		4000 + g, 0, 1, 100, 0, 0, 0) != 0 ||
	    !mk_addmember(grp_name, &top_members.l, NULL, WMOP_UNION)) {
	    mk_freemembers(&top_members.l);
	    return false;
	}
    }
    return mk_comb(wdb.get(), "bot_all.g", &top_members.l, 0, NULL, NULL, NULL,
	0, 0, 0, 0, 0, 0, 0) == 0;
}

static bool
exercise_mesh_budget(const char *db_path, bool edit)
{
    bu_log("RUN stress: bot_lod_and_budget_stress\n");
    auto gedp = open_stress_database(db_path, true);
    if (!gedp)
	return false;


    struct ged_view_context *view = ged_view_active_ctx(gedp.get());
    if (draw_test_obol_view_init(gedp.get(), view,
	    STRESS_RENDER_SIZE, STRESS_RENDER_SIZE) != BRLCAD_OK)
	return false;

    BObolViewController *controller = stress_controller(view);
    if (!controller)
	return false;

    /* 1. Cold PoP build and convergence on 35,840 BoT triangles. */
    if (run_cmd(gedp.get(), {"draw", "-m1", "bot_all.g"}) != BRLCAD_OK)
	return false;
    if (run_cmd(gedp.get(), {"autoview"}) != BRLCAD_OK)
	return false;
    if (!drain_and_verify_nonempty(gedp.get(), view, "bot_lod_cold_converge"))
	return false;

    /* 2. Tight residency budget + forced eviction + zoom-in/out re-admission. */
    const SbBool had_budget = controller->hasMeshResidencyBudget();
    const SbBool saved_eviction = controller->isMeshResidencyDisplayEvictionEnabled();
    const size_t saved_budget = controller->getMaxResidentMeshBytes();
    constexpr size_t tight_budget = 256u * 1024u;
    const size_t freed = controller->evictMeshPayloadsToBudget(tight_budget / 2);
    const size_t before = controller->getLastMeshBudgetInitialResidentBytes();
    const size_t after = controller->getLastMeshBudgetFinalResidentBytes();
    bu_log("residency before=%zu after=%zu freed=%zu evicted=%u\n", before, after, freed,
	controller->getLastMeshBudgetEvictedDisplayMeshCount());
    if (!freed || after > tight_budget / 2 || before < after || freed != before - after ||
	    !controller->getLastMeshBudgetEvictedDisplayMeshCount())
	return false;
    controller->setMeshResidencyBudget(tight_budget);
    if (run_cmd(gedp.get(), {"view", "size", "18"}) != BRLCAD_OK)
	return false;
    if (!render_one_frame(gedp.get(), view))
	return false;
    if (run_cmd(gedp.get(), {"view", "aet", "125", "35", "0"}) != BRLCAD_OK)
	return false;
    if (run_cmd(gedp.get(), {"view", "size", "120"}) != BRLCAD_OK)
	return false;
    if (!render_one_frame(gedp.get(), view))
	return false;
    if (had_budget)
	controller->setMeshResidencyBudget(saved_budget, saved_eviction);
    else
	controller->clearMeshResidencyBudget();

    if (run_cmd(gedp.get(), {"autoview"}) != BRLCAD_OK ||
	    !drain_and_verify_nonempty(gedp.get(), view, "mesh_readmission") ||
	    controller->getViewLodState()->estimateDisplayMeshBytes() <= after ||
	    !controller->getViewLodState()->cadMeshPresentationsReady()) {
	bu_log("FAIL mesh payloads were not readmitted after restoring the budget\n");
	return false;
    }

    /* 3. Mode & WBOIT transparency churn on high-poly BoTs. */
    const std::vector<std::vector<const char *>> transitions = {
	{"draw", "-R", "-m0", "bot_all.g"},
	{"draw", "-R", "-m2", "bot_all.g"},
	{"draw", "-R", "-m1", "-t", "0.40", "bot_all.g"},
	{"draw", "-R", "-m1", "bot_all.g"}
    };
    for (const auto &cmd : transitions) {
	if (run_cmd(gedp.get(), cmd) != BRLCAD_OK)
	    return false;
	if (!render_one_frame(gedp.get(), view))
	    return false;
    }

    /* Concurrent processes share a single canonical database path.  Only
     * the private fixture can safely exercise database mutations. */
    if (!edit)
	return clear_and_verify(gedp.get(), view);

    /* 4. Live BoT edits (flip, sync, kill) while PoP refinement is active. */
    if (run_cmd(gedp.get(), {"bot", "flip", "hibot_0_00.s"}) != BRLCAD_OK)
	return false;
    if (!render_one_frame(gedp.get(), view))
	return false;
    if (run_cmd(gedp.get(), {"bot", "sync", "hibot_0_00.s"}) != BRLCAD_OK)
	return false;
    if (run_cmd(gedp.get(), {"kill", "hibot_3_00.s"}) != BRLCAD_OK)
	return false;
    if (!render_one_frame(gedp.get(), view))
	return false;

    if (run_cmd(gedp.get(), {"autoview"}) != BRLCAD_OK)
	return false;
    if (!drain_and_verify_nonempty(gedp.get(), view, "bot_lod_and_budget_stress"))
	return false;
    if (scene_contains_name(view, "hibot_3_00.s")) {
	bu_log("FAIL [bot_lod_and_budget_stress]: killed high-poly BoT remained in scene\n");
	return false;
    }

    if (!clear_and_verify(gedp.get(), view))
	return false;
    bu_log("PASS stress: bot_lod_and_budget_stress\n");
    return true;
}

static bool
test_bot_lod_and_budget_stress(const char *db_path)
{
    return exercise_mesh_budget(db_path, true);
}

static bool
test_delayed_replacement(const char *db_path)
{
    auto gedp = open_stress_database(db_path, true);
    if (!gedp)
	return false;

    auto *view = ged_view_active_ctx(gedp.get());
    const char *name = "hibot_0_00.s";
    if (draw_test_obol_view_init(gedp.get(), view, STRESS_RENDER_SIZE,
	    STRESS_RENDER_SIZE) != BRLCAD_OK ||
	    run_cmd(gedp.get(), {"draw", "-m1", name}) != BRLCAD_OK)
	return false;
    /* The owner thread has not pumped the deferred source yet.  Even if
     * the worker has finished, adoption must still be pending here. */
    auto *controller = stress_controller(view);
    BObolSceneController scene(controller->getRenderSceneRoot());
    BObolDatabaseSourceSummary summary;
    if (!scene.getDatabaseSourceSummary(0, summary))
	return false;
    auto *pending = scene.findDatabaseSourceInstance(summary.instanceKey.getString());
    if (!pending || !pending->hasCompactOverviewPlaceholder() ||
	    !controller->hasProgressiveWorkPending()) {
	bu_log("FAIL missing deferred source before replacement\n");
	return false;
    }
    if (run_cmd(gedp.get(), {"kill", name}) != BRLCAD_OK ||
	    run_cmd(gedp.get(), {"in", name, "sph", "100", "0", "0", "5"}) != BRLCAD_OK ||
	    run_cmd(gedp.get(), {"draw", name}) != BRLCAD_OK ||
	    run_cmd(gedp.get(), {"autoview"}) != BRLCAD_OK ||
	    !drain_and_verify_nonempty(gedp.get(), view, "delayed_replacement"))
	return false;
    BObolRealizedShapeSummary shape;
    if (scene.getRealizedShapeSummaryCount() != 1 ||
	    !scene.getRealizedShapeSummary(0, shape) || !shape.boundsValid ||
	    shape.bounds.getMin()[0] < 90.0f) {
	bu_log("FAIL replaced object retained stale geometry\n");
	return false;
    }
    return true;
}

/* Keep values rather than references into the first endpoint.  The fresh
 * endpoint must have no access to the previous scene or its view bindings. */
struct display_snapshot {
    struct occurrence {
	BObolRealizedShapeSummary shape;
	SbMatrix geometry;
	SbMatrix local;
    };
    std::map<std::string, occurrence> shapes;
    std::vector<unsigned char> pixels;
    mat_t camera;
};

static bool
verify_shared_picks(BObolViewController *controller)
{
    /* Probe off the face diagonal.  Editing vertex zero on the bottom
     * must leave the analytical depth of both top faces unchanged. */
    SbViewportRegion viewport(STRESS_RENDER_SIZE, STRESS_RENDER_SIZE);
    for (int placement = 0; placement < 2; ++placement) {
	const float x = static_cast<float>(placement * ASSEMBLY_SPACING);
	const float z = static_cast<float>(placement * ASSEMBLY_RISE);
	SoRayPickAction pick(viewport);
	pick.setRay(SbVec3f(x, BOX_HALF_WIDTH / 2, z + ASSEMBLY_RISE), SbVec3f(0, 0, -1));
	pick.apply(controller->getRenderSceneRoot());
	const SoPickedPoint *hit = pick.getPickedPoint();
	const SoDetail *detail = hit ? hit->getDetail() : NULL;
	if (!detail || !detail->isOfType(SoBRLPickDetail::getClassTypeId())) {
	    bu_log("FAIL shared mesh pick at placement %d hit=%d detail=%d\n", placement, !!hit, !!detail);
	    return false;
	}
	const char *path = static_cast<const SoBRLPickDetail *>(detail)->getPath().getString();
	const char *expected = placement ? "all.g/sub_01.c/bot_00_00.s" : "all.g/sub_00.c/bot_00_00.s";
	/* The pick point is single precision at the scale of the ray. */
	const double tolerance = (z + ASSEMBLY_RISE) * std::numeric_limits<float>::epsilon();
	if (!BU_STR_EQUAL(path[0] == '/' ? path + 1 : path, expected) ||
		!NEAR_EQUAL(hit->getPoint()[Z], z + BOX_HALF_WIDTH, tolerance)) {
	    bu_log("FAIL expected pick %s at z=%g, got %s at z=%g\n",
		expected, z + BOX_HALF_WIDTH, path, hit->getPoint()[Z]);
	    return false;
	}
    }
    return true;
}

static bool
capture_display(struct ged *gedp, struct ged_view_context *view, display_snapshot &out)
{
    if (run_cmd(gedp, {"view", "aet", "35", "25", "0"}) != BRLCAD_OK ||
	run_cmd(gedp, {"autoview"}) != BRLCAD_OK ||
	!drain_and_verify_nonempty(gedp, view, "incremental_redraw") ||
	!render_one_frame(gedp, view, NULL, &out.pixels))
	return false;
    bv_model2view_get(out.camera, DRAW_TEST_BV(view));
    auto *controller = stress_controller(view);
    if (!controller || !verify_shared_picks(controller))
	return false;
    BObolSceneController scene(controller->getRenderSceneRoot());
    for (int i = 0; i < scene.getDatabaseSourceCount(); ++i) {
	BObolDatabaseSourceSummary summary;
	if (!scene.getDatabaseSourceSummary(i, summary))
	    return false;
	auto *source = scene.findDatabaseSourceInstance(summary.instanceKey.getString());
	if (!source || source->hasCompactOverviewPlaceholder())
	    return false;
	for (int j = 0; j < source->getCompactInstanceCount(); ++j) {
	    BObolCompactOccurrence item;
	    if (!source->getCompactOccurrence(j, item) || !item.summary.valid ||
		    !out.shapes.emplace(item.summary.path.getString(),
			display_snapshot::occurrence{item.summary, item.geometryTransform,
			    item.localTransform}).second) {
		bu_log("FAIL invalid or duplicate compact occurrence %d/%d\n", i, j);
		return false;
	    }
	}
    }
    if (out.shapes.size() != STRESS_NUM_SUBASSEMBLIES * STRESS_LEAVES_PER_SUB) {
	bu_log("FAIL incomplete scene: %zu occurrences\n", out.shapes.size());
	return false;
    }
    return true;
}

static bool
compare_displays(const display_snapshot &live, const display_snapshot &fresh)
{
    for (size_t i = 0; i < ELEMENTS_PER_MAT; ++i) {
	if (!NEAR_EQUAL(live.camera[i], fresh.camera[i], VUNITIZE_TOL)) {
	    bu_log("FAIL camera mismatch after replay at %zu (%g vs %g)\n",
		i, live.camera[i], fresh.camera[i]);
	    return false;
	}
    }
    for (const auto &entry : live.shapes) {
	auto it = fresh.shapes.find(entry.first);
	if (it == fresh.shapes.end()) {
	    bu_log("FAIL unexpected path %s\n", entry.first.c_str());
	    return false;
	}
	const auto &a = entry.second.shape;
	const auto &b = it->second.shape;
	if (entry.second.geometry != it->second.geometry ||
		entry.second.local != it->second.local ||
		a.drawMode != b.drawMode || a.visible != b.visible ||
		a.selected != b.selected || a.highlighted != b.highlighted ||
		a.materialColorValid != b.materialColorValid ||
		(a.materialColorValid && a.materialColor != b.materialColor) ||
		a.boundsValid != b.boundsValid || (a.boundsValid && a.bounds != b.bounds) ||
		!EQUAL(a.transparency, b.transparency)) {
	    bu_log("FAIL occurrence mismatch at %s\n", entry.first.c_str());
	    return false;
	}
    }
    /* Same process, renderer, full detail and camera.  An aggregate image
     * score could otherwise miss an entire small occurrence. */
    if (live.pixels != fresh.pixels) {
	bu_log("FAIL terminal pixels differ from clean draw\n");
	return false;
    }
    return true;
}

static bool
test_incremental_redraw(const char *db_path)
{
    /* Single-letter operations are independent so a failing trace can be
     * reduced by deleting arbitrary subsequences. */
    const std::map<char, std::vector<const char *>> commands = {
	{'v', {"adjust", "bot_00_00.s", "V0", "-4 -3 -2"}},
	{'a', {"view", "aet", "90", "0", "0"}},
	{'b', {"view", "aet", "10", "45", "0"}},
	{'z', {"view", "size", "20"}},
	{'w', {"draw", "-R", "-m0", "all.g"}},
	{'s', {"draw", "-R", "-m1", "all.g"}},
	{'r', {"mater", "sub_00.c", "plastic", "240", "20", "10", "0"}},
	{'g', {"mater", "sub_00.c", "plastic", "10", "240", "20", "0"}},
	{'p', {"select", "add", "all.g/sub_01.c"}},
	{'c', {"select", "clear"}}
    };
    const char *trace = std::getenv("GED_STRESS_TRACE");
    if (!trace)
	trace = "apzrwcbsgv";
    bu_log("RUN stress: incremental_redraw GED_STRESS_TRACE=%s\n", trace);
    display_snapshot live, fresh;
    for (bool incremental : {true, false}) {
	auto gedp = open_stress_database(db_path, true);
	if (!gedp)
	    return false;
	/* A warm manifest shared by both sessions could mask a stale edit. */
	if (!incremental && bobol_draw_manifest_cache_invalidate_database(gedp->dbip) != BRLCAD_OK)
	    return false;

	auto *view = ged_view_active_ctx(gedp.get());
	if (draw_test_obol_view_init(gedp.get(), view, STRESS_RENDER_SIZE,
		STRESS_RENDER_SIZE) != BRLCAD_OK ||
		run_cmd(gedp.get(), {"view", "lod", "0"}) != BRLCAD_OK ||
		run_cmd(gedp.get(), {"draw", "-m1", "all.g"}) != BRLCAD_OK)
	    return false;
	if (incremental) {
	    bool wire = false;
	    for (const char *op = trace; *op; ++op) {
		auto cmd = commands.find(*op);
		if (cmd == commands.end() || run_cmd(gedp.get(), cmd->second) != BRLCAD_OK ||
			!render_one_frame(gedp.get(), view)) {
		    bu_log("FAIL replay step %td (%c)\n", op - trace, *op);
		    return false;
		}
		if (*op == 'w' || *op == 's')
		    wire = *op == 'w';
	    }
	    if (run_cmd(gedp.get(), {"select", "clear"}) != BRLCAD_OK ||
		    (wire && run_cmd(gedp.get(), commands.at('s')) != BRLCAD_OK))
		return false;
	}
	if (!capture_display(gedp.get(), view, incremental ? live : fresh))
	    return false;
    }
    return compare_displays(live, fresh);
}

static bool
use_cache_directory(const char *root)
{
    char cache[MAXPATHLEN] = {0};
    bu_setenv("BU_DIR_CACHE", root, 1);
    bu_dir(cache, sizeof(cache), BU_DIR_CACHE, NULL);
    if (bu_file_same(root, cache))
	return true;
    bu_log("Unexpected cache root %s\n", cache);
    return false;
}

int
main(int argc, char **argv)
{
    bu_setprogname(argv[0]);
    const char *only = argc == 2 ? argv[1] : NULL;
    const bool soak = only && BU_STR_EQUAL(only, "--soak");
    if (soak)
	only = NULL;
    if (argc > 2)
	return EXIT_FAILURE;

    std::error_code ec;
    /* The contention runner supplies an empty working directory and owns
     * its cleanup. Cache keys include the canonical database filename. */
    if (only && (BU_STR_EQUAL(only, "--prepare-cache") || BU_STR_EQUAL(only, "--shared-cache"))) {
	char fixture[MAXPATHLEN] = {0}, cache[MAXPATHLEN] = {0};
	bu_dir(fixture, sizeof(fixture), BU_DIR_CURR, "fixture", "budget.g", NULL);
	bu_dir(cache, sizeof(cache), BU_DIR_CURR, "cache", NULL);
	if (BU_STR_EQUAL(only, "--prepare-cache"))
	    return std::filesystem::create_directory("fixture", ec) &&
		std::filesystem::create_directory(cache, ec) &&
		create_high_poly_bot_fixture(fixture) ? EXIT_SUCCESS : EXIT_FAILURE;
	if (!bu_file_exists(fixture, NULL) || !use_cache_directory(cache))
	    return EXIT_FAILURE;
	ON::Begin();
	const bool passed = exercise_mesh_budget(fixture, false);
	ON::End();
	return passed ? EXIT_SUCCESS : EXIT_FAILURE;
    }

    /* Refuse a pre-existing directory.  libbu may otherwise silently fall
     * back to a user's warm cache when the requested path is unusable. */
    char root[MAXPATHLEN] = {0};
    const std::string leaf = "ged_obol_stress_" + std::to_string(bu_pid());
    bu_dir(root, sizeof(root), BU_DIR_CURR, leaf.c_str(), NULL);
    if (!std::filesystem::create_directory(root, ec)) {
	bu_log("Cannot create private stress directory %s\n", root);
	return EXIT_FAILURE;
    }
    if (!use_cache_directory(root)) {
	bu_dirclear(root);
	return EXIT_FAILURE;
    }

    const struct {
	const char *name;
	bool (*create)(const char *);
	bool (*run)(const char *);
    } cases[] = {
	{"incremental_redraw", create_replay_fixture, test_incremental_redraw},
	{"concurrent_db_mutations", create_stress_fixture, test_concurrent_db_mutations},
	{"mode_and_transparency_churn", create_stress_fixture, test_mode_and_transparency_churn},
	{"quad_view_churn", create_stress_fixture, test_quad_view_churn},
	{"cancellation_storms", create_stress_fixture, test_cancellation_storms},
	{"camera_zoom_and_selection_stress", create_stress_fixture, test_camera_zoom_and_selection_stress},
	{"cross_session_cache_invalidation", create_stress_fixture, test_cross_session_cache_invalidation},
	{"mixed_brep_csg_wboit_stress", create_mixed_brep_csg_fixture, test_mixed_brep_csg_wboit_stress},
	{"long_session_memory_stability", create_stress_fixture, test_long_session_memory_stability},
	{"bot_lod_and_budget_stress", create_high_poly_bot_fixture, test_bot_lod_and_budget_stress},
	{"delayed_replacement", create_high_poly_bot_fixture, test_delayed_replacement},
    };
    ON::Begin();
    size_t ran = 0;
    bool ok = true;
    const auto deadline = std::chrono::steady_clock::now() + std::chrono::hours(8);
    size_t warm_rss = 0;
    do {
	for (const auto &scenario : cases) {
	    if (only && !BU_STR_EQUAL(only, scenario.name))
		continue;
	    ++ran;
	    const std::string file = std::string(scenario.name) + ".g";
	    char path[MAXPATHLEN] = {0};
	    bu_dir(path, sizeof(path), root, file.c_str(), NULL);
	    const auto start = std::chrono::steady_clock::now();
	    if (!scenario.create(path) || !scenario.run(path)) {
		bu_log("FAIL stress: %s\n", scenario.name);
		ok = false;
	    }
	    const auto elapsed = std::chrono::steady_clock::now() - start;
	    bu_log("scenario=%s elapsed_ms=%lld rss=%zu\n", scenario.name,
		(long long)std::chrono::duration_cast<std::chrono::milliseconds>(elapsed).count(),
		current_process_rss_bytes());
	    if (!bu_file_delete(path))
		ok = false;
	}
	const size_t rss = current_process_rss_bytes();
	if (!warm_rss)
	    warm_rss = rss;
	if (soak && rss > warm_rss + RSS_GROWTH_LIMIT) {
	    bu_log("FAIL soak RSS growth from %zu to %zu bytes\n", warm_rss, rss);
	    ok = false;
	}
    } while (soak && ok && std::chrono::steady_clock::now() < deadline);
    ON::End();
    bu_dirclear(root);
    if (!ran && only)
	bu_log("Unknown stress scenario: %s\n", only);
    bu_log("Stress scenarios executed: %zu\n", ran);
    return ran && ok ? EXIT_SUCCESS : EXIT_FAILURE;
}

/*
 * Local Variables:
 * mode: C++
 * tab-width: 8
 * indent-tabs-mode: t
 * c-file-style: "stroustrup"
 * End:
 * ex: shiftwidth=4 tabstop=8
 */
