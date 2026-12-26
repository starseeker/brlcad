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
 * Production-grade headless concurrency and dynamic-interaction stress suite
 * for the libged/libBObol drawing pipeline:
 *  1. Live DB mutations (mater/in/comb/mv/kill) while deferred realization and
 *     LoD workers are mid-flight.
 *  2. Rapid draw-mode (-m0/-m1/-m2/-m3) and transparency churn.
 *  3. Quad-view shared/independent attach, interleaved rendering, and per-view
 *     clearing while progressive workers are active.
 *  4. Cancellation storms (rapid draw/erase/Z cycles) followed by convergence.
 */

#include "common.h"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <memory>
#include <string>
#include <utility>
#include <vector>
#if defined(__linux__)
#  include <unistd.h>
#endif

#include "bu/app.h"
#include "bu/file.h"
#include "bu/log.h"
#include "bu/str.h"
#include "bu/vls.h"
#include "ged.h"
#include "ged/draw.h"
#include "ged/event.h"
#include "ged/view.h"
#include "rt/geom.h"
#include "wdb.h"

#include <Inventor/SoDB.h>

#include "BObol/BMeshLodCache.h"
#include "BObol/BDisplayEndpoint.h"
#include "BObol/BSceneController.h"
#include "BObol/BViewController.h"
#include "BObol/BViewLod.h"
#include "ged/display_obol_private.h"
#include "view_test_util.h"


static constexpr int STRESS_NUM_SUBASSEMBLIES = 12;
static constexpr int STRESS_LEAVES_PER_SUB = 20;
static constexpr int STRESS_RENDER_SIZE = 128;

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

static int
run_cmd(struct ged *gedp, const std::vector<const char *> &args)
{
    std::vector<const char *> argv = args;
    argv.push_back(NULL);
    return ged_exec(gedp, static_cast<int>(args.size()), argv.data());
}

static SoDB::ContextManager *
stress_context_manager(void)
{
    static SoDB::ContextManager *manager = SoDB::createOSMesaContextManager();
    return manager;
}

static bool
render_one_frame(struct ged *gedp, struct ged_view_context *view,
    size_t *nonzero_out = NULL)
{
    if (!gedp || !view)
	return false;
    BObolViewController *controller = static_cast<BObolViewController *>(
	bobol_display_endpoint_controller(
	    ged_view_context_obol_endpoint_get(view)));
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
    if (rgb && width > 0 && height > 0) {
	const size_t bytes =
	    static_cast<size_t>(width) * static_cast<size_t>(height) * 3;
	for (size_t i = 0; i < bytes; i += 3) {
	    if (rgb[i] || rgb[i + 1] || rgb[i + 2])
		nonzero++;
	}
	bu_free(rgb, "stress render rgb");
    }
    if (nonzero_out)
	*nonzero_out = nonzero;
    return true;
}

static bool
drain_and_verify_nonempty(struct ged *gedp, struct ged_view_context *view,
    const char *label)
{
    if (!draw_test_obol_progressive_drain(gedp, view, 2000, 1)) {
	BObolViewController *controller = static_cast<BObolViewController *>(
	    bobol_display_endpoint_controller(
		ged_view_context_obol_endpoint_get(view)));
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
    BObolViewController *controller = static_cast<BObolViewController *>(
	bobol_display_endpoint_controller(
	    ged_view_context_obol_endpoint_get(view)));
    if (!controller || !controller->getRenderSceneRoot())
	return -1;
    BObolSceneController scene(controller->getRenderSceneRoot());
    return scene.getRealizedShapeSummaryCount();
}

static bool
scene_contains_name(struct ged_view_context *view, const char *needle)
{
    BObolViewController *controller = static_cast<BObolViewController *>(
	bobol_display_endpoint_controller(
	    ged_view_context_obol_endpoint_get(view)));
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

/* Build a closed box BoT subdivided on each face so it exercises both direct
 * and LoD BoT paths across hundreds of occurrences. */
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
create_stress_fixture(const char *path)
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
	    const double cx = (s % 4) * 30.0 + (l % 5) * 4.5;
	    const double cy = (s / 4) * 30.0 + (l / 5) * 4.5;
	    const double cz = (s % 3) * 10.0 + (l % 2) * 3.0;

	    if (l < 16) {
		snprintf(leaf_name, sizeof(leaf_name), "bot_%02d_%02d.s", s, l);
		if (!make_box_bot(wdb.get(), leaf_name, cx, cy, cz, 1.4)) {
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
	    if (!mk_addmember(leaf_name, &sub_members.l, NULL, WMOP_UNION)) {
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
test_concurrent_db_mutations(const char *db_path)
{
    bu_log("RUN stress: concurrent_db_mutations\n");
    std::unique_ptr<struct ged, decltype(&ged_close)> gedp(
	ged_open("db", db_path, 1), ged_close);
    if (!gedp) {
	bu_log("FAIL [concurrent_db_mutations]: could not open %s\n", db_path);
	return false;
    }
    db_add_changed_clbk(gedp->dbip, &stress_changed_callback, gedp.get());

    struct ged_view_context *view = ged_view_active_ctx(gedp.get());
    if (draw_test_obol_view_init(gedp.get(), view,
	    STRESS_RENDER_SIZE, STRESS_RENDER_SIZE) != BRLCAD_OK)
	return false;

    if (run_cmd(gedp.get(), {"draw", "-m1", "all.g"}) != BRLCAD_OK)
	return false;
    (void)run_cmd(gedp.get(), {"autoview"});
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

    if (run_cmd(gedp.get(), {"Z"}) != BRLCAD_OK)
	return false;
    if (!draw_test_obol_progressive_drain(gedp.get(), view, 2000, 1))
	return false;
    if (count_realized_shapes(view) != 0) {
	bu_log("FAIL [concurrent_db_mutations]: leaked shapes after Z (%d)\n",
	    count_realized_shapes(view));
	return false;
    }
    bu_log("PASS stress: concurrent_db_mutations\n");
    return true;
}

static bool
test_mode_and_transparency_churn(const char *db_path)
{
    bu_log("RUN stress: mode_and_transparency_churn\n");
    std::unique_ptr<struct ged, decltype(&ged_close)> gedp(
	ged_open("db", db_path, 1), ged_close);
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
	if (i == 0)
	    (void)run_cmd(gedp.get(), {"autoview"});
	if (!render_one_frame(gedp.get(), view))
	    return false;
	if (!render_one_frame(gedp.get(), view))
	    return false;
    }

    if (!drain_and_verify_nonempty(gedp.get(), view, "mode_and_transparency_churn"))
	return false;

    if (run_cmd(gedp.get(), {"Z"}) != BRLCAD_OK)
	return false;
    if (!draw_test_obol_progressive_drain(gedp.get(), view, 2000, 1))
	return false;
    if (count_realized_shapes(view) != 0) {
	bu_log("FAIL [mode_and_transparency_churn]: leaked shapes after Z (%d)\n",
	    count_realized_shapes(view));
	return false;
    }
    bu_log("PASS stress: mode_and_transparency_churn\n");
    return true;
}

static bool
test_quad_view_churn(const char *db_path)
{
    bu_log("RUN stress: quad_view_churn\n");
    std::unique_ptr<struct ged, decltype(&ged_close)> gedp(
	ged_open("db", db_path, 1), ged_close);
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

    (void)run_cmd(gedp.get(), {"view", "-V", "V0", "aet", "35", "25", "0"});
    (void)run_cmd(gedp.get(), {"view", "-V", "V1", "aet", "90", "0", "0"});
    (void)run_cmd(gedp.get(), {"view", "-V", "V2", "aet", "0", "90", "0"});
    (void)run_cmd(gedp.get(), {"view", "-V", "V3", "aet", "180", "25", "0"});

    /* Shared-mode draw with interleaved mid-flight frames across all 4 views. */
    if (run_cmd(gedp.get(), {"draw", "-m1", "all.g"}) != BRLCAD_OK)
	return false;
    (void)run_cmd(gedp.get(), {"autoview"});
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
    (void)run_cmd(gedp.get(), {"Z", "-V", "V1"});
    (void)run_cmd(gedp.get(), {"draw", "-V", "V1", "-m0", "sub_00.c"});
    (void)run_cmd(gedp.get(), {"Z", "-V", "V2"});
    (void)run_cmd(gedp.get(), {"draw", "-V", "V2", "-m1", "-t", "0.4", "sub_01.c"});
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
    if (run_cmd(gedp.get(), {"draw", "-m1", "all.g"}) != BRLCAD_OK)
	return false;
    (void)run_cmd(gedp.get(), {"autoview"});

    for (size_t i = 0; i < views.size(); ++i) {
	char label[32];
	snprintf(label, sizeof(label), "quad_view_churn_V%zu", i);
	if (!drain_and_verify_nonempty(gedp.get(), views[i], label))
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
    std::unique_ptr<struct ged, decltype(&ged_close)> gedp(
	ged_open("db", db_path, 1), ged_close);
    if (!gedp)
	return false;

    struct ged_view_context *view = ged_view_active_ctx(gedp.get());
    if (draw_test_obol_view_init(gedp.get(), view,
	    STRESS_RENDER_SIZE, STRESS_RENDER_SIZE) != BRLCAD_OK)
	return false;

    for (int cycle = 0; cycle < 10; ++cycle) {
	if (run_cmd(gedp.get(), {"draw", "-m1", "all.g"}) != BRLCAD_OK)
	    return false;
	if (cycle == 0)
	    (void)run_cmd(gedp.get(), {"autoview"});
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

    if (run_cmd(gedp.get(), {"draw", "-m1", "all.g"}) != BRLCAD_OK)
	return false;
    (void)run_cmd(gedp.get(), {"autoview"});
    if (!drain_and_verify_nonempty(gedp.get(), view, "cancellation_storms"))
	return false;

    if (run_cmd(gedp.get(), {"Z"}) != BRLCAD_OK)
	return false;
    if (!draw_test_obol_progressive_drain(gedp.get(), view, 2000, 1))
	return false;
    if (count_realized_shapes(view) != 0) {
	bu_log("FAIL [cancellation_storms]: leaked shapes after Z (%d)\n",
	    count_realized_shapes(view));
	return false;
    }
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
view_has_cad_presentations(struct ged_view_context *view)
{
    BObolViewController *controller = static_cast<BObolViewController *>(
	bobol_display_endpoint_controller(
	    ged_view_context_obol_endpoint_get(view)));
    if (!controller || !controller->getViewLodState())
	return false;
    return controller->getViewLodState()->hasCadPresentationAssemblies() != FALSE;
}

static bool
test_camera_zoom_and_selection_stress(const char *db_path)
{
    bu_log("RUN stress: camera_zoom_and_selection_stress\n");
    std::unique_ptr<struct ged, decltype(&ged_close)> gedp(
	ged_open("db", db_path, 1), ged_close);
    if (!gedp)
	return false;

    struct ged_view_context *view = ged_view_active_ctx(gedp.get());
    if (draw_test_obol_view_init(gedp.get(), view,
	    STRESS_RENDER_SIZE, STRESS_RENDER_SIZE) != BRLCAD_OK)
	return false;

    BObolViewController *controller = static_cast<BObolViewController *>(
	bobol_display_endpoint_controller(
	    ged_view_context_obol_endpoint_get(view)));
    if (!controller)
	return false;

    if (run_cmd(gedp.get(), {"draw", "-m1", "all.g"}) != BRLCAD_OK)
	return false;
    (void)run_cmd(gedp.get(), {"autoview"});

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
	(void)run_cmd(gedp.get(), {"view", "aet", steps[i].az, steps[i].el, "0"});
	(void)run_cmd(gedp.get(), {"view", "size", steps[i].size});
	if (i == 2)
	    (void)run_cmd(gedp.get(), {"select", "add", "all.g/sub_00.c"});
	else if (i == 5)
	    (void)run_cmd(gedp.get(), {"select", "add", "all.g/sub_01.c/bot_01_00.s"});
	else if (i == 8)
	    (void)run_cmd(gedp.get(), {"select", "rm", "all.g/sub_00.c"});
	else if (i == 10)
	    (void)run_cmd(gedp.get(), {"select", "clear"});
	if (!render_one_frame(gedp.get(), view)) {
	    controller->endLodInteraction();
	    return false;
	}
    }
    controller->endLodInteraction();

    (void)run_cmd(gedp.get(), {"autoview"});
    if (!drain_and_verify_nonempty(gedp.get(), view, "camera_zoom_and_selection_stress"))
	return false;

    if (run_cmd(gedp.get(), {"Z"}) != BRLCAD_OK)
	return false;
    if (!draw_test_obol_progressive_drain(gedp.get(), view, 2000, 1))
	return false;
    if (count_realized_shapes(view) != 0 || view_has_cad_presentations(view)) {
	bu_log("FAIL [camera_zoom_and_selection_stress]: leaked state after Z "
	       "(shapes=%d presentations=%d)\n",
	       count_realized_shapes(view),
	       view_has_cad_presentations(view) ? 1 : 0);
	return false;
    }
    bu_log("PASS stress: camera_zoom_and_selection_stress\n");
    return true;
}

static bool
test_cross_session_cache_invalidation(const char *db_path)
{
    bu_log("RUN stress: cross_session_cache_invalidation\n");

    /* Session 1: populate warm leaf-manifest and PoP caches from cold start. */
    {
	std::unique_ptr<struct ged, decltype(&ged_close)> gedp(
	    ged_open("db", db_path, 1), ged_close);
	if (!gedp)
	    return false;
	struct ged_view_context *view = ged_view_active_ctx(gedp.get());
	if (draw_test_obol_view_init(gedp.get(), view,
		STRESS_RENDER_SIZE, STRESS_RENDER_SIZE) != BRLCAD_OK)
	    return false;
	if (run_cmd(gedp.get(), {"draw", "-m1", "all.g"}) != BRLCAD_OK)
	    return false;
	(void)run_cmd(gedp.get(), {"autoview"});
	if (!drain_and_verify_nonempty(gedp.get(), view,
		"cross_session_cache_invalidation_session1"))
	    return false;
	if (!scene_contains_name(view, "sub_11.c") ||
	    !scene_contains_name(view, "bot_03_00.s")) {
	    bu_log("FAIL [cross_session_cache_invalidation]: baseline objects missing in session 1\n");
	    return false;
	}
    }

    /* Session 2: mutate/kill descendants without directly modifying all.g,
     * interrupting warm-manifest streaming and closing immediately. */
    {
	std::unique_ptr<struct ged, decltype(&ged_close)> gedp(
	    ged_open("db", db_path, 1), ged_close);
	if (!gedp)
	    return false;
	db_add_changed_clbk(gedp->dbip, &stress_changed_callback, gedp.get());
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
	(void)run_cmd(gedp.get(), {"Z"});
    }

    /* Session 3: reopen and verify the warm manifest cache does not resurrect
     * deleted descendants from Session 1. */
    {
	std::unique_ptr<struct ged, decltype(&ged_close)> gedp(
	    ged_open("db", db_path, 1), ged_close);
	if (!gedp)
	    return false;
	struct ged_view_context *view = ged_view_active_ctx(gedp.get());
	if (draw_test_obol_view_init(gedp.get(), view,
		STRESS_RENDER_SIZE, STRESS_RENDER_SIZE) != BRLCAD_OK)
	    return false;
	if (run_cmd(gedp.get(), {"draw", "-m1", "all.g"}) != BRLCAD_OK)
	    return false;
	(void)run_cmd(gedp.get(), {"autoview"});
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
	BObolViewController *controller = static_cast<BObolViewController *>(
	    bobol_display_endpoint_controller(
		ged_view_context_obol_endpoint_get(view)));
	BObolSceneController scene(controller->getRenderSceneRoot());
	bool saw_updated_color = false;
	const SbColor expected_rgb(250.0f / 255.0f, 10.0f / 255.0f, 10.0f / 255.0f);
	for (int i = 0; i < scene.getRealizedShapeSummaryCount(); ++i) {
	    BObolRealizedShapeSummary sum;
	    if (!scene.getRealizedShapeSummary(i, sum) || !sum.valid)
		continue;
	    if (strstr(sum.path.getString(), "sub_00.c/") == NULL)
		continue;
	    if (sum.materialColorValid &&
		sum.materialColor.equals(expected_rgb, 0.02f)) {
		saw_updated_color = true;
		break;
	    }
	}
	if (!saw_updated_color) {
	    bu_log("FAIL [cross_session_cache_invalidation]: stale warm cache "
		   "masked updated mater color on sub_00.c\n");
	    return false;
	}
	if (run_cmd(gedp.get(), {"Z"}) != BRLCAD_OK)
	    return false;
	if (!draw_test_obol_progressive_drain(gedp.get(), view, 2000, 1))
	    return false;
	if (count_realized_shapes(view) != 0)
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
    std::unique_ptr<struct ged, decltype(&ged_close)> gedp(
	ged_open("db", db_path, 1), ged_close);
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
	if (i == 0)
	    (void)run_cmd(gedp.get(), {"autoview"});
	if (i == 1) {
	    (void)run_cmd(gedp.get(), {"view", "aet", "65", "30", "0"});
	    (void)run_cmd(gedp.get(), {"view", "size", "60"});
	} else if (i == 4) {
	    (void)run_cmd(gedp.get(), {"autoview"});
	}
	if (!render_one_frame(gedp.get(), view))
	    return false;
    }

    if (!drain_and_verify_nonempty(gedp.get(), view, "mixed_brep_csg_wboit_stress"))
	return false;

    /* Zoom tightly onto brep_00.s after convergence to exercise BREP/CSG
     * close-up retargeting under translucency. */
    (void)run_cmd(gedp.get(), {"view", "center", "2", "2", "2"});
    (void)run_cmd(gedp.get(), {"view", "size", "10"});
    if (!drain_and_verify_nonempty(gedp.get(), view,
	    "mixed_brep_csg_wboit_zoom_in"))
	return false;

    if (run_cmd(gedp.get(), {"Z"}) != BRLCAD_OK)
	return false;
    if (!draw_test_obol_progressive_drain(gedp.get(), view, 2000, 1))
	return false;
    if (count_realized_shapes(view) != 0 || view_has_cad_presentations(view)) {
	bu_log("FAIL [mixed_brep_csg_wboit_stress]: leaked state after Z\n");
	return false;
    }
    bu_log("PASS stress: mixed_brep_csg_wboit_stress\n");
    return true;
}

static bool
test_long_session_memory_stability(const char *db_path)
{
    bu_log("RUN stress: long_session_memory_stability\n");

    /* Part A: 20 full draw -> converge -> Z cycles in a single session. */
    size_t rss_after_warmup = 0;
    size_t rss_after_cycles = 0;
    {
	std::unique_ptr<struct ged, decltype(&ged_close)> gedp(
	    ged_open("db", db_path, 1), ged_close);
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
	    if (cycle == 0)
		(void)run_cmd(gedp.get(), {"autoview"});
	    if (!drain_and_verify_nonempty(gedp.get(), view,
		    "long_session_memory_stability"))
		return false;
	    if (run_cmd(gedp.get(), {"Z"}) != BRLCAD_OK)
		return false;
	    if (!draw_test_obol_progressive_drain(gedp.get(), view, 2000, 1))
		return false;
	    if (count_realized_shapes(view) != 0 ||
		view_has_cad_presentations(view)) {
		bu_log("FAIL [long_session_memory_stability]: leaked state at cycle %d "
		       "(shapes=%d presentations=%d)\n",
		       cycle, count_realized_shapes(view),
		       view_has_cad_presentations(view) ? 1 : 0);
		return false;
	    }
	    if (cycle == 3)
		rss_after_warmup = current_process_rss_bytes();
	}
	rss_after_cycles = current_process_rss_bytes();
    }

    /* Part B: 5 full ged_open -> draw -> converge -> Z -> ged_close cycles. */
    for (int session = 0; session < 5; ++session) {
	std::unique_ptr<struct ged, decltype(&ged_close)> gedp(
	    ged_open("db", db_path, 1), ged_close);
	if (!gedp)
	    return false;
	struct ged_view_context *view = ged_view_active_ctx(gedp.get());
	if (draw_test_obol_view_init(gedp.get(), view,
		STRESS_RENDER_SIZE, STRESS_RENDER_SIZE) != BRLCAD_OK)
	    return false;
	if (run_cmd(gedp.get(), {"draw", "-m1", "all.g"}) != BRLCAD_OK)
	    return false;
	(void)run_cmd(gedp.get(), {"autoview"});
	if (!drain_and_verify_nonempty(gedp.get(), view,
		"long_session_reopen"))
	    return false;
	if (run_cmd(gedp.get(), {"Z"}) != BRLCAD_OK)
	    return false;
	if (!draw_test_obol_progressive_drain(gedp.get(), view, 2000, 1))
	    return false;
    }
    const size_t rss_final = current_process_rss_bytes();

    if (rss_after_warmup > 0 && rss_after_cycles > 0 && rss_final > 0) {
	constexpr size_t max_allowed_growth = 64u * 1024u * 1024u;
	bu_log("  RSS warmup=%.1f MB after_20_cycles=%.1f MB final=%.1f MB\n",
	    rss_after_warmup / (1024.0 * 1024.0),
	    rss_after_cycles / (1024.0 * 1024.0),
	    rss_final / (1024.0 * 1024.0));
	if (rss_after_cycles > rss_after_warmup + max_allowed_growth ||
	    rss_final > rss_after_warmup + max_allowed_growth) {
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
test_bot_lod_and_budget_stress(const char *db_path)
{
    bu_log("RUN stress: bot_lod_and_budget_stress\n");
    std::unique_ptr<struct ged, decltype(&ged_close)> gedp(
	ged_open("db", db_path, 1), ged_close);
    if (!gedp)
	return false;
    db_add_changed_clbk(gedp->dbip, &stress_changed_callback, gedp.get());

    struct ged_view_context *view = ged_view_active_ctx(gedp.get());
    if (draw_test_obol_view_init(gedp.get(), view,
	    STRESS_RENDER_SIZE, STRESS_RENDER_SIZE) != BRLCAD_OK)
	return false;

    BObolViewController *controller = static_cast<BObolViewController *>(
	bobol_display_endpoint_controller(
	    ged_view_context_obol_endpoint_get(view)));
    if (!controller)
	return false;

    /* 1. Cold PoP build and convergence on 35,840 BoT triangles. */
    if (run_cmd(gedp.get(), {"draw", "-m1", "bot_all.g"}) != BRLCAD_OK)
	return false;
    (void)run_cmd(gedp.get(), {"autoview"});
    if (!drain_and_verify_nonempty(gedp.get(), view, "bot_lod_cold_converge"))
	return false;

    /* 2. Tight residency budget + forced eviction + zoom-in/out re-admission. */
    const SbBool had_budget = controller->hasMeshResidencyBudget();
    const size_t saved_budget = controller->getMaxResidentMeshBytes();
    controller->setMeshResidencyBudget(256u * 1024u);
    (void)controller->evictMeshPayloadsToBudget(128u * 1024u);
    (void)run_cmd(gedp.get(), {"view", "size", "18"});
    if (!render_one_frame(gedp.get(), view))
	return false;
    (void)run_cmd(gedp.get(), {"view", "aet", "125", "35", "0"});
    (void)run_cmd(gedp.get(), {"view", "size", "120"});
    if (!render_one_frame(gedp.get(), view))
	return false;
    if (had_budget)
	controller->setMeshResidencyBudget(saved_budget);
    else
	controller->clearMeshResidencyBudget();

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

    (void)run_cmd(gedp.get(), {"autoview"});
    if (!drain_and_verify_nonempty(gedp.get(), view, "bot_lod_and_budget_stress"))
	return false;
    if (scene_contains_name(view, "hibot_3_00.s")) {
	bu_log("FAIL [bot_lod_and_budget_stress]: killed high-poly BoT remained in scene\n");
	return false;
    }

    if (run_cmd(gedp.get(), {"Z"}) != BRLCAD_OK)
	return false;
    if (!draw_test_obol_progressive_drain(gedp.get(), view, 2000, 1))
	return false;
    if (count_realized_shapes(view) != 0 || view_has_cad_presentations(view)) {
	bu_log("FAIL [bot_lod_and_budget_stress]: leaked state after Z\n");
	return false;
    }
    bu_log("PASS stress: bot_lod_and_budget_stress\n");
    return true;
}

int
main(int argc, char **argv)
{
    bu_setprogname(argv[0]);
    const char *only = (argc == 2) ? argv[1] : NULL;
    if (argc > 2)
	return EXIT_FAILURE;

    char db_path[MAXPATHLEN] = {0};
    FILE *tmp = bu_temp_file(db_path, sizeof(db_path));
    if (!tmp)
	return EXIT_FAILURE;
    if (std::fclose(tmp) != 0) {
	bu_file_delete(db_path);
	return EXIT_FAILURE;
    }

    char mut_db_path[MAXPATHLEN] = {0};
    FILE *mut_tmp = bu_temp_file(mut_db_path, sizeof(mut_db_path));
    if (!mut_tmp) {
	bu_file_delete(db_path);
	return EXIT_FAILURE;
    }
    if (std::fclose(mut_tmp) != 0) {
	bu_file_delete(db_path);
	bu_file_delete(mut_db_path);
	return EXIT_FAILURE;
    }

    char cache_db_path[MAXPATHLEN] = {0};
    FILE *cache_tmp = bu_temp_file(cache_db_path, sizeof(cache_db_path));
    if (!cache_tmp || std::fclose(cache_tmp) != 0) {
	bu_file_delete(db_path);
	bu_file_delete(mut_db_path);
	if (cache_db_path[0])
	    bu_file_delete(cache_db_path);
	return EXIT_FAILURE;
    }

    char mixed_db_path[MAXPATHLEN] = {0};
    FILE *mixed_tmp = bu_temp_file(mixed_db_path, sizeof(mixed_db_path));
    if (!mixed_tmp || std::fclose(mixed_tmp) != 0) {
	bu_file_delete(db_path);
	bu_file_delete(mut_db_path);
	bu_file_delete(cache_db_path);
	if (mixed_db_path[0])
	    bu_file_delete(mixed_db_path);
	return EXIT_FAILURE;
    }

    char bot_db_path[MAXPATHLEN] = {0};
    FILE *bot_tmp = bu_temp_file(bot_db_path, sizeof(bot_db_path));
    if (!bot_tmp || std::fclose(bot_tmp) != 0) {
	bu_file_delete(db_path);
	bu_file_delete(mut_db_path);
	bu_file_delete(cache_db_path);
	bu_file_delete(mixed_db_path);
	if (bot_db_path[0])
	    bu_file_delete(bot_db_path);
	return EXIT_FAILURE;
    }

    ON::Begin();
    bool ok = create_stress_fixture(db_path) &&
	create_stress_fixture(mut_db_path) &&
	create_stress_fixture(cache_db_path) &&
	create_mixed_brep_csg_fixture(mixed_db_path) &&
	create_high_poly_bot_fixture(bot_db_path);
    if (ok) {
	if (!only || BU_STR_EQUAL(only, "concurrent_db_mutations"))
	    ok = test_concurrent_db_mutations(mut_db_path) && ok;
	if (!only || BU_STR_EQUAL(only, "mode_and_transparency_churn"))
	    ok = test_mode_and_transparency_churn(db_path) && ok;
	if (!only || BU_STR_EQUAL(only, "quad_view_churn"))
	    ok = test_quad_view_churn(db_path) && ok;
	if (!only || BU_STR_EQUAL(only, "cancellation_storms"))
	    ok = test_cancellation_storms(db_path) && ok;
	if (!only || BU_STR_EQUAL(only, "camera_zoom_and_selection_stress"))
	    ok = test_camera_zoom_and_selection_stress(db_path) && ok;
	if (!only || BU_STR_EQUAL(only, "cross_session_cache_invalidation"))
	    ok = test_cross_session_cache_invalidation(cache_db_path) && ok;
	if (!only || BU_STR_EQUAL(only, "mixed_brep_csg_wboit_stress"))
	    ok = test_mixed_brep_csg_wboit_stress(mixed_db_path) && ok;
	if (!only || BU_STR_EQUAL(only, "long_session_memory_stability"))
	    ok = test_long_session_memory_stability(db_path) && ok;
	if (!only || BU_STR_EQUAL(only, "bot_lod_and_budget_stress"))
	    ok = test_bot_lod_and_budget_stress(bot_db_path) && ok;
    }
    ON::End();

    bu_file_delete(db_path);
    bu_file_delete(mut_db_path);
    bu_file_delete(cache_db_path);
    bu_file_delete(mixed_db_path);
    bu_file_delete(bot_db_path);
    return ok ? EXIT_SUCCESS : EXIT_FAILURE;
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
