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

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <string>
#include <vector>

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

    bool ok = create_stress_fixture(db_path) &&
	create_stress_fixture(mut_db_path);
    if (ok) {
	if (!only || BU_STR_EQUAL(only, "concurrent_db_mutations"))
	    ok = test_concurrent_db_mutations(mut_db_path) && ok;
	if (!only || BU_STR_EQUAL(only, "mode_and_transparency_churn"))
	    ok = test_mode_and_transparency_churn(db_path) && ok;
	if (!only || BU_STR_EQUAL(only, "quad_view_churn"))
	    ok = test_quad_view_churn(db_path) && ok;
	if (!only || BU_STR_EQUAL(only, "cancellation_storms"))
	    ok = test_cancellation_storms(db_path) && ok;
    }

    bu_file_delete(db_path);
    bu_file_delete(mut_db_path);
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
