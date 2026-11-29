/*                         T E X T U R E . C P P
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
/** @file texture.cpp
 *
 * Exercise retained BoT UV seams, per-instance images, and database image updates.
 */

#include "common.h"

#include <algorithm>
#include <cstdio>
#include <string>

#include "bu/app.h"
#include "bu/env.h"
#include "bu/file.h"
#include "bu/log.h"
#include "bu/malloc.h"
#include "BObol/BDatabaseSource.h"
#include "BObol/BDisplayEndpoint.h"
#include "BObol/BViewController.h"
#include "ged/display_obol_private.h"
#include "ged/display.h"
#include "ged/draw.h"
#include "ged/event.h"
#include "ged/view.h"
#include "view_test_util.h"
#include <Inventor/SoDB.h>
#include "ged.h"
#include "wdb.h"



static const int image_size = 192;
static const fastf_t view_scale = 120.0;
static const int source_face_count = 8;
static const char *const mesh_name = "seam.s";

static const unsigned char image_a[] = {
    255, 0, 0, 0, 0, 0, 255, 255, 0,
    0, 255, 0, 0, 0, 0, 0, 0, 255
};
static const unsigned char image_b[] = {
    0, 255, 255, 0, 0, 0, 0, 0, 255,
    255, 0, 255, 0, 0, 0, 255, 0, 0
};

static bool
write_image(struct rt_wdb *wdbp, const char *name, const unsigned char *data)
{
    return mk_binunif(wdbp, name, data, WDB_BINUNIF_UINT8, sizeof(image_a)) == 0;
}

static bool
write_region(struct rt_wdb *wdbp, const char *name, const char *shader,
	const char *params, fastf_t x, fastf_t y, const unsigned char *color, bool rotate = false)
{
    struct wmember member;
    BU_LIST_INIT(&member.l);
    mat_t transform;
    MAT_IDN(transform);
    if (rotate) {
	// Turn the mesh around Z to exercise transformed bounds on both axes.
	transform[0] = transform[5] = -1.0;
    }
    MAT_DELTAS(transform, x, y, 0);
    return mk_addmember(mesh_name, &member.l, transform, WMOP_UNION) &&
	mk_lrcomb(wdbp, name, &member, 1, shader, params, color, 0, 0, 0, 100, 0) == 0;
}

static bool
write_fixture(const char *path)
{
    struct rt_wdb *wdbp = wdb_fopen(path);
    if (!wdbp)
	return false;

    // Tiny faces precede the panels to expose any mismatch between source
    // corner order and the triangles which cover the sampled pixels.
    const point_t vertices[] = {
	{-66,-52,0}, {-65.98,-52,0}, {-66,-51.98,0},
	{-63,-52,0}, {-62.98,-52,0}, {-63,-51.98,0},
	{-60,-52,0}, {-59.98,-52,0}, {-60,-51.98,0},
	{-57,-52,0}, {-56.98,-52,0}, {-57,-51.98,0},
	{-90,-36,0}, {-50,-36,0}, {-10,-36,0},
	{-90,12,0}, {-50,12,0}, {-10,12,0}
    };
    const int faces[] = {
	0,2,1, 3,5,4, 6,8,7, 9,11,10,
	12,16,13, 12,15,16, 13,17,14, 13,16,17
    };
    // The two panels share position indices at the seam. The right panel
    // uses a different image column, with the same vertical UV range.
    point_t uvs[] = {
	{0.5,0.5,0}, {1.0/6,0.25,0}, {1.0/6,0.75,0},
	{5.0/6,0.25,0}, {5.0/6,0.75,0}
    };
    int face_uvs[] = {
	0,0,0, 0,0,0, 0,0,0, 0,0,0,
	1,2,1, 1,2,2, 3,4,3, 3,4,4
    };

    const unsigned char plain[] = {255, 128, 32};
    const bool ok = mk_bot_w_normals_and_uvs(wdbp, mesh_name, RT_BOT_SURFACE, RT_BOT_CW,
	RT_BOT_HAS_TEXTURE_UVS, sizeof(vertices)/sizeof(vertices[0]), source_face_count,
	vertices[0], faces, NULL, NULL, 0, NULL, NULL, sizeof(uvs)/sizeof(uvs[0]),
	uvs[0], face_uvs) == 0 &&
	write_image(wdbp, "image_a", image_a) && write_image(wdbp, "image_b", image_b) &&
	write_region(wdbp, "left.r", "texture", "obj=image_a w=3 n=2", 0, 0, NULL) &&
	write_region(wdbp, "right.r", "texture", "obj=image_b w=3 n=2", 0, -24, NULL, true) &&
	write_region(wdbp, "plain.r", NULL, NULL, 50, 75, plain);
    db_close(wdbp->dbip);
    return ok;
}

struct sample {
    fastf_t x;
    fastf_t y;
    unsigned char rgb[3];
};

static bool
check_frame(struct ged *gedp, struct ged_view_context *view, const char *stage, bool image_updated = false, const unsigned char *left_color = NULL)
{
    const sample samples[] = {
	{-72, -32, {255, 0, 0}},
	{-72,   8, {0, 255, 0}},
	{-30,   8, {0, 0, 255}},
	{ 28, -32, {255, 0, 0}},
	{ 70,   8, {0, 255, 255}},
	{-20,  64, {255, 128, 32}}
    };
    mat_t identity;
    MAT_IDN(identity);
    bv_scale_set(DRAW_TEST_BV(view), view_scale);
    bv_rotation_set(DRAW_TEST_BV(view), identity);
    bv_center_mat_set(DRAW_TEST_BV(view), identity);
    if (!draw_test_obol_progressive_drain(gedp, view, 2000, 1))
	return false;
    auto *controller = static_cast<BObolViewController *>(
	bobol_display_endpoint_controller(ged_view_context_obol_endpoint_get(view)));
    if (!controller || !controller->syncCameraFromViewContext(view))
	return false;
    controller->setLightingEnabled(FALSE);
    static SoDB::ContextManager *manager = SoDB::createOSMesaContextManager();
    unsigned char *pixels = NULL;
    const SbColor black(0.0f, 0.0f, 0.0f);
    if (controller->renderToImage(&pixels, 0, 0, &black, manager, NULL) != BRLCAD_OK || !pixels)
	return false;
    controller->noteFramePresented();

    bool ok = true;
    for (size_t i = 0; i < sizeof(samples)/sizeof(samples[0]); i++) {
	const sample &s = samples[i];
	const int x = (int)((s.x / view_scale + 1.0) * image_size / 2);
	const int y = (int)((s.y / view_scale + 1.0) * image_size / 2);
	const unsigned char *actual = &pixels[(y * image_size + x) * 3];
	unsigned char normalized[3];
	if ((i == sizeof(samples)/sizeof(samples[0]) - 1 || (left_color && i < 3)) && actual[0]) {
	    // The untextured control follows the view's lighting policy.
	    for (int channel = 0; channel < 3; ++channel)
		normalized[channel] = static_cast<unsigned char>(
		    std::min(255, 255 * static_cast<int>(actual[channel]) / actual[0]));
	    actual = normalized;
	}
	const unsigned char *expected = s.rgb;
	if (left_color && i < 3) {
	    expected = left_color;
	} else if (image_updated && i < 3) {
	    const int texels[] = {0, 3, 5};
	    expected = &image_b[texels[i]*3];
	}
	// Samples near the edge still blend slightly with the other row.
	const int tolerance = 33;
	for (int channel = 0; channel < 3; channel++) {
	    if (abs((int)actual[channel] - expected[channel]) <= tolerance)
		continue;
	    bu_log("%s pixel (%d,%d): got %u/%u/%u, expected %u/%u/%u\n",
		stage, x, y, actual[0], actual[1], actual[2],
		expected[0], expected[1], expected[2]);
	    ok = false;
	    break;
	}
    }
    bu_free(pixels, "texture test pixels");
    return ok;
}

int
main(int argc, char **argv)
{
    bu_setprogname(argv[0]);
    if (argc != 1)
	return 1;
    char path[MAXPATHLEN] = {};
    FILE *temporary = bu_temp_file(path, sizeof(path));
    if (!temporary)
	return 1;
    std::fclose(temporary);
    if (!write_fixture(path))
	bu_exit(EXIT_FAILURE, "Could not write the texture fixture\n");
    struct ged *gedp = ged_open("db", path, 1);
    if (!gedp)
	bu_exit(EXIT_FAILURE, "Could not open the texture fixture\n");
    struct ged_view_context *view = ged_view_active_ctx(gedp);
    if (draw_test_obol_view_init(gedp, view, image_size, image_size) != BRLCAD_OK)
	bu_exit(EXIT_FAILURE, "Could not initialize the retained view\n");
    mat_t identity;
    MAT_IDN(identity);
    bv_scale_set(DRAW_TEST_BV(view), view_scale);
    bv_rotation_set(DRAW_TEST_BV(view), identity);
    bv_center_mat_set(DRAW_TEST_BV(view), identity);
    const char *draw[] = {"draw", "-m1", "left.r", "right.r", "plain.r"};
    if (ged_exec_draw(gedp, 5, draw) != BRLCAD_OK)
	bu_exit(EXIT_FAILURE, "Could not draw the texture fixture: %s\n",
	    bu_vls_cstr(gedp->ged_result_str));
    bool ok = check_frame(gedp, view, "Full detail");
    ok = check_frame(gedp, view, "Retained repeat") && ok;
    const char *enable[] = {"view", "lod", "mesh", "1"};
    const char *disable[] = {"view", "lod", "mesh", "0"};
    const char *threshold[] = {"view", "lod", "bot_threshold", "1"};
    ok = ged_exec_view(gedp, 4, threshold) == BRLCAD_OK && ok;
    ok = ged_exec_view(gedp, 4, enable) == BRLCAD_OK && ok;
    ok = check_frame(gedp, view, "Mesh LoD enabled") && ok;

    auto *database = wdb_dbopen(gedp->dbip, RT_WDB_TYPE_DB_DEFAULT);
    ok = write_image(database, "image_a", image_b) && ok;
    ok = ged_event_notify_object_modified(gedp, "image_a", 1, NULL) >= 0 && ok;
    ok = check_frame(gedp, view, "Updated image with retained geometry", true) && ok;
    ok = write_image(database, "image_a", image_a) && ok;
    ok = ged_event_notify_object_modified(gedp, "image_a", 1, NULL) >= 0 && ok;
    ok = check_frame(gedp, view, "Second image update") && ok;
    const char *remove_image[] = {"kill", "image_a"};
    ok = ged_exec_kill(gedp, 2, remove_image) == BRLCAD_OK && ok;
    const unsigned char fallback[] = {255, 0, 0};
    ok = check_frame(gedp, view, "Missing image fallback", false, fallback) && ok;
    ok = write_image(database, "image_a", image_b) && ok;
    ok = ged_event_notify_object_added(gedp, "image_a", NULL) >= 0 && ok;
    ok = check_frame(gedp, view, "Restored image", true) && ok;
    ok = ged_exec_view(gedp, 4, disable) == BRLCAD_OK && ok;
    ok = check_frame(gedp, view, "Mesh LoD disabled", true) && ok;

    const char *zap[] = {"zap"};
    ok = ged_exec_zap(gedp, 1, zap) == BRLCAD_OK && ok;
    const char *shaded[] = {"draw", "-m2", "left.r", "right.r", "plain.r"};
    ok = ged_exec_draw(gedp, 5, shaded) == BRLCAD_OK && ok;
    ok = check_frame(gedp, view, "All shaded", true) && ok;
    const unsigned char orange[] = {255, 128, 32};
    const char *override_color[] = {"draw", "-m2", "-C", "255/128/32", "left.r"};
    ok = ged_exec_draw(gedp, 5, override_color) == BRLCAD_OK && ok;
    ok = check_frame(gedp, view, "Color override", true, orange) && ok;
    ok = ged_exec_zap(gedp, 1, zap) == BRLCAD_OK && ok;
    ok = ged_exec_draw(gedp, 5, shaded) == BRLCAD_OK && ok;
    ok = check_frame(gedp, view, "Texture after redraw", true) && ok;
    ged_close(gedp);
    bu_file_delete(path);
    return ok ? 0 : 1;
}

/*
 * Local Variables:
 * mode: C++
 * tab-width: 8
 * c-basic-offset: 4
 * indent-tabs-mode: t
 * c-file-style: "stroustrup"
 * End:
 * ex: shiftwidth=4 tabstop=8
 */
