/*                     B O T _ P L O T . C P P
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 *
 * This library is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public License
 * version 2.1 as published by the Free Software Foundation.
 */

#include "common.h"

#include <cstdlib>
#include <cstring>
#include <initializer_list>
#include <string>

#include "bu.h"
#include "ged.h"
#include "ged/view_feature.h"
#include "rt/geom.h"
#include "wdb.h"

static int failures = 0;

#define CHECK(_condition, _message) do { \
    if (!(_condition)) { \
	bu_log("FAIL [%s:%d]: %s\n", __FILE__, __LINE__, (_message)); \
	++failures; \
    } \
} while (0)

static bool
write_fixture(const char *path)
{
    struct rt_wdb *writer = wdb_fopen(path);
    if (!writer)
	return false;

    fastf_t vertices[] = {0, 0, 0, 10, 0, 0, 0, 10, 0};
    int faces[] = {0, 1, 2};
    fastf_t thickness[] = {2};
    fastf_t normals[] = {0, 0, 1, 0, 0, 1, 0, 0, 1};
    int face_normals[] = {0, 1, 2};
    fastf_t uvs[] = {0, 0, 0, 1, 0, 0, 0, 1, 0};
    int face_uvs[] = {0, 1, 2};
    struct bu_bitv *face_mode = bu_bitv_new(1);
    unsigned char flags = RT_BOT_HAS_SURFACE_NORMALS | RT_BOT_USE_NORMALS |
	RT_BOT_HAS_TEXTURE_UVS;
    int ret = mk_bot_w_normals_and_uvs(writer, "triangle.bot", RT_BOT_PLATE,
	RT_BOT_CCW, flags, 3, 1, vertices, faces, thickness, face_mode,
	3, normals, face_normals, 3, uvs, face_uvs);
    bu_bitv_free(face_mode);
    db_close(writer->dbip);
    return ret == 0;
}

static size_t
feature_point_count(struct ged *gedp, const char *feature_name)
{
    struct ged_view_context *view_ctx = ged_view_active_ctx(gedp);
    if (!view_ctx || !ged_view_feature_exists(view_ctx, feature_name))
	return 0;
    size_t count = ged_view_feature_metadata_count(view_ctx, feature_name);
    struct bu_vls key = BU_VLS_INIT_ZERO;
    struct bu_vls val = BU_VLS_INIT_ZERO;
    size_t points = 0;
    for (size_t i = 0; i < count; i++) {
	if (!ged_view_feature_metadata_copy(view_ctx, feature_name, i, &key, &val))
	    continue;
	if (BU_STR_EQUAL(bu_vls_cstr(&key), "result.point_count")) {
	    points = (size_t)std::strtoull(bu_vls_cstr(&val), NULL, 10);
	    break;
	}
    }
    bu_vls_free(&key);
    bu_vls_free(&val);
    return points;
}

static void
run_plot(struct ged *gedp, const char *type)
{
    const char *command[] = {"bot", "plot", "triangle.bot", type};
    CHECK(ged_exec_bot(gedp, 4, command) == BRLCAD_OK, type);
    std::string feature = std::string("bot::_BOT_") + type + "_triangle.bot";
    CHECK(feature_point_count(gedp, feature.c_str()) > 0, feature.c_str());
}

int
main(int argc, char **argv)
{
    bu_setprogname(argv[0]);
    if (argc != 2 || !write_fixture(argv[1]))
	return 1;

    struct ged *gedp = ged_open("db", argv[1], 1);
    if (!gedp)
	return 1;

    const char *face[] = {"bot", "plot", "triangle.bot", "F", "0"};
    CHECK(ged_exec_bot(gedp, 5, face) == BRLCAD_OK, "crosshatched face plot failed");
    CHECK(feature_point_count(gedp, "bot::_BOT_F_triangle.bot") >= 18,
	"face plot did not emit crosshatching");

    const char *outline[] = {"bot", "plot", "triangle.bot", "F", "--outline", "0"};
    CHECK(ged_exec_bot(gedp, 6, outline) == BRLCAD_OK, "outline face plot failed");
    CHECK(feature_point_count(gedp, "bot::_BOT_F_triangle.bot") == 6,
	"outline face plot did not emit 3 boundary segments");

    const char *legacy[] = {"bot", "plot", "triangle.bot", "0"};
    CHECK(ged_exec_bot(gedp, 4, legacy) == BRLCAD_OK, "legacy face plot syntax failed");
    CHECK(feature_point_count(gedp, "bot::_BOT_F_triangle.bot") >= 18,
	"legacy face plot did not emit crosshatching");

    for (const char *type : {"E", "V", "FN", "N", "P", "UV"})
	run_plot(gedp, type);

    const char *invalid[] = {"bot", "plot", "triangle.bot", "F", "1"};
    CHECK(ged_exec_bot(gedp, 5, invalid) == BRLCAD_ERROR,
	"out-of-range face index was accepted");

    const char *edge_info[] = {"bot", "info", "triangle.bot", "E", "0"};
    CHECK(ged_exec_bot(gedp, 5, edge_info) == BRLCAD_OK,
	"edge information failed");
    CHECK(std::strstr(bu_vls_cstr(gedp->ged_result_str), "E[0]:") != NULL,
	"edge information omitted its edge identifier");

    const char *pick_help[] = {"bot", "-h", "pick"};
    CHECK(ged_exec_bot(gedp, 3, pick_help) == BRLCAD_OK,
	"pick help failed");
    CHECK(std::strstr(bu_vls_cstr(gedp->ged_result_str),
	"pick <objname>") != NULL, "pick help still advertises object-first syntax");

    ged_close(gedp);
    bu_file_delete(argv[1]);
    return failures ? 1 : 0;
}

// Local Variables:
// tab-width: 8
// mode: C++
// c-basic-offset: 4
// indent-tabs-mode: t
// c-file-style: "stroustrup"
// End:
// ex: shiftwidth=4 tabstop=8
