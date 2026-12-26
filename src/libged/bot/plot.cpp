/*                        P L O T . C P P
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
/** @file libged/bot/plot.cpp
 *
 * Visual inspection of BoT mesh components and per-face data.
 */

#include "common.h"

#include <array>
#include <climits>
#include <cmath>
#include <cstdio>
#include <set>
#include <vector>

#include "bg/line_layer.h"
#include "bu/cmd.h"
#include "bu/opt.h"
#include "ged/view_feature_batch.h"
#include "rt/primitives/bot.h"

#include "../ged_private.h"
#include "./ged_bot.h"

static_assert(sizeof(std::array<fastf_t, 3>) == sizeof(point_t),
    "plot point storage must match point_t layout");

struct _ged_bot_iplot {
    struct _ged_bot_info *gb;
    struct bu_vls *vls;
    const struct bu_cmdtab *cmds;
    const struct rt_bot_internal *bot;
};

struct _bot_plot_line_buf {
    std::vector<std::array<fastf_t, 3>> points;
    std::vector<int> cmds;
};

static int
_bot_plot_msgs(void *bs, int argc, const char **argv, const char *usage, const char *purpose)
{
    struct _ged_bot_iplot *gib = (struct _ged_bot_iplot *)bs;
    if (argc == 2 && BU_STR_EQUAL(argv[1], HELPFLAG)) {
	bu_vls_printf(gib->vls, "%s\n%s\n", usage, purpose);
	return 1;
    }
    if (argc == 2 && BU_STR_EQUAL(argv[1], PURPOSEFLAG)) {
	bu_vls_printf(gib->vls, "%s\n", purpose);
	return 1;
    }
    return 0;
}

static struct ged_view_feature_style
_bot_plot_style(const struct _ged_bot_iplot *gib)
{
    unsigned char rgb[3] = {255, 255, 0};
    if (gib->gb->color)
	bu_color_to_rgb_chars(gib->gb->color, rgb);
    struct ged_view_feature_style style = ged_view_feature_style_default();
    style.color_valid = 1;
    VSET(style.color, rgb[0], rgb[1], rgb[2]);
    return style;
}

static int
_bot_plot_publish_lines(struct _ged_bot_iplot *gib, const char *type,
	const char *result_kind, const struct _bot_plot_line_buf &buf)
{
    struct bu_vls root = BU_VLS_INIT_ZERO;
    bu_vls_sprintf(&root, "bot::_BOT_%s_%s", type, gib->gb->solid_name.c_str());
    struct ged_view_feature_style style = _bot_plot_style(gib);
    const point_t *pts = buf.points.empty() ? NULL :
	reinterpret_cast<const point_t *>(buf.points.data());
    const int *cmds = buf.cmds.empty() ? NULL : buf.cmds.data();
    int ret = _ged_view_feature_batch_publish_line_set(gib->gb->gedp,
	    bu_vls_cstr(&root), pts, cmds, buf.points.size(),
	    &style, "bot", "command-result", NULL, result_kind, 0);
    bu_vls_free(&root);
    return ret;
}

static int
_bot_plot_publish_points(struct _ged_bot_iplot *gib, const char *type,
	const char *result_kind, const std::vector<std::array<fastf_t, 3>> &points)
{
    struct ged_view_context *view_ctx = ged_view_active_ctx(gib->gb->gedp);
    if (!view_ctx)
	return BRLCAD_ERROR;

    struct bu_vls root = BU_VLS_INIT_ZERO;
    bu_vls_sprintf(&root, "bot::_BOT_%s_%s", type, gib->gb->solid_name.c_str());
    const char *name = bu_vls_cstr(&root);

    struct ged_view_feature_style style = _bot_plot_style(gib);
    style.visible = 1;
    style.selectable = 1;

    struct ged_view_feature_batch_desc desc = ged_view_feature_batch_desc_default();
    desc.owner_id = "bot";
    desc.owner_role = "command-result";

    struct ged_view_feature_batch *batch =
	ged_view_feature_batch_begin(view_ctx, &desc);
    if (!batch) {
	int ret = points.empty() && ged_view_feature_remove(view_ctx, name) ?
	    BRLCAD_OK : BRLCAD_ERROR;
	bu_vls_free(&root);
	return ret;
    }

    const point_t *pts = points.empty() ? NULL :
	reinterpret_cast<const point_t *>(points.data());
    const int published = ged_view_feature_batch_point_set_replace(
	    batch, name, pts, points.size(), &style);
    int metadata_published = 1;
    if (published && !points.empty()) {
	char count_buf[64] = {0};
	std::snprintf(count_buf, sizeof(count_buf), "%zu", points.size());
	struct ged_view_feature_metadata metadata[5];
	const char *keys[5] = {
	    "result.feature",
	    "result.format",
	    "result.point_count",
	    "result.owner",
	    "result.kind"
	};
	const char *vals[5] = {
	    name,
	    "point-set",
	    count_buf,
	    "bot",
	    result_kind
	};
	for (size_t i = 0; i < 5; i++) {
	    ged_view_feature_metadata_init(&metadata[i]);
	    metadata[i].key = keys[i];
	    metadata[i].value = vals[i];
	}
	metadata_published = ged_view_feature_batch_metadata_replace(
		batch, name, metadata, 5);
    }

    int ret = BRLCAD_ERROR;
    if (published && metadata_published && ged_view_feature_batch_commit(batch)) {
	ret = BRLCAD_OK;
    } else if (!published || !metadata_published) {
	ged_view_feature_batch_abort(batch);
    }

    bu_vls_free(&root);
    return ret;
}

static int
_bot_plot_indices(std::set<int> &indices, struct _ged_bot_iplot *gib,
	int argc, const char **argv, size_t count, const char *type)
{
    if (count > INT_MAX) {
	bu_vls_printf(gib->vls, "%s count exceeds supported index range\n", type);
	return BRLCAD_ERROR;
    }
    if (_bot_face_specifiers(indices, gib->vls, argc, argv) != BRLCAD_OK)
	return BRLCAD_ERROR;
    if (!indices.size()) {
	for (size_t i = 0; i < count; i++)
	    indices.insert((int)i);
    }
    for (int index : indices) {
	if (index < 0 || (size_t)index >= count) {
	    bu_vls_printf(gib->vls, "%s index %d out of range (0..%zu)\n",
		type, index, count ? count - 1 : 0);
	    return BRLCAD_ERROR;
	}
    }
    return BRLCAD_OK;
}

static int
_bot_plot_face_vertices(point_t vertices[3], struct _ged_bot_iplot *gib, int face_index)
{
    for (int corner = 0; corner < 3; corner++) {
	int vertex_index = gib->bot->faces[face_index * 3 + corner];
	if (vertex_index < 0 || (size_t)vertex_index >= gib->bot->num_vertices) {
	    bu_vls_printf(gib->vls, "face %d references invalid vertex %d\n",
		face_index, vertex_index);
	    return BRLCAD_ERROR;
	}
	VMOVE(vertices[corner], &gib->bot->vertices[vertex_index * 3]);
    }
    return BRLCAD_OK;
}

static int
_bot_plot_face_normal(vect_t normal, point_t vertices[3], struct _ged_bot_iplot *gib,
	int face_index)
{
    if (_bot_plot_face_vertices(vertices, gib, face_index) != BRLCAD_OK)
	return BRLCAD_ERROR;
    vect_t edge1, edge2;
    VSUB2(edge1, vertices[1], vertices[0]);
    VSUB2(edge2, vertices[2], vertices[0]);
    VCROSS(normal, edge1, edge2);
    if (ZERO(MAGNITUDE(normal))) {
	bu_vls_printf(gib->vls, "face %d is degenerate\n", face_index);
	return BRLCAD_ERROR;
    }
    VUNITIZE(normal);
    return BRLCAD_OK;
}

static fastf_t
_bot_plot_scale(const struct rt_bot_internal *bot)
{
    if (!bot->num_vertices)
	return 1.0;
    point_t minimum, maximum;
    VMOVE(minimum, bot->vertices);
    VMOVE(maximum, bot->vertices);
    for (size_t i = 1; i < bot->num_vertices; i++)
	VMINMAX(minimum, maximum, &bot->vertices[i * 3]);
    fastf_t diagonal = DIST_PNT_PNT(minimum, maximum);
    return ZERO(diagonal) ? 1.0 : 0.05 * diagonal;
}

static void
_bot_plot_line(struct _bot_plot_line_buf &buf, const point_t start, const point_t end)
{
    buf.points.push_back({start[X], start[Y], start[Z]});
    buf.cmds.push_back(BG_GEOMETRY_LINE_MOVE);
    buf.points.push_back({end[X], end[Y], end[Z]});
    buf.cmds.push_back(BG_GEOMETRY_LINE_DRAW);
}

static void
_bot_plot_hatched_face(struct _bot_plot_line_buf &buf, point_t vertices[3], bool hatch)
{
    _bot_plot_line(buf, vertices[0], vertices[1]);
    _bot_plot_line(buf, vertices[1], vertices[2]);
    _bot_plot_line(buf, vertices[2], vertices[0]);
    if (!hatch)
	return;

    const fastf_t fractions[] = {0.25, 0.5, 0.75};
    for (fastf_t fraction : fractions) {
	point_t first, second;
	VBLEND2(first, 1.0 - fraction, vertices[0], fraction, vertices[1]);
	VBLEND2(second, 1.0 - fraction, vertices[0], fraction, vertices[2]);
	_bot_plot_line(buf, first, second);
	VBLEND2(first, 1.0 - fraction, vertices[1], fraction, vertices[0]);
	VBLEND2(second, 1.0 - fraction, vertices[1], fraction, vertices[2]);
	_bot_plot_line(buf, first, second);
    }
}

extern "C" int
_bot_cmd_face_plot(void *bs, int argc, const char **argv)
{
    const char *usage = "bot [options] plot <objname> F [--outline] [[index][index-index]]";
    const char *purpose = "triangle faces, crosshatched by default";
    if (_bot_plot_msgs(bs, argc, argv, usage, purpose))
	return BRLCAD_OK;
    argc--; argv++;

    int outline = 0;
    struct bu_opt_desc options[2];
    BU_OPT(options[0], "", "outline", "", NULL, &outline, "Draw boundaries without crosshatching");
    BU_OPT_NULL(options[1]);
    argc = bu_opt_parse(((struct _ged_bot_iplot *)bs)->vls, argc, argv, options);
    if (argc < 0)
	return BRLCAD_ERROR;

    struct _ged_bot_iplot *gib = (struct _ged_bot_iplot *)bs;
    std::set<int> faces;
    if (_bot_plot_indices(faces, gib, argc, argv, gib->bot->num_faces, "face") != BRLCAD_OK)
	return BRLCAD_ERROR;

    struct _bot_plot_line_buf buf;
    buf.points.reserve(faces.size() * (outline ? 6 : 18));
    buf.cmds.reserve(faces.size() * (outline ? 6 : 18));
    for (int face_index : faces) {
	point_t vertices[3];
	if (_bot_plot_face_vertices(vertices, gib, face_index) != BRLCAD_OK)
	    return BRLCAD_ERROR;
	_bot_plot_hatched_face(buf, vertices, !outline);
    }
    return _bot_plot_publish_lines(gib, "F", "face-plot", buf);
}

extern "C" int
_bot_cmd_edge_plot(void *bs, int argc, const char **argv)
{
    const char *usage = "bot [options] plot <objname> E [[index][index-index]]";
    const char *purpose = "unique mesh edges";
    if (_bot_plot_msgs(bs, argc, argv, usage, purpose))
	return BRLCAD_OK;
    argc--; argv++;
    struct _ged_bot_iplot *gib = (struct _ged_bot_iplot *)bs;
    size_t *edge_vertices = NULL;
    size_t edge_count = rt_bot_get_edge_list(gib->bot, &edge_vertices);
    std::set<int> edges;
    if (_bot_plot_indices(edges, gib, argc, argv, edge_count, "edge") != BRLCAD_OK) {
	if (edge_vertices)
	    bu_free(edge_vertices, "BoT edge list");
	return BRLCAD_ERROR;
    }

    struct _bot_plot_line_buf buf;
    buf.points.reserve(edges.size() * 2);
    buf.cmds.reserve(edges.size() * 2);
    for (int edge_index : edges) {
	size_t first = edge_vertices[edge_index * 2];
	size_t second = edge_vertices[edge_index * 2 + 1];
	if (first >= gib->bot->num_vertices || second >= gib->bot->num_vertices) {
	    bu_vls_printf(gib->vls, "edge %d references an invalid vertex\n", edge_index);
	    bu_free(edge_vertices, "BoT edge list");
	    return BRLCAD_ERROR;
	}
	_bot_plot_line(buf, &gib->bot->vertices[first * 3],
	    &gib->bot->vertices[second * 3]);
    }
    if (edge_vertices)
	bu_free(edge_vertices, "BoT edge list");
    return _bot_plot_publish_lines(gib, "E", "edge-plot", buf);
}

extern "C" int
_bot_cmd_vertex_plot(void *bs, int argc, const char **argv)
{
    const char *usage = "bot [options] plot <objname> V [[index][index-index]]";
    const char *purpose = "mesh vertices";
    if (_bot_plot_msgs(bs, argc, argv, usage, purpose))
	return BRLCAD_OK;
    argc--; argv++;
    struct _ged_bot_iplot *gib = (struct _ged_bot_iplot *)bs;
    std::set<int> vertices;
    if (_bot_plot_indices(vertices, gib, argc, argv, gib->bot->num_vertices, "vertex") != BRLCAD_OK)
	return BRLCAD_ERROR;

    std::vector<std::array<fastf_t, 3>> points;
    points.reserve(vertices.size());
    for (int vertex_index : vertices) {
	const fastf_t *v = &gib->bot->vertices[vertex_index * 3];
	points.push_back({v[X], v[Y], v[Z]});
    }
    return _bot_plot_publish_points(gib, "V", "vertex-plot", points);
}

static int
_bot_plot_normal_options(struct _ged_bot_iplot *gib, int argc, const char **argv,
	fastf_t *scale)
{
    struct bu_opt_desc options[2];
    BU_OPT(options[0], "s", "scale", "length", &bu_opt_fastf_t, scale, "Normal vector length");
    BU_OPT_NULL(options[1]);
    return bu_opt_parse(gib->vls, argc, argv, options);
}

extern "C" int
_bot_cmd_face_normal_plot(void *bs, int argc, const char **argv)
{
    const char *usage = "bot [options] plot <objname> FN [--scale length] [[index][index-index]]";
    const char *purpose = "geometric face normals at triangle centroids";
    if (_bot_plot_msgs(bs, argc, argv, usage, purpose))
	return BRLCAD_OK;
    argc--; argv++;
    struct _ged_bot_iplot *gib = (struct _ged_bot_iplot *)bs;
    fastf_t scale = _bot_plot_scale(gib->bot);
    argc = _bot_plot_normal_options(gib, argc, argv, &scale);
    if (argc < 0 || !std::isfinite(scale) || scale <= 0.0) {
	bu_vls_printf(gib->vls, "normal scale must be positive\n");
	return BRLCAD_ERROR;
    }
    std::set<int> faces;
    if (_bot_plot_indices(faces, gib, argc, argv, gib->bot->num_faces, "face") != BRLCAD_OK)
	return BRLCAD_ERROR;

    struct _bot_plot_line_buf buf;
    buf.points.reserve(faces.size() * 2);
    buf.cmds.reserve(faces.size() * 2);
    for (int face_index : faces) {
	point_t vertices[3], centroid, endpoint;
	vect_t normal;
	if (_bot_plot_face_normal(normal, vertices, gib, face_index) != BRLCAD_OK)
	    return BRLCAD_ERROR;
	VADD3(centroid, vertices[0], vertices[1], vertices[2]);
	VSCALE(centroid, centroid, 1.0 / 3.0);
	VJOIN1(endpoint, centroid, scale, normal);
	_bot_plot_line(buf, centroid, endpoint);
    }
    return _bot_plot_publish_lines(gib, "FN", "face-normal-plot", buf);
}

extern "C" int
_bot_cmd_stored_normal_plot(void *bs, int argc, const char **argv)
{
    const char *usage = "bot [options] plot <objname> N [--scale length] [[index][index-index]]";
    const char *purpose = "stored per-corner surface normals";
    if (_bot_plot_msgs(bs, argc, argv, usage, purpose))
	return BRLCAD_OK;
    argc--; argv++;
    struct _ged_bot_iplot *gib = (struct _ged_bot_iplot *)bs;
    if (!(gib->bot->bot_flags & RT_BOT_HAS_SURFACE_NORMALS) ||
	!gib->bot->normals || !gib->bot->face_normals) {
	bu_vls_printf(gib->vls, "BoT has no stored surface normals\n");
	return BRLCAD_ERROR;
    }
    fastf_t scale = _bot_plot_scale(gib->bot);
    argc = _bot_plot_normal_options(gib, argc, argv, &scale);
    if (argc < 0 || !std::isfinite(scale) || scale <= 0.0) {
	bu_vls_printf(gib->vls, "normal scale must be positive\n");
	return BRLCAD_ERROR;
    }
    std::set<int> faces;
    if (_bot_plot_indices(faces, gib, argc, argv, gib->bot->num_faces, "face") != BRLCAD_OK)
	return BRLCAD_ERROR;

    struct _bot_plot_line_buf buf;
    buf.points.reserve(faces.size() * 6);
    buf.cmds.reserve(faces.size() * 6);
    for (int face_index : faces) {
	if ((size_t)face_index >= gib->bot->num_face_normals) {
	    bu_vls_printf(gib->vls, "face %d has no stored normals\n", face_index);
	    return BRLCAD_ERROR;
	}
	for (int corner = 0; corner < 3; corner++) {
	    int vertex_index = gib->bot->faces[face_index * 3 + corner];
	    int normal_index = gib->bot->face_normals[face_index * 3 + corner];
	    if (vertex_index < 0 || (size_t)vertex_index >= gib->bot->num_vertices ||
		normal_index < 0 || (size_t)normal_index >= gib->bot->num_normals) {
		bu_vls_printf(gib->vls, "face %d has invalid normal data\n", face_index);
		return BRLCAD_ERROR;
	    }
	    point_t endpoint;
	    const fastf_t *start = &gib->bot->vertices[vertex_index * 3];
	    VJOIN1(endpoint, start, scale, &gib->bot->normals[normal_index * 3]);
	    _bot_plot_line(buf, start, endpoint);
	}
    }
    return _bot_plot_publish_lines(gib, "N", "stored-normal-plot", buf);
}

static bool
_bot_plot_has_uvs(const struct rt_bot_internal *bot)
{
    if (!bot || !(bot->bot_flags & RT_BOT_HAS_TEXTURE_UVS) || !bot->uvs ||
	!bot->face_uvs || !bot->num_faces || bot->num_face_uvs != bot->num_faces)
	return false;

    for (size_t i = 0; i < bot->num_faces * 3; i++) {
	int uv = bot->face_uvs[i];
	if (uv < 0 || (size_t)uv >= bot->num_uvs)
	    return false;
	const fastf_t *coord = &bot->uvs[(size_t)uv * 3];
	if (!std::isfinite(coord[0]) || !std::isfinite(coord[1]))
	    return false;
    }
    return true;
}

extern "C" int
_bot_cmd_uv_plot(void *bs, int argc, const char **argv)
{
    const char *usage = "bot [options] plot <objname> UV [[index][index-index]]";
    const char *purpose = "face triangles in texture-coordinate space";
    if (_bot_plot_msgs(bs, argc, argv, usage, purpose))
	return BRLCAD_OK;
    argc--; argv++;
    struct _ged_bot_iplot *gib = (struct _ged_bot_iplot *)bs;
    if (!_bot_plot_has_uvs(gib->bot)) {
	bu_vls_printf(gib->vls, "BoT does not have valid texture coordinates\n");
	return BRLCAD_ERROR;
    }
    std::set<int> faces;
    if (_bot_plot_indices(faces, gib, argc, argv, gib->bot->num_faces, "face") != BRLCAD_OK)
	return BRLCAD_ERROR;

    struct _bot_plot_line_buf buf;
    buf.points.reserve(faces.size() * 6);
    buf.cmds.reserve(faces.size() * 6);
    for (int face_index : faces) {
	point_t uv[3];
	for (int corner = 0; corner < 3; corner++) {
	    int uv_index = gib->bot->face_uvs[face_index * 3 + corner];
	    VSET(uv[corner], gib->bot->uvs[uv_index * 3],
		gib->bot->uvs[uv_index * 3 + 1], 0.0);
	}
	_bot_plot_hatched_face(buf, uv, false);
    }
    return _bot_plot_publish_lines(gib, "UV", "uv-plot", buf);
}

extern "C" int
_bot_cmd_plate_plot(void *bs, int argc, const char **argv)
{
    const char *usage = "bot [options] plot <objname> P [[index][index-index]]";
    const char *purpose = "nominal plate thickness along geometric face normals";
    if (_bot_plot_msgs(bs, argc, argv, usage, purpose))
	return BRLCAD_OK;
    argc--; argv++;
    struct _ged_bot_iplot *gib = (struct _ged_bot_iplot *)bs;
    if ((gib->bot->mode != RT_BOT_PLATE && gib->bot->mode != RT_BOT_PLATE_NOCOS) ||
	!gib->bot->thickness) {
	bu_vls_printf(gib->vls, "BoT is not a plate-mode mesh with thickness data\n");
	return BRLCAD_ERROR;
    }
    std::set<int> faces;
    if (_bot_plot_indices(faces, gib, argc, argv, gib->bot->num_faces, "face") != BRLCAD_OK)
	return BRLCAD_ERROR;

    struct _bot_plot_line_buf buf;
    buf.points.reserve(faces.size() * 2);
    buf.cmds.reserve(faces.size() * 2);
    for (int face_index : faces) {
	point_t vertices[3], centroid, start, end;
	vect_t normal;
	if (_bot_plot_face_normal(normal, vertices, gib, face_index) != BRLCAD_OK)
	    return BRLCAD_ERROR;
	VADD3(centroid, vertices[0], vertices[1], vertices[2]);
	VSCALE(centroid, centroid, 1.0 / 3.0);
	fastf_t thickness = gib->bot->thickness[face_index];
	bool appended = gib->bot->face_mode &&
	    (size_t)face_index < bu_bitv_length(gib->bot->face_mode) &&
	    BU_BITTEST(gib->bot->face_mode, face_index);
	if (appended) {
	    VMOVE(start, centroid);
	    VJOIN1(end, centroid, thickness, normal);
	} else {
	    VJOIN1(start, centroid, -0.5 * thickness, normal);
	    VJOIN1(end, centroid, 0.5 * thickness, normal);
	}
	_bot_plot_line(buf, start, end);
    }
    return _bot_plot_publish_lines(gib, "P", "plate-plot", buf);
}

static void
_bot_plot_help(struct _ged_bot_iplot *gib, int argc, const char **argv)
{
    if (!argc || !argv) {
	bu_vls_printf(gib->vls, "bot [options] plot <objname> <subcommand> [args]\n");
	bu_vls_printf(gib->vls, "Available subcommands:\n");
	const char *help[2] = {NULL, PURPOSEFLAG};
	for (const struct bu_cmdtab *command = gib->cmds; command->ct_name; command++) {
	    int ret;
	    bu_vls_printf(gib->vls, "  %-4s  ", command->ct_name);
	    help[0] = command->ct_name;
	    bu_cmd(gib->cmds, 2, help, 0, (void *)gib, &ret);
	}
	return;
    }
    const char *help[2] = {argv[0], HELPFLAG};
    int ret;
    bu_cmd(gib->cmds, 2, help, 0, (void *)gib, &ret);
}

const struct bu_cmdtab _bot_plot_cmds[] = {
    {"E",  _bot_cmd_edge_plot},
    {"F",  _bot_cmd_face_plot},
    {"FN", _bot_cmd_face_normal_plot},
    {"N",  _bot_cmd_stored_normal_plot},
    {"P",  _bot_cmd_plate_plot},
    {"UV", _bot_cmd_uv_plot},
    {"V",  _bot_cmd_vertex_plot},
    {(char *)NULL, NULL}
};

static int
bot_plot(struct _ged_bot_info *gb, int argc, const char **argv)
{
    struct _ged_bot_iplot gib;
    gib.gb = gb;
    gib.vls = gb->gedp->ged_result_str;
    gib.cmds = _bot_plot_cmds;
    gib.bot = (const struct rt_bot_internal *)gb->intern->idb_ptr;
    RT_BOT_CK_MAGIC(gib.bot);

    if (!argc) {
	_bot_plot_help(&gib, 0, NULL);
	return BRLCAD_OK;
    }
    if (argc > 1 && BU_STR_EQUAL(argv[1], HELPFLAG)) {
	_bot_plot_help(&gib, argc - 2, argv + 2);
	return BRLCAD_OK;
    }
    if (bu_cmd_valid(_bot_plot_cmds, argv[0]) != BRLCAD_OK) {
	std::vector<const char *> face_args;
	face_args.reserve((size_t)argc + 1);
	face_args.push_back("F");
	face_args.insert(face_args.end(), argv, argv + argc);
	int ret;
	if (bu_cmd(_bot_plot_cmds, (int)face_args.size(), face_args.data(), 0,
		(void *)&gib, &ret) == BRLCAD_OK)
	    return ret;
	return BRLCAD_ERROR;
    }
    int ret;
    if (bu_cmd(_bot_plot_cmds, argc, argv, 0, (void *)&gib, &ret) == BRLCAD_OK)
	return ret;
    return BRLCAD_ERROR;
}

extern "C" int
_bot_cmd_plot(void *bs, int argc, const char **argv)
{
    const char *usage = "bot [options] plot <objname> <subcommand> [args]";
    const char *purpose = "visualize BoT mesh components and per-face data";
    if (_bot_cmd_msgs(bs, argc, argv, usage, purpose))
	return BRLCAD_OK;

    argc--; argv++;
    struct _ged_bot_info *gb = (struct _ged_bot_info *)bs;
    if (!argc) {
	bu_vls_printf(gb->gedp->ged_result_str, "%s\n", usage);
	return BRLCAD_ERROR;
    }
    if (_bot_obj_setup(gb, argv[0]) != BRLCAD_OK)
	return BRLCAD_ERROR;
    argc--; argv++;
    return bot_plot(gb, argc, argv);
}

// Local Variables:
// tab-width: 8
// mode: C++
// c-basic-offset: 4
// indent-tabs-mode: t
// c-file-style: "stroustrup"
// End:
// ex: shiftwidth=4 tabstop=8
