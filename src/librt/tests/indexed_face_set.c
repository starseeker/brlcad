/*              I N D E X E D _ F A C E _ S E T . C
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 */
/* Validate direct primitive indexed-face providers. */

#include "common.h"

#include "bu/app.h"

#include <math.h>
#include <string.h>

#include "bu/malloc.h"
#include "raytrace.h"
#include "rt/draw.h"
#include "rt/geom.h"

static int
face_set_closed_volume(const struct rt_primitive_indexed_face_set *set,
	double *volume)
{
    size_t *edges;
    enum { max_test_points = 1024 };
    int face[max_test_points];
    int face_count = 0;
    double signed_volume = 0.0;

    if (!set || !set->points || !set->indices || !set->point_count ||
	set->point_count > max_test_points || !volume)
	return 0;
    if (set->point_count > SIZE_MAX / set->point_count)
	return 0;
    edges = (size_t *)bu_calloc(set->point_count * set->point_count,
	sizeof(size_t), "indexed-face test edges");

    for (size_t i = 0; i <= set->index_count; i++) {
	const int index = i < set->index_count ? set->indices[i] : -1;
	if (index >= 0) {
	    if ((size_t)index >= set->point_count || face_count >= max_test_points) {
		bu_free(edges, "indexed-face test edges");
		return 0;
	    }
	    face[face_count++] = index;
	    continue;
	}
	if (!face_count)
	    continue;
	if (face_count < 3) {
	    bu_free(edges, "indexed-face test edges");
	    return 0;
	}
	for (int j = 0; j < face_count; j++) {
	    size_t a = (size_t)face[j];
	    size_t b = (size_t)face[(j + 1) % face_count];
	    if (a > b) {
		const size_t tmp = a;
		a = b;
		b = tmp;
	    }
	    edges[a * set->point_count + b]++;
	}
	for (int j = 1; j + 1 < face_count; j++) {
	    vect_t cross;
	    VCROSS(cross, set->points[face[j]], set->points[face[j + 1]]);
	    signed_volume += VDOT(set->points[face[0]], cross) / 6.0;
	}
	face_count = 0;
    }

    for (size_t a = 0; a < set->point_count; a++) {
	for (size_t b = a + 1; b < set->point_count; b++) {
	    const size_t count = edges[a * set->point_count + b];
	    if (count && count != 2) {
		bu_free(edges, "indexed-face test edges");
		return 0;
	    }
	}
    }
    bu_free(edges, "indexed-face test edges");
    *volume = signed_volume;
    return signed_volume > 0.0;
}

static int
cancel_after_first_poll(void *data)
{
    int *polled = (int *)data;
    return (*polled)++ != 0;
}

static int
check_arb(void)
{
    struct rt_arb_internal arb;
    struct rt_db_internal intern;
    struct rt_primitive_indexed_face_set set = {0};
    struct bg_tess_tol ttol = BG_TESS_TOL_INIT_ZERO;
    struct bn_tol tol = BN_TOL_INIT_TOL;
    double volume = 0.0;

    memset(&arb, 0, sizeof(arb));
    arb.magic = RT_ARB_INTERNAL_MAGIC;
    VSET(arb.pt[0], 0.0, 0.0, 0.0);
    VSET(arb.pt[1], 1.0, 0.0, 0.0);
    VSET(arb.pt[2], 1.0, 1.0, 0.0);
    VSET(arb.pt[3], 0.0, 1.0, 0.0);
    VSET(arb.pt[4], 0.0, 0.0, 1.0);
    VSET(arb.pt[5], 1.0, 0.0, 1.0);
    VSET(arb.pt[6], 1.0, 1.0, 1.0);
    VSET(arb.pt[7], 0.0, 1.0, 1.0);
    RT_DB_INTERNAL_INIT(&intern);
    intern.idb_major_type = DB5_MAJORTYPE_BRLCAD;
    intern.idb_type = ID_ARB8;
    intern.idb_meth = &OBJ[ID_ARB8];
    intern.idb_ptr = &arb;
    if (!rt_obj_has_indexed_face_set(&intern) ||
	rt_obj_indexed_face_set(&set, &intern, &ttol, &tol) != BRLCAD_OK ||
	!face_set_closed_volume(&set, &volume) || fabs(volume - 1.0) > 1.0e-9) {
	rt_primitive_indexed_face_set_free(&set);
	return 0;
    }
    intern.idb_meth = &OBJ[ID_ELL];
    if (rt_obj_has_indexed_face_set(&intern) ||
	rt_obj_indexed_face_set(&set, &intern, &ttol, &tol) != -4 ||
	set.geometry_revision != 1 || !set.points) {
	rt_primitive_indexed_face_set_free(&set);
	return 0;
    }
    intern.idb_meth = &OBJ[ID_ARB8];

    for (int i = 4; i < 8; i++)
	VSET(arb.pt[i], 0.5, 0.5, 1.0);
    volume = 0.0;
    if (rt_obj_indexed_face_set(&set, &intern, &ttol, &tol) != BRLCAD_OK ||
	set.geometry_revision != 2 || !face_set_closed_volume(&set, &volume) ||
	fabs(volume - 1.0 / 3.0) > 1.0e-9) {
	rt_primitive_indexed_face_set_free(&set);
	return 0;
    }
    rt_primitive_indexed_face_set_free(&set);
    return 1;
}

static int
check_tgc(int id, int apex)
{
    struct rt_tgc_internal tgc;
    struct rt_db_internal intern;
    struct rt_primitive_indexed_face_set set = {0};
    struct bg_tess_tol ttol = BG_TESS_TOL_INIT_ZERO;
    struct bn_tol tol = BN_TOL_INIT_TOL;
    double volume = 0.0;
    const double expected = apex ? 8.0 * M_PI / 3.0 : 8.0 * M_PI;

    memset(&tgc, 0, sizeof(tgc));
    tgc.magic = RT_TGC_INTERNAL_MAGIC;
    VSET(tgc.v, 0.0, 0.0, 0.0);
    VSET(tgc.h, 0.0, 0.0, 4.0);
    VSET(tgc.a, 2.0, 0.0, 0.0);
    VSET(tgc.b, 0.0, 1.0, 0.0);
    if (!apex) {
	VMOVE(tgc.c, tgc.a);
	VMOVE(tgc.d, tgc.b);
    }
    ttol.rel = 0.01;
    RT_DB_INTERNAL_INIT(&intern);
    intern.idb_major_type = DB5_MAJORTYPE_BRLCAD;
    intern.idb_type = id;
    intern.idb_meth = &OBJ[id];
    intern.idb_ptr = &tgc;
    if (rt_obj_indexed_face_set(&set, &intern, &ttol, &tol) != BRLCAD_OK ||
	!face_set_closed_volume(&set, &volume) ||
	fabs(volume - expected) / expected > 0.02) {
	rt_primitive_indexed_face_set_free(&set);
	return 0;
    }
    rt_primitive_indexed_face_set_free(&set);
    return 1;
}

static int
check_general_tgc(void)
{
    struct rt_tgc_internal tgc;
    struct rt_db_internal intern;
    struct rt_primitive_indexed_face_set set = {0};
    struct bg_tess_tol ttol = BG_TESS_TOL_INIT_ZERO;
    struct bn_tol tol = BN_TOL_INIT_TOL;
    double volume = 0.0;
    const double expected = 16.0 * M_PI / 3.0;

    memset(&tgc, 0, sizeof(tgc));
    tgc.magic = RT_TGC_INTERNAL_MAGIC;
    VSET(tgc.h, 0.0, 0.0, 4.0);
    VSET(tgc.a, 2.0, 0.0, 0.0);
    VSET(tgc.b, 0.0, 1.0, 0.0);
    VSET(tgc.c, 1.0, 0.0, 0.0);
    VSET(tgc.d, 0.0, 0.75, 0.0);
    ttol.rel = 0.01;
    RT_DB_INTERNAL_INIT(&intern);
    intern.idb_major_type = DB5_MAJORTYPE_BRLCAD;
    intern.idb_type = ID_TGC;
    intern.idb_meth = &OBJ[ID_TGC];
    intern.idb_ptr = &tgc;
    const int provider_status = rt_obj_indexed_face_set(&set, &intern, &ttol, &tol);
    const int closed = provider_status == BRLCAD_OK ?
	face_set_closed_volume(&set, &volume) : 0;
    if (provider_status != BRLCAD_OK || !closed ||
	fabs(volume - expected) / expected > 0.02) {
	bu_log("general TGC provider status=%d closed=%d volume=%.17g expected=%.17g points=%zu indices=%zu\n",
	    provider_status, closed, volume, expected, set.point_count,
	    set.index_count);
	rt_primitive_indexed_face_set_free(&set);
	return 0;
    }
    point_t *saved = set.points;
    int polled = 0;
    if (!rt_obj_indexed_face_set_cancellable(&set, &intern, &ttol, &tol,
	    cancel_after_first_poll, &polled) || polled < 2 ||
	set.points != saved || set.geometry_revision != 1) {
	rt_primitive_indexed_face_set_free(&set);
	return 0;
    }

    VSET(tgc.c, 1.0, 0.25, 0.0);
    if (rt_obj_indexed_face_set(&set, &intern, &ttol, &tol) == BRLCAD_OK ||
	set.points != saved || set.geometry_revision != 1) {
	rt_primitive_indexed_face_set_free(&set);
	return 0;
    }
    rt_primitive_indexed_face_set_free(&set);
    VSET(tgc.c, 1.0, 0.0, 0.0);
    VSETALL(tgc.d, 0.0);
    if (rt_obj_indexed_face_set(&set, &intern, &ttol, &tol) == BRLCAD_OK || set.points || set.indices) {
	rt_primitive_indexed_face_set_free(&set);
	return 0;
    }
    return 1;
}

static int
check_ell(int id)
{
    struct rt_ell_internal ell;
    struct rt_db_internal intern;
    struct rt_primitive_indexed_face_set set = {0};
    struct bg_tess_tol ttol = BG_TESS_TOL_INIT_ZERO;
    struct bn_tol tol = BN_TOL_INIT_TOL;
    double volume = 0.0;
    const double expected = id == ID_SPH ? 4.0 * M_PI / 3.0 : 8.0 * M_PI;

    memset(&ell, 0, sizeof(ell));
    ell.magic = RT_ELL_INTERNAL_MAGIC;
    VSET(ell.v, 1.0, -2.0, 3.0);
    VSET(ell.a, id == ID_SPH ? 1.0 : 2.0, 0.0, 0.0);
    VSET(ell.b, 0.0, 1.0, 0.0);
    VSET(ell.c, 0.0, 0.0, id == ID_SPH ? 1.0 : 3.0);
    ttol.rel = 0.01;
    RT_DB_INTERNAL_INIT(&intern);
    intern.idb_major_type = DB5_MAJORTYPE_BRLCAD;
    intern.idb_type = id;
    intern.idb_meth = &OBJ[id];
    intern.idb_ptr = &ell;
    const int provider_status = rt_obj_indexed_face_set(&set, &intern, &ttol, &tol);
    const int closed = provider_status == BRLCAD_OK ?
	face_set_closed_volume(&set, &volume) : 0;
    if (provider_status != BRLCAD_OK || !closed ||
	fabs(volume - expected) / expected > 0.03) {
	bu_log("ELL provider status=%d closed=%d volume=%.17g expected=%.17g points=%zu indices=%zu\n",
	    provider_status, closed, volume, expected, set.point_count,
	    set.index_count);
	rt_primitive_indexed_face_set_free(&set);
	return 0;
    }
    rt_primitive_indexed_face_set_free(&set);
    return 1;
}

static int
check_tor(void)
{
    struct rt_tor_internal tor;
    struct rt_db_internal intern;
    struct rt_primitive_indexed_face_set set = {0};
    struct bg_tess_tol ttol = BG_TESS_TOL_INIT_ZERO;
    struct bn_tol tol = BN_TOL_INIT_TOL;
    double volume = 0.0;
    double expected;

    memset(&tor, 0, sizeof(tor));
    tor.magic = RT_TOR_INTERNAL_MAGIC;
    VSET(tor.v, -1.0, 2.0, 3.0);
    VSET(tor.h, 0.0, 0.0, 1.0);
    VSET(tor.a, 3.0, 0.0, 0.0);
    VSET(tor.b, 0.0, 3.0, 0.0);
    tor.r_a = 3.0;
    tor.r_b = 3.0;
    tor.r_h = 0.75;
    expected = 2.0 * M_PI * M_PI * tor.r_a * tor.r_h * tor.r_h;
    ttol.rel = 0.01;
    RT_DB_INTERNAL_INIT(&intern);
    intern.idb_major_type = DB5_MAJORTYPE_BRLCAD;
    intern.idb_type = ID_TOR;
    intern.idb_meth = &OBJ[ID_TOR];
    intern.idb_ptr = &tor;
    const int provider_status = rt_obj_indexed_face_set(&set, &intern, &ttol, &tol);
    const int closed = provider_status == BRLCAD_OK ?
	face_set_closed_volume(&set, &volume) : 0;
    if (provider_status != BRLCAD_OK || !closed ||
	fabs(volume - expected) / expected > 0.03) {
	bu_log("TOR provider status=%d closed=%d volume=%.17g expected=%.17g points=%zu indices=%zu\n",
	    provider_status, closed, volume, expected, set.point_count,
	    set.index_count);
	rt_primitive_indexed_face_set_free(&set);
	return 0;
    }
    rt_primitive_indexed_face_set_free(&set);

    tor.r_h = tor.r_a * 1.25;
    if (rt_obj_indexed_face_set(&set, &intern, &ttol, &tol) == BRLCAD_OK || set.points || set.indices) {
	rt_primitive_indexed_face_set_free(&set);
	return 0;
    }
    return 1;
}

static int
check_stored(void)
{
    struct rt_db_internal ip;
    struct bg_tess_tol ttol = BG_TESS_TOL_INIT_ZERO;
    struct bn_tol tol = BN_TOL_INIT_TOL;
    struct rt_primitive_indexed_face_set mesh = {0};
    fastf_t points[] = {0,0,0, 1,0,0, 1,1,0, 0,1,0};
    fastf_t normals[] = {1,0,0, 0,1,0};
    int triangles[] = {0,2,1, 0,4,2};
    int slots[] = {0,1,-1};
    struct rt_bot_internal bot = {0};
    bot.magic = RT_BOT_INTERNAL_MAGIC;
    bot.num_vertices = 4;
    bot.vertices = points;
    bot.num_faces = 2;
    bot.faces = triangles;
    bot.orientation = RT_BOT_CW;
    bot.bot_flags = RT_BOT_HAS_SURFACE_NORMALS | RT_BOT_USE_NORMALS;
    bot.num_normals = 2;
    bot.normals = normals;
    bot.num_face_normals = 1;
    bot.face_normals = slots;

    RT_DB_INTERNAL_INIT(&ip);
    ip.idb_major_type = DB5_MAJORTYPE_BRLCAD;
    ip.idb_type = ID_BOT;
    ip.idb_meth = &OBJ[ID_BOT];
    ip.idb_ptr = &bot;
    /* Ignore the invalid second triangle. Reverse the normal slots with
     * the vertices and use the face normal for the missing slot. */
    int ok = !rt_obj_indexed_face_set(&mesh, &ip, &ttol, &tol) &&
	mesh.point_count == 4 && mesh.index_count == 4 &&
	mesh.indices[0] == 0 && mesh.indices[1] == 1 &&
	mesh.indices[2] == 2 && mesh.indices[3] == -1 &&
	mesh.normal_count == 3 && EQUAL(mesh.normals[0][X], 1.0) &&
	EQUAL(mesh.normals[1][Z], 1.0) && EQUAL(mesh.normals[2][Y], 1.0);

    struct rt_pg_face_internal faces[] = {{2, points, NULL}, {4, points, NULL}};
    struct rt_pg_internal pg = {0};
    pg.magic = RT_PG_INTERNAL_MAGIC;
    pg.npoly = 2;
    pg.poly = faces;
    ip.idb_type = ID_POLY;
    ip.idb_meth = &OBJ[ID_POLY];
    ip.idb_ptr = &pg;
    ok = ok && !rt_obj_indexed_face_set(&mesh, &ip, &ttol, &tol) &&
	mesh.point_count == 4 && mesh.index_count == 5 && mesh.indices[4] == -1 &&
	mesh.normal_count == 4 && EQUAL(mesh.normals[3][Z], 1.0) &&
	VEQUAL(mesh.points[0], &points[9]) && VEQUAL(mesh.points[1], points);
    rt_primitive_indexed_face_set_free(&mesh);
    return ok;
}


static int
check_vol(void)
{
    struct rt_vol_internal vol = {0};
    struct rt_db_internal ip;
    struct bg_tess_tol ttol = BG_TESS_TOL_INIT_ZERO;
    struct bn_tol tol = BN_TOL_INIT_TOL;
    struct rt_primitive_indexed_face_set mesh = {0};
    struct rt_primitive_lod_realization lines = {0};
    /* VOL maps have two guard cells on each side of each axis. */
    enum { dim = 2, guard = 2, stride = dim + 2 * guard };
    unsigned char map[stride * stride * stride] = {0};
    map[(stride * stride + stride + 1) * guard] = 1;
    map[(stride * stride + stride + 1) * (guard + 1)] = 1;
    vol.magic = RT_VOL_INTERNAL_MAGIC;
    vol.xdim = vol.ydim = vol.zdim = dim;
    vol.lo = vol.hi = 1;
    vol.map = map;
    VSETALL(vol.cellsize, 1.0);
    MAT_IDN(vol.mat);
    RT_DB_INTERNAL_INIT(&ip);
    ip.idb_major_type = DB5_MAJORTYPE_BRLCAD;
    ip.idb_type = ID_VOL;
    ip.idb_meth = &OBJ[ID_VOL];
    ip.idb_ptr = &vol;

    const size_t cube_faces = 6;
    const size_t face_entries = 5; /* four corners plus delimiter or closing point */
    ttol.abs = 0.5;
    int ok = !rt_obj_indexed_face_set(&mesh, &ip, &ttol, &tol) &&
	mesh.index_count == 2 * cube_faces * face_entries &&
	mesh.source_bounds_valid && EQUAL(mesh.source_bounds_max[X], (fastf_t)dim);
    ttol.abs = dim;
    ok = ok && !rt_obj_indexed_face_set(&mesh, &ip, &ttol, &tol) &&
	mesh.index_count == cube_faces * face_entries && mesh.source_bounds_valid &&
	!rt_obj_wireframe_line_set(&lines, &ip, &ttol, &tol) &&
	lines.line_count == mesh.index_count;
    for (size_t i = 0; ok && i < lines.line_count; i += face_entries)
	ok = lines.line_commands[i] == RT_PRIMITIVE_LINE_MOVE &&
	    VEQUAL(lines.line_points[i], lines.line_points[i + face_entries - 1]);
    rt_primitive_indexed_face_set_free(&mesh);
    rt_primitive_lod_realization_free(&lines);
    return ok;
}


int
main(int UNUSED(argc), char **argv)
{
    bu_setprogname(argv[0]);
    if (!check_stored()) {
	bu_log("stored indexed-face validation failed\n");
	return 1;
    }
    if (!check_vol()) {
	bu_log("vol indexed-face validation failed\n");
	return 1;
    }
    if (!check_arb()) {
	bu_log("ARB indexed-face validation failed\n");
	return 1;
    }
    if (!check_tgc(ID_TGC, 0) || !check_tgc(ID_TGC, 1) || !check_tgc(ID_REC, 0)) {
	bu_log("TGC indexed-face validation failed\n");
	return 1;
    }
    if (!check_general_tgc()) {
	bu_log("general TGC indexed-face validation failed\n");
	return 1;
    }
    if (!check_ell(ID_ELL) || !check_ell(ID_SPH)) {
	bu_log("ELL indexed-face validation failed\n");
	return 1;
    }
    if (!check_tor()) {
	bu_log("TOR indexed-face validation failed\n");
	return 1;
    }
    return 0;
}
