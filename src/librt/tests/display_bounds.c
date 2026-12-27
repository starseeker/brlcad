/*                D I S P L A Y _ B O U N D S . C
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 */

#include "common.h"

#include "bu/app.h"
#include "bu/log.h"
#include "raytrace.h"
#include "rt/display_bounds.h"
#include "wdb.h"


static int
make_pair(struct rt_wdb *writer, const char *name, const char *left,
	  int op, const char *right, fastf_t offset)
{
    struct wmember members;
    mat_t translation = MAT_INIT_IDN;
    MAT_DELTAS(translation, offset, 0, 0);
    BU_LIST_INIT(&members.l);
    if (!mk_addmember(left, &members.l, NULL, WMOP_UNION) ||
	!mk_addmember(right, &members.l, translation, op)) {
	mk_freemembers(&members.l);
	return BRLCAD_ERROR;
    }
    return mk_lcomb(writer, name, &members, 0, NULL, NULL, NULL, 0);
}


static int
cancel_walk(void *data)
{
    int *remaining = (int *)data;
    return --(*remaining) <= 0;
}


static int
check_bounds(struct db_i *dbip)
{
    const point_t origin = VINIT_ZERO;
    const point_t corner = {2, 2, 2};
    const vect_t normal = {0, 0, 1};
    struct rt_wdb *writer = wdb_dbopen(dbip, RT_WDB_TYPE_DB_INMEM);
    if (!writer || mk_rpp(writer, "box.s", origin, corner) ||
	mk_half(writer, "half.s", normal, 1) ||
	make_pair(writer, "clip.c", "box.s", WMOP_INTERSECT, "box.s", 1) ||
	make_pair(writer, "empty.c", "box.s", WMOP_INTERSECT, "box.s", 4) ||
	make_pair(writer, "cut.c", "box.s", WMOP_SUBTRACT, "box.s", 1) ||
	make_pair(writer, "pair.c", "cut.c", WMOP_UNION, "clip.c", 4) ||
	make_pair(writer, "half.c", "half.s", WMOP_INTERSECT, "box.s", 0) ||
	make_pair(writer, "cycle.c", "box.s", WMOP_UNION, "cycle.c", 0))
	return BRLCAD_ERROR;

    struct {
	const char *paths[2];
	fastf_t xmin, xmax;
    } cases[] = {
	{{"clip.c", NULL}, 1, 2},
	{{"cut.c", NULL}, 0, 2},
	{{"pair.c", NULL}, 0, 6},
	{{"/pair.c/clip.c", NULL}, 5, 6},
	{{"empty.c", "clip.c"}, 1, 2},
	{{"clip.c", "/pair.c/clip.c"}, 1, 6},
	{{"half.c", NULL}, 0, 2}
    };
    point_t minimum, maximum;
    for (size_t i = 0; i < sizeof(cases)/sizeof(cases[0]); ++i) {
	const char **paths = cases[i].paths;
	point_t lo = {cases[i].xmin, 0, 0};
	point_t hi = {cases[i].xmax, 2, 2};
	if (rt_display_bounds(NULL, dbip, paths[1] ? 2 : 1, paths, minimum, maximum) ||
	    !VNEAR_EQUAL(minimum, lo, BN_TOL_DIST) || !VNEAR_EQUAL(maximum, hi, BN_TOL_DIST)) {
	    bu_log("Incorrect display bounds for %s\n", paths[0]);
	    return BRLCAD_ERROR;
	}
    }

    /* Preserve the previous frame even when the second path fails. */
    const char *failures[][2] = {
	{"empty.c", NULL}, {"pair.c", "half.s"},
	{"pair.c", "cycle.c"}, {"pair.c", "missing.s"}
    };
    VMOVE(minimum, corner);
    VMOVE(maximum, origin);
    for (size_t i = 0; i < sizeof(failures)/sizeof(failures[0]); ++i) {
	const char **paths = failures[i];
	struct bu_vls messages = BU_VLS_INIT_ZERO;
	int count = paths[1] ? 2 : 1;
	int ret = rt_display_bounds(&messages, dbip, count, paths, minimum, maximum);
	bu_vls_free(&messages);
	if (ret != BRLCAD_ERROR || !VNEAR_EQUAL(minimum, corner, BN_TOL_DIST) ||
	    !VNEAR_EQUAL(maximum, origin, BN_TOL_DIST)) {
	    bu_log("Display bounds failure mishandled for %s\n", paths[count - 1]);
	    return BRLCAD_ERROR;
	}
    }
    const char *path = "pair.c";
    int remaining = 3;
    if (rt_display_bounds_cancellable(NULL, dbip, 1, &path, minimum, maximum,
		cancel_walk, &remaining) != BRLCAD_ERROR || remaining ||
	!VNEAR_EQUAL(minimum, corner, BN_TOL_DIST) ||
	!VNEAR_EQUAL(maximum, origin, BN_TOL_DIST) || !BU_LIST_IS_EMPTY(&rt_vlfree))
	return BRLCAD_ERROR;
    return BRLCAD_OK;
}


int
main(int UNUSED(argc), const char **argv)
{
    bu_setprogname(argv[0]);
    struct db_i *dbip = db_create_inmem();
    if (!dbip)
	return BRLCAD_ERROR;
    int ret = check_bounds(dbip);
    db_close(dbip);
    return ret;
}
