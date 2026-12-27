/*                       D B _ P A T H S . C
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

#include "common.h"

#include "bu/app.h"
#include "raytrace.h"
#include "wdb.h"


struct instance_check {
    struct directory *child;
    fastf_t offset;
    int original;
    int translated;
};


static union tree *
check_instance(struct db_tree_state *state, const struct db_full_path *path,
	struct directory *dp, void *data)
{
    struct instance_check *check = (struct instance_check *)data;
    if (path->fp_len != 2 || dp != check->child || DB_FULL_PATH_CUR_DIR(path) != dp)
	bu_exit(1, "unexpected leaf instance path\n");
    if (ZERO(state->ts_mat[MDX]))
	check->original++;
    else if (EQUAL(state->ts_mat[MDX], check->offset))
	check->translated++;
    else
	bu_exit(1, "unexpected leaf instance transform\n");

    union tree *leaf;
    BU_GET(leaf, union tree);
    RT_TREE_INIT(leaf);
    leaf->tr_op = OP_NOP;
    return leaf;
}


int
main(int UNUSED(argc), const char **argv)
{
    const char literal_name[] = "parent/child.s";
    struct db_full_path path;
    struct db_i *dbip;
    struct rt_wdb *wdbp;
    struct wmember members;
    point_t center = VINIT_ZERO;
    int ret = 1;

    bu_setprogname(argv[0]);
    dbip = db_create_inmem();
    if (dbip == DBI_NULL)
	return 1;
    wdbp = wdb_dbopen(dbip, RT_WDB_TYPE_DB_INMEM);
    if (wdbp == RT_WDB_NULL)
	goto done;

    if (mk_sph(wdbp, literal_name, center, 1.0))
	goto done;
    if (mk_sph(wdbp, "child.s", center, 1.0))
	goto done;

    BU_LIST_INIT(&members.l);
    if (!mk_addmember("child.s", &members.l, NULL, WMOP_UNION))
	goto done;
    if (mk_lcomb(wdbp, "parent", &members, 0, NULL, NULL, NULL, 0))
	goto done;

    db_full_path_init(&path);

    if (db_string_to_path(&path, dbip, literal_name) ||
	path.fp_len != 1 ||
	DB_FULL_PATH_CUR_DIR(&path) == RT_DIR_NULL ||
	!BU_STR_EQUAL(DB_FULL_PATH_CUR_DIR(&path)->d_namep, literal_name)) {
	db_free_full_path(&path);
	goto done;
    }
    db_free_full_path(&path);

    db_full_path_init(&path);

    if (db_string_to_path(&path, dbip, "/parent/child.s") ||
	path.fp_len != 2 ||
	DB_FULL_PATH_CUR_DIR(&path) == RT_DIR_NULL ||
	!BU_STR_EQUAL(DB_FULL_PATH_CUR_DIR(&path)->d_namep, "child.s")) {
	db_free_full_path(&path);
	goto done;
    }
    db_free_full_path(&path);

    /* Two references share the same directory entry but have distinct
     * accumulated transforms before the primitive is imported. */
    struct instance_check check = {db_lookup(dbip, "child.s", LOOKUP_QUIET), 5.0, 0, 0};
    mat_t translation;
    MAT_IDN(translation);
    translation[MDX] = check.offset;
    BU_LIST_INIT(&members.l);
    if (!mk_addmember("child.s", &members.l, NULL, WMOP_UNION) ||
	!mk_addmember("child.s", &members.l, translation, WMOP_UNION) ||
	mk_lcomb(wdbp, "instances", &members, 1, NULL, NULL, NULL, 0))
	goto done;

    struct db_tree_state state;
    RT_DBTS_INIT(&state);
    state.ts_dbip = dbip;
    const char *roots[] = {"instances"};
    if (db_walk_tree_leaf_instances(dbip, 1, roots, 1, &state, NULL, NULL,
		check_instance, &check) || check.original != 1 || check.translated != 1)
	goto done;
    ret = 0;

done:
    db_close(dbip);
    return ret;
}

/*
 * Local Variables:
 * mode: C
 * tab-width: 8
 * indent-tabs-mode: t
 * c-file-style: "stroustrup"
 * End:
 * ex: shiftwidth=4 tabstop=8 cino=N-s
 */
