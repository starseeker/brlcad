/*                              V L I S T . C
 * BRL-CAD
 *
 * Copyright (c) 2019-2026 United States Government as represented by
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

 /* the program will test if the function bv_vlist_cmd_cnt() in vlist.c works fine
  * the function bv_vlist_cmd_cnt() calculates the number of commands in a vlist so
  * we will try all possible cases like empty list and list with different lengths and
  * list which needs more than one chunk of memory so here we will send the lengthe of the
  * the list and construct it inside bv_vlist.c and compare
  * the results with expected result from bv_vlist_cmd_cnt(), the <args> format is as follows : expected_result
  */

#include "common.h"

#include <string.h>
#include "bu.h"
#include "bv.h"

static int
vlist_dispmode_test(void)
{
    int ret = 1;
    point_t pt = VINIT_ZERO;
    struct bview view;
    bv_init(&view, NULL);

    struct bv_scene_obj *sp = bv_obj_get(&view, BV_LOCAL_OBJS);
    if (!sp || sp->s_displayobj != BV_DISP_NONE)
	goto done;

    /* DISPLAY_MAT alone must not set BV_DISP_POINT on fallthrough */
    BV_VLIST_SET_DISP_MAT(sp->vlfree, &sp->s_vlist, pt);
    BV_VLIST_SET_MODEL_MAT(sp->vlfree, &sp->s_vlist);
    if (bv_scene_obj_bound(sp, &view) != 1 ||
	sp->s_displayobj != BV_DISP_MAT)
	goto done;

    BV_ADD_VLIST(sp->vlfree, &sp->s_vlist, pt, BV_VLIST_POINT_DRAW);
    if (bv_scene_obj_bound(sp, &view) != 1 ||
	sp->s_displayobj != (BV_DISP_MAT | BV_DISP_POINT))
	goto done;

    BV_FREE_VLIST(sp->vlfree, &sp->s_vlist);
    if (bv_scene_obj_bound(sp, &view) != 0 ||
	sp->s_displayobj != BV_DISP_NONE)
	goto done;

    BV_ADD_VLIST(sp->vlfree, &sp->s_vlist, pt, BV_VLIST_POINT_DRAW);
    if (bv_scene_obj_bound(sp, &view) != 1 ||
	sp->s_displayobj != BV_DISP_POINT)
	goto done;

    bv_obj_put(sp);
    sp = bv_obj_get(&view, BV_LOCAL_OBJS);
    if (!sp || sp->s_displayobj != BV_DISP_NONE)
	goto done;

    ret = 0;

done:
    if (sp)
	bv_obj_put(sp);
    bv_vlist_cleanup(&view.gv_objs.gv_vlfree);
    bv_free(&view);
    return ret;
}

static int
vlist_ownership_test(void)
{
    struct bu_list classic_pool;
    struct bu_list local_pool;
    struct bu_list classic;
    struct bu_list local;
    point_t uv = {0.25, 0.75, 0.0};
    int result = 1;

    BU_LIST_INIT(&classic_pool);
    BU_LIST_INIT(&local_pool);
    BU_LIST_INIT(&classic);
    BU_LIST_INIT(&local);

    BV_ADD_VLIST(&classic_pool, &classic, uv, BV_VLIST_TRI_UV);
    struct bv_vlist *original = BU_LIST_FIRST(bv_vlist, &classic);
    BV_FREE_VLIST(&classic_pool, &classic);

    /* A different owner must allocate its own chunk even when there is
     * reusable storage in the classic pool. */
    BG_ADD_VLIST(&local_pool, &local, uv, BG_VLIST_TRI_UV);
    struct bg_vlist *copy = BU_LIST_FIRST(bg_vlist, &local);
    if (copy == original || BU_LIST_FIRST(bv_vlist, &classic_pool) != original)
	goto done;

    bv_vlist_copy(&classic_pool, &classic, &local);
    if (BU_LIST_FIRST(bv_vlist, &classic) != original ||
	    original->nused != 1 || original->cmd[0] != BV_VLIST_TRI_UV ||
	    !VEQUAL(original->pt[0], uv))
	goto done;

    BG_FREE_VLIST(&local_pool, &local);
    /* A black entry is valid even though its packed color is zero.
     * Force growth beyond the two default colors and check recycling. */
    struct bg_vlblock *block = bg_vlblock_init(&local_pool, 1);
    if (!block)
	goto done;
    struct bu_list *black = bg_vlblock_find(block, 0, 0, 0);
    BG_ADD_VLIST(&local_pool, black, uv, BG_VLIST_LINE_MOVE);
    bg_vlblock_free(block);
    if (BU_LIST_FIRST(bg_vlist, &local_pool) != copy)
	goto done;

    bg_vlist_cleanup(&local_pool);
    if (bv_ck_vlist(&classic) != 1 || !BU_LIST_IS_EMPTY(&local_pool))
	goto done;
    result = 0;

done:
    bv_vlist_cleanup(&classic);
    bv_vlist_cleanup(&classic_pool);
    bg_vlist_cleanup(&local);
    bg_vlist_cleanup(&local_pool);
    return result;
}


int
vlist_main(int argc, char* argv[])
{
    point_t ptzero = VINIT_ZERO;
    struct bu_list head;
    struct bu_list vlfree;
    size_t cmd_cnt_length = 0;
    int expected_length = 0;

    if (argc < 2) {
	bu_exit(1, "ERROR: input format is test_args [%s]\n", argv[0]);
    }
    if (BU_STR_EQUAL(argv[1], "ownership"))
	return vlist_ownership_test();
    if (BU_STR_EQUAL(argv[1], "dispmode")) {
	return vlist_dispmode_test();
    }

    sscanf(argv[1], "%d", &expected_length);

    BU_LIST_INIT(&head);
    BU_LIST_INIT(&vlfree);
    if (expected_length < 0 || expected_length > INT_MAX - 1) {
	return (int)bv_vlist_cmd_cnt(NULL);
    }

    for (int i = 0; i < expected_length; i++) {
	BV_ADD_VLIST(&vlfree, &head, ptzero, BV_VLIST_LINE_DRAW);
    }

    cmd_cnt_length = bv_vlist_cmd_cnt((struct bv_vlist*) & head);

    bv_vlist_cleanup(&head);
    return !((size_t)expected_length == cmd_cnt_length);
}


/*
 * Local Variables:
 * mode: C
 * tab-width: 8
 * indent-tabs-mode: t
 * c-file-style: "stroustrup"
 * End:
 * ex: shiftwidth=4 tabstop=8
 */
