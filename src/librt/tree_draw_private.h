/*              T R E E _ D R A W _ P R I V A T E . H
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 *
 * This library is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public License
 * version 2.1 as published by the Free Software Foundation.
 */
/** @file tree_draw_private.h
 * Drawing-edge labels from an unchanged librt Boolean tree.
 */
#ifndef LIBRT_TREE_DRAW_PRIVATE_H
#define LIBRT_TREE_DRAW_PRIVATE_H
#include "common.h"
#include "bu/log.h"
#include "rt/op.h"
#include "rt/tree.h"

/* This drawing convention is separate from the accumulated flags and Boolean
 * evaluation used by the established librt walks.  Consumers share ordering
 * and complement parity without changing those walks or the input tree. */
template <typename Leaf>
void
rt_tree_draw_leaves(const union tree *tree, int operation, bool negative, Leaf &leaf)
{
    if (!tree)
	return;
    RT_CK_TREE(tree);
    switch (tree->tr_op) {
	case OP_DB_LEAF:
	    if (tree->tr_l.tl_name)
		leaf(tree->tr_l.tl_name, tree->tr_l.tl_mat,
		    negative ? OP_SUBTRACT : operation == OP_SUBTRACT ? OP_UNION : operation);
	    return;
	case OP_UNION:
	case OP_INTERSECT:
	case OP_SUBTRACT:
	case OP_XOR:
	    rt_tree_draw_leaves(tree->tr_b.tb_left, OP_UNION, negative, leaf);
	    rt_tree_draw_leaves(tree->tr_b.tb_right,
		tree->tr_op == OP_XOR ? operation : tree->tr_op,
		negative != (tree->tr_op == OP_SUBTRACT), leaf);
	    return;
	case OP_NOT:
	    rt_tree_draw_leaves(tree->tr_b.tb_left, OP_UNION, !negative, leaf);
	    return;
	case OP_GUARD:
	case OP_XNOP:
	    rt_tree_draw_leaves(tree->tr_b.tb_left, OP_UNION, negative, leaf);
	    return;
	default:
	    bu_log("drawing walk: skipping unsupported tree operator %d\n", tree->tr_op);
	    return;
    }
}

#endif /* LIBRT_TREE_DRAW_PRIVATE_H */
