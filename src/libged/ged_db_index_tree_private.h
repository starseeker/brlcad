/*              G E D _ D B _ I N D E X _ T R E E _ P R I V A T E . H
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 *
 * This library is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public License
 * version 2.1 as published by the Free Software Foundation.
 */
/** @file ged_db_index_tree_private.h
 * GED drawing labels and ordered uses from an unchanged librt tree.
 */
#ifndef LIBGED_DB_INDEX_TREE_PRIVATE_H
#define LIBGED_DB_INDEX_TREE_PRIVATE_H
#include "common.h"
#include <string>
#include <vector>
#include "bu/log.h"
#include "rt/op.h"
#include "rt/tree.h"
#include "vmath.h"

struct ged_db_index_tree_leaf {
    std::string name;
    int bool_op = OP_UNION;
    bool matrix_valid = false;
    mat_t matrix = MAT_INIT_IDN;
};


/* Drawing labels follow complement parity.  They intentionally do not encode
 * the Boolean expression; evaluation continues to use the unmodified librt tree. */
inline void
ged_db_index_collect_leaves(union tree *tree, int operation, bool negative,
    std::vector<ged_db_index_tree_leaf> &leaves)
{
    if (!tree)
	return;
    RT_CK_TREE(tree);
    switch (tree->tr_op) {
	case OP_DB_LEAF:
	    if (tree->tr_l.tl_name) {
		ged_db_index_tree_leaf leaf;
		leaf.name = tree->tr_l.tl_name;
		leaf.bool_op = negative ? OP_SUBTRACT :
		    operation == OP_SUBTRACT ? OP_UNION : operation;
		if (tree->tr_l.tl_mat) {
		    leaf.matrix_valid = true;
		    MAT_COPY(leaf.matrix, tree->tr_l.tl_mat);
		}
		leaves.push_back(leaf);
	    }
	    return;
	case OP_UNION:
	case OP_INTERSECT:
	case OP_SUBTRACT:
	case OP_XOR:
	    ged_db_index_collect_leaves(tree->tr_b.tb_left, OP_UNION, negative, leaves);
	    ged_db_index_collect_leaves(tree->tr_b.tb_right,
		tree->tr_op == OP_XOR ? operation : tree->tr_op,
		negative != (tree->tr_op == OP_SUBTRACT), leaves);
	    return;
	case OP_NOT:
	    ged_db_index_collect_leaves(tree->tr_b.tb_left, OP_UNION, !negative, leaves);
	    return;
	case OP_GUARD:
	case OP_XNOP:
	    ged_db_index_collect_leaves(tree->tr_b.tb_left, OP_UNION, negative, leaves);
	    return;
	default:
	    bu_log("ged_db_index: skipping unsupported tree operator %d\n", tree->tr_op);
	    return;
    }
}


#endif /* LIBGED_DB_INDEX_TREE_PRIVATE_H */
