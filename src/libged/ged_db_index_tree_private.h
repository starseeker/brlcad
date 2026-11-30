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
#include "../librt/tree_draw_private.h"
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
    auto append = [&](const char *name, const matp_t matrix, int bool_op) {
	ged_db_index_tree_leaf leaf;
	leaf.name = name;
	leaf.bool_op = bool_op;
	if (matrix) {
	    leaf.matrix_valid = true;
	    MAT_COPY(leaf.matrix, matrix);
	}
	leaves.push_back(leaf);
    };
    rt_tree_draw_leaves(tree, operation, negative, append);
}


#endif /* LIBGED_DB_INDEX_TREE_PRIVATE_H */
