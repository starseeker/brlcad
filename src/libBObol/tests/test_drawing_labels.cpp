/*                 T E S T _ D R A W I N G _ L A B E L S . C P P
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 *
 * This library is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public License
 * version 2.1 as published by the Free Software Foundation.
 */
/** @file test_drawing_labels.cpp */
#include "common.h"
#include <algorithm>
#include <cstdio>
#include <memory>
#include <set>
#include <string>
#include <vector>
#include "BObol.h"
#include "BObol/BDatabaseSource.h"
#include "BObol/BRealizeAction.h"
#include "bu/app.h"
#include "bu/malloc.h"
#include "raytrace.h"
#include "wdb.h"

static union tree *
leaf(const char *name, fastf_t offset)
{
    union tree *node;
    BU_ALLOC(node, union tree);
    RT_TREE_INIT(node);
    node->tr_l.tl_op = OP_DB_LEAF;
    node->tr_l.tl_name = bu_strdup(name);
    node->tr_l.tl_mat = static_cast<matp_t>(bu_malloc(sizeof(mat_t), "test leaf matrix"));
    MAT_IDN(node->tr_l.tl_mat);
    MAT_DELTAS(node->tr_l.tl_mat, offset, 0, 0);
    return node;
}

static union tree *
subtract(union tree *left, union tree *right)
{
    union tree *node;
    BU_ALLOC(node, union tree);
    RT_TREE_INIT(node);
    node->tr_b.tb_op = OP_SUBTRACT;
    node->tr_b.tb_left = left;
    node->tr_b.tb_right = right;
    return node;
}

static bool
write_comb(struct rt_wdb *writer, const char *name, union tree *tree)
{
    struct rt_comb_internal *comb;
    BU_ALLOC(comb, struct rt_comb_internal);
    RT_COMB_INTERNAL_INIT(comb);
    comb->tree = tree;
    return wdb_export(writer, name, comb, ID_COMBINATION, 1.0) == 0;
}

struct ExpectedOccurrence {
    fastf_t offset;
    int operation;
    std::string path;
};

static bool
check_source(struct db_i *database, const char *path, int mode,
    const std::vector<ExpectedOccurrence> &expected)
{
    auto *source = new SoBRLDatabaseSource;
    source->ref();
    const std::unique_ptr<SoBRLDatabaseSource, void (*)(SoBRLDatabaseSource *)> owner(
	source, [](SoBRLDatabaseSource *node) { node->unref(); });
    source->configureDatabaseSource(path, database, mode, 1);
    const bool realized = mode == SoBRLDatabaseSource::WIREFRAME ?
	source->realizeDatabaseWireframe() : source->realizeDatabaseMesh();
    if (!realized || size_t(source->getCompactInstanceCount()) != expected.size()) {
	std::fprintf(stderr, "FAIL: %s occurrence count\n", path);
	return false;
    }
    std::set<std::string> paths;
    for (int i = 0; i < source->getCompactInstanceCount(); ++i) {
	BObolCompactOccurrence occurrence;
	if (!source->getCompactOccurrence(i, occurrence))
	    return false;
	std::string actual = occurrence.summary.path.getString();
	while (!actual.empty() && actual.front() == '/')
	    actual.erase(actual.begin());
	const auto match = std::find_if(expected.begin(), expected.end(),
	    [&](const ExpectedOccurrence &item) { return item.path == actual; });
	if (match == expected.end() || occurrence.booleanOperation != match->operation ||
	    !EQUAL(occurrence.localTransform[3][0], match->offset)) {
	    std::fprintf(stderr, "FAIL: %s mode %d path %s offset %g operation %d\n",
		path, mode, actual.c_str(), occurrence.localTransform[3][0], occurrence.booleanOperation);
	    return false;
	}
	paths.insert(actual);
    }
    return paths.size() == expected.size();
}

int
main(int UNUSED(argc), const char **argv)
{
    bu_setprogname(argv[0]);
    bobol_init(nullptr);
    const int positive = SoBRLDatabaseSource::BOOLEAN_UNION;
    const int negative = SoBRLDatabaseSource::BOOLEAN_SUBTRACT;
    for (bool indexed : {false, true}) {
	for (bool repeated : {false, true}) {
	    std::unique_ptr<struct db_i, decltype(&db_close)> database(
		db_open_inmem_ex(indexed ? DB_OPEN_INMEM_COMB_INSTANCES : DB_OPEN_INMEM_DEFAULT),
		db_close);
	    if (!database)
		return 1;
	    struct rt_wdb *writer = wdb_dbopen(database.get(), RT_WDB_TYPE_DB_INMEM);
	    const point_t center = VINIT_ZERO;
	    for (const char *name : {"a.s", "b.s", "c.s"}) {
		if (mk_sph(writer, name, center, 1.0) < 0)
		    return 1;
	    }
	    const char *middle = repeated ? "a.s" : "b.s";
	    const char *last = repeated ? "a.s" : "c.s";
	    if (!write_comb(writer, "nested.c", subtract(leaf("a.s", 0),
		    subtract(leaf(middle, 5), leaf(last, 10)))) ||
		!write_comb(writer, "inner.c", subtract(leaf(middle, 5), leaf(last, 10))) ||
		!write_comb(writer, "outer.c", subtract(leaf("a.s", 0), leaf("inner.c", 0))) ||
		!write_comb(writer, "pairs.c", subtract(leaf("inner.c", 0), leaf("inner.c", 20))))
		return 1;
	    const std::string nestedMiddle = repeated ? "a.s@1" : middle;
	    const std::string nestedLast = repeated ? "a.s@2" : last;
	    const std::string innerLast = repeated ? "a.s@1" : last;
	    const std::vector<ExpectedOccurrence> nested = {
		{0, positive, "nested.c/a.s"},
		{5, negative, "nested.c/" + nestedMiddle},
		{10, positive, "nested.c/" + nestedLast}};
	    const std::vector<ExpectedOccurrence> outer = {
		{0, positive, "outer.c/a.s"},
		{5, negative, std::string("outer.c/inner.c/") + middle},
		{10, positive, "outer.c/inner.c/" + innerLast}};
	    const std::vector<ExpectedOccurrence> pairs = {
		{5, positive, std::string("pairs.c/inner.c/") + middle},
		{10, negative, "pairs.c/inner.c/" + innerLast},
		{25, negative, std::string("pairs.c/inner.c@1/") + middle},
		{30, positive, "pairs.c/inner.c@1/" + innerLast}};
	    for (int mode : {SoBRLDatabaseSource::WIREFRAME, SoBRLDatabaseSource::SHADED}) {
		if (!check_source(database.get(), "nested.c", mode, nested) ||
		    !check_source(database.get(), "outer.c", mode, outer) ||
		    !check_source(database.get(), "pairs.c", mode, pairs))
		    return 1;
	    }
	}
    }
    return 0;
}
