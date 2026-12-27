/*                       R T R E E . C P P
 * BRL-CAD
 *
 * Published in 2026 by the United States Government.
 * This work is in the public domain.
 *
 */
/** @file rtree.cpp
 *
 */

#include "common.h"

#include <cstddef>

#include "bu/app.h"
#include "../RTree.h"


static bool
count_hit(const std::size_t &, void *context)
{
    std::size_t *hit_count = static_cast<std::size_t *>(context);
    ++(*hit_count);
    return true;
}


int
main(int, const char **argv)
{
    bu_setprogname(argv[0]);
    // A volume this large has an ulp much greater than one.  Identical
    // rectangles used to leave PickSeeds' two indices at zero because
    // -(cover volume) - 1 rounded back to -(cover volume).
    const double rmin[3] = {
	-2251799813685247.8,
	-2251799813685330.0,
	-2251799813685213.0
    };
    const double rmax[3] = {
	2251799813685311.0,
	2251799813685229.0,
	2251799813685346.0
    };

    RTree<std::size_t, double, 3> tree;
    for (std::size_t i = 0; i < 9; ++i)
	tree.Insert(rmin, rmax, i);

    if (tree.Count() != 9)
	return 1;

    std::size_t hit_count = 0;
    const int found = tree.Search(rmin, rmax, count_hit, &hit_count);
    if (found != 9 || hit_count != 9)
	return 2;

    // One tree has split and the other still fits in a single node.
    RTree<std::size_t, double, 3> small;
    small.Insert(rmin, rmax, 0);
    small.Insert(rmin, rmax, 1);
    std::set<std::pair<std::size_t, std::size_t>> expected;
    const std::size_t count = hit_count * small.Count();
    if (tree.Overlaps(small, &expected) != count || expected.size() != count)
	return 3;

    std::vector<std::pair<std::size_t, std::size_t>> pairs;
    if (small.Overlaps(tree, pairs, 0.0) != count || pairs.size() != count)
	return 4;
    for (const auto &pair : pairs)
	if (!expected.erase({pair.second, pair.first}))
	    return 5;

    const double gap = 4.0;
    const double corner[3] = {rmax[0] + gap, rmax[1], rmax[2]};
    RTree<std::size_t, double, 3> distant;
    distant.Insert(corner, corner, 0);
    pairs.clear();
    if (tree.Overlaps(distant, pairs, gap / 2) || !pairs.empty() ||
	tree.Overlaps(distant, pairs, gap) != hit_count || pairs.size() != hit_count)
	return 6;
    return 0;
}

/*
 * Local Variables:
 * mode: C++
 * tab-width: 8
 * indent-tabs-mode: t
 * c-file-style: "stroustrup"
 * End:
 * ex: shiftwidth=4 tabstop=8
 */
