/*                      C O N C A V E . C P P
 * BRL-CAD
 *
 * Copyright (c) 2013-2026 United States Government as represented by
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

/** @file concave.cpp
 * Native implementation of the Concaveman edge refinement algorithm
 * (Mapbox, Stanislaw Adaszewski, Cubao).  Reference for candidate rules:
 * https://github.com/cubao/concave_hull/blob/3c8a51a8ac2069d6d104e251bc455d9f9c12ce07/src/concaveman.h
 * Uses a sorted coordinate index and integer ring links.
 */
#include "common.h"

#include <algorithm>
#include <cmath>
#include <deque>
#include <vector>
#include "bu/malloc.h"
#include "bg/chull.h"

namespace concave {
struct Point {
    double x, y;
    int index;
    int prev = -1, next = -1;
};

static double
turn(const Point &a, const Point &b, const Point &c)
{
    return (b.x-a.x)*(c.y-a.y) - (b.y-a.y)*(c.x-a.x);
}

static double
dist2(const Point &a, const Point &b)
{
    double x = a.x-b.x, y = a.y-b.y;
    return x*x + y*y;
}

static double
edge_dist2(const Point &a, const Point &b, const Point &p)
{
    double dx = b.x-a.x, dy = b.y-a.y;
    double len = dx*dx+dy*dy;
    if (len <= 0) return dist2(a, p);
    double t = ((p.x-a.x)*dx + (p.y-a.y)*dy)/len;
    if (t <= 0) return dist2(a, p);
    if (t >= 1) return dist2(b, p);
    double area = turn(a, b, p);
    return area*area/len;
}

/* Include non-adjacent touches, since a projected grid often has many
 * samples on a single line. */
static bool
blocked(const std::vector<Point> &p, int from, int to)
{
    const Point &a = p[from], &b = p[to];
    int i = from;
    do {
	int j = p[i].next;
	if (i != from && j != from) {
	    const Point &c = p[i], &d = p[j];
	    if (std::max(a.x, b.x) >= std::min(c.x, d.x) &&
		std::max(c.x, d.x) >= std::min(a.x, b.x) &&
		std::max(a.y, b.y) >= std::min(c.y, d.y) &&
		std::max(c.y, d.y) >= std::min(a.y, b.y) &&
		turn(a, b, c)*turn(a, b, d) <= 0 &&
		turn(c, d, a)*turn(c, d, b) <= 0)
		return true;
	}
	i = j;
    } while (i != from);
    return false;
}

static int
build(int **hull, std::vector<Point> &p, double concavity, double threshold)
{
    std::sort(p.begin(), p.end(), [](const Point &a, const Point &b) {
	if (a.x < b.x || b.x < a.x) return a.x < b.x;
	if (a.y < b.y || b.y < a.y) return a.y < b.y;
	return a.index < b.index;
    });
    p.erase(std::unique(p.begin(), p.end(), [](const Point &a, const Point &b) {
	return !(a.x < b.x || b.x < a.x || a.y < b.y || b.y < a.y);
    }), p.end());
    const int n = (int)p.size();
    if (n < 3) return 0;

    /* A monotone chain also handles long collinear prefixes. */
    std::deque<int> edges;
    for (int pass = 0; pass < 2; ++pass) {
	size_t base = edges.size();
	for (int k = 0; k < n; ++k) {
	    int i = pass ? n-1-k : k;
	    while (edges.size() >= base+2 &&
		   turn(p[edges[edges.size()-2]], p[edges.back()], p[i]) <= 0)
		edges.pop_back();
	    edges.push_back(i);
	}
	edges.pop_back();
    }
    if (edges.size() < 3) return 0;
    int previous = edges.back();
    for (int i : edges) {
	p[i].prev = previous;
	p[previous].next = i;
	previous = i;
    }

    int count = (int)edges.size();
    while (!edges.empty() && count < n) {
	int i = edges.front();
	edges.pop_front();
	Point &b = p[i];
	int j = b.next;
	Point &c = p[j];
	double length = std::sqrt(dist2(b, c));
	if (length < threshold) continue;
	double radius = length / concavity;
	double best = radius * radius;
	int choice = -1;
	double left = b.x < c.x ? b.x-radius : c.x-radius;
	double right = std::max(b.x, c.x)+radius;
	auto start = std::lower_bound(p.begin(), p.end(), left,
		[](const Point &pt, double x) { return pt.x < x; });
	for (int k = (int)(start-p.begin()); k < n && p[k].x <= right; ++k) {
	    const Point &q = p[k];
	    if (q.next >= 0 || turn(b, c, q) <= 0) continue;
	    double d = edge_dist2(b, c, q);
	    if (d > best || (choice >= 0 && d >= best) ||
		d >= edge_dist2(p[b.prev], b, q) || d >= edge_dist2(c, p[c.next], q))
		continue;
	    if (blocked(p, i, k) || blocked(p, j, k)) continue;
	    choice = k;
	    best = d;
	}
	if (choice < 0 || std::min(dist2(b, p[choice]), dist2(c, p[choice])) > radius*radius)
	    continue;
	Point &q = p[choice];
	q.prev = i;
	q.next = j;
	b.next = c.prev = choice;
	++count;
	edges.push_back(i);
	edges.push_back(choice);
    }
    *hull = (int *)bu_malloc(sizeof(int)*(size_t)count, "concave hull");
    int pos = 0;
    for (int k = 0; k < count; ++k) {
	(*hull)[k] = p[pos].index;
	pos = p[pos].next;
    }
    return count;
}
}

int
bg_2d_concave_hull(int **hull, const point2d_t *points, int n, fastf_t concavity, fastf_t threshold)
{
    if (!hull) return -1;
    *hull = NULL;
    if (n < 0 || (!points && n) || !std::isfinite(concavity) || concavity <= 0 ||
	!std::isfinite(threshold) || threshold < 0) return -1;
    try {
	std::vector<concave::Point> p;
	p.reserve(n);
	double scale = 0;
	for (int i = 0; i < n; ++i) {
	    double x = points[i][0], y = points[i][1];
	    if (!std::isfinite(x) || !std::isfinite(y)) return -1;
	    scale = std::max(scale, std::max(std::abs(x), std::abs(y)));
	    p.push_back({x, y, i});
	}
	if (scale <= 0 || n < 3) return 0;
	/* Power of two scaling avoids overflow without perturbing grid ties. */
	int exp;
	std::frexp(scale, &exp);
	for (auto &pt : p) {
	    pt.x = std::ldexp(pt.x, -exp);
	    pt.y = std::ldexp(pt.y, -exp);
	}
	return concave::build(hull, p, concavity, std::ldexp(threshold, -exp));
    } catch (...) {
	return -1;
    }
}
