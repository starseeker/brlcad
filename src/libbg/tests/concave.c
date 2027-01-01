/*                      C O N C A V E . C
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

#include "common.h"

#include <math.h>
#include "bg/chull.h"
#include "bu/malloc.h"
#include "bu/log.h"
#include "bu/app.h"

#define CHECK(e) do { if (!(e)) { bu_log("concave test failed %d: %s\n", __LINE__, #e); return 1; } } while (0)


static double
cross2(const point2d_t a, const point2d_t b, const point2d_t c)
{
    return (b[0]-a[0])*(c[1]-a[1]) - (c[0]-a[0])*(b[1]-a[1]);
}

/* Dense, repeated and collinear samples similar to rasterized wireframes. */
static int
test_grid(void)
{
    point2d_t p[256];
    int *h = NULL;
    double area = 0;
    for (int i = 0; i < 256; ++i) {
	p[i][0] = (i*73)%31;
	p[i][1] = (i*i + i*11)%29;
    }
    int n = bg_2d_concave_hull(&h, (const point2d_t *)p, 256, 1.5, 2);
    CHECK(n > 3 && n <= 256);
    for (int i = 0; i < n; ++i) {
	int a = h[i], b = h[(i+1)%n];
	CHECK(a >= 0 && a < 256 && b >= 0 && b < 256);
	area += p[a][0]*p[b][1] - p[a][1]*p[b][0];
	for (int j = i+1; j < n; ++j) {
	    int c = h[j], d = h[(j+1)%n];
	    CHECK(a != c);
	    if (b == c || a == d) continue;
	    CHECK(cross2(p[a],p[b],p[c])*cross2(p[a],p[b],p[d]) >= 0 ||
		  cross2(p[c],p[d],p[a])*cross2(p[c],p[d],p[b]) >= 0);
	}
    }
    bu_free(h, "hull");
    CHECK(area > 0);
    return 0;
}

int
main(int UNUSED(argc), char **argv)
{
    bu_setprogname(argv[0]);
    const point2d_t p[] = {{0,0},{0,10},{0,20},{20,20},{20,0},{10,3},{10,3},{0,0}};
    const point2d_t line[] = {{1,2},{2,4},{3,6},{4,8}};
    const point2d_t bad[] = {{1,2},{NAN,1},{0,3}};
    int *h = NULL;
    CHECK(!test_grid());
    int n = bg_2d_concave_hull(&h, p, 8, 1.5, 0);
    CHECK(n == 5);
    CHECK(h[0] == 0 && h[1] == 5 && h[2] == 4 && h[3] == 3 && h[4] == 2);
    bu_free(h, "hull");
    CHECK(bg_2d_concave_hull(&h, p, 8, 2, 21) == 4);
    bu_free(h, "hull");
    CHECK(bg_2d_concave_hull(&h, p, 8, 8, 0) == 4);
    bu_free(h, "hull");
    CHECK(bg_2d_concave_hull(&h, line, 4, 2, 0) == 0 && !h);
    CHECK(bg_2d_concave_hull(&h, p, 2, 2, 0) == 0 && !h);
    CHECK(bg_2d_concave_hull(&h, NULL, 0, 2, 0) == 0 && !h);
    CHECK(bg_2d_concave_hull(&h, p, 8, 0, 0) < 0 && !h);
    CHECK(bg_2d_concave_hull(&h, p, 8, 2, -1) < 0 && !h);
    CHECK(bg_2d_concave_hull(&h, bad, 3, 2, 0) < 0 && !h);
    return 0;
}
