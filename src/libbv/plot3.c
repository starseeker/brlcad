/*                         P L O T 3 . C
 * BRL-CAD
 *
 * Copyright (c) 2004-2026 United States Government as represented by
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
/** @file libbv/plot3.c
 * Keep libbv's exported Plot3 ABI for existing binaries.  Both entry
 * points use the same output mode and font tables in libbg.
 */

#include "common.h"

#include "bv/defines.h"
#include "bg/plot3.h"

BV_EXPORT int
plot3_pl_getOutputMode(void)
{
    return pl_getOutputMode();
}

BV_EXPORT void
plot3_pl_setOutputMode(int mode)
{
    pl_setOutputMode(mode);
}

BV_EXPORT void
plot3_pl_point(FILE *plotfp, int x, int y)
{
    pl_point(plotfp, x, y);
}

BV_EXPORT void
plot3_pl_line(FILE *plotfp, int fx, int fy, int tx, int ty)
{
    pl_line(plotfp, fx, fy, tx, ty);
}

BV_EXPORT void
plot3_pl_linmod(FILE *plotfp, const char *s)
{
    pl_linmod(plotfp, s);
}

BV_EXPORT void
plot3_pl_move(FILE *plotfp, int x, int y)
{
    pl_move(plotfp, x, y);
}

BV_EXPORT void
plot3_pl_cont(FILE *plotfp, int x, int y)
{
    pl_cont(plotfp, x, y);
}

BV_EXPORT void
plot3_pl_label(FILE *plotfp, const char *s)
{
    pl_label(plotfp, s);
}

BV_EXPORT void
plot3_pl_space(FILE *plotfp, int x_1, int y_1, int x_2, int y_2)
{
    pl_space(plotfp, x_1, y_1, x_2, y_2);
}

BV_EXPORT void
plot3_pl_erase(FILE *plotfp)
{
    pl_erase(plotfp);
}

BV_EXPORT void
plot3_pl_circle(FILE *plotfp, int x, int y, int r)
{
    pl_circle(plotfp, x, y, r);
}

BV_EXPORT void
plot3_pl_arc(FILE *plotfp, int xc, int yc, int x_1, int y_1, int x_2, int y_2)
{
    pl_arc(plotfp, xc, yc, x_1, y_1, x_2, y_2);
}

BV_EXPORT void
plot3_pl_box(FILE *plotfp, int x_1, int y_1, int x_2, int y_2)
{
    pl_box(plotfp, x_1, y_1, x_2, y_2);
}

BV_EXPORT void
plot3_pl_color(FILE *plotfp, int r, int g, int b)
{
    pl_color(plotfp, r, g, b);
}

BV_EXPORT void
plot3_pl_color_buc(FILE *plotfp, struct bu_color *c)
{
    pl_color_buc(plotfp, c);
}

BV_EXPORT void
plot3_pl_flush(FILE *plotfp)
{
    pl_flush(plotfp);
}

BV_EXPORT void
plot3_pl_3space(FILE *plotfp, int x_1, int y_1, int z_1, int x_2, int y_2, int z_2)
{
    pl_3space(plotfp, x_1, y_1, z_1, x_2, y_2, z_2);
}

BV_EXPORT void
plot3_pl_3point(FILE *plotfp, int x, int y, int z)
{
    pl_3point(plotfp, x, y, z);
}

BV_EXPORT void
plot3_pl_3move(FILE *plotfp, int x, int y, int z)
{
    pl_3move(plotfp, x, y, z);
}

BV_EXPORT void
plot3_pl_3cont(FILE *plotfp, int x, int y, int z)
{
    pl_3cont(plotfp, x, y, z);
}

BV_EXPORT void
plot3_pl_3line(FILE *plotfp, int x_1, int y_1, int z_1, int x_2, int y_2, int z_2)
{
    pl_3line(plotfp, x_1, y_1, z_1, x_2, y_2, z_2);
}

BV_EXPORT void
plot3_pl_3box(FILE *plotfp, int x_1, int y_1, int z_1, int x_2, int y_2, int z_2)
{
    pl_3box(plotfp, x_1, y_1, z_1, x_2, y_2, z_2);
}

BV_EXPORT void
plot3_pd_point(FILE *plotfp, double x, double y)
{
    pd_point(plotfp, x, y);
}

BV_EXPORT void
plot3_pd_line(FILE *plotfp, double fx, double fy, double tx, double ty)
{
    pd_line(plotfp, fx, fy, tx, ty);
}

BV_EXPORT void
plot3_pd_move(FILE *plotfp, double x, double y)
{
    pd_move(plotfp, x, y);
}

BV_EXPORT void
plot3_pd_cont(FILE *plotfp, double x, double y)
{
    pd_cont(plotfp, x, y);
}

BV_EXPORT void
plot3_pd_space(FILE *plotfp, double x_1, double y_1, double x_2, double y_2)
{
    pd_space(plotfp, x_1, y_1, x_2, y_2);
}

BV_EXPORT void
plot3_pd_circle(FILE *plotfp, double x, double y, double r)
{
    pd_circle(plotfp, x, y, r);
}

BV_EXPORT void
plot3_pd_arc(FILE *plotfp, double xc, double yc, double x_1, double y_1, double x_2, double y_2)
{
    pd_arc(plotfp, xc, yc, x_1, y_1, x_2, y_2);
}

BV_EXPORT void
plot3_pd_box(FILE *plotfp, double x_1, double y_1, double x_2, double y_2)
{
    pd_box(plotfp, x_1, y_1, x_2, y_2);
}

BV_EXPORT void
plot3_pdv_3space(FILE *plotfp, const vect_t min, const vect_t max)
{
    pdv_3space(plotfp, min, max);
}

BV_EXPORT void
plot3_pdv_3point(FILE *plotfp, const vect_t pt)
{
    pdv_3point(plotfp, pt);
}

BV_EXPORT void
plot3_pdv_3move(FILE *plotfp, const vect_t pt)
{
    pdv_3move(plotfp, pt);
}

BV_EXPORT void
plot3_pdv_3cont(FILE *plotfp, const vect_t pt)
{
    pdv_3cont(plotfp, pt);
}

BV_EXPORT void
plot3_pdv_3line(FILE *plotfp, const vect_t a, const vect_t b)
{
    pdv_3line(plotfp, a, b);
}

BV_EXPORT void
plot3_pdv_3box(FILE *plotfp, const vect_t a, const vect_t b)
{
    pdv_3box(plotfp, a, b);
}

BV_EXPORT void
plot3_pd_3space(FILE *plotfp, double x_1, double y_1, double z_1, double x_2, double y_2, double z_2)
{
    pd_3space(plotfp, x_1, y_1, z_1, x_2, y_2, z_2);
}

BV_EXPORT void
plot3_pd_3point(FILE *plotfp, double x, double y, double z)
{
    pd_3point(plotfp, x, y, z);
}

BV_EXPORT void
plot3_pd_3move(FILE *plotfp, double x, double y, double z)
{
    pd_3move(plotfp, x, y, z);
}

BV_EXPORT void
plot3_pd_3cont(FILE *plotfp, double x, double y, double z)
{
    pd_3cont(plotfp, x, y, z);
}

BV_EXPORT void
plot3_pd_3line(FILE *plotfp, double x_1, double y_1, double z_1, double x_2, double y_2, double z_2)
{
    pd_3line(plotfp, x_1, y_1, z_1, x_2, y_2, z_2);
}

BV_EXPORT void
plot3_pd_3box(FILE *plotfp, double x_1, double y_1, double z_1, double x_2, double y_2, double z_2)
{
    pd_3box(plotfp, x_1, y_1, z_1, x_2, y_2, z_2);
}

BV_EXPORT void
plot3_pdv_3ray(FILE *fp, const point_t pt, const vect_t dir, double t)
{
    pdv_3ray(fp, pt, dir, t);
}

BV_EXPORT void
plot3_pl_list(FILE *fp, int *x, int *y, int npoints)
{
    pl_list(fp, x, y, npoints);
}

BV_EXPORT void
plot3_pd_list(FILE *fp, double *x, double *y, int npoints)
{
    pd_list(fp, x, y, npoints);
}

BV_EXPORT void
plot3_pd_3list(FILE *fp, double *x, double *y, double *z, int npoints)
{
    pd_3list(fp, x, y, z, npoints);
}

BV_EXPORT void
plot3_pd_marked_list(FILE *fp, double *x, double *y, int npoints, int flag, int mark, int interval, double size)
{
    pd_marked_list(fp, x, y, npoints, flag, mark, interval, size);
}

BV_EXPORT void
plot3_pd_marker(FILE *fp, int c, double x, double y, double scale)
{
    pd_marker(fp, c, x, y, scale);
}

BV_EXPORT void
plot3_pd_3marker(FILE *fp, int c, double x, double y, double z, double scale)
{
    pd_3marker(fp, c, x, y, z, scale);
}

BV_EXPORT void
plot3_plot3_data_scale(int idata[], int elements, int mode, int length, int odata[], double *min, double *dx)
{
    plot3_data_scale(idata, elements, mode, length, odata, min, dx);
}

BV_EXPORT void
plot3_pd_symbol(FILE *fp, char *string, double x, double y, double scale, double theta)
{
    pd_symbol(fp, string, x, y, scale, theta);
}

BV_EXPORT void
plot3_plot3_xy_plot(FILE *fp, int xp, int yp, int xl, int yl, char xtitle[], char ytitle[], float x[], float y[], int n, double cscale)
{
    plot3_xy_plot(fp, xp, yp, xl, yl, xtitle, ytitle, x, y, n, cscale);
}

BV_EXPORT void
plot3_plot3_float_to_ascii(float x, char *s)
{
    plot3_float_to_ascii(x, s);
}

BV_EXPORT void
plot3_plot3_scale_fit(float *x, int npts, float size, float *xs, float *xmin, float *xmax, float *dx)
{
    plot3_scale_fit(x, npts, size, xs, xmin, xmax, dx);
}

BV_EXPORT void
plot3_plot3_float_split(float x, float *coef, int *ex)
{
    plot3_float_split(x, coef, ex);
}

BV_EXPORT double
plot3_plot3_ipow(double x, int n)
{
    return plot3_ipow(x, n);
}

BV_EXPORT void
plot3_pdv_3axis(FILE *fp, char *string, point_t origin, mat_t rot, double length, int ccw, int ndigits, double label_start, double label_incr, double tick_separation, double char_width)
{
    pdv_3axis(fp, string, origin, rot, length, ccw, ndigits, label_start, label_incr, tick_separation, char_width);
}

BV_EXPORT void
plot3_pdv_3symbol(FILE *fp, char *string, point_t origin, mat_t rot, double scale)
{
    pdv_3symbol(fp, string, origin, rot, scale);
}

BV_EXPORT void
plot3_pdv_3vector(FILE *plotfp, point_t from, point_t to, double fromheadfract, double toheadfract)
{
    pdv_3vector(plotfp, from, to, fromheadfract, toheadfract);
}

BV_EXPORT int *
plot3_plot3_font_getchar(const unsigned char *c)
{
    return plot3_font_getchar(c);
}

BV_EXPORT int
plot3_plot3_invalid(FILE *fp, int mode)
{
    return plot3_invalid(fp, mode);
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
