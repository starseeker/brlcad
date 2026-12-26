/*                  Q G M E A S U R E F I L T E R . H
 * BRL-CAD
 *
 * Copyright (c) 2021-2026 United States Government as represented by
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
/** @file QgMeasureFilter.h
 *
 *  Qt mouse filters for 2D and 3D dimensional measurement
 *  in a view.
 */

#ifndef QGMEASUREFILTER_H
#define QGMEASUREFILTER_H

#include "common.h"

extern "C" {
#include "bu/color.h"
#include "vmath.h"
}

#include <string>
#include <QBoxLayout>
#include <QEvent>
#include <QMouseEvent>
#include <QWidget>
#include "qtcad/defines.h"
#include "qtcad/QgViewFilter.h"

/* Application-local action IDs used by the endpoint-routed measure tool. */
enum QgMeasureInputAction {
    QG_MEASURE_INPUT_BEGIN = 1,
    QG_MEASURE_INPUT_UPDATE,
    QG_MEASURE_INPUT_COMMIT,
    QG_MEASURE_INPUT_CANCEL
};

// Filters designed for specific editing modes
class QTCAD_EXPORT QgMeasureFilter : public QgViewFilter {
	Q_OBJECT
	Q_DISABLE_COPY_MOVE(QgMeasureFilter)


    public:
	QgMeasureFilter() = default;
	// Primary mouse interaction.  The 2D and 3D variants share this QObject
	// event-filter callback and customize only get_point.
	bool eventFilter(QObject *, QEvent *) override;
	bool semanticInput(BObolInputAction action,
		const BObolInputEvent *event);

	double length1();
	double length2();
	/* Return the angle at the second point in radians when radians is true,
	 * otherwise in degrees. */
	double angle(bool radians);
	void reset();

	// Current state of the measurement tool (clients may need to
	// know which information to report)
	// 0 == uninitialized
	// 1 = length measurement in progress
	// 2 = length measurement complete
	// 3 = angle measurement in progress
	// 4 = angle measurement complete
	int mode = 0;

	// 2D and 3D point interrogation is different - hence this
	// is a virtual method to be customized for 2D and 3D
	virtual bool get_point()
	{
		return false;
	};
	point_t mpnt;

	// If the client code only wants a simple length measurement,
	// without the follow-on behavior of a second angle measuring
	// line, setting this variable to true will alter the mouse
	// binding behavior accordingly.
	bool length_only = false;

public:
	std::string oname = std::string("tool:measurement");

public slots:
	void update_color(struct bu_color *);

protected:
	bool current_mouse_xy(int *sx, int *sy) const;

private:
	void clear_measure_overlay();
	void update_measure_overlay(int point_count);
	void update_current_mouse(QMouseEvent *m_e);
	bool processMouseInput(QEvent::Type type, Qt::MouseButton button);

	point_t p1 = VINIT_ZERO;
	point_t p2 = VINIT_ZERO;
	point_t p3 = VINIT_ZERO;
	int current_mouse_x = 0;
	int current_mouse_y = 0;
	bool current_mouse_valid = false;
	int obol_overlay_point_count = 0;
	struct bu_color measure_color = BU_COLOR_YELLOW;
};

class QTCAD_EXPORT QMeasure2DFilter : public QgMeasureFilter {
	Q_OBJECT
	Q_DISABLE_COPY_MOVE(QMeasure2DFilter)


public:
	QMeasure2DFilter() = default;
	bool eventFilter(QObject *, QEvent *e) override;

private:
	bool get_point() override;
};


class QTCAD_EXPORT QMeasure3DFilter : public QgMeasureFilter {
	Q_OBJECT
	Q_DISABLE_COPY_MOVE(QMeasure3DFilter)


public:
	QMeasure3DFilter();
	~QMeasure3DFilter();
	bool eventFilter(QObject *, QEvent *e) override;

private:
	bool get_point() override;
};

#endif /* QGMEASUREFILTER_H */

// Local Variables:
// tab-width: 8
// mode: C++
// c-basic-offset: 4
// indent-tabs-mode: t
// c-file-style: "stroustrup"
// End:
// ex: shiftwidth=4 tabstop=8
