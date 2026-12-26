/*                   Q P O L Y C R E A T E . H
 * BRL-CAD
 *
 * Copyright (c) 2014-2026 United States Government as represented by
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
/** @file QPolyCreate.h
 *
 */

#ifndef QPOLYCREATE_H
#define QPOLYCREATE_H

#include <QCheckBox>
#include <QComboBox>
#include <QGroupBox>
#include <QLineEdit>
#include <QPushButton>
#include <QRadioButton>
#include "bg/polygon_types.h"
#include "ged/draw.h"
#include "qtcad/QgColorRGB.h"
#include "qtcad/QgTypes.h"
#include "QPolySettings.h"

class QgPluginContext;
class QgPolyCreateFilter;
class QgPolyFilter;

class QPolyCreate : public QWidget
{
    Q_OBJECT

    public:
	QPolyCreate();
	~QPolyCreate();

	void setContext(QgPluginContext *ctx) { m_ctx = ctx; }
	void cancel();

	// Boolean Operation Mode
	QComboBox *csg_modes;

	// Adding polygons
	QRadioButton *circle_mode;
	QRadioButton *ellipse_mode;
	QRadioButton *square_mode;
	QRadioButton *rectangle_mode;
	QRadioButton *general_mode;

	// Draw default settings
	// Default edge color
	QPolySettings *ps;

	// Modifying polygons
	QCheckBox *close_general_poly;
	QPushButton *cancel_poly;

	// Existing view polygon copy
	QLineEdit *vpoly_name;
	QPushButton *vpoly_copy;

	// Sketch import
	QLineEdit *import_name;
	QPushButton *import_sketch;

    signals:
	void poly_added();
	void settings_changed(QgViewUpdateFlags);
	void view_updated(QgViewUpdateFlags);

    public slots:
	void checkbox_refresh(unsigned long long);

    private slots:
	void toplevel_config(bool);
	void finalize(bool);
	void do_import_sketch();
	void do_vpoly_copy();
	void propagate_update(QgViewUpdateFlags);

	void sketch_sync_bool(bool);
	void sketch_sync_str(const QString &);
	void sketch_sync();
	void view_sync_str(const QString &);
	void view_sync();
	void toggle_line_snapping(bool);
	void toggle_grid_snapping(bool);

    protected:
	bool eventFilter(QObject *, QEvent *) override;

    private:
	enum bg_polygon_boolean_op op = BG_POLYGON_BOOLEAN_UNION;
	int poly_cnt = 0;
	ged_view_polygon_ref p = GED_VIEW_POLYGON_REF_NULL_INIT;
	bool do_bool = false;

	QgPolyFilter *cf = NULL;
	QgPolyCreateFilter *pcf = nullptr;
	QgPluginContext *m_ctx = nullptr;

	void select_created_polygon(void *view);
	struct ged *getGed() const;
};

#endif //QPOLYCREATE_H

// Local Variables:
// tab-width: 8
// mode: C++
// c-basic-offset: 4
// indent-tabs-mode: t
// c-file-style: "stroustrup"
// End:
// ex: shiftwidth=4 tabstop=8
