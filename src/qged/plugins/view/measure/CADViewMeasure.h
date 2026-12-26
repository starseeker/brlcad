/*                  C A D V I E W M E A S U R E . H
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
/** @file CADViewMeasure.h
 *
 */

#include <QWidget>
#include <QGroupBox>
#include <QCheckBox>
#include <QLabel>
#include <QLineEdit>
#include <QPointer>
#include "BObol/BInput.h"
#include "qtcad/QgSignalFlags.h"

class QgPluginContext;
class QgColorRGB;
class QgMeasureFilter;
class QMeasure2DFilter;
class QMeasure3DFilter;
class QgView;
struct bobol_display_endpoint;

class CADViewMeasure : public QWidget
{
    Q_OBJECT

    public:
	CADViewMeasure(QWidget *p = 0);
	~CADViewMeasure();

	void setContext(QgPluginContext *ctx) { m_ctx = ctx; }
	void attachToView(QgView *view);
	void detachFromView(QgView *view);

	QCheckBox *measure_3d;

	QLineEdit *length1_report;
	QLineEdit *length2_report;

	QCheckBox *report_radians;
	QLabel *ma_label;
	QLineEdit *angle_report;

	QgColorRGB *color_2d;
	QgColorRGB *color_3d;

    signals:
	void view_updated(QgViewUpdateFlags);

    public slots:
        void adjust_text();
        void adjust_text_db(void *);
	void do_filter_view_update();

    private slots:
	void update_color();
	void change_measure_mode(bool use3d);

    protected:
	bool eventFilter(QObject *, QEvent *) override;

    private:
	static const BObolInputActionLayer *inputActionLayer();
	static int inputActionDispatch(void *user_data,
		BObolInputAction action, const BObolInputEvent *event);
	int applyInputAction(BObolInputAction action,
		const BObolInputEvent *event);

	QgMeasureFilter *mf = NULL;
	QMeasure2DFilter *f2d = NULL;
	QMeasure3DFilter *f3d = NULL;
	QgPluginContext *m_ctx = nullptr;
	QPointer<QgView> m_input_view;
	struct bobol_display_endpoint *m_input_endpoint = nullptr;
	bool m_qt_filter_installed = false;
};

// Local Variables:
// tab-width: 8
// mode: C++
// c-basic-offset: 4
// indent-tabs-mode: t
// c-file-style: "stroustrup"
// End:
// ex: shiftwidth=4 tabstop=8
