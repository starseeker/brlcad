/*                        Q G E D A P P . H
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
/** @file QgEdApp.h
 *
 * Specialization of QApplication that adds information specific
 * to BRL-CAD's data and functionality
 */

#ifndef QGEDAPP_H
#define QGEDAPP_H

#include <stdint.h>

#include <memory>
#include <string>
#include <vector>

#include <QApplication>
#include <QObject>
#include <QString>
#include <QStringList>
#include <QMap>
#include <QSet>
#include <QModelIndex>

#include "raytrace.h"
#include "ged.h"
#include "qtcad/QgModel.h"
#include "qtcad/QgPluginContext.h"
#include "qtcad/QgTreeView.h"
#include "qtcad/QgSignalFlags.h"

class QgEdMainWindow;
class QgPluginManager;
class QTemporaryDir;
class QgToolPaletteElement;

/* Command type for application level commands */

/* Derive the core application class from QApplication.  This is central to
 * QGED, as the primary application state is managed in this container.
 * The main window is primarily responsible for graphical windows, but
 * application wide facilities like the current GED pointer and the ability
 * to run commands are defined here. */

class QgEdApp : public QApplication
{
    Q_OBJECT

    public:
	QgEdApp(int &argc, char *argv[], const char *db_file = nullptr,
		int swrast_mode = 0, int quad_mode = 0,
		bool test_mode = false);
	~QgEdApp();

	int run_cmd(struct bu_vls *msg, int argc, const char **argv);
	int load_g_file(const char *gfile = NULL, bool do_conversion = true);
	QgPluginContext *pluginContext() { return &m_plugin_context; }
	QgPluginManager *pluginManager() const { return m_plugin_manager; }
	QgPluginNotifier *pluginNotifier() const { return m_plugin_notifier; }
	bool isTestMode() const { return m_test_mode; }

	QgModel *mdl = NULL;

    signals:
	void view_update(QgViewUpdateFlags);

        /* Menu slots */
    public slots:
	void open_file();
        void write_settings();

	/* GUI/View connection slots */
    public slots:

	// "Universal" slot to be connected to for widgets altering the view.
	// Will emit the view_update signal to notify all concerned widgets in
	// the application of the change.  Note that nothing attached to that
	// signal should trigger ANY logic (directly OR indirectly) that leads
	// back to this slot being called again, or an infinite loop may
	// result.
	void do_view_changed(QgViewUpdateFlags);

	// This slot is used for quad view configurations - it is called if the
	// user uses the mouse to select one of multiple views.  This slot has
	// the responsibility to notify GUI elements of a view change via
	// do_view_change, after updating the session's active view to refer to
	// the now-current view.
	void do_quad_view_change(QgView *);

       	/* Utility slots */
    public slots:
	void run_qcmd(const QString &command);
	void element_selected(QgToolPaletteElement *el);

    public:
	QgEdMainWindow *w = NULL;

    private:
	std::vector<std::string> pending_arguments;
	unsigned long long select_hash = 0;
	long history_mark_start = -1;
	long history_mark_end = -1;
	uintptr_t m_obol_draw_observer_token = 0;
	QgPluginContext m_plugin_context;
	QgPluginNotifier *m_plugin_notifier = NULL;
	QgPluginManager *m_plugin_manager = NULL;
	bool m_test_mode = false;
	std::unique_ptr<QTemporaryDir> m_test_settings_directory;
};

#endif // QGEDAPP_H

// Local Variables:
// mode: C++
// tab-width: 8
// c-basic-offset: 4
// indent-tabs-mode: t
// c-file-style: "stroustrup"
// End:
// ex: shiftwidth=4 tabstop=8
