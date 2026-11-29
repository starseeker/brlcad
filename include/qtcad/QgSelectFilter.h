/*                  Q G S E L E C T F I L T E R . H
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
/** @file QgSelectFilter.h
 *
 *  Qt mouse filters for graphically selecting elements in a view.
 */

#ifndef QGSELECTFILTER_H
#define QGSELECTFILTER_H

#include "common.h"

#include <QBoxLayout>
#include <QEvent>
#include <QMouseEvent>
#include <QWidget>
#include <string>
#include <vector>
#include "qtcad/defines.h"
#include "qtcad/QgViewFilter.h"

struct db_i;
struct ged_pick_result;

/* Application-local action IDs used only by QgSelectFilter handlers. */
enum QgSelectInputAction {
    QG_SELECT_INPUT_BEGIN = 1,
    QG_SELECT_INPUT_UPDATE,
    QG_SELECT_INPUT_COMMIT,
    QG_SELECT_INPUT_CANCEL
};

// Filters designed for specific editing modes
class QTCAD_EXPORT QgSelectFilter : public QgViewFilter {
	Q_OBJECT
	Q_DISABLE_COPY_MOVE(QgSelectFilter)


    public:
	QgSelectFilter();
	~QgSelectFilter() override;
	// Primary mouse interaction.  This differs a bit for the
	// various selection types, hence the virtual definition
	// in the base class.
	bool eventFilter(QObject *, QEvent *) override
	{
		return false;
	}

	const std::vector<std::string> &selected_paths() const;

	/**
	 * Apply one endpoint-routed application selection gesture.  Qt event
	 * filters may use the same implementation, but application tools should
	 * route through their display endpoint rather than installing raw-event
	 * paths.
	 */
	bool semanticInput(BObolInputAction action,
		const BObolInputEvent *event);

	// Whenever we're doing selections, we may want either all the objects
	// that match the selection criteria, or just the closest object.  Point
	// selection determines closeness from object bounding boxes.  Default
	// behavior is to return everything, but this flag requests the more
	// limited result.
	bool first_only = false;

    protected:
	void clear_selected_result();
	void set_selected_result(struct ged_pick_result *res);
	void set_selected_paths(const std::vector<std::string> &paths);
	virtual bool applySemanticInput(BObolInputAction action,
		const BObolInputEvent *event);

    private:
	class QgSelectFilterPrivate;
	QgSelectFilterPrivate *m = nullptr;
};

class QTCAD_EXPORT QgSelectPntFilter: public QgSelectFilter {
	Q_OBJECT
	Q_DISABLE_COPY_MOVE(QgSelectPntFilter)


public:
	QgSelectPntFilter() = default;
	bool eventFilter(QObject *, QEvent *e) override;

    protected:
	bool applySemanticInput(BObolInputAction action,
		const BObolInputEvent *event) override;
};

class QTCAD_EXPORT QgSelectBoxFilter: public QgSelectFilter {
	Q_OBJECT
	Q_DISABLE_COPY_MOVE(QgSelectBoxFilter)


public:
	QgSelectBoxFilter() = default;
	bool eventFilter(QObject *, QEvent *e) override;

private:
	bool applySemanticInput(BObolInputAction action,
		const BObolInputEvent *event) override;
	fastf_t px = -FLT_MAX;
	fastf_t py = -FLT_MAX;
	bool active = false;
};

class QTCAD_EXPORT QgSelectRayFilter: public QgSelectFilter {
	Q_OBJECT
	Q_DISABLE_COPY_MOVE(QgSelectRayFilter)


public:
	QgSelectRayFilter() = default;
	bool eventFilter(QObject *, QEvent *e) override;

	struct db_i *dbip = nullptr;

    protected:
	bool applySemanticInput(BObolInputAction action,
		const BObolInputEvent *event) override;
};

#endif /* QGSELECTFILTER_H */

// Local Variables:
// tab-width: 8
// mode: C++
// c-basic-offset: 4
// indent-tabs-mode: t
// c-file-style: "stroustrup"
// End:
// ex: shiftwidth=4 tabstop=8
