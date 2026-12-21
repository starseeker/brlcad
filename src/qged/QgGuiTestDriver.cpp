/*                  Q G G U I T E S T D R I V E R . C P P
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 *
 * This library is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public License
 * version 2.1 as published by the Free Software Foundation.
 */

#include "common.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iterator>
#include <memory>
#include <vector>

#include <QDir>
#include <QCoreApplication>
#include <QElapsedTimer>
#include <QEventLoop>
#include <QFile>
#include <QHash>
#include <QImage>
#include <QJsonArray>
#include <QJsonDocument>
#include <QMouseEvent>
#include <QOpenGLWidget>
#include <QPixmap>
#include <QSaveFile>
#include <QTimer>

#include <Inventor/actions/SoGetBoundingBoxAction.h>
#include <Inventor/SbViewVolume.h>
#include <Inventor/nodes/SoCamera.h>
#include <Inventor/tools/SbModernUtils.h>

#include "BObol/BEditManipulator.h"
#include "BObol/BDisplayEndpoint.h"
#include "BObol/BLineLayerOverlay.h"
#include "BObol/BLodService.h"
#include "BObol/BDatabaseSource.h"
#include "BObol/BInput.h"
#include "BObol/BMeshShape.h"
#include "BObol/BSourceRealization.h"
#include "BObol/BViewController.h"
#include "BObol/BViewLod.h"
#include "BObol/BViewStore.h"
#include "brlcad_version.h"
#include "bu/log.h"
#include "bu/str.h"
#include "bu/vls.h"
#include "ged/edit.h"
#include "qtcad/QgCanvasBase.h"
#include "qtcad/QgGL.h"
#include "qtcad/QgSW.h"
#include "qtcad/QgView.h"
#include "QgEdApp.h"
#include "QgEdMainWindow.h"
#include "QgGuiTestDriver.h"

static constexpr int qged_test_canvas_ready_timeout_milliseconds = 5000;
static constexpr int qged_test_event_pump_interval_milliseconds = 16;
static constexpr qsizetype qged_test_control_trace_record_limit = 32768;

static std::vector<BObolViewController *>
qged_test_all_controllers(QgEdApp &app)
{
    std::vector<BObolViewController *> controllers;
    if (!app.w)
	return controllers;

    const QList<QgView *> views = app.w->findChildren<QgView *>();
    for (QgView *view : views) {
	BObolViewController *controller =
	    view ? view->obolViewController() : nullptr;
	if (controller &&
	    std::find(controllers.begin(), controllers.end(), controller) ==
		controllers.end())
	    controllers.push_back(controller);
    }
    QgView *current = app.w->CurrentDisplay();
    BObolViewController *controller =
	current ? current->obolViewController() : nullptr;
    if (controller &&
	std::find(controllers.begin(), controllers.end(), controller) ==
	    controllers.end())
	controllers.push_back(controller);
    return controllers;
}

/* Resolve a retained Obol edit handle to the exact input pixels used by the
 * active endpoint, then feed ordinary pointer events through that endpoint.
 * This avoids backend-, font-, and device-pixel-ratio-specific coordinates in
 * GUI scripts while still exercising the same input layer as real Qt mouse
 * events. */
static bool
qged_test_drag_obol_edit_handle(QgEdApp &app,
	const QJsonObject &arguments, QString *error)
{
    QgView *view = app.w ? app.w->CurrentDisplay() : nullptr;
    BObolViewController *controller = view ? view->obolViewController() :
	nullptr;
    bobol_display_endpoint_t *endpoint = view ? view->displayEndpoint() :
	nullptr;
    if (!controller || !endpoint) {
	if (error)
	    *error = QStringLiteral("no active Obol endpoint for edit drag");
	return false;
    }
    const QString featureName = arguments.value(
	QStringLiteral("feature")).toString(QStringLiteral(
	    "_ell_edit_manipulator"));
    const BObolFeatureHandle feature = controller->features().find(
	featureName.toUtf8().constData(), BOBOL_FEATURE_SCOPE_LOCAL);
    SoNode *rawNode = feature.isValid() ?
	controller->features().node(feature) : nullptr;
    if (!rawNode ||
	!rawNode->isOfType(SoBRLEditManipulator::getClassTypeId())) {
	if (error)
	    *error = QStringLiteral("Obol edit feature is unavailable: %1")
		.arg(featureName);
	return false;
    }
    SoBRLEditManipulator *node =
	static_cast<SoBRLEditManipulator *>(rawNode);
    const QString handleName = arguments.value(
	QStringLiteral("handle")).toString().toLower();
    SoBRLEditManipulator::Handle handle =
	SoBRLEditManipulator::HANDLE_NONE;
    if (handleName == QLatin1String("a"))
	handle = SoBRLEditManipulator::HANDLE_AXIS_A;
    else if (handleName == QLatin1String("b"))
	handle = SoBRLEditManipulator::HANDLE_AXIS_B;
    else if (handleName == QLatin1String("c"))
	handle = SoBRLEditManipulator::HANDLE_AXIS_C;
    if (handle == SoBRLEditManipulator::HANDLE_NONE) {
	if (error)
	    *error = QStringLiteral("unknown Obol edit handle: %1")
		.arg(handleName);
	return false;
    }
    const SbVec2s viewport = controller->getViewportRegion().
	getViewportSizePixels();
    const int width = static_cast<int>(viewport[0]);
    const int height = static_cast<int>(viewport[1]);
    SoCamera *camera = controller->getCamera();
    const float factor = static_cast<float>(arguments.value(
	QStringLiteral("factor")).toDouble(1.25));
    int startX = 0;
    int startY = 0;
    int endX = 0;
    int endY = 0;
    if (!camera || !node->screenPosition(handle, 1.0f, width, height,
	    camera, startX, startY) ||
	!node->screenPosition(handle, factor, width, height, camera,
	    endX, endY)) {
	if (error)
	    *error = QStringLiteral("unable to project the Obol edit handle");
	return false;
    }

    BObolInputEvent press;
    press.type = BOBOL_INPUT_POINTER_PRESS;
    press.x = startX;
    press.y = startY;
    press.button = 0;
    press.buttons = 1u;
    BObolInputEvent motion;
    motion.type = BOBOL_INPUT_POINTER_MOTION;
    motion.x = endX;
    motion.y = endY;
    motion.dx = endX - startX;
    motion.dy = endY - startY;
    motion.button = 0;
    motion.buttons = 1u;
    BObolInputEvent release;
    release.type = BOBOL_INPUT_POINTER_RELEASE;
    release.x = endX;
    release.y = endY;
    release.button = 0;
    release.buttons = 0;
    const int pressResult = bobol_display_endpoint_input_dispatch(endpoint,
	&press);
    const int motionResult = bobol_display_endpoint_input_dispatch(endpoint,
	&motion);
    const int releaseResult = bobol_display_endpoint_input_dispatch(endpoint,
	&release);
    if (pressResult == BOBOL_INPUT_RESULT_UNHANDLED ||
	motionResult == BOBOL_INPUT_RESULT_UNHANDLED ||
	releaseResult == BOBOL_INPUT_RESULT_UNHANDLED) {
	if (error)
	    *error = QStringLiteral(
		"Obol edit drag was not handled (%1/%2/%3)")
		.arg(pressResult).arg(motionResult).arg(releaseResult);
	return false;
    }
    return true;
}


static SoBRLIndexedEditManipulator::Domain
qged_test_indexed_domain(const QString &name)
{
    if (name.compare(QLatin1String("vertex"), Qt::CaseInsensitive) == 0)
	return SoBRLIndexedEditManipulator::DOMAIN_VERTEX;
    if (name.compare(QLatin1String("edge"), Qt::CaseInsensitive) == 0)
	return SoBRLIndexedEditManipulator::DOMAIN_EDGE;
    if (name.compare(QLatin1String("face"), Qt::CaseInsensitive) == 0)
	return SoBRLIndexedEditManipulator::DOMAIN_FACE;
    return SoBRLIndexedEditManipulator::DOMAIN_NONE;
}


/* Drag one feature from a retained indexed primitive manipulator. */
static bool
qged_test_drag_obol_indexed_edit_handle(QgEdApp &app,
	const QJsonObject &arguments, QString *error)
{
    QgView *view = app.w ? app.w->CurrentDisplay() : nullptr;
    BObolViewController *controller = view ? view->obolViewController() :
	nullptr;
    bobol_display_endpoint_t *endpoint = view ? view->displayEndpoint() :
	nullptr;
    if (!controller || !endpoint || !controller->getCamera()) {
	if (error)
	    *error = QStringLiteral(
		"no active Obol endpoint for indexed edit drag");
	return false;
    }
    const QString featureName = arguments.value(
	QStringLiteral("feature")).toString(QStringLiteral(
	    "_arb_edit_manipulator"));
    const BObolFeatureHandle feature = controller->features().find(
	featureName.toUtf8().constData(), BOBOL_FEATURE_SCOPE_LOCAL);
    SoNode *rawNode = feature.isValid() ?
	controller->features().node(feature) : nullptr;
    if (!rawNode ||
	!rawNode->isOfType(SoBRLIndexedEditManipulator::getClassTypeId())) {
	if (error)
	    *error = QStringLiteral(
		"Obol indexed edit feature is unavailable: %1")
		.arg(featureName);
	return false;
    }
    SoBRLIndexedEditManipulator *node =
	static_cast<SoBRLIndexedEditManipulator *>(rawNode);
    const SoBRLIndexedEditManipulator::Domain domain =
	qged_test_indexed_domain(arguments.value(
	    QStringLiteral("domain")).toString());
    const int index = arguments.value(QStringLiteral("index")).toInt(-1);
    const QJsonArray target = arguments.value(
	QStringLiteral("target_point")).toArray();
    if (domain == SoBRLIndexedEditManipulator::DOMAIN_NONE || index < 0 ||
	target.size() != 3) {
	if (error)
	    *error = QStringLiteral(
		"indexed edit drag requires domain, index, and target_point");
	return false;
    }
    const SbVec2s viewport = controller->getViewportRegion().
	getViewportSizePixels();
    const int width = static_cast<int>(viewport[0]);
    const int height = static_cast<int>(viewport[1]);
    int startX = 0;
    int startY = 0;
    if (!node->screenPosition(domain, index, width, height,
	    controller->getCamera(), startX, startY)) {
	if (error)
	    *error = QStringLiteral("unable to project indexed edit handle");
	return false;
    }
    const SbVec3f targetPoint(
	static_cast<float>(target.at(0).toDouble()),
	static_cast<float>(target.at(1).toDouble()),
	static_cast<float>(target.at(2).toDouble()));
    const SbViewVolume volume = controller->getCamera()->getViewVolume(
	static_cast<float>(width) / static_cast<float>(height));
    SbVec3f targetScreen;
    volume.projectToScreen(targetPoint, targetScreen);
    const int endX = static_cast<int>(std::lround(targetScreen[0] * width));
    const int endY = static_cast<int>(std::lround(
	(1.0f - targetScreen[1]) * height));

    BObolInputEvent press;
    press.type = BOBOL_INPUT_POINTER_PRESS;
    press.x = startX;
    press.y = startY;
    press.button = 0;
    press.buttons = 1u;
    BObolInputEvent motion;
    motion.type = BOBOL_INPUT_POINTER_MOTION;
    motion.x = endX;
    motion.y = endY;
    motion.dx = endX - startX;
    motion.dy = endY - startY;
    motion.button = 0;
    motion.buttons = 1u;
    BObolInputEvent release;
    release.type = BOBOL_INPUT_POINTER_RELEASE;
    release.x = endX;
    release.y = endY;
    release.button = 0;
    release.buttons = 0;
    const int pressResult = bobol_display_endpoint_input_dispatch(endpoint,
	&press);
    const int motionResult = bobol_display_endpoint_input_dispatch(endpoint,
	&motion);
    const int releaseResult = bobol_display_endpoint_input_dispatch(endpoint,
	&release);
    if (pressResult == BOBOL_INPUT_RESULT_UNHANDLED ||
	motionResult == BOBOL_INPUT_RESULT_UNHANDLED ||
	releaseResult == BOBOL_INPUT_RESULT_UNHANDLED) {
	if (error)
	    *error = QStringLiteral(
		"indexed edit drag was not handled (%1/%2/%3)")
		.arg(pressResult).arg(motionResult).arg(releaseResult);
	return false;
    }
    return true;
}

/* Pick and drag a retained edit mesh through ordinary Qt mouse events.  The
 * coordinates are derived from the live camera and retained points so the
 * test is independent of backend, widget size, and device pixel ratio. */
static bool
qged_test_drag_obol_mesh_vertex(QgEdApp &app,
	const QJsonObject &arguments, QString *error)
{
    struct SurfaceSnapshot {
	BObolViewController *controller;
	BObolFeatureHandle feature;
	SbModernUtils::SoNodeRef node;
	SoBRLMeshShape *geometry;
    };

    QgView *view = app.w ? app.w->CurrentDisplay() : nullptr;
    BObolViewController *controller = view ? view->obolViewController() :
	nullptr;
    QgCanvasBase *canvas = view ? view->canvasBase() : nullptr;
    QWidget *widget = canvas ? canvas->canvasWidget() : nullptr;
    if (!controller || !widget || !controller->getCamera()) {
	if (error)
	    *error = QStringLiteral("no active Obol canvas for mesh edit drag");
	return false;
    }

    const QString featureName = arguments.value(
	QStringLiteral("feature")).toString(QStringLiteral(
	    "_bot_edit_surface"));
    const BObolFeatureHandle feature = controller->features().find(
	featureName.toUtf8().constData(), BOBOL_FEATURE_SCOPE_LOCAL);
    SoNode *rawNode = feature.isValid() ?
	controller->features().node(feature) : nullptr;
    if (!rawNode || !rawNode->isOfType(SoBRLMeshShape::getClassTypeId())) {
	if (error)
	    *error = QStringLiteral("Obol edit mesh is unavailable: %1")
		.arg(featureName);
	return false;
    }
    SoBRLMeshShape *mesh = static_cast<SoBRLMeshShape *>(rawNode);
    SoBRLMeshShape *geometry = mesh->getGeometrySource();
    std::vector<SurfaceSnapshot> surfaceSnapshots;
    if (arguments.value(QStringLiteral("require_surface_successor")).toBool()) {
	const std::vector<BObolViewController *> controllers =
	    qged_test_all_controllers(app);
	surfaceSnapshots.reserve(controllers.size());
	for (BObolViewController *candidateController : controllers) {
	    const BObolFeatureHandle candidateFeature =
		candidateController->features().find(
		    featureName.toUtf8().constData(),
		    BOBOL_FEATURE_SCOPE_LOCAL);
	    SoNode *candidateNode = candidateFeature.isValid() ?
		candidateController->features().node(candidateFeature) : nullptr;
	    if (!candidateNode || !candidateNode->isOfType(
		    SoBRLMeshShape::getClassTypeId())) {
		if (error)
		    *error = QStringLiteral(
			"Obol edit mesh is unavailable in one view: %1")
			.arg(featureName);
		return false;
	    }
	    auto *candidateMesh = static_cast<SoBRLMeshShape *>(candidateNode);
	    surfaceSnapshots.push_back({candidateController, candidateFeature,
		SbModernUtils::SoNodeRef(candidateNode),
		candidateMesh->getSharedGeometrySource()});
	}
    }
    const int vertex = arguments.value(QStringLiteral("vertex")).toInt(-1);
    const QJsonArray targetArray = arguments.value(
	QStringLiteral("target_point")).toArray();

    if (!geometry || vertex < 0 || vertex >= geometry->point.getNum() ||
	targetArray.size() != 3) {
	if (error)
	    *error = QStringLiteral(
		"drag_obol_mesh_vertex requires a valid vertex and target_point");
	return false;
    }

    int faceVertices[3] = {-1, -1, -1};
    for (int i = 0; i + 2 < geometry->coordIndex.getNum(); i += 3) {
	const int a = geometry->coordIndex[i];
	const int b = geometry->coordIndex[i + 1];
	const int c = geometry->coordIndex[i + 2];
	if (a == vertex || b == vertex || c == vertex) {
	    faceVertices[0] = a;
	    faceVertices[1] = b;
	    faceVertices[2] = c;
	    break;
	}
    }
    if (faceVertices[0] < 0) {
	if (error)
	    *error = QStringLiteral("edit mesh vertex is not part of a face");
	return false;
    }

    const SbVec3f vertexPoint = geometry->point[vertex];
    SbVec3f centroid(0.0f, 0.0f, 0.0f);
    for (int i = 0; i < 3; i++) {
	if (faceVertices[i] < 0 ||
	    faceVertices[i] >= geometry->point.getNum()) {
	    if (error)
		*error = QStringLiteral("edit mesh has an invalid face index");
	    return false;
	}
	centroid += geometry->point[faceVertices[i]];
    }
    centroid /= 3.0f;
    /* Stay just inside the triangle so the face pick is robust, but remain
     * closest to the requested vertex for the edit adapter's vertex choice. */
    const SbVec3f pressPoint = vertexPoint * 0.9f + centroid * 0.1f;
    const SbVec3f targetPoint(
	static_cast<float>(targetArray.at(0).toDouble()),
	static_cast<float>(targetArray.at(1).toDouble()),
	static_cast<float>(targetArray.at(2).toDouble()));
    const SbVec3f releasePoint = pressPoint + targetPoint - vertexPoint;

    const SbVec2s viewport = controller->getViewportRegion().
	getViewportSizePixels();
    const int width = static_cast<int>(viewport[0]);
    const int height = static_cast<int>(viewport[1]);
    if (width <= 0 || height <= 0) {
	if (error)
	    *error = QStringLiteral("edit mesh viewport is empty");
	return false;
    }
    const SbViewVolume volume = controller->getCamera()->getViewVolume(
	static_cast<float>(width) / static_cast<float>(height));
    const auto project = [&](const SbVec3f &point, int &x, int &y) {
	SbVec3f screen;
	volume.projectToScreen(point, screen);
	if (!std::isfinite(screen[0]) || !std::isfinite(screen[1]))
	    return false;
	x = static_cast<int>(std::lround(screen[0] * width));
	y = static_cast<int>(std::lround((1.0f - screen[1]) * height));
	return true;
    };
    int startX = 0, startY = 0, endX = 0, endY = 0;
    if (!project(pressPoint, startX, startY) ||
	!project(releasePoint, endX, endY)) {
	if (error)
	    *error = QStringLiteral("unable to project edit mesh drag");
	return false;
    }

#if QT_VERSION < QT_VERSION_CHECK(6, 0, 0)
    QMouseEvent press(QEvent::MouseButtonPress, QPoint(startX, startY),
	Qt::LeftButton, Qt::LeftButton, Qt::NoModifier);
    QMouseEvent motion(QEvent::MouseMove, QPoint(endX, endY),
	Qt::NoButton, Qt::LeftButton, Qt::NoModifier);
    QMouseEvent release(QEvent::MouseButtonRelease, QPoint(endX, endY),
	Qt::LeftButton, Qt::NoButton, Qt::NoModifier);
#else
    QMouseEvent press(QEvent::MouseButtonPress, QPointF(startX, startY),
	QPointF(startX, startY), Qt::LeftButton, Qt::LeftButton,
	Qt::NoModifier);
    QMouseEvent motion(QEvent::MouseMove, QPointF(endX, endY),
	QPointF(endX, endY), Qt::NoButton, Qt::LeftButton,
	Qt::NoModifier);
    QMouseEvent release(QEvent::MouseButtonRelease, QPointF(endX, endY),
	QPointF(endX, endY), Qt::LeftButton, Qt::NoButton,
	Qt::NoModifier);
#endif
    const bool pressed = QCoreApplication::sendEvent(widget, &press);
    const bool moved = QCoreApplication::sendEvent(widget, &motion);
    const bool released = QCoreApplication::sendEvent(widget, &release);
    if (!pressed || !moved || !released) {
	if (error)
	    *error = QStringLiteral(
		"edit mesh drag was not consumed (%1/%2/%3)")
		.arg(pressed).arg(moved).arg(released);
	return false;
    }
    for (size_t i = 0; i < surfaceSnapshots.size(); ++i) {
	const SurfaceSnapshot &before = surfaceSnapshots[i];
	const BObolFeatureHandle afterFeature =
	    before.controller->features().find(
		featureName.toUtf8().constData(),
		BOBOL_FEATURE_SCOPE_LOCAL);
	SoNode *afterNode = afterFeature.isValid() ?
	    before.controller->features().node(afterFeature) : nullptr;
	if (!afterNode || !afterNode->isOfType(
		SoBRLMeshShape::getClassTypeId()) ||
	    afterFeature.id != before.feature.id ||
	    afterFeature.revision <= before.feature.revision ||
	    afterNode == before.node.get() ||
	    static_cast<SoBRLMeshShape *>(afterNode)->getSharedGeometrySource() !=
		before.geometry) {
	    if (error)
		*error = QStringLiteral(
		    "Obol edit mesh in view %1 did not publish a new surface wrapper over the retained shared geometry (feature %2/%3 -> %4/%5, node %6 -> %7, geometry %8 -> %9)")
		    .arg(i)
		    .arg(static_cast<qulonglong>(before.feature.id))
		    .arg(static_cast<qulonglong>(before.feature.revision))
		    .arg(static_cast<qulonglong>(afterFeature.id))
		    .arg(static_cast<qulonglong>(afterFeature.revision))
		    .arg(reinterpret_cast<quintptr>(before.node.get()), 0, 16)
		    .arg(reinterpret_cast<quintptr>(afterNode), 0, 16)
		    .arg(reinterpret_cast<quintptr>(before.geometry), 0, 16)
		    .arg(reinterpret_cast<quintptr>(afterNode ?
			static_cast<SoBRLMeshShape *>(afterNode)->
			getSharedGeometrySource() : nullptr), 0, 16);
	    return false;
	}
    }
    return true;
}

/* Verify the retained scene representation itself.  CLI and Qt assertions can
 * agree while a stale manipulator remains on screen, so this is a distinct
 * cross-frontend synchronization gate rather than another database query. */
static bool
qged_test_assert_obol_edit_handle(QgEdApp &app,
	const QJsonObject &arguments, QString *error)
{
    std::vector<BObolViewController *> controllers;
    if (arguments.value(QStringLiteral("all_views")).toBool())
	controllers = qged_test_all_controllers(app);
    else {
	QgView *view = app.w ? app.w->CurrentDisplay() : nullptr;
	BObolViewController *controller = view ? view->obolViewController() :
	    nullptr;
	if (controller)
	    controllers.push_back(controller);
    }
    if (controllers.empty()) {
	if (error)
	    *error = QStringLiteral("no Obol controller for edit assertion");
	return false;
    }

    const QString featureName = arguments.value(
	QStringLiteral("feature")).toString(QStringLiteral(
	    "_ell_edit_manipulator"));
    SoBRLEditManipulator::Handle handle = SoBRLEditManipulator::HANDLE_NONE;
    const QString handleName = arguments.value(
	QStringLiteral("handle")).toString().toLower();
    if (handleName == QLatin1String("a"))
	handle = SoBRLEditManipulator::HANDLE_AXIS_A;
    else if (handleName == QLatin1String("b"))
	handle = SoBRLEditManipulator::HANDLE_AXIS_B;
    else if (handleName == QLatin1String("c"))
	handle = SoBRLEditManipulator::HANDLE_AXIS_C;
    if (handle == SoBRLEditManipulator::HANDLE_NONE ||
	!arguments.contains(QStringLiteral("length"))) {
	if (error)
	    *error = QStringLiteral(
		"assert_obol_edit_handle requires handle and length");
	return false;
    }

    const double expected = arguments.value(QStringLiteral("length")).toDouble();
    const double tolerance = arguments.value(
	QStringLiteral("tolerance")).toDouble(1.0e-6);
    const uint64_t minimumFeatureRevision = static_cast<uint64_t>(std::max(0,
	arguments.value(QStringLiteral("feature_revision_min")).toInt()));
    for (size_t ci = 0; ci < controllers.size(); ++ci) {
	BObolViewController *controller = controllers[ci];
	const BObolFeatureHandle feature = controller->features().find(
	    featureName.toUtf8().constData(), BOBOL_FEATURE_SCOPE_LOCAL);
	if (feature.revision < minimumFeatureRevision) {
	    if (error)
		*error = QStringLiteral(
		    "Obol edit feature revision in view %1 is %2, expected at least %3")
		    .arg(ci).arg(static_cast<qulonglong>(feature.revision))
		    .arg(static_cast<qulonglong>(minimumFeatureRevision));
	    return false;
	}
	SoNode *rawNode = feature.isValid() ?
	    controller->features().node(feature) : nullptr;
	if (!rawNode ||
	    !rawNode->isOfType(SoBRLEditManipulator::getClassTypeId())) {
	    if (error)
		*error = QStringLiteral(
		    "Obol edit feature is unavailable in view %1: %2")
		    .arg(ci).arg(featureName);
	    return false;
	}
	SoBRLEditManipulator *node =
	    static_cast<SoBRLEditManipulator *>(rawNode);
	const SbVec3f axis = node->axis(handle);
	const double actual = std::sqrt(static_cast<double>(axis.dot(axis)));
	if (!std::isfinite(actual) ||
	    std::fabs(actual - expected) > tolerance) {
	    if (error)
		*error = QStringLiteral(
		    "Obol handle %1 in view %2 is %3, expected %4 +/- %5")
		    .arg(handleName).arg(ci).arg(actual, 0, 'g', 17)
		    .arg(expected, 0, 'g', 17).arg(tolerance, 0, 'g', 17);
	    return false;
	}
	if (arguments.contains(QStringLiteral("revision"))) {
	    const uint32_t expectedRevision = static_cast<uint32_t>(
		arguments.value(QStringLiteral("revision")).toInt());
	    const uint32_t actualRevision = node->sessionRevision.getValue();
	    if (actualRevision != expectedRevision) {
		if (error)
		    *error = QStringLiteral(
			"Obol edit revision in view %1 is %2, expected %3")
			.arg(ci).arg(actualRevision).arg(expectedRevision);
		return false;
	    }
	}
    }
    return true;
}


static bool
qged_test_assert_obol_indexed_edit_handle(QgEdApp &app,
	const QJsonObject &arguments, QString *error)
{
    std::vector<BObolViewController *> controllers;
    if (arguments.value(QStringLiteral("all_views")).toBool())
	controllers = qged_test_all_controllers(app);
    else {
	QgView *view = app.w ? app.w->CurrentDisplay() : nullptr;
	BObolViewController *controller = view ?
	    view->obolViewController() : nullptr;
	if (controller)
	    controllers.push_back(controller);
    }
    const QString featureName = arguments.value(
	QStringLiteral("feature")).toString(QStringLiteral(
	    "_arb_edit_manipulator"));
    const SoBRLIndexedEditManipulator::Domain domain =
	qged_test_indexed_domain(arguments.value(
	    QStringLiteral("domain")).toString());
    const int index = arguments.value(QStringLiteral("index")).toInt(-1);
    const QJsonArray expectedPosition = arguments.value(
	QStringLiteral("position")).toArray();
    const double tolerance = arguments.value(
	QStringLiteral("tolerance")).toDouble(1.0e-6);
    const uint64_t minimumFeatureRevision = static_cast<uint64_t>(std::max(0,
	arguments.value(QStringLiteral("feature_revision_min")).toInt()));
    if (controllers.empty() ||
	domain == SoBRLIndexedEditManipulator::DOMAIN_NONE || index < 0) {
	if (error)
	    *error = QStringLiteral(
		"indexed edit assertion requires controller, domain, and index");
	return false;
    }
    for (size_t ci = 0; ci < controllers.size(); ci++) {
	BObolViewController *controller = controllers[ci];
	const BObolFeatureHandle feature = controller->features().find(
	    featureName.toUtf8().constData(), BOBOL_FEATURE_SCOPE_LOCAL);
	if (feature.revision < minimumFeatureRevision) {
	    if (error)
		*error = QStringLiteral(
		    "indexed edit feature revision in view %1 is %2, expected at least %3")
		    .arg(ci).arg(static_cast<qulonglong>(feature.revision))
		    .arg(static_cast<qulonglong>(minimumFeatureRevision));
	    return false;
	}
	SoNode *rawNode = feature.isValid() ?
	    controller->features().node(feature) : nullptr;
	if (!rawNode || !rawNode->isOfType(
		SoBRLIndexedEditManipulator::getClassTypeId())) {
	    if (error)
		*error = QStringLiteral(
		    "indexed edit feature unavailable in view %1: %2")
		    .arg(ci).arg(featureName);
	    return false;
	}
	SoBRLIndexedEditManipulator *node =
	    static_cast<SoBRLIndexedEditManipulator *>(rawNode);
	if (node->selectionDomain.getValue() != static_cast<int>(domain) ||
	    node->selectedIndex.getValue() != index) {
	    if (error)
		*error = QStringLiteral(
		    "indexed selection in view %1 is domain %2 index %3")
		    .arg(ci).arg(node->selectionDomain.getValue())
		    .arg(node->selectedIndex.getValue());
	    return false;
	}
	if (expectedPosition.size() == 3) {
	    SbVec3f actual;
	    if (!node->featurePosition(domain, index, actual)) {
		if (error)
		    *error = QStringLiteral(
			"unable to read indexed feature position in view %1")
			.arg(ci);
		return false;
	    }
	    for (int axis = 0; axis < 3; axis++) {
		const double expected = expectedPosition.at(axis).toDouble();
		if (std::fabs(static_cast<double>(actual[axis]) - expected) >
		    tolerance) {
		    if (error)
			*error = QStringLiteral(
			    "indexed feature position in view %1 axis %2 is %3, expected %4")
			    .arg(ci).arg(axis).arg(actual[axis], 0, 'g', 17)
			    .arg(expected, 0, 'g', 17);
		    return false;
		}
	    }
	}
    }
    return true;
}

static bool
qged_test_assert_obol_feature_controller(BObolViewController *controller,
	const QJsonObject &arguments, const QString &featureName,
	size_t viewIndex, QString *error)
{
    const BObolFeatureHandle feature = controller->features().find(
	featureName.toUtf8().constData(), BOBOL_FEATURE_SCOPE_ALL);
    const bool expected = arguments.value(
	QStringLiteral("exists")).toBool(true);
    if (feature.isValid() != expected) {
	if (error)
	    *error = QStringLiteral(
		"Obol feature %1 in view %2 is %3, expected %4")
		.arg(featureName).arg(viewIndex)
		.arg(feature.isValid() ? QStringLiteral("present") :
		    QStringLiteral("absent"))
		.arg(expected ? QStringLiteral("present") :
		    QStringLiteral("absent"));
	return false;
    }
    if (!feature.isValid() ||
	(!arguments.contains(QStringLiteral("visible")) &&
	 !arguments.contains(QStringLiteral("bounds_size")) &&
	 !arguments.contains(QStringLiteral("selected_primitives"))))
	return true;

    if (arguments.contains(QStringLiteral("visible"))) {
	BObolFeatureStyle style;
	if (!controller->features().style(feature, style)) {
	    if (error)
		*error = QStringLiteral(
		    "unable to read Obol feature style in view %1: %2")
		    .arg(viewIndex).arg(featureName);
	    return false;
	}
	const bool actualVisible = !style.hasVisible || style.visible;
	const bool expectedVisible = arguments.value(
	    QStringLiteral("visible")).toBool();
	if (actualVisible != expectedVisible) {
	    if (error)
		*error = QStringLiteral(
		    "Obol feature %1 visibility in view %2 is %3, expected %4")
		    .arg(featureName).arg(viewIndex).arg(actualVisible)
		    .arg(expectedVisible);
	    return false;
	}
    }

    if (arguments.contains(QStringLiteral("bounds_size"))) {
	const QJsonArray expectedArray = arguments.value(
	    QStringLiteral("bounds_size")).toArray();
	SoNode *node = controller->features().node(feature);
	if (!node || expectedArray.size() != 3) {
	    if (error)
		*error = QStringLiteral(
		    "assert_obol_feature bounds_size requires three values and a node");
	    return false;
	}
	SoGetBoundingBoxAction boundsAction(controller->getViewportRegion());
	boundsAction.apply(node);
	const SbBox3f bounds = boundsAction.getBoundingBox();
	if (bounds.isEmpty()) {
	    if (error)
		*error = QStringLiteral(
		    "Obol feature %1 has empty bounds in view %2")
		    .arg(featureName).arg(viewIndex);
	    return false;
	}
	float minX = 0.0f, minY = 0.0f, minZ = 0.0f;
	float maxX = 0.0f, maxY = 0.0f, maxZ = 0.0f;
	bounds.getBounds(minX, minY, minZ, maxX, maxY, maxZ);
	const double actual[3] = {
	    static_cast<double>(maxX - minX),
	    static_cast<double>(maxY - minY),
	    static_cast<double>(maxZ - minZ)
	};
	const double tolerance = arguments.value(
	    QStringLiteral("tolerance")).toDouble(1.0e-5);
	for (int axis = 0; axis < 3; ++axis) {
	    const double expectedSize = expectedArray.at(axis).toDouble();
	    if (!std::isfinite(actual[axis]) ||
		std::fabs(actual[axis] - expectedSize) > tolerance) {
		if (error)
		    *error = QStringLiteral(
			"Obol feature %1 bounds size[%2] in view %3 is %4, expected %5 +/- %6")
			.arg(featureName).arg(axis).arg(viewIndex)
			.arg(actual[axis], 0, 'g', 17)
			.arg(expectedSize, 0, 'g', 17)
			.arg(tolerance, 0, 'g', 17);
		return false;
	    }
	}
    }
    if (arguments.contains(QStringLiteral("selected_primitives"))) {
	const QJsonArray expectedArray = arguments.value(
	    QStringLiteral("selected_primitives")).toArray();
	std::vector<int32_t> actual;
	if (!controller->features().selectedPrimitives(feature, actual) ||
	    actual.size() != static_cast<size_t>(expectedArray.size())) {
	    if (error)
		*error = QStringLiteral(
		    "Obol feature %1 selected primitive count mismatch in view %2")
		    .arg(featureName).arg(viewIndex);
	    return false;
	}
	for (int i = 0; i < expectedArray.size(); i++) {
	    if (actual[static_cast<size_t>(i)] != expectedArray.at(i).toInt()) {
		if (error)
		    *error = QStringLiteral(
			"Obol feature %1 selected primitive[%2] in view %3 is %4, expected %5")
			.arg(featureName).arg(i).arg(viewIndex)
			.arg(actual[static_cast<size_t>(i)])
			.arg(expectedArray.at(i).toInt());
		return false;
	    }
	}
    }
    return true;
}

static bool
qged_test_assert_obol_feature(QgEdApp &app,
	const QJsonObject &arguments, QString *error)
{
    std::vector<BObolViewController *> controllers;
    if (arguments.value(QStringLiteral("all_views")).toBool())
	controllers = qged_test_all_controllers(app);
    else {
	QgView *view = app.w ? app.w->CurrentDisplay() : nullptr;
	BObolViewController *controller = view ? view->obolViewController() :
	    nullptr;
	if (controller)
	    controllers.push_back(controller);
    }
    const QString featureName = arguments.value(
	QStringLiteral("feature")).toString();
    if (controllers.empty() || featureName.isEmpty()) {
	if (error)
	    *error = QStringLiteral(
		"assert_obol_feature requires a view and feature name");
	return false;
    }

    for (size_t ci = 0; ci < controllers.size(); ++ci) {
	if (!qged_test_assert_obol_feature_controller(controllers[ci],
		arguments, featureName, ci, error))
	    return false;
    }
    if (arguments.value(QStringLiteral("shared_geometry")).toBool()) {
	SoBRLMeshShape *shared = nullptr;
	for (size_t ci = 0; ci < controllers.size(); ++ci) {
	    BObolViewController *controller = controllers[ci];
	    const BObolFeatureHandle feature = controller->features().find(
		featureName.toUtf8().constData(), BOBOL_FEATURE_SCOPE_ALL);
	    SoNode *rawNode = feature.isValid() ?
		controller->features().node(feature) : nullptr;
	    if (!rawNode ||
		!rawNode->isOfType(SoBRLMeshShape::getClassTypeId())) {
		if (error)
		    *error = QStringLiteral(
			"Obol feature %1 in view %2 is not a mesh")
			.arg(featureName).arg(ci);
		return false;
	    }
	    SoBRLMeshShape *node = static_cast<SoBRLMeshShape *>(rawNode);
	    SoBRLMeshShape *geometry = node->getSharedGeometrySource();
	    if (!geometry || geometry == node || (shared && geometry != shared)) {
		if (error)
		    *error = QStringLiteral(
			"Obol feature %1 in view %2 does not use the common shared mesh")
			.arg(featureName).arg(ci);
		return false;
	    }
	    shared = geometry;
	}
    }
    return true;
}

static SoBRLLineLayerOverlay *
qged_test_find_line_layer_overlay(BObolViewController *controller,
	const QString &overlayId)
{
    SoNode *root = controller ? controller->getSceneRoot() : nullptr;
    if (!root || !root->isOfType(SoGroup::getClassTypeId()))
	return nullptr;

    SoGroup *group = static_cast<SoGroup *>(root);
    const QByteArray id = overlayId.toUtf8();
    for (int i = 0; i < group->getNumChildren(); ++i) {
	SoNode *node = group->getChild(i);
	if (!node ||
	    !node->isOfType(SoBRLLineLayerOverlay::getClassTypeId()))
	    continue;
	SoBRLLineLayerOverlay *overlay =
	    static_cast<SoBRLLineLayerOverlay *>(node);
	if (bu_strcmp(overlay->overlayId.getValue().getString(),
		id.constData()) == 0)
	    return overlay;
    }
    return nullptr;
}

static bool
qged_test_assert_obol_line_layer_overlay(QgEdApp &app,
	const QJsonObject &arguments, QString *error)
{
    std::vector<BObolViewController *> controllers;
    if (arguments.value(QStringLiteral("all_views")).toBool())
	controllers = qged_test_all_controllers(app);
    else {
	QgView *view = app.w ? app.w->CurrentDisplay() : nullptr;
	BObolViewController *controller = view ?
	    view->obolViewController() : nullptr;
	if (controller)
	    controllers.push_back(controller);
    }

    const QString overlayId = arguments.value(
	QStringLiteral("overlay_id")).toString();
    if (controllers.empty() || overlayId.isEmpty()) {
	if (error)
	    *error = QStringLiteral(
		"assert_obol_line_layer_overlay requires a view and overlay_id");
	return false;
    }

    const bool expected = arguments.value(
	QStringLiteral("exists")).toBool(true);
    for (size_t i = 0; i < controllers.size(); ++i) {
	SoBRLLineLayerOverlay *overlay = qged_test_find_line_layer_overlay(
	    controllers[i], overlayId);
	if ((overlay != nullptr) != expected) {
	    if (error)
		*error = QStringLiteral(
		    "Obol line overlay %1 in view %2 is %3, expected %4")
		    .arg(overlayId).arg(i)
		    .arg(overlay ? QStringLiteral("present") :
			QStringLiteral("absent"))
		    .arg(expected ? QStringLiteral("present") :
			QStringLiteral("absent"));
	    return false;
	}
	if (overlay && arguments.contains(QStringLiteral("point_count")) &&
	    overlay->getPointCount() != static_cast<size_t>(
		arguments.value(QStringLiteral("point_count")).toInt())) {
	    if (error)
		*error = QStringLiteral(
		    "Obol line overlay %1 in view %2 has %3 points, expected %4")
		    .arg(overlayId).arg(i)
		    .arg(static_cast<qulonglong>(overlay->getPointCount()))
		    .arg(arguments.value(QStringLiteral("point_count")).toInt());
	    return false;
	}
    }
    return true;
}

static bool
qged_test_assert_image_delta(const QJsonObject &arguments, QString *error)
{
    const QString referencePath = arguments.value(
	QStringLiteral("reference")).toString();
    const QString candidatePath = arguments.value(
	QStringLiteral("candidate")).toString();
    if (referencePath.isEmpty() || candidatePath.isEmpty()) {
	if (error)
	    *error = QStringLiteral(
		"assert_image_delta requires reference and candidate paths");
	return false;
    }

    QImage reference(referencePath);
    QImage candidate(candidatePath);
    if (reference.isNull() || candidate.isNull() ||
	reference.size() != candidate.size()) {
	if (error)
	    *error = QStringLiteral(
		"assert_image_delta could not load equally sized images");
	return false;
    }

    reference = reference.convertToFormat(QImage::Format_RGBA8888);
    candidate = candidate.convertToFormat(QImage::Format_RGBA8888);
    const int channelTolerance = std::max(0, arguments.value(
	QStringLiteral("channel_tolerance")).toInt());
    static constexpr int colorChannelCount = 3;
    static constexpr int bytesPerPixel = 4;
    quint64 changedPixels = 0;
    for (int y = 0; y < reference.height(); ++y) {
	const uchar *referenceScanline = reference.constScanLine(y);
	const uchar *candidateScanline = candidate.constScanLine(y);
	for (int x = 0; x < reference.width(); ++x) {
	    bool changed = false;
	    const int offset = x * bytesPerPixel;
	    for (int channel = 0; channel < colorChannelCount; ++channel) {
		if (std::abs(static_cast<int>(referenceScanline[offset + channel]) -
			static_cast<int>(candidateScanline[offset + channel])) >
		    channelTolerance) {
		    changed = true;
		    break;
		}
	    }
	    if (changed)
		changedPixels++;
	}
    }

    const double minimumChangedPixels = arguments.value(
	QStringLiteral("min_changed_pixels")).toDouble(-1.0);
    const double maximumChangedPixels = arguments.value(
	QStringLiteral("max_changed_pixels")).toDouble(-1.0);
    if ((arguments.contains(QStringLiteral("min_changed_pixels")) &&
	(!std::isfinite(minimumChangedPixels) || minimumChangedPixels < 0.0)) ||
	(arguments.contains(QStringLiteral("max_changed_pixels")) &&
	(!std::isfinite(maximumChangedPixels) || maximumChangedPixels < 0.0))) {
	if (error)
	    *error = QStringLiteral(
		"assert_image_delta thresholds must be finite and non-negative");
	return false;
    }
    if (minimumChangedPixels >= 0.0 &&
	static_cast<double>(changedPixels) < minimumChangedPixels) {
	if (error)
	    *error = QStringLiteral(
		"assert_image_delta found %1 changed pixels, expected at least %2")
		.arg(changedPixels)
		.arg(minimumChangedPixels);
	return false;
    }
    if (maximumChangedPixels >= 0.0 &&
	static_cast<double>(changedPixels) > maximumChangedPixels) {
	if (error)
	    *error = QStringLiteral(
		"assert_image_delta found %1 changed pixels, expected at most %2")
		.arg(changedPixels)
		.arg(maximumChangedPixels);
	return false;
    }
    return true;
}


/* Resolve libged's authoritative edit-session preview without exposing its
 * generated feature name in GUI replay files.  The path is the public
 * identity of an edit transaction; owner/id are deliberately opaque and may
 * differ between runs. */
static bool
qged_test_assert_edit_session_preview(QgEdApp &app,
	const QJsonObject &arguments, QString *error)
{
    struct ged *gedp = app.mdl ? app.mdl->ged() : nullptr;
    const QString path = arguments.value(QStringLiteral("path")).toString();
    if (!gedp || path.isEmpty()) {
	if (error)
	    *error = QStringLiteral(
		"assert_edit_session_preview requires a GED context and path");
	return false;
    }

    const QByteArray pathBytes = path.toUtf8();
    size_t sessionCount = 0;
    if (ged_edit_sessions_get(gedp, pathBytes.constData(),
	    GED_EDIT_TARGET_OBJECT, nullptr, 0, &sessionCount) != GED_EDIT_OK ||
	sessionCount != 1) {
	if (error)
	    *error = QStringLiteral(
		"expected one active edit session for path %1, found %2")
		.arg(path)
		.arg(static_cast<qulonglong>(sessionCount));
	return false;
    }
    ged_edit_session_ref session = GED_EDIT_SESSION_REF_NULL;
    size_t returnedCount = 0;
    if (ged_edit_sessions_get(gedp, pathBytes.constData(),
	    GED_EDIT_TARGET_OBJECT, &session, 1, &returnedCount) != GED_EDIT_OK ||
	returnedCount != 1) {
	if (error)
	    *error = QStringLiteral("unable to resolve edit session for path: %1")
		.arg(path);
	return false;
    }
    const QString featureName = QString::asprintf(
	"_ged_edit_preview_%016llx_%016llx",
	static_cast<unsigned long long>(session.owner),
	static_cast<unsigned long long>(session.id));
    std::vector<BObolViewController *> controllers;
    if (arguments.value(QStringLiteral("all_views")).toBool())
	controllers = qged_test_all_controllers(app);
    else {
	QgView *view = app.w ? app.w->CurrentDisplay() : nullptr;
	BObolViewController *controller = view ? view->obolViewController() :
	    nullptr;
	if (controller)
	    controllers.push_back(controller);
    }
    if (controllers.empty()) {
	if (error)
	    *error = QStringLiteral("no Obol view for edit-session preview");
	return false;
    }
    for (size_t ci = 0; ci < controllers.size(); ++ci) {
	if (!qged_test_assert_obol_feature_controller(controllers[ci],
		arguments, featureName, ci, error))
	    return false;
    }
    return true;
}

/* A controller render request records renderer intent, but it is deliberately
 * not a Qt paint primitive.  In particular, a request made while another one
 * is already latched has no false-to-true callback edge with which to wake a
 * quiescent canvas.  Test presentation barriers need an actual endpoint frame,
 * so route the wake through the canvas abstraction without claiming a semantic
 * camera or scene change. */
static void
qged_test_present_controller_frame(QgEdApp &app,
	BObolViewController *controller)
{
    if (!app.w || app.w->isMinimized() || !app.w->isVisible() ||
	!controller)
	return;

    const auto present = [](QgCanvasBase *canvas) {
	if (!canvas)
	    return;
	canvas->present_frame();
	QWidget *widget = canvas->canvasWidget();
	if (!widget || !widget->isVisible())
	    return;
	/* QOpenGLWidget::repaint() may remain an asynchronous compositor
	 * request inside this test driver's nested event loop.  A framebuffer
	 * readback forces Qt to service the real paint path and therefore the
	 * controller's standing render latch.  Software widgets repaint
	 * synchronously without that GL-specific presentation barrier. */
	if (QOpenGLWidget *glWidget =
		qobject_cast<QOpenGLWidget *>(widget))
	    (void)glWidget->grabFramebuffer();
	else
	    widget->repaint();
    };

    /* A quad/switchable display may retain hidden QgView instances which
     * share the endpoint controller.  update() on such a widget is legally
     * ignored by Qt, so prefer the active display before considering the
     * child list. */
    QgView *current = app.w->CurrentDisplay();
    if (current && current->isVisible() &&
	current->obolViewController() == controller) {
	QgCanvasBase *canvas = current->canvasBase();
	if (canvas) {
	    present(canvas);
	    return;
	}
    }

    const QList<QgView *> views = app.w->findChildren<QgView *>();
    for (QgView *view : views) {
	if (!view || !view->isVisible() ||
	    view->obolViewController() != controller)
	    continue;
	QgCanvasBase *canvas = view->canvasBase();
	present(canvas);
	return;
    }
}

static bool
qged_test_controller_has_visible_canvas(QgEdApp &app,
	BObolViewController *controller)
{
    if (!app.w || app.w->isMinimized() || !app.w->isVisible() ||
	!controller)
	return false;

    QgView *current = app.w->CurrentDisplay();
    if (current && current->isVisible() &&
	current->obolViewController() == controller)
	return true;

    const QList<QgView *> views = app.w->findChildren<QgView *>();
    for (QgView *view : views) {
	if (view && view->isVisible() &&
	    view->obolViewController() == controller)
	    return true;
    }
    return false;
}

static bool
qged_write_test_report(const QString &fileName, const QJsonObject &report,
    QString *error)
{
    if (fileName.isEmpty())
	return true;
    QSaveFile file(fileName);
    if (!file.open(QIODevice::WriteOnly)) {
	if (error)
	    *error = file.errorString();
	return false;
    }
    const QByteArray data = QJsonDocument(report).toJson(
	QJsonDocument::Indented);
    if (file.write(data) != data.size() || !file.commit()) {
	if (error)
	    *error = file.errorString();
	return false;
    }
    return true;
}

static bool
qged_test_command_expect(QgEdApp &app, const QJsonObject &arguments,
    QHash<QString, QString> *captures, QString *actualOutput, QString *error)
{
    const QString command =
	arguments.value(QStringLiteral("command")).toString();
    if (command.isEmpty()) {
	if (error)
	    *error = QStringLiteral(
		"qged_command_expect requires a command argument");
	return false;
    }

    const QByteArray encoded = command.toLocal8Bit();
    std::vector<char> input(static_cast<size_t>(encoded.size()) + 1, '\0');
    if (!encoded.isEmpty())
	std::copy(encoded.constBegin(), encoded.constEnd(), input.begin());
    std::vector<char *> argv(input.size() + 1, nullptr);
    const int argc = static_cast<int>(bu_argv_from_string(
	argv.data(), input.size(), input.data()));
    if (argc <= 0) {
	if (error)
	    *error = QStringLiteral("qged_command_expect could not parse: %1")
		.arg(command);
	return false;
    }
    std::vector<const char *> commandArgv(static_cast<size_t>(argc), nullptr);
    for (int i = 0; i < argc; ++i)
	commandArgv[static_cast<size_t>(i)] = argv[static_cast<size_t>(i)];

    struct bu_vls result = BU_VLS_INIT_ZERO;
    const int ret = app.run_cmd(&result, argc,
	commandArgv.data());
    const QString output = QString::fromLocal8Bit(bu_vls_cstr(&result));
    bu_vls_free(&result);
    if (actualOutput)
	*actualOutput = output;
    if (ret & BRLCAD_ERROR) {
	if (error)
	    *error = QStringLiteral("qged command failed: %1 (%2)")
		.arg(command, output);
	return false;
    }

    const auto checkTerms = [&](const QString &key, bool wanted) {
	const QJsonValue value = arguments.value(key);
	QJsonArray terms;
	if (value.isString())
	    terms.append(value);
	else
	    terms = value.toArray();
	for (const QJsonValue &termValue : terms) {
	    const QString term = termValue.toString();
	    if (term.isEmpty())
		continue;
	    if (output.contains(term) != wanted) {
		if (error)
		    *error = wanted ?
			QStringLiteral(
			    "qged command output did not contain '%1': %2")
			    .arg(term, output) :
			QStringLiteral(
			    "qged command output unexpectedly contained '%1': %2")
			    .arg(term, output);
		return false;
	    }
	}
	return true;
    };
    if (!checkTerms(QStringLiteral("contains"), true) ||
	!checkTerms(QStringLiteral("not_contains"), false))
	return false;

    const QString numericKeys[] = {
	QStringLiteral("numeric_gt"), QStringLiteral("numeric_ge"),
	QStringLiteral("numeric_lt"), QStringLiteral("numeric_le")
    };
    bool numericOk = false;
    const double numericOutput = output.trimmed().toDouble(&numericOk);
    for (const QString &key : numericKeys) {
	if (!arguments.contains(key))
	    continue;
	if (!numericOk) {
	    if (error)
		*error = QStringLiteral(
		    "qged command output is not numeric for %1: %2")
		    .arg(key, output);
	    return false;
	}
	const double limit = arguments.value(key).toDouble();
	const bool pass = key == QLatin1String("numeric_gt") ?
	    numericOutput > limit : key == QLatin1String("numeric_ge") ?
	    numericOutput >= limit : key == QLatin1String("numeric_lt") ?
	    numericOutput < limit : numericOutput <= limit;
	if (!pass) {
	    if (error)
		*error = QStringLiteral(
		    "qged command numeric assertion %1 %2 failed: %3")
		    .arg(key).arg(limit, 0, 'g', 17)
		    .arg(numericOutput, 0, 'g', 17);
	    return false;
	}
    }

    if (arguments.contains(QStringLiteral("numeric_near"))) {
	if (!numericOk) {
	    if (error)
		*error = QStringLiteral(
		    "qged command output is not numeric for numeric_near: %1")
		    .arg(output);
	    return false;
	}
	const double expected = arguments.value(
	    QStringLiteral("numeric_near")).toDouble();
	const double tolerance = arguments.value(
	    QStringLiteral("numeric_tolerance")).toDouble(1.0e-6);
	if (qAbs(numericOutput - expected) > tolerance) {
	    if (error)
		*error = QStringLiteral(
		    "qged command numeric_near assertion failed: %1 versus %2")
		    .arg(numericOutput, 0, 'g', 17)
		    .arg(expected, 0, 'g', 17);
	    return false;
	}
    }

    const QString captureKeys[] = {
	QStringLiteral("numeric_gt_capture"),
	QStringLiteral("numeric_lt_capture"),
	QStringLiteral("numeric_near_capture")
    };
    for (const QString &key : captureKeys) {
	if (!arguments.contains(key))
	    continue;
	const QString captureName = arguments.value(key).toString();
	if (!captures || !captures->contains(captureName)) {
	    if (error)
		*error = QStringLiteral("unknown qged command capture: %1")
		    .arg(captureName);
	    return false;
	}
	bool capturedOk = false;
	const double captured = captures->value(captureName).trimmed().toDouble(
	    &capturedOk);
	if (!numericOk || !capturedOk) {
	    if (error)
		*error = QStringLiteral(
		    "non-numeric qged command capture comparison: %1")
		    .arg(captureName);
	    return false;
	}
	bool pass = key == QLatin1String("numeric_gt_capture") ?
	    numericOutput > captured : key == QLatin1String("numeric_lt_capture") ?
	    numericOutput < captured :
	    qAbs(numericOutput - captured) <=
		arguments.value(QStringLiteral("numeric_tolerance")).toDouble(1.0e-6);
	if (!pass) {
	    if (error)
		*error = QStringLiteral(
		    "qged command capture assertion %1 %2 failed: %3 versus %4")
		    .arg(key, captureName)
		    .arg(numericOutput, 0, 'g', 17)
		    .arg(captured, 0, 'g', 17);
	    return false;
	}
    }

    const QString captureName =
	arguments.value(QStringLiteral("capture")).toString();
    if (!captureName.isEmpty() && captures)
	captures->insert(captureName, output);
    return true;
}

class QgedPresentedFrameCapture {
public:
    explicit QgedPresentedFrameCapture(const QString &directory)
	: directory_(QDir(directory).absolutePath())
    {
	bool limitOk = false;
	const QByteArray configuredLimit = qgetenv("QGED_TEST_FRAME_LIMIT");
	const int configured = configuredLimit.toInt(&limitOk);
	if (limitOk && configured > 0)
	    limit_ = configured;
	if (!QDir().mkpath(directory_)) {
	    error_ = QStringLiteral("unable to create frame directory: %1")
		.arg(directory_);
	    return;
	}
	manifest_.setFileName(
	    QDir(directory_).filePath(QStringLiteral("frames.tsv")));
	stateManifest_.setFileName(
	    QDir(directory_).filePath(QStringLiteral("states.tsv")));
	if (!manifest_.open(QIODevice::WriteOnly | QIODevice::Truncate) ||
	    !stateManifest_.open(QIODevice::WriteOnly | QIODevice::Truncate)) {
	    error_ = manifest_.errorString();
	    if (error_.isEmpty())
		error_ = stateManifest_.errorString();
	    return;
	}
	clock_.start();
	valid_ = true;
    }

    void capture(const QImage &presentedFrame,
	BObolViewController *controller)
    {
	if (!valid_ || presentedFrame.isNull() || capturing_)
	    return;
	if (captured_ >= limit_) {
	    ++dropped_;
	    return;
	}
	capturing_ = true;
	const QImage rgba = presentedFrame.convertToFormat(
	    QImage::Format_RGBA8888);
	if (rgba.isNull() || rgba.bytesPerLine() != rgba.width() * 4) {
	    ++failed_;
	    capturing_ = false;
	    return;
	}
	const QString baseName = QStringLiteral("frame-%1.rgba")
	    .arg(captured_, 6, 10, QLatin1Char('0'));
	const QString framePath = QDir(directory_).filePath(baseName);
	QFile output(framePath);
	const qint64 bytes = static_cast<qint64>(rgba.width()) *
	    static_cast<qint64>(rgba.height()) * 4;
	if (!output.open(QIODevice::WriteOnly | QIODevice::Truncate) ||
	    output.write(reinterpret_cast<const char *>(rgba.constBits()),
		bytes) != bytes) {
	    ++failed_;
	    output.remove();
	    capturing_ = false;
	    return;
	}
	output.close();
	const qint64 elapsedUsec = clock_.nsecsElapsed() / 1000;
	const QByteArray row = QStringLiteral("%1\t%2\t%3\t%4\n")
	    .arg(framePath)
	    .arg(rgba.width())
	    .arg(rgba.height())
	    .arg(elapsedUsec)
	    .toUtf8();
	if (manifest_.write(row) != row.size()) {
	    ++failed_;
	    QFile::remove(framePath);
	} else {
	    QByteArray reason = controller ?
		controller->getRenderReason().getString() : "";
	    reason.replace('\t', ' ');
	    reason.replace('\n', ' ');
	    BObolViewLodState *lodState = controller ?
		controller->getViewLodState() : nullptr;
	    size_t presentedPrimitives = 0;
	    size_t presentedRenderCost = 0;
	    const bool exactCadFrame = lodState &&
		lodState->lastCadPresentationFrameExact();
	    const bool havePresentedPrimitives = lodState &&
		lodState->lastCadPresentedPrimitiveCount(
		    presentedPrimitives);
	    const bool havePresentedRenderCost = lodState &&
		lodState->lastCadPresentedRenderCost(presentedRenderCost);
	    const QByteArray stateRow = QStringLiteral(
		"%1\t%2\t%3\t%4\t%5\t%6\t%7\t%8\t%9\t%10\t%11\t%12\t%13\t%14\n")
		.arg(captured_)
		.arg(elapsedUsec)
		.arg(controller ? static_cast<qulonglong>(
		    controller->getActiveLodMeshPayloadCount()) : 0)
		.arg(controller ? static_cast<qulonglong>(
		    controller->getActiveLodCadPayloadCount()) : 0)
		.arg(controller ? static_cast<qulonglong>(
		    controller->getLodViewRevision()) : 0)
		.arg(controller ? static_cast<qulonglong>(
		    controller->getLodPolicyRevision()) : 0)
		.arg(controller ?
		    controller->getLodInteractiveProgressiveCeiling() : -1)
		.arg(controller && controller->isLodInteractionActive() ? 1 : 0)
		.arg(exactCadFrame ? 1 : 0)
		.arg(havePresentedPrimitives ?
		    static_cast<qulonglong>(presentedPrimitives) : 0)
		.arg(havePresentedRenderCost ?
		    static_cast<qulonglong>(presentedRenderCost) : 0)
		.arg(controller ? static_cast<qulonglong>(
		    controller->getInterruptedPresentationFrameCount()) : 0)
		.arg(controller ? static_cast<qulonglong>(
		    controller->getLastInterruptedPresentationTimeNanoseconds()) : 0)
		.arg(QString::fromLocal8Bit(reason))
		.toUtf8();
	    if (stateManifest_.write(stateRow) != stateRow.size())
		++failed_;
	    ++captured_;
	}
	capturing_ = false;
    }

    void finish()
    {
	if (manifest_.isOpen())
	    manifest_.flush();
	if (stateManifest_.isOpen())
	    stateManifest_.flush();
    }

    QJsonObject summary() const
    {
	QJsonObject result;
	result.insert(QStringLiteral("directory"), directory_);
	result.insert(QStringLiteral("manifest"), manifest_.fileName());
	result.insert(QStringLiteral("state_manifest"),
	    stateManifest_.fileName());
	result.insert(QStringLiteral("captured"), captured_);
	result.insert(QStringLiteral("dropped"), dropped_);
	result.insert(QStringLiteral("failed"), failed_);
	result.insert(QStringLiteral("limit"), limit_);
	result.insert(QStringLiteral("valid"), valid_);
	if (!error_.isEmpty())
	    result.insert(QStringLiteral("error"), error_);
	return result;
    }

private:
    QString directory_;
    QFile manifest_;
    QFile stateManifest_;
    QElapsedTimer clock_;
    int captured_ = 0;
    int dropped_ = 0;
    int failed_ = 0;
    /*
     * libicv deliberately owns lossless image copies while assembling an
     * APNG.  Keep an accidental long-running diagnostic from consuming
     * unbounded memory; callers may raise this explicit test-only limit.
     */
    int limit_ = 300;
    bool valid_ = false;
    bool capturing_ = false;
    QString error_;
};

/* Drain the controller's opt-in transition journal.  Unlike the former
 * polling observer, this retains every named reducer endpoint even when
 * several transitions occur between Qt event-loop observations. */
class QgedProgressiveControlTrace {
public:
    ~QgedProgressiveControlTrace()
    {
	for (BObolViewController *controller : controllers_) {
	    if (controller)
		controller->setLodControlTransitionTracing(FALSE);
	}
    }

    void observe(BObolViewController *controller,
	const BObolLodConvergenceStatus &status, int eventIndex,
	const QString &action, qint64 elapsedMilliseconds, bool force = false)
    {
	(void)status;
	(void)force;
	if (!controller)
	    return;
	auto controllerPosition = std::find(
	    controllers_.begin(), controllers_.end(), controller);
	if (controllerPosition == controllers_.end()) {
	    controller->setLodControlTransitionTracing(TRUE,
		static_cast<size_t>(qged_test_control_trace_record_limit));
	    controllers_.push_back(controller);
	    controllerPosition = controllers_.end() - 1;
	}
	const qint64 controllerIndex = static_cast<qint64>(
	    std::distance(controllers_.begin(), controllerPosition));

	std::vector<BObolLodControlTransitionRecord> transitions;
	controller->drainLodControlTransitions(transitions);
	for (const BObolLodControlTransitionRecord &transition : transitions) {
	    if (records_.size() >= qged_test_control_trace_record_limit) {
		++locallyDropped_;
		continue;
	    }
	    QJsonObject record;
	    qged_append_progressive_control_diagnostics(
		record, transition.after);
	    const qint64 observation = observed_++;
	    record.insert(QStringLiteral("transition_observation"), observation);
	    record.insert(QStringLiteral("transition_serial"),
		observation + 1);
	    record.insert(QStringLiteral("transition_controller"),
		controllerIndex);
	    record.insert(QStringLiteral("transition_controller_serial"),
		static_cast<qint64>(transition.serial));
	    record.insert(QStringLiteral("transition_event"),
		QString::fromLatin1(
		    bobol_lod_control_transition_event_name(transition.event)));
	    record.insert(QStringLiteral("transition_render_reason"),
		QString::fromLocal8Bit(
		    transition.after.renderReason.getString()));
	    this->appendPriorEndpoint(record, transition.before);
	    record.insert(QStringLiteral("event_index"), eventIndex);
	    record.insert(QStringLiteral("action"), action);
	    record.insert(QStringLiteral("elapsed_ms"), elapsedMilliseconds);
	    records_.append(record);
	}
    }

    void observe(BObolViewController *controller, int eventIndex,
	const QString &action, qint64 elapsedMilliseconds, bool force = false)
    {
	if (!controller)
	    return;
	BObolLodConvergenceStatus status;
	controller->getLodConvergenceStatus(status);
	this->observe(controller, status, eventIndex, action,
	    elapsedMilliseconds, force);
    }

    const QJsonArray &records(void) const
    {
	return records_;
    }

    qint64 dropped(void) const
    {
	uint64_t dropped = static_cast<uint64_t>(locallyDropped_);
	for (const BObolViewController *controller : controllers_) {
	    if (controller)
		dropped += controller->getDroppedLodControlTransitionCount();
	}
	return dropped > static_cast<uint64_t>(
		std::numeric_limits<qint64>::max()) ?
	    std::numeric_limits<qint64>::max() :
	    static_cast<qint64>(dropped);
    }

private:
    static void appendPriorEndpoint(QJsonObject &record,
	const BObolLodControlTraceState &state)
    {
	const BObolLodConvergenceStatus &status = state.convergence;
	record.insert(QStringLiteral("transition_prior_fact_mask"),
	    static_cast<qint64>(status.controlFactMask));
	record.insert(QStringLiteral("transition_prior_obligation_mask"),
	    static_cast<qint64>(status.controlObligationMask));
	record.insert(QStringLiteral("transition_prior_owner"),
	    static_cast<qint64>(status.controlOwner));
	record.insert(QStringLiteral("transition_prior_inventory_revision"),
	    static_cast<qint64>(status.inventoryRevision));
	record.insert(QStringLiteral("transition_prior_availability_revision"),
	    static_cast<qint64>(status.availabilityRevision));
	record.insert(QStringLiteral("transition_prior_visibility_revision"),
	    static_cast<qint64>(status.visibilityRevision));
	record.insert(QStringLiteral("transition_prior_view_revision"),
	    static_cast<qint64>(status.viewRevision));
	record.insert(QStringLiteral("transition_prior_policy_revision"),
	    static_cast<qint64>(status.policyRevision));
	record.insert(QStringLiteral("transition_prior_capacity_revision"),
	    static_cast<qint64>(status.capacityRevision));
	record.insert(QStringLiteral("transition_prior_service_admission_revision"),
	    static_cast<qint64>(status.serviceResidentAdmissionRevision));
	record.insert(QStringLiteral("transition_prior_observed_admission_revision"),
	    static_cast<qint64>(status.observedResidentAdmissionRevision));
	record.insert(QStringLiteral("transition_prior_allocation_plan_serial"),
	    static_cast<qint64>(status.currentAllocationPlanSerial));
	record.insert(QStringLiteral("transition_prior_transaction_serial"),
	    static_cast<qint64>(status.presentationTransactionSerial));
	record.insert(QStringLiteral(
		"transition_prior_required_render_serial"),
	    static_cast<qint64>(status.presentationRequiredRenderSerial));
	record.insert(QStringLiteral("transition_prior_presented_frame_serial"),
	    static_cast<qint64>(status.presentedFrameSerial));
	record.insert(QStringLiteral("transition_prior_render_completion_serial"),
	    static_cast<qint64>(state.renderCompletionSerial));
	record.insert(QStringLiteral("transition_prior_outcome"), status.outcome);
	record.insert(QStringLiteral("transition_prior_render_reason"),
	    QString::fromLocal8Bit(state.renderReason.getString()));
	record.insert(QStringLiteral(
		"transition_prior_renderer_preparation_target_signature"),
	    static_cast<qint64>(
		status.rendererPreparationTargetSignature));
	record.insert(QStringLiteral(
		"transition_prior_renderer_preparation_remaining_units"),
	    static_cast<qint64>(std::min<uint64_t>(
		status.rendererPreparationRemainingUnits,
		static_cast<uint64_t>(
		    std::numeric_limits<qint64>::max()))));
    }

    QJsonArray records_;
    std::vector<BObolViewController *> controllers_;
    qint64 observed_ = 0;
    qint64 locallyDropped_ = 0;
};

static bool
qged_test_is_explicit_control_input(const QString &action)
{
    return !action.isEmpty() && action != QLatin1String("checkpoint") &&
	!action.startsWith(QLatin1String("wait"));
}

static bool
qged_test_wait_subprocess_idle(QgEdApp &app, int timeoutMilliseconds,
    int quietMilliseconds, QString *error)
{
    struct ged *gedp = app.mdl ? app.mdl->ged() : nullptr;
    if (!gedp) {
	if (error)
	    *error = QStringLiteral(
		"wait_subprocess_idle requires an active GED context");
	return false;
    }

    timeoutMilliseconds = std::max(0, timeoutMilliseconds);
    quietMilliseconds = std::max(0, quietMilliseconds);
    QElapsedTimer elapsed;
    QElapsedTimer quiet;
    elapsed.start();

    while (elapsed.elapsed() <= timeoutMilliseconds) {
	/* A subprocess remains in ged_subp until its host-side stream listeners
	 * have retired it on the owner thread.  This is the authoritative
	 * asynchronous-command completion edge: a framebuffer mode change, fixed
	 * delay, or partial image is not evidence that rt has exited and its final
	 * pixels have been consumed. */
	if (BU_PTBL_LEN(&gedp->ged_subp) == 0) {
	    if (!quiet.isValid())
		quiet.start();
	    if (quiet.elapsed() >= quietMilliseconds)
		return true;
	} else {
	    quiet.invalidate();
	}

	QEventLoop loop;
	const int remaining = timeoutMilliseconds -
	    static_cast<int>(elapsed.elapsed());
	QTimer::singleShot(std::max(1, std::min(16, remaining)),
	    &loop, &QEventLoop::quit);
	loop.exec(QEventLoop::AllEvents);
    }

    if (error)
	*error = QStringLiteral(
	    "GED subprocesses did not become idle within %1 ms (active=%2)")
	    .arg(timeoutMilliseconds)
	    .arg(static_cast<qulonglong>(BU_PTBL_LEN(&gedp->ged_subp)));
    return false;
}

static void qged_test_present_controller_frame(QgEdApp &app,
	BObolViewController *controller);

static bool
qged_test_progressive_controller_idle(BObolViewController *controller)
{
    if (!controller)
	return true;
    const BObolHostWorkSnapshot hostWork =
	controller->getHostWorkSnapshot();
    BObolLodService *service = controller->getLodService();
    return hostWork.flags == BOBOL_HOST_WORK_NONE &&
	(!service || service->workStatus().isIdle());
}

/* A scripted delay represents time returned to qged's ordinary GUI event
 * loop.  A nested QEventLoop services timers and worker notifications, but
 * QOpenGLWidget may coalesce update() until the outer loop resumes.  That
 * leaves System GL frozen during transient checkpoints while the software
 * widget repaints synchronously, making cross-backend timing evidence
 * observer-dependent.  Service a surviving presentation request at the same
 * bounded cadence as the other GUI-test waits.  The presentation still uses
 * the real visible canvas and ordinary controller completion path. */
static void
qged_test_wait(QgEdApp &app, int waitMilliseconds,
    QgedProgressiveControlTrace *controlTrace, int eventIndex,
    const QElapsedTimer &sessionElapsed)
{
    waitMilliseconds = std::max(0, waitMilliseconds);
    QElapsedTimer elapsed;
    elapsed.start();

    do {
	const int remaining = waitMilliseconds -
	    static_cast<int>(elapsed.elapsed());
	QEventLoop loop;
	QTimer::singleShot(std::max(0, std::min(
	    qged_test_event_pump_interval_milliseconds, remaining)),
	    &loop, &QEventLoop::quit);
	loop.exec(QEventLoop::AllEvents);

	QgView *view = app.w ? app.w->CurrentDisplay() : nullptr;
	BObolViewController *controller = view ?
	    view->obolViewController() : nullptr;
	if (controller && controller->isRenderRequested())
	    qged_test_present_controller_frame(app, controller);
	if (controlTrace)
	    controlTrace->observe(controller, eventIndex,
		QStringLiteral("wait"), sessionElapsed.elapsed());
    } while (elapsed.elapsed() < waitMilliseconds);
}

static bool
qged_test_wait_progressive_idle(QgEdApp &app, int timeoutMilliseconds,
    int quietMilliseconds, QString *error,
    QgedProgressiveControlTrace *controlTrace, int eventIndex,
    const QElapsedTimer &sessionElapsed)
{
    QgView *currentView = app.w ? app.w->CurrentDisplay() : nullptr;
    BObolViewController *currentController = currentView ?
	currentView->obolViewController() : nullptr;
    if (!currentController) {
	if (error)
	    *error = QStringLiteral(
		"wait_progressive_idle requires an Obol view controller");
	return false;
    }
    /* The event target is the active canvas.  Quad layouts retain dormant
     * controllers whose widgets Qt is entitled not to paint; including those
     * controllers creates an impossible frame barrier and makes a healthy
     * active view time out.  Multi-view assertions opt in explicitly through
     * their own all_views contract. */
    const std::vector<BObolViewController *> controllers(1,
	currentController);

    timeoutMilliseconds = std::max(0, timeoutMilliseconds);
    quietMilliseconds = std::max(0, quietMilliseconds);
    QElapsedTimer elapsed;
    QElapsedTimer quiet;
    elapsed.start();

    while (elapsed.elapsed() <= timeoutMilliseconds) {
	if (controlTrace)
	    controlTrace->observe(currentController, eventIndex,
		QStringLiteral("wait_progressive_idle"),
		sessionElapsed.elapsed());
	bool idle = true;
	for (BObolViewController *controller : controllers) {
	    if (!qged_test_progressive_controller_idle(controller)) {
		idle = false;
		break;
	    }
	}

	if (idle) {
	    if (!quiet.isValid())
		quiet.start();
	    if (quiet.elapsed() >= quietMilliseconds)
		return true;
	} else {
	    quiet.invalidate();
	}

	/* A GUI-test wait runs its own nested Qt event loop.  Qt may coalesce an
	 * update() requested by the controller while that loop is active, leaving
	 * an otherwise runnable presentation barrier without an expose event to
	 * consume it.  The test driver already presents explicit scope barriers
	 * through this same visible canvas path.  Do the same for a pending render
	 * here: this is an endpoint presentation, not a synthetic controller
	 * completion, so the normal renderer timing and LoD barrier logic still
	 * decide whether the request is discharged. */
	for (BObolViewController *controller : controllers) {
	    if (controller && controller->isRenderRequested())
		qged_test_present_controller_frame(app, controller);
	}

	/* Let queued paints, worker wakeups, and the progressive frame pump
	 * advance while retaining a hard deadline for a defective pipeline. */
	QEventLoop loop;
	const int remaining = timeoutMilliseconds -
	    static_cast<int>(elapsed.elapsed());
	QTimer::singleShot(std::max(1, std::min(16, remaining)),
	    &loop, &QEventLoop::quit);
	loop.exec(QEventLoop::AllEvents);
    }

    if (error) {
	BObolViewController *controller = controllers.front();
	for (BObolViewController *candidate : controllers) {
	    if (!qged_test_progressive_controller_idle(candidate)) {
		controller = candidate;
		break;
	    }
	}
	BObolLodService *service = controller->getLodService();
	const BObolLodServiceWorkStatus work = service ?
	    service->workStatus() : BObolLodServiceWorkStatus();
	*error = QStringLiteral(
	    "progressive pipeline did not become idle within %1 ms "
	    "across %2 controller(s) "
	    "(progressive=%3 results=%4 submissions=%5 refinement_frame=%6 "
	    "render=%7 pending=%8 delayed=%9 in_flight=%10 active=%11 "
	    "queued=%12 cache_writes=%13 request_serial=%14 "
	    "completion_serial=%15 presented_serial=%16 settle_after=%17 "
	    "refinement_after=%18 reason=%19)")
	    .arg(timeoutMilliseconds)
	    .arg(controllers.size())
	    .arg(controller->hasProgressiveWorkPending() ? 1 : 0)
	    .arg(controller->hasPendingLodResults() ? 1 : 0)
	    .arg(controller->hasPendingLodSubmissions() ? 1 : 0)
	    .arg(controller->hasPendingLodRefinementFrame() ? 1 : 0)
	    .arg(controller->isRenderRequested() ? 1 : 0)
	    .arg(static_cast<qulonglong>(work.pendingTasks))
	    .arg(static_cast<qulonglong>(work.delayedTasks))
	    .arg(static_cast<qulonglong>(work.inFlightTasks))
	    .arg(static_cast<qulonglong>(work.activeRequests))
	    .arg(static_cast<qulonglong>(work.queuedResults))
	    .arg(static_cast<qulonglong>(work.queuedCacheWrites))
	    .arg(static_cast<qulonglong>(
		controller->getRenderRequestSerial()))
	    .arg(static_cast<qulonglong>(
		controller->getRenderCompletionSerial()))
	    .arg(static_cast<qulonglong>(
		controller->getPresentedFrameSerial()))
	    .arg(static_cast<qulonglong>(
		controller->getLodSettleAfterRenderSerial()))
	    .arg(static_cast<qulonglong>(
		controller->getLodRefinementResumeAfterRenderSerial()))
	    .arg(controller->getRenderReason().getString());
    }
    return false;
}

/* Wait for the current framebuffer's visual obligations without turning
 * optional cache construction, persistence, or compaction into a simulated
 * UI stall.  The convergence coordinator is the authority for classifying
 * foreground versus background work.  The test driver presents a requested
 * endpoint frame before sampling that authority, but a later background-only
 * request cannot make an already terminal visible view unready. */
static bool
qged_test_wait_progressive_view_ready(QgEdApp &app,
    int timeoutMilliseconds, int quietMilliseconds, QString *error,
    QgedProgressiveControlTrace *controlTrace, int eventIndex,
    const QElapsedTimer &sessionElapsed)
{
    QgView *currentView = app.w ? app.w->CurrentDisplay() : nullptr;
    BObolViewController *controller = currentView ?
	currentView->obolViewController() : nullptr;
    if (!controller) {
	if (error)
	    *error = QStringLiteral(
		"wait_progressive_view_ready requires an Obol view controller");
	return false;
    }

    timeoutMilliseconds = std::max(0, timeoutMilliseconds);
    quietMilliseconds = std::max(0, quietMilliseconds);
    QElapsedTimer elapsed;
    QElapsedTimer quiet;
    BObolLodConvergenceStatus status;
    elapsed.start();

    while (elapsed.elapsed() <= timeoutMilliseconds) {
	if (controller->isRenderRequested())
	    qged_test_present_controller_frame(app, controller);
	controller->getLodConvergenceStatus(status);
	if (controlTrace)
	    controlTrace->observe(controller, status, eventIndex,
		QStringLiteral("wait_progressive_view_ready"),
		sessionElapsed.elapsed());
	if (status.terminalError) {
	    if (error)
		*error = QStringLiteral(
		    "progressive view terminated with an error "
		    "(phase=%1 failures=%2 occurrence_failures=%3)")
		    .arg(status.phase)
		    .arg(status.failedSourceCount)
		    .arg(static_cast<qulonglong>(
			status.terminalOccurrenceFailureCount));
	    return false;
	}
	const bool ready = status.viewReady;
	if (ready) {
	    if (!quiet.isValid())
		quiet.start();
	    if (quiet.elapsed() >= quietMilliseconds) {
		/* A background compaction may request its next frame after the
		 * controller has already published viewReady.  Checkpoints are
		 * framebuffer evidence, so consume that request once before
		 * returning; otherwise telemetry can describe the terminal HUD while
		 * the captured front buffer still contains the preceding balancing
		 * label.  Do not wait for all background work: a request produced by
		 * this presentation is deliberately left to the normal host pump. */
		if (controller->isRenderRequested())
		    qged_test_present_controller_frame(app, controller);
		controller->getLodConvergenceStatus(status);
		if (controlTrace)
		    controlTrace->observe(controller, status, eventIndex,
			QStringLiteral("wait_progressive_view_ready"),
			sessionElapsed.elapsed());
		if (status.terminalError) {
		    if (error)
			*error = QStringLiteral(
			    "progressive view terminated with an error after "
			    "its endpoint presentation");
		    return false;
		}
		if (status.viewReady)
		    return true;
		quiet.invalidate();
	    }
	} else {
	    quiet.invalidate();
	}

	QEventLoop loop;
	const int remaining = timeoutMilliseconds -
	    static_cast<int>(elapsed.elapsed());
	QTimer::singleShot(std::max(1, std::min(16, remaining)),
	    &loop, &QEventLoop::quit);
	loop.exec(QEventLoop::AllEvents);
    }

    controller->getLodConvergenceStatus(status);
    if (error) {
	QgCanvasBase *canvas = currentView ? currentView->canvasBase() : nullptr;
	QWidget *widget = canvas ? canvas->canvasWidget() : nullptr;
	*error = QStringLiteral(
	    "progressive view did not become ready within %1 ms "
	    "(phase=%2 fraction=%3 background=%4 pending=%5 in_flight=%6 "
	    "render=%7 reason=%8 canvas_visible=%9 updates_enabled=%10 "
	    "visible_region_empty=%11)")
	    .arg(timeoutMilliseconds)
	    .arg(status.phase)
	    .arg(status.fraction, 0, 'f', 3)
	    .arg(status.backgroundPending ? 1 : 0)
	    .arg(static_cast<qulonglong>(status.pendingTasks))
	    .arg(static_cast<qulonglong>(status.inFlight))
	    .arg(controller->isRenderRequested() ? 1 : 0)
	    .arg(controller->getRenderReason().getString())
	    .arg(widget && widget->isVisible() ? 1 : 0)
	    .arg(widget && widget->updatesEnabled() ? 1 : 0)
	    .arg(!widget || widget->visibleRegion().isEmpty() ? 1 : 0);
    }
    return false;
}

/* A useful retained frame and a fully persisted cache are separate user
 * contracts.  In particular, a cold, large BoT may show a coherent global
 * PoP prefix while its worker continues constructing cache pages.  Tests
 * which simulate input must wait for the former, not manufacture a UI stall
 * by waiting for unrelated background persistence. */
static bool
qged_test_wait_progressive_payload_ready(QgEdApp &app,
    int timeoutMilliseconds, int quietMilliseconds, QString *error)
{
    const std::vector<BObolViewController *> controllers =
	qged_test_all_controllers(app);
    if (controllers.empty()) {
	if (error)
	    *error = QStringLiteral(
		"wait_progressive_payload_ready requires an Obol view controller");
	return false;
    }

    timeoutMilliseconds = std::max(0, timeoutMilliseconds);
    quietMilliseconds = std::max(0, quietMilliseconds);
    QElapsedTimer elapsed;
    QElapsedTimer quiet;
    elapsed.start();

    while (elapsed.elapsed() <= timeoutMilliseconds) {
	bool ready = true;
	for (BObolViewController *controller : controllers) {
	    if (!controller || controller->getActiveLodCadPayloadCount() == 0) {
		ready = false;
		break;
	    }
	}

	if (ready) {
	    for (BObolViewController *controller : controllers) {
		if (controller && controller->isRenderRequested())
		    qged_test_present_controller_frame(app, controller);
	    }
	    if (!quiet.isValid())
		quiet.start();
	    if (quiet.elapsed() >= quietMilliseconds)
		return true;
	} else {
	    quiet.invalidate();
	}

	QEventLoop loop;
	const int remaining = timeoutMilliseconds -
	    static_cast<int>(elapsed.elapsed());
	QTimer::singleShot(std::max(1, std::min(16, remaining)),
	    &loop, &QEventLoop::quit);
	loop.exec(QEventLoop::AllEvents);
    }

    if (error) {
	BObolViewController *controller = controllers.front();
	*error = QStringLiteral(
	    "progressive payload did not become ready within %1 ms "
	    "(active_cad_payloads=%2 active_faces=%3 request_serial=%4 "
	    "presented_serial=%5)")
	    .arg(timeoutMilliseconds)
	    .arg(static_cast<qulonglong>(
		controller ? controller->getActiveLodCadPayloadCount() : 0))
	    .arg(static_cast<qulonglong>(
		controller ? controller->getActiveLodFaceCount() : 0))
	    .arg(static_cast<qulonglong>(
		controller ? controller->getRenderRequestSerial() : 0))
	    .arg(static_cast<qulonglong>(
		controller ? controller->getPresentedFrameSerial() : 0));
    }
    return false;
}

/* Cold structural coverage is intentionally sufficient for the first-useful
 * deadline above.  View-dependent refinement tests need a stronger barrier:
 * an adopted progressive mesh must have a completed geometry presentation. */
static bool
qged_test_wait_progressive_cad_mesh_ready(QgEdApp &app,
    int timeoutMilliseconds, int quietMilliseconds, QString *error)
{
    const std::vector<BObolViewController *> controllers =
	qged_test_all_controllers(app);
    if (controllers.empty()) {
	if (error)
	    *error = QStringLiteral(
		"wait_progressive_cad_mesh_ready requires an Obol view controller");
	return false;
    }

    timeoutMilliseconds = std::max(0, timeoutMilliseconds);
    quietMilliseconds = std::max(0, quietMilliseconds);
    QElapsedTimer elapsed;
    QElapsedTimer quiet;
    elapsed.start();

    while (elapsed.elapsed() <= timeoutMilliseconds) {
	/* Presentation can abort or replace the active mesh.  Inspect its result
	 * after delivering queued work so a previously adopted payload cannot
	 * satisfy the barrier with an incomplete frame. */
	for (BObolViewController *controller : controllers) {
	    if (controller && controller->isRenderRequested())
		qged_test_present_controller_frame(app, controller);
	}
	bool ready = true;
	for (BObolViewController *controller : controllers) {
	    const BObolViewLodState *state = controller ?
		controller->getViewLodState() : nullptr;
	    size_t presentedPrimitives = 0;
	    if (!state || !state->hasCadProgressivePayload() ||
		controller->getActiveLodFaceCount() == 0 ||
		!state->lastCadPresentationFrameExact() ||
		!state->lastCadPresentedPrimitiveCount(presentedPrimitives) ||
		presentedPrimitives == 0) {
		ready = false;
		break;
	    }
	}

	if (ready) {
	    if (!quiet.isValid())
		quiet.start();
	    if (quiet.elapsed() >= quietMilliseconds)
		return true;
	} else {
	    quiet.invalidate();
	}

	QEventLoop loop;
	QTimer::singleShot(10, &loop, &QEventLoop::quit);
	loop.exec();
    }

    if (error)
	*error = QStringLiteral(
	    "progressive CAD mesh did not become ready within %1 ms")
	    .arg(timeoutMilliseconds);
    return false;
}

static bool
qged_test_presented_canvas_image(QWidget *widget, QImage &image)
{
    if (QgGL *glWidget = qobject_cast<QgGL *>(widget))
	glWidget->get_presented_frame_image(image);
    else if (QgSW *softwareWidget = qobject_cast<QgSW *>(widget))
	softwareWidget->get_presented_frame_image(image);
    else
	return false;
    return true;
}

static bool
qged_test_wait_canvas_ready(QgEdApp &app, int timeoutMilliseconds,
    QString *error)
{
    QgView *view = app.w ? app.w->CurrentDisplay() : nullptr;
    QgCanvasBase *canvas = view ? view->canvasBase() : nullptr;
    QWidget *widget = canvas ? canvas->canvasWidget() : nullptr;
    if (!widget) {
	if (error)
	    *error = QStringLiteral(
		"wait_canvas_ready requires an active CAD canvas");
	return false;
    }

    timeoutMilliseconds = std::max(0, timeoutMilliseconds);
    QElapsedTimer elapsed;
    elapsed.start();
    while (elapsed.elapsed() <= timeoutMilliseconds) {
	QgGL *glWidget = qobject_cast<QgGL *>(widget);
	QgSW *softwareWidget = qobject_cast<QgSW *>(widget);
	const bool initialized =
	    (glWidget && glWidget->isPresentationInitialized()) ||
	    (softwareWidget && softwareWidget->isPresentationInitialized());
	if (widget->isVisible() && initialized) {
	    /* A resize can follow the first paint. Initialization alone does
	     * not certify an image at the viewport used by the next checkpoint. */
	    QImage frame;
	    if (qged_test_presented_canvas_image(widget, frame) && !frame.isNull())
		return true;
	}

	/* The scheduled test itself runs inside a nested event loop.  A canvas
	 * update queued immediately before that loop may be coalesced until the
	 * outer application loop resumes, leaving a valid initial render request
	 * stranded.  Present through the real canvas endpoint just as the other
	 * bounded test waits do; initialization must observe a completed frame,
	 * not depend on backend-specific repaint timing. */
	BObolViewController *controller = view ?
	    view->obolViewController() : nullptr;
	if (controller && controller->isRenderRequested())
	    qged_test_present_controller_frame(app, controller);

	QEventLoop loop;
	const int remaining = timeoutMilliseconds -
	    static_cast<int>(elapsed.elapsed());
	QTimer::singleShot(std::max(1, std::min(16, remaining)), &loop,
	    &QEventLoop::quit);
	loop.exec(QEventLoop::AllEvents);
    }

    if (error)
	*error = QStringLiteral(
	    "CAD canvas did not complete its initial presentation within %1 ms")
	    .arg(timeoutMilliseconds);
    return false;
}

static bool
qged_test_wait_progressive_scope_ready(QgEdApp &app,
    int timeoutMilliseconds, int quietMilliseconds, QString *error)
{
    QgView *currentView = app.w ? app.w->CurrentDisplay() : nullptr;
    BObolViewController *currentController = currentView ?
	currentView->obolViewController() : nullptr;
    if (!currentController) {
	if (error)
	    *error = QStringLiteral(
		"wait_progressive_scope_ready requires an Obol view controller");
	return false;
    }
    /* Event targets named "." address the active canvas.  A QgQuadView also
     * retains inactive controllers whose source-visible flags remain true;
     * those widgets are intentionally not painted and cannot satisfy a
     * presentation barrier.  Whole-target readiness here is therefore the
     * target view's scope, not every dormant view owned by the window. */
    const std::vector<BObolViewController *> controllers(1,
	currentController);

    timeoutMilliseconds = std::max(0, timeoutMilliseconds);
    quietMilliseconds = std::max(0, quietMilliseconds);
    QElapsedTimer elapsed;
    QElapsedTimer quiet;
    std::vector<std::pair<BObolViewController *, uint64_t>>
	scopePresentationBarriers;
    size_t lastVisibleSourceCount = 0;
    size_t lastInexactSourceCount = 0;
    QString lastInexactSource;
    int lastInexactSourceStatus = -1;
    QString lastInexactSourceDiagnostic;
    elapsed.start();

    while (elapsed.elapsed() <= timeoutMilliseconds) {
	bool foundVisibleSource = false;
	bool ready = true;
	size_t visibleSourceCount = 0;
	size_t inexactSourceCount = 0;
	QString inexactSource;
	int inexactSourceStatus = -1;
	QString inexactSourceDiagnostic;
	std::vector<BObolViewController *> visibleControllers;
	for (BObolViewController *controller : controllers) {
	    const bool endpointVisible =
		qged_test_controller_has_visible_canvas(app, controller);
	    bool controllerVisible = false;
	    const std::vector<SoBRLDatabaseSource *> sources =
		controller->getRenderDatabaseSources();
	    for (SoBRLDatabaseSource *source : sources) {
		if (!endpointVisible || !source ||
		    !source->visible.getValue())
		    continue;
		foundVisibleSource = true;
		controllerVisible = true;
		visibleSourceCount++;
		const int sourceStatus = source->realizationStatus.getValue();
		if (sourceStatus == SoBRLDatabaseSource::FAILED) {
		    if (error)
			*error = QStringLiteral(
			    "progressive whole-target source failed "
			    "(source=%1 diagnostic=%2)")
			    .arg(QString::fromLocal8Bit(
				source->path.getValue().getString()))
			    .arg(QString::fromLocal8Bit(
				source->realizationDiagnostic.getValue().
				getString()));
		    return false;
		}
		const bool realizedEmpty =
		    sourceStatus == SoBRLDatabaseSource::REALIZED &&
		    !source->stale.getValue() &&
		    source->isCompactOccurrenceRegistry() &&
		    !source->hasCompactInstanceIndex();
		if (realizedEmpty)
		    continue;
		SbBox3f bounds;
		if (!source->hasExactSourceBounds() ||
		    !source->getSourceBounds(bounds) || bounds.isEmpty()) {
		    inexactSourceCount++;
		    if (inexactSource.isEmpty())
			inexactSource = QString::fromLocal8Bit(
			    source->path.getValue().getString());
		    if (inexactSourceStatus < 0) {
			inexactSourceStatus = sourceStatus;
			inexactSourceDiagnostic = QString::fromLocal8Bit(
			    source->realizationDiagnostic.getValue().getString());
		    }
		    ready = false;
		    break;
		}
	    }
	    if (controllerVisible)
		visibleControllers.push_back(controller);
	    if (!ready)
		break;
	}
	ready = ready && foundVisibleSource;
	lastVisibleSourceCount = visibleSourceCount;
	lastInexactSourceCount = inexactSourceCount;
	lastInexactSource = inexactSource;
	lastInexactSourceStatus = inexactSourceStatus;
	lastInexactSourceDiagnostic = inexactSourceDiagnostic;

	if (ready) {
	    if (scopePresentationBarriers.empty()) {
		/* Exact source bounds and the one-shot deferred autoview are
		 * published on the owner thread before the resulting frame is
		 * necessarily presented.  Capturing immediately produced a stale
		 * pre-autoview framebuffer on sufficiently large cold scenes.  Ask
		 * every visible endpoint for one deterministic scope frame and wait
		 * for its presentation serial before starting the quiet interval. */
		for (BObolViewController *controller : visibleControllers) {
		    scopePresentationBarriers.emplace_back(controller,
			controller->getPresentedFrameSerial());
		    controller->requestPresentationRender("qged-test-scope-ready");
		    qged_test_present_controller_frame(app, controller);
		}
		quiet.invalidate();
	    }
	    bool scopePresented = !scopePresentationBarriers.empty();
	    for (const auto &barrier : scopePresentationBarriers) {
		if (!barrier.first ||
		    barrier.first->getPresentedFrameSerial() <= barrier.second) {
		    scopePresented = false;
		    break;
		}
	    }
	    if (scopePresented && !quiet.isValid())
		quiet.start();
	    if (scopePresented && quiet.elapsed() >= quietMilliseconds)
		return true;
	} else {
	    scopePresentationBarriers.clear();
	    quiet.invalidate();
	}

	QEventLoop loop;
	const int remaining = timeoutMilliseconds -
	    static_cast<int>(elapsed.elapsed());
	QTimer::singleShot(std::max(1, std::min(16, remaining)),
	    &loop, &QEventLoop::quit);
	loop.exec(QEventLoop::AllEvents);
    }

    if (error)
	*error = QStringLiteral(
	    "progressive whole-target scope did not become ready within %1 ms "
	    "(visible_sources=%2 inexact_sources=%3 inexact_source=%4 "
	    "inexact_status=%5 inexact_diagnostic=%6 request_serial=%7 "
	    "completion_serial=%8 presented_serial=%9 settle_after=%10 "
	    "refinement_after=%11)")
	    .arg(timeoutMilliseconds)
	    .arg(static_cast<qulonglong>(lastVisibleSourceCount))
	    .arg(static_cast<qulonglong>(lastInexactSourceCount))
	    .arg(lastInexactSource)
	    .arg(lastInexactSourceStatus)
	    .arg(lastInexactSourceDiagnostic)
	    .arg(static_cast<qulonglong>(
		controllers.front()->getRenderRequestSerial()))
	    .arg(static_cast<qulonglong>(
		controllers.front()->getRenderCompletionSerial()))
	    .arg(static_cast<qulonglong>(
		controllers.front()->getPresentedFrameSerial()))
	    .arg(static_cast<qulonglong>(
		controllers.front()->getLodSettleAfterRenderSerial()))
	    .arg(static_cast<qulonglong>(
		controllers.front()->getLodRefinementResumeAfterRenderSerial()));
    return false;
}

static bool
qged_test_wait_progressive_discovery_complete(QgEdApp &app,
    int timeoutMilliseconds, int quietMilliseconds, QString *error,
    QgedProgressiveControlTrace *controlTrace, int eventIndex,
    const QElapsedTimer &sessionElapsed)
{
    QgView *currentView = app.w ? app.w->CurrentDisplay() : nullptr;
    BObolViewController *controller = currentView ?
	currentView->obolViewController() : nullptr;
    if (!controller) {
	if (error)
	    *error = QStringLiteral(
		"wait_progressive_discovery_complete requires an Obol view controller");
	return false;
    }

    timeoutMilliseconds = std::max(0, timeoutMilliseconds);
    quietMilliseconds = std::max(0, quietMilliseconds);
    QElapsedTimer elapsed;
    QElapsedTimer quiet;
    size_t lastAvailable = 0;
    size_t lastExpected = 0;
    size_t lastSourceActive = 0;
    size_t lastSourceQueued = 0;
    int lastPhase = -1;
    elapsed.start();
    while (elapsed.elapsed() <= timeoutMilliseconds) {
	BObolLodConvergenceStatus status;
	controller->getLodConvergenceStatus(status);
	if (controlTrace)
	    controlTrace->observe(controller, status, eventIndex,
		QStringLiteral("wait_progressive_discovery_complete"),
		sessionElapsed.elapsed());
	lastAvailable = status.availableLeafCount;
	lastExpected = status.expectedLeafCount;
	lastPhase = status.phase;
	BObolSourceRealizationCoordinator &sourceCoordinator =
	    BObolSourceRealizationCoordinator::global();
	lastSourceActive = sourceCoordinator.activeItemCountForDiagnostics();
	lastSourceQueued = sourceCoordinator.queuedItemCountForDiagnostics();
	const bool complete = lastExpected > 0 &&
	    lastAvailable >= lastExpected && lastSourceActive == 0 &&
	    lastSourceQueued == 0;
	if (complete) {
	    if (!quiet.isValid())
		quiet.start();
	    if (quiet.elapsed() >= quietMilliseconds)
		return true;
	} else {
	    quiet.invalidate();
	}

	QEventLoop loop;
	const int remaining = timeoutMilliseconds -
	    static_cast<int>(elapsed.elapsed());
	QTimer::singleShot(std::max(1, std::min(16, remaining)),
	    &loop, &QEventLoop::quit);
	loop.exec(QEventLoop::AllEvents);
    }

    if (error)
	*error = QStringLiteral(
	    "progressive discovery did not publish all leaves within %1 ms "
	    "(available=%2 expected=%3 phase=%4 source_active=%5 "
	    "source_queued=%6 request_serial=%7 completion_serial=%8 "
	    "presented_serial=%9)")
	    .arg(timeoutMilliseconds)
	    .arg(static_cast<qulonglong>(lastAvailable))
	    .arg(static_cast<qulonglong>(lastExpected))
	    .arg(lastPhase)
	    .arg(static_cast<qulonglong>(lastSourceActive))
	    .arg(static_cast<qulonglong>(lastSourceQueued))
	    .arg(static_cast<qulonglong>(
		controller->getRenderRequestSerial()))
	    .arg(static_cast<qulonglong>(
		controller->getRenderCompletionSerial()))
	    .arg(static_cast<qulonglong>(
		controller->getPresentedFrameSerial()));
    return false;
}

void
qged_schedule_gui_test(QgEdApp &app, const QString &script,
    const QString &reportFile, bool softwareRenderer)
{
    QTimer::singleShot(0, &app,
	[&app, script, reportFile, softwareRenderer]() {
	    QVector<QgTestEvent> events;
	    QString error;
	    QgEventPlayer player(app.w);
	    QElapsedTimer elapsed;
	    QJsonArray samples;
	    QgedProgressiveControlTrace controlTrace;
	    QHash<QString, QString> commandCaptures;
	    QJsonObject report;
	    std::shared_ptr<QgedPresentedFrameCapture> frameCapture;
	    report.insert(QStringLiteral("schema"),
		QStringLiteral("brlcad.qged.gui-report"));
	    /* Version 2 names producer-authored progressive cuts explicitly and
	     * removes the former *_level telemetry fields. */
	    report.insert(QStringLiteral("version"), 2);
	    report.insert(QStringLiteral("event_script"), script);
	    report.insert(QStringLiteral("backend"),
		softwareRenderer ? QStringLiteral("osmesa") :
		QStringLiteral("system_gl"));
	    report.insert(QStringLiteral("cache_directory"),
		QString::fromLocal8Bit(std::getenv("BU_DIR_CACHE") ?
		    std::getenv("BU_DIR_CACHE") : ""));
	    report.insert(QStringLiteral("swap_interval"),
		QString::fromLocal8Bit(std::getenv("QGED_SWAP_INTERVAL") ?
		    std::getenv("QGED_SWAP_INTERVAL") : "default"));
	    const QString frameDirectory = QString::fromLocal8Bit(
		std::getenv("QGED_TEST_FRAME_DIR") ?
		std::getenv("QGED_TEST_FRAME_DIR") : "");
	    if (!frameDirectory.isEmpty() && app.w) {
		frameCapture = std::make_shared<QgedPresentedFrameCapture>(
		    frameDirectory);
		QgView *view = app.w->CurrentDisplay();
		QgCanvasBase *canvas = view ? view->canvasBase() : nullptr;
		QWidget *canvasWidget = canvas ? canvas->canvasWidget() : nullptr;
		BObolViewController *captureController =
		    view ? view->obolViewController() : nullptr;
		if (QgGL *glWidget = qobject_cast<QgGL *>(canvasWidget)) {
		    QObject::connect(glWidget, &QgGL::frame_presented, &app,
			[frameCapture, captureController](const QImage &image) {
			    frameCapture->capture(image, captureController);
			});
		} else if (QgSW *softwareWidget =
			qobject_cast<QgSW *>(canvasWidget)) {
		    QObject::connect(softwareWidget, &QgSW::frame_presented,
			&app, [frameCapture, captureController](const QImage &image) {
			    frameCapture->capture(image, captureController);
			});
		}
	    }
	    player.setCheckpointHandler([](QWidget *widget,
		    const QString &name, QString *checkpointError) {
		if (!widget || name.isEmpty()) {
		    if (checkpointError)
			*checkpointError =
			    QStringLiteral(
				"checkpoint needs a widget and output path");
		    return false;
		}
		bool saved = false;
		QImage frame;
		if (qged_test_presented_canvas_image(widget, frame)) {
		    /* Both renderers expose painted pixels. A grab or export can
		     * traverse unpresented state and change the work being measured. */
		    saved = !frame.isNull() && frame.save(name);
		} else {
		    const QPixmap widgetImage = widget->grab();
		    saved = !widgetImage.isNull() && widgetImage.save(name);
		}
		if (!saved) {
		    if (checkpointError)
			*checkpointError = QStringLiteral(
			    "unable to save checkpoint image: %1").arg(name);
		    return false;
		}
		return true;
	    });
	    elapsed.start();
	    bool success = QgEventRecorder::load(script, events, &error);
	    for (int i = 0; success && i < events.size(); ++i) {
		/* Enable the controller journal before dispatching the input.  The
		 * post-event observation below then drains every reducer transition
		 * caused by this event, including transitions completed in a wait. */
		controlTrace.observe(
		    qged_progressive_event_controller(app, events[i]), i,
		    QStringLiteral("checkpoint"), elapsed.elapsed());
		QElapsedTimer eventElapsed;
		eventElapsed.start();
		QString commandOutput;
		if (events[i].action ==
		    QLatin1String("qged_command_expect")) {
		    success = qged_test_command_expect(
			app, events[i].arguments, &commandCaptures,
			&commandOutput, &error);
		} else if (events[i].action == QLatin1String("qged_command")) {
		    const QString command = events[i].arguments.value(
			QStringLiteral("command")).toString();
		    if (command.isEmpty()) {
			error = QStringLiteral(
			    "qged_command requires a command argument");
			success = false;
		    } else {
			app.run_qcmd(command);
		    }
		} else if (events[i].action ==
		    QLatin1String("qged_command_batch")) {
		    const QJsonArray commands = events[i].arguments.value(
			QStringLiteral("commands")).toArray();
		    if (commands.isEmpty()) {
			error = QStringLiteral(
			    "qged_command_batch requires a commands array");
			success = false;
		    } else {
			/* Framing commonly requires an orientation followed by an
			 * autoview.  Execute that transaction without exposing the
			 * deliberately invalid intermediate camera as a one-frame GUI
			 * flash; controller state and final rendering remain ordinary. */
			/* A one-command "batch" has no intermediate state to hide.
			 * Disabling its parent window can consume the command's only
			 * queued software-canvas update before paints are re-enabled,
			 * stranding a valid camera render request. */
			const bool suppressIntermediateUpdates = commands.size() > 1 &&
			    app.w && app.w->updatesEnabled();
			if (suppressIntermediateUpdates)
			    app.w->setUpdatesEnabled(false);
			for (const QJsonValue &value : commands) {
			    const QString command = value.toString();
			    if (command.isEmpty()) {
				error = QStringLiteral(
				    "qged_command_batch contains an empty command");
				success = false;
				break;
			    }
			    app.run_qcmd(command);
			}
			if (suppressIntermediateUpdates) {
			    app.w->setUpdatesEnabled(true);
			    /* A batch deliberately suppresses intermediate paints.  Updating
			     * only the top-level window after re-enabling updates can leave a
			     * QOpenGLWidget's retained framebuffer stale: the frame request
			     * was queued while its parent was disabled.  Wake the actual
			     * canvas once, without changing the semantic scene again. */
			    QgView *view = app.w->CurrentDisplay();
			    QgCanvasBase *canvas = view ? view->canvasBase() : nullptr;
			    if (canvas)
				canvas->present_frame();
			    else
				app.w->update();
			}
		    }
		} else if (events[i].action ==
		    QLatin1String("drag_obol_edit_handle")) {
		    success = qged_test_drag_obol_edit_handle(app,
			events[i].arguments, &error);
		} else if (events[i].action ==
		    QLatin1String("drag_obol_indexed_edit_handle")) {
		    success = qged_test_drag_obol_indexed_edit_handle(app,
			events[i].arguments, &error);
		} else if (events[i].action ==
		    QLatin1String("drag_obol_mesh_vertex")) {
		    success = qged_test_drag_obol_mesh_vertex(app,
			events[i].arguments, &error);
		} else if (events[i].action ==
		    QLatin1String("assert_obol_edit_handle")) {
		    success = qged_test_assert_obol_edit_handle(app,
			events[i].arguments, &error);
		} else if (events[i].action ==
		    QLatin1String("assert_obol_indexed_edit_handle")) {
		    success = qged_test_assert_obol_indexed_edit_handle(app,
			events[i].arguments, &error);
		} else if (events[i].action ==
		    QLatin1String("assert_obol_feature")) {
		    success = qged_test_assert_obol_feature(app,
			events[i].arguments, &error);
		} else if (events[i].action ==
		    QLatin1String("assert_obol_line_layer_overlay")) {
		    success = qged_test_assert_obol_line_layer_overlay(app,
			events[i].arguments, &error);
		} else if (events[i].action ==
		    QLatin1String("assert_image_delta")) {
		    success = qged_test_assert_image_delta(
			events[i].arguments, &error);
		} else if (events[i].action ==
		    QLatin1String("assert_edit_session_preview")) {
		    success = qged_test_assert_edit_session_preview(app,
			events[i].arguments, &error);
		} else if (events[i].action ==
		    QLatin1String("wait_subprocess_idle")) {
		    success = qged_test_wait_subprocess_idle(app,
			events[i].arguments.value(
			    QStringLiteral("timeout_ms")).toInt(120000),
			events[i].arguments.value(
			    QStringLiteral("quiet_ms")).toInt(100),
			&error);
	} else if (events[i].action ==
	    QLatin1String("wait_progressive_idle") ||
	    events[i].action == QLatin1String("wait_progressive_cache_idle")) {
		    /* wait_progressive_idle is the legacy spelling.  The cache
		     * spelling makes the stronger contract explicit in scripts
		     * which also exercise current-view readiness. */
		    success = qged_test_wait_progressive_idle(app,
			events[i].arguments.value(
			    QStringLiteral("timeout_ms")).toInt(30000),
			events[i].arguments.value(
			    QStringLiteral("quiet_ms")).toInt(100),
		    &error, &controlTrace, i, elapsed);
	} else if (events[i].action ==
	    QLatin1String("wait_progressive_view_ready")) {
	    success = qged_test_wait_progressive_view_ready(app,
		events[i].arguments.value(
		    QStringLiteral("timeout_ms")).toInt(30000),
		events[i].arguments.value(
		    QStringLiteral("quiet_ms")).toInt(100),
		&error, &controlTrace, i, elapsed);
	} else if (events[i].action ==
		    QLatin1String("wait_progressive_payload_ready")) {
		    success = qged_test_wait_progressive_payload_ready(app,
			events[i].arguments.value(
			    QStringLiteral("timeout_ms")).toInt(30000),
			events[i].arguments.value(
			    QStringLiteral("quiet_ms")).toInt(50),
			&error);
		} else if (events[i].action ==
		    QLatin1String("wait_progressive_cad_mesh_ready")) {
		    success = qged_test_wait_progressive_cad_mesh_ready(app,
			events[i].arguments.value(
			    QStringLiteral("timeout_ms")).toInt(30000),
			events[i].arguments.value(
			    QStringLiteral("quiet_ms")).toInt(50),
			&error);
		} else if (events[i].action ==
		    QLatin1String("wait_canvas_ready")) {
		    success = qged_test_wait_canvas_ready(app,
			events[i].arguments.value(
			    QStringLiteral("timeout_ms")).toInt(
				qged_test_canvas_ready_timeout_milliseconds),
			&error);
		} else if (events[i].action ==
		    QLatin1String("wait_progressive_scope_ready")) {
		    success = qged_test_wait_progressive_scope_ready(app,
			events[i].arguments.value(
			    QStringLiteral("timeout_ms")).toInt(30000),
			events[i].arguments.value(
			    QStringLiteral("quiet_ms")).toInt(50),
			&error);
	} else if (events[i].action ==
	    QLatin1String("wait_progressive_discovery_complete")) {
		    success = qged_test_wait_progressive_discovery_complete(app,
			events[i].arguments.value(
			    QStringLiteral("timeout_ms")).toInt(30000),
			events[i].arguments.value(
			    QStringLiteral("quiet_ms")).toInt(50),
			&error, &controlTrace, i, elapsed);
		} else if (events[i].action == QLatin1String("wait")) {
		    qged_test_wait(app, events[i].arguments.value(
			QStringLiteral("ms")).toInt(), &controlTrace, i,
			elapsed);
		} else {
		    success = player.play(events[i], &error);
		}
		if (!success) {
		    error = QStringLiteral("event %1 (%2 on %3): %4")
			.arg(i).arg(events[i].action, events[i].target, error);
		}

		/* Commands and synthetic input dispatch synchronously.  Explicit
		 * wait events provide the real event-loop intervals in which queued
		 * presentation and progressive work may advance; do not add an
		 * observer-induced drain after every input. */
		const qint64 eventMicroseconds =
		    eventElapsed.nsecsElapsed() / 1000;
		const char *deepReportMode =
		    std::getenv("QGED_TEST_DEEP_LOD_REPORT");
		const bool deepReportExplicitlyDisabled =
		    deepReportMode &&
		    (BU_STR_EQUAL(deepReportMode, "0") ||
		     BU_STR_EQUAL(deepReportMode, "false") ||
		     BU_STR_EQUAL(deepReportMode, "off"));
		const bool deepReportEverySample =
		    deepReportMode && !deepReportExplicitlyDisabled;
		const bool deepLodDiagnostics =
		    deepReportEverySample ||
		    (!deepReportExplicitlyDisabled &&
		     i + 1 == events.size());
		QElapsedTimer sampleElapsed;
		sampleElapsed.start();
		QJsonObject sample = qged_collect_progressive_sample(
		    app, i, events[i], elapsed.elapsed(), eventMicroseconds,
		    deepLodDiagnostics);
		if (!commandOutput.isNull())
		    sample.insert(QStringLiteral("command_output"),
			commandOutput);
		sample.insert(QStringLiteral("sample_duration_us"),
		    sampleElapsed.nsecsElapsed() / 1000);
		samples.append(sample);
		controlTrace.observe(qged_progressive_event_controller(app, events[i]), i,
		    events[i].action, elapsed.elapsed(),
		    qged_test_is_explicit_control_input(events[i].action));
	    }
	    report.insert(QStringLiteral("success"), success);
	    report.insert(QStringLiteral("elapsed_ms"), elapsed.elapsed());
	    report.insert(QStringLiteral("samples"), samples);
	    report.insert(QStringLiteral("control_transitions"),
		controlTrace.records());
	    report.insert(QStringLiteral("control_transition_trace_dropped"),
		controlTrace.dropped());
	    report.insert(QStringLiteral("control_transition_trace_truncated"),
		controlTrace.dropped() != 0);
	    report.insert(QStringLiteral("control_transition_trace_complete"),
		controlTrace.dropped() == 0);
	    if (frameCapture) {
		frameCapture->finish();
		report.insert(QStringLiteral("presented_frame_capture"),
		    frameCapture->summary());
	    }
	    if (!success)
		report.insert(QStringLiteral("error"), error);
	    QString reportError;
	    if (!qged_write_test_report(reportFile, report, &reportError)) {
		bu_log("qged: unable to write GUI test report: %s\n",
		    reportError.toLocal8Bit().constData());
		success = false;
	    }
	    if (!success) {
		bu_log("qged: GUI test replay failed: %s\n",
		    error.toLocal8Bit().constData());
		app.exit(BRLCAD_ERROR);
		return;
	    }
	    app.exit(BRLCAD_OK);
	});
}
