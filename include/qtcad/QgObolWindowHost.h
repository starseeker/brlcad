/*              Q G O B O L W I N D O W H O S T . H
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 */
/** @file qtcad/QgObolWindowHost.h */

#ifndef QGOBOLWINDOWHOST_H
#define QGOBOLWINDOWHOST_H

#include "common.h"

#include "BObol/BWindowHost.h"
#include "BObol/BHostFactory.h"
#include "qtcad/defines.h"

class QImage;
class QgCanvasBase;
struct QgObolWindowHostPrivate;

class QTCAD_EXPORT QgObolWindowHost : public BObolWindowHost {
public:
    explicit QgObolWindowHost(QgCanvasBase *canvas = NULL,
	bool takeCanvasOwnership = false);
    virtual ~QgObolWindowHost(void);

    /** Replace the hosted canvas, or detach by passing NULL.  A canvas whose
     * controller has a missing or non-group scene root is rejected without
     * changing the current canvas, controller, or canvas ownership. */
    SbBool setCanvas(QgCanvasBase *canvas);
    QgCanvasBase *canvas(void) const;
    SbBool bindController(BObolViewController *controller);

    int open(const BObolWindowDesc *desc = NULL) override;
    void close(void) override;
    int poll(const BObolInputProfile *profile = NULL) override;
    long pollRate(void) const override;

    void setPollRate(long rate);

    const QImage &lastFrameImage(void) const;
    int lastFrameWidth(void) const;
    int lastFrameHeight(void) const;
    int renderCount(void) const;
    const SbString &lastRenderReason(void) const;

private:
    QgObolWindowHostPrivate *qp;
};

/**
 * Register Qt software and, when available, system-GL host factories.
 *
 * For BOBOL_HOST_MODE_EMBEDDED, bobol_host_desc::application_context
 * must point to the QgCanvasBase the factory will borrow.  The canvas type
 * must match the selected qt-sw or qt-gl factory.
 */
QTCAD_EXPORT int qtcad_obol_host_factories_register(void);

#endif /* QGOBOLWINDOWHOST_H */
