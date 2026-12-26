/*         B H E A D L E S S W I N D O W H O S T . H
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 */
/** @file BObol/BHeadlessWindowHost.h */

#ifndef BOBOL_BHEADLESSWINDOWHOST_H
#define BOBOL_BHEADLESSWINDOWHOST_H

#include "BObol/BWindowHost.h"
#include "BObol/BHostFactory.h"

#include <Inventor/SbColor.h>
#include <Inventor/SbString.h>
#include <Inventor/SoDB.h>

#include <stddef.h>

struct BObolHeadlessWindowHostPrivate;

class BOBOL_EXPORT BObolHeadlessWindowHost : public BObolWindowHost {
public:
    BObolHeadlessWindowHost(void);
    virtual ~BObolHeadlessWindowHost(void);

    /** Open with an attached group-root controller and active camera.  The
     * default controller satisfies both requirements.  Cameras found inside
     * modeled scene content are not adopted or moved.  Provider, descriptor,
     * viewport and open state publish together before the frame callback. */
    int open(const BObolWindowDesc *desc = NULL) override;
    void close(void) override;
    int poll(const BObolInputProfile *profile = NULL) override;
    long pollRate(void) const override;

    void setPollRate(long rate);
    int renderPending(void);
    /** Replace the host and active controller provider as one publication. */
    void setContextManager(SoDB::ContextManager *manager);
    SoDB::ContextManager *getContextManager(void) const;

    void setBackgroundColor(const SbColor &color);
    const SbColor &getBackgroundColor(void) const;

    void setOutputComponents(int components);
    int getOutputComponents(void) const;

    const unsigned char *getLastFrameBuffer(void) const;
    size_t getLastFrameBufferSize(void) const;
    unsigned int getLastFrameWidth(void) const;
    unsigned int getLastFrameHeight(void) const;
    int getLastFrameComponents(void) const;
    int getRenderCount(void) const;
    const SbString &getLastRenderReason(void) const;

private:
    BObolHeadlessWindowHostPrivate *hp;
};

/** Return the process-lifetime built-in headless host factory token. */
BOBOL_EXPORT bobol_host_factory_token_t *
bobol_headless_host_factory_register(void);

#endif /* BOBOL_BHEADLESSWINDOWHOST_H */
