/*               Q G O B O L C O N T E X T M A N A G E R . H
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 */
/** @file QgObolContextManager.h */

#ifndef QGED_OBOL_CONTEXT_MANAGER_H
#define QGED_OBOL_CONTEXT_MANAGER_H

#include "common.h"

#include <memory>

#include <QGuiApplication>
#include <QOffscreenSurface>
#include <QOpenGLContext>
#include <QSurfaceFormat>

#include <Inventor/SoDB.h>

// Qt owns the on-screen context. Obol may also request an offscreen
// context for the same provider while a different quadrant is current.
class QgObolContextManager final : public SoDB::ContextManager {
    struct Context {
	QOffscreenSurface surface;
	QOpenGLContext gl;
	QOpenGLContext *previous = nullptr;
	QSurface *previousSurface = nullptr;
    };

    public:
	static QSurfaceFormat format()
	{
	    QSurfaceFormat fmt = QSurfaceFormat::defaultFormat();
	    fmt.setRenderableType(QSurfaceFormat::OpenGL);
	    fmt.setDepthBufferSize(24);
	    fmt.setStencilBufferSize(8);
	    // The Qt compositor already paces presentation.
	    fmt.setSwapInterval(0);
	    return fmt;
	}

	void *createOffscreenContext(unsigned int, unsigned int) override
	{
	    auto ctx = std::make_unique<Context>();
	    ctx->gl.setFormat(format());
	    auto *share = QOpenGLContext::globalShareContext();
	    ctx->gl.setShareContext(share ? share : QOpenGLContext::currentContext());
	    if (!ctx->gl.create() || ctx->gl.isOpenGLES())
		return nullptr;
	    ctx->surface.setFormat(ctx->gl.format());
	    ctx->surface.create();
	    return ctx->surface.isValid() ? ctx.release() : nullptr;
	}

	SbBool makeContextCurrent(void *handle) override
	{
	    auto &ctx = *static_cast<Context *>(handle);
	    ctx.previous = QOpenGLContext::currentContext();
	    ctx.previousSurface = ctx.previous ? ctx.previous->surface() : nullptr;
	    return ctx.gl.makeCurrent(&ctx.surface);
	}

	void restorePreviousContext(void *handle) override
	{
	    auto &ctx = *static_cast<Context *>(handle);
	    if (ctx.previous && ctx.previousSurface)
		ctx.previous->makeCurrent(ctx.previousSurface);
	    else
		ctx.gl.doneCurrent();
	}

	void destroyContext(void *handle) override
	{
	    delete static_cast<Context *>(handle);
	}

	void *getProcAddress(const char *name) override
	{
	    auto *gl = QOpenGLContext::currentContext();
	    return gl && name ? reinterpret_cast<void *>(gl->getProcAddress(name)) : nullptr;
	}

	bool available()
	{
	    // These Qt platform plugins cannot composite a QOpenGLWidget,
	    // even on systems where they can create an offscreen context.
	    const auto platform = QGuiApplication::platformName();
	    if (platform == "offscreen" || platform == "minimal")
		return false;
	    auto *ctx = createOffscreenContext(1, 1);
	    if (!ctx)
		return false;
	    const bool usable = makeContextCurrent(ctx);
	    if (usable)
		restorePreviousContext(ctx);
	    destroyContext(ctx);
	    return usable;
	}
};

#endif
