/*                        F B S E R V . C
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
/** @addtogroup libimgstream */
/** @{ */
/**
 *
 * A framebuffer server object contains the attributes and
 * methods for implementing an fbserv. This code was developed
 * in large part by modifying the stand-alone version of fbserv.
 */
/** @} */

#include "common.h"

#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include "bio.h"
#include "bnetwork.h"

#include "bu/str.h"
#include "bu/log.h"
#include "bu/vls.h"
#include "bu/datetime.h"
#include "imgstream/fbserv.h"
#include "pkg.h"

/* Enable TLS server-side functions */
#define IMGSTREAM_FBSERV_TLS_IMPL
#define IMGSTREAM_FBSERV_TLS_SERVER_CTX
#include "fbserv_tls.h"

#define IMGSTREAM_FBSERV_MAX_PORT_TRIES 100
#define IMGSTREAM_FBSERV_RGB_PIXEL_SIZE 3

void *
imgstream_fbs_tls_server_context_create(const char *certfile, const char *keyfile)
{
#ifdef HAVE_OPENSSL_SSL_H
    return (void *)imgstream_fbserv_tls_server_ctx(certfile, keyfile);
#else
    (void)certfile;
    (void)keyfile;
    return NULL;
#endif
}

void
imgstream_fbs_tls_server_context_destroy(void *ctx)
{
#ifdef HAVE_OPENSSL_SSL_H
    if (ctx)
	SSL_CTX_free((SSL_CTX *)ctx);
#else
    (void)ctx;
#endif
}


int
imgstream_fbs_tls_server_sha256(void *ctx,
	char fingerprint[IMGSTREAM_FBSERV_AUTH_TOKEN_LEN + 1])
{
#ifdef HAVE_OPENSSL_SSL_H
    return imgstream_fbserv_tls_server_fingerprint((SSL_CTX *)ctx, fingerprint) ==
	IMGSTREAM_FBSERV_TLS_OK ? BRLCAD_OK : BRLCAD_ERROR;
#else
    (void)ctx;
    if (fingerprint)
	fingerprint[0] = '\0';
    return BRLCAD_ERROR;
#endif
}

static struct imgstream_fbserv_obj *
_fbs_conn_obj(struct pkg_conn *pcp)
{
    struct imgstream_fbserv_client *fbscp;
    if (!pcp || !pcp->pkc_server_data)
	return NULL;
    fbscp = (struct imgstream_fbserv_client *)pcp->pkc_server_data;
    return fbscp->fbsc_fbsp;
}

static int
imgstream_fbs_has_framebuffer(const struct imgstream_fbserv_obj *fbsp)
{

    return imgstream_fbserv_framebuffer_backend_installed(fbsp);
}

static int
imgstream_fbs_fb_info(struct imgstream_fbserv_obj *fbsp, struct imgstream_fbserv_fb_info *info)
{
    if (!fbsp || !info)
	return -1;
    return imgstream_fbserv_backend_info(fbsp, info);
}

static int
imgstream_fbs_fb_clear(struct imgstream_fbserv_obj *fbsp, const unsigned char rgb[3])
{
    return imgstream_fbserv_backend_clear(fbsp, rgb);
}

static ssize_t
imgstream_fbs_fb_read(struct imgstream_fbserv_obj *fbsp, int x, int y, unsigned char *rgb, size_t count)
{
    return imgstream_fbserv_backend_read(fbsp, x, y, rgb, count);
}

static ssize_t
imgstream_fbs_fb_write(struct imgstream_fbserv_obj *fbsp, int x, int y, const unsigned char *rgb, size_t count)
{
    return imgstream_fbserv_backend_write(fbsp, x, y, rgb, count);
}

static int
imgstream_fbs_fb_readrect(struct imgstream_fbserv_obj *fbsp, int xmin, int ymin, int width, int height, unsigned char *rgb)
{
    return imgstream_fbserv_backend_readrect(fbsp, xmin, ymin, width, height, rgb);
}

static int
imgstream_fbs_fb_writerect(struct imgstream_fbserv_obj *fbsp, int xmin, int ymin, int width, int height, const unsigned char *rgb)
{
    return imgstream_fbserv_backend_writerect(fbsp, xmin, ymin, width, height, rgb);
}

static int
imgstream_fbs_fb_bwreadrect(struct imgstream_fbserv_obj *fbsp, int xmin, int ymin, int width, int height, unsigned char *bw)
{
    return imgstream_fbserv_backend_bwreadrect(fbsp, xmin, ymin, width, height, bw);
}

static int
imgstream_fbs_fb_bwwriterect(struct imgstream_fbserv_obj *fbsp, int xmin, int ymin, int width, int height, const unsigned char *bw)
{
    return imgstream_fbserv_backend_bwwriterect(fbsp, xmin, ymin, width, height, bw);
}

static int
imgstream_fbs_fb_cursor(struct imgstream_fbserv_obj *fbsp, int mode, int x, int y)
{
    return imgstream_fbserv_backend_cursor(fbsp, mode, x, y);
}

static int
imgstream_fbs_fb_getcursor(struct imgstream_fbserv_obj *fbsp, int *mode, int *x, int *y)
{
    return imgstream_fbserv_backend_getcursor(fbsp, mode, x, y);
}

static int
imgstream_fbs_fb_setcursor(struct imgstream_fbserv_obj *fbsp, const unsigned char *bits, int xbits, int ybits, int xorig, int yorig)
{
    return imgstream_fbserv_backend_setcursor(fbsp, bits, xbits, ybits, xorig, yorig);
}

static int
imgstream_fbs_fb_scursor(struct imgstream_fbserv_obj *fbsp, int mode, int x, int y)
{
    return imgstream_fbserv_backend_scursor(fbsp, mode, x, y);
}

static int
imgstream_fbs_fb_window(struct imgstream_fbserv_obj *fbsp, int xcenter, int ycenter)
{
    return imgstream_fbserv_backend_window(fbsp, xcenter, ycenter);
}

static int
imgstream_fbs_fb_zoom(struct imgstream_fbserv_obj *fbsp, int xzoom, int yzoom)
{
    return imgstream_fbserv_backend_zoom(fbsp, xzoom, yzoom);
}

static int
imgstream_fbs_fb_view(struct imgstream_fbserv_obj *fbsp, int xcenter, int ycenter, int xzoom, int yzoom)
{
    return imgstream_fbserv_backend_view(fbsp, xcenter, ycenter, xzoom, yzoom);
}

static int
imgstream_fbs_fb_getview(struct imgstream_fbserv_obj *fbsp, int *xcenter, int *ycenter, int *xzoom, int *yzoom)
{
    return imgstream_fbserv_backend_getview(fbsp, xcenter, ycenter, xzoom, yzoom);
}

static int
imgstream_fbs_fb_rmap(struct imgstream_fbserv_obj *fbsp, struct imgstream_fbserv_colormap *cmap)
{
    return imgstream_fbserv_backend_rmap(fbsp, cmap);
}

static int
imgstream_fbs_fb_wmap(struct imgstream_fbserv_obj *fbsp, const struct imgstream_fbserv_colormap *cmap)
{
    return imgstream_fbserv_backend_wmap(fbsp, cmap);
}

static int
imgstream_fbs_fb_flush(struct imgstream_fbserv_obj *fbsp)
{
    return imgstream_fbserv_backend_flush(fbsp);
}

static int
imgstream_fbs_fb_poll(struct imgstream_fbserv_obj *fbsp)
{
    return imgstream_fbserv_backend_poll(fbsp);
}

static int
imgstream_fbs_fb_help(struct imgstream_fbserv_obj *fbsp)
{
    return imgstream_fbserv_backend_help(fbsp);
}

int
imgstream_fbs_client_transport_ready(const struct imgstream_fbserv_obj *fbsp, int client_id)
{
    const struct imgstream_fbserv_client *client;

    if (!fbsp || client_id < 0 || client_id >= MAX_CLIENTS)
	return 0;
    client = &fbsp->imgstream_fbs_clients[client_id];
    return client->fbsc_tls_state == IMGSTREAM_FBS_TLS_PLAIN ||
	client->fbsc_tls_state == IMGSTREAM_FBS_TLS_READY;
}


int
imgstream_fbs_client_tls_step(struct imgstream_fbserv_obj *fbsp, int client_id)
{
    struct imgstream_fbserv_client *client;
    int status;

    if (!fbsp || client_id < 0 || client_id >= MAX_CLIENTS)
	return PKG_TLS_ERR;
    client = &fbsp->imgstream_fbs_clients[client_id];
    if (!client->fbsc_pkg || client->fbsc_pkg == PKC_NULL)
	return PKG_TLS_ERR;
    if (imgstream_fbs_client_transport_ready(fbsp, client_id))
	return PKG_TLS_OK;
    if (bu_gettime() >= client->fbsc_tls_deadline) {
	client->fbsc_pending_drop = 1;
	return PKG_TLS_ERR;
    }
    if (client->fbsc_tls_state == IMGSTREAM_FBS_TLS_NEGOTIATING)
	return PKG_TLS_PENDING;

    status = pkg_tls_accept_step((pkg_tls_ctx_t *)fbsp->imgstream_fbs_pkg_tls_ctx,
	    client->fbsc_pkg, NULL, NULL, 0);
    if (status == PKG_TLS_OK)
	client->fbsc_tls_state = IMGSTREAM_FBS_TLS_READY;
    else if (status == PKG_TLS_ERR)
	client->fbsc_pending_drop = 1;
    return status;
}


int
imgstream_fbs_tls_enable(struct imgstream_fbserv_obj *fbsp, const char *certfile,
	const char *keyfile)
{
    pkg_tls_ctx_t *ctx;

    if (!fbsp || !pkg_tls_available() || fbsp->imgstream_fbs_pkg_tls_ctx)
	return BRLCAD_ERROR;
    ctx = pkg_tls_server_ctx(certfile, keyfile);
    if (!ctx)
	return BRLCAD_ERROR;
    if (!pkg_tls_server_fingerprint(ctx, fbsp->imgstream_fbs_tls_fingerprint,
	    sizeof(fbsp->imgstream_fbs_tls_fingerprint))) {
	pkg_tls_ctx_free(ctx);
	return BRLCAD_ERROR;
    }
    fbsp->imgstream_fbs_pkg_tls_ctx = (void *)ctx;
    return BRLCAD_OK;
}


void
imgstream_fbs_tls_disable(struct imgstream_fbserv_obj *fbsp)
{
    if (!fbsp)
	return;
    if (fbsp->imgstream_fbs_pkg_tls_ctx)
	pkg_tls_ctx_free((pkg_tls_ctx_t *)fbsp->imgstream_fbs_pkg_tls_ctx);
    fbsp->imgstream_fbs_pkg_tls_ctx = NULL;
    fbsp->imgstream_fbs_tls_fingerprint[0] = '\0';
}


const char *
imgstream_fbs_tls_fingerprint(const struct imgstream_fbserv_obj *fbsp)
{
    if (!fbsp || !fbsp->imgstream_fbs_pkg_tls_ctx || !fbsp->imgstream_fbs_tls_fingerprint[0])
	return NULL;
    return fbsp->imgstream_fbs_tls_fingerprint;
}


void
imgstream_fbs_drop_client(struct imgstream_fbserv_obj *fbsp, int sub)
{
    if (!fbsp || sub < 0 || sub >= MAX_CLIENTS)
	return;

    if (fbsp->imgstream_fbs_clients[sub].fbsc_pkg != PKC_NULL) {
	pkg_close(fbsp->imgstream_fbs_clients[sub].fbsc_pkg);
	fbsp->imgstream_fbs_clients[sub].fbsc_pkg = PKC_NULL;
    }

    if (fbsp->imgstream_fbs_clients[sub].fbsc_fd != 0) {
	/* Use the IPC-specific close handler if the client was opened via IPC
	 * and the caller registered one; otherwise fall back to the generic
	 * TCP close handler. */
	if (fbsp->imgstream_fbs_clients[sub].fbsc_is_ipc && fbsp->imgstream_fbs_close_ipc_client_handler)
	    (*fbsp->imgstream_fbs_close_ipc_client_handler)(fbsp, sub);
	else if (fbsp->imgstream_fbs_close_client_handler)
	    (*fbsp->imgstream_fbs_close_client_handler)(fbsp, sub);
	fbsp->imgstream_fbs_clients[sub].fbsc_fd = 0;
    }
    fbsp->imgstream_fbs_clients[sub].fbsc_auth_ok = 0;
    fbsp->imgstream_fbs_clients[sub].fbsc_pending_drop = 0;
    fbsp->imgstream_fbs_clients[sub].fbsc_is_ipc = 0;
    fbsp->imgstream_fbs_clients[sub].fbsc_tls_state = IMGSTREAM_FBS_TLS_PLAIN;
    fbsp->imgstream_fbs_clients[sub].fbsc_tls_deadline = 0;
    fbsp->imgstream_fbs_clients[sub].fbsc_tls_handler = NULL;
}


/**
 * Guard for data-op handlers: check auth + non-NULL framebuffer.
 * Returns 0 on success.  On failure sends a -1 reply, schedules a
 * deferred drop when auth fails, frees buf, and returns -1.
 */
static int
imgstream_fbs_data_guard(struct pkg_conn *pcp, char *buf)
{
    char erbuf[NET_LONG_LEN+1];
    struct imgstream_fbserv_client *fbscp;
    struct imgstream_fbserv_obj *fbsp;

    if (!pcp || !pcp->pkc_server_data) {
	if (buf) (void)free(buf);
	return -1;
    }
    fbscp = (struct imgstream_fbserv_client *)pcp->pkc_server_data;
    fbsp  = fbscp->fbsc_fbsp;

    if (!imgstream_fbs_client_transport_ready(fbsp, (int)(fbscp - fbsp->imgstream_fbs_clients))) {
	fbscp->fbsc_pending_drop = 1;
	if (buf) (void)free(buf);
	return -1;
    }

    if (fbsp && fbsp->imgstream_fbs_require_auth && !fbscp->fbsc_auth_ok) {
	bu_log("fbserv: unauthenticated data request (type %d) rejected\n",
	       pcp->pkc_type);
	(void)pkg_plong(erbuf, -1);
	pkg_send(MSG_RETURN, erbuf, NET_LONG_LEN, pcp);
	fbscp->fbsc_pending_drop = 1;
	if (buf) (void)free(buf);
	return -1;
    }

    if (!imgstream_fbs_has_framebuffer(fbsp)) {
	bu_log("fbserv: data request (type %d) with null framebuffer\n",
	       pcp->pkc_type);
	(void)pkg_plong(erbuf, -1);
	pkg_send(MSG_RETURN, erbuf, NET_LONG_LEN, pcp);
	if (buf) (void)free(buf);
	return -1;
    }

    return 0;
}


/*
 * This is where we go for message types we don't understand.
 */
static void
imgstream_fbs_rfbunknown(struct pkg_conn *pcp, char *buf)
{
    struct imgstream_fbserv_client *fbscp = pcp ?
	(struct imgstream_fbserv_client *)pcp->pkc_server_data : NULL;

    if (fbscp && fbscp->fbsc_fbsp && !imgstream_fbs_client_transport_ready(fbscp->fbsc_fbsp,
	    (int)(fbscp - fbscp->fbsc_fbsp->imgstream_fbs_clients))) {
	fbscp->fbsc_pending_drop = 1;
	if (buf) (void)free(buf);
	return;
    }
    bu_log("fbserv: unable to handle message type %d\n", pcp->pkc_type);
    if (buf) {
	(void)free(buf);
    }
}


/******** Here's where the hooks lead *********/

/**
 * MSG_FBAUTH — session token authentication.
 *
 * The client sends a IMGSTREAM_FBSERV_AUTH_TOKEN_LEN-byte hex token string.
 * If it matches the server's session token the connection is marked
 * authenticated and all subsequent requests are allowed.  If the token
 * is wrong the connection is closed immediately.
 *
 * Old clients that do not send MSG_FBAUTH are still accepted unless
 * the server is running in strict mode (imgstream_fbs_require_auth != 0).
 */
static void
imgstream_fbs_rfbauth(struct pkg_conn *pcp, char *buf)
{
    struct imgstream_fbserv_client *fbscp;
    struct imgstream_fbserv_obj *fbsp;
    char provided[IMGSTREAM_FBSERV_AUTH_TOKEN_LEN + 1] = {0};

    if (!pcp || !pcp->pkc_server_data) {
	if (buf) (void)free(buf);
	return;
    }

    fbscp = (struct imgstream_fbserv_client *)pcp->pkc_server_data;
    fbsp = fbscp->fbsc_fbsp;

    if (!fbsp || !imgstream_fbs_client_transport_ready(fbsp, (int)(fbscp - fbsp->imgstream_fbs_clients))) {
	fbscp->fbsc_pending_drop = 1;
	if (buf) (void)free(buf);
	return;
    }

    if (fbsp->imgstream_fbs_auth_token[0] == '\0') {
	/* A strict server without a configured token must fail closed. */
	if (fbsp && fbsp->imgstream_fbs_require_auth)
	    fbscp->fbsc_pending_drop = 1;
	else
	    fbscp->fbsc_auth_ok = 1;
	if (buf) (void)free(buf);
	return;
    }

    if (buf && pcp->pkc_len == IMGSTREAM_FBSERV_AUTH_TOKEN_LEN) {
	memcpy(provided, buf, IMGSTREAM_FBSERV_AUTH_TOKEN_LEN);
	provided[IMGSTREAM_FBSERV_AUTH_TOKEN_LEN] = '\0';
    }

    if (imgstream_fbserv_verify_token(provided, fbsp->imgstream_fbs_auth_token)) {
	fbscp->fbsc_auth_ok = 1;
    } else {
	bu_log("fbserv: MSG_FBAUTH token mismatch from client — dropping\n");
	/* Use deferred drop: pkg_process still holds a reference to pcp.
	 * Setting fbsc_pending_drop causes imgstream_fbs_existing_client_handler to
	 * call imgstream_fbs_drop_client() after pkg_process() returns. */
	fbscp->fbsc_pending_drop = 1;
    }

    if (buf) (void)free(buf);
}


static void
imgstream_fbs_rfbopen(struct pkg_conn *pcp, char *buf)
{
    struct imgstream_fbserv_client *fbscp;
    struct imgstream_fbserv_obj *fbsp;
    struct imgstream_fbserv_fb_info info;
    char rbuf[5*NET_LONG_LEN+1] = {0};
    int want;

    /* Auth check: if the server requires authentication and this
     * connection has not sent a valid MSG_FBAUTH, reject with an
     * error return code and close the connection. */
    if (pcp && pcp->pkc_server_data) {
	fbscp = (struct imgstream_fbserv_client *)pcp->pkc_server_data;
	fbsp  = fbscp->fbsc_fbsp;
	if (!fbsp || !imgstream_fbs_client_transport_ready(fbsp, (int)(fbscp - fbsp->imgstream_fbs_clients)) ||
	    (fbsp->imgstream_fbs_require_auth && !fbscp->fbsc_auth_ok)) {
	    bu_log("fbserv: unauthenticated MSG_FBOPEN rejected (strict mode)\n");
	    (void)pkg_plong(&rbuf[0*NET_LONG_LEN], -1);	/* failure */
	    (void)pkg_plong(&rbuf[1*NET_LONG_LEN], 0);
	    (void)pkg_plong(&rbuf[2*NET_LONG_LEN], 0);
	    (void)pkg_plong(&rbuf[3*NET_LONG_LEN], 0);
	    (void)pkg_plong(&rbuf[4*NET_LONG_LEN], 0);
	    pkg_send(MSG_RETURN, rbuf, 5*NET_LONG_LEN, pcp);
	    /* Deferred drop: pkg_process still holds pcp; close after return */
	    fbscp->fbsc_pending_drop = 1;
	    if (buf) (void)free(buf);
	    return;
	}
    }
    fbsp = _fbs_conn_obj(pcp);
    if (imgstream_fbs_fb_info(fbsp, &info) != 0) {
	(void)pkg_plong(&rbuf[0*NET_LONG_LEN], -1);
	(void)pkg_plong(&rbuf[1*NET_LONG_LEN], 0);
	(void)pkg_plong(&rbuf[2*NET_LONG_LEN], 0);
	(void)pkg_plong(&rbuf[3*NET_LONG_LEN], 0);
	(void)pkg_plong(&rbuf[4*NET_LONG_LEN], 0);
	pkg_send(MSG_RETURN, rbuf, 5*NET_LONG_LEN, pcp);
	if (buf) (void)free(buf);
	return;
    }

    /* Don't really open a new framebuffer --- use existing one */
    (void)pkg_plong(&rbuf[0*NET_LONG_LEN], 0);	/* ret */
    (void)pkg_plong(&rbuf[1*NET_LONG_LEN], info.max_width);
    (void)pkg_plong(&rbuf[2*NET_LONG_LEN], info.max_height);
    (void)pkg_plong(&rbuf[3*NET_LONG_LEN], info.width);
    (void)pkg_plong(&rbuf[4*NET_LONG_LEN], info.height);

    want = 5*NET_LONG_LEN;
    if (pkg_send(MSG_RETURN, rbuf, want, pcp) != want)
	bu_log("pkg_send fb_open reply\n");

    if (buf) {
	(void)free(buf);
    }
}


void
imgstream_fbs_rfbclose(struct pkg_conn *pcp, char *buf)
{
    struct imgstream_fbserv_obj *fbsp;
    char rbuf[NET_LONG_LEN+1] = {0};

    if (imgstream_fbs_data_guard(pcp, buf) < 0) return;
    fbsp = _fbs_conn_obj(pcp);

    /*
     * We are playing FB server so we don't really close the frame
     * buffer.  We should flush output however.
     */
    (void)imgstream_fbs_fb_flush(fbsp);
    (void)pkg_plong(&rbuf[0], 0);		/* return success */

    /* Don't check for errors, linger mode or other events may have
     * already closed down all the file descriptors.  If communication
     * has broken, other end will know we are gone.
     */
    (void)pkg_send(MSG_RETURN, rbuf, NET_LONG_LEN, pcp);

    if (buf) {
	(void)free(buf);
    }
}


void
imgstream_fbs_rfbfree(struct pkg_conn *pcp, char *buf)
{
    char rbuf[NET_LONG_LEN+1] = {0};

    if (imgstream_fbs_data_guard(pcp, buf) < 0) return;
    /* Don't really free framebuffer */
    if (pkg_send(MSG_RETURN, rbuf, NET_LONG_LEN, pcp) != NET_LONG_LEN)
	bu_log("pkg_send fb_free reply\n");

    if (buf) {
	(void)free(buf);
    }
}


void
imgstream_fbs_rfbclear(struct pkg_conn *pcp, char *buf)
{
    struct imgstream_fbserv_obj *fbsp;
    unsigned char bg[IMGSTREAM_FBSERV_RGB_PIXEL_SIZE];
    char rbuf[NET_LONG_LEN+1] = {0};

    if (!buf) {
	bu_log("fbs_rfbclear: null buffer\n");
	return;
    }
    if (imgstream_fbs_data_guard(pcp, buf) < 0) return;
    fbsp = _fbs_conn_obj(pcp);

    bg[0] = buf[0];
    bg[1] = buf[1];
    bg[2] = buf[2];

    (void)pkg_plong(rbuf, imgstream_fbs_fb_clear(fbsp, bg));
    pkg_send(MSG_RETURN, rbuf, NET_LONG_LEN, pcp);

    (void)free(buf);
}


void
imgstream_fbs_rfbread(struct pkg_conn *pcp, char *buf)
{
    int x, y;
    size_t num;
    int ret;
    static unsigned char *scanbuf = NULL;
    static size_t buflen = 0;
    struct imgstream_fbserv_obj *fbsp;

    if (!buf) {
	bu_log("fbs_rfbread: null buffer\n");
	return;
    }
    if (imgstream_fbs_data_guard(pcp, buf) < 0) return;
    fbsp = _fbs_conn_obj(pcp);

    x = pkg_glong(&buf[0*NET_LONG_LEN]);
    y = pkg_glong(&buf[1*NET_LONG_LEN]);
    num = (size_t)pkg_glong(&buf[2*NET_LONG_LEN]);

    if (num * IMGSTREAM_FBSERV_RGB_PIXEL_SIZE > buflen) {
	if (scanbuf != NULL)
	    free((char *)scanbuf);
	buflen = num * IMGSTREAM_FBSERV_RGB_PIXEL_SIZE;
	if (buflen < 1024 * IMGSTREAM_FBSERV_RGB_PIXEL_SIZE)
	    buflen = 1024 * IMGSTREAM_FBSERV_RGB_PIXEL_SIZE;
	if ((scanbuf = (unsigned char *)malloc(buflen)) == NULL) {
	    bu_log("fb_read: malloc failed!\n");
	    (void)free(buf);
	    buflen = 0;
	    return;
	}
    }

    ret = imgstream_fbs_fb_read(fbsp, x, y, scanbuf, num);
    if (ret < 0) ret = 0;		/* map error indications */
    /* sending a 0-length package indicates error */
    pkg_send(MSG_RETURN, (char *)scanbuf, ret * IMGSTREAM_FBSERV_RGB_PIXEL_SIZE, pcp);
    (void)free(buf);
}


void
imgstream_fbs_rfbwrite(struct pkg_conn *pcp, char *buf)
{
    long x, y, num;
    char rbuf[NET_LONG_LEN+1] = {0};
    int ret;
    int type;
    struct imgstream_fbserv_obj *fbsp;

    if (!buf) {
	bu_log("fbs_rfbwrite: null buffer\n");
	return;
    }
    if (imgstream_fbs_data_guard(pcp, buf) < 0) return;
    fbsp = _fbs_conn_obj(pcp);

    x = pkg_glong(&buf[0*NET_LONG_LEN]);
    y = pkg_glong(&buf[1*NET_LONG_LEN]);
    num = pkg_glong(&buf[2*NET_LONG_LEN]);
    type = pcp->pkc_type;
    ret = imgstream_fbs_fb_write(fbsp, x, y, (unsigned char *)&buf[3*NET_LONG_LEN], (size_t)num);

    if (type < MSG_NORETURN) {
	(void)pkg_plong(&rbuf[0*NET_LONG_LEN], ret);
	pkg_send(MSG_RETURN, rbuf, NET_LONG_LEN, pcp);
    }
    (void)free(buf);
}


void
imgstream_fbs_rfbreadrect(struct pkg_conn *pcp, char *buf)
{
    int xmin, ymin;
    int width, height;
    size_t num;
    int ret;
    static unsigned char *scanbuf = NULL;
    static size_t buflen = 0;
    struct imgstream_fbserv_obj *fbsp;

    if (!buf) {
	bu_log("fbs_rfbreadrect: null buffer\n");
	return;
    }
    if (imgstream_fbs_data_guard(pcp, buf) < 0) return;
    fbsp = _fbs_conn_obj(pcp);

    xmin = pkg_glong(&buf[0*NET_LONG_LEN]);
    ymin = pkg_glong(&buf[1*NET_LONG_LEN]);
    width = pkg_glong(&buf[2*NET_LONG_LEN]);
    height = pkg_glong(&buf[3*NET_LONG_LEN]);
    num = width * height;

    if (num * IMGSTREAM_FBSERV_RGB_PIXEL_SIZE > buflen) {
	if (scanbuf != NULL)
	    free((char *)scanbuf);
	buflen = num * IMGSTREAM_FBSERV_RGB_PIXEL_SIZE;
	if (buflen < 1024 * IMGSTREAM_FBSERV_RGB_PIXEL_SIZE)
	    buflen = 1024 * IMGSTREAM_FBSERV_RGB_PIXEL_SIZE;
	if ((scanbuf = (unsigned char *)malloc(buflen)) == NULL) {
	    bu_log("fb_read: malloc failed!\n");
	    (void)free(buf);
	    buflen = 0;
	    return;
	}
    }

    ret = imgstream_fbs_fb_readrect(fbsp, xmin, ymin, width, height, scanbuf);
    if (ret < 0) ret = 0;		/* map error indications */
    /* sending a 0-length package indicates error */
    pkg_send(MSG_RETURN, (char *)scanbuf, ret * IMGSTREAM_FBSERV_RGB_PIXEL_SIZE, pcp);
    (void)free(buf);
}


void
imgstream_fbs_rfbwriterect(struct pkg_conn *pcp, char *buf)
{
    int x, y;
    int width, height;
    char rbuf[NET_LONG_LEN+1] = {0};
    int ret;
    int type;
    struct imgstream_fbserv_obj *fbsp;

    if (!buf) {
	bu_log("fbs_rfbwriterect: null buffer\n");
	return;
    }
    if (imgstream_fbs_data_guard(pcp, buf) < 0) return;
    fbsp = _fbs_conn_obj(pcp);

    x = pkg_glong(&buf[0*NET_LONG_LEN]);
    y = pkg_glong(&buf[1*NET_LONG_LEN]);
    width = pkg_glong(&buf[2*NET_LONG_LEN]);
    height = pkg_glong(&buf[3*NET_LONG_LEN]);

    type = pcp->pkc_type;
    ret = imgstream_fbs_fb_writerect(fbsp, x, y, width, height,
	    (unsigned char *)&buf[4*NET_LONG_LEN]);

    if (type < MSG_NORETURN) {
	(void)pkg_plong(&rbuf[0*NET_LONG_LEN], ret);
	pkg_send(MSG_RETURN, rbuf, NET_LONG_LEN, pcp);
    }
    (void)free(buf);
}


void
imgstream_fbs_rfbbwreadrect(struct pkg_conn *pcp, char *buf)
{
    int xmin, ymin;
    int width, height;
    int num;
    int ret;
    static unsigned char *scanbuf = NULL;
    static int buflen = 0;
    struct imgstream_fbserv_obj *fbsp;

    if (!buf) {
	bu_log("fbs_rfbbwreadrect: null buffer\n");
	return;
    }
    if (imgstream_fbs_data_guard(pcp, buf) < 0) return;
    fbsp = _fbs_conn_obj(pcp);

    xmin = pkg_glong(&buf[0*NET_LONG_LEN]);
    ymin = pkg_glong(&buf[1*NET_LONG_LEN]);
    width = pkg_glong(&buf[2*NET_LONG_LEN]);
    height = pkg_glong(&buf[3*NET_LONG_LEN]);
    num = width * height;

    if (num > buflen) {
	if (scanbuf != NULL)
	    free((char *)scanbuf);
	buflen = num;
	if (buflen < 1024)
	    buflen = 1024;
	if ((scanbuf = (unsigned char *)malloc(buflen)) == NULL) {
	    bu_log("fbs_rfbbwreadrect: malloc failed!\n");
	    (void)free(buf);
	    buflen = 0;
	    return;
	}
    }

    ret = imgstream_fbs_fb_bwreadrect(fbsp, xmin, ymin, width, height, scanbuf);
    if (ret < 0) ret = 0;		/* map error indications */
    /* sending a 0-length package indicates error */
    pkg_send(MSG_RETURN, (char *)scanbuf, ret, pcp);
    (void)free(buf);
}


void
imgstream_fbs_rfbbwwriterect(struct pkg_conn *pcp, char *buf)
{
    int x, y;
    int width, height;
    char rbuf[NET_LONG_LEN+1] = {0};
    int ret;
    int type;
    struct imgstream_fbserv_obj *fbsp;

    if (!buf) {
	bu_log("fbs_rfbbwwriterect: null buffer\n");
	return;
    }
    if (imgstream_fbs_data_guard(pcp, buf) < 0) return;
    fbsp = _fbs_conn_obj(pcp);

    x = pkg_glong(&buf[0*NET_LONG_LEN]);
    y = pkg_glong(&buf[1*NET_LONG_LEN]);
    width = pkg_glong(&buf[2*NET_LONG_LEN]);
    height = pkg_glong(&buf[3*NET_LONG_LEN]);

    type = pcp->pkc_type;
    ret = imgstream_fbs_fb_bwwriterect(fbsp, x, y, width, height,
	    (unsigned char *)&buf[4*NET_LONG_LEN]);

    if (type < MSG_NORETURN) {
	(void)pkg_plong(&rbuf[0*NET_LONG_LEN], ret);
	pkg_send(MSG_RETURN, rbuf, NET_LONG_LEN, pcp);
    }
    (void)free(buf);
}


void
imgstream_fbs_rfbcursor(struct pkg_conn *pcp, char *buf)
{
    int mode, x, y;
    char rbuf[NET_LONG_LEN+1] = {0};
    struct imgstream_fbserv_obj *fbsp;

    if (!buf) {
	bu_log("fbs_rfbcursor: null buffer\n");
	return;
    }
    if (imgstream_fbs_data_guard(pcp, buf) < 0) return;
    fbsp = _fbs_conn_obj(pcp);

    mode = pkg_glong(&buf[0*NET_LONG_LEN]);
    x = pkg_glong(&buf[1*NET_LONG_LEN]);
    y = pkg_glong(&buf[2*NET_LONG_LEN]);

    (void)pkg_plong(&rbuf[0], imgstream_fbs_fb_cursor(fbsp, mode, x, y));
    pkg_send(MSG_RETURN, rbuf, NET_LONG_LEN, pcp);
    (void)free(buf);
}


void
imgstream_fbs_rfbgetcursor(struct pkg_conn *pcp, char *buf)
{
    int ret;
    int mode, x, y;
    char rbuf[4*NET_LONG_LEN+1] = {0};
    struct imgstream_fbserv_obj *fbsp;

    if (imgstream_fbs_data_guard(pcp, buf) < 0) return;
    fbsp = _fbs_conn_obj(pcp);
    ret = imgstream_fbs_fb_getcursor(fbsp, &mode, &x, &y);
    (void)pkg_plong(&rbuf[0*NET_LONG_LEN], ret);
    (void)pkg_plong(&rbuf[1*NET_LONG_LEN], mode);
    (void)pkg_plong(&rbuf[2*NET_LONG_LEN], x);
    (void)pkg_plong(&rbuf[3*NET_LONG_LEN], y);
    pkg_send(MSG_RETURN, rbuf, 4*NET_LONG_LEN, pcp);

    if (buf) {
	(void)free(buf);
    }
}


void
imgstream_fbs_rfbsetcursor(struct pkg_conn *pcp, char *buf)
{
    char rbuf[NET_LONG_LEN+1] = {0};
    int ret;
    int xbits, ybits;
    int xorig, yorig;
    struct imgstream_fbserv_obj *fbsp;

    if (!buf) {
	bu_log("fbs_rfsetcursor: null buffer\n");
	return;
    }
    if (imgstream_fbs_data_guard(pcp, buf) < 0) return;
    fbsp = _fbs_conn_obj(pcp);

    xbits = pkg_glong(&buf[0*NET_LONG_LEN]);
    ybits = pkg_glong(&buf[1*NET_LONG_LEN]);
    xorig = pkg_glong(&buf[2*NET_LONG_LEN]);
    yorig = pkg_glong(&buf[3*NET_LONG_LEN]);

    ret = imgstream_fbs_fb_setcursor(fbsp, (unsigned char *)&buf[4*NET_LONG_LEN],
	    xbits, ybits, xorig, yorig);

    if (pcp->pkc_type < MSG_NORETURN) {
	(void)pkg_plong(&rbuf[0*NET_LONG_LEN], ret);
	pkg_send(MSG_RETURN, rbuf, NET_LONG_LEN, pcp);
    }
    (void)free(buf);
}


/*OLD*/
void
imgstream_fbs_rfbscursor(struct pkg_conn *pcp, char *buf)
{
    int mode, x, y;
    char rbuf[NET_LONG_LEN+1] = {0};
    struct imgstream_fbserv_obj *fbsp;

    if (!buf) {
	bu_log("fbs_rfbscursor: null buffer\n");
	return;
    }
    if (imgstream_fbs_data_guard(pcp, buf) < 0) return;
    fbsp = _fbs_conn_obj(pcp);

    mode = pkg_glong(&buf[0*NET_LONG_LEN]);
    x = pkg_glong(&buf[1*NET_LONG_LEN]);
    y = pkg_glong(&buf[2*NET_LONG_LEN]);

    (void)pkg_plong(&rbuf[0], imgstream_fbs_fb_scursor(fbsp, mode, x, y));
    pkg_send(MSG_RETURN, rbuf, NET_LONG_LEN, pcp);
    (void)free(buf);
}


/*OLD*/
void
imgstream_fbs_rfbwindow(struct pkg_conn *pcp, char *buf)
{
    int x, y;
    char rbuf[NET_LONG_LEN+1] = {0};
    struct imgstream_fbserv_obj *fbsp;

    if (!buf) {
	bu_log("fbs_rfbwindow: null buffer\n");
	return;
    }
    if (imgstream_fbs_data_guard(pcp, buf) < 0) return;
    fbsp = _fbs_conn_obj(pcp);

    x = pkg_glong(&buf[0*NET_LONG_LEN]);
    y = pkg_glong(&buf[1*NET_LONG_LEN]);

    (void)pkg_plong(&rbuf[0], imgstream_fbs_fb_window(fbsp, x, y));
    pkg_send(MSG_RETURN, rbuf, NET_LONG_LEN, pcp);

    (void)free(buf);
}


/*OLD*/
void
imgstream_fbs_rfbzoom(struct pkg_conn *pcp, char *buf)
{
    int x, y;
    char rbuf[NET_LONG_LEN+1] = {0};
    struct imgstream_fbserv_obj *fbsp;

    if (!buf) {
	bu_log("fbs_rfbzoom: null buffer\n");
	return;
    }
    if (imgstream_fbs_data_guard(pcp, buf) < 0) return;
    fbsp = _fbs_conn_obj(pcp);

    x = pkg_glong(&buf[0*NET_LONG_LEN]);
    y = pkg_glong(&buf[1*NET_LONG_LEN]);

    (void)pkg_plong(&rbuf[0], imgstream_fbs_fb_zoom(fbsp, x, y));
    pkg_send(MSG_RETURN, rbuf, NET_LONG_LEN, pcp);
    (void)free(buf);
}


void
imgstream_fbs_rfbview(struct pkg_conn *pcp, char *buf)
{
    int ret;
    int xcenter, ycenter, xzoom, yzoom;
    char rbuf[NET_LONG_LEN+1] = {0};
    struct imgstream_fbserv_obj *fbsp;

    if (!buf) {
	bu_log("fbs_rfbv: null buffer\n");
	return;
    }
    if (imgstream_fbs_data_guard(pcp, buf) < 0) return;
    fbsp = _fbs_conn_obj(pcp);

    xcenter = pkg_glong(&buf[0*NET_LONG_LEN]);
    ycenter = pkg_glong(&buf[1*NET_LONG_LEN]);
    xzoom = pkg_glong(&buf[2*NET_LONG_LEN]);
    yzoom = pkg_glong(&buf[3*NET_LONG_LEN]);

    ret = imgstream_fbs_fb_view(fbsp, xcenter, ycenter, xzoom, yzoom);
    (void)pkg_plong(&rbuf[0], ret);
    pkg_send(MSG_RETURN, rbuf, NET_LONG_LEN, pcp);
    (void)free(buf);
}


void
imgstream_fbs_rfbgetview(struct pkg_conn *pcp, char *buf)
{
    int ret;
    int xcenter, ycenter, xzoom, yzoom;
    char rbuf[5*NET_LONG_LEN+1] = {0};
    struct imgstream_fbserv_obj *fbsp;

    if (imgstream_fbs_data_guard(pcp, buf) < 0) return;
    fbsp = _fbs_conn_obj(pcp);
    ret = imgstream_fbs_fb_getview(fbsp, &xcenter, &ycenter, &xzoom, &yzoom);
    (void)pkg_plong(&rbuf[0*NET_LONG_LEN], ret);
    (void)pkg_plong(&rbuf[1*NET_LONG_LEN], xcenter);
    (void)pkg_plong(&rbuf[2*NET_LONG_LEN], ycenter);
    (void)pkg_plong(&rbuf[3*NET_LONG_LEN], xzoom);
    (void)pkg_plong(&rbuf[4*NET_LONG_LEN], yzoom);
    pkg_send(MSG_RETURN, rbuf, 5*NET_LONG_LEN, pcp);

    if (buf) {
	(void)free(buf);
    }
}


void
imgstream_fbs_rfbrmap(struct pkg_conn *pcp, char *buf)
{
    register int i;
    char rbuf[NET_LONG_LEN+1] = {0};
    struct imgstream_fbserv_colormap map;
    unsigned char cm[256*2*3];
    struct imgstream_fbserv_obj *fbsp;

    if (imgstream_fbs_data_guard(pcp, buf) < 0) return;
    fbsp = _fbs_conn_obj(pcp);
    (void)pkg_plong(&rbuf[0*NET_LONG_LEN], imgstream_fbs_fb_rmap(fbsp, &map));
    for (i = 0; i < 256; i++) {
	(void)pkg_pshort((char *)(cm+2*(0+i)), map.red[i]);
	(void)pkg_pshort((char *)(cm+2*(256+i)), map.green[i]);
	(void)pkg_pshort((char *)(cm+2*(512+i)), map.blue[i]);
    }
    pkg_send(MSG_DATA, (char *)cm, sizeof(cm), pcp);
    pkg_send(MSG_RETURN, rbuf, NET_LONG_LEN, pcp);

    if (buf) {
	(void)free(buf);
    }
}


/*
 * Accept a color map sent by the client, and write it to the
 * framebuffer.  Network format is to send each entry as a network
 * (IBM) order 2-byte short, 256 red shorts, followed by 256 green and
 * 256 blue, for a total of 3*256*2 bytes.
 */
void
imgstream_fbs_rfbwmap(struct pkg_conn *pcp, char *buf)
{
    int i;
    char rbuf[NET_LONG_LEN+1] = {0};
    long ret;
    struct imgstream_fbserv_colormap map;
    struct imgstream_fbserv_obj *fbsp;

    if (!buf) {
	bu_log("fbs_rfbwmap: null buffer\n");
	return;
    }
    if (imgstream_fbs_data_guard(pcp, buf) < 0) return;
    fbsp = _fbs_conn_obj(pcp);

    if (pcp->pkc_len == 0) {
	ret = imgstream_fbs_fb_wmap(fbsp, NULL);
    } else {
	for (i = 0; i < 256; i++) {
	    map.red[i] = pkg_gshort(buf+2*(0+i));
	    map.green[i] = pkg_gshort(buf+2*(256+i));
	    map.blue[i] = pkg_gshort(buf+2*(512+i));
	}
	ret = imgstream_fbs_fb_wmap(fbsp, &map);
    }
    (void)pkg_plong(&rbuf[0], ret);
    pkg_send(MSG_RETURN, rbuf, NET_LONG_LEN, pcp);
    (void)free(buf);
}


void
imgstream_fbs_rfbflush(struct pkg_conn *pcp, char *buf)
{
    int ret;
    char rbuf[NET_LONG_LEN+1] = {0};
    struct imgstream_fbserv_obj *fbsp;

    if (imgstream_fbs_data_guard(pcp, buf) < 0) return;
    fbsp = _fbs_conn_obj(pcp);
    ret = imgstream_fbs_fb_flush(fbsp);

    if (pcp->pkc_type < MSG_NORETURN) {
	(void)pkg_plong(rbuf, ret);
	pkg_send(MSG_RETURN, rbuf, NET_LONG_LEN, pcp);
    }

    if (buf) {
	(void)free(buf);
    }
}


void
imgstream_fbs_rfbpoll(struct pkg_conn *pcp, char *buf)
{
    struct imgstream_fbserv_obj *fbsp;

    if (imgstream_fbs_data_guard(pcp, buf) < 0) return;
    fbsp = _fbs_conn_obj(pcp);

    (void)imgstream_fbs_fb_poll(fbsp);
    if (buf) {
	(void)free(buf);
    }
}


/*
 * At one time at least we couldn't send a zero length PKG message
 * back and forth, so we receive a dummy long here.
 */
void
imgstream_fbs_rfbhelp(struct pkg_conn *pcp, char *buf)
{
    long ret;
    char rbuf[NET_LONG_LEN+1] = {0};
    struct imgstream_fbserv_obj *fbsp;

    if (!buf) {
	bu_log("fbs_rfbhelp: null buffer\n");
	return;
    }
    if (imgstream_fbs_data_guard(pcp, buf) < 0) return;
    fbsp = _fbs_conn_obj(pcp);

    (void)pkg_glong(&buf[0*NET_LONG_LEN]);

    ret = imgstream_fbs_fb_help(fbsp);
    (void)pkg_plong(&rbuf[0], ret);
    pkg_send(MSG_RETURN, rbuf, NET_LONG_LEN, pcp);
    (void)free(buf);
}


/**
 * Initialise fbsp->imgstream_fbs_auth_token for session authentication.
 *
 * If the FBSERV_TOKEN environment variable is already set to a valid
 * 64-hex-char token, that value is used directly.  This lets the
 * hosting application (MGED, qged, etc.) pre-supply a known token and
 * pass the same value to child processes (e.g. via setenv() before
 * fork/exec of rt).  Token authentication works regardless of whether
 * TLS is enabled — it provides session isolation even on plain TCP.
 *
 * If FBSERV_TOKEN is not set or is the wrong length, a fresh random
 * token is generated.
 *
 * Should be called before imgstream_fbs_open() so the token is ready for the
 * first connecting client.  Returns a pointer to fbsp->imgstream_fbs_auth_token.
 */
const char *
imgstream_fbs_generate_token(struct imgstream_fbserv_obj *fbsp)
{
    return imgstream_fbserv_obj_generate_token(fbsp);
}


int
imgstream_fbs_init(struct imgstream_fbserv_obj *fbsp)
{
    return imgstream_fbserv_obj_init(fbsp);
}


int
imgstream_fbs_set_backend(struct imgstream_fbserv_obj *fbsp,
	const struct imgstream_fbserv_fb_ops *ops,
	void *ctx)
{
    return imgstream_fbserv_set_backend(fbsp, ops, ctx);
}


void
imgstream_fbs_clear_backend(struct imgstream_fbserv_obj *fbsp)
{
    imgstream_fbserv_clear_backend(fbsp);
}


void
imgstream_fbs_set_transport(struct imgstream_fbserv_obj *fbsp, const struct imgstream_fbserv_transport_ops *ops)
{
    imgstream_fbserv_set_transport(fbsp, ops);
}


void
imgstream_fbs_clear_transport(struct imgstream_fbserv_obj *fbsp)
{
    imgstream_fbserv_clear_transport(fbsp);
}


int
imgstream_fbs_set_network_policy(struct imgstream_fbserv_obj *fbsp,
	enum imgstream_fbserv_network_policy policy)
{
    return imgstream_fbserv_obj_set_network_policy(fbsp, policy);
}


enum imgstream_fbserv_network_policy
imgstream_fbs_network_policy(const struct imgstream_fbserv_obj *fbsp)
{
    return imgstream_fbserv_obj_network_policy(fbsp);
}


const char *
imgstream_fbs_listener_interface(const struct imgstream_fbserv_obj *fbsp)
{
    return imgstream_fbserv_obj_listener_interface(fbsp);
}


int
imgstream_fbs_network_ready(const struct imgstream_fbserv_obj *fbsp)
{
    return imgstream_fbserv_obj_network_ready(fbsp);
}


int
imgstream_fbs_can_open_ipc(const struct imgstream_fbserv_obj *fbsp)
{
    return imgstream_fbserv_can_open_ipc(fbsp);
}


int
imgstream_fbs_can_open_network(const struct imgstream_fbserv_obj *fbsp)
{
    return imgstream_fbserv_can_open_network(fbsp);
}


int
imgstream_fbs_can_close(const struct imgstream_fbserv_obj *fbsp)
{
    return imgstream_fbserv_can_close(fbsp);
}


int
imgstream_fbs_listener_port(const struct imgstream_fbserv_obj *fbsp)
{
    return imgstream_fbserv_listener_port(fbsp);
}


int
imgstream_fbs_listener_fd(const struct imgstream_fbserv_obj *fbsp)
{
    return imgstream_fbserv_listener_fd(fbsp);
}


void
imgstream_fbs_set_listener_fd(struct imgstream_fbserv_obj *fbsp, int fd)
{
    imgstream_fbserv_set_listener_fd(fbsp, fd);
}


void *
imgstream_fbs_listener_channel(const struct imgstream_fbserv_obj *fbsp)
{
    return imgstream_fbserv_listener_channel(fbsp);
}


void
imgstream_fbs_set_listener_channel(struct imgstream_fbserv_obj *fbsp, void *chan)
{
    imgstream_fbserv_set_listener_channel(fbsp, chan);
}


void *
imgstream_fbs_listener_handler_data(struct imgstream_fbserv_obj *fbsp)
{
    return imgstream_fbserv_listener_handler_data(fbsp);
}


struct imgstream_fbserv_obj *
imgstream_fbs_listener_owner(void *listener_data)
{
    return imgstream_fbserv_listener_owner(listener_data);
}


int
imgstream_fbs_listener_data_fd(const void *listener_data)
{
    return imgstream_fbserv_listener_data_fd(listener_data);
}


struct pkg_listener *
imgstream_fbs_listener_data_pkg_listener(void *listener_data)
{
    return imgstream_fbserv_listener_data_pkg_listener(listener_data);
}


void
imgstream_fbs_set_listener_pkg_listener(struct imgstream_fbserv_obj *fbsp,
	struct pkg_listener *listener)
{
    imgstream_fbserv_set_listener_pkg_listener(fbsp, listener);
}


int
imgstream_fbs_client_active(const struct imgstream_fbserv_obj *fbsp, int sub)
{
    return imgstream_fbserv_client_active(fbsp, sub);
}


int
imgstream_fbs_client_fd(const struct imgstream_fbserv_obj *fbsp, int sub)
{
    return imgstream_fbserv_client_fd(fbsp, sub);
}


struct pkg_conn *
imgstream_fbs_client_pkg(const struct imgstream_fbserv_obj *fbsp, int sub)
{
    struct pkg_conn *pcp = imgstream_fbserv_client_pkg(fbsp, sub);
    return pcp ? pcp : PKC_NULL;
}


struct pkg_conn *
imgstream_fbs_client_data_pkg(void *client_data)
{
    struct pkg_conn *pcp = imgstream_fbserv_client_data_pkg(client_data);
    return pcp ? pcp : PKC_NULL;
}


int
imgstream_fbs_client_data_fd(const void *client_data)
{
    return imgstream_fbserv_client_data_fd(client_data);
}


void *
imgstream_fbs_client_channel(const struct imgstream_fbserv_obj *fbsp, int sub)
{
    return imgstream_fbserv_client_channel(fbsp, sub);
}


void
imgstream_fbs_set_client_channel(struct imgstream_fbserv_obj *fbsp, int sub, void *chan)
{
    imgstream_fbserv_set_client_channel(fbsp, sub, chan);
}


void *
imgstream_fbs_client_handler(const struct imgstream_fbserv_obj *fbsp, int sub)
{
    return imgstream_fbserv_client_handler(fbsp, sub);
}


void
imgstream_fbs_set_client_handler(struct imgstream_fbserv_obj *fbsp, int sub, void *handler)
{
    imgstream_fbserv_set_client_handler(fbsp, sub, handler);
}


void *
imgstream_fbs_client_handler_data(struct imgstream_fbserv_obj *fbsp, int sub)
{
    return imgstream_fbserv_client_handler_data(fbsp, sub);
}


void
imgstream_fbs_set_client_data_channel(void *client_data, void *chan)
{
    imgstream_fbserv_set_client_data_channel(client_data, chan);
}


int
imgstream_fbs_framebuffer_backend_installed(const struct imgstream_fbserv_obj *fbsp)
{
    return imgstream_fbserv_framebuffer_backend_installed(fbsp);
}


int
imgstream_fbs_framebuffer_info(struct imgstream_fbserv_obj *fbsp, struct imgstream_fbserv_fb_info *info)
{
    return imgstream_fbs_fb_info(fbsp, info);
}


int
imgstream_fbs_framebuffer_writerect(struct imgstream_fbserv_obj *fbsp,
	int xmin,
	int ymin,
	int width,
	int height,
	const unsigned char *rgb)
{
    return imgstream_fbs_fb_writerect(fbsp, xmin, ymin, width, height, rgb);
}


int
imgstream_fbs_framebuffer_view(struct imgstream_fbserv_obj *fbsp,
	int xcenter,
	int ycenter,
	int xzoom,
	int yzoom)
{
    return imgstream_fbs_fb_view(fbsp, xcenter, ycenter, xzoom, yzoom);
}


int
imgstream_fbs_framebuffer_cursor(struct imgstream_fbserv_obj *fbsp, int mode, int x, int y)
{
    return imgstream_fbs_fb_cursor(fbsp, mode, x, y);
}


int
imgstream_fbs_framebuffer_flush(struct imgstream_fbserv_obj *fbsp)
{
    return imgstream_fbs_fb_flush(fbsp);
}


int
imgstream_fbs_framebuffer_poll(struct imgstream_fbserv_obj *fbsp)
{
    return imgstream_fbs_fb_poll(fbsp);
}


int
imgstream_fbs_create_token(char *token, size_t token_size)
{
    if (!token || token_size < IMGSTREAM_FBSERV_AUTH_TOKEN_LEN + 1)
	return BRLCAD_ERROR;

    imgstream_fbserv_generate_token(token);
    return BRLCAD_OK;
}


int
imgstream_fbs_open(struct imgstream_fbserv_obj *fbsp, int port)
{
    int i;
    int available_port = port;

    if (!fbsp || !fbsp->imgstream_fbs_is_listening || !fbsp->imgstream_fbs_listen_on_port ||
	!fbsp->imgstream_fbs_open_server_handler)
	return BRLCAD_ERROR;

    if (!imgstream_fbs_network_ready(fbsp)) {
	if (fbsp->msgs)
	    bu_vls_printf(fbsp->msgs,
		"fbs_open: secure remote listeners require a valid token, strict authentication, and TLS\n");
	bu_log("fbs_open: refusing an insecure remote framebuffer listener\n");
	return BRLCAD_ERROR;
    }

    /* Already listening; nothing more to do. */
    if ((*fbsp->imgstream_fbs_is_listening)(fbsp)) {
	return BRLCAD_OK;
    }

    if (available_port < 0) {
	available_port = 5559;
    } else if (available_port < 1024) {
	available_port += 5559;
    }

    /* Try a reasonable number of times to hang a listen */
    int have_listen = 0;
    for (i = 0; i < IMGSTREAM_FBSERV_MAX_PORT_TRIES; ++i) {
	/*
	 * Hang an unending listen for PKG connections
	 */
	if (!(*fbsp->imgstream_fbs_listen_on_port)(fbsp, available_port)) {
	    ++available_port;
	} else {
	    have_listen = 1;
	    break;
	}
    }

    if (!have_listen) {
	if (fbsp->msgs)
	    bu_vls_printf(fbsp->msgs, "fbs_open: failed to hang a listen on ports %d - %d\n", port, available_port);
	fbsp->imgstream_fbs_listener.fbsl_port = -1;
	return BRLCAD_ERROR;
    }

    fbsp->imgstream_fbs_listener.fbsl_port = available_port;

    (*fbsp->imgstream_fbs_open_server_handler)(fbsp);

    return BRLCAD_OK;
}


int
imgstream_fbs_close(struct imgstream_fbserv_obj *fbsp)
{
    int i;

    /* first drop all clients */
    for (i = 0; i < MAX_CLIENTS; ++i)
	imgstream_fbs_drop_client(fbsp, i);

    if (fbsp->imgstream_fbs_close_server_handler)
	(*fbsp->imgstream_fbs_close_server_handler)(fbsp);

    /* Close the TCP listener if one was created by imgstream_fbs_listen_on_port(). */
    if (fbsp->imgstream_fbs_listener.fbsl_listener) {
	pkg_listener_close(fbsp->imgstream_fbs_listener.fbsl_listener);
	fbsp->imgstream_fbs_listener.fbsl_listener = NULL;
    } else if (0 <= fbsp->imgstream_fbs_listener.fbsl_fd) {
	close(fbsp->imgstream_fbs_listener.fbsl_fd);
    }
    fbsp->imgstream_fbs_listener.fbsl_fd = -1;
    fbsp->imgstream_fbs_listener.fbsl_port = -1;

    imgstream_fbs_close_ipc_child(fbsp);
    imgstream_fbs_tls_disable(fbsp);

    return BRLCAD_OK;
}

struct pkg_switch *
imgstream_fbs_pkg_switch(void)
{
    static struct pkg_switch pswitch[IMGSTREAM_FBSERV_PKG_SWITCH_COUNT];
    static const struct imgstream_fbserv_pkg_handlers handlers = {
	imgstream_fbs_rfbunknown,
	imgstream_fbs_rfbauth,
	imgstream_fbs_rfbopen,
	imgstream_fbs_rfbclose,
	imgstream_fbs_rfbfree,
	imgstream_fbs_rfbclear,
	imgstream_fbs_rfbread,
	imgstream_fbs_rfbwrite,
	imgstream_fbs_rfbreadrect,
	imgstream_fbs_rfbwriterect,
	imgstream_fbs_rfbbwreadrect,
	imgstream_fbs_rfbbwwriterect,
	imgstream_fbs_rfbcursor,
	imgstream_fbs_rfbgetcursor,
	imgstream_fbs_rfbsetcursor,
	imgstream_fbs_rfbscursor,
	imgstream_fbs_rfbwindow,
	imgstream_fbs_rfbzoom,
	imgstream_fbs_rfbview,
	imgstream_fbs_rfbgetview,
	imgstream_fbs_rfbrmap,
	imgstream_fbs_rfbwmap,
	imgstream_fbs_rfbflush,
	imgstream_fbs_rfbpoll,
	imgstream_fbs_rfbhelp
    };
    static int initialized = 0;

    if (!initialized) {
	if (imgstream_fbserv_pkg_switch_init(pswitch, IMGSTREAM_FBSERV_PKG_SWITCH_COUNT,
		&handlers) != 0)
	    return NULL;
	initialized = 1;
    }

    return pswitch;
}

void
imgstream_fbs_setup_socket(int fd)
{
    int on     = 1;
    int retval = 0;

#if defined(SO_KEEPALIVE)
    /* FIXME: better to show an error message but need thread considerations for strerror */
    if ((retval = setsockopt(fd, SOL_SOCKET, SO_KEEPALIVE, (char *)&on, sizeof(on))) < 0) {
	bu_log("setsockopt (SO_KEEPALIVE) error return: %d", retval);
    }
#endif
#if defined(SO_RCVBUF)
    /* try to set our buffers up larger */
    {
	int m = -1;
	int n = -1;
	int val;
	int size;

	for (size = 256; size > 16; size /= 2) {
	    val = size * 1024;
	    m = setsockopt(fd, SOL_SOCKET, SO_RCVBUF,
			   (char *)&val, sizeof(val));
	    val = size * 1024;
	    n = setsockopt(fd, SOL_SOCKET, SO_SNDBUF,
			   (char *)&val, sizeof(val));
	    if (m >= 0 && n >= 0) break;
	}

	if (m < 0 || n < 0)
	    bu_log("setup_socket: setsockopt()");
    }
#endif
}

/*
 * Process arrivals from existing clients.
 */
void
imgstream_fbs_existing_client_handler(void *clientData, int UNUSED(mask))
{
    struct imgstream_fbserv_client *fbscp = (struct imgstream_fbserv_client *)clientData;
    struct imgstream_fbserv_obj *fbsp;
    int client_id;

    if (!fbscp || !(fbsp = fbscp->fbsc_fbsp) || !fbscp->fbsc_pkg)
	return;
    client_id = (int)(fbscp - fbsp->imgstream_fbs_clients);
    if (client_id < 0 || client_id >= MAX_CLIENTS)
	return;

    if (fbscp->fbsc_tls_state == IMGSTREAM_FBS_TLS_HANDSHAKING) {
	if (imgstream_fbs_client_tls_step(fbsp, client_id) == PKG_TLS_ERR)
	    imgstream_fbs_drop_client(fbsp, client_id);
	return;
    }

    fbscp->fbsc_pkg->pkc_server_data = (void *)fbscp;
    if (pkg_process(fbscp->fbsc_pkg) < 0) {
	bu_log("pkg_process error encountered (1)\n");
	imgstream_fbs_drop_client(fbsp, client_id);
	return;
    }
    if (fbscp->fbsc_pending_drop) {
	imgstream_fbs_drop_client(fbsp, client_id);
	return;
    }
    if (fbscp->fbsc_tls_state == IMGSTREAM_FBS_TLS_HANDSHAKING)
	return;

    if (pkg_suckin(fbscp->fbsc_pkg) <= 0) {
	imgstream_fbs_drop_client(fbsp, client_id);
	return;
    }
    if (pkg_process(fbscp->fbsc_pkg) < 0) {
	bu_log("pkg_process error encountered (2)\n");
	imgstream_fbs_drop_client(fbsp, client_id);
	return;
    }
    if (fbscp->fbsc_pending_drop) {
	imgstream_fbs_drop_client(fbsp, client_id);
	return;
    }

    if (fbsp->imgstream_fbs_callback != (void (*)(void *))IMGSTREAM_FBS_CALLBACK_NULL) {
	/* need to cast func pointer explicitly to get the function call */
	void (*cfp)(void *);
	cfp = (void (*)(void *))fbsp->imgstream_fbs_callback;
	cfp(fbsp->imgstream_fbs_clientData);
    }
}


int
imgstream_fbs_new_client(struct imgstream_fbserv_obj *fbsp, struct pkg_conn *pcp, void *data)
{
    if (pcp == PKC_ERROR || pcp == PKC_NULL)
	return -1;

    for (int i = MAX_CLIENTS - 1; i >= 0; i--) {
	/* this slot is being used */
	if (fbsp->imgstream_fbs_clients[i].fbsc_fd != 0)
	    continue;

	/* Found an available slot */
	fbsp->imgstream_fbs_clients[i].fbsc_fd = pkg_get_read_fd(pcp);
	fbsp->imgstream_fbs_clients[i].fbsc_pkg = pcp;
	fbsp->imgstream_fbs_clients[i].fbsc_fbsp = fbsp;
	fbsp->imgstream_fbs_clients[i].fbsc_auth_ok = 0;
	fbsp->imgstream_fbs_clients[i].fbsc_pending_drop = 0;
	fbsp->imgstream_fbs_clients[i].fbsc_is_ipc = 0;
	fbsp->imgstream_fbs_clients[i].fbsc_tls_state = fbsp->imgstream_fbs_pkg_tls_ctx ?
	    IMGSTREAM_FBS_TLS_NEGOTIATING : IMGSTREAM_FBS_TLS_PLAIN;
	fbsp->imgstream_fbs_clients[i].fbsc_tls_deadline = bu_gettime() +
	    (int64_t)PKG_TLS_HANDSHAKE_TIMEOUT_MS * 1000;
	fbsp->imgstream_fbs_clients[i].fbsc_tls_handler = NULL;
	imgstream_fbs_setup_socket(pkg_get_read_fd(pcp));
	/* Point pkc_server_data at the imgstream_fbserv_client so handlers can
	 * reach back to the imgstream_fbserv_obj (needed for auth checks). */
	pcp->pkc_server_data = (void *)&fbsp->imgstream_fbs_clients[i];

#ifdef HAVE_OPENSSL_SSL_H
	/* Optional TLS: if the server has a TLS context, perform the
	 * server-side handshake before the first PKG message is read. */
	if (fbsp->imgstream_fbs_tls_ctx) {
	    if (imgstream_fbserv_tls_accept((SSL_CTX *)fbsp->imgstream_fbs_tls_ctx, pcp) != IMGSTREAM_FBSERV_TLS_OK) {
		bu_log("fbs_new_client: TLS handshake failed; dropping client\n");
		pkg_close(pcp);
		fbsp->imgstream_fbs_clients[i].fbsc_pkg = PKC_NULL;
		fbsp->imgstream_fbs_clients[i].fbsc_fd = 0;
		return -1;
	    }
	}
#endif

	(*fbsp->imgstream_fbs_open_client_handler)(fbsp, i, data);

	return i;
    }

    bu_log("fbs_new_client: too many clients\n");
    pkg_close(pcp);

    return -1;
}

static void
imgstream_fbs_notify_update(struct imgstream_fbserv_obj *fbsp)
{
    if (!fbsp || fbsp->imgstream_fbs_callback == (void (*)(void *))IMGSTREAM_FBS_CALLBACK_NULL)
	return;
    void (*callback)(void *) = (void (*)(void *))fbsp->imgstream_fbs_callback;
    callback(fbsp->imgstream_fbs_clientData);
}

int
imgstream_fbs_process_client_bytes(struct imgstream_fbserv_obj *fbsp, int sub,
	const unsigned char *data, size_t data_size,
	unsigned char **remaining, size_t *remaining_size,
	struct imgstream_fbserv_process_result *result)
{
    if (remaining)
	*remaining = NULL;
    if (remaining_size)
	*remaining_size = 0;
    if (result)
	memset(result, 0, sizeof(*result));
    if (!fbsp || sub < 0 || sub >= MAX_CLIENTS ||
	!fbsp->imgstream_fbs_clients[sub].fbsc_pkg ||
	(data_size && !data) || !remaining || !remaining_size)
	return BRLCAD_ERROR;

    struct pkg_conn *pcp = fbsp->imgstream_fbs_clients[sub].fbsc_pkg;
    if (data_size) {
	char *new_buffer = (char *)realloc(pcp->pkc_inbuf, data_size);
	if (!new_buffer)
	    return BRLCAD_ERROR;
	pcp->pkc_inbuf = new_buffer;
	memcpy(pcp->pkc_inbuf, data, data_size);
    }
    pcp->pkc_incur = 0;
    pcp->pkc_inlen = data_size;
    pcp->pkc_inend = data_size;

    int processed = data_size ? pkg_process(pcp) : 0;
    if (result)
	result->messages_processed = processed > 0 ? processed : 0;
    if (processed < 0) {
	if (result)
	    result->error = 1;
	imgstream_fbs_drop_client(fbsp, sub);
	if (result)
	    result->disconnected = 1;
	return BRLCAD_ERROR;
    }

    if (pcp->pkc_incur < pcp->pkc_inend) {
	*remaining_size = pcp->pkc_inend - pcp->pkc_incur;
	*remaining = (unsigned char *)malloc(*remaining_size);
	if (!*remaining) {
	    *remaining_size = 0;
	    return BRLCAD_ERROR;
	}
	memcpy(*remaining, &pcp->pkc_inbuf[pcp->pkc_incur],
	    *remaining_size);
    }

    if (processed > 0)
	imgstream_fbs_notify_update(fbsp);
    if (fbsp->imgstream_fbs_clients[sub].fbsc_pending_drop) {
	imgstream_fbs_drop_client(fbsp, sub);
	if (result)
	    result->disconnected = 1;
    }
    return BRLCAD_OK;
}

int
imgstream_fbs_drain_client(struct imgstream_fbserv_obj *fbsp, int sub, size_t byte_budget,
	int iteration_limit, int64_t time_budget_usec,
	struct imgstream_fbserv_process_result *result)
{
    if (result)
	memset(result, 0, sizeof(*result));
    if (!fbsp || sub < 0 || sub >= MAX_CLIENTS ||
	!fbsp->imgstream_fbs_clients[sub].fbsc_pkg)
	return BRLCAD_ERROR;

    struct pkg_conn *pcp = fbsp->imgstream_fbs_clients[sub].fbsc_pkg;
    int iterations = iteration_limit > 0 ? iteration_limit : 1;
    int64_t start = bu_gettime();
    int disconnected = 0;
    int io_error = 0;
    int have_data = 0;
    size_t bytes_read = 0;

    for (int i = 0; i < iterations; i++) {
	int would_block = 0;
	int read_count = pkg_suckin_ex(pcp, &would_block);
	if (read_count > 0) {
	    have_data = 1;
	    bytes_read += (size_t)read_count;
	    if (result)
		result->bytes_read = bytes_read;
	    if ((byte_budget && bytes_read >= byte_budget) ||
		(time_budget_usec > 0 &&
		 bu_gettime() - start >= time_budget_usec))
		break;
	    continue;
	}
	if (read_count < 0) {
	    io_error = 1;
	    break;
	}
	if (would_block) {
	    if (result)
		result->would_block = 1;
	    break;
	}
	disconnected = 1;
	break;
    }

    if (have_data) {
	int processed = pkg_process(pcp);
	if (result)
	    result->messages_processed = processed > 0 ? processed : 0;
	if (processed < 0)
	    io_error = 1;
	else if (processed > 0)
	    imgstream_fbs_notify_update(fbsp);
    }

    if (result)
	result->error = io_error;
    if (io_error || disconnected ||
	fbsp->imgstream_fbs_clients[sub].fbsc_pending_drop) {
	imgstream_fbs_drop_client(fbsp, sub);
	if (result)
	    result->disconnected = 1;
    }
    return io_error ? BRLCAD_ERROR : BRLCAD_OK;
}


static void
_fbs_ipc_comm_error(const char *msg)
{
    bu_log("%s", msg);
}


int
imgstream_fbs_open_ipc(struct imgstream_fbserv_obj *fbsp)
{
    struct pkg_conn *pe = NULL, *ce = NULL;
    struct pkg_conn *pc;
    int i;

    imgstream_fbs_close_ipc_child(fbsp);

    if (pkg_pair(&pe, &ce, imgstream_fbs_pkg_switch(), _fbs_ipc_comm_error) != 0) {
	if (fbsp->msgs)
	    bu_vls_printf(fbsp->msgs, "fbs_open_ipc: pkg_pair failed\n");
	return BRLCAD_ERROR;
    }

    if (!pkg_addr_uses_inherited_fds(pkg_child_addr(ce))) {
	pkg_close(ce);
	pkg_close(pe);
	return BRLCAD_ERROR;
    }

    /* The server uses zero as its empty-slot sentinel, and POSIX process
     * setup reserves descriptors 0 through 2 for the standard streams. */
    if (pkg_move_high_fd(pe, 3) != 0 || pkg_move_high_fd(ce, 3) != 0) {
	pkg_close(ce);
	pkg_close(pe);
	return BRLCAD_ERROR;
    }

    bu_log("fbs_open_ipc: pe rfd=%d wfd=%d  ce rfd=%d wfd=%d  ce_addr='%s'\n",
	   pkg_get_read_fd(pe), pkg_get_write_fd(pe),
	   pkg_get_read_fd(ce), pkg_get_write_fd(ce),
	   pkg_child_addr_env(ce) ? pkg_child_addr_env(ce) : "(null)");

    pc = pe;

    /* Find an empty client slot and register the pre-connected pkg_conn.
     * The transport may be a unidirectional pipe pair internally, so the
     * fd to monitor for readability must come from pkg_get_read_fd(),
     * not from struct internals.  fbsc_fd is used by callers
     * (Tcl_CreateFileHandler, select-based loops, etc.) as the fd to
     * monitor for readability, so it must always hold a valid (>= 0) fd. */
    int effective_fd = pkg_get_read_fd(pc);

    for (i = MAX_CLIENTS - 1; i >= 0; i--) {
	if (fbsp->imgstream_fbs_clients[i].fbsc_fd != 0)
	    continue;

	fbsp->imgstream_fbs_clients[i].fbsc_fd      = effective_fd;
	fbsp->imgstream_fbs_clients[i].fbsc_pkg     = pc;
	fbsp->imgstream_fbs_clients[i].fbsc_fbsp    = fbsp;
	fbsp->imgstream_fbs_clients[i].fbsc_auth_ok = 1; /* IPC client is implicitly trusted */
	fbsp->imgstream_fbs_clients[i].fbsc_pending_drop = 0;
	fbsp->imgstream_fbs_clients[i].fbsc_is_ipc  = 1;
	fbsp->imgstream_fbs_clients[i].fbsc_tls_state = IMGSTREAM_FBS_TLS_PLAIN;
	fbsp->imgstream_fbs_clients[i].fbsc_tls_deadline = 0;
	fbsp->imgstream_fbs_clients[i].fbsc_tls_handler = NULL;
	pc->pkc_server_data = (void *)&fbsp->imgstream_fbs_clients[i];
	/* Call the IPC-specific open handler if one is registered, otherwise
	 * fall back to the generic TCP client handler.  Callers that use the
	 * generic handler must ensure it handles NULL data gracefully.        */
	if (fbsp->imgstream_fbs_open_ipc_client_handler)
	    (*fbsp->imgstream_fbs_open_ipc_client_handler)(fbsp, i, NULL);
	else if (fbsp->imgstream_fbs_open_client_handler)
	    (*fbsp->imgstream_fbs_open_client_handler)(fbsp, i, NULL);

	break;
    }

    if (i < 0) {
	bu_log("fbs_open_ipc: too many clients\n");
	pkg_close(ce);
	pkg_close(pc);
	return BRLCAD_ERROR;
    }

    /* Store the child end so imgstream_fbs_ipc_child_addr_env() can retrieve it, and
     * so imgstream_fbs_close() can close it when the session ends.                    */
    fbsp->imgstream_fbs_listener.fbsl_ipc_child = ce;
    bu_log("fbs_open_ipc: new ipc_child stored (rfd=%d wfd=%d) slot=%d effective_fd=%d\n",
	   pkg_get_read_fd(ce), pkg_get_write_fd(ce), i, effective_fd);

#ifndef _WIN32
    /* Phase C1 (ert reliability): make the parent's read+write fds
     * non-blocking so that pkg_suckin() driven from a Qt event-loop
     * notifier can never block the GUI thread when the kernel buffer
     * is empty (e.g. on a level-triggered notifier re-fire after the
     * fd has already been drained).  pkg_suckin_ex() returns 0 with
     * would_block set in that case, which the IPC handler
     * uses to short-circuit cleanly.  The child end (ce) intentionally
     * remains blocking — rt's writes against it must back-pressure on
     * a slow consumer rather than spinning. */
    {
	int rfd = pkg_get_read_fd(pc);
	int wfd = pkg_get_write_fd(pc);
	int flags;
	if (rfd >= 0 && (flags = fcntl(rfd, F_GETFL, 0)) != -1)
	    (void)fcntl(rfd, F_SETFL, flags | O_NONBLOCK);
	if (wfd >= 0 && wfd != rfd && (flags = fcntl(wfd, F_GETFL, 0)) != -1)
	    (void)fcntl(wfd, F_SETFL, flags | O_NONBLOCK);
    }
#endif

    return BRLCAD_OK;
}


int
imgstream_fbs_drop_ipc_clients(struct imgstream_fbserv_obj *fbsp)
{
    int dropped = 0;

    if (!fbsp)
	return 0;

    for (int i = 0; i < MAX_CLIENTS; ++i) {
	if (fbsp->imgstream_fbs_clients[i].fbsc_fd == 0 ||
	    !fbsp->imgstream_fbs_clients[i].fbsc_is_ipc)
	    continue;
	bu_log("fbs_drop_ipc_clients: dropping IPC client slot %d fd=%d\n",
	       i, fbsp->imgstream_fbs_clients[i].fbsc_fd);
	imgstream_fbs_drop_client(fbsp, i);
	++dropped;
    }

    return dropped;
}


const char *
imgstream_fbs_ipc_child_addr_env(struct imgstream_fbserv_obj *fbsp)
{
    if (!fbsp || !fbsp->imgstream_fbs_listener.fbsl_ipc_child)
	return NULL;
    return pkg_child_addr_env(fbsp->imgstream_fbs_listener.fbsl_ipc_child);
}


size_t
imgstream_fbs_ipc_child_fds(struct imgstream_fbserv_obj *fbsp, int fds[2])
{
    struct pkg_conn *child;

    if (!fbsp || !fds || !(child = fbsp->imgstream_fbs_listener.fbsl_ipc_child))
	return 0;

    fds[0] = pkg_get_read_fd(child);
    fds[1] = pkg_get_write_fd(child);
    if (fds[0] < 0 || fds[1] < 0)
	return 0;
    return (fds[0] == fds[1]) ? 1 : 2;
}


void
imgstream_fbs_close_ipc_child(struct imgstream_fbserv_obj *fbsp)
{
    if (!fbsp || !fbsp->imgstream_fbs_listener.fbsl_ipc_child)
	return;

    pkg_close(fbsp->imgstream_fbs_listener.fbsl_ipc_child);
    fbsp->imgstream_fbs_listener.fbsl_ipc_child = NULL;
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
