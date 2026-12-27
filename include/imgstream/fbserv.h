/*                        F B S E R V . H
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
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
/** @file imgstream/fbserv.h
 *
 * Framebuffer-server protocol contracts for image-stream producers.
 *
 * These types describe the framebuffer operation table and transitional
 * server object consumed by the fbserv packet transport.  They intentionally
 * live with libimgstream so Obol/libged/qtcad hosts can publish image-stream
 * backed framebuffer behavior without depending on a scene-rendering
 * subsystem.
 */
#ifndef IMGSTREAM_FBSERV_H
#define IMGSTREAM_FBSERV_H

#include "common.h"

#include <stddef.h>
#include <stdint.h>
#if defined(HAVE_SYS_TYPES_H)
#  include <sys/types.h>
#endif

__BEGIN_DECLS

#ifndef IMGSTREAM_EXPORT
#  if defined(IMGSTREAM_DLL_EXPORTS) && defined(IMGSTREAM_DLL_IMPORTS)
#    error "Only IMGSTREAM_DLL_EXPORTS or IMGSTREAM_DLL_IMPORTS can be defined, not both."
#  elif defined(IMGSTREAM_DLL_EXPORTS)
#    define IMGSTREAM_EXPORT COMPILER_DLLEXPORT
#  elif defined(IMGSTREAM_DLL_IMPORTS)
#    define IMGSTREAM_EXPORT COMPILER_DLLIMPORT
#  else
#    define IMGSTREAM_EXPORT
#  endif
#endif

/*
 * fbserv wire-protocol message IDs.
 *
 * The historical MSG_* spellings remain as compatibility aliases, but the
 * authoritative constants live here with the framebuffer/image-stream
 * protocol contract rather than in the display-manager umbrella header.
 */
#define IMGSTREAM_FBSERV_MSG_FBOPEN        1
#define IMGSTREAM_FBSERV_MSG_FBCLOSE       2
#define IMGSTREAM_FBSERV_MSG_FBCLEAR       3
#define IMGSTREAM_FBSERV_MSG_FBREAD        4
#define IMGSTREAM_FBSERV_MSG_FBWRITE       5
#define IMGSTREAM_FBSERV_MSG_FBCURSOR      6  /**< @brief fb_cursor(void) */
#define IMGSTREAM_FBSERV_MSG_FBWINDOW      7  /**< @brief OLD */
#define IMGSTREAM_FBSERV_MSG_FBZOOM        8  /**< @brief OLD */
#define IMGSTREAM_FBSERV_MSG_FBSCURSOR     9  /**< @brief OLD */
#define IMGSTREAM_FBSERV_MSG_FBVIEW        10 /**< @brief NEW */
#define IMGSTREAM_FBSERV_MSG_FBGETVIEW     11 /**< @brief NEW */
#define IMGSTREAM_FBSERV_MSG_FBRMAP        12
#define IMGSTREAM_FBSERV_MSG_FBWMAP        13
#define IMGSTREAM_FBSERV_MSG_FBHELP        14
#define IMGSTREAM_FBSERV_MSG_FBREADRECT    15
#define IMGSTREAM_FBSERV_MSG_FBWRITERECT   16
#define IMGSTREAM_FBSERV_MSG_FBFLUSH       17
#define IMGSTREAM_FBSERV_MSG_FBFREE        18
#define IMGSTREAM_FBSERV_MSG_FBGETCURSOR   19 /**< @brief NEW */
#define IMGSTREAM_FBSERV_MSG_DATA          20
#define IMGSTREAM_FBSERV_MSG_RETURN        21
#define IMGSTREAM_FBSERV_MSG_CLOSE         22
#define IMGSTREAM_FBSERV_MSG_ERROR         23
#define IMGSTREAM_FBSERV_MSG_FBPOLL        30 /**< @brief NEW */
#define IMGSTREAM_FBSERV_MSG_FBSETCURSOR   31 /**< @brief NEW in Release 4.4 */
#define IMGSTREAM_FBSERV_MSG_FBBWREADRECT  32 /**< @brief NEW in Release 4.6 */
#define IMGSTREAM_FBSERV_MSG_FBBWWRITERECT 33 /**< @brief NEW in Release 4.6 */
#define IMGSTREAM_FBSERV_MSG_FBAUTH        34 /**< @brief Session token authentication */
#define IMGSTREAM_FBSERV_MSG_FBTLS         35 /**< @brief TLS capability negotiation */
#define IMGSTREAM_FBSERV_MSG_NORETURN      100

#ifndef MSG_FBOPEN
#  define MSG_FBOPEN IMGSTREAM_FBSERV_MSG_FBOPEN
#endif
#ifndef MSG_FBCLOSE
#  define MSG_FBCLOSE IMGSTREAM_FBSERV_MSG_FBCLOSE
#endif
#ifndef MSG_FBCLEAR
#  define MSG_FBCLEAR IMGSTREAM_FBSERV_MSG_FBCLEAR
#endif
#ifndef MSG_FBREAD
#  define MSG_FBREAD IMGSTREAM_FBSERV_MSG_FBREAD
#endif
#ifndef MSG_FBWRITE
#  define MSG_FBWRITE IMGSTREAM_FBSERV_MSG_FBWRITE
#endif
#ifndef MSG_FBCURSOR
#  define MSG_FBCURSOR IMGSTREAM_FBSERV_MSG_FBCURSOR
#endif
#ifndef MSG_FBWINDOW
#  define MSG_FBWINDOW IMGSTREAM_FBSERV_MSG_FBWINDOW
#endif
#ifndef MSG_FBZOOM
#  define MSG_FBZOOM IMGSTREAM_FBSERV_MSG_FBZOOM
#endif
#ifndef MSG_FBSCURSOR
#  define MSG_FBSCURSOR IMGSTREAM_FBSERV_MSG_FBSCURSOR
#endif
#ifndef MSG_FBVIEW
#  define MSG_FBVIEW IMGSTREAM_FBSERV_MSG_FBVIEW
#endif
#ifndef MSG_FBGETVIEW
#  define MSG_FBGETVIEW IMGSTREAM_FBSERV_MSG_FBGETVIEW
#endif
#ifndef MSG_FBRMAP
#  define MSG_FBRMAP IMGSTREAM_FBSERV_MSG_FBRMAP
#endif
#ifndef MSG_FBWMAP
#  define MSG_FBWMAP IMGSTREAM_FBSERV_MSG_FBWMAP
#endif
#ifndef MSG_FBHELP
#  define MSG_FBHELP IMGSTREAM_FBSERV_MSG_FBHELP
#endif
#ifndef MSG_FBREADRECT
#  define MSG_FBREADRECT IMGSTREAM_FBSERV_MSG_FBREADRECT
#endif
#ifndef MSG_FBWRITERECT
#  define MSG_FBWRITERECT IMGSTREAM_FBSERV_MSG_FBWRITERECT
#endif
#ifndef MSG_FBFLUSH
#  define MSG_FBFLUSH IMGSTREAM_FBSERV_MSG_FBFLUSH
#endif
#ifndef MSG_FBFREE
#  define MSG_FBFREE IMGSTREAM_FBSERV_MSG_FBFREE
#endif
#ifndef MSG_FBGETCURSOR
#  define MSG_FBGETCURSOR IMGSTREAM_FBSERV_MSG_FBGETCURSOR
#endif
#ifndef MSG_DATA
#  define MSG_DATA IMGSTREAM_FBSERV_MSG_DATA
#endif
#ifndef MSG_RETURN
#  define MSG_RETURN IMGSTREAM_FBSERV_MSG_RETURN
#endif
#ifndef MSG_CLOSE
#  define MSG_CLOSE IMGSTREAM_FBSERV_MSG_CLOSE
#endif
#ifndef MSG_ERROR
#  define MSG_ERROR IMGSTREAM_FBSERV_MSG_ERROR
#endif
#ifndef MSG_FBPOLL
#  define MSG_FBPOLL IMGSTREAM_FBSERV_MSG_FBPOLL
#endif
#ifndef MSG_FBSETCURSOR
#  define MSG_FBSETCURSOR IMGSTREAM_FBSERV_MSG_FBSETCURSOR
#endif
#ifndef MSG_FBBWREADRECT
#  define MSG_FBBWREADRECT IMGSTREAM_FBSERV_MSG_FBBWREADRECT
#endif
#ifndef MSG_FBBWWRITERECT
#  define MSG_FBBWWRITERECT IMGSTREAM_FBSERV_MSG_FBBWWRITERECT
#endif
#ifndef MSG_FBAUTH
#  define MSG_FBAUTH IMGSTREAM_FBSERV_MSG_FBAUTH
#endif
#ifndef MSG_FBTLS
#  define MSG_FBTLS IMGSTREAM_FBSERV_MSG_FBTLS
#endif
#ifndef MSG_NORETURN
#  define MSG_NORETURN IMGSTREAM_FBSERV_MSG_NORETURN
#endif

/*
 * fbserv session-token authentication.
 *
 * Authentication is protocol-level behavior shared by standalone fbserv,
 * embedded fbserv hosts, and remote framebuffer clients.
 */
#define IMGSTREAM_FBSERV_AUTH_TOKEN_LEN 64
#define IMGSTREAM_FBSERV_AUTH_TOKEN_ENVVAR "FBSERV_TOKEN"
#define IMGSTREAM_FBSERV_TLS_SERVER_SHA256_ENVVAR "FBSERV_TLS_SHA256"
#define IMGSTREAM_FBSERV_INSECURE_ENVVAR "FBSERV_INSECURE"

IMGSTREAM_EXPORT void imgstream_fbserv_generate_token(char *buf);
IMGSTREAM_EXPORT int imgstream_fbserv_verify_token(const char *provided, const char *expected);

/** Network exposure policy for a framebuffer protocol listener. */
enum imgstream_fbserv_network_policy {
    /** Bind TCP to loopback.  Local IPC is also implicitly trusted. */
    IMGSTREAM_FBSERV_NETWORK_LOOPBACK = 0,
    /** Bind TCP externally and require token-authenticated, pinned TLS. */
    IMGSTREAM_FBSERV_NETWORK_SECURE_REMOTE = 1,
    /** Explicit compatibility escape hatch for externally visible plain TCP. */
    IMGSTREAM_FBSERV_NETWORK_INSECURE_REMOTE = 2
};

/*
 * Protocol/server state constants.
 *
 * The IMGSTREAM_FBSERV_* names are authoritative.  The historical generic aliases remain
 * for protocol-source compatibility.
 */
#define IMGSTREAM_FBSERV_NET_LONG_LEN 4
#define IMGSTREAM_FBSERV_MAX_CLIENTS 32

#ifndef NET_LONG_LEN
#  define NET_LONG_LEN IMGSTREAM_FBSERV_NET_LONG_LEN
#endif
#ifndef MAX_CLIENTS
#  define MAX_CLIENTS IMGSTREAM_FBSERV_MAX_CLIENTS
#endif
#ifndef IMGSTREAM_FBS_CALLBACK_NULL
#  define IMGSTREAM_FBS_CALLBACK_NULL (void (*)(void))NULL
#endif
#ifndef IMGSTREAM_FBSERV_OBJ_NULL
#  define IMGSTREAM_FBSERV_OBJ_NULL (struct imgstream_fbserv_obj *)NULL
#endif

#define IMGSTREAM_FBSERV_PKG_SWITCH_COUNT 33
#define IMGSTREAM_FBSERV_FRAMEBUFFER_UNHANDLED (-2)

struct bu_vls;
struct imgstream_fb;
typedef struct imgstream_fb imgstream_fb_t;
struct pkg_conn;
struct pkg_listener;
struct pkg_switch;
struct imgstream_fbserv_obj;

struct imgstream_fbserv_fb_info {
    int max_width;
    int max_height;
    int width;
    int height;
};

struct imgstream_fbserv_colormap {
    uint16_t red[256];
    uint16_t green[256];
    uint16_t blue[256];
};

enum imgstream_fbserv_backend_op {
    IMGSTREAM_FBSERV_BACKEND_OP_INFO,
    IMGSTREAM_FBSERV_BACKEND_OP_CLEAR,
    IMGSTREAM_FBSERV_BACKEND_OP_READ,
    IMGSTREAM_FBSERV_BACKEND_OP_WRITE,
    IMGSTREAM_FBSERV_BACKEND_OP_READRECT,
    IMGSTREAM_FBSERV_BACKEND_OP_WRITERECT,
    IMGSTREAM_FBSERV_BACKEND_OP_BWREADRECT,
    IMGSTREAM_FBSERV_BACKEND_OP_BWWRITERECT,
    IMGSTREAM_FBSERV_BACKEND_OP_CURSOR,
    IMGSTREAM_FBSERV_BACKEND_OP_GETCURSOR,
    IMGSTREAM_FBSERV_BACKEND_OP_SETCURSOR,
    IMGSTREAM_FBSERV_BACKEND_OP_SCURSOR,
    IMGSTREAM_FBSERV_BACKEND_OP_WINDOW,
    IMGSTREAM_FBSERV_BACKEND_OP_ZOOM,
    IMGSTREAM_FBSERV_BACKEND_OP_VIEW,
    IMGSTREAM_FBSERV_BACKEND_OP_GETVIEW,
    IMGSTREAM_FBSERV_BACKEND_OP_RMAP,
    IMGSTREAM_FBSERV_BACKEND_OP_WMAP,
    IMGSTREAM_FBSERV_BACKEND_OP_FLUSH,
    IMGSTREAM_FBSERV_BACKEND_OP_POLL,
    IMGSTREAM_FBSERV_BACKEND_OP_HELP
};

struct imgstream_fbserv_fb_ops {
    int (*info)(void *ctx, struct imgstream_fbserv_fb_info *info);
    int (*clear)(void *ctx, const unsigned char rgb[3]);
    ssize_t (*read)(void *ctx, int x, int y, unsigned char *rgb, size_t count);
    ssize_t (*write)(void *ctx, int x, int y, const unsigned char *rgb, size_t count);
    int (*readrect)(void *ctx, int xmin, int ymin, int width, int height, unsigned char *rgb);
    int (*writerect)(void *ctx, int xmin, int ymin, int width, int height, const unsigned char *rgb);
    int (*bwreadrect)(void *ctx, int xmin, int ymin, int width, int height, unsigned char *bw);
    int (*bwwriterect)(void *ctx, int xmin, int ymin, int width, int height, const unsigned char *bw);
    int (*cursor)(void *ctx, int mode, int x, int y);
    int (*getcursor)(void *ctx, int *mode, int *x, int *y);
    int (*setcursor)(void *ctx, const unsigned char *bits, int xbits, int ybits, int xorig, int yorig);
    int (*scursor)(void *ctx, int mode, int x, int y);
    int (*window)(void *ctx, int xcenter, int ycenter);
    int (*zoom)(void *ctx, int xzoom, int yzoom);
    int (*view)(void *ctx, int xcenter, int ycenter, int xzoom, int yzoom);
    int (*getview)(void *ctx, int *xcenter, int *ycenter, int *xzoom, int *yzoom);
    int (*rmap)(void *ctx, struct imgstream_fbserv_colormap *cmap);
    int (*wmap)(void *ctx, const struct imgstream_fbserv_colormap *cmap);
    int (*flush)(void *ctx);
    int (*poll)(void *ctx);
    int (*help)(void *ctx);
};

struct imgstream_fbserv_transport_ops {
    int (*is_listening)(struct imgstream_fbserv_obj *);
    int (*listen_on_port)(struct imgstream_fbserv_obj *, int);
    void (*open_server_handler)(struct imgstream_fbserv_obj *);
    void (*close_server_handler)(struct imgstream_fbserv_obj *);
    void (*open_client_handler)(struct imgstream_fbserv_obj *, int, void *);
    void (*close_client_handler)(struct imgstream_fbserv_obj *, int);
    void (*open_ipc_client_handler)(struct imgstream_fbserv_obj *, int, void *);
    void (*close_ipc_client_handler)(struct imgstream_fbserv_obj *, int);
};

struct imgstream_fbserv_listener {
    int fbsl_fd;                        /**< @brief socket fd to listen for connections (copy of listener fd) */
    void *fbsl_chan;                    /**< @brief platform/toolkit specific channel */
    int fbsl_port;                      /**< @brief port number to listen on */
    int fbsl_listen;                    /**< @brief !0 means listen for connections */
    struct imgstream_fbserv_obj *fbsl_fbsp;       /**< @brief points to its fbserv object */
    struct pkg_conn *fbsl_ipc_child;    /**< @brief IPC child-end channel (NULL when using TCP) */
    struct pkg_listener *fbsl_listener; /**< @brief TCP listener (NULL when using IPC or Tcl channel) */
};

enum imgstream_fbs_tls_state {
    IMGSTREAM_FBS_TLS_PLAIN = 0,
    IMGSTREAM_FBS_TLS_NEGOTIATING,
    IMGSTREAM_FBS_TLS_HANDSHAKING,
    IMGSTREAM_FBS_TLS_READY
};

struct imgstream_fbserv_client {
    int fbsc_fd;                        /**< @brief socket to send data down */
    void *fbsc_chan;                    /**< @brief platform/toolkit specific channel */
    void *fbsc_handler;                 /**< @brief platform/toolkit specific handler */
    struct pkg_conn *fbsc_pkg;
    struct imgstream_fbserv_obj *fbsc_fbsp;       /**< @brief points to its fbserv object */
    int fbsc_auth_ok;                   /**< @brief !0 = client has sent a valid MSG_FBAUTH */
    int fbsc_pending_drop;              /**< @brief !0 = drop this client after pkg_process() returns */
    int fbsc_is_ipc;                    /**< @brief !0 = client is connected via IPC (not TCP) */
    enum imgstream_fbs_tls_state fbsc_tls_state;
    int64_t fbsc_tls_deadline;
    void *fbsc_tls_handler;             /**< @brief toolkit-specific handshake timer */
};

struct imgstream_fbserv_obj {
    const struct imgstream_fbserv_fb_ops *imgstream_fbs_fb_ops;        /**< @brief framebuffer implementation */
    void *imgstream_fbs_fb_ctx;                              /**< @brief user data for imgstream_fbs_fb_ops */
    void *imgstream_fbs_interp;                              /**< @brief interpreter */
    struct imgstream_fbserv_listener imgstream_fbs_listener;           /**< @brief data for listening */
    struct imgstream_fbserv_client imgstream_fbs_clients[IMGSTREAM_FBSERV_MAX_CLIENTS]; /**< @brief connected clients */

    int (*imgstream_fbs_is_listening)(struct imgstream_fbserv_obj *);          /**< @brief return 1 if listening, else 0 */
    int (*imgstream_fbs_listen_on_port)(struct imgstream_fbserv_obj *, int);  /**< @brief return 1 on success, 0 on failure */
    void (*imgstream_fbs_open_server_handler)(struct imgstream_fbserv_obj *);   /**< @brief platform/toolkit method to open listener handler */
    void (*imgstream_fbs_close_server_handler)(struct imgstream_fbserv_obj *);   /**< @brief platform/toolkit method to close handler listener */
    void (*imgstream_fbs_open_client_handler)(struct imgstream_fbserv_obj *, int, void *);   /**< @brief platform/toolkit specific client handler setup */
    void (*imgstream_fbs_close_client_handler)(struct imgstream_fbserv_obj *, int);   /**< @brief platform/toolkit method to close handler for client at index client_id */
    void (*imgstream_fbs_open_ipc_client_handler)(struct imgstream_fbserv_obj *, int, void *);
    void (*imgstream_fbs_close_ipc_client_handler)(struct imgstream_fbserv_obj *, int);

    void (*imgstream_fbs_callback)(void *);                  /**< @brief callback function */
    void *imgstream_fbs_clientData;
    struct bu_vls *msgs;
    int imgstream_fbs_mode;                                  /**< @brief 0-off, 1-underlay, 2-interlay, 3-overlay */

    char imgstream_fbs_auth_token[IMGSTREAM_FBSERV_AUTH_TOKEN_LEN + 1]; /**< @brief session token; empty = no auth required */
    int imgstream_fbs_require_auth;     /**< @brief !0 = reject clients that don't send MSG_FBAUTH */
    void *imgstream_fbs_tls_ctx;        /**< @brief opaque SSL_CTX* for TLS; NULL = no TLS */
    void *imgstream_fbs_pkg_tls_ctx;    /**< @brief opaque pkg_tls_ctx_t* for framed MSG_FBTLS */
    char imgstream_fbs_tls_fingerprint[IMGSTREAM_FBSERV_AUTH_TOKEN_LEN + 1];
    int imgstream_fbs_network_policy;   /**< @brief enum imgstream_fbserv_network_policy */
};

struct imgstream_fbserv_pkg_handlers {
    void (*unknown)(struct pkg_conn *, char *);
    void (*auth)(struct pkg_conn *, char *);
    void (*open)(struct pkg_conn *, char *);
    void (*close)(struct pkg_conn *, char *);
    void (*free)(struct pkg_conn *, char *);
    void (*clear)(struct pkg_conn *, char *);
    void (*read)(struct pkg_conn *, char *);
    void (*write)(struct pkg_conn *, char *);
    void (*readrect)(struct pkg_conn *, char *);
    void (*writerect)(struct pkg_conn *, char *);
    void (*bwreadrect)(struct pkg_conn *, char *);
    void (*bwwriterect)(struct pkg_conn *, char *);
    void (*cursor)(struct pkg_conn *, char *);
    void (*getcursor)(struct pkg_conn *, char *);
    void (*setcursor)(struct pkg_conn *, char *);
    void (*scursor)(struct pkg_conn *, char *);
    void (*window)(struct pkg_conn *, char *);
    void (*zoom)(struct pkg_conn *, char *);
    void (*view)(struct pkg_conn *, char *);
    void (*getview)(struct pkg_conn *, char *);
    void (*rmap)(struct pkg_conn *, char *);
    void (*wmap)(struct pkg_conn *, char *);
    void (*flush)(struct pkg_conn *, char *);
    void (*poll)(struct pkg_conn *, char *);
    void (*help)(struct pkg_conn *, char *);
};

struct imgstream_fbserv_process_result {
    size_t bytes_read;
    int messages_processed;
    int would_block;
    int disconnected;
    int error;
};

typedef void (*imgstream_fbserv_drop_client_fn)(struct imgstream_fbserv_obj *fbsp, int sub);

IMGSTREAM_EXPORT int imgstream_fbserv_pkg_switch_init(
	struct pkg_switch *pswitch,
	size_t switch_count,
	const struct imgstream_fbserv_pkg_handlers *handlers);
IMGSTREAM_EXPORT struct imgstream_fbserv_obj *imgstream_fbserv_conn_obj(struct pkg_conn *pcp);
IMGSTREAM_EXPORT int imgstream_fbserv_framebuffer_available(
	const struct imgstream_fbserv_obj *fbsp);
IMGSTREAM_EXPORT int imgstream_fbserv_data_guard(struct pkg_conn *pcp, char *buf);
IMGSTREAM_EXPORT void imgstream_fbserv_handle_unknown(struct pkg_conn *pcp, char *buf);
IMGSTREAM_EXPORT void imgstream_fbserv_handle_auth(struct pkg_conn *pcp, char *buf);
IMGSTREAM_EXPORT void imgstream_fbserv_process_existing_client(
	void *client_data,
	int mask,
	imgstream_fbserv_drop_client_fn drop_client);
IMGSTREAM_EXPORT const char *imgstream_fbserv_obj_generate_token(struct imgstream_fbserv_obj *fbsp);
IMGSTREAM_EXPORT int imgstream_fbserv_obj_set_network_policy(struct imgstream_fbserv_obj *fbsp,
	enum imgstream_fbserv_network_policy policy);
IMGSTREAM_EXPORT enum imgstream_fbserv_network_policy imgstream_fbserv_obj_network_policy(
	const struct imgstream_fbserv_obj *fbsp);
/** NULL means all interfaces; a non-NULL result must be honored by transports. */
IMGSTREAM_EXPORT const char *imgstream_fbserv_obj_listener_interface(
	const struct imgstream_fbserv_obj *fbsp);
/** Validate the security state required before opening the configured TCP listener. */
IMGSTREAM_EXPORT int imgstream_fbserv_obj_network_ready(const struct imgstream_fbserv_obj *fbsp);
IMGSTREAM_EXPORT int imgstream_fbserv_obj_init(struct imgstream_fbserv_obj *fbsp);
IMGSTREAM_EXPORT int imgstream_fbserv_set_backend(struct imgstream_fbserv_obj *fbsp,
	const struct imgstream_fbserv_fb_ops *ops,
	void *ctx);
IMGSTREAM_EXPORT void imgstream_fbserv_clear_backend(struct imgstream_fbserv_obj *fbsp);
/** Install or detach an imgstream framebuffer as the protocol backend. */
IMGSTREAM_EXPORT int imgstream_fbserv_set_framebuffer(
	struct imgstream_fbserv_obj *fbsp, imgstream_fb_t *fb);
IMGSTREAM_EXPORT void imgstream_fbserv_set_transport(struct imgstream_fbserv_obj *fbsp,
	const struct imgstream_fbserv_transport_ops *ops);
IMGSTREAM_EXPORT void imgstream_fbserv_clear_transport(struct imgstream_fbserv_obj *fbsp);
IMGSTREAM_EXPORT int imgstream_fbserv_can_open_ipc(const struct imgstream_fbserv_obj *fbsp);
IMGSTREAM_EXPORT int imgstream_fbserv_can_open_network(const struct imgstream_fbserv_obj *fbsp);
IMGSTREAM_EXPORT int imgstream_fbserv_can_close(const struct imgstream_fbserv_obj *fbsp);
IMGSTREAM_EXPORT int imgstream_fbserv_listener_port(const struct imgstream_fbserv_obj *fbsp);
IMGSTREAM_EXPORT int imgstream_fbserv_listener_fd(const struct imgstream_fbserv_obj *fbsp);
IMGSTREAM_EXPORT void imgstream_fbserv_set_listener_fd(struct imgstream_fbserv_obj *fbsp, int fd);
IMGSTREAM_EXPORT void *imgstream_fbserv_listener_channel(const struct imgstream_fbserv_obj *fbsp);
IMGSTREAM_EXPORT void imgstream_fbserv_set_listener_channel(struct imgstream_fbserv_obj *fbsp,
	void *chan);
IMGSTREAM_EXPORT void *imgstream_fbserv_listener_handler_data(struct imgstream_fbserv_obj *fbsp);
IMGSTREAM_EXPORT struct imgstream_fbserv_obj *imgstream_fbserv_listener_owner(void *listener_data);
IMGSTREAM_EXPORT int imgstream_fbserv_listener_data_fd(const void *listener_data);
IMGSTREAM_EXPORT struct pkg_listener *imgstream_fbserv_listener_data_pkg_listener(
	void *listener_data);
IMGSTREAM_EXPORT void imgstream_fbserv_set_listener_pkg_listener(struct imgstream_fbserv_obj *fbsp,
	struct pkg_listener *listener);
IMGSTREAM_EXPORT int imgstream_fbserv_client_active(const struct imgstream_fbserv_obj *fbsp,
	int sub);
IMGSTREAM_EXPORT int imgstream_fbserv_client_fd(const struct imgstream_fbserv_obj *fbsp, int sub);
IMGSTREAM_EXPORT struct pkg_conn *imgstream_fbserv_client_pkg(const struct imgstream_fbserv_obj *fbsp,
	int sub);
IMGSTREAM_EXPORT struct pkg_conn *imgstream_fbserv_client_data_pkg(void *client_data);
IMGSTREAM_EXPORT int imgstream_fbserv_client_data_fd(const void *client_data);
IMGSTREAM_EXPORT void *imgstream_fbserv_client_channel(const struct imgstream_fbserv_obj *fbsp,
	int sub);
IMGSTREAM_EXPORT void imgstream_fbserv_set_client_channel(struct imgstream_fbserv_obj *fbsp,
	int sub,
	void *chan);
IMGSTREAM_EXPORT void *imgstream_fbserv_client_handler(const struct imgstream_fbserv_obj *fbsp,
	int sub);
IMGSTREAM_EXPORT void imgstream_fbserv_set_client_handler(struct imgstream_fbserv_obj *fbsp,
	int sub,
	void *handler);
IMGSTREAM_EXPORT void *imgstream_fbserv_client_handler_data(struct imgstream_fbserv_obj *fbsp,
	int sub);
IMGSTREAM_EXPORT void imgstream_fbserv_set_client_data_channel(void *client_data,
	void *chan);
IMGSTREAM_EXPORT int imgstream_fbserv_framebuffer_backend_installed(
	const struct imgstream_fbserv_obj *fbsp);
IMGSTREAM_EXPORT int imgstream_fbserv_backend_op_installed(
	const struct imgstream_fbserv_obj *fbsp,
	enum imgstream_fbserv_backend_op op);
IMGSTREAM_EXPORT int imgstream_fbserv_backend_info(struct imgstream_fbserv_obj *fbsp,
	struct imgstream_fbserv_fb_info *info);
IMGSTREAM_EXPORT int imgstream_fbserv_backend_clear(struct imgstream_fbserv_obj *fbsp,
	const unsigned char rgb[3]);
IMGSTREAM_EXPORT ssize_t imgstream_fbserv_backend_read(struct imgstream_fbserv_obj *fbsp,
	int x,
	int y,
	unsigned char *rgb,
	size_t count);
IMGSTREAM_EXPORT ssize_t imgstream_fbserv_backend_write(struct imgstream_fbserv_obj *fbsp,
	int x,
	int y,
	const unsigned char *rgb,
	size_t count);
IMGSTREAM_EXPORT int imgstream_fbserv_backend_readrect(struct imgstream_fbserv_obj *fbsp,
	int xmin,
	int ymin,
	int width,
	int height,
	unsigned char *rgb);
IMGSTREAM_EXPORT int imgstream_fbserv_backend_writerect(struct imgstream_fbserv_obj *fbsp,
	int xmin,
	int ymin,
	int width,
	int height,
	const unsigned char *rgb);
IMGSTREAM_EXPORT int imgstream_fbserv_backend_bwreadrect(struct imgstream_fbserv_obj *fbsp,
	int xmin,
	int ymin,
	int width,
	int height,
	unsigned char *bw);
IMGSTREAM_EXPORT int imgstream_fbserv_backend_bwwriterect(struct imgstream_fbserv_obj *fbsp,
	int xmin,
	int ymin,
	int width,
	int height,
	const unsigned char *bw);
IMGSTREAM_EXPORT int imgstream_fbserv_backend_cursor(struct imgstream_fbserv_obj *fbsp,
	int mode,
	int x,
	int y);
IMGSTREAM_EXPORT int imgstream_fbserv_backend_getcursor(struct imgstream_fbserv_obj *fbsp,
	int *mode,
	int *x,
	int *y);
IMGSTREAM_EXPORT int imgstream_fbserv_backend_setcursor(struct imgstream_fbserv_obj *fbsp,
	const unsigned char *bits,
	int xbits,
	int ybits,
	int xorig,
	int yorig);
IMGSTREAM_EXPORT int imgstream_fbserv_backend_scursor(struct imgstream_fbserv_obj *fbsp,
	int mode,
	int x,
	int y);
IMGSTREAM_EXPORT int imgstream_fbserv_backend_window(struct imgstream_fbserv_obj *fbsp,
	int xcenter,
	int ycenter);
IMGSTREAM_EXPORT int imgstream_fbserv_backend_zoom(struct imgstream_fbserv_obj *fbsp,
	int xzoom,
	int yzoom);
IMGSTREAM_EXPORT int imgstream_fbserv_backend_view(struct imgstream_fbserv_obj *fbsp,
	int xcenter,
	int ycenter,
	int xzoom,
	int yzoom);
IMGSTREAM_EXPORT int imgstream_fbserv_backend_getview(struct imgstream_fbserv_obj *fbsp,
	int *xcenter,
	int *ycenter,
	int *xzoom,
	int *yzoom);
IMGSTREAM_EXPORT int imgstream_fbserv_backend_rmap(struct imgstream_fbserv_obj *fbsp,
	struct imgstream_fbserv_colormap *cmap);
IMGSTREAM_EXPORT int imgstream_fbserv_backend_wmap(struct imgstream_fbserv_obj *fbsp,
	const struct imgstream_fbserv_colormap *cmap);
IMGSTREAM_EXPORT int imgstream_fbserv_backend_flush(struct imgstream_fbserv_obj *fbsp);
IMGSTREAM_EXPORT int imgstream_fbserv_backend_poll(struct imgstream_fbserv_obj *fbsp);
IMGSTREAM_EXPORT int imgstream_fbserv_backend_help(struct imgstream_fbserv_obj *fbsp);

/* Complete framebuffer server lifecycle and packet transport API. */
IMGSTREAM_EXPORT int imgstream_fbs_init(struct imgstream_fbserv_obj *fbsp);
IMGSTREAM_EXPORT int imgstream_fbs_open(struct imgstream_fbserv_obj *fbsp, int port);
IMGSTREAM_EXPORT int imgstream_fbs_close(struct imgstream_fbserv_obj *fbsp);
IMGSTREAM_EXPORT void *imgstream_fbs_tls_server_context_create(const char *certfile,
	const char *keyfile);
IMGSTREAM_EXPORT void imgstream_fbs_tls_server_context_destroy(void *ctx);
/** Write the server certificate's lowercase SHA-256 fingerprint. */
IMGSTREAM_EXPORT int imgstream_fbs_tls_server_sha256(void *ctx,
	char fingerprint[IMGSTREAM_FBSERV_AUTH_TOKEN_LEN + 1]);
/** Enable pinned TLS for subsequent TCP clients via MSG_FBTLS. */
IMGSTREAM_EXPORT int imgstream_fbs_tls_enable(struct imgstream_fbserv_obj *fbsp,
	const char *certfile, const char *keyfile);
/** Disable framed TLS and release the server identity. */
IMGSTREAM_EXPORT void imgstream_fbs_tls_disable(struct imgstream_fbserv_obj *fbsp);
/** Return the active server public-key fingerprint, or NULL. */
IMGSTREAM_EXPORT const char *imgstream_fbs_tls_fingerprint(const struct imgstream_fbserv_obj *fbsp);
/** Advance one client's non-blocking TLS handshake. */
IMGSTREAM_EXPORT int imgstream_fbs_client_tls_step(struct imgstream_fbserv_obj *fbsp, int client_id);
/** Return non-zero when application protocol messages may be processed. */
IMGSTREAM_EXPORT int imgstream_fbs_client_transport_ready(const struct imgstream_fbserv_obj *fbsp,
	int client_id);
IMGSTREAM_EXPORT int imgstream_fbs_set_network_policy(struct imgstream_fbserv_obj *fbsp,
	enum imgstream_fbserv_network_policy policy);
IMGSTREAM_EXPORT enum imgstream_fbserv_network_policy imgstream_fbs_network_policy(
	const struct imgstream_fbserv_obj *fbsp);
IMGSTREAM_EXPORT const char *imgstream_fbs_listener_interface(
	const struct imgstream_fbserv_obj *fbsp);
IMGSTREAM_EXPORT int imgstream_fbs_network_ready(const struct imgstream_fbserv_obj *fbsp);
IMGSTREAM_EXPORT int imgstream_fbs_set_backend(struct imgstream_fbserv_obj *fbsp,
	const struct imgstream_fbserv_fb_ops *ops,
	void *ctx);
IMGSTREAM_EXPORT void imgstream_fbs_clear_backend(struct imgstream_fbserv_obj *fbsp);
IMGSTREAM_EXPORT void imgstream_fbs_set_transport(struct imgstream_fbserv_obj *fbsp,
	const struct imgstream_fbserv_transport_ops *ops);
IMGSTREAM_EXPORT void imgstream_fbs_clear_transport(struct imgstream_fbserv_obj *fbsp);
IMGSTREAM_EXPORT int imgstream_fbs_can_open_ipc(const struct imgstream_fbserv_obj *fbsp);
IMGSTREAM_EXPORT int imgstream_fbs_can_open_network(const struct imgstream_fbserv_obj *fbsp);
IMGSTREAM_EXPORT int imgstream_fbs_can_close(const struct imgstream_fbserv_obj *fbsp);
IMGSTREAM_EXPORT int imgstream_fbs_listener_port(const struct imgstream_fbserv_obj *fbsp);
IMGSTREAM_EXPORT int imgstream_fbs_listener_fd(const struct imgstream_fbserv_obj *fbsp);
IMGSTREAM_EXPORT void imgstream_fbs_set_listener_fd(struct imgstream_fbserv_obj *fbsp, int fd);
IMGSTREAM_EXPORT void *imgstream_fbs_listener_channel(const struct imgstream_fbserv_obj *fbsp);
IMGSTREAM_EXPORT void imgstream_fbs_set_listener_channel(struct imgstream_fbserv_obj *fbsp,
	void *chan);
IMGSTREAM_EXPORT void *imgstream_fbs_listener_handler_data(struct imgstream_fbserv_obj *fbsp);
IMGSTREAM_EXPORT struct imgstream_fbserv_obj *imgstream_fbs_listener_owner(void *listener_data);
IMGSTREAM_EXPORT int imgstream_fbs_listener_data_fd(const void *listener_data);
IMGSTREAM_EXPORT struct pkg_listener *imgstream_fbs_listener_data_pkg_listener(
	void *listener_data);
IMGSTREAM_EXPORT void imgstream_fbs_set_listener_pkg_listener(struct imgstream_fbserv_obj *fbsp,
	struct pkg_listener *listener);
IMGSTREAM_EXPORT int imgstream_fbs_client_active(const struct imgstream_fbserv_obj *fbsp, int sub);
IMGSTREAM_EXPORT int imgstream_fbs_client_fd(const struct imgstream_fbserv_obj *fbsp, int sub);
IMGSTREAM_EXPORT struct pkg_conn *imgstream_fbs_client_pkg(const struct imgstream_fbserv_obj *fbsp,
	int sub);
IMGSTREAM_EXPORT struct pkg_conn *imgstream_fbs_client_data_pkg(void *client_data);
IMGSTREAM_EXPORT int imgstream_fbs_client_data_fd(const void *client_data);
IMGSTREAM_EXPORT void *imgstream_fbs_client_channel(const struct imgstream_fbserv_obj *fbsp,
	int sub);
IMGSTREAM_EXPORT void imgstream_fbs_set_client_channel(struct imgstream_fbserv_obj *fbsp,
	int sub,
	void *chan);
IMGSTREAM_EXPORT void *imgstream_fbs_client_handler(const struct imgstream_fbserv_obj *fbsp,
	int sub);
IMGSTREAM_EXPORT void imgstream_fbs_set_client_handler(struct imgstream_fbserv_obj *fbsp,
	int sub,
	void *handler);
IMGSTREAM_EXPORT void *imgstream_fbs_client_handler_data(struct imgstream_fbserv_obj *fbsp,
	int sub);
IMGSTREAM_EXPORT void imgstream_fbs_set_client_data_channel(void *client_data,
	void *chan);
IMGSTREAM_EXPORT int imgstream_fbs_framebuffer_backend_installed(
	const struct imgstream_fbserv_obj *fbsp);
IMGSTREAM_EXPORT int imgstream_fbs_framebuffer_info(struct imgstream_fbserv_obj *fbsp,
	struct imgstream_fbserv_fb_info *info);
IMGSTREAM_EXPORT int imgstream_fbs_framebuffer_writerect(struct imgstream_fbserv_obj *fbsp,
	int xmin,
	int ymin,
	int width,
	int height,
	const unsigned char *rgb);
IMGSTREAM_EXPORT int imgstream_fbs_framebuffer_view(struct imgstream_fbserv_obj *fbsp,
	int xcenter,
	int ycenter,
	int xzoom,
	int yzoom);
IMGSTREAM_EXPORT int imgstream_fbs_framebuffer_cursor(struct imgstream_fbserv_obj *fbsp,
	int mode,
	int x,
	int y);
IMGSTREAM_EXPORT int imgstream_fbs_framebuffer_flush(struct imgstream_fbserv_obj *fbsp);
IMGSTREAM_EXPORT int imgstream_fbs_framebuffer_poll(struct imgstream_fbserv_obj *fbsp);
IMGSTREAM_EXPORT struct pkg_switch *imgstream_fbs_pkg_switch(void);
IMGSTREAM_EXPORT void imgstream_fbs_setup_socket(int fd);
IMGSTREAM_EXPORT int imgstream_fbs_new_client(struct imgstream_fbserv_obj *fbsp,
	struct pkg_conn *pcp,
	void *data);
IMGSTREAM_EXPORT int imgstream_fbs_process_client_bytes(struct imgstream_fbserv_obj *fbsp,
	int sub,
	const unsigned char *data,
	size_t data_size,
	unsigned char **remaining,
	size_t *remaining_size,
	struct imgstream_fbserv_process_result *result);
IMGSTREAM_EXPORT int imgstream_fbs_drain_client(struct imgstream_fbserv_obj *fbsp,
	int sub,
	size_t byte_budget,
	int iteration_limit,
	int64_t time_budget_usec,
	struct imgstream_fbserv_process_result *result);
IMGSTREAM_EXPORT void imgstream_fbs_existing_client_handler(void *client_data, int mask);
IMGSTREAM_EXPORT void imgstream_fbs_drop_client(struct imgstream_fbserv_obj *fbsp, int sub);
IMGSTREAM_EXPORT int imgstream_fbs_drop_ipc_clients(struct imgstream_fbserv_obj *fbsp);
IMGSTREAM_EXPORT int imgstream_fbs_open_ipc(struct imgstream_fbserv_obj *fbsp);
IMGSTREAM_EXPORT const char *imgstream_fbs_ipc_child_addr_env(struct imgstream_fbserv_obj *fbsp);
/** Copy up to two unique child descriptors for an inherited IPC connection. */
IMGSTREAM_EXPORT size_t imgstream_fbs_ipc_child_fds(struct imgstream_fbserv_obj *fbsp, int fds[2]);
/** Release the parent's copy of the child endpoint after launching the client. */
IMGSTREAM_EXPORT void imgstream_fbs_close_ipc_child(struct imgstream_fbserv_obj *fbsp);
/** Generate a NUL-terminated token in a buffer of at least IMGSTREAM_FBSERV_AUTH_TOKEN_LEN + 1 bytes. */
IMGSTREAM_EXPORT int imgstream_fbs_create_token(char *token, size_t token_size);
IMGSTREAM_EXPORT const char *imgstream_fbs_generate_token(struct imgstream_fbserv_obj *fbsp);

__END_DECLS

#endif /* IMGSTREAM_FBSERV_H */
/** @} */

/*
 * Local Variables:
 * tab-width: 8
 * mode: C
 * indent-tabs-mode: t
 * c-file-style: "stroustrup"
 * End:
 * ex: shiftwidth=4 tabstop=8
 */
