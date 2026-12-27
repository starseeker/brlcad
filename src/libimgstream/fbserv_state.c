/*                    F B S E R V _ S T A T E . C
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
/** @file libimgstream/fbserv_state.c */

#include "common.h"

#include <stdlib.h>
#include <string.h>

#include "bu/defines.h"
#include "bu/str.h"
#include "imgstream/fbserv.h"


static int
imgstream_fbserv_has_backend(const struct imgstream_fbserv_obj *fbsp)
{
    return fbsp && fbsp->imgstream_fbs_fb_ops && fbsp->imgstream_fbs_fb_ctx;
}


const char *
imgstream_fbserv_obj_generate_token(struct imgstream_fbserv_obj *fbsp)
{
    const char *env_token;

    if (!fbsp)
	return NULL;

    env_token = getenv(IMGSTREAM_FBSERV_AUTH_TOKEN_ENVVAR);
    if (env_token && imgstream_fbserv_verify_token(env_token, env_token)) {
	bu_strlcpy(fbsp->imgstream_fbs_auth_token, env_token,
	    sizeof(fbsp->imgstream_fbs_auth_token));
    } else {
	imgstream_fbserv_generate_token(fbsp->imgstream_fbs_auth_token);
    }

    return fbsp->imgstream_fbs_auth_token;
}


int
imgstream_fbserv_obj_set_network_policy(struct imgstream_fbserv_obj *fbsp,
	enum imgstream_fbserv_network_policy policy)
{
    if (!fbsp || (policy != IMGSTREAM_FBSERV_NETWORK_LOOPBACK &&
	policy != IMGSTREAM_FBSERV_NETWORK_SECURE_REMOTE &&
	policy != IMGSTREAM_FBSERV_NETWORK_INSECURE_REMOTE))
	return BRLCAD_ERROR;

    fbsp->imgstream_fbs_network_policy = (int)policy;
    return BRLCAD_OK;
}


enum imgstream_fbserv_network_policy
imgstream_fbserv_obj_network_policy(const struct imgstream_fbserv_obj *fbsp)
{
    if (!fbsp)
	return IMGSTREAM_FBSERV_NETWORK_LOOPBACK;
    return (enum imgstream_fbserv_network_policy)fbsp->imgstream_fbs_network_policy;
}


const char *
imgstream_fbserv_obj_listener_interface(const struct imgstream_fbserv_obj *fbsp)
{
    return imgstream_fbserv_obj_network_policy(fbsp) == IMGSTREAM_FBSERV_NETWORK_LOOPBACK ?
	"127.0.0.1" : NULL;
}


int
imgstream_fbserv_obj_network_ready(const struct imgstream_fbserv_obj *fbsp)
{
    if (!fbsp)
	return 0;
    if (imgstream_fbserv_obj_network_policy(fbsp) != IMGSTREAM_FBSERV_NETWORK_SECURE_REMOTE)
	return 1;
    return fbsp->imgstream_fbs_require_auth && fbsp->imgstream_fbs_tls_ctx &&
	imgstream_fbserv_verify_token(fbsp->imgstream_fbs_auth_token, fbsp->imgstream_fbs_auth_token);
}


int
imgstream_fbserv_obj_init(struct imgstream_fbserv_obj *fbsp)
{
    if (!fbsp)
	return BRLCAD_ERROR;

    memset(fbsp, 0, sizeof(*fbsp));
    fbsp->imgstream_fbs_listener.fbsl_fd = -1;
    fbsp->imgstream_fbs_listener.fbsl_port = -1;
    fbsp->imgstream_fbs_listener.fbsl_fbsp = fbsp;
    fbsp->imgstream_fbs_network_policy = IMGSTREAM_FBSERV_NETWORK_LOOPBACK;
    return BRLCAD_OK;
}


int
imgstream_fbserv_set_backend(struct imgstream_fbserv_obj *fbsp,
	const struct imgstream_fbserv_fb_ops *ops,
	void *ctx)
{
    if (!fbsp || !ops || !ctx || !ops->info)
	return BRLCAD_ERROR;

    fbsp->imgstream_fbs_fb_ops = ops;
    fbsp->imgstream_fbs_fb_ctx = ctx;
    return BRLCAD_OK;
}


void
imgstream_fbserv_clear_backend(struct imgstream_fbserv_obj *fbsp)
{
    if (!fbsp)
	return;

    fbsp->imgstream_fbs_fb_ops = NULL;
    fbsp->imgstream_fbs_fb_ctx = NULL;
}


void
imgstream_fbserv_set_transport(struct imgstream_fbserv_obj *fbsp, const struct imgstream_fbserv_transport_ops *ops)
{
    if (!fbsp)
	return;

    if (!ops) {
	imgstream_fbserv_clear_transport(fbsp);
	return;
    }

    fbsp->imgstream_fbs_is_listening = ops->is_listening;
    fbsp->imgstream_fbs_listen_on_port = ops->listen_on_port;
    fbsp->imgstream_fbs_open_server_handler = ops->open_server_handler;
    fbsp->imgstream_fbs_close_server_handler = ops->close_server_handler;
    fbsp->imgstream_fbs_open_client_handler = ops->open_client_handler;
    fbsp->imgstream_fbs_close_client_handler = ops->close_client_handler;
    fbsp->imgstream_fbs_open_ipc_client_handler = ops->open_ipc_client_handler;
    fbsp->imgstream_fbs_close_ipc_client_handler = ops->close_ipc_client_handler;
}


void
imgstream_fbserv_clear_transport(struct imgstream_fbserv_obj *fbsp)
{
    if (!fbsp)
	return;

    fbsp->imgstream_fbs_is_listening = NULL;
    fbsp->imgstream_fbs_listen_on_port = NULL;
    fbsp->imgstream_fbs_open_server_handler = NULL;
    fbsp->imgstream_fbs_close_server_handler = NULL;
    fbsp->imgstream_fbs_open_client_handler = NULL;
    fbsp->imgstream_fbs_close_client_handler = NULL;
    fbsp->imgstream_fbs_open_ipc_client_handler = NULL;
    fbsp->imgstream_fbs_close_ipc_client_handler = NULL;
}


int
imgstream_fbserv_can_open_ipc(const struct imgstream_fbserv_obj *fbsp)
{
    return fbsp && fbsp->imgstream_fbs_open_ipc_client_handler &&
	(fbsp->imgstream_fbs_close_ipc_client_handler || fbsp->imgstream_fbs_close_client_handler);
}


int
imgstream_fbserv_can_open_network(const struct imgstream_fbserv_obj *fbsp)
{
    return fbsp && fbsp->imgstream_fbs_is_listening &&
	fbsp->imgstream_fbs_listen_on_port && fbsp->imgstream_fbs_open_server_handler;
}


int
imgstream_fbserv_can_close(const struct imgstream_fbserv_obj *fbsp)
{
    return fbsp && fbsp->imgstream_fbs_close_server_handler;
}


int
imgstream_fbserv_listener_port(const struct imgstream_fbserv_obj *fbsp)
{
    return fbsp ? fbsp->imgstream_fbs_listener.fbsl_port : -1;
}


int
imgstream_fbserv_listener_fd(const struct imgstream_fbserv_obj *fbsp)
{
    return fbsp ? fbsp->imgstream_fbs_listener.fbsl_fd : -1;
}


void
imgstream_fbserv_set_listener_fd(struct imgstream_fbserv_obj *fbsp, int fd)
{
    if (!fbsp)
	return;
    fbsp->imgstream_fbs_listener.fbsl_fd = fd;
}


void *
imgstream_fbserv_listener_channel(const struct imgstream_fbserv_obj *fbsp)
{
    return fbsp ? fbsp->imgstream_fbs_listener.fbsl_chan : NULL;
}


void
imgstream_fbserv_set_listener_channel(struct imgstream_fbserv_obj *fbsp, void *chan)
{
    if (!fbsp)
	return;
    fbsp->imgstream_fbs_listener.fbsl_chan = chan;
}


void *
imgstream_fbserv_listener_handler_data(struct imgstream_fbserv_obj *fbsp)
{
    return fbsp ? (void *)&fbsp->imgstream_fbs_listener : NULL;
}


struct imgstream_fbserv_obj *
imgstream_fbserv_listener_owner(void *listener_data)
{
    struct imgstream_fbserv_listener *fbslp = (struct imgstream_fbserv_listener *)listener_data;
    return fbslp ? fbslp->fbsl_fbsp : NULL;
}


int
imgstream_fbserv_listener_data_fd(const void *listener_data)
{
    const struct imgstream_fbserv_listener *fbslp =
	(const struct imgstream_fbserv_listener *)listener_data;
    return fbslp ? fbslp->fbsl_fd : -1;
}


struct pkg_listener *
imgstream_fbserv_listener_data_pkg_listener(void *listener_data)
{
    struct imgstream_fbserv_listener *fbslp = (struct imgstream_fbserv_listener *)listener_data;
    return fbslp ? fbslp->fbsl_listener : NULL;
}


void
imgstream_fbserv_set_listener_pkg_listener(struct imgstream_fbserv_obj *fbsp,
	struct pkg_listener *listener)
{
    if (!fbsp)
	return;
    fbsp->imgstream_fbs_listener.fbsl_listener = listener;
}


int
imgstream_fbserv_client_active(const struct imgstream_fbserv_obj *fbsp, int sub)
{
    return fbsp && sub >= 0 && sub < IMGSTREAM_FBSERV_MAX_CLIENTS &&
	fbsp->imgstream_fbs_clients[sub].fbsc_fd != 0;
}


int
imgstream_fbserv_client_fd(const struct imgstream_fbserv_obj *fbsp, int sub)
{
    if (!fbsp || sub < 0 || sub >= IMGSTREAM_FBSERV_MAX_CLIENTS)
	return -1;
    return fbsp->imgstream_fbs_clients[sub].fbsc_fd;
}


struct pkg_conn *
imgstream_fbserv_client_pkg(const struct imgstream_fbserv_obj *fbsp, int sub)
{
    if (!fbsp || sub < 0 || sub >= IMGSTREAM_FBSERV_MAX_CLIENTS)
	return NULL;
    return fbsp->imgstream_fbs_clients[sub].fbsc_pkg;
}


struct pkg_conn *
imgstream_fbserv_client_data_pkg(void *client_data)
{
    struct imgstream_fbserv_client *fbscp = (struct imgstream_fbserv_client *)client_data;
    return fbscp ? fbscp->fbsc_pkg : NULL;
}


int
imgstream_fbserv_client_data_fd(const void *client_data)
{
    const struct imgstream_fbserv_client *fbscp =
	(const struct imgstream_fbserv_client *)client_data;
    return fbscp ? fbscp->fbsc_fd : -1;
}


void *
imgstream_fbserv_client_channel(const struct imgstream_fbserv_obj *fbsp, int sub)
{
    if (!fbsp || sub < 0 || sub >= IMGSTREAM_FBSERV_MAX_CLIENTS)
	return NULL;
    return fbsp->imgstream_fbs_clients[sub].fbsc_chan;
}


void
imgstream_fbserv_set_client_channel(struct imgstream_fbserv_obj *fbsp, int sub, void *chan)
{
    if (!fbsp || sub < 0 || sub >= IMGSTREAM_FBSERV_MAX_CLIENTS)
	return;
    fbsp->imgstream_fbs_clients[sub].fbsc_chan = chan;
}


void *
imgstream_fbserv_client_handler(const struct imgstream_fbserv_obj *fbsp, int sub)
{
    if (!fbsp || sub < 0 || sub >= IMGSTREAM_FBSERV_MAX_CLIENTS)
	return NULL;
    return fbsp->imgstream_fbs_clients[sub].fbsc_handler;
}


void
imgstream_fbserv_set_client_handler(struct imgstream_fbserv_obj *fbsp, int sub, void *handler)
{
    if (!fbsp || sub < 0 || sub >= IMGSTREAM_FBSERV_MAX_CLIENTS)
	return;
    fbsp->imgstream_fbs_clients[sub].fbsc_handler = handler;
}


void *
imgstream_fbserv_client_handler_data(struct imgstream_fbserv_obj *fbsp, int sub)
{
    if (!fbsp || sub < 0 || sub >= IMGSTREAM_FBSERV_MAX_CLIENTS)
	return NULL;
    if (fbsp->imgstream_fbs_clients[sub].fbsc_fd == 0)
	return NULL;
    return (void *)&fbsp->imgstream_fbs_clients[sub];
}


void
imgstream_fbserv_set_client_data_channel(void *client_data, void *chan)
{
    struct imgstream_fbserv_client *fbscp = (struct imgstream_fbserv_client *)client_data;
    if (!fbscp)
	return;
    fbscp->fbsc_chan = chan;
}


int
imgstream_fbserv_framebuffer_backend_installed(const struct imgstream_fbserv_obj *fbsp)
{
    return imgstream_fbserv_has_backend(fbsp);
}


/*
 * Local Variables:
 * tab-width: 8
 * mode: C
 * indent-tabs-mode: t
 * c-file-style: "stroustrup"
 * End:
 * ex: shiftwidth=4 tabstop=8
 */
