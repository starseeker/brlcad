/*                    F B S E R V _ P K G . C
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
/** @file libimgstream/fbserv_pkg.c */

#include "common.h"

#include <stdlib.h>

#include "bu/defines.h"
#include "bu/log.h"
#include "imgstream/fbserv.h"
#include "pkg.h"


static void
imgstream_fbserv_pkg_missing_handler(struct pkg_conn *pcp, char *buf)
{
    if (pcp)
	bu_log("fbserv: no handler installed for message type %d\n",
	    pcp->pkc_type);
    if (buf)
	(void)free(buf);
}


static void
imgstream_fbserv_pkg_handle_tls(struct pkg_conn *pcp, char *buf)
{
    if (pcp && pcp->pkc_server_data) {
	struct imgstream_fbserv_client *client = (struct imgstream_fbserv_client *)pcp->pkc_server_data;
	struct imgstream_fbserv_obj *fbsp = client->fbsc_fbsp;
	const char unsupported = 0;
	const char supported = 1;
	int enable = fbsp && fbsp->imgstream_fbs_pkg_tls_ctx && !client->fbsc_is_ipc &&
	    buf && pcp->pkc_len == 1 && buf[0] == 1 &&
	    client->fbsc_tls_state == IMGSTREAM_FBS_TLS_NEGOTIATING;
	if (pkg_send(IMGSTREAM_FBSERV_MSG_FBTLS, enable ? &supported : &unsupported, 1, pcp) != 1)
	    enable = 0;
	if (enable)
	    client->fbsc_tls_state = IMGSTREAM_FBS_TLS_HANDSHAKING;
	else
	    client->fbsc_pending_drop = 1;
    }
    free(buf);
}


#define IMGSTREAM_FBSERV_HANDLER(_handlers, _name) \
    ((_handlers) && (_handlers)->_name ? (_handlers)->_name : imgstream_fbserv_pkg_missing_handler)


static void
imgstream_fbserv_pkg_switch_set(struct pkg_switch *entry,
	unsigned short type,
	pkg_callback handler,
	const char *title)
{
    entry->pks_type = type;
    entry->pks_handler = handler;
    entry->pks_title = title;
    entry->pks_user_data = NULL;
}


int
imgstream_fbserv_pkg_switch_init(struct pkg_switch *pswitch,
	size_t switch_count,
	const struct imgstream_fbserv_pkg_handlers *handlers)
{
    if (!pswitch || switch_count < IMGSTREAM_FBSERV_PKG_SWITCH_COUNT)
	return BRLCAD_ERROR;

    imgstream_fbserv_pkg_switch_set(&pswitch[0], IMGSTREAM_FBSERV_MSG_FBAUTH,
	IMGSTREAM_FBSERV_HANDLER(handlers, auth), "Session Authentication");
    imgstream_fbserv_pkg_switch_set(&pswitch[1], IMGSTREAM_FBSERV_MSG_FBOPEN,
	IMGSTREAM_FBSERV_HANDLER(handlers, open), "Open Framebuffer");
    imgstream_fbserv_pkg_switch_set(&pswitch[2], IMGSTREAM_FBSERV_MSG_FBCLOSE,
	IMGSTREAM_FBSERV_HANDLER(handlers, close), "Close Framebuffer");
    imgstream_fbserv_pkg_switch_set(&pswitch[3], IMGSTREAM_FBSERV_MSG_FBCLEAR,
	IMGSTREAM_FBSERV_HANDLER(handlers, clear), "Clear Framebuffer");
    imgstream_fbserv_pkg_switch_set(&pswitch[4], IMGSTREAM_FBSERV_MSG_FBREAD,
	IMGSTREAM_FBSERV_HANDLER(handlers, read), "Read Pixels");
    imgstream_fbserv_pkg_switch_set(&pswitch[5], IMGSTREAM_FBSERV_MSG_FBWRITE,
	IMGSTREAM_FBSERV_HANDLER(handlers, write), "Write Pixels");
    imgstream_fbserv_pkg_switch_set(&pswitch[6],
	IMGSTREAM_FBSERV_MSG_FBWRITE + IMGSTREAM_FBSERV_MSG_NORETURN,
	IMGSTREAM_FBSERV_HANDLER(handlers, write), "Asynch write");
    imgstream_fbserv_pkg_switch_set(&pswitch[7], IMGSTREAM_FBSERV_MSG_FBCURSOR,
	IMGSTREAM_FBSERV_HANDLER(handlers, cursor), "Cursor");
    imgstream_fbserv_pkg_switch_set(&pswitch[8], IMGSTREAM_FBSERV_MSG_FBGETCURSOR,
	IMGSTREAM_FBSERV_HANDLER(handlers, getcursor), "Get Cursor");
    imgstream_fbserv_pkg_switch_set(&pswitch[9], IMGSTREAM_FBSERV_MSG_FBSCURSOR,
	IMGSTREAM_FBSERV_HANDLER(handlers, scursor), "Screen Cursor");
    imgstream_fbserv_pkg_switch_set(&pswitch[10], IMGSTREAM_FBSERV_MSG_FBWINDOW,
	IMGSTREAM_FBSERV_HANDLER(handlers, window), "Window");
    imgstream_fbserv_pkg_switch_set(&pswitch[11], IMGSTREAM_FBSERV_MSG_FBZOOM,
	IMGSTREAM_FBSERV_HANDLER(handlers, zoom), "Zoom");
    imgstream_fbserv_pkg_switch_set(&pswitch[12], IMGSTREAM_FBSERV_MSG_FBVIEW,
	IMGSTREAM_FBSERV_HANDLER(handlers, view), "View");
    imgstream_fbserv_pkg_switch_set(&pswitch[13], IMGSTREAM_FBSERV_MSG_FBGETVIEW,
	IMGSTREAM_FBSERV_HANDLER(handlers, getview), "Get View");
    imgstream_fbserv_pkg_switch_set(&pswitch[14], IMGSTREAM_FBSERV_MSG_FBRMAP,
	IMGSTREAM_FBSERV_HANDLER(handlers, rmap), "R Map");
    imgstream_fbserv_pkg_switch_set(&pswitch[15], IMGSTREAM_FBSERV_MSG_FBWMAP,
	IMGSTREAM_FBSERV_HANDLER(handlers, wmap), "W Map");
    imgstream_fbserv_pkg_switch_set(&pswitch[16], IMGSTREAM_FBSERV_MSG_FBHELP,
	IMGSTREAM_FBSERV_HANDLER(handlers, help), "Help Request");
    imgstream_fbserv_pkg_switch_set(&pswitch[17], IMGSTREAM_FBSERV_MSG_ERROR,
	IMGSTREAM_FBSERV_HANDLER(handlers, unknown), "Error Message");
    imgstream_fbserv_pkg_switch_set(&pswitch[18], IMGSTREAM_FBSERV_MSG_CLOSE,
	IMGSTREAM_FBSERV_HANDLER(handlers, unknown), "Close Connection");
    imgstream_fbserv_pkg_switch_set(&pswitch[19], IMGSTREAM_FBSERV_MSG_FBREADRECT,
	IMGSTREAM_FBSERV_HANDLER(handlers, readrect), "Read Rectangle");
    imgstream_fbserv_pkg_switch_set(&pswitch[20], IMGSTREAM_FBSERV_MSG_FBWRITERECT,
	IMGSTREAM_FBSERV_HANDLER(handlers, writerect), "Write Rectangle");
    imgstream_fbserv_pkg_switch_set(&pswitch[21],
	IMGSTREAM_FBSERV_MSG_FBWRITERECT + IMGSTREAM_FBSERV_MSG_NORETURN,
	IMGSTREAM_FBSERV_HANDLER(handlers, writerect), "Write Rectangle");
    imgstream_fbserv_pkg_switch_set(&pswitch[22], IMGSTREAM_FBSERV_MSG_FBBWREADRECT,
	IMGSTREAM_FBSERV_HANDLER(handlers, bwreadrect), "Read BW Rectangle");
    imgstream_fbserv_pkg_switch_set(&pswitch[23], IMGSTREAM_FBSERV_MSG_FBBWWRITERECT,
	IMGSTREAM_FBSERV_HANDLER(handlers, bwwriterect), "Write BW Rectangle");
    imgstream_fbserv_pkg_switch_set(&pswitch[24],
	IMGSTREAM_FBSERV_MSG_FBBWWRITERECT + IMGSTREAM_FBSERV_MSG_NORETURN,
	IMGSTREAM_FBSERV_HANDLER(handlers, bwwriterect), "Write BW Rectangle");
    imgstream_fbserv_pkg_switch_set(&pswitch[25], IMGSTREAM_FBSERV_MSG_FBFLUSH,
	IMGSTREAM_FBSERV_HANDLER(handlers, flush), "Flush Output");
    imgstream_fbserv_pkg_switch_set(&pswitch[26],
	IMGSTREAM_FBSERV_MSG_FBFLUSH + IMGSTREAM_FBSERV_MSG_NORETURN,
	IMGSTREAM_FBSERV_HANDLER(handlers, flush), "Flush Output");
    imgstream_fbserv_pkg_switch_set(&pswitch[27], IMGSTREAM_FBSERV_MSG_FBFREE,
	IMGSTREAM_FBSERV_HANDLER(handlers, free), "Free Resources");
    imgstream_fbserv_pkg_switch_set(&pswitch[28], IMGSTREAM_FBSERV_MSG_FBPOLL,
	IMGSTREAM_FBSERV_HANDLER(handlers, poll), "Handle Events");
    imgstream_fbserv_pkg_switch_set(&pswitch[29], IMGSTREAM_FBSERV_MSG_FBSETCURSOR,
	IMGSTREAM_FBSERV_HANDLER(handlers, setcursor), "Set Cursor Shape");
    imgstream_fbserv_pkg_switch_set(&pswitch[30],
	IMGSTREAM_FBSERV_MSG_FBSETCURSOR + IMGSTREAM_FBSERV_MSG_NORETURN,
	IMGSTREAM_FBSERV_HANDLER(handlers, setcursor), "Set Cursor Shape");
    imgstream_fbserv_pkg_switch_set(&pswitch[31], IMGSTREAM_FBSERV_MSG_FBTLS,
	imgstream_fbserv_pkg_handle_tls, "TLS Capability");
    imgstream_fbserv_pkg_switch_set(&pswitch[32], 0, NULL, NULL);

    return BRLCAD_OK;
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
