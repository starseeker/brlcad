/* db_revision_private.h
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
 * You should have received a copy of the GNU Lesser General Public License
 * along with this file; see the file named COPYING for more information.
 */
#ifndef LIBRT_DB_REVISION_PRIVATE_H
#define LIBRT_DB_REVISION_PRIVATE_H

#include "rt/db_revision.h"

struct revision_state;
revision_state *revision_get(const db_i *);
void revision_attach(db_i *, revision_state *);
bool revision_load_metadata(db_i *, const db5_raw_internal &);
void revision_refresh(db_i *);
void revision_destroy(revision_state *);
bool batch_frame(const bu_external *, const char *, db5_raw_internal &, bool);
db_batch_status revision_publish(db_i *, const db_receipt *, b_off_t *);

#endif
