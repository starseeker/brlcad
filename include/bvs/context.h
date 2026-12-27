/*                    B V S / C O N T E X T . H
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
/** @file bvs/context.h
 *
 * View ownership, application callbacks and groups of contexts.
 */

#ifndef BVS_CONTEXT_H
#define BVS_CONTEXT_H

#include "bvs/view.h"

__BEGIN_DECLS

#define BVS_CONTEXT_MAGIC 0x42565643u
#define BVS_CONTEXT_SET_MAGIC 0x42565654u

#define BVS_CONTEXT_CHANGED_VIEW    0x00000001ULL
#define BVS_CONTEXT_CHANGED_REFRESH 0x00000002ULL
#define BVS_CONTEXT_CHANGED_ALL     0xffffffffffffffffULL

struct bvs_context;
struct bvs_context_set;

typedef void (*bvs_context_callback_t)(struct bvs_context *ctx,
	uint64_t changed_flags,
	void *client_data);

struct bvs_context {
    uint32_t magic;
    struct bvs_view view;
    struct bvs_view *view_ptr;
    int owns_view;
    struct bvs_context_set *view_set;
    struct bu_ptbl callbacks;
    struct bu_ptbl owner_data;
};

struct bvs_context_set {
    uint32_t magic;
    struct bvs_view_set bvset;
    struct bu_ptbl attached; /**< All borrowers, including unlisted contexts. */
    struct bu_ptbl views; /**< Only contexts registered with set_add. */
    struct bu_ptbl recycle_pool;
};

BVS_EXPORT extern struct bvs_context *bvs_context_create(void);
BVS_EXPORT extern void bvs_context_destroy(struct bvs_context *ctx);

/** Borrow view for the lifetime of ctx, or pass NULL for an embedded view. */

BVS_EXPORT extern void bvs_context_init(struct bvs_context *ctx, struct bvs_view *view);
BVS_EXPORT extern void bvs_context_clear(struct bvs_context *ctx);
BVS_EXPORT extern int bvs_context_is_valid(const struct bvs_context *ctx);
BVS_EXPORT extern struct bvs_view *bvs_context_view(struct bvs_context *ctx);
BVS_EXPORT extern const struct bvs_view *bvs_context_view_const(const struct bvs_context *ctx);
BVS_EXPORT extern int bvs_context_name_set(struct bvs_context *ctx, const char *name);
BVS_EXPORT extern const char *bvs_context_name_get(const struct bvs_context *ctx);
BVS_EXPORT extern int bvs_context_user_data_set(struct bvs_context *ctx, void *user_data);
BVS_EXPORT extern void *bvs_context_user_data_get(const struct bvs_context *ctx);
/**
 * Bind private state owned by a higher-level context implementation.
 *
 * Owner data is separate from application user data.  Each identity key has
 * one borrowed value, allowing independent higher-level libraries to attach
 * state without a global reverse registry.  Passing NULL removes that key's
 * value.  Keys are compared by identity and are never dereferenced.
 */
BVS_EXPORT extern int bvs_context_owner_data_set(struct bvs_context *ctx, const void *owner_key, void *data);
/** Return the borrowed value for @p owner_key, or NULL when it is unbound. */
BVS_EXPORT extern void *bvs_context_owner_data_get(const struct bvs_context *ctx, const void *owner_key);
BVS_EXPORT extern int bvs_context_dimensions_set(struct bvs_context *ctx, int width, int height);
BVS_EXPORT extern int bvs_context_width_get(const struct bvs_context *ctx);
BVS_EXPORT extern int bvs_context_height_get(const struct bvs_context *ctx);
BVS_EXPORT extern int bvs_context_refresh_request(struct bvs_context *ctx, uint32_t flags);
BVS_EXPORT extern int bvs_context_refresh_complete(struct bvs_context *ctx);
BVS_EXPORT extern int bvs_context_callback_add(struct bvs_context *ctx, bvs_context_callback_t callback, void *client_data);
BVS_EXPORT extern int bvs_context_callback_remove(struct bvs_context *ctx, bvs_context_callback_t callback, void *client_data);
BVS_EXPORT extern void bvs_context_callbacks_clear(struct bvs_context *ctx);
BVS_EXPORT extern int bvs_context_notify(struct bvs_context *ctx, uint64_t changed_flags);
BVS_EXPORT extern int bvs_context_update(struct bvs_context *ctx, uint64_t changed_flags);
BVS_EXPORT extern int bvs_context_settings_shared(const struct bvs_context *a, const struct bvs_context *b);

BVS_EXPORT extern struct bvs_context_set *bvs_context_set_create(void);
BVS_EXPORT extern void bvs_context_set_destroy(struct bvs_context_set *s);
BVS_EXPORT extern void bvs_context_set_init(struct bvs_context_set *s);
BVS_EXPORT extern void bvs_context_set_clear(struct bvs_context_set *s);
BVS_EXPORT extern struct bu_ptbl *bvs_context_set_views(struct bvs_context_set *s);
BVS_EXPORT extern void *bvs_context_set_recycle_pool(struct bvs_context_set *s);
BVS_EXPORT extern struct bvs_context *bvs_context_set_find(struct bvs_context_set *s, const char *name);
/** Share settings without adding ctx to the public list. NULL detaches. */
BVS_EXPORT extern int bvs_context_set_attach(struct bvs_context_set *s, struct bvs_context *ctx);
BVS_EXPORT extern int bvs_context_set_add(struct bvs_context_set *s, struct bvs_context *ctx);
/** Detach ctx, or pass NULL to detach all contexts. */
BVS_EXPORT extern int bvs_context_set_remove(struct bvs_context_set *s, struct bvs_context *ctx);

__END_DECLS

#endif /* BVS_CONTEXT_H */

/*
 * Local Variables:
 * mode: C
 * tab-width: 8
 * indent-tabs-mode: t
 * c-file-style: "stroustrup"
 * End:
 * ex: shiftwidth=4 tabstop=8
 */
