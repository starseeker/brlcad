/*                G E D _ D R A W _ S O U R C E . C P P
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
/** @file ged_draw_source.cpp
 *
 * GED draw-source metadata helpers backed by semantic draw records and Obol
 * scene-controller state, with legacy backend adapters confined to local
 * implementation details.
 */

#include "common.h"

#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <string.h>

#include <memory>
#include <string>

#include <Inventor/tools/SbModernUtils.h>

#include "BObol/BDatabaseSource.h"
#include "BObol/BSceneController.h"
#include "bg/plane.h"
#include "bg/sat.h"
#include "bn/mat.h"
#include "bu/hash.h"
#include "bu/log.h"
#include "bu/malloc.h"
#include "bu/parallel.h"
#include "bu/path.h"
#include "bu/str.h"
#include "bv.h"
#include "ged/draw.h"
#include "./ged_scene_record_api_private.h"
#include "ged/db_index.h"
#include "ged/view.h"
#include "nmg.h"
#include "rt/db_instance.h"
#include "rt/db_io.h"
#include "rt/calc.h"
#include "rt/func.h"
#include "rt/functab.h"
#include "rt/global.h"
#include "rt/geom.h"
#include "rt/vlist.h"
#include "rt/view.h"
#include "rt/primitives/arb8.h"
#include "rt/primitives/datum.h"
#include "rt/primitives/dsp.h"
#include "rt/primitives/ebm.h"
#include "rt/primitives/ell.h"
#include "rt/primitives/ehy.h"
#include "rt/primitives/epa.h"
#include "rt/primitives/eto.h"
#include "rt/primitives/extrude.h"
#include "rt/primitives/hf.h"
#include "rt/primitives/hrt.h"
#include "rt/primitives/pipe.h"
#include "rt/primitives/rhc.h"
#include "rt/primitives/rpc.h"
#include "rt/primitives/revolve.h"
#include "rt/primitives/sketch.h"
#include "rt/primitives/superell.h"
#include "rt/primitives/tgc.h"
#include "rt/primitives/tor.h"
#include "rt/primitives/vol.h"
#include "rt/tree.h"
#include "./ged_bobol_private.hpp"
#include "./ged_private.h"
#include "./ged_draw_private.h"
#include "./ged_draw_shape_state_private.h"
#include "./ged_draw_view_private.h"


struct ged_draw_database_source_record;
struct ged_draw_scene_draw_state_summary;

typedef int (*ged_draw_shape_ref_obol_path_cb)(struct ged *gedp,
					       const char *path,
					       void *userdata);
typedef int (*ged_draw_group_ref_obol_path_cb)(struct ged *gedp,
					       const char *path,
					       void *userdata);
typedef int (*ged_draw_scene_ref_obol_source_path_cb)(struct ged *gedp,
						      const char *path,
						      void *data);
static int ged_draw_obol_database_source_needs_primary_shape_proxy(
	struct ged *gedp,
	const char *path);
static int ged_draw_obol_database_source_primary_shape_info(
	struct ged *gedp,
	const char *path,
	int draw_tree_depth,
	struct ged_draw_obol_scene_context_info *out);
static int ged_draw_obol_database_source_container_info(
	struct ged *gedp,
	const char *path,
	int draw_tree_depth,
	struct ged_draw_obol_scene_context_info *out);
static void ged_draw_obol_owner_structural_revision_bump(struct ged *gedp);

struct _ged_draw_obol_update_display_ctx {
    int visible_valid;
    int visible;
    int selected_valid;
    int selected;
    int highlighted_valid;
    int highlighted;
    int draw_mode_valid;
    int draw_mode;
    int line_style_valid;
    int line_style;
    int line_width_valid;
    int line_width;
    int transparency_valid;
    fastf_t transparency;
    int color_valid;
    const unsigned char *color;
    int material_color_valid;
    const unsigned char *material_color;
    int material_revision_valid;
    uint64_t material_revision;
};
static int _ged_draw_obol_update_display_cb(struct ged *gedp,
					    const char *path,
					    void *userdata);
typedef int (*ged_draw_scene_handle_child_cb)(ged_draw_scene_handle child_ref,
					      void *userdata);
static int ged_draw_scene_handle_foreach_child(
	ged_draw_scene_handle scene_ref,
	ged_draw_scene_handle_child_cb cb,
	void *userdata);
static void *ged_draw_obol_scene_context_child_at(
	ged_draw_scene_handle scene_ref,
	void *parent_ctx,
	size_t index);
static int ged_draw_source_scene_handle_foreach_shape(
	ged_draw_scene_handle scene_ref,
	ged_draw_scene_handle_child_cb cb,
	void *userdata);
static int ged_draw_scene_handle_tree_summary(
	ged_draw_scene_handle scene_ref,
	struct ged_draw_scene_tree_summary *out);
static struct ged *ged_draw_scene_handle_owner_gedp(
	ged_draw_scene_handle scene_ref);
static const char *ged_draw_scene_handle_semantic_path(
	ged_draw_scene_handle scene_ref);
static const struct db_full_path *ged_draw_scene_handle_fullpath(
	ged_draw_scene_handle scene_ref);
static int ged_draw_scene_handle_subtree_bounds(
	ged_draw_scene_handle scene_ref,
	vect_t *min,
	vect_t *max,
	int include_overlays);
static ged_draw_scene_handle _ged_draw_source_root_scene_handle(struct ged *gedp);
static int ged_draw_rt_internal_payload_valid(const struct rt_db_internal *ip);
enum {
    GED_DRAW_NMG_CNURB_INTERIOR_SAMPLES = 10,
    GED_DRAW_NMG_CNURB_SAMPLE_POINTS = GED_DRAW_NMG_CNURB_INTERIOR_SAMPLES + 2,
    GED_DRAW_NMG_SNURB_INTERIOR_SAMPLES = 10
};


typedef enum {
    GED_DRAW_DATABASE_SOURCE_MATERIAL_INHERIT = 0,
    GED_DRAW_DATABASE_SOURCE_MATERIAL_DATABASE = 1
} ged_draw_database_source_material_policy;


typedef enum {
    GED_DRAW_DATABASE_SOURCE_REALIZATION_STALE = 0,
    GED_DRAW_DATABASE_SOURCE_REALIZATION_CURRENT = 1
} ged_draw_database_source_realization_status;


typedef enum {
    GED_DRAW_DATABASE_SOURCE_REALIZATION_ROLE_NONE = 0,
    GED_DRAW_DATABASE_SOURCE_REALIZATION_ROLE_CSG = 1,
    GED_DRAW_DATABASE_SOURCE_REALIZATION_ROLE_MESH = 2
} ged_draw_database_source_realization_role;


struct ged_draw_database_source_record {
    const char *database_path;
    int draw_mode;
    ged_draw_database_source_material_policy material_policy;
    uint64_t source_revision;
    uint64_t inputs_revision;
    uint64_t realized_source_revision;
    uint64_t realized_inputs_revision;
    ged_draw_stale_reason stale_reason;
    uint64_t realization_identity;
    ged_draw_database_source_realization_status realization_status;
    int realization_role_flags;
    int realization_view_dependent;
    int realization_csg_lod_enabled;
    int realization_mesh_lod_enabled;
    fastf_t realization_view_scale;
    fastf_t realization_lod_scale;
    uint64_t realization_bot_threshold;
    fastf_t realization_curve_scale;
    fastf_t realization_point_scale;
};


struct ged_draw_scene_draw_state_summary {
    const char *name;
    int draw_mode;
    int line_style;
    int pipeline_candidate;
    int draw_mat_valid;
    mat_t draw_mat;
    int bounds_valid;
    point_t bounds_min;
    point_t bounds_max;
    struct ged_view_context *view_ctx;
};


#define GED_DRAW_OBOL_CONTEXT_TOKEN_MAGIC 0x47444f626f6c4354ULL

struct ged_draw_obol_context_token {
    uint64_t magic;
    uint64_t token;
    uint64_t generation;
    struct ged *gedp;
    char *path;
    char *instance_key;
    char *name;
    void *parent_ctx;
    int node_kind;
    int is_group;
    int is_shape;
    int is_database_source;
    int has_parent;
    int draw_tree_depth;
    size_t child_count;
    int draw_mode_valid;
    int draw_mode;
    struct db_full_path fullpath;
    int fullpath_valid;
    struct bn_tol obol_snapshot_tol;
    struct bg_tess_tol obol_snapshot_ttol;
};


static struct ged_draw_obol_context_token *
ged_draw_obol_context_from_scene_ctx(void *scene_ctx)
{
    struct ged_draw_obol_context_token *token =
	(struct ged_draw_obol_context_token *)scene_ctx;
    if (!token || token->magic != GED_DRAW_OBOL_CONTEXT_TOKEN_MAGIC)
	return NULL;
    return token;
}


static struct ged_draw_obol_context_token *
ged_draw_obol_context_from_scene_handle(ged_draw_scene_handle scene_ref)
{
    if (ged_draw_scene_handle_backend(scene_ref) != GED_DRAW_SCENE_BACKEND_OBOL)
	return NULL;
    return ged_draw_obol_context_from_scene_ctx(
	    ged_draw_scene_handle_context(scene_ref));
}


static ged_draw_group_ref ged_draw_obol_group_ref_for_path(struct ged *gedp,
							   const char *path);


static ged_draw_group_ref
ged_draw_obol_context_group_ref(struct ged *gedp,
				struct ged_draw_obol_context_token *token)
{
    if (!gedp || !token || !token->is_group || token->is_database_source)
	return GED_DRAW_GROUP_REF_NULL;

    ged_draw_scene_handle group_scene_ref =
	ged_draw_scene_handle_make((void *)token, GED_DRAW_SCENE_BACKEND_OBOL);
    ged_draw_group_ref ref =
	ged_draw_registry_group_ref_from_source_ref(gedp, group_scene_ref);
    ref.scene_revision = 0;
    if (!ged_draw_group_ref_is_null(ref) && token->fullpath_valid)
	(void)ged_draw_registry_group_ref_set_indexed_fullpath(gedp, ref,
		&token->fullpath);
    return ref;
}


static ged_draw_group_ref
ged_draw_obol_top_group_ref_for_path(struct ged *gedp, const char *path)
{
    if (!gedp || !path || !path[0])
	return GED_DRAW_GROUP_REF_NULL;

    const char *start = ged_draw_dbpath_skip_lead_slash(path);
    if (!start || !start[0])
	return GED_DRAW_GROUP_REF_NULL;

    const char *slash = strchr(start, '/');
    if (!slash)
	return ged_draw_obol_group_ref_for_path(gedp, start);

    struct bu_vls top = BU_VLS_INIT_ZERO;
    bu_vls_strncpy(&top, start, (size_t)(slash - start));
    ged_draw_group_ref ref = ged_draw_obol_group_ref_for_path(gedp,
	    bu_vls_cstr(&top));
    bu_vls_free(&top);
    return ref;
}


static ged_draw_group_ref
ged_draw_obol_top_group_ref_for_fullpath(struct ged *gedp,
					 const struct db_full_path *fullpath)
{
    if (!gedp || !fullpath || fullpath->fp_len <= 0 ||
	    !fullpath->fp_names[0] || !fullpath->fp_names[0]->d_namep)
	return GED_DRAW_GROUP_REF_NULL;
    return ged_draw_obol_group_ref_for_path(gedp,
	    fullpath->fp_names[0]->d_namep);
}


static ged_draw_group_ref
ged_draw_obol_shape_owner_group_ref(struct ged *gedp,
				    struct ged_draw_obol_context_token *token)
{
    if (!gedp || !token)
	return GED_DRAW_GROUP_REF_NULL;

    struct ged_draw_obol_context_token *top_group = NULL;
    for (struct ged_draw_obol_context_token *ancestor =
	    ged_draw_obol_context_from_scene_ctx(token->parent_ctx);
	    ancestor;
	    ancestor = ged_draw_obol_context_from_scene_ctx(
		    ancestor->parent_ctx)) {
	if (ancestor->is_database_source && ancestor->path) {
	    ged_draw_group_ref ref = ancestor->fullpath_valid ?
		ged_draw_obol_top_group_ref_for_fullpath(gedp,
			&ancestor->fullpath) :
		ged_draw_obol_top_group_ref_for_path(gedp, ancestor->path);
	    if (!ged_draw_group_ref_is_null(ref))
		return ref;
	}
	if (ancestor->is_group && !ancestor->is_database_source &&
		ancestor->path && !BU_STR_EQUAL(ancestor->path, "/"))
	    top_group = ancestor;
    }

    return ged_draw_obol_context_group_ref(gedp, top_group);
}


static void
ged_draw_obol_context_token_free(struct ged_draw_obol_context_token *token)
{
    if (!token)
	return;
    token->magic = 0;
    if (token->path)
	bu_free(token->path, "GED Obol context token path");
    if (token->instance_key)
	bu_free(token->instance_key, "GED Obol context token instance key");
    if (token->name)
	bu_free(token->name, "GED Obol context token name");
    if (token->fullpath_valid)
	db_free_full_path(&token->fullpath);
    BU_PUT(token, struct ged_draw_obol_context_token);
}


static char *
ged_draw_obol_db_path_without_instance_suffixes(const char *path)
{
    if (!path)
	return NULL;

    char *lookup_path = (char *)bu_malloc(strlen(path) + 1,
	    "GED Obol DB lookup path");
    char *out = lookup_path;
    for (const char *cp = path; *cp; cp++) {
	if (*cp == '@' && cp[1] >= '0' && cp[1] <= '9') {
	    while (cp[1] && cp[1] != '/')
		cp++;
	    continue;
	}
	*out++ = *cp;
    }
    *out = '\0';
    return lookup_path;
}


static int
ged_draw_obol_context_db_path_components_exist(
	struct db_i *dbip,
	const char *path)
{
    if (!dbip || !path || !path[0])
	return 0;

    const char *cp = path;
    while (*cp == '/')
	cp++;

    int found_component = 0;
    while (*cp) {
	while (*cp == '/')
	    cp++;
	if (!*cp)
	    break;

	const char *slash = strchr(cp, '/');
	size_t len = slash ? (size_t)(slash - cp) : strlen(cp);
	if (len == 0) {
	    cp = slash ? slash + 1 : cp + len;
	    continue;
	}

	char *component = (char *)bu_malloc(len + 1,
		"GED Obol context DB path component");
	memcpy(component, cp, len);
	component[len] = '\0';
	struct directory *dp = db_lookup(dbip, component, LOOKUP_QUIET);
	bu_free(component, "GED Obol context DB path component");
	if (dp == RT_DIR_NULL)
	    return 0;
	found_component = 1;

	if (!slash)
	    break;
	cp = slash + 1;
    }

    return found_component;
}


void
ged_draw_obol_context_tokens_free(struct ged *gedp)
{
    if (!gedp || !gedp->i || !gedp->i->ged_gdp ||
	    !gedp->i->ged_gdp->gd_obol_context_tokens_init)
	return;

    struct ged_drawable *gdp = gedp->i->ged_gdp;
    for (size_t i = 0; i < BU_PTBL_LEN(&gdp->gd_obol_context_tokens); i++) {
	struct ged_draw_obol_context_token *token =
	    (struct ged_draw_obol_context_token *)BU_PTBL_GET(
		    &gdp->gd_obol_context_tokens, i);
	ged_draw_obol_context_token_free(token);
    }
    bu_ptbl_free(&gdp->gd_obol_context_tokens);
    gdp->gd_obol_context_tokens_init = 0;
    gdp->gd_obol_next_context_token = 1;
}


static void
ged_draw_obol_context_token_fullpath_init(
	struct ged_draw_obol_context_token *token)
{
    if (!token)
	return;
    db_full_path_init(&token->fullpath);
    token->fullpath_valid = 0;
    if (!token->gedp || !token->gedp->dbip || !token->path ||
	    !token->path[0] || BU_STR_EQUAL(token->path, "/"))
	return;
    char *db_lookup_path =
	ged_draw_obol_db_path_without_instance_suffixes(token->path);
    if (!db_lookup_path || !db_lookup_path[0]) {
	if (db_lookup_path)
	    bu_free(db_lookup_path, "GED Obol DB lookup path");
	return;
    }
    if (!ged_draw_obol_context_db_path_components_exist(
	    token->gedp->dbip, db_lookup_path)) {
	bu_free(db_lookup_path, "GED Obol DB lookup path");
	return;
    }

    if (db_string_to_path(&token->fullpath, token->gedp->dbip,
	    db_lookup_path) == 0)
	token->fullpath_valid = 1;
    else {
	db_free_full_path(&token->fullpath);
	db_full_path_init(&token->fullpath);
    }
    bu_free(db_lookup_path, "GED Obol DB lookup path");
}


static void *
ged_draw_obol_context_token_create(
	struct ged *gedp,
	const struct ged_draw_obol_scene_context_info *info,
	void *parent_ctx)
{
    if (!gedp || !gedp->i || !gedp->i->ged_gdp || !info || !info->path)
	return NULL;

    struct ged_drawable *gdp = gedp->i->ged_gdp;
    if (!gdp->gd_obol_context_tokens_init) {
	BU_PTBL_INIT(&gdp->gd_obol_context_tokens);
	gdp->gd_obol_context_tokens_init = 1;
	gdp->gd_obol_next_context_token = 1;
    }

    struct ged_draw_obol_context_token *token;
    BU_GET(token, struct ged_draw_obol_context_token);
    memset(token, 0, sizeof(*token));
    token->magic = GED_DRAW_OBOL_CONTEXT_TOKEN_MAGIC;
    token->token = gdp->gd_obol_next_context_token++;
    token->generation = 1;
    token->gedp = gedp;
    token->path = bu_strdup(info->path);
    token->instance_key = info->instance_key ?
			  bu_strdup(info->instance_key) : NULL;
    token->name = bu_strdup(info->name ? info->name : info->path);
    token->parent_ctx = parent_ctx;
    token->node_kind = info->node_kind;
    token->is_group = info->is_group;
    token->is_shape = info->is_shape;
    token->is_database_source = info->is_database_source;
    token->has_parent = info->has_parent;
    token->draw_tree_depth = info->draw_tree_depth;
    token->child_count = info->child_count;
    token->draw_mode_valid = info->draw_mode_valid;
    token->draw_mode = info->draw_mode;
    BN_TOL_INIT_SET_TOL(&token->obol_snapshot_tol);
    BG_TESS_TOL_INIT_SET_TOL(&token->obol_snapshot_ttol);
    ged_draw_obol_context_token_fullpath_init(token);
    bu_ptbl_ins(&gdp->gd_obol_context_tokens, (long *)token);
    return (void *)token;
}


static int
ged_draw_obol_context_token_key_equal(const char *a, const char *b)
{
    if ((!a || !a[0]) && (!b || !b[0]))
	return 1;
    if (!a || !b)
	return 0;
    return BU_STR_EQUAL(a, b);
}


static void *
ged_draw_obol_context_token_find(
	struct ged *gedp,
	const struct ged_draw_obol_scene_context_info *info,
	void *parent_ctx)
{
    if (!gedp || !gedp->i || !gedp->i->ged_gdp || !info || !info->path ||
	    !gedp->i->ged_gdp->gd_obol_context_tokens_init)
	return NULL;

    struct ged_drawable *gdp = gedp->i->ged_gdp;
    for (size_t i = 0; i < BU_PTBL_LEN(&gdp->gd_obol_context_tokens); i++) {
	struct ged_draw_obol_context_token *token =
	    (struct ged_draw_obol_context_token *)BU_PTBL_GET(
		    &gdp->gd_obol_context_tokens, i);
	if (!token || token->magic != GED_DRAW_OBOL_CONTEXT_TOKEN_MAGIC ||
		!token->path || !BU_STR_EQUAL(token->path, info->path) ||
		!ged_draw_obol_context_token_key_equal(token->instance_key,
		    info->instance_key) ||
		token->node_kind != info->node_kind ||
		token->is_group != info->is_group ||
		token->is_shape != info->is_shape ||
		token->is_database_source != info->is_database_source ||
		token->draw_mode_valid != info->draw_mode_valid ||
		(token->draw_mode_valid &&
		 token->draw_mode != info->draw_mode))
	    continue;

	if (parent_ctx && !token->parent_ctx)
	    token->parent_ctx = parent_ctx;
	token->has_parent = info->has_parent;
	token->draw_tree_depth = info->draw_tree_depth;
	token->child_count = info->child_count;
	token->draw_mode_valid = info->draw_mode_valid;
	token->draw_mode = info->draw_mode;
	if (!token->fullpath_valid)
	    ged_draw_obol_context_token_fullpath_init(token);
	return (void *)token;
    }

    return NULL;
}


static void *
ged_draw_obol_context_token_for_path_mode_instance(
	struct ged *gedp,
	const char *path,
	void *parent_ctx,
	int draw_mode_valid,
	int draw_mode,
	const char *instance_key)
{
    if (!gedp || !path || !path[0])
	return NULL;

    struct ged_draw_obol_scene_context_info info;
    memset(&info, 0, sizeof(info));
    if (!ged_draw_obol_scene_context_info_for_path(gedp, path, &info))
	return NULL;
    info.draw_mode_valid = draw_mode_valid ? 1 : 0;
    info.draw_mode = draw_mode;
    if (instance_key && instance_key[0] &&
	    (!info.instance_key || !BU_STR_EQUAL(info.instance_key, instance_key))) {
	/* A path lookup may already have supplied a different occurrence. */
	if (info.instance_key)
	    bu_free(info.instance_key, "scene context instance key");
	info.instance_key = bu_strdup(instance_key);
    }

    void *ctx = ged_draw_obol_context_token_find(gedp, &info, parent_ctx);
    if (!ctx)
	ctx = ged_draw_obol_context_token_create(gedp, &info, parent_ctx);
    ged_draw_obol_scene_context_info_free(&info);
    return ctx;
}


static void *
ged_draw_obol_context_token_for_path_mode(
	struct ged *gedp,
	const char *path,
	void *parent_ctx,
	int draw_mode_valid,
	int draw_mode)
{
    return ged_draw_obol_context_token_for_path_mode_instance(gedp, path,
	    parent_ctx, draw_mode_valid, draw_mode, NULL);
}


static void *
ged_draw_obol_context_token_for_path(
	struct ged *gedp,
	const char *path,
	void *parent_ctx)
{
    return ged_draw_obol_context_token_for_path_mode(gedp, path, parent_ctx,
	    0, GED_DRAW_MODE_WIRE);
}


static char *
ged_draw_obol_context_parent_path(const char *path)
{
    if (!path || !path[0] || BU_STR_EQUAL(path, "/"))
	return NULL;

    const char *start = path;
    while (*start == '/')
	start++;
    if (!start[0])
	return NULL;

    size_t len = strlen(start);
    while (len > 0 && start[len - 1] == '/')
	len--;
    if (len == 0)
	return NULL;

    const char *slash = NULL;
    for (size_t i = 0; i < len; i++) {
	if (start[i] == '/')
	    slash = &start[i];
    }

    if (!slash)
	return bu_strdup("/");

    size_t parent_len = (size_t)(slash - start);
    if (parent_len == 0)
	return bu_strdup("/");

    char *parent = (char *)bu_malloc(parent_len + 1,
	    "GED Obol context parent path");
    memcpy(parent, start, parent_len);
    parent[parent_len] = '\0';
    return parent;
}


static void *
ged_draw_obol_context_parent_token_for_path(
	struct ged *gedp,
	const char *path)
{
    char *parent_path = ged_draw_obol_context_parent_path(path);
    if (!parent_path)
	return NULL;

    void *grandparent_ctx =
	ged_draw_obol_context_parent_token_for_path(gedp, parent_path);
    void *parent_ctx = ged_draw_obol_context_token_for_path(gedp,
	    parent_path, grandparent_ctx);
    bu_free(parent_path, "GED Obol context parent path");
    return parent_ctx;
}


static void *ged_draw_obol_group_context_parent_token_for_path(
	struct ged *gedp,
	const char *path);
static void *ged_draw_obol_group_context_token_for_path(
	struct ged *gedp,
	const char *path,
	void *parent_ctx);


static int
ged_draw_obol_path_equal_normalized(const char *a, const char *b)
{
    if (!a || !b)
	return 0;

    a = ged_draw_dbpath_skip_lead_slash(a);
    b = ged_draw_dbpath_skip_lead_slash(b);

    size_t alen = strlen(a);
    size_t blen = strlen(b);
    while (alen > 0 && a[alen - 1] == '/')
	alen--;
    while (blen > 0 && b[blen - 1] == '/')
	blen--;

    return alen == blen && bu_strncmp(a, b, alen) == 0;
}


static void *
ged_draw_obol_database_source_parent_token_for_path(
	struct ged *gedp,
	const char *path)
{
    struct bu_vls owner_group_path = BU_VLS_INIT_ZERO;
    if (ged_draw_obol_database_source_owner_group_path_for_path(gedp,
	    path, &owner_group_path) && bu_vls_strlen(&owner_group_path) > 0) {
	const char *owner_path = bu_vls_cstr(&owner_group_path);
	if (BU_STR_EQUAL(owner_path, "/")) {
	    bu_vls_free(&owner_group_path);
	    return ged_draw_obol_context_token_for_path(gedp, "/", NULL);
	}
	if (!ged_draw_obol_path_equal_normalized(owner_path, path)) {
	    void *grandparent_ctx =
		ged_draw_obol_group_context_parent_token_for_path(gedp,
			owner_path);
	    void *parent_ctx = ged_draw_obol_group_context_token_for_path(
		    gedp, owner_path, grandparent_ctx);
	    bu_vls_free(&owner_group_path);
	    return parent_ctx;
	}
    }
    bu_vls_free(&owner_group_path);

    return ged_draw_obol_context_parent_token_for_path(gedp, path);
}


static void *
ged_draw_obol_context_token_with_parent_for_path_mode_instance(
	struct ged *gedp,
	const char *path,
	int draw_mode_valid,
	int draw_mode,
	const char *instance_key)
{
    void *parent_ctx =
	ged_draw_obol_database_source_parent_token_for_path(gedp, path);
    return ged_draw_obol_context_token_for_path_mode_instance(gedp, path,
	    parent_ctx, draw_mode_valid, draw_mode, instance_key);
}


static void *
ged_draw_obol_context_token_with_parent_for_path_mode(
	struct ged *gedp,
	const char *path,
	int draw_mode_valid,
	int draw_mode)
{
    return ged_draw_obol_context_token_with_parent_for_path_mode_instance(
	    gedp, path, draw_mode_valid, draw_mode, NULL);
}


static char *
ged_draw_obol_context_leaf_name_dup(const char *path)
{
    if (!path || !path[0])
	return bu_strdup("");
    if (BU_STR_EQUAL(path, "/"))
	return bu_strdup("/");

    const char *start = path;
    while (*start == '/')
	start++;
    const char *slash = strrchr(start, '/');
    return bu_strdup((slash && slash[1]) ? slash + 1 : start);
}


static int
ged_draw_obol_group_context_depth(const char *path)
{
    if (!path || !path[0] || BU_STR_EQUAL(path, "/"))
	return 0;

    int depth = 0;
    const char *cp = path;
    while (*cp) {
	while (*cp == '/')
	    cp++;
	if (!*cp)
	    break;
	depth++;
	while (*cp && *cp != '/')
	    cp++;
    }
    return depth;
}


static void *ged_draw_obol_group_context_parent_token_for_path(
	struct ged *gedp,
	const char *path);


static void *
ged_draw_obol_group_context_token_for_path(
	struct ged *gedp,
	const char *path,
	void *parent_ctx)
{
    if (!gedp || !path || !path[0])
	return NULL;

    struct ged_draw_group_record_summary group_summary;
    memset(&group_summary, 0, sizeof(group_summary));
    if (!ged_draw_obol_group_record_summary_for_path(gedp, path,
	    &group_summary))
	return NULL;

    struct ged_draw_obol_scene_context_info info;
    memset(&info, 0, sizeof(info));
    info.path = bu_strdup(path);
    info.name = ged_draw_obol_context_leaf_name_dup(path);
    info.node_kind = 1;
    info.is_group = 1;
    info.is_shape = 0;
    info.is_database_source = 0;
    info.has_parent = BU_STR_EQUAL(path, "/") ? 0 : 1;
    info.draw_tree_depth = ged_draw_obol_group_context_depth(path);

    size_t child_count = 0;
    if (ged_draw_obol_group_child_count_for_path(gedp, path, &child_count))
	info.child_count = child_count;

    void *ctx = ged_draw_obol_context_token_find(gedp, &info, parent_ctx);
    if (!ctx)
	ctx = ged_draw_obol_context_token_create(gedp, &info, parent_ctx);
    ged_draw_obol_scene_context_info_free(&info);
    return ctx;
}


static void *
ged_draw_obol_group_context_parent_token_for_path(
	struct ged *gedp,
	const char *path)
{
    char *parent_path = ged_draw_obol_context_parent_path(path);
    if (!parent_path)
	return NULL;

    void *parent_ctx = NULL;
    if (BU_STR_EQUAL(parent_path, "/")) {
	parent_ctx = ged_draw_obol_context_token_for_path(gedp, parent_path,
		NULL);
    } else {
	void *grandparent_ctx =
	    ged_draw_obol_group_context_parent_token_for_path(gedp,
		    parent_path);
	parent_ctx = ged_draw_obol_group_context_token_for_path(gedp,
		parent_path, grandparent_ctx);
    }

    bu_free(parent_path, "GED Obol group context parent path");
    return parent_ctx;
}


static void *
ged_draw_obol_group_context_token_with_parent_for_path(
	struct ged *gedp,
	const char *path)
{
    void *parent_ctx =
	ged_draw_obol_group_context_parent_token_for_path(gedp, path);
    return ged_draw_obol_group_context_token_for_path(gedp, path,
	    parent_ctx);
}


static ged_draw_group_ref
ged_draw_obol_group_ref_for_path(struct ged *gedp, const char *path)
{
    void *scene_ctx = ged_draw_obol_group_context_token_with_parent_for_path(
	    gedp, path);
    struct ged_draw_obol_context_token *token =
	ged_draw_obol_context_from_scene_ctx(scene_ctx);
    if (!token || !token->is_group || token->is_database_source)
	return GED_DRAW_GROUP_REF_NULL;

    ged_draw_scene_handle scene_ref = ged_draw_scene_handle_make(scene_ctx,
	    GED_DRAW_SCENE_BACKEND_OBOL);
    ged_draw_group_ref ref =
	ged_draw_registry_group_ref_from_source_ref(gedp, scene_ref);
    if (!ged_draw_group_ref_is_null(ref) && token->fullpath_valid)
	(void)ged_draw_registry_group_ref_set_indexed_fullpath(gedp, ref,
		&token->fullpath);
    return ref;
}


static int
ged_draw_obol_context_token_tree_summary(
	struct ged_draw_obol_context_token *token,
	const struct db_full_path *fallback_fullpath,
	struct ged_draw_scene_tree_summary *out)
{
    if (!token || !out)
	return 0;

    memset(out, 0, sizeof(*out));
    out->valid = 1;
    out->is_group = token->is_group;
    out->is_shape = token->is_shape;
    out->has_parent = token->has_parent;
    out->name = token->name;
    out->fullpath = token->fullpath_valid ? &token->fullpath :
	fallback_fullpath;
    out->draw_tree_depth = token->draw_tree_depth;
    out->child_count = token->child_count;

    size_t obol_child_count = 0;
    if (ged_draw_obol_group_child_count_for_path(token->gedp,
	    token->path, &obol_child_count))
	out->child_count = obol_child_count;
    if (token->is_database_source &&
	    ged_draw_obol_database_source_needs_primary_shape_proxy(
		token->gedp, token->path))
	out->child_count++;
    return 1;
}


static int
ged_draw_obol_group_tree_summary_for_path(
	struct ged *gedp,
	const char *path,
	const struct db_full_path *fallback_fullpath,
	struct ged_draw_scene_tree_summary *out)
{
    void *scene_ctx = ged_draw_obol_group_context_token_with_parent_for_path(
	    gedp, path);
    struct ged_draw_obol_context_token *token =
	ged_draw_obol_context_from_scene_ctx(scene_ctx);
    if (!token || !token->is_group || token->is_database_source)
	return 0;

    return ged_draw_obol_context_token_tree_summary(token,
	    fallback_fullpath, out);
}


static int
ged_draw_obol_path_equal(const char *a, const char *b)
{
    if (!a || !b)
	return 0;
    if (BU_STR_EQUAL(a, b))
	return 1;
    return BU_STR_EQUAL(ged_draw_dbpath_skip_lead_slash(a),
	    ged_draw_dbpath_skip_lead_slash(b));
}


static int
ged_draw_obol_database_source_has_primary_shape_child(
	struct ged *gedp,
	const char *path)
{
    struct ged_draw_obol_scene_context_info info;
    memset(&info, 0, sizeof(info));
    int has_primary = 0;

    if (!gedp || !path || !path[0] ||
	    !ged_draw_obol_scene_child_context_info_for_path(gedp, path, 0,
		&info))
	return 0;

    has_primary = info.is_shape && info.is_database_source &&
	ged_draw_obol_path_equal(info.path, path);
    ged_draw_obol_scene_context_info_free(&info);
    return has_primary;
}


static int
ged_draw_obol_database_source_needs_primary_shape_proxy(
	struct ged *gedp,
	const char *path)
{
    struct ged_draw_database_source_summary source_summary;
    if (!gedp || !path || !path[0])
	return 0;

    memset(&source_summary, 0, sizeof(source_summary));
    if (!ged_draw_obol_database_source_summary_for_path(gedp, path,
	    &source_summary) || !source_summary.valid)
	return 0;

    return ged_draw_obol_database_source_has_primary_shape_child(gedp, path) ?
	0 : 1;
}


static int
ged_draw_obol_database_source_primary_shape_info(
	struct ged *gedp,
	const char *path,
	int draw_tree_depth,
	struct ged_draw_obol_scene_context_info *out)
{
    if (!out)
	return 0;
    memset(out, 0, sizeof(*out));
    if (!gedp || !path || !path[0] ||
	    !ged_draw_obol_database_source_needs_primary_shape_proxy(gedp,
		path))
	return 0;

    const char *leaf = strrchr(path, '/');
    leaf = (leaf && leaf[1]) ? leaf + 1 : ged_draw_dbpath_skip_lead_slash(path);
    out->path = bu_strdup(path);
    out->name = bu_strdup((leaf && leaf[0]) ? leaf : path);
    out->node_kind = 0;
    out->is_group = 0;
    out->is_shape = 1;
    out->is_database_source = 1;
    out->has_parent = 1;
    out->draw_tree_depth = draw_tree_depth;
    out->child_count = 0;
    return 1;
}


static int
ged_draw_obol_database_source_container_info(
	struct ged *gedp,
	const char *path,
	int draw_tree_depth,
	struct ged_draw_obol_scene_context_info *out)
{
    struct ged_draw_database_source_summary source_summary;
    if (!out)
	return 0;
    memset(out, 0, sizeof(*out));
    if (!gedp || !path || !path[0])
	return 0;

    memset(&source_summary, 0, sizeof(source_summary));
    if (!ged_draw_obol_database_source_summary_for_path(gedp, path,
	    &source_summary) || !source_summary.valid)
	return 0;

    const char *leaf = strrchr(path, '/');
    leaf = (leaf && leaf[1]) ? leaf + 1 : ged_draw_dbpath_skip_lead_slash(path);
    out->path = bu_strdup(path);
    out->name = bu_strdup((leaf && leaf[0]) ? leaf : path);
    out->node_kind = 0;
    out->is_group = 0;
    out->is_shape = 0;
    out->is_database_source = 1;
    out->has_parent = 1;
    out->draw_tree_depth = draw_tree_depth;

    size_t child_count = 0;
    while (1) {
	struct ged_draw_obol_scene_context_info child_info;
	memset(&child_info, 0, sizeof(child_info));
	if (!ged_draw_obol_scene_child_context_info_for_path(gedp, path,
		child_count, &child_info))
	    break;
	ged_draw_obol_scene_context_info_free(&child_info);
	child_count++;
    }
    out->child_count = child_count;
    return 1;
}


static struct ged_draw_obol_context_token *
ged_draw_shape_ref_obol_token(struct ged *gedp, ged_draw_shape_ref ref)
{
    ged_draw_scene_handle scene_ref = ged_draw_registry_shape_ref_scene_handle(gedp,
	    ref);
    struct ged_draw_obol_context_token *token =
	ged_draw_obol_context_from_scene_handle(scene_ref);
    if (token)
	return token;

    scene_ref = ged_draw_registry_shape_ref_cache_scene_handle(gedp, ref);
    return ged_draw_obol_context_from_scene_handle(scene_ref);
}


static struct ged_draw_obol_context_token *
ged_draw_group_ref_obol_token(struct ged *gedp, ged_draw_group_ref ref)
{
    ged_draw_scene_handle scene_ref = ged_draw_registry_group_ref_scene_handle(gedp,
	    ref);
    return ged_draw_obol_context_from_scene_handle(scene_ref);
}


static int
_ged_draw_shape_ref_try_obol_path(struct ged *gedp,
				  const char *path,
				  ged_draw_shape_ref_obol_path_cb cb,
				  void *userdata)
{
    if (!path || !path[0] || !cb)
	return 0;
    return (*cb)(gedp, path, userdata);
}


static int
_ged_draw_shape_ref_try_obol_paths(struct ged *gedp,
				   ged_draw_shape_ref ref,
				   ged_draw_shape_ref_obol_path_cb cb,
				   void *userdata,
				   const char *free_label)
{
    struct ged_draw_obol_context_token *token =
	ged_draw_shape_ref_obol_token(gedp, ref);
    if (token && token->instance_key && token->instance_key[0] &&
	    _ged_draw_shape_ref_try_obol_path(gedp, token->instance_key, cb,
		userdata))
	return 1;

    const char *semantic_path =
	ged_draw_registry_shape_ref_semantic_path(gedp, ref);
    if (_ged_draw_shape_ref_try_obol_path(gedp, semantic_path, cb,
	    userdata))
	return 1;

    const char *cached_semantic_path =
	ged_draw_registry_shape_ref_cached_semantic_path(gedp, ref);
    if (cached_semantic_path &&
	    (!semantic_path || !BU_STR_EQUAL(cached_semantic_path,
		semantic_path)) &&
	    _ged_draw_shape_ref_try_obol_path(gedp, cached_semantic_path, cb,
		userdata))
	return 1;

    if (token && token->path &&
	    (!semantic_path || !BU_STR_EQUAL(token->path, semantic_path)) &&
	    _ged_draw_shape_ref_try_obol_path(gedp, token->path, cb,
		userdata))
	return 1;

    char *cached_fullpath =
	ged_draw_registry_shape_ref_cached_fullpath_dup(gedp, ref);
    if (cached_fullpath) {
	int matched = ((!semantic_path || !BU_STR_EQUAL(cached_fullpath,
		    semantic_path)) &&
		(!cached_semantic_path || !BU_STR_EQUAL(cached_fullpath,
		    cached_semantic_path)) &&
		(!token || !token->path || !BU_STR_EQUAL(cached_fullpath,
		    token->path)) &&
		_ged_draw_shape_ref_try_obol_path(gedp, cached_fullpath, cb,
		    userdata));
	bu_free(cached_fullpath, free_label ? free_label :
		"GED Obol cached shape path");
	if (matched)
	    return 1;
    }
    (void)free_label;
    return 0;
}


static int
_ged_draw_shape_ref_try_obol_paths_lazy(struct ged *gedp,
					ged_draw_shape_ref ref,
					ged_draw_shape_ref_obol_path_cb cb,
					void *userdata,
					const char *free_label)
{
    return _ged_draw_shape_ref_try_obol_paths(gedp, ref, cb, userdata,
	    free_label);
}


static int
_ged_draw_group_ref_try_obol_path(struct ged *gedp,
				  const char *path,
				  ged_draw_group_ref_obol_path_cb cb,
				  void *userdata)
{
    if (!path || !path[0] || !cb)
	return 0;
    return (*cb)(gedp, path, userdata);
}


static int
_ged_draw_group_ref_try_obol_paths(struct ged *gedp,
				   ged_draw_group_ref ref,
				   ged_draw_group_ref_obol_path_cb cb,
				   void *userdata,
				   const char *free_label)
{
    const char *semantic_path =
	ged_draw_registry_group_ref_semantic_path(gedp, ref);
    if (_ged_draw_group_ref_try_obol_path(gedp, semantic_path, cb,
	    userdata))
	return 1;

    struct ged_draw_obol_context_token *token =
	ged_draw_group_ref_obol_token(gedp, ref);
    if (token && token->path &&
	    (!semantic_path || !BU_STR_EQUAL(token->path, semantic_path)) &&
	    _ged_draw_group_ref_try_obol_path(gedp, token->path, cb,
		userdata))
	return 1;
    (void)free_label;
    return 0;
}


struct _ged_draw_obol_display_summary_ctx {
    struct ged_draw_scene_display_summary *out;
};

static int
_ged_draw_obol_display_summary_cb(struct ged *gedp,
				  const char *path,
				  void *userdata)
{
    struct _ged_draw_obol_display_summary_ctx *ctx =
	(struct _ged_draw_obol_display_summary_ctx *)userdata;
    if (!ctx)
	return 0;
    if (ged_draw_obol_database_source_display_summary_for_path(
	    gedp, path, ctx->out))
	return 1;
    return ged_draw_obol_shape_display_summary_for_path(gedp, path,
	    ctx->out);
}


struct _ged_draw_obol_source_summary_ctx {
    struct ged_draw_database_source_summary *out;
};

static int
_ged_draw_obol_source_summary_cb(struct ged *gedp,
				 const char *path,
				 void *userdata)
{
    struct _ged_draw_obol_source_summary_ctx *ctx =
	(struct _ged_draw_obol_source_summary_ctx *)userdata;
    return ctx ? ged_draw_obol_database_source_summary_for_path(
	    gedp, path, ctx->out) : 0;
}


struct _ged_draw_obol_group_record_ctx {
    struct ged_draw_group_record_summary *out;
};

static int
_ged_draw_obol_group_record_cb(struct ged *gedp,
			       const char *path,
			       void *userdata)
{
    struct _ged_draw_obol_group_record_ctx *ctx =
	(struct _ged_draw_obol_group_record_ctx *)userdata;
    return ctx ? ged_draw_obol_group_record_summary_for_path(gedp, path,
	    ctx->out) : 0;
}


struct _ged_draw_obol_group_shape_count_ctx {
    int *out;
};

static int
_ged_draw_obol_group_shape_count_cb(struct ged *gedp,
				    const char *path,
				    void *userdata)
{
    struct _ged_draw_obol_group_shape_count_ctx *ctx =
	(struct _ged_draw_obol_group_shape_count_ctx *)userdata;
    return ctx ? ged_draw_obol_group_shape_count_for_path(gedp, path,
	    ctx->out) : 0;
}


struct _ged_draw_obol_group_tree_summary_ctx {
    struct ged_draw_scene_tree_summary *out;
    const struct db_full_path *fallback_fullpath;
};

static int
_ged_draw_obol_group_tree_summary_cb(struct ged *gedp,
				     const char *path,
				     void *userdata)
{
    struct _ged_draw_obol_group_tree_summary_ctx *ctx =
	(struct _ged_draw_obol_group_tree_summary_ctx *)userdata;
    return ctx ? ged_draw_obol_group_tree_summary_for_path(gedp, path,
	    ctx->fallback_fullpath, ctx->out) : 0;
}


struct _ged_draw_obol_group_appearance_read_ctx {
    struct ged_draw_appearance_settings *settings;
};

static int
_ged_draw_obol_group_appearance_read_cb(struct ged *gedp,
					const char *path,
					void *userdata)
{
    struct _ged_draw_obol_group_appearance_read_ctx *ctx =
	(struct _ged_draw_obol_group_appearance_read_ctx *)userdata;
    return ctx ? ged_draw_obol_group_appearance_for_path(gedp, path,
	    ctx->settings) : 0;
}


struct _ged_draw_obol_material_summary_ctx {
    struct ged_draw_shape_material_summary *out;
};

static int
_ged_draw_obol_material_summary_cb(struct ged *gedp,
				   const char *path,
				   void *userdata)
{
    struct _ged_draw_obol_material_summary_ctx *ctx =
	(struct _ged_draw_obol_material_summary_ctx *)userdata;
    return ctx ? ged_draw_obol_database_source_material_summary_for_path(
	    gedp, path, ctx->out) : 0;
}


struct _ged_draw_obol_line_point_ctx {
    size_t index;
    fastf_t *out;
};

static int
_ged_draw_obol_last_point_cb(struct ged *gedp,
			     const char *path,
			     void *userdata)
{
    fastf_t *out = (fastf_t *)userdata;
    return out ? ged_draw_obol_database_source_last_point_for_path(
	    gedp, path, out) : 0;
}


struct _ged_draw_obol_line_summary_ctx {
    struct ged_draw_view_line_summary *out;
};

static int
_ged_draw_obol_line_summary_cb(struct ged *gedp,
			       const char *path,
			       void *userdata)
{
    struct _ged_draw_obol_line_summary_ctx *ctx =
	(struct _ged_draw_obol_line_summary_ctx *)userdata;
    if (!ctx)
	return 0;
    if (ged_draw_obol_database_source_line_summary_for_path(gedp, path,
	    ctx->out))
	return 1;
    return ged_draw_obol_shape_line_summary_for_path(gedp, path,
	    ctx->out);
}


static int
_ged_draw_obol_line_point_cb(struct ged *gedp,
			     const char *path,
			     void *userdata)
{
    struct _ged_draw_obol_line_point_ctx *ctx =
	(struct _ged_draw_obol_line_point_ctx *)userdata;
    if (!ctx)
	return 0;
    if (ged_draw_obol_database_source_line_point_at_for_path(gedp, path,
	    ctx->index, ctx->out))
	return 1;
    return ged_draw_obol_shape_line_point_at_for_path(gedp, path,
	    ctx->index, ctx->out);
}


struct _ged_draw_obol_line_command_ctx {
    size_t index;
    int *out;
};

static int
_ged_draw_obol_line_command_cb(struct ged *gedp,
			       const char *path,
			       void *userdata)
{
    struct _ged_draw_obol_line_command_ctx *ctx =
	(struct _ged_draw_obol_line_command_ctx *)userdata;
    if (!ctx)
	return 0;
    if (ged_draw_obol_database_source_line_command_at_for_path(gedp, path,
	    ctx->index, ctx->out))
	return 1;
    return ged_draw_obol_shape_line_command_at_for_path(gedp, path,
	    ctx->index, ctx->out);
}


struct _ged_draw_obol_geometry_summary_ctx {
    struct ged_draw_shape_geometry_summary *out;
    int draw_mode_valid;
    int draw_mode;
};

static int
_ged_draw_obol_geometry_summary_cb(struct ged *gedp,
				   const char *path,
				   void *userdata)
{
    struct _ged_draw_obol_geometry_summary_ctx *ctx =
	(struct _ged_draw_obol_geometry_summary_ctx *)userdata;
    if (!ctx)
	return 0;
    if (ged_draw_obol_database_source_geometry_summary_for_path_mode(gedp,
	    path, ctx->draw_mode_valid, ctx->draw_mode, ctx->out))
	return 1;
    return ged_draw_obol_shape_geometry_summary_for_path(gedp, path,
	    ctx->out);
}


static int
_ged_draw_obol_update_display_cb(struct ged *gedp,
				 const char *path,
				 void *userdata)
{
    struct _ged_draw_obol_update_display_ctx *ctx =
	(struct _ged_draw_obol_update_display_ctx *)userdata;
    if (!ctx)
	return 0;

    std::string source_path(path ? path : "");
    struct ged_draw_obol_database_source_record record;
    memset(&record, 0, sizeof(record));
    if (ged_draw_obol_database_source_record_for_path(gedp, path, &record) &&
	record.database_path && record.database_path[0])
	source_path = record.database_path;

    int updated = ged_draw_obol_database_source_update_display_for_path(
	    gedp, source_path.c_str(),
	    ctx->visible_valid, ctx->visible,
	    ctx->selected_valid, ctx->selected,
	    ctx->highlighted_valid, ctx->highlighted,
	    ctx->draw_mode_valid, ctx->draw_mode,
	    ctx->line_style_valid, ctx->line_style,
	    ctx->line_width_valid, ctx->line_width,
	    ctx->transparency_valid, ctx->transparency,
	    ctx->color_valid, ctx->color,
	    ctx->material_color_valid, ctx->material_color,
	    ctx->material_revision_valid, ctx->material_revision);
    if (updated)
	return 1;
    return ged_draw_obol_shape_update_display_for_path(gedp, path,
	    ctx->visible_valid, ctx->visible,
	    ctx->selected_valid, ctx->selected,
	    ctx->highlighted_valid, ctx->highlighted,
	    ctx->draw_mode_valid, ctx->draw_mode,
	    ctx->line_style_valid, ctx->line_style,
	    ctx->line_width_valid, ctx->line_width,
	    ctx->transparency_valid, ctx->transparency,
	    ctx->color_valid, ctx->color,
	    ctx->material_color_valid, ctx->material_color,
	    ctx->material_revision_valid, ctx->material_revision);
}


struct _ged_draw_obol_stale_ctx {
    ged_draw_stale_reason reason;
};

static int
_ged_draw_obol_mark_stale_cb(struct ged *gedp,
			     const char *path,
			     void *userdata)
{
    struct _ged_draw_obol_stale_ctx *ctx =
	(struct _ged_draw_obol_stale_ctx *)userdata;
    return ctx ? ged_draw_obol_database_source_mark_stale_for_path(gedp,
	    path, ctx->reason) : 0;
}


struct _ged_draw_obol_translate_ctx {
    vect_t xlate;
};

static int
_ged_draw_obol_translate_cb(struct ged *gedp,
			    const char *path,
			    void *userdata)
{
    struct _ged_draw_obol_translate_ctx *ctx =
	(struct _ged_draw_obol_translate_ctx *)userdata;
    return ctx ? ged_draw_obol_database_source_translate_vlist_for_path(
	    gedp, path, ctx->xlate) : 0;
}


static ged_draw_scene_handle
_ged_draw_source_root_scene_handle(struct ged *gedp)
{
    if (!gedp)
	return ged_draw_scene_handle_null();

    return ged_draw_registry_group_ref_scene_handle(gedp,
	    ged_scene_root_group_ref(gedp));
}


struct _ged_draw_source_rt_shape_iter_ctx {
    int has_record_ancestor;
    ged_draw_scene_handle_child_cb cb;
    void *userdata;
};


static int ged_draw_source_scene_handle_foreach_shape_impl(
	ged_draw_scene_handle scene_ref,
	int has_record_ancestor,
	ged_draw_scene_handle_child_cb cb,
	void *userdata);


static int
ged_draw_source_scene_handle_foreach_shape_child_cb(
	ged_draw_scene_handle child_ref,
	void *userdata)
{
    struct _ged_draw_source_rt_shape_iter_ctx *ctx =
	(struct _ged_draw_source_rt_shape_iter_ctx *)userdata;
    return ctx ? ged_draw_source_scene_handle_foreach_shape_impl(child_ref,
	    ctx->has_record_ancestor, ctx->cb, ctx->userdata) : 1;
}


static int
ged_draw_source_scene_handle_foreach_shape_impl(
	ged_draw_scene_handle scene_ref,
	int has_record_ancestor,
	ged_draw_scene_handle_child_cb cb,
	void *userdata)
{
    if (ged_draw_scene_handle_is_null(scene_ref))
	return 1;

    struct ged_draw_scene_tree_summary tree_summary;
    memset(&tree_summary, 0, sizeof(tree_summary));
    int has_record = ged_draw_scene_handle_tree_summary(scene_ref,
	    &tree_summary) && tree_summary.is_shape;
    if (has_record) {
	int has_path = tree_summary.fullpath &&
	    tree_summary.fullpath->fp_len > 0;
	if ((has_path || !has_record_ancestor) && !(*cb)(scene_ref, userdata))
	    return 0;
    }

    struct _ged_draw_source_rt_shape_iter_ctx args;
    args.has_record_ancestor = has_record_ancestor || has_record;
    args.cb = cb;
    args.userdata = userdata;
    return ged_draw_scene_handle_foreach_child(scene_ref,
	    ged_draw_source_scene_handle_foreach_shape_child_cb, &args);
}


static int
ged_draw_source_scene_handle_foreach_shape(
	ged_draw_scene_handle scene_ref,
	ged_draw_scene_handle_child_cb cb,
	void *userdata)
{
    if (!cb)
	return 1;
    return ged_draw_source_scene_handle_foreach_shape_impl(scene_ref, 0,
	    cb, userdata);
}


struct ged_draw_source_root_shape_ref_ctx {
    struct ged *gedp;
    ged_draw_shape_ref_index_cb cb;
    void *userdata;
    ged_draw_shape_ref last_ref;
    int have_last_ref;
};


static int
_ged_draw_source_root_emit_shape_ref(
	struct ged_draw_source_root_shape_ref_ctx *ctx, ged_draw_shape_ref ref)
{
    if (!ctx || !ctx->cb || ged_draw_shape_ref_is_null(ref))
	return 1;

    /* Database-source enumeration may report a compact source and its sole
     * occurrence consecutively.  They resolve to the same stable shape ref,
     * so report it once to callers that expect displayed shape instances. */
    if (ctx->have_last_ref && ctx->last_ref.token == ref.token &&
	ctx->last_ref.scene_revision == ref.scene_revision)
	return 1;

    ctx->last_ref = ref;
    ctx->have_last_ref = 1;
    return ctx->cb(ref, ctx->userdata);
}


static int
_ged_draw_source_root_shape_ref_cb(ged_draw_scene_handle scene_ref,
				   void *userdata)
{
    struct ged_draw_source_root_shape_ref_ctx *ctx =
	(struct ged_draw_source_root_shape_ref_ctx *)userdata;
    if (!ctx || !ctx->cb)
	return 1;

    ged_draw_shape_ref ref = ged_draw_registry_shape_ref_from_source_ref(
	    ctx->gedp, scene_ref);
    if (ged_draw_shape_ref_is_null(ref))
	return 1;
    const struct db_full_path *fullpath =
	ged_draw_scene_handle_fullpath(scene_ref);
    if (fullpath && fullpath->fp_len > 0)
	(void)ged_draw_registry_shape_ref_set_indexed_fullpath(ctx->gedp,
		ref, fullpath);
    return _ged_draw_source_root_emit_shape_ref(ctx, ref);
}


static ged_draw_shape_ref
ged_draw_obol_shape_ref_for_path_mode(struct ged *gedp,
				      const char *path,
				      int require_database_source,
				      int draw_mode_valid,
				      int draw_mode)
{
    if (!gedp || !path || !path[0])
	return GED_DRAW_SHAPE_REF_NULL;

    void *scene_ctx = ged_draw_obol_context_token_with_parent_for_path_mode(
	    gedp, path, draw_mode_valid, draw_mode);
    struct ged_draw_obol_context_token *token =
	ged_draw_obol_context_from_scene_ctx(scene_ctx);
    if (!token || (require_database_source && !token->is_database_source) ||
	    (!require_database_source && !token->is_database_source &&
	     !token->is_shape))
	return GED_DRAW_SHAPE_REF_NULL;

    ged_draw_scene_handle scene_ref = ged_draw_scene_handle_make(scene_ctx,
	    GED_DRAW_SCENE_BACKEND_OBOL);
    ged_draw_shape_ref ref =
	ged_draw_registry_shape_ref_from_source_ref(gedp, scene_ref);
    if (ged_draw_shape_ref_is_null(ref))
	return GED_DRAW_SHAPE_REF_NULL;

    if (token->fullpath_valid)
	(void)ged_draw_registry_shape_ref_set_indexed_fullpath(gedp, ref,
		&token->fullpath);

    return ref;
}


static ged_draw_shape_ref
ged_draw_obol_shape_ref_for_path(struct ged *gedp,
				 const char *path,
				 int require_database_source)
{
    return ged_draw_obol_shape_ref_for_path_mode(gedp, path,
	    require_database_source, 0, GED_DRAW_MODE_WIRE);
}


static ged_draw_shape_ref
ged_draw_obol_shape_ref_for_database_source_record(
	struct ged *gedp,
	const struct ged_draw_obol_database_source_record *record)
{
    if (!record || !record->database_path || !record->database_path[0])
	return GED_DRAW_SHAPE_REF_NULL;

    void *scene_ctx =
	ged_draw_obol_context_token_with_parent_for_path_mode_instance(gedp,
	    record->database_path, record->valid, record->draw_mode,
	    record->instance_key);
    struct ged_draw_obol_context_token *token =
	ged_draw_obol_context_from_scene_ctx(scene_ctx);
    if (!token || !token->is_database_source)
	return GED_DRAW_SHAPE_REF_NULL;

    ged_draw_scene_handle scene_ref = ged_draw_scene_handle_make(scene_ctx,
	    GED_DRAW_SCENE_BACKEND_OBOL);
    ged_draw_shape_ref ref =
	ged_draw_registry_shape_ref_from_source_ref(gedp, scene_ref);
    if (ged_draw_shape_ref_is_null(ref))
	return GED_DRAW_SHAPE_REF_NULL;

    if (token->fullpath_valid)
	(void)ged_draw_registry_shape_ref_set_indexed_fullpath(gedp, ref,
		&token->fullpath);

    return ref;
}


static int
_ged_draw_source_root_obol_shape_path_cb(struct ged *gedp,
					 const char *path,
					 void *userdata)
{
    struct ged_draw_source_root_shape_ref_ctx *ctx =
	(struct ged_draw_source_root_shape_ref_ctx *)userdata;
    if (!gedp || !path || !path[0] || !ctx || !ctx->cb)
	return 1;

    ged_draw_shape_ref ref =
	ged_draw_obol_shape_ref_for_path(gedp, path, 0);
    if (ged_draw_shape_ref_is_null(ref))
	return 1;

    return _ged_draw_source_root_emit_shape_ref(ctx, ref);
}


static int
_ged_draw_source_root_obol_shape_record_cb(
	struct ged *gedp,
	const struct ged_draw_obol_database_source_record *record,
	void *userdata)
{
    struct ged_draw_source_root_shape_ref_ctx *ctx =
	(struct ged_draw_source_root_shape_ref_ctx *)userdata;
    if (!gedp || !record || !record->database_path ||
	!record->database_path[0] || !ctx || !ctx->cb)
	return 1;
    ged_draw_shape_ref ref =
	ged_draw_obol_shape_ref_for_database_source_record(gedp, record);
    return _ged_draw_source_root_emit_shape_ref(ctx, ref);
}


struct ged_draw_source_root_shape_child_ctx {
    struct ged_draw_source_root_shape_ref_ctx shape_ctx;
    int skip_overlay_groups;
};


static int
_ged_draw_source_root_shape_child_cb(ged_draw_scene_handle child_ref,
				     void *userdata)
{
    struct ged_draw_source_root_shape_child_ctx *ctx =
	(struct ged_draw_source_root_shape_child_ctx *)userdata;
    if (!ctx)
	return 1;

    if (ctx->skip_overlay_groups) {
	struct ged_draw_group_record_summary group_summary;
	struct ged_draw_obol_context_token *token =
	    ged_draw_obol_context_from_scene_handle(child_ref);
	if (token && token->gedp && token->path &&
		ged_draw_obol_group_record_summary_for_path(token->gedp,
		    token->path, &group_summary) && group_summary.is_overlay)
	    return 1;
    }

    return ged_draw_source_scene_handle_foreach_shape(child_ref,
	    _ged_draw_source_root_shape_ref_cb, &ctx->shape_ctx);
}


int
ged_draw_source_root_foreach_shape_ref(struct ged *gedp,
				       int skip_overlay_groups,
				       ged_draw_shape_ref_index_cb cb,
				       void *userdata)
{
    if (!gedp || !cb)
	return 1;

    struct ged_draw_source_root_shape_ref_ctx obol_ctx;
    obol_ctx.gedp = gedp;
    obol_ctx.cb = cb;
    obol_ctx.userdata = userdata;
    obol_ctx.last_ref = GED_DRAW_SHAPE_REF_NULL;
    obol_ctx.have_last_ref = 0;
    if (ged_draw_obol_scene_controller_full_synced(gedp)) {
	int obol_status = ged_draw_obol_database_source_records_foreach(gedp,
		skip_overlay_groups, _ged_draw_source_root_obol_shape_record_cb,
		&obol_ctx);
	if (obol_status >= 0)
	    return obol_status;
	int shape_status = ged_draw_obol_shape_paths_foreach(gedp,
		skip_overlay_groups, _ged_draw_source_root_obol_shape_path_cb,
		&obol_ctx);
	if (shape_status >= 0)
	    return shape_status;
    }

    ged_draw_scene_handle root_ref = _ged_draw_source_root_scene_handle(gedp);
    if (ged_draw_scene_handle_is_null(root_ref))
	return 1;

    struct ged_draw_source_root_shape_child_ctx ctx;
    ctx.shape_ctx.gedp = gedp;
    ctx.shape_ctx.cb = cb;
    ctx.shape_ctx.userdata = userdata;
    ctx.shape_ctx.last_ref = GED_DRAW_SHAPE_REF_NULL;
    ctx.shape_ctx.have_last_ref = 0;
    ctx.skip_overlay_groups = skip_overlay_groups;
    return ged_draw_scene_handle_foreach_child(root_ref,
	    _ged_draw_source_root_shape_child_cb, &ctx);
}


struct ged_draw_visible_shape_candidate_ctx {
    ged_draw_shape_candidate_cb cb;
    void *userdata;
    struct ged_draw_shape_candidate candidate;
};


static int
_ged_draw_visible_shape_candidate_cb(
	struct ged *UNUSED(gedp),
	const struct ged_draw_obol_database_source_record *record,
	void *userdata)
{
    struct ged_draw_visible_shape_candidate_ctx *ctx =
	(struct ged_draw_visible_shape_candidate_ctx *)userdata;
    if (!ctx || !ctx->cb || !record || !record->database_path)
	return 0;

    ctx->candidate.path = record->database_path;
    ctx->candidate.instance_key = record->instance_key;
    ctx->candidate.draw_mode = record->draw_mode;
    return ctx->cb(&ctx->candidate, ctx->userdata);
}


void
ged_draw_foreach_visible_shape_candidate(struct ged *gedp,
					 ged_draw_shape_candidate_cb cb,
					 void *userdata)
{
    if (!gedp || !cb)
	return;

    /* Retained semantic intent is authoritative and remains available before
     * a null/headless display has published an Obol database source.  Walking
     * its database index here is intentional: candidate enumeration happens
     * only while an interaction requests a pick list and realizes no meshes. */
    if (ged_draw_frontier_foreach_visible_candidate(gedp,
	    ged_draw_active_view_ctx(gedp), -1, cb, userdata) > 0)
	return;

    if (!ged_draw_obol_scene_controller_full_synced(gedp))
	return;

    struct ged_draw_visible_shape_candidate_ctx ctx = {
	cb,
	userdata,
	{NULL, NULL, 0}
    };
    (void)ged_draw_obol_visible_database_source_records_foreach_fast(gedp,
	    _ged_draw_visible_shape_candidate_cb, &ctx);
}


static ged_draw_shape_ref
ged_draw_semantic_shape_ref_for_candidate(
    struct ged *gedp, const struct ged_draw_shape_candidate *candidate)
{
    if (!gedp || !candidate || !candidate->path || !candidate->path[0] ||
	!ged_db_index_path_exists(gedp, candidate->path))
	return GED_DRAW_SHAPE_REF_NULL;

    const int state = ged_draw_frontier_path_state(gedp,
	ged_draw_active_view_ctx(gedp), candidate->path, candidate->draw_mode);
    if (state <= 0)
	return GED_DRAW_SHAPE_REF_NULL;

    struct ged_draw_obol_scene_context_info info;
    memset(&info, 0, sizeof(info));
    info.path = bu_strdup(candidate->path);
    info.instance_key = bu_strdup(candidate->instance_key &&
	    candidate->instance_key[0] ? candidate->instance_key :
	    candidate->path);
    info.name = ged_draw_obol_context_leaf_name_dup(candidate->path);
    info.is_database_source = 1;
    info.has_parent = 1;
    info.draw_tree_depth = ged_draw_obol_group_context_depth(candidate->path);
    info.draw_mode_valid = 1;
    info.draw_mode = candidate->draw_mode;

    void *scene_ctx = ged_draw_obol_context_token_find(gedp, &info, NULL);
    if (!scene_ctx)
	scene_ctx = ged_draw_obol_context_token_create(gedp, &info, NULL);
    ged_draw_obol_scene_context_info_free(&info);

    struct ged_draw_obol_context_token *token =
	ged_draw_obol_context_from_scene_ctx(scene_ctx);
    if (!token || !token->is_database_source || !token->fullpath_valid)
	return GED_DRAW_SHAPE_REF_NULL;

    ged_draw_scene_handle scene_ref = ged_draw_scene_handle_make(scene_ctx,
	GED_DRAW_SCENE_BACKEND_OBOL);
    ged_draw_shape_ref ref = ged_draw_registry_shape_ref_from_source_ref(gedp,
	scene_ref);
    if (!ged_draw_shape_ref_is_null(ref))
	(void)ged_draw_registry_shape_ref_set_indexed_fullpath(gedp, ref,
	    &token->fullpath);
    return ref;
}


ged_draw_shape_ref
ged_draw_shape_ref_for_candidate(
    struct ged *gedp,
    const struct ged_draw_shape_candidate *candidate)
{
    if (!gedp || !candidate || !candidate->path || !candidate->path[0])
	return GED_DRAW_SHAPE_REF_NULL;

    struct ged_draw_obol_database_source_record record;
    memset(&record, 0, sizeof(record));
    record.valid = 1;
    record.database_path = candidate->path;
    record.instance_key = candidate->instance_key;
    record.draw_mode = candidate->draw_mode;
    ged_draw_shape_ref ref =
	ged_draw_obol_shape_ref_for_database_source_record(gedp, &record);
    if (!ged_draw_shape_ref_is_null(ref))
	return ref;
    return ged_draw_semantic_shape_ref_for_candidate(gedp, candidate);
}


ged_draw_shape_ref
ged_draw_shape_ref_for_path_match(
    struct ged *gedp,
    struct ged_view_context *view,
    int draw_mode,
    const char *path,
    int include_descendants)
{
    if (!gedp || !path || !path[0])
	return GED_DRAW_SHAPE_REF_NULL;

    struct ged_draw_obol_scene_context_info info;
    memset(&info, 0, sizeof(info));
    if (!ged_draw_obol_scene_context_info_for_path_match(gedp, view,
	    draw_mode, path, include_descendants, &info))
	return GED_DRAW_SHAPE_REF_NULL;

    struct ged_draw_shape_candidate candidate = {
	info.path, info.instance_key, draw_mode
    };
    ged_draw_shape_ref result = ged_draw_shape_ref_for_candidate(gedp,
	&candidate);
    ged_draw_obol_scene_context_info_free(&info);
    return result;
}


struct ged_draw_source_root_group_ref_ctx {
    struct ged *gedp;
    ged_draw_group_ref_index_cb cb;
    void *userdata;
};


static int _ged_draw_source_root_foreach_group_scene(
	struct ged_draw_source_root_group_ref_ctx *ctx,
	ged_draw_scene_handle scene_ref);


static int
_ged_draw_source_root_obol_group_path_cb(struct ged *gedp,
					 const char *path,
					 void *userdata)
{
    struct ged_draw_source_root_group_ref_ctx *ctx =
	(struct ged_draw_source_root_group_ref_ctx *)userdata;
    if (!ctx || !path || !path[0])
	return 1;

    ged_draw_group_ref ref = ged_draw_obol_group_ref_for_path(gedp, path);
    if (ged_draw_group_ref_is_null(ref))
	return 1;

    return ctx->cb(ref, ctx->userdata);
}


static int
_ged_draw_source_root_group_child_cb(ged_draw_scene_handle child_ref,
				     void *userdata)
{
    struct ged_draw_source_root_group_ref_ctx *ctx =
	(struct ged_draw_source_root_group_ref_ctx *)userdata;
    return ctx ? _ged_draw_source_root_foreach_group_scene(ctx,
	    child_ref) : 1;
}


static int
_ged_draw_source_root_foreach_group_scene(
	struct ged_draw_source_root_group_ref_ctx *ctx,
	ged_draw_scene_handle scene_ref)
{
    if (!ctx || ged_draw_scene_handle_is_null(scene_ref))
	return 1;

    struct ged_draw_scene_tree_summary tree_summary;
    memset(&tree_summary, 0, sizeof(tree_summary));
    if (ged_draw_scene_handle_tree_summary(scene_ref, &tree_summary) &&
	    tree_summary.is_group) {
	ged_draw_group_ref ref =
	    ged_draw_registry_group_ref_from_source_ref(ctx->gedp, scene_ref);
	if (!ged_draw_group_ref_is_null(ref) && !ctx->cb(ref, ctx->userdata))
	    return 0;
    }

    return ged_draw_scene_handle_foreach_child(scene_ref,
	    _ged_draw_source_root_group_child_cb, ctx);
}


int
ged_draw_source_root_foreach_group_ref(struct ged *gedp,
				       ged_draw_group_ref_index_cb cb,
				       void *userdata)
{
    if (!gedp || !cb)
	return 1;

    struct ged_draw_source_root_group_ref_ctx obol_ctx;
    obol_ctx.gedp = gedp;
    obol_ctx.cb = cb;
    obol_ctx.userdata = userdata;
    int obol_status = ged_draw_obol_scene_controller_full_synced(gedp) ?
	ged_draw_obol_group_paths_foreach(gedp, 0,
	    _ged_draw_source_root_obol_group_path_cb, &obol_ctx) : -1;
    if (obol_status >= 0)
	return obol_status;

    ged_draw_scene_handle root_ref = _ged_draw_source_root_scene_handle(gedp);
    if (ged_draw_scene_handle_is_null(root_ref))
	return 1;

    struct ged_draw_source_root_group_ref_ctx ctx;
    ctx.gedp = gedp;
    ctx.cb = cb;
    ctx.userdata = userdata;
    return ged_draw_scene_handle_foreach_child(root_ref,
	    _ged_draw_source_root_group_child_cb, &ctx);
}


static int
_ged_draw_source_root_has_group_cb(ged_draw_group_ref UNUSED(group_ref),
				   void *userdata)
{
    int *has_group = (int *)userdata;
    if (has_group)
	*has_group = 1;
    return 0;
}


int
ged_draw_source_root_has_groups(struct ged *gedp)
{
    if (!gedp)
	return 0;

    size_t obol_group_count = 0;
    if (ged_draw_obol_group_descendant_group_count_for_path(gedp, "/",
	    &obol_group_count))
	return obol_group_count > 0 ? 1 : 0;

    int has_group = 0;
    (void)ged_draw_source_root_foreach_group_ref(gedp,
	    _ged_draw_source_root_has_group_cb, &has_group);
    return has_group;
}


int
ged_draw_source_root_subtree_bounds(struct ged *gedp,
				    vect_t *min,
				    vect_t *max,
				    int include_overlays)
{
    if (!gedp)
	return 1;

    if (!include_overlays) {
	int obol_empty = 1;
	if (ged_draw_obol_scene_controller_full_synced(gedp) &&
		ged_draw_obol_scene_database_bounds(gedp, min, max,
		&obol_empty))
	    return obol_empty;
    }

    ged_draw_scene_handle root_ref = _ged_draw_source_root_scene_handle(gedp);
    if (ged_draw_scene_handle_is_null(root_ref))
	return 1;

    return ged_draw_scene_handle_subtree_bounds(root_ref, min, max,
	    include_overlays);
}


static int
_ged_draw_scene_path_has_component_name(const char *path,
					const char *name,
					size_t first_idx)
{
    if (!path || !name)
	return 0;

    name = ged_draw_dbpath_skip_lead_slash(name);
    size_t namelen = strlen(name);
    if (!namelen)
	return 0;

    size_t idx = 0;
    const char *p = path;
    while (*p) {
	while (*p == '/')
	    p++;
	if (!*p)
	    break;
	const char *slash = strchr(p, '/');
	size_t len = slash ? (size_t)(slash - p) : strlen(p);
	if (idx >= first_idx && len == namelen &&
		bu_strncmp(p, name, len) == 0)
	    return 1;
	if (!slash)
	    break;
	p = slash + 1;
	idx++;
    }

    return 0;
}


static void
ged_draw_obol_owner_structural_revision_bump(struct ged *gedp)
{
    if (gedp && gedp->i && gedp->i->ged_gdp)
	gedp->i->ged_gdp->gd_draw_rev++;
}


struct ged_draw_obol_shape_component_index_ctx {
    struct ged *gedp;
    const char *path;
    ged_draw_shape_ref_index_cb cb;
    void *userdata;
    int count;
};


static int
ged_draw_obol_shape_component_index_record_cb(
	struct ged *gedp,
	const struct ged_draw_obol_database_source_record *record,
	void *userdata)
{
    struct ged_draw_obol_shape_component_index_ctx *ctx =
	(struct ged_draw_obol_shape_component_index_ctx *)userdata;
    const char *source_path = record ? record->database_path : NULL;
    if (!ctx || !source_path || !source_path[0])
	return 1;
    if (!_ged_draw_scene_path_has_component_name(source_path, ctx->path, 0))
	return 1;

    ctx->count++;
    if (!ctx->cb)
	return 1;

    ged_draw_shape_ref ref =
	ged_draw_obol_shape_ref_for_database_source_record(gedp, record);
    if (ged_draw_shape_ref_is_null(ref))
	return 1;

    return ctx->cb(ref, ctx->userdata);
}


int
ged_draw_obol_shape_ref_index_for_component(
	struct ged *gedp,
	const char *path,
	ged_draw_shape_ref_index_cb cb,
	void *userdata)
{
    if (!gedp || !path || !path[0])
	return -1;

    struct ged_draw_obol_shape_component_index_ctx ctx;
    memset(&ctx, 0, sizeof(ctx));
    ctx.gedp = gedp;
    ctx.path = path;
    ctx.cb = cb;
    ctx.userdata = userdata;
    int status = ged_draw_obol_scene_controller_full_synced(gedp) ?
	ged_draw_obol_database_source_records_foreach(gedp, 0,
	    ged_draw_obol_shape_component_index_record_cb, &ctx) : -1;
    return status >= 0 ? ctx.count : -1;
}


static unsigned long long
ged_draw_obol_database_source_path_hash(struct ged *gedp, const char *path)
{
    if (!gedp || !gedp->dbip || !path || !path[0])
	return 0;

    struct db_full_path dfp;
    db_full_path_init(&dfp);
    if (db_string_to_path(&dfp, gedp->dbip, path) != 0) {
	db_free_full_path(&dfp);
	return 0;
    }
    if (dfp.fp_len <= 0) {
	db_free_full_path(&dfp);
	return 0;
    }

    ged_db_index_id *components =
	(ged_db_index_id *)bu_calloc(dfp.fp_len, sizeof(ged_db_index_id),
		"GED Obol shape path hash components");
    for (size_t i = 0; i < dfp.fp_len; i++) {
	const struct directory *dp = dfp.fp_names[i];
	const char *name = (dp && dp->d_namep) ? dp->d_namep : "";
	components[i] = bu_data_hash(name, strlen(name) * sizeof(char));
    }

    unsigned long long hash = ged_db_index_path_hash(gedp, components,
	    dfp.fp_len, 0);
    bu_free(components, "GED Obol shape path hash components");
    db_free_full_path(&dfp);
    return hash;
}


struct ged_draw_obol_shape_path_hash_index_ctx {
    struct ged *gedp;
    unsigned long long path_hash;
    ged_draw_shape_ref_index_cb cb;
    void *userdata;
    int count;
};


static int
ged_draw_obol_shape_path_hash_index_record_cb(
	struct ged *gedp,
	const struct ged_draw_obol_database_source_record *record,
	void *userdata)
{
    struct ged_draw_obol_shape_path_hash_index_ctx *ctx =
	(struct ged_draw_obol_shape_path_hash_index_ctx *)userdata;
    const char *source_path = record ? record->database_path : NULL;
    if (!ctx || !source_path || !source_path[0])
	return 1;

    unsigned long long source_hash =
	ged_draw_obol_database_source_path_hash(gedp, source_path);
    if (!source_hash || source_hash != ctx->path_hash)
	return 1;

    ctx->count++;
    if (!ctx->cb)
	return 1;

    ged_draw_shape_ref ref =
	ged_draw_obol_shape_ref_for_database_source_record(gedp, record);
    if (ged_draw_shape_ref_is_null(ref))
	return 1;

    return ctx->cb(ref, ctx->userdata);
}


int
ged_draw_obol_shape_ref_index_for_path_hash(
	struct ged *gedp,
	unsigned long long path_hash,
	ged_draw_shape_ref_index_cb cb,
	void *userdata)
{
    if (!gedp || !path_hash)
	return -1;

    struct ged_draw_obol_shape_path_hash_index_ctx ctx;
    memset(&ctx, 0, sizeof(ctx));
    ctx.gedp = gedp;
    ctx.path_hash = path_hash;
    ctx.cb = cb;
    ctx.userdata = userdata;
    int status = ged_draw_obol_scene_controller_full_synced(gedp) ?
	ged_draw_obol_database_source_records_foreach(gedp, 0,
	    ged_draw_obol_shape_path_hash_index_record_cb, &ctx) : -1;
    return status >= 0 ? ctx.count : -1;
}


int
ged_draw_source_root_clear_all_scope_children(struct ged *gedp)
{
    if (!gedp)
	return 0;

    int obol_cleared = ged_draw_obol_active_scene_clear(gedp);
    if (obol_cleared) {
	ged_draw_obol_owner_structural_revision_bump(gedp);
	return 1;
    }
    return 0;
}


static int
ged_draw_scene_handle_foreach_child(ged_draw_scene_handle scene_ref,
				    ged_draw_scene_handle_child_cb cb,
				    void *userdata)
{
    if (ged_draw_scene_handle_is_null(scene_ref) || !cb)
	return 1;

    struct ged_draw_scene_tree_summary summary;
    if (!ged_draw_scene_handle_tree_summary(scene_ref, &summary))
	return 1;

    void *parent_ctx = ged_draw_scene_handle_context(scene_ref);
    for (size_t i = 0; i < summary.child_count; i++) {
	void *child_ctx = ged_draw_obol_scene_context_child_at(scene_ref,
		parent_ctx, i);
	if (!child_ctx)
	    continue;
	ged_draw_scene_handle child_ref = ged_draw_scene_handle_make(child_ctx,
		GED_DRAW_SCENE_BACKEND_OBOL);
	if (!(*cb)(child_ref, userdata))
	    return 0;
    }
    return 1;
}


int
ged_draw_source_erase_groups_by_name_at_root(struct ged *gedp,
					     const char *name)
{
    if (!gedp || !name)
	return 0;

    int obol_erased =
	ged_draw_obol_groups_remove_for_component_name(gedp, name);
    if (obol_erased) {
	ged_draw_obol_owner_structural_revision_bump(gedp);
	return 1;
    }
    return 0;
}


int
ged_draw_source_clear_db_groups_in_scope(struct ged *gedp, struct ged_view_context *view_ctx)
{
    if (!gedp)
	return 0;

    int obol_cleared = ged_draw_obol_database_sources_clear_in_scope(gedp,
	    view_ctx);
    if (obol_cleared) {
	ged_draw_obol_owner_structural_revision_bump(gedp);
	return 1;
    }
    return 0;
}


static ged_draw_stale_reason
ged_bobol_record_stale_reason(const BObolDatabaseSourceSummary &summary)
{
    if (!summary.stale)
	return GED_DRAW_STALE_NONE;
    if (summary.realizationStatus == SoBRLDatabaseSource::FAILED)
	return GED_DRAW_STALE_UPDATE_FAILED;
    if (summary.staleReason &
	(SoBRLDatabaseSource::STALE_SOURCE |
	 SoBRLDatabaseSource::STALE_DATABASE))
	return GED_DRAW_STALE_SOURCE_CHANGED;
    if (summary.staleReason &
	(SoBRLDatabaseSource::STALE_INPUTS |
	 SoBRLDatabaseSource::STALE_VIEW))
	return GED_DRAW_STALE_VIEW_INPUT_CHANGED;
    if (summary.staleReason &
	(SoBRLDatabaseSource::STALE_DRAW |
	 SoBRLDatabaseSource::STALE_TESSELLATION))
	return GED_DRAW_STALE_SETTINGS_CHANGED;
    return GED_DRAW_STALE_SOURCE_CHANGED;
}


static int
ged_bobol_database_source_record_summary_for_path_mode(
    struct ged *gedp,
    const char *path,
    int draw_mode,
    struct ged_draw_shape_record_summary *out)
{
    if (!gedp || !path || !path[0] || !out)
	return 0;

    BObolSceneController *scene = ged_bobol_scene(gedp);
    if (!scene)
	return 0;

    const char *target_path = ged_draw_dbpath_skip_lead_slash(path);
    SoBRLDatabaseSource *source = NULL;
    BObolDatabaseSourceSummary summary;
    BObolDatabaseSourceSummary fallback;
    SoBRLDatabaseSource *fallback_source = NULL;
    for (int i = 0; i < scene->getDatabaseSourceCount(); i++) {
	SoBRLDatabaseSource *candidate = scene->getDatabaseSource(i);
	BObolDatabaseSourceSummary candidate_summary;
	if (!candidate || !candidate->getSummary(candidate_summary) ||
	    !candidate_summary.valid)
	    continue;
	const char *candidate_path = ged_draw_dbpath_skip_lead_slash(
	    candidate_summary.path.getString());
	if (!BU_STR_EQUAL(candidate_path, target_path))
	    continue;
	if (!fallback_source) {
	    fallback_source = candidate;
	    fallback = candidate_summary;
	}
	if (candidate_summary.representationMode != draw_mode)
	    continue;
	source = candidate;
	summary = candidate_summary;
	break;
    }
    if (!source) {
	source = fallback_source;
	summary = fallback;
    }
    if (!source || !summary.valid)
	return 0;

    out->source_revision = summary.sourceRevision;
    out->inputs_revision = summary.inputsRevision;
    out->realized_source_revision = summary.realizedSourceRevision;
    out->realized_inputs_revision = summary.realizedInputsRevision;
    out->stale = summary.stale ? 1 : 0;
    out->stale_reason = ged_draw_source_stale_reason_name(
	ged_bobol_record_stale_reason(summary));
    out->visible = summary.visible ? 1 : 0;
    out->selected = summary.selected ? 1 : 0;
    out->highlighted = summary.highlighted ? 1 : 0;
    out->transparency = summary.transparency;
    out->draw_mode = summary.representationMode >= 0 ?
	summary.representationMode : draw_mode;
    out->line_width = summary.lineWidth;

    for (int i = 0; i < source->getRealizedShapeSummaryCount(); i++) {
	BObolRealizedShapeSummary realized;
	if (!source->getRealizedShapeSummary(i, realized) || !realized.valid)
	    continue;
	/* A positive region id means the shape belongs to a region; only an
	 * E-command *evaluated* region (no child solids) should block solid
	 * editing.  Region membership alone (and the -1 "no region" sentinel)
	 * must not -- treating any non-zero regionId as evaluated wrongly blocked
	 * re-editing a normally drawn solid after one edit cycle re-realized it
	 * with its containing region id / the -1 sentinel. */
	out->evaluated_region = realized.regionId > 0 ? 1 : 0;
	break;
    }

    if (summary.sourceBoundsValid && !summary.sourceBounds.isEmpty()) {
	const SbVec3f center = summary.sourceBounds.getCenter();
	VSET(out->center, center[0], center[1], center[2]);
    }
    return 1;
}


int
ged_draw_shape_ref_record_summary(struct ged *gedp,
				  ged_draw_shape_ref ref,
				  struct ged_draw_shape_record_summary *out)
{
    struct ged_draw_obol_context_token *token =
	ged_draw_shape_ref_obol_token(gedp, ref);
    if (token && token->is_database_source && token->path &&
	    token->path[0] && out) {
	memset(out, 0, sizeof(*out));
	out->fullpath = token->fullpath_valid ? &token->fullpath : NULL;
	out->display_name = token->path;
	out->leaf_name = token->name;
	if (token->fullpath_valid && token->fullpath.fp_len > 0) {
	    unsigned long long *components =
		(unsigned long long *)bu_calloc(token->fullpath.fp_len,
			sizeof(unsigned long long),
			"GED Obol shape record path hash components");
	    for (size_t i = 0; i < token->fullpath.fp_len; i++) {
		const struct directory *dp = token->fullpath.fp_names[i];
		const char *name = (dp && dp->d_namep) ? dp->d_namep : "";
		components[i] = bu_data_hash(name,
			strlen(name) * sizeof(char));
	    }
	    out->path_hash = bu_data_hash(components,
		    token->fullpath.fp_len * sizeof(unsigned long long));
	    bu_free(components, "GED Obol shape record path hash components");
	}

	const int source_mode = token->draw_mode_valid ? token->draw_mode :
	    GED_DRAW_MODE_WIRE;
	(void)ged_bobol_database_source_record_summary_for_path_mode(gedp,
	    token->path, source_mode, out);
	if (source_mode == GED_DRAW_MODE_EVAL_WIRE ||
	    source_mode == GED_DRAW_MODE_EVAL_POINTS)
	    out->evaluated_region = 1;
	if (ged_draw_group_ref_is_null(out->owning_group_ref))
	    out->owning_group_ref = token->fullpath_valid ?
		ged_draw_obol_top_group_ref_for_fullpath(gedp,
		    &token->fullpath) :
		ged_draw_obol_top_group_ref_for_path(gedp, token->path);
	if (!out->stale_reason)
	    out->stale_reason = ged_draw_source_stale_reason_name(
		    GED_DRAW_STALE_NONE);
	out->visible = 1;
	if (out->draw_mode < 0)
	    out->draw_mode = source_mode;
	if (out->line_width <= 0)
	    out->line_width = 1;
	return 1;
    }

    if (token && token->is_shape && !token->is_database_source &&
	    token->path && token->path[0] && out) {
	memset(out, 0, sizeof(*out));
	out->fullpath = token->fullpath_valid ? &token->fullpath : NULL;
	out->display_name = token->path;
	out->leaf_name = token->name;
	out->path_hash = bu_data_hash(token->path,
		strlen(token->path) * sizeof(char));

	out->owning_group_ref =
	    ged_draw_obol_shape_owner_group_ref(gedp, token);

	if (!out->stale_reason)
	    out->stale_reason = ged_draw_source_stale_reason_name(
		    GED_DRAW_STALE_NONE);
	out->visible = 1;
	out->draw_mode = GED_DRAW_MODE_WIRE;
	out->line_width = 1;

	struct ged_draw_scene_display_summary display_summary;
	if (ged_draw_obol_shape_display_summary_for_path(gedp, token->path,
		&display_summary) && display_summary.valid) {
	    out->visible = display_summary.visible;
	    out->selected = display_summary.selected;
	    out->highlighted = display_summary.highlighted;
	    out->transparency = display_summary.transparency;
	    out->draw_mode = display_summary.draw_mode;
	    out->line_width = display_summary.line_width;
	}
	out->drawn_revision = ged_draw_scene_revision(gedp);

	struct ged_draw_view_line_summary line_summary;
	if (ged_draw_obol_shape_line_summary_for_path(gedp, token->path,
		&line_summary) && line_summary.valid &&
		line_summary.point_count > 0) {
	    point_t first = VINIT_ZERO;
	    point_t last = VINIT_ZERO;
	    if (ged_draw_obol_shape_line_point_at_for_path(gedp, token->path,
		    0, first) &&
		    ged_draw_obol_shape_line_point_at_for_path(gedp,
			token->path, line_summary.point_count - 1, last))
		VADD2SCALE(out->center, first, last, 0.5);
	}
	return 1;
    }

    return 0;
}


int
ged_draw_shape_ref_display_summary(struct ged *gedp,
				   ged_draw_shape_ref ref,
				   struct ged_draw_scene_display_summary *out)
{
    struct _ged_draw_obol_display_summary_ctx ctx = {out};
    if (_ged_draw_shape_ref_try_obol_paths(gedp, ref,
	    _ged_draw_obol_display_summary_cb, &ctx,
	    "GED Obol display summary path"))
	return 1;

    if (out)
	memset(out, 0, sizeof(*out));
    return 0;
}


int
ged_draw_shape_ref_owning_group_record_summary(
	struct ged *gedp,
	ged_draw_shape_ref ref,
	struct ged_draw_group_record_summary *out)
{
    struct ged_draw_shape_record_summary shape_summary;
    if (!ged_draw_shape_ref_record_summary(gedp, ref, &shape_summary))
	return 0;
    return ged_draw_group_ref_record_summary(
	    gedp, shape_summary.owning_group_ref, out);
}


int
ged_draw_shape_ref_database_source_summary(
	struct ged *gedp,
	ged_draw_shape_ref ref,
	struct ged_draw_database_source_summary *out)
{
    struct _ged_draw_obol_source_summary_ctx ctx = {out};
    if (_ged_draw_shape_ref_try_obol_paths(gedp, ref,
	    _ged_draw_obol_source_summary_cb, &ctx,
	    "GED Obol database source summary path"))
	return 1;

    if (out)
	memset(out, 0, sizeof(*out));
    return 0;
}


ged_draw_group_ref
ged_draw_group_ref_of_shape(struct ged *gedp, ged_draw_shape_ref ref)
{
    struct ged_draw_shape_record_summary shape_summary;
    if (!ged_draw_shape_ref_record_summary(gedp, ref, &shape_summary))
	return GED_DRAW_GROUP_REF_NULL;
    return shape_summary.owning_group_ref;
}


int
ged_draw_group_ref_record_summary(struct ged *gedp,
				  ged_draw_group_ref ref,
				  struct ged_draw_group_record_summary *out)
{
    struct ged_draw_obol_context_token *token =
	ged_draw_group_ref_obol_token(gedp, ref);
    if ((token || ged_draw_group_ref_is_null(ref)) && out) {
	memset(out, 0, sizeof(*out));
	struct _ged_draw_obol_group_record_ctx ctx = {out};
	if (_ged_draw_group_ref_try_obol_paths(gedp, ref,
		_ged_draw_obol_group_record_cb, &ctx,
		"GED Obol group record path"))
	    return 1;
    }

    if (out)
	memset(out, 0, sizeof(*out));
    return 0;
}


int
ged_draw_group_ref_tree_summary(struct ged *gedp,
				ged_draw_group_ref ref,
				struct ged_draw_scene_tree_summary *out)
{
    if (!out)
	return 0;
    memset(out, 0, sizeof(*out));

    struct _ged_draw_obol_group_tree_summary_ctx ctx = {
	out,
	NULL
    };
    if (_ged_draw_group_ref_try_obol_paths(gedp, ref,
	    _ged_draw_obol_group_tree_summary_cb, &ctx,
	    "GED Obol group tree-summary path"))
	return 1;

    return 0;
}


int
ged_draw_group_ref_shape_count(struct ged *gedp,
			       ged_draw_group_ref ref,
			       int *out)
{
    if (out)
	*out = 0;
    if (!out)
	return 0;

    struct _ged_draw_obol_group_shape_count_ctx ctx = {out};
    if (_ged_draw_group_ref_try_obol_paths(gedp, ref,
	    _ged_draw_obol_group_shape_count_cb, &ctx,
	    "GED Obol group shape-count path"))
	return 1;

    return 0;
}


int
ged_draw_group_ref_appearance_settings(struct ged *gedp,
				       ged_draw_group_ref ref,
				       struct ged_draw_appearance_settings *settings)
{
    if (!settings)
	return 0;

    struct _ged_draw_obol_group_appearance_read_ctx ctx = {settings};
    if (_ged_draw_group_ref_try_obol_paths(gedp, ref,
	    _ged_draw_obol_group_appearance_read_cb, &ctx,
	    "GED Obol group appearance read path"))
	return 1;

    return 0;
}



static struct ged *
ged_draw_scene_handle_owner_gedp(ged_draw_scene_handle scene_ref)
{
    struct ged_draw_obol_context_token *token =
	ged_draw_obol_context_from_scene_handle(scene_ref);
    if (token)
	return token->gedp;
    return NULL;
}


static int
ged_draw_scene_handle_is_source_root(struct ged *gedp,
				     ged_draw_scene_handle scene_ref)
{
    if (!gedp || ged_draw_scene_handle_is_null(scene_ref))
	return 0;

    ged_draw_scene_handle root_ref = _ged_draw_source_root_scene_handle(gedp);
    if (!ged_draw_scene_handle_is_null(root_ref) &&
	    ged_draw_scene_handle_equal(scene_ref, root_ref))
	return 1;

    return 0;
}


static const char *
ged_draw_scene_handle_semantic_path(ged_draw_scene_handle scene_ref)
{
    struct ged_draw_obol_context_token *token =
	ged_draw_obol_context_from_scene_handle(scene_ref);
    if (token)
	return (token->path && token->path[0]) ? token->path : NULL;
    return NULL;
}


static const struct db_full_path *
ged_draw_scene_handle_fullpath(ged_draw_scene_handle scene_ref)
{
    struct ged_draw_obol_context_token *token =
	ged_draw_obol_context_from_scene_handle(scene_ref);
    if (token)
	return token->fullpath_valid ? &token->fullpath : NULL;
    return NULL;
}


static int
ged_draw_scene_handle_tree_summary(
	ged_draw_scene_handle scene_ref,
	struct ged_draw_scene_tree_summary *out)
{
    if (!out)
	return 0;

    struct ged_draw_obol_context_token *token =
	ged_draw_obol_context_from_scene_handle(scene_ref);
    if (token)
	return ged_draw_obol_context_token_tree_summary(token, NULL, out);
    memset(out, 0, sizeof(*out));
    return 0;
}


static void *
ged_draw_obol_scene_context_child_at(
	ged_draw_scene_handle scene_ref,
	void *parent_ctx,
	size_t index)
{
    struct ged *gedp = ged_draw_scene_handle_owner_gedp(scene_ref);
    struct ged_draw_obol_scene_context_info info;
    memset(&info, 0, sizeof(info));

    if (gedp && ged_draw_scene_handle_is_source_root(gedp, scene_ref) &&
	    ged_draw_obol_scene_controller_full_synced(gedp)) {
	if (index > (size_t)INT_MAX)
	    return NULL;
	if (!ged_draw_obol_scene_child_context_info_for_path(gedp, "/",
		index, &info))
	    return NULL;
	void *child_ctx = ged_draw_obol_context_token_create(gedp, &info,
		parent_ctx);
	ged_draw_obol_scene_context_info_free(&info);
	return child_ctx;
    }

    const char *path = ged_draw_scene_handle_semantic_path(scene_ref);
    if (!gedp || !path)
	return NULL;

    size_t child_index = index;
    struct ged_draw_obol_context_token *token =
	ged_draw_obol_context_from_scene_handle(scene_ref);
    int source_context = token && token->is_database_source;
    if (!source_context && token && token->is_group &&
	    !token->is_database_source && index == 0 &&
	    ged_draw_obol_database_source_container_info(gedp, path,
		token->draw_tree_depth + 1, &info)) {
	void *child_ctx = ged_draw_obol_context_token_create(gedp, &info,
		parent_ctx);
	ged_draw_obol_scene_context_info_free(&info);
	return child_ctx;
    }

    int need_primary_proxy = source_context ?
	ged_draw_obol_database_source_needs_primary_shape_proxy(gedp, path) : 0;
    if (need_primary_proxy) {
	struct ged_draw_scene_tree_summary parent_summary;
	memset(&parent_summary, 0, sizeof(parent_summary));
	if (index == 0 &&
		ged_draw_scene_handle_tree_summary(scene_ref,
		    &parent_summary) &&
		ged_draw_obol_database_source_primary_shape_info(gedp, path,
		    parent_summary.draw_tree_depth + 1, &info)) {
	    void *child_ctx = ged_draw_obol_context_token_create(gedp, &info,
		    parent_ctx);
	    ged_draw_obol_scene_context_info_free(&info);
	    return child_ctx;
	}
	child_index--;
    }

    if (!ged_draw_obol_scene_child_context_info_for_path(gedp, path,
	    child_index, &info))
	return NULL;

    void *child_ctx = ged_draw_obol_context_token_create(gedp, &info,
	    parent_ctx);
    ged_draw_obol_scene_context_info_free(&info);
    return child_ctx;
}


static int
ged_draw_scene_handle_subtree_bounds(ged_draw_scene_handle scene_ref,
				     vect_t *min,
				     vect_t *max,
				     int include_overlays)
{
    if (!min || !max)
	return 1;

    struct ged *gedp = ged_draw_scene_handle_owner_gedp(scene_ref);
    const char *path = ged_draw_scene_handle_semantic_path(scene_ref);
    if (gedp && path) {
	struct ged_draw_obol_context_token *token =
	    ged_draw_obol_context_from_scene_handle(scene_ref);
	int empty = 1;
	int is_group_context = token && token->is_group &&
	    !token->is_database_source;
	if (is_group_context) {
	    if (ged_draw_obol_group_subtree_bounds_for_path(gedp, path,
		    min, max, include_overlays, &empty))
		return empty;
	} else if (ged_draw_obol_database_source_bounds_for_path(gedp,
		path, min, max, include_overlays, &empty)) {
	    return empty;
	}
    }
    return 1;
}


int
ged_draw_shape_ref_material_summary(struct ged *gedp,
				    ged_draw_shape_ref ref,
				    struct ged_draw_shape_material_summary *out)
{
    if (!out)
	return 0;

    struct _ged_draw_obol_material_summary_ctx ctx = {out};
    if (_ged_draw_shape_ref_try_obol_paths(gedp, ref,
	    _ged_draw_obol_material_summary_cb, &ctx,
	    "GED Obol material summary path"))
	return 1;

    memset(out, 0, sizeof(*out));
    return 0;
}


int
ged_draw_source_snapshot(struct ged *gedp,
				   ged_draw_shape_ref ref,
				   struct ged_draw_shape_source_snapshot *out)
{
    if (!out)
	return 0;
    memset(out, 0, sizeof(*out));

    struct ged_draw_obol_context_token *token =
	ged_draw_shape_ref_obol_token(gedp, ref);
    if (token && token->is_database_source && token->path &&
	    token->path[0]) {
	struct ged_draw_obol_database_source_runtime runtime;
	memset(&runtime, 0, sizeof(runtime));
	if (!ged_draw_obol_database_source_runtime_for_path(gedp,
		token->path, &runtime) || !runtime.valid || !runtime.dbip)
	    return 0;
	if (!token->fullpath_valid)
	    ged_draw_obol_context_token_fullpath_init(token);
	if (!token->fullpath_valid)
	    return 0;

	BN_TOL_INIT_SET_TOL(&token->obol_snapshot_tol);
	BG_TESS_TOL_INIT_SET_TOL(&token->obol_snapshot_ttol);
	if (runtime.tessellation_abs_tol >= 0.0)
	    token->obol_snapshot_ttol.abs = runtime.tessellation_abs_tol;
	if (runtime.tessellation_rel_tol >= 0.0)
	    token->obol_snapshot_ttol.rel = runtime.tessellation_rel_tol;
	if (runtime.tessellation_norm_tol >= 0.0)
	    token->obol_snapshot_ttol.norm = runtime.tessellation_norm_tol;

	out->dbip = runtime.dbip;
	out->fullpath = &token->fullpath;
	out->leaf_dp = DB_FULL_PATH_CUR_DIR(&token->fullpath);
	out->name = token->path;
	out->tol = &token->obol_snapshot_tol;
	out->ttol = &token->obol_snapshot_ttol;
	return 1;
    }

    return 0;
}


static int
ged_draw_rt_vlist_to_ged_line_command(int rt_cmd, int *ged_cmd,
				      int *duplicate)
{
    if (ged_cmd)
	*ged_cmd = -1;
    if (duplicate)
	*duplicate = 0;

    switch (rt_cmd) {
	case RT_VLIST_LINE_MOVE:
	case RT_VLIST_POLY_MOVE:
	case RT_VLIST_TRI_MOVE:
	    if (ged_cmd)
		*ged_cmd = GED_DRAW_VIEW_LINE_MOVE;
	    return 1;
	case RT_VLIST_LINE_DRAW:
	case RT_VLIST_POLY_DRAW:
	case RT_VLIST_POLY_END:
	case RT_VLIST_TRI_DRAW:
	case RT_VLIST_TRI_END:
	    if (ged_cmd)
		*ged_cmd = GED_DRAW_VIEW_LINE_DRAW;
	    return 1;
	case RT_VLIST_POINT_DRAW:
	    if (ged_cmd)
		*ged_cmd = GED_DRAW_VIEW_LINE_MOVE;
	    if (duplicate)
		*duplicate = 1;
	    return 1;
	default:
	    return 0;
    }
}


static int
ged_draw_rt_vlist_to_ged_line_arrays(struct bu_list *vhead,
				     point_t **points_out,
				     int **commands_out,
				     size_t *point_count_out)
{
    if (points_out)
	*points_out = NULL;
    if (commands_out)
	*commands_out = NULL;
    if (point_count_out)
	*point_count_out = 0;
    if (!vhead || !points_out || !commands_out || !point_count_out)
	return 0;

    size_t point_count = 0;
    rt_vlist *vp = NULL;
    BU_LIST_EACH(vhead, vp, rt_vlist) {
	for (size_t i = 0; i < vp->nused; i++) {
	    int duplicate = 0;
	    if (!ged_draw_rt_vlist_to_ged_line_command(vp->cmd[i], NULL,
		    &duplicate))
		continue;
	    if (point_count >= SIZE_MAX - (duplicate ? 2 : 1))
		return 0;
	    point_count += duplicate ? 2 : 1;
	}
    }

    point_t *points = NULL;
    int *commands = NULL;
    if (point_count) {
	points = (point_t *)bu_calloc(point_count, sizeof(point_t),
		"GED Obol RT VLIST line points");
	commands = (int *)bu_calloc(point_count, sizeof(int),
		"GED Obol RT VLIST line commands");
    }

    size_t idx = 0;
    BU_LIST_EACH(vhead, vp, rt_vlist) {
	for (size_t i = 0; i < vp->nused; i++) {
	    int command = -1;
	    int duplicate = 0;
	    if (!ged_draw_rt_vlist_to_ged_line_command(vp->cmd[i], &command,
		    &duplicate))
		continue;
	    VMOVE(points[idx], vp->pt[i]);
	    commands[idx++] = command;
	    if (duplicate) {
		VMOVE(points[idx], vp->pt[i]);
		commands[idx++] = GED_DRAW_VIEW_LINE_DRAW;
	    }
	}
    }

    *points_out = points;
    *commands_out = commands;
    *point_count_out = point_count;
    return 1;
}


static void
ged_draw_edit_line_arrays_free(point_t *points, int *commands)
{
    if (points)
	bu_free(points, "GED edit-preview RT VLIST line points");
    if (commands)
	bu_free(commands, "GED edit-preview RT VLIST line commands");
}


static int
ged_draw_edit_primitive_wireframe_arrays(
    struct db_i *dbip,
    struct rt_db_internal *ip,
    const mat_t mat,
    const struct bg_tess_tol *ttol,
    const struct bn_tol *tol,
    point_t **points_out,
    int **commands_out,
    size_t *point_count_out)
{
    struct bu_list vhead;
    struct rt_db_internal local_ip;
    struct rt_db_internal *plot_ip = ip;
    point_t *points = NULL;
    int *commands = NULL;
    size_t point_count = 0;
    int have_local_ip = 0;
    int ret = 0;

    if (points_out)
	*points_out = NULL;
    if (commands_out)
	*commands_out = NULL;
    if (point_count_out)
	*point_count_out = 0;

    RT_DB_INTERNAL_INIT(&local_ip);
    BU_LIST_INIT(&vhead);

    if (!ip || !points_out || !commands_out || !point_count_out)
	return 0;

    RT_CK_DB_INTERNAL(ip);
    if (!ged_draw_rt_internal_payload_valid(ip))
	goto cleanup;

    if (mat) {
	if (rt_matrix_transform(&local_ip, mat, ip, 0, dbip) < 0)
	    goto cleanup;
	have_local_ip = 1;
	plot_ip = &local_ip;
	if (!ged_draw_rt_internal_payload_valid(plot_ip))
	    goto cleanup;
    }

    if (rt_obj_plot(&vhead, plot_ip, ttol, tol) < 0 ||
	    !ged_draw_rt_vlist_to_ged_line_arrays(&vhead, &points,
		&commands, &point_count))
	goto cleanup;

    *points_out = points;
    *commands_out = commands;
    *point_count_out = point_count;
    points = NULL;
    commands = NULL;
    ret = 1;

cleanup:
    ged_draw_edit_line_arrays_free(points, commands);
    RT_FREE_VLIST(&rt_vlfree, &vhead);
    if (have_local_ip)
	rt_db_free_internal(&local_ip);
    return ret;
}


int
ged_view_edit_primitive_wireframe_replace(
    struct ged_view_context *view_ctx,
    ged_view_edit_ref ref,
    struct db_i *dbip,
    struct rt_db_internal *ip,
    const mat_t mat,
    const struct bg_tess_tol *ttol,
    const struct bn_tol *tol)
{
    point_t *points = NULL;
    int *commands = NULL;
    size_t point_count = 0;
    if (ged_view_edit_ref_is_null(ref) ||
	!ged_draw_edit_primitive_wireframe_arrays(dbip, ip, mat, ttol, tol,
	    &points, &commands, &point_count))
	return 0;

    try {
	const int ret = ged_view_edit_points_replace(view_ctx, ref,
	    GED_VIEW_EDIT_GEOMETRY_TRANSIENT_PREVIEW,
	    (const point_t *)points, commands, point_count);
	ged_draw_edit_line_arrays_free(points, commands);
	return ret;
    } catch (...) {
	ged_draw_edit_line_arrays_free(points, commands);
	throw;
    }
}


int
ged_view_edit_transaction_apply(
    struct ged_view_context *view_ctx,
    const struct ged_view_edit_transaction *transaction,
    ged_view_edit_ref *feature_out)
{
    if (feature_out)
	*feature_out = GED_VIEW_EDIT_REF_NULL;
    if (!view_ctx || !transaction || !transaction->feature_name ||
	!transaction->feature_name[0])
	return 0;

    switch (transaction->event) {
	case GED_VIEW_EDIT_PREVIEW_BEGIN:
	case GED_VIEW_EDIT_PREVIEW_UPDATE:
	case GED_VIEW_EDIT_PREVIEW_COMMIT:
	case GED_VIEW_EDIT_PREVIEW_CANCEL:
	case GED_VIEW_EDIT_PREVIEW_REPLACE_SOURCE:
	case GED_VIEW_EDIT_PREVIEW_DISCARD:
	    break;
	default:
	    return 0;
    }

    const bool terminal =
	transaction->event == GED_VIEW_EDIT_PREVIEW_COMMIT ||
	transaction->event == GED_VIEW_EDIT_PREVIEW_CANCEL ||
	transaction->event == GED_VIEW_EDIT_PREVIEW_DISCARD;
    point_t *owned_points = NULL;
    int *owned_commands = NULL;
    size_t point_count = transaction->point_count;
    const point_t *points = transaction->points;
    const int *commands = transaction->commands;
    int replace_geometry = !terminal && transaction->point_count > 0 ? 1 : 0;
    if (!terminal && transaction->internal) {
	if (!ged_draw_edit_primitive_wireframe_arrays(transaction->dbip,
		transaction->internal, transaction->matrix, transaction->ttol,
		transaction->tol, &owned_points, &owned_commands,
		&point_count))
	    return 0;
	points = (const point_t *)owned_points;
	commands = owned_commands;
	replace_geometry = 1;
    }

    const auto release_geometry = [&]() {
	ged_draw_edit_line_arrays_free(owned_points, owned_commands);
    };
    try {
	const int ret = ged_draw_obol_view_context_edit_transaction_apply(
	    view_ctx, transaction, points, commands, point_count,
	    replace_geometry, feature_out);
	release_geometry();
	return ret;
    } catch (...) {
	release_geometry();
	throw;
    }
}


static int
ged_draw_rt_internal_payload_valid(const struct rt_db_internal *ip)
{
    if (!ip || !ip->idb_ptr || !ip->idb_meth)
	return 0;
    if (ip->idb_meth->magic != RT_FUNCTAB_MAGIC)
	return 0;
    if (!ip->idb_meth->ft_internal_magic)
	return 1;
    uint32_t actual = *((const uint32_t *)ip->idb_ptr);
    if (actual != ip->idb_meth->ft_internal_magic) {
	bu_log("ged draw invalid internal payload for %s: actual=0x%08x expected=0x%08x\n",
		ip->idb_meth->ft_name[0] ? ip->idb_meth->ft_name : "unknown",
		(unsigned int)actual,
		(unsigned int)ip->idb_meth->ft_internal_magic);
	return 0;
    }
    return 1;
}


static int
ged_draw_shape_ref_obol_update_display_lazy(
	struct ged *gedp,
	ged_draw_shape_ref ref,
	int visible_valid,
	int visible,
	int selected_valid,
	int selected,
	int highlighted_valid,
	int highlighted,
	int draw_mode_valid,
	int draw_mode,
	int line_style_valid,
	int line_style,
	int line_width_valid,
	int line_width,
	int transparency_valid,
	fastf_t transparency,
	int color_valid,
	const unsigned char color[3],
	int material_color_valid,
	const unsigned char material_color[3],
	int material_revision_valid,
	uint64_t material_revision)
{
    struct _ged_draw_obol_update_display_ctx ctx = {
	visible_valid,
	visible,
	selected_valid,
	selected,
	highlighted_valid,
	highlighted,
	draw_mode_valid,
	draw_mode,
	line_style_valid,
	line_style,
	line_width_valid,
	line_width,
	transparency_valid,
	transparency,
	color_valid,
	color,
	material_color_valid,
	material_color,
	material_revision_valid,
	material_revision
    };
    return _ged_draw_shape_ref_try_obol_paths_lazy(gedp, ref,
	    _ged_draw_obol_update_display_cb, &ctx,
	    "GED Obol display mutation path");
}


int
ged_draw_shape_ref_get_color(struct ged *gedp, ged_draw_shape_ref ref,
			     unsigned char rgb[3])
{
    if (!rgb)
	return 0;

    struct ged_draw_shape_material_summary material;
    if (!ged_draw_shape_ref_material_summary(gedp, ref, &material) ||
	    !material.valid)
	return 0;

    rgb[0] = material.material_color[0];
    rgb[1] = material.material_color[1];
    rgb[2] = material.material_color[2];
    return 1;
}


int
ged_draw_shape_ref_set_highlighted(struct ged *gedp, ged_draw_shape_ref ref,
				   int highlighted)
{
    int obol_updated = ged_draw_shape_ref_obol_update_display_lazy(gedp,
	    ref, 0, 0, 0, 0, 1, highlighted, 0, 0, 0, 0,
	    0, 0, 0, 0.0, 0, NULL, 0, NULL, 0, 0);
    /* Obol owns public shape highlight mutation. */
    return obol_updated;
}


int
ged_draw_shape_ref_mark_database_source_changed(struct ged *gedp,
						ged_draw_shape_ref ref,
						ged_draw_stale_reason reason)
{
    struct _ged_draw_obol_stale_ctx ctx = {reason};
    int obol_marked = _ged_draw_shape_ref_try_obol_paths_lazy(gedp, ref,
	    _ged_draw_obol_mark_stale_cb, &ctx,
	    "GED Obol stale source path");
    /* Obol owns public database-source stale mutation. */
    return obol_marked;
}


struct ged_view_context *
ged_draw_shape_ref_view_context(struct ged *gedp, ged_draw_shape_ref ref)
{
    if (ged_draw_shape_ref_obol_token(gedp, ref))
	return ged_draw_active_view_ctx(gedp);
    return NULL;
}


void
ged_draw_overlay_erase_name_context(struct ged *gedp, struct ged_view_context *view_ctx,
				    const char *name)
{
    if (!view_ctx || !name)
	return;

    if (ged_draw_obol_view_context_feature_store_active(view_ctx))
	(void)ged_draw_obol_overlay_erase_name_context(gedp, view_ctx, name);
}


int
ged_draw_shape_ref_last_point(struct ged *gedp, ged_draw_shape_ref ref, point_t out)
{
    if (_ged_draw_shape_ref_try_obol_paths(gedp, ref,
	    _ged_draw_obol_last_point_cb, out,
	    "GED Obol line last-point path"))
	return 1;

    return 0;
}


int
ged_draw_shape_ref_line_summary(struct ged *gedp,
				ged_draw_shape_ref ref,
				struct ged_draw_view_line_summary *out)
{
    struct _ged_draw_obol_line_summary_ctx ctx = {out};
    if (_ged_draw_shape_ref_try_obol_paths(gedp, ref,
	    _ged_draw_obol_line_summary_cb, &ctx,
	    "GED Obol line summary path"))
	return 1;

    return 0;
}


int
ged_draw_shape_ref_line_point_at(struct ged *gedp,
				 ged_draw_shape_ref ref,
				 size_t index,
				 point_t out)
{
    struct _ged_draw_obol_line_point_ctx ctx;
    ctx.index = index;
    ctx.out = out;
    if (_ged_draw_shape_ref_try_obol_paths(gedp, ref,
	    _ged_draw_obol_line_point_cb, &ctx,
	    "GED Obol line point path"))
	return 1;

    return 0;
}


int
ged_draw_shape_ref_line_command_at(struct ged *gedp,
				   ged_draw_shape_ref ref,
				   size_t index,
				   int *out)
{
    struct _ged_draw_obol_line_command_ctx ctx = {index, out};
    if (_ged_draw_shape_ref_try_obol_paths(gedp, ref,
	    _ged_draw_obol_line_command_cb, &ctx,
	    "GED Obol line command path"))
	return 1;

    return 0;
}


int
ged_draw_shape_ref_geometry_summary(struct ged *gedp,
				    ged_draw_shape_ref ref,
				    struct ged_draw_shape_geometry_summary *out)
{
    struct _ged_draw_obol_geometry_summary_ctx ctx = {out, 0,
						      GED_DRAW_MODE_WIRE};
    struct ged_draw_obol_context_token *token =
	ged_draw_obol_context_from_scene_handle(
	    ged_draw_registry_shape_ref_scene_handle(gedp, ref));
    if (token && token->draw_mode_valid) {
	ctx.draw_mode_valid = 1;
	ctx.draw_mode = token->draw_mode;
    }
    if (_ged_draw_shape_ref_try_obol_paths(gedp, ref,
	    _ged_draw_obol_geometry_summary_cb, &ctx,
	    "GED Obol geometry summary path"))
	return 1;

    return 0;
}


int
ged_scene_internal_shape_translate_geometry(struct ged *gedp,
	ged_draw_shape_ref ref,
				      const vect_t xlate)
{
    struct _ged_draw_obol_translate_ctx ctx;
    VMOVE(ctx.xlate, xlate);
    if (_ged_draw_shape_ref_try_obol_paths(gedp, ref,
	    _ged_draw_obol_translate_cb, &ctx,
	    "GED Obol translate VLIST path"))
	return 1;

    return 0;
}


static int
ged_draw_source_view_context_scene_root_set(struct ged_view_context *view_ctx,
					   ged_draw_scene_handle root)
{
    return ged_view_context_scene_root_ref_attach(view_ctx, root);
}


static ged_draw_scene_handle
ged_draw_obol_source_root_scene_handle(struct ged *gedp)
{
    if (!gedp || !ged_draw_obol_scene_controller_attached(gedp))
	return ged_draw_scene_handle_null();

    void *root_ctx = ged_draw_obol_context_token_for_path(gedp, "/", NULL);
    if (!root_ctx)
	return ged_draw_scene_handle_null();

    return ged_draw_scene_handle_make(root_ctx, GED_DRAW_SCENE_BACKEND_OBOL);
}


void *
ged_draw_source_root_attach_view_contexts(struct ged *gedp,
					  struct ged_view_context *active_view_ctx,
					  struct bu_ptbl *views)
{
    if (!gedp)
	return NULL;

    ged_draw_scene_handle root_scene_handle =
	ged_draw_obol_source_root_scene_handle(gedp);
    if (ged_draw_scene_handle_is_null(root_scene_handle))
	return NULL;

    int attached = 0;

    if (active_view_ctx)
	attached += ged_draw_source_view_context_scene_root_set(
		active_view_ctx, root_scene_handle);
    if (views) {
	for (size_t i = 0; i < BU_PTBL_LEN(views); i++) {
	    struct ged_view_context *view_ctx =
		(struct ged_view_context *)BU_PTBL_GET(views, i);
	    if (!view_ctx)
		continue;
	    attached += ged_draw_source_view_context_scene_root_set(view_ctx,
		    root_scene_handle);
	}
    }

    if (attached > 0)
	return ged_draw_scene_handle_context(root_scene_handle);

    return NULL;
}


/*
 * Local Variables:
 * tab-width: 8
 * mode: C++
 * c-basic-offset: 4
 * indent-tabs-mode: t
 * c-file-style: "stroustrup"
 * End:
 * ex: shiftwidth=4 tabstop=8
 */
