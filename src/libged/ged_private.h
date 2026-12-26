/*                   G E D _ P R I V A T E . H
 * BRL-CAD
 *
 * Copyright (c) 2008-2026 United States Government as represented by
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
/** @file ged_private.h
 *
 * Private header for libged.
 *
 */

#ifndef LIBGED_GED_PRIVATE_H
#define LIBGED_GED_PRIVATE_H

#include "common.h"

#include <time.h>

#include "bu/avs.h"
#include "bu/cmd.h"
#include "bu/opt.h"
#include "bg/spsr.h"
#include "bg/trimesh.h"
#include "rt/db4.h"
#include "rt/view.h"
#include "raytrace.h"
#include "rt/geom.h"
#include "ged.h"
#include "ged/edit.h"
#include "./ged_scene_record_api_private.h"
#include "include/plugin.h"
#include "./ged_draw_private.h"
#include "./ged_draw_plugin_private.h"

#ifdef __cplusplus

#include "./ged_scene_services_private.h"

#include <atomic>
#include <map>
#include <set>
#include <stack>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "rt/edit.h"
#include "rt/db_fullpath.h"
#include "ged/edit.h"
#include "ged/event.h"

#endif

struct ged_qray_color {
    unsigned char r;
    unsigned char g;
    unsigned char b;
};

struct ged_qray_fmt {
    char type;
    struct bu_vls fmt;
};

struct ged_db_index;
struct ged_event_service;
struct ged_selection_state;

struct ged_scene_edit_internal_result {
    int status;
    ged_scene_edit_scope_ref scope;
    size_t occurrence_count;
    size_t replaced_root_count;
    size_t replacement_path_count;
    size_t conflict_count;
    uint64_t scene_revision_before;
    uint64_t scene_revision_after;
    struct bu_vls paths;
    struct bu_vls errors;
};

struct vd_curve {
    struct bu_list      l;
    char                vdc_name[RT_VDRW_MAXNAME+1];    /**< @brief name array */
    long                vdc_rgb;        /**< @brief color */
    point_t            *vdc_points;     /**< @brief command point buffer */
    int                *vdc_commands;   /**< @brief command opcode buffer */
    size_t              vdc_count;      /**< @brief active command count */
    size_t              vdc_capacity;   /**< @brief allocated command count */
};
#define VD_CURVE_NULL   ((struct vd_curve *)NULL)

/* Edit previews are view-local retained Obol features.  They may reuse source
 * geometry with a transform while an edit is in progress, but must never
 * mutate or replace the shared drawn source: other occurrences can continue
 * to use it.  When an edit requires regenerated geometry, its preview owns
 * that temporary payload until the edit commits or is abandoned. */

struct ged_drawable {
    ged_draw_group_ref           gd_scene_root_group_ref; /**< @brief cache-style typed handle for the draw-scene root of the drawn-set tree */
    uint64_t                     gd_draw_rev;           /**< @brief  monotonic revision counter; bumped on every structural mutation of the draw tree; reset to 0 by ged_draw_clear */
    struct bu_ptbl               gd_draw_registry;      /**< @brief GED-owned draw record registry; refs store stable registry ids */
    uint64_t                     gd_draw_next_token;    /**< @brief next non-zero registry token */
    int                          gd_draw_registry_init; /**< @brief non-zero once gd_draw_registry is initialized */
    struct bu_hash_tbl          *gd_draw_shapes_by_component_hash;
    struct bu_hash_tbl          *gd_draw_shapes_by_path_hash;
    struct bu_hash_tbl          *gd_draw_groups_by_component_hash;
    struct bu_hash_tbl          *gd_draw_groups_by_path_hash;
    uint64_t                     gd_draw_index_shape_component_queries;
    uint64_t                     gd_draw_index_shape_component_candidates;
    uint64_t                     gd_draw_index_group_component_queries;
    uint64_t                     gd_draw_index_group_component_candidates;
    uint64_t                     gd_draw_index_path_queries;
    uint64_t                     gd_draw_index_path_candidates;
    uint64_t                     gd_draw_index_slow_path_shape_scans;
    uint64_t                     gd_draw_index_slow_path_group_scans;
    struct bu_ptbl               gd_draw_observers;     /**< @brief GED-owned post-transaction draw observer records */
    uintptr_t                    gd_draw_next_observer_token;
    int                          gd_draw_observers_init;
    int                          gd_draw_observer_dispatch_depth;
    void                        *gd_obol_state; /**< @brief C++ owner for the shared Obol scene */
    struct bu_ptbl               gd_obol_context_tokens; /**< @brief GED-owned Obol scene-node records resolved by value handles */
    int                          gd_obol_context_tokens_init;
    uint64_t                     gd_obol_context_owner;
    uint64_t                     gd_obol_next_context_token;
    uintptr_t                    gd_highlight_token;     /**< @brief active highlighted draw-shape ref token, or 0 */
    uint64_t                     gd_highlight_scene_rev; /**< @brief draw-scene revision captured with gd_highlight_token */
    /* Monotonic highlight-state revision counter.  Bumped on highlight
     * selection transitions.  Callers cache a snapshot and compare against
     * the live counter to detect "highlight may have changed since I last
     * looked". */
    uint64_t                     gd_highlight_rev;
    uint64_t                     gd_mater_rev;          /**< @brief  mater-table revision counter; bumped whenever color_from_soltab runs; lazy-color consumers compare against a saved value to skip redundant sweeps (B4) */
    struct bu_list              *gd_headVDraw;          /**< @brief  head of vdraw list */
    struct vd_curve             *gd_currVHead;          /**< @brief  current vdraw head */

    ged_drawable_notify_func_t  gd_rtCmdNotify; /**< @brief  function called when rt command completes */

    int                         gd_uplotOutputMode;     /**< @brief  output mode for unix plots */

    /* qray state */
    struct bu_vls               gd_qray_basename;       /**< @brief  basename of query ray vlist */
    struct bu_vls               gd_qray_script;         /**< @brief  query ray script */
    char                        gd_qray_effects;        /**< @brief  t for text, g for graphics or b for both */
    int                         gd_qray_cmd_echo;       /**< @brief  0 - don't echo command, 1 - echo command */
    struct ged_qray_fmt         *gd_qray_fmts;
    struct ged_qray_color       gd_qray_odd_color;
    struct ged_qray_color       gd_qray_even_color;
    struct ged_qray_color       gd_qray_void_color;
    struct ged_qray_color       gd_qray_overlap_color;
    int                         gd_shaded_mode;         /**< @brief  1 - draw bots shaded by default */
};

__BEGIN_DECLS

ged_draw_group_ref ged_scene_root_group_ref(struct ged *gedp);
void ged_scene_root_group_ref_set(struct ged *gedp, ged_draw_group_ref root);
void ged_scene_root_ref_clear(struct ged *gedp);
void ged_view_state_init(struct ged *gedp);
void ged_view_state_free(struct ged *gedp);
int ged_obol_fbserv_ensure_for_view(struct ged *gedp, struct ged_view_context *view_ctx);
int ged_obol_fbserv_present(struct ged *gedp);
int ged_obol_fbserv_composition_set(struct ged *gedp, int mode);
void ged_obol_fbserv_release(struct ged *gedp);
__END_DECLS


#ifdef __cplusplus

struct ged_db_change_service;

struct ged_db_change_batch {
    uint64_t revision = 0;
    std::set<std::string> added;
    std::set<std::string> modified;
    std::set<std::string> removed;
    std::map<std::string, std::string> renamed;
    std::set<std::string> paths;
    bool structural = false;
    bool nref_dirty = false;
    bool rebuild = false;
};

typedef unsigned int (*ged_db_change_reconcile_func_t)(struct ged *,
	const ged_db_change_batch &, void *);
ged_db_change_service *ged_db_change_service_create();
void ged_db_change_service_destroy(ged_db_change_service *);
void ged_db_change_reconciler_set_private(struct ged *,
	ged_db_change_reconcile_func_t, void *);
void ged_db_change_reconciler_clear_private(struct ged *, void *);
void ged_db_change_database_reset_private(struct ged *);
void ged_db_change_record_private(struct ged *, const struct ged_event *, size_t);
bool ged_db_index_prepare_private(struct ged *);
struct ged_db_index_child;
bool ged_db_index_edge_private(struct ged *, unsigned long long,
	unsigned long long, struct ged_db_index_child *);
using ged_db_index_change_func_t = void (*)(const char *, int,
	const std::unordered_set<unsigned long long> &, void *);
void ged_db_index_change_callback_private(struct ged *,
	ged_db_index_change_func_t, void *);
void ged_db_index_dependencies_private(struct ged *,
	const std::unordered_set<unsigned long long> &,
	std::unordered_set<unsigned long long> &);

GED_EXPORT std::vector<std::string> ged_scene_paths_collect_private(
    struct ged *gedp, struct ged_view_context *view,
    enum ged_scene_draw_mode mode, enum ged_scene_path_listing listing);

struct GedSceneSelection;

class Ged_Internal {
    public:
	~Ged_Internal();

	struct ged *gedp = nullptr;
	ged_db_change_service *db_changes = nullptr;
	GedSceneSelection *scene_selection = nullptr;
	std::map<ged_func_ptr, std::pair<bu_clbk_t, void *>> cmd_prerun_clbk;
	std::map<ged_func_ptr, std::pair<bu_clbk_t, void *>> cmd_during_clbk;
	std::map<ged_func_ptr, std::pair<bu_clbk_t, void *>> cmd_postrun_clbk;
	std::map<ged_func_ptr, std::pair<bu_clbk_t, void *>> cmd_linger_clbk;

	std::map<bu_clbk_t, int> clbk_recursion_depth_cnt;
	std::map<std::string, int> cmd_recursion_depth_cnt;

	std::stack<std::string> exec_stack;
	ged_exec_owner_dispatch_t owner_dispatch = nullptr;
	void *owner_dispatch_data = nullptr;
	enum class command_state { idle, running, cancelled };
	std::atomic<command_state> exec_state{command_state::idle};
	size_t terminal_columns = 0;
	void *nirt_process = nullptr;
	void (*nirt_process_destroy)(void *) = nullptr;

	// Persisting state between loadview and preview
	// commands and subcommands.
	vect_t ged_eye_model = VINIT_ZERO;
	mat_t ged_viewrot = MAT_INIT_ZERO;

	// Independently identified edit sessions.  edit_defaults records the
	// command layer's selected session without making path uniqueness a
	// transaction-layer policy.
	struct ged_edit_buf_entry {
	    std::string path;
	    struct db_full_path dfp;
	    struct rt_edit *s;
	    struct directory *write_dp = RT_DIR_NULL;
	    enum ged_edit_session_target target = GED_EDIT_TARGET_OBJECT;
	    std::string occurrence_name;
	    int occurrence_index = 0;
	    std::vector<std::string> path_names;
	    std::vector<int> path_instances;
	    /* Exact drawn occurrences represented by the edit preview.  The
	     * requested path may be a bare primitive name while its visible
	     * occurrences live below one or more retained draw roots. */
	    std::vector<std::string> presentation_paths;
	    uint64_t id = 0;
	    uint64_t generation = 1;
	    uint64_t revision = 0;
	    int last_cmd = 0;
	    bool dirty = false;
	    bool checkpoint_dirty = false;
	    bool committing = false;
	    ged_scene_edit_scope_ref edit_scope =
		GED_SCENE_EDIT_SCOPE_REF_NULL;
	};
	std::unordered_map<std::string, ged_edit_buf_entry> edit_buf;
	std::unordered_map<std::string, std::string> edit_defaults;
	struct ged_edit_pending_event {
	    enum ged_edit_session_event_kind kind;
	    ged_edit_session_ref session;
	    std::string path;
	    std::string replacement_path;
	    enum ged_edit_session_invalidation_reason invalidation_reason =
		GED_EDIT_INVALIDATION_NONE;
	    uint64_t revision;
	    int command_id;
	};
	uint64_t edit_owner = 0;
	uint64_t edit_next_id = 1;
	uint64_t edit_next_observer = 1;
	int edit_dispatch_depth = 0;
	std::map<ged_edit_observer_token,
	    std::pair<ged_edit_observer_func_t, void *> > edit_observers;
	std::vector<ged_edit_pending_event> edit_pending_events;
	struct db_i *edit_dbip = nullptr;
	ged_event_observer_token edit_event_observer = 0;
	bool edit_closing = false;

	// Backend-neutral semantic edit scopes.  The concrete C++ state is
	// private to ged_draw_frontier.cpp so renderer and application headers do
	// not inherit its implementation.
	void *draw_frontier_state = nullptr;

	// Optional owner-scoped backend override used by non-rendering consumers
	// and reducer contract tests.  Null selects the private Obol adapter.  The
	// operations table is an owned copy; client data is borrowed through the
	// adapter's detach callback.
	struct ged_scene_backend_ops *scene_backend_ops = nullptr;
	void *scene_backend_data = nullptr;
	bool scene_backend_transition = false;

};

#else

#define Ged_Internal void

#endif

struct ged_impl {
    uint32_t magic;
    Ged_Internal *i;

    /* GED-owned view state storage, hidden behind ged_view_state.cpp. */
    void *ged_view_state_ctx;

    struct ged_db_index *ged_db_indexp;
    struct ged_event_service *ged_event_servicep;
    struct ged_selection_state *ged_selection_statep;
    struct ged_drawable *ged_gdp;
};

__BEGIN_DECLS

struct ged_db_index *ged_db_index_create(struct ged *gedp);
void ged_db_index_destroy(struct ged_db_index *index);
void ged_db_index_database_set_private(struct ged *gedp, struct db_i *dbip);
struct ged_event_service *ged_event_service_create(struct ged *gedp);
void ged_event_service_destroy(struct ged_event_service *state);
GED_EXPORT void ged_event_database_close_private(struct ged *gedp);
struct ged_selection_state *ged_selection_state_create(struct ged *gedp);
void ged_selection_state_destroy(struct ged_selection_state *state);
void ged_selection_database_reset_private(struct ged *gedp);
int ged_selection_present_private(struct ged *gedp);
typedef int (*ged_selection_present_func_t)(struct ged *, void *);
void ged_selection_presenter_set_private(struct ged *gedp,
    ged_selection_present_func_t present, void *client_data);
void ged_selection_presenter_clear_private(struct ged *gedp,
    ged_selection_present_func_t present, void *client_data);

#ifndef FALSE
#  define FALSE 0
#endif

#ifndef TRUE
#  define TRUE 1
#endif

#define _GED_V4_MAXNAME NAMESIZE
/* Default libged column width assumption */
#define _GED_TERMINAL_WIDTH 80
#define _GED_COLUMNS ((_GED_TERMINAL_WIDTH + _GED_V4_MAXNAME - 1) / _GED_V4_MAXNAME)

#define _GED_CPEVAL      0
#define _GED_LISTPATH    1
#define _GED_LISTEVAL    2
#define _GED_EVAL_ONLY   3

#define _GED_SHADED_MODE_UNSET -1
#define _GED_WIREFRAME          0
#define _GED_SHADED_MODE_BOTS   1
#define _GED_SHADED_MODE_ALL    2
#define _GED_BOOL_EVAL          3
#define _GED_HIDDEN_LINE        4
#define _GED_SHADED_MODE_EVAL   5
#define _GED_WIREFRAME_EVAL     6

#define _GED_DRAW_WIREFRAME 1
#define _GED_DRAW_NMG_POLY  3

#define _GED_TREE_AFLAG 0x01
#define _GED_TREE_CFLAG 0x02

/* Container for defining sub-command structures */
#define _GED_FUNTAB_UNLIMITED -1

#define GED_CMD_RECURSION_LIMIT 100

/* Callback management related structures */
#define GED_REFRESH_FUNC_NULL ((ged_refresh_func_t)0)

/* Common flags used by multiple GED commands for help printing */
#define HELPFLAG "--print-help"
#define PURPOSEFLAG "--print-purpose"

// Private bookkeeping structure used by callback handlers
struct ged_callback_state {
    int ged_refresh_handler_cnt;
    int ged_output_handler_cnt;
    int ged_io_handler_callback_cnt;
};

/* These are wrapper functions, that should be called by libged code instead of
 * the callback pointers supplied by the client (if any).  They will do the boilerplate
 * bookkeeping and validation required by callbacks.
 */
GED_EXPORT extern void ged_refresh_cb(struct ged *);
GED_EXPORT extern void ged_output_handler_cb(struct ged *, char *);
GED_EXPORT extern void ged_io_handler_cb(struct ged *, void *, int);

/* Launch an external image renderer through an active endpoint framebuffer. */
GED_EXPORT extern int _ged_external_rt_to_endpoint(
	struct ged *gedp,
	int argc,
	const char *argv[],
	const char *program,
	const char *callback_command);
extern void ged_draw_registry_free(struct ged *gedp);
extern void ged_scene_observers_free(struct ged *gedp);
extern void ged_edit_sessions_close_private(struct ged *gedp);
extern void ged_edit_sessions_database_close_private(struct ged *gedp);

/* Data for tree walk */
struct draw_data_t {
    struct ged *gedp;
    struct db_i *dbip;
    struct ged_view_context *view_ctx;
    struct ged_draw_appearance_settings *vs;
    const struct bn_tol *tol;
    const struct bg_tess_tol *ttol;
    struct bu_color c;
    int color_inherit;
    int bool_op;

    /* To avoid the need for multiple subtree walking
     * functions, we also set up to support a bounding
     * only walk. */
    int bound_only;
    int skip_subtractions;
    int have_bbox;
    point_t min;
    point_t max;
#ifdef __cplusplus
    std::map<struct directory *, fastf_t> *s_size;
    struct ged_bobol_publication_context *bobol_publication;
#endif
};

GED_EXPORT void draw_gather_paths(struct db_full_path *path, mat_t *curr_mat, void *client_data);

GED_EXPORT void vls_col_item(struct bu_vls *str, const char *cp);
GED_EXPORT void vls_col_eol(struct bu_vls *str);

/* defined in ged.c */
GED_EXPORT extern struct db_i *_ged_open_dbip(const char *filename,
				   int existing_only);
struct rt_db_hierarchy;
GED_EXPORT extern struct db_i *_ged_open_dbip_discover(
	const char *filename, int existing_only,
	struct rt_db_hierarchy **hierarchy);
GED_EXPORT extern int ged_db_index_adopt_discovery(
	struct ged *gedp, const struct rt_db_hierarchy *hierarchy);

/* defined in comb.c */
GED_EXPORT extern struct directory *_ged_combadd(struct ged *gedp,
				      struct directory *objp,
				      char *combname,
				      int region_flag,
				      db_op_t relation,
				      int ident,
				      int air);
GED_EXPORT extern int _ged_combadd2(struct ged *gedp,
			 char *combname,
			 int argc,
			 const char *argv[],
			 int region_flag,
			 db_op_t relation,
			 int ident,
			 int air,
			 matp_t m,
			 int validate);

/* defined in ged_util.cpp */
GED_EXPORT extern int _ged_parse_finite_fastf(struct bu_vls *msg,
				       const char *label,
				       const char *value,
				       fastf_t *result);
GED_EXPORT extern int _ged_validate_arb(struct ged *gedp,
				const struct rt_db_internal *intern,
				const char *failure_action,
				int expected_type,
				struct rt_arb_internal *suggested,
				int *suggested_type);
GED_EXPORT extern void _ged_append_arb_in_suggestion(struct ged *gedp,
					      const char *name,
					      int arb_type,
					      const struct rt_arb_internal *arb);
GED_EXPORT extern void _ged_append_arb_put_suggestion(struct ged *gedp,
					       const char *command,
					       const char *name,
					       const struct rt_arb_internal *arb);
/* defined in editit.c */
GED_EXPORT extern int _ged_editit(struct ged *gedp,
	               const char *editstring,
		       const char *file);

GED_EXPORT extern int _ged_get_obj_bounds2(struct ged *gedp,
				int argc,
				const char *argv[],
				struct _ged_trace_data *gtdp,
				point_t rpp_min,
				point_t rpp_max);

/* defined in get_obj_bounds.c: "tight" AABB that accounts for subtracted
 * (OP_SUBTRACT) material by bounding a Cauchy-Crofton-converged point set from
 * the ray-traced, boolean-evaluated geometry.  Unlike
 * rt_obj_bounds()/rt_bound_tree(), which discard the RPP of
 * negative members and therefore never shrink to reflect carved-away material,
 * this contracts the box to the evaluated geometry (approximate, to the ray
 * sampling resolution).  Falls back to the loose bound on any failure. */
GED_EXPORT extern int _ged_obj_tight_bounds(struct ged *gedp,
				int argc,
				const char *argv[],
				int use_air,
				point_t rpp_min,
				point_t rpp_max);

/* Boolean-evaluated oriented bounding box.  Corners use ARB8 ordering. */
GED_EXPORT extern int _ged_obj_oriented_bounds(struct ged *gedp,
				int argc,
				const char *argv[],
				int use_air,
				int evaluated,
				point_t corners[8]);

/*  defined in get_solid_kp.c */
GED_EXPORT extern int _ged_get_solid_keypoint(struct ged *const gedp,
				   fastf_t *const pt,
				   const struct rt_db_internal *const ip,
				   const fastf_t *const mat);

/* defined in how.c */
GED_EXPORT extern struct directory **_ged_build_dpp(struct ged *gedp,
					 const char *path);

/* defined in list.c */
GED_EXPORT extern void _ged_do_list(struct ged *gedp,
			 struct directory *dp,
			 int verbose);

/* defined in rt.c */
GED_EXPORT extern void
_ged_rt_output_handler(void *clientData, int mask);

GED_EXPORT extern void _ged_rt_set_eye_model(struct ged *gedp,
				  vect_t eye_model);
GED_EXPORT extern int _ged_run_rt(
	struct ged *gdp,
       	int cmd_len,
       	const char **gd_rt_cmd,
       	int argc,
       	const char **argv,
       	int stdout_is_txt,
       	int *pid,
	bu_clbk_t end_clbk,
	void *end_clbk_data,
	const struct bu_process_create_info *create_info);

GED_EXPORT extern int _ged_enable_framebuffer_underlay(struct ged *gedp,
	struct ged_view_context *view_ctx);
GED_EXPORT extern int _ged_open_fbs_ipc(
	struct ged *gedp,
	struct bu_process_create_info *create_info,
	const char *env_overrides[2],
	int inherit_fds[2]);
GED_EXPORT extern int _ged_configure_fbs_auth(
	struct ged *gedp,
	struct bu_process_create_info *create_info,
	const char *env_overrides[3],
	char *auth_env,
	size_t auth_env_size);
GED_EXPORT extern void _ged_rt_write(struct ged *gedp,
			  FILE *fp,
			  vect_t eye_model,
			  int argc,
			  const char **argv);

/* defined in rtcheck.c */
GED_EXPORT extern void _ged_wait_status(struct bu_vls *logstr,
			     int status);

/* defined in ged_util.cpp */
GED_EXPORT struct directory **
_ged_dir_getspace(struct db_i *dbip,
		  size_t num_entries);

/* defined in vutil.c */
GED_EXPORT extern int _ged_do_rot(struct ged *gedp,
		       char coord,
		       mat_t rmat,
		       int (*func)(struct ged *, char, char, mat_t));
GED_EXPORT extern int _ged_do_slew(struct ged *gedp,
			vect_t svec);
GED_EXPORT extern int _ged_do_tra(struct ged *gedp,
		       char coord,
		       vect_t tvec,
		       int (*func)(struct ged *, char, vect_t));

/* Internal implementation of ged_results - since the
 * details of the struct are not for public access,
 * the real definition of the struct goes here.  The public
 * header has only the notion of a ged_results structure.*/
struct ged_results {
    int ret;
    struct bu_ptbl *results_tbl;
};

/* defined in ged_util.c */

/* Called by ged_init */
extern int _ged_results_init(struct ged_results *results);

/* This function adds a copy of result_string into the results container.
 * To duplicate a VLS string, use bu_vls_addr to wrap the vls before
 * passing it to _ged_results_add, e.g.:
 *
 * _ged_results_add(gedp->ged_results, bu_vls_addr(my_vls_ptr));
 *
 */
GED_EXPORT extern int _ged_results_add(struct ged_results *results, const char *result_string);

/* defined in ged_util.c */

/**
 * Given two pointers to pointers to directory entries, do a string
 * compare on the respective names and return that value.
 */
GED_EXPORT extern int cmpdirname(const void *a, const void *b, void *arg);

/**
 * Given two pointers to pointers to directory entries, compare
 * the dp->d_len sizes.
 */
GED_EXPORT extern int cmpdlen(const void *a, const void *b, void *arg);


/**
 * Given a pointer to a list of pointers to names and the number of
 * names in that list, sort and print that list in column order over
 * the supplied terminal width.
 */
GED_EXPORT extern void _ged_vls_col_pr4v(struct bu_vls *vls,
			      struct directory **list_of_names,
			      size_t num_in_list,
			      int no_decorate,
			      int ssflag, size_t terminal_columns);

#if 0
/**
 * Characterize a path specification (search command style).
 *
 * Return flags characterizing the path specifier, as defined below:
 */
#define GED_PATHSPEC_INVALID   1ULL << 1
#define GED_PATHSPEC_SPECIFIC  1ULL << 2
#define GED_PATHSPEC_LOCAL     1ULL << 3
#define GED_PATHSPEC_FLAT      1ULL << 4

GED_EXPORT extern unsigned long long
_ged_characterize_path_spec(struct bu_vls *normalized,
	struct ged *gedp, const char *pathspec
	);
#endif

/**
 * Routine for generic command help printing.
 */
GED_EXPORT extern void _ged_cmd_help(struct ged *gedp, const char *usage, struct bu_opt_desc *d);

/* Function to read in density information, either from a file or from the
 * database itself. Implements the following priority order:
 *
 * 1. filename explicitly supplied to function.
 * 2. Density information stored in the .g database.
 * 3. A .density file in the same directory as the .g file
 * 4. A .density file in the user's HOME directory
 *
 * Note that this function does *not* store the density information in the
 * current .g once read.  To store density information in a .g file, use
 * the "mater -d load" command.
 *
 */
GED_EXPORT extern int _ged_read_densities(struct analyze_densities **dens, char **den_src, struct ged *gedp, const char *filename, int fault_tolerant);

#define GED_DB_DENSITY_OBJECT "_DENSITIES"

/**
 * Routine for checking argc/argv list for existing objects and sorting anything
 * that isn't a valid object to the end of the list.  Returns the number of
 * argv entries where db_lookup failed.  Optionally takes a pointer to a directory
 * pointer array and will stash found directory pointers there - caller must make
 * sure the allocated array is large enough to hold up to argc pointers.
 */
GED_EXPORT extern int
_ged_sort_existing_objs(struct db_i *dbip, int argc, const char *argv[], struct directory **dpa);


GED_EXPORT extern int ged_repair(struct ged *gedp, int argc, const char **argv);


GED_EXPORT extern const struct bu_opt_cmd_desc *_ged_cmd_schema(const char *cmd);

GED_EXPORT extern int
_ged_subcmd_help(struct ged *gedp, struct bu_opt_desc *gopts, const struct bu_cmdtab *cmds,
	const char *cmdname, const char *cmdargs, void *gd, int argc, const char **argv);

GED_EXPORT extern int
_ged_subcmd_exec(struct ged *gedp, struct bu_opt_desc *gopts, const struct bu_cmdtab *cmds,
	const char *cmdname, const char *cmdargs, void *gd, int argc, const char **argv,
       	int help, int cmd_pos);

/* Dynamic plugins may register a qualified command such as
 * view.mytool.control.  Namespace dispatchers use these helpers to expose it
 * as `view mytool control` without adding implementation keys to GED's
 * top-level command namespace.  The longest registered argv prefix wins. */
GED_EXPORT extern int
_ged_cmd_namespace_has_child(const char *namespace_path, const char *child);

GED_EXPORT extern int
_ged_cmd_namespace_exec(struct ged *gedp, const char *namespace_path,
	int argc, const char **argv, int *result);

GED_EXPORT extern void
_ged_cmd_namespace_help(struct ged *gedp, const char *namespace_path,
	const struct bu_cmdtab *builtins);


// TODO:  alternative approach to the command structure supported by
// _ged_subcmd_help - if we successfully migrate all the uses of the above
// functions, rename this from subcmd2 to subcmd...
//
// Prototyping with edit/edit2.cpp
#ifdef __cplusplus

#include <string>
#include <map>

class ged_subcmd {
    public:
	virtual std::string usage()   { return std::string(""); }
	virtual std::string purpose() { return std::string(""); }
	virtual int exec(struct ged *, void *, int, const char **) { return BRLCAD_ERROR; }
};

GED_EXPORT extern int
_ged_subcmd2_help(struct ged *gedp, struct bu_opt_desc *gopts, std::map<std::string, ged_subcmd *> &subcmds, const char *cmdname, const char *cmdargs, int argc, const char **argv);

#endif

/* Temporary edit buffer API (defined in edit_buf.cpp).
 *
 * Maintains command-selected edit sessions that survive across invocations.
 * Public clients use opaque session references and may create parallel
 * variants for the same path.
 *
 * All functions are no-ops when gedp, dfp, or s is NULL.
 *
 * ged_edit_buf_get    - look up entry by path; returns NULL if not found
 * ged_edit_buf_set    - store/replace entry (takes ownership of s)
 * ged_edit_buf_promote- serialise es_int to disk, remove entry; returns OK/ERROR
 * ged_edit_buf_abandon- call rt_edit_destroy(), remove entry (no disk write)
 * ged_edit_buf_flush  - promote command-selected entries to disk
 */
GED_EXPORT extern struct rt_edit *ged_edit_buf_get(struct ged *gedp, const struct db_full_path *dfp);
GED_EXPORT extern void            ged_edit_buf_set(struct ged *gedp, const struct db_full_path *dfp, struct rt_edit *s);
GED_EXPORT extern int             ged_edit_buf_promote(struct ged *gedp, const struct db_full_path *dfp);
GED_EXPORT extern void            ged_edit_buf_abandon(struct ged *gedp, const struct db_full_path *dfp);
GED_EXPORT extern void            ged_edit_buf_flush(struct ged *gedp);
GED_EXPORT extern void            ged_edit_buf_notify_update(struct ged *gedp, const struct db_full_path *dfp, int command_id);
GED_EXPORT extern void            ged_edit_buf_notify_checkpoint(struct ged *gedp, const struct db_full_path *dfp);
GED_EXPORT extern void            ged_edit_buf_notify_revert(struct ged *gedp, const struct db_full_path *dfp);
/* Draw-frontier internals (ged_draw_frontier.cpp). */
struct ged_draw_frontier_root_record {
    const char *path;
    struct ged_view_context *view;
    int mode;
    const struct ged_draw_appearance_settings *appearance;
};

struct ged_draw_frontier_visibility_record {
    const char *root_path;
    struct ged_view_context *view;
    int mode;
    const char *const *paths;
    const int *visible;
    size_t rule_count;
    int clear;
};

struct ged_draw_frontier_presentation_record {
    const char *root_path;
    const char *path;
    struct ged_view_context *view;
    int mode;
    enum ged_scene_reducer_operation kind;
    enum ged_scene_path_match match;
    double value;
};

typedef int (*ged_draw_frontier_root_cb)(
    const struct ged_draw_frontier_root_record *record,
    void *userdata);

typedef int (*ged_draw_frontier_visibility_cb)(
    const struct ged_draw_frontier_visibility_record *record,
    void *userdata);

typedef int (*ged_draw_frontier_presentation_cb)(
    const struct ged_draw_frontier_presentation_record *record,
    void *userdata);

extern void ged_draw_frontier_state_destroy(struct ged *gedp);
extern void ged_scene_edit_internal_result_init(
	struct ged_scene_edit_internal_result *result);
extern void ged_scene_edit_internal_result_free(
	struct ged_scene_edit_internal_result *result);
extern int ged_scene_edit_acquire_internal(
	struct ged *gedp, const struct ged_scene_edit_request *request,
	ged_scene_edit_scope_ref *scope,
	struct ged_scene_edit_internal_result *result);
extern int ged_scene_edit_release_internal(
	struct ged *gedp, ged_scene_edit_scope_ref scope,
	enum ged_scene_edit_outcome outcome,
	struct ged_scene_edit_internal_result *result);
extern int ged_draw_frontier_has_roots(
	struct ged *gedp, struct ged_view_context *view_ctx, int mode);
extern int ged_draw_frontier_root_count(struct ged *gedp);
extern int ged_draw_frontier_clear(struct ged *gedp,
	struct ged_view_context *view_ctx, int mode);
extern int ged_draw_frontier_source_affected(
	struct ged *gedp, const char *path, const char *const *paths,
	size_t path_count, struct ged_view_context *view_ctx, int mode);
extern int ged_draw_frontier_source_rename(
	struct ged *gedp, const char *old_path, const char *new_path);
extern int ged_draw_frontier_foreach_root(
	struct ged *gedp, struct ged_view_context *view_ctx, int mode,
	ged_draw_frontier_root_cb callback, void *userdata);
/* Enumerate visible database occurrences from retained draw intent.  This is
 * deliberately an interaction-time query: it walks the database index but
 * does not realize render geometry or manufacture sibling scene records. */
extern int ged_draw_frontier_foreach_visible_candidate(
	struct ged *gedp, struct ged_view_context *view_ctx, int mode,
	ged_draw_shape_candidate_cb callback, void *userdata);
extern int ged_draw_frontier_visibility_changes_foreach(
    struct ged *gedp, ged_draw_frontier_visibility_cb callback,
    void *userdata);
extern void ged_draw_frontier_visibility_changes_discard(struct ged *gedp);
extern int ged_draw_frontier_visibility_snapshot_foreach(
	struct ged *gedp, ged_draw_frontier_visibility_cb callback,
	void *userdata);
extern int ged_draw_frontier_presentation_snapshot_foreach(
	struct ged *gedp, ged_draw_frontier_presentation_cb callback,
	void *userdata);
extern int ged_draw_frontier_presentation_set(
	struct ged *gedp, const struct ged_scene_reducer_request *txn,
	const char *resolved_path);
extern int ged_draw_frontier_highlights_clear(struct ged *gedp);
extern int ged_draw_frontier_erase_path(
	struct ged *gedp, const char *path, struct ged_view_context *view_ctx,
	int mode, int prefix, struct ged_scene_reducer_result *result);
extern int ged_draw_frontier_paths_visit(struct ged *gedp,
    struct ged_view_context *view_ctx, int mode,
    const char *const *input_paths, size_t input_count,
    ged_scene_path_func_t callback, void *data, size_t *visited);
/* Returns -1 when no retained frontier owns path, otherwise the public
 * ged_draw_path_state value: 0 hidden, 1 fully visible, 2 partially visible. */
extern int ged_draw_frontier_path_state(
	struct ged *gedp, struct ged_view_context *view_ctx,
	const char *path, int mode);
extern void ged_edit_buf_sync_visibility(struct ged *gedp);
extern int ged_draw_frontier_absorb_draw(
	struct ged *gedp, const struct ged_scene_reducer_request *txn,
	const char *resolved_path, struct ged_scene_reducer_result *result);
extern void ged_draw_frontier_note_transaction(
	struct ged *gedp, const struct ged_scene_reducer_request *txn,
	const char *resolved_path);

/* Obol presentation mask for one retained database-source draw root. */
extern int ged_draw_obol_source_visibility_frontier_set(
	struct ged *gedp, const char *root_path,
	struct ged_view_context *view_ctx, int mode,
	const char *const *paths, size_t path_count);
extern int ged_draw_obol_source_visibility_overrides_set(
	struct ged *gedp, const char *root_path,
	struct ged_view_context *view_ctx, int mode,
	const char *const *paths, const int *visible, size_t rule_count);
extern int ged_draw_obol_source_visibility_frontier_clear(
	struct ged *gedp, const char *root_path,
	struct ged_view_context *view_ctx, int mode);

__END_DECLS

#endif /* LIBGED_GED_PRIVATE_H */

/** @} */
/*
 * Local Variables:
 * mode: C
 * tab-width: 8
 * indent-tabs-mode: t
 * c-file-style: "stroustrup"
 * End:
 * ex: shiftwidth=4 tabstop=8
 */
