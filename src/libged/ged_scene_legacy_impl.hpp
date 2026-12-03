/*                          G E D _ S C E N E _ L E G A C Y _ I M P L . H P P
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
/** @file ged_scene_legacy_impl.hpp
 * Private rendering caches and view realization for the current scene backend.
 * Database queries, selection intent, and change history belong to GED services.
 */
#ifndef LIBGED_SCENE_LEGACY_IMPL_HPP
#define LIBGED_SCENE_LEGACY_IMPL_HPP
#include "common.h"
#include "vmath.h"
#include "bu/vls.h"
#include "ged/database.h"

#include <set>
#include <map>
#include <unordered_map>
#include <unordered_set>
#include <string>
#include <vector>

#include "ged/defines.h"
#include "./ged_db_change_private.h"
#include "./ged_scene_coverage_private.h"
#include "./ged_draw_cache_private.h"

class GedLegacyScene;
struct ged_db_index_change;

class GedLegacyView {
    public:
	GedLegacyView(GedLegacyScene *, GedSceneCoverage &);


	// Adds path to the GedLegacyView container, but doesn't trigger a re-draw - that
	// should be done once all paths to be added in a given draw cycle are added.
	// The actual drawing (and mode specifications) are done with redraw and a
	// supplied bv_obj_settings structure.
	void add_path(const char *path);
	void add_hpath(std::vector<unsigned long long> &path_hashes);

	// Erases paths from the view for the given mode.  If mode < 0, all
	// matching paths are erased.  For modes that are un-evaluated, all
	// paths that are subsets of the specified path are removed.  For
	// evaluated modes like 3 (bigE) that generate an evaluated visual
	// specific to that path, only precise path matches are removed
	void erase_path(int mode, int argc, const char **argv);
	void erase_hpath(int mode, unsigned long long c_hash, std::vector<unsigned long long> &path_hashes, bool cache_collapse = true);

	// Return a sorted vector of strings encoding the drawn paths in the
	// view.  If mode == -1 list all paths, otherwise list those specific
	// to the mode.  If list_collapsed is true, return the minimal path set
	// that captures what is drawn - otherwise, return the direct list of
	// scene objects
	std::vector<std::string> list_drawn_paths(int mode, bool list_collapsed);

	// Get a count of the drawn paths
	size_t count_drawn_paths(int mode, bool list_collapsed);

	// Report if a path hash is drawn - 0 == not drawn, 1 == fully drawn, 2 == partially drawn
	int is_hdrawn(int mode, unsigned long long phash);

	// Clear all drawn objects (TODO - should allow mode specification here)
	void clear();

	// A View State refresh regenerates already drawn objects.
	unsigned long long refresh(struct bview *v, int argc, const char **argv);

	// A View State redraw can impact multiple views with a shared state - most of
	// the elements will be the same, but adaptive plotting will be view specific even
	// with otherwise common objects - we must update accordingly.
	unsigned long long redraw(struct bv_obj_settings *vs, std::unordered_set<struct bview *> &views, int no_autoview);


    private:
	std::unordered_map<unsigned long long, std::unordered_map<int, struct bv_scene_obj *>> s_map;

	// Called when the parent Db context is getting ready to update the data
	// structures - we may need to redraw, so we save any necessary information
	// ahead of the changes.  this preserves the draw intents across the hierarchy update
	void cache_collapsed();
	void retire_geometry();
	void invalidate_directories(const std::unordered_set<unsigned long long> &objects);
	void replace_view(struct bview *retired, struct bview *replacement);

	GedLegacyScene *dbis;

	int check_status(
		std::unordered_set<unsigned long long> *invalid_objects,
		std::unordered_set<unsigned long long> *changed_paths,
		unsigned long long path_hash,
		std::vector<unsigned long long> &cpath,
		bool leaf_expand
		);

	void walk_tree(
		std::unordered_set<struct bv_scene_obj *> &objs,
		unsigned long long chash,
		int curr_mode,
		struct bview *v,
		struct bv_obj_settings *vs,
		matp_t m,
		std::vector<unsigned long long> &path_hashes,
		std::unordered_set<struct bview *> &views,
		unsigned long long *ret
		);

	void gather_paths(
		std::unordered_set<struct bv_scene_obj *> &objs,
		unsigned long long c_hash,
		int curr_mode,
		struct bview *v,
		struct bv_obj_settings *vs,
		matp_t m,
		matp_t lm,
		std::vector<unsigned long long> &path_hashes,
		std::unordered_set<struct bview *> &views,
		unsigned long long *ret
		);

	struct bv_scene_obj * scene_obj(
		std::unordered_set<struct bv_scene_obj *> &objs,
		int curr_mode,
		struct bv_obj_settings *vs,
		matp_t m,
		std::vector<unsigned long long> &path_hashes,
		std::unordered_set<struct bview *> &views,
		struct bview *v
		);

	int leaf_check(unsigned long long chash, std::vector<unsigned long long> &path_hashes);

	GedSceneCoverage &coverage;

	bool sync_illumination(
		const std::unordered_set<unsigned long long> &active_paths);

	friend class GedLegacyScene;
};


class GedLegacyScene {
    public:
	GedLegacyScene(struct ged *);
	~GedLegacyScene();

	std::vector<unsigned long long> digest_path(const char *path);
	unsigned long long path_hash(std::vector<unsigned long long> &path, size_t max_len);
	GedLegacyView *get_view_state(struct bview *);

    private:


	bool path_color(struct bu_color *c, std::vector<unsigned long long> &elements);

	bool path_is_subtraction(std::vector<unsigned long long> &elements);

	bool get_matrix(matp_t m, unsigned long long p_key, unsigned long long i_key);
	bool get_path_matrix(matp_t m, std::vector<unsigned long long> &elements);

	bool get_bbox(point_t *bbmin, point_t *bbmax, const mat_t curr_mat, unsigned long long hash,
	    std::unordered_set<unsigned long long> &active, bool &cyclic);
	bool get_path_bbox(point_t *bbmin, point_t *bbmax, std::vector<unsigned long long> &elements);

	bool valid_hash(unsigned long long phash);
	bool valid_hash_path(std::vector<unsigned long long> &phashes);
	bool print_hash(struct bu_vls *opath, unsigned long long phash);
	void print_path(struct bu_vls *opath, std::vector<unsigned long long> &path, size_t pmax = 0, int verbsose = 0);

	const char *pathstr(std::vector<unsigned long long> &path, size_t pmax = 0);
	unsigned long long canonical_id(unsigned long long);


	struct directory *get_hdp(unsigned long long);

	// Bounding boxes for each solid.  To calculate the bbox for a comb, the
	// children are walked combining the bboxes.  The idea is to be able to
	// retrieve solid bboxes and calculate comb bboxes without having to touch
	// the disk beyond the initial per-solid calculations, which may be done
	// once per load and/or dimensional change.
	std::unordered_map<unsigned long long, std::vector<fastf_t>> bboxes;
	std::unordered_set<unsigned long long> compound_bounds;


	// We also have a number of standard attributes that can impact drawing,
	// which are normally only accessible by loading in the attributes of
	// the object.  We stash them in maps to have the information available
	// without having to interrogate the disk
	std::unordered_map<unsigned long long, int> c_inherit; // color inheritance flag
	std::unordered_map<unsigned long long, unsigned int> rgb; // color RGB value  (r + (g << 8) + (b << 16))
	std::unordered_map<unsigned long long, int> region_id; // region_id


	// The shared view is common to multiple views, so we always update it.
	// For other associated views (if any), we track their drawn states
	// separately, but they too need to update in response to database
	// changes (as well as draw/erase commands).
	GedLegacyView *shared_vs = NULL;
	std::unordered_map<struct bview *, GedLegacyView *> view_states;
	std::unordered_set<struct bview *> attached_views;
	static void view_releasing(struct bview *, void *);


	// Database Instance associated with this container
	struct ged *gedp = NULL;
	struct db_i *dbip = NULL;


    private:
	ged_event_observer_token database_observer = 0;
	static void database_changed(struct ged *, const struct ged_event *, size_t,
	    const struct ged_event_result *, void *);
	static void index_changing(struct ged *, const ged_db_index_change &, void *);
	static int selection_present(struct ged *, void *);
	bool selection_sync();
	static unsigned int reconcile_callback(struct ged *,
		const ged_db_change_batch &, void *);
	unsigned long long reconcile(const ged_db_change_batch &);

	// Change markers used while rebuilding the hierarchy and views.
	std::unordered_set<unsigned long long> changed_hashes;
	std::unordered_set<unsigned long long> removed;
	std::unordered_map<unsigned long long, std::string> old_names;

	friend class GedLegacyView;


	void clear_cache(unsigned long long);
	void clear_lod_cache(const std::string &);
	unsigned long long invalidate_caches(const std::string &);
	unsigned long long update_dp(struct directory *dp);
	unsigned int color_int(struct bu_color *);
	int int_color(struct bu_color *c, unsigned int);
	const struct bv_texture *path_texture(const std::vector<unsigned long long> &path);
	struct TextureImage {
	    struct bv_texture image = {};
	    std::vector<unsigned char> pixels;
	};
	void load_texture(TextureImage &texture, const std::string &name);
	std::map<std::string, std::map<std::pair<int, int>, TextureImage>> textures;
	std::unordered_map<unsigned long long, std::pair<std::string, bool>> shaders;
	struct resource *res = NULL;
	std::unique_ptr<GedDrawCache> dcache;
	struct bu_vls path_string = BU_VLS_INIT_ZERO;
};


#endif /* LIBGED_SCENE_LEGACY_IMPL_HPP */
