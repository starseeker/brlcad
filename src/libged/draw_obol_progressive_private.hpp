/* D R A W _ O B O L _ P R O G R E S S I V E _ P R I V A T E . H P P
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
/** @file draw_obol_progressive_private.hpp
 *
 * Internal progressive realization types and cross-unit helpers shared between draw_obol.cpp and draw_obol_progressive.cpp.
 */

#ifndef LIBGED_DRAW_OBOL_PROGRESSIVE_PRIVATE_HPP
#define LIBGED_DRAW_OBOL_PROGRESSIVE_PRIVATE_HPP

struct ged_obol_publish_placement_state;
struct BObolDrawMetadataRecord;
struct BObolCompactOccurrence;
struct BObolCompactManifestOccurrence;

static constexpr const char ged_obol_database_source_mode_key_marker[] =
    ":ged-draw-mode:";

/* Helpers defined in draw_obol.cpp */
size_t ged_obol_cold_object_working_set_bytes(const struct db_i *dbip,
    const struct directory *dp, size_t expansion, size_t fixedBytes);
int ged_obol_timing_enabled(void);
int ged_obol_timing_verbose_enabled(void);
void ged_obol_timing_log(const char *label, int64_t start_us, long count);

/* Helpers defined in draw_obol_progressive.cpp */
int ged_obol_stream_cached_leaf_manifest(
    SoBRLDatabaseSource *source,
    struct db_i *database,
    int draw_mode,
    uint32_t source_revision,
    BObolCompactOccurrenceStream *stream,
    void *user_data);
int ged_obol_store_leaf_proxy_manifest(
    struct db_i *database,
    const SoBRLDatabaseSource *source,
    BObolCompactOccurrenceStream *stream,
    void *user_data);

struct ged_obol_scoped_timer {
    const char *label;
    int64_t start;
    double minimumMilliseconds;
    explicit ged_obol_scoped_timer(const char *l,
	double minimumMs = 0.0) :
	label(l), start(bu_gettime()), minimumMilliseconds(minimumMs) {}
    ~ged_obol_scoped_timer()
    {
	if (minimumMilliseconds > 0.0 &&
	    (double)(bu_gettime() - start) / 1000.0 <
		minimumMilliseconds)
	    return;
	ged_obol_timing_log(label, start, -1);
    }
};

inline struct bv *
ged_obol_bv(struct ged_view_context *view_ctx)
{
    return bv_context_view((struct bv_context *)view_ctx);
}

inline const struct bv *
ged_obol_bv_const(const struct ged_view_context *view_ctx)
{
    return bv_context_view_const((const struct bv_context *)view_ctx);
}

struct ged_obol_deferred_realization_job;

/* Immutable description of the view contract used to generate one detached
 * realization.  Keep this beside the asynchronous job rather than deriving it
 * later from the live source: camera synchronization is allowed to update the
 * live source while its old-policy worker is still running. */
struct ged_obol_view_lod_policy_state {
    ged_obol_view_lod_policy_state(void) :
	valid(false),
	viewDependent(false),
	csgLodEnabled(false),
	meshLodEnabled(false),
	viewScale(0.0f),
	lodScale(1.0f),
	viewWidth(0),
	viewHeight(0),
	botThreshold(0),
	curveScale(0.0f),
	pointScale(0.0f),
	meshEnabled(false)
    {
    }

    bool valid;
    bool viewDependent;
    bool csgLodEnabled;
    bool meshLodEnabled;
    float viewScale;
    float lodScale;
    int viewWidth;
    int viewHeight;
    uint32_t botThreshold;
    float curveScale;
    float pointScale;
    bool meshEnabled;
};

inline ged_obol_view_lod_policy_state
ged_obol_database_source_policy_snapshot(const SoBRLDatabaseSource *source)
{
    ged_obol_view_lod_policy_state state;
    if (!source)
	return state;
    state.valid = true;
    state.viewDependent = source->realizationViewDependent.getValue();
    state.csgLodEnabled = source->realizationCsgLodEnabled.getValue();
    state.meshLodEnabled = source->realizationMeshLodEnabled.getValue();
    state.viewScale = source->realizationViewScale.getValue();
    state.lodScale = source->realizationLodScale.getValue();
    state.viewWidth = source->realizationViewWidth.getValue();
    state.viewHeight = source->realizationViewHeight.getValue();
    state.botThreshold = source->realizationBotThreshold.getValue();
    state.curveScale = source->realizationCurveScale.getValue();
    state.pointScale = source->realizationPointScale.getValue();
    state.meshEnabled = state.meshLodEnabled;
    return state;
}

struct ged_obol_progressive_provider_data {
    ged_obol_progressive_provider_data(void) :
	gedp(NULL),
	view_ctx(NULL),
	pending_autoview(0),
	pending_autoview_bounds_complete(0),
	pending_autoview_have_applied_bounds(0),
	pending_autoview_last_apply_microseconds(0),
	autoview_factor(BV_AUTOVIEW_SCALE_DEFAULT),
	deferred_refine_stage(0)
    {
	VSETALL(pending_autoview_applied_min, 0.0);
	VSETALL(pending_autoview_applied_max, 0.0);
	deferred_appearance = ged_draw_appearance_settings
	    GED_DRAW_APPEARANCE_SETTINGS_INIT;
    }

    ~ged_obol_progressive_provider_data(void);

    struct ged *gedp;
    struct ged_view_context *view_ctx;
    int pending_autoview;
    int pending_autoview_bounds_complete;
    int pending_autoview_have_applied_bounds;
    int64_t pending_autoview_last_apply_microseconds;
    point_t pending_autoview_applied_min;
    point_t pending_autoview_applied_max;
    struct pending_autoview_target {
	pending_autoview_target(void) :
	    view_ctx(NULL), owner(0), width(0), height(0),
	    expected_size(0.0)
	{
	    VSETALL(expected_center, 0.0);
	}

	/* The pointer is an address-only fallback for a context which has not
	 * acquired a GED host identity.  It is never dereferenced unless it is
	 * found in the current live view set. */
	struct ged_view_context *view_ctx;
	uint64_t owner;
	/* Autoview has command-time viewport semantics.  The progressive
	 * realization may finish after a resize, but that must not make the
	 * deferred command frame a different extent than its synchronous peer. */
	int width;
	int height;
	point_t expected_center;
	fastf_t expected_size;
    };
    std::vector<pending_autoview_target> pending_autoview_targets;
    fastf_t autoview_factor;
    int deferred_refine_stage;
    struct ged_draw_appearance_settings deferred_appearance;
    std::vector<std::string> deferred_paths;
    /* Exact source owners which were observed at an obsolete CSG view policy
     * while their current producer was still useful.  Policy fields can be
     * updated by view synchronization before that producer is adopted, so
     * this explicit obligation—not a later field comparison—is what proves a
     * warm successor is still required. */
    std::vector<struct ged_obol_deferred_source_target>
	deferred_retarget_targets;
    std::shared_ptr<ged_obol_deferred_realization_job> deferred_job;
    /* Draw modes may be added while a prior root is still being realized.
     * Keep those independent jobs alive rather than leaving their root proxy
     * permanently visible. */
    std::vector<std::shared_ptr<ged_obol_deferred_realization_job>>
	pending_jobs;
    std::vector<std::shared_ptr<ged_obol_deferred_realization_job>>
	retired_jobs;
};

struct ged_obol_deferred_realization_item {
    ged_obol_deferred_realization_item(void) :
	source(NULL), snapshotSourceDatabase(NULL),
	primaryScene(FALSE), allowWireFallback(FALSE),
	streamBatchQuantum(128),
	streamMergeMicrosecondsPerItem(0.0),
	streamMergedOccurrences(0), streamMergeMicroseconds(0)
    {
    }

    ~ged_obol_deferred_realization_item(void)
    {
	if (source)
	    source->unref();
	if (snapshotSourceDatabase)
	    db_close(snapshotSourceDatabase);
	if (snapshotPath.getLength() > 0)
	    (void)bu_file_delete(snapshotPath.getString());
    }

    SoBRLDatabaseSource *source;
    /* Immutable owner-thread closure snapshot transferred to the worker. */
    struct db_i *snapshotSourceDatabase;
    SbString snapshotPath;
    /* Immutable owner-thread snapshot.  Do not inspect source fields after
     * coordinator submission transfers the detached source to its worker. */
    BObolSourceRealizationStamp sourceStamp;
    int drawMode = 0;
    ged_obol_view_lod_policy_state launchPolicy;
    SbBool primaryScene;
    SbBool allowWireFallback;
    /* GUI-thread adaptive publication quantum. */
    size_t streamBatchQuantum;
    /* Conservative observed merge cost.  Batch size alone is not a useful
     * predictor once retained occurrence maps grow from hundreds to tens of
     * thousands of records. */
    double streamMergeMicrosecondsPerItem;
    /* Aggregate timing is retained per realization item rather than logged
     * per GUI pump, keeping a large-model timing run observational. */
    size_t streamMergedOccurrences;
    int64_t streamMergeMicroseconds;
    /* Worker->pump stream of completed per-leaf occurrences.  Shared with the
     * realization service so it outlives every push. */
    std::shared_ptr<BObolCompactOccurrenceStream> stream;
};

/* A database path is a semantic draw target, not a renderer-owner identity.
 * The same path can legitimately be resident in the shared scene and in one
 * or more independent view scenes.  Deferred replacement must therefore keep
 * the exact scene/source pair selected on the GUI thread all the way to job
 * construction; reconstructing it later from path+mode can select a sibling
 * source and leave the intended owner permanently stale. */
struct ged_obol_deferred_source_target {
    std::string instanceKey;
    std::string path;
    int drawMode = GED_DRAW_MODE_WIRE;
    SbBool primaryScene = FALSE;
    uint64_t sourceRoutingId = 0;
};

struct ged_obol_deferred_realization_job {
    enum State {
	PENDING = BOBOL_SOURCE_REALIZATION_PENDING,
	RUNNING = BOBOL_SOURCE_REALIZATION_RUNNING,
	COMPLETE = BOBOL_SOURCE_REALIZATION_COMPLETE,
	FAILED = BOBOL_SOURCE_REALIZATION_FAILED,
	CANCELLED = BOBOL_SOURCE_REALIZATION_CANCELLED
    };

    ~ged_obol_deferred_realization_job(void)
    {
	/* Successful adoption transfers cold staging to the live source. */
	if (stateValue() != COMPLETE)
	    cancel();
    }

    void cancel(void)
    {
	if (realization)
	    realization->cancel();
	for (const std::unique_ptr<ged_obol_deferred_realization_item> &item :
	     items) {
	    if (item && item->stream)
		item->stream->requestCancel();
	}
    }

    bool start(void)
    {
	if (items.empty() || realization)
	    return false;
	std::vector<BObolSourceRealizationRequest> requests(items.size());
	for (size_t i = 0; i < items.size(); i++) {
	    ged_obol_deferred_realization_item *item = items[i].get();
	    if (!item || !item->source || !item->snapshotSourceDatabase)
		return false;
	    BObolSourceRealizationRequest &request = requests[i];
	    request.source = item->source;
	    request.snapshotSourceDatabase = item->snapshotSourceDatabase;
	    request.stream = item->stream;
	    request.clientToken = i;
	    /* Leave admission sizing to the realization coordinator.  It can
	     * inspect the immutable detached database path before a worker starts;
	     * a fixed per-root reservation undercounted large leaf imports. */
	    request.estimatedWorkingSetBytes = 0;
	    request.drawMode = item->drawMode;
	    request.allowWireFallback = item->allowWireFallback;
	    request.probeWarmManifest =
		ged_obol_stream_cached_leaf_manifest;
	    request.storeManifest = ged_obol_store_leaf_proxy_manifest;
	}
	/* Construction may fail before submit can return its ordinary empty
	 * handle.  No request has transferred ownership at that point. */
	try {
	    realization = BObolSourceRealizationCoordinator::global().submit(
		requests);
	} catch (const std::bad_alloc &) {
	    bu_log("Obol source coordinator allocation failed\n");
	    return false;
	} catch (const std::system_error &error) {
	    bu_log("Obol source worker startup failed: %s\n", error.what());
	    return false;
	}
	for (size_t i = 0; i < items.size(); i++) {
	    if (!requests[i].source) {
		items[i]->source = NULL;
		items[i]->snapshotSourceDatabase = NULL;
	    }
	}
	if (realization && realization->state() ==
	    BOBOL_SOURCE_REALIZATION_CONSTRAINED) {
	    bu_log("Obol deferred realization is constrained by its source "
		   "working-set limit; retaining structural coverage\n");
	}
	return realization ? true : false;
    }

    int stateValue(void) const
    {
	return realization ? realization->state() : PENDING;
    }

    std::vector<std::unique_ptr<ged_obol_deferred_realization_item>> items;
    std::shared_ptr<BObolSourceRealizationJob> realization;
};


class ged_obol_scene_mutation_batch_scope
{
public:
    ged_obol_scene_mutation_batch_scope(BObolSceneController *scene,
					size_t expected_database_sources = 0,
					size_t expected_groups = 0) :
	m_scene(scene),
	m_active(scene != NULL)
    {
	if (m_active)
	    m_scene->beginSceneMutationBatch(expected_database_sources,
					     expected_groups);
    }

    ~ged_obol_scene_mutation_batch_scope(void)
    {
	if (m_active)
	    m_scene->endSceneMutationBatch();
    }

    ged_obol_scene_mutation_batch_scope(
	const ged_obol_scene_mutation_batch_scope &) = delete;
    ged_obol_scene_mutation_batch_scope &operator=(
	const ged_obol_scene_mutation_batch_scope &) = delete;

private:
    BObolSceneController *m_scene;
    bool m_active;
};


/* Additional cross-unit helpers defined in draw_obol.cpp */
std::string ged_obol_database_source_instance_key_for_mode(
    struct ged_view_context *view_ctx,
    const char *path,
    int draw_mode);
std::string ged_obol_database_source_base_instance_key(
    const char *instance_key);
ged_obol_view_lod_policy_state ged_obol_view_lod_policy_state_for_source(
    struct ged *gedp, struct ged_view_context *view_ctx);
int ged_obol_apply_view_lod_policy(struct ged *gedp,
    struct ged_view_context *view_ctx,
    BObolSceneController *scene,
    const char *source_instance_key);
int ged_obol_progressive_autoview_apply_source_bounds(
    struct ged *gedp,
    struct ged_view_context *view_ctx,
    ged_obol_progressive_provider_data *data);
int ged_obol_replace_path(struct ged *gedp,
    struct ged_view_context *view_ctx,
    struct db_i *dbip,
    const char *path,
    int draw_mode,
    uint32_t source_revision,
    BObolSceneController *scene,
    int use_retained_state = 1,
    int preserve_existing_revision = 0,
    const struct ged_draw_appearance_settings *appearance_settings = NULL,
    const ged_obol_publish_placement_state *placement_state = NULL,
    const char *target_group_path = NULL,
    const char *source_instance_key_override = NULL,
    const struct BObolDrawMetadataRecord *source_metadata = NULL,
    const struct ged_bobol_publication_context *publication = NULL);
void ged_obol_collect_database_source_instance_keys_matching(
    std::vector<std::string> &instance_keys,
    BObolSceneController *scene,
    struct ged_view_context *view_ctx,
    const char *target_path,
    size_t component_first_idx,
    int allow_path_prefix,
    int draw_mode);
void ged_obol_notify_source_inputs_changed(struct ged *gedp,
    BObolViewController *excluded_controller = NULL);

/* Additional cross-unit helpers defined in draw_obol_progressive.cpp */
int ged_obol_publish_deferred_root_proxy(struct ged *gedp,
    struct ged_view_context *view_ctx,
    const char *path,
    const char *source_instance_key,
    int draw_mode);
void ged_obol_progressive_autoview_clear(
    ged_obol_progressive_provider_data *data);
int ged_obol_progressive_autoview_apply(
    ged_obol_progressive_provider_data *data);
int ged_obol_progressive_autoview_arm(
    ged_obol_progressive_provider_data *data,
    fastf_t factor,
    int include_shared_views);
void ged_obol_retire_all_deferred_jobs(
    ged_obol_progressive_provider_data *data);
void ged_obol_cleanup_retired_jobs(
    ged_obol_progressive_provider_data *data);
int ged_obol_start_deferred_realization(
    ged_obol_progressive_provider_data *data,
    BObolViewController *controller, int drawMode);

#endif /* LIBGED_DRAW_OBOL_PROGRESSIVE_PRIVATE_HPP */
