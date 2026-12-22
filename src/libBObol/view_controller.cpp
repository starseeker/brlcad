/*                 V I E W _ C O N T R O L L E R . C P P
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 */

#include "common.h"

#include "bu/assert.h"
#include "bu/log.h"
#include "bu/str.h"
#include "bu/datetime.h"

#include "bv.h"
#include "BObol/BDatabaseSource.h"
#include "BObol/BEditPreview.h"
#include "BObol/BHUDLabelOverlay.h"
#include "BObol/BLineLayerOverlay.h"
#include "BObol/BLodService.h"
#include "BObol/BLodUpdateAction.h"
#include "BObol/BMeshLodSubmitAction.h"
#include "BObol/BPickDetail.h"
#include "BObol/BSceneController.h"
#include "BObol/BViewAttachment.h"
#include "BObol/BViewController.h"
#include "BObol/BViewLod.h"
#include "BObol/BViewStore.h"
#include "cad_assembly_private.h"
#include "lod_coordinator_private.h"
#include "lod_control_private.h"
#include "lod_result_authentication_private.h"
#include "retained_allocation_private.h"
#include "view_controller_private.h"
#include "raytrace.h"
#include "rt/view.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <cstdint>
#include <limits>
#include <memory>
#include <mutex>
#include <queue>
#include <string>
#include <string.h>
#include <type_traits>
#include <unordered_map>
#include <utility>
#include <vector>

#include <Inventor/SbName.h>
#include <Inventor/SbPlane.h>
#include <Inventor/SoDB.h>
#include <Inventor/nodes/SoCamera.h>
#include <Inventor/nodes/SoClipPlane.h>
#include <Inventor/nodes/SoDepthBuffer.h>
#include <Inventor/nodes/SoDirectionalLight.h>
#include <Inventor/nodes/SoEnvironment.h>
#include <Inventor/nodes/SoGroup.h>
#include <Inventor/nodes/SoLight.h>
#include <Inventor/nodes/SoLightModel.h>
#include <Inventor/nodes/SoOrthographicCamera.h>
#include <Inventor/nodes/SoPointLight.h>
#include <Inventor/nodes/SoSpotLight.h>
#include <Inventor/nodes/SoPerspectiveCamera.h>
#include <Inventor/nodes/SoSeparator.h>

std::vector<SoBRLDatabaseSource *> controller_render_database_sources(
    const BObolViewController *controller);
std::vector<SoBRLDatabaseSource *> controller_render_database_source_roots(
    const BObolViewController *controller);

namespace {

/* Result publication runs on the host thread and yields between 256-result
 * atomic batches.  Give a quiet pump one bounded 16 ms owner-thread slice: a
 * smaller slice serialized a large ready queue behind a much more expensive
 * full-scene render after every few hundred results.  Active input remains
 * interruptible at every batch boundary, and the service's independent byte,
 * task, and result limits continue to bound resource use. */
constexpr uint64_t controller_default_lod_apply_microseconds = 16000;

static_assert(
    static_cast<int>(BObolLodCapacitySearchCertificate::Phase::INACTIVE) ==
	BOBOL_LOD_CAPACITY_SEARCH_INACTIVE &&
    static_cast<int>(BObolLodCapacitySearchCertificate::Phase::ALLOCATING) ==
	BOBOL_LOD_CAPACITY_SEARCH_ALLOCATING &&
    static_cast<int>(BObolLodCapacitySearchCertificate::Phase::PRESENTING) ==
	BOBOL_LOD_CAPACITY_SEARCH_PRESENTING &&
    static_cast<int>(BObolLodCapacitySearchCertificate::Phase::MEASURING) ==
	BOBOL_LOD_CAPACITY_SEARCH_MEASURING &&
    static_cast<int>(BObolLodCapacitySearchCertificate::Phase::TERMINAL) ==
	BOBOL_LOD_CAPACITY_SEARCH_TERMINAL,
    "public and private capacity-search phases must agree");
static_assert(
    static_cast<int>(BObolLodCapacitySearchCertificate::Goal::STEADY) ==
	BOBOL_LOD_CAPACITY_SEARCH_STEADY &&
    static_cast<int>(BObolLodCapacitySearchCertificate::Goal::STATIC) ==
	BOBOL_LOD_CAPACITY_SEARCH_STATIC,
    "public and private capacity-search goals must agree");

}

BObolProgressiveOptions::BObolProgressiveOptions(void) :
    /* maxLodResults caps results applied per frame pump.  It is now applied in
     * batched single-scene traversals (see processPendingLodResults) and still
     * bounded by maxLodApplyMicroseconds.  The inner atomic quantum is kept
     * small enough for that time budget to be meaningful; this outer ceiling
     * permits several cheap quanta in one pump. */
    maxLodResults(2048),
    maxLodApplyMicroseconds(controller_default_lod_apply_microseconds),
    maxProviders(0),
    /* The microsecond limit is the responsiveness contract.  A 64-item
     * ceiling forced one 16 ms timer turn per batch even when merging a batch
     * took only microseconds, producing a visible many-thousand-leaf replay.
     * Keep a generous safety ceiling and let the measured 4 ms budget govern
     * ordinary pumping. */
    maxProviderItems(4096),
    /* A quiet, fast endpoint may use the whole 8 ms discovery slice.  The
     * provider pacing policy below restores the 4 ms input/software cap from
     * measured presentation state; explicit caller options remain exact. */
    maxProviderMicroseconds(8000),
    forceTerminalLodRefinement(FALSE)
{
}

BObolProgressiveStatus::BObolProgressiveStatus(void)
{
    this->clear();
}

BObolHostWorkSnapshot::BObolHostWorkSnapshot(void) :
    revision(0),
    renderRevision(0),
    flags(BOBOL_HOST_WORK_NONE)
{
}

SbBool
BObolHostWorkSnapshot::pumpPending(void) const
{
    return (this->flags & BOBOL_HOST_WORK_PUMP) ? TRUE : FALSE;
}

SbBool
BObolHostWorkSnapshot::renderPending(void) const
{
    return (this->flags & BOBOL_HOST_WORK_RENDER) ? TRUE : FALSE;
}

SbBool
BObolHostWorkSnapshot::capacitySampleRequested(void) const
{
    return (this->flags & BOBOL_HOST_WORK_CAPACITY_SAMPLE) ? TRUE : FALSE;
}

SbBool
BObolHostWorkSnapshot::frameClaimed(void) const
{
    return (this->flags & BOBOL_HOST_WORK_FRAME_CLAIMED) ? TRUE : FALSE;
}

SbBool
BObolHostWorkSnapshot::capacitySampleClaimed(void) const
{
    return (this->flags & BOBOL_HOST_WORK_CAPACITY_SAMPLE_CLAIMED) ?
	TRUE : FALSE;
}

void
BObolProgressiveStatus::clear(void)
{
    this->providerCount = 0;
    this->providerAdvanced = 0;
    this->lodResultsProcessed = 0;
    this->lodResultsApplied = 0;
    this->submitted = 0;
    this->alreadyCached = 0;
    this->expanded = 0;
    this->existing = 0;
    this->remaining = 0;
    this->proxyPublished = 0;
    this->metadataApplied = 0;
    this->pendingTasks = 0;
    this->inFlight = 0;
    this->queuedResults = 0;
    this->queuedCacheWrites = 0;
    this->sourcePreparationCompletedUnits = 0;
    this->sourcePreparationTotalUnits = 0;
    this->sourceAvailabilityChanged = 0;
    this->changed = 0;
    this->hasMore = 0;
}


static void
controller_append_database_source_unique(
    std::vector<SoBRLDatabaseSource *> &sources,
    SoBRLDatabaseSource *source)
{
    if (!source)
	return;

    const SbString sourceInstance = source->instanceKey.getValue();
    const SbString sourcePath = source->path.getValue();
    const int sourceDrawMode = source->drawMode.getValue();
    struct db_i *sourceDbip = source->getDatabase();

    for (size_t i = 0; i < sources.size(); i++) {
	SoBRLDatabaseSource *existing = sources[i];
	if (!existing)
	    continue;
	if (existing == source)
	    return;

	const SbString existingInstance = existing->instanceKey.getValue();
	if (sourceInstance.getLength() > 0 &&
	    existingInstance.getLength() > 0 &&
	    bu_strcmp(sourceInstance.getString(),
		   existingInstance.getString()) == 0)
	    return;

	if (sourcePath.getLength() > 0 &&
	    existing->path.getValue().getLength() > 0 &&
	    sourceDbip == existing->getDatabase() &&
	    sourceDrawMode == existing->drawMode.getValue() &&
	    bu_strcmp(sourcePath.getString(),
		   existing->path.getValue().getString()) == 0)
	    return;
    }

    sources.push_back(source);
}

static void
controller_collect_database_sources(SoNode *node,
				    std::vector<SoBRLDatabaseSource *> &sources)
{
    if (!node)
	return;

    if (node->isOfType(SoBRLDatabaseSource::getClassTypeId())) {
	SoBRLDatabaseSource *source = static_cast<SoBRLDatabaseSource *>(node);
	if (std::find(sources.begin(), sources.end(), source) == sources.end())
	    sources.push_back(source);
    }

    if (!node->isOfType(SoGroup::getClassTypeId()))
	return;

    SoGroup *group = static_cast<SoGroup *>(node);
    for (int i = 0; i < group->getNumChildren(); i++)
	controller_collect_database_sources(group->getChild(i), sources);
}

static void
controller_collect_database_source_roots(
    SoNode *node,
    std::vector<SoBRLDatabaseSource *> &sources)
{
    if (!node)
	return;

    if (node->isOfType(SoBRLDatabaseSource::getClassTypeId())) {
	SoBRLDatabaseSource *source = static_cast<SoBRLDatabaseSource *>(node);
	controller_append_database_source_unique(sources, source);
	return;
    }

    if (!node->isOfType(SoGroup::getClassTypeId()))
	return;

    SoGroup *group = static_cast<SoGroup *>(node);
    for (int i = 0; i < group->getNumChildren(); i++)
	controller_collect_database_source_roots(group->getChild(i), sources);
}

std::vector<SoBRLDatabaseSource *>
controller_render_database_source_roots(
    const BObolViewController *controller)
{
    std::vector<SoBRLDatabaseSource *> sources;
    if (!controller)
	return sources;

    SoNode *root = controller->getRenderSceneRoot();
    if (!root)
	root = controller->getSceneRoot();
    controller_collect_database_source_roots(root, sources);
    if (!sources.empty())
	return sources;

    const int sourceCount = controller->getDatabaseSourceCount();
    for (int i = 0; i < sourceCount; i++) {
	SoBRLDatabaseSource *source = controller->getDatabaseSource(i);
	controller_append_database_source_unique(sources, source);
    }

    return sources;
}

/* A compact producer publishes its final expected population before all leaf
 * batches reach the owner thread.  Exact inventory deltas are sufficient
 * while that append-only stream is growing; rescanning the complete prefix
 * after every delta makes cold discovery quadratic in the number of batches.
 * The final equality is the producer witness which permits one authoritative
 * all-source coverage pass. */
bool
controller_lod_compact_inventory_incomplete(
    const std::vector<SoBRLDatabaseSource *> &sources)
{
    for (SoBRLDatabaseSource *source : sources) {
	/* A failed producer retains its advertised count as geometry debt,
	 * but has no enabled discovery edge. Live providers remain pending in
	 * the availability ledger independently of this inventory check. */
	if (!source || source->realizationStatus.getValue() ==
		SoBRLDatabaseSource::FAILED)
	    continue;
	if (source->hasCompactOverviewPlaceholder())
	    return true;
	const size_t expected = source->getCompactExpectedInstanceCount();
	if (!expected)
	    continue;
	const int currentCount = source->getCompactInstanceCount();
	const size_t current = currentCount > 0 ?
	    static_cast<size_t>(currentCount) : 0;
	if (current < expected)
	    return true;
    }
    return false;
}

/* Source preparation may contain work which cannot append another compact
 * occurrence (for example, deferred semantic metadata or cleanup of a staging
 * lease).  Once every live compact root has certified and published its exact
 * occurrence population, the framebuffer's structural histogram is a stable
 * population proof even though the broader provider transaction is still
 * pending.  This weaker proof may start nonterminal point classification and
 * mesh repair; terminal coverage and terminal proxies continue to require the
 * stronger all-provider-settled witness. */
bool
controller_lod_structural_population_settled(
    const std::vector<SoBRLDatabaseSource *> &sources,
    bool externalProducersSettled)
{
    if (externalProducersSettled)
	return true;

    bool observedLiveCompactSource = false;
    for (const SoBRLDatabaseSource *source : sources) {
	if (!source || source->realizationStatus.getValue() ==
		SoBRLDatabaseSource::FAILED)
	    continue;
	if (!source->isCompactOccurrenceRegistry() ||
	    !source->hasCompleteCompactInstancePopulation())
	    return false;
	observedLiveCompactSource = true;
    }
    return observedLiveCompactSource;
}

std::vector<SoBRLDatabaseSource *>
controller_render_database_sources(const BObolViewController *controller)
{
    std::vector<SoBRLDatabaseSource *> sources;
    if (!controller)
	return sources;

    SoNode *root = controller->getRenderSceneRoot();
    if (!root)
	root = controller->getSceneRoot();
    controller_collect_database_sources(root, sources);
    if (!sources.empty())
	return sources;

    const int sourceCount = controller->getDatabaseSourceCount();
    for (int i = 0; i < sourceCount; i++) {
	SoBRLDatabaseSource *source = controller->getDatabaseSource(i);
	if (source && std::find(sources.begin(), sources.end(), source) ==
	    sources.end())
	    sources.push_back(source);
    }

    return sources;
}

BObolLodPresentationPolicy::Population
controller_lod_presentation_population(const BObolViewLodState *state,
	uint64_t sceneDomainRevision)
{
    BObolLodPresentationPolicy::Population population;
    population.available = state != NULL;
    population.sceneDomainRevision = sceneDomainRevision;
    return population;
}


BObolLodSourceSnapshotSet
controller_lod_source_signature(const BObolViewController *controller)
{
    BObolLodSourceSnapshotSet::Sources snapshots;

    if (!controller)
	return BObolLodSourceSnapshotSet(std::move(snapshots));

    std::vector<SoBRLDatabaseSource *> sources =
	controller_render_database_sources(controller);
    BObolViewLodState *viewState = controller->getViewLodState();
    for (size_t i = 0; i < sources.size(); i++) {
	SoBRLDatabaseSource *source = sources[i];
	if (!source || !source->getDatabase())
	    continue;
	if (viewState)
	    (void)viewState->synchronizeResidentCadProgressiveSource(source);
	const SbBool hasCurrentCompactTargets =
	    source->hasDisplayLodTargets();
	const SbBool hasCurrentRealizedMesh =
	    source->realizationStatus.getValue() ==
		SoBRLDatabaseSource::REALIZED &&
	    !source->needsRealization() &&
	    source->hasRealizedMeshGeometry();
	if (getenv("BOBOL_LOD_TRACE_SOURCE_CONTRACT")) {
	    static std::atomic<unsigned int> traceCount(0);
	    const unsigned int traceIndex = traceCount.fetch_add(1);
	    if (traceIndex < 64)
		bu_log("BObol LoD source contract path=%s compact=%d "
		       "entries=%d targets_current=%d requests_current=%d "
		       "resident_progressive=%zu realized_mesh_current=%d "
		       "status=%d needs_realization=%d source_revision=%u "
		       "inputs_revision=%u lod_revision=%llu\n",
		       source->path.getValue().getString(),
		       source->hasCompactInstanceIndex() ? 1 : 0,
		       source->getCompactInstanceCount(),
		       hasCurrentCompactTargets ? 1 : 0,
		       source->hasDisplayMeshLodRequests() ? 1 : 0,
		       source->getDisplayResidentProgressiveGeometryCount(),
		       hasCurrentRealizedMesh ? 1 : 0,
		       source->realizationStatus.getValue(),
		       source->needsRealization() ? 1 : 0,
		       source->sourceRevision.getValue(),
		       source->inputsRevision.getValue(),
		       static_cast<unsigned long long>(
			   source->getDisplayMeshLodRevision()));
	}
	/*
	 * A provider request is published only after the stream merge validates
	 * the detached/live source epoch.  Resident progressive parts are already
	 * immutable and require no provider epoch.  Both are therefore ready for
	 * view planning while source-wide realization is still running.  Requiring
	 * terminal realization here serializes cold work behind complete leaf
	 * discovery and strands native progressive wire at its minimum cut.
	 */
	if (!controller_lod_source_has_planning_contract(source))
	    continue;

	BObolLodSourceSnapshot snapshot;
	snapshot.source = source;
	snapshot.database = source->getDatabase();
	snapshot.routingId.set(source->getCompactSourceRoutingId());
	snapshot.inventoryRevision.set(source->getDisplayMeshLodRevision());
	snapshot.visibilityRevision =
	    source->getDisplayMeshLodVisibilityRevision();
	snapshot.databaseId = controller_database_id(source->getDatabase());
	snapshot.path = source->path.getValue();
	snapshot.drawMode = source->drawMode.getValue();
	snapshot.representationMode = source->representationMode.getValue();
	snapshot.visible = source->visible.getValue();
	snapshot.lodBotThreshold = source->lodBotThreshold.getValue();
	snapshot.sourceRevision = source->sourceRevision.getValue();
	snapshot.inputsRevision = source->inputsRevision.getValue();
	snapshots.push_back(std::move(snapshot));
    }

    return BObolLodSourceSnapshotSet(std::move(snapshots));
}

SbBool
BObolViewController::publishPendingLodSourceRevision(void)
{
    return this->d->observeLodSources(controller_lod_source_signature(this)) ?
	TRUE : FALSE;
}

void
BObolViewController::lodResultReadyCB(
    BObolLodService *service, void *userData)
{
    BObolViewController *controller =
	static_cast<BObolViewController *>(userData);
    if (!controller || !service)
	return;

    /* A result-ready notification may already be in flight when a service is
     * replaced.  The old service owns no successor transition. */
    if (service != controller->d->lodService)
	return;

    const uint64_t generation = controller->d->lodActiveGeneration;
    const uint64_t consumerId =
	controller->d->residentMeshConsumerId();
    const bool generationReady = generation != 0 &&
	service->queuedResultCountForGeneration(generation) > 0;

    /* An explicitly begun generation remains a valid manual workflow when
     * auto-submit is disabled.  Resident compaction is automatic policy work,
     * however, and must not resurrect the pump after policy retirement. */
    const bool compactionReady =
	controller->automaticLodControlEnabled() &&
	service->queuedResidentMeshCompactionResultCountForDiagnostics(
	    consumerId) > 0;
    /* Reclaiming an asset which no consumer still demands deliberately
     * produces no drawable compaction result.  It does, however, advance the
     * admission epoch and may unblock a memory-limited current asset.  Keep
     * this comparison atomic: result-ready callbacks execute on a worker
     * thread while the presentation owner advances the observation cursor. */
    const bool residentCapacityReady =
	controller->automaticLodControlEnabled() &&
	service->residentMeshAdmissionRevision() !=
	    controller->d->lodResidentAdmissionRevision.load(
		std::memory_order_acquire);
    if (!generationReady && !compactionReady && !residentCapacityReady)
	return;

    if (generationReady)
	controller->d->lodAvailabilityLedger.noteResultQueueReady(bu_gettime());
    controller->publishProgressiveWorkPending();
}

void
BObolViewController::setLodService(BObolLodService *service)
{
    if (this->d->lodService == service)
	return;

    this->d->resetLodViewQualityHistory();
    this->cancelActiveLodGeneration();
    if (this->d->lodService) {
	this->d->lodService->releaseResidentMeshConsumer(
	    this->d->residentMeshConsumerId());
	if (this->d->lodResultSubscriberId != 0)
	    this->d->lodService->unsubscribeResultReady(
		this->d->lodResultSubscriberId);
    }

    this->d->lodService = service;
    const bool automaticLod =
	this->automaticLodControlEnabled() != FALSE;
    this->d->lodCoveragePolicy.setRequired(
	service && automaticLod);
    this->d->lodResultSubscriberId = 0;
    this->d->lodAvailabilityLedger.resetResultQueueObservation();
    this->d->lodActiveGeneration = 0;
    this->d->rewindLodSubmissionCursor();
    this->d->lodSubmissionPass.retire();
    this->d->lodSubmissionIntent.reset();
    this->d->lodViewDemandPolicy.reset();
    this->d->lodInteractionSession.resetStart();
    this->d->lodPublicationScheduler.resetContinuity();
    this->d->lodPlanningObligations.reset();
    this->d->lodAvailabilityLedger.resetResidentGrowth();
    this->d->lodAvailabilityLedger.commitInventoryDelta();
    this->d->lodFrameBudget.revokeDiscreteTrial();
    this->d->lodStaticQualityTrial.reset();
    this->d->lodCoveragePolicy.reset();
    if (service && automaticLod)
	this->d->lodCoveragePolicy.activate(true);
    this->d->resetRetainedPassAnnotations();
    this->d->lodStructuralRepair.reset();
    this->d->applyAdmissionEvidenceAction(
        BObolLodAdmissionPlanner::EvidenceAction::INVALIDATE_CAPACITY_MEASUREMENT);
    this->d->applyAdmissionEvidenceAction(
        BObolLodAdmissionPlanner::EvidenceAction::CLEAR_RETAINED_QUALITY_FLOOR);
    this->d->advanceAdmissionRevision(
        BObolLodAdmissionRevisionDomain::CAPACITY);
    this->d->applyAdmissionEvidenceAction(
        BObolLodAdmissionPlanner::EvidenceAction::RESET_CAPACITY_OVERLOAD);
    this->d->lodInteractionSession.clearMotionFrameGate();
    this->d->lodLastSubmittedViewRevision.reset();
    this->d->lodLastSubmittedPolicyRevision.reset();
    this->d->lodSourceEvidence.reset();
    this->d->lodSubmissionDelta.reset();
    this->d->applyAdmissionEvidenceAction(
        BObolLodAdmissionPlanner::EvidenceAction::RESET_RESOURCE_SERVICE);
    this->d->applyAdmissionEvidenceAction(
        BObolLodAdmissionPlanner::EvidenceAction::CANCEL_HEADROOM_RETRY);
    this->d->lodResidentAdmissionRevision.store(
	service ? service->residentMeshAdmissionRevision() : 0,
	std::memory_order_release);
    this->d->lodResidentAdmissionRetryRevision = 0;
    this->d->lodCompactionPolicy.resetForServiceChange(
	service != NULL, bu_gettime(), 750000);
    this->d->lodPresentationTransaction.reset();
    this->d->lodRefinementNotBeforeMicroseconds = 0;
    this->d->lodPublicationScheduler.retireInterruptedReplay();
    this->d->resetExactPresentationFrame();

    if (this->d->lodService)
	this->d->lodResultSubscriberId =
	    this->d->lodService->subscribeResultReady(
		BObolViewController::lodResultReadyCB, this);

    (void)this->synchronizeAutomaticLodControl();
}

uint64_t
BObolViewController::beginLodGeneration(void)
{
    if (!this->d->lodService || !this->d->lodService->isRunning())
	return 0;
    this->cancelActiveLodGeneration();
    this->d->lodActiveGeneration =
	this->d->lodService->beginGeneration();
    this->d->lodAvailabilityLedger.resetResultQueueObservation();
    return this->d->lodActiveGeneration;
}

void
BObolViewController::resetDiscoveryPointProxyFloor(SbBool requestFrame)
{
    const float oldEffective = std::max(
	this->d->lodPresentationPointProxyPixelThreshold,
	this->d->lodDiscoveryPointProxyPixelThreshold);
    this->d->publishCadDiscoveryPointProxyThreshold(
	BObolViewController::Impl::POINT_PROXY_PIXEL_THRESHOLD_MINIMUM);
    this->d->lodPublicationScheduler.retirePointAdmissionFrame();
    if (requestFrame && this->automaticLodControlEnabled() &&
	this->d->lodPresentationPointProxyPixelThreshold + 1.0e-6f <
	    oldEffective) {
	this->requestLodCapacityRender("lod-discovery-point-reset");
    }
}

void
BObolViewController::cancelActiveLodGeneration(void)
{
    this->d->resetLodState(
	BObolLodCoordinator::LodResetScope::GENERATION_CANCEL);
    this->d->resetCadPresentationLimits();
    this->resetDiscoveryPointProxyFloor(FALSE);
    if (this->d->viewAttachment &&
	this->d->viewAttachment->getViewLodState())
	this->d->publishCadCameraMotionFrameReuse(FALSE);
    this->d->resetExactPresentationFrame();
}

SbBool
BObolViewController::lodViewPolicyEnabled(void) const
{
    if (!this->d->viewAttachment)
	return FALSE;

    struct bv_lod_policy policy;
    bv_lod_policy_init(&policy);
    this->d->viewAttachment->getLodPolicy(&policy);
    return policy.policy != BV_LOD_OFF && policy.mesh_enabled ? TRUE : FALSE;
}

SbBool
BObolViewController::automaticLodControlEnabled(void) const
{
    return this->d->lodAutoSubmit && this->lodViewPolicyEnabled() ?
	TRUE : FALSE;
}

SbBool
BObolViewController::synchronizeAutomaticLodControl(void)
{
    const bool coverageWasRequired =
	this->d->lodCoveragePolicy.required();
    const bool automatic = this->automaticLodControlEnabled() != FALSE;
    const bool coverageRequired = automatic && this->d->lodService;
    this->d->lodCoveragePolicy.setRequired(coverageRequired);
    if (!automatic) {
	this->retireAutomaticLodControl();
	return FALSE;
    }
    if (coverageRequired && !coverageWasRequired) {
	this->d->clearLodConvergenceCandidates();
	this->d->lodCoveragePolicy.activate(true);
    }
    return TRUE;
}

void
BObolViewController::retireAutomaticLodControl(void)
{
    this->d->retireAutomaticLodControl();
    this->retireLodCapacityRenderRequest();
    BU_ASSERT(this->d->automaticLodControlRetired() &&
	!this->getHostWorkSnapshot().capacitySampleRequested());
    BObolViewLodState *viewState = this->d->viewAttachment ?
	this->d->viewAttachment->getViewLodState() : NULL;
    if (viewState)
	viewState->setCadPresentationCameraMotionFrameReuse(FALSE);

    /* The shared pump also owns database realization.  Clear its old LoD
     * edge only when no independent provider or overview placeholder still
     * owes work. */
    if (!this->computePendingPumpWork())
	this->clearProgressiveWorkPending();
}

void
BObolViewController::invalidateDatabaseSourceLodState(void)
{
    this->d->resetLodViewQualityHistory();
    this->cancelActiveLodGeneration();
    /* Source replacement retires every routing/index identity used by the
     * completed view census and projection cache.  cancelActiveLodGeneration
     * deliberately preserves those camera facts for ordinary generation
     * changes, but it also clears the submitted-source snapshots.  Without
     * clearing the source-keyed evidence here, the replacement source is
     * admitted as an initial contract and its visible count is added to the
     * retired source's count (for example, six occurrences become twelve).
     * Begin one fresh authoritative coverage pass for the new inventory. */
    this->d->clearLodConvergenceCandidates();
    this->d->lodProjectedDemandCache.clear();
    this->d->lodCoveragePolicy.reset();
    if (this->synchronizeAutomaticLodControl() && this->d->lodService)
	this->d->lodCoveragePolicy.activate(true);
    this->d->resetLodConvergenceFraction();
    if (this->d->viewAttachment)
	this->d->viewAttachment->clearViewLodState();
}

BObolLodService *
BObolViewController::getLodService(void) const
{
    return this->d->lodService;
}

BObolLodService *
BObolViewController::ensureManagedLodService(size_t workerCount)
{
    if (workerCount == 0)
	workerCount = 1;
    if (!this->d->managedLodService) {
	this->d->managedLodService =
	    controller_acquire_managed_lod_service(workerCount);
	if (!this->d->managedLodService)
	    return NULL;
    } else if (!this->d->managedLodService->isRunning()) {
	if (!this->d->managedLodService->start(workerCount, TRUE))
	    return NULL;
    } else if (!this->d->managedLodService->ensureWorkerCount(workerCount)) {
	return NULL;
    }
    this->d->managedLodWorkerCount =
	this->d->managedLodService->workerCountForDiagnostics();
    this->setLodService(this->d->managedLodService.get());
    return this->d->managedLodService.get();
}

void
BObolViewController::stopManagedLodService(void)
{
    this->setLodAutoSubmit(FALSE);
    if (this->d->lodService == this->d->managedLodService.get())
	this->setLodService(NULL);
    this->d->managedLodService.reset();
    this->d->managedLodWorkerCount = 0;
}

size_t
BObolViewController::getManagedLodWorkerCount(void) const
{
    if (this->d->managedLodService)
	return this->d->managedLodService->workerCountForDiagnostics();
    return this->d->managedLodWorkerCount;
}

void
BObolViewController::setLodAutoSubmit(SbBool enabled)
{
    const SbBool requested = enabled ? TRUE : FALSE;
    if (this->d->lodAutoSubmit == requested)
	return;
    this->d->resetLodViewQualityHistory();
    this->d->lodAutoSubmit = requested;
    this->d->lodStaticQualityTrial.reset();
    if (this->synchronizeAutomaticLodControl()) {
	this->requestLodCapacityRender("lod-auto-submit");
    }
}

SbBool
BObolViewController::isLodAutoSubmitEnabled(void) const
{
    return this->d->lodAutoSubmit;
}

void
BObolViewController::setLodForcedCut(int cut)
{
    if (cut < 0)
	cut = 0;

    if (this->d->lodForcedCut && *this->d->lodForcedCut == cut)
	return;

    this->d->resetLodViewQualityHistory();
    this->d->lodForcedCut = cut;
    this->advanceLodPolicyRevision();
    this->requestLodCapacityRender("lod-policy");
}

void
BObolViewController::clearLodForcedCut(void)
{
    if (!this->d->lodForcedCut)
	return;

    this->d->resetLodViewQualityHistory();
    this->d->lodForcedCut.reset();
    this->advanceLodPolicyRevision();
    this->requestLodCapacityRender("lod-policy");
}

SbBool
BObolViewController::hasLodForcedCut(void) const
{
    return this->d->lodForcedCut.has_value() ? TRUE : FALSE;
}

int
BObolViewController::getLodForcedCut(void) const
{
    return this->d->lodForcedCut.value_or(0);
}

void
BObolViewController::setExactFullDetailBudget(uint64_t maxFaceCount,
						uint64_t maxPointCount)
{
    this->d->maxExactFullDetailFaceCount = maxFaceCount;
    this->d->maxExactFullDetailPointCount = maxPointCount;
}

uint64_t
BObolViewController::getMaxExactFullDetailFaceCount(void) const
{
    return this->d->maxExactFullDetailFaceCount;
}

uint64_t
BObolViewController::getMaxExactFullDetailPointCount(void) const
{
    return this->d->maxExactFullDetailPointCount;
}


SbBool
BObolViewController::hasPendingLodResults(void) const
{
    if (!this->d->lodService || this->d->lodActiveGeneration == 0)
	return FALSE;
    return this->d->lodService->queuedResultCountForGeneration(
	this->d->lodActiveGeneration) != 0 ? TRUE : FALSE;
}

SbBool
BObolViewController::hasPendingLodSubmissions(void) const
{
    return this->d->lodSubmissionPass.active();
}

SbBool
BObolViewController::hasPendingLodRefinementFrame(void) const
{
    /* Report only work whose next transition is a completed presentation.
     * Allocation-stage handoff and capacity certificates are planning debt;
     * classifying them as frame debt repaints an unchanged population and can
     * hide a missing producer.  Budget, point, headroom, and presentation-
     * stage handoff probes do require a frame and remain level triggered. */
    return this->d->lodPresentationFramePending() ? TRUE : FALSE;
}

size_t
BObolViewController::processPendingLodResults(size_t maxResults,
	uint64_t maxMicroseconds)
{
    if (!this->d->lodService)
	return 0;

    if (!this->hasPendingLodResults() &&
	this->d->lodService->queuedResultCountForGeneration(
	    this->d->lodActiveGeneration) == 0) {
	this->synchronizeProgressiveWorkPending();
	return 0;
    }

    if (maxMicroseconds == 0) {
	(void)this->applyLodResults(this->d->lodService, maxResults);
	this->synchronizeProgressiveWorkPending();
	return this->d->lastLodResultCount;
    }

    /*
     * Apply drained results in batches to amortize queue synchronization and
     * payload-journal publication.  The time check happens only between these
     * atomic calls, so a 2048-result quiet quantum made the nominal 4 ms
     * contract ineffective (50k GUI traces measured individual applications
     * above 35 ms).  Keep a 256-result atomic quantum, but honor the outer
     * time contract between quanta.  Immutable sparse part publication and
     * adaptive frame batching now bound the deferred renderer update; forcing
     * one timer turn per quantum left a full 2048-result queue idle while the
     * workers were back-pressured.
     *
     * A first useful mesh still yields after one quantum so the user sees it
     * before later generations.  A refinement barrier whose publication
     * deadline is still pending instead belongs to the current coalescing
     * transaction: stopping there would publish one result per frame and
     * serially starve a large result queue.  Explicit callers which pass a
     * zero time budget retain the unbounded drain path above.
     */
    static const size_t apply_batch = 256;
    static const size_t apply_byte_budget = 8u * 1024u * 1024u;
    size_t processed = 0;
    unsigned int matched = 0;
    unsigned int applied = 0;
    unsigned int rejected = 0;
    unsigned int unmatched = 0;
    SbString diagnostics;
    const int64_t started = bu_gettime();
    const bool firstUsefulCoverage =
	this->getActiveLodMeshPayloadCount() == 0;
    while (maxResults == 0 || processed < maxResults) {
	size_t batch = apply_batch;
	if (maxResults != 0) {
	    const size_t remaining = maxResults - processed;
	    if (remaining < batch)
		batch = remaining;
	}
	(void)this->applyLodResults(
	    this->d->lodService, batch, apply_byte_budget);
	if (this->d->lastLodResultCount == 0)
	    break;
	processed += this->d->lastLodResultCount;
	matched += this->d->lastLodMatchedResultCount;
	applied += this->d->lastLodAppliedResultCount;
	rejected += this->d->lastLodRejectedResultCount;
	unmatched += this->d->lastLodUnmatchedResultCount;
	if (this->d->lastLodDiagnostics.getLength() > 0) {
	    if (diagnostics.getLength() > 0)
		diagnostics += "\n";
	    diagnostics += this->d->lastLodDiagnostics;
	}
	const bool awaitingPublicationDeadline =
	    this->d->lodPresentationTransaction.barrierPending() &&
	    this->d->lodPresentationTransaction.publicationAwaitingFrameRequest();
	if (firstUsefulCoverage ||
	    (this->d->lodPresentationTransaction.barrierPending() &&
	     !awaitingPublicationDeadline))
	    break;
	const int64_t now = bu_gettime();
	if (now < started ||
	    static_cast<uint64_t>(now - started) >= maxMicroseconds)
	    break;
    }
    this->d->lastLodResultCount = processed;
    this->d->lastLodMatchedResultCount = matched;
    this->d->lastLodAppliedResultCount = applied;
    this->d->lastLodRejectedResultCount = rejected;
    this->d->lastLodUnmatchedResultCount = unmatched;
    this->d->lastLodDiagnostics = diagnostics;
    this->synchronizeProgressiveWorkPending();
    return processed;
}


uint64_t
BObolViewController::getLodViewRevision(void) const
{
    return this->d->lodViewRevision.value();
}

void
BObolViewController::setViewLodPolicy(const struct bv_lod_policy *policy)
{
    if (!policy)
	return;
    struct bv_lod_policy next = *policy;
    bv_lod_policy_sanitize(&next);
    struct bv_lod_policy previous;
    this->d->viewAttachment->getLodPolicy(&previous);
    if (bv_lod_policy_equal(&previous, &next))
	return;

    const uint64_t revision = bobol_identity_successor_or_terminate(
	this->getLodPolicyRevision());
    this->d->viewAttachment->setLodPolicy(&next);
    /* A live policy and its control consequences are one input edge.
     * Clearing first in the adapter exposed new demand under the old epoch.
     * Preserve the drawing when automatic detail is disabled; enabling either
     * adaptive representation retires the old view-local selection. */
    if (next.policy != BV_LOD_OFF &&
	(next.mesh_enabled || next.csg_enabled))
	this->clearViewLodState();
    this->setLodPolicyRevision(revision);
}

void
BObolViewController::setLodPolicyRevision(uint64_t revision)
{
    uint64_t newRevision = revision == 0 ? 1 : revision;
    if (this->d->lodPolicyRevision.value() == newRevision)
	return;
    this->d->resetLodViewQualityHistory();
    this->d->setAdmissionPolicyRevision(newRevision);
    this->d->lodStaticQualityTrial.reset();
    if (!this->synchronizeAutomaticLodControl()) {
	this->requestPresentationRender("lod-policy");
	return;
    }
    this->d->applyAdmissionEvidenceAction(
        BObolLodAdmissionPlanner::EvidenceAction::CANCEL_HEADROOM_RETRY);
    /*
     * A quality-policy revision changes the requested PoP cut, not camera
     * visibility.  Retain the last complete current-view denominator until a
     * camera or source-inventory revision invalidates it.  Clearing it here
     * let the quiet transition report a 50k scene converged with a zero
     * visible target while its unsatisfied-frontier fast path deliberately
     * skipped another full visibility scan.
     */
    this->d->resetLodConvergenceFraction();
    this->d->applyAdmissionEvidenceAction(
        BObolLodAdmissionPlanner::EvidenceAction::CLEAR_CAPACITY_LIMIT);
    this->d->applyAdmissionEvidenceAction(
        BObolLodAdmissionPlanner::EvidenceAction::CLEAR_RETAINED_RECOVERY_CEILING);
    this->d->applyAdmissionEvidenceAction(
        BObolLodAdmissionPlanner::EvidenceAction::CLEAR_DEADLINE_CAPACITY_CEILING);
    this->d->applyAdmissionEvidenceAction(
        BObolLodAdmissionPlanner::EvidenceAction::CLEAR_RETAINED_QUALITY_FLOOR);
    this->d->lodPointQualityPhase.reset();
    this->d->applyAdmissionEvidenceAction(
        BObolLodAdmissionPlanner::EvidenceAction::RESET_POINT_PROXY);
    this->requestLodCapacityRender("lod-policy");
}

uint64_t
BObolViewController::getLodPolicyRevision(void) const
{
    return this->d->lodPolicyRevision.value();
}

unsigned int
BObolViewController::getLastLodVisitedMeshCount(void) const
{
    return this->d->lastLodVisitedMeshCount;
}

unsigned int
BObolViewController::getLastLodSubmittedTaskCount(void) const
{
    return this->d->lastLodSubmittedTaskCount;
}

unsigned int
BObolViewController::getLastLodUpdatedCutCount(void) const
{
    return this->d->lastLodUpdatedCutCount;
}

unsigned int
BObolViewController::getLastLodSkippedMeshCount(void) const
{
    return this->d->lastLodSkippedMeshCount;
}

size_t
BObolViewController::getLastLodResultCount(void) const
{
    return this->d->lastLodResultCount;
}

unsigned int
BObolViewController::getLastLodMatchedResultCount(void) const
{
    return this->d->lastLodMatchedResultCount;
}

unsigned int
BObolViewController::getLastLodAppliedResultCount(void) const
{
    return this->d->lastLodAppliedResultCount;
}

unsigned int
BObolViewController::getLastLodRejectedResultCount(void) const
{
    return this->d->lastLodRejectedResultCount;
}

unsigned int
BObolViewController::getLastLodUnmatchedResultCount(void) const
{
    return this->d->lastLodUnmatchedResultCount;
}

const SbString &
BObolViewController::getLastLodDiagnostics(void) const
{
    return this->d->lastLodDiagnostics;
}

size_t
BObolViewController::getActiveLodMeshPayloadCount(void) const
{
    const BObolViewLodState *state =
	this->d->viewAttachment->getViewLodState();
    return state ? state->meshPayloadCount() + state->cadMeshPayloadCount() : 0;
}

size_t
BObolViewController::getActiveLodProxyPayloadCount(int proxyKind) const
{
    const BObolViewLodState *state =
	this->d->viewAttachment->getViewLodState();
    return state ? state->proxyPayloadCount(proxyKind) +
	   state->cadProxyPayloadCount(proxyKind) : 0;
}

size_t
BObolViewController::getActiveLodCadPayloadCount(void) const
{
    const BObolViewLodState *state =
	this->d->viewAttachment->getViewLodState();
    if (!state)
	return 0;
    const size_t payloadCount = state->cadPayloadCount();
    const size_t residentProgressiveCount =
	state->residentCadProgressiveCount();
    return residentProgressiveCount > SIZE_MAX - payloadCount ? SIZE_MAX :
	payloadCount + residentProgressiveCount;
}

void
BObolViewController::syncRenderManager(void)
{
    this->d->renderManager->setSceneGraph(this->getRenderRoot());
    this->d->renderManager->setCamera(this->d->activeCamera);
    this->d->renderManager->setViewportRegion(this->d->viewportRegion);
}

void
BObolViewController::advanceLodViewRevision(void)
{
    const bool automaticLod =
	this->automaticLodControlEnabled() != FALSE;
    this->d->advanceAdmissionRevision(
	BObolLodAdmissionRevisionDomain::VIEW);
    this->d->lodPublicationScheduler.retireInterruptedReplay();
    BObolViewLodState *presentationState =
	this->d->viewAttachment->getViewLodState();
    if (automaticLod && presentationState &&
	presentationState->hasCadPresentationAssemblies())
	this->d->requireExactPresentationFrame();
    else
	this->d->resetExactPresentationFrame();
    this->d->resetRetainedAdmissionQualityProof();
    this->d->lodStaticQualityTrial.reset();
    if (presentationState) {
	presentationState->clearCadOccurrenceTerminalFailures();
	this->d->publishCadProgressiveCeiling(
	    this->d->lodInteractiveProgressiveCeiling);
    }
    this->d->applyAdmissionEvidenceAction(
        BObolLodAdmissionPlanner::EvidenceAction::CANCEL_HEADROOM_RETRY);
    this->d->clearLodConvergenceCandidates();
    this->d->resetLodConvergenceFraction();
    this->d->applyAdmissionEvidenceAction(
        BObolLodAdmissionPlanner::EvidenceAction::CLEAR_CAPACITY_LIMIT);
    this->d->applyAdmissionEvidenceAction(
        BObolLodAdmissionPlanner::EvidenceAction::CLEAR_RETAINED_QUALITY_FLOOR);
    this->d->applyAdmissionEvidenceAction(
        BObolLodAdmissionPlanner::EvidenceAction::CLEAR_RETAINED_RECOVERY_CEILING);
    this->d->applyAdmissionEvidenceAction(
        BObolLodAdmissionPlanner::EvidenceAction::CLEAR_DEADLINE_CAPACITY_CEILING);
    this->d->lodPointQualityPhase.reset();
    this->d->applyAdmissionEvidenceAction(
        BObolLodAdmissionPlanner::EvidenceAction::RESET_POINT_PROXY);
    this->d->lodPresentationPolicy.viewInvalidated();
    this->d->lodPublicationScheduler.clearContinuityHandoff();
    this->d->lodPlanningObligations.retireImportanceCensus();
    this->d->resetDeadlineSafePresentation();
    if (automaticLod) {
	this->d->lodCoveragePolicy.activateViewCensus();
	this->d->lodViewDemandPolicy.refreshForViewRevision(
	    this->d->lodInteractionSession.active() != FALSE);
    } else {
	/* Camera bookkeeping is shared by all retained views, but a controller
	 * with automatic LoD disabled has no automatic consumer.  Some reset
	 * helpers above also publish exact-presentation or capacity debt when
	 * their renderer values change.  Retire the complete automatic domain
	 * transaction after bookkeeping rather than trying to duplicate its list
	 * here.  The caller's ordinary camera repaint remains authoritative. */
	this->retireAutomaticLodControl();
    }
}

void
BObolViewController::advanceLodPolicyRevision(
    LodPolicyTransition transition)
{
    this->d->advanceAdmissionRevision(
	BObolLodAdmissionRevisionDomain::POLICY,
	transition == LodPolicyTransition::CONTINUE_STATIC_QUALITY);
    BObolViewLodState *presentationState =
	this->d->viewAttachment->getViewLodState();
    if (presentationState)
	presentationState->clearCadOccurrenceTerminalFailures();
    this->d->lodPublicationScheduler.retireInterruptedReplay();
    if (presentationState && presentationState->hasCadPresentationAssemblies())
	this->d->requireExactPresentationFrame();
    else
	this->d->resetExactPresentationFrame();
    this->d->resetRetainedAdmissionQualityProof();
    /* External policy changes start from the preferred quiet cadence.  An
     * internal static-quality successor changes the requested pixel error
     * only after a completed frame has proved the longer deadline; dropping
     * that proof here made the successor immediately coarsen itself. */
    if (transition != LodPolicyTransition::CONTINUE_STATIC_QUALITY)
	this->d->lodStaticQualityTrial.deactivate();
    if (!this->synchronizeAutomaticLodControl()) {
	return;
    }
    this->d->applyAdmissionEvidenceAction(
        BObolLodAdmissionPlanner::EvidenceAction::CANCEL_HEADROOM_RETRY);

    /* A policy epoch may change the target cadence (most importantly the
	 * motion-to-quiet transition), refinement authority, and
	 * presentation handoff.  A partially consumed pass is meaningful only for
	 * the inputs which initialized it.  Carrying its retained-admission flag
	 * into the new epoch made a 0.03% budget rounding difference normalize all
	 * 2,500 Hubble occurrences to their minimum prefixes after rotation.  Keep
	 * the calibrated total budget, but recompute the pass decision from the new
	 * epoch's exact inputs.  The revision-stamped cursor rejects the old plan
	 * automatically. */
    /* Quality changes preserve the current view's proven visibility
     * denominator.  Source and camera revisions clear it explicitly. */
    this->d->resetLodConvergenceFraction();
    this->d->applyAdmissionEvidenceAction(
        BObolLodAdmissionPlanner::EvidenceAction::CLEAR_CAPACITY_LIMIT);
    this->d->applyAdmissionEvidenceAction(
        BObolLodAdmissionPlanner::EvidenceAction::CLEAR_RETAINED_QUALITY_FLOOR);
    this->d->applyAdmissionEvidenceAction(
        BObolLodAdmissionPlanner::EvidenceAction::CLEAR_DEADLINE_CAPACITY_CEILING);
    this->d->lodPointQualityPhase.reset();
    this->d->applyAdmissionEvidenceAction(
        BObolLodAdmissionPlanner::EvidenceAction::RESET_POINT_PROXY);
    /* A policy-only transition keeps the camera and source population.  Its
     * existing exact visibility/coverage proof therefore remains current;
     * the policy revision itself starts the quality submission pass.  Marking
     * coverage active here created a second census owner which some terminal
     * capacity paths could retire without completing.  Compaction would then
     * wait forever on that owner even though no census cursor remained. */
    this->d->lodViewDemandPolicy.refreshForPolicyRevision(
	transition != LodPolicyTransition::ORDINARY,
	this->d->lodInteractionSession.active() != FALSE);
}

void
BObolViewController::beginLodInteraction(void)
{
    if (!this->automaticLodControlEnabled() ||
	this->d->lodInteractionSession.gestureActive())
	return;

    this->d->applyAdmissionEvidenceAction(
        BObolLodAdmissionPlanner::EvidenceAction::CANCEL_HEADROOM_RETRY);
    this->d->lodStaticQualityTrial.deactivate();
    const float previousPixelError = this->d->lodTargetPixelError;
    const bool newInteractionEpoch = !this->d->lodInteractionSession.active();
    const uint64_t priorCadSampleNanoseconds =
	this->d->lodFrameBudget.cadPresentationNanosecondsAt(
	    this->d->lodPresentationPointProxyPixelThreshold);
    int initialQualityFloor = -1;
    if (newInteractionEpoch) {
	BObolLodConvergenceStatus priorStatus;
	this->getLodConvergenceStatus(priorStatus);
	this->d->lodInteractionSession.captureStart(
	    this->d->lodViewScaleSignature,
	    this->d->lodViewSignature.has_value(),
	    priorStatus.viewReady,
	    this->d->lodAdmissionEvidence.capacity().currentBudget());
	const BObolViewLodState *snapshotState =
	    this->d->viewAttachment->getViewLodState();
	size_t presentedPrimitives = 0;
	if (priorStatus.viewReady && snapshotState &&
	    priorCadSampleNanoseconds > 0 &&
	    priorCadSampleNanoseconds <=
		BObolLodViewDemandPolicy::qualityFrameDurationNanoseconds() &&
	    snapshotState->lastCadPresentedPrimitiveCount(
		presentedPrimitives) && presentedPrimitives > 0) {
	    initialQualityFloor =
		snapshotState->maximumActiveProgressiveCut();
	    if (this->d->lodInteractiveProgressiveCeiling >= 0 &&
		initialQualityFloor >= 0)
		initialQualityFloor = std::min(initialQualityFloor,
		    this->d->lodInteractiveProgressiveCeiling);
	}
	this->d->lodPresentationPolicy.capturePrior(
	    this->d->lodTargetPixelError,
	    this->d->lodInteractiveProgressiveCeiling,
	    snapshotState ? snapshotState->
		cadPresentationProgressiveCutNextFraction() : 0.0f,
	    this->d->pointProxyAggregationApplicable() ?
		this->d->lodPresentationPointProxyPixelThreshold : 1.0f,
	    controller_lod_presentation_population(snapshotState,
		this->d->lodViewQualityDomainRevision),
	    this->d->lodViewRevision);
	this->d->seedInteractiveCalibrationFromStable();
	this->d->updateInteractiveEntryLimit(snapshotState,
	    this->d->lodInteractiveProgressiveCeiling);
    }
    this->d->lodPublicationScheduler.clearContinuityHandoff();
    this->d->lodPlanningObligations.retireImportanceCensus();
    this->d->lodInteractionSession.beginGesture(bu_gettime());
    this->d->lodViewDemandPolicy.beginGesture(newInteractionEpoch);
    if (newInteractionEpoch)
	this->d->lodViewDemandPolicy.seedQualityFloor(initialQualityFloor);
    this->d->lodFrameBudget.revokeDiscreteTrial();
    this->d->lodPresentationPolicy.cancelHandoff();
    this->d->applyAdmissionEvidenceAction(
        BObolLodAdmissionPlanner::EvidenceAction::INVALIDATE_CAPACITY_MEASUREMENT);
    this->d->applyAdmissionEvidenceAction(
        BObolLodAdmissionPlanner::EvidenceAction::RESET_CAPACITY_OVERLOAD);
    this->d->lodPointQualityPhase.reset();
    this->d->lodRefinementNotBeforeMicroseconds = 0;
    this->d->advanceAdmissionRevision(
        BObolLodAdmissionRevisionDomain::CAPACITY);
    {
	std::lock_guard<std::mutex> lock(this->d->presentationTimingMutex);
	this->d->lastInteractivePresentationTimestampNanoseconds = 0;
	/* Rebase the human-facing number on this continuous-demand burst.
	 * Otherwise a long progressive/event-driven interval immediately before
	 * button-down can make a genuinely fluid drag report single-digit FPS
	 * for most of the gesture.  The prior gesture's smoothed interval is
	 * equally stale feedback for the new cut: renderer capacity is retained
	 * separately, while this burst must establish its own delivery cadence. */
	this->d->displayedPresentationIntervalNanoseconds = 0;
	this->d->smoothedInteractivePresentationIntervalNanoseconds = 0;
    }
    /* System GL traversal can return well before the timer-query sample for
     * the submitted CAD batch.  Motion policy must honor the slower of the
     * endpoint traversal and GPU presentation; using CPU time alone left a
     * retained cut uncapped despite missing the motion target.  OSMesa reports
     * its work in the traversal time, so the same maximum is portable. */
    const uint64_t interactionTimingSample = std::max(
	this->d->smoothedRenderTimeNanoseconds,
	this->d->lodFrameBudget.lastGpuTimeNanoseconds());
    this->d->lodTargetPixelError =
	BObolLodQualityPolicy::interactivePixelError(
	    interactionTimingSample,
	    this->d->lodInteractiveTargetFps);
    float pointProxyThreshold =
	this->d->lodPresentationPointProxyPixelThreshold;
    if (this->d->pointProxyAggregationApplicableForCameraTransition()) {
	pointProxyThreshold = BObolLodQualityPolicy::pointProxyThreshold(
	    pointProxyThreshold, interactionTimingSample,
	    this->d->lodInteractiveTargetFps);
    } else {
	pointProxyThreshold = BObolViewController::Impl::
	    POINT_PROXY_PIXEL_THRESHOLD_MINIMUM;
	this->d->applyAdmissionEvidenceAction(
	    BObolLodAdmissionPlanner::EvidenceAction::RESET_POINT_PROXY);
    }
	BObolViewLodState *viewState =
	    this->d->viewAttachment->getViewLodState();
	if (viewState)
	    this->d->publishCadCameraMotionFrameReuse(FALSE);

    /*
     * Wheel and trackpad input is normally an unbracketed camera epoch.  It
     * may already have ratcheted the retained presentation to a measured
     * responsive ceiling before the user presses a mouse button.  Beginning
     * the drag is a continuation of that active interaction, not permission
     * to probe again from the scene maximum.  Preserve the current ceiling
     * as the basis for this correction; the quiet transition below is the
     * only path which may remove it and begin stable refinement.
     */

    const int activeMaximum = viewState ?
	viewState->maximumActiveProgressiveCut() : -1;
    const int responsiveCeiling = BObolLodQualityPolicy::progressiveCeiling(
	    activeMaximum, this->d->lodTargetPixelError,
	    this->d->lodInteractiveProgressiveCeiling);
    /* A fast pose-only gesture needs no ceiling at all: the existing
     * retained cut is already the correct presentation.  Installing a
     * numerically equivalent "maximum active level" ceiling here obscured
     * that contract and could become destructive as a richer suffix arrived
     * during rotation.  Scale-quality floors are introduced only after an
     * actual scale change is observed. */
    int presentationCeiling = this->d->lodInteractiveProgressiveCeiling;
    if (newInteractionEpoch &&
	this->d->lodInteractiveEntryProgressiveCeiling >= 0 &&
	(presentationCeiling < 0 ||
	 this->d->lodInteractiveEntryProgressiveCeiling < presentationCeiling))
	presentationCeiling =
	    this->d->lodInteractiveEntryProgressiveCeiling;
    if (responsiveCeiling >= 0) {
	if (this->d->lodInteractiveProgressiveCeiling >= 0) {
	    /* A bracketed drag may continue an unbracketed scale epoch.  Keep
	     * that already measured limit and permit only a stricter correction. */
	    if (responsiveCeiling <
		    this->d->lodInteractiveProgressiveCeiling)
		presentationCeiling = responsiveCeiling;
	} else if (this->d->lodTargetPixelError > 1.01f) {
	    /* A new fast pose gesture whose retained cut already meets the
	     * one-pixel contract needs no numerical ceiling equal to that cut. */
	    presentationCeiling = responsiveCeiling;
	}
    }
    this->d->lodInteractionSession.noteCeilingFeedback(
	this->d->renderCompletionSerial);
    this->d->publishCadPresentationLimits(
	presentationCeiling, 0.0f, pointProxyThreshold);
    /* The first pointer motion can precede the first camera signature change.
     * Treat the transition to the motion cut as a policy change so the
     * already resident mesh is coarsened before an expensive drag frame. */
    if (fabsf(this->d->lodTargetPixelError - previousPixelError) >
	    std::numeric_limits<float>::epsilon())
	this->advanceLodPolicyRevision();
    this->markProgressiveWorkPending();
    this->requestLodCapacityRender("lod-interaction-begin");
}

void
BObolViewController::endLodInteraction(void)
{
    if (!this->d->lodInteractionSession.gestureActive())
	return;

    (void)this->d->lodInteractionSession.endGesture(bu_gettime());
    this->d->lodViewDemandPolicy.endGesture();
    this->d->lodFrameBudget.revokeDiscreteTrial();
    {
	std::lock_guard<std::mutex> lock(this->d->presentationTimingMutex);
	this->d->lastInteractivePresentationTimestampNanoseconds = 0;
    }
    /* Release keeps the last responsive motion presentation intact through
     * the debounce.  The quiet-successor reducer is the sole authority which
     * may restore a prior pose and it requires one current-pose presentation
     * proof before occurrence-local allocation.  Restoring here created a
     * second authority: a pre-quiet deadline miss could turn the temporary
     * motion budget into a persistent capacity ceiling. */
    /* A gesture pass may have exhausted the old, smaller allowance.  Force
     * the release pass to derive its admission state from the coherent floor
     * above rather than reusing that stale remainder. */
    this->d->advanceAdmissionRevision(
        BObolLodAdmissionRevisionDomain::CAPACITY);
    /* Keep the interaction epoch through the normal quiet-view debounce.
     * Pose-only presentation may already be restored, but new projection and
     * refinement work still waits so release cannot block on a full software
     * planning frame. */
    this->markProgressiveWorkPending();
    this->requestLodCapacityRender("lod-interaction-end");
}

SbBool
BObolViewController::isLodInteractionActive(void) const
{
    return this->d->lodInteractionSession.active();
}

SbBool
BObolViewController::isLodGestureActive(void) const
{
    return this->d->lodInteractionSession.gestureActive();
}

SbBool
BObolViewController::isLodScaleChangingInteraction(void) const
{
    return this->d->lodViewDemandPolicy.scaleChangingInteraction(
	this->d->lodInteractionSession.active() != FALSE) ? TRUE : FALSE;
}

float
BObolViewController::getLodTargetPixelError(void) const
{
    /* The controller stores the policy's base target.  Projection applies
     * view.lod.scale to that target before selecting a PoP cut, so callers
     * reporting the active quality contract must observe the same physical
     * error rather than the unscaled policy input. */
    struct bv_view_info view = BV_VIEW_INFO_INIT;
    if (this->getViewInfo(&view) && std::isfinite(view.lod.scale) &&
	view.lod.scale > 0.0)
	return this->d->lodTargetPixelError /
	    static_cast<float>(view.lod.scale);
    return this->d->lodTargetPixelError;
}

int
BObolViewController::getLodInteractiveProgressiveCeiling(void) const
{
    return this->d->lodInteractiveProgressiveCeiling;
}

void
BObolViewController::setLodFrameRateTargets(float interactiveFps,
	float stableFps)
{
    if (!std::isfinite(interactiveFps) || interactiveFps <= 0.0f ||
	!std::isfinite(stableFps) || stableFps <= 0.0f)
	return;
    interactiveFps = BObolLodCoordinator::boundedPresentationTargetFps(
	interactiveFps,
	BObolLodCoordinator::maximumInteractivePresentationDeadline());
    stableFps = BObolLodCoordinator::boundedPresentationTargetFps(
	stableFps,
	BObolLodCoordinator::maximumStablePresentationDeadline());
    if (fabsf(this->d->lodInteractiveTargetFps - interactiveFps) <=
	    std::numeric_limits<float>::epsilon() &&
	fabsf(this->d->lodStableTargetFps - stableFps) <=
	    std::numeric_limits<float>::epsilon())
	return;
    this->d->resetLodViewQualityHistory();
    this->d->lodInteractiveTargetFps = interactiveFps;
    this->d->lodStableTargetFps = stableFps;
    /* Admission and traversal must honor the same frame contract.  Keeping
     * the endpoint at its default hard deadline after a user selected a
     * slower fidelity target made the allocator admit the requested detail
     * and the renderer reject it forever.  Preserve the responsive defaults
     * for ordinary targets, and bound how far either user-facing target may
     * relax an endpoint traversal.  Targets below those latency floors are
     * clamped to the effective minimum FPS, so admission cannot again outrun
     * presentation.  An embedding application may still call
     * setPresentationFrameDeadlines() afterward when it needs a stricter
     * contract. */
    this->d->interactivePresentationFrameDeadlineNanoseconds =
	BObolLodCoordinator::targetPresentationDeadline(
	    interactiveFps,
	    BObolLodCoordinator::defaultInteractivePresentationDeadline(),
	    BObolLodCoordinator::maximumInteractivePresentationDeadline());
    this->d->stablePresentationFrameDeadlineNanoseconds =
	BObolLodCoordinator::targetPresentationDeadline(
	    stableFps,
	    BObolLodCoordinator::defaultStablePresentationDeadline(),
	    BObolLodCoordinator::maximumStablePresentationDeadline());
    this->d->prominentQualityFrameDeadlineNanoseconds = std::max(
	this->d->stablePresentationFrameDeadlineNanoseconds,
	BObolLodCoordinator::defaultProminentQualityDeadline());
    this->d->consecutiveInterruptedPresentationFrames = 0;
    this->d->lodStaticQualityTrial.reset();
    this->advanceLodPolicyRevision();
    this->markProgressiveWorkPending();
    this->requestLodCapacityRender("lod-frame-rate");
}

float
BObolViewController::getLodInteractiveTargetFps(void) const
{
    return this->d->lodInteractiveTargetFps;
}

float
BObolViewController::getLodStableTargetFps(void) const
{
    return this->d->lodStableTargetFps;
}

size_t
BObolViewController::getCurrentLodRenderCostBudget(void) const
{
    return this->d->lodAdmissionEvidence.capacity().currentBudget();
}

size_t
BObolViewController::getActiveLodFaceCount(void) const
{
    const BObolViewLodState *state = this->d->viewAttachment ?
	this->d->viewAttachment->getViewLodState() : NULL;
    return state ? state->activeFaceCount() : 0;
}

size_t
BObolViewController::getActiveLodRenderCost(void) const
{
    const BObolViewLodState *state = this->d->viewAttachment ?
	this->d->viewAttachment->getViewLodState() : NULL;
    size_t activeCost = 0;
    size_t minimumCost = 0;
    controller_lod_effective_population_cost(
	state, activeCost, minimumCost);
    return activeCost;
}


struct controller_lod_view_signatures {
    BObolLodViewSnapshot view;
    BObolLodViewScaleSnapshot scale;
};

static controller_lod_view_signatures
controller_lod_view_signature(const struct bv_view_info &view,
			      SbBool haveCamera,
			      SoCamera *camera,
			      const SbViewportRegion &region)
{
    controller_lod_view_signatures signatures;
    signatures.view.haveCamera = haveCamera ? 1 : 0;
    signatures.view.width = view.width;
    signatures.view.height = view.height;
    signatures.view.size = view.size;
    signatures.view.lodScale = view.lod.scale;
    signatures.view.curveScale = view.lod.curve_scale;
    signatures.view.pointScale = view.lod.point_scale;
    signatures.view.botThreshold = view.lod.bot_threshold;

    signatures.scale.haveCamera = haveCamera ? 1 : 0;
    signatures.scale.width = view.width;
    signatures.scale.height = view.height;
    signatures.scale.size = view.size;
    signatures.scale.lodScale = view.lod.scale;
    signatures.scale.curveScale = view.lod.curve_scale;
    signatures.scale.pointScale = view.lod.point_scale;
    signatures.scale.botThreshold = view.lod.bot_threshold;
    const SbVec2s viewport = region.getViewportSizePixels();
    signatures.scale.viewportWidth = viewport[0];
    signatures.scale.viewportHeight = viewport[1];

    if (haveCamera && camera) {
	double aspect = controller_aspect_from_region(region);
	if (aspect <= SMALL_FASTF)
	    aspect = 1.0;
	const SbMatrix matrix = camera->getViewVolume(
	    static_cast<float>(aspect)).getMatrix();
	const float *values = matrix[0];
	for (size_t i = 0; i < 16; i++)
	    signatures.view.viewVolumeMatrix[i] = values[i];
	signatures.scale.cameraTypeKey =
	    static_cast<uint64_t>(camera->getTypeId().getKey());
	signatures.scale.aspectRatio = camera->aspectRatio.getValue();
	signatures.scale.focalDistance = camera->focalDistance.getValue();
	if (camera->isOfType(SoOrthographicCamera::getClassTypeId()))
	    signatures.scale.projectionScale =
		static_cast<SoOrthographicCamera *>(camera)->
		    height.getValue();
	else if (camera->isOfType(SoPerspectiveCamera::getClassTypeId()))
	    signatures.scale.projectionScale =
		static_cast<SoPerspectiveCamera *>(camera)->
		    heightAngle.getValue();
    }

    return signatures;
}

void
BObolViewController::syncLodViewSignature(SbBool advanceOnChange)
{
    this->syncLodViewSignature(advanceOnChange, TRUE);
}

void
BObolViewController::syncLodViewSignature(SbBool advanceOnChange,
	SbBool requestFrame)
{
    struct bv_view_info view = BV_VIEW_INFO_INIT;
    SbBool haveCamera = this->getViewInfo(&view);
    const controller_lod_view_signatures signatures =
	controller_lod_view_signature(
	view, haveCamera, this->d->activeCamera, this->d->viewportRegion);

    const SbBool priorViewSignatureValid =
	this->d->lodViewSignature.has_value() ? TRUE : FALSE;
    const BObolLodViewScaleSnapshot priorScaleSignature =
	this->d->lodViewScaleSignature;
    const uint64_t priorCadSampleNanoseconds =
	this->d->lodFrameBudget.cadPresentationNanosecondsAt(
	    this->d->lodPresentationPointProxyPixelThreshold);
    /* advanceLodViewRevision() clears the view-local visibility census.  Its
     * transient zero must not discard an already proven aggregate point cut;
     * sample this presentation fact before invalidating the census. */
    const SbBool priorPointProxyAggregationApplicable =
	this->d->pointProxyAggregationApplicableForCameraTransition() ?
	    TRUE : FALSE;
    SbBool priorViewReady = FALSE;
    if (this->automaticLodControlEnabled() &&
	!this->d->lodInteractionSession.active()) {
	BObolLodConvergenceStatus priorStatus;
	this->getLodConvergenceStatus(priorStatus);
	priorViewReady = priorStatus.viewReady;
    }

    if (this->d->lodViewSignature &&
	this->d->lodViewSignature->same(signatures.view))
	return;

    const SbBool scaleChanged =
	this->d->lodViewSignature &&
	!this->d->lodViewScaleSignature.same(signatures.scale) ?
	    TRUE : FALSE;
    this->d->lodViewSignature = signatures.view;
    this->d->lodViewScaleSignature = signatures.scale;
    if (advanceOnChange) {
	/* Capture the prior scale quality frame before the new camera epoch
	 * clears its probe state.  If it completed within the 10 Hz hard
	 * responsiveness floor, the next wheel event must not immediately undo
	 * that coherent quality step. */
	const int priorQualityCeiling =
	    this->d->lodInteractiveProgressiveCeiling;
	int initialQualityFloor = -1;
	const BObolLodViewDemandPolicy::CameraChangeDecision demandChange =
	    this->d->lodViewDemandPolicy.observeCameraChange(
		scaleChanged != FALSE,
		priorCadSampleNanoseconds);
	this->d->lodFrameBudget.revokeDiscreteTrial();
	const SbBool retainPriorQualityCeiling =
	    demandChange.retainPriorQualityCeiling ? TRUE : FALSE;
	this->advanceLodViewRevision();
	/* A camera may be edited through its public Coin fields rather than
	 * through syncCameraFromViewContext().  LoD submission is then the first
	 * place that observes the new signature.  Request the view frame here;
	 * previously isRenderRequested() happened to return true merely because
	 * progressive work existed, masking this missing presentation edge. */
	if (requestFrame)
	    this->requestLodCapacityRender("lod-view");
	/* Camera bookkeeping is unconditional, but the 150 ms refinement pump
	 * belongs only to an active automatic LoD consumer.  Marking generic
	 * controllers progressive here leaves ordinary retained views
	 * permanently render-pending and suppresses later edge-triggered host
	 * wakeups. */
	if (this->automaticLodControlEnabled()) {
	    const SbBool pointProxyAggregationForCameraChange =
		priorPointProxyAggregationApplicable ||
		this->d->pointProxyAggregationApplicable() ? TRUE : FALSE;
	    /*
	     * A bracketed mouse gesture has already entered interaction in
	     * beginLodInteraction(); an unbracketed wheel/trackpad epoch enters
	     * here.  Remember which case this camera change represents before
	     * entering the interaction-session state below.
	     */
	    const SbBool continuingInteractive =
		this->d->lodInteractionSession.active();
	    const SbBool reusePriorScalePresentation =
		!continuingInteractive && scaleChanged && priorViewReady &&
		priorCadSampleNanoseconds > 0 &&
		priorCadSampleNanoseconds <=
		    BObolLodViewDemandPolicy::
			qualityFrameDurationNanoseconds() ? TRUE : FALSE;
	    if (!continuingInteractive) {
		/* syncLodViewSignature has already installed the new signature by
		 * this point.  Preserve the values sampled above so a sequence of
		 * unbracketed wheel events can prove that it returned exactly to its
		 * starting scale rather than forcing a 50k-leaf stable retarget. */
		this->d->lodInteractionSession.captureStart(
		    priorScaleSignature,
		    priorViewSignatureValid != FALSE,
		    priorViewReady,
		    this->d->lodAdmissionEvidence.capacity().currentBudget());
		const BObolViewLodState *snapshotState =
		    this->d->viewAttachment->getViewLodState();
		size_t presentedPrimitives = 0;
		if (priorViewReady && snapshotState &&
		    priorCadSampleNanoseconds > 0 &&
		    priorCadSampleNanoseconds <=
			BObolLodViewDemandPolicy::
			    qualityFrameDurationNanoseconds() &&
		    snapshotState->lastCadPresentedPrimitiveCount(
			presentedPrimitives) && presentedPrimitives > 0) {
		    initialQualityFloor =
			snapshotState->maximumActiveProgressiveCut();
		    if (priorQualityCeiling >= 0 &&
			initialQualityFloor >= 0)
			initialQualityFloor = std::min(
			    initialQualityFloor, priorQualityCeiling);
		}
		this->d->lodPresentationPolicy.capturePrior(
		    this->d->lodTargetPixelError,
		    this->d->lodInteractiveProgressiveCeiling,
		    snapshotState ? snapshotState->
			cadPresentationProgressiveCutNextFraction() : 0.0f,
		    pointProxyAggregationForCameraChange ?
			this->d->lodPresentationPointProxyPixelThreshold : 1.0f,
		    controller_lod_presentation_population(snapshotState,
			this->d->lodViewQualityDomainRevision),
		    this->d->lodViewRevision);
		this->d->seedInteractiveCalibrationFromStable();
		this->d->updateInteractiveEntryLimit(snapshotState,
		    this->d->lodInteractiveProgressiveCeiling);
	    }
	    this->d->lodPublicationScheduler.clearContinuityHandoff();
	    this->d->lodPlanningObligations.retireImportanceCensus();
	    this->d->lodViewDemandPolicy.beginCameraInteraction(
		!continuingInteractive, scaleChanged != FALSE);
	    if (!continuingInteractive)
		this->d->lodViewDemandPolicy.seedQualityFloor(
		    initialQualityFloor);
	    const int64_t now = bu_gettime();
	    this->d->lodInteractionSession.observeCameraChange(
		now, this->d->renderCompletionSerial);
	    this->d->lodPresentationPolicy.cancelHandoff();
	    this->d->applyAdmissionEvidenceAction(
	        BObolLodAdmissionPlanner::EvidenceAction::INVALIDATE_CAPACITY_MEASUREMENT);
	    this->d->applyAdmissionEvidenceAction(
	        BObolLodAdmissionPlanner::EvidenceAction::RESET_CAPACITY_OVERLOAD);
	    this->d->lodRefinementNotBeforeMicroseconds = 0;
	    this->d->advanceAdmissionRevision(
	        BObolLodAdmissionRevisionDomain::CAPACITY);
	    this->d->lodCompactionPolicy.requestAfter(now, 750000);
	    /* Preserve a pending cut's frame gate across a newer camera
	     * signature.  The render ceiling may still respond immediately, but
	     * no path may expose another finer prefix before an intervening
	     * completed frame. */
	    /* A wheel/trackpad camera update is event-driven unless the host
	     * explicitly brackets it as a gesture.  In either case the gap since an
	     * unrelated repaint measures user/test cadence, not renderer capacity;
	     * feeding it to the motion policy can turn a responsive retained cut
	     * into a destructive coarse cut.  Render and GL timer measurements are
	     * the actionable capacity signals. */
	    const uint64_t endpointRenderSample =
		continuingInteractive ? priorCadSampleNanoseconds : 0;
	    const uint64_t interactiveRenderSample = std::max(
		endpointRenderSample,
		this->d->lodFrameBudget.
		    lastGpuTimeNanoseconds());
	    this->d->lodTargetPixelError =
		reusePriorScalePresentation ? 1.0f :
		BObolLodQualityPolicy::interactivePixelError(
		    interactiveRenderSample,
		    this->d->lodInteractiveTargetFps);
	    BObolViewLodState *viewState =
		this->d->viewAttachment->getViewLodState();
	    int entryQualityFloor = -1;
	    if (scaleChanged && !continuingInteractive && viewState &&
		interactiveRenderSample > 0 &&
		interactiveRenderSample <= 66666667ULL) {
		entryQualityFloor = viewState->maximumActiveProgressiveCut();
		if (this->d->lodInteractiveProgressiveCeiling >= 0)
		    entryQualityFloor = std::min(entryQualityFloor,
			this->d->lodInteractiveProgressiveCeiling);
	    }
	    if (viewState)
		this->d->publishCadCameraMotionFrameReuse(TRUE);
	    int responsiveCeiling =
		this->d->lodInteractiveProgressiveCeiling;
	    const bool hasNewRenderFeedback =
		this->d->lodInteractionSession.hasNewCeilingFeedback(
		    this->d->renderCompletionSerial);
	    /*
	     * cameraMotionFrameReuse deliberately replays the already prepared
	     * occurrence classification.  Its frame therefore cannot validate
	     * a newly computed point-proxy threshold.  Repeatedly feeding those
	     * timings back into the point-proxy quality policy used to grow
	     * an unapplied 1 px cut to 40-64 px during one drag, then expose that
	     * fictitious correction all at once when quiet rendering resumed.
	     *
	     * Seed an unbracketed interaction once from the last actually
	     * presented stable cut.  beginLodInteraction() performs the same
	     * one-time seed for bracketed gestures.  During subsequent motion,
	     * only the progressive draw-count ceiling is safe to ratchet under
	     * prepared replay; quiet, ceiling-free frames calibrate point
	     * aggregation from cuts they really presented.
	     */
	    float pointProxyThreshold =
		this->d->lodPresentationPointProxyPixelThreshold;
	    if (hasNewRenderFeedback && !continuingInteractive &&
		!reusePriorScalePresentation &&
		pointProxyAggregationForCameraChange)
		pointProxyThreshold = BObolLodQualityPolicy::pointProxyThreshold(
			pointProxyThreshold,
			interactiveRenderSample,
			this->d->lodInteractiveTargetFps);
	    else if (!pointProxyAggregationForCameraChange) {
		pointProxyThreshold = BObolViewController::Impl::
		    POINT_PROXY_PIXEL_THRESHOLD_MINIMUM;
		this->d->applyAdmissionEvidenceAction(
		    BObolLodAdmissionPlanner::EvidenceAction::RESET_POINT_PROXY);
	    }
	    if (reusePriorScalePresentation) {
		/* The prior exact frame already proved this retained cut and
		 * one-pixel occurrence population below the hard zoom deadline.
		 * Preserve those renderer settings for the first new-scale frame.
		 * Reusing the standing atlas is both faster and visually continuous;
		 * only feedback measured at the new scale may lower it. */
		responsiveCeiling = priorQualityCeiling;
	    } else if (hasNewRenderFeedback) {
		const int activeMaximum = viewState ?
		    viewState->maximumActiveProgressiveCut() : -1;
		responsiveCeiling = BObolLodQualityPolicy::progressiveCeiling(
			activeMaximum, this->d->lodTargetPixelError,
			this->d->lodInteractiveProgressiveCeiling);
		this->d->lodInteractionSession.noteCeilingFeedback(
		    this->d->renderCompletionSerial);
	    }
	    if (!continuingInteractive &&
		!reusePriorScalePresentation &&
		this->d->lodInteractiveEntryProgressiveCeiling >= 0 &&
		(responsiveCeiling < 0 ||
		 this->d->lodInteractiveEntryProgressiveCeiling <
		    responsiveCeiling))
		responsiveCeiling =
		    this->d->lodInteractiveEntryProgressiveCeiling;
	    if (entryQualityFloor >= 0)
		responsiveCeiling = std::max(
		    responsiveCeiling, entryQualityFloor);
	    /*
	     * A successful scale-quality frame proves more than the ordinary
	     * motion target: its exact presentation completed inside the 100 ms
	     * interaction deadline.  BObolLodViewDemandPolicy retains that cut as
	     * the quality floor for the rest of the scale epoch and lowers it only
	     * after a real deadline miss.  Honor the retained proof on every wheel
	     * sample, not only on entry to the interaction.  Otherwise the motion
	     * motion heuristic can ratchet a known-responsive large mesh down one
	     * global PoP ordinal per event (Lucy fell from cut 24 to cut 18 while
	     * zooming out), then make quiet convergence visibly walk back through
	     * all of those already-resident populations.
	     *
	     * This is a renderer-only lower bound.  Occurrence allocation remains
	     * scene-budgeted, resident prefetch remains memory-bounded, and the
	     * completed/aborted-frame pressure paths call noteQualityMiss() before
	     * the next camera sample, so a genuinely unresponsive cut is still
	     * corrected immediately.
	     */
	    const int provenQualityFloor =
		this->d->lodViewDemandPolicy.qualityFloor();
	    if (scaleChanged && provenQualityFloor >= 0)
		responsiveCeiling = std::max(
		    responsiveCeiling, provenQualityFloor);
	    if (retainPriorQualityCeiling && priorQualityCeiling >= 0)
		responsiveCeiling = std::max(
		    responsiveCeiling, priorQualityCeiling);
	    /*
	     * A gesture's first frame is only the initial capacity probe.  If
	     * subsequent measured frames remain slow, ratchet the global
	     * render-only ceiling downward immediately.  Never raise it during
	     * continuous input: that would reintroduce oscillation and a slow
	     * frame.  The normal 150 ms quiet transition clears the ceiling.
	     */
	    int presentationCeiling =
		this->d->lodInteractiveProgressiveCeiling;
	    if (hasNewRenderFeedback && responsiveCeiling >= 0 &&
		(this->d->lodInteractiveProgressiveCeiling < 0 ||
		 responsiveCeiling <
		    this->d->lodInteractiveProgressiveCeiling))
		presentationCeiling = responsiveCeiling;
	    this->d->publishCadPresentationLimits(
		presentationCeiling, 0.0f, pointProxyThreshold);
	    this->publishProgressiveWorkPending(requestFrame);
	}
    }
}
