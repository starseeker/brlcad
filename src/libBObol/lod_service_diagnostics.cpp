/*    L O D _ S E R V I C E _ D I A G N O S T I C S . C P P
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 */

#include "common.h"
#include "lod_service_private.h"

static size_t
lod_service_queued_result_count_unlocked(const BObolLodServicePrivate *service)
{
    size_t count = service->results.size();
    for (const auto &producer : service->sharedProducers) {
	const size_t pending = lod_shared_pending_replay_count_unlocked(
	    producer.second);
	count = pending > SIZE_MAX - count ? SIZE_MAX : count + pending;
    }
    const size_t deferred = service->deferredIntermediateResultCount.load(
	std::memory_order_acquire);
    count = deferred > SIZE_MAX - count ? SIZE_MAX : count + deferred;
    return count;
}

static size_t
lod_service_active_request_count_unlocked(
    const BObolLodServicePrivate *service)
{
    size_t count = service->activeRequestKeyCounts.size();
    for (const auto &producer : service->sharedProducers) {
	if (!producer.second.leases.empty() &&
	    service->activeRequestKeyCounts.find(producer.first) ==
		service->activeRequestKeyCounts.end())
	    ++count;
    }
    return count;
}

static size_t
lod_service_pending_compaction_count_unlocked(
    const BObolLodServicePrivate *service)
{
    size_t planning = 0;
    for (const auto &consumer : service->residentMeshConsumerDemands)
	if (consumer.second.planning)
	    ++planning;
    return service->residentMeshCompactionWork.size() +
	service->residentMeshCompactionsInFlight + planning;
}

static size_t
lod_service_generation_queued_result_count_unlocked(
    const BObolLodServicePrivate *service, uint64_t generation)
{
    if (!generation)
	return 0;
    size_t count = lod_generation_count_unlocked(
	service->generationResultCounts, generation);
    for (const auto &producer : service->sharedProducers) {
	const size_t pending = lod_shared_pending_replay_count_unlocked(
	    producer.second, generation);
	count = pending > SIZE_MAX - count ? SIZE_MAX : count + pending;
    }
    {
	/* Callers hold the service mutex, preserving service-then-mailbox order. */
	std::lock_guard<std::mutex> lock(
	    service->deferredIntermediateMutex);
	for (const auto &entry : service->deferredIntermediateResults) {
	    if (entry.first.generation != generation)
		continue;
	    count = count == SIZE_MAX ? SIZE_MAX : count + 1;
	}
    }
    return count;
}

static size_t
lod_service_generation_lease_count_unlocked(
    const BObolLodServicePrivate *service, uint64_t generation)
{
    if (!generation)
	return 0;
    size_t count = 0;
    for (const auto &producer : service->sharedProducers)
	if (producer.second.leases.find(generation) !=
	    producer.second.leases.end())
	    ++count;
    return count;
}

size_t
BObolLodService::inFlightCount(void) const
{
    std::lock_guard<std::mutex> lock(this->p->mutex);
    return this->p->inFlight;
}

BObolLodServiceWorkStatus
BObolLodService::workStatus(void) const
{
    BObolLodServiceWorkStatus status;
    std::lock_guard<std::mutex> lock(this->p->mutex);
    status.running = this->p->running;
    status.stopping = this->p->stopping;
    status.pendingTasks = this->p->pending.size();
    status.executingTasks = this->p->executingTasks;
    status.cpuAdmissionWaitingTasks = this->p->cpuAdmissionWaitingTasks;
    status.transientMemoryAdmissionWaitingTasks =
	this->p->transientMemoryAdmissionWaitingTasks;
    status.inFlightTasks = this->p->inFlight;
    status.resultReservations = this->p->resultReservations;
    status.cacheWriteReservations = this->p->cacheWriteReservations;
    status.activeRequests =
	lod_service_active_request_count_unlocked(this->p);
    status.queuedResults =
	lod_service_queued_result_count_unlocked(this->p);
    status.queuedCacheWrites =
	this->p->cacheWrites.size() + this->p->cacheWriteInFlight;
    status.delayedTasks = this->p->delayedTasks;
    status.activeWorkingSetBytes = this->p->activeWorkingSetBytes;
    status.pendingResidentMeshCompactions =
	lod_service_pending_compaction_count_unlocked(this->p);
    status.queuedResidentMeshCompactionResults =
	this->p->residentMeshCompactionResultCount;
    status.residentMeshCompactionResultReservations =
	this->p->residentMeshCompactionResultReservations;
    return status;
}

size_t
BObolLodService::resultReservationCountForDiagnostics(void) const
{
    std::lock_guard<std::mutex> lock(this->p->mutex);
    return this->p->resultReservations;
}

size_t
BObolLodService::pendingTaskCountForDiagnostics(void) const
{
    std::lock_guard<std::mutex> lock(this->p->mutex);
    return this->p->pending.size();
}

size_t
BObolLodService::queuedResultCountForDiagnostics(void) const
{
    std::lock_guard<std::mutex> lock(this->p->mutex);
    return lod_service_queued_result_count_unlocked(this->p);
}

size_t
BObolLodService::queuedCacheWriteCountForDiagnostics(void) const
{
    std::lock_guard<std::mutex> lock(this->p->mutex);
    return this->p->cacheWrites.size() + this->p->cacheWriteInFlight;
}

size_t
BObolLodService::delayedTaskCountForDiagnostics(void) const
{
    std::lock_guard<std::mutex> lock(this->p->mutex);
    return this->p->delayedTasks;
}

BObolLodGenerationWorkStatus
BObolLodService::generationWorkStatus(uint64_t generation) const
{
    BObolLodGenerationWorkStatus status;
    if (!generation)
	return status;
    std::lock_guard<std::mutex> lock(this->p->mutex);
    status.activeTasks = lod_generation_count_unlocked(
	this->p->generationTaskCounts, generation);
    status.pendingTasks = lod_generation_count_unlocked(
	this->p->generationPendingTaskCounts, generation);
    status.executingTasks = lod_generation_count_unlocked(
	this->p->generationExecutingTaskCounts, generation);
    status.cpuAdmissionWaitingTasks = lod_generation_count_unlocked(
	this->p->generationCpuAdmissionWaitingTaskCounts, generation);
    status.transientMemoryAdmissionWaitingTasks =
	lod_generation_count_unlocked(
	    this->p->generationTransientMemoryAdmissionWaitingTaskCounts,
	    generation);
    status.delayedTasks = lod_generation_count_unlocked(
	this->p->generationDelayedTaskCounts, generation);
    status.queuedResults =
	lod_service_generation_queued_result_count_unlocked(
	    this->p, generation);
    status.queuedCacheWrites = lod_generation_count_unlocked(
	this->p->generationCacheWriteCounts, generation);
    status.sharedProducerLeases =
	lod_service_generation_lease_count_unlocked(this->p, generation);
    const int64_t observationMicroseconds = bu_gettime();
    int64_t oldestPendingMicroseconds = 0;
    const auto pendingTimes =
	this->p->generationPendingTaskTimes.find(generation);
    if (pendingTimes != this->p->generationPendingTaskTimes.end() &&
	!pendingTimes->second.empty())
	oldestPendingMicroseconds = *pendingTimes->second.begin();
    /* A shared producer may have been submitted by an older generation.  Its
     * current consumer still needs to see that queue delay even though the
     * physical task belongs to the original owner. */
    for (const auto &producer : this->p->sharedProducers) {
	if (producer.second.state != BObolSharedProducerState::BUILDING ||
	    producer.second.leases.find(generation) ==
		producer.second.leases.end())
	    continue;
	if (producer.second.executionStartedMicroseconds == 0) {
	    const int64_t submitted = producer.second.submittedMicroseconds;
	    if (submitted > 0 && (!oldestPendingMicroseconds ||
		    submitted < oldestPendingMicroseconds))
		oldestPendingMicroseconds = submitted;
	    if (producer.second.cpuAdmissionWaiting &&
		producer.second.producerGeneration != generation &&
		status.cpuAdmissionWaitingTasks != SIZE_MAX)
		status.cpuAdmissionWaitingTasks++;
	}
	if (producer.second.transientMemoryAdmissionWaiting &&
	    producer.second.producerGeneration != generation &&
	    status.transientMemoryAdmissionWaitingTasks != SIZE_MAX)
	    status.transientMemoryAdmissionWaitingTasks++;
    }
    if (oldestPendingMicroseconds > 0 &&
	observationMicroseconds > oldestPendingMicroseconds)
	status.oldestPendingTaskAgeMicroseconds =
	    static_cast<uint64_t>(observationMicroseconds -
		oldestPendingMicroseconds);
    {
	std::lock_guard<std::mutex> progressLock(
	    this->p->producerProgressMutex);
	bool primaryDeterminate = false;
	for (const auto &entry : this->p->producerProgress) {
	    const std::shared_ptr<BObolLodProducerProgressRecord> &record =
		entry.second;
	    if (!record)
		continue;
	    const BObolLodProducerProgressRecord::Snapshot progress =
		record->snapshot(observationMicroseconds);
	    if (!progress.active)
		continue;
	    bool relevant = record->ownerGeneration == generation;
	    if (!relevant && !record->activeKey.empty()) {
		const auto producer = this->p->sharedProducers.find(
		    record->activeKey);
		relevant = producer != this->p->sharedProducers.end() &&
		    producer->second.leases.find(generation) !=
			producer->second.leases.end();
	    }
	    if (!relevant)
		continue;

	    const int stage = progress.stage;
	    if (stage <= BOBOL_LOD_PRODUCER_STAGE_NONE ||
		stage >= BOBOL_LOD_PRODUCER_STAGE_COUNT)
		continue;
	    status.activeProducerCount++;
	    status.maximumProducerQueueWaitMicroseconds = std::max(
		status.maximumProducerQueueWaitMicroseconds,
		progress.queueWaitMicroseconds);
	    status.maximumProducerElapsedMicroseconds = std::max(
		status.maximumProducerElapsedMicroseconds,
		progress.elapsedMicroseconds);
	    const auto add = [](uint64_t left, uint64_t right) {
		return right > UINT64_MAX - left ? UINT64_MAX : left + right;
	    };
	    status.activeProducerSourceFaceCount = add(
		status.activeProducerSourceFaceCount,
		progress.sourceFaceCount);
	    status.activeProducerSourcePointCount = add(
		status.activeProducerSourcePointCount,
		progress.sourcePointCount);
	    status.activeProducerSourceByteCount = add(
		status.activeProducerSourceByteCount,
		progress.sourceByteCount);
	    status.producerStageMask |= 1u << (stage - 1);
	    status.producerStageTaskCounts[stage]++;
	    const uint64_t total = progress.totalUnits;
	    const uint64_t completed = progress.completedUnits;
	    if (status.producerStage == BOBOL_LOD_PRODUCER_STAGE_NONE ||
		lod_producer_stage_display_priority(stage) <
		    lod_producer_stage_display_priority(status.producerStage)) {
		status.producerStage = stage;
		status.producerStageTaskCount = 1;
		status.producerStageCompletedUnits = completed;
		status.producerStageTotalUnits = total;
		status.producerStageElapsedMicroseconds =
		    progress.stageElapsedMicroseconds;
		primaryDeterminate = total != 0;
		continue;
	    }
	    if (stage != status.producerStage)
		continue;
	    status.producerStageTaskCount++;
	    status.producerStageElapsedMicroseconds = std::max(
		status.producerStageElapsedMicroseconds,
		progress.stageElapsedMicroseconds);
	    status.producerStageCompletedUnits = completed >
		    UINT64_MAX - status.producerStageCompletedUnits ? UINT64_MAX :
		    status.producerStageCompletedUnits + completed;
	    if (!primaryDeterminate || !total) {
		status.producerStageTotalUnits = 0;
		primaryDeterminate = false;
	    } else {
		status.producerStageTotalUnits = total >
			UINT64_MAX - status.producerStageTotalUnits ? UINT64_MAX :
		    status.producerStageTotalUnits + total;
	    }
	}
    }
    return status;
}

BObolLodQueueStatus
BObolLodService::generationQueueStatusForDiagnostics(
    uint64_t generation) const
{
    BObolLodQueueStatus status;
    if (!generation)
	return status;

    std::lock_guard<std::mutex> lock(this->p->mutex);
    for (const BObolLodWorkItem &item : this->p->pending) {
	bool relevant = item.task.generation == generation;
	if (!relevant) {
	    const BObolSharedProducer *shared =
		lod_shared_producer_for_task_unlocked(this->p, item.id);
	    relevant = shared && shared->leases.find(generation) !=
		shared->leases.end();
	}
	if (!relevant)
	    continue;
	if (!lod_task_dependencies_ready(this->p, item.task)) {
	    status.dependencyBlockedTasks++;
	} else if (!lod_task_working_set_available(this->p, item.task)) {
	    status.transientMemoryBlockedTasks++;
	} else {
	    status.runnableTasks++;
	}
    }

    status.taskCapacityBlocked =
	this->p->inFlight >= this->p->maxActiveTasks ? TRUE : FALSE;
    const size_t reservedResults =
	this->p->resultReservations > SIZE_MAX - this->p->results.size() ?
	    SIZE_MAX : this->p->results.size() + this->p->resultReservations;
    status.resultCapacityBlocked =
	reservedResults >= this->p->maxQueuedResults ? TRUE : FALSE;
    return status;
}

size_t
BObolLodService::activeTaskCountForGeneration(uint64_t generation) const
{
    std::lock_guard<std::mutex> lock(this->p->mutex);
    return lod_generation_count_unlocked(
	this->p->generationTaskCounts, generation);
}

size_t
BObolLodService::pendingTaskCountForGeneration(uint64_t generation) const
{
    std::lock_guard<std::mutex> lock(this->p->mutex);
    return lod_generation_count_unlocked(
	this->p->generationPendingTaskCounts, generation);
}

size_t
BObolLodService::executingTaskCountForGeneration(uint64_t generation) const
{
    std::lock_guard<std::mutex> lock(this->p->mutex);
    return lod_generation_count_unlocked(
	this->p->generationExecutingTaskCounts, generation);
}

size_t
BObolLodService::queuedResultCountForGeneration(uint64_t generation) const
{
    std::lock_guard<std::mutex> lock(this->p->mutex);
    return lod_service_generation_queued_result_count_unlocked(
	this->p, generation);
}

size_t
BObolLodService::queuedCacheWriteCountForGeneration(
    uint64_t generation) const
{
    std::lock_guard<std::mutex> lock(this->p->mutex);
    return lod_generation_count_unlocked(
	this->p->generationCacheWriteCounts, generation);
}

size_t
BObolLodService::delayedTaskCountForGeneration(uint64_t generation) const
{
    std::lock_guard<std::mutex> lock(this->p->mutex);
    return lod_generation_count_unlocked(
	this->p->generationDelayedTaskCounts, generation);
}

uint64_t
BObolLodService::rejectedTaskCountForDiagnostics(void) const
{
    std::lock_guard<std::mutex> lock(this->p->mutex);
    return this->p->rejectedTasks;
}

uint64_t
BObolLodService::coalescedResultCountForDiagnostics(void) const
{
    std::lock_guard<std::mutex> lock(this->p->mutex);
    return this->p->coalescedResults;
}

uint64_t
BObolLodService::coalescedCacheWriteCountForDiagnostics(void) const
{
    std::lock_guard<std::mutex> lock(this->p->mutex);
    return this->p->coalescedCacheWrites;
}

uint64_t
BObolLodService::discardedStaleResultCountForDiagnostics(void) const
{
    std::lock_guard<std::mutex> lock(this->p->mutex);
    return this->p->discardedStaleResults;
}

size_t
BObolLodService::activeRequestCountForDiagnostics(void) const
{
    std::lock_guard<std::mutex> lock(this->p->mutex);
    return lod_service_active_request_count_unlocked(this->p);
}

size_t
BObolLodService::sharedProducerCountForDiagnostics(void) const
{
    std::lock_guard<std::mutex> lock(this->p->mutex);
    return this->p->sharedProducers.size();
}

size_t
BObolLodService::sharedProducerLeaseCountForDiagnostics(void) const
{
    std::lock_guard<std::mutex> lock(this->p->mutex);
    size_t count = 0;
    for (const auto &producer : this->p->sharedProducers) {
	const size_t leases = producer.second.leases.size();
	count = leases > SIZE_MAX - count ? SIZE_MAX : count + leases;
    }
    return count;
}

size_t
BObolLodService::sharedProducerLeaseCountForGeneration(
    uint64_t generation) const
{
    std::lock_guard<std::mutex> lock(this->p->mutex);
    return lod_service_generation_lease_count_unlocked(
	this->p, generation);
}

size_t
BObolLodService::completedTaskCountForDiagnostics(void) const
{
    std::lock_guard<std::mutex> lock(this->p->mutex);
    return this->p->completed.size();
}

size_t
BObolLodService::cancelledGenerationCountForDiagnostics(void) const
{
    std::lock_guard<std::mutex> lock(this->p->mutex);
    return this->p->cancelledGenerations.size();
}

size_t
BObolLodService::residentMeshAssetCountForDiagnostics(void) const
{
    std::lock_guard<std::mutex> lock(this->p->mutex);
    return this->p->residentMeshes.size();
}

size_t
BObolLodService::residentMeshBytesForDiagnostics(void) const
{
    return this->p->residentMeshBytes.load(std::memory_order_relaxed);
}

BObolLodResidentCapacityStatus
BObolLodService::residentCapacityStatus(void) const
{
    BObolLodResidentCapacityStatus status;
    std::lock_guard<std::mutex> lock(this->p->mutex);
    std::lock_guard<std::mutex> admissionLock(
	this->p->residentMeshAdmissionMutex);
    status.stableResidentBytes =
	this->p->residentMeshStableBytes.load(std::memory_order_relaxed);
    status.reservedGrowthBytes =
	this->p->residentMeshGrowthReservationBytes;
    status.residentLimitBytes = this->p->maxResidentMeshBytes;
    return status;
}

size_t
BObolLodService::stableResidentMeshBytesForDiagnostics(void) const
{
    return lod_resident_stable_bytes(this->p);
}

size_t
BObolLodService::reservedResidentMeshGrowthBytesForDiagnostics(void) const
{
    std::lock_guard<std::mutex> lock(
	this->p->residentMeshAdmissionMutex);
    return this->p->residentMeshGrowthReservationBytes;
}

uint64_t
BObolLodService::residentMeshAdmissionRevision(void) const
{
    return this->p->residentMeshAdmissionRevision.load(
	std::memory_order_relaxed);
}

uint64_t
BObolLodService::residentMeshCacheLoadCountForDiagnostics(void) const
{
    return this->p->residentMeshCacheLoads.load(
	std::memory_order_relaxed);
}

uint64_t
BObolLodService::residentMeshHitCountForDiagnostics(void) const
{
    return this->p->residentMeshHits.load(
	std::memory_order_relaxed);
}

uint64_t
BObolLodService::residentMeshCompactionCountForDiagnostics(void) const
{
    std::lock_guard<std::mutex> lock(this->p->mutex);
    return this->p->residentMeshCompactions;
}

uint64_t
BObolLodService::residentMeshEvictionCountForDiagnostics(void) const
{
    std::lock_guard<std::mutex> lock(this->p->mutex);
    return this->p->residentMeshEvictions;
}

size_t
BObolLodService::pendingResidentMeshCompactionCountForDiagnostics(void) const
{
    std::lock_guard<std::mutex> lock(this->p->mutex);
    return lod_service_pending_compaction_count_unlocked(this->p);
}

SbBool
BObolLodService::residentMeshCompactionPlanForDiagnostics(
    uint64_t consumerId, uint64_t *demandRevision,
    size_t *candidateCount) const
{
    if (demandRevision)
	*demandRevision = 0;
    if (candidateCount)
	*candidateCount = 0;
    if (!consumerId)
	return FALSE;

    std::lock_guard<std::mutex> lock(this->p->mutex);
    if (!this->p->residentMeshCompactionWork.empty() ||
	this->p->residentMeshCompactionsInFlight != 0)
	return FALSE;
    const auto queuedResults =
	this->p->residentMeshCompactionResults.find(consumerId);
    if (queuedResults != this->p->residentMeshCompactionResults.end() &&
	!queuedResults->second.empty())
	return FALSE;
    const uint64_t residentRevision =
	this->p->residentMeshRevision.load(std::memory_order_relaxed);
    const auto consumer =
	this->p->residentMeshConsumerDemands.find(consumerId);
    if (consumer == this->p->residentMeshConsumerDemands.end() ||
	consumer->second.planning ||
	!lod_resident_consumer_snapshot_current(consumer->second) ||
	consumer->second.completedPlanRevision != consumer->second.revision ||
	!consumer->second.residentRevision ||
	consumer->second.residentRevision != residentRevision)
	return FALSE;
    if (demandRevision)
	*demandRevision = consumer->second.completedPlanRevision;
    if (candidateCount)
	*candidateCount = consumer->second.completedCandidateCount;
    return TRUE;
}

size_t
BObolLodService::queuedResidentMeshCompactionResultCountForDiagnostics(
    uint64_t consumerId) const
{
    if (!consumerId)
	return 0;
    std::lock_guard<std::mutex> lock(this->p->mutex);
    const auto found =
	this->p->residentMeshCompactionResults.find(consumerId);
    return found == this->p->residentMeshCompactionResults.end() ?
	0 : found->second.size();
}

/*
 * Local Variables:
 * tab-width: 8
 * mode: C++
 * indent-tabs-mode: t
 * c-file-style: "stroustrup"
 * End:
 * ex: shiftwidth=4 tabstop=8
 */
