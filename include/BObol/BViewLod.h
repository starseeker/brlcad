/*                    B V I E W L O D . H
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 */
/** @file BObol/BViewLod.h */

#ifndef BOBOL_BVIEWLOD_H
#define BOBOL_BVIEWLOD_H

#include "BObol/BDefines.h"
#include "BObol/BLodRealization.h"
#include "BObol/BPresentationPreparation.h"

#include <Obol/cad/CadPresentationPreparation.h>
#include <Obol/cad/CadViewState.h>

#include <Inventor/SbBasic.h>
#include <Inventor/SbBox.h>
#include <Inventor/SbString.h>
#include <Inventor/SbVec3f.h>
#include <Inventor/elements/SoElement.h>
#include <Inventor/elements/SoSubElement.h>
#include <Inventor/nodes/SoGroup.h>

#include <array>
#include <map>
#include <memory>
#include <stddef.h>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

class SoAction;
class SoCallbackAction;
class SoGetBoundingBoxAction;
class SoGLRenderAction;
class SoNode;
class SoPickAction;
class SoState;
class SoBRLMeshShape;
class SoBRLDatabaseSource;
class SoCADAssembly;
struct BObolLodPopulationIdentity;
class BObolRetainedAllocationTransaction;
class BObolCadPopulationIdentityRegistry;
class BObolExactSampleIdentity;

/**
 * View-local active LoD bindings for shared Obol geometry.
 *
 * Shared database objects keep their full-detail/source identity in the scene
 * graph.  Each view controller owns one BObolViewLodState that records the
 * active display payloads selected for that view.  Coin actions reach the
 * state through SoBRLViewLodElement rather than by mutating shared mesh nodes.
 */
class BOBOL_EXPORT BObolViewLodState
{
public:
    /** A projected feature at least this many pixels across is visually
     * prominent enough to receive protected refinement priority. */
    static constexpr double ProminentFootprintPixels = 16.0;

    /** Largest target-normalized screen error accepted as recognizable for
     * a prominent, unhighlighted feature. */
    static constexpr double ProminentMaximumNormalizedError = 3.0;

    /** Projected-error form of the prominent-feature quality contract.
     * Keeping this conversion beside the normalized limit prevents view
     * policy, allocation, and diagnostics from silently applying different
     * floors to fractional-pixel targets. */
    static constexpr double prominentMaximumProjectedError(
	double targetPixelError)
    {
	return targetPixelError * ProminentMaximumNormalizedError;
    }

    struct BOBOL_EXPORT CadStructuralProjectionHistogram {
        static constexpr size_t BucketCount = 7;
        std::array<size_t, BucketCount> cumulativeCount = {};
        size_t visibleCount = 0;
        /* Diagnostic digest only; exactness is established by the enclosing
         * completed-frame observation, not by revision equality. */
        uint64_t revision = 0;
        SbBool exact = FALSE;
    };

    /** Renderer-neutral aggregate of the most recent complete-frame CAD GPU
     * resource snapshots.  Assembly identity is deduplicated before summing. */
    struct BOBOL_EXPORT CadGpuResourceStatus {
        size_t trackedBufferBytes = 0;
        size_t ordinaryPartBufferBytes = 0;
        size_t progressiveCutBufferBytes = 0;
        size_t progressiveActiveCutBytes = 0;
        size_t batchBufferBytes = 0;
        size_t triangleAtlasAllocatedBytes = 0;
        size_t triangleAtlasLiveBytes = 0;
        size_t triangleAtlasConfiguredCapacityBytes = 0;
        size_t triangleAtlasPartCount = 0;
        size_t triangleAtlasPageCount = 0;
        uint64_t ordinaryPartFullUploadBytes = 0;
        uint64_t ordinaryPartSuffixUploadBytes = 0;
        uint64_t ordinaryPartGpuCopyBytes = 0;
        uint64_t ordinaryPartLineageReuseCount = 0;
        uint64_t ordinaryPartLineageReplacementCount = 0;
        uint64_t triangleAtlasFullUploadBytes = 0;
        uint64_t triangleAtlasSuffixUploadBytes = 0;
        uint64_t triangleAtlasLineageReuseCount = 0;
        size_t pressureProxyCount = 0;
        uint64_t progressiveEvictionCount = 0;
        uint64_t triangleAtlasReclamationCount = 0;
        /* Exact non-reused identity of the contributing assembly/frame set. */
        uint64_t sampleSerial = 0;
        SbBool memoryPressure = FALSE;
    };

    /** Aggregate finite-work certificate for the exact retained renderer
     * targets sampled after the most recent CAD presentation traversal.
     *
     * targetSignature is diagnostic identity only.  Renderer control uses
     * exact CadPresentationPreparationTarget equality; the signature lets
     * trace consumers compare ranks without exposing Obol implementation
     * types through BObol's controller status. */
    struct BOBOL_EXPORT CadPresentationPreparationStatus {
        uint64_t targetSignature = 0;
        uint64_t totalUnits = 0;
        uint64_t completedUnits = 0;
        uint64_t remainingUnits = 0;
        uint64_t reservedBytes = 0;
        size_t targetCount = 0;
        size_t preparingTargetCount = 0;
        size_t constrainedTargetCount = 0;
        size_t failedTargetCount = 0;
        size_t invalidTargetCount = 0;
    };

    enum NormalStyle {
	NORMAL_AUTHORED = 0,
	NORMAL_FLAT = 1,
	NORMAL_SMOOTH = 2
    };

    /* A source result is consumed by the current compact population, is
     * already represented by an equal retained publication, or was overtaken
     * by a source/demand generation and must be requested again.  Malformed
     * provider results are recorded as terminal occurrence failures and
     * therefore count as accepted convergence evidence. */
    enum class SourceResultDisposition {
	ACCEPTED = 0,
	RETRY_CURRENT_DEMAND,
	UNCHANGED
    };

    struct BOBOL_EXPORT MeshPayload {
	BObolLodMeshPayload mesh;
	BObolLodProgressiveMeshPtr progressiveMesh;
	SbString sourcePath;
	SbString sourceName;
	SbString sourceIdentity;
	SbString cacheIdentity;
	SbString cacheKey;
	uint64_t sourceContentHash;
	int resultKind;
	int qualityTier;
	int providerStatus;
	int activeCut;
	int residentCut;
	int requestedCut;
	std::vector<uint32_t> requiredChunks;
	uint64_t residentAdmissionRevision;
	uint64_t viewRevision;
	uint64_t policyRevision;
	BObolLodCounts counts;
	SbBox3f bounds;
	SbBool hasSnappedPoints;
	SbBool hasNormals;
	SbBool shadedCullBackfaces;
	SbBool memoryLimited;
	SbString diagnostic;

	MeshPayload(void);
	SbBool isValid(void) const;
	size_t estimateBytes(void) const;
	int getTriangleCount(void) const;
	SbBool getTriangleVertexIndices(int triangleIndex,
					int &indexA,
					int &indexB,
					int &indexC) const;
	SbBool getTriangle(int triangleIndex,
			   SbVec3f &a,
			   SbVec3f &b,
			   SbVec3f &c) const;
    };
    typedef std::shared_ptr<MeshPayload> MeshPayloadPtr;

    struct BOBOL_EXPORT ProxyPayload {
	BObolLodProxy proxy;
	SbString sourcePath;
	SbString sourceName;
	SbString sourceIdentity;
	SbString cacheIdentity;
	SbString cacheKey;
	int resultKind;
	int qualityTier;
	int providerStatus;
	uint64_t viewRevision;
	uint64_t policyRevision;
	BObolLodCounts counts;
	SbBox3f bounds;
	SbString diagnostic;

	ProxyPayload(void);
	SbBool isValid(void) const;
	size_t estimateBytes(void) const;
    };
    typedef std::shared_ptr<ProxyPayload> ProxyPayloadPtr;

    struct BOBOL_EXPORT CadPayload {
	typedef std::array<BObolLodCounts,
	    BOBOL_MESH_LOD_CUT_COUNT_MAX> ProjectedCutCounts;
	/* Element zero is the minimum drawable cost; element 1 + cut is the
	 * cost under that renderer-wide progressive ceiling.  This is ephemeral
	 * view bookkeeping, computed when the payload enters the aggregate and
	 * consumed when it leaves. */
	typedef std::array<size_t,
	    BOBOL_MESH_LOD_CUT_COUNT_MAX + 1> RenderCostMetrics;

	BObolLodMeshPayload mesh;
	BObolLodProgressiveMeshPtr progressiveMesh;
	std::shared_ptr<const Obol::PartGeometry> preparedCadGeometry;
	uint64_t preparedCadGeometryRevision;
	std::vector<BObolLodPresentationLayer> presentationLayers;
	BObolLodProxy proxy;
	SbString sourcePath;
	SbString sourceName;
	SbString sourceIdentity;
	SbString sourceInstanceKey;
	SbString sourceBindingKey;
	uint64_t sourceRoutingId;
	/* Compact registry generation which authenticated sourceEntryIndex when
	 * this payload was published. */
	uint64_t sourcePopulationEpoch;
	/* Validated source-local compact index, or UINT32_MAX for a noncompact
	 * binding.  This avoids repeated string hashing in 50k/150k retained
	 * allocation passes without making an index the semantic identity. */
	uint32_t sourceEntryIndex;
	SbString cacheIdentity;
	SbString cacheKey;
	uint64_t sourceContentHash;
	uint64_t databaseRevision;
	uint64_t sourceRevision;
	int resultKind;
	int qualityTier;
	int providerStatus;
	int drawMode;
	int normalStyle;
	float normalCreaseAngle;
	int activeCut;
	int residentCut;
	int requestedCut;
	/* requiredChunks is the newest owner-thread spatial demand.  The
	 * immutable renderer generation may temporarily predate it while a
	 * cumulative suffix/page load is in flight; presentedChunks records the
	 * page set which that generation can coherently present. */
	std::vector<uint32_t> requiredChunks;
	std::vector<uint32_t> presentedChunks;
	/* Exact scene-budget allocation for this occurrence.  requestedCut is
	 * unconstrained view demand; allocatedCut is the richest cut this
	 * view/policy/mode may present inside the measured aggregate allowance.
	 * Keeping the result on the authoritative occurrence makes bounded GUI
	 * windows and asynchronous resident growth apply one immutable allocation
	 * rather than reconstructing it from a scalar ceiling. */
	int allocatedCut;
	int allocationDrawMode;
	uint64_t allocationViewRevision;
	uint64_t allocationPolicyRevision;
	/* Nonzero values belong to an owner-state allocation transaction.  The
	 * fields above are visible to consumers only after this serial becomes
	 * the state's active serial; serial zero is an immediate single-payload
	 * update used by small/offline paths. */
	uint64_t allocationPlanSerial;
	float projectedPixelDiameter;
	float projectedPixelArea;
	float projectedPixelPerimeter;
	SbBool projectedBoundsContained;
	float targetPixelError;
	/* A bounded demand window already classifies the spatial ranges visible
	 * for this occurrence.  Retain that immutable per-cut population only
	 * when the occurrence straddles the frustum; the quiet scene allocator
	 * can then consume the exact census without traversing the mesh hierarchy
	 * again on the owner thread.  Fully contained and unclustered occurrences
	 * deliberately keep this null and use ordinary whole-prefix counts. */
	std::shared_ptr<const ProjectedCutCounts> projectedCutCounts;
	std::unique_ptr<RenderCostMetrics> renderCostMetrics;
	uint64_t projectedCutCountsViewRevision;
	uint64_t projectedCutCountsPolicyRevision;
	uint64_t projectedCutCountsMeshRevision;
	uint64_t residentAdmissionRevision;
	uint64_t viewRevision;
	uint64_t policyRevision;
	uint8_t visualEmphasis;
	BObolLodCounts counts;
	SbBox3f bounds;
	SbBool hasSnappedPoints;
	SbBool hasNormals;
	SbBool shadedCullBackfaces;
	/* A parked occurrence retains its payload identity and shared asset while
	 * contributing no active presentation cost.  Presentation synchronization
	 * suppresses both its mesh and the authored structural fallback. */
	SbBool presentationActive;
	SbBool memoryLimited;
	SbString diagnostic;
	/* Non-owning provenance for O(1) validation of metadata-only hot-path
	 * updates.  A CadPayload is never published independently of its view
	 * state; raw payload handles have the same lifetime contract. */
	const BObolViewLodState *ownerState;

	CadPayload(void);
	SbBool isValid(void) const;
	SbBool normalPresentationMatches(int style, float creaseAngle) const;
	size_t estimateBytes(void) const;
    };
    typedef std::shared_ptr<CadPayload> CadPayloadPtr;

    BObolViewLodState(void);
    ~BObolViewLodState(void);
    BObolViewLodState(const BObolViewLodState &) = delete;
    BObolViewLodState &operator=(const BObolViewLodState &) = delete;

    /** Complete generic Obol policy for this view.  Per-presentation draw
     * and pick channels are applied by SoBRLCadAssembly at traversal time. */
    Obol::CadViewState cadPresentationViewState(void) const;

    void clear(void);
    SbBool applyMeshResult(const SoBRLMeshShape *shape,
			   const BObolLodResult &result);
    SbBool applyProxyResult(const SoBRLMeshShape *shape,
			    const BObolLodResult &result);
    SbBool applyDisplayResult(const SoBRLMeshShape *shape,
			      const BObolLodResult &result);
    SbBool applySourceResult(const SoBRLDatabaseSource *source,
	const BObolLodResult &result);
    /** Atomically replace one retained compact mesh occurrence with a
     * capacity-certified terminal OBB.  This explicit downgrade is reserved
     * for an exact renderer audit which proved that the richer payload could
     * not produce a presentation; normal provider publication remains
     * monotonic in representation rank. */
    SbBool replaceCadPayloadWithTerminalProxy(
	const SoBRLDatabaseSource *source, const CadPayload *payload,
	const BObolLodResult &result);
    SbBool consumeDisplayResult(const SoBRLMeshShape *shape,
	BObolLodResult &result);
    SourceResultDisposition consumeSourceResult(
	const SoBRLDatabaseSource *source,
	BObolLodResult &result);
    const MeshPayload *findMesh(const SoBRLMeshShape *shape) const;
    const MeshPayload *findMeshForResult(const BObolLodResult &result) const;
    const ProxyPayload *findProxy(const SoBRLMeshShape *shape) const;
    const ProxyPayload *findProxyForResult(const BObolLodResult &result) const;
    const CadPayload *findCad(const SoBRLDatabaseSource *source) const;
    void findCadPayloads(const SoBRLDatabaseSource *source,
	std::vector<const CadPayload *> &payloads) const;
    /* Hot-path variant for scene planning and telemetry.  Compact
     * occurrence identity, rather than container iteration order, provides
     * determinism to those consumers, so avoid sorting thousands of payload
     * strings on every camera epoch. */
    void findCadPayloadsUnordered(const SoBRLDatabaseSource *source,
	std::vector<const CadPayload *> &payloads) const;
    const CadPayload *findCadForOccurrence(
	const SoBRLDatabaseSource *source,
	const SbString &occurrenceKey) const;
    /** Resolve a compact occurrence through its validated positional hint.
     * The index is deliberately not semantic identity: @p occurrenceKey must
     * match the payload currently occupying that slot.  This gives large
     * bounded planning passes O(1), allocation-free lookup while remaining
     * safe across compact-registry replacement and index reassignment. */
    const CadPayload *findCadForSourceEntry(
	const SoBRLDatabaseSource *source, uint32_t sourceEntryIndex,
	const SbString &occurrenceKey) const;
    /* Return a retained progressive or terminal asset representative for
     * direct occurrence binding.  Asset residency outlives an individual
     * display occurrence, so off-frustum admission does not force a reload. */
    const CadPayload *findCadForAsset(
	const SoBRLDatabaseSource *source,
	const SbString &assetPath) const;
    /** Return a view-local cut for progressive geometry retained directly by
     * a compact source, or -1 when the instance should use its authored cut.
     * The occurrence key and immutable geometry revision authenticate the
     * positional hint across registry and part replacement. */
    int residentCadProgressiveCut(const SoBRLDatabaseSource *source,
	uint32_t sourceEntryIndex, const SbString &occurrenceKey,
	uint64_t geometryRevision) const;
    /** Retarget an authored progressive compact part without cache, worker,
     * or geometry publication work.  Returns TRUE for a valid unchanged or
     * changed binding and FALSE for stale identity or an invalid cut. */
    SbBool retargetResidentCadProgressiveCut(
	const SoBRLDatabaseSource *source, uint32_t sourceEntryIndex,
	const SbString &occurrenceKey, int activeCut, int requestedCut,
	uint64_t viewRevision, uint64_t policyRevision);
    /** Re-publish one authoritative resident-progressive occurrence without
     * changing its cut, demand metadata, or allocation.  This presentation
     * repair is used when an exact render audit still observes the source
     * structural proxy for an otherwise valid view-local binding. */
    SbBool refreshResidentCadProgressivePresentation(
	const SoBRLDatabaseSource *source, uint32_t sourceEntryIndex,
	const SbString &occurrenceKey, uint64_t geometryRevision);
    /** Retire direct progressive bindings whose source population or
     * immutable part revision has been replaced.  Source delta journals keep
     * the common mutation path proportional to changed entries. */
    size_t synchronizeResidentCadProgressiveSource(
	const SoBRLDatabaseSource *source);
    const CadPayload *findCadForResult(const BObolLodResult &result) const;
    const CadPayload *findCadForResult(const SoBRLDatabaseSource *source,
	const BObolLodResult &result) const;
    /* A terminal provider failure is coverage by the source occurrence's
     * structural fallback, not an invitation to resubmit the identical work
     * every quiet-frame pump.  Failures are demand scoped: a new camera,
     * policy, source revision, or requested cut may try again. */
    SbBool hasCadOccurrenceTerminalFailure(
	const SoBRLDatabaseSource *source,
	const BObolLodRequest &request) const;
    /** Number of occurrence-scoped provider failures retained for the
     * current demand epochs.  This is diagnostic/error state, not a mesh
     * payload and not permission to call an ordinary structural box
     * converged. */
    size_t cadOccurrenceTerminalFailureCount(void) const;
    size_t cadOccurrenceTerminalFailureCountForSource(
	const SoBRLDatabaseSource *source) const;
    /* Failure suppression is exact-demand state.  Once the owning view or
     * policy epoch advances, no retained entry can match a new request and
     * keeping it would both grow stale bookkeeping and falsely report a
     * terminal error for the new demand. */
    void clearCadOccurrenceTerminalFailures(void);
    /* Change only a view-local PoP cut.  No source/cache work is performed;
     * the call succeeds only when the retained progressive asset already
     * contains the requested prefix. */
    SbBool retargetMeshPayload(const MeshPayload *payload, int activeCut,
	int requestedCut, uint64_t viewRevision, uint64_t policyRevision);
    /** Retarget one retained CAD occurrence and record the exact view demand
     * which selected it.  Progressive payloads may select any already
     * resident cut.  A terminal full-detail payload retains its immutable
     * geometry while refreshing only camera-dependent presentation metadata.
     * Keeping the projection with either payload lets later bounded recovery
     * retain perceptual ordering without reprojecting or sorting an entire
     * large scene on the owner thread. */
    SbBool retargetCadPayload(const CadPayload *payload, int activeCut,
	const BObolLodRequest &demand);
    /** Refresh the view-local demand carried by a retained terminal proxy.
     * The proxy geometry remains unchanged and may still be replaced by a
     * richer result.  @p presentationCounts must describe that proxy in the
     * requested renderer channel so the next allocation prices it correctly.
     * This transition invalidates an allocation for the preceding demand
     * epoch without journaling a geometry mutation. */
    SbBool retargetCadProxyPayload(const CadPayload *payload,
	const BObolLodRequest &demand,
	const BObolLodCounts &presentationCounts);
    /** Re-publish the retained representation binding for one occurrence.
     * This is a presentation repair only: it neither changes mesh data nor
     * invalidates the scene allocation.  Callers use it when an exact render
     * audit finds a structural fallback even though its view payload is
     * already drawable. */
    SbBool refreshCadPayloadPresentation(const CadPayload *payload);
    /* Record a metadata-only aggregate render-budget decision.  This neither
     * changes the active presentation nor journals an occurrence mutation;
     * later bounded windows consume it when its epochs and draw mode match. */
    SbBool setCadAllocatedCut(const CadPayload *payload, int allocatedCut,
	uint64_t viewRevision, uint64_t policyRevision, int drawMode);
    /** Return the currently published allocation for one occurrence, or -1
     * when its plan, view, policy, or renderer channel is stale.  Both the
     * submission and result-publication paths must use this query so an
     * asynchronously prepared cut cannot be admitted by one and rejected by
     * the other. */
    int currentCadAllocatedCut(const CadPayload *payload,
	uint64_t viewRevision, uint64_t policyRevision, int drawMode) const;
    /** Reserve an unpublished allocation serial for a resumable plan. */
    uint64_t beginCadAllocationPlan(void);
    /** Stage one allocation inside an unpublished resumable plan.  Staged
     * metadata is ignored by presentation consumers until the matching plan
     * is committed. */
    SbBool stageCadAllocatedCut(const CadPayload *payload, int allocatedCut,
	uint64_t viewRevision, uint64_t policyRevision, int drawMode,
	uint64_t planSerial);
    /** Atomically expose all payload fields staged with @p planSerial. */
    SbBool commitCadAllocationPlan(uint64_t planSerial,
	uint64_t cadRevision, uint64_t residentDemandRevision,
	uint64_t viewRevision, uint64_t policyRevision,
	size_t fixedCadPresentationCost);
    /** True while @p planSerial still owns the unpublished staging slot. */
    SbBool isCadAllocationPlanCurrent(uint64_t planSerial) const;
    /** Serial against which consumers validate staged allocation metadata. */
    uint64_t activeCadAllocationPlan(void) const;
    /* TRUE when the plan's O(1) population certificate is still current.
     * Geometry adoption, view/policy epoch, draw mode, and occurrence
     * population changes invalidate it at their owner-thread mutation points.
     * Background immutable-generation work is not view state until adopted.
     * Active-cut-only changes made while applying the plan deliberately
     * preserve it. */
    SbBool cadAllocationPlanCoversCurrentPopulation(
	uint64_t planSerial, uint64_t viewRevision,
	uint64_t policyRevision, size_t fixedCadPresentationCost) const;
    /** TRUE when the current population certificate is valid and every
     * progressive occurrence stores a drawable presentation of the cut and
     * spatial population assigned by that plan. */
    SbBool cadAllocationPlanCutsApplied(
	uint64_t planSerial, uint64_t viewRevision,
	uint64_t policyRevision, size_t fixedCadPresentationCost) const;
    /** Number of occurrences in the active allocation whose retained
     * presentation does not yet realize its assigned cut/population. */
    size_t cadAllocationMismatchCount(void) const;
    /** TRUE when this occurrence realizes its current allocation's cut,
     * spatial population, and renderer channel. */
    SbBool cadAllocatedPresentationApplied(
	const CadPayload *payload, uint64_t viewRevision,
	uint64_t policyRevision, int drawMode) const;
    /** Activate or park a retained occurrence without discarding its binding. */
    SbBool setCadPayloadActive(const CadPayload *payload, SbBool active);
    /* Remove one view-local display binding while retaining its shared asset.
     * The source occurrence's structural fallback becomes visible again. */
    SbBool removeCadPayload(const CadPayload *payload);
    SbBool removeMeshPayload(const MeshPayload *payload);
    size_t bindingCount(void) const;
    size_t payloadCount(void) const;
    size_t meshPayloadCount(void) const;
    size_t proxyPayloadCount(int proxyKind = BOBOL_LOD_PROXY_NONE) const;
    size_t cadPayloadCount(void) const;
    /** Return the number of retained occurrence bindings owned by one source
     * without copying or walking the source's payload table. */
    size_t cadPayloadCountForSource(
	const SoBRLDatabaseSource *source) const;
    size_t cadMeshPayloadCount(void) const;
    /** Return the number of view-managed progressive CAD occurrences,
     * including service payloads and immutable resident progressive parts.
     * Full-detail siblings remain part of cadMeshPayloadCount(). */
    size_t cadProgressivePayloadCount(void) const;
    /** TRUE when every retained CAD mesh payload has immutable renderer data
     * for its current cut and spatial-page demand.  Maintained incrementally
     * so terminal presentation checks remain O(1) at vehicle-scale object
     * counts. */
    SbBool cadMeshPresentationsReady(void) const;
    size_t residentCadProgressiveCount(void) const;
    int minimumResidentCadProgressiveActiveCut(void) const;
    int maximumResidentCadProgressiveActiveCut(void) const;
    int minimumResidentCadProgressiveRequestedCut(void) const;
    int maximumResidentCadProgressiveRequestedCut(void) const;
    /** True when at least one CAD payload has a view-refinable progressive
     * mesh.  A structural or sampled cold preview is useful presentation,
     * but it does not satisfy tests or clients which require PoP refinement. */
    SbBool hasCadProgressivePayload(void) const;
    size_t cadMeshPayloadCountForSource(
	const SoBRLDatabaseSource *source) const;
    /** Copy the exact occurrence identities whose retained mesh cut has not
     * yet reached its current view target.  Maintained incrementally so a
     * stable refinement pass can visit only its work frontier rather than
     * rediscovering it by projecting every source leaf. */
    void unsatisfiedCadOccurrenceKeys(
        const SoBRLDatabaseSource *source,
        uint64_t residentAdmissionRevision,
        std::vector<SbString> &occurrenceKeys) const;
    /** Copy only resident-memory denials made actionable by a newer service
     * admission epoch.  This is the capacity-recovery frontier: ordinary
     * scene-budget quality debt is deliberately excluded so one reclaimed
     * asset cannot restart a complete large-scene demand pass. */
    void retriableMemoryLimitedCadOccurrenceKeys(
        const SoBRLDatabaseSource *source,
        uint64_t residentAdmissionRevision,
        std::vector<SbString> &occurrenceKeys) const;
    /** TRUE when at least one compact CAD occurrence carries a resident-
     * memory denial from an older service admission epoch.  This query is
     * maintained at payload mutation points and is therefore O(1), including
     * for very large compact occurrence populations. */
    SbBool hasRetriableMemoryLimitedCadPayload(
	uint64_t residentAdmissionRevision) const;
    /** Include legacy direct-shape payloads in the stale-denial query.
     * Compact CAD remains O(1); the legacy population is intentionally small
     * and is scanned only when the service reports a new admission epoch. */
    SbBool hasRetriableMemoryLimitedPayload(
	uint64_t residentAdmissionRevision) const;
    size_t cadProxyPayloadCount(int proxyKind = BOBOL_LOD_PROXY_NONE) const;
    /** Count current display payloads and those which have reached their
     * recorded view target.  This is telemetry only and does not mutate or
     * sort the hot occurrence maps. */
    void convergencePayloadCounts(size_t &active,
	size_t &satisfied, size_t &memoryLimited) const;
    /* O(1) for the compact CAD path.  Legacy shape payloads are included for
     * completeness and are expected to remain a small population. */
    size_t memoryLimitedPayloadCount(void) const;
    /* Estimated triangles submitted by the active view-local cuts.  Shared
     * arrays are counted once per displayed occurrence because render cost
     * follows instances, not storage aliases. */
    size_t activeFaceCount(void) const;
    /** Active faces which belong to source geometry rather than a temporary
     * cold-start coverage representation.  activeFaceCount() intentionally
     * continues to report the renderer's total triangle population. */
    size_t activeSourceFaceCount(void) const;
    /** Number of active occurrences with at least one genuine source-mesh
     * presentation.  Unlike a face count, this remains meaningful in wire
     * drawing modes. */
    size_t activeSourceMeshOccurrenceCount(void) const;
    /** Number of active occurrences which still present a generated
     * cold-start coverage layer.  An occurrence may contribute to this and
     * activeSourceMeshOccurrenceCount() while validated spatial pages arrive. */
    size_t temporaryCoverageOccurrenceCount(void) const;
    /* Multi-cost scheduler population in shaded-triangle equivalents. */
    size_t activeRenderCost(void) const;
    /** O(1) CAD-only portion of activeRenderCost(). */
    size_t activeCadRenderCost(void) const;

    /** Return the active cost of occurrence payloads whose cuts are owned by
     * the retained CAD allocator.  Compact resident-progressive geometry has a
     * separate cut owner and is therefore deliberately excluded. */
    size_t allocationManagedCadRenderCost(void) const;
    /** Return retained render work outside occurrence-local CAD allocation.
     * Applying a CAD allocation changes activeRenderCost() and
     * allocationManagedCadRenderCost() by the same amount, so this remains a
     * stable allocator input rather than feedback from the presented cut. */
    size_t allocationUnmanagedRenderCost(void) const;
    /* Irreducible retained PoP population in the same weighted units as
     * activeRenderCost().  This is the cost after every currently displayed
     * progressive occurrence has been retargeted to its minimum drawable
     * prefix; it lets the controller distinguish reducible triangle detail
     * from a genuine per-visible-object floor before aggregating objects into
     * point proxies. */
    size_t minimumActiveRenderCost(void) const;
    /** O(1) CAD-only portion of minimumActiveRenderCost(). */
    size_t minimumActiveCadRenderCost(void) const;
    /* Actual retained CAD primitive submissions from the most recently
     * completed render.  Returns FALSE when any active CAD presentation did
     * not publish an exact completed-frame work record. */
    SbBool lastCadPresentedPrimitiveCount(size_t &primitives) const;
    /* Exact submitted work translated into the same weighted units as
     * activeRenderCost and scene admission.  Unlike a triangle-ratio
     * estimate, this preserves shaded and wire population costs. */
    SbBool lastCadPresentedRenderCost(size_t &cost) const;
    /** TRUE when every retained CAD assembly completed all drawing channels
     * for the latest traversal.  Deadline-stopped point/wire-only buffers are
     * coherent GL results, but are not complete presentation frames. */
    SbBool lastCadPresentationFrameExact(void) const;
    /** Exact presentation classification for the newest completed CAD frame.
     * Mesh occurrences, subpixel point surrogates, and ordinary structural
     * boxes are deliberately separate: only the first two can satisfy a
     * successful current-view coverage proof. */
    SbBool lastCadPresentationOccurrenceCoverage(
	size_t &subpixelOccurrences, size_t &structuralBoxes) const;
    /** TRUE when every active assembly's complete point classifier consumed
     * its current view-allocation protection set.  This certifies retained
     * plan state; lastCadPresentationFrameExact() separately certifies that
     * the plan reached the framebuffer. */
    SbBool cadPointProxyProtectionClassified(void) const;
    /** Aggregate 1/2/4/8/16/32/64-pixel cumulative distribution produced by
     * the renderer's exact current-view structural proxy classifier. */
    SbBool lastCadStructuralProjectionHistogram(
	CadStructuralProjectionHistogram &histogram) const;
    /* Latest completed asynchronous GPU timer aggregate.  The serial is an
     * exact non-reused identity for the contributing assembly/sample tuples. */
    SbBool lastCadGpuMeasurement(size_t &faces,
	uint64_t &nanoseconds, uint64_t &serial,
	float &pointProxyPixelThreshold) const;
    /** TRUE when this view currently owns at least one retained CAD
     * presentation.  A completed zero-work CAD frame is not evidence for
     * calibrating the still-active occurrence population. */
    SbBool hasCadPresentationAssemblies(void) const;
    /** Exact non-reused change identity for the active assemblies' retained
     * CAD draw-attempt serials. */
    uint64_t cadPresentationExecutionSerial(void) const;
    /** Exact finite-work result observed during the most recent frame. */
    BObolCadPreparationProgress
        cadPresentationPreparationProgress(void) const;
    /** Exact-target renderer preparation rank observed in the latest CAD
     * frame.  For an unchanged nonzero targetSignature, remainingUnits must
     * decrease on every productive retry until the target is terminal. */
    CadPresentationPreparationStatus
	cadPresentationPreparationStatus(void) const;
    /** Snapshot the retained CAD assemblies immediately before one endpoint
     * presentation traversal.  The matching refresh call can then reject a
     * stale exact work record when a deadline stops traversal between CAD
     * assemblies or before an assembly reaches its renderer. */
    void beginCadPresentationFrame(void) const;
    /** Sample every unique active CAD assembly once after a complete frame.
     * The individual presentation, timer, replay, and resource queries below
     * then read one retained aggregate instead of independently walking the
     * source-presentation map. */
    void refreshCadPresentationFrameStatus(void) const;
    /** TRUE when at least one assembly entered its renderer during the most
     * recently observed frame, independently of whether the frame was exact. */
    SbBool lastCadPresentationFrameExecuted(void) const;
    /** Aggregate exact Obol-owned buffer accounting from unique active CAD
     * presentations.  Once the completed frame has been sampled this query
     * is O(1), never O(parts) or O(source presentations). */
    SbBool cadGpuResourceStatus(CadGpuResourceStatus &status) const;
    /* TRUE only when every active retained CAD presentation used a reusable
     * indirect command record or flattened transformed atlas in the most
     * recent frame. */
    SbBool lastCadPresentationUsedPreparedReplay(void) const;
    int maximumActiveProgressiveCut(void) const;
    /** Estimate the complete retained CAD population at one renderer-wide
     * progressive ceiling.  The aggregate is maintained at payload mutation
     * points, so the query is O(1) even for very large occurrence sets. */
    size_t cadRenderCostAtProgressiveCutCeiling(int cut) const;
    /** Return the richest renderer-wide progressive ceiling whose retained
     * CAD population fits @p renderCost.  Restrict the search to
     * @p maximumCut when it is non-negative.  Returns -1 when even the
     * minimum progressive population does not fit. */
    int cadProgressiveCutWithinRenderCost(size_t renderCost,
	int maximumCut = -1) const;
    /** For exactly one retained progressive CAD occurrence, return the
     * richest active cut whose exact cached submitted population fits the
     * scheduler's draw-mode-aware render-cost currency.  The query is
     * O(cuts), performs no realization or allocation, and returns -1 when
     * the scene is not the single-occurrence case. */
    int singleCadProgressiveCutWithinRenderCost(size_t renderCost) const;
    /** For one retained progressive CAD occurrence, return the deterministic
     * fraction of its independently retained parts which may advance from
     * @p baseCut to the next cut inside @p renderCost.  Returns zero when the
     * next population has no additional cost or no partial promotion fits. */
    float singleCadProgressiveNextFractionWithinRenderCost(
	size_t renderCost, int baseCut) const;
    /* Apply an O(1)-per-assembly render-only ceiling while the precise
     * occurrence allocator catches up with an interactive view. */
    void setCadPresentationProgressiveCutCeiling(
	int cut, float nextFraction = 0.0f) const;
    float cadPresentationProgressiveCutNextFraction(void) const;
    /* Collapse eligible micro-geometry into one point batch using the current
     * view's measured screen-error tolerance.  One pixel is the stable,
     * pixel-exact setting. */
    void setCadPresentationPointProxyPixelThreshold(float pixels) const;
    /** Apply a transient lower-fidelity floor while a large source inventory
     * is still being discovered.  The effective renderer threshold is the
     * coarser of this floor and the ordinary measured threshold above; reset
     * it to one when discovery settles.  Keeping the values separate prevents
     * streaming pressure from overwriting stable-view calibration. */
    void setCadPresentationDiscoveryPointProxyPixelThreshold(
	float pixels) const;
    /* Permit bounded reuse of the last exact camera-dependent CAD submission
     * during rotation/translation.  Zoom and quiet frames must disable it. */
    void setCadPresentationCameraMotionFrameReuse(SbBool enabled) const;
    size_t estimateDisplayMeshBytes(void) const;
    /* Report the richest already-resident, view-requested prefix of each
     * retained asset.  Presentation admission may draw a coarser activeCut
     * to meet the frame budget, but that must not discard useful data which
     * still fits the resident-memory budget.  A lower request after zoom-out
     * and explicit memory-pressure recovery remain valid compaction edges. */
    void residentMeshDemands(
	std::vector<BObolLodResidentDemand> &demands) const;
    uint64_t residentMeshDemandRevision(void) const;
    struct ResidentMeshCompactionAdoption {
	size_t publishedSourceCount = 0;
	SbBool allocationInvalidated = FALSE;
    };
    /* Adopt a compacted immutable asset generation and journal one exact
     * occurrence per affected source assembly.  Since every occurrence of
     * the asset references the same retained part, one source-local
     * publication swaps its geometry without scanning all instances.  A
     * backing-store trim which preserves every allocated active cut also
     * preserves the current scene-allocation certificate. */
    ResidentMeshCompactionAdoption applyResidentMeshCompaction(
	const BObolLodResidentCompaction &result);
    uint64_t cadRevision(void) const;
    /* Compact presentations consume occurrence-local changes without
     * rebuilding every leaf.  fullResync is TRUE when the authoritative
     * source state, rather than the returned keys, must be scanned. */
    void cadOccurrenceChangesSince(const SoBRLDatabaseSource *source,
	uint64_t revision, std::vector<SbString> &occurrenceKeys,
	SbBool &fullResync) const;
    void acknowledgeCadOccurrenceChanges(
	const SoBRLDatabaseSource *source, uint64_t revision) const;
    void noteResidentMeshesChanged(const char *reason);
    void setNormalStyle(NormalStyle style, float creaseAngleDegrees = 60.0f);
    NormalStyle getNormalStyle(void) const;
    float getNormalCreaseAngle(void) const;
    /* Drop only mesh/full-detail display data.  Coarse proxy bindings remain
     * resident so memory pressure degrades detail without emptying a scene. */
    size_t evictDisplayMeshPayloads(unsigned int *evictedMeshCount = NULL);
    size_t evictDisplayMeshes(unsigned int *evictedMeshCount = NULL);

    /* Presentation nodes are view-owned, not payload-owned.  A stable node
     * lets an active frame remain drawable while individual LoD occurrences
     * are replaced in place. */
    SoCADAssembly *findCadPresentation(const SoBRLDatabaseSource *source,
	SbString *contentKey = NULL) const;
    void setCadPresentation(const SoBRLDatabaseSource *source,
	SoCADAssembly *assembly, const SbString &contentKey = SbString("")) const;
    /* Retire view-owned CAD presentation assemblies for sources that are no
     * longer present in the render scene or whose source routing identity
     * changed, so frame exactness never waits on an unvisited assembly. */
    void pruneCadPresentations(
	const std::vector<SoBRLDatabaseSource *> &activeSources) const;

private:
    friend class BObolRetainedAllocationTransaction;

    uint64_t internCadPopulationIdentity(
	const BObolLodPopulationIdentity &identity,
	uint64_t cadRevision, uint64_t residentDemandRevision,
	uint64_t viewRevision, uint64_t policyRevision);

    struct CadPresentation {
	CadPresentation(void) : assembly(NULL), contentKey(""), sourceRoutingId(0) {}
	SoCADAssembly *assembly;
	SbString contentKey;
	/* Presentation nodes are reusable across view epochs, but never across
	 * database-source object lifetimes.  Semantic keys deliberately survive
	 * erase/redraw for payload reuse, so pointer/revision equality is not a
	 * sufficient lifetime test. */
	uint64_t sourceRoutingId;
    };

    void clearCadPresentations(void) const;
    SbBool applyMeshResultInternal(const SoBRLMeshShape *shape,
	BObolLodResult &result, SbBool consume);
    SbBool applyProxyResultInternal(const SoBRLMeshShape *shape,
	BObolLodResult &result, SbBool consume);
    SourceResultDisposition applySourceResultInternal(
	const SoBRLDatabaseSource *source, BObolLodResult &result,
	SbBool consume, const CadPayload *forcedReplacement = NULL);
    void recordCadOccurrenceFailure(const std::string &sourceBindingKey,
	const std::string &occurrenceKey, const BObolLodResult &result,
	int providerStatus);
    size_t adoptSharedCadPresentation(const CadPayload *publisher);
    std::unordered_map<std::string, MeshPayloadPtr> meshBindings;
    std::unordered_map<std::string, ProxyPayloadPtr> proxyBindings;
    /* One authoritative payload per source/occurrence.  cadBindings is only
     * for source-wide legacy shape/path/name lookups; compact occurrences
     * resolve directly through cadSourceBindings and never allocate a second
     * string-keyed alias. */
    std::unordered_map<std::string,
	std::unordered_map<std::string, CadPayloadPtr> > cadSourceBindings;
    /* Non-owning acceleration index for compact planning.  Ownership and
     * identity remain in cadSourceBindings; every lookup validates the
     * occurrence key before returning a slot. */
    std::unordered_map<uint64_t, std::vector<CadPayload *> >
	cadSourceEntryBindings;
    std::unordered_map<std::string,
	std::unordered_map<std::string, CadPayloadPtr> > cadAssetBindings;
    std::unordered_map<std::string,
	std::unordered_set<CadPayload *> > cadPayloadsByAssetKey;
    std::unordered_map<std::string, CadPayloadPtr> cadBindings;
    struct ResidentCadProgressiveCut {
	SbString occurrenceKey;
	int activeCut = -1;
	int requestedCut = -1;
	uint64_t viewRevision = 0;
	uint64_t policyRevision = 0;
	uint64_t geometryRevision = 0;
	size_t activeRenderCost = 0;
	size_t minimumRenderCost = 0;
	std::array<size_t, Obol::ProgressiveCutLimit> ceilingRenderCosts = {};
    };
    struct ResidentCadProgressiveSource {
	uint64_t populationEpoch = 0;
	uint64_t inventoryRevision = 0;
	std::unordered_map<uint32_t, ResidentCadProgressiveCut> cuts;
    };
    std::unordered_map<uint64_t, ResidentCadProgressiveSource>
	residentCadProgressiveCuts;
    size_t residentCadProgressiveActiveCutCounts[
	Obol::ProgressiveCutLimit];
    size_t residentCadProgressiveRequestedCutCounts[
	Obol::ProgressiveCutLimit];
    size_t residentCadProgressiveCountValue;
    size_t residentCadProgressiveActiveRenderCost;
    size_t residentCadProgressiveMinimumRenderCost;
    size_t residentCadProgressiveCeilingRenderCosts[
	Obol::ProgressiveCutLimit];
    struct CadOccurrenceFailure {
	uint64_t databaseRevision = 0;
	uint64_t sourceRevision = 0;
	uint64_t sourceContentHash = 0;
	uint64_t viewRevision = 0;
	uint64_t policyRevision = 0;
	int requestedCut = -1;
	int drawMode = BOBOL_LOD_DRAW_UNKNOWN;
	int qualityTier = BOBOL_LOD_QUALITY_METADATA;
	int providerStatus = BOBOL_LOD_PROVIDER_UNKNOWN;
    };
    std::unordered_map<std::string,
	std::unordered_map<std::string, CadOccurrenceFailure> >
	cadOccurrenceFailures;
    struct CadOccurrenceChange {
	uint64_t revision;
	SbString occurrenceKey;
    };
    mutable std::unordered_map<std::string,
	std::vector<CadOccurrenceChange> > cadOccurrenceChanges;
    uint64_t cadFullResyncRevision;
    uint64_t cadBindingsRevision;
    const uint64_t cadViewId;
    NormalStyle normalStyle;
    float normalCreaseAngle;
    mutable int cadPresentationProgressiveLodCeiling;
    mutable float cadPresentationProgressiveLodNextFraction;
    mutable float cadPresentationPointProxyPixelThreshold;
    mutable float cadPresentationDiscoveryPointProxyPixelThreshold;
    mutable SbBool cadPresentationCameraMotionFrameReuse;
    mutable std::unordered_map<std::string, CadPresentation> cadPresentations;
    /* Multiple semantic source keys may share one retained assembly.  Track
     * that uniqueness at mutation time so completed-frame policy never has
     * to allocate a temporary set or scan duplicate bindings. */
    mutable std::unordered_map<const SoCADAssembly *, size_t>
	cadPresentationAssemblyUseCounts;
    mutable std::unordered_map<const SoCADAssembly *, uint64_t>
	cadPresentationFrameStartExecutionSerials;
    mutable std::unordered_map<const SoCADAssembly *,
	Obol::CadPresentationPreparationSnapshot>
	cadPresentationFrameStartPreparationSnapshots;
    mutable SbBool cadPresentationFrameObservationArmed;
    /* The assembly renderer report is historical.  Pair its frame-start
     * observation with the retained occurrence revision so a mesh/result
     * publication cannot leave an earlier exact classifier report current. */
    mutable uint64_t cadPresentationFrameStartBindingsRevision;
    mutable SbBool cadPresentationFrameStatusValid;
    mutable BObolCadPreparationProgress cadLastPreparationProgress;
    mutable CadPresentationPreparationStatus cadLastPreparationStatus;
    mutable SbBool cadLastPresentedPrimitiveCountValid;
    mutable size_t cadLastPresentedPrimitiveCount;
    mutable SbBool cadLastPresentedRenderCostValid;
    mutable size_t cadLastPresentedRenderCost;
    mutable SbBool cadLastPresentationFrameExact;
    mutable SbBool cadLastPresentationFrameExecuted;
    mutable size_t cadLastSubpixelProxyCount;
    mutable size_t cadLastUncollapsedStructuralProxyCount;
    mutable CadStructuralProjectionHistogram
	cadLastStructuralProjectionHistogram;
    mutable SbBool cadLastGpuMeasurementValid;
    mutable size_t cadLastGpuFaces;
    mutable uint64_t cadLastGpuNanoseconds;
    mutable uint64_t cadLastGpuSerial;
    mutable std::unique_ptr<BObolExactSampleIdentity>
	cadGpuMeasurementIdentity;
    mutable float cadLastGpuPointProxyPixelThreshold;
    mutable SbBool cadLastPreparedReplay;
    mutable SbBool cadGpuResourceStatusValid;
    mutable CadGpuResourceStatus cadGpuResourceStatusValue;
    mutable std::unique_ptr<BObolExactSampleIdentity>
	cadGpuResourceSampleIdentity;
    mutable std::unique_ptr<BObolExactSampleIdentity>
	cadPresentationExecutionIdentity;
    /* Authoritative CAD occurrence telemetry is maintained at mutation
     * points.  These values are read on the presentation/UI thread several
     * times per frame; scanning and locking every resident progressive mesh
     * made nominally cheap HUD and scene-budget queries O(scene size). */
    size_t cadValidPayloadCount;
    size_t cadMeshPayloadCountValue;
    size_t cadProgressivePayloadCountValue;
    size_t cadLayeredProgressivePayloadCount;
    std::unordered_map<std::string, size_t> cadMeshPayloadCountsBySource;
    std::unordered_map<std::string,
	std::unordered_set<std::string>>
	cadUnsatisfiedOccurrencesBySource;
    size_t cadProxyPayloadCountValue;
    size_t cadSatisfiedMeshPayloadCount;
    size_t cadPresentableMeshPayloadCount;
    size_t cadMemoryLimitedMeshPayloadCount;
    /* Capacity epochs for memory-limited CAD payloads which still miss their
     * current pixel demand.  memoryLimitedPayloadCount() deliberately counts
     * every constrained payload for telemetry; only this actionable subset
     * may reopen provider work after reclamation. */
    std::map<uint64_t, size_t>
	cadUnsatisfiedMemoryLimitedAdmissionRevisionCounts;
    size_t cadActiveFaceCount;
    size_t cadActiveSourceFaceCount;
    size_t cadSourceMeshOccurrenceCount;
    size_t cadTemporaryCoverageOccurrenceCount;
    size_t cadActiveRenderCost;
    size_t cadMinimumActiveRenderCost;
    size_t cadDisplayMeshBytes;
    size_t cadProxyKindCounts[5];
    size_t cadProgressiveCutCounts[BOBOL_MESH_LOD_CUT_COUNT_MAX];
    /* Exact retained CAD cost after applying each renderer-wide PoP ceiling.
     * This deliberately prices the whole retained occurrence population;
     * camera culling and point aggregation can only make the real frame
     * cheaper. */
    size_t cadProgressiveCeilingRenderCosts[
	BOBOL_MESH_LOD_CUT_COUNT_MAX];
    /*
     * Retain the resident view-demand aggregate at the same mutation
     * points as the other payload telemetry.  Reconstructing this table from
     * tens of thousands of occurrences during a paint/quiet compaction made
     * an otherwise unrelated selection event stall the GUI thread.
     */
    struct CadResidentDemandState {
	size_t cutCounts[BOBOL_MESH_LOD_CUT_COUNT_MAX] = {};
	size_t channelCounts[4] = {};
	std::unordered_map<uint32_t, size_t> chunkCounts;
	size_t demandIndex = 0;
	int maximumCut = -1;
	unsigned int channelMask = 0;
    };
    std::unordered_map<std::string, CadResidentDemandState>
	cadResidentDemandStates;
    std::vector<BObolLodResidentDemand> cadResidentDemands;
    uint64_t cadResidentDemandRevision;
    std::unique_ptr<BObolCadPopulationIdentityRegistry>
	cadPopulationIdentityRegistry;
    uint64_t cadActiveAllocationPlanSerial;
    uint64_t cadNextAllocationPlanSerial;
    uint64_t cadAllocationPopulationRevision;
    uint64_t cadCertifiedAllocationPopulationRevision;
    uint64_t cadCertifiedAllocationViewRevision;
    uint64_t cadCertifiedAllocationPolicyRevision;
    size_t cadCertifiedFixedPresentationCost;
    size_t cadStagedAllocationMismatchCount;
    size_t cadActiveAllocationMismatchCount;
    void clearCadPayloadMetrics(void);
    void addCadMemoryLimitedMetric(const CadPayload *payload);
    void removeCadMemoryLimitedMetric(const CadPayload *payload);
    void addCadPayloadMetrics(const CadPayload *payload);
    void removeCadPayloadMetrics(const CadPayload *payload);
    void addCadResidentDemand(const CadPayload *payload);
    void removeCadResidentDemand(const CadPayload *payload);
    void removeResidentCadProgressiveMetrics(
	const ResidentCadProgressiveCut &binding);
    void invalidateCadAllocationCoverage(const char *reason);
    SbBool cadPayloadCoveredByActiveAllocation(
	const CadPayload *payload) const;
    void noteCadOccurrenceChanged(const std::string &sourceBindingKey,
	const SbString &occurrenceKey,
	SbBool invalidateAllocation = TRUE);
};

class BOBOL_EXPORT SoBRLViewLodElement : public SoElement
{
    typedef SoElement inherited;

    SO_ELEMENT_HEADER(SoBRLViewLodElement);

public:
    static void initClass(void);

    void init(SoState *state) override;
    void push(SoState *state) override;
    SbBool matches(const SoElement *element) const override;
    SoElement *copyMatchInfo(void) const override;

    static void set(SoState *state,
		    SoNode *node,
		    const BObolViewLodState *viewState);
    static const BObolViewLodState *get(SoState *state);

protected:
    virtual ~SoBRLViewLodElement(void);

private:
    const BObolViewLodState *viewState;
};

class BOBOL_EXPORT SoBRLViewLodGroup : public SoGroup
{
    typedef SoGroup inherited;

    SO_NODE_HEADER(SoBRLViewLodGroup);

public:
    SoBRLViewLodGroup(void);
    static void initClass(void);

    void setViewLodState(BObolViewLodState *viewState);
    BObolViewLodState *getViewLodState(void) const;
    void setSoftwareWireMode(int mode);
    int getSoftwareWireMode(void) const;

    virtual void doAction(SoAction *action) override;
    virtual void GLRender(SoGLRenderAction *action) override;
    virtual void callback(SoCallbackAction *action) override;
    virtual void getBoundingBox(SoGetBoundingBoxAction *action) override;
    virtual void pick(SoPickAction *action) override;

protected:
    virtual ~SoBRLViewLodGroup(void);

private:
    SbBool pushViewState(SoAction *action);
    void popViewState(SoAction *action, SbBool pushed);

    BObolViewLodState *viewState;
    int softwareWireMode;
};

BOBOL_EXPORT const BObolViewLodState::MeshPayload *
bobol_view_lod_mesh_for_action(SoAction *action,
				 const SoBRLMeshShape *shape);

BOBOL_EXPORT const BObolViewLodState::ProxyPayload *
bobol_view_lod_proxy_for_action(SoAction *action,
				  const SoBRLMeshShape *shape);

BOBOL_EXPORT const BObolViewLodState::CadPayload *
bobol_view_lod_cad_for_action(SoAction *action,
				const SoBRLDatabaseSource *source);

BOBOL_EXPORT const BObolViewLodState *
bobol_view_lod_state_for_action(SoAction *action);

#endif /* BOBOL_BVIEWLOD_H */
