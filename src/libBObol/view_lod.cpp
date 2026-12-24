/*                   V I E W _ L O D . C P P                      
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 */

#include "common.h"
#include "view_lod_private.h"


SO_ELEMENT_SOURCE(SoBRLViewLodElement);
SO_NODE_SOURCE(SoBRLViewLodGroup);


static uint64_t
view_lod_next_view_id(void)
{
    static std::atomic<uint64_t> nextId(1);
    return bobol_atomic_nonzero_identity_take(nextId);
}

bool
view_lod_float_bits_equal(float a, float b)
{
    return memcmp(&a, &b, sizeof(float)) == 0;
}

static std::string
view_lod_string_key(const char *prefix, const SbString &value)
{
    if (!prefix || value.getLength() == 0)
	return std::string();

    std::string key(prefix);
    key += ':';
    key += value.getString();
    return key;
}

static std::string
view_lod_shape_primary_key(const SoBRLMeshShape *shape)
{
    if (!shape)
	return std::string();

    std::string key = view_lod_string_key("identity",
					  shape->sourceIdentity.getValue());
    if (!key.empty())
	return key;

    key = view_lod_string_key("path", shape->sourcePath.getValue());
    if (!key.empty())
	return key;

    key = view_lod_string_key("name", shape->sourceName.getValue());
    if (!key.empty())
	return key;

    char buffer[64] = {0};
    snprintf(buffer, sizeof(buffer), "node:%p", static_cast<const void *>(shape));
    return std::string(buffer);
}

static void
view_lod_append_unique_key(std::vector<std::string> &keys,
			   const std::string &key)
{
    if (key.empty())
	return;

    for (size_t i = 0; i < keys.size(); i++) {
	if (keys[i] == key)
	    return;
    }

    keys.push_back(key);
}

void
view_lod_shape_keys(std::vector<std::string> &keys,
		    const SoBRLMeshShape *shape)
{
    if (!shape)
	return;

    view_lod_append_unique_key(keys, view_lod_string_key("identity",
			       shape->sourceIdentity.getValue()));
    view_lod_append_unique_key(keys, view_lod_string_key("path",
			       shape->sourcePath.getValue()));
    if (shape->sourcePath.getValue().getLength() > 1 &&
	shape->sourcePath.getValue().getString()[0] == '/')
	view_lod_append_unique_key(keys, std::string("path:") +
				   (shape->sourcePath.getValue().getString() + 1));
    view_lod_append_unique_key(keys, view_lod_string_key("name",
			       shape->sourceName.getValue()));
    view_lod_append_unique_key(keys, view_lod_shape_primary_key(shape));
}

void
view_lod_result_keys(std::vector<std::string> &keys,
		     const BObolLodResult &result)
{
    /* A compact occurrence may share both object path and object name with
     * siblings.  Its immutable identity is consequently the only valid
     * display binding key. */
    if (result.request.occurrenceKey.getLength() > 0) {
	view_lod_append_unique_key(keys, view_lod_string_key("occurrence",
			       result.request.occurrenceKey));
	return;
    }
    view_lod_append_unique_key(keys, view_lod_string_key("path",
			       result.request.objectPath));
    if (result.request.objectPath.getLength() > 1 &&
	result.request.objectPath.getString()[0] == '/')
	view_lod_append_unique_key(keys, std::string("path:") +
				   (result.request.objectPath.getString() + 1));
    view_lod_append_unique_key(keys, view_lod_string_key("name",
			       result.request.objectName));
}

static const char *
view_lod_leaf_name_from_path(const SbString &path)
{
    const char *p = path.getString();
    if (!p || !p[0])
	return "";
    const char *slash = strrchr(p, '/');
    return (slash && slash[1]) ? slash + 1 : p;
}

bool
view_lod_paths_equal(const SbString &a, const SbString &b)
{
    const char *ap = a.getString();
    const char *bp = b.getString();
    if (!ap || !bp)
	return false;
    if (ap[0] == '/')
	ap++;
    if (bp[0] == '/')
	bp++;
    return bu_strcmp(ap, bp) == 0;
}

std::string
view_lod_source_primary_key(const SoBRLDatabaseSource *source)
{
    if (!source)
	return std::string();

    std::string key = view_lod_string_key("instance",
					  source->instanceKey.getValue());
    if (!key.empty())
	return key;

    key = view_lod_string_key("realization",
			      source->realizationIdentity.getValue());
    if (!key.empty())
	return key;

    key = view_lod_string_key("path", source->path.getValue());
    if (!key.empty())
	return key;

    char buffer[64] = {0};
    snprintf(buffer, sizeof(buffer), "source:%p",
	     static_cast<const void *>(source));
    return std::string(buffer);
}

void
view_lod_source_keys(std::vector<std::string> &keys,
		     const SoBRLDatabaseSource *source)
{
    if (!source)
	return;

    view_lod_append_unique_key(keys, view_lod_string_key("instance",
			       source->instanceKey.getValue()));
    view_lod_append_unique_key(keys, view_lod_string_key("realization",
			       source->realizationIdentity.getValue()));
    view_lod_append_unique_key(keys, view_lod_string_key("path",
			       source->path.getValue()));
    if (source->path.getValue().getLength() > 1 &&
	source->path.getValue().getString()[0] == '/')
	view_lod_append_unique_key(keys, std::string("path:") +
				   (source->path.getValue().getString() + 1));
    view_lod_append_unique_key(keys, view_lod_string_key("name",
			       SbString(view_lod_leaf_name_from_path(
					    source->path.getValue()))));
    view_lod_append_unique_key(keys, view_lod_source_primary_key(source));
}

BObolViewLodState::MeshPayload::MeshPayload(void) :
    sourceContentHash(0),
    resultKind(BOBOL_LOD_RESULT_NONE),
    qualityTier(BOBOL_LOD_QUALITY_METADATA),
    providerStatus(BOBOL_LOD_PROVIDER_UNKNOWN),
    activeCut(-1),
    residentCut(-1),
    requestedCut(-1),
    residentAdmissionRevision(0),
    viewRevision(0),
    policyRevision(0),
    hasSnappedPoints(FALSE),
    hasNormals(FALSE),
    shadedCullBackfaces(FALSE),
    memoryLimited(FALSE)
{
}

SbBool
BObolViewLodState::MeshPayload::isValid(void) const
{
    return this->mesh.isValid() ||
	(this->progressiveMesh && this->progressiveMesh->isValid());
}

size_t
BObolViewLodState::MeshPayload::estimateBytes(void) const
{
    return sizeof(*this) + (this->progressiveMesh ? 0 :
	    this->mesh.points.size() * sizeof(SbVec3f) +
	   this->mesh.normals.size() * sizeof(SbVec3f) +
	   this->mesh.coordIndex.size() * sizeof(int32_t) +
	   this->mesh.faceIndex.size() * sizeof(int32_t) +
	   this->mesh.vertexIndex.size() * sizeof(int32_t));
}

int
BObolViewLodState::MeshPayload::getTriangleCount(void) const
{
    return static_cast<int>(this->mesh.coordIndex.size() / 3);
}

SbBool
BObolViewLodState::MeshPayload::getTriangleVertexIndices(int triangleIndex,
	int &indexA,
	int &indexB,
	int &indexC) const
{
    indexA = -1;
    indexB = -1;
    indexC = -1;
    if (triangleIndex < 0)
	return FALSE;

    size_t base = static_cast<size_t>(triangleIndex) * 3;
    if (base + 2 >= this->mesh.coordIndex.size())
	return FALSE;

    indexA = this->mesh.coordIndex[base];
    indexB = this->mesh.coordIndex[base + 1];
    indexC = this->mesh.coordIndex[base + 2];
    if (indexA < 0 || indexB < 0 || indexC < 0 ||
	static_cast<size_t>(indexA) >= this->mesh.points.size() ||
	static_cast<size_t>(indexB) >= this->mesh.points.size() ||
	static_cast<size_t>(indexC) >= this->mesh.points.size()) {
	indexA = -1;
	indexB = -1;
	indexC = -1;
	return FALSE;
    }

    return TRUE;
}

SbBool
BObolViewLodState::MeshPayload::getTriangle(int triangleIndex,
	SbVec3f &a,
	SbVec3f &b,
	SbVec3f &c) const
{
    int ia = -1;
    int ib = -1;
    int ic = -1;
    if (!this->getTriangleVertexIndices(triangleIndex, ia, ib, ic))
	return FALSE;

    a = this->mesh.points[static_cast<size_t>(ia)];
    b = this->mesh.points[static_cast<size_t>(ib)];
    c = this->mesh.points[static_cast<size_t>(ic)];
    return TRUE;
}

BObolViewLodState::ProxyPayload::ProxyPayload(void) :
    resultKind(BOBOL_LOD_RESULT_NONE),
    qualityTier(BOBOL_LOD_QUALITY_METADATA),
    providerStatus(BOBOL_LOD_PROVIDER_UNKNOWN),
    viewRevision(0),
    policyRevision(0),
    diagnostic("")
{
}

SbBool
BObolViewLodState::ProxyPayload::isValid(void) const
{
    return this->proxy.isValid();
}

size_t
BObolViewLodState::ProxyPayload::estimateBytes(void) const
{
    return sizeof(*this);
}


BObolViewLodState::CadPayload::CadPayload(void) :
    preparedCadGeometryRevision(0),
    sourceRoutingId(0),
    sourcePopulationEpoch(0),
    sourceEntryIndex(UINT32_MAX),
    sourceContentHash(0),
    databaseRevision(0),
    sourceRevision(0),
    resultKind(BOBOL_LOD_RESULT_NONE),
    qualityTier(BOBOL_LOD_QUALITY_METADATA),
    providerStatus(BOBOL_LOD_PROVIDER_UNKNOWN),
    drawMode(BOBOL_LOD_DRAW_UNKNOWN),
    normalStyle(BOBOL_LOD_NORMAL_AUTHORED),
    normalCreaseAngle(60.0f),
    activeCut(-1),
    residentCut(-1),
    requestedCut(-1),
    allocatedCut(-1),
    allocationDrawMode(BOBOL_LOD_DRAW_UNKNOWN),
    allocationViewRevision(0),
    allocationPolicyRevision(0),
    allocationPlanSerial(0),
    projectedPixelDiameter(0.0f),
    projectedPixelArea(0.0f),
    projectedPixelPerimeter(0.0f),
    projectedBoundsContained(FALSE),
    targetPixelError(0.0f),
    projectedCutCountsViewRevision(0),
    projectedCutCountsPolicyRevision(0),
    projectedCutCountsMeshRevision(0),
    residentAdmissionRevision(0),
    viewRevision(0),
    policyRevision(0),
    visualEmphasis(0),
    hasSnappedPoints(FALSE),
    hasNormals(FALSE),
    shadedCullBackfaces(FALSE),
    presentationActive(TRUE),
    memoryLimited(FALSE),
    ownerState(NULL)
{
}

static bool
view_lod_counts_equal(const BObolLodCounts &a, const BObolLodCounts &b)
{
    return a.faceCount == b.faceCount &&
	a.pointCount == b.pointCount &&
	a.originalPointCount == b.originalPointCount &&
	a.normalCount == b.normalCount &&
	a.lineCount == b.lineCount &&
	a.byteCount == b.byteCount;
}

static bool
view_lod_presentation_layers_equal(
    const std::vector<BObolLodPresentationLayer> &a,
    const std::vector<BObolLodPresentationLayer> &b)
{
    return a.size() == b.size() && std::equal(a.begin(), a.end(), b.begin(),
	[](const BObolLodPresentationLayer &left,
	   const BObolLodPresentationLayer &right) {
	    return left.geometry == right.geometry &&
		left.geometryRevision == right.geometryRevision &&
		left.activeCut == right.activeCut &&
		left.coverage == right.coverage &&
		left.layerKey == right.layerKey;
	});
}

/* A cumulative provider may publish the same immutable generation more than
 * once while demand is being coalesced.  Replacing the retained payload in
 * that case is not harmless bookkeeping: noteCadOccurrenceChanged() advances
 * the CAD revision and invalidates the scene allocation certificate, which can
 * make a tight-budget view alternate forever between the same two cuts. */
static bool
view_lod_cad_publication_unchanged(
    const BObolViewLodState::CadPayload &retained,
    const BObolViewLodState::CadPayload &candidate)
{
    if (!retained.progressiveMesh ||
	retained.progressiveMesh != candidate.progressiveMesh)
	return false;

    return retained.preparedCadGeometry == candidate.preparedCadGeometry &&
	retained.preparedCadGeometryRevision ==
	    candidate.preparedCadGeometryRevision &&
	view_lod_presentation_layers_equal(
	    retained.presentationLayers, candidate.presentationLayers) &&
	retained.databaseRevision == candidate.databaseRevision &&
	retained.sourceRevision == candidate.sourceRevision &&
	retained.sourceContentHash == candidate.sourceContentHash &&
	retained.resultKind == candidate.resultKind &&
	retained.qualityTier == candidate.qualityTier &&
	retained.providerStatus == candidate.providerStatus &&
	retained.drawMode == candidate.drawMode &&
	retained.normalStyle == candidate.normalStyle &&
	view_lod_float_bits_equal(
	    retained.normalCreaseAngle, candidate.normalCreaseAngle) &&
	retained.activeCut == candidate.activeCut &&
	retained.residentCut == candidate.residentCut &&
	retained.requestedCut == candidate.requestedCut &&
	retained.requiredChunks == candidate.requiredChunks &&
	retained.presentedChunks == candidate.presentedChunks &&
	view_lod_float_bits_equal(retained.projectedPixelDiameter,
	    candidate.projectedPixelDiameter) &&
	view_lod_float_bits_equal(retained.projectedPixelArea,
	    candidate.projectedPixelArea) &&
	view_lod_float_bits_equal(retained.projectedPixelPerimeter,
	    candidate.projectedPixelPerimeter) &&
	retained.projectedBoundsContained ==
	    candidate.projectedBoundsContained &&
	view_lod_float_bits_equal(
	    retained.targetPixelError, candidate.targetPixelError) &&
	retained.residentAdmissionRevision ==
	    candidate.residentAdmissionRevision &&
	retained.viewRevision == candidate.viewRevision &&
	retained.policyRevision == candidate.policyRevision &&
	retained.visualEmphasis == candidate.visualEmphasis &&
	view_lod_counts_equal(retained.counts, candidate.counts) &&
	retained.bounds == candidate.bounds &&
	retained.hasSnappedPoints == candidate.hasSnappedPoints &&
	retained.hasNormals == candidate.hasNormals &&
	retained.shadedCullBackfaces == candidate.shadedCullBackfaces &&
	retained.memoryLimited == candidate.memoryLimited;
}

/* Record the exact partial-frustum population while a bounded demand window
 * already owns the projection work.  The quiet allocator consumes this
 * immutable census later instead of rewalking every clustered hierarchy in
 * one unbounded owner-thread operation.  Null is an intentional result for a
 * fully contained or unclustered occurrence and therefore receives the same
 * epoch stamp; repeated retargets in one epoch do not retry the query.
 *
 * Allocation failure is a conservative degradation, not a failed draw.  The
 * caller retains whole-prefix accounting and the allocator may use its
 * existing exact fallback if memory becomes available. */
bool
view_lod_update_projected_cut_counts(
    BObolViewLodState::CadPayload *payload,
    const BObolLodRequest &demand)
{
    if (!payload)
	return false;
    const uint64_t viewRevision = demand.viewRevision.value();
    const uint64_t policyRevision = demand.policyRevision.value();
    const uint64_t meshRevision = payload->progressiveMesh ?
	payload->progressiveMesh->revision() : 0;
    if (payload->projectedCutCountsViewRevision == viewRevision &&
	payload->projectedCutCountsPolicyRevision == policyRevision &&
	payload->projectedCutCountsMeshRevision == meshRevision)
	return false;

    const bool hadPartialCounts =
	static_cast<bool>(payload->projectedCutCounts);
    std::shared_ptr<BObolViewLodState::CadPayload::ProjectedCutCounts>
	projectedCounts;
    if (demand.spatialProjectionValid && payload->progressiveMesh &&
	payload->progressiveMesh->isValid() &&
	payload->progressiveMesh->hasSpatialClusters()) {
	try {
	    projectedCounts = std::make_shared<
		BObolViewLodState::CadPayload::ProjectedCutCounts>();
	} catch (const std::bad_alloc &) {
	    projectedCounts.reset();
	}
	if (projectedCounts &&
	    !payload->progressiveMesh->visibleCountsAtCuts(
		demand.localToRoot, demand.viewProjection,
		payload->hasNormals, projectedCounts->data(),
		projectedCounts->size()))
	    projectedCounts.reset();
    }
    payload->projectedCutCounts = projectedCounts;
    payload->projectedCutCountsViewRevision = viewRevision;
    payload->projectedCutCountsPolicyRevision = policyRevision;
    payload->projectedCutCountsMeshRevision = meshRevision;
    return hadPartialCounts || static_cast<bool>(projectedCounts);
}

BObolLodCounts
view_lod_cad_counts_at_cut(
    const BObolViewLodState::CadPayload *payload, int cut)
{
    BObolLodCounts counts;
    if (!payload || cut < 0)
	return counts;
    /* No pages means no population for an exact spatial projection.  Falling
     * through to whole-mesh counts can otherwise give a culled occurrence a
     * nonzero cost during a metadata-only retarget. */
    if (payload->progressiveMesh &&
	payload->progressiveMesh->hasSpatialClusters() &&
	payload->requiredChunks.empty())
	return counts;
    if (payload->projectedCutCounts &&
	static_cast<size_t>(cut) < payload->projectedCutCounts->size())
	return (*payload->projectedCutCounts)[static_cast<size_t>(cut)];
    return view_lod_progressive_counts(payload->progressiveMesh,
	payload->requiredChunks, cut, payload->hasNormals);
}

SbBool
BObolViewLodState::CadPayload::isValid(void) const
{
    if (this->providerStatus != BOBOL_LOD_PROVIDER_READY)
	return FALSE;
    for (const BObolLodPresentationLayer &layer :
	 this->presentationLayers)
	if (!layer.isValid())
	    return FALSE;
    if (this->resultKind == BOBOL_LOD_RESULT_MESH ||
	this->resultKind == BOBOL_LOD_RESULT_FULL_DETAIL)
	return this->mesh.isValid() ||
	    (this->progressiveMesh && this->progressiveMesh->isValid()) ||
	    this->preparedCadGeometry || !this->presentationLayers.empty();
    if (this->resultKind == BOBOL_LOD_RESULT_AABB ||
	this->resultKind == BOBOL_LOD_RESULT_PROXY)
	return this->proxy.isValid();
    return FALSE;
}

size_t
BObolViewLodState::CadPayload::estimateBytes(void) const
{
    size_t bytes = (this->progressiveMesh ? 0 :
	    this->mesh.points.size() * sizeof(SbVec3f) +
	   this->mesh.normals.size() * sizeof(SbVec3f) +
	   this->mesh.coordIndex.size() * sizeof(int32_t) +
	   this->mesh.faceIndex.size() * sizeof(int32_t) +
	   this->mesh.vertexIndex.size() * sizeof(int32_t)) +
	   std::accumulate(this->presentationLayers.begin(),
		this->presentationLayers.end(), static_cast<size_t>(0),
		[](size_t total, const BObolLodPresentationLayer &layer) {
		    return total + layer.estimateBytes();
		}) +
	   this->requiredChunks.capacity() * sizeof(uint32_t) +
	   this->presentedChunks.capacity() * sizeof(uint32_t) +
	   (this->projectedCutCounts ? sizeof(ProjectedCutCounts) : 0) +
	   (this->renderCostMetrics ? sizeof(RenderCostMetrics) : 0) +
	   sizeof(*this);
    if (!this->progressiveMesh && this->preparedCadGeometry)
	bytes = view_lod_saturating_add(bytes,
	    bobol_database_part_geometry_estimate_bytes(
		*this->preparedCadGeometry));
    for (const BObolLodPresentationLayer &layer :
	 this->presentationLayers)
	if (layer.geometry && layer.geometry != this->preparedCadGeometry)
	    bytes = view_lod_saturating_add(bytes,
		bobol_database_part_geometry_estimate_bytes(
		    *layer.geometry));
    return bytes;
}

/* One compact occurrence has one active display representation.  Retaining
 * every completed stage both wastes memory and makes an unordered binding map
 * choose AABB versus OBB versus mesh by accident. */
static int
view_lod_cad_payload_rank(const BObolViewLodState::CadPayload &payload)
{
    int rank = payload.qualityTier * 16;
    switch (payload.resultKind) {
	case BOBOL_LOD_RESULT_FULL_DETAIL:
	    return 512 + rank;
	case BOBOL_LOD_RESULT_MESH:
	    return 448 + rank;
	case BOBOL_LOD_RESULT_PROXY:
	    if (payload.proxy.kind == BOBOL_LOD_PROXY_OBB)
		return 320 + rank;
	    return 256 + rank;
	case BOBOL_LOD_RESULT_AABB:
	    return 192 + rank;
	default:
	    return rank;
    }
}

size_t
view_lod_saturating_add(size_t lhs, size_t rhs)
{
    return rhs > SIZE_MAX - lhs ? SIZE_MAX : lhs + rhs;
}


uint64_t
view_lod_saturating_add_u64(uint64_t lhs, uint64_t rhs)
{
    return rhs > UINT64_MAX - lhs ? UINT64_MAX : lhs + rhs;
}

static uint64_t
view_lod_preparation_hash_append(uint64_t hash, uint64_t value)
{
    static constexpr uint64_t fnvPrime = 1099511628211ULL;
    static constexpr uint64_t byteMask = 0xffU;
    for (size_t byte = 0; byte < sizeof(value); ++byte) {
	hash ^= value & byteMask;
	hash *= fnvPrime;
	value >>= CHAR_BIT;
    }
    return hash;
}

uint64_t
view_lod_preparation_target_hash(
	const Obol::CadPresentationPreparationTarget &target)
{
    static constexpr uint64_t fnvOffsetBasis = 1469598103934665603ULL;
    uint64_t hash = fnvOffsetBasis;
    hash = view_lod_preparation_hash_append(hash,
	static_cast<uint64_t>(target.kind));
    hash = view_lod_preparation_hash_append(hash,
	target.obligationRevision);
    hash = view_lod_preparation_hash_append(hash, target.viewId);
    hash = view_lod_preparation_hash_append(hash, target.contextId);
    hash = view_lod_preparation_hash_append(hash, target.planRevision);
    hash = view_lod_preparation_hash_append(hash, target.geometryRevision);
    hash = view_lod_preparation_hash_append(hash,
	static_cast<uint32_t>(target.progressiveCutCeiling));
    hash = view_lod_preparation_hash_append(hash,
	target.progressiveCutNextFractionBits);
    hash = view_lod_preparation_hash_append(hash,
	target.classifierInputRevision);
    hash = view_lod_preparation_hash_append(hash,
	target.classifierAppendRevision);
    hash = view_lod_preparation_hash_append(hash,
	static_cast<uint32_t>(target.viewportWidth));
    hash = view_lod_preparation_hash_append(hash,
	static_cast<uint32_t>(target.viewportHeight));
    hash = view_lod_preparation_hash_append(hash,
	target.pointProxyPixelThresholdBits);
    for (uint32_t bits : target.viewProjectionBits)
	hash = view_lod_preparation_hash_append(hash, bits);
    return hash;
}

uint64_t
view_lod_preparation_multiset_hash(uint64_t targetHash)
{
    static constexpr uint64_t splitMixMultiplierOne =
	0xbf58476d1ce4e5b9ULL;
    static constexpr uint64_t splitMixMultiplierTwo =
	0x94d049bb133111ebULL;
    /* SplitMix64's finalizer gives an order-independent aggregate sum good
     * avalanche while preserving multiplicity.  This is diagnostic identity,
     * never renderer control authority. */
    targetHash ^= targetHash >> 30;
    targetHash *= splitMixMultiplierOne;
    targetHash ^= targetHash >> 27;
    targetHash *= splitMixMultiplierTwo;
    return targetHash ^ (targetHash >> 31);
}

size_t
view_lod_saturating_subtract(size_t lhs, size_t rhs)
{
    return rhs > lhs ? 0 : lhs - rhs;
}

unsigned int
view_lod_cad_payload_channel_mask(
    const BObolViewLodState::CadPayload *payload)
{
    if (!payload)
	return 0;
    unsigned int mask = 0;
    if (payload->drawMode == BOBOL_LOD_DRAW_WIRE ||
	payload->drawMode == BOBOL_LOD_DRAW_HIDDEN_LINE)
	mask |= 1u;
    if (payload->drawMode == BOBOL_LOD_DRAW_SHADED ||
	payload->drawMode == BOBOL_LOD_DRAW_SHADED_BOTS ||
	payload->drawMode == BOBOL_LOD_DRAW_HIDDEN_LINE)
	mask |= 2u;
    return mask;
}

bool
bobol_lod_presentation_geometry_supports_cut(
    const std::shared_ptr<const Obol::PartGeometry> &geometry,
    int drawMode, int activeCut)
{
    if (!geometry || activeCut < 0)
	return false;

    const bool needsWire = drawMode == BOBOL_LOD_DRAW_WIRE ||
	drawMode == BOBOL_LOD_DRAW_HIDDEN_LINE;
    const bool needsShaded = drawMode == BOBOL_LOD_DRAW_SHADED ||
	drawMode == BOBOL_LOD_DRAW_SHADED_BOTS ||
	drawMode == BOBOL_LOD_DRAW_HIDDEN_LINE;
    if (!needsWire && !needsShaded)
	return false;
    if (needsWire && (!geometry->wire ||
	(geometry->wire->isProgressive() &&
	 activeCut > geometry->wire->progressiveResidentCut)))
	return false;
    if (needsShaded && (!geometry->shaded ||
	(geometry->shaded->isProgressive() &&
	 activeCut > geometry->shaded->progressiveResidentCut)))
	return false;
    return true;
}

bool
bobol_lod_select_prepared_layers(
    const std::vector<BObolLodPresentationLayer> &available,
    const std::vector<uint32_t> &requiredChunks,
    const BObolLodProgressiveMeshPtr &progressiveMesh,
    int drawMode, int activeCut,
    std::vector<BObolLodPresentationLayer> &selected)
{
    const bool traceLayers =
	getenv("BOBOL_LOD_TRACE_PRESENTATION_LAYERS") != NULL;
    static constexpr unsigned int maximumLayerTraceCalls = 64;
    static std::atomic<unsigned int> layerTraceCount(0);
    const auto traceLayerFailure =
	[traceLayers, activeCut, drawMode](const char *reason,
	    uint32_t chunkId, size_t availableCount,
	    const std::shared_ptr<const Obol::PartGeometry> &geometry) {
	    if (!traceLayers ||
		layerTraceCount.fetch_add(1) >= maximumLayerTraceCalls)
		return;
	    const int wireCut = geometry && geometry->wire &&
		geometry->wire->isProgressive() ?
		static_cast<int>(geometry->wire->progressiveResidentCut) : -1;
	    const int shadedCut = geometry && geometry->shaded &&
		geometry->shaded->isProgressive() ?
		static_cast<int>(geometry->shaded->progressiveResidentCut) : -1;
	    bu_log("BObol LoD presentation layer failure reason=%s "
		   "chunk=%u active=%d draw=%d available=%zu geometry=%d "
		   "wire=%d wire_cut=%d shaded=%d shaded_cut=%d\n",
		   reason, chunkId, activeCut, drawMode, availableCount,
		   geometry ? 1 : 0,
		   geometry && geometry->wire ? 1 : 0, wireCut,
		   geometry && geometry->shaded ? 1 : 0, shadedCut);
	};
    selected.clear();
    if (requiredChunks.empty() || !progressiveMesh || activeCut < 0) {
	traceLayerFailure("invalid-input", 0, available.size(), nullptr);
	return false;
	}

    std::vector<uint32_t> populatedChunks;
    if (!progressiveMesh->populatedChunkIdsAtCut(
	    requiredChunks, activeCut, populatedChunks)) {
	traceLayerFailure("unavailable-population", 0, available.size(),
	    nullptr);
	return false;
	}
    if (populatedChunks.empty())
	return true;
    if (available.empty()) {
	traceLayerFailure("empty-available-set", populatedChunks.front(), 0,
	    nullptr);
	return false;
	}

    std::unordered_map<std::string_view,
	const BObolLodPresentationLayer *> byKey;
    byKey.reserve(available.size());
    for (const BObolLodPresentationLayer &layer : available) {
	if (!layer.geometry || layer.layerKey.getLength() == 0)
	    continue;
	byKey.emplace(std::string_view(layer.layerKey.getString(),
	    static_cast<size_t>(layer.layerKey.getLength())), &layer);
    }

    selected.reserve(populatedChunks.size());
    for (uint32_t chunkId : populatedChunks) {
	std::string key("page:");
	key += std::to_string(chunkId);
	const auto found = byKey.find(key);
	if (found == byKey.end() || !found->second) {
	    traceLayerFailure("missing-page", chunkId, available.size(),
		nullptr);
	    selected.clear();
	    return false;
	}
	if (!bobol_lod_presentation_geometry_supports_cut(
		found->second->geometry, drawMode, activeCut)) {
	    traceLayerFailure("unsupported-cut", chunkId, available.size(),
		found->second->geometry);
	    selected.clear();
	    return false;
	}
	selected.push_back(*found->second);
	selected.back().activeCut = activeCut;
    }
    return true;
}

bool
bobol_lod_terminal_coverage_is_drawable(
    const std::vector<BObolLodPresentationLayer> &layers,
    SbBool memoryLimited, int drawMode, int activeCut)
{
    if (!memoryLimited || activeCut < 0)
	return false;
    for (const BObolLodPresentationLayer &layer : layers) {
	if (layer.coverage &&
	    (bobol_lod_presentation_geometry_supports_cut(
		layer.geometry, drawMode, activeCut) ||
	     /* Cold spatial coverage is intentionally authored as cheap wire
	      * occupancy even for a shaded demand.  It remains the certified
	      * whole-object fallback while shaded page layers add detail. */
	     bobol_lod_presentation_geometry_supports_cut(
		layer.geometry, BOBOL_LOD_DRAW_WIRE, activeCut)))
	    return true;
    }
    return false;
}

static SbBool
view_lod_cad_payload_targets(const BObolViewLodState::CadPayload &payload,
	const std::string &sourceBindingKey, const SbString &occurrenceKey)
{
    return bu_strcmp(payload.sourceBindingKey.getString(),
		     sourceBindingKey.c_str()) == 0 &&
	bu_strcmp(payload.sourceInstanceKey.getString(),
		  occurrenceKey.getString()) == 0 ? TRUE : FALSE;
}

static std::string
view_lod_cad_result_binding_key(const std::string &sourceBindingKey,
	const std::string &resultKey)
{
    std::string key = "source:";
    key += sourceBindingKey;
    key += '|';
    key += resultKey;
    return key;
}

std::string
view_lod_cad_occurrence_key(const SbString &occurrenceKey)
{
    return occurrenceKey.getLength() > 0 ?
	std::string(occurrenceKey.getString()) : std::string();
}

bool
view_lod_provider_status_is_terminal_failure(int status)
{
    return status == BOBOL_LOD_PROVIDER_CACHE_MISS ||
	status == BOBOL_LOD_PROVIDER_STALE ||
	status == BOBOL_LOD_PROVIDER_ERROR;
}

static void
view_lod_remove_superseded_cad_payloads(
	std::unordered_map<std::string, BObolViewLodState::CadPayloadPtr>
	&bindings, const std::string &sourceBindingKey,
	const SbString &occurrenceKey,
	const BObolViewLodState::CadPayload &candidate)
{
    const int candidateRank = view_lod_cad_payload_rank(candidate);
    for (auto binding = bindings.begin(); binding != bindings.end();) {
	const BObolViewLodState::CadPayloadPtr &payload = binding->second;
	if (payload && view_lod_cad_payload_targets(*payload,
		sourceBindingKey, occurrenceKey) &&
	    view_lod_cad_payload_rank(*payload) <= candidateRank) {
	    binding = bindings.erase(binding);
	    continue;
	}
	++binding;
    }
}

class BObolCadPopulationIdentityRegistry {
public:
    uint64_t intern(const BObolLodPopulationIdentity &identity,
	uint64_t cadRevision, uint64_t residentDemandRevision,
	uint64_t viewRevision, uint64_t policyRevision)
    {
	const Epoch nextEpoch = {cadRevision, residentDemandRevision,
	    viewRevision, policyRevision};
	if (!(this->epoch == nextEpoch)) {
	    this->epoch = nextEpoch;
	    this->records.clear();
	}
	for (const Record &record : this->records) {
	    if (record.identity == identity)
		return record.token;
	}
	Record record;
	record.identity = identity;
	record.token = bobol_nonzero_identity_take(this->nextToken);
	this->records.push_back(std::move(record));
	return this->records.back().token;
    }

private:
    struct Epoch {
	uint64_t cadRevision = 0;
	uint64_t residentDemandRevision = 0;
	uint64_t viewRevision = 0;
	uint64_t policyRevision = 0;

	bool operator==(const Epoch &other) const
	{
	    return this->cadRevision == other.cadRevision &&
		this->residentDemandRevision == other.residentDemandRevision &&
		this->viewRevision == other.viewRevision &&
		this->policyRevision == other.policyRevision;
	}
    };

    struct Record {
	uint64_t token = 0;
	BObolLodPopulationIdentity identity;
    };

    Epoch epoch;
    uint64_t nextToken = 1;
    std::vector<Record> records;
};

BObolViewLodState::BObolViewLodState(void) :
    residentCadProgressiveCountValue(0),
    residentCadProgressiveActiveRenderCost(0),
    residentCadProgressiveMinimumRenderCost(0),
    cadFullResyncRevision(1),
    cadBindingsRevision(1),
    cadViewId(view_lod_next_view_id()),
    normalStyle(NORMAL_AUTHORED),
    normalCreaseAngle(60.0f),
    cadPresentationProgressiveLodCeiling(-1),
    cadPresentationProgressiveLodNextFraction(0.0f),
    cadPresentationPointProxyPixelThreshold(1.0f),
    cadPresentationDiscoveryPointProxyPixelThreshold(1.0f),
    cadPresentationCameraMotionFrameReuse(FALSE),
    cadPresentationFrameObservationArmed(FALSE),
    cadPresentationFrameStartBindingsRevision(0),
    cadPresentationFrameStatusValid(FALSE),
    cadLastPreparationProgress(BOBOL_CAD_PREPARATION_NONE),
    cadLastPresentedPrimitiveCountValid(FALSE),
    cadLastPresentedPrimitiveCount(0),
    cadLastPresentedRenderCostValid(FALSE),
    cadLastPresentedRenderCost(0),
    cadLastPresentationFrameExact(FALSE),
    cadLastPresentationFrameExecuted(FALSE),
    cadLastSubpixelProxyCount(0),
    cadLastUncollapsedStructuralProxyCount(0),
    cadLastGpuMeasurementValid(FALSE),
    cadLastGpuFaces(0),
    cadLastGpuNanoseconds(0),
    cadLastGpuSerial(0),
    cadGpuMeasurementIdentity(
	std::make_unique<BObolExactSampleIdentity>()),
    cadLastGpuPointProxyPixelThreshold(1.0f),
    cadLastPreparedReplay(FALSE),
    cadGpuResourceStatusValid(FALSE),
    cadGpuResourceSampleIdentity(
	std::make_unique<BObolExactSampleIdentity>(INT64_MAX)),
    cadPresentationExecutionIdentity(
	std::make_unique<BObolExactSampleIdentity>()),
    cadValidPayloadCount(0),
    cadMeshPayloadCountValue(0),
    cadProgressivePayloadCountValue(0),
    cadLayeredProgressivePayloadCount(0),
    cadProxyPayloadCountValue(0),
    cadSatisfiedMeshPayloadCount(0),
    cadPresentableMeshPayloadCount(0),
    cadMemoryLimitedMeshPayloadCount(0),
    cadActiveFaceCount(0),
    cadActiveSourceFaceCount(0),
    cadSourceMeshOccurrenceCount(0),
    cadTemporaryCoverageOccurrenceCount(0),
    cadActiveRenderCost(0),
    cadMinimumActiveRenderCost(0),
    cadDisplayMeshBytes(0),
    cadResidentDemandRevision(1),
    cadPopulationIdentityRegistry(
	std::make_unique<BObolCadPopulationIdentityRegistry>()),
    cadActiveAllocationPlanSerial(0),
    cadNextAllocationPlanSerial(0),
    cadAllocationPopulationRevision(1),
    cadCertifiedAllocationPopulationRevision(0),
    cadCertifiedAllocationViewRevision(0),
    cadCertifiedAllocationPolicyRevision(0),
    cadCertifiedFixedPresentationCost(0),
    cadStagedAllocationMismatchCount(0),
    cadActiveAllocationMismatchCount(0)
{
    memset(this->cadProxyKindCounts, 0,
	sizeof(this->cadProxyKindCounts));
    memset(this->cadProgressiveCutCounts, 0,
	sizeof(this->cadProgressiveCutCounts));
    memset(this->cadProgressiveCeilingRenderCosts, 0,
	sizeof(this->cadProgressiveCeilingRenderCosts));
    memset(this->residentCadProgressiveActiveCutCounts, 0,
	sizeof(this->residentCadProgressiveActiveCutCounts));
    memset(this->residentCadProgressiveRequestedCutCounts, 0,
	sizeof(this->residentCadProgressiveRequestedCutCounts));
    memset(this->residentCadProgressiveCeilingRenderCosts, 0,
	sizeof(this->residentCadProgressiveCeilingRenderCosts));
}

BObolViewLodState::~BObolViewLodState(void)
{
    this->clearCadPresentations();
}

uint64_t
BObolViewLodState::internCadPopulationIdentity(
    const BObolLodPopulationIdentity &identity,
    uint64_t cadRevision, uint64_t residentDemandRevision,
    uint64_t viewRevision, uint64_t policyRevision)
{
    return this->cadPopulationIdentityRegistry->intern(
	identity, cadRevision, residentDemandRevision,
	viewRevision, policyRevision);
}

Obol::CadViewState
BObolViewLodState::cadPresentationViewState(void) const
{
    Obol::CadViewState state;
    state.viewId = this->cadViewId;
    state.progressiveCutCeiling =
	this->cadPresentationProgressiveLodCeiling;
    state.progressiveCutNextFraction =
	this->cadPresentationProgressiveLodNextFraction;
    state.pointProxyPixelThreshold = std::max(
	this->cadPresentationPointProxyPixelThreshold,
	this->cadPresentationDiscoveryPointProxyPixelThreshold);
    state.cameraMotionFrameReuse =
	this->cadPresentationCameraMotionFrameReuse != FALSE;
    return state;
}

static bool
view_lod_cad_payload_is_mesh(
    const BObolViewLodState::CadPayload *payload)
{
    return payload &&
	(payload->resultKind == BOBOL_LOD_RESULT_MESH ||
	 payload->resultKind == BOBOL_LOD_RESULT_FULL_DETAIL);
}

bool
view_lod_cad_payload_is_satisfied(
    const BObolViewLodState::CadPayload *payload)
{
    return view_lod_cad_payload_is_mesh(payload) &&
	payload->presentedChunks == payload->requiredChunks &&
	(payload->resultKind == BOBOL_LOD_RESULT_FULL_DETAIL ||
	 payload->requestedCut < 0 ||
	payload->activeCut >= payload->requestedCut);
}

SbBool
view_lod_progressive_can_draw(
    const BObolLodProgressiveMeshPtr &mesh,
    const std::vector<uint32_t> &chunkIds, int cut)
{
    if (!mesh)
	return FALSE;
    return chunkIds.empty() ? mesh->canDrawCut(cut) :
	mesh->canDrawChunksAtCut(chunkIds, cut);
}

static bool
view_lod_cad_payload_has_prepared_chunks(
    const BObolViewLodState::CadPayload *payload)
{
    if (!payload || payload->requiredChunks.empty())
	return true;

    const unsigned int needed =
	view_lod_cad_payload_channel_mask(payload);
    if (payload->progressiveMesh && payload->preparedCadGeometry &&
	payload->preparedCadGeometryRevision ==
	    payload->progressiveMesh->revision() &&
	view_lod_progressive_can_draw(payload->progressiveMesh,
	    payload->requiredChunks, payload->activeCut)) {
	const unsigned int channels =
	    (payload->preparedCadGeometry->wire ? 1u : 0u) |
	    (payload->preparedCadGeometry->shaded ? 2u : 0u);
	if ((channels & needed) == needed)
	    return true;
    }

    std::vector<BObolLodPresentationLayer> selected;
    return bobol_lod_select_prepared_layers(
	payload->presentationLayers, payload->requiredChunks,
	payload->progressiveMesh, payload->drawMode, payload->activeCut,
	selected);
}

bool
view_lod_cad_payload_has_drawable_presentation_at(
    const BObolViewLodState::CadPayload *payload, int cut)
{
    if (!payload || !payload->progressiveMesh ||
	!payload->progressiveMesh->isValid() || cut < 0)
	return false;
    /* A spatial hierarchy with no required pages is an exact empty
     * presentation.  It needs no PartGeometry or presentation layer: the
     * occurrence is culled by its current view-local demand.  Keep this in
     * lockstep with view_lod_cad_payload_has_current_presentation() so the
     * same zero-draw result cannot be presentable yet fail its retained
     * allocation certificate. */
    if (payload->requiredChunks.empty() &&
	payload->progressiveMesh->hasSpatialClusters())
	return true;
    if (!view_lod_progressive_can_draw(
	    payload->progressiveMesh, payload->requiredChunks, cut))
	return false;
    /* A globally ordered PoP prefix is drawable directly from the immutable
     * hierarchy.  The retained assembly may already own a richer part than
     * the payload's historical preparedCadGeometry handle, so that handle is
     * not a presentation certificate for a cut-only downgrade. */
    if (payload->requiredChunks.empty())
	return true;

    std::vector<BObolLodPresentationLayer> selected;
    return bobol_lod_select_prepared_layers(
	payload->presentationLayers, payload->requiredChunks,
	payload->progressiveMesh, payload->drawMode, cut, selected);
}

SbBool
BObolViewLodState::CadPayload::normalPresentationMatches(
    int style, float creaseAngle) const
{
    /* Without an immutable normal layer, authored/flat can derive face
     * normals from the indexed mesh; smooth requires prepared data. */
    if (this->presentationLayers.empty())
	return style != BOBOL_LOD_NORMAL_SMOOTH ? TRUE : FALSE;
    if (this->normalStyle != style)
	return FALSE;
    return style != BOBOL_LOD_NORMAL_SMOOTH ||
	view_lod_float_bits_equal(this->normalCreaseAngle, creaseAngle);
}

bool
view_lod_cad_payload_has_current_presentation(
    const BObolViewLodState::CadPayload *payload,
    const BObolViewLodState &viewState)
{
    if (!view_lod_cad_payload_is_mesh(payload))
	return false;
    if (payload->progressiveMesh &&
	payload->progressiveMesh->hasSpatialClusters() &&
	payload->requiredChunks.empty())
	return true;
    if (bobol_lod_terminal_coverage_is_drawable(
	    payload->presentationLayers, payload->memoryLimited,
	    payload->drawMode, payload->activeCut))
	return true;
    const bool shaded = payload->drawMode == BOBOL_LOD_DRAW_SHADED ||
	payload->drawMode == BOBOL_LOD_DRAW_SHADED_BOTS ||
	payload->drawMode == BOBOL_LOD_DRAW_HIDDEN_LINE;
    /* Retaining the previous coherent mesh during a worker-side repair is
     * useful coverage, but not proof that the requested shading is ready.
     * Ordinary indexed meshes are restyled by the presentation assembler;
     * immutable page layers must match the policy which produced them. */
    if (shaded && !payload->presentationLayers.empty() &&
	!payload->normalPresentationMatches(viewState.getNormalStyle(),
	    viewState.getNormalCreaseAngle()))
	return false;
    if (!payload->progressiveMesh)
	return payload->mesh.isValid() || payload->preparedCadGeometry ||
	    !payload->presentationLayers.empty();
    if (payload->requiredChunks.empty()) {
	/* An empty page demand on a spatial hierarchy is an exact culled
	 * occurrence, not a missing renderer binding.  An ordinary global PoP
	 * prefix is likewise directly renderable from the immutable hierarchy;
	 * it does not require a separately prepared PartGeometry. */
	return payload->progressiveMesh->hasSpatialClusters() ||
	    view_lod_progressive_can_draw(payload->progressiveMesh,
		payload->requiredChunks, payload->activeCut);
    }
    return payload->presentedChunks == payload->requiredChunks &&
	view_lod_cad_payload_has_drawable_presentation_at(
	    payload, payload->activeCut);
}

bool
view_lod_cad_payload_realizes_allocated_presentation(
    const BObolViewLodState::CadPayload *payload)
{
    if (!payload || payload->presentedChunks != payload->requiredChunks ||
	!view_lod_cad_payload_has_drawable_presentation_at(
	    payload, payload->allocatedCut))
	return false;

    /* A culled spatial occurrence has the same exact zero-draw presentation
     * at every cut.  Its active cut records physical view demand for the next
     * page-set transition, but cannot make the current allocation richer than
     * the allocated cut.  Requiring scalar equality here leaves an otherwise
     * complete scene with a permanent mismatch which no provider can repair. */
    if (payload->progressiveMesh &&
	payload->progressiveMesh->hasSpatialClusters() &&
	payload->requiredChunks.empty())
	return true;

    return payload->activeCut == payload->allocatedCut;
}

static void
view_lod_update_cad_presented_chunks(
    BObolViewLodState::CadPayload *payload)
{
    if (!payload)
	return;
    payload->presentedChunks.clear();
    if (view_lod_cad_payload_has_prepared_chunks(payload))
	payload->presentedChunks = payload->requiredChunks;
}

BObolLodCounts
view_lod_progressive_counts(
    const BObolLodProgressiveMeshPtr &mesh,
    const std::vector<uint32_t> &chunkIds, int cut, SbBool hasNormals)
{
    BObolLodCounts counts;
    if (mesh && !chunkIds.empty() &&
	mesh->countsForChunksAtCut(chunkIds, cut, hasNormals, &counts))
	return counts;
    return bobol_lod_progressive_counts(mesh, cut, hasNormals);
}

static void
view_lod_cad_payload_render_cost_metrics(
    const BObolViewLodState::CadPayload *payload,
    BObolViewLodState::CadPayload::RenderCostMetrics &metrics)
{
    metrics.fill(0);
    if (!payload || !payload->isValid() ||
	!view_lod_cad_payload_is_mesh(payload))
	return;

    BObolLodCounts minimumCounts = payload->counts;
    if (!payload->progressiveMesh || payload->activeCut < 0) {
	const size_t cost = bobol_lod_render_cost_units(
	    payload->counts, payload->drawMode, 1);
	metrics[0] = cost;
	for (int cut = 0; cut < BOBOL_MESH_LOD_CUT_COUNT_MAX; ++cut)
	    metrics[static_cast<size_t>(cut) + 1] = cost;
	return;
    }

    std::array<BObolLodCounts, BOBOL_MESH_LOD_CUT_COUNT_MAX> populations;
    int minimumCut = -1;
    int maximumDrawableCut = -1;
    if (!payload->progressiveMesh->drawableCountsAtCuts(
	    payload->requiredChunks, payload->hasNormals,
	    populations.data(), populations.size(), &minimumCut,
	    &maximumDrawableCut) || minimumCut < 0 ||
	maximumDrawableCut < minimumCut) {
	const size_t cost = bobol_lod_render_cost_units(
	    payload->counts, payload->drawMode, 1);
	metrics[0] = cost;
	for (int cut = 0; cut < BOBOL_MESH_LOD_CUT_COUNT_MAX; ++cut)
	    metrics[static_cast<size_t>(cut) + 1] = cost;
	return;
    }

    minimumCounts = populations[static_cast<size_t>(minimumCut)];
    metrics[0] = bobol_lod_render_cost_units(
	minimumCounts, payload->drawMode, 1);
    for (int ceiling = 0; ceiling < BOBOL_MESH_LOD_CUT_COUNT_MAX;
	    ++ceiling) {
	int effectiveCut = std::min(payload->activeCut,
	    std::max(0, ceiling));
	effectiveCut = std::max(minimumCut, effectiveCut);
	const BObolLodCounts &counts = effectiveCut <= maximumDrawableCut ?
	    populations[static_cast<size_t>(effectiveCut)] : payload->counts;
	metrics[static_cast<size_t>(ceiling) + 1] =
	    bobol_lod_render_cost_units(counts, payload->drawMode, 1);
    }
}

/*
 * Residency and presentation answer different questions.  activeCut is
 * the cut selected by the aggregate frame budget; requestedCut is the cut
 * justified by the current view.  Preserve the latter only as far as this
 * immutable generation is already resident.  This makes performance-only
 * coarsening a draw-count change, while zoom-out and memory-pressure recovery
 * can still reclaim suffixes without promising data which has not loaded.
 */
int
view_lod_resident_demand_cut(int activeCut, int requestedCut,
	int residentCut)
{
    if (activeCut < 0)
	return -1;
    if (requestedCut < 0 || residentCut < 0)
	return activeCut;
    return std::max(activeCut, std::min(requestedCut, residentCut));
}

static int
view_lod_cad_resident_demand_cut(
    const BObolViewLodState::CadPayload *payload)
{
    return payload ? view_lod_resident_demand_cut(payload->activeCut,
	payload->requestedCut, payload->residentCut) : -1;
}

void
BObolViewLodState::clearCadPayloadMetrics(void)
{
    bobol_identity_advance(this->cadResidentDemandRevision);
    this->cadValidPayloadCount = 0;
    this->cadMeshPayloadCountValue = 0;
    this->cadProgressivePayloadCountValue = 0;
    this->cadLayeredProgressivePayloadCount = 0;
    this->cadProxyPayloadCountValue = 0;
    this->cadSatisfiedMeshPayloadCount = 0;
    this->cadPresentableMeshPayloadCount = 0;
    this->cadMemoryLimitedMeshPayloadCount = 0;
    this->cadUnsatisfiedMemoryLimitedAdmissionRevisionCounts.clear();
    this->cadActiveFaceCount = 0;
    this->cadActiveSourceFaceCount = 0;
    this->cadSourceMeshOccurrenceCount = 0;
    this->cadTemporaryCoverageOccurrenceCount = 0;
    this->cadActiveRenderCost = 0;
    this->cadMinimumActiveRenderCost = 0;
    this->cadDisplayMeshBytes = 0;
    this->cadStagedAllocationMismatchCount = 0;
    this->cadActiveAllocationMismatchCount = 0;
    memset(this->cadProxyKindCounts, 0,
	sizeof(this->cadProxyKindCounts));
    memset(this->cadProgressiveCutCounts, 0,
	sizeof(this->cadProgressiveCutCounts));
    memset(this->cadProgressiveCeilingRenderCosts, 0,
	sizeof(this->cadProgressiveCeilingRenderCosts));
    this->cadMeshPayloadCountsBySource.clear();
    this->cadUnsatisfiedOccurrencesBySource.clear();
    this->cadPayloadsByAssetKey.clear();
    this->cadResidentDemandStates.clear();
    this->cadResidentDemands.clear();
}

void
BObolViewLodState::addCadResidentDemand(const CadPayload *payload)
{
    const int demandCut = view_lod_cad_resident_demand_cut(payload);
    if (!payload || !payload->progressiveMesh ||
	!payload->progressiveMesh->isValid() ||
	payload->cacheKey.getLength() == 0 ||
	demandCut < 0 || demandCut >= BOBOL_MESH_LOD_CUT_COUNT_MAX)
	return;
    bobol_identity_advance(this->cadResidentDemandRevision);

    const std::string key = payload->cacheKey.getString();
    const unsigned int channelMask =
	view_lod_cad_payload_channel_mask(payload) & 3u;
    auto inserted = this->cadResidentDemandStates.emplace(
	key, CadResidentDemandState());
    CadResidentDemandState &state = inserted.first->second;
    if (inserted.second) {
	state.demandIndex = this->cadResidentDemands.size();
	BObolLodResidentDemand demand;
	demand.assetKey = payload->cacheKey;
	demand.cut = demandCut;
	demand.channelMask = channelMask;
	demand.chunkIds = payload->requiredChunks;
	this->cadResidentDemands.push_back(demand);
    }
    state.cutCounts[demandCut]++;
    if (demandCut > state.maximumCut) {
	state.maximumCut = demandCut;
	this->cadResidentDemands[state.demandIndex].cut =
	    state.maximumCut;
    }
    state.channelCounts[channelMask]++;
    state.channelMask |= channelMask;
    this->cadResidentDemands[state.demandIndex].channelMask =
	state.channelMask;
    if (!inserted.second) {
	std::vector<uint32_t> &chunks =
	    this->cadResidentDemands[state.demandIndex].chunkIds;
	for (uint32_t chunk : payload->requiredChunks) {
	    size_t &refs = state.chunkCounts[chunk];
	    if (refs++ == 0)
		chunks.insert(std::lower_bound(
		    chunks.begin(), chunks.end(), chunk), chunk);
	}
    } else {
	for (uint32_t chunk : payload->requiredChunks)
	    state.chunkCounts[chunk] = 1;
    }
}

void
BObolViewLodState::removeCadResidentDemand(const CadPayload *payload)
{
    const int demandCut = view_lod_cad_resident_demand_cut(payload);
    if (!payload || payload->cacheKey.getLength() == 0 ||
	demandCut < 0 || demandCut >= BOBOL_MESH_LOD_CUT_COUNT_MAX)
	return;
    bobol_identity_advance(this->cadResidentDemandRevision);
    const auto found = this->cadResidentDemandStates.find(
	payload->cacheKey.getString());
    if (found == this->cadResidentDemandStates.end())
	return;
    CadResidentDemandState &state = found->second;
    const unsigned int channelMask =
	view_lod_cad_payload_channel_mask(payload) & 3u;
    if (state.cutCounts[demandCut])
	state.cutCounts[demandCut]--;
    if (state.channelCounts[channelMask])
	state.channelCounts[channelMask]--;
    std::vector<uint32_t> &chunks =
	this->cadResidentDemands[state.demandIndex].chunkIds;
    for (uint32_t chunk : payload->requiredChunks) {
	const auto foundChunk = state.chunkCounts.find(chunk);
	if (foundChunk == state.chunkCounts.end())
	    continue;
	if (foundChunk->second > 1) {
	    --foundChunk->second;
	    continue;
	}
	state.chunkCounts.erase(foundChunk);
	const auto visible = std::lower_bound(
	    chunks.begin(), chunks.end(), chunk);
	if (visible != chunks.end() && *visible == chunk)
	    chunks.erase(visible);
    }
    state.channelMask = 0;
    for (unsigned int mask = 0; mask < 4; ++mask) {
	if (state.channelCounts[mask])
	    state.channelMask |= mask;
    }
    if (demandCut == state.maximumCut &&
	!state.cutCounts[demandCut]) {
	state.maximumCut = -1;
	for (int cut = demandCut - 1; cut >= 0; --cut) {
	    if (!state.cutCounts[cut])
		continue;
	    state.maximumCut = cut;
	    break;
	}
    }
    if (state.maximumCut >= 0) {
	this->cadResidentDemands[state.demandIndex].cut =
	    state.maximumCut;
	this->cadResidentDemands[state.demandIndex].channelMask =
	    state.channelMask;
	return;
    }

    const size_t removedIndex = state.demandIndex;
    const size_t lastIndex = this->cadResidentDemands.size() - 1;
    if (removedIndex != lastIndex) {
	this->cadResidentDemands[removedIndex] =
	    std::move(this->cadResidentDemands[lastIndex]);
	const auto replacement = this->cadResidentDemandStates.find(
	    this->cadResidentDemands[removedIndex].assetKey.getString());
	if (replacement != this->cadResidentDemandStates.end())
	    replacement->second.demandIndex = removedIndex;
    }
    this->cadResidentDemands.pop_back();
    this->cadResidentDemandStates.erase(found);
}

void
BObolViewLodState::addCadMemoryLimitedMetric(const CadPayload *payload)
{
    if (!payload || !payload->memoryLimited)
	return;

    this->cadMemoryLimitedMeshPayloadCount = view_lod_saturating_add(
	this->cadMemoryLimitedMeshPayloadCount, 1);
    if (!view_lod_cad_payload_is_satisfied(payload)) {
	size_t &count =
	    this->cadUnsatisfiedMemoryLimitedAdmissionRevisionCounts[
		payload->residentAdmissionRevision];
	count = view_lod_saturating_add(count, 1);
    }
}

void
BObolViewLodState::removeCadMemoryLimitedMetric(const CadPayload *payload)
{
    if (!payload || !payload->memoryLimited)
	return;

    this->cadMemoryLimitedMeshPayloadCount = view_lod_saturating_subtract(
	this->cadMemoryLimitedMeshPayloadCount, 1);
    if (view_lod_cad_payload_is_satisfied(payload))
	return;
    const auto found =
	this->cadUnsatisfiedMemoryLimitedAdmissionRevisionCounts.find(
	    payload->residentAdmissionRevision);
    if (found ==
	this->cadUnsatisfiedMemoryLimitedAdmissionRevisionCounts.end())
	return;
    found->second = view_lod_saturating_subtract(found->second, 1);
    if (!found->second)
	this->cadUnsatisfiedMemoryLimitedAdmissionRevisionCounts.erase(found);
}

struct BObolCadPayloadPresentationMetrics {
    size_t sourceFaces = 0;
    SbBool hasSourceMesh = FALSE;
    SbBool hasTemporaryCoverage = FALSE;
};

static BObolCadPayloadPresentationMetrics
view_lod_cad_payload_presentation_metrics(
    const BObolViewLodState::CadPayload *payload)
{
    BObolCadPayloadPresentationMetrics metrics;
    if (!payload || (payload->resultKind != BOBOL_LOD_RESULT_MESH &&
	payload->resultKind != BOBOL_LOD_RESULT_FULL_DETAIL))
	return metrics;

    size_t coverageFaces = 0;
    if (payload->presentationLayers.empty()) {
	metrics.hasSourceMesh = TRUE;
    } else {
	for (const BObolLodPresentationLayer &layer :
		payload->presentationLayers) {
	    if (!layer.coverage) {
		metrics.hasSourceMesh = TRUE;
		continue;
	    }
	    metrics.hasTemporaryCoverage = TRUE;
	    if (!layer.geometry || !layer.geometry->shaded)
		continue;
	    size_t indexCount = layer.geometry->shaded->indices.size();
	    if (layer.activeCut >= 0)
		indexCount = layer.geometry->shaded->indexCountAtCut(
		    static_cast<uint8_t>(std::min<int>(
			Obol::ProgressiveCutLimit - 1, layer.activeCut)));
	    coverageFaces = view_lod_saturating_add(
		coverageFaces, indexCount / 3u);
	}
    }
    const size_t totalFaces = static_cast<size_t>(std::min<uint64_t>(
	payload->counts.faceCount, static_cast<uint64_t>(SIZE_MAX)));
    metrics.sourceFaces = view_lod_saturating_subtract(
	totalFaces, std::min(totalFaces, coverageFaces));
    return metrics;
}

void
BObolViewLodState::addCadPayloadMetrics(const CadPayload *payload)
{
    if (!payload || !payload->isValid() || !payload->presentationActive)
	return;

    CadPayload *mutablePayload = const_cast<CadPayload *>(payload);
    CadPayload::RenderCostMetrics renderCostMetrics;
    if (view_lod_cad_payload_is_mesh(payload)) {
	view_lod_cad_payload_render_cost_metrics(
	    payload, renderCostMetrics);
	if (!mutablePayload->renderCostMetrics)
	    mutablePayload->renderCostMetrics =
		std::make_unique<CadPayload::RenderCostMetrics>();
	*mutablePayload->renderCostMetrics = renderCostMetrics;
    } else
	mutablePayload->renderCostMetrics.reset();

    this->addCadResidentDemand(payload);
    if (payload->progressiveMesh &&
	payload->cacheKey.getLength() > 0)
	this->cadPayloadsByAssetKey[payload->cacheKey.getString()].insert(
	    const_cast<CadPayload *>(payload));
    this->cadValidPayloadCount =
	view_lod_saturating_add(this->cadValidPayloadCount, 1);
    this->cadDisplayMeshBytes = view_lod_saturating_add(
	this->cadDisplayMeshBytes, payload->estimateBytes());

    if (payload->resultKind == BOBOL_LOD_RESULT_MESH ||
	payload->resultKind == BOBOL_LOD_RESULT_FULL_DETAIL) {
	const BObolCadPayloadPresentationMetrics presentationMetrics =
	    view_lod_cad_payload_presentation_metrics(payload);
	this->cadMeshPayloadCountValue =
	    view_lod_saturating_add(this->cadMeshPayloadCountValue, 1);
	this->cadActiveSourceFaceCount = view_lod_saturating_add(
	    this->cadActiveSourceFaceCount, presentationMetrics.sourceFaces);
	if (presentationMetrics.hasSourceMesh)
	    this->cadSourceMeshOccurrenceCount = view_lod_saturating_add(
		this->cadSourceMeshOccurrenceCount, 1);
	if (presentationMetrics.hasTemporaryCoverage)
	    this->cadTemporaryCoverageOccurrenceCount =
		view_lod_saturating_add(
		    this->cadTemporaryCoverageOccurrenceCount, 1);
	if (payload->progressiveMesh)
	    this->cadProgressivePayloadCountValue = view_lod_saturating_add(
		this->cadProgressivePayloadCountValue, 1);
	if (payload->progressiveMesh && payload->presentationLayers.size() > 1)
	    this->cadLayeredProgressivePayloadCount = view_lod_saturating_add(
		this->cadLayeredProgressivePayloadCount, 1);
	if (!view_lod_cad_payload_is_satisfied(payload) &&
	    payload->sourceInstanceKey.getLength() > 0)
	    this->cadUnsatisfiedOccurrencesBySource[
		payload->sourceBindingKey.getString()].insert(
		    payload->sourceInstanceKey.getString());
	size_t &sourceMeshCount = this->cadMeshPayloadCountsBySource[
	    payload->sourceBindingKey.getString()];
	sourceMeshCount =
	    view_lod_saturating_add(sourceMeshCount, 1);
	this->cadActiveFaceCount = view_lod_saturating_add(
	    this->cadActiveFaceCount, payload->counts.faceCount);
	this->cadActiveRenderCost = view_lod_saturating_add(
	    this->cadActiveRenderCost,
	    bobol_lod_render_cost_units(
		payload->counts, payload->drawMode, 1));
	this->cadMinimumActiveRenderCost = view_lod_saturating_add(
	    this->cadMinimumActiveRenderCost,
	    renderCostMetrics[0]);
	if (view_lod_cad_payload_is_satisfied(payload))
	    this->cadSatisfiedMeshPayloadCount = view_lod_saturating_add(
		this->cadSatisfiedMeshPayloadCount, 1);
	if (view_lod_cad_payload_has_current_presentation(payload, *this))
	    this->cadPresentableMeshPayloadCount = view_lod_saturating_add(
		this->cadPresentableMeshPayloadCount, 1);
	this->addCadMemoryLimitedMetric(payload);
	if (payload->progressiveMesh && payload->activeCut >= 0 &&
	    payload->activeCut <
		static_cast<int>(sizeof(this->cadProgressiveCutCounts) /
		    sizeof(this->cadProgressiveCutCounts[0])))
	    this->cadProgressiveCutCounts[payload->activeCut] =
		view_lod_saturating_add(
		    this->cadProgressiveCutCounts[payload->activeCut], 1);
	for (int cut = 0; cut < BOBOL_MESH_LOD_CUT_COUNT_MAX; ++cut)
	    this->cadProgressiveCeilingRenderCosts[cut] =
		view_lod_saturating_add(
		    this->cadProgressiveCeilingRenderCosts[cut],
		    renderCostMetrics[static_cast<size_t>(cut) + 1]);
	return;
    }

    if (payload->resultKind == BOBOL_LOD_RESULT_AABB ||
	payload->resultKind == BOBOL_LOD_RESULT_PROXY) {
	/* Terminal proxies are fixed retained presentations, not bookkeeping-only
	 * placeholders.  Price their authored renderer population in the same
	 * currency as fixed meshes.  In particular, an unpublishable generated
	 * OBB may deliberately reuse a wire structural part, and omitting that
	 * work makes the retained population disagree with the allocation
	 * certificate and completed-frame audit. */
	const size_t cost = bobol_lod_render_cost_units(
	    payload->counts, payload->drawMode, 1);
	this->cadActiveFaceCount = view_lod_saturating_add(
	    this->cadActiveFaceCount, payload->counts.faceCount);
	this->cadActiveRenderCost = view_lod_saturating_add(
	    this->cadActiveRenderCost, cost);
	this->cadMinimumActiveRenderCost = view_lod_saturating_add(
	    this->cadMinimumActiveRenderCost, cost);
	for (int cut = 0; cut < BOBOL_MESH_LOD_CUT_COUNT_MAX; ++cut)
	    this->cadProgressiveCeilingRenderCosts[cut] =
		view_lod_saturating_add(
		    this->cadProgressiveCeilingRenderCosts[cut], cost);
	this->cadProxyPayloadCountValue =
	    view_lod_saturating_add(this->cadProxyPayloadCountValue, 1);
	const int kind = payload->proxy.kind;
	if (kind >= 0 &&
	    kind < static_cast<int>(sizeof(this->cadProxyKindCounts) /
		sizeof(this->cadProxyKindCounts[0])))
	    this->cadProxyKindCounts[kind] =
		view_lod_saturating_add(this->cadProxyKindCounts[kind], 1);
    }
}

void
BObolViewLodState::removeCadPayloadMetrics(const CadPayload *payload)
{
    if (!payload || !payload->isValid() || !payload->presentationActive)
	return;

    CadPayload::RenderCostMetrics fallbackRenderCostMetrics;
    const CadPayload::RenderCostMetrics *renderCostMetrics =
	payload->renderCostMetrics.get();
    if (view_lod_cad_payload_is_mesh(payload) && !renderCostMetrics) {
	/* This is a defensive path for payloads installed by older/internal
	 * callers.  Ordinary insertion always leaves the exact immutable table
	 * above, so removal performs no shared-generation queries. */
	view_lod_cad_payload_render_cost_metrics(
	    payload, fallbackRenderCostMetrics);
	renderCostMetrics = &fallbackRenderCostMetrics;
    }

    this->removeCadResidentDemand(payload);
    if (payload->cacheKey.getLength() > 0) {
	const auto indexed = this->cadPayloadsByAssetKey.find(
	    payload->cacheKey.getString());
	if (indexed != this->cadPayloadsByAssetKey.end()) {
	    indexed->second.erase(const_cast<CadPayload *>(payload));
	    if (indexed->second.empty())
		this->cadPayloadsByAssetKey.erase(indexed);
	}
    }
    this->cadValidPayloadCount =
	view_lod_saturating_subtract(this->cadValidPayloadCount, 1);
    this->cadDisplayMeshBytes = view_lod_saturating_subtract(
	this->cadDisplayMeshBytes, payload->estimateBytes());

    if (payload->resultKind == BOBOL_LOD_RESULT_MESH ||
	payload->resultKind == BOBOL_LOD_RESULT_FULL_DETAIL) {
	const BObolCadPayloadPresentationMetrics presentationMetrics =
	    view_lod_cad_payload_presentation_metrics(payload);
	this->cadMeshPayloadCountValue =
	    view_lod_saturating_subtract(this->cadMeshPayloadCountValue, 1);
	this->cadActiveSourceFaceCount = view_lod_saturating_subtract(
	    this->cadActiveSourceFaceCount, presentationMetrics.sourceFaces);
	if (presentationMetrics.hasSourceMesh)
	    this->cadSourceMeshOccurrenceCount = view_lod_saturating_subtract(
		this->cadSourceMeshOccurrenceCount, 1);
	if (presentationMetrics.hasTemporaryCoverage)
	    this->cadTemporaryCoverageOccurrenceCount =
		view_lod_saturating_subtract(
		    this->cadTemporaryCoverageOccurrenceCount, 1);
	if (payload->progressiveMesh)
	    this->cadProgressivePayloadCountValue =
		view_lod_saturating_subtract(
		    this->cadProgressivePayloadCountValue, 1);
	if (payload->progressiveMesh && payload->presentationLayers.size() > 1)
	    this->cadLayeredProgressivePayloadCount =
		view_lod_saturating_subtract(
		    this->cadLayeredProgressivePayloadCount, 1);
	if (payload->sourceInstanceKey.getLength() > 0) {
	    const auto unsatisfied =
		this->cadUnsatisfiedOccurrencesBySource.find(
		    payload->sourceBindingKey.getString());
	    if (unsatisfied !=
		    this->cadUnsatisfiedOccurrencesBySource.end()) {
		unsatisfied->second.erase(
		    payload->sourceInstanceKey.getString());
		if (unsatisfied->second.empty())
		    this->cadUnsatisfiedOccurrencesBySource.erase(
			unsatisfied);
	    }
	}
	const auto sourceMeshCount = this->cadMeshPayloadCountsBySource.find(
	    payload->sourceBindingKey.getString());
	if (sourceMeshCount != this->cadMeshPayloadCountsBySource.end()) {
	    sourceMeshCount->second =
		view_lod_saturating_subtract(sourceMeshCount->second, 1);
	    if (!sourceMeshCount->second)
		this->cadMeshPayloadCountsBySource.erase(sourceMeshCount);
	}
	this->cadActiveFaceCount = view_lod_saturating_subtract(
	    this->cadActiveFaceCount, payload->counts.faceCount);
	this->cadActiveRenderCost = view_lod_saturating_subtract(
	    this->cadActiveRenderCost,
	    bobol_lod_render_cost_units(
		payload->counts, payload->drawMode, 1));
	this->cadMinimumActiveRenderCost = view_lod_saturating_subtract(
	    this->cadMinimumActiveRenderCost,
	    renderCostMetrics ? (*renderCostMetrics)[0] : 0);
	if (view_lod_cad_payload_is_satisfied(payload))
	    this->cadSatisfiedMeshPayloadCount = view_lod_saturating_subtract(
		this->cadSatisfiedMeshPayloadCount, 1);
	if (view_lod_cad_payload_has_current_presentation(payload, *this))
	    this->cadPresentableMeshPayloadCount =
		view_lod_saturating_subtract(
		    this->cadPresentableMeshPayloadCount, 1);
	this->removeCadMemoryLimitedMetric(payload);
	if (payload->progressiveMesh && payload->activeCut >= 0 &&
	    payload->activeCut <
		static_cast<int>(sizeof(this->cadProgressiveCutCounts) /
		    sizeof(this->cadProgressiveCutCounts[0])))
	    this->cadProgressiveCutCounts[payload->activeCut] =
		view_lod_saturating_subtract(
		    this->cadProgressiveCutCounts[payload->activeCut], 1);
	for (int cut = 0; cut < BOBOL_MESH_LOD_CUT_COUNT_MAX; ++cut)
	    this->cadProgressiveCeilingRenderCosts[cut] =
		view_lod_saturating_subtract(
		    this->cadProgressiveCeilingRenderCosts[cut],
		    renderCostMetrics ?
			(*renderCostMetrics)[static_cast<size_t>(cut) + 1] : 0);
	return;
    }

    if (payload->resultKind == BOBOL_LOD_RESULT_AABB ||
	payload->resultKind == BOBOL_LOD_RESULT_PROXY) {
	const size_t cost = bobol_lod_render_cost_units(
	    payload->counts, payload->drawMode, 1);
	this->cadActiveFaceCount = view_lod_saturating_subtract(
	    this->cadActiveFaceCount, payload->counts.faceCount);
	this->cadActiveRenderCost = view_lod_saturating_subtract(
	    this->cadActiveRenderCost, cost);
	this->cadMinimumActiveRenderCost = view_lod_saturating_subtract(
	    this->cadMinimumActiveRenderCost, cost);
	for (int cut = 0; cut < BOBOL_MESH_LOD_CUT_COUNT_MAX; ++cut)
	    this->cadProgressiveCeilingRenderCosts[cut] =
		view_lod_saturating_subtract(
		    this->cadProgressiveCeilingRenderCosts[cut], cost);
	this->cadProxyPayloadCountValue =
	    view_lod_saturating_subtract(
		this->cadProxyPayloadCountValue, 1);
	const int kind = payload->proxy.kind;
	if (kind >= 0 &&
	    kind < static_cast<int>(sizeof(this->cadProxyKindCounts) /
		sizeof(this->cadProxyKindCounts[0])))
	    this->cadProxyKindCounts[kind] = view_lod_saturating_subtract(
		this->cadProxyKindCounts[kind], 1);
    }
}

void
BObolViewLodState::clear(void)
{
    this->clearCadPresentations();
    this->meshBindings.clear();
    this->proxyBindings.clear();
    this->cadSourceBindings.clear();
    this->cadSourceEntryBindings.clear();
    this->cadAssetBindings.clear();
    this->cadBindings.clear();
    this->residentCadProgressiveCuts.clear();
    memset(this->residentCadProgressiveActiveCutCounts, 0,
	sizeof(this->residentCadProgressiveActiveCutCounts));
    memset(this->residentCadProgressiveRequestedCutCounts, 0,
	sizeof(this->residentCadProgressiveRequestedCutCounts));
    this->residentCadProgressiveCountValue = 0;
    this->residentCadProgressiveActiveRenderCost = 0;
    this->residentCadProgressiveMinimumRenderCost = 0;
    memset(this->residentCadProgressiveCeilingRenderCosts, 0,
	sizeof(this->residentCadProgressiveCeilingRenderCosts));
    this->cadOccurrenceFailures.clear();
    this->cadOccurrenceChanges.clear();
    this->clearCadPayloadMetrics();
    this->noteResidentMeshesChanged("view-state-clear");
}

SoCADAssembly *
BObolViewLodState::findCadPresentation(
    const SoBRLDatabaseSource *source,
    SbString *contentKey) const
{
    if (!source)
	return NULL;
    const std::string key = view_lod_source_primary_key(source);
    const auto found = this->cadPresentations.find(key);
    if (found == this->cadPresentations.end())
	return NULL;
    if (found->second.sourceRoutingId !=
	source->getCompactSourceRoutingId())
	return NULL;
    if (contentKey)
	*contentKey = found->second.contentKey;
    return found->second.assembly;
}

void
BObolViewLodState::setCadPresentation(
    const SoBRLDatabaseSource *source,
    SoCADAssembly *assembly,
    const SbString &contentKey) const
{
    if (!source)
	return;
    const std::string key = view_lod_source_primary_key(source);
    CadPresentation &presentation = this->cadPresentations[key];
    const uint64_t sourceRoutingId = source->getCompactSourceRoutingId();
    if (presentation.sourceRoutingId != sourceRoutingId &&
	presentation.assembly == assembly)
	assembly = NULL;
    if (presentation.assembly != assembly) {
	/* A frame-start observation contains non-owning assembly pointers.  A
	 * presentation replacement may release the last owning reference below,
	 * so retire the observation before changing ownership.  The next render
	 * traversal will arm a new coherent snapshot. */
	this->cadPresentationFrameStartExecutionSerials.clear();
	this->cadPresentationFrameStartPreparationSnapshots.clear();
	this->cadPresentationFrameObservationArmed = FALSE;
	if (assembly) {
	    assembly->ref();
	    this->cadPresentationAssemblyUseCounts[assembly]++;
	}
	if (presentation.assembly) {
	    const auto use = this->cadPresentationAssemblyUseCounts.find(
		presentation.assembly);
	    if (use != this->cadPresentationAssemblyUseCounts.end()) {
		if (use->second > 1)
		    use->second--;
		else
		    this->cadPresentationAssemblyUseCounts.erase(use);
	    }
	    presentation.assembly->unref();
	}
	presentation.assembly = assembly;
	this->cadPresentationFrameStatusValid = FALSE;
    }
    presentation.sourceRoutingId = sourceRoutingId;
    presentation.contentKey = contentKey;
    if (!presentation.assembly)
	this->cadPresentations.erase(key);
}

void
BObolViewLodState::pruneCadPresentations(
    const std::vector<SoBRLDatabaseSource *> &activeSources) const
{
    if (this->cadPresentations.empty())
	return;

    std::unordered_map<std::string, uint64_t> activeRoutingIds;
    activeRoutingIds.reserve(activeSources.size());
    for (const SoBRLDatabaseSource *source : activeSources) {
	if (!source)
	    continue;
	activeRoutingIds[view_lod_source_primary_key(source)] =
	    source->getCompactSourceRoutingId();
    }

    bool pruned = false;
    for (auto it = this->cadPresentations.begin();
	 it != this->cadPresentations.end();) {
	const auto live = activeRoutingIds.find(it->first);
	if (live != activeRoutingIds.end() &&
	    live->second == it->second.sourceRoutingId) {
	    ++it;
	    continue;
	}
	if (!pruned) {
	    this->cadPresentationFrameStartExecutionSerials.clear();
	    this->cadPresentationFrameStartPreparationSnapshots.clear();
	    this->cadPresentationFrameObservationArmed = FALSE;
	    pruned = true;
	}
	if (it->second.assembly) {
	    const auto use = this->cadPresentationAssemblyUseCounts.find(
		it->second.assembly);
	    if (use != this->cadPresentationAssemblyUseCounts.end()) {
		if (use->second > 1)
		    use->second--;
		else
		    this->cadPresentationAssemblyUseCounts.erase(use);
	    }
	    it->second.assembly->unref();
	}
	it = this->cadPresentations.erase(it);
    }
    if (pruned)
	this->cadPresentationFrameStatusValid = FALSE;
}

void
BObolViewLodState::clearCadPresentations(void) const
{
    /* Invalidate the non-owning frame-start snapshot before unref'ing any
     * assemblies.  LoD policy changes can clear presentations between a GL
     * traversal and the following HUD/status query; retaining these pointers
     * made that query dereference deleted SoCADAssembly objects. */
    this->cadPresentationFrameStartExecutionSerials.clear();
    this->cadPresentationFrameStartPreparationSnapshots.clear();
    this->cadPresentationFrameObservationArmed = FALSE;
    for (auto &binding : this->cadPresentations) {
	if (binding.second.assembly)
	    binding.second.assembly->unref();
	binding.second.assembly = NULL;
    }
    this->cadPresentations.clear();
    this->cadPresentationAssemblyUseCounts.clear();
    this->cadPresentationFrameStatusValid = FALSE;
}

void
BObolViewLodState::setNormalStyle(NormalStyle style, float creaseAngleDegrees)
{
    if (style < NORMAL_AUTHORED || style > NORMAL_SMOOTH)
	style = NORMAL_AUTHORED;
    if (!std::isfinite(creaseAngleDegrees))
	creaseAngleDegrees = 60.0f;
    creaseAngleDegrees = std::max(0.0f,
	std::min(180.0f, creaseAngleDegrees));
    if (this->normalStyle == style &&
	std::fabs(this->normalCreaseAngle - creaseAngleDegrees) <= 1.0e-6f)
	return;
    this->normalStyle = style;
    this->normalCreaseAngle = creaseAngleDegrees;
    /* Reclassify once at the explicit policy change, then maintain this
     * counter incrementally as results arrive.  Frame/HUD readiness remains
     * O(1), including while the old page layers are still being displayed. */
    this->cadPresentableMeshPayloadCount = 0;
    for (const auto &source : this->cadSourceBindings)
	for (const auto &entry : source.second) {
	    const CadPayload *payload = entry.second.get();
	    if (payload && payload->isValid() &&
		view_lod_cad_payload_has_current_presentation(payload, *this))
		++this->cadPresentableMeshPayloadCount;
	}
    /* This is a presentation policy change, not a geometry mutation.  Keep
     * both the resident payloads and their last coherent renderer assemblies
     * until the controller's presentation-repair pass publishes replacements.
     * That atomic handoff prevents a normal-style command from flashing the
     * structural fallback while worker-side spatial normals are prepared. */
}

BObolViewLodState::NormalStyle
BObolViewLodState::getNormalStyle(void) const
{
    return this->normalStyle;
}

float
BObolViewLodState::getNormalCreaseAngle(void) const
{
    return this->normalCreaseAngle;
}

SbBool
BObolViewLodState::applyMeshResult(const SoBRLMeshShape *shape,
				     const BObolLodResult &result)
{
    BObolLodResult copy = result;
    return this->applyMeshResultInternal(shape, copy, FALSE);
}

SbBool
BObolViewLodState::applyMeshResultInternal(const SoBRLMeshShape *shape,
	BObolLodResult &result, SbBool consume)
{
    if (!shape ||
	result.resultKind != BOBOL_LOD_RESULT_MESH ||
	result.providerStatus != BOBOL_LOD_PROVIDER_READY ||
	(!result.mesh.isValid() && !result.preparedCadGeometry &&
	 (!result.progressiveMesh || !result.progressiveMesh->isValid())))
	return FALSE;

    MeshPayloadPtr payload(new MeshPayload);
    payload->progressiveMesh = result.progressiveMesh;
    if (consume)
	payload->mesh = std::move(result.mesh);
    else
	payload->mesh = result.mesh;
    payload->sourcePath = shape->sourcePath.getValue();
    payload->sourceName = shape->sourceName.getValue();
    payload->sourceIdentity = shape->sourceIdentity.getValue();
    payload->cacheIdentity = result.cacheKey.value;
    payload->cacheKey = result.geometry.cacheKey.isValid() ?
	result.geometry.cacheKey.value : result.cacheKey.value;
    payload->sourceContentHash = result.request.sourceContentHash;
    payload->resultKind = result.resultKind;
    payload->qualityTier = result.qualityTier;
    payload->providerStatus = result.providerStatus;
    payload->activeCut = result.geometry.activeCut;
    payload->residentCut = result.residentCut;
    payload->requestedCut = result.resolvedCut >= 0 ?
	result.resolvedCut : result.request.requestedCut;
    payload->requiredChunks = result.request.requiredChunks;
    payload->residentAdmissionRevision =
	result.residentAdmissionRevision;
    payload->viewRevision = result.request.viewRevision.value();
    payload->policyRevision = result.request.policyRevision.value();
    payload->counts = result.counts;
    payload->bounds = result.bounds;
    payload->hasSnappedPoints = result.hasSnappedPoints;
    payload->hasNormals = result.hasNormals;
    payload->shadedCullBackfaces = result.shadedCullBackfaces;
    payload->memoryLimited = result.memoryLimited;
    payload->diagnostic = result.diagnostic;

    std::vector<std::string> keys;
    view_lod_shape_keys(keys, shape);
    view_lod_result_keys(keys, result);
    for (size_t i = 0; i < keys.size(); i++)
	this->meshBindings[keys[i]] = payload;

    return TRUE;
}

SbBool
BObolViewLodState::applyProxyResult(const SoBRLMeshShape *shape,
				      const BObolLodResult &result)
{
    BObolLodResult copy = result;
    return this->applyProxyResultInternal(shape, copy, FALSE);
}

SbBool
BObolViewLodState::applyProxyResultInternal(const SoBRLMeshShape *shape,
	BObolLodResult &result, SbBool consume)
{
    if (!shape ||
	(result.resultKind != BOBOL_LOD_RESULT_AABB &&
	 result.resultKind != BOBOL_LOD_RESULT_PROXY) ||
	result.providerStatus != BOBOL_LOD_PROVIDER_READY ||
	!result.proxy.isValid())
	return FALSE;

    ProxyPayloadPtr payload(new ProxyPayload);
    if (consume)
	payload->proxy = std::move(result.proxy);
    else
	payload->proxy = result.proxy;
    payload->sourcePath = shape->sourcePath.getValue();
    payload->sourceName = shape->sourceName.getValue();
    payload->sourceIdentity = shape->sourceIdentity.getValue();
    payload->cacheIdentity = shape->cacheIdentity.getValue();
    payload->cacheKey = result.cacheKey.value;
    payload->resultKind = result.resultKind;
    payload->qualityTier = result.qualityTier;
    payload->providerStatus = result.providerStatus;
    payload->viewRevision = result.request.viewRevision.value();
    payload->policyRevision = result.request.policyRevision.value();
    payload->counts = result.counts;
    payload->bounds = result.bounds;
    payload->diagnostic = result.diagnostic;

    std::vector<std::string> keys;
    view_lod_shape_keys(keys, shape);
    view_lod_result_keys(keys, result);
    for (size_t i = 0; i < keys.size(); i++)
	this->proxyBindings[keys[i]] = payload;

    return TRUE;
}

SbBool
BObolViewLodState::applyDisplayResult(const SoBRLMeshShape *shape,
					const BObolLodResult &result)
{
    if (result.resultKind == BOBOL_LOD_RESULT_MESH ||
	result.resultKind == BOBOL_LOD_RESULT_FULL_DETAIL)
	return this->applyMeshResult(shape, result);

    return this->applyProxyResult(shape, result);
}

SbBool
BObolViewLodState::consumeDisplayResult(const SoBRLMeshShape *shape,
	BObolLodResult &result)
{
    if (result.resultKind == BOBOL_LOD_RESULT_MESH ||
	result.resultKind == BOBOL_LOD_RESULT_FULL_DETAIL)
	return this->applyMeshResultInternal(shape, result, TRUE);
    return this->applyProxyResultInternal(shape, result, TRUE);
}

void
BObolViewLodState::recordCadOccurrenceFailure(
    const std::string &sourceBindingKey,
    const std::string &occurrenceKey,
    const BObolLodResult &result,
    int providerStatus)
{
    CadOccurrenceFailure &failure =
	this->cadOccurrenceFailures[sourceBindingKey][occurrenceKey];
    failure.databaseRevision = result.request.databaseRevision.value();
    failure.sourceRevision = result.request.sourceRevision.value();
    failure.sourceContentHash = result.request.sourceContentHash;
    failure.viewRevision = result.request.viewRevision.value();
    failure.policyRevision = result.request.policyRevision.value();
    failure.requestedCut = result.request.requestedCut;
    failure.drawMode = result.request.drawMode;
    failure.qualityTier = result.request.qualityTier;
    failure.providerStatus = providerStatus;

    /* A retained lower cut remains useful, but this exact missing suffix is
     * no longer refinement work.  Keep the payload and remove only its
     * retry-frontier entry. */
    if (result.request.occurrenceKey.getLength() == 0)
	return;
    const auto unsatisfied = this->cadUnsatisfiedOccurrencesBySource.find(
	sourceBindingKey);
    if (unsatisfied == this->cadUnsatisfiedOccurrencesBySource.end())
	return;
    unsatisfied->second.erase(occurrenceKey);
    if (unsatisfied->second.empty())
	this->cadUnsatisfiedOccurrencesBySource.erase(unsatisfied);
}

SbBool
BObolViewLodState::applySourceResult(
    const SoBRLDatabaseSource *source,
    const BObolLodResult &result)
{
    BObolLodResult copy = result;
    return this->applySourceResultInternal(source, copy, FALSE, NULL) !=
	SourceResultDisposition::RETRY_CURRENT_DEMAND ? TRUE : FALSE;
}

SbBool
BObolViewLodState::replaceCadPayloadWithTerminalProxy(
    const SoBRLDatabaseSource *source, const CadPayload *payload,
    const BObolLodResult &result)
{
    if (!source || !payload || payload->ownerState != this ||
	payload->sourceInstanceKey.getLength() == 0 ||
	result.resultKind != BOBOL_LOD_RESULT_PROXY ||
	result.proxy.kind != BOBOL_LOD_PROXY_OBB || !result.proxy.isValid() ||
	!result.terminal || result.request.occurrenceKey.getLength() == 0 ||
	bu_strcmp(payload->sourceInstanceKey.getString(),
	    result.request.occurrenceKey.getString()) != 0)
	return FALSE;

    BObolLodResult copy = result;
    if (this->applySourceResultInternal(
	    source, copy, FALSE, payload) != SourceResultDisposition::ACCEPTED)
	return FALSE;
    const CadPayload *replacement = this->findCadForOccurrence(
	source, result.request.occurrenceKey);
    return replacement && replacement->resultKind == BOBOL_LOD_RESULT_PROXY &&
	replacement->proxy.kind == BOBOL_LOD_PROXY_OBB ? TRUE : FALSE;
}

BObolViewLodState::SourceResultDisposition
BObolViewLodState::consumeSourceResult(
    const SoBRLDatabaseSource *source,
    BObolLodResult &result)
{
    return this->applySourceResultInternal(source, result, TRUE, NULL);
}

BObolViewLodState::SourceResultDisposition
BObolViewLodState::applySourceResultInternal(
    const SoBRLDatabaseSource *source,
    BObolLodResult &result,
    SbBool consume,
    const BObolViewLodState::CadPayload *forcedReplacement)
{
    if (!source)
	return SourceResultDisposition::RETRY_CURRENT_DEMAND;

    /* Authenticate identity before interpreting provider status.  In
     * particular, a terminal failure for a retired population must not become
     * failure evidence for a replacement which reused its key or dense slot.
     * This view-state boundary does not own current demand, so its context
     * deliberately preserves the request's view/policy pair; the controller
     * authenticates those domains before calling this reducer. */
    BObolLodResultAuthenticationContext authenticationContext;
    authenticationContext.sourceRoutingId =
	source->getCompactSourceRoutingId();
    authenticationContext.sourcePopulationEpoch =
	source->getCompactPopulationEpoch();
    authenticationContext.viewRevision = result.request.viewRevision;
    authenticationContext.policyRevision = result.request.policyRevision;
    const BObolLodResultAuthentication authentication =
	BObolLodResultAuthenticationContract::evaluate(
	    result.request, result.providerStatus, authenticationContext);
    if (authentication.disposition ==
	    BObolLodResultDisposition::SUPERSEDE)
	return SourceResultDisposition::RETRY_CURRENT_DEMAND;

    /* Validate positional and semantic identity together once at the result
     * boundary.  Downstream bounded planning may then treat an empty current
     * dense slot as authoritative negative evidence instead of repeating a
     * string-table fallback for every structural occurrence and every frame.
     * Source-wide/hand-authored results carry UINT32_MAX and retain their
     * semantic-key routing contract. */
    if (result.request.occurrenceKey.getLength() > 0 &&
	result.request.sourceEntryIndex != UINT32_MAX) {
	size_t resolvedEntryIndex = 0;
	if (!source->getCompactInstanceIndex(
		result.request.occurrenceKey.getString(), resolvedEntryIndex) ||
	    resolvedEntryIndex != static_cast<size_t>(
		result.request.sourceEntryIndex))
	    return SourceResultDisposition::RETRY_CURRENT_DEMAND;
    }

    const std::string sourceBindingKey = view_lod_source_primary_key(source);
    const std::string occurrenceKey =
	view_lod_cad_occurrence_key(result.request.occurrenceKey);
    if (authentication.disposition ==
	    BObolLodResultDisposition::RECORD_TERMINAL_FAILURE) {
	if (getenv("BOBOL_LOD_TRACE_FAILURES"))
	    bu_log("BObol LoD terminal failure occurrence=%s object=%s "
		   "status=%d cut=%d diagnostic=%s\n",
		   result.request.occurrenceKey.getString(),
		   result.request.objectPath.getString(),
		   result.providerStatus, result.request.requestedCut,
		   result.diagnostic.getString());
	this->recordCadOccurrenceFailure(sourceBindingKey, occurrenceKey,
	    result, result.providerStatus);
	return SourceResultDisposition::ACCEPTED;
    }
    if (authentication.disposition != BObolLodResultDisposition::PUBLISH)
	return SourceResultDisposition::RETRY_CURRENT_DEMAND;

    if ((result.resultKind == BOBOL_LOD_RESULT_MESH ||
	 result.resultKind == BOBOL_LOD_RESULT_FULL_DETAIL) &&
	!result.mesh.isValid() &&
	!result.preparedCadGeometry &&
	result.presentationLayers.empty() &&
	(!result.progressiveMesh || !result.progressiveMesh->isValid())) {
	this->recordCadOccurrenceFailure(sourceBindingKey, occurrenceKey,
	    result, BOBOL_LOD_PROVIDER_ERROR);
	return SourceResultDisposition::ACCEPTED;
    }
    if ((result.resultKind == BOBOL_LOD_RESULT_AABB ||
	 result.resultKind == BOBOL_LOD_RESULT_PROXY) &&
	!result.proxy.isValid()) {
	this->recordCadOccurrenceFailure(sourceBindingKey, occurrenceKey,
	    result, BOBOL_LOD_PROVIDER_ERROR);
	return SourceResultDisposition::ACCEPTED;
    }
    if (result.resultKind != BOBOL_LOD_RESULT_MESH &&
	result.resultKind != BOBOL_LOD_RESULT_FULL_DETAIL &&
	result.resultKind != BOBOL_LOD_RESULT_AABB &&
	result.resultKind != BOBOL_LOD_RESULT_PROXY) {
	this->recordCadOccurrenceFailure(sourceBindingKey, occurrenceKey,
	    result, BOBOL_LOD_PROVIDER_ERROR);
	return SourceResultDisposition::ACCEPTED;
    }

    /* Do not let an out-of-order older bootstrap erase a current demand's
     * known failure.  A successful result for the exact demand does prove
     * that the suppression is no longer needed. */
    const auto sourceFailures =
	this->cadOccurrenceFailures.find(sourceBindingKey);
    if (sourceFailures != this->cadOccurrenceFailures.end()) {
	const auto failed = sourceFailures->second.find(occurrenceKey);
	if (failed != sourceFailures->second.end()) {
	    const CadOccurrenceFailure &failure = failed->second;
	    if (failure.databaseRevision ==
		    result.request.databaseRevision &&
		failure.sourceRevision == result.request.sourceRevision &&
		failure.sourceContentHash ==
		    result.request.sourceContentHash &&
		failure.viewRevision == result.request.viewRevision &&
		failure.policyRevision == result.request.policyRevision &&
		failure.requestedCut == result.request.requestedCut &&
		failure.drawMode == result.request.drawMode &&
		failure.qualityTier == result.request.qualityTier) {
		sourceFailures->second.erase(failed);
		if (sourceFailures->second.empty())
		    this->cadOccurrenceFailures.erase(sourceFailures);
	    }
	}
    }

    /*
     * Build the candidate privately, then publish it.  A compact occurrence
     * refines the same authoritative slot many times; when its asset path is
     * unchanged, reuse that slot's CadPayload allocation and move the new
     * small metadata/shared-geometry handles into it.  All alias and asset
     * indexes either resolve the source/occurrence map or already hold the
     * same shared pointer, so pointer identity remains stable while the
     * immutable geometry generation changes atomically between frames.
     */
    CadPayload candidate;
    CadPayload *payload = &candidate;
    payload->progressiveMesh = result.progressiveMesh;
    payload->preparedCadGeometry = result.preparedCadGeometry;
    payload->preparedCadGeometryRevision =
	result.preparedCadGeometryRevision;
    payload->presentationLayers = result.presentationLayers;
    if (consume) {
	payload->mesh = std::move(result.mesh);
	payload->proxy = std::move(result.proxy);
    } else {
	payload->mesh = result.mesh;
	payload->proxy = result.proxy;
    }
    payload->sourcePath = result.request.objectPath.getLength() > 0 ?
	result.request.objectPath : source->path.getValue();
    payload->sourceName = result.request.objectName.getLength() > 0 ?
	result.request.objectName :
	SbString(view_lod_leaf_name_from_path(payload->sourcePath));
    payload->sourceIdentity =
	source->realizationIdentity.getValue().getLength() > 0 ?
	source->realizationIdentity.getValue() : source->path.getValue();
    /* This field intentionally means a compact occurrence key, not the
     * source-node key.  An empty value is a source-wide direct-node binding that
     * may fall back to a path; a nonempty value must never alias a sibling. */
    payload->sourceInstanceKey = result.request.occurrenceKey;
    payload->sourceBindingKey = sourceBindingKey.c_str();
    payload->sourceRoutingId = result.request.sourceRoutingId != 0 ?
	result.request.sourceRoutingId.value() :
	source->getCompactSourceRoutingId();
    payload->sourcePopulationEpoch =
	result.request.sourcePopulationEpoch.value();
    payload->sourceEntryIndex = result.request.sourceEntryIndex;
    payload->cacheIdentity = result.cacheKey.value;
    payload->cacheKey = result.geometry.cacheKey.isValid() ?
	result.geometry.cacheKey.value : result.cacheKey.value;
    payload->sourceContentHash = result.request.sourceContentHash;
    payload->databaseRevision = result.request.databaseRevision.value();
    payload->sourceRevision = result.request.sourceRevision.value();
    payload->resultKind = result.resultKind;
    payload->qualityTier = result.qualityTier;
    payload->providerStatus = result.providerStatus;
    payload->drawMode = result.request.drawMode;
    payload->normalStyle = result.request.normalStyle;
    payload->normalCreaseAngle = result.request.normalCreaseAngle;
    payload->activeCut = result.geometry.activeCut;
    payload->residentCut = result.residentCut;
    payload->requestedCut = result.resolvedCut >= 0 ?
	result.resolvedCut : result.request.requestedCut;
    payload->requiredChunks = result.request.requiredChunks;
    payload->presentedChunks.clear();
    payload->projectedPixelDiameter =
	result.request.projectedPixelDiameter;
    payload->projectedPixelArea = result.request.projectedPixelArea;
    payload->projectedPixelPerimeter =
	result.request.projectedPixelPerimeter;
    payload->projectedBoundsContained =
	result.request.projectedBoundsContained;
    payload->targetPixelError = result.request.targetPixelError;
    payload->residentAdmissionRevision =
	result.residentAdmissionRevision;
    payload->viewRevision = result.request.viewRevision.value();
    payload->policyRevision = result.request.policyRevision.value();
    payload->visualEmphasis = result.request.visualEmphasis;
    payload->counts = result.counts;
    payload->bounds = result.bounds;
    payload->hasSnappedPoints = result.hasSnappedPoints;
    payload->hasNormals = result.hasNormals;
    payload->shadedCullBackfaces = result.shadedCullBackfaces;
    payload->memoryLimited = result.memoryLimited;
    payload->diagnostic = result.diagnostic;
    (void)view_lod_update_projected_cut_counts(payload, result.request);
    /* Preserve provider accounting for an ordinary whole-prefix result.
     * In particular, it may carry an authored wire line count or byte count
     * which the compact PoP census does not reconstruct.  Only a clipped
     * occurrence needs its provider counts replaced by the retained visible
     * population. */
    if (payload->projectedCutCounts && payload->activeCut >= 0)
	payload->counts = (*payload->projectedCutCounts)[
	    static_cast<size_t>(payload->activeCut)];

    std::unordered_map<std::string, CadPayloadPtr> &sourcePayloads =
	this->cadSourceBindings[sourceBindingKey];
    const auto current = sourcePayloads.find(occurrenceKey);
    const bool forceCurrentReplacement = forcedReplacement &&
	current != sourcePayloads.end() && current->second &&
	current->second.get() == forcedReplacement &&
	forcedReplacement->ownerState == this && result.terminal &&
	result.resultKind == BOBOL_LOD_RESULT_PROXY &&
	result.proxy.kind == BOBOL_LOD_PROXY_OBB;
    if (forcedReplacement && !forceCurrentReplacement)
	return SourceResultDisposition::RETRY_CURRENT_DEMAND;
    bool retainedAllocationRepair = false;
    bool retainedAllocationMismatch = false;

    /*
     * Provider results publish immutable geometry and residency; they do not
     * own the mutable view demand.  A wheel/trackpad stream can retarget an
     * occurrence several times while one cumulative PoP suffix is in flight.
     * The service deliberately coalesces those requests by asset, so the
     * completing task can carry an older (or merely less exact) requested
     * cut even after the controller rebases its camera epochs.  Replacing the
     * payload wholesale in that state briefly made the older request look
     * satisfied.  No refinement replay was then required until another input
     * event happened to wake the planner.
     *
     * Preserve the owner-thread demand whenever the retained occurrence is
     * at least as current and the result extends the same immutable asset.
     * The newly prepared renderer generation is still installed below.  Its
     * spatial population census is invalidated because the shared generation
     * may have grown; the next bounded demand pass recomputes it from the
     * retained current projection rather than using the worker's stale one.
     */
    if (current != sourcePayloads.end() && current->second) {
	const CadPayload *retained = current->second.get();
	const bool retainedAllocationCovered =
	    this->cadPayloadCoveredByActiveAllocation(retained);
	retainedAllocationMismatch = retainedAllocationCovered &&
	    !view_lod_cad_payload_realizes_allocated_presentation(retained);
	const bool sameAsset = retained->progressiveMesh &&
	    retained->progressiveMesh == payload->progressiveMesh &&
	    retained->databaseRevision == payload->databaseRevision &&
	    retained->sourceContentHash == payload->sourceContentHash &&
	    (payload->sourceContentHash != 0 ||
	     retained->sourceRevision == payload->sourceRevision) &&
	    retained->drawMode == payload->drawMode;
	const bool retainedDemandIsNewer =
	    retained->viewRevision >= payload->viewRevision &&
	    retained->policyRevision >= payload->policyRevision &&
	    (retained->viewRevision > payload->viewRevision ||
	     retained->policyRevision > payload->policyRevision);
	/* The worker may resolve its hierarchy selection more coarsely than a
	 * later coalesced request even after the result has been epoch-rebased.
	 * In an otherwise identical epoch, preserve only that demonstrably richer
	 * owner demand.  Treating all equal-epoch payloads as stale would suppress
	 * a legitimate current provider result after a source/spatial update. */
	const bool retainedCoalescedDemandIsRicher =
	    retained->viewRevision == payload->viewRevision &&
	    retained->policyRevision == payload->policyRevision &&
	    retained->requestedCut > payload->requestedCut;
	const bool retainedDemandMatches =
	    retained->viewRevision == payload->viewRevision &&
	    retained->policyRevision == payload->policyRevision &&
	    retained->requestedCut == payload->requestedCut &&
	    retained->requiredChunks == payload->requiredChunks;
	const bool retainedOwnsDemand = sameAsset &&
	    (retainedDemandIsNewer || retainedCoalescedDemandIsRicher ||
	     retainedDemandMatches);
	/* A prepared-page result can be the missing renderer half of an already
	 * committed allocation.  Preserve that certificate only for the same
	 * retained demand and asset, at an unchanged resident high-water mark, and
	 * only when the allocation was explicitly waiting for presentation.  Other
	 * result publications remain population changes and invalidate the old
	 * allocation in the usual way. */
	retainedAllocationRepair = !forceCurrentReplacement &&
	    retainedAllocationCovered && retainedAllocationMismatch &&
	    retainedOwnsDemand && payload->progressiveMesh &&
	    payload->progressiveMesh->hasSpatialClusters() &&
	    !payload->requiredChunks.empty() &&
	    payload->residentCut == retained->residentCut;
	if (retainedOwnsDemand) {
	    if (getenv("BOBOL_LOD_TRACE_BUDGET"))
		bu_log("BObol cumulative result retained current demand "
		       "object=%s active=%d/%d requested=%d/%d "
		       "view=%llu/%llu policy=%llu/%llu\n",
		       retained->sourceName.getString(), retained->activeCut,
		       payload->activeCut, retained->requestedCut,
		       payload->requestedCut,
		       static_cast<unsigned long long>(retained->viewRevision),
		       static_cast<unsigned long long>(payload->viewRevision),
		       static_cast<unsigned long long>(retained->policyRevision),
		       static_cast<unsigned long long>(payload->policyRevision));
	    payload->requestedCut = retained->requestedCut;
	    payload->requiredChunks = retained->requiredChunks;
	    payload->projectedPixelDiameter =
		retained->projectedPixelDiameter;
	    payload->projectedPixelArea = retained->projectedPixelArea;
	    payload->projectedPixelPerimeter =
		retained->projectedPixelPerimeter;
	    payload->projectedBoundsContained =
		retained->projectedBoundsContained;
	    payload->targetPixelError = retained->targetPixelError;
	    payload->viewRevision = retained->viewRevision;
	    payload->policyRevision = retained->policyRevision;
	    payload->visualEmphasis = retained->visualEmphasis;
	    payload->projectedCutCounts.reset();
	    payload->projectedCutCountsViewRevision = 0;
	    payload->projectedCutCountsPolicyRevision = 0;
	    payload->projectedCutCountsMeshRevision = 0;
	    /* The old immutable presentation remains authoritative until the
	     * richer generation is committed.  A provider owns residency, not the
	     * occurrence's presentation cut: a cache reload after prefix
	     * compaction commonly carries the asset's bootstrap cut even though
	     * the new generation can draw the richer cut already selected by the
	     * owner thread.  Preserve that cut rather than flashing or terminating
	     * at the bootstrap population.  Explicit allocation/interaction
	     * retargeting remains the sole authority which may lower it.
	     *
	     * Recomputing the census against a concurrently grown/compacted shared
	     * asset can observe no common chunk frontier and transiently publish a
	     * zero-cost scene.  Preserve the exact completed-frame census whenever
	     * the retained presentation remains drawable; for a genuinely richer
	     * provider cut retain the provider's conservative result census.  The
	     * next bounded projection pass replaces either with current view-local
	     * counts. */
	}
	/* Residency publication is never presentation authority.  This rule also
	 * applies when the result carries a newer camera demand: interaction uses
	 * a reversible renderer ceiling, and the quiet scene allocator explicitly
	 * retargets occurrence cuts after measuring the new projection.  Letting a
	 * provider install its bootstrap cut first made cache growth after zoom or
	 * compaction collapse Lucy to a few dozen faces before that allocator ran.
	 * Retain the completed cut whenever the newly published generation can
	 * draw it.  If the result owns newer demand, price that cut with its new
	 * projection census; otherwise retain the prior exact census as described
	 * above. */
	if (sameAsset && retained->activeCut > payload->activeCut &&
	    view_lod_cad_payload_has_drawable_presentation_at(
		payload, retained->activeCut)) {
	    payload->activeCut = retained->activeCut;
	    payload->counts = retainedOwnsDemand ? retained->counts :
		view_lod_cad_counts_at_cut(payload, retained->activeCut);
	}
    }
    view_lod_update_cad_presented_chunks(payload);
    if (!forceCurrentReplacement &&
	current != sourcePayloads.end() && current->second &&
	view_lod_cad_payload_rank(*current->second) >
	    view_lod_cad_payload_rank(*payload))
	return SourceResultDisposition::UNCHANGED;
    if (!forceCurrentReplacement &&
	current != sourcePayloads.end() && current->second &&
	view_lod_cad_publication_unchanged(*current->second, *payload)) {
	/* Another occurrence may have acquired this same asset since its first
	 * publication.  Let it adopt the retained renderer generation, but do not
	 * replace this occurrence or advance the CAD/allocation revisions unless
	 * that adoption actually changed a sibling presentation. */
	return this->adoptSharedCadPresentation(current->second.get()) > 0 ?
	    SourceResultDisposition::ACCEPTED :
	    SourceResultDisposition::UNCHANGED;
    }
    CadPayloadPtr publishedPayload;
    if (current != sourcePayloads.end() && current->second) {
	/* Provider results replace renderer generations, not the owner-thread
	 * scene allocation.  Preserve the latter across an asynchronous resident
	 * suffix publication; its epoch checks make a stale allocation inert. */
	if (!forceCurrentReplacement) {
	    payload->presentationActive =
		current->second->presentationActive;
	    payload->allocatedCut = current->second->allocatedCut;
	    payload->allocationDrawMode = current->second->allocationDrawMode;
	    payload->allocationViewRevision =
		current->second->allocationViewRevision;
	    payload->allocationPolicyRevision =
		current->second->allocationPolicyRevision;
	    payload->allocationPlanSerial =
		current->second->allocationPlanSerial;
	}
	if (current->second->sourceEntryIndex != UINT32_MAX) {
	    const auto indexedSource = this->cadSourceEntryBindings.find(
		current->second->sourceRoutingId);
	    const size_t oldIndex = static_cast<size_t>(
		current->second->sourceEntryIndex);
	    if (indexedSource != this->cadSourceEntryBindings.end() &&
		oldIndex < indexedSource->second.size() &&
		indexedSource->second[oldIndex] == current->second.get())
		    indexedSource->second[oldIndex] = NULL;
	}
	if (!current->second->presentationActive)
	    this->cadDisplayMeshBytes = view_lod_saturating_subtract(
		this->cadDisplayMeshBytes,
		current->second->estimateBytes());
	this->removeCadPayloadMetrics(current->second.get());
	const bool reuseCompactSlot = !forceCurrentReplacement &&
	    result.request.occurrenceKey.getLength() > 0 &&
	    view_lod_paths_equal(current->second->sourcePath,
		payload->sourcePath);
	if (reuseCompactSlot) {
	    publishedPayload = current->second;
	    *publishedPayload = std::move(candidate);
	}
    }
    if (!publishedPayload)
	publishedPayload =
	    std::make_shared<CadPayload>(std::move(candidate));
    payload = publishedPayload.get();
    payload->ownerState = this;

    /*
     * Compact occurrences have one authoritative source/occurrence slot.
     * They are resolved directly by every CAD planner and result consumer;
     * adding the same payload to cadBindings used to allocate another long
     * string/hash record per leaf and retained obsolete result aliases across
     * refinement generations.  Keep aliases only for source-wide direct-node
     * results which genuinely need path/name lookup.
     */
    if (payload->sourceInstanceKey.getLength() == 0) {
	view_lod_remove_superseded_cad_payloads(this->cadBindings,
	    sourceBindingKey, payload->sourceInstanceKey, *payload);
	std::vector<std::string> resultKeys;
	view_lod_result_keys(resultKeys, result);
	for (const std::string &resultKey : resultKeys) {
	    const std::string key =
		view_lod_cad_result_binding_key(sourceBindingKey, resultKey);
	    this->cadBindings[key] = publishedPayload;
	}
    }
    sourcePayloads[occurrenceKey] = publishedPayload;
    if (payload->sourceEntryIndex != UINT32_MAX) {
	std::vector<CadPayload *> &indexed =
	    this->cadSourceEntryBindings[payload->sourceRoutingId];
	const size_t entryIndex = static_cast<size_t>(
	    payload->sourceEntryIndex);
	if (indexed.size() <= entryIndex)
	    indexed.resize(entryIndex + 1, NULL);
	indexed[entryIndex] = payload;

	/* A compact occurrence has one active view presentation.  Direct
	 * resident-progressive cuts live outside cadSourceBindings, so publishing
	 * a payload for the same authenticated slot must explicitly retire that
	 * older binding.  Leaving both resident made a terminal OBB draw while the
	 * hidden source cut continued to consume convergence and render budget. */
	auto residentSource = this->residentCadProgressiveCuts.find(
	    payload->sourceRoutingId);
	if (residentSource != this->residentCadProgressiveCuts.end() &&
	    residentSource->second.populationEpoch ==
		payload->sourcePopulationEpoch) {
	    auto resident = residentSource->second.cuts.find(
		payload->sourceEntryIndex);
	    if (resident != residentSource->second.cuts.end() &&
		bu_strcmp(resident->second.occurrenceKey.getString(),
		    payload->sourceInstanceKey.getString()) == 0) {
		this->removeResidentCadProgressiveMetrics(resident->second);
		residentSource->second.cuts.erase(resident);
		if (residentSource->second.cuts.empty())
		    this->residentCadProgressiveCuts.erase(residentSource);
	    }
	}
    }
    this->addCadPayloadMetrics(payload);
    if (!payload->presentationActive)
	this->cadDisplayMeshBytes = view_lod_saturating_add(
	    this->cadDisplayMeshBytes, payload->estimateBytes());
    const bool retainedAllocationStillCovered =
	retainedAllocationRepair &&
	this->cadPayloadCoveredByActiveAllocation(payload);
    if (retainedAllocationStillCovered) {
	const bool mismatch =
	    !view_lod_cad_payload_realizes_allocated_presentation(payload);
	if (retainedAllocationMismatch != mismatch) {
	    this->cadActiveAllocationMismatchCount = mismatch ?
		view_lod_saturating_add(
		    this->cadActiveAllocationMismatchCount, 1) :
		view_lod_saturating_subtract(
		    this->cadActiveAllocationMismatchCount, 1);
	}
    }
    const bool reusableProgressive = payload->progressiveMesh &&
	payload->progressiveMesh->isValid();
    const bool reusableTerminal =
	payload->resultKind == BOBOL_LOD_RESULT_FULL_DETAIL &&
	payload->preparedCadGeometry;
    if ((reusableProgressive || reusableTerminal) &&
	payload->sourcePath.getLength() > 0) {
	std::unordered_map<std::string, CadPayloadPtr> &sourceAssets =
	    this->cadAssetBindings[sourceBindingKey];
	const std::string assetKey = payload->sourcePath.getString();
	const auto resident = sourceAssets.find(assetKey);
	const int residentRank = resident != sourceAssets.end() &&
	    resident->second ? view_lod_cad_payload_rank(
		*resident->second) : -1;
	const bool richerSameRepresentation =
	    resident != sourceAssets.end() && resident->second &&
	    residentRank == view_lod_cad_payload_rank(*payload) &&
	    resident->second->residentCut <= payload->residentCut;
	if (resident == sourceAssets.end() || !resident->second ||
	    view_lod_cad_payload_rank(*payload) > residentRank ||
	    richerSameRepresentation)
	    sourceAssets[assetKey] = publishedPayload;
    }

    /* Preserve the source-wide lookup for a root result.  Entry results must
     * coexist, so binding them under the root keys would make the last
     * completed occurrence replace every sibling. */
	if (result.request.occurrenceKey.getLength() == 0 &&
	(result.request.objectPath.getLength() == 0 ||
	view_lod_paths_equal(source->path.getValue(),
	    result.request.objectPath))) {
	std::vector<std::string> sourceKeys;
	view_lod_source_keys(sourceKeys, source);
	for (const std::string &key : sourceKeys)
	    this->cadBindings[key] = publishedPayload;
    }

    if (payload->sourceInstanceKey.getLength() > 0)
	this->noteCadOccurrenceChanged(
	    sourceBindingKey, payload->sourceInstanceKey,
	    retainedAllocationStillCovered ? FALSE : TRUE);
    else
	this->noteResidentMeshesChanged("source-wide-result");
    (void)this->adoptSharedCadPresentation(payload);
    return SourceResultDisposition::ACCEPTED;
}

size_t
BObolViewLodState::adoptSharedCadPresentation(const CadPayload *publisher)
{
    if (!publisher || !publisher->progressiveMesh ||
	!publisher->progressiveMesh->isValid() ||
	publisher->cacheKey.getLength() == 0 || publisher->activeCut < 0)
	return 0;

    const auto indexed = this->cadPayloadsByAssetKey.find(
	publisher->cacheKey.getString());
    if (indexed == this->cadPayloadsByAssetKey.end() ||
	indexed->second.size() < 2)
	return 0;

    /* Metrics removal mutates the acceleration index.  Work from a stable
     * pointer snapshot so rehashing cannot invalidate this traversal. */
    const std::vector<CadPayload *> occurrences(
	indexed->second.begin(), indexed->second.end());
    std::unordered_set<std::string> publishedSources;
    publishedSources.insert(publisher->sourceBindingKey.getString());
    size_t adopted = 0;
    size_t incompatibleEpoch = 0;
    size_t unavailablePresentation = 0;
    for (CadPayload *payload : occurrences) {
	if (!payload || payload == publisher)
	    continue;
	if (
	    payload->progressiveMesh != publisher->progressiveMesh ||
	    payload->drawMode != publisher->drawMode ||
	    payload->viewRevision != publisher->viewRevision ||
	    payload->policyRevision != publisher->policyRevision ||
	    payload->activeCut < 0) {
	    incompatibleEpoch++;
	    continue;
	}

	std::shared_ptr<const Obol::PartGeometry> prepared;
	uint64_t preparedRevision = 0;
	std::vector<BObolLodPresentationLayer> layers;
	if (payload->requiredChunks.empty()) {
	    if (!bobol_lod_presentation_geometry_supports_cut(
		    publisher->preparedCadGeometry,
		    payload->drawMode, payload->activeCut)) {
		unavailablePresentation++;
		continue;
	    }
	    prepared = publisher->preparedCadGeometry;
	    preparedRevision = publisher->preparedCadGeometryRevision;
	} else if (!bobol_lod_select_prepared_layers(
		publisher->presentationLayers, payload->requiredChunks,
		payload->progressiveMesh, payload->drawMode,
		payload->activeCut, layers)) {
	    unavailablePresentation++;
	    continue;
	}

	const bool sameLayers = payload->presentationLayers.size() ==
	    layers.size() && std::equal(payload->presentationLayers.begin(),
		payload->presentationLayers.end(), layers.begin(),
		[](const BObolLodPresentationLayer &a,
		   const BObolLodPresentationLayer &b) {
		    return a.geometry == b.geometry &&
			a.geometryRevision == b.geometryRevision &&
			a.activeCut == b.activeCut &&
			bu_strcmp(a.layerKey.getString(),
			    b.layerKey.getString()) == 0;
		});
	const int residentCut = publisher->progressiveMesh->
	    residentCutForChunks(payload->requiredChunks);
	if (residentCut < payload->activeCut)
	    continue;
	const bool samePrepared = payload->preparedCadGeometry == prepared &&
	    payload->preparedCadGeometryRevision == preparedRevision;
	if (sameLayers && samePrepared &&
	    payload->residentCut == residentCut &&
	    payload->presentedChunks == payload->requiredChunks)
	    continue;

	const bool occurrenceBindingChanged =
	    payload->presentedChunks != payload->requiredChunks ||
	    payload->presentationLayers.size() != layers.size() ||
	    static_cast<bool>(payload->preparedCadGeometry) !=
		static_cast<bool>(prepared);
	const bool allocationCovered =
	    this->cadPayloadCoveredByActiveAllocation(payload);
	const bool allocationMismatch = allocationCovered &&
	    !view_lod_cad_payload_realizes_allocated_presentation(payload);
	this->removeCadPayloadMetrics(payload);
	payload->preparedCadGeometry = std::move(prepared);
	payload->preparedCadGeometryRevision = preparedRevision;
	payload->presentationLayers = std::move(layers);
	payload->residentCut = residentCut;
	payload->projectedCutCounts.reset();
	payload->projectedCutCountsViewRevision = 0;
	payload->projectedCutCountsPolicyRevision = 0;
	payload->projectedCutCountsMeshRevision = 0;
	view_lod_update_cad_presented_chunks(payload);
	payload->counts = view_lod_cad_counts_at_cut(
	    payload, payload->activeCut);
	this->addCadPayloadMetrics(payload);
	if (allocationCovered &&
	    this->cadPayloadCoveredByActiveAllocation(payload)) {
	    const bool mismatch =
		!view_lod_cad_payload_realizes_allocated_presentation(payload);
	    if (allocationMismatch != mismatch) {
		this->cadActiveAllocationMismatchCount = mismatch ?
		    view_lod_saturating_add(
			this->cadActiveAllocationMismatchCount, 1) :
		    view_lod_saturating_subtract(
			this->cadActiveAllocationMismatchCount, 1);
	    }
	}

	/* A previously unprepared occurrence needs its own instance update.  For
	 * an existing binding, one changed occurrence per source replaces the
	 * shared immutable part geometry used by every sibling instance. */
	const std::string sourceKey = payload->sourceBindingKey.getString();
	if (occurrenceBindingChanged ||
	    publishedSources.insert(sourceKey).second)
	    this->noteCadOccurrenceChanged(
		sourceKey, payload->sourceInstanceKey, FALSE);
	adopted++;
    }
    const char *traceFilter = getenv("BOBOL_LOD_TRACE_OBJECT");
    if (traceFilter && traceFilter[0] &&
	(strstr(publisher->sourceName.getString(), traceFilter) ||
	 strstr(publisher->sourcePath.getString(), traceFilter)))
	bu_log("BObol shared presentation object=%s candidates=%zu "
	       "adopted=%zu epoch_mismatch=%zu unavailable=%zu "
	       "layers=%zu chunks=%zu cut=%d\n",
	       publisher->sourceName.getString(), occurrences.size(), adopted,
	       incompatibleEpoch, unavailablePresentation,
	       publisher->presentationLayers.size(),
	       publisher->requiredChunks.size(), publisher->activeCut);
    return adopted;
}


// Local Variables:
// tab-width: 8
// mode: C++
// c-basic-offset: 4
// indent-tabs-mode: t
// c-file-style: "stroustrup"
// End:
// ex: shiftwidth=4 tabstop=8
