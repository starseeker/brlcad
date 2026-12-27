/*          V I E W _ S T O R E _ F E A T U R E . C P P           
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 */

#include "common.h"
#include "view_store_private.h"
#include <Inventor/tools/SbModernUtils.h>


static SoNode *store_rebuild_node_for_feature(
    const BObolFeatureStoreRecord &rec);

static bool
store_feature_overlay_less(const BObolFeatureStoreRecord *a,
	const BObolFeatureStoreRecord *b)
{
    if (a->overlay.order != b->overlay.order)
	return static_cast<int>(a->overlay.order) <
	    static_cast<int>(b->overlay.order);
    if (a->overlay.sortOrder != b->overlay.sortOrder)
	return a->overlay.sortOrder < b->overlay.sortOrder;
    return a->id < b->id;
}

static void
store_append_unique_node(std::vector<SoNode *> &nodes, SoNode *node)
{
    if (node && std::find(nodes.begin(), nodes.end(), node) == nodes.end())
	nodes.push_back(node);
}

static SoGroup *
store_feature_attachment_root(BObolViewController *controller,
	const BObolFeatureStoreRecord *rec)
{
    if (!controller)
	return NULL;

    /* Screen overlays belong outside the CAD render batch.  Besides giving
     * them deterministic last-pass ordering, this keeps retained HUD nodes
     * visible when a compact CAD batch bypasses ordinary source traversal. */
    if (rec && rec->overlay.isOverlay &&
	(rec->overlay.role == BObolOverlayRole::Screen ||
	 rec->overlay.order == BObolOverlayOrder::Screen))
	return controller->getFramebufferOverlayRoot();

    return store_controller_root_group(controller);
}

static void
store_feature_release_node(BObolFeatureStoreRecord *rec)
{
    if (!rec || !rec->node)
	return;

    store_detach_node(rec->attachmentRoot, rec->node);
    rec->node->unref();
    rec->node = NULL;
    rec->attachmentRoot = NULL;
}

/* Rebuilt typed features are immutable presentation values.  Compare their
 * field trees before replacing the retained node so periodic HUD/faceplate
 * synchronization is idempotent.  Group children are not Coin fields and
 * therefore need an explicit recursive comparison.  Custom nodes are opaque
 * plugin-owned objects and are compared by identity only below. */
static const SoNode *
store_feature_first_node_of_type(const SoNode *node, SoType type)
{
    if (!node)
	return NULL;
    if (node->isOfType(type))
	return node;

    const SoChildList *children = node->getChildren();
    if (!children)
	return NULL;
    for (int i = 0; i < children->getLength(); i++) {
	const SoNode *found = store_feature_first_node_of_type(
	    (*children)[i], type);
	if (found)
	    return found;
    }
    return NULL;
}

static SbBool
store_feature_nodes_equal(const SoNode *a, const SoNode *b)
{
    if (a == b)
	return TRUE;
    if (!a || !b || a->getTypeId() != b->getTypeId())
	return FALSE;

    /* Feature-store HUD kits wrap exactly one SoBRLVListShape.  The kit owns
     * renderer-maintained viewport/camera state, so comparing its fields (or
     * its complete nodekit child graph) makes identical line geometry look
     * different after the first render or any widget resize.  Compare the
     * wrapped immutable feature instead and ignore runtime projection state. */
    if (a->isOfType(SoHUDKit::getClassTypeId())) {
	return store_feature_nodes_equal(
	    store_feature_first_node_of_type(a,
		SoBRLVListShape::getClassTypeId()),
	    store_feature_first_node_of_type(b,
		SoBRLVListShape::getClassTypeId()));
    }
    if (!a->fieldsAreEqual(b))
	return FALSE;

    const SbBool aGroup = a->isOfType(SoGroup::getClassTypeId());
    const SbBool bGroup = b->isOfType(SoGroup::getClassTypeId());
    if (aGroup != bGroup)
	return FALSE;
    if (!aGroup)
	return TRUE;

    const SoGroup *ga = static_cast<const SoGroup *>(a);
    const SoGroup *gb = static_cast<const SoGroup *>(b);

    /* These BRL-CAD adapters expose the complete semantic value in fields and
     * rebuild renderer/helper children from those fields.  Comparing those
     * implementation children would make an identical HUD/grid/ADC publish
     * look different merely because nodekit internals have fresh identities. */
    if (a->isOfType(SoBRLHUDLabelOverlay::getClassTypeId()))
	return TRUE;
    if (ga->getNumChildren() != gb->getNumChildren())
	return FALSE;
    for (int i = 0; i < ga->getNumChildren(); i++) {
	if (!store_feature_nodes_equal(ga->getChild(i), gb->getChild(i)))
	    return FALSE;
    }
    return TRUE;
}

static bool
store_feature_styles_equal(const BObolFeatureStyle &a,
	const BObolFeatureStyle &b)
{
    return a.hasVisible == b.hasVisible && a.visible == b.visible &&
	a.hasSelectable == b.hasSelectable &&
	a.selectable == b.selectable && a.hasColor == b.hasColor &&
	a.color == b.color && a.hasLineWidth == b.hasLineWidth &&
	a.lineWidth == b.lineWidth && a.hasLineStyle == b.hasLineStyle &&
	a.lineStyle == b.lineStyle &&
	a.hasTransparency == b.hasTransparency &&
	std::memcmp(&a.transparency, &b.transparency,
	    sizeof(a.transparency)) == 0 && a.hasArrow == b.hasArrow &&
	a.arrow == b.arrow && a.hasArrowTip == b.hasArrowTip &&
	std::memcmp(&a.arrowTipLength, &b.arrowTipLength,
	    sizeof(a.arrowTipLength)) == 0 &&
	std::memcmp(&a.arrowTipWidth, &b.arrowTipWidth,
	    sizeof(a.arrowTipWidth)) == 0 && a.hud == b.hud;
}

static bool
store_feature_owners_equal(const BObolFeatureOwner &a,
	const BObolFeatureOwner &b)
{
    return a.ownerToken == b.ownerToken && a.ownerId == b.ownerId &&
	a.ownerRole == b.ownerRole && a.generation == b.generation &&
	a.resultCallback == b.resultCallback &&
	a.callbackUserData == b.callbackUserData;
}

static bool
store_feature_overlays_equal(const BObolOverlayInfo &a,
	const BObolOverlayInfo &b)
{
    return a.isOverlay == b.isOverlay && a.ownerToken == b.ownerToken &&
	a.role == b.role && a.overlayClass == b.overlayClass &&
	a.lifecycle == b.lifecycle && a.order == b.order &&
	a.sortOrder == b.sortOrder && a.sourcePath == b.sourcePath;
}

static bool
store_feature_publications_equal(const BObolFeatureStoreRecord &current,
	const BObolFeatureStoreRecord &candidate, const SoNode *node)
{
    return current.kind == candidate.kind &&
	current.scope == candidate.scope &&
	store_feature_styles_equal(current.style, candidate.style) &&
	store_feature_owners_equal(current.owner, candidate.owner) &&
	store_feature_overlays_equal(current.overlay, candidate.overlay) &&
	current.metadata.empty() && current.primitiveMetadata.empty() &&
	current.selectedPrimitives == candidate.selectedPrimitives &&
	current.highlightedPrimitives == candidate.highlightedPrimitives &&
	!current.compactEdit &&
	current.identity == candidate.identity &&
	current.editIntentId == candidate.editIntentId &&
	current.editIntentRole == candidate.editIntentRole &&
	current.sourceRevision == candidate.sourceRevision &&
	current.inputsRevision == candidate.inputsRevision &&
	(candidate.kind == BObolFeatureKind::CustomNode ?
	 current.node == node : store_feature_nodes_equal(current.node, node));
}

static bool
store_custom_node_primitives_equal(const BObolFeaturePublication &entry)
{
    if (!entry.customNode || !entry.customNode->isOfType(
	    SoBRLMeshShape::getClassTypeId()))
	return entry.selectedPrimitives.empty() &&
	    entry.highlightedPrimitives.empty();

    const SoBRLMeshShape *mesh =
	static_cast<const SoBRLMeshShape *>(entry.customNode);
    if (mesh->selectedPrimitive.getNum() !=
	    static_cast<int>(entry.selectedPrimitives.size()) ||
	mesh->highlightedPrimitive.getNum() !=
	    static_cast<int>(entry.highlightedPrimitives.size()))
	return false;
    for (int i = 0; i < mesh->selectedPrimitive.getNum(); ++i)
	if (mesh->selectedPrimitive[i] !=
	    entry.selectedPrimitives[static_cast<size_t>(i)])
	    return false;
    for (int i = 0; i < mesh->highlightedPrimitive.getNum(); ++i)
	if (mesh->highlightedPrimitive[i] !=
	    entry.highlightedPrimitives[static_cast<size_t>(i)])
	    return false;
    return true;
}

static void
store_primitive_metadata_for_record(const BObolFeatureStoreRecord *rec,
				    int32_t primitiveIndex,
				    std::vector<BObolFeatureMetadata> &metadataOut)
{
    metadataOut.clear();
    if (!rec || primitiveIndex < 0)
	return;

    for (std::vector<BObolFeaturePrimitiveMetadata>::const_iterator it =
	     rec->primitiveMetadata.begin();
	 it != rec->primitiveMetadata.end(); ++it) {
	if (it->primitiveIndex != primitiveIndex)
	    continue;
	metadataOut = it->metadata;
	return;
    }
}

struct BObolFeatureStore::Impl {
    BObolViewController *controller;
    uint64_t referenceGeneration;
    uint64_t presentationRevision;
    uint64_t nextId;
    std::map<uint64_t, BObolFeatureStoreRecord *> records;
    std::map<std::string, uint64_t> names;
    std::map<std::string, uint64_t> ownerGenerations;

    Impl(void) : controller(NULL),
	referenceGeneration(store_reference_generation_next()),
	presentationRevision(0), nextId(1),
	records(), names(), ownerGenerations()
    {
    }

    ~Impl(void)
    {
	clear();
    }

    void clear(void)
    {
	for (std::map<uint64_t, BObolFeatureStoreRecord *>::iterator it =
		 records.begin(); it != records.end(); ++it) {
	    if (it->second) {
		notify(it->second, BObolCommandResultStatus::Removed, "clear");
		store_feature_release_node(it->second);
		delete it->second;
	    }
	}
	records.clear();
	names.clear();
	ownerGenerations.clear();
    }

    BObolFeatureStoreRecord *record(BObolFeatureHandle handle) const
    {
	std::map<uint64_t, BObolFeatureStoreRecord *>::const_iterator it =
	    records.find(handle.id);
	if (it == records.end() || !it->second)
	    return NULL;
	return it->second;
    }

    BObolFeatureStoreRecord *recordByName(
	const SbString &name,
	unsigned int scopeMask,
	const BObolFeatureOwner *owner = NULL) const
    {
	const std::string cleanName = store_string(name);
	if (cleanName.empty())
	    return NULL;

	for (std::map<uint64_t, BObolFeatureStoreRecord *>::const_iterator it =
		 records.begin(); it != records.end(); ++it) {
	    BObolFeatureStoreRecord *rec = it->second;
	    if (!rec)
		continue;
	    if (store_string(rec->name) != cleanName)
		continue;
	    if (!(store_scope_bit(rec->scope) & scopeMask))
		continue;
	    if (owner && !store_owner_matches(rec->owner, owner))
		continue;
	    return rec;
	}
	return NULL;
    }

    BObolFeatureStoreRecord *recordByKey(const SbString &name,
	BObolFeatureScope scope, const BObolFeatureOwner *owner) const
    {
	const std::string key = store_key(scope, name, owner);
	std::map<std::string, uint64_t>::const_iterator nit = names.find(key);
	if (nit == names.end())
	    return NULL;
	std::map<uint64_t, BObolFeatureStoreRecord *>::const_iterator rit =
	    records.find(nit->second);
	return rit == records.end() ? NULL : rit->second;
    }

    static void configureUpsert(BObolFeatureStoreRecord &rec,
	BObolFeatureKind kind, const BObolFeatureStyle *style,
	const BObolFeatureOwner *owner)
    {
	rec.kind = kind;
	rec.metadata.clear();
	rec.primitiveMetadata.clear();
	rec.selectedPrimitives.clear();
	rec.highlightedPrimitives.clear();
	rec.compactEdit = FALSE;
	rec.compactSummary = BObolCompactInstanceSummary();
	if (style)
	    rec.style = *style;
	if (owner)
	    rec.owner = *owner;
    }

    std::unique_ptr<BObolFeatureStoreRecord> prepareExistingUpsert(
	const SbString &name, BObolFeatureScope scope, BObolFeatureKind kind,
	const BObolFeatureStyle *style, const BObolFeatureOwner *owner) const
    {
	BObolFeatureStoreRecord *current = recordByKey(name, scope, owner);
	if (!current)
	    return std::unique_ptr<BObolFeatureStoreRecord>();
	auto candidate = std::make_unique<BObolFeatureStoreRecord>(*current);
	store_revision_advance(candidate->revision);
	configureUpsert(*candidate, kind, style, owner);
	return candidate;
    }

    BObolFeatureHandle handle(const BObolFeatureStoreRecord *rec) const
    {
	return rec ? BObolFeatureHandle(rec->id, rec->revision) :
	       BObolFeatureHandle();
    }

    struct FeaturePlacement {
	BObolFeatureStoreRecord *record;
	SoNode *node;
	SoGroup *root;
    };

    std::vector<FeaturePlacement> candidateFeaturePlacements(
	BObolFeatureStoreRecord &candidate)
    {
	std::vector<FeaturePlacement> placements;
	placements.reserve(records.size() + 1);
	bool replacedExisting = false;
	for (const auto &entry : records) {
	    const bool replace = entry.first == candidate.id;
	    BObolFeatureStoreRecord *rec = replace ? &candidate : entry.second;
	    replacedExisting = replacedExisting || replace;
	    if (rec && rec->node)
		placements.push_back({rec, rec->node, rec->attachmentRoot});
	}
	if (!replacedExisting && candidate.node)
	    placements.push_back({&candidate, candidate.node,
		candidate.attachmentRoot});
	return placements;
    }

    std::vector<FeaturePlacement> controllerFeaturePlacements(
	BObolViewController *nextController)
    {
	std::vector<FeaturePlacement> placements;
	placements.reserve(records.size());
	for (const auto &entry : records) {
	    BObolFeatureStoreRecord *rec = entry.second;
	    if (rec && rec->node) {
		placements.push_back({rec, rec->node,
		    store_feature_attachment_root(nextController, rec)});
	    }
	}
	return placements;
    }

    static bool rootOrderChanged(SoGroup *root,
	const std::vector<SoNode *> &next)
    {
	if (next.size() != static_cast<size_t>(root->getNumChildren()))
	    return true;
	for (size_t i = 0; i < next.size(); ++i)
	    if (root->getChild(static_cast<int>(i)) != next[i])
		return true;
	return false;
    }

    static void notifyRootReplacements(
	std::vector<std::unique_ptr<SoChildList::Replacement>> &replacements,
	std::exception_ptr &failure)
    {
	for (auto &replacement : replacements) {
	    try {
		replacement->notify();
	    } catch (...) {
		if (!failure)
		    failure = std::current_exception();
	    }
	}
    }

    struct PreparedFeaturePresentation {
	BObolViewController *controller = NULL;
	std::optional<BObolPreparedRenderRequest> request;
    };

    static void prepareControllerPresentation(BObolViewController *target,
	const char *reason, PreparedFeaturePresentation &publication)
    {
	if (!target)
	    return;
	publication.controller = target;
	publication.request.emplace(target->prepareRenderRequest(reason,
	    BObolViewController::RenderRequestIntent::PRESENTATION));
    }

    static void commitControllerPresentation(
	PreparedFeaturePresentation &publication)
    {
	if (publication.request)
	    publication.controller->commitRenderRequest(*publication.request);
    }

    static void notifyControllerPresentation(
	const PreparedFeaturePresentation &publication,
	std::exception_ptr &failure)
    {
	if (!publication.request)
	    return;
	try {
	    publication.controller->notifyRenderRequest(*publication.request);
	} catch (...) {
	    if (!failure)
		failure = std::current_exception();
	}
    }

    void prepareFeaturePresentation(SbBool changed,
	PreparedFeaturePresentation &publication,
	const char *reason = store_feature_publication_reason) const
    {
	if (!changed)
	    return;
	prepareControllerPresentation(controller,
	    reason ? reason : store_feature_publication_reason, publication);
    }

    void commitFeaturePresentation(SbBool changed,
	PreparedFeaturePresentation &publication)
    {
	if (!changed)
	    return;
	store_revision_advance(presentationRevision);
	commitControllerPresentation(publication);
    }

    void notifyFeaturePresentation(
	const PreparedFeaturePresentation &publication,
	std::exception_ptr &failure) const
    {
	notifyControllerPresentation(publication, failure);
    }

    std::vector<SoNode *> featureRootOrder(SoGroup *root,
	const std::vector<FeaturePlacement> &placements,
	SoNode *replacedNode = NULL, SoNode *replacementNode = NULL) const
    {
	std::unordered_set<SoNode *> desiredNodes;
	desiredNodes.reserve(placements.size());
	for (const FeaturePlacement &placement : placements)
	    if (placement.node && placement.root == root)
		desiredNodes.insert(placement.node);

	std::unordered_set<SoNode *> managedNodes;
	managedNodes.reserve(records.size());
	for (const auto &entry : records) {
	    const BObolFeatureStoreRecord *rec = entry.second;
	    if (rec && rec->node && rec->attachmentRoot == root)
		managedNodes.insert(rec->node);
	}

	/* Preserve every unrelated child in place. A replacement keeps its old
	 * position when the record held the node's last attachment. */
	std::vector<SoNode *> next;
	next.reserve(static_cast<size_t>(root->getNumChildren()) +
	    placements.size());
	int replacedIndex = -1;
	for (int i = 0; i < root->getNumChildren(); ++i) {
	    SoNode *child = root->getChild(i);
	    if (managedNodes.count(child) && !desiredNodes.count(child)) {
		if (child == replacedNode)
		    replacedIndex = static_cast<int>(next.size());
		continue;
	    }
	    next.push_back(child);
	}

	if (replacementNode && desiredNodes.count(replacementNode) &&
	    std::find(next.begin(), next.end(), replacementNode) == next.end() &&
	    replacedIndex >= 0)
	    next.insert(next.begin() + replacedIndex, replacementNode);
	for (const FeaturePlacement &placement : placements)
	    if (placement.root == root)
		store_append_unique_node(next, placement.node);

	/* Overlay order is part of presentation. Shared custom-node records retain
	 * one occurrence, and unrelated root children keep their relative order. */
	std::vector<BObolFeatureStoreRecord *> overlays;
	overlays.reserve(placements.size());
	for (const FeaturePlacement &placement : placements)
	    if (placement.node && placement.root == root &&
		placement.record->overlay.isOverlay)
		overlays.push_back(placement.record);
	std::sort(overlays.begin(), overlays.end(), store_feature_overlay_less);
	std::vector<SoNode *> overlayNodes;
	overlayNodes.reserve(overlays.size());
	for (const BObolFeatureStoreRecord *rec : overlays)
	    store_append_unique_node(overlayNodes, rec->node);
	if (!overlayNodes.empty()) {
	    next.erase(std::remove_if(next.begin(), next.end(),
		[&overlayNodes](SoNode *node) {
		    return std::find(overlayNodes.begin(), overlayNodes.end(), node) !=
			overlayNodes.end();
		}), next.end());
	    next.insert(next.end(), overlayNodes.begin(), overlayNodes.end());
	}
	return next;
    }

    void reorderOverlayNodes(SoGroup *root)
    {
	if (!root)
	    return;

	const std::vector<FeaturePlacement> placements =
	    controllerFeaturePlacements(controller);
	const std::vector<SoNode *> next = featureRootOrder(root, placements);
	if (!rootOrderChanged(root, next))
	    return;

	auto replacement = root->getChildren()->prepareReplacement(next);
	replacement->commit();
	replacement->notify();
    }

    void migrateController(BObolViewController *nextController)
    {
	BObolViewController *previousController = controller;
	if (previousController == nextController)
	    return;

	std::vector<FeaturePlacement> placements =
	    controllerFeaturePlacements(nextController);
	std::vector<SoGroup *> roots;
	roots.reserve(placements.size() + placements.size());
	auto appendRoot = [&roots](SoGroup *root) {
	    if (root && std::find(roots.begin(), roots.end(), root) == roots.end())
		roots.push_back(root);
	};
	for (const auto &entry : records) {
	    const BObolFeatureStoreRecord *rec = entry.second;
	    if (rec && rec->node)
		appendRoot(rec->attachmentRoot);
	}
	for (const FeaturePlacement &placement : placements)
	    appendRoot(placement.root);

	std::vector<std::unique_ptr<SoChildList::Replacement>> replacements;
	replacements.reserve(roots.size());
	for (SoGroup *root : roots) {
	    std::vector<SoNode *> next = featureRootOrder(root, placements);
	    if (rootOrderChanged(root, next))
		replacements.push_back(root->getChildren()->prepareReplacement(next));
	}
	PreparedFeaturePresentation detachPresentation;
	PreparedFeaturePresentation attachPresentation;
	if (!roots.empty()) {
	    prepareControllerPresentation(previousController,
		store_feature_controller_detach_reason, detachPresentation);
	    prepareControllerPresentation(nextController,
		store_feature_controller_attach_reason, attachPresentation);
	}

	for (auto &replacement : replacements)
	    replacement->commit();
	controller = nextController;
	for (FeaturePlacement &placement : placements)
	    placement.record->attachmentRoot = placement.root;
	if (roots.empty())
	    return;
	store_revision_advance(presentationRevision);
	commitControllerPresentation(detachPresentation);
	commitControllerPresentation(attachPresentation);

	std::exception_ptr failure;
	notifyRootReplacements(replacements, failure);
	notifyControllerPresentation(detachPresentation, failure);
	notifyControllerPresentation(attachPresentation, failure);
	if (failure)
	    std::rethrow_exception(failure);
    }

    SbBool publishExistingRecord(
	std::unique_ptr<BObolFeatureStoreRecord> candidate, SoNode *node,
	SbBool rollbackUnchangedPublish = FALSE)
    {
	if (!candidate)
	    return FALSE;
	std::map<uint64_t, BObolFeatureStoreRecord *>::iterator currentEntry =
	    records.find(candidate->id);
	if (currentEntry == records.end() || !currentEntry->second)
	    return FALSE;
	BObolFeatureStoreRecord *current = currentEntry->second;
	SoNode *currentNode = current->node;
	SoGroup *currentRoot = current->attachmentRoot;
	SoGroup *desiredRoot = store_feature_attachment_root(controller,
	    candidate.get());
	bool retainedCandidateNode = node && node != currentNode;
	if (retainedCandidateNode)
	    node->ref();
	try {
	    if (candidate->kind != BObolFeatureKind::CustomNode && currentNode &&
		node && currentRoot == desiredRoot &&
		store_feature_nodes_equal(currentNode, node)) {
		node->unref();
		retainedCandidateNode = false;
		node = currentNode;
		if (rollbackUnchangedPublish && candidate->revision > 1)
		    candidate->revision--;
	    }
	    candidate->node = node;
	    candidate->attachmentRoot = node ? desiredRoot : NULL;
	    const std::vector<FeaturePlacement> placements =
		candidateFeaturePlacements(*candidate);

	    std::vector<SoGroup *> roots;
	    if (currentRoot)
		roots.push_back(currentRoot);
	    if (desiredRoot && std::find(roots.begin(), roots.end(), desiredRoot) ==
		    roots.end())
		roots.push_back(desiredRoot);
	    std::vector<std::unique_ptr<SoChildList::Replacement>> replacements;
	    replacements.reserve(roots.size());
	    for (SoGroup *root : roots) {
		std::vector<SoNode *> next = featureRootOrder(root, placements,
		    currentNode, node);
		if (rootOrderChanged(root, next))
		    replacements.push_back(
			root->getChildren()->prepareReplacement(next));
	    }
	    const SbBool presentationChanged = node != currentNode ||
		desiredRoot != currentRoot || !replacements.empty();
	    PreparedFeaturePresentation presentation;
	    prepareFeaturePresentation(presentationChanged, presentation);

	    for (auto &replacement : replacements)
		replacement->commit();
	    BObolFeatureStoreRecord *installed = candidate.release();
	    currentEntry->second = installed;
	    if (currentNode && currentNode != node)
		currentNode->unref();
	    delete current;
	    commitFeaturePresentation(presentationChanged, presentation);

	    std::exception_ptr failure;
	    notifyRootReplacements(replacements, failure);
	    notifyFeaturePresentation(presentation, failure);
	    if (failure)
		std::rethrow_exception(failure);
	    return presentationChanged;
	} catch (...) {
	    if (candidate && retainedCandidateNode)
		node->unref();
	    throw;
	}
    }

    struct RecordPublication {
	BObolFeatureStoreRecord *record;
	SbBool nodeChanged;

	RecordPublication(BObolFeatureStoreRecord *published = NULL,
	    SbBool changed = FALSE) : record(published), nodeChanged(changed)
	{
	}
    };

    RecordPublication publishNewRecord(
	std::unique_ptr<BObolFeatureStoreRecord> candidate, SoNode *node,
	const std::string &key, uint64_t followingId)
    {
	if (!candidate)
	    return RecordPublication();
	const uint64_t id = candidate->id;
	const bool retainedNode = node != NULL;
	if (retainedNode)
	    node->ref();
	try {
	    SoGroup *desiredRoot = store_feature_attachment_root(controller,
		candidate.get());
	    candidate->node = node;
	    candidate->attachmentRoot = node ? desiredRoot : NULL;
	    const std::vector<FeaturePlacement> placements =
		candidateFeaturePlacements(*candidate);

	    std::unique_ptr<SoChildList::Replacement> rootReplacement;
	    if (desiredRoot && node) {
		const std::vector<SoNode *> next = featureRootOrder(desiredRoot,
		    placements);
		if (rootOrderChanged(desiredRoot, next))
		    rootReplacement =
			desiredRoot->getChildren()->prepareReplacement(next);
	    }

	    std::map<uint64_t, BObolFeatureStoreRecord *> preparedRecords;
	    const auto preparedRecord = preparedRecords.emplace(id,
		candidate.get());
	    auto recordEntry = preparedRecords.extract(preparedRecord.first);
	    std::map<std::string, uint64_t> preparedNames;
	    const auto preparedName = preparedNames.emplace(key, id);
	    auto nameEntry = preparedNames.extract(preparedName.first);

	    const SbBool presentationChanged = node ? TRUE : FALSE;
	    PreparedFeaturePresentation presentation;
	    prepareFeaturePresentation(presentationChanged, presentation);

	    records.insert(std::move(recordEntry));
	    names.insert(std::move(nameEntry));
	    if (rootReplacement)
		rootReplacement->commit();
	    nextId = followingId;
	    candidate.release();
	    commitFeaturePresentation(presentationChanged, presentation);

	    std::exception_ptr failure;
	    if (rootReplacement) {
		try {
		    rootReplacement->notify();
		} catch (...) {
		    failure = std::current_exception();
		}
	    }
	    notifyFeaturePresentation(presentation, failure);
	    if (failure)
		std::rethrow_exception(failure);
	    return RecordPublication(record(BObolFeatureHandle(id, 0)),
		presentationChanged);
	} catch (...) {
	    if (candidate && retainedNode)
		node->unref();
	    throw;
	}
    }

    template <typename Configure, typename BuildNode>
    RecordPublication publishExistingEdit(BObolFeatureStoreRecord *current,
	Configure configure, BuildNode buildNode,
	SbBool rollbackUnchangedPublish = FALSE)
    {
	if (!current)
	    return RecordPublication();
	auto candidate = std::make_unique<BObolFeatureStoreRecord>(*current);
	configure(*candidate);
	SoNode *node = buildNode(*candidate);
	const uint64_t id = candidate->id;
	const SbBool changed = publishExistingRecord(std::move(candidate), node,
	    rollbackUnchangedPublish);
	return RecordPublication(record(BObolFeatureHandle(id, 0)), changed);
    }

    struct PreparedFeatureResult {
	BObolFeatureOwner owner;
	BObolCommandResult result;
	bool active = false;

	void notify(std::exception_ptr &failure) const
	{
	    if (!active)
		return;
	    try {
		owner.resultCallback(result, owner.callbackUserData);
	    } catch (...) {
		if (!failure)
		    failure = std::current_exception();
	    }
	}
    };

    PreparedFeatureResult prepareFeatureResult(
	const BObolFeatureStoreRecord &candidate,
	BObolCommandResultStatus status, const char *command) const
    {
	PreparedFeatureResult notification;
	if (!candidate.owner.resultCallback)
	    return notification;
	notification.owner = candidate.owner;
	notification.result.status = status;
	notification.result.feature = handle(&candidate);
	notification.result.command = command ? command : "";
	notification.active = true;
	return notification;
    }

    struct PreparedFeatureChange {
	std::string key;
	BObolFeatureStoreRecord *current = NULL;
	std::unique_ptr<BObolFeatureStoreRecord> candidate;
	SoNode *node = NULL;
	bool retainedNode = false;
	bool remove = false;
	bool changed = false;
	std::map<uint64_t, BObolFeatureStoreRecord *>::node_type recordEntry;
	std::map<std::string, uint64_t>::node_type nameEntry;
    };

    struct PreparedFeaturePublication {
	explicit PreparedFeaturePublication(Impl &target) :
	    store(target), followingId(target.nextId)
	{
	}

	~PreparedFeaturePublication()
	{
	    if (committed)
		return;
	    for (PreparedFeatureChange &change : changes) {
		if (change.retainedNode && change.node)
		    change.node->unref();
	    }
	}

	Impl &store;
	std::vector<PreparedFeatureChange> changes;
	std::vector<PreparedFeatureResult> notifications;
	std::vector<std::unique_ptr<SoChildList::Replacement>> replacements;
	PreparedFeaturePresentation presentation;
	uint64_t followingId;
	bool clearOwnerGenerations = false;
	bool changed = false;
	bool committed = false;
    };

    template <typename Configure>
    SbBool publishExistingDataEdit(BObolFeatureStoreRecord *current,
	Configure configure, const char *command)
    {
	if (!current)
	    return FALSE;
	std::map<uint64_t, BObolFeatureStoreRecord *>::iterator currentEntry =
	    records.find(current->id);
	if (currentEntry == records.end() || currentEntry->second != current)
	    return FALSE;

	auto candidate = std::make_unique<BObolFeatureStoreRecord>(*current);
	configure(*candidate);
	const PreparedFeatureResult notification = prepareFeatureResult(*candidate,
	    BObolCommandResultStatus::Updated, command);
	BObolFeatureStoreRecord *installed = candidate.release();
	currentEntry->second = installed;
	delete current;
	std::exception_ptr failure;
	notification.notify(failure);
	if (failure)
	    std::rethrow_exception(failure);
	return TRUE;
    }

    using FeatureFieldValue = std::pair<SoMField *, const SoMField *>;

    SbBool publishExistingFieldEdit(
	std::unique_ptr<BObolFeatureStoreRecord> candidate,
	const std::vector<FeatureFieldValue> &fields,
	SoSFUInt32 &sourceId, const char *reason, const char *command)
    {
	if (!candidate || !candidate->node)
	    return FALSE;
	std::map<uint64_t, BObolFeatureStoreRecord *>::iterator currentEntry =
	    records.find(candidate->id);
	if (currentEntry == records.end() || !currentEntry->second)
	    return FALSE;
	BObolFeatureStoreRecord *current = currentEntry->second;
	if (current->node != candidate->node)
	    return FALSE;

	std::vector<std::unique_ptr<SoMField::ValueReplacement>> replacements;
	replacements.reserve(fields.size());
	for (const FeatureFieldValue &field : fields) {
	    if (!field.first || !field.second)
		return FALSE;
	    std::unique_ptr<SoMField::ValueReplacement> replacement =
		field.first->prepareValueReplacement(*field.second);
	    if (replacement)
		replacements.push_back(std::move(replacement));
	}

	PreparedFeaturePresentation presentation;
	prepareFeaturePresentation(TRUE, presentation, reason);
	const PreparedFeatureResult notification = prepareFeatureResult(*candidate,
	    BObolCommandResultStatus::Updated, command);
	const SbBool sourceNotifications = sourceId.enableNotify(FALSE);
	SoNode *node = candidate->node;
	node->ref();

	BObolFeatureStoreRecord *installed = candidate.release();
	currentEntry->second = installed;
	for (auto &replacement : replacements)
	    replacement->commit();
	sourceId = static_cast<uint32_t>(installed->revision);
	commitFeaturePresentation(TRUE, presentation);
	delete current;
	sourceId.enableNotify(sourceNotifications);

	std::exception_ptr failure;
	for (auto &replacement : replacements) {
	    try {
		replacement->notify();
	    } catch (...) {
		if (!failure)
		    failure = std::current_exception();
	    }
	}
	if (sourceNotifications) {
	    try {
		sourceId.touch();
	    } catch (...) {
		if (!failure)
		    failure = std::current_exception();
	    }
	}
	notifyFeaturePresentation(presentation, failure);
	notification.notify(failure);
	node->unref();
	if (failure)
	    std::rethrow_exception(failure);
	return TRUE;
    }

    template <typename Configure, typename BuildNode>
    RecordPublication publishUpsert(const SbString &name,
	BObolFeatureScope scope, BObolFeatureKind kind,
	const BObolFeatureStyle *style, const BObolFeatureOwner *owner,
	Configure configure, BuildNode buildNode,
	SbBool rollbackUnchangedPublish = FALSE)
    {
	std::unique_ptr<BObolFeatureStoreRecord> candidate =
	    prepareExistingUpsert(name, scope, kind, style, owner);
	if (candidate) {
	    configure(*candidate);
	    SoNode *node = buildNode(*candidate);
	    const uint64_t id = candidate->id;
	    const SbBool changed = publishExistingRecord(std::move(candidate),
		node, rollbackUnchangedPublish);
	    return RecordPublication(record(BObolFeatureHandle(id, 0)), changed);
	}

	if (store_string(name).empty())
	    return RecordPublication();
	const std::string key = store_key(scope, name, owner);
	uint64_t followingId = nextId;
	auto inserted = std::make_unique<BObolFeatureStoreRecord>();
	inserted->id = bobol_nonzero_identity_take(followingId);
	inserted->revision = 1;
	inserted->name = name;
	inserted->scope = scope;
	configureUpsert(*inserted, kind, style, owner);
	configure(*inserted);
	SoNode *node = buildNode(*inserted);
	return publishNewRecord(std::move(inserted), node, key, followingId);
    }

    BObolFeatureHandle publishCustomNode(const SbString &name,
	BObolFeatureScope scope, SoNode *node,
	const BObolFeatureStyle *style, const BObolFeatureOwner *owner,
	const BObolOverlayInfo *overlay)
    {
	if (!node)
	    return BObolFeatureHandle();

	BObolFeatureStoreRecord *current = recordByKey(name, scope, owner);
	BObolFeaturePublication entry;
	entry.name = name;
	entry.kind = BObolFeatureKind::CustomNode;
	entry.scope = scope;
	entry.customNode = node;
	if (node->isOfType(SoBRLMeshShape::getClassTypeId())) {
	    const SoBRLMeshShape *mesh =
		static_cast<const SoBRLMeshShape *>(node);
	    entry.selectedPrimitives.reserve(
		static_cast<size_t>(mesh->selectedPrimitive.getNum()));
	    for (int i = 0; i < mesh->selectedPrimitive.getNum(); ++i)
		entry.selectedPrimitives.push_back(mesh->selectedPrimitive[i]);
	    entry.highlightedPrimitives.reserve(
		static_cast<size_t>(mesh->highlightedPrimitive.getNum()));
	    for (int i = 0; i < mesh->highlightedPrimitive.getNum(); ++i)
		entry.highlightedPrimitives.push_back(
		    mesh->highlightedPrimitive[i]);
	}
	if (current) {
	    entry.style = current->style;
	    entry.owner = current->owner;
	    entry.overlay = current->overlay;
	}
	if (style)
	    entry.style = *style;
	if (owner)
	    entry.owner = *owner;
	if (overlay)
	    entry.overlay = *overlay;

	std::vector<BObolFeaturePublication> publication;
	publication.reserve(1);
	publication.push_back(entry);
	if (!applyPublication(publication, FALSE,
		store_feature_publication_reason, store_feature_remove_command,
		store_feature_custom_node_command))
	    return BObolFeatureHandle();
	return handle(recordByKey(name, scope, &entry.owner));
    }

    SbBool preparePublication(
	const std::vector<BObolFeaturePublication> &publication,
	SbBool clearOwnerGenerations,
	const char *presentationReason,
	const char *removeCommand,
	const char *updateCommand,
	PreparedFeaturePublication &prepared)
    {
	if (&prepared.store != this)
	    return FALSE;
	prepared.clearOwnerGenerations = clearOwnerGenerations;
	if (publication.empty())
	    return TRUE;

	std::vector<std::string> keys;
	keys.reserve(publication.size());
	for (const BObolFeaturePublication &entry : publication) {
	    if (store_string(entry.name).empty())
		return FALSE;
	    if (entry.scope != BObolFeatureScope::Shared &&
		entry.scope != BObolFeatureScope::Local)
		return FALSE;
	    if (entry.action != BObolFeaturePublicationAction::Replace &&
		entry.action != BObolFeaturePublicationAction::Remove)
		return FALSE;
	    if (entry.action == BObolFeaturePublicationAction::Replace &&
		entry.kind != BObolFeatureKind::Lines &&
		entry.kind != BObolFeatureKind::HudLabel &&
		entry.kind != BObolFeatureKind::EditPreview &&
		entry.kind != BObolFeatureKind::CustomNode)
		return FALSE;
	    if (entry.action == BObolFeaturePublicationAction::Replace &&
		entry.kind == BObolFeatureKind::CustomNode && !entry.customNode)
		return FALSE;
	    if (entry.action == BObolFeaturePublicationAction::Replace &&
		entry.kind == BObolFeatureKind::CustomNode &&
		!store_custom_node_primitives_equal(entry))
		return FALSE;
	    const std::string key = store_key(entry.scope, entry.name,
		&entry.owner);
	    if (std::find(keys.begin(), keys.end(), key) != keys.end())
		return FALSE;
	    keys.push_back(key);
	}

	prepared.changes.reserve(publication.size());
	prepared.notifications.reserve(publication.size());
	for (size_t i = 0; i < publication.size(); ++i) {
		const BObolFeaturePublication &entry = publication[i];
		prepared.changes.emplace_back();
		PreparedFeatureChange &change = prepared.changes.back();
		change.key = keys[i];
		change.current = recordByKey(entry.name, entry.scope,
		    &entry.owner);
		change.remove =
		    entry.action == BObolFeaturePublicationAction::Remove;
		if (change.remove) {
		    if (!change.current)
			continue;
		    change.changed = true;
		    if (change.current->owner.resultCallback) {
			prepared.notifications.push_back(prepareFeatureResult(
			    *change.current, BObolCommandResultStatus::Removed,
			    removeCommand));
		    }
		    continue;
		}

		change.candidate = std::make_unique<BObolFeatureStoreRecord>();
		BObolFeatureStoreRecord &candidate = *change.candidate;
		if (change.current) {
		    candidate.id = change.current->id;
		    candidate.revision = change.current->revision;
		    store_revision_advance(candidate.revision);
		} else {
		    candidate.id = bobol_nonzero_identity_take(
			prepared.followingId);
		    candidate.revision = 1;
		}
		candidate.name = entry.name;
		candidate.scope = entry.scope;
		configureUpsert(candidate, entry.kind, &entry.style,
		    &entry.owner);
		candidate.overlay = entry.overlay;
		candidate.points = entry.points;
		candidate.commands = entry.kind == BObolFeatureKind::EditPreview ?
		    store_normalized_line_commands(entry.points, entry.commands) :
		    entry.commands;
		candidate.labels = entry.labels;
		candidate.selectedPrimitives = entry.selectedPrimitives;
		candidate.highlightedPrimitives = entry.highlightedPrimitives;
		if (entry.kind == BObolFeatureKind::EditPreview) {
		    candidate.identity = entry.identity;
		    candidate.editIntentId = entry.editIntentId.getLength() > 0 ?
			entry.editIntentId : entry.name;
		    candidate.editIntentRole = entry.editIntentRole.getLength() > 0 ?
			entry.editIntentRole : SbString("preview");
		    candidate.sourceRevision = entry.sourceRevision ?
			entry.sourceRevision : static_cast<uint32_t>(candidate.revision);
		    candidate.inputsRevision = entry.inputsRevision ?
			entry.inputsRevision : static_cast<uint32_t>(candidate.revision);
		}
		change.node = entry.kind == BObolFeatureKind::CustomNode ?
		    entry.customNode : store_rebuild_node_for_feature(candidate);
		if (change.current && store_feature_publications_equal(
			*change.current, candidate, change.node)) {
		    if (change.node != change.current->node) {
			change.node->ref();
			change.node->unref();
		    }
		    change.node = NULL;
		    change.candidate.reset();
		    continue;
		}

		change.changed = true;
		if (change.node != (change.current ? change.current->node : NULL)) {
		    change.node->ref();
		    change.retainedNode = true;
		}
		candidate.node = change.node;
		candidate.attachmentRoot = store_feature_attachment_root(
		    controller, &candidate);
		if (!change.current) {
		    std::map<uint64_t, BObolFeatureStoreRecord *> preparedRecords;
		    const auto preparedRecord = preparedRecords.emplace(
			candidate.id, &candidate);
		    change.recordEntry = preparedRecords.extract(
			preparedRecord.first);
		    std::map<std::string, uint64_t> preparedNames;
		    const auto preparedName = preparedNames.emplace(change.key,
			candidate.id);
		    change.nameEntry = preparedNames.extract(preparedName.first);
		}
		if (candidate.owner.resultCallback) {
		    prepared.notifications.push_back(prepareFeatureResult(candidate,
			BObolCommandResultStatus::Updated, updateCommand));
		}
	}

	prepared.changed = std::any_of(prepared.changes.begin(),
	    prepared.changes.end(), [](const PreparedFeatureChange &change) {
		return change.changed;
	    });
	if (!prepared.changed)
		return TRUE;

	std::vector<FeaturePlacement> placements;
	placements.reserve(records.size() + prepared.changes.size());
	for (const auto &recordEntry : records) {
	    BObolFeatureStoreRecord *record = recordEntry.second;
	    const PreparedFeatureChange *replacement = NULL;
	    for (const PreparedFeatureChange &change : prepared.changes) {
		if (change.changed && change.current == record) {
		    replacement = &change;
		    break;
		}
	    }
	    if (replacement) {
		if (!replacement->remove && replacement->candidate &&
		    replacement->candidate->node)
		    placements.push_back({replacement->candidate.get(),
			replacement->candidate->node,
			replacement->candidate->attachmentRoot});
	    } else if (record && record->node) {
		placements.push_back({record, record->node,
		    record->attachmentRoot});
	    }
	}
	for (const PreparedFeatureChange &change : prepared.changes) {
	    if (change.changed && !change.current && change.candidate &&
		change.candidate->node) {
		placements.push_back({change.candidate.get(),
		    change.candidate->node,
		    change.candidate->attachmentRoot});
	    }
	}

	std::vector<SoGroup *> roots;
	roots.reserve(prepared.changes.size() * 2);
	const auto appendRoot = [&roots](SoGroup *root) {
	    if (root && std::find(roots.begin(), roots.end(), root) ==
		    roots.end())
		roots.push_back(root);
	};
	for (const PreparedFeatureChange &change : prepared.changes) {
	    if (!change.changed)
		continue;
	    if (change.current)
		appendRoot(change.current->attachmentRoot);
	    if (change.candidate)
		appendRoot(change.candidate->attachmentRoot);
	}

	prepared.replacements.reserve(roots.size());
	for (SoGroup *root : roots) {
	    const std::vector<SoNode *> next = featureRootOrder(root,
		placements);
	    if (rootOrderChanged(root, next))
		prepared.replacements.push_back(
		    root->getChildren()->prepareReplacement(next));
	}
	prepareFeaturePresentation(TRUE, prepared.presentation,
	    presentationReason);
	return TRUE;
    }

    void commitPublication(PreparedFeaturePublication &prepared) noexcept
    {
	if (prepared.committed)
	    return;
	if (prepared.changed) {
	    for (auto &replacement : prepared.replacements)
		replacement->commit();
	    for (PreparedFeatureChange &change : prepared.changes) {
		if (!change.changed)
		    continue;
		if (change.remove) {
		    names.erase(change.key);
		    records.erase(change.current->id);
		} else if (change.current) {
		    records.find(change.current->id)->second =
			change.candidate.get();
		} else {
		    records.insert(std::move(change.recordEntry));
		    names.insert(std::move(change.nameEntry));
		}
	    }
	    nextId = prepared.followingId;
	    for (PreparedFeatureChange &change : prepared.changes) {
		if (!change.changed)
		    continue;
		BObolFeatureStoreRecord *installed = change.candidate.get();
		if (!change.remove)
		    change.candidate.release();
		if (change.current) {
		    if (installed &&
			change.current->node == installed->node)
			change.current->node = NULL;
		    else if (change.current->node)
			change.current->node->unref();
		    delete change.current;
		    change.current = NULL;
		}
		change.retainedNode = false;
	    }
	    commitFeaturePresentation(TRUE, prepared.presentation);
	}
	if (prepared.clearOwnerGenerations)
	    ownerGenerations.clear();
	prepared.committed = true;
    }

    void notifyPublication(PreparedFeaturePublication &prepared,
	std::exception_ptr &failure) const
    {
	if (!prepared.committed || !prepared.changed)
	    return;
	notifyRootReplacements(prepared.replacements, failure);
	notifyFeaturePresentation(prepared.presentation, failure);
	for (const PreparedFeatureResult &notification : prepared.notifications)
	    notification.notify(failure);
    }

    SbBool applyPublication(
	const std::vector<BObolFeaturePublication> &publication,
	SbBool clearOwnerGenerations = FALSE,
	const char *presentationReason = store_feature_publication_reason,
	const char *removeCommand = store_feature_remove_command,
	const char *updateCommand = store_feature_publication_command)
    {
	PreparedFeaturePublication prepared(*this);
	if (!preparePublication(publication, clearOwnerGenerations,
		presentationReason, removeCommand, updateCommand, prepared))
	    return FALSE;
	commitPublication(prepared);
	std::exception_ptr failure;
	notifyPublication(prepared, failure);
	if (failure)
	    std::rethrow_exception(failure);
	return TRUE;
    }

    static BObolFeaturePublication removalEntry(
	const BObolFeatureStoreRecord &record)
    {
	BObolFeaturePublication entry;
	entry.action = BObolFeaturePublicationAction::Remove;
	entry.name = record.name;
	entry.scope = record.scope;
	entry.owner = record.owner;
	return entry;
    }

    std::vector<BObolFeaturePublication> prepareRemovalPublication(
	unsigned int scopeMask, const BObolFeatureOwner *owner,
	const std::string *prefix = NULL) const
    {
	std::vector<BObolFeaturePublication> publication;
	for (const auto &recordEntry : records) {
	    const BObolFeatureStoreRecord *record = recordEntry.second;
	    if (!record || !(store_scope_bit(record->scope) & scopeMask) ||
		(owner && !store_owner_matches(record->owner, owner)))
		continue;
	    if (prefix) {
		const std::string name = store_string(record->name);
		if (name.compare(0, prefix->size(), *prefix) != 0)
		    continue;
	    }
	    publication.push_back(removalEntry(*record));
	}
	return publication;
    }

    void notify(const BObolFeatureStoreRecord *rec,
		BObolCommandResultStatus status,
		const char *command,
		const char *diagnostic = NULL) const
    {
	if (!rec || !rec->owner.resultCallback)
	    return;

	BObolCommandResult result;
	result.status = status;
	result.feature = handle(rec);
	result.command = command ? command : "";
	result.diagnostic = diagnostic ? diagnostic : "";
	rec->owner.resultCallback(result, rec->owner.callbackUserData);
    }

    void requestPresentation(const char *reason)
    {
	store_revision_advance(presentationRevision);
	if (controller)
	    controller->requestPresentationRender(reason);
    }

    void markOwnerGeneration(const BObolFeatureOwner &owner)
    {
	if (owner.generation == 0)
	    return;

	const std::string key = store_owner_generation_key(&owner);
	if (key.empty())
	    return;

	uint64_t &generation = ownerGenerations[key];
	if (owner.generation > generation)
	    generation = owner.generation;
    }

    SbBool ownerGenerationCurrent(const BObolFeatureOwner &owner) const
    {
	if (owner.generation == 0)
	    return TRUE;

	const std::string key = store_owner_generation_key(&owner);
	if (key.empty())
	    return TRUE;

	std::map<std::string, uint64_t>::const_iterator it =
	    ownerGenerations.find(key);
	return it == ownerGenerations.end() ||
	       owner.generation >= it->second ? TRUE : FALSE;
    }
};

static void
store_apply_vlist_primitive_field(SoMFInt32 &field,
				  const std::vector<int32_t> &primitives)
{
    field.setNum(0);
    if (!primitives.empty())
	field.setValues(0, static_cast<int>(primitives.size()),
			&primitives[0]);
}

static void
store_apply_vlist_primitives(SoBRLVListShape *shape,
			     const BObolFeatureStoreRecord &rec)
{
    if (!shape)
	return;

    store_apply_vlist_primitive_field(shape->selectedPrimitive,
				      rec.selectedPrimitives);
    store_apply_vlist_primitive_field(shape->highlightedPrimitive,
				      rec.highlightedPrimitives);
}

static size_t
store_line_segment_primitive_count(const std::vector<int32_t> &commands)
{
    size_t count = 0;
    SbBool haveLast = FALSE;
    for (size_t i = 0; i < commands.size(); i++) {
	switch (commands[i]) {
	    case static_cast<int32_t>(BObolLineCommand::Move):
		haveLast = TRUE;
		break;
	    case static_cast<int32_t>(BObolLineCommand::Draw):
		if (haveLast)
		    count++;
		haveLast = TRUE;
		break;
	    default:
		break;
	}
    }
    return count;
}

static std::vector<int32_t>
store_primitive_subset_for_layer(const std::vector<int32_t> &primitives,
				 size_t firstPrimitive,
				 size_t primitiveCount)
{
    std::vector<int32_t> out;
    const size_t end = firstPrimitive + primitiveCount;
    for (size_t i = 0; i < primitives.size(); i++) {
	if (primitives[i] < 0)
	    continue;
	const size_t primitive = static_cast<size_t>(primitives[i]);
	if (primitive >= firstPrimitive && primitive < end)
	    out.push_back(static_cast<int32_t>(primitive - firstPrimitive));
    }
    return out;
}

/* Feature builders return an unreferenced node. Hold the construction
 * reference until every field and child is ready. */
template <typename T>
static T *
store_finish_node(SbModernUtils::RefCountedPtr<T> &owner)
{
    T *node = owner.release();
    node->unrefNoDelete();
    return node;
}

SoBRLVListShape *
store_vlist_node(const BObolFeatureStoreRecord &rec)
{
    SbModernUtils::RefCountedPtr<SoBRLVListShape> shape(new SoBRLVListShape);
    shape->sourcePath = rec.identity.getLength() > 0 ? rec.identity : rec.name;
    shape->sourceName = rec.name;
    switch (rec.kind) {
	case BObolFeatureKind::Points:
	    shape->sourceType = "point-set";
	    shape->geometryKind = "point";
	    break;
	case BObolFeatureKind::Arrow:
	    shape->sourceType = "arrow";
	    shape->geometryKind = "line";
	    break;
	case BObolFeatureKind::IndexedLines:
	    shape->sourceType = "indexed-line-set";
	    shape->geometryKind = "line";
	    break;
	case BObolFeatureKind::EditPreview:
	    shape->sourceType = "edit-preview";
	    shape->geometryKind = "line";
	    shape->editEmphasis = TRUE;
	    shape->editIntentId = rec.editIntentId;
	    shape->editIntentRole = rec.editIntentRole;
	    break;
	default:
	    shape->sourceType = "line-set";
	    shape->geometryKind = "line";
	    break;
    }
    shape->displayName = rec.name;
    shape->geometryName = rec.name;
    shape->sourceIdentity = shape->sourcePath.getValue();
    shape->cacheIdentity = shape->sourcePath.getValue();
    shape->databaseIntent = FALSE;
    shape->overlayIntent = TRUE;
    /* HUD features are screen-locked: their pixel-space geometry is projected
     * by an SoHUDKit (see store_hud_wrap_if_needed).  Non-HUD line features keep
     * the normal model/view pipeline. */
    shape->hudIntent = rec.style.hud ? TRUE : FALSE;
    shape->localSource = rec.scope == BObolFeatureScope::Local ? TRUE : FALSE;
    shape->sharedSource = rec.scope == BObolFeatureScope::Shared ? TRUE : FALSE;
    shape->nonDatabaseSource = TRUE;
    shape->drawMode = BOBOL_LOD_DRAW_DIAGNOSTIC;
    shape->recordRole = "view-feature";
    shape->sourceId = rec.sourceRevision;
    store_apply_vlist_style(shape.get(), rec.style);
    store_apply_vlist_primitives(shape.get(), rec);

    std::vector<int32_t> commands =
	store_normalized_line_commands(rec.points, rec.commands);
    std::vector<int32_t> shapeCommands = store_shape_commands(commands);

    if (!rec.points.empty())
	shape->setLineSet(&rec.points[0], &shapeCommands[0],
			  static_cast<int>(rec.points.size()));
    return store_finish_node(shape);
}

/* Wrap a HUD (screen-locked) line shape in an SoHUDKit so its pixel-space
 * geometry is projected to the screen, matching the HUD text labels and the
 * grid overlay (see grid.cpp).  A non-HUD shape is returned unchanged so the
 * normal model/view pipeline still applies. */
static SoNode *
store_hud_wrap_if_needed(SoBRLVListShape *shape)
{
    if (!shape || !shape->hudIntent.getValue())
	return shape;

    /* SoHUDKit disables the raw GL depth test around its widgets, but a
     * renderer may subsequently reapply Coin's still-current depth element.
     * Express the HUD contract in the retained graph as well: screen lines
     * neither test nor write model depth, consistently across System GL and
     * OSMesa.  The separator scopes that override to this widget. */
    SbModernUtils::SoNodeRef shapeOwner(shape);
    SbModernUtils::RefCountedPtr<SoSeparator> widget(new SoSeparator);
    SbModernUtils::RefCountedPtr<SoDepthBuffer> depth(new SoDepthBuffer);
    depth->test = FALSE;
    depth->write = FALSE;
    widget->addChild(depth.get());
    widget->addChild(shape);

    SbModernUtils::RefCountedPtr<SoHUDKit> hud(new SoHUDKit);
    hud->addWidget(widget.get());
    return store_finish_node(hud);
}

static SoBRLEditPreview *
store_edit_preview_node(const BObolFeatureStoreRecord &rec)
{
    SbModernUtils::RefCountedPtr<SoBRLEditPreview> preview(new SoBRLEditPreview);
    preview->previewId = rec.name;
    preview->setEditIntent(rec.editIntentId, rec.editIntentRole);
    preview->sourceRevision = rec.sourceRevision;
    preview->inputsRevision = rec.inputsRevision;
    if (!rec.points.empty()) {
	std::vector<int32_t> shapeCommands =
	    store_shape_commands(rec.commands);
	SoBRLVListShape *shape = preview->setLineSet(
	    rec.identity.getLength() > 0 ? rec.identity : rec.name,
	    &rec.points[0],
	    &shapeCommands[0],
	    static_cast<int>(rec.points.size()));
	store_apply_vlist_style(shape, rec.style);
    }
    return store_finish_node(preview);
}

static SbModernUtils::RefCountedPtr<SoBRLSceneGroup>
store_feature_group_node(const BObolFeatureStoreRecord &rec)
{
    SbModernUtils::RefCountedPtr<SoBRLSceneGroup> group(new SoBRLSceneGroup);
    const SbString path =
	rec.identity.getLength() > 0 ? rec.identity : rec.name;
    group->groupPath = path;
    group->drawIntentValid = TRUE;
    group->drawIntentPath = path;
    group->drawMode = BOBOL_LOD_DRAW_DIAGNOSTIC;
    group->fallbackDrawMode = BOBOL_LOD_DRAW_WIRE;
    group->overlayIntent = TRUE;
    if (rec.style.hasVisible)
	group->visible = rec.style.visible;
    if (rec.style.hasLineStyle)
	group->lineStyle = rec.style.lineStyle;
    if (rec.style.hasLineWidth)
	group->lineWidth = rec.style.lineWidth;
    if (rec.style.hasTransparency)
	group->transparency = rec.style.transparency;
    if (rec.style.hasColor) {
	group->colorOverride = TRUE;
	group->color = rec.style.color;
    }
    return group;
}

static void
store_append_face_triangles(const std::vector<int32_t> &face,
			    size_t pointCount,
			    std::vector<int32_t> &triangles)
{
    if (face.size() < 3)
	return;

    std::vector<int32_t> cleanFace = face;
    if (cleanFace.size() > 3 && cleanFace.front() == cleanFace.back())
	cleanFace.pop_back();
    if (cleanFace.size() < 3)
	return;

    for (size_t i = 0; i < cleanFace.size(); i++) {
	if (cleanFace[i] < 0 ||
	    static_cast<size_t>(cleanFace[i]) >= pointCount)
	    return;
    }

    for (size_t i = 1; i + 1 < cleanFace.size(); i++) {
	triangles.push_back(cleanFace[0]);
	triangles.push_back(cleanFace[i]);
	triangles.push_back(cleanFace[i + 1]);
    }
}

static std::vector<int32_t>
store_indexed_faces_to_triangles(const std::vector<SbVec3f> &points,
				 const std::vector<int32_t> &indices)
{
    std::vector<int32_t> triangles;
    if (points.empty() || indices.empty())
	return triangles;

    const SbBool hasSeparators =
	std::find_if(indices.begin(), indices.end(),
    [](int32_t idx) {
	return idx < 0;
    }) != indices.end() ?
		 TRUE : FALSE;

    if (!hasSeparators && indices.size() % 3 == 0) {
	for (size_t i = 0; i < indices.size(); i += 3) {
	    std::vector<int32_t> face;
	    face.push_back(indices[i]);
	    face.push_back(indices[i + 1]);
	    face.push_back(indices[i + 2]);
	    store_append_face_triangles(face, points.size(), triangles);
	}
	return triangles;
    }

    std::vector<int32_t> face;
    for (size_t i = 0; i < indices.size(); i++) {
	if (indices[i] < 0) {
	    store_append_face_triangles(face, points.size(), triangles);
	    face.clear();
	} else {
	    face.push_back(indices[i]);
	}
    }
    store_append_face_triangles(face, points.size(), triangles);
    return triangles;
}

static SoNode *
store_indexed_face_node(const BObolFeatureStoreRecord &rec)
{
    SbModernUtils::RefCountedPtr<SoBRLMeshShape> shape(new SoBRLMeshShape);
    shape->sourcePath = rec.identity.getLength() > 0 ? rec.identity : rec.name;
    shape->sourceName = rec.name;
    shape->sourceType = "indexed-face-set";
    shape->displayName = rec.name;
    shape->geometryName = rec.name;
    shape->sourceIdentity = shape->sourcePath.getValue();
    shape->cacheIdentity = shape->sourcePath.getValue();
    shape->databaseIntent = FALSE;
    shape->overlayIntent = TRUE;
    shape->hudIntent = FALSE;
    shape->localSource = rec.scope == BObolFeatureScope::Local ? TRUE : FALSE;
    shape->sharedSource = rec.scope == BObolFeatureScope::Shared ? TRUE : FALSE;
    shape->nonDatabaseSource = TRUE;
    shape->drawMode = BOBOL_LOD_DRAW_SHADED;
    shape->recordRole = "view-feature";
    shape->geometryKind = "surface";
    shape->sourceId = rec.sourceRevision;
    store_apply_mesh_style(shape.get(), rec.style);

    std::vector<int32_t> triangles =
	store_indexed_faces_to_triangles(rec.points, rec.indices);
    if (!rec.points.empty() && !triangles.empty())
	shape->setIndexedTriangles(&rec.points[0],
				   static_cast<int>(rec.points.size()),
				   &triangles[0],
				   static_cast<int>(triangles.size()));
    return store_finish_node(shape);
}

static SoNode *
store_line_layers_node(const BObolFeatureStoreRecord &rec)
{
    auto sep = store_feature_group_node(rec);
    size_t primitiveOffset = 0;
    for (size_t i = 0; i < rec.layers.size(); i++) {
	BObolFeatureStoreRecord layerRec = rec;
	layerRec.name = rec.layers[i].name.getLength() > 0 ?
			rec.layers[i].name : rec.name;
	layerRec.identity = layerRec.name;
	layerRec.points = rec.layers[i].points;
	layerRec.commands = rec.layers[i].commands;
	layerRec.style = store_merge_feature_style(rec.style,
			 rec.layers[i].style);
	const size_t primitiveCount =
	    store_line_segment_primitive_count(layerRec.commands);
	layerRec.selectedPrimitives = store_primitive_subset_for_layer(
					  rec.selectedPrimitives, primitiveOffset, primitiveCount);
	layerRec.highlightedPrimitives = store_primitive_subset_for_layer(
					     rec.highlightedPrimitives, primitiveOffset, primitiveCount);
	primitiveOffset += primitiveCount;
	layerRec.kind = BObolFeatureKind::Lines;
	SbModernUtils::SoNodeRef layerNode(store_hud_wrap_if_needed(store_vlist_node(layerRec)));
	if (layerNode.get())
	    sep->addChild(layerNode.get());
    }
    return store_finish_node(sep);
}

static SoNode *
store_axes_node(const BObolFeatureStoreRecord &rec)
{
    auto sep = store_feature_group_node(rec);
    const float size = rec.halfAxesSize > 0.0f ? rec.halfAxesSize : 1.0f;

    for (size_t i = 0; i < rec.axesCenters.size(); i++) {
	SbModernUtils::RefCountedPtr<SoBRLAxes> axes(new SoBRLAxes);
	axes->overlayId = rec.name;
	axes->origin = rec.axesCenters[i];
	axes->size = size;
	if (rec.style.hasVisible)
	    axes->visible = rec.style.visible;
	SoBRLVListShape *shape = axes->rebuildGeometry();
	store_apply_vlist_style(shape, rec.style);
	sep->addChild(axes.get());
    }

    return store_finish_node(sep);
}

static SoNode *
store_label_node(const BObolFeatureStoreRecord &rec)
{
    auto sep = store_feature_group_node(rec);
    const SbColor fallbackColor = rec.style.hasColor ?
				  rec.style.color : SbColor(1.0f, 1.0f, 1.0f);

    for (size_t i = 0; i < rec.labels.size(); i++) {
	const BObolLabel &label = rec.labels[i];
	const SbColor color = label.hasColor ? label.color : fallbackColor;

	if (label.hasLeader) {
	    BObolFeatureStoreRecord leader = rec;
	    leader.kind = BObolFeatureKind::Lines;
	    leader.points.clear();
	    leader.commands.clear();
	    leader.points.push_back(label.target);
	    leader.points.push_back(label.point);
	    leader.commands.push_back(static_cast<int32_t>(
					  BObolLineCommand::Move));
	    leader.commands.push_back(static_cast<int32_t>(
					  BObolLineCommand::Draw));
	    leader.style.hasColor = TRUE;
	    leader.style.color = color;
	    SbModernUtils::RefCountedPtr<SoBRLVListShape> shape(store_vlist_node(leader));
	    shape->sourceType = "label-leader";
	    shape->geometryKind = "line";
	    sep->addChild(shape.get());
	}

	if (label.text.getLength() == 0)
	    continue;

	SbModernUtils::RefCountedPtr<SoSeparator> textSep(new SoSeparator);
	SbModernUtils::RefCountedPtr<SoTranslation> translation(new SoTranslation);
	translation->translation = label.point;
	textSep->addChild(translation.get());

	SbModernUtils::RefCountedPtr<SoBaseColor> baseColor(new SoBaseColor);
	baseColor->rgb = color;
	textSep->addChild(baseColor.get());

	SbModernUtils::RefCountedPtr<SoFont> font(new SoFont);
	font->size = label.fontSize > 0.0f ? label.fontSize : 20.0f;
	textSep->addChild(font.get());

	SbModernUtils::RefCountedPtr<SoText2> text(new SoText2);
	text->string.set1Value(0, label.text);
	text->justification = label.anchor == 2 ? SoText2::RIGHT :
			      label.anchor == 1 ? SoText2::CENTER : SoText2::LEFT;
	text->depthTest = FALSE;
	textSep->addChild(text.get());

	sep->addChild(textSep.get());
    }
    return store_finish_node(sep);
}

static SoNode *
store_hud_label_node(const BObolFeatureStoreRecord &rec)
{
    auto sep = store_feature_group_node(rec);
    const SbColor fallbackColor = rec.style.hasColor ?
				  rec.style.color : SbColor(1.0f, 1.0f, 1.0f);
    const SbBool visible = rec.style.hasVisible ? rec.style.visible : TRUE;

    for (size_t i = 0; i < rec.labels.size(); i++) {
	const BObolLabel &label = rec.labels[i];
	if (label.text.getLength() == 0)
	    continue;

	const SbColor color = label.hasColor ? label.color : fallbackColor;
	SbModernUtils::RefCountedPtr<SoBRLHUDLabelOverlay> overlay(new SoBRLHUDLabelOverlay);
	overlay->labelId = rec.name;
	overlay->sourceId = label.sourceId;
	overlay->text = label.text;
	overlay->position = SbVec2f(label.point[0], label.point[1]);
	overlay->color = color;
	overlay->fontSize = label.fontSize > 0.0f ? label.fontSize : 12.0f;
	overlay->visible = visible;
	overlay->rebuildGeometry();
	sep->addChild(overlay.get());
    }
    return store_finish_node(sep);
}

static SoNode *
store_node_for_feature(const BObolFeatureStoreRecord &rec)
{
    switch (rec.kind) {
	case BObolFeatureKind::Labels:
	    return store_label_node(rec);
	case BObolFeatureKind::HudLabel:
	    return store_hud_label_node(rec);
	case BObolFeatureKind::Axes:
	    return store_axes_node(rec);
	case BObolFeatureKind::LineLayer:
	    return store_line_layers_node(rec);
	case BObolFeatureKind::IndexedFaceSet:
	    return store_indexed_face_node(rec);
	case BObolFeatureKind::EditPreview:
	    return store_edit_preview_node(rec);
	case BObolFeatureKind::CustomNode:
	    return rec.node;
	default:
	    return store_hud_wrap_if_needed(store_vlist_node(rec));
    }
}

static SoNode *
store_rebuild_node_for_feature(const BObolFeatureStoreRecord &rec)
{
    if (rec.kind == BObolFeatureKind::CustomNode)
	return rec.node;
    return store_node_for_feature(rec);
}

BObolFeatureStore::BObolFeatureStore(void) : impl(new Impl)
{
}

BObolFeatureStore::BObolFeatureStore(BObolViewController *controller) :
    impl(new Impl)
{
    this->impl->controller = controller;
}

BObolFeatureStore::~BObolFeatureStore(void)
{
    delete this->impl;
    this->impl = NULL;
}

void
BObolFeatureStore::setController(BObolViewController *controller)
{
    this->impl->migrateController(controller);
}

BObolViewController *
BObolFeatureStore::controller(void) const
{
    return this->impl->controller;
}

uint64_t
BObolFeatureStore::referenceGeneration(void) const
{
    return this->impl->referenceGeneration;
}

uint64_t
BObolFeatureStore::presentationRevision(void) const
{
    return this->impl->presentationRevision;
}

SbBool
BObolFeatureStore::applyPublication(
    const std::vector<BObolFeaturePublication> &publication)
{
    return this->impl->applyPublication(publication);
}

SbBool
BObolFeatureStore::applyCoordinatedPublications(
    const std::vector<BObolFeatureStorePublication> &publications,
    BObolFeaturePublicationCommit committed, void *context)
{
    std::vector<BObolFeatureStore *> stores;
    stores.reserve(publications.size());
    for (const BObolFeatureStorePublication &publication : publications) {
	if (!publication.store ||
	    std::find(stores.begin(), stores.end(), publication.store) !=
		stores.end())
	    return FALSE;
	stores.push_back(publication.store);
    }

    std::vector<std::unique_ptr<Impl::PreparedFeaturePublication>> prepared;
    prepared.reserve(publications.size());
    bool changed = false;
    for (const BObolFeatureStorePublication &publication : publications) {
	auto candidate = std::make_unique<Impl::PreparedFeaturePublication>(
	    *publication.store->impl);
	if (!publication.store->impl->preparePublication(publication.features,
		FALSE, store_feature_publication_reason,
		store_feature_remove_command, store_feature_publication_command,
		*candidate))
	    return FALSE;
	changed = changed || candidate->changed;
	prepared.push_back(std::move(candidate));
    }

    if (changed && committed)
	committed(context);
    for (const auto &publication : prepared)
	publication->store.commitPublication(*publication);

    std::exception_ptr failure;
    for (const auto &publication : prepared)
	publication->store.notifyPublication(*publication, failure);
    if (failure)
	std::rethrow_exception(failure);
    return TRUE;
}

void
BObolFeatureStore::clear(void)
{
    const std::vector<BObolFeaturePublication> publication =
	this->impl->prepareRemovalPublication(BOBOL_FEATURE_SCOPE_ALL, NULL);
    (void)this->impl->applyPublication(publication, TRUE,
	store_feature_clear_reason, store_feature_clear_command);
}

BObolFeatureHandle
BObolFeatureStore::find(const SbString &name, unsigned int scopeMask) const
{
    return this->impl->handle(this->impl->recordByName(name, scopeMask));
}

BObolFeatureHandle
BObolFeatureStore::findOwned(const SbString &name,
			       unsigned int scopeMask,
			       const BObolFeatureOwner *owner) const
{
    return this->impl->handle(this->impl->recordByName(name, scopeMask,
			      owner));
}

SbBool
BObolFeatureStore::exists(const SbString &name, unsigned int scopeMask) const
{
    return this->find(name, scopeMask).isValid();
}

SbBool
BObolFeatureStore::existsOwned(const SbString &name,
				 unsigned int scopeMask,
				 const BObolFeatureOwner *owner) const
{
    return this->findOwned(name, scopeMask, owner).isValid();
}

SbBool
BObolFeatureStore::remove(BObolFeatureHandle handle)
{
    BObolFeatureStoreRecord *rec = this->impl->record(handle);
    if (!rec)
	return FALSE;

    std::vector<BObolFeaturePublication> publication;
    publication.reserve(1);
    publication.push_back(this->impl->removalEntry(*rec));
    return this->impl->applyPublication(publication, FALSE,
	store_feature_removal_reason, store_feature_remove_command);
}

SbBool
BObolFeatureStore::remove(const SbString &name)
{
    return this->remove(this->find(name));
}

SbBool
BObolFeatureStore::removeOwned(const SbString &name,
				 unsigned int scopeMask,
				 const BObolFeatureOwner *owner)
{
    return this->remove(this->findOwned(name, scopeMask, owner));
}

size_t
BObolFeatureStore::removeScope(unsigned int scopeMask,
				 const BObolFeatureOwner *owner)
{
    const std::vector<BObolFeaturePublication> publication =
	this->impl->prepareRemovalPublication(scopeMask, owner);
    const size_t removed = publication.size();
    if (removed)
	(void)this->impl->applyPublication(publication, FALSE,
	    store_feature_removal_reason, store_feature_remove_command);
    return removed;
}

size_t
BObolFeatureStore::removePrefix(const SbString &prefix)
{
    return this->removePrefix(prefix, BOBOL_FEATURE_SCOPE_ALL, NULL);
}

size_t
BObolFeatureStore::removePrefix(const SbString &prefix,
				  unsigned int scopeMask,
				  const BObolFeatureOwner *owner)
{
    const std::string p = store_string(prefix);
    if (p.empty())
	return 0;

    const std::vector<BObolFeaturePublication> publication =
	this->impl->prepareRemovalPublication(scopeMask, owner, &p);
    const size_t removed = publication.size();
    if (removed)
	(void)this->impl->applyPublication(publication, FALSE,
	    store_feature_removal_reason, store_feature_remove_command);
    return removed;
}

size_t
BObolFeatureStore::countPrefix(const SbString &prefix,
			       unsigned int scopeMask,
			       const BObolFeatureOwner *owner) const
{
    const std::string p = store_string(prefix);
    if (p.empty())
	return 0;

    size_t count = 0;
    for (std::map<uint64_t, BObolFeatureStoreRecord *>::const_iterator it =
	 this->impl->records.begin(); it != this->impl->records.end(); ++it) {
	if (!it->second ||
	    !(store_scope_bit(it->second->scope) & scopeMask) ||
	    (owner && !store_owner_matches(it->second->owner, owner)))
	    continue;
	const std::string name = store_string(it->second->name);
	if (name.compare(0, p.size(), p) == 0)
	    count++;
    }
    return count;
}

void
BObolFeatureStore::markCommandOwnerGeneration(
    const BObolFeatureOwner &owner)
{
    this->impl->markOwnerGeneration(owner);
}

SbBool
BObolFeatureStore::commandOwnerGenerationCurrent(
    const BObolFeatureOwner &owner) const
{
    return this->impl->ownerGenerationCurrent(owner);
}

BObolFeatureHandle
BObolFeatureStore::publishLineSet(const SbString &name,
				    BObolFeatureScope scope,
				    const std::vector<SbVec3f> &points,
				    const std::vector<int32_t> &commands,
				    const BObolFeatureStyle *style,
				    const BObolFeatureOwner *owner)
{
    const auto publication = this->impl->publishUpsert(name, scope,
	BObolFeatureKind::Lines, style, owner,
	[&points, &commands](BObolFeatureStoreRecord &rec) {
	    rec.points = points;
	    rec.commands = commands;
	},
	store_rebuild_node_for_feature, TRUE);
    if (!publication.record)
	return BObolFeatureHandle();
    this->impl->notify(publication.record, BObolCommandResultStatus::Updated,
	"publishLineSet");
    return this->impl->handle(publication.record);
}

BObolFeatureHandle
BObolFeatureStore::publishIndexedLineSet(const SbString &name,
	BObolFeatureScope scope,
	const std::vector<SbVec3f> &points,
	const std::vector<int32_t> &indices,
	const BObolFeatureStyle *style,
	const BObolFeatureOwner *owner)
{
    std::vector<SbVec3f> linePoints;
    std::vector<int32_t> commands;
    linePoints.reserve(indices.size());
    commands.reserve(indices.size());
    for (size_t i = 0; i < indices.size(); i++) {
	int32_t idx = indices[i];
	if (idx < 0 || static_cast<size_t>(idx) >= points.size())
	    continue;
	linePoints.push_back(points[static_cast<size_t>(idx)]);
	commands.push_back(linePoints.size() % 2 == 1 ?
			   static_cast<int32_t>(BObolLineCommand::Move) :
			   static_cast<int32_t>(BObolLineCommand::Draw));
    }

    const auto publication = this->impl->publishUpsert(name, scope,
	BObolFeatureKind::IndexedLines, style, owner,
	[&linePoints, &commands, &indices](BObolFeatureStoreRecord &rec) {
	    rec.points = linePoints;
	    rec.commands = commands;
	    rec.indices = indices;
	},
	store_rebuild_node_for_feature, TRUE);
    if (!publication.record)
	return BObolFeatureHandle();
    this->impl->notify(publication.record, BObolCommandResultStatus::Updated,
	"publishIndexedLineSet");
    return this->impl->handle(publication.record);
}

BObolFeatureHandle
BObolFeatureStore::publishPointSet(const SbString &name,
				     BObolFeatureScope scope,
				     const std::vector<SbVec3f> &points,
				     const BObolFeatureStyle *style,
				     const BObolFeatureOwner *owner)
{
    std::vector<int32_t> commands(points.size(),
				  static_cast<int32_t>(BObolLineCommand::Point));
    const auto publication = this->impl->publishUpsert(name, scope,
	BObolFeatureKind::Points, style, owner,
	[&points, &commands](BObolFeatureStoreRecord &rec) {
	    rec.points = points;
	    rec.commands = commands;
	},
	store_rebuild_node_for_feature, TRUE);
    if (!publication.record)
	return BObolFeatureHandle();
    this->impl->notify(publication.record, BObolCommandResultStatus::Updated,
	"publishPointSet");
    return this->impl->handle(publication.record);
}

BObolFeatureHandle
BObolFeatureStore::publishLabels(const SbString &name,
				   BObolFeatureScope scope,
				   const std::vector<BObolLabel> &labels,
				   const BObolFeatureStyle *style,
				   const BObolFeatureOwner *owner)
{
    const auto publication = this->impl->publishUpsert(name, scope,
	BObolFeatureKind::Labels, style, owner,
	[&labels](BObolFeatureStoreRecord &rec) { rec.labels = labels; },
	store_rebuild_node_for_feature, TRUE);
    if (!publication.record)
	return BObolFeatureHandle();
    this->impl->notify(publication.record, BObolCommandResultStatus::Updated,
	"publishLabels");
    return this->impl->handle(publication.record);
}

BObolFeatureHandle
BObolFeatureStore::publishHudLabels(const SbString &name,
				      BObolFeatureScope scope,
				      const std::vector<BObolLabel> &labels,
				      const BObolFeatureStyle *style,
				      const BObolFeatureOwner *owner)
{
    const auto publication = this->impl->publishUpsert(name, scope,
	BObolFeatureKind::HudLabel, style, owner,
	[&labels](BObolFeatureStoreRecord &rec) { rec.labels = labels; },
	store_rebuild_node_for_feature, TRUE);
    if (!publication.record)
	return BObolFeatureHandle();
    this->impl->notify(publication.record, BObolCommandResultStatus::Updated,
	"publishHudLabels");
    return this->impl->handle(publication.record);
}

BObolFeatureHandle
BObolFeatureStore::publishArrow(const SbString &name,
				  BObolFeatureScope scope,
				  const std::vector<SbVec3f> &points,
				  const BObolFeatureStyle *style,
				  const BObolFeatureOwner *owner)
{
    BObolFeatureStyle arrowStyle = style ? *style : BObolFeatureStyle();
    arrowStyle.hasArrow = TRUE;
    arrowStyle.arrow = TRUE;

    const auto publication = this->impl->publishUpsert(name, scope,
	BObolFeatureKind::Arrow, &arrowStyle, owner,
	[&points](BObolFeatureStoreRecord &rec) {
	    rec.points = points;
	    rec.commands.clear();
	},
	store_rebuild_node_for_feature, TRUE);
    if (!publication.record)
	return BObolFeatureHandle();
    this->impl->notify(publication.record, BObolCommandResultStatus::Updated,
	"publishArrow");
    return this->impl->handle(publication.record);
}

BObolFeatureHandle
BObolFeatureStore::publishAxes(const SbString &name,
				 BObolFeatureScope scope,
				 const std::vector<SbVec3f> &centers,
				 float halfAxesSize,
				 const BObolFeatureStyle *style,
				 const BObolFeatureOwner *owner)
{
    const auto publication = this->impl->publishUpsert(name, scope,
	BObolFeatureKind::Axes, style, owner,
	[&centers, halfAxesSize](BObolFeatureStoreRecord &rec) {
	    rec.axesCenters = centers;
	    rec.halfAxesSize = halfAxesSize;
	},
	store_rebuild_node_for_feature, TRUE);
    if (!publication.record)
	return BObolFeatureHandle();
    this->impl->notify(publication.record, BObolCommandResultStatus::Updated,
	"publishAxes");
    return this->impl->handle(publication.record);
}

BObolFeatureHandle
BObolFeatureStore::publishLineLayers(const SbString &name,
				       BObolFeatureScope scope,
				       const std::vector<BObolLineLayer> &layers,
				       const BObolFeatureStyle *style,
				       const BObolFeatureOwner *owner)
{
    const auto publication = this->impl->publishUpsert(name, scope,
	BObolFeatureKind::LineLayer, style, owner,
	[&layers](BObolFeatureStoreRecord &rec) {
	    rec.layers = layers;
	    rec.points.clear();
	    rec.commands.clear();
	    for (const BObolLineLayer &layer : rec.layers) {
		rec.points.insert(rec.points.end(), layer.points.begin(),
		    layer.points.end());
		rec.commands.insert(rec.commands.end(), layer.commands.begin(),
		    layer.commands.end());
	    }
	},
	store_rebuild_node_for_feature, TRUE);
    if (!publication.record)
	return BObolFeatureHandle();
    this->impl->notify(publication.record, BObolCommandResultStatus::Updated,
	"publishLineLayers");
    return this->impl->handle(publication.record);
}

BObolFeatureHandle
BObolFeatureStore::publishLineLayerBuilder(const SbString &name,
	BObolFeatureScope scope,
	const struct bg_line_layer_builder *builder,
	const BObolFeatureStyle *style,
	const BObolFeatureOwner *owner)
{
    if (!builder)
	return BObolFeatureHandle();

    const auto publication = this->impl->publishUpsert(name, scope,
	BObolFeatureKind::LineLayer, style, owner,
	[&name, builder](BObolFeatureStoreRecord &rec) {
	    rec.layers = store_line_layers_from_builder(name, builder);
	    rec.points.clear();
	    rec.commands.clear();
	    for (const BObolLineLayer &layer : rec.layers) {
		rec.points.insert(rec.points.end(), layer.points.begin(),
		    layer.points.end());
		rec.commands.insert(rec.commands.end(), layer.commands.begin(),
		    layer.commands.end());
	    }
	},
	[&name, builder](const BObolFeatureStoreRecord &rec) -> SoNode * {
	    SoBRLLineLayerOverlay *overlay = new SoBRLLineLayerOverlay;
	    overlay->overlayId = name;
	    overlay->sourceId = static_cast<uint32_t>(rec.revision);
	    overlay->selectable = rec.style.hasSelectable ?
		rec.style.selectable : TRUE;
	    overlay->rebuildGeometry(builder);
	    return overlay;
	});
    if (!publication.record)
	return BObolFeatureHandle();
    this->impl->notify(publication.record, BObolCommandResultStatus::Updated,
	"publishLineLayerBuilder");
    return this->impl->handle(publication.record);
}

BObolFeatureHandle
BObolFeatureStore::publishIndexedFaceSet(const SbString &name,
	BObolFeatureScope scope,
	const std::vector<SbVec3f> &points,
	const std::vector<SbVec3f> &normals,
	const std::vector<int32_t> &indices,
	const BObolFeatureStyle *style,
	const BObolFeatureOwner *owner)
{
    const auto publication = this->impl->publishUpsert(name, scope,
	BObolFeatureKind::IndexedFaceSet, style, owner,
	[&points, &normals, &indices](BObolFeatureStoreRecord &rec) {
	    rec.points = points;
	    rec.normals = normals;
	    rec.indices = indices;
	    rec.commands.clear();
	},
	store_rebuild_node_for_feature, TRUE);
    if (!publication.record)
	return BObolFeatureHandle();
    this->impl->notify(publication.record, BObolCommandResultStatus::Updated,
	"publishIndexedFaceSet");
    return this->impl->handle(publication.record);
}

SbBool
BObolFeatureStore::updateIndexedFaceSetPoints(
    BObolFeatureHandle handle,
    const std::vector<int32_t> &pointIndices,
    const std::vector<SbVec3f> &points)
{
    BObolFeatureStoreRecord *rec = this->impl->record(handle);
    if (!rec || rec->kind != BObolFeatureKind::IndexedFaceSet ||
	pointIndices.empty() || pointIndices.size() != points.size() ||
	!rec->node ||
	!rec->node->isOfType(SoBRLMeshShape::getClassTypeId()))
	return FALSE;

    /* Validate the complete patch before changing either the record or its
     * retained node.  A rejected edit presentation update must be atomic. */
    for (size_t i = 0; i < pointIndices.size(); i++) {
	if (pointIndices[i] < 0 ||
	    static_cast<size_t>(pointIndices[i]) >= rec->points.size())
	    return FALSE;
    }

    SoBRLMeshShape *shape = static_cast<SoBRLMeshShape *>(rec->node);
    if (shape->point.getNum() != static_cast<int>(rec->points.size()))
	return FALSE;

    auto candidate = std::make_unique<BObolFeatureStoreRecord>(*rec);
    for (size_t i = 0; i < pointIndices.size(); i++)
	candidate->points[static_cast<size_t>(pointIndices[i])] = points[i];

    /* A vertex edit invalidates supplied normals.  Feature meshes normally
     * omit them and let SoBRLMeshShape derive face normals, but clearing here
     * keeps the generic patch API correct for callers that did supply them. */
    candidate->normals.clear();
    store_revision_advance(candidate->revision);

    SoMFVec3f nextPoints;
    nextPoints.setValues(0, static_cast<int>(candidate->points.size()),
	candidate->points.data());
    SoMFVec3f nextNormals;
    const std::vector<BObolFeatureStore::Impl::FeatureFieldValue> fields = {
	{&shape->point, &nextPoints}, {&shape->normal, &nextNormals}};
    return this->impl->publishExistingFieldEdit(std::move(candidate), fields,
	shape->sourceId, store_feature_indexed_points_reason,
	"updateIndexedFaceSetPoints");
}

BObolFeatureHandle
BObolFeatureStore::publishCustomNode(const SbString &name,
				       BObolFeatureScope scope,
				       SoNode *node,
				       const BObolFeatureStyle *style,
				       const BObolFeatureOwner *owner)
{
    return this->impl->publishCustomNode(name, scope, node, style, owner, NULL);
}

BObolFeatureHandle
BObolFeatureStore::publishCustomNode(const SbString &name,
				       BObolFeatureScope scope,
				       SoNode *node,
				       const BObolOverlayInfo &overlay,
				       const BObolFeatureStyle *style,
				       const BObolFeatureOwner *owner)
{
    return this->impl->publishCustomNode(name, scope, node, style, owner,
	&overlay);
}

BObolFeatureHandle
BObolFeatureStore::publishEditPreview(const SbString &name,
					const SbString &identity,
					const SbString &editIntentId,
					const SbString &editIntentRole,
					const std::vector<SbVec3f> &points,
					const std::vector<int32_t> &commands,
					uint32_t sourceRevision,
					uint32_t inputsRevision,
					const BObolFeatureOwner *owner)
{
    const auto publication = this->impl->publishUpsert(name,
	BObolFeatureScope::Local, BObolFeatureKind::EditPreview, NULL, owner,
	[&](BObolFeatureStoreRecord &rec) {
	    rec.identity = identity;
	    rec.editIntentId = editIntentId.getLength() > 0 ?
		editIntentId : name;
	    rec.editIntentRole = editIntentRole.getLength() > 0 ?
		editIntentRole : SbString("preview");
	    rec.points = points;
	    rec.commands = store_normalized_line_commands(points, commands);
	    rec.sourceRevision = sourceRevision ? sourceRevision :
		static_cast<uint32_t>(rec.revision);
	    rec.inputsRevision = inputsRevision ? inputsRevision :
		static_cast<uint32_t>(rec.revision);
	},
	store_rebuild_node_for_feature);
    if (!publication.record)
	return BObolFeatureHandle();
    this->impl->notify(publication.record, BObolCommandResultStatus::Updated,
	"publishEditPreview");
    return this->impl->handle(publication.record);
}

static SbBool
store_compact_handle_equal(const BObolCompactInstanceHandle &a,
	const BObolCompactInstanceHandle &b)
{
    return a.sourceNodeId == b.sourceNodeId &&
	a.instanceWord0 == b.instanceWord0 &&
	a.instanceWord1 == b.instanceWord1 ? TRUE : FALSE;
}

BObolFeatureHandle
BObolFeatureStore::promoteCompactInstanceForEdit(
    const SbString &name,
    const SoBRLDatabaseSource &source,
    const BObolCompactInstanceHandle &instance,
    const SbString &editIntentId,
    const SbString &editIntentRole,
    const BObolFeatureOwner *owner)
{
    std::vector<SbVec3f> points;
    std::vector<int32_t> commands;
    BObolCompactInstanceSummary summary;
    if (!source.copyCompactInstanceEditGeometry(instance, points, commands,
	summary))
	return BObolFeatureHandle();

    BObolFeatureStyle style;
    style.hasVisible = TRUE;
    style.visible = summary.visible;
    style.hasSelectable = TRUE;
    style.selectable = summary.selectable;
    style.hasColor = summary.appearanceColorValid;
    style.color = summary.appearanceColor;
    style.hasLineWidth = TRUE;
    style.lineWidth = summary.lineWidth;
    style.hasLineStyle = TRUE;
    style.lineStyle = summary.lineStyle;
    style.hasTransparency = TRUE;
    style.transparency = summary.transparency;

    const auto publication = this->impl->publishUpsert(name,
	BObolFeatureScope::Local, BObolFeatureKind::EditPreview, &style, owner,
	[&](BObolFeatureStoreRecord &rec) {
	    rec.identity = summary.sourceInstanceKey.getLength() > 0 ?
		summary.sourceInstanceKey : summary.path;
	    rec.editIntentId = editIntentId.getLength() > 0 ?
		editIntentId : name;
	    rec.editIntentRole = editIntentRole.getLength() > 0 ?
		editIntentRole : SbString("compact-instance");
	    rec.points = points;
	    rec.commands = store_normalized_line_commands(points, commands);
	    rec.sourceRevision = source.sourceRevision.getValue();
	    rec.inputsRevision = source.inputsRevision.getValue();
	    rec.compactEdit = TRUE;
	    rec.compactSummary = summary;
	},
	store_rebuild_node_for_feature);
    if (!publication.record)
	return BObolFeatureHandle();

    this->impl->notify(publication.record, BObolCommandResultStatus::Accepted,
	"promoteCompactInstanceForEdit");
    return this->impl->handle(publication.record);
}

SbBool
BObolFeatureStore::demoteCompactInstanceFromEdit(
    BObolFeatureHandle preview,
    const BObolCompactInstanceHandle &instance)
{
    BObolFeatureStoreRecord *rec = this->impl->record(preview);
    if (!rec || rec->kind != BObolFeatureKind::EditPreview ||
	!rec->compactEdit ||
	!store_compact_handle_equal(rec->compactSummary.handle, instance))
	return FALSE;
    return this->remove(this->impl->handle(rec));
}

SbBool
BObolFeatureStore::compactEditBinding(
    BObolFeatureHandle preview,
    BObolCompactInstanceHandle &instanceOut,
    BObolCompactInstanceSummary &summaryOut) const
{
    instanceOut = BObolCompactInstanceHandle();
    summaryOut = BObolCompactInstanceSummary();
    BObolFeatureStoreRecord *rec = this->impl->record(preview);
    if (!rec || rec->kind != BObolFeatureKind::EditPreview ||
	!rec->compactEdit)
	return FALSE;
    instanceOut = rec->compactSummary.handle;
    summaryOut = rec->compactSummary;
    return TRUE;
}

SbBool
BObolFeatureStore::replaceEditPreviewGeometry(
    BObolFeatureHandle handle,
    const SbString &identity,
    const std::vector<SbVec3f> &points,
    const std::vector<int32_t> &commands,
    uint32_t sourceRevision,
    uint32_t inputsRevision)
{
    BObolFeatureStoreRecord *rec = this->impl->record(handle);
    if (!rec || rec->kind != BObolFeatureKind::EditPreview)
	return FALSE;

    const auto publication = this->impl->publishExistingEdit(rec,
	[&](BObolFeatureStoreRecord &candidate) {
	    if (identity.getLength() > 0)
		candidate.identity = identity;
	    candidate.points = points;
	    candidate.commands = store_normalized_line_commands(points, commands);
	    store_revision_advance(candidate.revision);
	    candidate.sourceRevision = sourceRevision ? sourceRevision :
		static_cast<uint32_t>(candidate.revision);
	    candidate.inputsRevision = inputsRevision ? inputsRevision :
		static_cast<uint32_t>(candidate.revision);
	},
	store_rebuild_node_for_feature);
    this->impl->notify(publication.record, BObolCommandResultStatus::Updated,
		       "replaceEditPreviewGeometry");
    return TRUE;
}

SbBool
BObolFeatureStore::appendLinePoint(BObolFeatureHandle handle,
				     const SbVec3f &point)
{
    BObolFeatureStoreRecord *rec = this->impl->record(handle);
    if (!rec || rec->kind == BObolFeatureKind::CustomNode)
	return FALSE;

    const auto publication = this->impl->publishExistingEdit(rec,
	[&point](BObolFeatureStoreRecord &candidate) {
	    candidate.points.push_back(point);
	    candidate.commands.push_back(
		static_cast<int32_t>(BObolLineCommand::Draw));
	    store_revision_advance(candidate.revision);
	},
	store_node_for_feature);
    this->impl->notify(publication.record, BObolCommandResultStatus::Updated,
		       "appendLinePoint");
    return TRUE;
}

SbBool
BObolFeatureStore::replaceLabels(BObolFeatureHandle handle,
				   const std::vector<BObolLabel> &labels)
{
    BObolFeatureStoreRecord *rec = this->impl->record(handle);
    if (!rec || rec->kind == BObolFeatureKind::CustomNode)
	return FALSE;

    const auto publication = this->impl->publishExistingEdit(rec,
	[&labels](BObolFeatureStoreRecord &candidate) {
	    candidate.labels = labels;
	    store_revision_advance(candidate.revision);
	},
	store_node_for_feature);
    this->impl->notify(publication.record, BObolCommandResultStatus::Updated,
		       "replaceLabels");
    return TRUE;
}

SbBool
BObolFeatureStore::clearGeometry(BObolFeatureHandle handle)
{
    BObolFeatureStoreRecord *rec = this->impl->record(handle);
    if (!rec)
	return FALSE;

    const auto publication = this->impl->publishExistingEdit(rec,
	[](BObolFeatureStoreRecord &candidate) {
	    candidate.points.clear();
	    candidate.commands.clear();
	    candidate.indices.clear();
	    candidate.normals.clear();
	    candidate.labels.clear();
	    candidate.axesCenters.clear();
	    candidate.layers.clear();
	    store_revision_advance(candidate.revision);
	},
	[](const BObolFeatureStoreRecord &) -> SoNode * { return NULL; });
    this->impl->notify(publication.record, BObolCommandResultStatus::Updated,
		       "clearGeometry");
    return TRUE;
}

SbBool
BObolFeatureStore::points(BObolFeatureHandle handle,
			    std::vector<SbVec3f> &pointsOut) const
{
    BObolFeatureStoreRecord *rec = this->impl->record(handle);
    if (!rec)
	return FALSE;
    pointsOut = rec->points;
    return TRUE;
}

SbBool
BObolFeatureStore::commands(BObolFeatureHandle handle,
			      std::vector<int32_t> &commandsOut) const
{
    BObolFeatureStoreRecord *rec = this->impl->record(handle);
    if (!rec)
	return FALSE;
    commandsOut = rec->commands;
    return TRUE;
}

SbBool
BObolFeatureStore::lineCommandAt(BObolFeatureHandle handle,
				   size_t index,
				   int32_t &commandOut) const
{
    BObolFeatureStoreRecord *rec = this->impl->record(handle);
    if (!rec || index >= rec->commands.size())
	return FALSE;
    commandOut = rec->commands[index];
    return TRUE;
}

SbBool
BObolFeatureStore::labels(BObolFeatureHandle handle,
			    std::vector<BObolLabel> &labelsOut) const
{
    BObolFeatureStoreRecord *rec = this->impl->record(handle);
    if (!rec)
	return FALSE;
    labelsOut = rec->labels;
    return TRUE;
}

SbBool
BObolFeatureStore::axesCenters(BObolFeatureHandle handle,
				 std::vector<SbVec3f> &centersOut,
				 float *halfAxesSizeOut) const
{
    BObolFeatureStoreRecord *rec = this->impl->record(handle);
    if (!rec)
	return FALSE;
    centersOut = rec->axesCenters;
    if (halfAxesSizeOut)
	*halfAxesSizeOut = rec->halfAxesSize;
    return TRUE;
}

SbBool
BObolFeatureStore::indices(BObolFeatureHandle handle,
			     std::vector<int32_t> &indicesOut) const
{
    BObolFeatureStoreRecord *rec = this->impl->record(handle);
    if (!rec)
	return FALSE;
    indicesOut = rec->indices;
    return TRUE;
}

SbBool
BObolFeatureStore::normals(BObolFeatureHandle handle,
			     std::vector<SbVec3f> &normalsOut) const
{
    BObolFeatureStoreRecord *rec = this->impl->record(handle);
    if (!rec)
	return FALSE;
    normalsOut = rec->normals;
    return TRUE;
}

SbBool
BObolFeatureStore::applyStyle(BObolFeatureHandle handle,
				const BObolFeatureStyle &style,
				SbBool UNUSED(recursive))
{
    BObolFeatureStoreRecord *rec = this->impl->record(handle);
    if (!rec)
	return FALSE;

    const auto publication = this->impl->publishExistingEdit(rec,
	[&style](BObolFeatureStoreRecord &candidate) {
	    if (style.hasVisible) {
		candidate.style.hasVisible = TRUE;
		candidate.style.visible = style.visible;
	    }
	    if (style.hasSelectable) {
		candidate.style.hasSelectable = TRUE;
		candidate.style.selectable = style.selectable;
	    }
	    if (style.hasColor) {
		candidate.style.hasColor = TRUE;
		candidate.style.color = style.color;
	    }
	    if (style.hasLineWidth) {
		candidate.style.hasLineWidth = TRUE;
		candidate.style.lineWidth = style.lineWidth;
	    }
	    if (style.hasLineStyle) {
		candidate.style.hasLineStyle = TRUE;
		candidate.style.lineStyle = style.lineStyle;
	    }
	    if (style.hasTransparency) {
		candidate.style.hasTransparency = TRUE;
		candidate.style.transparency = style.transparency;
	    }
	    if (style.hasArrow) {
		candidate.style.hasArrow = TRUE;
		candidate.style.arrow = style.arrow;
	    }
	    if (style.hasArrowTip) {
		candidate.style.hasArrowTip = TRUE;
		candidate.style.arrowTipLength = style.arrowTipLength;
		candidate.style.arrowTipWidth = style.arrowTipWidth;
	    }
	    store_revision_advance(candidate.revision);
	},
	store_rebuild_node_for_feature);
    this->impl->notify(publication.record, BObolCommandResultStatus::Updated,
		       "applyStyle");
    return TRUE;
}

SbBool
BObolFeatureStore::style(BObolFeatureHandle handle,
			   BObolFeatureStyle &styleOut) const
{
    BObolFeatureStoreRecord *rec = this->impl->record(handle);
    if (!rec)
	return FALSE;
    styleOut = rec->style;
    return TRUE;
}

SbBool
BObolFeatureStore::setVisible(BObolFeatureHandle handle, SbBool visible)
{
    BObolFeatureStyle style;
    style.hasVisible = TRUE;
    style.visible = visible;
    return this->applyStyle(handle, style);
}

SbBool
BObolFeatureStore::setColor(BObolFeatureHandle handle,
			      const SbColor &color)
{
    BObolFeatureStyle style;
    style.hasColor = TRUE;
    style.color = color;
    return this->applyStyle(handle, style);
}

SbBool
BObolFeatureStore::setLineWidth(BObolFeatureHandle handle,
				  int lineWidth)
{
    BObolFeatureStyle style;
    style.hasLineWidth = TRUE;
    style.lineWidth = lineWidth;
    return this->applyStyle(handle, style);
}

SbBool
BObolFeatureStore::arrowTip(BObolFeatureHandle handle,
			      float &tipLength,
			      float &tipWidth) const
{
    BObolFeatureStoreRecord *rec = this->impl->record(handle);
    if (!rec)
	return FALSE;
    tipLength = rec->style.arrowTipLength;
    tipWidth = rec->style.arrowTipWidth;
    return TRUE;
}

SbBool
BObolFeatureStore::setArrowTip(BObolFeatureHandle handle,
				 float tipLength,
				 float tipWidth)
{
    BObolFeatureStyle style;
    style.hasArrowTip = TRUE;
    style.arrowTipLength = tipLength;
    style.arrowTipWidth = tipWidth;
    return this->applyStyle(handle, style);
}

SbBool
BObolFeatureStore::setOverlayInfo(BObolFeatureHandle handle,
				    const BObolOverlayInfo &overlay)
{
    BObolFeatureStoreRecord *rec = this->impl->record(handle);
    if (!rec)
	return FALSE;
    if (store_overlay_equal(rec->overlay, overlay))
	return TRUE;

    auto candidate = std::make_unique<BObolFeatureStoreRecord>(*rec);
    candidate->overlay = overlay;
    store_revision_advance(candidate->revision);
    SoNode *node = store_rebuild_node_for_feature(*candidate);
    const uint64_t id = candidate->id;
    const SbBool nodeChanged = this->impl->publishExistingRecord(
	std::move(candidate), node);
    rec = this->impl->record(BObolFeatureHandle(id, 0));
    if (!nodeChanged)
	this->impl->requestPresentation("view-feature-overlay-order");
    this->impl->notify(rec, BObolCommandResultStatus::Updated,
		       "setOverlayInfo");
    return TRUE;
}

SbBool
BObolFeatureStore::clearOverlayInfo(BObolFeatureHandle handle)
{
    BObolFeatureStoreRecord *rec = this->impl->record(handle);
    if (!rec)
	return FALSE;

    const BObolOverlayInfo empty;
    if (store_overlay_equal(rec->overlay, empty))
	return TRUE;

    auto candidate = std::make_unique<BObolFeatureStoreRecord>(*rec);
    candidate->overlay = empty;
    store_revision_advance(candidate->revision);
    SoNode *node = store_rebuild_node_for_feature(*candidate);
    const uint64_t id = candidate->id;
    const SbBool nodeChanged = this->impl->publishExistingRecord(
	std::move(candidate), node);
    rec = this->impl->record(BObolFeatureHandle(id, 0));
    if (!nodeChanged)
	this->impl->requestPresentation("view-feature-overlay-order");
    this->impl->notify(rec, BObolCommandResultStatus::Updated,
		       "clearOverlayInfo");
    return TRUE;
}

SbBool
BObolFeatureStore::overlayInfo(BObolFeatureHandle handle,
				 BObolOverlayInfo &overlayOut) const
{
    BObolFeatureStoreRecord *rec = this->impl->record(handle);
    if (!rec)
	return FALSE;
    overlayOut = rec->overlay;
    return TRUE;
}

SbBool
BObolFeatureStore::replaceMetadata(BObolFeatureHandle handle,
				     const std::vector<BObolFeatureMetadata> &metadata)
{
    BObolFeatureStoreRecord *rec = this->impl->record(handle);
    if (!rec)
	return FALSE;

    return this->impl->publishExistingDataEdit(rec,
	[&metadata](BObolFeatureStoreRecord &candidate) {
	    candidate.metadata = metadata;
	    store_revision_advance(candidate.revision);
	}, "replaceMetadata");
}

SbBool
BObolFeatureStore::metadata(BObolFeatureHandle handle,
			      std::vector<BObolFeatureMetadata> &metadataOut) const
{
    metadataOut.clear();
    BObolFeatureStoreRecord *rec = this->impl->record(handle);
    if (!rec)
	return FALSE;

    metadataOut = rec->metadata;
    return TRUE;
}

SbBool
BObolFeatureStore::replacePrimitiveMetadata(BObolFeatureHandle handle,
	int32_t primitiveIndex,
	const std::vector<BObolFeatureMetadata> &metadata)
{
    BObolFeatureStoreRecord *rec = this->impl->record(handle);
    if (!rec || primitiveIndex < 0)
	return FALSE;

    for (std::vector<BObolFeaturePrimitiveMetadata>::const_iterator it =
	     rec->primitiveMetadata.begin();
	 it != rec->primitiveMetadata.end(); ++it) {
	if (it->primitiveIndex != primitiveIndex)
	    continue;
	return this->impl->publishExistingDataEdit(rec,
	    [primitiveIndex, &metadata](BObolFeatureStoreRecord &candidate) {
		auto current = std::find_if(candidate.primitiveMetadata.begin(),
		    candidate.primitiveMetadata.end(),
		    [primitiveIndex](const BObolFeaturePrimitiveMetadata &item) {
			return item.primitiveIndex == primitiveIndex;
		    });
		if (metadata.empty())
		    candidate.primitiveMetadata.erase(current);
		else
		    current->metadata = metadata;
		store_revision_advance(candidate.revision);
	    }, "replacePrimitiveMetadata");
    }

    if (!metadata.empty()) {
	return this->impl->publishExistingDataEdit(rec,
	    [primitiveIndex, &metadata](BObolFeatureStoreRecord &candidate) {
		BObolFeaturePrimitiveMetadata item;
		item.primitiveIndex = primitiveIndex;
		item.metadata = metadata;
		candidate.primitiveMetadata.push_back(item);
		store_revision_advance(candidate.revision);
	    }, "replacePrimitiveMetadata");
    }
    return TRUE;
}

SbBool
BObolFeatureStore::replacePrimitiveMetadata(BObolFeatureHandle handle,
	std::vector<BObolFeaturePrimitiveMetadata> metadata)
{
    BObolFeatureStoreRecord *rec = this->impl->record(handle);
    if (!rec)
	return FALSE;

    std::unordered_set<int32_t> primitives;
    primitives.reserve(metadata.size());
    for (const BObolFeaturePrimitiveMetadata &item : metadata) {
	if (item.primitiveIndex < 0 ||
	    !primitives.insert(item.primitiveIndex).second)
	    return FALSE;
    }

    metadata.erase(std::remove_if(metadata.begin(), metadata.end(),
	[](const BObolFeaturePrimitiveMetadata &item) {
	    return item.metadata.empty();
	}), metadata.end());

    return this->impl->publishExistingDataEdit(rec,
	[&metadata](BObolFeatureStoreRecord &candidate) {
	    candidate.primitiveMetadata = std::move(metadata);
	    store_revision_advance(candidate.revision);
	}, "replacePrimitiveMetadataBatch");
}

SbBool
BObolFeatureStore::primitiveMetadata(BObolFeatureHandle handle,
				       int32_t primitiveIndex,
				       std::vector<BObolFeatureMetadata> &metadataOut) const
{
    metadataOut.clear();
    BObolFeatureStoreRecord *rec = this->impl->record(handle);
    if (!rec || primitiveIndex < 0)
	return FALSE;

    for (std::vector<BObolFeaturePrimitiveMetadata>::const_iterator it =
	     rec->primitiveMetadata.begin();
	 it != rec->primitiveMetadata.end(); ++it) {
	if (it->primitiveIndex != primitiveIndex)
	    continue;
	metadataOut = it->metadata;
	return TRUE;
    }

    return TRUE;
}

SbBool
BObolFeatureStore::resolvePrimitivePick(const SbString &name,
	int32_t primitiveIndex,
	BObolFeaturePrimitivePick &pickOut,
	unsigned int scopeMask,
	const BObolFeatureOwner *owner) const
{
    pickOut = BObolFeaturePrimitivePick();
    if (primitiveIndex < 0)
	return FALSE;

    BObolFeatureStoreRecord *rec = this->impl->recordByName(name,
				     scopeMask, owner);
    if (rec) {
	pickOut.handle = BObolFeatureHandle(rec->id, rec->revision);
	pickOut.featureName = rec->name;
	pickOut.primitiveIndex = primitiveIndex;
	store_primitive_metadata_for_record(rec, primitiveIndex,
					    pickOut.metadata);
	return TRUE;
    }

    const std::string cleanName = store_string(name);
    if (cleanName.empty())
	return FALSE;

    for (std::map<uint64_t, BObolFeatureStoreRecord *>::const_iterator it =
	     this->impl->records.begin(); it != this->impl->records.end();
	 ++it) {
	rec = it->second;
	if (!rec || rec->kind != BObolFeatureKind::LineLayer)
	    continue;
	if (!(store_scope_bit(rec->scope) & scopeMask))
	    continue;
	if (owner && !store_owner_matches(rec->owner, owner))
	    continue;

	size_t primitiveOffset = 0;
	for (size_t i = 0; i < rec->layers.size(); i++) {
	    const BObolLineLayer &layer = rec->layers[i];
	    const SbString layerName = layer.name.getLength() > 0 ?
				       layer.name : rec->name;
	    const size_t primitiveCount =
		store_line_segment_primitive_count(layer.commands);
	    if (store_string(layerName) != cleanName) {
		primitiveOffset += primitiveCount;
		continue;
	    }
	    if (static_cast<size_t>(primitiveIndex) >= primitiveCount)
		return FALSE;

	    const int32_t resolvedPrimitive = static_cast<int32_t>(
						  primitiveOffset + static_cast<size_t>(primitiveIndex));
	    pickOut.handle = BObolFeatureHandle(rec->id, rec->revision);
	    pickOut.featureName = rec->name;
	    pickOut.primitiveIndex = resolvedPrimitive;
	    store_primitive_metadata_for_record(rec, resolvedPrimitive,
						pickOut.metadata);
	    return TRUE;
	}
    }

    return FALSE;
}

SbBool
BObolFeatureStore::replaceSelectedPrimitives(BObolFeatureHandle handle,
	const std::vector<int32_t> &primitives)
{
    BObolFeatureStoreRecord *rec = this->impl->record(handle);
    if (!rec)
	return FALSE;

    if (rec->node &&
	rec->node->isOfType(SoBRLMeshShape::getClassTypeId())) {
	SoBRLMeshShape *shape = static_cast<SoBRLMeshShape *>(rec->node);
	auto candidate = std::make_unique<BObolFeatureStoreRecord>(*rec);
	candidate->selectedPrimitives = primitives;
	store_revision_advance(candidate->revision);
	SoMFInt32 next;
	if (!primitives.empty())
	    next.setValues(0, static_cast<int>(primitives.size()),
		primitives.data());
	const std::vector<BObolFeatureStore::Impl::FeatureFieldValue> fields = {
	    {&shape->selectedPrimitive, &next}};
	return this->impl->publishExistingFieldEdit(std::move(candidate), fields,
	    shape->sourceId, store_feature_selected_primitives_reason,
	    "replaceSelectedPrimitives");
    }
    const auto publication = this->impl->publishExistingEdit(rec,
	[&primitives](BObolFeatureStoreRecord &candidate) {
	    candidate.selectedPrimitives = primitives;
	    store_revision_advance(candidate.revision);
	},
	store_rebuild_node_for_feature);
    this->impl->notify(publication.record, BObolCommandResultStatus::Updated,
		       "replaceSelectedPrimitives");
    return TRUE;
}

SbBool
BObolFeatureStore::replaceHighlightedPrimitives(BObolFeatureHandle handle,
	const std::vector<int32_t> &primitives)
{
    BObolFeatureStoreRecord *rec = this->impl->record(handle);
    if (!rec)
	return FALSE;

    if (rec->node &&
	rec->node->isOfType(SoBRLMeshShape::getClassTypeId())) {
	SoBRLMeshShape *shape = static_cast<SoBRLMeshShape *>(rec->node);
	auto candidate = std::make_unique<BObolFeatureStoreRecord>(*rec);
	candidate->highlightedPrimitives = primitives;
	store_revision_advance(candidate->revision);
	SoMFInt32 next;
	if (!primitives.empty())
	    next.setValues(0, static_cast<int>(primitives.size()),
		primitives.data());
	const std::vector<BObolFeatureStore::Impl::FeatureFieldValue> fields = {
	    {&shape->highlightedPrimitive, &next}};
	return this->impl->publishExistingFieldEdit(std::move(candidate), fields,
	    shape->sourceId, store_feature_highlighted_primitives_reason,
	    "replaceHighlightedPrimitives");
    }
    const auto publication = this->impl->publishExistingEdit(rec,
	[&primitives](BObolFeatureStoreRecord &candidate) {
	    candidate.highlightedPrimitives = primitives;
	    store_revision_advance(candidate.revision);
	},
	store_rebuild_node_for_feature);
    this->impl->notify(publication.record, BObolCommandResultStatus::Updated,
		       "replaceHighlightedPrimitives");
    return TRUE;
}

SbBool
BObolFeatureStore::selectedPrimitives(BObolFeatureHandle handle,
					std::vector<int32_t> &primitivesOut) const
{
    primitivesOut.clear();
    BObolFeatureStoreRecord *rec = this->impl->record(handle);
    if (!rec)
	return FALSE;

    primitivesOut = rec->selectedPrimitives;
    return TRUE;
}

SbBool
BObolFeatureStore::highlightedPrimitives(BObolFeatureHandle handle,
	std::vector<int32_t> &primitivesOut) const
{
    primitivesOut.clear();
    BObolFeatureStoreRecord *rec = this->impl->record(handle);
    if (!rec)
	return FALSE;

    primitivesOut = rec->highlightedPrimitives;
    return TRUE;
}

SbBool
BObolFeatureStore::realize(BObolFeatureHandle handle,
			     SbBool UNUSED(recursive))
{
    BObolFeatureStoreRecord *rec = this->impl->record(handle);
    if (!rec)
	return FALSE;
    this->impl->publishExistingEdit(rec,
	[](BObolFeatureStoreRecord &) {},
	store_rebuild_node_for_feature);
    return TRUE;
}

SbBool
BObolFeatureStore::summary(const SbString &name,
			     BObolFeatureSummary &summaryOut,
			     unsigned int scopeMask) const
{
    return this->summaryOwned(name, summaryOut, scopeMask, NULL);
}

SbBool
BObolFeatureStore::summary(BObolFeatureHandle handle,
			     BObolFeatureSummary &summaryOut) const
{
    summaryOut = BObolFeatureSummary();
    BObolFeatureStoreRecord *rec = this->impl->record(handle);
    if (!rec)
	return FALSE;

    summaryOut.exists = TRUE;
    summaryOut.visible = rec->style.hasVisible ? rec->style.visible : TRUE;
    summaryOut.realized = rec->node ? TRUE : FALSE;
    summaryOut.kind = rec->kind;
    summaryOut.scope = rec->scope;
    summaryOut.pointCount = rec->points.size();
    summaryOut.commandCount = rec->commands.size();
    summaryOut.metadataCount = rec->metadata.size();
    summaryOut.primitiveMetadataCount = rec->primitiveMetadata.size();
    summaryOut.selectedPrimitiveCount = rec->selectedPrimitives.size();
    summaryOut.highlightedPrimitiveCount = rec->highlightedPrimitives.size();
    summaryOut.owner = rec->owner;
    summaryOut.overlay = rec->overlay;
    if (rec->node && rec->node->isOfType(SoGroup::getClassTypeId()))
	summaryOut.childCount =
	    static_cast<size_t>(static_cast<SoGroup *>(rec->node)->getNumChildren());
    else
	summaryOut.childCount = rec->node ? 1 : 0;
    return TRUE;
}

SbBool
BObolFeatureStore::summaryOwned(const SbString &name,
				  BObolFeatureSummary &summaryOut,
				  unsigned int scopeMask,
				  const BObolFeatureOwner *owner) const
{
    summaryOut = BObolFeatureSummary();
    BObolFeatureStoreRecord *rec = this->impl->recordByName(name,
				     scopeMask, owner);
    if (!rec)
	return TRUE;

    summaryOut.exists = TRUE;
    summaryOut.visible = rec->style.hasVisible ? rec->style.visible : TRUE;
    summaryOut.realized = rec->node ? TRUE : FALSE;
    summaryOut.kind = rec->kind;
    summaryOut.scope = rec->scope;
    summaryOut.pointCount = rec->points.size();
    summaryOut.commandCount = rec->commands.size();
    summaryOut.metadataCount = rec->metadata.size();
    summaryOut.primitiveMetadataCount = rec->primitiveMetadata.size();
    summaryOut.selectedPrimitiveCount = rec->selectedPrimitives.size();
    summaryOut.highlightedPrimitiveCount = rec->highlightedPrimitives.size();
    summaryOut.owner = rec->owner;
    summaryOut.overlay = rec->overlay;
    if (rec->node && rec->node->isOfType(SoGroup::getClassTypeId()))
	summaryOut.childCount =
	    static_cast<size_t>(static_cast<SoGroup *>(rec->node)->getNumChildren());
    else
	summaryOut.childCount = rec->node ? 1 : 0;
    return TRUE;
}

SbBool
BObolFeatureStore::record(BObolFeatureHandle handle,
			    BObolFeatureRecord &recordOut) const
{
    recordOut = BObolFeatureRecord();
    BObolFeatureStoreRecord *rec = this->impl->record(handle);
    if (!rec)
	return FALSE;

    recordOut.handle = this->impl->handle(rec);
    recordOut.name = rec->name;
    recordOut.kind = rec->kind;
    recordOut.scope = rec->scope;
    recordOut.style = rec->style;
    recordOut.owner = rec->owner;
    recordOut.overlay = rec->overlay;
    recordOut.realized = rec->node ? TRUE : FALSE;
    recordOut.points = rec->points;
    recordOut.commands = rec->commands;
    recordOut.indices = rec->indices;
    recordOut.normals = rec->normals;
    recordOut.labels = rec->labels;
    recordOut.axesCenters = rec->axesCenters;
    recordOut.halfAxesSize = rec->halfAxesSize;
    recordOut.layers = rec->layers;
    recordOut.metadata = rec->metadata;
    recordOut.primitiveMetadata = rec->primitiveMetadata;
    recordOut.selectedPrimitives = rec->selectedPrimitives;
    recordOut.highlightedPrimitives = rec->highlightedPrimitives;
    recordOut.identity = rec->identity;
    recordOut.editIntentId = rec->editIntentId;
    recordOut.editIntentRole = rec->editIntentRole;
    recordOut.sourceRevision = rec->sourceRevision;
    recordOut.inputsRevision = rec->inputsRevision;
    return TRUE;
}

void
BObolFeatureStore::visitRecords(BObolFeatureRecordCallback callback,
				  void *userData,
				  unsigned int scopeMask,
				  const BObolFeatureOwner *owner) const
{
    if (!callback)
	return;

    for (std::map<uint64_t, BObolFeatureStoreRecord *>::const_iterator it =
	     this->impl->records.begin(); it != this->impl->records.end(); ++it) {
	BObolFeatureStoreRecord *rec = it->second;
	if (!rec)
	    continue;
	if (!(store_scope_bit(rec->scope) & scopeMask))
	    continue;
	if (rec->scope == BObolFeatureScope::Local &&
	    !store_owner_matches(rec->owner, owner))
	    continue;

	BObolFeatureRecord record;
	if (!this->record(this->impl->handle(rec), record))
	    continue;
	if (!callback(record, userData))
	    return;
    }
}

void
BObolFeatureStore::visitNodes(BObolFeatureNodeCallback callback,
	void *userData) const
{
    if (!callback)
	return;
    for (std::map<uint64_t, BObolFeatureStoreRecord *>::const_iterator it =
	    this->impl->records.begin(); it != this->impl->records.end(); ++it) {
	BObolFeatureStoreRecord *rec = it->second;
	if (!rec || !rec->node)
	    continue;
	if (!callback(this->impl->handle(rec), rec->node, userData))
	    return;
    }
}

SoNode *
BObolFeatureStore::node(BObolFeatureHandle handle) const
{
    BObolFeatureStoreRecord *rec = this->impl->record(handle);
    return rec ? rec->node : NULL;
}


// Local Variables:
// tab-width: 8
// mode: C++
// c-basic-offset: 4
// indent-tabs-mode: t
// c-file-style: "stroustrup"
// End:
// ex: shiftwidth=4 tabstop=8
