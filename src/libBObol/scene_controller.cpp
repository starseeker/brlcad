/*              S C E N E _ C O N T R O L L E R . C P P           
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 */

#include "common.h"
#include "scene_controller_private.h"


BObolSceneGroupPublishState::BObolSceneGroupPublishState(void) :
    intentPath(nullptr), drawMode(BOBOL_LOD_DRAW_UNKNOWN), fallbackDrawMode(BOBOL_LOD_DRAW_WIRE),
    overlayIntent(FALSE), revalidationRevision(0), visible(TRUE), selected(FALSE), highlighted(FALSE),
    lineStyle(0), lineWidth(0), transparency(0.0f), colorOverride(FALSE), color(1.0f, 1.0f, 1.0f),
    materialColorValid(FALSE), materialColor(1.0f, 1.0f, 1.0f), materialRevision(0)
{}

BObolSceneSummary::BObolSceneSummary(void) :
    valid(FALSE),
    hasRoot(FALSE),
    rootIsGroup(FALSE),
    rootChildCount(0),
    databaseSourceCount(0),
    nonDatabaseRootChildCount(0),
    structuralRevision(0),
    frameRevision(0),
    lastVisitedSourceCount(0),
    lastRealizedSourceCount(0),
    lastFailedSourceCount(0),
    lastDiagnostics("")
{
}


/* Only changed parent relations are indexed for prospective reachability. The
 * unchanged graph continues to use native parent auditors. */



class BObolSceneController::RootPublication {
public:
    RootPublication(BObolSceneController &owner, SoNode *root) : scene(owner),
	previous(owner.d->root), next(root), repository(owner.d->realizationRepository), indexes(root)
    {
	if (root) this->ownership = std::make_unique<RootOwnership>(owner, root);
	std::vector<BObolRealizationRepository::SourceMembership> memberships;
	const auto oldSources = scene_sources(owner.d->root);
	memberships.reserve(oldSources.size() + this->indexes.databaseSourceOrder.size());
	for (auto *source : oldSources) memberships.push_back({&owner, source, false});
	for (auto *source : this->indexes.databaseSourceOrder) memberships.push_back({&owner, source, true});
	this->sources = this->repository->prepareSourceMembership(memberships, this->indexes.databaseSourceOrder);
    }
    void commit() noexcept
    {
	auto &state = *this->scene.d;
	if (this->next.get()) this->next.get()->ref();
	auto *old = std::exchange(state.root, this->next.get());
	state.rootOwnership.swap(this->ownership);
	state.indexes.swap(this->indexes);
	state.databaseSourceIndexValid = TRUE;
	this->sources->commit();
	this->scene.advanceStructuralRevision();
	// The prepared reference keeps retirement outside the commit.
	if (old) old->unref();
    }
private:
    BObolSceneController &scene;
    SbModernUtils::SoNodeRef previous, next;
    std::shared_ptr<BObolRealizationRepository> repository;
    SceneIndexes indexes;
    std::unique_ptr<RootOwnership> ownership;
    std::unique_ptr<BObolRealizationRepository::SourceUpdate> sources;
};

BObolSceneController::BObolSceneController(void) : d(new Impl)
{
    this->d->realizationRepository->attachController();
}

BObolSceneController::BObolSceneController(SoNode *sceneRoot) : BObolSceneController()
{
    this->setSceneRoot(sceneRoot);
}

BObolSceneController::~BObolSceneController(void)
{
    this->d->closing = true;
    auto *old = std::exchange(this->d->root, nullptr);
    this->d->rootOwnership.reset();
    this->clearDatabaseSourceIndex();
    if (old) this->advanceStructuralRevision();
    this->d->realizationRepository->detachController(this);
    if (old) old->unref();
}

void
BObolSceneController::setSceneRoot(SoNode *sceneRoot)
{
    // A deletion observer cannot resurrect a controller being destroyed.
    if (this->d->closing || this->d->root == sceneRoot) return;
    RootPublication publication(*this, sceneRoot);
    publication.commit();
}

void
BObolSceneController::shareRealizationRepository(BObolSceneController *source)
{
    if (this->d->closing || !source || source == this || !source->d->realizationRepository ||
	this->d->realizationRepository == source->d->realizationRepository) return;
    auto previous = this->d->realizationRepository;
    auto next = source->d->realizationRepository;
    const auto sources = scene_sources(this->d->root);
    std::vector<BObolRealizationRepository::SourceMembership> memberships;
    memberships.reserve(sources.size());
    for (auto *node : sources) memberships.push_back({this, node, false});
    auto retired = previous->prepareSourceMembership(memberships, {});
    for (auto &membership : memberships) membership.present = true;
    auto attached = next->prepareSourceMembership(memberships, sources);
    if (this->d->activeRealizationAction) this->d->activeRealizationAction->stopSceneTraversal();
    this->d->realizationRepository = next;
    retired->commit(); attached->commit();
    next->attachController();
    previous->detachController(this);
}

void
BObolSceneController::clearRealizationRepository(void)
{
    auto repository = this->d->realizationRepository;
    if (!repository)
	return;
    if (this->d->activeRealizationAction)
	this->d->activeRealizationAction->stopSceneTraversal();
    repository->clear();
}

void
BObolSceneController::invalidateRealizationViewVariants(void)
{
    auto repository = this->d->realizationRepository;
    if (!repository)
	return;
    if (this->d->activeRealizationAction)
	this->d->activeRealizationAction->stopSceneTraversal();
    repository->invalidateViewVariants();
}

void
BObolSceneController::renameRealizationObject(
    const char *oldName, const char *newName)
{
    if (!oldName || !oldName[0] || !newName || !newName[0])
	return;
    const std::string oldObject = bobol_realization_cache_object_name(oldName);
    const std::string newObject = bobol_realization_cache_object_name(newName);
    if (oldObject.empty() || newObject.empty() || oldObject == newObject)
	return;
    auto repository = this->d->realizationRepository;
    if (!repository)
	return;
    if (this->d->activeRealizationAction)
	this->d->activeRealizationAction->stopSceneTraversal();
    repository->renameObject(oldObject.c_str(), newObject.c_str());
}

SoNode *
BObolSceneController::getSceneRoot(void) const
{
    return this->d->root;
}

uint64_t
BObolSceneController::getStructuralRevision(void) const
{
    return this->d->structuralRevision;
}

uint64_t
BObolSceneController::getFrameRevision(void) const
{
    return this->d->frameRevision;
}

SbBool
BObolSceneController::getSceneSummary(BObolSceneSummary &summary) const
{
    summary = BObolSceneSummary();
    summary.valid = TRUE;
    summary.hasRoot = this->d->root ? TRUE : FALSE;
    summary.structuralRevision = this->d->structuralRevision;
    summary.frameRevision = this->d->frameRevision;
    summary.lastVisitedSourceCount = this->getLastVisitedSourceCount();
    summary.lastRealizedSourceCount = this->getLastRealizedSourceCount();
    summary.lastFailedSourceCount = this->getLastFailedSourceCount();
    summary.lastDiagnostics = this->getLastDiagnostics();

    if (!this->d->root)
	return TRUE;

    summary.rootIsGroup =
	this->d->root->isOfType(SoGroup::getClassTypeId()) ? TRUE : FALSE;
    if (!summary.rootIsGroup)
	return TRUE;

    SoGroup *group = static_cast<SoGroup *>(this->d->root);
    summary.rootChildCount = group->getNumChildren();
    summary.databaseSourceCount = this->getDatabaseSourceCount();
    int rootDatabaseSourceCount = 0;
    for (int i = 0; i < group->getNumChildren(); i++) {
	SoNode *child = group->getChild(i);
	if (child && child->isOfType(SoBRLDatabaseSource::getClassTypeId()))
	    rootDatabaseSourceCount++;
    }
    summary.nonDatabaseRootChildCount =
	summary.rootChildCount - rootDatabaseSourceCount;
    return TRUE;
}

void
BObolSceneController::clearDatabaseSourceIndex(void) const
{
    SceneIndexes empty;
    this->d->indexes.swap(empty);
    this->d->databaseSourceIndexValid = FALSE;
}

void
BObolSceneController::rebuildDatabaseSourceIndex(void) const
{
    BObolPerformanceTimer timer(BOBOL_PERF_SOURCE_INDEX_REBUILD_US);
    if (timer.active()) bobol_performance_counter_add(BOBOL_PERF_SOURCE_INDEX_REBUILD_CALLS, 1);
    SceneIndexes next(this->d->root);
    this->d->indexes.swap(next);
    this->d->databaseSourceIndexValid = TRUE;
}

SoGroup *
BObolSceneController::findIndexedGroup(const char *groupPath) const
{
    if (!groupPath)
	return NULL;

    std::vector<std::string> components;
    scene_group_path_components(groupPath, components);
    if (components.empty())
	return scene_root_group(this->d->root);

    if (!this->d->databaseSourceIndexValid)
	this->rebuildDatabaseSourceIndex();

    const char *normalized = skip_leading_slash(groupPath);
    auto it = this->d->indexes.groupPathIndex.find(
		  std::string(normalized ? normalized : groupPath));
    if (it != this->d->indexes.groupPathIndex.end())
	return it->second;
    return NULL;
}

SoBRLDatabaseSource *
BObolSceneController::findIndexedDatabaseSource(const char *sourcePath) const
{
    if (!sourcePath || !sourcePath[0])
	return NULL;
    if (!this->d->databaseSourceIndexValid)
	this->rebuildDatabaseSourceIndex();

    const char *normalized = skip_leading_slash(sourcePath);
    auto it = this->d->indexes.databaseSourcePathIndex.find(
		  std::string(normalized ? normalized : sourcePath));
    if (it != this->d->indexes.databaseSourcePathIndex.end())
	return it->second;
    return NULL;
}

SbString
BObolSceneController::databaseSourceInstanceKeyForPath(
    const char *sourcePath) const
{
    SoBRLDatabaseSource *source = this->findIndexedDatabaseSource(sourcePath);
    return database_source_effective_instance_key(source);
}

SoBRLDatabaseSource *
BObolSceneController::findIndexedDatabaseSourceInstance(
    const char *sourceInstanceKey) const
{
    if (!sourceInstanceKey || !sourceInstanceKey[0])
	return NULL;
    if (!this->d->databaseSourceIndexValid)
	this->rebuildDatabaseSourceIndex();

    std::string normalizedKey = normalized_index_key(sourceInstanceKey);
    auto it = this->d->indexes.databaseSourceInstanceIndex.find(normalizedKey);
    if (it != this->d->indexes.databaseSourceInstanceIndex.end())
	return it->second;
    return NULL;
}

SoGroup *
BObolSceneController::findIndexedDatabaseSourceInstanceParent(
    const char *sourceInstanceKey) const
{
    if (!sourceInstanceKey || !sourceInstanceKey[0])
	return NULL;
    if (!this->d->databaseSourceIndexValid)
	this->rebuildDatabaseSourceIndex();

    std::string normalizedKey = normalized_index_key(sourceInstanceKey);
    auto it = this->d->indexes.databaseSourceInstanceParentIndex.find(normalizedKey);
    if (it != this->d->indexes.databaseSourceInstanceParentIndex.end())
	return it->second;
    return NULL;
}

static int
scene_retire_compact_hierarchy_descendants(BObolSceneController *scene,
	const char *compactRootInstanceKey)
{
    if (!scene)
	return 0;

    struct Source {
	SbModernUtils::SoNodeRef owner;
	SbString key;
	SbString parent;
	std::vector<size_t> ancestors;
	bool compact = false;
	bool descendant = false;
    };
    std::vector<Source> sources;
    const int sourceCount = scene->getDatabaseSourceCount();
    sources.reserve(size_t(sourceCount));
    for (int i = 0; i < sourceCount; i++) {
	SoBRLDatabaseSource *source = scene->getDatabaseSource(i);
	BObolDatabaseSourceSummary summary;
	if (!source || !source->getSummary(summary) || !summary.valid ||
	    summary.instanceKey.getLength() == 0) continue;
	sources.push_back({SbModernUtils::SoNodeRef(source), summary.instanceKey,
	    summary.parentInstanceKey, {}, bool(source->hasCompactInstanceIndex()), false});
    }
    const size_t ambiguous = std::numeric_limits<size_t>::max();
    std::unordered_map<std::string, size_t> identities;
    for (size_t i = 0; i < sources.size(); ++i) {
	auto inserted = identities.emplace(sources[i].key.getString(), i);
	if (!inserted.second) inserted.first->second = ambiguous;
    }
    size_t compactRoot = ambiguous;
    if (compactRootInstanceKey && compactRootInstanceKey[0]) {
	const auto root = identities.find(compactRootInstanceKey);
	if (root == identities.end() || root->second == ambiguous)
	    return 0;
	compactRoot = root->second;
    }

    bool found = true;
    while (found) {
	found = false;
	for (auto &source : sources) {
	    if (source.compact || source.descendant || source.parent.getLength() == 0) continue;
	    const auto parent = identities.find(source.parent.getString());
	    if (parent == identities.end() || parent->second == ambiguous) continue;
	    const auto &owner = sources[parent->second];
	    if (!owner.compact && !owner.descendant) continue;
	    source.ancestors = owner.ancestors;
	    source.ancestors.push_back(parent->second);
	    source.descendant = true;
	    found = true;
	}
    }

    const auto current = [scene](const Source &source) {
	auto *node = static_cast<SoBRLDatabaseSource *>(source.owner.get());
	return node && scene->findDatabaseSourceInstance(source.key.getString()) == node &&
	    database_source_effective_instance_key(node) == source.key &&
	    node->parentInstanceKey.getValue() == source.parent;
    };
    int retired = 0;
    for (auto target = sources.rbegin(); target != sources.rend(); ++target) {
	if (!target->descendant || !current(*target)) continue;
	if (compactRoot != ambiguous &&
	    std::find(target->ancestors.begin(), target->ancestors.end(),
		compactRoot) == target->ancestors.end())
	    continue;
	bool accepted = true;
	for (size_t ancestor : target->ancestors) {
	    const auto &owner = sources[ancestor];
	    accepted = accepted && current(owner) &&
		(!owner.compact || static_cast<SoBRLDatabaseSource *>(owner.owner.get())->hasCompactInstanceIndex());
	}
	if (accepted && scene->removeDatabaseSourceInstance(target->key.getString()) > 0) retired = 1;
    }
    return retired;
}

SbBool
BObolSceneController::realizePending(void)
{
    return this->realizePending(nullptr);
}

SbBool
BObolSceneController::realizePending(BObolSourceRealizationEffects *effects)
{
    return this->realizeSubtree(this->d->root, effects, nullptr);
}

SbBool
BObolSceneController::realizeDatabaseSourceInstance(
    const char *sourceInstanceKey,
    const BObolSourceRealizationStamp &stamp)
{
    if (!sourceInstanceKey || !sourceInstanceKey[0])
	return FALSE;
    SoBRLDatabaseSource *source =
	this->findIndexedDatabaseSourceInstance(sourceInstanceKey);
    if (!source)
	return FALSE;
    SbModernUtils::SoNodeRef sourceOwner(source);
    if (this->findIndexedDatabaseSourceInstance(sourceInstanceKey) != source ||
	!source->matchesRealizationStamp(stamp))
	return FALSE;
    return this->realizeSubtree(source, nullptr, sourceInstanceKey);
}

SbBool
BObolSceneController::realizeDatabaseSourceInstanceWireframe(
    const char *sourceInstanceKey,
    const BObolSourceRealizationStamp &stamp)
{
    if (!sourceInstanceKey || !sourceInstanceKey[0])
	return FALSE;
    SoBRLDatabaseSource *source =
	this->findIndexedDatabaseSourceInstance(sourceInstanceKey);
    if (!source)
	return FALSE;
    SbModernUtils::SoNodeRef sourceOwner(source);
    if (this->findIndexedDatabaseSourceInstance(sourceInstanceKey) != source ||
	!source->matchesRealizationStamp(stamp))
	return FALSE;
    auto publication = prepareRealizationEffects(*this, nullptr);
    return source->realizeDatabaseWireframe(nullptr, publication.get());
}

SbBool
BObolSceneController::adoptDatabaseSourceInstanceMeshLod(
    const char *sourceInstanceKey,
    const BObolSourceRealizationStamp &stamp,
    struct BObolMeshLod *lod,
    const SbVec3f &bmin,
    const SbVec3f &bmax)
{
    if (!sourceInstanceKey || !sourceInstanceKey[0] || !lod)
	return FALSE;
    SoBRLDatabaseSource *source =
	this->findIndexedDatabaseSourceInstance(sourceInstanceKey);
    if (!source)
	return FALSE;
    SbModernUtils::SoNodeRef sourceOwner(source);
    if (this->findIndexedDatabaseSourceInstance(sourceInstanceKey) != source ||
	!source->matchesRealizationStamp(stamp))
	return FALSE;
    return source->adoptMeshLod(stamp, lod, bmin, bmax) > 0 ? TRUE : FALSE;
}

SbBool
BObolSceneController::realizeSubtree(SoNode *root,
    BObolSourceRealizationEffects *effects,
    const char *compactRootInstanceKey)
{
    this->d->lastVisitedSourceCount = 0;
    this->d->lastRealizedSourceCount = 0;
    this->d->lastFailedSourceCount = 0;
    this->d->lastDiagnostics = "";

    if (!root)
	return FALSE;

    /* Callbacks may replace either owner. Keep the captured inputs alive until
     * the action and its completed progress have finished unwinding. */
    const auto repository = this->d->realizationRepository;
    SbModernUtils::SoNodeRef rootOwner(root);
    auto publication = prepareRealizationEffects(*this, effects);
    SoBRLRealizeAction action;
    action.setRealizationRepository(repository.get());
    action.setRetainRealizationCache(TRUE);
    action.publicationEffects = publication.get();

    /* Observers read the action's committed progress without a second string
     * allocation. Preserve it on every exit, including a later traversal or
     * repository failure; nested calls restore the enclosing action. */
    struct ProgressScope {
	ProgressScope(Impl &owner, SoBRLRealizeAction &current) :
	    state(owner), action(current)
	{
	    action.enclosingSceneAction = state.activeRealizationAction;
	    state.activeRealizationAction = &current;
	}
	~ProgressScope()
	{
	    state.lastVisitedSourceCount = action.getVisitedSourceCount();
	    state.lastRealizedSourceCount = action.getRealizedSourceCount();
	    state.lastFailedSourceCount = action.getFailedSourceCount();
	    state.lastDiagnostics = std::move(action.diagnostics);
	    state.activeRealizationAction = action.enclosingSceneAction;
	    action.enclosingSceneAction = nullptr;
	}
	Impl &state;
	SoBRLRealizeAction &action;
    } progress(*this->d, action);
    action.apply(rootOwner.get());
    if (!action.hasTerminated())
	(void)scene_retire_compact_hierarchy_descendants(this,
	    compactRootInstanceKey);
    return action.getFailedSourceCount() == 0;
}

void
BObolSceneController::beginSceneMutationBatch(size_t expectedDatabaseSources,
	size_t expectedGroups)
{
    if (this->d->mutationBatchDepth == 0) {
	this->d->mutationBatchStructuralRevisionPending = FALSE;
	this->d->mutationBatchFrameRevisionPending = FALSE;
	if (this->d->root && this->d->root->isOfType(SoGroup::getClassTypeId()) &&
	    !this->d->databaseSourceIndexValid)
	    this->rebuildDatabaseSourceIndex();
	if (expectedDatabaseSources > 0) {
	    this->d->indexes.databaseSourcePathIndex.reserve(
		this->d->indexes.databaseSourcePathIndex.size() + expectedDatabaseSources);
	    this->d->indexes.databaseSourcePathInstancesIndex.reserve(
		this->d->indexes.databaseSourcePathInstancesIndex.size() +
		expectedDatabaseSources);
	    this->d->indexes.databaseSourceInstanceIndex.reserve(
		this->d->indexes.databaseSourceInstanceIndex.size() +
		expectedDatabaseSources);
	    this->d->indexes.databaseSourceInstanceParentIndex.reserve(
		this->d->indexes.databaseSourceInstanceParentIndex.size() +
		expectedDatabaseSources);
	    this->d->indexes.databaseSourceOrder.reserve(
		this->d->indexes.databaseSourceOrder.size() + expectedDatabaseSources);
	    this->d->indexes.databaseSourceOrderIndex.reserve(
		this->d->indexes.databaseSourceOrderIndex.size() + expectedDatabaseSources);
	}
	if (expectedGroups > 0)
	    this->d->indexes.groupPathIndex.reserve(
		this->d->indexes.groupPathIndex.size() + expectedGroups);
    }

    this->d->mutationBatchDepth++;
}

void
BObolSceneController::endSceneMutationBatch(void)
{
    if (this->d->mutationBatchDepth <= 0)
	return;

    this->d->mutationBatchDepth--;
    if (this->d->mutationBatchDepth > 0)
	return;

    const SbBool structuralChanged =
	this->d->mutationBatchStructuralRevisionPending;
    const SbBool frameChanged =
	this->d->mutationBatchFrameRevisionPending;
    this->d->mutationBatchStructuralRevisionPending = FALSE;
    this->d->mutationBatchFrameRevisionPending = FALSE;

    if (structuralChanged) {
	bobol_identity_advance(this->d->structuralRevision);
	bobol_identity_advance(this->d->frameRevision);
    } else if (frameChanged) {
	bobol_identity_advance(this->d->frameRevision);
    }
}

SoGroup *
BObolSceneController::findGroup(const char *groupPath) const
{
    return this->findIndexedGroup(groupPath);
}

/* Reserve hash capacity and detached nodes while the old entries remain live.
 * Commit changes only the selected keys and never allocates or notifies. */




SoGroup *
BObolSceneController::ensureGroup(const char *groupPath)
{
    if (!groupPath || !scene_root_group(this->d->root)) return nullptr;
    HierarchyPublication publication(*this);
    SoGroup *target = publication.ensurePath(groupPath);
    if (!publication.changed()) return target;
    publication.prepare();
    publication.commit();
    this->advanceStructuralRevision();
    std::exception_ptr failure;
    publication.notify(failure);
    if (failure) std::rethrow_exception(failure);
    // Observers can replace, rename or remove the prepared target. Resolve
    // the canonical path again instead of returning a detached borrowed node.
    return this->findIndexedGroup(publication.path().getString());
}



int
BObolSceneController::setGroupDrawIntent(const char *groupPath, const char *intentPath,
    int drawMode, int fallbackDrawMode, SbBool overlayIntent, uint32_t revalidationRevision)
{
    SoGroup *group = this->findIndexedGroup(groupPath);
    if (!group || !group->isOfType(SoBRLSceneGroup::getClassTypeId())) return -1;
    GroupPublication publication(*this, *static_cast<SoBRLSceneGroup *>(group));
    publication.setIntent(groupPath, intentPath, drawMode, fallbackDrawMode, overlayIntent, revalidationRevision);
    return publication.publish();
}

int
BObolSceneController::setGroupDisplayState(const char *groupPath, SbBool visible,
    SbBool selected, SbBool highlighted, int lineStyle, int lineWidth, float transparency,
    SbBool colorOverride, const SbColor &color, SbBool materialColorValid,
    const SbColor &materialColor, uint32_t materialRevision)
{
    SoGroup *group = this->findIndexedGroup(groupPath);
    if (!group || !group->isOfType(SoBRLSceneGroup::getClassTypeId())) return -1;
    GroupPublication publication(*this, *static_cast<SoBRLSceneGroup *>(group));
    publication.setDisplay(visible, selected, highlighted, lineStyle, lineWidth, transparency,
	colorOverride, color, materialColorValid, materialColor, materialRevision);
    return publication.publish();
}

int
BObolSceneController::renameGroup(const char *groupPath,
				  const char *newLeafName)
{
    if (!newLeafName || !newLeafName[0] || strchr(newLeafName, '/'))
	return 0;

    std::vector<std::string> components;
    scene_group_path_components(groupPath, components);
    if (components.empty())
	return 0;

    SoGroup *parent = scene_root_group(this->d->root);
    if (!parent)
	return -1;

    for (size_t i = 0; i + 1 < components.size(); i++) {
	parent = scene_group_find_child(parent, components[i].c_str());
	if (!parent)
	    return 0;
    }

    SoGroup *target = scene_group_find_child(parent,
		      components.back().c_str());
    if (!target)
	return 0;
    if (scene_group_node_name_equal(target, newLeafName))
	return 0;
    if (scene_group_find_child(parent, newLeafName))
	return 0;

    const SbString parentPath =
	scene_group_component_path(components, components.size() - 1);
    const SbString newGroupPath =
	scene_group_append_path(parentPath, newLeafName);
    SbModernUtils::SoNodeRef retainedRoot(this->d->root), retainedTarget(target);
    if (!this->d->databaseSourceIndexValid) this->rebuildDatabaseSourceIndex();
    PreparedSceneIndex<SoGroup> groups(this->d->indexes.groupPathIndex);
    std::vector<std::unique_ptr<GroupPublication>> updates;
    PeerEffects effects(*this);
    effects.include(target, PeerEffects::Revision::Structural);
    struct Path { SoGroup *group; SbString value; };
    std::vector<Path> pending{{target, newGroupPath}};
    std::unordered_set<SoGroup *> visited;
    while (!pending.empty()) {
	Path path = std::move(pending.back()); pending.pop_back();
	if (!visited.insert(path.group).second) continue;
	if (path.group->isOfType(SoBRLSceneGroup::getClassTypeId())) {
	    auto &group = *static_cast<SoBRLSceneGroup *>(path.group);
	    groups.set(normalized_index_key(group.groupPath.getValue().getString()), nullptr);
	    groups.set(normalized_index_key(path.value.getString()), &group);
	    auto update = std::make_unique<GroupPublication>(*this, group);
	    update->setPath(path.value); update->prepare();
	    effects.include(&group, PeerEffects::Revision::Structural);
	    updates.push_back(std::move(update));
	}
	// Visit the last child first so a shared group keeps the final path of
	// the preceding recursive traversal, while preparing each object once.
	for (int i = 0; i < path.group->getNumChildren(); ++i) {
	    auto *child = path.group->getChild(i);
	    if (child->isOfType(SoGroup::getClassTypeId()))
		pending.push_back({static_cast<SoGroup *>(child), scene_child_summary_path(path.value, child)});
	}
    }
    groups.prepare();
    // setName preserves the old registry on allocation failure and sends no
    // notifications. Every remaining scene write has already been prepared.
    target->setName(SbName(newLeafName));
    for (auto &update : updates) update->commit();
    groups.commit();
    effects.commit();
    this->advanceStructuralRevision();
    for (auto &update : updates) update->restore();
    std::exception_ptr failure;
    for (auto &update : updates) update->notify(failure);
    if (failure) std::rethrow_exception(failure);
    return 1;
}



class BObolSceneController::SourceChildEffects : public BObolSourceChildEffects {
public:
    explicit SourceChildEffects(BObolSceneController &owner) : scene(owner) {}
    void stageChildOrder(SoGroup &parent, const std::vector<SoNode *> &children) override
    {
	this->orders[&parent] = children;
    }
    void stageFrameEffect(SoNode &node) override
    {
	if (std::none_of(this->frameNodes.begin(), this->frameNodes.end(),
	    [&node](const auto &current) { return current.get() == &node; }))
	    this->frameNodes.emplace_back(&node);
    }
    void prepare() override
    {
	this->publication = std::make_unique<ChildPublication>(this->scene, this->orders);
	for (const auto &entry : this->orders)
	    this->publication->includeStructuralEffect(entry.first);
	for (const auto &node : this->frameNodes) this->publication->includeEffect(node.get());
    }
    void commit() noexcept override { this->publication->commitEffects(); }
private:
    BObolSceneController &scene;
    SceneChildOrders orders;
    std::vector<SbModernUtils::SoNodeRef> frameNodes;
    std::unique_ptr<ChildPublication> publication;
};

std::unique_ptr<BObolSourceRealizationEffects>
BObolSceneController::prepareRealizationEffects(
    BObolSceneController &scene, BObolSourceRealizationEffects *downstream)
{
    class Effects : public BObolSourceRealizationEffects {
    public:
	Effects(BObolSceneController &owner, BObolSourceRealizationEffects *next) :
	    scene(owner), downstream(next) {}
	void prepare(const SoBRLDatabaseSource &source, bool realized, const SbString &diagnostic,
	    const std::vector<SoNode *> &children, const std::vector<SoNode *> &changedNodes) override
	{
	    if (realized) {
		this->peers.reset();
		this->childEffects = std::make_unique<ChildPublication>(this->scene,
		    const_cast<SoBRLDatabaseSource &>(source), children,
		    ChildPublication::Effect::Frame);
		for (auto *node : changedNodes) this->childEffects->includeEffect(node);
	    } else {
		this->childEffects.reset();
		this->peers = std::make_unique<PeerEffects>(
		    this->scene, const_cast<SoBRLDatabaseSource *>(&source));
	    }
	    if (this->downstream)
		this->downstream->prepare(source, realized, diagnostic, children, changedNodes);
	}
	void commit(bool changed) noexcept override
	{
	    if (changed) {
		if (this->childEffects) this->childEffects->commitEffects();
		else PeerEffects::frameCommitted(this->peers.get());
	    }
	    if (this->downstream) this->downstream->commit(changed);
	}
	void notify() override { if (this->downstream) this->downstream->notify(); }
    private:
	BObolSceneController &scene;
	BObolSourceRealizationEffects *downstream;
	std::unique_ptr<PeerEffects> peers;
	std::unique_ptr<ChildPublication> childEffects;
    };
    return std::make_unique<Effects>(scene, downstream);
}

int
BObolSceneController::appendChildToGroup(const char *groupPath,
	SoNode *child)
{
    if (!child)
	return -1;

    SoGroup *group = this->findIndexedGroup(groupPath);
    if (!group)
	return -1;
    if (scene_group_find_child_index(group, child) >= 0)
	return 0;

    ChildPublication publication(*this, *group, *child, true);
    return publication.publish();
}

int
BObolSceneController::removeChildFromGroup(const char *groupPath,
	SoNode *child)
{
    if (!child)
	return -1;

    SoGroup *group = this->findIndexedGroup(groupPath);
    if (!group)
	return -1;

    const int childIndex = scene_group_find_child_index(group, child);
    if (childIndex < 0)
	return 0;

    ChildPublication publication(*this, *group, *child, false);
    return publication.publish();
}

int
BObolSceneController::eraseGroupSubpath(const char *parentGroupPath,
					const char *subpath)
{
    SoGroup *parent = this->findIndexedGroup(parentGroupPath);
    if (!parent)
	return -1;

    return this->removeGroupSubpath(parent, subpath);
}

int
BObolSceneController::removeGroup(const char *groupPath)
{
    return this->removeGroupSubpath(scene_root_group(this->d->root), groupPath);
}

int
BObolSceneController::removeGroupSubpath(SoGroup *parent, const char *subpath)
{
    std::vector<std::string> components;
    scene_group_path_components(subpath, components);
    if (components.empty())
	return 0;

    if (!parent)
	return -1;

    for (size_t i = 0; i + 1 < components.size(); i++) {
	parent = scene_group_find_child(parent, components[i].c_str());
	if (!parent)
	    return 0;
    }

    SoGroup *target = scene_group_find_child(parent,
		      components.back().c_str());
    if (!target)
	return 0;

    ChildPublication publication(*this, *parent, *target, false);
    return publication.publish();
}

int
BObolSceneController::clearGroup(const char *groupPath)
{
    SoGroup *group = this->findIndexedGroup(groupPath);
    if (!group)
	return -1;

    const int removed = group->getNumChildren();
    if (removed <= 0)
	return 0;

    ChildPublication publication(*this, *group);
    return publication.publish() < 0 ? -1 : removed;
}

int
BObolSceneController::getGroupChildCount(const char *groupPath) const
{
    const SoGroup *group = this->findIndexedGroup(groupPath);
    if (!group)
	return -1;
    return group->getNumChildren();
}

int
BObolSceneController::getGroupDescendantGroupCount(
    const char *groupPath) const
{
    const SoGroup *group = this->findIndexedGroup(groupPath);
    if (!group)
	return -1;
    return count_scene_groups_recursive(group);
}

int
BObolSceneController::getGroupDatabaseSourceCount(
    const char *groupPath) const
{
    const SoGroup *group = this->findIndexedGroup(groupPath);
    if (!group)
	return -1;
    return count_database_sources_recursive(group);
}

SoNode *
BObolSceneController::findShape(const char *shapePath) const
{
    return scene_shape_find_path(this->d->root, shapePath, NULL);
}

SoGroup *
BObolSceneController::findShapeParent(const char *shapePath) const
{
    SoGroup *parent = NULL;
    (void)scene_shape_find_path(this->d->root, shapePath, &parent);
    return parent;
}

int
BObolSceneController::moveShapeToGroup(const char *shapePath,
				       const char *groupPath)
{
    SoGroup *currentParent = NULL;
    SoNode *shape = scene_shape_find_path(this->d->root, shapePath,
					  &currentParent);
    if (!shape)
	return 0;

    SoGroup *targetGroup = this->findIndexedGroup(groupPath);
    if (!targetGroup)
	return -1;
    if (targetGroup == currentParent)
	return 0;
    if (scene_group_find_child_index(targetGroup, shape) >= 0)
	return 0;

    const int currentIndex =
	scene_group_find_child_index(currentParent, shape);
    if (currentIndex < 0)
	return -1;

    return ChildPublication::moveShape(*this, *currentParent, *targetGroup, *shape);
}

int
BObolSceneController::removeShape(const char *shapePath)
{
    SoGroup *parent = NULL;
    SoNode *shape = scene_shape_find_path(this->d->root, shapePath, &parent);
    if (!shape)
	return 0;

    const int childIndex = scene_group_find_child_index(parent, shape);
    if (childIndex < 0)
	return -1;

    ChildPublication publication(*this, *parent, *shape, false);
    return publication.publish();
}

class BObolSceneController::ShapePublication {
public:
    ShapePublication(BObolSceneController &owner, SoNode &target) : scene(owner), retained(&target) {}

    template <typename Field, typename Value>
    void set(Field &field, const Value &requested)
    {
	if constexpr (std::is_same_v<Field, SoSFFloat>) {
	    if (!scene_group_float_different(field.getValue(), requested)) return;
	} else if (field.getValue() == requested) return;
	auto next = std::make_unique<Field>();
	next->enableNotify(FALSE);
	next->setValue(requested);
	const SoField *value = next.get();
	this->owned.push_back(std::move(next));
	if (this->values.prepare(field, value)) this->changes.push_back({&field, true});
    }
    int publish()
    {
	if (this->changes.empty()) return 0;
	PeerEffects effects(this->scene, this->retained.get());
	PreparedNotifications<std::vector<PublicationFieldChange>> notifications(*this->retained.get(), std::move(this->changes));
	this->values.commit();
	effects.commit();
	this->scene.advanceFrameRevision();
	notifications.restore();
	std::exception_ptr failure;
	notifications.notify(failure);
	if (failure) std::rethrow_exception(failure);
	return 1;
    }
private:
    BObolSceneController &scene;
    SbModernUtils::SoNodeRef retained;
    // Stage only requested fields: geometry and unrelated derived metadata
    // belong to their existing owners and must retain their identity.
    std::vector<std::unique_ptr<SoField>> owned;
    PreparedScalarValues values;
    std::vector<PublicationFieldChange> changes;
};

template <typename Configure>
int
BObolSceneController::publishShapeState(const char *shapePath, Configure configure)
{
    SoNode *shape = scene_shape_find_path(this->d->root, shapePath, nullptr);
    if (!shape) return -1;
    ShapePublication publication(*this, *shape);
    if (shape->isOfType(SoBRLVListShape::getClassTypeId()))
	configure(*static_cast<SoBRLVListShape *>(shape), publication);
    else
	configure(*static_cast<SoBRLMeshShape *>(shape), publication);
    return publication.publish();
}

int
BObolSceneController::setShapeDrawState(const char *shapePath,
					int drawMode,
					SbBool databaseIntent,
					SbBool overlayIntent,
					SbBool hudIntent)
{
    return this->publishShapeState(shapePath, [&](auto &shape, auto &publication) {
	publication.set(shape.drawMode, drawMode);
	publication.set(shape.databaseIntent, databaseIntent);
	publication.set(shape.overlayIntent, overlayIntent);
	publication.set(shape.hudIntent, hudIntent);
    });
}

int
BObolSceneController::setShapeDisplayState(const char *shapePath,
	SbBool visible,
	SbBool selected,
	SbBool highlighted,
	int lineStyle,
	int lineWidth,
	float transparency,
	SbBool colorOverride,
	const SbColor &color,
	SbBool materialColorValid,
	const SbColor &materialColor,
	uint32_t materialRevision)
{
    return this->publishShapeState(shapePath, [&](auto &shape, auto &publication) {
	publication.set(shape.visible, visible);
	publication.set(shape.selected, selected);
	publication.set(shape.highlighted, highlighted);
	publication.set(shape.lineStyle, lineStyle);
	publication.set(shape.lineWidth, lineWidth);
	publication.set(shape.transparency, transparency);
	publication.set(shape.colorOverride, colorOverride);
	if (!scene_group_color_equal(shape.color.getValue(), color)) publication.set(shape.color, color);
	publication.set(shape.materialColorValid, materialColorValid);
	if (!scene_group_color_equal(shape.materialColor.getValue(), materialColor)) publication.set(shape.materialColor, materialColor);
	publication.set(shape.materialRevision, materialRevision);
    });
}

int
BObolSceneController::setShapePlacementState(const char *shapePath,
	SbBool drawMatrixValid,
	const SbMatrix &drawMatrix,
	SbBool drawCenterValid,
	const SbVec3f &drawCenter,
	SbBool drawSizeValid,
	float drawSize)
{
    return this->publishShapeState(shapePath, [&](auto &shape, auto &publication) {
	publication.set(shape.drawMatrixValid, drawMatrixValid);
	if (!shape.drawMatrix.getValue().equals(drawMatrix, scene_state_tolerance)) publication.set(shape.drawMatrix, drawMatrix);
	publication.set(shape.drawCenterValid, drawCenterValid);
	if (!scene_group_vec3f_equal(shape.drawCenter.getValue(), drawCenter)) publication.set(shape.drawCenter, drawCenter);
	publication.set(shape.drawSizeValid, drawSizeValid);
	publication.set(shape.drawSize, drawSize);
    });
}

int
BObolSceneController::publishDatabaseSourceAuxiliaryLineSet(
    const char *sourcePath,
    const char *name,
    const SbVec3f *points,
    const int32_t *commands,
    int count,
    const BObolAuxiliaryLineSetDisplayState *displayState)
{
    if (!this->d->root || !this->d->root->isOfType(SoGroup::getClassTypeId()))
	return -1;

    SbString sourceInstanceKey =
	this->databaseSourceInstanceKeyForPath(sourcePath);
    if (sourceInstanceKey.getLength() == 0)
	return -1;

    return this->publishDatabaseSourceInstanceAuxiliaryLineSet(
	       sourceInstanceKey.getString(),
	       name, points, commands, count, displayState);
}

int
BObolSceneController::publishDatabaseSourceAuxiliarySourceLineSet(
    const char *sourcePath,
    const char *auxiliarySourcePath,
    const char *displayName,
    const SbVec3f *points,
    const int32_t *commands,
    int count,
    const BObolAuxiliaryLineSetDisplayState *displayState)
{
    return this->publishDatabaseSourceInstanceAuxiliarySourceLineSet(
	       sourcePath, auxiliarySourcePath, displayName, points, commands,
	       count, displayState);
}

int
BObolSceneController::publishDatabaseSourceInstanceAuxiliaryLineSet(
    const char *sourceInstanceKey,
    const char *name,
    const SbVec3f *points,
    const int32_t *commands,
    int count,
    const BObolAuxiliaryLineSetDisplayState *displayState)
{
    if (!sourceInstanceKey || !sourceInstanceKey[0] || !name || !name[0])
	return -1;

    SoBRLDatabaseSource *source =
	this->findDatabaseSourceInstance(sourceInstanceKey);
    if (!source)
	return -1;

    SourceChildEffects effects(*this);
    return source->publishAuxiliaryLineSet(name, points, commands, count, displayState, &effects);
}

int
BObolSceneController::publishDatabaseSourceInstanceAuxiliarySourceLineSet(
    const char *sourceInstanceKey,
    const char *auxiliarySourcePath,
    const char *displayName,
    const SbVec3f *points,
    const int32_t *commands,
    int count,
    const BObolAuxiliaryLineSetDisplayState *displayState)
{
    if (!sourceInstanceKey || !sourceInstanceKey[0] ||
	!auxiliarySourcePath || !auxiliarySourcePath[0])
	return -1;

    SoBRLDatabaseSource *source =
	this->findDatabaseSourceInstance(sourceInstanceKey);
    if (!source)
	return -1;

    SourceChildEffects effects(*this);
    return source->publishAuxiliarySourceLineSet(auxiliarySourcePath, displayName,
	points, commands, count, displayState, &effects);
}

int
BObolSceneController::publishDatabaseSourceExternalLineSet(
    const char *sourcePath,
    const BObolExternalLineSet &lineSet)
{
    if (!this->d->root || !this->d->root->isOfType(SoGroup::getClassTypeId()))
	return -1;

    SbString sourceInstanceKey =
	this->databaseSourceInstanceKeyForPath(sourcePath);
    if (sourceInstanceKey.getLength() == 0)
	return -1;

    return this->publishDatabaseSourceInstanceExternalLineSet(
	       sourceInstanceKey.getString(), lineSet);
}

int
BObolSceneController::publishDatabaseSourceInstanceExternalLineSet(
    const char *sourceInstanceKey,
    const BObolExternalLineSet &lineSet)
{
    if (!sourceInstanceKey || !sourceInstanceKey[0])
	return -1;

    SoBRLDatabaseSource *source =
	this->findDatabaseSourceInstance(sourceInstanceKey);
    if (!source)
	return -1;

    SourceChildEffects effects(*this);
    return source->publishExternalLineSet(lineSet, &effects);
}

int
BObolSceneController::publishDatabaseSourceInstancePrimitiveWireframe(
    const char *sourceInstanceKey,
    struct rt_db_internal *intern,
    const struct bg_tess_tol *ttol,
    const struct bn_tol *tol)
{
    if (!sourceInstanceKey || !sourceInstanceKey[0] || !intern)
	return -1;

    SoBRLDatabaseSource *source =
	this->findDatabaseSourceInstance(sourceInstanceKey);
    if (!source)
	return -1;

    SourceChildEffects effects(*this);
    return source->publishPrimitiveWireframe(intern, ttol, tol, &effects);
}

int
BObolSceneController::publishDatabaseSourceExternalPointSet(
    const char *sourcePath,
    const BObolExternalPointSet &pointSet)
{
    if (!this->d->root || !this->d->root->isOfType(SoGroup::getClassTypeId()))
	return -1;

    SbString sourceInstanceKey =
	this->databaseSourceInstanceKeyForPath(sourcePath);
    if (sourceInstanceKey.getLength() == 0)
	return -1;

    return this->publishDatabaseSourceInstanceExternalPointSet(
	       sourceInstanceKey.getString(), pointSet);
}

int
BObolSceneController::publishDatabaseSourceInstanceExternalPointSet(
    const char *sourceInstanceKey,
    const BObolExternalPointSet &pointSet)
{
    if (!sourceInstanceKey || !sourceInstanceKey[0])
	return -1;

    SoBRLDatabaseSource *source =
	this->findDatabaseSourceInstance(sourceInstanceKey);
    if (!source)
	return -1;

    SourceChildEffects effects(*this);
    return source->publishExternalPointSet(pointSet, &effects);
}

int
BObolSceneController::publishDatabaseSourceExternalTriangleMesh(
    const char *sourcePath,
    const BObolExternalTriangleMesh &triangleMesh)
{
    if (!this->d->root || !this->d->root->isOfType(SoGroup::getClassTypeId()))
	return -1;

    SbString sourceInstanceKey =
	this->databaseSourceInstanceKeyForPath(sourcePath);
    if (sourceInstanceKey.getLength() == 0)
	return -1;

    return this->publishDatabaseSourceInstanceExternalTriangleMesh(
	       sourceInstanceKey.getString(), triangleMesh);
}

int
BObolSceneController::publishDatabaseSourceInstanceExternalTriangleMesh(
    const char *sourceInstanceKey,
    const BObolExternalTriangleMesh &triangleMesh)
{
    if (!sourceInstanceKey || !sourceInstanceKey[0])
	return -1;

    SoBRLDatabaseSource *source =
	this->findDatabaseSourceInstance(sourceInstanceKey);
    if (!source)
	return -1;

    SourceChildEffects effects(*this);
    return source->publishExternalTriangleMesh(triangleMesh, &effects);
}

int
BObolSceneController::publishDatabaseSourceExternalAnnotation(
    const char *sourcePath,
    const BObolExternalAnnotation &annotation)
{
    if (!this->d->root || !this->d->root->isOfType(SoGroup::getClassTypeId()))
	return -1;

    SbString sourceInstanceKey =
	this->databaseSourceInstanceKeyForPath(sourcePath);
    if (sourceInstanceKey.getLength() == 0)
	return -1;

    return this->publishDatabaseSourceInstanceExternalAnnotation(
	       sourceInstanceKey.getString(), annotation);
}

int
BObolSceneController::publishDatabaseSourceInstanceExternalAnnotation(
    const char *sourceInstanceKey,
    const BObolExternalAnnotation &annotation)
{
    if (!sourceInstanceKey || !sourceInstanceKey[0])
	return -1;

    SoBRLDatabaseSource *source =
	this->findDatabaseSourceInstance(sourceInstanceKey);
    if (!source)
	return -1;

    SourceChildEffects effects(*this);
    return source->publishExternalAnnotation(annotation, &effects);
}

int
BObolSceneController::clearDatabaseSourceExternalPrimaryGeometry(
    const char *sourcePath)
{
    if (!this->d->root || !this->d->root->isOfType(SoGroup::getClassTypeId()))
	return -1;

    SbString sourceInstanceKey =
	this->databaseSourceInstanceKeyForPath(sourcePath);
    if (sourceInstanceKey.getLength() == 0)
	return -1;

    return this->clearDatabaseSourceInstanceExternalPrimaryGeometry(
	       sourceInstanceKey.getString());
}

int
BObolSceneController::clearDatabaseSourceInstanceExternalPrimaryGeometry(
    const char *sourceInstanceKey)
{
    if (!sourceInstanceKey || !sourceInstanceKey[0])
	return -1;

    SoBRLDatabaseSource *source =
	this->findDatabaseSourceInstance(sourceInstanceKey);
    if (!source)
	return -1;

    SourceChildEffects effects(*this);
    return source->clearExternalPrimaryGeometry(&effects);
}

int
BObolSceneController::clearDatabaseSourceAuxiliaryShapes(const char *sourcePath)
{
    if (!this->d->root || !this->d->root->isOfType(SoGroup::getClassTypeId()))
	return -1;

    SbString sourceInstanceKey =
	this->databaseSourceInstanceKeyForPath(sourcePath);
    if (sourceInstanceKey.getLength() == 0)
	return -1;

    return this->clearDatabaseSourceInstanceAuxiliaryShapes(
	       sourceInstanceKey.getString());
}

int
BObolSceneController::clearDatabaseSourceInstanceAuxiliaryShapes(
    const char *sourceInstanceKey)
{
    if (!sourceInstanceKey || !sourceInstanceKey[0])
	return -1;

    SoBRLDatabaseSource *source =
	this->findDatabaseSourceInstance(sourceInstanceKey);
    if (!source)
	return -1;

    SourceChildEffects effects(*this);
    return source->removeAuxiliaryShapes(&effects);
}

int
BObolSceneController::setShapeSourceState(const char *shapePath,
	const char *ownerSourcePath,
	uint32_t ownerSourceRevision,
	uint32_t ownerInputsRevision,
	uint32_t ownerViewRevision,
	uint32_t ownerRealizedRevision,
	uint32_t ownerRealizedSourceRevision,
	uint32_t ownerRealizedInputsRevision,
	uint32_t ownerRealizedViewRevision,
	int ownerRealizationStatus,
	const char *ownerRealizationDiagnostic,
	const char *ownerRealizationIdentity,
	SbBool ownerSourceStale,
	uint32_t ownerStaleReason)
{
    return this->publishShapeState(shapePath, [&](auto &shape, auto &publication) {
	publication.set(shape.ownerSourcePath, ownerSourcePath ? ownerSourcePath : "");
	publication.set(shape.ownerSourceRevision, ownerSourceRevision);
	publication.set(shape.ownerInputsRevision, ownerInputsRevision);
	publication.set(shape.ownerViewRevision, ownerViewRevision);
	publication.set(shape.ownerRealizedRevision, ownerRealizedRevision);
	publication.set(shape.ownerRealizedSourceRevision, ownerRealizedSourceRevision);
	publication.set(shape.ownerRealizedInputsRevision, ownerRealizedInputsRevision);
	publication.set(shape.ownerRealizedViewRevision, ownerRealizedViewRevision);
	publication.set(shape.ownerRealizationStatus, ownerRealizationStatus);
	publication.set(shape.ownerRealizationDiagnostic, ownerRealizationDiagnostic ? ownerRealizationDiagnostic : "");
	publication.set(shape.ownerRealizationIdentity, ownerRealizationIdentity ? ownerRealizationIdentity : "");
	publication.set(shape.ownerSourceStale, ownerSourceStale);
	publication.set(shape.ownerStaleReason, ownerStaleReason);
    });
}

unsigned int
BObolSceneController::getLastVisitedSourceCount(void) const
{
    return this->d->activeRealizationAction ?
	this->d->activeRealizationAction->getVisitedSourceCount() : this->d->lastVisitedSourceCount;
}

unsigned int
BObolSceneController::getLastRealizedSourceCount(void) const
{
    return this->d->activeRealizationAction ?
	this->d->activeRealizationAction->getRealizedSourceCount() : this->d->lastRealizedSourceCount;
}

unsigned int
BObolSceneController::getLastFailedSourceCount(void) const
{
    return this->d->activeRealizationAction ?
	this->d->activeRealizationAction->getFailedSourceCount() : this->d->lastFailedSourceCount;
}

const SbString &
BObolSceneController::getLastDiagnostics(void) const
{
    return this->d->activeRealizationAction ?
	this->d->activeRealizationAction->getDiagnostics() : this->d->lastDiagnostics;
}

void
BObolSceneController::advanceFrameRevision(void)
{
    if (this->d->mutationBatchDepth > 0) {
	this->d->mutationBatchFrameRevisionPending = TRUE;
	return;
    }

    bobol_identity_advance(this->d->frameRevision);
}

void
BObolSceneController::advanceStructuralRevision(SbBool stopRealizationTraversal)
{
    if (stopRealizationTraversal && this->d->activeRealizationAction)
	this->d->activeRealizationAction->stopSceneTraversal();
    if (this->d->mutationBatchDepth > 0) {
	this->d->mutationBatchStructuralRevisionPending = TRUE;
	this->d->mutationBatchFrameRevisionPending = TRUE;
	return;
    }

    bobol_identity_advance(this->d->structuralRevision);
    this->advanceFrameRevision();
}
