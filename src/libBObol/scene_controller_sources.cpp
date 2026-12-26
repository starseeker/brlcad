/*      S C E N E _ C O N T R O L L E R _ S O U R C E S . C P P   
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 */

#include "common.h"
#include "scene_controller_private.h"

SoBRLDatabaseSource *
BObolSceneController::getDatabaseSource(int index) const
{
    if (index < 0 || !this->d->root ||
	!this->d->root->isOfType(SoGroup::getClassTypeId()))
	return NULL;

    if (!this->d->databaseSourceIndexValid)
	this->rebuildDatabaseSourceIndex();
    const size_t pos = static_cast<size_t>(index);
    if (pos >= this->d->indexes.databaseSourceOrder.size())
	return NULL;
    return this->d->indexes.databaseSourceOrder[pos];
}

int
BObolSceneController::getDatabaseSourceCount(void) const
{
    if (!this->d->root || !this->d->root->isOfType(SoGroup::getClassTypeId()))
	return 0;

    if (!this->d->databaseSourceIndexValid)
	this->rebuildDatabaseSourceIndex();
    return static_cast<int>(this->d->indexes.databaseSourceOrder.size());
}

SoBRLDatabaseSource *
BObolSceneController::findDatabaseSourceRoutingId(uint64_t routingId) const
{
    if (!routingId || !this->d->root ||
	!this->d->root->isOfType(SoGroup::getClassTypeId()))
	return NULL;

    if (!this->d->databaseSourceIndexValid)
	this->rebuildDatabaseSourceIndex();
    const auto route = this->d->indexes.databaseSourceRoutingIndex.find(routingId);
    return route != this->d->indexes.databaseSourceRoutingIndex.end() ?
	route->second : NULL;
}

SoBRLDatabaseSource *
BObolSceneController::findDatabaseSource(const char *sourcePath) const
{
    if (!sourcePath || !sourcePath[0] || !this->d->root ||
	!this->d->root->isOfType(SoGroup::getClassTypeId()))
	return NULL;

    return this->findIndexedDatabaseSource(sourcePath);
}

SoBRLDatabaseSource *
BObolSceneController::findDatabaseSourceInstance(
    const char *sourceInstanceKey) const
{
    if (!sourceInstanceKey || !sourceInstanceKey[0] || !this->d->root ||
	!this->d->root->isOfType(SoGroup::getClassTypeId()))
	return NULL;

    return this->findIndexedDatabaseSourceInstance(sourceInstanceKey);
}

int
BObolSceneController::replaceDatabaseSource(const char *sourcePath,
	struct db_i *database,
	int drawMode,
	uint32_t sourceRevision)
{
    return this->replaceDatabaseSourceInstance(sourcePath, sourcePath,
	    database, drawMode, sourceRevision);
}

int
BObolSceneController::replaceDatabaseSourceInstance(
    const char *sourceInstanceKey,
    const char *sourcePath,
    struct db_i *database,
    int drawMode,
    uint32_t sourceRevision)
{
    return this->replaceDatabaseSourceInstanceRepresentation(
	       sourceInstanceKey, sourcePath, NULL, -1, database, drawMode,
	       sourceRevision);
}

int
BObolSceneController::replaceDatabaseSourceInstanceRepresentation(
    const char *sourceInstanceKey,
    const char *sourcePath,
    const char *sourceRepresentationKey,
    int sourceRepresentationMode,
    struct db_i *database,
    int drawMode,
    uint32_t sourceRevision)
{
    BObolDatabaseSourcePublishState state;
    state.sourceInstanceKey = sourceInstanceKey;
    state.sourcePath = sourcePath;
    state.sourceRepresentationKey = sourceRepresentationKey;
    state.database = database;
    state.drawMode = drawMode;
    state.representationMode = sourceRepresentationMode;
    state.sourceRevisionValid = sourceRevision ? TRUE : FALSE;
    state.sourceRevision = sourceRevision;
    return this->publishDatabaseSourceInstance(state);
}

int
BObolSceneController::renameDatabaseSource(const char *sourcePath,
	const char *newSourcePath,
	uint32_t sourceRevision)
{
    if (!this->d->root || !this->d->root->isOfType(SoGroup::getClassTypeId()))
	return -1;

    SoBRLDatabaseSource *source = this->findIndexedDatabaseSource(sourcePath);
    SbString sourceInstanceKey = database_source_effective_instance_key(source);
    if (sourceInstanceKey.getLength() == 0)
	return 0;

    return this->renameDatabaseSourceInstance(sourceInstanceKey.getString(),
	    newSourcePath,
	    newSourcePath, sourceRevision);
}

class BObolSceneController::SourceIndexPublication {
public:
    SourceIndexPublication(BObolSceneController &owner, HierarchyPublication &preparedHierarchy, SoBRLDatabaseSource &renamed, SoGroup &parent,
	const char *nextInstance, const char *nextPath, SoBRLDatabaseSource *conflict,
	SoGroup *conflictParent, int conflictIndex) :
	scene(owner), source(renamed), retainedSource(&renamed), paths(owner.d->indexes.databaseSourcePathIndex),
	instances(owner.d->indexes.databaseSourceInstanceIndex), parents(owner.d->indexes.databaseSourceInstanceParentIndex),
	groups(owner.d->indexes.groupPathIndex), hierarchy(preparedHierarchy)
    {
	auto &state = *owner.d;
	if (conflict) {
	    std::unordered_set<SoNode *> unreachable;
	    std::unordered_map<SoBRLDatabaseSource *, SoGroup *> survivingParents;
	    collectSubtree(conflict, unreachable);
	    removeReachable(state.root, nullptr, conflictParent, conflictIndex, unreachable, survivingParents);
	    // Replacing this edge must retire the conflicting instance without
	    // removing the source being renamed or leaving a duplicate identity.
	    if (unreachable.count(&renamed) || !unreachable.count(conflict)) return;
	    for (const auto &entry : survivingParents)
		this->parents.set(normalized_index_key(database_source_effective_instance_key(entry.first).getString()), entry.second);
	    for (auto *candidate : state.indexes.databaseSourceOrder)
		if (unreachable.count(candidate)) this->retired.push_back(candidate);
	    for (const auto &entry : state.indexes.groupPathIndex)
		if (unreachable.count(entry.second)) this->groups.set(entry.first, nullptr);
	    this->hierarchy.removeChild(conflictParent, conflictIndex);
	}
	this->unindexed.insert(&renamed);
	this->unindexed.insert(this->retired.begin(), this->retired.end());
	for (auto *candidate : this->unindexed) {
	    this->pathChanges.emplace(normalized_index_key(candidate->path.getValue().getString()), false);
	    const auto key = normalized_index_key(database_source_effective_instance_key(candidate).getString());
	    this->instances.set(key, nullptr);
	    this->parents.set(key, nullptr);
	}
	const auto key = normalized_index_key(nextInstance);
	this->instances.set(key, &renamed);
	this->parents.set(key, &parent);
	this->pathChanges[normalized_index_key(nextPath)] = true;
	for (const auto &entry : this->pathChanges) {
	    auto found = state.indexes.databaseSourcePathInstancesIndex.find(entry.first);
	    SoBRLDatabaseSource *last = nullptr;
	    if (found != state.indexes.databaseSourcePathInstancesIndex.end()) {
		size_t nextCount = entry.second ? 1 : 0;
		for (auto *candidate : found->second)
		    if (!this->unindexed.count(candidate)) { last = candidate; ++nextCount; }
		if (entry.second) found->second.reserve(nextCount);
	    } else if (entry.second) this->newPaths[entry.first].push_back(&renamed);
	    this->paths.set(entry.first, entry.second ? &renamed : last);
	}
	if (!this->newPaths.empty())
	    state.indexes.databaseSourcePathInstancesIndex.reserve(state.indexes.databaseSourcePathInstancesIndex.size() + this->newPaths.size());
	if (state.indexes.databaseSourceOrderIndex.find(&renamed) == state.indexes.databaseSourceOrderIndex.end()) {
	    this->newOrder.emplace(&renamed, state.indexes.databaseSourceOrder.size());
	    state.indexes.databaseSourceOrderIndex.reserve(state.indexes.databaseSourceOrderIndex.size() + 1);
	    state.indexes.databaseSourceOrder.reserve(state.indexes.databaseSourceOrder.size() + 1);
	}
	const auto route = renamed.getCompactSourceRoutingId();
	if (state.indexes.databaseSourceRoutingIndex.find(route) == state.indexes.databaseSourceRoutingIndex.end()) {
	    this->newRouting.emplace(route, &renamed);
	    state.indexes.databaseSourceRoutingIndex.reserve(state.indexes.databaseSourceRoutingIndex.size() + 1);
	}
	this->paths.prepare(); this->instances.prepare(); this->parents.prepare(); this->groups.prepare();
	this->hierarchy.effects().include(&renamed, PeerEffects::Revision::Structural);
	this->valid = true;
    }
    bool isValid() const { return this->valid; }
    static void committed(void *context) noexcept
    {
	auto &self = *static_cast<SourceIndexPublication *>(context);
	auto &state = *self.scene.d;
	self.hierarchy.commit();
	for (const auto &entry : self.pathChanges) {
	    auto found = state.indexes.databaseSourcePathInstancesIndex.find(entry.first);
	    if (found == state.indexes.databaseSourcePathInstancesIndex.end()) {
		if (entry.second) state.indexes.databaseSourcePathInstancesIndex.insert(self.newPaths.extract(entry.first));
		continue;
	    }
	    auto &values = found->second;
	    values.erase(std::remove_if(values.begin(), values.end(), [&self](SoBRLDatabaseSource *candidate) {
		return self.unindexed.count(candidate) != 0;
	    }), values.end());
	    if (entry.second) values.push_back(&self.source);
	    if (values.empty()) state.indexes.databaseSourcePathInstancesIndex.erase(found);
	}
	self.paths.commit(); self.instances.commit(); self.parents.commit(); self.groups.commit();
	for (auto *retired : self.retired) {
	    state.indexes.databaseSourceRoutingIndex.erase(retired->getCompactSourceRoutingId());
	    state.indexes.databaseSourceOrderIndex.erase(retired);
	}
	if (!self.newOrder.empty()) state.indexes.databaseSourceOrderIndex.insert(self.newOrder.extract(self.newOrder.begin()));
	if (!self.newRouting.empty()) state.indexes.databaseSourceRoutingIndex.insert(self.newRouting.extract(self.newRouting.begin()));
	auto &order = state.indexes.databaseSourceOrder;
	order.erase(std::remove_if(order.begin(), order.end(), [&self](SoBRLDatabaseSource *candidate) {
	    return self.unindexed.count(candidate) != 0;
	}), order.end());
	order.push_back(&self.source);
	for (size_t i = 0; i < order.size(); ++i) state.indexes.databaseSourceOrderIndex.find(order[i])->second = i;
	self.scene.advanceStructuralRevision();
    }
    void notify(std::exception_ptr &failure)
    {
	this->hierarchy.notify(failure);
    }
    static void collectSubtree(SoNode *node, std::unordered_set<SoNode *> &nodes)
    {
	if (!node || !nodes.insert(node).second) return;
	if (node->isOfType(SoGroup::getClassTypeId())) {
	    auto *group = static_cast<SoGroup *>(node);
	    for (int i = 0; i < group->getNumChildren(); ++i) collectSubtree(group->getChild(i), nodes);
	}
    }
private:
    static void removeReachable(SoNode *node, SoGroup *parent, SoGroup *removedParent, int removedIndex,
	std::unordered_set<SoNode *> &unreachable, std::unordered_map<SoBRLDatabaseSource *, SoGroup *> &survivingParents)
    {
	if (!node) return;
	if (node->isOfType(SoBRLDatabaseSource::getClassTypeId())) {
	    auto *source = static_cast<SoBRLDatabaseSource *>(node);
	    if (unreachable.count(node) || survivingParents.count(source)) survivingParents[source] = parent;
	}
	unreachable.erase(node);
	if (node->isOfType(SoGroup::getClassTypeId())) {
	    auto *group = static_cast<SoGroup *>(node);
	    for (int i = 0; i < group->getNumChildren(); ++i)
		if (group != removedParent || i != removedIndex)
		    removeReachable(group->getChild(i), group, removedParent, removedIndex, unreachable, survivingParents);
	}
    }
    BObolSceneController &scene;
    SoBRLDatabaseSource &source;
    SbModernUtils::SoNodeRef retainedSource;
    PreparedSceneIndex<SoBRLDatabaseSource> paths, instances;
    PreparedSceneIndex<SoGroup> parents, groups;
    std::vector<SoBRLDatabaseSource *> retired;
    std::unordered_set<SoBRLDatabaseSource *> unindexed;
    std::unordered_map<std::string, bool> pathChanges;
    decltype(SceneIndexes::databaseSourcePathInstancesIndex) newPaths;
    decltype(SceneIndexes::databaseSourceOrderIndex) newOrder;
    decltype(SceneIndexes::databaseSourceRoutingIndex) newRouting;
    HierarchyPublication &hierarchy;
    bool valid = false;
};

class BObolSceneController::SourcePublication {
public:
    SourcePublication(BObolSceneController &owner, const char *currentSourceInstanceKey,
	bool requireExisting, const BObolDatabaseSourcePublishState &state,
	const BObolSceneGroupPublishState *groupState) :
	scene(owner), key(state.sourceInstanceKey), path(state.sourcePath), sourceOwner(nullptr),
	hierarchy(owner)
    {
	const char *currentKey = currentSourceInstanceKey &&
	    currentSourceInstanceKey[0] ? currentSourceInstanceKey :
	    this->key.c_str();
	this->source = owner.findIndexedDatabaseSourceInstance(currentKey);
	if (requireExisting && !this->source) return;
	SoBRLDatabaseSource *destination =
	    owner.findIndexedDatabaseSourceInstance(this->key.c_str());
	if (destination && destination != this->source) return;
	SoGroup *parent = this->source ?
	    owner.findIndexedDatabaseSourceInstanceParent(currentKey) : nullptr;
	const bool insertion = !this->source;
	if (insertion) this->source = new SoBRLDatabaseSource;
	this->sourceOwner = SbModernUtils::SoNodeRef(this->source);
	if (!insertion && !parent) return;
	this->prepare(parent, state.targetGroupPath, groupState);
    }
    SourcePublication(BObolSceneController &owner, SoBRLDatabaseSource &candidate,
	SoGroup &parent, const char *targetGroupPath) :
	scene(owner), key(database_source_effective_instance_key(&candidate).getString()),
	path(candidate.path.getValue().getString()), sourceOwner(&candidate), source(&candidate), hierarchy(owner)
    {
	this->prepare(&parent, targetGroupPath[0] ? targetGroupPath : "/", nullptr);
    }
    bool isValid() const { return this->valid; }
    SoBRLDatabaseSource &getSource() const { return *this->source; }
    bool changesScene() const { return this->structural || (this->metadata && this->metadata->changed()); }
    bool didCommit() const { return this->published; }
    static void committed(void *context) noexcept
    {
	auto &self = *static_cast<SourcePublication *>(context);
	if (self.metadata) self.metadata->commit();
	if (self.indexes) SourceIndexPublication::committed(self.indexes.get());
	else {
	    self.hierarchy.commit();
	    self.scene.advanceFrameRevision();
	}
	self.published = true;
	// Source observers may immediately edit this group. Restore its fields
	// before returning to the source's notification phase.
	if (self.metadata) self.metadata->restore();
    }
    void notify(std::exception_ptr &failure)
    {
	if (!this->published) return;
	if (this->metadata) this->metadata->notify(failure);
	this->hierarchy.notify(failure);
    }
private:
    void prepare(SoGroup *parent, const char *targetGroupPath, const BObolSceneGroupPublishState *groupState)
    {
	if (parent && scene_group_find_child_index(parent, this->source) < 0) return;
	const bool insertion = !parent;
	auto *root = static_cast<SoGroup *>(this->scene.d->root);
	SoGroup *target = parent ? parent : root;
	if (targetGroupPath && targetGroupPath[0])
	    target = this->hierarchy.ensurePath(targetGroupPath);
	if (parent && parent != target) {
	    if (this->hierarchy.reaches(this->source, target)) return;
	    auto &previous = this->hierarchy.nextChildren(parent);
	    previous.erase(std::find(previous.begin(), previous.end(), this->source));
	}
	if (insertion || parent != target) this->hierarchy.nextChildren(target).push_back(this->source);
	this->structural = insertion || parent != target ||
	    !database_source_instance_key_equal(this->source, this->key.c_str()) ||
	    !database_source_path_equal(this->source, this->path.c_str());
	if (this->structural) {
	    this->indexes = std::make_unique<SourceIndexPublication>(this->scene, this->hierarchy, *this->source, *target,
		this->key.c_str(), this->path.c_str(), nullptr, nullptr, -1);
	    if (!this->indexes->isValid()) return;
	} else this->hierarchy.effects().include(this->source, PeerEffects::Revision::Frame);
	if (groupState) {
	    if (!target->isOfType(SoBRLSceneGroup::getClassTypeId())) return;
	    this->metadata = std::make_unique<GroupPublication>(this->scene, *static_cast<SoBRLSceneGroup *>(target));
	    this->metadata->setIntent(targetGroupPath, groupState->intentPath, groupState->drawMode,
		groupState->fallbackDrawMode, groupState->overlayIntent, groupState->revalidationRevision);
	    this->metadata->setDisplay(groupState->visible, groupState->selected, groupState->highlighted,
		groupState->lineStyle, groupState->lineWidth, groupState->transparency, groupState->colorOverride,
		groupState->color, groupState->materialColorValid, groupState->materialColor, groupState->materialRevision);
	    this->metadata->prepare();
	    if (this->metadata->changed()) this->hierarchy.effects().include(target, PeerEffects::Revision::Frame);
	}
	this->hierarchy.prepare();
	this->valid = true;
    }
    BObolSceneController &scene;
    std::string key, path;
    SbModernUtils::SoNodeRef sourceOwner;
    SoBRLDatabaseSource *source = nullptr;
    HierarchyPublication hierarchy;
    std::unique_ptr<SourceIndexPublication> indexes;
    std::unique_ptr<GroupPublication> metadata;
    bool valid = false, structural = false, published = false;
};

int
BObolSceneController::publishDatabaseSourceInstance(const BObolDatabaseSourcePublishState &state)
{
    return this->publishDatabaseSourceInstance(state, nullptr);
}

int
BObolSceneController::publishDatabaseSourceInstance(const BObolDatabaseSourcePublishState &state,
    const BObolSceneGroupPublishState *groupState)
{
    return this->publishDatabaseSourceInstanceImpl(nullptr, FALSE, state,
	groupState);
}

int
BObolSceneController::publishDatabaseSourceInstance(
    const char *currentSourceInstanceKey,
    const BObolDatabaseSourcePublishState &state,
    const BObolSceneGroupPublishState *groupState)
{
    if (!currentSourceInstanceKey || !currentSourceInstanceKey[0])
	return -1;
    return this->publishDatabaseSourceInstanceImpl(currentSourceInstanceKey,
	TRUE, state, groupState);
}

int
BObolSceneController::publishDatabaseSourceInstanceImpl(
    const char *currentSourceInstanceKey,
    SbBool requireExisting,
    const BObolDatabaseSourcePublishState &state,
    const BObolSceneGroupPublishState *groupState)
{
    BObolPerformanceTimer timer(BOBOL_PERF_SOURCE_REPLACE_US);
    if (timer.active()) bobol_performance_counter_add(BOBOL_PERF_SOURCE_REPLACE_CALLS, 1);
    if (!state.sourceInstanceKey || !state.sourceInstanceKey[0] || !state.sourcePath || !state.sourcePath[0])
	return -1;
    if (groupState && (!state.database || !state.targetGroupPath || !state.targetGroupPath[0])) return -1;
    if (!state.database)
	return this->removeDatabaseSourceInstance(requireExisting ?
	    currentSourceInstanceKey : state.sourceInstanceKey);
    if (!scene_root_group(this->d->root)) return -1;

    SourcePublication publication(*this, requireExisting ?
	currentSourceInstanceKey : state.sourceInstanceKey,
	requireExisting, state, groupState);
    if (!publication.isValid()) return -1;
    auto &source = publication.getSource();
    const uint32_t revision = state.sourceRevisionValid && state.sourceRevision ? state.sourceRevision :
	bobol_identity_successor_or_terminate(source.sourceRevision.getValue());
    int changed = 0;
    std::exception_ptr failure;
    try {
	changed = source.publishState(state, revision, SourcePublication::committed, &publication);
	if (!publication.didCommit() && publication.changesScene()) {
	    SourcePublication::committed(&publication);
	    changed = 1;
	}
    } catch (...) { failure = std::current_exception(); }
    publication.notify(failure);
    if (failure) std::rethrow_exception(failure);
    return changed;
}

int
BObolSceneController::subsumeDatabaseSourceInstances(
    const char *targetSourceInstanceKey,
    const char *const *sourceInstanceKeys,
    size_t sourceInstanceCount)
{
    if (!targetSourceInstanceKey || !targetSourceInstanceKey[0] ||
	(!sourceInstanceKeys && sourceInstanceCount) ||
	sourceInstanceCount > size_t(std::numeric_limits<int>::max()) ||
	!scene_root_group(this->d->root))
	return -1;

    SoBRLDatabaseSource *target =
	this->findIndexedDatabaseSourceInstance(targetSourceInstanceKey);
    if (!target)
	return 0;

    SceneChildOrders orders;
    std::vector<const SoBRLDatabaseSource *> sources;
    sources.reserve(sourceInstanceCount);
    std::unordered_set<SoBRLDatabaseSource *> selected;
    for (size_t i = 0; i < sourceInstanceCount; ++i) {
	const char *key = sourceInstanceKeys[i];
	if (!key || !key[0])
	    continue;
	SoBRLDatabaseSource *source =
	    this->findIndexedDatabaseSourceInstance(key);
	if (!source || source == target || !selected.insert(source).second)
	    continue;

	SoGroup *parent = this->findIndexedDatabaseSourceInstanceParent(key);
	int childIndex = parent ? scene_group_find_child_index(parent, source) : -1;
	if (!parent || childIndex < 0) {
	    parent = NULL;
	    childIndex = -1;
	    (void)find_database_source_instance_recursive(
		static_cast<SoGroup *>(this->d->root), key, &parent,
		&childIndex);
	}
	if (!parent || childIndex < 0)
	    continue;

	auto inserted = orders.emplace(parent, std::vector<SoNode *>());
	auto &children = inserted.first->second;
	if (inserted.second) {
	    children.reserve(size_t(parent->getNumChildren()));
	    for (int child = 0; child < parent->getNumChildren(); ++child)
		children.push_back(parent->getChild(child));
	}
	auto occurrence = std::find(children.begin(), children.end(), source);
	if (occurrence == children.end())
	    continue;
	children.erase(occurrence);
	sources.push_back(source);
    }
    if (sources.empty())
	return 0;

    class AdoptionEffects : public BObolSourceAdoptionEffects {
    public:
	AdoptionEffects(BObolSceneController &owner,
	    const SceneChildOrders &nextOrders, SoBRLDatabaseSource &destination) :
	    scene(owner), orders(nextOrders), target(destination)
	{}
	void prepare() override
	{
	    this->publication =
		std::make_unique<ChildPublication>(this->scene, this->orders, true);
	    this->publication->includeEffect(&this->target);
	}
	void commit() noexcept override { this->publication->commitPrepared(); }
	void notify() override
	{
	    std::exception_ptr failure;
	    this->publication->notify(failure);
	    if (failure) std::rethrow_exception(failure);
	}
    private:
	BObolSceneController &scene;
	const SceneChildOrders &orders;
	SoBRLDatabaseSource &target;
	std::unique_ptr<ChildPublication> publication;
    } effects(*this, orders, *target);

    (void)target->adoptCompactOccurrencesFrom(
	sources.data(), sources.size(), &effects);
    return static_cast<int>(sources.size());
}

namespace {

class SceneRealizationCommitWitness : public BObolSourceRealizationEffects {
public:
    explicit SceneRealizationCommitWitness(SbBool *result) : committed(result) {}
    void prepare(const SoBRLDatabaseSource &, bool, const SbString &,
	const std::vector<SoNode *> &, const std::vector<SoNode *> &) override {}
    void commit(bool changed) noexcept override
    {
	if (changed && this->committed)
	    *this->committed = TRUE;
    }
    void notify() override {}

private:
    SbBool *committed;
};

}

int
BObolSceneController::adoptDatabaseSourceInstanceRealization(
    const char *sourceInstanceKey,
    const BObolSourceRealizationStamp &stamp,
    SoBRLDatabaseSource *detached,
    SbBool authoritativeStreamDrained,
    const std::shared_ptr<BObolCompactOccurrenceStream> &stagedSourceStream,
    SbBool *publicationCommitted)
{
    if (publicationCommitted)
	*publicationCommitted = FALSE;
    if (!sourceInstanceKey || !sourceInstanceKey[0] || !detached ||
	!scene_root_group(this->d->root))
	return -1;

    SoBRLDatabaseSource *source =
	this->findIndexedDatabaseSourceInstance(sourceInstanceKey);
    if (!source || !source->matchesRealizationStamp(stamp))
	return 0;

    SbModernUtils::SoNodeRef sourceOwner(source);
    SbModernUtils::SoNodeRef detachedOwner(detached);
    SceneRealizationCommitWitness witness(publicationCommitted);
    auto effects = BObolSceneController::prepareRealizationEffects(*this,
	&witness);
    return source->adoptDetachedCompactRealization(stamp, detached,
	authoritativeStreamDrained, stagedSourceStream, effects.get());
}

int
BObolSceneController::mergeDatabaseSourceInstanceCompactOccurrences(
    const char *sourceInstanceKey,
    const BObolSourceRealizationStamp &stamp,
    const std::vector<BObolCompactOccurrence> &occurrences,
    SbBool authoritativeGeometry,
    SbBool *batchCompleted,
    size_t reserveCapacity)
{
    if (batchCompleted)
	*batchCompleted = FALSE;
    if (!sourceInstanceKey || !sourceInstanceKey[0] ||
	!scene_root_group(this->d->root))
	return -1;
    if (occurrences.empty())
	return 0;

    SoBRLDatabaseSource *source =
	this->findIndexedDatabaseSourceInstance(sourceInstanceKey);
    if (!source || !source->matchesRealizationStamp(stamp))
	return 0;

    SbModernUtils::SoNodeRef sourceOwner(source);
    PeerEffects effects(*this, source);
    return source->mergeCompactOccurrences(occurrences,
	authoritativeGeometry, PeerEffects::frameCommitted, &effects,
	batchCompleted, reserveCapacity);
}

int
BObolSceneController::certifyDatabaseSourceInstanceCompactStream(
    const char *sourceInstanceKey,
    const BObolSourceRealizationStamp &stamp,
    size_t expectedCount,
    const BObolCompactSourceProfile *profile)
{
    if (!sourceInstanceKey || !sourceInstanceKey[0] || !expectedCount ||
	(profile && !profile->isValid(expectedCount)) ||
	!scene_root_group(this->d->root))
	return -1;

    SoBRLDatabaseSource *source =
	this->findIndexedDatabaseSourceInstance(sourceInstanceKey);
    if (!source || !source->matchesRealizationStamp(stamp))
	return 0;

    SbModernUtils::SoNodeRef sourceOwner(source);
    return source->certifyCompactStream(expectedCount, profile);
}

int
BObolSceneController::publishDatabaseSourceInstanceCompactSnapshot(
    const char *sourceInstanceKey,
    const BObolSourceRealizationStamp &stamp,
    const std::vector<BObolCompactOccurrence> &occurrences,
    const SbBox3f *certifiedBounds,
    const BObolCompactSourceProfile *profile,
    SbBool *publicationCommitted)
{
    if (publicationCommitted)
	*publicationCommitted = FALSE;
    if (!sourceInstanceKey || !sourceInstanceKey[0] || occurrences.empty() ||
	(certifiedBounds && certifiedBounds->isEmpty()) ||
	(profile && (!profile->isValid() ||
	 profile->occurrenceCount > std::numeric_limits<size_t>::max())) ||
	!scene_root_group(this->d->root))
	return -1;

    SoBRLDatabaseSource *source =
	this->findIndexedDatabaseSourceInstance(sourceInstanceKey);
    if (!source || !source->matchesRealizationStamp(stamp))
	return 0;

    SbModernUtils::SoNodeRef sourceOwner(source);
    SceneRealizationCommitWitness witness(publicationCommitted);
    auto effects = BObolSceneController::prepareRealizationEffects(*this,
	&witness);
    return source->publishCompactSnapshot(stamp, occurrences,
	certifiedBounds, profile, effects.get());
}

int
BObolSceneController::renameDatabaseSourceInstance(
    const char *sourceInstanceKey,
    const char *newSourceInstanceKey,
    const char *newSourcePath,
    uint32_t sourceRevision)
{
    if (!sourceInstanceKey || !sourceInstanceKey[0] ||
	!newSourceInstanceKey || !newSourceInstanceKey[0] ||
	!newSourcePath || !newSourcePath[0])
	return -1;
    SoBRLDatabaseSource *existing = this->findDatabaseSourceInstance(sourceInstanceKey);
    if ((bu_strcmp(sourceInstanceKey, newSourceInstanceKey) == 0 ||
	 bu_strcmp(skip_leading_slash(sourceInstanceKey),
		skip_leading_slash(newSourceInstanceKey)) == 0) &&
	database_source_path_equal(existing, newSourcePath) &&
	(!sourceRevision || sourceRevision == existing->sourceRevision.getValue()))
	return 0;
    if (!this->d->root || !this->d->root->isOfType(SoGroup::getClassTypeId()))
	return -1;

    SoGroup *sourceParent = NULL;
    int sourceIndex = -1;
    SoBRLDatabaseSource *source = existing;
    if (source) {
	sourceParent = this->findIndexedDatabaseSourceInstanceParent(
			   sourceInstanceKey);
	if (sourceParent)
	    sourceIndex = scene_group_find_child_index(sourceParent, source);
    }
    if (!source || !sourceParent || sourceIndex < 0) {
	SoGroup *rootGroup = static_cast<SoGroup *>(this->d->root);
	source = find_database_source_instance_recursive(rootGroup,
		 sourceInstanceKey, &sourceParent, &sourceIndex);
    }
    if (!source || !sourceParent || sourceIndex < 0)
	return 0;

    SoGroup *conflictParent = NULL;
    int conflictIndex = -1;
    SoBRLDatabaseSource *conflict =
	this->findIndexedDatabaseSourceInstance(newSourceInstanceKey);
    if (conflict) {
	conflictParent = this->findIndexedDatabaseSourceInstanceParent(
			     newSourceInstanceKey);
	if (conflictParent)
	    conflictIndex = scene_group_find_child_index(conflictParent,
			    conflict);
    }
    if (conflict == source) conflict = nullptr;
    if (conflict && (!conflictParent || conflictIndex < 0)) return -1;
    HierarchyPublication hierarchy(*this);
    SourceIndexPublication publication(*this, hierarchy, *source, *sourceParent, newSourceInstanceKey,
	newSourcePath, conflict, conflictParent, conflictIndex);
    if (!publication.isValid()) return -1;
    hierarchy.prepare();
    int changed = 0;
    std::exception_ptr failure;
    try {
	changed = source->retargetDatabaseSourceInstance(newSourceInstanceKey, newSourcePath,
	    sourceRevision, SourceIndexPublication::committed, &publication);
    } catch (...) { failure = std::current_exception(); }
    publication.notify(failure);
    if (failure) std::rethrow_exception(failure);
    return changed;
}

static bool
scene_retarget_source_instance_key(std::string &key,
    const char *currentSourcePath, const char *newSourcePath)
{
    const std::string current = normalized_index_key(currentSourcePath);
    const std::string next = normalized_index_key(newSourcePath);
    if (key.empty() || current.empty() || next.empty())
	return false;

    size_t position = key.rfind(current);
    while (position != std::string::npos) {
	const size_t end = position + current.size();
	const bool leftBoundary = position == 0 || key[position - 1] == '/' ||
	    key[position - 1] == ':';
	const bool rightBoundary = end == key.size() || key[end] == ':';
	if (leftBoundary && rightBoundary) {
	    key.replace(position, current.size(), next);
	    return true;
	}
	if (!position)
	    break;
	position = key.rfind(current, position - 1);
    }
    return false;
}

static SoGroup *
scene_source_parent_for_node(SoGroup *root, SoBRLDatabaseSource *target)
{
    if (!root || !target)
	return nullptr;
    std::vector<SoGroup *> pending{root};
    std::unordered_set<SoGroup *> visited;
    while (!pending.empty()) {
	SoGroup *parent = pending.back();
	pending.pop_back();
	if (!visited.insert(parent).second)
	    continue;
	for (int i = 0; i < parent->getNumChildren(); ++i) {
	    SoNode *child = parent->getChild(i);
	    if (child == target)
		return parent;
	    if (child && child->isOfType(SoGroup::getClassTypeId()))
		pending.push_back(static_cast<SoGroup *>(child));
	}
    }
    return nullptr;
}

static SbString
scene_retarget_group_intent_path(const SoBRLSceneGroup &group,
    const std::string &newGroupPath)
{
    const char *intentValue = group.drawIntentPath.getValue().getString();
    const std::string intent = intentValue ? intentValue : "";
    const std::string current = normalized_index_key(
	group.groupPath.getValue().getString());
    if (intent.empty() || current.empty() || intent.size() < current.size())
	return intent.c_str();
    const size_t position = intent.size() - current.size();
    if (intent.compare(position, current.size(), current) != 0 ||
	(position && intent[position - 1] != ':' &&
	 intent[position - 1] != '/'))
	return intent.c_str();
    std::string nextIntent = intent.substr(0, position);
    nextIntent += newGroupPath;
    return nextIntent.c_str();
}

int
BObolSceneController::renameDatabaseObject(
    const char *oldObjectPath, const char *newObjectPath,
    const std::vector<SbString> &pathDerivedSourceInstanceKeys,
    uint32_t sourceRevision)
{
    if (!oldObjectPath || !oldObjectPath[0] ||
	!newObjectPath || !newObjectPath[0] ||
	!scene_root_group(this->d->root))
	return -1;

    std::string identityProbe = normalized_index_key(oldObjectPath);
    if (!bobol_database_retarget_path_components(identityProbe,
	oldObjectPath, newObjectPath))
	return 0;

    if (this->d->activeRealizationAction)
	this->d->activeRealizationAction->stopSceneTraversal();
    if (!this->d->databaseSourceIndexValid)
	this->rebuildDatabaseSourceIndex();

    std::unordered_set<std::string> pathDerivedKeys;
    pathDerivedKeys.reserve(pathDerivedSourceInstanceKeys.size());
    for (const SbString &key : pathDerivedSourceInstanceKeys) {
	const std::string normalized = normalized_index_key(key.getString());
	if (normalized.empty() || !pathDerivedKeys.insert(normalized).second ||
	    !this->findIndexedDatabaseSourceInstance(normalized.c_str()))
	    return -1;
    }

    struct SourceChange {
	SoBRLDatabaseSource *source;
	SoGroup *parent;
	std::string currentKey;
	std::string nextKey;
	std::string nextPath;
	std::string nextParentKey;
	bool identityChanged;
	std::unique_ptr<BObolSourceRenamePublication> publication;
    };
    std::vector<SourceChange> plannedSourceChanges;
    plannedSourceChanges.reserve(
	this->d->indexes.databaseSourceOrder.size());
    std::unordered_set<std::string> consumedDerivedKeys;

    SoGroup *root = static_cast<SoGroup *>(this->d->root);
    for (SoBRLDatabaseSource *source :
	 this->d->indexes.databaseSourceOrder) {
	if (!source)
	    return -1;
	const SbString effectiveKey =
	    database_source_effective_instance_key(source);
	const std::string currentKey = effectiveKey.getString();
	std::string nextPath = source->path.getValue().getString();
	const bool pathChanged = bobol_database_retarget_path_components(
	    nextPath, oldObjectPath, newObjectPath);
	std::string nextKey = currentKey;
	const std::string normalizedKey = normalized_index_key(
	    currentKey.c_str());
	if (pathChanged && pathDerivedKeys.count(normalizedKey)) {
	    if (!scene_retarget_source_instance_key(nextKey,
		    source->path.getValue().getString(), nextPath.c_str()))
		return -1;
	    consumedDerivedKeys.insert(normalizedKey);
	}
	SoGroup *parent = this->findIndexedDatabaseSourceInstanceParent(
	    currentKey.c_str());
	if (!parent || scene_group_find_child_index(parent, source) < 0)
	    parent = scene_source_parent_for_node(root, source);
	if (!parent)
	    return -1;

	plannedSourceChanges.push_back({source, parent, currentKey, nextKey,
	    nextPath, source->parentInstanceKey.getValue().getString(),
	    pathChanged, nullptr});
    }
    if (consumedDerivedKeys.size() != pathDerivedKeys.size())
	return -1;

    std::unordered_map<std::string, std::string> renamedSourceKeys;
    renamedSourceKeys.reserve(plannedSourceChanges.size());
    for (const SourceChange &change : plannedSourceChanges) {
	const std::string current = normalized_index_key(
	    change.currentKey.c_str());
	const std::string next = normalized_index_key(change.nextKey.c_str());
	if (current != next)
	    renamedSourceKeys.emplace(current, change.nextKey);
    }

    std::vector<SourceChange> sourceChanges;
    sourceChanges.reserve(plannedSourceChanges.size());
    std::unordered_map<SoBRLDatabaseSource *, size_t> sourceChangeIndex;
    sourceChangeIndex.reserve(plannedSourceChanges.size());
    for (SourceChange &change : plannedSourceChanges) {
	const std::string currentParent = normalized_index_key(
	    change.nextParentKey.c_str());
	const auto renamedParent = renamedSourceKeys.find(currentParent);
	const bool parentChanged = renamedParent != renamedSourceKeys.end();
	if (parentChanged)
	    change.nextParentKey = renamedParent->second;
	change.publication = std::make_unique<BObolSourceRenamePublication>(
	    *change.source, oldObjectPath, newObjectPath,
	    change.identityChanged ? change.nextKey.c_str() : nullptr,
	    change.identityChanged ? change.nextPath.c_str() : nullptr,
	    sourceRevision,
	    parentChanged ? change.nextParentKey.c_str() : nullptr);
	if (!change.publication->changed())
	    continue;
	sourceChangeIndex.emplace(change.source, sourceChanges.size());
	sourceChanges.push_back(std::move(change));
    }

    struct GroupChange {
	SoBRLSceneGroup *group;
	std::string nextPath;
	SbString nextIntentPath;
	SbName oldName;
	SbName nextName;
	bool nameChanged;
	std::unique_ptr<GroupPublication> publication;
    };
    std::vector<GroupChange> groupChanges;
    std::unordered_map<SoBRLSceneGroup *, std::string> nextGroupPaths;
    std::unordered_set<SoBRLSceneGroup *> visitedGroups;
    groupChanges.reserve(this->d->indexes.groupPathIndex.size());
    nextGroupPaths.reserve(this->d->indexes.groupPathIndex.size());
    visitedGroups.reserve(this->d->indexes.groupPathIndex.size());
    for (const auto &entry : this->d->indexes.groupPathIndex) {
	SoGroup *indexed = entry.second;
	if (!indexed ||
	    !indexed->isOfType(SoBRLSceneGroup::getClassTypeId()))
	    continue;
	auto *group = static_cast<SoBRLSceneGroup *>(indexed);
	if (!visitedGroups.insert(group).second)
	    continue;
	std::string nextPath = group->groupPath.getValue().getString();
	if (!bobol_database_retarget_path_components(nextPath,
		oldObjectPath, newObjectPath))
	    continue;
	const std::string currentPath = normalized_index_key(
	    group->groupPath.getValue().getString());
	const size_t currentSlash = currentPath.find_last_of('/');
	const std::string currentLeaf = currentPath.substr(
	    currentSlash == std::string::npos ? 0 : currentSlash + 1);
	const size_t nextSlash = nextPath.find_last_of('/');
	const std::string nextLeaf = nextPath.substr(
	    nextSlash == std::string::npos ? 0 : nextSlash + 1);
	const bool nameChanged = currentLeaf != nextLeaf;
	GroupChange change{group, nextPath,
	    scene_retarget_group_intent_path(*group, nextPath),
	    group->getName(),
	    SbName(nameChanged ? nextLeaf.c_str() :
		group->getName().getString()), nameChanged, nullptr};
	change.publication = std::make_unique<GroupPublication>(*this,
	    *group);
	change.publication->setPath(change.nextPath.c_str());
	change.publication->setIntentPath(change.nextIntentPath);
	change.publication->prepare();
	nextGroupPaths.emplace(group, change.nextPath);
	groupChanges.push_back(std::move(change));
    }

    if (sourceChanges.empty() && groupChanges.empty())
	return 0;
    const size_t maximumChanges = static_cast<size_t>(
	std::numeric_limits<int>::max());
    if (sourceChanges.size() > maximumChanges ||
	groupChanges.size() > maximumChanges - sourceChanges.size())
	return -1;

    struct NameReservation {
	std::string name;
	SbModernUtils::SoNodeRef node;
    };
    std::vector<NameReservation> nameReservations;
    nameReservations.reserve(groupChanges.size() * 2);
    const auto reserveName = [&nameReservations](const SbName &value) {
	const std::string name = value.getString();
	if (std::any_of(nameReservations.begin(), nameReservations.end(),
		[&name](const NameReservation &reservation) {
		    return reservation.name == name;
		}))
	    return;
	auto *sentinel = new SoSeparator;
	SbModernUtils::SoNodeRef retainedSentinel(sentinel);
	sentinel->setName(value);
	nameReservations.push_back({name, std::move(retainedSentinel)});
    };
    for (const GroupChange &change : groupChanges) {
	if (!change.nameChanged)
	    continue;
	reserveName(change.oldName);
	reserveName(change.nextName);
    }
    std::vector<GroupChange *> preparedNames;
    preparedNames.reserve(groupChanges.size());
    try {
	for (GroupChange &change : groupChanges) {
	    if (!change.nameChanged)
		continue;
	    change.group->setName(change.nextName);
	    preparedNames.push_back(&change);
	}
    } catch (...) {
	for (auto current = preparedNames.rbegin();
	     current != preparedNames.rend(); ++current)
	    (*current)->group->setName((*current)->oldName);
	throw;
    }
    for (auto current = preparedNames.rbegin();
	 current != preparedNames.rend(); ++current)
	(*current)->group->setName((*current)->oldName);

    SceneIndexes nextIndexes;
    nextIndexes.groupPathIndex.reserve(
	this->d->indexes.groupPathIndex.size());
    visitedGroups.clear();
    for (const auto &entry : this->d->indexes.groupPathIndex) {
	SoGroup *group = entry.second;
	if (!group ||
	    !group->isOfType(SoBRLSceneGroup::getClassTypeId()))
	    continue;
	auto *sceneGroup = static_cast<SoBRLSceneGroup *>(group);
	if (!visitedGroups.insert(sceneGroup).second)
	    continue;
	const auto changed = nextGroupPaths.find(sceneGroup);
	const std::string path = changed == nextGroupPaths.end() ?
	    normalized_index_key(sceneGroup->groupPath.getValue().getString()) :
	    normalized_index_key(changed->second.c_str());
	if (path.empty() || !nextIndexes.groupPathIndex.emplace(path,
		group).second)
	    return -1;
    }

    const auto &order = this->d->indexes.databaseSourceOrder;
    nextIndexes.databaseSourceOrder = order;
    nextIndexes.databaseSourceOrderIndex.reserve(order.size());
    nextIndexes.databaseSourceRoutingIndex.reserve(order.size());
    nextIndexes.databaseSourceInstanceIndex.reserve(order.size());
    nextIndexes.databaseSourceInstanceParentIndex.reserve(order.size());
    nextIndexes.databaseSourcePathIndex.reserve(order.size());
    nextIndexes.databaseSourcePathInstancesIndex.reserve(order.size());
    for (size_t i = 0; i < order.size(); ++i) {
	SoBRLDatabaseSource *source = order[i];
	const auto changed = sourceChangeIndex.find(source);
	const SourceChange *change = changed == sourceChangeIndex.end() ?
	    nullptr : &sourceChanges[changed->second];
	const std::string key = normalized_index_key(change ?
	    change->nextKey.c_str() :
	    database_source_effective_instance_key(source).getString());
	const std::string path = normalized_index_key(change ?
	    change->nextPath.c_str() : source->path.getValue().getString());
	SoGroup *parent = change ? change->parent :
	    this->findIndexedDatabaseSourceInstanceParent(key.c_str());
	if (!parent)
	    parent = scene_source_parent_for_node(root, source);
	if (key.empty() || path.empty() || !parent ||
	    !nextIndexes.databaseSourceInstanceIndex.emplace(key,
		source).second ||
	    !nextIndexes.databaseSourceInstanceParentIndex.emplace(key,
		parent).second)
	    return -1;
	nextIndexes.databaseSourcePathIndex[path] = source;
	nextIndexes.databaseSourcePathInstancesIndex[path].push_back(source);
	if (!nextIndexes.databaseSourceRoutingIndex.emplace(
		source->getCompactSourceRoutingId(), source).second)
	    return -1;
	nextIndexes.databaseSourceOrderIndex.emplace(source, i);
    }

    struct RepositoryRename {
	std::shared_ptr<BObolRealizationRepository> repository;
	std::unique_ptr<BObolRealizationRepository::ObjectRename> publication;
    };
    std::vector<RepositoryRename> repositoryRenames;
    std::unordered_set<BObolRealizationRepository *> preparedRepositories;
    std::set<BObolSceneController *> owners;
    const auto includeOwners = [&owners](SoNode *node) {
	RootOwnership::visitControllers(node, nullptr,
	    [&owners](BObolSceneController *owner) {
		owners.insert(owner);
	    });
    };
    for (const SourceChange &change : sourceChanges)
	includeOwners(change.source);
    for (const GroupChange &change : groupChanges)
	includeOwners(change.group);
    owners.insert(this);
    repositoryRenames.reserve(owners.size());
    preparedRepositories.reserve(owners.size());
    for (BObolSceneController *owner : owners) {
	if (owner->d->activeRealizationAction)
	    owner->d->activeRealizationAction->stopSceneTraversal();
	auto repository = owner->d->realizationRepository;
	if (!repository ||
	    !preparedRepositories.insert(repository.get()).second)
	    continue;
	auto publication = repository->prepareObjectRename(oldObjectPath,
	    newObjectPath);
	if (publication)
	    repositoryRenames.push_back({std::move(repository),
		std::move(publication)});
    }
    PeerEffects effects(*this);
    bool structural = !groupChanges.empty();
    for (const SourceChange &change : sourceChanges) {
	structural = structural || change.identityChanged;
	effects.include(change.source, change.identityChanged ?
	    PeerEffects::Revision::Structural : PeerEffects::Revision::Frame);
    }
    for (const GroupChange &change : groupChanges)
	effects.include(change.group, PeerEffects::Revision::Structural);

    /* The retained sentinels keep the preflighted Coin name-list capacity
     * alive, so these non-notifying assignments cannot allocate. */
    for (GroupChange &change : groupChanges) {
	if (change.nameChanged)
	    change.group->setName(change.nextName);
    }
    for (SourceChange &change : sourceChanges)
	change.publication->commit();
    for (GroupChange &change : groupChanges)
	change.publication->commit();
    for (RepositoryRename &rename : repositoryRenames)
	rename.publication->commit();
    this->d->indexes.swap(nextIndexes);
    this->d->databaseSourceIndexValid = TRUE;
    effects.commit();
    if (structural)
	this->advanceStructuralRevision();
    else
	this->advanceFrameRevision();

    for (SourceChange &change : sourceChanges)
	change.publication->restore();
    for (GroupChange &change : groupChanges)
	change.publication->restore();
    std::exception_ptr failure;
    for (SourceChange &change : sourceChanges)
	change.publication->notify(failure);
    for (GroupChange &change : groupChanges)
	change.publication->notify(failure);
    if (failure)
	std::rethrow_exception(failure);
    return static_cast<int>(sourceChanges.size() + groupChanges.size());
}

int
BObolSceneController::setDatabaseSourceState(const char *sourcePath,
	SbBool sourceRevisionValid,
	uint32_t sourceRevision,
	uint32_t inputsRevision,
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
    if (!this->d->root || !this->d->root->isOfType(SoGroup::getClassTypeId()))
	return -1;

    SbString sourceInstanceKey =
	this->databaseSourceInstanceKeyForPath(sourcePath);
    if (sourceInstanceKey.getLength() == 0)
	return -1;

    return this->setDatabaseSourceInstanceState(sourceInstanceKey.getString(),
	    sourceRevisionValid, sourceRevision, inputsRevision, visible,
	    selected, highlighted, lineStyle, lineWidth, transparency, colorOverride,
	    color, materialColorValid, materialColor, materialRevision);
}

int
BObolSceneController::setDatabaseSourceInstanceState(
    const char *sourceInstanceKey,
    SbBool sourceRevisionValid,
    uint32_t sourceRevision,
    uint32_t inputsRevision,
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
    BObolPerformanceTimer timer(BOBOL_PERF_SOURCE_STATE_US);
    if (timer.active())
	bobol_performance_counter_add(BOBOL_PERF_SOURCE_STATE_CALLS, 1);

    SoBRLDatabaseSource *source =
	this->findDatabaseSourceInstance(sourceInstanceKey);
    if (!source)
	return -1;

    PeerEffects effects(*this, source);
    return source->setDisplayState(sourceRevisionValid,
			sourceRevision, inputsRevision, visible, selected, highlighted, lineStyle,
			lineWidth, transparency, colorOverride, color, materialColorValid,
			materialColor, materialRevision, PeerEffects::frameCommitted, &effects);
}

int
BObolSceneController::setDatabaseSourceDisplayPatch(const char *sourcePath,
	const BObolDatabaseSourceDisplayPatch &patch)
{
    if (!this->d->root || !this->d->root->isOfType(SoGroup::getClassTypeId()))
	return -1;

    SbString sourceInstanceKey =
	this->databaseSourceInstanceKeyForPath(sourcePath);
    if (sourceInstanceKey.getLength() == 0)
	return -1;

    return this->setDatabaseSourceInstanceDisplayPatch(
	       sourceInstanceKey.getString(), patch);
}

int
BObolSceneController::setDatabaseSourceInstanceDisplayPatch(
    const char *sourceInstanceKey,
    const BObolDatabaseSourceDisplayPatch &patch)
{
    SoBRLDatabaseSource *source =
	this->findDatabaseSourceInstance(sourceInstanceKey);
    if (!source)
	return -1;

    PeerEffects effects(*this, source);
    return source->applyDisplayPatch(patch, PeerEffects::frameCommitted, &effects);
}

static bool
scene_group_display_patch_supported(
    const BObolDatabaseSourceDisplayPatch &patch)
{
    return !patch.selectedColorValid && !patch.highlightedColorValid &&
	!patch.ghostedColorValid;
}

static BObolDatabaseSourceDisplayPatch
scene_group_display_patch_snapshot(const SoBRLSceneGroup &group,
    const BObolDatabaseSourceDisplayPatch &requested)
{
    BObolDatabaseSourceDisplayPatch snapshot = requested;
    if (snapshot.visibleValid) snapshot.visible = group.visible.getValue();
    if (snapshot.selectedValid) snapshot.selected = group.selected.getValue();
    if (snapshot.highlightedValid)
	snapshot.highlighted = group.highlighted.getValue();
    if (snapshot.lineStyleValid) snapshot.lineStyle = group.lineStyle.getValue();
    if (snapshot.lineWidthValid) snapshot.lineWidth = group.lineWidth.getValue();
    if (snapshot.transparencyValid)
	snapshot.transparency = group.transparency.getValue();
    if (snapshot.colorOverrideValid)
	snapshot.colorOverride = group.colorOverride.getValue();
    if (snapshot.colorValid) snapshot.color = group.color.getValue();
    return snapshot;
}

static bool
scene_group_display_patch_matches(const SoBRLSceneGroup &group,
    const BObolDatabaseSourceDisplayPatch &snapshot)
{
    return (!snapshot.visibleValid ||
	group.visible.getValue() == snapshot.visible) &&
	(!snapshot.selectedValid ||
	 group.selected.getValue() == snapshot.selected) &&
	(!snapshot.highlightedValid ||
	 group.highlighted.getValue() == snapshot.highlighted) &&
	(!snapshot.lineStyleValid ||
	 group.lineStyle.getValue() == snapshot.lineStyle) &&
	(!snapshot.lineWidthValid ||
	 group.lineWidth.getValue() == snapshot.lineWidth) &&
	(!snapshot.transparencyValid ||
	 !scene_group_float_different(group.transparency.getValue(),
	     snapshot.transparency)) &&
	(!snapshot.colorOverrideValid ||
	 group.colorOverride.getValue() == snapshot.colorOverride) &&
	(!snapshot.colorValid ||
	 scene_group_color_equal(group.color.getValue(), snapshot.color));
}

int
BObolSceneController::applyPresentationTransaction(
    const BObolScenePresentationTransaction &transaction)
{
    struct SourceTarget {
	SbModernUtils::SoNodeRef owner;
	SbString key;
	BObolDatabaseSourcePresentationPatch patch;
	uint64_t cadRevision;
	SbUniqueId nodeId;
    };
    struct GroupTarget {
	SbModernUtils::SoNodeRef owner;
	SbString path;
	BObolDatabaseSourceDisplayPatch requested;
	BObolDatabaseSourceDisplayPatch snapshot;
    };

    std::vector<SourceTarget> sources;
    std::vector<GroupTarget> groups;
    std::set<std::string> sourceKeys;
    std::set<std::string> groupPaths;
    sources.reserve(transaction.sources.size());
    groups.reserve(transaction.groups.size());

    for (const auto &requested : transaction.sources) {
	const std::string key = normalized_index_key(
	    requested.sourceInstanceKey.getString());
	if (key.empty() || !sourceKeys.insert(key).second)
	    return -1;
	if (!SoBRLDatabaseSource::presentationPatchValid(
		requested.presentation))
	    return -1;
	auto *source = this->findDatabaseSourceInstance(key.c_str());
	if (!source) {
	    if (requested.expectedStamp.isValid())
		continue;
	    return -1;
	}
	if (requested.expectedStamp.isValid() &&
		!source->matchesPresentationStamp(requested.expectedStamp))
	    continue;
	sources.push_back({SbModernUtils::SoNodeRef(source), key.c_str(),
	    requested.presentation, source->cadBatchRevisionGet(),
	    source->getNodeId()});
    }

    for (const auto &requested : transaction.groups) {
	const std::string path = normalized_index_key(
	    requested.groupPath.getString());
	if (path.empty() || !groupPaths.insert(path).second ||
	    !scene_group_display_patch_supported(requested.display))
	    return -1;
	SoGroup *node = this->findGroup(path.c_str());
	if (!node || !node->isOfType(SoBRLSceneGroup::getClassTypeId()))
	    return -1;
	auto *group = static_cast<SoBRLSceneGroup *>(node);
	groups.push_back({SbModernUtils::SoNodeRef(group), path.c_str(),
	    requested.display,
	    scene_group_display_patch_snapshot(*group, requested.display)});
    }

    int changed = 0;
    for (auto &target : sources) {
	auto *source = static_cast<SoBRLDatabaseSource *>(target.owner.get());
	if (this->findDatabaseSourceInstance(target.key.getString()) != source ||
	    source->cadBatchRevisionGet() != target.cadRevision ||
	    source->getNodeId() != target.nodeId)
	    continue;
	PeerEffects effects(*this, source);
	const int result = source->applyPresentationPatch(target.patch,
	    PeerEffects::frameCommitted, &effects);
	if (result < 0)
	    throw std::logic_error(
		"validated source presentation patch was rejected");
	if (result > 0)
	    ++changed;
    }

    for (auto &target : groups) {
	auto *group = static_cast<SoBRLSceneGroup *>(target.owner.get());
	if (this->findGroup(target.path.getString()) != group ||
	    !scene_group_display_patch_matches(*group, target.snapshot))
	    continue;
	GroupPublication publication(*this, *group);
	publication.setDisplayPatch(target.requested);
	if (publication.publish() > 0)
	    ++changed;
    }
    return changed;
}

int
BObolSceneController::setDatabaseSourceInstanceCompactDisplayStateForPath(
    const char *sourceInstanceKey, const char *path,
    SbBool includeDescendants,
    int visibleValid, SbBool visible,
    int selectedValid, SbBool selected,
    int highlightedValid, SbBool highlighted)
{
    SoBRLDatabaseSource *source =
	this->findDatabaseSourceInstance(sourceInstanceKey);
    if (!source)
	return -1;
    SbModernUtils::SoNodeRef sourceOwner(source);
    PeerEffects effects(*this, source);
    return source->setCompactInstanceDisplayStateForPath(path,
	includeDescendants, visibleValid, visible, selectedValid, selected,
	highlightedValid, highlighted, PeerEffects::frameCommitted, &effects);
}

int
BObolSceneController::setDatabaseSourceInstanceCompactVisibilityFrontier(
    const char *sourceInstanceKey, const std::vector<SbString> &paths)
{
    SoBRLDatabaseSource *source =
	this->findDatabaseSourceInstance(sourceInstanceKey);
    if (!source)
	return -1;
    SbModernUtils::SoNodeRef sourceOwner(source);
    PeerEffects effects(*this, source);
    return source->setCompactInstanceVisibilityFrontier(paths,
	PeerEffects::frameCommitted, &effects);
}

int
BObolSceneController::setDatabaseSourceInstanceCompactVisibilityOverrides(
    const char *sourceInstanceKey, const std::vector<SbString> &paths,
    const std::vector<SbBool> &states)
{
    SoBRLDatabaseSource *source =
	this->findDatabaseSourceInstance(sourceInstanceKey);
    if (!source)
	return -1;
    SbModernUtils::SoNodeRef sourceOwner(source);
    PeerEffects effects(*this, source);
    return source->setCompactInstanceVisibilityOverrides(paths, states,
	PeerEffects::frameCommitted, &effects);
}

int
BObolSceneController::clearDatabaseSourceInstanceCompactVisibilityFrontier(
    const char *sourceInstanceKey)
{
    SoBRLDatabaseSource *source =
	this->findDatabaseSourceInstance(sourceInstanceKey);
    if (!source)
	return -1;
    SbModernUtils::SoNodeRef sourceOwner(source);
    PeerEffects effects(*this, source);
    return source->clearCompactInstanceVisibilityFrontier(
	PeerEffects::frameCommitted, &effects);
}

int
BObolSceneController::syncDatabaseSourceInstanceCompactSelectedPaths(
    const char *sourceInstanceKey, const std::vector<SbString> &paths)
{
    SoBRLDatabaseSource *source =
	this->findDatabaseSourceInstance(sourceInstanceKey);
    if (!source)
	return -1;
    SbModernUtils::SoNodeRef sourceOwner(source);
    PeerEffects effects(*this, source);
    return source->syncCompactInstanceSelectedPaths(paths,
	PeerEffects::frameCommitted, &effects);
}

int
BObolSceneController::applyDatabaseSourceInstanceCompactSelectionDelta(
    const char *sourceInstanceKey, const std::vector<SbString> &addedPaths,
    const std::vector<SbString> &removedPaths)
{
    SoBRLDatabaseSource *source =
	this->findDatabaseSourceInstance(sourceInstanceKey);
    if (!source)
	return -1;
    SbModernUtils::SoNodeRef sourceOwner(source);
    PeerEffects effects(*this, source);
    return source->applyCompactInstanceSelectionDelta(addedPaths,
	removedPaths, PeerEffects::frameCommitted, &effects);
}

int
BObolSceneController::setDatabaseSourceDisplayName(const char *sourcePath,
	const char *displayName)
{
    if (!this->d->root || !this->d->root->isOfType(SoGroup::getClassTypeId()))
	return -1;

    SbString sourceInstanceKey =
	this->databaseSourceInstanceKeyForPath(sourcePath);
    if (sourceInstanceKey.getLength() == 0)
	return -1;

    return this->setDatabaseSourceInstanceDisplayName(
	       sourceInstanceKey.getString(),
	       displayName);
}

int
BObolSceneController::setDatabaseSourceInstanceDisplayName(
    const char *sourceInstanceKey,
    const char *displayName)
{
    SoBRLDatabaseSource *source =
	this->findDatabaseSourceInstance(sourceInstanceKey);
    if (!source)
	return -1;

    PeerEffects effects(*this, source);
    return source->setDisplayNameState(displayName, PeerEffects::frameCommitted, &effects);
}

int
BObolSceneController::setDatabaseSourceDrawMode(const char *sourcePath,
	int drawMode)
{
    if (!this->d->root || !this->d->root->isOfType(SoGroup::getClassTypeId()))
	return -1;

    SbString sourceInstanceKey =
	this->databaseSourceInstanceKeyForPath(sourcePath);
    if (sourceInstanceKey.getLength() == 0)
	return -1;

    return this->setDatabaseSourceInstanceDrawMode(
	       sourceInstanceKey.getString(), drawMode);
}

int
BObolSceneController::setDatabaseSourcesEvaluatedRegionForPath(SoBRLDatabaseSource *const *sources,
    size_t count, const char *path, SbBool evaluated)
{
    if (!count)
	return 0;
    if (!sources)
	return -1;
    const SbString query(path ? path : "");
    struct Target {
	SbModernUtils::SoNodeRef owner;
	SbString key;
	uint64_t revision;
	SbUniqueId nodeId;
    };
    std::vector<Target> targets;
    targets.reserve(count);
    for (size_t i = 0; i < count; ++i) {
	auto *source = sources[i];
	const SbString key = database_source_effective_instance_key(source);
	if (!source || this->findDatabaseSourceInstance(key.getString()) != source)
	    return -1;
	targets.push_back({SbModernUtils::SoNodeRef(source), key,
	    source->cadBatchRevisionGet(), source->getNodeId()});
    }
    int changed = 0;
    for (auto &target : targets) {
	auto *source = static_cast<SoBRLDatabaseSource *>(target.owner.get());
	if (this->findDatabaseSourceInstance(target.key.getString()) != source ||
	    source->cadBatchRevisionGet() != target.revision || source->getNodeId() != target.nodeId)
	    continue;
	PeerEffects effects(*this, source);
	if (source->setEvaluatedRegionForPath(query.getString(), evaluated, PeerEffects::frameCommitted, &effects) > 0)
	    ++changed;
    }
    return changed;
}

int
BObolSceneController::setDatabaseSourceInstanceDrawMode(const char *sourceInstanceKey, int drawMode)
{
    SoBRLDatabaseSource *source = this->findDatabaseSourceInstance(sourceInstanceKey);
    if (!source) return -1;

    const int mode = drawMode == SoBRLDatabaseSource::SHADED ? SoBRLDatabaseSource::SHADED : SoBRLDatabaseSource::WIREFRAME;
    int representation = source->representationMode.getValue();
    const char *key = source->representationKey.getValue().getString();
    if (representation == SoBRLDatabaseSource::REPRESENTATION_DEFAULT ||
	representation == SoBRLDatabaseSource::REPRESENTATION_WIRE ||
	representation == SoBRLDatabaseSource::REPRESENTATION_SHADED) {
	representation = mode == SoBRLDatabaseSource::SHADED ?
	    SoBRLDatabaseSource::REPRESENTATION_SHADED : SoBRLDatabaseSource::REPRESENTATION_WIRE;
	if (!key[0]) key = source->instanceKey.getValue().getLength() ?
	    source->instanceKey.getValue().getString() : source->path.getValue().getString();
    }
    PeerEffects effects(*this, source);
    return source->publishDrawRepresentationState(mode, key, representation,
	SoBRLDatabaseSource::ConfigurationIntent::Draw, PeerEffects::frameCommitted, &effects);
}

int
BObolSceneController::setDatabaseSourceInstanceRepresentation(const char *sourceInstanceKey,
    const char *sourceRepresentationKey, int sourceRepresentationMode)
{
    SoBRLDatabaseSource *source = this->findDatabaseSourceInstance(sourceInstanceKey);
    if (!source) return -1;
    PeerEffects effects(*this, source);
    return source->publishDrawRepresentationState(source->drawMode.getValue(), sourceRepresentationKey,
	sourceRepresentationMode, SoBRLDatabaseSource::ConfigurationIntent::Representation, PeerEffects::frameCommitted, &effects);
}

int
BObolSceneController::setDatabaseSourceMaterialPolicy(const char *sourcePath,
	int materialPolicy)
{
    if (!this->d->root || !this->d->root->isOfType(SoGroup::getClassTypeId()))
	return -1;

    SbString sourceInstanceKey =
	this->databaseSourceInstanceKeyForPath(sourcePath);
    if (sourceInstanceKey.getLength() == 0)
	return -1;

    return this->setDatabaseSourceInstanceMaterialPolicy(
	       sourceInstanceKey.getString(),
	       materialPolicy);
}

int
BObolSceneController::setDatabaseSourceInstanceMaterialPolicy(
    const char *sourceInstanceKey,
    int materialPolicy)
{
    SoBRLDatabaseSource *source =
	this->findDatabaseSourceInstance(sourceInstanceKey);
    if (!source)
	return -1;

    PeerEffects effects(*this, source);
    return source->setMaterialPolicyState(materialPolicy, PeerEffects::frameCommitted, &effects);
}

int
BObolSceneController::applyDatabaseSourceInstanceDrawMetadata(const char *sourceInstanceKey,
    const BObolDrawMetadataRecord &metadata, const char *path)
{
    if (!metadata.directoryFound)
	return -1;
    auto *source = this->findDatabaseSourceInstance(sourceInstanceKey);
    if (!source)
	return -1;
    constexpr float colorMaximum = 255.0f;
    const SbColor color = metadata.hasColor ? SbColor(metadata.color[0] / colorMaximum,
	metadata.color[1] / colorMaximum, metadata.color[2] / colorMaximum) : SbColor(1, 1, 1);
    const SbString shader(metadata.hasShader ? metadata.shader : "");
    const int region = metadata.hasRegionId ? metadata.regionId : 0;
    const int air = metadata.hasAircode ? metadata.aircode : 0;
    const int material = metadata.hasMaterialId ? metadata.materialId : 0;
    const int los = metadata.hasLos ? metadata.los : 0;
    PeerEffects effects(*this, source);
    if (path && source->hasCompactInstanceIndex())
	return source->setCompactInstanceMetadataForPath(path, TRUE, region, air, material, los,
	    metadata.hasColor ? TRUE : FALSE, color, shader, PeerEffects::frameCommitted, &effects);
    return source->setDatabaseMetadataState(TRUE, region, air, material, los,
	metadata.hasColor ? TRUE : FALSE, color, shader, PeerEffects::frameCommitted, &effects);
}

bool
BObolSceneController::databaseSourcePublicationAccepted(SoBRLDatabaseSource *source, void *context)
{
    auto &scene = *static_cast<BObolSceneController *>(context);
    return source && scene.findDatabaseSourceInstance(database_source_effective_instance_key(source).getString()) == source;
}

int
BObolSceneController::refreshDatabaseSourceInstanceMaterialColorFromDatabase(
    const char *sourceInstanceKey,
    uint32_t materialRevision,
    struct db_i *overrideDbip)
{
    SoBRLDatabaseSource *source =
	this->findDatabaseSourceInstance(sourceInstanceKey);
    if (!source)
	return -1;

    PeerEffects effects(*this, source);
    return source->refreshMaterialColorFromDatabase(materialRevision, overrideDbip,
	PeerEffects::frameCommitted, &effects);
}

int
BObolSceneController::refreshDatabaseSourceMaterialColorsFromDatabase(
    uint32_t materialRevision,
    struct db_i *overrideDbip)
{
    if (!this->d->root || !this->d->root->isOfType(SoGroup::getClassTypeId()))
	return -1;

    const int sourceCount = this->getDatabaseSourceCount();
    std::vector<SoBRLDatabaseSource *> sources;
    sources.reserve(static_cast<size_t>(sourceCount));
    for (int i = 0; i < sourceCount; i++) {
	SoBRLDatabaseSource *source = this->getDatabaseSource(i);
	if (source)
	    sources.push_back(source);
    }
    auto *database = overrideDbip;
    if (!database && !sources.empty())
	database = sources.front()->getDatabase();
    if (!database && !sources.empty())
	return -1;
    return this->refreshDatabaseSourcesMaterialColorsFromDatabase(sources.data(), sources.size(),
	materialRevision, database);
}

int
BObolSceneController::refreshDatabaseSourcesMaterialColorsFromDatabase(SoBRLDatabaseSource *const *sources,
    size_t count, uint32_t materialRevision, struct db_i *overrideDbip)
{
    if (!count)
	return 0;
    if (!sources)
	return -1;
    for (size_t i = 0; i < count; ++i)
	if (!databaseSourcePublicationAccepted(sources[i], this))
	    return -1;
    struct TargetEffects {
	BObolSceneController &scene;
	std::unique_ptr<PeerEffects> current;
    } effects{*this, nullptr};
    const auto accepted = [](SoBRLDatabaseSource *source, void *context) {
	auto &state = *static_cast<TargetEffects *>(context);
	if (!databaseSourcePublicationAccepted(source, &state.scene)) return false;
	// The sweep accepts each target after the preceding target's callbacks.
	// Prepare only its current owners, preserving completed-prefix effects.
	state.current = std::make_unique<PeerEffects>(state.scene, source);
	return true;
    };
    const auto committed = [](void *context) noexcept {
	PeerEffects::frameCommitted(static_cast<TargetEffects *>(context)->current.get());
    };
    return SoBRLDatabaseSource::refreshMaterialColors(sources, count, materialRevision, overrideDbip,
	committed, &effects, accepted);
}

int
BObolSceneController::setDatabaseSourcePlacementState(const char *sourcePath,
	SbBool drawMatrixValid,
	const SbMatrix &drawMatrix,
	SbBool drawCenterValid,
	const SbVec3f &drawCenter,
	SbBool drawSizeValid,
	float drawSize)
{
    if (!this->d->root || !this->d->root->isOfType(SoGroup::getClassTypeId()))
	return -1;

    SbString sourceInstanceKey =
	this->databaseSourceInstanceKeyForPath(sourcePath);
    if (sourceInstanceKey.getLength() == 0)
	return -1;

    return this->setDatabaseSourceInstancePlacementState(
	       sourceInstanceKey.getString(),
	       drawMatrixValid, drawMatrix, drawCenterValid, drawCenter,
	       drawSizeValid, drawSize);
}

int
BObolSceneController::setDatabaseSourceInstancePlacementState(
    const char *sourceInstanceKey,
    SbBool drawMatrixValid,
    const SbMatrix &drawMatrix,
    SbBool drawCenterValid,
    const SbVec3f &drawCenter,
    SbBool drawSizeValid,
    float drawSize)
{
    SoBRLDatabaseSource *source =
	this->findDatabaseSourceInstance(sourceInstanceKey);
    if (!source)
	return -1;

    PeerEffects effects(*this, source);
    return source->setPlacementState(drawMatrixValid,
	drawMatrix, drawCenterValid, drawCenter, drawSizeValid, drawSize,
	PeerEffects::frameCommitted, &effects);
}

int
BObolSceneController::setDatabaseSourceInstanceHierarchyState(
    const char *sourceInstanceKey,
    const char *parentInstanceKey,
    uint32_t occurrenceIndex,
    int booleanOperation)
{
    SoBRLDatabaseSource *source =
	this->findDatabaseSourceInstance(sourceInstanceKey);
    if (!source)
	return -1;

    PeerEffects effects(*this, source);
    return source->setHierarchyState(parentInstanceKey, occurrenceIndex, booleanOperation,
	PeerEffects::frameCommitted, &effects);
}

int
BObolSceneController::setDatabaseSourceBoundsState(const char *sourcePath,
	SbBool boundsValid,
	const SbVec3f &boundsMin,
	const SbVec3f &boundsMax,
	SbBool boundsExact)
{
    if (!this->d->root || !this->d->root->isOfType(SoGroup::getClassTypeId()))
	return -1;

    SbString sourceInstanceKey =
	this->databaseSourceInstanceKeyForPath(sourcePath);
    if (sourceInstanceKey.getLength() == 0)
	return -1;

    return this->setDatabaseSourceInstanceBoundsState(
	       sourceInstanceKey.getString(), boundsValid,
	       boundsMin, boundsMax, boundsExact);
}

int
BObolSceneController::setDatabaseSourceInstanceBoundsState(
    const char *sourceInstanceKey,
    SbBool boundsValid,
    const SbVec3f &boundsMin,
    const SbVec3f &boundsMax,
    SbBool boundsExact,
    SbBool *publicationCommitted)
{
    if (publicationCommitted)
	*publicationCommitted = FALSE;
    SoBRLDatabaseSource *source =
	this->findDatabaseSourceInstance(sourceInstanceKey);
    if (!source)
	return -1;

    PeerEffects effects(*this, source);
    struct CommitWitness {
	PeerEffects &effects;
	SbBool *committed;
	static void publish(void *context) noexcept
	{
	    auto &self = *static_cast<CommitWitness *>(context);
	    PeerEffects::frameCommitted(&self.effects);
	    if (self.committed)
		*self.committed = TRUE;
	}
    } witness{effects, publicationCommitted};
    return source->setSourceBoundsState(boundsValid, boundsMin, boundsMax, boundsExact,
	CommitWitness::publish, &witness);
}

int
BObolSceneController::markDatabaseSourceStale(const char *sourcePath,
	uint32_t staleReason)
{
    if (!this->d->root || !this->d->root->isOfType(SoGroup::getClassTypeId()))
	return -1;

    SbString sourceInstanceKey =
	this->databaseSourceInstanceKeyForPath(sourcePath);
    if (sourceInstanceKey.getLength() == 0)
	return -1;

    return this->markDatabaseSourceInstanceStale(sourceInstanceKey.getString(),
	    staleReason);
}

int
BObolSceneController::markDatabaseSourceInstanceStale(
    const char *sourceInstanceKey,
    uint32_t staleReason)
{
    SoBRLDatabaseSource *source =
	this->findDatabaseSourceInstance(sourceInstanceKey);
    if (!source)
	return -1;

    if (!staleReason)
	staleReason = SoBRLDatabaseSource::STALE_SOURCE;

    if (this->d->realizationRepository) {
	if (staleReason & (SoBRLDatabaseSource::STALE_DATABASE |
		SoBRLDatabaseSource::STALE_INPUTS |
		SoBRLDatabaseSource::STALE_TESSELLATION)) {
	    this->d->realizationRepository->clear();
	} else if (staleReason & SoBRLDatabaseSource::STALE_VIEW) {
	    this->d->realizationRepository->invalidateViewVariants();
	} else if (staleReason & SoBRLDatabaseSource::STALE_SOURCE) {
	    const char *path = source->path.getValue().getString();
	    const char *name = path ? strrchr(path, '/') : NULL;
	    name = name && name[1] ? name + 1 : path;
	    struct directory *dp = source->getDatabase() && name && name[0] ?
		db_lookup(source->getDatabase(), name, LOOKUP_QUIET) : NULL;
	    if (dp && !(dp->d_flags & RT_DIR_COMB))
		this->d->realizationRepository->invalidateObject(name);
	}
    }

    uint32_t nextSourceRevision = source->sourceRevision.getValue();
    if (staleReason & (SoBRLDatabaseSource::STALE_SOURCE |
		       SoBRLDatabaseSource::STALE_DATABASE))
	bobol_identity_advance(nextSourceRevision);

    const uint32_t nextReason =
	source->staleReason.getValue() | staleReason;
    const int changed =
	source->sourceRevision.getValue() != nextSourceRevision ||
	!source->stale.getValue() ||
	source->staleReason.getValue() != nextReason ||
	source->realizationStatus.getValue() != SoBRLDatabaseSource::UNREALIZED ||
	source->realizationDiagnostic.getValue().getLength() > 0;
    if (!changed)
	return 0;

    PeerEffects effects(*this, source);
    return source->publishStaleState(staleReason, nextSourceRevision,
	PeerEffects::frameCommitted, &effects);
}

int
BObolSceneController::refreshDatabaseSourceInstanceObject(
    const char *sourceInstanceKey, const char *objectPath,
    uint32_t sourceRevision)
{
    SoBRLDatabaseSource *source =
	this->findDatabaseSourceInstance(sourceInstanceKey);
    if (!source)
	source = this->findDatabaseSource(sourceInstanceKey);
    if (!source)
	return -1;
    if (this->d->realizationRepository && objectPath && objectPath[0]) {
	const char *name = strrchr(objectPath, '/');
	name = name && name[1] ? name + 1 : objectPath;
	struct directory *dp = source->getDatabase() && name[0] ?
	    db_lookup(source->getDatabase(), name, LOOKUP_QUIET) : NULL;
	if (!dp || !(dp->d_flags & RT_DIR_COMB))
	    this->d->realizationRepository->invalidateObject(name);
    }
    const int changed = source->refreshCompactObjectGeometry(objectPath,
	sourceRevision);
    if (changed > 0) {
	if (this->d->realizationRepository)
	    this->d->realizationRepository->seedSource(source);
	this->advanceFrameRevision();
    }
    return changed;
}

int
BObolSceneController::setDatabaseSourceRealizationState(const char *sourcePath,
	int realizationStatus,
	uint32_t realizedSourceRevision,
	uint32_t realizedInputsRevision,
	uint32_t staleReason,
	const char *diagnostic)
{
    if (!this->d->root || !this->d->root->isOfType(SoGroup::getClassTypeId()))
	return -1;

    SbString sourceInstanceKey =
	this->databaseSourceInstanceKeyForPath(sourcePath);
    if (sourceInstanceKey.getLength() == 0)
	return -1;

    return this->setDatabaseSourceInstanceRealizationState(
	       sourceInstanceKey.getString(),
	       realizationStatus, realizedSourceRevision, realizedInputsRevision,
	       staleReason, diagnostic);
}

int
BObolSceneController::setDatabaseSourceInstanceRealizationState(
    const char *sourceInstanceKey,
    int realizationStatus,
    uint32_t realizedSourceRevision,
    uint32_t realizedInputsRevision,
    uint32_t staleReason,
    const char *diagnostic)
{
    SoBRLDatabaseSource *source =
	this->findDatabaseSourceInstance(sourceInstanceKey);
    if (!source)
	return -1;

    PeerEffects effects(*this, source);
    return source->publishRealizationState(realizationStatus,
	realizedSourceRevision, realizedInputsRevision, staleReason, diagnostic,
	nullptr, PeerEffects::frameCommitted, &effects);
}

int
BObolSceneController::setDatabaseSourceInstanceRealizationState(
    const char *sourceInstanceKey,
    int realizationStatus,
    uint32_t realizedSourceRevision,
    uint32_t realizedInputsRevision,
    uint32_t staleReason,
    const char *diagnostic,
    int roleFlags)
{
    SoBRLDatabaseSource *source =
	this->findDatabaseSourceInstance(sourceInstanceKey);
    if (!source)
	return -1;

    PeerEffects effects(*this, source);
    return source->publishRealizationStateWithRoles(realizationStatus,
	realizedSourceRevision, realizedInputsRevision, staleReason, diagnostic,
	roleFlags, nullptr, PeerEffects::frameCommitted, &effects);
}

int
BObolSceneController::setDatabaseSourceRealizationRoleFlags(
    const char *sourcePath,
    int roleFlags)
{
    if (!this->d->root || !this->d->root->isOfType(SoGroup::getClassTypeId()))
	return -1;

    SbString sourceInstanceKey =
	this->databaseSourceInstanceKeyForPath(sourcePath);
    if (sourceInstanceKey.getLength() == 0)
	return -1;

    return this->setDatabaseSourceInstanceRealizationRoleFlags(
	       sourceInstanceKey.getString(),
	       roleFlags);
}

int
BObolSceneController::setDatabaseSourceInstanceRealizationRoleFlags(
    const char *sourceInstanceKey,
    int roleFlags)
{
    SoBRLDatabaseSource *source =
	this->findDatabaseSourceInstance(sourceInstanceKey);
    if (!source)
	return -1;

    PeerEffects effects(*this, source);
    return source->setRealizationRoleFlags(roleFlags, PeerEffects::frameCommitted, &effects);
}

int
BObolSceneController::setDatabaseSourceRealizationViewPolicy(
    const char *sourcePath,
    SbBool viewDependent,
    SbBool csgLodEnabled,
    SbBool meshLodEnabled,
    float viewScale,
    float lodScale,
    int viewWidth,
    int viewHeight,
    uint32_t botThreshold,
    float curveScale,
    float pointScale)
{
    if (!this->d->root || !this->d->root->isOfType(SoGroup::getClassTypeId()))
	return -1;

    SbString sourceInstanceKey =
	this->databaseSourceInstanceKeyForPath(sourcePath);
    if (sourceInstanceKey.getLength() == 0)
	return -1;

    return this->setDatabaseSourceInstanceRealizationViewPolicy(
	       sourceInstanceKey.getString(),
	       viewDependent, csgLodEnabled, meshLodEnabled,
	       viewScale, lodScale, viewWidth, viewHeight, botThreshold,
	       curveScale, pointScale);
}

int
BObolSceneController::setDatabaseSourceInstanceRealizationViewPolicy(
    const char *sourceInstanceKey,
    SbBool viewDependent,
    SbBool csgLodEnabled,
    SbBool meshLodEnabled,
    float viewScale,
    float lodScale,
    int viewWidth,
    int viewHeight,
    uint32_t botThreshold,
    float curveScale,
    float pointScale)
{
    SoBRLDatabaseSource *source =
	this->findDatabaseSourceInstance(sourceInstanceKey);
    if (!source)
	return -1;

    PeerEffects effects(*this, source);
    return source->setRealizationViewPolicy(viewDependent, csgLodEnabled, meshLodEnabled,
	viewScale, lodScale, viewWidth, viewHeight, botThreshold, curveScale, pointScale,
	PeerEffects::frameCommitted, &effects);
}

int
BObolSceneController::moveDatabaseSourceToGroup(const char *sourcePath,
	const char *groupPath)
{
    if (!this->d->root || !this->d->root->isOfType(SoGroup::getClassTypeId()))
	return -1;

    SoBRLDatabaseSource *source = this->findIndexedDatabaseSource(sourcePath);
    SbString sourceInstanceKey = database_source_effective_instance_key(source);
    if (sourceInstanceKey.getLength() == 0)
	return 0;

    return this->moveDatabaseSourceInstanceToGroup(
	       sourceInstanceKey.getString(), groupPath);
}

int
BObolSceneController::moveDatabaseSourceInstanceToGroup(
    const char *sourceInstanceKey,
    const char *groupPath)
{
    if (!sourceInstanceKey || !sourceInstanceKey[0] || !groupPath)
	return -1;
    if (!this->d->root || !this->d->root->isOfType(SoGroup::getClassTypeId()))
	return -1;

    SoGroup *sourceParent = NULL;
    int sourceIndex = -1;
    SoBRLDatabaseSource *source =
	this->findIndexedDatabaseSourceInstance(sourceInstanceKey);
    if (source) {
	sourceParent = this->findIndexedDatabaseSourceInstanceParent(
			   sourceInstanceKey);
	if (sourceParent)
	    sourceIndex = scene_group_find_child_index(sourceParent, source);
    }
    if (!source || !sourceParent || sourceIndex < 0) {
	SoGroup *rootGroup = static_cast<SoGroup *>(this->d->root);
	source = find_database_source_instance_recursive(rootGroup,
		 sourceInstanceKey, &sourceParent, &sourceIndex);
    }
    if (!source || !sourceParent || sourceIndex < 0)
	return 0;

    SbString sourceParentPath = scene_group_index_path(sourceParent);
    if (sourceParentPath.getLength() == 0 &&
	sourceParent == scene_root_group(this->d->root))
	sourceParentPath = "/";
    if (scene_path_equal(sourceParentPath.getString(), groupPath))
	return 0;

    BObolPerformanceTimer timer(BOBOL_PERF_SOURCE_MOVE_US);
    if (timer.active())
	bobol_performance_counter_add(BOBOL_PERF_SOURCE_MOVE_CALLS, 1);

    SourcePublication publication(*this, *source, *sourceParent, groupPath);
    if (!publication.isValid()) return -1;
    if (!publication.changesScene()) return 0;
    SourcePublication::committed(&publication);
    std::exception_ptr failure;
    publication.notify(failure);
    if (failure) std::rethrow_exception(failure);
    return 1;
}

int
BObolSceneController::removeDatabaseSource(const char *sourcePath)
{
    if (!this->d->root || !this->d->root->isOfType(SoGroup::getClassTypeId()))
	return -1;

    SoBRLDatabaseSource *source = this->findIndexedDatabaseSource(sourcePath);
    return ChildPublication::removeSource(*this, source);
}

int
BObolSceneController::removeDatabaseSourceInstance(
    const char *sourceInstanceKey)
{
    if (!sourceInstanceKey || !sourceInstanceKey[0])
	return 0;
    if (!this->d->root || !this->d->root->isOfType(SoGroup::getClassTypeId()))
	return -1;

    SoGroup *sourceParent = NULL;
    int childIndex = -1;
    SoBRLDatabaseSource *source =
	this->findIndexedDatabaseSourceInstance(sourceInstanceKey);
    if (source) {
	sourceParent = this->findIndexedDatabaseSourceInstanceParent(
			   sourceInstanceKey);
	if (sourceParent)
	    childIndex = scene_group_find_child_index(sourceParent, source);
    }
    if (!source || !sourceParent || childIndex < 0) {
	SoGroup *group = static_cast<SoGroup *>(this->d->root);
	source = find_database_source_instance_recursive(group, sourceInstanceKey,
		 &sourceParent, &childIndex);
    }
    if (!sourceParent || childIndex < 0)
	return 0;

    ChildPublication publication(*this, *sourceParent, *source, false);
    return publication.publish();
}

int
BObolSceneController::applyRemovalTransaction(
    const BObolSceneRemovalTransaction &transaction)
{
    SoGroup *root = scene_root_group(this->d->root);
    if (!root)
	return -1;

    struct GroupTarget {
	std::string path;
	SoGroup *group;
	SoGroup *parent;
    };
    std::vector<GroupTarget> groups;
    std::set<std::string> requestedGroupPaths;
    for (const SbString &requested : transaction.groupPaths) {
	const std::string path = normalized_index_key(requested.getString());
	if (path.empty())
	    return -1;
	if (!requestedGroupPaths.insert(path).second)
	    continue;

	SoGroup *group = this->findIndexedGroup(path.c_str());
	if (!group || group == root)
	    continue;
	std::vector<std::string> components;
	scene_group_path_components(path.c_str(), components);
	SoGroup *parent = root;
	for (size_t i = 0; parent && i + 1 < components.size(); ++i)
	    parent = scene_group_find_child(parent, components[i].c_str());
	if (!parent || scene_group_find_child_index(parent, group) < 0)
	    continue;
	groups.push_back({path, group, parent});
    }

    std::sort(groups.begin(), groups.end(), [](const GroupTarget &left,
	const GroupTarget &right) {
	if (left.path.size() != right.path.size())
	    return left.path.size() < right.path.size();
	return left.path < right.path;
    });
    std::vector<GroupTarget> roots;
    roots.reserve(groups.size());
    for (const GroupTarget &candidate : groups) {
	const bool covered = std::any_of(roots.begin(), roots.end(),
	    [&candidate](const GroupTarget &selected) {
		return scene_path_contains(selected.path, candidate.path);
	    });
	if (!covered)
	    roots.push_back(candidate);
    }

    struct SourceTarget {
	SoBRLDatabaseSource *source;
	SoGroup *parent;
    };
    std::vector<SourceTarget> sources;
    std::set<std::string> requestedSourceKeys;
    std::unordered_set<SoBRLDatabaseSource *> selectedSources;
    for (const SbString &requested : transaction.sourceInstanceKeys) {
	const std::string key = normalized_index_key(requested.getString());
	if (key.empty())
	    return -1;
	if (!requestedSourceKeys.insert(key).second)
	    continue;
	SoBRLDatabaseSource *source =
	    this->findIndexedDatabaseSourceInstance(key.c_str());
	if (!source || !selectedSources.insert(source).second)
	    continue;
	SoGroup *parent =
	    this->findIndexedDatabaseSourceInstanceParent(key.c_str());
	if (!parent || scene_group_find_child_index(parent, source) < 0)
	    continue;
	BObolDatabaseSourceSummary summary;
	if (!this->databaseSourceSummaryForSource(source, summary))
	    continue;
	const std::string parentPath = normalized_index_key(
	    summary.parentGroupPath.getString());
	const bool covered = std::any_of(roots.begin(), roots.end(),
	    [&parentPath](const GroupTarget &selected) {
		return scene_path_contains(selected.path, parentPath);
	    });
	if (!covered)
	    sources.push_back({source, parent});
    }

    SceneChildOrders orders;
    const auto removeEdge = [&orders](SoGroup *parent, SoNode *target) {
	auto inserted = orders.emplace(parent, std::vector<SoNode *>());
	auto &children = inserted.first->second;
	if (inserted.second) {
	    children.reserve(size_t(parent->getNumChildren()));
	    for (int i = 0; i < parent->getNumChildren(); ++i)
		children.push_back(parent->getChild(i));
	}
	auto found = std::find(children.begin(), children.end(), target);
	if (found == children.end())
	    return false;
	children.erase(found);
	return true;
    };

    int removed = 0;
    for (const GroupTarget &target : roots)
	removed += removeEdge(target.parent, target.group) ? 1 : 0;
    for (const SourceTarget &target : sources)
	removed += removeEdge(target.parent, target.source) ? 1 : 0;
    if (!removed)
	return 0;

    ChildPublication publication(*this, orders, true);
    return publication.publish();
}

int
BObolSceneController::clearDatabaseSources(void)
{
    if (!this->d->root || !this->d->root->isOfType(SoGroup::getClassTypeId()))
	return -1;

    SoGroup *group = static_cast<SoGroup *>(this->d->root);
    if (!group->getNumChildren()) return 0;
    return ChildPublication::clearSources(*this, *group);
}

int
scene_path_component_count(const char *path);

SbString
database_source_parent_path_from_source_path(const char *sourcePath)
{
    const char *start = skip_leading_slash(sourcePath);
    if (!start || !start[0])
	return "/";

    size_t len = strlen(start);
    while (len > 0 && start[len - 1] == '/')
	len--;
    if (len == 0)
	return "/";

    const char *slash = NULL;
    for (size_t i = 0; i < len; i++) {
	if (start[i] == '/')
	    slash = &start[i];
    }
    if (!slash)
	return "/";

    return SbString(std::string(start, (size_t)(slash - start)).c_str());
}


// Local Variables:
// tab-width: 8
// mode: C++
// c-basic-offset: 4
// indent-tabs-mode: t
// c-file-style: "stroustrup"
// End:
// ex: shiftwidth=4 tabstop=8
