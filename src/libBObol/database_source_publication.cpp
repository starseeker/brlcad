/*  D A T A B A S E _ S O U R C E _ P U B L I C A T I O N . C P P
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 */

#include "common.h"
#include "database_source_publication_private.h"


struct BObolSourceRenamePublication::Impl {
    Impl(SoBRLDatabaseSource &target, const char *oldObjectPath,
	const char *newObjectPath, const char *newSourceInstanceKey,
	const char *newSourcePath, uint32_t requestedRevision,
	const char *newParentInstanceKey) :
	source(target), retainedSource(&target), owner(new SoBRLDatabaseSource(
	    SoBRLDatabaseSource::FieldObservation::Detached)),
	next(*static_cast<SoBRLDatabaseSource *>(this->owner.get()))
    {
	this->next.copyFieldValues(&target, FALSE);

	if (newSourcePath && newSourcePath[0]) {
	    const char *nextInstance = newSourceInstanceKey &&
		newSourceInstanceKey[0] ? newSourceInstanceKey : newSourcePath;
	    const bool pathChanged = !database_source_string_equal(
		target.path.getValue(), newSourcePath);
	    const bool instanceChanged = !database_source_string_equal(
		target.instanceKey.getValue(), nextInstance);
	    uint32_t revision = requestedRevision;
	    if (!revision) {
		revision = target.sourceRevision.getValue();
		if (pathChanged || instanceChanged)
		    revision = bobol_identity_successor_or_terminate(revision);
	    }
	    const bool revisionChanged =
		target.sourceRevision.getValue() != revision;
	    this->identityChanged = pathChanged || instanceChanged ||
		revisionChanged;
	    if (this->identityChanged) {
		const SbString oldInstance = target.instanceKey.getValue();
		const SbString oldPath = target.path.getValue();
		this->next.instanceKey = nextInstance;
		this->next.path = newSourcePath;
		this->next.sourceRevision = revision;
		if (database_source_string_equal(
			target.representationKey.getValue(),
			oldInstance.getString()))
		    this->next.representationKey = nextInstance;
		else if (database_source_string_equal(
			target.representationKey.getValue(),
			oldPath.getString()))
		    this->next.representationKey = newSourcePath;
		this->next.markStale(SoBRLDatabaseSource::STALE_SOURCE);
		this->next.realizationIdentity =
		    source_realization_identity(&this->next);

		std::unordered_set<SoNode *> visited;
		for (int i = 0; i < target.getNumChildren(); ++i)
		    prepare_owned_shape_edit(target.getChild(i), this->next,
			revision, this->shapes, visited,
			OwnedShapeState::Configured, oldPath.getString());
	    }
	}
	if (newParentInstanceKey && !database_source_string_equal(
		target.parentInstanceKey.getValue(), newParentInstanceKey)) {
	    this->next.parentInstanceKey = newParentInstanceKey;
	    this->hierarchyChanged = true;
	}
	if (this->identityChanged || this->hierarchyChanged) {
	    this->fields = std::make_unique<PreparedScalarFields>(target,
		this->next);
	}

	if (target.d->compactIndex) {
	    auto candidate = std::make_unique<BObolCompactInstanceIndex>(
		*target.d->compactIndex);
	    this->compactChanges = compact_retarget_occurrence_paths(*candidate,
		oldObjectPath, newObjectPath);
	    if (this->hierarchyChanged) {
		const Obol::InstanceId parent = cad_source_parent_instance(
		    &this->next);
		for (auto &instance : candidate->instances)
		    instance.record.parent = parent;
	    }
	    if (this->compactChanges > 0 || this->hierarchyChanged) {
		this->compact = std::move(candidate);
		this->compactChanged = true;
	    }
	}

	if (this->compactChanged && !this->fields) {
	    this->nodeNotifications = std::make_unique<PreparedNotifications<
		std::vector<PublicationFieldChange>>>(target,
		std::vector<PublicationFieldChange>());
	}
    }

    bool changed() const
    {
	return this->identityChanged || this->hierarchyChanged ||
	    this->compactChanged;
    }
    int compactPathChangeCount() const { return this->compactChanges; }

    void commit() noexcept
    {
	if (!this->changed())
	    return;
	if (this->fields)
	    this->fields->commit();
	for (auto &shape : this->shapes)
	    shape->commit();
	if (this->compact) {
	    this->previousCompact.reset(this->source.d->compactIndex);
	    this->source.d->compactIndex = this->compact.release();
	}
	if (this->identityChanged)
	    this->source.revokeSourceResourceAuthority();
	if (this->hierarchyChanged)
	    this->source.d->clearCompiledCompactEvidence();
	this->source.markCompiledAssemblyDirty();
	this->source.markCadBatchDirty();
	this->source.markDisplayMeshLodDirty();
    }

    void restore()
    {
	if (this->fields)
	    this->fields->restore();
	if (this->nodeNotifications)
	    this->nodeNotifications->restore();
	for (auto &shape : this->shapes)
	    shape->restore();
    }

    void notify(std::exception_ptr &failure)
    {
	this->restore();
	if (this->fields)
	    this->fields->notify(failure);
	else if (this->nodeNotifications)
	    this->nodeNotifications->notify(failure);
	for (auto &shape : this->shapes)
	    shape->notify(failure);
    }

    SoBRLDatabaseSource &source;
    SbModernUtils::SoNodeRef retainedSource;
    SbModernUtils::SoNodeRef owner;
    SoBRLDatabaseSource &next;
    std::unique_ptr<PreparedScalarFields> fields;
    std::unique_ptr<PreparedNotifications<
	std::vector<PublicationFieldChange>>> nodeNotifications;
    std::vector<std::unique_ptr<PreparedOwnedMetadata>> shapes;
    std::unique_ptr<BObolCompactInstanceIndex> compact;
    std::unique_ptr<BObolCompactInstanceIndex> previousCompact;
    bool identityChanged = false;
    bool hierarchyChanged = false;
    bool compactChanged = false;
    int compactChanges = 0;
};

BObolSourceRenamePublication::BObolSourceRenamePublication(
    SoBRLDatabaseSource &source, const char *oldObjectPath,
    const char *newObjectPath, const char *newSourceInstanceKey,
    const char *newSourcePath, uint32_t sourceRevision,
    const char *newParentInstanceKey) :
    d(std::make_unique<Impl>(source, oldObjectPath, newObjectPath,
	newSourceInstanceKey, newSourcePath, sourceRevision,
	newParentInstanceKey))
{
}

BObolSourceRenamePublication::~BObolSourceRenamePublication() = default;

bool
BObolSourceRenamePublication::changed(void) const
{
    return this->d->changed();
}

int
BObolSourceRenamePublication::compactPathChangeCount(void) const
{
    return this->d->compactPathChangeCount();
}

void
BObolSourceRenamePublication::commit(void) noexcept
{
    this->d->commit();
}

void
BObolSourceRenamePublication::restore(void)
{
    this->d->restore();
}

void
BObolSourceRenamePublication::notify(std::exception_ptr &failure)
{
    this->d->notify(failure);
}

/* Database refresh changes intrinsic metadata and RGB only. Selection,
 * visibility, line styling and presentation opacity have separate owners. */
class PreparedCompactMaterials {
public:
    PreparedCompactMaterials(BObolCompactInstanceIndex *target, BObolMaterialColorSweep &sweep) : index(target)
    {
	if (!target) return;
	for (size_t i = 0; i < target->entries.size(); ++i) {
	    const auto &semantic = target->entries[i].semantic;
	    BObolMaterialPathState resolved;
	    if (!sweep.resolve(semantic.path.getString(), resolved)) continue;
	    if (semantic.regionId == resolved.regionId && semantic.airCode == resolved.airCode &&
		semantic.materialId == resolved.materialId && semantic.los == resolved.los &&
		semantic.materialColorValid && database_source_color_equal(semantic.materialColor, resolved.color) &&
		resolved.shader == semantic.materialShader.getString()) continue;
	    this->changes.push_back({i, BObolCompactMetadataEdit(semantic, resolved.regionId, resolved.airCode,
		resolved.materialId, resolved.los, TRUE, resolved.color, resolved.shader.c_str())});
	}
    }
    bool changed() const { return !this->changes.empty(); }
    void commit(const SoBRLDatabaseSource &source)
    {
	if (!this->index) return;
	for (auto &change : this->changes) change.metadata.commit(this->index->entries[change.ordinal]);
	size_t changedOrdinal = 0;
	for (size_t i = 0; i < this->index->entries.size(); ++i) {
	    auto &entry = this->index->entries[i];
	    const bool semanticChanged = changedOrdinal < this->changes.size() && this->changes[changedOrdinal].ordinal == i;
	    if (semanticChanged) ++changedOrdinal;
	    if (compact_set_material_styles(entry, source, true) || semanticChanged)
		entry.appearanceRevision = compact_next_revision(entry.appearanceRevision);
	    entry.shapeSummary.materialRevision = source.materialRevision.getValue();
	    entry.style = compact_effective_style(entry);
	    compact_sync_instance_style(*this->index, i);
	}
    }
private:
    struct Change {
	size_t ordinal;
	BObolCompactMetadataEdit metadata;
    };
    BObolCompactInstanceIndex *index;
    std::vector<Change> changes;
};

template <typename Prepare>
static std::vector<std::unique_ptr<PreparedOwnedMetadata>>
prepare_owned_metadata(SoBRLDatabaseSource &source, Prepare prepare)
{
    std::vector<std::unique_ptr<PreparedOwnedMetadata>> shapes;
    std::unordered_set<SoNode *> visited;
    for (int i = 0; i < source.getNumChildren(); ++i) {
	visit_owned_nodes(source.getChild(i), visited, [&](SoNode *owned) {
	    std::unique_ptr<PreparedOwnedMetadata> edit;
	    if (owned->isOfType(SoBRLVListShape::getClassTypeId()))
		edit = std::make_unique<PreparedOwnedMetadata>(*static_cast<SoBRLVListShape *>(owned), prepare);
	    else if (owned->isOfType(SoBRLMeshShape::getClassTypeId()))
		edit = std::make_unique<PreparedOwnedMetadata>(*static_cast<SoBRLMeshShape *>(owned), prepare);
	    if (edit && edit->changed()) shapes.push_back(std::move(edit));
	});
    }
    return shapes;
}

static bool
compact_presentation_rule_equal(
    const BObolCompactOccurrenceRegistryState::PresentationOverride &left,
    const BObolCompactOccurrenceRegistryState::PresentationOverride &right)
{
    using Rule = BObolCompactOccurrenceRegistryState::PresentationOverride;
    return compact_presentation_override_same_key(left, right) &&
	(left.property == Rule::TRANSPARENCY ?
	 !database_source_float_different(left.transparency,
	     right.transparency) : left.state == right.state);
}

static void
compact_presentation_rule_set(
    std::vector<BObolCompactOccurrenceRegistryState::PresentationOverride> &rules,
    const BObolCompactPresentationPatch &patch,
    BObolCompactOccurrenceRegistryState::PresentationOverride::Property property)
{
    using Rule = BObolCompactOccurrenceRegistryState::PresentationOverride;
    Rule next;
    next.property = property;
    next.path = database_source_skip_leading_slash(patch.path.getString());
    next.match = patch.match;
    next.state = property == Rule::VISIBILITY ? patch.visible :
	patch.highlighted;
    next.transparency = std::max(0.0f,
	std::min(1.0f, patch.transparency));
    if (!rules.empty() && compact_presentation_rule_equal(rules.back(), next))
	return;
    rules.erase(std::remove_if(rules.begin(), rules.end(),
	[&next](const Rule &rule) {
	    return compact_presentation_override_same_key(rule, next);
	}), rules.end());
    rules.push_back(std::move(next));
}

static bool
compact_presentation_rules_equal(
    const std::vector<BObolCompactOccurrenceRegistryState::PresentationOverride> &left,
    const std::vector<BObolCompactOccurrenceRegistryState::PresentationOverride> &right)
{
    return left.size() == right.size() &&
	std::equal(left.begin(), left.end(), right.begin(),
	    compact_presentation_rule_equal);
}

SbBool
SoBRLDatabaseSource::presentationPatchValid(
    const BObolDatabaseSourcePresentationPatch &patch)
{
    for (const auto &compact : patch.compactOverrides) {
	if (!compact.visibleValid && !compact.highlightedValid &&
	    !compact.transparencyValid)
	    continue;
	if (compact.match != BOBOL_COMPACT_PATH_EXACT &&
	    compact.match != BOBOL_COMPACT_PATH_SUBTREE &&
	    compact.match != BOBOL_COMPACT_PATH_OBJECT)
	    return false;
    }
    return true;
}

/* Only membership buffers, retained-rule strings and a frontier mask need
 * allocation. Style and selection changes commit in place without copying
 * geometry or the registry. */
class PreparedCompactDisplay {
public:
    PreparedCompactDisplay(BObolCompactInstanceIndex *target, const SoBRLDatabaseSource &next,
	const SourceDisplayChanges &edit, BObolCompactOccurrenceRegistryState &presentationState,
	bool registry) : index(target), source(next), changes(edit), presentation(presentationState),
	select(!registry && edit.patch.selectedValid),
	highlight(!registry && edit.patch.highlightedValid)
    {
	const auto *intent = edit.presentation;
	if (intent) {
	    this->rules = presentationState.compactPresentationOverrides;
	    if (intent->clearCompactHighlightOverrides) {
		using Rule = BObolCompactOccurrenceRegistryState::PresentationOverride;
		this->rules.erase(std::remove_if(this->rules.begin(), this->rules.end(),
		    [](const Rule &rule) { return rule.property == Rule::HIGHLIGHT; }),
		    this->rules.end());
	    }
	    for (const auto &patch : intent->compactOverrides) {
		if (patch.visibleValid) {
		    compact_presentation_rule_set(this->rules, patch,
			BObolCompactOccurrenceRegistryState::PresentationOverride::VISIBILITY);
		    this->visibilityRulesEdited = true;
		}
		if (patch.highlightedValid)
		    compact_presentation_rule_set(this->rules, patch,
			BObolCompactOccurrenceRegistryState::PresentationOverride::HIGHLIGHT);
		if (patch.transparencyValid)
		    compact_presentation_rule_set(this->rules, patch,
			BObolCompactOccurrenceRegistryState::PresentationOverride::TRANSPARENCY);
	    }
	    this->rulesChanged = !compact_presentation_rules_equal(this->rules,
		presentationState.compactPresentationOverrides);
	}
	if (!this->index) {
	    this->compactChanged = this->rulesChanged;
	    return;
	}
	this->evaluateVisibility = edit.patch.visibleValid ||
	    this->visibilityRulesEdited;
	if (this->evaluateVisibility) {
	    if (presentationState.compactVisibilityFrontierActive)
		this->allowed = compact_visibility_frontier_mask(*target, presentationState, 0);
	    this->hidden.reserve(target->entries.size());
	    this->visibilityChanges.reserve(target->entries.size());
	    for (size_t i = 0; i < target->entries.size(); ++i) {
		const auto &entry = target->entries[i];
		const BObolCompactPresentationOverrideState state =
		    this->nextPresentation(entry);
		const SbBool visible = this->nextVisible(entry, state, i);
		if (!visible) this->hidden.push_back(entry.instance);
		if (visible != entry.visible) {
		    this->visibilityChanges.push_back(i);
		    this->compactChanged = true;
		}
	    }
	}
	if (this->select && edit.patch.selected) {
	    this->selected.reserve(target->entries.size());
	    for (const auto &entry : target->entries) this->selected.push_back(entry.instance);
	}
	this->compactChanged = this->compactChanged || this->rulesChanged;
	if (intent && intent->allCompactHighlightedValid) {
	    for (const auto &entry : target->entries)
		this->compactChanged = this->compactChanged ||
		    entry.authoredHighlighted != intent->allCompactHighlighted;
	}
    }
    void commit()
    {
	if (this->rulesChanged) {
	    auto &current = this->presentation.compactPresentationOverrides;
	    current.swap(this->rules);
	}
	if (!this->index) return;
	const auto &patch = this->changes.patch;
	for (size_t i = 0; i < this->index->entries.size(); ++i) {
	    auto &entry = this->index->entries[i];
	    const SbBool oldTransparencyValid = entry.presentationTransparencyValid;
	    const float oldTransparency = entry.presentationTransparency;
	    if (this->rulesChanged) {
		const BObolCompactPresentationOverrideState state =
		    compact_presentation_override_state(entry,
			this->presentation.compactPresentationOverrides);
		entry.presentationVisibleValid = state.visibleValid;
		entry.presentationVisible = state.visible;
		entry.presentationHighlightedValid = state.highlightedValid;
		entry.presentationHighlighted = state.highlighted;
		entry.presentationTransparencyValid = state.transparencyValid;
		entry.presentationTransparency = state.transparency;
	    }
	    if (patch.visibleValid) {
		entry.authoredVisible = this->nextAuthoredVisible(entry);
	    }
	    if (this->evaluateVisibility) {
		BObolCompactPresentationOverrideState state;
		state.visibleValid = entry.presentationVisibleValid;
		state.visible = entry.presentationVisible;
		const SbBool visible = this->nextVisible(entry, state, i);
		if (entry.visible != visible) entry.visibilityRevision = compact_next_revision(entry.visibilityRevision);
		entry.visible = visible;
	    }
	    const SbBool previousSelected = entry.selected;
	    const SbBool previousHighlighted = entry.highlighted;
	    if (this->select) entry.selected = patch.selected;
	    if (this->highlight)
		entry.authoredHighlighted = patch.highlighted;
	    if (this->changes.presentation &&
		this->changes.presentation->allCompactHighlightedValid)
		entry.authoredHighlighted =
		    this->changes.presentation->allCompactHighlighted;
	    entry.highlighted = compact_effective_highlight(entry);
	    if (entry.selected != previousSelected || entry.highlighted != previousHighlighted)
		entry.selectionRevision = compact_next_revision(entry.selectionRevision);
	    bool appearanceChanged = this->updateStyle(entry.normalStyle, entry, FALSE, FALSE);
	    appearanceChanged = this->updateStyle(entry.selectedStyle, entry, TRUE, FALSE) || appearanceChanged;
	    appearanceChanged = this->updateStyle(entry.highlightedStyle, entry, FALSE, TRUE) || appearanceChanged;
	    const Obol::InstanceStyle effectiveStyle = compact_effective_style(entry);
	    appearanceChanged = !compact_style_equal(entry.style, effectiveStyle) ||
		oldTransparencyValid != entry.presentationTransparencyValid ||
		(oldTransparencyValid && entry.presentationTransparencyValid &&
		 database_source_float_different(oldTransparency,
		     entry.presentationTransparency)) || appearanceChanged;
	    if (appearanceChanged) entry.appearanceRevision = compact_next_revision(entry.appearanceRevision);
	    entry.style = effectiveStyle;
	    compact_sync_instance_style(*this->index, i);
	    compact_sync_shape_display_summary(entry);
	    if (patch.colorOverrideValid) entry.shapeSummary.colorOverride = patch.colorOverride;
	    if (patch.colorValid) entry.shapeSummary.color = patch.color;
	    if (this->changes.materialRevision) entry.shapeSummary.materialRevision = this->source.materialRevision.getValue();
	}
	if (this->evaluateVisibility) this->index->hiddenInstances.swap(this->hidden);
	if (this->select) this->index->selectedInstances.swap(this->selected);
    }
    bool changed() const { return this->compactChanged; }
    const std::vector<size_t> &visibilityChangedEntries() const { return this->visibilityChanges; }
private:
    SbBool nextAuthoredVisible(const BObolCompactInstanceEntry &entry) const
    {
	// Retired whole-target overviews cannot be resurrected by a display edit.
	if (compact_retired_overview(entry)) return FALSE;
	return this->changes.patch.visibleValid ? this->changes.patch.visible :
	    entry.authoredVisible;
    }
    BObolCompactPresentationOverrideState nextPresentation(
	const BObolCompactInstanceEntry &entry) const
    {
	return compact_presentation_override_state(entry,
	    this->changes.presentation ? this->rules :
	    this->presentation.compactPresentationOverrides);
    }
    SbBool nextVisible(const BObolCompactInstanceEntry &entry,
	const BObolCompactPresentationOverrideState &state,
	size_t ordinal) const
    {
	if (compact_retired_overview(entry)) return FALSE;
	return (state.visibleValid ? state.visible : this->nextAuthoredVisible(entry)) &&
	    (this->allowed.empty() || this->allowed[ordinal]);
    }
    bool updateStyle(Obol::InstanceStyle &style, const BObolCompactInstanceEntry &entry,
	SbBool selectedState, SbBool highlightedState) const
    {
	const auto &patch = this->changes.patch;
	bool colorChanged = patch.colorOverrideValid || patch.colorValid || this->changes.materialColor;
	if (highlightedState) colorChanged = patch.highlightedColorValid;
	else if (selectedState) colorChanged = patch.selectedColorValid;
	else if (entry.shapeSummary.ghosted) colorChanged = patch.ghostedColorValid;
	if (!colorChanged && !patch.transparencyValid && !patch.lineWidthValid && !patch.lineStyleValid) return false;
	const auto requested = compact_entry_style_from_source(&this->source, entry, selectedState, highlightedState);
	auto next = style;
	if (colorChanged) {
	    next.hasColorOverride = requested.hasColorOverride;
	    next.useGeometryColor = requested.useGeometryColor;
	    next.texture = requested.texture;
	    for (int axis = 0; axis < 3; ++axis) next.color[axis] = requested.color[axis];
	}
	if (patch.transparencyValid) next.color[3] = requested.color[3];
	if (patch.lineWidthValid) next.lineWidth = requested.lineWidth;
	if (patch.lineStyleValid) next.linePattern = requested.linePattern;
	if (compact_style_equal(style, next)) return false;
	style = next;
	return true;
    }
    BObolCompactInstanceIndex *index;
    const SoBRLDatabaseSource &source;
    const SourceDisplayChanges &changes;
    BObolCompactOccurrenceRegistryState &presentation;
    bool select, highlight;
    bool rulesChanged = false;
    bool visibilityRulesEdited = false;
    bool evaluateVisibility = false;
    bool compactChanged = false;
    std::vector<BObolCompactOccurrenceRegistryState::PresentationOverride> rules;
    std::vector<SbBool> allowed;
    std::vector<Obol::InstanceId> hidden, selected;
    std::vector<size_t> visibilityChanges;
};

static void
compact_sync_draw_mode(BObolCompactInstanceIndex *index, const SoBRLDatabaseSource &source)
{
    if (!index) return;
    const int mode = source_record_draw_mode(&source);
    for (auto &entry : index->entries) {
	entry.shapeSummary.drawMode = mode;
	entry.shapeSummary.hiddenLine = mode == BOBOL_LOD_DRAW_HIDDEN_LINE;
    }
}

static void
compact_sync_material_policy(BObolCompactInstanceIndex *index, const SoBRLDatabaseSource &source)
{
    if (!index) return;
    for (size_t i = 0; i < index->entries.size(); ++i) {
	auto &entry = index->entries[i];
	if (compact_set_material_styles(entry, source, true))
	    entry.appearanceRevision = compact_next_revision(entry.appearanceRevision);
	entry.style = compact_effective_style(entry);
	compact_sync_instance_style(*index, i);
    }
}

class SoBRLDatabaseSource::ConfigurationPublication {
public:
    explicit ConfigurationPublication(SoBRLDatabaseSource &target) :
	source(target), owner(new SoBRLDatabaseSource(FieldObservation::Detached)),
	next(*static_cast<SoBRLDatabaseSource *>(this->owner.get())), database(target.d->dbip)
    {
	this->next.copyFieldValues(&target, FALSE);
	(void)this->next.d->setDatabaseBinding(this->database);
	this->next.d->textures = target.d->textures;
	this->next.d->textureDatabase = target.d->textureDatabase;
    }
    void publish(uint32_t reason, bool retargetIdentity = false,
	PublicationCommit committed = nullptr, void *context = nullptr)
    {
	this->next.markStale(reason);
	if (retargetIdentity)
	    this->next.realizationIdentity = source_realization_identity(&this->next);
	std::vector<std::unique_ptr<PreparedOwnedMetadata>> shapes;
	std::unordered_set<SoNode *> visited;
	const char *oldPath = retargetIdentity ? this->source.path.getValue().getString() : nullptr;
	for (int i = 0; i < this->source.getNumChildren(); ++i)
	    prepare_owned_shape_edit(this->source.getChild(i), this->next, this->next.sourceRevision.getValue(),
		shapes, visited, OwnedShapeState::Configured, oldPath);
	PreparedScalarFields fields(this->source, this->next);

	(void)this->source.d->setDatabaseBinding(this->database);
	fields.commit();
	for (auto &shape : shapes) shape->commit();
	if (invalidation_revokes_source_contract(reason))
	    this->source.revokeSourceResourceAuthority();
	// Configuration changes draw channels, not occurrence identity or style.
	compact_sync_draw_mode(this->source.d->compactIndex, this->source);
	this->finish(fields, shapes, committed, context);
    }
    bool publishDisplay(const SourceDisplayChanges &changes, PublicationCommit committed, void *context)
    {
	this->next.markStale(changes.staleReason);
	BObolMaterialColorSweep sweep(this->database);
	const auto prepare = [&](auto &shape) {
	    if (changes.staleReason) sync_shape_owner_state(&shape, &this->next);
	    if (!shape.databaseIntent.getValue() && shape.nonDatabaseSource.getValue()) return;
	    apply_display_patch(shape, changes.patch);
	    if (changes.materialColor) prepare_shape_material_policy(shape, this->next, sweep);
	    else if (changes.materialRevision) shape.materialRevision = this->next.materialRevision.getValue();
	};
	auto shapes = prepare_owned_metadata(this->source, prepare);
	PreparedCompactDisplay compact(this->source.d->compactIndex, this->next, changes,
	    *this->source.d, this->source.isCompactOccurrenceRegistry());
	PreparedScalarFields fields(this->source, this->next);
	if (!fields.changed() && shapes.empty() && !compact.changed())
	    return false;
	fields.commit();
	for (auto &shape : shapes) shape->commit();
	compact.commit();
	if (invalidation_revokes_source_contract(changes.staleReason))
	    this->source.revokeSourceResourceAuthority();
	this->source.markDisplayMeshLodVisibilityDirty(compact.visibilityChangedEntries());
	this->finish(fields, shapes, committed, context);
	return true;
    }
    void publishDatabaseMetadata(PublicationCommit committed, void *context)
    {
	const std::string sourcePath = database_source_db_path_without_instance_suffixes(this->next.path.getValue().getString());
	auto shapes = prepare_owned_metadata(this->source, [&](auto &shape) {
	    if (!shape.databaseIntent.getValue() && shape.nonDatabaseSource.getValue()) return;
	    // Aggregate metadata cannot describe a different descendant's region or shader.
	    if (shape.sourcePath.getValue().getLength() &&
		database_source_db_path_without_instance_suffixes(shape.sourcePath.getValue().getString()) != sourcePath) return;
	    apply_source_database_metadata(&shape, &this->next);
	});
	PreparedScalarFields fields(this->source, this->next);
	fields.commit();
	for (auto &shape : shapes) shape->commit();
	this->finish(fields, shapes, committed, context);
    }
    int refreshMaterials(BObolMaterialColorSweep &sweep, uint32_t revision,
	PublicationCommit committed, void *context)
    {
	const bool compactSource = this->source.d->compactIndex != nullptr;
	BObolMaterialPathState resolved;
	const bool sourceResolved = sweep.resolve(this->next.path.getValue().getString(), resolved);
	if (!sourceResolved && !compactSource) return 0;
	bool changed = false;
	if (sourceResolved) {
	    changed = !this->next.materialColorValid.getValue() ||
		!database_source_color_equal(this->next.materialColor.getValue(), resolved.color);
	    this->next.materialColorValid = TRUE;
	    if (changed) this->next.materialColor = resolved.color;
	    if (!compactSource && resolved.inRegion) {
		this->next.databaseMetadataValid = TRUE;
		this->next.databaseRegionId = resolved.regionId;
		this->next.databaseAirCode = resolved.airCode;
		this->next.databaseMaterialId = resolved.materialId;
		this->next.databaseLos = resolved.los;
		this->next.databaseMaterialColorValid = TRUE;
		this->next.databaseMaterialColor = resolved.color;
		this->next.databaseMaterialShader = resolved.shader.c_str();
	    }
	}
	PreparedCompactMaterials compact(this->source.d->compactIndex, sweep);
	changed = changed || compact.changed();
	if (compactSource) {
	    for (const auto &entry : this->source.d->compactIndex->entries)
		if (!bobol_database_texture_object(entry.semantic.materialShader.getString()).empty()) {
		    changed = true;
		    break;
		}
	}
	this->next.materialRevision = revision;
	auto shapes = prepare_owned_metadata(this->source, [&](auto &shape) {
	    if (!shape.databaseIntent.getValue() && shape.nonDatabaseSource.getValue()) return;
	    BObolMaterialPathState material;
	    const SbString &shapePath = shape.sourcePath.getValue().getLength() ? shape.sourcePath.getValue() : this->next.path.getValue();
	    const bool found = sweep.resolve(shapePath.getString(), material);
	    if (found) {
		changed = changed || shape.regionId.getValue() != material.regionId || shape.airCode.getValue() != material.airCode ||
		    shape.materialId.getValue() != material.materialId || shape.los.getValue() != material.los ||
		    material.shader != shape.materialShader.getValue().getString();
		shape.regionId = material.regionId;
		shape.airCode = material.airCode;
		shape.materialId = material.materialId;
		shape.los = material.los;
		shape.materialShader = material.shader.c_str();
	    }
	    const SbBool colorValid = shape.materialColorValid.getValue();
	    const SbColor oldColor = shape.materialColor.getValue();
	    apply_shape_material_policy(shape, this->next, found ? &material : nullptr);
	    changed = changed || colorValid != shape.materialColorValid.getValue() ||
		!database_source_color_equal(oldColor, shape.materialColor.getValue());
	});
	// Compact stamp-only refreshes acknowledge the sweep without invalidating presentation.
	if (compactSource && !changed) {
	    shapes.clear();
	    PreparedFieldNotifications<1> fields(this->source, {{{&this->source.materialRevision, true}}});
	    this->source.materialRevision = revision;
	    std::exception_ptr failure;
	    fields.notify(failure);
	    if (failure) std::rethrow_exception(failure);
	    return 0;
	}
	PreparedScalarFields fields(this->source, this->next);
	fields.commit();
	for (auto &shape : shapes) shape->commit();
	compact.commit(this->next);
	this->finish(fields, shapes, committed, context);
	return 1;
    }
    void publishViewPolicy(PublicationCommit committed, void *context)
    {
	this->next.markStale(STALE_VIEW);
	std::vector<std::unique_ptr<PreparedOwnedMetadata>> shapes;
	std::unordered_set<SoNode *> visited;
	for (int i = 0; i < this->source.getNumChildren(); ++i)
	    prepare_owned_shape_edit(this->source.getChild(i), this->next, this->next.sourceRevision.getValue(),
		shapes, visited, OwnedShapeState::Owner);
	PreparedScalarFields fields(this->source, this->next);
	fields.commit();
	for (auto &shape : shapes) shape->commit();
	this->finish(fields, shapes, committed, context);
    }
    void publishMetadata(MetadataIntent intent, PublicationCommit committed, void *context)
    {
	std::vector<std::unique_ptr<PreparedOwnedMetadata>> shapes;
	if (intent != MetadataIntent::Hierarchy) {
	    std::unordered_set<SoNode *> visited;
	    BObolMaterialColorSweep sweep(this->database);
	    const OwnedShapeState state = intent == MetadataIntent::DisplayName ?
		OwnedShapeState::DisplayName : OwnedShapeState::MaterialPolicy;
	    for (int i = 0; i < this->source.getNumChildren(); ++i)
		prepare_owned_shape_edit(this->source.getChild(i), this->next, this->next.sourceRevision.getValue(),
		    shapes, visited, state, nullptr, &sweep);
	    shapes.erase(std::remove_if(shapes.begin(), shapes.end(),
		[](const std::unique_ptr<PreparedOwnedMetadata> &shape) { return !shape->changed(); }), shapes.end());
	}
	std::vector<std::pair<SbString *, SbString>> names;
	auto *index = this->source.d->compactIndex;
	if (index && intent == MetadataIntent::DisplayName) {
	    for (auto &entry : index->entries) {
		auto &summary = entry.shapeSummary;
		if (!summary.databaseIntent && summary.nonDatabaseSource) continue;
		const SbString &name = this->next.displayName.getValue().getLength() ?
		    this->next.displayName.getValue() : (summary.sourceName.getLength() ? summary.sourceName : summary.path);
		if (summary.displayName != name) names.emplace_back(&summary.displayName, name);
	    }
	}
	const Obol::InstanceId parent = index && intent == MetadataIntent::Hierarchy ?
	    cad_source_parent_instance(&this->next) : Obol::CadIdBuilder::rootInstance();
	PreparedScalarFields fields(this->source, this->next);
	fields.commit();
	for (auto &shape : shapes) shape->commit();
	for (auto &name : names) *name.first = std::move(name.second);
	if (intent == MetadataIntent::MaterialPolicy) compact_sync_material_policy(index, this->source);
	if (index && intent == MetadataIntent::Hierarchy) {
	    for (auto &instance : index->instances) instance.record.parent = parent;
	    // Parent identity is outside the per-leaf geometry/style stamps.
	    this->source.d->clearCompiledCompactEvidence();
	}
	this->finish(fields, shapes, committed, context);
    }
private:
    void finish(PreparedScalarFields &fields, std::vector<std::unique_ptr<PreparedOwnedMetadata>> &shapes,
	PublicationCommit committed, void *context)
    {
	if (!this->next.d->textures.empty()) {
	    this->source.d->textures = std::move(this->next.d->textures);
	    this->source.d->textureDatabase = this->next.d->textureDatabase;
	}
	this->source.markCompiledAssemblyDirty();
	this->source.markCadBatchDirty();
	if (committed) committed(context);
	fields.restore();
	for (auto &shape : shapes) shape->restore();
	std::exception_ptr failure;
	fields.notify(failure);
	for (auto &shape : shapes) shape->notify(failure);
	if (failure) std::rethrow_exception(failure);
    }
    SoBRLDatabaseSource &source;
    SbModernUtils::SoNodeRef owner;
public:
    SoBRLDatabaseSource &next;
    struct db_i *database;
};

int
SoBRLDatabaseSource::publishStaleState(uint32_t reason, uint32_t revision,
    PublicationCommit committed, void *context)
{
    if (!reason)
	return 0;

    const uint32_t nextReason = this->staleReason.getValue() | reason;
    const bool changed = this->sourceRevision.getValue() != revision ||
	!this->stale.getValue() || this->staleReason.getValue() != nextReason ||
	this->realizationStatus.getValue() != UNREALIZED ||
	this->realizationDiagnostic.getValue().getLength() > 0;
    if (!changed)
	return 0;

    ConfigurationPublication publication(*this);
    publication.next.sourceRevision = revision;
    publication.publish(reason, false, committed, context);
    return 1;
}

void
SoBRLDatabaseSource::failSafeObservedFieldChange(uint32_t reason) noexcept
{
    /* The public field has committed before notify() can prepare its dependent
     * publication.  Establish an allocation-free stale state first so a later
     * preparation failure cannot leave changed identity authorizing old
     * resources.  A repeated field notification completes the owned records. */
    const bool retainExternalFailure = reason == STALE_VIEW &&
	(this->realizationRoleFlags.getValue() & REALIZATION_ROLE_EXTERNAL) &&
	this->realizationStatus.getValue() == FAILED;
    const SbBool statusNotifications = this->realizationStatus.enableNotify(FALSE);
    const SbBool diagnosticNotifications = this->realizationDiagnostic.enableNotify(FALSE);
    const SbBool staleNotifications = this->stale.enableNotify(FALSE);
    const SbBool reasonNotifications = this->staleReason.enableNotify(FALSE);
    const SbBool boundsNotifications = this->sourceBoundsExact.enableNotify(FALSE);

    if (!retainExternalFailure) {
	this->realizationStatus = UNREALIZED;
	this->realizationDiagnostic.setValue(SbString());
    }
    this->stale = TRUE;
    this->staleReason = this->staleReason.getValue() | reason;
    if (invalidation_revokes_source_contract(reason)) {
	this->revokeSourceResourceAuthority();
	this->sourceBoundsExact = FALSE;
    }
    this->markCompiledAssemblyDirty();
    this->markCadBatchDirty();

    this->realizationStatus.enableNotify(statusNotifications);
    this->realizationDiagnostic.enableNotify(diagnosticNotifications);
    this->stale.enableNotify(staleNotifications);
    this->staleReason.enableNotify(reasonNotifications);
    this->sourceBoundsExact.enableNotify(boundsNotifications);
}

void
SoBRLDatabaseSource::publishObservedFieldChange(uint32_t reason)
{
    /* The triggering field has already changed. Complete every dependent
     * source and owned-shape record before that notification continues to
     * later auditors. Reusing the configuration publication also keeps
     * invalidation and resource retirement identical to explicit setters. */
    ConfigurationPublication publication(*this);
    publication.publish(reason);
}

int
SoBRLDatabaseSource::setDatabaseMetadataState(SbBool metadataValid, int regionId,
    int airCode, int materialId, int los, SbBool colorValid, const SbColor &metadataColor,
    const SbString &shader)
{
    return this->setDatabaseMetadataState(metadataValid, regionId, airCode, materialId,
	los, colorValid, metadataColor, shader, nullptr, nullptr);
}

int
SoBRLDatabaseSource::setDatabaseMetadataState(SbBool metadataValid, int regionId,
    int airCode, int materialId, int los, SbBool colorValid, const SbColor &metadataColor,
    const SbString &shader, PublicationCommit committed, void *context)
{
    const SbColor normalizedColor = colorValid ? metadataColor : SbColor(1.0f, 1.0f, 1.0f);
    const auto visit = [&](auto &node, auto field) {
	field(node.databaseMetadataValid, metadataValid);
	field(node.databaseRegionId, regionId);
	field(node.databaseAirCode, airCode);
	field(node.databaseMaterialId, materialId);
	field(node.databaseLos, los);
	field(node.databaseMaterialColorValid, colorValid);
	field(node.databaseMaterialColor, normalizedColor);
	field(node.databaseMaterialShader, shader);
    };
    bool changed = false;
    visit(*this, [&](const auto &field, const auto &value) {
	changed = publication_value_different(field.getValue(), value) || changed;
    });
    if (!changed) return 0;
    ConfigurationPublication publication(*this);
    visit(publication.next, [](auto &field, const auto &value) {
	if (publication_value_different(field.getValue(), value)) field.setValue(value);
    });
    publication.publishDatabaseMetadata(committed, context);
    return 1;
}

int
SoBRLDatabaseSource::setEvaluatedRegionForPath(const char *queryPath, SbBool evaluated)
{
    return this->setEvaluatedRegionForPath(queryPath, evaluated, nullptr, nullptr);
}

int
SoBRLDatabaseSource::setEvaluatedRegionForPath(const char *queryPath, SbBool evaluated,
    PublicationCommit committed, void *context)
{
    const int region = evaluated ? 1 : 0;
    if (this->hasCompactInstanceIndex())
	return this->setCompactInstanceRegionIdForPath(queryPath, TRUE, region, committed, context);

    struct RegionEdit {
	RegionEdit(SoNode &shape, SoSFInt32 &value) : owner(&shape), field(value),
	    notifications(shape, {{{&value, true}}})
	{}
	SbModernUtils::SoNodeRef owner;
	SoSFInt32 &field;
	PreparedFieldNotifications<1> notifications;
    };
    std::vector<std::unique_ptr<RegionEdit>> changes;
    const auto prepare = [&](auto &shape) {
	if (shape.regionId.getValue() == region)
	    return;
	const SbString &shapePath = shape.sourcePath.getValue().getLength() ?
	    shape.sourcePath.getValue() : this->path.getValue();
	if (database_source_path_matches_frontier(shapePath, queryPath))
	    changes.push_back(std::make_unique<RegionEdit>(shape, shape.regionId));
    };
    std::unordered_set<SoNode *> visited;
    for (int i = 0; i < this->getNumChildren(); ++i) {
	visit_owned_nodes(this->getChild(i), visited, [&](SoNode *owned) {
	    if (node_is_auxiliary_vlist(owned))
		return;
	    if (owned->isOfType(SoBRLVListShape::getClassTypeId()))
		prepare(*static_cast<SoBRLVListShape *>(owned));
	    else if (owned->isOfType(SoBRLMeshShape::getClassTypeId()))
		prepare(*static_cast<SoBRLMeshShape *>(owned));
	});
    }
    if (changes.empty())
	return 0;

    // Only the changed integer fields need prepared storage; scalar metadata
    // copies would duplicate unrelated strings for this one-field operation.
    PreparedFieldNotifications<0> sourceNotifications(*this, {});
    for (auto &change : changes)
	change->field = region;
    this->markCompiledAssemblyDirty();
    this->markCadBatchDirty();
    if (committed)
	committed(context);
    sourceNotifications.restore();
    for (auto &change : changes)
	change->notifications.restore();
    std::exception_ptr failure;
    sourceNotifications.notify(failure);
    for (auto &change : changes)
	change->notifications.notify(failure);
    if (failure)
	std::rethrow_exception(failure);
    return static_cast<int>(changes.size());
}

int
SoBRLDatabaseSource::refreshMaterialColorFromDatabase(uint32_t revision, struct db_i *database)
{
    return this->refreshMaterialColorFromDatabase(revision, database, nullptr, nullptr);
}

int
SoBRLDatabaseSource::refreshMaterialColorFromDatabase(uint32_t revision, struct db_i *database,
    PublicationCommit committed, void *context)
{
    if (this->materialRevision.getValue() == revision) return 0;
    if (!database) database = this->d->dbip;
    if (!database) return 0;
    SoBRLDatabaseSource *source = this;
    return refreshMaterialColors(&source, 1, revision, database, committed, context);
}

int
SoBRLDatabaseSource::refreshMaterialColors(SoBRLDatabaseSource *const *sources, size_t count,
    uint32_t revision, struct db_i *database, PublicationCommit committed, void *context,
    PublicationAccept accepted)
{
    if (!count) return 0;
    if (!sources) return -1;
    bool pending = false;
    for (size_t i = 0; i < count; ++i)
	pending = pending || (sources[i] && sources[i]->materialRevision.getValue() != revision);
    if (!pending) return 0;

    struct Target {
	SbModernUtils::SoNodeRef node;
	uint32_t revision;
	uint64_t cadRevision;
	SbUniqueId nodeId;
    };
    std::vector<Target> targets;
    targets.reserve(count);
    for (size_t i = 0; i < count; ++i) {
	auto *source = sources[i];
	if (source) targets.push_back({SbModernUtils::SoNodeRef(source), source->materialRevision.getValue(),
	    source->cadBatchRevisionGet(), source->getNodeId()});
    }
    struct Progress {
	PublicationCommit committed;
	void *context;
	bool changed = false;
    } progress{committed, context, false};
    const auto published = [](void *data) noexcept {
	auto &state = *static_cast<Progress *>(data);
	state.changed = true;
	if (state.committed) state.committed(state.context);
    };
    std::optional<BObolMaterialColorSweep> sweep;
    struct db_i *sweepDatabase = nullptr;
    for (auto &target : targets) {
	auto &source = *static_cast<SoBRLDatabaseSource *>(target.node.get());
	// A callback can replace a scene owner or make a later quiet edit without
	// changing its material revision. Neither authorizes this older sweep.
	if (source.materialRevision.getValue() == revision || source.materialRevision.getValue() != target.revision ||
	    source.cadBatchRevisionGet() != target.cadRevision || source.getNodeId() != target.nodeId ||
	    (accepted && !accepted(&source, context))) continue;
	auto *targetDatabase = database ? database : source.getDatabase();
	if (!targetDatabase) continue;
	// Reuse one cache while its database remains current. Switching databases
	// retires all path, combination and region-color evidence together.
	if (targetDatabase != sweepDatabase) {
	    sweep.emplace(targetDatabase);
	    sweepDatabase = targetDatabase;
	}
	ConfigurationPublication publication(source);
	publication.refreshMaterials(*sweep, revision, published, &progress);
    }
    return progress.changed ? 1 : 0;
}

int
SoBRLDatabaseSource::setRealizationViewPolicy(SbBool viewDependent, SbBool csgLodEnabled,
    SbBool meshLodEnabled, float viewScale, float lodScale, int viewWidth,
    int viewHeight, uint32_t botThreshold, float curveScale, float pointScale)
{
    return this->setRealizationViewPolicy(viewDependent, csgLodEnabled, meshLodEnabled,
	viewScale, lodScale, viewWidth, viewHeight, botThreshold, curveScale, pointScale,
	nullptr, nullptr);
}

int
SoBRLDatabaseSource::setRealizationViewPolicy(SbBool viewDependent, SbBool csgLodEnabled,
    SbBool meshLodEnabled, float viewScale, float lodScale, int viewWidth,
    int viewHeight, uint32_t botThreshold, float curveScale, float pointScale,
    PublicationCommit committed, void *context)
{
    if (lodScale <= 0.0f) lodScale = 1.0f;
    const auto visit = [&](auto &node, auto field) {
	field(node.realizationViewDependent, viewDependent);
	field(node.realizationCsgLodEnabled, csgLodEnabled);
	field(node.realizationMeshLodEnabled, meshLodEnabled);
	field(node.realizationViewScale, viewScale);
	field(node.realizationLodScale, lodScale);
	field(node.realizationViewWidth, viewWidth);
	field(node.realizationViewHeight, viewHeight);
	field(node.realizationBotThreshold, botThreshold);
	field(node.lodBotThreshold, botThreshold);
	field(node.realizationCurveScale, curveScale);
	field(node.realizationPointScale, pointScale);
    };
    bool changed = false;
    visit(*this, [&](const auto &field, const auto &value) {
	changed = publication_value_different(field.getValue(), value) || changed;
    });
    if (!changed) return 0;
    ConfigurationPublication publication(*this);
    visit(publication.next, [](auto &field, const auto &value) {
	if (publication_value_different(field.getValue(), value)) field.setValue(value);
    });
    publication.publishViewPolicy(committed, context);
    return 1;
}

int
SoBRLDatabaseSource::setDisplayState(SbBool sourceRevisionValid, uint32_t sourceRevisionValue,
    uint32_t inputsRevisionValue, SbBool visibleValue, SbBool selectedValue, SbBool highlightedValue,
    int lineStyleValue, int lineWidthValue, float transparencyValue, SbBool colorOverrideValue,
    const SbColor &colorValue, SbBool materialColorValidValue, const SbColor &materialColorValue,
    uint32_t materialRevisionValue)
{
    return this->setDisplayState(sourceRevisionValid, sourceRevisionValue, inputsRevisionValue,
	visibleValue, selectedValue, highlightedValue, lineStyleValue, lineWidthValue, transparencyValue,
	colorOverrideValue, colorValue, materialColorValidValue, materialColorValue, materialRevisionValue,
	nullptr, nullptr);
}

int
SoBRLDatabaseSource::setDisplayState(SbBool sourceRevisionValid, uint32_t sourceRevisionValue,
    uint32_t inputsRevisionValue, SbBool visibleValue, SbBool selectedValue, SbBool highlightedValue,
    int lineStyleValue, int lineWidthValue, float transparencyValue, SbBool colorOverrideValue,
    const SbColor &colorValue, SbBool materialColorValidValue, const SbColor &materialColorValue,
    uint32_t materialRevisionValue, PublicationCommit committed, void *context)
{
    SourceDisplayChanges changes;
    auto &patch = changes.patch;
    patch.visibleValid = patch.selectedValid = patch.highlightedValid = TRUE;
    patch.lineStyleValid = patch.lineWidthValid = patch.transparencyValid = patch.colorOverrideValid = TRUE;
    patch.visible = visibleValue; patch.selected = selectedValue; patch.highlighted = highlightedValue;
    patch.lineStyle = lineStyleValue; patch.lineWidth = lineWidthValue; patch.transparency = transparencyValue;
    patch.colorOverride = colorOverrideValue; patch.colorValid = colorOverrideValue; patch.color = colorValue;
    const bool displayChanged = filter_display_patch(*this, patch);
    const bool sourceChanged = sourceRevisionValid && this->sourceRevision.getValue() != sourceRevisionValue;
    const bool inputsChanged = this->inputsRevision.getValue() != inputsRevisionValue;
    const bool materialValueChanged = materialColorValidValue &&
	!database_source_color_equal(this->materialColor.getValue(), materialColorValue);
    changes.materialColor = this->materialColorValid.getValue() != materialColorValidValue || materialValueChanged;
    changes.materialRevision = this->materialRevision.getValue() != materialRevisionValue;
    if (!displayChanged && !sourceChanged && !inputsChanged && !changes.materialColor && !changes.materialRevision)
	return 0;
    if (sourceChanged || (this->materialColorValid.getValue() && !materialColorValidValue))
	changes.staleReason |= STALE_SOURCE;
    if (inputsChanged) changes.staleReason |= STALE_INPUTS;

    ConfigurationPublication publication(*this);
    auto &next = publication.next;
    apply_display_patch(next, patch);
    if (sourceChanged) next.sourceRevision = sourceRevisionValue;
    if (inputsChanged) next.inputsRevision = inputsRevisionValue;
    next.materialColorValid = materialColorValidValue;
    if (materialValueChanged) next.materialColor = materialColorValue;
    next.materialRevision = materialRevisionValue;
    return publication.publishDisplay(changes, committed, context) ? 1 : 0;
}

int
SoBRLDatabaseSource::applyDisplayPatch(const BObolDatabaseSourceDisplayPatch &patch)
{
    return this->applyDisplayPatch(patch, nullptr, nullptr);
}

int
SoBRLDatabaseSource::applyDisplayPatch(const BObolDatabaseSourceDisplayPatch &patch,
    PublicationCommit committed, void *context)
{
    SourceDisplayChanges changes;
    changes.patch = patch;
    if (!filter_display_patch(*this, changes.patch)) return 0;
    ConfigurationPublication publication(*this);
    apply_display_patch(publication.next, changes.patch);
    return publication.publishDisplay(changes, committed, context) ? 1 : 0;
}

int
SoBRLDatabaseSource::applyPresentationPatch(
    const BObolDatabaseSourcePresentationPatch &patch,
    PublicationCommit committed, void *context)
{
    if (!presentationPatchValid(patch))
	return -1;

    SourceDisplayChanges changes;
    changes.patch = patch.sourceDisplay;
    (void)filter_display_patch(*this, changes.patch);
    changes.presentation = &patch;

    ConfigurationPublication publication(*this);
    apply_display_patch(publication.next, changes.patch);
    return publication.publishDisplay(changes, committed, context) ? 1 : 0;
}

int
SoBRLDatabaseSource::setDisplayNameState(const char *name)
{
    return this->setDisplayNameState(name, nullptr, nullptr);
}

int
SoBRLDatabaseSource::setDisplayNameState(const char *name, PublicationCommit committed, void *context)
{
    const char *nextName = name ? name : "";
    if (database_source_string_equal(this->displayName.getValue(), nextName))
	return 0;

    ConfigurationPublication publication(*this);
    publication.next.displayName = nextName;
    publication.publishMetadata(MetadataIntent::DisplayName, committed, context);
    return 1;
}

int
SoBRLDatabaseSource::setHierarchyState(
    const char *sourceParentInstanceKey,
    uint32_t sourceOccurrenceIndex,
    int sourceBooleanOperation)
{
    return this->setHierarchyState(sourceParentInstanceKey, sourceOccurrenceIndex, sourceBooleanOperation, nullptr, nullptr);
}

int
SoBRLDatabaseSource::setHierarchyState(const char *sourceParentInstanceKey,
    uint32_t sourceOccurrenceIndex, int sourceBooleanOperation, PublicationCommit committed, void *context)
{
    const char *nextParent = sourceParentInstanceKey ?
	sourceParentInstanceKey : "";
    int nextOperation = sourceBooleanOperation;
    if (nextOperation != BOOLEAN_SUBTRACT &&
	nextOperation != BOOLEAN_INTERSECT)
	nextOperation = BOOLEAN_UNION;

    if (database_source_string_equal(this->parentInstanceKey.getValue(),
	    nextParent) &&
	this->occurrenceIndex.getValue() == sourceOccurrenceIndex &&
	this->booleanOperation.getValue() == nextOperation)
	return 0;

    ConfigurationPublication publication(*this);
    publication.next.parentInstanceKey = nextParent;
    publication.next.occurrenceIndex = sourceOccurrenceIndex;
    publication.next.booleanOperation = nextOperation;
    publication.publishMetadata(MetadataIntent::Hierarchy, committed, context);
    return 1;
}

int
SoBRLDatabaseSource::setMaterialPolicyState(int nextMaterialPolicy)
{
    return this->setMaterialPolicyState(nextMaterialPolicy, nullptr, nullptr);
}

int
SoBRLDatabaseSource::setMaterialPolicyState(int nextMaterialPolicy, PublicationCommit committed, void *context)
{
    if (nextMaterialPolicy != MATERIAL_DATABASE)
	nextMaterialPolicy = MATERIAL_INHERIT;
    if (this->materialPolicy.getValue() == nextMaterialPolicy)
	return 0;

    ConfigurationPublication publication(*this);
    publication.next.materialPolicy = nextMaterialPolicy;
    publication.publishMetadata(MetadataIntent::MaterialPolicy, committed, context);
    return 1;
}

int
SoBRLDatabaseSource::setDrawModeState(int nextDrawMode)
{
    const int mode = nextDrawMode == SHADED ? SHADED : WIREFRAME;
    return this->publishDrawRepresentationState(mode, this->representationKey.getValue().getString(),
	this->representationMode.getValue(), ConfigurationIntent::Draw, nullptr, nullptr);
}

int
SoBRLDatabaseSource::publishDrawRepresentationState(int mode, const char *key, int representation,
    ConfigurationIntent intent, PublicationCommit committed, void *context)
{
    const char *nextKey = key ? key : "";
    const bool drawChanged = this->drawMode.getValue() != mode;
    const bool representationChanged = !database_source_string_equal(this->representationKey.getValue(), nextKey) ||
	this->representationMode.getValue() != representation;
    if (!drawChanged && !representationChanged) return 0;
    const bool preserveExternalRealization = intent == ConfigurationIntent::Draw &&
	source_external_realization_supports_draw_mode(*this, mode);
    ConfigurationPublication publication(*this);
    publication.next.drawMode = mode;
    publication.next.representationKey = nextKey;
    publication.next.representationMode = representation;
    if (preserveExternalRealization)
	publication.next.realizationIdentity = source_realization_identity(&publication.next);
    publication.publish(preserveExternalRealization ? STALE_NONE : STALE_DRAW, representationChanged, committed, context);
    return 1;
}

int
SoBRLDatabaseSource::setRepresentationState(const char *sourceRepresentationKey, int sourceRepresentationMode)
{
    return this->publishDrawRepresentationState(this->drawMode.getValue(), sourceRepresentationKey,
	sourceRepresentationMode, ConfigurationIntent::Representation, nullptr, nullptr);
}

int
SoBRLDatabaseSource::retargetDatabaseSourceInstance(const char *sourceInstanceKey,
    const char *sourcePath, uint32_t revision)
{
    return this->retargetDatabaseSourceInstance(sourceInstanceKey, sourcePath, revision, nullptr, nullptr);
}

int
SoBRLDatabaseSource::retargetDatabaseSourceInstance(const char *sourceInstanceKey,
    const char *sourcePath, uint32_t revision, PublicationCommit committed, void *context)
{
    if (!sourcePath || !sourcePath[0]) return -1;
    const char *instance = sourceInstanceKey && sourceInstanceKey[0] ? sourceInstanceKey : sourcePath;
    const bool pathChanged = !database_source_string_equal(this->path.getValue(), sourcePath);
    const bool instanceChanged = !database_source_string_equal(this->instanceKey.getValue(), instance);
    if (!revision) {
	revision = this->sourceRevision.getValue();
	if (pathChanged || instanceChanged) revision = bobol_identity_successor_or_terminate(revision);
    }
    const bool revisionChanged = this->sourceRevision.getValue() != revision;
    if (!pathChanged && !instanceChanged && !revisionChanged) return 0;
    ConfigurationPublication publication(*this);
    publication.next.instanceKey = instance;
    publication.next.path = sourcePath;
    publication.next.sourceRevision = revision;
    publication.publish(pathChanged || revisionChanged ? STALE_SOURCE : STALE_NONE, true, committed, context);
    return 1;
}

static uint32_t
source_configuration_stale_reason(const SoBRLDatabaseSource &source, const char *instance,
    const char *path, const char *representation, int representationMode, struct db_i *database,
    int drawMode, uint32_t revision)
{
    path = path ? path : "";
    instance = instance && instance[0] ? instance : path;
    representation = representation && representation[0] ? representation : instance;
    drawMode = drawMode == SoBRLDatabaseSource::SHADED ? SoBRLDatabaseSource::SHADED : SoBRLDatabaseSource::WIREFRAME;
    uint32_t reason = SoBRLDatabaseSource::STALE_NONE;
    if (source.getDatabase() != database) reason |= SoBRLDatabaseSource::STALE_DATABASE;
    if (source.drawMode.getValue() != drawMode || source.representationMode.getValue() != representationMode)
	reason |= SoBRLDatabaseSource::STALE_DRAW;
    if (!database_source_string_equal(source.path.getValue(), path) ||
	!database_source_string_equal(source.instanceKey.getValue(), instance) ||
	!database_source_string_equal(source.representationKey.getValue(), representation) ||
	source.sourceRevision.getValue() != revision) reason |= SoBRLDatabaseSource::STALE_SOURCE;
    return reason;
}

void
SoBRLDatabaseSource::configureDatabaseSourceInstanceRepresentation(
    const char *sourceInstanceKey,
    const char *sourcePath,
    const char *sourceRepresentationKey,
    int sourceRepresentationMode,
    struct db_i *database,
    int mode,
    uint32_t revision)
{
    const int sanitizedMode = mode == SHADED ? SHADED : WIREFRAME;
    const char *effectivePath = sourcePath ? sourcePath : "";
    const char *effectiveInstanceKey = sourceInstanceKey && sourceInstanceKey[0] ? sourceInstanceKey : effectivePath;
    const char *effectiveRepresentationKey = sourceRepresentationKey && sourceRepresentationKey[0] ?
	sourceRepresentationKey : effectiveInstanceKey;
    const uint32_t reason = source_configuration_stale_reason(*this, effectiveInstanceKey,
	effectivePath, effectiveRepresentationKey, sourceRepresentationMode, database, sanitizedMode, revision);
    if (!reason && !this->auxiliarySource.getValue()) return;

    ConfigurationPublication publication(*this);
    // Arguments may borrow live fields: copy them all before publishing any value.
    publication.next.instanceKey = effectiveInstanceKey;
    publication.next.path = effectivePath;
    publication.next.representationKey = effectiveRepresentationKey;
    publication.next.representationMode = sourceRepresentationMode;
    publication.next.drawMode = sanitizedMode;
    publication.next.sourceRevision = revision;
    publication.next.auxiliarySource = FALSE;
    publication.database = database;
    publication.publish(reason);
}

/* Placement and child paths are one publication, whether replacing the primary
 * drawing or a named auxiliary. Existing unrelated children remain retained. */

/* Source state, owned metadata and placement commit together. A named auxiliary
 * inherits placement metadata, but never another transform; ordinary nested
 * sources retain their own state. Prepare every participant before committing. */
class SoBRLDatabaseSource::StatePublication {
public:
    explicit StatePublication(SoBRLDatabaseSource &target) : source(target), configuration(target) {}
    SoBRLDatabaseSource &next() { return this->configuration.next; }
    void prepare(std::unordered_set<SoNode *> &visited)
    {
	this->prepare(visited, [&](auto &shape) { sync_shape_placement_state(&shape, &this->next()); }, true);
    }
    template <typename Prepare>
    void prepare(std::unordered_set<SoNode *> &visited, Prepare prepareShape, bool placement)
    {
	std::vector<SoNode *> nextChildren;
	if (placement) nextChildren.reserve(size_t(this->source.getNumChildren()));
	for (int i = 0; i < this->source.getNumChildren(); ++i) {
	    SoNode *child = this->source.getChild(i);
	    if (placement) nextChildren.push_back(child);
	    this->prepareChild(child, visited, prepareShape, placement);
	}
	if (placement)
	    this->children = std::make_unique<PreparedSourceChildren>(this->source, this->next(), std::move(nextChildren));
	this->fields = std::make_unique<PreparedScalarFields>(this->source, this->next());
    }
    void publish(PublicationCommit committed, void *context)
    {
	this->commit();
	if (committed) committed(context);
	this->restore();
	std::exception_ptr failure;
	this->notify(failure);
	if (failure) std::rethrow_exception(failure);
    }
private:
    friend class SoBRLDatabaseSource;
    template <typename Prepare>
    void prepareChild(SoNode *child, std::unordered_set<SoNode *> &visited, Prepare prepareShape, bool placement)
    {
	if (!visited.insert(child).second) return;
	if (child->isOfType(SoBRLDatabaseSource::getClassTypeId())) {
	    auto &nested = *static_cast<SoBRLDatabaseSource *>(child);
	    if (!placement || !nested.auxiliarySource.getValue()) return;
	    auto edit = std::make_unique<StatePublication>(nested);
	    sync_shape_placement_state(&edit->next(), &this->next());
	    edit->prepare(visited);
	    this->auxiliaries.push_back(std::move(edit));
	} else if (child->isOfType(SoBRLVListShape::getClassTypeId())) {
	    this->prepareShape(*static_cast<SoBRLVListShape *>(child), prepareShape);
	} else if (child->isOfType(SoBRLMeshShape::getClassTypeId())) {
	    this->prepareShape(*static_cast<SoBRLMeshShape *>(child), prepareShape);
	} else if (child->isOfType(SoGroup::getClassTypeId())) {
	    auto &group = *static_cast<SoGroup *>(child);
	    for (int i = 0; i < group.getNumChildren(); ++i) this->prepareChild(group.getChild(i), visited, prepareShape, placement);
	}
    }
    template <typename Shape, typename Prepare>
    void prepareShape(Shape &shape, Prepare prepare)
    {
	auto edit = std::make_unique<PreparedOwnedMetadata>(shape, prepare);
	if (edit->changed()) this->shapes.push_back(std::move(edit));
    }
    void commit()
    {
	this->fields->commit();
	for (auto &shape : this->shapes) shape->commit();
	if (this->children) {
	    this->children->commit();
	    this->source.syncCompactInstancePlacementState();
	    this->source.markDisplayMeshLodDirty();
	}
	this->source.markCompiledAssemblyDirty();
	this->source.markCadBatchDirty();
	for (auto &auxiliary : this->auxiliaries) auxiliary->commit();
    }
    void restore()
    {
	this->fields->restore();
	for (auto &shape : this->shapes) shape->restore();
	if (this->children) this->children->restore();
	for (auto &auxiliary : this->auxiliaries) auxiliary->restore();
    }
    void notify(std::exception_ptr &failure)
    {
	this->fields->notify(failure);
	for (auto &shape : this->shapes) shape->notify(failure);
	if (this->children) this->children->notify(failure);
	for (auto &auxiliary : this->auxiliaries) auxiliary->notify(failure);
    }
    SoBRLDatabaseSource &source;
    ConfigurationPublication configuration;
    std::vector<std::unique_ptr<PreparedOwnedMetadata>> shapes;
    std::vector<std::unique_ptr<StatePublication>> auxiliaries;
    std::unique_ptr<PreparedSourceChildren> children;
    std::unique_ptr<PreparedScalarFields> fields;
};

static bool
source_placement_transform_matches(const SoBRLDatabaseSource &source, SbBool valid, const SbMatrix &matrix)
{
    const bool expected = valid && !source.auxiliarySource.getValue();
    bool found = false;
    for (int i = 0; i < source.getNumChildren(); ++i) {
	const SoNode *child = source.getChild(i);
	if (!node_is_source_placement_transform(child)) continue;
	if (!expected || found || i != 0 ||
	    !static_cast<const SoMatrixTransform *>(child)->matrix.getValue().equals(matrix, 0.000001f))
	    return false;
	found = true;
    }
    return found == expected;
}

static bool
source_placement_state_matches(const SoBRLDatabaseSource &source, SbBool matrixValid,
    const SbMatrix &matrix, SbBool centerValid, const SbVec3f &center, SbBool sizeValid, float size)
{
    return source.drawMatrixValid.getValue() == matrixValid &&
	source.drawMatrix.getValue().equals(matrix, 0.000001f) &&
	source.drawCenterValid.getValue() == centerValid &&
	database_source_vec3f_equal(source.drawCenter.getValue(), center) &&
	source.drawSizeValid.getValue() == sizeValid &&
	!database_source_float_different(source.drawSize.getValue(), size) &&
	source_placement_transform_matches(source, matrixValid, matrix);
}

int
SoBRLDatabaseSource::setPlacementState(SbBool matrixValid, const SbMatrix &matrix,
    SbBool centerValid, const SbVec3f &center, SbBool sizeValid, float size)
{
    return this->setPlacementState(matrixValid, matrix, centerValid, center, sizeValid, size, nullptr, nullptr);
}

int
SoBRLDatabaseSource::setPlacementState(SbBool matrixValid, const SbMatrix &matrix,
    SbBool centerValid, const SbVec3f &center, SbBool sizeValid, float size,
    PublicationCommit committed, void *context)
{
    const bool matrixChanged = !this->drawMatrix.getValue().equals(matrix, 0.000001f);
    const bool centerChanged = !database_source_vec3f_equal(this->drawCenter.getValue(), center);
    const bool sizeChanged = database_source_float_different(this->drawSize.getValue(), size);
    if (source_placement_state_matches(*this, matrixValid, matrix, centerValid, center, sizeValid, size))
	return 0;

    StatePublication publication(*this);
    auto &next = publication.next();
    next.drawMatrixValid = matrixValid;
    if (matrixChanged) next.drawMatrix = matrix;
    next.drawCenterValid = centerValid;
    if (centerChanged) next.drawCenter = center;
    next.drawSizeValid = sizeValid;
    if (sizeChanged) next.drawSize = size;
    std::unordered_set<SoNode *> visited{this};
    publication.prepare(visited);
    publication.publish(committed, context);
    return 1;
}

int
SoBRLDatabaseSource::publishState(const BObolDatabaseSourcePublishState &state, uint32_t revision,
    PublicationCommit committed, void *context)
{
    StatePublication publication(*this);
    auto &next = publication.next();
    (void)next.d->setDatabaseBinding(this->getDatabase());

    // Normalize through the existing setters on a private scalar candidate.
    // No live geometry, compact registry or external observers are copied.
    const bool policyChanged = state.materialPolicyValid && next.setMaterialPolicyState(state.materialPolicy) > 0;
    uint32_t reason = source_configuration_stale_reason(*this, state.sourceInstanceKey,
	state.sourcePath, state.sourceRepresentationKey, state.representationMode,
	state.database, state.drawMode, revision);
    const bool retiresExternalRealization = state.roleFlagsValid &&
	(this->realizationRoleFlags.getValue() & REALIZATION_ROLE_EXTERNAL) &&
	!(state.roleFlags & REALIZATION_ROLE_EXTERNAL);
    if (retiresExternalRealization)
	reason |= STALE_SOURCE;
    const bool configured = reason || this->auxiliarySource.getValue();
    next.configureDatabaseSourceInstanceRepresentation(state.sourceInstanceKey, state.sourcePath,
	state.sourceRepresentationKey, state.representationMode, state.database, state.drawMode, revision);
    if (retiresExternalRealization)
	next.markStale(STALE_SOURCE);

    bool displayChanged = false;
    if (state.sourceRevisionValid || state.inputsRevision != 0 ||
	next.visible.getValue() != state.visible || next.selected.getValue() != state.selected ||
	next.highlighted.getValue() != state.highlighted || next.lineStyle.getValue() != state.lineStyle ||
	next.lineWidth.getValue() != state.lineWidth ||
	database_source_float_different(next.transparency.getValue(), state.transparency) ||
	next.colorOverride.getValue() != state.colorOverride ||
	(state.colorOverride && !database_source_color_equal(next.color.getValue(), state.color)) ||
	next.materialColorValid.getValue() != state.materialColorValid ||
	(state.materialColorValid && !database_source_color_equal(next.materialColor.getValue(), state.materialColor)) ||
	next.materialRevision.getValue() != state.materialRevision) {
	if (next.inputsRevision.getValue() != state.inputsRevision) reason |= STALE_INPUTS;
	if (next.materialColorValid.getValue() && !state.materialColorValid) reason |= STALE_SOURCE;
	displayChanged = next.setDisplayState(state.sourceRevisionValid, revision, state.inputsRevision,
	    state.visible, state.selected, state.highlighted, state.lineStyle, state.lineWidth,
	    state.transparency, state.colorOverride, state.color, state.materialColorValid,
	    state.materialColor, state.materialRevision) > 0;
    }
    if (next.shadedEdges.getValue() != state.shadedEdges) {
	next.shadedEdges = state.shadedEdges;
	displayChanged = true;
    }
    const bool rolesChanged = state.roleFlagsValid && next.setRealizationRoleFlags(state.roleFlags) > 0;
    const bool viewChanged = state.viewPolicyValid && next.setRealizationViewPolicy(state.viewDependent,
	state.csgLodEnabled, state.meshLodEnabled, state.viewScale, state.lodScale, state.viewWidth,
	state.viewHeight, state.botThreshold, state.curveScale, state.pointScale) > 0;
    const bool realizationChanged = state.realizationStateValid &&
	next.setRealizationState(state.realizationStatus,
	    state.realizedSourceRevision, state.realizedInputsRevision,
	    state.staleReason, state.realizationDiagnostic) > 0;
    const bool placementChanged = state.placementValid &&
	!source_placement_state_matches(*this, state.drawMatrixValid, state.drawMatrix,
	    state.drawCenterValid, state.drawCenter, state.drawSizeValid, state.drawSize);
    if (placementChanged)
	next.setPlacementState(state.drawMatrixValid, state.drawMatrix, state.drawCenterValid,
	    state.drawCenter, state.drawSizeValid, state.drawSize);
    if (!configured && !policyChanged && !displayChanged && !rolesChanged &&
	!viewChanged && !realizationChanged && !placementChanged)
	return 0;

    SourceDisplayChanges display;
    visit_display_patch(next, display.patch, [](const auto &field, SbBool &valid, auto &value) {
	valid = TRUE;
	value = field.getValue();
    });
    (void)filter_display_patch(*this, display.patch);
    display.materialColor = this->materialColorValid.getValue() != next.materialColorValid.getValue() ||
	!database_source_color_equal(this->materialColor.getValue(), next.materialColor.getValue());
    display.materialRevision = this->materialRevision.getValue() != next.materialRevision.getValue();
    BObolMaterialColorSweep sweep(state.database);
    std::unordered_set<SoNode *> visited{this};
    publication.prepare(visited, [&](auto &shape) {
	if (configured) sync_shape_source_state(&shape, &next);
	else if (reason || viewChanged || realizationChanged)
	    sync_shape_owner_state(&shape, &next);
	if (placementChanged) sync_shape_placement_state(&shape, &next);
	if (!shape.databaseIntent.getValue() && shape.nonDatabaseSource.getValue()) return;
	apply_display_patch(shape, display.patch);
	if (policyChanged || display.materialColor) prepare_shape_material_policy(shape, next, sweep);
	else if (display.materialRevision) shape.materialRevision = next.materialRevision.getValue();
    }, placementChanged);
    PreparedCompactDisplay compact(this->d->compactIndex, next, display, *this->d, this->isCompactOccurrenceRegistry());

    (void)this->d->setDatabaseBinding(state.database);
    publication.commit();
    if (configured) compact_sync_draw_mode(this->d->compactIndex, *this);
    compact.commit();
    if (policyChanged) compact_sync_material_policy(this->d->compactIndex, *this);
    if (invalidation_revokes_source_contract(reason))
	this->revokeSourceResourceAuthority();
    this->markDisplayMeshLodVisibilityDirty(compact.visibilityChangedEntries());
    if (committed) committed(context);
    publication.restore();
    std::exception_ptr failure;
    publication.notify(failure);
    if (failure) std::rethrow_exception(failure);
    return 1;
}


int
SoBRLDatabaseSource::publishCompactSnapshot(
    const BObolSourceRealizationStamp &stamp,
    const std::vector<BObolCompactOccurrence> &occurrences,
    const SbBox3f *certifiedBounds,
    const BObolCompactSourceProfile *profile,
    BObolSourceRealizationEffects *effects)
{
    return BObolPreparedSourcePublication::publishCompactSnapshot(*this,
	stamp, occurrences, certifiedBounds, profile, effects);
}


// Local Variables:
// tab-width: 8
// mode: C++
// c-basic-offset: 4
// indent-tabs-mode: t
// c-file-style: "stroustrup"
// End:
// ex: shiftwidth=4 tabstop=8
