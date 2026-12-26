/*                  V I E W _ S T O R E . C P P                   
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 */

#include "common.h"
#include "view_store_private.h"

BObolFeatureHandle::BObolFeatureHandle(void) : id(0), revision(0)
{
}

BObolFeatureHandle::BObolFeatureHandle(uint64_t featureId,
	uint64_t featureRevision) : id(featureId), revision(featureRevision)
{
}

SbBool
BObolFeatureHandle::isValid(void) const
{
    return id != 0 && revision != 0 ? TRUE : FALSE;
}

BObolPolygonHandle::BObolPolygonHandle(void) : id(0), revision(0)
{
}

BObolPolygonHandle::BObolPolygonHandle(uint64_t polygonId,
	uint64_t polygonRevision) : id(polygonId), revision(polygonRevision)
{
}

SbBool
BObolPolygonHandle::isValid(void) const
{
    return id != 0 && revision != 0 ? TRUE : FALSE;
}

SbBool
operator==(const BObolFeatureHandle &a, const BObolFeatureHandle &b)
{
    return a.id == b.id && a.revision == b.revision ? TRUE : FALSE;
}

SbBool
operator!=(const BObolFeatureHandle &a, const BObolFeatureHandle &b)
{
    return !(a == b);
}

SbBool
operator==(const BObolPolygonHandle &a, const BObolPolygonHandle &b)
{
    return a.id == b.id && a.revision == b.revision ? TRUE : FALSE;
}

SbBool
operator!=(const BObolPolygonHandle &a, const BObolPolygonHandle &b)
{
    return !(a == b);
}

BObolFeatureStyle::BObolFeatureStyle(void) :
    hasVisible(FALSE),
    visible(TRUE),
    hasSelectable(FALSE),
    selectable(TRUE),
    hasColor(FALSE),
    color(1.0f, 1.0f, 1.0f),
    hasLineWidth(FALSE),
    lineWidth(1),
    hasLineStyle(FALSE),
    lineStyle(0),
    hasTransparency(FALSE),
    transparency(0.0f),
    hasArrow(FALSE),
    arrow(FALSE),
    hasArrowTip(FALSE),
    arrowTipLength(0.0f),
    arrowTipWidth(0.0f),
    hud(FALSE)
{
}

BObolCommandResult::BObolCommandResult(void) :
    status(BObolCommandResultStatus::None),
    feature(),
    polygon(),
    command(""),
    diagnostic("")
{
}

BObolFeatureOwner::BObolFeatureOwner(void) :
    ownerToken(NULL),
    ownerId(""),
    ownerRole(""),
    generation(0),
    resultCallback(NULL),
    callbackUserData(NULL)
{
}

BObolOverlayInfo::BObolOverlayInfo(void) :
    isOverlay(FALSE),
    ownerToken(NULL),
    role(BObolOverlayRole::None),
    overlayClass(BObolOverlayClass::None),
    lifecycle(BObolOverlayLifecycle::None),
    order(BObolOverlayOrder::Model),
    sortOrder(0),
    sourcePath("")
{
}

BObolLabel::BObolLabel(void) :
    text(""),
    point(0.0f, 0.0f, 0.0f),
    hasColor(FALSE),
    color(1.0f, 1.0f, 1.0f),
    hasLeader(FALSE),
    target(0.0f, 0.0f, 0.0f),
    anchor(0),
    arrow(FALSE),
    fontSize(20.0f),
    sourceId(0)
{
}

BObolLineLayer::BObolLineLayer(void) :
    name(""),
    points(),
    commands(),
    style()
{
}

BObolFeatureMetadata::BObolFeatureMetadata(void) :
    key(""),
    value("")
{
}

BObolFeaturePrimitiveMetadata::BObolFeaturePrimitiveMetadata(void) :
    primitiveIndex(-1),
    metadata()
{
}

BObolFeaturePrimitivePick::BObolFeaturePrimitivePick(void) :
    handle(),
    featureName(""),
    primitiveIndex(-1),
    metadata()
{
}

BObolFeatureSummary::BObolFeatureSummary(void) :
    exists(FALSE),
    visible(FALSE),
    realized(FALSE),
    kind(BObolFeatureKind::Unknown),
    scope(BObolFeatureScope::Shared),
    pointCount(0),
    commandCount(0),
    childCount(0),
    metadataCount(0),
    primitiveMetadataCount(0),
    selectedPrimitiveCount(0),
    highlightedPrimitiveCount(0),
    owner(),
    overlay()
{
}

BObolFeatureRecord::BObolFeatureRecord(void) :
    handle(),
    name(""),
    kind(BObolFeatureKind::Unknown),
    scope(BObolFeatureScope::Shared),
    style(),
    owner(),
    overlay(),
    realized(FALSE),
    points(),
    commands(),
    indices(),
    normals(),
    labels(),
    axesCenters(),
    halfAxesSize(1.0f),
    layers(),
    metadata(),
    primitiveMetadata(),
    selectedPrimitives(),
    highlightedPrimitives(),
    identity(""),
    editIntentId(""),
    editIntentRole(""),
    sourceRevision(0),
    inputsRevision(0)
{
}

BObolFeaturePublication::BObolFeaturePublication(void) :
    action(BObolFeaturePublicationAction::Replace),
    name(""),
    kind(BObolFeatureKind::Unknown),
    scope(BObolFeatureScope::Shared),
    style(),
    owner(),
    overlay(),
    points(),
    commands(),
    labels(),
    selectedPrimitives(),
    highlightedPrimitives(),
    identity(""),
    editIntentId(""),
    editIntentRole(""),
    sourceRevision(0),
    inputsRevision(0),
    customNode(NULL)
{
}

BObolFeatureStorePublication::BObolFeatureStorePublication(void) :
    store(NULL),
    features()
{
}

BObolPolygonVisual::BObolPolygonVisual(void) :
    edgeColor(1.0f, 1.0f, 0.0f),
    fillColor(0.0f, 0.0f, 1.0f),
    fill(FALSE),
    fillFlags(BOBOL_POLYGON_FILL_NONE),
    fillSlope(1.0f, 0.0f),
    fillSpacing(1.0f),
    viewZ(0.0f)
{
}

BObolPolygonRecord::BObolPolygonRecord(void) :
    handle(),
    name(""),
    scope(BObolFeatureScope::Shared),
    type(BObolPolygonType::General),
    selected(FALSE),
    fill(FALSE),
    fillFlags(BOBOL_POLYGON_FILL_NONE),
    fillSlope(1.0f, 0.0f),
    fillSpacing(1.0f),
    fillColor(0.0f, 0.0f, 1.0f),
    edgeColor(1.0f, 1.0f, 0.0f),
    currentContour(-1),
    currentPoint(-1),
    firstContourOpen(FALSE),
    contourCount(0),
    pointCount(0),
    originPoint(0.0f, 0.0f, 0.0f),
    viewZ(0.0f),
    sketchName(""),
    userData(NULL)
{
    HSET(this->viewPlane, 0.0, 0.0, 1.0, 0.0);
}

BObolSelectionRecord::BObolSelectionRecord(void) :
    path(""),
    feature(),
    owner(),
    kind(BOBOL_SELECTION_SELECTED_PATH),
    primitiveIndex(-1),
    hitDistance(0.0)
{
}


struct BObolSelectionStore::Impl {
    std::vector<BObolSelectionRecord> records;
};

BObolSelectionStore::BObolSelectionStore(void) : impl(new Impl)
{
}

BObolSelectionStore::~BObolSelectionStore(void)
{
    delete this->impl;
    this->impl = NULL;
}

void
BObolSelectionStore::clear(const BObolFeatureOwner *owner, int kind)
{
    if (!owner && kind == BOBOL_SELECTION_ALL) {
	this->impl->records.clear();
	return;
    }

    this->impl->records.erase(std::remove_if(
				  this->impl->records.begin(),
				  this->impl->records.end(),
    [owner, kind](const BObolSelectionRecord &rec) {
	return store_owner_matches(rec.owner, owner) &&
	       store_selection_kind_matches(rec.kind, kind);
    }),
    this->impl->records.end());
}

size_t
BObolSelectionStore::count(const BObolFeatureOwner *owner, int kind) const
{
    if (!owner && kind == BOBOL_SELECTION_ALL)
	return this->impl->records.size();

    size_t cnt = 0;
    for (size_t i = 0; i < this->impl->records.size(); i++) {
	const BObolSelectionRecord &rec = this->impl->records[i];
	if (store_owner_matches(rec.owner, owner) &&
	    store_selection_kind_matches(rec.kind, kind))
	    cnt++;
    }
    return cnt;
}

SbBool
BObolSelectionStore::containsPath(const SbString &path, int kind,
				    const BObolFeatureOwner *owner) const
{
    const std::string target = store_string(path);
    if (target.empty())
	return FALSE;
    for (size_t i = 0; i < this->impl->records.size(); i++) {
	const BObolSelectionRecord &rec = this->impl->records[i];
	if (store_string(rec.path) == target &&
	    store_owner_matches(rec.owner, owner) &&
	    store_selection_kind_matches(rec.kind, kind))
	    return TRUE;
    }
    return FALSE;
}

SbBool
BObolSelectionStore::addPath(const SbString &path, int kind,
			       const BObolFeatureOwner *owner)
{
    if (store_string(path).empty())
	return FALSE;
    int recordKind = store_selection_record_kind(kind);
    if (this->containsPath(path, recordKind, owner))
	return TRUE;
    BObolSelectionRecord rec;
    rec.path = path;
    rec.kind = recordKind;
    if (owner)
	rec.owner = *owner;
    this->impl->records.push_back(rec);
    return TRUE;
}

SbBool
BObolSelectionStore::setPath(const SbString &path, int kind,
			       const BObolFeatureOwner *owner)
{
    this->clear(owner, kind);
    if (store_string(path).empty())
	return TRUE;
    return this->addPath(path, kind, owner);
}

SbBool
BObolSelectionStore::removePath(const SbString &path, int kind,
				  const BObolFeatureOwner *owner)
{
    const std::string target = store_string(path);
    for (std::vector<BObolSelectionRecord>::iterator it =
	     this->impl->records.begin(); it != this->impl->records.end(); ++it) {
	if (store_string(it->path) == target &&
	    store_owner_matches(it->owner, owner) &&
	    store_selection_kind_matches(it->kind, kind)) {
	    this->impl->records.erase(it);
	    return TRUE;
	}
    }
    return FALSE;
}

SbBool
BObolSelectionStore::applyPathDelta(
    const std::vector<SbString> &addedPaths,
    const std::vector<SbString> &removedPaths,
    int kind,
    const BObolFeatureOwner *owner)
{
    const int recordKind = store_selection_record_kind(kind);
    std::unordered_set<std::string> removed;
    removed.reserve(removedPaths.size());
    for (const SbString &path : removedPaths) {
	const std::string value = store_string(path);
	if (!value.empty())
	    removed.insert(value);
    }

    std::unordered_set<std::string> existing;
    existing.reserve(this->impl->records.size() + addedPaths.size());
    std::vector<BObolSelectionRecord> next;
    next.reserve(this->impl->records.size() + addedPaths.size());
    for (const BObolSelectionRecord &record : this->impl->records) {
	const bool target = store_owner_matches(record.owner, owner) &&
	    store_selection_kind_matches(record.kind, recordKind);
	const std::string path = store_string(record.path);
	if (target && removed.find(path) != removed.end())
	    continue;
	if (target && !path.empty())
	    existing.insert(path);
	next.push_back(record);
    }

    for (const SbString &pathValue : addedPaths) {
	const std::string path = store_string(pathValue);
	if (path.empty() || !existing.insert(path).second)
	    continue;
	BObolSelectionRecord record;
	record.path = pathValue;
	record.kind = recordKind;
	if (owner)
	    record.owner = *owner;
	next.push_back(record);
    }
    this->impl->records.swap(next);
    return TRUE;
}

const BObolSelectionRecord *
BObolSelectionStore::record(size_t index) const
{
    return index < this->impl->records.size() ?
	   &this->impl->records[index] : NULL;
}

SbBool
BObolSelectionStore::addRecord(const BObolSelectionRecord &record)
{
    if (record.path.getLength() == 0)
	return FALSE;
    BObolSelectionRecord rec = record;
    if (rec.kind == BOBOL_SELECTION_ALL)
	rec.kind = BOBOL_SELECTION_SELECTED_PATH;
    if (this->containsPath(rec.path, rec.kind, &rec.owner))
	return TRUE;
    this->impl->records.push_back(rec);
    return TRUE;
}

SbBool
BObolSelectionStore::setRecords(
    const std::vector<BObolSelectionRecord> &records)
{
    this->impl->records.clear();
    for (size_t i = 0; i < records.size(); i++)
	this->addRecord(records[i]);
    return TRUE;
}

void
BObolSelectionStore::visitPaths(
    int (*callback)(const SbString &path, void *userData),
    void *userData,
    const BObolFeatureOwner *owner,
    int kind) const
{
    if (!callback)
	return;
    for (size_t i = 0; i < this->impl->records.size(); i++) {
	const BObolSelectionRecord &rec = this->impl->records[i];
	if (!store_owner_matches(rec.owner, owner) ||
	    !store_selection_kind_matches(rec.kind, kind))
	    continue;
	if (!callback(rec.path, userData))
	    return;
    }
}

SbBool
BObolSelectionStore::applyPickResults(
    const std::vector<BObolSelectionRecord> &records,
    void (*selectedPathCallback)(const SbString &path, void *userData),
    void *userData,
    const BObolFeatureOwner *owner)
{
    this->clear(owner, BOBOL_SELECTION_ALL);
    for (size_t i = 0; i < records.size(); i++) {
	BObolSelectionRecord rec = records[i];
	if (owner)
	    rec.owner = *owner;
	this->addRecord(rec);
	if (selectedPathCallback &&
	    store_selection_record_kind(rec.kind) ==
	    BOBOL_SELECTION_SELECTED_PATH)
	    selectedPathCallback(rec.path, userData);
    }
    return TRUE;
}
