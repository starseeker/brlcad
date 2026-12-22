/* D A T A B A S E _ S O U R C E _ C O M P A C T _ R E G I S T R Y _ P R I V A T E . H
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 */

#ifndef LIBBOBOL_DATABASE_SOURCE_COMPACT_REGISTRY_PRIVATE_H
#define LIBBOBOL_DATABASE_SOURCE_COMPACT_REGISTRY_PRIVATE_H

#include "BObol/BDatabaseSource.h"
#include "cad_assembly_private.h"
#include "compact_occurrence_registry_private.h"
#include "database_source_private.h"

#include <Obol/cad/CadGeometry.h>

#include <algorithm>
#include <optional>
#include <stdexcept>
#include <string>

class SoBRLMeshShape;
class SoBRLVListShape;

struct compact_occurrence_build {
    BObolCompactOccurrence occurrence;
    SoBRLCadAssembly::InstanceSemantic semantic;
    Obol::InstanceStyle normalStyle;
    Obol::InstanceStyle selectedStyle;
    Obol::InstanceStyle highlightedStyle;
    SbBool stylesValid = FALSE;
    SbBool dashed = FALSE;
};

void compact_sync_shape_summary(BObolCompactInstanceEntry &entry);
int cad_part_key_for_geometry(const char *kind,
    const Obol::PartGeometry &geometry, std::string &key);
int cad_part_key_for_geometry(const char *kind,
    const Obol::PartGeometryBuilder &geometry, std::string &key);
int cad_vlist_part_geometry(const SoBRLVListShape *shape,
    Obol::PartGeometryBuilder &geometry);
int cad_mesh_part_geometry(const SoBRLMeshShape *shape,
    Obol::PartGeometryBuilder &geometry);
const char *compact_geometry_kind(const Obol::PartGeometry &geometry);
const char *compact_geometry_kind(const Obol::PartGeometryBuilder &geometry);
SoBRLCadAssembly::InstanceSemantic compact_semantic_from_summary(
    const BObolRealizedShapeSummary &summary);
void compact_add_occurrence(SoBRLDatabaseSource *source,
    BObolCompactInstanceIndex &index,
    const compact_occurrence_build &input,
    int &ordinal,
    int &unsupported,
    const BObolCompactOccurrenceRegistryState *presentation = nullptr);
bool compact_bounds_removal_requires_rebuild(const SbBox3f &aggregate,
    const SbBox3f &entry);
SbBool compact_index_source_bounds(BObolCompactInstanceIndex &index,
    SbBox3f &bounds);
void compact_prepare_installation(const BObolCompactInstanceIndex *current,
    BObolCompactInstanceIndex &next,
    const BObolCompactOccurrenceRegistryState &presentation);
void compact_commit_entry_geometry(BObolCompactInstanceIndex &index,
    size_t position, BObolCompactInstanceEntry &&entry) noexcept;
int compact_retarget_occurrence_paths(BObolCompactInstanceIndex &index,
    const char *oldPath, const char *newPath);

/* Only newly inserted, still-unpublished slots belong to this guard. Existing
 * values are read during preparation and written only in the no-allocation
 * commit. Capacity growth may survive a failed preparation; logical state may
 * not. Each occurrence uses a fixed number of these stack guards. */
template <typename Map>
class CompactPublicationSlot {
public:
    CompactPublicationSlot(Map &map, const typename Map::key_type &key,
	bool enabled = true) : map_(map), position_(map.end())
    {
	if (!enabled)
	    return;
	const auto result = map_.try_emplace(key);
	position_ = result.first;
	inserted_ = result.second;
    }
    ~CompactPublicationSlot()
    {
	if (inserted_)
	    map_.erase(position_);
    }
    CompactPublicationSlot(const CompactPublicationSlot &) = delete;
    CompactPublicationSlot &operator=(const CompactPublicationSlot &) = delete;
    typename Map::mapped_type &value() { return position_->second; }
    void commit() noexcept { inserted_ = false; }

private:
    Map &map_;
    typename Map::iterator position_;
    bool inserted_ = false;
};

template <typename T>
inline void
compact_prepare_push(std::vector<T> &values)
{
    if (values.size() < values.capacity())
	return;
    /* Preserve amortized growth when the producer has not reserved a certified
     * population. Reserving size()+1 for every leaf makes streaming quadratic. */
    const size_t growthFactor = 2;
    const size_t capacity = values.size() <= values.max_size() / growthFactor ?
	std::max(size_t(1), values.size() * growthFactor) : values.max_size();
    if (values.size() == values.max_size())
	throw std::length_error("compact occurrence capacity exhausted");
    values.reserve(capacity);
}

class CompactPartPublication {
public:
    CompactPartPublication(BObolCompactInstanceIndex &index,
	const std::shared_ptr<const Obol::PartGeometry> &geometry,
	const char *overviewPath = nullptr,
	const BObolCompactInstanceEntry *previousOverview = nullptr) :
	index_(index), geometry_(geometry)
    {
	if (previousOverview) {
	    part_ = previousOverview->part;
	    for (BObolCompactPartReference &part : index_.parts) {
		if (part.part == part_) {
		    overviewPart_ = &part;
		    break;
		}
	    }
	    if (!overviewPart_)
		return;
	    previousGeometry_ = previousOverview->geometry.get();
	} else {
	    const auto cached = index_.partIdByGeometry.find(geometry.get());
	    if (!overviewPath && cached != index_.partIdByGeometry.end() &&
		bobol_compact_geometry_identity_matches(cached->second, geometry)) {
		part_ = cached->second.part;
		valid_ = true;
		return;
	    }
	    std::string partKey;
	    if (overviewPath) {
		/* Evolving overview extents never share the leaf proxy's part. */
		partKey = "compact-lod-overview:";
		partKey += overviewPath;
	    } else {
		const char *kind = compact_geometry_kind(*geometry);
		if (!cad_part_key_for_geometry(kind, *geometry, partKey))
		    return;
	    }
	    const auto existing = index_.partIdByKey.find(partKey);
	    appendPart_ = existing == index_.partIdByKey.end();
	    part_ = appendPart_ ? Obol::CadIdBuilder::partId(partKey) :
		existing->second;
	    if (appendPart_) {
		partSlot_.emplace(index_.partIdByKey, partKey);
		compact_prepare_push(index_.parts);
	    }
	}
	geometrySlot_.emplace(index_.partIdByGeometry, geometry.get());
	valid_ = true;
    }

    bool valid() const { return valid_; }
    const Obol::PartId &part() const { return part_; }
    void commit() noexcept
    {
	if (appendPart_) {
	    index_.parts.push_back({part_, geometry_});
	    partSlot_->value() = part_;
	    partSlot_->commit();
	}
	if (overviewPart_)
	    overviewPart_->geometry = geometry_;
	if (geometrySlot_) {
	    geometrySlot_->value() = {geometry_, part_};
	    geometrySlot_->commit();
	}
	if (previousGeometry_ && previousGeometry_ != geometry_.get()) {
	    const auto old = index_.partIdByGeometry.find(previousGeometry_);
	    if (old != index_.partIdByGeometry.end() && old->second.part == part_)
		index_.partIdByGeometry.erase(old);
	}
    }

private:
    BObolCompactInstanceIndex &index_;
    const std::shared_ptr<const Obol::PartGeometry> &geometry_;
    Obol::PartId part_;
    BObolCompactPartReference *overviewPart_ = nullptr;
    const Obol::PartGeometry *previousGeometry_ = nullptr;
    std::optional<CompactPublicationSlot<decltype(index_.partIdByKey)>> partSlot_;
    std::optional<CompactPublicationSlot<decltype(index_.partIdByGeometry)>>
	geometrySlot_;
    bool appendPart_ = false;
    bool valid_ = false;
};

#endif /* LIBBOBOL_DATABASE_SOURCE_COMPACT_REGISTRY_PRIVATE_H */
