/*      D A T A B A S E _ S O U R C E _ C A C H E . C P P
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 */

/** @file database_source_cache.cpp
 *
 * Shared realization-cache ownership and mutation.  This unit deliberately
 * has no source-tree realization policy; it only manages reusable geometry.
 */

#include "common.h"

#include "BObol/BDatabaseSource.h"
#include "cad_publication_private.h"
#include "database_source_private.h"
#include "database_source_realization.h"

#include <map>
#include <memory>
#include <set>
#include <string>
#include <utility>
#include <vector>

BObolDatabaseSourceRealizationCache::BObolDatabaseSourceRealizationCache(void)
{
}

BObolDatabaseSourceRealizationCache::~BObolDatabaseSourceRealizationCache(void)
{
}

void
BObolDatabaseSourceRealizationCache::clear(void) noexcept
{
    BObolDatabaseSourceRealizationCache retired;
    this->swap(retired);
}

void
BObolDatabaseSourceRealizationCache::swap(
    BObolDatabaseSourceRealizationCache &other) noexcept
{
    this->sharedWireCadGeometry.swap(other.sharedWireCadGeometry);
    this->sharedMeshVListCadGeometry.swap(other.sharedMeshVListCadGeometry);
    this->sharedMeshCadGeometry.swap(other.sharedMeshCadGeometry);
}

std::string
bobol_realization_cache_object_name(const std::string &path)
{
    const size_t slash = path.find_last_of('/');
    return slash == std::string::npos ? path : path.substr(slash + 1);
}

template <typename Map, typename Match>
static void
extract_realization_cache_entries(Map &values, Map &retired, Match match)
{
    for (auto it = values.begin(); it != values.end();) {
	auto current = it++;
	if (match(current->first))
	    retired.insert(values.extract(current));
    }
}

void
BObolDatabaseSourceRealizationCache::eraseObject(const std::string &path)
{
    const std::string name = bobol_realization_cache_object_name(path);
    if (name.empty())
	return;
    const std::string prefix = name + ":";
    auto matches = [&name, &prefix](const std::string &key) {
	return key == name || key.compare(0, prefix.size(), prefix) == 0;
    };
    BObolDatabaseSourceRealizationCache retired;
    extract_realization_cache_entries(this->sharedWireCadGeometry,
	retired.sharedWireCadGeometry, matches);
    extract_realization_cache_entries(this->sharedMeshVListCadGeometry,
	retired.sharedMeshVListCadGeometry, matches);
    extract_realization_cache_entries(this->sharedMeshCadGeometry,
	retired.sharedMeshCadGeometry, matches);
}

template <typename Map>
class PreparedRealizationCacheMapRename {
public:
    PreparedRealizationCacheMapRename(Map &values,
	const std::string &oldName, const std::string &newName) : target(values)
    {
	auto stage = [&](const auto &entry) {
	    const std::string nextKey = newName +
		entry.first.substr(oldName.size());
	    this->removedKeys.insert(entry.first);
	    this->removedKeys.insert(nextKey);
	    this->next.emplace(nextKey, entry.second);
	};
	auto exact = values.find(oldName);
	if (exact != values.end())
	    stage(*exact);
	const std::string prefix = oldName + ":";
	for (auto it = values.lower_bound(prefix); it != values.end() &&
	    it->first.compare(0, prefix.size(), prefix) == 0; ++it)
	    stage(*it);
    }
    void commit() noexcept
    {
	for (const auto &key : this->removedKeys) {
	    auto found = this->target.find(key);
	    if (found != this->target.end())
		this->retired.insert(this->target.extract(found));
	}
	for (auto it = this->next.begin(); it != this->next.end();) {
	    auto current = it++;
	    this->target.insert(this->next.extract(current));
	}
    }
private:
    Map &target;
    Map next;
    Map retired;
    std::set<std::string> removedKeys;
};

struct BObolDatabaseSourceRealizationCache::ObjectRename::Impl {
    Impl(BObolDatabaseSourceRealizationCache &cache,
	const std::string &oldName, const std::string &newName) :
	wireCad(cache.sharedWireCadGeometry, oldName, newName),
	meshWireCad(cache.sharedMeshVListCadGeometry, oldName, newName),
	meshCad(cache.sharedMeshCadGeometry, oldName, newName)
    {
    }
    void commit() noexcept
    {
	wireCad.commit(); meshWireCad.commit(); meshCad.commit();
    }
    PreparedRealizationCacheMapRename<decltype(BObolDatabaseSourceRealizationCache::sharedWireCadGeometry)> wireCad;
    PreparedRealizationCacheMapRename<decltype(BObolDatabaseSourceRealizationCache::sharedMeshVListCadGeometry)> meshWireCad;
    PreparedRealizationCacheMapRename<decltype(BObolDatabaseSourceRealizationCache::sharedMeshCadGeometry)> meshCad;
};

BObolDatabaseSourceRealizationCache::ObjectRename::ObjectRename(
    std::unique_ptr<Impl> prepared) : d(std::move(prepared))
{
}

BObolDatabaseSourceRealizationCache::ObjectRename::~ObjectRename() = default;

void
BObolDatabaseSourceRealizationCache::ObjectRename::commit() noexcept
{
    this->d->commit();
}

std::unique_ptr<BObolDatabaseSourceRealizationCache::ObjectRename>
BObolDatabaseSourceRealizationCache::prepareObjectRename(
    const std::string &oldPath, const std::string &newPath)
{
    const std::string oldName = bobol_realization_cache_object_name(oldPath);
    const std::string newName = bobol_realization_cache_object_name(newPath);
    return std::unique_ptr<ObjectRename>(new ObjectRename(
	std::make_unique<ObjectRename::Impl>(*this, oldName, newName)));
}

void
BObolDatabaseSourceRealizationCache::renameObject(
    const std::string &oldPath, const std::string &newPath)
{
    const std::string oldName = bobol_realization_cache_object_name(oldPath);
    const std::string newName = bobol_realization_cache_object_name(newPath);
    if (oldName.empty() || newName.empty() || oldName == newName)
	return;
    auto prepared = this->prepareObjectRename(oldName, newName);
    prepared->commit();
}

void
BObolDatabaseSourceRealizationCache::eraseViewVariants(void) noexcept
{
    static const char marker[] = ":view-lod:";
    auto matches = [](const std::string &key) {
	return key.find(marker) != std::string::npos;
    };
    BObolDatabaseSourceRealizationCache retired;
    extract_realization_cache_entries(this->sharedWireCadGeometry,
	retired.sharedWireCadGeometry, matches);
    extract_realization_cache_entries(this->sharedMeshVListCadGeometry,
	retired.sharedMeshVListCadGeometry, matches);
    extract_realization_cache_entries(this->sharedMeshCadGeometry,
	retired.sharedMeshCadGeometry, matches);
}

static std::shared_ptr<const Obol::PartGeometry>
store_cached_part_geometry(
    BObolRealizationCacheMap<BObolCachedPartGeometry> &cache,
    const std::string &key, Obol::PartGeometryBuilder &&geometry,
    const char *sourceType, const char *geometryKind, const SbBox3f *bounds,
    bool lodBacked, const BObolSourceMeshRequest *sourceMeshRequest,
    bool viewDependentCsgGeometry)
{
    if (key.empty())
	return std::shared_ptr<const Obol::PartGeometry>();

    const std::shared_ptr<const Obol::PartGeometry> sharedGeometry =
	bobol_cad_build_geometry(
	    std::move(geometry), "realization-cache insertion");
    if (!sharedGeometry)
	return std::shared_ptr<const Obol::PartGeometry>();

    BObolCachedPartGeometry &stored = cache[key];
    stored.geometry = sharedGeometry;
    stored.sourceType = sourceType ? sourceType : "";
    stored.geometryKind = geometryKind ? geometryKind : "";
    if (bounds)
	stored.bounds = *bounds;
    else
	stored.bounds = compact_part_geometry_bounds(stored.geometry);
    stored.geometryTransform = SbMatrix::identity();
    stored.viewDependentCsgGeometry = viewDependentCsgGeometry;
    stored.lodBacked = lodBacked;
    stored.sourceMeshRequestValid = sourceMeshRequest != NULL;
    if (sourceMeshRequest)
	stored.sourceMeshRequest = *sourceMeshRequest;
    return stored.geometry;
}

static std::shared_ptr<const Obol::PartGeometry>
store_cached_part_geometry_reference(
    BObolRealizationCacheMap<BObolCachedPartGeometry> &cache,
    const std::string &key, const std::shared_ptr<const Obol::PartGeometry> &geometry,
    const SbMatrix &geometryTransform, const char *sourceType,
    const char *geometryKind, const SbBox3f *bounds, bool lodBacked,
    const BObolSourceMeshRequest *sourceMeshRequest,
    bool viewDependentCsgGeometry)
{
    if (key.empty() || !geometry)
	return std::shared_ptr<const Obol::PartGeometry>();

    BObolCachedPartGeometry &stored = cache[key];
    stored.geometry = geometry;
    stored.sourceType = sourceType ? sourceType : "";
    stored.geometryKind = geometryKind ? geometryKind : "";
    if (bounds)
	stored.bounds = *bounds;
    else
	stored.bounds = database_source_transform_bounds(
	    compact_part_geometry_bounds(geometry), geometryTransform);
    stored.geometryTransform = geometryTransform;
    stored.viewDependentCsgGeometry = viewDependentCsgGeometry;
    stored.lodBacked = lodBacked;
    stored.sourceMeshRequestValid = sourceMeshRequest != NULL;
    if (sourceMeshRequest)
	stored.sourceMeshRequest = *sourceMeshRequest;
    return stored.geometry;
}

std::shared_ptr<const Obol::PartGeometry>
BObolDatabaseSourceRealizationCache::storeWireCadGeometry(
    const std::string &key, Obol::PartGeometryBuilder &&geometry,
    const char *sourceType, const char *geometryKind, const SbBox3f *bounds,
    bool lodBacked, const BObolSourceMeshRequest *sourceMeshRequest,
    bool viewDependentCsgGeometry)
{
    return store_cached_part_geometry(this->sharedWireCadGeometry, key,
	std::move(geometry), sourceType, geometryKind, bounds, lodBacked,
	sourceMeshRequest, viewDependentCsgGeometry);
}

std::shared_ptr<const Obol::PartGeometry>
BObolDatabaseSourceRealizationCache::storeMeshVListCadGeometry(
    const std::string &key, Obol::PartGeometryBuilder &&geometry,
    const char *sourceType, const char *geometryKind, const SbBox3f *bounds,
    bool lodBacked, const BObolSourceMeshRequest *sourceMeshRequest,
    bool viewDependentCsgGeometry)
{
    return store_cached_part_geometry(this->sharedMeshVListCadGeometry, key,
	std::move(geometry), sourceType, geometryKind, bounds, lodBacked,
	sourceMeshRequest, viewDependentCsgGeometry);
}

std::shared_ptr<const Obol::PartGeometry>
BObolDatabaseSourceRealizationCache::storeMeshCadGeometry(
    const std::string &key, Obol::PartGeometryBuilder &&geometry,
    const char *sourceType, const char *geometryKind, const SbBox3f *bounds,
    bool lodBacked, const BObolSourceMeshRequest *sourceMeshRequest,
    bool viewDependentCsgGeometry)
{
    return store_cached_part_geometry(this->sharedMeshCadGeometry, key,
	std::move(geometry), sourceType, geometryKind, bounds, lodBacked,
	sourceMeshRequest, viewDependentCsgGeometry);
}

std::shared_ptr<const Obol::PartGeometry>
BObolDatabaseSourceRealizationCache::storeMeshCadGeometryReference(
    const std::string &key,
    const std::shared_ptr<const Obol::PartGeometry> &geometry,
    const SbMatrix &geometryTransform, const char *sourceType,
    const char *geometryKind, const SbBox3f *bounds, bool lodBacked,
    const BObolSourceMeshRequest *sourceMeshRequest,
    bool viewDependentCsgGeometry)
{
    return store_cached_part_geometry_reference(this->sharedMeshCadGeometry,
	key, geometry, geometryTransform, sourceType, geometryKind, bounds,
	lodBacked, sourceMeshRequest, viewDependentCsgGeometry);
}

static const BObolCachedPartGeometry *
find_cached_part_geometry(
    const BObolRealizationCacheMap<BObolCachedPartGeometry> &cache,
    const std::string &key)
{
    auto found = cache.find(key);
    return found == cache.end() || !found->second.geometry ? NULL :
	&found->second;
}

const BObolCachedPartGeometry *
BObolDatabaseSourceRealizationCache::findWireCadGeometry(
    const std::string &key) const
{
    return find_cached_part_geometry(this->sharedWireCadGeometry, key);
}

const BObolCachedPartGeometry *
BObolDatabaseSourceRealizationCache::findMeshVListCadGeometry(
    const std::string &key) const
{
    return find_cached_part_geometry(this->sharedMeshVListCadGeometry, key);
}

const BObolCachedPartGeometry *
BObolDatabaseSourceRealizationCache::findMeshCadGeometry(
    const std::string &key) const
{
    return find_cached_part_geometry(this->sharedMeshCadGeometry, key);
}
