/*                G E D _ D R A W _ C A C H E _ P R I V A T E . H
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 *
 * This library is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public License
 * version 2.1 as published by the Free Software Foundation.
 */
/** @file ged_draw_cache_private.h
 * Disposable native drawing records with checked cache transactions.
 */
#ifndef LIBGED_DRAW_CACHE_PRIVATE_H
#define LIBGED_DRAW_CACHE_PRIVATE_H
#include "common.h"
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <memory>
#include <string>
#include <type_traits>
#include "bu/cache.h"
#include "bu/hash.h"
#include "bu/log.h"
#include "bu/path.h"
#include "bu/vls.h"

class GedDrawCache {
public:
    explicit GedDrawCache(const char *name, size_t maximum_size = 0) :
	cache(bu_cache_open(name, 1, maximum_size))
    {}
    ~GedDrawCache()
    {
	if (cache && bu_cache_close(cache) != BRLCAD_OK)
	    bu_log("GED drawing cache could not close\n");
    }
    GedDrawCache(const GedDrawCache &) = delete;
    GedDrawCache &operator=(const GedDrawCache &) = delete;

    static std::unique_ptr<GedDrawCache> for_database(const char *filename)
    {
	if (!filename || !filename[0])
	    return nullptr;
	std::error_code error;
	const auto size = std::filesystem::file_size(filename, error);
	if (error)
	    return nullptr;
	const auto modified = std::filesystem::last_write_time(filename, error);
	if (error)
	    return nullptr;
	const std::string normalized = bu_path_normalize(filename);
	const auto hash = bu_data_hash(normalized.data(), normalized.size());
	struct bu_vls basename = BU_VLS_INIT_ZERO;
	bu_path_component(&basename, normalized.c_str(), BU_PATH_BASENAME_EXTLESS);
	/* Version 2 uses libbu's key encoding and file-stamped typed records.
	 * Keep old disposable records outside this namespace. */
	const std::string name = ".Dbi/v2/" + std::string(bu_vls_cstr(&basename)) +
	    "_" + std::to_string(hash);
	bu_vls_free(&basename);
	auto result = std::make_unique<GedDrawCache>(name.c_str());
	result->file_size = size;
	result->file_time = modified.time_since_epoch().count();
	return result;
    }

    bool available() const { return cache && !failed; }

    template <typename Value>
    bool load(unsigned long long hash, const char *component, Value &value)
    {
	static_assert(std::is_trivially_copyable<Value>::value, "cache records must be values");
	if (!available())
	    return false;
	Entry<Value> entry = {};
	struct bu_cache_txn *transaction = nullptr;
	void *data = nullptr;
	const size_t bytes = bu_cache_get(&data, key(hash, component).c_str(), cache, &transaction);
	const bool found = data && bytes == sizeof(entry);
	if (found)
	    std::memcpy(&entry, data, sizeof(entry));
	bu_cache_get_done(&transaction);
	if (!found || entry.value_size != sizeof(Value) ||
	    entry.file_size != file_size || entry.file_time != file_time)
	    return false;
	value = entry.value;
	return true;
    }

    template <typename Value>
    bool store(unsigned long long hash, const char *component, const Value &value)
    {
	static_assert(std::is_trivially_copyable<Value>::value, "cache records must be values");
	if (!available())
	    return false;
	Entry<Value> entry = {};
	entry.value_size = sizeof(Value);
	entry.file_size = file_size;
	entry.file_time = file_time;
	entry.value = value;
	struct bu_cache_txn *transaction = nullptr;
	if (bu_cache_write(&entry, sizeof(entry), key(hash, component).c_str(), cache,
		&transaction) != sizeof(entry)) {
	    bu_cache_write_abort(&transaction);
	    failed = true;
	    return false;
	}
	failed = bu_cache_write_commit(cache, &transaction) != BRLCAD_OK;
	return !failed;
    }

    bool invalidate(unsigned long long hash, const char *component)
    {
	if (!available())
	    return false;
	struct bu_cache_txn *transaction = nullptr;
	if (bu_cache_remove(key(hash, component).c_str(), cache, &transaction) != BRLCAD_OK) {
	    bu_cache_write_abort(&transaction);
	    failed = true;
	    return false;
	}
	failed = bu_cache_write_commit(cache, &transaction) != BRLCAD_OK;
	return !failed;
    }

private:
    template <typename Value> struct Entry {
	uintmax_t value_size;
	uintmax_t file_size;
	intmax_t file_time;
	Value value;
    };
    static std::string key(unsigned long long hash, const char *component)
    {
	return std::to_string(hash) + ":" + component;
    }
    struct bu_cache *cache = nullptr;
    uintmax_t file_size = 0;
    intmax_t file_time = 0;
    bool failed = false;
};

#endif /* LIBGED_DRAW_CACHE_PRIVATE_H */
