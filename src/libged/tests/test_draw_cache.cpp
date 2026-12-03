/*                  T E S T _ D R A W _ C A C H E . C P P
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 *
 * This library is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public License
 * version 2.1 as published by the Free Software Foundation.
 */
/** @file test_draw_cache.cpp */
#include "common.h"
#include <array>
#include <cstdio>
#include "bu/app.h"
#include "bu/file.h"
#include "bu/env.h"
#include "../ged_draw_cache_private.h"

static int failures = 0;
#define CHECK(condition, message) do { \
    if (!(condition)) { bu_log("FAIL: %s\n", message); ++failures; } \
} while (0)

int
main(int UNUSED(argc), const char *argv[])
{
    bu_setprogname(argv[0]);
    char cache_dir[MAXPATHLEN] = {0};
    bu_dir(cache_dir, MAXPATHLEN, BU_DIR_CURR, "ged_draw_cache_test", NULL);
    bu_setenv("BU_DIR_CACHE", cache_dir, 1);
    bu_dirclear(cache_dir);
    bu_mkdir(cache_dir);
    constexpr unsigned long long object = 1;
    constexpr int expected = 42;
    int value = 0;
    {
	GedDrawCache cache("records");
	CHECK(cache.available() && cache.store(object, "color", expected) &&
	    cache.load(object, "color", value) && value == expected, "typed record round trip");
	std::array<int, 2> wrong_size = {};
	CHECK(!cache.load(object, "color", wrong_size), "reject malformed record size");
	CHECK(cache.invalidate(object, "color") && cache.invalidate(object, "color") &&
	    !cache.load(object, "color", value), "checked invalidation including an absent key");
    }
    {
	/* A record larger than this deliberately small map forces a real LMDB
	 * write failure, including its transaction-abort path. */
	constexpr size_t map_bytes = 32 * 1024;
	GedDrawCache cache("full", map_bytes);
	CHECK(cache.available() && cache.store(object, "old", expected), "prime a bounded map");
	const std::array<char, 2 * map_bytes> large = {};
	CHECK(!cache.store(object, "large", large) && !cache.available() &&
	    !cache.load(object, "old", value), "write failure disables all persistent reads");
    }
    {
	GedDrawCache cache("full");
	CHECK(cache.available() && cache.store(object, "retry", expected),
	    "failed writes leave no live writer after close");
    }
    {
	GedDrawCache cache("invalidate");
	const std::string too_long(BU_CACHE_KEY_MAXLEN, 'x');
	CHECK(cache.store(object, "old", expected) &&
	    !cache.invalidate(object, too_long.c_str()) && !cache.available() &&
	    !cache.load(object, "old", value), "invalidation failure disables persistent reads");
    }
    char path[MAXPATHLEN] = {0};
    FILE *file = bu_temp_file(path, MAXPATHLEN);
    if (!file)
	return 1;
    std::fputs("first", file);
    std::fclose(file);
    {
	auto cache = GedDrawCache::for_database(path);
	CHECK(cache && cache->store(object, "bounds", expected), "cache a file-stamped record");
    }
    file = std::fopen(path, "ab");
    if (!file)
	return 1;
    std::fputs("changed", file);
    std::fclose(file);
    {
	auto cache = GedDrawCache::for_database(path);
	CHECK(cache && !cache->load(object, "bounds", value), "reopen rejects records from an older file");
    }
    char blocker[MAXPATHLEN] = {0};
    bu_dir(blocker, MAXPATHLEN, BU_DIR_CACHE, "unavailable", NULL);
    file = std::fopen(blocker, "wb");
    if (!file)
	return 1;
    std::fclose(file);
    {
	GedDrawCache cache("unavailable");
	CHECK(!cache.available() && !cache.store(object, "bounds", expected) &&
	    !cache.load(object, "bounds", value), "unavailable disk cache is optional");
    }
    bu_file_delete(path);
    bu_dirclear(cache_dir);
    return failures ? 1 : 0;
}
