/*                   T E S T _ D B _ C H A N G E . C P P
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 *
 * This library is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public License
 * version 2.1 as published by the Free Software Foundation.
 */
/** @file test_db_change.cpp
 * Public change snapshots must not depend on an attached drawing backend.
 */
#include "common.h"
#include <string>
#include "bu/app.h"
#include "bu/str.h"
#include "bu/log.h"
#include "bu/vls.h"
#include "ged.h"
#include "ged/database.h"
#include "ged/event.h"

static int failures = 0;
#define CHECK(condition, message) do { \
    if (!(condition)) { bu_log("FAIL: %s\n", message); ++failures; } \
} while (0)

int
main(int UNUSED(argc), const char *argv[])
{
    bu_setprogname(argv[0]);
    struct db_i *dbip = db_open_inmem();
    if (!dbip)
	return 1;
    struct bu_vls address = BU_VLS_INIT_ZERO;
    bu_vls_sprintf(&address, "%p", (void *)dbip);
    struct ged *gedp = ged_open("inmem", bu_vls_cstr(&address), 0);
    bu_vls_free(&address);
    if (!gedp) {
	db_close(dbip);
	return 1;
    }
    CHECK(ged_db_change_available(gedp), "headless GED owns a change journal");
    CHECK(!ged_db_change_available(NULL), "null GED has no journal");
    CHECK(ged_db_change_set_create(NULL, 0) == NULL, "null GED returns no snapshot");

    struct ged_event events[2];
    ged_event_init(&events[0]);
    ged_event_init(&events[1]);
    char old_name[] = "old.s";
    char new_name[] = "new.s";
    events[0].kind = GED_EVENT_OBJECT_RENAMED;
    events[0].name = old_name;
    events[0].new_name = new_name;
    events[1].kind = GED_EVENT_COMB_INSTANCE_REMOVED;
    events[1].parent_name = "parent.c";
    events[1].child_name = new_name;
    events[1].path = "parent.c/new.s";
    CHECK(ged_event_publish(gedp, events, 2, NULL) == GED_EVENT_OK,
	"headless mutation batch publishes");
    struct ged_db_change_set *snapshot = ged_db_change_set_create(gedp, 0);
    CHECK(snapshot != NULL, "headless snapshot is available");
    const uint64_t revision = ged_db_change_set_revision(snapshot);
    CHECK(revision > 0, "delivered changes have a revision");
    CHECK(ged_db_change_set_flags(snapshot) ==
	(GED_DB_CHANGE_STRUCTURAL | GED_DB_CHANGE_NREF_DIRTY),
	"structural and reference-count flags survive without a renderer");
    CHECK(ged_db_change_set_rename_count(snapshot) == 1 &&
	BU_STR_EQUAL(ged_db_change_set_rename_old_at(snapshot, 0), old_name) &&
	BU_STR_EQUAL(ged_db_change_set_rename_new_at(snapshot, 0), new_name),
	"snapshot retains the rename pair");
    CHECK(ged_db_change_set_object_count(snapshot, GED_DB_CHANGE_OBJECT_MODIFIED) == 1 &&
	BU_STR_EQUAL(ged_db_change_set_object_at(snapshot, GED_DB_CHANGE_OBJECT_MODIFIED, 0), "parent.c"),
	"instance removal identifies the modified parent");
    CHECK(ged_db_change_set_path_count(snapshot) == 1 &&
	BU_STR_EQUAL(ged_db_change_set_path_at(snapshot, 0), "parent.c/new.s"),
	"snapshot retains occurrence paths");

    old_name[0] = 'X';
    new_name[0] = 'X';
    struct ged_db_change_set *newer = ged_db_change_set_create(gedp, revision);
    CHECK(newer && ged_db_change_set_revision(newer) == 0,
	"revision filtering returns an empty owned set");
    ged_db_change_set_destroy(newer);
    CHECK(ged_db_change_acknowledge(gedp, revision),
	"headless journal accepts an acknowledgement");
    newer = ged_db_change_set_create(gedp, 0);
    CHECK(newer && ged_db_change_set_revision(newer) == revision,
	"unreconciled history remains available until its owner consumes it");
    ged_db_change_set_destroy(newer);
    CHECK(ged_db_change_update(gedp) == GED_DB_CHANGE_EFFECT_NONE,
	"headless reconciliation requires no drawing work");
    newer = ged_db_change_set_create(gedp, 0);
    CHECK(newer && ged_db_change_set_revision(newer) == 0,
	"headless owner update releases consumed history");
    ged_db_change_set_destroy(newer);
    const size_t pending_revisions = 10000;
    struct ged_event repeated;
    ged_event_init(&repeated);
    repeated.kind = GED_EVENT_OBJECT_MODIFIED;
    repeated.name = "repeated.s";
    for (size_t i = 0; i < pending_revisions; ++i)
	CHECK(ged_event_publish(gedp, &repeated, 1, NULL) == GED_EVENT_OK,
	    "unconsumed edits publish without a drawing backend");
    newer = ged_db_change_set_create(gedp, revision);
    CHECK(newer && (ged_db_change_set_flags(newer) & GED_DB_CHANGE_REBUILD) &&
	ged_db_change_set_revision(newer) >= pending_revisions,
	"retention overflow tells an old reader to rebuild through the latest revision");
    ged_db_change_set_destroy(newer);
    (void)ged_db_change_update(gedp);

    const size_t oversized_path_bytes = 2 * 1024 * 1024;
    const std::string oversized_path(oversized_path_bytes, 'x');
    repeated.path = oversized_path.c_str();
    CHECK(ged_event_publish(gedp, &repeated, 1, NULL) == GED_EVENT_OK,
	"a large change payload publishes successfully");
    newer = ged_db_change_set_create(gedp, 0);
    CHECK(newer && (ged_db_change_set_flags(newer) & GED_DB_CHANGE_REBUILD) &&
	ged_db_change_set_path_count(newer) == 0,
	"an oversized payload is retained as a rebuild marker instead of its path text");
    ged_db_change_set_destroy(newer);
    (void)ged_db_change_update(gedp);
    ged_close(gedp);
    CHECK(ged_db_change_set_rename_count(snapshot) == 1 &&
	BU_STR_EQUAL(ged_db_change_set_rename_old_at(snapshot, 0), "old.s") &&
	BU_STR_EQUAL(ged_db_change_set_rename_new_at(snapshot, 0), "new.s"),
	"snapshot owns its strings after the input and GED owner are gone");
    ged_db_change_set_destroy(snapshot);
    return failures ? 1 : 0;
}
