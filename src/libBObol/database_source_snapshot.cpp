/*        D A T A B A S E _ S O U R C E _ S N A P S H O T . C P P
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 *
 * This library is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public License
 * version 2.1 as published by the Free Software Foundation.
 *
 * This library is distributed in the hope that it will be useful, but
 * WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 * Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public
 * License along with this file; see the file named COPYING for more
 * information.
 */

#include "common.h"

#include "database_source_realization_private.h"

#include "bu/app.h"
#include "bu/file.h"
#include "bu/log.h"
#include "bu/malloc.h"
#include "bu/str.h"
#include "bu/vls.h"
#include "raytrace.h"
#include "rt/db4.h"
#include "wdb.h"

#include <Inventor/tools/SbModernUtils.h>

#include <string>
#include <unordered_set>
#include <vector>

static void
database_snapshot_collect_tree_dependencies(const union tree *tree,
	std::vector<std::string> &dependencies)
{
    if (!tree)
	return;

    switch (tree->tr_op) {
	case OP_UNION:
	case OP_INTERSECT:
	case OP_SUBTRACT:
	case OP_XOR:
	    database_snapshot_collect_tree_dependencies(tree->tr_b.tb_right,
		dependencies);
	    /* fall through */
	case OP_NOT:
	case OP_GUARD:
	case OP_XNOP:
	    database_snapshot_collect_tree_dependencies(tree->tr_b.tb_left,
		dependencies);
	    break;
	case OP_DB_LEAF:
	    if (tree->tr_l.tl_name && tree->tr_l.tl_name[0])
		dependencies.push_back(tree->tr_l.tl_name);
	    break;
	default:
	    break;
    }
}

static int
database_snapshot_copy_object(struct db_i *source,
	struct rt_wdb *targetWdb, const char *name,
	std::unordered_set<std::string> &copied,
	std::unordered_set<std::string> &visiting)
{
    if (!source || !targetWdb || !name || !name[0])
	return 0;

    const std::string objectName(name);
    if (copied.find(objectName) != copied.end())
	return 1;
    if (visiting.find(objectName) != visiting.end())
	return 1;

    struct directory *dp = db_lookup(source, name, LOOKUP_QUIET);
	if (!dp) {
	bu_log("Obol detached realization snapshot could not find '%s'\n", name);
	return 0;
	}
    visiting.insert(objectName);

    if (dp->d_flags & RT_DIR_COMB) {
	struct rt_db_internal intern;
	RT_DB_INTERNAL_INIT(&intern);
	if (rt_db_get_internal(&intern, dp, source, NULL) < 0) {
	    bu_log("Obol detached realization snapshot could not read combination '%s'\n",
		name);
	    visiting.erase(objectName);
	    return 0;
	}
	std::vector<std::string> dependencies;
	if (intern.idb_type == ID_COMBINATION && intern.idb_ptr) {
	    const struct rt_comb_internal *comb =
		static_cast<const struct rt_comb_internal *>(intern.idb_ptr);
	    database_snapshot_collect_tree_dependencies(comb->tree,
		dependencies);
	    const std::string texture = bobol_database_texture_object(bu_vls_cstr(&comb->shader));
	    if (!texture.empty() && db_lookup(source, texture.c_str(), LOOKUP_QUIET))
		dependencies.push_back(texture);
	}
	rt_db_free_internal(&intern);
	for (const std::string &dependency : dependencies) {
	    if (!database_snapshot_copy_object(source, targetWdb,
		    dependency.c_str(), copied, visiting)) {
		bu_log("Obol detached realization snapshot could not copy dependency '%s' of '%s'\n",
		    dependency.c_str(), name);
		visiting.erase(objectName);
		return 0;
	    }
	}
    }

    struct bu_external external;
    BU_EXTERNAL_INIT(&external);
    if (db_get_external(&external, dp, source) < 0) {
	bu_log("Obol detached realization snapshot could not read '%s'\n", name);
	visiting.erase(objectName);
	return 0;
    }
    const int copiedObject = wdb_export_external(targetWdb, &external,
	name, dp->d_flags & ~RT_DIR_INMEM, dp->d_minor_type) >= 0;
    bu_free_external(&external);
    visiting.erase(objectName);
    if (!copiedObject)
	{
	bu_log("Obol detached realization snapshot could not export '%s'\n", name);
	return 0;
	}

    copied.insert(objectName);
    return 1;
}

static std::string
database_snapshot_root_name(const SbString &sourcePath)
{
    const std::string path = database_lookup_path_from_source_path(sourcePath);
    const std::string::size_type slash = path.find('/');
    return slash == std::string::npos ? path : path.substr(0, slash);
}

static void
database_snapshot_copy_lookup_context(struct db_i *snapshot,
	const struct db_i *source)
{
    if (!snapshot || !source)
	return;

    snapshot->dbi_local2base = source->dbi_local2base;
    snapshot->dbi_base2local = source->dbi_base2local;
    if (snapshot->dbi_filename) {
	bu_free(snapshot->dbi_filename, "database snapshot filename");
	snapshot->dbi_filename = NULL;
    }
    if (source->dbi_filename)
	snapshot->dbi_filename = bu_strdup(source->dbi_filename);
    if (snapshot->dbi_title) {
	bu_free(snapshot->dbi_title, "database snapshot title");
	snapshot->dbi_title = NULL;
    }
    if (source->dbi_title)
	snapshot->dbi_title = bu_strdup(source->dbi_title);
    if (snapshot->dbi_filepath) {
	bu_argv_free(2, snapshot->dbi_filepath);
	snapshot->dbi_filepath = NULL;
    }
    if (!source->dbi_filepath)
	return;

    /* db_close owns the standard two search entries, so retain that ABI even
     * for an in-memory snapshot. */
    snapshot->dbi_filepath = static_cast<char **>(bu_calloc(3,
	sizeof(char *), "database snapshot filepath"));
    snapshot->dbi_filepath[0] = bu_strdup(source->dbi_filepath[0] ?
	source->dbi_filepath[0] : ".");
    snapshot->dbi_filepath[1] = bu_strdup(source->dbi_filepath[1] ?
	source->dbi_filepath[1] : ".");
}

static struct db_i *
database_snapshot_create(struct db_i *source, const SbString &sourcePath,
	SbString *snapshotPathOut)
{
    if (snapshotPathOut)
	*snapshotPathOut = "";
    if (!source)
	return NULL;

    const std::string rootName = database_snapshot_root_name(sourcePath);
    const int version = db_version(source);
    struct db_i *snapshot = NULL;
    SbString snapshotPath;
    int wdbType = RT_WDB_TYPE_DB_INMEM;

    if (rootName.empty() || (version != 4 && version != 5))
	return NULL;
    if (version == 5) {
	/* A detached snapshot must preserve the source's latched path syntax
	 * even if the process environment has changed since it was opened. */
	const unsigned int flags = db_uses_instance_specifiers(source) ?
	    DB_OPEN_INMEM_COMB_INSTANCES : DB_OPEN_INMEM_DEFAULT;
	snapshot = db_open_inmem_ex(flags);
    } else {
	char path[MAXPATHLEN] = {0};
	FILE *file = bu_temp_file(path, sizeof(path));
	if (!file)
	    return NULL;
	(void)fclose(file);
	(void)bu_file_delete(path);
	snapshot = db_create(path, version);
	if (snapshot)
	    snapshotPath = path;
	wdbType = RT_WDB_TYPE_DB_DISK;
    }
    if (!snapshot)
	{
	bu_log("Obol detached realization could not create a v%d database snapshot\n",
	    version);
	return NULL;
	}
    if (db_uses_instance_specifiers(snapshot) !=
	db_uses_instance_specifiers(source)) {
	bu_log("Obol detached realization could not preserve database "
	    "path interpretation\n");
	db_close(snapshot);
	if (snapshotPath.getLength() > 0)
	    (void)bu_file_delete(snapshotPath.getString());
	return NULL;
    }

    struct rt_wdb *snapshotWdb = wdb_dbopen(snapshot, wdbType);
    std::unordered_set<std::string> copied;
    std::unordered_set<std::string> visiting;
    int success = snapshotWdb ? 1 : 0;
    struct directory *global = db_lookup(source, DB5_GLOBAL_OBJECT_NAME,
	LOOKUP_QUIET);
    if (success && global)
	success = database_snapshot_copy_object(source, snapshotWdb,
	    DB5_GLOBAL_OBJECT_NAME, copied, visiting);
    if (success)
	success = database_snapshot_copy_object(source, snapshotWdb,
	    rootName.c_str(), copied, visiting);
    if (!success) {
	bu_log("Obol detached realization could not copy source closure '%s' into a v%d database snapshot\n",
	    rootName.c_str(), version);
	db_close(snapshot);
	if (snapshotPath.getLength() > 0)
	    (void)bu_file_delete(snapshotPath.getString());
	return NULL;
    }

    if (wdbType == RT_WDB_TYPE_DB_DISK)
	db_sync(snapshot);
    /* Copying _GLOBAL writes the persistent attribute, but an in-memory
     * snapshot is not rescanned afterward.  Populate its runtime material
     * table explicitly so detached progressive realization uses the same
     * active region-id colors as the live database. */
    struct bu_vls colorTable = BU_VLS_INIT_ZERO;
    db_mater_to_vls(&colorTable, source);
    if (bu_vls_strlen(&colorTable) > 0)
	db5_import_color_table(snapshot, bu_vls_addr(&colorTable));
    bu_vls_free(&colorTable);
    database_snapshot_copy_lookup_context(snapshot, source);
    snapshot->dbi_read_only = 1;
    if (!db_lookup(snapshot, rootName.c_str(), LOOKUP_QUIET)) {
	bu_log("Obol detached realization snapshot lost root '%s'\n",
	    rootName.c_str());
	db_close(snapshot);
	if (snapshotPath.getLength() > 0)
	    (void)bu_file_delete(snapshotPath.getString());
	return NULL;
    }
    if (snapshotPathOut)
	*snapshotPathOut = snapshotPath;
    return snapshot;
}

SbBool
BObolSourceRealizationStamp::matchesConfiguration(
    const SoBRLDatabaseSource &source) const
{
    return this->instanceKey == source.instanceKey.getValue() &&
	this->path == source.path.getValue() &&
	this->representationKey == source.representationKey.getValue() &&
	this->drawMode == source.drawMode.getValue() &&
	this->representationMode == source.representationMode.getValue() &&
	this->sourceRevision == source.sourceRevision.getValue() &&
	this->inputsRevision == source.inputsRevision.getValue() &&
	this->tessellationTolerance == SbVec3f(source.tessellationAbsTol.getValue(),
	    source.tessellationRelTol.getValue(), source.tessellationNormTol.getValue());
}

BObolSourceRealizationStamp
SoBRLDatabaseSource::captureRealizationStamp(void) const
{
    BObolSourceRealizationStamp stamp;
    stamp.routingId = this->d->routingId;
    stamp.populationEpoch = this->d->compactPopulationEpoch;
    stamp.databaseBindingEpoch = this->d->databaseBindingEpoch;
    stamp.instanceKey = this->instanceKey.getValue();
    stamp.path = this->path.getValue();
    stamp.representationKey = this->representationKey.getValue();
    stamp.drawMode = this->drawMode.getValue();
    stamp.representationMode = this->representationMode.getValue();
    stamp.sourceRevision = this->sourceRevision.getValue();
    stamp.inputsRevision = this->inputsRevision.getValue();
    stamp.tessellationTolerance.setValue(this->tessellationAbsTol.getValue(),
	this->tessellationRelTol.getValue(), this->tessellationNormTol.getValue());
    return stamp;
}

SbBool
SoBRLDatabaseSource::matchesRealizationStamp(
    const BObolSourceRealizationStamp &stamp) const
{
    return stamp.routingId == this->d->routingId &&
	stamp.populationEpoch == this->d->compactPopulationEpoch &&
	stamp.databaseBindingEpoch == this->d->databaseBindingEpoch &&
	stamp.matchesConfiguration(*this);
}

BObolSourcePresentationStamp
SoBRLDatabaseSource::capturePresentationStamp(void) const
{
    BObolSourcePresentationStamp stamp;
    stamp.routingId = this->d->routingId;
    stamp.cadRevision = this->cadBatchRevisionGet();
    return stamp;
}

SbBool
SoBRLDatabaseSource::matchesPresentationStamp(
    const BObolSourcePresentationStamp &stamp) const
{
    return stamp.routingId == this->d->routingId &&
	stamp.cadRevision == this->cadBatchRevisionGet();
}

SoBRLDatabaseSource *
SoBRLDatabaseSource::createDetachedRealizationTemplate(void) const
{
    SbModernUtils::SoNodeRef owner(
	new SoBRLDatabaseSource(FieldObservation::Detached));
    auto *detached = static_cast<SoBRLDatabaseSource *>(owner.get());
    detached->copyFieldValues(this, FALSE);
    detached->stale = TRUE;
    detached->staleReason = STALE_SOURCE;
    detached->realizationStatus = UNREALIZED;
    detached->realizationDiagnostic = "";
    /* Private construction uses immutable configuration, either locally or
     * exclusively on a worker. It needs no owner-thread invalidation sensors;
     * only its completed outputs become observable at publication. */
    owner.release();
    return detached;
}

struct db_i *
SoBRLDatabaseSource::createDetachedRealizationSnapshot(
	SbString *snapshotPathOut) const
{
    if (snapshotPathOut)
	*snapshotPathOut = "";
    if (!this->d->dbip)
	return NULL;
    /* File-backed databases already have an indexed, serialized read path;
     * retain a db_clone_dbi() lease instead of copying gigabyte-scale closures
     * into an in-memory database synchronously on the owner thread.  In-memory
     * databases still take an immutable closure snapshot. */
    if (this->d->dbip->dbi_filename && this->d->dbip->dbi_filename[0]) {
	struct db_i *cloned = db_clone_dbi(this->d->dbip, NULL);
	if (cloned)
	    return cloned;
    }
    return database_snapshot_create(this->d->dbip,
	this->path.getValue(), snapshotPathOut);
}

SbBool
SoBRLDatabaseSource::initializeDetachedRealizationDatabase(
	struct db_i *sourceDatabase, struct db_i **databaseOut,
	SbString *snapshotPathOut)
{
    if (databaseOut)
	*databaseOut = NULL;
    if (snapshotPathOut)
	*snapshotPathOut = "";
    if (!databaseOut || !sourceDatabase || this->d->dbip)
	return FALSE;

    (void)this->d->setDatabaseBinding(sourceDatabase);
    *databaseOut = sourceDatabase;
    return TRUE;
}

SoBRLDatabaseSource *
SoBRLDatabaseSource::createDetachedRealizationSource(
	struct db_i **databaseOut, SbString *snapshotPathOut) const
{
    if (databaseOut)
	*databaseOut = NULL;
    if (snapshotPathOut)
	*snapshotPathOut = "";
    if (!databaseOut || !this->d->dbip)
	return NULL;

    SoBRLDatabaseSource *detached =
	this->createDetachedRealizationTemplate();
    if (!detached)
	return NULL;
    SbModernUtils::SoNodeRef owner(detached);
    detached->unref();
    struct db_i *database = database_snapshot_create(this->d->dbip,
	this->path.getValue(), snapshotPathOut);
    if (!database)
	return NULL;
    (void)detached->d->setDatabaseBinding(database);
    *databaseOut = database;
    owner.release();
    return detached;
}

/*
 * Local Variables:
 * tab-width: 8
 * mode: C++
 * indent-tabs-mode: t
 * c-file-style: "stroustrup"
 * End:
 * ex: shiftwidth=4 tabstop=8
 */
