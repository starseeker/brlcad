/*   D A T A B A S E _ S O U R C E _ S H A P E _ S Y N C _ P R I V A T E . H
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

#ifndef LIBBOBOL_DATABASE_SOURCE_SHAPE_SYNC_PRIVATE_H
#define LIBBOBOL_DATABASE_SOURCE_SHAPE_SYNC_PRIVATE_H

#include "database_source_realization_private.h"
#include "scalar_publication_private.h"
#include <Inventor/fields/SoSFBool.h>
#include <Inventor/fields/SoSFInt32.h>
#include <Inventor/fields/SoSFString.h>
#include <Inventor/fields/SoSFUInt32.h>
#include <algorithm>
#include <array>
#include <exception>

template <typename ShapeT>
static void
apply_source_database_metadata(ShapeT *shape,
			       const SoBRLDatabaseSource *source)
{
    if (!shape || !source || !source->databaseMetadataValid.getValue())
	return;

    shape->regionId = source->databaseRegionId.getValue();
    shape->airCode = source->databaseAirCode.getValue();
    shape->materialId = source->databaseMaterialId.getValue();
    shape->los = source->databaseLos.getValue();

    shape->materialColorValid =
	source->databaseMaterialColorValid.getValue();
    if (source->databaseMaterialColorValid.getValue()) {
	shape->materialColor = source->databaseMaterialColor.getValue();
    } else if (!source->materialColorValid.getValue()) {
	shape->materialColor = SbColor(1.0f, 1.0f, 1.0f);
    }
    shape->materialShader = source->databaseMaterialShader.getValue();

    if (source->materialColorValid.getValue() &&
	(source->materialPolicy.getValue() !=
	 SoBRLDatabaseSource::MATERIAL_DATABASE ||
	 !shape->materialColorValid.getValue())) {
	shape->materialColorValid = TRUE;
	shape->materialColor = source->materialColor.getValue();
	shape->materialRevision = source->materialRevision.getValue();
    }
}

template <typename ShapeT>
static void
assign_realized_identity(ShapeT *shape,
			 const struct db_tree_state *tsp,
			 const char *path,
			 const char *sourceName,
			 const char *sourceType,
			 uint32_t sourceId,
			 const SoBRLDatabaseSource *source,
			 BObolMaterialColorSweep *materialSweep = nullptr)
{
    if (!shape)
	return;

    shape->sourcePath = path ? path : "";
    shape->sourceName = sourceName ? sourceName : "";
    shape->sourceType = sourceType ? sourceType : "";
    shape->sourceId = sourceId;
    if (source && source->displayName.getValue().getLength() > 0)
	shape->displayName = source->displayName.getValue();
    else
	shape->displayName = sourceName ? sourceName : (path ? path : "");
    shape->geometryName = sourceName ? sourceName : "";
    shape->sourceIdentity = source_record_identity(source, path);
    shape->cacheIdentity = record_identity_with_revision(
			       shape->sourceIdentity.getValue().getString(), sourceId);
    shape->databaseIntent = TRUE;
    shape->overlayIntent = FALSE;
    shape->hudIntent = FALSE;
    shape->localSource = FALSE;
    shape->sharedSource = FALSE;
    shape->nonDatabaseSource = FALSE;
    if (shape->databaseIntent.getValue() ||
	!shape->nonDatabaseSource.getValue())
	shape->drawMode = source_record_draw_mode(source);
    shape->hiddenLine = (source_record_draw_mode(source) ==
			 BOBOL_LOD_DRAW_HIDDEN_LINE) ? TRUE : FALSE;
    shape->recordRole = "database";
    shape->geometryKind = "";
    if (source) {
	shape->visible = source->visible.getValue();
	shape->selected = source->selected.getValue();
	shape->highlighted = source->highlighted.getValue();
	shape->lineStyle = source->lineStyle.getValue();
	shape->lineWidth = source->lineWidth.getValue();
	shape->transparency = source->transparency.getValue();
	shape->colorOverride = source->colorOverride.getValue();
	shape->color = source->color.getValue();
	shape->materialColorValid = source->materialColorValid.getValue();
	shape->materialColor = source->materialColor.getValue();
	shape->materialRevision = source->materialRevision.getValue();
    }

    if (!tsp) {
	shape->regionId = 0;
	shape->airCode = 0;
	shape->materialId = 0;
	shape->los = 0;
	if (!source || !source->materialColorValid.getValue()) {
	    shape->materialColorValid = FALSE;
	    shape->materialColor = SbColor(1.0f, 1.0f, 1.0f);
	}
	shape->materialShader = "";
	apply_source_database_metadata(shape, source);
	return;
    }

    shape->regionId = tsp->ts_regionid;
    shape->airCode = tsp->ts_aircode;
    shape->materialId = tsp->ts_gmater;
    shape->los = tsp->ts_los;
    shape->materialColorValid = tsp->ts_mater.ma_color_valid ? TRUE : FALSE;
    shape->materialColor = SbColor(
			       static_cast<float>(tsp->ts_mater.ma_color[0]),
			       static_cast<float>(tsp->ts_mater.ma_color[1]),
			       static_cast<float>(tsp->ts_mater.ma_color[2]));
    if (source && source->materialColorValid.getValue() &&
	(source->materialPolicy.getValue() !=
	 SoBRLDatabaseSource::MATERIAL_DATABASE ||
	 !shape->materialColorValid.getValue())) {
	shape->materialColorValid = TRUE;
	shape->materialColor = source->materialColor.getValue();
    }
    shape->materialShader = tsp->ts_mater.ma_shader ? tsp->ts_mater.ma_shader : "";
    apply_source_database_metadata(shape, source);
    if (source && source->materialPolicy.getValue() == SoBRLDatabaseSource::MATERIAL_DATABASE) {
	BObolMaterialPathState resolved;
	SbColor pathColor;
	const bool haveColor = materialSweep ? materialSweep->resolve(path, resolved) :
	    bobol_database_source_path_material_color(source->getDatabase(), path, pathColor);
	if (haveColor) {
	    shape->materialColorValid = TRUE;
	    shape->materialColor = materialSweep ? resolved.color : pathColor;
	}
    }
}

template <typename ShapeT>
static void
assign_shared_geometry_identity(ShapeT *shape,
				const char *sourceName,
				const char *sourceType,
				uint32_t sourceId,
				const char *geometryKind)
{
    if (!shape)
	return;

    const char *name = sourceName ? sourceName : "";
    shape->sourcePath = name;
    shape->sourceName = name;
    shape->sourceType = sourceType ? sourceType : "";
    shape->sourceId = sourceId;
    shape->displayName = name;
    shape->geometryName = name;
    shape->sourceIdentity = name;
    shape->cacheIdentity = record_identity_with_revision(name, sourceId);
    shape->databaseIntent = TRUE;
    shape->overlayIntent = FALSE;
    shape->hudIntent = FALSE;
    shape->localSource = FALSE;
    shape->sharedSource = TRUE;
    shape->nonDatabaseSource = FALSE;
    shape->recordRole = "shared-geometry";
    if (geometryKind && geometryKind[0])
	shape->geometryKind = geometryKind;
}


template <typename ShapeT>
static void
sync_shape_owner_state(ShapeT *shape, const SoBRLDatabaseSource *source)
{
    if (!shape || !source)
	return;

    database_source_assign_string(shape->ownerSourcePath,
				  source->path.getValue());
    database_source_assign_string(shape->ownerSourceInstanceKey,
				  source_effective_instance_key(source));
    shape->ownerSourceRevision = source->sourceRevision.getValue();
    shape->ownerInputsRevision = source->inputsRevision.getValue();
    shape->ownerViewRevision = source->viewRevision.getValue();
    shape->ownerRealizedRevision = source->realizedRevision.getValue();
    shape->ownerRealizedSourceRevision =
	source->realizedSourceRevision.getValue();
    shape->ownerRealizedInputsRevision =
	source->realizedInputsRevision.getValue();
    shape->ownerRealizedViewRevision = source->realizedViewRevision.getValue();
    shape->ownerRealizationStatus = source->realizationStatus.getValue();
    database_source_assign_string(shape->ownerRealizationDiagnostic,
				  source->realizationDiagnostic.getValue());
    database_source_assign_string(shape->ownerRealizationIdentity,
				  source->realizationIdentity.getValue());
    shape->ownerSourceStale = source->stale.getValue();
    shape->ownerStaleReason = source->staleReason.getValue();
}

template <typename ShapeT>
static void
sync_shape_placement_state(ShapeT *shape, const SoBRLDatabaseSource *source)
{
    if (!shape || !source)
	return;

    shape->drawMatrixValid = source->drawMatrixValid.getValue();
    shape->drawMatrix = source->drawMatrix.getValue();
    shape->drawCenterValid = source->drawCenterValid.getValue();
    shape->drawCenter = source->drawCenter.getValue();
    shape->drawSizeValid = source->drawSizeValid.getValue();
    shape->drawSize = source->drawSize.getValue();
}

template <typename ShapeT>
static void
sync_shape_display_state(ShapeT *shape, const SoBRLDatabaseSource *source)
{
    if (!shape || !source)
	return;

    if (!shape->databaseIntent.getValue() &&
	shape->nonDatabaseSource.getValue())
	return;

    shape->drawMode = source_record_draw_mode(source);
    shape->hiddenLine = (shape->drawMode.getValue() ==
			 BOBOL_LOD_DRAW_HIDDEN_LINE) ? TRUE : FALSE;
    shape->visible = source->visible.getValue();
    shape->selected = source->selected.getValue();
    shape->highlighted = source->highlighted.getValue();
    shape->lineStyle = source->lineStyle.getValue();
    shape->lineWidth = source->lineWidth.getValue();
    shape->transparency = source->transparency.getValue();
    shape->colorOverride = source->colorOverride.getValue();
    shape->color = source->color.getValue();
    shape->selectedColor = source->selectedColor.getValue();
    shape->highlightedColor = source->highlightedColor.getValue();
    shape->ghostedColor = source->ghostedColor.getValue();
    if (source->materialColorValid.getValue()) {
	shape->materialColorValid = TRUE;
	shape->materialColor = source->materialColor.getValue();
	shape->materialRevision = source->materialRevision.getValue();
    }
    apply_source_database_metadata(shape, source);
}

template <typename ShapeT>
static void
sync_shape_display_name(ShapeT *shape, const SoBRLDatabaseSource *source)
{
    if (!shape || !source)
	return;

    if (!shape->databaseIntent.getValue() &&
	shape->nonDatabaseSource.getValue())
	return;

    const SbString &nextDisplayName = source->displayName.getValue().getLength() ?
	source->displayName.getValue() : (shape->sourceName.getValue().getLength() ?
	shape->sourceName.getValue() : shape->sourcePath.getValue());
    database_source_assign_string(shape->displayName,
				  nextDisplayName);
}

template <typename Shape>
static void
sync_shape_source_state(Shape *shape, const SoBRLDatabaseSource *source)
{
    sync_shape_owner_state(shape, source);
    sync_shape_placement_state(shape, source);
    sync_shape_display_state(shape, source);
    sync_shape_display_name(shape, source);
}


template <typename FieldT>
static void
database_source_assign_string(FieldT &field, const char *value)
{
    const char *nextValue = value ? value : "";
    if (database_source_string_equal(field.getValue(), nextValue))
	return;

    const std::string stableValue(nextValue);
    field = stableValue.c_str();
}

template <typename FieldT>
static void
database_source_assign_string(FieldT &field, const SbString &value)
{
    database_source_assign_string(field, value.getString());
}


struct SourceRealizationValues {
    std::array<uint32_t, 4> revisions;
    int status;
    /* Borrowed only during preparation; every changed field owns its copy
     * before any write can invalidate an aliased diagnostic argument. */
    const char *diagnostic;
    SbBool stale;
    uint32_t staleReason;
};

/* Only the realization record is propagated. Placement, material, compact
 * memberships and nested source owners belong to their own setters. */
template <typename StatusField, size_t AdditionalFields = 0>
class PreparedRealizationFields {
    static constexpr size_t recordFieldCount = 8;
public:
    PreparedRealizationFields(SoNode &node,
	std::array<SoSFUInt32 *, 4> revisionFields, StatusField &statusField,
	SoSFString &diagnosticField, SoSFBool &staleField,
	SoSFUInt32 &reasonField, const SourceRealizationValues &values,
	const std::array<PublicationFieldChange, AdditionalFields> &additional = {}) :
	revisions(revisionFields), status(statusField), diagnostic(diagnosticField),
	stale(staleField), reason(reasonField), next(values),
	diagnosticChanged(!database_source_string_equal(diagnosticField.getValue(), values.diagnostic)),
	preparedDiagnostic(this->diagnosticChanged ? values.diagnostic : ""),
	notifications(node, [&] {
	    std::array<PublicationFieldChange, recordFieldCount + AdditionalFields> fields{{{revisionFields[0], revisionFields[0]->getValue() != values.revisions[0]},
	    {revisionFields[1], revisionFields[1]->getValue() != values.revisions[1]},
	    {revisionFields[2], revisionFields[2]->getValue() != values.revisions[2]},
	    {revisionFields[3], revisionFields[3]->getValue() != values.revisions[3]},
	    {&statusField, statusField.getValue() != values.status},
	    {&diagnosticField, this->diagnosticChanged},
	    {&staleField, staleField.getValue() != values.stale},
	    {&reasonField, reasonField.getValue() != values.staleReason}}};
	    std::copy(additional.begin(), additional.end(), fields.begin() + recordFieldCount);
	    return fields;
	}())
    {}

    void commit()
    {
	for (size_t i = 0; i < this->revisions.size(); ++i)
	    *this->revisions[i] = this->next.revisions[i];
	this->status = this->next.status;
	if (this->diagnosticChanged)
	    this->diagnostic.setValue(std::move(this->preparedDiagnostic));
	this->stale = this->next.stale;
	this->reason = this->next.staleReason;
    }
    bool changed() const { return this->notifications.changed(); }
    void restore() { this->notifications.restore(); }
    void notify(std::exception_ptr &failure) { this->notifications.notify(failure); }

private:
    std::array<SoSFUInt32 *, 4> revisions;
    StatusField &status;
    SoSFString &diagnostic;
    SoSFBool &stale;
    SoSFUInt32 &reason;
    const SourceRealizationValues &next;
    bool diagnosticChanged;
    SbString preparedDiagnostic;
    PreparedFieldNotifications<recordFieldCount + AdditionalFields> notifications;
};

class PreparedShapeRealization {
public:
    template <typename Shape>
    PreparedShapeRealization(Shape &shape, const SourceRealizationValues &next) :
	node(shape), fields(shape, {{&shape.ownerRealizedRevision,
	    &shape.ownerRealizedSourceRevision, &shape.ownerRealizedInputsRevision,
	    &shape.ownerRealizedViewRevision}}, shape.ownerRealizationStatus,
	    shape.ownerRealizationDiagnostic, shape.ownerSourceStale,
	    shape.ownerStaleReason, next)
    {
	this->node.ref();
    }
    ~PreparedShapeRealization()
    {
	this->fields.restore();
	this->node.unref();
    }
    PreparedShapeRealization(const PreparedShapeRealization &) = delete;
    PreparedShapeRealization &operator=(const PreparedShapeRealization &) = delete;
    SoNode &node;
    PreparedRealizationFields<SoSFInt32> fields;
};


class PreparedSourceRealization {
public:
    PreparedSourceRealization(SoBRLDatabaseSource &target,
	const SbBox3f &bounds, SbBool exact, bool clearRootSelection, int roleFlags) :
	PreparedSourceRealization(target, target.sourceRevision.getValue(), bounds, exact, clearRootSelection, roleFlags)
    {}

    PreparedSourceRealization(SoBRLDatabaseSource &target, uint32_t nextRevision,
	const SbBox3f &bounds, SbBool exact, bool clearRootSelection, int roleFlags) :
	source(target), revision(nextRevision),
	boundsValid(!bounds.isEmpty()),
	boundsExact(this->boundsValid && exact),
	minimum(this->boundsValid ? bounds.getMin() : SbVec3f(0, 0, 0)),
	maximum(this->boundsValid ? bounds.getMax() : SbVec3f(0, 0, 0)),
	identity(source_realization_identity(&target, nextRevision)),
	clearSelection(clearRootSelection),
	roles(roleFlags),
	notifications(target, {{
	    {&target.sourceRevision, target.sourceRevision.getValue() != this->revision},
	    {&target.realizedRevision, target.realizedRevision.getValue() != this->revision},
	    {&target.realizedSourceRevision, target.realizedSourceRevision.getValue() != this->revision},
	    {&target.realizedInputsRevision, target.realizedInputsRevision.getValue() != target.inputsRevision.getValue()},
	    {&target.realizedViewRevision, target.realizedViewRevision.getValue() != target.viewRevision.getValue()},
	    {&target.realizationStatus, target.realizationStatus.getValue() != SoBRLDatabaseSource::REALIZED},
	    {&target.realizationDiagnostic, target.realizationDiagnostic.getValue().getLength() != 0},
	    {&target.realizationIdentity, (target.realizationIdentity.getValue() != this->identity) != FALSE},
	    {&target.stale, target.stale.getValue() != FALSE},
	    {&target.staleReason, target.staleReason.getValue() != SoBRLDatabaseSource::STALE_NONE},
	    {&target.sourceBoundsValid, target.sourceBoundsValid.getValue() != this->boundsValid},
	    {&target.sourceBoundsExact, target.sourceBoundsExact.getValue() != this->boundsExact},
	    {&target.sourceBoundsMin, !database_source_vec3f_equal(target.sourceBoundsMin.getValue(), this->minimum)},
	    {&target.sourceBoundsMax, !database_source_vec3f_equal(target.sourceBoundsMax.getValue(), this->maximum)},
	    {&target.selected, clearRootSelection && target.selected.getValue()},
	    {&target.realizationRoleFlags, target.realizationRoleFlags.getValue() != roleFlags}
	}})
    {}

    PreparedSourceRealization(const PreparedSourceRealization &) = delete;
    PreparedSourceRealization &operator=(const PreparedSourceRealization &) = delete;

    void commit()
    {
	/* String storage transfers into a quiet field. Numeric setters and
	 * shared ownership publication likewise need no further allocation. */
	(void)this->source.setSourceBoundsState(this->boundsValid,
	    this->minimum, this->maximum, this->boundsExact);
	this->source.sourceRevision = this->revision;
	this->source.realizedRevision = this->source.sourceRevision.getValue();
	this->source.realizedSourceRevision = this->source.sourceRevision.getValue();
	this->source.realizedInputsRevision = this->source.inputsRevision.getValue();
	this->source.realizedViewRevision = this->source.viewRevision.getValue();
	this->source.realizationStatus = SoBRLDatabaseSource::REALIZED;
	this->source.realizationDiagnostic.setValue(SbString());
	this->source.realizationIdentity.setValue(std::move(this->identity));
	this->source.stale = FALSE;
	this->source.staleReason = SoBRLDatabaseSource::STALE_NONE;
	this->source.realizationRoleFlags = this->roles;
	if (this->clearSelection)
	    this->source.selected = FALSE;
    }

    void restore() { this->notifications.restore(); }
    void notify(std::exception_ptr &failure) { this->notifications.notify(failure); }
    void notify()
    {
	std::exception_ptr failure;
	this->notify(failure);
	if (failure)
	    std::rethrow_exception(failure);
    }

private:
    SoBRLDatabaseSource &source;
    uint32_t revision;
    SbBool boundsValid;
    SbBool boundsExact;
    SbVec3f minimum;
    SbVec3f maximum;
    SbString identity;
    bool clearSelection;
    int roles;
    PreparedFieldNotifications<16> notifications;
};


#endif /* LIBBOBOL_DATABASE_SOURCE_SHAPE_SYNC_PRIVATE_H */

/*
 * Local Variables:
 * tab-width: 8
 * mode: C++
 * indent-tabs-mode: t
 * c-file-style: "stroustrup"
 * End:
 * ex: shiftwidth=4 tabstop=8
 */
