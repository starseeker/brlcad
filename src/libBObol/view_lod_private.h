/*             V I E W _ L O D _ P R I V A T E . H                
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 */

#ifndef BOBOL_VIEW_LOD_PRIVATE_H
#define BOBOL_VIEW_LOD_PRIVATE_H

#include "bu/str.h"
#include "bu/log.h"

#include "BObol/BExportAction.h"
#include "BObol/BDatabaseSource.h"
#include "BObol/BMeasureAction.h"
#include "BObol/BMeshLodSubmitAction.h"
#include "BObol/BMeshShape.h"
#include "BObol/BSnapAction.h"
#include "BObol/BViewLod.h"

#include "database_source_realization.h"
#include "exact_sample_identity_private.h"
#include "identity_counter_private.h"
#include "lod_presentation_private.h"
#include "lod_population_identity_private.h"
#include "lod_result_authentication_private.h"
#include "presentation_preparation_private.h"

#include <Obol/cad/SoCADAssembly.h>
#include <Obol/cad/SoCADViewState.h>

#include <Inventor/actions/SoAction.h>
#include <Inventor/actions/SoCallbackAction.h>
#include <Inventor/actions/SoGLRenderAction.h>
#include <Inventor/actions/SoGetBoundingBoxAction.h>
#include <Inventor/actions/SoPickAction.h>
#include <Inventor/actions/SoRayPickAction.h>
#include <Inventor/misc/SoState.h>
#include <Inventor/nodes/SoNode.h>

#include <algorithm>
#include <atomic>
#include <climits>
#include <cmath>
#include <new>
#include <numeric>
#include <string.h>
#include <utility>
#include <unordered_set>

BObolLodCounts
view_lod_cad_counts_at_cut(
    const BObolViewLodState::CadPayload *payload, int cut);
std::string
view_lod_cad_occurrence_key(const SbString &occurrenceKey);
unsigned int
view_lod_cad_payload_channel_mask(
    const BObolViewLodState::CadPayload *payload);
bool
view_lod_cad_payload_has_current_presentation(
    const BObolViewLodState::CadPayload *payload,
    const BObolViewLodState &viewState);
bool
view_lod_cad_payload_has_drawable_presentation_at(
    const BObolViewLodState::CadPayload *payload, int cut);
bool
view_lod_cad_payload_is_satisfied(
    const BObolViewLodState::CadPayload *payload);
bool
view_lod_cad_payload_realizes_allocated_presentation(
    const BObolViewLodState::CadPayload *payload);
bool
view_lod_float_bits_equal(float a, float b);
bool
view_lod_paths_equal(const SbString &a, const SbString &b);
uint64_t
view_lod_preparation_multiset_hash(uint64_t targetHash);
uint64_t
view_lod_preparation_target_hash(
	const Obol::CadPresentationPreparationTarget &target);
SbBool
view_lod_progressive_can_draw(
    const BObolLodProgressiveMeshPtr &mesh,
    const std::vector<uint32_t> &chunkIds, int cut);
BObolLodCounts
view_lod_progressive_counts(
    const BObolLodProgressiveMeshPtr &mesh,
    const std::vector<uint32_t> &chunkIds, int cut, SbBool hasNormals);
bool
view_lod_provider_status_is_terminal_failure(int status);
int
view_lod_resident_demand_cut(int activeCut, int requestedCut,
	int residentCut);
void
view_lod_result_keys(std::vector<std::string> &keys,
		     const BObolLodResult &result);
size_t
view_lod_saturating_add(size_t lhs, size_t rhs);
uint64_t
view_lod_saturating_add_u64(uint64_t lhs, uint64_t rhs);
size_t
view_lod_saturating_subtract(size_t lhs, size_t rhs);
void
view_lod_shape_keys(std::vector<std::string> &keys,
		    const SoBRLMeshShape *shape);
void
view_lod_source_keys(std::vector<std::string> &keys,
		     const SoBRLDatabaseSource *source);
std::string
view_lod_source_primary_key(const SoBRLDatabaseSource *source);
bool
view_lod_update_projected_cut_counts(
    BObolViewLodState::CadPayload *payload,
    const BObolLodRequest &demand);


static constexpr float VIEW_LOD_PRESENTATION_CONTROL_EPSILON = 1.0e-6f;

#endif /* BOBOL_VIEW_LOD_PRIVATE_H */

// Local Variables:
// tab-width: 8
// mode: C++
// c-basic-offset: 4
// indent-tabs-mode: t
// c-file-style: "stroustrup"
// End:
// ex: shiftwidth=4 tabstop=8
