/*       L O D _ S E R V I C E _ P R O V I D E R S . C P P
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

#include "bu/str.h"

#include "BObol/BDrawCache.h"
#include "BObol/BLodService.h"
#include "BObol/BMeshLodCache.h"

#include "database_source_realization.h"
#include "draw_cache_private.h"
#include "lod_coordinator_private.h"
#include "lod_service_providers_private.h"

#include "raytrace.h"
#include "rt/db_io.h"
#include "rt/view.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <new>
#include <sstream>
#include <string.h>
#include <unordered_map>
#include <vector>

BObolDatabaseLease::BObolDatabaseLease(struct db_i *source) :
    database(source ? db_clone_dbi(source, NULL) : NULL)
{
}

BObolDatabaseLease::~BObolDatabaseLease(void)
{
    if (this->database)
	db_close_client(this->database, NULL);
    this->database = NULL;
}

std::shared_ptr<BObolDatabaseLease>
BObolDatabaseLease::acquire(struct db_i *database)
{
    if (!database)
	return std::shared_ptr<BObolDatabaseLease>();
    try {
	return std::shared_ptr<BObolDatabaseLease>(
	    new BObolDatabaseLease(database));
    } catch (const std::bad_alloc &) {
	return std::shared_ptr<BObolDatabaseLease>();
    }
}

struct db_i *
BObolDatabaseLease::get(void) const
{
    return this->database;
}

BObolMeshLodProvider::BObolMeshLodProvider(void)
{
    clear();
}

void
BObolMeshLodProvider::clear(void)
{
    service = NULL;
    generation = 0;
    databaseLease.reset();
    stagedSource.reset();
    useSerializedSpatialSource = FALSE;
    meshAssetContentHash = 0;
    generateBrepVariant = FALSE;
    brepTessellationAbsTol = 0.0;
    brepTessellationRelTol = 0.0;
    brepTessellationNormTol = 0.0;
    brepVariantMemoryLimited = FALSE;
    refreshMissing = TRUE;
    useForcedCut = FALSE;
    shrinkAfterCopy = TRUE;
    compactResident = FALSE;
    progressiveDelivery = TRUE;
    initialRefinementCostBudget = 500000;
    refinementGrowthFactor = 4.0;
    useCurrentDrawCut = FALSE;
    currentDrawCut = -1;
    useDeliveryCutLimit = FALSE;
    deliveryCutLimit = -1;
    transientMemoryLimited = FALSE;
    usePresentationCutLimit = FALSE;
    presentationCutLimit = -1;
    presentationAdmissionCertified = FALSE;
    presentationAdmissionViewRevision = 0;
    presentationAdmissionPolicyRevision = 0;
    atomicRepresentationHandoff = FALSE;
    forcedCut = 0;
    resetExisting = FALSE;
}

SbBool
BObolMeshLodProvider::setDatabase(struct db_i *database)
{
    this->databaseLease = BObolDatabaseLease::acquire(database);
    return this->databaseLease ? TRUE : FALSE;
}

struct db_i *
BObolMeshLodProvider::getDatabase(void) const
{
    return this->databaseLease ? this->databaseLease->get() : NULL;
}

BObolRtSourceFullDetailProvider::BObolRtSourceFullDetailProvider(void)
{
    clear();
}

void
BObolRtSourceFullDetailProvider::clear(void)
{
    databaseLease.reset();
    validateSourceMetrics = TRUE;
    maxFullDetailFaceCount = 0;
    maxFullDetailPointCount = 0;
}

SbBool
BObolRtSourceFullDetailProvider::setDatabase(struct db_i *database)
{
    this->databaseLease = BObolDatabaseLease::acquire(database);
    return this->databaseLease ? TRUE : FALSE;
}

struct db_i *
BObolRtSourceFullDetailProvider::getDatabase(void) const
{
    return this->databaseLease ? this->databaseLease->get() : NULL;
}

BObolRtProxyProvider::BObolRtProxyProvider(void)
{
    clear();
}

void
BObolRtProxyProvider::clear(void)
{
    databaseLease.reset();
    proxyKind = BOBOL_LOD_PROXY_AABB;
    useRequestBounds = TRUE;
}

SbBool
BObolRtProxyProvider::setDatabase(struct db_i *database)
{
    this->databaseLease = BObolDatabaseLease::acquire(database);
    return this->databaseLease ? TRUE : FALSE;
}

struct db_i *
BObolRtProxyProvider::getDatabase(void) const
{
    return this->databaseLease ? this->databaseLease->get() : NULL;
}

BObolLodTask::BObolLodTask(void)
{
    clear();
}

void
BObolLodTask::clear(void)
{
    generation = 0;
    request.clear();
    dependencies.clear();
    realize = NULL;
    realizeData = NULL;
    realizeDataFree = NULL;
    cacheWrite = NULL;
    cacheWriteData = NULL;
    debugDelayMilliseconds = 0;
    estimatedWorkingSetBytes = 0;
    dispatchClass = BOBOL_LOD_TASK_DISPATCH_NORMAL;
    publishResult = TRUE;
    writeCache = FALSE;
}

void
BObolLodTask::addDependency(uint64_t taskId)
{
    if (taskId != 0)
	dependencies.push_back(taskId);
}

static const char *
lod_request_leaf_name(const char *name)
{
    if (!name)
	return NULL;

    const char *slash = strrchr(name, '/');
    if (slash && slash[1])
	return slash + 1;

    while (*name == '/')
	name++;
    return name[0] ? name : NULL;
}

const char *
lod_request_object_name(const BObolLodRequest &request)
{
    const char *name = request.objectName.getString();
    const char *leaf = lod_request_leaf_name(name);
    if (leaf)
	return leaf;

    name = request.objectPath.getString();
    return lod_request_leaf_name(name);
}

BObolLodResult
lod_provider_status_result(const BObolLodRequest &request, int status,
			   const char *diagnostic)
{
    BObolLodResult result;

    result.request = request;
    result.cacheKey = bobol_lod_cache_key(request);
    result.qualityTier = request.qualityTier;
    result.providerStatus = status;
    result.terminal = TRUE;
    result.diagnostic = diagnostic ? diagnostic : "";
    if (status == BOBOL_LOD_PROVIDER_CACHE_MISS ||
	status == BOBOL_LOD_PROVIDER_STALE)
	result.stale = TRUE;

    return result;
}

static SbBool
lod_source_full_detail_exceeds_limits(
    const BObolRtSourceFullDetailProvider *provider,
    uint64_t faceCount, uint64_t pointCount)
{
    if (!provider)
	return FALSE;

    if (provider->maxFullDetailFaceCount != 0 &&
	faceCount > provider->maxFullDetailFaceCount)
	return TRUE;
    if (provider->maxFullDetailPointCount != 0 &&
	pointCount > provider->maxFullDetailPointCount)
	return TRUE;

    return FALSE;
}

static SbBool
lod_request_source_counts_known(const BObolLodRequest &request)
{
    return request.sourceCounts.faceCount != 0 ||
	   request.sourceCounts.pointCount != 0 ? TRUE : FALSE;
}

static BObolLodCounts
lod_counts_from_request(const BObolLodRequest &request)
{
    return request.sourceCounts;
}

static BObolLodResult
lod_aabb_result_from_record(const BObolLodRequest &request,
			    const BObolDrawProxyRecord &record,
			    const char *diagnostic)
{
    BObolLodCounts counts = lod_counts_from_request(request);

    if (record.kind != BOBOL_LOD_PROXY_AABB || record.pointCount != 2)
	return lod_provider_status_result(request, BOBOL_LOD_PROVIDER_ERROR,
					  "Obol AABB draw proxy record is invalid");

    SbBox3f bounds;
    bounds.makeEmpty();
    bounds.extendBy(SbVec3f(static_cast<float>(record.points[0][X]),
			    static_cast<float>(record.points[0][Y]),
			    static_cast<float>(record.points[0][Z])));
    bounds.extendBy(SbVec3f(static_cast<float>(record.points[1][X]),
			    static_cast<float>(record.points[1][Y]),
			    static_cast<float>(record.points[1][Z])));
    BObolLodResult result = bobol_lod_aabb_result(request, bounds,
			      &counts);
    if (diagnostic)
	result.diagnostic = diagnostic;
    return result;
}

static BObolLodResult
lod_aabb_result_from_request(const BObolLodRequest &request,
			     SbBool useRequestBounds)
{
    BObolLodCounts counts = lod_counts_from_request(request);
    if (!useRequestBounds || request.bounds.isEmpty())
	return lod_provider_status_result(request, BOBOL_LOD_PROVIDER_CACHE_MISS,
					  "Obol AABB draw proxy cache entry unavailable");
    BObolLodResult result = bobol_lod_aabb_result(request,
			      request.bounds, &counts);
    result.diagnostic = "Obol AABB draw proxy using request bounds";
    return result;
}

static BObolLodResult
lod_aabb_result_from_cache_or_db(const BObolLodRequest &request,
				 struct db_i *dbip,
				 SbBool useRequestBounds)
{
    if (!dbip)
	return lod_aabb_result_from_request(request, useRequestBounds);

    const char *name = lod_request_object_name(request);
    if (!name)
	return lod_provider_status_result(request, BOBOL_LOD_PROVIDER_ERROR,
					  "Obol draw proxy provider request has no object name");

    BObolDrawProxyRecord record;
    bobol_draw_proxy_record_init(&record);
    if (bobol_draw_proxy_cache_get(dbip, name, BOBOL_LOD_PROXY_AABB,
				     &record) ==
	BRLCAD_OK)
	return lod_aabb_result_from_record(request, record,
					   "Obol AABB draw proxy loaded from cache");

    if (bobol_draw_proxy_cache_refresh(dbip, name,
					 BOBOL_LOD_PROXY_AABB, NULL) ==
	BRLCAD_OK &&
	bobol_draw_proxy_cache_get(dbip, name, BOBOL_LOD_PROXY_AABB,
				     &record) ==
	BRLCAD_OK)
	return lod_aabb_result_from_record(request, record,
					   "Obol AABB draw proxy generated and cached");

    return lod_aabb_result_from_request(request, useRequestBounds);
}

static SbBool
lod_obb_proxy_from_points(BObolLodProxy &proxy, const point_t *points,
			  size_t pointCount)
{
    if (!points || pointCount != 8)
	return FALSE;

    point_t center;
    VSETALL(center, 0.0);
    for (int i = 0; i < 8; i++)
	VADD2(center, center, points[i]);
    VSCALE(center, center, 1.0 / 8.0);

    vect_t xaxis, yaxis, zaxis;
    VSUB2(xaxis, points[1], points[0]);
    VSUB2(yaxis, points[2], points[0]);
    VSUB2(zaxis, points[4], points[0]);
    const fastf_t xlen = MAGNITUDE(xaxis);
    const fastf_t ylen = MAGNITUDE(yaxis);
    const fastf_t zlen = MAGNITUDE(zaxis);
    if (xlen <= 0.0 && ylen <= 0.0 && zlen <= 0.0)
	return FALSE;

    if (xlen > 0.0)
	VSCALE(xaxis, xaxis, 1.0 / xlen);
    else
	VSET(xaxis, 1.0, 0.0, 0.0);
    if (ylen > 0.0)
	VSCALE(yaxis, yaxis, 1.0 / ylen);
    else
	VSET(yaxis, 0.0, 1.0, 0.0);
    if (zlen > 0.0)
	VSCALE(zaxis, zaxis, 1.0 / zlen);
    else
	VSET(zaxis, 0.0, 0.0, 1.0);

    proxy.clear();
    proxy.kind = BOBOL_LOD_PROXY_OBB;
    proxy.center = SbVec3f(static_cast<float>(center[X]),
			   static_cast<float>(center[Y]),
			   static_cast<float>(center[Z]));
    proxy.axisX = SbVec3f(static_cast<float>(xaxis[X]),
			  static_cast<float>(xaxis[Y]),
			  static_cast<float>(xaxis[Z]));
    proxy.axisY = SbVec3f(static_cast<float>(yaxis[X]),
			  static_cast<float>(yaxis[Y]),
			  static_cast<float>(yaxis[Z]));
    proxy.axisZ = SbVec3f(static_cast<float>(zaxis[X]),
			  static_cast<float>(zaxis[Y]),
			  static_cast<float>(zaxis[Z]));
    proxy.halfExtents = SbVec3f(static_cast<float>(xlen * 0.5),
				static_cast<float>(ylen * 0.5),
				static_cast<float>(zlen * 0.5));
    proxy.bounds.makeEmpty();
    for (int i = 0; i < 8; i++) {
	proxy.bounds.extendBy(SbVec3f(static_cast<float>(points[i][X]),
				      static_cast<float>(points[i][Y]),
				      static_cast<float>(points[i][Z])));
    }

    return proxy.isValid();
}

static BObolLodResult
lod_obb_result_from_request(const BObolLodRequest &request,
			    SbBool useRequestBounds)
{
    if (!useRequestBounds || request.bounds.isEmpty())
	return lod_provider_status_result(request, BOBOL_LOD_PROVIDER_CACHE_MISS,
				  "Obol OBB draw proxy cache entry unavailable");

    const SbVec3f &minimum = request.bounds.getMin();
    const SbVec3f &maximum = request.bounds.getMax();
    BObolLodProxy proxy;

    proxy.kind = BOBOL_LOD_PROXY_OBB;
    proxy.bounds = request.bounds;
    proxy.center = (minimum + maximum) * 0.5f;
    proxy.halfExtents = (maximum - minimum) * 0.5f;

    BObolLodCounts counts = lod_counts_from_request(request);
    BObolLodResult result = bobol_lod_proxy_result(request, proxy,
						&counts);
    result.diagnostic = "Obol OBB draw proxy using request bounds";
    return result;
}

static BObolLodResult
lod_obb_result_from_cache_or_db(const BObolLodRequest &request,
				struct db_i *dbip)
{
    if (!dbip)
	return lod_provider_status_result(request, BOBOL_LOD_PROVIDER_CACHE_MISS,
					  "Obol OBB draw proxy cache entry unavailable");

    const char *name = lod_request_object_name(request);
    if (!name)
	return lod_provider_status_result(request, BOBOL_LOD_PROVIDER_ERROR,
					  "Obol draw proxy provider request has no object name");

    BObolDrawProxyRecord record;
    bobol_draw_proxy_record_init(&record);
    if (bobol_draw_proxy_cache_get(dbip, name, BOBOL_LOD_PROXY_OBB,
				     &record) !=
	BRLCAD_OK) {
	if (bobol_draw_proxy_cache_refresh(dbip, name,
					     BOBOL_LOD_PROXY_OBB, NULL) !=
	    BRLCAD_OK ||
	    bobol_draw_proxy_cache_get(dbip, name,
					 BOBOL_LOD_PROXY_OBB, &record) !=
	    BRLCAD_OK)
	    return lod_provider_status_result(request,
					      BOBOL_LOD_PROVIDER_CACHE_MISS,
					      "Obol OBB draw proxy cache entry unavailable");
    }

    BObolLodProxy proxy;
    if (!lod_obb_proxy_from_points(proxy, record.points, record.pointCount))
	return lod_provider_status_result(request, BOBOL_LOD_PROVIDER_ERROR,
					  "Obol OBB draw proxy record is invalid");

    BObolLodCounts counts = lod_counts_from_request(request);
    BObolLodResult result = bobol_lod_proxy_result(request, proxy,
			      &counts);
    result.diagnostic = "Obol OBB draw proxy loaded from cache";
    return result;
}

static SbString
lod_vec3_provider_param(const SbVec3f &value)
{
    std::ostringstream out;

    out << std::setprecision(9)
	<< value[0] << " " << value[1] << " " << value[2];
    return SbString(out.str().c_str());
}

static SbString
lod_bounds_provider_param(const SbBox3f &bounds)
{
    std::ostringstream out;
    const SbVec3f &bmin = bounds.getMin();
    const SbVec3f &bmax = bounds.getMax();

    out << std::setprecision(9)
	<< bmin[0] << " " << bmin[1] << " " << bmin[2] << " "
	<< bmax[0] << " " << bmax[1] << " " << bmax[2];
    return SbString(out.str().c_str());
}

static SbString
lod_float_provider_param(float value)
{
    std::ostringstream out;

    out << std::setprecision(9) << value;
    return SbString(out.str().c_str());
}

static const BObolLodProviderParam *
lod_provider_param(const BObolLodRequest &request, const char *name)
{
    const BObolLodProviderParam *found = NULL;

    if (!name)
	return NULL;
    for (size_t i = 0; i < request.providerParams.size(); i++) {
	if (bu_strcmp(request.providerParams[i].name.getString(), name) != 0)
	    continue;
	if (found)
	    return NULL;
	found = &request.providerParams[i];
    }
    return found;
}

static SbBool
lod_provider_param_enabled(const BObolLodRequest &request, const char *name)
{
    const BObolLodProviderParam *param = lod_provider_param(request, name);
    return param && BU_STR_EQUAL(param->value.getString(), "1") ?
	TRUE : FALSE;
}

static void
lod_remove_source_query_provider_params(BObolLodRequest &request)
{
    request.providerParams.erase(
	std::remove_if(request.providerParams.begin(),
		       request.providerParams.end(),
    [](const BObolLodProviderParam &param) {
	return bu_strncmp(param.name.getString(), "source_query.",
		       13) == 0;
    }),
    request.providerParams.end());
}

static SbBool
lod_provider_param_has_no_trailing_tokens(std::istringstream &in)
{
    std::string extra;
    return in >> extra ? FALSE : TRUE;
}

static SbBool
lod_parse_float_provider_param(float &value, const SbString &text)
{
    std::istringstream in(text.getString());
    float parsed = 0.0f;
    if (!(in >> parsed))
	return FALSE;
    if (!std::isfinite(parsed) ||
	!lod_provider_param_has_no_trailing_tokens(in))
	return FALSE;
    value = parsed;
    return TRUE;
}

static SbBool
lod_parse_vec3_provider_param(SbVec3f &value, const SbString &text)
{
    std::istringstream in(text.getString());
    float v[3] = {0.0f, 0.0f, 0.0f};
    for (int i = 0; i < 3; i++) {
	if (!(in >> v[i]))
	    return FALSE;
	if (!std::isfinite(v[i]))
	    return FALSE;
    }
    if (!lod_provider_param_has_no_trailing_tokens(in))
	return FALSE;

    value.setValue(v[0], v[1], v[2]);
    return TRUE;
}

static SbBool
lod_parse_bounds_provider_param(SbBox3f &bounds, const SbString &text)
{
    std::istringstream in(text.getString());
    float v[6] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
    for (int i = 0; i < 6; i++) {
	if (!(in >> v[i]))
	    return FALSE;
	if (!std::isfinite(v[i]))
	    return FALSE;
    }
    if (!lod_provider_param_has_no_trailing_tokens(in))
	return FALSE;

    bounds.makeEmpty();
    bounds.extendBy(SbVec3f(v[0], v[1], v[2]));
    bounds.extendBy(SbVec3f(v[3], v[4], v[5]));
    return !bounds.isEmpty();
}

static SbBool
lod_bounds_intersect(const SbBox3f &a, const SbBox3f &b)
{
    if (a.isEmpty() || b.isEmpty())
	return FALSE;

    const SbVec3f amin = a.getMin();
    const SbVec3f amax = a.getMax();
    const SbVec3f bmin = b.getMin();
    const SbVec3f bmax = b.getMax();

    for (int axis = 0; axis < 3; axis++) {
	if (amax[axis] < bmin[axis] || bmax[axis] < amin[axis])
	    return FALSE;
    }
    return TRUE;
}

static SbBool
lod_request_query_space_is_source_local(const BObolLodRequest &request)
{
    const BObolLodProviderParam *spaceParam =
	lod_provider_param(request, "source_query.space");
    return spaceParam &&
	   bu_strcmp(spaceParam->value.getString(), "source_local") == 0 ?
	   TRUE : FALSE;
}

static SbBool
lod_request_snap_query_bounds(const BObolLodRequest &request,
			      SbBox3f &queryBounds)
{
    if (!lod_request_query_space_is_source_local(request))
	return FALSE;

    const BObolLodProviderParam *boundsParam =
	lod_provider_param(request, "source_query.bounds");
    const BObolLodProviderParam *toleranceParam =
	lod_provider_param(request, "source_query.tolerance");
    if (!boundsParam || !toleranceParam)
	return FALSE;

    float tolerance = 0.0f;
    if (!lod_parse_float_provider_param(tolerance, toleranceParam->value) ||
	tolerance < 0.0f)
	return FALSE;

    return lod_parse_bounds_provider_param(queryBounds, boundsParam->value);
}

static SbBool
lod_request_pick_query_ray(const BObolLodRequest &request,
			   SbVec3f &rayOrigin,
			   SbVec3f &rayDirection)
{
    if (!lod_request_query_space_is_source_local(request))
	return FALSE;

    const BObolLodProviderParam *originParam =
	lod_provider_param(request, "source_query.ray.origin");
    const BObolLodProviderParam *directionParam =
	lod_provider_param(request, "source_query.ray.direction");
    if (!originParam || !directionParam)
	return FALSE;

    if (!lod_parse_vec3_provider_param(rayOrigin, originParam->value) ||
	!lod_parse_vec3_provider_param(rayDirection,
				       directionParam->value) ||
	rayDirection.length() <= 0.0f)
	return FALSE;

    rayDirection.normalize();
    return TRUE;
}

static SbBool
lod_request_has_scoped_subset_query(const BObolLodRequest &request)
{
    SbBox3f queryBounds;
    SbVec3f rayOrigin;
    SbVec3f rayDirection;
    const SbBool hasBounds =
	lod_request_snap_query_bounds(request, queryBounds);
    const SbBool hasRay =
	lod_request_pick_query_ray(request, rayOrigin, rayDirection);

    return hasBounds != hasRay ? TRUE : FALSE;
}

static SbBool
lod_ray_intersects_triangle(const SbVec3f &origin,
			    const SbVec3f &direction,
			    const SbVec3f &a,
			    const SbVec3f &b,
			    const SbVec3f &c)
{
    const float epsilon = 1.0e-7f;
    const SbVec3f ab = b - a;
    const SbVec3f ac = c - a;
    const SbVec3f pvec = direction.cross(ac);
    const float det = ab.dot(pvec);
    if (det > -epsilon && det < epsilon)
	return FALSE;

    const float invDet = 1.0f / det;
    const SbVec3f tvec = origin - a;
    const float u = tvec.dot(pvec) * invDet;
    if (u < 0.0f || u > 1.0f)
	return FALSE;

    const SbVec3f qvec = tvec.cross(ab);
    const float v = direction.dot(qvec) * invDet;
    if (v < 0.0f || u + v > 1.0f)
	return FALSE;

    const float t = ac.dot(qvec) * invDet;
    return t >= 0.0f ? TRUE : FALSE;
}

static BObolLodResult
lod_source_full_detail_payload_result(const BObolLodRequest &request,
				      const struct rt_bot_internal *bot)
{
    BObolLodResult result;
    SbBox3f queryBounds;
    SbBool useQueryBounds =
	lod_request_snap_query_bounds(request, queryBounds);
    SbVec3f queryRayOrigin;
    SbVec3f queryRayDirection;
    SbBool useQueryRay =
	lod_request_pick_query_ray(request, queryRayOrigin, queryRayDirection);
    std::vector<size_t> selectedFaces;

    if (useQueryBounds && useQueryRay) {
	useQueryBounds = FALSE;
	useQueryRay = FALSE;
    }

    result.request = request;
    result.cacheKey = bobol_lod_cache_key(request);
    result.resultKind = BOBOL_LOD_RESULT_FULL_DETAIL;
    result.qualityTier = BOBOL_LOD_QUALITY_FULL_DETAIL;
    result.providerStatus = BOBOL_LOD_PROVIDER_READY;
    result.terminal = TRUE;

    result.geometry.kind = BOBOL_LOD_GEOMETRY_OBOL_MESH;
    result.geometry.providerId = request.providerId;
    result.geometry.providerVersion = request.providerVersion;
    result.geometry.cacheKey = result.cacheKey;
    result.geometry.activeCut = -1;
    result.geometry.borrowed = FALSE;

    result.bounds.makeEmpty();
    if (!useQueryBounds && !useQueryRay &&
	lod_provider_param_enabled(request,
	    BOBOL_LOD_PREPARED_CAD_ONLY_PARAM)) {
	result.preparedCadGeometry =
	    bobol_database_bot_part_geometry(bot, request.drawMode);
	if (!result.preparedCadGeometry) {
	    result.geometry.clear();
	    result.resultKind = BOBOL_LOD_RESULT_NONE;
	    result.providerStatus = BOBOL_LOD_PROVIDER_ERROR;
	    result.diagnostic =
		"RT source full-detail provider could not prepare CAD geometry";
	    return result;
	}
	result.preparedCadGeometryRevision = 1;
	result.geometry.cacheKey = bobol_lod_geometry_cache_key(request);
	result.cacheKey = bobol_lod_cache_key(request);
	result.bounds = request.bounds;
	result.counts.faceCount = bot->num_faces;
	result.counts.originalPointCount = bot->num_vertices;
	if (result.preparedCadGeometry->shaded) {
	    const Obol::TriMesh &mesh =
		*result.preparedCadGeometry->shaded;
	    result.bounds = mesh.bounds;
	    result.counts.pointCount = mesh.positions.size();
	    result.counts.normalCount = mesh.normals.size();
	    result.hasNormals = mesh.normals.empty() ? FALSE : TRUE;
	} else if (result.preparedCadGeometry->wire) {
	    const Obol::WireRep &wire = *result.preparedCadGeometry->wire;
	    result.bounds = wire.bounds;
	    result.counts.pointCount = bot->num_vertices;
	    result.counts.lineCount = wire.segmentCount();
	}
	result.counts.byteCount =
	    bobol_database_part_geometry_estimate_bytes(
		*result.preparedCadGeometry);
	result.shadedCullBackfaces =
	    result.preparedCadGeometry->shadedCullBackfaces ? TRUE : FALSE;
	return result;
    }
    try {
	std::vector<SbVec3f> sourcePoints;
	sourcePoints.reserve(bot->num_vertices);
	for (size_t i = 0; i < bot->num_vertices; i++) {
	    SbVec3f point(static_cast<float>(bot->vertices[i * 3]),
			  static_cast<float>(bot->vertices[i * 3 + 1]),
			  static_cast<float>(bot->vertices[i * 3 + 2]));
	    sourcePoints.push_back(point);
	}

	selectedFaces.reserve(bot->num_faces);
	for (size_t i = 0; i < bot->num_faces; i++) {
	    int ia = bot->faces[i * 3];
	    int ib = bot->faces[i * 3 + 1];
	    int ic = bot->faces[i * 3 + 2];
	    if (ia < 0 || ib < 0 || ic < 0 ||
		static_cast<size_t>(ia) >= bot->num_vertices ||
		static_cast<size_t>(ib) >= bot->num_vertices ||
		static_cast<size_t>(ic) >= bot->num_vertices) {
		result.mesh.clear();
		result.providerStatus = BOBOL_LOD_PROVIDER_ERROR;
		result.diagnostic =
		    "RT source full-detail provider BoT has invalid face indices";
		return result;
	    }

	    if (useQueryBounds) {
		SbBox3f faceBounds;
		faceBounds.makeEmpty();
		faceBounds.extendBy(sourcePoints[static_cast<size_t>(ia)]);
		faceBounds.extendBy(sourcePoints[static_cast<size_t>(ib)]);
		faceBounds.extendBy(sourcePoints[static_cast<size_t>(ic)]);
		if (!lod_bounds_intersect(faceBounds, queryBounds))
		    continue;
	    }
	    if (useQueryRay &&
		!lod_ray_intersects_triangle(queryRayOrigin,
					     queryRayDirection,
					     sourcePoints[static_cast<size_t>(ia)],
					     sourcePoints[static_cast<size_t>(ib)],
					     sourcePoints[static_cast<size_t>(ic)]))
		continue;
	    selectedFaces.push_back(i);
	}

	if (selectedFaces.empty() && (useQueryBounds || useQueryRay)) {
	    result.mesh.clear();
	    result.geometry.clear();
	    result.bounds.makeEmpty();
	    result.counts.clear();
	    result.resultKind = BOBOL_LOD_RESULT_NONE;
	    result.providerStatus = BOBOL_LOD_PROVIDER_FALLBACK;
	    result.diagnostic =
		"RT source full-detail provider scoped query matched no faces";
	    return result;
	}

	if (selectedFaces.empty()) {
	    selectedFaces.reserve(bot->num_faces);
	    for (size_t i = 0; i < bot->num_faces; i++)
		selectedFaces.push_back(i);
	}

	result.counts.faceCount = selectedFaces.size();
	result.mesh.coordIndex.reserve(selectedFaces.size() * 3);
	result.mesh.faceIndex.reserve(selectedFaces.size());
	if (selectedFaces.size() < bot->num_faces) {
	    std::vector<int32_t> sourceToLocal(bot->num_vertices, -1);
	    result.mesh.points.reserve(std::min(bot->num_vertices,
						selectedFaces.size() * 3));
	    result.mesh.vertexIndex.reserve(result.mesh.points.capacity());
	    for (size_t i = 0; i < selectedFaces.size(); i++) {
		size_t faceIndex = selectedFaces[i];
		result.mesh.faceIndex.push_back(static_cast<int32_t>(faceIndex));
		for (size_t j = 0; j < 3; j++) {
		    const int sourceIndex = bot->faces[faceIndex * 3 + j];
		    const size_t sourceSlot = static_cast<size_t>(sourceIndex);
		    int32_t localIndex = sourceToLocal[sourceSlot];
		    if (localIndex < 0) {
			localIndex =
			    static_cast<int32_t>(result.mesh.points.size());
			sourceToLocal[sourceSlot] = localIndex;
			result.mesh.points.push_back(sourcePoints[sourceSlot]);
			result.mesh.vertexIndex.push_back(
			    static_cast<int32_t>(sourceIndex));
		    }
		    result.mesh.coordIndex.push_back(localIndex);
		    result.bounds.extendBy(
			result.mesh.points[static_cast<size_t>(localIndex)]);
		}
	    }
	} else {
	    result.mesh.points.swap(sourcePoints);
	    for (size_t i = 0; i < selectedFaces.size(); i++) {
		size_t faceIndex = selectedFaces[i];
		result.mesh.faceIndex.push_back(static_cast<int32_t>(faceIndex));
		for (size_t j = 0; j < 3; j++) {
		    int idx = bot->faces[faceIndex * 3 + j];
		    result.mesh.coordIndex.push_back(static_cast<int32_t>(idx));
		    result.bounds.extendBy(
			result.mesh.points[static_cast<size_t>(idx)]);
		}
	    }
	}
	result.counts.pointCount = result.mesh.points.size();
    } catch (const std::bad_alloc &) {
	result.mesh.clear();
	result.providerStatus = BOBOL_LOD_PROVIDER_FALLBACK;
	result.diagnostic =
	    "RT source full-detail provider could not allocate BoT payload";
	return result;
    }

    if (!result.mesh.isValid()) {
	result.providerStatus = BOBOL_LOD_PROVIDER_ERROR;
	result.diagnostic =
	    "RT source full-detail provider copied an invalid BoT payload";
    }

    return result;
}

BObolLodResult
bobol_rt_source_full_detail_provider_task(
    const BObolLodRequest &request, void *userData)
{
    BObolRtSourceFullDetailProvider *provider =
	static_cast<BObolRtSourceFullDetailProvider *>(userData);
    struct db_i *dbip = provider ? provider->getDatabase() : NULL;
    if (!dbip)
	return lod_provider_status_result(request, BOBOL_LOD_PROVIDER_ERROR,
					  "RT source full-detail provider has no database");

    const SbBool scopedSubsetRequest =
	lod_request_has_scoped_subset_query(request);

    if (!scopedSubsetRequest && lod_request_source_counts_known(request) &&
	lod_source_full_detail_exceeds_limits(provider,
		request.sourceCounts.faceCount, request.sourceCounts.pointCount))
	return lod_provider_status_result(request, BOBOL_LOD_PROVIDER_FALLBACK,
					  "RT source full-detail provider request exceeds full-detail limits");

    const char *name = lod_request_object_name(request);
    if (!name)
	return lod_provider_status_result(request, BOBOL_LOD_PROVIDER_ERROR,
					  "RT source full-detail provider request has no object name");

    struct directory *dp = db_lookup(dbip, name, LOOKUP_QUIET);
    if (dp == RT_DIR_NULL)
	return lod_provider_status_result(request, BOBOL_LOD_PROVIDER_ERROR,
					  "RT source full-detail provider could not find source object");

    struct rt_db_internal intern;
    RT_DB_INTERNAL_INIT(&intern);
    int internalType = rt_db_get_internal(&intern, dp, dbip, NULL);
    if (internalType < 0)
	return lod_provider_status_result(request, BOBOL_LOD_PROVIDER_ERROR,
					  "RT source full-detail provider could not read source object");

    if (internalType != ID_BOT || intern.idb_type != ID_BOT ||
	intern.idb_ptr == NULL) {
	rt_db_free_internal(&intern);
	return lod_provider_status_result(request, BOBOL_LOD_PROVIDER_ERROR,
					  "RT source full-detail provider source is not a BoT");
    }

    const struct rt_bot_internal *bot =
	    static_cast<const struct rt_bot_internal *>(intern.idb_ptr);
    if (!bot || !bot->vertices || !bot->faces ||
	bot->num_vertices == 0 || bot->num_faces == 0) {
	rt_db_free_internal(&intern);
	return lod_provider_status_result(request, BOBOL_LOD_PROVIDER_ERROR,
					  "RT source full-detail provider source BoT has no mesh payload");
    }
    RT_BOT_CK_MAGIC(bot);

    if (!scopedSubsetRequest && lod_source_full_detail_exceeds_limits(provider,
	    bot->num_faces, bot->num_vertices)) {
	rt_db_free_internal(&intern);
	return lod_provider_status_result(request, BOBOL_LOD_PROVIDER_FALLBACK,
					  "RT source full-detail provider source exceeds full-detail limits");
    }

    if (provider->validateSourceMetrics &&
	((request.sourceCounts.faceCount != 0 &&
	  request.sourceCounts.faceCount != bot->num_faces) ||
	 (request.sourceCounts.pointCount != 0 &&
	  request.sourceCounts.pointCount != bot->num_vertices))) {
	rt_db_free_internal(&intern);
	return lod_provider_status_result(request, BOBOL_LOD_PROVIDER_STALE,
					  "RT source full-detail provider source metrics changed");
    }

    if (bot->num_vertices >
	static_cast<size_t>(std::numeric_limits<int32_t>::max()) ||
	bot->num_faces >
	static_cast<size_t>(std::numeric_limits<int32_t>::max()) ||
	bot->num_faces >
	static_cast<size_t>(std::numeric_limits<size_t>::max() / 3)) {
	rt_db_free_internal(&intern);
	return lod_provider_status_result(request, BOBOL_LOD_PROVIDER_FALLBACK,
					  "RT source full-detail provider source exceeds copy limits");
    }

    BObolLodResult result =
	lod_source_full_detail_payload_result(request, bot);
    if (result.providerStatus == BOBOL_LOD_PROVIDER_READY &&
	!result.preparedCadGeometry &&
	lod_source_full_detail_exceeds_limits(provider,
		result.counts.faceCount, result.counts.pointCount)) {
	result.mesh.clear();
	result.geometry.clear();
	result.bounds.makeEmpty();
	result.counts.clear();
	result.resultKind = BOBOL_LOD_RESULT_NONE;
	result.providerStatus = BOBOL_LOD_PROVIDER_FALLBACK;
	result.diagnostic =
	    "RT source full-detail provider request exceeds full-detail limits";
    }
    rt_db_free_internal(&intern);
    return result;
}

void
bobol_rt_source_full_detail_provider_free(void *userData)
{
    BObolRtSourceFullDetailProvider *provider =
	static_cast<BObolRtSourceFullDetailProvider *>(userData);
    delete provider;
}

SbBool
bobol_lod_rt_source_full_detail_request_from_source_mesh_request(
    BObolLodRequest &request,
    const BObolSourceMeshRequest &sourceRequest,
    const BObolLodRequest *templateRequest)
{
    if (sourceRequest.meshAssetPath.getLength() == 0 &&
	sourceRequest.meshAssetName.getLength() == 0 &&
	sourceRequest.path.getLength() == 0 &&
	sourceRequest.sourceName.getLength() == 0)
	return FALSE;

    if (templateRequest)
	request = *templateRequest;
    else
	request.clear();
    lod_remove_source_query_provider_params(request);

    request.objectPath = sourceRequest.meshAssetPath.getLength() > 0 ?
	sourceRequest.meshAssetPath :
	(sourceRequest.path.getLength() > 0 ?
	 sourceRequest.path : sourceRequest.sourceName);
    request.objectName = sourceRequest.meshAssetName.getLength() > 0 ?
	sourceRequest.meshAssetName : sourceRequest.sourceName;
    if (request.objectName.getLength() == 0) {
	const char *name = lod_request_object_name(request);
	request.objectName = name ? name : "";
    }

    request.providerId = "rt_source_full_detail";
    request.providerVersion = "direct-bot-v1";
    request.qualityTier = BOBOL_LOD_QUALITY_FULL_DETAIL;
    if (request.drawMode == BOBOL_LOD_DRAW_UNKNOWN)
	request.drawMode = BOBOL_LOD_DRAW_SHADED;
    request.bounds = !sourceRequest.meshAssetBounds.isEmpty() ?
	sourceRequest.meshAssetBounds : sourceRequest.bounds;
    request.sourceCounts.clear();
    request.sourceCounts.faceCount = sourceRequest.faceCount;
    request.sourceCounts.pointCount = sourceRequest.pointCount;
    if ((sourceRequest.queryBoundsValid && !sourceRequest.queryBounds.isEmpty()) ||
	sourceRequest.queryRayValid || sourceRequest.queryToleranceValid)
	request.addProviderParam("source_query.space", "source_local");
    if (sourceRequest.queryBoundsValid && !sourceRequest.queryBounds.isEmpty()) {
	request.addProviderParam("source_query.bounds",
				 lod_bounds_provider_param(sourceRequest.queryBounds));
    }
    if (sourceRequest.queryRayValid) {
	request.addProviderParam("source_query.ray.origin",
				 lod_vec3_provider_param(sourceRequest.queryRayOrigin));
	request.addProviderParam("source_query.ray.direction",
				 lod_vec3_provider_param(sourceRequest.queryRayDirection));
    }
    if (sourceRequest.queryToleranceValid) {
	request.addProviderParam("source_query.tolerance",
				 lod_float_provider_param(sourceRequest.queryTolerance));
    }

    return request.objectPath.getLength() > 0 ||
	   request.objectName.getLength() > 0 ? TRUE : FALSE;
}

uint64_t
bobol_lod_submit_rt_source_full_detail_request(
    BObolLodService *service,
    uint64_t generation,
    const BObolSourceMeshRequest &sourceRequest,
    struct db_i *dbip,
    const BObolLodRequest *templateRequest,
    uint64_t maxFullDetailFaceCount,
    uint64_t maxFullDetailPointCount)
{
    if (!service || !dbip)
	return 0;

    BObolRtSourceFullDetailProvider *provider =
	new (std::nothrow) BObolRtSourceFullDetailProvider;
    if (!provider)
	return 0;

    BObolLodTask task;
    task.generation = generation;
    if (!bobol_lod_rt_source_full_detail_request_from_source_mesh_request(
	    task.request, sourceRequest, templateRequest)) {
	delete provider;
	return 0;
    }

    if (!provider->setDatabase(dbip)) {
	delete provider;
	return 0;
    }
    provider->validateSourceMetrics = TRUE;
    provider->maxFullDetailFaceCount = maxFullDetailFaceCount;
    provider->maxFullDetailPointCount = maxFullDetailPointCount;

    task.realize = bobol_rt_source_full_detail_provider_task;
    task.realizeData = provider;
    task.realizeDataFree = bobol_rt_source_full_detail_provider_free;

    uint64_t taskId = service->submitIfNotActive(task);
    if (taskId == 0)
	bobol_rt_source_full_detail_provider_free(provider);

    return taskId;
}

BObolLodResult
bobol_mesh_lod_provider_task(const BObolLodRequest &request,
			       void *userData)
{
    BObolMeshLodProvider *provider =
	static_cast<BObolMeshLodProvider *>(userData);
    struct db_i *dbip = provider ? provider->getDatabase() : NULL;
    if (!dbip)
	return lod_provider_status_result(request, BOBOL_LOD_PROVIDER_ERROR,
					  "Obol mesh LoD provider has no database");
    if (provider->service)
	return provider->service->realizeResidentMeshLod(request, *provider);

    const char *name = lod_request_object_name(request);
    if (!name)
	return lod_provider_status_result(request, BOBOL_LOD_PROVIDER_ERROR,
					  "Obol mesh LoD provider request has no object name");

    struct BObolMeshLodCacheStatus status =
	    BOBOL_MESH_LOD_CACHE_STATUS_INIT;
    if (bobol_mesh_lod_cache_status(dbip, name, &status) != BRLCAD_OK)
	return lod_provider_status_result(request, BOBOL_LOD_PROVIDER_ERROR,
					  "Obol mesh LoD provider could not query cache status");

    if ((!status.has_cache_key || !status.has_cached_payload ||
	 status.stale_cache_entry) && provider->refreshMissing) {
	if (bobol_mesh_lod_cache_refresh(dbip, name, &status) != BRLCAD_OK)
	    return lod_provider_status_result(request,
					      BOBOL_LOD_PROVIDER_CACHE_MISS,
					      "Obol mesh LoD provider could not refresh cache entry");
    }

    struct BObolMeshLod *lod = bobol_mesh_lod_get(dbip, name);
    if (!lod) {
	std::ostringstream diagnostic;
	diagnostic << "Obol mesh LoD provider has no cache payload for "
		   << name << " (cache_key=" << status.cache_key
		   << ", has_key=" << status.has_cache_key
		   << ", has_payload=" << status.has_cached_payload
		   << ", stale=" << status.stale_cache_entry << ")";
	return lod_provider_status_result(request,
					  status.stale_cache_entry ? BOBOL_LOD_PROVIDER_STALE :
					  BOBOL_LOD_PROVIDER_CACHE_MISS,
					  diagnostic.str().c_str());
    }

    struct BObolMeshLodHierarchyInfo hierarchy =
	BOBOL_MESH_LOD_HIERARCHY_INFO_INIT;
    if (!bobol_mesh_lod_hierarchy_info_get(lod, &hierarchy)) {
	bobol_mesh_lod_destroy(lod);
	return lod_provider_status_result(request,
	    BOBOL_LOD_PROVIDER_CACHE_MISS,
	    "Obol mesh LoD provider loaded no hierarchy metadata");
    }
    int requestedCut = provider->useForcedCut ?
	provider->forcedCut : request.requestedCut;
    if (!provider->useForcedCut && request.projectedPixelDiameter > 0.0f &&
	request.targetPixelError > 0.0f)
	requestedCut = bobol_mesh_lod_select_cut(&hierarchy,
	    request.projectedPixelDiameter, request.targetPixelError);
    if (requestedCut < hierarchy.min_cut)
	requestedCut = hierarchy.min_cut;
    if (requestedCut > hierarchy.max_cut)
	requestedCut = hierarchy.max_cut;
    const int load_ret = bobol_mesh_lod_load_cut(
	lod, requestedCut, provider->resetExisting ? 1 : 0);
    if (load_ret < 0) {
	bobol_mesh_lod_destroy(lod);
	return lod_provider_status_result(request,
					  BOBOL_LOD_PROVIDER_CACHE_MISS,
					  "Obol mesh LoD provider could not load the requested cut");
    }

    struct BObolMeshLodInfo info = BOBOL_MESH_LOD_INFO_INIT;
    int have_info = bobol_mesh_lod_info_get(lod, &info);
    const char *traceFilter = getenv("BOBOL_LOD_TRACE_OBJECT");
    if (traceFilter && traceFilter[0] &&
	((name && strstr(name, traceFilter)) ||
	 (request.objectPath.getLength() > 0 &&
	  strstr(request.objectPath.getString(), traceFilter)))) {
	bu_log("BObol LoD provider trace object=%s request_cut=%d "
	       "loaded_cut=%d faces=%zu points=%zu have_info=%d "
	       "view_revision=%llu policy_revision=%llu\n",
	       name ? name : "", request.requestedCut, load_ret,
	       info.face_count, info.point_count, have_info,
	       static_cast<unsigned long long>(request.viewRevision.value()),
	       static_cast<unsigned long long>(request.policyRevision.value()));
    }
    if (!bobol_mesh_lod_has_active_data(lod)) {
	BObolLodResult result =
	    bobol_lod_result_from_mesh_lod_info(request, info, &status);
	bobol_mesh_lod_destroy(lod);
	result.providerStatus = BOBOL_LOD_PROVIDER_CACHE_MISS;
	result.diagnostic = "Obol mesh LoD provider loaded no active mesh data";
	return result;
    }
    if (!have_info) {
	bobol_mesh_lod_destroy(lod);
	return lod_provider_status_result(request,
					  BOBOL_LOD_PROVIDER_CACHE_MISS,
					  "Obol mesh LoD provider loaded no mesh metadata");
    }

    BObolLodResult result =
	bobol_lod_result_from_mesh_lod_info(request, info, &status);
    result.resolvedCut = requestedCut;
    {
	BObolLodRequest resolvedIdentity = request;
	resolvedIdentity.requestedCut = requestedCut;
	result.geometry.cacheKey =
	    bobol_lod_geometry_cache_key(resolvedIdentity);
    }
    if (result.providerStatus == BOBOL_LOD_PROVIDER_READY) {
	struct BObolMeshLodData data;
	if (!bobol_mesh_lod_data_get(lod, &data) ||
	    !bobol_lod_mesh_payload_from_mesh_lod_data(result.mesh, data)) {
	    bobol_mesh_lod_destroy(lod);
	    return lod_provider_status_result(request,
					      BOBOL_LOD_PROVIDER_CACHE_MISS,
					      "Obol mesh LoD provider could not copy active mesh payload");
	}
	if (provider->shrinkAfterCopy)
	    bobol_mesh_lod_memshrink(lod);
    }

    bobol_mesh_lod_destroy(lod);
    return result;
}

BObolLodResult
bobol_mesh_lod_cache_provider_task(const BObolLodRequest &request,
				     void *userData)
{
    BObolMeshLodProvider *provider =
	static_cast<BObolMeshLodProvider *>(userData);
    struct db_i *dbip = provider ? provider->getDatabase() : NULL;
    if (!dbip)
	return lod_provider_status_result(request, BOBOL_LOD_PROVIDER_ERROR,
					  "Obol mesh LoD cache provider has no database");

    const char *name = lod_request_object_name(request);
    if (!name)
	return lod_provider_status_result(request, BOBOL_LOD_PROVIDER_ERROR,
					  "Obol mesh LoD cache provider request has no object name");

    struct BObolMeshLodCacheStatus status =
	    BOBOL_MESH_LOD_CACHE_STATUS_INIT;
    if (bobol_mesh_lod_cache_status(dbip, name, &status) != BRLCAD_OK)
	return lod_provider_status_result(request, BOBOL_LOD_PROVIDER_ERROR,
					  "Obol mesh LoD cache provider could not query cache status");

    if ((!status.has_cache_key || !status.has_cached_payload ||
	 status.stale_cache_entry) && provider->refreshMissing) {
	if (bobol_mesh_lod_cache_refresh(dbip, name, &status) != BRLCAD_OK)
	    return lod_provider_status_result(request,
					      BOBOL_LOD_PROVIDER_CACHE_MISS,
					      "Obol mesh LoD cache provider could not refresh cache entry");
    }

    BObolLodResult result;
    result.request = request;
    result.cacheKey = bobol_lod_cache_key(request);
    result.resultKind = BOBOL_LOD_RESULT_DIAGNOSTIC;
    result.qualityTier = request.qualityTier;
    result.providerStatus =
	(status.has_cache_key && status.has_cached_payload &&
	 !status.stale_cache_entry) ? BOBOL_LOD_PROVIDER_READY :
	(status.stale_cache_entry ? BOBOL_LOD_PROVIDER_STALE :
	 BOBOL_LOD_PROVIDER_CACHE_MISS);
    result.terminal = TRUE;
    result.geometry.kind = BOBOL_LOD_GEOMETRY_MESH_LOD_CACHE;
    result.geometry.providerId = request.providerId;
    result.geometry.providerVersion = request.providerVersion;
    result.geometry.providerToken = status.cache_key;
    result.geometry.cacheKey = result.cacheKey;
    if (result.providerStatus == BOBOL_LOD_PROVIDER_READY)
	result.diagnostic = "Obol mesh LoD cache entry ready";
    else
	result.diagnostic = "Obol mesh LoD cache entry unavailable";
    return result;
}

BObolLodResult
bobol_rt_proxy_provider_task(const BObolLodRequest &request,
			       void *userData)
{
    BObolRtProxyProvider *provider =
	static_cast<BObolRtProxyProvider *>(userData);
    if (!provider)
	return lod_provider_status_result(request, BOBOL_LOD_PROVIDER_ERROR,
					  "Obol draw proxy provider has no provider state");

    if (provider->proxyKind == BOBOL_LOD_PROXY_AABB)
	return lod_aabb_result_from_cache_or_db(request, provider->getDatabase(),
						provider->useRequestBounds);

    if (provider->proxyKind != BOBOL_LOD_PROXY_OBB)
	return lod_provider_status_result(request, BOBOL_LOD_PROVIDER_ERROR,
					  "Obol draw proxy provider has unknown proxy kind");

    BObolLodResult result = lod_obb_result_from_cache_or_db(request,
			      provider->getDatabase());
    if (result.providerStatus == BOBOL_LOD_PROVIDER_READY)
	return result;

    BObolLodResult fallback = lod_obb_result_from_request(
	request, provider->useRequestBounds);
    return fallback.providerStatus == BOBOL_LOD_PROVIDER_READY ?
	fallback : result;
}

void
bobol_rt_proxy_provider_free(void *userData)
{
    BObolRtProxyProvider *provider =
	static_cast<BObolRtProxyProvider *>(userData);
    delete provider;
}

void
bobol_mesh_lod_provider_free(void *userData)
{
    BObolMeshLodProvider *provider =
	static_cast<BObolMeshLodProvider *>(userData);
    delete provider;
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
