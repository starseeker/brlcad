/* D A T A B A S E _ S O U R C E _ C O M P A C T _ R E G I S T R Y . C P P
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 */

/** @file database_source_compact_registry.cpp
 *
 * Compact occurrence registry construction, CAD part geometry hashing and
 * batching, and compiled CAD assembly synchronization.
 */

#include "common.h"
#include "scalar_publication_private.h"

#include "BObol/BDatabaseSource.h"
#include "BObol/BMeshShape.h"
#include "BObol/BVListShape.h"
#include "cad_assembly_private.h"
#include "cad_normals_private.h"
#include "cad_publication_private.h"
#include "compact_occurrence_registry_private.h"
#include "database_source_compact_registry_private.h"
#include "database_source_mesh_geometry_private.h"
#include "database_source_presentation_private.h"
#include "database_source_private.h"
#include "database_source_realization.h"
#include "performance_private.h"
#include "transaction_fault_private.h"

#include "bu/str.h"

#include <Inventor/nodes/SoGroup.h>
#include <Inventor/nodes/SoMatrixTransform.h>
#include <Inventor/nodes/SoSeparator.h>
#include <Inventor/tools/SbModernUtils.h>

#include <algorithm>
#include <array>
#include <cinttypes>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <memory>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

void
compact_sync_shape_summary(BObolCompactInstanceEntry &entry)
{
    compact_sync_shape_summary_state(entry);
    BObolRealizedShapeSummary &summary = entry.shapeSummary;
    summary.bounds = database_source_transform_bounds(
	compact_part_geometry_bounds(entry.geometry), entry.geometryTransform);
    summary.boundsValid = !summary.bounds.isEmpty();
    summary.pointCount = 0;
    summary.commandCount = 0;
    summary.segmentCount = 0;
    summary.triangleCount = 0;
    summary.indexCount = 0;
    if (entry.geometry && entry.geometry->points) {
	const Obol::PointRep &points = *entry.geometry->points;
	summary.pointCount = static_cast<int>(points.positions.size());
	summary.commandCount = summary.pointCount;
	summary.pointPrimitiveCount = summary.pointCount;
    }
    if (entry.geometry && entry.geometry->wire) {
	const Obol::WireRep &wire = *entry.geometry->wire;
	const int wirePointCount = static_cast<int>(wire.segmentPoints.size());
	summary.pointCount += wirePointCount;
	summary.commandCount += wirePointCount;
	summary.segmentCount = static_cast<int>(wire.segmentCount());
	for (const Obol::WirePolyline &polyline : wire.polylines) {
	    summary.pointCount += static_cast<int>(polyline.points.size());
	    summary.segmentCount += polyline.points.empty() ? 0 :
		static_cast<int>(polyline.points.size() - 1);
	}
    }
    if (entry.geometry && entry.geometry->shaded) {
	const Obol::TriMesh &mesh = *entry.geometry->shaded;
	summary.pointCount = static_cast<int>(mesh.positions.size());
	summary.indexCount = static_cast<int>(mesh.indices.size());
	summary.triangleCount = static_cast<int>(mesh.indices.size() / 3);
    }
}

static bool
compact_appearance_equal(const BObolCompactInstanceEntry &a,
	const BObolCompactInstanceEntry &b)
{
    return compact_style_equal(a.normalStyle, b.normalStyle) &&
	compact_style_equal(a.selectedStyle, b.selectedStyle) &&
	compact_style_equal(a.highlightedStyle, b.highlightedStyle);
}

static Obol::InstanceStyle
cad_vlist_style_state(const SoBRLVListShape *shape, SbBool selected,
	SbBool highlighted)
{
    Obol::InstanceStyle style;
    if (!shape)
	return style;

    style.hasColorOverride = true;
    style.useGeometryColor = !(selected || highlighted ||
	shape->ghosted.getValue() || shape->colorOverride.getValue());
    cad_shape_color(selected, shape->selectedColor.getValue(), highlighted,
		    shape->highlightedColor.getValue(),
		    shape->ghosted.getValue(), shape->ghostedColor.getValue(),
		    shape->colorOverride.getValue(), shape->color.getValue(),
		    shape->materialColorValid.getValue(),
		    shape->materialColor.getValue(), shape->color.getValue(),
		    shape->transparency.getValue(), style.color);
    style.lineWidth = shape->lineWidth.getValue() > 0 ?
		      static_cast<float>(shape->lineWidth.getValue()) : 1.0f;
    if (shape->lineStyle.getValue() != 0)
	style.linePattern = 0xcf33u;
    return style;
}

static Obol::InstanceStyle
cad_vlist_style(const SoBRLVListShape *shape)
{
    return cad_vlist_style_state(shape,
	shape ? shape->selected.getValue() : FALSE,
	shape ? shape->highlighted.getValue() : FALSE);
}

static Obol::InstanceStyle
cad_mesh_style_state(const SoBRLMeshShape *shape, SbBool selected,
	SbBool highlighted)
{
    Obol::InstanceStyle style;
    if (!shape)
	return style;

    style.hasColorOverride = true;
    style.useGeometryColor = !(selected || highlighted ||
	shape->ghosted.getValue() || shape->colorOverride.getValue());
    cad_shape_color(selected, shape->selectedColor.getValue(), highlighted,
		    shape->highlightedColor.getValue(),
		    shape->ghosted.getValue(), shape->ghostedColor.getValue(),
		    shape->colorOverride.getValue(), shape->color.getValue(),
		    shape->materialColorValid.getValue(),
		    shape->materialColor.getValue(), shape->color.getValue(),
		    shape->transparency.getValue(), style.color);
    style.lineWidth = shape->lineWidth.getValue() > 0 ?
		      static_cast<float>(shape->lineWidth.getValue()) : 1.0f;
    if (shape->lineStyle.getValue() != 0)
	style.linePattern = 0xcf33u;
    return style;
}

static Obol::InstanceStyle
cad_mesh_style(const SoBRLMeshShape *shape)
{
    return cad_mesh_style_state(shape,
	shape ? shape->selected.getValue() : FALSE,
	shape ? shape->highlighted.getValue() : FALSE);
}

static int
cad_vlist_point(const SoBRLVListShape *shape,
		const SoBRLVListShape *geom,
		int index,
		SbVec3f &point)
{
    if (!geom || index < 0 || index >= geom->point.getNum())
	return 0;

    double precise[3] = {0.0, 0.0, 0.0};
    if (shape && shape->getPrecisePoint(index, precise)) {
	point.setValue(static_cast<float>(precise[0]),
		       static_cast<float>(precise[1]),
		       static_cast<float>(precise[2]));
	return 1;
    }

    point = geom->point[index];
    return 1;
}

class CadGeometryHash {
public:
    CadGeometryHash(void) :
	first(14695981039346656037ULL),
	second(7809847782465536322ULL)
    {
    }

    void appendByte(uint8_t value)
    {
	first = (first ^ value) * 1099511628211ULL;
	second = (second ^ value) * 14029467366897019727ULL;
    }

    void appendU32(uint32_t value)
    {
	first = (first ^ value) * 1099511628211ULL;
	second = (second ^ value) * 14029467366897019727ULL;
    }

    void appendU64(uint64_t value)
    {
	this->appendU32(static_cast<uint32_t>(value));
	this->appendU32(static_cast<uint32_t>(value >> 32));
    }

    void appendFloat(float value)
    {
	uint32_t bits = 0;
	static_assert(sizeof(bits) == sizeof(value), "float hash encoding");
	memcpy(&bits, &value, sizeof(bits));
	this->appendU32(bits);
    }

    void appendVec3(const SbVec3f &value)
    {
	this->appendFloat(value[0]);
	this->appendFloat(value[1]);
	this->appendFloat(value[2]);
    }

    void appendBox(const SbBox3f &value)
    {
	this->appendByte(value.isEmpty() ? 0 : 1);
	if (value.isEmpty())
	    return;
	this->appendVec3(value.getMin());
	this->appendVec3(value.getMax());
    }

    void appendQuantization(const Obol::ProgressiveQuantization &value)
    {
	this->appendByte(value.xBits);
	this->appendByte(value.yBits);
	this->appendByte(value.zBits);
    }

    void appendString(const char *value)
    {
	if (!value)
	    return;
	for (; *value; value++)
	    this->appendByte(static_cast<uint8_t>(*value));
	this->appendByte(0);
    }

    Obol::PartId id(void) const
    {
	Obol::PartId result;
	result.w0 = first;
	result.w1 = second;
	return result;
    }

private:
    uint64_t first;
    uint64_t second;
};

template <typename Geometry>
static int
cad_part_key_for_geometry_impl(const char *kind,
			  const Geometry &geometry,
			  std::string &key)
{
    if (!kind)
	return 0;

    CadGeometryHash hash;
    hash.appendString(kind);
    /* Part identity covers presentation semantics as well as vertex arrays.
     * A degenerate AABB around a line can have byte-identical endpoints to
     * the authored line it temporarily represents.  Deduplicating those two
     * records under one PartId leaves whichever structuralProxy marker was
     * inserted first authoritative for every occurrence, so a completed
     * stream may continue drawing and counting the box forever. */
    hash.appendByte(geometry.shadedCullBackfaces ? 1 : 0);
    hash.appendByte(geometry.subpixelProxyEligible ? 1 : 0);
    hash.appendByte(geometry.structuralProxy ? 1 : 0);
    if (geometry.displayPlane) {
	/* Preserve ordinary part identities; display placement is additional
	 * immutable geometry data, independent of a particular camera. */
	hash.appendString("display-plane");
	hash.appendVec3(geometry.displayPlane->anchor);
	hash.appendFloat(geometry.displayPlane->pixelsPerUnit);
    }
    hash.appendByte(geometry.conservativeBounds ? 1 : 0);
    if (geometry.conservativeBounds)
	hash.appendBox(*geometry.conservativeBounds);
    hash.appendByte(geometry.points ? 1 : 0);
    if (geometry.points) {
	const Obol::PointRep &points = *geometry.points;
	hash.appendU32(
	    static_cast<uint32_t>(points.positions.size()));
	for (const SbVec3f &point : points.positions)
	    hash.appendVec3(point);
	hash.appendU32(
	    static_cast<uint32_t>(points.pointIds.size()));
	for (uint32_t id : points.pointIds)
	    hash.appendU32(id);
	hash.appendU32(
	    static_cast<uint32_t>(points.colorValid.size()));
	for (uint8_t valid : points.colorValid)
	    hash.appendByte(valid);
	hash.appendU32(
	    static_cast<uint32_t>(points.colors.size()));
	for (const SbColor &color : points.colors)
	    hash.appendVec3(color);
	hash.appendU32(
	    static_cast<uint32_t>(points.scaleValid.size()));
	for (uint8_t valid : points.scaleValid)
	    hash.appendByte(valid);
	hash.appendU32(
	    static_cast<uint32_t>(points.scales.size()));
	for (float scale : points.scales)
	    hash.appendFloat(scale);
	hash.appendU32(
	    static_cast<uint32_t>(points.normalValid.size()));
	for (uint8_t valid : points.normalValid)
	    hash.appendByte(valid);
	hash.appendU32(
	    static_cast<uint32_t>(points.normals.size()));
	for (const SbVec3f &normal : points.normals)
	    hash.appendVec3(normal);
	hash.appendBox(points.bounds);
    }
    if (geometry.shadedIsFill)
	hash.appendString("filled-areas");
    hash.appendByte(geometry.wire ? 1 : 0);
    if (geometry.wire) {
	const Obol::WireRep &wire = *geometry.wire;
	hash.appendU32(
	    static_cast<uint32_t>(wire.segmentPoints.size()));
	for (const SbVec3f &point : wire.segmentPoints)
	    hash.appendVec3(point);
	hash.appendU32(
	    static_cast<uint32_t>(wire.segmentIds.size()));
	for (uint32_t id : wire.segmentIds)
	    hash.appendU32(id);
	if (!wire.styleRuns.empty()) {
	    hash.appendString("wire-style-runs");
	    hash.appendU64(wire.styleRuns.size());
	    for (const auto &run : wire.styleRuns) {
		hash.appendU64(run.firstSegment);
		hash.appendFloat(run.style.widthScale);
		hash.appendU32(run.style.colorValid ? 1u : 0u);
		for (int channel = 0; channel < 4; ++channel)
		    hash.appendFloat(run.style.color[channel]);
		hash.appendU32(run.style.patternValid ? 1u : 0u);
		hash.appendU32(run.style.linePattern);
		hash.appendU32(run.style.linePatternFactor);
	    }
	}
	hash.appendU32(
	    static_cast<uint32_t>(wire.polylines.size()));
	for (const Obol::WirePolyline &polyline : wire.polylines) {
	    hash.appendU32(polyline.edgeId);
	    hash.appendU32(
		static_cast<uint32_t>(polyline.points.size()));
	    for (const SbVec3f &point : polyline.points)
		hash.appendVec3(point);
	}
	hash.appendBox(wire.bounds);
	const bool progressiveWire = wire.isProgressive();
	hash.appendByte(progressiveWire ? 1 : 0);
	if (progressiveWire) {
	    hash.appendU32(static_cast<uint32_t>(wire.progressiveCuts.size()));
	    for (const Obol::ProgressiveWireCut &cut : wire.progressiveCuts) {
		hash.appendU32(cut.segmentFirst);
		hash.appendU32(cut.segmentCount);
		hash.appendQuantization(cut.quantization);
		hash.appendFloat(cut.maximumNormalizedError);
	    }
	    hash.appendByte(wire.progressiveMinimumCut);
	    hash.appendByte(wire.progressiveResidentCut);
	    hash.appendVec3(wire.progressiveQuantizationMinimum);
	    hash.appendVec3(wire.progressiveQuantizationMaximum);
	    hash.appendU64(wire.progressiveLineage);
	    hash.appendU32(static_cast<uint32_t>(
		wire.progressiveClusters.size()));
	    hash.appendU32(wire.progressiveClusterGridResolution);
	    for (const Obol::ProgressiveWireCluster &cluster :
		 wire.progressiveClusters) {
		hash.appendBox(cluster.bounds);
		hash.appendByte(cluster.residentCut);
		hash.appendU32(static_cast<uint32_t>(cluster.ranges.size()));
		for (const Obol::ProgressiveWireClusterRange &range :
		     cluster.ranges) {
		    hash.appendU32(range.firstSegment);
		    hash.appendU32(range.segmentCount);
		    hash.appendByte(range.activationCut);
		}
	    }
	}
    }
    hash.appendByte(geometry.shaded ? 1 : 0);
    if (geometry.shaded) {
	const Obol::TriMesh &mesh = *geometry.shaded;
	hash.appendU32(
	    static_cast<uint32_t>(mesh.positions.size()));
	for (const SbVec3f &point : mesh.positions)
	    hash.appendVec3(point);
	hash.appendU32(
	    static_cast<uint32_t>(mesh.normals.size()));
	for (const SbVec3f &normal : mesh.normals)
	    hash.appendVec3(normal);
	hash.appendU32(
	    static_cast<uint32_t>(mesh.indices.size()));
	for (uint32_t index : mesh.indices)
	    hash.appendU32(index);
	hash.appendU32(static_cast<uint32_t>(mesh.styleRuns.size()));
	for (const Obol::FillStyleRun &run : mesh.styleRuns) {
	    hash.appendU64(run.firstTriangle);
	    hash.appendByte(run.style.backgroundMask ? 1 : 0);
	    hash.appendByte(run.style.colorValid ? 1 : 0);
	    if (run.style.colorValid) {
		hash.appendFloat(run.style.color[0]);
		hash.appendFloat(run.style.color[1]);
		hash.appendFloat(run.style.color[2]);
		hash.appendFloat(run.style.color[3]);
	    }
	}
	hash.appendBox(mesh.bounds);
	const bool progressiveMesh = mesh.isProgressive();
	hash.appendByte(progressiveMesh ? 1 : 0);
	if (progressiveMesh) {
	    hash.appendU32(static_cast<uint32_t>(mesh.progressiveCuts.size()));
	    for (const Obol::ProgressiveTriangleCut &cut :
		 mesh.progressiveCuts) {
		hash.appendU32(cut.indexCount);
		hash.appendU32(cut.positionCount);
		hash.appendQuantization(cut.quantization);
	    }
	    hash.appendByte(mesh.progressiveMinimumCut);
	    hash.appendByte(mesh.progressiveResidentCut);
	    hash.appendVec3(mesh.progressiveQuantizationMinimum);
	    hash.appendVec3(mesh.progressiveQuantizationMaximum);
	    hash.appendU64(mesh.progressiveLineage);
	    hash.appendU32(static_cast<uint32_t>(
		mesh.progressiveClusters.size()));
	    hash.appendU32(mesh.progressiveClusterGridResolution);
	    for (const Obol::ProgressiveTriangleCluster &cluster :
		 mesh.progressiveClusters) {
		hash.appendBox(cluster.bounds);
		hash.appendByte(cluster.residentCut);
		hash.appendU32(static_cast<uint32_t>(cluster.ranges.size()));
		for (const Obol::ProgressiveTriangleClusterRange &range :
		     cluster.ranges) {
		    hash.appendU32(range.firstIndex);
		    hash.appendU32(range.indexCount);
		    hash.appendByte(range.activationCut);
		}
	    }
	}
    }
    const Obol::PartId contentId = hash.id();
    char digest[96] = {0};
    snprintf(digest, sizeof(digest), "%s:%016" PRIx64 "%016" PRIx64,
	kind, contentId.w1, contentId.w0);
    key.assign(digest);
    return 1;
}

static int
cad_vlist_part_geometry_supported(const SoBRLVListShape *shape,
				  const SoBRLVListShape **geomOut,
				  int *countOut)
{
    if (!shape || shape->editEmphasis.getValue() ||
	shape->selectedPrimitive.getNum() > 0 ||
	shape->highlightedPrimitive.getNum() > 0)
	return 0;

    const SoBRLVListShape *geom = shape->getGeometrySource();
    if (!geom)
	return 0;

    int n = geom->point.getNum();
    if (geom->command.getNum() < n)
	n = geom->command.getNum();
    if (n <= 0)
	return 0;

    if (geomOut)
	*geomOut = geom;
    if (countOut)
	*countOut = n;
    return 1;
}

static int
cad_vlist_part_geometry(const SoBRLVListShape *shape,
			Obol::PartGeometryBuilder &geometry)
{
    const SoBRLVListShape *geom = NULL;
    int n = 0;
    if (!cad_vlist_part_geometry_supported(shape, &geom, &n))
	return 0;

    Obol::WireRep wire;
    wire.bounds.makeEmpty();
    wire.segmentPoints.reserve(static_cast<size_t>(n) * 2u);
    wire.segmentIds.reserve(static_cast<size_t>(n));
    Obol::PointRep points;
    points.bounds.makeEmpty();
    points.positions.reserve(static_cast<size_t>(n));
    points.pointIds.reserve(static_cast<size_t>(n));
    SbBool haveLast = FALSE;
    int lastIndex = -1;
    uint32_t segmentIndex = 0;
    for (int i = 0; i < n; i++) {
	const int command = geom->command[i];
	if (command == SoBRLVListShape::POINT) {
	    SbVec3f point;
	    if (!cad_vlist_point(shape, geom, i, point))
		return 0;
	    points.positions.push_back(point);
	    points.pointIds.push_back(static_cast<uint32_t>(i));
	    points.bounds.extendBy(point);
	    SbColor color;
	    const SbBool colorValid = shape->getPointColor(i, color);
	    points.colorValid.push_back(colorValid ? 1u : 0u);
	    points.colors.push_back(colorValid ? color :
		SbColor(1.0f, 1.0f, 1.0f));
	    float scale = 0.0f;
	    const SbBool scaleValid = shape->getPointScale(i, scale);
	    points.scaleValid.push_back(scaleValid ? 1u : 0u);
	    points.scales.push_back(scaleValid ? scale : 0.0f);
	    if (scaleValid && scale > 0.0f) {
		const SbVec3f extent(scale, scale, scale);
		points.bounds.extendBy(point - extent);
		points.bounds.extendBy(point + extent);
	    }
	    SbVec3f normal;
	    const SbBool normalValid = shape->getPointNormal(i, normal);
	    points.normalValid.push_back(normalValid ? 1u : 0u);
	    points.normals.push_back(normalValid ? normal :
		SbVec3f(0.0f, 0.0f, 1.0f));
	    continue;
	}
	if (command == SoBRLVListShape::MOVE) {
	    haveLast = TRUE;
	    lastIndex = i;
	    continue;
	}
	if (command != SoBRLVListShape::DRAW || !haveLast ||
	    lastIndex < 0)
	    continue;

	SbVec3f a;
	SbVec3f b;
	if (!cad_vlist_point(shape, geom, lastIndex, a) ||
	    !cad_vlist_point(shape, geom, i, b))
	    return 0;
	wire.bounds.extendBy(a);
	wire.bounds.extendBy(b);
	wire.segmentPoints.push_back(a);
	wire.segmentPoints.push_back(b);
	wire.segmentIds.push_back(segmentIndex++);
	lastIndex = i;
    }

    if (wire.segmentPoints.empty() && points.positions.empty())
	return 0;
    if (!points.positions.empty())
	geometry.points = std::move(points);
    if (!wire.segmentPoints.empty())
	geometry.wire = std::move(wire);
    const char *source_type = shape->sourceType.getValue().getString();
    const char *geometry_kind = shape->geometryKind.getValue().getString();
    if (source_type && geometry_kind &&
	BU_STR_EQUAL(source_type, "proxy") &&
	(BU_STR_EQUAL(geometry_kind, "aabb") ||
	 BU_STR_EQUAL(geometry_kind, "obb"))) {
	/* The source remains a full conservative proxy for bounds and picks.
	 * SoCADAssembly alone decides whether its projected extent can be
	 * represented by one depth-tested pixel in this view. */
	geometry.subpixelProxyEligible = true;
	geometry.structuralProxy = true;
    }
    return 1;
}

static int
cad_mesh_part_geometry(const SoBRLMeshShape *shape,
		       Obol::PartGeometryBuilder &geometry)
{
    if (!shape || shape->editEmphasis.getValue() ||
	shape->selectedPrimitive.getNum() > 0 ||
	shape->highlightedPrimitive.getNum() > 0)
	return 0;

    const SoBRLMeshShape *geom = shape->getGeometrySource();
    if (!geom || geom->point.getNum() <= 0 ||
	geom->coordIndex.getNum() <= 0)
	return 0;

    Obol::TriMesh mesh;
    mesh.bounds.makeEmpty();
    mesh.positions.reserve(static_cast<size_t>(geom->point.getNum()));
    for (int i = 0; i < geom->point.getNum(); i++) {
	mesh.positions.push_back(geom->point[i]);
	mesh.bounds.extendBy(geom->point[i]);
    }
    mesh.indices.reserve(static_cast<size_t>(geom->coordIndex.getNum()));
    std::vector<int32_t> cornerIndices;
    cornerIndices.reserve(static_cast<size_t>(geom->coordIndex.getNum()));
    for (int i = 0; i < geom->coordIndex.getNum(); i++) {
	const int idx = geom->coordIndex[i];
	if (idx < 0 || idx >= geom->point.getNum())
	    return 0;
	mesh.indices.push_back(static_cast<uint32_t>(idx));
	cornerIndices.push_back(idx);
    }
    if (mesh.indices.empty() || mesh.bounds.isEmpty())
	return 0;

    std::vector<SbVec3f> cornerNormals;
    if (geom->normal.getNum() == geom->coordIndex.getNum()) {
	cornerNormals.reserve(static_cast<size_t>(geom->normal.getNum()));
	for (int i = 0; i < geom->normal.getNum(); ++i)
	    cornerNormals.push_back(geom->normal[i]);
    }
    sanitize_triangle_normals(cornerNormals, mesh.positions, cornerIndices);
    if (!canonicalize_corner_normal_mesh(mesh, cornerNormals))
	return 0;

    geometry.shaded = std::move(mesh);
    if (shape->hiddenLine.getValue() ||
	shape->drawMode.getValue() == BOBOL_LOD_DRAW_HIDDEN_LINE)
	(void)cad_mesh_append_hidden_line_edges(geometry);
    /* Legacy/evaluated CAD mesh records do not necessarily have PoP data,
     * but their complete vertex bounds are still conservative.  Authorize
     * the retained assembly to replace the whole occurrence with one
     * depth-tested point when its projected extent falls below the active
     * screen-error threshold.  This is the non-progressive escape path for
     * software rendering under frame pressure; selected occurrences are
     * promoted by SoCADAssembly and never remain collapsed. */
    geometry.subpixelProxyEligible = true;
    return 1;
}

std::string
cad_instance_key(const SoBRLDatabaseSource *source,
	const char *path, int ordinal)
{
    std::string key = source ?
	source_effective_instance_key(source).getString() : "";
    key.append("|");
    key.append(path ? path : "");
    key.append("#");
    char buf[64] = {0};
    snprintf(buf, sizeof(buf), "%d", ordinal);
    key.append(buf);
    return key;
}

SbMatrix
cad_instance_matrix(const SoBRLDatabaseSource *source,
		    const SbMatrix &localMatrix)
{
    SbMatrix matrix = localMatrix;
    if (source && source->drawMatrixValid.getValue())
	matrix.multRight(source->drawMatrix.getValue());
    canonicalize_affine_tail(matrix);
    return matrix;
}

SbMatrix
compact_mesh_asset_matrix(const SoBRLDatabaseSource *source,
	const BObolCompactInstanceEntry &entry)
{
    SbMatrix matrix = entry.sourceMeshRequest.meshAssetTransform;
    matrix.multRight(entry.placementTransform);
    return cad_instance_matrix(source, matrix);
}

struct cad_pending_part {
    Obol::PartId part;
    Obol::PartGeometryBuilder geometry;
};

struct cad_build_data {
    SoBRLDatabaseSource *source;
    std::map<std::string, Obol::PartId> partIdByKey;
    std::vector<cad_pending_part> parts;
    std::vector<Obol::InstanceUpdate> instances;
    std::vector<std::pair<Obol::InstanceId,
	SoBRLCadAssembly::InstanceSemantic>> semantics;
    std::vector<Obol::InstanceId> hiddenInstances;
    std::vector<Obol::InstanceId> selectedInstances;
    std::vector<Obol::InstanceId> unpickableInstances;
    int ordinal;
    int unsupported;
    int wireCount;
    int shadedCount;
};

static void
cad_add_part_if_needed(cad_build_data &data,
		       const std::string &partKey,
		       const Obol::PartGeometryBuilder &geometry,
		       Obol::PartId &partId)
{
    std::map<std::string, Obol::PartId>::iterator found =
	data.partIdByKey.find(partKey);
    if (found != data.partIdByKey.end()) {
	partId = found->second;
	return;
    }

    partId = Obol::CadIdBuilder::partId(partKey);
    data.partIdByKey[partKey] = partId;
    cad_pending_part update;
    update.part = partId;
    update.geometry = geometry;
    data.parts.push_back(update);
}

static SoBRLCadAssembly::InstanceSemantic
cad_vlist_semantic(const SoBRLVListShape *shape)
{
    SoBRLCadAssembly::InstanceSemantic semantic;
    if (!shape)
	return semantic;

    semantic.path = shape->sourcePath.getValue();
    semantic.sourceInstanceKey = shape->ownerSourceInstanceKey.getValue();
    semantic.sourceName = shape->sourceName.getValue();
    semantic.sourceType = shape->sourceType.getValue();
    semantic.sourceId = shape->sourceId.getValue();
    semantic.regionId = shape->regionId.getValue();
    semantic.airCode = shape->airCode.getValue();
    semantic.materialId = shape->materialId.getValue();
    semantic.los = shape->los.getValue();
    semantic.materialColorValid = shape->materialColorValid.getValue();
    semantic.materialColor = shape->materialColor.getValue();
    semantic.materialShader = shape->materialShader.getValue();
    semantic.editIntentId = shape->editIntentId.getValue();
    semantic.editIntentRole = shape->editIntentRole.getValue();
    semantic.primitiveKind = SoBRLPickDetail::LINE_SEGMENT;
    return semantic;
}

static SoBRLCadAssembly::InstanceSemantic
cad_mesh_semantic(const SoBRLMeshShape *shape)
{
    SoBRLCadAssembly::InstanceSemantic semantic;
    if (!shape)
	return semantic;

    semantic.path = shape->sourcePath.getValue();
    semantic.sourceInstanceKey = shape->ownerSourceInstanceKey.getValue();
    semantic.sourceName = shape->sourceName.getValue();
    semantic.sourceType = shape->sourceType.getValue();
    semantic.sourceId = shape->sourceId.getValue();
    semantic.regionId = shape->regionId.getValue();
    semantic.airCode = shape->airCode.getValue();
    semantic.materialId = shape->materialId.getValue();
    semantic.los = shape->los.getValue();
    semantic.materialColorValid = shape->materialColorValid.getValue();
    semantic.materialColor = shape->materialColor.getValue();
    semantic.materialShader = shape->materialShader.getValue();
    semantic.editIntentId = shape->editIntentId.getValue();
    semantic.editIntentRole = shape->editIntentRole.getValue();
    semantic.primitiveKind = SoBRLPickDetail::FACE;
    return semantic;
}

Obol::InstanceStyle
cad_source_style(const SoBRLDatabaseSource *source)
{
    Obol::InstanceStyle style;
    if (!source)
	return style;

    const SbColor materialColor =
	source->materialColorValid.getValue() ?
	source->materialColor.getValue() :
	(source->databaseMaterialColorValid.getValue() ?
	 source->databaseMaterialColor.getValue() :
	 source->color.getValue());

    style.hasColorOverride = true;
    style.useGeometryColor = !(source->selected.getValue() ||
	source->highlighted.getValue() || source->colorOverride.getValue());
    cad_shape_color(source->selected.getValue(),
		    source->selectedColor.getValue(),
		    source->highlighted.getValue(),
		    source->highlightedColor.getValue(),
		    FALSE, source->ghostedColor.getValue(),
		    source->colorOverride.getValue(), source->color.getValue(),
		    TRUE, materialColor, source->color.getValue(),
		    source->transparency.getValue(), style.color);
    style.lineWidth = source->lineWidth.getValue() > 0 ?
		      static_cast<float>(source->lineWidth.getValue()) : 1.0f;
    if (source->lineStyle.getValue() != 0)
	style.linePattern = 0xcf33u;
    return style;
}

const char *
cad_source_leaf_name(const SoBRLDatabaseSource *source)
{
    if (!source)
	return "";
    const char *path = source->path.getValue().getString();
    if (!path || !path[0])
	return "";
    const char *slash = strrchr(path, '/');
    return (slash && slash[1]) ? slash + 1 : path;
}

Obol::InstanceId
cad_source_parent_instance(const SoBRLDatabaseSource *source)
{
    if (!source)
	return Obol::CadIdBuilder::rootInstance();
    const char *key = source->parentInstanceKey.getValue().getString();
    if (!key || !key[0])
	return Obol::CadIdBuilder::rootInstance();
    return Obol::CadIdBuilder::instanceId(key);
}

uint8_t
cad_source_boolean_operation(const SoBRLDatabaseSource *source)
{
    if (!source)
	return 0;
    const int operation = source->booleanOperation.getValue();
    if (operation == SoBRLDatabaseSource::BOOLEAN_SUBTRACT)
	return 1;
    if (operation == SoBRLDatabaseSource::BOOLEAN_INTERSECT)
	return 2;
    return 0;
}

SoBRLCadAssembly::InstanceSemantic
cad_source_semantic(const SoBRLDatabaseSource *source,
		    SoBRLPickDetail::PrimitiveKind primitiveKind)
{
    SoBRLCadAssembly::InstanceSemantic semantic;
    if (!source)
	return semantic;

    semantic.path = source->path.getValue();
    semantic.sourceInstanceKey = source->instanceKey.getValue();
    semantic.sourceName = cad_source_leaf_name(source);
    semantic.sourceType =
	(primitiveKind == SoBRLPickDetail::FACE) ? "mesh-lod" : "proxy-lod";
    semantic.sourceId = source->sourceRevision.getValue();
    semantic.regionId = source->databaseRegionId.getValue();
    semantic.airCode = source->databaseAirCode.getValue();
    semantic.materialId = source->databaseMaterialId.getValue();
    semantic.los = source->databaseLos.getValue();
    semantic.materialColorValid =
	source->materialColorValid.getValue() ||
	source->databaseMaterialColorValid.getValue();
    semantic.materialColor =
	source->materialColorValid.getValue() ?
	source->materialColor.getValue() : source->databaseMaterialColor.getValue();
    semantic.materialShader = source->databaseMaterialShader.getValue();
    semantic.primitiveKind = primitiveKind;
    return semantic;
}

static void
cad_add_vlist_instance(cad_build_data &data,
		       SoBRLVListShape *shape,
		       const SbMatrix &localMatrix)
{
    if (!shape)
	return;
    Obol::PartGeometryBuilder geometry;
    if (!cad_vlist_part_geometry(shape, geometry)) {
	data.unsupported = 1;
	return;
    }

    std::string partKey;
    if (!cad_part_key_for_geometry("wire", geometry, partKey)) {
	data.unsupported = 1;
	return;
    }
    Obol::PartId partId;
    cad_add_part_if_needed(data, partKey, geometry, partId);

    const SbMatrix matrix = cad_instance_matrix(data.source, localMatrix);
    const std::string instanceKey =
	cad_instance_key(data.source, shape->sourcePath.getValue().getString(),
			 data.ordinal++);
    Obol::InstanceId instanceId =
	Obol::CadIdBuilder::instanceId(instanceKey);
    Obol::InstanceRecord record;
    record.part = partId;
    record.localToRoot = matrix;
    record.parent = cad_source_parent_instance(data.source);
    record.childName = shape->sourcePath.getValue().getString();
    record.occurrenceIndex = data.source->occurrenceIndex.getValue();
    record.boolOp = cad_source_boolean_operation(data.source);
    record.style = cad_vlist_style(shape);

    Obol::InstanceUpdate update;
    update.instance = instanceId;
    update.record = record;
    data.instances.push_back(update);
    if (!shape->visible.getValue())
	data.hiddenInstances.push_back(instanceId);
    if (shape->selected.getValue())
	data.selectedInstances.push_back(instanceId);
    if (!shape->selectable.getValue())
	data.unpickableInstances.push_back(instanceId);
    data.semantics.emplace_back(instanceId, cad_vlist_semantic(shape));
    data.wireCount++;
}

static void
cad_add_mesh_instance(cad_build_data &data,
		      SoBRLMeshShape *shape,
		      const SbMatrix &localMatrix)
{
    if (!shape)
	return;
    Obol::PartGeometryBuilder geometry;
    if (!cad_mesh_part_geometry(shape, geometry)) {
	data.unsupported = 1;
	return;
    }

    std::string partKey;
    if (!cad_part_key_for_geometry("mesh", geometry, partKey)) {
	data.unsupported = 1;
	return;
    }
    Obol::PartId partId;
    cad_add_part_if_needed(data, partKey, geometry, partId);

    const SbMatrix matrix = cad_instance_matrix(data.source, localMatrix);
    const std::string instanceKey =
	cad_instance_key(data.source, shape->sourcePath.getValue().getString(),
			 data.ordinal++);
    Obol::InstanceId instanceId =
	Obol::CadIdBuilder::instanceId(instanceKey);
    Obol::InstanceRecord record;
    record.part = partId;
    record.localToRoot = matrix;
    record.parent = cad_source_parent_instance(data.source);
    record.childName = shape->sourcePath.getValue().getString();
    record.occurrenceIndex = data.source->occurrenceIndex.getValue();
    record.boolOp = cad_source_boolean_operation(data.source);
    record.style = cad_mesh_style(shape);

    Obol::InstanceUpdate update;
    update.instance = instanceId;
    update.record = record;
    data.instances.push_back(update);
    if (!shape->visible.getValue())
	data.hiddenInstances.push_back(instanceId);
    if (shape->selected.getValue())
	data.selectedInstances.push_back(instanceId);
    if (!shape->selectable.getValue())
	data.unpickableInstances.push_back(instanceId);
    data.semantics.emplace_back(instanceId, cad_mesh_semantic(shape));
    data.shadedCount++;
}

static void
cad_collect_realized_node(cad_build_data &data,
			  SoNode *node,
			  const SbMatrix &matrix)
{
    if (!node || data.unsupported)
	return;

    if (node_is_source_placement_transform(node) ||
	node_is_auxiliary_vlist(node) || node_is_auxiliary_source(node))
	return;

    if (node->isOfType(SoBRLVListShape::getClassTypeId())) {
	cad_add_vlist_instance(data, static_cast<SoBRLVListShape *>(node),
			       matrix);
	return;
    }

    if (node->isOfType(SoBRLMeshShape::getClassTypeId())) {
	cad_add_mesh_instance(data, static_cast<SoBRLMeshShape *>(node),
			      matrix);
	return;
    }

    if (!node->isOfType(SoGroup::getClassTypeId()))
	return;

    SoGroup *group = static_cast<SoGroup *>(node);
    SbMatrix childMatrix = matrix;
    for (int i = 0; i < group->getNumChildren(); i++) {
	SoNode *child = group->getChild(i);
	if (!child)
	    continue;
	if (child->isOfType(SoMatrixTransform::getClassTypeId())) {
	    SoMatrixTransform *transform =
		static_cast<SoMatrixTransform *>(child);
	    childMatrix.multRight(transform->matrix.getValue());
	    continue;
	}
	cad_collect_realized_node(data, child, childMatrix);
    }
}

template <typename Geometry>
static const char *
compact_geometry_kind_impl(const Geometry &geometry)
{
    return geometry.shaded ? "mesh" : (geometry.points && !geometry.wire ? "point" : "wire");
}

static void
compact_index_count_entry(BObolCompactInstanceIndex &index,
	const BObolCompactInstanceEntry &entry, int contribution) noexcept
{
    index.shadedCount += entry.meshGeometry ? contribution : 0;
    index.wireCount += entry.wireGeometry || entry.pointGeometry ? contribution : 0;
    const bool progressive =
	bobol_compact_geometry_is_resident_progressive(entry.geometry);
    const auto count = [contribution](size_t &value, bool present) {
	if (present) {
	    if (contribution > 0)
		++value;
	    else
		--value;
	}
    };
    count(index.viewDependentCsgGeometryCount, entry.viewDependentCsgGeometry);
    count(index.sourceMeshRequestCount, entry.sourceMeshRequestValid);
    count(index.residentProgressiveGeometryCount, progressive);
    count(index.displayLodTargetCount, entry.sourceMeshRequestValid || progressive);
    count(index.overviewCount, BU_STR_EQUAL(
	entry.shapeSummary.recordRole.getString(), "lod-overview"));
}

static void compact_index_bounds_add(BObolCompactInstanceIndex &index,
	BObolCompactInstanceEntry &entry);
static void compact_append_prepared(BObolCompactInstanceIndex &index,
	BObolCompactInstanceEntry &&entry, Obol::InstanceUpdate &&update,
	bool publishLookups);

SoBRLCadAssembly::InstanceSemantic
compact_semantic_from_summary(const BObolRealizedShapeSummary &summary)
{
    SoBRLCadAssembly::InstanceSemantic semantic;
    semantic.path = summary.path;
    semantic.sourceName = summary.sourceName;
    semantic.sourceType = summary.sourceType;
    semantic.sourceId = summary.sourceId;
    semantic.regionId = summary.regionId;
    semantic.airCode = summary.airCode;
    semantic.materialId = summary.materialId;
    semantic.los = summary.los;
    semantic.materialColorValid = summary.materialColorValid;
    semantic.materialColor = summary.materialColor;
    semantic.materialShader = summary.materialShader;
    semantic.editIntentId = summary.editIntentId;
    semantic.editIntentRole = summary.editIntentRole;
    const char *geometryKind = summary.geometryKind.getString();
    if (geometryKind && strstr(geometryKind, "point"))
	semantic.primitiveKind = SoBRLPickDetail::POINT;
    else
	semantic.primitiveKind = summary.shapeKind ==
	    BObolRealizedShapeSummary::SHAPE_MESH ? SoBRLPickDetail::FACE :
	    SoBRLPickDetail::LINE_SEGMENT;
    return semantic;
}

void
compact_add_occurrence(SoBRLDatabaseSource *source,
	BObolCompactInstanceIndex &index,
	const compact_occurrence_build &input,
	int &ordinal,
	int &unsupported,
	const BObolCompactOccurrenceRegistryState *presentation)
{
    const std::shared_ptr<const Obol::PartGeometry> &geometry =
	input.occurrence.geometry;
    if (!source || !geometry) {
	unsupported = 1;
	return;
    }

    const char *path = input.occurrence.summary.path.getString();
    if (!path || !path[0])
	path = source->path.getValue().getString();
    const bool overview = BU_STR_EQUAL(
	input.occurrence.summary.recordRole.getString(), "lod-overview");
    CompactPartPublication part(index, geometry, overview ? path : nullptr);
    if (!part.valid()) {
	unsupported = 1;
	return;
    }
    const Obol::PartId partId = part.part();

    SbMatrix geometryToSource = input.occurrence.geometryTransform;
    geometryToSource.multRight(input.occurrence.localTransform);
    const SbMatrix matrix = cad_instance_matrix(source, geometryToSource);
    const std::string instanceKey = cad_instance_key(source, path, ordinal);
    const Obol::InstanceId instanceId =
	Obol::CadIdBuilder::instanceId(instanceKey);

    BObolCompactInstanceEntry entry;
    entry.instance = instanceId;
    entry.part = partId;
    entry.geometry = geometry;
    entry.wireGeometry = geometry->wire ? TRUE : FALSE;
    entry.pointGeometry = geometry->points ? TRUE : FALSE;
    /* These flags describe resident draw channels, not source semantics.  In
     * particular, a source-backed progressive mesh begins with a wire AABB
     * and must select a wire draw path until a shaded payload is available. */
    entry.meshGeometry = geometry->shaded ? TRUE : FALSE;
    entry.viewDependentCsgGeometry =
	input.occurrence.viewDependentCsgGeometry;
    entry.lodBacked = input.occurrence.lodBacked;
    entry.sourceMeshRequestValid = input.occurrence.sourceMeshRequestValid;
    if (entry.sourceMeshRequestValid) {
	entry.sourceMeshRequest = input.occurrence.sourceMeshRequest;
    }
    entry.localToSource = matrix;
    entry.geometryTransform = input.occurrence.geometryTransform;
    entry.placementTransform = input.occurrence.localTransform;
    entry.localTransform = geometryToSource;
    entry.semantic = input.semantic;
    if (entry.semantic.path.getLength() == 0)
	entry.semantic.path = path;
    entry.instanceKey = instanceKey.c_str();
    entry.semantic.sourceInstanceKey = instanceKey.c_str();
    entry.authoredVisible = input.occurrence.summary.visible;
    entry.visible = entry.authoredVisible;
    entry.selectable = input.occurrence.summary.selectable;
    entry.selected = input.occurrence.summary.selected;
    entry.authoredHighlighted = input.occurrence.summary.highlighted;
    entry.highlighted = compact_effective_highlight(entry);
    entry.shapeSummary = input.occurrence.summary;
    entry.occurrenceIndex = input.occurrence.occurrenceIndex;
    entry.booleanOperation = input.occurrence.booleanOperation;
    compact_sync_entry_from_source(entry, source);
    if (input.stylesValid) {
	entry.normalStyle = input.normalStyle;
	entry.selectedStyle = input.selectedStyle;
	entry.highlightedStyle = input.highlightedStyle;
    }
    if (input.dashed ||
	entry.booleanOperation == SoBRLDatabaseSource::BOOLEAN_SUBTRACT) {
	constexpr uint16_t subtractLinePattern = 0xcf33u;
	entry.normalStyle.linePattern = subtractLinePattern;
	entry.selectedStyle.linePattern = subtractLinePattern;
	entry.highlightedStyle.linePattern = subtractLinePattern;
    }
    entry.style = compact_effective_style(entry);
    if (presentation)
	compact_prepare_occurrence_presentation(entry, *presentation);
    compact_sync_shape_summary(entry);

    Obol::InstanceRecord record;
    record.part = partId;
    record.localToRoot = matrix;
    record.parent = cad_source_parent_instance(source);
    record.childName = path;
    record.occurrenceIndex = entry.occurrenceIndex;
    record.boolOp = entry.booleanOperation ==
	SoBRLDatabaseSource::BOOLEAN_SUBTRACT ? 1 :
	(entry.booleanOperation == SoBRLDatabaseSource::BOOLEAN_INTERSECT ? 2 : 0);
    /* PartGeometry::structuralProxy keeps an overview wire-visible in shaded
     * mode.  InstanceRecord::lodStructuralProxy has the narrower meaning
     * "unresolved LoD leaf" and must not make the aggregate overview enter
     * leaf-repair or convergence accounting. */
    record.lodStructuralProxy = geometry->structuralProxy && entry.lodBacked;
    record.style = entry.style;

    Obol::InstanceUpdate update;
    update.instance = instanceId;
    update.record = record;
    compact_append_prepared(index, std::move(entry), std::move(update),
	presentation != nullptr);
    part.commit();
    ++ordinal;
}

static void
compact_index_bounds_add(BObolCompactInstanceIndex &index,
	BObolCompactInstanceEntry &entry)
{
    entry.sourceBounds = database_source_transform_bounds(
	compact_part_geometry_bounds(entry.geometry), entry.localTransform);
    if (entry.sourceBounds.isEmpty())
	return;

    index.sourceBounds.extendBy(entry.sourceBounds);
}

bool
compact_bounds_removal_requires_rebuild(const SbBox3f &aggregate, const SbBox3f &entry)
{
    if (entry.isEmpty() || aggregate.isEmpty())
	return false;
    for (int axis = 0; axis < 3; ++axis)
	if (entry.getMin()[axis] <= aggregate.getMin()[axis] ||
	    entry.getMax()[axis] >= aggregate.getMax()[axis])
	    return true;
    return false;
}

static void
compact_index_bounds_remove(BObolCompactInstanceIndex &index,
	BObolCompactInstanceEntry &entry)
{
    index.sourceBoundsDirty = index.sourceBoundsDirty ||
	compact_bounds_removal_requires_rebuild(index.sourceBounds, entry.sourceBounds);
    entry.sourceBounds.makeEmpty();
}

SbBool
compact_index_source_bounds(BObolCompactInstanceIndex &index,
	SbBox3f &bounds)
{
    if (index.sourceBoundsDirty) {
	index.sourceBounds.makeEmpty();
	for (const BObolCompactInstanceEntry &entry : index.entries)
	    if (!entry.sourceBounds.isEmpty())
		index.sourceBounds.extendBy(entry.sourceBounds);
	index.sourceBoundsDirty = false;
    }

    bounds = index.sourceBounds;
    if (bounds.isEmpty())
	return FALSE;
    return TRUE;
}

static void
compact_rebuild_entry_index(BObolCompactInstanceIndex &index)
{
    index.entryIndex.clear();
    index.entryIndex.reserve(index.entries.size());
    index.entryIndexByKey.clear();
    index.entryIndexByKey.reserve(index.entries.size());
    index.entryIndexByPath.clear();
    index.entryIndexByPath.reserve(index.entries.size());
    index.entryIndexByOrderedPath.clear();

    index.entryIndicesByLeaf.clear();
    index.entryIndicesByLeaf.reserve(index.entries.size());
    index.entryIndicesBySourceName.clear();
    index.entryIndicesBySourceName.reserve(index.entries.size());
    index.partReferenceCounts.clear();
    index.partReferenceCounts.reserve(index.parts.size());
    index.sourceBounds.makeEmpty();
    index.sourceBoundsDirty = false;
    for (size_t i = 0; i < index.entries.size(); i++) {
	index.entryIndex[index.entries[i].instance] = i;
	const SbString occurrenceKey =
	    compact_instance_identity(index.entries[i]);
	if (occurrenceKey.getLength() > 0)
	    index.entryIndexByKey[occurrenceKey.getString()] = i;
	const char *path = database_source_skip_leading_slash(
	    index.entries[i].semantic.path.getString());
	if (path && path[0]) {
	    index.entryIndexByPath[path] = i;
	    index.entryIndexByOrderedPath[path] = i;
	}
	const std::string leaf = database_source_leaf_component(
	    index.entries[i].semantic.path);
	if (!leaf.empty())
	    index.entryIndicesByLeaf[leaf].push_back(i);
	const char *sourceName = index.entries[i].semantic.sourceName.getString();
	if (sourceName && sourceName[0])
	    index.entryIndicesBySourceName[sourceName].push_back(i);
	index.partReferenceCounts[index.entries[i].part]++;
	compact_index_bounds_add(index, index.entries[i]);
    }
}

static bool
compact_replaces_overview_baseline(
    const BObolRealizedShapeSummary &previous,
    const BObolRealizedShapeSummary &replacement)
{
    return BU_STR_EQUAL(previous.recordRole.getString(), "lod-overview") &&
	!BU_STR_EQUAL(replacement.recordRole.getString(), "lod-overview");
}

static void
compact_apply_occurrence_baseline(BObolCompactInstanceEntry &entry,
    const BObolRealizedShapeSummary &summary)
{
    entry.authoredVisible = summary.visible;
    entry.visible = compact_effective_authored_visibility(entry);
    entry.selectable = summary.selectable;
    entry.selected = summary.selected;
    entry.authoredHighlighted = summary.highlighted;
    entry.highlighted = compact_effective_highlight(entry);
}

void
compact_prepare_installation(const BObolCompactInstanceIndex *current,
    BObolCompactInstanceIndex &next,
    const BObolCompactOccurrenceRegistryState &presentation)
{
    std::unordered_map<Obol::InstanceId,
	const BObolCompactInstanceEntry *, std::hash<Obol::InstanceId>> old;
    std::unordered_map<std::string, const BObolCompactInstanceEntry *>
	oldByPath;
    if (current) {
	old.reserve(current->entries.size());
	for (const BObolCompactInstanceEntry &entry : current->entries) {
	    auto oldInserted = old.emplace(entry.instance, &entry);
	    if (!oldInserted.second)
		oldInserted.first->second = NULL;
	    std::string path = database_source_skip_leading_slash(
		entry.semantic.path.getString());
	    if (!path.empty()) {
		auto inserted = oldByPath.emplace(path, &entry);
		if (!inserted.second)
		    inserted.first->second = NULL;
	    }
	}
    }

    std::unordered_set<Obol::InstanceId, std::hash<Obol::InstanceId>>
	assignedInstances;
    assignedInstances.reserve(next.entries.size());
    for (size_t i = 0; i < next.entries.size(); i++) {
	BObolCompactInstanceEntry &entry = next.entries[i];
	auto found = old.find(entry.instance);
	const BObolCompactInstanceEntry *previousEntry =
	    found != old.end() ? found->second : NULL;
	if (!previousEntry) {
	    std::string path = database_source_skip_leading_slash(
		entry.semantic.path.getString());
	    const auto pathIt = oldByPath.find(path);
	    if (pathIt != oldByPath.end())
		previousEntry = pathIt->second;
	}
	if (previousEntry) {
	    const BObolCompactInstanceEntry &previous = *previousEntry;
	    const bool replacesOverview =
		compact_replaces_overview_baseline(previous.shapeSummary,
		    entry.shapeSummary);
	    /* A source name or list position is not an occurrence identity:
	     * multiple CAD paths routinely share both geometry and leaf names,
	     * and a progressive current index may contain only one of them.
	     * Transfer a retained handle only for an exact instance/path match,
	     * and never assign one handle to two authoritative entries. */
	    if (entry.instance != previous.instance &&
		assignedInstances.find(previous.instance) ==
		    assignedInstances.end()) {
		entry.instance = previous.instance;
		entry.instanceKey = previous.instanceKey;
		entry.semantic.sourceInstanceKey = previous.instanceKey;
		if (i < next.instances.size()) {
		    next.instances[i].instance = previous.instance;
		}
	    }
	    if (!replacesOverview) {
		entry.authoredVisible = previous.authoredVisible;
		entry.selectable = previous.selectable;
		entry.selected = previous.selected;
		entry.authoredHighlighted = previous.authoredHighlighted;
	    }
	    entry.presentationVisibleValid = previous.presentationVisibleValid;
	    entry.presentationVisible = previous.presentationVisible;
	    entry.presentationHighlightedValid =
		previous.presentationHighlightedValid;
	    entry.presentationHighlighted = previous.presentationHighlighted;
	    entry.presentationTransparencyValid =
		previous.presentationTransparencyValid;
	    entry.presentationTransparency = previous.presentationTransparency;
	    if (replacesOverview)
		compact_apply_occurrence_baseline(entry, entry.shapeSummary);
	    else {
		entry.visible = previous.visible;
		entry.highlighted = previous.highlighted;
	    }
	    entry.geometryRevision = previous.geometryRevision;
	    if (entry.part != previous.part ||
		entry.lodBacked != previous.lodBacked)
		entry.geometryRevision = compact_next_revision(
		    entry.geometryRevision);
	    entry.placementRevision = previous.placementRevision;
	    if (!entry.localToSource.equals(previous.localToSource,
		    0.000001f))
		entry.placementRevision = compact_next_revision(
		    entry.placementRevision);
	    entry.visibilityRevision = previous.visibilityRevision;
	    entry.selectionRevision = previous.selectionRevision;
	    entry.appearanceRevision = previous.appearanceRevision;
	    entry.semanticRevision = previous.semanticRevision;
	    if (!compact_semantic_equal(entry.semantic, previous.semantic))
		compact_note_semantic_change(entry);
	    if (replacesOverview &&
		(entry.visible != previous.visible ||
		 entry.selectable != previous.selectable))
		entry.visibilityRevision = compact_next_revision(
		    entry.visibilityRevision);
	    if (replacesOverview &&
		(entry.selected != previous.selected ||
		 entry.highlighted != previous.highlighted))
		entry.selectionRevision = compact_next_revision(
		    entry.selectionRevision);
	}
	assignedInstances.insert(entry.instance);
	entry.style = compact_effective_style(entry);
	if (previousEntry && !compact_appearance_equal(entry, *previousEntry))
	    entry.appearanceRevision = compact_next_revision(
		entry.appearanceRevision);
	if (i < next.instances.size())
	{
	    next.instances[i].record.style = entry.style;
	    next.instances[i].record.lodStructuralProxy =
		entry.geometry && entry.geometry->structuralProxy &&
		entry.lodBacked;
	}
	compact_sync_shape_summary(entry);
    }
    compact_rebuild_entry_index(next);
    compact_prepare_registry_presentation(next, presentation);
}

int
SoBRLDatabaseSource::setCompactOccurrence(
    const BObolCompactOccurrence &occurrence)
{
    if (!occurrence.geometry)
	return 0;

    BObolPerformanceTimer timer(BOBOL_PERF_CAD_COMPACT_US);
    if (timer.active())
	bobol_performance_counter_add(BOBOL_PERF_CAD_COMPACT_ATTEMPTS, 1);

    auto next = std::make_unique<BObolCompactInstanceIndex>();
    compact_occurrence_build input;
    input.occurrence = occurrence;
    input.semantic = compact_semantic_from_summary(occurrence.summary);
    int ordinal = 0;
    int unsupported = 0;
    compact_add_occurrence(this, *next, input, ordinal, unsupported);
    if (unsupported || next->entries.empty())
	return 0;

    this->installCompactInstanceIndex(std::move(next), FALSE,
	this->d->compactHandleSourceId);
    remove_non_auxiliary_children(this);
    this->markCompiledAssemblyDirty();

    bobol_performance_counter_add(BOBOL_PERF_CAD_COMPACT_SOURCES, 1);
    bobol_performance_counter_add(BOBOL_PERF_CAD_COMPACT_INSTANCES,
	static_cast<uint64_t>(this->d->compactIndex->entries.size()));
    return static_cast<int>(this->d->compactIndex->entries.size());
}

int
SoBRLDatabaseSource::setCompactOccurrenceRegistry(
    const std::vector<BObolCompactOccurrence> &occurrences)
{
    if (occurrences.empty())
	return 0;

    BObolPerformanceTimer timer(BOBOL_PERF_CAD_COMPACT_US);
    if (timer.active())
	bobol_performance_counter_add(BOBOL_PERF_CAD_COMPACT_ATTEMPTS, 1);

    auto next = std::make_unique<BObolCompactInstanceIndex>();
    int ordinal = 0;
    int unsupported = 0;
    for (const BObolCompactOccurrence &occurrence : occurrences) {
	if (!occurrence.geometry) {
	    unsupported = 1;
	    break;
	}
	compact_occurrence_build input;
	input.occurrence = occurrence;
	input.semantic = compact_semantic_from_summary(occurrence.summary);
	compact_add_occurrence(this, *next, input, ordinal, unsupported);
	if (unsupported)
	    break;
    }
    if (unsupported || next->entries.size() != occurrences.size())
	return 0;

    this->installCompactInstanceIndex(std::move(next), TRUE,
	this->d->compactHandleSourceId);
    remove_non_auxiliary_children(this);
    this->markCompiledAssemblyDirty();

    bobol_performance_counter_add(BOBOL_PERF_CAD_COMPACT_SOURCES, 1);
    bobol_performance_counter_add(BOBOL_PERF_CAD_COMPACT_INSTANCES,
	static_cast<uint64_t>(this->d->compactIndex->entries.size()));
    return this->d->compactIndex->entries.size() >
	static_cast<size_t>(INT_MAX) ? INT_MAX :
	static_cast<int>(this->d->compactIndex->entries.size());
}

/* The deque append is the last allocating operation. All parallel arrays,
 * lookup slots, memberships, counters and bounds then commit without failure.
 * Detached full-source construction defers lookups to its installation pass. */
static void
compact_append_prepared(BObolCompactInstanceIndex &index,
	BObolCompactInstanceEntry &&entry, Obol::InstanceUpdate &&update,
	bool publishLookups)
{
    static_assert(std::is_nothrow_move_constructible<
	BObolCompactInstanceEntry>::value, "compact commit must not allocate");
    static_assert(std::is_nothrow_move_constructible<
	Obol::InstanceUpdate>::value, "instance commit must not allocate");
    compact_prepare_push(index.instances);
    if (!entry.visible)
	compact_prepare_push(index.hiddenInstances);
    if (entry.selected)
	compact_prepare_push(index.selectedInstances);
    if (!entry.selectable)
	compact_prepare_push(index.unpickableInstances);

    const size_t entryIndex = index.entries.size();
    const std::string key = publishLookups ?
	compact_instance_identity(entry).getString() : "";
    const char *path = publishLookups ? database_source_skip_leading_slash(
	entry.semantic.path.getString()) : "";
    const std::string leaf = publishLookups ?
	database_source_leaf_component(entry.semantic.path) : "";
    const char *name = publishLookups ? entry.semantic.sourceName.getString() : "";
    CompactPublicationSlot idSlot(index.entryIndex, entry.instance, publishLookups);
    CompactPublicationSlot keySlot(index.entryIndexByKey, key, !key.empty());
    CompactPublicationSlot pathSlot(index.entryIndexByPath, std::string(path), path[0]);
    CompactPublicationSlot orderedSlot(index.entryIndexByOrderedPath,
	std::string(path), path[0]);
    CompactPublicationSlot leafSlot(index.entryIndicesByLeaf, leaf, !leaf.empty());
    CompactPublicationSlot nameSlot(index.entryIndicesBySourceName,
	std::string(name), name[0]);
    CompactPublicationSlot partSlot(index.partReferenceCounts, entry.part,
	publishLookups);
    if (!leaf.empty())
	compact_prepare_push(leafSlot.value());
    if (name[0])
	compact_prepare_push(nameSlot.value());

    const bool hasPath = path[0];
    const bool hasName = name[0];
    index.entries.push_back(std::move(entry));
    const BObolCompactInstanceEntry &published = index.entries.back();
    index.instances.push_back(std::move(update));
    if (!published.visible)
	index.hiddenInstances.push_back(published.instance);
    if (published.selected)
	index.selectedInstances.push_back(published.instance);
    if (!published.selectable)
	index.unpickableInstances.push_back(published.instance);
    if (publishLookups) {
	idSlot.value() = entryIndex;
	idSlot.commit();
	++partSlot.value();
	partSlot.commit();
	compact_index_bounds_add(index, index.entries.back());
    }
    if (!key.empty()) {
	keySlot.value() = entryIndex;
	keySlot.commit();
    }
    if (hasPath) {
	pathSlot.value() = entryIndex;
	pathSlot.commit();
	orderedSlot.value() = entryIndex;
	orderedSlot.commit();
    }
    if (!leaf.empty()) {
	leafSlot.value().push_back(entryIndex);
	leafSlot.commit();
    }
    if (hasName) {
	nameSlot.value().push_back(entryIndex);
	nameSlot.commit();
    }
    compact_index_count_entry(index, published, 1);
}

/* Drawing-data tier of a compact occurrence: a coarse proxy box is superseded by
 * a tighter proxy which is superseded by realized geometry.  Progressive
 * streaming upgrades a leaf's occurrence in place when a higher tier arrives. */
static int
compact_geometry_tier(const char *geometryKind)
{
    if (!geometryKind || !geometryKind[0])
	return 2;
    if (BU_STR_EQUAL(geometryKind, "aabb") ||
	BU_STR_EQUAL(geometryKind, "overview-aabb"))
	return 0;
    if (BU_STR_EQUAL(geometryKind, "obb"))
	return 1;
    return 2;
}

static void
compact_set_instance_membership(std::vector<Obol::InstanceId> &instances,
	const Obol::InstanceId &instance, bool member)
{
    const std::vector<Obol::InstanceId>::iterator found =
	std::find(instances.begin(), instances.end(), instance);
    if (member) {
	if (found == instances.end())
	    instances.push_back(instance);
	return;
    }
    if (found != instances.end())
	instances.erase(found);
}

/* The caller prepares the entry, part and reference-count slot first. Keep
 * the stable deque address while publishing all derived channels together. */
void
compact_commit_entry_geometry(BObolCompactInstanceIndex &index, size_t position,
    BObolCompactInstanceEntry &&entry) noexcept
{
    static_assert(std::is_nothrow_move_constructible<BObolCompactInstanceEntry>::value,
	"compact replacement must not allocate");
    BObolCompactInstanceEntry &previous = index.entries[position];
    compact_index_bounds_remove(index, previous);
    --index.partReferenceCounts.find(previous.part)->second;
    compact_index_count_entry(index, previous, -1);
    previous.~BObolCompactInstanceEntry();
    new (&previous) BObolCompactInstanceEntry(std::move(entry));
    ++index.partReferenceCounts.find(previous.part)->second;
    compact_index_count_entry(index, previous, 1);
    compact_index_bounds_add(index, previous);
    Obol::InstanceUpdate &update = index.instances[position];
    update.record.part = previous.part;
    update.record.localToRoot = previous.localToSource;
    update.record.lodStructuralProxy = previous.geometry->structuralProxy && previous.lodBacked;
    update.record.style = previous.style;
}

/* Replace one leaf occurrence's drawing data in place: swap its part geometry,
 * transform, flags, and summary for the incoming higher-tier occurrence while
 * preserving the entry's instance identity, semantic key, and leaf runtime
 * state.  An overview-to-leaf transition adopts the leaf's authored baseline.
 * instances[i] runs parallel to entries[i] (both are appended together by
 * compact_add_occurrence and never reordered), so the instance record is
 * updated at the same index. */
static bool
compact_index_replace_entry_geometry(SoBRLDatabaseSource *source,
	BObolCompactInstanceIndex &index, size_t entryIdx,
	const BObolCompactOccurrence &occurrence,
	const BObolCompactOccurrenceRegistryState &presentation)
{
    const std::shared_ptr<const Obol::PartGeometry> &geometry =
	occurrence.geometry;
    if (!source || !geometry || entryIdx >= index.entries.size() ||
	entryIdx >= index.instances.size())
	return false;

    BObolCompactInstanceEntry &previous = index.entries[entryIdx];
    BObolCompactInstanceEntry entry = previous;
    const bool evolvingOverview =
	BU_STR_EQUAL(entry.shapeSummary.recordRole.getString(),
	    "lod-overview") &&
	BU_STR_EQUAL(occurrence.summary.recordRole.getString(),
	    "lod-overview");
    const bool replacesOverview = compact_replaces_overview_baseline(
	entry.shapeSummary, occurrence.summary);

    CompactPartPublication part(index, geometry, nullptr,
	evolvingOverview ? &previous : nullptr);
    if (!part.valid())
	return false;
    const Obol::PartId newPartId = part.part();

    SbMatrix geometryToSource = occurrence.geometryTransform;
    geometryToSource.multRight(occurrence.localTransform);
    const SbMatrix matrix = cad_instance_matrix(source, geometryToSource);

    entry.part = newPartId;
    entry.geometry = geometry;
    entry.wireGeometry = geometry->wire ? TRUE : FALSE;
    entry.pointGeometry = geometry->points ? TRUE : FALSE;
    entry.meshGeometry = geometry->shaded ? TRUE : FALSE;
    entry.viewDependentCsgGeometry = occurrence.viewDependentCsgGeometry;
    entry.lodBacked = occurrence.lodBacked;
    entry.sourceMeshRequestValid = occurrence.sourceMeshRequestValid;
    if (entry.sourceMeshRequestValid)
	entry.sourceMeshRequest = occurrence.sourceMeshRequest;
    else
	entry.sourceMeshRequest.clear();
    /* A stable overview part can change from normalized to source-local
     * coordinates. Its shared-part update does not publish instance placement;
     * advance that independent revision when the replacement changes it. */
    if (entry.localToSource != matrix)
	entry.placementRevision = compact_next_revision(entry.placementRevision);
    entry.localToSource = matrix;
    entry.geometryTransform = occurrence.geometryTransform;
    entry.placementTransform = occurrence.localTransform;
    entry.localTransform = geometryToSource;
    /* Keep the entry's path/sourceName/instanceKey (leaf identity) untouched;
     * only the drawing-data descriptors change. */
    entry.shapeSummary.shapeKind = occurrence.summary.shapeKind;
    entry.shapeSummary.geometryKind = occurrence.summary.geometryKind;
    entry.shapeSummary.recordRole = occurrence.summary.recordRole;
    entry.shapeSummary.sourceType = occurrence.summary.sourceType;
    if (replacesOverview) {
	/* A whole-target overview is intentionally not selectable.  When the
	 * draw root is itself a leaf, its authoritative occurrence has the same
	 * path and upgrades that overview in place.  Presentation overlays still
	 * belong to the path, but the replacement's authored interaction state is
	 * the new baseline; inheriting the overview baseline makes a fully drawn
	 * primitive visible yet impossible to select. */
	compact_apply_occurrence_baseline(entry, occurrence.summary);
	compact_prepare_occurrence_presentation(entry, presentation);
	entry.visibilityRevision = previous.visibilityRevision;
	entry.selectionRevision = previous.selectionRevision;
	if (entry.visible != previous.visible ||
	    entry.selectable != previous.selectable)
	    entry.visibilityRevision = compact_next_revision(
		entry.visibilityRevision);
	if (entry.selected != previous.selected ||
	    entry.highlighted != previous.highlighted)
	    entry.selectionRevision = compact_next_revision(
		entry.selectionRevision);
    }
    entry.style = compact_effective_style(entry);
    compact_sync_shape_summary(entry);
    /*
     * This revision is the sparse publication contract between the compact
     * occurrence registry and its retained SoCADAssembly presentation.
     * Without advancing it, the changed-entry journal is correctly delivered
     * but compactViewLodAssembly filters the entry as already presented:
     * metadata then reports the richer part while the renderer continues to
     * own the old structural box indefinitely.
     */
    entry.geometryRevision =
	compact_next_revision(entry.geometryRevision);

    CompactPublicationSlot newReference(index.partReferenceCounts, newPartId);
    if (!entry.visible && previous.visible)
	compact_prepare_push(index.hiddenInstances);
    if (!entry.selectable && previous.selectable)
	compact_prepare_push(index.unpickableInstances);
    if (entry.selected && !previous.selected)
	compact_prepare_push(index.selectedInstances);

    /* All preparation succeeded; the remaining publication cannot allocate. */
    part.commit();
    compact_commit_entry_geometry(index, entryIdx, std::move(entry));
    newReference.commit();
    if (replacesOverview) {
	compact_set_instance_membership(index.hiddenInstances, previous.instance,
	    !previous.visible);
	compact_set_instance_membership(index.unpickableInstances, previous.instance,
	    !previous.selectable);
	compact_set_instance_membership(index.selectedInstances, previous.instance,
	    previous.selected);
    }
    return true;
}

/* Enrich an already-published proxy with its source-backed PoP contract
 * without replacing the drawable proxy.  Cold coverage intentionally
 * publishes one shared unit box plus a per-occurrence normalization matrix.
 * The later authoritative tree walk may carry an independently allocated
 * exact AABB.  Replacing the shared box merely because the source request has
 * arrived defeats instancing, and (before proxy and asset transforms were
 * separated) also risked applying box normalization to the mesh asset.
 *
 * Geometry tier changes still go through
 * compact_index_replace_entry_geometry. */
static bool
compact_index_merge_source_contract(BObolCompactInstanceIndex &index,
    size_t entryIdx, const BObolCompactOccurrence &occurrence)
{
    if (entryIdx >= index.entries.size())
	return false;

    BObolCompactInstanceEntry &previous = index.entries[entryIdx];
    BObolCompactInstanceEntry entry = previous;
    bool changed = false;
    if (occurrence.viewDependentCsgGeometry &&
	!entry.viewDependentCsgGeometry) {
	entry.viewDependentCsgGeometry = TRUE;
	changed = true;
    }
    if (occurrence.lodBacked && !entry.lodBacked) {
	entry.lodBacked = TRUE;
	changed = true;
    }
    if (occurrence.sourceMeshRequestValid) {
	if (!entry.sourceMeshRequestValid) {
	    entry.sourceMeshRequestValid = TRUE;
	}
	entry.sourceMeshRequest = occurrence.sourceMeshRequest;
	changed = true;
    }
    if (!changed)
	return false;
    /* The request can change projected mesh bounds even when the displayed
     * part and its placement stay the same. Invalidate LoD planning. */
    entry.geometryRevision = compact_next_revision(entry.geometryRevision);
    entry.shapeSummary.shapeKind = occurrence.summary.shapeKind;
    entry.shapeSummary.sourceType = occurrence.summary.sourceType;
    entry.shapeSummary.sourceId = occurrence.summary.sourceId;
    compact_sync_shape_summary(entry);
    compact_index_count_entry(index, previous, -1);
    previous.~BObolCompactInstanceEntry();
    new (&previous) BObolCompactInstanceEntry(std::move(entry));
    compact_index_count_entry(index, previous, 1);
    /* Publish a changed unresolved-LoD role even when the box is shared. */
    if (entryIdx < index.instances.size())
	index.instances[entryIdx].record.lodStructuralProxy =
	    previous.geometry && previous.geometry->structuralProxy &&
	    previous.lodBacked;
    return true;
}

static bool
compact_complete_stream_leaf_frontier(
    const BObolCompactInstanceIndex &index, size_t expectedLeafCount)
{
    /* The expected population excludes the temporary overview.  The compact
     * index maintains the role count at each append/replacement commit, so
     * this producer/owner handoff remains constant-time for large streams. */
    if (!expectedLeafCount || !index.overviewCount ||
	index.overviewCount > index.entries.size())
	return false;
    return index.entries.size() - index.overviewCount >= expectedLeafCount;
}

int
SoBRLDatabaseSource::mergeCompactOccurrences(
    const std::vector<BObolCompactOccurrence> &occurrences,
    SbBool authoritativeGeometry)
{
    return this->mergeCompactOccurrences(occurrences, authoritativeGeometry,
	nullptr, nullptr, nullptr, 0);
}

int
SoBRLDatabaseSource::mergeCompactOccurrences(
    const std::vector<BObolCompactOccurrence> &occurrences,
    SbBool authoritativeGeometry,
    PublicationCommit committed,
    void *context,
    SbBool *batchCompleted,
    size_t reserveCapacity)
{
    if (batchCompleted)
	*batchCompleted = FALSE;
    if (occurrences.empty())
	return 0;

    if (reserveCapacity &&
	this->reserveCompactStreamCapacity(reserveCapacity) < 0)
	return -1;
    if (!this->d->compactIndex) {
	this->d->compactIndex = new BObolCompactInstanceIndex;
	this->d->compactIndexActive = TRUE;
	this->d->compactOccurrenceRegistry = TRUE;
    }
    BObolCompactInstanceIndex &index = *this->d->compactIndex;

    const size_t firstNew = index.entries.size();
    int ordinal = static_cast<int>(index.entries.size());
    int changed = 0;
    bool mergedSourceContract = false;
    bool overviewArrived = false;
    std::vector<size_t> changedEntries;
    changedEntries.reserve(occurrences.size());
    std::vector<size_t> presentationEntries;
    presentationEntries.reserve(occurrences.size());
    const bool denyPartialMerge = occurrences.size() > 1 &&
	bobol_transaction_fault_requested(
	    BObolTransactionFaultPoint::SOURCE_STREAM_PARTIAL_MERGE_AFTER_COMPLETION);
    const auto publish = [&]() {
	if (!changed)
	    return;
	if (overviewArrived && this->d->compactOverviewState ==
		BObolCompactOccurrenceRegistryState::OverviewState::Absent)
	    this->d->compactOverviewState =
		BObolCompactOccurrenceRegistryState::OverviewState::Visible;
	if (this->d->compactOverviewState ==
		BObolCompactOccurrenceRegistryState::OverviewState::Visible &&
	    this->d->compactExpectedInstanceCountCertified &&
	    compact_complete_stream_leaf_frontier(index,
		this->d->compactExpectedInstanceCount))
	    this->d->compactOverviewState =
		BObolCompactOccurrenceRegistryState::OverviewState::RetirementPending;
	this->d->compactOccurrenceRegistry = TRUE;
	if (!presentationEntries.empty()) {
	    this->markCompiledAssemblyDirty();
	    this->markCadBatchDirty(presentationEntries);
	}
	this->markDisplayMeshLodDirty(changedEntries,
	    index.entries.size() > firstNew ? TRUE : FALSE);
	if (mergedSourceContract) {
	    this->d->displayMeshLodContractRevisionValid = TRUE;
	    this->d->displayMeshLodContractSourceRevision =
		this->sourceRevision.getValue();
	    this->d->displayMeshLodContractInputsRevision =
		this->inputsRevision.getValue();
	}
	if (committed && !presentationEntries.empty())
	    committed(context);
	SbBox3f bounds;
	if (!this->hasExactSourceBounds() &&
	    compact_index_source_bounds(index, bounds) && !bounds.isEmpty())
	    (void)this->setSourceBoundsState(TRUE, bounds.getMin(),
		bounds.getMax(), FALSE);
	if (!this->d->compactSelectedPaths.empty() && this->selected.getValue())
	    this->selected = FALSE;
    };
    try {
	for (const BObolCompactOccurrence &occurrence : occurrences) {
	    if (denyPartialMerge && changed == 1)
		throw std::bad_alloc();
	    if (!occurrence.geometry)
		continue;
	    const bool isOverview = BU_STR_EQUAL(
		occurrence.summary.recordRole.getString(), "lod-overview");
	    const int newTier = compact_geometry_tier(
		occurrence.summary.geometryKind.getString());
	    const char *p = database_source_skip_leading_slash(
		occurrence.summary.path.getString());
	    std::unordered_map<std::string, size_t>::iterator found =
		(p && p[0]) ? index.entryIndexByPath.find(p) :
		index.entryIndexByPath.end();
	    if (found != index.entryIndexByPath.end()) {
		const BObolCompactInstanceEntry &existing =
		    index.entries[found->second];
		/* A bare root leaf shares its path with the whole-target overview.
		 * The priority lane can deliver a newer extent after that leaf;
		 * it must not erase the leaf's source contract at the same tier. */
		const bool wasOverview = BU_STR_EQUAL(
		    existing.shapeSummary.recordRole.getString(), "lod-overview");
		if (isOverview && !wasOverview)
		    continue;
		const int oldTier = compact_geometry_tier(
		    existing.shapeSummary.geometryKind.getString());
		const bool evolvingOverview = isOverview && wasOverview;
		const bool richerDataContract =
		newTier == oldTier &&
		((occurrence.sourceMeshRequestValid &&
		  !existing.sourceMeshRequestValid) ||
		 (occurrence.lodBacked && !existing.lodBacked) ||
		 evolvingOverview || authoritativeGeometry);
		if (newTier < oldTier ||
		(newTier == oldTier && !richerDataContract))
		    continue;
		/* Tessellation can make a mesh request available without
		 * changing the box already on screen. Keep its presented
		 * projection usable while other leaves are being prepared. */
		const bool preservePresentation = !wasOverview && !isOverview &&
		    newTier == oldTier && !existing.sourceMeshRequestValid &&
		    occurrence.sourceMeshRequestValid && existing.geometry &&
		    existing.geometry == occurrence.geometry &&
		    existing.geometry->structuralProxy && existing.lodBacked &&
		    occurrence.lodBacked &&
		    existing.viewDependentCsgGeometry ==
			occurrence.viewDependentCsgGeometry &&
		    existing.geometryTransform == occurrence.geometryTransform &&
		    existing.placementTransform == occurrence.localTransform;
		const bool replaceGeometry = !preservePresentation &&
		    (evolvingOverview || authoritativeGeometry);
		const bool merged = newTier == oldTier && !replaceGeometry ?
		    compact_index_merge_source_contract(index, found->second,
			occurrence) :
		    compact_index_replace_entry_geometry(this, index,
			found->second, occurrence, *this->d);
		if (merged) {
		    overviewArrived = overviewArrived || isOverview;
		    changed++;
		    changedEntries.push_back(found->second);
		    if (!preservePresentation)
			presentationEntries.push_back(found->second);
		    if (occurrence.sourceMeshRequestValid)
		        mergedSourceContract = true;
		}
		continue;
	    }
	    compact_occurrence_build input;
	    input.occurrence = occurrence;
	    input.semantic = compact_semantic_from_summary(occurrence.summary);
	    int unsupported = 0;
	    const size_t before = index.entries.size();
	    compact_add_occurrence(this, index, input, ordinal, unsupported,
		this->d.get());
	    if (unsupported || index.entries.size() == before)
		continue;
	    overviewArrived = overviewArrived || isOverview;
	    changed++;
	    changedEntries.push_back(index.entries.size() - 1);
	    presentationEntries.push_back(index.entries.size() - 1);
	    if (occurrence.sourceMeshRequestValid)
		mergedSourceContract = true;
	}
    } catch (...) {
	/* Every completed occurrence is internally consistent. Publish that
	 * prefix even when preparation of a later occurrence fails. */
	publish();
	throw;
    }
    if (batchCompleted)
	*batchCompleted = TRUE;
    publish();
    if (!changed)
	return 0;
    if (getenv("BOBOL_LOD_TRACE_SOURCE_CONTRACT"))
	bu_log("BObol LoD source contract merged compact occurrences path=%s "
	       "changed=%d entries=%zu requests=%zu resident_progressive=%zu "
	       "targets=%zu\n",
	       this->path.getValue().getString(), changed,
	       index.entries.size(), index.sourceMeshRequestCount,
	       index.residentProgressiveGeometryCount,
	       index.displayLodTargetCount);

    return changed;
}

SbBool
SoBRLDatabaseSource::acceptsCompactStreamCertification(
    size_t expectedCount,
    const BObolCompactSourceProfile *profile)
    const
{
    if (!expectedCount || (profile && !profile->isValid(expectedCount)) ||
	(this->d->compactExpectedInstanceCountCertified &&
	 this->d->compactExpectedInstanceCount != expectedCount) ||
	(this->d->compactSourceProfile.valid &&
	 !this->d->compactSourceProfile.isValid(expectedCount)))
	return FALSE;
    if (profile && this->d->compactSourceProfile.valid) {
	const BObolCompactSourceProfile &current =
	    this->d->compactSourceProfile;
	if (current.occurrenceCount != profile->occurrenceCount ||
	    current.uniqueAssetCount != profile->uniqueAssetCount ||
	    current.encodedSourceBytes != profile->encodedSourceBytes ||
	    current.largestAssetBytes != profile->largestAssetBytes ||
	    current.reusedOccurrenceCount != profile->reusedOccurrenceCount)
	    return FALSE;
    }
    return TRUE;
}

int
SoBRLDatabaseSource::certifyCompactStream(size_t expectedCount,
    const BObolCompactSourceProfile *profile)
{
    if (!this->acceptsCompactStreamCertification(expectedCount, profile))
	return -1;

    this->d->compactExpectedInstanceCount = expectedCount;
    this->d->compactExpectedInstanceCountCertified = TRUE;
    if (profile)
	this->d->compactSourceProfile = *profile;
    /* The owner can learn the certified count after it has already drained
     * the terminal leaf batch.  Schedule retirement here as well as in the
     * merge path so producer/consumer ordering cannot leave the overview
     * permanent. */
    if (this->d->compactIndex && this->d->compactOverviewState ==
	    BObolCompactOccurrenceRegistryState::OverviewState::Visible &&
	compact_complete_stream_leaf_frontier(*this->d->compactIndex,
	    this->d->compactExpectedInstanceCount))
	this->d->compactOverviewState =
	    BObolCompactOccurrenceRegistryState::OverviewState::RetirementPending;
    return 1;
}

int
SoBRLDatabaseSource::reserveCompactStreamCapacity(size_t expectedCount)
{
    if (!expectedCount)
	return 0;
    if (this->d->compactExpectedInstanceCountCertified &&
	this->d->compactExpectedInstanceCount != expectedCount)
	return -1;
    if (!this->d->compactIndex) {
	std::unique_ptr<BObolCompactInstanceIndex> index(
	    new BObolCompactInstanceIndex);
	index->instances.reserve(expectedCount);
	this->d->compactIndex = index.release();
	this->d->compactIndexActive = TRUE;
	this->d->compactOccurrenceRegistry = TRUE;
    }
    BObolCompactInstanceIndex &index = *this->d->compactIndex;
    /* The expected count is for this exact streamed draw target, not its
     * containing tree root. Reserving before the first leaf merge avoids a
     * later vector doubling and its temporary duplicate instance storage. */
    if (index.instances.capacity() < expectedCount)
	index.instances.reserve(expectedCount);
    return 1;
}


int
SoBRLDatabaseSource::adoptCompactOccurrencesFrom(
    const SoBRLDatabaseSource *const *sources, size_t count,
    BObolSourceAdoptionEffects *effects)
{
    if ((!sources && count) || !count)
	return 0;

    /* Retain every original owner through observer delivery. An observer may
     * remove or replace either side after the complete commit. */
    SbModernUtils::SoNodeRef targetOwner(this);
    std::vector<SbModernUtils::SoNodeRef> sourceOwners;
    sourceOwners.reserve(count);
    size_t occurrenceCount = 0;
    for (size_t i = 0; i < count; ++i) {
	const SoBRLDatabaseSource *source = sources[i];
	if (!source || source == this || !source->d->compactIndex)
	    continue;
	const size_t sourceCount = source->d->compactIndex->entries.size();
	if (sourceCount > std::numeric_limits<size_t>::max() - occurrenceCount)
	    throw std::length_error("compact adoption population overflow");
	sourceOwners.emplace_back(const_cast<SoBRLDatabaseSource *>(source));
	occurrenceCount += sourceCount;
    }

    SbMatrix placementInverse = SbMatrix::identity();
    if (this->drawMatrixValid.getValue())
	placementInverse = this->drawMatrix.getValue().inverse();

    std::vector<BObolCompactOccurrence> occurrences;
    occurrences.reserve(occurrenceCount);
    for (const auto &owner : sourceOwners) {
	const auto *source = static_cast<const SoBRLDatabaseSource *>(owner.get());
	for (const BObolCompactInstanceEntry &entry :
	     source->d->compactIndex->entries) {
	    if (!entry.geometry)
		continue;

	    BObolCompactOccurrence occurrence;
	    occurrence.geometry = entry.geometry;
	    occurrence.summary = entry.shapeSummary;
	    occurrence.summary.path = entry.semantic.path;
	    occurrence.summary.sourceName = entry.semantic.sourceName;
	    occurrence.summary.visible = entry.authoredVisible;
	    occurrence.summary.selected = entry.selected;
	    occurrence.summary.highlighted = entry.highlighted;
	    occurrence.geometryTransform = entry.geometryTransform;
	    occurrence.localTransform = entry.placementTransform;
	    if (source->drawMatrixValid.getValue())
		occurrence.localTransform.multRight(
		    source->drawMatrix.getValue());
	    occurrence.localTransform.multRight(placementInverse);
	    occurrence.viewDependentCsgGeometry =
		entry.viewDependentCsgGeometry;
	    occurrence.lodBacked = entry.lodBacked;
	    occurrence.sourceMeshRequestValid = entry.sourceMeshRequestValid;
	    occurrence.sourceMeshRequest = entry.sourceMeshRequest;
	    occurrence.occurrenceIndex = entry.occurrenceIndex;
	    occurrence.booleanOperation = entry.booleanOperation;
	    occurrences.push_back(std::move(occurrence));
	}
    }

    int changed = 0;
    std::unique_ptr<BObolCompactInstanceIndex> candidate;
    BObolCompactOccurrenceRegistryState::OverviewState nextOverview =
	this->d->compactOverviewState;
    SbBool nextContractValid = this->d->displayMeshLodContractRevisionValid;
    uint32_t nextContractSourceRevision =
	this->d->displayMeshLodContractSourceRevision;
    uint32_t nextContractInputsRevision =
	this->d->displayMeshLodContractInputsRevision;
    std::vector<size_t> changedEntries;
    bool sparseChangesValid = false;
    bool coverageInvalidated = false;
    if (!occurrences.empty()) {
	SoBRLDatabaseSource *detached = this->createDetachedRealizationTemplate();
	SbModernUtils::SoNodeRef detachedOwner(detached);
	detached->unref();
	auto &next = *detached->d;
	const auto &current = *this->d;
	next.compactHandleSourceId = current.compactHandleSourceId;
	next.compactExpectedInstanceCount = current.compactExpectedInstanceCount;
	next.compactExpectedInstanceCountCertified =
	    current.compactExpectedInstanceCountCertified;
	next.compactOverviewState = current.compactOverviewState;
	next.compactVisibilityFrontierActive =
	    current.compactVisibilityFrontierActive;
	next.compactVisibilityFrontierDefault =
	    current.compactVisibilityFrontierDefault;
	next.compactVisibilityFrontier = current.compactVisibilityFrontier;
	next.compactVisibilityFrontierStates =
	    current.compactVisibilityFrontierStates;
	next.compactSelectedPaths = current.compactSelectedPaths;
	next.compactPresentationOverrides = current.compactPresentationOverrides;
	next.displayMeshLodContractRevisionValid =
	    current.displayMeshLodContractRevisionValid;
	next.displayMeshLodContractSourceRevision =
	    current.displayMeshLodContractSourceRevision;
	next.displayMeshLodContractInputsRevision =
	    current.displayMeshLodContractInputsRevision;
	if (current.compactIndex) {
	    next.compactIndex =
		new BObolCompactInstanceIndex(*current.compactIndex);
	    next.compactIndexActive = current.compactIndexActive;
	    next.compactOccurrenceRegistry = current.compactOccurrenceRegistry;
	}
	const uint64_t journalRevision = next.cadBatchRevision;
	const size_t previousCount = next.compactIndex ?
	    next.compactIndex->entries.size() : 0;
	changed = detached->mergeCompactOccurrences(occurrences, FALSE);
	if (changed > 0) {
	    candidate.reset(next.compactIndex);
	    next.compactIndex = nullptr;
	    nextOverview = next.compactOverviewState;
	    nextContractValid = next.displayMeshLodContractRevisionValid;
	    nextContractSourceRevision =
		next.displayMeshLodContractSourceRevision;
	    nextContractInputsRevision =
		next.displayMeshLodContractInputsRevision;
	    sparseChangesValid = detached->getCadBatchChangedEntries(
		journalRevision, changedEntries) != FALSE;
	    coverageInvalidated = candidate &&
		candidate->entries.size() > previousCount;
	}
    }

    if (changed <= 0) {
	if (!effects)
	    return 0;
	effects->prepare();
	effects->commit();
	std::exception_ptr failure;
	effects->notify(failure);
	if (failure) std::rethrow_exception(failure);
	return 0;
    }

    SbBox3f candidateBounds;
    const bool updateBounds = !this->hasExactSourceBounds() && candidate &&
	compact_index_source_bounds(*candidate, candidateBounds) &&
	!candidateBounds.isEmpty();
    const SbBool nextBoundsValid = updateBounds ? TRUE :
	this->sourceBoundsValid.getValue();
    const SbBool nextBoundsExact = updateBounds ? FALSE :
	this->sourceBoundsExact.getValue();
    const SbVec3f nextBoundsMinimum = updateBounds ? candidateBounds.getMin() :
	this->sourceBoundsMin.getValue();
    const SbVec3f nextBoundsMaximum = updateBounds ? candidateBounds.getMax() :
	this->sourceBoundsMax.getValue();
    const bool clearSelection = !this->d->compactSelectedPaths.empty() &&
	this->selected.getValue();
    PreparedFieldNotifications<5> notifications(*this, {{
	{&this->sourceBoundsValid,
	 this->sourceBoundsValid.getValue() != nextBoundsValid},
	{&this->sourceBoundsExact,
	 this->sourceBoundsExact.getValue() != nextBoundsExact},
	{&this->sourceBoundsMin,
	 !database_source_vec3f_equal(this->sourceBoundsMin.getValue(),
	     nextBoundsMinimum)},
	{&this->sourceBoundsMax,
	 !database_source_vec3f_equal(this->sourceBoundsMax.getValue(),
	     nextBoundsMaximum)},
	{&this->selected, clearSelection}
    }});
    if (effects)
	effects->prepare();

    BObolCompactInstanceIndex *previous = this->d->compactIndex;
    this->d->compactIndex = candidate.release();
    this->d->compactIndexActive = TRUE;
    this->d->compactOccurrenceRegistry = TRUE;
    this->d->compactOverviewState = nextOverview;
    this->d->displayMeshLodContractRevisionValid = nextContractValid;
    this->d->displayMeshLodContractSourceRevision =
	nextContractSourceRevision;
    this->d->displayMeshLodContractInputsRevision =
	nextContractInputsRevision;
    this->markCompiledAssemblyDirty();
    if (sparseChangesValid) {
	this->markCadBatchDirty(changedEntries);
	this->markDisplayMeshLodDirty(changedEntries,
	    coverageInvalidated ? TRUE : FALSE);
    } else {
	this->markCadBatchDirty();
	this->markDisplayMeshLodDirty();
    }
    if (updateBounds)
	(void)this->setSourceBoundsState(TRUE, nextBoundsMinimum,
	    nextBoundsMaximum, FALSE);
    if (clearSelection)
	this->selected = FALSE;
    delete previous;
    if (effects)
	effects->commit();

    notifications.restore();
    std::exception_ptr failure;
    notifications.notify(failure);
    if (effects)
	effects->notify(failure);
    if (failure) std::rethrow_exception(failure);
    return changed;
}

static bool
database_source_retarget_path_component(std::string &path,
	const std::string &oldComponent, const std::string &newComponent)
{
    if (path.empty() || oldComponent.empty() || newComponent.empty())
	return false;

    bool changed = false;
    size_t start = 0;
    while (start < path.size()) {
	const size_t end = path.find('/', start);
	const size_t componentEnd =
	    end == std::string::npos ? path.size() : end;
	const size_t suffix = path.find('@', start);
	const size_t baseEnd =
	    suffix != std::string::npos && suffix < componentEnd ?
	    suffix : componentEnd;
	if (path.compare(start, baseEnd - start, oldComponent) == 0 &&
	    baseEnd - start == oldComponent.size()) {
	    path.replace(start, oldComponent.size(), newComponent);
	    const size_t nextEnd =
		path.find('/', start + newComponent.size());
	    start = nextEnd == std::string::npos ? path.size() : nextEnd;
	    changed = true;
	} else {
	    start = componentEnd;
	}
	if (start < path.size() && path[start] == '/')
	    start++;
    }
    return changed;
}

bool
bobol_database_retarget_path_components(
    std::string &path, const char *oldObjectPath, const char *newObjectPath)
{
    if (!oldObjectPath || !oldObjectPath[0] ||
	!newObjectPath || !newObjectPath[0])
	return false;

    const std::string oldNormalized =
	database_source_skip_leading_slash(oldObjectPath);
    const std::string newNormalized =
	database_source_skip_leading_slash(newObjectPath);
    const size_t oldSlash = oldNormalized.find_last_of('/');
    const size_t newSlash = newNormalized.find_last_of('/');
    const std::string oldComponent = oldNormalized.substr(
	oldSlash == std::string::npos ? 0 : oldSlash + 1);
    const std::string newComponent = newNormalized.substr(
	newSlash == std::string::npos ? 0 : newSlash + 1);
    if (oldComponent.empty() || newComponent.empty() ||
	oldComponent == newComponent)
	return false;
    return database_source_retarget_path_component(path, oldComponent,
	newComponent);
}

int
compact_retarget_occurrence_paths(BObolCompactInstanceIndex &index,
    const char *oldPath, const char *newPath)
{
    const std::string oldNormalized =
	database_source_skip_leading_slash(oldPath);
    const std::string newNormalized =
	database_source_skip_leading_slash(newPath);
    const size_t oldSlash = oldNormalized.find_last_of('/');
    const size_t newSlash = newNormalized.find_last_of('/');
    const std::string oldComponent = oldNormalized.substr(
	oldSlash == std::string::npos ? 0 : oldSlash + 1);
    const std::string newComponent = newNormalized.substr(
	newSlash == std::string::npos ? 0 : newSlash + 1);
    if (oldComponent.empty() || newComponent.empty() ||
	oldComponent == newComponent)
	return 0;

    int changed = 0;
    for (size_t i = 0; i < index.entries.size(); i++) {
	BObolCompactInstanceEntry &entry = index.entries[i];
	std::string semanticPath = entry.semantic.path.getString();
	if (!database_source_retarget_path_component(semanticPath,
		oldComponent, newComponent))
	    continue;

	entry.semantic.path = semanticPath.c_str();
	std::string sourceName = entry.semantic.sourceName.getString();
	if (database_source_retarget_path_component(sourceName,
		oldComponent, newComponent))
	    entry.semantic.sourceName = sourceName.c_str();
	compact_note_semantic_change(entry);
	if (entry.sourceMeshRequestValid) {
	    std::string requestPath =
		entry.sourceMeshRequest.path.getString();
	    (void)database_source_retarget_path_component(requestPath,
		oldComponent, newComponent);
	    entry.sourceMeshRequest.path = requestPath.c_str();
	    std::string assetPath =
		entry.sourceMeshRequest.meshAssetPath.getString();
	    (void)database_source_retarget_path_component(assetPath,
		oldComponent, newComponent);
	    entry.sourceMeshRequest.meshAssetPath = assetPath.c_str();
	    std::string requestName =
		entry.sourceMeshRequest.sourceName.getString();
	    if (database_source_retarget_path_component(requestName,
		    oldComponent, newComponent))
		entry.sourceMeshRequest.sourceName = requestName.c_str();
	    std::string assetName =
		entry.sourceMeshRequest.meshAssetName.getString();
	    if (database_source_retarget_path_component(assetName,
		    oldComponent, newComponent))
		entry.sourceMeshRequest.meshAssetName = assetName.c_str();
	}
	if (i < index.instances.size())
	    index.instances[i].record.childName = semanticPath;
	compact_sync_shape_summary_state(entry);
	changed++;
    }
    if (changed)
	compact_rebuild_entry_index(index);
    return changed;
}


int
SoBRLDatabaseSource::retargetCompactOccurrencePaths(
    const char *oldPath, const char *newPath)
{
    if (!this->d->compactIndex || !oldPath || !oldPath[0] ||
	!newPath || !newPath[0])
	return 0;
    BObolSourceRenamePublication publication(*this, oldPath, newPath);
    if (!publication.changed())
	return 0;
    publication.commit();
    publication.restore();
    std::exception_ptr failure;
    publication.notify(failure);
    if (failure)
	std::rethrow_exception(failure);
    return publication.compactPathChangeCount();
}

static uint64_t
compact_structure_signature(const BObolCompactInstanceIndex *index)
{
    if (!index)
	return 0;
    uint64_t signature = 1469598103934665603ULL;
    auto mix = [&signature](uint64_t value) {
	signature ^= value;
	signature *= 1099511628211ULL;
    };
    mix(index->parts.size());
    mix(index->entries.size());
    for (const BObolCompactInstanceEntry &entry : index->entries) {
	mix(entry.instance.w0);
	mix(entry.instance.w1);
	mix(entry.part.w0);
	mix(entry.part.w1);
	mix(entry.geometryRevision);
	mix(entry.placementRevision);
    }
    return signature ? signature : 1;
}

static void
compact_signature_mix(uint64_t &signature, uint64_t value)
{
    signature ^= value;
    signature *= 1099511628211ULL;
}

static void
compact_signature_mix_string(uint64_t &signature, const SbString &value)
{
    const char *string = value.getString();
    const size_t length = string ? strlen(string) : 0;
    compact_signature_mix(signature, length);
    for (size_t i = 0; i < length; i++)
	compact_signature_mix(signature, static_cast<unsigned char>(string[i]));
}

static void
compact_signature_mix_float(uint64_t &signature, float value)
{
    uint32_t bits = 0;
    memcpy(&bits, &value, sizeof(bits));
    compact_signature_mix(signature, bits);
}

/* Pick metadata is independent of the retained geometry and visual state.
 * Updating the semantic map rewrites a sorted map and copies several strings
 * for every occurrence, so keep it out of style/visibility-only updates. */
static uint64_t
compact_semantic_signature(const BObolCompactInstanceIndex *index)
{
    if (!index)
	return 0;

    uint64_t signature = 1469598103934665603ULL;
    compact_signature_mix(signature, index->entries.size());
    for (const BObolCompactInstanceEntry &entry : index->entries) {
	const SoBRLCadAssembly::InstanceSemantic &semantic = entry.semantic;
	compact_signature_mix(signature, entry.instance.w0);
	compact_signature_mix(signature, entry.instance.w1);
	/* setInstanceSemantic publishes this entry value, not the semantic's
	 * stale construction-time value. */
	compact_signature_mix_string(signature, entry.instanceKey);
	compact_signature_mix_string(signature, semantic.path);
	compact_signature_mix_string(signature, semantic.sourceName);
	compact_signature_mix_string(signature, semantic.sourceType);
	compact_signature_mix_string(signature, semantic.materialShader);
	compact_signature_mix_string(signature, semantic.editIntentId);
	compact_signature_mix_string(signature, semantic.editIntentRole);
	compact_signature_mix(signature, semantic.sourceId);
	compact_signature_mix(signature,
	    static_cast<uint32_t>(semantic.regionId));
	compact_signature_mix(signature,
	    static_cast<uint32_t>(semantic.airCode));
	compact_signature_mix(signature,
	    static_cast<uint32_t>(semantic.materialId));
	compact_signature_mix(signature, static_cast<uint32_t>(semantic.los));
	compact_signature_mix(signature, semantic.materialColorValid ? 1 : 0);
	if (semantic.materialColorValid) {
	    compact_signature_mix_float(signature, semantic.materialColor[0]);
	    compact_signature_mix_float(signature, semantic.materialColor[1]);
	    compact_signature_mix_float(signature, semantic.materialColor[2]);
	}
	compact_signature_mix(signature,
	    static_cast<uint32_t>(semantic.primitiveKind));
    }
    return signature ? signature : 1;
}

/* The retained assembly owns a copy of every instance style.  Track the
 * compact revisions which can change that copy so an unrelated source-node
 * notification (for example, a camera redraw) does not republish every style
 * and touch the retained assembly again. */
static uint64_t
compact_style_signature(const BObolCompactInstanceIndex *index)
{
    if (!index)
	return 0;

    uint64_t signature = 1469598103934665603ULL;
    compact_signature_mix(signature, index->entries.size());
    for (const BObolCompactInstanceEntry &entry : index->entries) {
	compact_signature_mix(signature, entry.instance.w0);
	compact_signature_mix(signature, entry.instance.w1);
	compact_signature_mix(signature, entry.appearanceRevision);
	compact_signature_mix(signature, entry.visibilityRevision);
	compact_signature_mix(signature, entry.selectionRevision);
    }
    return signature ? signature : 1;
}

static void
compact_assembly_draw_mode(SoBRLCadAssembly *assembly,
    const SoBRLDatabaseSource *source,
    const BObolCompactInstanceIndex *index)
{
    if (!assembly || !source || !index)
	return;
    assembly->setPresentationDrawMode(cad_presentation_draw_mode(
	source_record_draw_mode(source), index->shadedCount,
	index->wireCount));
}

uint64_t
SoBRLDatabaseSource::cadBatchStructureSignature(void) const
{
    uint64_t signature = this->d->compactIndexActive && this->d->compactIndex ?
	compact_structure_signature(this->d->compactIndex) : this->d->cadBatchRevision;
    signature ^= static_cast<uint64_t>(source_record_draw_mode(this));
    signature *= 1099511628211ULL;
    signature ^= static_cast<uint64_t>(this->visible.getValue());
    return signature ? signature : 1;
}

uint64_t
SoBRLDatabaseSource::cadBatchStyleSignature(void) const
{
    return this->d->compactIndexActive && this->d->compactIndex ?
	compact_style_signature(this->d->compactIndex) :
	this->d->cadBatchRevision;
}

uint64_t
SoBRLDatabaseSource::cadBatchSemanticSignature(void) const
{
    return this->d->compactIndexActive && this->d->compactIndex ?
	compact_semantic_signature(this->d->compactIndex) : 0;
}

static std::vector<BObolCadPresentationBridgeState::CompactStamp>
compact_presentation_stamps(const BObolCompactInstanceIndex *index)
{
    std::vector<BObolCadPresentationBridgeState::CompactStamp> stamps;
    if (!index)
	return stamps;
    stamps.reserve(index->entries.size());
    for (const BObolCompactInstanceEntry &entry : index->entries) {
	BObolCadPresentationBridgeState::CompactStamp stamp;
	stamp.instance = entry.instance;
	stamp.part = entry.part;
	stamp.geometryRevision = entry.geometryRevision;
	stamp.placementRevision = entry.placementRevision;
	stamp.appearanceRevision = entry.appearanceRevision;
	stamp.visibilityRevision = entry.visibilityRevision;
	stamp.selectionRevision = entry.selectionRevision;
	stamp.semanticRevision = entry.semanticRevision;
	stamps.push_back(stamp);
    }
    return stamps;
}

static bool
compact_structure_stamps_equal(
    const std::vector<BObolCadPresentationBridgeState::CompactStamp> &a,
    const std::vector<BObolCadPresentationBridgeState::CompactStamp> &b)
{
    if (a.size() != b.size())
	return false;
    for (size_t i = 0; i < a.size(); ++i) {
	if (!a[i].sameStructure(b[i]))
	    return false;
    }
    return true;
}

static bool
compact_style_stamps_equal(
    const std::vector<BObolCadPresentationBridgeState::CompactStamp> &a,
    const std::vector<BObolCadPresentationBridgeState::CompactStamp> &b)
{
    if (a.size() != b.size())
	return false;
    for (size_t i = 0; i < a.size(); ++i) {
	if (!a[i].sameStyle(b[i]))
	    return false;
    }
    return true;
}

static bool
compact_semantic_stamps_equal(
    const std::vector<BObolCadPresentationBridgeState::CompactStamp> &a,
    const std::vector<BObolCadPresentationBridgeState::CompactStamp> &b)
{
    if (a.size() != b.size())
	return false;
    for (size_t i = 0; i < a.size(); ++i) {
	if (!a[i].sameSemantic(b[i]))
	    return false;
    }
    return true;
}

int
SoBRLDatabaseSource::syncCompiledAssembly(void)
{
    const SbUniqueId sourceNodeId = this->getNodeId();
    if (!this->d->compiledAssemblyDirty &&
	this->d->compiledAssemblyNodeId == sourceNodeId)
	return this->d->compiledAssemblyActive ? 1 : 0;
    const SbBool precedingAssemblyActive = this->d->compiledAssemblyActive;
    const auto rejectPublication = [this, precedingAssemblyActive]() {
	this->d->compiledAssemblyActive = precedingAssemblyActive;
	return precedingAssemblyActive ? 1 : 0;
    };
    this->d->compiledAssemblyActive = FALSE;

    const SbBool hasCompactPayload = this->d->compactIndexActive &&
	this->d->compactIndex && !this->d->compactIndex->instances.empty();
    if (!this->visible.getValue() ||
	this->auxiliarySource.getValue() ||
	(!hasCompactPayload &&
	 (this->realizationStatus.getValue() != SoBRLDatabaseSource::REALIZED ||
	  this->needsRealization())) ||
	source_has_auxiliary_children(this)) {
	this->d->clearCompiledCompactEvidence();
	this->d->compiledAssemblyNodeId = sourceNodeId;
	this->d->compiledAssemblyDirty = FALSE;
	return 0;
    }

    if (!this->d->compiledAssembly) {
	this->d->compiledAssembly = new SoBRLCadAssembly;
	this->d->compiledAssembly->ref();
    }

    const std::vector<BObolCadPresentationBridgeState::CompactStamp>
	compactStamps = hasCompactPayload ?
	    compact_presentation_stamps(this->d->compactIndex) :
	    std::vector<BObolCadPresentationBridgeState::CompactStamp>();
    const bool structureCurrent = hasCompactPayload &&
	this->d->compiledCompactPartCount ==
	    this->d->compactIndex->parts.size() &&
	compact_structure_stamps_equal(
	    this->d->compiledCompactStamps, compactStamps) &&
	this->d->compiledAssembly->instanceCount() ==
	    this->d->compactIndex->instances.size() &&
	this->d->compiledAssembly->partCount() ==
	    this->d->compactIndex->parts.size();
    if (structureCurrent) {
	if (!compact_style_stamps_equal(
		this->d->compiledCompactStamps, compactStamps)) {
	    std::vector<Obol::InstanceStyleUpdate> styles;
	    styles.reserve(this->d->compactIndex->instances.size());
	for (const Obol::InstanceUpdate &instance :
		 this->d->compactIndex->instances) {
		Obol::InstanceStyleUpdate style;
		style.instance = instance.instance;
		style.style = instance.record.style;
	    styles.push_back(style);
	}
	    if (!bobol_cad_validate_styles(styles,
		    "compiled CAD style preflight") ||
		!bobol_cad_publish_styles(this->d->compiledAssembly, styles,
		    "compiled CAD style publication"))
		return rejectPublication();
	}
	if (this->d->compiledCompactHidden !=
		this->d->compactIndex->hiddenInstances) {
	    this->d->compiledAssembly->setHiddenInstances(
		this->d->compactIndex->hiddenInstances);
	}
	if (this->d->compiledCompactSelected !=
		this->d->compactIndex->selectedInstances) {
	    this->d->compiledAssembly->setSelectedInstances(
		this->d->compactIndex->selectedInstances);
	}
	if (this->d->compiledCompactUnpickable !=
		this->d->compactIndex->unpickableInstances) {
	    this->d->compiledAssembly->setUnpickableInstances(
		this->d->compactIndex->unpickableInstances);
	}
	if (!compact_semantic_stamps_equal(
		this->d->compiledCompactStamps, compactStamps)) {
	    for (const BObolCompactInstanceEntry &entry :
		 this->d->compactIndex->entries) {
		SoBRLCadAssembly::InstanceSemantic semantic = entry.semantic;
		semantic.sourceInstanceKey = compact_instance_identity(entry);
		this->d->compiledAssembly->setInstanceSemantic(entry.instance, semantic);
	    }
	}
	this->d->compiledCompactStamps = compactStamps;
	this->d->compiledCompactHidden =
	    this->d->compactIndex->hiddenInstances;
	this->d->compiledCompactSelected =
	    this->d->compactIndex->selectedInstances;
	this->d->compiledCompactUnpickable =
	    this->d->compactIndex->unpickableInstances;
	compact_assembly_draw_mode(this->d->compiledAssembly, this,
	    this->d->compactIndex);
	this->d->compiledAssemblyActive = TRUE;
	this->ensureCompiledAssemblyChild();
	this->d->compiledAssemblyNodeId = this->getNodeId();
	this->d->compiledAssemblyDirty = FALSE;
	return 1;
    }

    if (this->d->compactIndexActive && this->d->compactIndex &&
	!this->d->compactIndex->instances.empty()) {
	std::vector<Obol::PartUpdate> parts;
	parts.reserve(this->d->compactIndex->parts.size());
	for (const BObolCompactPartReference &partRef :
	     this->d->compactIndex->parts) {
	    if (!partRef.geometry)
		continue;
	    Obol::PartUpdate part;
	    part.part = partRef.part;
	    if (!bobol_cad_admit_geometry(partRef.geometry, part.geometry,
		    "compiled compact part staging"))
		return rejectPublication();
	    parts.push_back(part);
	}
	if (!bobol_cad_replace_scene(this->d->compiledAssembly, parts,
		this->d->compactIndex->instances,
		"compiled compact replacement"))
	    return rejectPublication();
	this->d->compiledAssembly->clearSemanticMap();
	this->d->compiledAssembly->setHiddenInstances(
	    this->d->compactIndex->hiddenInstances);
	this->d->compiledAssembly->setSelectedInstances(
	    this->d->compactIndex->selectedInstances);
	this->d->compiledAssembly->setUnpickableInstances(
	    this->d->compactIndex->unpickableInstances);
	for (size_t i = 0; i < this->d->compactIndex->entries.size(); i++) {
	    const BObolCompactInstanceEntry &entry =
		this->d->compactIndex->entries[i];
	    SoBRLCadAssembly::InstanceSemantic semantic = entry.semantic;
	    semantic.sourceInstanceKey = compact_instance_identity(entry);
	    this->d->compiledAssembly->setInstanceSemantic(entry.instance, semantic);
	}
	compact_assembly_draw_mode(this->d->compiledAssembly, this,
	    this->d->compactIndex);
	this->d->compiledAssemblyActive = TRUE;
	this->d->compiledCompactStamps = compactStamps;
	this->d->compiledCompactPartCount =
	    this->d->compactIndex->parts.size();
	this->d->compiledCompactHidden =
	    this->d->compactIndex->hiddenInstances;
	this->d->compiledCompactSelected =
	    this->d->compactIndex->selectedInstances;
	this->d->compiledCompactUnpickable =
	    this->d->compactIndex->unpickableInstances;
	this->ensureCompiledAssemblyChild();
	this->d->compiledAssemblyNodeId = this->getNodeId();
	this->d->compiledAssemblyDirty = FALSE;
	return 1;
    }

    /* The retained compact signature has no meaning for a child-graph build. */
    this->d->clearCompiledCompactEvidence();
    cad_build_data data;
    data.source = this;
    data.ordinal = 0;
    data.unsupported = 0;
    data.wireCount = 0;
    data.shadedCount = 0;

    const SbMatrix identity = SbMatrix::identity();
    for (int i = 0; i < this->getNumChildren() && !data.unsupported; i++)
	cad_collect_realized_node(data, this->getChild(i), identity);

    std::vector<Obol::PartUpdate> parts;
    if (!data.unsupported && !data.instances.empty()) {
	parts.reserve(data.parts.size());
	for (cad_pending_part &partUpdate : data.parts) {
	    Obol::PartUpdate part;
	    part.part = partUpdate.part;
	    const auto geometry =
		bobol_cad_build_geometry(std::move(partUpdate.geometry),
		    "compiled realized part staging");
	    if (!bobol_cad_admit_geometry(geometry, part.geometry,
		    "compiled realized part staging"))
		return rejectPublication();
	    parts.push_back(std::move(part));
	}
    }

    const std::vector<Obol::InstanceUpdate> emptyInstances;
    const std::vector<Obol::InstanceUpdate> &replacementInstances =
	(!data.unsupported && !data.instances.empty()) ?
	data.instances : emptyInstances;
    if (!bobol_cad_replace_scene(this->d->compiledAssembly, parts,
	    replacementInstances, "compiled realized replacement"))
	return rejectPublication();
    this->d->compiledAssembly->clearSemanticMap();
    if (!data.unsupported && !data.instances.empty()) {
	for (const auto &semantic : data.semantics)
	    this->d->compiledAssembly->setInstanceSemantic(
		semantic.first, semantic.second);
	this->d->compiledAssembly->setHiddenInstances(data.hiddenInstances);
	this->d->compiledAssembly->setSelectedInstances(data.selectedInstances);
	this->d->compiledAssembly->setUnpickableInstances(
	    data.unpickableInstances);
	this->d->compiledAssembly->setPresentationDrawMode(
	    cad_presentation_draw_mode(source_record_draw_mode(this),
		data.shadedCount, data.wireCount));
	this->d->compiledAssemblyActive = TRUE;
    }
    this->d->compiledAssemblyNodeId = this->getNodeId();
    this->d->compiledAssemblyDirty = FALSE;
    return this->d->compiledAssemblyActive ? 1 : 0;
}

int
SoBRLDatabaseSource::appendCadRenderBatch(BObolCadBatchBuildState *state,
	SbBool includeGeometry, SbBool includeSemantics)
{
    const SbBool hasCompactPayload = this->d->compactIndexActive &&
	this->d->compactIndex && !this->d->compactIndex->instances.empty();
    if (!state || !state->valid || !this->visible.getValue() ||
	this->auxiliarySource.getValue() ||
	source_record_draw_mode(this) == BOBOL_LOD_DRAW_HIDDEN_LINE ||
	(!hasCompactPayload &&
	 (this->realizationStatus.getValue() != SoBRLDatabaseSource::REALIZED ||
	  this->needsRealization())) || source_has_auxiliary_children(this))
	return 0;

    if (this->d->compactIndexActive && this->d->compactIndex &&
	!this->d->compactIndex->instances.empty()) {
	if (includeGeometry) {
	    for (const BObolCompactPartReference &partRef :
		 this->d->compactIndex->parts) {
		if (!partRef.geometry ||
		    !state->partIds.insert(partRef.part).second)
		    continue;
		Obol::PartUpdate part;
		part.part = partRef.part;
		if (!bobol_cad_admit_geometry(partRef.geometry, part.geometry,
			"CAD render batch staging")) {
		    state->valid = false;
		    return 0;
		}
		state->parts.push_back(part);
	    }
	}
	state->instances.insert(state->instances.end(),
	    this->d->compactIndex->instances.begin(),
	    this->d->compactIndex->instances.end());
	state->hiddenInstances.insert(state->hiddenInstances.end(),
	    this->d->compactIndex->hiddenInstances.begin(),
	    this->d->compactIndex->hiddenInstances.end());
	state->selectedInstances.insert(state->selectedInstances.end(),
	    this->d->compactIndex->selectedInstances.begin(),
	    this->d->compactIndex->selectedInstances.end());
	state->unpickableInstances.insert(state->unpickableInstances.end(),
	    this->d->compactIndex->unpickableInstances.begin(),
	    this->d->compactIndex->unpickableInstances.end());
	if (includeSemantics) {
	    for (const BObolCompactInstanceEntry &entry :
		 this->d->compactIndex->entries) {
		SoBRLCadAssembly::InstanceSemantic semantic = entry.semantic;
		semantic.sourceInstanceKey = compact_instance_identity(entry);
		state->semantics.emplace_back(entry.instance, semantic);
	    }
	}
	state->wireCount += this->d->compactIndex->wireCount;
	state->shadedCount += this->d->compactIndex->shadedCount;
	return 1;
    }

    cad_build_data data;
    data.source = this;
    data.ordinal = 0;
    data.unsupported = 0;
    data.wireCount = 0;
    data.shadedCount = 0;

    const SbMatrix identity = SbMatrix::identity();
    for (int i = 0; i < this->getNumChildren() && !data.unsupported; i++)
	cad_collect_realized_node(data, this->getChild(i), identity);
    if (data.unsupported || data.instances.empty())
	return 0;

    for (cad_pending_part &part : data.parts) {
	if (state->partIds.insert(part.part).second) {
	    Obol::PartUpdate sharedPart;
	    sharedPart.part = part.part;
	    const auto sharedGeometry =
		bobol_cad_build_geometry(std::move(part.geometry),
		    "collected CAD render batch staging");
	    if (!bobol_cad_admit_geometry(sharedGeometry, sharedPart.geometry,
		    "collected CAD render batch staging")) {
		state->valid = false;
		return 0;
	    }
	    state->parts.push_back(std::move(sharedPart));
	}
    }
    state->instances.insert(state->instances.end(), data.instances.begin(),
	data.instances.end());
    if (includeSemantics)
	state->semantics.insert(state->semantics.end(), data.semantics.begin(),
	    data.semantics.end());
    state->hiddenInstances.insert(state->hiddenInstances.end(),
	data.hiddenInstances.begin(), data.hiddenInstances.end());
    state->selectedInstances.insert(state->selectedInstances.end(),
	data.selectedInstances.begin(), data.selectedInstances.end());
    state->unpickableInstances.insert(state->unpickableInstances.end(),
	data.unpickableInstances.begin(), data.unpickableInstances.end());
    state->wireCount += data.wireCount;
    state->shadedCount += data.shadedCount;
    return 1;
}

int
cad_part_key_for_geometry(const char *kind,
    const Obol::PartGeometry &geometry, std::string &key)
{
    return cad_part_key_for_geometry_impl(kind, geometry, key);
}

int
cad_part_key_for_geometry(const char *kind,
    const Obol::PartGeometryBuilder &geometry, std::string &key)
{
    return cad_part_key_for_geometry_impl(kind, geometry, key);
}

const char *
compact_geometry_kind(const Obol::PartGeometry &geometry)
{
    return compact_geometry_kind_impl(geometry);
}

const char *
compact_geometry_kind(const Obol::PartGeometryBuilder &geometry)
{
    return compact_geometry_kind_impl(geometry);
}
