/*     D A T A B A S E _ S O U R C E _ W A L K _ R E A L I Z E . C P P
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

#include "BObol/BDatabaseSource.h"
#include "BObol/BDrawCache.h"
#include "BObol/BEvaluatedPoints.h"
#include "BObol/BLodMeshShape.h"
#include "BObol/BLodRealization.h"
#include "BObol/BLodService.h"
#include "BObol/BMaterialObject.h"
#include "BObol/BMeshLodCache.h"
#include "BObol/BMeshShape.h"
#include "BObol/BVListShape.h"
#include "cad_assembly_private.h"
#include "cad_publication_private.h"
#include "database_source_compact_registry_private.h"
#include "database_source_material_color_private.h"
#include "database_source_mesh_geometry_private.h"
#include "database_source_realization_private.h"
#include "database_source_shape_sync_private.h"
#include "performance_private.h"

#include "bg/line_layer.h"
#include "bg/pca.h"
#include "bg/trimesh.h"
#include "bg/vlist.h"
#include "bu/color.h"
#include "bu/datetime.h"
#include "bu/hash.h"
#include "bu/list.h"
#include "bu/log.h"
#include "bu/malloc.h"
#include "bu/str.h"
#include "raytrace.h"
#include "rt/db_fullpath.h"
#include "rt/display_bounds.h"
#include "rt/eval_wireframe.h"
#include "rt/func.h"
#include "rt/global.h"
#include "rt/nongeom.h"
#include "rt/primitives/annot.h"
#include "rt/primitives/brep.h"
#include "rt/tree.h"
#include "rt/view.h"
#include "rt/vlist.h"

#include <Inventor/nodes/SoGroup.h>
#include <Inventor/nodes/SoMatrixTransform.h>
#include <Inventor/nodes/SoSeparator.h>
#include <Inventor/tools/SbModernUtils.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits.h>
#include <limits>
#include <memory>
#include <mutex>
#include <numeric>
#include <optional>
#include <set>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

struct BObolAnnotationPlotRange {
    size_t firstLine = 0;
    size_t lineCount = 0;
    size_t firstTriangle = 0;
    size_t triangleCount = 0;
    Obol::WireStyle wireStyle;
    Obol::FillStyle fillStyle;
};

static uint16_t
annotation_line_pattern(uint32_t pattern)
{
    /* GL stipple has a 16-bit repeating domain.  Preserve the exact dotted
     * and center periods; use stable nearest 16-bit forms for the 12-unit
     * dashed and 21-unit phantom periods. */
    constexpr uint16_t dashedPattern = 0x00ffu;
    constexpr uint16_t dottedPattern = 0x1111u;
    constexpr uint16_t centerPattern = 0x18ffu;
    constexpr uint16_t phantomPattern = 0x28ffu;
    switch (pattern) {
	case RT_ANNOT_LINE_DASHED: return dashedPattern;
	case RT_ANNOT_LINE_DOTTED: return dottedPattern;
	case RT_ANNOT_LINE_CENTER: return centerPattern;
	case RT_ANNOT_LINE_PHANTOM: return phantomPattern;
	default: return 0xffffu;
    }
}

static void
capture_annotation_plot_range(const struct rt_annot_plot_range *source,
	void *data)
{
    auto *ranges = static_cast<std::vector<BObolAnnotationPlotRange> *>(data);
    if (!source || !ranges || (!source->line_count && !source->triangle_count))
	return;

    BObolAnnotationPlotRange range;
    range.firstLine = source->first_line;
    range.lineCount = source->line_count;
    range.firstTriangle = source->first_triangle;
    range.triangleCount = source->triangle_count;
    if (source->style) {
	const bool backgroundMask =
	    source->style->role == RT_ANNOT_ROLE_MASK;
	range.wireStyle.patternValid = true;
	range.wireStyle.linePattern =
	    annotation_line_pattern(source->style->line_pattern);
	range.fillStyle.backgroundMask = backgroundMask;
	if (source->style->flags & RT_ANNOT_STYLE_COLOR) {
	    constexpr float byteToUnit = 1.0f / 255.0f;
	    range.wireStyle.colorValid = true;
	    range.wireStyle.color = SbColor4f(
		source->style->color[0] * byteToUnit,
		source->style->color[1] * byteToUnit,
		source->style->color[2] * byteToUnit,
		source->style->color[3] * byteToUnit);
	    if (!backgroundMask) {
		range.fillStyle.colorValid = true;
		range.fillStyle.color = range.wireStyle.color;
	    }
	}
    }
    ranges->push_back(range);
}

static bool
convert_vlist(std::vector<SbVec3f> &points, std::vector<int32_t> &commands, const struct bu_list *vhead,
	std::vector<float> *widths = NULL, Obol::TriMesh *fills = NULL)
{
    rt_vlist *vp = NULL;
    float width = 1.0f;
    bool inFill = false;
    std::array<SbVec3f, 3> fillPoints;
    size_t fillPointCount = 0;

    BU_LIST_EACH(vhead, vp, rt_vlist) {
	for (size_t i = 0; i < vp->nused; i++) {
	    if (fills) {
		const int command = vp->cmd[i];
		if (command == RT_VLIST_POLY_START || command == RT_VLIST_TRI_START) {
		    if (inFill) return false;
		    inFill = true;
		    fillPointCount = 0;
		    continue;
		}
		if (command == RT_VLIST_POLY_MOVE || command == RT_VLIST_POLY_DRAW ||
		    command == RT_VLIST_TRI_MOVE || command == RT_VLIST_TRI_DRAW ||
		    command == RT_VLIST_POLY_END || command == RT_VLIST_TRI_END) {
		    if (!inFill) return false;
		    const SbVec3f point(float(vp->pt[i][0]), float(vp->pt[i][1]), float(vp->pt[i][2]));
		    if (command == RT_VLIST_POLY_END || command == RT_VLIST_TRI_END) {
			/* librt triangulates annotation loops and repeats the first
			 * vertex at END. Never turn its internal edges into strokes. */
			if (fillPointCount != fillPoints.size() ||
			    !point.equals(fillPoints[0], SMALL_FASTF) ||
			    fills->positions.size() > UINT32_MAX - fillPoints.size())
			    return false;
			for (const SbVec3f &vertex : fillPoints) {
			    fills->indices.push_back(static_cast<uint32_t>(fills->positions.size()));
			    fills->positions.push_back(vertex);
			    fills->bounds.extendBy(vertex);
			}
			inFill = false;
		    } else {
			if (fillPointCount == fillPoints.size()) return false;
			fillPoints[fillPointCount++] = point;
		    }
		    continue;
		}
	    }
	    int cmd = -1;
	    switch (vp->cmd[i]) {
		case RT_VLIST_LINE_WIDTH:
		    width = static_cast<float>(vp->pt[i][0]);
		    break;
		case RT_VLIST_LINE_MOVE:
		case RT_VLIST_POLY_MOVE:
		case RT_VLIST_TRI_MOVE:
		    cmd = SoBRLVListShape::MOVE;
		    break;
		case RT_VLIST_LINE_DRAW:
		case RT_VLIST_POLY_DRAW:
		case RT_VLIST_POLY_END:
		case RT_VLIST_TRI_DRAW:
		case RT_VLIST_TRI_END:
		    cmd = SoBRLVListShape::DRAW;
		    break;
		case RT_VLIST_POINT_DRAW:
		    cmd = SoBRLVListShape::POINT;
		    break;
		default:
		    break;
	    }
	    if (cmd >= 0) {
		points.push_back(SbVec3f(static_cast<float>(vp->pt[i][0]),
					 static_cast<float>(vp->pt[i][1]),
					 static_cast<float>(vp->pt[i][2])));
		commands.push_back(cmd);
		if (widths && (!widths->empty() || !EQUAL(width, 1.0f))) {
		    if (widths->empty())
			widths->resize(points.size() - 1, 1.0f);
		    widths->push_back(width);
		}
	    }
	}
    }
    return !inFill;
}

/* Most rt_obj_plot implementations allocate from the process-global
 * rt_vlfree list, whose macros are explicitly non-parallel. */
static std::mutex database_source_rt_vlist_mutex;

int
plot_internal_to_vlist_geometry(
	std::vector<SbVec3f> &points,
	std::vector<int32_t> &commands,
	struct rt_db_internal *intern,
	const struct bg_tess_tol *ttol,
	const struct bn_tol *tol,
	std::optional<Obol::CadDisplayPlane> *displayPlane,
	std::vector<float> *widths, Obol::TriMesh *fills,
	std::vector<BObolAnnotationPlotRange> *annotationRanges)
{
    if (!intern)
	return -1;

    const rt_annot_internal *annotation = NULL;
    if (intern->idb_type == ID_ANNOT) {
	annotation = static_cast<const rt_annot_internal *>(intern->idb_ptr);
	RT_ANNOT_CK_MAGIC(annotation);
	/* SoBRLVListShape has no display-plane contract.  Rejecting this legacy
	 * path prevents display offsets from being mistaken for model units. */
	if (!(annotation->flags & RT_ANNOT_MODEL_SPACE) && !displayPlane)
	    return -1;
    }

    struct bu_list vhead;
    struct bu_list privateVlfree;
    BU_LIST_INIT(&vhead);
    BU_LIST_INIT(&privateVlfree);
    std::lock_guard<std::mutex> plotGuard(database_source_rt_vlist_mutex);
    const auto release = [annotation, &privateVlfree](bu_list *head) {
	if (annotation) {
	    RT_FREE_VLIST(&privateVlfree, head);
	    bg_vlist_cleanup(&privateVlfree);
	} else {
	    RT_FREE_VLIST(&rt_vlfree, head);
	}
    };
    std::unique_ptr<bu_list, decltype(release)> plotted(&vhead, release);
    int ret = 0;
    {
	BObolPerformanceTimer timer(BOBOL_PERF_PLOT_US);
	if (timer.active())
	    bobol_performance_counter_add(BOBOL_PERF_PLOT_CALLS, 1);
	if (annotation) {
	    if (annotationRanges)
		annotationRanges->clear();
	    ret = rt_annot_plot_with_styles_vlfree(&vhead, &privateVlfree,
		intern, ttol, annotationRanges ? capture_annotation_plot_range : NULL,
		annotationRanges);
	} else {
	    ret = rt_obj_plot(&vhead, intern, ttol, tol);
	}
    }
    if (ret >= 0) {
	BObolPerformanceTimer timer(BOBOL_PERF_VLIST_CONVERT_US);
	if (timer.active())
	    bobol_performance_counter_add(BOBOL_PERF_VLIST_CONVERT_CALLS, 1);
	if (!convert_vlist(points, commands, &vhead, widths, fills))
	    return -1;
	if (annotation) {
	    /* Keep screen offsets independent of model placement in retained CAD.
	     * The legacy vlist path was rejected before plotting. */
	    if (!(annotation->flags & RT_ANNOT_MODEL_SPACE)) {
		const SbVec3f anchor(float(annotation->V[X]), float(annotation->V[Y]),
		    float(annotation->V[Z]));
		Obol::CadDisplayPlane plane;
		plane.anchor = anchor;
		plane.pixelsPerUnit = RT_ANNOT_DISPLAY_PIXELS_PER_MM;
		*displayPlane = plane;
	    }
	}
	if (!points.empty())
	    bobol_performance_counter_add(BOBOL_PERF_VLIST_POINTS,
		static_cast<uint64_t>(points.size()));
    }
    return ret;
}

SoBRLVListShape *
vlist_from_bot_wireframe(const struct rt_bot_internal *bot)
{
    if (!bot || !bot->vertices || !bot->faces ||
	bot->num_vertices == 0 || bot->num_faces == 0 ||
	bot->num_faces > static_cast<size_t>(INT_MAX / 4))
	return NULL;
    RT_BOT_CK_MAGIC(bot);

    std::vector<SbVec3f> points;
    std::vector<int32_t> commands;
    points.reserve(bot->num_faces * 4);
    commands.reserve(bot->num_faces * 4);

    for (size_t i = 0; i < bot->num_faces; i++) {
	const int *face = &bot->faces[i * 3];
	if (face[0] < 0 || face[1] < 0 || face[2] < 0 ||
	    static_cast<size_t>(face[0]) >= bot->num_vertices ||
	    static_cast<size_t>(face[1]) >= bot->num_vertices ||
	    static_cast<size_t>(face[2]) >= bot->num_vertices)
	    continue;

	const fastf_t *p0 = &bot->vertices[face[0] * 3];
	const fastf_t *p1 = &bot->vertices[face[1] * 3];
	const fastf_t *p2 = &bot->vertices[face[2] * 3];

	points.push_back(SbVec3f(static_cast<float>(p0[X]),
				 static_cast<float>(p0[Y]),
				 static_cast<float>(p0[Z])));
	commands.push_back(SoBRLVListShape::MOVE);
	points.push_back(SbVec3f(static_cast<float>(p1[X]),
				 static_cast<float>(p1[Y]),
				 static_cast<float>(p1[Z])));
	commands.push_back(SoBRLVListShape::DRAW);
	points.push_back(SbVec3f(static_cast<float>(p2[X]),
				 static_cast<float>(p2[Y]),
				 static_cast<float>(p2[Z])));
	commands.push_back(SoBRLVListShape::DRAW);
	points.push_back(SbVec3f(static_cast<float>(p0[X]),
				 static_cast<float>(p0[Y]),
				 static_cast<float>(p0[Z])));
	commands.push_back(SoBRLVListShape::DRAW);
    }

    if (points.empty() || points.size() != commands.size())
	return NULL;

    bobol_performance_counter_add(BOBOL_PERF_VLIST_POINTS,
	static_cast<uint64_t>(points.size()));

    SoBRLVListShape *shape = new SoBRLVListShape;
    shape->setLineSet(points.data(), commands.data(),
		      static_cast<int>(points.size()));
    return shape;
}

int
cad_wire_part_geometry_from_line_set(const std::vector<SbVec3f> &points,
	const std::vector<int32_t> &commands, Obol::PartGeometryBuilder &geometry,
	const std::vector<float> *widths,
	const std::vector<BObolAnnotationPlotRange> *annotationRanges)
{
    const size_t count = std::min(points.size(), commands.size());
    if (!count || (widths && widths->size() != count))
	return 0;

    Obol::WireRep wire;
    wire.bounds.makeEmpty();
    wire.segmentPoints.reserve(count * 2u);
    wire.segmentIds.reserve(count);
    Obol::PointRep pointRep;
    pointRep.bounds.makeEmpty();
    pointRep.positions.reserve(count);
    pointRep.pointIds.reserve(count);
    bool haveLast = false;
    size_t lastIndex = 0;
    uint32_t segmentIndex = 0;
    size_t annotationRange = 0;
    Obol::WireStyle previousStyle;
    const auto sameStyle = [](const Obol::WireStyle &left,
	    const Obol::WireStyle &right) {
	return EQUAL(left.widthScale, right.widthScale) &&
	    left.colorValid == right.colorValid &&
	    (!left.colorValid || left.color == right.color) &&
	    left.patternValid == right.patternValid &&
	    (!left.patternValid ||
	     (left.linePattern == right.linePattern &&
	      left.linePatternFactor == right.linePatternFactor));
    };
    for (size_t i = 0; i < count; i++) {
	if (!std::isfinite(points[i][0]) || !std::isfinite(points[i][1]) ||
	    !std::isfinite(points[i][2])) {
	    if (getenv("BOBOL_DRAW_TIMING_VERBOSE"))
		bu_log("[obol-timing] rejected non-finite wire point %zu: "
		       "%.9g %.9g %.9g\n", i,
		       static_cast<double>(points[i][0]),
		       static_cast<double>(points[i][1]),
		       static_cast<double>(points[i][2]));
	    return 0;
	}
	const int command = commands[i];
	if (command == SoBRLVListShape::POINT) {
	    const SbVec3f &point = points[i];
	    pointRep.positions.push_back(point);
	    pointRep.pointIds.push_back(static_cast<uint32_t>(i));
	    pointRep.colorValid.push_back(0u);
	    pointRep.colors.push_back(SbColor(1.0f, 1.0f, 1.0f));
	    pointRep.scaleValid.push_back(0u);
	    pointRep.scales.push_back(0.0f);
	    pointRep.normalValid.push_back(0u);
	    pointRep.normals.push_back(SbVec3f(0.0f, 0.0f, 1.0f));
	    pointRep.bounds.extendBy(point);
	    continue;
	}
	if (command == SoBRLVListShape::MOVE) {
	    lastIndex = i;
	    haveLast = true;
	    continue;
	}
	if (command != SoBRLVListShape::DRAW || !haveLast)
	    continue;
	const SbVec3f &a = points[lastIndex];
	const SbVec3f &b = points[i];
	wire.segmentPoints.push_back(a);
	wire.segmentPoints.push_back(b);
	Obol::WireStyle style;
	style.widthScale = widths ? (*widths)[i] : 1.0f;
	if (!std::isfinite(style.widthScale) || style.widthScale <= 0.0f)
	    return 0;
	if (annotationRanges) {
	    while (annotationRange < annotationRanges->size() &&
		    segmentIndex >= (*annotationRanges)[annotationRange].firstLine +
			(*annotationRanges)[annotationRange].lineCount)
		annotationRange++;
	    if (annotationRange < annotationRanges->size()) {
		const BObolAnnotationPlotRange &range =
		    (*annotationRanges)[annotationRange];
		if (segmentIndex >= range.firstLine &&
			segmentIndex < range.firstLine + range.lineCount) {
		    style.colorValid = range.wireStyle.colorValid;
		    style.color = range.wireStyle.color;
		    style.patternValid = range.wireStyle.patternValid;
		    style.linePattern = range.wireStyle.linePattern;
		    style.linePatternFactor =
			range.wireStyle.linePatternFactor;
		}
	    }
	}
	if (!sameStyle(style, previousStyle)) {
	    wire.styleRuns.push_back({segmentIndex, style});
	    previousStyle = style;
	}
	wire.segmentIds.push_back(segmentIndex++);
	wire.bounds.extendBy(a);
	wire.bounds.extendBy(b);
	lastIndex = i;
    }
    if (wire.segmentPoints.empty() && pointRep.positions.empty())
	return 0;
    if (!wire.segmentPoints.empty())
	geometry.wire = std::move(wire);
    if (!pointRep.positions.empty())
	geometry.points = std::move(pointRep);
    return 1;
}

static void
apply_annotation_fill_styles(Obol::TriMesh &fills,
	const std::vector<BObolAnnotationPlotRange> &ranges)
{
    const auto sameStyle = [](const Obol::FillStyle &left,
	    const Obol::FillStyle &right) {
	return left.backgroundMask == right.backgroundMask &&
	    left.colorValid == right.colorValid &&
	    (!left.colorValid || left.color == right.color);
    };
    const auto appendStyle = [&](size_t firstTriangle,
	    const Obol::FillStyle &style, Obol::FillStyle &previous) {
	if (firstTriangle < fills.triangleCount() && !sameStyle(style, previous)) {
	    fills.styleRuns.push_back({firstTriangle, style});
	    previous = style;
	}
    };

    Obol::FillStyle previous;
    size_t coveredEnd = 0;
    for (const BObolAnnotationPlotRange &range : ranges) {
	if (!range.triangleCount || range.firstTriangle >= fills.triangleCount())
	    continue;
	if (range.firstTriangle > coveredEnd) {
	    const Obol::FillStyle defaultStyle;
	    appendStyle(coveredEnd, defaultStyle, previous);
	}
	appendStyle(range.firstTriangle, range.fillStyle, previous);
	const size_t available = fills.triangleCount() - range.firstTriangle;
	coveredEnd = std::max(coveredEnd, range.firstTriangle +
	    std::min(available, range.triangleCount));
    }
    if (coveredEnd < fills.triangleCount()) {
	const Obol::FillStyle defaultStyle;
	appendStyle(coveredEnd, defaultStyle, previous);
    }
}


struct compact_stream_lod_reuse_entry {
    struct bg_trimesh_pca_signature signature;
    std::array<int64_t, 3> bucket = {};
    fastf_t comparisonTolerance = VUNITIZE_TOL;
    bool signatureValid = false;
    uint64_t sampleFingerprint = 0;
    bool sampleFingerprintValid = false;
    struct directory *dp = NULL;
    std::string cacheKey;
    BObolSourceMeshRequest sourceMeshRequest;
    size_t vertexCount = 0;
    size_t faceCount = 0;
    unsigned char mode = 0;
    unsigned char orientation = 0;
};

struct realize_walk_data {
    realize_walk_data(void) :
	source(NULL),
	cache(NULL),
	revision(0),
	visited_leaves(0),
	realized_shapes(0),
	failed_shapes(0),
	compact_ordinal(0),
	compact_unsupported(0),
	compact_bounds_valid(FALSE),
	stream_sink(NULL),
	material_sweep(NULL),
	stream_lod_cached_representative_dp(NULL),
	stream_lod_cached_representative_valid(false)
    {
	compact_bounds.makeEmpty();
	RT_DB_INTERNAL_INIT(&stream_lod_cached_representative);
    }

    ~realize_walk_data(void)
    {
	if (stream_lod_cached_representative_valid)
	    rt_db_free_internal(&stream_lod_cached_representative);
    }

    SoBRLDatabaseSource *source;
    BObolDatabaseSourceRealizationCache *cache;
    uint32_t revision;
    size_t visited_leaves;
    int realized_shapes;
    int failed_shapes;
    SbString diagnostic;
    std::unique_ptr<BObolCompactInstanceIndex> compact_index;
    /* Optional worker->pump hand-off: when set, each completed compact
     * occurrence is pushed here as it is realized so the progressive pump can
     * stream geometry onto the standing compact root incrementally. */
    int compact_ordinal;
    int compact_unsupported;
    SbBox3f compact_bounds;
    SbBool compact_bounds_valid;
    BObolCompactOccurrenceStream *stream_sink;
    /* One cached path/material resolver per database walk.  Region-table
     * fallback must not re-import every combination for every occurrence. */
    void *material_sweep;
    std::unordered_set<std::string> compact_seen_instances;
    /* Online transformed-copy representatives for progressive streaming.
     * Keeping signatures and directory identities (not mesh arrays) preserves
     * first-leaf latency while bounding matching memory to one candidate plus
     * one temporarily re-imported representative. */
    std::vector<compact_stream_lod_reuse_entry> stream_lod_reuse;
    size_t stream_lod_asset_hits = 0;
    size_t stream_lod_pca_deferred = 0;
    size_t stream_lod_pca_evaluated = 0;
    size_t stream_lod_pca_reused = 0;
    /* One representative internal is sufficient for the normal transformed-
     * copy run.  Keeping that one import across adjacent candidates has the
     * same peak memory as the old candidate+temporary-representative pair,
     * but avoids rereading a multi-hundred-megabyte BoT for every duplicate.
     */
    struct directory *stream_lod_cached_representative_dp;
    struct rt_db_internal stream_lod_cached_representative;
    bool stream_lod_cached_representative_valid;
    size_t stream_lod_representative_imports = 0;
};

static void
realize_walk_extend_bounds(realize_walk_data *data, const SbBox3f &bounds)
{
    if (!data)
	return;

    if (bounds.isEmpty())
	return;

    data->compact_bounds.extendBy(bounds);
    data->compact_bounds_valid = TRUE;
}

static bool compact_stream_lod_transformed_reuse(
	realize_walk_data *data, struct db_i *dbip, struct directory *dp,
	const char *path, const std::string &cacheKey,
	const struct rt_bot_internal *bot,
	const BObolSourceMeshRequest &sourceMeshRequest);

/* Multiple view controllers may detach and realize the same database root at
 * the same time.  The persistent LoD asset map makes the second realization
 * cheap only after the first has published it; without single-flight
 * coordination both workers can import and PCA-match every large BoT in
 * parallel.  Serialize first-use progressive realization per database/root,
 * while unrelated roots and databases remain independent.  Weak entries keep
 * the registry bounded after a flight finishes. */
static std::shared_ptr<std::mutex>
compact_stream_lod_realization_mutex(const struct db_i *dbip,
	const char *treeName)
{
    struct registry_state {
	std::mutex mutex;
	std::unordered_map<std::string, std::weak_ptr<std::mutex>> entries;
	size_t acquisitions = 0;
    };
    /*
     * The global realization coordinator owns process-lifetime worker
     * threads.  A normal function-local registry destructor can therefore
     * run before the coordinator's destructor and race a final in-flight
     * lookup during shared-library shutdown.  This tiny, bounded registry is
     * deliberately process-lifetime storage; expired weak entries are still
     * scavenged during normal operation.
     */
    static registry_state *registry = new registry_state;

    std::string key = dbip && dbip->dbi_filename ?
	dbip->dbi_filename : "<memory>";
    key += '\n';
    key += treeName ? treeName : "";

    std::lock_guard<std::mutex> guard(registry->mutex);
    if ((++registry->acquisitions & 0xffu) == 0) {
	for (auto it = registry->entries.begin();
		it != registry->entries.end();) {
	    if (it->second.expired())
		it = registry->entries.erase(it);
	    else
		++it;
	}
    }
    const auto found = registry->entries.find(key);
    if (found != registry->entries.end()) {
	std::shared_ptr<std::mutex> mutex = found->second.lock();
	if (mutex)
	    return mutex;
    }
    std::shared_ptr<std::mutex> mutex = std::make_shared<std::mutex>();
    registry->entries[key] = mutex;
    return mutex;
}

/* Hand one just-realized occurrence to the progressive pump for incremental
 * streaming, if a sink is attached and the job has not been cancelled. */
static inline void
realize_walk_stream_push(struct realize_walk_data *data,
	const BObolCompactOccurrence &occurrence)
{
    if (data && data->stream_sink && occurrence.geometry &&
	!data->stream_sink->isCancelled())
	data->stream_sink->push(occurrence);
}

std::string
realize_walk_instance_identity(const struct db_tree_state *tsp,
	const struct db_full_path *pathp)
{
    std::string key;
    if (!tsp || !pathp)
	return key;
    const uint32_t version = 1;
    const int sofar = tsp->ts_sofar &
	(TS_SOFAR_MINUS | TS_SOFAR_INTER | TS_SOFAR_REGION);
    auto append = [&key](const void *data, size_t size) {
	key.append(static_cast<const char *>(data), size);
    };
    append(&version, sizeof(version));
    append(&pathp->fp_len, sizeof(pathp->fp_len));
    append(&sofar, sizeof(sofar));
    append(tsp->ts_mat, sizeof(tsp->ts_mat));
    for (size_t i = 0; i < pathp->fp_len; i++) {
	const struct directory *dp = pathp->fp_names ? pathp->fp_names[i] : NULL;
	const char *name = dp && dp->d_namep ? dp->d_namep : "";
	const size_t len = strlen(name) + 1;
	const int cinst = pathp->fp_cinst ?
	    DB_FULL_PATH_GET_COMB_INST(pathp, i) : 0;
	append(&len, sizeof(len));
	append(name, len);
	append(&cinst, sizeof(cinst));
    }
    return key;
}

static std::string
realize_walk_occurrence_identity(const struct db_full_path *pathp)
{
    std::string key;
    if (!pathp)
	return key;
    const uint32_t version = 1;
    auto append = [&key](const void *data, size_t size) {
	key.append(static_cast<const char *>(data), size);
    };
    append(&version, sizeof(version));
    append(&pathp->fp_len, sizeof(pathp->fp_len));
    for (size_t i = 0; i < pathp->fp_len; i++) {
	const struct directory *dp = pathp->fp_names ? pathp->fp_names[i] : NULL;
	const char *name = dp && dp->d_namep ? dp->d_namep : "";
	const size_t len = strlen(name) + 1;
	const int cinst = pathp->fp_cinst ?
	    DB_FULL_PATH_GET_COMB_INST(pathp, i) : 0;
	append(&len, sizeof(len));
	append(name, len);
	append(&cinst, sizeof(cinst));
    }
    return key;
}

static void
compact_apply_walk_identity(const SoBRLDatabaseSource *source,
    BObolCompactInstanceIndex &index,
    size_t previousEntryCount, const struct db_tree_state *tsp,
    const struct db_full_path *pathp, const std::string &walkIdentity)
{
    if (!tsp || !pathp || index.entries.size() <= previousEntryCount ||
	index.instances.empty())
	return;

    BObolCompactInstanceEntry &entry = index.entries.back();
    std::string occurrenceKey = walkIdentity;
    if (!occurrenceKey.empty()) {
	const SbString sourceKey = source_effective_instance_key(source);
	occurrenceKey.insert(0, sourceKey.getString(), sourceKey.getLength());
	const Obol::InstanceId instance =
	    Obol::CadIdBuilder::instanceId(occurrenceKey);
	entry.instance = instance;
	index.instances.back().instance = instance;
	char key[96] = {0};
	snprintf(key, sizeof(key), "compact:%016llx:%016llx",
	    static_cast<unsigned long long>(instance.w0),
	    static_cast<unsigned long long>(instance.w1));
	entry.instanceKey = key;
	entry.semantic.sourceInstanceKey = key;
    }
    entry.occurrenceIndex = pathp->fp_cinst && pathp->fp_len ?
	static_cast<uint32_t>(DB_FULL_PATH_GET_COMB_INST(pathp,
		pathp->fp_len - 1)) : 0;
    entry.booleanOperation = (tsp->ts_sofar & TS_SOFAR_MINUS) ?
	SoBRLDatabaseSource::BOOLEAN_SUBTRACT :
	((tsp->ts_sofar & TS_SOFAR_INTER) ?
	 SoBRLDatabaseSource::BOOLEAN_INTERSECT :
	 SoBRLDatabaseSource::BOOLEAN_UNION);
    Obol::InstanceRecord &record = index.instances.back().record;
    record.occurrenceIndex = entry.occurrenceIndex;
    record.boolOp = entry.booleanOperation ==
	SoBRLDatabaseSource::BOOLEAN_SUBTRACT ? 1 :
	(entry.booleanOperation == SoBRLDatabaseSource::BOOLEAN_INTERSECT ? 2 : 0);
}

/* Finalize occurrence identity and Boolean metadata before streaming, so the
 * live registry and completed index agree about which occurrence owns a payload. */
static inline void
realize_walk_stream_push_current(struct realize_walk_data *data,
	const BObolCompactOccurrence &input,
	const BObolCompactInstanceIndex &index, size_t previousEntryCount)
{
    if (index.entries.size() <= previousEntryCount)
	return;

    const BObolCompactInstanceEntry &entry = index.entries.back();
    BObolCompactOccurrence occurrence = input;
    occurrence.summary.path = entry.semantic.path;
    occurrence.summary.sourceName = entry.semantic.sourceName;
    occurrence.occurrenceIndex = entry.occurrenceIndex;
    occurrence.booleanOperation = entry.booleanOperation;
    realize_walk_stream_push(data, occurrence);
}

void
canonicalize_affine_tail(SbMatrix &matrix)
{
    /* BRL-CAD object and draw transforms are affine by contract.  Relative
     * frame calculations may nevertheless leave roundoff in the homogeneous
     * column; preserving that residue turns a valid CAD placement into a
     * projective matrix at the retained-scene validation boundary. */
    matrix[0][3] = 0.0f;
    matrix[1][3] = 0.0f;
    matrix[2][3] = 0.0f;
    matrix[3][3] = 1.0f;
}

SbMatrix
mat_to_sbmatrix(const mat_t mat)
{

    SbMatrix matrix(
	       static_cast<float>(mat[0]), static_cast<float>(mat[4]),
	       static_cast<float>(mat[8]), static_cast<float>(mat[12]),
	       static_cast<float>(mat[1]), static_cast<float>(mat[5]),
	       static_cast<float>(mat[9]), static_cast<float>(mat[13]),
	       static_cast<float>(mat[2]), static_cast<float>(mat[6]),
	       static_cast<float>(mat[10]), static_cast<float>(mat[14]),
	       static_cast<float>(mat[3]), static_cast<float>(mat[7]),
	       static_cast<float>(mat[11]), static_cast<float>(mat[15]));
    canonicalize_affine_tail(matrix);
    return matrix;
}

static std::string database_source_full_path_string(const SbString &path);

static SoSeparator *
realize_matrix_leaf_separator(const SbMatrix &matrix)
{
    SoSeparator *leaf = new SoSeparator;
    if (matrix.equals(SbMatrix::identity(), 0.0f))
	return leaf;

    SoMatrixTransform *transform = new SoMatrixTransform;
    transform->matrix = matrix;
    leaf->addChild(transform);
    return leaf;
}

static SoSeparator *
realize_instance_leaf_separator(const struct db_tree_state *tsp)
{
    return realize_matrix_leaf_separator(tsp ? mat_to_sbmatrix(tsp->ts_mat) :
	SbMatrix::identity());
}

/* The direct-leaf fast path imports the terminal primitive without walking
 * its parent combinations.  Preserve the path placement explicitly; semantic
 * bounds are already evaluated in model coordinates, and publishing local
 * geometry with an identity placement would put the representation outside
 * the camera selected from those bounds.  If the path cannot be resolved,
 * decline the optimization and let the ordinary tree walk diagnose it. */
static SbBool
database_source_path_matrix(struct db_i *dbip, const SbString &sourcePath,
	SbMatrix &matrix)
{
    matrix.makeIdentity();
    if (!dbip)
	return FALSE;

    const std::string fullPath =
	database_source_full_path_string(sourcePath);
    if (fullPath.empty())
	return FALSE;

    struct db_full_path path;
    db_full_path_init(&path);
    if (db_string_to_path(&path, dbip, fullPath.c_str()) != 0 ||
	path.fp_len == 0 || path.fp_len > static_cast<size_t>(INT_MAX)) {
	db_free_full_path(&path);
	return FALSE;
    }

    mat_t pathMatrix;
    MAT_IDN(pathMatrix);
    const int valid = db_path_to_mat(dbip, &path, pathMatrix,
	static_cast<int>(path.fp_len) - 1);
    db_free_full_path(&path);
    if (!valid)
	return FALSE;

    matrix = mat_to_sbmatrix(pathMatrix);
    return TRUE;
}

std::string
realize_geometry_cache_key(const struct directory *dp)
{
    return (dp && dp->d_namep) ? std::string(dp->d_namep) : std::string();
}

static void
set_walk_diagnostic(struct realize_walk_data *data,
		    const struct db_full_path *pathp,
		    const char *reason)
{
    if (!data || data->diagnostic.getLength() > 0)
	return;

    char *path = pathp ? db_path_to_string(pathp) : NULL;
    SbString msg;
    msg.sprintf("%s: %s", path ? path : "<unknown>", reason ? reason : "realization failed");
    data->diagnostic = msg;
    if (path)
	bu_free(path, "db_path_to_string");
}

const char *
primitive_type_label(const struct rt_db_internal *intern)
{
    if (!intern || !intern->idb_meth || !intern->idb_meth->ft_label[0])
	return "unknown";
    return intern->idb_meth->ft_label;
}

bool
primitive_is_annotation(int internalType, const char *typeLabel)
{
    if (internalType == ID_ANNOT)
	return true;
    return typeLabel && (BU_STR_EQUAL(typeLabel, "annot") ||
			 BU_STR_EQUAL(typeLabel, "annotation"));
}

/* Some database primitives do not have a finite shaded surface of their own.
 * They remain valid members of a shaded display, but must use their plotting
 * representation instead of making the entire aggregate mesh realization
 * fail.  A half-space is the important case: its infinite surface cannot be
 * tessellated as an isolated leaf. */
bool
primitive_uses_wire_in_mesh_mode(int internalType)
{
    return internalType == ID_HALF || internalType == ID_SKETCH ||
	   internalType == ID_ANNOT;
}

static uint32_t
internal_payload_magic(const struct rt_db_internal *intern)
{
    if (!intern || !intern->idb_ptr)
	return 0;
    return *((const uint32_t *)intern->idb_ptr);
}

bool
internal_payload_magic_valid(const struct rt_db_internal *intern)
{
    if (!intern || !intern->idb_ptr || !intern->idb_meth)
	return false;
    if (intern->idb_meth->magic != RT_FUNCTAB_MAGIC)
	return false;

    const uint32_t expected = intern->idb_meth->ft_internal_magic;
    if (!expected)
	return true;

    return internal_payload_magic(intern) == expected;
}

static struct rt_db_internal *
import_walk_leaf_internal(struct db_tree_state *tsp,
			  struct directory *dp,
			  struct owned_leaf_internal *handle)
{
    if (!handle || !tsp || !tsp->ts_dbip || !dp)
	return NULL;

    if (rt_db_get_internal(&handle->local, dp, tsp->ts_dbip, NULL) < 0)
	return NULL;

    /* db_walk_tree_leaf_instances deliberately has not imported this leaf.
     * This is the one owned primitive import for the occurrence.  Record
     * ownership before validation so even a malformed payload is released. */
    handle->ownsLocal = true;
    if (!internal_payload_magic_valid(&handle->local))
	return NULL;

    handle->intern = &handle->local;
    return handle->intern;
}

static void
set_leaf_import_diagnostic(struct realize_walk_data *data,
			   const struct db_full_path *pathp,
			   const struct rt_db_internal *intern)
{
    if (!data)
	return;

    const char *typeLabel = primitive_type_label(intern);
    char reason[256] = {0};
    if (intern && intern->idb_ptr && intern->idb_meth &&
	intern->idb_meth->ft_internal_magic) {
	snprintf(reason, sizeof(reason),
		 "invalid primitive payload for type '%s' (magic 0x%08x, expected 0x%08x)",
		 typeLabel,
		 (unsigned int)internal_payload_magic(intern),
		 (unsigned int)intern->idb_meth->ft_internal_magic);
    } else {
	snprintf(reason, sizeof(reason),
		 "primitive import failed or returned an invalid payload for type '%s'",
		 typeLabel);
    }
    set_walk_diagnostic(data, pathp, reason);
}

static void
assign_annotation_record(SoBRLVListShape *shape,
			 const struct rt_annot_internal *annot)
{
    if (!shape || !annot)
	return;

    RT_ANNOT_CK_MAGIC(annot);

    shape->sourceType = "annotation";
    shape->geometryKind = "annotation";
    shape->annotationBasePoint = SbVec3f(
				     static_cast<float>(annot->V[X]),
				     static_cast<float>(annot->V[Y]),
				     static_cast<float>(annot->V[Z]));

    const int pointCount = (annot->vert_count > static_cast<size_t>(INT_MAX)) ?
			   INT_MAX : static_cast<int>(annot->vert_count);
    if (pointCount > 0 && annot->verts) {
	std::vector<double> points(static_cast<size_t>(pointCount) * 3);
	for (int i = 0; i < pointCount; i++) {
	    const size_t offset = static_cast<size_t>(i) * 3;
	    points[offset + 0] = annot->verts[i][X];
	    points[offset + 1] = annot->verts[i][Y];
	    points[offset + 2] = 0.0;
	}
	shape->setPreciseAnnotationPoints(points.data(), pointCount);
    } else {
	shape->setPreciseAnnotationPoints(NULL, 0);
    }

    const int segmentCount = (annot->ant.count > static_cast<size_t>(INT_MAX)) ?
			     INT_MAX : static_cast<int>(annot->ant.count);
    shape->annotationSegmentTextValid.setNum(segmentCount);
    shape->annotationSegmentKind.setNum(segmentCount);
    shape->annotationSegmentStart.setNum(segmentCount);
    shape->annotationSegmentEnd.setNum(segmentCount);
    shape->annotationTextRefPoint.setNum(segmentCount);
    shape->annotationText.setNum(segmentCount);

    for (int i = 0; i < segmentCount; i++) {
	shape->annotationSegmentTextValid.set1Value(i, FALSE);
	shape->annotationSegmentKind.set1Value(i,
					       SoBRLVListShape::ANNOTATION_SEGMENT_NONE);
	shape->annotationSegmentStart.set1Value(i, 0);
	shape->annotationSegmentEnd.set1Value(i, 0);
	shape->annotationTextRefPoint.set1Value(i, 0);
	shape->annotationText.set1Value(i, "");

	const uint32_t *magic = annot->ant.segments ?
				static_cast<const uint32_t *>(annot->ant.segments[i]) : NULL;
	if (!magic)
	    continue;

	switch (*magic) {
	    case CURVE_LSEG_MAGIC: {
		const struct line_seg *lsg =
			reinterpret_cast<const struct line_seg *>(magic);
		shape->annotationSegmentKind.set1Value(i,
						       SoBRLVListShape::ANNOTATION_SEGMENT_LINE);
		shape->annotationSegmentStart.set1Value(i, lsg->start);
		shape->annotationSegmentEnd.set1Value(i, lsg->end);
		break;
	    }
	    case ANN_TSEG_MAGIC: {
		const struct txt_seg *tsg =
			reinterpret_cast<const struct txt_seg *>(magic);
		const char *label = BU_VLS_IS_INITIALIZED(&tsg->label) ?
				    bu_vls_cstr(&tsg->label) : "";
		shape->annotationSegmentKind.set1Value(i,
						       SoBRLVListShape::ANNOTATION_SEGMENT_TEXT);
		shape->annotationTextRefPoint.set1Value(i, tsg->ref_pt);
		shape->annotationText.set1Value(i, label ? label : "");
		shape->annotationSegmentTextValid.set1Value(i,
			(label && label[0]) ? TRUE : FALSE);
		break;
	    }
	    default:
		break;
	}
    }
}

static void
free_annotation_record_copy(struct rt_annot_internal *annot)
{
    if (!annot)
	return;

    struct rt_db_internal intern;
    RT_DB_INTERNAL_INIT(&intern);
    intern.idb_major_type = DB5_MAJORTYPE_BRLCAD;
    intern.idb_type = ID_ANNOT;
    intern.idb_meth = &OBJ[ID_ANNOT];
    intern.idb_ptr = annot;
    rt_db_free_internal(&intern);
}


union tree *
    make_nop_tree(void)
{
    union tree *tp = NULL;
    BU_GET(tp, union tree);
    RT_TREE_INIT(tp);
    tp->tr_op = OP_NOP;
    return tp;
}

static void
material_object_add_properties(SoBRLMaterialObject *object,
			       const char *group,
			       const struct bu_attribute_value_set *properties)
{
    const struct bu_attribute_value_pair *avpp = NULL;

    if (!object || !properties)
	return;

    for (BU_AVS_FOR(avpp, properties))
	object->addProperty(group, avpp->name, avpp->value);
}

static SoBRLMaterialObject *
material_object_from_internal(struct rt_material_internal *material)
{
    if (!material)
	return NULL;
    RT_CHECK_MATERIAL(material);

    SoBRLMaterialObject *object = new SoBRLMaterialObject;
    object->materialName = bu_vls_cstr(&material->name);
    object->parentName = bu_vls_cstr(&material->parent);
    object->materialSource = bu_vls_cstr(&material->source);
    material_object_add_properties(object, "physical",
				   &material->physicalProperties);
    material_object_add_properties(object, "mechanical",
				   &material->mechanicalProperties);
    material_object_add_properties(object, "optical",
				   &material->opticalProperties);
    material_object_add_properties(object, "thermal",
				   &material->thermalProperties);
    return object;
}

static void
assign_material_identity(SoBRLMaterialObject *object,
			 const char *path,
			 const char *sourceName,
			 const char *sourceType,
			 uint32_t sourceId)
{
    if (!object)
	return;

    object->sourcePath = path ? path : "";
    object->sourceName = sourceName ? sourceName : "";
    object->sourceType = sourceType ? sourceType : "";
    object->sourceId = sourceId;
}

SoBRLVListShape *
vlist_from_plot_internal(struct rt_db_internal *intern,
			 const SoBRLDatabaseSource *source,
			 const struct bg_tess_tol *plotTtol,
			 const struct bn_tol *plotTol)
{
    if (!internal_payload_magic_valid(intern))
	return NULL;
    if (!intern->idb_meth || !intern->idb_meth->ft_plot)
	return NULL;

    struct rt_annot_internal *annotation = NULL;
    if (primitive_is_annotation(intern->idb_type, primitive_type_label(intern))) {
	struct rt_annot_internal *annot =
		static_cast<struct rt_annot_internal *>(intern->idb_ptr);
	RT_ANNOT_CK_MAGIC(annot);
	annotation = rt_copy_annot(annot);
    }

    std::unique_ptr<rt_annot_internal, decltype(&free_annotation_record_copy)> annotationOwner(
	annotation, free_annotation_record_copy);
    struct bg_tess_tol ttol = plotTtol ? *plotTtol : source_tess_tol(source);
    struct bn_tol tol = BN_TOL_INIT_TOL;
    if (plotTol)
	tol = *plotTol;
    std::vector<SbVec3f> points;
    std::vector<int32_t> commands;
    const int ret = plot_internal_to_vlist_geometry(points, commands,
	intern, &ttol, &tol);
    if (ret < 0) {
	return NULL;
    }

    if (points.empty() || points.size() != commands.size()) {
	return NULL;
    }

    SoBRLVListShape *shape = new SoBRLVListShape;
    SbModernUtils::SoNodeRef prepared(shape);
    shape->setLineSet(points.data(), commands.data(),
		      static_cast<int>(points.size()));
    assign_annotation_record(shape, annotation);
    prepared.release()->unrefNoDelete();
    return shape;
}

int
cad_wire_part_geometry_from_plot_internal(struct rt_db_internal *intern,
	const SoBRLDatabaseSource *source, Obol::PartGeometryBuilder &geometry)
{
    if (!internal_payload_magic_valid(intern) || !intern->idb_meth ||
	!intern->idb_meth->ft_plot)
	return 0;

    struct bg_tess_tol ttol = source_tess_tol(source);
    struct bn_tol tol = BN_TOL_INIT_TOL;
    std::vector<SbVec3f> points;
    std::vector<int32_t> commands;
    std::vector<float> widths;
    std::vector<BObolAnnotationPlotRange> annotationRanges;
    Obol::TriMesh fills;
    if (plot_internal_to_vlist_geometry(points, commands, intern,
	    &ttol, &tol, &geometry.displayPlane, &widths,
	    intern->idb_type == ID_ANNOT ? &fills : NULL,
	    intern->idb_type == ID_ANNOT ? &annotationRanges : NULL) < 0)
	return 0;
    if (!points.empty() && !cad_wire_part_geometry_from_line_set(points, commands, geometry,
	    widths.empty() ? NULL : &widths,
	    annotationRanges.empty() ? NULL : &annotationRanges))
	return 0;
    if (!fills.indices.empty()) {
	apply_annotation_fill_styles(fills, annotationRanges);
	geometry.shaded = std::move(fills);
	geometry.shadedIsFill = true;
    }
    return geometry.wire || geometry.points || geometry.shaded;
}

static double
cad_wire_point_segment_distance_squared(const SbVec3f &point,
	const SbVec3f &start, const SbVec3f &end)
{
    const SbVec3f delta = end - start;
    const double lengthSquared = static_cast<double>(delta.sqrLength());
    if (!(lengthSquared > 0.0))
	return static_cast<double>((point - start).sqrLength());
    double t = static_cast<double>((point - start).dot(delta)) /
	lengthSquared;
    t = std::max(0.0, std::min(1.0, t));
    const SbVec3f nearest = start + delta * static_cast<float>(t);
    return static_cast<double>((point - nearest).sqrLength());
}

static std::vector<size_t>
cad_wire_simplify_polyline(const std::vector<SbVec3f> &points,
	size_t first, size_t count, double tolerance)
{
    std::vector<size_t> result;
    if (count < 3 || !(tolerance > 0.0)) {
	result.resize(count);
	std::iota(result.begin(), result.end(), first);
	return result;
    }
    std::vector<unsigned char> keep(count, 0);
    keep.front() = 1;
    keep.back() = 1;
    std::vector<std::pair<size_t, size_t>> work;
    work.emplace_back(first, first + count - 1);
    const double toleranceSquared = tolerance * tolerance;
    while (!work.empty()) {
	const std::pair<size_t, size_t> range = work.back();
	work.pop_back();
	double maximum = toleranceSquared;
	size_t split = range.first;
	for (size_t i = range.first + 1; i < range.second; ++i) {
	    const double distance = cad_wire_point_segment_distance_squared(
		points[i], points[range.first], points[range.second]);
	    if (distance > maximum) {
		maximum = distance;
		split = i;
	    }
	}
	if (split != range.first) {
	    keep[split - first] = 1;
	    if (split > range.first + 1)
		work.emplace_back(range.first, split);
	    if (range.second > split + 1)
		work.emplace_back(split, range.second);
	}
    }
    result.reserve(count);
    for (size_t i = 0; i < keep.size(); ++i)
	if (keep[i])
	    result.push_back(first + i);
    return result;
}

struct cad_wire_curve_range {
    size_t first;
    size_t count;
};

static bool
cad_wire_level_equal(const std::vector<SbVec3f> &leftPoints,
	const std::vector<uint32_t> &leftIds,
	const std::vector<SbVec3f> &rightPoints,
	const std::vector<uint32_t> &rightIds)
{
    if (leftPoints.size() != rightPoints.size() || leftIds != rightIds)
	return false;
    for (size_t i = 0; i < leftPoints.size(); ++i)
	if (leftPoints[i] != rightPoints[i])
	    return false;
    return true;
}

int
cad_progressive_wire_part_geometry_from_provider(
    struct rt_db_internal *intern, const SoBRLDatabaseSource *source,
    Obol::PartGeometryBuilder &geometry)
{
    if (!source_mesh_lod_active(source) ||
	!internal_payload_magic_valid(intern) || !intern->idb_meth ||
	!intern->idb_meth->ft_wireframe_line_set)
	return 0;

    struct rt_primitive_lod_realization realization;
    memset(&realization, 0, sizeof(realization));
    const struct bg_tess_tol ttol = source_tess_tol(source);
    const struct bn_tol tol = BN_TOL_INIT_TOL;
    const int ret = intern->idb_meth->ft_wireframe_line_set(
	&realization, intern, &ttol, &tol);
    if (ret < 0 || !realization.has_line_set ||
	!realization.line_points || !realization.line_count) {
	primitive_realization_line_set_free(&realization);
	return 0;
    }

    size_t curve_count = 0;
    for (size_t i = 0; i < realization.line_count; ++i) {
	const int command = realization.line_commands ?
	    realization.line_commands[i] : RT_PRIMITIVE_LINE_DRAW;
	if (command == RT_PRIMITIVE_LINE_MOVE)
	    curve_count++;
    }
    if (!curve_count && realization.line_count)
	curve_count = 1;

    std::vector<SbVec3f> points;
    std::vector<cad_wire_curve_range> curves;
    points.reserve(realization.line_count);
    curves.reserve(curve_count);
    for (size_t i = 0; i < realization.line_count; ++i) {
	const int command = realization.line_commands ?
	    realization.line_commands[i] : RT_PRIMITIVE_LINE_DRAW;
	const SbVec3f point(
	    static_cast<float>(realization.line_points[i][X]),
	    static_cast<float>(realization.line_points[i][Y]),
	    static_cast<float>(realization.line_points[i][Z]));
	if (!std::isfinite(point[0]) || !std::isfinite(point[1]) ||
	    !std::isfinite(point[2])) {
	    if (getenv("BOBOL_DRAW_TIMING_VERBOSE"))
		bu_log("[obol-timing] progressive wire provider returned "
		       "non-finite point %zu: %.17g %.17g %.17g\n", i,
		       static_cast<double>(realization.line_points[i][X]),
		       static_cast<double>(realization.line_points[i][Y]),
		       static_cast<double>(realization.line_points[i][Z]));
	    primitive_realization_line_set_free(&realization);
	    return 0;
	}
	if (command == RT_PRIMITIVE_LINE_MOVE || curves.empty())
	    curves.push_back({points.size(), 0});
	const cad_wire_curve_range &curve = curves.back();
	if (!curve.count || points[curve.first + curve.count - 1] != point) {
	    points.push_back(point);
	    curves.back().count++;
	}
    }
    primitive_realization_line_set_free(&realization);
    curves.erase(std::remove_if(curves.begin(), curves.end(),
	[](const cad_wire_curve_range &curve) { return curve.count < 2; }),
	curves.end());
    if (curves.empty())
	return 0;

    Obol::WireRep wire;
    wire.bounds.makeEmpty();
    for (const cad_wire_curve_range &curve : curves)
	for (size_t i = curve.first; i < curve.first + curve.count; ++i)
	    wire.bounds.extendBy(points[i]);
    if (wire.bounds.isEmpty())
	return 0;

    std::vector<SbVec3f> previousPoints;
    std::vector<uint32_t> previousIds;
    uint32_t previousFirst = 0;
    uint32_t previousCount = 0;
    wire.progressiveCuts.resize(BOBOL_MESH_LOD_CUT_COUNT_MAX);
    const int final_level = BOBOL_MESH_LOD_CUT_COUNT_MAX - 1;
    for (int level = 0; level < BOBOL_MESH_LOD_CUT_COUNT_MAX; ++level) {
	std::vector<SbVec3f> levelPoints;
	std::vector<uint32_t> levelIds;
	bool level_exact = true;
	for (size_t curveIndex = 0; curveIndex < curves.size(); ++curveIndex) {
	    const cad_wire_curve_range &curve = curves[curveIndex];
	    SbBox3f curveBounds;
	    curveBounds.makeEmpty();
	    for (size_t i = curve.first; i < curve.first + curve.count; ++i)
		curveBounds.extendBy(points[i]);
	    const SbVec3f extent = curveBounds.getMax() - curveBounds.getMin();
	    const double diagonal = sqrt(static_cast<double>(extent.sqrLength()));
	    const double tolerance = level == final_level ? 0.0 :
		ldexp(diagonal, -level - 2);
	    const std::vector<size_t> selected =
		cad_wire_simplify_polyline(points, curve.first, curve.count,
		    tolerance);
	    if (selected.size() != curve.count)
		level_exact = false;
	    else {
		for (size_t i = 0; i < selected.size(); ++i) {
		    if (selected[i] != curve.first + i) {
			level_exact = false;
			break;
		    }
		}
	    }
	    for (size_t i = 1; i < selected.size(); ++i) {
		levelPoints.push_back(points[selected[i - 1]]);
		levelPoints.push_back(points[selected[i]]);
		levelIds.push_back(static_cast<uint32_t>(
		    std::min<size_t>(curveIndex, UINT32_MAX)));
	    }
	}
	if (levelPoints.size() / 2 > UINT32_MAX ||
	    wire.segmentCount() > UINT32_MAX - levelPoints.size() / 2)
	    return 0;
	wire.progressiveCuts[level].maximumNormalizedError =
	    (level == final_level || level_exact) ?
	    0.0f : std::ldexp(1.0f, -static_cast<int>(level) - 2);
	uint32_t current_first = previousFirst;
	uint32_t current_count = previousCount;
	if (level > 0 && cad_wire_level_equal(levelPoints, levelIds,
		previousPoints, previousIds)) {
	    wire.progressiveCuts[level].segmentFirst = previousFirst;
	    wire.progressiveCuts[level].segmentCount = previousCount;
	} else {
	    current_first = static_cast<uint32_t>(wire.segmentCount());
	    current_count = static_cast<uint32_t>(levelPoints.size() / 2);
	    wire.segmentPoints.insert(wire.segmentPoints.end(),
		levelPoints.begin(), levelPoints.end());
	    wire.segmentIds.insert(wire.segmentIds.end(),
		levelIds.begin(), levelIds.end());
	    wire.progressiveCuts[level].segmentFirst = current_first;
	    wire.progressiveCuts[level].segmentCount = current_count;
	    previousPoints = std::move(levelPoints);
	    previousIds = std::move(levelIds);
	    previousFirst = current_first;
	    previousCount = current_count;
	}
	if (level_exact) {
	    for (int remaining = level + 1;
		 remaining < BOBOL_MESH_LOD_CUT_COUNT_MAX; ++remaining) {
		wire.progressiveCuts[remaining].segmentFirst = current_first;
		wire.progressiveCuts[remaining].segmentCount = current_count;
		wire.progressiveCuts[remaining].maximumNormalizedError = 0.0f;
	    }
	    break;
	}
    }
    wire.progressiveMinimumCut = 0;
    wire.progressiveResidentCut = final_level;
    wire.progressiveQuantizationMinimum = wire.bounds.getMin();
    wire.progressiveQuantizationMaximum = wire.bounds.getMax();
    geometry.wire = std::move(wire);
    return 1;
}


SoBRLVListShape *
vlist_from_lod_realization_internal(struct rt_db_internal *intern,
				    const SoBRLDatabaseSource *source,
				    const SbBox3f &localBounds,
				    const struct bn_tol *plotTol)
{
    if (!source_csg_lod_active(source) || !internal_payload_magic_valid(intern))
	return NULL;
    if (!intern->idb_meth || !intern->idb_meth->ft_lod_realize)
	return NULL;
    if (intern->idb_type == ID_BOT || intern->idb_type == ID_MATERIAL)
	return NULL;

    struct rt_primitive_lod_realization realization;
    memset(&realization, 0, sizeof(realization));

    struct bv_view_info viewInfo;
    source_view_info(&viewInfo, source);

    struct bn_tol tol = BN_TOL_INIT_TOL;
    if (plotTol)
	tol = *plotTol;

    const fastf_t solidSize = source_lod_solid_size(source, localBounds);
    const int ret = intern->idb_meth->ft_lod_realize(&realization, intern,
	&tol, &viewInfo, solidSize);
    if (ret < 0 || !realization.has_line_set ||
	(realization.line_count && !realization.line_points)) {
	primitive_realization_line_set_free(&realization);
	return NULL;
    }

    return vlist_from_primitive_realization_line_set(&realization, "line");
}

int
cad_wire_part_geometry_from_lod_realization_internal(
	struct rt_db_internal *intern, const SoBRLDatabaseSource *source,
	const SbBox3f &localBounds, Obol::PartGeometryBuilder &geometry,
	bool *viewDependentCsgGeometry)
{
    if (viewDependentCsgGeometry)
	*viewDependentCsgGeometry = false;
    if (cad_progressive_wire_part_geometry_from_provider(
	    intern, source, geometry))
	return 1;
    if (!source_csg_lod_active(source) || !internal_payload_magic_valid(intern)
	|| !intern->idb_meth || !intern->idb_meth->ft_lod_realize ||
	intern->idb_type == ID_BOT || intern->idb_type == ID_MATERIAL)
	return 0;

    struct rt_primitive_lod_realization realization;
    memset(&realization, 0, sizeof(realization));
    struct bv_view_info viewInfo;
    source_view_info(&viewInfo, source);
    struct bn_tol tol = BN_TOL_INIT_TOL;
    const fastf_t solidSize = source_lod_solid_size(source, localBounds);
    const int ret = intern->idb_meth->ft_lod_realize(&realization, intern,
	&tol, &viewInfo, solidSize);
    if (ret < 0 || !realization.has_line_set ||
	(realization.line_count && !realization.line_points)) {
	primitive_realization_line_set_free(&realization);
	return 0;
    }

    std::vector<SbVec3f> points;
    std::vector<int32_t> commands;
    points.reserve(realization.line_count);
    commands.reserve(realization.line_count);
    for (size_t i = 0; i < realization.line_count; i++) {
	const int32_t command = primitive_realization_command_to_vlist_command(
	    realization.line_commands ? realization.line_commands[i] :
	    RT_PRIMITIVE_LINE_DRAW);
	if (command < 0) {
	    primitive_realization_line_set_free(&realization);
	    return 0;
	}
	points.push_back(SbVec3f(
	    static_cast<float>(realization.line_points[i][X]),
	    static_cast<float>(realization.line_points[i][Y]),
	    static_cast<float>(realization.line_points[i][Z])));
	commands.push_back(command);
    }
    primitive_realization_line_set_free(&realization);
    const int converted = cad_wire_part_geometry_from_line_set(points,
	commands, geometry);
    if (converted && viewDependentCsgGeometry)
	*viewDependentCsgGeometry = true;
    return converted;
}

/* A wireframe BoT intentionally keeps a mesh/PoP payload so its active prefix
 * can drive both shaded and wire presentation.  Other wireframe primitives
 * require their plotted/LoD line representation; accepting a shaded cache
 * entry merely because it is resident makes output depend on which mode was
 * drawn first. */
static bool
source_cached_mesh_matches_presentation(
	const SoBRLDatabaseSource *source, const struct directory *dp)
{
    if (!source || source_record_draw_mode(source) != BOBOL_LOD_DRAW_WIRE)
	return true;
    return dp && dp->d_minor_type == DB5_MINORTYPE_BRLCAD_BOT;
}

static bool
source_cached_wire_matches_mesh_presentation(
	const SoBRLDatabaseSource *source, const char *sourceType,
	const char *geometryKind)
{
    if (!source)
	return true;
    if (source_record_draw_mode(source) == BOBOL_LOD_DRAW_WIRE) {
	/*
	 * A wireframe BoT is still a view-managed triangle mesh: its active
	 * PoP prefix supplies the edges.  A persistent plotted-vlist cache may
	 * coexist with the mesh cache after a cold run, but accepting that
	 * vlist during the authoritative warm walk discards the source-mesh
	 * request.  The warm manifest initially starts PoP correctly, then final
	 * adoption replaces it with non-LoD wire geometry and strands the view
	 * at whichever prefixes happened to arrive first.
	 *
	 * Reject BoT wire caches whenever this is the mesh-role wire
	 * presentation.  The view-LoD enable bits describe whether the current
	 * controller will vary the prefix; they are not geometry identity and
	 * are deliberately unset on some detached realization workers.  Using
	 * them here made cache arbitration differ between cold and warm walks:
	 * the worker accepted a plotted BoT vlist, discarded the source request,
	 * and its authoritative handoff replaced the live PoP-backed entry.
	 *
	 * A below-threshold BoT still belongs on the mesh path: it simply keeps
	 * its complete triangle payload and derives wire edges from that payload.
	 * Other wire primitives retain their authored/evaluated line geometry.
	 */
	if (sourceType && BU_STR_EQUAL(sourceType, "bot"))
	    return false;
	return true;
    }
    if ((geometryKind && (strstr(geometryKind, "point") ||
	    BU_STR_EQUAL(geometryKind, "annotation"))) ||
	(sourceType && (BU_STR_EQUAL(sourceType, "half") ||
	    BU_STR_EQUAL(sourceType, "sketch") ||
	    BU_STR_EQUAL(sourceType, "annot") ||
	    BU_STR_EQUAL(sourceType, "annotation"))))
	return true;
    return false;
}


static union tree *
    realize_leaf(struct db_tree_state *tsp,
		 const struct db_full_path *pathp,
		 struct directory *dp,
		 void *client_data)
{
    struct realize_walk_data *data = static_cast<struct realize_walk_data *>(client_data);
    if (!data || !data->source || !pathp || !tsp || !tsp->ts_dbip ||
	!dp)
	return TREE_NULL;
    data->visited_leaves++;

    /* A streaming realization that has been cancelled stops tessellating the
     * remaining leaves promptly; the partial result is discarded by the pump. */
    if (data->stream_sink && data->stream_sink->isCancelled())
	return make_nop_tree();

    BObolDrawingPath drawing(*tsp, *pathp,
	static_cast<BObolMaterialColorSweep *>(data->material_sweep));
    tsp = &drawing.state;
    pathp = &drawing.path;

    std::string walkOccurrenceIdentity;
    if (data->compact_index) {
	const std::string identity = realize_walk_instance_identity(tsp, pathp);
	if (identity.empty()) {
	    data->compact_unsupported = 1;
	    return TREE_NULL;
	}
	if (!data->compact_seen_instances.insert(identity).second)
	    return make_nop_tree();
	walkOccurrenceIdentity = realize_walk_occurrence_identity(pathp);
    }

    /*
     * The compact path is the normal aggregate publication path.  Build its
     * immutable Obol geometry directly rather than allocating a Coin vlist
     * carrier and immediately converting it again below.
     */
    if (data->compact_index) {
	SbBox3f cacheBounds;
	std::string cacheKey = realize_geometry_cache_key(dp);
	source_lod_cache_key_append(cacheKey, data->source, cacheBounds,
	    dp->d_minor_type == DB5_MINORTYPE_BRLCAD_BREP);
	const BObolCachedPartGeometry *cachedCad =
	    find_wire_cad_geometry_any(data->cache, cacheKey);
	std::shared_ptr<const Obol::PartGeometry> cadGeometry = cachedCad ?
	    cachedCad->geometry : std::shared_ptr<const Obol::PartGeometry>();
	bool viewDependentCsgGeometry = cachedCad ?
	    cachedCad->viewDependentCsgGeometry : false;
	bobol_performance_counter_add(cadGeometry ?
	    BOBOL_PERF_WIRE_CACHE_HITS : BOBOL_PERF_WIRE_CACHE_MISSES, 1);
	const char *typeLabel = cachedCad && !cachedCad->sourceType.empty() ?
	    cachedCad->sourceType.c_str() : (cadGeometry ? "wire" : NULL);
	const char *geometryKind = cachedCad && !cachedCad->geometryKind.empty() ?
	    cachedCad->geometryKind.c_str() : "line";
	if (!cadGeometry) {
	    owned_leaf_internal validInternal;
	    struct rt_db_internal *localIntern =
		import_walk_leaf_internal(tsp, dp, &validInternal);
	    if (!localIntern) {
		data->failed_shapes++;
		set_leaf_import_diagnostic(data, pathp,
			validInternal.ownsLocal ? &validInternal.local : NULL);
		return TREE_NULL;
	    }

	    typeLabel = primitive_type_label(localIntern);
	    SbBox3f localBounds;
	    if (source_view_lod_active(data->source))
		(void)local_bounds_from_internal(localIntern, localBounds);
	    if (localIntern->idb_type == ID_MATERIAL) {
		SoBRLMaterialObject *materialObject = material_object_from_internal(
		    static_cast<struct rt_material_internal *>(localIntern->idb_ptr));
		if (!materialObject) {
		    data->failed_shapes++;
		    set_walk_diagnostic(data, pathp,
			"material object realization failed");
		    return TREE_NULL;
		}
		char *path = db_path_to_string(pathp);
		SoSeparator *leaf = new SoSeparator;
		assign_material_identity(materialObject, path, dp->d_namep,
		    typeLabel, data->revision);
		leaf->addChild(materialObject);
		database_source_add_realized_child(data->source, leaf);
		data->realized_shapes++;
		if (path)
		    bu_free(path, "db_path_to_string");
		return make_nop_tree();
	    }

	    Obol::PartGeometryBuilder generated;
	    viewDependentCsgGeometry = false;
	    int generatedGeometry = localIntern->idb_type == ID_BOT ?
		cad_wire_part_geometry_from_bot(
		    static_cast<const struct rt_bot_internal *>(localIntern->idb_ptr),
		    generated) : cad_wire_part_geometry_from_lod_realization_internal(
			localIntern, data->source, localBounds, generated,
			&viewDependentCsgGeometry);
	    if (!generatedGeometry)
		generatedGeometry = cad_wire_part_geometry_from_plot_internal(
		    localIntern, data->source, generated);
	    if (!generatedGeometry) {
		char reason[256] = {0};
		data->failed_shapes++;
		snprintf(reason, sizeof(reason),
		    "wireframe plot produced no usable geometry for primitive type '%s'",
		    typeLabel ? typeLabel : "");
		set_walk_diagnostic(data, pathp, reason);
		return TREE_NULL;
	    }
	    if (primitive_is_annotation(localIntern->idb_type, typeLabel)) {
		typeLabel = "annotation";
		geometryKind = "annotation";
	    }
	    cadGeometry = data->cache->storeWireCadGeometry(cacheKey,
		std::move(generated), typeLabel, geometryKind,
		localBounds.isEmpty() ? NULL : &localBounds, false, NULL,
		viewDependentCsgGeometry);
	}

	char *path = db_path_to_string(pathp);
	compact_occurrence_build input;
	input.occurrence.geometry = cadGeometry;
	input.occurrence.viewDependentCsgGeometry =
	    viewDependentCsgGeometry ? TRUE : FALSE;
	input.occurrence.localTransform = mat_to_sbmatrix(tsp->ts_mat);
	input.occurrence.summary = compact_occurrence_database_summary(
	    data->source, tsp, pathp, path, dp->d_namep,
	    geometryKind && BU_STR_EQUAL(geometryKind, "annotation") ?
	    "annotation" : typeLabel,
	    geometryKind, data->revision,
	    BObolRealizedShapeSummary::SHAPE_VLIST,
	    static_cast<BObolMaterialColorSweep *>(data->material_sweep));
	input.occurrence.occurrenceIndex =
	    data->source->occurrenceIndex.getValue();
	input.occurrence.booleanOperation =
	    data->source->booleanOperation.getValue();
	input.semantic = compact_semantic_from_summary(input.occurrence.summary);
	input.dashed = (tsp->ts_sofar & TS_SOFAR_MINUS) ? TRUE : FALSE;
	const size_t entryCount = data->compact_index->entries.size();
	compact_add_occurrence(data->source, *data->compact_index, input,
	    data->compact_ordinal, data->compact_unsupported);
	compact_apply_walk_identity(data->source, *data->compact_index,
	    entryCount, tsp, pathp, walkOccurrenceIdentity);
	if (data->compact_index->entries.size() > entryCount)
	    realize_walk_stream_push_current(data, input.occurrence,
		*data->compact_index, entryCount);
	SbBox3f bounds = database_source_transform_bounds(
	    compact_part_geometry_bounds(cadGeometry),
	    input.occurrence.localTransform);
	realize_walk_extend_bounds(data, bounds);
	data->realized_shapes++;
	if (path)
	    bu_free(path, "db_path_to_string");
	return make_nop_tree();
    }

    SoBRLVListShape *sharedShape = NULL;
    SbBox3f cacheBounds;
    std::string cacheKey = realize_geometry_cache_key(dp);
    source_lod_cache_key_append(cacheKey, data->source, cacheBounds,
	dp->d_minor_type == DB5_MINORTYPE_BRLCAD_BREP);
    BObolRealizationCacheMap<SoBRLVListShape *>::iterator found =
	data->cache->sharedWireGeometry.find(cacheKey);
    if (found != data->cache->sharedWireGeometry.end())
	sharedShape = found->second;
    std::shared_ptr<const Obol::PartGeometry> cachedCadGeometry;
    const BObolCachedPartGeometry *cachedCad = NULL;
    if (data->compact_index) {
	cachedCad = find_wire_cad_geometry_any(data->cache, cacheKey);
	if (cachedCad)
	    cachedCadGeometry = cachedCad->geometry;
    }
    bobol_performance_counter_add(
	(sharedShape || cachedCadGeometry) ? BOBOL_PERF_WIRE_CACHE_HITS :
	BOBOL_PERF_WIRE_CACHE_MISSES, 1);

    const char *typeLabel = sharedShape ?
			    sharedShape->sourceType.getValue().getString() :
			    (cachedCad && !cachedCad->sourceType.empty() ?
			     cachedCad->sourceType.c_str() :
			     (cachedCadGeometry ? "wire" : NULL));
    if (!sharedShape && !cachedCadGeometry) {
	owned_leaf_internal validInternal;
	struct rt_db_internal *localIntern =
	    import_walk_leaf_internal(tsp, dp, &validInternal);
	if (!localIntern) {
	    data->failed_shapes++;
	    set_leaf_import_diagnostic(data, pathp,
		validInternal.ownsLocal ? &validInternal.local : NULL);
	    return TREE_NULL;
	}

	typeLabel = primitive_type_label(localIntern);
	SbBox3f localBounds;
	if (source_view_lod_active(data->source))
	    (void)local_bounds_from_internal(localIntern, localBounds);
	if (localIntern->idb_type == ID_MATERIAL) {
	    SoBRLMaterialObject *materialObject =
		material_object_from_internal(static_cast<struct rt_material_internal *>(localIntern->idb_ptr));
	    if (!materialObject) {
		data->failed_shapes++;
		set_walk_diagnostic(data, pathp,
				    "material object realization failed");
		return TREE_NULL;
	    }
	    char *path = db_path_to_string(pathp);
	    SoSeparator *leaf = new SoSeparator;
	    assign_material_identity(materialObject, path, dp->d_namep,
				     typeLabel, data->revision);
	    leaf->addChild(materialObject);
	    database_source_add_realized_child(data->source, leaf);
	    data->realized_shapes++;
	    if (path)
		bu_free(path, "db_path_to_string");
	    return make_nop_tree();
	}

	if (localIntern->idb_type == ID_BOT) {
	    sharedShape = vlist_from_bot_wireframe(
		static_cast<const struct rt_bot_internal *>(
		    localIntern->idb_ptr));
	} else {
	    sharedShape = vlist_from_lod_realization_internal(localIntern,
		data->source, localBounds);
	    if (!sharedShape)
		sharedShape = vlist_from_plot_internal(localIntern, data->source);
	}
	if (!sharedShape) {
	    char reason[256] = {0};
	    data->failed_shapes++;
	    snprintf(reason, sizeof(reason),
		     "wireframe plot produced no usable geometry for primitive type '%s'",
		     typeLabel);
	    set_walk_diagnostic(data, pathp, reason);
	    return TREE_NULL;
	}
	assign_shared_geometry_identity(sharedShape, dp->d_namep, typeLabel,
					data->revision, "line");
	if (primitive_is_annotation(localIntern->idb_type, typeLabel)) {
	    sharedShape->sourceType = "annotation";
	    sharedShape->geometryKind = "annotation";
	}
	if (!data->compact_index)
	    data->cache->storeWireGeometry(cacheKey, sharedShape);
	typeLabel = sharedShape->sourceType.getValue().getString();
    }

    char *path = db_path_to_string(pathp);
    if (data->compact_index) {
	const char *geometryKind = sharedShape ?
	    sharedShape->geometryKind.getValue().getString() :
	    (cachedCad && !cachedCad->geometryKind.empty() ?
	     cachedCad->geometryKind.c_str() : "line");
	std::shared_ptr<const Obol::PartGeometry> cadGeometry =
	    cachedCadGeometry;
	if (!cadGeometry && sharedShape) {
	    Obol::PartGeometryBuilder generated;
	    if (cad_vlist_part_geometry(sharedShape, generated))
		cadGeometry = data->cache->storeWireCadGeometry(cacheKey,
		    std::move(generated), typeLabel, geometryKind);
	}
	if (!cadGeometry) {
	    data->compact_unsupported = 1;
	} else {
	    compact_occurrence_build input;
	    input.occurrence.geometry = cadGeometry;
	    input.occurrence.localTransform = mat_to_sbmatrix(tsp->ts_mat);
	    input.occurrence.summary = compact_occurrence_database_summary(
		data->source, tsp, pathp, path, dp->d_namep,
		geometryKind && BU_STR_EQUAL(geometryKind, "annotation") ?
		"annotation" : typeLabel,
		geometryKind, data->revision,
		BObolRealizedShapeSummary::SHAPE_VLIST,
		static_cast<BObolMaterialColorSweep *>(data->material_sweep));
	    input.occurrence.occurrenceIndex =
		data->source->occurrenceIndex.getValue();
	    input.occurrence.booleanOperation =
		data->source->booleanOperation.getValue();
	    input.semantic = compact_semantic_from_summary(
		input.occurrence.summary);
	    input.dashed = (tsp->ts_sofar & TS_SOFAR_MINUS) ? TRUE : FALSE;
	    const size_t entryCount = data->compact_index->entries.size();
	    compact_add_occurrence(data->source, *data->compact_index, input,
		data->compact_ordinal, data->compact_unsupported);
	    compact_apply_walk_identity(data->source, *data->compact_index,
		entryCount, tsp, pathp, walkOccurrenceIdentity);
	    if (data->compact_index->entries.size() > entryCount)
		realize_walk_stream_push_current(data, input.occurrence,
		    *data->compact_index, entryCount);
	    SbBox3f bounds = database_source_transform_bounds(
		compact_part_geometry_bounds(cadGeometry),
		input.occurrence.localTransform);
	    realize_walk_extend_bounds(data, bounds);
	}
    } else {
	BObolPerformanceTimer timer(BOBOL_PERF_REALIZED_INSTANCE_NODE_US);
	SoSeparator *leaf = realize_instance_leaf_separator(tsp);
	SoBRLVListShape *shape = new SoBRLVListShape;
	assign_realized_identity(shape, tsp, path, dp->d_namep, typeLabel,
	    data->revision, data->source,
	    static_cast<BObolMaterialColorSweep *>(data->material_sweep));
	shape->setSharedGeometry(sharedShape);
	const char *geometryKind = sharedShape->geometryKind.getValue().getString();
	shape->geometryKind = geometryKind && geometryKind[0] ? geometryKind : "line";
	if (geometryKind && BU_STR_EQUAL(geometryKind, "annotation"))
	    shape->sourceType = "annotation";
	leaf->addChild(shape);
	database_source_add_realized_child(data->source, leaf);
	if (timer.active())
	    bobol_performance_counter_add(
		BOBOL_PERF_REALIZED_INSTANCE_NODES, 1);
    }
    data->realized_shapes++;
    if (path)
	bu_free(path, "db_path_to_string");

    return make_nop_tree();
}

std::string
database_source_leaf_component(const SbString &path)
{
    const char *name = database_source_skip_leading_slash(path.getString());
    if (!name || !name[0])
	return std::string();

    const char *slash = strrchr(name, '/');
    std::string leaf((slash && slash[1]) ? slash + 1 : name);
    const size_t instanceSpecifier = leaf.find('@');
    if (instanceSpecifier != std::string::npos)
	leaf.erase(instanceSpecifier);
    return leaf;
}

bool
database_source_path_matches_frontier(const SbString &candidatePath, const char *queryPath)
{
    const char *query = database_source_skip_leading_slash(queryPath ? queryPath : "");
    if (!query[0])
	return true;
    if (!strchr(query, '/') && !strchr(query, '@') &&
	database_source_leaf_component(candidatePath) == query)
	return true;
    const char *candidate = database_source_skip_leading_slash(candidatePath.getString());
    const size_t length = strlen(query);
    if (bu_strncmp(candidate, query, length))
	return false;
    const char suffix = candidate[length];
    return suffix == '\0' || suffix == '/' || suffix == '@';
}

static std::string
database_source_full_path_string(const SbString &path)
{
    const char *pathString = path.getString();
    if (!pathString || !pathString[0])
	return std::string();
    if (pathString[0] == '/')
	return std::string(pathString);
    return std::string("/") + pathString;
}

static int
bot_lod_proxy_bounds(const struct rt_db_internal *intern,
		     uint32_t faceThreshold,
		     SbBox3f &bounds)
{
    bounds.makeEmpty();
    if (!intern || faceThreshold == 0 || intern->idb_type != ID_BOT ||
	intern->idb_ptr == NULL)
	return 0;

    const struct rt_bot_internal *bot =
	static_cast<const struct rt_bot_internal *>(intern->idb_ptr);
    if (!bot || !bot->vertices || bot->num_vertices == 0 ||
	bot->num_faces < static_cast<size_t>(faceThreshold) ||
	(bot->bot_flags & RT_BOT_HAS_TEXTURE_UVS))
	return 0;
    RT_BOT_CK_MAGIC(bot);

    for (size_t i = 0; i < bot->num_vertices; i++) {
	bounds.extendBy(SbVec3f(
	    static_cast<float>(bot->vertices[i * 3]),
	    static_cast<float>(bot->vertices[i * 3 + 1]),
	    static_cast<float>(bot->vertices[i * 3 + 2])));
    }

    return bounds.isEmpty() ? 0 : 1;
}

static SoBRLVListShape *
vlist_from_aabb_proxy_bounds(const SbBox3f &bounds)
{
    if (bounds.isEmpty())
	return NULL;

    const SbVec3f bmin = bounds.getMin();
    const SbVec3f bmax = bounds.getMax();
    const SbVec3f corners[8] = {
	SbVec3f(bmin[0], bmin[1], bmin[2]),
	SbVec3f(bmax[0], bmin[1], bmin[2]),
	SbVec3f(bmax[0], bmax[1], bmin[2]),
	SbVec3f(bmin[0], bmax[1], bmin[2]),
	SbVec3f(bmin[0], bmin[1], bmax[2]),
	SbVec3f(bmax[0], bmin[1], bmax[2]),
	SbVec3f(bmax[0], bmax[1], bmax[2]),
	SbVec3f(bmin[0], bmax[1], bmax[2])
    };
    static const int edges[12][2] = {
	{0, 1}, {1, 2}, {2, 3}, {3, 0},
	{4, 5}, {5, 6}, {6, 7}, {7, 4},
	{0, 4}, {1, 5}, {2, 6}, {3, 7}
    };

    SbVec3f points[24];
    int32_t commands[24];
    for (size_t i = 0; i < 12; i++) {
	points[i * 2] = corners[edges[i][0]];
	points[i * 2 + 1] = corners[edges[i][1]];
	commands[i * 2] = SoBRLVListShape::MOVE;
	commands[i * 2 + 1] = SoBRLVListShape::DRAW;
    }

    SoBRLVListShape *shape = new SoBRLVListShape;
    shape->setLineSet(points, commands, 24);
    shape->geometryKind = "proxy";
    return shape;
}

static SbBool
point_bbox_valid(const point_t bmin, const point_t bmax)
{
    for (int i = 0; i < 3; i++) {
	if (!isfinite(bmin[i]) || !isfinite(bmax[i]) || bmin[i] > bmax[i])
	    return FALSE;
    }
    return TRUE;
}

SbBool
local_bounds_from_internal(struct rt_db_internal *intern, SbBox3f &bounds)
{
    bounds.makeEmpty();
    if (!intern || !intern->idb_meth || !intern->idb_meth->ft_bbox)
	return FALSE;

    point_t bmin;
    point_t bmax;
    VSETALL(bmin, INFINITY);
    VSETALL(bmax, -INFINITY);
    const struct bn_tol tol = BN_TOL_INIT_TOL;
    if (intern->idb_meth->ft_bbox(intern, &bmin, &bmax, &tol) != 0 ||
	!point_bbox_valid(bmin, bmax))
	return FALSE;

    bounds = database_source_box_from_minmax(
		 SbVec3f(static_cast<float>(bmin[X]),
			 static_cast<float>(bmin[Y]),
			 static_cast<float>(bmin[Z])),
		 SbVec3f(static_cast<float>(bmax[X]),
			 static_cast<float>(bmax[Y]),
			 static_cast<float>(bmax[Z])));
    return bounds.isEmpty() ? FALSE : TRUE;
}

int
source_stream_cancelled(void *data)
{
    return static_cast<BObolCompactOccurrenceStream *>(data)->isCancelled();
}

/* Obtain a representation-independent, Boolean-aware bound for one database
 * path without constructing raytracing regions or acceleration structures.
 * This remains detached-worker work: primitive fallback plotting and nested
 * combination imports do not belong on the GUI publication path. */
SbBool
source_bounds_from_database_path(SoBRLDatabaseSource *source,
	const char *path, SbBox3f &bounds,
	BObolCompactOccurrenceStream *stream)
{
    bounds.makeEmpty();
    struct db_i *dbip = source ? source->getDatabase() : NULL;
    if (!dbip || !path || !path[0])
	return FALSE;

    point_t bmin;
    point_t bmax;
    struct bu_vls messages = BU_VLS_INIT_ZERO;
    const char *paths[1] = {path};
    const int ret = rt_display_bounds_cancellable(&messages, dbip, 1, paths,
	bmin, bmax, stream ? source_stream_cancelled : nullptr, stream);
    bu_vls_free(&messages);
    if (ret != BRLCAD_OK || !point_bbox_valid(bmin, bmax))
	return FALSE;

    bounds = database_source_box_from_minmax(
	SbVec3f(static_cast<float>(bmin[X]), static_cast<float>(bmin[Y]),
	    static_cast<float>(bmin[Z])),
	SbVec3f(static_cast<float>(bmax[X]), static_cast<float>(bmax[Y]),
	    static_cast<float>(bmax[Z])));
    return bounds.isEmpty() ? FALSE : TRUE;
}

static void
set_source_bounds_from_local_box(SoBRLDatabaseSource *source,
				 const SbBox3f &bounds,
				 SbBool exact = TRUE)
{
    if (!source)
	return;

    if (bounds.isEmpty()) {
	source->clearSourceBounds();
	return;
    }

    (void)source->setSourceBoundsState(TRUE, bounds.getMin(),
				       bounds.getMax(), exact);
}

/* The retained payload union is an exact bound of the drawable presentation.
 * It is deliberately conservative with respect to evaluated CSG, but unlike
 * the database bound it remains available for partially drawable trees. */
static void
set_source_bounds_from_presentation(SoBRLDatabaseSource *source,
				    const SbBox3f &bounds)
{
    set_source_bounds_from_local_box(source, bounds, TRUE);
}


/* Close the representation contract for a compact registry produced by a
 * serial walk.  Parallel mesh coverage publishes these fields while work is
 * running; direct leaves and ordinary wire walks learn their exact population
 * only after it is installed. */
bool
close_compact_stream_contract(SoBRLDatabaseSource *source,
	BObolCompactOccurrenceStream *stream)
{
    if (!source || !stream || stream->isCancelled())
	return false;

    const int compactCount = source->getCompactInstanceCount();
    if (compactCount <= 0)
	return false;

    const size_t occurrenceCount = static_cast<size_t>(compactCount);
    BObolCompactSourceProfile profile;
    profile.occurrenceCount = occurrenceCount;
    std::unordered_set<std::string> assets;
    for (int occurrenceIndex = 0; occurrenceIndex < compactCount;
	 occurrenceIndex++) {
	BObolCompactOccurrence occurrence;
	if (!source->getCompactOccurrence(occurrenceIndex, occurrence))
	    return false;
	stream->recordManifestOccurrence(occurrence);
	const char *requestedAsset = occurrence.sourceMeshRequestValid ?
	    occurrence.sourceMeshRequest.meshAssetName.getString() : NULL;
	/* An empty mesh-asset identity means the occurrence's source object is
	 * canonical; this is the same fallback used by manifest persistence. */
	const char *assetName = requestedAsset && requestedAsset[0] ?
	    requestedAsset : occurrence.summary.sourceName.getString();
	if (!assetName || !assetName[0] ||
	    !assets.insert(assetName).second)
	    continue;
	struct directory *asset = db_lookup(source->getDatabase(), assetName,
	    LOOKUP_QUIET);
	const uint64_t encodedBytes = database_source_encoded_source_bytes(
	    source->getDatabase(), asset);
	profile.largestAssetBytes = std::max(profile.largestAssetBytes,
	    encodedBytes);
	profile.encodedSourceBytes = encodedBytes >
	    UINT64_MAX - profile.encodedSourceBytes ? UINT64_MAX :
	    profile.encodedSourceBytes + encodedBytes;
    }
    profile.uniqueAssetCount = assets.size();
    profile.reusedOccurrenceCount = profile.occurrenceCount >
	profile.uniqueAssetCount ? profile.occurrenceCount -
	profile.uniqueAssetCount : 0;
    profile.valid = profile.uniqueAssetCount > 0 &&
	profile.uniqueAssetCount <= profile.occurrenceCount &&
	profile.encodedSourceBytes > 0 && profile.largestAssetBytes > 0 ?
	TRUE : FALSE;

    const BObolCompactSourceProfile *certifiedProfile =
	profile.isValid(occurrenceCount) ? &profile : nullptr;
    stream->setExpectedCount(occurrenceCount);
    stream->setPreparationWorkCount(occurrenceCount);
    stream->completePreparationWork();
    if (certifiedProfile)
	stream->setSourceProfile(profile);
    (void)source->certifyCompactStream(occurrenceCount, certifiedProfile);
    return stream->sealManifest(occurrenceCount);
}

/* A direct primitive bypasses the general coverage producer, but it must
 * close the same stream contract.  In particular, the consumer needs an
 * exact population denominator and the persisted leaf manifest needs a
 * source profile.  Leaving those fields at zero made a valid one-leaf draw
 * indistinguishable from an empty/incomplete discovery result and could make
 * its first LoD request terminal while an identical region-wrapped leaf
 * worked normally. */
static void
publish_direct_compact_occurrence(SoBRLDatabaseSource *source,
	BObolCompactOccurrenceStream *stream, const struct directory *dp,
	const BObolCompactOccurrence &occurrence)
{
    if (!source || !stream || !dp || !occurrence.geometry ||
	stream->isCancelled())
	return;

    /* setCompactOccurrence canonicalizes bounds, style and source identity.
     * Publish that installed value rather than the construction input so the
     * stream journal and the live compact registry cannot disagree. */
    BObolCompactOccurrence published = occurrence;
    (void)source->getCompactOccurrence(0, published);

    (void)close_compact_stream_contract(source, stream);
    stream->push(std::move(published));
}

static int
realize_direct_leaf_wireframe(SoBRLDatabaseSource *source,
			      BObolDatabaseSourceRealizationCache *cache,
			      uint32_t revision)
{
    struct db_i *dbip = source ? source->getDatabase() : NULL;
    if (!source || !cache || !dbip)
	return 0;

    const std::string leafName =
	database_source_leaf_component(source->path.getValue());
    if (leafName.empty())
	return 0;

    struct directory *dp =
	db_lookup(dbip, leafName.c_str(), LOOKUP_QUIET);
    if (!dp || (dp->d_flags & RT_DIR_COMB))
	return 0;

    const std::string fullPath =
	database_source_full_path_string(source->path.getValue());
    SbMatrix pathMatrix;
    if (!database_source_path_matrix(dbip, source->path.getValue(),
	pathMatrix))
	return 0;
    SoBRLVListShape *sharedShape = NULL;
    SbBox3f localBounds;
    SbBool localBoundsValid = FALSE;
    std::string cacheKey = realize_geometry_cache_key(dp);
    const uint32_t wireLodThreshold = source_mesh_lod_active(source) ?
				      source->lodBotThreshold.getValue() : 0;
    if (wireLodThreshold > 0 &&
	dp->d_minor_type == DB5_MINORTYPE_BRLCAD_BOT) {
	char suffix[64] = {0};
	snprintf(suffix, sizeof(suffix), ":wire-lod-proxy:%u",
		 wireLodThreshold);
	cacheKey += suffix;
    }
    source_lod_cache_key_append(cacheKey, source, localBounds,
	dp->d_minor_type == DB5_MINORTYPE_BRLCAD_BREP);
    BObolRealizationCacheMap<SoBRLVListShape *>::iterator found =
	cache->sharedWireGeometry.find(cacheKey);
    if (found != cache->sharedWireGeometry.end())
	sharedShape = found->second;
    bobol_performance_counter_add(sharedShape ? BOBOL_PERF_WIRE_CACHE_HITS :
	BOBOL_PERF_WIRE_CACHE_MISSES, 1);

    BObolRealizationCacheMap<SbBox3f>::const_iterator boundsFound =
	cache->sharedWireBounds.find(cacheKey);
    if (boundsFound != cache->sharedWireBounds.end() &&
	!boundsFound->second.isEmpty()) {
	localBounds = boundsFound->second;
	localBoundsValid = TRUE;
    }

    const char *typeLabel = sharedShape ?
			    sharedShape->sourceType.getValue().getString() : NULL;
    int usedLodProxy = 0;
    if (!sharedShape) {
	owned_leaf_internal validInternal;
	if (rt_db_get_internal(&validInternal.local, dp, dbip,
		NULL) < 0 ||
	    !internal_payload_magic_valid(&validInternal.local)) {
	    SbString msg;
	    msg.sprintf("%s: direct leaf wireframe internal fetch failed",
			fullPath.c_str());
	    source->realizationDiagnostic = msg;
	    if (validInternal.local.idb_ptr)
		rt_db_free_internal(&validInternal.local);
	    return -1;
	}
	validInternal.ownsLocal = true;

	typeLabel = primitive_type_label(&validInternal.local);
	if (validInternal.local.idb_type == ID_BOT ||
	    source_view_lod_active(source))
	    localBoundsValid = local_bounds_from_internal(&validInternal.local,
		localBounds);
	SbBox3f lodProxyBounds;
	usedLodProxy = bot_lod_proxy_bounds(&validInternal.local,
	    wireLodThreshold, lodProxyBounds);
	if (usedLodProxy) {
	    sharedShape = vlist_from_aabb_proxy_bounds(lodProxyBounds);
	    if (sharedShape) {
		assign_shared_geometry_identity(sharedShape, dp->d_namep,
						typeLabel, revision, "proxy");
		localBounds = lodProxyBounds;
		localBoundsValid = TRUE;
	    }
	} else if (validInternal.local.idb_type == ID_MATERIAL) {
	    SoBRLMaterialObject *materialObject =
		material_object_from_internal(
		    static_cast<struct rt_material_internal *>(
			validInternal.local.idb_ptr));
	    if (!materialObject) {
		SbString msg;
		msg.sprintf("%s: material object realization failed",
			    fullPath.c_str());
		source->realizationDiagnostic = msg;
		return -1;
	    }
	    SoSeparator *leaf = realize_matrix_leaf_separator(pathMatrix);
	    assign_material_identity(materialObject,
				     fullPath.c_str(),
				     dp->d_namep, typeLabel, revision);
	    leaf->addChild(materialObject);
	    database_source_add_realized_child(source, leaf);
	    return 1;
	}

	if (!sharedShape) {
	    if (validInternal.local.idb_type == ID_BOT) {
		sharedShape = vlist_from_bot_wireframe(
		    static_cast<const struct rt_bot_internal *>(
			validInternal.local.idb_ptr));
	    } else {
		sharedShape = vlist_from_lod_realization_internal(
		    &validInternal.local, source, localBounds);
		if (!sharedShape)
		    sharedShape = vlist_from_plot_internal(&validInternal.local,
			source);
	    }
	}
	if (!sharedShape) {
	    SbString msg;
	    msg.sprintf(
		"%s: direct leaf wireframe plot produced no usable geometry for primitive type '%s'",
		fullPath.c_str(), typeLabel ? typeLabel : "");
	    source->realizationDiagnostic = msg;
	    return -1;
	}
	if (!usedLodProxy) {
	    assign_shared_geometry_identity(sharedShape, dp->d_namep,
					    typeLabel, revision, "line");
	    if (primitive_is_annotation(validInternal.local.idb_type,
		    typeLabel)) {
		sharedShape->sourceType = "annotation";
		sharedShape->geometryKind = "annotation";
	    }
	}
	if (localBoundsValid)
	    cache->storeWireBounds(cacheKey, localBounds);
	typeLabel = sharedShape->sourceType.getValue().getString();
    }

    {
	BObolPerformanceTimer timer(BOBOL_PERF_REALIZED_INSTANCE_NODE_US);
	SoSeparator *leaf = realize_matrix_leaf_separator(pathMatrix);
	SoBRLVListShape *shape = new SoBRLVListShape;
	assign_realized_identity(shape, NULL, fullPath.c_str(),
				 dp->d_namep, typeLabel, revision, source);
	shape->setSharedGeometry(sharedShape);
	const char *geometryKind =
	    sharedShape->geometryKind.getValue().getString();
	shape->geometryKind = (geometryKind && geometryKind[0]) ?
			      geometryKind : "line";
	if (geometryKind && BU_STR_EQUAL(geometryKind, "annotation"))
	    shape->sourceType = "annotation";
	leaf->addChild(shape);
	database_source_add_realized_child(source, leaf);
	if (timer.active())
	    bobol_performance_counter_add(
		BOBOL_PERF_REALIZED_INSTANCE_NODES, 1);
    }
    if (localBoundsValid)
	set_source_bounds_from_local_box(source, localBounds);
    else
	source->clearSourceBounds();
    return 1;
}

static int
realize_direct_leaf_wireframe_compact(
    SoBRLDatabaseSource *source,
    BObolDatabaseSourceRealizationCache *cache,
    uint32_t revision,
    BObolCompactOccurrenceStream *stream)
{
    struct db_i *dbip = source ? source->getDatabase() : NULL;
    if (!source || !cache || !dbip || source_has_auxiliary_children(source))
	return 0;

    const std::string leafName =
	database_source_leaf_component(source->path.getValue());
    if (leafName.empty())
	return 0;

    struct directory *dp =
	db_lookup(dbip, leafName.c_str(), LOOKUP_QUIET);
    if (!dp || (dp->d_flags & RT_DIR_COMB))
	return 0;

    const std::string fullPath =
	database_source_full_path_string(source->path.getValue());
    SbMatrix pathMatrix;
    if (!database_source_path_matrix(dbip, source->path.getValue(),
	pathMatrix))
	return 0;
    SbBox3f localBounds;
    SbBool localBoundsValid = FALSE;
    std::string cacheKey = realize_geometry_cache_key(dp);
    const uint32_t wireLodThreshold = source_mesh_lod_active(source) ?
				      source->lodBotThreshold.getValue() : 0;
    if (wireLodThreshold > 0 &&
	dp->d_minor_type == DB5_MINORTYPE_BRLCAD_BOT) {
	char suffix[64] = {0};
	snprintf(suffix, sizeof(suffix), ":wire-lod-proxy:%u",
		 wireLodThreshold);
	cacheKey += suffix;
    }
    source_lod_cache_key_append(cacheKey, source, localBounds,
	dp->d_minor_type == DB5_MINORTYPE_BRLCAD_BREP);
    std::shared_ptr<const Obol::PartGeometry> cadGeometry;
    const BObolCachedPartGeometry *cachedCad =
	find_wire_cad_geometry_any(cache, cacheKey);
    bool viewDependentCsgGeometry = cachedCad ?
	cachedCad->viewDependentCsgGeometry : false;
    bool lodBacked = cachedCad && cachedCad->lodBacked &&
	cachedCad->sourceMeshRequestValid;
    BObolSourceMeshRequest sourceMeshRequest;
    if (lodBacked)
	sourceMeshRequest = cachedCad->sourceMeshRequest;
    if (cachedCad)
	cadGeometry = cachedCad->geometry;
    bobol_performance_counter_add(
	(cadGeometry ? BOBOL_PERF_WIRE_CACHE_HITS :
	BOBOL_PERF_WIRE_CACHE_MISSES), 1);

    const char *typeLabel = cachedCad && !cachedCad->sourceType.empty() ?
	cachedCad->sourceType.c_str() : (cadGeometry ? "wire" : NULL);
    const char *geometryKind = cachedCad && !cachedCad->geometryKind.empty() ?
	cachedCad->geometryKind.c_str() : "line";
    if (cachedCad && !cachedCad->bounds.isEmpty()) {
	localBounds = cachedCad->bounds;
	localBoundsValid = TRUE;
    }
    if (!cadGeometry) {
	owned_leaf_internal validInternal;
	if (rt_db_get_internal(&validInternal.local, dp, dbip, NULL) < 0 ||
	    !internal_payload_magic_valid(&validInternal.local)) {
	    SbString msg;
	    msg.sprintf("%s: direct compact leaf wireframe internal fetch failed",
			fullPath.c_str());
	    source->realizationDiagnostic = msg;
	    if (validInternal.local.idb_ptr)
		rt_db_free_internal(&validInternal.local);
	    return -1;
	}
	validInternal.ownsLocal = true;

	typeLabel = primitive_type_label(&validInternal.local);
	if (validInternal.local.idb_type == ID_BOT ||
	    source_view_lod_active(source))
	    localBoundsValid = local_bounds_from_internal(&validInternal.local,
		localBounds);
	SbBox3f lodProxyBounds;
	const int usedLodProxy = bot_lod_proxy_bounds(&validInternal.local,
	    wireLodThreshold, lodProxyBounds);
	if (usedLodProxy) {
	    const struct rt_bot_internal *bot =
		static_cast<const struct rt_bot_internal *>(
		    validInternal.local.idb_ptr);
	    lodBacked = cad_source_mesh_request_from_bot(
		sourceMeshRequest, bot) != 0;
	    if (lodBacked) {
		sourceMeshRequest.meshAssetPath = fullPath.c_str();
		sourceMeshRequest.meshAssetName = dp->d_namep;
	    }
	    Obol::PartGeometryBuilder generated;
	    if (lodBacked &&
		cad_wire_part_geometry_from_aabb(lodProxyBounds, generated)) {
		geometryKind = "aabb";
		localBounds = lodProxyBounds;
		localBoundsValid = TRUE;
		cadGeometry = cache->storeWireCadGeometry(cacheKey,
		    std::move(generated), typeLabel, geometryKind, &localBounds,
		    true, &sourceMeshRequest);
	    }
	} else if (validInternal.local.idb_type == ID_MATERIAL) {
	    SoBRLMaterialObject *materialObject = material_object_from_internal(
		static_cast<struct rt_material_internal *>(
		    validInternal.local.idb_ptr));
	    if (!materialObject) {
		SbString msg;
		msg.sprintf("%s: material object realization failed",
		    fullPath.c_str());
		source->realizationDiagnostic = msg;
		return -1;
	    }
	    SoSeparator *leaf = realize_matrix_leaf_separator(pathMatrix);
	    assign_material_identity(materialObject, fullPath.c_str(),
		dp->d_namep, typeLabel, revision);
	    leaf->addChild(materialObject);
	    database_source_add_realized_child(source, leaf);
	    source->clearSourceBounds();
	    return 1;
	}

	if (!cadGeometry) {
	    Obol::PartGeometryBuilder generated;
	    viewDependentCsgGeometry = false;
	    int generatedGeometry = 0;
	    if (validInternal.local.idb_type == ID_BOT)
		generatedGeometry = cad_wire_part_geometry_from_bot(
		    static_cast<const struct rt_bot_internal *>(
			validInternal.local.idb_ptr), generated);
	    else
		generatedGeometry =
		    cad_wire_part_geometry_from_lod_realization_internal(
			&validInternal.local, source, localBounds, generated,
			&viewDependentCsgGeometry);
	    if (!generatedGeometry)
		generatedGeometry = cad_wire_part_geometry_from_plot_internal(
		    &validInternal.local, source, generated);
	    if (generatedGeometry) {
		if (primitive_is_annotation(validInternal.local.idb_type,
			typeLabel)) {
		    typeLabel = "annotation";
		    geometryKind = "annotation";
		}
		cadGeometry = cache->storeWireCadGeometry(cacheKey,
		    std::move(generated), typeLabel, geometryKind,
		    localBoundsValid ? &localBounds : NULL, false, NULL,
		    viewDependentCsgGeometry);
	    }
	}
	if (!cadGeometry) {
	    SbString msg;
	    msg.sprintf(
		"%s: direct compact leaf wireframe plot produced no usable geometry for primitive type '%s'",
		fullPath.c_str(), typeLabel ? typeLabel : "");
	    source->realizationDiagnostic = msg;
	    return -1;
	}
    }

    BObolMaterialColorSweep materialSweep(dbip);
    BObolCompactOccurrence occurrence;
    occurrence.geometry = cadGeometry;
    occurrence.summary = compact_occurrence_database_summary(source, NULL, NULL,
	fullPath.c_str(), dp->d_namep,
	geometryKind && BU_STR_EQUAL(geometryKind, "annotation") ?
	"annotation" : typeLabel,
	geometryKind, revision, BObolRealizedShapeSummary::SHAPE_VLIST, &materialSweep);
    occurrence.viewDependentCsgGeometry =
	viewDependentCsgGeometry ? TRUE : FALSE;
    occurrence.lodBacked = lodBacked ? TRUE : FALSE;
    occurrence.sourceMeshRequestValid = lodBacked ? TRUE : FALSE;
    if (lodBacked) {
	occurrence.sourceMeshRequest = sourceMeshRequest;
	compact_source_mesh_request_sync(occurrence.sourceMeshRequest,
	    occurrence.summary);
	compact_summary_lod_from_source_mesh_request(occurrence.summary,
	    occurrence.sourceMeshRequest);
    }
    occurrence.occurrenceIndex = source->occurrenceIndex.getValue();
    occurrence.booleanOperation = source->booleanOperation.getValue();
    occurrence.localTransform = pathMatrix;
    const int compacted = source->setCompactOccurrence(occurrence);
    if (!localBoundsValid && cadGeometry) {
	localBounds = compact_part_geometry_bounds(cadGeometry);
	localBoundsValid = !localBounds.isEmpty();
    }
    if (localBoundsValid)
	set_source_bounds_from_local_box(source, localBounds);
    if (compacted <= 0) {
	SbString msg;
	msg.sprintf("%s: direct compact wire geometry installation failed for primitive type '%s'",
	    fullPath.c_str(), typeLabel ? typeLabel : "");
	source->realizationDiagnostic = msg;
	return -1;
    }
    publish_direct_compact_occurrence(source, stream, dp, occurrence);
    return 1;
}



static std::string
database_source_evaluated_path_string(const SoBRLDatabaseSource *source)
{
    if (!source)
	return std::string();
    return std::string(database_source_skip_leading_slash(
			   source->path.getValue().getString()));
}

static SoBRLVListShape *
vlist_from_evaluated_wire_path(SoBRLDatabaseSource *source)
{
    struct db_i *dbip = source ? source->getDatabase() : NULL;
    if (!source || !dbip)
	return NULL;

    const std::string path = database_source_evaluated_path_string(source);
    if (path.empty())
	return NULL;

    struct bn_tol tol = BN_TOL_INIT_TOL;
    struct bg_tess_tol ttol = source_tess_tol(source);
    struct bu_list vhead;
    struct bu_list vlfree;
    BU_LIST_INIT(&vhead);
    BU_LIST_INIT(&vlfree);
    const auto releasePlot = [&](bu_list *head) {
	RT_FREE_VLIST(&vlfree, head);
	bg_vlist_cleanup(&vlfree);
    };
    std::unique_ptr<bu_list, decltype(releasePlot)> plot(&vhead, releasePlot);

    struct rt_eval_wireframe_opts opts = RT_EVAL_WIREFRAME_OPTS_INIT;
    const int ret = rt_eval_wireframe(&vhead, &vlfree, dbip, path.c_str(),
				      &tol, &ttol, &opts);
    if (ret != BRLCAD_OK)
	return NULL;

    std::vector<SbVec3f> points;
    std::vector<int32_t> commands;
    if (!convert_vlist(points, commands, &vhead))
	return NULL;
    if (points.empty() || points.size() != commands.size() ||
	points.size() > static_cast<size_t>(INT_MAX))
	return NULL;

    SoBRLVListShape *shape = new SoBRLVListShape;
    SbModernUtils::SoNodeRef owner(shape);
    shape->setLineSet(points.data(), commands.data(),
		      static_cast<int>(points.size()));
    owner.release()->unrefNoDelete();
    return shape;
}

static SoBRLMeshShape *
mesh_from_evaluated_points_path(SoBRLDatabaseSource *source,
	SbBox3f &sourceBounds)
{
    sourceBounds.makeEmpty();
    struct db_i *dbip = source ? source->getDatabase() : NULL;
    if (!source || !dbip)
	return NULL;

    const std::string path = database_source_evaluated_path_string(source);
    if (path.empty())
	return NULL;

    struct rt_primitive_indexed_face_set faceSet;
    memset(&faceSet, 0, sizeof(faceSet));
    std::unique_ptr<rt_primitive_indexed_face_set, decltype(&bobol_evaluated_points_face_set_free)>
	ownedFaceSet(&faceSet, bobol_evaluated_points_face_set_free);
    const int ret = bobol_evaluated_points_evaluate_path_face_set(
			dbip, path.c_str(), &faceSet);
    if (ret != BRLCAD_OK)
	return NULL;

    if (faceSet.source_bounds_valid) {
	sourceBounds = database_source_box_from_minmax(
	    SbVec3f(static_cast<float>(faceSet.source_bounds_min[X]),
		    static_cast<float>(faceSet.source_bounds_min[Y]),
		    static_cast<float>(faceSet.source_bounds_min[Z])),
	    SbVec3f(static_cast<float>(faceSet.source_bounds_max[X]),
		    static_cast<float>(faceSet.source_bounds_max[Y]),
		    static_cast<float>(faceSet.source_bounds_max[Z])));
    }

    return mesh_from_indexed_face_set(&faceSet, source);
}

static std::string
database_source_evaluated_display_name(const SoBRLDatabaseSource *source)
{
    if (!source)
	return std::string();

    std::string name = database_source_leaf_component(source->path.getValue());
    if (!name.empty())
	return name;
    return stable_name_from_path(source->path.getValue().getString(), 1);
}

static int
realize_evaluated_wire_source(SoBRLDatabaseSource *source, uint32_t revision)
{
    if (!source)
	return -1;

    SoBRLVListShape *shape = vlist_from_evaluated_wire_path(source);
    if (!shape) {
	source->realizationDiagnostic =
	    "evaluated-wire provider produced no drawable geometry";
	return -1;
    }

    SbModernUtils::SoNodeRef owner(shape);
    const std::string fullPath =
	database_source_full_path_string(source->path.getValue());
    const std::string displayName =
	database_source_evaluated_display_name(source);
    assign_realized_identity(shape, NULL, fullPath.c_str(),
			     displayName.c_str(), "evaluated-wire",
			     revision, source);
    shape->geometryKind = "evaluated-wire";
    source->setRealizationRoleFlags(SoBRLDatabaseSource::REALIZATION_ROLE_CSG);
    database_source_add_realized_child(source, shape);
    return 1;
}

static int
realize_evaluated_points_source(SoBRLDatabaseSource *source, uint32_t revision)
{
    if (!source)
	return -1;

    SbBox3f sourceBounds;
    SoBRLMeshShape *shape = mesh_from_evaluated_points_path(source,
						    sourceBounds);
    if (!shape) {
	source->realizationDiagnostic =
	    "evaluated-points provider produced no drawable geometry";
	return -1;
    }

    SbModernUtils::SoNodeRef owner(shape);
    const std::string fullPath =
	database_source_full_path_string(source->path.getValue());
    const std::string displayName =
	database_source_evaluated_display_name(source);
    assign_realized_identity(shape, NULL, fullPath.c_str(),
			     displayName.c_str(), "evaluated-points",
			     revision, source);
    shape->geometryKind = "evaluated-points";
    source->setRealizationRoleFlags(
	SoBRLDatabaseSource::REALIZATION_ROLE_CSG |
	SoBRLDatabaseSource::REALIZATION_ROLE_MESH);
    database_source_add_realized_child(source, shape);
    if (!sourceBounds.isEmpty())
	set_source_bounds_from_local_box(source, sourceBounds, TRUE);
    return 1;
}

static SoBRLMeshShape *
mesh_instance_for_shared_geometry(const SoBRLMeshShape *sharedShape)
{
    if (sharedShape &&
	sharedShape->isOfType(SoBRLLodMeshShape::getClassTypeId()))
	return new SoBRLLodMeshShape;
    return new SoBRLMeshShape;
}

static int
realize_direct_leaf_mesh(SoBRLDatabaseSource *source,
			 BObolDatabaseSourceRealizationCache *cache,
			 uint32_t revision)
{
    struct db_i *dbip = source ? source->getDatabase() : NULL;
    if (!source || !cache || !dbip)
	return 0;

    const std::string leafName =
	database_source_leaf_component(source->path.getValue());
    if (leafName.empty())
	return 0;

    struct directory *dp =
	db_lookup(dbip, leafName.c_str(), LOOKUP_QUIET);
    if (!dp || (dp->d_flags & RT_DIR_COMB))
	return 0;

    const std::string fullPath =
	database_source_full_path_string(source->path.getValue());
    SbMatrix pathMatrix;
    if (!database_source_path_matrix(dbip, source->path.getValue(),
	pathMatrix))
	return 0;
    SoBRLVListShape *sharedVListShape = NULL;
    SoBRLMeshShape *sharedMeshShape = NULL;
    SbBox3f cacheBounds;
    std::string cacheKey = realize_geometry_cache_key(dp);
    source_lod_cache_key_append(cacheKey, source, cacheBounds,
	dp->d_minor_type == DB5_MINORTYPE_BRLCAD_BREP);
    BObolRealizationCacheMap<SoBRLVListShape *>::iterator foundVList =
	cache->sharedMeshVListGeometry.find(cacheKey);
    if (foundVList != cache->sharedMeshVListGeometry.end()) {
	sharedVListShape = foundVList->second;
    } else {
	BObolRealizationCacheMap<SoBRLMeshShape *>::iterator foundMesh =
	    cache->sharedMeshGeometry.find(cacheKey);
	if (foundMesh != cache->sharedMeshGeometry.end())
	    sharedMeshShape = foundMesh->second;
    }
    bobol_performance_counter_add(
	(sharedVListShape || sharedMeshShape) ? BOBOL_PERF_MESH_CACHE_HITS :
	BOBOL_PERF_MESH_CACHE_MISSES, 1);

    const char *typeLabel = sharedVListShape ?
			    sharedVListShape->sourceType.getValue().getString() :
			    (sharedMeshShape ?
			     sharedMeshShape->sourceType.getValue().getString() :
			     NULL);
    if (!sharedVListShape && !sharedMeshShape) {
	owned_leaf_internal validInternal;
	if (rt_db_get_internal(&validInternal.local, dp, dbip, NULL) < 0 ||
	    !internal_payload_magic_valid(&validInternal.local)) {
	    SbString msg;
	    msg.sprintf("%s: direct leaf mesh internal fetch failed",
			fullPath.c_str());
	    source->realizationDiagnostic = msg;
	    if (validInternal.local.idb_ptr)
		rt_db_free_internal(&validInternal.local);
	    return -1;
	}
	validInternal.ownsLocal = true;

	typeLabel = primitive_type_label(&validInternal.local);
	const int internalType = validInternal.local.idb_type;
	SbBox3f localBounds;
	if (source_view_lod_active(source))
	    (void)local_bounds_from_internal(&validInternal.local, localBounds);
	if (internalType == ID_MATERIAL) {
	    SoBRLMaterialObject *materialObject =
		material_object_from_internal(
		    static_cast<struct rt_material_internal *>(
			validInternal.local.idb_ptr));
	    if (!materialObject) {
		SbString msg;
		msg.sprintf("%s: material object realization failed",
			    fullPath.c_str());
		source->realizationDiagnostic = msg;
		return -1;
	    }
	    SoSeparator *leaf = realize_matrix_leaf_separator(pathMatrix);
	    assign_material_identity(materialObject,
				     fullPath.c_str(),
				     dp->d_namep, typeLabel, revision);
	    leaf->addChild(materialObject);
	    database_source_add_realized_child(source, leaf);
	    return 1;
	}

	if (internalType == ID_PNTS) {
	    sharedVListShape = vlist_from_pnts(
		static_cast<const struct rt_pnts_internal *>(
		    validInternal.local.idb_ptr));
	    if (sharedVListShape)
		assign_shared_geometry_identity(sharedVListShape,
		    dp->d_namep, typeLabel, revision, "point");
	} else if (primitive_uses_wire_in_mesh_mode(internalType)) {
	    sharedVListShape = vlist_from_lod_realization_internal(
		&validInternal.local, source, localBounds);
	    if (!sharedVListShape)
		sharedVListShape = vlist_from_plot_internal(&validInternal.local,
		    source);
	    if (sharedVListShape) {
		assign_shared_geometry_identity(sharedVListShape,
		    dp->d_namep, typeLabel, revision, "line");
		if (primitive_is_annotation(internalType, typeLabel)) {
		    sharedVListShape->sourceType = "annotation";
		    sharedVListShape->geometryKind = "annotation";
		}
	    }
	} else if ((source_record_draw_mode(source) == BOBOL_LOD_DRAW_WIRE ||
		    (source_record_draw_mode(source) ==
			BOBOL_LOD_DRAW_SHADED_BOTS &&
		     (!validInternal.local.idb_meth ||
		      !validInternal.local.idb_meth->ft_indexed_face_set))) &&
			   internalType != ID_BOT) {
	    sharedVListShape = vlist_from_lod_realization_internal(
		&validInternal.local, source, localBounds);
	    if (!sharedVListShape)
		sharedVListShape = vlist_from_plot_internal(&validInternal.local,
		    source);
	    if (sharedVListShape)
		assign_shared_geometry_identity(sharedVListShape,
		    dp->d_namep, typeLabel, revision, "line");
	} else {
	    sharedMeshShape = mesh_from_internal(&validInternal.local, source);
	    if (sharedMeshShape)
		assign_shared_geometry_identity(sharedMeshShape,
		    dp->d_namep, typeLabel, revision, "surface");
	}

	if (!sharedVListShape && !sharedMeshShape) {
	    SbString msg;
	    msg.sprintf(
		"%s: direct leaf mesh conversion/tessellation failed for primitive type '%s'",
		fullPath.c_str(), typeLabel ? typeLabel : "");
	    source->realizationDiagnostic = msg;
	    return -1;
	}

	if (sharedVListShape) {
	    cache->storeMeshVListGeometry(cacheKey, sharedVListShape);
	    typeLabel = sharedVListShape->sourceType.getValue().getString();
	} else {
	    cache->storeMeshGeometry(cacheKey, sharedMeshShape);
	    typeLabel = sharedMeshShape->sourceType.getValue().getString();
	}
    }

    SoSeparator *leaf = realize_matrix_leaf_separator(pathMatrix);
    if (sharedVListShape) {
	SoBRLVListShape *vlistShape = new SoBRLVListShape;
	assign_realized_identity(vlistShape, NULL, fullPath.c_str(),
				 dp->d_namep, typeLabel, revision, source);
	vlistShape->setSharedGeometry(sharedVListShape);
	const char *geometryKind =
	    sharedVListShape->geometryKind.getValue().getString();
	vlistShape->geometryKind = (geometryKind && geometryKind[0]) ?
				   geometryKind : "line";
	if (geometryKind && BU_STR_EQUAL(geometryKind, "annotation"))
	    vlistShape->sourceType = "annotation";
	leaf->addChild(vlistShape);
    } else {
	SoBRLMeshShape *shape = mesh_instance_for_shared_geometry(
				    sharedMeshShape);
	assign_realized_identity(shape, NULL, fullPath.c_str(),
				 dp->d_namep, typeLabel, revision, source);
	shape->setSharedGeometry(sharedMeshShape);
	const char *geometryKind =
	    sharedMeshShape->geometryKind.getValue().getString();
	shape->geometryKind = (geometryKind && geometryKind[0]) ?
			      geometryKind : "surface";
	if (typeLabel && BU_STR_EQUAL(typeLabel, "bot") &&
	    source->lodBotThreshold.getValue() > 0)
	    publish_lod_mesh_if_available(shape, source, dbip, dp->d_namep);
	leaf->addChild(shape);
    }
    database_source_add_realized_child(source, leaf);
    return 1;
}

static int
realize_direct_leaf_mesh_compact(
    SoBRLDatabaseSource *source,
    BObolDatabaseSourceRealizationCache *cache,
    uint32_t revision,
    BObolCompactOccurrenceStream *stream)
{
    struct db_i *dbip = source ? source->getDatabase() : NULL;
    if (!source || !cache || !dbip || source_has_auxiliary_children(source))
	return 0;

    const std::string leafName =
	database_source_leaf_component(source->path.getValue());
    if (leafName.empty())
	return 0;

    struct directory *dp =
	db_lookup(dbip, leafName.c_str(), LOOKUP_QUIET);
    if (!dp || (dp->d_flags & RT_DIR_COMB))
	return 0;
    /* A streamed BREP needs its box-first, bounded producer path.  The direct
     * optimization would otherwise complete tessellation and PoP generation
     * before publishing any useful visual. */
    if (stream && source->lodBotThreshold.getValue() > 0 &&
	dp->d_minor_type == DB5_MINORTYPE_BRLCAD_BREP)
	return 0;

    const std::string fullPath =
	database_source_full_path_string(source->path.getValue());
    SbMatrix pathMatrix;
    if (!database_source_path_matrix(dbip, source->path.getValue(),
	pathMatrix))
	return 0;
    SoBRLVListShape *sharedVListShape = NULL;
    SoBRLMeshShape *sharedMeshShape = NULL;
    SbBox3f cacheBounds;
    std::string cacheKey = realize_geometry_cache_key(dp);
    source_lod_cache_key_append(cacheKey, source, cacheBounds,
	dp->d_minor_type == DB5_MINORTYPE_BRLCAD_BREP);
    BObolRealizationCacheMap<SoBRLVListShape *>::iterator foundVList =
	cache->sharedMeshVListGeometry.find(cacheKey);
    if (foundVList != cache->sharedMeshVListGeometry.end()) {
	sharedVListShape = foundVList->second;
    } else {
	BObolRealizationCacheMap<SoBRLMeshShape *>::iterator foundMesh =
	    cache->sharedMeshGeometry.find(cacheKey);
	if (foundMesh != cache->sharedMeshGeometry.end())
	    sharedMeshShape = foundMesh->second;
    }
    const BObolCachedPartGeometry *cachedWire =
	cache->findMeshVListCadGeometry(cacheKey);
    const BObolCachedPartGeometry *cachedMesh =
	cache->findMeshCadGeometry(cacheKey);
    if (sharedVListShape &&
	!source_cached_wire_matches_mesh_presentation(source,
	    sharedVListShape->sourceType.getValue().getString(),
	    sharedVListShape->geometryKind.getValue().getString()))
	sharedVListShape = NULL;
    if (cachedWire && !source_cached_wire_matches_mesh_presentation(source,
	    cachedWire->sourceType.c_str(), cachedWire->geometryKind.c_str()))
	cachedWire = NULL;
    if (!source_cached_mesh_matches_presentation(source, dp)) {
	sharedMeshShape = NULL;
	cachedMesh = NULL;
    }

    /*
     * Normal compact leaves do not need a Coin mesh or vlist carrier.  Mesh
     * LoD metadata and its optional cached display payload are value-backed
     * below, so the threshold does not require a temporary shape.
     */
    const bool hadCachedCad = cachedWire || cachedMesh;
    bool generatedViewDependentCsgGeometry = false;
    if (!sharedVListShape && !sharedMeshShape && !hadCachedCad) {
	owned_leaf_internal validInternal;
	if (rt_db_get_internal(&validInternal.local, dp, dbip, NULL) < 0 ||
	    !internal_payload_magic_valid(&validInternal.local)) {
	    SbString msg;
	    msg.sprintf("%s: direct compact leaf mesh internal fetch failed",
		fullPath.c_str());
	    source->realizationDiagnostic = msg;
	    if (validInternal.local.idb_ptr)
		rt_db_free_internal(&validInternal.local);
	    return -1;
	}
	validInternal.ownsLocal = true;

	const int internalType = validInternal.local.idb_type;
	const char *directTypeLabel = primitive_type_label(&validInternal.local);
	if (internalType == ID_MATERIAL) {
	    SoBRLMaterialObject *materialObject = material_object_from_internal(
		static_cast<struct rt_material_internal *>(
		    validInternal.local.idb_ptr));
	    if (!materialObject) {
		SbString msg;
		msg.sprintf("%s: material object realization failed",
		    fullPath.c_str());
		source->realizationDiagnostic = msg;
		return -1;
	    }
	    SoSeparator *leaf = realize_matrix_leaf_separator(pathMatrix);
	    assign_material_identity(materialObject, fullPath.c_str(),
		dp->d_namep, directTypeLabel, revision);
	    leaf->addChild(materialObject);
	    database_source_add_realized_child(source, leaf);
	    source->clearSourceBounds();
	    return 1;
	}

	const int drawMode = source_record_draw_mode(source);
	const bool wireGeometry = primitive_uses_wire_in_mesh_mode(internalType) ||
	    ((drawMode == BOBOL_LOD_DRAW_WIRE ||
	      (drawMode == BOBOL_LOD_DRAW_SHADED_BOTS &&
	       (!validInternal.local.idb_meth ||
		!validInternal.local.idb_meth->ft_indexed_face_set))) &&
	     internalType != ID_BOT);
	{
	    SbBox3f localBounds;
	    if (source_view_lod_active(source))
		(void)local_bounds_from_internal(&validInternal.local, localBounds);
	    Obol::PartGeometryBuilder generated;
	    int generatedGeometry = 0;
	    BObolSourceMeshRequest sourceMeshRequest;
	    bool lodBacked = false;
	    if (internalType == ID_PNTS) {
		generatedGeometry = cad_points_part_geometry_from_pnts(
		    static_cast<const struct rt_pnts_internal *>(
			validInternal.local.idb_ptr), generated);
	    } else if (wireGeometry) {
		generatedGeometry = cad_wire_part_geometry_from_lod_realization_internal(
		    &validInternal.local, source, localBounds, generated,
		    &generatedViewDependentCsgGeometry);
		if (!generatedGeometry)
		    generatedGeometry = cad_wire_part_geometry_from_plot_internal(
			&validInternal.local, source, generated);
	    } else {
		const struct rt_bot_internal *bot = internalType == ID_BOT ?
		    static_cast<const struct rt_bot_internal *>(
			validInternal.local.idb_ptr) : NULL;
		if (internalType == ID_BREP &&
		    source->lodBotThreshold.getValue() > 0 &&
		    validInternal.local.idb_meth &&
		    validInternal.local.idb_meth->ft_indexed_face_set) {
		    const struct bg_tess_tol ttol = source_tess_tol(source);
		    const struct bn_tol tol = BN_TOL_INIT_TOL;
		    std::shared_ptr<BObolStagedSourceMesh> staged =
			cad_staged_mesh_from_primitive_face_set(
			    dbip, dp, &validInternal.local, &ttol, &tol,
			    revision, sourceMeshRequest,
			    stream ? source_stream_cancelled : nullptr, stream);
		    if (stream && stream->isCancelled())
			return 0;
		    if (staged) {
			sourceMeshRequest.meshAssetPath = fullPath.c_str();
			sourceMeshRequest.meshAssetName = dp->d_namep;
			struct BObolMeshLodCacheStatus cacheStatus =
			    BOBOL_MESH_LOD_CACHE_STATUS_INIT;
			if (bobol_mesh_lod_cache_store_mesh_variant(
				dbip, dp->d_namep,
				staged->points, staged->pointCount,
				staged->normals, staged->faces,
				staged->faceCount, staged->contentKey,
				staged->shadedCullBackfaces,
				&cacheStatus) == BRLCAD_OK &&
			    cad_wire_part_geometry_from_aabb(
				sourceMeshRequest.bounds, generated)) {
			    if (staged->featureEdgePoints &&
				staged->featureEdgePointCount >= 2)
				(void)bobol_mesh_lod_cache_store_feature_edges(
				    dbip, cacheStatus.cache_key,
				    staged->featureEdgePoints,
				    staged->featureEdgePointCount);
			    sourceMeshRequest.meshAssetContentHash =
				cacheStatus.cache_key;
			    generatedGeometry = 1;
			    lodBacked = true;
			}
		    }
		}
		if (!generatedGeometry && bot &&
		    source->lodBotThreshold.getValue() > 0 &&
		    bot->num_faces >= source->lodBotThreshold.getValue() &&
		    cad_source_mesh_request_from_bot(sourceMeshRequest, bot)) {
		    sourceMeshRequest.meshAssetPath = fullPath.c_str();
		    sourceMeshRequest.meshAssetName = dp->d_namep;
		    if (cad_wire_part_geometry_from_aabb(sourceMeshRequest.bounds,
			    generated)) {
			generatedGeometry = 1;
			lodBacked = true;
		    }
		}
		if (!generatedGeometry) {
		    generatedGeometry = cad_mesh_part_geometry_from_internal(
			&validInternal.local, source, generated);
	    }
		if (generatedGeometry &&
		    drawMode == BOBOL_LOD_DRAW_HIDDEN_LINE)
		    (void)cad_mesh_append_hidden_line_edges(generated);
	    }
		if (generatedGeometry) {
		    const char *geometryKind = internalType == ID_PNTS ? "point" :
			(wireGeometry ? "line" :
			 (lodBacked ? "aabb" : "surface"));
		if (primitive_is_annotation(internalType, directTypeLabel)) {
		    directTypeLabel = "annotation";
		    geometryKind = "annotation";
		}
		if (wireGeometry || internalType == ID_PNTS)
		    cache->storeMeshVListCadGeometry(cacheKey,
			std::move(generated), directTypeLabel, geometryKind,
			localBounds.isEmpty() ? NULL : &localBounds, false, NULL,
			generatedViewDependentCsgGeometry);
		else
		    cache->storeMeshCadGeometry(cacheKey, std::move(generated),
			directTypeLabel, geometryKind, NULL, lodBacked,
			lodBacked ? &sourceMeshRequest : NULL);
		cachedWire = cache->findMeshVListCadGeometry(cacheKey);
		cachedMesh = cache->findMeshCadGeometry(cacheKey);
	    }
	}
    }
    bobol_performance_counter_add(
	(sharedVListShape || sharedMeshShape || hadCachedCad) ?
	BOBOL_PERF_MESH_CACHE_HITS :
	BOBOL_PERF_MESH_CACHE_MISSES, 1);

    const char *typeLabel = sharedVListShape ?
			    sharedVListShape->sourceType.getValue().getString() :
			    (sharedMeshShape ?
			     sharedMeshShape->sourceType.getValue().getString() :
			     (cachedWire && !cachedWire->sourceType.empty() ?
			      cachedWire->sourceType.c_str() :
			      (cachedMesh && !cachedMesh->sourceType.empty() ?
			       cachedMesh->sourceType.c_str() : NULL)));
    if (!sharedVListShape && !sharedMeshShape && !cachedWire && !cachedMesh) {
	owned_leaf_internal validInternal;
	if (rt_db_get_internal(&validInternal.local, dp, dbip, NULL) < 0 ||
	    !internal_payload_magic_valid(&validInternal.local)) {
	    SbString msg;
	    msg.sprintf("%s: direct compact leaf mesh internal fetch failed",
			fullPath.c_str());
	    source->realizationDiagnostic = msg;
	    if (validInternal.local.idb_ptr)
		rt_db_free_internal(&validInternal.local);
	    return -1;
	}
	validInternal.ownsLocal = true;

	typeLabel = primitive_type_label(&validInternal.local);
	const int internalType = validInternal.local.idb_type;
	SbBox3f localBounds;
	if (source_view_lod_active(source))
	    (void)local_bounds_from_internal(&validInternal.local, localBounds);
	if (internalType == ID_MATERIAL) {
	    SoBRLMaterialObject *materialObject = material_object_from_internal(
		static_cast<struct rt_material_internal *>(
		    validInternal.local.idb_ptr));
	    if (!materialObject) {
		SbString msg;
		msg.sprintf("%s: material object realization failed",
		    fullPath.c_str());
		source->realizationDiagnostic = msg;
		return -1;
	    }
	    SoSeparator *leaf = new SoSeparator;
	    assign_material_identity(materialObject, fullPath.c_str(),
		dp->d_namep, typeLabel, revision);
	    leaf->addChild(materialObject);
	    database_source_add_realized_child(source, leaf);
	    source->clearSourceBounds();
	    return 1;
	}

	if (internalType == ID_PNTS) {
	    sharedVListShape = vlist_from_pnts(
		static_cast<const struct rt_pnts_internal *>(
		    validInternal.local.idb_ptr));
	    if (sharedVListShape)
		assign_shared_geometry_identity(sharedVListShape,
		    dp->d_namep, typeLabel, revision, "point");
	} else if (primitive_uses_wire_in_mesh_mode(internalType)) {
	    sharedVListShape = vlist_from_lod_realization_internal(
		&validInternal.local, source, localBounds);
	    if (!sharedVListShape)
		sharedVListShape = vlist_from_plot_internal(&validInternal.local,
		    source);
	    if (sharedVListShape) {
		assign_shared_geometry_identity(sharedVListShape,
		    dp->d_namep, typeLabel, revision, "line");
		if (primitive_is_annotation(internalType, typeLabel)) {
		    sharedVListShape->sourceType = "annotation";
		    sharedVListShape->geometryKind = "annotation";
		}
	    }
	} else if ((source_record_draw_mode(source) == BOBOL_LOD_DRAW_WIRE ||
		    (source_record_draw_mode(source) ==
			BOBOL_LOD_DRAW_SHADED_BOTS &&
		     (!validInternal.local.idb_meth ||
		      !validInternal.local.idb_meth->ft_indexed_face_set))) &&
			   internalType != ID_BOT) {
	    sharedVListShape = vlist_from_lod_realization_internal(
		&validInternal.local, source, localBounds);
	    if (!sharedVListShape)
		sharedVListShape = vlist_from_plot_internal(&validInternal.local,
		    source);
	    if (sharedVListShape)
		assign_shared_geometry_identity(sharedVListShape,
		    dp->d_namep, typeLabel, revision, "line");
	} else {
	    sharedMeshShape = mesh_from_internal(&validInternal.local, source);
	    if (sharedMeshShape)
		assign_shared_geometry_identity(sharedMeshShape,
		    dp->d_namep, typeLabel, revision, "surface");
	}

	if (!sharedVListShape && !sharedMeshShape) {
	    SbString msg;
	    msg.sprintf(
		"%s: direct compact leaf mesh conversion/tessellation failed for primitive type '%s'",
		fullPath.c_str(), typeLabel ? typeLabel : "");
	    source->realizationDiagnostic = msg;
	    return -1;
	}

	if (sharedVListShape) {
	    typeLabel = sharedVListShape->sourceType.getValue().getString();
	} else {
	    typeLabel = sharedMeshShape->sourceType.getValue().getString();
	}
    }

    BObolMaterialColorSweep materialSweep(dbip);
    BObolCompactOccurrence occurrence;
    if (sharedVListShape || cachedWire) {
	const char *geometryKind = sharedVListShape ?
	    sharedVListShape->geometryKind.getValue().getString() :
	    (cachedWire && !cachedWire->geometryKind.empty() ?
	     cachedWire->geometryKind.c_str() : "line");
	occurrence.geometry = cachedWire ? cachedWire->geometry :
	    std::shared_ptr<const Obol::PartGeometry>();
	occurrence.viewDependentCsgGeometry = cachedWire ?
	    (cachedWire->viewDependentCsgGeometry ? TRUE : FALSE) :
	    (generatedViewDependentCsgGeometry ? TRUE : FALSE);
	if (!occurrence.geometry && sharedVListShape) {
	    Obol::PartGeometryBuilder generated;
	    if (cad_vlist_part_geometry(sharedVListShape, generated))
		occurrence.geometry = cache->storeMeshVListCadGeometry(cacheKey,
		    std::move(generated), typeLabel, geometryKind);
	}
	occurrence.summary = compact_occurrence_database_summary(source, NULL, NULL,
	    fullPath.c_str(), dp->d_namep,
	    geometryKind && BU_STR_EQUAL(geometryKind, "annotation") ?
	    "annotation" : typeLabel,
	    geometryKind, revision, BObolRealizedShapeSummary::SHAPE_VLIST, &materialSweep);
    } else {
	const char *geometryKind = sharedMeshShape ?
	    sharedMeshShape->geometryKind.getValue().getString() :
	    (cachedMesh && !cachedMesh->geometryKind.empty() ?
	     cachedMesh->geometryKind.c_str() : "surface");
	if (sharedMeshShape) {
	    sharedMeshShape->drawMode = source_record_draw_mode(source);
	    sharedMeshShape->hiddenLine =
		source_record_draw_mode(source) ==
		BOBOL_LOD_DRAW_HIDDEN_LINE ? TRUE : FALSE;
	    if (typeLabel && BU_STR_EQUAL(typeLabel, "bot") &&
		source->lodBotThreshold.getValue() > 0)
		publish_lod_mesh_if_available(sharedMeshShape, source, dbip,
		    dp->d_namep);
	}
	occurrence.geometry = cachedMesh ? cachedMesh->geometry :
	    std::shared_ptr<const Obol::PartGeometry>();
	if (!occurrence.geometry && sharedMeshShape) {
	    Obol::PartGeometryBuilder generated;
	    if (cad_mesh_part_geometry(sharedMeshShape, generated))
		occurrence.geometry = cache->storeMeshCadGeometry(cacheKey,
		    std::move(generated), typeLabel, geometryKind, NULL,
		    sharedMeshShape->isLodBackedMesh());
	}
	occurrence.lodBacked = sharedMeshShape ?
	    sharedMeshShape->isLodBackedMesh() :
	    (cachedMesh && cachedMesh->lodBacked ? TRUE : FALSE);
	if (sharedMeshShape)
	    occurrence.sourceMeshRequestValid =
		sharedMeshShape->makeSourceMeshRequest(
		    occurrence.sourceMeshRequest);
	else if (cachedMesh && cachedMesh->sourceMeshRequestValid) {
	    occurrence.sourceMeshRequestValid = TRUE;
	    occurrence.sourceMeshRequest = cachedMesh->sourceMeshRequest;
	}
	occurrence.summary = compact_occurrence_database_summary(source, NULL, NULL,
	    fullPath.c_str(), dp->d_namep, typeLabel, geometryKind, revision,
	    BObolRealizedShapeSummary::SHAPE_MESH, &materialSweep);
	if (sharedMeshShape) {
	    BObolRealizedShapeSummary meshSummary;
	    realized_mesh_shape_summary(sharedMeshShape, meshSummary);
	    occurrence.summary.lodAvailable = meshSummary.lodAvailable;
	    occurrence.summary.lodActiveCut = meshSummary.lodActiveCut;
	    occurrence.summary.lodFaceCount = meshSummary.lodFaceCount;
	    occurrence.summary.lodPointCount = meshSummary.lodPointCount;
	    occurrence.summary.lodOriginalPointCount =
		meshSummary.lodOriginalPointCount;
	    occurrence.summary.lodNormalCount = meshSummary.lodNormalCount;
	    occurrence.summary.lodHasSnappedPoints =
		meshSummary.lodHasSnappedPoints;
	    occurrence.summary.lodHasNormals = meshSummary.lodHasNormals;
	    occurrence.summary.lodBoundsMin = meshSummary.lodBoundsMin;
	    occurrence.summary.lodBoundsMax = meshSummary.lodBoundsMax;
	}
	if (occurrence.sourceMeshRequestValid)
	    compact_source_mesh_request_sync(occurrence.sourceMeshRequest,
		occurrence.summary);
	if (occurrence.sourceMeshRequestValid)
	    compact_summary_lod_from_source_mesh_request(occurrence.summary,
		occurrence.sourceMeshRequest);
	if (occurrence.sourceMeshRequestValid)
	    cache_mesh_cad_source_request(cache, cacheKey,
		occurrence.sourceMeshRequest);
    }

    occurrence.occurrenceIndex = source->occurrenceIndex.getValue();
    occurrence.booleanOperation = source->booleanOperation.getValue();
    occurrence.localTransform = pathMatrix;
    const int compacted = source->setCompactOccurrence(occurrence);
    if (compacted > 0)
	publish_direct_compact_occurrence(source, stream, dp, occurrence);
    return compacted > 0 ? 1 : 0;
}

static bool
compact_stream_pca_bucket(std::array<int64_t, 3> &bucket,
	const struct bg_pca_frame &frame)
{
    for (size_t axis = 0; axis < bucket.size(); axis++) {
	const double value = static_cast<double>(frame.singular_values[axis]);
	if (value <= SMALL_FASTF) {
	    bucket[axis] = std::numeric_limits<int64_t>::min();
	    continue;
	}
	const double scaled = log2(value) * 4096.0;
	if (!std::isfinite(scaled) ||
	    scaled > static_cast<double>(std::numeric_limits<int64_t>::max()) ||
	    scaled < static_cast<double>(std::numeric_limits<int64_t>::min()))
	    return false;
	bucket[axis] = static_cast<int64_t>(llround(scaled));
    }
    return true;
}

static bool
compact_stream_lod_pca_signature(
	compact_stream_lod_reuse_entry &entry,
	const struct rt_bot_internal *bot)
{
    if (entry.signatureValid)
	return true;
    if (!bot || !bot->vertices || !bot->faces ||
	!bot->num_vertices || !bot->num_faces ||
	bg_trimesh_pca_get_signature(&entry.signature, bot->faces,
	    bot->num_faces, reinterpret_cast<const point_t *>(bot->vertices),
	    bot->num_vertices, VUNITIZE_TOL, 1.0e-6) != BRLCAD_OK ||
	!compact_stream_pca_bucket(entry.bucket, entry.signature.frame))
	return false;

    const double characteristicExtent =
	static_cast<double>(entry.signature.frame.singular_values[0]) /
	sqrt(static_cast<double>(bot->num_vertices));
    if (std::isfinite(characteristicExtent) && characteristicExtent > 0.0)
	entry.comparisonTolerance = static_cast<fastf_t>(std::max(
	    static_cast<double>(VUNITIZE_TOL),
	    characteristicExtent * 1.0e-9));
    entry.signatureValid = true;
    return true;
}

/* Exact count matching alone is a poor PCA broad phase for generated vehicle
 * meshes: thousands of unrelated BoTs commonly share one topology size.  Hash
 * a bounded, deterministic sample of edge lengths before scanning the full
 * mesh.  Squared edge lengths are invariant under the rigid transforms PCA
 * reuse accepts, and quantized logarithms tolerate the roundoff introduced by
 * xpush.  A match is only permission to run the existing exact PCA/equality
 * check, so collisions cannot cause incorrect geometry reuse.  Vertex/face
 * reordering may produce a safe false negative and simply forgo optimization. */
bool
compact_stream_lod_sample_fingerprint(uint64_t &fingerprint,
	const struct rt_bot_internal *bot)
{
    fingerprint = 0;
    if (!bot || !bot->vertices || !bot->faces ||
	!bot->num_vertices || !bot->num_faces)
	return false;

    const size_t sampleCount = std::min<size_t>(32, bot->num_faces);
    uint64_t hash = 1469598103934665603ULL;
    const auto mix = [&hash](uint64_t word) {
	hash ^= word;
	hash *= 1099511628211ULL;
    };
    mix(static_cast<uint64_t>(bot->num_vertices));
    mix(static_cast<uint64_t>(bot->num_faces));
    for (size_t sample = 0; sample < sampleCount; sample++) {
	const size_t face = sampleCount > 1 ?
	    sample * (bot->num_faces - 1) / (sampleCount - 1) : 0;
	const int *indices = &bot->faces[face * 3];
	for (size_t edge = 0; edge < 3; edge++) {
	    const int first = indices[edge];
	    const int second = indices[(edge + 1) % 3];
	    if (first < 0 || second < 0 ||
		static_cast<size_t>(first) >= bot->num_vertices ||
		static_cast<size_t>(second) >= bot->num_vertices)
		return false;
	    const fastf_t *a = &bot->vertices[static_cast<size_t>(first) * 3];
	    const fastf_t *b = &bot->vertices[static_cast<size_t>(second) * 3];
	    const double dx = static_cast<double>(a[X] - b[X]);
	    const double dy = static_cast<double>(a[Y] - b[Y]);
	    const double dz = static_cast<double>(a[Z] - b[Z]);
	    const double lengthSquared = dx * dx + dy * dy + dz * dz;
	    if (!std::isfinite(lengthSquared) || lengthSquared < 0.0)
		return false;
	    int64_t quantized = std::numeric_limits<int64_t>::min();
	    if (lengthSquared > SMALL_FASTF) {
		const double scaled = log2(lengthSquared) * 262144.0;
		if (!std::isfinite(scaled) ||
		    scaled > static_cast<double>(
			std::numeric_limits<int64_t>::max()) ||
		    scaled < static_cast<double>(
			std::numeric_limits<int64_t>::min()))
		    return false;
		quantized = static_cast<int64_t>(llround(scaled));
	    }
	    mix(static_cast<uint64_t>(quantized));
	}
    }
    fingerprint = hash;
    return true;
}

void
compact_stream_lod_asset_record_store(struct db_i *dbip,
	struct directory *objectDp,
	const BObolSourceMeshRequest &objectRequest,
	const BObolSourceMeshRequest &assetRequest,
	const SbMatrix &assetToObject)
{
    if (!dbip || !objectDp || !objectDp->d_namep ||
	assetRequest.meshAssetName.getLength() == 0 ||
	objectRequest.bounds.isEmpty() || assetRequest.meshAssetBounds.isEmpty())
	return;

    BObolDrawLodAssetRecord record;
    bobol_draw_lod_asset_record_init(&record);
    bu_strlcpy(record.assetName,
	assetRequest.meshAssetName.getString(), sizeof(record.assetName));
    record.faceCount = assetRequest.faceCount;
    record.pointCount = assetRequest.pointCount;
    const SbVec3f objectMin = objectRequest.bounds.getMin();
    const SbVec3f objectMax = objectRequest.bounds.getMax();
    const SbVec3f assetMin = assetRequest.meshAssetBounds.getMin();
    const SbVec3f assetMax = assetRequest.meshAssetBounds.getMax();
    VSET(record.boundsMin, objectMin[0], objectMin[1], objectMin[2]);
    VSET(record.boundsMax, objectMax[0], objectMax[1], objectMax[2]);
    VSET(record.assetBoundsMin, assetMin[0], assetMin[1], assetMin[2]);
    VSET(record.assetBoundsMax, assetMax[0], assetMax[1], assetMax[2]);
    for (size_t row = 0; row < 4; row++)
	for (size_t column = 0; column < 4; column++)
	    record.assetToObject[column * 4 + row] =
		static_cast<fastf_t>(assetToObject[row][column]);
    (void)bobol_draw_lod_asset_cache_store(dbip, objectDp->d_namep,
	&record);
}

static const BObolCachedPartGeometry *
compact_stream_lod_cached_asset(realize_walk_data *data,
	struct db_i *dbip, struct directory *dp,
	const std::string &objectCacheKey)
{
    if (!data || !data->cache || !data->source || !dbip || !dp ||
	!dp->d_namep || data->source->lodBotThreshold.getValue() == 0)
	return NULL;

    BObolDrawLodAssetRecord record;
    if (bobol_draw_lod_asset_cache_get(dbip, dp->d_namep, &record) !=
	BRLCAD_OK ||
	record.faceCount < data->source->lodBotThreshold.getValue())
	return NULL;

    struct directory *assetDp =
	db_lookup(dbip, record.assetName, LOOKUP_QUIET);
    if (assetDp == RT_DIR_NULL)
	return NULL;
    BObolSourceMeshRequest assetRequest;
    assetRequest.faceCount = record.faceCount;
    assetRequest.pointCount = record.pointCount;
    assetRequest.bounds = SbBox3f(
	SbVec3f(record.assetBoundsMin[X], record.assetBoundsMin[Y],
	    record.assetBoundsMin[Z]),
	SbVec3f(record.assetBoundsMax[X], record.assetBoundsMax[Y],
	    record.assetBoundsMax[Z]));
    assetRequest.meshAssetBounds = assetRequest.bounds;
    assetRequest.meshAssetName = record.assetName;
    assetRequest.meshAssetPath = record.assetName;

    std::string assetCacheKey = realize_geometry_cache_key(assetDp);
    SbBox3f unusedBounds;
    source_lod_cache_key_append(assetCacheKey, data->source, unusedBounds);
    const BObolCachedPartGeometry *assetGeometry =
	data->cache->findMeshCadGeometry(assetCacheKey);
    if (!assetGeometry) {
	Obol::PartGeometryBuilder generated;
	if (!cad_wire_part_geometry_from_aabb(assetRequest.bounds, generated))
	    return NULL;
	data->cache->storeMeshCadGeometry(assetCacheKey, std::move(generated),
	    "bot", "aabb", &assetRequest.bounds, true, &assetRequest);
	assetGeometry = data->cache->findMeshCadGeometry(assetCacheKey);
    }
    if (!assetGeometry || !assetGeometry->geometry ||
	!assetGeometry->sourceMeshRequestValid)
	return NULL;

    const SbMatrix assetToObject = mat_to_sbmatrix(record.assetToObject);
    if (objectCacheKey != assetCacheKey) {
	const SbBox3f objectBounds(
	    SbVec3f(record.boundsMin[X], record.boundsMin[Y],
		record.boundsMin[Z]),
	    SbVec3f(record.boundsMax[X], record.boundsMax[Y],
		record.boundsMax[Z]));
	BObolSourceMeshRequest objectRequest =
	    assetGeometry->sourceMeshRequest;
	objectRequest.meshAssetTransform = assetToObject;
	data->cache->storeMeshCadGeometryReference(objectCacheKey,
	    assetGeometry->geometry, assetToObject, "bot", "aabb",
	    &objectBounds, true, &objectRequest);
    }
    data->stream_lod_asset_hits++;
    if (getenv("BOBOL_DRAW_TIMING_VERBOSE"))
	bu_log("[obol-timing] stream LoD asset cache: %s -> %s\n",
	    dp->d_namep, record.assetName);
    return data->cache->findMeshCadGeometry(objectCacheKey);
}

static bool
compact_stream_lod_transformed_reuse(
	realize_walk_data *data, struct db_i *dbip, struct directory *dp,
	const char *path, const std::string &cacheKey,
	const struct rt_bot_internal *bot,
	const BObolSourceMeshRequest &sourceMeshRequest)
{
    if (!data || !data->cache || !dbip || !dp || !bot || !bot->vertices ||
	!bot->faces || !bot->num_vertices || !bot->num_faces ||
	(bot->bot_flags & RT_BOT_HAS_SURFACE_NORMALS))
	return false;

    compact_stream_lod_reuse_entry candidate;
    candidate.dp = dp;
    candidate.cacheKey = cacheKey;
    candidate.sourceMeshRequest = sourceMeshRequest;
    candidate.sourceMeshRequest.meshAssetPath = path ? path : "";
    candidate.sourceMeshRequest.meshAssetName =
	dp->d_namep ? dp->d_namep : "";
    candidate.vertexCount = bot->num_vertices;
    candidate.faceCount = bot->num_faces;
    candidate.mode = bot->mode;
    candidate.orientation = bot->orientation;
    candidate.sampleFingerprintValid =
	compact_stream_lod_sample_fingerprint(candidate.sampleFingerprint, bot);

    /* Face/vertex counts, BoT mode, and orientation are exact, essentially
     * free broad-phase invariants.  The bounded edge fingerprint then
     * distinguishes the common case where thousands of unrelated meshes share
     * those counts.  Do not make those shapes pay for a full PCA traversal:
     * keep the first as an unevaluated representative and calculate signatures
     * only when a later occurrence could actually be a transformed copy. */
    bool haveBroadCandidate = false;
    for (const compact_stream_lod_reuse_entry &representative :
	data->stream_lod_reuse) {
	if (representative.vertexCount == candidate.vertexCount &&
	    representative.faceCount == candidate.faceCount &&
	    representative.mode == candidate.mode &&
	    representative.orientation == candidate.orientation &&
	    (!candidate.sampleFingerprintValid ||
	     !representative.sampleFingerprintValid ||
	     representative.sampleFingerprint == candidate.sampleFingerprint)) {
	    haveBroadCandidate = true;
	    break;
	}
    }
    if (!haveBroadCandidate) {
	compact_stream_lod_asset_record_store(dbip, dp, sourceMeshRequest,
	    candidate.sourceMeshRequest, SbMatrix::identity());
	data->stream_lod_pca_deferred++;
	if (getenv("BOBOL_DRAW_TIMING_VERBOSE"))
	    bu_log("[obol-timing] stream PCA: %s registered deferred "
		   "(no broad candidate)\n",
		   dp->d_namep ? dp->d_namep : "?");
	data->stream_lod_reuse.push_back(std::move(candidate));
	return false;
    }

    if (!compact_stream_lod_pca_signature(candidate, bot)) {
	compact_stream_lod_asset_record_store(dbip, dp, sourceMeshRequest,
	    candidate.sourceMeshRequest, SbMatrix::identity());
	data->stream_lod_reuse.push_back(std::move(candidate));
	return false;
    }
    data->stream_lod_pca_evaluated++;

    size_t plausibleCandidates = 0;
    for (compact_stream_lod_reuse_entry &representative :
	data->stream_lod_reuse) {
	if (representative.vertexCount != candidate.vertexCount ||
	    representative.faceCount != candidate.faceCount ||
	    representative.mode != candidate.mode ||
	    representative.orientation != candidate.orientation ||
	    (candidate.sampleFingerprintValid &&
	     representative.sampleFingerprintValid &&
	     representative.sampleFingerprint != candidate.sampleFingerprint))
	    continue;

	if (!data->stream_lod_cached_representative_valid ||
	    data->stream_lod_cached_representative_dp != representative.dp) {
	    if (data->stream_lod_cached_representative_valid) {
		rt_db_free_internal(
		    &data->stream_lod_cached_representative);
		RT_DB_INTERNAL_INIT(
		    &data->stream_lod_cached_representative);
		data->stream_lod_cached_representative_valid = false;
		data->stream_lod_cached_representative_dp = NULL;
	    }
	    if (rt_db_get_internal(
		    &data->stream_lod_cached_representative,
		    representative.dp, dbip, NULL) < 0 ||
		data->stream_lod_cached_representative.idb_type != ID_BOT ||
		!data->stream_lod_cached_representative.idb_ptr) {
		if (data->stream_lod_cached_representative.idb_ptr)
		    rt_db_free_internal(
			&data->stream_lod_cached_representative);
		RT_DB_INTERNAL_INIT(
		    &data->stream_lod_cached_representative);
		continue;
	    }
	    data->stream_lod_cached_representative_dp = representative.dp;
	    data->stream_lod_cached_representative_valid = true;
	    data->stream_lod_representative_imports++;
	}
	const struct rt_bot_internal *representativeBot =
	    static_cast<const struct rt_bot_internal *>(
		data->stream_lod_cached_representative.idb_ptr);
	if (!representativeBot) {
	    continue;
	}
	if (!compact_stream_lod_pca_signature(representative,
		representativeBot)) {
	    continue;
	}
	bool nearby = true;
	for (size_t axis = 0; axis < candidate.bucket.size(); axis++) {
	    if (representative.bucket[axis] ==
		    std::numeric_limits<int64_t>::min() ||
		candidate.bucket[axis] ==
		    std::numeric_limits<int64_t>::min()) {
		if (representative.bucket[axis] != candidate.bucket[axis])
		    nearby = false;
		continue;
	    }
	    if (llabs(representative.bucket[axis] -
		    candidate.bucket[axis]) > 1)
		nearby = false;
	}
	if (!nearby) {
	    continue;
	}
	plausibleCandidates++;
	const fastf_t tolerance = std::max(
	    representative.comparisonTolerance,
	    candidate.comparisonTolerance);
	const bool equal = bg_trimesh_pca_equal(&representative.signature,
	    representativeBot->faces, representativeBot->num_faces,
	    reinterpret_cast<const point_t *>(representativeBot->vertices),
	    representativeBot->num_vertices, &candidate.signature, bot->faces,
	    bot->num_faces, reinterpret_cast<const point_t *>(bot->vertices),
	    bot->num_vertices, tolerance) == 0;
	if (!equal)
	    continue;

	mat_t representativeToCandidate;
	if (bg_pca_frame_relative_matrix(representativeToCandidate,
		&representative.signature.frame,
		&candidate.signature.frame) != BRLCAD_OK)
	    continue;
	const BObolCachedPartGeometry *geometry =
	    data->cache->findMeshCadGeometry(representative.cacheKey);
	if (!geometry || !geometry->geometry ||
	    !geometry->sourceMeshRequestValid)
	    continue;
	const SbMatrix transform =
	    mat_to_sbmatrix(representativeToCandidate);
	compact_stream_lod_asset_record_store(dbip, dp, sourceMeshRequest,
	    geometry->sourceMeshRequest, transform);
	const SbBox3f bounds = database_source_transform_bounds(
	    geometry->bounds, transform);
	BObolSourceMeshRequest reusedRequest = geometry->sourceMeshRequest;
	reusedRequest.meshAssetTransform = transform;
	data->cache->storeMeshCadGeometryReference(cacheKey,
	    geometry->geometry, transform,
	    geometry->sourceType.empty() ? "bot" :
		geometry->sourceType.c_str(),
	    geometry->geometryKind.empty() ? "surface" :
		geometry->geometryKind.c_str(),
	    &bounds, true, &reusedRequest);
	data->stream_lod_pca_reused++;
	if (getenv("BOBOL_DRAW_TIMING_VERBOSE"))
	    bu_log("[obol-timing] stream PCA: %s reuses %s "
		   "(tol %.6g, %zu candidates)\n",
		   dp->d_namep ? dp->d_namep : "?",
		   representative.dp && representative.dp->d_namep ?
		       representative.dp->d_namep : "?",
		   tolerance, plausibleCandidates);
	return true;
    }

    compact_stream_lod_asset_record_store(dbip, dp, sourceMeshRequest,
	candidate.sourceMeshRequest, SbMatrix::identity());
    if (getenv("BOBOL_DRAW_TIMING_VERBOSE"))
	bu_log("[obol-timing] stream PCA: %s registered "
	       "(tol %.6g, %zu candidates)\n",
	       dp->d_namep ? dp->d_namep : "?",
	       candidate.comparisonTolerance, plausibleCandidates);
    data->stream_lod_reuse.push_back(std::move(candidate));
    return false;
}

static union tree *
    realize_mesh_leaf(struct db_tree_state *tsp,
		      const struct db_full_path *pathp,
		      struct directory *dp,
		      void *client_data)
{
    struct realize_walk_data *data = static_cast<struct realize_walk_data *>(client_data);
    if (!data || !data->source || !pathp || !tsp || !tsp->ts_dbip ||
	!dp)
	return TREE_NULL;

    /* A streaming realization that has been cancelled stops tessellating the
     * remaining leaves promptly; the partial result is discarded by the pump. */
    if (data->stream_sink && data->stream_sink->isCancelled())
	return make_nop_tree();

    BObolDrawingPath drawing(*tsp, *pathp,
	static_cast<BObolMaterialColorSweep *>(data->material_sweep));
    tsp = &drawing.state;
    pathp = &drawing.path;

    std::string walkOccurrenceIdentity;
    if (data->compact_index) {
	const std::string identity = realize_walk_instance_identity(tsp, pathp);
	if (identity.empty()) {
	    data->compact_unsupported = 1;
	    return TREE_NULL;
	}
	if (!data->compact_seen_instances.insert(identity).second)
	    return make_nop_tree();
	walkOccurrenceIdentity = realize_walk_occurrence_identity(pathp);
    }

    /*
     * Mesh prefill covers unthresholded ordinary shaded leaves.  Publish
     * point, wire, and thresholded mesh cases directly instead of making a
     * transient Coin carrier only to convert it into cached PartGeometry.
     */
    if (data->compact_index) {
	SbBox3f cacheBounds;
	std::string cacheKey = realize_geometry_cache_key(dp);
	source_lod_cache_key_append(cacheKey, data->source, cacheBounds,
	    dp->d_minor_type == DB5_MINORTYPE_BRLCAD_BREP);
	const BObolCachedPartGeometry *cachedWire =
	    data->cache->findMeshVListCadGeometry(cacheKey);
	const BObolCachedPartGeometry *cachedMesh =
	    data->cache->findMeshCadGeometry(cacheKey);
	bool generatedViewDependentCsgGeometry = cachedWire ?
	    cachedWire->viewDependentCsgGeometry : false;
	if (cachedWire && !source_cached_wire_matches_mesh_presentation(
		data->source, cachedWire->sourceType.c_str(),
		cachedWire->geometryKind.c_str()))
	    cachedWire = NULL;
	if (!source_cached_mesh_matches_presentation(data->source, dp))
	    cachedMesh = NULL;
	const bool hadCachedWire = cachedWire != NULL;
	if (!cachedWire && !cachedMesh) {
	    if (dp->d_minor_type == DB5_MINORTYPE_BRLCAD_BOT)
		cachedMesh = compact_stream_lod_cached_asset(data,
		    tsp->ts_dbip, dp, cacheKey);
	}
	if (!cachedWire && !cachedMesh) {
	    owned_leaf_internal validInternal;
	    struct rt_db_internal *localIntern =
		import_walk_leaf_internal(tsp, dp, &validInternal);
	    if (!localIntern) {
		data->failed_shapes++;
		set_leaf_import_diagnostic(data, pathp,
			validInternal.ownsLocal ? &validInternal.local : NULL);
		return TREE_NULL;
	    }
	    if (database_source_terminal_empty_bot(localIntern))
		return make_nop_tree();

	    const int internalType = localIntern->idb_type;
	    const int drawMode = source_record_draw_mode(data->source);
	    const bool wireGeometry =
		primitive_uses_wire_in_mesh_mode(internalType) ||
		((drawMode == BOBOL_LOD_DRAW_WIRE ||
		  (drawMode == BOBOL_LOD_DRAW_SHADED_BOTS &&
		   (!localIntern->idb_meth ||
		    !localIntern->idb_meth->ft_indexed_face_set))) &&
		 internalType != ID_BOT);
	    if (internalType == ID_PNTS || wireGeometry) {
		SbBox3f localBounds;
		if (source_view_lod_active(data->source))
		    (void)local_bounds_from_internal(localIntern, localBounds);
		Obol::PartGeometryBuilder generated;
		int generatedGeometry = 0;
		if (internalType == ID_PNTS) {
		    generatedGeometry = cad_points_part_geometry_from_pnts(
			static_cast<const struct rt_pnts_internal *>(
			    localIntern->idb_ptr), generated);
		} else {
		    generatedGeometry =
			cad_wire_part_geometry_from_lod_realization_internal(
			    localIntern, data->source, localBounds, generated,
			    &generatedViewDependentCsgGeometry);
		    if (!generatedGeometry)
			generatedGeometry =
			    cad_wire_part_geometry_from_plot_internal(localIntern,
				data->source, generated);
		}
		if (generatedGeometry) {
		    const char *typeLabel = primitive_type_label(localIntern);
		    const char *geometryKind = internalType == ID_PNTS ? "point" :
			"line";
		    if (primitive_is_annotation(internalType, typeLabel)) {
			typeLabel = "annotation";
			geometryKind = "annotation";
		    }
		    data->cache->storeMeshVListCadGeometry(cacheKey,
			std::move(generated), typeLabel, geometryKind,
			localBounds.isEmpty() ? NULL : &localBounds, false, NULL,
			generatedViewDependentCsgGeometry);
		    cachedWire = data->cache->findMeshVListCadGeometry(cacheKey);
		}
	    } else if (data->source->lodBotThreshold.getValue() > 0) {
		Obol::PartGeometryBuilder generated;
		BObolSourceMeshRequest sourceMeshRequest;
		bool lodBacked = false;
		bool transformedReuse = false;
		const struct rt_bot_internal *bot = internalType == ID_BOT ?
		    static_cast<const struct rt_bot_internal *>(
			localIntern->idb_ptr) : NULL;
		int generatedGeometry = 0;
		if (bot && bot->num_faces >=
		    data->source->lodBotThreshold.getValue() &&
		    cad_source_mesh_request_from_bot(sourceMeshRequest, bot) &&
		    cad_wire_part_geometry_from_aabb(sourceMeshRequest.bounds,
			generated)) {
		    generatedGeometry = 1;
		    lodBacked = true;
		    char *assetPath = db_path_to_string(pathp);
		    sourceMeshRequest.meshAssetPath =
			assetPath ? assetPath : dp->d_namep;
		    sourceMeshRequest.meshAssetName = dp->d_namep;
		    /*
		     * The AABB is already useful drawing data.  Publish it before
		     * PCA matching/cache registration, which can be expensive for
		     * a first-seen very large BoT.  A later occurrence with the
		     * same path and AABB geometry upgrades this live entry in
		     * place by adding its source-mesh request; the LoD provider can
		     * then replace the box with progressively richer PoP data.
		     */
		    if (data->stream_sink &&
			!data->stream_sink->isCancelled()) {
			BObolCompactOccurrence provisional;
			provisional.geometry = bobol_cad_build_geometry(
			    generated, "provisional large-mesh bounds");
			if (provisional.geometry) {
			    provisional.localTransform =
				mat_to_sbmatrix(tsp->ts_mat);
			    const char *provisionalPath = assetPath ? assetPath :
				(dp->d_namep ? dp->d_namep : "");
			    provisional.summary =
				compact_occurrence_database_summary(
				    data->source, tsp, pathp,
				    provisionalPath,
				    dp->d_namep,
				    primitive_type_label(localIntern),
				    "aabb", data->revision,
				    BObolRealizedShapeSummary::SHAPE_MESH,
				    static_cast<BObolMaterialColorSweep *>(
					data->material_sweep));
			    provisional.occurrenceIndex =
				pathp->fp_cinst && pathp->fp_len ?
				static_cast<uint32_t>(
				    DB_FULL_PATH_GET_COMB_INST(pathp,
					pathp->fp_len - 1)) : 0;
			    provisional.booleanOperation =
				(tsp->ts_sofar & TS_SOFAR_MINUS) ?
				SoBRLDatabaseSource::BOOLEAN_SUBTRACT :
				((tsp->ts_sofar & TS_SOFAR_INTER) ?
				 SoBRLDatabaseSource::BOOLEAN_INTERSECT :
				 SoBRLDatabaseSource::BOOLEAN_UNION);
			    realize_walk_stream_push(data, provisional);
			}
		    }
		    transformedReuse =
			compact_stream_lod_transformed_reuse(data,
			    tsp->ts_dbip, dp,
			    sourceMeshRequest.meshAssetPath.getString(),
			    cacheKey, bot, sourceMeshRequest);
		    if (assetPath)
			bu_free(assetPath, "stream LoD asset path");
		} else {
		    generatedGeometry = cad_mesh_part_geometry_from_internal(
			localIntern, data->source, generated);
		}
		if (generatedGeometry &&
		    drawMode == BOBOL_LOD_DRAW_HIDDEN_LINE)
		    (void)cad_mesh_append_hidden_line_edges(generated);
		if (generatedGeometry) {
		    const char *typeLabel = primitive_type_label(localIntern);
		    if (!transformedReuse)
			data->cache->storeMeshCadGeometry(cacheKey,
			    std::move(generated), typeLabel,
			    lodBacked ? "aabb" : "surface", NULL,
			    lodBacked,
			    lodBacked ? &sourceMeshRequest : NULL);
		    cachedMesh = data->cache->findMeshCadGeometry(cacheKey);
		}
	    }
	}
	if (cachedWire) {
	    bobol_performance_counter_add(hadCachedWire ?
		BOBOL_PERF_MESH_CACHE_HITS : BOBOL_PERF_MESH_CACHE_MISSES,
		1);
	    char *path = db_path_to_string(pathp);
	    const char *typeLabel = cachedWire->sourceType.empty() ? "wire" :
		cachedWire->sourceType.c_str();
	    const char *geometryKind = cachedWire->geometryKind.empty() ? "line" :
		cachedWire->geometryKind.c_str();
	    compact_occurrence_build input;
	    input.occurrence.geometry = cachedWire->geometry;
	    input.occurrence.viewDependentCsgGeometry =
		cachedWire->viewDependentCsgGeometry ? TRUE : FALSE;
	    input.occurrence.localTransform = mat_to_sbmatrix(tsp->ts_mat);
	    input.occurrence.summary = compact_occurrence_database_summary(
		data->source, tsp, pathp, path, dp->d_namep,
		geometryKind && BU_STR_EQUAL(geometryKind, "annotation") ?
		"annotation" : typeLabel,
		geometryKind, data->revision,
		BObolRealizedShapeSummary::SHAPE_VLIST,
		static_cast<BObolMaterialColorSweep *>(data->material_sweep));
	    input.occurrence.occurrenceIndex =
		data->source->occurrenceIndex.getValue();
	    input.occurrence.booleanOperation =
		data->source->booleanOperation.getValue();
	    input.semantic = compact_semantic_from_summary(
		input.occurrence.summary);
	    input.dashed = (tsp->ts_sofar & TS_SOFAR_MINUS) ? TRUE : FALSE;
	    const size_t entryCount = data->compact_index->entries.size();
	    compact_add_occurrence(data->source, *data->compact_index, input,
		data->compact_ordinal, data->compact_unsupported);
	    compact_apply_walk_identity(data->source, *data->compact_index,
		entryCount, tsp, pathp, walkOccurrenceIdentity);
	    if (data->compact_index->entries.size() > entryCount)
		realize_walk_stream_push_current(data, input.occurrence,
		    *data->compact_index, entryCount);
	    SbBox3f bounds = database_source_transform_bounds(
		compact_part_geometry_bounds(cachedWire->geometry),
		input.occurrence.localTransform);
	    realize_walk_extend_bounds(data, bounds);
	    data->realized_shapes++;
	    if (path)
		bu_free(path, "db_path_to_string");
	    return make_nop_tree();
	}
    }

    SoBRLVListShape *sharedVListShape = NULL;
    SoBRLMeshShape *sharedMeshShape = NULL;
    SbBox3f cacheBounds;
    std::string cacheKey = realize_geometry_cache_key(dp);
    source_lod_cache_key_append(cacheKey, data->source, cacheBounds,
	dp->d_minor_type == DB5_MINORTYPE_BRLCAD_BREP);
    BObolRealizationCacheMap<SoBRLVListShape *>::iterator foundVList =
	data->cache->sharedMeshVListGeometry.find(cacheKey);
    if (foundVList != data->cache->sharedMeshVListGeometry.end()) {
	sharedVListShape = foundVList->second;
    } else {
	BObolRealizationCacheMap<SoBRLMeshShape *>::iterator foundMesh =
	    data->cache->sharedMeshGeometry.find(cacheKey);
	if (foundMesh != data->cache->sharedMeshGeometry.end())
	    sharedMeshShape = foundMesh->second;
    }
    const BObolCachedPartGeometry *cachedWire = data->compact_index ?
	data->cache->findMeshVListCadGeometry(cacheKey) : NULL;
    const BObolCachedPartGeometry *cachedMesh = data->compact_index ?
	data->cache->findMeshCadGeometry(cacheKey) : NULL;
    if (sharedVListShape &&
	!source_cached_wire_matches_mesh_presentation(data->source,
	    sharedVListShape->sourceType.getValue().getString(),
	    sharedVListShape->geometryKind.getValue().getString()))
	sharedVListShape = NULL;
    if (cachedWire && !source_cached_wire_matches_mesh_presentation(
	    data->source, cachedWire->sourceType.c_str(),
	    cachedWire->geometryKind.c_str()))
	cachedWire = NULL;
    if (!source_cached_mesh_matches_presentation(data->source, dp)) {
	sharedMeshShape = NULL;
	cachedMesh = NULL;
    }
    bobol_performance_counter_add(
	(sharedVListShape || sharedMeshShape || cachedWire || cachedMesh) ?
	BOBOL_PERF_MESH_CACHE_HITS :
	BOBOL_PERF_MESH_CACHE_MISSES, 1);

    const char *typeLabel = sharedVListShape ?
			    sharedVListShape->sourceType.getValue().getString() :
			    (sharedMeshShape ?
			     sharedMeshShape->sourceType.getValue().getString() :
			     (cachedWire && !cachedWire->sourceType.empty() ?
			      cachedWire->sourceType.c_str() :
			      (cachedMesh && !cachedMesh->sourceType.empty() ?
			       cachedMesh->sourceType.c_str() : NULL)));
    if (!sharedVListShape && !sharedMeshShape && !cachedWire && !cachedMesh) {
	owned_leaf_internal validInternal;
	struct rt_db_internal *localIntern =
	    import_walk_leaf_internal(tsp, dp, &validInternal);
	if (!localIntern) {
	    data->failed_shapes++;
	    set_leaf_import_diagnostic(data, pathp,
		validInternal.ownsLocal ? &validInternal.local : NULL);
	    return TREE_NULL;
	}
	if (database_source_terminal_empty_bot(localIntern))
	    return make_nop_tree();

	typeLabel = primitive_type_label(localIntern);
	const int internalType = localIntern->idb_type;
	SbBox3f localBounds;
	if (source_view_lod_active(data->source))
	    (void)local_bounds_from_internal(localIntern, localBounds);
	if (internalType == ID_MATERIAL) {
	    SoBRLMaterialObject *materialObject =
		material_object_from_internal(static_cast<struct rt_material_internal *>(localIntern->idb_ptr));
	    if (!materialObject) {
		data->failed_shapes++;
		set_walk_diagnostic(data, pathp,
				    "material object realization failed");
		return TREE_NULL;
	    }
	    char *path = db_path_to_string(pathp);
	    SoSeparator *leaf = new SoSeparator;
	    assign_material_identity(materialObject, path, dp->d_namep,
				     typeLabel, data->revision);
	    leaf->addChild(materialObject);
	    database_source_add_realized_child(data->source, leaf);
	    data->realized_shapes++;
	    if (path)
		bu_free(path, "db_path_to_string");
	    return make_nop_tree();
	}

	if (internalType == ID_PNTS) {
	    sharedVListShape = vlist_from_pnts(
				   static_cast<const struct rt_pnts_internal *>(localIntern->idb_ptr));
	    if (sharedVListShape)
		assign_shared_geometry_identity(sharedVListShape,
						dp->d_namep, typeLabel, data->revision, "point");
	} else if (primitive_uses_wire_in_mesh_mode(internalType)) {
	    sharedVListShape = vlist_from_lod_realization_internal(localIntern,
		data->source, localBounds);
	    if (!sharedVListShape)
		sharedVListShape = vlist_from_plot_internal(localIntern,
		    data->source);
	    if (sharedVListShape) {
		assign_shared_geometry_identity(sharedVListShape,
						dp->d_namep, typeLabel, data->revision, "line");
		if (primitive_is_annotation(internalType, typeLabel)) {
		    sharedVListShape->sourceType = "annotation";
		    sharedVListShape->geometryKind = "annotation";
		}
	    }
	} else if ((source_record_draw_mode(data->source) ==
		    BOBOL_LOD_DRAW_WIRE ||
		    (source_record_draw_mode(data->source) ==
			BOBOL_LOD_DRAW_SHADED_BOTS &&
		     (!localIntern->idb_meth ||
		      !localIntern->idb_meth->ft_indexed_face_set))) &&
			   internalType != ID_BOT) {
	    sharedVListShape = vlist_from_lod_realization_internal(localIntern,
		data->source, localBounds);
	    if (!sharedVListShape)
		sharedVListShape = vlist_from_plot_internal(localIntern,
		    data->source);
	    if (sharedVListShape)
		assign_shared_geometry_identity(sharedVListShape,
						dp->d_namep, typeLabel, data->revision, "line");
	} else {
	    /* Non-BOT mesh primitives realized on a cache miss.  BOTs are
	     * converted directly to compact geometry by the (parallel) prefill
	     * and hit the cache above, so they do not reach this build path. */
	    sharedMeshShape = mesh_from_internal(localIntern, data->source);
	    if (sharedMeshShape)
		assign_shared_geometry_identity(sharedMeshShape,
				dp->d_namep, typeLabel, data->revision, "surface");
	}

	if (!sharedVListShape && !sharedMeshShape) {
	    char reason[256] = {0};
	    data->failed_shapes++;
	    snprintf(reason, sizeof(reason),
		     "unsupported or failed mesh conversion/tessellation for primitive type '%s'",
		     typeLabel);
	    set_walk_diagnostic(data, pathp, reason);
	    return TREE_NULL;
	}

	if (sharedVListShape) {
	    if (!data->compact_index)
		data->cache->storeMeshVListGeometry(cacheKey, sharedVListShape);
	    typeLabel = sharedVListShape->sourceType.getValue().getString();
	} else {
	    if (!data->compact_index)
		data->cache->storeMeshGeometry(cacheKey, sharedMeshShape);
	    typeLabel = sharedMeshShape->sourceType.getValue().getString();
	}
    }

    char *path = db_path_to_string(pathp);
    if (data->compact_index) {
	const SbMatrix localMatrix = mat_to_sbmatrix(tsp->ts_mat);
	const size_t entryCount = data->compact_index->entries.size();
	compact_occurrence_build input;
	input.occurrence.localTransform = localMatrix;
	input.occurrence.occurrenceIndex =
	    data->source->occurrenceIndex.getValue();
	input.occurrence.booleanOperation =
	    data->source->booleanOperation.getValue();
	if (sharedVListShape || cachedWire) {
	    const char *geometryKind = sharedVListShape ?
		sharedVListShape->geometryKind.getValue().getString() :
		(cachedWire && !cachedWire->geometryKind.empty() ?
		 cachedWire->geometryKind.c_str() : "line");
	    input.occurrence.geometry =
		cachedWire ? cachedWire->geometry :
		std::shared_ptr<const Obol::PartGeometry>();
	    input.occurrence.viewDependentCsgGeometry = cachedWire &&
		cachedWire->viewDependentCsgGeometry ? TRUE : FALSE;
	    if (!input.occurrence.geometry && sharedVListShape) {
		Obol::PartGeometryBuilder generated;
		if (cad_vlist_part_geometry(sharedVListShape, generated))
		    input.occurrence.geometry =
			data->cache->storeMeshVListCadGeometry(cacheKey,
			    std::move(generated), typeLabel, geometryKind);
	    }
	    input.occurrence.summary = compact_occurrence_database_summary(
		data->source, tsp, pathp, path, dp->d_namep,
		geometryKind && BU_STR_EQUAL(geometryKind, "annotation") ?
		"annotation" : typeLabel,
		geometryKind, data->revision,
		BObolRealizedShapeSummary::SHAPE_VLIST,
		static_cast<BObolMaterialColorSweep *>(data->material_sweep));
	} else {
	    const char *geometryKind = sharedMeshShape ?
		sharedMeshShape->geometryKind.getValue().getString() :
		(cachedMesh && !cachedMesh->geometryKind.empty() ?
		 cachedMesh->geometryKind.c_str() : "surface");
	    if (sharedMeshShape) {
		sharedMeshShape->drawMode = source_record_draw_mode(data->source);
		sharedMeshShape->hiddenLine =
		    source_record_draw_mode(data->source) ==
		    BOBOL_LOD_DRAW_HIDDEN_LINE ? TRUE : FALSE;
		if (typeLabel && BU_STR_EQUAL(typeLabel, "bot") &&
		    data->source->lodBotThreshold.getValue() > 0)
		    publish_lod_mesh_if_available(sharedMeshShape, data->source,
			tsp->ts_dbip, dp->d_namep);
	    }
	    input.occurrence.geometry =
		cachedMesh ? cachedMesh->geometry :
		std::shared_ptr<const Obol::PartGeometry>();
	    if (cachedMesh)
		input.occurrence.geometryTransform = cachedMesh->geometryTransform;
	    if (!input.occurrence.geometry && sharedMeshShape) {
		Obol::PartGeometryBuilder generated;
		if (cad_mesh_part_geometry(sharedMeshShape, generated))
		    input.occurrence.geometry =
			data->cache->storeMeshCadGeometry(cacheKey,
			    std::move(generated), typeLabel, geometryKind, NULL,
			    sharedMeshShape->isLodBackedMesh());
	    }
	    input.occurrence.lodBacked = sharedMeshShape ?
		sharedMeshShape->isLodBackedMesh() :
		(cachedMesh && cachedMesh->lodBacked ? TRUE : FALSE);
	    if (sharedMeshShape)
		input.occurrence.sourceMeshRequestValid =
		    sharedMeshShape->makeSourceMeshRequest(
			input.occurrence.sourceMeshRequest);
	    else if (cachedMesh && cachedMesh->sourceMeshRequestValid) {
		input.occurrence.sourceMeshRequestValid = TRUE;
		input.occurrence.sourceMeshRequest =
		    cachedMesh->sourceMeshRequest;
	    }
	    input.occurrence.summary = compact_occurrence_database_summary(
		data->source, tsp, pathp, path, dp->d_namep, typeLabel,
		geometryKind,
		data->revision, BObolRealizedShapeSummary::SHAPE_MESH,
		static_cast<BObolMaterialColorSweep *>(data->material_sweep));
	    if (sharedMeshShape) {
		BObolRealizedShapeSummary meshSummary;
		realized_mesh_shape_summary(sharedMeshShape, meshSummary);
		input.occurrence.summary.lodAvailable = meshSummary.lodAvailable;
		input.occurrence.summary.lodActiveCut =
		    meshSummary.lodActiveCut;
		input.occurrence.summary.lodFaceCount = meshSummary.lodFaceCount;
		input.occurrence.summary.lodPointCount = meshSummary.lodPointCount;
		input.occurrence.summary.lodOriginalPointCount =
		    meshSummary.lodOriginalPointCount;
		input.occurrence.summary.lodNormalCount =
		    meshSummary.lodNormalCount;
		input.occurrence.summary.lodHasSnappedPoints =
		    meshSummary.lodHasSnappedPoints;
		input.occurrence.summary.lodHasNormals = meshSummary.lodHasNormals;
		input.occurrence.summary.lodBoundsMin = meshSummary.lodBoundsMin;
		input.occurrence.summary.lodBoundsMax = meshSummary.lodBoundsMax;
	    }
	    if (input.occurrence.sourceMeshRequestValid)
		compact_source_mesh_request_sync(
		    input.occurrence.sourceMeshRequest,
		    input.occurrence.summary);
	    if (input.occurrence.sourceMeshRequestValid)
		compact_summary_lod_from_source_mesh_request(
		    input.occurrence.summary, input.occurrence.sourceMeshRequest);
	    if (input.occurrence.sourceMeshRequestValid)
		cache_mesh_cad_source_request(data->cache, cacheKey,
		    input.occurrence.sourceMeshRequest);
	}
	if (!input.occurrence.geometry) {
	    data->compact_unsupported = 1;
	} else {
	    input.semantic = compact_semantic_from_summary(
		input.occurrence.summary);
	    compact_add_occurrence(data->source, *data->compact_index, input,
		data->compact_ordinal, data->compact_unsupported);
	    compact_apply_walk_identity(data->source, *data->compact_index,
		entryCount, tsp, pathp, walkOccurrenceIdentity);
	    if (data->compact_index->entries.size() > entryCount)
		realize_walk_stream_push_current(data, input.occurrence,
		    *data->compact_index, entryCount);
	}
	BObolCompactInstanceEntry *entry =
	    data->compact_index->entries.size() > entryCount ?
	    &data->compact_index->entries.back() : NULL;
	SbBox3f bounds = entry ?
	    database_source_transform_bounds(
		compact_part_geometry_bounds(entry->geometry),
		entry->localTransform) :
	    SbBox3f();
	realize_walk_extend_bounds(data, bounds);
    } else {
	SoSeparator *leaf = realize_instance_leaf_separator(tsp);
	if (sharedVListShape) {
	    SoBRLVListShape *vlistShape = new SoBRLVListShape;
	    assign_realized_identity(vlistShape, tsp, path, dp->d_namep,
		typeLabel, data->revision, data->source,
	    static_cast<BObolMaterialColorSweep *>(data->material_sweep));
	    vlistShape->setSharedGeometry(sharedVListShape);
	    const char *geometryKind =
		sharedVListShape->geometryKind.getValue().getString();
	    vlistShape->geometryKind = geometryKind && geometryKind[0] ?
		geometryKind : "line";
	    if (geometryKind && BU_STR_EQUAL(geometryKind, "annotation"))
		vlistShape->sourceType = "annotation";
	    leaf->addChild(vlistShape);
	} else {
	    SoBRLMeshShape *shape = mesh_instance_for_shared_geometry(sharedMeshShape);
	    assign_realized_identity(shape, tsp, path, dp->d_namep, typeLabel,
		data->revision, data->source,
	    static_cast<BObolMaterialColorSweep *>(data->material_sweep));
	    shape->setSharedGeometry(sharedMeshShape);
	    const char *geometryKind =
		sharedMeshShape->geometryKind.getValue().getString();
	    shape->geometryKind = geometryKind && geometryKind[0] ?
		geometryKind : "surface";
	    if (typeLabel && BU_STR_EQUAL(typeLabel, "bot") &&
		data->source->lodBotThreshold.getValue() > 0)
		publish_lod_mesh_if_available(shape, data->source, tsp->ts_dbip,
		    dp->d_namep);
	    leaf->addChild(shape);
	}
	database_source_add_realized_child(data->source, leaf);
    }
    data->realized_shapes++;
    if (path)
	bu_free(path, "db_path_to_string");

    return make_nop_tree();
}


static void
source_bounds_extend_points(SbBox3f &bounds,
			    const SoMFVec3f &points,
			    const SbMatrix &matrix)
{
    for (int i = 0; i < points.getNum(); i++) {
	SbVec3f transformed;
	matrix.multVecMatrix(points[i], transformed);
	bounds.extendBy(transformed);
    }
}


SbBool
source_bounds_for_realized_node(const SoNode *node,
				const SbMatrix &matrix,
				SbBox3f &bounds)
{
    bounds.makeEmpty();
    if (!node || node_is_source_placement_transform(node) ||
	node_is_auxiliary_vlist(node) || node_is_auxiliary_source(node))
	return FALSE;

    if (node->isOfType(SoBRLVListShape::getClassTypeId())) {
	const SoBRLVListShape *shape =
	    static_cast<const SoBRLVListShape *>(node);
	const SoBRLVListShape *geom = shape->getGeometrySource();
	if (!geom || geom->point.getNum() <= 0)
	    return FALSE;
	source_bounds_extend_points(bounds, geom->point, matrix);
	return bounds.isEmpty() ? FALSE : TRUE;
    }

    if (node->isOfType(SoBRLMeshShape::getClassTypeId())) {
	const SoBRLMeshShape *shape =
	    static_cast<const SoBRLMeshShape *>(node);
	const SoBRLMeshShape *geom = shape->getGeometrySource();
	if (!geom || geom->point.getNum() <= 0)
	    return FALSE;
	source_bounds_extend_points(bounds, geom->point, matrix);
	return bounds.isEmpty() ? FALSE : TRUE;
    }

    if (!node->isOfType(SoGroup::getClassTypeId()))
	return FALSE;

    const SoGroup *group = static_cast<const SoGroup *>(node);
    SbMatrix childMatrix = matrix;
    SbBool valid = FALSE;
    for (int i = 0; i < group->getNumChildren(); i++) {
	const SoNode *child = group->getChild(i);
	if (!child)
	    continue;
	if (child->isOfType(SoMatrixTransform::getClassTypeId())) {
	    const SoMatrixTransform *transform =
		static_cast<const SoMatrixTransform *>(child);
	    childMatrix.multRight(transform->matrix.getValue());
	    continue;
	}

	SbBox3f childBounds;
	if (source_bounds_for_realized_node(child, childMatrix,
					    childBounds)) {
	    bounds.extendBy(childBounds);
	    valid = TRUE;
	}
    }

    return valid && !bounds.isEmpty() ? TRUE : FALSE;
}


static void
update_source_bounds_from_realized_geometry(SoBRLDatabaseSource *source,
	SbBool exact = FALSE)
{
    if (!source)
	return;
    if (!exact && source->hasExactSourceBounds())
	return;

    SbBox3f bounds;
    bounds.makeEmpty();
    SbBool valid = FALSE;
    const SbMatrix identity = SbMatrix::identity();
    for (int i = 0; i < source->getNumChildren(); i++) {
	SbBox3f childBounds;
	if (source_bounds_for_realized_node(source->getChild(i), identity,
					    childBounds)) {
	    bounds.extendBy(childBounds);
	    valid = TRUE;
	}
    }

    if (valid && !bounds.isEmpty()) {
	(void)source->setSourceBoundsState(TRUE, bounds.getMin(),
					   bounds.getMax(), exact);
    } else {
	source->clearSourceBounds();
    }
}

int
source_has_auxiliary_children(const SoBRLDatabaseSource *source)
{
    if (!source)
	return 0;

    for (int i = 0; i < source->getNumChildren(); i++) {
	SoNode *child = source->getChild(i);
	if (node_is_auxiliary_vlist(child) || node_is_auxiliary_source(child))
	    return 1;
    }
    return 0;
}

void
cad_shape_color(const SbBool selected,
		const SbColor &selectedColor,
		const SbBool highlighted,
		const SbColor &highlightedColor,
		const SbBool ghosted,
		const SbColor &ghostedColor,
		const SbBool colorOverride,
		const SbColor &overrideColor,
		const SbBool materialColorValid,
		const SbColor &materialColor,
		const SbColor &fallbackColor,
		float transparency,
		SbColor4f &colorOut)
{
    SbColor color = fallbackColor;
    float alpha = 1.0f;

    if (highlighted) {
	color = highlightedColor;
    } else if (selected) {
	color = selectedColor;
    } else if (ghosted) {
	color = ghostedColor;
	alpha = 0.35f;
    } else if (colorOverride) {
	color = overrideColor;
    } else if (materialColorValid) {
	color = materialColor;
    }

    if (transparency > 0.0f) {
	if (transparency > 1.0f)
	    transparency = 1.0f;
	alpha *= (1.0f - transparency);
    }

    colorOut = SbColor4f(color[0], color[1], color[2], alpha);
}


static void
mark_source_realized_current(SoBRLDatabaseSource *source)
{
    if (!source)
	return;

    source->realizedRevision = source->sourceRevision.getValue();
    source->realizedSourceRevision = source->sourceRevision.getValue();
    source->realizedInputsRevision = source->inputsRevision.getValue();
    source->realizedViewRevision = source->viewRevision.getValue();
    source->realizationStatus = SoBRLDatabaseSource::REALIZED;
    source->realizationDiagnostic = "";
    source->realizationIdentity = source_realization_identity(source);
    source->stale = FALSE;
    source->staleReason = SoBRLDatabaseSource::STALE_NONE;
}

static bool
comb_tree_has_missing_member(struct db_i *dbip, const union tree *tp,
    std::unordered_set<const struct directory *> &visited)
{
    if (!dbip || !tp)
	return false;
    switch (tp->tr_op) {
	case OP_DB_LEAF: {
	    if (!tp->tr_l.tl_name || !tp->tr_l.tl_name[0])
		return true;
	    struct directory *dp = db_lookup(dbip, tp->tr_l.tl_name,
		LOOKUP_QUIET);
	    if (!dp)
		return true;
	    if (!(dp->d_flags & RT_DIR_COMB))
		return false;
	    if (!visited.insert(dp).second)
		return false;
	    struct rt_db_internal intern;
	    RT_DB_INTERNAL_INIT(&intern);
	    if (rt_db_get_internal(&intern, dp, dbip, NULL) < 0)
		return true;
	    bool missing = false;
	    if (intern.idb_minor_type == DB5_MINORTYPE_BRLCAD_COMBINATION &&
		intern.idb_ptr) {
		const struct rt_comb_internal *comb =
		    static_cast<const struct rt_comb_internal *>(
			intern.idb_ptr);
		missing = comb_tree_has_missing_member(dbip, comb->tree,
		    visited);
	    }
	    rt_db_free_internal(&intern);
	    return missing;
	}
	case OP_UNION:
	case OP_INTERSECT:
	case OP_SUBTRACT:
	case OP_XOR:
	    return comb_tree_has_missing_member(dbip, tp->tr_b.tb_left,
		    visited) ||
		comb_tree_has_missing_member(dbip, tp->tr_b.tb_right,
		    visited);
	case OP_NOT:
	case OP_GUARD:
	case OP_XNOP:
	    return comb_tree_has_missing_member(dbip, tp->tr_b.tb_left,
		visited);
	default:
	    return false;
    }
}

static bool
database_path_has_missing_member(struct db_i *dbip, const char *treeName)
{
    if (!dbip || !treeName || !treeName[0])
	return true;
    struct db_full_path fp;
    db_full_path_init(&fp);
    if (db_string_to_path(&fp, dbip, treeName) < 0 || fp.fp_len == 0) {
	db_free_full_path(&fp);
	return true;
    }
    struct directory *dp = DB_FULL_PATH_CUR_DIR(&fp);
    db_free_full_path(&fp);
    if (!dp)
	return true;
    if (!(dp->d_flags & RT_DIR_COMB))
	return false;
    struct rt_db_internal intern;
    RT_DB_INTERNAL_INIT(&intern);
    if (rt_db_get_internal(&intern, dp, dbip, NULL) < 0)
	return true;
    bool missing = false;
    if (intern.idb_minor_type == DB5_MINORTYPE_BRLCAD_COMBINATION &&
	intern.idb_ptr) {
	std::unordered_set<const struct directory *> visited;
	visited.insert(dp);
	const struct rt_comb_internal *comb =
	    static_cast<const struct rt_comb_internal *>(intern.idb_ptr);
	missing = comb_tree_has_missing_member(dbip, comb->tree, visited);
    }
    rt_db_free_internal(&intern);
    return missing;
}

static int
finish_empty_compact_realization(SoBRLDatabaseSource *source,
    BObolCompactOccurrenceStream *stream)
{
    remove_non_auxiliary_children(source);
    if (stream) {
	stream->setPreparationWorkCount(0);
	stream->completePreparationWork();
	stream->setCoverageBoundsComplete(true);
    }
    source->clearSourceBounds();
    mark_source_realized_current(source);
    bobol_performance_counter_add(BOBOL_PERF_CAD_COMPACT_SOURCES, 1);
    return 1;
}

int
bobol_database_source_construct_wireframe_compact_with_cache(
    SoBRLDatabaseSource *source,
    BObolDatabaseSourceRealizationCache *cache,
    BObolCompactOccurrenceStream *stream)
{
    BObolPerformanceTimer timer(BOBOL_PERF_WIRE_REALIZE_US);
    if (timer.active())
	bobol_performance_counter_add(BOBOL_PERF_WIRE_REALIZE_CALLS, 1);

    BObolDatabaseSourceRealizationCache localCache;
    if (!cache)
	cache = &localCache;

    if (!source)
	return -1;

    if (source_uses_evaluated_path_realization(source))
	return 0;

    source->d->compactHandleSourceId = source_stable_compact_handle_id(source);

    source->realizationDiagnostic = "";
    if (!source->d->dbip) {
	source->realizationDiagnostic = "database source has no database";
	return -1;
    }

    std::string treeNameStorage =
	database_lookup_path_from_source_path(source->path.getValue());
    const char *treeName = treeNameStorage.c_str();
    if (!treeName[0]) {
	source->realizationDiagnostic = "database source path is empty";
	return -1;
    }

    (void)treeName;
    const uint32_t revision = source->sourceRevision.getValue();
    int directRealized = 0;
    {
	BObolPerformanceTimer directTimer(BOBOL_PERF_DIRECT_LEAF_US);
	if (directTimer.active())
	    bobol_performance_counter_add(BOBOL_PERF_DIRECT_LEAF_CALLS, 1);
	directRealized = realize_direct_leaf_wireframe_compact(source, cache,
	    revision, stream);
	if (directTimer.active()) {
	    if (directRealized > 0) {
		bobol_performance_counter_add(
		    BOBOL_PERF_DIRECT_LEAF_REALIZED, 1);
	    } else if (directRealized < 0) {
		bobol_performance_counter_add(
		    BOBOL_PERF_DIRECT_LEAF_FAILED, 1);
	    } else {
		bobol_performance_counter_add(
		    BOBOL_PERF_DIRECT_LEAF_FALLBACK, 1);
	    }
	}
    }

    if (directRealized > 0) {
	SbBox3f semanticBounds;
	if (source_bounds_from_database_path(source, treeName, semanticBounds))
	    (void)source->setSourceBoundsState(TRUE, semanticBounds.getMin(),
		semanticBounds.getMax(), TRUE);
	mark_source_realized_current(source);
	return 1;
    }
    if (directRealized < 0) {
	remove_non_auxiliary_children(source);
	source->discardCompactInstanceHistory();
	source->realizationIdentity = "";
	return -1;
    }

    struct db_tree_state init_state;
    db_init_db_tree_state(&init_state, source->d->dbip);
    init_state.ts_stop_at_regions = 0;

    BObolMaterialColorSweep materialSweep(source->d->dbip, treeName);
    realize_walk_data data;
    data.source = source;
    data.cache = cache;
    data.revision = revision;
    data.compact_index = std::make_unique<BObolCompactInstanceIndex>();
    data.stream_sink = stream;
    data.material_sweep = &materialSweep;

    const char *av[1] = {treeName};
    const int ret = db_walk_tree_leaf_instances(source->d->dbip, 1, av, 1,
	&init_state, NULL, NULL, realize_leaf, &data);
    db_free_db_tree_state(&init_state);

    const bool emptyWalk = ret >= 0 && data.realized_shapes == 0 &&
	data.failed_shapes == 0 && !data.compact_unsupported &&
	data.compact_index->entries.empty();
    const bool hasMissingMember = emptyWalk &&
	database_path_has_missing_member(source->d->dbip, treeName);
    if (emptyWalk && !hasMissingMember) {
	source->installCompactInstanceIndex(std::move(data.compact_index), TRUE,
	    source->d->compactHandleSourceId);
	source->markCompiledAssemblyDirty();
	return finish_empty_compact_realization(source, stream);
    }

    if (ret < 0 || data.realized_shapes <= 0 || data.failed_shapes > 0 ||
	data.compact_unsupported || data.compact_index->entries.empty()) {
	const size_t compactEntryCount = data.compact_index->entries.size();
	remove_non_auxiliary_children(source);
	source->discardCompactInstanceHistory();
	source->realizationIdentity = "";
	if (data.diagnostic.getLength() > 0)
	    source->realizationDiagnostic = data.diagnostic;
	else {
	    SbString diagnostic;
	    diagnostic.sprintf(
		"%s: compact wireframe realization produced no usable "
		"occurrences (walk=%d, leaves=%zu, realized=%d, failed=%d, "
		"unsupported=%d, entries=%zu, instance_ids=%d)",
		treeName, ret, data.visited_leaves, data.realized_shapes,
		data.failed_shapes, data.compact_unsupported,
		compactEntryCount,
		db_uses_instance_specifiers(source->d->dbip));
	    source->realizationDiagnostic = diagnostic;
	}
	return ret < 0 || data.failed_shapes > 0 || hasMissingMember ? -1 : 0;
    }

    source->installCompactInstanceIndex(std::move(data.compact_index), TRUE,
	source->d->compactHandleSourceId);
    source->markCompiledAssemblyDirty();

    if (stream)
	(void)close_compact_stream_contract(source, stream);

    const SbBool preserveExact = source->hasExactSourceBounds();

    SbBox3f semanticBounds;
    if (!preserveExact && source_bounds_from_database_path(source, treeName,
	    semanticBounds))
	(void)source->setSourceBoundsState(TRUE, semanticBounds.getMin(),
	    semanticBounds.getMax(), TRUE);
    else if (data.compact_bounds_valid && !data.compact_bounds.isEmpty() &&
	!preserveExact)
	set_source_bounds_from_presentation(source, data.compact_bounds);
    else if (!preserveExact &&
	(!data.compact_bounds_valid || data.compact_bounds.isEmpty()))
	source->clearSourceBounds();
    mark_source_realized_current(source);
    bobol_performance_counter_add(BOBOL_PERF_CAD_COMPACT_SOURCES, 1);
    bobol_performance_counter_add(BOBOL_PERF_CAD_COMPACT_INSTANCES,
	static_cast<uint64_t>(source->d->compactIndex->entries.size()));
    return 1;
}

SbBool
bobol_database_source_construct_wireframe_with_cache(
    SoBRLDatabaseSource *source,
    BObolDatabaseSourceRealizationCache *cache)
{
    BObolPerformanceTimer timer(BOBOL_PERF_WIRE_REALIZE_US);
    if (timer.active())
	bobol_performance_counter_add(BOBOL_PERF_WIRE_REALIZE_CALLS, 1);

    BObolDatabaseSourceRealizationCache localCache;
    if (!cache)
	cache = &localCache;

    if (!source)
	return FALSE;

    source->realizationDiagnostic = "";
    if (!source->d->dbip) {
	source->realizationDiagnostic = "database source has no database";
	return FALSE;
    }

    std::string treeNameStorage =
	database_lookup_path_from_source_path(source->path.getValue());
    const char *treeName = treeNameStorage.c_str();
    if (!treeName[0]) {
	source->realizationDiagnostic = "database source path is empty";
	return FALSE;
    }

    remove_non_auxiliary_children(source);
    source->discardCompactInstanceHistory();
    (void)remove_source_placement_transform(source);

    const uint32_t revision = source->sourceRevision.getValue();
    if (source_uses_evaluated_wire_realization(source)) {
	if (realize_evaluated_wire_source(source, revision) > 0) {
	    mark_source_realized_current(source);
	    /* Evaluated wire is a terminal representation, not a construction
	     * geometry union.  Prefer librt's representation-independent path
	     * bound so progressive and explicit autoview share one camera.  Some
	     * valid evaluated paths (for example air-only assemblies) are omitted
	     * by rt_obj_bounds' ordinary solid policy; in that case the evaluated
	     * result itself is the authoritative representation and its bound can
	     * safely close the readiness contract. */
	    SbBox3f semanticBounds;
	    if (source_bounds_from_database_path(source, treeName,
		    semanticBounds))
		(void)source->setSourceBoundsState(TRUE,
		    semanticBounds.getMin(), semanticBounds.getMax(), TRUE);
	    else
		update_source_bounds_from_realized_geometry(source, TRUE);
	    source->syncRealizedShapeOwnerState();
	    return TRUE;
	}
	remove_non_auxiliary_children(source);
	source->realizationIdentity = "";
	return FALSE;
    }

    int directRealized = 0;
    {
	BObolPerformanceTimer directTimer(BOBOL_PERF_DIRECT_LEAF_US);
	if (directTimer.active())
	    bobol_performance_counter_add(BOBOL_PERF_DIRECT_LEAF_CALLS, 1);
	directRealized = realize_direct_leaf_wireframe(source, cache, revision);
	if (directTimer.active()) {
	    if (directRealized > 0) {
		bobol_performance_counter_add(
		    BOBOL_PERF_DIRECT_LEAF_REALIZED, 1);
	    } else if (directRealized < 0) {
		bobol_performance_counter_add(
		    BOBOL_PERF_DIRECT_LEAF_FAILED, 1);
	    } else {
		bobol_performance_counter_add(
		    BOBOL_PERF_DIRECT_LEAF_FALLBACK, 1);
	    }
	}
    }
    if (directRealized > 0) {
	SbBox3f semanticBounds;
	if (source_bounds_from_database_path(source, treeName, semanticBounds))
	    (void)source->setSourceBoundsState(TRUE, semanticBounds.getMin(),
		semanticBounds.getMax(), TRUE);
	mark_source_realized_current(source);
	SbBox3f sourceBounds;
	if (!source->getSourceBounds(sourceBounds))
	    update_source_bounds_from_realized_geometry(source);
	source->syncRealizedShapeOwnerState();
	return TRUE;
    }
    if (directRealized < 0) {
	remove_non_auxiliary_children(source);
	source->realizationIdentity = "";
	return FALSE;
    }

    struct db_tree_state init_state;
    db_init_db_tree_state(&init_state, source->d->dbip);
    init_state.ts_stop_at_regions = 0;

    BObolMaterialColorSweep materialSweep(source->d->dbip, treeName);
    struct realize_walk_data data;
    data.source = source;
    data.cache = cache;
    data.revision = source->sourceRevision.getValue();
    data.material_sweep = &materialSweep;
    data.realized_shapes = 0;
    data.failed_shapes = 0;

    const char *av[1] = { treeName };
    int ret = db_walk_tree_leaf_instances(source->d->dbip, 1, av, 1, &init_state,
					  NULL, NULL, realize_leaf, &data);
    db_free_db_tree_state(&init_state);

    if (ret < 0 || data.realized_shapes <= 0 || data.failed_shapes > 0) {
	remove_non_auxiliary_children(source);
	source->realizationIdentity = "";
	if (data.diagnostic.getLength() > 0) {
	    source->realizationDiagnostic = data.diagnostic;
	} else if (data.realized_shapes <= 0) {
	    SbString msg;
	    msg.sprintf("%s: no drawable wireframe geometry realized", treeName);
	    source->realizationDiagnostic = msg;
	} else {
	    SbString msg;
	    msg.sprintf("%s: wireframe realization failed", treeName);
	    source->realizationDiagnostic = msg;
	}
	return FALSE;
    }

    mark_source_realized_current(source);
    update_source_bounds_from_realized_geometry(source);
    source->syncRealizedShapeOwnerState();
    return TRUE;
}

SbBool
SoBRLDatabaseSource::realizeDatabaseMesh(void)
{
    return this->realizeDatabaseMesh(NULL);
}

SbBool
SoBRLDatabaseSource::realizeDatabaseMesh(BObolCompactOccurrenceStream *stream)
{
    BObolDatabaseSourceRealizationCache cache;
    if (source_uses_evaluated_points_realization(this))
	return bobol_database_source_realize_mesh_with_cache(this, &cache);
    return bobol_database_source_realize_mesh_compact_with_cache(
	this, &cache, stream) > 0 ? TRUE : FALSE;
}


int
bobol_database_source_construct_mesh_compact_with_cache(
    SoBRLDatabaseSource *source,
    BObolDatabaseSourceRealizationCache *cache,
    BObolCompactOccurrenceStream *stream)
{
    BObolPerformanceTimer timer(BOBOL_PERF_MESH_REALIZE_US);
    if (timer.active())
	bobol_performance_counter_add(BOBOL_PERF_MESH_REALIZE_CALLS, 1);

    BObolDatabaseSourceRealizationCache localCache;
    if (!cache)
	cache = &localCache;

    if (!source)
	return -1;

    if (source_uses_evaluated_path_realization(source))
	return 0;

    source->d->compactHandleSourceId = source_stable_compact_handle_id(source);

    source->realizationDiagnostic = "";
    if (!source->d->dbip) {
	source->realizationDiagnostic = "database source has no database";
	return -1;
    }

    std::string treeNameStorage =
	database_lookup_path_from_source_path(source->path.getValue());
    const char *treeName = treeNameStorage.c_str();
    if (!treeName[0]) {
	source->realizationDiagnostic = "database source path is empty";
	return -1;
    }

    std::shared_ptr<std::mutex> lodRealizationMutex;
    std::unique_lock<std::mutex> lodRealizationLock;
    if (source->lodBotThreshold.getValue() > 0) {
	lodRealizationMutex = compact_stream_lod_realization_mutex(
	    source->d->dbip, treeName);
	const int64_t waitStart = bu_gettime();
	lodRealizationLock = std::unique_lock<std::mutex>(
	    *lodRealizationMutex);
	const int64_t waitMicroseconds = bu_gettime() - waitStart;
	if (getenv("BOBOL_DRAW_TIMING") && waitMicroseconds >= 1000)
	    bu_log("[obol-timing] stream LoD single-flight: root=%s "
		   "stream=%d waited %.1f ms\n", treeName, stream ? 1 : 0,
		   static_cast<double>(waitMicroseconds) / 1000.0);
    }

    (void)treeName;
    const uint32_t revision = source->sourceRevision.getValue();
    const bool serializedBotCoverage = stream &&
	bobol_database_source_uses_serialized_bot_coverage(source, source->d->dbip);
    int directRealized = 0;
    if (!serializedBotCoverage) {
	BObolPerformanceTimer directTimer(BOBOL_PERF_DIRECT_LEAF_US);
	if (directTimer.active())
	    bobol_performance_counter_add(BOBOL_PERF_DIRECT_LEAF_CALLS, 1);
	directRealized = realize_direct_leaf_mesh_compact(source, cache,
	    revision, stream);
	if (directTimer.active()) {
	    if (directRealized > 0) {
		bobol_performance_counter_add(
		    BOBOL_PERF_DIRECT_LEAF_REALIZED, 1);
	    } else if (directRealized < 0) {
		bobol_performance_counter_add(
		    BOBOL_PERF_DIRECT_LEAF_FAILED, 1);
	    } else {
		bobol_performance_counter_add(
		    BOBOL_PERF_DIRECT_LEAF_FALLBACK, 1);
	    }
	}
    }

    if (directRealized > 0) {
	SbBox3f semanticBounds;
	if (source_bounds_from_database_path(source, treeName, semanticBounds))
	    (void)source->setSourceBoundsState(TRUE, semanticBounds.getMin(),
		semanticBounds.getMax(), TRUE);
	mark_source_realized_current(source);
	return 1;
    }
    if (directRealized < 0) {
	remove_non_auxiliary_children(source);
	source->discardCompactInstanceHistory();
	source->realizationIdentity = "";
	return -1;
    }

    /* Prefill is a batch optimization for synchronous static realization.
     * It is the wrong latency and memory tradeoff for progressive BoTs: the
     * occurrence walk already performs bounded online PCA while structural
     * boxes remain visible.  Running both paths can import two candidate/
     * representative pairs concurrently. */
    if (!stream && source->lodBotThreshold.getValue() == 0 &&
	compact_mesh_prefill_cache(source, cache, treeName, NULL) < 0) {
	remove_non_auxiliary_children(source);
	source->discardCompactInstanceHistory();
	source->realizationIdentity = "";
	return -1;
    }

    bool authoritativeStream = false;
    int streamedCoverage = 0;
    if (stream && source->lodBotThreshold.getValue() > 0 &&
	!stream->hasWarmCoverageComplete()) {
	streamedCoverage = compact_stream_publish_parallel_coverage(source,
	    cache, treeName, stream, revision, &authoritativeStream);
    }
    if (streamedCoverage < 0) {
	remove_non_auxiliary_children(source);
	source->discardCompactInstanceHistory();
	source->realizationIdentity = "";
	return -1;
    }

    if (authoritativeStream) {
	/* The detached worker has no reason to retain a second copy of the
	 * streamed compact registry.  Publish only its terminal source contract;
	 * adoptDetachedCompactRealization(..., TRUE) will certify the drained live
	 * registry and retire the temporary whole-target overview in place. */
	SbBox3f bounds;
	if (stream->getCoverageBounds(bounds) && !bounds.isEmpty()) {
	    (void)source->setSourceBoundsState(TRUE, bounds.getMin(),
		bounds.getMax(), TRUE);
	}
	if (stream->hasWarmCensusComplete())
	    stream->setWarmCoverageComplete(true);
	mark_source_realized_current(source);
	bobol_performance_counter_add(BOBOL_PERF_CAD_COMPACT_SOURCES, 1);
	bobol_performance_counter_add(BOBOL_PERF_CAD_COMPACT_INSTANCES,
	    static_cast<uint64_t>(streamedCoverage));
	return streamedCoverage;
    }

    if (serializedBotCoverage) {
	/* Source admission reserved directory/coverage work, not an unrestricted
	 * rt_db_get_internal import.  A malformed or incomplete serialized census
	 * must fail at this boundary instead of entering the serial fallback. */
	source->realizationDiagnostic =
	    "serialized BoT coverage did not produce a complete representation";
	return -1;
    }

    struct db_tree_state init_state;
    db_init_db_tree_state(&init_state, source->d->dbip);
    init_state.ts_stop_at_regions = 0;

    BObolMaterialColorSweep materialSweep(source->d->dbip, treeName);
    realize_walk_data data;
    data.source = source;
    data.cache = cache;
    data.revision = revision;
    data.compact_index = std::make_unique<BObolCompactInstanceIndex>();
    data.stream_sink = stream;
    data.material_sweep = &materialSweep;

    const char *av[1] = {treeName};
    const int ret = db_walk_tree_leaf_instances(source->d->dbip, 1, av, 1,
	&init_state, NULL, NULL, realize_mesh_leaf, &data);
    db_free_db_tree_state(&init_state);
    if (getenv("BOBOL_DRAW_TIMING") &&
	source->lodBotThreshold.getValue() > 0)
	bu_log("[obol-timing] stream LoD reuse: cache=%zu deferred=%zu "
	       "pca=%zu reused=%zu representatives=%zu representative-imports=%zu\n",
	       data.stream_lod_asset_hits, data.stream_lod_pca_deferred,
	       data.stream_lod_pca_evaluated, data.stream_lod_pca_reused,
	       data.stream_lod_reuse.size(),
	       data.stream_lod_representative_imports);

    const bool emptyWalk = ret >= 0 && data.realized_shapes == 0 &&
	data.failed_shapes == 0 && !data.compact_unsupported &&
	data.compact_index->entries.empty();
    const bool hasMissingMember = emptyWalk &&
	database_path_has_missing_member(source->d->dbip, treeName);
    if (emptyWalk && !hasMissingMember) {
	source->installCompactInstanceIndex(std::move(data.compact_index), TRUE,
	    source->d->compactHandleSourceId);
	source->markCompiledAssemblyDirty();
	return finish_empty_compact_realization(source, stream);
    }

    if (ret < 0 || data.realized_shapes <= 0 || data.failed_shapes > 0 ||
	data.compact_unsupported || data.compact_index->entries.empty()) {
	remove_non_auxiliary_children(source);
	source->discardCompactInstanceHistory();
	source->realizationIdentity = "";
	if (data.diagnostic.getLength() > 0)
	    source->realizationDiagnostic = data.diagnostic;
	else {
	    SbString diagnostic;
	    diagnostic.sprintf(
		"%s: compact mesh realization produced no usable occurrences",
		treeName);
	    source->realizationDiagnostic = diagnostic;
	}
	return ret < 0 || data.failed_shapes > 0 || hasMissingMember ? -1 : 0;
    }

    source->installCompactInstanceIndex(std::move(data.compact_index), TRUE,
	source->d->compactHandleSourceId);
    source->markCompiledAssemblyDirty();

    if (stream)
	(void)close_compact_stream_contract(source, stream);

    const SbBool preserveExact = source->hasExactSourceBounds();

    SbBox3f semanticBounds;
    if (!preserveExact && source_bounds_from_database_path(source, treeName,
	    semanticBounds))
	(void)source->setSourceBoundsState(TRUE, semanticBounds.getMin(),
	    semanticBounds.getMax(), TRUE);
    else if (data.compact_bounds_valid && !data.compact_bounds.isEmpty() &&
	!preserveExact)
	set_source_bounds_from_presentation(source, data.compact_bounds);
    else if (!preserveExact &&
	(!data.compact_bounds_valid || data.compact_bounds.isEmpty()))
	source->clearSourceBounds();
    mark_source_realized_current(source);
    bobol_performance_counter_add(BOBOL_PERF_CAD_COMPACT_SOURCES, 1);
    bobol_performance_counter_add(BOBOL_PERF_CAD_COMPACT_INSTANCES,
	static_cast<uint64_t>(source->d->compactIndex->entries.size()));
    return 1;
}

SbBool
bobol_database_source_construct_mesh_with_cache(
    SoBRLDatabaseSource *source,
    BObolDatabaseSourceRealizationCache *cache)
{
    BObolPerformanceTimer timer(BOBOL_PERF_MESH_REALIZE_US);
    if (timer.active())
	bobol_performance_counter_add(BOBOL_PERF_MESH_REALIZE_CALLS, 1);

    BObolDatabaseSourceRealizationCache localCache;
    if (!cache)
	cache = &localCache;

    if (!source)
	return FALSE;

    source->realizationDiagnostic = "";
    if (!source->d->dbip) {
	source->realizationDiagnostic = "database source has no database";
	return FALSE;
    }

    std::string treeNameStorage =
	database_lookup_path_from_source_path(source->path.getValue());
    const char *treeName = treeNameStorage.c_str();
    if (!treeName[0]) {
	source->realizationDiagnostic = "database source path is empty";
	return FALSE;
    }

    remove_non_auxiliary_children(source);
    source->discardCompactInstanceHistory();
    (void)remove_source_placement_transform(source);

    const uint32_t revision = source->sourceRevision.getValue();
    if (source_uses_evaluated_points_realization(source)) {
	if (realize_evaluated_points_source(source, revision) > 0) {
	    mark_source_realized_current(source);
	    SbBox3f sourceBounds;
	    if (!source->getSourceBounds(sourceBounds))
		update_source_bounds_from_realized_geometry(source, FALSE);
	    source->syncRealizedShapeOwnerState();
	    return TRUE;
	}
	remove_non_auxiliary_children(source);
	source->realizationIdentity = "";
	return FALSE;
    }

    int directRealized = 0;
    {
	BObolPerformanceTimer directTimer(BOBOL_PERF_DIRECT_LEAF_US);
	if (directTimer.active())
	    bobol_performance_counter_add(BOBOL_PERF_DIRECT_LEAF_CALLS, 1);
	directRealized = realize_direct_leaf_mesh(source, cache, revision);
	if (directTimer.active()) {
	    if (directRealized > 0) {
		bobol_performance_counter_add(
		    BOBOL_PERF_DIRECT_LEAF_REALIZED, 1);
	    } else if (directRealized < 0) {
		bobol_performance_counter_add(
		    BOBOL_PERF_DIRECT_LEAF_FAILED, 1);
	    } else {
		bobol_performance_counter_add(
		    BOBOL_PERF_DIRECT_LEAF_FALLBACK, 1);
	    }
	}
    }
    if (directRealized > 0) {
	SbBox3f semanticBounds;
	if (source_bounds_from_database_path(source, treeName, semanticBounds))
	    (void)source->setSourceBoundsState(TRUE, semanticBounds.getMin(),
		semanticBounds.getMax(), TRUE);
	mark_source_realized_current(source);
	update_source_bounds_from_realized_geometry(source);
	source->syncRealizedShapeOwnerState();
	return TRUE;
    }
    if (directRealized < 0) {
	remove_non_auxiliary_children(source);
	source->realizationIdentity = "";
	return FALSE;
    }

    struct db_tree_state init_state;
    db_init_db_tree_state(&init_state, source->d->dbip);
    init_state.ts_stop_at_regions = 0;

    BObolMaterialColorSweep materialSweep(source->d->dbip, treeName);
    struct realize_walk_data data;
    data.source = source;
    data.cache = cache;
    data.revision = source->sourceRevision.getValue();
    data.material_sweep = &materialSweep;
    data.realized_shapes = 0;
    data.failed_shapes = 0;

    const char *av[1] = { treeName };
    int ret = db_walk_tree_leaf_instances(source->d->dbip, 1, av, 1, &init_state,
					  NULL, NULL, realize_mesh_leaf, &data);
    db_free_db_tree_state(&init_state);

    if (ret < 0 || data.realized_shapes <= 0 || data.failed_shapes > 0) {
	remove_non_auxiliary_children(source);
	source->realizationIdentity = "";
	if (data.diagnostic.getLength() > 0) {
	    source->realizationDiagnostic = data.diagnostic;
	} else if (data.realized_shapes <= 0) {
	    SbString msg;
	    msg.sprintf("%s: no drawable mesh geometry realized", treeName);
	    source->realizationDiagnostic = msg;
	} else {
	    SbString msg;
	    msg.sprintf("%s: mesh realization failed", treeName);
	    source->realizationDiagnostic = msg;
	}
	return FALSE;
    }

    mark_source_realized_current(source);
    update_source_bounds_from_realized_geometry(source);
    source->syncRealizedShapeOwnerState();
    return TRUE;
}
int
construct_prototype_wireframe(SoBRLDatabaseSource *source)
{
    SbModernUtils::SoNodeRef owner(new SoBRLVListShape);
    auto *shape = static_cast<SoBRLVListShape *>(owner.get());
    /* A revision-dependent square makes an obsolete diagnostic easy to see. */
    constexpr uint32_t extentCycle = 4;
    constexpr float minimumHalfExtent = 1.0f;
    constexpr float halfExtentStep = 0.25f;
    constexpr int pointCount = 5;
    const float halfExtent = minimumHalfExtent + halfExtentStep *
	static_cast<float>(source->sourceRevision.getValue() % extentCycle);
    const SbVec3f points[pointCount] = {
	SbVec3f(-halfExtent, -halfExtent, 0.0f),
	SbVec3f(halfExtent, -halfExtent, 0.0f),
	SbVec3f(halfExtent,  halfExtent, 0.0f),
	SbVec3f(-halfExtent,  halfExtent, 0.0f),
	SbVec3f(-halfExtent, -halfExtent, 0.0f)
    };
    const int32_t commands[pointCount] = {
	SoBRLVListShape::MOVE,
	SoBRLVListShape::DRAW,
	SoBRLVListShape::DRAW,
	SoBRLVListShape::DRAW,
	SoBRLVListShape::DRAW
    };

    shape->sourcePath = source->path.getValue();
    const char *leafName = lookup_name_from_path(source->path.getValue());
    shape->sourceName = leafName ? leafName : source->path.getValue().getString();
    shape->sourceType = "prototype";
    shape->sourceId = source->sourceRevision.getValue();
    shape->displayName = source->displayName.getValue().getLength() > 0 ?
			 source->displayName.getValue() : shape->sourceName.getValue();
    shape->geometryName = shape->sourceName.getValue();
    shape->sourceIdentity = source_record_identity(source,
			    shape->sourcePath.getValue().getString());
    shape->cacheIdentity = record_identity_with_revision(
			       shape->sourceIdentity.getValue().getString(),
			       shape->sourceId.getValue());
    shape->databaseIntent = FALSE;
    shape->overlayIntent = FALSE;
    shape->hudIntent = FALSE;
    shape->localSource = TRUE;
    shape->sharedSource = FALSE;
    shape->nonDatabaseSource = TRUE;
    shape->drawMode = BOBOL_LOD_DRAW_DIAGNOSTIC;
    shape->recordRole = "prototype";
    shape->geometryKind = "";
    shape->regionId = 0;
    shape->airCode = 0;
    shape->materialId = 0;
    shape->los = 0;
    shape->materialColorValid = FALSE;
    shape->materialColor = SbColor(1.0f, 1.0f, 1.0f);
    shape->materialShader = "";
    shape->setLineSet(points, commands, pointCount);
    database_source_add_realized_child(source, shape);
    (void)source->setSourceBoundsState(TRUE,
	SbVec3f(-halfExtent, -halfExtent, 0.0f),
	SbVec3f(halfExtent, halfExtent, 0.0f), TRUE);
    mark_source_realized_current(source);
    sync_realized_shape_owner_state_in_node(shape, source);
    return TRUE;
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
