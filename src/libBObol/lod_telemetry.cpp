/*                    L O D _ T E L E M E T R Y . C P P
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 */

#include "common.h"

#include "bu/log.h"
#include "bu/str.h"

#include "BObol/BDatabaseSource.h"
#include "BObol/BViewController.h"
#include "lod_control_private.h"
#include "lod_telemetry_private.h"
#include "raytrace.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <climits>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <iomanip>
#include <limits>
#include <locale>
#include <memory>
#include <mutex>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include <Inventor/SbRotation.h>
#include <Inventor/SbViewportRegion.h>
#include <Inventor/nodes/SoCamera.h>
#include <Inventor/nodes/SoOrthographicCamera.h>
#include <Inventor/nodes/SoPerspectiveCamera.h>

namespace {

static constexpr int bobol_lod_telemetry_schema_version = 1;
static constexpr size_t bobol_lod_telemetry_buffer_bytes = 1024u * 1024u;
static constexpr std::chrono::milliseconds
    bobol_lod_telemetry_flush_interval(250);
static const char *bobol_lod_telemetry_file_environment =
    "BOBOL_LOD_TELEMETRY_FILE";
static const char *bobol_lod_telemetry_sanitize_environment =
    "BOBOL_LOD_TELEMETRY_SANITIZE";

static void
telemetry_append_json_string(std::string &output, const char *value)
{
    static const char hexadecimal[] = "0123456789abcdef";
    output.push_back('"');
    const unsigned char *current = reinterpret_cast<const unsigned char *>(
	value ? value : "");
    while (*current) {
	const unsigned char c = *current++;
	switch (c) {
	    case '"': output += "\\\""; break;
	    case '\\': output += "\\\\"; break;
	    case '\b': output += "\\b"; break;
	    case '\f': output += "\\f"; break;
	    case '\n': output += "\\n"; break;
	    case '\r': output += "\\r"; break;
	    case '\t': output += "\\t"; break;
	    default:
		if (c < 0x20) {
		    output += "\\u00";
		    output.push_back(hexadecimal[(c >> 4) & 0xf]);
		    output.push_back(hexadecimal[c & 0xf]);
		} else {
		    output.push_back(static_cast<char>(c));
		}
		break;
	}
    }
    output.push_back('"');
}

static void
telemetry_append_json_real(std::string &output, double value, int precision)
{
    if (!std::isfinite(value)) {
	output += "null";
	return;
    }
    std::ostringstream formatted;
    formatted.imbue(std::locale::classic());
    formatted << std::setprecision(precision) << value;
    output += formatted.str();
}

class TelemetryJsonObject {
public:
    TelemetryJsonObject()
    {
	this->value.push_back('{');
    }

    void text(const char *name, const char *fieldValue)
    {
	this->key(name);
	telemetry_append_json_string(this->value, fieldValue);
    }

    void text(const char *name, const std::string &fieldValue)
    {
	this->text(name, fieldValue.c_str());
    }

    template <typename Integer>
    void integer(const char *name, Integer fieldValue)
    {
	this->key(name);
	this->value += std::to_string(fieldValue);
    }

    void boolean(const char *name, bool fieldValue)
    {
	this->key(name);
	this->value += fieldValue ? "true" : "false";
    }

    void real(const char *name, double fieldValue)
    {
	this->key(name);
	telemetry_append_json_real(this->value, fieldValue,
	    std::numeric_limits<double>::max_digits10);
    }

    void raw(const char *name, const std::string &fieldValue)
    {
	this->key(name);
	this->value += fieldValue;
    }

    std::string take()
    {
	this->value.push_back('}');
	return std::move(this->value);
    }

private:
    void key(const char *name)
    {
	if (!this->first)
	    this->value.push_back(',');
	this->first = false;
	telemetry_append_json_string(this->value, name);
	this->value.push_back(':');
    }

    std::string value;
    bool first = true;
};

static std::string
telemetry_u32_array(const std::vector<uint32_t> &values)
{
    std::string result("[");
    for (size_t i = 0; i < values.size(); ++i) {
	if (i)
	    result.push_back(',');
	result += std::to_string(values[i]);
    }
    result.push_back(']');
    return result;
}

static std::string
telemetry_provider_status_counts(
    const BObolLodPublicationTelemetryRecord &publication)
{
    TelemetryJsonObject result;
    result.integer("unknown", publication.providerStatusCounts[
	BOBOL_LOD_PROVIDER_UNKNOWN]);
    result.integer("ready", publication.providerStatusCounts[
	BOBOL_LOD_PROVIDER_READY]);
    result.integer("cache_miss", publication.providerStatusCounts[
	BOBOL_LOD_PROVIDER_CACHE_MISS]);
    result.integer("stale", publication.providerStatusCounts[
	BOBOL_LOD_PROVIDER_STALE]);
    result.integer("running", publication.providerStatusCounts[
	BOBOL_LOD_PROVIDER_RUNNING]);
    result.integer("terminal", publication.providerStatusCounts[
	BOBOL_LOD_PROVIDER_TERMINAL]);
    result.integer("fallback", publication.providerStatusCounts[
	BOBOL_LOD_PROVIDER_FALLBACK]);
    result.integer("error", publication.providerStatusCounts[
	BOBOL_LOD_PROVIDER_ERROR]);
    result.integer("cancelled", publication.providerStatusCounts[
	BOBOL_LOD_PROVIDER_CANCELLED]);
    result.integer("superseded", publication.providerStatusCounts[
	BOBOL_LOD_PROVIDER_SUPERSEDED]);
    result.integer("out_of_range", publication.unknownProviderStatusCount);
    return result.take();
}

static const char *
telemetry_submission_reason_name(int reason)
{
    switch (reason) {
	case BOBOL_LOD_SUBMISSION_INITIAL: return "initial";
	case BOBOL_LOD_SUBMISSION_ASSET_REPLACEMENT:
	    return "asset_replacement";
	case BOBOL_LOD_SUBMISSION_NORMAL_PRESENTATION_REPAIR:
	    return "normal_presentation_repair";
	case BOBOL_LOD_SUBMISSION_SPATIAL_PRESENTATION_REPAIR:
	    return "spatial_presentation_repair";
	case BOBOL_LOD_SUBMISSION_PRESENTATION_REFINEMENT:
	    return "presentation_refinement";
	case BOBOL_LOD_SUBMISSION_RESIDENT_PREFETCH:
	    return "resident_prefetch";
	case BOBOL_LOD_SUBMISSION_PRESENTATION_AND_RESIDENT_PREFETCH:
	    return "presentation_and_resident_prefetch";
	case BOBOL_LOD_SUBMISSION_FORCED: return "forced";
	case BOBOL_LOD_SUBMISSION_RESET: return "reset";
	case BOBOL_LOD_SUBMISSION_TERMINAL_PROMOTION:
	    return "terminal_promotion";
	case BOBOL_LOD_SUBMISSION_UNSPECIFIED:
	default: return "unspecified";
    }
}

static std::string
telemetry_result_sample(
    const BObolLodPublicationTelemetryRecord::ResultSample &sample)
{
    TelemetryJsonObject result;
    result.integer("source_routing_id", sample.sourceRoutingId);
    result.integer("source_entry_index", sample.sourceEntryIndex);

    TelemetryJsonObject request;
    request.integer("submission_reason", sample.submissionReason);
    request.text("submission_reason_name",
	telemetry_submission_reason_name(sample.submissionReason));
    request.integer("draw_mode", sample.drawMode);
    request.integer("normal_style", sample.normalStyle);
    request.integer("requested_cut", sample.requestCut);
    request.integer("required_chunk_count", sample.requestChunkCount);
    request.integer("required_chunk_hash", sample.requestChunkHash);
    result.raw("request", request.take());

    TelemetryJsonObject incoming;
    incoming.integer("resolved_cut", sample.resolvedCut);
    incoming.integer("active_cut", sample.incomingActiveCut);
    incoming.integer("resident_cut", sample.incomingResidentCut);
    incoming.integer("presentation_admission_cut",
	sample.incomingPresentationAdmissionCut);
    incoming.integer("presentation_layer_count",
	sample.incomingLayerCount);
    incoming.integer("mesh_revision", sample.incomingMeshRevision);
    incoming.integer("prepared_revision",
	sample.incomingPreparedRevision);
    incoming.boolean("prepared_geometry",
	sample.incomingPreparedGeometry);
    incoming.integer("faces", sample.incomingFaceCount);
    incoming.integer("points", sample.incomingPointCount);
    incoming.boolean("terminal", sample.incomingTerminal);
    incoming.boolean("memory_limited", sample.incomingMemoryLimited);
    result.raw("incoming", incoming.take());

    TelemetryJsonObject before;
    before.boolean("resident", sample.residentBefore);
    before.integer("active_cut", sample.beforeActiveCut);
    before.integer("resident_cut", sample.beforeResidentCut);
    before.integer("requested_cut", sample.beforeRequestedCut);
    before.integer("allocated_cut", sample.beforeAllocatedCut);
    before.integer("normal_style", sample.beforeNormalStyle);
    before.integer("required_chunk_count",
	sample.beforeRequiredChunkCount);
    before.integer("required_chunk_hash",
	sample.beforeRequiredChunkHash);
    before.integer("presented_chunk_count",
	sample.beforePresentedChunkCount);
    before.integer("presented_chunk_hash",
	sample.beforePresentedChunkHash);
    before.integer("presentation_layer_count", sample.beforeLayerCount);
    before.integer("mesh_revision", sample.beforeMeshRevision);
    before.integer("prepared_revision", sample.beforePreparedRevision);
    before.boolean("prepared_geometry", sample.beforePreparedGeometry);
    before.integer("faces", sample.beforeFaceCount);
    before.integer("points", sample.beforePointCount);
    before.boolean("normal_presentation_matches",
	sample.beforeNormalPresentationMatches);
    before.boolean("requested_cut_drawable",
	sample.beforeRequestedCutDrawable);
    before.boolean("allocated_cut_drawable",
	sample.beforeAllocatedCutDrawable);
    result.raw("before", before.take());

    TelemetryJsonObject outcome;
    outcome.boolean("accepted", sample.accepted);
    outcome.boolean("unchanged", sample.unchanged);
    outcome.boolean("retry_current_demand", sample.retryCurrentDemand);
    outcome.boolean("semantic_state_changed", sample.semanticStateChanged);
    outcome.boolean("same_progressive_asset",
	sample.sameProgressiveAsset);
    result.raw("outcome", outcome.take());

    TelemetryJsonObject after;
    after.boolean("resident", sample.residentAfter);
    after.integer("active_cut", sample.afterActiveCut);
    after.integer("resident_cut", sample.afterResidentCut);
    after.integer("requested_cut", sample.afterRequestedCut);
    after.integer("allocated_cut", sample.afterAllocatedCut);
    after.integer("normal_style", sample.afterNormalStyle);
    after.integer("required_chunk_count", sample.afterRequiredChunkCount);
    after.integer("required_chunk_hash", sample.afterRequiredChunkHash);
    after.integer("presented_chunk_count",
	sample.afterPresentedChunkCount);
    after.integer("presented_chunk_hash",
	sample.afterPresentedChunkHash);
    after.integer("presentation_layer_count", sample.afterLayerCount);
    after.integer("mesh_revision", sample.afterMeshRevision);
    after.integer("prepared_revision", sample.afterPreparedRevision);
    after.boolean("prepared_geometry", sample.afterPreparedGeometry);
    after.integer("faces", sample.afterFaceCount);
    after.integer("points", sample.afterPointCount);
    after.boolean("normal_presentation_matches",
	sample.afterNormalPresentationMatches);
    after.boolean("requested_cut_drawable",
	sample.afterRequestedCutDrawable);
    after.boolean("allocated_cut_drawable",
	sample.afterAllocatedCutDrawable);
    result.raw("after", after.take());
    return result.take();
}

static std::string
telemetry_result_samples(
    const std::vector<BObolLodPublicationTelemetryRecord::ResultSample> &samples)
{
    std::string result("[");
    for (size_t i = 0; i < samples.size(); ++i) {
	if (i)
	    result.push_back(',');
	result += telemetry_result_sample(samples[i]);
    }
    result.push_back(']');
    return result;
}

static std::string
telemetry_vec3(const SbVec3f &value)
{
    std::string result("[");
    for (int i = 0; i < 3; ++i) {
	if (i)
	    result.push_back(',');
	telemetry_append_json_real(result, value[i],
	    std::numeric_limits<float>::max_digits10);
    }
    result.push_back(']');
    return result;
}

static std::string
telemetry_camera(const BObolViewController &controller)
{
    TelemetryJsonObject result;
    const SoCamera *camera = controller.getCamera();
    if (!camera) {
	result.text("type", "none");
	return result.take();
    }

    const SbVec3f position = camera->position.getValue();
    const float *rotation = camera->orientation.getValue().getValue();
    result.text("type", camera->isOfType(
	SoOrthographicCamera::getClassTypeId()) ? "orthographic" :
	camera->isOfType(SoPerspectiveCamera::getClassTypeId()) ?
	    "perspective" : "camera");
    result.raw("position", telemetry_vec3(position));
    std::string quaternion("[");
    for (int i = 0; i < 4; ++i) {
	if (i)
	    quaternion.push_back(',');
	telemetry_append_json_real(quaternion, rotation[i],
	    std::numeric_limits<float>::max_digits10);
    }
    quaternion.push_back(']');
    result.raw("orientation", quaternion);
    result.real("near_distance", camera->nearDistance.getValue());
    result.real("far_distance", camera->farDistance.getValue());
    result.real("focal_distance", camera->focalDistance.getValue());
    if (camera->isOfType(SoOrthographicCamera::getClassTypeId()))
	result.real("height", static_cast<const SoOrthographicCamera *>(
	    camera)->height.getValue());
    if (camera->isOfType(SoPerspectiveCamera::getClassTypeId()))
	result.real("height_angle", static_cast<const SoPerspectiveCamera *>(
	    camera)->heightAngle.getValue());
    const SbVec2s viewport =
	controller.getViewportRegion().getViewportSizePixels();
    std::string viewportJson = "[" + std::to_string(viewport[0]) + "," +
	std::to_string(viewport[1]) + "]";
    result.raw("viewport_pixels", viewportJson);
    return result.take();
}

class BObolLodTelemetrySink {
public:
    BObolLodTelemetrySink(const std::string &path, bool sanitized) :
	pathValue(path),
	sanitizedValue(sanitized),
	started(std::chrono::steady_clock::now())
    {
	this->file = std::fopen(path.c_str(), "wb");
	if (!this->file) {
	    bu_log("Unable to open BObol LoD telemetry file: %s\n",
		path.c_str());
	    return;
	}
	(void)std::setvbuf(this->file, this->fileBuffer.data(), _IOFBF,
	    this->fileBuffer.size());
	TelemetryJsonObject schema;
	schema.integer("version", bobol_lod_telemetry_schema_version);
	schema.text("format", "jsonl");
	schema.boolean("sanitized", sanitized);
	this->write(0, "schema", schema.take());
    }

    ~BObolLodTelemetrySink()
    {
	if (this->file)
	    std::fclose(this->file);
    }

    bool valid() const
    {
	return this->file != NULL &&
	    !this->failed.load(std::memory_order_relaxed);
    }

    bool sanitized() const
    {
	return this->sanitizedValue;
    }

    uint64_t allocateController()
    {
	std::lock_guard<std::mutex> guard(this->mutex);
	if (!this->file && !this->failed.load(std::memory_order_relaxed))
	    this->file = std::fopen(this->pathValue.c_str(), "ab");
	if (!this->file) {
	    this->failed.store(true, std::memory_order_relaxed);
	    return 0;
	}
	++this->activeControllers;
	return this->nextController++;
    }

    void releaseController()
    {
	std::lock_guard<std::mutex> guard(this->mutex);
	if (this->activeControllers)
	    --this->activeControllers;
	if (!this->activeControllers && this->file) {
	    std::fclose(this->file);
	    this->file = NULL;
	}
    }

    void write(uint64_t controller, const char *kind,
	const std::string &data) noexcept
    {
	try {
	    std::lock_guard<std::mutex> guard(this->mutex);
	    if (!this->file ||
		this->failed.load(std::memory_order_relaxed))
		return;
	    const auto elapsed = std::chrono::duration_cast<
		std::chrono::microseconds>(
		    std::chrono::steady_clock::now() - this->started).count();
	    const auto wall = std::chrono::duration_cast<
		std::chrono::microseconds>(
		    std::chrono::system_clock::now().time_since_epoch()).count();
	    TelemetryJsonObject record;
	    record.text("record", kind);
	    record.integer("schema_version", bobol_lod_telemetry_schema_version);
	    record.integer("sequence", this->nextSequence++);
	    record.integer("elapsed_us", elapsed);
	    record.integer("wall_time_unix_us", wall);
	    record.integer("controller", controller);
	    record.raw("data", data);
	    std::string line = record.take();
	    line.push_back('\n');
	    const bool writeFailed =
		std::fwrite(line.data(), 1, line.size(), this->file) !=
		line.size();
	    const auto now = std::chrono::steady_clock::now();
	    const bool flushDue =
		now - this->lastFlush >= bobol_lod_telemetry_flush_interval;
	    const bool flushFailed = !writeFailed && flushDue &&
		std::fflush(this->file) != 0;
	    if (flushDue && !flushFailed)
		this->lastFlush = now;
	    if (writeFailed || flushFailed) {
		this->failed.store(true, std::memory_order_relaxed);
		bu_log("BObol LoD telemetry output failed; logging disabled\n");
	    }
	} catch (...) {
	    this->failed.store(true, std::memory_order_relaxed);
	}
    }

private:
    std::string pathValue;
    FILE *file = NULL;
    std::array<char, bobol_lod_telemetry_buffer_bytes> fileBuffer;
    bool sanitizedValue = false;
    std::atomic_bool failed {false};
    std::mutex mutex;
    std::chrono::steady_clock::time_point started;
    std::chrono::steady_clock::time_point lastFlush = started;
    uint64_t nextSequence = 1;
    uint64_t nextController = 1;
    size_t activeControllers = 0;
};

static std::shared_ptr<BObolLodTelemetrySink>
telemetry_acquire_sink(const std::string &path, bool sanitized)
{
    struct Registry {
	std::mutex mutex;
	std::unordered_map<std::string,
	    std::shared_ptr<BObolLodTelemetrySink>> sinks;
    };
    static Registry registry;

    std::lock_guard<std::mutex> guard(registry.mutex);
    const auto found = registry.sinks.find(path);
    if (found != registry.sinks.end()) {
	std::shared_ptr<BObolLodTelemetrySink> sink = found->second;
	if (sink->sanitized() != sanitized)
	    bu_log("BObol LoD telemetry sanitization setting changed after "
		   "the log was opened; retaining the original setting\n");
	return sink;
    }

    std::shared_ptr<BObolLodTelemetrySink> sink =
	std::make_shared<BObolLodTelemetrySink>(path, sanitized);
    if (!sink->valid())
	return std::shared_ptr<BObolLodTelemetrySink>();
    registry.sinks[path] = sink;
    return sink;
}

class TelemetryAliases {
public:
    std::string database(const struct db_i *dbip)
    {
	const auto found = this->databases.find(dbip);
	if (found != this->databases.end())
	    return found->second;
	const std::string alias = "db" +
	    std::to_string(this->nextDatabase++) + ".g";
	this->databases.emplace(dbip, alias);
	return alias;
    }

    std::string path(const struct db_i *dbip, const char *raw,
	bool finalCombination)
    {
	const std::string input = raw ? raw : "";
	std::string result;
	size_t begin = 0;
	while (begin < input.size()) {
	    while (begin < input.size() &&
		(input[begin] == '/' || input[begin] == '\\'))
		++begin;
	    if (begin >= input.size())
		break;
	    size_t end = input.find_first_of("/\\", begin);
	    if (end == std::string::npos)
		end = input.size();
	    const std::string component = input.substr(begin, end - begin);
	    size_t next = end;
	    while (next < input.size() &&
		(input[next] == '/' || input[next] == '\\'))
		++next;
	    bool combination = next < input.size() || finalCombination;
	    if (dbip) {
		struct directory *directory = db_lookup(
		    const_cast<struct db_i *>(dbip), component.c_str(),
		    LOOKUP_QUIET);
		if (directory != RT_DIR_NULL)
		    combination = (directory->d_flags & RT_DIR_COMB) != 0;
	    }
	    if (!result.empty())
		result.push_back('/');
	    result += combination ? this->combination(dbip, component) :
		this->solid(dbip, component);
	    begin = next;
	}
	return result;
    }

    std::string solid(const struct db_i *dbip, const std::string &name)
    {
	return this->objectAlias(dbip, name, false);
    }

private:
    std::string objectAlias(const struct db_i *dbip,
	const std::string &name, bool combination)
    {
	std::string key = std::to_string(
	    reinterpret_cast<uintptr_t>(dbip));
	key.push_back('\n');
	key += name;
	auto &objects = combination ? this->combinations : this->solids;
	const auto found = objects.find(key);
	if (found != objects.end())
	    return found->second;
	const std::string alias = combination ?
	    "c" + std::to_string(this->nextCombination++) + ".c" :
	    "s" + std::to_string(this->nextSolid++) + ".s";
	objects.emplace(std::move(key), alias);
	return alias;
    }

    std::string combination(const struct db_i *dbip,
	const std::string &name)
    {
	return this->objectAlias(dbip, name, true);
    }

    std::unordered_map<const struct db_i *, std::string> databases;
    std::unordered_map<std::string, std::string> combinations;
    std::unordered_map<std::string, std::string> solids;
    uint64_t nextDatabase = 1;
    uint64_t nextCombination = 1;
    uint64_t nextSolid = 1;
};

static std::string
telemetry_source_key(const SoBRLDatabaseSource *source)
{
    const uint64_t routing = source ? source->getCompactSourceRoutingId() : 0;
    if (routing)
	return "routing:" + std::to_string(routing);
    return "pointer:" + std::to_string(
	reinterpret_cast<uintptr_t>(source));
}

static const char *
telemetry_database_path(const struct db_i *dbip)
{
    return dbip && dbip->dbi_filename ? dbip->dbi_filename : "";
}

static const char *
telemetry_sanitized_object_type(const char *label)
{
    static const char *allowed[] = {
	"annot", "annotation", "arb8", "arbn", "ars", "binunif", "bot",
	"brep", "cline", "dsp", "ehy", "ell", "epa", "eto", "extrude",
	"grip", "half", "heart", "hf", "hyp", "metaball", "nmg", "part",
	"pipe", "pnts", "poly", "rec", "rcc", "rhc", "rpc", "sketch",
	"sph", "superell", "tgc", "tor", "vol", "wire"
    };
    for (const char *candidate : allowed) {
	if (label && BU_STR_EQUAL(label, candidate))
	    return candidate;
    }
    return "unknown";
}

static const char *
telemetry_sanitized_geometry_kind(const char *label)
{
    static const char *allowed[] = {
	"aabb", "annotation", "line", "mesh", "obb", "point", "proxy",
	"surface", "wire"
    };
    for (const char *candidate : allowed) {
	if (label && BU_STR_EQUAL(label, candidate))
	    return candidate;
    }
    return "unknown";
}

} /* namespace */

class BObolLodTelemetry::Impl {
public:
    struct SourceCursor {
	uint64_t id = 0;
	uint64_t inventoryRevision = 0;
	uint64_t visibilityRevision = 0;
	uint64_t populationEpoch = 0;
    };

    explicit Impl(std::shared_ptr<BObolLodTelemetrySink> output) :
	sink(std::move(output))
    {
	this->controllerId = this->sink->allocateController();
	if (!this->controllerId)
	    throw std::runtime_error("telemetry controller allocation failed");
    }

    ~Impl()
    {
	if (this->started) {
	    TelemetryJsonObject data;
	    data.integer("transition_count", this->transitionSerial);
	    this->sink->write(this->controllerId, "controller_end", data.take());
	}
	this->sink->releaseController();
    }

    void recordControllerStart(const BObolViewController &controller)
    {
	if (!this->started) {
	    TelemetryJsonObject start;
	    start.boolean("sanitized", this->sink->sanitized());
	    start.raw("camera", telemetry_camera(controller));
	    this->sink->write(this->controllerId, "controller_start",
		start.take());
	    this->started = true;
	}
	this->recordInventory(controller, 0);
    }

    void recordInventorySnapshot(const BObolViewController &controller)
    {
	if (!this->started) {
	    TelemetryJsonObject start;
	    start.boolean("sanitized", this->sink->sanitized());
	    start.raw("camera", telemetry_camera(controller));
	    this->sink->write(this->controllerId, "controller_start",
		start.take());
	    this->started = true;
	}
	this->recordInventory(controller, this->lastInventoryRevision + 1);
    }

    void recordForegroundCommand(const BObolViewController &controller,
	uint64_t serial, bool complete, uint64_t durationMicroseconds,
	bool deferredProgressiveWork)
    {
	if (!this->started) {
	    TelemetryJsonObject start;
	    start.boolean("sanitized", this->sink->sanitized());
	    start.raw("camera", telemetry_camera(controller));
	    this->sink->write(this->controllerId, "controller_start",
		start.take());
	    this->started = true;
	}

	TelemetryJsonObject data;
	data.integer("command_serial", serial);
	data.text("phase", complete ? "complete" : "start");
	data.integer("duration_us", durationMicroseconds);
	data.boolean("deferred_progressive_work", deferredProgressiveWork);
	data.raw("camera", telemetry_camera(controller));
	this->sink->write(this->controllerId, "foreground_command",
	    data.take());
    }

    void recordEventLoopHeartbeat(uint64_t serial,
	uint64_t expectedIntervalMicroseconds,
	uint64_t actualIntervalMicroseconds, uint64_t latenessMicroseconds,
	bool foregroundActivity)
    {
	TelemetryJsonObject data;
	data.integer("heartbeat_serial", serial);
	data.integer("expected_interval_us", expectedIntervalMicroseconds);
	data.integer("actual_interval_us", actualIntervalMicroseconds);
	data.integer("late_by_us", latenessMicroseconds);
	data.boolean("foreground_activity", foregroundActivity);
	this->sink->write(this->controllerId, "event_loop_heartbeat",
	    data.take());
    }

    void recordPublication(
	const BObolLodPublicationTelemetryRecord &publication)
    {
	TelemetryJsonObject data;
	data.integer("after_transition_serial", this->transitionSerial);
	data.integer("processed", publication.processed);
	data.integer("matched", publication.matched);
	data.integer("applied", publication.applied);
	data.integer("rejected", publication.rejected);
	data.integer("unmatched", publication.unmatched);
	data.raw("provider_status",
	    telemetry_provider_status_counts(publication));

	TelemetryJsonObject authentication;
	authentication.integer("publish",
	    publication.authenticationPublishCount);
	authentication.integer("terminal_failure",
	    publication.authenticationTerminalFailureCount);
	authentication.integer("retry_current_demand",
	    publication.authenticationRetryCount);
	authentication.integer("supersede",
	    publication.authenticationSupersedeCount);
	data.raw("authentication_disposition", authentication.take());

	TelemetryJsonObject mismatches;
	mismatches.integer("source_route",
	    publication.sourceRouteMismatchCount);
	mismatches.integer("source_population",
	    publication.sourcePopulationMismatchCount);
	mismatches.integer("demand", publication.demandMismatchCount);
	data.raw("authentication_mismatch", mismatches.take());

	TelemetryJsonObject source;
	source.integer("accepted", publication.sourceAcceptedCount);
	source.integer("unchanged", publication.sourceUnchangedCount);
	source.integer("rejected", publication.sourceRejectedCount);
	source.integer("retry_current_demand",
	    publication.sourceRetryCount);
	source.integer("update_retry_current_demand",
	    publication.updateRetryCount);
	data.raw("publication_disposition", source.take());

	data.integer("retry_source_entry_count",
	    publication.retrySourceEntryCount);
	data.boolean("retry_source_entries_truncated",
	    publication.retrySourceEntryCount >
		publication.retrySourceEntryIndices.size());
	data.raw("retry_source_entry_indices",
	    telemetry_u32_array(publication.retrySourceEntryIndices));
	data.integer("result_sample_count", publication.resultSampleCount);
	data.boolean("result_samples_truncated",
	    publication.resultSampleCount > publication.resultSamples.size());
	data.raw("result_samples",
	    telemetry_result_samples(publication.resultSamples));

	TelemetryJsonObject replay;
	replay.boolean("authentication",
	    publication.replayFromAuthentication);
	replay.boolean("source", publication.replayFromSource);
	replay.boolean("update_action", publication.replayFromUpdate);
	replay.boolean("retained_publication",
	    publication.replayFromRetainedPublication);
	replay.boolean("partial_refinement",
	    publication.replayFromPartialRefinement);
	replay.boolean("actionable_quality_debt",
	    publication.actionableQualityDebt);
	replay.boolean("requested", publication.replayRequested);
	data.raw("replay", replay.take());

	TelemetryJsonObject cursor;
	cursor.boolean("active_before",
	    publication.submissionActiveBeforeReplay);
	cursor.integer("source_index_before",
	    publication.submissionSourceIndexBeforeReplay);
	cursor.integer("entry_offset_before",
	    publication.submissionEntryOffsetBeforeReplay);
	cursor.boolean("active_after",
	    publication.submissionActiveAfterReplay);
	cursor.boolean("rescan_pending_after",
	    publication.rescanPendingAfterReplay);
	cursor.integer("source_index_after",
	    publication.submissionSourceIndexAfterReplay);
	cursor.integer("entry_offset_after",
	    publication.submissionEntryOffsetAfterReplay);
	data.raw("submission_cursor", cursor.take());

	this->sink->write(this->controllerId, "publication_results",
	    data.take());
    }

    void recordGap()
    {
	TelemetryJsonObject data;
	data.integer("after_transition_serial", this->transitionSerial);
	this->sink->write(this->controllerId, "transition_gap", data.take());
    }

private:
    void recordInventoryObject(const SoBRLDatabaseSource &source,
	uint64_t sourceId, size_t entryIndex,
	const BObolCompactOccurrence &occurrence)
    {
	const struct db_i *database = source.getDatabase();
	const BObolRealizedShapeSummary &summary = occurrence.summary;
	const BObolSourceMeshRequest *request =
	    occurrence.sourceMeshRequestValid ?
		&occurrence.sourceMeshRequest : NULL;
	const char *sourceType = request &&
	    request->sourceType.getLength() > 0 ?
		request->sourceType.getString() : summary.sourceType.getString();
	const uint64_t faces = request && request->faceCount ?
	    request->faceCount : summary.lodFaceCount ? summary.lodFaceCount :
		static_cast<uint64_t>(std::max(0, summary.triangleCount));
	const uint64_t vertices = request && request->pointCount ?
	    request->pointCount : summary.lodPointCount ? summary.lodPointCount :
		static_cast<uint64_t>(std::max(0, summary.pointCount));

	TelemetryJsonObject data;
	data.integer("source_id", sourceId);
	data.integer("entry_index", entryIndex);
	data.text("operation", "upsert");
	data.text("object_kind", "solid");
	if (this->sink->sanitized()) {
	    data.text("path", this->aliases.path(database,
		summary.path.getString(), false));
	    data.text("object", this->aliases.solid(database,
		summary.sourceName.getString()));
	    if (request) {
		data.text("mesh_asset_path", this->aliases.path(database,
		    request->meshAssetPath.getString(), false));
		data.text("mesh_asset", this->aliases.solid(database,
		    request->meshAssetName.getString()));
	    }
	} else {
	    data.text("path", summary.path.getString());
	    data.text("object", summary.sourceName.getString());
	    if (request) {
		data.text("mesh_asset_path",
		    request->meshAssetPath.getString());
		data.text("mesh_asset", request->meshAssetName.getString());
		data.integer("mesh_asset_content_hash",
		    request->meshAssetContentHash);
	    }
	}
	data.text("object_type", this->sink->sanitized() ?
	    telemetry_sanitized_object_type(sourceType) :
	    (sourceType && sourceType[0] ? sourceType : "unknown"));
	data.text("geometry_kind", this->sink->sanitized() ?
	    telemetry_sanitized_geometry_kind(summary.geometryKind.getString()) :
	    summary.geometryKind.getString());
	data.integer("faces", faces);
	data.integer("vertices", vertices);
	data.boolean("lod_backed", occurrence.lodBacked != FALSE);
	data.boolean("source_mesh_request",
	    occurrence.sourceMeshRequestValid != FALSE);
	data.boolean("visible", summary.visible != FALSE);
	this->sink->write(this->controllerId, "inventory_object", data.take());
    }

    void recordInventorySource(const SoBRLDatabaseSource &source,
	const SourceCursor &cursor, bool reset)
    {
	const struct db_i *database = source.getDatabase();
	TelemetryJsonObject data;
	data.integer("source_id", cursor.id);
	data.boolean("inventory_reset", reset);
	if (this->sink->sanitized()) {
	    data.text("database", this->aliases.database(database));
	    data.text("path", this->aliases.path(database,
		source.path.getValue().getString(), true));
	} else {
	    data.text("database", telemetry_database_path(database));
	    data.text("path", source.path.getValue().getString());
	    data.text("instance_key", source.instanceKey.getValue().getString());
	}
	data.text("object_kind", "combination");
	data.integer("inventory_revision", cursor.inventoryRevision);
	data.integer("population_epoch", cursor.populationEpoch);
	data.integer("occurrence_count", source.getCompactInstanceCount());
	data.integer("expected_occurrence_count",
	    source.getCompactExpectedInstanceCount());
	data.boolean("compact_population_complete",
	    source.hasCompleteCompactInstancePopulation() != FALSE);
	data.integer("part_count", source.getCompactPartCount());
	data.integer("selected_occurrence_count",
	    source.getCompactSelectedInstanceCount());
	data.integer("visibility_revision",
	    source.getDisplayMeshLodVisibilityRevision());
	data.integer("draw_mode", source.drawMode.getValue());
	data.integer("representation_mode", source.representationMode.getValue());
	data.boolean("visible", source.visible.getValue() != FALSE);
	BObolCompactSourceProfile profile;
	if (source.getCompactSourceProfile(profile)) {
	    TelemetryJsonObject profileData;
	    profileData.integer("occurrences", profile.occurrenceCount);
	    profileData.integer("unique_assets", profile.uniqueAssetCount);
	    profileData.integer("encoded_source_bytes",
		profile.encodedSourceBytes);
	    profileData.integer("largest_asset_bytes", profile.largestAssetBytes);
	    profileData.integer("reused_occurrences",
		profile.reusedOccurrenceCount);
	    data.raw("profile", profileData.take());
	}
	this->sink->write(this->controllerId, "inventory_source", data.take());
    }

    void recordInventory(const BObolViewController &controller,
	uint64_t inventoryRevision)
    {
	const std::vector<SoBRLDatabaseSource *> renderSources =
	    controller.getRenderDatabaseSources();
	std::unordered_set<std::string> liveSources;
	for (SoBRLDatabaseSource *source : renderSources) {
	    if (!source)
		continue;
	    const std::string key = telemetry_source_key(source);
	    liveSources.insert(key);
	    auto position = this->sources.find(key);
	    const bool newSource = position == this->sources.end();
	    if (newSource) {
		SourceCursor cursor;
		cursor.id = this->nextSourceId++;
		position = this->sources.emplace(key, cursor).first;
	    }
	    SourceCursor &cursor = position->second;
	    const uint64_t currentRevision =
		source->getDisplayMeshLodRevision();
	    const uint64_t currentVisibilityRevision =
		source->getDisplayMeshLodVisibilityRevision();
	    const uint64_t currentPopulation =
		source->getCompactPopulationEpoch();
	    if (!newSource && cursor.inventoryRevision == currentRevision &&
		cursor.visibilityRevision == currentVisibilityRevision &&
		cursor.populationEpoch == currentPopulation)
		continue;

	    std::vector<size_t> changedEntries;
	    SbBool coverageInvalidated = FALSE;
	    bool completeDelta = !newSource;
	    if (completeDelta && cursor.inventoryRevision != currentRevision) {
		std::vector<size_t> inventoryEntries;
		completeDelta = source->getDisplayMeshLodChangedEntries(
		    cursor.inventoryRevision, inventoryEntries,
		    &coverageInvalidated) != FALSE;
		changedEntries.insert(changedEntries.end(),
		    inventoryEntries.begin(), inventoryEntries.end());
	    }
	    if (completeDelta &&
		cursor.visibilityRevision != currentVisibilityRevision) {
		std::vector<size_t> visibilityEntries;
		completeDelta = source->getDisplayMeshLodVisibilityChangedEntries(
		    cursor.visibilityRevision, visibilityEntries) != FALSE;
		changedEntries.insert(changedEntries.end(),
		    visibilityEntries.begin(), visibilityEntries.end());
	    }
	    /* A coverage invalidation says that the scene-wide completeness proof
	     * changed; it does not invalidate the source-local entry identities.
	     * The delta journal still supplies every appended, replaced, or removed
	     * entry.  Treating each streamed append as a reset rewrites the growing
	     * prefix on every publication and turns telemetry into O(N^2) output. */
	    const bool reset = newSource || !completeDelta ||
		cursor.populationEpoch != currentPopulation;
	    if (reset) {
		changedEntries.clear();
		const int count = source->getCompactInstanceCount();
		changedEntries.reserve(static_cast<size_t>(std::max(0, count)));
		for (int index = 0; index < count; ++index)
		    changedEntries.push_back(static_cast<size_t>(index));
	    } else {
		std::sort(changedEntries.begin(), changedEntries.end());
		changedEntries.erase(std::unique(changedEntries.begin(),
		    changedEntries.end()), changedEntries.end());
	    }
	    cursor.inventoryRevision = currentRevision;
	    cursor.visibilityRevision = currentVisibilityRevision;
	    cursor.populationEpoch = currentPopulation;
	    this->recordInventorySource(*source, cursor, reset);
	    for (size_t entry : changedEntries) {
		if (entry > static_cast<size_t>(INT_MAX))
		    continue;
		BObolCompactOccurrence occurrence;
		if (source->getCompactOccurrence(
			static_cast<int>(entry), occurrence))
		    this->recordInventoryObject(*source, cursor.id, entry,
			occurrence);
		else {
		    TelemetryJsonObject data;
		    data.integer("source_id", cursor.id);
		    data.integer("entry_index", entry);
		    data.text("operation", "remove");
		    this->sink->write(this->controllerId, "inventory_object",
			data.take());
		}
	    }
	}

	std::vector<std::string> removed;
	for (const auto &source : this->sources) {
	    if (liveSources.find(source.first) == liveSources.end())
		removed.push_back(source.first);
	}
	for (const std::string &key : removed) {
	    const auto found = this->sources.find(key);
	    if (found == this->sources.end())
		continue;
	    TelemetryJsonObject data;
	    data.integer("source_id", found->second.id);
	    this->sink->write(this->controllerId, "inventory_source_removed",
		data.take());
	    this->sources.erase(found);
	}
	this->inventoryObserved = true;
	this->lastInventoryRevision = inventoryRevision;
    }

    std::shared_ptr<BObolLodTelemetrySink> sink;
    TelemetryAliases aliases;
    std::unordered_map<std::string, SourceCursor> sources;
    uint64_t controllerId = 0;
    uint64_t transitionSerial = 0;
    uint64_t nextSourceId = 1;
    uint64_t lastInventoryRevision = 0;
    bool inventoryObserved = false;
    bool started = false;
};

std::unique_ptr<BObolLodTelemetry>
BObolLodTelemetry::fromEnvironment(void) noexcept
{
    try {
	const char *path = std::getenv(bobol_lod_telemetry_file_environment);
	if (!path || !path[0])
	    return std::unique_ptr<BObolLodTelemetry>();
	const char *sanitizeSetting = std::getenv(
	    bobol_lod_telemetry_sanitize_environment);
	const bool sanitized = sanitizeSetting &&
	    bu_str_true(sanitizeSetting) != 0;
	std::shared_ptr<BObolLodTelemetrySink> sink =
	    telemetry_acquire_sink(path, sanitized);
	if (!sink)
	    return std::unique_ptr<BObolLodTelemetry>();
	return std::unique_ptr<BObolLodTelemetry>(new BObolLodTelemetry(
	    std::make_unique<Impl>(std::move(sink))));
    } catch (...) {
	bu_log("Unable to initialize BObol LoD telemetry; logging disabled\n");
	return std::unique_ptr<BObolLodTelemetry>();
    }
}

BObolLodTelemetry::BObolLodTelemetry(
    std::unique_ptr<BObolLodTelemetry::Impl> implementation) :
    impl(std::move(implementation))
{
}

BObolLodTelemetry::~BObolLodTelemetry(void) = default;

void
BObolLodTelemetry::recordControllerStart(
    const BObolViewController &controller) noexcept
{
    try {
	if (this->impl)
	    this->impl->recordControllerStart(controller);
    } catch (...) {
	if (this->impl)
	    this->impl->recordGap();
    }
}

void
BObolLodTelemetry::recordInventorySnapshot(
    const BObolViewController &controller) noexcept
{
    try {
	if (this->impl)
	    this->impl->recordInventorySnapshot(controller);
    } catch (...) {
	if (this->impl)
	    this->impl->recordGap();
    }
}

void
BObolLodTelemetry::recordForegroundCommand(
    const BObolViewController &controller, uint64_t serial, SbBool complete,
    uint64_t durationMicroseconds, SbBool deferredProgressiveWork) noexcept
{
    try {
	if (this->impl)
	    this->impl->recordForegroundCommand(controller, serial,
		complete != FALSE, durationMicroseconds,
		deferredProgressiveWork != FALSE);
    } catch (...) {
	if (this->impl)
	    this->impl->recordGap();
    }
}

void
BObolLodTelemetry::recordEventLoopHeartbeat(uint64_t serial,
    uint64_t expectedIntervalMicroseconds,
    uint64_t actualIntervalMicroseconds, uint64_t latenessMicroseconds,
    SbBool foregroundActivity) noexcept
{
    try {
	if (this->impl)
	    this->impl->recordEventLoopHeartbeat(serial,
		expectedIntervalMicroseconds, actualIntervalMicroseconds,
		latenessMicroseconds, foregroundActivity != FALSE);
    } catch (...) {
	if (this->impl)
	    this->impl->recordGap();
    }
}

void
BObolLodTelemetry::recordPublication(
    const BObolLodPublicationTelemetryRecord &publication) noexcept
{
    try {
	if (this->impl)
	    this->impl->recordPublication(publication);
    } catch (...) {
	if (this->impl)
	    this->impl->recordGap();
    }
}

void
BObolLodTelemetry::recordGap(void) noexcept
{
    try {
	if (this->impl)
	    this->impl->recordGap();
    } catch (...) {
    }
}

/*
 * Local Variables:
 * mode: C++
 * tab-width: 8
 * indent-tabs-mode: t
 * c-file-style: "stroustrup"
 * End:
 * ex: shiftwidth=4 tabstop=8 cino=N-s
 */
