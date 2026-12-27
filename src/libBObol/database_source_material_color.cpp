/*   D A T A B A S E _ S O U R C E _ M A T E R I A L _ C O L O R . C P P
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 */

/** @file database_source_material_color.cpp
 *
 * Hierarchy-wide material color, shader, region-attribute, and drawing-label
 * sweep for database source paths.
 */

#include "common.h"

#include "BObol/BDatabaseSource.h"
#include "database_source_material_color_private.h"
#include "database_source_private.h"

#include "bu/vls.h"
#include "raytrace.h"
#include "rt/draw.h"
#include "rt/db_fullpath.h"
#include "rt/tree.h"

#include <algorithm>
#include <cstdio>
#include <cstring>

template <typename Leaf>
static void
bobol_tree_draw_leaves(const union tree *tree, Leaf &leaf)
{
    rt_tree_draw_leaves(tree, OP_UNION, 0,
	[](const char *name, const matp_t matrix, int bool_op, void *data) {
	    (*static_cast<Leaf *>(data))(name, matrix, bool_op);
	}, &leaf);
}

BObolMaterialColorSweep::BObolMaterialColorSweep(
    struct db_i *database, const char *walkRoot) :
    dbip(database)
{
    if (walkRoot) {
	const char *root = walkRoot;
	while (*root == '/')
	    ++root;
	this->walkRootDepth = 1 + std::count(root, root + strlen(root), '/');
    }
}

bool
BObolMaterialColorSweep::resolve(const char *sourcePath,
    BObolMaterialPathState &resolved)
{
    if (!this->dbip || !sourcePath || !sourcePath[0])
	return false;

    const std::string path =
	database_source_db_path_without_instance_suffixes(sourcePath);
    const char *cp = path.c_str();
    while (*cp == '/')
	cp++;
    if (!cp[0])
	return false;

    BObolMaterialPathState state;
    std::string prefix;
    while (*cp) {
	const char *slash = strchr(cp, '/');
	const size_t length = slash ? static_cast<size_t>(slash - cp) :
	    strlen(cp);
	if (!length) {
	    cp = slash ? slash + 1 : cp + length;
	    continue;
	}

	const std::string component(cp, length);
	if (!prefix.empty())
	    prefix.push_back('/');
	prefix.append(component);

	std::unordered_map<std::string,
	    BObolMaterialPathState>::const_iterator cached =
	    this->pathStates.find(prefix);
	if (cached != this->pathStates.end()) {
	    state = cached->second;
	} else {
	    struct directory *dp = db_lookup(this->dbip,
		    component.c_str(), LOOKUP_QUIET);
	    if (!dp)
		return false;
	    this->applyObject(state, dp);
	    this->pathStates.emplace(prefix, state);
	}

	if (!slash)
	    break;
	cp = slash + 1;
    }

    if (!state.explicitColorValid && !state.isAnnotation && state.regionId >= 0)
	state.color = this->regionColor(state.regionId);
    resolved = state;
    return true;
}

bool
BObolMaterialColorSweep::resolve(const struct db_full_path *sourcePath,
    BObolMaterialPathState &resolved)
{
    if (!this->dbip || !sourcePath || sourcePath->fp_len == 0 ||
	!sourcePath->fp_names)
	return false;

    BObolMaterialPathNode *node = &this->pathRoot;
    for (size_t i = 0; i < sourcePath->fp_len; ++i) {
	struct directory *dp = sourcePath->fp_names[i];
	if (!dp)
	    return false;
	std::unique_ptr<BObolMaterialPathNode> &child =
	    node->children[dp];
	if (!child) {
	    child.reset(new BObolMaterialPathNode);
	    child->state = node->state;
	    this->applyObject(child->state, dp);
	}
	node = child.get();
    }

    resolved = node->state;
    if (!resolved.explicitColorValid && !resolved.isAnnotation && resolved.regionId >= 0)
	resolved.color = this->regionColor(resolved.regionId);
    return true;
}

void
BObolMaterialColorSweep::applyDrawingLabels(struct db_tree_state &state,
    struct db_full_path &path, std::vector<int> &instances)
{
    if (!path.fp_len || !path.fp_names)
	return;
    instances.assign(path.fp_len, 0);
    if (path.fp_cinst)
	std::copy(path.fp_cinst, path.fp_cinst + path.fp_len, instances.begin());
    /* Librt's counters can span combinations.  Derive parent-local selectors
     * from this serial walk's ordinal for the exact sequence of object names.
     * Repeated component counts are mixed-radix digits, from leaf to root.
     * Pointer bytes are only walk-local lookup keys in this immutable database. */
    const std::string key(reinterpret_cast<const char *>(path.fp_names),
	path.fp_len * sizeof(*path.fp_names));
    size_t ordinal = this->pathOrdinals[key]++;
    bool negative = false;
    bool intersection = false;
    for (size_t i = path.fp_len - 1; i > 0; --i) {
	const auto &parent = this->objectState(path.fp_names[i-1]);
	const char *name = path.fp_names[i]->d_namep;
	if (i >= this->walkRootDepth) {
	    const auto repeated = parent.repeatedChildren.find(name);
	    const size_t count = repeated == parent.repeatedChildren.end() ? 1 : repeated->second;
	    instances[i] = static_cast<int>(ordinal % count);
	    ordinal /= count;
	}
	const auto operations = parent.drawOperations.find(name);
	if (operations == parent.drawOperations.end())
	    continue;
	const size_t occurrence = instances[i];
	if (occurrence >= operations->second.size())
	    continue;
	const int operation = operations->second[occurrence];
	negative = negative != (operation == OP_SUBTRACT);
	intersection = intersection || operation == OP_INTERSECT;
    }
    path.fp_cinst = instances.data();
    state.ts_sofar &= ~(TS_SOFAR_MINUS | TS_SOFAR_INTER);
    if (negative)
	state.ts_sofar |= TS_SOFAR_MINUS;
    else if (intersection)
	state.ts_sofar |= TS_SOFAR_INTER;
}

const BObolMaterialObjectState &
BObolMaterialColorSweep::objectState(struct directory *dp)
{
    std::unordered_map<struct directory *,
	BObolMaterialObjectState>::iterator found =
	this->objectStates.find(dp);
    if (found != this->objectStates.end())
	return found->second;

    BObolMaterialObjectState state;
    state.isCombination = (dp->d_flags & RT_DIR_COMB) != 0;
    if (state.isCombination) {
	struct rt_db_internal intern;
	RT_DB_INTERNAL_INIT(&intern);
	if (rt_db_get_internal(&intern, dp, this->dbip, NULL) >= 0) {
	    const std::unique_ptr<rt_db_internal, decltype(&rt_db_free_internal)> imported(&intern, rt_db_free_internal);
	    if (intern.idb_type == ID_COMBINATION && intern.idb_ptr) {
		const struct rt_comb_internal *comb =
		    static_cast<const struct rt_comb_internal *>(intern.idb_ptr);
		RT_CK_COMB(comb);
		state.rgbValid = comb->rgb_valid == 1;
		if (state.rgbValid) {
		    state.rgb[0] = comb->rgb[0];
		    state.rgb[1] = comb->rgb[1];
		    state.rgb[2] = comb->rgb[2];
		}
		state.inherit = comb->inherit;
		state.isRegion = comb->region_flag != 0;
		state.regionId = comb->region_id;
		state.airCode = comb->aircode;
		state.materialId = comb->GIFTmater;
		state.los = comb->los;
		state.shader = bu_vls_cstr(&comb->shader);
		/* Reuse the material import instead of reopening combinations for
		 * each realized occurrence.  The first pass allocates only for
		 * names with non-union labels; the second records their ordinals. */
		std::unordered_map<std::string, size_t> childCounts;
		auto mark = [&](const char *name, const matp_t, int operation) {
		    ++childCounts[name];
		    if (operation != OP_UNION)
			state.drawOperations.emplace(name, std::vector<int>());
		};
		bobol_tree_draw_leaves(comb->tree, mark);
		for (const auto &child : childCounts) {
		    if (child.second > 1)
			state.repeatedChildren.emplace(child.first, child.second);
		}
		if (!state.drawOperations.empty()) {
		    auto record = [&](const char *name, const matp_t, int operation) {
			auto entry = state.drawOperations.find(name);
			if (entry != state.drawOperations.end())
			    entry->second.push_back(operation);
		    };
		    bobol_tree_draw_leaves(comb->tree, record);
		}
	    }
	}
    } else {
	state.isAnnotation = dp->d_major_type == DB5_MAJORTYPE_BRLCAD &&
	    dp->d_minor_type == DB5_MINORTYPE_BRLCAD_ANNOT;
	struct bu_attribute_value_set attributes = BU_AVS_INIT_ZERO;
	if (db5_get_attributes(this->dbip, &attributes, dp) == 0) {
	    /* Primitive writers may use aliases such as rgb. Match combination
	     * imports, including canonical-name precedence over conflicting aliases. */
	    (void)db5_standardize_avs(&attributes);
	    const char *attribute = bu_avs_get(&attributes,
		db5_standard_attribute(ATTR_COLOR));
	    int components[3];
	    /* Match primitive wireframe and shaded color parsing, including
	     * clamping; malformed attributes retain the parent color. */
	    if (attribute && sscanf(attribute, "%3i%*c%3i%*c%3i",
		&components[0], &components[1], &components[2]) == 3 &&
		components[0] >= 0 && components[1] >= 0 && components[2] >= 0) {
		const int maxColorComponent = 255;
		for (int i = 0; i < 3; ++i)
		    state.rgb[i] = static_cast<unsigned char>(
			std::min(components[i], maxColorComponent));
		state.rgbValid = true;
	    }
	}
	bu_avs_free(&attributes);
    }
    return this->objectStates.emplace(dp, state).first->second;
}

void
BObolMaterialColorSweep::applyObject(BObolMaterialPathState &pathState,
    struct directory *dp)
{
    const BObolMaterialObjectState &comb = this->objectState(dp);
    pathState.isAnnotation = comb.isAnnotation;
    if (comb.isAnnotation && !pathState.explicitColorValid)
	pathState.color = SbColor(1.0f, 1.0f, 1.0f);

    /* Primitive attributes override inherited combination colors in every
     * drawing mode.  Combination inheritance and region boundaries still
     * control colors specified by other combinations. */
    if (comb.rgbValid && (!comb.isCombination ||
	(!pathState.inRegion && pathState.colorInherit == DB_INH_LOWER))) {
	pathState.color = SbColor(
	    static_cast<float>(comb.rgb[0]) / 255.0f,
	    static_cast<float>(comb.rgb[1]) / 255.0f,
	    static_cast<float>(comb.rgb[2]) / 255.0f);
	pathState.explicitColorValid = true;
	pathState.colorInherit = comb.inherit;
    }
    if (!pathState.inRegion && comb.isRegion) {
	pathState.regionId = comb.regionId;
	pathState.airCode = comb.airCode;
	pathState.materialId = comb.materialId;
	pathState.los = comb.los;
	pathState.shader = comb.shader;
	pathState.inRegion = true;
    }
}

SbColor
BObolMaterialColorSweep::regionColor(int regionId)
{
    std::unordered_map<int, SbColor>::const_iterator found =
	this->regionColors.find(regionId);
    if (found != this->regionColors.end())
	return found->second;

    SbColor color(1.0f, 0.0f, 0.0f);
    struct region regionState;
    memset(&regionState, 0, sizeof(regionState));
    regionState.reg_regionid = regionId;
    db_mater_color_region(this->dbip, &regionState);
    if (regionState.reg_mater.ma_color_valid) {
	color = SbColor(
	    static_cast<float>(regionState.reg_mater.ma_color[0]),
	    static_cast<float>(regionState.reg_mater.ma_color[1]),
	    static_cast<float>(regionState.reg_mater.ma_color[2]));
    }
    this->regionColors.emplace(regionId, color);
    return color;
}

SbBool
bobol_database_source_path_material_color(
    struct db_i *dbip,
    const char *path,
    SbColor &color)
{
    if (!dbip || !path || !path[0])
	return FALSE;

    const std::string lookupPath =
	database_source_db_path_without_instance_suffixes(path);
    if (lookupPath.empty())
	return FALSE;

    struct db_full_path fullpath;
    db_full_path_init(&fullpath);
    if (db_string_to_path(&fullpath, dbip, lookupPath.c_str()) != 0) {
	db_free_full_path(&fullpath);
	return FALSE;
    }

    const SbBool matched =
	bobol_database_source_fullpath_material_color(dbip, &fullpath, color);
    db_free_full_path(&fullpath);
    return matched;
}

SbBool
bobol_database_source_fullpath_material_color(
    struct db_i *dbip,
    const struct db_full_path *pathp,
    SbColor &color)
{
    BObolMaterialColorSweep sweep(dbip);
    BObolMaterialPathState resolved;
    if (!sweep.resolve(pathp, resolved))
	return FALSE;
    color = resolved.color;
    return TRUE;
}

int
bobol_database_sources_refresh_material_colors(
    SoBRLDatabaseSource *const *sources,
    size_t sourceCount,
    uint32_t materialRevision,
    struct db_i *dbip)
{
    if (sourceCount && !dbip)
	return -1;
    return SoBRLDatabaseSource::refreshMaterialColors(sources, sourceCount,
	materialRevision, dbip, nullptr, nullptr);
}
