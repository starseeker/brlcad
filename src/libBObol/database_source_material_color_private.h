/* D A T A B A S E _ S O U R C E _ M A T E R I A L _ C O L O R _ P R I V A T E . H
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 */

#ifndef LIBBOBOL_DATABASE_SOURCE_MATERIAL_COLOR_PRIVATE_H
#define LIBBOBOL_DATABASE_SOURCE_MATERIAL_COLOR_PRIVATE_H

#include "raytrace.h"

#include <Inventor/SbColor.h>

#include <cstddef>
#include <memory>
#include <string>
#include <unordered_map>
#include <vector>

struct BObolMaterialObjectState {
    BObolMaterialObjectState(void) :
	isCombination(false),
	isAnnotation(false),
	rgbValid(false),
	inherit(DB_INH_LOWER),
	isRegion(false),
	regionId(-1),
	airCode(0),
	materialId(0),
	los(0)
    {
	rgb[0] = rgb[1] = rgb[2] = 0;
    }

    bool isCombination;
    bool isAnnotation;
    bool rgbValid;
    unsigned char rgb[3];
    int inherit;
    bool isRegion;
    int regionId;
    int airCode;
    int materialId;
    int los;
    std::string shader;
    /* Walk-local drawing exceptions, not a persistent hierarchy mirror.
     * Unique union children need neither operation nor multiplicity records. */
    std::unordered_map<std::string, std::vector<int>> drawOperations;
    std::unordered_map<std::string, size_t> repeatedChildren;
};

struct BObolMaterialPathState {
    BObolMaterialPathState(void) :
	explicitColorValid(false),
	isAnnotation(false),
	colorInherit(DB_INH_LOWER),
	inRegion(false),
	regionId(-1),
	airCode(0),
	materialId(0),
	los(0),
	color(1.0f, 0.0f, 0.0f)
    {
    }

    bool explicitColorValid;
    bool isAnnotation;
    int colorInherit;
    bool inRegion;
    int regionId;
    int airCode;
    int materialId;
    int los;
    std::string shader;
    SbColor color;
};

class BObolMaterialColorSweep {
public:
    explicit BObolMaterialColorSweep(struct db_i *database,
	const char *walkRoot = nullptr);

    bool resolve(const char *sourcePath, BObolMaterialPathState &resolved);
    bool resolve(const struct db_full_path *sourcePath,
	BObolMaterialPathState &resolved);
    void applyDrawingLabels(struct db_tree_state &state,
	struct db_full_path &path, std::vector<int> &instances);

private:
    struct BObolMaterialPathNode {
	BObolMaterialPathState state;
	std::unordered_map<struct directory *,
	    std::unique_ptr<BObolMaterialPathNode>> children;
    };

    const BObolMaterialObjectState &objectState(struct directory *dp);
    void applyObject(BObolMaterialPathState &pathState, struct directory *dp);
    SbColor regionColor(int regionId);

    struct db_i *dbip;
    std::unordered_map<struct directory *, BObolMaterialObjectState>
	objectStates;
    std::unordered_map<std::string, BObolMaterialPathState> pathStates;
    std::unordered_map<int, SbColor> regionColors;
    BObolMaterialPathNode pathRoot;
    size_t walkRootDepth = 1;
    std::unordered_map<std::string, size_t> pathOrdinals;
};

/* Own only the callback's adjusted view; the established librt walk keeps its
 * directory path, accumulated flags and numbering unchanged. */
struct BObolDrawingPath {
    BObolDrawingPath(const struct db_tree_state &originalState,
	const struct db_full_path &originalPath, BObolMaterialColorSweep *sweep) :
	state(originalState), path(originalPath)
    {
	if (sweep)
	    sweep->applyDrawingLabels(this->state, this->path, this->instances);
    }
    struct db_tree_state state;
    struct db_full_path path;
    std::vector<int> instances;
};

#endif /* LIBBOBOL_DATABASE_SOURCE_MATERIAL_COLOR_PRIVATE_H */
