/*                 B S N A P A C T I O N . H
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 */
/** @file BObol/BSnapAction.h */

#ifndef BOBOL_BSNAPACTION_H
#define BOBOL_BSNAPACTION_H

#include "BObol/BDefines.h"
#include "BObol/BLodRealization.h"
#include "BObol/BSourceMeshRequest.h"

#include <Inventor/SbMatrix.h>
#include <Inventor/SbString.h>
#include <Inventor/SbVec3f.h>
#include <Inventor/actions/SoAction.h>
#include <Inventor/actions/SoSubAction.h>

#include <stdint.h>
#include <vector>

class BObolLodService;
class SoBRLDatabaseSource;
class SoBRLGrid;
class SoBRLMeshShape;
class SoViewport;
struct BObolDisplayPlaneView;
struct db_i;

class BOBOL_EXPORT SoBRLSnapAction : public SoAction
{
    typedef SoAction inherited;

    SO_ACTION_HEADER(SoBRLSnapAction);

public:
    enum SnapKind {
	NONE = 0,
	ENDPOINT = 1,
	MIDPOINT = 2,
	LINE_NEAREST = 4,
	FACE_NEAREST = 8,
	CENTER = 16,
	CONSTRUCTION_PLANE = 32,
	VERTEX = 64,
	EDGE_NEAREST = 128,
	GRID = 256,
	ALL_KINDS = ENDPOINT | MIDPOINT | LINE_NEAREST | FACE_NEAREST | CENTER | CONSTRUCTION_PLANE | VERTEX | EDGE_NEAREST | GRID
    };

    enum SelectionFilter {
	ALL_GEOMETRY = 0,
	SELECTED_ONLY = 1,
	UNSELECTED_ONLY = 2
    };

    enum CoordinateSpace {
	WORLD_SPACE = 0,
	PATH_LOCAL_SPACE = 1
    };

    enum PriorityPolicy {
	NEAREST_DISTANCE = 0,
	FEATURE_PRIORITY = 1
    };

    enum GeometryPolicy {
	FULL_DETAIL = 0,
	DISPLAY_LEVEL = 1
    };

    enum SourceFilter {
	ALL_SOURCES = 0,
	DATABASE_SOURCES = 1,
	VIEW_SOURCES = 2,
	LOCAL_SOURCES = 4,
	SHARED_SOURCES = 8
    };

    SoBRLSnapAction(void);
    virtual ~SoBRLSnapAction(void);
    static void initClass(void);

    /** Snap a viewport using its camera and pixel dimensions for display-plane
     * geometry. Ordinary apply(node/path) retains the stored XY layout at its
     * model anchor. PATH_LOCAL_SPACE always uses stored coordinates. The view
     * context lasts only for this traversal. */
    void applyViewport(const SoViewport &viewport);

    void setQueryPoint(const SbVec3f &point);
    void setTolerance(float tolerance);
    void setEnabledKinds(uint32_t kinds);
    uint32_t getEnabledKinds(void) const;
    /** Ignore candidates whose stable source path exactly matches @p path. */
    void setExcludedPath(const SbString &path);
    void clearExcludedPath(void);
    const SbString &getExcludedPath(void) const;
    void setSelectionFilter(SelectionFilter filter);
    SelectionFilter getSelectionFilter(void) const;
    void setCoordinateSpace(CoordinateSpace space);
    CoordinateSpace getCoordinateSpace(void) const;
    void setPriorityPolicy(PriorityPolicy policy);
    PriorityPolicy getPriorityPolicy(void) const;
    void setGeometryPolicy(GeometryPolicy policy);
    GeometryPolicy getGeometryPolicy(void) const;
    /** Restrict candidates by semantic source; zero preserves all sources. */
    void setSourceFilter(uint32_t sources);
    uint32_t getSourceFilter(void) const;
    unsigned int getSkippedLodDisplayMeshCount(void) const;
    int getSourceBackedFullDetailRequestCount(void) const;
    const BObolSourceMeshRequest &getSourceBackedFullDetailRequest(int index) const;
    SbBool makeSourceBackedFullDetailLodRequest(int index,
	    BObolLodRequest &request,
	    const BObolLodRequest *templateRequest = 0) const;
    SbBool consumeSourceBackedFullDetailResult(
	const BObolSourceMeshRequest &sourceRequest,
	const BObolLodResult &result);
    int submitSourceBackedFullDetailRequests(BObolLodService *service,
	    uint64_t generation, struct db_i *dbip,
	    const BObolLodRequest *templateRequest = 0,
	    uint64_t maxFullDetailFaceCount = 0,
	    uint64_t maxFullDetailPointCount = 0) const;
    int consumeSourceBackedFullDetailResults(
	const std::vector<BObolLodResult> &results,
	const BObolLodRequest *templateRequest = 0);
    void setConstructionPlane(const SbVec3f &origin, const SbVec3f &normal);
    void setConstructionPlane(const SbVec3f &origin, const SbVec3f &normal,
			      const SbString &path);
    void clearConstructionPlane(void);
    SbBool hasConstructionPlane(void) const;

    SbBool hasCandidate(void) const;
    SnapKind getKind(void) const;
    const SbVec3f &getPoint(void) const;
    const SbString &getPath(void) const;
    const SbString &getEditIntentId(void) const;
    const SbString &getEditIntentRole(void) const;
    int getPrimitiveIndex(void) const;
    int getVertexIndex(void) const;
    int getEdgeSlot(void) const;
    int getEdgeVertexIndexA(void) const;
    int getEdgeVertexIndexB(void) const;
    float getDistance(void) const;

protected:
    void beginTraversal(SoNode *node) override;

private:
    friend class SoBRLDatabaseSource;
    const BObolDisplayPlaneView *displayPlaneView = NULL;
    static void nodeAction(SoAction *action, SoNode *node);
    static void databaseSourceAction(SoAction *action, SoNode *node);
    static void gridAction(SoAction *action, SoNode *node);
    static void vlistShapeAction(SoAction *action, SoNode *node);
    static void meshShapeAction(SoAction *action, SoNode *node);

    void appendSourceBackedFullDetailRequest(const SoBRLMeshShape *shape,
	    const SbMatrix &localToWorld);
    SbBool sourceAllows(SbBool databaseIntent, SbBool overlayIntent,
	    SbBool hudIntent, SbBool localSource, SbBool sharedSource,
	    SbBool nonDatabaseSource) const;
    void consider(SnapKind kind, const SbString &path,
		  const SbString &editIntentId,
		  const SbString &editIntentRole,
		  int primitiveIndex,
		  const SbVec3f &query, const SbVec3f &candidate,
		  int vertexIndex = -1,
		  int edgeSlot = -1,
		  int edgeVertexIndexA = -1,
		  int edgeVertexIndexB = -1);
    SbVec3f pointForCoordinateSpace(const SbMatrix &localToWorld,
				    const SbVec3f &localPoint) const;
    SbBool selectionAllows(SbBool selected) const;

    SbVec3f queryPoint;
    SbVec3f candidatePoint;
    SbString candidatePath;
    SbString excludedPath;
    SbString candidateEditIntentId;
    SbString candidateEditIntentRole;
    uint32_t enabledKinds;
    float tolerance;
    float bestDistance;
    int candidatePrimitiveIndex;
    int candidateVertexIndex;
    int candidateEdgeSlot;
    int candidateEdgeVertexIndex[2];
    SnapKind candidateKind;
    SbVec3f constructionPlaneOrigin;
    SbVec3f constructionPlaneNormal;
    SbString constructionPlanePath;
    SelectionFilter selectionFilter;
    CoordinateSpace coordinateSpace;
    PriorityPolicy priorityPolicy;
    GeometryPolicy geometryPolicy;
    uint32_t sourceFilter;
    unsigned int skippedLodDisplayMeshCount;
    std::vector<BObolSourceMeshRequest> sourceBackedFullDetailRequests;
    SbBool foundCandidate;
    SbBool constructionPlaneEnabled;
};

#endif /* BOBOL_BSNAPACTION_H */
