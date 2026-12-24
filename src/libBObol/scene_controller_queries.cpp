/*      S C E N E _ C O N T R O L L E R _ Q U E R I E S . C P P   
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 */

#include "common.h"
#include "scene_controller_private.h"

SbBool
BObolSceneController::databaseSourceSummaryForSource(
    SoBRLDatabaseSource *source,
    BObolDatabaseSourceSummary &summary) const
{
    summary = BObolDatabaseSourceSummary();
    if (!source || !source->getSummary(summary) || !summary.valid)
	return FALSE;

    const SbString instanceKey = database_source_effective_instance_key(source);
    SoGroup *parent = this->findIndexedDatabaseSourceInstanceParent(
			  instanceKey.getString());
    SbString parentGroupPath("");
    if (parent) {
	parentGroupPath = scene_group_summary_path(parent, "");
	if (parentGroupPath.getLength() == 0 &&
	    parent == scene_root_group(this->d->root))
	    parentGroupPath = "/";
    }
    if (parentGroupPath.getLength() == 0)
	parentGroupPath = database_source_parent_path_from_source_path(
			      source->path.getValue().getString());

    summary.hasParent = TRUE;
    summary.parentGroupPath = parentGroupPath;
    summary.drawTreeDepth =
	scene_path_component_count(parentGroupPath.getString()) + 1;
    return TRUE;
}

SbBool
BObolSceneController::getDatabaseSourceSummary(int index,
	BObolDatabaseSourceSummary &summary) const
{
    summary = BObolDatabaseSourceSummary();
    if (index < 0 || !this->d->root ||
	!this->d->root->isOfType(SoGroup::getClassTypeId()))
	return FALSE;

    return this->databaseSourceSummaryForSource(
	       this->getDatabaseSource(index), summary);
}

SbBool
BObolSceneController::getDatabaseSourceSummaryForPath(
    const char *sourcePath,
    BObolDatabaseSourceSummary &summary) const
{
    summary = BObolDatabaseSourceSummary();
    if (!sourcePath || !sourcePath[0])
	return FALSE;
    return this->databaseSourceSummaryForSource(
	       this->findIndexedDatabaseSource(sourcePath), summary);
}

int
BObolSceneController::getDatabaseSourceInstanceCountForPath(
    const char *sourcePath) const
{
    if (!sourcePath || !sourcePath[0])
	return 0;
    if (!this->d->databaseSourceIndexValid)
	this->rebuildDatabaseSourceIndex();

    auto it = this->d->indexes.databaseSourcePathInstancesIndex.find(
	normalized_index_key(sourcePath));
    return it == this->d->indexes.databaseSourcePathInstancesIndex.end() ? 0 :
	static_cast<int>(it->second.size());
}

SbBool
BObolSceneController::getDatabaseSourceInstanceSummaryForPath(
    const char *sourcePath,
    int instanceIndex,
    BObolDatabaseSourceSummary &summary) const
{
    summary = BObolDatabaseSourceSummary();
    if (!sourcePath || !sourcePath[0] || instanceIndex < 0)
	return FALSE;
    if (!this->d->databaseSourceIndexValid)
	this->rebuildDatabaseSourceIndex();

    auto it = this->d->indexes.databaseSourcePathInstancesIndex.find(
	normalized_index_key(sourcePath));
    if (it == this->d->indexes.databaseSourcePathInstancesIndex.end() ||
	static_cast<size_t>(instanceIndex) >= it->second.size())
	return FALSE;
    return this->databaseSourceSummaryForSource(
	it->second[static_cast<size_t>(instanceIndex)], summary);
}

SbBool
BObolSceneController::getDatabaseSourceSummaryForInstance(
    const char *sourceInstanceKey,
    BObolDatabaseSourceSummary &summary) const
{
    summary = BObolDatabaseSourceSummary();
    if (!sourceInstanceKey || !sourceInstanceKey[0])
	return FALSE;
    return this->databaseSourceSummaryForSource(
	       this->findIndexedDatabaseSourceInstance(sourceInstanceKey),
	       summary);
}

int
BObolSceneController::getRealizedShapeSummaryCount(void) const
{
    int count = 0;
    for (int i = 0; i < this->getDatabaseSourceCount(); i++) {
	SoBRLDatabaseSource *source = this->getDatabaseSource(i);
	if (source)
	    count += source->getRealizedShapeSummaryCount();
    }
    return count;
}

SbBool
BObolSceneController::getRealizedShapeSummary(int index,
	BObolRealizedShapeSummary &summary) const
{
    summary = BObolRealizedShapeSummary();
    if (index < 0)
	return FALSE;

    int remaining = index;
    for (int i = 0; i < this->getDatabaseSourceCount(); i++) {
	SoBRLDatabaseSource *source = this->getDatabaseSource(i);
	if (!source)
	    continue;

	const int sourceShapeCount =
	    source->getRealizedShapeSummaryCount();
	if (remaining < sourceShapeCount) {
	    if (!source->getRealizedShapeSummary(remaining, summary))
		return FALSE;
	    summary.ownerSourceIndex = i;
	    if (summary.ownerSourceInstanceKey.getLength() == 0)
		summary.ownerSourceInstanceKey =
		    database_source_effective_instance_key(source);
	    return TRUE;
	}
	remaining -= sourceShapeCount;
    }

    return FALSE;
}

int
BObolSceneController::getRealizedMaterialSummaryCount(void) const
{
    int count = 0;
    for (int i = 0; i < this->getDatabaseSourceCount(); i++) {
	SoBRLDatabaseSource *source = this->getDatabaseSource(i);
	if (source)
	    count += source->getRealizedMaterialSummaryCount();
    }
    return count;
}

SbBool
BObolSceneController::getRealizedMaterialSummary(int index,
	BObolRealizedMaterialSummary &summary) const
{
    summary = BObolRealizedMaterialSummary();
    if (index < 0)
	return FALSE;

    int remaining = index;
    for (int i = 0; i < this->getDatabaseSourceCount(); i++) {
	SoBRLDatabaseSource *source = this->getDatabaseSource(i);
	if (!source)
	    continue;

	const int sourceMaterialCount =
	    source->getRealizedMaterialSummaryCount();
	if (remaining < sourceMaterialCount) {
	    if (!source->getRealizedMaterialSummary(remaining, summary))
		return FALSE;
	    summary.ownerSourceIndex = i;
	    if (summary.ownerSourceInstanceKey.getLength() == 0)
		summary.ownerSourceInstanceKey =
		    database_source_effective_instance_key(source);
	    return TRUE;
	}
	remaining -= sourceMaterialCount;
    }

    return FALSE;
}

SbBool
BObolSceneController::getRealizedMaterialProperty(int materialIndex,
	int propertyIndex, SbString &groupOut, SbString &nameOut,
	SbString &valueOut) const
{
    if (materialIndex < 0 || propertyIndex < 0)
	return FALSE;

    int remaining = materialIndex;
    for (int i = 0; i < this->getDatabaseSourceCount(); i++) {
	SoBRLDatabaseSource *source = this->getDatabaseSource(i);
	if (!source)
	    continue;

	const int sourceMaterialCount =
	    source->getRealizedMaterialSummaryCount();
	if (remaining < sourceMaterialCount)
	    return source->getRealizedMaterialProperty(remaining,
		    propertyIndex, groupOut, nameOut, valueOut);
	remaining -= sourceMaterialCount;
    }

    return FALSE;
}

static void
scene_tree_summary_fill(const SoNode *node, int depth, SbBool hasParent,
			int ownerSourceIndex, const SbString &ownerSourcePath,
			const SbString &nodePath, BObolSceneTreeSummary &summary)
{
    summary = BObolSceneTreeSummary();
    if (!node)
	return;

    summary.valid = TRUE;
    summary.hasParent = hasParent;
    summary.drawTreeDepth = depth;
    summary.ownerSourceIndex = ownerSourceIndex;
    summary.ownerSourcePath = ownerSourcePath;
    if (summary.ownerSourcePath.getLength() == 0) {
	const SbString retainedOwnerPath = scene_shape_owner_source_path(node);
	if (retainedOwnerPath.getLength() > 0)
	    summary.ownerSourcePath = retainedOwnerPath;
    }
    summary.ownerSourceInstanceKey =
	scene_shape_owner_source_instance_key(node);
    summary.isGroup =
	node->isOfType(SoGroup::getClassTypeId()) ? TRUE : FALSE;
    summary.isDatabaseSource =
	node->isOfType(SoBRLDatabaseSource::getClassTypeId()) ? TRUE : FALSE;
    summary.isMaterialObject =
	node->isOfType(SoBRLMaterialObject::getClassTypeId()) ? TRUE : FALSE;
    summary.isShape =
	(node->isOfType(SoBRLVListShape::getClassTypeId()) ||
	 node->isOfType(SoBRLMeshShape::getClassTypeId())) ? TRUE : FALSE;

    if (summary.isGroup)
	summary.childCount = static_cast<const SoGroup *>(node)->getNumChildren();

    if (summary.isDatabaseSource) {
	const SoBRLDatabaseSource *source =
	    static_cast<const SoBRLDatabaseSource *>(node);
	summary.nodeKind = BObolSceneTreeSummary::NODE_DATABASE_SOURCE;
	summary.path = source->path.getValue();
	summary.displayName = source->displayName.getValue();
	if (summary.ownerSourcePath.getLength() == 0)
	    summary.ownerSourcePath = source->path.getValue();
	if (summary.ownerSourceInstanceKey.getLength() == 0)
	    summary.ownerSourceInstanceKey =
		database_source_effective_instance_key(source);
	return;
    }

    if (node->isOfType(SoBRLVListShape::getClassTypeId())) {
	const SoBRLVListShape *shape =
	    static_cast<const SoBRLVListShape *>(node);
	summary.nodeKind = BObolSceneTreeSummary::NODE_VLIST_SHAPE;
	summary.path = shape->sourcePath.getValue();
	summary.sourceName = shape->sourceName.getValue();
	summary.sourceType = shape->sourceType.getValue();
	summary.sourceId = shape->sourceId.getValue();
	summary.displayName = shape->displayName.getValue();
	summary.geometryName = shape->geometryName.getValue();
	return;
    }

    if (node->isOfType(SoBRLMeshShape::getClassTypeId())) {
	const SoBRLMeshShape *shape =
	    static_cast<const SoBRLMeshShape *>(node);
	summary.nodeKind = BObolSceneTreeSummary::NODE_MESH_SHAPE;
	summary.path = shape->sourcePath.getValue();
	summary.sourceName = shape->sourceName.getValue();
	summary.sourceType = shape->sourceType.getValue();
	summary.sourceId = shape->sourceId.getValue();
	summary.displayName = shape->displayName.getValue();
	summary.geometryName = shape->geometryName.getValue();
	return;
    }

    if (summary.isMaterialObject) {
	const SoBRLMaterialObject *object =
	    static_cast<const SoBRLMaterialObject *>(node);
	summary.nodeKind = BObolSceneTreeSummary::NODE_MATERIAL_OBJECT;
	summary.path = object->sourcePath.getValue();
	summary.sourceName = object->sourceName.getValue();
	summary.sourceType = object->sourceType.getValue();
	summary.sourceId = object->sourceId.getValue();
	summary.displayName = object->materialName.getValue();
	return;
    }

    summary.nodeKind = summary.isGroup ?
		       BObolSceneTreeSummary::NODE_GROUP :
		       BObolSceneTreeSummary::NODE_OTHER;
    summary.path = scene_group_summary_path(node, nodePath);
}


static const SoNode *
scene_public_realized_shape_node(const SoNode *node)
{
    if (!node)
	return NULL;

    if (node->isOfType(SoBRLVListShape::getClassTypeId()) ||
	node->isOfType(SoBRLMeshShape::getClassTypeId()))
	return node;

    if (node->isOfType(SoGroup::getClassTypeId())) {
	const SoGroup *group = static_cast<const SoGroup *>(node);
	for (int i = 0; i < group->getNumChildren(); i++) {
	    const SoNode *found =
		scene_public_realized_shape_node(group->getChild(i));
	    if (found)
		return found;
	}
    }

    return NULL;
}


static const SoNode *
scene_public_realized_material_node(const SoNode *node)
{
    if (!node)
	return NULL;

    if (node->isOfType(SoBRLMaterialObject::getClassTypeId()))
	return node;

    if (node->isOfType(SoGroup::getClassTypeId())) {
	const SoGroup *group = static_cast<const SoGroup *>(node);
	for (int i = 0; i < group->getNumChildren(); i++) {
	    const SoNode *found =
		scene_public_realized_material_node(group->getChild(i));
	    if (found)
		return found;
	}
    }

    return NULL;
}


static const SoNode *
scene_public_realized_child_node(const SoNode *node)
{
    const SoNode *shape = scene_public_realized_shape_node(node);
    if (shape)
	return shape;

    const SoNode *material = scene_public_realized_material_node(node);
    if (material)
	return material;

    return node;
}


static int
scene_tree_summary_node_count(const SoNode *node)
{
    if (!node)
	return 0;

    if (node->isOfType(SoBRLDatabaseSource::getClassTypeId())) {
	const SoBRLDatabaseSource *source =
	    static_cast<const SoBRLDatabaseSource *>(node);
	return source->getRealizedTreeSummaryCount();
    }

    int count = 1;
    if (node->isOfType(SoGroup::getClassTypeId())) {
	const SoGroup *group = static_cast<const SoGroup *>(node);
	for (int i = 0; i < group->getNumChildren(); i++)
	    count += scene_tree_summary_node_count(group->getChild(i));
    }
    return count;
}

static SbBool
find_scene_tree_summary_in_node(const SoNode *node, int &index, int depth,
				SbBool hasParent, int ownerSourceIndex,
				const SbString &ownerSourcePath, const SbString &nodePath,
				BObolSceneTreeSummary &summary)
{
    if (!node)
	return FALSE;

    if (node->isOfType(SoBRLDatabaseSource::getClassTypeId())) {
	const SoBRLDatabaseSource *source =
	    static_cast<const SoBRLDatabaseSource *>(node);
	const int sourceTreeCount = source->getRealizedTreeSummaryCount();
	if (index >= sourceTreeCount) {
	    index -= sourceTreeCount;
	    return FALSE;
	}
	const int sourceTreeIndex = index;
	if (!source->getRealizedTreeSummary(sourceTreeIndex, summary))
	    return FALSE;
	summary.drawTreeDepth += depth;
	summary.hasParent = hasParent ? TRUE : summary.hasParent;
	summary.ownerSourceIndex = ownerSourceIndex;
	if (ownerSourcePath.getLength() > 0)
	    summary.ownerSourcePath = ownerSourcePath;
	if (summary.ownerSourceInstanceKey.getLength() == 0)
	    summary.ownerSourceInstanceKey =
		database_source_effective_instance_key(source);
	return TRUE;
    }

    if (index == 0) {
	scene_tree_summary_fill(node, depth, hasParent, ownerSourceIndex,
				ownerSourcePath, nodePath, summary);
	return TRUE;
    }
    index--;

    if (node->isOfType(SoGroup::getClassTypeId())) {
	const SoGroup *group = static_cast<const SoGroup *>(node);
	for (int i = 0; i < group->getNumChildren(); i++) {
	    const SoNode *child = group->getChild(i);
	    const SbString childPath =
		scene_child_summary_path(nodePath, child);
	    if (find_scene_tree_summary_in_node(child, index,
						depth + 1, TRUE, ownerSourceIndex, ownerSourcePath,
						childPath, summary))
		return TRUE;
	}
    }

    return FALSE;
}

int
BObolSceneController::getSceneTreeSummaryCount(void) const
{
    return scene_tree_summary_node_count(this->d->root);
}

SbBool
BObolSceneController::getSceneTreeSummary(int index,
	BObolSceneTreeSummary &summary) const
{
    summary = BObolSceneTreeSummary();
    if (index < 0 || !this->d->root)
	return FALSE;

    if (index == 0) {
	scene_tree_summary_fill(this->d->root, 0, FALSE, -1, "", "/",
				summary);
	return TRUE;
    }
    index--;

    if (!this->d->root->isOfType(SoGroup::getClassTypeId()))
	return FALSE;

    const SoGroup *group = static_cast<const SoGroup *>(this->d->root);
    int sourceIndex = 0;
    for (int i = 0; i < group->getNumChildren(); i++) {
	const SoNode *child = group->getChild(i);
	int childOwnerIndex = -1;
	SbString childOwnerPath("");
	if (child &&
	    child->isOfType(SoBRLDatabaseSource::getClassTypeId())) {
	    const SoBRLDatabaseSource *source =
		static_cast<const SoBRLDatabaseSource *>(child);
	    childOwnerIndex = sourceIndex;
	    childOwnerPath = source->path.getValue();
	    sourceIndex++;
	}

	const SbString childPath = scene_child_summary_path("/", child);
	if (find_scene_tree_summary_in_node(child, index, 1, TRUE,
					    childOwnerIndex, childOwnerPath, childPath, summary))
	    return TRUE;
    }

    return FALSE;
}

static int
scene_summary_path_equal(const SbString &summaryPath, const char *nodePath)
{
    return scene_path_equal(summaryPath.getString(), nodePath);
}

int
scene_path_component_count(const char *path)
{
    if (!path || !path[0])
	return 0;

    int count = 0;
    const char *cp = path;
    while (*cp) {
	while (*cp == '/')
	    cp++;
	if (!*cp)
	    break;
	count++;
	while (*cp && *cp != '/')
	    cp++;
    }

    return count;
}

static const SoGroup *
scene_tree_group_find_by_summary_path(const SoNode *node,
				      const char *nodePath,
				      const SbString &fallbackPath)
{
    if (!node || !nodePath || !node->isOfType(SoGroup::getClassTypeId()))
	return NULL;

    const SoGroup *group = static_cast<const SoGroup *>(node);
    const SbString groupPath = scene_group_summary_path(node, fallbackPath);
    if (scene_path_equal(groupPath.getString(), nodePath))
	return group;

    for (int i = 0; i < group->getNumChildren(); i++) {
	const SoNode *child = group->getChild(i);
	if (!child || !child->isOfType(SoGroup::getClassTypeId()))
	    continue;
	const SbString childPath = scene_child_summary_path(groupPath, child);
	const SoGroup *found = scene_tree_group_find_by_summary_path(child,
			       nodePath, childPath);
	if (found)
	    return found;
    }

    return NULL;
}

SbBool
BObolSceneController::getSceneTreeSummaryForPath(const char *nodePath,
	BObolSceneTreeSummary &summary) const
{
    summary = BObolSceneTreeSummary();
    if (!this->d->root || !nodePath)
	return FALSE;

    const char *normalizedPath = skip_leading_slash(nodePath);
    if (!nodePath[0] || !normalizedPath[0]) {
	scene_tree_summary_fill(this->d->root, 0, FALSE, -1, "", "/",
				summary);
	return summary.valid;
    }

    SoBRLDatabaseSource *source = this->findIndexedDatabaseSource(nodePath);
    if (source) {
	const int depth = scene_path_component_count(nodePath);
	scene_tree_summary_fill(source, depth, depth > 0 ? TRUE : FALSE, -1,
				source->path.getValue(), source->path.getValue(), summary);
	return summary.valid;
    }

    const SoGroup *group = scene_group_find_path_const(this->d->root, nodePath);
    if (group) {
	const int depth = scene_path_component_count(nodePath);
	scene_tree_summary_fill(group, depth, depth > 0 ? TRUE : FALSE, -1,
				"", nodePath, summary);
	return summary.valid;
    }

    const SoNode *shape = scene_shape_find_path(this->d->root, nodePath, NULL);
    if (shape) {
	const int depth = scene_path_component_count(nodePath);
	scene_tree_summary_fill(shape, depth, depth > 0 ? TRUE : FALSE, -1,
				"", nodePath, summary);
	return summary.valid;
    }

    if (this->getCompactSceneTreeSummaryForPath(nodePath, FALSE, summary))
	return TRUE;

    BObolSceneTreeSummary candidate;
    BObolSceneTreeSummary fallback;
    const int count = this->getSceneTreeSummaryCount();
    for (int i = 0; i < count; i++) {
	if (!this->getSceneTreeSummary(i, candidate) ||
	    !candidate.valid ||
	    !scene_summary_path_equal(candidate.path, nodePath))
	    continue;
	if (candidate.nodeKind ==
	    BObolSceneTreeSummary::NODE_DATABASE_SOURCE) {
	    summary = candidate;
	    return TRUE;
	}
	if (!fallback.valid)
	    fallback = candidate;
    }

    if (fallback.valid) {
	summary = fallback;
	return TRUE;
    }

    return FALSE;
}

SbBool
BObolSceneController::getCompactSceneTreeSummaryForPath(
    const char *nodePath, SbBool includeDescendants,
    BObolSceneTreeSummary &summary) const
{
    summary = BObolSceneTreeSummary();
    if (!this->d->root || !nodePath || !nodePath[0])
	return FALSE;

    /* Compact occurrences deliberately have no per-leaf Coin node, but they
     * are still semantic scene entities that selection and edit clients must
     * be able to address.  Resolve one through each source's ordered compact
     * path index without materializing geometry or a permanent scene node. */
    for (int sourceIndex = 0; sourceIndex < this->getDatabaseSourceCount();
	sourceIndex++) {
	SoBRLDatabaseSource *compactSource =
	    this->getDatabaseSource(sourceIndex);
	BObolCompactInstanceHandle compactHandle;
	BObolCompactInstanceSummary compactSummary;
	if (!compactSource || !compactSource->visible.getValue() ||
	    !compactSource->getCompactInstanceForPath(nodePath,
		includeDescendants, TRUE, compactHandle, compactSummary) ||
	    !compactSummary.valid || !compactSummary.visible)
	    continue;

	summary.valid = TRUE;
	summary.nodeKind = BObolSceneTreeSummary::NODE_DATABASE_SOURCE;
	summary.isDatabaseSource = TRUE;
	summary.hasParent = TRUE;
	summary.drawTreeDepth = scene_path_component_count(
	    compactSummary.path.getString());
	summary.ownerSourceIndex = sourceIndex;
	summary.ownerSourcePath = compactSource->path.getValue();
	summary.ownerSourceInstanceKey =
	    database_source_effective_instance_key(compactSource);
	summary.path = compactSummary.path;
	summary.sourceName = compactSummary.sourceName;
	summary.sourceType = compactSummary.geometryKind;
	summary.displayName = compactSummary.sourceName;
	summary.geometryName = compactSummary.sourceName;
	return TRUE;
    }

    return FALSE;
}

SbBool
BObolSceneController::getSceneChildTreeSummary(const char *nodePath,
	int childIndex,
	BObolSceneTreeSummary &summary) const
{
    summary = BObolSceneTreeSummary();
    if (!this->d->root || !nodePath || childIndex < 0)
	return FALSE;

    BObolSceneTreeSummary parentSummary;
    if (!this->getSceneTreeSummaryForPath(nodePath, parentSummary))
	return FALSE;

    SoBRLDatabaseSource *source = this->findDatabaseSource(nodePath);
    if (source) {
	if (childIndex >= source->getNumChildren())
	    return FALSE;

	const SoNode *child = source->getChild(childIndex);
	const SoNode *publicChild =
	    (child && child->isOfType(SoBRLDatabaseSource::getClassTypeId())) ?
	    child : scene_public_realized_child_node(child);
	const SbString childPath =
	    scene_child_summary_path(parentSummary.path, child);
	scene_tree_summary_fill(publicChild,
				parentSummary.drawTreeDepth + 1, TRUE,
				parentSummary.ownerSourceIndex,
				source->path.getValue(), childPath, summary);
	if (!summary.valid)
	    return FALSE;
	if (summary.ownerSourcePath.getLength() == 0)
	    summary.ownerSourcePath = source->path.getValue();
	if (summary.ownerSourceInstanceKey.getLength() == 0)
	    summary.ownerSourceInstanceKey =
		database_source_effective_instance_key(source);
	if (summary.path.getLength() == 0)
	    summary.path = source->path.getValue();
	return TRUE;
    }

    const SoGroup *group = this->findGroup(nodePath);
    if (!group)
	group = scene_tree_group_find_by_summary_path(this->d->root, nodePath,
		SbString("/"));
    if (group) {
	if (childIndex >= group->getNumChildren())
	    return FALSE;

	const SoNode *child = group->getChild(childIndex);
	const SbString childPath = scene_child_summary_path(
				       parentSummary.path, child);
	scene_tree_summary_fill(child, parentSummary.drawTreeDepth + 1,
				TRUE, -1, "", childPath, summary);
	return summary.valid;
    }

    return FALSE;
}

static void
scene_display_summary_fill_common(BObolSceneDisplaySummary &summary,
				  int nodeKind, int ownerSourceIndex, const SbString &ownerSourcePath,
				  const SbString &nodePath)
{
    summary = BObolSceneDisplaySummary();
    summary.valid = TRUE;
    summary.nodeKind = nodeKind;
    summary.ownerSourceIndex = ownerSourceIndex;
    summary.ownerSourcePath = ownerSourcePath;
    summary.path = nodePath;
}

template <typename ShapeT>
static void
scene_display_summary_fill_shape(const ShapeT *shape, int nodeKind,
				 int ownerSourceIndex, const SbString &ownerSourcePath,
				 BObolSceneDisplaySummary &summary)
{
    SbString effectiveOwnerPath = ownerSourcePath;
    if (shape && effectiveOwnerPath.getLength() == 0 &&
	shape->ownerSourcePath.getValue().getLength() > 0)
	effectiveOwnerPath = shape->ownerSourcePath.getValue();
    scene_display_summary_fill_common(summary, nodeKind, ownerSourceIndex,
				      effectiveOwnerPath,
				      shape ? shape->sourcePath.getValue() : SbString(""));
    if (!shape)
	return;

    summary.ownerSourceInstanceKey = shape->ownerSourceInstanceKey.getValue();
    summary.hasDrawIntent = shape->sourcePath.getValue().getLength() > 0;
    summary.intentPath = shape->sourcePath.getValue();
    summary.intentDrawMode = shape->drawMode.getValue();
    summary.visible = shape->visible.getValue();
    summary.selected = shape->selected.getValue();
    summary.highlighted = shape->highlighted.getValue();
    summary.lineStyle = shape->lineStyle.getValue();
    summary.lineWidth = shape->lineWidth.getValue();
    summary.transparency = shape->transparency.getValue();
    summary.drawMode = shape->drawMode.getValue();
    summary.materialValid = TRUE;
    summary.materialRevision = shape->materialRevision.getValue();
    if (shape->materialColorValid.getValue())
	summary.materialColor = shape->materialColor.getValue();
    else if (shape->colorOverride.getValue())
	summary.materialColor = shape->color.getValue();
    summary.drawMatrixValid = shape->drawMatrixValid.getValue();
    summary.drawMatrix = shape->drawMatrix.getValue();
    summary.drawCenterValid = shape->drawCenterValid.getValue();
    summary.drawCenter = shape->drawCenter.getValue();
    summary.drawSizeValid = shape->drawSizeValid.getValue();
    summary.drawSize = shape->drawSize.getValue();
}

static void
scene_display_summary_fill(const SoNode *node, int ownerSourceIndex,
			   const SbString &ownerSourcePath, const SbString &nodePath,
			   BObolSceneDisplaySummary &summary)
{
    summary = BObolSceneDisplaySummary();
    if (!node)
	return;

    if (node->isOfType(SoBRLDatabaseSource::getClassTypeId())) {
	const SoBRLDatabaseSource *source =
	    static_cast<const SoBRLDatabaseSource *>(node);
	scene_display_summary_fill_common(summary,
					  BObolSceneTreeSummary::NODE_DATABASE_SOURCE,
					  ownerSourceIndex, ownerSourcePath, source->path.getValue());
	summary.ownerSourceInstanceKey =
	    database_source_effective_instance_key(source);
	summary.isDatabaseSource = TRUE;
	summary.hasDrawIntent = source->path.getValue().getLength() > 0;
	summary.intentPath = source->path.getValue();
	summary.intentDrawMode = source->drawMode.getValue();
	summary.visible = source->visible.getValue();
	summary.selected = source->selected.getValue();
	summary.highlighted = source->highlighted.getValue();
	summary.lineStyle = source->lineStyle.getValue();
	summary.lineWidth = source->lineWidth.getValue();
	summary.transparency = source->transparency.getValue();
	summary.drawMode = source->drawMode.getValue();
	summary.materialValid = TRUE;
	summary.materialRevision = source->materialRevision.getValue();
	if (source->materialColorValid.getValue())
	    summary.materialColor = source->materialColor.getValue();
	else if (source->colorOverride.getValue())
	    summary.materialColor = source->color.getValue();
	return;
    }

    if (node->isOfType(SoBRLVListShape::getClassTypeId())) {
	scene_display_summary_fill_shape(
	    static_cast<const SoBRLVListShape *>(node),
	    BObolSceneTreeSummary::NODE_VLIST_SHAPE,
	    ownerSourceIndex, ownerSourcePath, summary);
	return;
    }

    if (node->isOfType(SoBRLMeshShape::getClassTypeId())) {
	scene_display_summary_fill_shape(
	    static_cast<const SoBRLMeshShape *>(node),
	    BObolSceneTreeSummary::NODE_MESH_SHAPE,
	    ownerSourceIndex, ownerSourcePath, summary);
	return;
    }

    if (node->isOfType(SoBRLMaterialObject::getClassTypeId())) {
	const SoBRLMaterialObject *object =
	    static_cast<const SoBRLMaterialObject *>(node);
	scene_display_summary_fill_common(summary,
					  BObolSceneTreeSummary::NODE_MATERIAL_OBJECT,
					  ownerSourceIndex, ownerSourcePath,
					  object->sourcePath.getValue());
	return;
    }

    if (node->isOfType(SoBRLSceneGroup::getClassTypeId())) {
	const SoBRLSceneGroup *group =
	    static_cast<const SoBRLSceneGroup *>(node);
	const SbString retainedPath =
	    scene_group_summary_path(node, nodePath);
	scene_display_summary_fill_common(summary,
					  BObolSceneTreeSummary::NODE_GROUP,
					  ownerSourceIndex, ownerSourcePath, retainedPath);
	summary.hasDrawIntent = group->drawIntentValid.getValue();
	if (summary.hasDrawIntent) {
	    summary.intentPath = group->drawIntentPath.getValue();
	    if (summary.intentPath.getLength() == 0)
		summary.intentPath = retainedPath;
	    summary.intentDrawMode = group->drawMode.getValue();
	}
	summary.visible = group->visible.getValue();
	summary.selected = group->selected.getValue();
	summary.highlighted = group->highlighted.getValue();
	summary.lineStyle = group->lineStyle.getValue();
	summary.lineWidth = group->lineWidth.getValue();
	summary.transparency = group->transparency.getValue();
	summary.drawMode = group->drawMode.getValue();
	summary.materialValid =
	    group->materialColorValid.getValue() ||
	    group->colorOverride.getValue();
	summary.materialRevision = group->materialRevision.getValue();
	if (group->materialColorValid.getValue())
	    summary.materialColor = group->materialColor.getValue();
	else if (group->colorOverride.getValue())
	    summary.materialColor = group->color.getValue();
	return;
    }

    const int nodeKind = node->isOfType(SoGroup::getClassTypeId()) ?
			 BObolSceneTreeSummary::NODE_GROUP :
			 BObolSceneTreeSummary::NODE_OTHER;
    scene_display_summary_fill_common(summary, nodeKind, ownerSourceIndex,
				      ownerSourcePath, nodePath);
}

static SbBool
find_scene_display_summary_in_node(const SoNode *node, int &index,
				   int ownerSourceIndex, const SbString &ownerSourcePath,
				   const SbString &nodePath, BObolSceneDisplaySummary &summary)
{
    if (!node)
	return FALSE;

    if (node->isOfType(SoBRLDatabaseSource::getClassTypeId())) {
	const SoBRLDatabaseSource *source =
	    static_cast<const SoBRLDatabaseSource *>(node);
	const int sourceDisplayCount =
	    source->getRealizedDisplaySummaryCount();
	if (index >= sourceDisplayCount) {
	    index -= sourceDisplayCount;
	    return FALSE;
	}
	const int sourceDisplayIndex = index;
	if (!source->getRealizedDisplaySummary(sourceDisplayIndex, summary))
	    return FALSE;
	summary.ownerSourceIndex = ownerSourceIndex;
	if (ownerSourcePath.getLength() > 0)
	    summary.ownerSourcePath = ownerSourcePath;
	if (summary.ownerSourceInstanceKey.getLength() == 0)
	    summary.ownerSourceInstanceKey =
		database_source_effective_instance_key(source);
	return TRUE;
    }

    if (index == 0) {
	scene_display_summary_fill(node, ownerSourceIndex, ownerSourcePath,
				   nodePath, summary);
	return TRUE;
    }
    index--;

    if (node->isOfType(SoGroup::getClassTypeId())) {
	const SoGroup *group = static_cast<const SoGroup *>(node);
	for (int i = 0; i < group->getNumChildren(); i++) {
	    const SoNode *child = group->getChild(i);
	    const SbString childPath =
		scene_child_summary_path(nodePath, child);
	    if (find_scene_display_summary_in_node(child, index,
						   ownerSourceIndex, ownerSourcePath, childPath, summary))
		return TRUE;
	}
    }

    return FALSE;
}

int
BObolSceneController::getSceneDisplaySummaryCount(void) const
{
    return this->getSceneTreeSummaryCount();
}

SbBool
BObolSceneController::getSceneDisplaySummary(int index,
	BObolSceneDisplaySummary &summary) const
{
    summary = BObolSceneDisplaySummary();
    if (index < 0 || !this->d->root)
	return FALSE;

    if (index == 0) {
	scene_display_summary_fill(this->d->root, -1, "", "/", summary);
	return TRUE;
    }
    index--;

    if (!this->d->root->isOfType(SoGroup::getClassTypeId()))
	return FALSE;

    const SoGroup *group = static_cast<const SoGroup *>(this->d->root);
    int sourceIndex = 0;
    for (int i = 0; i < group->getNumChildren(); i++) {
	const SoNode *child = group->getChild(i);
	int childOwnerIndex = -1;
	SbString childOwnerPath("");
	if (child &&
	    child->isOfType(SoBRLDatabaseSource::getClassTypeId())) {
	    const SoBRLDatabaseSource *source =
		static_cast<const SoBRLDatabaseSource *>(child);
	    childOwnerIndex = sourceIndex;
	    childOwnerPath = source->path.getValue();
	    sourceIndex++;
	}

	const SbString childPath = scene_child_summary_path("/", child);
	if (find_scene_display_summary_in_node(child, index,
					       childOwnerIndex, childOwnerPath, childPath, summary))
	    return TRUE;
    }

    return FALSE;
}

static void
scene_material_summary_from_display(const BObolSceneDisplaySummary &display,
				    BObolSceneMaterialSummary &summary)
{
    summary = BObolSceneMaterialSummary();
    if (!display.valid)
	return;

    summary.valid = TRUE;
    summary.nodeKind = display.nodeKind;
    summary.materialValid =
	(display.nodeKind == BObolSceneTreeSummary::NODE_VLIST_SHAPE ||
	 display.nodeKind == BObolSceneTreeSummary::NODE_MESH_SHAPE) ?
	display.materialValid : FALSE;
    summary.materialRevision = display.materialRevision;
    summary.materialColor = display.materialColor;
    summary.ownerSourceIndex = display.ownerSourceIndex;
    summary.ownerSourcePath = display.ownerSourcePath;
    summary.ownerSourceInstanceKey = display.ownerSourceInstanceKey;
    summary.path = display.path;
}

int
BObolSceneController::getSceneMaterialSummaryCount(void) const
{
    return this->getSceneDisplaySummaryCount();
}

SbBool
BObolSceneController::getSceneMaterialSummary(int index,
	BObolSceneMaterialSummary &summary) const
{
    summary = BObolSceneMaterialSummary();
    BObolSceneDisplaySummary display;
    if (!this->getSceneDisplaySummary(index, display))
	return FALSE;

    scene_material_summary_from_display(display, summary);
    return TRUE;
}

static int
scene_bounds_node_kind(const SoNode *node)
{
    if (!node)
	return BObolSceneTreeSummary::NODE_UNKNOWN;
    if (node->isOfType(SoBRLDatabaseSource::getClassTypeId()))
	return BObolSceneTreeSummary::NODE_DATABASE_SOURCE;
    if (node->isOfType(SoBRLVListShape::getClassTypeId()))
	return BObolSceneTreeSummary::NODE_VLIST_SHAPE;
    if (node->isOfType(SoBRLMeshShape::getClassTypeId()))
	return BObolSceneTreeSummary::NODE_MESH_SHAPE;
    if (node->isOfType(SoBRLMaterialObject::getClassTypeId()))
	return BObolSceneTreeSummary::NODE_MATERIAL_OBJECT;
    if (node->isOfType(SoGroup::getClassTypeId()))
	return BObolSceneTreeSummary::NODE_GROUP;
    return BObolSceneTreeSummary::NODE_OTHER;
}

static SbString
scene_bounds_node_path(const SoNode *node)
{
    if (!node)
	return "";
    if (node->isOfType(SoBRLDatabaseSource::getClassTypeId()))
	return static_cast<const SoBRLDatabaseSource *>(node)->path.getValue();
    if (node->isOfType(SoBRLVListShape::getClassTypeId()))
	return static_cast<const SoBRLVListShape *>(node)->sourcePath.getValue();
    if (node->isOfType(SoBRLMeshShape::getClassTypeId()))
	return static_cast<const SoBRLMeshShape *>(node)->sourcePath.getValue();
    if (node->isOfType(SoBRLMaterialObject::getClassTypeId()))
	return static_cast<const SoBRLMaterialObject *>(node)->sourcePath.getValue();
    return "";
}

static SbBool
scene_bounds_for_vlist_shape(const SoBRLVListShape *shape, SbBox3f &bounds)
{
    bounds.makeEmpty();
    if (!shape)
	return FALSE;
    for (int i = 0; i < shape->point.getNum(); i++)
	bounds.extendBy(shape->point[i]);
    return shape->point.getNum() > 0;
}

static SbBool
scene_bounds_for_mesh_shape(const SoBRLMeshShape *shape, SbBox3f &bounds)
{
    bounds.makeEmpty();
    if (!shape)
	return FALSE;
    for (int i = 0; i < shape->point.getNum(); i++)
	bounds.extendBy(shape->point[i]);
    return shape->point.getNum() > 0;
}

static SbBox3f
scene_bounds_transform_box(const SbBox3f &bounds, const SbMatrix &matrix)
{
    SbBox3f transformed;
    transformed.makeEmpty();
    if (bounds.isEmpty())
	return transformed;

    const SbVec3f bmin = bounds.getMin();
    const SbVec3f bmax = bounds.getMax();
    for (int xi = 0; xi < 2; xi++) {
	for (int yi = 0; yi < 2; yi++) {
	    for (int zi = 0; zi < 2; zi++) {
		const SbVec3f corner(
		    xi ? bmax[0] : bmin[0],
		    yi ? bmax[1] : bmin[1],
		    zi ? bmax[2] : bmin[2]);
		SbVec3f transformedCorner;
		matrix.multVecMatrix(corner, transformedCorner);
		transformed.extendBy(transformedCorner);
	    }
	}
    }

    return transformed;
}

static SbBool
scene_node_is_overlay_intent(const SoNode *node)
{
    if (!node)
	return FALSE;
    if (node->isOfType(SoBRLSceneGroup::getClassTypeId()))
	return static_cast<const SoBRLSceneGroup *>(node)->
	       overlayIntent.getValue();
    if (node->isOfType(SoBRLVListShape::getClassTypeId()))
	return static_cast<const SoBRLVListShape *>(node)->
	       overlayIntent.getValue();
    if (node->isOfType(SoBRLMeshShape::getClassTypeId()))
	return static_cast<const SoBRLMeshShape *>(node)->
	       overlayIntent.getValue();
    if (node->isOfType(SoBRLGrid::getClassTypeId()))
	return static_cast<const SoBRLGrid *>(node)->
	       overlayIntent.getValue();
    return FALSE;
}

static SbBool
scene_database_source_uses_realized_placement(
    const SoBRLDatabaseSource *source)
{
    if (!source ||
	source->realizationStatus.getValue() !=
	SoBRLDatabaseSource::REALIZED ||
	(source->realizationRoleFlags.getValue() &
	 SoBRLDatabaseSource::REALIZATION_ROLE_EXTERNAL))
	return FALSE;


    return (source->hasRealizedWireGeometry() ||
	    source->hasRealizedMeshGeometry() ||
	    source->getRealizedMaterialObjectCount() > 0) ? TRUE : FALSE;
}

static SbBool
scene_bounds_for_node_transformed(const SoNode *node, const SbMatrix &matrix,
				  SbBox3f &bounds, SbBool includeOverlays)
{
    bounds.makeEmpty();
    if (!node)
	return FALSE;

    if (!includeOverlays && scene_node_is_overlay_intent(node))
	return FALSE;

    if (node->isOfType(SoBRLVListShape::getClassTypeId())) {
	SbBox3f localBounds;
	if (!scene_bounds_for_vlist_shape(
		static_cast<const SoBRLVListShape *>(node), localBounds))
	    return FALSE;
	bounds = scene_bounds_transform_box(localBounds, matrix);
	return bounds.isEmpty() ? FALSE : TRUE;
    }

    if (node->isOfType(SoBRLMeshShape::getClassTypeId())) {
	SbBox3f localBounds;
	if (!scene_bounds_for_mesh_shape(
		static_cast<const SoBRLMeshShape *>(node), localBounds))
	    return FALSE;
	bounds = scene_bounds_transform_box(localBounds, matrix);
	return bounds.isEmpty() ? FALSE : TRUE;
    }

    SbBool valid = FALSE;
    if (node->isOfType(SoGroup::getClassTypeId())) {
	const SoGroup *group = static_cast<const SoGroup *>(node);
	SbMatrix childMatrix = matrix;
	if (node->isOfType(SoBRLDatabaseSource::getClassTypeId())) {
	    const SoBRLDatabaseSource *source =
		static_cast<const SoBRLDatabaseSource *>(node);
	    SbBool hasSourceTransform = FALSE;
	    for (int i = 0; i < group->getNumChildren(); i++) {
		const SoNode *child = group->getChild(i);
		if (child && child->isOfType(
			SoMatrixTransform::getClassTypeId())) {
		    hasSourceTransform = TRUE;
		    break;
		}
	    }
	    if (!hasSourceTransform &&
		!scene_database_source_uses_realized_placement(source) &&
		source->drawMatrixValid.getValue())
		childMatrix.multRight(source->drawMatrix.getValue());
	}
	for (int i = 0; i < group->getNumChildren(); i++) {
	    const SoNode *child = group->getChild(i);
	    if (child &&
		child->isOfType(SoMatrixTransform::getClassTypeId())) {
		const SoMatrixTransform *transform =
		    static_cast<const SoMatrixTransform *>(child);
		childMatrix.multRight(transform->matrix.getValue());
		continue;
	    }
	    SbBox3f childBounds;
	    if (scene_bounds_for_node_transformed(child, childMatrix,
						  childBounds, includeOverlays)) {
		bounds.extendBy(childBounds);
		valid = TRUE;
	    }
	}
    }

    if (valid)
	return TRUE;

    if (node->isOfType(SoBRLDatabaseSource::getClassTypeId())) {
	const SoBRLDatabaseSource *source =
	    static_cast<const SoBRLDatabaseSource *>(node);
	SbBox3f localBounds;
	if (!source->getSourceBounds(localBounds))
	    return FALSE;

	SbMatrix sourceMatrix = matrix;
	if (source->drawMatrixValid.getValue())
	    sourceMatrix.multRight(source->drawMatrix.getValue());
	bounds = scene_bounds_transform_box(localBounds, sourceMatrix);
	return bounds.isEmpty() ? FALSE : TRUE;
    }

    return valid;
}

static SbBool
scene_bounds_for_node(const SoNode *node, SbBox3f &bounds,
		      SbBool includeOverlays)
{
    return scene_bounds_for_node_transformed(node, SbMatrix::identity(),
	    bounds, includeOverlays);
}

static SbBox3f
scene_autoview_padded_bounds(const SbBox3f &bounds)
{
    SbBox3f padded;
    padded.makeEmpty();
    if (bounds.isEmpty())
	return padded;

    const SbVec3f bmin = bounds.getMin();
    const SbVec3f bmax = bounds.getMax();
    const SbVec3f center = bounds.getCenter();
    float size = bmax[0] - bmin[0];
    if (bmax[1] - bmin[1] > size)
	size = bmax[1] - bmin[1];
    if (bmax[2] - bmin[2] > size)
	size = bmax[2] - bmin[2];

    const float halfSize = 0.5f * size;
    padded.extendBy(SbVec3f(center[0] - halfSize, center[1] - halfSize,
			    center[2] - halfSize));
    padded.extendBy(SbVec3f(center[0] + halfSize, center[1] + halfSize,
			    center[2] + halfSize));
    return padded;
}

static SbBool
scene_database_source_bounds_recursive(const SoNode *node,
				       SbBox3f &bounds,
				       SbBool padForAutoview)
{
    if (!node)
	return FALSE;

    if (node->isOfType(SoBRLDatabaseSource::getClassTypeId())) {
	const SoBRLDatabaseSource *source =
	    static_cast<const SoBRLDatabaseSource *>(node);
	SbBox3f sourceBounds;
	if (!scene_bounds_for_node(source, sourceBounds, TRUE))
	    (void)source->getEffectiveSourceBounds(sourceBounds);
	if (sourceBounds.isEmpty())
	    return FALSE;
	if (padForAutoview)
	    sourceBounds = scene_autoview_padded_bounds(sourceBounds);
	bounds.extendBy(sourceBounds);
	return sourceBounds.isEmpty() ? FALSE : TRUE;
    }

    if (!node->isOfType(SoGroup::getClassTypeId()))
	return FALSE;

    SbBool valid = FALSE;
    const SoGroup *group = static_cast<const SoGroup *>(node);
    for (int i = 0; i < group->getNumChildren(); i++) {
	if (scene_database_source_bounds_recursive(group->getChild(i),
	    bounds, padForAutoview))
	    valid = TRUE;
    }

    return valid;
}

SbBool
BObolSceneController::getDatabaseSourceBounds(SbBox3f &bounds,
	SbBool padForAutoview) const
{
    bounds.makeEmpty();
    return scene_database_source_bounds_recursive(this->d->root, bounds,
	    padForAutoview);
}

static void
scene_bounds_summary_fill(const SoNode *node, int ownerSourceIndex,
			  const SbString &ownerSourcePath, const SbString &nodePath,
			  BObolSceneBoundsSummary &summary)
{
    summary = BObolSceneBoundsSummary();
    if (!node)
	return;

    summary.valid = TRUE;
    summary.nodeKind = scene_bounds_node_kind(node);
    summary.ownerSourceIndex = ownerSourceIndex;
    summary.ownerSourcePath = ownerSourcePath;
    if (summary.ownerSourcePath.getLength() == 0) {
	const SbString retainedOwnerPath = scene_shape_owner_source_path(node);
	if (retainedOwnerPath.getLength() > 0)
	    summary.ownerSourcePath = retainedOwnerPath;
    }
    summary.ownerSourceInstanceKey =
	scene_shape_owner_source_instance_key(node);
    if (summary.ownerSourceInstanceKey.getLength() == 0 &&
	node->isOfType(SoBRLDatabaseSource::getClassTypeId())) {
	const SoBRLDatabaseSource *source =
	    static_cast<const SoBRLDatabaseSource *>(node);
	summary.ownerSourceInstanceKey =
	    database_source_effective_instance_key(source);
    }
    summary.path = summary.nodeKind == BObolSceneTreeSummary::NODE_GROUP ?
		   scene_group_summary_path(node, nodePath) : scene_bounds_node_path(node);
    summary.boundsValid = scene_bounds_for_node(node, summary.bounds, TRUE);
}

SbBool
BObolSceneController::getSceneSubtreeBounds(const char *nodePath,
	SbBool includeOverlays,
	SbBox3f &bounds) const
{
    bounds.makeEmpty();
    if (!this->d->root)
	return FALSE;

    const char *path = nodePath ? nodePath : "/";
    const char *normalizedPath = skip_leading_slash(path);
    const SoNode *node = NULL;

    SbBool compactBoundsValid = FALSE;
    for (int i = 0; i < this->getDatabaseSourceCount(); i++) {
	const SoBRLDatabaseSource *source = this->getDatabaseSource(i);
	if (!source || !source->hasCompactInstanceIndex() ||
	    (!includeOverlays && source->auxiliarySource.getValue()))
	    continue;
	SbBox3f sourceBounds;
	if (source->getCompactInstanceBoundsForPath(path, TRUE, sourceBounds)) {
	    bounds.extendBy(sourceBounds);
	    compactBoundsValid = TRUE;
	}
    }
    if (compactBoundsValid)
	return TRUE;

    if (!path[0] || !normalizedPath[0])
	node = this->d->root;
    if (!node)
	node = this->findDatabaseSource(path);
    if (!node)
	node = this->findGroup(path);
    if (!node)
	node = this->findShape(path);

    return scene_bounds_for_node(node, bounds, includeOverlays);
}

static SbBool
find_scene_bounds_summary_in_node(const SoNode *node, int &index,
				  int ownerSourceIndex, const SbString &ownerSourcePath,
				  const SbString &nodePath, BObolSceneBoundsSummary &summary)
{
    if (!node)
	return FALSE;

    if (node->isOfType(SoBRLDatabaseSource::getClassTypeId())) {
	const SoBRLDatabaseSource *source =
	    static_cast<const SoBRLDatabaseSource *>(node);
	const int sourceBoundsCount =
	    source->getRealizedBoundsSummaryCount();
	if (index >= sourceBoundsCount) {
	    index -= sourceBoundsCount;
	    return FALSE;
	}
	const int sourceBoundsIndex = index;
	if (!source->getRealizedBoundsSummary(sourceBoundsIndex, summary))
	    return FALSE;
	summary.ownerSourceIndex = ownerSourceIndex;
	if (ownerSourcePath.getLength() > 0)
	    summary.ownerSourcePath = ownerSourcePath;
	return TRUE;
    }

    if (index == 0) {
	scene_bounds_summary_fill(node, ownerSourceIndex, ownerSourcePath,
				  nodePath, summary);
	return TRUE;
    }
    index--;

    if (node->isOfType(SoGroup::getClassTypeId())) {
	const SoGroup *group = static_cast<const SoGroup *>(node);
	for (int i = 0; i < group->getNumChildren(); i++) {
	    const SoNode *child = group->getChild(i);
	    const SbString childPath =
		scene_child_summary_path(nodePath, child);
	    if (find_scene_bounds_summary_in_node(child, index,
						  ownerSourceIndex, ownerSourcePath, childPath, summary))
		return TRUE;
	}
    }

    return FALSE;
}

int
BObolSceneController::getSceneBoundsSummaryCount(void) const
{
    return this->getSceneTreeSummaryCount();
}

SbBool
BObolSceneController::getSceneBoundsSummary(int index,
	BObolSceneBoundsSummary &summary) const
{
    summary = BObolSceneBoundsSummary();
    if (index < 0 || !this->d->root)
	return FALSE;

    if (index == 0) {
	scene_bounds_summary_fill(this->d->root, -1, "", "/", summary);
	return TRUE;
    }
    index--;

    if (!this->d->root->isOfType(SoGroup::getClassTypeId()))
	return FALSE;

    const SoGroup *group = static_cast<const SoGroup *>(this->d->root);
    int sourceIndex = 0;
    for (int i = 0; i < group->getNumChildren(); i++) {
	const SoNode *child = group->getChild(i);
	int childOwnerIndex = -1;
	SbString childOwnerPath("");
	if (child &&
	    child->isOfType(SoBRLDatabaseSource::getClassTypeId())) {
	    const SoBRLDatabaseSource *source =
		static_cast<const SoBRLDatabaseSource *>(child);
	    childOwnerIndex = sourceIndex;
	    childOwnerPath = source->path.getValue();
	    sourceIndex++;
	}

	const SbString childPath = scene_child_summary_path("/", child);
	if (find_scene_bounds_summary_in_node(child, index,
					      childOwnerIndex, childOwnerPath, childPath, summary))
	    return TRUE;
    }

    return FALSE;
}

// Local Variables:
// tab-width: 8
// mode: C++
// c-basic-offset: 4
// indent-tabs-mode: t
// c-file-style: "stroustrup"
// End:
// ex: shiftwidth=4 tabstop=8
