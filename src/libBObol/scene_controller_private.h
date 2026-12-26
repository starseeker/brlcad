/*       S C E N E _ C O N T R O L L E R _ P R I V A T E . H      
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 */

#ifndef BOBOL_SCENE_CONTROLLER_PRIVATE_H
#define BOBOL_SCENE_CONTROLLER_PRIVATE_H

#include <Inventor/tools/SbModernUtils.h>

#include "bu/str.h"

#include "BObol/BDatabaseSource.h"
#include "BObol/BDrawCache.h"
#include "BObol/BGrid.h"
#include "BObol/BLineLayerOverlay.h"
#include "BObol/BMaterialObject.h"
#include "BObol/BMeshShape.h"
#include "BObol/BRealizeAction.h"
#include "BObol/BSceneController.h"
#include "BObol/BSceneGroup.h"
#include "BObol/BVListShape.h"
#include "identity_counter_private.h"
#include "performance_private.h"
#include "scalar_publication_private.h"
#include "database_source_private.h"
#include "database_source_realization.h"

#include "raytrace.h"

#include <Inventor/SbName.h>
#include <Inventor/misc/SoChildList.h>
#include <exception>
#include <Inventor/SbViewportRegion.h>
#include <Inventor/actions/SoGetBoundingBoxAction.h>
#include <Inventor/lists/SoAuditorList.h>
#include <Inventor/lists/SbList.h>
#include <Inventor/misc/SoNotRec.h>
#include <Inventor/sensors/SoNodeSensor.h>
#include <Inventor/nodes/SoGroup.h>
#include <Inventor/nodes/SoMatrixTransform.h>
#include <Inventor/nodes/SoNode.h>
#include <Inventor/nodes/SoSeparator.h>

#include <algorithm>
#include <limits>
#include <set>
#include <stdexcept>
#include <map>
#include <string.h>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <type_traits>
#include <utility>
#include <vector>


inline const char *
skip_leading_slash(const char *path)
{
    if (!path)
	return "";
    while (*path == '/')
	path++;
    return path;
}

inline std::string
normalized_index_key(const char *key)
{
    const char *normalized = skip_leading_slash(key);
    const size_t len = strlen(normalized);
    std::vector<char> stable;
    stable.resize(len + 1);
    if (len)
	memcpy(stable.data(), normalized, len);
    stable[len] = '\0';
    return std::string(stable.data(), len);
}

inline int
scene_path_equal(const char *stored, const char *path)
{
    if (!stored || !path)
	return 0;
    if (bu_strcmp(stored, path) == 0)
	return 1;
    return bu_strcmp(skip_leading_slash(stored), skip_leading_slash(path)) == 0;
}

inline bool
scene_path_contains(const std::string &ancestor, const std::string &path)
{
    return ancestor == path ||
	(path.size() > ancestor.size() &&
	 path.compare(0, ancestor.size(), ancestor) == 0 &&
	 path[ancestor.size()] == '/');
}

inline int
database_source_path_equal(const SoBRLDatabaseSource *source,
			   const char *path)
{
    if (!source || !path)
	return 0;
    const char *sourcePath = source->path.getValue().getString();
    return scene_path_equal(sourcePath, path);
}

inline SbString
database_source_effective_instance_key(const SoBRLDatabaseSource *source)
{
    if (!source)
	return "";
    const SbString key = source->instanceKey.getValue();
    if (key.getLength() > 0)
	return key;
    return source->path.getValue();
}

inline int
database_source_instance_key_equal(const SoBRLDatabaseSource *source,
				   const char *instanceKey)
{
    if (!source || !instanceKey)
	return 0;
    const SbString key = database_source_effective_instance_key(source);
    const char *stored = key.getString();
    return scene_path_equal(stored, instanceKey);
}

inline void
index_put(std::unordered_map<std::string, SoBRLDatabaseSource *> &index,
	  const char *key,
	  SoBRLDatabaseSource *source)
{
    if (!key || !key[0] || !source)
	return;

    const char *normalized = skip_leading_slash(key);
    if (normalized && normalized[0])
	index[std::string(normalized)] = source;
}

inline void
parent_index_put(std::unordered_map<std::string, SoGroup *> &index,
		 const char *key,
		 SoGroup *parent)
{
    if (!key || !key[0] || !parent)
	return;

    const char *normalized = skip_leading_slash(key);
    if (normalized && normalized[0])
	index[std::string(normalized)] = parent;
}

inline void
group_index_put(std::unordered_map<std::string, SoGroup *> &index,
		const char *key,
		SoGroup *group)
{
    if (!key || !key[0] || !group)
	return;

    const char *normalized = skip_leading_slash(key);
    if (normalized && normalized[0])
	index[std::string(normalized)] = group;
}

inline SbString
scene_group_index_path(const SoGroup *group)
{
    if (!group || !group->isOfType(SoBRLSceneGroup::getClassTypeId()))
	return "";

    const SoBRLSceneGroup *sceneGroup =
	static_cast<const SoBRLSceneGroup *>(group);
    return sceneGroup->groupPath.getValue();
}

inline void
source_order_put(std::vector<SoBRLDatabaseSource *> &order,
		 std::unordered_map<SoBRLDatabaseSource *, size_t> &orderIndex,
		 SoBRLDatabaseSource *source)
{
    if (!source || orderIndex.find(source) != orderIndex.end())
	return;

    orderIndex[source] = order.size();
    order.push_back(source);
}

inline SoBRLDatabaseSource *
find_database_source_instance_recursive(SoGroup *group,
					const char *sourceInstanceKey,
					SoGroup **parentOut = NULL, int *childIndexOut = NULL)
{
    if (parentOut)
	*parentOut = NULL;
    if (childIndexOut)
	*childIndexOut = -1;
    if (!group || !sourceInstanceKey)
	return NULL;

    for (int i = 0; i < group->getNumChildren(); i++) {
	SoNode *node = group->getChild(i);
	if (!node)
	    continue;
	if (node->isOfType(SoBRLDatabaseSource::getClassTypeId())) {
	    SoBRLDatabaseSource *source =
		static_cast<SoBRLDatabaseSource *>(node);
	    if (database_source_instance_key_equal(source,
						   sourceInstanceKey)) {
		if (parentOut)
		    *parentOut = group;
		if (childIndexOut)
		    *childIndexOut = i;
		return source;
	    }
	}
	if (node->isOfType(SoGroup::getClassTypeId())) {
	    SoBRLDatabaseSource *found =
		find_database_source_instance_recursive(
		    static_cast<SoGroup *>(node), sourceInstanceKey,
		    parentOut, childIndexOut);
	    if (found)
		return found;
	}
    }

    return NULL;
}

/* Small parent chains use the native list's inline storage. Once a traversal
 * exceeds that capacity, hashed membership preserves bounded graph-walk cost. */
class SceneNodeSet : private SbList<SoNode *> {
public:
    bool insert(SoNode *node)
    {
	if (this->expanded) return this->nodes.insert(node).second;
	if (this->find(node) >= 0) return false;
	if (this->getLength() < this->getArraySize()) {
	    this->append(node);
	    return true;
	}
	this->nodes.reserve(size_t(this->getLength()) + 1);
	for (int i = 0; i < this->getLength(); ++i) this->nodes.insert((*this)[i]);
	this->nodes.insert(node);
	this->truncate(0);
	this->expanded = true;
	return true;
    }
    void erase(SoNode *node)
    {
	if (this->expanded) this->nodes.erase(node);
	else {
	    const int index = this->find(node);
	    if (index >= 0) this->removeFast(index);
	}
    }
private:
    std::unordered_set<SoNode *> nodes;
    bool expanded = false;
};

template <typename Visit, typename Children>
inline bool
scene_walk(SoNode *root, SoGroup *parent, Visit visit, Children children)
{
    struct Entry { SoNode *node; SoGroup *parent; bool exit; };
    SbList<Entry> pending;
    pending.append({root, parent, false});
    SceneNodeSet ancestors;
    while (pending.getLength() > 0) {
        const auto entry = pending.pop();
        if (!entry.node) continue;
        if (entry.exit) { ancestors.erase(static_cast<SoGroup *>(entry.node)); continue; }
        visit(entry.node, entry.parent);
        if (!entry.node->isOfType(SoGroup::getClassTypeId())) continue;
        auto *group = static_cast<SoGroup *>(entry.node);
        if (!ancestors.insert(group)) return false;
        pending.append({group, entry.parent, true});
        const auto *prepared = children(group);
        if (prepared) {
	for (auto it = prepared->rbegin(); it != prepared->rend(); ++it) pending.append({*it, group, false});
        } else {
	for (int i = group->getNumChildren(); i > 0; --i) pending.append({group->getChild(i - 1), group, false});
        }
    }
    return true;
}

inline void
index_database_sources_recursive(
    SoGroup *group,
    std::unordered_map<std::string, SoGroup *> &groupPathIndex,
    std::unordered_map<std::string, SoBRLDatabaseSource *> &pathIndex,
    std::unordered_map<std::string, std::vector<SoBRLDatabaseSource *> > &pathInstancesIndex,
    std::unordered_map<std::string, SoBRLDatabaseSource *> &instanceIndex,
    std::unordered_map<std::string, SoGroup *> &instanceParentIndex,
    std::vector<SoBRLDatabaseSource *> &sourceOrder,
    std::unordered_map<SoBRLDatabaseSource *, size_t> &sourceOrderIndex)
{
    if (!scene_walk(group, nullptr, [&](SoNode *node, SoGroup *parent) {
	if (node->isOfType(SoGroup::getClassTypeId())) {
	    auto *nodeGroup = static_cast<SoGroup *>(node);
	    const auto path = scene_group_index_path(nodeGroup);
	    group_index_put(groupPathIndex, path.getString(), nodeGroup);
	}
	if (!parent || !node->isOfType(SoBRLDatabaseSource::getClassTypeId())) return;
	auto *source = static_cast<SoBRLDatabaseSource *>(node);
	const auto path = source->path.getValue();
	const auto key = database_source_effective_instance_key(source);
	index_put(pathIndex, path.getString(), source);
	if (!sourceOrderIndex.count(source)) pathInstancesIndex[normalized_index_key(path.getString())].push_back(source);
	index_put(instanceIndex, key.getString(), source);
	parent_index_put(instanceParentIndex, key.getString(), parent);
	source_order_put(sourceOrder, sourceOrderIndex, source);
    }, [](SoGroup *) -> const std::vector<SoNode *> * { return nullptr; }))
	throw std::invalid_argument("scene root contains a cycle");
}

inline int
count_database_sources_recursive(const SoGroup *group)
{
    if (!group)
	return 0;

    int count = 0;
    for (int i = 0; i < group->getNumChildren(); i++) {
	const SoNode *node = group->getChild(i);
	if (!node)
	    continue;
	if (node->isOfType(SoBRLDatabaseSource::getClassTypeId())) {
	    count++;
	}
	if (node->isOfType(SoGroup::getClassTypeId()))
	    count += count_database_sources_recursive(
			 static_cast<const SoGroup *>(node));
    }
    return count;
}

inline int
count_scene_groups_recursive(const SoGroup *group)
{
    if (!group)
	return 0;

    int count = 0;
    for (int i = 0; i < group->getNumChildren(); i++) {
	const SoNode *node = group->getChild(i);
	if (!node)
	    continue;
	if (node->isOfType(SoBRLDatabaseSource::getClassTypeId()))
	    continue;
	if (node->isOfType(SoBRLSceneGroup::getClassTypeId()))
	    count++;
	if (node->isOfType(SoGroup::getClassTypeId()))
	    count += count_scene_groups_recursive(
			 static_cast<const SoGroup *>(node));
    }
    return count;
}

inline void
scene_group_path_components(const char *groupPath,
			    std::vector<std::string> &components)
{
    components.clear();
    if (!groupPath)
	return;

    const char *cursor = groupPath;
    while (*cursor == '/')
	cursor++;

    while (*cursor) {
	const char *start = cursor;
	while (*cursor && *cursor != '/')
	    cursor++;
	if (cursor > start)
	    components.push_back(std::string(start,
					     static_cast<size_t>(cursor - start)));
	while (*cursor == '/')
	    cursor++;
    }
}

inline SoGroup *
scene_root_group(SoNode *node)
{
    if (!node || !node->isOfType(SoGroup::getClassTypeId()))
	return NULL;
    return static_cast<SoGroup *>(node);
}

inline const SoGroup *
scene_root_group_const(const SoNode *node)
{
    if (!node || !node->isOfType(SoGroup::getClassTypeId()))
	return NULL;
    return static_cast<const SoGroup *>(node);
}

inline int
scene_group_node_name_equal(const SoNode *node, const char *leafName)
{
    if (!node || !leafName)
	return 0;
    const SbName nodeName = node->getName();
    if (bu_strcmp(nodeName.getString(), leafName) == 0)
	return 1;

    if (node->isOfType(SoBRLSceneGroup::getClassTypeId())) {
	const SoBRLSceneGroup *group =
	    static_cast<const SoBRLSceneGroup *>(node);
	const char *groupPath = group->groupPath.getValue().getString();
	const char *groupLeaf = strrchr(groupPath, '/');
	groupLeaf = groupLeaf ? groupLeaf + 1 : groupPath;
	if (groupLeaf && bu_strcmp(groupLeaf, leafName) == 0)
	    return 1;
    }

    return 0;
}

inline SoGroup *
scene_group_find_child(SoGroup *parent, const char *leafName)
{
    if (!parent || !leafName || !leafName[0])
	return NULL;

    for (int i = 0; i < parent->getNumChildren(); i++) {
	SoNode *child = parent->getChild(i);
	if (!child || !child->isOfType(SoBRLSceneGroup::getClassTypeId()) ||
	    !scene_group_node_name_equal(child, leafName))
	    continue;
	return static_cast<SoGroup *>(child);
    }

    return NULL;
}

inline int
scene_group_find_child_index(SoGroup *parent, const SoNode *child)
{
    if (!parent || !child)
	return -1;
    for (int i = 0; i < parent->getNumChildren(); i++) {
	if (parent->getChild(i) == child)
	    return i;
    }
    return -1;
}

inline const SoGroup *
scene_group_find_child_const(const SoGroup *parent, const char *leafName)
{
    if (!parent || !leafName || !leafName[0])
	return NULL;

    for (int i = 0; i < parent->getNumChildren(); i++) {
	const SoNode *child = parent->getChild(i);
	if (!child || !child->isOfType(SoBRLSceneGroup::getClassTypeId()) ||
	    !scene_group_node_name_equal(child, leafName))
	    continue;
	return static_cast<const SoGroup *>(child);
    }

    return NULL;
}

inline const SoGroup *
scene_group_find_path_const(const SoNode *sceneRoot, const char *groupPath)
{
    if (!groupPath)
	return NULL;

    const SoGroup *current = scene_root_group_const(sceneRoot);
    if (!current)
	return NULL;

    std::vector<std::string> components;
    scene_group_path_components(groupPath, components);
    for (size_t i = 0; i < components.size(); i++) {
	current = scene_group_find_child_const(current,
					       components[i].c_str());
	if (!current)
	    return NULL;
    }

    return current;
}

inline SbString
scene_child_summary_path(const SbString &parentPath, const SoNode *child)
{
    if (!child)
	return "";

    const SbName childName = child->getName();
    if (childName.getLength() == 0)
	return "";

    if (parentPath.getLength() == 0 ||
	bu_strcmp(parentPath.getString(), "/") == 0)
	return SbString(childName.getString());

    SbString childPath = parentPath;
    childPath += "/";
    childPath += childName.getString();
    return childPath;
}

inline SbString
scene_group_append_path(const SbString &parentPath, const char *leafName)
{
    if (!leafName || !leafName[0])
	return parentPath;

    if (parentPath.getLength() == 0 ||
	bu_strcmp(parentPath.getString(), "/") == 0)
	return SbString(leafName);

    SbString childPath = parentPath;
    childPath += "/";
    childPath += leafName;
    return childPath;
}

inline SbString
scene_group_component_path(const std::vector<std::string> &components,
			   size_t count)
{
    SbString path("");
    const size_t limit = count < components.size() ?
			 count : components.size();
    for (size_t i = 0; i < limit; i++)
	path = scene_group_append_path(path, components[i].c_str());
    return path;
}

inline SbString
scene_group_summary_path(const SoNode *node, const SbString &fallbackPath)
{
    if (node && node->isOfType(SoBRLSceneGroup::getClassTypeId())) {
	const SoBRLSceneGroup *group =
	    static_cast<const SoBRLSceneGroup *>(node);
	if (group->groupPath.getValue().getLength() > 0)
	    return group->groupPath.getValue();
    }

    if (node && node->isOfType(SoBRLLineLayerOverlay::getClassTypeId())) {
	const SoBRLLineLayerOverlay *overlay =
	    static_cast<const SoBRLLineLayerOverlay *>(node);
	if (overlay->overlayId.getValue().getLength() > 0)
	    return overlay->overlayId.getValue();
    }

    if (node && node->isOfType(SoBRLGrid::getClassTypeId())) {
	const SoBRLGrid *grid = static_cast<const SoBRLGrid *>(node);
	if (grid->overlayId.getValue().getLength() > 0)
	    return grid->overlayId.getValue();
    }

    return fallbackPath;
}

inline constexpr float scene_state_tolerance = 0.000001f;

inline int
scene_group_float_different(float a, float b)
{
    const float delta = a - b;
    return delta < -scene_state_tolerance || delta > scene_state_tolerance;
}

inline int
scene_group_color_equal(const SbColor &a, const SbColor &b)
{
    return !scene_group_float_different(a[0], b[0]) &&
	   !scene_group_float_different(a[1], b[1]) &&
	   !scene_group_float_different(a[2], b[2]);
}

inline int
scene_group_vec3f_equal(const SbVec3f &a, const SbVec3f &b)
{
    return !scene_group_float_different(a[0], b[0]) &&
	   !scene_group_float_different(a[1], b[1]) &&
	   !scene_group_float_different(a[2], b[2]);
}

inline int
scene_node_is_shape(const SoNode *node)
{
    return node &&
	   (node->isOfType(SoBRLVListShape::getClassTypeId()) ||
	    node->isOfType(SoBRLMeshShape::getClassTypeId()));
}

inline SbString
scene_shape_node_path(const SoNode *node)
{
    if (!node)
	return "";
    if (node->isOfType(SoBRLVListShape::getClassTypeId()))
	return static_cast<const SoBRLVListShape *>(node)->sourcePath.getValue();
    if (node->isOfType(SoBRLMeshShape::getClassTypeId()))
	return static_cast<const SoBRLMeshShape *>(node)->sourcePath.getValue();
    return "";
}

inline int
scene_shape_path_equal(const SoNode *node, const char *shapePath)
{
    if (!node || !shapePath || !shapePath[0])
	return 0;

    const SbString nodePath = scene_shape_node_path(node);
    if (nodePath.getLength() == 0)
	return 0;

    const char *stored = nodePath.getString();
    if (bu_strcmp(stored, shapePath) == 0)
	return 1;
    return bu_strcmp(skip_leading_slash(stored),
		  skip_leading_slash(shapePath)) == 0;
}

inline SoNode *
scene_shape_find_in_group(SoGroup *group, const char *shapePath,
			  SoGroup **parentOut)
{
    if (!group || !shapePath)
	return NULL;

    for (int i = 0; i < group->getNumChildren(); i++) {
	SoNode *child = group->getChild(i);
	if (!child)
	    continue;

	if (scene_node_is_shape(child) &&
	    scene_shape_path_equal(child, shapePath)) {
	    if (parentOut)
		*parentOut = group;
	    return child;
	}

	if (!child->isOfType(SoGroup::getClassTypeId()) ||
	    child->isOfType(SoBRLDatabaseSource::getClassTypeId()))
	    continue;

	SoNode *found = scene_shape_find_in_group(
			    static_cast<SoGroup *>(child), shapePath, parentOut);
	if (found)
	    return found;
    }

    return NULL;
}

inline SoNode *
scene_shape_find_path(SoNode *sceneRoot, const char *shapePath,
		      SoGroup **parentOut)
{
    if (parentOut)
	*parentOut = NULL;
    if (!shapePath || !shapePath[0])
	return NULL;

    SoGroup *rootGroup = scene_root_group(sceneRoot);
    if (!rootGroup)
	return NULL;
    return scene_shape_find_in_group(rootGroup, shapePath, parentOut);
}

inline SbString
scene_shape_owner_source_path(const SoNode *node)
{
    if (!node)
	return "";
    if (node->isOfType(SoBRLVListShape::getClassTypeId()))
	return static_cast<const SoBRLVListShape *>(node)->
	       ownerSourcePath.getValue();
    if (node->isOfType(SoBRLMeshShape::getClassTypeId()))
	return static_cast<const SoBRLMeshShape *>(node)->
	       ownerSourcePath.getValue();
    return "";
}

inline SbString
scene_shape_owner_source_instance_key(const SoNode *node)
{
    if (!node)
	return "";
    if (node->isOfType(SoBRLVListShape::getClassTypeId()))
	return static_cast<const SoBRLVListShape *>(node)->
	       ownerSourceInstanceKey.getValue();
    if (node->isOfType(SoBRLMeshShape::getClassTypeId()))
	return static_cast<const SoBRLMeshShape *>(node)->
	       ownerSourceInstanceKey.getValue();
    return "";
}

using SceneChildOrders = std::map<SoGroup *, std::vector<SoNode *>>;

struct SceneGraphChanges {
    explicit SceneGraphChanges(const SceneChildOrders &children)
    {
	for (const auto &entry : children) {
	    auto *parent = entry.first;
	    bool changed = size_t(parent->getNumChildren()) != entry.second.size();
	    if (!changed) for (int i = 0; i < parent->getNumChildren(); ++i)
		if (parent->getChild(i) != entry.second[size_t(i)]) { changed = true; break; }
	    if (!changed) continue;
	    this->parents.push_back(parent);
	    std::unordered_set<SoNode *> previous, next(entry.second.begin(), entry.second.end());
	    for (int i = 0; i < parent->getNumChildren(); ++i) previous.insert(parent->getChild(i));
	    for (auto *node : previous) if (!next.count(node)) this->removed[node].insert(parent);
	    for (auto *node : next) if (!previous.count(node)) this->added[node].insert(parent);
	}
    }
    std::vector<SoGroup *> parents;
    std::unordered_map<SoNode *, std::set<SoGroup *>> added, removed;
};

class BObolSceneController::RootOwnership : public SoNodeSensor {
public:
    RootOwnership(BObolSceneController &owner, SoNode *root) : SoNodeSensor(observed, nullptr), scene(owner)
    {
	this->setPriority(0);
	if (root) this->attach(root);
    }
    static std::set<BObolSceneController *> controllers(SoNode *node, const SceneGraphChanges *changes = nullptr);
    template <typename Visit> static void visitControllers(SoNode *node, const SceneGraphChanges *changes, Visit visit);
private:
    // The native auditor identifies a controller at its current root. Scene
    // publications commit peer effects before notification; observing the root
    // does not create another revision effect or schedule policy work.
    static void observed(void *, SoSensor *) {}
    BObolSceneController &scene;
};

struct SceneIndexes {
    std::unordered_map<std::string, SoGroup *> groupPathIndex;
    std::unordered_map<std::string, SoBRLDatabaseSource *> databaseSourcePathIndex;
    std::unordered_map<std::string, std::vector<SoBRLDatabaseSource *>> databaseSourcePathInstancesIndex;
    std::unordered_map<std::string, SoBRLDatabaseSource *> databaseSourceInstanceIndex;
    std::unordered_map<std::string, SoGroup *> databaseSourceInstanceParentIndex;
    std::unordered_map<uint64_t, SoBRLDatabaseSource *> databaseSourceRoutingIndex;
    std::vector<SoBRLDatabaseSource *> databaseSourceOrder;
    std::unordered_map<SoBRLDatabaseSource *, size_t> databaseSourceOrderIndex;

    explicit SceneIndexes(SoNode *root = nullptr)
    {
	if (!root || !root->isOfType(SoGroup::getClassTypeId())) return;
	index_database_sources_recursive(static_cast<SoGroup *>(root), this->groupPathIndex, this->databaseSourcePathIndex,
	    this->databaseSourcePathInstancesIndex, this->databaseSourceInstanceIndex, this->databaseSourceInstanceParentIndex,
	    this->databaseSourceOrder, this->databaseSourceOrderIndex);
	for (auto *source : this->databaseSourceOrder) this->databaseSourceRoutingIndex.emplace(source->getCompactSourceRoutingId(), source);
    }
    void swap(SceneIndexes &other) noexcept
    {
	this->groupPathIndex.swap(other.groupPathIndex);
	this->databaseSourcePathIndex.swap(other.databaseSourcePathIndex);
	this->databaseSourcePathInstancesIndex.swap(other.databaseSourcePathInstancesIndex);
	this->databaseSourceInstanceIndex.swap(other.databaseSourceInstanceIndex);
	this->databaseSourceInstanceParentIndex.swap(other.databaseSourceInstanceParentIndex);
	this->databaseSourceRoutingIndex.swap(other.databaseSourceRoutingIndex);
	this->databaseSourceOrder.swap(other.databaseSourceOrder);
	this->databaseSourceOrderIndex.swap(other.databaseSourceOrderIndex);
    }
};

struct BObolSceneController::Impl {
    Impl(void) :
	root(NULL),
	structuralRevision(0),
	frameRevision(0),
	mutationBatchDepth(0),
	mutationBatchStructuralRevisionPending(FALSE),
	mutationBatchFrameRevisionPending(FALSE),
	databaseSourceIndexValid(FALSE),
	lastVisitedSourceCount(0),
	lastRealizedSourceCount(0),
	lastFailedSourceCount(0),
	lastDiagnostics(""),
	realizationRepository(std::make_shared<BObolRealizationRepository>())
    {
    }

    SoNode *root;
    uint64_t structuralRevision;
    uint64_t frameRevision;
    int mutationBatchDepth;
    SbBool mutationBatchStructuralRevisionPending;
    SbBool mutationBatchFrameRevisionPending;
    mutable SbBool databaseSourceIndexValid;
    SceneIndexes indexes;
    std::unique_ptr<RootOwnership> rootOwnership;
    bool closing = false;
    unsigned int lastVisitedSourceCount;
    unsigned int lastRealizedSourceCount;
    unsigned int lastFailedSourceCount;
    SbString lastDiagnostics;
    SoBRLRealizeAction *activeRealizationAction = nullptr;
    std::shared_ptr<BObolRealizationRepository> realizationRepository;
};

template <typename Visit>
void
BObolSceneController::RootOwnership::visitControllers(SoNode *node, const SceneGraphChanges *changes, Visit visit)
{
    SbList<SoNode *> pending;
    pending.append(node);
    SceneNodeSet visited;
    while (pending.getLength() > 0) {
	auto *current = pending.pop();
	if (!current || !visited.insert(current)) continue;
	if (changes) {
	    auto added = changes->added.find(current);
	    if (added != changes->added.end()) for (auto *parent : added->second) pending.append(parent);
	}
	const auto &auditors = current->getAuditors();
	for (int i = 0; i < auditors.getLength(); ++i) {
	    if (auditors.getType(i) == SoNotRec::PARENT) {
		auto *parent = static_cast<SoGroup *>(auditors.getObject(i));
		if (changes) {
		    auto removed = changes->removed.find(current);
		    if (removed != changes->removed.end() && removed->second.count(parent)) continue;
		}
		pending.append(parent);
	    } else if (auditors.getType(i) == SoNotRec::SENSOR) {
		auto *owner = dynamic_cast<RootOwnership *>(static_cast<SoDataSensor *>(auditors.getObject(i)));
		if (owner && owner->scene.d->root == current && !owner->scene.d->closing) visit(&owner->scene);
	    }
	}
    }
}

inline std::set<BObolSceneController *>
BObolSceneController::RootOwnership::controllers(SoNode *node, const SceneGraphChanges *changes)
{
    std::set<BObolSceneController *> result;
    visitControllers(node, changes, [&result](BObolSceneController *owner) { result.insert(owner); });
    return result;
}

/* Compose peer revisions across all changed nodes before callbacks. A structural
 * effect includes a frame effect, so an enclosing publication advances each
 * affected controller once even when fields and hierarchy both change. */
class BObolSceneController::PeerEffects {
public:
    enum class Revision { Frame, Structural };
    explicit PeerEffects(BObolSceneController &owner) : scene(owner) {}
    PeerEffects(BObolSceneController &owner, SoNode *target) : PeerEffects(owner) { this->include(target, Revision::Frame); }
    void include(SoNode *target, Revision revision)
    {
	RootOwnership::visitControllers(target, nullptr, [this, revision](BObolSceneController *controller) {
	    if (controller == &this->scene) return;
	    auto inserted = this->peers.emplace(controller, revision);
	    if (revision == Revision::Structural) inserted.first->second = revision;
	});
    }
    void commit() noexcept
    {
	for (const auto &entry : this->peers) {
	    if (entry.second == Revision::Structural) {
		entry.first->clearDatabaseSourceIndex();
		entry.first->advanceStructuralRevision();
	    } else entry.first->advanceFrameRevision();
	}
    }
    static void frameCommitted(void *context) noexcept
    {
	auto &self = *static_cast<PeerEffects *>(context);
	self.commit();
	self.scene.advanceFrameRevision();
    }
private:
    BObolSceneController &scene;
    std::map<BObolSceneController *, Revision> peers;
};

inline std::vector<SoBRLDatabaseSource *>
scene_sources(SoNode *root)
{
    std::vector<SoBRLDatabaseSource *> sources;
    std::unordered_set<SoBRLDatabaseSource *> visited;
    if (!scene_walk(root, nullptr, [&](SoNode *node, SoGroup *parent) {
	if (!parent || !node->isOfType(SoBRLDatabaseSource::getClassTypeId())) return;
	auto *source = static_cast<SoBRLDatabaseSource *>(node);
	if (visited.insert(source).second) sources.push_back(source);
    }, [](SoGroup *) -> const std::vector<SoNode *> * { return nullptr; }))
	throw std::invalid_argument("scene root contains a cycle");
    return sources;
}

SbString database_source_parent_path_from_source_path(const char *sourcePath);
int scene_path_component_count(const char *path);

template <typename Value>
class PreparedSceneIndex {
public:
    using Map = std::unordered_map<std::string, Value *>;
    explicit PreparedSceneIndex(Map &index) : target(index) {}
    void set(const std::string &key, Value *value)
    {
	if (!key.empty()) this->changes[key] = value;
    }
    bool contains(const std::string &key) const { return this->changes.count(key) != 0; }
    bool empty() const { return this->changes.empty(); }
    void prepare()
    {
	size_t added = 0;
	for (const auto &entry : this->changes)
	    if (entry.second && this->target.find(entry.first) == this->target.end()) {
		this->nodes.emplace(entry);
		++added;
	    }
	if (added) this->target.reserve(this->target.size() + added);
    }
    void commit() noexcept
    {
	for (const auto &entry : this->changes) {
	    auto found = this->target.find(entry.first);
	    if (!entry.second) {
		if (found != this->target.end()) this->target.erase(found);
	    } else if (found != this->target.end()) found->second = entry.second;
	    else this->target.insert(this->nodes.extract(entry.first));
	}
    }
private:
    Map &target;
    Map changes, nodes;
};

class BObolSceneController::MembershipPublication {
public:
    MembershipPublication(PeerEffects &effects, const SceneChildOrders &children,
	PeerEffects::Revision revision)
    {
	SceneGraphChanges graph(children);
	std::vector<SoNode *> pending;
	for (const auto &entry : graph.added) pending.push_back(entry.first);
	for (const auto &entry : graph.removed) pending.push_back(entry.first);
	std::unordered_set<SoNode *> visited;
	std::unordered_set<SoBRLDatabaseSource *> sources;
	while (!pending.empty()) {
	    auto *node = pending.back(); pending.pop_back();
	    if (!node || !visited.insert(node).second) continue;
	    if (node->isOfType(SoBRLDatabaseSource::getClassTypeId())) sources.insert(static_cast<SoBRLDatabaseSource *>(node));
	    if (!node->isOfType(SoGroup::getClassTypeId())) continue;
	    auto *group = static_cast<SoGroup *>(node);
	    for (int i = 0; i < group->getNumChildren(); ++i) pending.push_back(group->getChild(i));
	    auto next = children.find(group);
	    if (next != children.end()) pending.insert(pending.end(), next->second.begin(), next->second.end());
	}
	this->sourceTopology = !sources.empty();
	const PeerEffects::Revision effectiveRevision = this->sourceTopology ?
	    PeerEffects::Revision::Structural : revision;
	for (auto *parent : graph.parents)
	    effects.include(parent, effectiveRevision);
	struct Draft {
	    std::shared_ptr<BObolRealizationRepository> repository;
	    std::vector<BObolRealizationRepository::SourceMembership> memberships;
	    std::set<SoBRLDatabaseSource *> seeded;
	};
	std::map<BObolRealizationRepository *, Draft> drafts;
	auto stage = [&drafts](BObolSceneController *controller, SoBRLDatabaseSource *source, bool present) {
	    auto repository = controller->d->realizationRepository;
	    if (repository->hasSourceOwner(controller, source) == present) return;
	    auto &draft = drafts[repository.get()];
	    draft.repository = repository;
	    draft.memberships.push_back({controller, source, present});
	    if (present) draft.seeded.insert(source);
	};
	for (auto *source : sources) {
	    const auto previous = RootOwnership::controllers(source);
	    const auto next = RootOwnership::controllers(source, &graph);
	    for (auto *controller : previous)
		if (controller->d->root != source && !next.count(controller)) stage(controller, source, false);
	    for (auto *controller : next)
		if (controller->d->root != source) stage(controller, source, true);
	}
	for (auto &entry : drafts) {
	    auto &draft = entry.second;
	    auto update = draft.repository->prepareSourceMembership(draft.memberships,
		std::vector<SoBRLDatabaseSource *>(draft.seeded.begin(), draft.seeded.end()));
	    this->updates.push_back({std::move(draft.repository), std::move(update)});
	}
    }
    void commit() noexcept
    {
	for (auto &update : this->updates) update.fields->commit();
    }
    bool changesSourceTopology() const noexcept { return this->sourceTopology; }
private:
    struct Update {
	std::shared_ptr<BObolRealizationRepository> repository;
	std::unique_ptr<BObolRealizationRepository::SourceUpdate> fields;
    };
    std::vector<Update> updates;
    bool sourceTopology = false;
};

class BObolSceneController::HierarchyPublication {
public:
    explicit HierarchyPublication(BObolSceneController &owner) : scene(owner), peers(owner), groups(owner.d->indexes.groupPathIndex)
    {
	this->retainedNodes.emplace_back(owner.d->root);
	if (!owner.d->databaseSourceIndexValid) owner.rebuildDatabaseSourceIndex();
    }
    SoGroup *ensurePath(const char *path)
    {
	SoGroup *target = scene_root_group(this->scene.d->root);
	std::vector<std::string> components;
	scene_group_path_components(path, components);
	for (const auto &component : components) {
	    this->groupPath = scene_group_append_path(this->groupPath, component.c_str());
	    auto *group = this->scene.findIndexedGroup(this->groupPath.getString());
	    if (!group) {
		auto *created = new SoBRLSceneGroup;
		SbModernUtils::SoNodeRef retained(created);
		this->retainedNodes.push_back(std::move(retained));
		created->setName(SbName(component.c_str()));
		created->groupPath = this->groupPath;
		this->nextChildren(target).push_back(created);
		this->groups.set(normalized_index_key(this->groupPath.getString()), created);
		group = created;
	    }
	    target = group;
	}
	return target;
    }
    bool reaches(SoGroup *ancestor, SoGroup *target) const
    {
	std::vector<SoGroup *> pending{ancestor};
	std::unordered_set<SoGroup *> visited;
	while (!pending.empty()) {
	    auto *group = pending.back(); pending.pop_back();
	    if (group == target) return true;
	    if (!visited.insert(group).second) continue;
	    auto append = [&pending](SoNode *child) {
		if (child->isOfType(SoGroup::getClassTypeId())) pending.push_back(static_cast<SoGroup *>(child));
	    };
	    const auto prepared = this->childOrders.find(group);
	    if (prepared != this->childOrders.end()) {
		for (auto *child : prepared->second) append(child);
	    } else {
		for (int i = 0; i < group->getNumChildren(); ++i) append(group->getChild(i));
	    }
	}
	return false;
    }
    const std::vector<SoNode *> *preparedChildren(SoGroup *group) const
    {
	auto found = this->childOrders.find(group);
	return found == this->childOrders.end() ? nullptr : &found->second;
    }
    PeerEffects &effects() { return this->peers; }
    const SbString &path() const { return this->groupPath; }
    bool changed() const { return !this->childOrders.empty(); }
    bool changesSourceTopology() const noexcept
    {
	return this->membership && this->membership->changesSourceTopology();
    }
    std::vector<SoNode *> &nextChildren(SoGroup *parent)
    {
	auto inserted = this->childOrders.emplace(parent, std::vector<SoNode *>());
	auto &order = inserted.first->second;
	if (inserted.second) {
	    this->retainedNodes.emplace_back(parent);
	    order.reserve(size_t(parent->getNumChildren()) + 1);
	    for (int i = 0; i < parent->getNumChildren(); ++i) order.push_back(parent->getChild(i));
	}
	return order;
    }
    void removeChild(SoGroup *parent, int index)
    {
	auto &order = this->nextChildren(parent);
	this->removals.emplace(parent, parent->getChildren()->prepareRemoval({index}));
	order.erase(order.begin() + index);
    }
    void prepare(bool prepareChildren = true,
	PeerEffects::Revision revision = PeerEffects::Revision::Structural)
    {
	if (prepareChildren) {
	    for (auto &edit : this->childOrders)
		if (!this->removals.count(edit.first))
		    this->children.push_back(edit.first->getChildren()->prepareReplacement(edit.second));
	}
	this->groups.prepare();
	if (!this->childOrders.empty())
	    this->membership = std::make_unique<MembershipPublication>(
		this->peers, this->childOrders, revision);
    }
    void commit() noexcept
    {
	for (auto &edit : this->children) edit->commit();
	for (auto &edit : this->removals) edit.second->commit();
	this->commitEffects();
    }
    void commitEffects() noexcept
    {
	this->groups.commit();
	if (this->membership) this->membership->commit();
	this->peers.commit();
    }
    void notify(std::exception_ptr &failure)
    {
	auto notify = [&failure](auto &edit) {
	    try { edit->notify(); }
	    catch (...) { if (!failure) failure = std::current_exception(); }
	};
	for (auto &edit : this->children) notify(edit);
	for (auto &edit : this->removals) notify(edit.second);
    }
private:
    BObolSceneController &scene;
    PeerEffects peers;
    SbString groupPath;
    std::vector<SbModernUtils::SoNodeRef> retainedNodes;
    SceneChildOrders childOrders;
    std::unique_ptr<MembershipPublication> membership;
    std::vector<std::unique_ptr<SoChildList::Replacement>> children;
    std::map<SoGroup *, std::unique_ptr<SoChildList::Removal>> removals;
    PreparedSceneIndex<SoGroup> groups;
};

class BObolSceneController::GroupPublication {
public:
    GroupPublication(BObolSceneController &owner, SoBRLSceneGroup &target) :
	scene(owner), retained(&target), candidate(new SoBRLSceneGroup)
    {
	this->next().enableNotify(FALSE);
	copy_publication_scalar_fields(this->next(), target);
    }
    void setIntent(const char *groupPath, const char *intentPath, int drawMode,
	int fallbackDrawMode, SbBool overlayIntent, uint32_t revalidationRevision)
    {
	auto &value = this->next();
	SbString retainedPath = value.groupPath.getValue();
	if (retainedPath.getLength() == 0) retainedPath = skip_leading_slash(groupPath);
	value.drawIntentValid = TRUE;
	value.drawIntentPath = intentPath && intentPath[0] ? SbString(intentPath) : retainedPath;
	value.drawMode = drawMode;
	value.fallbackDrawMode = fallbackDrawMode;
	value.overlayIntent = overlayIntent;
	value.revalidationRevision = revalidationRevision;
    }
    void setDisplay(SbBool visible, SbBool selected, SbBool highlighted, int lineStyle,
	int lineWidth, float transparency, SbBool colorOverride, const SbColor &color,
	SbBool materialColorValid, const SbColor &materialColor, uint32_t materialRevision)
    {
	auto &value = this->next();
	value.visible = visible;
	value.selected = selected;
	value.highlighted = highlighted;
	value.lineStyle = lineStyle;
	value.lineWidth = lineWidth;
	if (scene_group_float_different(value.transparency.getValue(), transparency))
	    value.transparency = transparency;
	value.colorOverride = colorOverride;
	if (!scene_group_color_equal(value.color.getValue(), color)) value.color = color;
	value.materialColorValid = materialColorValid;
	if (!scene_group_color_equal(value.materialColor.getValue(), materialColor)) value.materialColor = materialColor;
	value.materialRevision = materialRevision;
    }
    void setDisplayPatch(const BObolDatabaseSourceDisplayPatch &patch)
    {
	auto &value = this->next();
	if (patch.visibleValid) value.visible = patch.visible;
	if (patch.selectedValid) value.selected = patch.selected;
	if (patch.highlightedValid) value.highlighted = patch.highlighted;
	if (patch.lineStyleValid) value.lineStyle = patch.lineStyle;
	if (patch.lineWidthValid) value.lineWidth = patch.lineWidth;
	if (patch.transparencyValid &&
	    scene_group_float_different(value.transparency.getValue(),
		patch.transparency))
	    value.transparency = patch.transparency;
	if (patch.colorOverrideValid)
	    value.colorOverride = patch.colorOverride;
	if (patch.colorValid &&
	    !scene_group_color_equal(value.color.getValue(), patch.color))
	    value.color = patch.color;
    }
    void setPath(const SbString &path) { this->next().groupPath = path; }
    void setIntentPath(const SbString &path)
    {
	if (this->next().drawIntentValid.getValue())
	    this->next().drawIntentPath = path;
    }
    void prepare()
    {
	this->fields = std::make_unique<PreparedScalarFields>(*this->retained.get(), this->next());
    }
    bool changed() const { return this->fields->changed(); }
    void commit() { this->fields->commit(); }
    void restore() { this->fields->restore(); }
    void notify(std::exception_ptr &failure)
    {
	if (this->changed()) this->fields->notify(failure);
    }
    int publish()
    {
	this->prepare();
	if (!this->changed()) return 0;
	PeerEffects effects(this->scene, this->retained.get());
	this->commit();
	effects.commit();
	this->scene.advanceFrameRevision();
	this->restore();
	std::exception_ptr failure;
	this->notify(failure);
	if (failure) std::rethrow_exception(failure);
	return 1;
    }
private:
    SoBRLSceneGroup &next() { return *static_cast<SoBRLSceneGroup *>(this->candidate.get()); }
    BObolSceneController &scene;
    SbModernUtils::SoNodeRef retained, candidate;
    std::unique_ptr<PreparedScalarFields> fields;
};

class BObolSceneController::ChildPublication {
public:
    enum class Effect { Frame, Structural };

    ChildPublication(BObolSceneController &owner, SoGroup &parent, SoNode &child, bool append) : ChildPublication(owner)
    {
	this->prepareEdit(parent, child, append);
    }
    ChildPublication(BObolSceneController &owner, SoGroup &parent) : ChildPublication(owner)
    {
	auto &children = this->hierarchy.nextChildren(&parent);
	this->retainedChildren.reserve(children.size());
	for (auto *child : children) this->retainedChildren.emplace_back(child);
	children.clear();
	this->prepare(parent, false);
    }
    ChildPublication(BObolSceneController &owner, SoGroup &parent,
	const std::vector<SoNode *> &children,
	Effect requestedEffect = Effect::Structural) : ChildPublication(owner)
    {
	this->effect = requestedEffect;
	for (int i = 0; i < parent.getNumChildren(); ++i) this->retainChild(parent.getChild(i));
	for (auto *child : children) this->retainChild(child);
	this->hierarchy.nextChildren(&parent) = children;
	this->prepare(parent, false, false);
	if (!this->valid)
	    throw std::invalid_argument("realization child replacement contains a cycle");
    }
    ChildPublication(BObolSceneController &owner, const SceneChildOrders &orders,
	bool prepareChildren = false) : ChildPublication(owner)
    {
	if (orders.empty()) throw std::invalid_argument("source child publication has no child orders");
	for (const auto &entry : orders) {
	    auto *parent = entry.first;
	    if (!parent) throw std::invalid_argument("source child publication has no parent");
	    for (int i = 0; i < parent->getNumChildren(); ++i) this->retainChild(parent->getChild(i));
	    for (auto *child : entry.second) this->retainChild(child);
	    this->hierarchy.nextChildren(parent) = entry.second;
	}
	this->prepare(*orders.begin()->first, false, prepareChildren);
	if (!this->valid) throw std::invalid_argument("source child publication contains a cycle");
    }
    void includeEffect(SoNode *node)
    {
	this->hierarchy.effects().include(node, PeerEffects::Revision::Frame);
    }
    void includeStructuralEffect(SoNode *node)
    {
	this->hierarchy.effects().include(node, PeerEffects::Revision::Structural);
    }
    void commitEffects() noexcept { this->commit(false); }
    static int moveShape(BObolSceneController &owner, SoGroup &parent, SoGroup &destination, SoNode &shape)
    {
	ChildPublication publication(owner);
	publication.retainedChildren.emplace_back(&shape);
	publication.hierarchy.removeChild(&parent, scene_group_find_child_index(&parent, &shape));
	publication.hierarchy.nextChildren(&destination).push_back(&shape);
	publication.prepare(parent, false);
	return publication.publish();
    }
    static int removeSource(BObolSceneController &owner, SoBRLDatabaseSource *source)
    {
	if (!source) return 0;
	ChildPublication publication(owner);
	const SbString key = database_source_effective_instance_key(source);
	SoGroup *parent = owner.findIndexedDatabaseSourceInstanceParent(key.getString());
	if (!parent || scene_group_find_child_index(parent, source) < 0) {
	    // A colliding instance key can index another source's parent. Keep
	    // the node selected by the path lookup as the removal target.
	    parent = nullptr;
	    if (!publication.walk(owner.d->root, nullptr, [&](SoNode *node, SoGroup *nodeParent) {
		if (node == source) parent = nodeParent;
	    })) return -1;
	}
	if (!parent) return 0;
	publication.prepareEdit(*parent, *source, false);
	return publication.publish();
    }
    static int clearSources(BObolSceneController &owner, SoGroup &root)
    {
	ChildPublication publication(owner);
	std::vector<SoGroup *> pending{&root};
	std::unordered_set<SoGroup *> visited;
	auto removable = [](SoNode *node) {
	    return node && node->isOfType(SoBRLDatabaseSource::getClassTypeId()) &&
		!static_cast<SoBRLDatabaseSource *>(node)->auxiliarySource.getValue();
	};
	while (!pending.empty()) {
	    auto *parent = pending.back(); pending.pop_back();
	    if (!visited.insert(parent).second) continue;
	    bool changes = false;
	    for (int i = 0; i < parent->getNumChildren(); ++i) {
		auto *child = parent->getChild(i);
		if (!child) continue;
		if (child->isOfType(SoBRLDatabaseSource::getClassTypeId())) changes = changes || removable(child);
		else if (child->isOfType(SoGroup::getClassTypeId())) pending.push_back(static_cast<SoGroup *>(child));
	    }
	    if (!changes) continue;
	    auto &children = publication.hierarchy.nextChildren(parent);
	    children.erase(std::remove_if(children.begin(), children.end(), [&](SoNode *child) {
		if (!removable(child)) return false;
		publication.retainedChildren.emplace_back(child);
		return true;
	    }), children.end());
	}
	const size_t removed = publication.retainedChildren.size();
	if (!removed) return 0;
	if (removed > size_t(std::numeric_limits<int>::max())) return -1;
	publication.prepare(root, false);
	return publication.publish() < 0 ? -1 : int(removed);
    }
    int publish()
    {
	if (!this->valid) return -1;
	this->commitPrepared();
	std::exception_ptr failure;
	this->notify(failure);
	if (failure) std::rethrow_exception(failure);
	return 1;
    }
    void commitPrepared() noexcept { this->commit(true); }
    void notify(std::exception_ptr &failure) { this->hierarchy.notify(failure); }
private:
    void retainChild(SoNode *node)
    {
	if (node && std::none_of(this->retainedChildren.begin(), this->retainedChildren.end(),
	    [node](const auto &current) { return current.get() == node; }))
	    this->retainedChildren.emplace_back(node);
    }
    void commit(bool children) noexcept
    {
	auto &state = *this->scene.d;
	if (children) this->hierarchy.commit();
	else this->hierarchy.commitEffects();
	for (auto it = this->pathValues.begin(); it != this->pathValues.end();) {
	    auto next = it++;
	    auto previous = state.indexes.databaseSourcePathInstancesIndex.find(next->first);
	    if (next->second.empty()) {
		if (previous != state.indexes.databaseSourcePathInstancesIndex.end()) state.indexes.databaseSourcePathInstancesIndex.erase(previous);
	    } else if (previous != state.indexes.databaseSourcePathInstancesIndex.end()) previous->second.swap(next->second);
	    else state.indexes.databaseSourcePathInstancesIndex.insert(this->pathValues.extract(next));
	}
	this->groups.commit(); this->paths.commit(); this->instances.commit(); this->parents.commit();
	for (auto *source : this->retired) {
	    state.indexes.databaseSourceOrderIndex.erase(source);
	    state.indexes.databaseSourceRoutingIndex.erase(source->getCompactSourceRoutingId());
	}
	auto &order = state.indexes.databaseSourceOrder;
	if (!this->retired.empty()) {
	    order.erase(std::remove_if(order.begin(), order.end(), [this](SoBRLDatabaseSource *source) {
		return this->affected.count(source) && !this->reachable.count(source);
	    }), order.end());
	    for (size_t i = 0; i < order.size(); ++i) state.indexes.databaseSourceOrderIndex.find(order[i])->second = i;
	}
	for (auto *source : this->added) {
	    auto index = this->newOrder.extract(source);
	    index.mapped() = order.size();
	    order.push_back(source);
	    state.indexes.databaseSourceOrderIndex.insert(std::move(index));
	    state.indexes.databaseSourceRoutingIndex.insert(this->newRouting.extract(source->getCompactSourceRoutingId()));
	}
	if (this->effect == Effect::Structural ||
	    this->hierarchy.changesSourceTopology())
	    this->scene.advanceStructuralRevision(children ? TRUE : FALSE);
	else
	    this->scene.advanceFrameRevision();
    }
    explicit ChildPublication(BObolSceneController &owner) :
	scene(owner), hierarchy(owner),
	groups(owner.d->indexes.groupPathIndex), paths(owner.d->indexes.databaseSourcePathIndex),
	instances(owner.d->indexes.databaseSourceInstanceIndex), parents(owner.d->indexes.databaseSourceInstanceParentIndex)
    {}
    void prepareEdit(SoGroup &parent, SoNode &child, bool append)
    {
	this->retainedChildren.emplace_back(&child);
	if (append && child.isOfType(SoGroup::getClassTypeId()) &&
	    this->hierarchy.reaches(static_cast<SoGroup *>(&child), &parent)) return;
	if (append) this->hierarchy.nextChildren(&parent).push_back(&child);
	else this->hierarchy.removeChild(&parent, scene_group_find_child_index(&parent, &child));
	this->prepare(parent, append);
    }
    void prepare(SoGroup &parent, bool append, bool prepareChildren = true)
    {
	this->hierarchy.prepare(prepareChildren,
	    this->effect == Effect::Structural ? PeerEffects::Revision::Structural :
		PeerEffects::Revision::Frame);
	auto &state = *this->scene.d;
	bool needsSceneWalk = !append;
	auto collect = [&](SoNode *node, SoGroup *) {
	    if (node->isOfType(SoBRLSceneGroup::getClassTypeId())) {
		const auto key = normalized_index_key(static_cast<SoBRLSceneGroup *>(node)->groupPath.getValue().getString());
		this->groups.set(key, nullptr);
		needsSceneWalk = needsSceneWalk || state.indexes.groupPathIndex.count(key);
	    }
	    if (!node->isOfType(SoBRLDatabaseSource::getClassTypeId())) return;
	    auto *source = static_cast<SoBRLDatabaseSource *>(node);
	    if (!this->affected.insert(source).second) return;
	    this->sources.push_back(source);
	    const auto path = normalized_index_key(source->path.getValue().getString());
	    const auto key = normalized_index_key(database_source_effective_instance_key(source).getString());
	    this->paths.set(path, nullptr); this->instances.set(key, nullptr); this->parents.set(key, nullptr);
	    this->pathValues.emplace(path, std::vector<SoBRLDatabaseSource *>());
	    needsSceneWalk = needsSceneWalk || state.indexes.databaseSourcePathInstancesIndex.count(path) ||
		state.indexes.databaseSourceInstanceIndex.count(key) || state.indexes.databaseSourceOrderIndex.count(source);
	};
	for (const auto &child : this->retainedChildren)
	    if (!this->walk(child.get(), &parent, collect)) return;

	// Only colliding keys and removals need a reachability walk. Ordinary
	// insertion prepares storage proportional to the incoming subtree.
	if (this->sources.empty() && this->groups.empty()) needsSceneWalk = false;
	std::unordered_set<SoBRLDatabaseSource *> listed;
	auto resolve = [&](SoNode *node, SoGroup *nodeParent) {
	    if (node->isOfType(SoBRLSceneGroup::getClassTypeId())) {
		const auto key = normalized_index_key(static_cast<SoBRLSceneGroup *>(node)->groupPath.getValue().getString());
		if (this->groups.contains(key)) this->groups.set(key, static_cast<SoGroup *>(node));
	    }
	    if (!node->isOfType(SoBRLDatabaseSource::getClassTypeId())) return;
	    auto *source = static_cast<SoBRLDatabaseSource *>(node);
	    if (this->affected.count(source)) this->reachable.insert(source);
	    const auto path = normalized_index_key(source->path.getValue().getString());
	    const auto key = normalized_index_key(database_source_effective_instance_key(source).getString());
	    auto values = this->pathValues.find(path);
	    if (values != this->pathValues.end()) {
		this->paths.set(path, source);
		if (listed.insert(source).second) values->second.push_back(source);
	    }
	    if (this->instances.contains(key)) {
		this->instances.set(key, source); this->parents.set(key, nodeParent);
	    }
	};
	if (needsSceneWalk) {
	    if (!this->walk(state.root, nullptr, resolve)) return;
	} else {
	    for (const auto &child : this->retainedChildren)
		if (!this->walk(child.get(), &parent, resolve)) return;
	}
	for (auto *source : this->sources) {
	    if (!this->reachable.count(source)) this->retired.push_back(source);
	    else if (!state.indexes.databaseSourceOrderIndex.count(source)) {
		this->added.push_back(source);
		this->newOrder.emplace(source, 0);
		this->newRouting.emplace(source->getCompactSourceRoutingId(), source);
	    }
	}
	if (!this->added.empty()) {
	    state.indexes.databaseSourceOrder.reserve(state.indexes.databaseSourceOrder.size() + this->added.size());
	    state.indexes.databaseSourceOrderIndex.reserve(state.indexes.databaseSourceOrderIndex.size() + this->added.size());
	    state.indexes.databaseSourceRoutingIndex.reserve(state.indexes.databaseSourceRoutingIndex.size() + this->added.size());
	}
	size_t newPaths = 0;
	for (const auto &entry : this->pathValues)
	    if (!entry.second.empty() && !state.indexes.databaseSourcePathInstancesIndex.count(entry.first)) ++newPaths;
	if (newPaths) state.indexes.databaseSourcePathInstancesIndex.reserve(state.indexes.databaseSourcePathInstancesIndex.size() + newPaths);
	this->groups.prepare(); this->paths.prepare(); this->instances.prepare(); this->parents.prepare();
	this->valid = true;
    }
    template <typename Visit>
    bool walk(SoNode *root, SoGroup *parent, Visit visit) const
    {
	return scene_walk(root, parent, visit, [this](SoGroup *group) { return this->hierarchy.preparedChildren(group); });
    }
    BObolSceneController &scene;
    std::vector<SbModernUtils::SoNodeRef> retainedChildren;
    HierarchyPublication hierarchy;
    PreparedSceneIndex<SoGroup> groups;
    PreparedSceneIndex<SoBRLDatabaseSource> paths, instances;
    PreparedSceneIndex<SoGroup> parents;
    decltype(SceneIndexes::databaseSourcePathInstancesIndex) pathValues;
    decltype(SceneIndexes::databaseSourceOrderIndex) newOrder;
    decltype(SceneIndexes::databaseSourceRoutingIndex) newRouting;
    std::unordered_set<SoBRLDatabaseSource *> affected, reachable;
    std::vector<SoBRLDatabaseSource *> sources, added, retired;
    bool valid = false;
    Effect effect = Effect::Structural;
};


#endif /* BOBOL_SCENE_CONTROLLER_PRIVATE_H */

// Local Variables:
// tab-width: 8
// mode: C++
// c-basic-offset: 4
// indent-tabs-mode: t
// c-file-style: "stroustrup"
// End:
// ex: shiftwidth=4 tabstop=8
