/*                  D A T A B A S E _ T E X T U R E . C P P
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
 * You should have received a copy of the GNU Lesser General Public License
 * along with this file; see the file named COPYING for more information.
 */

#include "common.h"

#include "database_source_private.h"
#include "bu/opt.h"
#include "bu/str.h"
#include "raytrace.h"
#include "rt/nongeom.h"
#include <Obol/cad/CadSceneRecords.h>

static bool
texture_options(const std::string &shader, std::string &object, int &width, int &height)
{
    object.clear();
    int argc = 0;
    const char **argv = NULL;
    if (bu_argv_from_tcl_list(shader.c_str(), &argc, &argv))
	return false;
    std::string options;
    if (argc == 2 && BU_STR_EQUAL(argv[0], "texture"))
	options = argv[1];
    bu_free(argv, "shader words");
    if (options.empty() || bu_argv_from_tcl_list(options.c_str(), &argc, &argv))
	return false;

    const int default_width = 512;
    width = default_width;
    height = -1;
    bool valid = argc % 2 == 0;
    for (int i = 0; valid && i < argc; i += 2) {
	const char *key = argv[i];
	const char *value = argv[i + 1];
	if (BU_STR_EQUAL(key, "obj") || BU_STR_EQUAL(key, "object"))
	    object = value;
	else if (BU_STR_EQUAL(key, "w"))
	    valid = bu_opt_int(NULL, 1, &value, &width) == 1 && width > 0;
	else if (BU_STR_EQUAL(key, "n") || BU_STR_EQUAL(key, "l"))
	    valid = bu_opt_int(NULL, 1, &value, &height) == 1 && height > 0;
	else
	    valid = false;
    }
    bu_free(argv, "texture options");
    if (!valid || object.empty())
	return false;
    if (height < 0)
	height = width;
    return true;
}

std::string
bobol_database_texture_object(const char *shader)
{
    std::string object;
    int width, height;
    if (!shader || !texture_options(shader, object, width, height))
	object.clear();
    return object;
}

static std::shared_ptr<const Obol::TextureImage>
load_texture(struct db_i *dbip, const std::string &shader, std::string &object)
{
    int width, height;
    if (!dbip || !texture_options(shader, object, width, height))
	return {};
    const size_t channels = 3;
    if (static_cast<size_t>(width) > SIZE_MAX / static_cast<size_t>(height) / channels)
	return {};
    const size_t bytes = static_cast<size_t>(width) * static_cast<size_t>(height) * channels;
    struct directory *dp = db_lookup(dbip, object.c_str(), LOOKUP_QUIET);
    if (!dp || dp->d_major_type != DB5_MAJORTYPE_BINARY_UNIF ||
	dp->d_minor_type != DB5_MINORTYPE_BINU_8BITINT_U)
	return {};
    struct rt_db_internal intern;
    RT_DB_INTERNAL_INIT(&intern);
    if (rt_db_get_internal(&intern, dp, dbip, NULL) < 0)
	return {};
    const auto *bin = static_cast<const struct rt_binunif_internal *>(intern.idb_ptr);
    std::shared_ptr<Obol::TextureImage> image;
    if (bin->count == bytes && bin->u.uint8) {
	image = std::make_shared<Obol::TextureImage>();
	image->width = static_cast<uint32_t>(width);
	image->height = static_cast<uint32_t>(height);
	image->pixels.assign(bin->u.uint8, bin->u.uint8 + bytes);
    }
    rt_db_free_internal(&intern);
    return image;
}

std::shared_ptr<const Obol::TextureImage>
SoBRLDatabaseSource::textureImage(const SbString &shader) const
{
    if (this->d->textureDatabase != this->getDatabase()) {
	this->d->textures.clear();
	this->d->textureDatabase = this->getDatabase();
    }
    const char *raw = shader.getString();
    if (!this->getDatabase() || !raw || !raw[0] || !strstr(raw, "texture"))
	return {};
    const std::string key(raw);
    const auto revision = this->materialRevision.getValue();
    auto found = this->d->textures.find(key);
    if (found != this->d->textures.end() && found->second.revision == revision) {
	if (auto image = found->second.image.lock())
	    return image;
	if (!found->second.available)
	    return {};
    }
    auto &entry = this->d->textures[key];
    auto image = load_texture(this->getDatabase(), key, entry.object);
    const auto previous = entry.image.lock();
    if (previous && image && previous->width == image->width &&
	previous->height == image->height && previous->pixels == image->pixels)
	image = previous;
    entry.image = image;
    entry.available = bool(image);
    entry.revision = revision;
    return image;
}

bool
SoBRLDatabaseSource::usesTextureObject(const char *name) const
{
    if (!name || !name[0])
	return false;
    for (const auto &entry : this->d->textures)
	if (entry.second.revision == this->materialRevision.getValue() &&
	    entry.second.object == name)
	    return true;
    return false;
}
