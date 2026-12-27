/*                    F A C E P L A T E . C P P
 * BRL-CAD
 *
 * Copyright (c) 2026 United States Government as represented by
 * the U.S. Army Research Laboratory.
 *
 * This library is free software; you can redistribute it and/or modify it
 * under the terms of the GNU Lesser General Public License version 2.1.
 */
/** @file faceplate.cpp */

#include "common.h"
#include "./faceplate.h"

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include <Inventor/tools/SbModernUtils.h>

#include "bu/units.h"
#include "bu/vls.h"
#include "bvs/context.h"
#include "bvs/view.h"
#include "BObol/BADC.h"
#include "BObol/BGrid.h"
#include "BObol/BViewController.h"
#include "BObol/BViewStore.h"

namespace {

constexpr int default_font_size = 20;

SbColor
color(const int rgb[3])
{
    constexpr float channel_max = 255.0f;
    return SbColor(rgb[0] / channel_max, rgb[1] / channel_max, rgb[2] / channel_max);
}

// Each entry either replaces a local feature or removes its previous
// representation. Submit the batch together so a change of axes style,
// for example, cannot leave parts of both styles on screen.
class Faceplate {
    using Entry = BObolFeaturePublication;
    bvs_context *context;
    const bvs_view &view;
    std::vector<Entry> entries;
    std::vector<SbModernUtils::SoNodeRef> nodes;

    Entry &entry(const std::string &name, BObolFeatureKind kind)
    {
	entries.emplace_back();
	auto &item = entries.back();
	item.name = name.c_str();
	item.kind = kind;
	item.action = BObolFeaturePublicationAction::Remove;
	item.scope = BObolFeatureScope::Local;
	item.owner.ownerToken = context;
	item.owner.ownerRole = "view";
	item.overlay.isOverlay = TRUE;
	item.overlay.ownerToken = context;
	item.overlay.role = BObolOverlayRole::Screen;
	item.overlay.overlayClass = BObolOverlayClass::Faceplate;
	item.overlay.lifecycle = BObolOverlayLifecycle::PerView;
	item.overlay.order = BObolOverlayOrder::Screen;
	item.overlay.sourcePath = "_faceplate";
	item.style.hasVisible = TRUE;
	item.style.visible = TRUE;
	item.style.hasSelectable = TRUE;
	item.style.selectable = FALSE;
	return item;
    }

    Entry &hud(const std::string &name, BObolFeatureKind kind, const int rgb[3], int width = 1)
    {
	auto &item = entry(name, kind);
	item.style.hud = TRUE;
	item.style.hasColor = TRUE;
	item.style.color = color(rgb);
	item.style.hasLineWidth = TRUE;
	item.style.lineWidth = std::max(1, width);
	return item;
    }

    // Lines and labels use the same bottom-left pixel origin in the HUD.
    SbVec3f pixel(double x, double y) const
    {
	return SbVec3f((x + 1.0) * 0.5 * view.width, (y + 1.0) * 0.5 * view.height, 0.0f);
    }

    void line(Entry &item, double x0, double y0, double x1, double y1) const
    {
	item.action = BObolFeaturePublicationAction::Replace;
	item.points.push_back(pixel(x0, y0));
	item.commands.push_back(static_cast<int32_t>(BObolLineCommand::Move));
	item.points.push_back(pixel(x1, y1));
	item.commands.push_back(static_cast<int32_t>(BObolLineCommand::Draw));
    }

    void label(Entry &item, const char *text, double x, double y, int font_size,
	    const int rgb[3]) const
    {
	item.action = BObolFeaturePublicationAction::Replace;
	item.labels.emplace_back();
	auto &l = item.labels.back();
	l.text = text;
	l.point = pixel(x, y);
	l.hasColor = TRUE;
	l.color = color(rgb);
	l.fontSize = font_size > 0 ? font_size : default_font_size;
    }

    void indicators();
    void parameters();
    void axes(const bvs_axes_state &state, bool model);
    void instruments();

public:
    explicit Faceplate(bvs_context *ctx) : context(ctx), view(*bvs_context_view_const(ctx)) {}

    bool publish(BObolViewController &controller)
    {
	indicators();
	parameters();
	axes(view.view_axes, false);
	axes(view.model_axes, true);
	instruments();
	return controller.features().applyPublication(entries);
    }
};

void
Faceplate::indicators()
{
    const auto &dot = view.center_dot;
    auto &center = hud("_faceplate/center_dot", BObolFeatureKind::Lines, dot.gos_line_color);
    if (dot.gos_draw) {
	constexpr double half_length = 0.01;
	line(center, -half_length, 0, half_length, 0);
	line(center, 0, -half_length, 0, half_length);
    }

    const auto &r = view.interactive_rect;
    auto &rect = hud("_faceplate/interactive_rect", BObolFeatureKind::Lines, r.color, r.line_width);
    if (r.draw && (!ZERO(r.width) || !ZERO(r.height))) {
	rect.style.lineStyle = r.line_style;
	const double aspect = (double)view.width / view.height;
	const double right = r.x + r.width;
	const double bottom = r.y * aspect;
	const double top = (r.y + r.height) * aspect;
	line(rect, r.x, bottom, r.x, top);
	line(rect, r.x, top, right, top);
	line(rect, right, top, right, bottom);
	line(rect, right, bottom, r.x, bottom);
    }

    const auto &s = view.scale_overlay;
    const auto *rgb = s.gos_line_color;
    auto &bar = hud("_faceplate/scale", BObolFeatureKind::Lines, rgb);
    constexpr double half_span = 0.5;
    constexpr double baseline = -0.8;
    constexpr double cap = 0.01;
    if (s.gos_draw) {
	line(bar, -half_span, baseline, half_span, baseline);
	for (double x : {-half_span, half_span})
	    line(bar, x, baseline - cap, x, baseline + cap);
    }
    auto &labels = hud("_faceplate/scale_labels", BObolFeatureKind::HudLabel, rgb);
    if (s.gos_draw) {
	const char *unit = bu_units_string(view.local2base);
	struct bu_vls text = BU_VLS_INIT_ZERO;
	bu_vls_printf(&text, "%g%s", view.size * half_span * view.base2local, unit ? unit : "");
	constexpr double y = baseline + 2 * cap;
	label(labels, "0", -half_span, y, s.gos_font_size, rgb);
	label(labels, bu_vls_cstr(&text), half_span, y, s.gos_font_size, rgb);
	bu_vls_free(&text);
    }
}

void
Faceplate::parameters()
{
    const auto &params = view.params;
    auto &labels = hud("_faceplate/params", BObolFeatureKind::HudLabel, params.color);
    if (!params.draw)
	return;

    std::vector<std::string> parts;
    point_t center;
    MAT_DELTAS_GET_NEG(center, view.center);
    VSCALE(center, center, view.base2local);
    const char *ustr = bu_units_string(view.local2base);
    if (!ustr)
	ustr = "";
    struct bu_vls text = BU_VLS_INIT_ZERO;
    if (params.draw_size) {
	bu_vls_sprintf(&text, "size[%s]: %.2f", ustr,
		      view.size * view.base2local);
	parts.emplace_back(bu_vls_cstr(&text));
    }
    if (params.draw_center) {
	bu_vls_sprintf(&text, "center[%s]: (%.2f, %.2f, %.2f)",
		      ustr, V3ARGS(center));
	parts.emplace_back(bu_vls_cstr(&text));
    }
    if (params.draw_az) {
	bu_vls_sprintf(&text, "az:%.2f", view.aet[0]);
	parts.emplace_back(bu_vls_cstr(&text));
    }
    if (params.draw_el) {
	bu_vls_sprintf(&text, "el:%.2f", view.aet[1]);
	parts.emplace_back(bu_vls_cstr(&text));
    }
    if (params.draw_tw) {
	bu_vls_sprintf(&text, "tw:%.2f", view.aet[2]);
	parts.emplace_back(bu_vls_cstr(&text));
    }

    const uint64_t frametime = view.frametime;
    if (params.draw_fps && frametime > 0) {
	bu_vls_sprintf(&text, "FPS:%.1f",
		1000000000.0 / (fastf_t)frametime);
	parts.emplace_back(bu_vls_cstr(&text));
    }
    bu_vls_free(&text);

    // Wrap between fields. Shrink a long field only when it would
    // otherwise be clipped in a narrow quadrant.
    constexpr int margin = 8;
    constexpr int leading = 4;
    constexpr int min_font = 6;
    constexpr double glyph_width = 0.58;
    const int font = params.font_size > 0 ? params.font_size : default_font_size;
    const int available = std::max(1, view.width - 2 * margin);
    const size_t columns = available / (glyph_width * font);
    double y = -0.90;
    auto append = [&](const std::string &row) {
	const int fit = available / (glyph_width * row.size());
	int size = std::max(min_font, std::min(font, fit));
	label(labels, row.c_str(), -1.0 + 2.0 * margin / view.width, y, size, params.color);
	y += 2.0 * (size + leading) / view.height;
    };
    std::string row;
    for (const auto &field : parts) {
	if (!row.empty() && row.size() + 1 + field.size() > columns) {
	    append(row);
	    row.clear();
	}
	if (!row.empty())
	    row += " ";
	row += field;
    }
    if (!row.empty())
	append(row);
}

void
Faceplate::instruments()
{
    auto &grid = entry("_faceplate/grid", BObolFeatureKind::CustomNode);
    if (view.grid.draw || view.grid.snap) {
	auto *node = new SoBRLGrid;
	nodes.emplace_back(node);
	node->overlayId = grid.name;
	if (bobol_grid_configure_from_view_context(node, &view.grid, context) &&
		(!view.grid.draw || node->getTotalSegmentCount() > 0)) {
	    grid.action = BObolFeaturePublicationAction::Replace;
	    grid.customNode = node;
	}
    }

    auto &adc = hud("_faceplate/adc", BObolFeatureKind::CustomNode,
	    view.adc.line_color, view.adc.line_width);
    if (view.adc.draw) {
	auto *node = new SoBRLADC;
	nodes.emplace_back(node);
	node->overlayId = adc.name;
	if (bobol_adc_configure_from_view(node, &view.adc)) {
	    adc.action = BObolFeaturePublicationAction::Replace;
	    adc.customNode = node;
	}
    }
}

void
Faceplate::axes(const bvs_axes_state &state, bool model)
{
    const std::string prefix = model ? "_faceplate/model_axes/" : "_faceplate/view_axes/";
    const double aspect = (double)view.width / view.height;
    point_t origin;
    if (model) {
	point_t base;
	VSCALE(base, state.axes_pos, view.local2base);
	MAT4X3PNT(origin, view.model2view, base);
    } else {
	VMOVE(origin, state.axes_pos);
	origin[Y] /= aspect;
    }

    // The three columns of the camera rotation project the model axes.
    const auto *horizontal = &view.rotation[0];
    const auto *vertical = &view.rotation[4];
    const double radius = state.axes_size * 0.5;
    const bool draw = state.draw && std::isfinite(radius) && radius > 0;
    static const char * const names[] = {"lines/x", "lines/y", "lines/z"};
    static const int colors[][3] = {{255, 0, 0}, {0, 255, 0}, {0, 0, 255}};
    for (int i = X; i <= Z; ++i) {
	auto &axis = hud(prefix + names[i], BObolFeatureKind::Lines,
		state.triple_color ? colors[i] : state.axes_color, state.line_width);
	if (draw) {
	    const double start = state.pos_only ? 0 : -radius;
	    line(axis, origin[X] + start * horizontal[i], (origin[Y] + start * vertical[i]) * aspect,
		    origin[X] + radius * horizontal[i], (origin[Y] + radius * vertical[i]) * aspect);
	}
    }
    auto &labels = hud(prefix + "labels", BObolFeatureKind::HudLabel, state.label_color);
    if (draw && state.label_flag) {
	static const char * const letters[] = {"X", "Y", "Z"};
	constexpr double label_gap = 1.0 / 128.0;
	for (int i = X; i <= Z; ++i)
	    label(labels, letters[i], origin[X] + radius * horizontal[i] + label_gap,
		    (origin[Y] + radius * vertical[i] + label_gap) * aspect, default_font_size,
		    state.triple_color ? colors[i] : state.label_color);
    }

    // Generate major and minor ticks independently. Never iterate over
    // subpixel intervals, even if the user disables the spacing threshold.
    const int period = state.ticks_per_major;
    for (bool major : {false, true}) {
	auto &ticks = hud(prefix + (major ? "major_ticks" : "ticks"), BObolFeatureKind::Lines,
		major ? state.tick_major_color : state.tick_color, state.line_width);
	if (!draw || !state.tick_enabled || (major && period <= 0) || view.size <= SMALL_FASTF)
	    continue;
	const double step = 2.0 * state.tick_interval * (major ? period : 1) / view.size;
	const double spacing = step * view.width * 0.5;
	if (!std::isfinite(spacing) || spacing < std::max(1, state.tick_threshold) ||
		radius / step > view.width)
	    continue;
	const double length = 2.0 * (major ? state.tick_major_length : state.tick_length) / view.width;
	const int count = static_cast<int>(radius / step);
	for (int n = state.pos_only ? 1 : -count; n <= count; ++n) {
	    if (!n || (!major && period > 0 && n % period == 0))
		continue;
	    for (int i = X; i <= Z; ++i) {
		const double x = origin[X] + n * step * horizontal[i];
		const double y = origin[Y] + n * step * vertical[i];
		for (int j = X; j <= Z; ++j) {
		    if (i == j)
			continue;
		    const double dx = length * horizontal[j];
		    const double dy = length * vertical[j];
		    line(ticks, x - dx, (y - dy) * aspect, x + dx, (y + dy) * aspect);
		}
	    }
	}
    }
}

} // namespace

bool
ged_obol_publish_faceplate(BObolViewController &controller, bvs_context *context)
{
    return Faceplate(context).publish(controller);
}
