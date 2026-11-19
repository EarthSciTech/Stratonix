// Scale bars for figures: segmented (alternating dark and light) bars with labelled ends, in a
// corner of a panel (horizontal, or horizontal and vertical joined at the origin) or along any
// page direction (3D views, where a bar parallel to a model axis is a true scale in an
// orthographic view).
#include <algorithm>
#include <cmath>

#include "stratonix/core/util.hpp"
#include "stratonix/figures/figures.hpp"

namespace stratonix::fig {

namespace {
const Color kBarInk = rgb(30, 30, 30), kBarLight = rgb(255, 255, 255);
const double kBarWidth = 3.2;  // thickness of a bar (pt)

/// Segments of a bar of length L (m): 4 for 1 and 2 x 10^k, 5 otherwise (2.5 and 5 x 10^k).
int segments_for(double length) {
  double mag = std::pow(10.0, std::floor(std::log10(length)));
  double m = length / mag;
  return (std::fabs(m - 1) < 1e-9 || std::fabs(m - 2) < 1e-9) ? 4 : 5;
}
std::string number(double v, bool km) { return fmt_shortest(km ? v / 1000.0 : v); }
}  // namespace

double nice_scale_length(double max_m) {
  if (!(max_m > 0) || !std::isfinite(max_m)) return 0;
  double mag = std::pow(10.0, std::floor(std::log10(max_m)));
  double best = mag;
  for (double m : {1.0, 2.0, 2.5, 5.0, 10.0})
    if (m * mag <= max_m * (1 + 1e-9)) best = m * mag;
  return best;
}

std::string scale_label(double length_m) {
  bool km = length_m >= 1000;
  return number(length_m, km) + (km ? " km" : " m");
}

void draw_scale_bar_along(Figure& f, Pt origin, Pt dir, Pt outward, double pt_per_m, double length_m, double font, bool label_all,
                          bool label_zero) {
  double n = std::hypot(dir.x, dir.y);
  if (!(n > 0) || !(pt_per_m > 0) || !(length_m > 0)) return;
  dir = {dir.x / n, dir.y / n};
  double on = std::hypot(outward.x, outward.y);
  outward = on > 0 ? Pt{outward.x / on, outward.y / on} : Pt{-dir.y, dir.x};
  const int ns = segments_for(length_m);
  const double seg = length_m * pt_per_m / ns;
  const bool km = length_m >= 1000;
  const std::string family = f.font_family();
  for (int k = 0; k < ns; ++k) {
    Pt a{origin.x + dir.x * seg * k, origin.y + dir.y * seg * k};
    Pt b{origin.x + dir.x * seg * (k + 1), origin.y + dir.y * seg * (k + 1)};
    Pt c{b.x + outward.x * kBarWidth, b.y + outward.y * kBarWidth};
    Pt d{a.x + outward.x * kBarWidth, a.y + outward.y * kBarWidth};
    f.path({a, b, c, d}, true, k % 2 == 0 ? kBarInk : kBarLight, kBarInk, 0.5);
  }
  // Labels outside the bar, centred on the tick positions; a label that would touch the previous one is left out.
  double last_at = -1e300, last_half = 0;
  auto extent = [&](const std::string& t) {
    return std::fabs(dir.x) * text_width(t, font, false, family) + std::fabs(dir.y) * 0.72 * font;
  };
  auto label = [&](int k, const std::string& t) {
    double at = seg * k, half = 0.5 * extent(t);
    if (at - half < last_at + last_half + 2.0) return;
    last_at = at;
    last_half = half;
    Pt p{origin.x + dir.x * seg * k + outward.x * (kBarWidth + 2.5), origin.y + dir.y * seg * k + outward.y * (kBarWidth + 2.5)};
    double w = text_width(t, font, false, family), h = 0.72 * font;
    // place the text box so that its nearest point to the bar sits at p
    double cx = p.x + outward.x * 0.5 * w, cy = p.y + outward.y * 0.5 * h;
    f.text({cx, cy + 0.36 * font}, t, font, Anchor::Middle, false, kBarInk);
  };
  auto text_for = [&](int k) {
    std::string t = number(length_m * k / ns, km);
    if (k == ns) t += km ? " km" : " m";
    return t;
  };
  // the end (with the unit) always; then the others from 0 upwards where they fit before it
  const double end_half = 0.5 * extent(text_for(ns));
  for (int k = 0; k < ns; ++k) {
    bool mid = ns == 4 && k == 2;
    if (!(k == 0 || mid || label_all) || (k == 0 && !label_zero)) continue;
    std::string t = text_for(k);
    if (seg * k + 0.5 * extent(t) + 2.0 > seg * ns - end_half) continue;
    label(k, t);
  }
  last_at = -1e300;
  label(ns, text_for(ns));
}

void draw_scale_bars(Figure& f, double x0, double y0, double x1, double y1, const std::string& corner, const ScaleBarSpec& s) {
  if (corner == "none" || !(s.h_pt_per_m > 0)) return;
  const std::string family = f.font_family();
  const double pad = 4.0, inset = 6.0, font = s.font;
  double lh = nice_scale_length(s.max_h_pt / s.h_pt_per_m);
  double lv = s.v_pt_per_m > 0 ? nice_scale_length(s.max_v_pt / s.v_pt_per_m) : 0;
  if (!(lh > 0)) return;
  const double hpt = lh * s.h_pt_per_m, vpt = lv * s.v_pt_per_m;
  const bool kmh = lh >= 1000, kmv = lv >= 1000;
  // Widths of the labels that stick out: the vertical end label on the left, the horizontal end label on the right.
  std::string vend = lv > 0 ? number(lv, kmv) + (kmv ? " km" : " m") : std::string();
  std::string hend = number(lh, kmh) + (kmh ? " km" : " m");
  double left_w = lv > 0 ? std::max(text_width(vend, font, false, family), text_width("0", font, false, family)) + 2.5 : 0;
  double right_w = 0.5 * text_width(hend, font, false, family);
  double note_w = s.note.empty() ? 0 : text_width(s.note, font, false, family);
  double box_w = pad + left_w + (lv > 0 ? kBarWidth : 0) + hpt + right_w + pad;
  box_w = std::max(box_w, pad + note_w + pad);
  double box_h = pad + (lv > 0 ? vpt : 0) + kBarWidth + 2.5 + 0.9 * font + (s.note.empty() ? 0 : 1.15 * font) + pad;
  if (lv > 0) box_h = std::max(box_h, pad + 0.9 * font + 2 + kBarWidth + 2.5 + 0.9 * font + pad);
  const bool right = corner.find("right") != std::string::npos, top = corner.find("top") != std::string::npos;
  double bx = right ? x1 - inset - box_w : x0 + inset;
  double by = top ? y0 + inset : y1 - inset - box_h;
  if (s.backdrop) f.rect(bx, by, box_w, box_h, Color{255, 255, 255, 215}, rgb(150, 150, 150), 0.4);
  // Origin: the corner shared by the two bars (top-left corner of the horizontal bar).
  double ox = bx + pad + left_w + (lv > 0 ? kBarWidth : 0);
  double oy = by + pad + (lv > 0 ? vpt : 0);
  if (lv > 0) oy = std::max(oy, by + pad + 0.9 * font);
  // horizontal: drawn downwards from its top edge, labels below
  draw_scale_bar_along(f, {ox, oy}, {1, 0}, {0, 1}, s.h_pt_per_m, lh, font, false);
  if (lv > 0) {
    // vertical: from the origin upwards, on the left of the origin, labels on the left; "0" is shared
    const int ns = segments_for(lv);
    const double seg = vpt / ns;
    for (int k = 0; k < ns; ++k) {
      double ya = oy - seg * k, yb = oy - seg * (k + 1);
      f.path({{ox - kBarWidth, ya}, {ox, ya}, {ox, yb}, {ox - kBarWidth, yb}}, true, k % 2 == 0 ? kBarInk : kBarLight, kBarInk, 0.5);
    }
    f.text({ox - kBarWidth - 2.5, oy - vpt + 0.36 * font}, vend, font, Anchor::End, false, kBarInk);
    if (ns == 4) f.text({ox - kBarWidth - 2.5, oy - 0.5 * vpt + 0.36 * font}, number(0.5 * lv, kmv), font, Anchor::End, false, kBarInk);
  }
  if (!s.note.empty()) f.text({bx + pad, by + box_h - pad - 0.15 * font}, s.note, font, Anchor::Start, false, rgb(70, 70, 70));
}

}  // namespace stratonix::fig
