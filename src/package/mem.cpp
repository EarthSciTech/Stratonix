// Release 2026.5 (STX-TN-18): the one-dimensional mechanical earth model in a build - logs of the
// well read as delivered (stage 4C readers), the methods of sections 2 to 9 in order, the fit of
// the tectonic strains, the mud-weight window, the checks' inputs, the panels, the files and the
// stress profile for stress.from_mem.
#include "stratonix/package/mem.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <sstream>

#include "stratonix/core/error.hpp"
#include "stratonix/core/units.hpp"
#include "stratonix/core/util.hpp"
#include "stratonix/engines/mem.hpp"
#include "stratonix/engines/stability.hpp"
#include "stratonix/engines/wells.hpp"
#include "stratonix/io/welldata.hpp"

namespace stratonix {

namespace {
using mem::kGravity;

std::string lower(std::string s) {
  for (auto& ch : s) ch = static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
  return s;
}
std::string strip(std::string s) {
  std::string o;
  for (char ch : s)
    if (ch != ' ' && ch != '_' && ch != '-') o += ch;
  return o;
}
[[noreturn]] void refuse(const std::string& path, const std::string& why) { throw Error(ErrorCode::Validation, why + " (rule F51)", path); }

/// Factor from a log's unit to SI for one kind of curve; NaN when the unit is not one the MEM reads.
double log_unit(const std::string& kind, const std::string& unit) {
  const std::string u = strip(lower(unit));
  if (kind == "density") {
    if (u == "g/cm3" || u == "g/cc" || u == "g/c3" || u == "gm/cc" || u == "gcm3") return 1000.0;
    if (u == "kg/m3" || u == "k/m3" || u == "kgm3") return 1.0;
  } else if (kind == "slowness") {
    if (u == "us/ft" || u == "us/f" || u == "usec/ft" || u == "µs/ft") return 1e-6 / 0.3048;
    if (u == "us/m" || u == "usec/m" || u == "µs/m") return 1e-6;
  } else if (kind == "resistivity") {
    if (u == "ohmm" || u == "ohm.m" || u == "ohm·m" || u == "ohmm2/m") return 1.0;
  } else if (kind == "gamma") {
    if (u == "gapi" || u == "api") return 1.0;
  } else if (kind == "caliper") {
    if (u == "in" || u == "inch" || u == "inches") return 0.0254;
    if (u == "mm") return 1e-3;
    if (u == "cm") return 1e-2;
    if (u == "m") return 1.0;
  }
  return kNaN;
}
double index_scale(const io::WellLogSet& s, const std::string& file) {
  std::string u = lower(s.index.unit);
  if (u == "f" || u == "feet") u = "ft";
  if (u == "meter" || u == "meters" || u == "metres") u = "m";
  const auto def = find_unit(u);
  if (!def || def->dim != Dimension::Length) refuse("mem.curves", file + ": the index unit '" + s.index.unit + "' is not a length unit");
  return def->to_si;
}
/// Linear interpolation of (x, y) at xi; NaN outside or across a NaN neighbour.
double interp(const std::vector<double>& x, const std::vector<double>& y, double xi) {
  if (x.empty() || !(xi >= x.front()) || !(xi <= x.back())) return kNaN;
  auto it = std::lower_bound(x.begin(), x.end(), xi);
  std::size_t i = static_cast<std::size_t>(it - x.begin());
  if (i < x.size() && x[i] == xi) return y[i];
  if (i == 0) return kNaN;
  const double t = (xi - x[i - 1]) / (x[i] - x[i - 1]);
  if (!std::isfinite(y[i - 1]) || !std::isfinite(y[i])) return kNaN;
  return y[i - 1] + t * (y[i] - y[i - 1]);
}
std::string mpa(double pa, int dec = 2) { return std::isfinite(pa) ? fmt_fixed(pa / 1e6, dec) : std::string("missing"); }
std::string sg(double rho, int dec = 3) { return std::isfinite(rho) ? fmt_fixed(rho / 1000.0, dec) : std::string(); }
std::string lab(const desc::Param& p) {
  if (!p.present) return "not given";
  std::string t = p.text.empty() ? fmt_shortest(p.values.empty() ? 0 : p.values[0]) : p.text;
  if (!p.unit.empty() && t.find(p.unit) == std::string::npos) t += " " + p.unit;
  return t;
}
std::string sci(double v) {
  char b[32];
  std::snprintf(b, sizeof b, "%.4e", v);
  return b;
}
std::string num(double v, int dec) { return std::isfinite(v) ? fmt_fixed(v, dec) : std::string(); }

/// The effective settings for one model unit.
struct UnitSet {
  const desc::MemMethodDesc *ucs = nullptr, *phi = nullptr, *t0 = nullptr, *sy = nullptr;
  const desc::Param *pf = nullptr, *biot = nullptr;
  const desc::MemWeakPlaneDesc* plane = nullptr;
  std::string name;
};
std::string method_text(const desc::MemMethodDesc& m) {
  std::string t = m.method;
  if (m.method == "mcnally") t += " (McNally 1987, sandstone)";
  else if (m.method == "horsrud") t += " (Horsrud 2001, shale)";
  else if (m.method == "militzer_stoll") t += " (Militzer and Stoll 1973, limestone and dolomite)";
  else if (m.method == "bradford") t += " (Bradford et al. 1998, sandstone)";
  else if (m.method == "lal") t += " (Lal 1999, shale)";
  else if (m.method == "eissa_kazi") t += " (Eissa and Kazi 1988)";
  if (m.value.present) t += ", value " + lab(m.value);
  if (m.a.present) t += ", a " + lab(m.a);
  if (m.b.present) t += ", b " + lab(m.b);
  return t;
}
}  // namespace

namespace {
/// The joint calibration of several wells: points collected from every well, then one fit.
struct Joint {
  enum Mode { Collect, Apply } mode = Collect;
  std::vector<mem::StrainPoint> pts;
  std::vector<std::string> names;
  double e_h = 0, e_H = 0;
  std::string text;  ///< the fit's lines of the report
};
mem::Criterion criterion_of(const std::string& c) {
  return c == "mogi_coulomb" ? mem::Criterion::MogiCoulomb : c == "modified_lade" ? mem::Criterion::ModifiedLade : mem::Criterion::MohrCoulomb;
}
std::string criterion_name(mem::Criterion c, bool cite) {
  if (c == mem::Criterion::MogiCoulomb) return cite ? "Mogi-Coulomb (Al-Ajmi and Zimmerman 2005)" : "Mogi-Coulomb";
  if (c == mem::Criterion::ModifiedLade) return cite ? "Modified Lade (Ewy 1999)" : "Modified Lade";
  return "Mohr-Coulomb";
}

MemBuild mem_well(const desc::Description& d, const Model& m, std::size_t wk, Joint* joint) {
  MemBuild out;
  const auto& M = d.mem;
  out.present = true;
  const auto& WD = M.wells[wk];
  const std::string& wname = WD.name;
  out.well = wname;
  const bool first_well = wk == 0;
  auto mine = [&](const std::string& w) { return w.empty() ? first_well : w == wname; };
  std::vector<desc::MemPointDesc> cal_pp, cal_shmin, cal_shmax;
  std::vector<desc::MemIntervalDesc> events, mud_weights;
  for (auto& x : M.cal_pp) if (mine(x.well)) cal_pp.push_back(x);
  for (auto& x : M.cal_shmin) if (mine(x.well)) cal_shmin.push_back(x);
  for (auto& x : M.cal_shmax) if (mine(x.well)) cal_shmax.push_back(x);
  for (auto& x : M.events) if (mine(x.well)) events.push_back(x);
  for (auto& x : M.mud_weights) if (mine(x.well)) mud_weights.push_back(x);
  const desc::Param& interval = WD.interval.present ? WD.interval : M.interval;
  const desc::Param& air_gap = WD.air_gap.present ? WD.air_gap : M.air_gap;
  const desc::WellDesc* W = nullptr;
  for (auto& w : d.wells)
    if (w.name == wname) W = &w;
  if (!W) refuse("mem.well", "unknown well '" + wname + "'");
  const WellPath path = make_well_path(*W, d);
  std::string rep = "Stratonix 1D mechanical earth model (release 2026.5, STX-TN-18)\n\nwell " + wname + "\n";

  // ---- logs: every curve the MEM uses, on the index of the density curve's file ----------------
  struct Read { io::WellLogSet set; std::vector<double> md; };
  std::vector<Read> files;
  for (auto& ld : W->logs) {
    const std::string ext = lower(ld.resolved.extension().string());
    std::vector<io::WellLogSet> sets;
    if (ext == ".dlis" || ext == ".dls") sets = io::read_dlis(ld.resolved);
    else sets.push_back(io::read_las(ld.resolved));
    for (auto& s : sets) {
      if (!ld.frame.empty() && s.source.find("frame " + ld.frame + ")") == std::string::npos) continue;
      const std::string kind = ld.index.empty() ? s.index_type : (ld.index == "tvd" ? "TVD" : "MD");
      if (kind != "MD" && kind != "TVD") refuse("wells.logs", ld.file + ": the index type is not stated; write index: md or index: tvd");
      const double sc = index_scale(s, ld.file);
      Read r{s, {}};
      for (double v : s.index.values) r.md.push_back(!std::isfinite(v) ? kNaN : kind == "MD" ? v * sc : path.md_at_elevation(path.datum_z() - v * sc));
      files.push_back(std::move(r));
    }
  }
  auto locate = [&](const std::string& mn) -> std::pair<const Read*, const io::LogCurve*> {
    for (auto& f : files)
      if (const auto* c = f.set.find(mn); c && c != &f.set.index) return {&f, c};
    return {nullptr, nullptr};
  };
  const auto located = locate(M.c_density);  // plain names: structured bindings are not captured by lambdas before C++20 in every compiler
  const Read* dfile = located.first;
  const io::LogCurve* dcurve = located.second;
  if (!dcurve) refuse("mem.curves.density", "no curve '" + M.c_density + "' in the logs of " + wname);
  // master index: the density file's samples, ascending MD, inside the interval
  std::vector<std::size_t> order;
  for (std::size_t i = 0; i < dfile->md.size(); ++i)
    if (std::isfinite(dfile->md[i])) order.push_back(i);
  std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return dfile->md[a] < dfile->md[b]; });
  const double top = interval.present ? interval.si(0) : -1e300, base = interval.present ? interval.si(1) : 1e300;
  struct Col { std::vector<double> x, y; };
  auto column = [&](const std::string& mn, const std::string& kind, const std::string& path_name) -> Col {
    Col c;
    if (mn.empty()) return c;
    const auto fc = locate(mn);
    const Read* f = fc.first;
    const io::LogCurve* cv = fc.second;
    if (!cv) refuse(path_name, "no curve '" + mn + "' in the logs of " + wname);
    const double k = log_unit(kind, cv->unit);
    if (!std::isfinite(k)) refuse(path_name, "curve '" + mn + "' has the unit '" + cv->unit + "', which the MEM does not read as " + kind);
    std::vector<std::pair<double, double>> v;
    for (std::size_t i = 0; i < f->md.size() && i < cv->values.size(); ++i)
      if (std::isfinite(f->md[i])) v.push_back({f->md[i], cv->values[i] * k});
    std::sort(v.begin(), v.end());
    for (auto& [x, y] : v) { c.x.push_back(x); c.y.push_back(y); }
    rep += "  " + path_name.substr(11) + ": " + mn + " [" + cv->unit + "] from " + f->set.source + "\n";
    return c;
  };
  rep += "\ncurves:\n";
  const Col cden = column(M.c_density, "density", "mem.curves.density");
  const Col cdtc = column(M.c_compressional, "slowness", "mem.curves.compressional");
  const Col cdts = column(M.c_shear, "slowness", "mem.curves.shear");
  const Col cres = column(M.c_resistivity, "resistivity", "mem.curves.resistivity");
  const Col cgr = column(M.c_gamma, "gamma", "mem.curves.gamma_ray");
  const Col ccal = column(M.c_caliper, "caliper", "mem.curves.caliper");

  // ---- samples on the path --------------------------------------------------------------------
  const auto& units = m.info().units;
  std::vector<UnitSet> uset(units.size());
  for (std::size_t k = 0; k < units.size(); ++k) {
    auto& u = uset[k];
    u.name = units[k].name;
    u.ucs = M.ucs.present() ? &M.ucs : nullptr;
    u.phi = M.friction_angle.present() ? &M.friction_angle : nullptr;
    u.t0 = M.tensile.present() ? &M.tensile : nullptr;
    u.sy = M.static_young.present() ? &M.static_young : nullptr;
    u.pf = M.poisson_factor.present ? &M.poisson_factor : nullptr;
    u.biot = M.biot.present ? &M.biot : nullptr;
  }
  for (auto& mu : M.units) {
    const int k = model_unit_of(d, m, mu.unit);
    if (k < 0) continue;
    auto& u = uset[static_cast<std::size_t>(k)];
    if (mu.ucs.present()) u.ucs = &mu.ucs;
    if (mu.friction_angle.present()) u.phi = &mu.friction_angle;
    if (mu.tensile.present()) u.t0 = &mu.tensile;
    if (mu.static_young.present()) u.sy = &mu.static_young;
    if (mu.poisson_factor.present) u.pf = &mu.poisson_factor;
    if (mu.biot.present) u.biot = &mu.biot;
    if (mu.weak_plane.present) u.plane = &mu.weak_plane;
  }
  auto& S = out.samples;
  for (std::size_t q : order) {
    const double md = dfile->md[q];
    if (md < top || md > base) continue;
    MemBuild::Sample s;
    s.md = md;
    const Vec3 p = path.at_md(md);
    s.tvd = path.datum_z() - p.z;
    s.depth = -p.z;
    {
      const double h = 1.0, a = std::max(0.0, md - h), b = std::min(path.total_depth_md(), md + h);
      const Vec3 pa = path.at_md(a), pb = path.at_md(b);
      const double dx = pb.x - pa.x, dy = pb.y - pa.y, dz = pb.z - pa.z, L = std::sqrt(dx * dx + dy * dy + dz * dz);
      s.inclination = L > 0 ? std::acos(std::clamp(-dz / L, -1.0, 1.0)) : 0.0;
      s.azimuth = std::atan2(dx, dy);
      if (s.azimuth < 0) s.azimuth += 2 * kPi;
    }
    s.unit = m.unit_at(p);
    s.rho = q < dcurve->values.size() ? dcurve->values[q] * log_unit("density", dcurve->unit) : kNaN;
    s.dtc = interp(cdtc.x, cdtc.y, md);
    s.dts = interp(cdts.x, cdts.y, md);
    s.res = interp(cres.x, cres.y, md);
    s.gr = interp(cgr.x, cgr.y, md);
    s.cal = interp(ccal.x, ccal.y, md);
    S.push_back(s);
  }
  if (S.size() < 2) refuse("mem.interval", "fewer than two density samples of " + wname + " in the MEM's interval");
  for (auto& s : S)
    if (s.unit >= 0 && static_cast<std::size_t>(s.unit) < uset.size()) {
      const auto& u = uset[static_cast<std::size_t>(s.unit)];
      std::string miss;
      if (!u.ucs) miss += " ucs";
      if (!u.phi) miss += " friction_angle";
      if (!u.t0) miss += " tensile";
      if (!u.sy) miss += " static_young";
      if (!u.pf) miss += " poisson_factor";
      if (!u.biot) miss += " biot";
      if (!miss.empty()) refuse("mem.units", "unit '" + u.name + "' along " + wname + " has no" + miss + " (neither in mem.units nor at the mem level)");
    }

  // ---- surface and datum ----------------------------------------------------------------------
  const double rw = M.water_density.si(), air = air_gap.si();
  const bool sea = M.water_depth.present;
  const double hw = sea ? M.water_depth.si() : 0.0;
  const double z_surface = air + hw;  // ground or seabed, TVD below the datum
  const double sv_surface = rw * kGravity * hw;
  const double z_w = sea ? air : air + (M.water_table.present ? M.water_table.si() : 0.0);
  rep += "\nsurface: " + std::string(sea ? "offshore, sea surface " : "on land, ground ") + fmt_fixed(air, 2) + " m TVD below the datum" +
         (sea ? ", water depth " + fmt_fixed(hw, 1) + " m" : "") + "; hydrostatic pressure from " + fmt_fixed(z_w, 2) + " m TVD (" +
         (sea ? "sea surface" : M.water_table.present ? "water table " + lab(M.water_table) + " below the ground" : "ground; no water table given, taken at the ground") +
         "), water density " + lab(M.water_density) + "\n";
  rep += "equivalent mud weights are referred to the well's datum (TVD below it)\n";

  // ---- density and overburden (section 2) -----------------------------------------------------
  const double ig = M.ignore_above.present ? M.ignore_above.si() : -1e300;
  std::vector<bool> valid(S.size());
  for (std::size_t i = 0; i < S.size(); ++i) valid[i] = std::isfinite(S[i].rho) && S[i].rho >= 1000 && S[i].rho <= 3300 && S[i].md >= ig && S[i].tvd >= z_surface;
  std::size_t first = S.size(), last = 0;
  for (std::size_t i = 0; i < S.size(); ++i)
    if (valid[i]) { first = std::min(first, i); last = i; }
  if (first == S.size()) refuse("mem.curves.density", "no valid density sample (1.0 to 3.3 g/cm3) in the MEM's interval");
  const double fill = M.fill_density.si();
  double len_fill = 0, len_interp = 0, len_gardner = 0, len_below = 0;
  for (std::size_t i = 0; i < S.size(); ++i) {
    auto& s = S[i];
    const double dz = i + 1 < S.size() ? S[i + 1].tvd - s.tvd : 0.0;
    if (valid[i]) { s.rho_from = 0; continue; }
    if (i < first) { s.rho = fill; s.rho_from = 1; len_fill += dz; continue; }
    if (i > last) { s.rho = S[last].rho; s.rho_from = 4; len_below += dz; continue; }
    if (M.gaps == "gardner" && std::isfinite(s.dtc) && s.dtc > 0) {
      s.rho = mem::gardner_density(1.0 / s.dtc);
      s.rho_from = 3;
      len_gardner += dz;
      continue;
    }
    std::size_t a = i, b = i;
    while (!valid[a]) --a;
    while (!valid[b]) ++b;
    const double t = (s.tvd - S[a].tvd) / std::max(1e-9, S[b].tvd - S[a].tvd);
    s.rho = S[a].rho + t * (S[b].rho - S[a].rho);
    s.rho_from = 2;
    len_interp += dz;
  }
  {
    std::vector<double> tvd, rho;
    for (auto& s : S) { tvd.push_back(s.tvd); rho.push_back(s.rho); }
    const auto sv = mem::overburden(tvd, rho, z_surface, sv_surface, fill);
    for (std::size_t i = 0; i < S.size(); ++i) S[i].sv = sv[i];
  }
  {
    const double fill_part = sv_surface + fill * kGravity * (S[first].tvd - z_surface);
    rep += "\noverburden (section 2): fill density " + lab(M.fill_density) + " from the surface to the first valid density sample at " +
           fmt_fixed(S[first].md, 1) + " m MD (" + fmt_fixed(S[first].tvd - z_surface, 1) + " m of column, " + mpa(fill_part) + " MPa)";
    if (M.ignore_above.present) rep += "; density above " + lab(M.ignore_above) + " MD treated as gaps (read through casing)";
    rep += "\n  gaps inside the log: " + M.gaps + "; " + fmt_fixed(len_interp, 1) + " m interpolated, " + fmt_fixed(len_gardner, 1) + " m by Gardner et al. (1974)";
    if (len_below > 0) rep += "; " + fmt_fixed(len_below, 1) + " m below the last valid sample at its density";
    const double sv_end = S.back().sv;
    rep += "\n  Sv at the base of the interval " + mpa(sv_end) + " MPa (" + fmt_fixed(sv_end / std::max(1.0, S.back().tvd - z_surface) / (mem::kPsi / mem::kFoot), 3) +
           " psi/ft below the surface); " + fmt_fixed(100 * fill_part / std::max(1.0, sv_end), 1) + " % of it rests on the fill density\n";
  }

  // ---- pore pressure (section 3) --------------------------------------------------------------
  for (auto& s : S) s.ph = s.tvd >= z_w ? rw * kGravity * (s.tvd - z_w) : 0.0;
  {
    const std::string& pm = M.pp_method;
    const double n = M.pp_exponent.present ? M.pp_exponent.si() : kNaN;
    std::vector<double> raw(S.size(), kNaN);
    for (std::size_t i = 0; i < S.size(); ++i) {
      auto& s = S[i];
      const double dbs = std::max(0.0, s.tvd - z_surface);
      if (pm == "hydrostatic") raw[i] = s.ph;
      else if (pm == "gradient") raw[i] = M.pp_gradient.si() * std::max(0.0, s.tvd - z_w);
      else if (pm == "eaton_sonic") {
        if (std::isfinite(s.dtc) && s.dtc > 0) {
          const double dtn = mem::normal_slowness(M.nct_surface.si(), M.nct_matrix.si(), M.nct_decay.si(), dbs);
          raw[i] = mem::eaton(s.sv, s.ph, dtn / s.dtc, n);
        }
      } else if (pm == "eaton_resistivity") {
        if (std::isfinite(s.res) && s.res > 0) {
          const double rn = M.nct_surface.si() * std::exp(M.nct_decay.si() * dbs);
          raw[i] = mem::eaton(s.sv, s.ph, s.res / rn, n);
        }
      } else if (pm == "bowers") {
        if (std::isfinite(s.dtc) && s.dtc > 0) raw[i] = mem::bowers(s.sv, 1.0 / s.dtc, M.bowers_v0.si(), M.bowers_a.si(), M.bowers_b.si());
      }
    }
    const bool cutoff = M.shale_cutoff.present;
    if (cutoff) {
      // the method at shale points; linear in TVD between them; hydrostatic above the first
      std::vector<std::size_t> sh;
      for (std::size_t i = 0; i < S.size(); ++i)
        if (std::isfinite(S[i].gr) && S[i].gr >= M.shale_cutoff.si() && std::isfinite(raw[i])) sh.push_back(i);
      for (std::size_t i = 0; i < S.size(); ++i) {
        auto& s = S[i];
        if (sh.empty() || i < sh.front()) { s.pp = s.ph; continue; }
        const auto it = std::lower_bound(sh.begin(), sh.end(), i);
        if (it != sh.end() && *it == i) { s.pp = raw[i]; continue; }
        if (it == sh.end()) { s.pp = S[sh.back()].pp + (s.ph - S[sh.back()].ph); continue; }  // below the last shale point: parallel to hydrostatic
        const std::size_t a = *(it - 1), b = *it;
        const double t = (s.tvd - S[a].tvd) / std::max(1e-9, S[b].tvd - S[a].tvd);
        s.pp = raw[a] + t * (raw[b] - raw[a]);
      }
      rep += "\npore pressure (section 3): " + pm + " at the " + std::to_string(sh.size()) + " shale samples (gamma ray >= " + lab(M.shale_cutoff) +
             "), linear in TVD between them, hydrostatic above the first\n";
    } else {
      for (std::size_t i = 0; i < S.size(); ++i) {
        S[i].pp = raw[i];
        if (!std::isfinite(raw[i])) S[i].missing += "pore pressure (no valid input to " + pm + "); ";
      }
      rep += "\npore pressure (section 3): " + pm;
      if (pm == "gradient") rep += ", gradient " + lab(M.pp_gradient);
      if (pm == "eaton_sonic" || pm == "eaton_resistivity")
        rep += ", exponent " + lab(M.pp_exponent) + ", normal trend surface " + lab(M.nct_surface) + (pm == "eaton_sonic" ? ", matrix " + lab(M.nct_matrix) : "") +
               ", decay " + lab(M.nct_decay) + " (Eaton 1975); applied at every sample (no shale cutoff given)";
      if (pm == "bowers") rep += ", A " + lab(M.bowers_a) + ", B " + lab(M.bowers_b) + ", V0 " + lab(M.bowers_v0) + " (Bowers 1995; V in ft/s, effective stress in psi)";
      rep += "\n";
    }
  }

  // ---- elastic properties and strength (sections 4 to 6) --------------------------------------
  std::size_t castagna = 0;
  for (auto& s : S) {
    if (!(std::isfinite(s.dtc) && s.dtc > 0)) { s.missing += "elastic properties (no compressional slowness); "; continue; }
    const double vp = 1.0 / s.dtc;
    double vs = kNaN;
    if (M.shear == "castagna") { vs = mem::castagna_vs(vp); ++castagna; }
    else if (std::isfinite(s.dts) && s.dts > 0) vs = 1.0 / s.dts;
    if (!std::isfinite(vs)) { s.missing += "elastic properties (no shear slowness); "; continue; }
    const auto dyn = mem::dynamic_moduli(s.rho, vp, vs);
    if (!dyn.valid) { s.missing += "elastic properties (Vp/Vs below sqrt(2)); "; continue; }
    s.e_dyn = dyn.young;
    s.nu_dyn = dyn.poisson;
    if (s.unit < 0 || static_cast<std::size_t>(s.unit) >= uset.size()) { s.missing += "properties (outside the model's units); "; continue; }
    const auto& u = uset[static_cast<std::size_t>(s.unit)];
    if (u.sy->method == "linear") s.e_sta = u.sy->a.si() * dyn.young + u.sy->b.si();
    else if (u.sy->method == "eissa_kazi") s.e_sta = mem::eissa_kazi(dyn.young);
    else s.e_sta = dyn.young;
    s.nu = std::min(0.499, u.pf->si() * dyn.poisson);
    s.biot = u.biot->si();
    if (!(s.e_sta > 0)) { s.missing += "static Young's modulus (not positive); "; s.e_sta = kNaN; }
    // strength
    const std::string um = u.ucs->method;
    if (um == "mcnally") s.ucs = mem::ucs_mcnally(s.dtc);
    else if (um == "horsrud") s.ucs = mem::ucs_horsrud(s.dtc);
    else if (um == "militzer_stoll") s.ucs = mem::ucs_militzer_stoll(s.dtc);
    else if (um == "bradford") s.ucs = std::isfinite(s.e_sta) ? mem::ucs_bradford(s.e_sta) : kNaN;
    else if (um == "linear_young") s.ucs = std::isfinite(s.e_sta) ? u.ucs->a.si() * s.e_sta + u.ucs->b.si() : kNaN;
    else s.ucs = u.ucs->value.si();
    s.phi = u.phi->method == "lal" ? mem::friction_lal(vp) : u.phi->value.si();
    s.t0 = u.t0->method == "ratio" ? u.t0->value.si() * s.ucs : u.t0->value.si();
  }
  rep += "\nelastic properties (section 4): shear from " + (M.shear == "castagna" ? std::string("Castagna et al. (1985) mudrock line") : "the log " + M.c_shear) +
         "\nstrength and elastic settings by unit along the well (section 6):\n";
  {
    std::vector<int> seen;
    for (auto& s : S)
      if (s.unit >= 0 && std::find(seen.begin(), seen.end(), s.unit) == seen.end()) {
        seen.push_back(s.unit);
        const auto& u = uset[static_cast<std::size_t>(s.unit)];
        rep += "  " + u.name + ": UCS " + method_text(*u.ucs) + "; friction angle " + method_text(*u.phi) + "; tensile " + method_text(*u.t0) +
               "; static Young's modulus " + method_text(*u.sy) + "; Poisson factor " + lab(*u.pf) + "; Biot " + lab(*u.biot) + "\n";
      }
  }

  // ---- horizontal stresses and the strain fit (sections 7, 8) --------------------------------
  auto mean_at = [&](double md, double MemBuild::Sample::*f) {
    double sum = 0, best = kNaN, bd = 1e300;
    int n = 0;
    for (auto& s : S) {
      const double v = s.*f;
      if (!std::isfinite(v)) continue;
      if (std::fabs(s.md - md) <= 2.5) { sum += v; ++n; }
      if (std::fabs(s.md - md) < bd) { bd = std::fabs(s.md - md); best = v; }
    }
    return n ? sum / n : bd <= 50 ? best : kNaN;
  };
  double e_h = M.strain_min.present ? M.strain_min.si() : 0.0, e_H = M.strain_max.present ? M.strain_max.si() : 0.0;
  {
    std::vector<mem::StrainPoint> pts;
    std::vector<std::string> names;
    auto add = [&](const desc::MemPointDesc& p, bool shmax) {
      if (!shmax && p.kind == "FIT") return;
      const double md = p.depth.si();
      const double sv = mean_at(md, &MemBuild::Sample::sv), pp = mean_at(md, &MemBuild::Sample::pp), E = mean_at(md, &MemBuild::Sample::e_sta),
                   nu = mean_at(md, &MemBuild::Sample::nu), al = mean_at(md, &MemBuild::Sample::biot);
      if (!std::isfinite(sv + pp + E + nu + al)) {
        rep += "  calibration point at " + fmt_fixed(md, 1) + " m MD left out of the fit: no MEM properties within 50 m\n";
        return;
      }
      mem::StrainPoint sp;
      sp.shmax = shmax;
      sp.measured = p.value.si();
      sp.b = nu / (1 - nu) * (sv - al * pp) + al * pp;
      sp.c = E / (1 - nu * nu);
      sp.poisson = nu;
      pts.push_back(sp);
      names.push_back(std::string(shmax ? "SHmax " : "Shmin ") + p.kind + " at " + fmt_fixed(md, 1) + " m MD");
    };
    if ((M.fit_min || M.fit_max) && joint && joint->mode == Joint::Collect) {
      for (auto& p : cal_shmin) add(p, false);
      for (auto& p : cal_shmax) add(p, true);
      for (std::size_t k = 0; k < pts.size(); ++k) {
        joint->pts.push_back(pts[k]);
        joint->names.push_back(names[k] + " in " + wname);
      }
      return out;  // the strains are fitted once over the points of every well
    }
    if ((M.fit_min || M.fit_max) && joint) {
      rep += "\ntectonic strains (section 8): fitted jointly over the wells " ;
      for (std::size_t k = 0; k < M.wells.size(); ++k) rep += std::string(k ? ", " : "") + M.wells[k].name;
      rep += "\n" + joint->text;
      e_h = joint->e_h;
      e_H = joint->e_H;
    } else if (M.fit_min || M.fit_max) {
      rep += "\ntectonic strains (section 8): fitted by least squares to";
      for (auto& p : cal_shmin) add(p, false);
      for (auto& p : cal_shmax) add(p, true);
      rep += " " + std::to_string(pts.size()) + " point(s)\n";
      const auto f = mem::fit_strains(pts, M.fit_min, M.fit_max, e_h, e_H);
      if (!f.ok) throw Error(ErrorCode::Validation, "the tectonic strains cannot be fitted: " + f.why + " (rule F51)", "mem.stress.fit");
      e_h = f.e_h;
      e_H = f.e_H;
      rep += "  e_h " + sci(e_h) + (M.fit_min ? " (fitted)" : " (stated)") + ", e_H " + sci(e_H) + (M.fit_max ? " (fitted)" : " (stated)") +
             "; condition number of the normal equations " + fmt_fixed(f.condition, 2) + "\n";
      for (std::size_t k = 0; k < names.size(); ++k) rep += "  residual " + names[k] + ": " + mpa(f.residual[k], 3) + " MPa\n";
    } else {
      rep += "\ntectonic strains (section 7): stated, e_h " + lab(M.strain_min) + ", e_H " + lab(M.strain_max) + "\n";
    }
  }
  out.e_h = e_h;
  out.e_H = e_H;
  for (auto& s : S) {
    if (!std::isfinite(s.sv + s.pp + s.e_sta + s.nu + s.biot)) continue;
    const auto h = mem::poroelastic(s.sv, s.pp, s.e_sta, s.nu, s.biot, e_h, e_H);
    s.sh = h.sh;
    s.sH = h.sH;
  }
  const double az = M.shmax_azimuth.si();
  rep += "horizontal stresses: Thiercelin and Plumb (1994), SHmax azimuth " + lab(M.shmax_azimuth) + "\n";

  // ---- wellbore stability (section 9) ---------------------------------------------------------
  const auto crit = criterion_of(M.criterion);
  const double allowed = M.breakout_width.present ? M.breakout_width.si() : 0.0;
  auto wall_of = [&](const MemBuild::Sample& s) {
    mem::Wall w;
    w.sH = s.sH; w.sh = s.sh; w.sv = s.sv; w.pp = s.pp;
    w.shmax_azimuth = az;
    w.inclination = s.inclination;
    w.azimuth = s.azimuth;
    w.poisson = s.nu; w.ucs = s.ucs; w.phi = s.phi; w.t0 = s.t0;
    if (s.unit >= 0 && static_cast<std::size_t>(s.unit) < uset.size())
      if (const auto* pl = uset[static_cast<std::size_t>(s.unit)].plane) {
        w.plane.present = true;
        mem::plane_normal(pl->dip.si(), pl->dip_azimuth.si(), w.plane.normal);
        w.plane.cohesion = pl->cohesion.si();
        w.plane.friction = pl->friction.si();
      }
    return w;
  };
  std::size_t closed = 0;
  std::vector<std::pair<double, double>> closed_runs;
  for (auto& s : S) {
    if (!std::isfinite(s.sh + s.sH + s.ucs + s.phi + s.t0)) {
      if (std::isfinite(s.sh)) s.missing += "wellbore stability (no strength); ";
      continue;
    }
    const auto w = wall_of(s);
    s.breakdown = mem::breakdown_pressure(w);
    if (std::isfinite(s.breakdown)) s.collapse = mem::collapse_pressure(w, crit, allowed, s.breakdown);
    const double lo = std::max(s.pp, s.collapse), hi = std::min(s.sh, s.breakdown);
    if (lo > hi) {
      ++closed;
      if (!closed_runs.empty() && closed_runs.back().second >= s.md - 15) closed_runs.back().second = s.md;
      else closed_runs.push_back({s.md, s.md});
    }
  }
  rep += "\nwellbore stability (section 9): " + criterion_name(crit, true) +
         ", allowed breakout width " + (M.breakout_width.present ? lab(M.breakout_width) : "0 deg (not given: no breakout)") +
         "; impermeable wall; window [max(kick, collapse), min(loss, breakdown)]\n";
  for (auto& u : uset)
    if (u.plane)
      rep += "  plane of weakness in " + u.name + " (Jaeger 1960): dip " + lab(u.plane->dip) + ", dip azimuth " + lab(u.plane->dip_azimuth) + ", cohesion " +
             lab(u.plane->cohesion) + ", friction " + lab(u.plane->friction) + "; the wall fails where the intact rock or the plane fails\n";
  rep += "  closed window at " + std::to_string(closed) + " sample(s)";
  for (std::size_t k = 0; k < closed_runs.size() && k < 12; ++k)
    rep += std::string(k ? ", " : ": ") + fmt_fixed(closed_runs[k].first, 1) + "-" + fmt_fixed(closed_runs[k].second, 1) + " m MD";
  if (closed_runs.size() > 12) rep += " and " + std::to_string(closed_runs.size() - 12) + " more intervals";
  rep += "\n";
  auto emw = [](double p, double tvd) { return tvd > 0 && std::isfinite(p) ? p / (kGravity * tvd) : kNaN; };

  // ---- checks' inputs: C41 bounds ---------------------------------------------------------------
  auto& R = out.results;
  R.well = wname;
  const double mu = M.friction.present ? M.friction.si() : d.stress.friction.present ? d.stress.friction.si() : 0.6;
  const std::string mu_src = M.friction.present ? "mem.friction" : d.stress.friction.present ? "stress.friction" : "0.6 (Byerlee 1978; no friction given)";
  {
    const double lim = mem::frictional_limit(mu);
    std::vector<std::pair<std::string, std::size_t>> b = {{"density outside 1.0 to 3.3 g/cm3 (log samples)", 0}, {"Poisson's ratio outside (0, 0.5)", 0},
                                                          {"Young's modulus not positive", 0}, {"UCS not positive", 0}, {"Sv not increasing", 0},
                                                          {"Pp below hydrostatic minus 10 %", 0}, {"Pp at or above Shmin", 0}, {"SHmax below Shmin", 0},
                                                          {"beyond the frictional limit (mu " + fmt_shortest(mu) + ", " + mu_src + ")", 0}};
    double prev_sv = -1;
    for (auto& s : S) {
      bool bad = false;
      auto hit = [&](std::size_t k) { ++b[k].second; bad = true; };
      if (s.rho_from == 0 && (s.rho < 1000 || s.rho > 3300)) hit(0);
      if (std::isfinite(s.sv) && s.sv < prev_sv - 1e-6) hit(4);
      if (std::isfinite(s.sv)) prev_sv = s.sv;
      if (!std::isfinite(s.sh)) continue;  // the bounds below need the stresses
      ++R.samples;
      if (!(s.nu > 0 && s.nu < 0.5)) hit(1);
      if (!(s.e_sta > 0)) hit(2);
      if (std::isfinite(s.ucs) && !(s.ucs > 0)) hit(3);
      if (s.pp < 0.9 * s.ph) hit(5);
      if (s.pp >= s.sh) hit(6);
      if (s.sH < s.sh - 1e-6) hit(7);
      const double s1 = std::max({s.sv, s.sh, s.sH}), s3 = std::min({s.sv, s.sh, s.sH});
      if (s3 - s.pp > 0 && (s1 - s.pp) / (s3 - s.pp) > lim * (1 + 1e-9)) hit(8);
      if (s3 - s.pp <= 0 && s1 > s3) hit(8);
      if (bad) ++R.violating;
    }
    for (auto& [w, n] : b) R.bounds.push_back({w, n});
    R.allowed = d.tol_mem_violations.present ? d.tol_mem_violations.si() : 0.02;
    R.allowed_source = d.tol_mem_violations.present ? "checks.tolerances.mem_violations" : "Stratonix rule: at most 2 % of the samples (STX-TN-18 section 14)";
  }

  // ---- C42 calibration -----------------------------------------------------------------------
  auto at_md = [&](double md, double MemBuild::Sample::*f) {
    std::vector<double> x, y;
    for (auto& s : S)
      if (std::isfinite(s.*f)) { x.push_back(s.md); y.push_back(s.*f); }
    const double v = interp(x, y, md);
    return std::isfinite(v) ? v : mean_at(md, f);
  };
  std::string cal_csv = "quantity,kind,md_m,tvd_m,measured_MPa,mem_MPa,residual_MPa,tolerance_MPa,lower_bound,passed\n";
  R.tolerance_source = M.tolerance.present ? "mem.tolerance (" + lab(M.tolerance) + ")" : "5 % of the measured value (Stratonix rule; mem.tolerance not given)";
  auto cal = [&](const desc::MemPointDesc& p, const std::string& q, double MemBuild::Sample::*f) {
    CheckContext::MemResults::Point pt;
    pt.quantity = q;
    pt.kind = p.kind;
    pt.md = p.depth.si();
    pt.measured = p.value.si();
    pt.lower_bound = q == "Shmin" && p.kind == "FIT";
    pt.computed = at_md(pt.md, pt.lower_bound ? &MemBuild::Sample::breakdown : f);
    pt.tolerance = M.tolerance.present ? M.tolerance.si() : 0.05 * std::fabs(pt.measured);
    pt.passed = std::isfinite(pt.computed) && (pt.lower_bound ? pt.computed >= pt.measured - 1e-6 : std::fabs(pt.computed - pt.measured) <= pt.tolerance);
    R.points.push_back(pt);
    const double tvd = path.datum_z() - path.at_md(pt.md).z;
    cal_csv += q + "," + p.kind + "," + fmt_fixed(pt.md, 2) + "," + fmt_fixed(tvd, 2) + "," + mpa(pt.measured, 3) + "," + (std::isfinite(pt.computed) ? mpa(pt.computed, 3) : "") +
               "," + (std::isfinite(pt.computed) ? mpa(pt.measured - pt.computed, 3) : "") + "," + mpa(pt.tolerance, 3) + "," + (pt.lower_bound ? "yes" : "no") + "," +
               (pt.passed ? "yes" : "no") + "\n";
  };
  for (auto& p : cal_pp) cal(p, "Pp", &MemBuild::Sample::pp);
  for (auto& p : cal_shmin) cal(p, "Shmin", &MemBuild::Sample::sh);
  for (auto& p : cal_shmax) cal(p, "SHmax", &MemBuild::Sample::sH);
  if (!R.points.empty()) {
    rep += "\ncalibration (check C42; tolerance " + R.tolerance_source + "):\n";
    for (auto& pt : R.points)
      rep += "  " + pt.quantity + " " + pt.kind + " at " + fmt_fixed(pt.md, 1) + " m MD: measured " + mpa(pt.measured, 2) + " MPa, MEM " + mpa(pt.computed, 2) + " MPa" +
             (pt.lower_bound ? " (breakdown; the FIT is a lower bound)" : "") + (pt.passed ? "" : "  OUTSIDE") + "\n";
  }

  // ---- C43 against drilling experience --------------------------------------------------------
  R.drilling = !mud_weights.empty() || !events.empty();
  if (R.drilling) {
    rep += "\ndrilling experience (check C43):\n";
    auto mud_at = [&](double md) {
      for (auto& mw : mud_weights)
        if (md >= mw.top.si() && md <= mw.base.si()) return mw.value.si();
      return kNaN;
    };
    struct Run { std::string kind; double top, base; };
    std::vector<Run> predicted;
    auto push = [&](const std::string& kind, double md, double step) {
      for (auto& r : predicted)
        if (r.kind == kind && md - r.base <= step + 1e-6) { r.base = md; return; }
      predicted.push_back({kind, md, md});
    };
    // ditf: tensile at the drilled weight with T0 = 0 (flaws in the wall)
    std::vector<double> step(S.size(), 0);
    for (std::size_t i = 0; i + 1 < S.size(); ++i) step[i + 1] = S[i + 1].md - S[i].md;
    std::vector<std::pair<std::size_t, std::string>> states;  // sample, predicted problem
    for (std::size_t i = 0; i < S.size(); ++i) {
      const auto& s = S[i];
      const double rho = mud_at(s.md);
      if (!std::isfinite(rho) || !std::isfinite(s.sh)) continue;
      const double pw = rho * kGravity * s.tvd, st = std::max(step[i], 1.0) * 1.5;
      if (pw < s.pp) push("kick", s.md, st);
      if (std::isfinite(s.collapse) && pw < s.collapse) push("breakout", s.md, st);
      if (pw > s.sh) push("loss", s.md, st);
      if (std::isfinite(s.ucs)) {
        auto w = wall_of(s);
        w.t0 = 0;
        const double pb0 = mem::breakdown_pressure(w);
        if (std::isfinite(pb0) && pw > pb0) push("ditf", s.md, st);
      }
    }
    auto covered = [&](const std::string& kind, double a, double b) {
      for (auto& e : events) {
        const bool same = e.kind == kind || (kind == "breakout" && e.kind == "tight_hole");
        if (same && e.top.si() <= b && e.base.si() >= a) return true;
      }
      return false;
    };
    for (auto& r : predicted) {
      if (r.base - r.top < 5.0) continue;  // runs shorter than 5 m are not counted (log noise)
      const bool ok = covered(r.kind, r.top, r.base);
      const double rho = mud_at(r.top);
      R.findings.push_back({r.kind + " predicted at the drilled " + sg(rho) + " g/cm3 over " + fmt_fixed(r.top, 1) + "-" + fmt_fixed(r.base, 1) + " m MD" +
                                (ok ? "; recorded" : "; not recorded"),
                            ok});
    }
    for (auto& e : events) {
      const double a = e.top.si(), b = e.base.si();
      bool any_mud = false, hit = false;
      for (auto& r : predicted) {
        const bool same = r.kind == e.kind || (e.kind == "tight_hole" && r.kind == "breakout");
        if (same && r.top <= b && r.base >= a) hit = true;
      }
      for (auto& s : S)
        if (s.md >= a && s.md <= b && std::isfinite(mud_at(s.md))) any_mud = true;
      if (!any_mud) {
        R.findings.push_back({e.kind + " recorded at " + fmt_fixed(a, 1) + "-" + fmt_fixed(b, 1) + " m MD: no drilled mud weight given there (not evaluated)", true});
        continue;
      }
      R.findings.push_back({e.kind + " recorded at " + fmt_fixed(a, 1) + "-" + fmt_fixed(b, 1) + " m MD" + (hit ? ": predicted at the drilled mud weight" : ": not predicted at the drilled mud weight"), hit});
    }
    std::size_t bad = 0;
    for (auto& f : R.findings) {
      rep += "  " + f.what + "\n";
      bad += f.consistent ? 0 : 1;
    }
    if (R.findings.empty()) rep += "  the drilled mud weights lie inside the window over the logged interval; no event recorded\n";
    (void)bad;
  }

  // ---- pressure change: depletion or injection (section 17) -----------------------------------
  const auto& PC = M.pressure_change;
  std::vector<std::array<double, 3>> fset_n;  // unit normals of the fracture sets
  if (PC.present) {
    const double dp = PC.delta.si();
    const double ztop = PC.top.present ? PC.top.si() : -1e300, zbase = PC.base.present ? PC.base.si() : 1e300;
    for (auto& f : PC.fractures) {
      std::array<double, 3> n{};
      mem::plane_normal(f.dip.si(), f.dip_azimuth.si(), n.data());
      fset_n.push_back(n);
    }
    auto slip_index = [&](double sH, double sh, double sv, double pp, std::size_t k) {
      const double ca = std::cos(az), sa = std::sin(az);
      const double t[6] = {sH * ca * ca + sh * sa * sa - pp, sH * sa * sa + sh * ca * ca - pp, sv - pp, (sH - sh) * ca * sa, 0, 0};
      const auto& f = PC.fractures[k];
      return mem::plane_slip_index(t, fset_n[k].data(), f.cohesion.present ? f.cohesion.si() : 0.0, f.friction.si());
    };
    auto tendency = [&](double sH, double sh, double sv, double pp, std::size_t k) {
      const double ca = std::cos(az), sa = std::sin(az);
      const double t[6] = {sH * ca * ca + sh * sa * sa - pp, sH * sa * sa + sh * ca * ca - pp, sv - pp, (sH - sh) * ca * sa, 0, 0};
      const double* n = fset_n[k].data();
      const double T[3] = {t[0] * n[0] + t[3] * n[1] + t[4] * n[2], t[3] * n[0] + t[1] * n[1] + t[5] * n[2], t[4] * n[0] + t[5] * n[1] + t[2] * n[2]};
      const double sn = T[0] * n[0] + T[1] * n[1] + T[2] * n[2];
      const double tau = std::sqrt(std::max(0.0, T[0] * T[0] + T[1] * T[1] + T[2] * T[2] - sn * sn));
      return sn > 0 ? tau / sn : kNaN;
    };
    std::size_t changed = 0, closed2 = 0;
    std::vector<CheckContext::MemResults::FractureSet> sets(PC.fractures.size());
    for (std::size_t k = 0; k < sets.size(); ++k) sets[k].name = PC.fractures[k].name;
    const int cu = PC.unit.empty() ? -2 : model_unit_of(d, m, PC.unit);
    for (auto& s : S) {
      if (s.md < ztop || s.md > zbase || !std::isfinite(s.sh + s.sH + s.sv + s.pp)) continue;
      if (cu != -2 && s.unit != cu) continue;
      const double A = PC.stress_path.present ? PC.stress_path.si() : (std::isfinite(s.biot + s.nu) ? s.biot * (1 - 2 * s.nu) / (1 - s.nu) : kNaN);
      if (!std::isfinite(A)) continue;
      s.changed = true;
      ++changed;
      s.pp2 = s.pp + dp;
      s.sh2 = s.sh + A * dp;
      s.sH2 = s.sH + A * dp;
      if (s.pp2 < 0) { s.missing += "pressure change (pore pressure below zero after it); "; s.changed = false; --changed; continue; }
      if (std::isfinite(s.ucs + s.phi + s.t0)) {
        auto w = wall_of(s);
        w.sh = s.sh2; w.sH = s.sH2; w.pp = s.pp2;
        s.breakdown2 = mem::breakdown_pressure(w);
        if (std::isfinite(s.breakdown2)) s.collapse2 = mem::collapse_pressure(w, crit, allowed, s.breakdown2);
        if (std::max(s.pp2, s.collapse2) > std::min(s.sh2, s.breakdown2)) ++closed2;
      }
      for (std::size_t k = 0; k < PC.fractures.size(); ++k) {
        s.ts0.push_back(tendency(s.sH, s.sh, s.sv, s.pp, k));
        s.ts1.push_back(tendency(s.sH2, s.sh2, s.sv, s.pp2, k));
        // least change of the same sign as delta that makes the set slip, down to zero pressure or up
        // to the vertical stress (the exact answer of STX-TN-19 equation 5)
        auto g = [&](double x) { return slip_index(s.sH + A * x, s.sh + A * x, s.sv, s.pp + x, k); };
        const double ca = std::cos(az), sa = std::sin(az);
        const double S6[6] = {s.sH * ca * ca + s.sh * sa * sa, s.sH * sa * sa + s.sh * ca * ca, s.sv, (s.sH - s.sh) * ca * sa, 0, 0}, A6[6] = {A, A, 0, 0, 0, 0};
        const auto& fr = PC.fractures[k];
        const double x = stability::critical_pressure(S6, A6, s.pp, Vec3{fset_n[k][0], fset_n[k][1], fset_n[k][2]}, fr.friction.si(),
                                                      fr.cohesion.present ? fr.cohesion.si() : 0.0, dp < 0 ? -1 : 1).slip;
        const double least = std::isfinite(x) && std::fabs(x) <= (dp < 0 ? s.pp : std::max(s.sv, 1.0)) ? x : kNaN;
        s.slip.push_back(least);
        auto& fs = sets[k];
        ++fs.samples;
        if (g(0) > 0) ++fs.before;
        if (g(dp) > 0) ++fs.after;
        if (std::isfinite(least) && (!std::isfinite(fs.least_change) || std::fabs(least) < std::fabs(fs.least_change))) { fs.least_change = least; fs.least_md = s.md; }
      }
    }
    auto& R0 = out.results;
    R0.change = true;
    R0.change_text = std::string(dp < 0 ? "depletion " : "injection ") + lab(PC.delta) + " over " + (PC.unit.empty() ? std::string() : "unit " + PC.unit + ", ") +
                     (PC.top.present || PC.base.present ? (PC.top.present ? lab(PC.top) : std::string("the top")) + " to " + (PC.base.present ? lab(PC.base) : std::string("the base")) + " MD"
                                                        : std::string("the MEM's interval")) +
                     ", stress path dSh/dPp = dSH/dPp = " + (PC.stress_path.present ? lab(PC.stress_path) : std::string("biot (1 - 2 nu) / (1 - nu) per sample (poroelastic, laterally confined)")) +
                     ", Sv unchanged";
    R0.sets = sets;
    rep += "\npressure change (section 17): " + R0.change_text + "\n  " + std::to_string(changed) + " samples changed; window closed at " + std::to_string(closed2) +
           " of them after the change\n";
    for (std::size_t k = 0; k < sets.size(); ++k) {
      const auto& f = PC.fractures[k];
      rep += "  fracture set " + f.name + ": dip " + lab(f.dip) + ", dip azimuth " + lab(f.dip_azimuth) + ", friction " + lab(f.friction) + ", cohesion " +
             (f.cohesion.present ? lab(f.cohesion) : std::string("0")) + "; critically stressed at " + std::to_string(sets[k].before) + " of " + std::to_string(sets[k].samples) +
             " samples before, " + std::to_string(sets[k].after) + " after; least change to slip " +
             (std::isfinite(sets[k].least_change) ? mpa(sets[k].least_change, 2) + " MPa at " + fmt_fixed(sets[k].least_md, 1) + " m MD" : std::string("none within the searched range")) + "\n";
    }
  }

  // ---- reference profile ----------------------------------------------------------------------
  struct RefCol { std::string q; std::vector<double> md, v; };
  std::vector<RefCol> ref;
  if (!M.reference_file.empty() && first_well) {
    std::ifstream in(M.reference_resolved);
    if (!in) throw Error(ErrorCode::Io, "cannot read the MEM reference " + M.reference_resolved.generic_string(), "mem.reference.file");
    std::string line;
    std::vector<std::string> head;
    double md_k = 1;
    std::vector<double> k;
    while (std::getline(in, line)) {
      if (!line.empty() && line.back() == '\r') line.pop_back();
      if (line.empty() || line[0] == '#') continue;
      std::vector<std::string> f;
      std::stringstream ss(line);
      std::string x;
      while (std::getline(ss, x, ',')) f.push_back(x);
      if (head.empty()) {
        head = f;
        auto unit_of = [&](const std::string& h, Dimension want, double& kk) {
          const auto us = h.find('_');
          if (us == std::string::npos) return std::string();
          const auto def = find_unit(h.substr(us + 1));
          if (!def || def->dim != want) throw Error(ErrorCode::Validation, "reference column '" + h + "': name the unit after an underscore (md_ft, shmin_psi)", "mem.reference.file");
          kk = def->to_si;
          return h.substr(0, us);
        };
        if (unit_of(head[0], Dimension::Length, md_k) != "md") throw Error(ErrorCode::Validation, "the reference's first column must be md_<unit>", "mem.reference.file");
        k.assign(head.size(), 1);
        for (std::size_t c = 1; c < head.size(); ++c) {
          std::string q = unit_of(head[c], Dimension::Pressure, k[c]);
          ref.push_back({q, {}, {}});
        }
        continue;
      }
      if (f.size() < head.size()) continue;
      const double md = std::atof(f[0].c_str()) * md_k;
      for (std::size_t c = 1; c < head.size(); ++c)
        if (!f[c].empty()) { ref[c - 1].md.push_back(md); ref[c - 1].v.push_back(std::atof(f[c].c_str()) * k[c]); }
    }
    rep += "\nreference profile " + M.reference_file + " (MEM minus reference at the reference depths inside the MEM's interval):\n";
    for (auto& rc : ref) {
      double MemBuild::Sample::*f = rc.q == "sv" ? &MemBuild::Sample::sv : rc.q == "shmin" ? &MemBuild::Sample::sh : rc.q == "shmax" ? &MemBuild::Sample::sH
                                    : rc.q == "pp" ? &MemBuild::Sample::pp : nullptr;
      if (!f) { rep += "  column " + rc.q + ": not a MEM quantity (sv, shmin, shmax, pp); not compared\n"; continue; }
      std::vector<double> x, y;
      for (auto& s : S)
        if (std::isfinite(s.*f)) { x.push_back(s.md); y.push_back(s.*f); }
      double sum = 0, sum2 = 0, rel = 0;
      std::size_t n = 0;
      for (std::size_t i = 0; i < rc.md.size(); ++i) {
        const double v = interp(x, y, rc.md[i]);
        if (!std::isfinite(v)) continue;
        sum += v - rc.v[i];
        sum2 += (v - rc.v[i]) * (v - rc.v[i]);
        rel += std::fabs(v - rc.v[i]) / std::max(1.0, std::fabs(rc.v[i]));
        ++n;
      }
      if (n) rep += "  " + rc.q + ": " + std::to_string(n) + " depths, mean " + mpa(sum / n, 2) + " MPa, rms " + mpa(std::sqrt(sum2 / n), 2) + " MPa, mean absolute " +
                    fmt_fixed(100 * rel / n, 1) + " %\n";
      else rep += "  " + rc.q + ": no depth inside the MEM's interval\n";
    }
  }

  // ---- the 3D link (section 10) ---------------------------------------------------------------
  {
    auto& P = out.profile;
    std::vector<std::array<double, 5>> rows;  // depth, sv, sh, sH, pp
    for (auto& s : S)
      if (std::isfinite(s.sv + s.sh + s.sH + s.pp)) rows.push_back({s.depth, s.sv, s.sh, s.sH, s.pp});
    std::sort(rows.begin(), rows.end(), [](auto& a, auto& b) { return a[0] < b[0]; });
    if (rows.size() >= 2) {
      // optional running mean in depth
      if (d.stress.from_mem_smoothing.present) {
        const double h = 0.5 * d.stress.from_mem_smoothing.si();
        auto sm = rows;
        for (std::size_t i = 0; i < rows.size(); ++i) {
          double acc[4] = {0, 0, 0, 0};
          int n = 0;
          for (std::size_t j = 0; j < rows.size(); ++j)
            if (std::fabs(rows[j][0] - rows[i][0]) <= h) { for (int k = 0; k < 4; ++k) acc[k] += rows[j][static_cast<std::size_t>(k + 1)]; ++n; }
          for (int k = 0; k < 4; ++k) sm[i][static_cast<std::size_t>(k + 1)] = acc[k] / n;
        }
        rows = sm;
      }
      const double surf = z_surface - path.datum_z();  // the surface in depth below the model datum
      P.depth.push_back(surf);
      const double hyd = rw * kGravity * hw;
      P.sv.push_back(sv_surface);
      P.sh.push_back(hyd);
      P.sH.push_back(hyd);
      P.pp.push_back(hyd);
      for (auto& r : rows)
        if (r[0] > P.depth.back() + 1e-6) {
          P.depth.push_back(r[0]);
          P.sv.push_back(r[1]);
          P.sh.push_back(r[2]);
          P.sH.push_back(r[3]);
          P.pp.push_back(r[4]);
        }
      // deep gradients: least squares over the deepest 10 % (at least 2 samples)
      const std::size_t n = P.depth.size(), nd = std::max<std::size_t>(2, (n - 1) / 10);
      for (int k = 0; k < 4; ++k) {
        const std::vector<double>& v = k == 0 ? P.sv : k == 1 ? P.sh : k == 2 ? P.sH : P.pp;
        double sx = 0, sy = 0, sxx = 0, sxy = 0;
        for (std::size_t i = n - nd; i < n; ++i) { sx += P.depth[i]; sy += v[i]; sxx += P.depth[i] * P.depth[i]; sxy += P.depth[i] * v[i]; }
        const double den = static_cast<double>(nd) * sxx - sx * sx;
        P.deep_g[k] = den > 0 ? (static_cast<double>(nd) * sxy - sx * sy) / den : 0.0;
        // gradients through model depth 0 over the MEM's samples
        double a = 0, b = 0;
        for (std::size_t i = 1; i < n; ++i)
          if (P.depth[i] > 0) { a += P.depth[i] * v[i]; b += P.depth[i] * P.depth[i]; }
        P.g[k] = b > 0 ? a / b : 0.0;
      }
      P.shmax_azimuth = az;
      P.gradients = d.stress.from_mem == "gradients";
      P.computed = true;
      const double gu = mem::kPsi / mem::kFoot;
      P.note = "1D MEM of " + wname + " (" + std::to_string(rows.size()) + " samples, " + fmt_fixed(P.depth[1], 1) + " to " + fmt_fixed(P.depth.back(), 1) +
               " m below the model datum); linear from the surface to the first sample; below " + fmt_fixed(P.depth.back(), 1) +
               " m the deepest 10 % gradients (Sv " + fmt_fixed(P.deep_g[0] / gu, 3) + ", Shmin " + fmt_fixed(P.deep_g[1] / gu, 3) + ", SHmax " +
               fmt_fixed(P.deep_g[2] / gu, 3) + ", Pp " + fmt_fixed(P.deep_g[3] / gu, 3) + " psi/ft); applied laterally unchanged";
      if (d.stress.from_mem_smoothing.present) P.note += "; running mean over " + lab(d.stress.from_mem_smoothing);
      if (!d.stress.from_mem.empty()) {
        rep += "\n3D stress field (section 10): stress.from_mem " + d.stress.from_mem + "; ";
        if (P.gradients)
          rep += "gradients through model depth 0: Sv " + fmt_fixed(P.g[0] / gu, 3) + ", Shmin " + fmt_fixed(P.g[1] / gu, 3) + ", SHmax " + fmt_fixed(P.g[2] / gu, 3) +
                 ", Pp " + fmt_fixed(P.g[3] / gu, 3) + " psi/ft (" + fmt_fixed(P.g[0] / 1e3, 2) + ", " + fmt_fixed(P.g[1] / 1e3, 2) + ", " + fmt_fixed(P.g[2] / 1e3, 2) + ", " +
                 fmt_fixed(P.g[3] / 1e3, 2) + " MPa/km)\n";
        else
          rep += P.note + "\n";
      }
    } else if (!d.stress.from_mem.empty()) {
      rep += "\n3D stress field: stress.from_mem given, but fewer than two samples have all of Sv, Shmin, SHmax and Pp; the stress field is missing\n";
    }
  }

  // ---- files ----------------------------------------------------------------------------------
  {
    const char* from[] = {"log", "fill", "interpolated", "gardner", "below_log"};
    std::string csv = "md_m,tvd_m,inclination_deg,azimuth_deg,unit,density_g_cm3,density_from,sv_MPa,ph_MPa,pp_MPa,e_dyn_GPa,nu_dyn,e_sta_GPa,nu_sta,biot,ucs_MPa,"
                      "friction_angle_deg,t0_MPa,shmin_MPa,shmax_MPa,collapse_MPa,breakdown_MPa,kick_sg,collapse_sg,loss_sg,breakdown_sg,";
    if (PC.present) {
      csv += "pp_after_MPa,shmin_after_MPa,shmax_after_MPa,collapse_after_MPa,breakdown_after_MPa,kick_after_sg,collapse_after_sg,loss_after_sg,breakdown_after_sg,";
      for (auto& f : PC.fractures) csv += "slip_tendency_before_" + f.name + ",slip_tendency_after_" + f.name + ",change_to_slip_MPa_" + f.name + ",";
    }
    csv += "missing\n";
    for (auto& s : S) {
      const std::string un = s.unit >= 0 && static_cast<std::size_t>(s.unit) < units.size() ? units[static_cast<std::size_t>(s.unit)].name : "";
      csv += fmt_fixed(s.md, 3) + "," + fmt_fixed(s.tvd, 3) + "," + fmt_fixed(s.inclination * 180 / kPi, 2) + "," + fmt_fixed(s.azimuth * 180 / kPi, 2) + "," + un + "," +
             sg(s.rho, 4) + "," + from[s.rho_from] + "," + (std::isfinite(s.sv) ? mpa(s.sv, 4) : "") + "," + mpa(s.ph, 4) + "," + (std::isfinite(s.pp) ? mpa(s.pp, 4) : "") + "," +
             num(s.e_dyn / 1e9, 3) + "," + num(s.nu_dyn, 4) + "," + num(s.e_sta / 1e9, 3) + "," + num(s.nu, 4) + "," + num(s.biot, 3) + "," + num(s.ucs / 1e6, 2) + "," +
             num(s.phi * 180 / kPi, 2) + "," + num(s.t0 / 1e6, 3) + "," + num(s.sh / 1e6, 4) + "," + num(s.sH / 1e6, 4) + "," + num(s.collapse / 1e6, 4) + "," +
             num(s.breakdown / 1e6, 4) + "," + num(emw(s.pp, s.tvd) / 1000, 4) + "," + num(emw(s.collapse, s.tvd) / 1000, 4) + "," + num(emw(s.sh, s.tvd) / 1000, 4) + "," +
             num(emw(s.breakdown, s.tvd) / 1000, 4) + ",";
      if (PC.present) {
        const bool c = s.changed;
        auto v = [&](double x, double k, int dec) { return c ? num(x * k, dec) : std::string(); };
        csv += v(s.pp2, 1e-6, 4) + "," + v(s.sh2, 1e-6, 4) + "," + v(s.sH2, 1e-6, 4) + "," + v(s.collapse2, 1e-6, 4) + "," + v(s.breakdown2, 1e-6, 4) + "," +
               v(emw(s.pp2, s.tvd), 1e-3, 4) + "," + v(emw(s.collapse2, s.tvd), 1e-3, 4) + "," + v(emw(s.sh2, s.tvd), 1e-3, 4) + "," + v(emw(s.breakdown2, s.tvd), 1e-3, 4) + ",";
        for (std::size_t k = 0; k < PC.fractures.size(); ++k)
          csv += (c && k < s.ts0.size() ? num(s.ts0[k], 4) + "," + num(s.ts1[k], 4) + "," + num(s.slip[k] / 1e6, 3) : std::string(",,")) + ",";
      }
      csv += "\"" + s.missing + "\"\n";
    }
    out.files["mem/mem_" + wname + ".csv"] = csv;
    // LAS 2.0
    std::string las = "~VERSION INFORMATION\n VERS.   2.0 : CWLS LOG ASCII STANDARD - VERSION 2.0\n WRAP.   NO  : ONE LINE PER DEPTH STEP\n~WELL INFORMATION\n";
    las += " STRT.M  " + fmt_fixed(S.front().md, 3) + " : START DEPTH\n STOP.M  " + fmt_fixed(S.back().md, 3) + " : STOP DEPTH\n STEP.M  0 : STEP (VARIABLE)\n";
    las += " NULL.   -999.25 : NULL VALUE\n WELL.   " + wname + " : WELL\n COMP.   Stratonix 1D MEM : MODEL " + d.model.name + " " + d.model.version + "\n";
    las += "~CURVE INFORMATION\n DEPT.M : MEASURED DEPTH\n TVD .M : TRUE VERTICAL DEPTH BELOW THE DATUM\n RHO .G/C3 : DENSITY USED\n SV  .MPA : VERTICAL STRESS\n"
           " PP  .MPA : PORE PRESSURE\n SHMIN.MPA : MINIMUM HORIZONTAL STRESS\n SHMAX.MPA : MAXIMUM HORIZONTAL STRESS\n ESTA.GPA : STATIC YOUNG'S MODULUS\n"
           " NUSTA. : STATIC POISSON'S RATIO\n UCS .MPA : UNCONFINED COMPRESSIVE STRENGTH\n FANG.DEG : FRICTION ANGLE\n T0  .MPA : TENSILE STRENGTH\n"
           " KICK.G/C3 : KICK EMW\n COLL.G/C3 : COLLAPSE EMW\n LOSS.G/C3 : LOSS EMW (SHMIN)\n BRKD.G/C3 : BREAKDOWN EMW\n~ASCII\n";
    auto L = [](double v, int dec) { return std::isfinite(v) ? fmt_fixed(v, dec) : std::string("-999.25"); };
    for (auto& s : S)
      las += L(s.md, 3) + " " + L(s.tvd, 3) + " " + L(s.rho / 1000, 4) + " " + L(s.sv / 1e6, 4) + " " + L(s.pp / 1e6, 4) + " " + L(s.sh / 1e6, 4) + " " + L(s.sH / 1e6, 4) + " " +
             L(s.e_sta / 1e9, 3) + " " + L(s.nu, 4) + " " + L(s.ucs / 1e6, 2) + " " + L(s.phi * 180 / kPi, 2) + " " + L(s.t0 / 1e6, 3) + " " + L(emw(s.pp, s.tvd) / 1000, 4) +
             " " + L(emw(s.collapse, s.tvd) / 1000, 4) + " " + L(emw(s.sh, s.tvd) / 1000, 4) + " " + L(emw(s.breakdown, s.tvd) / 1000, 4) + "\n";
    out.files["mem/mem_" + wname + ".las"] = las;
    if (!R.points.empty()) out.files["mem/mem_calibration_" + wname + ".csv"] = cal_csv;
  }

  // ---- panels ---------------------------------------------------------------------------------
  {
    auto& p = out.panel;
    p.well = wname;
    for (auto& s : S) { p.md.push_back(s.md); p.tvd.push_back(s.tvd); }
    auto col = [&](double MemBuild::Sample::*f, double k) {
      std::vector<double> v;
      for (auto& s : S) v.push_back(std::isfinite(s.*f) ? s.*f * k : kNaN);
      return v;
    };
    using T = fig::MemPanel::Track;
    using C = fig::MemPanel::Curve;
    T t1{"Gamma ray / caliper", "API / in", {}, false};
    if (!M.c_gamma.empty()) t1.curves.push_back(C{"GR (API)", col(&MemBuild::Sample::gr, 1), 4, false});
    if (!M.c_caliper.empty()) t1.curves.push_back(C{"Caliper (in)", col(&MemBuild::Sample::cal, 1 / 0.0254), 5, false});
    T t2{"Density", "g/cm3", {C{"Density used", col(&MemBuild::Sample::rho, 1e-3), 1, false}}, false};
    T t3{"Slowness", "us/ft", {C{"DTC", col(&MemBuild::Sample::dtc, 1 / mem::kUsPerFt), 0, false}}, false};
    if (!M.c_shear.empty()) t3.curves.push_back(C{"DTS", col(&MemBuild::Sample::dts, 1 / mem::kUsPerFt), 1, false});
    T t4{"Young's modulus", "GPa", {C{"Dynamic", col(&MemBuild::Sample::e_dyn, 1e-9), 6, true}, C{"Static", col(&MemBuild::Sample::e_sta, 1e-9), 0, false}}, false};
    T t5{"Poisson's ratio", "", {C{"Static", col(&MemBuild::Sample::nu, 1), 2, false}}, false};
    T t6{"Strength", "MPa", {C{"UCS", col(&MemBuild::Sample::ucs, 1e-6), 3, false}, C{"T0", col(&MemBuild::Sample::t0, 1e-6), 5, true}}, false};
    T t7{"Pressure and stress", "MPa", {C{"Ph", col(&MemBuild::Sample::ph, 1e-6), 6, true}, C{"Pp", col(&MemBuild::Sample::pp, 1e-6), 0, false},
                                        C{"Shmin", col(&MemBuild::Sample::sh, 1e-6), 2, false}, C{"SHmax", col(&MemBuild::Sample::sH, 1e-6), 1, false},
                                        C{"Sv", col(&MemBuild::Sample::sv, 1e-6), 7, false}},
         false};
    for (auto& rc : ref) {
      const int c = rc.q == "sv" ? 7 : rc.q == "shmin" ? 2 : rc.q == "shmax" ? 1 : 0;
      std::vector<double> v(S.size(), kNaN);
      for (std::size_t i = 0; i < S.size(); ++i) v[i] = interp(rc.md, rc.v, S[i].md) / 1e6;
      t7.curves.push_back(C{rc.q + " reference", v, c, true});
    }
    p.tracks = {t1, t2, t3, t4, t5, t6, t7};
    for (auto& pt : R.points)
      p.markers.push_back({pt.quantity + " " + pt.kind, 6, pt.md, pt.measured / 1e6, pt.quantity == "Pp" ? 0 : pt.quantity == "Shmin" ? 2 : 1, pt.lower_bound});
    for (auto& s : S) {
      p.kick.push_back(emw(s.pp, s.tvd) / 1000);
      p.collapse.push_back(emw(s.collapse, s.tvd) / 1000);
      p.loss.push_back(emw(s.sh, s.tvd) / 1000);
      p.breakdown.push_back(emw(s.breakdown, s.tvd) / 1000);
    }
    if (PC.present) {
      for (auto& s : S) {
        p.kick2.push_back(s.changed ? emw(s.pp2, s.tvd) / 1000 : kNaN);
        p.collapse2.push_back(s.changed ? emw(s.collapse2, s.tvd) / 1000 : kNaN);
        p.loss2.push_back(s.changed ? emw(s.sh2, s.tvd) / 1000 : kNaN);
        p.breakdown2.push_back(s.changed ? emw(s.breakdown2, s.tvd) / 1000 : kNaN);
      }
      p.change = std::string(PC.delta.si() < 0 ? "depletion " : "injection ") + lab(PC.delta);
    }
    for (auto& mw : mud_weights) p.mud.push_back({mw.top.si(), mw.base.si(), mw.value.si() / 1000});
    for (auto& e : events) p.events.push_back({e.kind, e.top.si(), e.base.si()});
    int cur = -2;
    for (auto& s : S) {
      if (s.unit != cur) {
        if (!p.units.empty()) p.units.back().base = s.md;
        p.units.push_back({s.unit, s.md, s.md});
        cur = s.unit;
      }
    }
    if (!p.units.empty()) p.units.back().base = S.back().md;
    p.note = criterion_name(crit, false) + ", breakout width " +
             (M.breakout_width.present ? lab(M.breakout_width) : "0 deg") + "; pore pressure " + M.pp_method + "; SHmax " + lab(M.shmax_azimuth);
  }
  if (M.polar_depth.present) {
    // the sample nearest the stated MD with every property
    const MemBuild::Sample* best = nullptr;
    for (auto& s : S)
      if (std::isfinite(s.sh + s.sH + s.ucs + s.phi + s.t0) && (!best || std::fabs(s.md - M.polar_depth.si()) < std::fabs(best->md - M.polar_depth.si()))) best = &s;
    if (best) {
      auto& pp = out.polar_panel;
      out.polar = true;
      pp.well = wname;
      pp.criterion = criterion_name(crit, false);
      pp.md = best->md;
      pp.tvd = best->tvd;
      pp.shmax_azimuth = az;
      for (int i = 0; i <= 18; ++i) pp.inclination.push_back(5.0 * i);
      for (int j = 0; j < 36; ++j) pp.azimuth.push_back(10.0 * j);
      for (double inc : pp.inclination)
        for (double azi : pp.azimuth) {
          auto w = wall_of(*best);
          w.inclination = inc * kPi / 180;
          w.azimuth = azi * kPi / 180;
          const double pb = mem::breakdown_pressure(w);
          const double pc = std::isfinite(pb) ? mem::collapse_pressure(w, crit, allowed, pb) : kNaN;
          pp.collapse.push_back(emw(pc, best->tvd) / 1000);
          pp.breakdown.push_back(emw(pb, best->tvd) / 1000);
        }
      rep += "\nstability against hole orientation at " + fmt_fixed(best->md, 1) + " m MD (" + fmt_fixed(best->tvd, 1) + " m TVD): see the stability_polar figure\n";
    } else {
      rep += "\nstability against hole orientation: no sample near " + lab(M.polar_depth) + " has every property; not drawn\n";
    }
  }
  // missing summary
  {
    std::map<std::string, std::size_t> why;
    for (auto& s : S) {
      std::string m2 = s.missing;
      std::size_t a = 0;
      while (a < m2.size()) {
        const auto e = m2.find("; ", a);
        const std::string w = m2.substr(a, e == std::string::npos ? std::string::npos : e - a);
        if (!w.empty()) ++why[w];
        if (e == std::string::npos) break;
        a = e + 2;
      }
    }
    if (!why.empty()) {
      rep += "\nmissing values (samples):\n";
      for (auto& [w, n] : why) rep += "  " + w + ": " + std::to_string(n) + "\n";
    }
  }
  rep += "\nsamples: " + std::to_string(S.size()) + " from " + fmt_fixed(S.front().md, 1) + " to " + fmt_fixed(S.back().md, 1) + " m MD; " + std::to_string(R.samples) +
         " with stresses\n";
  if (castagna) rep += "shear velocity from Castagna et al. (1985) at " + std::to_string(castagna) + " samples\n";
  // key numbers (summary table and ensemble statistics) at a reference depth
  {
    auto& K = out.results.keys;
    const std::string pre = "MEM " + (M.wells.size() > 1 ? wname + " " : std::string());
    if (first_well) {
      K.push_back({"MEM tectonic strain e_h", fmt_fixed(e_h * 1e6, 2) + " microstrain"});
      K.push_back({"MEM tectonic strain e_H", fmt_fixed(e_H * 1e6, 2) + " microstrain"});
    }
    double ref_md = kNaN;
    if (M.polar_depth.present) ref_md = M.polar_depth.si();
    else if (!cal_shmin.empty()) ref_md = cal_shmin.back().depth.si();
    const MemBuild::Sample* rs = nullptr;
    for (auto& s : S)
      if (std::isfinite(s.sh + s.collapse + s.breakdown) && (!rs || (std::isfinite(ref_md) ? std::fabs(s.md - ref_md) < std::fabs(rs->md - ref_md) : s.md > rs->md))) rs = &s;
    if (rs) {
      const std::string at = " at " + fmt_fixed(rs->md, 1) + " m MD";
      K.push_back({pre + "Pp" + at, mpa(rs->pp, 2) + " MPa"});
      K.push_back({pre + "Shmin" + at, mpa(rs->sh, 2) + " MPa"});
      K.push_back({pre + "SHmax" + at, mpa(rs->sH, 2) + " MPa"});
      K.push_back({pre + "collapse EMW" + at, sg(emw(rs->collapse, rs->tvd), 3) + " g/cm3"});
      K.push_back({pre + "breakdown EMW" + at, sg(emw(rs->breakdown, rs->tvd), 3) + " g/cm3"});
      if (rs->changed) {
        K.push_back({pre + "collapse EMW after the change" + at, sg(emw(rs->collapse2, rs->tvd), 3) + " g/cm3"});
        K.push_back({pre + "loss EMW after the change" + at, sg(emw(rs->sh2, rs->tvd), 3) + " g/cm3"});
        K.push_back({pre + "breakdown EMW after the change" + at, sg(emw(rs->breakdown2, rs->tvd), 3) + " g/cm3"});
      }
    }
    for (auto& fs : out.results.sets) {
      K.push_back({pre + "critically stressed after the change, set " + fs.name, fmt_fixed(fs.samples ? 100.0 * static_cast<double>(fs.after) / static_cast<double>(fs.samples) : 0.0, 1) + " %"});
      if (std::isfinite(fs.least_change)) K.push_back({pre + "least pressure change to slip, set " + fs.name, mpa(fs.least_change, 2) + " MPa"});
    }
  }
  out.report = rep;
  out.files["mem/mem_report.txt"] = rep;
  return out;
}
}  // namespace

MemBuild mem_build(const desc::Description& d, const Model& m) {
  const auto& M = d.mem;
  if (!M.present) return {};
  if (M.wells.size() <= 1) return mem_well(d, m, 0, nullptr);
  Joint j;
  if (M.fit_min || M.fit_max) {
    for (std::size_t k = 0; k < M.wells.size(); ++k) mem_well(d, m, k, &j);
    const auto f = mem::fit_strains(j.pts, M.fit_min, M.fit_max, M.strain_min.present ? M.strain_min.si() : 0.0, M.strain_max.present ? M.strain_max.si() : 0.0);
    if (!f.ok) throw Error(ErrorCode::Validation, "the tectonic strains cannot be fitted over the wells: " + f.why + " (rule F51)", "mem.stress.fit");
    j.e_h = f.e_h;
    j.e_H = f.e_H;
    j.text = "  least squares over " + std::to_string(j.pts.size()) + " point(s): e_h " + sci(f.e_h) + (M.fit_min ? " (fitted)" : " (stated)") + ", e_H " + sci(f.e_H) +
             (M.fit_max ? " (fitted)" : " (stated)") + "; condition number of the normal equations " + fmt_fixed(f.condition, 2) + "\n";
    for (std::size_t k = 0; k < j.names.size(); ++k) j.text += "  residual " + j.names[k] + ": " + mpa(f.residual[k], 3) + " MPa\n";
    j.mode = Joint::Apply;
  }
  Joint* jp = (M.fit_min || M.fit_max) ? &j : nullptr;
  MemBuild out = mem_well(d, m, 0, jp);
  std::string all = out.report;
  for (std::size_t k = 1; k < M.wells.size(); ++k) {
    MemBuild b = mem_well(d, m, k, jp);
    for (auto& [name, text] : b.files)
      if (name != "mem/mem_report.txt") out.files[name] = text;
    all += "\n" + std::string(78, '=') + "\n\n" + b.report;
    out.more.push_back(std::move(b));
  }
  out.report = all;
  out.files["mem/mem_report.txt"] = all;
  return out;
}

}  // namespace stratonix
