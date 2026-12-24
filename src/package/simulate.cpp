// `stratonix simulate` (STX-TN-19): mesh, rock properties, wells, pressure with open and closed sides, and the
// margins to fault slip along the simple stress path of section 6.5.
#include "stratonix/package/simulate.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <queue>
#include <set>

#include "stratonix/checks/manifest.hpp"
#include "stratonix/core/error.hpp"
#include "stratonix/core/units.hpp"
#include "stratonix/core/util.hpp"
#include "stratonix/engines/flow.hpp"
#include "stratonix/engines/stability.hpp"
#include "stratonix/engines/walls.hpp"
#include "stratonix/engines/wells.hpp"
#include "stratonix/figures/figures.hpp"
#include "stratonix/io/volume_mesh.hpp"
#include "stratonix/package/geostat_props.hpp"
#include "stratonix/package/mem.hpp"
#include "stratonix/package/pipeline.hpp"
#include "stratonix/package/welldata.hpp"
#include "stratonix/repr/mesher.hpp"

namespace stratonix {
namespace {
namespace fs = std::filesystem;
using std::size_t;
constexpr double kYearS = 365.25 * 86400.0, kGravity = 9.80665, kMPa = 1e6;
size_t Z(int i) { return static_cast<size_t>(i); }
std::string mpa(double pa, int decimals = 3) { return std::isfinite(pa) ? fmt_fixed(pa / kMPa, decimals) : std::string("-"); }
std::string cell_text(double v, double unit, int decimals) { return std::isfinite(v) ? fmt_fixed(v / unit, decimals) : std::string(); }
std::string num(double v) {  // short, for reports
  if (v == 0) return "0";
  const double a = std::fabs(v);
  if (a >= 0.01 && a < 1e6) return fmt_fixed(v, a >= 100 ? 0 : a >= 1 ? 2 : 4);
  const int e = static_cast<int>(std::floor(std::log10(a)));
  return fmt_fixed(v / std::pow(10.0, e), 2) + "e" + std::to_string(e);
}
std::string spot(const Vec3& p) { return "(" + fmt_fixed(p.x, 0) + ", " + fmt_fixed(p.y, 0) + ", depth " + fmt_fixed(-p.z, 0) + " m)"; }

/// Rock properties of every cell, SI units.
struct Rock { std::vector<std::array<double, 3>> k; std::vector<double> phi, storage, young, poisson, biot, density; };

class Run {
 public:
  Run(const desc::Description& d, const fs::path& out, const SimulateOptions& o) : d_(d), M_(d_.simulate), out_(out), o_(o) {}
  SimulateResult run();

 private:
  desc::Description d_;
  const desc::SimulateDesc& M_;
  fs::path out_;
  SimulateOptions o_;
  ModelPtr model_;
  std::unique_ptr<CheckContext> ctx_;
  VolumeMesh m_;
  std::vector<Overlap> overlaps_;
  Rock rock_;
  repr::StressInput stress_;
  std::vector<int> model_unit_;      // of every unit of the mesh
  std::vector<int> model_fault_;     // of every fault of the mesh
  std::vector<double> face_k_;       // conductive permeability of the rock beside every wall face
  std::vector<int> sides_;           // nodes on the outer sides
  std::vector<flow::Well> wells_;
  std::vector<double> well_p0_;      // initial pressure at the middle of the completion
  std::set<int> well_units_;         // units the completions are in
  std::vector<std::string> notes_;
  std::string text_;                 // the report
  SimulateResult r_;
  struct Case { std::string name; flow::Result flow; std::vector<std::vector<double>> face; };  // face: pressure rise per wall face at every output time
  std::vector<Case> cases_;

  void say(const std::string& s) { text_ += s + "\n"; }
  void check(const std::string& id, const std::string& name, const std::string& subject, double value, double tolerance, const std::string& unit, bool passed, const std::string& detail, bool info = false) {
    CheckResult c;
    c.id = id; c.name = name; c.subject = subject; c.value = value; c.tolerance = tolerance; c.unit = unit; c.passed = passed; c.detail = detail; c.info = info;
    c.tolerance_source = "Stratonix rule (STX-TN-19 section 11)";
    c.warn_only = std::find(d_.warn_only.begin(), d_.warn_only.end(), id) != d_.warn_only.end();
    r_.checks.results.push_back(c);
  }
  bool model();
  void mesh();
  void properties();
  void wells();
  void sides();
  flow::FaultRock fault_rock(int fault, const Vec3& p, double host) const;
  void solve();
  void faults();
  void write();
  void figures();
};

bool Run::model() {
  BuildOptions bo;
  bo.threads = o_.threads;
  model_ = build_only(d_, bo).model;
  MemBuild mb = mem_build(d_, *model_);
  if (mb.present && !d_.stress.from_mem.empty()) d_.stress.mem_profile = mb.profile;
  ctx_ = std::make_unique<CheckContext>(*model_, d_, make_well_paths(d_), d_.grid_spacing.si());
  // properties by name: everything the build puts on the grid from logs and geostatistics
  if (!M_.properties.empty() && ctx_->grid_products()) {
    WellDataBuild wdb = well_data(d_, *model_, &ctx_->grid_products()->grid);
    for (auto& p : wdb.upscaled) ctx_->add_grid_property(p);
    if (!d_.grid.geostatistics.empty()) {
      const GridProducts* gp = ctx_->grid_products();
      for (auto& p : geostat_properties(d_, *model_, gp->grid, gp->props).props) ctx_->add_grid_property(p);
    }
  }
  const CheckReport rep = run_checks(*ctx_);
  write_file(out_ / "checks_report.txt", rep.text());
  if (!rep.passed()) log(LogLevel::Error, "checks failed: nothing is simulated (see checks_report.txt)");
  stress_ = stress_input(d_, *model_);
  return rep.passed();
}

void Run::mesh() {
  const auto& S = M_.mesh;
  const auto& info = model_->info();
  say("Mesh");
  if (S.source == "generate") {
    repr::MesherOptions mo;
    mo.mesher = S.mesher;
    mo.size_fault = S.size_fault.si();
    mo.size_well = S.size_well.si();
    mo.size_far = S.size_far.si();
    mo.layer_default = S.layer_default.si();
    mo.layer_unit.assign(info.units.size(), 0.0);
    for (auto& [name, p] : S.layers)
      for (size_t u = 0; u < info.units.size(); ++u)
        if (info.units[u].name == name) mo.layer_unit[u] = p.si();
    mo.below = S.burden_below.si();
    mo.sides = S.burden_sides.si();
    const auto paths = make_well_paths(d_);
    for (auto& w : M_.wells) {
      const auto* wd = d_.well(w.well);
      for (auto& c : wd->completions)
        if (c.name == w.completion)
          for (auto& p : paths)
            if (p.name() == w.well) {
              const Vec3 at = p.at_elevation(-0.5 * (c.top.si() + c.base.si()));
              const std::array<double, 2> q{at.x, at.y};
              if (std::find(mo.well_points.begin(), mo.well_points.end(), q) == mo.well_points.end()) mo.well_points.push_back(q);
            }
    }
    auto g = repr::generate_mesh(*model_, mo);
    m_ = std::move(g.mesh);
    say("  made with: " + g.mesher + " (" + g.reason + ")");
  } else {
    fs::path file = S.path;
    if (file.is_relative()) file = d_.file.parent_path() / file;
    const auto t = io::read_volume_mesh(file);
    io::MeshLinks l;
    l.to_metres = find_unit(S.length_unit)->to_si;
    l.z_is_depth = S.z == "depth";
    l.units = S.units;
    for (auto& f : S.faults) l.faults.push_back({f.fault, f.shared, f.wall0, f.wall1, f.surface});
    m_ = io::link_mesh(t, l);
    say("  read from " + fs::path(S.path).filename().generic_string() + " (SHA-256 " + sha256_hex(read_file(file)) + ")");
  }
  for (auto& u : m_.unit_names) {
    int k = -1;
    for (size_t q = 0; q < info.units.size(); ++q)
      if (info.units[q].name == u) k = static_cast<int>(q);
    model_unit_.push_back(k);
  }
  for (auto& f : m_.fault_names) {
    int k = -1;
    for (size_t q = 0; q < info.faults.size(); ++q)
      if (info.faults[q].name == f) k = static_cast<int>(q);
    model_fault_.push_back(k);
  }
  const auto q = volume_mesh_quality(m_);
  const auto c = repr::clean_faults(*model_, m_);
  const bool own = S.source == "generate";
  // walls that lie on the model's fault use its coordinates; a file may hold its own version of the fault
  const bool on_model = c.max_distance <= 1.0;
  double uncovered = 0;
  for (size_t f = 0; f < m_.fault_names.size(); ++f) {
    const auto uv = on_model && model_fault_[f] >= 0 ? repr::fault_coordinates(*model_, model_fault_[f]) : repr::fitted_plane_coordinates(m_, static_cast<int>(f));
    auto o = repr::overlap_polygons(m_, static_cast<int>(f), uv, own ? model_.get() : nullptr);
    uncovered = std::max(uncovered, o.uncovered);
    overlaps_.insert(overlaps_.end(), o.overlaps.begin(), o.overlaps.end());
  }
  const double tol = own ? 1e-6 : 1.0;
  check("C46", "clean faults", "mesh", c.max_distance, tol, "m", c.max_distance <= tol && !c.crossing_fault && !c.crossing_unit,
        "largest distance of a wall node from its fault; " + std::to_string(c.crossing_fault) + " cells across a fault, " + std::to_string(c.crossing_unit) + " across a unit boundary", !own);
  double limit = S.smallest_angle.present ? S.smallest_angle.si() * 180.0 / 3.14159265358979323846 : 0;
  check("C47", "cells", "mesh", q.min_angle, limit, "deg", q.min_volume > 0 && q.min_jacobian > 0 && !q.open_faces && !q.shared_by_more && q.min_angle >= limit,
        "smallest cell volume " + num(q.min_volume) + " m3, volume " + fmt_fixed(q.volume / 1e9, 2) + " km3; the value is the smallest angle in a cell, " + fmt_fixed(100 * q.share_below_5deg, 1) +
            " % of the cells have one below 5 degrees" + (S.smallest_angle.present ? "" : "; no limit given (simulate.mesh.smallest_angle)"));
  if (!m_.walls.empty()) check("C48", "walls cover each other", "mesh", uncovered, 1e-6, "share", uncovered <= 1e-6, "largest share of a wall face, by area, without a partner");
  say("  " + std::to_string(m_.nodes.size()) + " nodes, " + std::to_string(m_.cells()) + " cells, " + std::to_string(m_.walls.size()) + " wall faces, " + std::to_string(overlaps_.size()) + " overlap polygons");
}

/// Values of named grid properties for the cells of the mesh: the column at the cell's centre, the grid cells of the
/// same unit, weighted by the depth range they share with the cell (nearest cell when they share none).
void Run::properties() {
  const size_t nc = m_.cells();
  auto name_of = [&](const char* key) -> std::string {
    for (auto& [k, v] : M_.properties)
      if (k == key) return v;
    return {};
  };
  std::map<std::string, const desc::SimRockDesc*> by_unit;
  for (auto& u : M_.units) by_unit[u.unit] = &u;
  std::map<std::string, const desc::MechanicsUnitDesc*> mech;
  for (auto& u : d_.mechanics.units) mech[u.unit] = &u;
  std::vector<double> z0(nc, 1e300), z1(nc, -1e300);
  std::vector<Vec3> mid(nc);
  for (size_t c = 0; c < nc; ++c)
    for (size_t q = m_.start[c]; q < m_.start[c + 1]; ++q) {
      const Vec3& p = m_.nodes[Z(m_.cell_nodes[q])];
      mid[c] += p / static_cast<double>(m_.start[c + 1] - m_.start[c]);
      z0[c] = std::min(z0[c], p.z);
      z1[c] = std::max(z1[c], p.z);
    }
  // the part of the grid under each cell: grid cell, weight
  const GridProducts* gp = M_.properties.empty() ? nullptr : ctx_->grid_products();
  std::vector<std::vector<std::pair<size_t, double>>> from(gp ? nc : 0);
  if (gp) {
    const auto& g = gp->grid;
    parallel_for(nc, 512, [&](size_t a, size_t b) {
      for (size_t c = a; c < b; ++c) {
        const int unit = model_unit_[Z(m_.cell_unit[c])];
        const int i = std::clamp(static_cast<int>(std::floor((mid[c].x - g.x0) / g.dx)), 0, g.nx - 1), j = std::clamp(static_cast<int>(std::floor((mid[c].y - g.y0) / g.dy)), 0, g.ny - 1);
        double best = 1e300;
        size_t nearest = 0;
        for (int k = 0; k < g.nz; ++k) {
          const size_t q = g.cell(i, j, k);
          if (!g.actnum[q] || g.zone[q] != unit) continue;
          const auto x = g.corners(i, j, k);
          const double top = 0.25 * (x[0].z + x[1].z + x[2].z + x[3].z), base = 0.25 * (x[4].z + x[5].z + x[6].z + x[7].z);
          const double share = std::min(top, z1[c]) - std::max(base, z0[c]);
          if (share > 0) from[c].push_back({q, share});
          const double off = std::fabs(0.5 * (top + base) - mid[c].z);
          if (off < best) { best = off; nearest = q; }
        }
        if (from[c].empty() && best < 1e300) from[c].push_back({nearest, 1.0});
      }
    });
  }
  size_t outside = 0;
  auto fill = [&](const char* key, const char* what, Dimension dim, bool harmonic, auto constant) {
    std::vector<double> v(nc, kNaN);
    const std::string nm = name_of(key);
    size_t from_grid = 0;
    if (!nm.empty()) {
      const repr::CellProperty* p = gp ? gp->props.find(nm) : nullptr;
      if (!p) throw Error(ErrorCode::Validation, "rule F55: there is no grid property '" + nm + "'", std::string("simulate.properties.") + key);
      const auto ud = find_unit(p->unit);
      if (!ud || (ud->dim != dim && !(dim == Dimension::Dimensionless && ud->dim == Dimension::Dimensionless)))
        throw Error(ErrorCode::Validation, "rule F55: grid property '" + nm + "' is in '" + p->unit + "', which is no unit of " + what, std::string("simulate.properties.") + key);
      for (size_t c = 0; c < nc; ++c) {
        double w = 0, s = 0;
        for (auto& [q, share] : from[c]) {
          const double x = p->v[q] * ud->to_si;
          if (!std::isfinite(x) || (harmonic && !(x > 0))) continue;
          w += share;
          s += harmonic ? share / x : share * x;
        }
        if (w > 0) { v[c] = harmonic ? w / s : s / w; ++from_grid; }
      }
    }
    std::set<std::string> used;
    for (size_t c = 0; c < nc; ++c) {
      if (std::isfinite(v[c])) continue;
      const std::string& u = m_.unit_names[Z(m_.cell_unit[c])];
      v[c] = constant(u);
      if (std::isfinite(v[c])) used.insert(u);
    }
    if (!nm.empty()) {
      std::string list;
      for (auto& u : used) list += (list.empty() ? "" : ", ") + u;
      say("  " + std::string(what) + ": grid property " + nm + " in " + std::to_string(from_grid) + " cells" + (used.empty() ? "" : ", constants of simulate.units in " + std::to_string(nc - from_grid) + " (" + list + ")"));
      outside += nc - from_grid;
    }
    return v;
  };
  auto unit_value = [&](const desc::Param desc::SimRockDesc::*p) {
    return [this, &by_unit, p](const std::string& u) { const auto it = by_unit.find(u); return it != by_unit.end() && (it->second->*p).present ? (it->second->*p).si() : kNaN; };
  };
  auto elastic = [&](const desc::Param desc::SimRockDesc::*p, const desc::Param desc::MechanicsUnitDesc::*q) {
    return [this, &by_unit, &mech, p, q](const std::string& u) {
      if (const auto it = by_unit.find(u); it != by_unit.end() && (it->second->*p).present) return (it->second->*p).si();
      if (const auto it = mech.find(u); it != mech.end() && (it->second->*q).present) return (it->second->*q).si();
      return kNaN;
    };
  };
  auto missing = [&](const std::vector<double>& v, const char* what) {
    for (size_t c = 0; c < nc; ++c)
      if (!std::isfinite(v[c])) throw Error(ErrorCode::Validation, "rule F55: unit '" + m_.unit_names[Z(m_.cell_unit[c])] + "' has no " + what + " near " + spot(mid[c]), "simulate.units");
  };
  say("\nRock and fluid");
  const auto kh = fill("permeability", "permeability", Dimension::Permeability, false, unit_value(&desc::SimRockDesc::permeability));
  missing(kh, "permeability");
  const bool layered_kv = name_of("vertical_permeability").empty() && !name_of("permeability").empty();
  auto kv = !name_of("vertical_permeability").empty() ? fill("vertical_permeability", "vertical permeability", Dimension::Permeability, true, unit_value(&desc::SimRockDesc::vertical_permeability))
                                                       : std::vector<double>(nc, kNaN);
  if (name_of("vertical_permeability").empty()) {
    const auto f = unit_value(&desc::SimRockDesc::vertical_permeability);
    for (size_t c = 0; c < nc; ++c) kv[c] = f(m_.unit_names[Z(m_.cell_unit[c])]);
  }
  // no vertical permeability: the horizontal one, by harmonic mean across the layers of the grid
  std::vector<double> kz;
  if (layered_kv) kz = fill("permeability", "vertical permeability (harmonic mean)", Dimension::Permeability, true, unit_value(&desc::SimRockDesc::permeability));
  std::set<std::string> same;
  for (size_t c = 0; c < nc; ++c)
    if (!std::isfinite(kv[c])) {
      kv[c] = layered_kv ? kz[c] : kh[c];
      same.insert(m_.unit_names[Z(m_.cell_unit[c])]);
    }
  if (!same.empty()) {
    std::string list;
    for (auto& u : same) list += (list.empty() ? "" : ", ") + u;
    say("  no vertical permeability is given for " + list + ": the permeability is used in every direction");
  }
  rock_.phi = fill("porosity", "porosity", Dimension::Dimensionless, false, unit_value(&desc::SimRockDesc::porosity));
  missing(rock_.phi, "porosity");
  rock_.young = fill("young", "Young's modulus", Dimension::Pressure, true, elastic(&desc::SimRockDesc::young, &desc::MechanicsUnitDesc::young));
  rock_.poisson = fill("poisson", "Poisson's ratio", Dimension::Dimensionless, false, elastic(&desc::SimRockDesc::poisson, &desc::MechanicsUnitDesc::poisson));
  rock_.biot = fill("biot", "Biot's coefficient", Dimension::Dimensionless, false, elastic(&desc::SimRockDesc::biot, &desc::MechanicsUnitDesc::biot));
  rock_.density = fill("density", "density", Dimension::Density, false, unit_value(&desc::SimRockDesc::density));
  const auto cpp = fill("pore_compressibility", "pore compressibility", Dimension::Compressibility, false, unit_value(&desc::SimRockDesc::pore_compressibility));
  const double cw = M_.compressibility.si();
  std::map<std::string, std::array<double, 10>> range;  // for the report: smallest and largest, per unit
  size_t derived = 0;
  for (size_t c = 0; c < nc; ++c) {
    rock_.k.push_back({kh[c], kh[c], kv[c]});
    double pore = rock_.phi[c] * cpp[c];
    if (!std::isfinite(pore)) {
      const double E = rock_.young[c], nu = rock_.poisson[c], al = rock_.biot[c];
      if (!(std::isfinite(E) && std::isfinite(nu) && std::isfinite(al)))
        throw Error(ErrorCode::Validation, "rule F55: unit '" + m_.unit_names[Z(m_.cell_unit[c])] + "' has no pore_compressibility, and no young, poisson and biot to derive it from", "simulate.units");
      const double K = E / (3 * (1 - 2 * nu)), G = E / (2 * (1 + nu));
      pore = al * al / (K + 4.0 / 3.0 * G) + (al - rock_.phi[c]) * (1 - al) / K;  // equation 8
      ++derived;
    }
    rock_.storage.push_back(rock_.phi[c] * cw + pore);
    if (!(rock_.storage[c] > 0)) throw Error(ErrorCode::Validation, "rule F55: the storage of unit '" + m_.unit_names[Z(m_.cell_unit[c])] + "' is not positive (Biot's coefficient below the porosity?)", "simulate.units");
    auto [it, first] = range.try_emplace(m_.unit_names[Z(m_.cell_unit[c])], std::array<double, 10>{1e300, -1e300, 1e300, -1e300, 1e300, -1e300, 1e300, -1e300, 0, 0});
    const double v[4] = {kh[c], kv[c], rock_.phi[c], rock_.storage[c]};
    for (size_t q = 0; q < 4; ++q) {
      it->second[2 * q] = std::min(it->second[2 * q], v[q]);
      it->second[2 * q + 1] = std::max(it->second[2 * q + 1], v[q]);
    }
    it->second[8] += 1;
  }
  say("  viscosity " + num(M_.viscosity.si() * 1e3) + " mPa.s, compressibility " + num(cw) + " 1/Pa (" + desc::evidence_name(M_.viscosity.evidence) + ", " + desc::evidence_name(M_.compressibility.evidence) + ")");
  if (derived) say("  pore compressibility from young, poisson and biot (equation 8, no sideways strain) in " + std::to_string(derived) + " cells");
  constexpr double mD = 9.869233e-16;
  for (auto& u : m_.unit_names) {
    const auto it = range.find(u);
    if (it == range.end()) continue;
    const auto& a = it->second;
    auto span = [&](size_t q, double unit) { return a[2 * q] == a[2 * q + 1] ? num(a[2 * q] / unit) : num(a[2 * q] / unit) + " to " + num(a[2 * q + 1] / unit); };
    say("  " + u + ": " + std::to_string(static_cast<size_t>(a[8])) + " cells, permeability " + span(0, mD) + " mD (vertical " + span(1, mD) + "), porosity " + span(2, 1) + ", storage " + span(3, 1) + " 1/Pa");
  }
  for (auto& w : m_.walls) {
    const auto& k = rock_.k[Z(w.cell)];
    face_k_.push_back(k[0]);
  }
}

/// Nodes of a completion: the chain of cell edges that follows the well path most closely from the top to the base of
/// the completion. In generated meshes this is the column of nodes made for the well.
void Run::wells() {
  const auto paths = make_well_paths(d_);
  std::vector<std::vector<std::pair<int, double>>> edge(m_.nodes.size());
  for (size_t c = 0; c < m_.cells(); ++c)
    for (auto& f : cell_faces(m_.type[c]))
      for (size_t k = 0; k < f.size(); ++k) {
        const int a = m_.cell_nodes[m_.start[c] + Z(f[k])], b = m_.cell_nodes[m_.start[c] + Z(f[(k + 1) % f.size()])];
        edge[Z(a)].push_back({b, 0});
        edge[Z(b)].push_back({a, 0});
      }
  for (auto& e : edge) {
    std::sort(e.begin(), e.end());
    e.erase(std::unique(e.begin(), e.end()), e.end());
  }
  say("\nWells");
  const double rho = M_.injected_density.present ? M_.injected_density.si() : kNaN;
  for (auto& w : M_.wells) {
    const WellPath* path = nullptr;
    for (auto& p : paths)
      if (p.name() == w.well) path = &p;
    const desc::CompletionDesc* cd = nullptr;
    for (auto& c : d_.well(w.well)->completions)
      if (c.name == w.completion) cd = &c;
    const double top = -cd->top.si(), base = -cd->base.si();
    auto away = [&](const Vec3& p) { const Vec3 q = path->at_elevation(p.z); return std::hypot(p.x - q.x, p.y - q.y); };
    auto nearest = [&](double z) {
      const Vec3 q = path->at_elevation(z);
      int best = 0;
      double d = 1e300;
      for (size_t n = 0; n < m_.nodes.size(); ++n) {
        const Vec3 v = m_.nodes[n] - q;
        const double e = 25 * (v.x * v.x + v.y * v.y) + v.z * v.z;  // on the path first, then at the depth
        if (e < d) { d = e; best = static_cast<int>(n); }
      }
      return best;
    };
    const int a = nearest(top), b = nearest(base);
    if (a == b) throw Error(ErrorCode::Validation, "rule F56: completion " + w.completion + " of well " + w.well + " is thinner than the cells there; use thinner layers", "simulate.mesh.layers");
    std::vector<double> cost(m_.nodes.size(), 1e300);
    std::vector<int> back(m_.nodes.size(), -1);
    std::priority_queue<std::pair<double, int>, std::vector<std::pair<double, int>>, std::greater<>> todo;
    cost[Z(a)] = 0;
    todo.push({0, a});
    while (!todo.empty()) {
      const auto [c, n] = todo.top();
      todo.pop();
      if (c > cost[Z(n)]) continue;
      if (n == b) break;
      for (auto& [k, unused] : edge[Z(n)]) {
        const double step = norm(m_.nodes[Z(k)] - m_.nodes[Z(n)]) + 5 * (away(m_.nodes[Z(k)]) + away(m_.nodes[Z(n)]));
        if (c + step < cost[Z(k)]) { cost[Z(k)] = c + step; back[Z(k)] = n; todo.push({c + step, k}); }
      }
    }
    flow::Well f;
    f.name = w.well + "/" + w.completion;
    for (int n = b; n >= 0; n = back[Z(n)]) f.nodes.push_back(n);
    if (f.nodes.back() != a) throw Error(ErrorCode::Validation, "rule F56: the cells do not connect the completion of well " + w.well, "simulate.wells");
    // share: permeability times height of the cells around each node (Q = m / rho shared by k h)
    std::vector<double> k(m_.nodes.size(), 0), v(m_.nodes.size(), 0);
    const std::set<int> on(f.nodes.begin(), f.nodes.end());
    const double hi = std::max(m_.nodes[Z(a)].z, m_.nodes[Z(b)].z), lo = std::min(m_.nodes[Z(a)].z, m_.nodes[Z(b)].z);
    for (size_t c = 0; c < m_.cells(); ++c) {
      double z = 0;
      bool touch = false;
      for (size_t q = m_.start[c]; q < m_.start[c + 1]; ++q) {
        z += m_.nodes[Z(m_.cell_nodes[q])].z / static_cast<double>(m_.start[c + 1] - m_.start[c]);
        touch = touch || on.count(m_.cell_nodes[q]);
      }
      if (!touch || z > hi || z < lo) continue;
      const double vol = cell_volume(m_, c);
      well_units_.insert(m_.cell_unit[c]);
      for (size_t q = m_.start[c]; q < m_.start[c + 1]; ++q) { k[Z(m_.cell_nodes[q])] += vol * rock_.k[c][0]; v[Z(m_.cell_nodes[q])] += vol; }
    }
    f.share.assign(f.nodes.size(), 0.0);
    double sum = 0, off = 0;
    for (size_t i = 0; i + 1 < f.nodes.size(); ++i) {
      const double h = 0.5 * std::fabs(m_.nodes[Z(f.nodes[i + 1])].z - m_.nodes[Z(f.nodes[i])].z);
      for (size_t q : {i, i + 1}) {
        const size_t n = Z(f.nodes[q]);
        const double kh = v[n] > 0 ? h * k[n] / v[n] : 0;
        f.share[q] += kh;
        sum += kh;
      }
    }
    if (!(sum > 0)) throw Error(ErrorCode::Validation, "rule F56: the completion of well " + w.well + " has no permeability", "simulate.wells");
    for (double& s : f.share) s /= sum;
    for (int n : f.nodes) off = std::max(off, away(m_.nodes[Z(n)]));
    if (w.radius.present) f.radius = w.radius.si();
    if (w.skin.present) f.skin = w.skin.si();
    double p0 = kNaN;
    bool limited = false;
    for (auto& s : w.schedule) limited = limited || s.max_pressure.present;
    const Vec3 middle = path->at_elevation(0.5 * (top + base));
    if (stress_.present) {
      double S6[6];
      const int u = model_->unit_at(middle);
      repr::stress_at(stress_, u, -middle.z, S6, p0);
    }
    if (limited && !std::isfinite(p0))
      throw Error(ErrorCode::Validation, "rule F56: a limit on the bottom-hole pressure needs the pressure before injection: give the stress block with its pore pressure", "stress.pore_pressure_gradient");
    say("  " + f.name + ": " + std::to_string(f.nodes.size()) + " nodes from depth " + fmt_fixed(-hi, 1) + " to " + fmt_fixed(-lo, 1) + " m (completion " + fmt_fixed(-top, 1) + " to " + fmt_fixed(-base, 1) +
        " m), at most " + fmt_fixed(off, 2) + " m beside the well" + (std::isfinite(p0) ? ", initial pressure " + mpa(p0) + " MPa at depth " + fmt_fixed(-middle.z, 0) + " m" : ""));
    for (auto& s : w.schedule) {
      flow::WellPeriod p;
      p.from = s.from.si();
      p.rate = s.rate.dim == Dimension::MassRate ? (s.rate.si() == 0 ? 0.0 : s.rate.si() / rho) : s.rate.si();
      if (s.max_pressure.present) {
        p.max_pressure = s.max_pressure.si() - p0;
        if (!(p.max_pressure > 0)) throw Error(ErrorCode::Validation, "rule F56: the pressure limit of well " + w.well + " lies below the initial pressure of " + mpa(p0) + " MPa", "simulate.wells");
      }
      f.schedule.push_back(p);
      say("    from " + num(p.from / kYearS) + " yr: " + num(p.rate * 86400) + " m3/d at reservoir conditions" + (s.rate.dim == Dimension::MassRate && s.rate.si() != 0 ? " (" + num(s.rate.si() * kYearS / 1e9) + " Mt/yr at " + num(rho) + " kg/m3)" : "") +
          (s.max_pressure.present ? ", at most " + mpa(s.max_pressure.si()) + " MPa in the hole" : ""));
    }
    wells_.push_back(std::move(f));
    well_p0_.push_back(p0);
  }
  if (wells_.empty()) say("  none");
}

/// Nodes on the outer sides: faces of one cell only that stand upright and are no fault wall.
void Run::sides() {
  std::set<std::array<int, 4>> wall;
  for (auto& w : m_.walls) {
    auto k = w.node;
    std::sort(k.begin(), k.end());
    wall.insert(k);
  }
  const auto f = all_cell_faces(m_);
  std::set<int> on;
  for (size_t i = 0; i < f.size(); ++i) {
    if ((i > 0 && f[i - 1].key == f[i].key) || (i + 1 < f.size() && f[i + 1].key == f[i].key) || wall.count(f[i].key)) continue;
    const auto& local = cell_faces(m_.type[Z(f[i].cell)])[Z(f[i].face)];
    std::vector<int> id;
    for (int l : local) id.push_back(m_.cell_nodes[m_.start[Z(f[i].cell)] + Z(l)]);
    Vec3 n;
    for (size_t k = 1; k + 1 < id.size(); ++k) n += cross(m_.nodes[Z(id[k])] - m_.nodes[Z(id[0])], m_.nodes[Z(id[k + 1])] - m_.nodes[Z(id[0])]);
    n = normalized(n);
    if (std::fabs(n.z) < 0.1) on.insert(id.begin(), id.end());
  }
  sides_.assign(on.begin(), on.end());
  if (sides_.empty()) throw Error(ErrorCode::Build, "simulate: the mesh has no upright outer sides to open");
}

flow::FaultRock Run::fault_rock(int fault, const Vec3& p, double host) const {
  const std::string& name = m_.fault_names[Z(fault)];
  flow::FaultRock r;
  for (auto& f : M_.faults)
    if (f.fault == name) {
      if (f.permeability_along.present) r.along = f.permeability_along.si();
      if (f.permeability.present) {
        r.permeability = f.permeability.si();
        r.thickness = f.thickness.si();
        return r;
      }
    }
  const auto in = fault_rock_input(d_, *model_);
  const int k = model_fault_[Z(fault)];
  if (k < 0 || !d_.fault_rock.present || !(in.thickness_ratio > 0))
    throw Error(ErrorCode::Validation, "rule F57: fault '" + name + "' has no permeability and thickness, and the fault_rock block cannot give them (it needs clay fractions and a thickness ratio)", "simulate.faults");
  const auto q = repr::fault_rock_at(*model_, k, p, in, repr::StressInput{});
  // where the fault has no throw there is no fault rock: a skin of 1 cm of the rock beside it
  if (!(q.thickness > 0.01) || !std::isfinite(q.sgr)) {
    if (q.thickness > 0.01) throw Error(ErrorCode::Validation, "rule F57: no shale gouge ratio on fault '" + name + "' near " + spot(p) + " (" + q.missing + "); give its permeability and thickness", "simulate.faults");
    r.thickness = 0.01;
    r.permeability = host;
    return r;
  }
  r.thickness = q.thickness;
  r.permeability = repr::manzocchi_fault_permeability(q.sgr, q.thickness / in.thickness_ratio) * 9.869233e-16;
  return r;
}

void Run::solve() {
  flow::Input in;
  in.mesh = &m_;
  in.overlaps = &overlaps_;
  in.permeability = rock_.k;
  in.storage = rock_.storage;
  in.viscosity = M_.viscosity.si();
  in.wells = wells_;
  std::map<int, double> host;  // of the wall nodes
  for (size_t f = 0; f < m_.walls.size(); ++f)
    for (int n : m_.walls[f].node)
      if (n >= 0) { auto [it, first] = host.try_emplace(n, face_k_[f]); if (!first) it->second = std::min(it->second, face_k_[f]); }
  std::map<std::array<double, 3>, double> host_at;
  for (auto& [n, k] : host) host_at[{m_.nodes[Z(n)].x, m_.nodes[Z(n)].y, m_.nodes[Z(n)].z}] = k;
  double fallback = 1e300;
  for (double k : face_k_) fallback = std::min(fallback, k);
  std::vector<std::array<double, 4>> seen(m_.fault_names.size(), {1e300, -1e300, 1e300, -1e300});
  in.fault_rock = [&](int f, const Vec3& p) {
    const auto it = host_at.find({p.x, p.y, p.z});
    const auto r = fault_rock(f, p, it != host_at.end() ? it->second : fallback);
    auto& s = seen[Z(f)];
    s = {std::min(s[0], r.permeability), std::max(s[1], r.permeability), std::min(s[2], r.thickness), std::max(s[3], r.thickness)};
    return r;
  };
  in.end = M_.times.si(M_.times.values.size() - 1);
  for (size_t k = 0; k < M_.times.values.size(); ++k) in.output_times.push_back(M_.times.si(k));
  in.first_step = std::min(3600.0, in.output_times.front() / 10);
  in.growth = 1.2;
  say("\nPressure");
  say("  linear shape functions, storage on the diagonal, backward Euler; steps from " + num(in.first_step / 3600) + " h, each 1.2 times the last, restarted when a schedule changes");
  say("  top and base closed; the outer sides (" + std::to_string(sides_.size()) + " nodes) once held at the initial pressure (open) and once closed");
  r_.converged = true;
  for (const char* side : {"open", "closed"}) {
    in.fixed.clear();
    if (std::string(side) == "open")
      for (int n : sides_) in.fixed.push_back({n, 0.0});
    Case c;
    c.name = side;
    c.flow = flow::run(in);
    const auto& r = c.flow;
    const bool done = r.converged && r.at_times.size() == in.output_times.size();
    r_.converged = r_.converged && done;
    say("  " + c.name + ": " + std::to_string(r.steps) + " steps, " + std::to_string(r.iterations) + " iterations of the linear solver, pressure change " + mpa(r.lowest) + " to " + mpa(r.highest) + " MPa" +
        (r.limited ? "; false undershoots of the elements removed in " + std::to_string(r.limited) + " steps" : ""));
    double in_volume = 0;
    for (auto& w : r.wells)
      for (size_t k = 0; k < w.time.size(); ++k) in_volume += std::fabs(w.rate[k]) * (w.time[k] - (k ? w.time[k - 1] : 0));
    const double left = r.injected - r.stored - r.outflow, share = in_volume > 0 ? std::fabs(left) / in_volume : std::fabs(left);
    check("C49", "volume balance", c.name + " sides", share, 1e-6, "share", share <= 1e-6,
          "injected " + num(r.injected) + " m3 = stored " + num(r.stored) + " + outflow " + num(r.outflow) + " m3");
    bool only_in = true;
    for (auto& w : wells_)
      for (auto& p : w.schedule) only_in = only_in && p.rate >= 0;
    if (only_in) check("C50", "no pressure below the initial value", c.name + " sides", r.lowest, 0, "Pa", r.lowest >= 0, "smallest pressure change at any node after any step");
    check("C55", "every step converged", c.name + " sides", done ? 0 : 1, 0, "steps", done, std::to_string(r.steps) + " steps" + (done ? "" : "; the run stopped and the unconverged step is not written"));
    for (auto& p : r.at_times) {
      std::vector<double> f;
      for (auto& w : m_.walls) {
        double s = 0;
        int n = 0;
        for (int k : w.node)
          if (k >= 0) { s += p[Z(k)]; ++n; }
        f.push_back(s / n);
      }
      c.face.push_back(std::move(f));
    }
    cases_.push_back(std::move(c));
  }
  constexpr double mD = 9.869233e-16;
  for (size_t f = 0; f < seen.size(); ++f)
    if (seen[f][0] <= seen[f][1])
      say("  fault " + m_.fault_names[f] + ": fault rock " + num(seen[f][0] / mD) + (seen[f][0] < seen[f][1] ? " to " + num(seen[f][1] / mD) : "") + " mD, " + num(seen[f][2]) + (seen[f][2] < seen[f][3] ? " to " + num(seen[f][3]) : "") + " m thick");
  for (size_t w = 0; w < wells_.size(); ++w)
    if (wells_[w].radius > 0) say("  well " + wells_[w].name + ": equivalent radius of the cells " + fmt_fixed(cases_[0].flow.wells[w].equivalent_radius, 2) + " m, bore hole " + fmt_fixed(wells_[w].radius, 3) + " m");
}

/// Pressure and margin at the faults (section 6.5): the stress path of a wide, flat reservoir without sideways strain, and
/// total stress held; the CO2 column of equation 12 apart.
void Run::faults() {
  const size_t nf = m_.fault_names.size();
  if (!nf) return;
  const bool any_buoyancy = M_.contact_depth.present;
  std::string why;
  if (!stress_.present) why = "there is no stress block";
  std::vector<double> mu(nf, kNaN), coh(nf, 0);
  for (size_t f = 0; f < nf; ++f)
    if (stress_.present && model_fault_[f] >= 0) {
      mu[f] = repr::fault_friction(stress_, model_fault_[f]);
      coh[f] = repr::fault_cohesion(stress_, model_fault_[f]);
      if (!std::isfinite(coh[f])) coh[f] = 0;
    }
  struct Face { Vec3 mid, normal; double S[6]; double pp = 0, gamma = kNaN, column = 0; bool ok = false; };
  std::vector<Face> face(m_.walls.size());
  size_t no_path = 0;
  for (size_t i = 0; i < face.size(); ++i) {
    const auto& w = m_.walls[i];
    Face& q = face[i];
    const int n = w.node[3] < 0 ? 3 : 4;
    for (int k = 0; k < n; ++k) q.mid += m_.nodes[Z(w.node[Z(k)])] / n;
    for (int k = 1; k + 1 < n; ++k) q.normal += cross(m_.nodes[Z(w.node[Z(k)])] - m_.nodes[Z(w.node[0])], m_.nodes[Z(w.node[Z(k + 1)])] - m_.nodes[Z(w.node[0])]);
    q.normal = normalized(q.normal);
    if (any_buoyancy && well_units_.count(m_.cell_unit[Z(w.cell)]))
      q.column = std::max(0.0, (M_.density.si() - M_.injected_density.si()) * kGravity * (q.mid.z + M_.contact_depth.si()));  // equation 12
    const double nu = rock_.poisson[Z(w.cell)], al = rock_.biot[Z(w.cell)];
    q.gamma = al * (1 - 2 * nu) / (1 - nu);  // equation 11
    if (!std::isfinite(q.gamma)) ++no_path;
    if (stress_.present && std::isfinite(mu[Z(w.fault)])) {
      repr::stress_at(stress_, model_unit_[Z(m_.cell_unit[Z(w.cell)])], -q.mid.z, q.S, q.pp);
      q.ok = std::isfinite(q.pp);
      for (double s : q.S) q.ok = q.ok && std::isfinite(s);
    }
  }
  if (why.empty() && std::none_of(mu.begin(), mu.end(), [](double v) { return std::isfinite(v); })) why = "no fault has a friction coefficient (stress.friction or stress.faults)";
  say("\nFaults");
  if (why.empty())
    say("  margin: what is left of the smallest pressure change to slip or opening, on the footwall and the hanging wall; once with total horizontal stress following pressure as in a wide, flat reservoir "
        "without sideways strain (equation 11: not valid at reservoir edges or where the reservoir is offset), once with total stress held. Neither is always the cautious one.");
  else say("  no margins: " + why);
  if (no_path && why.empty()) say("  " + std::to_string(no_path) + " wall faces lie in units without poisson and biot: there only the margin with total stress held is given");
  if (any_buoyancy) {
    std::string list;
    for (int u : well_units_) list += (list.empty() ? "" : ", ") + m_.unit_names[Z(u)];
    say("  assumed: a CO2 column above depth " + fmt_fixed(M_.contact_depth.si(), 0) + " m in the units of the completions (" + list + ") adds up to equation 12; given apart from the calculated pressure");
  }
  for (auto& c : cases_)
    for (size_t t = 0; t < c.face.size(); ++t)
      for (size_t f = 0; f < nf; ++f) {
        FaultPressure p;
        p.sides = c.name;
        p.fault = m_.fault_names[f];
        p.time = M_.times.si(t);
        for (size_t i = 0; i < face.size(); ++i) {
          const auto& w = m_.walls[i];
          if (w.fault != static_cast<int>(f)) continue;
          const double dp = c.face[t][i];
          double& h = p.highest[w.wall];
          h = std::isfinite(h) ? std::max(h, dp) : dp;
          if (!face[i].ok) continue;
          auto left = [&](double g, double change) {
            const double A[6] = {g, g, 0, 0, 0, 0};
            const int dir = change < 0 ? -1 : 1;
            const auto r = stability::critical_pressure(face[i].S, A, face[i].pp, face[i].normal, mu[f], coh[f], dir);
            return r.first == stability::First::None ? kNaN : std::fabs(r.value()) - std::fabs(change);
          };
          const double a = std::isfinite(face[i].gamma) ? left(face[i].gamma, dp) : kNaN, b = left(0, dp);
          const double before = std::fmin(p.margin, p.margin_held);
          p.margin = std::fmin(p.margin, a);
          p.margin_held = std::fmin(p.margin_held, b);
          if (const double now = std::fmin(a, b); std::isfinite(now) && !(now >= before)) p.where = face[i].mid;
          if (any_buoyancy) p.margin_buoyancy = std::fmin(p.margin_buoyancy, std::fmin(std::isfinite(face[i].gamma) ? left(face[i].gamma, dp + face[i].column) : kNaN, left(0, dp + face[i].column)));
        }
        r_.faults.push_back(p);
      }
  // the largest difference between the walls, where they face each other
  const auto jumps = fem::facing_nodes(fem::wall_points(m_, overlaps_));
  size_t at = 0;
  for (auto& c : cases_)
    for (size_t t = 0; t < c.face.size(); ++t) {
      const size_t base = at;
      for (size_t f = 0; f < nf; ++f) r_.faults[base + f].jump = 0;
      for (auto& j : jumps) {
        double s = 0;
        for (auto& [n, w] : j.weight) s += w * c.flow.at_times[t][Z(n)];
        double& v = r_.faults[base + Z(j.fault)].jump;
        v = std::max(v, std::fabs(s));
      }
      at += nf;
    }
  say("  highest pressure rise on the two walls, largest difference between them, smallest margins (MPa)");
  say("  sides   fault            time (yr)  footwall  hanging w.  difference  margin (path)  margin (held)" + std::string(any_buoyancy ? "  with CO2 column (assumed)" : "") + "  where");
  auto pad = [](std::string s, size_t n, bool right = true) { while (s.size() < n) s = right ? " " + s : s + " "; return s; };
  for (auto& p : r_.faults)
    say("  " + pad(p.sides, 8, false) + pad(p.fault, 16, false) + pad(num(p.time / kYearS), 10) + pad(mpa(p.highest[0]), 10) + pad(mpa(p.highest[1]), 12) + pad(mpa(p.jump), 12) + pad(mpa(p.margin), 15) + pad(mpa(p.margin_held), 15) +
        (any_buoyancy ? pad(mpa(p.margin_buoyancy), 27) : "") + "  " + (std::isfinite(std::fmin(p.margin, p.margin_held)) ? spot(p.where) : "-"));
  // C51: both kinds of side ran; how much it matters at the faults
  for (size_t f = 0; f < nf && cases_.size() == 2; ++f) {
    double most = 0, when = 0;
    for (auto& a : r_.faults)
      for (auto& b : r_.faults)
        if (a.sides == "open" && b.sides == "closed" && a.fault == m_.fault_names[f] && b.fault == a.fault && a.time == b.time)
          for (int w : {0, 1})
            if (const double e = std::fabs(b.highest[w] - a.highest[w]); e >= most) { most = e; when = a.time; }
    check("C51", "open against closed sides", m_.fault_names[f], most / kMPa, 0, "MPa", r_.converged, "largest difference of the highest pressure rise at the fault, after " + num(when / kYearS) + " yr");
  }
}

void Run::write() {
  const fs::path dir = out_ / "simulate";
  fs::create_directories(dir);
  std::string t = "sides,well,time_yr,rate_m3_per_d,pressure_change_mpa,bottom_hole_mpa,at_pressure_limit\n";
  for (auto& c : cases_)
    for (size_t w = 0; w < wells_.size(); ++w) {
      const auto& r = c.flow.wells[w];
      const bool hole = wells_[w].radius > 0;  // without a radius: the pressure of the cells
      for (size_t k = 0; k < r.time.size(); ++k)
        t += c.name + "," + wells_[w].name + "," + fmt_fixed(r.time[k] / kYearS, 6) + "," + fmt_fixed(r.rate[k] * 86400, 3) + "," + fmt_fixed(r.bottom_hole[k] / kMPa, 4) + "," +
             (hole ? cell_text(r.bottom_hole[k] + well_p0_[w], kMPa, 4) : std::string()) + "," + (r.on_limit[k] ? "1" : "0") + "\n";
    }
  write_file(dir / "wells.csv", t);
  if (!m_.fault_names.empty()) {
    t = "sides,fault,time_yr,footwall_change_mpa,hanging_wall_change_mpa,difference_mpa,margin_stress_path_mpa,margin_stress_held_mpa,margin_with_co2_column_mpa,x_m,y_m,depth_m\n";
    for (auto& p : r_.faults) {
      const bool at = std::isfinite(std::fmin(p.margin, p.margin_held));
      t += p.sides + "," + p.fault + "," + fmt_fixed(p.time / kYearS, 6) + "," + cell_text(p.highest[0], kMPa, 4) + "," + cell_text(p.highest[1], kMPa, 4) + "," + cell_text(p.jump, kMPa, 4) + "," +
           cell_text(p.margin, kMPa, 4) + "," + cell_text(p.margin_held, kMPa, 4) + "," + cell_text(p.margin_buoyancy, kMPa, 4) + "," + (at ? fmt_fixed(p.where.x, 1) + "," + fmt_fixed(p.where.y, 1) + "," + fmt_fixed(-p.where.z, 1) : ",,") + "\n";
    }
    write_file(dir / "faults.csv", t);
  }
  // points at a fixed spacing on every fault: the same whatever the mesh, for comparing meshes
  if (M_.fault_points.present && !overlaps_.empty()) {
    const double h = M_.fault_points.si();
    t = "sides,fault,along_m,down_dip_m,x_m,y_m,depth_m,time_yr,footwall_change_mpa,hanging_wall_change_mpa\n";
    std::vector<fem::WallPoint> points;
    std::vector<std::array<double, 2>> uv;
    std::set<std::array<long long, 3>> done;
    for (auto& o : overlaps_) {
      double lo[2] = {1e300, 1e300}, hi[2] = {-1e300, -1e300};
      for (auto& p : o.polygon)
        for (size_t k = 0; k < 2; ++k) { lo[k] = std::min(lo[k], p[k]); hi[k] = std::max(hi[k], p[k]); }
      for (auto i = static_cast<long long>(std::ceil(lo[0] / h)); static_cast<double>(i) * h <= hi[0]; ++i)
        for (auto j = static_cast<long long>(std::ceil(lo[1] / h)); static_cast<double>(j) * h <= hi[1]; ++j) {
          const std::array<double, 2> p{static_cast<double>(i) * h, static_cast<double>(j) * h};
          bool in = !done.count({o.fault, i, j});
          for (size_t k = 0; in && k < o.polygon.size(); ++k) {
            const auto &a = o.polygon[k], &b = o.polygon[(k + 1) % o.polygon.size()];
            in = (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0]) >= 0;
          }
          if (!in) continue;
          done.insert({o.fault, i, j});
          points.push_back(fem::wall_point_at(m_, o, p));
          uv.push_back(p);
        }
    }
    std::vector<size_t> order(points.size());
    for (size_t k = 0; k < order.size(); ++k) order[k] = k;
    std::sort(order.begin(), order.end(), [&](size_t a, size_t b) { return std::tie(points[a].fault, uv[a][0], uv[a][1]) < std::tie(points[b].fault, uv[b][0], uv[b][1]); });
    for (auto& c : cases_)
      for (size_t k : order)
        for (size_t q = 0; q < c.flow.at_times.size(); ++q) {
          const auto& p = points[k];
          double a = 0, b = 0;
          for (size_t i = 0; i < 4; ++i) {
            if (p.node0[i] >= 0) a += p.n0[i] * c.flow.at_times[q][Z(p.node0[i])];
            if (p.node1[i] >= 0) b += p.n1[i] * c.flow.at_times[q][Z(p.node1[i])];
          }
          t += c.name + "," + m_.fault_names[Z(p.fault)] + "," + fmt_fixed(uv[k][0], 0) + "," + fmt_fixed(uv[k][1], 0) + "," + fmt_fixed(p.position.x, 1) + "," + fmt_fixed(p.position.y, 1) + "," + fmt_fixed(-p.position.z, 1) + "," +
               fmt_fixed(M_.times.si(q) / kYearS, 6) + "," + fmt_fixed(a / kMPa, 4) + "," + fmt_fixed(b / kMPa, 4) + "\n";
        }
    write_file(dir / "fault_points.csv", t);
  }
  // meshes with results for ParaView: cells and fault walls per output time, with a time index
  for (auto& c : cases_) {
    std::string pc = "<?xml version=\"1.0\"?>\n<VTKFile type=\"Collection\" version=\"0.1\" byte_order=\"LittleEndian\">\n<Collection>\n", pw = pc;
    for (size_t q = 0; q < c.flow.at_times.size(); ++q) {
      const std::string cells = "cells_" + c.name + "_" + std::to_string(q + 1) + ".vtu", walls = "faults_" + c.name + "_" + std::to_string(q + 1) + ".vtu", yr = fmt_fixed(M_.times.si(q) / kYearS, 6);
      std::vector<double> kh;
      for (auto& k : rock_.k) kh.push_back(k[0] / 9.869233e-16);
      io::write_vtu_cells(m_, dir / cells, {{"pressure_change_Pa", &c.flow.at_times[q], 0}}, {{"permeability_mD", &kh, 9}, {"porosity", &rock_.phi, 4}});
      pc += "<DataSet timestep=\"" + yr + "\" part=\"0\" file=\"" + cells + "\"/>\n";
      if (!m_.walls.empty()) io::write_vtu_walls(m_, dir / walls, {{"pressure_change_Pa", &c.face[q], 0}});
      pw += "<DataSet timestep=\"" + yr + "\" part=\"0\" file=\"" + walls + "\"/>\n";
    }
    const std::string end = "</Collection>\n</VTKFile>\n";
    write_file(dir / ("cells_" + c.name + ".pvd"), pc + end);
    if (!m_.walls.empty()) write_file(dir / ("faults_" + c.name + ".pvd"), pw + end);
  }
}

SimulateResult Run::run() {
  if (!M_.present) throw Error(ErrorCode::InvalidArgument, "the description has no simulate block");
  if (M_.coupling != "none") throw Error(ErrorCode::NotImplemented, "simulate: mechanics (coupling " + M_.coupling + ") is not implemented until part GM-6 (STX-TN-19)");
  if (!o_.restart.empty()) throw Error(ErrorCode::NotImplemented, "simulate: a restart is not implemented yet (STX-TN-19 section 14.1)");
  ensure_new_output_dir(out_);
  say("Stratonix simulation (STX-TN-19)");
  say("model: " + d_.model.name + " " + d_.model.version);
  say("pressures are changes against the state before injection unless stated otherwise; depths are positive down\n");
  const bool good = model();
  if (good) {
    mesh();
    properties();
    wells();
    sides();
    solve();
    faults();
    say("\nChecks");
    text_ += r_.checks.text();
    write();
    write_file(out_ / "simulate_checks.csv", r_.checks.csv());
    if (o_.figures && fig::raster_available()) figures();
  } else {
    say("The model did not pass its checks (checks_report.txt): nothing was simulated.");
  }
  r_.report = text_;
  write_file(out_ / "simulate_report.txt", text_);
  Manifest man = Manifest::from_description(d_, "simulate");
  man.add_outputs(out_);
  man.write(out_ / "manifest.json");
  return std::move(r_);
}

void Run::figures() {
  fig::FigureContext c;
  c.model = model_.get();
  c.model_name = d_.model.name;
  c.model_version = d_.model.version;
  c.title = d_.model.title;
  const fs::path dir = out_ / "figures";
  fs::create_directories(dir);
  auto put = [&](const fig::Figure& f, const std::string& kind, const std::string& name, const std::string& title, const std::string& caption) {
    fig::write_figure(f, dir, fig::figure_basename(c, kind, name), c.model_name + " - " + title, caption, std::string("Evidence basis: ") + basis_label(model_->info().basis) + ".");
  };
  for (size_t w = 0; w < wells_.size(); ++w) {
    std::vector<fig::TimeSeries> top, base;
    for (auto& k : cases_) {
      fig::TimeSeries a{k.name + " sides", {}, {}}, b = a;
      const auto& r = k.flow.wells[w];
      for (size_t i = 0; i < r.time.size(); ++i) {
        a.time.push_back(r.time[i] / kYearS);
        a.value.push_back(r.rate[i] * 86400);
        b.value.push_back(r.bottom_hole[i] / kMPa);
      }
      b.time = a.time;
      top.push_back(std::move(a));
      base.push_back(std::move(b));
    }
    put(fig::time_series_figure(c, "well " + wells_[w].name, "Rate at reservoir conditions and pressure change in the hole", {{"Rate (m3/d)", top}, {"Pressure change (MPa)", base}}), "simulate_well", wells_[w].name,
        "well " + wells_[w].name, "Rate and pressure change against time, with open and closed sides.");
  }
  for (size_t f = 0; f < m_.fault_names.size(); ++f) {
    std::vector<fig::TimeSeries> high, margin;
    for (auto& k : cases_) {
      fig::TimeSeries a{k.name + " sides", {0}, {0}}, b{k.name + " sides, stress path", {}, {}}, h{k.name + " sides, stress held", {}, {}};
      for (auto& p : r_.faults)
        if (p.sides == k.name && p.fault == m_.fault_names[f]) {
          a.time.push_back(p.time / kYearS);
          a.value.push_back(std::fmax(p.highest[0], p.highest[1]) / kMPa);
          if (std::isfinite(p.margin)) { b.time.push_back(p.time / kYearS); b.value.push_back(p.margin / kMPa); }
          if (std::isfinite(p.margin_held)) { h.time.push_back(p.time / kYearS); h.value.push_back(p.margin_held / kMPa); }
        }
      high.push_back(std::move(a));
      if (!b.time.empty()) margin.push_back(std::move(b));
      if (!h.time.empty()) margin.push_back(std::move(h));
    }
    std::vector<fig::TimePanel> panels{{"Highest pressure change (MPa)", high}};
    if (!margin.empty()) panels.push_back({"Smallest margin (MPa)", margin});
    put(fig::time_series_figure(c, "fault " + m_.fault_names[f], "Highest pressure change on the fault and what is left to slip or opening, at the output times", panels), "simulate_fault", m_.fault_names[f],
        "fault " + m_.fault_names[f], "Highest pressure change and smallest margin against time.");
  }
}
}  // namespace

SimulateResult run_simulate(const desc::Description& d, const fs::path& out, const SimulateOptions& o) { return Run(d, out, o).run(); }

}  // namespace stratonix
