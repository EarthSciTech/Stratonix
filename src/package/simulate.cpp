// `stratonix simulate` (STX-TN-19): mesh, rock properties, wells, pressure with open and closed sides, and the
// margins to fault slip along the simple stress path of section 6.5. With mechanics (section 7): the stress before
// injection in balance, its change by the pressure, and the margins from the calculated stress.
#include "stratonix/package/simulate.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <queue>
#include <sstream>
#include <set>

#include "stratonix/checks/manifest.hpp"
#include "stratonix/core/error.hpp"
#include "stratonix/core/units.hpp"
#include "stratonix/core/util.hpp"
#include "stratonix/engines/flow.hpp"
#include "stratonix/engines/fluidprops.hpp"
#include "stratonix/engines/stability.hpp"
#include "stratonix/engines/stressstate.hpp"
#include "stratonix/engines/structure.hpp"
#include "stratonix/engines/thermal.hpp"
#include "stratonix/core/detmath.hpp"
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
constexpr const char* kYieldHead = "  sides   unit             time (yr)  volume at its strength (%)  largest plastic shear strain (1e-6)  largest compaction (1e-6)  where";
struct Rock { std::vector<std::array<double, 3>> k; std::vector<double> phi, storage, fluid, young, poisson, biot, density; };  // storage: equation 6 with 8; fluid: 1/M of equation 17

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
  std::vector<Vec3> across_;           // per cell: across the layers
  std::vector<fem::Layered> layered_;  // per cell, or empty
  bool creeps_ = false;
  std::vector<double> creep_heat_;     // per cell: activation over the gas constant (K); 0: no change with temperature
  std::vector<double> creep_at_;       // per cell: temperature of the rate given (degC)
  std::vector<fem::Creep> creep_given_;
  flow::Heat heat_;                  // with simulate.temperature
  std::vector<double> expansion_;    // per cell
  std::vector<flow::Well> wells_;
  std::vector<double> rho_;          // with simulate.co2, per well: density of CO2 at its first pressure
  std::vector<double> well_p0_;      // initial pressure at the middle of the completion
  std::set<int> well_units_;         // units the completions are in
  std::vector<std::string> notes_;
  std::string text_;                 // the report
  SimulateResult r_;
  struct Case { std::string name; flow::Result flow; std::vector<std::vector<double>> face; };  // face: pressure rise per wall face at every output time
  std::vector<Case> cases_;
  // mechanics
  static constexpr double kBonded = 1e12;  // Pa/m, for bonded faults without stiffnesses of their own
  std::vector<char> salt_;                 // per cell
  geomech::Input mech_;                    // rock, supports and faults; the loads change
  geomech::Plasticity plastic_;            // empty strength: all rock is elastic
  geomech::Start start_;
  std::set<int> restrained_;               // nodes whose false couplings the coupled runs leave out
  std::vector<double> guess_;              // start of the next solution of the rock
  geomech::State state_;                   // keeps the equations between the output times
  struct Moved { std::vector<double> u; std::vector<fem::Stress6> stress, strain; std::vector<geomech::FaultNodeResult> faults; std::vector<double> higher, plastic_strain, compaction; std::vector<char> yields; };  // stress and strain: the change, compression positive; higher: of the walls' pressures over the one used, per fault node
  std::map<std::string, std::vector<Moved>> moved_;  // by the kind of side
  std::map<std::string, std::vector<geomech::Result>> coupled_;  // with two-way coupling: the rock at the output times
  struct Drained { fem::Stress6 stress{}; double pressure = 0; };
  std::vector<fem::WallJump> fault_node_;  // the fault nodes, in the order of the results
  std::vector<geomech::FaultPoint> law_;   // per fault node, before injection
  std::map<std::pair<int, int>, size_t> node_at_;  // fault, node of wall 0: its fault node
  std::vector<char> frictional_;           // per fault of the mesh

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
  void temperature();
  void initial_temperature();
  std::vector<double> cell_warmer(const std::vector<double>& at_nodes) const;
  void warmed();
  // CO2 and brine as separate fluids
  flow::Corey curves(const desc::SimCurvesDesc& q) const;
  void two_fluids();
  /// `name`: of the run, under which its state is kept for a restart; `with`: what the rock has to remember.
  flow::Result fluids(const flow::Input& in, const std::string& name, std::vector<flow::TwoPhaseState>* states = nullptr, const std::function<void(Archive&)>& with = {}) const;
  // restart (STX-TN-20 section 10)
  void restart_check();
  std::string kept(const std::string& name) const;                               // the bytes of the earlier run, or none
  void keep_file(const std::string& name, double time, const std::string& bytes) const;
  double reached_ = 0;                                                           // s: the last output time of the earlier run
  void plume();
  flow::TwoPhaseInput pair_;                   // what does not change from run to run
  flow::Fluid co2_;
  mutable double backward_ = 0;
  mutable std::vector<double> steps_;          // of the last run, and those the next one has to repeat
  std::vector<double> repeat_;
  mutable double parts_ = 0;                   // of the worst gas of a mixture
  mutable int beyond_ = 0;                     // nodes with gas beyond the range of the equations
  mutable std::array<double, 2> balance_{};    // CO2 and brine without account, of the last run
  std::map<std::string, std::vector<flow::TwoPhaseState>> states_;  // by the kind of side, at the output times
  Grid2D footprint(const std::vector<double>& per_cell) const;
  const desc::Param& outline_given() const { return M_.gas.present ? M_.gas.outline : M_.co2.outline; }
  double outline() const { return outline_given().present ? outline_given().si() : 0.01; }
  // any gas (STX-TN-20 section 6)
  void gas_mix();
  fluidprops::Amounts amounts(const std::vector<std::pair<std::string, desc::Param>>& v) const;
  fluidprops::GasState gas_at(const fluidprops::Amounts& y, double pressure, double z) const;  // at the temperature of a height
  double degrees(double z) const { return M_.gas.surface_temperature.si() - M_.gas.temperature_gradient.si() * z; }
  std::string gas_name(const fluidprops::Amounts& y) const;
  const char* gas() const { return M_.gas.present ? "gas" : "CO2"; }
  const char* key() const { return M_.gas.present ? "gas" : "co2"; }
  flow::GasMix mix_;
  double gas_heat_ = 0;                                     // J/m3/K of the gas put in, at the first pressure and temperature
  double brine_compressibility_ = 0, brine_viscosity_ = 0;  // as given, or of the library in the middle of the range
  /// How rock without pressure in it answers a load: stiffness against vertical shortening without sideways strain,
  /// mean stress over change of volume, and equation 11: horizontal total stress per pressure, without sideways strain.
  struct Answer { double column, bulk, path; };
  Answer answer(size_t c) const;
  void layers();
  void rock_laws();
  void creep_rates(const std::vector<double>* warmer, std::vector<fem::Creep>& to) const;
  flow::FaultRock fault_rock(int fault, const Vec3& p, double host) const;
  void solve();
  void faults();
  void initial_stress();
  flow::Result coupled(flow::Input in, const std::string& side);
  void compare_uncoupled(flow::Input in);
  void respond();
  void stability();
  /// Total stress and pore pressure before injection at a point of a cell, compression positive.
  Drained given(size_t cell, const Vec3& x) const;
  Drained before(size_t cell, const Vec3& x) const;
  geomech::FaultPoint fault_law(int fault) const;
  const desc::SimFaultDesc* fault_desc(int fault) const;
  void start_faults();
  /// Sets the pressures of a load, over the nodes; returns what the higher wall adds to the pressure used, per fault node.
  std::vector<double> set_pressure(geomech::Input& in, const std::vector<double>& change) const;
  bool advance(geomech::Input& in, geomech::State& state, const std::vector<double>& from, const std::vector<double>& to, geomech::Result& r, int parts, int& steps) const;
  /// The same between two output times (s), in as many steps as creep needs.
  bool advance(geomech::Input& in, geomech::State& state, const std::vector<double>& from, const std::vector<double>& to, double t0, double t1, geomech::Result& r, int& steps) const;
  void slipped();
  void yielded(const std::string& sides, double time, const std::vector<double>& strain, const std::vector<char>& yields, const std::vector<double>& compaction);
  std::pair<double, double> strength(int fault) const;  // friction coefficient, cohesion
  /// A value of the fault nodes on every wall face: the mean over its corners, and on wall 1 of the faces it meets.
  template <class F> std::vector<double> on_faces(const std::vector<geomech::FaultNodeResult>& r, F value) const {
    std::vector<double> v(m_.walls.size(), 0.0);
    for (size_t i = 0; i < v.size(); ++i) {
      if (m_.walls[i].wall != 0) continue;
      double n = 0;
      for (int k : m_.walls[i].node)
        if (const auto it = node_at_.find({m_.walls[i].fault, k}); it != node_at_.end()) { v[i] += value(r[it->second]); ++n; }
      if (n > 0) v[i] /= n;
    }
    const auto other = face_partner(v);
    for (size_t i = 0; i < v.size(); ++i)
      if (m_.walls[i].wall != 0) v[i] = other[i];
    return v;
  }
  std::vector<double> face_partner(const std::vector<double>& on_faces) const;
  std::vector<std::pair<std::array<double, 2>, fem::WallPoint>> fixed_points() const;
  void write();
  void write_stress(const fs::path& dir);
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
  across_ = geomech::layering(m_, std::vector<char>(m_.cells(), 1));
  layers();
  rock_.biot = fill("biot", "Biot's coefficient", Dimension::Dimensionless, false, elastic(&desc::SimRockDesc::biot, &desc::MechanicsUnitDesc::biot));
  rock_.density = fill("density", "density", Dimension::Density, false, unit_value(&desc::SimRockDesc::density));
  const auto cpp = fill("pore_compressibility", "pore compressibility", Dimension::Compressibility, false, unit_value(&desc::SimRockDesc::pore_compressibility));
  if (M_.gas.present) {
    const auto w = fluidprops::brine(1e7, 313.15, fluidprops::salt_molality(M_.gas.salinity.si()));
    brine_compressibility_ = w.compressibility;
    brine_viscosity_ = w.viscosity;
  } else {
    brine_compressibility_ = M_.compressibility.si();
    brine_viscosity_ = M_.viscosity.si();
  }
  const double cw = brine_compressibility_;
  std::map<std::string, std::array<double, 10>> range;  // for the report: smallest and largest, per unit
  size_t derived = 0;
  for (size_t c = 0; c < nc; ++c) {
    rock_.k.push_back({kh[c], kh[c], kv[c]});
    double pore = rock_.phi[c] * cpp[c];
    if (!std::isfinite(pore)) {
      const double al = rock_.biot[c];
      if (!(std::isfinite(rock_.young[c]) && std::isfinite(rock_.poisson[c]) && std::isfinite(al)))
        throw Error(ErrorCode::Validation, "rule F55: unit '" + m_.unit_names[Z(m_.cell_unit[c])] + "' has no pore_compressibility, and no young, poisson and biot to derive it from", "simulate.units");
      const Answer a = answer(c);
      pore = al * al / a.column + (al - rock_.phi[c]) * (1 - al) / a.bulk;  // equation 8
      ++derived;
    }
    rock_.storage.push_back(rock_.phi[c] * cw + pore);
    if (M_.coupling == "two_way") {
      const double al = rock_.biot[c], K = answer(c).bulk;
      rock_.fluid.push_back(rock_.phi[c] * cw + (al - rock_.phi[c]) * (1 - al) / K);  // equation 17
      if (!(rock_.fluid[c] >= 0)) throw Error(ErrorCode::Validation, "rule F55: unit '" + m_.unit_names[Z(m_.cell_unit[c])] + "' has a Biot coefficient below its porosity", "simulate.units");
    }
    if (!(rock_.storage[c] > 0)) throw Error(ErrorCode::Validation, "rule F55: the storage of unit '" + m_.unit_names[Z(m_.cell_unit[c])] + "' is not positive (Biot's coefficient below the porosity?)", "simulate.units");
    auto [it, first] = range.try_emplace(m_.unit_names[Z(m_.cell_unit[c])], std::array<double, 10>{1e300, -1e300, 1e300, -1e300, 1e300, -1e300, 1e300, -1e300, 0, 0});
    const double v[4] = {kh[c], kv[c], rock_.phi[c], rock_.storage[c]};
    for (size_t q = 0; q < 4; ++q) {
      it->second[2 * q] = std::min(it->second[2 * q], v[q]);
      it->second[2 * q + 1] = std::max(it->second[2 * q + 1], v[q]);
    }
    it->second[8] += 1;
  }
  if (!M_.gas.present) say("  viscosity " + num(M_.viscosity.si() * 1e3) + " mPa.s, compressibility " + num(cw) + " 1/Pa (" + desc::evidence_name(M_.viscosity.evidence) + ", " + desc::evidence_name(M_.compressibility.evidence) + ")");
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
  if (M_.gas.present && M_.temperature) initial_temperature();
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
  if (M_.co2.present) {
    for (size_t k = 0; k < M_.co2.density.values.size(); ++k) {
      co2_.density.push_back(M_.co2.density.si(k));
      co2_.viscosity.push_back(M_.co2.viscosity.si(k));
      co2_.pressure.push_back(M_.co2.pressure.present ? M_.co2.pressure.si(k) : 0.0);
    }
    if (M_.co2.compressibility.present) co2_.compressibility = M_.co2.compressibility.si();
  }
  double rho = M_.injected_density.present ? M_.injected_density.si() : kNaN;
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
    if (M_.two_fluids()) {
      if (!std::isfinite(p0)) throw Error(ErrorCode::Validation, "rule F55: simulate." + std::string(key()) + " needs the pressure before injection: give the stress block with its pore pressure", "stress.pore_pressure_gradient");
      const auto y = M_.gas.present ? amounts(w.gas.empty() ? M_.gas.injected : w.gas) : fluidprops::Amounts{};
      const bool feeds = std::any_of(w.schedule.begin(), w.schedule.end(), [](auto& q) { return q.rate.si() > 0; });
      rho = !M_.gas.present ? flow::density(co2_, p0) : 1;
      if (M_.gas.present && feeds) {
        const auto g = gas_at(y, p0, middle.z);
        rho = g.density;
        if (gas_heat_ == 0) gas_heat_ = g.density * g.heat_capacity;
        say("    puts in " + gas_name(y) + ": " + num(rho) + " kg/m3 at the pressure and temperature of the rock there");
      }
    }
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
    if (M_.two_fluids()) rho_.push_back(rho);
    wells_.push_back(std::move(f));
    well_p0_.push_back(p0);
  }
  if (wells_.empty()) say("  none");
}

/// Nodes on the outer sides: faces of one cell only that stand upright and are no fault wall.
fluidprops::Amounts Run::amounts(const std::vector<std::pair<std::string, desc::Param>>& v) const {
  fluidprops::Amounts y{};
  for (auto& [n, p] : v) y[static_cast<size_t>(fluidprops::gas_named(n))] = p.si();
  return y;
}
std::string Run::gas_name(const fluidprops::Amounts& y) const {
  std::string t;
  for (int g = 0; g < fluidprops::kGases; ++g)
    if (const double v = y[static_cast<size_t>(g)]; v > 0) t += (t.empty() ? "" : ", ") + std::string(fluidprops::name(g)) + (v < 1 ? " " + num(v) : "");
  return t;
}
fluidprops::GasState Run::gas_at(const fluidprops::Amounts& y, double pressure, double z) const {
  const auto& R = fluidprops::kRange;
  double t = 0;
  if (!M_.temperature) t = degrees(z);
  else {  // of the node nearest in height
    double near = 1e300;
    for (size_t i = 0; i < m_.nodes.size(); ++i)
      if (const double d = std::fabs(m_.nodes[i].z - z); d < near) { near = d; t = heat_.initial[i]; }
  }
  return fluidprops::gas(y, std::clamp(pressure, 1e5, R.highest), std::clamp(t + 273.15, R.coldest, R.warmest));
}
/// Salinity, temperature and diffusion for the solver.
void Run::gas_mix() {
  mix_.molality = fluidprops::salt_molality(M_.gas.salinity.si());
  mix_.dissolves = M_.gas.dissolves;
  size_t beyond = 0;
  for (size_t i = 0; i < m_.nodes.size(); ++i) {
    mix_.temperature.push_back(273.15 + (M_.temperature ? heat_.initial[i] : degrees(m_.nodes[i].z)));
    if (mix_.temperature[i] < fluidprops::kRange.coldest || mix_.temperature[i] > fluidprops::kRange.warmest) ++beyond;
  }
  if (beyond) say("  " + std::to_string(beyond) + " nodes lie beyond 0 to 150 degC, where the properties hold; they take those at the limit");
  if (mix_.dissolves && std::any_of(M_.units.begin(), M_.units.end(), [](auto& u) { return u.diffusion.present && u.diffusion.si() > 0; })) {
    std::map<std::string, double> by_unit;
    for (auto& u : M_.units) by_unit[u.unit] = u.diffusion.present ? u.diffusion.si() : 0;
    for (size_t c = 0; c < m_.cells(); ++c) mix_.diffusion.push_back(by_unit[m_.unit_names[Z(m_.cell_unit[c])]]);
  }
  for (auto& w : M_.wells) mix_.injected.push_back(amounts(w.gas.empty() ? M_.gas.injected : w.gas));
  mix_.initial = amounts(M_.gas.initial);
  const bool feeds = std::any_of(M_.wells.begin(), M_.wells.end(), [](auto& w) { return std::any_of(w.schedule.begin(), w.schedule.end(), [](auto& q) { return q.rate.si() > 0; }); });
  if (M_.gas.initial.empty() && !feeds) mix_.initial = amounts(M_.gas.injected);  // wells that only take out: the solver asks for some gas
}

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

Run::Answer Run::answer(size_t c) const {
  const double E = rock_.young[c], nu = rock_.poisson[c], al = rock_.biot[c];
  if (!layered_.empty() && layered_[c].young_across > 0) {
    const auto C = fem::layered_stiffness(E, nu, layered_[c]);
    return {C[2][2], fem::layered_bulk(E, nu, layered_[c]), al * (1 - 0.5 * (C[0][2] + C[1][2]) / C[2][2])};
  }
  const double K = E / (3 * (1 - 2 * nu)), G = E / (2 * (1 + nu));
  return {K + 4.0 / 3.0 * G, K, al * (1 - 2 * nu) / (1 - nu)};
}
/// Stiffness across the layers, and which way the layers lie in every cell.
void Run::layers() {
  std::vector<char> wanted(m_.cells(), 0);
  for (auto& u : M_.units) {
    if (!u.young_across.present) continue;
    layered_.resize(m_.cells());
    for (size_t c = 0; c < m_.cells(); ++c) {
      if (m_.unit_names[Z(m_.cell_unit[c])] != u.unit) continue;
      wanted[c] = 1;
      layered_[c] = {u.young_across.si(), u.poisson_across.si(), u.shear_across.si(), {0, 0, 1}};
      if (const auto why = fem::layered_error(rock_.young[c], rock_.poisson[c], layered_[c]); !why.empty()) throw Error(ErrorCode::Validation, "rule F55: layered unit '" + u.unit + "': " + why, "simulate.units");
    }
  }
  if (layered_.empty()) return;
  const auto& normal = across_;
  std::map<int, double> steep;
  for (size_t c = 0; c < m_.cells(); ++c)
    if (wanted[c]) {
      layered_[c].normal = normal[c];
      double& s = steep.try_emplace(m_.cell_unit[c], 1.0).first->second;
      s = std::min(s, normal[c].z);
    }
  for (auto& u : M_.units)
    if (u.young_across.present)
      for (auto& [k, z] : steep)
        if (m_.unit_names[Z(k)] == u.unit)
          say("  layered: " + u.unit + ", Young's modulus " + num(u.young_across.si() / 1e9) + " GPa across the layers, Poisson's ratio " + num(u.poisson_across.si()) + ", shear stiffness " + num(u.shear_across.si() / 1e9) +
              " GPa; young and poisson hold along them; the layers follow the unit and dip up to " + fmt_fixed(std::acos(std::min(1.0, z)) * 180 / 3.14159265358979323846, 1) + " degrees");
}
/// Strength that falls, compaction and creep (section 9.2).
void Run::rock_laws() {
  if (plastic_.strength.empty()) return;
  for (auto& u : M_.units) {
    auto each = [&](auto f) {
      for (size_t c = 0; c < m_.cells(); ++c)
        if (m_.unit_names[Z(m_.cell_unit[c])] == u.unit) f(c);
    };
    if (u.softening_slip.present) {
      plastic_.softening.resize(m_.cells());
      const double slip = u.softening_slip.si();
      double tight = 1e300, size_there = 0;
      Vec3 where;
      each([&](size_t c) {
        const double size = det_exp(det_log(cell_volume(m_, c)) / 3);
        fem::Softening s{u.ucs_after.present ? u.ucs_after.si() : u.ucs.si(), u.friction_angle_after.present ? u.friction_angle_after.si() : u.friction_angle.si(), fem::softening_strain(slip, size)};
        plastic_.softening[c] = s;
        Vec3 mid;
        for (size_t q = m_.start[c]; q < m_.start[c + 1]; ++q) mid += m_.nodes[Z(m_.cell_nodes[q])] / static_cast<double>(m_.start[c + 1] - m_.start[c]);
        const auto t = plastic_.before(c, mid);
        auto rock = plastic_.strength[c];
        rock.young = rock_.young[c];
        rock.poisson = rock_.poisson[c];
        const double limit = fem::softening_cell_limit(rock, s, slip, std::max(0.0, -std::max({t[0], t[1], t[2]})));
        if (limit / size < tight) { tight = limit / size; size_there = size; where = mid; }
      });
      if (tight < 1)
        throw Error(ErrorCode::Validation, "rule F55: unit '" + u.unit + "' loses its strength over a slip of " + num(slip) + " m; the cells must then be smaller than about " + num(tight * size_there) + " m, and near " + spot(where) + " they measure " + num(size_there) +
                                              " m (cube root of the volume). Larger cells would snap", "simulate.mesh.layers");
      say("  strength of " + u.unit + " falls to UCS " + mpa(u.ucs_after.present ? u.ucs_after.si() : u.ucs.si(), 2) + " MPa and " + num((u.friction_angle_after.present ? u.friction_angle_after.si() : u.friction_angle.si()) * 180 / 3.14159265358979323846) +
          " degrees over " + num(slip) + " m of slip in a shear band one cell wide, whatever the size of the cells");
    }
    if (u.critical_slope.present) {
      plastic_.compacting.resize(m_.cells());
      const bool by_ratio = u.overconsolidation.present;
      each([&](size_t c) { plastic_.compacting[c] = {u.critical_slope.si(), by_ratio ? 0.0 : u.yield_pressure.si(), u.plastic_compressibility.si(), by_ratio ? u.overconsolidation.si() : 0.0}; });
      say("  compacting: " + u.unit + (by_ratio ? ", from " + num(u.overconsolidation.si()) + " times the stress it bears before the change" : ", from a mean effective stress of " + mpa(u.yield_pressure.si(), 2) + " MPa under equal stress") + ", critical slope " +
          num(u.critical_slope.si()) + ", plastic compressibility " + num(u.plastic_compressibility.si()));
    }
    if (u.creep_rate.present) {
      creeps_ = true;
      creep_given_.resize(m_.cells());
      creep_heat_.resize(m_.cells(), 0.0);
      creep_at_.resize(m_.cells(), 0.0);
      each([&](size_t c) {
        if (!salt_[c]) throw Error(ErrorCode::Validation, "rule F55: unit '" + u.unit + "' creeps but does not lie in the salt block; other rock would creep under the stress it starts with", "simulate.units");
        creep_given_[c] = {u.creep_rate.si(), u.creep_stress.si(), u.creep_exponent.si()};
        if (u.creep_activation.present) { creep_heat_[c] = u.creep_activation.si() / 8.31446; creep_at_[c] = u.creep_temperature.si(); }
      });
      say("  creeping: " + u.unit + ", " + num(u.creep_rate.si() * kYearS) + " per year at a shear stress of " + mpa(u.creep_stress.si(), 2) + " MPa, power " + num(u.creep_exponent.si()) +
          (u.creep_activation.present ? ", at " + num(u.creep_temperature.si()) + " degC; faster in warmer salt (activation energy " + num(u.creep_activation.si() / 1e3) + " kJ/mol)" : ""));
    }
  }
  if (creeps_) creep_rates(nullptr, plastic_.creep);
}
/// Creep at the temperature of every cell.
void Run::creep_rates(const std::vector<double>* warmer, std::vector<fem::Creep>& to) const {
  to = creep_given_;
  if (std::none_of(creep_heat_.begin(), creep_heat_.end(), [](double v) { return v > 0; })) return;
  const auto start = cell_warmer(heat_.initial), change = warmer ? cell_warmer(*warmer) : std::vector<double>(to.size(), 0.0);
  for (size_t c = 0; c < to.size(); ++c)
    if (creep_heat_[c] > 0) to[c].rate *= det_exp(creep_heat_[c] * (1 / (creep_at_[c] + 273.15) - 1 / (start[c] + change[c] + 273.15)));
}
/// The temperature of every node before injection, once.
void Run::initial_temperature() {
  if (!heat_.initial.empty()) return;
  heat_.initial.assign(m_.nodes.size(), 0.0);
  if (M_.temperature_from_heat) {
    // the present profile of the heat block, in columns on a grid, linear in between
    const auto* st = static_cast<const Structure*>(model_->capability("structure"));
    if (!st) throw Error(ErrorCode::Validation, "rule F55: the heat block's columns need a model with a burial history", "simulate.temperature.from");
    ThermalColumnSpec ts;
    ts.t_surface = d_.heat.surface_temperature.si();
    ts.q_base = d_.heat.basal_heat_flow.si();
    for (auto& [a, q] : d_.heat.history) ts.q_history.push_back({a.si(), q.si()});
    ts.k_water = d_.heat.water_conductivity.si();
    if (d_.heat.column_depth.present) ts.column_depth = d_.heat.column_depth.si();
    const auto& info = model_->info();
    ts.props.conductivity.assign(info.units.size(), kNaN);
    ts.props.heat_production.assign(info.units.size(), kNaN);
    ts.props.perm_law.assign(info.units.size(), 0);
    ts.props.k0 = ts.props.b = ts.props.phi0 = std::vector<double>(info.units.size(), kNaN);
    for (auto& u : d_.heat.units)
      for (size_t k = 0; k < info.units.size(); ++k)
        if (info.units[k].name == u.unit) { ts.props.conductivity[k] = u.conductivity.si(); ts.props.heat_production[k] = u.heat_production.si(); }
    constexpr int side = 5;
    std::vector<ThermalHistory> column(side * side);
    const auto& D = info.domain;
    parallel_for(column.size(), 1, [&](size_t a, size_t b) {
      for (size_t k = a; k < b; ++k) column[k] = thermal_history(*st, ts, D.x0 + D.sx * static_cast<double>(k % side) / (side - 1), D.y0 + D.sy * static_cast<double>(k / side) / (side - 1));
    });
    auto at = [&](const ThermalHistory& h, double depth) {
      const auto &z = h.present_depth, &t = h.present_temperature;
      if (z.size() < 2) throw Error(ErrorCode::Validation, "rule F55: the heat block gives no present temperature", "heat");
      size_t k = static_cast<size_t>(std::upper_bound(z.begin(), z.end(), depth) - z.begin());
      k = std::clamp<size_t>(k, 1, z.size() - 1);
      return t[k - 1] + (t[k] - t[k - 1]) * (depth - z[k - 1]) / (z[k] - z[k - 1]);
    };
    for (size_t i = 0; i < m_.nodes.size(); ++i) {
      const Vec3& p = m_.nodes[i];
      const double u = std::clamp((p.x - D.x0) / D.sx, 0.0, 1.0) * (side - 1), v = std::clamp((p.y - D.y0) / D.sy, 0.0, 1.0) * (side - 1);
      const int a = std::min(side - 2, static_cast<int>(u)), b = std::min(side - 2, static_cast<int>(v));
      const double s = u - a, t = v - b;
      const size_t k = Z(b * side + a);
      heat_.initial[i] = (1 - t) * ((1 - s) * at(column[k], -p.z) + s * at(column[k + 1], -p.z)) + t * ((1 - s) * at(column[k + side], -p.z) + s * at(column[k + side + 1], -p.z));
    }
  } else {
    for (size_t i = 0; i < m_.nodes.size(); ++i) heat_.initial[i] = M_.surface_temperature.si() - M_.temperature_gradient.si() * m_.nodes[i].z;
  }
}
/// Heat: properties of the rock, and the temperature before injection.
void Run::temperature() {
  if (!M_.temperature) return;
  std::map<std::string, const desc::SimRockDesc*> by_unit;
  for (auto& u : M_.units) by_unit[u.unit] = &u;
  for (size_t c = 0; c < m_.cells(); ++c) {
    const auto& u = *by_unit.at(m_.unit_names[Z(m_.cell_unit[c])]);
    heat_.capacity.push_back(u.heat_capacity.si());
    heat_.conductivity.push_back(u.conductivity.si());
    expansion_.push_back(u.thermal_expansion.present ? u.thermal_expansion.si() : 0.0);
  }
  if (M_.gas.present) {
    const auto w = fluidprops::brine(1e7, 313.15, fluidprops::salt_molality(M_.gas.salinity.si()));
    heat_.fluid_capacity = w.density * w.heat_capacity;
    heat_.gas_capacity = gas_heat_;
  } else {
    heat_.fluid_capacity = M_.fluid_heat_capacity.si();
    if (M_.co2.present) heat_.gas_capacity = M_.co2.heat_capacity.si();
  }
  heat_.injected.clear();
  for (auto& w : M_.wells) heat_.injected.push_back(w.temperature.present ? w.temperature.si() : 0.0);
  initial_temperature();
  say("\nTemperature");
  if (M_.temperature_from_heat) say("  before injection: the present temperature of the heat block");
  else say("  before injection: " + num(M_.surface_temperature.si()) + " degC at depth 0, " + num(1e3 * M_.temperature_gradient.si()) + " K/km");
  say("  the change is solved: conduction, and heat carried by the flow (upwind); pressure does not depend on temperature");
  for (size_t w = 0; w < wells_.size(); ++w) {
    double mean = 0;
    for (size_t i = 0; i < wells_[w].nodes.size(); ++i) mean += wells_[w].share[i] * heat_.initial[Z(wells_[w].nodes[i])];
    if (M_.wells[w].temperature.present) say("  well " + wells_[w].name + ": fluid of " + num(heat_.injected[w]) + " degC into rock of " + num(mean) + " degC");
  }
}
std::vector<double> Run::cell_warmer(const std::vector<double>& t) const {
  std::vector<double> r(m_.cells(), 0.0);
  for (size_t c = 0; c < r.size(); ++c)
    for (size_t q = m_.start[c]; q < m_.start[c + 1]; ++q) r[c] += t[Z(m_.cell_nodes[q])] / static_cast<double>(m_.start[c + 1] - m_.start[c]);
  return r;
}

flow::Corey Run::curves(const desc::SimCurvesDesc& q) const {
  const desc::SimCurvesDesc* from = nullptr;
  for (auto& u : M_.units)
    if (!q.like.empty() && u.unit == q.like) from = &u.curves;
  auto value = [&](desc::Param desc::SimCurvesDesc::*p) { return (q.*p).present ? (q.*p).si() : from && (from->*p).present ? (from->*p).si() : 0.0; };
  auto list = [](const desc::Param& p) {
    std::vector<double> v;
    for (size_t k = 0; k < p.values.size() && p.present; ++k) v.push_back(p.si(k));
    return v;
  };
  using C = desc::SimCurvesDesc;
  flow::Corey r;
  r.residual_gas = value(&C::residual_co2);
  r.entry_pressure = value(&C::entry_pressure);
  if (const C* t = q.table_co2.present ? &q : from && from->table_co2.present ? from : nullptr) {
    r.gas = list(t->table_co2);
    r.water_permeability = list(t->table_water_permeability);
    r.gas_permeability = list(t->table_co2_permeability);
    r.capillary = list(t->table_capillary);
    if (q.entry_pressure.present && !r.capillary.empty() && r.capillary[0] > 0)  // the same shape from another entry pressure
      for (double& v : r.capillary) v *= q.entry_pressure.si() / r.capillary[0];
    return r;
  }
  r.residual_water = value(&C::residual_water);
  r.exponent_water = value(&C::water_exponent);
  r.exponent_gas = value(&C::co2_exponent);
  r.end_gas = value(&C::co2_end_point);
  if (q.pore_index.present || !q.van_genuchten.present) r.pore_index = value(&C::pore_index);
  if (!(r.pore_index > 0)) r.van_genuchten = value(&C::van_genuchten);
  return r;
}
/// CO2 and brine (section 9.4): curves, fluids and the state before injection.
void Run::two_fluids() {
  flow::TwoPhaseInput& t = pair_;
  std::map<std::string, int> number;
  for (auto& u : M_.units) { number[u.unit] = static_cast<int>(t.curves.size()); t.curves.push_back(curves(u.curves)); }
  for (size_t c = 0; c < m_.cells(); ++c) {
    const auto it = number.find(m_.unit_names[Z(m_.cell_unit[c])]);
    if (it == number.end()) throw Error(ErrorCode::Validation, "rule F55: unit '" + m_.unit_names[Z(m_.cell_unit[c])] + "' has no curves", "simulate.units");
    t.rock.push_back(it->second);
  }
  for (size_t f = 0; f < m_.fault_names.size(); ++f) {
    const auto* q = fault_desc(static_cast<int>(f));
    if (!q || !q->curves.present) throw Error(ErrorCode::Validation, "rule F55: fault '" + m_.fault_names[f] + "' needs the entry pressure of its rock (curves)", "simulate.faults");
    t.fault_curves.push_back(curves(q->curves));
  }
  if (M_.gas.present) {
    gas_mix();
    t.mix = &mix_;
  } else {
    t.gas = co2_;
    t.water.density = {M_.density.si()};
    t.water.viscosity = {M_.viscosity.si()};
    t.water.compressibility = M_.compressibility.si();
  }
  t.gravity = kGravity;
  if (const auto& q = M_.gas.present ? M_.gas.saturation_change : M_.co2.saturation_change; q.present) t.change = q.si();
  t.porosity = rock_.phi;
  // the pressure before injection
  std::vector<int> cell(m_.nodes.size(), -1);
  for (size_t c = 0; c < m_.cells(); ++c)
    for (size_t q = m_.start[c]; q < m_.start[c + 1]; ++q)
      if (cell[Z(m_.cell_nodes[q])] < 0) cell[Z(m_.cell_nodes[q])] = static_cast<int>(c);
  auto before = [&](size_t c, double z) {
    double s[6], p = kNaN;
    repr::stress_at(stress_, model_unit_[Z(m_.cell_unit[c])], -z, s, p);
    if (!std::isfinite(p)) throw Error(ErrorCode::Validation, "rule F55: the stress block gives no pore pressure in unit '" + m_.unit_names[Z(m_.cell_unit[c])] + "'", "stress.pore_pressure_gradient");
    return p;
  };
  double middle = 0;
  for (size_t i = 0; i < m_.nodes.size(); ++i) { t.initial.push_back(before(Z(cell[i]), m_.nodes[i].z)); middle += t.initial[i] / static_cast<double>(m_.nodes.size()); }
  if (!M_.gas.present) t.water.pressure = {middle};
  say("  " + std::string(gas()) + " and brine as separate fluids: node-centred volumes, mobility of the node the fluid comes from, pressure and saturation solved together; steps follow the change of saturation, about " + num(t.change) + " at most");
  if (M_.gas.present) {
    fluidprops::Amounts any = amounts(M_.gas.initial.empty() ? M_.gas.injected : M_.gas.initial);
    if (std::all_of(any.begin(), any.end(), [](double v) { return v == 0; }))
      for (auto& y : mix_.injected)
        if (std::any_of(y.begin(), y.end(), [](double v) { return v > 0; })) { any = y; break; }
    double low = 1e300, high = 0, cold = 1e300, warm = -1e300;
    for (size_t i = 0; i < m_.nodes.size(); ++i) {
      low = std::min(low, t.initial[i]); high = std::max(high, t.initial[i]);
      cold = std::min(cold, mix_.temperature[i]); warm = std::max(warm, mix_.temperature[i]);
    }
    const auto& R = fluidprops::kRange;
    const double p = std::clamp(middle, R.lowest, R.highest), k = std::clamp(0.5 * (cold + warm), R.coldest, R.warmest);
    const auto g = fluidprops::gas(any, p, k);
    const auto w = fluidprops::brine(p, k, mix_.molality);
    const auto b = fluidprops::dissolve(any, g, p, k, mix_.molality);
    double kg = 0;
    for (int q = 0; q < fluidprops::kGases; ++q) kg += b.dissolved[Z(q)] * fluidprops::molar_mass(q);
    say("  properties by temperature, pressure, salinity and composition (STX-TN-20): " + mpa(low, 1) + " to " + mpa(high, 1) + " MPa, " + fmt_fixed(cold - 273.15, 1) + " to " + fmt_fixed(warm - 273.15, 1) + " degC, " + num(M_.gas.salinity.si()) + " kg of salt per kg of brine");
    say("  for example at " + mpa(p, 1) + " MPa and " + fmt_fixed(k - 273.15, 1) + " degC: " + gas_name(any) + " " + fmt_fixed(g.density, 1) + " kg/m3, " + fmt_fixed(1e6 * g.viscosity, 1) + " uPa.s; brine " + fmt_fixed(w.density, 1) + " kg/m3, " + fmt_fixed(1e3 * w.viscosity, 3) + " mPa.s" +
        (mix_.dissolves ? ", which can hold " + num(1e3 * kg) + " g of gas per kg of water" : ""));
    say(std::string("  gas ") + (mix_.dissolves ? "dissolves in the brine, at every node as much as the brine can hold there" : "does not dissolve in the brine") + (mix_.diffusion.empty() ? "" : ", and diffuses through it") + "; water in the gas is left out");
  } else
  say("  CO2: density " + num(flow::density(co2_, co2_.pressure.front())) + (co2_.pressure.size() > 1 ? " to " + num(co2_.density.back()) + " kg/m3 by a table of " + std::to_string(co2_.pressure.size()) + " pressures" : " kg/m3") + "; brine " + num(M_.density.si()) + " kg/m3 (" + desc::evidence_name(M_.co2.density.evidence) + ", " +
      desc::evidence_name(M_.density.evidence) + "). CO2 does not dissolve in the brine");
  for (auto& u : M_.units) {
    const auto& q = t.curves[Z(number[u.unit])];
    if (q.gas.empty())
      say("  " + u.unit + ": entry pressure " + mpa(q.entry_pressure, 4) + " MPa, residual water " + num(q.residual_water) + ", " + gas() + " trapped at most " + num(q.residual_gas));
    else say("  " + u.unit + ": curves from a table of " + std::to_string(q.gas.size()) + " saturations" + (q.capillary.empty() ? "" : ", entry pressure " + mpa(q.capillary[0], 4) + " MPa"));
  }
  for (size_t f = 0; f < t.fault_curves.size(); ++f) say("  fault " + m_.fault_names[f] + ": entry pressure of the fault rock " + mpa(t.fault_curves[f].gas.empty() ? t.fault_curves[f].entry_pressure : t.fault_curves[f].capillary.at(0), 4) + " MPa");
  const auto& contacts = M_.gas.present ? M_.gas.contacts : M_.co2.contacts;
  if (contacts.empty()) { say("  before injection: brine alone"); return; }
  t.initial_gas.assign(m_.nodes.size(), 0.0);
  auto heavy = [&](double p, double z) { return M_.gas.present ? gas_at(mix_.initial, p, z).density : flow::density(co2_, p); };
  for (auto& q : contacts) {
    const double level = -q.depth.si();
    size_t there = 0;
    double top = -1e300;
    for (size_t c = 0; c < m_.cells(); ++c) {
      if (m_.unit_names[Z(m_.cell_unit[c])] != q.unit) continue;
      const double base = before(c, level);
      for (size_t k = m_.start[c]; k < m_.start[c + 1]; ++k) {
        const size_t i = Z(m_.cell_nodes[k]);
        const double z = m_.nodes[i].z;
        if (z <= level) continue;
        double p = base;  // of the CO2 at rest, from the free water level up
        const int n = 1 + static_cast<int>((z - level) / 10);
        for (int s = 0; s < n; ++s) {  // by the density half way up each piece
          const double h = (z - level) / n, at = level + (s + 0.5) * h;
          p -= heavy(p - 0.5 * h * kGravity * heavy(p, at), at) * kGravity * h;
        }
        t.initial_gas[i] = std::max(t.initial_gas[i], flow::gas_saturation(t.curves[Z(t.rock[c])], p - t.initial[i]));
        if (t.initial_gas[i] > outline()) { ++there; top = std::max(top, z); }
      }
    }
    say("  before injection: " + (M_.gas.present ? gas_name(mix_.initial) : std::string("CO2")) + " at rest in " + q.unit + " above the free water level at depth " + fmt_fixed(-level, 1) + " m" + (there ? ", up to depth " + fmt_fixed(-top, 1) + " m" : ": no part of the unit lies high enough"));
  }
}
/// The pressure run: with one fluid as given; with two, its answer in the same form, pressures being the mean of the
/// two fluids by saturation, which is what the rock feels.
flow::Result Run::fluids(const flow::Input& in, const std::string& name, std::vector<flow::TwoPhaseState>* states, const std::function<void(Archive&)>& with) const {
  flow::Checkpoint point;
  point.from = kept(name);
  point.save = [&](double time, const std::string& bytes) { keep_file(name, time, bytes); };
  point.with = with;
  if (!M_.two_fluids()) {
    flow::Input one = in;
    one.checkpoint = &point;
    return flow::run(one);
  }
  flow::TwoPhaseInput t = pair_;
  t.mesh = in.mesh;
  t.overlaps = in.overlaps;
  t.permeability = in.permeability;
  t.across = in.across;
  for (size_t c = 0; c < m_.cells(); ++c) t.storage.push_back(std::max(0.0, in.storage[c] - rock_.phi[c] * brine_compressibility_));
  t.fault_rock = in.fault_rock;
  t.wells = in.wells;
  for (size_t w = 0; w < t.wells.size(); ++w)
    for (auto& p : t.wells[w].schedule)
      if (p.rate > 0) p.rate *= rho_[w];
  for (auto& [i, v] : in.fixed) { (void)v; t.fixed.push_back({i, t.initial[Z(i)]}); }
  t.end = in.end;
  t.first_step = in.first_step;
  t.output_times = in.output_times;
  t.exchange = in.exchange;
  if (in.exchange)
    for (size_t c = 0; c < m_.cells(); ++c) t.opens.push_back(rock_.biot[c] * rock_.biot[c] / answer(c).column);
  t.steps = repeat_;
  t.heat = in.heat;
  t.checkpoint = &point;
  auto a = flow::run_two_phase(t);
  flow::Result r;
  r.converged = a.converged;
  r.steps = a.steps;
  r.iterations = a.linear_iterations;
  r.exchanges = a.exchanges;
  r.most_exchanges = a.most_exchanges;
  r.coldest = a.coldest;
  r.warmest = a.warmest;
  r.wells = a.wells;
  for (size_t w = 0; w < r.wells.size(); ++w)
    for (double& q : r.wells[w].rate)
      if (q > 0) q /= rho_[w];
  for (auto& s : a.at_times) {
    for (double v : s.change) { r.lowest = std::min(r.lowest, v); r.highest = std::max(r.highest, v); }
    r.at_times.push_back(s.change);
    if (in.heat) r.warmer.push_back(s.warmer);
  }
  if (!r.at_times.empty()) r.pressure = r.at_times.back();
  balance_ = {a.balance_gas, a.balance_water};
  parts_ = a.balance_parts;
  beyond_ = a.beyond;
  backward_ = a.backward;
  steps_ = a.step_ends;
  if (states) *states = std::move(a.at_times);
  return r;
}
/// Where the CO2 is.
void Run::plume() {
  if (!M_.two_fluids()) return;
  auto pad = [](std::string s, size_t n) { while (s.size() < n) s = " " + s; return s; };
  const bool mixed = M_.gas.present;
  const std::string G = gas();
  say("\n" + std::string(mixed ? "Gas" : "CO2"));
  if (backward_ > 1e-3) say("  " + num(100 * backward_) + " % of the conductances are negative, which poor cells cause; they are left out where there is " + G + ", because they would push it against its potential");
  say("  plume: cells with a " + G + " saturation above " + num(outline()) + (outline_given().present ? "" : " (simulate." + std::string(key()) + ".outline is not given)"));
  say(std::string("  sides   time (yr)  put in (Mt)  can move (Mt)  trapped (Mt)") + (mixed ? "  dissolved (Mt)" : "") + "  out of the sides (Mt)  taken out (Mt)  plume (km2)  farthest from a well (m)  top at depth (m)");
  std::vector<double> height(m_.cells()), reach(m_.cells(), 0.0);
  for (size_t c = 0; c < m_.cells(); ++c) {
    double top = -1e300;
    for (size_t q = m_.start[c]; q < m_.start[c + 1]; ++q) {
      const Vec3& v = m_.nodes[Z(m_.cell_nodes[q])];
      top = std::max(top, v.z);
      double near = 1e300;
      for (auto& w : wells_)
        for (int k : w.nodes) near = std::min(near, std::hypot(v.x - m_.nodes[Z(k)].x, v.y - m_.nodes[Z(k)].y));
      if (near < 1e299) reach[c] = std::max(reach[c], near);
    }
    height[c] = top;
  }
  for (auto& k : cases_) {
    const auto& states = states_[k.name];
    for (size_t t = 0; t < states.size(); ++t) {
      const auto& s = states[t];
      Plume q;
      q.sides = k.name;
      q.time = s.time;
      q.injected = s.injected;
      q.trapped = s.trapped;
      q.dissolved = s.dissolved;
      q.free = s.in_place - s.trapped - s.dissolved;
      if (mixed)
        for (int g = 0; g < fluidprops::kGases; ++g) {
          const auto& a = s.part[Z(g)];
          if (mix_.initial[Z(g)] > 0 || std::any_of(mix_.injected.begin(), mix_.injected.end(), [&](auto& y) { return y[Z(g)] > 0; })) q.parts.push_back({fluidprops::name(g), a.injected, a.free, a.trapped, a.dissolved, a.outflow, a.produced});
        }
      q.outflow = s.outflow;
      q.produced = s.produced;
      std::map<std::string, double> unit;
      for (size_t c = 0; c < m_.cells(); ++c) {
        unit[m_.unit_names[Z(m_.cell_unit[c])]] += s.cell_free[c] + s.cell_trapped[c] + (mixed ? s.cell_dissolved[c] : 0);
        if (!(s.cell_gas[c] > outline())) continue;
        q.reach = std::max(q.reach, reach[c]);
        q.top = std::fmin(q.top, -height[c]);
      }
      const Grid2D map = footprint(s.cell_gas);
      for (double v : map.v)
        if (v > outline()) q.area += map.spec.dx * map.spec.dy;
      q.in_unit.assign(unit.begin(), unit.end());
      for (size_t f = 0; f < m_.fault_names.size(); ++f) q.through_fault.push_back({m_.fault_names[f], s.through_fault[f]});
      say("  " + k.name + std::string(k.name.size() < 8 ? 8 - k.name.size() : 0, ' ') + pad(num(q.time / kYearS), 9) + pad(fmt_fixed(1e-9 * q.injected, 4), 13) + pad(fmt_fixed(1e-9 * q.free, 4), 15) + pad(fmt_fixed(1e-9 * q.trapped, 4), 14) + (mixed ? pad(fmt_fixed(1e-9 * q.dissolved, 4), 16) : std::string()) + pad(fmt_fixed(1e-9 * q.outflow, 4), 23) +
          pad(fmt_fixed(1e-9 * q.produced, 4), 16) + pad(fmt_fixed(1e-6 * q.area, 3), 13) + pad(fmt_fixed(q.reach, 0), 26) + pad(std::isfinite(q.top) ? fmt_fixed(q.top, 1) : "-", 18));
      r_.plume.push_back(std::move(q));
    }
  }
  say(std::string("  in the units and through the faults") + (mixed ? ", and every gas of a mixture" : "") + ": simulate/" + key() + ".csv");
  for (auto& q : r_.plume)
    if (q.time == M_.times.si(M_.times.values.size() - 1)) {
      std::string line;
      for (auto& [u, v] : q.in_unit)
        if (v > 1e-6 * std::max(q.free + q.trapped + q.dissolved, 1.0)) line += (line.empty() ? "" : ", ") + u + " " + fmt_fixed(1e-9 * v, 4);
      for (auto& [f, v] : q.through_fault) line += "; through fault " + f + " " + fmt_fixed(1e-9 * v, 4);
      say("  " + q.sides + " sides, after " + num(q.time / kYearS) + " yr (Mt): " + (line.empty() ? "none" : line));
      if (q.parts.size() > 1)
        for (auto& g : q.parts)
          say("    " + g.gas + " (Mt): put in " + fmt_fixed(1e-9 * g.injected, 4) + ", can move " + fmt_fixed(1e-9 * g.free, 4) + ", trapped " + fmt_fixed(1e-9 * g.trapped, 4) + ", dissolved " + fmt_fixed(1e-9 * g.dissolved, 4) + ", out of the sides " + fmt_fixed(1e-9 * g.outflow, 4) + ", taken out " + fmt_fixed(1e-9 * g.produced, 4));
    }
}
/// The largest value of all cells above and below every point of a map (NaN outside the mesh).
Grid2D Run::footprint(const std::vector<double>& per_cell) const {
  double x0 = 1e300, x1 = -1e300, y0 = 1e300, y1 = -1e300;
  const auto& D = model_->info().domain;
  x0 = D.x0; x1 = D.x0 + D.sx; y0 = D.y0; y1 = D.y0 + D.sy;
  for (size_t c = 0; c < m_.cells(); ++c)  // the model, and as much of the rock around it as the plume reaches
    if (per_cell[c] > outline())
      for (size_t q = m_.start[c]; q < m_.start[c + 1]; ++q) {
        const Vec3& v = m_.nodes[Z(m_.cell_nodes[q])];
        x0 = std::min(x0, v.x); x1 = std::max(x1, v.x); y0 = std::min(y0, v.y); y1 = std::max(y1, v.y);
      }
  const double step = std::max(x1 - x0, y1 - y0) / 300;
  GridSpec g;
  g.dx = g.dy = step;
  g.nx = static_cast<size_t>(std::ceil((x1 - x0) / step)) + 3;
  g.ny = static_cast<size_t>(std::ceil((y1 - y0) / step)) + 3;
  g.x0 = x0 - 0.75 * step;
  g.y0 = y0 - 0.75 * step;
  Grid2D map(g, 0.0);
  for (size_t c = 0; c < m_.cells(); ++c) {
    if (!(per_cell[c] > 0)) continue;
    // every face of the cell, seen from above
    for (auto& f : cell_faces(m_.type[c]))
      for (size_t k = 1; k + 1 < f.size(); ++k) {
        const Vec3 &a = m_.nodes[Z(m_.cell_nodes[m_.start[c] + Z(f[0])])], &b = m_.nodes[Z(m_.cell_nodes[m_.start[c] + Z(f[k])])], &d = m_.nodes[Z(m_.cell_nodes[m_.start[c] + Z(f[k + 1])])];
        const double twice = (b.x - a.x) * (d.y - a.y) - (d.x - a.x) * (b.y - a.y);
        if (!(std::fabs(twice) > 1e-9 * step * step)) continue;
        const auto from = [&](double lo, double at, double n) { return static_cast<size_t>(std::clamp(std::floor((lo - at) / step), 0.0, n)); };
        const size_t i0 = from(std::min({a.x, b.x, d.x}), g.x0, static_cast<double>(g.nx - 1)), i1 = from(std::max({a.x, b.x, d.x}), g.x0 - step, static_cast<double>(g.nx - 1));
        const size_t j0 = from(std::min({a.y, b.y, d.y}), g.y0, static_cast<double>(g.ny - 1)), j1 = from(std::max({a.y, b.y, d.y}), g.y0 - step, static_cast<double>(g.ny - 1));
        for (size_t j = j0; j <= j1; ++j)
          for (size_t i = i0; i <= i1; ++i) {
            const double x = g.x0 + step * static_cast<double>(i), y = g.y0 + step * static_cast<double>(j);
            const double u = ((x - a.x) * (d.y - a.y) - (d.x - a.x) * (y - a.y)) / twice, v = ((b.x - a.x) * (y - a.y) - (x - a.x) * (b.y - a.y)) / twice;
            if (u >= -1e-9 && v >= -1e-9 && u + v <= 1 + 1e-9) map.at(i, j) = std::max(map.at(i, j), per_cell[c]);
          }
      }
  }
  return map;
}
/// How far the change of temperature went.
void Run::warmed() {
  if (!M_.temperature) return;
  auto pad = [](std::string s, size_t n) { while (s.size() < n) s = " " + s; return s; };
  say("\nTemperature during injection");
  say("  sides   time (yr)  coldest, warmest change (K)  volume changed by more than 1 K (million m3)");
  for (auto& c : cases_)
    for (size_t t = 0; t < c.flow.warmer.size(); ++t) {
      Warmed w;
      w.sides = c.name;
      w.time = M_.times.si(t);
      for (double v : c.flow.warmer[t]) { w.coldest = std::min(w.coldest, v); w.warmest = std::max(w.warmest, v); }
      const auto mean = cell_warmer(c.flow.warmer[t]);
      for (size_t k = 0; k < mean.size(); ++k)
        if (std::fabs(mean[k]) > 1) w.volume += cell_volume(m_, k);
      say("  " + c.name + std::string(c.name.size() < 8 ? 8 - c.name.size() : 0, ' ') + pad(num(w.time / kYearS), 9) + pad(fmt_fixed(w.coldest, 2) + ", " + fmt_fixed(w.warmest, 2), 29) + pad(fmt_fixed(1e-6 * w.volume, 3), 46));
      r_.warmed.push_back(w);
    }
}

void Run::solve() {
  flow::Input in;
  in.mesh = &m_;
  in.overlaps = &overlaps_;
  in.permeability = rock_.k;
  in.across = across_;
  in.storage = rock_.storage;
  in.viscosity = brine_viscosity_;
  in.wells = wells_;
  if (M_.temperature) in.heat = &heat_;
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
  if (!M_.two_fluids()) say("  linear shape functions, storage on the diagonal, backward Euler; steps from " + num(in.first_step / 3600) + " h, each 1.2 times the last, restarted when a schedule changes");
  const bool two_way = M_.coupling == "two_way";
  if (M_.two_fluids()) two_fluids();
  if (two_way)
    say("  two-way coupling: the pores open as the rock is strained; pressure and rock are solved in turn in every step until they agree (fixed stress, equations 17 and 18), with the term of White and Borja (2008) against "
        "false oscillations in rock that hardly drains (equation 19). pore_compressibility is not used");
  say("  top and base closed; the outer sides (" + std::to_string(sides_.size()) + " nodes) once held at the initial pressure (open) and once closed");
  r_.converged = true;
  for (const char* side : {"open", "closed"}) {
    in.fixed.clear();
    if (std::string(side) == "open")
      for (int n : sides_) in.fixed.push_back({n, 0.0});
    Case c;
    c.name = side;
    c.flow = two_way ? coupled(in, side) : fluids(in, side, &states_[side]);
    const auto& r = c.flow;
    const bool done = r.converged && r.at_times.size() == in.output_times.size();
    r_.converged = r_.converged && done;
    say("  " + c.name + ": " + std::to_string(r.steps) + " steps, " + std::to_string(r.iterations) + " iterations of the linear solver, pressure change " + mpa(r.lowest) + " to " + mpa(r.highest) + " MPa" +
        (r.limited ? "; false undershoots of the elements removed in " + std::to_string(r.limited) + " steps" : "") +
        (in.heat ? "; temperature change " + fmt_fixed(r.coldest, 1) + " to " + fmt_fixed(r.warmest, 1) + " K" : "") +
        (two_way ? "; the rock solved " + std::to_string(r.exchanges) + " times, at most " + std::to_string(r.most_exchanges) + " times in a step" : ""));
    if (M_.two_fluids()) {
      check("C49", std::string(gas()) + " balance", c.name + " sides", balance_[0], 1e-6, "share", balance_[0] <= 1e-6, std::string(gas()) + " without account over what was there and what was put in");
      if (M_.gas.present) {
        check("C49", "balance of every gas", c.name + " sides", parts_, 1e-6, "share", parts_ <= 1e-6, "of the worst gas of the mixture");
        if (beyond_) say("    " + std::to_string(beyond_) + " nodes with gas lay beyond 0 to 150 degC or 0.01 to 70 MPa, where the properties hold; they took those at the limit");
      }
      check("C49", "brine balance", c.name + " sides", balance_[1], 1e-6, "share", balance_[1] <= 1e-6, "brine without account over what was there");
    }
    double in_volume = 0;
    for (auto& w : r.wells)
      for (size_t k = 0; k < w.time.size(); ++k) in_volume += std::fabs(w.rate[k]) * (w.time[k] - (k ? w.time[k - 1] : 0));
    const double left = r.injected - r.stored - r.outflow, share = in_volume > 0 ? std::fabs(left) / in_volume : std::fabs(left);
    if (!M_.two_fluids()) check("C49", "volume balance", c.name + " sides", share, 1e-6, "share", share <= 1e-6,
          "injected " + num(r.injected) + " m3 = stored " + num(r.stored) + " + outflow " + num(r.outflow) + " m3");
    bool only_in = true;
    for (auto& w : wells_)
      for (auto& p : w.schedule) only_in = only_in && p.rate >= 0;
    if (only_in && !M_.two_fluids()) check("C50", "no pressure below the initial value", c.name + " sides", r.lowest, 0, "Pa", r.lowest >= 0, std::string("smallest pressure change at any node after any step") + (two_way ? "; information: with two-way coupling pressure can truly fall where the rock is stretched" : ""), two_way);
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
  if (two_way) compare_uncoupled(in);
  constexpr double mD = 9.869233e-16;
  for (size_t f = 0; f < seen.size(); ++f)
    if (seen[f][0] <= seen[f][1])
      say("  fault " + m_.fault_names[f] + ": fault rock " + num(seen[f][0] / mD) + (seen[f][0] < seen[f][1] ? " to " + num(seen[f][1] / mD) : "") + " mD, " + num(seen[f][2]) + (seen[f][2] < seen[f][3] ? " to " + num(seen[f][3]) : "") + " m thick");
  for (size_t w = 0; w < wells_.size(); ++w)
    if (wells_[w].radius > 0) say("  well " + wells_[w].name + ": equivalent radius of the cells " + fmt_fixed(cases_[0].flow.wells[w].equivalent_radius, 2) + " m, bore hole " + fmt_fixed(wells_[w].radius, 3) + " m");
  warmed();
  plume();
}

/// Pressure with the rock answering in every step (section 9.1).
flow::Result Run::coupled(flow::Input in, const std::string& side) {
  // at faults whose walls do not match, elements undershoot beside steep fronts. A run without the rock shows where; there
  // the same couplings are left out as without two-way coupling.
  const flow::Heat* heat = in.heat;
  in.heat = nullptr;
  if (!M_.two_fluids()) in.restrained = flow::run(in).restrained;
  in.heat = heat;
  restrained_.insert(in.restrained.begin(), in.restrained.end());
  in.storage = rock_.fluid;
  geomech::State history, latest;  // at the start of the step, and at its end
  history.system = state_.system;
  geomech::State before = history;
  guess_.clear();
  geomech::Result now;
  std::vector<double> start(m_.nodes.size(), 0.0), last(m_.nodes.size(), 0.0), open_start(m_.nodes.size(), 0.0), loose, damping;
  const CsrMatrix damp = geomech::stabilisation(m_, mech_.rock, 1.0);
  for (size_t c = 0; c < m_.cells(); ++c) {
    const double E = mech_.rock[c].young, nu = mech_.rock[c].poisson;
    loose.push_back(rock_.biot[c] * rock_.biot[c] / answer(c).bulk + (1 + nu) / E);  // alpha^2 / K, and 1 / 2G for the damping
  }
  flow::Exchange x;
  x.relaxation = geomech::to_nodes(m_, loose);
  geomech::Input rock = mech_;
  rock.expansion.clear();  // not those at the end of the run with the other kind of side
  rock.temperature_change.clear();
  rock.time_step = 0;
  rock.brief = true;
  rock.linear.tolerance = 1e-8;
  x.begin = [&](double step) { rock.time_step = step; };
  if (creeps_) creep_rates(nullptr, plastic_.creep);
  x.opened = [&](const std::vector<double>& p) {
    set_pressure(rock, p);
    latest = history;
    if (!guess_.empty()) latest.unknown = guess_;
    now = geomech::solve(rock, &latest);
    if (!now.converged) return std::vector<double>();
    guess_ = latest.unknown;
    last = p;
    auto o = now.opened;
    std::vector<double> d(p.size()), t;
    for (size_t i = 0; i < d.size(); ++i) d[i] = p[i] - start[i];
    multiply(damp, d, t);
    for (size_t i = 0; i < o.size(); ++i) o[i] += t[i] - open_start[i];
    return o;
  };
  std::vector<double> warmer_now;  // per node, at the end of the last step
  x.accept = [&](double time, const std::vector<double>& warmer) {
    history = latest;
    warmer_now = warmer;
    start = last;
    open_start = now.opened;
    for (double t : in.output_times) {
      if (std::fabs(time - t) > 1e-9 * t) continue;
      set_pressure(mech_, last);  // once more, with stresses
      mech_.time_step = rock.time_step;
      mech_.expansion = rock.expansion;
      mech_.temperature_change = rock.temperature_change;
      geomech::State same = before;
      same.unknown = guess_;
      coupled_[side].push_back(geomech::solve(mech_, &same));
    }
    before = history;
    if (!warmer.empty()) {  // the rock follows the temperature one time step later
      rock.expansion = expansion_;
      rock.temperature_change = cell_warmer(warmer);
      if (creeps_) creep_rates(&warmer, plastic_.creep);
    }
  };
  in.exchange = &x;
  return fluids(in, side, &states_[side], [&](Archive& a) {
    auto without = in.restrained;
    keep(a, without);
    if (without != in.restrained) throw Error(ErrorCode::InvalidArgument, "restart: with the new times other couplings of the pressure are left out at the faults, so the run with two-way coupling has to start again");
    keep_all(a, history, latest, before, guess_, now, start, last, open_start, rock.expansion, rock.temperature_change, rock.time_step, coupled_[side]);
    keep(a, warmer_now);
    if (a.reading() && creeps_) creep_rates(warmer_now.empty() ? nullptr : &warmer_now, plastic_.creep);
  });
}

/// C56: the same time steps with rock that answers as in a wide, flat reservoir, which is what one-way coupling puts
/// into the storage: the pressures must be those of the one-way run.
void Run::compare_uncoupled(flow::Input in) {
  in.limit = false;  // as in the coupled runs
  in.heat = nullptr;
  in.restrained.assign(restrained_.begin(), restrained_.end());
  std::vector<double> simple, loose;
  for (size_t c = 0; c < m_.cells(); ++c) {
    const double a = rock_.biot[c];
    simple.push_back(a * a / answer(c).column);
    loose.push_back(a * a / answer(c).bulk);
    in.storage[c] = rock_.fluid[c] + simple.back();
  }
  const auto one = fluids(in, "check_one_way");
  in.storage = rock_.fluid;
  const auto give = geomech::to_nodes(m_, simple);
  std::vector<double> start(m_.nodes.size(), 0.0), last = start;
  flow::Exchange x;
  x.relaxation = geomech::to_nodes(m_, loose);
  x.opened = [&](const std::vector<double>& p) {
    std::vector<double> o(p.size());
    for (size_t i = 0; i < o.size(); ++i) o[i] = give[i] * (p[i] - start[i]);
    last = p;
    return o;
  };
  x.tolerance = 1e-6;  // well below what the check allows
  x.accept = [&](double, const std::vector<double>&) { start = last; };
  in.exchange = &x;
  repeat_ = steps_;  // the same time steps
  const auto two = fluids(in, "check_coupled", nullptr, [&](Archive& a) { keep_all(a, start, last); });
  repeat_.clear();
  double worst = 0;
  const bool done = one.converged && two.converged && one.at_times.size() == two.at_times.size();
  for (size_t t = 0; done && t < one.at_times.size(); ++t)
    for (size_t i = 0; i < one.at_times[t].size(); ++i) worst = std::max(worst, std::fabs(one.at_times[t][i] - two.at_times[t][i]));
  const double share = one.highest > 0 ? worst / one.highest : worst;
  check("C56", "coupling off gives the one-way result", "closed sides", share, 1e-5, "share", done && share <= 1e-5,
        "the coupled time steps with the rock of a wide, flat reservoir against the one-way run: largest difference of any pressure at the output times over the highest pressure change. Its lowest pressure change, which can only be an undershoot of the elements, is " + mpa(one.lowest) + " MPa");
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
    q.gamma = answer(Z(w.cell)).path;  // equation 11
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

Run::Drained Run::given(size_t cell, const Vec3& x) const {
  Drained r;
  double s[6];
  repr::stress_at(stress_, model_unit_[Z(m_.cell_unit[cell])], -x.z, s, r.pressure);
  for (size_t k = 0; k < 6; ++k) r.stress[k] = s[k];
  if (salt_[cell]) r.stress = {s[2], s[2], s[2], 0, 0, 0};
  return r;
}
Run::Drained Run::before(size_t cell, const Vec3& x) const {
  Drained r = given(cell, x);
  for (size_t k = 0; k < 6; ++k) r.stress[k] -= start_.change[cell][k];
  return r;
}
const desc::SimFaultDesc* Run::fault_desc(int fault) const {
  for (auto& f : M_.faults)
    if (f.fault == m_.fault_names[Z(fault)]) return &f;
  return nullptr;
}
geomech::FaultPoint Run::fault_law(int fault) const {
  geomech::FaultPoint p;
  p.normal_stiffness = p.shear_stiffness = kBonded;
  const auto* f = fault_desc(fault);
  if (!f || f->model == "weak_cells") return p;  // there the cells give instead
  if (f->normal_stiffness.present) p.normal_stiffness = f->normal_stiffness.si();
  if (f->shear_stiffness.present) p.shear_stiffness = f->shear_stiffness.si();
  if (f->model != "friction") return p;
  p.bonded = false;
  p.friction = f->friction.si();
  p.cohesion = f->cohesion.si();
  if (f->tensile.present) p.tensile = f->tensile.si();
  if (f->dilation_angle.present) p.dilation = f->dilation_angle.si();
  if (f->weakening_slip.present) { p.friction_after = f->friction_after.si(); p.weakening_slip = f->weakening_slip.si(); }
  return p;
}
std::pair<double, double> Run::strength(int fault) const {
  double mu = kNaN, c = kNaN;
  if (const int k = model_fault_[Z(fault)]; k >= 0) {
    mu = repr::fault_friction(stress_, k);
    c = repr::fault_cohesion(stress_, k);
  }
  for (auto& f : M_.faults)
    if (f.fault == m_.fault_names[Z(fault)]) {
      if (f.friction.present) mu = f.friction.si();
      if (f.cohesion.present) c = f.cohesion.si();
    }
  return {mu, std::isfinite(c) ? c : 0.0};
}

/// Section 7.1: the stress block's stress brought into balance, and compared with it along the wells (C52).
void Run::initial_stress() {
  const auto& info = model_->info();
  if (!stress_.present) throw Error(ErrorCode::Validation, "rule F57: mechanics needs the stress block", "simulate.initial_stress.from");
  // salt: between the horizons of the salt block
  std::set<std::string> salt;
  int s0 = -1, s1 = -1;
  for (size_t h = 0; h < info.horizons.size(); ++h) {
    if (d_.salt.present() && info.horizons[h].name == d_.salt.top) s0 = static_cast<int>(h);
    if (d_.salt.present() && info.horizons[h].name == d_.salt.base) s1 = static_cast<int>(h);
  }
  for (size_t c = 0; c < m_.cells(); ++c) {
    const int u = model_unit_[Z(m_.cell_unit[c])];
    const bool in = u >= 0 && s0 >= 0 && s1 >= 0 && info.units[Z(u)].top_horizon >= s0 && info.units[Z(u)].base_horizon >= 0 && info.units[Z(u)].base_horizon <= s1;
    salt_.push_back(in);
    if (in) salt.insert(m_.unit_names[Z(m_.cell_unit[c])]);
  }
  say("\nStress before injection");
  geomech::StartInput in;
  in.mesh = &m_;
  in.overlaps = &overlaps_;
  for (size_t c = 0; c < m_.cells(); ++c) in.rock.push_back({rock_.young[c], rock_.poisson[c]});
  in.layered = layered_;
  in.density = rock_.density;
  in.gravity = kGravity;
  in.linear.tolerance = 1e-10;
  in.field = [this](size_t cell, const Vec3& x) { return fem::flip_sign(given(cell, x).stress); };
  in.fault = [this](int f, const Vec3&) {  // while the balance is found, no fault slides
    auto p = fault_law(f);
    p.bonded = true;
    return p;
  };
  const auto faces = fem::outer_faces(m_);
  double top = 0;
  for (auto& f : faces) {
    if (f.normal.z < 0.1) continue;
    for (int n : f.node)
      if (n >= 0) {
        const auto g = given(Z(f.cell), m_.nodes[Z(n)]);
        for (double v : g.stress)
          if (!std::isfinite(v)) throw Error(ErrorCode::Validation, "rule F57: the stress block gives no complete stress in unit '" + m_.unit_names[Z(m_.cell_unit[Z(f.cell)])] + "'", "stress");
        top = std::max(top, g.stress[2]);
      }
  }
  mech_.linear.tolerance = 1e-10;
  mech_.mesh = &m_;
  mech_.overlaps = &overlaps_;
  mech_.biot = rock_.biot;
  mech_.fault = [this](int f, const Vec3&) { return fault_law(f); };
  bool friction = false;
  for (size_t f = 0; f < m_.fault_names.size(); ++f) {
    const auto* q = fault_desc(static_cast<int>(f));
    frictional_.push_back(q && q->model == "friction");
    friction = friction || frictional_.back();
    if (q && q->model == "weak_cells") geomech::weaken_cells(m_, overlaps_, static_cast<int>(f), q->normal_stiffness.si(), q->shear_stiffness.si(), in.rock);
  }
  mech_.rock = in.rock;
  mech_.layered = layered_;
  if (!layered_.empty())
    for (size_t c = 0; c < m_.cells(); ++c)
      if (layered_[c].young_across > 0 && (in.rock[c].young != rock_.young[c] || in.rock[c].poisson != rock_.poisson[c])) throw Error(ErrorCode::Validation, "rule F57: a fault of weak cells runs through the layered unit '" + m_.unit_names[Z(m_.cell_unit[c])] + "'; use friction or bonded there", "simulate.faults");
  mech_.fixed = geomech::supports(m_, faces);

  // the wells: what the stress block gives in the cells they pass, down to the end of an earth model's profile
  std::set<std::string> names;
  const bool from_mem = !stress_.prof_z.empty();
  if (from_mem) {
    if (!d_.mem.well.empty()) names.insert(d_.mem.well);
    else if (!d_.mem.wells.empty()) names.insert(d_.mem.wells.front().name);
  }
  struct Along { std::string well; std::vector<geomech::CellSpan> cells; };
  std::vector<Along> wells;
  for (auto& p : make_well_paths(d_)) {
    if (!names.empty() && !names.count(p.name())) continue;
    Along a{p.name(), geomech::cells_along(m_, p.points(), 2.0)};
    if (from_mem) std::erase_if(a.cells, [&](auto& c) { return -c.base > stress_.prof_z.back(); });
    if (!a.cells.empty()) wells.push_back(std::move(a));
  }
  // units with a strength are plastic
  for (auto& u : M_.units)
    if ((u.ucs.present || u.critical_slope.present || u.creep_rate.present) && plastic_.strength.empty()) plastic_.strength.resize(m_.cells());
  for (auto& u : M_.units) {
    if (!u.ucs.present) continue;
    fem::MohrCoulomb r;
    r.ucs = u.ucs.si();
    r.friction_angle = u.friction_angle.si();
    if (u.dilation_angle.present) r.dilation_angle = u.dilation_angle.si();
    if (u.tensile.present) r.tensile = u.tensile.si();
    for (size_t c = 0; c < m_.cells(); ++c)
      if (m_.unit_names[Z(m_.cell_unit[c])] == u.unit) plastic_.strength[c] = r;
    const double sn = std::sin(r.friction_angle);
    say("  plastic: " + u.unit + ", UCS " + mpa(r.ucs, 2) + " MPa, friction angle " + num(r.friction_angle * 180 / 3.14159265358979323846) + " deg, dilation angle " + num(r.dilation_angle * 180 / 3.14159265358979323846) + " deg, tensile strength " +
        mpa(std::min(r.tensile, sn > 0 ? r.ucs * (1 - sn) / (2 * sn) : r.tensile), 2) + " MPa");
  }
  if (!plastic_.strength.empty()) {
    plastic_.before = [this](size_t cell, const Vec3& x) {
      auto s = before(cell, x);
      for (size_t k = 0; k < 3; ++k) s.stress[k] -= s.pressure;
      return fem::flip_sign(s.stress);
    };
  }
  geomech::State keep;
  const bool balance = M_.stress_method != "gravity_and_strain";
  if (!salt.empty()) in.equal_stress = salt_;
  if (balance) {
    start_ = geomech::balance(in, mech_.fixed, salt.empty() && !friction && plastic_.strength.empty() ? &keep : nullptr);
    say("  method: the stress block's stress in every cell, brought into balance elastically (equation 13)");
    say("  largest force without balance before: " + num(100 * start_.before) + " % of the largest weight at a node; largest elastic movement to remove it " + num(start_.moved) + " m, not kept");
  } else {
    if (wells.empty()) throw Error(ErrorCode::Validation, "rule F57: gravity_and_strain fits the stress along a well, and no well lies in the mesh", "simulate.initial_stress.method");
    in.biot = rock_.biot;
    for (size_t c = 0; c < m_.cells(); ++c) {
      Vec3 mid;
      for (size_t q = m_.start[c]; q < m_.start[c + 1]; ++q) mid += m_.nodes[Z(m_.cell_nodes[q])] / static_cast<double>(m_.start[c + 1] - m_.start[c]);
      in.cell_pressure.push_back(given(c, mid).pressure);
    }
    for (auto& w : wells)
      for (auto& c : w.cells) in.fit.push_back({c.cell, c.top - c.base + 2.0});
    start_ = geomech::gravity_and_strain(in);
    say("  method: weight without sideways strain plus a uniform sideways strain, fitted to the stress block along the wells: contraction " + num(-1e6 * start_.strain[0]) + "e-6 east-west, " + num(-1e6 * start_.strain[1]) +
        "e-6 north-south, shear " + num(-1e6 * start_.strain[2]) + "e-6");
  }
  if (top > 0) say("  the top of the mesh carries up to " + mpa(top) + " MPa from the stress block (the sea, or rock above the mesh)");
  say("  sides without movement across them, base fixed" + (m_.walls.empty() ? std::string() : "; bonded faults held by springs of " + num(kBonded / 1e9) + " GPa/m where no stiffness is given"));
  if (!salt.empty()) {
    std::string list;
    for (auto& u : salt) list += (list.empty() ? "" : ", ") + u;
    say("  salt starts with equal stresses in all directions, the vertical one of the stress block, and hardly resists shear while the balance is found: " + list);
  }
  rock_laws();
  check("C52", "initial stress in balance", "mesh", start_.after, 1e-6, "share", start_.converged && start_.after <= 1e-6, "forces left without balance over the forces applied");
  const bool own = d_.tol_initial_stress.present;
  const double tol = own ? d_.tol_initial_stress.si() : 0.5e6;
  const auto mean = fem::cell_means(m_, [this](size_t cell, const Vec3& x) { return given(cell, x).stress; });
  std::string t = "well,unit,depth_top_m,depth_base_m,given_xx_mpa,given_yy_mpa,given_zz_mpa,given_xy_mpa,balanced_xx_mpa,balanced_yy_mpa,balanced_zz_mpa,balanced_xy_mpa,balanced_xz_mpa,balanced_yz_mpa,largest_difference_mpa\n";
  if (wells.empty()) say("  no well lies in the mesh: the balanced stress is not compared with a profile");
  for (auto& w : wells) {
    double worst = 0, over = 0, length = 0;
    size_t at = 0;
    for (size_t k = 0; k < w.cells.size(); ++k) {
      const auto& c = w.cells[k];
      double most = 0;
      std::string line;
      for (size_t q : {0U, 1U, 2U, 3U}) line += "," + fmt_fixed(mean[Z(c.cell)][q] / kMPa, 4);
      for (size_t q = 0; q < 6; ++q) {
        const double e = start_.change[Z(c.cell)][q];
        most = std::max(most, std::fabs(e));
        line += "," + fmt_fixed((mean[Z(c.cell)][q] - e) / kMPa, 4);
      }
      t += w.well + "," + m_.unit_names[Z(m_.cell_unit[Z(c.cell)])] + "," + fmt_fixed(-c.top, 1) + "," + fmt_fixed(-c.base, 1) + line + "," + fmt_fixed(most / kMPa, 4) + "\n";
      const double h = c.top - c.base + 2.0;
      length += h;
      if (most > tol) over += h;
      if (most >= worst) { worst = most; at = k; }
    }
    const auto& c = w.cells[at];
    static const char* const part[6] = {"east-west", "north-south", "vertical", "xy shear", "xz shear", "yz shear"};
    size_t which = 0;
    for (size_t q = 1; q < 6; ++q)
      if (std::fabs(start_.change[Z(c.cell)][q]) > std::fabs(start_.change[Z(c.cell)][which])) which = q;
    check("C52", "against the stress along the well", w.well, worst / kMPa, tol / kMPa, "MPa", worst <= tol,
          "largest difference of any component, cell by cell: " + std::string(part[which]) + " stress in " + m_.unit_names[Z(m_.cell_unit[Z(c.cell)])] + " from depth " + fmt_fixed(-c.top, 0) + " to " + fmt_fixed(-c.base, 0) + " m; " +
              fmt_fixed(100 * over / length, 0) + " % of the well above the tolerance" + (own ? "" : " (0.5 MPa, proposed in STX-TN-19; set checks.tolerances.initial_stress)"));
  }
  fs::create_directories(out_ / "simulate");
  write_file(out_ / "simulate" / "initial_stress.csv", t);

  // C53: no pressure change, no movement
  mech_.pressure_change.assign(m_.nodes.size(), 0.0);
  start_faults();
  if (!plastic_.strength.empty()) mech_.plastic = &plastic_;
  const auto zero = geomech::solve(mech_, &keep);
  double u = 0, slip = 0, beyond = 0, area = 0;
  Vec3 where;
  for (double v : zero.displacement) u = std::max(u, std::fabs(v));
  for (auto& f : zero.faults) {
    if (f.status != geomech::FaultStatus::Stick) beyond += f.area;
    area += f.area;
    if (const double s = norm(f.slip); s > slip) { slip = s; where = f.x; }
  }
  check("C53", "no pressure change, no movement", "mesh", std::max(u, slip), 1e-9, "m", zero.converged && u <= 1e-9 && slip <= 1e-9,
        "largest movement " + num(u) + " m, largest slip " + num(slip) + " m" +
            (beyond > 0 ? ": the stress before injection is beyond the friction of " + fmt_fixed(100 * beyond / area, 1) + " % of the faults, by area, most near " + spot(where) + "; compare stress and friction" : std::string()) + (std::any_of(zero.yields.begin(), zero.yields.end(), [](char y) { return y; }) ? ": the stress before injection is beyond the strength of some rock (see the plastic units); compare stress and strength" : ""));
  if (mech_.plastic) {
    say("\nPlastic rock");
    say(kYieldHead);
    yielded("before", 0, zero.plastic_strain, zero.yields, zero.compaction);
  }
  state_.system = keep.system;
}

/// The strength and the start of every fault node (section 8): traction of the balanced stress, pressure before injection.
void Run::start_faults() {
  if (overlaps_.empty()) return;
  const auto points = fem::wall_points(m_, overlaps_);
  fault_node_ = fem::facing_nodes(points);
  if (fault_node_.size() != start_.faults.size()) throw Error(ErrorCode::Internal, "simulate: the fault nodes do not fit the balanced stress");
  // the pressure before injection, averaged at the nodes as the tractions are
  std::map<std::pair<int, int>, std::array<double, 2>> mean;
  for (auto& p : points) {
    const double here = given(Z(m_.walls[Z(p.face0)].cell), p.position).pressure;
    for (size_t a = 0; a < 4; ++a)
      if (p.node0[a] >= 0) {
        auto& s = mean[{p.fault, p.node0[a]}];
        s[0] += p.weight * p.n0[a];
        s[1] += p.weight * p.n0[a] * here;
      }
  }
  for (size_t k = 0; k < fault_node_.size(); ++k) {
    const auto& j = fault_node_[k];
    auto p = fault_law(j.fault);
    const auto& s = mean.at({j.fault, j.node});
    p.pressure0 = p.pressure = s[1] / s[0];
    p.normal0 = start_.faults[k].normal - p.pressure0;
    p.shear0 = start_.faults[k].shear;
    law_.push_back(p);
    node_at_[{j.fault, j.node}] = k;
  }
  mech_.fault_nodes = law_;
}
std::vector<double> Run::set_pressure(geomech::Input& in, const std::vector<double>& change) const {
  std::copy(change.begin(), change.end(), in.pressure_change.begin());
  std::vector<double> extra;
  for (size_t k = 0; k < fault_node_.size(); ++k) {
    const auto& j = fault_node_[k];
    double here = 0, there = 0;
    for (auto& [n, w] : j.weight) (n == j.node ? here : there) += (n == j.node ? 1.0 : w) * change[Z(n)];
    const auto* q = fault_desc(j.fault);
    const double high = std::max(here, there), used = q && q->pressure == "higher" ? high : 0.5 * (here + there);
    in.fault_nodes[k].pressure = law_[k].pressure0 + used;
    extra.push_back(high - used);
  }
  return extra;
}
/// One load step; halved, up to 32 parts, where the faults do not settle.
bool Run::advance(geomech::Input& in, geomech::State& state, const std::vector<double>& from, const std::vector<double>& to, double t0, double t1, geomech::Result& r, int& steps) const {
  if (!creeps_) return advance(in, state, from, to, r, 1, steps);
  // Creep slows down as it takes shear stress away, so the steps grow: a fifth of the time in which it takes a share off
  // the largest shear stress, or of the time since the start, whichever is longer; and four at least for the new pressure.
  std::vector<double> before = from, now(from.size());
  double t = t0;
  while (t < t1) {
    double d = std::min({0.2 * std::max(geomech::creep_time(in, state), t), 0.25 * (t1 - t0), t1 - t});
    if (t1 - t - d < 1e-6 * (t1 - t0)) d = t1 - t;
    const double part = (t + d - t0) / (t1 - t0);
    for (size_t k = 0; k < now.size(); ++k) now[k] = d == t1 - t ? to[k] : from[k] + part * (to[k] - from[k]);
    in.time_step = d;
    if (!advance(in, state, before, now, r, 1, steps)) return false;
    before = now;
    t = d == t1 - t ? t1 : t + d;
  }
  return true;
}
bool Run::advance(geomech::Input& in, geomech::State& state, const std::vector<double>& from, const std::vector<double>& to, geomech::Result& r, int parts, int& steps) const {
  set_pressure(in, to);
  r = geomech::solve(in, &state);
  ++steps;
  if (r.converged || parts >= 32) return r.converged;
  const double whole = in.time_step;
  struct Back { double& to; double value; ~Back() { to = value; } } back{in.time_step, whole};
  in.time_step = 0.5 * whole;
  std::vector<double> half(to.size());
  for (size_t k = 0; k < half.size(); ++k) half[k] = 0.5 * (from[k] + to[k]);
  return advance(in, state, from, half, r, 2 * parts, steps) && advance(in, state, half, to, r, 2 * parts, steps);
}

/// How much of every plastic unit is at its strength, and how far it has flowed.
void Run::yielded(const std::string& sides, double time, const std::vector<double>& strain, const std::vector<char>& yields, const std::vector<double>& compaction) {
  auto pad = [](std::string s, size_t n, bool right = true) { while (s.size() < n) s = right ? " " + s : s + " "; return s; };
  for (auto& u : M_.units) {
    if (!u.ucs.present && !u.critical_slope.present && !u.creep_rate.present) continue;
    Yielded y;
    y.sides = sides;
    y.unit = u.unit;
    y.time = time;
    double all = 0;
    for (size_t c = 0; c < m_.cells(); ++c) {
      if (m_.unit_names[Z(m_.cell_unit[c])] != u.unit) continue;
      const double v = cell_volume(m_, c);
      all += v;
      if (yields[c]) y.volume += v;
      if (!compaction.empty() && std::fabs(compaction[c]) > std::fabs(y.compaction)) y.compaction = compaction[c];
      if (strain[c] > y.strain) {
        y.strain = strain[c];
        y.where = {};
        for (size_t q = m_.start[c]; q < m_.start[c + 1]; ++q) y.where += m_.nodes[Z(m_.cell_nodes[q])] / static_cast<double>(m_.start[c + 1] - m_.start[c]);
      }
    }
    if (!(all > 0)) continue;
    say("  " + pad(sides, 8, false) + pad(u.unit, 16, false) + pad(num(time / kYearS), 10) + pad(u.creep_rate.present ? "-" : fmt_fixed(100 * y.volume / all, 3), 28) + pad(fmt_fixed(1e6 * y.strain, 2), 37) + pad(u.critical_slope.present ? fmt_fixed(1e6 * y.compaction, 2) : "-", 29) + "  " + (y.strain > 0 ? spot(y.where) : "-"));
    r_.yielded.push_back(y);
  }
}

/// Section 7.2: movement, strain and stress from the pressure change at every output time.
void Run::respond() {
  say("\nMechanics");
  const bool friction = std::any_of(frictional_.begin(), frictional_.end(), [](char f) { return f; });
  say("  the pressure change of every output time is the load (equation 14); no movement across the sides, base fixed" + std::string(m_.walls.empty() || friction ? "" : ", bonded faults"));
  for (size_t f = 0; f < m_.fault_names.size(); ++f) {
    const auto* q = fault_desc(static_cast<int>(f));
    if (!q || q->model.empty() || q->model == "bonded") continue;
    if (q->model == "weak_cells") say("  fault " + q->fault + ": a band of weak cells for " + num(q->normal_stiffness.si() / 1e9) + " and " + num(q->shear_stiffness.si() / 1e9) + " GPa/m (normal, shear); it shows no slip");
    else
      say("  fault " + q->fault + ": friction " + num(q->friction.si()) + (q->weakening_slip.present ? " falling to " + num(q->friction_after.si()) + " over " + num(q->weakening_slip.si()) + " m of slip" : "") + ", cohesion " + mpa(q->cohesion.si()) + " MPa, stiffness " +
          num(q->normal_stiffness.si() / 1e9) + " and " + num(q->shear_stiffness.si() / 1e9) + " GPa/m (normal, shear)" + (q->dilation_angle.present ? ", dilation " + num(q->dilation_angle.si() * 180 / 3.14159265358979323846) + " deg" : "") +
          (q->tensile.present ? ", tensile strength " + mpa(q->tensile.si()) + " MPa" : "") + "; pressure in the fault: " + (q->pressure == "higher" ? "the higher of its walls" : "the mean of its walls"));
  }
  say("  sides   time (yr)  highest uplift of the top (mm)  largest movement (mm)  largest change of total stress: east-west, north-south, vertical (MPa)");
  const bool two_way = M_.coupling == "two_way";
  std::set<int> top;
  for (auto& f : fem::outer_faces(m_))
    if (f.normal.z >= 0.1)
      for (int n : f.node)
        if (n >= 0) top.insert(n);
  auto pad = [](std::string s, size_t n) { while (s.size() < n) s = " " + s; return s; };
  for (auto& c : cases_) {
    geomech::State state;
    state.system = state_.system;
    std::vector<double> last(m_.nodes.size(), 0.0);
    double excess = -1e300;
    std::string where;
    std::vector<geomech::Result> solved;  // so far, for a restart
    std::vector<int> taken;
    const std::string name = "rock_" + c.name;
    if (const std::string bytes = two_way ? std::string() : kept(name); !bytes.empty()) {
      Archive a(bytes);
      keep_all(a, solved, taken, state);
      if (!a.finished() || solved.size() > c.flow.at_times.size() || taken.size() != solved.size()) throw Error(ErrorCode::InvalidArgument, "restart: the file '" + name + "' belongs to another run");
    }
    for (size_t t = 0; t < c.flow.at_times.size(); ++t) {
      Moved v;
      geomech::Result r;
      int steps = 0;
      bool done = true;
      if (two_way) {
        r = std::move(coupled_.at(c.name).at(t));
      } else {
        if (M_.temperature) {
          mech_.expansion = expansion_;
          mech_.temperature_change = cell_warmer(c.flow.warmer[t]);
        }
        if (creeps_) creep_rates(M_.temperature ? &c.flow.warmer[t] : nullptr, plastic_.creep);
        if (t < solved.size()) {
          r = solved[t];
          steps = taken[t];
          set_pressure(mech_, c.flow.at_times[t]);
        } else {
          done = advance(mech_, state, last, c.flow.at_times[t], t ? M_.times.si(t - 1) : 0.0, M_.times.si(t), r, steps);
          if (done) {
            solved.push_back(r);
            taken.push_back(steps);
            Archive a;
            keep_all(a, solved, taken, state);
            keep_file(name, M_.times.si(t), a.bytes());
          }
        }
      }
      last = c.flow.at_times[t];
      if (!fault_node_.empty()) v.higher = set_pressure(mech_, last);
      check("C55", "mechanics solved", c.name + " sides, " + num(M_.times.si(t) / kYearS) + " yr", r.residual, 1e-8, "share", done && r.residual <= 1e-8,
            (two_way ? "at the end of the time step: " : friction ? std::to_string(steps) + " load steps; the last with " + std::to_string(r.newton_iterations) + " Newton steps and " : "") + std::to_string(r.linear_iterations) + " iterations; forces left without balance over the forces " + (friction ? "acting" : "applied") +
                (done ? "" : "; the run stopped and the unconverged step is not written"));
      if (!done) { r_.converged = false; break; }
      for (auto& f : r.faults) {
        if (!frictional_[Z(f.fault)] || f.status == geomech::FaultStatus::Open) continue;
        const auto* q = fault_desc(f.fault);
        const double over = std::max(f.shear - f.strength, -f.normal - (q->tensile.present ? q->tensile.si() : 0.0));
        if (over > excess) { excess = over; where = "fault " + q->fault + " near " + spot(f.x) + " after " + num(M_.times.si(t) / kYearS) + " yr"; }
      }
      v.faults = std::move(r.faults);
      v.plastic_strain = std::move(r.plastic_strain);
      v.yields = std::move(r.yields);
      v.compaction = std::move(r.compaction);
      v.u = std::move(r.displacement);
      double up = -1e300, move = 0, most[3] = {0, 0, 0};
      for (int n : top) up = std::max(up, v.u[3 * Z(n) + 2]);
      for (size_t n = 0; n < m_.nodes.size(); ++n) move = std::max(move, std::sqrt(v.u[3 * n] * v.u[3 * n] + v.u[3 * n + 1] * v.u[3 * n + 1] + v.u[3 * n + 2] * v.u[3 * n + 2]));
      for (size_t k = 0; k < m_.cells(); ++k) {
        v.stress.push_back(fem::flip_sign(r.stress[k]));
        v.strain.push_back(fem::flip_sign(r.strain[k]));
        for (size_t q = 0; q < 3; ++q)
          if (std::fabs(v.stress[k][q]) > std::fabs(most[q])) most[q] = v.stress[k][q];
      }
      say("  " + c.name + std::string(8 - std::min<size_t>(8, c.name.size()), ' ') + pad(num(M_.times.si(t) / kYearS), 9) + pad(fmt_fixed(1000 * up, 2), 26) + pad(fmt_fixed(1000 * move, 2), 24) + "        " + mpa(most[0]) + ", " + mpa(most[1]) + ", " + mpa(most[2]));
      r_.uplift.push_back({c.name, M_.times.si(t), up});
      moved_[c.name].push_back(std::move(v));
    }
    if (friction && excess > -1e300)
      check("C54", "friction limit, and no tension on closed faults", c.name + " sides", std::max(excess, 0.0) / kMPa, 1e-6, "MPa", excess <= 1.0, "largest shear stress over the strength, or tension over the tensile strength; closest at " + where);
  }
  if (friction) slipped();
  if (mech_.plastic) {
    say("\nPlastic rock during injection");
    say(kYieldHead);
    for (auto& c : cases_)
      for (size_t t = 0; t < moved_[c.name].size(); ++t) yielded(c.name, M_.times.si(t), moved_[c.name][t].plastic_strain, moved_[c.name][t].yields, moved_[c.name][t].compaction);
  }
}

/// Sliding and open area, slip and opening of the frictional faults.
void Run::slipped() {
  say("\nSlip on frictional faults");
  say("  sides   fault            time (yr)  sliding (% of area)  open (%)  largest slip (mm)  largest opening (mm)  where the slip is largest");
  auto pad = [](std::string s, size_t n, bool right = true) { while (s.size() < n) s = right ? " " + s : s + " "; return s; };
  for (auto& c : cases_)
    for (size_t t = 0; t < moved_[c.name].size(); ++t)
      for (size_t f = 0; f < m_.fault_names.size(); ++f) {
        if (!frictional_[f]) continue;
        FaultSlip s;
        s.sides = c.name;
        s.fault = m_.fault_names[f];
        s.time = M_.times.si(t);
        for (auto& q : moved_[c.name][t].faults) {
          if (Z(q.fault) != f) continue;
          s.area += q.area;
          if (q.status == geomech::FaultStatus::Slip) s.sliding += q.area;
          if (q.status == geomech::FaultStatus::Open) s.open += q.area;
          s.opening = std::max(s.opening, q.opening);
          if (const double d = norm(q.slip); d > s.slip) { s.slip = d; s.where = q.x; }
        }
        say("  " + pad(s.sides, 8, false) + pad(s.fault, 16, false) + pad(num(s.time / kYearS), 10) + pad(fmt_fixed(100 * s.sliding / s.area, 2), 21) + pad(fmt_fixed(100 * s.open / s.area, 2), 10) + pad(fmt_fixed(1000 * s.slip, 3), 19) + pad(fmt_fixed(1000 * s.opening, 3), 22) + "  " +
            (s.slip > 0 ? spot(s.where) : "-"));
        r_.slips.push_back(s);
      }
}

/// The value on the other wall for every wall face, by the area they share.
std::vector<double> Run::face_partner(const std::vector<double>& v) const {
  std::vector<double> sum(m_.walls.size(), 0), area(m_.walls.size(), 0);
  for (auto& o : overlaps_) {
    double a = 0;
    for (size_t k = 1; k + 1 < o.polygon.size(); ++k)
      a += 0.5 * ((o.polygon[k][0] - o.polygon[0][0]) * (o.polygon[k + 1][1] - o.polygon[0][1]) - (o.polygon[k][1] - o.polygon[0][1]) * (o.polygon[k + 1][0] - o.polygon[0][0]));
    a *= o.area_factor;
    sum[Z(o.face0)] += a * v[Z(o.face1)];
    sum[Z(o.face1)] += a * v[Z(o.face0)];
    area[Z(o.face0)] += a;
    area[Z(o.face1)] += a;
  }
  for (size_t k = 0; k < sum.size(); ++k) sum[k] = area[k] > 0 ? sum[k] / area[k] : v[k];
  return sum;
}

namespace {
/// Effective normal stress and shear stress on a plane, and the pressure change left to slip or opening with total
/// stress held (below zero: exceeded).
struct OnFault { double normal = kNaN, shear = kNaN, margin = kNaN; };
OnFault on_fault(const fem::Stress6& s, double pressure, const Vec3& n, double mu, double cohesion) {
  const Vec3 t = fem::traction(s, n);
  const double sn = dot(t, n);
  OnFault r;
  r.normal = sn - pressure;
  r.shear = norm(t - n * sn);
  if (mu > 0) r.margin = std::min(r.normal, r.normal - (r.shear - cohesion) / mu);
  return r;
}
}  // namespace

/// Fault stability with the calculated stresses: every wall face with the stress of its own cell.
void Run::stability() {
  const size_t nf = m_.fault_names.size();
  if (!nf) return;
  struct Face { Vec3 mid, normal; };
  std::vector<Face> face;
  for (auto& w : m_.walls) {
    Face q;
    const int n = w.node[3] < 0 ? 3 : 4;
    for (int k = 0; k < n; ++k) q.mid += m_.nodes[Z(w.node[Z(k)])] / n;
    for (int k = 1; k + 1 < n; ++k) q.normal += cross(m_.nodes[Z(w.node[Z(k)])] - m_.nodes[Z(w.node[0])], m_.nodes[Z(w.node[Z(k + 1)])] - m_.nodes[Z(w.node[0])]);
    q.normal = normalized(q.normal);
    face.push_back(q);
  }
  std::vector<std::pair<double, double>> law;
  for (size_t f = 0; f < nf; ++f) law.push_back(strength(static_cast<int>(f)));
  std::vector<bool> higher(nf, false);
  for (size_t f = 0; f < nf; ++f)
    for (auto& s : M_.faults)
      if (s.fault == m_.fault_names[f]) higher[f] = s.pressure == "higher";
  // `change` per cell (compression positive), pressure change per wall face
  auto look = [&](const std::string& sides, double time, const std::vector<fem::Stress6>* change, const std::vector<double>* dp, const std::vector<geomech::FaultNodeResult>* nodes, const std::vector<double>* higher_by) {
    std::vector<FaultStress> r(nf);
    const std::vector<double> other = dp ? face_partner(*dp) : std::vector<double>();
    for (size_t f = 0; f < nf; ++f) { r[f].sides = sides; r[f].fault = m_.fault_names[f]; r[f].time = time; }
    for (size_t i = 0; i < face.size(); ++i) {
      const auto& w = m_.walls[i];
      const size_t f = Z(w.fault);
      Drained s = before(Z(w.cell), face[i].mid);
      if (change)
        for (size_t k = 0; k < 6; ++k) s.stress[k] += (*change)[Z(w.cell)][k];
      const double a = dp ? (*dp)[i] : 0, b = dp ? other[i] : 0, high = std::max(a, b), p = s.pressure + (higher[f] ? high : 0.5 * (a + b));
      const OnFault q = on_fault(s.stress, p, face[i].normal, law[f].first, law[f].second);
      const double m2 = on_fault(s.stress, s.pressure + high, face[i].normal, law[f].first, law[f].second).margin;
      FaultStress& o = r[f];
      if (q.normal > 0) o.tendency = std::fmax(o.tendency, q.shear / q.normal);
      o.margin_higher = std::fmin(o.margin_higher, m2);
      if (std::isfinite(q.margin) && !(q.margin >= o.margin)) { o.margin = q.margin; o.normal = q.normal; o.shear = q.shear; o.where = face[i].mid; }
    }
    // frictional faults: what the fault itself carries
    for (size_t f = 0; f < nf; ++f)
      if (frictional_[f]) { r[f].margin = r[f].margin_higher = r[f].normal = r[f].shear = r[f].tendency = kNaN; }
    for (size_t k = 0; k < law_.size(); ++k) {
      const size_t f = Z(fault_node_[k].fault);
      if (!frictional_[f]) continue;
      geomech::FaultNodeResult q;
      if (nodes) q = (*nodes)[k];
      else { q.normal = law_[k].normal0; q.shear = norm(law_[k].shear0); q.strength = law_[k].cohesion + law_[k].friction * q.normal; q.x = m_.nodes[Z(fault_node_[k].node)]; }
      FaultStress& o = r[f];
      const double left = std::min(q.normal, (q.strength - q.shear) / law_[k].friction);
      if (q.normal > 0) o.tendency = std::fmax(o.tendency, q.shear / q.normal);
      o.margin_higher = std::fmin(o.margin_higher, left - (higher_by ? (*higher_by)[k] : 0));
      if (!(left >= o.margin)) { o.margin = left; o.normal = q.normal; o.shear = q.shear; o.where = q.x; }
    }
    return r;
  };
  for (auto& q : look("before", 0, nullptr, nullptr, nullptr, nullptr)) r_.stresses.push_back(q);
  for (auto& c : cases_)
    for (size_t t = 0; t < moved_[c.name].size(); ++t)
      for (auto& q : look(c.name, M_.times.si(t), &moved_[c.name][t].stress, &c.face[t], &moved_[c.name][t].faults, &moved_[c.name][t].higher)) r_.stresses.push_back(q);
  say("\nFaults with the calculated stress");
  say("  bonded faults: each wall face with the stress of the rock behind it; frictional faults: what the fault carries. Pressure in the fault: the mean of the two walls (or the higher one where simulate.faults says so), and the higher one. The margin is the pressure change "
      "left to slip or opening with total stress held; below zero it is exceeded. Peaks at the corners of a reservoir that a fault cuts grow with finer cells: compare meshes at the points of fault_points_stress.csv");
  auto pad = [](std::string s, size_t n, bool right = true) { while (s.size() < n) s = right ? " " + s : s + " "; return s; };
  say("  sides   fault            time (yr)  margin (MPa)  with the higher pressure  normal stress  shear stress  highest slip tendency  where");
  for (auto& q : r_.stresses)
    say("  " + pad(q.sides, 8, false) + pad(q.fault, 16, false) + pad(num(q.time / kYearS), 10) + pad(mpa(q.margin), 14) + pad(mpa(q.margin_higher), 26) + pad(mpa(q.normal), 15) + pad(mpa(q.shear), 14) +
        pad(std::isfinite(q.tendency) ? fmt_fixed(q.tendency, 3) : "-", 23) + "  " + (std::isfinite(q.margin) ? spot(q.where) : "-"));
  for (size_t f = 0; f < nf; ++f)
    if (!std::isfinite(law[f].first)) say("  fault " + m_.fault_names[f] + " has no friction coefficient (stress.friction, stress.faults or simulate.faults): no margin");

  // the sides moved outward, with the pressures of the last output time
  const auto faces = fem::outer_faces(m_);
  const VolumeMesh wide = geomech::move_sides_outward(m_, faces, 2.0);
  if (wide.cells() == 0) {
    say("  the sides were not moved outward for comparison: a fault reaches them");
    return;
  }
  geomech::Input in = mech_;
  in.mesh = &wide;
  for (size_t c = m_.cells(); c < wide.cells(); ++c) {  // new cells: the rock beside them, without pressure change
    const size_t ring = (c - m_.cells()) % ((wide.cells() - m_.cells()) / 3);
    size_t k = 0;
    for (auto& f : faces)
      if (std::fabs(f.normal.z) < 0.1 && k++ == ring) {
        in.rock.push_back(mech_.rock[Z(f.cell)]);
        if (!layered_.empty()) in.layered.push_back(layered_[Z(f.cell)]);
        break;
      }
    in.biot.push_back(0);
  }
  if (M_.temperature) in.expansion = expansion_;
  in.expansion.resize(M_.temperature ? wide.cells() : 0, 0.0);
  geomech::Plasticity plastic = plastic_;
  if (mech_.plastic) {
    plastic.strength.resize(wide.cells());  // the new rock is elastic
    if (!plastic.softening.empty()) plastic.softening.resize(wide.cells());
    if (!plastic.compacting.empty()) plastic.compacting.resize(wide.cells());
    if (!plastic.creep.empty()) plastic.creep.resize(wide.cells());
    in.plastic = &plastic;
  }
  in.fixed = geomech::supports(wide, fem::outer_faces(wide));
  in.pressure_change.assign(wide.nodes.size(), 0.0);
  const bool friction = std::any_of(frictional_.begin(), frictional_.end(), [](char f) { return f; });
  std::shared_ptr<const geomech::System> system;
  for (auto& c : cases_) {
    if (moved_[c.name].size() != c.face.size()) continue;
    geomech::State state;
    state.system = system;
    geomech::Result r;
    std::vector<double> last(m_.nodes.size(), 0.0), higher_by;
    bool done = true;
    for (size_t t = friction || in.plastic ? 0 : c.face.size() - 1; t < c.face.size() && done; ++t) {  // slip depends on what came before
      int steps = 0;
      if (M_.temperature) {
        in.temperature_change = cell_warmer(c.flow.warmer[t]);
        in.temperature_change.resize(wide.cells(), 0.0);
      }
      if (creeps_) {
        creep_rates(M_.temperature ? &c.flow.warmer[t] : nullptr, plastic.creep);
        plastic.creep.resize(wide.cells());
      }
      done = advance(in, state, last, c.flow.at_times[t], t ? M_.times.si(t - 1) : 0.0, M_.times.si(t), r, steps);
      last = c.flow.at_times[t];
      higher_by = set_pressure(in, last);
    }
    system = state.system;
    if (!done) { say("  sides at twice the distance, " + c.name + ": not solved"); continue; }
    std::vector<fem::Stress6> change;
    for (size_t k = 0; k < m_.cells(); ++k) change.push_back(fem::flip_sign(r.stress[k]));
    const auto far = look(c.name, M_.times.si(c.face.size() - 1), &change, &c.face.back(), &r.faults, &higher_by);
    for (auto& q : far)
      for (auto& p : r_.stresses)
        if (p.sides == q.sides && p.fault == q.fault && p.time == q.time)
          say("  sides at twice the distance, " + q.sides + ", fault " + q.fault + ", " + num(q.time / kYearS) + " yr: margin " + mpa(q.margin) + " MPa (" + (q.margin >= p.margin ? "+" : "") + mpa(q.margin - p.margin) + ")");
    if (friction) {
      double here = 0, there = 0;
      for (auto& f : moved_[c.name].back().faults) here = std::max(here, frictional_[Z(f.fault)] ? norm(f.slip) : 0);
      for (auto& f : r.faults) there = std::max(there, frictional_[Z(f.fault)] ? norm(f.slip) : 0);
      say("  sides at twice the distance, " + c.name + ": largest slip " + fmt_fixed(1000 * there, 3) + " mm (" + fmt_fixed(1000 * here, 3) + " mm)");
    }
  }
}

void Run::write_stress(const fs::path& dir) {
  if (!m_.fault_names.empty()) {
    std::string t = "sides,fault,time_yr,margin_mpa,margin_higher_pressure_mpa,effective_normal_stress_mpa,shear_stress_mpa,highest_slip_tendency,x_m,y_m,depth_m\n";
    for (auto& q : r_.stresses)
      t += q.sides + "," + q.fault + "," + fmt_fixed(q.time / kYearS, 6) + "," + cell_text(q.margin, kMPa, 4) + "," + cell_text(q.margin_higher, kMPa, 4) + "," + cell_text(q.normal, kMPa, 4) + "," + cell_text(q.shear, kMPa, 4) + "," +
           cell_text(q.tendency, 1.0, 4) + "," + (std::isfinite(q.margin) ? fmt_fixed(q.where.x, 1) + "," + fmt_fixed(q.where.y, 1) + "," + fmt_fixed(-q.where.z, 1) : ",,") + "\n";
    write_file(dir / "fault_stress.csv", t);
  }
  if (!r_.slips.empty()) {
    std::string t = "sides,fault,time_yr,area_m2,sliding_m2,open_m2,largest_slip_mm,largest_opening_mm,x_m,y_m,depth_m\n";
    for (auto& s : r_.slips)
      t += s.sides + "," + s.fault + "," + fmt_fixed(s.time / kYearS, 6) + "," + fmt_fixed(s.area, 0) + "," + fmt_fixed(s.sliding, 0) + "," + fmt_fixed(s.open, 0) + "," + fmt_fixed(1000 * s.slip, 4) + "," + fmt_fixed(1000 * s.opening, 4) + "," +
           (s.slip > 0 ? fmt_fixed(s.where.x, 1) + "," + fmt_fixed(s.where.y, 1) + "," + fmt_fixed(-s.where.z, 1) : ",,") + "\n";
    write_file(dir / "fault_slip.csv", t);
    t = "sides,fault,time_yr,x_m,y_m,depth_m,area_m2,state,slip_mm,slip_x_mm,slip_y_mm,slip_up_mm,opening_mm,effective_normal_stress_mpa,shear_stress_mpa,strength_mpa,margin_mpa\n";
    for (auto& c : cases_)
      for (size_t q = 0; q < moved_[c.name].size(); ++q)
        for (size_t k = 0; k < law_.size(); ++k) {
          const auto& f = moved_[c.name][q].faults[k];
          if (!frictional_[Z(f.fault)]) continue;
          t += c.name + "," + m_.fault_names[Z(f.fault)] + "," + fmt_fixed(M_.times.si(q) / kYearS, 6) + "," + fmt_fixed(f.x.x, 1) + "," + fmt_fixed(f.x.y, 1) + "," + fmt_fixed(-f.x.z, 1) + "," + fmt_fixed(f.area, 0) + "," +
               (f.status == geomech::FaultStatus::Stick ? "stick" : f.status == geomech::FaultStatus::Slip ? "slip" : "open") + "," + fmt_fixed(1000 * norm(f.slip), 4) + "," + fmt_fixed(1000 * f.slip.x, 4) + "," + fmt_fixed(1000 * f.slip.y, 4) + "," +
               fmt_fixed(1000 * f.slip.z, 4) + "," + fmt_fixed(1000 * f.opening, 4) + "," + cell_text(f.normal, kMPa, 4) + "," + cell_text(f.shear, kMPa, 4) + "," + cell_text(f.strength, kMPa, 4) + "," +
               cell_text(std::min(f.normal, (f.strength - f.shear) / law_[k].friction), kMPa, 4) + "\n";
        }
    write_file(dir / "fault_nodes.csv", t);
  }
  if (M_.fault_points.present && !overlaps_.empty()) {
    std::string t = "sides,fault,along_m,down_dip_m,x_m,y_m,depth_m,time_yr,footwall_normal_mpa,footwall_shear_mpa,footwall_margin_mpa,hanging_wall_normal_mpa,hanging_wall_shear_mpa,hanging_wall_margin_mpa,fault_normal_mpa,fault_shear_mpa,slip_mm,opening_mm\n";
    const auto points = fixed_points();
    auto rows = [&](const std::string& sides, double time, const std::vector<fem::Stress6>* change, const std::vector<double>* dp, const std::vector<geomech::FaultNodeResult>* nodes) {
      for (auto& [uv, p] : points) {
        t += sides + "," + m_.fault_names[Z(p.fault)] + "," + fmt_fixed(uv[0], 0) + "," + fmt_fixed(uv[1], 0) + "," + fmt_fixed(p.position.x, 1) + "," + fmt_fixed(p.position.y, 1) + "," + fmt_fixed(-p.position.z, 1) + "," + fmt_fixed(time / kYearS, 6);
        double q[2] = {0, 0};
        if (dp)
          for (size_t i = 0; i < 4; ++i) {
            if (p.node0[i] >= 0) q[0] += p.n0[i] * (*dp)[Z(p.node0[i])];
            if (p.node1[i] >= 0) q[1] += p.n1[i] * (*dp)[Z(p.node1[i])];
          }
        bool higher = false;
        for (auto& s : M_.faults)
          if (s.fault == m_.fault_names[Z(p.fault)]) higher = s.pressure == "higher";
        const auto [mu, cohesion] = strength(p.fault);
        for (int face : {p.face0, p.face1}) {
          const size_t cell = Z(m_.walls[Z(face)].cell);
          Drained s = before(cell, p.position);
          if (change)
            for (size_t k = 0; k < 6; ++k) s.stress[k] += (*change)[cell][k];
          const OnFault r = on_fault(s.stress, s.pressure + (higher ? std::max(q[0], q[1]) : 0.5 * (q[0] + q[1])), p.normal, mu, cohesion);
          t += "," + cell_text(r.normal, kMPa, 4) + "," + cell_text(r.shear, kMPa, 4) + "," + cell_text(r.margin, kMPa, 4);
        }
        // what the fault itself carries, between the fault nodes
        double sum = 0, normal = 0, open = 0;
        Vec3 shear, slip;
        for (size_t i = 0; i < 4; ++i) {
          const auto it = p.node0[i] < 0 ? node_at_.end() : node_at_.find({p.fault, p.node0[i]});
          if (it == node_at_.end()) continue;
          const size_t k = it->second;
          sum += p.n0[i];
          normal += p.n0[i] * (nodes ? (*nodes)[k].normal : law_[k].normal0);
          shear += (nodes ? (*nodes)[k].traction : law_[k].shear0) * p.n0[i];
          if (nodes) { slip += (*nodes)[k].slip * p.n0[i]; open += p.n0[i] * (*nodes)[k].opening; }
        }
        if (sum > 0) t += "," + cell_text(normal / sum, kMPa, 4) + "," + cell_text(norm(shear) / sum, kMPa, 4) + "," + fmt_fixed(1000 * norm(slip) / sum, 4) + "," + fmt_fixed(1000 * open / sum, 4);
        else t += ",,,,";
        t += "\n";
      }
    };
    rows("before", 0, nullptr, nullptr, nullptr);
    for (auto& c : cases_)
      for (size_t q = 0; q < moved_[c.name].size(); ++q) rows(c.name, M_.times.si(q), &moved_[c.name][q].stress, &c.flow.at_times[q], &moved_[c.name][q].faults);
    write_file(dir / "fault_points_stress.csv", t);
  }
  // the start: balanced stress, and what the balance changed
  std::vector<double> stress, change;
  const auto field = fem::cell_means(m_, [&](size_t cell, const Vec3& x) { return before(cell, x).stress; });
  for (size_t c = 0; c < m_.cells(); ++c)
    for (size_t k : {0U, 1U, 2U, 3U, 5U, 4U}) {  // the order of VTK
      stress.push_back(field[c][k]);
      change.push_back(-start_.change[c][k]);
    }
  io::write_vtu_cells(m_, dir / "cells_before.vtu", {}, {{"total_stress_Pa", &stress, 0, 6}, {"changed_by_balance_Pa", &change, 0, 6}});
}

/// Points at a fixed spacing on every fault, by fault and place.
std::vector<std::pair<std::array<double, 2>, fem::WallPoint>> Run::fixed_points() const {
  const double h = M_.fault_points.si();
  std::vector<std::pair<std::array<double, 2>, fem::WallPoint>> points;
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
        points.push_back({p, fem::wall_point_at(m_, o, p)});
      }
  }
  std::sort(points.begin(), points.end(), [](auto& a, auto& b) { return std::tie(a.second.fault, a.first[0], a.first[1]) < std::tie(b.second.fault, b.first[0], b.first[1]); });
  return points;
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
  if (M_.two_fluids()) {
    t = "sides,time_yr,quantity,name," + std::string(key()) + "_mt\n";
    std::string outline_text = "sides,time_yr,line,x_m,y_m\n";
    for (auto& q : r_.plume) {
      const std::string head = q.sides + "," + fmt_fixed(q.time / kYearS, 6) + ",";
      for (auto& [name, v] : {std::pair{"put_in", q.injected}, {"can_move", q.free}, {"trapped", q.trapped}, {"out_of_the_sides", q.outflow}, {"taken_out", q.produced}}) t += head + name + ",," + fmt_fixed(1e-9 * v, 6) + "\n";
      if (M_.gas.present) {
        t += head + "dissolved,," + fmt_fixed(1e-9 * q.dissolved, 6) + "\n";
        for (auto& g : q.parts)
          for (auto& [name, v] : {std::pair{"put_in", g.injected}, {"can_move", g.free}, {"trapped", g.trapped}, {"dissolved", g.dissolved}, {"out_of_the_sides", g.outflow}, {"taken_out", g.produced}}) t += head + name + "," + g.gas + "," + fmt_fixed(1e-9 * v, 9) + "\n";
      }
      for (auto& [u, v] : q.in_unit) t += head + "in_unit," + u + "," + fmt_fixed(1e-9 * v, 6) + "\n";
      for (auto& [f, v] : q.through_fault) t += head + "through_fault," + f + "," + fmt_fixed(1e-9 * v, 6) + "\n";
    }
    for (auto& [side, states] : states_)
      for (auto& s : states) {
        int line = 0;
        for (auto& l : repr::contour_lines(footprint(s.cell_gas), outline())) {
          for (auto& p : l) outline_text += side + "," + fmt_fixed(s.time / kYearS, 6) + "," + std::to_string(line) + "," + fmt_fixed(p.x, 1) + "," + fmt_fixed(p.y, 1) + "\n";
          ++line;
        }
      }
    write_file(dir / (std::string(key()) + ".csv"), t);
    write_file(dir / "plume_outline.csv", outline_text);
  }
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
    t = "sides,fault,along_m,down_dip_m,x_m,y_m,depth_m,time_yr,footwall_change_mpa,hanging_wall_change_mpa\n";
    const auto points = fixed_points();
    for (auto& c : cases_)
      for (auto& [uv, p] : points)
        for (size_t q = 0; q < c.flow.at_times.size(); ++q) {
          double a = 0, b = 0;
          for (size_t i = 0; i < 4; ++i) {
            if (p.node0[i] >= 0) a += p.n0[i] * c.flow.at_times[q][Z(p.node0[i])];
            if (p.node1[i] >= 0) b += p.n1[i] * c.flow.at_times[q][Z(p.node1[i])];
          }
          t += c.name + "," + m_.fault_names[Z(p.fault)] + "," + fmt_fixed(uv[0], 0) + "," + fmt_fixed(uv[1], 0) + "," + fmt_fixed(p.position.x, 1) + "," + fmt_fixed(p.position.y, 1) + "," + fmt_fixed(-p.position.z, 1) + "," +
               fmt_fixed(M_.times.si(q) / kYearS, 6) + "," + fmt_fixed(a / kMPa, 4) + "," + fmt_fixed(b / kMPa, 4) + "\n";
        }
    write_file(dir / "fault_points.csv", t);
  }
  if (!start_.change.empty()) write_stress(dir);
  if (!o_.cells) return;
  // meshes with results for ParaView: cells and fault walls per output time, with a time index
  for (auto& c : cases_) {
    std::string pc = "<?xml version=\"1.0\"?>\n<VTKFile type=\"Collection\" version=\"0.1\" byte_order=\"LittleEndian\">\n<Collection>\n", pw = pc;
    for (size_t q = 0; q < c.flow.at_times.size(); ++q) {
      const std::string cells = "cells_" + c.name + "_" + std::to_string(q + 1) + ".vtu", walls = "faults_" + c.name + "_" + std::to_string(q + 1) + ".vtu", yr = fmt_fixed(M_.times.si(q) / kYearS, 6);
      std::vector<double> kh;
      for (auto& k : rock_.k) kh.push_back(k[0] / 9.869233e-16);
      std::vector<io::MeshValues> at_nodes{{"pressure_change_Pa", &c.flow.at_times[q], 0}}, in_cells{{"permeability_mD", &kh, 9}, {"porosity", &rock_.phi, 4}};
      if (M_.temperature) at_nodes.push_back({"temperature_change_K", &c.flow.warmer[q], 4});
      const auto* two = M_.two_fluids() ? &states_.at(c.name).at(q) : nullptr;
      std::vector<std::pair<std::string, std::vector<double>>> fractions;
      std::vector<double> in_brine;
      if (two) {
        at_nodes.push_back({"brine_pressure_Pa", &two->water_pressure, 0});
        at_nodes.push_back({M_.gas.present ? "gas_pressure_Pa" : "co2_pressure_Pa", &two->gas_pressure, 0});
        if (M_.gas.present) {
          at_nodes.push_back({"dissolved_share", &two->dissolved_share, 6});
          for (int g = 0; g < fluidprops::kGases; ++g) {
            std::vector<double> y;
            for (auto& a : two->composition) y.push_back(a[Z(g)]);
            if (std::any_of(y.begin(), y.end(), [](double v) { return v > 0; })) fractions.push_back({std::string("gas_fraction_") + fluidprops::name(g), std::move(y)});
          }
          for (auto& [n, y] : fractions) at_nodes.push_back({n.c_str(), &y, 6});
        }
      }
      std::vector<double> stress, strain, flowed, compacted, at_limit;
      if (const auto it = moved_.find(c.name); it != moved_.end() && q < it->second.size()) {
        const Moved& v = it->second[q];
        const auto field = fem::cell_means(m_, [&](size_t cell, const Vec3& x) { return before(cell, x).stress; });
        for (size_t cell = 0; cell < m_.cells(); ++cell)
          for (size_t k : {0U, 1U, 2U, 3U, 5U, 4U}) {  // the order of VTK: xx, yy, zz, xy, yz, xz
            stress.push_back(field[cell][k] + v.stress[cell][k]);
            strain.push_back(1e6 * v.strain[cell][k]);
          }
        at_nodes.push_back({"displacement_m", &v.u, 6, 3});
        in_cells.push_back({"total_stress_Pa", &stress, 0, 6});
        in_cells.push_back({"strain_change_1e-6", &strain, 4, 6});
        if (!v.yields.empty()) {
          flowed = v.plastic_strain;
          for (double& e : flowed) e *= 1e6;
          at_limit.assign(v.yields.begin(), v.yields.end());
          in_cells.push_back({"plastic_shear_strain_1e-6", &flowed, 4});
          if (!v.compaction.empty()) {
            compacted = v.compaction;
            for (double& e : compacted) e *= 1e6;
            in_cells.push_back({"plastic_compaction_1e-6", &compacted, 4});
          }
          in_cells.push_back({"at_its_strength", &at_limit, 0});
        }
      }
      if (two) in_cells.push_back({M_.gas.present ? "gas_saturation" : "co2_saturation", &two->cell_gas, 6});
      if (two && M_.gas.present) {
        in_brine = two->cell_dissolved;
        for (size_t cell = 0; cell < in_brine.size(); ++cell) in_brine[cell] /= cell_volume(m_, cell);
        in_cells.push_back({"dissolved_gas_kg_per_m3", &in_brine, 6});
      }
      io::write_vtu_cells(m_, dir / cells, at_nodes, in_cells);
      pc += "<DataSet timestep=\"" + yr + "\" part=\"0\" file=\"" + cells + "\"/>\n";
      std::vector<io::MeshValues> on_walls{{"pressure_change_Pa", &c.face[q], 0}};
      std::vector<std::vector<double>> v;
      if (const auto it = moved_.find(c.name); it != moved_.end() && q < it->second.size()) {
        using N = geomech::FaultNodeResult;
        const auto& f = it->second[q].faults;
        v = {on_faces(f, [](const N& a) { return a.normal; }), on_faces(f, [](const N& a) { return a.shear; }), on_faces(f, [](const N& a) { return norm(a.slip); }), on_faces(f, [](const N& a) { return a.opening; }),
             on_faces(f, [](const N& a) { return a.status == geomech::FaultStatus::Stick ? 0.0 : 1.0; })};
        on_walls.push_back({"effective_normal_stress_Pa", &v[0], 0});
        on_walls.push_back({"shear_stress_Pa", &v[1], 0});
        on_walls.push_back({"slip_m", &v[2], 7});
        on_walls.push_back({"opening_m", &v[3], 7});
        on_walls.push_back({"share_sliding_or_open", &v[4], 3});
      }
      if (!m_.walls.empty()) io::write_vtu_walls(m_, dir / walls, on_walls);
      pw += "<DataSet timestep=\"" + yr + "\" part=\"0\" file=\"" + walls + "\"/>\n";
    }
    const std::string end = "</Collection>\n</VTKFile>\n";
    write_file(dir / ("cells_" + c.name + ".pvd"), pc + end);
    if (!m_.walls.empty()) write_file(dir / ("faults_" + c.name + ".pvd"), pw + end);
  }
}

/// The part of the description that a restart must share with the run before, and the times and rates, which may go on differently.
void Run::restart_check() {
  desc::Node same = d_.resolved;
  if (desc::Node* q = same.get("simulate")) {
    if (desc::Node* o = q->get("output")) o->set("times", desc::Node::make_seq());
    if (desc::Node* w = q->get("wells"))
      for (auto& x : w->seq) x.set("schedule", desc::Node::make_seq());
  }
  std::string all = std::string(build_info().version) + "\n" + desc::to_json(same);
  for (auto& in : d_.inputs) {
    std::error_code ec;
    all += "\n" + in.path + " " + (fs::exists(in.resolved, ec) ? sha256_file(in.resolved) : std::string("missing"));
  }
  if (!M_.mesh.path.empty()) {
    const fs::path p = fs::path(M_.mesh.path).is_absolute() ? fs::path(M_.mesh.path) : d_.file.parent_path() / M_.mesh.path;
    std::error_code ec;
    if (fs::exists(p, ec)) all += "\n" + sha256_file(p);
  }
  auto schedule = [&](double until) {  // the rates up to a time
    std::string t;
    for (auto& w : M_.wells)
      for (auto& q : w.schedule)
        if (q.from.si() < until) t += "rate " + w.well + "/" + w.completion + " " + fmt_shortest(q.from.si()) + " " + fmt_shortest(q.rate.si()) + " " + (q.max_pressure.present ? fmt_shortest(q.max_pressure.si()) : "-") + "\n";
    return t;
  };
  auto times = [&](double until) {
    std::string t;
    for (size_t k = 0; k < M_.times.values.size(); ++k)
      if (M_.times.si(k) <= until) t += "time " + fmt_shortest(M_.times.si(k)) + "\n";
    return t;
  };
  const std::string head = "description " + sha256_hex(all) + "\n";
  if (o_.restart_files) {
    fs::create_directories(out_ / "simulate" / "restart");
    write_file(out_ / "simulate" / "restart" / "run.txt", head + times(1e300) + schedule(1e300));
  }
  if (o_.restart.empty()) return;
  const fs::path file = o_.restart / "simulate" / "restart" / "run.txt";
  std::error_code ec;
  if (!fs::exists(file, ec)) throw Error(ErrorCode::InvalidArgument, "restart: " + file.generic_string() + " is not there; is this the output folder of a simulation?");
  const std::string old = read_file(file);
  if (old.compare(0, head.size(), head) != 0)
    throw Error(ErrorCode::InvalidArgument, "restart: the description differs from that of the earlier run, or another version of Stratonix made it. Only later output times and later rates may differ");
  for (auto& e : fs::directory_iterator(o_.restart / "simulate" / "restart"))
    if (e.path().extension() == ".bin") {
      Archive a(read_file(e.path()));
      double t = 0;
      keep(a, t);
      reached_ = std::max(reached_, t);
    }
  std::string old_times;
  std::vector<std::pair<double, std::string>> old_rates;
  std::istringstream lines(old.substr(head.size()));
  for (std::string l; std::getline(lines, l);) {
    if (l.rfind("time ", 0) == 0) {
      if (std::stod(l.substr(5)) <= reached_) old_times += l + "\n";
    } else {
      std::istringstream f(l);
      std::string kind, well, from;
      f >> kind >> well >> from;
      old_rates.push_back({std::stod(from), l + "\n"});
    }
  }
  const double end = M_.times.si(M_.times.values.size() - 1);
  if (end < reached_) throw Error(ErrorCode::InvalidArgument, "restart: the earlier run goes on to " + num(reached_ / kYearS) + " yr, beyond the last output time now");
  std::string before;
  for (auto& [t, l] : old_rates)
    if (t < reached_) before += l;
  if (times(reached_) != old_times || schedule(reached_) != before)
    throw Error(ErrorCode::InvalidArgument, "restart: the output times and rates up to " + num(reached_ / kYearS) + " yr must be those of the earlier run");
}
std::string Run::kept(const std::string& name) const {
  if (o_.restart.empty()) return {};
  const fs::path p = o_.restart / "simulate" / "restart" / (name + ".bin");
  std::error_code ec;
  if (!fs::exists(p, ec)) return {};  // the earlier run was stopped before
  const std::string bytes = read_file(p);
  if (o_.restart_files) write_file(out_ / "simulate" / "restart" / (name + ".bin"), bytes);
  return bytes.substr(std::min<size_t>(sizeof(double), bytes.size()));
}
void Run::keep_file(const std::string& name, double time, const std::string& bytes) const {
  if (!o_.restart_files) return;
  Archive head;
  keep(head, time);
  const fs::path p = out_ / "simulate" / "restart" / (name + ".bin"), next = out_ / "simulate" / "restart" / (name + ".new");
  write_file(next, head.bytes() + bytes);  // a run that is stopped while it writes leaves the file before
  fs::rename(next, p);
}

SimulateResult Run::run() {
  if (!M_.present) throw Error(ErrorCode::InvalidArgument, "the description has no simulate block");
  ensure_new_output_dir(out_);
  restart_check();
  say("Stratonix simulation (STX-TN-19)");
  say("model: " + d_.model.name + " " + d_.model.version);
  say("pressures are changes against the state before injection unless stated otherwise; depths are positive down\n");
  const bool good = model();
  if (good) {
    mesh();
    properties();
    wells();
    sides();
    temperature();
    if (M_.coupling != "none") initial_stress();
    solve();
    faults();
    if (M_.coupling != "none") {
      respond();
      stability();
    }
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
  if (M_.two_fluids()) {
    std::vector<fig::TimeSeries> mass, area;
    std::vector<fig::TimePanel> by_side;  // with simulate.gas a panel for each kind of side: there is more to tell apart
    for (auto& k : cases_) {
      const std::string sides = M_.gas.present ? "" : k.name + " sides, ";
      fig::TimeSeries in{sides + "put in", {0}, {0}}, free{sides + "can move", {}, {}}, stuck{sides + "trapped", {0}, {0}}, brine{sides + "dissolved", {}, {}}, out{sides + "out of the sides", {0}, {0}}, taken{sides + "taken out", {0}, {0}}, map{k.name + " sides", {}, {}};
      for (auto& q : r_.plume) {
        if (q.sides != k.name) continue;
        for (auto [series, value] : {std::pair{&in, q.injected}, {&free, q.free}, {&stuck, q.trapped}, {&brine, q.dissolved}, {&out, q.outflow}, {&taken, q.produced}}) { series->time.push_back(q.time / kYearS); series->value.push_back(1e-9 * value); }
        map.time.push_back(q.time / kYearS);
        map.value.push_back(1e-6 * q.area);
      }
      area.push_back(map);
      if (M_.gas.present) {
        std::vector<fig::TimeSeries> v{in, free, stuck};
        if (M_.gas.dissolves) v.push_back(brine);
        if (std::any_of(taken.value.begin(), taken.value.end(), [](double x) { return x > 0; })) v.push_back(taken);
        if (k.name == "open") v.push_back(out);
        by_side.push_back({(k.name == "open" ? "Open sides (Mt)" : "Closed sides (Mt)"), v});
        continue;
      }
      if (k.name == cases_[0].name) mass.push_back(in);  // the same with both kinds of side, unless a well meets its limit
      mass.push_back(stuck);
      if (k.name == "open") mass.push_back(out);
    }
    if (M_.gas.present) {
      by_side.push_back({"Plume (km2)", area});
      put(fig::time_series_figure(c, "gas", "Where the gas is, with open and with closed sides, and the area of the plume on the map, at the output times", by_side), "simulate_gas", "masses", "Gas", "Where the gas is, and area of the plume, against time, with open and closed sides.");
    } else {
      put(fig::time_series_figure(c, "CO2", "CO2 put in, trapped, and lost through the open sides, and the area of the plume on the map, at the output times", {{"CO2 (Mt)", mass}, {"Plume (km2)", area}}), "simulate_co2", "co2", "CO2",
          "CO2 and area of the plume against time, with open and closed sides.");
    }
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
      if (r_.stresses.empty()) {
        if (!b.time.empty()) margin.push_back(std::move(b));
        if (!h.time.empty()) margin.push_back(std::move(h));
        continue;
      }
      // with mechanics: the margin from the calculated stress alone; the two simple ones stay in the tables
      fig::TimeSeries q{k.name + " sides", {}, {}};
      for (auto& p : r_.stresses)
        if ((p.sides == k.name || p.sides == "before") && p.fault == m_.fault_names[f] && std::isfinite(p.margin)) { q.time.push_back(p.time / kYearS); q.value.push_back(p.margin / kMPa); }
      if (!q.time.empty()) margin.push_back(std::move(q));
    }
    std::vector<fig::TimePanel> panels{{"Highest pressure change (MPa)", high}};
    if (!margin.empty()) panels.push_back({r_.stresses.empty() ? "Smallest margin (MPa)" : "Smallest margin, calculated stress (MPa)", margin});
    const bool slides = !frictional_.empty() && frictional_[f];
    if (slides) {
      std::vector<fig::TimeSeries> slip;
      for (auto& k : cases_) {
        fig::TimeSeries q{k.name + " sides", {0}, {0}};
        for (auto& p : r_.slips)
          if (p.sides == k.name && p.fault == m_.fault_names[f]) { q.time.push_back(p.time / kYearS); q.value.push_back(1000 * p.slip); }
        slip.push_back(std::move(q));
      }
      panels.push_back({"Largest slip (mm)", slip});
    }
    put(fig::time_series_figure(c, "fault " + m_.fault_names[f], std::string("Highest pressure change on the fault, what is left to slip or opening") + (slides ? ", and slip" : "") + ", at the output times", panels), "simulate_fault", m_.fault_names[f],
        "fault " + m_.fault_names[f], std::string("Highest pressure change, smallest margin") + (slides ? " and largest slip" : "") + " against time.");
  }
}
}  // namespace

std::vector<std::pair<std::string, double>> key_numbers(const SimulateResult& r) {
  std::vector<std::pair<std::string, double>> k;
  auto add = [&](const std::string& name, const std::string& sides, double v) {
    if (std::isfinite(v)) k.push_back({name + ", " + sides + " sides", v});
  };
  std::vector<std::string> kinds, faults;
  auto once = [](std::vector<std::string>& v, const std::string& n) { if (std::find(v.begin(), v.end(), n) == v.end()) v.push_back(n); };
  for (auto& p : r.faults) { once(kinds, p.sides); once(faults, p.fault); }
  for (auto& p : r.plume) once(kinds, p.sides);
  for (auto& p : r.uplift) once(kinds, p.sides);
  for (auto& side : kinds) {
    for (auto& f : faults) {
      double rise = kNaN, margin = kNaN, sliding = kNaN, slip = kNaN;
      for (auto& p : r.faults)
        if (p.sides == side && p.fault == f) {
          rise = std::fmax(rise, std::fmax(p.highest[0], p.highest[1]));
          if (r.stresses.empty()) margin = std::fmin(margin, std::fmin(p.margin, p.margin_held));
        }
      for (auto& p : r.stresses)  // the calculated stress where there is one
        if (p.sides == side && p.fault == f) margin = std::fmin(margin, p.margin);
      for (auto& p : r.slips)
        if (p.sides == side && p.fault == f) { sliding = std::fmax(sliding, p.sliding); slip = std::fmax(slip, p.slip); }
      add("Highest pressure rise at fault " + f + " (MPa)", side, rise / kMPa);
      add("Smallest margin of fault " + f + " (MPa)", side, margin / kMPa);
      add("Largest sliding area of fault " + f + " (km2)", side, 1e-6 * sliding);
      add("Largest slip of fault " + f + " (mm)", side, 1000 * slip);
    }
    double up = kNaN;
    for (auto& p : r.uplift)
      if (p.sides == side) up = std::fmax(up, p.highest);
    add("Highest uplift (mm)", side, 1000 * up);
    const Plume* last = nullptr;
    for (auto& p : r.plume)
      if (p.sides == side) last = &p;
    if (!last) continue;
    add("Gas put in (Mt)", side, 1e-9 * last->injected);
    add("Gas trapped at the end (Mt)", side, 1e-9 * last->trapped);
    if (!last->parts.empty()) add("Gas dissolved at the end (Mt)", side, 1e-9 * last->dissolved);
    if (last->produced > 0) add("Gas taken out (Mt)", side, 1e-9 * last->produced);
    add("Plume at the end (km2)", side, 1e-6 * last->area);
    for (auto& [f, v] : last->through_fault) add("Gas through fault " + f + " (Mt)", side, 1e-9 * v);
  }
  return k;
}
SimulateResult run_simulate(const desc::Description& d, const fs::path& out, const SimulateOptions& o) { return Run(d, out, o).run(); }

}  // namespace stratonix
