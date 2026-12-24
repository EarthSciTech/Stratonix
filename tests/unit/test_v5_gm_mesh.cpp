// Geomechanics: meshes with clean faults (STX-TN-19 section 10.2, tests M1 to M12). Written first
// (part GM-0); parts GM-2 to GM-6 make them pass. The limits are those of the note. The generated
// meshes are made from Stratonix's own example models through the Model interface; the two .msh
// files were written by the note's reference script (Appendix B) with an independent writer.
#include <cstdio>
#include <set>
#include <filesystem>
#include <fstream>
#include <map>
#include <sstream>

#include "gm_fixture.hpp"
#include "v2_fixture.hpp"
#include "stratonix/core/error.hpp"
#include "stratonix/core/util.hpp"
#include "stratonix/io/volume_mesh.hpp"

using namespace stratonix;
using namespace gmfx;
namespace fs = std::filesystem;

namespace {

ModelPtr example(const std::string& name) {
  register_all_plugins();
  auto d = desc::load_description(stxtest::source_dir() + "/examples/" + name + ".yaml");
  BuildOptions o;
  return build_only(d, o).model;
}
/// Two planar normal faults that dip towards each other and cross at depth; the younger one offsets the older.
ModelPtr crossing_faults() {
  using namespace v2fx;
  return build_text(model_yaml(planar_fault("F1", "2", "[4300, 5000] m", "1000 m", "10 deg", "60 deg", "100000 m", "max: " + q("60 m"), "dip_slip") +
                               planar_fault("F2", "1", "[5700, 5000] m", "1000 m", "205 deg", "55 deg", "100000 m", "max: " + q("90 m"), "dip_slip")));
}
repr::MesherOptions options(const std::string& mesher, double fault = 250, double far = 1000, double layer = 100) {
  repr::MesherOptions o;
  o.mesher = mesher;
  o.size_fault = o.size_well = fault;
  o.size_far = far;
  o.layer_default = layer;
  return o;
}
struct Box {
  Vec3 lo{1e300, 1e300, 1e300}, hi{-1e300, -1e300, -1e300};
  explicit Box(const VolumeMesh& m) {
    for (auto& p : m.nodes) {
      lo = {std::min(lo.x, p.x), std::min(lo.y, p.y), std::min(lo.z, p.z)};
      hi = {std::max(hi.x, p.x), std::max(hi.y, p.y), std::max(hi.z, p.z)};
    }
  }
  double volume() const { return (hi.x - lo.x) * (hi.y - lo.y) * (hi.z - lo.z); }
  bool side(const Vec3& p) const {
    return std::min({p.x - lo.x, hi.x - p.x, p.y - lo.y, hi.y - p.y, p.z - lo.z, hi.z - p.z}) < 1e-6;
  }
};
/// Joined walls of every fault, with the largest uncovered share of a face.
std::vector<Overlap> join(const Model* model, const VolumeMesh& m, double& uncovered) {
  std::vector<Overlap> all;
  uncovered = 0;
  for (std::size_t f = 0; f < m.fault_names.size(); ++f) {
    const int k = static_cast<int>(f);
    auto r = repr::overlap_polygons(m, k, model ? repr::fault_coordinates(*model, k) : repr::fitted_plane_coordinates(m, k), model);
    all.insert(all.end(), r.overlaps.begin(), r.overlaps.end());
    uncovered = std::max(uncovered, r.uncovered);
  }
  return all;
}
/// Checks C46 to C48 on a generated mesh. `curved`: the volume is that of a mesh with chords (limit 1e-4).
VolumeMesh mesh_checks(const Model& model, const repr::MesherOptions& o, bool curved, std::vector<Overlap>* ov = nullptr, bool layered = true) {
  const auto r = repr::generate_mesh(model, o);
  const auto q = volume_mesh_quality(r.mesh);
  const auto c = repr::clean_faults(model, r.mesh);
  double uncovered = 0;
  auto joined = join(&model, r.mesh, uncovered);
  const Box b(r.mesh);
  const double dv = std::fabs(q.volume / b.volume() - 1);
  std::printf("  %s: %zu nodes, %zu cells, %zu wall faces, %zu overlaps\n  smallest Jacobian %.4g m3, volume against the block %.3g, smallest cell angle %.3g deg, map angle %.3g deg\n"
              "  largest distance of a wall node from its fault %.3g m, uncovered share of a wall face %.3g\n",
              r.mesher.c_str(), r.mesh.nodes.size(), r.mesh.cells(), r.mesh.walls.size(), joined.size(), q.min_jacobian, dv, q.min_angle, r.min_map_angle, c.max_distance, uncovered);
  CHECK(q.min_jacobian > 0);
  CHECK(q.min_volume >= 1e-6);
  CHECK(dv <= (curved ? 1e-4 : 1e-9));
  CHECK(q.open_faces == 0);
  CHECK(q.shared_by_more == 0);
  CHECK(c.max_distance <= 1e-6);
  CHECK(c.crossing_fault == 0);
  CHECK(c.crossing_unit == 0);
  CHECK(uncovered <= 1e-6);
  CHECK(!r.mesh.walls.empty());
  if (layered) CHECK(r.min_map_angle >= 20);
  // overlaps that join different units: a grid that pairs layer with layer misses these
  std::size_t other = 0;
  for (auto& x : joined)
    other += r.mesh.cell_unit[static_cast<std::size_t>(r.mesh.walls[static_cast<std::size_t>(x.face0)].cell)] !=
             r.mesh.cell_unit[static_cast<std::size_t>(r.mesh.walls[static_cast<std::size_t>(x.face1)].cell)];
  std::printf("  overlaps that join different units: %zu\n", other);
  CHECK(other >= 1);
  if (ov) *ov = joined;
  return r.mesh;
}

/// Pressure through open faults (1 mm thick, as permeable as the host): a linear field and a curved one.
void flow_through_walls(const VolumeMesh& m, const std::vector<Overlap>& ov, double linear_limit) {
  const Box b(m);
  flow::Input in;
  in.mesh = &m;
  in.overlaps = &ov;
  in.permeability.assign(m.cells(), iso(1.0));
  in.storage.assign(m.cells(), 1.0);
  in.viscosity = 1;
  in.faults.assign(m.fault_names.size(), {1.0, 1e-3});
  auto error = [&](const std::function<double(const Vec3&)>& p0, const std::function<bool(const Vec3&)>& held) {
    in.fixed.clear();
    double lo = 1e300, hi = -1e300, worst = 0;
    for (std::size_t i = 0; i < m.nodes.size(); ++i) {
      const double v = p0(m.nodes[i]);
      lo = std::min(lo, v);
      hi = std::max(hi, v);
      if (held(m.nodes[i])) in.fixed.push_back({static_cast<int>(i), v});
    }
    const auto r = flow::run(in);
    CHECK(r.converged);
    for (std::size_t i = 0; i < m.nodes.size(); ++i) worst = std::max(worst, std::fabs(r.pressure.at(i) - p0(m.nodes[i])));
    return worst / (hi - lo);
  };
  const double e1 = error([](const Vec3& p) { return -1e-3 * p.x; }, [&](const Vec3& p) { return p.x < b.lo.x + 1e-6 || p.x > b.hi.x - 1e-6; });
  const double xc = 0.5 * (b.lo.x + b.hi.x);
  const double e2 = error([&](const Vec3& p) { return 1e-6 * ((p.x - xc) * (p.x - xc) - p.z * p.z); }, [&](const Vec3& p) { return b.side(p); });
  std::printf("  open faults: linear field error %.3g, curved field error %.3g of the range\n", e1, e2);
  CHECK(e1 <= linear_limit);
  CHECK(e2 <= 0.02);
}
/// Uniform stress and a linear displacement field through walls that do not match.
void stress_through_walls(const VolumeMesh& m, const std::vector<Overlap>& ov, double force_limit, double displacement_limit) {
  const Box b(m);
  const fem::Stress6 s{-20e6, -25e6, -30e6, 2e6, 1e6, -1.5e6};
  const auto fi = fem::internal_force(m, std::vector<fem::Stress6>(m.cells(), s));
  const auto fw = fem::wall_force(m, ov, s);
  double worst = 0, scale = 0;
  for (std::size_t i = 0; i < m.nodes.size(); ++i) {
    if (b.side(m.nodes[i])) continue;
    for (std::size_t d = 3 * i; d < 3 * i + 3; ++d) {
      worst = std::max(worst, std::fabs(fi.at(d) + fw.at(d)));
      scale = std::max(scale, std::fabs(fi[d]));
    }
  }
  std::printf("  uniform stress: largest unbalanced nodal force / largest nodal force %.3g\n", worst / scale);
  CHECK(worst / scale <= force_limit);
  const double A[3][3] = {{1.0e-4, .3e-4, -.2e-4}, {.1e-4, -.7e-4, .4e-4}, {.25e-4, .15e-4, .5e-4}};
  const double l = E * NU / ((1 + NU) * (1 - 2 * NU)), g = shear_modulus(), tr = A[0][0] + A[1][1] + A[2][2];
  double sm[3][3];
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) sm[i][j] = g * (A[i][j] + A[j][i]) + (i == j ? l * tr : 0.0);
  geomech::Input in;
  in.mesh = &m;
  in.overlaps = &ov;
  in.rock.assign(m.cells(), {E, NU});
  in.fault = [](int, const Vec3&) {
    geomech::FaultPoint f;
    f.normal_stiffness = f.shear_stiffness = 1e12;
    return f;
  };
  in.wall_traction = [&](int, const Vec3&, const Vec3& n) {
    return Vec3{sm[0][0] * n.x + sm[0][1] * n.y + sm[0][2] * n.z, sm[1][0] * n.x + sm[1][1] * n.y + sm[1][2] * n.z, sm[2][0] * n.x + sm[2][1] * n.y + sm[2][2] * n.z};
  };
  in.linear.tolerance = 1e-13;
  std::vector<double> ue;
  double top = 0;
  for (std::size_t i = 0; i < m.nodes.size(); ++i)
    for (int d = 0; d < 3; ++d) {
      const auto& p = m.nodes[i];
      ue.push_back(A[d][0] * p.x + A[d][1] * p.y + A[d][2] * p.z);
      top = std::max(top, std::fabs(ue.back()));
      if (b.side(p)) in.fixed.push_back({static_cast<int>(i), d, ue.back()});
    }
  const auto r = geomech::solve(in);
  worst = 0;
  for (std::size_t i = 0; i < ue.size(); ++i) worst = std::max(worst, std::fabs(r.displacement.at(i) - ue[i]));
  std::printf("  linear displacement field: largest error / largest displacement %.3g\n", worst / top);
  CHECK(worst / top <= displacement_limit);
}

fs::path data(const std::string& f) { return fs::path(stxtest::data_dir()) / "geomechanics" / f; }
/// The file with two walls already separate (tags 100 and 101; six units, tags 1 to 6).
VolumeMesh two_walls() {
  io::MeshLinks l;
  for (int k = 1; k <= 6; ++k) l.units.push_back({"U" + std::to_string(k), k});
  l.faults = {{"F1", false, 100, 101, 0}};
  return io::link_mesh(io::read_volume_mesh(data("import_two_walls.msh")), l);
}
/// The file with two crossing faults as shared surfaces (tags 100 and 110; one unit).
VolumeMesh unsplit() {
  io::MeshLinks l;
  l.units = {{"U1", 1}};
  l.faults = {{"F1", true, 0, 0, 100}, {"F2", true, 0, 0, 110}};
  return io::link_mesh(io::read_volume_mesh(data("import_unsplit.msh")), l);
}
/// C46 for a planar fault, which may end inside the mesh.
struct PlanarCheck {
  double off = 0;                         ///< largest distance of a wall node from the plane of the fault
  int beyond = 0, across = 0, wrong = 0;  ///< cells that cross the plane beyond the tip; the fault itself; cells on the wrong side of their wall
};
PlanarCheck planar_fault_kept(const VolumeMesh& m, int fault) {
  auto node = [&](int k) { return m.nodes[static_cast<std::size_t>(k)]; };
  PlanarCheck r;
  Vec3 n, at;
  double largest = 0;
  for (auto& w : m.walls) {  // the plane of the largest face
    if (w.fault != fault) continue;
    const Vec3 v = cross(node(w.node[1]) - node(w.node[0]), node(w.node[2]) - node(w.node[0]));
    if (norm(v) > largest) { largest = norm(v); n = normalized(v); at = node(w.node[0]); }
  }
  if (n.z < 0) n = n * -1.0;
  std::map<int, int> side;  // cell -> wall
  for (auto& w : m.walls) {
    if (w.fault != fault) continue;
    side[w.cell] = w.wall;
    for (int k : w.node)
      if (k >= 0) r.off = std::max(r.off, std::fabs(dot(node(k) - at, n)));
  }
  auto on_fault = [&](const Vec3& p) {  // inside a face of the footwall (triangles here)
    for (auto& w : m.walls) {
      if (w.fault != fault || w.wall != 0) continue;
      bool in = true;
      const Vec3 a = node(w.node[0]), b = node(w.node[1]), c = node(w.node[2]), t = cross(b - a, c - a);
      for (auto [q, s] : {std::pair{a, b}, {b, c}, {c, a}}) in = in && dot(cross(s - q, p - q), t) > 0;
      if (in) return true;
    }
    return false;
  };
  for (std::size_t c = 0; c < m.cells(); ++c) {
    std::vector<std::pair<Vec3, double>> k;
    double lo = 0, hi = 0;
    for (std::size_t q = m.start[c]; q < m.start[c + 1]; ++q) {
      k.push_back({node(m.cell_nodes[q]), dot(node(m.cell_nodes[q]) - at, n)});
      lo = std::min(lo, k.back().second);
      hi = std::max(hi, k.back().second);
    }
    const auto it = side.find(static_cast<int>(c));
    if (it != side.end() && (it->second == 1) != (hi > -lo)) ++r.wrong;
    if (std::min(-lo, hi) <= 1e-6) continue;
    Vec3 mid;  // middle of the part of the plane inside the cell
    int cuts = 0;
    for (auto& [p, dp] : k)
      for (auto& [q, dq] : k)
        if (dp < 0 && dq > 0) { mid += p + (q - p) * (dp / (dp - dq)); ++cuts; }
    ++(on_fault(mid / static_cast<double>(cuts)) ? r.across : r.beyond);
  }
  return r;
}
/// The same mesh: nodes, cells, units and walls.
bool same(const VolumeMesh& a, const VolumeMesh& b, double tol) {
  if (a.nodes.size() != b.nodes.size() || a.cell_nodes != b.cell_nodes || a.type != b.type || a.walls.size() != b.walls.size()) return false;
  double worst = 0;
  for (std::size_t i = 0; i < a.nodes.size(); ++i) worst = std::max(worst, norm(a.nodes[i] - b.nodes[i]));
  for (std::size_t c = 0; c < a.cells(); ++c)
    if (a.unit_names[static_cast<std::size_t>(a.cell_unit[c])] != b.unit_names[static_cast<std::size_t>(b.cell_unit[c])]) return false;
  auto key = [](const VolumeMesh& m) {
    std::multiset<std::array<int, 6>> s;
    for (auto& w : m.walls) {
      auto n = w.node;
      std::sort(n.begin(), n.end());
      s.insert({w.fault, w.wall, n[0], n[1], n[2], n[3]});
    }
    return s;
  };
  return worst <= tol && key(a) == key(b);
}

}  // namespace

// ------------------------------------------------------------------ generator A (GM-3)
TEST_CASE("M1 oblique fault, layered prisms: C46 to C48") { mesh_checks(*example("oblique_fault"), options("layered"), false); }
TEST_CASE("M2 listric fault, layered prisms: C46 to C48") { mesh_checks(*example("listric_rollover"), options("layered"), true); }
TEST_CASE("M3 splay and relay, layered prisms: C46 to C48") { mesh_checks(*example("fault_system_relay_splay"), options("layered", 150), true); }
TEST_CASE("M9 fault that ends at depth, layered prisms: C46 to C48") { mesh_checks(*example("dome_blind_fault"), options("layered", 150, 1000, 50), true); }
TEST_CASE("M10 unit that pinches out, layered prisms: cells, volume and units") {
  auto model = example("unconformity_onlap_pinchout");
  const auto r = repr::generate_mesh(*model, options("layered"));
  const auto q = volume_mesh_quality(r.mesh);
  const auto c = repr::clean_faults(*model, r.mesh);
  CHECK(q.min_jacobian > 0);
  CHECK(q.open_faces == 0);
  CHECK(q.shared_by_more == 0);
  CHECK(std::fabs(q.volume / Box(r.mesh).volume() - 1) <= 1e-9);
  CHECK(c.crossing_unit == 0);
  // the wedge closes with pyramids or tetrahedra
  CHECK(std::any_of(r.mesh.type.begin(), r.mesh.type.end(), [](CellType t) { return t == CellType::Pyramid || t == CellType::Tetrahedron; }));
}
TEST_CASE("M11 one planar fault, layered prisms: C46 to C48") { mesh_checks(*example("one_fault"), options("layered"), false); }

TEST_CASE("M13 layered prisms on other models: a fault shifted by a younger one, an erosion surface, a reverse fault, growth") {
  // each of these found an error while the generator was written
  for (const char* n : {"fault_stability_injection", "rift_inversion_history", "thrust_repeated_section", "growth_fault"}) {
    std::printf("  %s\n", n);
    mesh_checks(*example(n), options("layered", 300, 1000, 150), true);
  }
}
TEST_CASE("M13a tetrahedra only: C46 to C48, and every cell a tetrahedron") {
  auto o = options("layered");
  o.split_prisms = true;
  for (const char* n : {"oblique_fault", "listric_rollover"}) {
    const auto m = mesh_checks(*example(n), o, true);
    CHECK(std::all_of(m.type.begin(), m.type.end(), [](CellType t) { return t == CellType::Tetrahedron; }));
    CHECK(std::all_of(m.walls.begin(), m.walls.end(), [](const WallFace& w) { return w.node[3] < 0; }));
  }
}
TEST_CASE("M13b rock around the model, thinner layers in one unit, and a well with nodes all the way down") {
  auto model = example("one_fault");
  auto o = options("layered");
  o.sides = 3000;
  o.below = 1500;
  o.size_well = 60;
  o.well_points = {{1000, 2000}, {4600, 1200}};
  o.layer_unit = {0, 25, 0, 0};
  const auto m = mesh_checks(*model, o, false);
  const Box b(m);
  CHECK(b.lo.x == -3000);
  CHECK(b.hi.y == 7000);
  CHECK(b.lo.z == -3500);
  CHECK(b.hi.z == 0);
  for (auto& w : o.well_points) {
    std::vector<double> z;
    for (auto& p : m.nodes)
      if (std::hypot(p.x - w[0], p.y - w[1]) < 1e-9) z.push_back(p.z);
    std::sort(z.begin(), z.end());
    CHECK(z.size() > 20);
    CHECK(z.front() == -3500);
    CHECK(z.back() == 0);
    for (std::size_t k = 1; k < z.size(); ++k) CHECK(z[k] - z[k - 1] <= 100 + 1e-9);
  }
  // unit 1 lies between Top_A and Top_B
  double thickest = 0;
  for (std::size_t c = 0; c < m.cells(); ++c)
    if (m.cell_unit[c] == 1 && m.type[c] == CellType::Prism) {
      const auto* n = m.cell_nodes.data() + m.start[c];
      for (int k = 0; k < 3; ++k) thickest = std::max(thickest, std::fabs(m.nodes[static_cast<std::size_t>(n[k])].z - m.nodes[static_cast<std::size_t>(n[k + 3])].z));
    }
  CHECK(thickest <= 25 + 1e-9);
  CHECK(thickest > 15);
}
TEST_CASE("M13c what layered prisms cannot follow is refused, with the place") {
  auto why = [&](const Model& m) -> std::string {
    try { repr::generate_mesh(m, options("layered")); } catch (const Error& e) { return e.code() == ErrorCode::Build ? e.what() : ""; }
    return "";
  };
  const auto cross = why(*crossing_faults());
  std::printf("  %s\n", cross.c_str());
  CHECK(cross.find("cross near") != std::string::npos);
  for (const char* n : {"thrust_duplex", "synthetic_fold_two_faults", "fault_bend_fold"}) {
    const auto w = why(*example(n));
    std::printf("  %s: %s\n", n, w.c_str());
    CHECK(w.find("near") != std::string::npos || w.find("at x") != std::string::npos);
    CHECK(w.find("cut_tetrahedra") != std::string::npos);
  }
}
TEST_CASE("M13d the mesh does not depend on the number of threads") {
  auto model = example("fault_system_relay_splay");
  set_thread_count(1);
  const auto a = repr::generate_mesh(*model, options("layered", 300, 1500, 200)).mesh;
  set_thread_count(4);
  const auto b = repr::generate_mesh(*model, options("layered", 300, 1500, 200)).mesh;
  set_thread_count(0);
  CHECK(same(a, b, 0));
}

// ------------------------------------------------------------------ generator B (GM-4)
TEST_CASE("M5 M8 crossing faults with offset layers, cut tetrahedra: C46 to C48 and the smallest angle") {
  auto model = crossing_faults();
  const auto m = mesh_checks(*model, options("cut_tetrahedra", 200, 400, 200), false, nullptr, false);
  const auto q = volume_mesh_quality(m);
  std::printf("  share of cells below 5 degrees: %.3g\n", q.share_below_5deg);
  CHECK(q.min_angle >= 3);
  CHECK(std::all_of(m.type.begin(), m.type.end(), [](CellType t) { return t == CellType::Tetrahedron; }));
}
TEST_CASE("M5a mesher auto takes cut tetrahedra where faults cross, and says why") {
  auto o = options("auto", 200, 400, 200);
  auto r = repr::generate_mesh(*crossing_faults(), o);
  CHECK(r.mesher == "cut_tetrahedra");
  CHECK(!r.reason.empty());
  r = repr::generate_mesh(*example("one_fault"), options("auto"));
  CHECK(r.mesher == "layered");
}

TEST_CASE("M14 cut tetrahedra on other models: tip lines, flat and curved faults, splays, salt, domes") {
  // each of these found an error while the generator was written
  for (const char* n : {"dome_blind_fault", "listric_rollover", "fault_bend_fold", "fault_system_relay_splay", "synthetic_fold_two_faults", "salt_diapir_crestal_faults", "mem_multiwell"}) {
    std::printf("  %s\n", n);
    auto model = example(n);
    const double size = std::max(model->info().domain.sx, model->info().domain.sy);
    auto o = options("cut_tetrahedra", size / 40, size / 10, size / 40);
    const auto m = mesh_checks(*model, o, true, nullptr, false);
    CHECK(volume_mesh_quality(m).min_angle >= 1);
  }
}
TEST_CASE("M14a auto takes cut tetrahedra where pillars cannot follow the faults") {
  const auto r = repr::generate_mesh(*example("synthetic_fold_two_faults"), options("auto", 200, 800, 200));
  std::printf("  %s: %s\n", r.mesher.c_str(), r.reason.c_str());
  CHECK(r.mesher == "cut_tetrahedra");
  CHECK(r.reason.find("pillars") != std::string::npos);
}
/// A mesher that spoils a good mesh.
class MovesAWall final : public repr::Mesher {
 public:
  repr::MeshResult generate(const Model& m, const repr::MesherOptions& o) const override {
    auto r = registry::Registry::global().create<repr::Mesher>(registry::Kind::Mesher, "layered")->generate(m, o);
    r.mesher = "moves_a_wall";
    r.mesh.nodes[static_cast<std::size_t>(r.mesh.walls[r.mesh.walls.size() / 2].node[0])].x += 1;
    return r;
  }
};
STRATONIX_REGISTER(mesher_moves_a_wall, ::stratonix::registry::Kind::Mesher, "moves_a_wall", "1.0.0", "Test: moves one corner of a wall by 1 m",
                   [] { return std::make_unique<MovesAWall>(); })
TEST_CASE("M14b cut tetrahedra: rock around the model, wells, threads, and what is refused") {
  auto model = crossing_faults();
  auto o = options("cut_tetrahedra", 300, 1200, 300);
  o.sides = 2000;
  o.below = 1000;
  o.well_points = {{2000, 7000}};
  set_thread_count(1);
  const auto a = mesh_checks(*model, o, false, nullptr, false);
  set_thread_count(4);
  const auto b = repr::generate_mesh(*model, o).mesh;
  set_thread_count(0);
  CHECK(same(a, b, 0));
  CHECK(Box(a).lo.x == -2000);
  CHECK(Box(a).lo.z == -4000);
  CHECK(Box(a).hi.z == 0);
  std::vector<double> z;
  for (auto& p : a.nodes)
    if (std::hypot(p.x - 2000, p.y - 7000) < 1e-9) z.push_back(p.z);
  std::sort(z.begin(), z.end());
  std::printf("  %zu corners on the well\n", z.size());
  CHECK(z.size() >= 8);
  // a mesh that does not keep the rules is never handed over, whoever made it
  std::string why;
  try { repr::generate_mesh(*example("one_fault"), options("moves_a_wall")); } catch (const Error& e) { why = e.code() == ErrorCode::Build ? e.what() : ""; }
  std::printf("  a wall moved by 1 m: %s\n", why.c_str());
  CHECK(why.rfind("moves_a_wall: ", 0) == 0);
  bool unknown = false;
  try { repr::generate_mesh(*model, options("nothing")); } catch (const Error& e) { unknown = e.code() == ErrorCode::InvalidArgument; }
  CHECK(unknown);
}

// Three networks that generator B refused at first (decision D-081).
TEST_CASE("M15 thrust duplex: faults that share a floor and a roof, with sharp bends") {
  auto model = example("thrust_duplex");
  for (auto o : {options("auto", 250, 1000, 100), options("auto", 400, 1600, 200)}) {
    const auto m = mesh_checks(*model, o, true, nullptr, false);
    CHECK(volume_mesh_quality(m).min_angle >= 3);
    std::set<int> faults;
    for (auto& w : m.walls) faults.insert(w.fault);
    CHECK(faults.size() == model->info().faults.size());
  }
}
TEST_CASE("M15a negative flower: four splays that end on one line of the main fault") {
  auto model = example("negative_flower");
  const auto m = mesh_checks(*model, options("auto", 250, 1000, 100), true, nullptr, false);
  CHECK(volume_mesh_quality(m).min_angle >= 1);
  std::set<int> faults;
  for (auto& w : m.walls) faults.insert(w.fault);
  CHECK(faults.size() == model->info().faults.size());
}
TEST_CASE("M15b polygonal faults: forty faults that cross and shift each other") {
  auto model = example("polygonal_faults");
  const auto m = mesh_checks(*model, options("auto", 75, 300, 75), true, nullptr, false);
  CHECK(volume_mesh_quality(m).min_angle >= 1);
  std::set<int> faults;
  for (auto& w : m.walls) faults.insert(w.fault);
  CHECK(faults.size() == model->info().faults.size());
}

// ------------------------------------------------------------------ meshes from files (GM-2)
TEST_CASE("M6 file with two walls: C46 to C48") {
  const auto m = two_walls();
  const auto q = volume_mesh_quality(m);
  double uncovered = 0;
  const auto ov = join(nullptr, m, uncovered);
  std::printf("  %zu nodes, %zu cells, %zu overlaps, uncovered share %.3g\n", m.nodes.size(), m.cells(), ov.size(), uncovered);
  const auto k = planar_fault_kept(m, 0);  // this fault ends inside the mesh
  std::printf("  largest distance from the fault %.3g m, %d cells across it, %d across its plane beyond the tip\n", k.off, k.across, k.beyond);
  CHECK(k.off <= 1e-6);
  CHECK(k.across == 0);
  CHECK(k.wrong == 0);
  CHECK(m.unit_names.size() == 6);
  CHECK(q.min_volume > 0);
  CHECK(std::fabs(q.volume / Box(m).volume() - 1) <= 1e-9);
  CHECK(q.open_faces == 0);
  CHECK(!ov.empty());
  CHECK(uncovered <= 1e-6);
}
TEST_CASE("M7 file without walls, crossing faults: opened walls, four copies on the crossing line, C46 to C48") {
  const auto raw = io::read_volume_mesh(data("import_unsplit.msh"));
  const auto m = unsplit();
  const auto q = volume_mesh_quality(m);
  double uncovered = 0;
  const auto ov = join(nullptr, m, uncovered);
  // nodes on both tagged surfaces lie on the crossing line
  std::map<int, int> on;
  for (int tag : {100, 110}) {
    std::set<int> s;
    for (auto& f : raw.faces.at(tag))
      for (int n : f.node)
        if (n >= 0) s.insert(n);
    for (int n : s) ++on[n];
  }
  auto key = [](const Vec3& p) { return std::array<long long, 3>{std::llround(p.x * 1e4), std::llround(p.y * 1e4), std::llround(p.z * 1e4)}; };
  std::map<std::array<long long, 3>, int> copies;
  for (auto& p : m.nodes) ++copies[key(p)];
  int line = 0, wrong = 0;
  for (auto& [n, c] : on)
    if (c == 2) { ++line; wrong += copies[key(raw.mesh.nodes[static_cast<std::size_t>(n)])] != 4; }
  std::printf("  %zu nodes in the file, %zu after opening; %d on the crossing line, %d without four copies; %zu overlaps, uncovered share %.3g\n",
              raw.mesh.nodes.size(), m.nodes.size(), line, wrong, ov.size(), uncovered);
  for (int f : {0, 1}) {
    const auto k = planar_fault_kept(m, f);
    std::printf("  F%d: largest distance from the fault %.3g m, %d cells across it\n", f + 1, k.off, k.across);
    CHECK(k.off <= 1e-6);
    CHECK(k.across + k.beyond == 0);
    CHECK(k.wrong == 0);
  }
  CHECK(line > 0);
  CHECK(wrong == 0);
  CHECK(uncovered <= 1e-6);
  CHECK(q.min_volume > 0);
  CHECK(q.open_faces == 0);
  CHECK(std::fabs(q.volume / Box(m).volume() - 1) <= 1e-9);
}
TEST_CASE("M12 meshes written to .msh and .vtu and read back are the same") {
  const fs::path dir = fs::path(stxtest::tmp_dir()) / "gm_mesh_io";
  fs::remove_all(dir);
  fs::create_directories(dir);
  const auto m = two_walls();
  io::MeshLinks l;
  for (std::size_t k = 0; k < m.unit_names.size(); ++k) l.units.push_back({m.unit_names[k], static_cast<int>(k) + 1});
  l.faults = {{"F1", false, 100, 101, 0}};
  for (const char* v : {"2.2", "4.1"}) {
    const fs::path a = dir / (std::string("a") + v + ".msh"), b = dir / (std::string("b") + v + ".msh");
    io::write_msh(m, a, v);
    const auto back = io::link_mesh(io::read_volume_mesh(a), l);
    CHECK(same(m, back, 0));
    io::write_msh(back, b, v);
    auto text = [](const fs::path& p) {
      std::ifstream f(p, std::ios::binary);
      std::stringstream s;
      s << f.rdbuf();
      return s.str();
    };
    CHECK(text(a) == text(b));
    CHECK(text(a).find('\r') == std::string::npos);
  }
  io::write_vtu(m, dir / "a.vtu");
  CHECK(same(m, io::link_mesh(io::read_volume_mesh(dir / "a.vtu"), l), 0));
}
TEST_CASE("M12a unlinked tags in a file are refused, by name") {
  const auto t = io::read_volume_mesh(data("import_two_walls.msh"));
  io::MeshLinks l;
  l.units = {{"U1", 1}};
  l.faults = {{"F1", false, 100, 101, 0}};
  std::string why;
  try { io::link_mesh(t, l); } catch (const Error& e) { if (e.code() == ErrorCode::NotImplemented) throw; why = e.what(); }
  CHECK(why.find("tag 2") != std::string::npos);
  for (int k = 2; k <= 6; ++k) l.units.push_back({"U" + std::to_string(k), k});
  l.faults.clear();
  why.clear();
  try { io::link_mesh(t, l); } catch (const Error& e) { why = e.what(); }
  CHECK(why.find("tag 100") != std::string::npos);
}
TEST_CASE("M12b files written by Gmsh, VTK and meshio") {
  // a box cut by one inclined surface, in both versions of the format
  io::MeshLinks l;
  l.units = {{"U1", 1}, {"U2", 2}};
  l.faults = {{"F1", true, 0, 0, 100}};
  std::vector<VolumeMesh> box;
  for (const char* f : {"gmsh_shared_2.2.msh", "gmsh_shared_4.1.msh"}) {
    const auto m = io::link_mesh(io::read_volume_mesh(data(f)), l);
    const auto q = volume_mesh_quality(m);
    double uncovered = 0;
    CHECK(!join(nullptr, m, uncovered).empty());
    CHECK(uncovered <= 1e-6);
    CHECK(q.open_faces == 0);
    CHECK(q.min_volume > 0);
    CHECK(std::fabs(q.volume / (1000.0 * 600 * 400) - 1) <= 1e-9);
    box.push_back(m);
  }
  CHECK(same(box[0], box[1], 1e-9));
  // one hexahedron against wedges, a pyramid and tetrahedra; kilometres, depth positive; the walls lie apart
  l = {};
  l.to_metres = 1000;
  l.z_is_depth = true;
  l.units = {{"west", 7}, {"east", 3}};
  l.faults = {{"F1", false, 100, 101, 0}};
  const auto a = io::link_mesh(io::read_volume_mesh(data("vtk_ascii.vtu")), l);
  const auto q = volume_mesh_quality(a);
  double uncovered = 0;
  const auto ov = join(nullptr, a, uncovered);
  CHECK(a.cells() == 8);
  CHECK(a.walls.size() == 2);
  CHECK(q.min_volume > 0);
  CHECK(q.min_jacobian > 0);
  CHECK(q.open_faces == 0);
  CHECK(std::fabs(q.volume / 3e9 - 1) <= 1e-12);
  CHECK(ov.size() == 1);
  CHECK(uncovered <= 1e-12);
  CHECK(std::fabs(ov[0].normal.x - 1) <= 1e-12);
  CHECK(Box(a).lo.z == -1000);
  CHECK(Box(a).hi.z == 0);
  for (const char* f : {"vtk_binary", "vtk_binary_zlib", "vtk_raw", "vtk_raw_zlib", "vtk_base64", "vtk_base64_zlib", "meshio"})
    CHECK(same(a, io::link_mesh(io::read_volume_mesh(data(std::string(f) + ".vtu")), l), 0));
  // all four cell types, written and read back
  const fs::path dir = fs::path(stxtest::tmp_dir()) / "gm_mesh_types";
  fs::remove_all(dir);
  fs::create_directories(dir);
  io::write_msh(a, dir / "a2.2.msh", "2.2");
  io::write_msh(a, dir / "a4.1.msh", "4.1");
  io::write_vtu(a, dir / "a.vtu");
  l = {};
  l.units = {{"west", 1}, {"east", 2}};
  l.faults = {{"F1", false, 100, 101, 0}};
  for (const char* f : {"a2.2.msh", "a4.1.msh", "a.vtu"}) CHECK(same(a, io::link_mesh(io::read_volume_mesh(dir / f), l), 0));
  // what cannot be read says so
  auto why = [&](const char* f) -> std::string {
    try { io::read_volume_mesh(data(f)); } catch (const Error& e) { return e.what(); }
    return "";
  };
  CHECK(why("gmsh_binary.msh").find("ASCII") != std::string::npos);
  CHECK(why("vtk_lz4.vtu").find("LZ4") != std::string::npos);
}
TEST_CASE("M12c files that are damaged or do not fit the description are refused") {
  const fs::path dir = fs::path(stxtest::tmp_dir()) / "gm_mesh_bad";
  fs::remove_all(dir);
  fs::create_directories(dir);
  auto text = [](const fs::path& p) {
    std::ifstream f(p, std::ios::binary);
    std::stringstream s;
    s << f.rdbuf();
    return s.str();
  };
  auto refused = [&](const std::string& name, const std::string& s) {
    const fs::path p = dir / name;
    std::ofstream(p, std::ios::binary) << s;
    try { io::read_volume_mesh(p); } catch (const Error& e) { return e.code() == ErrorCode::Parse; }
    return false;
  };
  // every file cut short at many places: refused, or read when only the end tags are missing; never a crash
  for (const char* f : {"gmsh_shared_2.2.msh", "gmsh_shared_4.1.msh", "vtk_ascii.vtu", "vtk_binary.vtu", "vtk_binary_zlib.vtu", "vtk_raw.vtu", "vtk_raw_zlib.vtu", "vtk_base64_zlib.vtu"}) {
    const std::string s = text(data(f));
    const std::string ext = fs::path(f).extension().string();
    for (int k = 1; k < 40; ++k) {
      const auto n = s.size() * static_cast<std::size_t>(k) / 40;
      if (ext == ".msh" ? s.substr(0, n).find("$Elements") != std::string::npos : k < 20) CHECK(refused("cut" + ext, s.substr(0, n)));
    }
  }
  const std::string s = text(data("gmsh_shared_2.2.msh"));
  auto swap = [](std::string t, const std::string& a, const std::string& b) { return t.replace(t.find(a), a.size(), b); };
  CHECK(refused("a.msh", swap(s, "2.2 0 8", "2.2 1 8")));
  CHECK(refused("b.msh", swap(s, "2.2 0 8", "1.0 0 8")));
  CHECK(refused("c.msh", swap(s, "$Nodes\n", "$Nodes\n9")));
  CHECK(refused("d.msh", swap(s, "$Elements\n", "$Elements\nx")));
  CHECK(refused("e.txt", s));
  // two walls named where the file has one shared surface
  io::MeshLinks l;
  l.units = {{"U1", 1}, {"U2", 2}};
  std::string w;
  const auto t = io::read_volume_mesh(data("gmsh_shared_2.2.msh"));
  l.faults = {{"F1", false, 100, 101, 0}};
  try { io::link_mesh(t, l); } catch (const Error& e) { w = e.what(); }
  CHECK(w.find("tag 101") != std::string::npos);
  auto t2 = t;
  t2.faces[101] = t2.faces[100];
  w.clear();
  try { io::link_mesh(t2, l); } catch (const Error& e) { w = e.what(); }
  CHECK(w.find("shared surface") != std::string::npos);
}

// ------------------------------------------------------------------ pressure across walls (GM-5) and stress through them (GM-6)
namespace {
VolumeMesh solver_mesh(const std::string& name, std::vector<Overlap>& ov, bool curved, double fault = 250) {
  auto o = options("layered", fault);
  o.split_prisms = true;  // flat faces, so that linear fields are exact
  return mesh_checks(*example(name), o, curved, &ov);
}
}  // namespace
TEST_CASE("M4f pressure through the walls of generated meshes") {
  std::vector<Overlap> ov;
  auto m = solver_mesh("oblique_fault", ov, false);
  flow_through_walls(m, ov, 1e-5);
  m = solver_mesh("listric_rollover", ov, true);
  flow_through_walls(m, ov, 0.005);
  m = solver_mesh("fault_system_relay_splay", ov, true, 150);
  flow_through_walls(m, ov, 0.005);
}
TEST_CASE("M4s stress through the walls of generated meshes") {
  std::vector<Overlap> ov;
  auto m = solver_mesh("oblique_fault", ov, false);
  stress_through_walls(m, ov, 1e-9, 1e-8);
  m = solver_mesh("listric_rollover", ov, true);
  stress_through_walls(m, ov, 0.05, 0.005);
}
TEST_CASE("M6f M7f pressure through the walls of meshes from files") {
  for (auto& m : {two_walls(), unsplit()}) {
    double u = 0;
    const auto ov = join(nullptr, m, u);
    flow_through_walls(m, ov, 1e-5);
  }
}
TEST_CASE("M6s M7s stress through the walls of meshes from files") {
  for (auto& m : {two_walls(), unsplit()}) {
    double u = 0;
    const auto ov = join(nullptr, m, u);
    stress_through_walls(m, ov, 1e-9, 1e-8);
  }
}
TEST_CASE("M8f pressure through crossing faults with offset layers") {
  auto model = crossing_faults();
  std::vector<Overlap> ov;
  const auto m = mesh_checks(*model, options("cut_tetrahedra", 200, 400, 200), false, &ov, false);
  flow_through_walls(m, ov, 1e-5);
}
TEST_CASE("M8s stress through crossing faults with offset layers") {
  auto model = crossing_faults();
  std::vector<Overlap> ov;
  const auto m = mesh_checks(*model, options("cut_tetrahedra", 200, 400, 200), false, &ov, false);
  stress_through_walls(m, ov, 1e-9, 1e-8);
}

STX_TEST_MAIN()
