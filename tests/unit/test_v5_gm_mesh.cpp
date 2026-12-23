// Geomechanics: meshes with clean faults (STX-TN-19 section 10.2, tests M1 to M12). Written first
// (part GM-0); parts GM-2 to GM-6 make them pass. The limits are those of the note. The generated
// meshes are made from Stratonix's own example models through the Model interface; the two .msh
// files were written by the note's reference script (Appendix B) with an independent writer.
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <map>
#include <sstream>

#include "gm_fixture.hpp"
#include "v2_fixture.hpp"
#include "stratonix/core/error.hpp"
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
    auto r = repr::overlap_polygons(m, k, model ? repr::fault_coordinates(*model, k) : repr::fitted_plane_coordinates(m, k));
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

// ------------------------------------------------------------------ meshes from files (GM-2)
TEST_CASE("M6 file with two walls: C46 to C48") {
  const auto m = two_walls();
  const auto q = volume_mesh_quality(m);
  double uncovered = 0;
  const auto ov = join(nullptr, m, uncovered);
  std::printf("  %zu nodes, %zu cells, %zu overlaps, uncovered share %.3g\n", m.nodes.size(), m.cells(), ov.size(), uncovered);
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
