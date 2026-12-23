// Delaunay triangulation of a rectangle with given lines, refined after Ruppert (1995).
#include "stratonix/core/triangulate.hpp"

#include <algorithm>
#include <cmath>
#include <deque>
#include <map>
#include <set>

#include "stratonix/core/error.hpp"
#include "stratonix/core/util.hpp"

namespace stratonix {
namespace {
using P2 = std::array<double, 2>;
using std::size_t;
size_t S(int i) { return static_cast<size_t>(i); }

// ---- exact signs: sums of doubles that do not overlap (Shewchuk 1997), used when rounding could matter
using Exact = std::vector<double>;
void two_sum(double a, double b, double& s, double& e) {
  s = a + b;
  const double bb = s - a;
  e = (a - (s - bb)) + (b - bb);
}
Exact grow(const Exact& x, double b) {
  Exact r;
  double q = b, e = 0;
  for (double v : x) {
    two_sum(q, v, q, e);
    if (e != 0) r.push_back(e);
  }
  if (q != 0) r.push_back(q);
  return r;
}
Exact add(Exact x, const Exact& y) {
  for (double v : y) x = grow(x, v);
  return x;
}
Exact mul(const Exact& x, const Exact& y) {
  Exact r;
  for (double a : x)
    for (double b : y) {
      const double p = a * b;
      r = grow(grow(r, std::fma(a, b, -p)), p);
    }
  return r;
}
Exact neg(Exact x) {
  for (double& v : x) v = -v;
  return x;
}
Exact diff(double a, double b) {
  double s, e;
  two_sum(a, -b, s, e);
  Exact r;
  if (e != 0) r.push_back(e);
  if (s != 0) r.push_back(s);
  return r;
}
int sign(const Exact& x) { return x.empty() ? 0 : x.back() > 0 ? 1 : -1; }

double dist(const P2& a, const P2& b) { return std::hypot(a[0] - b[0], a[1] - b[1]); }
std::string place(const P2& p) { return "(" + fmt_fixed(p[0], 1) + ", " + fmt_fixed(p[1], 1) + ")"; }
}  // namespace

int orientation(const P2& a, const P2& b, const P2& c) {
  const double l = (a[0] - c[0]) * (b[1] - c[1]), r = (a[1] - c[1]) * (b[0] - c[0]), d = l - r;
  if (std::fabs(d) > 4e-16 * (std::fabs(l) + std::fabs(r))) return d > 0 ? 1 : -1;
  return sign(add(mul(diff(a[0], c[0]), diff(b[1], c[1])), neg(mul(diff(a[1], c[1]), diff(b[0], c[0])))));
}
int in_circle(const P2& a, const P2& b, const P2& c, const P2& d) {
  const double ax = a[0] - d[0], ay = a[1] - d[1], bx = b[0] - d[0], by = b[1] - d[1], cx = c[0] - d[0], cy = c[1] - d[1];
  const double A = ax * ax + ay * ay, B = bx * bx + by * by, C = cx * cx + cy * cy;
  const double v = A * (bx * cy - by * cx) + B * (cx * ay - cy * ax) + C * (ax * by - ay * bx);
  const double bound = A * (std::fabs(bx * cy) + std::fabs(by * cx)) + B * (std::fabs(cx * ay) + std::fabs(cy * ax)) + C * (std::fabs(ax * by) + std::fabs(ay * bx));
  if (std::fabs(v) > 2e-15 * bound) return v > 0 ? 1 : -1;
  const Exact x[3] = {diff(a[0], d[0]), diff(b[0], d[0]), diff(c[0], d[0])}, y[3] = {diff(a[1], d[1]), diff(b[1], d[1]), diff(c[1], d[1])};
  Exact s;
  for (int i = 0; i < 3; ++i) {
    const int j = (i + 1) % 3, k = (i + 2) % 3;
    s = add(s, mul(add(mul(x[i], x[i]), mul(y[i], y[i])), add(mul(x[j], y[k]), neg(mul(y[j], x[k])))));
  }
  return sign(s);
}

namespace {
class Mesh {
 public:
  struct Tri { std::array<int, 3> v, n, c; bool live = true; };  // n[k], c[k]: neighbour and line piece (-1: none) opposite corner k
  std::vector<P2> p;
  std::vector<Tri> t;
  std::vector<int> of;  // a triangle at every point
  struct Piece { int a, b, line; double ta, tb; bool live = true; };
  std::vector<Piece> piece;  // line -1: a side of the rectangle

  Mesh(const P2& lo, const P2& hi) {
    p = {lo, {hi[0], lo[1]}, hi, {lo[0], hi[1]}};
    for (int k = 0; k < 4; ++k) piece.push_back({k, (k + 1) % 4, -1, 0, 1});
    t.push_back({{0, 1, 2}, {-1, 1, -1}, {1, -1, 0}});
    t.push_back({{0, 2, 3}, {-1, -1, 0}, {2, 3, -1}});
    of = {0, 0, 0, 1};
  }
  int corner(int tri, int v) const {
    for (int k = 0; k < 3; ++k)
      if (t[S(tri)].v[S(k)] == v) return k;
    return -1;
  }
  /// The triangle that holds q; `hit`: a point there already, or -1.
  int locate(const P2& q, int& hit) const {
    hit = -1;
    int k = last_;
    if (k < 0 || !t[S(k)].live)
      for (k = 0; !t[S(k)].live;) ++k;
    for (size_t step = 0; step < 4 * t.size() + 10; ++step) {
      const Tri& T = t[S(k)];
      int go = -1;
      for (int e = 0; e < 3 && go < 0; ++e) {
        const int f = (e + static_cast<int>(step)) % 3;  // the start corner turns, so the walk cannot go in circles for long
        if (orientation(p[S(T.v[S((f + 1) % 3)])], p[S(T.v[S((f + 2) % 3)])], q) < 0) go = f;
      }
      if (go < 0) {
        for (int v : T.v)
          if (p[S(v)] == q) hit = v;
        last_ = k;
        return k;
      }
      if (T.n[S(go)] < 0) return -1;
      k = T.n[S(go)];
    }
    // every triangle in turn
    for (k = 0; k < static_cast<int>(t.size()); ++k)
      if (t[S(k)].live && orientation(p[S(t[S(k)].v[0])], p[S(t[S(k)].v[1])], q) >= 0 && orientation(p[S(t[S(k)].v[1])], p[S(t[S(k)].v[2])], q) >= 0 &&
          orientation(p[S(t[S(k)].v[2])], p[S(t[S(k)].v[0])], q) >= 0)
        return k;
    return -1;
  }
  struct Side { int a, b, out, c; };
  struct Hole { std::vector<int> tris; std::vector<Side> sides; bool ok = false; };
  /// The triangles whose circle holds q, from the start triangles; lines stop the search, except piece `through`.
  Hole hole(const P2& q, const std::vector<int>& from, int through = -1) const {
    Hole h;
    std::set<int> in(from.begin(), from.end());
    std::deque<int> todo(from.begin(), from.end());
    while (!todo.empty()) {
      const int k = todo.front();
      todo.pop_front();
      for (size_t e = 0; e < 3; ++e) {
        const int m = t[S(k)].n[e];
        if (m < 0 || in.count(m) || (t[S(k)].c[e] >= 0 && t[S(k)].c[e] != through)) continue;
        const Tri& M = t[S(m)];
        if (in_circle(p[S(M.v[0])], p[S(M.v[1])], p[S(M.v[2])], q) > 0) {
          in.insert(m);
          todo.push_back(m);
        }
      }
    }
    // q must see every side of the hole from inside; triangles that spoil this are given back
    for (bool again = true; again;) {
      again = false;
      h.sides.clear();
      for (int k : in) {
        for (size_t e = 0; e < 3; ++e) {
          const Tri& T = t[S(k)];
          const int m = T.n[e], a = T.v[(e + 1) % 3], b = T.v[(e + 2) % 3];
          if (m >= 0 && in.count(m)) continue;
          if (T.c[e] >= 0 && T.c[e] == through) continue;  // the side that q splits (outside: nothing beyond)
          if (orientation(p[S(a)], p[S(b)], q) <= 0) {
            if (std::find(from.begin(), from.end(), k) != from.end()) return h;
            in.erase(k);
            again = true;
            break;
          }
          h.sides.push_back({a, b, m, T.c[e]});
        }
        if (again) break;
      }
    }
    h.tris.assign(in.begin(), in.end());
    h.ok = true;
    return h;
  }
  /// Fills a hole with the triangles around the new point; `ends`: pieces from the point to these two points.
  std::vector<int> fill(const Hole& h, const P2& q, const std::array<int, 2>& ends = {-1, -1}, const std::array<int, 2>& ids = {-1, -1}) {
    const int v = static_cast<int>(p.size());
    p.push_back(q);
    of.push_back(-1);
    std::vector<int> slot = h.tris, made;
    for (int k : slot) t[S(k)].live = false;
    std::map<int, int> starts, finish;  // corner -> triangle whose side starts or ends there
    for (auto& s : h.sides) {
      int k;
      if (!slot.empty()) { k = slot.back(); slot.pop_back(); }
      else { k = static_cast<int>(t.size()); t.push_back({}); }
      t[S(k)] = {{v, s.a, s.b}, {s.out, -1, -1}, {s.c, -1, -1}, true};
      if (s.out >= 0) {
        Tri& O = t[S(s.out)];
        for (size_t e = 0; e < 3; ++e)
          if (O.v[(e + 1) % 3] == s.b && O.v[(e + 2) % 3] == s.a) O.n[e] = k;
      }
      starts[s.a] = k;
      finish[s.b] = k;
      of[S(s.a)] = of[S(s.b)] = k;
      made.push_back(k);
    }
    for (int k : made) {
      Tri& T = t[S(k)];
      const auto f = finish.find(T.v[1]);
      if (f != finish.end()) T.n[2] = f->second;  // side v-a
      const auto s = starts.find(T.v[2]);
      if (s != starts.end()) T.n[1] = s->second;  // side b-v
      for (size_t j = 0; j < 2; ++j) {
        if (ends[j] >= 0 && T.v[1] == ends[j]) T.c[2] = ids[j];
        if (ends[j] >= 0 && T.v[2] == ends[j]) T.c[1] = ids[j];
      }
    }
    of[S(v)] = made.empty() ? -1 : made[0];
    last_ = of[S(v)];
    return made;
  }
  /// The triangles at both sides of the edge a-b; none when it is not an edge.
  std::vector<std::pair<int, int>> edge(int a, int b) const {
    std::vector<std::pair<int, int>> r;
    for (int k : around(a)) {
      const int i = corner(k, a), j = corner(k, b);
      if (j >= 0) r.push_back({k, 3 - i - j});
    }
    return r;
  }
  std::vector<int> around(int v) const {
    std::vector<int> r;
    int k = of[S(v)];
    do {  // counter-clockwise
      r.push_back(k);
      const int i = corner(k, v);
      k = t[S(k)].n[S((i + 1) % 3)];
    } while (k >= 0 && k != r[0]);
    if (k < 0)
      for (k = r[0];;) {
        const int i = corner(k, v);
        k = t[S(k)].n[S((i + 2) % 3)];
        if (k < 0) break;
        r.push_back(k);
      }
    return r;
  }
  void mark(int id) {
    for (auto [k, e] : edge(piece[S(id)].a, piece[S(id)].b)) t[S(k)].c[S(e)] = id;
  }
  /// Splits a piece in the middle; returns the new triangles.
  std::vector<int> split(int id) {
    const Piece s = piece[S(id)];
    P2 q{0.5 * (p[S(s.a)][0] + p[S(s.b)][0]), 0.5 * (p[S(s.a)][1] + p[S(s.b)][1])};
    std::vector<int> from;
    for (auto [k, e] : edge(s.a, s.b)) from.push_back(k);
    const Hole h = hole(q, from, id);
    if (!h.ok || from.empty()) return {};
    const int v = static_cast<int>(p.size()), i1 = static_cast<int>(piece.size()), i2 = i1 + 1;
    piece[S(id)].live = false;
    piece.push_back({s.a, v, s.line, s.ta, 0.5 * (s.ta + s.tb)});
    piece.push_back({v, s.b, s.line, 0.5 * (s.ta + s.tb), s.tb});
    return fill(h, q, {s.a, s.b}, {i1, i2});
  }
  double shortest_angle(int k) const {
    const auto& v = t[S(k)].v;
    double c = -1;
    for (size_t i = 0; i < 3; ++i) {
      const P2 &a = p[S(v[i])], &b = p[S(v[(i + 1) % 3])], &d = p[S(v[(i + 2) % 3])];
      c = std::max(c, ((b[0] - a[0]) * (d[0] - a[0]) + (b[1] - a[1]) * (d[1] - a[1])) / (dist(a, b) * dist(a, d)));
    }
    return std::acos(std::min(1.0, c)) * 180 / 3.14159265358979323846;
  }

 private:
  mutable int last_ = 0;
};
bool encroached(const P2& a, const P2& b, const P2& q) {
  return (a[0] - q[0]) * (b[0] - q[0]) + (a[1] - q[1]) * (b[1] - q[1]) < -1e-9 * ((a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]));
}
}  // namespace

Triangulation triangulate(const TriangulationInput& in) {
  Mesh m(in.lo, in.hi);
  std::vector<int> id;  // given point -> point of the mesh
  for (auto& q : in.points) {
    if (q[0] < in.lo[0] || q[0] > in.hi[0] || q[1] < in.lo[1] || q[1] > in.hi[1]) throw Error(ErrorCode::Build, "a point of a fault trace lies outside the map, at " + place(q));
    int hit;
    const int k = m.locate(q, hit);
    if (k < 0) throw Error(ErrorCode::Internal, "point not found in the map triangulation, at " + place(q));
    if (hit >= 0) { id.push_back(hit); continue; }
    // on a side of the rectangle: the side is divided there
    int on = -1;
    for (size_t e = 0; e < 3; ++e) {
      const auto& T = m.t[S(k)];
      if (T.c[e] >= 0 && orientation(m.p[S(T.v[(e + 1) % 3])], m.p[S(T.v[(e + 2) % 3])], q) == 0) on = T.c[e];
    }
    const int v = static_cast<int>(m.p.size());
    if (on >= 0) {
      const auto s = m.piece[S(on)];
      const auto h = m.hole(q, {k}, on);
      if (!h.ok) throw Error(ErrorCode::Internal, "the side of the map cannot be divided at " + place(q));
      const double w = dist(m.p[S(s.a)], q) / dist(m.p[S(s.a)], m.p[S(s.b)]), tq = s.ta + w * (s.tb - s.ta);
      const int i1 = static_cast<int>(m.piece.size());
      m.piece[S(on)].live = false;
      m.piece.push_back({s.a, v, -1, s.ta, tq});
      m.piece.push_back({v, s.b, -1, tq, s.tb});
      m.fill(h, q, {s.a, s.b}, {i1, i1 + 1});
    } else {
      std::vector<int> from{k};
      for (size_t e = 0; e < 3; ++e) {  // exactly on an edge: both sides
        const auto& T = m.t[S(k)];
        if (T.n[e] >= 0 && orientation(m.p[S(T.v[(e + 1) % 3])], m.p[S(T.v[(e + 2) % 3])], q) == 0) from.push_back(T.n[e]);
      }
      const auto h = m.hole(q, from);
      if (!h.ok) throw Error(ErrorCode::Internal, "a point cannot be put into the map triangulation, at " + place(q));
      m.fill(h, q);
    }
    id.push_back(v);
  }
  // the lines: a piece that is no edge yet is divided until all its parts are
  std::deque<int> open;
  for (size_t k = 0; k < in.lines.size(); ++k) {
    open.push_back(static_cast<int>(m.piece.size()));
    m.piece.push_back({id[S(in.lines[k].a)], id[S(in.lines[k].b)], static_cast<int>(k), 0, 1});
  }
  while (!open.empty()) {
    const int s = open.front();
    open.pop_front();
    const auto P = m.piece[S(s)];
    if (!m.edge(P.a, P.b).empty()) {
      const auto e = m.edge(P.a, P.b)[0];
      if (m.t[S(e.first)].c[S(e.second)] < 0) m.mark(s);
      else m.piece[S(s)].live = m.t[S(e.first)].c[S(e.second)] == s;
      continue;
    }
    const P2 q{0.5 * (m.p[S(P.a)][0] + m.p[S(P.b)][0]), 0.5 * (m.p[S(P.a)][1] + m.p[S(P.b)][1])};
    if (P.tb - P.ta < 1e-3) throw Error(ErrorCode::Build, "two fault traces cross or touch in map view near " + place(q));
    int hit;
    const int k = m.locate(q, hit);
    int v = hit;
    if (hit < 0) {
      v = static_cast<int>(m.p.size());
      const auto h = m.hole(q, {k});
      if (!h.ok) throw Error(ErrorCode::Build, "two fault traces cross or touch in map view near " + place(q));
      m.fill(h, q);
    }
    m.piece[S(s)].live = false;
    open.push_back(static_cast<int>(m.piece.size()));
    m.piece.push_back({P.a, v, P.line, P.ta, 0.5 * (P.ta + P.tb)});
    open.push_back(static_cast<int>(m.piece.size()));
    m.piece.push_back({v, P.b, P.line, 0.5 * (P.ta + P.tb), P.tb});
  }
  // corners between two lines that are sharper than the angle aimed at stay as they are
  std::map<int, std::vector<int>> ends;
  for (auto& s : m.piece)
    if (s.live) { ends[s.a].push_back(s.b); ends[s.b].push_back(s.a); }
  auto fixed_corner = [&](int k) {
    const auto& T = m.t[S(k)];
    for (size_t i = 0; i < 3; ++i)
      if (T.c[(i + 1) % 3] >= 0 && T.c[(i + 2) % 3] >= 0) return true;
    return false;
  };
  // refinement: pieces with a point inside their circle, then triangles that are too large or too thin
  const size_t limit = 2000000;
  std::deque<int> pieces, tris;
  for (size_t s = 0; s < m.piece.size(); ++s)
    if (m.piece[s].live) pieces.push_back(static_cast<int>(s));
  for (size_t k = 0; k < m.t.size(); ++k) tris.push_back(static_cast<int>(k));
  auto length = [&](const Mesh::Piece& s) { return dist(m.p[S(s.a)], m.p[S(s.b)]); };
  auto divide = [&](int s) {
    const auto made = m.split(s);
    if (made.empty()) return false;
    for (int k : made) {
      tris.push_back(k);
      for (int c : m.t[S(k)].c)
        if (c >= 0) pieces.push_back(c);
    }
    return true;
  };
  while (!pieces.empty() || !tris.empty()) {
    if (m.p.size() > limit) throw Error(ErrorCode::Build, "the map triangulation needs more than " + std::to_string(limit) + " points; use larger sizes");
    if (!pieces.empty()) {
      const int s = pieces.front();
      pieces.pop_front();
      const auto P = m.piece[S(s)];
      if (!P.live) continue;
      const P2 mid{0.5 * (m.p[S(P.a)][0] + m.p[S(P.b)][0]), 0.5 * (m.p[S(P.a)][1] + m.p[S(P.b)][1])};
      const double l = length(P), h = in.size(mid);
      bool cut = l > 1.4 * h;
      if (!cut && l > 0.4 * h)
        for (auto [k, e] : m.edge(P.a, P.b)) cut = cut || encroached(m.p[S(P.a)], m.p[S(P.b)], m.p[S(m.t[S(k)].v[S(e)])]);
      if (cut) divide(s);
      continue;
    }
    const int k = tris.front();
    tris.pop_front();
    if (!m.t[S(k)].live) continue;
    const auto v = m.t[S(k)].v;
    const P2 &a = m.p[S(v[0])], &b = m.p[S(v[1])], &c = m.p[S(v[2])];
    const double bx = b[0] - a[0], by = b[1] - a[1], cx = c[0] - a[0], cy = c[1] - a[1], d = 2 * (bx * cy - by * cx);
    const double b2 = bx * bx + by * by, c2 = cx * cx + cy * cy;
    const double ux = (cy * b2 - by * c2) / d, uy = (bx * c2 - cx * b2) / d, R = std::hypot(ux, uy);
    const P2 g{(a[0] + b[0] + c[0]) / 3, (a[1] + b[1] + c[1]) / 3};
    const double h = in.size(g), edge = std::min({dist(a, b), dist(b, c), dist(c, a)});
    const bool large = R > 0.75 * h, thin = m.shortest_angle(k) < in.min_angle && edge > 0.25 * h;
    if (!large && !(thin && !fixed_corner(k))) continue;
    const P2 q{a[0] + ux, a[1] + uy};
    // towards the centre of the circle; a line in the way is divided instead
    int at = k, through = -1;
    for (size_t step = 0; step < m.t.size() + 3; ++step) {
      int go = -1;
      for (size_t e = 0; e < 3 && go < 0; ++e)
        if (orientation(m.p[S(m.t[S(at)].v[(e + 1) % 3])], m.p[S(m.t[S(at)].v[(e + 2) % 3])], q) < 0) go = static_cast<int>(e);
      if (go < 0) break;
      if (m.t[S(at)].c[S(go)] >= 0) { through = m.t[S(at)].c[S(go)]; break; }
      at = m.t[S(at)].n[S(go)];
    }
    if (through >= 0) {
      const auto P = m.piece[S(through)];
      const P2 mid{0.5 * (m.p[S(P.a)][0] + m.p[S(P.b)][0]), 0.5 * (m.p[S(P.a)][1] + m.p[S(P.b)][1])};
      if (length(P) > 0.6 * in.size(mid) && divide(through)) tris.push_back(k);
      continue;
    }
    const auto H = m.hole(q, {at});
    if (!H.ok) continue;
    std::set<int> hurt;
    for (auto& s : H.sides)
      if (s.c >= 0 && encroached(m.p[S(m.piece[S(s.c)].a)], m.p[S(m.piece[S(s.c)].b)], q)) hurt.insert(s.c);
    if (!hurt.empty()) {
      bool any = false;
      for (int s : hurt) {
        const auto P = m.piece[S(s)];
        const P2 mid{0.5 * (m.p[S(P.a)][0] + m.p[S(P.b)][0]), 0.5 * (m.p[S(P.a)][1] + m.p[S(P.b)][1])};
        if (P.live && length(P) > 0.6 * in.size(mid)) any = divide(s) || any;
      }
      if (any) tris.push_back(k);
      continue;
    }
    for (int n : m.fill(H, q)) tris.push_back(n);
  }
  // free points move to where the smallest angle around them is larger
  std::vector<char> held(m.p.size(), 0);
  for (auto& s : m.piece)
    if (s.live) held[S(s.a)] = held[S(s.b)] = 1;
  for (int q : id) held[S(q)] = 1;
  for (int round = 0; round < 8; ++round)
    for (size_t v = 0; v < m.p.size(); ++v) {
      if (held[v]) continue;
      const auto star = m.around(static_cast<int>(v));
      double before = 180, weight = 0;
      P2 q{0, 0};
      for (int k : star) {
        before = std::min(before, m.shortest_angle(k));
        const auto& T = m.t[S(k)].v;
        const P2 &a = m.p[S(T[0])], &b = m.p[S(T[1])], &c = m.p[S(T[2])];
        const double w = std::fabs((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]));
        q[0] += w * (a[0] + b[0] + c[0]) / 3;
        q[1] += w * (a[1] + b[1] + c[1]) / 3;
        weight += w;
      }
      const P2 old = m.p[v];
      m.p[v] = {q[0] / weight, q[1] / weight};
      double after = 180;
      for (int k : star) {
        const auto& T = m.t[S(k)].v;
        after = orientation(m.p[S(T[0])], m.p[S(T[1])], m.p[S(T[2])]) > 0 ? std::min(after, m.shortest_angle(k)) : -1;
        if (after < 0) break;
      }
      if (after <= before) m.p[v] = old;
    }
  // the given points first, then the others in the order they were made
  Triangulation r;
  std::vector<int> to(m.p.size(), -1);
  for (int q : id)
    if (to[S(q)] < 0) { to[S(q)] = static_cast<int>(r.points.size()); r.points.push_back(m.p[S(q)]); }
    else throw Error(ErrorCode::InvalidArgument, "a point of the map is given twice, at " + place(m.p[S(q)]));
  for (size_t v = 0; v < m.p.size(); ++v)
    if (to[v] < 0) { to[v] = static_cast<int>(r.points.size()); r.points.push_back(m.p[v]); }
  for (auto& T : m.t)
    if (T.live) r.triangles.push_back({to[S(T.v[0])], to[S(T.v[1])], to[S(T.v[2])]});
  for (auto& s : m.piece)
    if (s.live && s.line >= 0) r.pieces.push_back({to[S(s.a)], to[S(s.b)], s.line, s.ta, s.tb});
  return r;
}

}  // namespace stratonix
