// Reading and writing unstructured meshes (STX-TN-19 section 5.4): Gmsh .msh 2.2 and 4.1 (ASCII) and
// .vtu (ascii, or binary inline or appended, plain or zlib-compressed).
#include "stratonix/io/volume_mesh.hpp"

#include <zlib.h>

#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstring>
#include <memory>
#include <numeric>
#include <set>

#include "stratonix/core/error.hpp"
#include "stratonix/core/util.hpp"
#include "stratonix/repr/mesher.hpp"

namespace stratonix::io {
namespace fs = std::filesystem;
namespace {
using std::size_t;

/// The parts of a file whose content is refused name the file.
struct Ctx {
  std::string file;
  [[noreturn]] void fail(const std::string& what) const { throw Error(ErrorCode::Parse, file + ": " + what); }
};
size_t S(int i) { return static_cast<size_t>(i); }

/// What both formats give: nodes and elements by number, in any order.
struct RawElement { long long number; int tag; int shape; std::array<int, 8> node; };  // shape: nodes per cell; 3 and 40 are faces
constexpr int kQuad = 40;
int count(int shape) { return shape == kQuad ? 4 : shape; }

TaggedMesh collect(std::vector<std::pair<long long, Vec3>> nodes, std::vector<RawElement> el, std::string report) {
  TaggedMesh t;
  for (auto& n : nodes) t.mesh.nodes.push_back(n.second);
  std::stable_sort(el.begin(), el.end(), [](const RawElement& a, const RawElement& b) { return a.number < b.number; });
  size_t loose = 0;
  for (auto& e : el) {
    if (e.shape == 3 || e.shape == kQuad) {
      if (e.tag == 0) { ++loose; continue; }
      WallFace w;
      for (int k = 0; k < count(e.shape); ++k) w.node[S(k)] = e.node[S(k)];
      t.faces[e.tag].push_back(w);
      continue;
    }
    t.mesh.type.push_back(static_cast<CellType>(e.shape));
    for (int k = 0; k < e.shape; ++k) t.mesh.cell_nodes.push_back(e.node[S(k)]);
    t.mesh.start.push_back(t.mesh.cell_nodes.size());
    t.mesh.cell_unit.push_back(e.tag);
  }
  t.report = std::move(report) + ": " + std::to_string(t.mesh.nodes.size()) + " nodes, " + std::to_string(t.mesh.cells()) + " cells, " +
             std::to_string(t.faces.size()) + " tagged surfaces";
  if (loose) t.report += "; " + std::to_string(loose) + " faces without a tag left out";
  return t;
}

// ---- Gmsh ----------------------------------------------------------------------------------------
/// Words of an ASCII file, with the line for messages.
class Words {
public:
  Words(const std::string& s, const Ctx& c) : s_(s), c_(c) {}
  bool done() { skip(); return i_ >= s_.size(); }
  std::string_view next() {
    skip();
    const size_t a = i_;
    while (i_ < s_.size() && !space(s_[i_])) ++i_;
    if (a == i_) c_.fail("ends in the middle of a section");
    return std::string_view(s_).substr(a, i_ - a);
  }
  std::string_view line() {
    const size_t a = i_, b = std::min(s_.find('\n', i_), s_.size());
    i_ = std::min(b + 1, s_.size());
    return std::string_view(s_).substr(a, b - a);
  }
  long long integer() {
    const auto w = next();
    long long v = 0;
    const auto r = std::from_chars(w.data(), w.data() + w.size(), v);
    if (r.ec != std::errc() || r.ptr != w.data() + w.size()) c_.fail("whole number expected at line " + std::to_string(line_number()) + ", found '" + std::string(w) + "'");
    return v;
  }
  size_t size() {
    const long long v = integer();
    if (v < 0 || static_cast<unsigned long long>(v) > s_.size()) c_.fail("a count at line " + std::to_string(line_number()) + " does not fit the file");
    return static_cast<size_t>(v);
  }
  double number() {
    const auto w = next();
    double v = 0;
    const char* b = w.data() + (w.front() == '+');
    const auto r = std::from_chars(b, w.data() + w.size(), v);
    if (r.ec != std::errc() || r.ptr != w.data() + w.size() || !std::isfinite(v))
      c_.fail("number expected at line " + std::to_string(line_number()) + ", found '" + std::string(w) + "'");
    return v;
  }
  void expect(const char* word) {
    const auto w = next();
    if (w != word) c_.fail(std::string(word) + " expected at line " + std::to_string(line_number()) + ", found '" + std::string(w) + "'");
  }
  void skip_to(const std::string& word) {
    const size_t a = s_.find(word, i_);
    if (a == std::string::npos) c_.fail(word + " is missing");
    i_ = a + word.size();
  }

private:
  static bool space(char ch) { return ch == ' ' || ch == '\n' || ch == '\r' || ch == '\t'; }
  void skip() { while (i_ < s_.size() && space(s_[i_])) ++i_; }
  size_t line_number() const { return 1 + static_cast<size_t>(std::count(s_.begin(), s_.begin() + static_cast<std::ptrdiff_t>(i_), '\n')); }
  const std::string& s_;
  const Ctx& c_;
  size_t i_ = 0;
};

/// Nodes per element of the Gmsh types that are read; 0: passed over (points and lines); -1: refused.
int gmsh_shape(int type) {
  switch (type) {
    case 1: case 15: return 0;
    case 2: return 3;
    case 3: return kQuad;
    case 4: return 4;
    case 5: return 8;
    case 6: return 6;
    case 7: return 5;
    default: return -1;
  }
}

TaggedMesh read_msh(const std::string& text, const Ctx& c) {
  Words w(text, c);
  std::vector<std::pair<long long, Vec3>> nodes;
  std::map<std::pair<int, int>, std::vector<int>> physical;  // 4.1: groups of an entity (dimension, number)
  std::string version;
  std::vector<RawElement> el;
  std::vector<std::array<long long, 8>> wanted;  // node numbers, replaced by indices at the end
  auto element = [&](long long number, int type, const std::vector<int>& tags, auto&& read_node) {
    const int shape = gmsh_shape(type);
    if (shape < 0) c.fail("element " + std::to_string(number) + " has Gmsh type " + std::to_string(type) + "; tetrahedra, pyramids, prisms and hexahedra with corner nodes only are read");
    std::array<long long, 8> n{};
    const int k = shape == 0 ? (type == 1 ? 2 : 1) : count(shape);
    for (int i = 0; i < k; ++i) n[S(i)] = read_node();
    if (shape == 0) return;
    const bool face = shape == 3 || shape == kQuad;
    if (!face && tags.size() > 1) c.fail("cell " + std::to_string(number) + " belongs to two physical groups");
    for (int t : tags.empty() ? std::vector<int>{0} : tags) {
      el.push_back({number, t < 0 ? -t : t, shape, {}});  // a negative tag marks a reversed surface
      wanted.push_back(n);
    }
  };
  while (!w.done()) {
    const std::string sec(w.next());
    if (sec == "$MeshFormat") {
      version = std::string(w.next());
      if (w.integer() != 0) c.fail("binary .msh file; save it as ASCII (Gmsh: Mesh.Binary = 0)");
      w.integer();
      if (version != "2.2" && version != "2.1" && version != "2" && version != "4.1") c.fail(".msh version " + version + "; versions 2.2 and 4.1 are read");
      w.expect("$EndMeshFormat");
    } else if (version.empty()) {
      c.fail("does not start with $MeshFormat; not a Gmsh file");
    } else if (sec == "$Entities") {
      if (version != "4.1") c.fail("$Entities in a version " + version + " file");
      size_t n[4];
      for (auto& k : n) k = w.size();
      for (int d = 0; d < 4; ++d)
        for (size_t k = 0; k < n[d]; ++k) {
          const int tag = static_cast<int>(w.integer());
          for (int j = 0; j < (d == 0 ? 3 : 6); ++j) w.number();
          auto& p = physical[{d, tag}];
          for (size_t m = w.size(); m > 0; --m) p.push_back(static_cast<int>(w.integer()));
          if (d > 0)
            for (size_t m = w.size(); m > 0; --m) w.integer();
        }
      w.expect("$EndEntities");
    } else if (sec == "$Nodes") {
      if (version == "4.1") {
        const size_t blocks = w.size(), total = w.size();
        w.integer();
        w.integer();
        nodes.reserve(total);
        for (size_t b = 0; b < blocks; ++b) {
          const auto dim = w.integer();
          w.integer();
          const bool parametric = w.integer() != 0;
          const size_t n = w.size(), first = nodes.size();
          for (size_t k = 0; k < n; ++k) nodes.push_back({w.integer(), {}});
          for (size_t k = 0; k < n; ++k) {
            auto& p = nodes[first + k].second;
            p.x = w.number();
            p.y = w.number();
            p.z = w.number();
            for (long long j = 0; parametric && j < dim; ++j) w.number();
          }
        }
      } else {
        const size_t n = w.size();
        nodes.reserve(n);
        for (size_t k = 0; k < n; ++k) {
          const long long number = w.integer();
          const double x = w.number(), y = w.number(), z = w.number();
          nodes.push_back({number, {x, y, z}});
        }
      }
      w.expect("$EndNodes");
    } else if (sec == "$Elements") {
      if (version == "4.1") {
        const size_t blocks = w.size();
        for (int k = 0; k < 3; ++k) w.integer();
        for (size_t b = 0; b < blocks; ++b) {
          const int dim = static_cast<int>(w.integer()), entity = static_cast<int>(w.integer()), type = static_cast<int>(w.integer());
          const auto tags = physical[{dim, entity}];
          for (size_t k = w.size(); k > 0; --k) {
            const long long number = w.integer();
            element(number, type, tags, [&] { return w.integer(); });
          }
        }
      } else {
        for (size_t k = w.size(); k > 0; --k) {
          const long long number = w.integer();
          const int type = static_cast<int>(w.integer());
          std::vector<int> tags;
          const size_t nt = w.size();
          for (size_t j = 0; j < nt; ++j) {
            const int t = static_cast<int>(w.integer());
            if (j == 0) tags.push_back(t);
          }
          element(number, type, tags, [&] { return w.integer(); });
        }
      }
      w.expect("$EndElements");
    } else if (sec.size() > 1 && sec[0] == '$') {
      w.skip_to("$End" + sec.substr(1));  // names, periodic nodes, fields
    } else {
      c.fail("a section was expected, found '" + sec + "'");
    }
  }
  std::stable_sort(nodes.begin(), nodes.end(), [](auto& a, auto& b) { return a.first < b.first; });
  for (size_t k = 1; k < nodes.size(); ++k)
    if (nodes[k].first == nodes[k - 1].first) c.fail("node " + std::to_string(nodes[k].first) + " is listed twice");
  for (size_t e = 0; e < el.size(); ++e)
    for (int k = 0; k < count(el[e].shape); ++k) {
      const long long n = wanted[e][S(k)];
      const auto it = std::lower_bound(nodes.begin(), nodes.end(), n, [](auto& a, long long v) { return a.first < v; });
      if (it == nodes.end() || it->first != n) c.fail("element " + std::to_string(el[e].number) + " uses node " + std::to_string(n) + ", which is not in the file");
      el[e].node[S(k)] = static_cast<int>(it - nodes.begin());
    }
  return collect(std::move(nodes), std::move(el), "Gmsh " + version);
}

// ---- VTU ------------------------------------------------------------------------------------------
struct Tag {
  std::string name;
  std::map<std::string, std::string> at;
  bool close = false, single = false;
  size_t end = 0;  // first character after it
  std::string get(const char* k, const char* def = "") const {
    const auto i = at.find(k);
    return i == at.end() ? def : i->second;
  }
};
/// The next XML tag from position i; false at the end.
bool next_tag(const std::string& s, size_t i, Tag& t) {
  for (;;) {
    i = s.find('<', i);
    if (i == std::string::npos) return false;
    if (s.compare(i, 4, "<!--") == 0) {
      i = s.find("-->", i);
      if (i == std::string::npos) return false;
      continue;
    }
    if (i + 1 < s.size() && (s[i + 1] == '?' || s[i + 1] == '!')) { ++i; continue; }
    break;
  }
  const size_t e = s.find('>', i);
  if (e == std::string::npos) return false;
  t = {};
  t.end = e + 1;
  std::string_view b(s.data() + i + 1, e - i - 1);
  if (!b.empty() && b.front() == '/') { t.close = true; b.remove_prefix(1); }
  if (!b.empty() && b.back() == '/') { t.single = true; b.remove_suffix(1); }
  const auto blank = [](char ch) { return ch == ' ' || ch == '\n' || ch == '\r' || ch == '\t'; };
  size_t k = 0;
  while (k < b.size() && !blank(b[k])) ++k;
  t.name = std::string(b.substr(0, k));
  while (k < b.size()) {
    while (k < b.size() && blank(b[k])) ++k;
    const size_t a = k;
    while (k < b.size() && b[k] != '=' && !blank(b[k])) ++k;
    const std::string key(b.substr(a, k - a));
    while (k < b.size() && b[k] != '"' && b[k] != '\'') ++k;
    if (k >= b.size()) break;
    const char quote = b[k];
    const size_t v = ++k;
    while (k < b.size() && b[k] != quote) ++k;
    t.at[key] = std::string(b.substr(v, k - v));
    ++k;
  }
  return true;
}

/// Bytes of a binary array, given plain or as base64 (blocks may be padded one by one).
class Bytes {
public:
  Bytes(std::string_view s, bool base64, const Ctx& c) : s_(s), b64_(base64), c_(c) {}
  std::string take(size_t n) {
    if (n > s_.size()) c_.fail("a binary array ends too early");
    std::string r;
    r.reserve(n);
    if (!b64_) {
      if (n > s_.size() - i_) c_.fail("a binary array ends too early");
      r.assign(s_.substr(i_, n));
      i_ += n;
      return r;
    }
    while (r.size() < n) {
      if (rest_.empty()) group();
      const size_t k = std::min(n - r.size(), rest_.size());
      r.append(rest_, 0, k);
      rest_.erase(0, k);
    }
    return r;
  }

private:
  void group() {
    unsigned v = 0;
    int k = 0, pad = 0;
    while (k < 4) {
      if (i_ >= s_.size()) c_.fail("a base64 array ends too early");
      const char ch = s_[i_++];
      int d;
      if (ch >= 'A' && ch <= 'Z') d = ch - 'A';
      else if (ch >= 'a' && ch <= 'z') d = ch - 'a' + 26;
      else if (ch >= '0' && ch <= '9') d = ch - '0' + 52;
      else if (ch == '+') d = 62;
      else if (ch == '/') d = 63;
      else if (ch == '=') { d = 0; ++pad; }
      else if (ch == ' ' || ch == '\n' || ch == '\r' || ch == '\t') continue;
      else c_.fail("a base64 array holds a character that does not belong there");
      v = v << 6 | static_cast<unsigned>(d);
      ++k;
    }
    if (pad > 2) c_.fail("a base64 array is damaged");
    for (int j = 0; j < 3 - pad; ++j) rest_.push_back(static_cast<char>(v >> (16 - 8 * j) & 255U));
  }
  std::string_view s_;
  bool b64_;
  const Ctx& c_;
  size_t i_ = 0;
  std::string rest_;
};

struct VtuFile {
  const std::string& text;
  const Ctx& c;
  size_t header = 4;       // bytes of a length
  bool zipped = false;
  size_t appended = std::string::npos;  // first byte of the appended data
  bool appended64 = false;

  unsigned long long length(Bytes& b) const {
    const auto s = b.take(header);
    if (header == 8) { std::uint64_t v; std::memcpy(&v, s.data(), 8); return v; }
    std::uint32_t v;
    std::memcpy(&v, s.data(), 4);
    return v;
  }
  std::string payload(const Tag& t) const {
    const std::string format = t.get("format", "ascii");
    std::string_view src;
    bool b64 = true;
    if (format == "binary") {
      src = std::string_view(text).substr(t.end, text.find('<', t.end) - t.end);
    } else {
      if (appended == std::string::npos) c.fail("an array points to appended data that is not in the file");
      const double offset = parse_double(t.get("offset", "0"));
      if (!(offset >= 0 && offset < static_cast<double>(text.size() - std::min(text.size(), appended)))) c.fail("an array points outside the appended data");
      const size_t at = appended + static_cast<size_t>(offset);
      src = std::string_view(text).substr(at);
      b64 = appended64;
    }
    Bytes b(src, b64, c);
    if (!zipped) {
      const auto n = length(b);
      if (n > text.size()) c.fail("an array is longer than the file");
      return b.take(static_cast<size_t>(n));
    }
    const auto blocks = length(b), full = length(b), last = length(b);
    if (blocks > text.size() || full > (1ULL << 32)) c.fail("a compressed array is damaged");
    std::vector<size_t> packed;
    for (unsigned long long k = 0; k < blocks; ++k) packed.push_back(static_cast<size_t>(length(b)));
    // each block is taken from the data that follow the header, which is padded on its own
    std::string all;
    for (size_t k = 0; k < packed.size(); ++k) {
      const auto z = b.take(packed[k]);
      uLongf n = static_cast<uLongf>(k + 1 == packed.size() && last ? last : full);
      if (n / 1100 > z.size() + 1) c.fail("a compressed array is damaged");  // zlib packs at most about 1000 to 1
      std::string out(n, '\0');
      if (uncompress(reinterpret_cast<Bytef*>(out.data()), &n, reinterpret_cast<const Bytef*>(z.data()), static_cast<uLong>(z.size())) != Z_OK) c.fail("a compressed array cannot be unpacked");
      out.resize(n);
      all += out;
    }
    return all;
  }
  template <class T> static void widen(const std::string& s, std::vector<double>& v) {
    v.resize(s.size() / sizeof(T));
    for (size_t k = 0; k < v.size(); ++k) {
      T x;
      std::memcpy(&x, s.data() + k * sizeof(T), sizeof(T));
      v[k] = static_cast<double>(x);
    }
  }
  /// Any array as doubles (whole numbers up to 2^53 stay exact).
  std::vector<double> array(const Tag& t) const {
    std::vector<double> v;
    if (t.get("format", "ascii") == "ascii") {
      if (t.single) return v;
      const std::string body = text.substr(t.end, text.find('<', t.end) - t.end);
      Words w(body, c);
      while (!w.done()) v.push_back(w.number());
      return v;
    }
    const auto s = payload(t);
    const std::string y = t.get("type");
    if (y == "Float64") widen<double>(s, v);
    else if (y == "Float32") widen<float>(s, v);
    else if (y == "Int64") widen<std::int64_t>(s, v);
    else if (y == "Int32") widen<std::int32_t>(s, v);
    else if (y == "Int16") widen<std::int16_t>(s, v);
    else if (y == "Int8") widen<std::int8_t>(s, v);
    else if (y == "UInt64") widen<std::uint64_t>(s, v);
    else if (y == "UInt32") widen<std::uint32_t>(s, v);
    else if (y == "UInt16") widen<std::uint16_t>(s, v);
    else if (y == "UInt8") widen<std::uint8_t>(s, v);
    else c.fail("array type '" + y + "' is not read");
    return v;
  }
};

TaggedMesh read_vtu(const std::string& text, const Ctx& c) {
  VtuFile f{text, c};
  // the appended data may be raw bytes: the tags end before them
  std::vector<Tag> tags;
  size_t i = 0;
  Tag t;
  while (next_tag(text, i, t)) {
    i = t.end;
    tags.push_back(t);
    if (t.name == "AppendedData" && !t.close) {
      f.appended64 = t.get("encoding") == "base64";
      const size_t a = text.find('_', t.end);
      if (a == std::string::npos) c.fail("the appended data do not start with an underscore");
      f.appended = a + 1;
      break;
    }
  }
  std::vector<double> xyz, conn, off, type, tag;
  std::string section, tag_name;
  int pieces = 0;
  bool grid = false;
  const std::vector<std::string> wanted{"tag", "unit", "gmsh:physical"};
  size_t rank = wanted.size();
  for (auto& a : tags) {
    if (a.name == "VTKFile" && !a.close) {
      if (a.get("type") != "UnstructuredGrid") c.fail("VTK file of type '" + a.get("type") + "'; an UnstructuredGrid is needed");
      if (a.get("byte_order", "LittleEndian") != "LittleEndian") c.fail("big-endian data are not read");
      f.header = a.get("header_type", "UInt32") == "UInt64" ? 8 : 4;
      const std::string z = a.get("compressor");
      if (!z.empty() && z != "vtkZLibDataCompressor") c.fail("compressed with " + z + "; save it with ZLib or without compression");
      f.zipped = !z.empty();
      grid = true;
    } else if (a.name == "Piece" && !a.close) {
      if (++pieces > 1) c.fail("has several pieces; save it as one (ParaView: Merge Blocks, then Clean to Grid)");
    } else if (a.name == "Points" || a.name == "Cells" || a.name == "CellData") {
      section = a.close || a.single ? "" : a.name;
    } else if (a.name == "DataArray" && !a.close) {
      const std::string name = a.get("Name");
      if (section == "Points") {
        xyz = f.array(a);
      } else if (section == "Cells") {
        if (name == "connectivity") conn = f.array(a);
        else if (name == "offsets") off = f.array(a);
        else if (name == "types") type = f.array(a);
      } else if (section == "CellData") {
        const auto k = static_cast<size_t>(std::find(wanted.begin(), wanted.end(), name) - wanted.begin());
        if (k < rank) {
          rank = k;
          tag = f.array(a);
          tag_name = name;
        }
      }
    }
  }
  if (!grid) c.fail("not a VTK XML file");
  if (tag_name.empty()) c.fail("has no cell data named tag, unit or gmsh:physical");
  if (xyz.size() % 3 || off.size() != type.size() || tag.size() != type.size()) c.fail("the arrays do not have the lengths they should have");
  std::vector<std::pair<long long, Vec3>> nodes(xyz.size() / 3);
  for (size_t k = 0; k < nodes.size(); ++k) {
    nodes[k] = {static_cast<long long>(k), {xyz[3 * k], xyz[3 * k + 1], xyz[3 * k + 2]}};
    if (!std::isfinite(norm(nodes[k].second))) c.fail("node " + std::to_string(k) + " has no position");
  }
  std::vector<RawElement> el;
  double from = 0;
  for (size_t k = 0; k < type.size(); ++k) {
    int shape = -1;
    switch (static_cast<int>(type[k])) {
      case 1: case 2: case 3: case 4: shape = 0; break;
      case 5: shape = 3; break;
      case 9: shape = kQuad; break;
      case 10: shape = 4; break;
      case 12: shape = 8; break;
      case 13: shape = 6; break;
      case 14: shape = 5; break;
      default: c.fail("cell " + std::to_string(k) + " has VTK type " + std::to_string(static_cast<int>(type[k])) + "; tetrahedra, pyramids, wedges and hexahedra with corner nodes only are read");
    }
    if (!(off[k] >= from) || off[k] > static_cast<double>(conn.size())) c.fail("the offsets of the cells do not fit their nodes");
    const size_t a = static_cast<size_t>(from), n = static_cast<size_t>(off[k]) - a;
    from = off[k];
    if (shape == 0) continue;
    if (n != S(count(shape))) c.fail("cell " + std::to_string(k) + " has " + std::to_string(n) + " nodes; its type has " + std::to_string(count(shape)));
    if (tag[k] != std::floor(tag[k]) || std::fabs(tag[k]) > 2e9) c.fail("the tag of cell " + std::to_string(k) + " is not a whole number");
    RawElement e{static_cast<long long>(k), static_cast<int>(tag[k]), shape, {}};
    for (size_t j = 0; j < n; ++j) {
      const double v = conn[a + j];
      if (!(v >= 0 && v < static_cast<double>(nodes.size()))) c.fail("cell " + std::to_string(k) + " uses a node that is not in the file");
      e.node[j] = static_cast<int>(v);
    }
    el.push_back(e);
  }
  return collect(std::move(nodes), std::move(el), "VTU, tags from '" + tag_name + "'");
}

/// Reverses a cell of negative volume by renumbering its nodes.
void turn(VolumeMesh& m, size_t c) {
  int* n = m.cell_nodes.data() + m.start[c];
  switch (m.type[c]) {
    case CellType::Tetrahedron: std::swap(n[2], n[3]); break;
    case CellType::Pyramid: std::swap(n[1], n[3]); break;
    case CellType::Prism: for (int k = 0; k < 3; ++k) std::swap(n[k], n[k + 3]); break;
    case CellType::Hexahedron: for (int k = 0; k < 4; ++k) std::swap(n[k], n[k + 4]); break;
  }
}
std::string plural(size_t n, const char* what) { return std::to_string(n) + " " + what + (n == 1 ? "" : "s"); }
int wall_tag(const WallFace& w) { return 100 + 10 * w.fault + w.wall; }
}  // namespace

TaggedMesh read_volume_mesh(const fs::path& p) {
  const Ctx c{p.filename().string()};
  const std::string text = read_file(p);
  if (p.extension() == ".msh") return read_msh(text, c);
  if (p.extension() == ".vtu") return read_vtu(text, c);
  throw Error(ErrorCode::Parse, c.file + ": the mesh formats are .msh and .vtu");
}

VolumeMesh link_mesh(const TaggedMesh& t, const MeshLinks& links) {
  auto refuse = [](const std::string& w) { throw Error(ErrorCode::Validation, "mesh from a file: " + w); };
  VolumeMesh m = t.mesh;
  if (m.cells() == 0) refuse("it has no cells");
  // units
  std::map<int, int> unit;
  for (auto& [name, tag] : links.units) {
    unit[tag] = static_cast<int>(m.unit_names.size());
    m.unit_names.push_back(name);
  }
  std::map<int, size_t> cells;
  for (int k : m.cell_unit) ++cells[k];
  for (auto& [tag, n] : cells)
    if (!unit.count(tag)) refuse(plural(n, "cell") + " with tag " + std::to_string(tag) + " that no unit is given (simulate.mesh.units)");
  for (auto& [name, tag] : links.units)
    if (!cells.count(tag)) refuse("unit " + name + " is given tag " + std::to_string(tag) + ", which no cell has");
  for (int& k : m.cell_unit) k = unit[k];
  // faults
  struct Use { int fault, wall; bool shared; };
  std::map<int, Use> use;
  for (auto& f : links.faults) {
    const int k = static_cast<int>(m.fault_names.size());
    m.fault_names.push_back(f.name);
    if (f.shared) {
      use[f.surface] = {k, 0, true};
    } else {
      use[f.wall0] = {k, 0, false};
      use[f.wall1] = {k, 1, false};
    }
  }
  for (auto& [tag, faces] : t.faces)
    if (!use.count(tag)) refuse(plural(faces.size(), "face") + " with tag " + std::to_string(tag) + " that no fault is given (simulate.mesh.faults); link them or take their tag away");
  for (auto& [tag, u] : use)
    if (!t.faces.count(tag)) refuse("fault " + m.fault_names[S(u.fault)] + " is given tag " + std::to_string(tag) + ", which no face has");
  // coordinates; nodes that no cell uses are left out
  std::vector<int> index(m.nodes.size(), -1);
  for (int n : m.cell_nodes) index[S(n)] = 0;
  size_t kept = 0;
  for (size_t n = 0; n < m.nodes.size(); ++n) {
    if (index[n] < 0) continue;
    index[n] = static_cast<int>(kept);
    Vec3 p = m.nodes[n] * links.to_metres;
    if (links.z_is_depth) p.z = -p.z;
    m.nodes[kept++] = p;
  }
  m.nodes.resize(kept);
  for (int& n : m.cell_nodes) n = index[S(n)];
  for (size_t c = 0; c < m.cells(); ++c)
    if (cell_volume(m, c) < 0) turn(m, c);
  // walls
  std::vector<WallFace> shared;
  std::vector<CellFace> all;
  if (!t.faces.empty()) all = all_cell_faces(m);
  for (auto& [tag, faces] : t.faces) {
    const auto& u = use[tag];
    const std::string& name = m.fault_names[S(u.fault)];
    for (auto w : faces) {
      w.fault = u.fault;
      w.wall = u.wall;
      for (int& n : w.node)
        if (n >= 0 && (n = index[S(n)]) < 0) refuse("a face of fault " + name + " with tag " + std::to_string(tag) + " uses a node that no cell uses");
      if (u.shared) {
        shared.push_back(w);
        continue;
      }
      auto key = w.node;
      std::sort(key.begin(), key.end());
      const auto a = std::lower_bound(all.begin(), all.end(), key, [](const CellFace& f, const std::array<int, 4>& k) { return f.key < k; });
      if (a == all.end() || a->key != key) refuse("a face of fault " + name + " with tag " + std::to_string(tag) + " is no face of a cell");
      if (a + 1 != all.end() && (a + 1)->key == key)
        refuse("a face of fault " + name + " with tag " + std::to_string(tag) + " lies between two cells: the walls are not separate; give the fault as one shared surface");
      w.cell = a->cell;
      m.walls.push_back(w);
    }
  }
  if (!shared.empty()) repr::open_walls(m, shared);
  std::stable_sort(m.walls.begin(), m.walls.end(), [](const WallFace& a, const WallFace& b) { return a.fault != b.fault ? a.fault < b.fault : a.wall < b.wall; });
  return m;
}

void write_msh(const VolumeMesh& m, const fs::path& p, const std::string& version) {
  if (version != "2.2" && version != "4.1") throw Error(ErrorCode::InvalidArgument, ".msh versions 2.2 and 4.1 are written, not " + version);
  std::string s = "$MeshFormat\n" + version + " 0 8\n$EndMeshFormat\n";
  auto num = [&](auto v) { s += std::to_string(v); };
  auto xyz = [&](const Vec3& q) { s += fmt_shortest(q.x) + " " + fmt_shortest(q.y) + " " + fmt_shortest(q.z); };
  std::vector<std::pair<int, std::string>> surfaces;
  for (size_t f = 0; f < m.fault_names.size(); ++f)
    for (int k = 0; k < 2; ++k)
      if (std::any_of(m.walls.begin(), m.walls.end(), [&](auto& w) { return w.fault == static_cast<int>(f) && w.wall == k; }))
        surfaces.push_back({100 + 10 * static_cast<int>(f) + k, m.fault_names[f] + (k ? " hanging wall" : " footwall")});
  s += "$PhysicalNames\n" + std::to_string(surfaces.size() + m.unit_names.size()) + "\n";
  for (auto& [tag, name] : surfaces) s += "2 " + std::to_string(tag) + " \"" + name + "\"\n";
  for (size_t u = 0; u < m.unit_names.size(); ++u) s += "3 " + std::to_string(u + 1) + " \"" + m.unit_names[u] + "\"\n";
  s += "$EndPhysicalNames\n";
  auto gmsh_type = [](CellType t) { return t == CellType::Tetrahedron ? 4 : t == CellType::Hexahedron ? 5 : t == CellType::Prism ? 6 : 7; };
  auto cell = [&](size_t c) {
    for (size_t q = m.start[c]; q < m.start[c + 1]; ++q) { s += ' '; num(m.cell_nodes[q] + 1); }
    s += '\n';
  };
  auto face = [&](const WallFace& w) {
    for (int n : w.node)
      if (n >= 0) { s += ' '; num(n + 1); }
    s += '\n';
  };
  const size_t nc = m.cells(), ne = nc + m.walls.size();
  if (version == "2.2") {
    s += "$Nodes\n" + std::to_string(m.nodes.size()) + "\n";
    for (size_t n = 0; n < m.nodes.size(); ++n) { num(n + 1); s += ' '; xyz(m.nodes[n]); s += '\n'; }
    s += "$EndNodes\n$Elements\n" + std::to_string(ne) + "\n";
    for (size_t c = 0; c < nc; ++c) {
      const std::string tag = std::to_string(m.cell_unit[c] + 1);
      num(c + 1);
      s += " " + std::to_string(gmsh_type(m.type[c])) + " 2 " + tag + " " + tag;
      cell(c);
    }
    for (size_t k = 0; k < m.walls.size(); ++k) {
      const std::string tag = std::to_string(wall_tag(m.walls[k]));
      num(nc + k + 1);
      s += std::string(m.walls[k].node[3] < 0 ? " 2 2 " : " 3 2 ") + tag + " " + tag;
      face(m.walls[k]);
    }
  } else {
    // one volume per unit, one surface per wall
    Vec3 lo{1e300, 1e300, 1e300}, hi{-1e300, -1e300, -1e300};
    for (auto& q : m.nodes) {
      lo = {std::min(lo.x, q.x), std::min(lo.y, q.y), std::min(lo.z, q.z)};
      hi = {std::max(hi.x, q.x), std::max(hi.y, q.y), std::max(hi.z, q.z)};
    }
    auto entity = [&](int tag) {
      num(tag);
      s += ' ';
      xyz(lo);
      s += ' ';
      xyz(hi);
      s += " 1 " + std::to_string(tag) + " 0\n";
    };
    s += "$Entities\n0 0 " + std::to_string(surfaces.size()) + " " + std::to_string(m.unit_names.size()) + "\n";
    for (auto& f : surfaces) entity(f.first);
    for (size_t u = 0; u < m.unit_names.size(); ++u) entity(static_cast<int>(u) + 1);
    const std::string nn = std::to_string(m.nodes.size());
    s += "$EndEntities\n$Nodes\n1 " + nn + " 1 " + nn + "\n3 1 0 " + nn + "\n";
    for (size_t n = 0; n < m.nodes.size(); ++n) { num(n + 1); s += '\n'; }
    for (auto& q : m.nodes) { xyz(q); s += '\n'; }
    std::map<std::array<int, 3>, std::vector<size_t>> block;  // dimension, entity, Gmsh type -> element numbers
    for (size_t c = 0; c < nc; ++c) block[{3, m.cell_unit[c] + 1, gmsh_type(m.type[c])}].push_back(c);
    for (size_t k = 0; k < m.walls.size(); ++k) block[{2, wall_tag(m.walls[k]), m.walls[k].node[3] < 0 ? 2 : 3}].push_back(nc + k);
    s += "$EndNodes\n$Elements\n" + std::to_string(block.size()) + " " + std::to_string(ne) + " 1 " + std::to_string(ne) + "\n";
    for (auto& [b, e] : block) {
      s += std::to_string(b[0]) + " " + std::to_string(b[1]) + " " + std::to_string(b[2]) + " " + std::to_string(e.size()) + "\n";
      for (size_t k : e) {
        num(k + 1);
        if (k < nc) cell(k); else face(m.walls[k - nc]);
      }
    }
  }
  write_file(p, s + "$EndElements\n");
}

void write_vtu(const VolumeMesh& m, const fs::path& p) {
  const size_t n = m.cells() + m.walls.size();
  std::string s = "<?xml version=\"1.0\"?>\n<VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\">\n<UnstructuredGrid>\n<Piece NumberOfPoints=\"" +
                  std::to_string(m.nodes.size()) + "\" NumberOfCells=\"" + std::to_string(n) + "\">\n<Points>\n<DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">\n";
  for (auto& q : m.nodes) s += fmt_shortest(q.x) + " " + fmt_shortest(q.y) + " " + fmt_shortest(q.z) + "\n";
  s += "</DataArray>\n</Points>\n<Cells>\n<DataArray type=\"Int64\" Name=\"connectivity\" format=\"ascii\">\n";
  // the node order is the one VTK computes with: its own volume filter finds every cell positive
  for (size_t c = 0; c < m.cells(); ++c)
    for (size_t q = m.start[c]; q < m.start[c + 1]; ++q) s += std::to_string(m.cell_nodes[q]) + (q + 1 < m.start[c + 1] ? " " : "\n");
  for (auto& w : m.walls) {
    for (int k = 0; k < 4; ++k)
      if (w.node[S(k)] >= 0) s += (k ? " " : "") + std::to_string(w.node[S(k)]);
    s += '\n';
  }
  s += "</DataArray>\n<DataArray type=\"Int64\" Name=\"offsets\" format=\"ascii\">\n";
  size_t at = 0;
  for (size_t c = 0; c < m.cells(); ++c) s += std::to_string(at = m.start[c + 1]) + "\n";
  for (auto& w : m.walls) s += std::to_string(at += w.node[3] < 0 ? 3U : 4U) + "\n";
  s += "</DataArray>\n<DataArray type=\"UInt8\" Name=\"types\" format=\"ascii\">\n";
  for (auto t : m.type) s += t == CellType::Tetrahedron ? "10\n" : t == CellType::Hexahedron ? "12\n" : t == CellType::Prism ? "13\n" : "14\n";
  for (auto& w : m.walls) s += w.node[3] < 0 ? "5\n" : "9\n";
  s += "</DataArray>\n</Cells>\n<CellData Scalars=\"tag\">\n<DataArray type=\"Int32\" Name=\"tag\" format=\"ascii\">\n";
  for (int u : m.cell_unit) s += std::to_string(u + 1) + "\n";
  for (auto& w : m.walls) s += std::to_string(wall_tag(w)) + "\n";
  write_file(p, s + "</DataArray>\n</CellData>\n</Piece>\n</UnstructuredGrid>\n</VTKFile>\n");
}

namespace {
std::string values(const std::vector<MeshValues>& f, size_t n) {
  std::string s;
  for (auto& a : f) {
    const size_t many = S(a.components);
    if (a.v->size() != many * n) throw Error(ErrorCode::InvalidArgument, "mesh values '" + a.name + "' do not fit the mesh");
    s += "<DataArray type=\"Float64\" Name=\"" + a.name + (many > 1 ? "\" NumberOfComponents=\"" + std::to_string(many) : std::string()) + "\" format=\"ascii\">\n";
    for (size_t k = 0; k < a.v->size(); ++k) s += (std::isfinite((*a.v)[k]) ? fmt_fixed((*a.v)[k], a.decimals) : std::string("-9999")) + ((k + 1) % many ? " " : "\n");
    s += "</DataArray>\n";
  }
  return s;
}
std::string vtu_text(const VolumeMesh& m, bool cells, const std::vector<MeshValues>& at_nodes, const std::vector<MeshValues>& on) {
  // only the nodes that are used
  std::vector<int> id(m.nodes.size(), -1);
  std::vector<int> used;
  auto use = [&](int n) { if (id[S(n)] < 0) { id[S(n)] = 0; } };
  if (cells) for (int n : m.cell_nodes) use(n);
  else for (auto& w : m.walls) for (int n : w.node) if (n >= 0) use(n);
  for (size_t n = 0; n < id.size(); ++n)
    if (id[n] == 0) { id[n] = static_cast<int>(used.size()); used.push_back(static_cast<int>(n)); }
  const size_t count = cells ? m.cells() : m.walls.size();
  std::string s = "<?xml version=\"1.0\"?>\n<VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\">\n<UnstructuredGrid>\n<Piece NumberOfPoints=\"" +
                  std::to_string(used.size()) + "\" NumberOfCells=\"" + std::to_string(count) + "\">\n<Points>\n<DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">\n";
  for (int n : used) s += fmt_fixed(m.nodes[S(n)].x, 3) + " " + fmt_fixed(m.nodes[S(n)].y, 3) + " " + fmt_fixed(m.nodes[S(n)].z, 3) + "\n";
  s += "</DataArray>\n</Points>\n<Cells>\n<DataArray type=\"Int64\" Name=\"connectivity\" format=\"ascii\">\n";
  if (cells) {
    for (size_t c = 0; c < m.cells(); ++c)
      for (size_t q = m.start[c]; q < m.start[c + 1]; ++q) s += std::to_string(id[S(m.cell_nodes[q])]) + (q + 1 < m.start[c + 1] ? " " : "\n");
  } else {
    for (auto& w : m.walls) {
      for (int k = 0; k < 4; ++k)
        if (w.node[S(k)] >= 0) s += (k ? " " : "") + std::to_string(id[S(w.node[S(k)])]);
      s += '\n';
    }
  }
  s += "</DataArray>\n<DataArray type=\"Int64\" Name=\"offsets\" format=\"ascii\">\n";
  size_t at = 0;
  if (cells) for (size_t c = 0; c < m.cells(); ++c) s += std::to_string(m.start[c + 1]) + "\n";
  else for (auto& w : m.walls) s += std::to_string(at += w.node[3] < 0 ? 3U : 4U) + "\n";
  s += "</DataArray>\n<DataArray type=\"UInt8\" Name=\"types\" format=\"ascii\">\n";
  if (cells) for (auto t : m.type) s += t == CellType::Tetrahedron ? "10\n" : t == CellType::Hexahedron ? "12\n" : t == CellType::Prism ? "13\n" : "14\n";
  else for (auto& w : m.walls) s += w.node[3] < 0 ? "5\n" : "9\n";
  s += "</DataArray>\n</Cells>\n";
  if (!at_nodes.empty()) {
    std::vector<std::vector<double>> part(at_nodes.size());
    auto f = at_nodes;
    for (size_t k = 0; k < f.size(); ++k) {
      const size_t many = S(f[k].components);
      if (f[k].v->size() != many * m.nodes.size()) throw Error(ErrorCode::InvalidArgument, "mesh values '" + f[k].name + "' do not fit the mesh");
      for (int n : used)
        for (size_t q = 0; q < many; ++q) part[k].push_back((*f[k].v)[many * S(n) + q]);
      f[k].v = &part[k];
    }
    s += "<PointData>\n" + values(f, used.size()) + "</PointData>\n";
  }
  s += "<CellData Scalars=\"tag\">\n<DataArray type=\"Int32\" Name=\"tag\" format=\"ascii\">\n";
  if (cells) for (int u : m.cell_unit) s += std::to_string(u + 1) + "\n";
  else for (auto& w : m.walls) s += std::to_string(wall_tag(w)) + "\n";
  return s + "</DataArray>\n" + values(on, count) + "</CellData>\n</Piece>\n</UnstructuredGrid>\n</VTKFile>\n";
}
}  // namespace

void write_vtu_cells(const VolumeMesh& m, const fs::path& p, const std::vector<MeshValues>& at_nodes, const std::vector<MeshValues>& in_cells) {
  write_file(p, vtu_text(m, true, at_nodes, in_cells));
}
void write_vtu_walls(const VolumeMesh& m, const fs::path& p, const std::vector<MeshValues>& on_faces) { write_file(p, vtu_text(m, false, {}, on_faces)); }

}  // namespace stratonix::io
