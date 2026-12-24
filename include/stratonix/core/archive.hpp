/// @file archive.hpp
/// @brief Keeps values in a string of bytes and gives them back: for restarts. One function `keep(archive, value)` per type serves
/// both ways, so that nothing can be written and forgotten when reading. Little-endian, and only for the version that wrote it.
#pragma once
#include <array>
#include <cstdint>
#include <cstring>
#include <map>
#include <set>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

#include "stratonix/core/error.hpp"
#include "stratonix/core/geometry.hpp"

namespace stratonix {

class Archive {
 public:
  Archive() = default;                                          ///< for writing
  explicit Archive(std::string bytes) : bytes_(std::move(bytes)), reading_(true) {}
  bool reading() const { return reading_; }
  bool finished() const { return at_ == bytes_.size(); }
  const std::string& bytes() const { return bytes_; }
  void raw(void* p, std::size_t n) {
    if (!reading_) { bytes_.append(static_cast<const char*>(p), n); return; }
    if (n > bytes_.size() - at_) throw Error(ErrorCode::InvalidArgument, "restart: the file ends too early");
    if (n > 0) std::memcpy(p, bytes_.data() + at_, n);
    at_ += n;
  }
  /// Number of entries of a list; `least`: bytes that every entry takes at least, so that a damaged file cannot ask for all memory.
  std::size_t count(std::size_t n, std::size_t least) {
    std::uint64_t k = n;
    raw(&k, sizeof k);
    if (reading_ && least > 0 && k > (bytes_.size() - at_) / least) throw Error(ErrorCode::InvalidArgument, "restart: the file is damaged");
    return static_cast<std::size_t>(k);
  }

 private:
  std::string bytes_;
  std::size_t at_ = 0;
  bool reading_ = false;
};

template <class T> std::enable_if_t<std::is_arithmetic_v<T> || std::is_enum_v<T>> keep(Archive& a, T& v) { a.raw(&v, sizeof v); }
inline void keep(Archive& a, std::string& v) {
  v.resize(a.count(v.size(), 1));
  a.raw(v.data(), v.size());
}
inline void keep(Archive& a, Vec3& v) { keep(a, v.x); keep(a, v.y); keep(a, v.z); }
template <class A, class B> void keep(Archive& a, std::pair<A, B>& v);
template <class T, std::size_t N> void keep(Archive& a, std::array<T, N>& v);
template <class T> void keep(Archive& a, std::vector<T>& v);
template <class T> void keep(Archive& a, std::set<T>& v);
template <class K, class V> void keep(Archive& a, std::map<K, V>& v);

template <class A, class B> void keep(Archive& a, std::pair<A, B>& v) { keep(a, v.first); keep(a, v.second); }
template <class T, std::size_t N> void keep(Archive& a, std::array<T, N>& v) {
  if constexpr (std::is_arithmetic_v<T>) a.raw(v.data(), N * sizeof(T));
  else
    for (auto& x : v) keep(a, x);
}
inline void keep(Archive& a, std::vector<bool>& v) {
  v.resize(a.count(v.size(), 1));
  for (std::size_t k = 0; k < v.size(); ++k) {
    char c = v[k] ? 1 : 0;
    a.raw(&c, 1);
    v[k] = c != 0;
  }
}
template <class T> void keep(Archive& a, std::vector<T>& v) {
  if constexpr (std::is_arithmetic_v<T>) {
    v.resize(a.count(v.size(), sizeof(T)));
    a.raw(v.data(), v.size() * sizeof(T));
  } else {
    v.resize(a.count(v.size(), 1));
    for (auto& x : v) keep(a, x);
  }
}
template <class T> void keep(Archive& a, std::set<T>& v) {
  std::vector<T> l(v.begin(), v.end());
  keep(a, l);
  if (a.reading()) v = std::set<T>(l.begin(), l.end());
}
template <class K, class V> void keep(Archive& a, std::map<K, V>& v) {
  std::vector<std::pair<K, V>> l(v.begin(), v.end());
  keep(a, l);
  if (a.reading()) v = std::map<K, V>(l.begin(), l.end());
}
/// Several values, one after the other.
template <class First, class... More> void keep_all(Archive& a, First& first, More&... more) {
  keep(a, first);
  if constexpr (sizeof...(More) > 0) keep_all(a, more...);
}

}  // namespace stratonix
