/// @file triangulate.hpp
/// @brief Triangles in a rectangle that keep given lines as edges and have no thin corners
/// (STX-TN-19 section 5.2, step 1): Delaunay triangulation with refinement after Ruppert (1995).
/// The tests of position are exact, so the triangles are always valid.
#pragma once
#include <array>
#include <functional>
#include <vector>

namespace stratonix {

/// Sign of the area of triangle a, b, c: positive when they run counter-clockwise. Exact.
int orientation(const std::array<double, 2>& a, const std::array<double, 2>& b, const std::array<double, 2>& c);
/// Positive when d lies inside the circle through a, b, c (counter-clockwise). Exact.
int in_circle(const std::array<double, 2>& a, const std::array<double, 2>& b, const std::array<double, 2>& c, const std::array<double, 2>& d);

struct TriangulationInput {
  std::array<double, 2> lo{}, hi{};                ///< the rectangle
  std::vector<std::array<double, 2>> points;       ///< given points, inside or on the sides
  struct Line { int a, b, tag; };
  std::vector<Line> lines;                         ///< between given points; they meet only at given points
  std::function<double(const std::array<double, 2>&)> size;  ///< wanted edge length
  double min_angle = 25;                           ///< degrees aimed at
};
struct Triangulation {
  std::vector<std::array<double, 2>> points;       ///< the given points first
  std::vector<std::array<int, 3>> triangles;       ///< counter-clockwise
  /// Pieces of the lines. Points added on a line lie between a and b at the shares ta, tb of its length.
  struct Piece { int a, b, line; double ta, tb; };
  std::vector<Piece> pieces;
};
/// Throws Error(Build) when two lines cross or a line cannot be kept.
Triangulation triangulate(const TriangulationInput& in);

}  // namespace stratonix
