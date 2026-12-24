/// @file walls.hpp
/// @brief Integration points on fault walls whose faces do not match (STX-TN-19 section 5.5), shared by
/// the pressure and the mechanics solvers.
#pragma once
#include <array>
#include <vector>

#include "stratonix/core/volume_mesh.hpp"

namespace stratonix::fem {

/// One integration point: shape values of the face on each wall. Four entries; -1 marks an unused one.
struct WallPoint {
  int fault = -1, face0 = -1, face1 = -1;  ///< fault, faces of wall 0 and wall 1
  double weight = 0;             ///< m2
  Vec3 normal;                   ///< from wall 0 to wall 1
  Vec3 position;                 ///< on wall 0
  std::array<int, 4> node0{-1, -1, -1, -1}, node1{-1, -1, -1, -1};
  std::array<double, 4> n0{}, n1{};
};
std::vector<WallPoint> wall_points(const VolumeMesh& m, const std::vector<Overlap>& overlaps);

/// The same at one point of an overlap polygon, in fault coordinates (weight 0).
WallPoint wall_point_at(const VolumeMesh& m, const Overlap& o, const std::array<double, 2>& at);

/// The jump across a fault averaged at one node of its wall 0: jump = sum of value(node) * weight. Tying the
/// walls at every integration point instead makes open faults too stiff.
struct WallJump {
  int fault = -1, node = -1;
  double area = 0;               ///< m2 that belongs to the node
  Vec3 normal;                   ///< mean of the normals there, unit length
  std::vector<std::pair<int, double>> weight;  ///< by node, ascending; wall 1 minus wall 0
};
std::vector<WallJump> wall_jumps(const std::vector<WallPoint>& points);
/// The same with the functions dual to the shape functions of wall 0 (Wohlmuth 2000): on wall 0 only the node itself is
/// left, so where the faces of both walls match, every node meets one node. A jump that is linear along the fault is
/// still exact. Used for flow, where plain averages let pressures overshoot beside the edge of a reservoir.
std::vector<WallJump> facing_nodes(const std::vector<WallPoint>& points);

}  // namespace stratonix::fem
