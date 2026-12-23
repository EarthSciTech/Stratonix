/// @file volume_mesh.hpp
/// @brief The unstructured volume mesh of the geomechanics (STX-TN-19 section 5): tetrahedra,
/// pyramids, prisms and hexahedra, one unit per cell, and the faces of both walls of every fault.
#pragma once
#include <array>
#include <cstdint>
#include <initializer_list>
#include <string>
#include <vector>

#include "stratonix/core/geometry.hpp"

namespace stratonix {

/// The value is the number of nodes. Node order as in VTK: prisms carry one triangle, then the
/// other, so that the volume is positive.
enum class CellType : std::uint8_t { Tetrahedron = 4, Pyramid = 5, Prism = 6, Hexahedron = 8 };

/// One face of a fault wall: wall 0 is the footwall, wall 1 the hanging wall. node[3] is -1 for a triangle.
struct WallFace {
  int fault = -1, wall = 0;
  std::array<int, 4> node{-1, -1, -1, -1};
  int cell = -1;
};

struct VolumeMesh {
  std::vector<Vec3> nodes;               ///< m; x east, y north, z up
  std::vector<CellType> type;            ///< per cell
  std::vector<std::size_t> start{0};     ///< cell k has nodes cell_nodes[start[k]] to [start[k + 1])
  std::vector<int> cell_nodes;
  std::vector<int> cell_unit;            ///< index into unit_names
  std::vector<std::string> unit_names, fault_names;
  std::vector<WallFace> walls;
  std::size_t cells() const { return type.size(); }
  void add_cell(CellType t, std::initializer_list<int> n, int unit) {
    type.push_back(t);
    cell_nodes.insert(cell_nodes.end(), n.begin(), n.end());
    start.push_back(cell_nodes.size());
    cell_unit.push_back(unit);
  }
};

/// Part of the fault surface where one face of wall 0 meets one face of wall 1.
struct Overlap {
  int fault = -1;
  int face0 = -1, face1 = -1;                  ///< indices into VolumeMesh::walls
  std::vector<std::array<double, 2>> polygon;  ///< convex, counter-clockwise, in fault coordinates (along strike, depth)
  std::array<std::array<double, 2>, 4> corners0{}, corners1{};  ///< the corners of both faces in fault coordinates, in the order of WallFace::node
  double area_factor = 1;                      ///< true area / area in fault coordinates
  Vec3 normal;                                 ///< unit normal from wall 0 to wall 1
};

/// Faces of a cell type as local node numbers, outward for a cell of positive volume.
const std::vector<std::vector<int>>& cell_faces(CellType t);

/// Shape functions and their derivatives by the local coordinates at one integration point: one point
/// for tetrahedra, 3 x 2 for prisms, 2 x 2 x 2 for hexahedra and pyramids.
struct ShapePoint { double weight = 0; std::vector<double> n; std::vector<Vec3> d; };
const std::vector<ShapePoint>& cell_quadrature(CellType t);
/// Determinant of the Jacobian of a cell at an integration point.
double jacobian(const VolumeMesh& m, std::size_t cell, const ShapePoint& q);
double cell_volume(const VolumeMesh& m, std::size_t cell);

/// One face of one cell; `key` holds its node numbers in ascending order (first entry -1 for a triangle).
struct CellFace { std::array<int, 4> key; int cell = -1, face = -1; };
/// Every face of every cell, sorted by key and then by cell.
std::vector<CellFace> all_cell_faces(const VolumeMesh& m);

/// Quality and consistency of a mesh (checks C46 to C48).
struct VolumeMeshQuality {
  double volume = 0;            ///< sum of the cell volumes (m3)
  double min_volume = 0;        ///< smallest cell volume (m3)
  double min_jacobian = 0;      ///< smallest Jacobian determinant times weight at an integration point (m3)
  double min_angle = 0;         ///< smallest angle between two faces of a cell (deg)
  double share_below_5deg = 0;  ///< share of the cells with an angle below 5 degrees
  std::size_t open_faces = 0;   ///< faces of one cell only, neither on the outside nor on a fault wall
  std::size_t shared_by_more = 0;  ///< faces of more than two cells
};
VolumeMeshQuality volume_mesh_quality(const VolumeMesh& m);

}  // namespace stratonix
