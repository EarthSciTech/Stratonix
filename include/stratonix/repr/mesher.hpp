/// @file mesher.hpp
/// @brief Unstructured meshes with clean faults (STX-TN-19 section 5): the two generators, the
/// opening of fault walls, and the overlap polygons that join walls whose faces do not match.
#pragma once
#include <array>
#include <functional>
#include <string>
#include <utility>
#include <vector>

#include "stratonix/core/volume_mesh.hpp"
#include "stratonix/model/model.hpp"
#include "stratonix/registry/registry.hpp"

namespace stratonix::repr {

struct MesherOptions {
  std::string mesher = "auto";               ///< auto | layered | cut_tetrahedra | a plug-in
  double size_fault = 0, size_well = 0, size_far = 0;  ///< m
  double layer_default = 0;                  ///< thickest layer (m)
  std::vector<double> layer_unit;            ///< per model unit, 0: the default
  double below = 0, sides = 0;               ///< rock added below the base and around the model (m)
  std::vector<std::array<double, 2>> well_points;      ///< map positions that get a node
  bool split_prisms = false;                 ///< tetrahedra only: prisms split along the walls' diagonals
};
struct MeshResult {
  VolumeMesh mesh;
  std::string mesher, reason;                ///< which generator was used, and why
  double min_map_angle = 0;                  ///< smallest angle of the map triangles (deg; layered only), corners between two fault traces left out
};
/// Plugin interface of kind Mesher; built in: "layered" and "cut_tetrahedra".
class Mesher : public registry::PluginBase {
 public:
  virtual MeshResult generate(const Model& m, const MesherOptions& o) const = 0;
};
/// Generate a mesh. `auto` takes layered prisms, and cut tetrahedra where faults cross or pillars cannot
/// follow them; the result says why. Every mesh is checked before it is returned; one that does not keep
/// rules 1 to 3 of section 5.1 is refused with Error(Build) and the place.
MeshResult generate_mesh(const Model& m, const MesherOptions& o);

/// Coordinates on a fault surface: along strike, and down the dip (depth plus horizontal distance, which
/// also serves faults that flatten).
using FaultCoordinates = std::function<std::array<double, 2>(const Vec3&)>;
FaultCoordinates fault_coordinates(const Model& m, int fault);
/// The same from a plane fitted to the walls of one fault, for a mesh without a model (planar faults only).
FaultCoordinates fitted_plane_coordinates(const VolumeMesh& m, int fault);

struct OverlapResult {
  std::vector<Overlap> overlaps;
  double uncovered = 0;                      ///< largest share of a wall face, by area, without a partner or counted twice
};
/// `model`: needed where a curved fault ends on another fault or on a side along a curve; there the two walls have
/// different corners, and the polygons run through all of them.
OverlapResult overlap_polygons(const VolumeMesh& m, int fault, const FaultCoordinates& uv, const Model* model = nullptr);

/// Open faults given as shared surfaces: one copy of a node per group of cells that can be reached
/// around it without crossing a fault. `faces` holds triangles or quads (node[3] = -1) with their
/// fault; `wall` and `cell` are filled here. Returns, per node, the node it was copied from.
std::vector<int> open_walls(VolumeMesh& m, const std::vector<WallFace>& faces);

/// Largest distance of a wall node from its fault, and cells that cross a fault or a unit boundary (C46).
struct CleanFaults {
  double max_distance = 0;
  std::size_t crossing_fault = 0, crossing_unit = 0;
  Vec3 where;  ///< the middle of the first such cell
};
CleanFaults clean_faults(const Model& m, const VolumeMesh& v);

}  // namespace stratonix::repr
