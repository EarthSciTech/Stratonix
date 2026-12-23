// Unstructured meshes with clean faults (STX-TN-19 section 5).
#include "stratonix/repr/mesher.hpp"

#include "stratonix/core/error.hpp"

namespace stratonix::repr {
namespace {
[[noreturn]] void todo(const char* f, const char* part) {
  throw Error(ErrorCode::NotImplemented, std::string(f) + ": not implemented until part " + part + " (STX-TN-19)");
}
}  // namespace

MeshResult generate_mesh(const Model&, const MesherOptions& o) { todo("generate_mesh", o.mesher == "cut_tetrahedra" ? "GM-4" : "GM-3"); }
FaultCoordinates fault_coordinates(const Model&, int) { todo("fault_coordinates", "GM-3"); }
FaultCoordinates fitted_plane_coordinates(const VolumeMesh&, int) { todo("fitted_plane_coordinates", "GM-2"); }
OverlapResult overlap_polygons(const VolumeMesh&, int, const FaultCoordinates&) { todo("overlap_polygons", "GM-2"); }
std::vector<int> open_walls(VolumeMesh&, const std::vector<WallFace>&) { todo("open_walls", "GM-2"); }
CleanFaults clean_faults(const Model&, const VolumeMesh&) { todo("clean_faults", "GM-3"); }

}  // namespace stratonix::repr
