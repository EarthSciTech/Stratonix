/// @file volume_mesh.hpp
/// @brief Reading and writing unstructured meshes: Gmsh .msh (2.2 and 4.1, ASCII) and .vtu
/// (STX-TN-19 section 5.4).
#pragma once
#include <filesystem>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "stratonix/core/volume_mesh.hpp"

namespace stratonix::io {

/// A mesh as it is in the file: tags are not yet linked to units and faults.
struct TaggedMesh {
  VolumeMesh mesh;                             ///< cell_unit holds the tag; coordinates as in the file
  std::map<int, std::vector<WallFace>> faces;  ///< tagged surface faces, by tag
  std::string report;                          ///< format, version and what was met
};
TaggedMesh read_volume_mesh(const std::filesystem::path& p);

/// What the description says about the file (simulate.mesh). Anything unlinked is refused.
struct MeshLinks {
  double to_metres = 1;
  bool z_is_depth = false;
  std::vector<std::pair<std::string, int>> units;
  struct Fault { std::string name; bool shared = false; int wall0 = 0, wall1 = 0, surface = 0; };
  std::vector<Fault> faults;
};
VolumeMesh link_mesh(const TaggedMesh& t, const MeshLinks& links);

/// Units are tagged from 1; the walls of fault f (from 0) are tagged 100 + 10 f and 101 + 10 f.
void write_msh(const VolumeMesh& m, const std::filesystem::path& p, const std::string& version = "2.2");
void write_vtu(const VolumeMesh& m, const std::filesystem::path& p);
/// Values on a mesh, written with it: per node, and per cell or per wall face; `components` of them one after the other.
struct MeshValues { std::string name; const std::vector<double>* v = nullptr; int decimals = 0; int components = 1; };
/// The cells with their unit (`tag`) and the values given.
void write_vtu_cells(const VolumeMesh& m, const std::filesystem::path& p, const std::vector<MeshValues>& at_nodes, const std::vector<MeshValues>& in_cells = {});
/// The fault walls as surfaces with their tag (as in write_msh) and the values given. Missing values are written as -9999.
void write_vtu_walls(const VolumeMesh& m, const std::filesystem::path& p, const std::vector<MeshValues>& on_faces);

}  // namespace stratonix::io
