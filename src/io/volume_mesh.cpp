// Reading and writing unstructured meshes (STX-TN-19 section 5.4).
#include "stratonix/io/volume_mesh.hpp"

#include "stratonix/core/error.hpp"

namespace stratonix::io {
namespace {
[[noreturn]] void todo(const char* f) { throw Error(ErrorCode::NotImplemented, std::string(f) + ": not implemented until part GM-2 (STX-TN-19)"); }
}  // namespace

TaggedMesh read_volume_mesh(const std::filesystem::path&) { todo("read_volume_mesh"); }
VolumeMesh link_mesh(const TaggedMesh&, const MeshLinks&) { todo("link_mesh"); }
void write_msh(const VolumeMesh&, const std::filesystem::path&, const std::string&) { todo("write_msh"); }
void write_vtu(const VolumeMesh&, const std::filesystem::path&) { todo("write_vtu"); }

}  // namespace stratonix::io
