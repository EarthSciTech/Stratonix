// The unstructured volume mesh (STX-TN-19 section 5).
#include "stratonix/core/volume_mesh.hpp"

#include "stratonix/core/error.hpp"

namespace stratonix {

VolumeMeshQuality volume_mesh_quality(const VolumeMesh&) {
  throw Error(ErrorCode::NotImplemented, "volume_mesh_quality: not implemented until part GM-2 (STX-TN-19)");
}

}  // namespace stratonix
