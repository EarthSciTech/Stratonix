// Shared by the two mesh generators (STX-TN-19 section 5).
#pragma once
#include <optional>

#include "stratonix/repr/mesher.hpp"

namespace stratonix::repr {

/// The surface of one fault of a model, found point by point through the Model interface.
class FaultSurfacePoints {
 public:
  FaultSurfacePoints(const Model& m, int fault);
  const FaultInfo& info() const { return *info_; }
  int fault() const { return fault_; }
  const Vec3& strike() const { return s_; }  ///< along strike, horizontal
  const Vec3& across() const { return h_; }  ///< horizontal, towards the hanging wall
  /// The point at position u along strike and at a depth; empty where the fault does not reach it.
  std::optional<Vec3> at(double u, double depth) const;
  double distance(const Vec3& p) const;
  double extent(const Vec3& p) const;        ///< below 1: inside the tip line
  bool moves(const Vec3& p) const;           ///< true where the fault displaces the rock on one of its sides
  double along(const Vec3& p) const { return dot(p - info_->ref_point, s_); }

 private:
  const Model& m_;
  int fault_;
  const FaultInfo* info_;
  Vec3 s_, h_;
  double slope_ = 0, span_ = 0;              // horizontal distance per metre of depth; largest search
};
/// The fault another one ends on ("abuts ...", "splay of ..."), or -1.
int abutted_fault(const Model& m, int fault);
/// Two faults that cross inside the model although neither ends on the other: a place, or empty.
struct Crossing { int a, b; Vec3 at; };
std::optional<Crossing> crossing_faults(const Model& m);

MeshResult layered_mesh(const Model& m, const MesherOptions& o);
MeshResult cut_tetrahedra_mesh(const Model& m, const MesherOptions& o);

}  // namespace stratonix::repr
