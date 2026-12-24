/// @file simulate.hpp
/// @brief `stratonix simulate` (STX-TN-19): mesh, properties, schedule, coupling, restart and outputs.
#pragma once
#include <filesystem>
#include <string>

#include "stratonix/checks/checks.hpp"
#include "stratonix/desc/description.hpp"

namespace stratonix {

struct SimulateOptions {
  std::filesystem::path restart;  ///< output folder of an earlier run to go on from (empty: from the start)
  bool restart_files = true;      ///< keep the state at every output time in simulate/restart, from which a run can go on
  bool cells = true;              ///< write the cells and fault walls for ParaView
  bool figures = true;
  unsigned threads = 0;           ///< 0: all cores
};
/// One fault at one output time with one kind of side; pressures and margins in Pa, NaN when not available.
struct FaultPressure {
  std::string sides, fault;                      ///< open | closed
  double time = 0;                               ///< s
  double highest[2] = {kNaN, kNaN};              ///< largest pressure rise on the footwall and on the hanging wall
  double jump = kNaN;                            ///< largest difference between the walls
  double margin = kNaN, margin_held = kNaN;      ///< smallest change left to slip or opening: along the stress path of equation 11, and with total stress held
  double margin_buoyancy = kNaN;                 ///< the smaller of the two with the CO2 column of equation 12 added (assumed)
  Vec3 where;                                    ///< place of the smallest margin
};
/// One fault at one output time (0: before injection) with the stresses calculated in the rock on its two sides
/// (STX-TN-19 section 7): pressures in Pa, NaN when not available.
struct FaultStress {
  std::string sides, fault;
  double time = 0;                               ///< s
  double margin = kNaN;                          ///< smallest pressure change left to slip or opening, total stress held; below zero: exceeded
  double margin_higher = kNaN;                   ///< the same with the higher of the two walls' pressures instead of their mean
  double normal = kNaN, shear = kNaN;            ///< effective normal stress and shear stress at the smallest margin
  double tendency = kNaN;                        ///< largest shear over effective normal stress anywhere on the fault
  Vec3 where;
};
/// What one frictional fault did by one output time.
struct FaultSlip {
  std::string sides, fault;
  double time = 0;                               ///< s
  double area = 0, sliding = 0, open = 0;        ///< m2: of the fault, of the parts sliding and open at this time
  double slip = 0, opening = 0;                  ///< largest so far, and now (m)
  Vec3 where;                                    ///< place of the largest slip
};
/// Where the CO2, or the gas of simulate.gas, is at one output time. Masses in kg.
struct Plume {
  std::string sides;
  double time = 0;                               ///< s
  double injected = 0, free = 0, trapped = 0, outflow = 0, produced = 0;
  double area = 0;                               ///< m2 of the map under which some cell holds more than the outline saturation
  double reach = 0, top = kNaN;                  ///< m: farthest from an injection well; shallowest depth
  std::vector<std::pair<std::string, double>> in_unit, through_fault;  ///< kg; through a fault: from footwall to hanging wall
  // with simulate.gas; free and trapped are then without what is dissolved, and in_unit with it
  double dissolved = 0;                          ///< in the brine
  struct Part { std::string gas; double injected = 0, free = 0, trapped = 0, dissolved = 0, outflow = 0, produced = 0; };
  std::vector<Part> parts;                       ///< every gas of a mixture
};
/// Rock of one unit that yields, compacts or creeps, at one output time (0: before injection).
struct Yielded {
  std::string sides, unit;
  double time = 0;                               ///< s
  double volume = 0;                             ///< m3 at its strength now
  double strain = 0;                             ///< largest plastic (or creep) shear strain so far
  double compaction = 0;                         ///< largest plastic loss of volume so far (share)
  Vec3 where;
};
/// Change of temperature at one output time; with simulate.temperature.
struct Warmed {
  std::string sides;
  double time = 0;                               ///< s
  double coldest = 0, warmest = 0;               ///< change of any node (K)
  double volume = 0;                             ///< m3 whose mean changed by more than 1 K
};
struct SimulateResult {
  bool converged = false;
  std::string report;                            ///< simulate_report.txt
  CheckReport checks;                            ///< C46 to C56
  std::vector<FaultPressure> faults;
  std::vector<FaultStress> stresses;             ///< with mechanics only
  std::vector<Plume> plume;                      ///< with simulate.co2 only
  std::vector<Warmed> warmed;                    ///< with simulate.temperature only
  std::vector<Yielded> yielded;                  ///< with plastic rock only
  std::vector<FaultSlip> slips;                  ///< with frictional faults only
  struct Uplift { std::string sides; double time = 0, highest = 0; };  ///< s, m: of the top of the mesh; with mechanics only
  std::vector<Uplift> uplift;
};
/// The numbers by which the members of an ensemble are compared, for each kind of side: name with unit, value. For every fault the highest
/// pressure rise, the smallest margin and, where it can slide, the sliding area and the slip; the uplift; where the gas is at the end.
std::vector<std::pair<std::string, double>> key_numbers(const SimulateResult& r);
/// Run the description's `simulate` block into a new or empty folder: with open and with closed sides.
SimulateResult run_simulate(const desc::Description& d, const std::filesystem::path& out, const SimulateOptions& o = {});

}  // namespace stratonix
