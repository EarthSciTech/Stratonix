---
title: Stratonix developer guide
doc_id: STX-DG
version: 5.1
date: 2026-11-28
---

# Stratonix developer guide

# 1. Architecture

Stratonix is one C++20 library (`libstratonix`, namespace `stratonix`) split into CMake targets by
layer, a command-line program and a C API. A layer may link only layers below it;
`cmake/LayerCheck.cmake` fails the configure step otherwise, and the `layer_check` test repeats the
check.

| Level | Target | Holds |
|---|---|---|
| 0 | `stratonix_core` | geometry, grids, meshes, units, CRS record, wells, root finders, threads, SHA-256, logging, number formatting |
| 1 | `stratonix_desc` | YAML/JSON reader, embedded JSON Schema and validator, typed description, semantic rules, migration |
| 1 | `stratonix_registry` | plugin registry (kinds, entries, factories) and the plugin C ABI header |
| 2 | `stratonix_model` | the `Model` interface, the flat-layers reference model, the interface conformance suite |
| 3 | `stratonix_engines` | structure builder, structure field (series, salt, compaction), fault network and kinematics (curved faults, trishear, fault-parallel flow), event timeline and states (`history.hpp`), parametric model, implicit model (dense and partition-of-unity solvers, series, isochore horizons), hybrid conditioning (`conditioning.hpp`), wells |
| 4 | `stratonix_repr` | grids with gaps, per-block grids, fault surfaces and sticks, cut-offs, throws, well tops, sections, voxels, closure, contours, thickness and termination lines, flexural unfolding, fault rock and curvature (`faultrock.hpp`), corner-point and tetrahedral grids, properties, transmissibility and upscaling (`grid.hpp`) |
| 5 | `stratonix_checks` | checks C1-C25, balance rows, fault-rock, stress and grid inputs from a description (`make_grid_products`), run manifest |
| 5 | `stratonix_io` | file formats, exporters (GRDECL, grid VTK, RESQML through FESAPI when built with it), importers |
| 5 | `stratonix_figures` | display list, SVG, Cairo raster, PNG/TIFF encoders, PPTX, software 3D renderer, the figure set |
| 6 | `stratonix_package` | build pipeline, exports, figures, benchmarks, delivery package, ensembles (`uncertainty.hpp`) |
| 7 | `stratonix_capi`, `stratonix_c`, `stratonix` | C API (static and shared), command line |

Choices that keep later stages open (specification section 2): everything reads a model only
through the `Model` interface; the fault network is its own object; every parameter is a typed
`Param` with value, unit, evidence and source; representations are derived, never stored as the
model; plugins are registered by kind; figures are drawn on an abstract display list; the C API
uses opaque handles and status codes.

# 2. The model interface and its test suite

`include/stratonix/model/model.hpp`. A model answers, for any batch of points, the unit, the fault
block (bit f set = hanging wall of fault f) and one scalar per horizon (positive above the
horizon, in metres of elevation along the vertical in the model's frame); `scalar_in_block`
evaluates a horizon as if the point were in a given block; `evaluate_fault` gives signed distance,
extent coordinate and displacement for a fault; `restore` maps present-day points to restored
ones. Models are immutable after building and every call is `const` and thread-safe.

`model_suite.hpp` runs nine conformance checks on any model (S1 consistent info, S2 field sizes,
S3 unit from scalars, S4 no crossing, S5 per-block scalars, S6 block bits against fault distance,
S7 thread and batch invariance, S8 fixed block unmoved, S9 scalar monotone down a vertical).
`stratonix suite <description>` runs it on a description's model; every new engine must pass it.

**Capabilities (2026.2).** Layers above the engines must not include engine headers to reach
engine-specific queries. A model offers them through `capability(name)`, returning a pointer to an
interface declared in the model layer, or null:

| Name | Interface | Offered by | Used by |
|---|---|---|---|
| `structure` | `Structure` (engines) | parametric | checks C12-C17, exporters (porosity), history |
| `faults` | `FaultNetwork` (engines) | parametric | checks C11, C12 |
| `stratigraphy` | `StratigraphyQuery` (model) | parametric | termination lines, isopachs (repr) |
| `column` | `ColumnQuery` (model) | parametric | fault rock: restored stratigraphic positions (repr) |
| `data_misfit` | (engines) | implicit, conditioned | reports, C21 |
| `conditioning` | `ConditioningResult` (engines) | conditioned parametric | reports, C22 |
| `posterior` | `PosteriorResult` (engines) | conditioned parametric, `method: bayesian` | posterior tables and figures, C28 |
| `porosity` | `PorosityQuery` (model) | parametric with compaction | grid porosity (repr) |

A new engine that cannot answer a capability returns null; the callers then report the dependent
attribute as missing, never a default.

**Restoration-based evaluation.** Every mechanism added in v2 (curved faults, shear and
fault-parallel-flow hanging walls, trishear, series relations, salt, compaction) has an exact
inverse. Evaluation restores a point through the fault network (`FaultNetwork::restore`). It then
evaluates the stratigraphy in the restored frame (`Structure::z_all`). New mechanisms must keep
both directions consistent; `test_engines`, the model suite (S8, S9) and the analytical tests
check it.

# 3. Build and dependencies

- C++20, CMake 3.24 or later, Ninja or Visual Studio 2022. Presets: `linux-gcc-release`,
  `linux-gcc-debug`, `linux-clang-release`, `linux-asan` (address and undefined-behaviour
  sanitisers), `windows-msvc-release`, `windows-msvc-debug`.
- Dependencies: libyaml (MIT), zlib (zlib licence), Cairo (LGPL 2.1, dynamically linked; optional:
  without it only SVG figures are written). FESAPI (Apache 2.0, optional, `STRATONIX_WITH_FESAPI`
  and `FESAPI_ROOT`) for the RESQML exporter; the CI job `resqml` builds it from source with HDF5,
  Minizip and Boost, and reads the result back with resqpy. On Windows they come from vcpkg (`vcpkg.json`); the
  vcpkg baseline must be pinned on the first networked build (`vcpkg x-update-baseline
  --add-initial-baseline`). No GPL code. See `THIRD_PARTY.md`.
- Tests: `ctest` runs the unit tests (own minimal harness, `tests/stx_test.hpp`), the model suite,
  parity tests of optimised kernels, round trips of every exporter and importer, golden SHA-256
  of the synthetic Petrel set and package (so any platform writing different bytes fails), the
  C API test and example, command-line tests, and independent Python checks of figure and export
  files (skipped when NumPy, Pillow, tifffile or python-pptx are missing).
- Continuous integration: `.github/workflows/ci.yml` builds and tests Linux (GCC, Clang, sanitisers)
  and Windows (MSVC, release and debug), packages the portable zips, the Windows installer and the
  Linux archive, smoke-tests the Windows zip on a stripped PATH, and on a version tag publishes a
  release with `SHA256SUMS.txt`.
- API reference: `doxygen docs/Doxyfile` where Doxygen is installed; otherwise
  `python3 tools/gen_api_reference.py` writes `docs/api_reference.md` from the same header comments.

# 4. Extending Stratonix

Every extension is a plugin: derive from the kind's interface in the layer that owns it, register
it with `STRATONIX_REGISTER(id, kind, name, version, description, factory)` in its `.cpp`, and add
`STRATONIX_PLUGIN_ANCHOR(id);` to that layer's registration function so the linker keeps it.
`stratonix plugins` must then list it. The registry is filled once by `register_all_plugins()`.

## 4.1 A structure builder

Derive from `StructureBuilder` (`engines/builder.hpp`): `accepts(description)` says whether it can
build the description; `build(description, inputs, log)` returns a `ModelPtr`. Register with kind
`StructureBuilder`. The model it returns must pass the model suite (add a test that runs
`run_model_suite` on it) and the checks C1-C9 that apply. `build_model` picks the first builder that
accepts a description, or the one named with `--builder`.

The implicit builder (`engines/implicit.cpp`, plugin `implicit-rbf`) is an example of a builder
that reuses the parametric engine: it interpolates a scalar field from data, turns it into
horizon surfaces in the restored frame, and hands them to `ParametricModel` with the fault network;
`ImplicitModel` adds provenance and the capability `data_misfit`.

## 4.2 A kinematics model or hanging-wall field

Derive from `Kinematics` (`engines/faults.hpp`): `slip_vector(down_dip, dip)` returns the slip
direction scaled so its vertical component is -1 (the throw then moves material by `throw` metres
vertically). Derive from `HangingWallField` for a new decay of displacement with distance:
`scale(sigma, next, influence)` in [0, 1]. Register with kinds `Kinematics` or `HangingWall`; the
description's `slip_mode` and `hanging_wall.type` select them by name. Add a test in
`test_engines.cpp` with a case that has an analytical answer, and run the synthetic example's
checks (C3, C4) with it.

### Layer-rigid restoration (1.2)

With `layer_rigid` hanging walls the displacement of material depends on its stratigraphic level
s (horizon index, fractional inside a unit, from the unfaulted structure), not on its position.
`FaultNetwork::solve_layer` finds the one unknown s of a present point by bracketing: s must equal
the level of the point restored through every fault with each fault's throw read at level s. Each
fault keeps a table of where every level meets its plane in its own frame (exact at the horizons,
sampled every 10 m down dip between them), resolved oldest first. With vertical slips the column
does not move, so its horizons are read once per point. The build refuses a fault whose throw
changes faster than the layers thicken at the fault (layers would overlap).

### Section sheets (1.2)

`figures/sheet.cpp` draws a sheet from `SheetSpec` (built from the description by the pipeline).
Per column of the section it finds the fault crossings, splits the column into block intervals and
finds each horizon by root finding in that block, so offsets are sharp; unit fills are polygons
per block and unit, horizon lines are clipped to their block. Key numbers are computed from the
same geometry and the model interface (well intersections, restoration, fault evaluation); the
unfaulted levels come from the engine through a callback. Since 1.3 every key number carries a
basis and an `on_sheet` flag; the pipeline writes all of them to the summary table
(`quantity,value,basis`) and the sheet draws the flagged ones right-aligned in the bottom-right
corner. A new key-number kind is a branch in `section_sheet` (value, text and basis placeholders),
a name in the description rules (`description.cpp`, rule O1) and the schema enum, a default
rounding in `pipeline.cpp`, and a check in `test_sheet.cpp` against an independent calculation.

### Events and states (2026.2)

`engines/history.hpp`. `event_ages(d)` lists the ages of a description's events, oldest first.
`state_description(d, full, t)` cuts a description at age t:

- it removes the later horizons, units, series, compaction laws and events;
- it scales the events under way;
- it fixes the reference depths from the full model.

`build_state` builds the result with the normal builder, so a state is a full model. A new
mechanism that can be timed needs three things:

- an event type (schema enum, `EventDesc`, rule F26);
- a branch in `state_description` that scales it;
- a test in `test_v2_history` that restates an untimed example as events and compares the
  horizons.

### Fault rock and stress (2026.2)

`repr/faultrock.hpp` takes plain inputs (`FaultRockInput`, `StressInput`), never description
types. `fault_rock_input` and `stress_input` (checks layer) convert a description; checks,
figures and exports all use them, so they see the same values. Every attribute is NaN with a
reason in `missing` when an input is absent. A new attribute is:

- a field in `FaultRockPoint`;
- its computation in `fault_rock_at`;
- a figure call in `standard_figures`;
- a column in the CSV exporter and a VTK array;
- a summary row in `fault_rock_rows`;
- an analytical case in `test_v2_faultrock`.

The slip condition itself is in `engines/stability.hpp` (geomechanics step 1, STX-TN-19): plain
values in SI units, compression positive, stresses as xx, yy, zz, xy, xz, yz. `critical_pressure`
gives the exact pressure change to slip and to opening for a total stress that changes in proportion
to the pressure. `fault_rock_at` and the fracture sets of the earth model both call it, so there is
one formula in the code. The representation layer links the engines for these plain-value functions
only; anything about a model still goes through the `Model` interface and its capabilities.

### Geomechanics (STX-TN-19, in progress)

Section 13 of the note gives the order of work, parts GM-0 to GM-9. The tests with known answers were
written first (`test_v5_gm`, `test_v5_gm_mesh`), one `ctest` entry each (`gm_...`). A test whose part
is not built yet passes only when it stops with "not implemented until part GM-n"; the part that
builds the feature removes that condition in `tests/StageTests.cmake`.

Unstructured meshes (part GM-2) are plain values, without a model:

- `core/volume_mesh.hpp`: the mesh (`VolumeMesh`), faces, integration points, volumes and quality.
  Cells have positive volume; a prism carries one triangle, then the other. This is also the order VTK
  computes with, although its documentation describes wedges the other way round.
- `io/volume_mesh.hpp`: `read_volume_mesh` gives the file as it is, with tags; `link_mesh` turns tags
  into units and faults, converts length and axes, turns cells of negative volume, leaves out unused
  nodes, and refuses every tag that is not linked. `write_msh` and `write_vtu` tag units from 1 and
  the walls of fault f (from 0) 100 + 10 f (footwall) and 101 + 10 f (hanging wall).
- `repr/mesher.hpp`: `open_walls` splits the nodes of shared fault surfaces, one copy per group of
  cells that can be reached around the node without crossing a fault, so a node on the line where two
  faults cross gets four copies and a node on a fault tip stays single. `overlap_polygons` cuts the
  faces of the two walls against each other in fault coordinates.

`generate_mesh` (part GM-3) makes layered prisms, in `repr/mesher_layered.cpp`:

1. The fault traces at a reference depth become lines of a map triangulation (`core/triangulate.hpp`),
   finer along faults and wells and graded where two traces meet at a sharp angle.
2. Pillars carry the corners up and down in steps of 25 m. Corners on a trace stay on their fault,
   corners on a side slide along it, well corners stay in place, the others follow smoothly.
3. Around a corner on a fault, every group of triangles between faults gets a copy of it. The horizons
   are found on each copy as seen from its own block.
4. Outside the tip line the copies are one node again. Parts of a layer thinner than 0.01 m close, so
   prisms become pyramids or tetrahedra.
5. A curved fault that flattens is followed by pillars down to its last cut-off (plus half a layer);
   from there on it is a boundary between layers.

On a fault itself, rounding decides on which side a point lies, and with it whether a fault that ends
there acts. Always look at horizons from a point just inside the block, as `scalars` does. Before a
mesh is returned, `generate_mesh` checks it (`clean_faults`, `volume_mesh_quality`) and refuses it with
the place when a cell crosses a fault or a unit boundary.

The second generator, `cut_tetrahedra` (part GM-4), is in `repr/mesher_tetrahedra.cpp`:

1. The block is filled with regular tetrahedra, made smaller near faults and wells by bisection. Where
   layers must be thin, the cells are regular in stretched coordinates.
2. Faults cut the cells one by one, the youngest first, because it offsets the older ones; a fault that
   ends on another comes after that one. The walls are opened after each cut, so an older fault is cut
   on each side on its own.
3. Then each horizon cuts every block. Corners close to a surface are moved onto it before cutting.
4. After every cut, `improve` works on cells with small angles: it swaps edges and faces, removes short
   edges, and moves corners along the surfaces they lie on. `repair` puts corners that ended up just
   beyond a curved horizon onto it.

A corner carries the set of surfaces it lies on (`Surfaces`), and may only move within them; a well is
two such planes. Values of a surface are always read from just inside the rock and carried back to the
corner (`fault_value`). A corner must stay in its own fault block (`project`), because an older fault
lies elsewhere beyond a younger one. The edge of an open fault is shared by both walls and stays where
it is. Set the environment variable `STRATONIX_MESH_TRACE` to see the cells and the smallest angle after each
step.

Three cases need more than planes that cross:

- **Sharp bends** (faults with a profile, `thrust_duplex`). A straight edge cannot follow a fault across a
  bend, and corners made on it would lie off the fault. `find_guides` finds the bends in a section
  across the fault; each gives an upright plane (`Guide`). Close to the bend that plane cuts the cells
  before the fault does, and `crease` gives every remaining edge of the fault a corner in the bend.
  Swaps and moves may not make an edge that passes over a bend again (`across_bends`). `settle` puts
  corners that stayed on a straight edge back onto their fault, step by step.
- **Faults that share a surface**, such as the floor of a duplex. A corner carries both faults; the wall
  is given to the younger one. Where a fault comes out of an older cut in its bend, that cut gets its
  corners first (`crease` with `there`).
- **Many faults that cross** (`polygonal_faults`). Where two faults meet, the older one jumps across the
  younger one, so `project` first works from 1 m inside the rock and comes closer as it converges. A
  thin cell beside a curved fault can have its middle beyond that fault: `middle`, `upper` and
  `FaultViews` read the side from the corners instead.

Where a curved fault ends on another one, its two walls follow the curve with corners of their own, and
straight edges between them would leave gaps. `overlap_polygons` therefore lets the outer edge of a
face run through the corners of both walls on that curve. It needs the model for that; pass it when you
have it. The limit for what stays uncovered (1e-6 of a face) is the same as for flat faults.

Mesh generators are plug-ins of kind `Mesher` (`repr/mesher.hpp`). `generate_mesh` checks the result of
every one of them. When cut tetrahedra are refused, it tries again with cells at the faults of 93, 86 and
80 % of the size asked for, which places the cells anew; `MeshResult::reason` then says so.

Pressure (part GM-5):

- `core/sparse.hpp`: compressed-row matrices, conjugate gradients and BiCGStab, a diagonal preconditioner
  as reference, and smoothed-aggregation multigrid. All loops run over fixed chunks, and dot products
  are summed per chunk and then in order, so the bytes do not depend on the number of threads. Cells
  far wider than thick need `MultigridOptions::ties`: the matrix entries do not show in which
  direction nodes are strongly tied.
- `core/detmath.hpp`: `det_exp` and `det_log`, from + - x / only. Use them in every result.
- `engines/walls.hpp`: integration points on the overlap polygons. `facing_nodes` gives the jump across a
  fault for flow, `wall_jumps` the plain average.
- `engines/flow.hpp`: `run` solves for the pressure change with linear elements, storage on the diagonal and
  backward Euler. Only the diagonal changes between steps, so the preconditioner is kept while it
  works. Vertical flow is integrated at the corners of prisms, which avoids false undershoots in flat
  cells. Where a pressure still leaves the range of its neighbours, `run` takes the positive
  couplings of that node out and solves the step again (`Result::limited` counts these steps).
- `package/simulate.hpp`: `run_simulate` joins the parts and writes the reports. Its checks (C46 to
  C56) are not `Check` plug-ins, because they need the run.

Mechanics (parts GM-6 and GM-7):

- `engines/fem.hpp`: cells ready for integration, with the change of volume averaged over the cell (B-bar), and
  nodal forces of stresses, faces and fault walls. Inside, tension is positive; `flip_sign` is the only
  place where that changes.
- `engines/geomech.hpp`: `solve` gives displacement, strain, stress and the forces of the supports. On a
  fault, the movement of wall 1 against wall 0 takes the place of the movement of the wall 0 node. Its
  spring then sits on the diagonal, however stiff it is. Springs between the nodes of both walls, the first
  version, needed hundreds of iterations. Where faults cross, a node has several jumps: the first takes the
  node's place, the others that of a node they face. With a `State`, the matrix and its multigrid are kept
  while only loads change.
- Frictional faults (`FaultPoint::bonded = false`): Newton steps on which nodes stick, slide or are open, with the
  exact tangent. A sliding node makes the matrix unsymmetric, because its shear follows from its normal
  stress. The preconditioner (`Sliding`) first adds friction times the normal row to the row along the fault, which
  takes that dependence out; the symmetric multigrid then serves for BiCGStab. While nodes still change state, a
  rough step is enough. `State` carries slip, dilation and lost strength from one load step to the next.
  `Input::fault_nodes` gives strength and pressures by fault node; `Input::fault` still gives the stiffnesses.
- The multigrid gets the six rigid movements and ties of stiffness over squared distance. Thin columns of
  cells make groups of three nodes with six unknowns each, so the next level would hardly be smaller;
  `MultigridOptions::shrink` joins such groups.
- Within the multigrid, matrices of several unknowns per node are kept in blocks with short numbers (`Blocks`). It is
  the memory that limits the speed, and rounding does no harm in a preconditioner.
- Two-way coupling (part GM-8): `flow::Input::exchange` asks the rock, within every time step, for the volume its
  pores opened. The fixed-stress sequence is speeded up by combining its last solutions (Anderson 1965). Volume left
  over at the end of a step goes into the next one, so the balance does not drift. `coupled_step` is the single step
  the tests use; with `monolithic` it solves the pressure system with the rock eliminated.
- Plastic rock (part GM-9): `mohr_coulomb_step` returns the stress to the strength in principal axes, and handles edges and
  tips by the set of planes that act; the tangent follows from the same set. `Input::plastic` holds the strength by cell
  and the stress before the change, because strength depends on the whole stress, not on its change. `State` carries
  stress and plastic strain at the integration points.
- More rock laws (part GM-9) are in `engines/rocklaw.hpp`, each as one step from stress and strain to stress, with its tangent:
  `softening_step`, `cam_clay_step`, `creep_step`; `layered_stiffness` replaces the elastic matrix. `solve` treats the
  first three alike (`Yielding`). A new law needs its step, a vector in `Plasticity`, and what it must remember in `State`.
- CO2 and brine (part GM-9) are in `engines/twophase.cpp`, `run_two_phase`. Every node has a control volume; `flow::links` gives the
  conductances between nodes, by rock. A node at the boundary of two rocks has one capillary pressure and a saturation for each
  rock. The unknowns are the brine pressure and the saturation in the rock with the lowest entry pressure. Newton steps are
  solved by BiCGStab with `PressureFirst`: multigrid for the pressure, then incomplete factors for both. What is left without balance
  in a step goes into the next one. Conductances are taken at the corners of the cells and along and across the layers, so that nearly
  all are positive; negative ones push CO2 the wrong way and are left out near CO2. A test for changes here: CO2 at rest must
  stay at rest (S21).
- Properties of gases and brine (STX-TN-20) are in `engines/fluidprops.hpp`: plain functions of composition, pressure, temperature
  and salinity, without state. A new gas needs its row in the arrays of `fluidprops.cpp` (GERG-2008, viscosity, Henry constant,
  volume in brine, water trace) and a test against measurements in `test_v6_fluids`.
- With a `GasMix` the same solver takes gases by composition. `GasAtNodes` gives the properties, linear between pressures 0.1 MPa
  apart. A step alternates between `solve_step` (pressure and total gas, in moles) and `spread` (mole fractions, by `Factors`)
  until they agree. `holds`, what a node has of every gas, is booked from the flow, never taken from the state.
- Restart (STX-TN-20 section 10): `core/archive.hpp` keeps values with one function `keep(archive, value)` for writing and reading. In
  `flow::run` and `run_two_phase` the lambda `keep_state` lists everything the next step depends on. A new variable that lives from step to step
  must join that list, and what only saves time (preconditioners, start values) must be dropped at every output time (`forget`).
  Tests S19 and S26 to S28 compare every byte of a run that goes on with one without a stop.
- `key_numbers(SimulateResult)` in `package/simulate.cpp` gives what an ensemble compares between members.
- Heat (part GM-9): `flow::HeatCarrier`, for one and for two fluids. `flow::Heat`. After every pressure step the change of temperature is solved with that step's flow,
  upwind and implicit. The rock takes it through `expansion` and `temperature_change`.
- `engines/stressstate.hpp`: `balance` and `gravity_and_strain`. The stress field is taken at the integration
  points, not once per cell: a stress that grows evenly with depth is then in balance on any mesh. The
  result is the field plus one correction per cell, and the traction at every fault node. `move_sides_outward` adds rings of cells behind the
  outer sides.

The compilers are told not to fuse multiplications and additions (`cmake/StratonixOptions.cmake`).

The small files in `tests/data/geomechanics` were written by Gmsh, VTK and meshio (`gmsh_*`, `vtk_*`,
`meshio.vtu`), and the two large ones by the note's reference script.

Two simulators check `simulate`; both are test tools only, never linked or shipped (STX-TN-20 section 9). OPM Flow runs in every
continuous integration (`tests/tools/flow_crosscheck.py`). GEOS has no program to download: the workflow `geos` builds it, runs the
problems of `tests/geos/geos_cases.py` and prints its results as tables. They are kept in `tests/data/geos`, where `test_v6_geos`
and `flow_crosscheck.py --cases geos` read them. After a change of the problems, take the new tables from the log of that workflow.

### Grids and properties (2026.3)

`repr/grid.hpp` takes plain inputs (`GridOptions`, `PropertyInputs`, `FaultRockInput`).
`make_grid_products` (checks layer) builds the grid through the `corner_point` extractor plugin,
the properties, the transmissibility and the tetrahedral grid once per run; checks C23-C25,
`grid/cells.csv`, the grid figures and the grid exporters share them (`CheckContext::grid_products`).
A new property is:

- a branch of `grid_properties` (or a transform), with unit, evidence class and source, and a
  missing count with the reason;
- a column in `grid/cells.csv` and a keyword in GRDECL (automatic for properties in the set);
- an analytical case in `test_v3_grids`.

Other grid extractors (kind `Extractor`, interfaces `CornerPointExtractor`,
`TetrahedralExtractor`) and upscalers (kind `Upscaler`, `UpscalerPlugin`) register like any plugin.

### Ensembles (2026.3)

`package/uncertainty.hpp`. An ensemble edits the description document by path
(`unc::set_parameter`, scenario `set`/`remove`), validates it again and builds it through the
usual pipeline. Members run in parallel; results are written in member order. Rules for code
touched by ensembles:

- random numbers only from `unc::Rng` streams seeded by `member_seed(seed, member)`;
- no use of `std::` distributions (their output differs between standard libraries);
- outputs written in member order, numbers through `fmt_fixed`/`fmt_shortest`;
- `test_v3_uncertainty` U9 compares files from 1 and 4 threads.

### Real data (2026.4)

Readers live in the io layer and read files as delivered: `io/welldata.hpp` (LAS 2.0/3.0, DLIS),
`io/seismic.hpp` (SEG-Y, picks, sticks), `io/maps.hpp` (shapefile, GeoJSON, GeoPackage, GeoTIFF,
ESRI ASCII), `io/velocity.hpp` (the description's velocity model). Every reader returns its
values with a `report` of what it met (nulls, units, encodings, lines not read); a reader never
assumes a value the file does not state. Inputs go through `io::read_input`, which an ensemble
caches (key: format, path, size, modification time). The engines (`engines/surveys.hpp`,
`engines/ages.hpp`, `engines/timedepth.hpp`) take plain values. New readers are cross-checked in
CI against an independent reader used as a test tool only (lasio, dlisio, segyio, GeostatsPy).

### Geostatistics (2026.4)

`engines/geostat.hpp` works on points in geological-time coordinates; `package/geostat_props.cpp`
maps a unit's cells to (u, v, w) and back. Rules for code that produces simulated values:

- the stream is SplitMix64 with Marsaglia's polar method; `exp` and `log` that enter simulated
  values are the deterministic versions in `geostat.cpp` (IEEE + - * / and sqrt only);
- neighbours are sorted by (scaled distance, node index); no unordered container is iterated;
- `test_v4_scale` S7 compares a realisation's checksum with the value from the Linux build, so CI
  on Windows is the cross-platform test.

### One-dimensional mechanical earth model (2026.5)

The MEM (STX-TN-18) is in two layers, like the well data of 4C:

- `engines/mem.hpp` (layer 3): plain-value functions in SI units - overburden, Eaton, Bowers,
  Gardner, dynamic moduli, the strength correlations, the poroelastic stresses, the strain fit,
  and the borehole wall (`borehole_stresses`, `wall_principal`, `failed_width`,
  `collapse_pressure`, `breakdown_pressure`). Test each new method against its published formula or
  a closed form in `test_v5_mem`.
- `package/mem.hpp` (layer 6): `mem_build(d, m)` reads the logs with the 4C readers, runs the
  methods per sample, fits the strains, fills `CheckContext::MemResults` (C41 to C43), the panels
  and the files, and returns the stress profile.

The link to the 3D stress field runs through the description: `run_build` stores the profile in
`d.stress.mem_profile` (`desc::MemProfileData`, plain vectors) right after the model is built, and
`stress_input(d)` turns it into `repr::StressInput` (`prof_*` arrays, or gradients). Every
consumer of the stress field (figures, exports, key numbers, checks) therefore sees the MEM
without knowing about it. A new pore-pressure or strength method adds its name to the schema's
enum, its parameters to `MemDesc` and the parser, its rule to F51, its formula to
`engines/mem.cpp` and its line to the report.

A shear criterion is a case of `mem::shear_index`, which returns a value in stress units
(positive: failure) so that criteria and the weak-plane slip index (`plane_slip_index`) can be
combined by their maximum and interpolated in `failed_width`. Several wells (`mem.wells`) run
`mem_well` once per well to collect the strain points, fit once, then again with the joint
strains; the first well's `MemBuild` carries the others in `more`. The ensemble's `run_member`
calls `mem_build` after `build_only`, as `run_build` does, and keeps the first well's window for
the percentiles; key numbers whose names start with "MEM " go to the summary table and the
ensemble but not to the figures' key box.

### Python (2026.4)

`python/stratonix/__init__.py` binds the C API with `ctypes`; a function added to the C API gets
its `argtypes`/`restype` there and a test in `python/tests`. The bindings never call the C++
library directly, so the C API's stability is theirs.

## 4.3 An importer

Derive from `io::Importer`: `data_kind()` ("grid", "points", "lines", "meshes", "tops") and
`read(path)` returning `io::ImportedData` with coordinates as in the file and `z_is` set. Register
with kind `Importer`. Add a round trip against the matching exporter in `test_interop.cpp`.

## 4.4 An exporter

Derive from `io::Exporter`: `id()`, `petrel()`, and `write(context, folder)` returning the files
written, each with format, Petrel import option and a one-line description (they go into the
export README). Take every representation from the `ExportContext` (it caches grids, fault
surfaces, cut-offs and tops). Rules: z as elevation unless the format says otherwise; `'\n'` line
endings; numbers through `fmt_fixed` (locale independent); names through `petrel_name`. Add a
writer and a reader, a round trip against the model, and an entry in the independent Python check
(`tests/tools/check_petrel_set.py` or `check_neutral_set.py`). If the exporter is part of the
Petrel set, add it to `petrel_set_ids()` and refresh `tests/data/petrel_synthetic_sha256.txt`
deliberately (the test writes the new list to the test folder).

RESQML exports are read back with resqpy in CI. They can also be validated against the Energistics
RESQML 2.0.1 schemas, which are licensed and never committed or hosted: whoever holds the schema
package packs it into the repository secrets `STX_RESQML_XSD_1` to `_8` with
`tools/resqml_xsd_secrets.py pack <package>` (documentation removed, one tar.xz archive, base64
parts of at most 48 000 characters, a header with the part count and the archive checksum); the
`resqml` job rebuilds the folder with `unpack` and refuses parts that do not rebuild the packed
archive. The schemas are not supplied at present (I-034). `tests/tools/check_resqml_xsd_secrets.py`
tests the packing on a made-up package.

## 4.5 An optimised kernel

Keep the reference implementation; add the optimised one behind the same function, selected by
`optimised_kernels()`. Parallelise only through `parallel_for` (fixed chunks, results independent
of the thread count). Add a parity test in `test_parity.cpp` on the synthetic models and randomised
points, including points on fault planes, at tips and outside the domain, with a stated
tolerance, and a benchmark row in `bench.cpp`. See `docs/performance_and_threading.md`.

Shared representations (2026.4.1). A build's checks, figures and exports share one
`repr::FaultedSurfaceCache`: faulted horizon surfaces, fault surfaces and cut-off lines, each
computed once for its exact arguments (`CheckContext::surfaces()`, `FigureContext::surfaces`,
`ExportContext::share_surfaces`). Take fault surfaces and cut-offs from it rather than calling
`repr::fault_surface` again. Where only the distance to a fault (or its extent coordinate) is
needed, call `Model::evaluate_fault_geometry`: it gives the same values as `evaluate_fault`
without the displacement, which needs a restoration. Keep per-cell data compact: grids are sized
in bytes per cell (about 150 with GRDECL); write large tables as they are made (as GRDECL and
`grid/cells.csv` are) and build optional products on demand (the tetrahedral grid). Check a change
with `STRATONIX_TIMING=1`, which prints the time and memory after each check and grid step.

## 4.6 A check

Derive from `Check` (`checks/checks.hpp`), return one `CheckResult` per subject with value,
tolerance (and where it came from) and pass/fail; register with kind `Check`. Checks report; they
never change the model. A check that only applies to some descriptions (for example C17 to models with events,
C19 to models with `fault_rock`) returns no results otherwise, so the checks report and the golden
hashes of older descriptions do not change. Set `warn_only` for a check that reports a risk rather
than an error (C10, C18).

# 5. Conventions

- No site, field or project names in code, examples or documentation.
- Every number in a description has a unit, evidence class and source; defaults that Stratonix
  supplies are labelled "Stratonix default" wherever they are reported.
- Output folders must be new or empty; nothing overwrites an issued output.
- Timestamps appear only in manifests.
