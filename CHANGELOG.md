# Changelog

All notable changes to Stratonix. Versions are year-first: 2026.4 is version 4, and a third number
marks a maintenance release of it (2026.4.1). The description schema has its own version
(`stratonix_schema`).

## [Unreleased]

### Added

- Geomechanics opened (STX-TN-19, part GM-0): the specification of fault stability with a stress path,
  unstructured meshes with clean faults, a finite-element pressure solver, 3D mechanics, frictional
  faults and coupled physics. Description keys `stress.faults`, `stress.pressure_change` and
  `simulate` (rules F53 to F58), units `h`, `d`, `yr`, `kg/s`, `Mt/yr`, `m3/s`, `m3/d`, `1/Pa`,
  `1/bar`, `1/K` and `GPa/m`, the interfaces, and 42 tests with known answers, each expected to stop
  with "not implemented until part GM-n" until that part is built.
- Fault stability with a stress path (part GM-1): the exact pressure change at which every point of a
  fault slips or opens when the horizontal total stresses follow the pressure (`stress.pressure_change`),
  for injection and depletion, the margin left after a given change, and friction and cohesion per
  fault (`stress.faults`). New columns, VTK arrays, figures (`fault-dp-path`, `fault-margin`), summary
  rows and key numbers for sweeps; check C45; example `fault_stability_injection`.
- Unstructured meshes (part GM-2): a mesh type for tetrahedra, pyramids, prisms and hexahedra with both
  walls of every fault; reading and writing Gmsh `.msh` (2.2 and 4.1, ASCII) and `.vtu` (reading also
  binary, appended and zlib-compressed files); opening of a fault given as one shared surface, also
  where faults cross; overlap polygons between the two walls; quality measures. Not used by any
  command yet.
- Layered prism meshes made from a model (part GM-3): faults without steps, also curved ones, splays,
  relays and faults that end inside the block; each block with its own layers; units that pinch out;
  cells that grow away from faults and wells; rock added around and below the model; optionally
  tetrahedra only. Models with faults that cross, or that pillars cannot follow, are refused with the
  place. Every mesh is checked before it is returned. Not used by any command yet.
- Cut tetrahedra (part GM-4) for faults that cross, that flatten or that pillars cannot follow: the
  youngest fault cuts first, older faults are cut on each side of it, and each horizon in every fault
  block; poor cells are improved afterwards. `mesher: auto` takes layered prisms where they fit and
  cut tetrahedra otherwise, and says why. Both are plug-ins of the new kind `Mesher`. Overlap polygons
  also serve faults that a younger fault has divided into shifted pieces.
- Cut tetrahedra also mesh faults that share a floor and a roof and bend sharply (`thrust_duplex`),
  splays that end on one line of their main fault (`negative_flower`), and networks of many faults
  that cross and shift each other (`polygonal_faults`). Where the cells happen to lie badly, the mesher
  tries slightly smaller cells at the faults, up to 20 %, and says so.
- Injection pressure (part GM-5): the command `stratonix simulate` calculates pressure from wells with
  rate and pressure limits and a schedule, across faults with fault-rock permeability and thickness,
  with open and with closed sides, and gives the margin to fault slip along a simple stress path and
  with total stress held. Checks C46 to C51 and C55, tables, ParaView files, curves; C API 1.3
  (`stx_simulate_run`) and Python `simulate`; example `injection_near_fault`. The linear solver is
  Stratonix's own multigrid; results have the same bytes for any number of threads.
- Movement and stress of the rock (part GM-6): with `mechanics: {coupling: one_way}`, `stratonix simulate`
  brings the stress block's stress into balance with the weight of the rock, or fits weight and a sideways
  strain to it, and calculates displacement, strain and stress from the pressure change, with bonded faults.
  Fault stability uses the stress of the rock on both walls. Checks C52 and C53, tables along wells and on
  faults, ParaView files. The last output time is repeated with the sides at twice the distance.
- Faults that slide (part GM-7): `model: friction` in `simulate.faults`, also where the cells on the two walls do
  not match, with cohesion, tensile strength, dilation, and friction that weakens with slip; slip, opening,
  stresses and margin per fault node; check C54. `model: weak_cells` stands for a fault by softer cells. New keys
  `friction_after` and `weakening_slip`.
- Two-way coupling (part GM-8): with `mechanics: {coupling: two_way}` the strain of the rock changes the pressure as
  well, solved in every time step until both agree, with bonded and with sliding faults. Check C56.
- Plastic rock and temperature (part GM-9, steps 5.2 and 5.3): units with `ucs` and `friction_angle` in
  `simulate.units` yield at their Mohr-Coulomb strength, with dilation and a tensile limit;
  `simulate.temperature` carries heat with the injected fluid and adds the stress of cooling. Units
  `MJ/m3/K`, `J/m3/K`, `K/km` and `K/m`.
- Four more rock laws for units in `simulate.units` (step 5.2): strength that falls with slip, rock that compacts
  (modified Cam-Clay), salt that creeps, and stiffness that differs along and across the layers. Units
  `1/yr` and `kJ/mol`.
- CO2 and brine as separate fluids (step 5.4): with `simulate.co2`, CO2 rises, spreads under a seal, enters rock and faults
  only above their entry pressure, and is partly trapped after injection; relative permeability and capillary
  pressure as Corey, Brooks-Corey or van Genuchten curves or as tables; CO2 that is there before injection;
  masses by unit and through faults, outline of the plume, saturation for ParaView. Works with mechanics,
  two-way coupling and temperature. Example `co2_near_fault`. Unit `kJ/kg/K`.
- Properties of CO2, methane, hydrogen, helium, their mixtures and brine with NaCl, and how much of every gas the brine
  holds (STX-TN-20): density, viscosity, heat capacity and enthalpy from 0 to 150 degC and up to 70 MPa. Command
  `stratonix fluid` prints them as a table or as CSV.
- Any of these gases in `stratonix simulate` (`simulate.gas`): single gases or mixtures, with another gas per well, that dissolve in
  the brine and diffuse through it; a balance for every gas; injection and production. Example `hydrogen_store`. Units
  `m2/s`, `kt/yr` and `t/d`.
- Restart: `stratonix simulate --restart <earlier output>` goes on from the last output time that was reached, after a stop or
  with later output times and rates, and gives the same bytes as a run without a stop.
- Simulations in ensembles: `stratonix ensemble --simulate` (or `uncertainty.simulate`) runs the `simulate` block of every member; pressure,
  margin and slip per fault, uplift and gas amounts join the statistics and sensitivities. Parameters of the block can be uncertain.
- `saturation_change` in `simulate.co2` and `simulate.gas` for smaller time steps.
- Cross-check of CO2 and hydrogen in brine, with and without a fault, against OPM Flow, which reads ECLIPSE decks
  (`tests/tools/flow_crosscheck.py`, run by continuous integration).
- Comparison with GEOS: properties of CO2, brine and a gas mixture, movement and stress around a reservoir, a fault patch that
  slides, and CO2 in brine for ten years (`tests/geos`, `test_v6_geos`, `flow_crosscheck.py --cases geos`).

### Fixed

- The balance of brine of the two-fluid solver did not count the brine that wells take out.
- With two-way coupling and temperature, the run with closed sides began with the last temperature of the run with open sides
  instead of that before injection.

### Changed

- The compilers no longer fuse multiplications and additions. Outputs keep their bytes.
- The fracture sets of the 1D mechanical earth model take their change to slip from the same exact
  formula instead of a scan. Outputs of descriptions without the new keys keep their bytes.

## [2026.5.2] - 2026-12-23 - Cut-off lines reach the tip line; scale bars

A maintenance release of version 5. It fixes cut-off lines and fault polygons near fault tips, and
adds one export and several figure options. Horizons, grids, properties and the 1D mechanical earth
model are unchanged.

### Migration notes

- Nothing to change in description files: `scale_bar`, `fit` and the new key-number kinds are
  optional. Figures of an unchanged description now carry scale bars, so their pixels differ from
  2026.5.1; models are the same. Fault polygons, cut-off lines and the diagonals of a few
  fault-surface triangles change with the cut-off fix below.

### Added

- Export `fault_horizon_lines` (asked for by id; not in the `petrel` set): `faults/fault_horizon_lines.csv`
  holds where each fault cuts each horizon, on the hanging-wall and the footwall side kept apart, as
  open polylines on the fault surface (one point per fault-surface lattice column), with depth
  positive down. These are the cut-off lines that the fault polygons are made of, for partners who
  build their own meshes.
- Section sheets: `fit: taller` on the main panel keeps its full width at the stated vertical
  exaggeration when the section is deep, making the page taller instead of narrowing the panel
  (default `narrower`, as before).
- Section sheets: key-number kinds `fault_strike` (right-hand rule, with the trend), `fault_position`
  (the fault's reference point, X and Y at its depth) and `fault_length` (length along strike and
  its ends), and `fault_geometry`, the three in one entry.
- Scale bars: segmented bars (lengths 1, 2, 2.5 or 5 x 10^k m) on both sheet panels (horizontal and
  vertical joined at 0; corner set by the new panel key `scale_bar`, or `none`), on section
  figures (horizontal and vertical, with the vertical exaggeration), on maps (replacing the plain
  bar) and on 3D views (true-scale bars along the two horizontal model axes and the vertical, at the
  corner nearest the viewer). `render_meshes` can return its orthographic camera (`View3`).

### Fixed

- Cut-off lines (and the fault polygons, fault-plane and map figures and the export
  `fault_horizon_lines` built on them) no longer miss a horizon that meets a fault within one
  fault-surface lattice row of its tip line: a down-dip lattice segment that the tip line crosses
  is searched over its part inside the fault instead of being skipped.
- Fault surfaces keep the first fan vertex on ties, so rounding noise can no longer flip the
  diagonal of a lattice square between builds.
- External cross-check: continuous integration uses LoopStructural 1.12.0, since 1.13.0 fails
  inside its own fault code on the examples.

## [2026.5.1] - 2026-12-11 - Fault surfaces end on their tip lines

### Fixed
- Fault surfaces of finite faults no longer have spiky corners. `Fault::extent_coord` counted the
  strike ends (|a| = L/2) as inside the fault at every depth, so the end column of a fault-surface
  lattice ran above the upper tip and below the lower one; it now tests the tip lines there. The
  tip line and the domain edge are located on each lattice edge by bisection on the model instead
  of linear interpolation of the extent (which has a kink near the fault ends and misplaced the tip
  line by up to half a lattice step), crossings within 5 % of a step are snapped to the node, and
  each marching-squares cell is fanned from its best-shaped vertex: no sliver triangles (aspect
  ratio below 20 in the tests). Affects fault TSurf/VTK exports, sticks, fault polygons, 3D views,
  fault-plane figures and the C3/C7 sample counts; horizons and grids are unchanged. `FaultSurface`
  gains `t_down` (the crossing on each down-dip lattice edge), used by `fault_sticks`.
- The fault points of the GemPy and LoopStructural exports are taken every stick separation along
  each stick (about evenly spaced over the fault) instead of every quarter of the stick's lattice
  nodes, which after the fault-surface fix left five points per stick at the lattice rows.
- External cross-check (`tests/tools/crosscheck_v3.py`): fault throws are also measured on the
  source design model at the same stations; a throw where LoopStructural misses the source by more
  than 20 % while Stratonix matches it is reported as inconclusive (the reference's error), as the
  horizons already were. The faults table gains `throw_source_m`.

## [2026.5] - 2026-11-28 - One-dimensional mechanical earth model

Version 5 opens with a one-dimensional mechanical earth model (1D MEM) along a well, its
mud-weight window, and the MEM's stresses driving the 3D stress field (STX-TN-18). Every example
of 2026.4.1 builds unchanged with the same outputs, apart from the version number written in the
files' headers. The release also adds Modified Lade and weak-plane failure, multi-well
calibration, depletion and injection with fracture slip, Monte Carlo uncertainty of the MEM, and
a cross-check against Techlog.

### Migration notes

- Nothing to change in description files (schema `stratonix_schema: 1`; the `mem` block and
  `stress.from_mem` are additive).
- C++ API: `repr::StressInput` gains the profile arrays `prof_z`, `prof_sv`, `prof_sh`,
  `prof_sH`, `prof_pp` and `prof_deep`; `stress_at` uses them when they are not empty. The new
  units dimensions `Slowness` and `Resistivity` follow `TravelTime` in `Dimension`.
- C++ API: `mem::Criterion` gains `ModifiedLade`; `mem::Wall` gains `plane` (`mem::WeakPlane`);
  `MemBuild` gains `more` (the further wells); `CheckContext` gains `mem_more`.

### Added

- The `mem` block: overburden from the density log with a stated fill above it and gaps
  interpolated or filled by Gardner; pore pressure hydrostatic, by gradient, by Eaton from sonic
  or resistivity with a normal-compaction trend and an optional shale cutoff, or by Bowers;
  dynamic elastic properties from the sonic (or the Castagna mudrock line) converted to static
  (linear, Eissa and Kazi, or dynamic); strength per model unit (McNally, Horsrud, Militzer and
  Stoll, Bradford, linear in Young's modulus, or constant; friction angle by Lal or constant;
  tensile strength as a ratio or constant); poroelastic horizontal stresses with tectonic strains
  stated or fitted by least squares to LOT, XLOT, minifrac and DFIT tests and SHmax estimates.
- Wellbore stability along the trajectory of an inclined well: stresses at the wall (Peška and
  Zoback 1995), collapse by Mohr-Coulomb or Mogi-Coulomb with an allowed breakout width,
  tensile breakdown, kick and losses; the mud-weight window in equivalent mud weight; collapse and
  breakdown against hole orientation at a stated depth.
- Checks C41 (MEM physical consistency, with `checks.tolerances.mem_violations`), C42 (MEM
  calibration, including FIT as a lower bound on breakdown) and C43 (the window against drilled
  mud weights and recorded breakouts, tensile fractures, kicks, losses and tight hole).
- Rules F51 (the `mem` block) and F52 (`stress.from_mem`).
- `stress.from_mem: profile | gradients` (with `from_mem_smoothing`): the stage 2F stress field
  (slip and dilation tendencies, fault-rock stresses, stresses along wells) follows the MEM.
- Outputs `mem/mem_<well>.csv`, `.las`, `mem_calibration_<well>.csv`, `mem_report.txt` (with a
  comparison against a reference profile), and the figures `mem_<well>`,
  `mud_weight_window_<well>` and `stability_polar_<well>`.
- Units `sg`, `ppg`, `us/ft`, `us/m`, `s/m`, `ohm.m`, `API` and `in`.
- Examples `mem_synthetic.yaml` (known answers; logs by `tools/make_mem_example.py`) and
  `forge_58-32_mem.yaml` (Utah FORGE well 58-32, public data under CC BY 4.0, in
  `examples/data/forge_58-32/` with its README).
- Failure criteria: Modified Lade (Ewy 1999) besides Mohr-Coulomb and Mogi-Coulomb, and planes
  of weakness per unit (`mem.units[].weak_plane`, Jaeger 1960) checked with the intact rock.
- Several wells calibrated together (`mem.wells`; `well:` on calibration points, mud weights and
  events): one least-squares fit of the tectonic strains over every well, files, figures and
  checks per well.
- Depletion and injection (`mem.pressure_change`): the stress path (stated, or poroelastic per
  sample), the window after the change, and per fracture set the slip tendency before and after
  and the least pressure change to slip; check C44 (information).
- Monte Carlo uncertainty of the MEM through the existing ensemble: MEM parameters as
  uncertainty paths (`mem.units.<unit>.…`), the MEM's key numbers in the summary table, the
  ensemble statistics and sensitivities, and `ensemble/mem_window_percentiles_<well>.csv`.
- Cross-check against Techlog 2024.7 on well 58-32 (STX-TN-18 section 19): the window, the three
  criteria and a depletion agree within 0.001 ppg (Mogi-Coulomb within 0.015 ppg); kept as
  reference values in `test_v5_mem`.
- Example `mem_multiwell.yaml` (two wells, Modified Lade, a weak plane, an injection, a 40-member
  ensemble; second well's logs by `tools/make_mem_example.py`); `forge_58-32_mem.yaml` adds an
  injection of 600 psi into the NE-SW and N-S fracture sets of Forbes et al. (2019).
- Tests `test_v5_mem` (each method against its formula or closed form, inclined wells, the rules,
  the examples, Modified Lade and weak planes against closed forms, the Techlog reference values),
  the three examples in the example builds, and the MEM ensemble (`check_mem_ensemble.py`).

## [2026.4.1] - 2026-11-28 - Maintenance release of version 4

Faster builds of models with many faults, less memory per grid cell, a fix for the Python
bindings, and RESQML schema validation in CI without hosting the schemas. Every output of every
example is byte for byte the same as in 2026.4, apart from the version number written in the
files' headers.

### Migration notes

- Nothing to change in description files (schema `stratonix_schema: 1`).
- C++ API: `repr::CornerPointGrid::inactive_reason` is now a function, `inactive_reason(cell)`,
  over a one-byte code per cell (`inactive_code`); `GridProducts::tets` is now a function that
  builds the tetrahedral grid when first asked for. `Model::evaluate_fault_geometry` is new
  (distance and extent only; engines that cannot skip the displacement use `evaluate_fault`).
- CI: the RESQML schemas, if ever supplied, come from the secrets `STX_RESQML_XSD_1` to `_8`
  (`tools/resqml_xsd_secrets.py pack`); `STX_RESQML_XSD_URL` is no longer read.
- Python: `pip install stratonix` does not work (there is no PyPI project); install the wheel
  from the release page.

### Changed

- Fault surfaces and their cut-off lines are computed once per build and shared by the checks,
  figures and exports (`repr::FaultedSurfaceCache`); maps no longer recompute every fault
  surface for every horizon (I-051).
- A fault surface is located with the fault distance only and only at the lattice nodes still
  moving; cut-off lines evaluate only the nodes inside the tip line and the domain; checks and
  grid code that need only the distance to a fault no longer compute its displacement. The thrust
  duplex example builds in 36 s instead of 275 s on the reference machine; ensemble members are
  back at the speed of 2026.3 (I-049, I-051).
- Grids need about 150 bytes of memory per cell instead of about 420: the reason a cell is
  inactive is a one-byte code, the pillar and root-finding work arrays are released before the
  cell arrays are made, `grid/cells.csv` is written as it is made, and the tetrahedral grid is
  built only for the `grid_vtk` export (I-050). Measured: 2.5 million cells in 0.42 GB (was
  1.06 GB), 10.1 million cells in 1.52 GB; 50 million cells about 7.3 GB.
- `stream_grid` estimates 150 bytes per cell plus 50 MB against its memory limit.
- `STRATONIX_TIMING` also prints the memory in use and the peak after each check and grid step.
- RESQML schema validation in CI can take the Energistics schemas from repository secrets
  (`STX_RESQML_XSD_1` to `_8`, packed with `tools/resqml_xsd_secrets.py`: documentation removed,
  one compressed archive, parts of at most 48 000 characters with a checksum; nothing hosted or
  committed). The schemas are not supplied (they need an Open Group account), so CI keeps
  checking RESQML exports by reading them back with resqpy and reports them as not validated
  against the schemas (I-034).
- Python: the wheels are attached to each GitHub release and installed from there
  (`pip install <wheel URL>`); the PyPI upload step is removed, as there is no PyPI project.
- The Windows Debug CI job builds the thrust duplex example again.

### Fixed

- Python bindings on Linux: building a model crashed when NumPy (or anything else bringing the
  system's C++ runtime) was loaded first. The C library now keeps its statically linked C++
  runtime to itself (I-052).

### Known limitations

- Ensemble members run at the speed of 2026.3, not five times faster (I-049): the checks still
  evaluate the model point by point (C27 about half of a member).
- The Hamersley map example (`examples/experimental`) still fails C1 and C26 (I-048). A fold frame
  removes two of the six failures; constraining the fold frame at depth passes the checks only by
  moving the upper and lower units out of the model, with larger misfits to the map, so it is not
  used.
- The 50-million-cell memory figure is extrapolated from builds of 2.5 and 10.1 million cells.
- RESQML exports are read back with resqpy in CI but not validated against the Energistics
  schemas (I-034).

## [2026.4] - 2026-11-23 - Version 4: geological engine and real data

Version 4 adds:

- a geological engine: discrete implicit fields, fold frames, displacement fields, Bayesian
  conditioning, geological time and topology, gravity and magnetics (stage 4A);
- geological completeness: bodies, fault systems, depositional geometries, restoration,
  fractures, heat and pressure through time (4B);
- the data real projects start from: wells with logs, surveys and ages, seismic interpretation
  in time and its depth conversion, coordinates, geological maps, interpretation uncertainty and
  RESQML in the release packages (4C);
- properties, uncertainty and scale: geostatistics in geological time, fault-following grids,
  total-effect sensitivity, caching and Python bindings (4D).

Checks C26 to C40, rules F34 to F50 come with them. The C API stays 1.2.

### Migration notes for description files
- Nothing to change. The schema stays `stratonix_schema: 1`; every new key is optional, and a
  description written for 2026.3 builds unchanged apart from the checks added in 2026.4 (C26 to
  C40 run where their blocks are present; C26 and C27 run on every model).
- `implicit.data` is no longer required when a `geological_map` gives the data.
- Horizons may be given in two-way time (`surface.z_is: twt_ms | twt_s`) with a `velocity_model`.
- Behaviour changes to know: C1 no longer counts a unit held at the domain's top or base as
  zero thickness; C27 reports gaps resolved to 1 mm; compaction porosity is taken at each block's
  maximum burial (`burial: restored` keeps 2026.3).

### Added
- Stage 4A (STX-TN-14), the geological engine:
  - discrete implicit field with free horizon values (`implicit.solver.type: discrete`,
    `implicit.horizon_values: free`; rules F34, F35);
  - fold frames fitted to bedding (`implicit.folds`, `stratonix fold-frame`);
  - fault displacement fields (`throw.estimate.model: displacement_field`) and fault relations
    inferred from data (`implicit.fault_relations: infer`);
  - Bayesian conditioning (`conditioning.method: bayesian`, `conditioning.sampler`): an
    affine-invariant ensemble sampler with differential-evolution and stretch moves, posterior
    tables, trace and corner figures, check C28 and rule F36; `stratonix ensemble` draws the
    members of a Bayesian description from its posterior.
  - geological-time coordinates and Wheeler diagrams; topology (`topology.json`, checks C26,
    C27); gravity and magnetics (`geophysics` block, check C29, rule F37).
- Stage 4B (STX-TN-15), geological completeness:
  - bodies: salt sheets, sills, saucer sills, dykes and sand injectites (`bodies`, check C30,
    rule F38); examples `salt_sheet_drape`, `saucer_sill_forced_fold`, `injectite_complex`.
  - fault systems (`fault_systems`: polygonal networks, flower structures, duplexes of
    ramp-flat thrusts; rule F43) expanded into ordinary faults before typing; breached relays
    (`relay.breached: true`) built with a connecting fault (I-023); growth strata and phases on
    rigid, decay and linear-between-faults hanging walls (I-027, I-030, planar faults);
    `grid.pillars: vertical`; examples `polygonal_faults`, `negative_flower`, `thrust_duplex`,
    `breached_relay`, `growth_fault_decay`.
  - tangential clinoforms and rising shelf-break trajectories (`clinoforms.profile: tangential`,
    `clinoforms.trajectory`); channel belts and lobes as geobodies in geological-time coordinates
    (`geobodies`, rule F39, net-to-gross in C30); examples `tangential_clinoforms`,
    `channels_and_lobes`.
  - volumetric restoration to a horizon (linear elasticity on a tetrahedral lattice, faults
    sliding; `restoration`, check C31, strain maps), bed length along sections at fault-parallel
    flow (I-026), compaction in each fault block at its maximum burial (I-029), Airy and flexural
    backstripping (`backstripping`), eroded section from porosity logs (`eroded_section`); rule
    F40; example `restoration_and_backstripping`.
  - mechanical stratigraphy with tectonic strain (`mechanics`, I-033), fracture intensity from
    curvature and Baecher networks (`fractures`, C34), temperature and EASY%Ro through the burial
    history (`heat`, C32), overpressure from disequilibrium compaction (`pressure`, C33); rules
    F41, F42; example `basin_heat_pressure_fractures`. Fracture intensity is also written as grid
    properties `P32` and `P32_DFN` (realised network intensity per cell), and temperature and
    overpressure are drawn over the burial curves at each well.
- Stage 4C opened (STX-TN-16): interfaces for well logs (LAS 2.0 and 3.0, DLIS), deviation
  surveys, ages and well correlation, log upscaling, SEG-Y volumes, horizon picks and fault
  sticks, layer-cake time-to-depth conversion, coordinate transformations and geological maps;
  `test_v4_data` D1 to D18, expected to fail until Prompts 55 to 57.
- Wells with logs, surveys and ages (stage 4C, Prompt 55): LAS 2.0 and 3.0 and DLIS (RP66 V1)
  read as delivered with units and nulls from the files; deviation surveys from CSV by a stated
  method and azimuth reference (rule F44); ages in wells and correlation by age; logs upscaled to
  grid cells (`grid.upscaled_logs`); well log and correlation panels; checks C35 (well data) and
  C38 (age consistency); `stratonix read-log`; example `wells_logs_ages`. CI compares the LAS
  reader with lasio and the DLIS reader with dlisio.
- Interpretation in time and real coordinates (stage 4C, Prompt 56): horizons in two-way time
  converted by a layer-cake velocity model v0 + k z calibrated to wells (`velocity_model`, C36,
  blind wells, leave-one-out residuals); SEG-Y revisions 0 to 2.1 and seismic sections in depth
  with the model over them; horizon picks and fault sticks (Charisma, CSV, IESX, Petrel ASCII);
  PROJ transformations of inputs with their stated accuracy; geological maps (shapefile, GeoJSON,
  GeoPackage) with bedding measurements and elevation models (GeoTIFF, ESRI ASCII) as data for the
  implicit builder (`geological_map`); rules F45 to F47; units m/s, 1/s, ms; example
  `time_depth_conversion`. C1 no longer counts a unit held at the domain's top or base.
- Interpretation uncertainty and interchange (stage 4C, Prompt 57): pick and velocity errors carried
  into depth as seeded correlated fields in every ensemble member (`uncertainty.interpretation`,
  F48), v0 errors conditioned to the calibration wells; velocity parameters as uncertain or
  posterior parameters; `depth_variance_split.csv` separates the depth variance from the
  conversion and from the structure; the ensemble spread of a known velocity error matches the
  analytical value (test D17b, 0.4 % at 2000 members). RESQML exports validated against the
  Energistics schemas in CI when the owner supplies them (`STX_RESQML_XSD_URL`; reported as not
  validated otherwise); the Windows and Linux release packages include the RESQML exporter, PROJ
  and SQLite, and list their optional components (`COMPONENTS.txt`, `stratonix version`);
  `stratonix read-seismic`; SEG-Y cross-checked against segyio in CI.
- Stage 4D opened (Prompt 58): interfaces for geostatistics (variograms, sequential Gaussian and
  indicator simulation, object facies), fault-following grids, total-effect sensitivity, build
  caching, streamed grids and parallel builds; tests S1 to S13 written first (expected to fail).
- Geostatistical properties (stage 4D, Prompt 59): variograms (experimental, models, weighted
  least-squares fit), normal scores with declustering, sequential Gaussian and indicator
  simulation (multiple-grid path, servosystem) and object-based channels and lobes, in
  geological-time coordinates, conditioned to upscaled logs (`grid.geostatistics`, F49, C39,
  C40); seeded and reproducible byte for byte on every platform; realisations as ensemble
  members; variogram and histogram figures; `stratonix variogram`; experimental variograms
  equal GeostatsPy's gamv in CI; example `geostat_properties`.
- Fault-following grids and total-effect sensitivity (stage 4D, Prompt 60): `grid.pillars:
  fault_following` puts one pillar column per fault on its trace in every row (I-035; stair-step
  fall-backs reported by C25); Saltelli designs with first-order and total-effect indices and
  bootstrap intervals (`uncertainty.sensitivity`, F50, I-036), shown together in the sensitivity
  figure; the Ishigami function's indices fall within their intervals (test S10); examples
  `fault_following_grid` and `sensitivity_one_fault`.
- Speed, scale and Python (stage 4D, Prompt 61): Python bindings over the C API (ctypes, decision
  25) built as wheels for Windows and Linux and tested against the command line's outputs, published
  to PyPI on a release tag with the owner's token; an input cache for ensembles and build caching
  in the library (same bytes cached or not); GRDECL written as it is made; parallel builds checked
  byte for byte at 1, 2 and 8 threads; C27 bisects to 1 mm (its reported gap changes in the last
  decimals; golden hashes of the synthetic package updated for that reason alone). Not met:
  ensembles are not yet 5 times faster per member than v3 (2.28 s against 1.88 s on the
  fault-system example: v4's topology and watertightness checks cost more than the savings), and a
  50-million-cell grid needs about 21 GB (420 bytes a cell), not the 8 GB stated.

### Changed
- C27 (watertight surfaces) checks the present-day model only; restored states are covered by
  C17 and C26. The checks, figures and exports of a build share the faulted horizon surfaces, so
  the stage 2E example builds faster than with 2026.3.
- Compaction porosity is taken at each block's maximum burial (`burial: block`, the default);
  `burial: restored` keeps the 2026.3 behaviour.
- C26: contacts between non-adjacent units inside a block are resolved against the restored
  column (units thinner than the sample step are no longer reported as skipped).
- C3 and C4 set aside samples where another fault's plane lies between their probes or
  cut-offs (fault networks); the detail line counts them.
- A fault that abuts another holds its footwall fixed when the frame point lies on the far side
  of the abutted fault.
- The key numbers of a model with more than eight faults list the six largest throws and one
  line for the rest.
- Least-squares conditioning updates its Jacobian by Broyden's formula: one model build per
  iteration after the first finite-difference Jacobian.
- Roadmap 3.1 (`docs/roadmap.md`): a new v4, geological engine and real data (stages 4A to 4D), comes
  before the applications, which move to v5, and the platform, which moves to v6.
- CI: after a release is published by the release job, the citation and container workflows are
  started explicitly, since a release made with the workflow token raises no release event.
- SEG-Y files without the revision 2 byte-order marker are read little-endian when their sample
  format code says so (found by the cross-check against segyio).
- The LAS reader reads files as lasio does where the standard leaves room (UTF-16, curves without
  a mnemonic or colon, extra or missing data columns, decimal commas, LAS 3.0 files with LAS 2.0
  section names), each reported; the index is never treated as null.
- PROJ's database is looked for beside the library or executable (`share/proj`) and in the
  directory found when the build was configured, unless PROJ_DATA or PROJ_LIB is set; the Windows
  package carries `share/proj/proj.db` with PROJ's DLL.
- The geostatistics neighbour search sorts only the nearest candidates it keeps (same nodes, same
  order, same bytes; indicator simulation about 2.5 times faster); test_v4_scale runs as three
  ctest entries so the debug and sanitizer builds finish within their time limits; test time limits
  are tripled in sanitizer builds.

### Fixed
- FESAPI is found from a Windows path with backslashes; PROJ is found where it ships no CMake
  package (Ubuntu 22.04).

### Known limitations
- Ensembles are not 5 times faster per member than v3 (I-049) and a 50-million-cell grid needs
  about 21 GB (I-050).
- A model from a public geological map (Hamersley, `examples/experimental`) does not pass its
  checks (I-048).
- RESQML exports are validated against the Energistics schemas only when the owner supplies them
  to CI (I-034).
- Models with many faults take minutes to draw: the figures evaluate the fault surfaces and
  cut-off lines again (the thrust duplex example builds in 2 to 6 minutes, most of it in figures;
  I-051). The Windows Debug CI job leaves that example to the other builds.

## [2026.3] - 2026-11-15 - Version 3: data, grids and uncertainty

Version 3 adds:

- data-conditioned modelling (stage 3A);
- grids and properties (3B);
- uncertainty (3C).

Checks C21-C25, rules F29-F33 and C API 1.2 come with them.

### Migration notes for description files
- Nothing to change. The schema stays `stratonix_schema: 1`; every new key is optional. A
  description written for 2026.2 builds unchanged, with the same checks, figures and exports,
  except the version in manifests, figure footers and export comments.
- New top-level keys: `conditioning` (3A), `grid` (3B), `uncertainty` (3C).
- New keys under `implicit`: `solver`, `data_influence`, `isochore_horizons`, and
  `data[].uncertainty`.
- New fault keys: `geometry.fit` (sticks) and `throw.estimate`; `extent` is required by rule F10
  rather than by the schema.
- New well key: `top_uncertainty`.
- New units: mD and D (permeability).
- Example models changed in this release are issued under a new model version
  (`fault_system_relay_splay` 1.2.0, `rift_inversion_history` 1.1.0); the earlier example
  packages stay as issued.
- The LoopStructural input set lists abutting faults and isochore horizons in
  `model_setup.json` (new keys only).

### Added
- Stage 3A specification (STX-TN-11): data-conditioned modelling. It covers a large-data implicit
  solver (partition of unity of Hermite RBF fields, decision 11), one field per stratigraphic
  series, throws and tips from horizon cut-offs, fault profiles from sticks, hybrid conditioning
  of v2 parameters by weighted least squares, and per-point data uncertainty with
  leave-one-out errors. Interfaces, additive and not yet built: `SolverOptions`, `PuField`,
  `rippa_loo` (engines/implicit.hpp); `estimate_throws`, `profile_from_sticks` and
  `condition_to_data` (engines/conditioning.hpp); `RbfField::Value::sigma`.
- Tests: `test_v3_data` (ten cases, all passing since Prompt 36).
- Large-data implicit solver (Prompt 35, decision 11). It is a partition of unity of Hermite RBF
  fields on overlapping columns, blended with Wendland weights, and keeps exact interpolation.
  - `implicit.solver: {type: auto | dense | partition_of_unity, points_per_patch, overlap}`;
    auto selects dense up to 3000 interface data.
  - The benchmark `bench_implicit_100k` (release builds) builds 100 000 points and 10 000
    orientations in 12 s on 2 threads (limit 300 s).
- One field per stratigraphic series in the implicit builder; the stage 2C relations (erosional,
  onlap) combine them. `implicit.isochore_horizons`: a horizon that thins out within its series
  is built from the horizon above minus a thickness from its own data (thin-plate spline, clamped
  at zero).
- Faults from data:
  - `throw.estimate: {band, station_spacing}` estimates throw, length, centre and vertical tips
    from horizon cut-offs, labelled calibrated;
  - `geometry: {type: sticks, fit: profile}` fits a listric or ramp-flat dip profile to the
    sticks.
- Per-point data uncertainty: `implicit.data[].uncertainty`, CSV columns `sigma` and `sigma_deg`,
  and `wells[].top_uncertainty`. Each acts as that point's nugget. `implicit.data_influence: true`
  computes leave-one-out errors (Rippa 1999) and lists the ten most influential data.
  `data_misfit.csv` gains sigma, normalised misfit and leave-one-out columns when they apply.
- Hybrid conditioning (Prompt 36). A top-level `conditioning` block fits any scalar parameter of
  a parametric description, named by path (`faults.F1.throw.max`,
  `structure.primitives.A1.relief.H1`), to points, orientations and well tops with stated
  uncertainties. The fit is weighted Levenberg-Marquardt.
  - Fitted values are labelled calibrated, with the data set as source.
  - Each comes with its uncertainty, the five data that control it and every datum's leverage.
  - Fits that do not converge, converge on a bound of the admissible range, or are not controlled
    by the data are refused with the reason, and no model is built.
  - Outputs: `conditioning.csv`, `influence.csv` and summary rows; figures of the fitted
    parameters and a data-misfit map per horizon.
  - New interfaces: `condition_to_data`, `ConditionedModel`, `Description::param_by_name`; model
    capability `conditioning`.
- Checks C21 (data misfit within the stated uncertainty) and C22 (conditioning converged inside
  the admissible ranges); rule F31.
- Example `hybrid_fault_fold_conditioning`: a throw and a fold relief started 25 to 30 % off are
  recovered from 3 m-uncertain picks within their uncertainty (`tools/make_hybrid_example.py`).
- External cross-check `tests/tools/crosscheck_v3.py` (copy in `02_CODE/tools`). It rebuilds the
  implicit examples in LoopStructural from the exported input sets and compares horizons and
  throws against the STX-TN-11 tolerances. CI job `crosscheck` installs LoopStructural and runs it.
- LoopStructural input set: with stage 2C series, one feature per series and
  `series_youngest_first` in `model_setup.json`. Models without series are unchanged. A fault
  that abuts another (or is its splay) lists it as `abuts` in `faults_oldest_first`; the
  implicit builder's isochore horizons are listed as `isochore_horizons`.
- Rules F29 (solver, uncertainties, isochore horizons) and F30 (throw estimates). Coincident data
  of different horizons are refused with their positions, not left to a singular system.
- Examples `implicit_unconformity_from_samples`, `implicit_relay_splay_from_samples`,
  `implicit_detachment_folds_from_samples` and `implicit_faults_series_from_data`, with
  `tools/make_implicit_examples.py` to regenerate their data from the parametric sources. Rebuilt
  against their sources (95th percentile of the depth differences):
  - away from faults: 0.05 to 2.2 m;
  - near faults: up to 3.3 m;
  - estimated throws within 4.5 %.
- Stage 3B specification (STX-TN-12): grids and properties. It covers corner-point grids with
  fault-conforming pillars and zone layering (proportional, follow top, follow base), tetrahedral
  grids derived from them (decision 12), zones, facies, porosity from compaction trends,
  labelled transforms, Manzocchi (1999) fault transmissibility multipliers, an upscaling
  interface, GRDECL and RESQML (FESAPI) exporters, and grid checks C23 to C25. Interfaces,
  additive and not yet built: `repr/grid.hpp`, the model capability `PorosityQuery` and
  `io::write_grdecl`.
- Corner-point grids (Prompt 38, STX-TN-12 section 1). A top-level `grid` block (spacing,
  margin, minimum thickness, zones with layers and proportional / follow_top / follow_base
  layering) grids any model by evaluation:
  - fault-conforming pillars on the lattice lines across each fault, the neighbouring pillars
    tilted with them; stair steps where a fault's trace changes lattice node;
  - every cell carries its zone (model unit) and fault block; cells thinner than the minimum
    thickness are inactive, with the reason;
  - checks C23 (positive cell volumes), C24 (no inverted cells: corner order and corner
    Jacobians) and C25 (fault faces on the fault surfaces, 1 % of the cell size);
  - rule F32 for the block.
- Grid outputs: `grid/cells.csv` (every cell: indices, active, zone, block, volume, centre,
  properties), summary rows, and grid figures in four formats: sections along a row and a column,
  a layer map of the fault blocks, and 3D views from the south-west and south-east.
- Exporters `grdecl` (SPECGRID, COORD, ZCORN, ACTNUM, properties with their units and evidence,
  FAULTS), `grid_vtk` (hexahedra, VTK type 12) and `resqml` (RESQML 2.0.1 IJK grid with split
  coordinate lines and properties, through FESAPI when built with `STRATONIX_WITH_FESAPI`; the CI
  job `resqml` builds FESAPI and reads the package back with resqpy).
- Test tools: `tests/tools/read_grdecl.py` (independent GRDECL reader: volumes, active cells,
  blocks and FAULTS against `grid/cells.csv`) and `tests/tools/resqml_roundtrip.py`.
- Unit `mD` (and `D`) for permeability.
- Grid properties (Prompt 39, STX-TN-12 section 2): ZONE, SERIES and BLOCK; `grid.facies` by
  zone; `grid.porosity: compaction` (mean porosity of the unit's stage 2D law over each cell's
  restored depth interval, through the new model capability `porosity`); `grid.transforms`
  (linear, exponential, power) with labelled parameters. Every property carries a unit, an
  evidence class and a source; a value that cannot be computed is left missing, counted and
  explained, never defaulted.
- Fault transmissibility multipliers (STX-TN-12 section 3): `grid.fault_transmissibility:
  {calibration: manzocchi_1999}` gives MULTX and MULTY from the stage 2F shale gouge ratio,
  fault-zone thickness and displacement, written to GRDECL and `grid/fault_faces.csv`.
- Tetrahedral grids (`grid.tetrahedral: true`): six tetrahedra per active cell (Kuhn split),
  conforming to the same horizons and faults, exported by `grid_vtk`.
- Upscaling interface: registry kind `Upscaler` with `volume_weighted_mean`; the grid extractors
  `corner_point` and `tetrahedral` are registry plugins of kind `Extractor`.
- Tests: `test_v3_grids` (thirteen cases, all passing since Prompt 39).
- Stage 3C specification (STX-TN-13): uncertainty. Distributions on labelled parameters
  (uniform, normal, triangular, discrete) with Gaussian-copula correlations, scenarios of
  alternative mechanisms with labelled weights, a seeded ensemble runner (xoshiro256** seeded by
  SplitMix64 per member), key-number statistics, one-at-a-time and first-order variance-based
  sensitivity, probability maps, and C API 1.2 functions to set a parameter before building.
  Interfaces, additive and not yet built: `package/uncertainty.hpp`, the C API 1.2 functions
  (returning STX_E_NOT_IMPLEMENTED).
- Uncertainty (Prompt 41, STX-TN-13). A top-level `uncertainty` block (members, seed,
  parameters with uniform / normal / triangular / discrete distributions, correlations,
  scenarios that set or remove description nodes, one-at-a-time runs, probability maps) and the
  command `stratonix ensemble <description> -o <folder>`:
  - members drawn from xoshiro256** seeded per member by SplitMix64, identical on every platform
    and for any number of threads; built in parallel through the usual pipeline;
  - `ensemble/members.csv` (every member: seed, values, options, status and reason, failed
    checks, key numbers), `statistics.csv` (n, mean, sd, P10, P50, P90, min, max, with N and the
    seed), `sensitivity_sobol.csv` (first-order indices from the ensemble, scenarios included),
    `sensitivity_oat.csv`, probability maps as IRAP grids, and figures (histograms, first-order
    indices, tornado charts, probability maps) in four formats; the base case's full build in
    `base/`;
  - rule F33 for the block; sampled values are written into each member's description labelled
    assumed, with the distribution, member and seed as source.
- C API 1.2: `stx_description_load`, `stx_description_get_parameter`,
  `stx_description_set_parameter` (with unit conversion), `stx_model_build_from`,
  `stx_ensemble_run`.
- Example `fault_system_uncertainty` (200 members): ctest runs its ensemble and checks that the
  first-order indices rank the parameters as the analytical case predicts.
- Tests: `test_v3_uncertainty` (ten cases, all passing since Prompt 41).

### Changed
- GemPy and LoopStructural input sets: no pick where a series relation removes a horizon
  (truncation, onlap), and none where it coincides with a shallower horizon's pick (zero
  thickness). Models without series are unchanged.
- Fault `extent` keys are required by validation, not by the schema, so that estimated faults may
  omit them (rule F10 states the requirement).
- The implicit builder accepts curved faults from sticks (F14).
- Examples `fault_system_relay_splay` (1.2.0) and `rift_inversion_history` (1.1.0) carry a grid
  block and export GRDECL and VTK grids. The fault-system example also gains compaction laws
  (present geometry, so its surfaces are unchanged), units above H1 and below H4 with clay
  fractions (for the gouge window), facies, porosity, permeability, fault transmissibility and a
  tetrahedral grid.

## [2026.2] - 2026-11-15 - Version 2: structural geology in depth

Version 2 adds:

- fault systems and curved faults (stage 2A);
- fault-related folding (2B);
- stratigraphic architecture (2C);
- salt and burial (2D);
- deformation history and restoration (2E);
- faults as rock and the stress field (2F).

Checks C10-C20 and rules F18-F28 come with them.

### Migration notes for description files
- Nothing to change. The schema stays `stratonix_schema: 1`; every new key is optional. A
  description written for 2026.1 builds unchanged, with the same checks, figures and exports.
  Its files are byte-identical except where noted under Changed: the C10 lines and the
  fault-plane maps from stage 2A, and the version in manifests and figure footers.
- New top-level keys: `events` (stage 2E), `fault_rock` and `stress` (stage 2F).
- New keys under `stratigraphy`: `series` and `compaction`, plus horizon `age`, `isochore` and
  unit `clay_fraction`.
- New keys under `structure`: `salt`, plus primitive `detachment_fold`, `mechanics`, `array` and
  `growth`.
- New fault keys: `drag`, `relay`, `abuts.transfer`, `rake`, `fold` and `growth`.
- New outputs: `outputs.isopachs` and `outputs.curvature`.
- New units: Ma, 1/m and 1/km, and pressures and pressure gradients (MPa, bar, psi, MPa/km,
  bar/m, psi/ft).
- Example models changed in this release are issued under a new model version (1.1.0); the
  earlier example packages stay as issued.

### Added
- Stage 2A specification (technical note STX-TN-05, kept with the project documents): curved
  faults with vertical- and inclined-shear hanging walls, drag, splays and relay ramps,
  displacement-length scaling, and reverse, oblique and strike-slip movement.
- Curved faults (Prompt 16): `geometry.type: listric` (exponential profile onto a detachment)
  and `ramp_flat` (profile polyline), with `hanging_wall: vertical_shear` or `inclined_shear`
  (shear angle and antithetic or synthetic sense) and the displacement given as `throw.heave`.
  The hanging wall follows the inclined-shear construction exactly, in both directions, so
  sections, maps, exports and checks work on curved faults unchanged. Per horizon the build
  reports heave, throw, rollover width and maximum rollover dip. Rules F10 (tips free), F11
  (fixed point in the footwall), F12 (shear lines cross the fault once) and F14 (curved faults
  are normal dip-slip, take heave, no down-dip profile) refuse what the construction cannot
  invert. New tolerance `checks.tolerances.rollover`. Worked example `listric_rollover.yaml`.
- Fault interaction (Prompt 17): `drag: {type: normal | reverse, fraction, width}` bends both
  walls along the slip, scaled by the local throw (rule F13 keeps horizons from crossing the
  fault); `abuts: {..., transfer: true}` makes a linked splay, whose slip follows the branch line
  so the block beyond it stays in contact with both faults (rule F15 refuses branch lines
  plunging less than 10 degrees); the branch line is reported (trend, plunge, point);
  `relay: {fault: F2}` gives two overlapping faults complementary throw ramps over the overlap.
  Relations are recorded in `FaultInfo.relations`.
- Checks C10 (displacement-length scaling, a warning; range `checks.fault_scaling`, default
  0.001 to 0.1) and C11 (fault-system consistency across branch lines and relays). The checks
  report is now in numeric order of the check ids.
- Figures: a displacement map on every fault surface with the horizons' cut-offs, and the throw
  along strike of each linked fault system. Worked example `fault_system_relay_splay.yaml`.

- Movement sense (Prompt 18): `throw.sense: normal | reverse` on dip-slip and vertical-offset
  faults (absent means normal, as before); `slip_mode: oblique` with the net slip `throw.slip`
  and a `rake` (Aki and Richards); `slip_mode: strike_slip` with `throw.slip` and
  `sense: left_lateral | right_lateral`. Rule F16 keeps faults with a strike component of slip on
  rigid hanging walls. Reverse faults report the repeated thickness per horizon; faults whose
  slip is not plain normal dip-slip report their slip vector. Worked examples
  `thrust_repeated_section.yaml`, `strike_slip_offset.yaml` and `oblique_fault.yaml`.
- Overlaps under reverse faults: the faulted surface keeps the upper sheet (now also in the
  optimised tracer) and counts overlap nodes; per-block grids carry each block's own sheet, so
  the hanging wall and footwall over a thrust are exported separately; sections draw each
  block's horizon. `FaultInfo.overlapping` marks faults that can override their footwall.

- Stage 2B specification (technical note STX-TN-06): trishear, fault-bend folds by
  fault-parallel flow, detachment folds, parallel and similar fold mechanics, en echelon arrays.
- Trishear (Prompt 20): `fold: {type: trishear, apical_angle, propagation_slip_ratio}` on a
  planar dip-slip fault with an upper tip in the model folds the layers ahead of the propagating
  tip by the symmetric linear velocity field of Zehnder and Allmendinger (2000), integrated in
  both directions by fourth-order Runge-Kutta. Reverse slip gives fault-propagation folds and
  normal slip forced folds. The build reports the slip, the initial and present tip depths and
  each folded horizon's maximum forelimb dip. Rule F17 sets the admissible range (upper tip in
  the model, constant slip behind it, rigid hanging wall, fixed point outside the zone's sweep).
  Worked example `trishear_fold.yaml`.
- Fault-parallel flow (Prompt 21): `hanging_wall: {type: fault_parallel_flow}` on `ramp_flat`
  and `listric` faults, with `throw.slip` and `throw.sense: normal | reverse`, moves the hanging
  wall along flow lines parallel to the fault that meet on the bisectors of its bends (Egan,
  Buddin and Kane 1997), exactly and in closed form: contractional and extensional fault-bend
  folds. Ramp-flat profiles may now start with a flat and need not start at the reference
  point. Rule F18 refuses offsets where the bisectors of neighbouring bends cross; the crossing
  offset is reported. Worked example `fault_bend_fold.yaml`.
- Detachment folds (Prompt 21): primitive `type: detachment_fold` with `half_width`,
  `shortening` and `detachment: <horizon>`; each horizon's relief follows from the area balance
  (shortening times depth to the detachment, divided by the half-width) and is reported.
- Fold mechanics (Prompt 21): `mechanics: similar` gives every horizon the anchor's relief;
  `mechanics: parallel` makes the horizons below the anchor its offsets at their regional
  thickness, measured normal to the folded surface (cusps kept). `array: {count, step_along,
  step_across}` repeats a primitive en echelon. Rule F19 sets their admissible range. Worked
  example `detachment_folds.yaml`.
- Check C12: area conserved by the restoration of every fault with fold kinematics or a curved
  hanging wall (Jacobian determinant in the dip plane), tolerance `checks.tolerances.area`
  (default 0.01).

- Stage 2C specification (technical note STX-TN-07): stratigraphic series with conformable,
  erosional and onlap relations, stratal terminations, thickness trends and pinch-outs, growth
  strata, clinoforms; checks C13 and C14; rules F20 to F23. New interfaces, additive:
  `Structure::missing_section`, `repr::unit_thickness_grid`, `repr::termination_lines`.

- Stratigraphic series (Prompt 23): `stratigraphy.series` lists the horizons in series, youngest
  first, each with `base: conformable | erosional | onlap`. Relations are applied in age order to
  the horizon functions of the restored frame: an erosional base truncates every older horizon,
  an onlap base raises the series onto the top of the series below. A point keeps one unit.
  `tilt: {dip, azimuth}` on a series tilts it and every older series (angular unconformities);
  a fold primitive with `series:` folds only that series and older ones. Rule F20.
- Thickness trends (Prompt 23): `isochore.trend: {type: linear, gradient}` or `{type: radial,
  centre, gradient}`, clamped at zero (pinch-outs and wedges). Rule F21.
- Stratal terminations (Prompt 23): units that terminate are labelled (truncation, onlap,
  pinch-out, clinoform) in `UnitInfo.termination`. Their termination lines, each part labelled
  with its own kind, are drawn on the maps of the adjacent horizons and exported as IRAP lines.
  Isopach maps are a new figure kind (every terminating unit, and `outputs.isopachs`); isopach
  grids are exported. The missing (eroded) section is reported per unit and per well. Wells omit
  the tops of horizons that are absent at them (eroded or lapping out).
- Growth strata (Prompt 24): `growth: {onset, end}` on layer-rigid faults and on fold primitives.
  Horizons carry the fraction of the displacement that followed their deposition, linear in
  reference depth between onset (full) and end (none). The growth index per unit per fault is
  reported and available as the section-sheet key number `growth_index`. Rule F22.
- Clinoforms (Prompt 24): a series with `clinoforms: {profile: sigmoidal | oblique, height,
  width, direction, first_break, progradation}` makes its horizons prograding clinoform
  surfaces that downlap onto the series below; the maximum foreset dip is reported. Rule F23.
- Checks C13 (no negative thickness in the restored frame, before and after the relations) and
  C14 (truncation consistent with age order). `StratigraphyQuery` (capability
  "stratigraphy") lets other layers ask whether a horizon is absent at a point.
- Worked examples `unconformity_onlap_pinchout.yaml`, `growth_fault.yaml` and
  `prograding_wedge.yaml`.

- Stage 2D specification (technical note STX-TN-08): salt bodies with volume-balanced
  withdrawal and welds, the overburden's response, compaction laws, decompaction, burial history
  and porosity; checks C15 and C16; rules F24 and F25. New interfaces, additive:
  `Structure::salt_thickness`, `solid_thickness`, `decompacted_thickness`, `porosity`,
  `burial_history`; units `1/m`, `1/km` and `Ma`.

- Salt (Prompt 26): `structure.salt: {top, base, source_thickness, bodies}` makes the unit between
  top and base salt a salt layer. Pillows, diapirs and walls rise from it, withdrawing their volume
  from a ring around them (welds where the ring is exhausted; rule F24 refuses a ring that cannot
  supply the body). Top salt may instead be imported. The overburden responds by the stated rule:
  each horizon moves with the salt thickness change after its deposition (`growth: {onset, end}`
  per body), so pre-kinematic units drape, syn-kinematic units thin over highs and thicken in
  withdrawal basins, and the overburden is clipped at top salt where the salt pierces it
  (termination kind `salt`). Salt volumes, withdrawal amplitudes, net volume change and weld area
  are reported.
- Compaction (Prompt 27): `stratigraphy.compaction: {geometry: present | depositional,
  surface_depth, units}` with an exponential or table porosity law per unit (rule F25). In
  depositional mode the units are compacted column by column from the rigid base, giving
  differential compaction over rigid highs; well tops stay present depths. Decompaction to any
  burial depth, burial history per column (a new figure kind, one per well, with ages when the
  horizons have `age`), and present-day porosity per unit (exported as grids for stage 3B).
- Checks C15 (salt volume conserved) and C16 (solid thickness conserved through compaction).
- Worked examples `salt_pillow_withdrawal.yaml`, `salt_diapir_crestal_faults.yaml` and
  `compaction_drape.yaml`.

- Stage 2E specification (technical note STX-TN-09): event timeline with ages, phases and
  inversion, the model at any event, sequential restoration, flexural-slip unfolding,
  line-length and area balancing, backstripping; checks C17 and C18; rule F26. New interfaces,
  additive: `event_ages`, `state_description`, `build_state` (engines/history.hpp) and
  `repr::unfold_flexural`.

- Event timeline (Prompt 29): `events:` lists deposition, fault, fold and salt events with ages
  in Ma (`age`, or `from` and `to`). Every mechanism's timing comes from the ages: each horizon
  carries the part of an event that followed its deposition. Faults move in phases with a throw
  and sense each, summed into one signed, level-dependent throw, so inversion works (net normal
  pre-rift, reverse syn-rift). Rule F26. The summary table lists every event's displacement.
- The model at any event: `build_state` and `stratonix state <description> --age <Ma>`. The state
  is the description with later horizons and events removed and events under way scaled, built
  by the same builder, so sections, maps, exports and checks work on it; under depositional
  compaction it is backstripped.
- Restoration report (Prompt 30): `restoration/` in the build package holds a section and a map at
  every event (evolution figures, four formats), the sequence as one PPTX deck, the flexural-slip
  unfolded section, `balance.csv` and `states_checks.csv`. `repr::unfold_flexural` and
  `balance_rows` are available to callers.
- An erosional surface that no fault displaces truncates the faulted geometry (post-deformation
  unconformities), and material above it restores as itself.
- Checks C17 (restorability at every event; the present state reproduces the model) and C18
  (line-length and area balance per section, a warning).
- Worked example `rift_inversion_history.yaml`.

- Stage 2F specification (technical note STX-TN-10): juxtaposition (Allan) diagrams, shale gouge
  ratio, clay smear potential, fault-zone thickness, seal capacity from a labelled calibration,
  stress from a regime or a tensor, slip and dilation tendency, pore-pressure change to
  reactivation, curvature and fracture trends; checks C19 and C20; rules F27 and F28. New
  interfaces, additive: `repr::fault_rock_at`, `repr::curvature` (repr/faultrock.hpp),
  `fault_rock_input`, `stress_input`.
- Juxtaposition and fault rock (Prompt 32). Allan diagrams per fault. Shale gouge ratio and clay
  smear potential from the restored stratigraphic positions on both walls. Fault-zone thickness
  from displacement. Seal capacity only with a labelled `sgr_power` calibration. New description
  keys: `units[].clay_fraction` and `fault_rock {shale_threshold,
  thickness_displacement_ratio, seal_calibration}`. Attributes whose inputs are missing are
  reported as missing, with the reason.
- Stress, reactivation and fractures (Prompt 33). New `stress` key: a regime (`sv_gradient`,
  `shmax_ratio`, `shmin_ratio`, `shmax_azimuth`) or `tensor_gradient`, with
  `pore_pressure_gradient`, `friction` and `cohesion`. Slip and dilation tendency and the
  pore-pressure change to reactivation on every fault surface. Curvature attributes (Roberts
  2001) and fracture trends for the horizons in `outputs.curvature`.
- New figure kinds (four formats): Allan diagram, fault-surface attribute map, curvature map with
  fracture ticks. New exports:
  - fault attributes as VTK point data and as `csv/<fault>_fault_attributes.csv`;
  - nine curvature grids per horizon in `curvature/` (IRAP classic).
- The summary table lists every fault-rock and stress input with its evidence and source. Below
  them, each fault's attribute ranges and its self-juxtaposed and sand-on-sand shares.
- Model-layer capability `column` (`ColumnQuery`): the restored-frame stratigraphic column, offered
  by the parametric engine. `repr::fault_rock_surface` evaluates every node of a fault surface.
- Checks C19 (juxtaposition consistent with the restored columns) and C20 (slip and dilation
  tendency within their bounds); rules F27 and F28; units MPa, kPa, Pa, bar, psi, MPa/km,
  kPa/m, bar/m, psi/ft.
- Examples `fault_system_relay_splay`, `trishear_fold`, `detachment_folds` and
  `salt_diapir_crestal_faults` (model version 1.1.0) carry fault-rock, stress and curvature
  inputs.

### Changed
- The well-correction field measures control-well residuals against the effective horizons
  (after series relations, the salt response and compaction) when these are in force.
- Check C1 measures a unit that terminates by design only where it is present, and passes when
  it is positive there; C13 checks it for negative thickness.
- Check C4 skips trishear and fault-parallel-flow faults, whose throw is not a profile; C12
  checks them instead.
- Check C4 measures faults whose slip has a strike component against the footwall horizon where
  the moving cut-off came from.
- Version 2026.2 (was 2026.1). The C API keeps its version (1.1); its functions are unchanged.
- Golden package hashes: the checks report and summary gain the C10 lines and every figure's
  key numbers the new check count; the figure set gains the fault-plane maps. Exports are
  unchanged.
- Analytical tests for stage 2A (`test_v2_curved`, `test_v2_interaction`, `test_v2_movement`)
  and stage 2B (`test_v2_folding`, against independent trishear and fault-parallel-flow
  integrations); stage 2C (`test_v2_strat`); stage 2D (`test_v2_salt`); stage 2E (`test_v2_history`); stage 2F (`test_v2_faultrock`).
- Documentation: user guide 2.0 (sections 2.6 to 2.11 and the checks C10 to C20), developer
  guide 2.0 (capabilities, events and states, fault rock), API reference regenerated, roadmap
  2.0 (v3 to v5 as now planned, what v2 taught).

### Fixed
- Tests: the LeakSanitizer suppressions (font library caches) now reach every test; tests
  defined after them, such as `cli_implicit_section`, failed in the sanitiser job on exit.

## [2026.1] - 2026-11-14 - First public release

Version numbers now put the release year first: `<year>.<major>`, with a third number only
for a patch release (`2026.1.1`). This release is the content of 1.3.1 under its public number;
the 1.x numbers below are the development history.

### Changed
- Version 2026.1 (was 1.3.1). The C API keeps its own version (1.1), which changes only with
  its binary interface.
- Container images are tagged with the release number taken from the git tag (`2026.1`) and
  `latest`.

## [1.3.1] - 2026-11-14 - Builds on Windows (MSVC) and Ubuntu 22.04; container image

### Fixed
- Windows (MSVC): plugin anchors have C linkage and are declared at file scope; before, MSVC
  gave block-scope declarations a different linkage from their definitions (unresolved externals).
- Linux: static libyaml and zlib are linked only when the whole archive is position-independent;
  otherwise the shared libraries (Ubuntu 22.04's archives cannot go into the C API shared library).
- Clang 14: no structured binding captured in a lambda (benchmark runner).
- Windows checkouts keep LF line endings (`.gitattributes`), so the golden hash files and
  examples compare byte for byte.

### Added
- Container image of the command-line program and C API (`docker/Dockerfile`), published to
  GitHub Packages as `ghcr.io/earthscitech/stratonix` when a release is published.
- Build and test presets for `linux-clang-release` and `linux-gcc-debug`.

## [1.3.0] - 2026-11-14 - Summary tables and faults that end inside the model

### Added
- Section-sheet summary table with the columns `quantity,value,basis` (was `key,value`): every
  key number with its basis; `basis` takes placeholders for the location and block letters.
- Twelve key-number kinds: `text`, `completion`, `vertical_exaggeration`, `fold_relief`,
  `limb_dip`, `fault_dip`, `fault_tip_units`, `fault_cutoff_position`, `fault_cutoff_depths`,
  `fault_overlap`, `throw_ratio`, `fault_gap`. Key numbers can be kept off the sheet
  (`on_sheet: false`); the heading is `key_numbers_title` (default "Key numbers").
- Tests S4 (every new kind against an independent calculation) and L4 (a layer-rigid fault
  shorter than the model, throw tapering to zero at its ends).

### Changed
- The sheet draws its key numbers right-aligned in the bottom-right corner under "Key numbers"
  (no file name); notes, if any, go under the legend.
- Layer-rigid faults that end inside the model: the build note now says whether the block offset
  dies out (strike profile tapering to zero) or stops on a line that is not a fault (no taper).

## [1.2.0] - 2026-11-14 - Section sheets and layer-rigid faults (application model reference)

### Added
- Hanging wall `layer_rigid`: every layer moves as a rigid slab by the throw where it meets the
  fault, faults acting oldest first on the displaced geometry. Restoration solves for the
  material's level; each fault tabulates where every level meets its plane. Build refuses throws
  that change faster than the layers thicken, and notes layer-rigid faults that end inside the
  model along strike.
- Tip rules can read their level on the unfaulted stratigraphy (`stratigraphy: unfaulted`).
- Well completions; unit display labels (UTF-8); units `top: model_top` / `base: model_base`
  that name the outer units (role, colour, label).
- Section sheets (`outputs.section_sheets`): main and detail panels with sharp per-block fills,
  unit labels, leader / fault-level / completion annotations, legend by role, computed key numbers
  (eight kinds) with a CSV, notes; DejaVu Sans text with built-in metrics.
- Rules W4 (completion order), O1 (sheet references), O2 (sheet windows); F1 refuses a
  within-unit tip in an outer unit. Worked example 6 (`layered_faults_sheet.yaml`); test_sheet.

## [1.1.1] - 2026-11-14 - Figure fixes found on a 23-horizon model (Prompt 12)

### Fixed
- Legends with many entries (more than fit one column above the key-numbers box) are set two to a
  row in a smaller font, so the key-numbers box is no longer pushed past the footer.
- Legend groups keep stratigraphic order (order of first appearance) instead of alphabetical order;
  units without a role stay last.
- 3D views: the see-through opacity of shallower horizons now falls with their number so that at
  least 20 % of the light from the faults and the deepest horizon passes through all of them
  (opacity = min(0.4, 1 - 0.2^(1/n))). With 22 shallower horizons the faults were invisible.
  Golden hashes of the two 3D figures in the synthetic package are updated for this change.

## [1.1.0] - 2026-11-13 - Opening v2: data-conditioned implicit builder (Prompt 14)

### Added
- Structure builder `implicit-rbf`: one stratigraphic scalar field interpolated by Hermite radial
  basis functions (cubic kernel, linear drift) from surface points, orientations (tangent
  constraints: direction only) and control-well tops, with a vertical stretch for anisotropy;
  surfaces extracted as level sets in the restored frame; faults from the v1 fault network, data
  restored through it until no datum moves by more than 1 cm. Faults may be given by sticks
  (plane fitted to the stick points). The model passes the model-interface suite and every v1
  command (build, section, export, package, suite) works on it unchanged.
- Misfit at every data point (`data_misfit.csv`; `data/data_misfit.csv` in exports) with the
  evidence class of its input; provenance of every input in export and package READMEs.
- Dense solvers in core: reference Gaussian elimination and a blocked, parallel LU with parity
  tests (identical for any thread count); 3 x 3 symmetric eigen-solver.
- Importers `csv_points` and `csv_orientations` (GemPy layout); description section `implicit`
  (rules I1-I3), fault geometry type `sticks` (rule F9); units `m2` and `km2` for closure-area
  targets (an area target could not be written before: no area unit existed).
- `examples/implicit_from_samples.yaml` with data sampled from the synthetic parametric example;
  tests J1-J5 and command-line tests on the implicit model. Method note STX-TN-04.

### Fixed
- Imported surfaces and isochores hold their edge value outside their grid
  (`Grid2D::sample_clamped`); before, fault-tip resolution near the domain edge met undefined
  values and stopped the build.

## [1.0.0] - 2026-11-13 - Release 1.0 (Prompt 11)

### Added
- C API 1.1 (additive to 1.0): horizon grids (faulted with gaps, or per block), export and package
  implemented; `stx_status_name`, `stx_model_fault_name`; every status code documented in
  `stratonix_c.h`. Shared library `stratonix_c` (SONAME 1). C example
  `capi/examples/stratonix_example.c` built and run as a test; `capi_test` covers build, evaluate,
  surfaces, export, package and error codes.
- Worked examples `examples/one_fault.yaml` and `examples/dome_blind_fault.yaml` (built as tests).
- Documentation: user guide, developer guide, roadmap v2-v5, API reference generated from the
  header comments (`tools/gen_api_reference.py`; `docs/Doxyfile` for Doxygen), `tools/build_docs.py`.
- Continuous integration: Windows packages install the vcpkg DLLs next to the program; a release
  job publishes the Windows installer and zip and the Linux archive with `SHA256SUMS.txt` on a tag.

### Release artefacts
- Linux: `stratonix-1.0.0-Linux-x86_64.tar.gz` and `.zip` with SHA-256, built here.
- Windows installer and portable zip: built by the CI release job (no Windows host here).

## [0.10.0] - 2026-11-13 - Delivery package (Prompt 10)

### Added
- `stratonix package <description> -o <folder> [--config package.yaml] [--zip]`: a self-contained
  delivery folder with README (model and version, DESIGN or interpreted status, coordinate system,
  vertical datum, z convention, units, grid spacing, horizons, units and faults, evidence classes in
  plain words, assumptions, known limitations, terms of use, contact), `parameters.csv` (every
  parameter with value, unit, evidence class, plain-words meaning and source), checks report,
  summary table, the model description, exports in the chosen formats, figures, a portable
  `manifest.json` with SHA-256 of every file, and optionally a deterministic zip.
- Inputs and their sharing status are listed first; an input with status `unknown` stops the
  command before anything is written. A failed check stops it too.
- Identifier scan: built-in patterns (register identifiers, work-breakdown codes, internal note
  identifiers, absolute local paths) plus configurable regular expressions are searched in every
  text file, every file name and the package folder name; internal labels are translated at the
  boundary first (configurable map). A package with a hit is renamed `<folder>_REJECTED_SCAN` with
  `SCAN_FAILED.txt` and no zip.
- Portable manifests (no compiler or platform), so the same package differs between machines only
  by the manifest timestamp; golden SHA-256 of every text file of the synthetic package
  (`tests/data/package_synthetic_sha256.txt`).
- Tests (`test_package`): the example packages and verifies; a contaminated description fails the
  scan and passes once translated; unknown sharing status is refused; two runs (1 and all threads)
  are identical apart from the manifest timestamp; configuration file parsing.
- `docs/package_config.md`.

### Fixed
- `stratonix verify manifest.json` with a relative path.

### Waiting for the model owner
- Terms-of-use text and the list of project codes to ban: packages are marked DRAFT until terms
  are supplied.

## [0.9.0] - 2026-11-13 - Interoperability (Prompt 9)

### Added
- Exporters: `vtk` (VTU surfaces with depth or displacement, wells as polylines, VTI voxel units
  and blocks, PVD collection, ParaView Python state with vertical exaggeration), `obj`, `stl`,
  `csv` (nodes with elevation, depth and block; XYZ; well tops), `geojson` (domain, fault polygons,
  wells; model coordinates, flagged as not WGS 84), `gempy` and `loopstructural` (interface points,
  orientations and fault data sampled from the model away from fault gaps).
- GOCAD TSurf now carries the coordinate-system name and a vertex property (`displacement` on
  faults, `depth` on horizons).
- Importers: `xyz_points`, `irap_lines`, `petrel_points` (grouped into sticks), `gocad_tsurf`,
  `well_tops` (grids: `irap_ascii`, `zmap`, `xyz` as before).
- Tests: `test_interop` round trips for every exporter and importer; GemPy and LoopStructural
  points lie on the model's horizons and faults; `tests/tools/check_neutral_set.py` checks the
  neutral files independently; `tests/tools/crosscheck_implicit.py` rebuilds the horizons from
  the LoopStructural set (LoopStructural when installed, otherwise a SciPy RBF substitute) and
  reports depth differences near and away from faults (see STX-TN-03).

### Not done here
- RESQML 2.0.1 (FESAPI and HDF5 cannot be built without network): deferred.
- ParaView, VTK and LoopStructural are not installable here: files checked with own parsers,
  cross-check run with the substitute interpolator.

## [0.8.0] - 2026-11-13 - Petrel export set (Prompt 8)

### Added
- Exporter plugins (`stratonix plugins` lists them): `irap_ascii` (faulted horizons with fault
  gaps; per-block surfaces for horizons a fault offsets), `zmap` (faulted horizons),
  `fault_polygons_irap` (per horizon, IRAP classic lines), `fault_sticks_irap`, `petrel_points`
  (stick vertices with Fault and Stick attributes), `gocad_tsurf` (fault planes clipped to the tip
  line; faulted horizons), `well_heads` (and paths of deviated wells), `well_tops`. The set name
  `petrel` selects all of them.
- Writers and readers for IRAP classic lines, GOCAD TSurf, Petrel points with attributes, well
  heads and well tops (IRAP and ZMAP+ grids already had both).
- `stratonix export <description> -o <folder> --formats petrel [--grid-spacing m]`; `build` writes
  the description's export list into `exports/` when every check passes. Every export folder has a
  `README.txt`: model, evidence basis, coordinate system, vertical datum, units, z convention,
  grid geometry, undefined values, each file with its Petrel import option, block codes.
- Tests: round trips against the model for every format (grids within 0.5e-4 m with identical gaps,
  sticks and TSurf vertices on the fault within 0.01 m, tops on their horizons); determinism under
  a decimal-comma locale; LF only, ASCII only; golden SHA-256 of the whole synthetic set
  (`tests/data/petrel_synthetic_sha256.txt`, version string normalised) so any platform that
  writes different bytes fails; `tests/tools/check_petrel_set.py` cross-checks the formats
  independently (IRAP against ZMAP+, TSurf against IRAP, sticks against planes, every grid node
  inside a fault polygon is a gap and every gap lies at a polygon, tops against grids).
- `docs/format_samples/petrel_synthetic_250m`: a small export to inspect by eye.
- Petrel import checklist: STX-TN-02 (project outputs).

### Not done here
- xtgeo is not installable here (no network); the independent check uses own Python parsers.
- Byte identity with Windows is enforced by the golden-hash test but has not been run on Windows.
- Import into Petrel not yet run (checklist ready; Prompt 13).

## [0.7.0] - 2026-11-13 - Figures (Prompt 7)

### Added
- Figures layer (`stratonix_figures`, level 5): a display list drawn to SVG by Stratonix itself
  (text kept as text) and rasterised with Cairo to PNG (300 dpi, pHYs) and TIFF (300 dpi, LZW,
  RGB, no alpha, own encoder); PPTX written by Stratonix (one 16:9 slide per figure with title,
  picture, caption and speaker notes) plus a deck of the whole set.
- Sections along any polyline (unit fills per fault block without seams, fault traces between
  tips, wells and tops within 300 m, optional detail panel, legend grouped by role, key-numbers box
  from the summary table, marked bends); maps per horizon (depth shading and contours, fault gaps
  drawn where the model has them, cut-off polygons, wells, closure outline, crest and spill point);
  3D views at two camera presets with vertical exaggeration (software renderer, see-through
  shallower horizons); fence diagram through the wells with tops and a depth scale.
- Every figure carries a footer with coordinate system, vertical datum and evidence basis
  (DESIGN models are also stamped "DESIGN MODEL - not an interpretation"); names follow
  `STX_<model>_v<version>_<kind>_<name>`.
- `stratonix build` writes `figures/` and `summary_table.csv`; `stratonix section` draws one
  section by name or along `--line x1,y1;x2,y2;...`.
- Tests: encoders (PNG pHYs, TIFF LZW round trip, PPTX parts), figure set of the example;
  `tests/tools/check_figures.py` checks every figure independently (Pillow, tifffile,
  python-pptx); `cli_build_example` requires the example to build with every check passing.

### Fixed
- Fault restoration: when the throw sits on the profile's plateau the root of the restoration
  equation is at the end of the bracket, and rounding could give it the wrong sign there, so the
  restoration fell back to the throw at the present position. Ends within 1e-9 of zero are now
  taken as the root. This made check C4 fail at five strike positions of F2 in the example.

### Added (validation)
- Build refuses a fault whose throw changes by 1 m or more per metre of slip (the wall would
  overlap itself and the model would not be unique); a note is written above 0.8.

### Not done here
- VTK is not available in the build environment; 3D views use Stratonix's own renderer.
- Windows rendering not run (no Windows host); SVG is platform independent, rasters depend on the
  fonts Cairo finds.

## [0.6.0] - 2026-11-13 - Performance: optimised kernels and parity (Prompt 6)

### Added
- Optimised kernels behind the reference ones, selected by `set_optimised_kernels()`
  (`--reference-kernels`, `bench --mode reference|optimised|both`): structure terms shared across
  horizons; per-block and faulted horizon grids by Illinois iteration seeded from a coarse grid;
  cut-off lines by Illinois on the bisection bracket; column-wise voxel grids.
- Parity tests K1-K5 (`test_parity`): point evaluation bitwise equal and identical for 1, 3 and
  8 threads; grids within 1e-6 m with identical gap masks; cut-off lines within 1e-4 m; voxel
  grids identical. Edge cases: points on fault planes, at tips, on horizons, outside the domain.
- `docs/performance_and_threading.md`: kernels, determinism and thread-safety rules.

### Measured (synthetic production model, 40 x 40 km, ten faults, 2 threads, GCC 13, Linux)
| Spacing | Reference full build + checks | Optimised | Speed-up | Peak memory |
|---|---|---|---|---|
| 100 m | 165.3 s | 7.3 s | 22.6x | 110 MB |
| 50 m | 465.6 s | 14.8 s | 31.5x | 144 MB |
| 25 m | not run (reference) | 32.9 s | - | 414 MB |

Before this release (0.5.0, optimised path of that time) the 50 m build took 32.6 s.
Windows timings: pending the CI runner (no Windows host in the build environment).

## [0.5.0] - 2026-11-13 - Evaluation and representations (Prompt 5)

### Added
- Horizon meshes from grids (no triangles across gaps); fault meshes checked for degenerate and
  non-manifold triangles; fault sticks.
- Tests: faulted and per-block surfaces lie on their horizons in the blocks they report; voxel
  grid agrees with per-block surfaces; well tops on vertical and deviated wells; sections are
  slices of the 3D model; contours; mesh quality.
- `stratonix bench`: full build and kernel timings with peak memory on the synthetic
  40 x 40 km, ten-fault production model (`--write-model` writes its description).
- Bracketed root finding (Illinois) shared by the engines; tip tables resolved in parallel.

### Changed
- Cut-off lines: bracketing segments must lie in one block and on the intended wall, so a cut-off
  is never interpolated across another fault.
- Check C4 measures throw in the fault's own frame (younger faults undone), where the fault is a
  plane, so faults cut by younger faults are measured correctly.

### Measured
- 40 x 40 km at 50 m, ten faults, 2 threads (GCC 13, Linux): full build and checks 32.6 s,
  peak memory 139 MB; faulted grids of six horizons (801 x 801) 8.3 s.

## [0.4.0] - 2026-11-13 - Fault framework and kinematics (Prompt 4)

### Added
- Fault network as its own object: planar faults by point/strike/dip or trace/dip; tips by
  horizon-relative rules (horizon + offset, fraction through a unit, depth, free); along-strike
  length with rectangular or elliptical tip line; throw profiles (sine, flat-topped, elliptical,
  linear) down dip and along strike.
- Kinematics plugins (dip_slip, vertical_offset) and hanging-wall field plugins (rigid, decay,
  linear_between_faults); ages, abutting, and the frame rule (fixed well or point).
- Representations: fault surfaces clipped to the tip line, fault sticks, hanging-wall and
  footwall cut-off lines refined by bisection, throw tables.
- Checks C3 (no offset outside tips), C4 (throw equals profile), C6 (top/base unoffset),
  C7 (faults in domain, mesh quality), C8 (fault intersections resolved).
- Benchmarks: constant-throw fault, blind fault, two faults with different extents, intersecting
  faults with abutting, tip inside a unit; dip-slip versus vertical offset comparison.
- Prototype regression harness (skipped until the reference tables are supplied).

### Changed (found while testing)
- The throw profile is read at the restored position of the material, at the fault point of the
  same elevation; restoration solves a bracketed 1D equation per fault. Before, a rigid hanging
  wall moved material above a blind fault's upper tip, and the throw at a horizon depended on
  which block the frame held fixed.
- Tips of a younger fault are resolved on the stratigraphy already displaced by older faults.
- Synthetic example: F1 made truly blind (lower tip inside Unit_D); closure with sealing faults.

## [0.3.0] - 2026-11-13 - Structure engine (Prompt 3)

Delivered in the same commit as 0.4.0.

### Added
- Parametric structure builder: stratigraphy from a reference well or point (tops or
  thicknesses); fold primitives (anticline, dome, syncline, basin) with axis azimuth, plunge,
  half-length, limb half-widths, radii, rim synclines; relief per horizon by anchors; flat or
  conformable base; imported surfaces (IRAP classic ASCII, ZMAP+, regular XYZ) and isochore
  stacking; control wells honoured by construction or by a reported correction field.
- Grid importers; horizon grids per block and faulted with gaps; well intersections; closure
  analysis (crest, spill point, closure area); contours.
- Checks C1 (thickness), C2 (crossing), C5 (wells), C9 (closure against targets, reported, never
  tuned); checks report (text and CSV); build fails when a check fails.
- Benchmarks: flat layers, symmetric dome with known closure, asymmetric anticline with known limb
  dips, second control well, imported surface with isochore, closure targets.

## [0.2.0] - 2026-11-13 - Core (Prompt 2)

### Added
- CMake project with one target per architectural layer and a configure-time layer check.
- Core: geometry, regular grids, triangulated meshes, units, CRS record, SHA-256,
  locale-independent number formatting, deterministic `parallel_for`, build information.
- Model descriptions: YAML/JSON reader (libyaml), JSON Schema v1 (embedded), validator,
  migration hook, typed description with evidence class on every parameter, semantic rules
  (E1, U1, S1-S4, F1-F8, W1-W2, R1-R2) with messages naming the field and the rule.
- Model interface (`Model`), flat-layers reference model, interface conformance suite (S1-S9).
- Plugin registry with compile-time self-registration; plugin C ABI header for later.
- Command line: validate, build, plugins, suite, verify, schema, version (section, export,
  package, bench reserved for later stages).
- Run manifest (inputs with SHA-256, resolved description, version, commit, compiler, platform,
  timestamp).
- C API (`stratonix_c.h`) with a C test.
- CI workflow (Windows MSVC + vcpkg, Linux GCC/Clang/sanitisers), CPack zip and NSIS installer.

### Known limitations
- Windows builds are defined in CI but were not run in the build environment (no network, no MSVC).
- The vcpkg baseline is to be pinned on the first networked CI run.
