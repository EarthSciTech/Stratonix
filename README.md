# Stratonix

Stratonix is a general 2D/3D geomodelling toolkit written in C++. It builds structural models
(horizons and fault planes) from a parametric design, checks them, and exports them in formats
other software can load, Petrel first.

Release 2026.5 opens version 5 with a one-dimensional mechanical earth model (1D MEM) along one
or several wells, from their logs: overburden, pore pressure (hydrostatic, Eaton, Bowers), static
elastic properties, rock strength per unit, poroelastic horizontal stresses with tectonic strains
fitted to leak-off, minifrac and DFIT tests and SHmax estimates (jointly over several wells), and
the mud-weight window of the inclined hole (Mohr-Coulomb, Mogi-Coulomb or Modified Lade collapse,
planes of weakness, tensile breakdown, kick and losses), checked against the calibration data and
the drilling record (checks C41 to C43). Depletion and injection change the stresses along a
stress path; the window after the change and the slip of fracture sets follow (C44). MEM
parameters can be sampled in the Monte Carlo ensemble, which gives P10, P50 and P90 of the window.
The MEM's stress profile can drive the 3D stress field, so the faults' slip and dilation
tendencies rest on a calibrated well. Cross-checked against Techlog on Utah FORGE well 58-32
(within 0.001 ppg). Three examples: a synthetic well with known answers, two wells with an
injection and an ensemble, and Utah FORGE well 58-32 from public data.

Maintenance release 2026.5.2 completes the cut-off lines and fault polygons: a horizon that meets a
fault close to its tip line is no longer missed. It also adds the export `fault_horizon_lines`
(where each fault cuts each horizon, on both walls), segmented scale bars on sheets, sections, maps
and 3D views, section-sheet key numbers for fault strike, position and length, and `fit: taller`
for deep sections. Horizons and grids are unchanged.

Maintenance release 2026.5.1 fixes the fault surfaces of finite faults: they now end on their tip
lines at the ends of the fault, with no spiky corners or sliver triangles, in the TSurf and VTK
exports, the fault sticks, the 3D views and the fault-plane figures. Horizons and grids are
unchanged.

Release 2026.4 (version 4) added:

- a geological engine: discrete implicit fields with free horizon values, fold frames, fault
  displacement fields, Bayesian conditioning with posterior ensembles, geological-time
  coordinates and topology checks, gravity and magnetics;
- geological completeness: salt sheets, sills, dykes and injectites, fault systems (polygonal
  networks, flower structures, duplexes), clinoforms, channel belts and lobes, volumetric
  restoration and backstripping, fractures, heat and pressure through time;
- real data: LAS and DLIS logs, deviation surveys, ages and well correlation, SEG-Y and
  interpretation in time with its depth conversion, coordinate transformations, geological maps,
  interpretation uncertainty in ensembles, RESQML in the release packages;
- properties, uncertainty and scale: geostatistics in geological time conditioned to wells,
  grids that follow fault traces, total-effect sensitivity, caching, and Python bindings
  (a wheel for Windows and Linux attached to each release).

Maintenance release 2026.4.1 made builds with many faults several times faster (fault surfaces
computed once per build and shared), cut the memory a grid needs to about 150 bytes per cell,
and fixed the Python bindings when NumPy is loaded first.

Release 2026.3 (version 3) added:

- models conditioned to data: a large-data implicit solver, one field per stratigraphic series,
  fault throws and profiles estimated from data, per-point data uncertainty, and parametric
  models fitted to wells and picks with stated uncertainties;
- grids and properties: corner-point grids conforming to faults and horizons, tetrahedral
  grids, zones, facies, compaction porosity, labelled transforms, fault transmissibility
  multipliers, exported as GRDECL, VTK and RESQML;
- uncertainty: distributions and scenarios on any labelled parameter, seeded ensembles,
  statistics, sensitivity and probability maps.

Release 2026.2 (version 2) added:

- fault systems: listric, ramp-flat and curved faults, splays, relays, drag, and oblique and
  strike-slip movement;
- fault-related folding: trishear, fault-bend and detachment folds;
- stratigraphic architecture: unconformities, onlap, clinoforms, isochores and growth strata;
- salt bodies and compaction;
- a deformation history with sequential restoration;
- faults as rock: Allan diagrams, shale gouge ratio, clay smear, seal capacity, slip and
  dilation tendency, and horizon curvature with fracture trends.

Next come applications (v5: petroleum, CO2 and hydrogen storage, geothermal, groundwater) and the
platform (v6: browser viewer, desktop application, Petrel plug-in).

- Library: `libstratonix` (namespace `stratonix`), one static library per layer.
- Program: `stratonix` (`stratonix.exe` on Windows).
- C API: `stratonix_c.h` (shared library `stratonix_c`).

## Quick start

```
stratonix validate examples/synthetic_fold_two_faults.yaml
stratonix build    examples/synthetic_fold_two_faults.yaml -o out/synthetic_v1
stratonix section  examples/synthetic_fold_two_faults.yaml -o out/line_1 --line "500,500;4000,3000;7500,5500"
stratonix bench    --spacing 100,50 --mode both -o out/bench
stratonix plugins
stratonix version
```

`build` writes the model summary, the checks report, a summary table, a manifest with SHA-256
checksums and, when every check passes, the figure set (sections, maps per horizon, two 3D views,
a fence diagram) in SVG, PNG and TIFF at 300 dpi and PPTX. Nothing is drawn or exported when a
check fails.

A model description is YAML (or JSON). Every numeric parameter carries a value, a unit, an
evidence class and a source, in full or compact form:

```yaml
throw_max: {value: 60, unit: m, evidence: assumed, source: "design case 2"}
throw_max: "60 m | assumed | design case 2"
```

Evidence classes: measured, interpreted, calibrated, upscaled, literature_derived, assumed,
user_instruction. A description with an unlabelled parameter is refused. Design models are
labelled DESIGN in every exported file.

## Documentation

- `docs/user_guide.md`: installing, writing a description (worked examples, and every version 2
  feature in sections 2.6 to 2.11), running, reading the checks report, exporting and packaging,
  known limitations. `examples/` holds 53 worked descriptions.
- `docs/developer_guide.md`: architecture, model interface and suite, build, adding plugins.
- `docs/api_reference.md` (generated from the headers; `doxygen docs/Doxyfile` for HTML).
- `docs/roadmap.md`: v4 to v6, and what v1, v2 and v3 taught. `docs/performance_and_threading.md`, `docs/package_config.md`.
- C API: `capi/include/stratonix_c.h`, example `capi/examples/stratonix_example.c`.

## Building

Linux (system packages):

```
sudo apt-get install cmake ninja-build g++ libyaml-dev libcairo2-dev zlib1g-dev
cmake --preset linux-gcc-release
cmake --build build/linux-gcc-release
ctest --test-dir build/linux-gcc-release
```

Windows (Visual Studio 2022 and vcpkg):

```
set VCPKG_ROOT=C:\vcpkg
cmake --preset windows-msvc-release
cmake --build build/windows-msvc-release --config Release
ctest --test-dir build/windows-msvc-release -C Release
cd build/windows-msvc-release && cpack -C Release
```

Options: `STRATONIX_WITH_CAIRO` (PNG/TIFF figures, default ON), `STRATONIX_WITH_PROJ`
(reprojection, default OFF), `STRATONIX_SANITIZE` (address/UB sanitisers).

## Layout

| Folder | Contents |
|---|---|
| `include/stratonix/` | public headers, one folder per layer |
| `src/` | one folder and one CMake target per layer |
| `apps/stratonix/` | command-line program |
| `capi/` | C API, header and C test |
| `tests/` | unit, interface-suite, regression, parity and round-trip tests |
| `benchmarks/` | timing benchmarks |
| `examples/` | synthetic descriptions only (`broken/` holds deliberately invalid ones) |
| `schema/` | JSON Schema of model descriptions |
| `tools/` | external test tools (Python), not part of the product |
| `docs/` | Doxygen configuration and developer notes |

See `CONTRIBUTING.md` for how to add a plugin or an optimised kernel, and the design
specification STX-TN-01 for the architecture.

## Container image

```
docker run --rm -v "$PWD:/work" ghcr.io/earthscitech/stratonix:latest validate model.yaml
docker run --rm -v "$PWD:/work" ghcr.io/earthscitech/stratonix:latest build model.yaml -o out
```

Windows installer, portable zip and Linux archive: see the Releases page.

Optional components. From 2026.4 the Windows and Linux release packages include the RESQML 2.0.1
grid exporter (FESAPI, Apache 2.0), coordinate transformations (PROJ) and GeoPackage maps
(SQLite); LAS, DLIS and SEG-Y readers are always built in. Each package lists what it includes
in `share/doc/stratonix/COMPONENTS.txt`, and `stratonix version` prints the same list. On Linux
the RESQML exporter and PROJ use the system's HDF5, minizip and PROJ libraries (Ubuntu 22.04:
`sudo apt install libhdf5-103-1 libminizip1 libproj22`). Builds from source include these components only
when configured with `STRATONIX_WITH_FESAPI`, `STRATONIX_WITH_PROJ` and SQLite found.

## Licence

MIT, see `LICENSE`. Third-party components and their licences are listed in `THIRD_PARTY.md`.

## Developer

Amirsaman Rezaeyan

## Citation

How to cite:

Amirsaman Rezaeyan, 2026, Stratonix v.2026.5.2. https://github.com/EarthSciTech/Stratonix
