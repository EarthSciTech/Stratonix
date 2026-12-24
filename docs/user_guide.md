---
title: Stratonix user guide
doc_id: STX-UG
version: 5.1
date: 2026-11-28
---

# Stratonix user guide

Stratonix builds parametric structural models (horizons and faults in 2D sections and 3D), checks
them, draws them and exports them for other software, Petrel first. It builds **design** models:
every number in a model is stated in its description with a unit, an evidence class and a source,
and Stratonix refuses a description where one is missing.

What each release added, and where this guide describes it:

- 2026.2 (version 2): curved faults and fault systems, folding mechanisms, stratigraphic
  architecture, salt and compaction, deformation history and restoration, faults as rock with
  the stress field (sections 2.6 to 2.11).
- 2026.3 (version 3): models conditioned to data, grids and properties, uncertainty and
  ensembles (sections 2.12 to 2.14).
- 2026.4 (version 4): the geological engine, geological completeness, real data, properties,
  uncertainty and scale (sections 2.15 to 2.26).
- 2026.4.1: faster builds of models with many faults and less memory per grid cell
  (section 2.26), with identical outputs.
- 2026.5: the one-dimensional mechanical earth model along a well, the mud-weight window, and
  the MEM's stresses driving the 3D stress field (section 2.27).

A description written for an earlier release builds unchanged.

# 1. Installing

## 1.1 Windows

Two forms are produced by the release build on Windows (MSVC):

- **Installer** `stratonix-1.0.0-Windows-AMD64.exe` (NSIS). Run it, accept the licence, choose a
  folder (default `C:\Program Files\Stratonix`) and choose to add Stratonix to the PATH if you
  want to run `stratonix` from any command prompt. Uninstall from Windows Settings, Apps.
- **Portable zip** `stratonix-1.0.0-Windows-AMD64.zip`. Unzip anywhere; run `bin\stratonix.exe`.
  Nothing is written outside that folder.

Check the download against `SHA256SUMS.txt` before installing:
`certutil -hashfile stratonix-1.0.0-Windows-AMD64.exe SHA256`.

Then open a command prompt and run `stratonix version`.

## 1.2 Linux

Unpack `stratonix-1.0.0-Linux-x86_64.tar.gz` anywhere (`tar xzf ...`) and run `bin/stratonix version`.
Check it first with `sha256sum -c SHA256SUMS.txt`. The program needs Cairo (`libcairo2`) for
raster figures; without Cairo it still builds, checks and exports, and writes SVG figures only.

## 1.3 From source

```
cmake --preset linux-gcc-release        # or windows-msvc-release
cmake --build --preset linux-gcc-release
ctest --preset linux-gcc-release
```

Dependencies (libyaml, zlib, Cairo) come from vcpkg on Windows and from the system on Linux; see
the developer guide.

# 2. Writing a model description

A description is a YAML file (JSON also works). `stratonix schema` prints the full JSON Schema.
Every numeric parameter is written in full or compact form:

```yaml
throw_max: {value: 60, unit: m, evidence: assumed, source: "design case 2"}
throw_max: "60 m | assumed | design case 2"
```

Evidence classes: `measured`, `interpreted`, `calibrated`, `upscaled`, `literature_derived`,
`assumed`, `user_instruction`. Lists are written `"[3000, 3000] m | ..."`; a flag is
`"true flag | ..."`. Depths in descriptions are positive down; exported files use elevation.
Units: m, km, ft, m2, km2, 1/m, 1/km, deg, rad, fraction, ratio, percent, ordinal, flag, Ma, Pa,
kPa, MPa, bar, psi, MPa/km, kPa/m, bar/m, psi/ft, mD, D; from 2026.4 also kg/m3, g/cm3, mGal,
uGal, m/s2, nT, T and SI (susceptibility).

The sections of a description:

| Section | What it holds |
|---|---|
| `model` | name, version, `status: DESIGN` or `INTERPRETED`, title, contact |
| `crs` | coordinate system name (and EPSG code or WKT when there is one), vertical datum, length unit (m) |
| `domain` | origin, size, depth range and grid spacing of the model box |
| `inputs` | files the model reads (imported surfaces, isochores), each with its **sharing status** (internal, shareable, restricted or unknown) and source |
| `wells` | name, role (`control`, `check`, `planned`), head, optional datum, total depth or survey stations, tops |
| `stratigraphy` | reference (a control well, or a point with depth and thicknesses), horizons top to base, units between them; a horizon may come from an imported grid or an isochore |
| `structure` | regional surface (flat or planar), flat base if wanted, fold primitives (anticline, dome, syncline, basin) with relief per horizon, well-correction range |
| `faults` | per fault: age (order), planar geometry (point, depth, strike, dip, or trace and dip), extent (upper and lower tip rules, strike length, tip-line shape), throw (maximum, profiles down dip and along strike), slip mode, hanging-wall field, abutting |
| `frame` | which block stays fixed: a fixed well or point |
| `checks` | tolerances and closure targets |
| `outputs` | sections, vertical exaggeration, voxel spacing, stick spacing, export formats |
| `bodies` | (2026.4) salt sheets, sills, saucer sills, dykes and sand injectites |
| `geophysics` | (2026.4) unit densities and susceptibilities, background values, inducing field, gravity and magnetic stations |

Run `stratonix validate model.yaml` while you write: it checks the schema and the semantic rules
(evidence on every parameter, units, horizons in order, tips in the right order, wells inside the
domain and so on) and names the field at fault.

## 2.1 Worked example 1: one fault

`examples/one_fault.yaml`: three horizons dipping 2 degrees east, cut by one normal fault that
reaches above the top horizon and below the base. Points to note:

- `regional: {type: planar, dip: ..., dip_azimuth: ...}` tilts the whole stack.
- The fault's tips are placed relative to the stratigraphy: `upper_tip: {rule: horizon, horizon:
  Top_A, offset: "-50 m | ..."}` puts the tip 50 m above Top_A (negative offset is upwards).
- Because the fault cuts the top and base horizons, those horizons carry `intended_offset: true`.
  Without it, check C6 fails ("top horizon unoffset") — the build stops and tells you which flag
  to set. This is deliberate: an offset top or base is usually a mistake.

## 2.2 Worked example 2: two faults with different extents

`examples/synthetic_fold_two_faults.yaml`: an asymmetric anticline with a blind fault F1 (tips
within Unit_B and Unit_D, elliptical tip line, 40 m) and a younger fault F2 reaching H1 (60 m,
rectangular tip line, displacement decaying over 1500 m in the hanging wall). Points to note:

- Ages order the faults; younger faults are restored first, and a younger fault's tips refer to
  the stratigraphy as displaced by older faults.
- `hanging_wall: {type: decay, influence_distance: ...}` lets the displacement die out away from
  the fault; `rigid` moves the whole block.
- `frame: {fixed: {well: W1}}` keeps the block of the control well fixed, so the well tops are
  honoured exactly.
- `checks.closure` reports crest, spill point, closure and area on H2 with faults sealing (an
  assumption, labelled `assumed`).

## 2.3 Worked example 3: a dome with a blind fault

`examples/dome_blind_fault.yaml`: a dome of 150 m relief on H1, decreasing to zero at the flat
base, with a blind fault on its east flank. Points to note:

- The throw profile down dip is `sine`. An `elliptical` dip profile is refused: its throw changes
  infinitely fast at the tips, so the hanging wall would overlap itself (the build names the fault
  and the remedy). Any profile is refused when the throw changes by 1 m or more per metre of slip.
- `faults_seal: "false flag | ..."`: with the fault open, the closure on H2 spills at the fault
  (44.3 m of closure, 5.72 km2) instead of at the dome's own rim.

## 2.4 Data-conditioned models (implicit builder, from 1.1)

`examples/implicit_from_samples.yaml` builds the same anticline from data instead of parameters:
surface points and orientations (CSV with X, Y, Z, surface and, for orientations, G_x, G_y, G_z),
the control-well tops, and fault sticks (`geometry: {type: sticks, input: ..., input_format:
irap_lines}`; tips and throw as in v1). The `implicit` section lists the data inputs and the
interpolation settings (nugget, vertical stretch, surface spacing, maximum restoration passes),
each with unit, evidence and source. The build writes `data_misfit.csv`: the misfit at every data
point with the evidence class of its input; exports and packages carry it and the provenance of
every input. Data are never adjusted to improve the fit. Method and accuracy: the note on the
implicit builder.

## 2.5 Presentation sheets, layer-rigid faults and other 1.2 additions

`examples/layered_faults_sheet.yaml` shows the features added in 1.2:

- **Layer-rigid hanging walls** (`hanging_wall: {type: layer_rigid}`). Every layer of the moving
  block moves as a rigid slab by the throw where that layer meets the fault, so a horizon keeps
  one offset across its whole block, also far from the fault. With `rigid` the throw is read where
  the point's own elevation meets the fault. Faults act in age order (oldest first) on the
  geometry the older ones displaced. Use it for all faults of a model or for none. A fault may end
  inside the model along strike if its strike profile tapers the throw to zero at the ends (for
  example `profile_strike: {type: flat_topped, taper: 0.5}`, a cosine bell over the whole length):
  the block offset then dies out smoothly towards the end. Without a taper (`taper: 0`) the offset
  would stop along a line that is not a fault; the build notes either case.
- **Tips on the unfaulted stratigraphy** (`stratigraphy: unfaulted` in a tip rule). By default a
  younger fault's tip is placed on the stratigraphy as displaced by older faults; `unfaulted`
  places it on the stratigraphy before any faulting.
- **Completions** on wells (`completions: [{name, top, base}]`, depths positive down) are drawn
  on sections and sheets.
- **Unit labels** (`label`, UTF-8, for example "Våle Fm") are used in legends and on panels;
  `top: model_top` or `base: model_base` names the unit above the first or below the last horizon
  so it gets a role, a colour and a label.
- **Section sheets** (`outputs.section_sheets`): one page per section with a main panel at a stated
  vertical exaggeration, an optional detail panel (window and exaggeration), unit labels,
  annotations (`leader` to a horizon, `horizon_at_fault` with the computed depth, `completion`),
  a legend by role, the key numbers Stratonix computes from the model and your notes. Titles take
  placeholders `{units}`, `{surfaces}`, `{faults}`, `{faults_word}`, `{ve}`, and the detail title
  `{s0_km}`, `{s1_km}`; annotation texts take `{value:N}`, `{top:N}`, `{base:N}`.

  **Key numbers and the summary table (1.3).** Each entry of `key_numbers` gives a `kind`, a
  `label` (the quantity) and, optionally, a `basis` (where the number comes from). The sheet's
  summary table `<model>_v<version>_<sheet>_summary.csv` has the columns `quantity,value,basis`
  and lists every entry in order; the sheet draws the entries with `on_sheet` true (the default)
  in its bottom-right corner under the heading `key_numbers_title` (default "Key numbers").
  `decimals` sets the rounding. Kinds:

  | Kind | Value | Needs |
  |---|---|---|
  | `text` | the `value` as given | `value` |
  | `completion` | top-base of a completion (m) | `well`, `completion` |
  | `vertical_exaggeration` | the main panel's exaggeration | - |
  | `fold_relief` | unfaulted horizon: crest elevation minus its elevation at the section `end` | `horizon`, `end` |
  | `limb_dip` | unfaulted horizon: steepest dip between the crest and the section `end` (deg) | `horizon`, `end` |
  | `horizon_at_well` | depth where a well meets a horizon | `horizon`, `well` |
  | `horizon_highest` | shallowest depth of a horizon along the section, after faulting | `horizon` |
  | `block_offset` | how far the block between two faults is down-thrown relative to a well's block | `horizon`, `faults` (2), `well` |
  | `fault_tips` | upper / lower tip depths on the section | `fault` |
  | `fault_tip_units` | labels of the units holding the upper / lower tip | `fault` |
  | `fault_dip` | dip and dip direction, e.g. "60 deg towards north" | `fault` |
  | `fault_throw` | vertical throw at a horizon | `fault`, `horizon` |
  | `fault_cutoff_position` | where a horizon meets the fault on one `side`, as `coordinate` x, y or distance | `fault`, `horizon` |
  | `fault_cutoff_depths` | footwall / hanging-wall cut-off depths of a horizon | `fault`, `horizon` |
  | `fault_overlap` | 1 - throw / unit thickness at the fault | `fault`, `horizon`, `unit` |
  | `throw_ratio` | throw / thickness between horizons `from` and `to` at the fault | `fault`, `horizon`, `from`, `to` |
  | `fault_gap` | horizontal gap from the first fault's lower tip to the second fault | `faults` (2) |
  | `well_fault_distance` | horizontal distances from a well to faults at a level in a unit (`fraction` 0 top, 0.5 mid, 1 base) on the unfaulted stratigraphy | `well`, `faults`, `unit` |
  | `block_highest_at_fault` | a well's block: horizon depth where it meets a fault | `well`, `fault`, `horizon` |
  | `relief_to_end` | a well's block: horizon relief from that fault to the section `end` | `well`, `fault`, `horizon` |
  | `fault_strike` | strike by the right-hand rule and its trend, e.g. "270° (E-W)" | `fault` |
  | `fault_position` | the fault's reference point: "X ..., Y ... at ... m" (depth TVDSS) | `fault` |
  | `fault_length` | length along strike and its ends, e.g. "5000 m, X 17500–22500" ("through the model" without a length) | `fault` |
  | `fault_geometry` | strike / position / length in one entry | `fault` |

  Thickness at a fault (`fault_overlap`, `throw_ratio`) is the vertical distance between the two
  horizons' cut-offs on the fault's footwall: the interval the fault cuts. Blocks are lettered A,
  B, ... in the order they hold the key's horizon along the section. A `basis` may use
  placeholders: `{x}`, `{y}`, `{s}` (location of the value, with `:N` decimals), `{block}`,
  `{fw_block}`, `{hw_block}`. The sheet is written in the four figure formats beside its summary
  table; text is set in DejaVu Sans (if the font is not installed the system substitutes another
  sans-serif font). Notes, if any, are drawn under the legend.

  **Scale bars.** Each sheet panel carries segmented scale bars in a corner: a horizontal bar and
  a vertical bar joined at 0, each 1, 2, 2.5 or 5 x 10^k m long, so both directions can be read at
  the panel's vertical exaggeration. `scale_bar` on `main` or `detail` chooses the corner
  (`bottom_left`, the default, `bottom_right`, `top_left`, `top_right`) or `none`. Section figures
  carry the same pair in the bottom-left corner of the panel with the exaggeration noted, maps a
  horizontal bar, and 3D views bars along the two horizontal model axes and the vertical at the
  corner nearest the viewer (the views are orthographic, so a bar parallel to an axis is a true
  scale for that axis).
`fit` on `main` decides what happens when the main panel at its exaggeration is taller than the
page allows: `narrower` (the default) keeps the page and narrows the panel; `taller` keeps the
panel's full width and makes the page taller, moving the detail panel and key numbers down.

## 2.6 Curved faults and fault systems (2026.2)

- **Geometry.** `geometry.type` is `planar`, `listric` (`dip` at the reference depth flattening to
  `detachment_depth`), `ramp_flat` (flats and ramps from a `profile`) or `sticks` (a curved
  surface interpolated through fault sticks from `input`). `trace` gives a curved surface trace.
- **Slip.** `slip_mode` is `dip_slip`, `vertical_offset`, `oblique` (with `rake`) or
  `strike_slip`. `throw.sense` is `normal`, `reverse`, `left_lateral` or `right_lateral`.
- **Hanging-wall fields.** Beside `rigid`, `decay`, `linear_between_faults` and `layer_rigid`:
  - `vertical_shear` and `inclined_shear` (`shear_angle`, `shear_sense`), for rollover on
    listric faults;
  - `fault_parallel_flow`, for ramp-flat faults.
- **Fault systems.**
  - `abuts: {fault, side, transfer}` ends a fault against another; with `transfer` the throw
    passes across the branch line (splays).
  - `relay: {fault, breached}` hands throw to an overlapping fault across a relay ramp.
  - `drag: {type, fraction, width}` bends the beds next to the fault.
- **Checks.** C10 (displacement-length scaling, a warning) and C11 (throw continuous across
  branch lines and relays).

Examples: `listric_rollover`, `fault_system_relay_splay`, `thrust_repeated_section`,
`strike_slip_offset`, `oblique_fault`.

## 2.7 Folding mechanisms (2026.2)

- **Trishear fault-propagation folds** (`fold: {type: trishear, apical_angle,
  propagation_slip_ratio}` on a fault). The beds ahead of the tip fold in a triangular zone.
- **Fault-bend folds** come from `ramp_flat` faults with `fault_parallel_flow` hanging walls.
- **Detachment folds** (`type: detachment_fold`, with `shortening` above a `detachment` horizon).
  Their relief comes from area balance.
- **Fold primitives.**
  - `mechanics`: `parallel` (constant bed thickness) or `similar`.
  - `array: {count, step_along, step_across}`: en echelon fold trains.
  - `growth: {onset, end}`: folds that grew during deposition.
- **Check.** C12 (area conserved by the fold kinematics).

Examples: `trishear_fold`, `fault_bend_fold`, `detachment_folds`.

## 2.8 Stratigraphic architecture (2026.2)

- **Series** (`stratigraphy.series`) group horizons. Each series' `base` is `conformable`,
  `erosional` (truncates older series: unconformities) or `onlap` (younger beds end against it).
  `tilt: {dip, azimuth}` tilts a series before the younger ones are laid on it.
- **Clinoforms** (`clinoforms: {profile, height, width, direction, first_break, progradation}`;
  since 2026.4 also `profile: tangential` and `trajectory`, below)
  build prograding sigmoidal or oblique surfaces that downlap and toplap.
- **Isochores** (`isochore: {from, thickness, trend}`) place a horizon by its thickness from
  another, with a `linear` or `radial` trend; the thickness never goes below zero (pinch-out).
- **Growth strata.** `growth: {onset, end}` on a fault or a fold makes it move during the
  deposition of the horizons between them, so the units thicken into the hanging wall.
- **Outputs.**
  - Stratal termination lines (truncation, onlap, downlap, toplap, pinch-out) on maps.
  - Isopach maps of terminating units, and of those in `outputs.isopachs`.
- **Checks.** C13 (no negative thickness after the series relations) and C14 (truncation
  consistent with age order).

Examples: `unconformity_onlap_pinchout`, `growth_fault`, `prograding_wedge`.

## 2.9 Salt and burial (2026.2)

- **Salt** (`structure.salt: {top, base, source_thickness, bodies}`). Bodies are `pillow`,
  `diapir` or `wall`, each with a withdrawal rim that conserves the salt volume. Overburden over
  a body is raised; strata older than the salt top's rise are clipped against it. Bodies may
  grow (`growth`). Rule F24 refuses bodies the source layer cannot feed.
- **Compaction** (`stratigraphy.compaction`).
  - Laws per unit: `exponential` (`surface_porosity`, `decay`) or `table`.
  - `geometry: present` treats the stated depths as present-day.
  - `geometry: depositional` stacks the units from their solid thickness, so drape and
    differential compaction appear over highs.
- **Outputs.**
  - Burial-history curves at the wells.
  - Porosity grids per compacting unit (`exports/porosity/`).
- **Checks.** C15 (salt volume conserved) and C16 (solid thickness conserved through compaction).

Examples: `salt_pillow_withdrawal`, `salt_diapir_crestal_faults`, `compaction_drape`.

## 2.10 Deformation history and restoration (2026.2)

- **Events** (top-level `events`) put the model on a timeline in Ma. Types:
  - `deposition` (a horizon at an `age`);
  - `fault` (`from`, `to`, `throw`, `sense`);
  - `fold` (a primitive);
  - `salt` (a body).

  A fault may have several phases: they sum into one signed throw, so inversion (normal, then
  reverse) works. Rule F26 checks the timeline.
- **The model at any event.** `stratonix state model.yaml --age 45 -o out/45Ma` builds and
  packages the model as it was at that time.
- **Restoration report.** `restoration/` in every build package of a model with events holds:
  - a section and a map per event;
  - the sequence as one deck;
  - a flexural-slip unfolded section;
  - `balance.csv` and `states_checks.csv`.
- **Checks.** C17 (every state builds and the present state reproduces the model) and C18
  (line-length and area balance, a warning).

Example: `rift_inversion_history`.

## 2.11 Faults as rock, stress and curvature (2026.2)

A `fault_rock` block, with `clay_fraction` given on the units:

```yaml
fault_rock:
  shale_threshold: "0.5 fraction | assumed | clay fraction of a smearing shale"
  thickness_displacement_ratio: "0.01 ratio | literature_derived | Hull (1988)"
  seal_calibration: {type: sgr_power, a: "27 ratio | literature_derived | ...", c: "0.5 ratio | literature_derived | ..."}
```

- **Juxtaposition and fault rock.** With the block above, every fault gets:
  - an Allan diagram;
  - shale gouge ratio (SGR), clay smear potential (CSP) and fault-zone thickness maps;
  - with a calibration, seal capacity (bar). Without one, no seal capacity is reported.

  An attribute whose inputs are missing is reported as missing, with the reason; it is never
  defaulted.
- **Stress** (`stress`). Give either a `regime` (`sv_gradient`, `shmax_ratio`, `shmin_ratio`,
  `shmax_azimuth`) or a `tensor_gradient` (`[xx, yy, zz, xy, xz, yz]` in east, north, up), not
  both (rule F28). Add `pore_pressure_gradient`, `friction` and, optionally, `cohesion`. Units
  include MPa/km, kPa/m, bar/m and psi/ft. Every fault gets:
  - slip tendency;
  - dilation tendency;
  - the pore-pressure increase to reactivation (MPa).

  `stress.faults` gives single faults their own strength, instead of the values for the whole model
  (rule F53): `faults: [{fault: F2, friction: "0.5 ratio | ...", cohesion: "0.5 MPa | ..."}]`.
- **Injection and depletion** (`stress.pressure_change`). The pressure to reactivate above assumes
  that the total stress does not change. Injection and depletion change the horizontal stresses too.
  Give the pressure change and how much of it both horizontal total stresses follow:

  ```yaml
  stress:
    # regime, pore_pressure_gradient, friction as before
    pressure_change:
      delta: "5 MPa | assumed | injection; below zero for depletion"
      stress_path: "0.6 ratio | assumed | biot (1 - 2 nu) / (1 - nu)"
  ```

  Every point of every fault then gets the exact pressure change at which it slips, the change at
  which it opens, which of the two comes first, and the margin left after `delta`. The same is given
  with the total stress held, because neither treatment is always the cautious one. The values are in
  `csv/<fault>_fault_attributes.csv`, the fault's `.vtu` file, two figures per fault
  (`fault-dp-path`, `fault-margin`) and the summary table. The smallest values per fault are key
  numbers ("Stability ..."), so an `uncertainty` block that varies the SHmax direction, the stresses
  or the friction reports their range over the members. The stress path is that of a wide, flat
  reservoir; it does not hold at reservoir edges or where the reservoir is offset. Check C45
  compares the result with the simple formula. Example: `fault_stability_injection`.
- **Curvature** (`outputs.curvature: {horizons, fracture_threshold}`). Curvature maps with
  fracture-trend ticks, and nine curvature grids per horizon (`exports/curvature/`). Curvature is
  positive where the surface is convex upwards.
- **Summary table.** It lists every fault-rock and stress input with its evidence and source.
  Below them, each fault's attribute ranges and its self-juxtaposed and sand-on-sand shares.
- **Checks.** C19 (juxtaposition consistent with the restored stratigraphy) and C20 (tendencies
  within their bounds).

Examples: `fault_system_relay_splay`, `trishear_fold`, `salt_diapir_crestal_faults`,
`detachment_folds`.

## 2.12 Models conditioned to data (2026.3)

The implicit builder (2.4) now takes large data sets, series and faults from data, and the
parametric builder can fit its parameters to data.

- **Large data.** `implicit.solver: {type: auto | dense | partition_of_unity, points_per_patch,
  overlap}`. `auto` uses the dense solver up to 3000 interface data and a partition of unity
  above, which keeps exact interpolation: 100 000 points build in about 12 s.
- **Series.** With `stratigraphy.series`, one field per series, combined by their relations
  (erosional, onlap). A horizon that thins out within its series is listed in
  `implicit.isochore_horizons`: it is built from the horizon above minus a thickness from its own
  picks.
- **Faults from data.**
  - `throw: {estimate: {band, station_spacing}}` estimates throw, length, centre and vertical tips
    from horizon cut-offs (labelled calibrated).
  - `geometry: {type: sticks, fit: profile}` fits a listric or ramp-flat profile to the sticks.
- **Uncertainty of data.** Give `uncertainty` on an `implicit.data` entry, `sigma` (m) and
  `sigma_deg` columns in a CSV, or `wells[].top_uncertainty`. A point with an uncertainty is
  approached within it rather than honoured exactly. `implicit.data_influence: true` adds
  leave-one-out errors and the ten most influential data.
- **Hybrid conditioning.** A top-level `conditioning` block fits any scalar parameter of a
  parametric description to points, orientations and well tops with stated uncertainties:

```yaml
conditioning:
  data: [{input: picks, kind: points, horizon: H2, uncertainty: "3 m | interpreted | pick accuracy"}]
  parameters:
    - {path: faults.F1.throw.max, min: "60 m | assumed | ...", max: "200 m | assumed | ..."}
```

  Fitted values are labelled calibrated, with their uncertainty (`conditioning.csv`) and the data
  that control them (`influence.csv`). A fit that does not converge inside its range, or that no
  datum controls, is refused with the reason. The least-squares fit updates its Jacobian by
  Broyden's formula, so an iteration costs one model build (2026.4).
- **Bayesian conditioning (2026.4).** `conditioning.method: bayesian` samples the posterior of
  the same parameters: the prior is the parameter's distribution under `uncertainty.parameters`,
  or uniform on [min, max]; the likelihood is Gaussian in the stated uncertainties.

```yaml
conditioning:
  method: bayesian
  sampler: {walkers: "16 ordinal", steps: "2000 ordinal", burn_in: "500 ordinal", thin: "10 ordinal", seed: "1 ordinal"}
```

  The build writes `posterior_samples.csv` and `posterior_summary.csv` (prior, least-squares
  value with its Laplace sigma, mean, 95 % interval, R-hat, effective sample size), trace and
  corner figures, and runs check C28. `stratonix ensemble` on the same description builds one
  member per retained sample (or `--members N` of them), so statistics, sensitivity and
  probability maps describe the posterior.
- **Checks.** C21 (data misfit within the stated uncertainty) and C22 (the conditioning
  converged inside its ranges).

Examples: `implicit_unconformity_from_samples`, `implicit_relay_splay_from_samples`,
`implicit_detachment_folds_from_samples`, `implicit_faults_series_from_data`,
`hybrid_fault_fold_conditioning`.

## 2.13 Grids and properties (2026.3)

A top-level `grid` block grids any model into a corner-point grid that honours its faults and
horizons:

```yaml
grid:
  spacing: "[200, 200] m | user_instruction | areal cell size"
  margin: "50 m | user_instruction | pillars above the top and below the base horizon"
  zones:
    - {unit: Unit_1, layers: "4 ordinal | user_instruction | ...", layering: proportional}
    - {unit: Unit_2, layers: "3 ordinal | user_instruction | ...", layering: follow_top, layer_thickness: "70 m | user_instruction | ..."}
  facies: [{unit: Unit_1, code: "1 ordinal | user_instruction | ...", name: sand}]
  porosity: compaction                       # from the stage 2D compaction laws
  transforms:
    - {name: PERMX, unit: mD, from: PORO, law: exponential, a: "0.01 mD | assumed | ...", b: "30 ratio | assumed | ..."}
  fault_transmissibility: {calibration: manzocchi_1999}   # needs fault_rock and PERMX, PERMY
  tetrahedral: true
```

- **Pillars.** Pillars lie on the faults; cells take the zone and fault block they are in. Cells
  thinner than `min_thickness` are inactive, with the reason.
- **Properties.** Each carries a unit, an evidence class and a source. A value that cannot be
  computed (a unit without a compaction law, a face without a shale gouge ratio) is left missing,
  counted and explained in the summary table; it is never defaulted.
- **Transmissibility.** Multipliers (MULTX, MULTY) follow Manzocchi et al. (1999) from the
  shale gouge ratio and fault-zone thickness of 2.11. `grid/fault_faces.csv` lists every fault
  face with its inputs and multiplier.
- **Outputs.** `grid/cells.csv`, grid sections, layer maps and 3D views. Exports `grdecl`,
  `grid_vtk` and `resqml` (5).
- **Checks.** C23 (positive cell volumes), C24 (no inverted cells), C25 (fault faces on the
  fault surfaces).
- **Rule F32** checks the block.

Examples: `fault_system_relay_splay`, `rift_inversion_history`.

## 2.14 Uncertainty and ensembles (2026.3)

A top-level `uncertainty` block lets labelled parameters vary. A parameter without a
distribution stays at its value.

```yaml
uncertainty:
  members: "200 ordinal | user_instruction | ensemble size"
  seed: "20261115 ordinal | user_instruction | recorded in the manifest"
  parameters:
    - {path: faults.F1.throw.max, distribution: normal, mean: "120 m | assumed | ...", sd: "15 m | assumed | ..."}
    - {path: wells.W1.tops.H2, distribution: uniform, min: "1180 m | assumed | ...", max: "1220 m | assumed | ..."}
  correlations: [{a: faults.F1.throw.max, b: faults.F3.throw.max, rho: "0.6 ratio | assumed | ..."}]
  scenarios:
    - name: splay
      options:
        - {name: with_F2, weight: "0.7 fraction | assumed | ..."}
        - {name: without_F2, weight: "0.3 fraction | assumed | ...", remove: [faults.F2]}
  one_at_a_time: true
  probability_maps: [{kind: unit, unit: Unit_1, depth: "1150 m | ...", spacing: "200 m | ..."}]
```

- **Paths and distributions.** Paths name faults, primitives, horizons and wells by name.
  Distributions are `uniform` (min, max), `normal` (mean, sd, optional min and max), `triangular`
  (min, mode, max) and `discrete` (values, weights). Scenario options `set` description nodes or
  `remove` list items.
- **Running.** `stratonix ensemble model.yaml -o out/ens` builds every member with its checks,
  in parallel. The same seed gives the same files on every computer and for any `--threads`.
- **Outputs.**
  - `ensemble/members.csv`: every member, with seed, values, options, status, reason, failed
    checks and key numbers. A failed member is listed, never dropped.
  - `statistics.csv`: P10, P50 and P90 of each key number, with N and the seed.
  - `sensitivity_sobol.csv`: first-order indices.
  - `sensitivity_oat.csv`: one-at-a-time swings.
  - `maps/` probability maps, and `figures/` histograms, index charts, tornado charts and maps.
  - The base case's full build in `base/`.
- **Rule F33** checks the block.

Example: `fault_system_uncertainty`.

## 2.15 Geological time and topology (2026.4)

- **Geological time.** Give every horizon an age (`stratigraphy.horizons[].age`, Ma, young to
  old). Each point then has depositional coordinates (u, v, t): (u, v) from the model's own
  restoration and t interpolated between the horizon ages in the restored column. The build
  writes a Wheeler diagram for every section (`figures/*_wheeler_<section>`): distance against
  time, coloured by unit, with hiatuses blank and fault cut-outs grey.
- **Topology.** Every build writes `topology.json`: the units in each fault block and the
  surfaces between them, with sampled areas (lattice `outputs.voxel_spacing`, or the largest
  extent / 64). Check C26 refuses contacts between non-adjacent units that no unconformity or
  termination explains; check C27 measures how far horizon edges stop short of the fault,
  horizon or boundary that ends them. In an ensemble, `members.csv` states for every member
  whether its contacts match the base case's, and lists those that differ.

## 2.16 Gravity and magnetics (2026.4)

A top-level `geophysics` block gives the units' densities (kg/m3) and susceptibilities (SI), the
background values every other unit takes, and the inducing field for magnetics:

```yaml
geophysics:
  cell: "500 m | ..."                       # prism size; default the voxel spacing
  background_density: "2650 kg/m3 | ..."
  inducing_field: {inclination: "60 deg | ...", declination: "10 deg | ...", intensity: "50000 nT | ..."}
  units:
    - {unit: U1, density: "2350 kg/m3 | ...", susceptibility: "0.01 SI | ..."}
  gravity: {input: GRAV, format: csv_stations}
  magnetics: {input: MAG, format: csv_stations}
```

- **Forward model.** The model is divided into columns of `cell` x `cell`; in each column the unit
  boundaries are found at the column centre, and each run of one unit is a right rectangular prism
  (gravity after Nagy et al. 2000; magnetics from the prism's potential tensor, induced
  magnetisation only). Anomalies are contrasts against the background.
- **Stations.** `csv_stations`: columns X, Y, Z (elevation), value (mGal or nT) and optional
  sigma, read as delivered: state their corrections in the input's source; Stratonix applies none.
- **Outputs.** `geophysics_stations.csv` (observed, modelled, residual), anomaly maps and profiles
  along the sections, and check C29 (reduced chi-square, warning above 2).
- **Inversion.** As conditioning data (`kind: gravity` or `magnetics`) the stations fit the
  structural parameters listed under `conditioning.parameters`, alone or with picks and well tops,
  by least squares or by the Bayesian sampler. Densities and susceptibilities stay as stated.
- **Rule F37.** Listed units must exist; gravity needs the background density and one unit
  density; magnetics needs one susceptibility and the inducing field.

Example: `bayesian_gravity_anticline` (picks and gravity, Bayesian, with Wheeler diagrams).

## 2.17 Bodies: salt sheets, sills, dykes and injectites (2026.4)

A top-level `bodies` list places closed bodies that cut across or fold over the stratigraphy.
Each has a name, a `type` and an emplacement `age` on the faults' ordinal scale (larger =
younger):

| Type | Keys | Effect on the host |
| --- | --- | --- |
| `salt_sheet` | `footprint` polygon, `base` (`horizon` + `offset`, or `depth`), `thickness`, `taper` | strata above the sheet drape it (lifted by its local thickness) |
| `sill`, `saucer_sill` | `centre`, `depth` (mid-plane), `radius`, `thickness`; saucer: `outer_radius`, `climb` | the roof is lifted by `accommodation` x the local thickness, decaying upward by `uplift_decay` per km |
| `dyke` | `trace`, `width`, `top_depth`, `base_depth` | none |
| `injectite` | `parent` unit, `ceiling` horizon, `area`, `sheets`, `length`, `thickness`, `climb`, `net_to_gross`, `max_fraction`, `seed` | the injected volume is taken from the parent's sand (mass balance in the log) |

- Bodies are units of their own in sections, maps, grids, exports and checks.
- Restoration evaluates the host without them.
- A body crossed by a younger fault is refused with the reason: displacing bodies by younger
  faults is not built, so give the body an age after the fault's.
- Check C30 reports each body's volume and flags bodies thinner than half the grid spacing.
- Rule F38 covers names, types, ranges and parent/ceiling order.

Examples: `salt_sheet_drape`, `saucer_sill_forced_fold`, `injectite_complex`.

## 2.18 Fault systems, breached relays and growth on more hanging walls (2026.4)

A top-level `fault_systems` list writes a whole network once. Before the description is typed,
each system expands into ordinary faults named `<system>_01`, `<system>_02`, ... They are
appended to `faults`, carry the system's evidence class and a source naming the system, and are
listed in the resolved description. Every rule and check then applies to each of them as to a
fault written by hand (C10 scaling included). Rule F43 covers the systems.

| `type` | Keys | Expands into |
| --- | --- | --- |
| `polygonal` | `unit_top`, `unit_base` (horizons), `area` [[x0, y0], [x1, y1]], `reference_depth`, `spacing` (100 to 2000 m), `dip_mean` (30 to 70 degrees), `dip_sd`, `throw_ratio` (throw / length, at most 0.1), `seed` | planar normal faults on a seeded jittered lattice, tips on the two horizons, conjugate dip directions, throws scaled by length; at most 48 per system |
| `flower` | `master` (a planar fault dipping at least 80 degrees), `sense` (`positive` or `negative`), `splays` (2 to 9), `spread` (10 to 60 degrees), `vertical_component`, `branch_depth` | the non-vertical splays, reverse (positive) or normal (negative), each abutting the master on its own side and sharing the vertical component; the master keeps the horizontal slip |
| `duplex` | `start` (the hinterland ramp, midway between floor and roof), `strike` (ramps dip to its right), `floor_depth`, `roof_depth`, `horses` (at most 12), `horse_length`, `ramp_angle` (10 to 45 degrees), `slip` (per horse), `length` | ramp-flat thrusts (floor flat, ramp, roof flat) on fault-parallel-flow hanging walls, each younger than the one behind it; the style (hinterland-dipping, antiformal stack, foreland-dipping) follows from slip / horse length and is named in the source |

Every system takes a `name` and an `age`; generated faults take the age plus 0.001 per fault in
order.

**Breached relays.** `relay: {fault: G, breached: true}` replaces the soft-linked ramp with a
connecting fault `<F>_<G>_breach` across the middle of the overlap. It contains the relay faults'
slip vector, so neither carries its hanging wall across it. Both relay faults terminate against
it, each on its own side, so the throw passes from one to the other through the breach. The
connecting fault has no slip of its own (`linking: true`): its offset is the linked faults'
throw, so C4 and C10 skip it.

**Growth strata and phases** move each layer by its own throw. Since 2026.4 they work on planar
faults with `rigid`, `decay` and `linear_between_faults` hanging walls as well as `layer_rigid`.
The hanging wall's distance factor scales each layer's throw. Curved and fold-kinematic hanging
walls are not combined with growth yet. Faults that move level by level must be all the faults
of a model or none.

**Grids of dense networks.** `grid.pillars: vertical` keeps every pillar vertical, with the
faults stair-stepped across cells. Use it when many intersecting faults would tilt pillars into
each other. The default is `fault_conforming`.

Examples: `polygonal_faults`, `negative_flower`, `thrust_duplex`, `breached_relay`,
`growth_fault_decay`.

## 2.19 Clinoform trajectories and geobodies (2026.4)

**Clinoforms.** A series' `clinoforms` block also takes:
- `profile: tangential`, a foreset that leaves the break at the oblique profile's slope and
  flattens exponentially into the bottomset;
- `trajectory`, the angle of rise of the shelf-break trajectory (0 to 15 degrees, rule F23). Each
  younger clinoform's topset stands higher by `progradation` x tan(trajectory), so the topsets
  aggrade. A falling trajectory would cut the older topsets and is not built.

Example: `tangential_clinoforms`.

**Geobodies.** A top-level `geobodies` list places sets of channel belts or lobes inside a unit
between two horizons. Each set takes a `name`, a `type` (`channels` or `lobes`), the host `unit`,
a `count`, a `seed`, a `thickness`, an `orientation` and an optional `color`:

| `type` | Keys | Geometry |
| --- | --- | --- |
| `channels` | `width`, `wavelength`, `amplitude` (0 = straight), `shape` (`rectangular` or `parabolic`) | sine centrelines across the model, seeded offsets, levels and phases; sinuosity at most 3 |
| `lobes` | `radius` (semi-major axis), `aspect` (major / minor, at least 1) | ellipses in plan with a flat base and a lens-shaped top, seeded centres and levels |

- **Placement.** Sets are placed in geological-time coordinates: the restored position of a
  point and its fraction of the unit's restored thickness. They follow the unit's folding,
  faulting and thickness changes.
- **Overlap.** A later set takes a point before an earlier one; within a set, bodies overlap.
- **Model.** Each set becomes a unit of its own (listed under "Geobodies" in figure legends).
- **Checks.** C30 reports each set's net-to-gross in its unit, with the closed-form value beside
  it.
- **Rules.** Rule F39 covers names, types, ranges (width-to-thickness 5 to 500) and the host unit.
- **Model types.** Geobodies need a model with a restored stratigraphic column (parametric,
  implicit and conditioned models have one).

Example: `channels_and_lobes`.

## 2.20 Restoration, compaction across faults, backstripping and eroded section (2026.4)

**Volumetric restoration** (`restoration.volumetric`) restores the whole model to one horizon.
- **Keys:** `horizon`, its `datum` (depth), a `pin` [x, y], `young`, `poisson`, and optionally
  per-unit `units: [{unit, young, poisson}]`, `mesh_size` and `max_strain` (default 10 %).
- **Mesh:** the model below the horizon is meshed in tetrahedra on a lattice, cut by fault block.
  Faults slide (their normal gap is held).
- **Solve:** the horizon is brought flat to its datum by minimising elastic strain energy, in
  eight increments so rotations are not taken as strain.
- **Outputs:** `restoration_strain.csv` (the tetrahedra the horizon crosses: dilatation, maximum
  shear, bed stretch) and two strain maps.
- **C31:** fails when the largest Green-Lagrange strain exceeds `max_strain`, or the restored
  horizon's in-plane stretch exceeds `restoration.bed_length_limit` (default 5 %).
- **Limits:** the lattice does not conform to the faults, so strain peaks in the cells a fault
  crosses. A doubly curved horizon (a dome) cannot flatten without stretch.

**Bed length along sections.** In models with fault-parallel flow or a `restoration` block, C31
also reports, for every section, the largest change in bed length of any horizon (present
against restored).

**Compaction across faults.** `stratigraphy.compaction.burial: block` (the default since
2026.4) takes each unit's porosity at its maximum burial in its own fault block. That is the
deeper of its present and restored depths, so a hanging wall buried further by a fault compacts
more. `burial: restored` keeps the stage 2D column-wise behaviour.

**Backstripping** (`backstripping`) removes the sediment load from the burial history:
- **Keys:** `basement` horizon, `mantle_density`, `water_density`, `grain_density`, `te` (0 =
  Airy, up to 100 km; with `young` and `poisson` for flexure), and `steps` (paleo-water depth
  `water_depth` and `sea_level` per horizon at the surface, and optionally `present`).
- **Outputs:** tectonic subsidence (Airy, and flexural through the plate's response on a map grid
  when Te > 0) in `tectonic_subsidence.csv` at the wells, `tectonic_subsidence_maps.csv`, and
  dashed and dotted curves on the burial-history figures.

**Eroded section** (`eroded_section`) estimates the section removed at an unconformity:
- **Keys:** a `well`, the `unconformity` horizon, a porosity `log` input (depth below the datum,
  porosity) and the normal trend (`surface_porosity`, `decay`).
- **Method:** each sample's equivalent burial on the trend minus its depth below the
  unconformity, averaged (Magara 1976).
- **Output:** `eroded_section.csv` gives the residual; an optional `vitrinite_estimate` is
  reported beside the estimate. Underburial is reported as zero erosion with the reason.

Rule F40 covers all three. Example: `restoration_and_backstripping`.

## 2.21 Mechanics, fractures, heat and pressure (2026.4)

**Mechanical stratigraphy** (`mechanics`) gives units their own horizontal stresses. Each unit
takes `young`, `poisson` and optionally `ucs` and `biot`, with optional `tectonic_strain: {min,
max}` (along Shmin and SHmax, from -0.005 to 0.005). With a `stress.regime` (which gives the
vertical stress, the pore pressure and the SHmax azimuth), the horizontal stresses follow the
uniaxial-strain relation plus the tectonic strains (Thiercelin and Plumb 1994), unit by unit.
Slip and dilation tendencies on faults (C20) use the footwall's unit, and `stress_profile.csv`
lists the stresses along every well.

**Fracture intensity** (`fractures.units`). The law is P32 = `p32_0` + `a_k` |k_max|, clipped
to `p32_max`, where k_max is the maximum absolute principal curvature of the unit's top horizon.
It is drawn as a map per unit and tabled in `fracture_intensity.csv`; cells without curvature are
reported missing.

**Fracture networks** (`fractures.dfn`) place Baecher disks in a box: the `area` over the full
thickness of the `unit` at its centre.
- **Sets:** each takes a `pole` [trend, plunge] with a Fisher `kappa`, a truncated power-law
  radius (`exponent` > 2, `rmin`, `rmax`) and a `weight`.
- **Generation:** disks are drawn until the in-box area reaches the box's mean P32 from the
  intensity map. A network above `limit` disks (default 10^6) is refused with the reason.
- **Outputs:** `dfn_disks.csv`; C34 compares the realised P32 with the target.

**Heat** (`heat`) runs transient conduction along 1D columns through the burial history.
- **Inputs:** `surface_temperature`, `basal_heat_flow` (or a `history` of ages and flows),
  `water_conductivity`, and per unit the grain `conductivity` (mixed with water by the geometric
  mean of porosity) and `heat_production`. Every unit with a compaction law needs them.
- **Outputs:** temperature (and EASY%Ro with `vitrinite: true`) of every horizon at every step
  at the wells, present profiles, and maps of the present temperature and %Ro at each horizon.
- **C32** checks the heat balance of the present column in steady state.

**Pressure** (`pressure`) models overpressure from disequilibrium compaction through the burial
history, in Gibson's (1958) moving-boundary form.
- **Inputs:** compressibility from the unit's compaction law in effective stress, and
  permeability from its law (`exponential`: k0 exp(b (phi - phi0)); `kozeny_carman`), with the
  `viscosity` and densities.
- **Outputs:** overpressure per horizon and step at the wells, present profiles with their
  hydrostatic and lithostatic bounds, and overpressure maps.
- **C33** fails a pore pressure outside those bounds.

Rule F41 covers heat and pressure, F42 mechanics and fractures. Units: degC, W/m/K, mW/m2, uW/m3,
mPa.s (cP). Example: `basin_heat_pressure_fractures`.
With a grid, fracture intensity is also written as the cell properties `P32` and, with a network,
`P32_DFN` (realised); temperature and overpressure are drawn over the burial curves at each well.

## 2.22 Wells with logs, surveys and ages (2026.4)

Files are read as delivered and never rewritten; units and null values come from the files, and
`well_data_report.txt` says what was read and what was not, with line or byte offsets.

**Logs** (`wells[].logs`): a list of `{file, curves, frame, index}`.
- **Formats:** LAS 2.0 (wrapped or not), LAS 3.0 (log, tops and inclinometry groups, any
  delimiter) and DLIS (RP66 V1: channels, frames and frame data) by the file's extension.
- `curves` selects curves (all when absent); `frame` selects a DLIS frame; `index: md | tvd`
  states the index where the file does not (DEPT and DEPTH are read as measured depth).
- **Outputs:** `well_logs_<well>.csv` (MD, TVD, x, y, z and the curves), a log panel per well with
  its tops, age data and the model's units along the path.
- `stratonix read-log <file> -o <curves.csv>` reads one file and writes its curves and read report.

**Surveys** (`wells[].trajectory`): `stations` (as in v3) or `file`, a CSV whose header names
`md`, `inc` and `azi` with their units in brackets (`md [m],inc [deg],azi [deg]`). A survey given
by file or with a `method` states both its `method` (`minimum_curvature`,
`radius_of_curvature`, `balanced_tangential`, `average_angle`, `tangential`) and its
`azimuth_reference` (`true_north`, `grid_north`, `magnetic_north` with `declination`; grid
`convergence` for true and magnetic azimuths). A v3 trajectory without them keeps its meaning:
minimum curvature in grid azimuths.

**Ages** (`wells[].ages`): biostratigraphic or chronostratigraphic data with `name`, `depth` (TVD
below the model datum, as tops; `depth_base` for a range), `age` (Ma), `sigma`, `timescale` and
`source`. With ages, `well_correlation: {rule}` is required (`linear_in_depth` between dated
samples, or `constant_rate_per_unit`). Horizons with an `age` are then placed in each well where
that age falls; the correlation panel and `well_correlation.csv` state, per well, whether a point
rests on the ages, a top or the model.

**Upscaling** (`grid.upscaled_logs`): `{curve, method, name, min_valid}` fills the cells the wells
pass through by `arithmetic`, `harmonic`, `geometric`, `rms`, `minimum`, `maximum` or
`most_frequent`, weighted by the measured-depth length of each sample in the cell. Cells with fewer
valid samples than `min_valid` (default 0.5) are left missing with the reason, as are cells no well
crosses (stage 4D fills them).

**Checks.** C35 reports each well's survey, its logs (nulls and units per curve) and whether logs
and tops lie on the path. C38 fails an age inversion in a well, or a top whose age at its depth
differs from its horizon's age by more than twice the age uncertainty. Rule F44. Example:
`wells_logs_ages`.

## 2.23 Interpretation in time, seismic volumes, coordinates and maps (2026.4)

**Horizons in time** (`stratigraphy.horizons[].surface` with `z_is: twt_ms` or `twt_s`) are
converted to depth by the `velocity_model`, never mixed with depth without it (rule F45).
- **Velocity model:** `layers`, from the top down, each with its `base` horizon (in time), `v0`
  (m/s) and `k` (1/s) of v(z) = v0 + k z (z below the model datum; time zero at the datum), or
  `fit_k: true` to fit k to the wells.
- **Calibration:** wells with `tops` (depth) and `tops_twt` (two-way time) give v0 at each well
  so the layer's base ties the top; between wells v0 is interpolated by `inverse_distance`
  (squared) or `constant` (the wells' mean). `exclude: [{well, reason}]` keeps a well out as a
  blind check. Wells are never re-weighted automatically.
- **Outputs:** `velocity_report.txt`, `velocity_calibration.csv` (per well and layer: v0, k, the
  tie residual and the leave-one-out residual). **C36** checks the residual of every top after
  conversion against `velocity_model.tolerance` (default 5 m); blind wells are in the detail.

**Seismic volumes** (`seismic: {input, domain, layout}`) are SEG-Y revisions 0 to 2.1 (IBM or IEEE
floats, integers, either byte order), read for display. `layout` gives the trace-header byte
positions (`inline_byte`, `crossline_byte`, `x_byte`, `y_byte`) where a file departs from the
standard. Every section is drawn as `seismic_section_<name>` with the amplitude in depth (through
the velocity model for a time volume) and the model's horizons and faults over it.

**Picks and fault sticks** in time or depth are read from Charisma, CSV, IESX and Petrel ASCII
exports with their domain stated (`io::read_picks`, `io::read_fault_sticks`).

**Coordinate reference systems.** `inputs[].crs: {epsg | wkt}` states an input's CRS; map inputs
in another CRS than the model's are transformed by PROJ, and the operation and its stated
accuracy are reported (rule F46). Builds without PROJ refuse the transformation with the reason.
A local frame (`epsg: 0`) is never mixed with a CRS.

**Models from geological maps** (`geological_map`, rule F47), built by the implicit builder:
- `units: {input, format, field}`: map polygons from a shapefile, GeoJSON or GeoPackage, with the
  attribute that names the unit;
- `unit_order`: the map units youngest first, each with the model horizon at its `base`; map
  units with the same base form one model unit; the oldest may have an empty base (below the
  model);
- `measurements`: bedding from a point layer (`dip_field`, `direction_field`, `convention`:
  `dip_direction` or `strike_rhr`);
- `elevation_model`: GeoTIFF (uncompressed, strips) or ESRI ASCII grid; `sample_spacing` samples
  the contacts on a coarser lattice;
- `faults`: mapped traces, read and reported.
Contacts between neighbouring map units, draped on the elevation model, become points on the base
of the younger unit; each measurement belongs to the base of the unit it lies in. The builder's
data are written to `map_contact_points.csv`, `map_orientations.csv`, `map_fault_traces.csv` and
`geological_map_report.txt`. Horizons below the youngest can take a stated stratigraphic column
(`thickness_above`) for their field values.
**Limitation:** the model is not clipped by the elevation model, and map data alone leave the
geometry at depth loosely constrained (`examples/experimental/hamersley_from_map.yaml` does not yet
pass its checks).

Units: m/s, km/s, ft/s, 1/s, ms, s. Example: `time_depth_conversion`.

**Interpretation uncertainty in ensembles** (`uncertainty.interpretation`, rule F48):
- `picks: [{horizon, sigma, correlation_length}]`: a two-way time error on a horizon in time (one
  standard deviation, e.g. `"6 ms | assumed | ..."`);
- `velocity: [{layer, v0_sigma, k_sigma, correlation_length}]`: errors of a velocity layer's v0
  (m/s) and k (1/s).
Every member draws its own realisation of each source: a seeded error field with covariance
sigma^2 exp(-(r/L)^2) for L = `correlation_length` (one value for the whole model when it is not
stated); the v0 error is conditioned to vanish at the wells that calibrate the layer. Each member's
description carries its realisation as a `perturbation` (with its seed) on the horizon's surface or
on the velocity layer, so any member can be rebuilt alone. Velocity parameters can also be
sampled as ordinary uncertain parameters (`path: velocity_model.layers.<name>.k`), and so take
part in the posteriors of stage 4A. `depth_variance_split.csv` reports, for every horizon of the
velocity model, the depth variance from the conversion (picks and velocity) and from the structure
separately, with their covariance. Example: `time_depth_uncertainty` (`stratonix ensemble`).

**Optional components** of a build are listed by `stratonix version` (RESQML through FESAPI, PROJ,
GeoPackage through SQLite). `stratonix read-seismic <file.sgy> -o traces.csv` writes the traces of
a SEG-Y file as read, with its read report.

## 2.24 Geostatistical properties (2026.4)

`grid.geostatistics` lists properties simulated on the grid, each in one unit (rule F49). Cells
are simulated in geological-time coordinates (u, v, w): u and v from the restoration of stage
4A, w the relative stratigraphic position in the unit scaled by its mean thickness. Ranges are
therefore distances along the layering, through folds and across faults.
- **`kind: sgs`** (sequential Gaussian simulation, Deutsch and Journel 1998): a standardised
  variogram (`nugget` and `structures` adding up to 1; each structure `type` spherical,
  exponential or gaussian with `ranges` [major, minor, vertical] and `azimuth`), the property's
  range (`distribution: {min, max}`) for the normal-score tails, and either `condition_to` (an
  upscaled log, `grid.upscaled_logs`) or a stated `mean` and `sd`. `fit_vertical: true` fits the
  vertical range to the wells (reported, or "not fitted" with the reason); `trend` names a grid
  property used as the local mean; `decluster_cell` declusters the wells' values.
- **`kind: sis`** (sequential indicator simulation): `codes` with `proportion` and a standardised
  `variogram` each (scaled to p (1 - p)); conditioning codes from an upscaled log (most frequent).
- **`kind: objects`**: channels (`width`, `thickness`, `sinuosity`, `wavelength`, `azimuth`) or
  lobes (`radius`, `thickness`) placed until the target `proportion`, honouring the wells' codes;
  `geobody` takes unstated sizes from a stage 4B geobody.
- `search: {radii, azimuth, max_data}` and `seed` are stated for each property.
Realisations are reproducible byte for byte on Windows and Linux for a seed; in an ensemble each
member draws its own realisation. Outputs: the properties on the grid (all grid exports),
`geostatistics_report.txt`, `variograms.csv`, variogram and histogram figures. **C39** checks the
simulated values at the well cells; **C40** reports the reproduced proportions or histogram (a
warning for one realisation) and the share of cells outside the geological-time mapping.
`stratonix variogram points.csv --lag 50 --lags 10 [--azimuth 30 --angle-tolerance 22.5
--bandwidth 100] -o variogram.csv` computes an experimental variogram as GSLIB `gamv` does.
Example: `geostat_properties`.

## 2.25 Fault-following grids and total-effect sensitivity (2026.4)

**Grids that follow fault traces.** `grid.pillars: fault_following` moves one column of pillars
per fault onto the fault's trace in every row it crosses (the column nearest the trace on
average), tilted along the fault's dip, and spreads the shift linearly over the rest of the row,
so an oblique fault is a chain of cell faces instead of a staircase. Where two faults would share
a pillar, or come closer than 0.3 cell, the line keeps the stair step; C25 lists how many lines
did. Every stage 3B grid check applies, and transmissibility multipliers are computed on the new
faces. The default (`fault_conforming`) is unchanged. Example: `fault_following_grid`.

**Total-effect sensitivity.** `uncertainty.sensitivity: {method: saltelli, base_samples,
bootstrap, confidence}` (rule F50) runs a Saltelli design instead of random members: N (k + 2)
runs for k parameters and scenarios (the `members` value is replaced and reported). For every key
number, `sensitivity_total.csv` gives the first-order index (Saltelli et al. 2010) and the total
effect (Jansen 1999) of each parameter with bootstrap intervals at the stated confidence, the
number of base samples and runs; the sensitivity figure shows both together. A key number is not
computed when a run fails (the design needs every run), and says so. Parameters must be
independent (no `correlations`). Example: `sensitivity_one_fault`.

## 2.26 Python, caching and large grids (2026.4)

**Python.** Each release (from 2026.4) carries a wheel per platform with bindings over the
stable C API (`ctypes`; the wheel carries the library, for every Python 3 version). Install it
from the release page, for example
`pip install https://github.com/EarthSciTech/Stratonix/releases/download/v2026.5/stratonix-2026.5-py3-none-win_amd64.whl`
(Linux: `...-py3-none-manylinux_2_35_x86_64.whl`). The bindings offer:
`stratonix.validate`, `build`, `export`, `package`, `ensemble`, `build_model` (a model with
`counts`, `horizons`, `faults`, `evaluate`, `horizon_grid`) and `Description` (`get`, `set`,
`build`). A build from Python writes the same files as `stratonix build`. Errors raise
`stratonix.StratonixError` with the C API status. `STRATONIX_LIB` points the bindings at another
library.

**Caching.** Ensembles read each input file once (the importer's own result is reused; key:
format, path, size and modification time). In the library, `make_build_cache` and
`run_build_cached` also reuse a whole build of an identical description. Cached and uncached
builds give the same bytes (test S11).

**Large grids.** GRDECL files and `grid/cells.csv` are written as they are made, never held
whole in memory, and the tetrahedral grid (`grid.tetrahedral`) is built only when the `grid_vtk`
export writes it. From 2026.4.1 a grid build with GRDECL needs about 150 bytes of memory per cell
(measured: 2.5 million cells in 0.42 GB, 10.1 million in 1.52 GB; 50 million cells about 7.3 GB);
the `grid_vtk` export holds its files in memory and needs more. `stream_grid` refuses a grid that
would exceed a stated memory limit. Builds at 1, 2 or 8 threads write the same bytes (test S12).

## 2.27 One-dimensional mechanical earth model (2026.5)

A `mem` block builds a one-dimensional mechanical earth model (1D MEM) along one well of the
description from its logs (STX-TN-18 gives every equation and source). In order:

1. **Overburden** (Sv) from the density log by the trapezoidal rule from the ground or seabed,
   with a stated `fill_density` from the surface to the first valid sample; gaps are interpolated
   or filled from the sonic (Gardner); `ignore_above` drops density read through casing.
2. **Pore pressure**: `hydrostatic`, `gradient`, `eaton_sonic` or `eaton_resistivity` (Eaton
   1975, with a stated normal-compaction trend and exponent) or `bowers` (Bowers 1995);
   `shale_cutoff` applies Eaton or Bowers at shale samples only.
3. **Elastic properties** from the compressional and shear slownesses (or the Castagna mudrock
   line), converted to static with a stated `static_young` (`linear`, `eissa_kazi` or `dynamic`),
   `poisson_factor` and `biot`.
4. **Strength** per model unit along the well: UCS by `mcnally`, `horsrud`, `militzer_stoll`,
   `bradford`, `linear_young` or `constant`; friction angle by `lal` or `constant`; tensile
   strength as a `ratio` of the UCS or `constant`. Set defaults under `strength` and per unit
   under `units`; every unit the well crosses needs every method (rule F51).
5. **Horizontal stresses** by the poroelastic horizontal-strain model with tectonic strains,
   stated or fitted (`stress.fit: [strain_min, strain_max]`) by least squares to the Shmin tests
   (LOT, XLOT, minifrac, DFIT) and SHmax estimates under `calibration`.
6. **Wellbore stability** along the trajectory: the stresses at the wall of the inclined hole,
   collapse by `mohr_coulomb` or `mogi_coulomb` with an allowed breakout width, breakdown by the
   tensile strength, kick at Pp and losses at Shmin. The window is
   [max(kick, collapse), min(losses, breakdown)], in equivalent mud weight referred to the well's
   datum. `polar_depth` adds the collapse and breakdown for every hole orientation at that depth.

Depths in the block are measured depths below the well's datum; `air_gap` is the depth of the
ground (or the sea surface) below the datum.

```yaml
mem:
  well: W1
  interval: "[150, 2800] m | user_instruction | the logged interval"
  curves: {density: RHOB, compressional: DTC, shear: DTS, gamma_ray: GR}
  air_gap: "25 m | measured | rig floor above the ground"
  water_density: "1.03 g/cm3 | assumed | formation brine"
  overburden: {fill_density: "2.0 g/cm3 | assumed | above the log", gaps: interpolate}
  pore_pressure:
    method: eaton_sonic
    exponent: "3 ratio | literature_derived | Eaton (1975)"
    normal_trend: {surface: "190 us/ft | ...", matrix: "55 us/ft | ...", decay: "0.0007 1/m | ..."}
  elastic:
    static_young: {method: linear, a: "0.6 ratio | ...", b: "0 GPa | ..."}
    poisson_factor: "1 ratio | ..."
    biot: "1 ratio | ..."
  strength:
    ucs: {method: horsrud}
    friction_angle: {method: lal}
    tensile: {method: ratio, value: "0.1 ratio | ..."}
  units: [{unit: Sand, ucs: {method: mcnally}, friction_angle: {method: constant, value: "32 deg | ..."}}]
  stress: {shmax_azimuth: "14 deg | interpreted | ...", fit: [strain_min, strain_max]}
  calibration:
    pore_pressure: [{depth: "1402.5 m | ...", value: "13.9 MPa | ...", kind: MDT}]
    shmin: [{depth: "1402.5 m | ...", value: "21.3 MPa | ...", kind: XLOT}]
    shmax: [{depth: "2452.5 m | ...", value: "49.4 MPa | ...", kind: estimate}]
    mud_weight: [{top: "150 m | ...", base: "1250 m | ...", value: "1.12 sg | ..."}]
    events: [{top: "300 m | ...", base: "1200 m | ...", kind: breakout}]
  wellbore: {criterion: mogi_coulomb, breakout_width: "0 deg | ...", polar_depth: "2452.5 m | ..."}
  reference: {file: data/published_profile.csv}
```

**Checks.** C41 (physical consistency: density, Poisson's ratio, Young's modulus, UCS, Sv
increasing, Pp between hydrostatic minus 10 % and Shmin, SHmax above Shmin, and the frictional
limit with `mem.friction` or `stress.friction`) passes when at most
`checks.tolerances.mem_violations` of the samples (2 % when not given) are outside a bound. C42
compares every calibration point with the MEM (`mem.tolerance`, or 5 % of the measured value); a
FIT passes when the breakdown pressure is at or above it. C43 compares the drilled mud weights and
recorded events (`breakout`, `ditf`, `kick`, `loss`, `tight_hole`) with the window: a problem the
MEM predicts over 5 m or more at the drilled mud weight must be recorded, and a recorded event
must be predicted.

**Outputs.** `mem/mem_<well>.csv` and `.las` (every quantity per sample, with the reason for any
missing value), `mem/mem_calibration_<well>.csv`, `mem/mem_report.txt` (methods, fills, fitted
strains, misfits, closed-window intervals, comparison with the `reference` profile, the 3D link),
and the figures `mem_<well>`, `mud_weight_window_<well>` and `stability_polar_<well>`.

**The 3D stress field from the MEM.** `stress.from_mem: profile` makes the stage 2F stress
field (slip and dilation tendencies, fault-rock stresses, the stresses along wells) follow the
MEM's Sv, Shmin, SHmax and Pp at every depth, with the MEM's SHmax azimuth; below the deepest
sample the deepest 10 % gradients continue it. `stress.from_mem: gradients` uses one fitted
gradient per quantity instead. With `from_mem` give no `regime`, `tensor_gradient` or
`pore_pressure_gradient`, and no `mechanics.units` (rule F52); `friction` and `cohesion` stay.
The profile of one well applies across the whole model.

**Examples.** `mem_synthetic.yaml` has known answers (logs written by
`tools/make_mem_example.py`; the strain fit recovers the strains the logs were made with) and a
fault whose tendencies use the MEM profile. `forge_58-32_mem.yaml` is Utah FORGE well 58-32 from
public data (CC BY 4.0; `examples/data/forge_58-32/README.md`), calibrated to the DFIT and the
published SHmax and compared with the published stress profile (Shmin within 1.9 MPa rms, SHmax
2.5 MPa, Sv 1.2 MPa), with an injection of 600 psi into the granitoid's fracture sets.
`mem_multiwell.yaml` has two wells calibrated together, Modified Lade, a plane of weakness, an
injection and an uncertainty block (sections 2.27.1 to 2.27.4).

### 2.27.1 More failure criteria: Modified Lade and planes of weakness

`wellbore.criterion` also takes `modified_lade` (Ewy 1999): the intermediate principal stress
strengthens the rock, and in triaxial compression it agrees with Mohr-Coulomb (same UCS and
friction angle). A unit can carry a plane of weakness (bedding, foliation; Jaeger 1960); the
wall fails where the intact rock or the plane fails:

```yaml
  units:
    - unit: Shale_A
      weak_plane: {dip: "70 deg | ...", dip_azimuth: "284 deg | ...", cohesion: "4 MPa | ...", friction: "0.45 ratio | ..."}
```

### 2.27.2 Several wells calibrated together

Give `wells` instead of `well`: names, or objects with a `name` and their own `air_gap` and
`interval`. Calibration points, mud weights and events take a `well:` (none: the first well).
The tectonic strains are fitted once by least squares over the points of every well, so a
well with only a Shmin test and another with only an SHmax estimate together constrain both
strains. Each well gets its own files, figures and checks (C41 to C44 per well); the report
holds every well; the first well's profile drives `stress.from_mem`.

```yaml
mem:
  wells:
    - {name: W1}
    - {name: W2, air_gap: "10 m | measured | rig floor of W2"}
  calibration:
    shmin: [{well: W1, depth: "1402.5 m | ...", value: "21.27 MPa | ...", kind: XLOT}]
    shmax: [{well: W2, depth: "2442.5 m | ...", value: "49.54 MPa | ...", kind: estimate}]
```

### 2.27.3 Depletion and injection: the window and fracture slip

`pressure_change` changes the pore pressure by `delta` (negative: depletion; positive:
injection) in a `unit` and/or between `top` and `base` (MD). Shmin and SHmax change by
`stress_path` times `delta` (when not given, biot (1 - 2 nu) / (1 - nu) per sample: the
poroelastic, laterally confined path); Sv does not change. Stratonix recomputes the window
(drawn dashed on the window figure; `*_after_*` columns in `mem_<well>.csv`) and, for each
fracture set, the slip tendency before and after and the least pressure change of the same sign
that makes the set slip (Coulomb, with the set's friction and cohesion). C44 reports per set the
samples critically stressed before and after (information).

```yaml
  pressure_change:
    delta: "6 MPa | user_instruction | injection"
    unit: Sand
    fractures:
      - {name: F1_parallel, dip: "60 deg | ...", dip_azimuth: "110 deg | ...", friction: "0.6 ratio | ..."}
```

### 2.27.4 Monte Carlo uncertainty of the MEM

The `uncertainty` block (section 2.14) samples MEM parameters like any other: paths such as
`mem.units.Sand.ucs.value`, `mem.units.Shale_B.friction_angle.value`,
`mem.stress.shmax_azimuth` or `mem.friction`. `stratonix ensemble` builds the MEM of every
member: the MEM's key numbers (Pp, Shmin, SHmax, collapse and breakdown EMW at the polar depth,
after the pressure change, the fracture sets' least change to slip, the fitted strains) get
statistics and first-order sensitivity indices, and
`ensemble/mem_window_percentiles_<well>.csv` holds P10, P50 and P90 of kick, collapse, losses
and breakdown at every sample of the first well.

### 2.27.5 Cross-check against Techlog

On well 58-32, with the same inputs, Stratonix and Techlog 2024.7 (Wellbore stability analysis,
vertical hole) agree within 0.001 ppg for kick, losses, breakdown and the Mohr-Coulomb and
Modified Lade collapse, within 0.015 ppg for Mogi-Coulomb (Stratonix slightly higher), and
within 0.001 ppg after a 1000 psi depletion with a stress-change ratio of 0.67; their poroelastic
horizontal stresses agree within 0.013 %. Test `test_v5_mem` (M15, M16) keeps six of these depths
as reference values; STX-TN-18 section 19 gives the method and the overburden difference (Techlog
starts the rock column at its first 10-ft sample below the air gap).

## 2.28 Injection pressure and fault stability (geomechanics, in progress)

`stratonix simulate model.yaml -o out/sim1` takes the description's `simulate` block (STX-TN-19) and
calculates how pressure spreads from wells through a mesh with clean faults, and how much of the
pressure change to fault slip is left. With `mechanics: {coupling: one_way}` it also calculates the
movement of the rock and the change of its stress. `stratonix build` only checks the block. Example:
`injection_near_fault` (about one minute).

- **Mesh** (`simulate.mesh`). `source: generate` makes it from the model: give the cell size at faults,
  at wells and far away, the thickest layer (`layers.default`, and thinner ones by unit), and the rock
  added below and around the model (`burden`). Cells at the faults should be several times smaller than
  the faults are long: `polygonal_faults`, with faults 600 m long, needs about 75 m. If a few cells come
  out wrong, sizes up to 20 % smaller are tried, and the report says so. `source: file` reads a `.msh` or `.vtu` file; name the
  tag of every unit and of both walls of every fault, or of one shared surface.
- **Rock.** Constants per unit (`simulate.units`), or names of grid properties (`simulate.properties`,
  for example `permeability: PERMX`), which are read in the grid column at each cell, in the same unit:
  mean values, and the harmonic mean for `vertical_permeability` and `young`. Where the grid has no value, the
  constant of the unit is used, and the report says in how many cells. Without a vertical
  permeability the permeability is used in every direction. `permeability` holds along the layers of the unit and
  `vertical_permeability` across them, also where they dip. Without `pore_compressibility` it follows
  from `young`, `poisson` and `biot`. Nothing is defaulted: what is missing is refused, by unit and name.
- **Fluid.** Without `simulate.co2` or `simulate.gas` there is one fluid, brine, and CO2 is a volume of brine: rate / `injected_density`.
- **CO2 and brine** (`simulate.co2`). Two fluids that do not mix: CO2 rises, spreads under the seal, enters a tighter rock only above
  its entry pressure, and is partly trapped once brine follows it. Example: `co2_near_fault` (about 20 seconds).
  - `co2`: `density` and `viscosity`, as one value or as a table by `pressure`; one value may have a `compressibility`. They are
    your values for the temperature of the reservoir; Stratonix has no table of its own. The `stress` block must give the
    pore pressure, and `fluid.density` the density of the brine.
  - `curves` for every unit: `residual_water`, `residual_co2` (the most that stays trapped, after Land 1968), `water_exponent`,
    `co2_exponent`, `co2_end_point` (Corey curves), `entry_pressure`, and `pore_index` (Brooks-Corey) or `van_genuchten` (its m;
    `entry_pressure` is then 1 / alpha). Or a `table` with `co2_saturation`, `water_permeability`, `co2_permeability` and
    `capillary_pressure`. `like: <unit>` takes from another unit what is not given.
  - `curves` for every fault: its rock has an `entry_pressure` of its own, which must be given.
  - `co2.before` puts CO2 at rest above a `free_water_level` in a unit. Without it there is brine alone.
  - Results: CO2 that can move and that is trapped, CO2 in every unit and through every fault (`co2.csv`), the outline of the
    plume on the map (`plume_outline.csv`, at the saturation `co2.outline`), saturation and both pressures for ParaView, and a figure.
  - Mechanics and margins take the mean of the two pressures by saturation. `contact_depth` and `injected_density` are not used.
  - CO2 does not dissolve in the brine, and brine does not dry out into the CO2. The weight of the rock does not change with the CO2 in it.
  - A plume is often thinner than a cell. Its reach then depends on the thickness of the layers under the seal: compare two meshes.
- **Any gas and brine** (`simulate.gas`, instead of `simulate.co2` and `simulate.fluid`). CO2, methane, hydrogen, helium or a mixture.
  Density, viscosity and heat follow from composition, temperature, pressure and salinity, and the gas dissolves in the brine
  (STX-TN-20). Example: `hydrogen_store` (about 80 seconds).
  - `injected`: mole fractions that add up to 1, for example `{hydrogen: 0.9, methane: 0.1}` with units and sources as elsewhere.
    A well may have a `gas` of its own. A negative rate takes out what flows there, gas and brine.
  - `salinity` in kg of NaCl per kg of brine; `temperature: {surface, gradient}`, or `simulate.temperature` where heat is solved.
  - `before` with `initial` puts gas at rest above a `free_water_level`. `dissolves: false` turns dissolution off. `diffusion` per
    unit (`m2/s`, porosity included) spreads dissolved gas.
  - `curves` as above; `residual_gas`, `gas_exponent`, `gas_end_point`, `gas_saturation` and `gas_permeability` are accepted too.
  - Results: `gas.csv` with every gas of the mixture (put in, can move, trapped, dissolved, lost, taken out), and for ParaView the
    saturation, mole fractions and dissolved gas.
  - `saturation_change` (also in `co2`; 0.2 when not given) limits the time steps. Dissolution needs smaller ones, for example 0.05.
  - All the brine around a node counts as mixed with its gas, so large cells dissolve too much: compare two meshes. A little
    CO2 in a high-pressure gas of other kinds dissolves up to 20 % too well (STX-TN-20 section 8). Rock near wells does not dry out. The equations hold from 0 to 150 degC and up to 70 MPa.
- **Wells.** Each completion has a `schedule` of rates (mass, or volume at reservoir conditions; negative
  for production), and optionally `max_pressure`, the highest pressure in the hole. At the limit the
  rate falls; it returns when it can. A limit needs `radius` and the pore pressure of the `stress` block.
- **Faults.** Give `permeability` and `thickness` of the fault rock per fault, or a `fault_rock` block with
  clay fractions and a thickness ratio (Manzocchi et al. 1999). `permeability_along` adds flow along the fault.
- **Sides.** Every run is made twice, with the outer sides held at the initial pressure (open) and closed.
- **Mechanics** (`mechanics: {coupling: one_way}`). Every unit then needs `young`, `poisson`, `biot` and
  `density`. The pressure change is the load. No rock moves across the outer sides, the base is fixed,
  the top is free, and faults are bonded unless `simulate.faults` says otherwise: their walls are held
  together by springs, 1000 GPa/m unless `normal_stiffness` and `shear_stiffness` are given.
- **Faults that slide** (`model: friction` in `simulate.faults`). Give `friction`, `cohesion` and both stiffnesses.
  A point sticks until its shear stress reaches cohesion plus friction times the effective normal stress; then
  it slides, and the rock around it takes over the rest. The pressure in the fault is the mean of its two walls
  (`pressure: mean`) or the higher one (`pressure: higher`). Optional: `tensile` (effective tension before it
  opens; once open, tensile strength and cohesion are gone), `dilation_angle` (it opens as it slides), and
  `friction_after` with `weakening_slip` (friction falls evenly over that slip). Weakening needs cells at the
  fault several times smaller than the patch in which slip starts; if they are too large the run is refused,
  with the size it needs. This is slow slip in balance at every output time, not an earthquake.
- **Two-way coupling** (`mechanics: {coupling: two_way}`). The pores also open and close as the rock is strained, so
  pressure and movement are solved in turn within every time step. It takes roughly ten times longer than
  one-way coupling. Use it where rock hardly drains, where the reservoir is small against the rock around it, or to
  see how much it matters. Pressure can then truly fall a little in caprock while injection goes on. Storage comes
  from porosity, fluid compressibility, `biot`, `young` and `poisson`; `pore_compressibility` is not used.
- **Plastic rock** (`ucs` and `friction_angle` of a unit). The unit then yields where its stress reaches the
  Mohr-Coulomb strength; the other units stay elastic. Optional: `dilation_angle` (0 if not given: it yields
  without swelling) and `tensile` (the largest effective tension; at most, and if not given,
  `ucs` / (N - 1), with N = (1 + sin(friction_angle)) / (1 - sin(friction_angle))). The report gives the share of the unit at its strength and the
  largest plastic shear strain. Strength does not fall with strain. If the stress before injection is
  already beyond the strength, C53 fails and says so. Do not read much into the strain in the cells at a
  well: the bore hole itself is not in the mesh.
- **More rock laws**, each switched on for a unit by its keys. A unit has one of them, or is plastic:
  - *Strength that falls with slip*: `ucs_after`, `friction_angle_after` and `softening_slip`, with `ucs` and
    `friction_angle`. The strength falls evenly while a shear band one cell wide slips that far, so the result hardly depends
    on the cell size. Cells that are too large would snap; the run is then refused, with the size it needs.
  - *Rock that compacts* (modified Cam-Clay), such as chalk or loose sand: `critical_slope` (shear stress over mean effective
    stress at which it flows without change of volume), `plastic_compressibility` (loss of volume per unit of the logarithm of
    stress: (lambda - kappa) / (1 + void ratio)), and either `overconsolidation` (how many times its present stress the rock
    has borne; 1: it compacts at once) or `yield_pressure` for the whole unit. Use `overconsolidation` where the unit lies at different depths.
  - *Salt that creeps*: `creep_rate` at the shear stress `creep_stress`, and the power `creep_exponent`; only in units of the
    `salt` block, because salt starts with equal stresses. With `simulate.temperature`, `creep_activation` (kJ/mol) and
    `creep_temperature` (where `creep_rate` was measured) make warm salt creep faster. With one-way coupling, pressure changes
    evenly between two output times: put output times where the injection changes.
  - *Layered rock*, such as shale: `young_across`, `poisson_across` (narrowing along the layers over shortening across
    them, under a load across) and `shear_across`; `young` and `poisson` then hold along the layers. The layers follow the
    top and base of the unit. Layered rock stays elastic.
- **Temperature** (`simulate.temperature`). The injected fluid cools or warms the rock, and the rock shrinks or
  swells. Give the temperature before injection as `{surface, gradient}`, or `{from: heat}` for the present
  temperature of the `heat` block; `fluid.heat_capacity` (per volume, `MJ/m3/K`); `conductivity`, `heat_capacity`
  and, with mechanics, `thermal_expansion` for every unit, all for the rock with its fluid; and the
  `temperature` of the fluid of every injection well where it enters the rock. That is not the temperature at
  the wellhead: the fluid warms on its way down. Cooling lowers the horizontal stress, by roughly 0.13 MPa per
  kelvin for rock of 10 GPa, so it matters near the well. The cold zone is small: cells at the well must be
  smaller than it is wide, or the cooling is spread too thin. Viscosity and density do not change with temperature.
- **Weak cells** (`model: weak_cells`). The cells beside the fault become softer by as much as the two
  stiffnesses give. Meant for comparison and coarse models. They show no slip.
- **Stress before injection** (`initial_stress`). `method: balance` starts from the `stress` block (also
  `from_mem`) and removes, elastically, what is not in balance with the weight of the rock, the folds and
  the faults. `method: gravity_and_strain` takes the weight of the rock and one sideways strain for the
  whole block, fitted to the stress block along the wells; it is meant for comparison. The top of the mesh
  carries the stress block's vertical stress there (the sea). Salt (the `salt` block) starts with equal
  stresses in all directions. C52 compares the result with the stress block along every well, or along the
  well of the earth model. A failure usually means that `density` and the vertical stress disagree, or that
  the stress differs strongly between neighbouring units. It is reported, never corrected.

**Results.** `simulate_report.txt` holds the inputs used, the pressures, the margins and the checks.
`simulate/` holds `wells.csv`, `faults.csv`, `fault_points.csv` (points at a fixed spacing on every
fault, the same for every mesh), and the cells and fault walls at every output time for ParaView
(`.pvd`). `figures/` holds curves per well and per fault. Pressures are changes against the state before
injection.

With mechanics there are also `initial_stress.csv` (along the wells: given and balanced stress),
`fault_stress.csv` (smallest margin per fault and time from the calculated stress), `fault_points_stress.csv`
(normal and shear stress and margin on both walls at the points of `fault_points.csv`) and
`cells_before.vtu`; the cells carry displacement, total stress and change of strain (compression
positive). The report repeats the last output time with the sides at twice the distance: the margins should
hardly change. If they do, increase `burden.sides`. Plastic units add `plastic_shear_strain_1e-6` and `at_its_strength`
to the cells, and temperature adds `temperature_change_K` to their nodes.

**Going on from an earlier run.** Every run keeps its state at each output time in `simulate/restart`. `--restart` goes on from there,
into a new folder:

```
stratonix simulate model.yaml -o out/sim2 --restart out/sim1
```

- After a run that was stopped, use the same description. The output times that were reached are not calculated again.
- To go on longer, or with other rates, add later output times or change the schedule after the last output time reached.
  Everything before that time, and the rest of the description, must stay as it was; otherwise the run is refused with the reason.
- The result is the same, byte by byte, as that of one run without a stop.
- The version of Stratonix must be the same. `--no-restart-files` leaves the files out.

**Many simulations.** `stratonix ensemble model.yaml -o out/ens --simulate` also runs the `simulate` block of every member
(or set `simulate: true` in the `uncertainty` block). Without it only the models are built, because each member takes the time of a whole
simulation. Parameters of the block are named by unit, well or fault, for example `simulate.units.Reservoir.permeability` or
`simulate.wells.I1.schedule.0.rate` (periods count from 0). For open and for closed sides the statistics then hold, for every fault, the
highest pressure rise, the smallest margin and, where it slides, the sliding area and slip; the highest uplift; and with gas what was
put in, trapped, dissolved and taken out, the size of the plume, and gas through faults. `simulations/` has the report and tables of every
member, without cells for ParaView.

**Margins.** The margin is what is left of the smallest pressure change to slip or opening. It is given
twice: with total horizontal stress following the pressure as in a wide, flat reservoir without
sideways strain, and with total stress held. The first is not valid at the edges of a reservoir or
where a fault offsets it. Neither is always the cautious one. With `fluid.contact_depth`, the
pressure of a CO2 column above that depth is added in the units of the completions; this is an
assumption and is given in a column of its own.

With mechanics, prefer the margin from the calculated stress. It is taken on every wall face with the
stress of the rock behind it. The pressure in the fault is the mean of its two walls, or the higher one with
`pressure: higher`; the margin with the higher one is always given too. Where a fault cuts a reservoir,
stress peaks at the corners and grows with finer cells. Compare meshes at the fixed points. A frictional
fault gives its own stresses instead, and its margin is zero where it slides.

**Slip.** For frictional faults the report and `fault_slip.csv` give the sliding and open area, the largest slip
and the opening at every output time; `fault_nodes.csv` gives state, slip with its direction, stresses and margin at
every fault node, and the fault walls for ParaView carry the same. If the stress before injection is already
beyond the friction, C53 fails and says where: change neither to make it pass without a reason, because one of the
two is wrong.

**Cell size.** Pressure moves only metres into caprock in years. Cells at the fault that are much
thicker than that smear it, so compare a run with smaller cells before using margins in caprock.

# 3. Running

| Command | What it does |
|---|---|
| `stratonix validate model.yaml` | schema and semantic rules only |
| `stratonix build model.yaml -o out/run1` | build, run every check, write summary, checks report, summary table, figures and the exports listed in the description, and `manifest.json` |
| `stratonix section model.yaml -o out/s1 --line "x1,y1;x2,y2;..."` | one section along any polyline (or `--name` of a section in the description) |
| `stratonix export model.yaml -o out/e1 --formats petrel,vtk` | exports only |
| `stratonix package model.yaml -o out/delivery --config package.yaml --zip` | delivery package (section 6) |
| `stratonix state model.yaml --age 45 -o out/45Ma` | the model at an event of its timeline, with its package (2026.2) |
| `stratonix simulate model.yaml -o out/sim1 [--restart out/sim0] [--threads N] [--no-figures]` | pressure from wells on a mesh with clean faults, movement and stress of the rock, and the margin to fault slip (2.28) |
| `stratonix fluid --gas co2 --pressure 10,20 --temperature 50 [--salinity 1] [-o out.csv]` | properties of a gas (`methane=0.4,hydrogen=0.6` for a mixture) and of brine, and how much of the gas the brine holds; MPa, degC, mol of NaCl per kg of water (STX-TN-20) |
| `stratonix ensemble model.yaml -o out/ens [--members N] [--seed S] [--simulate]` | the seeded ensemble of the description's uncertainty block (2026.3); with `--simulate` also a simulation for every member |
| `stratonix verify out/run1/manifest.json` | checks every file against its SHA-256 |
| `stratonix plugins` | lists structure builders, kinematics, hanging-wall fields, exporters, importers, checks |
| `stratonix bench --spacing 100,50` | timings of the kernels |

Options common to building commands: `--threads N` (results never depend on it),
`--reference-kernels` (plain reference implementations, slower; for checking), `--no-figures`.
Output folders must be new or empty: Stratonix never overwrites an issued output.

Exit codes: 0 success; 2 a check failed (nothing exported); 3 invalid description or input
sharing status unknown; 4 a check failed in packaging; 5 function not available; 6 package
identifier scan failed; 1 any other error. The message names the cause.

# 4. Reading the checks report

`checks_report.txt` lists every check with its value, tolerance (and where the tolerance came
from: your description or a Stratonix default) and PASS, FAIL or INFO. A single FAIL stops the
exports and figures.

| Check | Fails when |
|---|---|
| C1 thickness | a unit has less than the minimum thickness somewhere in a fault block |
| C2 crossing | two horizons cross |
| C3 offset outside tips | a horizon is offset beyond a fault's tip line |
| C4 throw | the throw measured at a horizon differs from the fault's profile |
| C5 wells | a control-well top is missed by more than the tolerance (check wells are reported only) |
| C6 top/base unoffset | the top or base horizon is offset and `intended_offset` is not set |
| C7 faults in domain | a fault plane leaves the domain or its mesh is degenerate |
| C8 fault intersections | two faults intersect without an abutting rule |
| C9 closure | INFO: crest, spill point, closure, area; FAIL only against targets you set |
| C10 fault scaling | WARNING: a fault's displacement-length ratio is outside the stated range |
| C11 fault system | throw jumps across a branch line or a relay |
| C12 area | a fold mechanism changes a unit's area beyond the tolerance |
| C13 thickness restored | a series relation leaves a negative thickness |
| C14 truncation order | a truncation contradicts the age order |
| C15 salt volume | salt is created or lost by the bodies and their withdrawal |
| C16 solid thickness | compaction and decompaction change a unit's grain thickness |
| C17 restorability | a state of the timeline does not build, or the present state differs from the model |
| C18 balance | WARNING: line length or area differs between present and restored |
| C19 juxtaposition | the units on a fault's walls disagree with the restored stratigraphy |
| C20 tendencies | a slip or dilation tendency lies outside its bounds |
| C21 data misfit | fewer than 95 % of the data with an uncertainty lie within 3 sigma, or an exact datum is missed |
| C22 conditioning | a fitted parameter did not converge strictly inside its range (WARNING when the reduced chi2 exceeds 4) |
| C23 cell volumes | an active grid cell has a volume of zero or less |
| C24 inverted cells | an active grid cell is inverted (corner order or corner Jacobian) |
| C25 fault faces | a fault face of the grid lies off its fault surface by more than 1 % of the cell size |
| C26 topology | units in contact inside one fault block are not adjacent in the column, and no unconformity (change of series) or terminating unit explains it |
| C27 watertight | a horizon edge ends further than the tolerance from any fault, other horizon or the domain boundary (`checks.tolerances.watertight`, default half the surface spacing) |
| C30 bodies | a body has no volume inside the model (bodies thinner than half the grid spacing are reported) |
| C29 potential fields | WARNING: the stations' reduced chi-square exceeds 2 |
| C28 posterior | a parameter's split R-hat is 1.01 or more, or its effective sample size is below 100: run the sampler longer |
| C41 MEM consistency | more than `checks.tolerances.mem_violations` (2 %) of the MEM's samples are outside a physical bound or the frictional limit |
| C42 MEM calibration | a pressure or stress measurement differs from the MEM by more than the tolerance, or a FIT exceeds the breakdown pressure |
| C43 mud-weight window | a drilled mud weight or recorded event disagrees with the window |
| C44 fracture slip under the pressure change | information: samples where a fracture set is critically stressed before and after `mem.pressure_change` |
| C45 critical pressure | with total stress held, the exact pressure to slip differs from the simple formula, or a reported pressure exceeds the pressure to opening (only with `stress.pressure_change`) |
| C46 clean faults | `simulate` only: a wall node is off its fault, or a cell crosses a fault or a unit boundary (information for a mesh from a file) |
| C47 cells | `simulate` only: a cell is folded or empty, cells do not fit together, or an angle is below `simulate.mesh.smallest_angle` |
| C48 walls cover each other | `simulate` only: part of a fault wall has no partner |
| C49 volume balance | `simulate` only: injected volume differs from stored plus outflow by more than 1e-6 |
| C50 no pressure below the initial value | `simulate` only, without production: a pressure falls below its initial value (information with two-way coupling) |
| C51 open against closed sides | `simulate` only: reports the largest difference at each fault |
| C52 initial stress | `simulate` with mechanics: the stress before injection is not in balance, or differs from the stress block along a well by more than `checks.tolerances.initial_stress` (0.5 MPa) |
| C53 no pressure change, no movement | `simulate` with mechanics: the rock moves or a fault slips without a pressure change |
| C54 friction limit | `simulate` with frictional faults: a closed fault carries more shear stress than its friction allows, or more tension than its tensile strength |
| C55 every step converged | `simulate` only: a time step of the pressure did not converge (it is not written), or the mechanics did not |
| C56 coupling off gives the one-way result | `simulate` with two-way coupling: its time steps, with rock that answers as one-way coupling assumes, give other pressures than a one-way run |

Targets are reported, never used to tune the model.

# 5. Exporting

Choose formats with `--formats` or the description's `outputs.exports`. `petrel` selects the
Petrel set. Every export folder has a `README.txt` giving coordinate system, vertical datum,
units, z convention (elevation, negative below the datum), grid geometry, undefined values and,
for each file, the Petrel import option.

| Id | Files |
|---|---|
| `irap_ascii` | faulted horizons with fault gaps (undefined 9999900.0); per-block surfaces for horizons a fault offsets |
| `zmap` | faulted horizons (null -99999.0) |
| `fault_polygons_irap` | fault polygons per horizon (IRAP classic lines) |
| `fault_sticks_irap`, `petrel_points` | fault sticks as IRAP lines, and as points with Fault and Stick attributes |
| `gocad_tsurf` | fault planes clipped to the tip line, faulted horizons; vertex properties |
| `well_heads`, `well_tops` | Petrel well heads (and paths of deviated wells), well tops |
| `vtk` | VTU surfaces and wells, VTI voxel grid, PVD collection, ParaView Python state |
| `obj`, `stl`, `csv`, `geojson` | neutral surfaces, nodes with depth and block, outlines |
| `gempy`, `loopstructural` | input sets sampled from the model for those modellers |
| `fault_horizon_lines` | `faults/fault_horizon_lines.csv`: where each fault cuts each horizon, hanging wall and footwall apart, as open polylines on the fault surface (fault, horizon, side, part, point, x, y, depth positive down); not in the `petrel` set, ask for it by id |

From 2026.2 the exports add, where the description asks for them:

- `porosity/` (compacting units), `isopachs/` and `lines/` (stratal terminations), and
  `curvature/` (nine grids per horizon), all IRAP classic;
- fault attributes as VTK point data on the fault surfaces;
- `csv/<fault>_fault_attributes.csv`, one row per surface node.

From 2026.3, with a `grid` block (2.13):

| Id | Files |
|---|---|
| `grdecl` | `grid/<model>_grid.grdecl`: SPECGRID, COORD, ZCORN, ACTNUM (depth positive down), ZONE, BLOCK, FACIES and the real properties with unit and evidence in comments, MULTX, MULTY and FAULTS; missing values written as -999.25 and explained in the header |
| `grid_vtk` | `grid/grid_cells.vtu` (hexahedra) and, with `tetrahedral: true`, `grid/grid_tetrahedra.vtu` |
| `resqml` | RESQML 2.0.1 EPC and HDF5 (IJK grid, split coordinate lines, properties). It needs a build with FESAPI (`STRATONIX_WITH_FESAPI`); other builds say so and write nothing |

Load into Petrel with the Petrel import checklist: it gives the dialog option for each file and
what to look at to confirm a correct load.

# 6. Packaging for delivery

`stratonix package` writes a folder for an external recipient: README (status, coordinate system,
datum, z convention, units, grid spacing, horizons, units and faults, evidence classes in plain
words, assumptions, limitations, terms of use, contact), `parameters.csv`, checks report, summary,
the description, exports, figures and `manifest.json`; optionally a zip. Before building it lists
every input's sharing status and stops on `unknown`. After writing it translates internal labels
and scans every text file and file name for banned patterns (register identifiers, internal note
numbers, local paths, and your own list); a hit rejects the package. Without approved terms of use
the package is marked DRAFT. Settings: `docs/package_config.md`.

# 7. Known limitations

- Hanging-wall fields: phases and growth need `layer_rigid` hanging walls; rigid, shear and
  fold-kinematic faults take one event, after all deposition.
- Restoration is geometric (kinematic), not mechanical. Area balance of growth strata is reported
  for the syn- and post-kinematic units, not tested.
- Compaction is not carried across faults that moved during burial.
- Fault rock needs a restored stratigraphic column: implicit models report SGR and CSP as
  missing.
- Stress and pore pressure are laterally uniform: proportional to depth, or (from 2026.5) the 1D
  MEM's profile of one well applied across the model.
- The 1D MEM is isotropic and elastic: no thermal or chemical effects at the borehole wall, no
  weak bedding planes, no unloading in Bowers' method; the wall is impermeable.
- Dip-slip moves the hanging wall down the dip; vertical offset moves it straight down. They differ
  by up to a few metres on dipping horizons.
- A fault's throw must change by less than 1 m per metre of slip; elliptical dip profiles are
  refused for that reason.
- Where a reverse fault repeats a horizon, grids keep the upper occurrence (reported as overlap
  nodes).
- At most 64 faults per model.
- Grids follow faults oblique to the lattice in stair steps, and are of the present-day model
  only. RESQML export needs a build with FESAPI; validation against the RESQML schemas needs the
  Energistics schema files.
- A unit that thins out within a series must be declared in `implicit.isochore_horizons`.
- Sensitivity gives first-order indices only; the key numbers are those of the summary table.
