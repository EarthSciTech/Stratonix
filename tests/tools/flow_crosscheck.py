#!/usr/bin/env python3
"""Cross-check of `stratonix simulate` against OPM Flow, an open reservoir simulator that reads ECLIPSE decks
(STX-TN-20 section 9). OPM Flow is a test tool only: pip install opm-simulators opm (Python 3.13).

A flat reservoir of 50 m under a seal, a well in its middle, gas for two years and eight years of rest. Both programs
work on the same control volumes: around every node of the mesh the deck has a cell. Three comparisons:
  co2, hydrogen   every program with its own fluid properties (CO2STORE, H2STORE in Flow) and with dissolution
  tables          CO2 with dissolution; the deck holds the properties of Stratonix as black-oil tables (PVTO, PVDG), so what
                  differs is the solver alone. This deck has no keyword of OPM's own: ECLIPSE 100 can read it too.
  geos            the case co2 against the tables that GEOS gave for it (tests/data/geos, by tests/geos/geos_cases.py): needs no other program
Usage: flow_crosscheck.py <stratonix> <output folder> [--decks-only] [--cases co2,hydrogen,tables]
"""
import argparse, csv, pathlib, re, subprocess, sys, tempfile

HALF = [0, 20, 45, 75, 110, 150, 200, 260, 330, 420, 540, 700, 950, 1350, 2000, 3200, 5500, 10000]
LINES = [-v for v in HALF[:0:-1]] + HALF
FAULT, FAULT_PERMEABILITY, FAULT_THICKNESS = 1150.0, 0.01, 1.0  # m east of the well, mD, m
LAYERS = [5.0 * k for k in range(11)]
TOP, POROSITY, KH, KV = 1000.0, 0.2, 200.0, 20.0
PRESSURE = 10.0  # MPa at the top; 0.01 MPa/m below
TEMPERATURE, MOLALITY = 50.0, 1.0
PORE = 4.0e-10  # 1/Pa
RESIDUAL_WATER, EXPONENT_WATER, EXPONENT_GAS, END_GAS, ENTRY, INDEX = 0.2, 4.0, 2.0, 0.5, 0.005, 2.0
RATE = {"co2": 0.2e9, "hydrogen": 4.0e6}  # kg/yr
YEAR = 365.25
TIMES = [0.25, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 5.0, 7.5, 10.0]  # yr
SRC = " | assumed | cross-check"


def fluid(stx, gas, pressures, temperature=TEMPERATURE, salinity=MOLALITY):
    path = pathlib.Path(tempfile.mkdtemp()) / "fluid.csv"
    r = subprocess.run([stx, "fluid", "--gas", gas, "--pressure", ",".join(f"{p:.9g}" for p in pressures), "--temperature", f"{temperature:.9g}", "--salinity", f"{salinity:.9g}", "-o", str(path)],
                       capture_output=True, text=True)
    if r.returncode:
        sys.exit("stratonix fluid: " + r.stderr + r.stdout)
    return list(csv.DictReader(path.open()))


def columns(fault):
    """The nodes from west to east; a fault has one on each of its walls."""
    return sorted(LINES + [FAULT, FAULT]) if fault else LINES


def mesh(path, fault):
    X = columns(fault)
    nx, ny, nz = len(X), len(LINES), len(LAYERS)
    number = lambda i, j, k: 1 + i + nx * (j + ny * k)
    elements = []
    for k in range(nz - 1):
        for j in range(ny - 1):
            for i in range(nx - 1):
                if X[i] == X[i + 1]:  # the fault: one face on each wall, the footwall in the west
                    for wall in (0, 1):
                        q = i + wall
                        elements.append("3 2 %d %d %d %d %d %d" % (100 + wall, 100 + wall, number(q, j, k), number(q, j + 1, k), number(q, j + 1, k + 1), number(q, j, k + 1)))
                    continue
                n = [number(i, j, k), number(i + 1, j, k), number(i + 1, j + 1, k), number(i, j + 1, k)]
                elements.append("5 2 1 1 " + " ".join(map(str, n + [v + nx * ny for v in n])))
    with open(path, "w") as f:
        f.write("$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes\n%d\n" % (nx * ny * nz))
        for k in range(nz):  # from the base up
            for j in range(ny):
                for i in range(nx):
                    f.write("%d %.6f %.6f %.6f\n" % (number(i, j, k), X[i], LINES[j], -(TOP + LAYERS[-1]) + LAYERS[k]))
        f.write("$EndNodes\n$Elements\n%d\n" % len(elements))
        for e, text in enumerate(elements):
            f.write("%d %s\n" % (e + 1, text))
        f.write("$EndElements\n")


def fault_blocks():
    """The fault of the model and that of the simulation."""
    q = lambda v: '"' + v + SRC + '"'
    model = f"""faults:
  - name: F1
    age: {q("1 ordinal")}
    geometry: {{type: planar, reference_point: {q("[%g, 0] m" % FAULT)}, reference_depth: {q("1000 m")}, strike: {q("0 deg")}, dip: {q("90 deg")}}}
    extent:
      upper_tip: {{rule: horizon, horizon: Top_Reservoir, offset: {q("-100 m")}}}
      lower_tip: {{rule: horizon, horizon: Base_Reservoir, offset: {q("100 m")}}}
      length: {q("18000 m")}
      tip_line_shape: elliptical
    throw: {{max: {q("1 m")}, profile_dip: {{type: flat_topped, taper: {q("0.3 fraction")}}}, profile_strike: {{type: elliptical}}}}
    slip_mode: dip_slip
    hanging_wall: {{type: rigid}}
"""
    run = f"""  faults:
    - {{fault: F1, model: bonded, permeability: {q("%g mD" % FAULT_PERMEABILITY)}, thickness: {q("%g m" % FAULT_THICKNESS)}, curves: {{like: Reservoir, entry_pressure: {q("0.3 MPa")}}}}}
"""
    return model, run


def description(gas, mesh_path, hole, fault):
    q = lambda v: '"' + v + SRC + '"'
    R = 10100
    in_model, in_run = fault_blocks() if fault else ("", "")
    return f"""stratonix_schema: 1
model: {{name: flow_crosscheck_{gas}, version: "1.0.0", status: DESIGN, title: "Cross-check with a flow simulator"}}
crs: {{name: "local engineering frame", epsg: 0, vertical_datum: "model datum, z = 0", length_unit: m}}
domain: {{origin: {q(f'[-{R}, -{R}] m')}, size: {q(f'[{2 * R}, {2 * R}] m')}, depth_range: {q('[0, 1500] m')}, grid_spacing: {q('100 m')}}}
wells:
  - name: I1
    role: control
    head: {q('[0, 0] m')}
    tops: {{Top_Reservoir: {q('1000 m')}, Base_Reservoir: {q('1050 m')}}}
    completions: [{{name: C1, top: {q('1000 m')}, base: {q('1050 m')}}}]
stratigraphy:
  above_top_name: Seal
  below_base_name: Base
  reference: {{well: I1}}
  horizons: [{{name: Top_Reservoir, intended_offset: true}}, {{name: Base_Reservoir, intended_offset: true}}]
  units: [{{name: Reservoir, top: Top_Reservoir, base: Base_Reservoir}}]
structure:
  regional: {{type: planar, dip: {q('0 deg')}, dip_azimuth: {q('90 deg')}}}
{in_model}frame: {{fixed: {{well: I1}}}}
stress:
  regime: {{sv_gradient: {q('22.5 MPa/km')}, shmax_ratio: {q('0.85 ratio')}, shmin_ratio: {q('0.72 ratio')}, shmax_azimuth: {q('20 deg')}}}
  pore_pressure_gradient: {q('10 MPa/km')}
  friction: {q('0.6 ratio')}
simulate:
  mesh: {{source: file, path: "{mesh_path}", length_unit: m, units: {{Reservoir: 1}}{", faults: {F1: {walls: [100, 101]}}" if fault else ""}}}
  gas:
    injected: {{{gas}: {q('1 fraction')}}}
    salinity: {q('%.12g fraction' % (MOLALITY * 0.0584428 / (1 + MOLALITY * 0.0584428)))}
    saturation_change: {q('0.05 fraction')}
    temperature: {{surface: {q('%g degC' % TEMPERATURE)}, gradient: {q('0 K/km')}}}
  units:
    - {{unit: Reservoir, permeability: {q('%g mD' % KH)}, vertical_permeability: {q('%g mD' % KV)}, porosity: {q('%g fraction' % POROSITY)}, pore_compressibility: {q('%g 1/Pa' % PORE)},
       curves: {{residual_water: {q('%g fraction' % RESIDUAL_WATER)}, residual_gas: {q('0 fraction')}, water_exponent: {q('%g ratio' % EXPONENT_WATER)}, gas_exponent: {q('%g ratio' % EXPONENT_GAS)}, gas_end_point: {q('%g ratio' % END_GAS)},
                entry_pressure: {q('%g MPa' % ENTRY)}, pore_index: {q('%g ratio' % INDEX)}}}}}
    - {{unit: Seal, permeability: {q('1e-6 mD')}, porosity: {q('0.01 fraction')}, pore_compressibility: {q('1e-10 1/Pa')}, curves: {{like: Reservoir, entry_pressure: {q('5 MPa')}}}}}   # not in the mesh
    - {{unit: Base, permeability: {q('1e-6 mD')}, porosity: {q('0.01 fraction')}, pore_compressibility: {q('1e-10 1/Pa')}, curves: {{like: Reservoir, entry_pressure: {q('5 MPa')}}}}}
  mechanics: {{coupling: none}}
{in_run}  sides: [open, closed]
  wells:
    - well: I1
      completion: C1
{'      radius: ' + q('0.1 m') if hole else ''}
      schedule:
        - {{from: {q('0 yr')}, rate: {q('%.9g kg/s' % (RATE[gas] / YEAR / 86400))}}}
        - {{from: {q('2 yr')}, rate: {q('0 kg/s')}}}
  output: {{times: {q('[%s] yr' % ', '.join('%g' % t for t in TIMES))}}}
"""


def deck(stx, gas, own_tables, fault):
    """The deck, and the density of the gas at the standard conditions of the deck."""
    X = columns(fault)
    nx, ny, nz = len(X), len(LINES), len(LAYERS)
    halves = lambda at: [(at[min(i + 1, len(at) - 1)] - at[max(i - 1, 0)]) / 2 for i in range(len(at))]
    width, breadth = halves(X), halves(LINES)
    thick = [(LAYERS[min(k + 1, nz - 1)] - LAYERS[max(k - 1, 0)]) / 2 for k in range(nz)]
    std = fluid(stx, gas, [0.101325], 15.56)[0]
    std_gas, std_brine = float(std["gas_density_kg_m3"]), float(std["brine_density_kg_m3"])
    lines = lambda v: "\n".join(" " + " ".join("%.9g" % x for x in v[k:k + 10]) for k in range(0, len(v), 10))
    # the first layer of the deck is the top one
    dx = [w for k in range(nz) for j in range(ny) for w in width]
    dy = [breadth[j] for k in range(nz) for j in range(ny) for i in range(nx)]
    # the centre of a cell between unlike neighbours is not its node: the conductances are those between the nodes
    # and across a fault that of its rock
    across = FAULT_PERMEABILITY / FAULT_THICKNESS / KH
    closer = lambda size, at: [(size[i] + size[i + 1]) / 2 * (1 / (at[i + 1] - at[i]) if at[i + 1] > at[i] else across) for i in range(len(at) - 1)] + [1.0]
    side, front, down = closer(width, X), closer(breadth, LINES), closer(thick, LAYERS)
    mx = [w for k in range(nz) for j in range(ny) for w in side]
    my = [front[j] for k in range(nz) for j in range(ny) for i in range(nx)]
    S = [k / 40 for k in range(41)]
    kw = lambda s: max(0.0, (s - RESIDUAL_WATER) / (1 - RESIDUAL_WATER)) ** EXPONENT_WATER
    kg = lambda s: END_GAS * min(1.0, s / (1 - RESIDUAL_WATER)) ** EXPONENT_GAS
    pc = lambda s: 10 * ENTRY * max(0.02, (1 - s - RESIDUAL_WATER) / (1 - RESIDUAL_WATER)) ** (-1 / INDEX)  # bar
    sg = [0.8 * s for s in S]
    sgof = "\n".join(" %.6g %.9g %.9g %.9g" % (s, kg(s), kw(1 - s), pc(s)) for s in sg)
    props = ""
    if own_tables:
        P = [2, 4, 6, 8, 9, 9.5] + [round(9.8 + 0.1 * k, 1) for k in range(33)] + [13.5, 14, 15, 16, 18, 20, 25, 30]
        rows = fluid(stx, gas, P)
        col = lambda name: [float(r[name]) for r in rows]
        rho, mu, alone, thickness = col("gas_density_kg_m3"), col("gas_viscosity_mpas"), col("brine_density_kg_m3"), col("brine_viscosity_mpas")
        held = [float(r[f"dissolved_{gas}_mol_kg"]) for r in rows]
        full = col("density_of_brine_with_gas_kg_m3")
        M = {"co2": 0.0440095, "hydrogen": 0.00201588}[gas]
        water = 1 / (1 + MOLALITY * 0.0584428)  # kg of water per kg of brine without gas
        pvdg = "\n".join(" %.6g %.9g %.9g" % (10 * p, std_gas / r, m) for p, r, m in zip(P, rho, mu))
        pvto = ""
        low = fluid(stx, gas, [0.101325] + P + [40, 50])  # brine without gas
        dead = " 0 " + "\n   ".join("%.9g %.9g %.9g" % (10 * float(q["pressure_mpa"]), std_brine / float(q["brine_density_kg_m3"]), float(q["brine_viscosity_mpas"])) for q in low)
        ratio = [h * M * water * std_brine / std_gas for h in held]  # sm3 of gas per sm3 of brine
        for a, p in enumerate(P):
            branch = []
            for b in range(a, len(P)):  # beyond the pressure at which it is full: the brine is pressed together as without gas
                density = full[a] * alone[b] / alone[a]
                B = std_brine * (1 + held[a] * M * water) / density
                branch.append("%.9g %.9g %.9g" % (10 * P[b], B, thickness[b]))
            if len(branch) == 1:
                branch.append("%.9g %.9g %.9g" % (500, float(branch[0].split()[1]) * 0.99, thickness[-1]))
            pvto += " %.9g %s /\n" % (ratio[a], "\n  ".join(branch))
        props = f"""DENSITY
 {std_brine:.9g} 1000 {std_gas:.9g} /
PVTW
 100 1 4e-5 0.5 0 /
PVDG
{pvdg} /
PVTO
{dead} /
{pvto}/
"""
    else:
        props = f"RTEMP\n {TEMPERATURE:g} /\nSALINITY\n {MOLALITY:g} /\n"
    store = "" if own_tables else {"co2": "CO2STORE\n", "hydrogen": "H2STORE\n"}[gas]
    rate = RATE[gas] / YEAR / std_gas
    # with CO2STORE and H2STORE Flow 2026.10 stops at wells of this rate (its matrix is singular): there the gas comes from the
    # cells themselves (SOURCE), and in Stratonix from a well without a radius, by the thickness of the layers in both
    centre, middle = X.index(0) + 1, LINES.index(0) + 1
    if own_tables:
        start = f"""WELSPECS
 I1 G {centre} {middle} {TOP + LAYERS[-1] / 2:g} GAS /
/
COMPDAT
 I1 {centre} {middle} 1 {nz} OPEN 1* 1* 0.2 /
/
WCONINJE
 I1 GAS OPEN RATE {rate:.9g} 1* 400 /
/"""
        stop = "WELOPEN\n I1 SHUT /\n/"
    else:
        give = lambda mass: "SOURCE\n" + "\n".join(f" {centre} {middle} {k + 1} GAS {mass * thick[k] / LAYERS[-1]:.9g} /" for k in range(nz)) + "\n/"
        start, stop = give(RATE[gas] / YEAR), give(0)
    steps, last = [], 0
    for t in TIMES:
        n = 25 if t <= 2.5 else 10
        steps.append("TSTEP\n %d*%.9g /" % (n, (t - last) * YEAR / n))
        if t == 2.0:
            steps.append(stop)
        last = t
    return f"""-- Written by tests/tools/flow_crosscheck.py: {gas} into brine, for comparison with stratonix simulate.
-- The brine is the oil of the deck, so that gas can dissolve in it (DISGAS); there is no third fluid.
RUNSPEC
TITLE
Cross-check, {gas}
/
DIMENS
 {nx} {ny} {nz} /
{store}OIL
GAS
WATER
DISGAS
METRIC
TABDIMS
 1 1 60 60 1 60 /
EQLDIMS
/
WELLDIMS
 1 {nz} 1 1 /
START
 1 JAN 2026 /
UNIFOUT
GRID
INIT
DX
{lines(dx)} /
DY
{lines(dy)} /
DZ
{chr(10).join(' %d*%.9g' % (nx * ny, t) for t in thick)} /
TOPS
 {nx * ny}*{TOP:g} /
MULTX
{lines(mx)} /
MULTY
{lines(my)} /
MULTZ
{chr(10).join(' %d*%.9g' % (nx * ny, t) for t in down)} /
PORO
 {nx * ny * nz}*{POROSITY:g} /
PERMX
 {nx * ny * nz}*{KH:g} /
PERMY
 {nx * ny * nz}*{KH:g} /
PERMZ
 {nx * ny * nz}*{KV:g} /
PROPS
ROCK
 {10 * PRESSURE:g} {PORE * 1e5:g} /
{props}SWOF
 0 0 1 0
 1 1 0 0 /
SGOF
{sgof} /
SOLUTION
EQUIL
 {TOP:g} {10 * PRESSURE:g} 5000 0 500 0 1 1 0 /
RSVD
 900 0
 1200 0 /
RPTRST
 BASIC=2 /
SUMMARY
FGIP
FGIPG
FGIPL
FPR
{"WBHP" + chr(10) + " I1 /" if own_tables else ""}
SCHEDULE
{start}
{chr(10).join(steps)}
END
""", std_gas


def run_flow(folder, name):
    code = ("import sys\nfrom opm.simulators import BlackOilSimulator\n" "sys.exit(BlackOilSimulator(sys.argv[1]).run())\n")
    with open(folder / f"{name}.log", "w") as log:
        r = subprocess.run([sys.executable, "-c", code, f"{name}.DATA"], cwd=folder, stdout=log, stderr=subprocess.STDOUT)
    if r.returncode:
        sys.exit(f"OPM Flow stopped on {name}.DATA: see {folder / (name + '.log')}")


def flow_results(folder, name, std_gas, fault):
    import numpy as np
    from opm.io.ecl import ERst, ESmry
    s = ESmry(str(folder / f"{name}.SMSPEC"))
    t = np.array(s["TIME"]) / YEAR
    at = lambda key, when: float(np.interp(when, t, np.array(s[key])))
    r = ERst(str(folder / f"{name}.UNRST"))
    nx, ny, nz = len(columns(fault)), len(LINES), len(LAYERS)
    out, first = [], np.array(r["PRESSURE", 0]).reshape(nz, ny, nx)
    step_of, count, last = {}, 0, 0
    for w in TIMES:
        count += 25 if w <= 2.5 else 10
        step_of[w] = count
    for w in TIMES:
        sat = np.array(r["SGAS", step_of[w]]).reshape(nz, ny, nx)
        p = np.array(r["PRESSURE", step_of[w]]).reshape(nz, ny, nx)
        # of the cells of the mesh, which reach from node to node: the mean of their eight corners
        sat = sum(sat[a:nz - 1 + a, b:ny - 1 + b, c:nx - 1 + c] for a in (0, 1) for b in (0, 1) for c in (0, 1)) / 8
        out.append(dict(time=w, put_in=at("FGIP", w) * std_gas, dissolved=at("FGIPL", w) * std_gas, free=at("FGIPG", w) * std_gas, hole=at("WBHP:I1", w) / 10 if w <= 2 and "WBHP:I1" in s.keys() else float("nan"), saturation=sat[::-1], rise=(p - first)[::-1] / 10))
    return out


def stratonix_results(folder, fault):
    import numpy as np
    rows = [r for r in csv.DictReader(open(folder / "simulate" / "gas.csv")) if r["sides"] == "closed"]
    wells = [r for r in csv.DictReader(open(folder / "simulate" / "wells.csv")) if r["sides"] == "closed"]
    tw = [float(r["time_yr"]) for r in wells]
    hole = [float(r["bottom_hole_mpa"] or "nan") for r in wells]
    nx, ny, nz = len(columns(fault)), len(LINES), len(LAYERS)
    out = []
    for k, w in enumerate(TIMES):
        mass = {r["quantity"]: 1e9 * float(r["gas_mt"]) for r in rows if abs(float(r["time_yr"]) - w) < 1e-6 and not r["name"]}
        text = (folder / "simulate" / f"cells_closed_{k + 1}.vtu").read_text()

        def field(name):
            m = re.search(r'<DataArray[^>]*Name="%s"[^>]*>(.*?)</DataArray>' % name, text, re.S)
            return np.array(m.group(1).split(), float)

        x = np.array(re.search(r"<Points>.*?<DataArray[^>]*>(.*?)</DataArray>", text, re.S).group(1).split(), float).reshape(nz, ny, nx, 3)
        assert np.allclose(x[0, 0, :, 0], columns(fault)) and np.allclose(x[0, :, 0, 1], LINES)
        sat = field("gas_saturation")
        if fault:  # no cells between the walls
            sat = np.insert(sat.reshape(nz - 1, ny - 1, nx - 2), columns(fault).index(FAULT), 0, axis=2)
        else:
            sat = sat.reshape(nz - 1, ny - 1, nx - 1)
        out.append(dict(time=w, put_in=mass["put_in"], dissolved=mass["dissolved"], free=mass["can_move"] + mass["trapped"], hole=float(np.interp(w, tw, hole)), saturation=sat, rise=field("pressure_change_Pa").reshape(nz, ny, nx) / 1e6))
    return out


def edge(profile, level):
    """Where the saturation along a line from the well falls below a level."""
    x = [(a + b) / 2 for a, b in zip(HALF, HALF[1:])]
    for k in range(len(profile) - 1, 0, -1):
        if profile[k - 1] > level >= profile[k]:
            return x[k - 1] + (profile[k - 1] - level) / (profile[k - 1] - profile[k]) * (x[k] - x[k - 1])
    return 0.0


# Largest difference allowed, as a share of the larger value: gas put in, dissolved, pressure rise. The edge of the plume may differ by
# half the distance between the nodes there, because neither program sees more.
LIMITS = {"tables": (1e-3, 0.05, 0.03), "fault": (1e-3, 0.05, 0.03), "co2": (2e-3, 0.05, 0.12), "hydrogen": (2e-3, 0.05, 0.10)}
TITLES = {"tables": "CO2, the same properties in both", "fault": "CO2 beside a fault that holds pressure back, the same properties in both", "co2": "CO2, every program with its own properties",
          "hydrogen": "hydrogen, every program with its own properties"}


# GEOS measures the way between two cells from middle to middle, and with cells that grow outwards the middle is not the node: 6 % of the
# pressure rise, as much as OPM Flow was off by before its decks were given the ways between the nodes (MULTX).
GEOS_LIMITS = {"put in": 2e-3, "dissolved": 0.05, "pressure": 0.07, "edge, over the distance of the nodes there": 0.5}


def against_geos(ours, report):
    """GEOS works on the same volumes, but takes a pressure as that of the middle of its cell: ours is read there."""
    import numpy as np
    folder = pathlib.Path(__file__).resolve().parents[1] / "data" / "geos"
    rows = list(csv.DictReader(open(folder / "flow_masses.csv"), delimiter=";"))
    section = [tuple(float(v) for v in l) for l in list(csv.reader(open(folder / "flow_section.csv"), delimiter=";"))[1:]]
    report.append("\ngeos: CO2, every program with its own properties. Every pair: Stratonix, GEOS")
    report.append("  time (yr)   put in (kt)        dissolved (kt)      rise at 420 m (MPa)  edge at the top (m)")
    worst = dict.fromkeys(GEOS_LIMITS, 0.0)
    c, j = LINES.index(0), LINES.index(0)
    top = max(z for t, x, z, p, s in section)
    middle = min({z for t, x, z, p, s in section}, key=lambda z: abs(z + TOP + LAYERS[-1] / 2))
    for u, r in zip(ours, rows):
        t = u["time"]
        put_in, dissolved = float(r["free_kg"]) + float(r["dissolved_kg"]), float(r["dissolved_kg"])
        rise = {x: p / 1e6 for w, x, z, p, s in section if abs(w - t) < 1e-3 and z == middle}
        x = min(rise, key=lambda v: abs(v - 420))
        mine = float(np.interp(x, LINES, u["rise"][len(LAYERS) // 2, j, :]))
        # saturation: of a volume around a node there, of the cells between the nodes here
        gas = {x: s for w, x, z, p, s in section if abs(w - t) < 1e-3 and z == top}
        cells = [gas[v] for v in sorted(gas)]
        below = {x: s for w, x, z, p, s in section if abs(w - t) < 1e-3 and z == sorted({q[2] for q in section})[-2]}
        under = [below[v] for v in sorted(below)]
        profile = [(cells[k] + cells[k + 1] + under[k] + under[k + 1]) / 4 for k in range(len(cells) - 1)]
        ends = edge([float(u["saturation"][-1, j, c + i]) for i in range(len(HALF) - 1)], 0.05), edge(profile, 0.05)
        pairs = [(u["put_in"] / 1e6, put_in / 1e6), (u["dissolved"] / 1e6, dissolved / 1e6), (mine, rise[x])]
        for key, q in zip(GEOS_LIMITS, pairs):
            worst[key] = max(worst[key], abs(q[0] - q[1]) / max(q))
        near = [b - a for a, b in zip(HALF, HALF[1:]) if a <= max(ends) < b][0]
        worst["edge, over the distance of the nodes there"] = max(worst["edge, over the distance of the nodes there"], abs(ends[0] - ends[1]) / near)
        report.append("  %8.2f  " % t + "    ".join("%8.4f %8.4f" % q for q in pairs) + "    %7.0f %7.0f" % ends)
    for key, limit in GEOS_LIMITS.items():
        report.append(f"  {'PASS' if worst[key] <= limit else 'FAIL'}  {key}: largest difference {100 * worst[key]:.2f} % (limit {100 * limit:g} %)")
    return sum(worst[k] > limit for k, limit in GEOS_LIMITS.items())


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("stratonix")
    a.add_argument("out")
    a.add_argument("--decks-only", action="store_true", help="write the decks and descriptions, and run nothing but `stratonix fluid`")
    a.add_argument("--cases", default="tables,fault,co2,hydrogen")
    o = a.parse_args()
    stx, out = str(pathlib.Path(o.stratonix).resolve()), pathlib.Path(o.out).resolve()
    out.mkdir(parents=True, exist_ok=True)
    report, bad = [], 0
    cases = o.cases.split(",")
    for case in [c for c in cases if c != "geos"] + ["co2"] * ("geos" in cases and "co2" not in cases):
        own, fault = case in ("tables", "fault"), case == "fault"
        gas = "co2" if own else case
        mesh(out / f"{case}.msh", fault)
        text, std_gas = deck(stx, gas, own, fault)
        name = f"CROSS_{case.upper()}"
        (out / f"{name}.DATA").write_text(text)
        (out / f"{case}.yaml").write_text(description(gas, f"{case}.msh", own, fault))
        if o.decks_only:
            continue
        if not (out / case / "simulate" / "gas.csv").exists():
            r = subprocess.run([stx, "simulate", f"{case}.yaml", "-o", case, "--no-figures"], cwd=out, capture_output=True, text=True)
            if r.returncode:
                sys.exit(r.stdout[-3000:] + r.stderr)
        if case == "co2" and "geos" in cases:
            bad += against_geos(stratonix_results(out / case, fault), report)
        if case not in cases:
            continue
        if not (out / f"{name}.UNRST").exists():
            run_flow(out, name)
        ours, theirs = stratonix_results(out / case, fault), flow_results(out, name, std_gas, fault)
        X, j = columns(fault), LINES.index(0)
        c = X.index(0)
        start = PRESSURE + 0.025 * 10
        points = {"420 m": c + HALF.index(420)}
        if fault:
            points = {"west wall": X.index(FAULT), "east wall": X.index(FAULT) + 1}
        report.append(f"\n{case}: {TITLES[case]}. Every pair: Stratonix, OPM Flow")
        report.append("  time (yr)   put in (kt)        dissolved (kt)      " + ("rise in the hole (MPa)  " if own else "") + "".join(f"rise at {q} (MPa)  " for q in points) + "edge at the top (m)")
        worst = [0.0] * 4
        for u, v in zip(ours, theirs):
            pairs = [(u["put_in"] / 1e6, v["put_in"] / 1e6), (u["dissolved"] / 1e6, v["dissolved"] / 1e6)]
            hole = [(u["hole"] - start, v["hole"] - start)] if own else []
            rises = [tuple(float(q["rise"][len(LAYERS) // 2, j, i]) for q in (u, v)) for i in points.values()]
            ends = tuple(edge([float(q["saturation"][-1, j, c - 1 - i]) for i in range(len(HALF) - 1)], 0.05) for q in (u, v))  # to the west, away from the fault
            off = lambda q: abs(q[0] - q[1]) / max(abs(q[0]), abs(q[1]))
            worst[0], worst[1] = max(worst[0], off(pairs[0])), max(worst[1], off(pairs[1]))
            peak = max(rises[0]) if fault else 0
            for q in hole + rises:
                if q[1] == q[1]:
                    worst[2] = max(worst[2], abs(q[0] - q[1]) / max(q[0], q[1], peak))
            near = [b - a for a, b in zip(HALF, HALF[1:]) if a <= max(ends) < b][0]
            worst[3] = max(worst[3], abs(ends[0] - ends[1]) / near)
            report.append("  %8.2f  " % u["time"] + "    ".join("%8.4f %8.4f" % q for q in pairs + hole + rises) + "    %7.0f %7.0f" % ends)
        for q, w, limit in zip(["put in", "dissolved", "pressure", "edge, over the distance of the nodes there"], worst, LIMITS[case] + (0.5,)):
            bad += w > limit
            report.append(f"  {'PASS' if w <= limit else 'FAIL'}  {q}: largest difference {100 * w:.2f} % (limit {100 * limit:g} %)")
    text = "\n".join(report) + "\n"
    print(text)
    (out / "flow_crosscheck.txt").write_text(text)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
