#!/usr/bin/env python3
"""Write the log file of examples/mem_synthetic.yaml (release 2026.5, STX-TN-18 section 15).

Synthetic DESIGN data with known answers. Three flat units below the ground (z = 0): Shale_A from
100 to 1200 m, Sand from 1200 to 1500 m, Shale_B from 1500 to 2800 m. Well W1 is vertical with its
datum (rig floor) 25 m above the ground, so MD = TVD = depth + 25 m.

- Density is constant per unit, so the overburden is a sum of slabs.
- Pore pressure is hydrostatic (1.03 g/cm3 from the ground) down to 2000 m below the ground and
  rises 8 kPa/m faster below; the compressional slowness is written so that Eaton (n = 3, the
  normal trend below) returns this pore pressure exactly.
- Dynamic Poisson's ratio is constant per unit (the shear slowness follows from it).
- The calibration values printed at the end are the MEM's own values at the sample depths, from
  the tectonic strains e_h = 1.5e-4 and e_H = 5e-4, so the fit recovers the strains.

- W2 (release 2026.5 multi-well example, examples/mem_multiwell.yaml) is a second vertical well
  through the same units with its datum 10 m above the ground and the same strains.

Usage: python3 tools/make_mem_example.py   (writes examples/data/mem_synthetic/W1.las and W2.las)
"""
import math
import os

OUT = os.path.join(os.path.dirname(__file__), "..", "examples", "data", "mem_synthetic")
G = 9.80665
AIR = 25.0
RHO_W = 1030.0
FILL = 2000.0
UNITS = [  # name, top depth, base depth, density kg/m3, dynamic Poisson, gamma ray
    ("Shale_A", 100.0, 1200.0, 2300.0, 0.30, 105.0),
    ("Sand", 1200.0, 1500.0, 2250.0, 0.22, 40.0),
    ("Shale_B", 1500.0, 2800.0, 2450.0, 0.32, 110.0),
]
DT0, DTM, DECAY, N = 190.0, 55.0, 0.0007, 3.0  # us/ft, us/ft, 1/m, Eaton exponent
OP_TOP, OP_RATE = 2000.0, 8000.0               # m below the ground, Pa/m
E_A, BIOT, E_H, E_HH = 0.6, 1.0, 1.5e-4, 5e-4  # static = 0.6 dynamic
US_FT = 1e-6 / 0.3048


def unit(depth):
    for u in UNITS:
        if u[1] <= depth < u[2]:
            return u
    return UNITS[-1]


def write_well(name, AIR, cal_md):
    md = [152.5 + 5.0 * k for k in range(int((2800.0 - 152.5) / 5.0) + 1)]
    rows = []
    for m in md:
        depth = m - AIR
        u = unit(depth)
        rows.append({"md": m, "depth": depth, "u": u, "rho": u[3] / 1000.0, "gr": u[5]})
    # overburden by the trapezoidal rule from the ground, as the MEM computes it (densities rounded as written)
    sv = []
    prev_z, prev_s, prev_r = AIR, 0.0, FILL
    for i, r in enumerate(rows):
        rho = round(r["rho"], 5) * 1000.0
        z = r["md"]
        if i == 0:
            s = FILL * G * (z - AIR)
        else:
            s = prev_s + 0.5 * (prev_r + rho) * G * (z - prev_z)
        prev_z, prev_s, prev_r = z, s, rho
        sv.append(s)
        r["sv"] = s
        r["ph"] = RHO_W * G * r["depth"]
        r["pp"] = r["ph"] + max(0.0, r["depth"] - OP_TOP) * OP_RATE
        dtn = DTM + (DT0 - DTM) * math.exp(-DECAY * r["depth"])
        ratio = ((s - r["pp"]) / (s - r["ph"])) ** (1.0 / N)
        r["dtc"] = round(dtn / ratio, 5)
        vp = 1.0 / (r["dtc"] * US_FT)
        nu = r["u"][4]
        vs = vp * math.sqrt((1 - 2 * nu) / (2 * (1 - nu)))
        r["dts"] = round(1.0 / vs / US_FT, 5)
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, name + ".las"), "w") as f:
        f.write("~VERSION INFORMATION\n VERS.   2.0 : CWLS LOG ASCII STANDARD - VERSION 2.0\n WRAP.   NO  : ONE LINE PER DEPTH STEP\n")
        f.write("~WELL INFORMATION\n STRT.M  %.1f : START DEPTH\n STOP.M  %.1f : STOP DEPTH\n STEP.M  5.0 : STEP\n" % (md[0], md[-1]))
        f.write(" NULL.   -999.25 : NULL VALUE\n COMP.   Stratonix : COMPANY\n WELL.   %s : WELL\n FLD .   mem_synthetic : FIELD\n" % name)
        f.write("~CURVE INFORMATION\n DEPT.M     : MEASURED DEPTH BELOW THE DATUM\n GR  .GAPI  : GAMMA RAY\n RHOB.G/C3  : BULK DENSITY\n")
        f.write(" DTC .US/F  : COMPRESSIONAL SLOWNESS\n DTS .US/F  : SHEAR SLOWNESS\n")
        f.write("~OTHER\n# Synthetic DESIGN data written by tools/make_mem_example.py (STX-TN-18 section 15): known answers.\n~ASCII\n")
        for r in rows:
            f.write("%.1f %.1f %.5f %.5f %.5f\n" % (r["md"], r["gr"], r["rho"], r["dtc"], r["dts"]))

    def mem_at(m):
        r = next(x for x in rows if abs(x["md"] - m) < 1e-6)
        vp = 1.0 / (r["dtc"] * US_FT)
        vs = 1.0 / (r["dts"] * US_FT)
        rho = round(r["rho"], 5) * 1000.0
        gsh = rho * vs * vs
        nu = (vp * vp - 2 * vs * vs) / (2 * (vp * vp - vs * vs))
        e = E_A * 2 * gsh * (1 + nu)
        base = nu / (1 - nu) * (r["sv"] - BIOT * r["pp"]) + BIOT * r["pp"]
        c = e / (1 - nu * nu)
        return r, base + c * (E_H + nu * E_HH), base + c * (E_HH + nu * E_H)

    print(name + ": calibration values (MPa) at the sample depths:")
    for m in cal_md:
        r, sh, sH = mem_at(m)
        print("  MD %.1f (%s): Pp %.4f, Shmin %.4f, SHmax %.4f, Sv %.4f" % (m, r["u"][0], r["pp"] / 1e6, sh / 1e6, sH / 1e6, r["sv"] / 1e6))
    print("wrote", os.path.join(OUT, name + ".las"), len(rows), "samples")


def main():
    write_well("W1", 25.0, (1402.5, 2452.5))
    write_well("W2", 10.0, (1387.5, 2442.5))


if __name__ == "__main__":
    main()
