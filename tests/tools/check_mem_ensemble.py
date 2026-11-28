#!/usr/bin/env python3
"""Release 2026.5 (STX-TN-18 section 18): the Monte Carlo ensemble of the multi-well 1D MEM.

Checks that every member built, that the window's percentiles are ordered at every sample, that
the sampled UCS of the sand spreads the collapse EMW there (and not the pore pressure or Shmin,
which do not depend on it), and that the sensitivity ranks the sand's UCS first for that collapse.

Usage: check_mem_ensemble.py <ensemble output folder> <members> <seed>
"""
import csv
import os
import sys


def main():
    out, members, seed = sys.argv[1], int(sys.argv[2]), sys.argv[3]
    e = os.path.join(out, "ensemble")
    rows = list(csv.DictReader(open(os.path.join(e, "members.csv"))))
    ok = [r for r in rows if r["member"] != "base" and r["status"] == "ok"]
    assert len(ok) == members, "%d of %d members built" % (len(ok), members)
    pct = list(csv.DictReader(open(os.path.join(e, "mem_window_percentiles_W1.csv"))))
    assert len(pct) > 400, "too few samples in the percentiles"
    spread_sand = 0.0
    for r in pct:
        assert r["seed"] == seed and int(r["members"]) == members
        for q in ("kick", "collapse", "loss", "breakdown"):
            v = [r[q + "_" + p + "_sg"] for p in ("p10", "p50", "p90")]
            if "" in v:
                continue
            a, b, c = map(float, v)
            assert a <= b + 1e-9 <= c + 2e-9, "percentiles out of order at %s: %s" % (r["md_m"], q)
        md = float(r["md_m"])
        if 1240 <= md <= 1520:  # the sand in W1
            spread_sand = max(spread_sand, float(r["collapse_p90_sg"]) - float(r["collapse_p10_sg"]))
            assert abs(float(r["kick_p90_sg"]) - float(r["kick_p10_sg"])) < 1e-9
            assert abs(float(r["loss_p90_sg"]) - float(r["loss_p10_sg"])) < 1e-9
    assert spread_sand > 0.1, "the sand's UCS does not spread its collapse EMW (%.3f)" % spread_sand
    sob = list(csv.DictReader(open(os.path.join(e, "sensitivity_sobol.csv"))))
    key = "MEM W1 collapse EMW at 1402.5 m MD"
    rank = sorted((float(r["first_order_index"]), r["parameter"]) for r in sob if r["key"] == key)
    assert rank and rank[-1][1] == "mem.units.Sand.ucs.value", "ranking %s" % rank
    print("mem ensemble: %d members, collapse spread in the sand %.3f sg, first: %s" % (members, spread_sand, rank[-1][1]))


if __name__ == "__main__":
    main()
