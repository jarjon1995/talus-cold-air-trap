import sys, json
from lateral_trap import run, at

# DOES A CHIMNEY MAKE THE LID IRRELEVANT? (8 Dec ~02:32, own time)
#
# Section 6 of RESULTS_warming.md concluded, from a lid-only column: "the parameter that
# matters is block-layer thickness" (freezing ceiling 8.0 C at 1 m of blocks vs 12.0 C at 5 m).
# Section 8/9 concluded, from a column with a slope-parallel chimney: the portal head saturates
# at 1-2 m and buys ~0.4 of the annual amplitude. Those two statements sit in tension and were
# never measured in the SAME model: if a chimney dominates, then piling on rock should stop
# mattering at all. But note they may not even be about the same quantity -- section 6 spoke of
# GROUND at 2 m, sections 7-9 of cavity AIR. So this grid reads BOTH in every cell.
#
# Grid: h_block 0.5/1/2/3/5 m  x  z_void 2/3.5/5/8 m, at portal head 0 and 10 m.
# Read per cell: summer cavity-air temperature at the void, summer GROUND temperature at 2 m,
# gate duty cycle. Two climates: MAAT 13.5 (Bolzano-like) and MAAT 11.0.
#
# CONTROL THAT CAN FAIL ON THE GRID, not just once: at ampl = 0 the model is purely conductive
# and uniform T = MAAT is an exact fixed point, so for EVERY (h_block, z_void) cell with a head
# of 10 m the cavity air AND the ground at 2 m must read MAAT within 0.15 C, vmax must be
# exactly 0.0 and the gate must open 0.0% of the year. A cell that misses means the cavity
# parameterisation injects or removes heat, and the whole grid is worthless. Asserted per cell
# and printed, so a reader sees which cells were tested.

HB = (0.5, 1.0, 2.0, 3.0, 5.0)
ZV = (2.0, 3.5, 5.0, 8.0)
CELLS = [(hb, zv) for hb in HB for zv in ZV]

def cell(maat, ampl, hb, zv, hd, cd=0.1):
    a, s, w, dt, fo, vm = run(maat=maat, ampl=ampl, h_block=hb, z_void=zv,
                               dz_portal=hd, Cd=cd, years=3, ramp=2)
    return {"void_sum": at(s, zv), "void_ann": at(a, zv), "g2_sum": at(s, 2.0),
            "g2_ann": at(a, 2.0), "gate": fo, "vmax": vm}

if sys.argv[1] == "control":
    print("CONTROL ampl=0, head=10 m, every (h_block, z_void) cell: must read MAAT, flow 0")
    bad = []
    for hb, zv in CELLS:
        c = cell(8.0, 0.0, hb, zv, 10.0)
        ok = (abs(c["void_ann"] - 8.0) < 0.15 and abs(c["g2_ann"] - 8.0) < 0.15
              and c["vmax"] == 0.0 and c["gate"] == 0.0)
        print(f"  h_block {hb:4.1f}  z_void {zv:4.1f}   void {c['void_ann']:6.2f}  "
              f"g@2m {c['g2_ann']:6.2f}  gate {c['gate']*100:5.2f}%  vmax {c['vmax']:.4f}  "
              f"{'ok' if ok else 'FAIL'}")
        if not ok:
            bad.append((hb, zv, c))
    assert not bad, f"{len(bad)} of {len(CELLS)} cells not isothermal: {bad[:3]}"
    print(f"  CONTROL PASSES on all {len(CELLS)} cells: the cavity term adds no heat")
else:
    maat = float(sys.argv[1]); ampl = 12.0
    out = {}
    for hd in (0.0, 10.0):
        print(f"\nMAAT {maat:5.1f}  ampl {ampl:4.1f}  portal head {hd:5.1f} m  Cd 0.1")
        print("  h_block  z_void   summer void   summer g@2m   annual void   gate")
        rows = []
        for hb, zv in CELLS:
            c = cell(maat, ampl, hb, zv, hd)
            rows.append({"h_block": hb, "z_void": zv, **c})
            print(f"   {hb:5.1f}   {zv:5.1f}     {c['void_sum']:7.2f}      {c['g2_sum']:7.2f}"
                  f"      {c['void_ann']:7.2f}    {c['gate']*100:5.2f}%")
        out[str(hd)] = rows
    json.dump({"maat": maat, "ampl": ampl, "cells": out},
              open(f"lid_head_{maat:g}.json", "w"), indent=1)
