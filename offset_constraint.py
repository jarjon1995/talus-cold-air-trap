import sys, json, os
from lateral_trap import run

# SECTION 11: CAN A PUBLISHED FIELD NUMBER PIN MY TWO FREE PARAMETERS? (8 Dec, own time)
#
# Sections 7-10 left Cd (block-pile friction) and dz_portal (head between the low and high
# portal) free, and the README says so. Delaloye & Lambiel 2005 (Permafrost Periglac., read
# 8 Dec at sonar.rero.ch) give two things I can hold a model against:
#   (a) a NEGATIVE annual thermal anomaly on the lower part of a ventilated talus of
#       "3 to more than 7 C compared to the surrounding air" (their summary of Wakonigg 1996,
#       Gude et al. 2003, Kite et al. 2004);
#   (b) the distance between lower and upper openings "ranges from less than 10 m to (much)
#       more than 100 m", and winter aspiration "able to cool the ground ... down to 15 m".
#
# My buoyancy velocity is vel = Cd*sqrt(2*G*dz*dT/T). So what sets advection is the PRODUCT
# Cd*sqrt(dz). Any single (Cd, dz) is unidentifiable from an offset alone - but the SET of
# pairs that land in the published 3-7 C band is measurable, and it is a real constraint:
# it says which of my sweeps were in the physical region and which were science fiction.
#
# THE TEST THAT CAN FAIL MY OWN SECTION 8/9 SENTENCE. Those sections claim the head
# SATURATES at 1-2 m. Real talus openings are 10-100 m apart (b). If the offset saturates at
# 1-2 m of head, then a real talus with 20 m of separation should show an offset no larger
# than one with 2 m - while the published offsets (3-7 C) are large. Either my Cd is far too
# small, or the knee is a property of my threshold readout and not of the mechanism. That is
# exactly the question a field number can answer. Report, do not defend.
#
# COMPARABILITY, stated before the numbers: their anomaly is a ground/surface temperature
# (BTS-style) against the local air at the same elevation. Mine is the ANNUAL MEAN of the
# void node (cavity air plus its frame) against MAAT. Not the same instrument, not the same
# height, and their band includes snow insulation and their site's own conduction. So the
# band constrains the ORDER OF MAGNITUDE of my advection term; it does not calibrate it.

HEADS = (0.0, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0, 100.0)
CDS = (0.01, 0.03, 0.1, 0.3)
MAAT = 6.0   # low/mid elevation talus, well above the regional permafrost belt
AMPL = 12.0
BAND = (3.0, 7.0)

def one(maat, ampl, hd, cd, z_void=5.0, h_block=2.0):
    a, s, w, dt, fo, vm = run(maat=maat, ampl=ampl, h_block=h_block, z_void=z_void,
                              dz_portal=hd, Cd=cd, years=3, ramp=2)
    i = int(round(z_void / 0.2)) - 1
    return float(a[i]), float(s[i]), fo, vm

MODE = sys.argv[1] if len(sys.argv) > 1 else "run"
if MODE == "control":
    # Zero-swing control, per (head, Cd): with no seasonal swing the gating term must be
    # identically zero, so the cavity node must sit AT MAAT - offset exactly 0.
    print(f"CONTROL  ampl = 0.0 at MAAT {MAAT}: flow zero => offset 0.00 for every head and Cd")
    worst = 0.0
    for cd in CDS:
        for hd in HEADS:
            t, su, fo, vm = one(MAAT, 0.0, hd, cd)
            off = MAAT - t
            worst = max(worst, abs(off))
            assert fo == 0.0 and vm == 0.0, f"flow without a swing: head {hd}, Cd {cd}"
            print(f"  Cd {cd:5.2f} head {hd:6.1f} m  cavity {t:6.2f} C  offset {off:+.3f}  gate {fo*100:.2f}%")
    assert worst < 0.05, f"offset {worst:.3f} C with no swing: advection carries a bias"
    print("  CONTROL PASSES: 32 cells, zero flow and zero offset where the physics says zero")
    sys.exit(0)
if MODE == "control":
    sys.exit(0)
rows = []
for cd in CDS:
    for hd in HEADS:
        t, su, fo, vm = one(MAAT, AMPL, hd, cd)
        rows.append({"Cd": cd, "head": hd, "ann": t, "off": MAAT - t,
                     "sum": su, "gate": fo, "vmax": vm})

print(f"MAAT {MAAT} C, ampl {AMPL} C, lid 2 m, cavity at 5 m. "
      f"offset = MAAT - annual mean cavity node (my instrument, NOT a BTS)")
print(f"published band for a ventilated talus's negative anomaly: {BAND[0]} to >{BAND[1]} C")
for cd in CDS:
    print(f"  Cd {cd:5.2f}")
    for r in rows:
        if r["Cd"] != cd:
            continue
        inb = "IN BAND" if BAND[0] <= r["off"] <= BAND[1] else ""
        print(f"    head {r['head']:6.1f} m  cavity {r['ann']:6.2f} C  offset {r['off']:+6.2f} C  "
              f"summer {r['sum']:6.2f} C  gate {r['gate']*100:5.2f}%  vmax {r['vmax']:.3f} m/s  {inb}")

# Where does each curve cross the band, and what product Cd*sqrt(dz) does that need?
print("\nAdmitted pairs (offset in 3-7 C) and their governing product Cd*sqrt(head):")
for r in rows:
    if BAND[0] <= r["off"] <= BAND[1]:
        print(f"  Cd {r['Cd']:5.2f} x head {r['head']:6.1f} m -> product {r['Cd']*r['head']**0.5:7.4f}, offset {r['off']:+.2f}")

# Saturation test per Cd: head 2 m vs head 100 m, in offset units.
print("\nSaturation of the OFFSET (not the threshold), per Cd:")
for cd in CDS:
    o2 = next(r["off"] for r in rows if r["Cd"] == cd and r["head"] == 2.0)
    o100 = next(r["off"] for r in rows if r["Cd"] == cd and r["head"] == 100.0)
    o10 = next(r["off"] for r in rows if r["Cd"] == cd and r["head"] == 10.0)
    print(f"  Cd {cd:5.2f}: offset {o2:+.2f} at 2 m, {o10:+.2f} at 10 m, {o100:+.2f} at 100 m "
          f"-> 2->100 m buys {o100-o2:+.2f} C")

json.dump(rows, open("offset_constraint.json", "w"), indent=1)
