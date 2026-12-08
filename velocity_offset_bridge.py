import json, sys
from lateral_trap import run

# SECTION 12b: TWO FIELD OBSERVABLES, ONE DEGENERATE PRODUCT. (8 Dec, own time)
#
# Section 11 showed offset depends only on the product P = Cd*sqrt(head). Section 12 read measured
# air velocities in block piles (Wicky 2022 s.7.3.2). Here I put the two on the same axis: sweep P
# at FIXED Cd and record, in every cell, both my offset and my peak velocity. If the published
# velocity band and the published offset band land on the SAME cell of my model, the model survives
# a second, independent field number. If they land apart, my advection term is wrong in a way the
# offset alone could not show.
MAAT, AMPL = 6.0, 20.0     # section 11's climate, dT = 20 C as used in velocity_ceiling.py
CD = 0.1
HEADS = (0.1, 0.5, 1.0, 2.0, 5.0, 10.0, 25.0, 60.0, 150.0)

def one(hd):
    a, s, w, dt, fo, vm = run(maat=MAAT, ampl=AMPL, h_block=2.0, z_void=5.0,
                              dz_portal=hd, Cd=CD, years=3, ramp=2)
    return MAAT - float(a[int(round(5.0/0.2)) - 1]), vm

print(f"CD fixed {CD}, head varies -> product P = Cd*sqrt(head). MAAT {MAAT}, annual swing {AMPL} C")
print(f"{'head m':>8} {'P':>8} {'offset C':>9} {'vmax m/s':>10}")
rows=[]
for hd in HEADS:
    off, vm = one(hd)
    rows.append({"head": hd, "P": CD*hd**0.5, "off": off, "vmax": vm})
    print(f"{hd:8.1f} {CD*hd**0.5:8.4f} {off:+9.2f} {vm:10.4f}")
json.dump(rows, open("velocity_offset_bridge.json","w"), indent=1)

# Invert against the two measured velocity levels (Wicky 2022 s.7.3.2):
for name, v in [("cavity anemometer ~1e-1 m/s", 1e-1), ("wind-hole outlet 0.5-1 m/s (Tanaka 2000)", 0.75)]:
    lo = next(r for r in rows if r["vmax"] >= v)
    print(f"\n{name}: my model reaches it at head {lo['head']} m (P {lo['P']:.3f}), "
          f"offset there {lo['off']:+.2f} C")
