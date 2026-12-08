from lateral_trap import run, at

# CONFOUND REMOVED. The 00:2x thickness sweep held z_void = 5 m fixed while the
# block lid varied, so past h_block = 5 the void moved INSIDE the block layer and
# the material below it changed from soil (k=1.5) to blocks (k=0.28). That confound
# is what made T10m jump at h_block=8. Here the void always sits 3 m below the base
# of the lid, so the lid thickens while the substrate stays soil.
# NO monotonicity is asserted here: I have no derived expectation for this
# geometry, and the previous expectation came from the confounded run. The
# controls that DO carry are the head=0 flow assertion and the isothermal/formula
# controls inside lateral_trap.
print("LID SWEEP, void always 3 m below lid base, MAAT 13.5, head 20 m, Cd 0.1")
print("  h_block  z_void   T2m(sum)  T2m(ann)  Tvoid(sum)  T10m(ann)")
for hb in (1.0, 2.0, 3.0, 5.0, 8.0):
    zv = hb + 3.0
    a, s, w, dt, fo, vm = run(maat=13.5, ampl=12.0, h_block=hb, z_void=zv,
                              dz_portal=20.0, Cd=0.1, years=6, ramp=4)
    print(f"  {hb:6.1f}  {zv:6.1f}  {at(s,2.0):8.2f} {at(a,2.0):8.2f} "
          f"{at(s,zv):10.2f} {at(a,10.0):8.2f}")

print("\nSAME LID SWEEP WITHOUT DRAINAGE (head 0) - the section-6 regime")
for hb in (1.0, 2.0, 3.0, 5.0, 8.0):
    zv = hb + 3.0
    a, s, w, dt, fo, vm = run(maat=13.5, ampl=12.0, h_block=hb, z_void=zv,
                              dz_portal=0.0, Cd=0.1, years=6, ramp=4)
    assert fo == 0.0 and vm == 0.0, "drainage ran with zero head"
    print(f"  {hb:6.1f}  {zv:6.1f}  {at(s,2.0):8.2f} {at(a,2.0):8.2f} "
          f"{at(s,zv):10.2f} {at(a,10.0):8.2f}")

print("\nTHRESHOLD: largest MAAT whose SUMMER T2m stays below 0 C, by geometry")
for label, hd in (("no drainage     ", 0.0), ("lateral 20 m head", 20.0)):
    lo, hi = -10.0, 20.0
    for _ in range(10):
        mid = 0.5 * (lo + hi)
        a, s, w, dt, fo, vm = run(maat=mid, ampl=12.0, h_block=2.0, z_void=5.0,
                                  dz_portal=hd, Cd=0.1, years=4, ramp=3)
        if at(s, 2.0) < 0.0:
            lo = mid
        else:
            hi = mid
    print(f"  {label}  threshold MAAT = {lo:.1f}  (bisection window {hi-lo:.2f})")
