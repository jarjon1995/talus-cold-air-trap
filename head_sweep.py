from lateral_trap import run, at

# HOW MUCH SLOPE HEAD DOES A DIODE NEED? Bisection on MAAT for the largest annual
# mean at which SUMMER T at 2 m stays below 0 C, for each portal elevation
# difference dz_portal. h_block fixed 2 m, void 3 m below the lid, Cd 0.1.
print("THRESHOLD MAAT (summer T2m < 0) vs portal head, h_block=2 m, Cd=0.1")
for hd in (0.0, 2.0, 5.0, 10.0, 20.0, 40.0, 80.0):
    lo, hi = -12.0, 22.0
    for _ in range(9):
        mid = 0.5*(lo+hi)
        a,s,w,dt,fo,vm = run(maat=mid, ampl=12.0, h_block=2.0, z_void=5.0,
                             dz_portal=hd, Cd=0.1, years=4, ramp=3)
        if hd > 0:
            assert vm > 0.0, "drainage silent despite positive head"
        else:
            assert vm == 0.0, "flow with zero head"
        if at(s,2.0) < 0.0: lo = mid
        else: hi = mid
    print(f"  head {hd:6.1f} m   threshold MAAT = {lo:6.1f}")
