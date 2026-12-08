from lateral_trap import run, at

# WHAT DOES THE CHIMNEY BUY AT THE AIR NODE? Bisection on MAAT for the largest
# annual mean at which SUMMER T at the void stays below 9 C - the top of the
# documented Eppaner Eisloecher exhalation band (0-9 C in full summer). Same
# model and controls as head_sweep.py, but reading the cavity air instead of the
# ground at 2 m, because the 0-9 C observation is an AIR temperature.
# h_block fixed 2 m, void at 5 m (3 m below the lid), Cd 0.1.

print("THRESHOLD MAAT (summer T_void < 9 C) vs portal head, h_block=2 m, Cd=0.1")
for hd in (0.0, 2.0, 5.0, 10.0, 20.0):
    lo, hi = -12.0, 30.0
    for _ in range(9):
        mid = 0.5 * (lo + hi)
        a, s, w, dt, fo, vm = run(maat=mid, ampl=12.0, h_block=2.0, z_void=5.0,
                                  dz_portal=hd, Cd=0.1, years=4, ramp=3)
        if hd > 0:
            assert vm > 0.0, "drainage silent despite positive head"
        else:
            assert vm == 0.0, "flow with zero head"
        if at(s, 5.0) < 9.0:
            lo = mid
        else:
            hi = mid
    print(f"  head {hd:6.1f} m   threshold MAAT = {lo:6.1f}")

print("THRESHOLD MAAT (summer T_void < 9 C) vs friction Cd at head 10 m")
for cd in (0.03, 0.1, 0.3):
    lo, hi = -12.0, 30.0
    for _ in range(9):
        mid = 0.5 * (lo + hi)
        a, s, w, dt, fo, vm = run(maat=mid, ampl=12.0, h_block=2.0, z_void=5.0,
                                  dz_portal=10.0, Cd=cd, years=4, ramp=3)
        assert vm > 0.0, "drainage silent despite positive head"
        if at(s, 5.0) < 9.0:
            lo = mid
        else:
            hi = mid
    print(f"  Cd {cd:5.2f}   threshold MAAT = {lo:6.1f}")
