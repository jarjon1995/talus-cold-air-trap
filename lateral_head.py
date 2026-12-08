from lateral_trap import run, at

# What does the slope-parallel head have to be, and does block thickness still
# saturate once lateral drainage exists (section 6 said it did, with no drainage)?
print("HEAD SWEEP at MAAT 13.5, ampl 12, blocks 2 m, void 5 m, Cd 0.1")
print("  head   T2m(sum)  T2m(ann)  T5m(sum)  T10m(ann)  flow%   vmax")
prev = None
for hd in (0.0, 2.5, 5.0, 10.0, 20.0, 40.0):
    a, s, w, dt, fo, vm = run(maat=13.5, ampl=12.0, h_block=2.0, z_void=5.0,
                              dz_portal=hd, Cd=0.1, years=6, ramp=4)
    print(f"  {hd:5.1f}  {at(s,2.0):8.2f} {at(a,2.0):8.2f} {at(s,5.0):8.2f} "
          f"{at(a,10.0):9.2f} {fo*100:6.1f}  {vm:.3f}")
    if hd == 0.0:
        assert fo == 0.0 and vm == 0.0
    if prev is not None:
        # cooling per extra metre of head must fall: sqrt(dz) is concave
        assert at(s, 2.0) <= prev + 1e-9, "more head warmed the ground"
    prev = at(s, 2.0)

print("\nHEAD SWEEP at MAAT 4.7 (Alpine reference), same column")
for hd in (0.0, 5.0, 10.0, 20.0, 40.0):
    a, s, w, dt, fo, vm = run(maat=4.7, ampl=12.0, h_block=2.0, z_void=5.0,
                              dz_portal=hd, Cd=0.1, years=6, ramp=4)
    print(f"  {hd:5.1f}  {at(s,2.0):8.2f} {at(a,2.0):8.2f} {at(s,5.0):8.2f} "
          f"{at(a,10.0):9.2f} {fo*100:6.1f}  {vm:.3f}")

print("\nBLOCK THICKNESS at MAAT 13.5, head 20 m (does the section-6 saturation hold?)")
for hb in (1.0, 2.0, 3.0, 5.0, 8.0):
    a, s, w, dt, fo, vm = run(maat=13.5, ampl=12.0, h_block=hb, z_void=5.0,
                              dz_portal=20.0, Cd=0.1, years=6, ramp=4)
    print(f"  h_block={hb:4.1f}  T2m(sum)={at(s,2.0):6.2f}  T2m(ann)={at(a,2.0):6.2f}  "
          f"T5m(sum)={at(s,5.0):6.2f}  T10m(ann)={at(a,10.0):6.2f}")

print("\nLARGEST MAAT AT WHICH THE 2 m NODE STILL FREEZES IN SUMMER, by head")
for hd in (5.0, 10.0, 20.0, 40.0):
    lo, hi = 0.0, 20.0
    for _ in range(9):
        mid = 0.5 * (lo + hi)
        a, s, w, dt, fo, vm = run(maat=mid, ampl=12.0, h_block=2.0, z_void=5.0,
                                  dz_portal=hd, Cd=0.1, years=4, ramp=3)
        if at(s, 2.0) < 0.0:
            lo = mid
        else:
            hi = mid
    print(f"  head={hd:5.1f} m  threshold MAAT = {lo:.1f} (summer T2m crosses 0 C)")
