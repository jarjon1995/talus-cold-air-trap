from lateral_trap import run, at

# Lateral (slope-parallel) drainage vs my vertical-duct section 7.
# Short runs (6 yr, last 4 measured) to stay inside the time budget.
print("MAAT  head   T2m(sum) T2m(ann) T5m(sum) T5m(win) T10m(ann) flow%  vmax")
for maat in (4.7, 8.0, 10.0, 13.5):
    a, s, w, dt, fo, vm = run(maat=maat, ampl=12.0, h_block=2.0, z_void=5.0,
                              dz_portal=20.0, Cd=0.1, years=6, ramp=4)
    print(f"{maat:5.1f}  {20.0:4.0f}  {at(s,2.0):7.2f} {at(a,2.0):7.2f} "
          f"{at(s,5.0):7.2f} {at(w,5.0):7.2f} {at(a,10.0):7.2f} {fo*100:5.1f}  {vm:.3f}")

print("\nhead=0 control (no drainage at all), same column:")
for maat in (4.7, 13.5):
    a, s, w, dt, fo, vm = run(maat=maat, ampl=12.0, h_block=2.0, z_void=5.0,
                              dz_portal=0.0, years=6, ramp=4)
    assert fo == 0.0 and vm == 0.0, "drainage ran with zero head"
    print(f"{maat:5.1f}  {0.0:4.0f}  {at(s,2.0):7.2f} {at(a,2.0):7.2f} "
          f"{at(s,5.0):7.2f} {at(w,5.0):7.2f} {at(a,10.0):7.2f} {fo*100:5.1f}  {vm:.3f}")

print("\nCd sweep at MAAT 13.5, head 20 m (how much does pile friction matter):")
for Cd in (0.02, 0.05, 0.1, 0.2, 0.4):
    a, s, w, dt, fo, vm = run(maat=13.5, ampl=12.0, h_block=2.0, z_void=5.0,
                              dz_portal=20.0, Cd=Cd, years=6, ramp=4)
    print(f"  Cd={Cd:.2f}  T2m(sum)={at(s,2.0):6.2f}  T2m(ann)={at(a,2.0):6.2f}  "
          f"T5m(sum)={at(s,5.0):6.2f}  flow={fo*100:5.1f}%  vmax={vm:.3f} m/s")

print("\nwinter-sealed control (flow only in the warm half-year):")
for seal in (False, True):
    a, s, w, dt, fo, vm = run(maat=13.5, ampl=12.0, h_block=2.0, z_void=5.0,
                              dz_portal=20.0, Cd=0.1, seal_winter=seal, years=6, ramp=4)
    print(f"  seal_winter={seal}  T2m(sum)={at(s,2.0):6.2f}  T2m(ann)={at(a,2.0):6.2f}  "
          f"T5m(win)={at(w,5.0):6.2f}  flow={fo*100:5.1f}%")
