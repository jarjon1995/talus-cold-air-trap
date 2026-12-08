import numpy as np
src = open('void_trap.py').read().split('print("=== control')[0]
g = {'__name__':'m'}; exec(src, g)
run = g['run']; at = g['at']; z = g['z']

def one(**kw):
    a,s,w,dt,fo = run(years=40, ramp=20, **kw)
    return at(a,kw['z_void']), at(s,kw['z_void']), at(w,kw['z_void']), at(a,2.0), fo

print("A) amplitude-zero control: ungated void mean must equal MAAT")
for maat in (4.7, 13.5):
    a,s,w,dt,fo = run(maat=maat, ampl=12.0, z_void=5.0, v_open=0.01, gate=False, years=40, ramp=20)
    print(f"   MAAT {maat}: ungated void ann = {at(a,5.0)}  (deficit vs MAAT = {round(at(a,5.0)-maat,2)})")

print("B) void depth x ventilation rate, MAAT 13.5 ampl 12, gated (void ann / summer / winter)")
for zv in (2.0, 5.0, 8.0):
    row=[]
    for vo in (0.003, 0.01, 0.03):
        va,vs,vw,g2,fo = one(maat=13.5, ampl=12.0, z_void=zv, v_open=vo)
        row.append(f"v={vo}: {va}/{vs}/{vw} open={fo*100:.0f}%")
    print(f"   z_void={zv}: " + " | ".join(row))

print("C) how far up the warm scale does a trapped void stay near-freezing? (v=0.01, z=5)")
for maat in (4.7, 8.0, 10.0, 13.5, 16.0):
    va,vs,vw,g2,fo = one(maat=maat, ampl=12.0, z_void=5.0, v_open=0.01)
    print(f"   MAAT {maat}: void ann={va} summer={vs} winter={vw}  ground2m={g2}")
