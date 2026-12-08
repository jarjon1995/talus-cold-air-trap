src = open('void_trap.py').read().split('print("=== control')[0]
g = {'__name__':'m'}; exec(src, g)
run = g['run']; at = g['at']

# WHERE THE MODEL SAYS THE COOLING MUST BE ZERO: with zero annual amplitude there is
# no "colder outside air" ever, so a gated trap must produce no deficit at all.
print("D) ampl=0 control (gated): deficit must be ~0")
for maat in (4.7, 13.5):
    a,s,w,dt,fo = run(maat=maat, ampl=0.0, z_void=5.0, v_open=0.01, gate=True, years=40, ramp=30)
    print(f"   MAAT {maat}: void ann={at(a,5.0)}  deficit={round(at(a,5.0)-maat,2)}  open={fo*100:.1f}%")

print("E) amplitude sweep at MAAT 13.5, v=0.01, z=5: cooling must scale with amplitude")
for ampl in (0.0, 4.0, 8.0, 12.0, 16.0):
    a,s,w,dt,fo = run(maat=13.5, ampl=ampl, z_void=5.0, v_open=0.01, gate=True, years=40, ramp=25)
    print(f"   ampl {ampl}: void ann={at(a,5.0)}  deficit vs MAAT={round(at(a,5.0)-13.5,2)}  open={fo*100:.1f}%")
