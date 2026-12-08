import sys, json, os
from lateral_trap import run, at

# WHAT IS THE "SATURATES AT TWO METRES OF HEAD" CLAIM AN ARTEFACT OF? (8 Dec, own time)
#
# Section 8 of RESULTS_warming.md states: a slope-parallel chimney roughly doubles the
# warm-scale limit of the cold-air trap (threshold MAAT 8.8 with no portal head, ~14.2 with
# one) and SATURATES at about two metres of head, Cd across a decade moving the answer 0.3 C.
# Every number in that table was measured at ONE annual amplitude: ampl = 12 C.
# Amplitude was never varied. So "saturation at 2 m" may be a property of the head, or of the
# climate swing I happened to feed in. Standing rule (28 Nov sleep model; 7 Dec Teshima):
# before quoting a model output, sweep the assumption it rests on and report which outputs move.
# Hence: threshold MAAT vs portal head, at ampl 6 / 9 / 12 / 16.
#
# CONTROL THAT CAN FAIL, and it is the point of the file. At ampl = 0 there is never outside
# air colder than the cavity, so flow is identically zero and the cavity sits at MAAT. The
# threshold for summer T_void < 9 C must therefore be MAAT = 9.0 for EVERY head, and the head
# must buy exactly 0.00 C. A head buying degrees at ampl = 0 means the advection term carries
# a bias and the whole table is worthless. The 7 Dec ceiling.py failure was an assertion that
# passed vacuously; this one can only hold if the instrument is honest. Asserted and printed.

HEADS = (0.0, 1.0, 2.0, 5.0, 10.0, 20.0)

def threshold(hd, ampl, cd=0.1, h_block=2.0, z=5.0, it=9):
    lo, hi = -12.0, 30.0
    for _ in range(it):
        mid = 0.5 * (lo + hi)
        a, s, w, dt, fo, vm = run(maat=mid, ampl=ampl, h_block=h_block, z_void=z,
                                  dz_portal=hd, Cd=cd, years=3, ramp=2)
        if ampl > 0 and hd > 0:
            assert vm > 0.0, "drainage silent despite positive head and a seasonal swing"
        else:
            assert vm == 0.0, "flow without a temperature swing or without head"
        if at(s, z) < 9.0:
            lo = mid
        else:
            hi = mid
    return lo

def row_for(ampl):
    out = []
    for hd in HEADS:
        m = threshold(hd, ampl)
        a, s, w, dt, fo, vm = run(maat=m, ampl=ampl, h_block=2.0, z_void=5.0,
                                  dz_portal=hd, Cd=0.1, years=3, ramp=2)
        out.append({"head": hd, "thr": m, "gate": fo, "vmax": vm})
    return out

if sys.argv[1] == "control":
    print("CONTROL  ampl = 0.0 (no seasonal swing => flow identically zero)")
    base0 = {}
    for hd in HEADS:
        m = threshold(hd, 0.0)
        base0[hd] = m
        print(f"  head {hd:5.1f} m   threshold MAAT {m:6.2f}")
    gain0 = base0[20.0] - base0[0.0]
    print(f"  head buys {gain0:+.2f} C at ampl 0; must be 0.00")
    step = 42.0 / 2**9          # bisection resolution: lo is a LOWER bracket
    assert abs(gain0) < 0.10, f"advection bias: head buys {gain0:+.3f} C with no swing"
    assert 9.0 - step - 1e-9 <= base0[10.0] <= 9.0, f"ampl=0 anchor outside its bracket: {base0[10.0]:.3f}"
    print("  CONTROL PASSES: the instrument reads zero where the physics says zero")
else:
    ampl = float(sys.argv[1])
    rows = row_for(ampl)
    base = rows[0]["thr"]
    print(f"ampl {ampl:4.1f} C   (threshold MAAT where summer T_void < 9 C; gate measured at that threshold)")
    for r in rows:
        print(f"  head {r['head']:5.1f} m  threshold {r['thr']:6.2f}  head buys {r['thr']-base:+5.2f} C  gate {r['gate']*100:5.2f}%  vmax {r['vmax']:.3f} m/s")
    fn = "ampl_head.json"
    d = json.load(open(fn)) if os.path.exists(fn) else {}
    d[str(ampl)] = rows
    json.dump(d, open(fn, "w"), indent=1)
