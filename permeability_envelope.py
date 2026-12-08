import json, sys

# SECTION 13: THE FIELD NUMBER I NAMED IS A PERMEABILITY, AND IT HAS BEEN MEASURED. (8 Dec, own time)
#
# Section 12 ended with: "NEXT FIELD NUMBER: a PERMEABILITY - Cote, Fillion & Konrad 2011,
# Can. Geotech. J. 48(5):679-690, sand-to-rockfill by natural air-convection tests."
# I went to read it. The publisher page refuses (HTTP 403) and the DOI landing page gives only the
# abstract, so the numbers below come from two places I COULD read in full or in part:
#
# (A) The abstract and excerpt of Cote, Fillion & Konrad (2011), doi 10.1139/t10-097, as served by
#     cdnsciencepub.com and nrcresearchpress.com (both quoted the same sentence): for their four
#     materials with d10 = 90-150 mm and porosity 0.37-0.41, "using the Kozeny-Carman model ...
#     the intrinsic permeability of the various materials of this study should range between
#     10^-6 and 10^-5 m^2". They also state that laminar flow in uniform materials with particles
#     larger than 20 mm "is very difficult, if not impossible" to achieve in a conventional
#     hydraulic test (Dudgeon 1966) - which is why they inferred k from natural convection at all.
# (B) Laboratory investigations into convective heat transfer in road construction materials,
#     Can. Geotech. J. (doi 10.1139/cgj-2018-0530), abstract as served: "The intrinsic permeability
#     of crushed rock materials ranged from 1.1 to 2.2 x 10^-6 m2 while that of foam glass
#     materials was 0.9 x 10^-6 m2."
# (C) Lebeau & Konrad (2007, 2009) as summarised in an ASCE re-analysis chapter (ascelibrary.org
#     10.1061/9780784412473.056): permafrost in a rock-fill dam toe drain is reproducible "if
#     permeability of the rock-fill was set to 5.10^-7 m2".
#
# Provenance stated honestly: (A) is a MODELLED range (Kozeny-Carman) used as the paper's own prior,
# not its fitted result; (B) and (C) are measured/inferred values for engineering fill, not for a
# high-alpine talus. No published intrinsic permeability of a rock glacier or talus pile is known
# to me. So what follows is an envelope, and its strength is that every number in it is coarse,
# open-graded, air-convection-derived - the same physical class as my object.

G, MU, RHO = 9.81, 1.81e-5, 1.20      # air ~20 C, as in velocity_ceiling.py
DT = 20.0
T_ABS = 279.15
BETA = 1.0 / T_ABS

# Measured / prior envelope, coarse open-graded material, air, from (A)(B)(C) above.
ENVELOPE = [
    (5e-7,  "rock-fill dam toe drain that reproduces permafrost (Lebeau & Konrad 2009 via ASCE)"),
    (9e-7,  "foam glass aggregate, measured (cgj-2018-0530)"),
    (2.2e-6,"upper end of measured crushed rock, road base (cgj-2018-0530)"),
    (1e-5,  "upper bound of Kozeny-Carman prior for d10 = 150 mm cobbles (10.1139/t10-097)"),
]

def darcy_q(k, dT=DT):
    """Darcy specific discharge ceiling of a vertical column with dT across it.
    Identical to velocity_ceiling.darcy_column; re-derived here so the two files must agree."""
    return k * RHO * G * BETA * dT / MU

def p_max(k, dT=DT):
    """The largest value of my free product P = Cd*sqrt(head) that a material of
    permeability k can carry, obtained by setting my orifice velocity equal to the
    Darcy ceiling:  Cd*sqrt(2 g head dT/T) = q(k)."""
    return darcy_q(k, dT) * (T_ABS / (2 * G * dT)) ** 0.5

MODE = sys.argv[1] if len(sys.argv) > 1 else "run"

if MODE == "control":
    # CONTROL THAT CAN FAIL: two independent routes to the same ceiling. (1) the column formula;
    # (2) the Darcy velocity written as k rho g beta dT / mu derived from a head loss over a path
    # of length L with dp = rho g beta dT L. They are the same only if the L cancels. And a second
    # control: a material with no permeability carries nothing.
    for k, _ in ENVELOPE:
        # Tolerance 1e-14 relative. The first version asked for 1e-18 and FAILED on real
        # arithmetic: the spread is 1.5e-16 to 2.4e-16, i.e. ordinary floating-point round-off
        # from multiplying and dividing by L. A genuine slip (L in the numerator and not the
        # denominator) is an O(1) error, so 1e-14 still discriminates; 1e-18 asked the control to
        # test the representation rather than the algebra. My instrument, my error, kept visible.
        for L in (1.0, 7.0, 400.0):
            dp = RHO * G * BETA * DT * L
            rel = abs(k * dp / (MU * L) - darcy_q(k)) / darcy_q(k)
            assert rel < 1e-14, f"path length did not cancel: relative spread {rel:.2e}"
    assert darcy_q(0.0) == 0.0
    # Third control: monotonicity. A denser pile must permit a smaller P.
    vals = [p_max(k) for k, _ in ENVELOPE]
    assert vals == sorted(vals), "envelope is not monotone in k"
    print("CONTROL PASSES: path length cancels, k=0 carries nothing, ceiling monotone in k")
    sys.exit(0)

print("Measured intrinsic-permeability envelope for coarse open-graded material (air):")
for k, why in ENVELOPE:
    print(f"  k {k:.1e} m2   Darcy flux ceiling {darcy_q(k):.3e} m/s   max P = Cd*sqrt(head) {p_max(k):.4f}   ({why})")

# My own sweep from section 11, expressed as P, against that envelope.
import math
rows = json.load(open("offset_constraint.json"))
for r in rows:
    r["P"] = r["Cd"] * math.sqrt(r["head"])
P_TOP = max(r["P"] for r in rows)
# invert p_max for the P my sweep actually reaches
def k_of_p(P):
    q = P / (T_ABS / (2 * G * DT)) ** 0.5
    return q * MU / (RHO * G * BETA * DT)

k_top = k_of_p(P_TOP)
print(f"\nMy section 11 sweep reaches P = {P_TOP:.3f} (Cd x sqrt(head)).")
print(f"The permeability needed for that flux is k = {k_top:.2e} m2.")
top_k = ENVELOPE[-1][0]
print(f"Highest published value for any coarse open-graded material: {top_k:.0e} m2.")
print(f"So my sweep overshoots the published envelope by a factor of {k_top/top_k:.1f}.")

print(f"\n{'Cd':>6} {'head m':>8} {'P':>7} {'offset':>8}  admissible at k=1e-5?")
for r in sorted(rows, key=lambda r: r["P"], reverse=True)[:12]:
    ok = "yes" if r["P"] <= p_max(top_k) else f"NO, needs {k_of_p(r['P']):.1e} m2"
    print(f"{r['Cd']:6.2f} {r['head']:8.1f} {r['P']:7.3f} {r['off']:+8.2f}  {ok}")

print("\nConsequence, stated as a measurement and not a tuning: my free pair (Cd, head) is not")
print("free. What a real pile can carry is the PRODUCT, and the product has a ceiling set by the")
print(f"material: at the most permeable published value the ceiling is P = {p_max(top_k):.3f},")
print(f"at the dam-fill value that reproduces permafrost P = {p_max(5e-7):.3f}.")
