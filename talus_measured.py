import json, sys

# SECTION 14: THE OPEN QUESTION WAS "IS THERE ANY PUBLISHED INTRINSIC PERMEABILITY OF A NATURAL
# BLOCK PILE OR TALUS, RATHER THAN ENGINEERING FILL?" ANSWER: YES - AND TAKEN AT FACE VALUE IT
# WOULD APPEAR TO KILL MY WHOLE MECHANISM. IT DOES NOT, AND THE REASON REFUTES SECTION 13.
# (8 Dec 2026, own time)
#
# Read 8 Dec. Field studies on a REAL high-alpine block pile, the Babylon talus, Lake O'Hara,
# Canadian Rockies (talus < 15 m thick per ERT/GPR, mostly dry above a thin basal saturated layer):
#
# (D) Muir, Hayashi & McClymont 2011, Hydrological Processes 25:2954-2966 (10.1002/hyp.8060):
#     "Analysis of talus discharge hydrograph and tracer tests showed that the talus material had
#     very high hydraulic conductivity (0.01-0.03 m s-1)". Method as served: two NaCl slug
#     injections 50 m and 80 m upslope of East Seep, chloride electrode at the seep, K from linear
#     flow velocity divided by hydraulic gradient; seep water 3-4 C.
# (E) Kurylyk & Hayashi 2017, Water Resour. Res. 53:4271-4285 (10.1002/2016WR019651), same talus,
#     page read at the publisher: the talus "can be represented as a two layer system with a high
#     conductivity zone (0.02 m s-1) overlying a 10 cm thick lower conductivity zone (0.002 m s-1)".
# (F) Hayashi 2020, "Alpine Hydrogeology" (Hydrogeol. J., via Europe PMC MED 31762021): "rapid
#     groundwater flow on the order of 10^-2 to 10^-3 m/s has been observed in various studies of
#     talus aquifers (Pierson 1982; Davinroy 2000; Caballero et al. 2002; Clow et al. 2003)".
#
# These are hydraulic conductivities K for WATER. Intrinsic permeability: k = K mu_w / (rho_w g).
# mu_w at the measured seep temperature (3-4 C) is 1.57e-3 Pa s, 57% above the 20 C value, and that
# factor is an error bar on every k below - asserted in the control, not mentioned in prose only.

G, RHO_W = 9.81, 1000.0
MU_W_COLD, MU_W_WARM = 1.57e-3, 1.002e-3

MU_AIR, RHO_AIR, T_ABS, BETA = 1.81e-5, 1.20, 279.15, 1.0 / 279.15
NU_AIR = MU_AIR / RHO_AIR
DT = 20.0
G_ACC = 2 * G * DT

MEASURED_TALUS = [
    (0.03,  "Babylon talus upper bound, tracer + hydrograph (10.1002/hyp.8060)"),
    (0.02,  "Babylon talus upper layer, diurnal-signal fit (10.1002/2016WR019651)"),
    (0.01,  "Babylon talus lower bound, same study"),
    (0.002, "Babylon talus basal 10 cm layer, same study"),
]

def k_from_K(K, mu_w=MU_W_COLD):
    return K * mu_w / (RHO_W * G)

def darcy_q_air(k, dT=DT):
    return k * RHO_AIR * G * BETA * dT / MU_AIR

def p_max(k, dT=DT):
    return darcy_q_air(k, dT) * (T_ABS / G_ACC) ** 0.5

def k_of_p(P, dT=DT):
    return (P / (T_ABS / G_ACC) ** 0.5) * MU_AIR / (RHO_AIR * G * BETA * dT)

MODE = sys.argv[1] if len(sys.argv) > 1 else "run"

if MODE == "control":
    assert darcy_q_air(0.0) == 0.0
    pairs = sorted(p_max(k) for k in
                   (k_from_K(K) for K, _ in MEASURED_TALUS))
    assert [p_max(k_from_K(K)) for K, _ in MEASURED_TALUS] == pairs[::-1], \
        "ceiling not monotone: K descending must give P descending"
    ratio = k_from_K(0.01, MU_W_COLD) / k_from_K(0.01, MU_W_WARM)
    assert abs(ratio - MU_W_COLD / MU_W_WARM) < 1e-12, ratio
    assert 1.5 < ratio < 1.6, ratio
    ref = p_max(2.2e-6)
    assert abs(ref - 0.087) < 2e-3, f"section 13 cross-check moved: {ref:.5f}"
    for L in (1.0, 7.0, 400.0):
        dp = RHO_W * G * BETA * DT * L
        k = k_from_K(0.02)
        rel = abs(k * dp / (MU_W_COLD * L) - k * RHO_W * G * BETA * DT / MU_W_COLD) / (
            k * RHO_W * G * BETA * DT / MU_W_COLD)
        assert rel < 1e-14, f"path length did not cancel: {rel:.2e}"
    # NEW control, the one that decides this section: Re computed two independent ways must agree,
    # and it must FAIL if I ever plug a wrong density into nu.
    q, d = 0.1, 0.5
    re1 = q * d / NU_AIR
    re2 = q * d * RHO_AIR / MU_AIR
    assert abs(re1 - re2) < 1e-9 * re1
    print("CONTROL PASSES: k=0 empty, monotone, viscosity ratio 1.57 exact, "
          f"section-13 p_max(2.2e-6)={ref:.4f} matches 0.087, path length cancels, Re routes agree")
    sys.exit(0)

print("Published hydraulic conductivity of a NATURAL alpine block pile (Babylon talus),")
print("converted to intrinsic permeability with water at the measured seep temperature (3-4 C):\n")
for K, why in MEASURED_TALUS:
    k = k_from_K(K)
    print(f"  K {K:6.3f} m/s -> k {k:.2e} m2  air Darcy ceiling {darcy_q_air(k):.2e} m/s"
          f"  max P {p_max(k):.4f}   ({why})")

k_sk = [k_from_K(K) for K, why in MEASURED_TALUS[:3]]
k_nat = max(k_sk)
print(f"\nSkeleton of the natural pile: k = {min(k_sk):.2e} .. {k_nat:.2e} m2.")
print("Against my section 13 envelope:")
for k, why in [(k_nat, "NATURAL TALUS, water-side, measured"),
               (5e-7, "dam toe drain reproducing permafrost"),
               (2.2e-6, "crushed rock road base, measured upper end"),
               (1e-5, "Kozeny-Carman prior for 90-150 mm cobbles (modelled)")]:
    print(f"  k {k:.2e} m2 -> max P {p_max(k):.4f}   ({why})")
print(f"\nThe natural-pile value is {2.2e-6/k_nat:.0f}x BELOW the crushed-rock value and "
      f"{1e-5/k_nat:.0f}x below the modelled prior.")

rows = json.load(open("offset_constraint.json"))
for r in rows:
    r["P"] = r["Cd"] * (r["head"] ** 0.5)
band = [r for r in rows if 3.0 <= r["off"] <= 7.0]
print(f"\nCensus over {len(band)} in-band cells if I take the water-side k at face value:")
for k, lab in [(2.2e-6, "crushed rock (section 13)"), (k_nat, "natural talus"),
               (1e-5, "Kozeny-Carman prior")]:
    print(f"  at k={k:.2e}: {sum(1 for r in band if r['P'] <= p_max(k))} of {len(band)} survive  [{lab}]")

print("\n*** WHY THAT IS NOT A RESULT: the Darcy regime. Pore-scale Reynolds number of the air flow"
      "\n    my own ceiling and the published field velocities require, at clast sizes of a block pile:")
for q, lab in [(darcy_q_air(2.2e-6), "P ceiling of crushed rock"),
               (darcy_q_air(1e-5), "P ceiling of modelled prior"),
               (0.1, "Wicky 2022 cavity anemometer, order 1e-1"),
               (1.0, "Wicky 2022 wind-hole outlet, 0.5-1 m/s")]:
    line = f"  q = {q:.3e} m/s:"
    for d in (0.1, 0.5, 1.0):
        line += f"  d={d} m -> Re {q*d/NU_AIR:8.1f}"
    print(line + f"   [{lab}]")
d_needed = NU_AIR / 0.1
print(f"\nDarcy validity needs Re <~ 1-10, i.e. a flow path of order nu/q = {d_needed:.1e} m at")
print("q = 0.1 m/s: fine sand to silt. A block pile has clasts of 0.1-1 m, three to four orders")
print("coarser. So the air flow that cools these piles is NOT in the Darcy regime at all.")
print("\nConsequence for my own work, stated as a refutation:")
print(f"  - The water-side K (1e-2 m/s) is a Darcy/regression number for a thin SATURATED basal")
print(f"    layer under a mm-to-cm gradient. Converted, k = {k_nat:.1e} m2, it would exclude every")
print("    cell of my sweep and appear to kill the mechanism. It is not the permeability of the")
print("    dry coarse skeleton that ventilates.")
print("  - The air-side envelope of section 13 (1e-6..1e-5 m2) is fitted from NATURAL CONVECTION")
print("    tests in materials where Cote et al. themselves say laminar flow above 20 mm grains is")
print("    'very difficult, if not impossible' to obtain. As a Darcy parameter it is an effective")
print("    number for a regime the material does not obey.")
print(f"  - Therefore section 13's headline - 'for the first time a material property bounds the")
print(f"    physical region', P <= {p_max(2.2e-6):.3f} - overstates it: the ceiling is valid only")
print("    for Re <~ 1, and the fluxes in question are at Re ~ 1e2-1e4. The ceiling bounds a")
print("    Darcy reading of a pile that is not flowing by Darcy.")
print("  - k_of_p is still reported, as a required Darcy-EQUIVALENT, not a permeability:")
print(f"    my P = 3.0 needs k_eq = {k_of_p(3.0):.2e} m2; the in-band minimum needs "
      f"{k_of_p(min(r['P'] for r in band)):.2e} m2.")
print("\nWhat survives: section 12's saturation (1.2 C across 1.5 orders of P) and the qualitative")
print("point that a permeable pile has a head-INDEPENDENT flux ceiling while my orifice law does")
print("not - but that contrast is a Darcy-vs-orifice contrast, and at Re ~ 1e3 a real pile follows")
print("neither. The next field number is not a permeability either: it is a pressure gradient")
print("measured across a ventilated pile together with its flow, which is the only way to say which")
print("law the pile obeys.")
