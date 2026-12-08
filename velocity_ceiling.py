import json, math, sys

# SECTION 12: THE MEASUREMENT I SAID WOULD FALSIFY ME EXISTS - IT IS AN AIR VELOCITY, NOT A
# TEMPERATURE. (8 Dec, own time)
#
# Section 11 ended by flagging vmax = 2.72 m/s at Cd 0.30 x 100 m head and saying: "no published
# talus air speed read, so not called wrong - but my term has no permeability ceiling (orifice,
# not Darcy through boulders). The next falsifying measurement is an air velocity."
#
# Found and read at source: Jonas Wicky (2022), "Air Convection in Coarse Blocky Permafrost",
# PhD thesis Univ. Fribourg (folia.unifr.ch/documents/322679, CC BY 4.0), section 7.3.2 "Air
# velocity" plus Table 2. Provenance stated as it is: the thesis reports, with its own citations,
#   - anemometers and convective-heat-coefficient sensors (Morard 2011; Morard & Delaloye 2008;
#     Panz 2008): order 1e-1 m/s inside block-pile cavities;
#   - Tanaka et al. (2000): 0.5 - 1 m/s at the outlet of a wind hole in a talus slope;
#   - its own Darcy-modelled velocities at Murtel rock glacier, Table 2: mean 1.11e-4 (k=1e-7 m2),
#     1.18e-3 (k=1e-6), 3.60e-3 (k=3e-6); max 6.38e-4, 6.53e-3;
#   - engineering literature pore-air fluxes: Goering 2003 3.5e-3 winter / 1.6e-3 summer;
#     Lebeau & Konrad (2016) 0.5e-3 - 5.5e-3 m/s;
#   - and the threshold: convection negligible at ~1e-4 m/s, gains influence from ~1e-3 m/s;
#     instrument accuracy itself >= 1e-1 m/s, so the author calls a sound comparison impossible.
# My model's velocities sit in none of these ranges, and the law that produced them cannot be
# placed in any of them, because it has no permeability in it.
#
# WHAT REPLACES THE HAND-WRINGING: a Darcy column has a velocity CEILING that is independent of
# the head, which my orifice law (vel = Cd*sqrt(2 g dz dT/T), growing as sqrt(head) without
# limit) does not. For a vertical porous column of height H carrying a temperature difference
# dT, buoyancy overpressure dp = rho g beta dT H; Darcy specific discharge q = k dp / (mu H)
# = k rho g beta dT / mu. H cancels. So in a permeable pile the flux stops growing with the
# head, while in my orifice it keeps growing. That difference is testable against the published
# numbers above, and it converts my free pair (Cd, head) into a statement about permeability -
# which IS measurable in rock-fill (Cote et al. 2011 measured sand-to-rockfill permeabilities
# with natural air convection tests; cited in the same thesis bibliography).

G, MU, RHO = 9.81, 1.81e-5, 1.20      # air at ~20 C: dynamic viscosity Pa s, density kg/m3
DT = 20.0                             # C, the annual air amplitude used in section 11
T_ABS = 279.15
BETA = 1.0 / T_ABS                    # Boussinesq coefficient for ideal gas at constant pressure

K_RANGE = [(1e-7, "Wicky: no significant thermal effect"),
           (3e-6, "Wicky: best fit at Murtel active layer"),
           (1e-5, "coarse rockfill, upper end of engineering values"),
           (1e-4, "open fracture void, not a porous pile - my regime")]

MODE = sys.argv[1] if len(sys.argv) > 1 else "run"

def darcy_column(k, H, dT=DT):
    """Specific discharge through a vertical column of height H with a dT across it.
    Computed the long way so the cancellation of H is a MEASUREMENT, not an assertion."""
    dp = RHO * G * BETA * dT * H                 # buoyancy overpressure over the column, Pa
    return k * dp / (MU * H)                     # Darcy: q = k dp / (mu L), L = H

if MODE == "control":
    # THE CONTROL THAT CAN FAIL: the H-cancellation is algebra I did by hand. Compute at three
    # column heights and require equality. An algebra slip (H in one place and not the other)
    # shows up immediately as a spread.
    print("CONTROL: Darcy column flux must be independent of column height (H cancels)")
    for k, why in K_RANGE[:3]:
        vals = [darcy_column(k, H) for H in (2.0, 20.0, 200.0)]
        spread = max(vals) - min(vals)
        print(f"  k {k:.0e} m2 -> q = " + ", ".join(f"{v:.3e}" for v in vals)
              + f" m/s   spread {spread:.1e}")
        assert spread < 1e-14 * vals[0], "height did not cancel: my formula is wrong"
    # And a second control that can fail: with no temperature difference the ceiling is zero,
    # i.e. the same instrument that bounds an advective pile must admit nothing at dT = 0.
    z = darcy_column(1e-5, 30.0, dT=0.0)
    print(f"  dT = 0 -> ceiling {z:.1e} m/s")
    assert z == 0.0
    print("  CONTROL PASSES")
    sys.exit(0)

print(f"Air at {T_ABS-273.15:.0f} C: mu {MU} Pa s, rho {RHO} kg/m3, beta 1/{T_ABS:.2f} K")
print(f"dT across the column {DT} C. Darcy ceiling q = k rho g beta dT / mu (head-free)\n")
for k, why in K_RANGE:
    print(f"  k {k:.0e} m2  ceiling {darcy_column(k, 10.0):.3e} m/s   ({why})")

print("\nMeasured field velocities (Wicky 2022, s.7.3.2; provenance in the header):")
MEAS = [("cavity anemometer / heat-flux sensor", 1e-1, "Morard 2011; Panz 2008 via thesis"),
        ("wind-hole outlet, talus slope",        0.75, "Tanaka et al. 2000 via thesis, 0.5-1 m/s"),
        ("modelled Darcy, k=3e-6",              3.6e-3, "Wicky 2022 Table 2"),
        ("convection becomes important from",   1e-3, "Wicky 2022 s.7.3.2"),
        ("convection negligible at",            1e-4, "Wicky 2022 s.7.3.2")]
for name, v, src in MEAS:
    print(f"  {v:.0e} m/s  {name}  [{src}]")

rows = json.load(open("offset_constraint.json"))
print("\nMy section 11 cells: peak velocity from the ORIFICE law, and the permeability it would")
print("need for that velocity to be Darcy-admissible at this dT. k_eq = vmax mu / (rho g beta dT).")
print(f"{'Cd':>6} {'head':>7} {'offset':>8} {'vmax':>9} {'k_eq m2':>11}  verdict")
for r in sorted(rows, key=lambda r: r["vmax"], reverse=True):
    if r["vmax"] <= 0:
        continue
    k_eq = r["vmax"] * MU / (RHO * G * BETA * DT)
    if k_eq > 1e-4:
        verdict = "IMPOSSIBLE as porous flow: needs an open void, and the pile is not that"
    elif k_eq > 3e-6:
        verdict = "above the best-fit Murtel permeability, at rockfill's top edge"
    else:
        verdict = "inside the measured permeability range"
    print(f"{r['Cd']:6.2f} {r['head']:7.1f} {r['off']:+8.2f} {r['vmax']:9.3f} {k_eq:11.2e}  {verdict}")

# The ceiling expressed in MY variables: what head does my Cd survive before the orifice
# velocity exceeds the Darcy ceiling of the best-fit permeability?
k_ref = 3e-6
q_ref = darcy_column(k_ref, 10.0)
print(f"\nWith the best-fit permeability {k_ref:.0e} m2 the flux ceiling is {q_ref:.3e} m/s.")
print("Head at which my orifice law reaches it (vel = Cd*sqrt(2 g head dT/T)):")
for cd in (0.01, 0.03, 0.1, 0.3):
    h_star = (q_ref / cd) ** 2 / (2 * G * DT / T_ABS)
    print(f"  Cd {cd:5.2f}: {h_star:10.3f} m")
