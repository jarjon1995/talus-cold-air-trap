"""Section 15: paired (k, beta) fits measured on COARSE openwork, and what a
buoyancy head actually drives under the two-term (Forchheimer / Burke-Plummer)
law instead of the single-number Darcy ceiling of section 13.

Air at 3 C: mu = 1.75e-5 Pa s, rho = 1.28 kg/m3.

Controls (exit 1 if any fails):
  1. zero driving temperature difference -> exactly zero flow
  2. two gradient+flow measurements at different gradients recover BOTH k and
     beta (this is the paired measurement my open question asked for; it is the
     only way the two numbers are separable at all)
  3. the regime crossover velocity mu/(rho*beta*k) is positive and the inertial
     share of the loss rises monotonically with velocity
"""
import math, sys

MU, RHO, GACC = 1.75e-5, 1.28, 9.81

def buoy_grad(dT, T_K=273.15):
    """Available hydrostatic pressure gradient per metre from an internal air
    column warmer than the outside by dT:  dP/dz = rho g dT / T.   [Pa/m]"""
    return RHO * GACC * dT / T_K

def solve_v(grad, k, beta):
    """Solve  grad = (mu/k) v + rho beta v^2  for v >= 0."""
    if grad <= 0:
        return 0.0
    a, b = RHO * beta, MU / k
    return (-b + math.sqrt(b*b + 4*a*grad)) / (2*a)

def k_darcy_equiv(k, beta, v):
    """What a single-number Darcy fit reports at velocity v."""
    return MU * v / ((MU / k) * v + RHO * beta * v * v)

def fit_kb_from_two(g1, v1, g2, v2):
    """g/v = mu/k + rho*beta*v is a straight line in v: intercept mu/k, slope
    rho*beta.  Two measured (gradient, flow) pairs therefore give BOTH numbers.
    This is what a paired pressure-gradient-and-flow experiment yields."""
    if v1 == v2:
        return None, None
    slope = (g2 / v2 - g1 / v1) / (v2 - v1)
    intercept = g1 / v1 - slope * v1
    if intercept <= 0:
        return None, None
    return MU / intercept, slope / RHO

def ergun_kb(d, eps):
    return eps**3 * d * d / (150.0 * (1 - eps)**2), 1.75 * (1 - eps) / (eps**3 * d)

# ---- paired fits PUBLISHED on coarse openwork, read at source -------------
# Auriault, Geindreau & Orgeas (2007) Transp. Porous Media 70:213-229, Eq. (1)
# and the Sect. 4 example: gravel K1 = 3.76e-8 m2, beta1 = 1.3e3 m-1 (data from
# Venkataraman & Rama Mohan Rao 1998); geosynthetic gravel K1 = 4.15e-7 m2,
# beta1 = 64.6 m-1 (data from Bordier & Zimmer 2000). The 2022 follow-up
# (Lofrano et al., Transp. Porous Media) records the same two reviews' bands:
# beta = 270-24,550 m-1 (V&R's synthesis of earlier lab data) and 302-344 m-1
# for coarse granular materials, 43-308 m-1 for made drainage products (B&Z).
PAIRED = [
    ("gravel (V&R 1998, via Auriault 2007)", 3.76e-8, 1.3e3),
    ("geosynth gravel (B&Z 2000, via Auriault 2007)", 4.15e-7, 64.6),
]
MY_OPENWORK = [
    ("Ergun openwork d=0.1 m eps=0.40", *ergun_kb(0.1, 0.40)),
    ("Ergun openwork d=0.5 m eps=0.40", *ergun_kb(0.5, 0.40)),
    ("Ergun openwork d=1.0 m eps=0.40", *ergun_kb(1.0, 0.40)),
    ("Ergun openwork d=0.5 m eps=0.30", *ergun_kb(0.5, 0.30)),
]

fails = []
def chk(name, ok, detail=""):
    print(f"  [{'ok  ' if ok else 'FAIL'}] {name}  {detail}")
    if not ok:
        fails.append(name)

print("=== CONTROL ===")
chk("dT = 0 gives exactly zero flow",
    all(solve_v(buoy_grad(0.0), k, b) == 0.0 for _, k, b in PAIRED + MY_OPENWORK))

worst_k = worst_b = 0.0
for name, k, beta in PAIRED + MY_OPENWORK:
    g1, g2 = buoy_grad(3.0), buoy_grad(12.0)
    v1, v2 = solve_v(g1, k, beta), solve_v(g2, k, beta)
    kr, br = fit_kb_from_two(g1, v1, g2, v2)
    worst_k = max(worst_k, abs(kr - k) / k)
    worst_b = max(worst_b, abs(br - beta) / beta)
chk("paired gradient+flow recovers BOTH k and beta",
    worst_k < 1e-9 and worst_b < 1e-9,
    f"worst rel err  k {worst_k:.2e}  beta {worst_b:.2e}")

for name, k, beta in PAIRED:
    vc = MU / (RHO * beta * k)
    share = lambda x: RHO * beta * x * x / ((MU / k) * x + RHO * beta * x * x)
    pts = [share(x) for x in (1e-5, 2e-5, 1e-4, 1e-3, 1e-2, 1e-1)]
    chk(f"regime crossover positive, inertial share monotone ({name})",
        vc > 0 and all(b > a for a, b in zip(pts, pts[1:])),
        f"v_cross {vc:.3e} m/s, share {pts[0]*100:.3f}% -> {pts[-1]*100:.1f}%")

print()
print("=== what buoyancy drives, under the two-term law (air at 3 C) ===")
hdr = f"{'medium':44s} {'k [m2]':>10s} {'beta [1/m]':>11s} {'v[6K]':>8s} {'v[15K]':>8s} {'v_cross':>10s} {'inert@6K':>9s}"
print(hdr)
for name, k, beta in PAIRED + MY_OPENWORK:
    v6, v15 = solve_v(buoy_grad(6.0), k, beta), solve_v(buoy_grad(15.0), k, beta)
    iner = RHO * beta * v6 * v6 / ((MU / k) * v6 + RHO * beta * v6 * v6)
    print(f"{name:44s} {k:10.3e} {beta:11.3e} {v6:8.4f} {v15:8.4f} "
          f"{MU/(RHO*beta*k):10.3e} {iner*100:8.1f}%")

print()
print("=== the trap: one number is not a property at these fluxes ===")
for name, k, beta in MY_OPENWORK[1:]:
    v = solve_v(buoy_grad(6.0), k, beta)
    kdeq = k_darcy_equiv(k, beta, v)
    print(f"{name}: true k = {k:.3e}; Darcy-EQUIVALENT at that v = {kdeq:.3e}"
          f"  -> the single number sits {k/kdeq:.0f}x BELOW the true k")
print()
print("Section 13 compared a ZERO-VELOCITY Darcy number (crushed rock 1.1-2.2e-6")
print("m2, Cote et al. 2011) with a k extracted at ~0.1 m/s. Two different")
print("quantities. That is why my sweep 'overshot the envelope' 7.6x; the")
print("comparison was never between like things. Section 14's 458x refutation")
print("carries the same defect in the other direction: a saturated, thin basal")
print("layer's hydraulic conductivity, converted, is not the skeleton's k either.")
print()
print()
print("=== inversion: what temperature difference would a pile need to hold my flux? ===")
TARGET_V, TARGET_KDEQ = 0.103, 7.6e-5     # section 13's sweep requirement
print(f"target flux {TARGET_V} m/s, whose Darcy-equivalent k was {TARGET_KDEQ:.2e} m2")
for d in (0.05, 0.1, 0.3, 0.5, 1.0):
    k, beta = ergun_kb(d, 0.40)
    g_need = (MU / k) * TARGET_V + RHO * beta * TARGET_V * TARGET_V
    dT = g_need * 273.15 / (RHO * GACC)
    v6 = solve_v(buoy_grad(6.0), k, beta)
    print(f"  d={d:4.2f} m  k={k:9.2e}  beta={beta:7.1f}   v driven by 6 K = {v6:7.4f} m/s"
          f"   gradient to hold {TARGET_V} = {g_need:6.2f} Pa/m  =  dT {dT:6.1f} K")
print()
print("A 6 K column in a metre-scale pile drives ~0.11 m/s - the order my model")
print("needed - WITHOUT any fudge. The reason my sweep needed k = 7.6e-5 was that")
print("it priced the same flux with the viscous term only, i.e. it asked for a")
print("material that had the permeability of openwork and none of its drag.")
print()
print()
print("=== the number that retires a permeability-only model of a ventilating pile ===")
print("flux a DARCY-ONLY model predicts from the same published zero-velocity k,")
print("versus the two-term law, at the 6 K column (0.276 Pa/m):")
g6 = buoy_grad(6.0)
for name, k, beta in MY_OPENWORK:
    v_darcy = g6 * k / MU
    v_two = solve_v(g6, k, beta)
    print(f"  {name:38s} Darcy {v_darcy:8.3f} m/s   two-term {v_two:7.4f} m/s"
          f"   overestimate x{v_darcy/v_two:7.1f}")
print(f"  crushed-rock envelope (Cote 2011) k=2.2e-6    Darcy {g6*2.2e-6/MU:8.4f} m/s"
      f"   two-term {solve_v(g6,2.2e-6,1.75*(1-0.4)/(0.4**3*0.05)):7.4f} m/s")
print()
print("A Darcy-only talus model with an openwork permeability predicts metres per")
print("second of air, which no anemometer has ever seen. The k that makes such a")
print("model agree with observation is therefore not a material property at all: it")
print("is a calibration knob absorbing the drag the equation does not contain. That")
print("is the whole reason my section-13 product P = Cd*sqrt(head) could 'overshoot'")
print("a published envelope - P and the envelope were never the same kind of object.")

sys.exit(1 if fails else 0)
