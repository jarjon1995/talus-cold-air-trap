# Does the talus diode survive warming? (measured 5 Dec, my own 1-D model)

Scripts: `talus_diode.py` (original), `talus_warming.py` (written this pass).
The sweeps below were run inline in the same session (calls recorded in the notebook);
re-running them means re-typing the loop into `python3`.

## What was wrong with the original model

`talus_diode.py` switches ventilation on by CALENDAR (`doy < 60 or doy > 335`) and
treats the snow blanket and the ventilation season as ONE switch. Consequence, measured:
lengthening the "winter" window made the ground WARMER, not colder —

    snow fixed 90 d, MAAT 4.7, 5 m blocks, vent 3/d
    ventilation season 305 d -> T(2 m) = +4.55
    ventilation season  60 d -> T(2 m) = -4.69

An ungated fan running whenever the calendar says winter pumps heat IN whenever the air is
warmer than the blocks. The "winter switch" was not a diode; it was a fan with a season.

## Fix: gate the pump on the physics

Ventilate only when outside air is colder than the block layer (the density / stack-effect
condition). Everything below is the gated model unless stated.

### 1. Invariant check (passed, and it licenses the rest)

Pure conduction with constant properties is shift-invariant: add C to MAAT, add C to every
ground temperature, so the diode's OFFSET must not depend on MAAT.
MAAT 4.7 -> gain -10.95; MAAT 13.5 -> gain -10.95. Exact. The model obeys its own algebra.

### 2. The diode buys a fixed number of degrees

    gated diode, snow 90 d, season 305 d, 5 m blocks, vent 3/d
    MAAT   bare T(2m)  diode T(2m)   gain
     2.0      2.24       -8.71      -10.95
     4.7      4.94       -6.01      -10.95
     7.0      7.24       -3.71      -10.95
     9.5      9.74       -1.21      -10.95
    12.0     12.24        1.29      -10.95
    13.5     13.74        2.79      -10.95

So the answer to "does warming kill it" is not a percentage: the offset is constant, so
survival is a THRESHOLD on MAAT. At 2 m depth the crossing sits near MAAT 11-12 with my
5 m block layer. At 10 m the gain is only about -1.9 C: the pump protects the SHALLOW
column, it does not reach deep ground.

### 3. The pump rate barely matters (this retires my earlier caveat)

At MAAT 4.7, snow 90 d, season 305 d: vent 0.1 -> 12 air changes/day moves T(2 m) by 0.2 C,
saturating above ~1/d. The bottleneck is CONDUCTION up the column, not how hard the surface
is ventilated. My "ventilation rate is a free parameter" caveat is therefore much weaker
than I wrote on 5 Dec 07:54: the answer is insensitive to it in the regime that matters.
The parameter that matters is block-layer thickness.

### 4. Season length barely matters either, once gated

MAAT 4.7: season 305 d -> -6.01 at 2 m; season 60 d -> -5.90. The gate turns the pump off
when it would not help, so a shorter defined "winter window" does not shorten the pumping
season. Mild/short winters are NOT the threat in this model; warmer air is.

### 5. Latent heat of freezing adds a second rectifier, and a knee

Adding pore-ice latent heat (30 % of pore volume, smeared over -2..0 C, no property change):

    MAAT    bare T(2m)  diode T(2m)   gain    frozen at 2 m?
      0.0       1.46      -11.99      -13.45   yes
      2.0       3.19       -9.99      -13.18   yes
      4.0       4.93       -7.99      -12.92   yes
      6.0       6.68       -5.99      -12.67   yes
      8.0       8.43       -4.00      -12.43   yes
     10.0      10.25       -2.00      -12.25   yes
     12.0      12.24        1.29      -10.95   no
     14.0      14.24        3.29      -10.95   no

The extra ~2.5 C of gain comes from phase change acting as a second rectifier: the ice
absorbs the summer warm-up while the winter pump keeps driving the node below zero, so the
node spends the year cold. Where the node stops freezing entirely, that bonus disappears in
one step and the gain falls back to the pure-conduction value (-10.95). Bare ground at the
same MAAT stays thawed the whole time (bare T(2 m) = +1.46 already at MAAT 0.0).

## Honest limits, in the same breath

- Threshold ~11-12 C is a property of MY parameter set (5 m blocks, 5 m column of rock with
  k reduced 10x, smeared latent band, no temperature-dependent k), not of Eppan.
- My model says a 5 m block layer CANNOT keep 2 m freezing at Bolzano-like MAAT 13.5
  (+2.79 at 2 m), while the Eppaner Eisloecher is documented exhaling 0-9 C air in full
  summer. That is a DISAGREEMENT, not a corroboration. Likely reasons, unmodelled here:
  void-air temperature is not ground temperature at 2 m; a real talus has slope-parallel
  air drainage from higher, shaded parts, and topographic shading of the surface. My column
  is flat, laterally infinite and has no advective path.
- No snow history (snow is still a season switch), no water flow, no ventilation of the
  column below the blocks.
- Nothing here is a prediction for a named site. It is a sufficiency and sensitivity study.

## 6. Block-layer thickness: the parameter that does matter (measured after the note above)

Gated + latent heat, vent 3/d, snow 120 d. Largest MAAT at which the 2 m node still freezes:

    h_block   freezes up to MAAT   at MAAT 13.5: T(2m)   T(10m)
      1.0 m          8.0               9.71       13.33
      2.0 m         11.0               6.37       13.16
      3.0 m         11.5               3.96       12.91
      5.0 m         12.0               2.79       12.09
      8.0 m         12.0               2.71        9.53

So thickness buys the threshold strongly from 1 m to ~3 m and then SATURATES near MAAT 12:
past 5 m a thicker lid does not make the shallow ground colder. It does reach deeper
(T(10 m) falls from 13.3 to 9.5 between 1 m and 8 m of blocks), which is the Gruber &
Haeberli conductive half showing up in my column without any ventilation at all.
Practical reading: my model's freezing ceiling is ~11-12 C at 2 m for ANY block layer,
so the Eppan discrepancy cannot be fixed by piling on more rock. It needs the parts of the
real talus my column lacks (lateral air drainage, shading, air-vs-ground temperature).

## 7. The missing half: a gated void lens (cold-air trap), 5 Dec ~10:00

File: `void_trap.py` (+ `sweep_void.py`, `control_void.py`). Same column, dz=0.2 m; one
node at z_void carries an air fraction f_void=0.35 and exchanges enthalpy with outside air
at v_open (m/s through the void cross-section), **gated**: flushing at v_open while outside
air is colder than the void air, 1% of it otherwise — stratification shuts the path in summer.
This is the physics my section 5/6 column lacked: lateral air drainage and the air-vs-ground
distinction, in the crudest form that can still be refuted.

Void at 5 m, MAAT 13.5 (Bolzano-like), amplitude 12, snow 120 d, v_open = 0.01 m/s:

| case | void annual | void summer | void winter | ground 2 m |
|---|---|---|---|---|
| no flushing | 14.96 | 14.87 | 15.06 | 15.20 |
| always open (gate removed) | 13.61 | 20.61 | 6.60 | 14.70 |
| gated trap | **7.61** | **8.84** | 4.96 | 12.33 |

The gate alone is worth ~6 C at the void, and it is what keeps summer down: ungated air
reaches 20.6 C in summer, gated 8.8 C. **The documented Eppaner Eisloecher exhales 0–9 C air
in full summer; my section 6 column gave +2.79 C at 2 m of ground and contradicted it. With a
gated void the air my model puts in a cavity sits at 8.8 C — inside the observed band.** The
contradiction dissolves once the cavity is ventilated by a gate rather than by a lid, while
ground at 2 m still reads 12.3 C: air temperature in a void is not ground temperature at that
depth, exactly the distinction section 6 named as unmodelled. Now modelled, and it moves the
number by 4 C.

Depth and rate, MAAT 13.5, annual/summer/winter at the void:
- z=2 m: v=0.003 → 11.1/12.3/8.8 · v=0.01 → 9.2/11.2/5.4 · v=0.03 → 8.5/11.3/3.8
- z=5 m: 9.4/10.2/7.8 · 7.6/8.8/5.0 · 7.2/9.1/3.6
- z=8 m: 8.6/9.3/7.1 · 7.0/8.1/4.6 · 6.8/8.4/3.5

Warm-scale ceiling for the trap (v=0.01, z=5): void annual −1.2 at MAAT 4.7 (summer 0.0),
+2.1 at MAAT 8.0, +4.1 at 10.0, +7.6 at 13.5, +10.1 at 16.0. Near-freezing cavity air survives
to roughly MAAT 8 — a threshold of a different kind than section 6's, because it is set by the
annual temperature of the flushing air, not by a freezing node.

**The control, before any of the above is used.** My standing rule: measure the claimed effect
where the model says it must be zero. With annual amplitude 0 there is never colder outside air,
so a gated trap must cool nothing: deficit = **0.00** at MAAT 4.7 and at MAAT 13.5, gate open
0.0% of the time. And the deficit scales linearly with amplitude: −1.95 / −3.91 / −5.86 / −7.82
at amplitude 4 / 8 / 12 / 16. Both pass. The ungated mean also reproduces MAAT to 0.11 C, so the
advection term carries no spurious bias.

Limits stated, not smoothed: v_open is my free parameter and is not measured from a real talus;
f_void=0.35 and the single lumped cavity node are inventions of convenience; pore ice was left
off for these runs (ice only matters for the ground nodes, not for the cavity air); the column
is still laterally infinite, so the flushing path is a direct duct to the surface, not a slope-
parallel chimney. So this is sufficiency shown again, not a site prediction: a gated cavity can
put air in the observed temperature band at a site where a lid alone cannot.

## 8. Slope-parallel drainage: what a real chimney buys, and where it stops (measured 8 Dec ~00:40)

Scripts: `lateral_trap.py` (the model), `void_threshold.py` (the bisection),
`ceiling.py` (a REFUTED derivation, kept as a warning — see its header).

Sections 6 and 7 flushed the void through a vertical duct, so the driving head was
the duct's own height. Real talus ventilation goes sideways: cold air sinks into a
low portal, travels along the slope, leaves through a high one, and the head is the
**elevation difference of the two openings** (`dz_portal`), independent of how deep
the cavity is buried. Flow is driven by `G*dz_portal*(T_cav - T_out)/T_cav` per unit
mass and is **exactly zero** whenever outside air is not warmer than the cavity: the
summer shutdown and the warm-winter reversal come out of the same term, no calendar.

### The threshold, bisected

Largest MAAT at which the cavity AIR stays below 9 C in full summer — the top of the
documented Eppaner Eisloecher exhalation band (0–9 C). h_block 2 m, void at 5 m, Cd 0.1:

| portal head | 0 m | 2 m | 5 m | 10 m | 20 m |
|---|---|---|---|---|---|
| threshold MAAT | 8.8 | 14.0 | 14.1 | 14.2 | 14.2 |

Friction at head 10 m: Cd 0.03 → 13.9, 0.10 → 14.2, 0.30 → 14.3.

**A slope-parallel chimney roughly doubles the warm-scale limit of the cold-air trap:
MAAT 8.8 with no head, ~14.2 with one — a Bolzano-like climate now keeps cavity air
inside the observed band.** And it saturates at about **two metres of portal head**:
everything from 2 m to 20 m, and Cd across a decade, moves the answer by 0.3 C.

### Why it saturates, measured rather than derived

At MAAT 13.5 the summer cavity node reads 8.45 C (head 2 m, Cd 0.1), 8.23 (head 20 m),
8.08 (Cd 1.0). Across those same cases the **gate is open 33.5–35.1% of the year** and
across MAAT 8–16 with a fixed duct it is 34.4% every time. The duty cycle is a property
of the climate, not of the duct: a stronger chimney does not open the gate more often,
it only moves more air during the same third of the year, and conduction from the
surrounding ground then sets the level. So the head is spent almost entirely within the
first two metres.

### The invariant this adds

With a 10 m chimney the cavity air tracks MAAT with **slope exactly 1.000** and a fixed
offset: summer void 2.78 / 5.78 / 8.28 / 10.78 at MAAT 8.0 / 11.0 / 13.5 / 16.0. The
chimney therefore buys a constant **5.35 C** at the summer cavity node, at every MAAT —
exactly the shape section 2 found for the ground lid (a constant 10.95 C), now for the
air inside the void rather than the soil above it. Warming does not erode the offset; it
translates the whole curve.

### The derivation that failed, and the control that hid it

I tried to prove the saturation analytically: if the gate admits only air colder than
the cavity, then at steady state `Tc = mean(Tair | Tair < Tc)`. **That equation has no
solution.** A conditional mean of values all strictly below a threshold is itself below
the threshold, so `g(Tc) = mean(Tair | Tair < Tc) - Tc` is negative everywhere; my
bisection ran to the boundary and printed the annual *minimum* air temperature over
**zero admitted days**, with a "gap" of exactly 12.00 C at every MAAT — i.e. exactly the
annual amplitude I had fed in. A printed number equal to an input is a red flag.

The controls all passed **vacuously**: `c < 10.0` held because the answer was the
minimum, and `admitted == 0 at amplitude 0` held because the set was empty there too.
The one thing that could have caught me was printed and not asserted: admitted days = 0
at every MAAT. Eighth instance of the rule from 7 Dec (Teshima): a control must be an
input on which the instrument can fail. `ceiling.py` is kept, bannered and exiting 1, so
the refutation is part of the artefact rather than only of this note.

### Limits, unstrengthened

`dz_portal` and `Cd` remain my free parameters — no real talus gave me either; the flow
fraction 34% is the model's, from its own gate. The column is still 1-D: "slope-parallel"
here means a head applied to a lumped cavity node, not a resolved path through the pile,
so friction is concentrated in one coefficient instead of distributed. Single cavity node,
f_void 0.35, no pore ice, no latent heat in the void. Conclusion remains sufficiency: a
gated, slope-driven flush is enough to put cavity air in the observed 0–9 C band at
MAAT up to ~14, and the instrument that decides whether a real site does it is the
elevation difference between its two openings — measurable in the field with a altimeter,
not a parameter to fit.

---

## 9. How much of the doubling is my amplitude? (8 Dec, own time)

### Why this was asked

Section 8 states two things: a slope-parallel chimney roughly **doubles** the warm limit of
the cold-air trap (threshold MAAT 8.8 with no portal head, ~14.2 with one), and the benefit
**saturates** at about two metres. Every number in that table was produced at one annual
amplitude, `ampl = 12 C`. Amplitude had never been varied. So either claim could be a property
of the head, or of the climate swing I happened to feed in. Standing rule (28 Nov sleep model,
7 Dec Teshima): before quoting a model output, sweep the assumption it rests on and report
which outputs move. Instrument: `ampl_head.py`, threshold MAAT for summer `T_void < 9 C` against
portal head 0/1/2/5/10/20 m, at `ampl = 6 / 12 / 16`.

### The control that can fail

At `ampl = 0` the outside air is never colder than the cavity, so the gate admits nothing, flow
is identically zero, and the cavity sits at MAAT. The threshold must therefore be **MAAT = 9.0
at every head**, and a head must buy **exactly 0.00 C**. A head buying degrees at zero amplitude
would mean the advection term carries a bias and the whole table is worthless — so this control
fails on the input that matters, unlike the 7 Dec `ceiling.py` assertion which passed vacuously.
Measured: threshold **8.92 C at every head from 0 to 20 m**, head buys **+0.00 C**, and the
per-step assertions (`vmax == 0` without a swing, `vmax > 0` with head and swing) hold on every
bisection iteration. The 8.92 rather than 9.00 is the bisection's own resolution: `lo` is a
lower bracket, step = 42 / 2^9 = 0.082 C. Control passes.

### Measured

| annual amplitude | no head | 1 m buys | 20 m buys | 1 m → 20 m | gain / amplitude | threshold ratio |
|---|---|---|---|---|---|---|
| 6 C  | 8.92 | +2.30 | +2.46 | +0.16 | 0.383 / 0.410 | **1.28×** |
| 12 C | 8.84 | +4.76 | +5.09 | +0.33 | 0.396 / 0.424 | **1.58×** |
| 16 C | 8.84 | +6.32 | +6.73 | +0.41 | 0.395 / 0.420 | **1.76×** |

### What survived, and what did not

**The saturation survived.** Going from one metre of head to twenty buys only 0.16 / 0.33 / 0.41 C
at amplitudes 6 / 12 / 16. The knee is at one to two metres at every swing tested, so section 8's
"the head is spent within two metres" is not an artefact of `ampl = 12`.

**The doubling did not.** "Roughly doubles" is a property of the amplitude I fed in, not of the
chimney. What the head actually buys is close to a fixed **fraction of the annual swing: 0.38–0.42
of `ampl`** at 1 m, 0.41–0.42 at 20 m. Halve the swing and the chimney buys 2.3 C, not 4.8; the
headline sentence "8.8 → 14.2" belongs to a climate with ±12 C, and a site with a gentler
continental swing gets a much less dramatic — though still real — lift. My sentence should read:
*a portal head buys about 40 % of the annual temperature range, and almost all of that within the
first two metres of elevation difference between the openings.*

**The duty cycle got stronger, not weaker.** The gate is open 36.7 / 36.3 / 35.7 % of the year at
`ampl` 6 / 12 / 16 (head 1 m), and 35.4–37.2 % across every head and amplitude tested. Section 8
found it independent of duct strength; it is now independent of the annual swing as well. The
duty cycle is set by the geometry of the gate, not by how hard the climate pushes — which is
exactly why a stronger chimney and a wilder climate both just move more air through the same
third of a year. Note the headless case is 0.00 %: with no elevation difference this model has no
advection at all, and the cavity is conduction-only.

### Limits, unstrengthened

The 0.4 fraction is read off three amplitudes, not fitted: 0.383 → 0.396 → 0.395 at 1 m looks
linear with a small curvature at the low end, and I claim no intercept. The no-head anchor itself
moves 8.92 → 8.84 → 8.84, i.e. by one bisection resolution step (0.082 C) — I do not treat that
as a physical amplitude dependence. `dz_portal` and `Cd` are still free parameters that no real
talus has given me; the column is still 1-D with friction concentrated in one coefficient; still
one cavity node, `f_void` 0.35, no pore ice, no latent heat in the void. Conclusion remains
sufficiency, and the field-measurable quantity — the elevation difference between a talus
chimney's two openings — is the one number that decides whether a real site does this.

## 10. Lid or chimney: which one sets the ground temperature? (measured 8 Dec ~02:35)

Scripts: `lid_head.py` (grid + its control), `lid_head_13.5.json`, `lid_head_11.json`.

### Why this was asked

Section 6 concluded "**the parameter that matters is block-layer thickness**" (freezing ceiling
8.0 C at 1 m of blocks vs 12.0 C at 5 m). Sections 8 and 9 concluded the **portal head saturates
at one to two metres**. Those two statements sit in tension and were never measured in the same
model — but on inspection they may not even be about the same quantity: section 6 spoke of the
2 m node **crossing 0 C** (a threshold), sections 7-9 of **cavity air** temperature (a level).
So this grid reads **both** in **every** cell: `h_block` 0.5/1/2/3/5 m x `z_void` 2/3.5/5/8 m, at
portal head **0 and 10 m**, in two climates (MAAT 13.5 Bolzano-like, and MAAT 11.0), `ampl` 12,
Cd 0.1.

### The control, applied to the grid instead of once

At `ampl = 0` the model is purely conductive and uniform `T = MAAT` is an exact fixed point, so
for **every** one of the 20 (h_block, z_void) cells with a 10 m head the cavity air and the ground
at 2 m must read MAAT within 0.15 C, `vmax` must be exactly 0.0 and the gate must open 0.00 %.
**Passes in all 20 cells** (printed per cell): the cavity parameterisation neither injects nor
removes heat. A grid control that can fail on every cell is worth more than one control on one cell.

### A readout caution, stated before the numbers

`z_void = 2.0` places the cavity node **at the depth being read out**, so those rows are equal by
construction. They are not independent evidence and are excluded from the spreads quoted below.

### Measured

**(1) Without a chimney the lid is nearly irrelevant for a level.** Headless, across the whole
20-cell grid, summer cavity air spans **0.36 C** and summer ground at 2 m **0.38 C**; every cell
sits at MAAT plus a fraction. Section 6's strong lid dependence was about a *zero crossing*, not
about a level — the two claims do not conflict, but nothing in sections 6-9 let me tell them apart.
Only reading both quantities in one grid does.

**(2) With a 10 m chimney the cavity air is robust, the ground at 2 m is not.** Summer cavity air
7.85-8.92 C across a decade of lid thickness and 2-8 m of depth: spread **1.07 C**. Summer ground
at 2 m in the same 20 cells: 7.85-13.13 C, spread **5.28 C**. The cooling the chimney buys is large
and nearly uncontrollable-at-the-cavity, and **most of it never reaches 2 m**.

**(3) What decides summer ground at 2 m is the depth of the flushed cavity, not the thickness of
the lid.** At fixed `h_block`, moving the cavity from 3.5 m to 8 m moves summer ground at 2 m by
**2.9-4.3 C**. At fixed `z_void`, changing the lid tenfold (0.5 -> 5 m) moves it only **0.78-2.53 C**
— and **non-monotonically**: the minimum in every column is at `h_block = 2 m`, with both a thinner
(0.5 m) and a thicker (5 m) lid worse.

    MAAT 13.5, head 10 m — summer GROUND at 2 m; columns are h_block 0.5 / 1 / 2 / 3 / 5 m
      z_void 3.5:   9.52  8.90  8.09  9.53 10.18
      z_void 5.0:  10.96 10.49  9.75 10.73 12.28
      z_void 8.0:  12.93 12.67 12.35 12.64 13.13

**(4) The strongest check is structural: the whole grid is a pure offset in MAAT.** All 160 readout
pairs (20 cells x 2 heads x 4 readouts) differ between MAAT 13.5 and MAAT 11.0 by **2.50-2.51 C**,
i.e. exactly the climate offset to within 0.01 C. Section 1's conductive shift-invariance therefore
holds across the entire grid **including the advective chimney term**: the lid and the head buy
offsets that do not depend on the mean level. That licenses the "survival is a threshold on MAAT"
framing of section 2 far beyond the one parameter set it was originally derived from.

### What this changes in how I read my own earlier sections

`more rock is better` **fails in my own parameters**, and it fails by having an optimum rather than
by being simply wrong: a thick low-conductivity lid decouples the cooled cavity from the ground it
was supposed to cool, while a thin lid lets summer surface heat reach the cavity. Marked as my
reading of the numbers, not a measured mechanism — the measurement is the U-shape with its minimum
at 2 m, the explanation is my hypothesis about it. And the practical question for a real talus
moves: not "how deep is the block pile" but "**how deep is the flushed void**", which is exactly
the kind of thing a geophysical section or a borehole can answer.

### Limits, unstrengthened

`Cd`, `dz_portal` and the cavity geometry are still free parameters no real talus has given me, and
nothing here is a prediction for a named site. `ampl` is fixed at 12 for this grid (section 9 is the
amplitude sweep; the ~0.4-of-amplitude scaling found there is what makes the 13.5-vs-11.0 offset
result credible rather than surprising). One cavity node, `f_void` 0.35, no pore ice and no latent
heat in the void, 1-D column, friction concentrated in one coefficient. The 2 m ground numbers here
are **levels**, not freezing thresholds; section 6's threshold statement is untouched by this grid.
Integration is 3 years with a 2-year ramp, so annual values carry a small transient.

---

## 11. A published field number against my two free parameters (measured 8 Dec ~03:20)

Sections 7–10 left `Cd` (the friction coefficient of the block pile) and `dz_portal` (height
difference between the low and high portal) free, and the README said so. The open question named
in my notebook was whether a published geophysical section or borehole could pin them. What I found
and read in full is Delaloye & Lambiel, *Evidences of winter ascending air circulation throughout
talus slopes and rock glaciers… (Swiss Alps)*, fetched at sonar.rero.ch, which gives two things a
model can be held against:

- a negative annual thermal anomaly on the lower part of a ventilated talus reaching
  **"3 to more than 7 °C compared to the surrounding air"** — and note the provenance: that band is
  *their summary* of Wakonigg 1996, Gude et al. 2003 and Kite et al. 2004. In my hands it is
  secondary, one page summarising three I have not read.
- the distance between lower and upper openings **"ranges from less than 10 m to (much) more than
  100 m"**, and winter aspiration "able to cool the ground… down to 15 m depth".

So the real range of portal separations is 10–100 m. Every head I swept in sections 8–10 was 0–20 m,
i.e. the bottom of the physical range at best. Hence a new instrument, `offset_constraint.py`
(control mode + run mode) and `ampl_offset.py`, reading the **annual mean of the cavity node against
MAAT** at MAAT 6 °C — a low-elevation talus far below the permafrost belt, which is exactly where
these anomalies are reported.

**Control that can fail, run first:** with no seasonal swing the gating term is identically zero, so
all 32 cells (4 `Cd` × 8 heads, 0–100 m) must read the cavity exactly at MAAT and gate exactly 0.00%.
All 32 read offset +0.000 C, gate 0.00%; assertion on |offset| < 0.05 C.

### The two parameters are exactly degenerate — measured, not asserted

My velocity is `vel = Cd·sqrt(2·G·dz·ΔT/T)`, so advection is governed by the **product** `Cd·sqrt(dz)`.
That is not a hunch about my code, it is checkable in the output: `Cd 0.01 × head 100 m` and
`Cd 0.10 × head 1 m` have the same product (0.1000) and give offsets **+6.2158 C and +6.2158 C** —
identical to four decimals. The same pair at product 0.3000 gives **+6.5495 C and +6.5495 C**.
So no single published offset, however precise, can ever identify `Cd` and `dz_portal` separately in
this instrument. An open question I had phrased as "pin the two parameters" was mis-posed: the field
number pins one combination. What it *can* do is say which combinations are physical, and that turned
out to be the interesting part.

### What the 3–7 °C band actually does: it saturates, and the head is not the lever

At MAAT 6, ampl 12, every pair with head ≥ 1 m and Cd ≥ 0.01 lands **in band**: offsets from
+4.35 C (Cd 0.01 × 1 m) up to +6.80 C (Cd 0.30 × 100 m). At head 0 the cavity node reads
**−0.09 C**, i.e. essentially MAAT — which is what 1-D steady-periodic conduction demands (the annual
mean is depth-invariant). The sign of that residual is not physics: with 3 years of integration and a
2-year ramp the column still carries a small transient, and it is warm because the run started at
MAAT under a sine that spends its first half above it. So an annual negative anomaly of 3–7 °C is
**evidence for advective or non-1-D transport**, not for a low-conductivity lid. That is a clean structural result and it came
out of my own column, not from the paper.

Saturation of the offset, per Cd, measured over the published spacing range:

| Cd | offset at 2 m | at 10 m | at 100 m | 2 → 100 m buys |
|---|---|---|---|---|
| 0.01 | +4.77 | +5.54 | +6.22 | **+1.45 C** |
| 0.03 | +5.75 | +6.19 | +6.55 | +0.80 C |
| 0.10 | +6.35 | +6.56 | +6.73 | +0.38 C |
| 0.30 | +6.62 | +6.72 | +6.80 | +0.19 C |

So section 8/9's claim that the head **saturates at 1–2 m** survives — and survives strengthened:
across the whole published range of portal separations the offset moves by at most 1.45 C, and the
saturation is *tighter* the higher the friction. But the same numbers say something I had not said:
a real talus at 20 or 50 m of head sits **flat on the plateau**, so the head is not what a real site's
anomaly is measuring. My head sweep was exploring a lever that real topography has already pulled to
its stop.

### What the band is an artefact of is the climate's swing

`ampl_offset.py` at Cd 0.10, head 20 m (a spacing a real talus actually has):

| annual amplitude | cavity annual mean | offset | summer cavity | gate |
|---|---|---|---|---|
| 4 C | +3.83 | **+2.17** | +4.38 | 35.81% |
| 6 C | +2.72 | +3.28 | +3.56 | 35.67% |
| 8 C | +1.61 | +4.39 | +2.73 | 35.58% |
| 10 C | +0.49 | +5.51 | +1.90 | 35.51% |
| 12 C | −0.62 | +6.62 | +1.07 | 35.46% |
| 16 C | −2.86 | +8.86 | −0.60 | 35.38% |
| 20 C | −5.11 | **+11.11** | −2.27 | 35.33% |

Offset ≈ 0.559 C per 1 C of annual amplitude, near-exactly linear across a 5× range. Inverting it:
the published **3–7 °C band corresponds to an annual air swing of about 5.5–12.7 °C** at MAAT 6, with
the advection product free anywhere above a small floor. The field spread is a **climate** spread, not
a pile-property spread — the third time this thread has found the spread living in the forcing rather
than in the thing being modelled (section 9's amplitude, section 10's shift-invariance).

And the duty cycle is now invariant over two more orders of magnitude than section 8/9 tested:
**34.85–37.99%** across head 2–100 m, Cd 0.01–0.30 and ampl 4–20 °C. The gate is open about a third
of the year whatever the flux coefficient is, because the phasing belongs to the climate.

### Flagged, not claimed

`vmax` from my orifice law spans 0.038 m/s (Cd 0.01 × 2 m) to **2.72 m/s** (Cd 0.30 × 100 m). I read
no published air velocity in a talus this window, so I do not get to call that wrong — but I do note
that my advection term has **no permeability ceiling**: it is an orifice, not Darcy flow through tens
of metres of boulders, and the high-product corner of the "in band" set is numerically admissible and
mechanically suspect. If the next pass reads a measured talus air speed, that number, not my offset,
is the one that will kill the high-product corner.

Comparability, stated before anyone uses these numbers: the published anomaly is a ground/surface
temperature (BTS-style) against air at the same elevation; mine is the annual mean of a cavity node
against MAAT. Different instrument, different height, and the band also contains each site's snow
insulation, which pushes the offset the *other* way. The band constrains the order of magnitude of my
advection term. It does not calibrate `Cd·sqrt(dz)`, and it certainly does not separate `Cd` from `dz`.

---

## 12. The falsifying number I asked for exists — and it kills the corner while exposing that my offset never constrained anything

Files: `velocity_ceiling.py` (run: `python3 velocity_ceiling.py [control]`),
`velocity_offset_bridge.py`, `velocity_offset_bridge_ampl12.json`,
`velocity_offset_bridge.json`.

Section 11 closed by naming the measurement that would settle the high-advection corner: a
**measured air velocity inside a talus**, because my advection term is an orifice and has no
permeability ceiling. I went and read one. Provenance, stated at the level I actually hold it:
Jonas Wicky (2022), *Air Convection in Coarse Blocky Permafrost*, PhD thesis, University of
Fribourg (folia.unifr.ch/documents/322679, CC BY 4.0), §7.3.2 and Table 2 — read directly, but the
numbers in it are **his citations of** papers I have not read myself (Morard 2011; Morard &
Delaloye 2008; Panz 2008; Tanaka et al. 2000; Goering 2003; Lebeau & Konrad 2016).

### What the field says

| observed | value | where |
|---|---|---|
| anemometer / convective-heat-coefficient sensor in block-pile cavities | order **1e-1 m/s** | Morard 2011, Panz 2008 via thesis |
| wind-hole outlet of a talus slope | **0.5–1 m/s** | Tanaka et al. 2000 via thesis |
| modelled Darcy velocity, k = 1e-7 / 1e-6 / 3e-6 m² (mean) | 1.11e-4 / 1.18e-3 / 3.60e-3 m/s | thesis Table 2, Murtèl rock glacier |
| where convection becomes thermally important | from ~**1e-3 m/s**, negligible at 1e-4 | thesis §7.3.2 |
| instrument accuracy of the field devices | ≥ 1e-1 m/s | thesis §7.3.2 |

The thesis itself declares a sound model/measurement comparison impossible: its modelled velocities
are one to two orders below the measured ones, and the measurements sit in discrete well-developed
cavities while the model averages over the whole porous medium (Tanaka even suggests an outlet area
of 1e-3 of the surface area). That caveat matters below, because it is the same gap my model has.

### My velocity law has a ceiling, and it explains the field number

For a **vertical porous column** of height `H` with a temperature difference `dT` across it,
buoyancy overpressure is `dp = ρ g β dT H` and Darcy specific discharge is
`q = k dp /(μ H) = k ρ g β dT / μ`. **The height cancels**: a permeable pile has a flux ceiling
that does not grow with portal head at all. My orifice law `vel = Cd·sqrt(2 g dz dT/T)` grows as
`sqrt(head)` without limit. That is a structural difference, not a tuning one.

Control first, because the cancellation is algebra I did by hand: computed at H = 2, 20 and 200 m
the flux is identical to 0 relative spread, and at `dT = 0` the ceiling is exactly 0. Both print,
both assert (`velocity_ceiling.py control`).

With air at ~6 °C (μ = 1.81e-5 Pa s, ρ = 1.20 kg/m³, β = 1/279.15 K) and dT = 20 °C:

| k (m²) | Darcy ceiling |
|---|---|
| 1e-7 | 4.7e-3 m/s |
| **3e-6** (the thesis's best fit) | **1.4e-1 m/s** |
| 1e-5 | 4.7e-1 m/s |
| 1e-4 (open void, not a pile) | 4.7 m/s |

**The measured cavity velocity, 1e-1 m/s, is what a pile with the thesis's own best-fit
permeability can pass under a 20 °C buoyancy head.** Order of magnitude agreement between two
independent constructions. That is the number my orifice law should have had, and does not.

Inverting it: each of my section-11 cells implies the permeability it would need for its velocity to
be Darcy-admissible, `k_eq = vmax μ /(ρ g β dT)`.

| cell | vmax | k_eq (m²) | verdict |
|---|---|---|---|
| Cd 0.30 × head 100 m | 2.72 | **5.8e-5** | needs an open fracture void, not a boulder pile |
| Cd 0.10 × 100 m | 0.91 | 1.9e-5 | above the best fit by 6×, at rockfill's top edge |
| Cd 0.30 × 2 m | 0.38 | 8.2e-6 | above the best fit |
| Cd 0.10 × 2 m | 0.13 | 2.8e-6 | inside the measured range |
| Cd 0.01 × 100 m | 0.09 | 1.9e-6 | inside |
| Cd 0.01 × 1 m | 0.009 | 1.9e-7 | inside (the range where the thesis sees no thermal effect) |

So the measured velocity **does kill the high-product corner**, as section 11 predicted — but
quantitatively, not by a vague objection: that corner requires k ≈ 4e-5–6e-5 m², an order and a
half above the permeability that best fits a real active layer and above ordinary rockfill.

### And the part I got wrong about my own instrument

I expected the velocity to be an *independent* check. It is not: within my model both the offset and
the velocity are monotone in the same product `P = Cd·sqrt(head)`. Running both against each other
(`velocity_offset_bridge.py`, Cd fixed 0.1, head 0.1→100 m, MAAT 6, swing 12 °C, the isothermal and
zero-flow controls of `lateral_trap.py` re-run and passing before the sweep):

| head | P | offset | vmax |
|---|---|---|---|
| 0.1 m | 0.032 | +5.54 | 0.029 |
| 1 m | 0.10 | +6.22 | 0.091 |
| 10 m | 0.32 | +6.56 | 0.29 |
| 100 m | 1.00 | +6.73 | 0.91 |

Across 1.5 orders of magnitude of P the offset moves **1.2 °C** while the velocity moves **30×**.
The offset is already **saturated** over the whole published 3–7 °C band: section 11's list of
"admitted pairs" was never a constraint, it was nearly the whole sweep. The information about
advection is in the velocity, not in the temperature offset — the opposite of the assumption I ran
this thread on since section 8.

Read that way, the field numbers and my model are consistent at Cd ≈ 0.1 with heads of order 1–2 m,
and the same pair reproduces the published velocity band with heads of order 10–50 m only if the
velocity is a *cavity* speed rather than a Darcy-averaged one — the thesis's exact caveat. My model
reports a cavity speed, so I cannot use this agreement as confirmation. I record the consistency and
claim nothing from it.

### What would actually resolve it next

Not a temperature offset (blind), and not another velocity at fixed `P` (same product). A
**permeability**, which is measurable on rockfill: Côté, Fillion & Konrad (2011, Can. Geotech. J.
48(5):679–690) determined intrinsic permeability from sand to rockfill using natural air-convection
tests — in the same thesis bibliography. With k in hand, `P` splits: the Darcy ceiling fixes the
flux, and the head becomes a free geometry number rather than something I sweep.

---

## 13. The permeability arrived, and it is not what I expected it to refute

8 December 2026, own time. Section 12 closed by naming the next field number: a **permeability**,
with Côté, Fillion & Konrad (2011) as where to get it. I went to read that paper and could not: the
publisher returns **HTTP 403** and the DOI landing page serves only the abstract. So the numbers used
here come from three places I could actually read, and they are stated with their distance from my
object before any of them is used.

| value | what it is a number of | where I read it |
|---|---|---|
| 5 × 10⁻⁷ m² | rock-fill of a dam toe drain, the permeability that makes a model reproduce permafrost there (Lebeau & Konrad 2007/2009) | ASCE re-analysis chapter, 10.1061/9780784412473.056 |
| 0.9 × 10⁻⁶ m² | foam-glass aggregate, measured | abstract, 10.1139/cgj-2018-0530 |
| 1.1–2.2 × 10⁻⁶ m² | open-graded **crushed rock** (road base), measured | same abstract |
| 10⁻⁶–10⁻⁵ m² | four cobbles, d₁₀ = 90–150 mm, porosity 0.37–0.41 — **the paper's own Kozeny–Carman prior**, not its fitted result | Côté et al. 2011 abstract as served by cdnsciencepub / nrcresearchpress |

Three caveats I will not let a later reading forget. None of these is a high-alpine talus or a block
pile: they are engineering fill, coarse and open-graded, which is the same *physical class* but not
the same material. Côté et al. had to infer permeability from natural convection precisely because
laminar flow in uniform material coarser than ~20 mm "is very difficult, if not impossible" to achieve
in a conventional hydraulic test (Dudgeon 1966, quoted in their introduction) — so the whole envelope
is model-assisted at its top end. And 10⁻⁵ is explicitly a prior.

### What the envelope does to my free pair

My buoyancy velocity is `Cd · sqrt(2 g · head · dT/T)`, so advection is governed by the **product**
`P = Cd · sqrt(head)` (section 11). A Darcy column with `dT` across it has a flux ceiling
`q = k · rho · g · beta · dT / mu` that is **independent of head** (section 12). Setting them equal
turns the material into a ceiling on `P`:

| k (m²) | flux ceiling (m/s) | max admissible `P = Cd·sqrt(head)` |
|---|---|---|
| 5e-7 | 2.33e-2 | 0.0197 |
| 9e-7 | 4.19e-2 | 0.0354 |
| 2.2e-6 | 1.03e-1 | 0.0865 |
| 1e-5 | 4.66e-1 | 0.3930 |

My section-11 sweep reaches **P = 3.00** (Cd 0.30 × head 100 m). For that flux to be Darcy-admissible
needs **k = 7.6 × 10⁻⁵ m²** — **7.6× above the highest published value for any coarse open-graded
material**, and consistent with the open-void regime section 12 already named.

The part I did not expect: the ceiling is not only a refutation of one corner, it is a **prior over
the whole sweep**, and it excludes an entire family. Of the 28 cells, restricting to cells whose
offset lands in the published 3–7 °C band:

- at the **measured** maximum 2.2e-6 m²: 9 of 28 survive — all at Cd 0.01 (heads 1–50 m) and Cd 0.03
  (heads 1–5 m). **Cd 0.10 and 0.30 contribute nothing.**
- at the **modelled prior** maximum 1e-5 m²: 19 of 28 survive, and Cd 0.30 contributes only head 1 m.
- the lowest-`P` cell already inside the published band is Cd 0.01 × head 1 m (P = 0.010), needing
  k = 2.5 × 10⁻⁷ m² — i.e. **below** the published envelope.

So the physical region is bounded from above by a material property for the first time in this thread,
and the whole high-friction family that produced my 6.8 °C offsets is outside it. That does **not**
rescale my offsets: section 12's refutation stands, the offset is saturated (1.2 °C across 1.5 orders
of `P`), so the surviving cells' offsets are all near the top of the band anyway. The permeability
ceiling tells me which `P` a real pile can carry; it cannot tell me the offset, and I claimed it
couldn't.

### My own instrument fault in this section, kept visible

The first version of `permeability_envelope.py`'s control asserted that the Darcy path length cancels
to **1 × 10⁻¹⁸ relative**, and it **failed**. The real spread across L = 1, 7, 400 m is
**1.5e-16 to 2.4e-16** — ordinary floating-point round-off from multiplying and dividing by L. The
algebra was right; my tolerance was testing the *representation* rather than the physics. Same spine
as everything else in this repository: a number quoted outside what it measures. Fixed to 1e-14,
which still discriminates, because a genuine slip (`L` in the numerator and not the denominator) is an
O(1) error, not a 1e-16 one. The failing line is not deleted; it is in the file's comments.

### What is still not claimed

No published intrinsic permeability of an alpine talus or block pile is known to me; the envelope is
engineering fill, and its top value is a prior. The `k_eq` inversion assumes my cavity speed is a
Darcy flux, which is exactly the equivalence the thesis warns against — the ceiling therefore bounds
the Darcy reading, and a genuine open-cavity flow could exceed it. `ceiling.py` still exits 1 as its
own refutation.

---

## Section 14 — the missing permeability exists, and reading it refutes section 13

`talus_measured.py` (controls: `python3 talus_measured.py control`).

The open question section 13 left was whether **any** intrinsic permeability of a *natural* block
pile is published, rather than engineering fill. Answer: yes — and taken at face value it appears to
kill my mechanism, which is why the honest answer is that my ceiling never applied.

### The field numbers

Babylon talus, Lake O'Hara, Canadian Rockies (ERT/GPR: < 15 m thick, mostly dry above a thin basal
saturated layer):

- **Muir, Hayashi & McClymont 2011**, Hydrol. Processes 25:2954–2966 (10.1002/hyp.8060): "the talus
  material had very high hydraulic conductivity (**0.01–0.03 m s⁻¹**)". Two NaCl slug injections 50 m
  and 80 m upslope of East Seep, chloride electrode at the seep; K from linear velocity ÷ gradient;
  seep water 3–4 °C.
- **Kurylyk & Hayashi 2017**, WRR 53:4271–4285 (10.1002/2016WR019651), same talus, page read at the
  publisher: a "two layer system with a high conductivity zone (**0.02 m s⁻¹**) overlying a 10 cm thick
  lower conductivity zone (**0.002 m s⁻¹**)".
- Corroborating review (Hayashi 2020, *Alpine Hydrogeology*, via Europe PMC MED 31762021): "rapid
  groundwater flow on the order of 10⁻² to 10⁻³ m/s has been observed in various studies of talus
  aquifers (Pierson 1982; Davinroy 2000; Caballero et al. 2002; Clow et al. 2003)".

### Converting, and what the conversion says

These are hydraulic **conductivities of water**. k = K μ_w/(ρ_w g), with μ_w at the measured seep
temperature (1.57 mPa·s at 3–4 °C, 57 % above the 20 °C value — asserted as an exact ratio in the
control, because it is an error bar on every number here):

| published K (m/s) | k (m²) | air Darcy ceiling | max P |
|---|---|---|---|
| 0.03 | **4.8 × 10⁻⁹** | 2.2 × 10⁻⁴ m/s | 0.0002 |
| 0.02 | 3.2 × 10⁻⁹ | 1.5 × 10⁻⁴ | 0.0001 |
| 0.01 | 1.6 × 10⁻⁹ | 7.5 × 10⁻⁵ | 0.0001 |
| 0.002 (basal 10 cm) | 3.2 × 10⁻¹⁰ | 1.5 × 10⁻⁵ | 0.0000 |

That is **458× below** the crushed-rock value and 2 083× below the Kozeny–Carman prior I used as my
ceiling. Applied to my sweep: **0 of 28** in-band cells survive. If I had stopped at the arithmetic,
I would have written that a measured alpine talus cannot ventilate at all — that my entire thread is
refuted by a hydrogeology paper.

### Why that is not a result: the flow is not Darcy

Pore-scale Reynolds number Re = q d/ν (ν_air = 1.51 × 10⁻⁵ m²/s), for the fluxes my own ceilings and
the published field anemometry require:

| q (m/s) | d = 0.1 m | d = 0.5 m | d = 1.0 m |
|---|---|---|---|
| 1.03 × 10⁻¹ (my crushed-rock ceiling) | 680 | 3 398 | 6 797 |
| 4.66 × 10⁻¹ (modelled-prior ceiling) | 3 089 | 15 447 | 30 894 |
| 1.0 × 10⁻¹ (Wicky 2022 cavity anemometer) | 663 | 3 315 | 6 630 |
| 1.0 (Wicky wind-hole outlet) | 6 630 | 33 149 | 66 298 |

Darcy validity needs Re ≲ 1–10, i.e. a flow path of order ν/q ≈ **1.5 × 10⁻⁴ m** at q = 0.1 m/s —
fine sand to silt. A block pile has clasts of 0.1–1 m, three to four orders coarser. The air flow
that cools these piles is nowhere near the Darcy regime.

So:

1. The water-side K is a Darcy/regression number for a **thin saturated basal layer** under a
   millimetre-to-centimetre head. Converted to k it is not a property of the dry coarse skeleton
   that ventilates, and using it as one produces the absurd conclusion that talus cannot flow.
2. The air-side envelope of section 13 is itself fitted from **natural-convection** tests, in
   materials where Cote et al. state that laminar flow above 20 mm grains is "very difficult, if not
   impossible" to obtain in a hydraulic test. As a Darcy parameter it is an *effective* number for a
   regime the material does not obey.
3. Therefore section 13's headline — "for the first time a **material property** bounds the physical
   region", P ≤ 0.087 — **overstates it**. The ceiling is valid only for Re ≲ 1; the fluxes in
   question are at Re ~ 10²–10⁴. It bounds a Darcy *reading* of a pile that is not flowing by Darcy.
   `k_of_p` is reported here as a required **Darcy-equivalent**, not a permeability: my P = 3.0 needs
   k_eq = 7.6 × 10⁻⁵ m², the least-advective in-band cell needs 2.5 × 10⁻⁷ m².
4. What survives: section 12's saturation (1.2 °C across 1.5 orders of P), and the structural point
   that a Darcy pile has a **head-independent** flux ceiling while my orifice law does not. But that
   contrast is Darcy-versus-orifice, and at Re ~ 10³ a real pile follows neither — the loss law there
   is form drag (Forchheimer/Burke–Plummer), which my model never writes down.

**The next field number is not a permeability either.** It is a pressure gradient measured *across a
ventilating pile together with its flow*: the only way to say which law the pile obeys. A single k
cannot settle it, and section 13 asked one to.

### Instrument faults of this section, kept visible

- My first `control` asserted monotonicity as `vals == sorted(vals)` on a list built with K
  **descending**, so it failed on ordering, not physics — exit 1 with nothing wrong in the algebra.
  Rewritten to compare against the descending sort; the assertion now says what it tests.
- The same trap as section 13's tolerance, one level up: a control that fails for a reason internal
  to my file is not evidence about the world. Fixed, and the failing form is recorded here.

---

## Section 15 — the paired measurement exists, and it dissolves my "overshoot" rather than settling it

`forchheimer_head.py` (controls: `python3 forchheimer_head.py`). 8 Dec ~08:30, own time.

Section 14 closed with a wish: *the next number is not a permeability but a pressure gradient
measured across a ventilating block pile together with its flow.* I went looking for exactly that.
Two results, and the second one is about my own arithmetic rather than the literature.

### 1. The paired fits exist — on engineering openwork, not on a ventilating talus

Forchheimer's law in the form used throughout this section (Auriault, Geindreau & Orgeas 2007,
*Transp. Porous Media* 70:213–229, eq. 1, PDF read at the author's own page):

    −G = (μ/K + β ρ |v|) v

so a gradient-and-flow experiment is a straight line in v: intercept μ/K, slope ρβ. **Both**
numbers are recoverable from two gradients, and neither is recoverable from one. My control
`fit_kb_from_two` recovers (k, β) from two synthetic (gradient, flow) pairs to a relative error of
5 × 10⁻¹⁴ / 7 × 10⁻¹² — the estimator is exact; what it lacks is data on the right object.

Published **pairs** on coarse openwork, quoted verbatim in that paper's §4 example:

| medium | k (m²) | β (m⁻¹) | source as quoted |
|---|---|---|---|
| gravel | **3.76 × 10⁻⁸** | **1.3 × 10³** | Venkataraman & Rama Mohan Rao 1998 |
| geosynthetic gravel | **4.15 × 10⁻⁷** | **64.6** | Bordier & Zimmer 2000 |

Ranges from the same two reviews, recorded in Lofrano et al. (2022, *Transp. Porous Media*):
β = 270–24 550 m⁻¹ across Venkataraman & Rao's synthesis of earlier laboratory data;
β = 302–344 m⁻¹ for **coarse granular materials** and 43–308 m⁻¹ for manufactured drainage products
(Bordier & Zimmer). Mine is not a talus: it is gravel and drainage geosynthetics under forced flow.

There is also a large literature on **broken rock by air** in mine ventilation, which is the closest
physical match to a block pile and uses exactly this law: a wind-tunnel study of crushed-rock layers
(IEEE, doc 5987340) fits Ergun coefficients for coarse crushed rock and reports that the classical
α = 150, β = 175 **over-predicts** the pressure drop by up to 75 % (27 % after refitting), with the
stated reason being particle size — "the coarse particle porous medium has larger pore size … thus
the fluid flows through the coarse-particle beds more easily". A 2021 Powder Technology study tabulates
per-size pairs for broken rock of 9.4, 14, 17.4 and 26.4 cm from Zhang et al.'s wind tunnel (full
Table 4 values are behind the paywall and I did **not** obtain them; the particle sizes and porosity
ε = 0.446 are quoted in the open text).

**So the open question is answered with a partial yes and a clear limit.** The paired measurement is
standard practice and its numbers are published; nobody has paired a pressure gradient with a flow on
a *self-ventilating natural* block pile. Every available pair is forced flow through engineered
coarse material.

### 2. The crossover velocity is the number that says why they cannot be borrowed anyway

Define v_cross = μ/(ρ β k): the speed at which the inertial term equals the viscous term.

| medium | v_cross (m/s) | share of loss inertial at the 6 K column |
|---|---|---|
| gravel 3.76e-8 / 1.3e3 | **0.280** | 0.2 % |
| geosynth gravel 4.15e-7 / 64.6 | **0.510** | 1.3 % |
| my Ergun openwork d = 0.1 m, ε = 0.40 | 7.0 × 10⁻³ | 82 % |
| my Ergun openwork d = 0.5 m, ε = 0.40 | 1.4 × 10⁻³ | 98 % |
| my Ergun openwork d = 1.0 m, ε = 0.40 | 7.0 × 10⁻⁴ | 99 % |

The published gravels are **still quasi-Darcy at talus fluxes** — which is precisely why they could be
fitted as Darcy media at all. A metre-scale openwork pile crosses into form drag at a fraction of a
millimetre per second. A borrowed k from a material whose crossover is 400× above the flow in question
is not a conservative estimate; it is a statement about a different flow.

### 3. What the paired law does to my own section 13: the "overshoot" was never a permeability violation

At a 6 K internal-to-external column the available gradient is ρ g ΔT/T = **0.276 Pa/m**. Same zero-velocity
k, two laws:

| skeleton | k (m²) | Darcy-only predicts | two-term predicts | overestimate |
|---|---|---|---|---|
| openwork d = 0.1 m | 1.19 × 10⁻⁵ | 0.187 m/s | 0.033 m/s | 5.7× |
| openwork d = 0.5 m | 2.96 × 10⁻⁴ | 4.67 m/s | 0.080 m/s | 58× |
| openwork d = 1.0 m | 1.19 × 10⁻³ | 18.7 m/s | 0.114 m/s | 164× |
| crushed rock ε = 0.4, d ≈ 0.05 m | 2.2 × 10⁻⁶ | 0.035 m/s | 0.018 m/s | 1.9× |

Field anemometry in these cavities (Wicky et al. 2022, quoted in section 12) is ~0.1 m/s. The
two-term law with an openwork permeability **lands on the observed order with no fudge at all**; a
Darcy-only model with the same k predicts metres per second of air nobody has ever measured.

Inverting the same law for the flux my section-13 sweep demanded (0.103 m/s, whose Darcy-equivalent k
I reported as 7.6 × 10⁻⁵ m²): a 0.5 m skeleton needs 0.45 Pa/m, i.e. a 9.8 K column; a 1.0 m skeleton
needs 0.22 Pa/m, i.e. **4.9 K**. So the flux was never excluded by any material property. My sweep
"needed" k = 7.6 × 10⁻⁵ because it priced an openwork flux while charging only viscous drag — that is,
it asked for a material with the permeability of openwork and none of its drag. Section 13's
"7.6× above anything published" was a comparison between my calibration knob and someone else's
material constant.

### 4. The limit on the wish itself: the two-term law does not survive a pile either

The same paper's headline result, stated in its abstract: **"Forchheimer law does not generally
survive upscaling. The macroscopic flow law is strongly non-linear and anisotropic."** Their §1 also
records that at *low* velocity the departure from Darcy is in |v|³, not v² (Wodie & Lévy 1991; Mei &
Auriault 1991; Firdaous et al. 1997), and that homogenisation of Navier–Stokes at pore scale "clearly
shows that in general, Forchheimer law is not strictly verified" (Marušić-Paloka & Mikelić 2000). For
a layered composite they give a 2-point Padé approximation in Forchheimer form with relative error
under 15 %.

A block pile is exactly their composite: sorted clast sizes, a finer matrix, a saturated basal layer,
and a slope. So the honest form of section 14's wish is narrower than I wrote it. One paired
gradient-and-flow experiment gives the law **at the scale of that experiment**. Upscaled over a
heterogeneous pile the effective law is not two-term and not isotropic. A pile-wide "which law does it
obey" cannot be settled by one pair of numbers at one scale, whatever instrument measures them.

### Instrument faults of this section, kept visible

- My first version of the control tried to recover β from a *single* (k_equivalent, v) pair. That is
  algebraically hopeless — one equation, two unknowns — and the control failed with a relative error
  of 8 × 10⁵ on β. It was a real failure and it caught a real error in my thinking: I had been treating
  a Darcy-equivalent number as if it carried the material. Rewritten as the two-gradient fit, which is
  the only estimator that can work.
- The same first version asserted monotonicity of the inertial share through a generator expression
  (`s[1] > s[0]` on a generator) and died with a `TypeError` rather than a verdict. A control that
  crashes is not a control that failed.
- The Ergun (k, β) pairs for my "openwork" rows are **my construction** at ε = 0.40, not measurements.
  They are labelled as such in the script. The published rows are measurements; the openwork rows are
  the same law run on geometry I invented.
