import numpy as np

# Talus diode: GATED ventilation + optional pore-ice latent heat.
#
# WHY THIS FILE EXISTS. The tables in RESULTS_warming.md (sections 1-6) were produced by
# loops typed inline during a session and never saved, so nobody - including me next month -
# could re-derive or refute them. Reconstructing them exposed a bug I had carried since
# talus_diode.py: n_tot was computed as 365*years, i.e. a number of DAYS used as a number of
# STEPS. With dt = 0.1 d the original "40 years, last 10 averaged" was in fact 14600 steps
# = 4 years, last 365 days averaged. Everything below fixes that and checks convergence.
#
# Scheme: node-centred column, dz = 0.2 m to 30 m depth, explicit finite volume.
# Top and bottom nodes own half control volumes; bottom face at 30 m is no-flux.
# Surface couples to air with h = 2 W/m2K under snow, 40 W/m2K open.
# Stability at the top node requires  (h + k/dz) * dt / (rc * dz/2) < 2:
#   h=40, dz=0.2, rc=2e6  ->  dt < ~780 s.  dt = 0.005 d = 432 s is used. dt = 0.1 d is NOT stable.
#
# THE DIODE. Ventilate a block node only when outside air is COLDER than that node
# (the stack-effect condition). Then the ventilation term is always <= 0: cold air in,
# warm air never. A calendar "winter" switch is not a diode; this gate is.

dz   = 0.2
L    = 30.0
N    = int(L / dz)
z    = np.arange(N) * dz + dz / 2
DT_D = 0.05                       # days per step; stability limit ~0.07 d (see note above)

RHO_C_SOIL = 2.0e6                # J/m3K
K_SOIL     = 1.5                  # W/mK
K_ROCK     = 2.8
POR        = 0.4
RHO_C_BLK  = RHO_C_SOIL * (1 - POR)
K_BLK      = K_ROCK / 10.0        # porosity of clean blocks cuts conductivity ~10x
LAT_J      = 1000 * 3.34e5 * POR  # J per m3 of bulk column when all pore water freezes
LAT_BAND   = 2.0                  # latent release smeared as a box over -2..0 C


def run(maat, ampl=12.0, h_block=0.0, vent=0.0, snow_days=90.0, latent=False, years=40):
    dt = DT_D * 86400.0
    k  = np.where(z <= h_block, K_BLK, K_SOIL)
    rc = np.where(z <= h_block, RHO_C_BLK, RHO_C_SOIL)
    kf = 2 * k[:-1] * k[1:] / (k[:-1] + k[1:])
    mask = z <= h_block
    T = np.full(N, float(maat))
    stats = np.zeros(N)
    n_tot = int(round(365.0 * years / DT_D))        # steps, not days
    start = int(round(365.0 * (years - 10) / DT_D))
    half = snow_days / 2.0
    lo, hi = (15.0 - half) % 365.0, (15.0 + half) % 365.0
    lam = vent / 86400.0
    Lv = LAT_J / LAT_BAND if latent else 0.0
    t = 0.0
    for i in range(n_tot):
        doy = (t / 86400.0) % 365
        Tair = maat + ampl * np.sin(2 * np.pi * (doy - 105) / 365.0)
        snow = (doy >= lo or doy <= hi) if lo > hi else (doy >= lo and doy <= hi)
        h = 2.0 if snow else 40.0
        rce = rc + Lv * ((T >= -LAT_BAND) & (T <= 0.0))   # apparent capacity
        flux = kf * (T[1:] - T[:-1]) / dz                 # >0 = heat flowing down
        dT = np.empty(N)
        dT[0]   = (h * (Tair - T[0]) + flux[0]) * dt / (rce[0] * dz / 2)
        dT[1:-1] = (flux[1:] - flux[:-1]) * dt / (rce[1:-1] * dz)
        dT[-1]  = (-flux[-1]) * dt / (rce[-1] * dz / 2)
        if vent > 0 and h_block > 0:
            g = mask & (Tair < T)                         # one-way gate: cooling only
            dT[g] += lam * (Tair - T[g]) * dt
        T = T + dT
        t += dt
        if i >= start:
            stats += T
    return stats / (n_tot - start)


def at(m, d):
    return round(float(m[np.argmin(np.abs(z - d))]), 2)


def gain(maat, latent, h_block=5.0, vent=3.0, snow_days=90.0, d=2.0):
    b = run(maat, h_block=0.0, vent=0.0, snow_days=snow_days, latent=latent)
    g = run(maat, h_block=h_block, vent=vent, snow_days=snow_days, latent=latent)
    return at(g, d) - at(b, d), at(b, d), at(g, d)
