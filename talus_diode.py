import numpy as np

# 1-D column, ground cooling by a coarse block layer (thermal diode)
# Explicit finite volume, dz=0.2 m, dt=0.1 d (stable: alpha_max*dt/dz^2 << 1)

dz = 0.2
L  = 30.0
N  = int(L/dz)
z  = np.arange(N)*dz + dz/2
dt = 0.1*86400.0
years = 40

def run(maat, ampl, h_block=0.0, vent=0.0, snow=True):
    """maat, ampl: annual mean / amplitude of air temperature (degC).
       h_block: thickness of coarse block layer at the surface (m).
       vent: winter ventilation rate (1/d) mixing air with block-layer nodes.
       snow: insulating snow cover Dec-Mar (surface decoupled)."""
    rho_c_soil = 2.0e6      # J/m3K
    k_soil     = 1.5        # W/mK
    k_rock     = 2.8
    por        = 0.4
    # block layer: rock matrix only, porosity reduces conductivity ~10x
    rho_c_blk  = rho_c_soil*(1-por)
    k_blk      = k_rock/10.0

    k = np.where(z <= h_block, k_blk, k_soil)
    rc = np.where(z <= h_block, rho_c_blk, rho_c_soil)

    T = np.full(N, maat, dtype=float)
    stats_T = np.zeros(N)
    t = 0.0
    n_tot = int(365*years)
    start = int(365*(years-10))
    for i in range(n_tot):
        doy = (t/86400.0) % 365
        Tair = maat + ampl*np.sin(2*np.pi*(doy-105)/365.0)  # peak ~ mid July
        winter = (doy < 60) or (doy > 335)
        # surface forcing: with snow, top node only weakly coupled to air
        if snow and winter:
            h = 2.0   # W/m2K through snow
        else:
            h = 40.0
        q = h*(Tair - T[0])
        dT = np.zeros(N)
        dT[0] += q*dz/(rc[0])
        # conduction
        kf = 2*k[:-1]*k[1:]/(k[:-1]+k[1:])
        flux = kf*(T[1:]-T[:-1])/dz
        dT[:-1] += flux/rc[:-1]
        dT[1:]  -= flux/rc[1:]
        dT[0]   -= flux[0]*0.5/rc[0]*2
        dT[-1]  += flux[-1]*0.5/rc[-1]*2
        # diode: ventilation of the block layer in winter only
        if vent and winter and h_block > 0:
            mask = z <= h_block
            lam = vent/86400.0
            dT[mask] += lam*(Tair - T[mask])
        T += dT*dt
        if i >= start:
            stats_T += T
        t += dt
    mean = stats_T/(n_tot-start)
    return mean

def summarize(label, **kw):
    m = run(**kw)
    out = {d: round(float(m[np.argmin(np.abs(z-d))]),2) for d in (0.5,1.0,2.0,5.0,10.0,20.0)}
    print(label, out)
    return m

print("=== warm site: Bolzano-like MAAT 13.5, amplitude 12 ===")
for lbl, kw in [("bare soil, no snow      ", dict(maat=13.5, ampl=12.0, snow=False)),
                ("bare soil, with snow    ", dict(maat=13.5, ampl=12.0, snow=True)),
                ("2 m blocks, conductive  ", dict(maat=13.5, ampl=12.0, h_block=2.0, snow=True)),
                ("2 m blocks, diode vent  ", dict(maat=13.5, ampl=12.0, h_block=2.0, vent=3.0, snow=True)),
                ("5 m blocks, diode vent  ", dict(maat=13.5, ampl=12.0, h_block=5.0, vent=3.0, snow=True))]:
    summarize(lbl, **kw)

print("=== cold site: MAAT 4.7 (Schladming reference), amplitude 12 ===")
for lbl, kw in [("bare soil, with snow    ", dict(maat=4.7, ampl=12.0, snow=True)),
                ("2 m blocks, conductive  ", dict(maat=4.7, ampl=12.0, h_block=2.0, snow=True)),
                ("5 m blocks, diode vent  ", dict(maat=4.7, ampl=12.0, h_block=5.0, vent=3.0, snow=True))]:
    summarize(lbl, **kw)

print("=== how many degrees does the diode buy? deep (10 m) mean vs MAAT ===")
for vent, hb in [(0.0, 0.0), (3.0, 5.0)]:
    res = []
    for maat in (0.0, 2.0, 4.0, 6.0, 8.0):
        m = run(maat=maat, ampl=12.0, h_block=hb, vent=vent, snow=True)
        res.append((maat, round(float(m[np.argmin(np.abs(z-10.0))]),2)))
    print(f"vent={vent} h_block={hb}: MAAT -> T(10m):", res)
