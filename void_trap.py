import numpy as np

# Cold-air trap in a talus: a ventilated VOID lens inside the column.
# Same column discretisation as talus_diode.py (dz, L, surface h with snow).
# Missing physics in my earlier model, by my own diagnosis: (a) air temperature
# inside a void is NOT ground temperature at a depth; (b) ventilation of a void
# is gated - dense outside air flushes it in winter, stratification shuts it in
# summer (the temperature-trap / intaglio mechanism).
#
# Free parameters, all stated: v_open (m/s through void cross-section), z_void,
# f_void (air fraction of the lens), ice (ice volume fraction), h_block.

dz = 0.2
L  = 30.0
N  = int(L/dz)
z  = np.arange(N)*dz + dz/2

C_AIR   = 1.2e3    # J/m3K
LAT_ICE = 3.34e8   # J per m3 of ice
DT_FREE = 2.0      # C smeared melting interval [-2, 0]

def run(maat, ampl, h_block=0.0, vent=0.0, z_void=None, v_open=0.0,
        ice=0.0, snow=True, gate=True, years=60, ramp=35):
    """gate=True: void flushes when outside air is colder than void air,
       leaks at 1% otherwise. gate=False: always flushes (control)."""
    k_soil, rc_soil = 1.5, 2.0e6
    k_blk, rc_blk = 0.28, 1.2e6     # rock/10, rho_c of soil*(1-por)
    f_void = 0.35

    k  = np.where(z <= h_block, k_blk, k_soil).astype(float)
    rc = np.where(z <= h_block, rc_blk, rc_soil).astype(float)
    v = None
    if z_void is not None:
        v = int(np.argmin(np.abs(z - z_void)))
        k[v]  = k_rock_void = 0.28
        rc[v] = (1-f_void)*rc_blk + f_void*C_AIR

    # stability: per-node conductance sum, conservative global bound, in DAYS
    gcond = float(np.max(2.0*k[:-1]*k[1:]/(k[:-1]+k[1:])/dz))
    gsurf = 40.0
    gadv = f_void*v_open*C_AIR if (v is not None and v_open > 0) else 0.0
    # units: rc*dz [J/m2K] divided by conductance [W/m2K] -> seconds
    dt = 0.4*float(rc.min())*dz/(gsurf + 2.0*gcond + gadv)
    assert dt < 0.05*86400.0, f"step too large for stability: {dt/86400.0:.3f} d"

    T = np.full(N, maat, dtype=float)
    # n_tot must cover `years` of REAL time at this dt, not `years` steps
    n_tot = int(round(years*365.0*86400.0/dt)); start = int(round((years-ramp)*365.0*86400.0/dt))
    ann = np.zeros(N); sacc = np.zeros(N); wacc = np.zeros(N)
    n_s = n_w = 0
    assert n_tot > 0 and start >= 0 and n_tot > start, "integration span invalid"
    t = 0.0
    n_open = 0
    for i in range(n_tot):
        doy = (t/86400.0) % 365
        Tair = maat + ampl*np.sin(2*np.pi*(doy-105)/365.0)
        winter = (doy < 60) or (doy > 335)
        dT = np.zeros(N)
        h = 2.0 if (snow and winter) else 40.0
        dT[0] += h*(Tair - T[0])*dz/rc[0]
        kf = 2*k[:-1]*k[1:]/(k[:-1]+k[1:])
        flux = kf*(T[1:]-T[:-1])/dz
        dT[:-1] += flux/rc[:-1]
        dT[1:]  -= flux/rc[1:]
        if vent and winter and h_block > 0:
            mask = z <= h_block
            dT[mask] += (vent/86400.0)*(Tair - T[mask])
        if v is not None and v_open > 0:
            open_ = (Tair < T[v]) if gate else True
            vv = v_open if open_ else 0.01*v_open
            if open_: n_open += 1
            dT[v] += (f_void*vv*C_AIR)*(Tair - T[v])/rc[v]
        # apparent heat capacity for pore ice (latent-heat knee, smeared)
        boost = np.ones(N)
        if ice > 0:
            boost = 1.0 + ice*LAT_ICE/(rc*DT_FREE)
        T = T + dT*dt/boost
        if i >= start:
            ann += T
            if 152 <= doy <= 243:
                sacc += T; n_s += 1
            if winter:
                wacc += T; n_w += 1
        t += dt
    assert n_s > 0 and n_w > 0, "season windows never matched"
    for name, arr in (("ann", ann), ("sum", sacc), ("win", wacc)):
        assert isinstance(arr, np.ndarray) and arr.shape == (N,), f"{name} accumulator clobbered"
        assert np.all(np.isfinite(arr)), f"{name} contains NaN/inf - integration blew up"
    frac_open = n_open/float(n_tot)
    return ann/(n_tot-start), sacc/max(n_s,1), wacc/max(n_w,1), dt, frac_open

def at(a, d):
    return round(float(a[np.argmin(np.abs(z-d))]), 2)

print("=== control first: does the gate matter, MAAT 13.5 ampl 12, void at 5 m ===")
for lbl, kw in [("no void flushing      ", dict(v_open=0.0)),
                ("always open (no gate) ", dict(v_open=0.01, gate=False)),
                ("gated trap            ", dict(v_open=0.01, gate=True))]:
    a, s, w, dt, fo = run(maat=13.5, ampl=12.0, z_void=5.0, **kw)
    print(f"  {lbl} dt={dt/86400:.4f} d open={fo*100:.1f}%  void: ann={at(a,5)} sum={at(s,5)} win={at(w,5)}   2m: ann={at(a,2)} sum={at(s,2)}")
