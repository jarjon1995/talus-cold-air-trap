import numpy as np

# SLOPE-PARALLEL DRAINAGE, the piece my section 6/7 column still lacked.
# Sections 6 and 7 flushed the void through a VERTICAL duct: the driving head is
# the duct's own height and the air must be pushed against the stratification of
# the shaft. Real talus ventilation goes sideways: cold air sinks into a LOW
# portal, travels along the slope through the block pile, leaves through a HIGH
# portal. The head is then the elevation difference of the two openings
# (dz_portal), which in a real talus (Gdeli/Delaloye: tens of metres of slope)
# is independent of how deep the cavity is buried.
#
# Driving pressure per unit mass [m2/s2]: G*dz_portal*(T_cav - T_out)/T_cav[K].
# Positive only while the cavity column is warmer (less dense) than outside air;
# otherwise the cavity ponds stably and the flow is exactly zero - that is the
# summer shutdown and the warm-winter reversal, from the same term.
# Velocity: vel = Cd*sqrt(2*drive). Cd is the orifice/friction coefficient of the
# block pile (my free parameter; 0.1 is heavy friction, typical for talus).

dz = 0.2
L  = 30.0
N  = int(L/dz)
z  = np.arange(N)*dz + dz/2
C_AIR = 1.2e3
G     = 9.81

def buoy_velocity(T_cav_c, T_out_c, dz_portal, Cd):
    T_K = T_cav_c + 273.15
    drive = G * dz_portal * (T_cav_c - T_out_c) / T_K
    return Cd * np.sqrt(2.0 * drive) if drive > 0 else 0.0

def run(maat, ampl, h_block, z_void, dz_portal, Cd=0.1,
        snow=True, seal_winter=False, years=20, ramp=15):
    f_void = 0.35
    k_soil, rc_soil = 1.5, 2.0e6
    k_blk, rc_blk   = 0.28, 1.2e6
    k  = np.where(z <= h_block, k_blk, k_soil).astype(float)
    rc = np.where(z <= h_block, rc_blk, rc_soil).astype(float)
    v = int(np.argmin(np.abs(z - z_void)))
    k[v]  = 0.28
    rc[v] = (1 - f_void) * rc_blk + f_void * C_AIR

    # worst-case buoyancy velocity, used only for the stability bound
    dT_max = 2.0 * ampl + 1.0
    v_cap  = Cd * np.sqrt(2.0 * G * dz_portal * dT_max / max(maat - ampl + 200.0, 150.0))
    gcond = float(np.max(2.0 * k[:-1] * k[1:] / (k[:-1] + k[1:]) / dz))
    gsurf = 40.0
    gadv  = f_void * v_cap * C_AIR
    dt = 0.4 * float(rc.min()) * dz / (gsurf + 2.0 * gcond + gadv)
    assert dt < 0.05 * 86400.0, f"step too large for stability: {dt/86400.0:.3f} d"

    T = np.full(N, maat, dtype=float)
    n_tot = int(round(years * 365.0 * 86400.0 / dt))
    start = int(round((years - ramp) * 365.0 * 86400.0 / dt))
    assert n_tot > start >= 0, "integration span invalid"
    ann = np.zeros(N); sacc = np.zeros(N); wacc = np.zeros(N); n_s = n_w = 0
    t = 0.0; n_flow = 0; vel_max = 0.0; bad_sign = 0
    for i in range(n_tot):
        doy = (t / 86400.0) % 365
        Tair = maat + ampl * np.sin(2 * np.pi * (doy - 105) / 365.0)
        winter = (doy < 60) or (doy > 335)
        dT = np.zeros(N)
        h = (2.0 if winter else 40.0) if snow else 40.0
        dT[0] += h * (Tair - T[0]) * dz / rc[0]
        kf = 2 * k[:-1] * k[1:] / (k[:-1] + k[1:])
        flux = kf * (T[1:] - T[:-1]) / dz
        dT[:-1] += flux / rc[:-1]
        dT[1:]  -= flux / rc[1:]
        if dz_portal > 0 and not (seal_winter and winter):
            vel = buoy_velocity(T[v], Tair, dz_portal, Cd)
            if vel > 0:
                n_flow += 1
                vel_max = max(vel_max, vel)
            # sign control: warm outside air must never drive a flow
            if Tair >= T[v] and vel > 0:
                bad_sign += 1
            dT[v] += (f_void * vel * C_AIR) * (Tair - T[v]) / rc[v]
        T = T + dT * dt
        if i >= start:
            ann += T
            if 152 <= doy <= 243:
                sacc += T; n_s += 1
            if winter:
                wacc += T; n_w += 1
        t += dt
    for nm, arr in (("ann", ann), ("sum", sacc), ("win", wacc)):
        assert arr.shape == (N,) and np.all(np.isfinite(arr)), f"{nm} bad"
    assert bad_sign == 0, "warm outside air drove a flow - gating is wrong"
    assert n_s > 0 and n_w > 0, "season windows never matched"
    return ann / (n_tot - start), sacc / n_s, wacc / n_w, dt, n_flow / float(n_tot), vel_max

def at(a, d):
    return round(float(a[np.argmin(np.abs(z - d))]), 2)

# --- formula control before any integration -------------------------------
# buoyancy head scales as sqrt(dz_portal): 20 m must give exactly 2x the 5 m case
v5, v20 = buoy_velocity(8.0, -5.0, 5.0, 0.1), buoy_velocity(8.0, -5.0, 20.0, 0.1)
assert abs(v20 / v5 - 2.0) < 1e-12, "head is not sqrt(dz_portal)"
assert buoy_velocity(-3.0, 5.0, 10.0, 0.1) == 0.0, "stable ponding must give zero flow"
assert buoy_velocity(5.0, 5.0, 10.0, 0.1) == 0.0, "no gradient must give zero flow"
print("formula controls ok: head ~ sqrt(dz_portal); zero flow when outside is not colder")

# --- isothermal control: ampl=0 must reproduce MAAT everywhere and never flow
a0, s0, w0, dt0, fo0, vm0 = run(maat=8.0, ampl=0.0, h_block=2.0, z_void=5.0, dz_portal=10.0)
assert vm0 == 0.0 and fo0 == 0.0, "buoyancy flowed with no temperature gradient"
assert abs(at(a0, 2.0) - 8.0) < 0.15 and abs(at(a0, 5.0) - 8.0) < 0.15, "isothermal anchor lost"
print(f"isothermal control ok: T(2m)={at(a0,2)} T(5m)={at(a0,5)} at MAAT 8, flow 0.0%")
