import numpy as np

# Does the talus diode survive a warmer, shorter winter?
# Same 1-D column as talus_diode.py, but the ventilation window is an explicit
# parameter (n_winter_days) instead of a fixed calendar switch, so a "mild winter"
# can be modelled as BOTH warmer mean air and a shorter ventilation season.

dz = 0.2
L  = 30.0
N  = int(L/dz)
z  = np.arange(N)*dz + dz/2
dt = 0.1*86400.0
years = 30

rho_c_soil = 2.0e6
k_soil     = 1.5
k_rock     = 2.8
por        = 0.4
rho_c_blk  = rho_c_soil*(1-por)
k_blk      = k_rock/10.0

def run(maat, ampl, h_block, vent, winter_days, snow=True):
    k = np.where(z <= h_block, k_blk, k_soil)
    rc = np.where(z <= h_block, rho_c_blk, rho_c_soil)
    T = np.full(N, maat, dtype=float)
    stats = np.zeros(N)
    t = 0.0
    n_tot = int(365*years)
    start = int(365*(years-10))
    half = winter_days/2.0
    # ventilation season centred on 15 Jan (day 15)
    lo, hi = (15.0-half) % 365.0, (15.0+half) % 365.0
    for i in range(n_tot):
        doy = (t/86400.0) % 365
        Tair = maat + ampl*np.sin(2*np.pi*(doy-105)/365.0)
        winter = (doy >= lo or doy <= hi) if lo > hi else (doy >= lo and doy <= hi)
        h = 2.0 if (snow and winter) else 40.0
        dT = np.zeros(N)
        dT[0] += h*(Tair - T[0])*dz/rc[0]
        kf = 2*k[:-1]*k[1:]/(k[:-1]+k[1:])
        flux = kf*(T[1:]-T[:-1])/dz
        dT[:-1] += flux/rc[:-1]
        dT[1:]  -= flux/rc[1:]
        dT[0]   -= flux[0]/rc[0]
        dT[-1]  += flux[-1]/rc[-1]
        if winter and h_block > 0:
            mask = z <= h_block
            lam = vent/86400.0
            dT[mask] += lam*(Tair - T[mask])
        T += dT*dt
        if i >= start:
            stats += T
        t += dt
    return stats/(n_tot-start)

def at(m, d):
    return round(float(m[np.argmin(np.abs(z-d))]), 2)

print("=== calibration: 90 d winter should reproduce talus_diode.py (MAAT 4.7, 5 m blocks -> -3.5 at 2 m) ===")
m = run(maat=4.7, ampl=12.0, h_block=5.0, vent=3.0, winter_days=90)
print("MAAT 4.7, 5 m blocks, vent 3/d, 90 d:", {d: at(m,d) for d in (0.5,2.0,10.0)})

print()
print("=== warming sweep: T at 2 m and 10 m, 5 m blocks, vent 3/d ===")
print("MAAT | winter 305 d        | winter 180 d        | winter 90 d")
for maat in (0.0, 2.0, 4.7, 7.0, 9.5, 12.0, 13.5):
    row = []
    for wd in (305, 180, 90):
        m = run(maat=maat, ampl=12.0, h_block=5.0, vent=3.0, winter_days=wd)
        row.append(f"{at(m,2.0):>6} / {at(m,10.0):>6}")
    print(f"{maat:5.1f} | {row[0]:>17}   | {row[1]:>17}   | {row[2]:>17}")

print()
print("=== which matters more: a shorter winter, or a warmer one? MAAT 4.7 fixed ===")
for wd in (305, 240, 180, 120, 60):
    m = run(maat=4.7, ampl=12.0, h_block=5.0, vent=3.0, winter_days=wd)
    print(f"winter {wd:3d} d: T(2m) {at(m,2.0):>6}  T(10m) {at(m,10.0):>6}")

print()
print("=== and the free parameter: ventilation rate, MAAT 9.5, 180 d winter ===")
for vent in (0.5, 1.0, 3.0, 6.0, 12.0):
    m = run(maat=9.5, ampl=12.0, h_block=5.0, vent=vent, winter_days=180)
    print(f"vent {vent:5.1f}/d: T(2m) {at(m,2.0):>6}  T(10m) {at(m,10.0):>6}")
