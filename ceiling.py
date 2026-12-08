import numpy as np

# REFUTED DERIVATION - kept so a later reader does not repeat it.
#
# I wanted to explain why void_threshold.py found the cavity temperature
# INSENSITIVE to the chimney (portal head 2 -> 20 m and Cd 0.1 -> 1.0 move the
# summer void only 8.45 -> 8.08 C at MAAT 13.5). My candidate argument:
#
#     "the gate admits only air colder than the cavity, so at steady state
#      Tc = mean(Tair | Tair < Tc)"
#
# That equation has NO solution, and the code below demonstrates it: for ANY
# threshold, the mean of values that are all strictly below that threshold is
# itself below the threshold, so g(Tc) = mean(Tair | Tair < Tc) - Tc is negative
# everywhere. Bisection therefore runs to the boundary and prints the ANNUAL
# MINIMUM of the air temperature with zero admitted days - which is why the
# printed "gap MAAT - ceiling" is exactly 12.00 at every MAAT, i.e. exactly the
# annual amplitude. A number equal to an input is a red flag, not a finding.
#
# MY OWN CONTROL FAILED VACUOUSLY: `assert c < 10.0` passed because the answer
# was the minimum, and `n0 == 0` at amplitude 0 passed because the set was empty
# there too. The control that could have caught this was printed, not asserted:
# admitted days = 0 at every MAAT. Rule, and it is the same one from 7 Dec on
# Teshima: a control must be an input on which the instrument can fail.
#
# What replaces it is measurement, not a bound: the cavity is set by a BALANCE
# between advective flushing (which the gate caps at ~34% of the year) and
# conduction from the surrounding ground. The measured facts are in
# RESULTS_warming.md section 8.

def ceiling(maat, ampl):
    doy = np.arange(365)
    Tair = maat + ampl * np.sin(2 * np.pi * (doy - 105) / 365.0)
    lo, hi = float(Tair.min()), float(maat)
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        sel = Tair < mid
        if not sel.any():
            break
        g = float(Tair[sel].mean()) - mid
        if g > 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi), int((Tair < 0.5 * (lo + hi)).sum())

if __name__ == "__main__":
    # The check that CAN fail, and does: a real steady state must admit days.
    print("showing the degenerate fixed point (this is the refutation, not a result)")
    for maat in (8.0, 11.0, 13.5, 16.0):
        tc, n = ceiling(maat, 12.0)
        print(f"  MAAT {maat:5.1f}  'ceiling' {tc:5.2f} C  admitted {n:3d} d/yr"
              f"   -> degenerate: gap = {maat - tc:.2f} = the amplitude itself")
    raise SystemExit(
        "the equation Tc = mean(Tair | Tair < Tc) is unsatisfiable: a conditional "
        "mean of values all below a threshold is below the threshold")
