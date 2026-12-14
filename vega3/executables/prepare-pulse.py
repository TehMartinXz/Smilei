"""
Prepare the inputs of one MULTI-fs run from the pre-pulse profile:
  - pulse.tab : relative intensity vs time (for ITYPE=5), starting at t = 0
  - fort.12   : times adjusted (TEXIT, TOUT, TD1/TD2) so the run ends at the hand-off
  - t0.txt    : time on the contrast-curve clock (peak = 0) that corresponds to
                t = 0 of MULTI-fs (used by read-multifs.py)
  - scale.txt : pre-pulse scale factor

The intensity in pulse.tab is normalized by PIMAX from fort.12, so MULTI-fs
(intensity = PIMAX x pulse.tab) receives exactly the absolute intensity of the
profile CSV, whatever peak intensity was used to build it.

Usage:  python3 prepare-pulse.py <run_folder> <t_start_ps> <profile.csv> [--scale F]
        (normally called by multifs.sh, which copies fort.12 into <run_folder> first)
"""
import argparse
import os
import re
import numpy as np

p = argparse.ArgumentParser()
p.add_argument("run_folder")
p.add_argument("t_start_ps", type=float)
p.add_argument("profile_csv")
p.add_argument("--scale", type=float, default=1.0,
               help="multiply the whole pre-pulse (F > 1 = worse contrast)")
a = p.parse_args()

f12 = os.path.join(a.run_folder, "fort.12")
s = open(f12).read()
m = re.search(r"PIMAX=([0-9.EeDd+-]+)", s)
if not m:
    raise SystemExit("PIMAX not found in fort.12")
pimax_Wcm2 = float(m.group(1).replace("D", "E"))*1e-7        # erg/(s cm^2) -> W/cm^2

d = np.loadtxt(a.profile_csv, delimiter=",", skiprows=1)      # t_s, I_Wcm2
sel = d[:, 0] >= a.t_start_ps*1e-12
if sel.sum() < 2:
    raise SystemExit(f"The profile has no data after {a.t_start_ps} ps")
t0 = d[sel, 0][0]
t = d[sel, 0] - t0
C = a.scale*d[sel, 1]/pimax_Wcm2
np.savetxt(os.path.join(a.run_folder, "pulse.tab"), np.c_[t, C], fmt="%.8e")
dur = t[-1]

# Adjust the times in fort.12 (all in seconds). Output times must increase:
# 10 ps and 1 ps before the end for normal runs, fractions of the run for short ones.
t2 = dur - 10e-12 if dur > 20e-12 else 0.75*dur
t3 = dur - 1e-12 if dur > 2e-12 else 0.9*dur
s = re.sub(r"TEXIT=[^,]*,", f"TEXIT={dur:.6E},", s)
s = re.sub(r"TOUT\(1\)=[^,]*,TOUT\(2\)=[^,]*,TOUT\(3\)=[^,]*,TOUT\(4\)=[^,]*,",
           f"TOUT(1)={0.5*dur:.4E},TOUT(2)={t2:.4E},TOUT(3)={t3:.4E},TOUT(4)={dur:.4E},", s)
# Detailed interval [TD1, TD2]: output (and max time step) every DTD = 0.1 ps.
# Last 10 ps for normal runs, the whole run for short ones.
td1 = dur - 10e-12 if dur > 20e-12 else 0.0
s = re.sub(r"TD1=[^,]*,TD2=[^ /]*", f"TD1={td1:.4E},TD2={dur:.4E}", s)
open(f12, "w").write(s)
open(os.path.join(a.run_folder, "t0.txt"), "w").write(f"{t0*1e12:.4f}\n")
open(os.path.join(a.run_folder, "scale.txt"), "w").write(f"{a.scale:g}\n")

print(f"pulse.tab: {len(t)} points, {dur*1e12:.2f} ps, pre-pulse scale x{a.scale:g}")
print(f"t = 0 of MULTI-fs corresponds to {t0*1e12:.3f} ps (saved in t0.txt)")
print(f"Intensity at the end: {C[-1]*pimax_Wcm2:.2e} W/cm^2 (PIMAX = {pimax_Wcm2:.2e} W/cm^2)")