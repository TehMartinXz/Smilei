"""
Build the temporal intensity profile of the VEGA-3 pre-pulse, used as input for
the hydrodynamic code (MULTI-fs), from the digitized contrast curve of
Ospina-Bohórquez et al., arXiv:2311.04187, Fig. 2.

Segments (earliest to latest):
  1. Nanosecond ASE: NOT measured in the figure -> assumed parameters.
  2. -200 ps to -6 ps: measured contrast (panel a), smoothed.
  3. -6 ps to the hand-off to Smilei: profile from panel b (the profile those
     authors used in their PIC simulation; more detailed close to the peak).

Inputs  (vega3/data/contrast/):  contrast_panel.csv  (panel a: t_ps, log10 C median, upper envelope)
                                 profile_panel.csv   (panel b: t_ps, log10 I [W/cm2], peak ~1e20)
Outputs: vega3/results/contrast/<name>.csv   (t [s], I [W/cm^2])
         vega3/plots/<name>.png

Usage (from the Smilei repository folder):
    python3 vega3/executables/pre-pulse-profile.py
    python3 vega3/executables/pre-pulse-profile.py --c-ase 3e-11 --name pre_pulse_ase_x10
    python3 vega3/executables/pre-pulse-profile.py --peak-intensity 4.6e20 --name pre_pulse_a0_14.7
"""
import argparse
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

VEGA3 = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(VEGA3, "data", "contrast")
RESULTS = os.path.join(VEGA3, "results", "contrast")
PLOTS = os.path.join(VEGA3, "plots")

p = argparse.ArgumentParser(description="VEGA-3 pre-pulse intensity profile for MULTI-fs")
p.add_argument("--peak-intensity", type=float, default=1.3e20,
               help="peak intensity [W/cm^2] (default 1.3e20, Ehret et al. 2024)  [TO CONFIRM]")
p.add_argument("--handoff", type=float, default=-0.5,
               help="end of the hydro segment = start of Smilei [ps] (default -0.5)")
p.add_argument("--c-ase", type=float, default=3e-12,
               help="contrast of the ns ASE (default 3e-12, measured floor; could be higher)  [TO CONFIRM]")
p.add_argument("--t-ase", type=float, default=-1000.0,
               help="start of the ASE [ps] (default -1000)  [TO CONFIRM]")
p.add_argument("--c-replica", type=float, default=0.0,
               help="contrast of a ns replica pulse (CLPU: <= 1e-9); 0 = none (default)  [TO CONFIRM]")
p.add_argument("--t-replica", type=float, default=-800.0, help="time of the replica [ps] (default -800)")
p.add_argument("--fwhm-replica", type=float, default=0.1, help="replica duration FWHM [ps] (default 0.1)")
p.add_argument("--smoothing", type=float, default=2.0,
               help="window of the running median applied to panel a [ps] (default 2)")
p.add_argument("--name", default="pre_pulse_profile", help="output name, without extension")
args = p.parse_args()

a = np.loadtxt(os.path.join(DATA, "contrast_panel.csv"), delimiter=",", skiprows=1)
b = np.loadtxt(os.path.join(DATA, "profile_panel.csv"), delimiter=",", skiprows=1)

# Segment 2: running median in log10 to remove the correlator noise
ta, la = a[:, 0], a[:, 1]
la_s = np.array([np.median(la[np.abs(ta - t) <= args.smoothing/2]) for t in ta])

# Segment 3: panel b converted to contrast (its peak is normalized to 1e20 W/cm^2)
tb, lb = b[:, 0], b[:, 1] - 20.0

# Time grid: finer close to the peak
t = np.unique(np.concatenate([
    np.linspace(args.t_ase, -200, 400),
    np.linspace(-200, -6, 1000),
    np.linspace(-6, args.handoff, 600)]))

logC = np.full_like(t, np.log10(args.c_ase))                # segment 1 (assumed ASE)
m2 = (t >= -200) & (t < -6)
logC[m2] = np.interp(t[m2], ta, la_s)                       # segment 2 (measured)
m3 = t >= -6
logC[m3] = np.interp(t[m3], tb, lb)                         # segment 3 (panel b)
C = 10**logC

if args.c_replica > 0:                                      # optional ns replica
    C += args.c_replica*np.exp(-4*np.log(2)*((t - args.t_replica)/args.fwhm_replica)**2)

I = C*args.peak_intensity
# Accumulated fluence on the target before the hand-off [J/cm^2]
F = np.concatenate([[0], np.cumsum(0.5*(I[1:] + I[:-1])*np.diff(t)*1e-12)])

os.makedirs(RESULTS, exist_ok=True); os.makedirs(PLOTS, exist_ok=True)
out_csv = os.path.join(RESULTS, args.name + ".csv")
out_png = os.path.join(PLOTS, args.name + ".png")
np.savetxt(out_csv, np.c_[t*1e-12, I], delimiter=",", header="t_s,I_Wcm2", comments="")

print(f"Profile: {t[0]:.0f} ps -> {t[-1]:.2f} ps, {len(t)} points")
print(f"Intensity at the hand-off: {I[-1]:.2e} W/cm^2")
for t0 in (-200, -50, -10, -5, -2, -1, args.handoff):
    print(f"  fluence accumulated up to {t0:7.1f} ps: {np.interp(t0, t, F):.2e} J/cm^2")

fig, ax = plt.subplots(1, 2, figsize=(12, 4))
for axis, (t1, t2) in zip(ax, [(args.t_ase, args.handoff), (-10, args.handoff)]):
    m = (t >= t1) & (t <= t2)
    axis.semilogy(t[m], I[m], color="#7F3FBF")
    if t1 < -200:
        axis.axvspan(t[0], -200, color="0.9")
    axis.set_xlabel("t [ps]"); axis.set_ylabel("I [W/cm²]"); axis.grid(alpha=0.3)
ax[0].set_title("Full profile (grey: assumed ASE, not measured)")
ax[1].set_title("Last 10 ps before the hand-off")
plt.tight_layout(); plt.savefig(out_png, dpi=130)
print(f"Saved: {os.path.relpath(out_csv, os.path.dirname(VEGA3))}")
print(f"       {os.path.relpath(out_png, os.path.dirname(VEGA3))}")