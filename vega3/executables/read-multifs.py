"""
Read the MULTI-fs output (fort.10) of one run and extract the pre-plasma.

Usage:  python3 read-multifs.py <run_folder> [--plots <prefix>]
        (normally called by multifs.sh)

Writes in <run_folder>:
  handoff_profile.csv   final profile used to initialize Smilei
                        (x [µm] from the initial surface, cell edges, n_e [cm^-3], Z,
                         T_e [eV], T_i [eV], density [g/cm^3], velocity [cm/s], n_Al [cm^-3])
  t_handoff.txt         hand-off time [ps], relative to the peak of the main pulse
and the figures <prefix>_profiles.png (density and temperature at several times)
and <prefix>_evolution.png (absorption, position of n_c and scale length vs time).
MULTI-fs units: CGS (cm, g/cm^3, eV, erg).
"""
import argparse
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

NC_800 = 1.742e21          # critical density at 800 nm [cm^-3]


def read_fort10(fname):
    """Return (names, indices, records[ntimes, nvars]) from the 2nd section of fort.10."""
    with open(fname) as f:
        lines = f.read().split("\n")
    i = 0
    n1 = int(lines[i]); i += 1 + 3*n1                 # 1st section: count, names, indices, values
    m = int(lines[i]); i += 1
    names = [s.strip() for s in lines[i:i + m]]; i += m
    indices = [int(s) for s in lines[i:i + m]]; i += m
    vals = []
    for s in lines[i:]:
        s = s.strip()
        if not s:
            continue
        try:
            vals.append(float(s.replace("D", "E")))
        except ValueError:                             # badly formatted numbers (3-digit exponents)
            vals.append(np.nan)
    nrec = len(vals)//m
    return names, indices, np.array(vals[:nrec*m]).reshape(nrec, m)


class Output:
    def __init__(self, fname):
        self.names, self.indices, self.r = read_fort10(fname)
        self.time = self.r[:, 0]
        self.columns = {}
        for k, name in enumerate(self.names):
            self.columns.setdefault(name, []).append(k)

    def scalar(self, name):
        return self.r[:, self.columns[name][0]]

    def profile(self, name, irec):
        return self.r[irec, self.columns[name]]


def critical_position(x, ne):
    """Where n_e first reaches n_c coming from the laser side (log-interpolated)."""
    above = np.where(ne >= NC_800)[0]
    if len(above) == 0:
        return np.nan
    i = above[0]
    if i == 0:
        return x[0]
    l1, l2 = np.log(ne[i - 1]), np.log(ne[i])
    return x[i - 1] + (np.log(NC_800) - l1)/(l2 - l1)*(x[i] - x[i - 1])


def scale_length(x, ne, n1=0.1, n2=10.0):
    """Exponential scale length L between n1*n_c and n2*n_c (fit of log n_e vs x)."""
    m = (ne > n1*NC_800) & (ne < n2*NC_800)
    if m.sum() < 3:
        return np.nan
    slope = np.polyfit(x[m], np.log(ne[m]), 1)[0]
    return abs(1.0/slope) if slope != 0 else np.nan


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("run_folder")
    p.add_argument("--plots", default=None, help="prefix for the figures (default: inside run_folder)")
    a = p.parse_args()
    run = a.run_folder
    prefix = a.plots or os.path.join(run, "multifs")

    t0_file = os.path.join(run, "t0.txt")
    t0 = float(open(t0_file).read()) if os.path.exists(t0_file) else 0.0
    if not os.path.exists(t0_file):
        print("Warning: no t0.txt; times are shown on the MULTI-fs clock")
    S = Output(os.path.join(run, "fort.10"))
    t_ps = S.time*1e12 + t0
    nrec = len(t_ps)
    print(f"{nrec} records, from t = {t_ps[0]:.2f} to {t_ps[-1]:.2f} ps")

    x_surf0 = S.profile("X", 0)[0]                     # initial target surface (first interface at t = 0)

    # --- Time evolution -------------------------------------------------------
    enlas, enque = S.scalar("ENLAS"), S.scalar("ENQUE")
    xc_t, L_t = [], []
    for k in range(nrec):
        xc = S.profile("XC", k); ne = S.profile("DENE", k)
        xc_t.append((critical_position(xc, ne) - x_surf0)*1e4)
        L_t.append(scale_length(xc*1e4, ne))
    fig, ax = plt.subplots(1, 3, figsize=(15, 4))
    ax[0].plot(t_ps, np.where(enlas > 0, enque/np.maximum(enlas, 1e-300), np.nan))
    ax[0].set_ylabel("Accumulated absorbed fraction")
    ax[1].plot(t_ps, xc_t); ax[1].set_ylabel("Position of n_c from the initial surface [µm]")
    ax[2].semilogy(t_ps, L_t); ax[2].set_ylabel("Scale length L (0.1–10 n_c) [µm]")
    for axis in ax:
        axis.set_xlabel("t [ps]"); axis.grid(alpha=0.3)
    plt.tight_layout(); plt.savefig(prefix + "_evolution.png", dpi=130); plt.close()

    # --- Profiles at a few times ------------------------------------------------
    chosen = sorted(set(int(np.argmin(abs(t_ps - tt))) for tt in (-100, -20, -5, -2, -1, t_ps[-1])))
    fig, ax = plt.subplots(1, 2, figsize=(13, 4.5))
    for k in chosen:
        xc = (S.profile("XC", k) - x_surf0)*1e4
        ax[0].semilogy(xc, S.profile("DENE", k)/NC_800, label=f"{t_ps[k]:.1f} ps")
        ax[1].semilogy(xc, S.profile("TE", k), label=f"{t_ps[k]:.1f} ps")
    ax[0].axhline(1, color="k", ls=":", lw=0.8)
    ax[0].set_ylabel("n_e / n_c"); ax[1].set_ylabel("T_e [eV]")
    for axis in ax:
        axis.set_xlabel("x from the initial surface [µm] (laser from the left)")
        axis.set_xlim(-1.0, 0.5); axis.grid(alpha=0.3); axis.legend(fontsize=8)
    plt.tight_layout(); plt.savefig(prefix + "_profiles.png", dpi=130); plt.close()

    # --- Hand-off profile for Smilei ---------------------------------------------
    k = nrec - 1
    xc = (S.profile("XC", k) - x_surf0)*1e4
    xi = (S.profile("X", k) - x_surf0)*1e4             # cell interfaces
    data = np.c_[xc, xi[:-1], xi[1:], S.profile("DENE", k), S.profile("ZI", k), S.profile("TE", k),
                 S.profile("TI", k), S.profile("R", k),
                 0.5*(S.profile("V", k)[:-1] + S.profile("V", k)[1:]),
                 S.profile("R", k)/(27.0*1.6605e-24)]
    np.savetxt(os.path.join(run, "handoff_profile.csv"), data, delimiter=",",
               header="x_um,x_left_um,x_right_um,n_e_cm3,Z,Te_eV,Ti_eV,rho_gcm3,v_cms,n_Al_cm3",
               comments="")
    open(os.path.join(run, "t_handoff.txt"), "w").write(f"{t_ps[k]:.4f}\n")
    ne = S.profile("DENE", k)
    print(f"Hand-off at t = {t_ps[k]:.2f} ps (saved in t_handoff.txt)")
    print(f"  accumulated absorbed fraction: {enque[k]/enlas[k]:.3f}")
    print(f"  n_c at {xc_t[k]:.3f} µm from the initial surface (negative = towards the laser)")
    print(f"  scale length (0.1–10 n_c): {L_t[k]*1e3:.1f} nm")
    print(f"  cells with n_e < 10 n_c (corona resolution): {(ne < 10*NC_800).sum()}")
    print(f"  max T_e: {S.profile('TE', k).max():.1f} eV | max Z: {S.profile('ZI', k).max():.2f}")