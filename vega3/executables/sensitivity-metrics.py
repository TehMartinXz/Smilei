"""
Metrics of one or more runs of vega3_sensitivity.py.

Usage:  python3 sensitivity-metrics.py <run_folder> [<run_folder> ...] [--out summary.csv]
        (normally called by sensitivity.sh)
Appends one row per run to the summary CSV (one row per run name: a new row
replaces an older one with the same name) and prints it.

All metrics are evaluated at the SAME time relative to the peak, t_eval = peak + 70 fs
(the end of the baseline), so longer runs or runs with pre-plasma are comparable.
Change it with:  T_EVAL=100 python3 sensitivity-metrics.py ...

  E_sheath_TVm    max of the normal field 0-3 µm behind the rear face, between the peak and t_eval
  Q_pCum          net charge inside the target (0.3 µm margin) at t_eval, in pC per µm of depth (2D)
  Q_escape_pCum   charge of the electrons that crossed planes 3 µm from each face (with sign), at t_eval
  Q_final_pCum    net charge inside the target at the end of the run (differs only if it lasts longer)
  eta_abs         kinetic energy gained by all particles / laser energy, at t_eval
  eta_e           same, electrons only
  rms_Bz_kT       RMS of Bz at the 45° probe, between peak - 50 fs and t_eval
  rms_B_kT        RMS of |B| at the probe (useful for s polarization, where the laser has no Bz)
  Ex_mean_TVm     |<Ex>| at the probe in the 20 fs before t_eval (quasi-static part)
  T_hot_MeV       temperature of the electron tail (>1 MeV) 35 fs after the peak (noisy)
  energy_error    max |Ubal/Utot| (numerical check: should be < 0.05)
"""
import argparse, csv, io, glob, os, contextlib
import numpy as np
import h5py
import happi

E_REF_TV = 4.0107       # TV/m per unit of electric field (λ0 = 0.8 µm)
B_REF_KT = 13.38        # kT per unit of magnetic field
ME_MEV = 0.51099895
T_EVAL_FS = float(os.environ.get("T_EVAL", 70.))
COLUMNS = ["run", "E_sheath_TVm", "Q_pCum", "Q_escape_pCum", "Q_final_pCum", "eta_abs", "eta_e",
           "rms_Bz_kT", "rms_B_kT", "Ex_mean_TVm", "T_hot_MeV", "energy_error"]


def open_run(path):
    with contextlib.redirect_stdout(io.StringIO()):      # happi re-runs the namelist (and its summary)
        S = happi.Open(path, verbose=False)
    if not hasattr(S, "namelist"):
        raise RuntimeError(f"{path}: happi could not open the run (did it finish? check smilei.log)")
    return S


def screen_total(path, name, step):
    """Accumulated weight (with sign) on a screen up to the given step, in n_c·(c/ω)², read from HDF5.
    (happi normalizes Screen data differently; the file holds the number of particles.)"""
    data = {}
    for f in glob.glob(os.path.join(path, "Screen*.h5")):
        with h5py.File(f, "r") as h:
            if h.attrs["name"].decode() == name:
                for k in h.keys():
                    if k.startswith("timestep"):
                        data[int(k[8:])] = float(np.sum(h[k][()]))
    if not data:
        raise RuntimeError("screen not found: " + name)
    steps = np.array(sorted(data))
    return data[int(steps[np.argmin(np.abs(steps - step))])]


def nearest(t, t_obj):
    return int(np.argmin(np.abs(np.asarray(t) - t_obj)))


def charge_inside(S, nl, step, q_unit):
    R = S.Field("charge", "Rho")
    steps = np.array(R.getTimesteps())
    rho = np.array(R.getData(timestep=steps[nearest(steps, step)])[0])
    dx = nl.dx
    x = (np.arange(rho.shape[0]) + 0.5)*dx; y = (np.arange(rho.shape[1]) + 0.5)*dx
    X, Y = np.meshgrid(x, y, indexing="ij")
    s = (X - nl.xf)*nl.nx_ + (Y - nl.yc)*nl.ny_
    e = -(X - nl.xf)*nl.ny_ + (Y - nl.yc)*nl.nx_
    um = nl.um
    s_start = (nl.hxl - 0.3)*um if nl.HYDRO_PROFILE else -0.3*um
    mask = (s >= s_start) & (s <= nl.d + nl.dH + 0.3*um) & (np.abs(e) <= nl.W/2 + 0.3*um)
    return float(rho[mask].sum()*dx*dx)*q_unit


def metrics(path):
    S = open_run(path)
    nl = S.namelist
    um, fs, dt = nl.um, nl.fs, nl.dt
    t_peak = nl.t_peak
    t_eval = min(t_peak + T_EVAL_FS*fs, nl.T_sim)
    step_eval = t_eval/dt
    q_unit = 1.602176634e-19*nl.nc_cm3*1e6*(1/um*1e-6)**2*1e6   # e·n_c·(c/ω)² in pC/µm

    # --- Scalars: absorption and energy error -----------------------------------
    t = np.array(S.Scalar("Utot").getTimes())
    Utot = np.array(S.Scalar("Utot").getData())
    Ukin = np.array(S.Scalar("Ukin").getData())
    Uke = np.array(S.Scalar("Ukin_electron").getData())
    Ubal = np.array(S.Scalar("Ubal").getData())
    k = nearest(t, t_eval)
    E_laser = Utot[:k + 1].max() - Utot[0]
    active = Utot > 0.1*Utot.max()
    m = {"eta_abs": (Ukin[k] - Ukin[0])/E_laser,
         "eta_e": (Uke[k] - Uke[0])/E_laser,
         "energy_error": float(np.max(np.abs(Ubal[active]/Utot[active])))}

    # --- Sheath field along the normal -------------------------------------------
    tp = np.array(S.Probe("normal", "Ex").getTimes())
    En = np.array(S.Probe("normal", "Ex").getData())*nl.nx_ + np.array(S.Probe("normal", "Ey").getData())*nl.ny_
    s_um = np.linspace(-2, nl.L_n/um, En.shape[1])
    d_um = nl.d/um
    zone = (s_um > d_um) & (s_um < d_um + 3)
    window = (tp >= t_peak) & (tp <= t_eval)
    m["E_sheath_TVm"] = float(En[window][:, zone].max())*E_REF_TV

    # --- Net charge and escaping electrons ------------------------------------------
    m["Q_pCum"] = charge_inside(S, nl, step_eval, q_unit)
    m["Q_final_pCum"] = charge_inside(S, nl, nl.T_sim/dt, q_unit)
    m["Q_escape_pCum"] = (screen_total(path, "e_rear", step_eval) + screen_total(path, "e_front", step_eval))*q_unit

    # --- 45° probe ---------------------------------------------------------------------
    ts = np.array(S.Probe("probe45", "Ex").getTimes())
    f = {c: np.squeeze(np.array(S.Probe("probe45", c).getData())) for c in ("Ex", "Bx", "By", "Bz")}
    w = (ts >= t_peak - 50*fs) & (ts <= t_eval)
    m["rms_Bz_kT"] = float(np.sqrt(np.mean(f["Bz"][w]**2)))*B_REF_KT
    m["rms_B_kT"] = float(np.sqrt(np.mean(f["Bx"][w]**2 + f["By"][w]**2 + f["Bz"][w]**2)))*B_REF_KT
    w20 = (ts >= t_eval - 20*fs) & (ts <= t_eval)
    m["Ex_mean_TVm"] = float(abs(f["Ex"][w20].mean()))*E_REF_TV

    # --- Temperature of the electron tail --------------------------------------------
    P = S.ParticleBinning("spectrum_e")
    pts = np.array(P.getTimesteps()); ptt = np.array(P.getTimes())
    j = nearest(ptt, t_peak + 35*fs)
    spec = np.array(P.getData(timestep=pts[j])[0]); E = np.array(P.getAxis("ekin"))*ME_MEV
    ok = (E > 1.0) & (spec > spec.max()*1e-6)
    m["T_hot_MeV"] = float("nan")
    if ok.sum() >= 5:
        slope = np.polyfit(E[ok], np.log(spec[ok]), 1)[0]
        if slope < 0:
            m["T_hot_MeV"] = -1/slope
    return m


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("runs", nargs="+")
    p.add_argument("--out", default="summary.csv")
    a = p.parse_args()
    rows = {}
    if os.path.exists(a.out):
        for r in csv.DictReader(open(a.out)):
            rows[r["run"]] = r
    for path in a.runs:
        name = os.path.basename(path.rstrip("/")).replace("vega3_sensitivity_", "")
        m = metrics(path)
        rows[name] = {"run": name, **{c: "%.6g" % m[c] for c in COLUMNS[1:]}}
        print(name + ": " + ", ".join("%s=%.4g" % (c, m[c]) for c in COLUMNS[1:]))
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS)
        w.writeheader()
        for r in rows.values():
            w.writerow(r)
