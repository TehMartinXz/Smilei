"""
Compare each sensitivity run with its reference and write the results.

Usage:  python3 sensitivity-compare.py <summary.csv> --baseline <run> [--seed <run>]
                [--order N] [--table out.csv] [--report out.txt] [--plot out.png]
        (normally called by sensitivity.sh)

Reference of each run: the baseline, except
  a0_7.8_preplasma -> a0_7.8   (the MULTI-fs pre-plasma was computed for a0 = 7.8)
  base <-> base_order4         (numerical check: the other order compared with the baseline)
Noise level: the change produced only by another random seed. A change is called
significant when |change| > max(5 %, 2 x the seed change) for that metric.
"""
import argparse, csv, math
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

METRICS = [("E_sheath_TVm", "Sheath field"), ("Q_pCum", "Net charge in the target"),
           ("Q_escape_pCum", "Charge escaping (planes)"), ("Q_final_pCum", "Net charge at the end"),
           ("eta_abs", "Absorption"), ("rms_Bz_kT", "RMS(Bz) at the 45° probe"),
           ("rms_B_kT", "RMS(|B|) at the probe"), ("Ex_mean_TVm", "|<Ex>| at the probe"),
           ("T_hot_MeV", "Electron tail temperature")]
SPECIAL_REF = {"a0_7.8_preplasma": "a0_7.8"}

p = argparse.ArgumentParser()
p.add_argument("summary")
p.add_argument("--baseline", default="base")
p.add_argument("--seed", default="base_seed")
p.add_argument("--order", default="?")
p.add_argument("--table", default="sensitivity.csv")
p.add_argument("--report", default="REPORT.txt")
p.add_argument("--plot", default="sensitivity.png")
a = p.parse_args()

rows = {r["run"]: r for r in csv.DictReader(open(a.summary))}
if a.baseline not in rows:
    raise SystemExit(f"No run called '{a.baseline}' in {a.summary}")
# Numerical check: the order-2 and order-4 baselines are compared with each other
if a.baseline == "base":
    SPECIAL_REF["base_order4"] = "base"
elif a.baseline == "base_order4":
    SPECIAL_REF["base"] = "base_order4"

def val(run, m):
    try:
        return float(rows[run][m])
    except (KeyError, ValueError):
        return float("nan")

def change(run, m, ref):
    b, v = val(ref, m), val(run, m)
    return 100*(v - b)/abs(b) if b and not (math.isnan(b) or math.isnan(v)) else float("nan")

def ref_of(run):
    r = SPECIAL_REF.get(run, a.baseline)
    return r if r in rows and r != run else None

noise = {m: abs(change(a.seed, m, a.baseline)) if a.seed in rows else float("nan") for m, _ in METRICS}
threshold = {m: max(5.0, 2*noise[m]) if not math.isnan(noise[m]) else 5.0 for m, _ in METRICS}
runs = [r for r in rows if r not in (a.baseline, a.seed) and ref_of(r)]

# --- Table -------------------------------------------------------------------------
with open(a.table, "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["run", "reference"] + [m for m, _ in METRICS] + ["energy_error"])
    w.writerow([a.baseline + " (values)", ""] + [rows[a.baseline][m] for m, _ in METRICS]
               + [rows[a.baseline]["energy_error"]])
    w.writerow(["significance threshold [%]", ""] + ["%.1f" % threshold[m] for m, _ in METRICS] + [""])
    for r in runs:
        w.writerow([r, ref_of(r)] + ["%+.1f" % change(r, m, ref_of(r)) for m, _ in METRICS]
                   + [rows[r]["energy_error"]])

# --- Text report ---------------------------------------------------------------------
L = []
L.append("SENSITIVITY OF THE VEGA-3 EMP SOURCE TO THE INPUT VALUES")
L.append("=" * 70)
L.append(f"Baseline: {a.baseline}   (interpolation order {a.order})")
err = {r: float(rows[r]["energy_error"]) for r in rows}
L.append("Energy error |Ubal/Utot| (should be < 0.05): " +
         ", ".join(f"{r} {err[r]:.3f}" for r in rows))
if a.seed in rows:
    L.append("Noise (change with another random seed): " +
             ", ".join(f"{m} {noise[m]:.1f}%" for m, _ in METRICS))
else:
    L.append("No seed run: significance threshold fixed at 5 %")
L.append("")
L.append("Baseline values: " + ", ".join(f"{m}={val(a.baseline, m):.4g}" for m, _ in METRICS))
L.append("")
for r in runs:
    ref = ref_of(r)
    sig = [(t, change(r, m, ref)) for m, t in METRICS
           if not math.isnan(change(r, m, ref)) and abs(change(r, m, ref)) > threshold[m]]
    L.append(f"{r}  (vs {ref}):")
    if sig:
        for t, c in sorted(sig, key=lambda x: -abs(x[1])):
            L.append(f"    {t:<30} {c:+7.1f} %")
    else:
        L.append("    no significant change")
L.append("")
L.append("Significant = |change| > max(5 %, 2 x seed change). Full numbers: " + a.table)
open(a.report, "w").write("\n".join(L) + "\n")
print("\n".join(L))

# --- Figure: one panel per metric, one dot per run ---------------------------------------
INK, SOFT, OUT, IN = "#1f2328", "#6e7781", "#c2410c", "#57606a"
n, cols = len(METRICS), 3
nrow = math.ceil(n/cols)
fig, axs = plt.subplots(nrow, cols, figsize=(4.2*cols, 0.36*len(runs)*nrow + 1.4*nrow),
                        sharey=True, squeeze=False)
ypos = list(range(len(runs)))[::-1]
labels = [r if ref_of(r) == a.baseline else f"{r} (vs {ref_of(r)})" for r in runs]
for k, (m, title) in enumerate(METRICS):
    ax = axs[k//cols][k % cols]
    ax.axvspan(-threshold[m], threshold[m], color="#d0d7de", alpha=0.6, lw=0)
    ax.axvline(0, color=SOFT, lw=0.8)
    for y, r in zip(ypos, runs):
        c = change(r, m, ref_of(r))
        if math.isnan(c):
            continue
        col = OUT if abs(c) > threshold[m] else IN
        ax.plot([0, c], [y, y], color=col, lw=1.5, solid_capstyle="round")
        ax.plot(c, y, "o", color=col, ms=6, mec="white", mew=1.5)
    ax.set_title(title, fontsize=9, color=INK, loc="left")
    ax.tick_params(colors=SOFT, labelsize=8)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color(SOFT)
    ax.set_xlabel("change [%]", fontsize=8, color=SOFT)
    ax.grid(axis="x", color="#eaeef2", lw=0.6)
    ax.set_yticks(ypos); ax.set_yticklabels(labels, fontsize=8, color=INK)
for k in range(n, nrow*cols):
    axs[k//cols][k % cols].axis("off")
fig.suptitle(f"Sensitivity of the EMP source (baseline: {a.baseline}, order {a.order}; "
             "grey band = noise threshold, orange = significant)", fontsize=10, color=INK, x=0.01, ha="left")
plt.tight_layout()
plt.savefig(a.plot, dpi=150)
print(f"Table: {a.table}\nFigure: {a.plot}\nReport: {a.report}")
