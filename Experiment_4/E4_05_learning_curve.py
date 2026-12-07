r"""
E4_05_learning_curve.py  -  Experiment 4, step 5 (PART 2): do blood genes predict severity,
and how many patients would they need?

In ML terms: regression, target = functional stage (FDS, 1-6), rows = patients (E4_04 cohort).
Models (E4_00 section 4), all scored on the same patients:
  A    linear regression on age + shorter GAA
  B    linear regression on age + shorter GAA + age of onset (onset + age = disease duration)
  G    ridge regression on genes only
  A+G  A first; then ridge on genes predicts what A got wrong (its leftovers); prediction = A + that
  B+G  the same on top of B
Gene handling, done INSIDE each training fold only (no leakage): standardise each gene on the
training patients, keep the N_TOP_GENES most variable, ridge strength chosen by RidgeCV
(leave-one-out inside the training fold).
Extra check "G_age": the same gene model predicting AGE. If genes predict age well, a gene model
of severity can look good just by reading age off the blood.

Learning curve: for each size n in SIZES, draw n patients at random (N_REPEATS times), run
N_FOLDS-fold cross-validation inside those n, and score the out-of-fold predictions:
  R2 (share of FDS spread explained; 0 = no better than the mean), Spearman, MAE (stage units).
At n = "all" every repeat uses all patients; repeats then differ only in how folds are cut.

Gene "gain" = R2(A+G) - R2(A), and R2(B+G) - R2(B), per repeat (same patients, same folds).

Rough extrapolation (curve y = a - b * n^(-c), fitted to the mean at each n):
  1. genes only (G): how many patients until G matches the clinical model A at full size;
  2. gain (A+G minus A): how many patients until genes add GAIN_TARGET R2.
If the fitted ceiling a never reaches the target, the answer is "not reached on this trend".
This is a rough guide only: it projects 7 points far beyond the data.

Writes  Tables\E4_05_runs.csv            every repeat x size x model
        Tables\E4_05_summary.csv         mean and SD per size x model
        Tables\E4_05_gain.csv            gene gain per size (mean, SD, share of repeats > 0)
        Tables\E4_05_extrapolation.csv   fitted curves and the n needed
        Images\E4_05_learning_curve.png  R2 vs number of patients, 5 models
        Images\E4_05_gene_gain.png       what genes add over the clinical models, vs n
        Images\E4_05_extrapolation.png   genes-only curve projected forward

Run:  %run "F:\FRDA\Experiments\Experiment_4\Python codes\E4_05_learning_curve.py"
Time: a few minutes (CPU only).
"""
import sys
import time
import importlib
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import E4_00_settings as S
importlib.reload(S)
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit
from scipy.stats import spearmanr
from sklearn.linear_model import LinearRegression, RidgeCV
from sklearn.model_selection import KFold
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

t0 = time.time()
coh = pd.read_csv(S.TABLES / "E4_04_cohort.csv")
z = np.load(S.DATA4 / "blood_genes.npz", allow_pickle=True)
assert list(z["gsm"]) == list(coh.gsm), "gene table and cohort are out of step: re-run E4_04"
G = z["X"].astype(np.float64)
y = coh.fds.values.astype(float)
age = coh.age.values.astype(float)
CLIN = {"A": coh[["age", "gaa_short"]].values.astype(float),
        "B": coh[["age", "gaa_short", "onset"]].values.astype(float)}
N = len(y)
S.say("Patients: %d | genes: %d | sizes: %s | repeats: %d | folds: %d"
      % (N, G.shape[1], S.SIZES, S.N_REPEATS, S.N_FOLDS))


def gene_block(tr, te):
    mu = G[tr].mean(0)
    sd = G[tr].std(0)
    top = np.argsort(-sd)[:S.N_TOP_GENES]
    sd = np.where(sd[top] > 0, sd[top], 1.0)
    return (G[tr][:, top] - mu[top]) / sd, (G[te][:, top] - mu[top]) / sd


def ridge(Xtr, ytr, Xte):
    return RidgeCV(alphas=S.RIDGE_ALPHAS).fit(Xtr, ytr).predict(Xte)


def scores(obs, pred):
    r2 = 1 - np.sum((obs - pred) ** 2) / np.sum((obs - obs.mean()) ** 2)
    return r2, spearmanr(obs, pred).correlation, np.mean(np.abs(obs - pred))


rows = []
for si, size in enumerate(S.SIZES):
    n = N if size == "all" else int(size)
    if n > N:
        S.say("  size %d is above the %d patients available: skipped" % (n, N)); continue
    for rep in range(S.N_REPEATS):
        seed = S.SEED + 1000 * si + rep
        rng = np.random.default_rng(seed)
        idx = np.sort(rng.choice(N, n, replace=False)) if n < N else np.arange(N)
        pred = {m: np.zeros(n) for m in S.MODELS + ["G_age"]}
        for tr_i, te_i in KFold(S.N_FOLDS, shuffle=True, random_state=seed).split(idx):
            tr, te = idx[tr_i], idx[te_i]
            gtr, gte = gene_block(tr, te)
            pred["G"][te_i] = ridge(gtr, y[tr], gte)
            pred["G_age"][te_i] = ridge(gtr, age[tr], gte)
            for m in ("A", "B"):
                lm = LinearRegression().fit(CLIN[m][tr], y[tr])
                base_tr, base_te = lm.predict(CLIN[m][tr]), lm.predict(CLIN[m][te])
                pred[m][te_i] = base_te
                pred[m + "+G"][te_i] = base_te + ridge(gtr, y[tr] - base_tr, gte)
        for m, p in pred.items():
            obs = age[idx] if m == "G_age" else y[idx]
            r2, rho, mae = scores(obs, p)
            rows.append(dict(size=n, repeat=rep, model=m, r2=r2, spearman=rho, mae=mae))
    last = pd.DataFrame(rows)
    last = last[last["size"] == n].groupby("model").r2.mean()
    S.say("  n=%3d done (%.0f s): mean R2  A %.3f  B %.3f  G %.3f  A+G %.3f  B+G %.3f  | genes->age %.3f"
          % (n, time.time() - t0, last["A"], last["B"], last["G"], last["A+G"], last["B+G"], last["G_age"]))

runs = pd.DataFrame(rows)
runs.to_csv(S.TABLES / "E4_05_runs.csv", index=False)
summ = runs.groupby(["size", "model"]).agg(r2_mean=("r2", "mean"), r2_sd=("r2", "std"),
                                           spearman_mean=("spearman", "mean"), mae_mean=("mae", "mean"),
                                           repeats=("r2", "size")).reset_index()
summ.to_csv(S.TABLES / "E4_05_summary.csv", index=False)

wide = runs.pivot_table(index=["size", "repeat"], columns="model", values="r2")
gain_rows = []
for base in ("A", "B"):
    d = (wide[base + "+G"] - wide[base]).groupby(level=0)
    for n_, v in d:
        gain_rows.append(dict(size=n_, comparison="%s+G minus %s" % (base, base), gain_mean=v.mean(),
                              gain_sd=v.std(), share_repeats_gain_above_0=(v > 0).mean(),
                              share_repeats_gain_above_target=(v >= S.GAIN_TARGET).mean()))
gain = pd.DataFrame(gain_rows)
gain.to_csv(S.TABLES / "E4_05_gain.csv", index=False)

# ---------------------------------------------------------------------------
# Rough extrapolation
# ---------------------------------------------------------------------------
def curve(n, a, b, c):
    return a - b * np.power(n, -c)


def fit_and_solve(ns, ys, target, label):
    out = dict(curve=label, target=target, points=len(ns))
    try:
        p, _ = curve_fit(curve, ns, ys, p0=[max(ys) + 0.05, 1.0, 0.5],
                         bounds=([-1, 0, 0.01], [1, 1e4, 3]), maxfev=20000)
        a, b, c = p
        out.update(a_ceiling=a, b=b, c=c)
        out["warning"] = ("ceiling hit the upper limit (R2 = 1): the curve is not pinned down by the data, "
                          "so the n below is very rough" if a > 0.99 else "")
        if a <= target:
            out["n_needed"] = "not reached on this trend (ceiling %.3f)" % a
        else:
            nn = (b / (a - target)) ** (1 / c)
            out["n_needed"] = int(np.ceil(nn))
    except Exception as e:
        out["n_needed"] = "fit failed: %s" % e
    return out


ns = np.array(sorted(summ["size"].unique()), dtype=float)
mean = summ.pivot(index="size", columns="model", values="r2_mean").loc[ns]
full_A = float(mean["A"].iloc[-1])
ext = [fit_and_solve(ns, mean["G"].values, full_A, "genes only (G) reaches clinical A at full size"),
       fit_and_solve(ns, (mean["A+G"] - mean["A"]).values, S.GAIN_TARGET,
                     "genes add %.2f R2 over A" % S.GAIN_TARGET),
       fit_and_solve(ns, (mean["B+G"] - mean["B"]).values, S.GAIN_TARGET,
                     "genes add %.2f R2 over B" % S.GAIN_TARGET)]
ext = pd.DataFrame(ext)
ext.to_csv(S.TABLES / "E4_05_extrapolation.csv", index=False)

# ---------------------------------------------------------------------------
# Figures (one idea each)
# ---------------------------------------------------------------------------
COL = {"A": "#257de0", "B": "#f47230", "G": "#00b894", "A+G": "#f2a600", "B+G": "#ee7fac"}
NAME = {"A": "A: age + GAA", "B": "B: age + GAA + onset", "G": "G: genes only",
        "A+G": "A + genes", "B+G": "B + genes"}


def tidy(ax):
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.grid(color="#e6e6e6", lw=0.6); ax.set_axisbelow(True)


fig, ax = plt.subplots(figsize=(8, 5))
for m in S.MODELS:
    d = summ[summ.model == m].sort_values("size")
    ax.errorbar(d["size"], d.r2_mean, yerr=d.r2_sd, color=COL[m], lw=2, marker="o", ms=5,
                capsize=3, label=NAME[m])
ax.axhline(0, color="#666666", lw=0.8)
ax.set_xlabel("number of FRDA patients used (random draws from GSE102008)")
ax.set_ylabel("R2 on held-out patients (mean +/- SD over repeats)")
ax.set_title("Predicting functional stage from blood: more patients vs model", fontsize=10)
tidy(ax); ax.legend(fontsize=8, frameon=False, loc="lower right")
fig.tight_layout(); fig.savefig(S.IMAGES / "E4_05_learning_curve.png", dpi=200); plt.close(fig)

fig, ax = plt.subplots(figsize=(8, 5))
for base, col in (("A", COL["A"]), ("B", COL["B"])):
    d = gain[gain["comparison"].str.startswith(base + "+G")].sort_values("size")
    ax.errorbar(d["size"], d.gain_mean, yerr=d.gain_sd, color=col, lw=2, marker="o", ms=5, capsize=3,
                label="genes added to %s" % NAME[base])
ax.axhline(0, color="#666666", lw=0.8)
ax.axhline(S.GAIN_TARGET, color="#666666", lw=0.8, ls="--")
ax.text(ns.min(), S.GAIN_TARGET + 0.004, "target gain %.2f" % S.GAIN_TARGET, fontsize=8, color="#666666")
ax.set_xlabel("number of FRDA patients used")
ax.set_ylabel("change in R2 when genes are added (mean +/- SD)")
ax.set_title("What blood genes add on top of the clinical facts", fontsize=10)
tidy(ax); ax.legend(fontsize=8, frameon=False)
fig.tight_layout(); fig.savefig(S.IMAGES / "E4_05_gene_gain.png", dpi=200); plt.close(fig)

fig, ax = plt.subplots(figsize=(8, 5))
ax.plot(ns, mean["G"].values, "o", color=COL["G"], ms=6, label="genes only (G): measured")
r = ext.iloc[0]
if "a_ceiling" in r and pd.notna(r.get("a_ceiling")):
    xx = np.linspace(ns.min(), 3000, 300)
    ax.plot(xx, curve(xx, r.a_ceiling, r.b, r.c), "--", color=COL["G"], lw=2, label="fitted curve, projected")
ax.axhline(full_A, color=COL["A"], lw=2, label="clinical model A with all %d patients" % N)
ax.axvline(N, color="#666666", lw=0.8, ls=":")
ax.text(N + 20, ax.get_ylim()[0] + 0.02, "patients available: %d" % N, fontsize=8, color="#666666")
ax.set_xlabel("number of FRDA patients")
ax.set_ylabel("R2 on held-out patients")
ax.set_title("ROUGH projection (7 points, far beyond the data):\nwhen would genes alone match age + GAA?", fontsize=10)
tidy(ax); ax.legend(fontsize=8, frameon=False, loc="lower right")
fig.tight_layout(); fig.savefig(S.IMAGES / "E4_05_extrapolation.png", dpi=200); plt.close(fig)

S.say("\nMean R2 by size (rows) and model (columns):")
S.say(summ.pivot(index="size", columns="model", values="r2_mean").round(3).to_string())
S.say("\nGene gain:")
S.say(gain.round(3).to_string(index=False))
S.say("\nRough extrapolation:")
S.say(ext.to_string(index=False))
S.say("\nTime: %.1f min. Written: Tables\\E4_05_*.csv, Images\\E4_05_*.png" % ((time.time() - t0) / 60))
