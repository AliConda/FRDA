r"""
E4_06_external_check.py  -  Experiment 4, step 6 (PART 2): a rough outside check on GSE11204.

Train on ALL GSE102008 cohort patients (E4_04), then predict the 28 FRDA children of GSE11204
(different lab, different chip, different severity score) and ask: does the predicted severity
rise with their ataxia score (ICARS)? Spearman correlation, n = 28.
Models: A, B, G, A+G, B+G, as in E4_05 (the children have age, onset and both GAA numbers).

Why "rough": GSE11204 is a two-colour chip read against a reference RNA, GSE102008 a one-colour
Illumina chip. To put them on one scale, each gene is standardised WITHIN each dataset (GSE102008
on its patients, GSE11204 on its 28 children). Only genes measured in both are used. The children
are 9-17 years old; most GSE102008 patients are older. FDS and ICARS measure different things.
So a weak result here does not prove the genes fail; a strong one would be encouraging.
For comparison the script also gives ICARS vs age, GAA and onset in the children directly, and
how much each prediction simply follows the child's age (spearman_vs_child_age).

Writes  Tables\E4_06_external_predictions.csv  one row per child
        Tables\E4_06_external_result.csv       Spearman and p per model
        Images\E4_06_external_genes_vs_ICARS.png

Run:  %run "F:\FRDA\Experiments\Experiment_4\Python codes\E4_06_external_check.py"
Time: under a minute.
"""
import sys
import importlib
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import E4_00_settings as S
importlib.reload(S)
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.linear_model import LinearRegression, RidgeCV
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

coh = pd.read_csv(S.TABLES / "E4_04_cohort.csv")
kid = pd.read_csv(S.TABLES / "E4_04_gse11204_children.csv")
zb = np.load(S.DATA4 / "blood_genes.npz", allow_pickle=True)
zk = np.load(S.DATA4 / "gse11204_genes.npz", allow_pickle=True)
assert list(zb["gsm"]) == list(coh.gsm) and list(zk["gsm"]) == list(kid.gsm), "re-run E4_04"

shared, ib, ik = np.intersect1d(zb["genes"], zk["genes"], return_indices=True)
Xb = zb["X"][:, ib].astype(float)
Xk = zk["X"][:, ik].astype(float)


def zscore(X):
    sd = X.std(0)
    return (X - X.mean(0)) / np.where(sd > 0, sd, 1.0)


Xb, Xk = zscore(Xb), zscore(Xk)
top = np.argsort(-zb["X"][:, ib].std(0))[:S.N_TOP_GENES]     # most variable in GSE102008 (training set only)
Xb, Xk = Xb[:, top], Xk[:, top]
S.say("Genes in both datasets: %d; used (most variable in GSE102008): %d" % (len(shared), Xb.shape[1]))

y = coh.fds.values.astype(float)
pred = pd.DataFrame({"gsm": kid.gsm, "id": kid.id, "age": kid.age, "gaa_short": kid.gaa_short,
                     "onset": kid.onset, "ICARS": kid.ICARS})
rg = RidgeCV(alphas=S.RIDGE_ALPHAS).fit(Xb, y)
pred["pred_G"] = rg.predict(Xk)
for m, cols in (("A", ["age", "gaa_short"]), ("B", ["age", "gaa_short", "onset"])):
    lm = LinearRegression().fit(coh[cols].values, y)
    base_b, base_k = lm.predict(coh[cols].values), lm.predict(kid[cols].values)
    pred["pred_" + m] = base_k
    pred["pred_%s+G" % m] = base_k + RidgeCV(alphas=S.RIDGE_ALPHAS).fit(Xb, y - base_b).predict(Xk)
pred.to_csv(S.TABLES / "E4_06_external_predictions.csv", index=False)

res = []
for col, what in (("pred_A", "model A (age + GAA), trained on GSE102008"),
                  ("pred_B", "model B (age + GAA + onset), trained on GSE102008"),
                  ("pred_G", "model G (genes only), trained on GSE102008"),
                  ("pred_A+G", "model A + genes, trained on GSE102008"),
                  ("pred_B+G", "model B + genes, trained on GSE102008"),
                  ("age", "for comparison: the child's age itself"),
                  ("gaa_short", "for comparison: the child's shorter GAA itself"),
                  ("onset", "for comparison: the child's age of onset itself")):
    r = spearmanr(pred[col], pred.ICARS)
    ra = spearmanr(pred[col], pred.age).correlation if col != "age" else 1.0
    res.append(dict(predictor=what, column=col, children=len(pred), spearman_vs_ICARS=r.correlation,
                    p_value=r.pvalue, spearman_vs_child_age=ra))
res = pd.DataFrame(res)
res.to_csv(S.TABLES / "E4_06_external_result.csv", index=False)
S.say("Ridge strength chosen for genes-only model: %g" % rg.alpha_)
S.say("GSE102008 ages %g-%g; GSE11204 children ages %g-%g" % (coh.age.min(), coh.age.max(), kid.age.min(), kid.age.max()))
S.say(res.round(3).to_string(index=False))

fig, ax = plt.subplots(figsize=(6.5, 5))
ax.scatter(pred.ICARS, pred.pred_G, s=40, color="#00b894", edgecolor="white", linewidth=1)
r = res.set_index("column").loc["pred_G"]
ax.set_xlabel("ICARS (ataxia score) of the GSE11204 child; higher = worse")
ax.set_ylabel("severity predicted from blood genes (model G, FDS units)")
ax.set_title("Outside check: genes-only model on 28 FRDA children\nSpearman %.2f, p = %.2g" %
             (r.spearman_vs_ICARS, r.p_value), fontsize=10)
for sp in ("top", "right"):
    ax.spines[sp].set_visible(False)
ax.grid(color="#e6e6e6", lw=0.6); ax.set_axisbelow(True)
fig.tight_layout(); fig.savefig(S.IMAGES / "E4_06_external_genes_vs_ICARS.png", dpi=200); plt.close(fig)
S.say("Written: Tables\\E4_06_external_predictions.csv, E4_06_external_result.csv; Images\\E4_06_external_genes_vs_ICARS.png")
