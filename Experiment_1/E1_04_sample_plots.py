r"""
E1_04_sample_plots.py  -  Experiment 1, step 4: look at the samples before testing.

What it does
  For each of the 10 sample sets (one per fingerprint) it draws ONE chart where each
  dot is a sample and similar samples sit close together (PCA on the 2,000 most
  variable genes). Colour = group. It also flags any sample that sits far from all
  the others (more than 4 times the typical distance of a sample from the middle of its own group).

  Sets: heart; sensory / neural crest / motor neurons; skin; blood (kept samples,
  carriers shown in grey); muscle (EPO samples shown in orange); mouse heart /
  cerebellum / DRG (all mouse groups shown).

Reads   Tables\E1_03_clean\*.csv.gz, Tables\E1_01_samples_*.csv
Writes  Images\E1_04_pca_<set>.png             (10 charts)
        Tables\E1_04_pca_samples.csv           (PC1/PC2 and outlier flag per sample)

Run:  %run "F:\FRDA\Experiments\Experiment_1\Python codes\E1_04_sample_plots.py"
Time: about 1 minute.
Check: open the charts. Send Claude any chart where FRDA and control are fully mixed,
       or where a sample is flagged as an outlier.
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from E1_00_settings import *  # noqa
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

banner("E1_04  Sample plots (PCA)  " + stamp())

COLOURS = {"FRDA": "#C0392B", "control": "#2E86C1", "carrier": "#9E9E9E", "FRDA_EPO": "#E67E22",
           "TG_Dox": "#C0392B", "TG_ND": "#2E86C1", "WT_Dox": "#7FB3D5", "TG_DoxR": "#E67E22"}
LABELS = {"TG_Dox": "knockdown + Dox (frataxin off)", "TG_ND": "knockdown, no Dox",
          "WT_Dox": "normal mouse + Dox", "TG_DoxR": "rescue (Dox stopped)",
          "FRDA_EPO": "FRDA after EPO", "control": "control / corrected"}


def mat(gse):
    return pd.read_csv(CLEAN / f"{gse}_matrix.csv.gz", index_col=0)


def sh(gse):
    return pd.read_csv(TABLES / f"E1_01_samples_{gse}.csv")


def log_cpm(counts):
    lib = counts.sum(axis=0)
    cpm = counts / lib * 1e6
    keep = cpm.mean(axis=1) > 1
    return np.log2(cpm[keep] + 1)


sets = []
m, s = mat("GSE305638"), sh("GSE305638")
sets.append(("fp01_heart", log_cpm(m[s["sample"]]), s, "condition", "iPSC heart cells (GSE305638)"))
m, s = mat("GSE319887"), sh("GSE319887")
for fp, ct in [("fp02_sensory", "sensory"), ("fp03_neuralcrest", "neuralcrest"), ("fp04_motor", "motor")]:
    ss = s[s.cell_type == ct]
    sets.append((fp, log_cpm(m[ss["sample"]]), ss, "condition", f"iPSC {ct} cells (GSE319887)"))
m, s = mat("GSE104288"), sh("GSE104288")
sets.append(("fp05_skin", log_cpm(m[s["sample"]]), s, "condition", "skin fibroblasts (GSE104288)"))
m, s = mat("GSE102008"), sh("GSE102008")
ss = s[s["use"]]
sets.append(("fp06_blood", m[ss["sample"]], ss, "condition", "whole blood, kept samples (GSE102008)"))
m, s = mat("GSE226646"), sh("GSE226646")
sets.append(("fp07_muscle", log_cpm(m[s["sample"]]), s, "condition", "muscle (GSE226646)"))
m, s = mat("GSE98790"), sh("GSE98790")
for fp, tissue in MOUSE_TISSUES.items():
    ss = s[s.tissue == tissue]
    sets.append((fp, m[ss["sample"]], ss, "group", f"mouse {tissue} (GSE98790), all groups"))

rows = []
for fp, Y, S, col, title in sets:
    S = S.set_index("sample").loc[Y.columns]
    top = Y.var(axis=1).sort_values(ascending=False).index[:2000]
    X = Y.loc[top].T.values
    X = X - X.mean(axis=0)
    U, D, Vt = np.linalg.svd(X, full_matrices=False)
    pcs = U[:, :2] * D[:2]
    var = D ** 2 / (D ** 2).sum() * 100
    # distance of each sample from the middle of ITS OWN group (so a real FRDA-vs-control
    # split is not flagged); flag if more than 4x the typical within-group distance
    grp_med = S.assign(i=range(len(S))).groupby(col)["i"].apply(lambda ix: np.median(pcs[list(ix)], axis=0))
    centre = np.vstack([grp_med[g] for g in S[col]])
    dist = np.sqrt(((pcs - centre) ** 2).sum(axis=1))
    out = dist > 4 * np.median(dist)
    fig, ax = plt.subplots(figsize=(6.5, 5))
    for grp in S[col].unique():
        k = (S[col] == grp).values
        ax.scatter(pcs[k, 0], pcs[k, 1], s=28 if len(S) > 100 else 60, alpha=0.8,
                   color=COLOURS.get(grp, "#555555"), label=f"{LABELS.get(grp, grp)} (n={k.sum()})",
                   edgecolor="white", linewidth=0.5)
    for i in np.where(out)[0]:
        ax.annotate(Y.columns[i], (pcs[i, 0], pcs[i, 1]), fontsize=7)
    ax.set_xlabel(f"PC1 ({var[0]:.1f}% of variation)")
    ax.set_ylabel(f"PC2 ({var[1]:.1f}% of variation)")
    ax.set_title(title, fontsize=11)
    ax.legend(fontsize=8, frameon=False)
    for sp in ["top", "right"]:
        ax.spines[sp].set_visible(False)
    fig.tight_layout()
    fig.savefig(IMAGES / f"E1_04_pca_{fp}.png", dpi=150)
    plt.close(fig)
    for i, smp in enumerate(Y.columns):
        rows.append({"set": fp, "sample": smp, "group": S[col].iloc[i], "PC1": pcs[i, 0], "PC2": pcs[i, 1],
                     "outlier": bool(out[i])})
    print(f"  {fp}: {Y.shape[1]} samples, PC1 {var[0]:.1f}%, PC2 {var[1]:.1f}%, outliers flagged: {int(out.sum())}")

R = pd.DataFrame(rows)
R.to_csv(TABLES / "E1_04_pca_samples.csv", index=False)
banner("E1_04 finished")
if R.outlier.any():
    print("Samples flagged as far from the rest (NOT removed, just flagged):")
    print(R[R.outlier][["set", "sample", "group"]].to_string(index=False))
else:
    print("No sample flagged.")
print("\nOpen the 10 charts in Images. Next: E1_05_compare_rnaseq.py")
