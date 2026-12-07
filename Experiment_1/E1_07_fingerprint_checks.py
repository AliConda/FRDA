r"""
E1_07_fingerprint_checks.py  -  Experiment 1, steps 7 and 8: sanity checks and summary.

What it does
  1. FXN check: is FXN (frataxin) lower in FRDA in every fingerprint where it was measured?
  2. One p-value chart per fingerprint (healthy: flat spread + a spike near 0).
  3. One volcano chart per fingerprint (size of change vs strength).
  4. Summary table: genes tested, genes changed, up/down, how many of the fingerprint's
     genes are among the 12,328 LINCS genes (and the 978 LINCS "landmark" genes that
     LINCS measures directly).

Reads   Tables\fingerprints\*.csv, Raw Data\LINCS2020\geneinfo_beta.txt
Writes  Tables\E1_07_FXN_check.csv
        Tables\E1_07_fingerprint_summary.csv
        Images\E1_07_pvalues_<fp>.png, Images\E1_07_volcano_<fp>.png  (10 + 10 charts)

Run:  %run "F:\FRDA\Experiments\Experiment_1\Python codes\E1_07_fingerprint_checks.py"
Time: under 1 minute.
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from E1_00_settings import *  # noqa
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

banner("E1_07  Fingerprint checks  " + stamp())

lincs = pd.read_csv(LINCS / "geneinfo_beta.txt", sep="\t", dtype={"gene_id": int})
lincs_all = set(lincs.gene_id)
lincs_lm = set(lincs.loc[lincs.feature_space == "landmark", "gene_id"])
print(f"LINCS genes: {len(lincs_all):,} (landmark {len(lincs_lm):,})")

fxn_rows, summ = [], []
for fp, (gse, method, desc) in FINGERPRINTS.items():
    f = FP_DIR / f"{fp}.csv"
    if not f.exists():
        print(f"  MISSING {f.name}: run E1_05 and E1_06 first")
        continue
    d = pd.read_csv(f)
    ch = d.padj < ALPHA
    x = d[d.gene_id == FXN_ID]
    if len(x):
        lfc, padj = x.log2FoldChange.iloc[0], x.padj.iloc[0]
        verdict = "PASS (lower in FRDA)" if (lfc < 0 and padj < ALPHA) else (
                  "lower but not significant" if lfc < 0 else "FAIL (not lower)")
    else:
        lfc, padj, verdict = np.nan, np.nan, "not measured (not on chip or filtered out)"
    fxn_rows.append({"fingerprint": fp, "dataset": gse, "FXN_log2FC": lfc, "FXN_padj": padj, "verdict": verdict})
    genes = set(d.gene_id)
    summ.append({"fingerprint": fp, "dataset": gse, "description": desc, "method": method,
                 "genes_tested": len(d), "changed_padj<0.05": int(ch.sum()),
                 "up": int((ch & (d.log2FoldChange > 0)).sum()), "down": int((ch & (d.log2FoldChange < 0)).sum()),
                 "genes_in_LINCS_12328": len(genes & lincs_all), "genes_in_LINCS_landmark_978": len(genes & lincs_lm),
                 "changed_genes_in_LINCS": len(set(d.gene_id[ch]) & lincs_all)})

    # p-value chart
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.hist(d.pvalue.dropna(), bins=50, color="#5D6D7E", edgecolor="white")
    ax.set_xlabel("p-value")
    ax.set_ylabel("number of genes")
    ax.set_title(f"{fp}: p-values ({len(d):,} genes)", fontsize=11)
    for sp in ["top", "right"]:
        ax.spines[sp].set_visible(False)
    fig.tight_layout()
    fig.savefig(IMAGES / f"E1_07_pvalues_{fp}.png", dpi=150)
    plt.close(fig)

    # volcano chart
    yv = -np.log10(d.pvalue.clip(lower=1e-300))
    fig, ax = plt.subplots(figsize=(6.5, 5))
    col = np.where(~ch, "#BFC9CA", np.where(d.log2FoldChange > 0, "#C0392B", "#2E86C1"))
    ax.scatter(d.log2FoldChange, yv, s=5, c=col, alpha=0.7, linewidths=0)
    if len(x):
        ax.scatter(x.log2FoldChange, -np.log10(x.pvalue.clip(lower=1e-300)), s=40, facecolor="none", edgecolor="black")
        ax.annotate("FXN", (x.log2FoldChange.iloc[0], -np.log10(max(x.pvalue.iloc[0], 1e-300))),
                    xytext=(6, 4), textcoords="offset points", fontsize=9)
    ax.axvline(0, color="#888", lw=0.6)
    ax.set_xlabel("change in FRDA (log2 fold change; +1 = doubled, -1 = halved)")
    ax.set_ylabel("strength (-log10 p-value)")
    ax.set_title(f"{fp}: red = up in FRDA, blue = down (adj. p < {ALPHA})", fontsize=10)
    for sp in ["top", "right"]:
        ax.spines[sp].set_visible(False)
    fig.tight_layout()
    fig.savefig(IMAGES / f"E1_07_volcano_{fp}.png", dpi=150)
    plt.close(fig)

F = pd.DataFrame(fxn_rows)
F.to_csv(TABLES / "E1_07_FXN_check.csv", index=False)
S = pd.DataFrame(summ)
S.to_csv(TABLES / "E1_07_fingerprint_summary.csv", index=False)
banner("E1_07 finished")
print("FXN check:")
print(F.to_string(index=False))
print("\nSummary:")
print(S.drop(columns=["description", "method"]).to_string(index=False))
if (F.verdict.str.startswith("FAIL")).any():
    print("\nSTOP: FXN is not lower in at least one fingerprint. Send this output to Claude.")
print("\nNext: E1_08_compare_fingerprints.py")
