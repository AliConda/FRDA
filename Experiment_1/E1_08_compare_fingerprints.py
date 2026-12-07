r"""
E1_08_compare_fingerprints.py  -  Experiment 1, step 9: compare the fingerprints with each other.

What it does
  1. For every pair of fingerprints, takes the genes both measured and checks how well
     their signed scores agree (Spearman correlation: +1 = same direction for every gene
     in the same order, 0 = unrelated, -1 = opposite).
  2. Draws that as one grid chart.
  3. Saves the lists of genes measured in all 10 fingerprints and in all 7 human ones,
     and how many of those are LINCS genes.

Reads   Tables\fingerprints\*.csv, Raw Data\LINCS2020\geneinfo_beta.txt
Writes  Tables\E1_08_agreement_spearman.csv     (10 x 10 grid)
        Tables\E1_08_agreement_shared_genes.csv  (10 x 10: genes both measured)
        Tables\E1_08_genes_in_all10.csv, Tables\E1_08_genes_in_all7_human.csv
        Images\E1_08_agreement_grid.png

Run:  %run "F:\FRDA\Experiments\Experiment_1\Python codes\E1_08_compare_fingerprints.py"
Time: under 1 minute.
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from E1_00_settings import *  # noqa
from scipy.stats import spearmanr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

banner("E1_08  Compare fingerprints  " + stamp())
fps = {fp: pd.read_csv(FP_DIR / f"{fp}.csv").set_index("gene_id") for fp in FINGERPRINTS}
names = list(fps)
R = pd.DataFrame(index=names, columns=names, dtype=float)
N = pd.DataFrame(index=names, columns=names, dtype=float)
for a in names:
    for b in names:
        common = fps[a].index.intersection(fps[b].index)
        N.loc[a, b] = len(common)
        R.loc[a, b] = spearmanr(fps[a].loc[common, "score"], fps[b].loc[common, "score"])[0]
R.round(3).to_csv(TABLES / "E1_08_agreement_spearman.csv")
N.astype(int).to_csv(TABLES / "E1_08_agreement_shared_genes.csv")

fig, ax = plt.subplots(figsize=(8, 7))
im = ax.imshow(R.values.astype(float), cmap="RdBu_r", vmin=-0.5, vmax=0.5)
ax.set_xticks(range(len(names)))
ax.set_xticklabels(names, rotation=60, ha="right", fontsize=8)
ax.set_yticks(range(len(names)))
ax.set_yticklabels(names, fontsize=8)
for i in range(len(names)):
    for j in range(len(names)):
        ax.text(j, i, f"{R.iloc[i, j]:.2f}", ha="center", va="center", fontsize=7)
cb = fig.colorbar(im, ax=ax, shrink=0.8)
cb.set_label("agreement of gene scores (Spearman); red = same direction")
ax.set_title("How similar are the 10 FRDA fingerprints?", fontsize=11)
fig.tight_layout()
fig.savefig(IMAGES / "E1_08_agreement_grid.png", dpi=150)
plt.close(fig)

lincs = set(pd.read_csv(LINCS / "geneinfo_beta.txt", sep="\t").gene_id.astype(int))
sym = human_symbols()
all10 = set.intersection(*[set(v.index) for v in fps.values()])
all7 = set.intersection(*[set(fps[k].index) for k in HUMAN_FPS])
for name, s in [("all10", all10), ("all7_human", all7)]:
    d = pd.DataFrame({"gene_id": sorted(s)})
    d["symbol"] = sym.reindex(d.gene_id).values
    d["in_LINCS"] = d.gene_id.isin(lincs)
    d.to_csv(TABLES / f"E1_08_genes_in_{name}.csv", index=False)

banner("E1_08 finished")
print("Agreement (Spearman of scores):")
print(R.round(2).to_string())
print(f"\nGenes measured in all 10 fingerprints: {len(all10):,} (in LINCS: {len(all10 & lincs):,})")
print(f"Genes measured in all 7 human fingerprints: {len(all7):,} (in LINCS: {len(all7 & lincs):,})")
print("\nNext: E1_09_check_sets.py")
