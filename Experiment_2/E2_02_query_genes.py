r"""
E2_02_query_genes.py  -  Experiment 2, step 2: cut each fingerprint down to LINCS genes.

What it does
  1. Reads each of the 10 Experiment 1 fingerprints (all on NCBI human Gene IDs; the 3 mouse
     ones were already moved to human genes in Experiment 1). Genes flagged as Dox side-effects
     (column dox_flag, mouse only) are dropped.
  2. Keeps only genes that LINCS has, and marks each as landmark (measured) / best inferred / inferred.
  3. Builds the two QUERY LISTS per fingerprint for the CMap-style score:
       UP list   = up to 150 genes with padj < 0.05 and the highest positive scores (FRDA higher)
       DOWN list = up to 150 genes with padj < 0.05 and the most negative scores (FRDA lower)
     using only BING genes (landmark + best inferred). A list with fewer than 10 genes is marked
     too small and that fingerprint gets no CMap-style score.
  4. Saves the full score vectors on LINCS genes (used for the correlation scores in E2_04).

Reads   Experiment_1\Tables\fingerprints\*.csv, Raw Data\LINCS2020\geneinfo_beta.txt
Writes  Tables\E2_02_query_genes.csv          (every query gene: fingerprint, up/down, rank, gene, score)
        Tables\E2_02_query_summary.csv        (counts per fingerprint)
        Tables\E2_02_fingerprint_vectors.csv  (gene x fingerprint scores, LINCS genes only)
        Images\E2_02_query_sizes.png

Run:  %run "F:\FRDA\Experiments\Experiment_2\Python codes\E2_02_query_genes.py"
Time: under 1 minute.
"""
import sys
import importlib
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import E2_00_settings
importlib.reload(E2_00_settings)
from E2_00_settings import *  # noqa
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

banner("E2_02  Fingerprints -> LINCS genes and query lists  " + stamp())
gi = read_geneinfo().set_index("gene_id")
space = gi["feature_space"]
labels = trust_labels()

query_rows, summary, vectors = [], [], {}
for fp in FINGERPRINTS:
    d = pd.read_csv(E1_FP / f"{fp}.csv")
    n_all = len(d)
    n_dox = 0
    if "dox_flag" in d.columns:
        dox = d["dox_flag"].astype(str).str.lower() == "true"
        n_dox = int(dox.sum())
        d = d[~dox]
    d = d.dropna(subset=["score"])
    d["gene_id"] = d["gene_id"].astype(int)
    d = d[d["gene_id"].isin(space.index)].copy()
    d["feature_space"] = space.reindex(d["gene_id"]).values
    vectors[fp] = d.set_index("gene_id")["score"]

    bing = d[d["feature_space"].isin(SPACE_BING)]
    changed = bing[bing["padj"] < QUERY_PADJ]
    up = changed[changed["score"] > 0].sort_values("score", ascending=False).head(N_QUERY)
    dn = changed[changed["score"] < 0].sort_values("score", ascending=True).head(N_QUERY)
    for direction, q in (("up", up), ("down", dn)):
        for i, (_, r) in enumerate(q.iterrows(), start=1):
            query_rows.append({"fingerprint": fp, "direction": direction, "rank": i,
                               "gene_id": int(r["gene_id"]), "symbol": r["symbol"],
                               "score": r["score"], "padj": r["padj"],
                               "feature_space": r["feature_space"]})
    ok = len(up) >= MIN_QUERY and len(dn) >= MIN_QUERY
    summary.append({
        "fingerprint": fp, "trust_label": labels.get(fp, "?"),
        "matched_cell_group": FP_MATCH[fp] or "none (pooled only)",
        "genes_in_fingerprint": n_all, "dox_genes_dropped": n_dox,
        "genes_in_LINCS": len(d),
        "landmark": int((d["feature_space"] == "landmark").sum()),
        "best_inferred": int((d["feature_space"] == "best inferred").sum()),
        "inferred": int((d["feature_space"] == "inferred").sum()),
        "changed_in_BING_up": int((changed["score"] > 0).sum()),
        "changed_in_BING_down": int((changed["score"] < 0).sum()),
        "query_up": len(up), "query_down": len(dn),
        "query_up_landmark": int((up["feature_space"] == "landmark").sum()),
        "query_down_landmark": int((dn["feature_space"] == "landmark").sum()),
        "cmap_score_possible": "yes" if ok else f"NO (fewer than {MIN_QUERY} genes in a list)",
        "FXN_in_query": ("up" if 2395 in set(up["gene_id"]) else "down" if 2395 in set(dn["gene_id"]) else "no"),
    })
    print(f"{fp:18s} LINCS genes {len(d):6,}  query up {len(up):3d}  down {len(dn):3d}  "
          f"{'OK' if ok else 'TOO SMALL'}")

q = pd.DataFrame(query_rows)
q.to_csv(TABLES / "E2_02_query_genes.csv", index=False)
s = pd.DataFrame(summary)
s.to_csv(TABLES / "E2_02_query_summary.csv", index=False)
V = pd.DataFrame(vectors)
V.index.name = "gene_id"
V["feature_space"] = space.reindex(V.index).values
V.to_csv(TABLES / "E2_02_fingerprint_vectors.csv")

# One chart: query sizes (up and down side by side) per fingerprint.
fig, ax = plt.subplots(figsize=(10, 4.5))
x = np.arange(len(s))
ax.bar(x - 0.2, s["query_up"], 0.4, label="UP list (higher in FRDA)", color="#c0504d")
ax.bar(x + 0.2, s["query_down"], 0.4, label="DOWN list (lower in FRDA)", color="#4f81bd")
ax.axhline(MIN_QUERY, color="grey", ls="--", lw=1)
ax.text(len(s) - 0.5, MIN_QUERY + 2, f"minimum {MIN_QUERY}", ha="right", fontsize=8, color="grey")
ax.set_xticks(x)
ax.set_xticklabels(s["fingerprint"], rotation=35, ha="right", fontsize=8)
ax.set_ylabel("number of genes in the query list")
ax.set_title(f"Query lists per fingerprint (changed genes, BING space, max {N_QUERY} each way)")
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(IMAGES / "E2_02_query_sizes.png", dpi=150)
plt.close(fig)

print("\nSaved Tables\\E2_02_query_genes.csv, E2_02_query_summary.csv, E2_02_fingerprint_vectors.csv,"
      " Images\\E2_02_query_sizes.png")
print("Next: E2_03_signature_table.py")
