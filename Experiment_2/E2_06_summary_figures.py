r"""
E2_06_summary_figures.py  -  Experiment 2, step 6: checks, charts and the hand-over tables.

What it does
  1. Do the three scores agree? For every fingerprint (pooled list): Spearman correlation,
     across drugs, between NCS, Spearman-BING and Spearman-landmark.
  2. Does matching the cell type change the answer? Matched vs pooled drug scores (shared drugs).
  3. Does the quality filter change the answer? All signatures vs qc_pass only.
  4. Where do the known FRDA drugs sit in every list (rank, out of how many, percentile)?
     This is only a position table: the proper test (average precision) is Experiment 3.
  5. Top-20 charts for the two combined rankings, and a one-page text summary.

Reads   Tables\rankings\*, Tables\E2_05_*, Tables\E2_03_known_drugs_in_LINCS.csv
Writes  Tables\E2_06_method_agreement.csv, E2_06_matched_vs_pooled.csv, E2_06_quality_check.csv,
        Tables\E2_06_known_drug_positions.csv, Tables\E2_06_summary.txt
        Images\E2_06_top20_celltype_aware.png, E2_06_top20_pooled.png,
        Images\E2_06_method_agreement.png, E2_06_matched_vs_pooled.png

Run:  %run "F:\FRDA\Experiments\Experiment_2\Python codes\E2_06_summary_figures.py"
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

banner("E2_06  Checks, charts, hand-over tables  " + stamp())
labels = trust_labels()
used = used_fingerprints()


def load(fp, mode, variant=QUALITY_MAIN):
    folder = RANK_DIR if variant == QUALITY_MAIN else RANK_DIR / f"{variant}_check"
    return pd.read_csv(folder / f"E2_05_{fp}_{mode}.csv", keep_default_na=False,
                       na_values=[""]).set_index("drug")


def spear(a, b):
    common = a.dropna().index.intersection(b.dropna().index)
    if len(common) < 10:
        return np.nan, len(common)
    ra, rb = a[common].rank(), b[common].rank()          # Spearman = correlation of ranks
    return float(np.corrcoef(ra, rb)[0, 1]), len(common)


# 1. Method agreement --------------------------------------------------------------
rows = []
for fp in FINGERPRINTS:
    t = load(fp, "pooled")
    for a, b in (("ncs", "spearman_bing"), ("ncs", "spearman_lm"), ("spearman_bing", "spearman_lm")):
        r, n = spear(t[a], t[b])
        rows.append({"fingerprint": fp, "pair": f"{a} vs {b}", "spearman": r, "drugs": n})
ma = pd.DataFrame(rows)
ma.round(3).to_csv(TABLES / "E2_06_method_agreement.csv", index=False)
grid = ma.pivot(index="fingerprint", columns="pair", values="spearman").reindex(FINGERPRINTS)
fig, ax = plt.subplots(figsize=(7.5, 6))
im = ax.imshow(grid.values.astype(float), cmap="RdBu_r", vmin=-1, vmax=1, aspect="auto")
ax.set_xticks(range(grid.shape[1]))
ax.set_xticklabels(grid.columns, rotation=20, ha="right", fontsize=8)
ax.set_yticks(range(grid.shape[0]))
ax.set_yticklabels(grid.index, fontsize=8)
for i in range(grid.shape[0]):
    for j in range(grid.shape[1]):
        v = grid.values[i, j]
        ax.text(j, i, "" if pd.isna(v) else f"{v:.2f}", ha="center", va="center", fontsize=8)
fig.colorbar(im, ax=ax, label="Spearman correlation across drugs")
ax.set_title("Do the three scores rank the drugs the same way? (pooled lists)")
fig.tight_layout()
fig.savefig(IMAGES / "E2_06_method_agreement.png", dpi=150)
plt.close(fig)

# 2. Matched vs pooled -----------------------------------------------------------
rows = []
for fp in FINGERPRINTS:
    if FP_MATCH[fp] is None:
        rows.append({"fingerprint": fp, "matched_group": "none", "spearman": np.nan, "drugs": 0})
        continue
    m, p = load(fp, "matched"), load(fp, "pooled")
    by = m["ranked_by"].iloc[0] if len(m) else "ncs"
    r, n = spear(m[by], p[by])
    top_m, top_p = set(m.index[:100]), set(p.index[:100])
    rows.append({"fingerprint": fp, "matched_group": FP_MATCH[fp], "score": by, "spearman": r, "drugs": n,
                 "matched_list_size": len(m), "shared_in_both_top100": len(top_m & top_p)})
mp = pd.DataFrame(rows)
mp.round(3).to_csv(TABLES / "E2_06_matched_vs_pooled.csv", index=False)
x = mp.dropna(subset=["spearman"])
fig, ax = plt.subplots(figsize=(8, 4.5))
ax.bar(range(len(x)), x["spearman"], color="#4f81bd")
ax.set_xticks(range(len(x)))
ax.set_xticklabels([f"{a}\n({b})" for a, b in zip(x["fingerprint"], x["matched_group"])], fontsize=7)
ax.axhline(0, color="black", lw=0.8)
ax.set_ylim(-1, 1)
ax.set_ylabel("Spearman: matched vs pooled drug scores")
ax.set_title("Does using the matched cell lines change the drug order?")
fig.tight_layout()
fig.savefig(IMAGES / "E2_06_matched_vs_pooled.png", dpi=150)
plt.close(fig)

# 3. Quality check -------------------------------------------------------------------
rows = []
for fp in FINGERPRINTS:
    for mode in ("matched", "pooled"):
        a, b = load(fp, mode), load(fp, mode, "qc_pass")
        by = a["ranked_by"].iloc[0] if len(a) else "ncs"
        r, n = spear(a[by], b[by])
        rows.append({"fingerprint": fp, "list": mode, "drugs_all": len(a), "drugs_qc_pass": len(b),
                     "spearman_all_vs_qc_pass": r, "shared_drugs": n})
pd.DataFrame(rows).round(3).to_csv(TABLES / "E2_06_quality_check.csv", index=False)

# 4. Known drug positions -------------------------------------------------------
kn = pd.read_csv(TABLES / "E2_03_known_drugs_in_LINCS.csv", keep_default_na=False)
kn = kn[kn["lincs_drug_name"] != ""]
rows = []
lists = {(fp, mode): load(fp, mode) for fp in FINGERPRINTS for mode in ("matched", "pooled")}
for cm in ("celltype_aware", "pooled"):
    lists[("COMBINED", cm)] = pd.read_csv(TABLES / f"E2_05_consensus_{cm}.csv").set_index("drug")
for _, k in kn.iterrows():
    for nm in k["lincs_drug_name"].split(";"):
        for (fp, mode), t in lists.items():
            r = {"known_drug": k["known_drug"], "label": k["label"], "lincs_drug_name": nm,
                 "list": f"{fp}_{mode}", "list_size": len(t)}
            if nm in t.index:
                pct = t.at[nm, "percentile"] if "percentile" in t.columns else int(t.at[nm, "rank"]) / len(t)
                r.update({"rank": int(t.at[nm, "rank"]), "percentile": round(float(pct), 4)})
            else:
                r.update({"rank": None, "percentile": None})
            rows.append(r)
kp = pd.DataFrame(rows)
kp.to_csv(TABLES / "E2_06_known_drug_positions.csv", index=False)

# 5. Top-20 charts ---------------------------------------------------------------
for cm in ("celltype_aware", "pooled"):
    C = pd.read_csv(TABLES / f"E2_05_consensus_{cm}.csv", keep_default_na=False, na_values=[""]).head(20)
    fig, ax = plt.subplots(figsize=(9, 7))
    y = np.arange(len(C))[::-1]
    colors = ["#c0504d" if str(k) else "#4f81bd" for k in C["known_FRDA_drug"].fillna("")]
    ax.barh(y, C["mean_percentile"] * 100, color=colors)
    ax.set_yticks(y)
    ax.set_yticklabels([f"{d}  ({str(m)[:35]})" if str(m) else d for d, m in zip(C["drug"], C["moa"].fillna(""))],
                       fontsize=7)
    ax.set_xlabel("average position across fingerprints (percent from the top; lower = stronger reversal)")
    ax.set_title(f"Top 20 drugs, combined {cm.replace('_', '-')} ranking "
                 f"({len(used)} fingerprints, choice = {FINGERPRINT_CHOICE}); red = known FRDA drug")
    fig.tight_layout()
    fig.savefig(IMAGES / f"E2_06_top20_{cm}.png", dpi=150)
    plt.close(fig)

# 6. Text summary -------------------------------------------------------------------
ov = pd.read_csv(TABLES / "E2_05_ranking_overview.csv", keep_default_na=False)
lines = [f"Experiment 2 summary, made {stamp()} by E2_06_summary_figures.py",
         f"FINGERPRINT_CHOICE = {FINGERPRINT_CHOICE}; combined rankings use: {', '.join(used)}",
         f"Primary score: {PRIMARY_SCORE}; at least {MIN_SIGS} signatures per drug per list.", "",
         "Drugs ranked per list (all signatures):"]
for _, r in ov[ov["quality"] == QUALITY_MAIN].iterrows():
    lines.append(f"  {r['fingerprint']:18s} {r['list']:8s} {r['drugs_ranked']:7,}  by {r['ranked_by']:13s} "
                 f"[{r['trust_label']}]  top: {r['top5']}")
for cm in ("celltype_aware", "pooled"):
    C = pd.read_csv(TABLES / f"E2_05_consensus_{cm}.csv", keep_default_na=False)
    lines += ["", f"Combined {cm}: {len(C):,} drugs. Top 20:"]
    for _, r in C.head(20).iterrows():
        lines.append(f"  {r['rank']:3d}. {r['drug']:30s} mean pct {r['mean_percentile']:.4f}  "
                     f"fps {r['n_fingerprints']}  {r['moa']}  {r['known_FRDA_drug']}")
lines += ["", "Method agreement (Spearman across drugs, pooled lists):"]
lines += ["  " + l for l in grid.round(2).to_string().splitlines()]
lines += ["", "Matched vs pooled:"] + ["  " + l for l in mp.round(3).to_string(index=False).splitlines()]
(TABLES / "E2_06_summary.txt").write_text("\n".join(lines), encoding="utf-8")
print("\n".join(lines))
print("\nSaved Tables\\E2_06_*, Images\\E2_06_*. Experiment 2 scripts finished.")
