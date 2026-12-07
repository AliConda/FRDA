r"""
E3_05_reversal_test.py  -  Experiment 3, step 5 (part B): did the real treatments push the
FRDA genes back toward normal? And does that agree with where LINCS ranks the same drugs?

For each treatment effect from E3_04 and each FRDA signature it should be checked against
(its matched Experiment 1 fingerprints, and the dataset's own FRDA-vs-healthy signature if any):
  - genes        the FRDA signature's changed genes (padj < 0.05) that the treatment table also has
                 (if more than 300, the 150 most up + 150 most down, as in Experiment 2)
  - rho          Spearman correlation, over those genes, between the FRDA score and the treatment score.
                 NEGATIVE = reversal (genes up in FRDA go down with the treatment, and the other way round).
  - reversed     share of those genes moved in the opposite direction by the treatment (0.5 = chance)
  - p            gene-shuffle test: the treatment scores are shuffled across genes 1,000 times;
                 p = share of shuffles with rho at least as negative. NOTE: genes move together,
                 so this p is too optimistic; read rho and the controls first.
  - FXN          did the treatment raise frataxin itself (log2 change)?
Controls built in: frataxin switched back on (GSE98790 rescue) should reverse strongly;
SGC2043 (inactive look-alike of A-196) should not; the HDAC inhibitor in healthy mice shows
what the drug does without the disease. For "rescue vs normal" (R_...) the reading is different:
rho near 0 = the rescued mice are back to normal; rho clearly above 0 = FRDA changes still left.
Also every treatment against all 10 fingerprints (a grid), for completeness.

LINCS link: for treatments that are also LINCS drugs (looked up by name in Experiment 2's drug table),
their place in Experiment 2's lists. "Our top drugs": whether any treatment here is in the top 100
of the Experiment 2 combined lists.

Reads   Tables\validation_signatures\*.csv, Tables\E3_04_comparisons.csv, Experiment_1\Tables\fingerprints\*,
        Experiment_2\Tables\E2_03_drug_info.csv, rankings\*, E2_05_consensus_*.csv
Writes  Tables\E3_05_reversal_main.csv     (each treatment x its matched/own signatures)
        Tables\E3_05_reversal_grid.csv     (each treatment x all 10 fingerprints)
        Tables\E3_05_lincs_link.csv
        Images\E3_05_reversal_main.png, E3_05_reversal_grid.png

Run:  %run "F:\FRDA\Experiments\Experiment_3\Python codes\E3_05_reversal_test.py"
Time: about 1-2 minutes.
"""
import sys
import re
import importlib
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import E3_00_settings
importlib.reload(E3_00_settings)
from E3_00_settings import *  # noqa
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

banner("E3_05  Did the real treatments reverse the FRDA genes?  " + stamp())
rng = np.random.default_rng(SEED)
N_SHUFFLE = 1000
N_EACH = 150
FXN = 2395
comp = pd.read_csv(TABLES / "E3_04_comparisons.csv", keep_default_na=False)
comp = comp[comp["kind"] != "skipped"]


def read_sig(path):
    t = pd.read_csv(path)
    t = t.dropna(subset=["score"]).drop_duplicates("gene_id").set_index("gene_id")
    return t


REFS = {fp: read_sig(E1_FP / f"{fp}.csv") for fp in FINGERPRINTS}
for name in comp["name"]:
    if name.startswith("own_"):
        REFS[name] = read_sig(VAL_DIR / f"{name}.csv")


def rank_corr(a, b):
    return float(np.corrcoef(pd.Series(a).rank().values, pd.Series(b).rank().values)[0, 1])


def reversal(trt, ref):
    ch = ref[ref["padj"] < 0.05]
    ch = ch[ch.index.isin(trt.index)]
    if len(ch) > 2 * N_EACH:
        up = ch[ch["score"] > 0].nlargest(N_EACH, "score")
        dn = ch[ch["score"] < 0].nsmallest(N_EACH, "score")
        ch = pd.concat([up, dn])
    out = {"genes": len(ch), "rho": np.nan, "reversed": np.nan, "p": np.nan}
    if len(ch) < 10:
        return out
    a = ch["score"].values
    b = trt.loc[ch.index, "score"].values
    rho = rank_corr(a, b)
    pool = trt["score"].values
    null = np.array([rank_corr(a, rng.choice(pool, size=len(a), replace=False)) for _ in range(N_SHUFFLE)])
    out.update({"rho": rho, "reversed": float(np.mean(np.sign(a) != np.sign(b))),
                "p": float((np.sum(null <= rho) + 1) / (N_SHUFFLE + 1))})
    return out


rows, grid = [], []
for _, c in comp.iterrows():
    if c["name"].startswith("own_"):
        continue
    trt = read_sig(VAL_DIR / f"{c['name']}.csv")
    refs = [x for x in str(c["matched_fingerprints"]).split(",") if x] + ([c["own_signature"]] if c["own_signature"] else [])
    for ref in refs:
        r = reversal(trt, REFS[ref])
        rows.append({"treatment_effect": c["name"], "kind": c["kind"], "treatment": c["treatment"], "cells": c["cells"],
                     "n_treated": c["n_treated"], "n_control": c["n_control"],
                     "checked_against": ref, "against_type": "own (same lab, same cells)" if ref.startswith("own_")
                     else "Experiment 1 fingerprint", **r, "FXN_log2FC": c["FXN_log2FC"], "FXN_padj": c["FXN_padj"]})
    for fp in FINGERPRINTS:
        r = reversal(trt, REFS[fp])
        grid.append({"treatment_effect": c["name"], "fingerprint": fp, "matched": fp in refs, **r})
    print(f"{c['name']:42s} done")
main = pd.DataFrame(rows)
main.round(4).to_csv(TABLES / "E3_05_reversal_main.csv", index=False)
gr = pd.DataFrame(grid)
gr.round(4).to_csv(TABLES / "E3_05_reversal_grid.csv", index=False)

# ------------------------------------------------------------------ LINCS link
di = pd.read_csv(E2_TABLES / "E2_03_drug_info.csv", keep_default_na=False)
names_lower = di["drug"].str.lower()
lrows = []
combined = {c: pd.read_csv(E2_TABLES / f"E2_05_consensus_{c}.csv", keep_default_na=False, na_values=[""])
            for c in ("celltype_aware", "pooled")}
for _, c in comp.iterrows():
    for want in [x for x in str(c["lincs_names"]).split(";") if x]:
        # same name once case, spaces, hyphens and brackets are ignored (e.g. "A-196" = "a196")
        hits = di.loc[names_lower.str.replace(r"[^a-z0-9]", "", regex=True) == re.sub(r"[^a-z0-9]", "", want.lower()), "drug"].tolist()
        if not hits:
            lrows.append({"treatment_effect": c["name"], "searched": want, "lincs_drug": "NOT IN LINCS"})
            continue
        for h in hits:
            r = {"treatment_effect": c["name"], "searched": want, "lincs_drug": h}
            for fp in [x for x in str(c["matched_fingerprints"]).split(",") if x]:
                for mode in ("matched", "pooled"):
                    t = pd.read_csv(E2_RANK / f"E2_05_{fp}_{mode}.csv", keep_default_na=False, na_values=[""])
                    hit = t[t["drug"] == h]
                    r[f"{fp}_{mode}_percentile"] = float(hit["percentile"].iloc[0]) if len(hit) else np.nan
            for cn, t in combined.items():
                hit = t[t["drug"] == h]
                r[f"combined_{cn}_rank"] = int(hit["rank"].iloc[0]) if len(hit) else np.nan
                r[f"combined_{cn}_of"] = len(t)
            lrows.append(r)
link = pd.DataFrame(lrows)
link.to_csv(TABLES / "E3_05_lincs_link.csv", index=False)
treated = set(link.loc[link["lincs_drug"] != "NOT IN LINCS", "lincs_drug"]) if len(link) else set()
for cn, t in combined.items():
    top = set(t["drug"].head(TOP_N))
    print(f"Treatments here that are in the top {TOP_N} of the combined {cn} list: {sorted(treated & top) or 'none'}")

# ------------------------------------------------------------------ charts
m = main.dropna(subset=["rho"]).copy()
if len(m):
    m["label"] = m["treatment_effect"].str.replace("V_", "", regex=False).str.replace("R_", "", regex=False) \
        + "  vs " + m["checked_against"]
    m = m.sort_values("rho")
    colors = {"positive control": "#9bbb59", "negative control": "#7f7f7f", "treatment": "#4f81bd",
              "did rescue return to normal (check)": "#f79646", "drug in healthy mice (check)": "#8064a2"}
    fig, ax = plt.subplots(figsize=(9, max(5, 0.3 * len(m))))
    y = np.arange(len(m))
    ax.barh(y, m["rho"], color=[colors.get(k, "#4f81bd") for k in m["kind"]])
    for yi, (_, r) in zip(y, m.iterrows()):
        ax.text(0.02 if r["rho"] < 0 else -0.02, yi, f"{int(r['genes'])} genes, p={r['p']:.3f}",
                va="center", ha="left" if r["rho"] < 0 else "right", fontsize=6)
    ax.axvline(0, color="black", lw=0.8)
    ax.set_yticks(y)
    ax.set_yticklabels(m["label"], fontsize=6)
    ax.set_xlim(-1, 1)
    ax.set_xlabel("Spearman: FRDA change vs treatment change (negative = treatment reverses FRDA)")
    ax.set_title("Real treatments on FRDA cells and mice. Green = frataxin back on, grey = inactive look-alike")
    fig.tight_layout()
    fig.savefig(IMAGES / "E3_05_reversal_main.png", dpi=150)
    plt.close(fig)

piv = gr.pivot(index="treatment_effect", columns="fingerprint", values="rho").reindex(columns=FINGERPRINTS)
if len(piv):
    fig, ax = plt.subplots(figsize=(10, max(4, 0.35 * len(piv))))
    im = ax.imshow(piv.values.astype(float), cmap="RdBu_r", vmin=-0.6, vmax=0.6, aspect="auto")
    ax.set_xticks(range(piv.shape[1]))
    ax.set_xticklabels(piv.columns, rotation=30, ha="right", fontsize=7)
    ax.set_yticks(range(piv.shape[0]))
    ax.set_yticklabels(piv.index, fontsize=7)
    for i in range(piv.shape[0]):
        for j in range(piv.shape[1]):
            v = piv.values[i, j]
            ax.text(j, i, "" if pd.isna(v) else f"{v:.2f}", ha="center", va="center", fontsize=6)
    fig.colorbar(im, ax=ax, label="Spearman (negative = reversal)")
    ax.set_title("Every treatment against every FRDA fingerprint")
    fig.tight_layout()
    fig.savefig(IMAGES / "E3_05_reversal_grid.png", dpi=150)
    plt.close(fig)

banner("E3_05 finished")
cols = ["treatment_effect", "checked_against", "genes", "rho", "reversed", "p", "FXN_log2FC"]
print(main[cols].round(3).to_string(index=False))
print("\nSaved Tables\\E3_05_*, Images\\E3_05_*. Next: E3_06_summary.py")
