r"""
E2_05_drug_scores.py  -  Experiment 2, step 5: from signature scores to ONE score per drug,
then ranked lists (per fingerprint, cell-type-matched and pooled) and the combined rankings.

What it does
  1. WTCS -> NCS, the CMap way: within each cell line, positive WTCS values are divided by the
     average positive WTCS of that line, negative ones by the average size of the negative ones.
     (So a line where every drug gives big scores does not dominate.) Uses all drug signatures.
  2. Per drug and cell line: the MEDIAN over that drug's signatures there (all doses and times).
  3. Per drug and fingerprint, two rankings:
       matched = only the cell lines matched to that FRDA tissue (E2_00 FP_MATCH / CELL_GROUPS),
                 the drug score = the average of its per-line medians;
       pooled  = the same over all 230 cell lines.
     Heart (fp01, fp08) has no matched line, so its "matched" list is the pooled one (flagged).
     A drug is ranked only with at least MIN_SIGS (3) signatures in that ranking.
     Lists are ordered by PRIMARY_SCORE (NCS); most negative (strongest reversal) = rank 1.
     Tied drugs (e.g. many with a median of exactly 0) share a rank; percentile uses the middle of the tie.
     If a fingerprint has no NCS (query list too small), it is ordered by Spearman (BING) instead.
     Column "named": False when the drug has only a BRD number (an unnamed research compound).
  4. Combined rankings over the fingerprints chosen by the switch FINGERPRINT_CHOICE:
       each drug's percentile in each fingerprint list (0 = top, 1 = bottom) is averaged;
       a drug needs a percentile in at least half of those fingerprints.
       cell-type-aware = uses each fingerprint's matched list;  pooled = uses the pooled lists.
  5. Everything is done twice: with ALL signatures (main) and with qc_pass signatures only (check).

Reads   Tables\E2_03_signatures.csv.gz, E2_03_drug_info.csv, E2_04_signature_scores.npz
Writes  Tables\E2_05_ncs_norms.csv                 (per line and fingerprint: the dividing averages)
        Tables\E2_05_drug_by_cell_all.csv.gz         (drug x cell line medians, all scores; for Exp 3/4)
        Tables\rankings\E2_05_<fingerprint>_<matched|pooled>.csv   (20 ranked lists, main)
        Tables\rankings\qc_pass_check\...            (the same with qc_pass signatures only)
        Tables\E2_05_consensus_celltype_aware.csv, Tables\E2_05_consensus_pooled.csv
        Tables\E2_05_ranking_overview.csv            (how many drugs each list has, top 5 names)

Run:  %run "F:\FRDA\Experiments\Experiment_2\Python codes\E2_05_drug_scores.py"
Time: a few minutes.
"""
import sys
import math
import importlib
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import E2_00_settings
importlib.reload(E2_00_settings)
from E2_00_settings import *  # noqa

banner("E2_05  Drug scores and rankings  " + stamp())
sig = pd.read_csv(TABLES / "E2_03_signatures.csv.gz", dtype={"sig_id": str, "drug": str, "cell_iname": str},
                  keep_default_na=False)
z = np.load(TABLES / "E2_04_signature_scores.npz", allow_pickle=False)
fps = [x.decode() if isinstance(x, bytes) else str(x) for x in z["fingerprints"]]
if len(z["sig_id"]) != len(sig) or not (np.char.decode(z["sig_id"].astype("S")) == sig["sig_id"].values.astype(str)).all():
    raise ValueError("E2_04 scores and E2_03 signature table are not in the same order / size. "
                     "Re-run E2_03 and E2_04.")
dinfo = pd.read_csv(TABLES / "E2_03_drug_info.csv", keep_default_na=False).set_index("drug")
groups = cell_groups()
labels = trust_labels()
used = used_fingerprints()
print(f"FINGERPRINT_CHOICE = {FINGERPRINT_CHOICE}: combined rankings use {len(used)} fingerprints: {used}")

# 1. NCS ------------------------------------------------------------------------
wtcs = pd.DataFrame(z["wtcs"], columns=fps)
wtcs["cell_iname"] = sig["cell_iname"].values
norm_rows = []
ncs = pd.DataFrame(np.nan, index=wtcs.index, columns=fps, dtype=np.float32)
for cell, idx in wtcs.groupby("cell_iname").groups.items():
    block = wtcs.loc[idx, fps]
    pos = block.where(block > 0).mean()
    neg = (-block.where(block < 0)).mean()
    out = block.copy()
    for fp in fps:
        b = block[fp]
        out[fp] = np.where(b > 0, b / pos[fp], np.where(b < 0, b / neg[fp], np.where(b == 0, 0.0, np.nan)))
        norm_rows.append({"cell_iname": cell, "fingerprint": fp, "signatures": len(b),
                          "mean_positive_wtcs": pos[fp], "mean_negative_wtcs_size": neg[fp]})
    ncs.loc[idx, fps] = out.values
pd.DataFrame(norm_rows).to_csv(TABLES / "E2_05_ncs_norms.csv", index=False)

# Signatures where every gene is 0 (LINCS has some) have no gene order: WTCS is already empty (NaN)
# for them, and the correlation scores are emptied here too.
flat = np.isnan(z["wtcs"]).all(axis=1)
sp_bing, sp_lm = z["spearman_bing"].copy(), z["spearman_lm"].copy()
sp_bing[flat, :] = np.nan
sp_lm[flat, :] = np.nan
print(f"Signatures with every gene at 0 (no score, left out): {int(flat.sum())}")
score_arrays = {"ncs": ncs.values, "spearman_bing": sp_bing, "spearman_lm": sp_lm}
long_cols = {}
for sc in SCORES:
    for j, fp in enumerate(fps):
        long_cols[f"{sc}__{fp}"] = score_arrays[sc][:, j]
S_all = pd.concat([sig[["sig_id", "drug", "cell_iname", "cell_group", "qc_pass"]].reset_index(drop=True),
                   pd.DataFrame(long_cols)], axis=1)
del long_cols, score_arrays, ncs, wtcs


def has_ncs(fp):
    return bool(np.isfinite(S_all[f"ncs__{fp}"]).any())


def rank_table(dc, fp, lines):
    """dc: drug x cell medians. Returns the ranked drug list for one fingerprint over `lines`."""
    x = dc[dc["cell_iname"].isin(lines)] if lines is not None else dc
    agg = {f"{sc}__{fp}": "mean" for sc in SCORES}
    agg.update({"n_sigs": "sum", "cell_iname": lambda v: ";".join(sorted(v))})
    t = x.groupby("drug").agg(agg).rename(columns={f"{sc}__{fp}": sc for sc in SCORES})
    t = t.rename(columns={"cell_iname": "cell_lines"})
    t["n_lines"] = t["cell_lines"].str.count(";") + 1
    by = PRIMARY_SCORE if (PRIMARY_SCORE != "ncs" or has_ncs(fp)) else "spearman_bing"
    t = t[(t["n_sigs"] >= MIN_SIGS) & t[by].notna()]
    t = t.rename_axis("drug").reset_index().sort_values([by, "drug"]).set_index("drug")
    # Ties (many drugs have a median of exactly 0) share a rank: "rank" = best place of the tie,
    # "percentile" = the tie's middle place / number of drugs, so a tie never depends on sort order.
    t.insert(0, "rank", t[by].rank(method="min").astype(int).values if len(t) else [])
    t.insert(1, "percentile", (t[by].rank(method="average") / len(t)).round(5).values if len(t) else [])
    t["ranked_by"] = by
    t = t.join(dinfo[["moa", "target", "known_FRDA_drug"]], how="left")
    t["named"] = ~t.index.str.startswith("BRD-")   # False = research compound with only a BRD number
    t.index.name = "drug"
    return t.reset_index()


overview = []
for variant in QUALITY_VARIANTS:
    banner(f"Signatures used: {variant}")
    S = S_all if variant == "all" else S_all[S_all["qc_pass"] == 1]
    score_cols = [c for c in S.columns if "__" in c]
    dc = S.groupby(["drug", "cell_iname"])[score_cols].median()
    dc["n_sigs"] = S.groupby(["drug", "cell_iname"]).size()
    dc = dc.reset_index()
    if variant == "all":
        out = dc.copy()
        out.insert(2, "cell_group", out["cell_iname"].map({c: g for g, ls in groups.items() for c in ls}).fillna("other"))
        out.round(4).to_csv(TABLES / "E2_05_drug_by_cell_all.csv.gz", index=False, compression="gzip")
    folder = RANK_DIR if variant == QUALITY_MAIN else RANK_DIR / f"{variant}_check"
    folder.mkdir(parents=True, exist_ok=True)

    lists = {}
    for fp in fps:
        g = FP_MATCH[fp]
        pooled = rank_table(dc, fp, None)
        if g is None:
            matched = pooled.copy()
            matched["note"] = "no matching LINCS cell line: pooled list used"
        else:
            matched = rank_table(dc, fp, groups[g])
            matched["note"] = f"matched group: {g}"
        pooled["note"] = "pooled: all cell lines"
        for mode, t in (("matched", matched), ("pooled", pooled)):
            t.to_csv(folder / f"E2_05_{fp}_{mode}.csv", index=False)
            lists[(fp, mode)] = t
            overview.append({"quality": variant, "fingerprint": fp, "trust_label": labels.get(fp, "?"),
                             "list": mode, "matched_group": g or "none", "drugs_ranked": len(t),
                             "ranked_by": t["ranked_by"].iloc[0] if len(t) else "",
                             "top5": "; ".join(t["drug"].head(5))})
        print(f"{fp:18s} matched ({g or 'none -> pooled'}): {len(matched):6,} drugs   pooled: {len(pooled):6,} drugs")

    # Combined rankings ---------------------------------------------------------
    need = math.ceil(MIN_FP_FRACTION * len(used))
    for cmode, lmode in (("celltype_aware", "matched"), ("pooled", "pooled")):
        P = pd.DataFrame({fp: lists[(fp, lmode)].set_index("drug")["percentile"] for fp in used})
        C = pd.DataFrame(index=P.index)
        C["mean_percentile"] = P.mean(axis=1)
        C["n_fingerprints"] = P.notna().sum(axis=1)
        C["n_in_top5pct"] = (P <= 0.05).sum(axis=1)
        C["best_fingerprint"] = P.idxmin(axis=1)
        C = C[C["n_fingerprints"] >= need].rename_axis("drug").reset_index()
        C = C.sort_values(["mean_percentile", "drug"]).set_index("drug")
        C.insert(0, "rank", C["mean_percentile"].rank(method="min").astype(int).values)
        C = C.join(P.add_prefix("pct_")).join(dinfo[["moa", "target", "known_FRDA_drug", "signatures",
                                                     "cell_lines"]], how="left")
        C["named"] = ~C.index.str.startswith("BRD-")
        C.index.name = "drug"
        name = f"E2_05_consensus_{cmode}.csv"
        (C.reset_index()).to_csv((TABLES / name) if variant == QUALITY_MAIN else (folder / name), index=False)
        print(f"Combined ({cmode}): {len(C):,} drugs with a score in >= {need} of {len(used)} fingerprints. "
              f"Top 5: {'; '.join(C.index[:5])}")

pd.DataFrame(overview).to_csv(TABLES / "E2_05_ranking_overview.csv", index=False)
print("\nSaved Tables\\E2_05_*, Tables\\rankings\\*. Next: E2_06_summary_figures.py")
