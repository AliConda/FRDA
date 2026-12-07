r"""
E3_03_settings_grid.py  -  Experiment 3, step 3: the open questions from Experiment 2.

The Experiment 2 lists are rebuilt here from Experiment 2's drug x cell-line table, with other
settings, and each version gets the same known-drug test as E3_02 (AP, random baseline, p).
  Q1 Which score finds the known drugs best?   ncs, ncs_tiebreak, spearman_bing, spearman_lm
     (ncs_tiebreak = CMap score with its ties, e.g. the many exact 0s, broken by the BING correlation)
  Q2 Matched or pooled lists?                  every fingerprint, both; and the two combined lists
  Q3 Do drugs with few signatures crowd the top, and does a higher minimum help?  MIN_SIGS 3, 6, 10, 20
  Q4 Do ties at 0 hide the known drugs?        how many drugs and known drugs sit in the biggest tie
  Q5 Named drugs only?                          with / without the unnamed BRD-only compounds
  Q6 All 10 fingerprints or only the trusted ones?   (combined lists)
  Q7 Quality filter: all signatures vs qc_pass only (read from Experiment 2's qc_pass lists)
Sanity check first: the rebuilt list with the Experiment 2 settings must match Experiment 2's own list.

The honest-choice check (leave one known drug out)
  Trying many settings and keeping the best one on the same ~10 known drugs flatters the result
  (the same problem as tuning on the test set). So for each known drug in turn: pick the setting
  with the best AP on the OTHER known drugs, then look where the left-out drug lands in that
  setting. The average of those places is an honest estimate (0.5 = random). Done for the two
  combined lists, with the main positives.

Reads   Experiment_2\Tables\E2_05_drug_by_cell_all.csv.gz, E2_03_drug_info.csv, rankings\*,
        rankings\qc_pass_check\*, E2_03_known_drugs_in_LINCS.csv; Experiment_1\Tables\E1_09_holds_up.csv
Writes  Tables\E3_03_sanity_check.csv
        Tables\E3_03_grid_per_fingerprint.csv  (every fingerprint x matched/pooled x setting)
        Tables\E3_03_grid_combined.csv          (combined lists x setting)
        Tables\E3_03_top_of_list.csv            (signatures and names in the top 100, per setting)
        Tables\E3_03_ties.csv                   (biggest tie per list, and known drugs inside it)
        Tables\E3_03_known_by_score.csv         (each known drug's percentile under each score)
        Tables\E3_03_quality_check.csv          (all vs qc_pass signatures)
        Tables\E3_03_leave_one_out.csv          (the honest-choice check)
        Images\E3_03_combined_grid_<celltype_aware|pooled>.png, E3_03_known_by_score.png, E3_03_top_signatures.png

Run:  %run "F:\FRDA\Experiments\Experiment_3\Python codes\E3_03_settings_grid.py"
Time: under 1 minute (about 1,500 tests; 28 seconds on your PC).
"""
import sys
import math
import itertools
import importlib
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import E3_00_settings
importlib.reload(E3_00_settings)
from E3_00_settings import *  # noqa
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

banner("E3_03  Settings grid: the open questions from Experiment 2  " + stamp())
t0 = time.time()
kd = known_drugs()
POS = {w: positives(kd, w) for w in POSITIVE_SETS}
BASE_SCORES = ["ncs", "spearman_bing", "spearman_lm"]

# ------------------------------------------------------------------ per-drug scores per scope
dc = pd.read_csv(E2_TABLES / "E2_05_drug_by_cell_all.csv.gz", keep_default_na=False, na_values=[""],
                 dtype={"drug": str, "cell_iname": str, "cell_group": str})
print(f"Drug x cell-line rows: {len(dc):,}; drugs {dc['drug'].nunique():,}; cell lines {dc['cell_iname'].nunique()}")
scopes = {"pooled": dc}
for g in ("nerve", "fibroblast", "blood", "muscle"):
    scopes[g] = dc[dc["cell_group"] == g]
AGG = {}
for sc_name, d in scopes.items():
    cols = [c for c in d.columns if "__" in c]
    a = d.groupby("drug")[cols].mean()          # mean over cell lines of the per-line medians (as E2_05)
    a["n_sigs"] = d.groupby("drug")["n_sigs"].sum()
    AGG[sc_name] = a
    print(f"  scope {sc_name:10s}: {len(a):6,} drugs")


def scope_of(fp, mode):
    return "pooled" if (mode == "pooled" or FP_MATCH[fp] is None) else FP_MATCH[fp]


def build(fp, mode, score, min_sigs, named_only):
    """One ranked list: Series drug -> value (lower = better), plus n_sigs. Rebuilt as in E2_05."""
    a = AGG[scope_of(fp, mode)]
    if score == "ncs_tiebreak":
        x = a[[f"ncs__{fp}", f"spearman_bing__{fp}", "n_sigs"]].dropna(subset=[f"ncs__{fp}"])
        sp = x[f"spearman_bing__{fp}"].fillna(np.inf)
        val = x[f"ncs__{fp}"].rank(method="dense") * 1e6 + sp.rank(method="dense")
    else:
        x = a[[f"{score}__{fp}", "n_sigs"]].dropna()
        val = x[f"{score}__{fp}"]
    keep = x["n_sigs"] >= min_sigs
    if named_only:
        keep &= ~x.index.str.startswith("BRD-")
    return pd.DataFrame({"value": val[keep], "n_sigs": x.loc[keep, "n_sigs"]})


def combine(lists, need):
    """lists: dict fp -> DataFrame(value). Mean percentile (tie middle), drug needs >= need lists."""
    P = pd.DataFrame({fp: t["value"].rank(method="average") / len(t) for fp, t in lists.items()})
    n = P.notna().sum(axis=1)
    return P.mean(axis=1)[n >= need]


def run_test(values, drugs, which):
    pm = POS[which]
    t = pd.DataFrame({"drug": drugs, "value": values})
    res, found = test_list(t, "value", pm)
    return res, found


# ------------------------------------------------------------------ 0. sanity check vs Experiment 2
san = []
for fp in FINGERPRINTS:
    for mode in ("matched", "pooled"):
        e2 = pd.read_csv(E2_RANK / f"E2_05_{fp}_{mode}.csv", keep_default_na=False, na_values=[""]).set_index("drug")
        by = e2["ranked_by"].iloc[0]
        mine = build(fp, mode, by, MAIN["min_sigs"], False)
        common = mine.index.intersection(e2.index)
        diff = (mine.loc[common, "value"] - e2.loc[common, by]).abs().max() if len(common) else np.nan
        san.append({"list": f"{fp}_{mode}", "drugs_E2": len(e2), "drugs_rebuilt": len(mine), "shared": len(common),
                    "largest_score_difference": diff})
san = pd.DataFrame(san)
san.to_csv(TABLES / "E3_03_sanity_check.csv", index=False)
ok = (san["drugs_E2"] == san["drugs_rebuilt"]).all() and (san["shared"] == san["drugs_E2"]).all() \
     and (san["largest_score_difference"].fillna(0) < 1e-3).all()
print(f"\nSanity check (rebuilt lists = Experiment 2 lists): {'OK' if ok else 'DIFFERENT, see E3_03_sanity_check.csv'}")
if not ok:
    print(san[(san.drugs_E2 != san.drugs_rebuilt) | (san.largest_score_difference > 1e-3)].to_string(index=False))

# ------------------------------------------------------------------ 1. grid, per fingerprint
settings = list(itertools.product(GRID_SCORES, GRID_MIN_SIGS, GRID_NAMED))
rows, top_rows, tie_rows, known_rows = [], [], [], []
LISTS = {}   # (fp, mode, setting) -> DataFrame, kept for the combined lists
for fp in FINGERPRINTS:
    for mode in ("matched", "pooled"):
        if mode == "matched" and FP_MATCH[fp] is None:
            continue                       # heart: matched = pooled, not repeated
        for score, ms, named in settings:
            t = build(fp, mode, score, ms, named)
            LISTS[(fp, mode, score, ms, named)] = t
            if len(t) == 0:
                continue
            base = {"fingerprint": fp, "list": mode, "scope": scope_of(fp, mode), "score": score,
                    "min_sigs": ms, "named_only": named, "drugs": len(t)}
            for which in POSITIVE_SETS:
                res, found = run_test(t["value"].values, t.index.values, which)
                rows.append({**base, "positives": which, "known_in_list": res["k"], "AP": res["ap"],
                             "baseline": res["baseline"], "lift": res["lift"], "p": res["p"],
                             "AP_needed_for_p05": res["ap_needed"], "AUC": res["auc"],
                             "median_percentile_known": res["median_pct"]})
                if which == "broad" and ms == 3 and not named:
                    for _, f in found.iterrows():
                        known_rows.append({"fingerprint": fp, "list": mode, "score": score, **f.to_dict()})
            srt = t.sort_values("value")
            top = srt.head(TOP_N)
            top_rows.append({**base, "median_sigs_top100": float(top["n_sigs"].median()),
                             "median_sigs_all": float(t["n_sigs"].median()),
                             "named_in_top100": int((~top.index.str.startswith("BRD-")).sum()),
                             "named_share_all": round(float((~t.index.str.startswith("BRD-")).mean()), 4)})
            if score != "ncs_tiebreak":
                vc = t["value"].round(10).value_counts()
                big_v, big_n = vc.index[0], int(vc.iloc[0])
                pm = POS["broad"]
                in_tie = [d for d in t.index[(t["value"].round(10) == big_v).values] if d in pm]
                tie_rows.append({**base, "biggest_tie_value": big_v, "drugs_in_biggest_tie": big_n,
                                 "share_in_biggest_tie": round(big_n / len(t), 4),
                                 "known_in_list_broad": int(sum(d in pm for d in t.index)),
                                 "known_inside_tie": len(in_tie), "known_inside_tie_names": "; ".join(in_tie)})
    print(f"  {fp}: done ({(time.time() - t0) / 60:.1f} min)")
grid = pd.DataFrame(rows)
grid["p_adjusted_BH"] = np.nan
for which in POSITIVE_SETS:
    m = grid["positives"] == which
    grid.loc[m, "p_adjusted_BH"] = bh_adjust(grid.loc[m, "p"].values)
grid.round(5).to_csv(TABLES / "E3_03_grid_per_fingerprint.csv", index=False)
pd.DataFrame(top_rows).to_csv(TABLES / "E3_03_top_of_list.csv", index=False)
pd.DataFrame(tie_rows).to_csv(TABLES / "E3_03_ties.csv", index=False)
kbs = pd.DataFrame(known_rows)
kbs.pivot_table(index=["fingerprint", "list", "known_drug"], columns="score", values="percentile").reset_index() \
   .to_csv(TABLES / "E3_03_known_by_score.csv", index=False)

# ------------------------------------------------------------------ 2. grid, combined lists
crow, CLISTS = [], {}
for choice in GRID_FP_CHOICE:
    used = fp_list(choice)
    need = math.ceil(0.5 * len(used))
    for cmode in ("celltype_aware", "pooled"):
        for score, ms, named in settings:
            parts = {}
            for fp in used:
                mode = "pooled" if (cmode == "pooled" or FP_MATCH[fp] is None) else "matched"
                parts[fp] = LISTS[(fp, mode, score, ms, named)]
            c = combine(parts, need)
            CLISTS[(choice, cmode, score, ms, named)] = c
            base = {"fp_choice": choice, "fingerprints": len(used), "combined": cmode, "score": score,
                    "min_sigs": ms, "named_only": named, "drugs": len(c)}
            for which in POSITIVE_SETS:
                res, _ = run_test(c.values, c.index.values, which)
                crow.append({**base, "positives": which, "known_in_list": res["k"], "AP": res["ap"],
                             "baseline": res["baseline"], "lift": res["lift"], "p": res["p"],
                             "AP_needed_for_p05": res["ap_needed"], "AUC": res["auc"],
                             "median_percentile_known": res["median_pct"]})
cgrid = pd.DataFrame(crow)
cgrid["p_adjusted_BH"] = np.nan
for which in POSITIVE_SETS:
    m = cgrid["positives"] == which
    cgrid.loc[m, "p_adjusted_BH"] = bh_adjust(cgrid.loc[m, "p"].values)
cgrid.round(5).to_csv(TABLES / "E3_03_grid_combined.csv", index=False)
print(f"Combined grid done ({(time.time() - t0) / 60:.1f} min)")

# ------------------------------------------------------------------ 3. quality filter (Q7)
qrows = []
for fp in FINGERPRINTS:
    for mode in ("matched", "pooled"):
        for variant, folder in (("all", E2_RANK), ("qc_pass", E2_RANK / "qc_pass_check")):
            t = pd.read_csv(folder / f"E2_05_{fp}_{mode}.csv", keep_default_na=False, na_values=[""])
            for score in BASE_SCORES:
                res, _ = test_list(t, score, POS["main"])
                qrows.append({"fingerprint": fp, "list": mode, "signatures": variant, "score": score,
                              "drugs": res["n"], "known_in_list": res["k"], "AP": res["ap"],
                              "baseline": res["baseline"], "lift": res["lift"], "p": res["p"], "AUC": res["auc"]})
pd.DataFrame(qrows).round(5).to_csv(TABLES / "E3_03_quality_check.csv", index=False)

# ------------------------------------------------------------------ 4. leave one known drug out
loo = []
pm = POS["main"]
for cmode in ("celltype_aware", "pooled"):
    keys = [k for k in CLISTS if k[1] == cmode]
    present = sorted({pm[d] for k in keys for d in CLISTS[k].index if d in pm})
    for held in present:
        best_key, best_ap = None, -1.0
        for k in keys:
            c = CLISTS[k]
            others = {d: v for d, v in pm.items() if v != held}
            res, _ = test_list(pd.DataFrame({"drug": c.index, "value": c.values}), "value", others)
            if res["k"] > 0 and res["ap"] > best_ap + 1e-12:
                best_key, best_ap = k, res["ap"]
        c = CLISTS[best_key]
        names = [d for d, v in pm.items() if v == held and d in c.index]
        pct = (c.rank(method="average") / len(c))
        loo.append({"combined": cmode, "left_out_drug": held,
                    "setting_chosen_without_it": f"fp={best_key[0]}, score={best_key[2]}, min_sigs={best_key[3]}, "
                                                 f"named_only={best_key[4]}",
                    "AP_others_in_that_setting": round(best_ap, 5),
                    "left_out_percentile": round(float(pct[names].min()), 4) if names else np.nan,
                    "left_out_percentile_main_setting": np.nan})
        mk = ("all", cmode, MAIN["score"], MAIN["min_sigs"], MAIN["named_only"])
        cm = CLISTS[mk]
        nm = [d for d, v in pm.items() if v == held and d in cm.index]
        if nm:
            loo[-1]["left_out_percentile_main_setting"] = round(float((cm.rank(method="average") / len(cm))[nm].min()), 4)
loo = pd.DataFrame(loo)
loo.to_csv(TABLES / "E3_03_leave_one_out.csv", index=False)
for cmode in ("celltype_aware", "pooled"):
    x = loo[loo["combined"] == cmode]
    if len(x):
        print(f"Leave-one-out ({cmode}): {len(x)} known drugs; mean place of the left-out drug "
              f"{x['left_out_percentile'].mean():.3f} with the setting chosen without it, "
              f"{x['left_out_percentile_main_setting'].mean():.3f} with the main setting (0.5 = random)")

# ------------------------------------------------------------------ 5. charts
c = cgrid[(cgrid["positives"] == "main")].copy()
c["setting"] = c["score"] + " | min " + c["min_sigs"].astype(str) + np.where(c["named_only"], " | named", "")
for cmode in ("celltype_aware", "pooled"):
    sub = c[c["combined"] == cmode]
    piv = sub.pivot_table(index="setting", columns="fp_choice", values="lift")
    fig, ax = plt.subplots(figsize=(6, max(5, 0.25 * len(piv))))
    im = ax.imshow(piv.values, cmap="RdBu_r", vmin=0, vmax=max(2, np.nanmax(piv.values)), aspect="auto")
    ax.set_xticks(range(piv.shape[1]))
    ax.set_xticklabels([f"{x} fingerprints" for x in piv.columns], fontsize=8)
    ax.set_yticks(range(piv.shape[0]))
    ax.set_yticklabels(piv.index, fontsize=7)
    for i in range(piv.shape[0]):
        for j in range(piv.shape[1]):
            v = piv.values[i, j]
            ax.text(j, i, "" if pd.isna(v) else f"{v:.2f}", ha="center", va="center", fontsize=7)
    fig.colorbar(im, ax=ax, label="lift = AP / random AP (1 = random)")
    ax.set_title(f"Combined {cmode.replace('_', '-')} list: known drugs (main) per setting", fontsize=9)
    fig.tight_layout()
    fig.savefig(IMAGES / f"E3_03_combined_grid_{cmode}.png", dpi=150)
    plt.close(fig)

# known drugs by score: pooled lists, mean percentile over the 10 fingerprints
k = kbs[kbs["list"] == "pooled"].groupby(["known_drug", "score"])["percentile"].mean().unstack()
if len(k):
    k = k.reindex(columns=GRID_SCORES)
    fig, ax = plt.subplots(figsize=(8, 0.35 * len(k) + 1.5))
    y = np.arange(len(k))
    for j, sc in enumerate(k.columns):
        ax.scatter(k[sc] * 100, y + (j - 1.5) * 0.15, s=18, label=sc)
    ax.axvline(50, color="black", lw=0.8)
    ax.set_yticks(y)
    ax.set_yticklabels(k.index, fontsize=8)
    ax.set_xlabel("place in the pooled list, averaged over the 10 fingerprints (% from the top; 50 = middle)")
    ax.set_title("Known FRDA drugs under each score")
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(IMAGES / "E3_03_known_by_score.png", dpi=150)
    plt.close(fig)

# signatures at the top vs everywhere, NCS, pooled lists
tp = pd.DataFrame(top_rows)
tp = tp[(tp["score"] == "ncs") & (tp["list"] == "pooled") & (~tp["named_only"])]
if len(tp):
    g = tp.groupby("min_sigs")[["median_sigs_top100", "median_sigs_all"]].median()
    fig, ax = plt.subplots(figsize=(6, 4))
    xx = np.arange(len(g))
    ax.bar(xx - 0.2, g["median_sigs_top100"], 0.4, label="top 100 drugs")
    ax.bar(xx + 0.2, g["median_sigs_all"], 0.4, label="all drugs in the list")
    ax.set_xticks(xx)
    ax.set_xticklabels([f"min {m}" for m in g.index])
    ax.set_ylabel("median signatures per drug\n(middle value over the 10 pooled lists)")
    ax.set_title("Do drugs with few signatures crowd the top? (CMap score)")
    ax.legend()
    fig.tight_layout()
    fig.savefig(IMAGES / "E3_03_top_signatures.png", dpi=150)
    plt.close(fig)

banner(f"E3_03 finished in {(time.time() - t0) / 60:.1f} min")
print("Saved Tables\\E3_03_*, Images\\E3_03_*. Next: E3_04_validation_signatures.py")
