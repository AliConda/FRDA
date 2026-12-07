r"""
E3_06_summary.py  -  Experiment 3, step 6: a one-page text summary of parts A and B,
with every number read from the E3 tables (this is what the results Word file is built from).

Reads   Tables\E3_02_*, E3_03_*, E3_04_comparisons.csv, E3_05_*
Writes  Tables\E3_06_summary.txt

Run:  %run "F:\FRDA\Experiments\Experiment_3\Python codes\E3_06_summary.py"
Time: seconds.
"""
import sys
import importlib
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import E3_00_settings
importlib.reload(E3_00_settings)
from E3_00_settings import *  # noqa

banner("E3_06  Summary  " + stamp())
L = [f"Experiment 3 summary, made {stamp()} by E3_06_summary.py", ""]


def f4(x):
    return "n/a" if pd.isna(x) else f"{x:.4f}"


# Part A, main test
a = pd.read_csv(TABLES / "E3_02_main_test.csv")
am = a[a["positives"] == "main"]
L.append("PART A. Main test (Experiment 2 settings), main positives. AP vs random; p from 10,000 random rankings.")
L.append(f"  {'list':40s} {'drugs':>6s} {'known':>5s} {'AP':>7s} {'random':>7s} {'lift':>6s} {'p':>6s} {'AP needed':>9s}")
for _, r in am.iterrows():
    L.append(f"  {r['list']:40s} {int(r['drugs']):6d} {int(r['known_in_list']):5d} {f4(r['AP']):>7s} "
             f"{f4(r['baseline']):>7s} {r['lift']:6.2f} {r['p']:6.3f} {f4(r['AP_needed_for_p05']):>9s}")
L.append(f"  Lists with p < 0.05: {int((am['p'] < 0.05).sum())} of {int(am['known_in_list'].gt(0).sum())}; "
         f"after correction for the number of lists (BH): {int((am['p_adjusted_BH'] < 0.05).sum())}")

# Part A, grid
g = pd.read_csv(TABLES / "E3_03_grid_combined.csv")
gm = g[g["positives"] == "main"].sort_values("AP", ascending=False)
L += ["", "PART A. Combined lists, best 10 settings by AP (main positives). Chosen on the same known drugs: optimistic."]
for _, r in gm.head(10).iterrows():
    L.append(f"  {r['combined']:15s} fp={r['fp_choice']:7s} {r['score']:14s} min_sigs={int(r['min_sigs']):2d} "
             f"named_only={str(r['named_only']):5s} known {int(r['known_in_list']):2d}/{int(r['drugs']):6d}  "
             f"AP {f4(r['AP'])} random {f4(r['baseline'])} p {r['p']:.4f} BH {r['p_adjusted_BH']:.3f}")
for q, col in (("score", "score"), ("min_sigs", "min_sigs"), ("named_only", "named_only"), ("fp_choice", "fp_choice")):
    s = gm.groupby([ "combined", col])["lift"].median().unstack(0).round(2)
    L += [f"  Median lift by {q} (over all other settings):"] + ["    " + x for x in s.to_string().splitlines()]
loo = pd.read_csv(TABLES / "E3_03_leave_one_out.csv")
for cm in ("celltype_aware", "pooled"):
    x = loo[loo["combined"] == cm]
    if len(x):
        L.append(f"  Leave-one-out ({cm}, {len(x)} known drugs): mean place of left-out drug "
                 f"{x['left_out_percentile'].mean():.3f} (setting chosen without it) vs "
                 f"{x['left_out_percentile_main_setting'].mean():.3f} (main setting); 0.5 = random")
ties = pd.read_csv(TABLES / "E3_03_ties.csv")
t = ties[(ties["score"] == "ncs") & (ties["min_sigs"] == 3) & (~ties["named_only"])]
L += ["", "  Biggest tie per list (CMap score, min 3 signatures):"]
for _, r in t.iterrows():
    L.append(f"    {r['fingerprint']:18s} {r['list']:8s} {int(r['drugs_in_biggest_tie']):6d} of {int(r['drugs']):6d} drugs "
             f"at {r['biggest_tie_value']}; known drugs inside the tie {int(r['known_inside_tie'])} of "
             f"{int(r['known_in_list_broad'])} ({r['known_inside_tie_names']})")
top = pd.read_csv(TABLES / "E3_03_top_of_list.csv")
t = top[(top["score"] == "ncs") & (top["list"] == "pooled") & (~top["named_only"])]
L += ["", "  Signatures per drug, top 100 vs whole list (CMap score, pooled lists, median over fingerprints):"]
for ms, x in t.groupby("min_sigs"):
    L.append(f"    min_sigs {ms:2d}: top 100 {x['median_sigs_top100'].median():.1f}, whole list {x['median_sigs_all'].median():.1f}, "
             f"named in top 100 {x['named_in_top100'].median():.0f}")

# Part B
L += ["", "PART B. Real treatments vs FRDA signatures (rho < 0 = reversal; p from gene shuffles, optimistic)."]
c = pd.read_csv(TABLES / "E3_04_comparisons.csv", keep_default_na=False)
for _, r in c[c["kind"] == "skipped"].iterrows():
    L.append(f"  SKIPPED {r['dataset']}: {r['note']}")
b = pd.read_csv(TABLES / "E3_05_reversal_main.csv")
for _, r in b.iterrows():
    L.append(f"  {r['treatment_effect']:40s} vs {r['checked_against']:28s} {r['kind']:22s} genes {int(r['genes']):4d} "
             f"rho {r['rho']:+.3f} reversed {r['reversed']:.2f} p {r['p']:.3f}  FXN {r['FXN_log2FC']}")
lk = pd.read_csv(TABLES / "E3_05_lincs_link.csv")
L += ["", "  Treatments that are also LINCS drugs:"] + ["    " + x for x in lk.to_string(index=False).splitlines()]
(TABLES / "E3_06_summary.txt").write_text("\n".join(L), encoding="utf-8")
print("\n".join(L))
print("\nSaved Tables\\E3_06_summary.txt. Experiment 3 scripts finished.")
