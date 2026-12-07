r"""
E3_02_known_drug_test.py  -  Experiment 3, step 2: THE MAIN TEST.
Do the known FRDA drugs come near the top of the Experiment 2 lists, more than by chance?

Settings are exactly those of Experiment 2 (fixed before looking): CMap score (NCS), at least
3 signatures per drug, all 10 fingerprints. Nothing is re-ranked here; the lists are read as they are.

For every list (10 fingerprints x matched/pooled, plus the 2 combined lists) and for both
positive sets (main, broad; E3_00_settings):
  - AP          average precision of the known drugs in that list (ties: averaged over
                200 random orders inside each tie, so a tie never helps or hurts by luck)
  - baseline    the AP of a random ranking with the same number of drugs and known drugs
                (mean of 10,000 random rankings)
  - lift        AP / baseline (1 = no better than random)
  - p           share of the 10,000 random rankings with AP at least as high
  - ap_needed   the AP a list would need for p < 0.05: shows how weak a test with few known drugs is
  - auc         chance that a known drug sits above a random other drug (0.5 = random)
  - k           how many known drugs are in the list (the nerve lists have few)
Fair matched-vs-pooled comparison: the pooled list cut down to the drugs in the matched list,
so both have the same drugs and the same baseline.
Idebenone (failed phase III, label "negative") is reported separately: its percentile per list.

Reads   Experiment_2\Tables\rankings\*.csv, E2_05_consensus_*.csv, E2_03_known_drugs_in_LINCS.csv
Writes  Tables\E3_02_main_test.csv            (one row per list x positive set)
        Tables\E3_02_known_drug_places.csv    (each known drug's percentile in each list)
        Images\E3_02_main_test_lift.png

Run:  %run "F:\FRDA\Experiments\Experiment_3\Python codes\E3_02_known_drug_test.py"
Time: about 1 minute.
"""
import sys
import importlib
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import E3_00_settings
importlib.reload(E3_00_settings)
from E3_00_settings import *  # noqa
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

banner("E3_02  Main test: known drugs vs random (Experiment 2 settings)  " + stamp())
kd = known_drugs()
neg_names = set(kd.loc[kd["negative"], "lincs_drug_name"])


def load(fp, mode):
    t = pd.read_csv(E2_RANK / f"E2_05_{fp}_{mode}.csv", keep_default_na=False, na_values=[""])
    by = t["ranked_by"].iloc[0] if len(t) else "ncs"
    return t, by


lists = []   # (list name, table, score column, type, matched group)
for fp in FINGERPRINTS:
    for mode in ("matched", "pooled"):
        t, by = load(fp, mode)
        lists.append((f"{fp}_{mode}", t, by, mode, FP_MATCH[fp] or "none (pooled used)"))
    if FP_MATCH[fp] is not None:
        tm, _ = load(fp, "matched")
        tp, by = load(fp, "pooled")
        tp = tp[tp["drug"].isin(set(tm["drug"]))]
        lists.append((f"{fp}_pooled_same_drugs", tp, by, "pooled, cut to matched drugs", FP_MATCH[fp]))
for c in ("celltype_aware", "pooled"):
    t = pd.read_csv(E2_TABLES / f"E2_05_consensus_{c}.csv", keep_default_na=False, na_values=[""])
    lists.append((f"COMBINED_{c}", t, "mean_percentile", "combined", c))
ca = pd.read_csv(E2_TABLES / "E2_05_consensus_celltype_aware.csv", usecols=["drug"])
tp = pd.read_csv(E2_TABLES / "E2_05_consensus_pooled.csv", keep_default_na=False, na_values=[""])
lists.append(("COMBINED_pooled_same_drugs", tp[tp["drug"].isin(set(ca["drug"]))], "mean_percentile",
              "pooled combined, cut to cell-type-aware drugs", "celltype_aware drugs"))

rows, places = [], []
for name, t, col, kind, grp in lists:
    for which in POSITIVE_SETS:
        pm = positives(kd, which)
        res, found = test_list(t, col, pm)
        ide = t[t["drug"].isin(neg_names)]
        ide_pct = (t[col].rank(method="average") / t[col].notna().sum())[ide.index]
        rows.append({"list": name, "type": kind, "matched_group": grp, "score": col, "positives": which,
                     "drugs": res["n"], "known_in_list": res["k"], "AP": res["ap"], "baseline": res["baseline"],
                     "lift": res["lift"], "p": res["p"], "AP_needed_for_p05": res["ap_needed"],
                     "AUC": res["auc"], "median_percentile_known": res["median_pct"],
                     "idebenone_percentile": round(float(ide_pct.iloc[0]), 4) if len(ide_pct) else np.nan})
        if which == "broad":
            for _, f in found.iterrows():
                places.append({"list": name, **f.to_dict()})
    r = rows[-2]
    print(f"{name:40s} drugs {r['drugs']:6,}  known(main) {r['known_in_list']:2d}  AP {r['AP']:.4f}  "
          f"random {r['baseline']:.4f}  lift {r['lift']:.2f}  p {r['p']:.3f}  need {r['AP_needed_for_p05']:.4f}")

out = pd.DataFrame(rows)
out["p_adjusted_BH"] = np.nan
for which in POSITIVE_SETS:
    m = out["positives"] == which
    out.loc[m, "p_adjusted_BH"] = bh_adjust(out.loc[m, "p"].values)
out.round(5).to_csv(TABLES / "E3_02_main_test.csv", index=False)
pl = pd.DataFrame(places)
pl.pivot_table(index=["known_drug", "lincs_drug_name"], columns="list", values="percentile").reset_index() \
  .to_csv(TABLES / "E3_02_known_drug_places.csv", index=False)

# Chart: lift per list (main positives), number of known drugs written on each bar ---------------
m = out[(out["positives"] == "main") & out["known_in_list"].gt(0)].copy()
fig, ax = plt.subplots(figsize=(9, max(5, 0.28 * len(m))))
y = np.arange(len(m))[::-1]
colors = ["#c0504d" if p < 0.05 else "#4f81bd" for p in m["p"]]
ax.barh(y, m["lift"], color=colors)
for yi, (_, r) in zip(y, m.iterrows()):
    ax.text(r["lift"] + 0.05, yi, f"{int(r['known_in_list'])} known, p={r['p']:.2f}", va="center", fontsize=7)
ax.axvline(1, color="black", lw=0.8)
ax.set_yticks(y)
ax.set_yticklabels(m["list"], fontsize=7)
ax.set_xlabel("AP of known drugs / AP of a random ranking (1 = random)")
ax.set_title("Known FRDA drugs (main set) in the Experiment 2 lists. Red = p < 0.05")
fig.tight_layout()
fig.savefig(IMAGES / "E3_02_main_test_lift.png", dpi=150)
plt.close(fig)

n_sig = int(((out["positives"] == "main") & (out["p"] < 0.05)).sum())
n_tot = int(((out["positives"] == "main") & out["known_in_list"].gt(0)).sum())
banner(f"E3_02 finished: {n_sig} of {n_tot} lists have p < 0.05 (main positives, before correction)")
print("Saved Tables\\E3_02_main_test.csv, E3_02_known_drug_places.csv, Images\\E3_02_main_test_lift.png")
print("Next: E3_03_settings_grid.py")
