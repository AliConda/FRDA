r"""
E4_07_summary.py  -  Experiment 4, step 7: one-page summary of parts 1 and 2.

Reads only the tables written by E4_03, E4_04, E4_05 and E4_06 (no new analysis), and adds one
cross-check: using part 2's answer, how many datasets on disk could support severity ML.

Writes  Tables\E4_07_summary.txt

Run:  %run "F:\FRDA\Experiments\Experiment_4\Python codes\E4_07_summary.py"
Time: a few seconds.
"""
import sys
import importlib
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import E4_00_settings as S
importlib.reload(S)
import pandas as pd

T = S.TABLES
card = pd.read_csv(T / "E4_03_scorecard.csv", keep_default_na=False)
tally = pd.read_csv(T / "E4_03_tally.csv")
flow = pd.read_csv(T / "E4_04_cohort_flow.csv")
summ = pd.read_csv(T / "E4_05_summary.csv")
gain = pd.read_csv(T / "E4_05_gain.csv")
ext = pd.read_csv(T / "E4_05_extrapolation.csv", keep_default_na=False)
outr = pd.read_csv(T / "E4_06_external_result.csv")

L = []
add = L.append
add("EXPERIMENT 4 SUMMARY  (all numbers read from the Tables folder)")
add("=" * 70)
add("\nPART 1: every public FRDA dataset on disk")
for _, r in tally.iterrows():
    add("  %-62s %s" % (r["item"], r["count"]))
sev = card[pd.to_numeric(card.severity_people, errors="coerce").fillna(0) > 0]
add("\n  Datasets with a severity score (FRDA people with it):")
for _, r in sev.iterrows():
    add("    %s  %s people  (%s)" % (r.dataset, r.severity_people, r.tissue))
add("  Usable for severity ML: " + (", ".join(card.dataset[card.severity_ML == "yes"]) or "none"))
add("  Usable for diagnosis ML: " + (", ".join(card.dataset[card.diagnosis_ML == "yes"]) or "none"))

add("\nPART 2: severity (functional stage) from GSE102008 blood")
add("  Patients used: %d (filter steps in E4_04_cohort_flow.csv)" % flow.patients.iloc[-1])
full = summ[summ["size"] == summ["size"].max()].set_index("model")
names = {"A": "age + GAA", "B": "age + GAA + onset", "G": "genes only", "A+G": "age + GAA + genes",
         "B+G": "age + GAA + onset + genes", "G_age": "genes only, predicting AGE (check)"}
add("  R2 with all patients (mean of %d repeats of %d-fold CV):" % (S.N_REPEATS, S.N_FOLDS))
for m in ["A", "B", "G", "A+G", "B+G", "G_age"]:
    add("    %-38s R2 %.3f (SD %.3f)   Spearman %.3f" % (names[m], full.loc[m, "r2_mean"], full.loc[m, "r2_sd"],
                                                         full.loc[m, "spearman_mean"]))
g = gain[gain["size"] == gain["size"].max()]
for _, r in g.iterrows():
    add("  Gene gain %-14s at n=%d: %+.3f R2 (SD %.3f); repeats with any gain: %.0f%%"
        % (r["comparison"], r["size"], r.gain_mean, r.gain_sd, 100 * r.share_repeats_gain_above_0))
add("  Rough extrapolation (E4_05_extrapolation.csv):")
for _, r in ext.iterrows():
    w = (" [%s]" % r["warning"]) if r.get("warning") else ""
    add("    %s: n needed = %s%s" % (r["curve"], r["n_needed"], w))

add("\n  Outside check, GSE11204 children (n = %d), Spearman with ICARS:" % outr.children.iloc[0])
for _, r in outr.iterrows():
    add("    %-52s %+.2f (p = %.2g)" % (r.predictor, r.spearman_vs_ICARS, r.p_value))

# Cross-check: datasets that meet part 2's n
add("\nCROSS-CHECK")
row = ext[ext.curve.str.contains("over A")].iloc[0]
try:
    n_need = int(row["n_needed"])
    ok = card[pd.to_numeric(card.severity_people, errors="coerce").fillna(0) >= n_need]
    add("  Part 2 says genes need about %d patients with a severity score to add %.2f R2." % (n_need, S.GAIN_TARGET))
    add("  Datasets on disk with that many: " + (", ".join(ok.dataset) or "none"))
except ValueError:
    add("  Part 2: on the fitted trend, genes never add %.2f R2 over age + GAA (%s)." % (S.GAIN_TARGET, row["n_needed"]))
    add("  So, on this trend, no dataset on disk is big enough for blood genes to improve severity prediction.")

txt = "\n".join(L) + "\n"
open(T / "E4_07_summary.txt", "w", encoding="utf-8").write(txt)
S.say(txt)
S.say("Written:", T / "E4_07_summary.txt")
