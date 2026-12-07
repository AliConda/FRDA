r"""
E3_01_check_inputs.py  -  Experiment 3, step 1: are all inputs there, and up to date?

What it checks
  1. Experiment 1 outputs: the 10 fingerprints, the "holds up" table, the cleaned muscle and
     mouse tables and their sample sheets (needed for the EPO and rescue tests), the gene maps.
  2. Experiment 2 outputs: the known-drug table, drug info, the drug x cell-line table, the 20
     ranked lists (+ qc_pass versions) and the two combined lists.
  3. That E2_05 was re-run after the fix of 5 Dec (tied drugs must share one rank).
     If not, it stops and tells you to re-run E2_05 and E2_06 first.
  4. The Group 3 validation folders in Raw Data\GEO.
  5. Prints the known FRDA drugs: which count as positives, and in which lists they appear.

Reads   Experiment_1\Tables, Experiment_2\Tables, Raw Data\GEO (only reads)
Writes  Tables\E3_01_input_check.csv, Tables\E3_01_known_drugs.csv

Run:  %run "F:\FRDA\Experiments\Experiment_3\Python codes\E3_01_check_inputs.py"
Time: under 1 minute.
"""
import sys
import importlib
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import E3_00_settings
importlib.reload(E3_00_settings)
from E3_00_settings import *  # noqa

banner("E3_01  Check inputs  " + stamp())
rows = []


def check(what, ok, detail=""):
    rows.append({"check": what, "ok": bool(ok), "detail": detail})
    print(f"{'OK     ' if ok else 'PROBLEM'} {what}  {detail}")


# 1. Experiment 1 --------------------------------------------------------------------
for fp in FINGERPRINTS:
    check(f"E1 fingerprint {fp}", (E1_FP / f"{fp}.csv").exists())
for f in ["E1_09_holds_up.csv", "E1_02_human_genes.csv", "E1_02_map_mouse_to_human.csv",
          "E1_02_map_symbol_human.csv", "E1_02_map_ensembl_human.csv",
          "E1_02_map_symbol_mouse.csv", "E1_02_map_ensembl_mouse.csv",
          "E1_01_samples_GSE226646.csv", "E1_01_samples_GSE98790.csv"]:
    check(f"E1 {f}", (E1_TABLES / f).exists())
for f in ["GSE226646_matrix.csv.gz", "GSE98790_matrix.csv.gz"]:
    check(f"E1 cleaned table {f}", (E1_CLEAN / f).exists())
if (E1_TABLES / "E1_09_holds_up.csv").exists():
    check("trusted fingerprints (held up in Exp 1)", True, ", ".join(trusted_fingerprints()))

# 2. Experiment 2 --------------------------------------------------------------------
for f in ["E2_03_known_drugs_in_LINCS.csv", "E2_03_drug_info.csv", "E2_05_drug_by_cell_all.csv.gz",
          "E2_05_consensus_celltype_aware.csv", "E2_05_consensus_pooled.csv"]:
    check(f"E2 {f}", (E2_TABLES / f).exists())
n_lists = sum((E2_RANK / f"E2_05_{fp}_{m}.csv").exists() for fp in FINGERPRINTS for m in ("matched", "pooled"))
check("E2 ranked lists (20 expected)", n_lists == 20, f"{n_lists} found")
n_qc = sum((E2_RANK / "qc_pass_check" / f"E2_05_{fp}_{m}.csv").exists()
           for fp in FINGERPRINTS for m in ("matched", "pooled"))
check("E2 qc_pass ranked lists (20 expected)", n_qc == 20, f"{n_qc} found")

# 3. Was E2_05 re-run after the tie fix? ------------------------------------------------
rerun_ok = False
f = E2_RANK / "E2_05_fp07_muscle_matched.csv"
if f.exists():
    t = pd.read_csv(f)
    zero = t[t["ncs"] == 0]
    has_named = "named" in t.columns
    shared = len(zero) <= 1 or zero["rank"].nunique() == 1
    rerun_ok = has_named and shared
    check("E2_05 re-run after the 5 Dec tie fix", rerun_ok,
          f"muscle matched list: {len(zero)} drugs at NCS 0, sharing {zero['rank'].nunique()} rank value(s)")
drug_cell = E2_TABLES / "E2_05_drug_by_cell_all.csv.gz"
if drug_cell.exists():
    head = pd.read_csv(drug_cell, nrows=5)
    need = ["drug", "cell_iname", "cell_group", "n_sigs"] + [f"{s}__{fp}" for s in ("ncs", "spearman_bing", "spearman_lm")
                                                             for fp in FINGERPRINTS]
    miss = [c for c in need if c not in head.columns]
    check("E2_05_drug_by_cell_all.csv.gz has all score columns", not miss, f"missing: {miss}" if miss else "")

# 4. Group 3 folders -------------------------------------------------------------------
for g in ["GSE65399", "GSE145115", "GSE42960", "GSE99400", "GSE10745", "GSE271798"]:
    p = GEO / g
    files = [x.name for x in p.rglob("*") if x.is_file()] if p.exists() else []
    check(f"Group 3 folder {g}", p.exists() and (p / "samples.csv").exists(), f"{len(files)} files")

# 5. Known drugs -------------------------------------------------------------------------
if (E2_TABLES / "E2_03_known_drugs_in_LINCS.csv").exists():
    kd = known_drugs()
    lists = {}
    for fp in FINGERPRINTS:
        for m in ("matched", "pooled"):
            p = E2_RANK / f"E2_05_{fp}_{m}.csv"
            if p.exists():
                lists[f"{fp}_{m}"] = set(pd.read_csv(p, usecols=["drug"])["drug"])
    for c in ("celltype_aware", "pooled"):
        p = E2_TABLES / f"E2_05_consensus_{c}.csv"
        if p.exists():
            lists[f"combined_{c}"] = set(pd.read_csv(p, usecols=["drug"])["drug"])
    kd["in_lists"] = [sum(nm in s for s in lists.values()) for nm in kd["lincs_drug_name"]]
    kd["in_nerve_matched"] = [nm in lists.get("fp02_sensory_matched", set()) for nm in kd["lincs_drug_name"]]
    kd["in_blood_matched"] = [nm in lists.get("fp06_blood_matched", set()) for nm in kd["lincs_drug_name"]]
    kd["in_combined_celltype_aware"] = [nm in lists.get("combined_celltype_aware", set()) for nm in kd["lincs_drug_name"]]
    kd.to_csv(TABLES / "E3_01_known_drugs.csv", index=False)
    print("\nKnown FRDA drugs in LINCS (positives: main = label 'positive...', broad = main + 'uncertain'):")
    print(kd[["known_drug", "lincs_drug_name", "label", "main", "broad", "in_lists",
              "in_nerve_matched", "in_blood_matched", "in_combined_celltype_aware"]].to_string(index=False))
    check("known drugs found", len(kd) > 0, f"{kd['known_drug'].nunique()} drugs; main positives {int(kd['main'].sum())}, "
          f"broad {int(kd['broad'].sum())}, negative {int(kd['negative'].sum())}")

pd.DataFrame(rows).to_csv(TABLES / "E3_01_input_check.csv", index=False)
bad = [r["check"] for r in rows if not r["ok"]]
banner(f"E3_01 finished: {len(rows)} checks, {len(bad)} problem(s)")
if not rerun_ok:
    print("STOP: please re-run E2_05_drug_scores.py and E2_06_summary_figures.py first (Experiment 2 results file, section 4).")
for b in bad:
    print("  problem:", b)
print("Saved Tables\\E3_01_input_check.csv, Tables\\E3_01_known_drugs.csv. Next: E3_02_known_drug_test.py")
