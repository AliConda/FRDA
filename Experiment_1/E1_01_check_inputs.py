r"""
E1_01_check_inputs.py  -  Experiment 1, step 1: load and check the inputs.

What it does
  For each of the 6 core datasets it
    - opens the expression table and samples.csv,
    - builds a tidy sample sheet (one row per sample: column name in the table,
      GSM id, FRDA/control group, patient, age, sex, ... as available),
    - checks the numbers against the concept file (section 3 and step 5),
    - checks every sample in the sheet is a column in the table.
  It stops with a clear message if anything does not match.

Reads   F:\FRDA\Raw Data\GEO\<6 core sets>
Writes  Tables\E1_01_input_check.csv          (one line per check, OK / MISMATCH)
        Tables\E1_01_samples_<GSE>.csv         (tidy sample sheet per dataset)

Run in Jupyter:   %run "F:\FRDA\Experiments\Experiment_1\Python codes\E1_01_check_inputs.py"
Time: about 1-2 minutes (the blood table is large).
"""
import sys
import re
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from E1_00_settings import *  # noqa

banner("E1_01  Check inputs  " + stamp())
checks = []


def check(dataset, what, expected, found):
    ok = (expected == found)
    checks.append({"dataset": dataset, "check": what, "expected": expected, "found": found,
                   "result": "OK" if ok else "MISMATCH"})
    print(f"  [{'OK' if ok else 'MISMATCH'}] {what}: expected {expected}, found {found}")


def table_columns(path, sep):
    """Read only the header line of a (gzipped) table."""
    with gzip.open(path, "rt") as fh:
        return fh.readline().rstrip("\n").split(sep)


def s_number(name):
    """Sequencing sample number at the end of a library name, e.g. ..._S19 -> 19."""
    m = re.search(r"_S(\d+)$", str(name))
    return int(m.group(1)) if m else None


# ---------------------------------------------------------------- GSE305638 heart
g = "GSE305638"
print(f"\n{g}  iPSC heart cells")
s = samples_csv(g)
f = find_one(GEO / g / "suppl", "*GeneCounts_AllSamples.tsv.gz")
cols = [c for c in table_columns(f, "\t") if c]
# description_2 names the column; match on the _S<number> ending (unique per sample)
want = s["description_2"].str.split(":").str[-1].str.strip()
by_s = {s_number(c): c for c in cols}
sheet = pd.DataFrame({
    "sample": [by_s.get(s_number(w)) for w in want],
    "gsm": s["geo_accession"],
    "condition": s["characteristics_ch1_4"].map({"genotype: WT": "FRDA", "genotype: corrected": "control"}),
    "patient": "P" + s["characteristics_ch1"].str.replace("patient: ", "", regex=False),
    "cell_line": s["characteristics_ch1_2"].str.replace("cell line: ", "", regex=False),
})
# the GEO label for the FRDA lines is "WT" (meaning: the patient's own, unrepaired gene).
# Confirm with the title, which says Disease / Healthy:
title_cond = s["title"].str.contains("Disease").map({True: "FRDA", False: "control"})
check(g, "genotype label agrees with title (Disease/Healthy)", 18, int((title_cond == sheet["condition"]).sum()))
check(g, "samples", 18, len(sheet))
check(g, "FRDA / control", "9/9", f"{(sheet.condition=='FRDA').sum()}/{(sheet.condition=='control').sum()}")
check(g, "patients", 3, sheet["patient"].nunique())
check(g, "sample columns found in table", 18, int(sheet["sample"].isin(cols).sum()))
sheet.to_csv(TABLES / f"E1_01_samples_{g}.csv", index=False)

# ---------------------------------------------------------------- GSE319887 nerve
g = "GSE319887"
print(f"\n{g}  iPSC nerve-type cells")
s = samples_csv(g)
f = find_one(GEO / g / "suppl", "*_gene_counts.csv.gz")
cols = table_columns(f, ",")
ct_map = {"cell type: iPSC-derived sensory neurons": "sensory",
          "cell type: iPSC-derived neural crest cells": "neuralcrest",
          "cell type: iPSC-derived lower motor neurons": "motor"}
sheet = pd.DataFrame({
    "sample": s["description_2"].str.split(":").str[-1].str.strip(),
    "gsm": s["geo_accession"],
    "condition": s["characteristics_ch1_3"].map({"genotype: Diseased Friedreich's ataxia": "FRDA",
                                                  "genotype: Control isogenic corrected": "control"}),
    "cell_type": s["characteristics_ch1_2"].map(ct_map),
    "cell_line": s["characteristics_ch1"].str.replace("cell line: ", "", regex=False),
    "day": s["characteristics_ch1_5"].str.extract(r"(\d+)")[0].astype(int),
})
sheet["patient"] = sheet["cell_line"].str.replace("ic", "", regex=False)
check(g, "samples", 43, len(sheet))
check(g, "FRDA / control", "22/21", f"{(sheet.condition=='FRDA').sum()}/{(sheet.condition=='control').sum()}")
for ct, exp in [("sensory", "9/9"), ("neuralcrest", "9/8"), ("motor", "4/4")]:
    sub = sheet[sheet.cell_type == ct]
    check(g, f"{ct} FRDA / control", exp, f"{(sub.condition=='FRDA').sum()}/{(sub.condition=='control').sum()}")
check(g, "motor neurons come from FA2 only", "FA2", ",".join(sorted(sheet[sheet.cell_type=='motor'].patient.unique())))
check(g, "sample columns found in table", 43, int(sheet["sample"].isin(cols).sum()))
sheet.to_csv(TABLES / f"E1_01_samples_{g}.csv", index=False)

# ---------------------------------------------------------------- GSE104288 skin
g = "GSE104288"
print(f"\n{g}  skin fibroblasts")
s = samples_csv(g)
f = find_one(GEO / g / "ncbi_counts", "*_raw_counts_GRCh38.p13_NCBI.tsv.gz")
cols = table_columns(f, "\t")
age_txt = s["characteristics_ch1_3"].str.replace("sampling age: ", "", regex=False)
age = age_txt.str.extract(r"([\d.]+)\s*([yd])")
age_years = age[0].astype(float) / np.where(age[1] == "d", 365.25, 1.0)
sheet = pd.DataFrame({
    "sample": s["geo_accession"], "gsm": s["geo_accession"],
    "condition": s["characteristics_ch1"].map({"genotype: Friedreich's ataxia": "FRDA", "genotype: Control": "control"}),
    "age": age_years.round(3), "title": s["title"],
})
check(g, "samples", 35, len(sheet))
check(g, "FRDA / control", "18/17", f"{(sheet.condition=='FRDA').sum()}/{(sheet.condition=='control').sum()}")
check(g, "samples with age", 35, int(sheet["age"].notna().sum()))
check(g, "sample columns found in table", 35, int(sheet["sample"].isin(cols).sum()))
sheet.to_csv(TABLES / f"E1_01_samples_{g}.csv", index=False)

# ---------------------------------------------------------------- GSE102008 blood
g = "GSE102008"
print(f"\n{g}  whole blood  (reading the large table, please wait)")
s = samples_csv(g)
mat = read_series_matrix(find_one(GEO / g / "matrix", "*_series_matrix.txt.gz"))


def field(col, prefix):
    return s[col].astype(str).str.replace(prefix, "", regex=False).str.strip()


sheet = pd.DataFrame({
    "sample": s["geo_accession"], "gsm": s["geo_accession"],
    "status": field("characteristics_ch1_6", "status: "),
    "visit": field("characteristics_ch1_2", "sample number: "),
    "batch": field("characteristics_ch1_3", "batch: "),
    "site": field("characteristics_ch1_4", "site: "),
    "rin": pd.to_numeric(field("characteristics_ch1_5", "rin: "), errors="coerce"),
    "sex": field("characteristics_ch1_7", "Sex: "),
    "age": pd.to_numeric(field("characteristics_ch1_8", "age: "), errors="coerce"),
})
sheet["condition"] = sheet["status"].map({"Patient": "FRDA", "Control": "control", "Carrier": "carrier"})
sheet["use"] = (sheet["visit"] == "1") & (sheet["rin"] != 1)
check(g, "samples", 733, len(sheet))
check(g, "patient / carrier / control", "411/228/94",
      f"{(sheet.status=='Patient').sum()}/{(sheet.status=='Carrier').sum()}/{(sheet.status=='Control').sum()}")
check(g, "repeat-visit samples (2, 3, 1r)", 30, int((sheet.visit != "1").sum()))
check(g, "first-visit samples with RIN = 1", 8, int(((sheet.visit == "1") & (sheet.rin == 1)).sum()))
u = sheet[sheet.use]
check(g, "kept: patient / control / carrier", "382/93/220",
      f"{(u.status=='Patient').sum()}/{(u.status=='Control').sum()}/{(u.status=='Carrier').sum()}")
check(g, "kept samples missing age", 0, int(u["age"].isna().sum()))
check(g, "controls at UCLA site", 0, int(((sheet.status == "Control") & (sheet.site == "UCLA")).sum()))
check(g, "table rows (probes)", 22565, mat.shape[0])
check(g, "sample columns found in table", 733, int(sheet["sample"].isin(mat.columns).sum()))
sheet.to_csv(TABLES / f"E1_01_samples_{g}.csv", index=False)

# ---------------------------------------------------------------- GSE226646 muscle
g = "GSE226646"
print(f"\n{g}  muscle biopsies")
s = samples_csv(g)
f = find_one(GEO / g / "ncbi_counts", "*_raw_counts_GRCh38.p13_NCBI.tsv.gz")
cols = table_columns(f, "\t")
dis = s["characteristics_ch1_3"].str.replace("disease: ", "", regex=False)
trt = s["characteristics_ch1_4"].str.replace("treatment: ", "", regex=False)
cond = np.where(dis == "healthy", "control", np.where(trt == "rhuEPO", "FRDA_EPO", "FRDA"))
sheet = pd.DataFrame({"sample": s["geo_accession"], "gsm": s["geo_accession"], "title": s["title"],
                      "condition": cond,
                      "donor": s["characteristics_ch1_2"].str.replace("donor: ", "", regex=False).astype(int)})
check(g, "samples", 20, len(sheet))
check(g, "control / FRDA / FRDA after EPO", "6/7/7",
      f"{(sheet.condition=='control').sum()}/{(sheet.condition=='FRDA').sum()}/{(sheet.condition=='FRDA_EPO').sum()}")
same = set(sheet[sheet.condition == "FRDA"].donor) == set(sheet[sheet.condition == "FRDA_EPO"].donor)
check(g, "EPO samples are the same donors as FRDA", True, bool(same))
check(g, "sample columns found in table", 20, int(sheet["sample"].isin(cols).sum()))
sheet.to_csv(TABLES / f"E1_01_samples_{g}.csv", index=False)

# ---------------------------------------------------------------- GSE98790 mouse
g = "GSE98790"
print(f"\n{g}  mouse (Fxn knockdown)")
s = samples_csv(g)
mat = read_series_matrix(find_one(GEO / g / "matrix", "*_series_matrix.txt.gz"))
src = s["source_name_ch1"]                       # e.g. WK12_TG_Dox, WK4R_TG_DoxR
parts = src.str.extract(r"WK(\d+)(R?)_(TG|WT)_(DoxR|Dox|ND)")
sheet = pd.DataFrame({
    "sample": s["geo_accession"], "gsm": s["geo_accession"], "source": src,
    "week": parts[0].astype(int), "rescue": parts[1] == "R",
    "genotype": parts[2], "treatment": parts[3],
    "tissue": s["characteristics_ch1_6"].str.replace("tissue: ", "", regex=False),
})
sheet["group"] = sheet["genotype"] + "_" + sheet["treatment"]
check(g, "samples", 192, len(sheet))
check(g, "TG_Dox / TG_ND / WT_Dox / TG_DoxR", "60/60/48/24",
      "/".join(str((sheet.group == k).sum()) for k in ["TG_Dox", "TG_ND", "WT_Dox", "TG_DoxR"]))
check(g, "per tissue", "64/64/64", "/".join(str(v) for v in sheet.tissue.value_counts().sort_index().values))
for t in ["Heart", "Cerebellum", "Dorsal root ganglion"]:
    sub = sheet[(sheet.tissue == t) & sheet.week.isin(MOUSE_WEEKS_FP) & ~sheet.rescue]
    check(g, f"{t}: knockdown+Dox / no Dox, weeks 3-20", "16/16",
          f"{(sub.group=='TG_Dox').sum()}/{(sub.group=='TG_ND').sum()}")
check(g, "table rows (probes)", 25697, mat.shape[0])
check(g, "sample columns found in table", 192, int(sheet["sample"].isin(mat.columns).sum()))
sheet.to_csv(TABLES / f"E1_01_samples_{g}.csv", index=False)

# ---------------------------------------------------------------- summary
rep = pd.DataFrame(checks)
rep.to_csv(TABLES / "E1_01_input_check.csv", index=False)
bad = rep[rep.result != "OK"]
banner(f"E1_01 finished: {len(rep)} checks, {len(bad)} mismatches")
if len(bad):
    print(bad.to_string(index=False))
    print("\nSTOP: send this output to Claude before running E1_02.")
else:
    print("All checks OK. Next: E1_02_gene_id_map.py")
