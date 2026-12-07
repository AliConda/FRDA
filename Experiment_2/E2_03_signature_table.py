r"""
E2_03_signature_table.py  -  Experiment 2, step 3: describe every LINCS drug signature.

What it does
  1. Reads siginfo and keeps the drug signatures (pert_type = trt_cp), in the SAME ORDER as the
     columns of the big .gctx file (so E2_04 and E2_05 can line them up by position).
  2. Adds for each signature: drug name (cmap_name; the BRD id if no name), cell line, dose, time,
     quality flags (qc_pass, is_hiq), and which cell-line group it belongs to
     (nerve / fibroblast / blood / muscle / other).
  3. Lists the cell lines in each group, with how many signatures and drugs each has.
  4. Finds the known FRDA drugs (Reference\FRDA_known_drugs.csv, column lincs_pert_ids,
     plus bardoxolone methyl as the stand-in for omaveloxolone) and counts their signatures
     overall and in each group.

Reads   Raw Data\LINCS2020\siginfo_beta.txt, cellinfo_beta.txt, compoundinfo_beta.txt, the .gctx (IDs only)
        Raw Data\Reference\FRDA_known_drugs.csv
Writes  Tables\E2_03_signatures.csv.gz          (one row per drug signature, .gctx order)
        Tables\E2_03_cell_groups.csv            (group, cell line, counts)
        Tables\E2_03_fingerprint_cell_match.csv (fingerprint -> matched group -> drugs testable)
        Tables\E2_03_known_drugs_in_LINCS.csv   (known FRDA drugs found, with counts)
        Tables\E2_03_drug_info.csv              (drug name -> BRD ids, target, mechanism)

Run:  %run "F:\FRDA\Experiments\Experiment_2\Python codes\E2_03_signature_table.py"
Time: about 1-2 minutes.
"""
import sys
import importlib
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import E2_00_settings
importlib.reload(E2_00_settings)
from E2_00_settings import *  # noqa

banner("E2_03  Signature table, cell groups, known drugs  " + stamp())
cols = ["sig_id", "pert_id", "cmap_name", "pert_type", "cell_iname", "pert_idose", "pert_dose",
        "pert_dose_unit", "pert_itime", "pert_time", "qc_pass", "is_hiq", "tas", "nsample",
        "is_exemplar_sig"]
si = pd.read_csv(LINCS / "siginfo_beta.txt", sep="\t", usecols=cols, dtype=str, keep_default_na=False)
si = si[si["pert_type"] == "trt_cp"].drop(columns="pert_type")

f, mat, genes, sigs = open_gctx()
f.close()
si = si.drop_duplicates("sig_id").set_index("sig_id")
missing = pd.Index(sigs).difference(si.index)
if len(missing):
    raise ValueError(f"{len(missing)} .gctx signatures are not in siginfo (e.g. {list(missing[:3])})")
si = si.loc[sigs].reset_index()
si.insert(0, "col", np.arange(len(si)))
si["drug"] = np.where(si["cmap_name"].str.strip() == "", si["pert_id"], si["cmap_name"])
for c in ["qc_pass", "is_hiq", "is_exemplar_sig"]:
    si[c] = pd.to_numeric(si[c], errors="coerce").fillna(0).astype(int)
for c in ["tas", "pert_dose", "pert_time", "nsample"]:
    si[c] = pd.to_numeric(si[c], errors="coerce")

ci = read_cellinfo()
groups = cell_groups(ci)
line2group = {c: g for g, lines in groups.items() for c in lines}
si["cell_group"] = si["cell_iname"].map(line2group).fillna("other")
si.to_csv(TABLES / "E2_03_signatures.csv.gz", index=False, compression="gzip")
print(f"Drug signatures: {len(si):,}  drugs (by name): {si['drug'].nunique():,}  "
      f"BRD ids: {si['pert_id'].nunique():,}  cell lines: {si['cell_iname'].nunique()}")

# Cell groups ------------------------------------------------------------------
crow = []
for g, lines in groups.items():
    for c in lines:
        x = si[si["cell_iname"] == c]
        info = ci[ci["cell_iname"] == c]
        crow.append({
            "group": g, "cell_iname": c,
            "cellinfo_description": "; ".join(str(info.iloc[0][k]) for k in
                                              ["cell_type", "cell_lineage", "subtype", "cell_alias"]
                                              if str(info.iloc[0][k]) not in ("", '""', "unknown"))
            if len(info) else "not in cellinfo",
            "signatures": len(x), "qc_pass": int(x["qc_pass"].sum()),
            "drugs": x["drug"].nunique(),
            "drugs_with_3plus_sigs": int((x.groupby("drug").size() >= MIN_SIGS).sum()) if len(x) else 0,
            "times": "; ".join(f"{k} ({v})" for k, v in x["pert_itime"].value_counts().items()),
        })
cg = pd.DataFrame(crow)
tot = si.groupby("cell_group").agg(signatures=("sig_id", "size"), qc_pass=("qc_pass", "sum"),
                                   drugs=("drug", "nunique")).reset_index()
cg.to_csv(TABLES / "E2_03_cell_groups.csv", index=False)
print("\nCell-line groups:")
print(cg[["group", "cell_iname", "signatures", "qc_pass", "drugs"]].to_string(index=False))
print("\nTotals per group:\n" + tot.to_string(index=False))

# Fingerprint -> matched group: how many drugs can be ranked -----------------------
mrow = []
for fp in FINGERPRINTS:
    g = FP_MATCH[fp]
    for variant in QUALITY_VARIANTS:
        x = si if variant == "all" else si[si["qc_pass"] == 1]
        pooled = int((x.groupby("drug").size() >= MIN_SIGS).sum())
        if g is None:
            matched = None
            lines = ""
        else:
            xm = x[x["cell_group"] == g]
            matched = int((xm.groupby("drug").size() >= MIN_SIGS).sum())
            lines = ", ".join(groups[g])
        mrow.append({"fingerprint": fp, "quality": variant, "matched_group": g or "none",
                     "matched_lines": lines,
                     f"drugs_rankable_matched_{MIN_SIGS}plus_sigs": matched,
                     f"drugs_rankable_pooled_{MIN_SIGS}plus_sigs": pooled})
pd.DataFrame(mrow).to_csv(TABLES / "E2_03_fingerprint_cell_match.csv", index=False)

# Drug info -------------------------------------------------------------------
cpd = pd.read_csv(LINCS / "compoundinfo_beta.txt", sep="\t", dtype=str, keep_default_na=False)
cpd = cpd.replace('""', "")
dinfo = si.groupby("drug").agg(pert_ids=("pert_id", lambda v: ";".join(sorted(set(v)))),
                               signatures=("sig_id", "size"), cell_lines=("cell_iname", "nunique"),
                               qc_pass=("qc_pass", "sum")).reset_index()
tg = cpd.groupby("pert_id").agg(target=("target", lambda v: ";".join(sorted({t for t in v if t}))),
                                moa=("moa", lambda v: ";".join(sorted({t for t in v if t}))),
                                aliases=("compound_aliases", lambda v: ";".join(sorted({t for t in v if t}))))
def _join(ids, col):
    vals = set()
    for i in ids.split(";"):
        if i in tg.index and tg.at[i, col]:
            vals.update(tg.at[i, col].split(";"))
    return ";".join(sorted(vals))
for col in ["target", "moa", "aliases"]:
    dinfo[col] = dinfo["pert_ids"].apply(lambda s, c=col: _join(s, c))

# Known FRDA drugs ------------------------------------------------------------------
kd = pd.read_csv(REF / "FRDA_known_drugs.csv", keep_default_na=False)
krow = []
pid2drug = si.drop_duplicates("pert_id").set_index("pert_id")["drug"]
for _, r in kd.iterrows():
    ids = [i for i in str(r["lincs_pert_ids"]).split(";") if i]
    name, label = r["drug"], r["label"]
    if not ids and name in STAND_INS:
        name, ids = STAND_INS[name][0], STAND_INS[name][1]
        label = r["label"] + " (via stand-in for " + r["drug"] + ")"
    found = [i for i in ids if i in pid2drug.index]
    lincs_names = sorted({pid2drug[i] for i in found})
    x = si[si["drug"].isin(lincs_names)]
    row = {"known_drug": name, "label": label, "mechanism": r["mechanism"],
           "pert_ids_listed": ";".join(ids), "pert_ids_found": ";".join(found),
           "lincs_drug_name": ";".join(lincs_names), "signatures": len(x),
           "qc_pass": int(x["qc_pass"].sum()), "cell_lines": x["cell_iname"].nunique()}
    for g in groups:
        row[f"sigs_{g}"] = int((x["cell_group"] == g).sum())
    krow.append(row)
kn = pd.DataFrame(krow)
kn.to_csv(TABLES / "E2_03_known_drugs_in_LINCS.csv", index=False)
known_map = {}
for _, r in kn.iterrows():
    for nm in [n for n in r["lincs_drug_name"].split(";") if n]:
        known_map[nm] = f"{r['known_drug']} [{r['label']}]"
dinfo["known_FRDA_drug"] = dinfo["drug"].map(known_map).fillna("")
dinfo.to_csv(TABLES / "E2_03_drug_info.csv", index=False)

print(f"\nKnown FRDA drugs in the list: {len(kn)}; found in LINCS: {(kn['signatures'] > 0).sum()}")
print(kn[["known_drug", "label", "lincs_drug_name", "signatures"] + [f"sigs_{g}" for g in groups]]
      .to_string(index=False))
print("\nSaved Tables\\E2_03_signatures.csv.gz, E2_03_cell_groups.csv, E2_03_fingerprint_cell_match.csv,"
      " E2_03_known_drugs_in_LINCS.csv, E2_03_drug_info.csv")
print("Next: E2_04_score_signatures.py (the long one)")
