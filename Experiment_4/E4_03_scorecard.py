r"""
E4_03_scorecard.py  -  Experiment 4, step 3 (PART 1): score every public FRDA dataset on disk.

One row per dataset: 47 GEO sets + 1 ArrayExpress + 4 PRIDE + 3 Metabolomics Workbench.
Every number is counted from the files in Raw Data. The only hand-made input is the set of
reading rules in E4_00_settings (which field says FRDA / healthy, where the person ID is).

Columns of the scorecard (Tables\E4_03_scorecard.csv):
  dataset, source, data_type, species, kind (patient tissue / patient cells / iPSC / model ...),
  tissue (values with sample counts), technology, samples_total, samples_main (the main
  expression samples; e.g. the single-cell part of GSE305479 is listed apart),
  groups (every group label with its sample count; "unmatched" means a rule is missing),
  disease_samples / healthy_samples / carrier_samples / other_samples,
  disease_people / healthy_people / carrier_people  ("not stated" when GEO gives no person ID),
  people_with_2plus_samples (same person or cell line with 2+ samples: replicates, before/after a drug,
      or repeat visits; groups marked 'other' are left out),
  visit_field (e.g. GSE102008 "sample number"),
  clinical_fields (each field: disease samples with a value / disease samples),
  severity_people (FRDA people with a severity score), table_on_disk (which value table exists),
  overlap (samples also in another dataset, e.g. GEO SuperSeries),
  severity_ML, severity_reason, diagnosis_ML, diagnosis_reason, geo_title, pubmed_id, note.

The "usable" bar is fixed in E4_00 section 3 (before part 2): severity ML needs at least
SEVERITY_MIN FRDA people with a severity score in patient tissue; diagnosis ML needs at least
DIAG_MIN FRDA and DIAG_MIN healthy people (patient tissue or patient cells).

Writes  Tables\E4_03_scorecard.csv          the full table
        Tables\E4_03_group_counts.csv       one row per dataset x group
        Tables\E4_03_clinical_counts.csv    one row per dataset x clinical field
        Tables\E4_03_tally.csv              totals (how many datasets of each kind, usable, ...)
        Images\E4_03_people_per_dataset.png datasets from FRDA patients: FRDA people, and how many have a severity score

Run:  %run "F:\FRDA\Experiments\Experiment_4\Python codes\E4_03_scorecard.py"
Time: about 1-2 minutes (it reads the start of each SOFT file and some large tables).
"""
import sys
import json
import gzip
import importlib
from collections import Counter
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import E4_00_settings as S
importlib.reload(S)
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROLES = ["disease", "healthy", "carrier", "corrected", "treated", "other", "unmatched"]
cards, group_rows, clin_rows = [], [], []
gsm_of = {}


def fmt_counts(series, top=6):
    c = Counter(series)
    parts = ["%s (%d)" % (k, n) for k, n in c.most_common(top)]
    if len(c) > top:
        parts.append("+%d more" % (len(c) - top))
    return "; ".join(parts)


def norm_person(x):
    return x.str.lower().str.replace(r"\s+", "", regex=True)


def matrix_has_values(path):
    """True if a GEO series matrix has at least one data row (arrays do; RNA-seq ones are empty)."""
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        started = False
        for line in fh:
            if line.startswith("!series_matrix_table_begin"):
                started = True
                next(fh, None)               # header row
                row = next(fh, "")
                return bool(row.strip()) and not row.startswith("!series_matrix_table_end")
    return False


def geo_tables(acc):
    """Which value tables are on disk for a GEO set (read from the folder, not assumed)."""
    d = S.GEO / acc
    found = []
    mats = sorted((d / "matrix").glob("*series_matrix.txt.gz"))
    if any(matrix_has_values(m) for m in mats):
        found.append("series matrix values")
    if (d / "ncbi_counts").exists() and any((d / "ncbi_counts").iterdir()):
        found.append("NCBI counts")
    sup = [p.name for p in (d / "suppl").glob("*") if p.is_file()
           and p.name != "filelist.txt" and not p.name.endswith("_RAW.tar")] if (d / "suppl").exists() else []
    if sup:
        found.append("authors' files: " + ", ".join(sup))
    raw = [p.name for p in (d / "suppl").glob("*_RAW.tar")] if (d / "suppl").exists() else []
    if raw and not found:
        found.append("only raw per-sample archive: " + ", ".join(raw))
    return "; ".join(found) if found else "none"


def usable(card):
    """Apply the fixed bar from E4_00 section 3. Returns (sev, sev_reason, diag, diag_reason)."""
    human = card["species"].startswith("Homo sapiens")
    table = card["table_on_disk"] != "none" and not card["table_on_disk"].startswith("only raw")
    kind = card["kind"]
    if not human:
        why = "not human (%s)" % kind
        return "no", why, "no", why
    if not table:
        why = "no value table on disk (%s)" % card["table_on_disk"]
        return "no", why, "no", why

    def units(role):
        p = card[role + "_people"]
        if isinstance(p, (int, np.integer)):
            return int(p), "people"
        return int(card[role + "_samples"]), "samples (people not stated)"

    d_n, d_u = units("disease")
    h_n, h_u = units("healthy")
    # severity
    if kind != "patient tissue":
        sev, sev_r = "no", "not taken from patients' bodies (%s)" % kind
    elif card["severity_people"] in ("", None) or card["severity_people"] == 0:
        sev, sev_r = "no", "no severity score in the data (%d FRDA %s)" % (d_n, d_u)
    elif card["severity_people"] >= S.SEVERITY_MIN:
        sev, sev_r = "yes", "%d FRDA people with a severity score (bar %d)" % (card["severity_people"], S.SEVERITY_MIN)
    else:
        sev, sev_r = "no", "only %d FRDA people with a severity score (bar %d)" % (card["severity_people"], S.SEVERITY_MIN)
    # diagnosis
    if kind not in S.KINDS_HUMAN_PEOPLE:
        dg, dg_r = "no", "not people (%s: %d FRDA %s)" % (kind, d_n, "units" if d_u != "people" else "people")
        if card["disease_people"] not in ("not stated", ""):
            dg_r = "not people (%s from %s FRDA donors)" % (kind, card["disease_people"])
    elif d_n >= S.DIAG_MIN and h_n >= S.DIAG_MIN:
        dg, dg_r = "yes", "%d FRDA vs %d healthy %s (bar %d each)" % (d_n, h_n, d_u, S.DIAG_MIN)
    else:
        dg, dg_r = "no", "%d FRDA vs %d healthy %s (bar %d each)" % (d_n, h_n, d_u, S.DIAG_MIN)
    return sev, sev_r, dg, dg_r


# ---------------------------------------------------------------------------
# GEO sets
# ---------------------------------------------------------------------------
for acc in sorted(S.DATASETS):
    rule = S.DATASETS[acc]
    s = S.read_samples(acc)
    f = S.sample_fields(s)
    gsm_of[acc] = set(s["geo_accession"])
    keep = pd.Series(True, index=f.index)
    for fld, rx in (rule.get("keep") or {}).items():
        keep &= S.get_field(f, fld).str.contains(rx, case=False, regex=True)
    fk = f[keep]
    label, role = S.apply_groups(fk, rule["groups"])
    hdr = S.soft_header(acc)

    # what the not-kept samples are
    rest = ""
    if (~keep).any():
        what = S.get_field(f[~keep], "libsrc").where(S.get_field(f[~keep], "libsrc") != "",
                                                     S.get_field(f[~keep], "lib"))
        rest = "; also on GEO, not main: " + fmt_counts(what)

    # species, tissue, technology, data type
    species = fmt_counts(s["organism_ch1"])
    t = rule["tissue"]
    if isinstance(t, tuple):
        tissue = fmt_counts(S.extract(S.get_field(fk, t[0]), t[1]))
    elif t in fk.columns:
        tissue = fmt_counts(fk[t])
    else:
        tissue = t
    if "library_strategy" in s:
        tech = fmt_counts(s.loc[keep, "library_strategy"] + " / " + s.loc[keep, "instrument_model"])
        lib = s.loc[keep, "library_strategy"].str.lower()
        dtype = "small RNA" if lib.str.contains("mirna|ncrna").all() else (
            "CRISPR screen reads" if (lib == "other").all() else "RNA (genes)")
    else:
        ch = s["channel_count"].iloc[0]
        tech = "array, %s-colour: %s" % (ch, " + ".join(hdr["platforms"]) or fmt_counts(s["platform_id"]))
        dtype = "RNA (genes)"

    # people
    person = rule.get("person")
    pid = None
    if person:
        pid = norm_person(S.extract(S.get_field(fk, person[0]), person[1]))
    card = dict(dataset=acc, source="GEO", data_type=dtype, species=species, kind=rule["kind"],
                tissue=tissue, technology=tech, samples_total=len(s), samples_main=int(keep.sum()),
                groups=fmt_counts(label + " [" + role + "]", top=12) + rest)
    for r in ROLES:
        card[r + "_samples"] = int((role == r).sum())
    for r in ("disease", "healthy", "carrier"):
        if pid is not None:
            ids = pid[(role == r) & (pid != "")]
            card[r + "_people"] = int(ids.nunique())
        else:
            card[r + "_people"] = "not stated"
    if pid is not None:
        vc = pid[(pid != "") & (role != "other")].value_counts()
        card["people_with_2plus_samples"] = int((vc > 1).sum())
    else:
        card["people_with_2plus_samples"] = "not stated"
    vf = rule.get("visit")
    card["visit_field"] = (vf[2:] + ": " + fmt_counts(S.get_field(fk, vf))) if vf else ""

    # group table
    for (lab, rol), n in Counter(zip(label, role)).items():
        m = (label == lab) & (role == rol)
        group_rows.append(dict(dataset=acc, group=lab, role=rol, samples=int(n),
                               people=(int(pid[m & (pid != "")].nunique()) if pid is not None else "not stated")))

    # clinical fields among disease samples
    dis = role == "disease"
    parts, sev_mask = [], pd.Series(False, index=fk.index)
    for spec in rule.get("clinical", []):
        if isinstance(spec, tuple):
            name, fld, rx = spec
            vals = S.extract(S.get_field(fk, fld), rx)
        else:
            name, vals = spec, S.get_field(fk, "k:" + spec)
        have = S.is_present(vals) & dis
        n_people = (int(pid[have & (pid != "")].nunique()) if pid is not None else "not stated")
        clin_rows.append(dict(dataset=acc, field=name, disease_samples=int(dis.sum()),
                              disease_samples_with_value=int(have.sum()), disease_people_with_value=n_people,
                              is_severity_score="yes" if name in rule.get("severity", []) else "no"))
        parts.append("%s %d/%d" % (name, int(have.sum()), int(dis.sum())))
        if name in rule.get("severity", []):
            sev_mask |= have
    card["clinical_fields"] = "; ".join(parts) if parts else "none"
    if rule.get("severity"):
        card["severity_people"] = int(pid[sev_mask & (pid != "")].nunique()) if pid is not None else int(sev_mask.sum())
    else:
        card["severity_people"] = 0
    card["table_on_disk"] = geo_tables(acc)
    card["geo_title"] = hdr["geo_title"]
    card["pubmed_id"] = hdr["pubmed_id"]
    card["note"] = rule.get("note", "")
    if (role == "unmatched").any():
        card["note"] = (card["note"] + " " if card["note"] else "") + \
            "WARNING: %d samples matched no rule." % int((role == "unmatched").sum())
    cards.append(card)

# overlap between GEO sets (SuperSeries contain the samples of their sub-series)
for c in cards:
    mine = gsm_of[c["dataset"]]
    other = {a: len(mine & g) for a, g in gsm_of.items() if a != c["dataset"] and mine & g}
    c["overlap"] = "; ".join("%d also in %s" % (n, a) for a, n in sorted(other.items()))
    if other and sum(other.values()) >= len(mine) and all(len(gsm_of[a]) < len(mine) for a in other):
        c["overlap"] += " (all samples are in the sets named: a SuperSeries, not new data)"


# ---------------------------------------------------------------------------
# Other sources (each read by its own small reader)
# ---------------------------------------------------------------------------
def blank_card(acc):
    info = S.OTHER_SETS[acc]
    c = dict(dataset=acc, source=info["source"], data_type=info["data_type"], kind=info["kind"],
             tissue="", technology="", samples_total=0, samples_main=0, groups="",
             people_with_2plus_samples="not stated", visit_field="", clinical_fields="none",
             severity_people=0, table_on_disk="none", overlap="", geo_title="", pubmed_id="", note="")
    for r in ROLES:
        c[r + "_samples"] = 0
    for r in ("disease", "healthy", "carrier"):
        c[r + "_people"] = "not stated"
    return c


def put_groups(c, labels_roles, person=None):
    lab = pd.Series([x[0] for x in labels_roles]); rol = pd.Series([x[1] for x in labels_roles])
    c["groups"] = fmt_counts(lab + " [" + rol + "]", top=12)
    for r in ROLES:
        c[r + "_samples"] = int((rol == r).sum())
    if person is not None:
        person = pd.Series(person).str.lower()
        for r in ("disease", "healthy", "carrier"):
            c[r + "_people"] = int(person[rol == r].nunique())
    for (l, r), n in Counter(zip(lab, rol)).items():
        group_rows.append(dict(dataset=c["dataset"], group=l, role=r, samples=int(n),
                               people=(int(person[(lab == l) & (rol == r)].nunique()) if person is not None else "not stated")))


# E-MTAB-11296
c = blank_card("E-MTAB-11296"); fo = S.OTHER_SETS["E-MTAB-11296"]["folder"]
t = pd.read_csv(next(fo.glob("*.sdrf.txt")), sep="\t", dtype=str, keep_default_na=False)
c["species"] = fmt_counts(t["Characteristics[organism]"])
c["tissue"] = fmt_counts(t["Characteristics[cell type]"])
c["technology"] = fmt_counts(t["Comment[LIBRARY_STRATEGY]"])
c["samples_total"] = c["samples_main"] = len(t)
ri = t["Factor Value[RNA interference]"]
put_groups(c, [("FXN siRNA", "disease") if "fxn" in v.lower() else ("control siRNA", "healthy") for v in ri],
           person=None)
c["note"] = "%d iPSC lines (%s); disease column says: %s" % (
    t["Characteristics[cell line]"].nunique(), ", ".join(sorted(t["Characteristics[cell line]"].unique())),
    fmt_counts(t["Characteristics[disease]"]))
others = [p.name for p in fo.iterdir() if p.suffix.lower() not in (".txt", ".md")]
c["table_on_disk"] = ", ".join(others) if others else "none (authors gave only raw reads, FASTQ)"
cards.append(c)

# PXD044554 (muscle proteomics): only the sample table is on disk
c = blank_card("PXD044554"); fo = S.OTHER_SETS["PXD044554"]["folder"]
t = pd.read_csv(next(fo.glob("*.sdrf.tsv")), sep="\t", dtype=str, keep_default_na=False)
c["species"] = fmt_counts(t["characteristics[organism]"])
c["tissue"] = fmt_counts(t["characteristics[organism part]"])
c["technology"] = fmt_counts(t["comment[instrument]"])
c["samples_total"] = c["samples_main"] = len(t)
put_groups(c, [("pooled TMT runs (per-person groups not in the file)", "other")] * len(t))
c["clinical_fields"] = "age %d/%d; sex %d/%d" % (S.is_present(t["characteristics[age]"]).sum(), len(t),
                                                 S.is_present(t["characteristics[sex]"]).sum(), len(t))
others = [p.name for p in fo.iterdir() if not p.name.endswith((".tsv", ".md"))]
c["table_on_disk"] = ", ".join(others) if others else "none (results only in Proteome Discoverer files, 27 GB, skipped)"
cards.append(c)

# PXD045443 (K562 FXN knockout proteomics): groups from the authors' ReadMe
c = blank_card("PXD045443"); fo = S.OTHER_SETS["PXD045443"]["folder"]
txt = open(next(fo.glob("ReadMe*.txt")), encoding="utf-8", errors="replace").read()
import re
hits = re.findall(r"^\s*\S+\s+(sg\w+)-Rep\d+\s+(\S+)", txt, flags=re.M)
c["species"] = "Homo sapiens (from ReadMe: K562 cells)"
c["tissue"] = fmt_counts([h[1] for h in hits])
c["technology"] = "TMT mass spectrometry"
c["samples_total"] = c["samples_main"] = len(hits)
put_groups(c, [("FXN knockout", "disease") if "fxn" in h[0].lower() else ("control", "healthy") for h in hits])
ids = [p.name for p in fo.glob("*.mzIdentML")]
c["table_on_disk"] = "%d .mzIdentML files (peptide identifications, no amounts per sample)" % len(ids) if ids else "none"
c["note"] = "ReadMe: only these %d channels are relevant to the FXN paper." % len(hits)
cards.append(c)

# PXD006754 (mouse heart proteomics): groups from the authors' raw-file description sheet
c = blank_card("PXD006754"); fo = S.OTHER_SETS["PXD006754"]["folder"]
x = pd.read_excel(next(fo.glob("*.xlsx")), header=None)
cells = [str(v).strip().lower() for v in x.values.ravel()]
n_wt, n_ko = cells.count("wild-type"), cells.count("fxnko")
c["species"] = "Mus musculus (from README/sheet)"
c["tissue"] = "heart"
c["technology"] = "TMT mass spectrometry"
c["samples_total"] = c["samples_main"] = n_wt + n_ko
put_groups(c, [("FXN knockout", "disease")] * n_ko + [("wild type", "healthy")] * n_wt)
c["table_on_disk"] = ", ".join(p.name for p in fo.glob("*.xml")) + " (protein identifications)"
c["note"] = "TMT channels counted from the authors' sheet (%d time points listed)" % sum(
    1 for v in cells if v.endswith("weeks"))
cards.append(c)

# PXD070711 (iPSC neurons/heart cells proteomics): mzTab header only (file is ~375 MB)
c = blank_card("PXD070711"); fo = S.OTHER_SETS["PXD070711"]["folder"]
runs, mtype = [], ""
with open(fo / "mzTab.mzTab", encoding="utf-8", errors="replace") as fh:
    for line in fh:
        if line.startswith(("COM", "\n", "\r")) or not line.strip():
            continue
        if not line.startswith("MTD"):
            break
        p = line.rstrip("\n").split("\t")
        if len(p) >= 3 and p[1].endswith("-location"):
            runs.append(p[2].split("/")[-1])
        if len(p) >= 3 and p[1] == "mzTab-type":
            mtype = p[2]
c["species"] = "Homo sapiens (from README)"
c["tissue"] = "iPSC sensory neurons and cardiomyocytes (from README)"
c["technology"] = "mass spectrometry"
c["samples_total"] = c["samples_main"] = len(runs)
put_groups(c, [("MS runs (groups not stated in the file)", "other")] * len(runs))
c["table_on_disk"] = "mzTab, type '%s' (%d MS runs)" % (mtype, len(runs))
cards.append(c)

# Metabolomics Workbench
mw_ids = {}
for acc in ("ST001954", "ST002243", "ST002244"):
    c = blank_card(acc); fo = S.OTHER_SETS[acc]["folder"]
    d = json.load(open(fo / "factors.json", encoding="utf-8"))
    items = list(d.values()) if isinstance(d, dict) else d
    summ = json.load(open(fo / "summary.json", encoding="utf-8"))
    c["geo_title"] = summ.get("study_title", "")
    mw_ids[acc] = [x.get("local_sample_id", "") for x in items]
    fac = [x.get("factors", "") for x in items]
    lr = []
    for v in fac:
        lv = v.lower()
        if "patient" in lv:
            lr.append((v, "disease"))
        elif "control" in lv:
            lr.append((v, "healthy"))
        elif "carrier" in lv:
            lr.append((v, "carrier"))
        elif v.endswith(":-") or "qc" in lv:
            lr.append(("quality-control runs", "other"))
        elif "wild type" in lv:
            lr.append((v, "healthy"))
        else:
            lr.append((v, "other"))
    if acc == "ST001954":
        lr = [(v, "healthy") if "wild type" in v.lower() else (v, "other") for v, _ in lr]
    c["samples_total"] = c["samples_main"] = len(items)
    put_groups(c, lr)
    c["species"] = "Homo sapiens" if acc != "ST001954" else "Saccharomyces cerevisiae"
    c["tissue"] = fmt_counts([x.get("sample_source", "") for x in items])
    c["technology"] = "mass spectrometry (LC-MS)"
    tabs = sorted(p.name for p in fo.glob("*_datatable.tsv"))
    c["table_on_disk"] = ", ".join(tabs) if tabs else "none"
    c["clinical_fields"] = "none (factor field holds only the group)"
    if acc == "ST001954":
        c["note"] = "yeast strains; the frataxin (YFH1) status is not in the factor field"
    cards.append(c)
same = set(mw_ids["ST002243"]) == set(mw_ids["ST002244"])
for c in cards:
    if c["dataset"] in ("ST002243", "ST002244"):
        c["overlap"] = ("the same %d sample IDs are in ST002243 and ST002244" % len(mw_ids["ST002243"])
                        if same else "sample IDs differ between ST002243 and ST002244")

# ---------------------------------------------------------------------------
# Usability, tables, tally
# ---------------------------------------------------------------------------
for c in cards:
    c["severity_ML"], c["severity_reason"], c["diagnosis_ML"], c["diagnosis_reason"] = usable(c)

cols = ["dataset", "source", "data_type", "species", "kind", "tissue", "technology", "samples_total",
        "samples_main", "groups"] + [r + "_samples" for r in ROLES] + \
       ["disease_people", "healthy_people", "carrier_people", "people_with_2plus_samples", "visit_field",
        "clinical_fields", "severity_people", "table_on_disk", "overlap", "severity_ML", "severity_reason",
        "diagnosis_ML", "diagnosis_reason", "geo_title", "pubmed_id", "note"]
card = pd.DataFrame(cards)[cols]
card.to_csv(S.TABLES / "E4_03_scorecard.csv", index=False)
pd.DataFrame(group_rows).to_csv(S.TABLES / "E4_03_group_counts.csv", index=False)
pd.DataFrame(clin_rows).to_csv(S.TABLES / "E4_03_clinical_counts.csv", index=False)

superseries = card.overlap.str.contains("SuperSeries")
human = card.species.str.startswith("Homo sapiens")
tally = [
    ("datasets scored", len(card)),
    ("  of which GEO SuperSeries (no new samples)", int(superseries.sum())),
    ("human datasets", int(human.sum())),
    ("human, taken from patients' bodies (patient tissue)", int((human & (card.kind == "patient tissue")).sum())),
    ("human, patient cells grown in the lab", int((human & (card.kind == "patient cells (lab-grown)")).sum())),
    ("human, iPSC-derived", int((human & (card.kind == "iPSC-derived")).sum())),
    ("human, engineered (FXN switched off in non-patient cells)", int((human & (card.kind == "engineered human cells")).sum())),
    ("mouse / worm / yeast datasets", int((~human).sum())),
    ("datasets with ANY severity score", int((card.severity_people > 0).sum())),
    ("datasets with a repeat-visit field", int((card.visit_field != "").sum())),
    ("usable for severity ML (bar %d people)" % S.SEVERITY_MIN, int((card.severity_ML == "yes").sum())),
    ("usable for diagnosis ML (bar %d per group)" % S.DIAG_MIN, int((card.diagnosis_ML == "yes").sum())),
]
tal = pd.DataFrame(tally, columns=["item", "count"])
tal.to_csv(S.TABLES / "E4_03_tally.csv", index=False)

# ---------------------------------------------------------------------------
# Figure: human datasets, FRDA people (or samples) and how many have a severity score
# ---------------------------------------------------------------------------
h = card[human & card.kind.isin(S.KINDS_HUMAN_PEOPLE) & (card.disease_samples > 0) & ~superseries].copy()
h["frda_n"] = [p if isinstance(p, (int, np.integer)) else s for p, s in zip(h.disease_people, h.disease_samples)]
h["stated"] = [isinstance(p, (int, np.integer)) for p in h.disease_people]
h = h.sort_values("frda_n")
fig, ax = plt.subplots(figsize=(9, 0.38 * len(h) + 1.6))
y = np.arange(len(h))
BLUE, ORANGE = "#257de0", "#f47230"
ax.barh(y + 0.2, h.frda_n, height=0.38, color=BLUE, label="FRDA people (hatched = samples; people not stated)")
for yi, st, v in zip(y, h.stated, h.frda_n):
    if not st:
        ax.barh(yi + 0.2, v, height=0.38, color="none", edgecolor="white", hatch="///", linewidth=0)
ax.barh(y - 0.2, h.severity_people, height=0.38, color=ORANGE, label="... of them with a severity score")
for yi, v, sv in zip(y, h.frda_n, h.severity_people):
    ax.text(v + 3, yi + 0.2, str(v), va="center", fontsize=8, color="#191919")
    if sv:
        ax.text(sv + 3, yi - 0.2, str(sv), va="center", fontsize=8, color="#191919")
ax.set_yticks(y)
ax.set_yticklabels(["%s  (%s)" % (a, k) for a, k in zip(h.dataset, h.kind)], fontsize=8)
ax.axvline(S.SEVERITY_MIN, color="#666666", lw=1, ls="--")
ax.text(S.SEVERITY_MIN + 3, len(h) - 0.4, "bar for severity ML (%d)" % S.SEVERITY_MIN, fontsize=8, color="#666666")
ax.set_xlabel("number of FRDA people (or samples) in the dataset")
ax.set_title("Datasets from FRDA patients (tissue or patient cells): how many patients,\n"
             "and how many have a severity score", fontsize=10)
for sp in ("top", "right"):
    ax.spines[sp].set_visible(False)
ax.grid(axis="x", color="#e6e6e6", lw=0.6); ax.set_axisbelow(True)
ax.legend(loc="lower right", fontsize=8, frameon=False)
fig.tight_layout()
fig.savefig(S.IMAGES / "E4_03_people_per_dataset.png", dpi=200)
plt.close(fig)

S.say(tal.to_string(index=False))
S.say("")
S.say("Usable for severity ML:", ", ".join(card.loc[card.severity_ML == "yes", "dataset"]) or "none")
S.say("Usable for diagnosis ML:", ", ".join(card.loc[card.diagnosis_ML == "yes", "dataset"]) or "none")
warn = card[card.note.str.contains("WARNING")]
if len(warn):
    S.say("\nWARNING - samples with no group rule in:", ", ".join(warn.dataset))
S.say("\nWritten: Tables\\E4_03_scorecard.csv, E4_03_group_counts.csv, E4_03_clinical_counts.csv, "
      "E4_03_tally.csv; Images\\E4_03_people_per_dataset.png")
