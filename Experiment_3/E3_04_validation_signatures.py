r"""
E3_04_validation_signatures.py  -  Experiment 3, step 4 (part B): what did REAL treatments do
to FRDA cells and mice? One "treatment effect" table per comparison, gene by gene.

Each table has the same columns as an Experiment 1 fingerprint (gene_id = NCBI human gene,
symbol, log2FoldChange = treated vs untreated, score, pvalue, padj), so E3_05 can lay it
over the FRDA fingerprints and ask: did the treatment push the FRDA genes back?
Where a dataset also has healthy samples, its own FRDA-vs-healthy signature is made too
("own_..."), so each treatment can also be checked against the disease in the same lab and cells.

Comparisons (sample counts are checked and printed when it runs)
  RNA-seq, DESeq2 on NCBI raw counts (ncbi_counts\*_NCBI.tsv.gz, keyed by NCBI gene id):
  GSE42960  patient blood cells (PBMC), 2 FRDA patients, each untreated and 10 mM nicotinamide
            V_GSE42960_nicotinamide      nicotinamide vs untreated, paired by patient (2 vs 2: very weak)
  GSE99400  lymphoblastoid cell lines: GM15850 = FRDA, GM15851 = healthy (Cellosaurus: GAA < 30
            on both copies; GEO labels both "FRDA", which is wrong for GM15851). 4 replicates each.
            V_GSE99400_<Syn-TEF1|JQ1|PA1|PA1+JQ1>   each drug vs DMSO, FRDA line only (4 vs 4)
            own_GSE99400_LCL             FRDA line vs healthy line, DMSO only (4 vs 4)
  GSE145115 skin fibroblasts: GM78 = GM04078 (FRDA), GM40 = GM03440 (healthy) (paper: PMC7939392)
            V_GSE145115_A196_<1|5|10>uM  A-196 vs DMSO, FRDA line (3 vs 3)
            V_GSE145115_SGC2043_10uM     SGC2043 vs DMSO: an INACTIVE look-alike of A-196 (negative control)
            own_GSE145115_fibroblast     FRDA line vs healthy line, untreated + DMSO (6 vs 6, vehicle in model)
  GSE226646 muscle biopsies (Experiment 1 cleaned counts): 7 FRDA patients before and after EPO
            V_GSE226646_EPO              after vs before EPO, paired by patient (7 vs 7)
  Chips, limma-style test (as in Experiment 1):
  GSE10745  KIKI knock-in FRDA mice and normal mice, HDAC inhibitor "compound 106" or vehicle,
            heart, cerebellum, brain, 4 per group
            V_GSE10745_HDACi_<tissue>    KIKI treated vs KIKI vehicle (4 vs 4)
            D_GSE10745_HDACi_<tissue>    normal treated vs normal vehicle (drug effect in healthy mice: check)
            own_GSE10745_<tissue>        KIKI vehicle vs normal vehicle (4 vs 4)
  GSE98790  Experiment 1 mice: frataxin switched back on ("rescue"), POSITIVE CONTROL
            V_GSE98790_rescue_<tissue>   rescue (weeks 4R, 8R after Dox stopped) vs knockdown still on
                                         Dox at the same age (weeks 16, 20), week in the model
            R_GSE98790_rescue_vs_normal_<tissue>  rescue vs knockdown never given Dox (did it fully return?)
  GSE271798 shFxn mouse hearts +/- NR or NMN (NAD+ boosters), 3 cohorts (A, F, B). One old-style Excel
            (.xls) file per sample: needs the package xlrd (if missing, this set is skipped with a message).
            V_GSE271798_<NR|NMN>         treated knockdown vs untreated knockdown, cohort in model
            own_GSE271798_heart          untreated knockdown vs normal, cohort in model
  GSE65399  NOT USABLE: the downloaded series holds iPSC, neural progenitors and fetal tissues
            only, no FRDA vs control and no drug arm (checked 5 Dec 2026).

Reads   Raw Data\GEO\<set>\samples.csv, ncbi_counts\, matrix\, soft\, suppl\;
        Experiment_1\Tables\E1_03_clean\GSE226646 + GSE98790, E1_01_samples_*, E1_02_*
Writes  Tables\validation_signatures\<name>.csv   (one per comparison)
        Tables\E3_04_comparisons.csv              (who is compared, counts, FXN change, genes changed)
        Tables\E3_04_run_log.txt

Run:  %run "F:\FRDA\Experiments\Experiment_3\Python codes\E3_04_validation_signatures.py"
Time: about 5-15 minutes (DESeq2 fits).
"""
import sys
import re
import gzip
import tarfile
import importlib
import warnings
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import E3_00_settings
importlib.reload(E3_00_settings)
from E3_00_settings import *  # noqa
warnings.filterwarnings("ignore", category=UserWarning)
warnings.filterwarnings("ignore", category=RuntimeWarning)
warnings.filterwarnings("ignore", category=FutureWarning)
np.seterr(all="ignore")

# Experiment 1 helpers (limma-style test, GEO readers, gene maps). Only read, nothing changed there.
sys.path.insert(0, str(E1 / "Python codes"))
os.environ.setdefault("E1_OUT", str(E1))
import E1_00_settings as e1
importlib.reload(e1)

import pydeseq2
_v = tuple(int(x) for x in pydeseq2.__version__.split(".")[:2])
NEW_API = _v >= (0, 5)
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

banner("E3_04  Treatment effects in the Group 3 sets (+ EPO, rescue)  " + stamp())
LOG = TABLES / "E3_04_run_log.txt"
LOG.write_text(f"E3_04 run {stamp()}  (pydeseq2 {pydeseq2.__version__})\n", encoding="utf-8")
SYM = e1.human_symbols()
FXN = 2395
MIN_COUNT = 10
LOW_FRACTION = 0.25       # chips: drop the lowest 25% of genes by average level (as Experiment 1)
COMP = []


def load_map(name, key, val, keytype=str):
    d = pd.read_csv(E1_TABLES / f"E1_02_map_{name}.csv", dtype={key: keytype}, keep_default_na=False, na_values=[""])
    return pd.Series(d[val].values, index=d[key].values)


def save(name, res, info):
    """res: DataFrame indexed by NCBI human gene id with log2FoldChange, score, pvalue, padj."""
    t = e1.fingerprint_table(res, SYM)
    t.to_csv(VAL_DIR / f"{name}.csv", index=False)
    fx = t[t["gene_id"] == FXN]
    info.update({"name": name, "genes_tested": len(t), "genes_changed_padj05": int((t["padj"] < 0.05).sum()),
                 "FXN_log2FC": round(float(fx["log2FoldChange"].iloc[0]), 3) if len(fx) else np.nan,
                 "FXN_padj": float(fx["padj"].iloc[0]) if len(fx) else np.nan})
    COMP.append(info)
    fxs = (f"FXN log2FC {info['FXN_log2FC']:+.2f} (padj {info['FXN_padj']:.2g})" if len(fx) else "FXN not measured")
    log(f"  {name}: {info['n_treated']} vs {info['n_control']}; genes {len(t):,}; changed {info['genes_changed_padj05']:,}; {fxs}", LOG)


def deseq(counts, meta, factors):
    """counts: genes x samples (integers). meta: index = sample, column 'condition' (treated/control)
    plus the other factors. factors: model terms with 'condition' LAST. Returns results by gene id."""
    counts = counts[meta.index]
    small = int(meta["condition"].value_counts().min())
    counts = counts[(counts >= MIN_COUNT).sum(axis=1) >= small]
    md = meta[list(factors)].astype(str).copy()
    if NEW_API:
        md["condition"] = pd.Categorical(md["condition"], categories=["control", "treated"])
        dds = DeseqDataSet(counts=counts.T.round().astype(int), metadata=md, design="~" + " + ".join(factors),
                           refit_cooks=True, quiet=True)
    else:
        dds = DeseqDataSet(counts=counts.T.round().astype(int), metadata=md, design_factors=list(factors),
                           ref_level=["condition", "control"], refit_cooks=True, quiet=True)
    dds.deseq2()
    st = DeseqStats(dds, contrast=["condition", "treated", "control"], quiet=True)
    st.summary()
    r = st.results_df.rename(columns={"stat": "score"})
    r.index = r.index.astype(int)
    return r


def limma(Y, meta, covars):
    D = e1.make_design(meta, covars, case="treated", control="control")
    return e1.limma_like(Y[meta.index], D, "condition")


def ncbi_counts(gse):
    f = find_one(GEO / gse / "ncbi_counts", "*_raw_counts_*NCBI.tsv.gz")
    c = pd.read_csv(f, sep="\t", index_col=0)
    c.index = c.index.astype(int)
    return c


def samples(gse):
    s = pd.read_csv(GEO / gse / "samples.csv", keep_default_na=False)
    return s.set_index("geo_accession")      # GEO sample id (GSM...), = column names of the count tables


def base(dataset, kind, what, cells, matches, own, lincs, nt, nc, note=""):
    return {"dataset": dataset, "kind": kind, "treatment": what, "cells": cells, "matched_fingerprints": matches,
            "own_signature": own, "lincs_names": lincs, "n_treated": nt, "n_control": nc, "note": note}


# ============================================================== GSE42960 nicotinamide, PBMC
g = "GSE42960"
log(f"\n{g}", LOG)
s = samples(g)
meta = pd.DataFrame(index=s.index)
meta["patient"] = ["P" + re.search(r"FRDA(\d+)", t).group(1) for t in s["title"]]
meta["condition"] = ["treated" if ("nico" in t.lower() or t.upper().endswith("NB")) else "control" for t in s["title"]]
log(f"  samples: {dict(zip(s['title'], meta['condition']))}", LOG)
r = deseq(ncbi_counts(g), meta, ["patient", "condition"])
save("V_GSE42960_nicotinamide", r, base(g, "treatment", "nicotinamide 10 mM, 3 days", "PBMC (blood)",
     "fp06_blood", "", "nicotinamide", 2, 2, "2 patients, paired; no healthy samples; very weak"))

# ============================================================== GSE99400 Syn-TEF1 etc., LCL
g = "GSE99400"
log(f"\n{g}", LOG)
s = samples(g)
c = ncbi_counts(g)
lines = [re.search(r"(GM1585\d)", t).group(1) for t in s["title"]]
trt = [re.sub(r"_GM1585\d.*$", "", t).replace("1000nM_", "") for t in s["title"]]
S = pd.DataFrame({"line": lines, "trt": trt}, index=s.index)
log(f"  groups (line x treatment): {S.groupby(['line', 'trt']).size().to_dict()}", LOG)
FR, HE = "GM15850", "GM15851"
# JQ1 in LINCS: drug name BRD-K54606188, alias "JQ1-(+)" (the active form), in E2_03_drug_info.csv.
for drug in ["Syn-TEF1", "JQ1", "PA1", "PA1+JQ1"]:
    m = S[(S.line == FR) & S.trt.isin([drug, "DMSO"])].copy()
    m["condition"] = np.where(m.trt == drug, "treated", "control")
    r = deseq(c, m, ["condition"])
    save(f"V_{g}_{drug}", r, base(g, "treatment", f"{drug} 1 uM, 24 h", "lymphoblastoid (blood)", "fp06_blood",
         f"own_{g}_LCL", "BRD-K54606188" if "JQ1" in drug else "", int((m.condition == "treated").sum()),
         int((m.condition == "control").sum()), "FRDA line GM15850 only"))
m = S[S.trt == "DMSO"].copy()
m["condition"] = np.where(m.line == FR, "treated", "control")      # 'treated' here = FRDA line (label only)
r = deseq(c, m, ["condition"])
save(f"own_{g}_LCL", r, base(g, "own FRDA vs healthy", "none (DMSO)", "lymphoblastoid (blood)", "fp06_blood", "",
     "", int((m.condition == "treated").sum()), int((m.condition == "control").sum()),
     "GM15850 FRDA vs GM15851 healthy (Cellosaurus CVCL_N248: GAA<30 both copies)"))

# ============================================================== GSE145115 A-196, fibroblasts
g = "GSE145115"
log(f"\n{g}", LOG)
s = samples(g)
c = ncbi_counts(g)
S = pd.DataFrame({"line": [t[:4] for t in s["title"]], "trt": [t[4:-1] for t in s["title"]]}, index=s.index)
log(f"  groups (line x treatment code): {S.groupby(['line', 'trt']).size().to_dict()}", LOG)
codes = {"1A": ("A196_1uM", "A-196 1 uM"), "5A": ("A196_5uM", "A-196 5 uM"), "10A": ("A196_10uM", "A-196 10 uM"),
         "10S": ("SGC2043_10uM", "SGC2043 10 uM (inactive look-alike)")}
for code, (short, what) in codes.items():
    m = S[(S.line == "GM78") & S.trt.isin([code, "dmso"])].copy()
    m["condition"] = np.where(m.trt == code, "treated", "control")
    r = deseq(c, m, ["condition"])
    save(f"V_{g}_{short}", r, base(g, "negative control" if code == "10S" else "treatment", what + ", 6 days",
         "skin fibroblasts", "fp05_skin", f"own_{g}_fibroblast", "A-196" if code != "10S" else "",
         int((m.condition == "treated").sum()), int((m.condition == "control").sum()),
         "FRDA line GM04078 (title GM78) only"))
m = S[S.trt.isin(["unt", "dmso"])].copy()
m["condition"] = np.where(m.line == "GM78", "treated", "control")
m["vehicle"] = np.where(m.trt == "dmso", "dmso", "none")
r = deseq(c, m, ["vehicle", "condition"])
save(f"own_{g}_fibroblast", r, base(g, "own FRDA vs healthy", "none (untreated + DMSO)", "skin fibroblasts",
     "fp05_skin", "", "", int((m.condition == "treated").sum()), int((m.condition == "control").sum()),
     "GM04078 FRDA vs GM03440 healthy; vehicle in model"))

# ============================================================== GSE226646 EPO, muscle
g = "GSE226646"
log(f"\n{g}", LOG)
cm = pd.read_csv(E1_CLEAN / f"{g}_matrix.csv.gz", index_col=0)
cm.index = cm.index.astype(int)
S = pd.read_csv(E1_TABLES / f"E1_01_samples_{g}.csv").set_index("sample")
m = S[S.condition.isin(["FRDA", "FRDA_EPO"])].copy()
m["condition"] = np.where(m.condition == "FRDA_EPO", "treated", "control")
m["donor"] = "D" + m["donor"].astype(str)
r = deseq(cm, m, ["donor", "condition"])
save(f"V_{g}_EPO", r, base(g, "treatment", "EPO (erythropoietin)", "muscle biopsy", "fp07_muscle", "", "",
     int((m.condition == "treated").sum()), int((m.condition == "control").sum()),
     "same 7 patients before/after; own signature = fp07_muscle itself"))

# ============================================================== GSE10745 HDACi, KIKI mice (chip)
g = "GSE10745"
log(f"\n{g}", LOG)
s = samples(g)
parts = s["title"].str.split("_", expand=True)
S = pd.DataFrame({"genotype": parts[0].values, "trt": parts[1].values, "tissue": parts[2].values}, index=s.index)
log(f"  groups: {S.groupby(['tissue', 'genotype', 'trt']).size().to_dict()}", LOG)
Y = e1.read_series_matrix(find_one(GEO / g / "matrix", "*series_matrix.txt.gz"))
plat = e1.read_soft_platform(find_one(GEO / g / "soft", "*family.soft.gz"))
m2h = load_map("mouse_to_human", "mouse_gene_id", "gene_id", int)
sym_m = load_map("symbol_mouse", "symbol", "mouse_gene_id")
ent = pd.to_numeric(plat.set_index("ID")["Entrez_Gene_ID"], errors="coerce")
by_sym = plat.set_index("ID")["Symbol"].map(sym_m)
mouse_id = ent.fillna(by_sym).dropna().astype(int)
human = mouse_id[mouse_id.isin(m2h.index)]
human = pd.Series(m2h.reindex(human.values).values, index=human.index).astype(int)
if np.nanmax(Y.values) > 50:
    Y = np.log2(Y.clip(lower=1))
Yg, info = e1.collapse_to_genes(Y, human)
log(f"  probes {info['rows_in']:,} -> with a human gene {info['rows_with_gene']:,} -> genes {info['genes_out']:,}", LOG)
TIS = {"H": ("heart", "fp08_mouse_heart,fp01_heart"), "CB": ("cerebellum", "fp09_mouse_cereb"),
       "B": ("brain", "fp09_mouse_cereb")}
for code, (tname, matches) in TIS.items():
    T = S[S.tissue == code]
    Yt = Yg[T.index]
    Yt = Yt[Yt.mean(axis=1) > Yt.mean(axis=1).quantile(LOW_FRACTION)]
    for kind, sel, tag, own in (("treatment", T.genotype == "KIKI", "V", f"own_{g}_{tname}"),
                                ("drug in healthy mice (check)", T.genotype == "WT", "D", "")):
        m = T[sel].copy()
        m["condition"] = np.where(m.trt == "t", "treated", "control")
        save(f"{tag}_{g}_HDACi_{tname}", limma(Yt, m, []),
             base(g, kind, "HDAC inhibitor compound 106", f"mouse {tname}", matches, own, "",
                  int((m.condition == "treated").sum()), int((m.condition == "control").sum()),
                  "KIKI knock-in mice" if tag == "V" else "normal mice"))
    m = T[T.trt == "c"].copy()
    m["condition"] = np.where(m.genotype == "KIKI", "treated", "control")
    save(f"own_{g}_{tname}", limma(Yt, m, []),
         base(g, "own FRDA vs healthy", "none (vehicle)", f"mouse {tname}", matches, "", "",
              int((m.condition == "treated").sum()), int((m.condition == "control").sum()), "KIKI vs normal, vehicle"))

# ============================================================== GSE98790 rescue (positive control)
g = "GSE98790"
log(f"\n{g}", LOG)
Y = pd.read_csv(E1_CLEAN / f"{g}_matrix.csv.gz", index_col=0)
Y.index = Y.index.astype(int)
S = pd.read_csv(E1_TABLES / f"E1_01_samples_{g}.csv").set_index("sample")
log(f"  rescue samples: {S[S.rescue].groupby(['tissue', 'group', 'week']).size().to_dict()}", LOG)
AGE = {4: 16, 8: 20}      # assumed: Dox stopped at week 12, so 4R = age 16 weeks, 8R = age 20 weeks
MT = {"Heart": ("heart", "fp08_mouse_heart,fp01_heart"), "Cerebellum": ("cerebellum", "fp09_mouse_cereb"),
      "Dorsal root ganglion": ("drg", "fp10_mouse_drg")}
for tissue, (tname, matches) in MT.items():
    T = S[S.tissue == tissue]
    resc = T[T.rescue & (T.genotype == "TG")].copy()
    resc["age"] = resc.week.map(AGE)
    kd = T[~T.rescue & (T.group == "TG_Dox") & T.week.isin([16, 20])].copy()
    kd["age"] = kd.week
    m = pd.concat([resc.assign(condition="treated"), kd.assign(condition="control")])
    m["age"] = "w" + m["age"].astype(str)
    Yt = Y[T.index]                    # low-level filter over all samples of this tissue
    Yt = Yt[Yt.mean(axis=1) > Yt.mean(axis=1).quantile(LOW_FRACTION)]
    save(f"V_{g}_rescue_{tname}", limma(Yt, m, ["age"]),
         base(g, "positive control", "frataxin switched back on", f"mouse {tname}", matches, "", "",
              len(resc), len(kd), "rescue (4R, 8R) vs knockdown on Dox at weeks 16, 20; age in model"))
    nd = T[~T.rescue & (T.group == "TG_ND") & T.week.isin([16, 20])].copy()
    nd["age"] = nd.week
    m = pd.concat([resc.assign(condition="treated"), nd.assign(condition="control")])
    m["age"] = "w" + m["age"].astype(str)
    save(f"R_{g}_rescue_vs_normal_{tname}", limma(Yt, m, ["age"]),
         base(g, "did rescue return to normal (check)", "frataxin switched back on", f"mouse {tname}", matches, "",
              "", len(resc), len(nd), "rescue vs knockdown never given Dox, weeks 16, 20"))

# ============================================================== GSE271798 NR / NMN, mouse heart
# One old-style Excel file per sample (inside suppl\GSE271798_RAW.tar, named GSM..._<id>.xls.gz),
# one sheet, columns: gene_id (mouse Ensembl ENSMUSG...) and one value column (normalised level,
# not whole counts), read 5 Dec 2026. Values are put on a log2 scale and tested with the limma-style test.
# Groups from the sample titles: Tg = shFxn knockdown, WT = normal; NR / NMN = treatment (else none);
# cohort = "F" if the title has an F part, otherwise A or B (first letter of the last part).
g = "GSE271798"
log(f"\n{g}", LOG)
try:
    import xlrd  # noqa: F401
    HAVE_XLRD = True
except ImportError:
    HAVE_XLRD = False
if not HAVE_XLRD:
    log("  SKIPPED: the package xlrd is needed to read its .xls files. In the Nvidia_CUDML env run:\n"
        '      pip install "xlrd==2.0.1"\n  then run E3_04 again.', LOG)
    skipped = base(g, "skipped", "NR / NMN", "mouse heart", "fp08_mouse_heart,fp01_heart", "", "", 0, 0, "xlrd missing")
    skipped["name"] = f"V_{g}_NR_NMN"
    COMP.append(skipped)
else:
    import io
    s = samples(g)
    S = pd.DataFrame(index=s.index)
    tok = s["title"].str.split("_")
    S["genotype"] = tok.str[0].values
    S["trt"] = [("NR" if "NR" in t else "NMN" if "NMN" in t else "none") for t in tok]
    S["cohort"] = [("F" if "F" in t else t[-1][0]) for t in tok]
    log(f"  groups (genotype, treatment, cohort): {S.groupby(['genotype', 'trt', 'cohort']).size().to_dict()}", LOG)
    cols = {}
    with tarfile.open(find_one(GEO / g / "suppl", "*_RAW.tar")) as tf:
        for member in sorted(tf.getnames()):
            gsm = Path(member).name.split("_")[0]
            with tf.extractfile(member) as fh:
                df = pd.read_excel(io.BytesIO(gzip.decompress(fh.read())), sheet_name=0, engine="xlrd")
            df = df.dropna(subset=[df.columns[0]])
            cols[gsm] = pd.Series(pd.to_numeric(df.iloc[:, 1], errors="coerce").values,
                                  index=df.iloc[:, 0].astype(str).str.split(".").str[0].values)
    X = pd.DataFrame(cols)
    X = X[~X.index.duplicated(keep="first")]
    missing = sorted(set(S.index) - set(X.columns))
    log(f"  files read {X.shape[1]} (samples without a file: {missing or 'none'}); rows {len(X):,}", LOG)
    S = S.loc[[i for i in S.index if i in X.columns]]
    ens_m = load_map("ensembl_mouse", "ensembl", "mouse_gene_id")
    m2h = load_map("mouse_to_human", "mouse_gene_id", "gene_id", int)
    mid = ens_m.reindex(X.index).dropna().astype(int)
    mid = mid[mid.isin(m2h.index)]
    human = pd.Series(m2h.reindex(mid.values).values, index=mid.index).astype(int)
    Y = np.log2(X.clip(lower=0) + 1)
    Yg, info = e1.collapse_to_genes(Y, human)
    Yg = Yg[Yg.mean(axis=1) > Yg.mean(axis=1).quantile(LOW_FRACTION)]
    log(f"  rows {info['rows_in']:,} -> with a human gene {info['rows_with_gene']:,} -> genes {info['genes_out']:,}; "
        f"after low-level filter {len(Yg):,}", LOG)
    for drug in ("NR", "NMN"):
        m = S[(S.genotype == "Tg") & S.trt.isin([drug, "none"])].copy()
        m["condition"] = np.where(m.trt == drug, "treated", "control")
        save(f"V_{g}_{drug}", limma(Yg, m, ["cohort"]),
             base(g, "treatment", f"{drug} (NAD+ booster) in drinking water", "mouse heart",
                  "fp08_mouse_heart,fp01_heart", f"own_{g}_heart", "", int((m.condition == "treated").sum()),
                  int((m.condition == "control").sum()), "shFxn mice; cohort (A, F, B) in model"))
    m = S[S.trt == "none"].copy()
    m["condition"] = np.where(m.genotype == "Tg", "treated", "control")
    save(f"own_{g}_heart", limma(Yg, m, ["cohort"]),
         base(g, "own FRDA vs healthy", "none", "mouse heart", "fp08_mouse_heart,fp01_heart", "", "",
              int((m.condition == "treated").sum()), int((m.condition == "control").sum()),
              "shFxn vs normal, untreated; cohort in model"))

out = pd.DataFrame(COMP)
out.to_csv(TABLES / "E3_04_comparisons.csv", index=False)
banner(f"E3_04 finished: {len(out)} comparisons saved in Tables\\validation_signatures")
print(out[["name", "kind", "n_treated", "n_control", "genes_changed_padj05", "FXN_log2FC"]].to_string(index=False))
print(f"Log: {LOG}\nNext: E3_05_reversal_test.py")
