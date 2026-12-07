r"""
E4_00_settings.py  -  Experiment 4 (how big is the FRDA data gap?): shared settings and helpers.

You do NOT need to run this file yourself. Every other E4_ script loads it.
(Running it only prints the folders, as a quick check.)

What is in here:
  1. Folder paths (inputs in Raw Data and Experiment_1, outputs in Experiment_4).
  2. Part 1 (score every dataset): how each dataset's samples are sorted into groups
     (FRDA / healthy / carrier / ...), where the person ID is, which clinical fields to count.
     These are only RULES for reading the files. Every number in the output tables is
     counted from the files by E4_03; nothing is typed in by hand.
  3. Part 1 bar for "usable for machine learning" (fixed before looking at part 2).
  4. Part 2 (severity ML on GSE102008 blood): the fixed choices.
  5. Small helpers used by several scripts.

Python env: Nvidia_CUDML (Python 3.9). Needs numpy, pandas, scipy, scikit-learn, matplotlib.
"""
import gzip
import os
import warnings
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

# ---------------------------------------------------------------------------
# 1. Folders
# ---------------------------------------------------------------------------
# FRDA_ROOT / E1_DIR / E4_OUT can be set as environment variables for testing elsewhere.
ROOT = Path(os.environ.get("FRDA_ROOT", r"F:\FRDA"))
RAW = ROOT / "Raw Data"
GEO = RAW / "GEO"
AE = RAW / "ArrayExpress"
PRIDE = RAW / "Proteomics"
MW = RAW / "Metabolomics"

E1 = Path(os.environ.get("E1_DIR", str(ROOT / "Experiments" / "Experiment_1")))
E1_CLEAN = E1 / "Tables" / "E1_03_clean"          # GSE102008 gene x sample table made in Exp 1

EXP = Path(os.environ.get("E4_OUT", str(ROOT / "Experiments" / "Experiment_4")))
TABLES = EXP / "Tables"
IMAGES = EXP / "Images"
FINDINGS = EXP / "Findings and conclusion"
DATA4 = TABLES / "E4_04_data"                     # part 2 model inputs (made by E4_04)
for _d in (TABLES, IMAGES, FINDINGS, DATA4):
    _d.mkdir(parents=True, exist_ok=True)

# ---------------------------------------------------------------------------
# 2. Part 1: rules for reading each dataset
# ---------------------------------------------------------------------------
# GROUP RULES. Each sample gets the FIRST rule that matches. A rule is
#     ({field: regex, field: regex, ...}, label, role)
# all fields in the dict must match (case is ignored). label None = use the field's own value.
# Fields:
#     "title", "source" (source_name_ch1), "text" (characteristics with no "key:"),
#     "ch2text" (two-colour arrays: the sample channel), "lib" (library_strategy),
#     "libsrc" (library_source), "any" (all of the above joined),
#     "k:<key>" = the characteristics field "<key>: value" (key in lower case).
# Roles (what the group means for ML):
#     disease  = FRDA people, FRDA cells, or the FRDA model (knockout/knockdown)
#     healthy  = healthy people / healthy cells / wild-type animals
#     carrier  = one-copy carriers (parents/siblings)
#     corrected= FRDA cells or animals with the defect fixed (gene edit, rescue)
#     treated  = given a drug or other treatment
#     other    = anything else (reference tissues, other cell types)
# A sample that matches no rule is put in "unmatched" and reported, so nothing hides.
#
# PERSON = (field, regex) to pull the person / donor / cell-line ID; None = not stated.
#     regex None = the whole field value. For animals and yeast/worms this is left None.
# CLINICAL = clinical fields to count among the disease samples:
#     "key" (a characteristics key), or (name, field, regex-with-one-group).
# SEVERITY = which of the CLINICAL names are a disease-severity score.
# KEEP = {field: regex} samples that are the main gene-expression samples (others are listed
#     separately, e.g. ChIP-seq or single-cell parts of the same GEO entry). None = all.
# TISSUE = field (or (field, regex)) to read the tissue/cell type from, or a fixed text.
# KIND = what the samples are:
#     "patient tissue"            taken straight from people's bodies (blood, muscle, plasma)
#     "patient cells (lab-grown)" cells from patients grown in a dish (fibroblasts, LCLs)
#     "iPSC-derived"              stem cells from patients turned into neurons/heart cells
#     "engineered human cells"    non-patient human cells with FXN switched off
#     "mouse model", "worm model", "yeast model"
KINDS_HUMAN_PEOPLE = ("patient tissue", "patient cells (lab-grown)")

CLIN_11204 = [
    ("age", "ch2text", r"from (\d+(?:\.\d+)?) yo"),
    ("sex", "ch2text", r"yo (?:healthy )?(male|female)"),
    ("onset age", "ch2text", r"onset= ?(\d+(?:\.\d+)?)"),
    ("diagnosis age", "ch2text", r"diagnosis = ?(\d+(?:\.\d+)?)"),
    ("ICARS", "ch2text", r"ICARS = ?(\d+(?:\.\d+)?)"),
    ("short GAA", "ch2text", r"short GAA = ?(\d+)"),
    ("long GAA", "ch2text", r"long GAA = ?(\d+)"),
]

DATASETS = {
    # ---------------- Group 1: core sets (Experiment 1) ----------------
    "GSE102008": dict(
        kind="patient tissue", tissue="source",
        groups=[({"k:status": "^patient"}, "FRDA", "disease"),
                ({"k:status": "^control"}, "healthy", "healthy"),
                ({"k:status": "^carrier"}, "carrier", "carrier")],
        person=("k:pidn", None),
        clinical=["age", "sex", "onset", "duration", "gaa1", "gaa2", "functional stage",
                  "site", "batch", "rin"],
        severity=["functional stage"], visit="k:sample number"),
    "GSE104288": dict(
        kind="patient cells (lab-grown)", tissue="k:tissue",
        groups=[({"k:genotype": "friedreich"}, "FRDA", "disease"),
                ({"k:genotype": "^control"}, "healthy", "healthy")],
        person=None, clinical=["sampling age"], severity=[]),
    "GSE226646": dict(
        kind="patient tissue", tissue="k:tissue",
        groups=[({"k:treatment": "epo"}, "FRDA after EPO", "treated"),
                ({"k:disease": "friedreich"}, "FRDA", "disease"),
                ({"k:disease": "healthy"}, "healthy", "healthy")],
        person=("k:donor", None), clinical=[], severity=[]),
    "GSE305638": dict(
        kind="iPSC-derived", tissue="k:cell type",
        groups=[({"k:genotype": "^wt$"}, "FRDA (GEO label 'WT')", "disease"),
                ({"k:genotype": "corrected"}, "FRDA gene-corrected", "corrected")],
        person=("k:patient", None), clinical=[], severity=[]),
    "GSE319887": dict(
        kind="iPSC-derived", tissue="k:cell type",
        groups=[({"k:genotype": "diseased"}, "FRDA", "disease"),
                ({"k:genotype": "corrected"}, "FRDA gene-corrected", "corrected")],
        person=("k:cell line", r"^(FA\d+)"), clinical=[], severity=[]),
    "GSE98790": dict(
        kind="mouse model", tissue="k:tissue",
        groups=[({"k:treated with": "rescue"}, "knockdown then rescue", "corrected"),
                ({"k:genotype/variation": "deficiency", "k:treated with": "^dox$"},
                 "Fxn knockdown (Dox)", "disease"),
                ({"k:genotype/variation": "deficiency", "k:treated with": "no dox"},
                 "transgenic, no Dox", "healthy"),
                ({"k:genotype/variation": "wild"}, "wild type + Dox", "other")],
        person=None, clinical=[], severity=[]),
    # ---------------- Group 3: drug-on-FRDA sets ----------------
    "GSE10745": dict(
        kind="mouse model", tissue=("text", r"^(.*?) from"),
        groups=[({"title": "^kiki_c"}, "KIKI, vehicle", "disease"),
                ({"title": "^kiki_t"}, "KIKI + compound 106", "treated"),
                ({"title": "^wt_c"}, "wild type, vehicle", "healthy"),
                ({"title": "^wt_t"}, "wild type + compound 106", "treated")],
        person=None, clinical=[], severity=[]),
    "GSE145115": dict(
        kind="patient cells (lab-grown)", tissue="k:cell type",
        groups=[({"title": r"^gm78(dmso|unt)"}, "FRDA line GM78, untreated/DMSO", "disease"),
                ({"title": r"^gm40"}, "healthy line GM40, untreated/DMSO", "healthy"),
                ({"title": r"^gm78"}, "GM78 + compound", "treated")],
        person=("title", r"^(GM\d\d)"), clinical=[], severity=[]),
    "GSE205526": dict(
        kind="patient cells (lab-grown)", tissue="k:tissue",
        groups=[({"title": "^utc-fa"}, "FRDA line, untreated", "disease"),
                ({"title": "^utc-wt"}, "healthy line, untreated", "healthy"),
                ({"any": "."}, "FRDA line + ASO/siRNA", "treated")],
        person=("source", None), clinical=[], severity=[]),
    "GSE239980": dict(
        kind="mouse model", tissue="k:tissue",
        groups=[({"k:genotype": "kiko"}, "KIKO", "disease"),
                ({"k:genotype": "^wt"}, "wild type", "healthy")],
        person=None, clinical=[], severity=[]),
    "GSE271798": dict(
        kind="mouse model", tissue="k:tissue",
        groups=[({"title": "^tg_(nr|nmn)"}, "Fxn knockdown + NR/NMN", "treated"),
                ({"title": "^tg"}, "Fxn knockdown", "disease"),
                ({"title": "^wt"}, "wild type", "healthy")],
        person=None, clinical=[], severity=[]),
    "GSE42960": dict(
        kind="patient cells (lab-grown)", tissue="k:tissue",
        groups=[({"title": r"(-ut|\.utb)$"}, "FRDA, untreated", "disease"),
                ({"any": "."}, "FRDA + nicotinamide", "treated")],
        person=("title", r"^(FRDA\d+)"), clinical=[], severity=[]),
    "GSE5040": dict(
        kind="patient cells (lab-grown)", tissue="lymphoblastoid cells (cell lines GM15850, GM15851)",
        groups=[({"text": "patient cells untreated"}, "FRDA line GM15850, untreated", "disease"),
                ({"text": "control cells untreated"}, "control line GM15851, untreated", "healthy"),
                ({"any": "."}, "+ polyamide", "treated")],
        person=("source", r"(GM\d+)"), clinical=[], severity=[]),
    "GSE65399": dict(
        kind="iPSC-derived", tissue="k:differentiation or tissue type",
        groups=[({"k:differentiation or tissue type": "fetal"}, "fetal tissues (reference)", "other"),
                ({"k:differentiation or tissue type": "undifferentiated"}, "iPSCs", "other"),
                ({"any": "."}, "iPSC-derived neural cells", "other")],
        person=None, clinical=[], severity=[],
        note="FRDA vs control is not labelled per sample. The phase I trial blood in the GEO summary "
             "is not among the GEO samples."),
    "GSE99400": dict(
        kind="patient cells (lab-grown)", tissue="lymphoblastoid cells (cell lines GM15850, GM15851)",
        groups=[({"k:cell line": "gm15850", "k:treatment": "dmso"}, "GM15850, DMSO", "disease"),
                ({"k:cell line": "gm15851", "k:treatment": "dmso"},
                 "GM15851, DMSO (GEO says FRDA; Exp 3 used it as the healthy line)", "healthy"),
                ({"any": "."}, "+ compound", "treated")],
        person=("k:cell line", r"(GM\d+)"), clinical=[], severity=[]),
    # ---------------- Group 4: other human FRDA ----------------
    "GSE105052": dict(
        kind="patient tissue", tissue="source",
        groups=[({"title": "^pat"}, "FRDA", "disease"),
                ({"title": "^control"}, "healthy", "healthy")],
        person=("title", r"(\d+)$"),
        clinical=["sex", "age", ("neuropathy yes/no", "k:neuropathy (yes", None),
                  ("cardiopathy yes/no", "k:cardiopathy (yes", None),
                  ("diabetes yes/no", "k:diabetes (yes", None),
                  ("GAA allele1/allele2", "k:gaa repetitions (allele1/allele2)", None)],
        severity=[]),
    "GSE108200": dict(
        kind="patient cells (lab-grown)", tissue="source",
        groups=[({"any": "."}, "FRDA line + FXN vs empty vector (two-colour)", "other")],
        person=None, clinical=[], severity=[]),
    "GSE11204": dict(
        kind="patient tissue", tissue=("ch2text", r"^(Total peripheral blood|Control lymphoblastoid cell line|Lymphoblastoid cell line)"),
        groups=[({"ch2text": "peripheral blood.*friedreich"}, "FRDA blood", "disease"),
                ({"ch2text": "peripheral blood.*healthy"}, "healthy blood", "healthy"),
                ({"ch2text": "^control lymphoblastoid"}, "healthy cell line (LCL)", "other"),
                ({"ch2text": "^lymphoblastoid.*patient"}, "FRDA cell line (LCL)", "other")],
        person=("title", r"vs\.\s*(.*?)(?:,|$)"),
        clinical=CLIN_11204, severity=["ICARS"]),
    "GSE133755": dict(
        kind="iPSC-derived", tissue="k:tissue",
        groups=[({"title": "ctrl"}, "control DRG organoids", "healthy")],
        person=None, clinical=[], severity=[]),
    "GSE148212": dict(
        kind="iPSC-derived", tissue="source",
        groups=[({"title": "ctrl"}, "control DRG organoids", "healthy")],
        person=None, clinical=[], severity=[]),
    "GSE171692": dict(
        kind="engineered human cells", tissue="k:cell type",
        groups=[({"k:treatment": "fxn sirna"}, "FXN siRNA", "disease"),
                ({"k:treatment": "negative"}, "control siRNA", "healthy")],
        person=None, clinical=[], severity=[]),
    "GSE200907": dict(
        kind="patient cells (lab-grown)", tissue="cells (type not stated in the GEO samples)",
        keep={"lib": "^rna-seq$"},
        groups=[({"k:genotype": "asnser"}, "FRDA, SIRT6 S46 variant", "disease"),
                ({"k:genotype": "^asn$"}, "FRDA, SIRT6 N46 variant", "disease")],
        person=("source", r"patient (\S+)"), clinical=[], severity=[]),
    "GSE22651": dict(
        kind="iPSC-derived", tissue="source",
        groups=[({"title": "^gottesfeld_"}, "FRDA iPSC clones", "disease"),
                ({"any": "."}, "other stem cells, cell lines and tissues", "other")],
        person=("title", r"^Gottesfeld_(\d+)"), clinical=[], severity=[]),
    "GSE242192": dict(
        kind="engineered human cells", tissue="k:cell line",
        groups=[({"title": "^sgfxn"}, "FXN knockout", "disease"),
                ({"title": "^sgcontrol"}, "control", "healthy")],
        person=None, clinical=[], severity=[]),
    "GSE243874": dict(
        kind="patient tissue", tissue="k:cell type",
        groups=[({"k:disease state": "friedreich"}, "FRDA", "disease"),
                ({"k:disease state": "healthy"}, "healthy", "healthy")],
        person=("title", r"^(\w+)"), clinical=[("onset group (EOG/IOG/LOG)", "k:group", None)],
        severity=[]),
    "GSE244886": dict(
        kind="iPSC-derived", tissue="k:tissue",
        groups=[({"k:genotype": "^frda$"}, "FRDA unedited", "disease"),
                ({"k:genotype": "edited"}, "FRDA gene-edited", "corrected")],
        person=("k:cell line", r"line (\S+)$"), clinical=[], severity=[]),
    "GSE305479": dict(
        kind="patient tissue", tissue="k:tissue",
        keep={"libsrc": "^transcriptomic$"},
        groups=[({"title": "_patient$"}, "FRDA", "disease"),
                ({"title": "_control$"}, "healthy", "healthy")],
        person=("title", r"^(.*?)_"), clinical=[], severity=[]),
    "GSE30933": dict(
        kind="patient cells (lab-grown)", tissue="source",
        groups=[({"k:disease status": "^frda$", "k:treatment": "^(empty|dmso)$"}, "FRDA, untreated/DMSO", "disease"),
                ({"k:disease status": "^normal$", "k:treatment": "^(empty|dmso)$"}, "healthy, untreated/DMSO", "healthy"),
                ({"k:disease status": "^carrier$", "k:treatment": "^(empty|dmso)$"}, "carrier, untreated/DMSO", "carrier"),
                ({"any": "."}, "+ HDAC inhibitor", "treated")],
        person=("title", r"^(\d+[npc])_"), clinical=[], severity=[]),
    "GSE312218": dict(
        kind="iPSC-derived", tissue="k:cell type",
        groups=[({"title": "frda"}, "FRDA", "disease"),
                ({"title": "control"}, "control", "healthy"),
                ({"any": "."}, "maturation tests / adult heart reference", "other")],
        person=("k:cell line", None), clinical=[], severity=[]),
    "GSE349562": dict(
        kind="iPSC-derived", tissue="k:cell type",
        groups=[({"k:genotype": "^wt$"}, "FRDA (GEO label 'WT')", "disease"),
                ({"k:genotype": "corrected"}, "FRDA gene-corrected", "corrected")],
        person=("k:patient", None), clinical=[], severity=[]),
    # ---------------- Group 5: mouse / worm / yeast ----------------
    "GSE15843": dict(
        kind="mouse model", tissue="k:tissue",
        groups=[({"k:genotype": "kiko"}, "KIKO", "disease"),
                ({"k:genotype": "^wt$"}, "wild type", "healthy")],
        person=None, clinical=[], severity=[]),
    "GSE15848": dict(
        kind="mouse model", tissue="k:tissue",
        groups=[({"k:genotype": "kiko"}, "KIKO", "disease"),
                ({"k:genotype": "^wt$"}, "wild type", "healthy")],
        person=None, clinical=[], severity=[]),
    "GSE15849": dict(
        kind="mouse model", tissue="k:tissue",
        groups=[({"k:genotype": "kiko"}, "KIKO", "disease"),
                ({"k:genotype": "^wt$"}, "wild type", "healthy")],
        person=None, clinical=[], severity=[]),
    "GSE176575": dict(
        kind="yeast model", tissue="source",
        groups=[({"k:genotype": r"h3h113n p\(gal1\)"}, "YFH1 off + histone H3 mutant", "other"),
                ({"k:genotype": r"p\(gal1\)"}, "YFH1 (frataxin) off", "disease"),
                ({"k:genotype": "h3h113n"}, "histone H3 mutant", "other"),
                ({"k:genotype": "wild"}, "wild type", "healthy")],
        person=None, clinical=[], severity=[]),
    "GSE225776": dict(
        kind="worm model", tissue="source",
        groups=[({"k:treatment": "frh-1"}, "frh-1 (frataxin) RNAi", "disease"),
                ({"k:treatment": "empty"}, "empty vector", "healthy")],
        person=None, clinical=[], severity=[]),
    "GSE226581": dict(
        kind="mouse model", tissue="k:tissue",
        groups=[({"k:genotype": "wild"}, "wild type", "healthy"),
                ({"k:genotype": "."}, None, "disease")],
        person=None, clinical=[], severity=[]),
    "GSE232826": dict(
        kind="mouse model", tissue="k:cell type",
        groups=[({"k:genotype": "^wt"}, "wild type", "healthy"),
                ({"k:genotype": "."}, "FRDA mouse", "disease")],
        person=None, clinical=[], severity=[]),
    "GSE255810": dict(
        kind="mouse model", tissue="k:cell type",
        groups=[({"k:genotype": "^mut"}, "G127V mutant", "disease"),
                ({"k:genotype": "^wt"}, "wild type", "healthy")],
        person=None, clinical=[], severity=[]),
    "GSE261653": dict(
        kind="mouse model", tissue="k:tissue",
        groups=[({"k:genotype": "kiko"}, "KIKO", "disease"),
                ({"k:genotype": "^wt"}, "wild type", "healthy")],
        person=None, clinical=[], severity=[]),
    "GSE261654": dict(
        kind="mouse model", tissue="k:tissue",
        groups=[({"k:genotype": "kiko"}, "KIKO", "disease"),
                ({"k:genotype": "^wt"}, "wild type", "healthy")],
        person=None, clinical=[], severity=[]),
    "GSE261655": dict(
        kind="mouse model", tissue="k:tissue",
        groups=[({"k:genotype": "kiko"}, "KIKO", "disease"),
                ({"k:genotype": "^wt"}, "wild type", "healthy")],
        person=None, clinical=[], severity=[]),
    "GSE288474": dict(
        kind="mouse model", tissue="k:tissue",
        groups=[({"k:genotype": r"\(wt\)"}, "wild type", "healthy"),
                ({"any": "yg8"}, "YG8-800 FRDA mice (after transplant)", "disease")],
        person=None, clinical=[], severity=[]),
    "GSE288475": dict(
        kind="mouse model", tissue="k:tissue",
        groups=[({"any": "yg8"}, "YG8-800 FRDA mice (after transplant)", "disease")],
        person=None, clinical=[], severity=[]),
    "GSE288476": dict(
        kind="mouse model", tissue="k:tissue",
        groups=[({"k:genotype": r"\(wt\)"}, "wild type", "healthy"),
                ({"any": "yg8"}, "YG8-800 FRDA mice (after transplant)", "disease")],
        person=None, clinical=[], severity=[]),
    "GSE31208": dict(
        kind="mouse model", tissue="k:tissue",
        groups=[({"k:genotype": " ko$"}, "heart knockout", "disease"),
                ({"k:genotype": " wt$"}, "wild type", "healthy")],
        person=None, clinical=[], severity=[]),
    "GSE326123": dict(
        kind="mouse model", tissue="k:tissue",
        groups=[({"k:treatment": "^untreated$"}, "YG8JR, untreated", "disease"),
                ({"k:treatment": "^wt$"}, "wild type", "healthy"),
                ({"any": "."}, "YG8JR + stem-cell transplant (edited or mock)", "treated")],
        person=None, clinical=[], severity=[]),
    "GSE44871": dict(
        kind="yeast model", tissue="source",
        groups=[({"k:strain/genotype": "teto7", "k:treatment": "doxycycline"}, "YFH1 (frataxin) off", "disease"),
                ({"any": "."}, "YFH1 on / wild type", "healthy")],
        person=None, clinical=[], severity=[]),
}

# Not GEO: read by small readers in E4_03 (one per source). Fixed facts about each:
OTHER_SETS = {
    "E-MTAB-11296": dict(source="ArrayExpress", folder=AE / "E-MTAB-11296", kind="engineered human cells",
                         data_type="RNA (genes)"),
    "PXD006754": dict(source="PRIDE", folder=PRIDE / "PXD006754", kind="mouse model", data_type="protein"),
    "PXD044554": dict(source="PRIDE", folder=PRIDE / "PXD044554", kind="patient tissue", data_type="protein"),
    "PXD045443": dict(source="PRIDE", folder=PRIDE / "PXD045443", kind="engineered human cells", data_type="protein"),
    "PXD070711": dict(source="PRIDE", folder=PRIDE / "PXD070711", kind="iPSC-derived", data_type="protein"),
    "ST001954": dict(source="Metabolomics Workbench", folder=MW / "ST001954", kind="yeast model", data_type="metabolites"),
    "ST002243": dict(source="Metabolomics Workbench", folder=MW / "ST002243", kind="patient tissue", data_type="lipids"),
    "ST002244": dict(source="Metabolomics Workbench", folder=MW / "ST002244", kind="patient tissue", data_type="metabolites"),
}

# Values that count as "missing" when counting clinical fields
MISSING = {"", "na", "n/a", "nan", "not referred to", "not available", "unknown", "-", "none", "null"}

# ---------------------------------------------------------------------------
# 3. Part 1: the bar for "usable for ML" (fixed BEFORE part 2 is run)
# ---------------------------------------------------------------------------
# Severity ML (predict how ill a patient is): human samples taken from patients' bodies,
#   an expression/omics table on disk, and at least SEVERITY_MIN FRDA people with a severity score.
# Diagnosis ML (FRDA vs healthy): human patient tissue or patient cells, a table on disk, and at
#   least DIAG_MIN FRDA people AND DIAG_MIN healthy people.
# Part 2 then measures how many patients severity ML really needs; E4_07 re-applies that number.
SEVERITY_MIN = 100
DIAG_MIN = 20

# ---------------------------------------------------------------------------
# 4. Part 2: severity ML on GSE102008 blood (fixed choices)
# ---------------------------------------------------------------------------
BLOOD_SET = "GSE102008"
BLOOD_MATRIX = E1_CLEAN / "GSE102008_matrix.csv.gz"   # Exp 1 table: 16,044 genes (NCBI Gene ID) x 733
TARGET = "functional stage"          # FDS, 1 to 6 in half steps; higher = more disabled
MIN_RIN = 1.0                        # drop samples with RIN <= 1 (failed RNA), as in Experiment 1
# GSE102008 calls the alleles gaa1 and gaa2; E4_04 checks which is the shorter one and uses it.

# Models compared (every model is fitted on the same patients):
#   A  = age + shorter GAA repeat            (the plain clinical baseline)
#   B  = age + shorter GAA + age of onset    (a stronger clinical baseline)
#   G  = genes only
#   A+G, B+G = clinical model first, then genes try to explain what is left over
MODELS = ["A", "B", "G", "A+G", "B+G"]
N_TOP_GENES = 5000                   # most variable genes, picked inside each training fold
RIDGE_ALPHAS = np.logspace(0, 6, 13) # ridge strength tried inside each training fold
N_FOLDS = 5
N_REPEATS = 20
SIZES = [50, 75, 100, 150, 200, 250, "all"]
SEED = 2026
GAIN_TARGET = 0.05                   # "genes help" = genes add at least this much R2 over the clinical model

# External check: GSE11204 children (blood, Agilent two-colour vs a reference RNA)
EXT_SET = "GSE11204"
EXT_MATRIX = GEO / EXT_SET / "matrix" / "GSE11204_series_matrix.txt.gz"
EXT_SOFT = GEO / EXT_SET / "soft" / "GSE11204_family.soft.gz"

# ---------------------------------------------------------------------------
# 5. Helpers
# ---------------------------------------------------------------------------
def say(*a):
    print(*a)
    sys.stdout.flush()


def read_samples(acc):
    """samples.csv of one GEO set, all text, nothing turned into NaN."""
    return pd.read_csv(GEO / acc / "samples.csv", dtype=str, keep_default_na=False)


def characteristics(s, ch="ch1"):
    """Turn 'key: value' characteristics columns into one column per key (lower-case keys).
    Text without 'key:' goes to column '(text)'."""
    cols = [c for c in s.columns if c.startswith("characteristics_" + ch)]
    out = {}
    for c in cols:
        for i, v in s[c].items():
            v = str(v).strip()
            if not v:
                continue
            if ": " in v:
                k, val = v.split(": ", 1)
                out.setdefault(k.strip().lower(), {})[i] = val.strip()
            else:
                d = out.setdefault("(text)", {})
                d[i] = (d[i] + " | " + v) if i in d else v
    return pd.DataFrame(out, index=s.index).fillna("")


def sample_fields(s):
    """All fields a rule can use, one row per sample."""
    k1 = characteristics(s, "ch1")
    k2 = characteristics(s, "ch2")
    f = pd.DataFrame(index=s.index)
    f["title"] = s.get("title", "")
    f["source"] = s.get("source_name_ch1", "")
    f["text"] = k1["(text)"] if "(text)" in k1 else ""
    f["ch2text"] = k2["(text)"] if "(text)" in k2 else ""
    f["lib"] = s["library_strategy"] if "library_strategy" in s else ""
    f["libsrc"] = s["library_source"] if "library_source" in s else ""
    for k in k1.columns:
        if k != "(text)":
            f["k:" + k] = k1[k]
    for k in k2.columns:
        if k != "(text)" and ("k:" + k) not in f:
            f["k:" + k] = k2[k]
    f = f.fillna("").astype(str)
    f["any"] = f.apply(lambda r: " | ".join(r.values), axis=1)
    return f


def get_field(f, name):
    return f[name] if name in f else pd.Series("", index=f.index)


def apply_groups(f, rules):
    """Return (label, role) for every sample; first matching rule wins."""
    label = pd.Series("unmatched", index=f.index)
    role = pd.Series("unmatched", index=f.index)
    done = pd.Series(False, index=f.index)
    for conds, lab, rol in rules:
        hit = ~done
        first_field = None
        for fld, rx in conds.items():
            first_field = first_field or fld
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")   # "(...)" groups in a rule are fine here
                hit &= get_field(f, fld).str.contains(rx, case=False, regex=True)
        label[hit] = get_field(f, first_field)[hit] if lab is None else lab
        role[hit] = rol
        done |= hit
    return label, role


def extract(series, rx):
    if rx is None:
        return series.str.strip()
    return series.str.extract(rx, flags=re.IGNORECASE, expand=False).fillna("").str.strip()


def is_present(series):
    return ~series.fillna("").astype(str).str.strip().str.lower().isin(MISSING)


def soft_header(acc):
    """Series title, PubMed ID and platform titles, read from the start of the family SOFT file
    (stops at the first ^SAMPLE block, so it is quick even for big files)."""
    out = {"geo_title": "", "pubmed_id": "", "platforms": []}
    files = sorted((GEO / acc / "soft").glob("*.soft.gz"))
    if not files:
        return out
    with gzip.open(files[0], "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("^SAMPLE"):
                break
            if line.startswith("!Series_title") and not out["geo_title"]:
                out["geo_title"] = line.split("=", 1)[1].strip()
            elif line.startswith("!Series_pubmed_id"):
                pid = line.split("=", 1)[1].strip()
                out["pubmed_id"] = (out["pubmed_id"] + ";" + pid) if out["pubmed_id"] else pid
            elif line.startswith("!Platform_title"):
                out["platforms"].append(line.split("=", 1)[1].strip())
    return out


if __name__ == "__main__":
    say("Experiment 4 settings")
    say("  Raw Data   :", RAW, "(exists)" if RAW.exists() else "(MISSING)")
    say("  Outputs    :", EXP)
    say("  GEO rules  :", len(DATASETS), "datasets;  other sources:", len(OTHER_SETS))
