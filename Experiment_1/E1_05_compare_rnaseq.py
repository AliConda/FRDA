r"""
E1_05_compare_rnaseq.py  -  Experiment 1, step 6 (RNA-seq part): FRDA vs control, gene by gene.

Fingerprints made here (concept file, step 5 table):
  fp01_heart        9 FRDA vs 9 corrected     model: ~ patient + condition
  fp02_sensory      9 FRDA vs 9 corrected     model: ~ patient + condition
  fp03_neuralcrest  9 FRDA vs 8 corrected     model: ~ patient + condition
  fp04_motor        4 FRDA vs 4 corrected     model: ~ condition   (one patient only: WEAK)
  fp05_skin        18 FRDA vs 17 healthy      model: ~ age + condition
  fp07_muscle       7 FRDA vs 6 healthy       model: ~ condition   (EPO samples left out)

Method: DESeq2 (Python package PyDESeq2). Works with 0.4.12 (Python 3.9) and with 0.5 or newer.
Low-gene filter (concept step 3): keep a gene only if it has >= 10 reads in at least
as many samples as the smaller group.

Each fingerprint table has: gene_id (NCBI), symbol, log2FoldChange (FRDA vs control),
score (DESeq2 Wald statistic: sign = direction, size = confidence), pvalue, padj.
padj is empty for genes DESeq2 sets aside (very low counts or extreme outliers);
their score is still kept.

Reads   Tables\E1_03_clean\*.csv.gz, Tables\E1_01_samples_*.csv, Tables\E1_02_human_genes.csv
Writes  Tables\fingerprints\<fp>.csv           (6 fingerprints)
        Tables\E1_05_run_log.txt               (samples used, genes tested, genes changed)

Run:  %run "F:\FRDA\Experiments\Experiment_1\Python codes\E1_05_compare_rnaseq.py"
Time: about 3-10 minutes in total (DESeq2 fits every gene).
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from E1_00_settings import *  # noqa
import warnings
warnings.filterwarnings("ignore", category=UserWarning)
warnings.filterwarnings("ignore", category=RuntimeWarning)   # harmless numeric warnings from DESeq2 fitting
np.seterr(all="ignore")
import pydeseq2
_v = tuple(int(x) for x in pydeseq2.__version__.split(".")[:2])
if _v < (0, 4):
    raise SystemExit(f"pydeseq2 {pydeseq2.__version__} is too old. In the Nvidia_CUDML env run:  pip install \"pydeseq2==0.4.12\"")
NEW_API = _v >= (0, 5)      # 0.5+ takes a formula; 0.4.x (Python 3.8/3.9) takes a list of factors
print(f"pydeseq2 version {pydeseq2.__version__}")
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

banner("E1_05  RNA-seq fingerprints (PyDESeq2)  " + stamp())
LOG = TABLES / "E1_05_run_log.txt"
LOG.write_text(f"E1_05 run {stamp()}\n", encoding="utf-8")
SYM = human_symbols()


def mat(gse):
    return pd.read_csv(CLEAN / f"{gse}_matrix.csv.gz", index_col=0)


def sh(gse):
    return pd.read_csv(TABLES / f"E1_01_samples_{gse}.csv")


def run(fp, counts, meta, factors, continuous=()):
    """factors: model terms, condition LAST, e.g. ["patient", "condition"]."""
    design = "~" + " + ".join(factors)
    meta = meta.set_index("sample")
    counts = counts[meta.index]
    small = int(meta["condition"].value_counts().min())
    keep = (counts >= RNASEQ_MIN_COUNT).sum(axis=1) >= small
    counts = counts[keep]
    log(f"\n{fp}: {FINGERPRINTS[fp][2]}", LOG)
    log(f"  samples FRDA/control = {(meta.condition=='FRDA').sum()}/{(meta.condition=='control').sum()}; "
        f"model {design}; genes after low-count filter {keep.sum():,} of {len(keep):,}", LOG)
    md = meta.copy()
    if NEW_API:
        md["condition"] = pd.Categorical(md["condition"], categories=["control", "FRDA"])
        dds = DeseqDataSet(counts=counts.T.astype(int), metadata=md, design=design,
                           refit_cooks=True, quiet=True)
    else:
        dds = DeseqDataSet(counts=counts.T.astype(int), metadata=md, design_factors=list(factors),
                           continuous_factors=list(continuous) or None, ref_level=["condition", "control"],
                           refit_cooks=True, quiet=True)
    dds.deseq2()
    st = DeseqStats(dds, contrast=["condition", "FRDA", "control"], quiet=True)
    st.summary()
    r = st.results_df.copy()
    r = r.rename(columns={"stat": "score"})
    r.index = r.index.astype(int)
    fpt = fingerprint_table(r, SYM)
    fpt.to_csv(FP_DIR / f"{fp}.csv", index=False)
    n_ch = int((fpt.padj < ALPHA).sum())
    up = int(((fpt.padj < ALPHA) & (fpt.log2FoldChange > 0)).sum())
    fxn = fpt[fpt.gene_id == FXN_ID]
    fx = (f"FXN log2FC {fxn.log2FoldChange.iloc[0]:+.2f}, padj {fxn.padj.iloc[0]:.2g}"
          if len(fxn) else "FXN not tested (filtered or absent)")
    log(f"  genes tested {len(fpt):,}; changed (padj<{ALPHA}) {n_ch:,} (up {up:,}, down {n_ch-up:,}); {fx}", LOG)


# heart
m, s = mat("GSE305638"), sh("GSE305638")
run("fp01_heart", m, s[["sample", "condition", "patient"]], ["patient", "condition"])

# nerve, one cell type at a time
m, s = mat("GSE319887"), sh("GSE319887")
for fp, ct in [("fp02_sensory", "sensory"), ("fp03_neuralcrest", "neuralcrest")]:
    ss = s[s.cell_type == ct][["sample", "condition", "patient"]]
    run(fp, m, ss, ["patient", "condition"])
ss = s[s.cell_type == "motor"][["sample", "condition"]]
run("fp04_motor", m, ss, ["condition"])

# skin: age as a number (years), centred
m, s = mat("GSE104288"), sh("GSE104288")
ss = s[["sample", "condition", "age"]].copy()
ss["age"] = ss["age"] - ss["age"].mean()
run("fp05_skin", m, ss, ["age", "condition"], continuous=["age"])

# muscle: FRDA before EPO vs healthy
m, s = mat("GSE226646"), sh("GSE226646")
ss = s[s.condition.isin(["FRDA", "control"])][["sample", "condition"]]
run("fp07_muscle", m, ss, ["condition"])

banner("E1_05 finished")
print(f"Log: {LOG}\nNext: E1_06_compare_chips.py")
