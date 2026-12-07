r"""
E1_00_settings.py  -  Experiment 1 (FRDA fingerprints): shared settings and helpers.

You do NOT need to run this file yourself. Every other E1_ script loads it.
(Running it only prints the folders, as a quick check.)

What is in here:
  1. Folder paths (input data, output subfolders).
  2. The fixed choices from the concept file (section 5), so they are written once.
  3. Small helper functions used by several scripts:
       - reading GEO series-matrix and SOFT platform tables
       - the limma-style test for chip data (moderated t)
       - Benjamini-Hochberg adjusted p-values
       - collapsing several rows that point to the same gene

Python env: Nvidia_CUDML. Needs pandas, numpy, scipy, matplotlib, pydeseq2 (0.4.12 on Python 3.9, or >=0.5).
"""
import os
import sys
import gzip
import time
from pathlib import Path

import numpy as np
import pandas as pd

# ---------------------------------------------------------------------------
# 1. Folders
# ---------------------------------------------------------------------------
# FRDA_ROOT / E1_OUT can be set as environment variables for testing elsewhere.
ROOT = Path(os.environ.get("FRDA_ROOT", r"F:\FRDA"))
RAW = ROOT / "Raw Data"
GEO = RAW / "GEO"
REF = RAW / "Reference"
LINCS = RAW / "LINCS2020"

EXP = Path(os.environ.get("E1_OUT", str(ROOT / "Experiments" / "Experiment_1")))
TABLES = EXP / "Tables"
IMAGES = EXP / "Images"
FINDINGS = EXP / "Findings and conclusion"
CLEAN = TABLES / "E1_03_clean"          # cleaned matrices (made by E1_03)
FP_DIR = TABLES / "fingerprints"        # the 10 fingerprints (made by E1_05 / E1_06)
CHECK_DIR = TABLES / "check_sets"       # Group 4/5 check results (made by E1_09)
for _d in (TABLES, IMAGES, FINDINGS, CLEAN, FP_DIR, CHECK_DIR):
    _d.mkdir(parents=True, exist_ok=True)

FXN_ID = 2395          # NCBI Gene ID of human FXN (frataxin)
ALPHA = 0.05           # adjusted p-value cut-off for "changed"
SEED = 1               # random seed for shuffles

# ---------------------------------------------------------------------------
# 2. Fixed choices (concept file, section 5)
# ---------------------------------------------------------------------------
# The 10 fingerprints: short name -> (dataset, method, description)
FINGERPRINTS = {
    "fp01_heart":       ("GSE305638", "rnaseq", "iPSC heart cells, FRDA vs corrected (3 patients)"),
    "fp02_sensory":     ("GSE319887", "rnaseq", "iPSC sensory neurons, FRDA vs corrected (2 patients)"),
    "fp03_neuralcrest": ("GSE319887", "rnaseq", "iPSC neural crest cells, FRDA vs corrected (2 patients)"),
    "fp04_motor":       ("GSE319887", "rnaseq", "iPSC lower motor neurons, FRDA vs corrected (1 patient, WEAK)"),
    "fp05_skin":        ("GSE104288", "rnaseq", "skin fibroblasts, FRDA vs healthy"),
    "fp06_blood":       ("GSE102008", "chip",   "whole blood, patients vs controls"),
    "fp07_muscle":      ("GSE226646", "rnaseq", "muscle biopsy, FRDA (before EPO) vs healthy"),
    "fp08_mouse_heart": ("GSE98790",  "chip",   "mouse heart, Fxn knockdown+Dox vs knockdown no Dox"),
    "fp09_mouse_cereb": ("GSE98790",  "chip",   "mouse cerebellum, same comparison"),
    "fp10_mouse_drg":   ("GSE98790",  "chip",   "mouse DRG nerve, same comparison"),
}
HUMAN_FPS = [k for k in FINGERPRINTS if not k.startswith(("fp08", "fp09", "fp10"))]

MOUSE_WEEKS_FP = [3, 12, 16, 20]   # weeks used for the mouse fingerprints (week 0 = check)
MOUSE_TISSUES = {"fp08_mouse_heart": "Heart", "fp09_mouse_cereb": "Cerebellum",
                 "fp10_mouse_drg": "Dorsal root ganglion"}
MOUSE_LOW_FRACTION = 0.25          # mouse chip: drop the lowest 25% of genes by average level
RNASEQ_MIN_COUNT = 10              # RNA-seq: >=10 reads ...
                                   # ... in at least as many samples as the smaller group


# ---------------------------------------------------------------------------
# 3. Helpers
# ---------------------------------------------------------------------------
def banner(text):
    print("\n" + "=" * 78 + "\n" + text + "\n" + "=" * 78, flush=True)


def stamp():
    return time.strftime("%Y-%m-%d %H:%M:%S")


def find_one(folder, pattern):
    """Return the single file in `folder` matching `pattern`; stop if 0 or >1."""
    hits = sorted(Path(folder).glob(pattern))
    if len(hits) != 1:
        raise FileNotFoundError(f"Expected 1 file matching {pattern} in {folder}, found {len(hits)}")
    return hits[0]


def samples_csv(gse):
    return pd.read_csv(GEO / gse / "samples.csv")


def read_series_matrix(path):
    """Expression table from a GEO series matrix (rows = probes, columns = GSM ids)."""
    rows = []
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        inside = False
        for line in fh:
            if line.startswith("!series_matrix_table_begin"):
                inside = True
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            if inside:
                rows.append(line.rstrip("\n").split("\t"))
    header = [h.strip('"') for h in rows[0]]
    df = pd.DataFrame([[c.strip('"') for c in r] for r in rows[1:]], columns=header)
    df = df.set_index(header[0])
    df.index = df.index.astype(str)
    return df.apply(pd.to_numeric, errors="coerce")


def read_soft_platform(path):
    """Probe annotation table (first platform) from a GEO family SOFT file."""
    rows = []
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        inside = False
        for line in fh:
            if line.startswith("!platform_table_begin"):
                inside = True
                continue
            if line.startswith("!platform_table_end"):
                break
            if inside:
                rows.append(line.rstrip("\n").split("\t"))
    header = rows[0]
    width = len(header)
    body = [r + [""] * (width - len(r)) if len(r) < width else r[:width] for r in rows[1:]]
    df = pd.DataFrame(body, columns=header)
    df["ID"] = df["ID"].astype(str)
    return df


def bh_adjust(p):
    """Benjamini-Hochberg adjusted p-values (NaN kept as NaN)."""
    p = np.asarray(p, dtype=float)
    out = np.full_like(p, np.nan)
    ok = ~np.isnan(p)
    pv = p[ok]
    n = len(pv)
    if n == 0:
        return out
    order = np.argsort(pv)
    ranked = pv[order] * n / np.arange(1, n + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    adj = np.empty(n)
    adj[order] = np.clip(ranked, 0, 1)
    out[ok] = adj
    return out


def collapse_to_genes(mat, id_map):
    """
    mat: rows = original IDs (probes / Ensembl / ...), columns = samples.
    id_map: Series original ID -> NCBI human Gene ID (int).
    Rows with no gene are dropped. When several rows give the same gene,
    the row with the highest average level is kept (concept file, step 3).
    Returns (matrix indexed by gene ID, dict of counts).
    """
    m = mat.loc[mat.index.isin(id_map.index)].copy()
    n_in = len(mat)
    n_mapped = len(m)
    m["__gene"] = id_map.reindex(m.index).values
    m["__mean"] = m.drop(columns="__gene").mean(axis=1)
    m = m.sort_values("__mean", ascending=False)
    m = m.drop_duplicates("__gene", keep="first")
    m.index = m["__gene"].astype(int)
    m.index.name = "gene_id"
    m = m.drop(columns=["__gene", "__mean"]).sort_index()
    return m, {"rows_in": n_in, "rows_with_gene": n_mapped, "genes_out": len(m)}


# ---- limma-style moderated t (Smyth 2004), written out so no extra package is needed ----
def _trigamma_inverse(x):
    """Inverse of the trigamma function (Newton steps, as in limma)."""
    from scipy.special import polygamma
    x = np.asarray(x, dtype=float)
    y = 0.5 + 1.0 / x
    for _ in range(50):
        tri = polygamma(1, y)
        dif = tri * (1 - tri / x) / polygamma(2, y)
        y = y + dif
        if np.all(-dif / y < 1e-8):
            break
    return y


def _fit_f_dist(s2, df):
    """Estimate prior d0 and s0^2 from the gene variances (limma fitFDist, no covariate)."""
    from scipy.special import digamma, polygamma
    s2 = np.maximum(s2, 1e-12)
    z = np.log(s2)
    e = z - digamma(df / 2) + np.log(df / 2)
    emean = e.mean()
    evar = ((e - emean) ** 2).sum() / (len(e) - 1) - polygamma(1, df / 2)
    if evar > 0:
        d0 = 2 * _trigamma_inverse(evar)
        s02 = np.exp(emean + digamma(d0 / 2) - np.log(d0 / 2))
    else:
        d0 = np.inf
        s02 = np.exp(emean)
    return float(d0), float(s02)


def limma_like(Y, design, coef):
    """
    Per-gene linear model with empirical-Bayes moderated t (limma method).
    Y: DataFrame genes x samples (log scale). design: DataFrame samples x columns
    (must include an 'Intercept' column). coef: name of the column to test.
    Returns DataFrame: log2FoldChange, score (moderated t), pvalue, padj, AveExpr.
    """
    from scipy import stats
    X = design.loc[Y.columns].to_numpy(dtype=float)
    y = Y.to_numpy(dtype=float)
    n, p = X.shape
    if np.linalg.matrix_rank(X) < p:
        raise ValueError("Design matrix is not full rank: check the groups/covariates.")
    XtX_inv = np.linalg.inv(X.T @ X)
    B = y @ X @ XtX_inv                      # genes x p
    resid = y - B @ X.T
    df_res = n - p
    s2 = (resid ** 2).sum(axis=1) / df_res
    d0, s02 = _fit_f_dist(s2, df_res)
    if np.isinf(d0):
        s2_post = np.full_like(s2, s02)
        df_tot = np.inf
    else:
        s2_post = (d0 * s02 + df_res * s2) / (d0 + df_res)
        df_tot = df_res + d0
    j = list(design.columns).index(coef)
    se = np.sqrt(s2_post * XtX_inv[j, j])
    t = B[:, j] / se
    pval = 2 * (stats.norm.sf(np.abs(t)) if np.isinf(df_tot) else stats.t.sf(np.abs(t), df_tot))
    out = pd.DataFrame({"log2FoldChange": B[:, j], "score": t, "pvalue": pval,
                        "AveExpr": y.mean(axis=1)}, index=Y.index)
    out["padj"] = bh_adjust(out["pvalue"].values)
    out.attrs["prior_df"] = d0
    out.attrs["resid_df"] = df_res
    return out


def make_design(meta, formula_terms, condition_col="condition", case="FRDA", control="control"):
    """
    Build a numeric design matrix: Intercept + condition (case=1) + covariates.
    formula_terms: list of other column names; text columns become dummy columns
    (first level dropped), number columns are centred.
    """
    D = pd.DataFrame(index=meta.index)
    D["Intercept"] = 1.0
    cond = meta[condition_col].astype(str)
    if set(cond.unique()) - {case, control}:
        raise ValueError(f"{condition_col} must only hold {case}/{control}")
    D["condition"] = (cond == case).astype(float)
    for term in formula_terms:
        col = meta[term]
        if pd.api.types.is_numeric_dtype(col):
            D[term] = col.astype(float) - col.astype(float).mean()
        else:
            dummies = pd.get_dummies(col.astype(str), prefix=term, drop_first=True, dtype=float)
            D = pd.concat([D, dummies], axis=1)
    return D


def fingerprint_table(res, gene_symbols):
    """Put any result into the standard fingerprint columns."""
    out = pd.DataFrame({
        "gene_id": res.index.astype(int),
        "symbol": gene_symbols.reindex(res.index.astype(int)).values,
        "log2FoldChange": res["log2FoldChange"].values,
        "score": res["score"].values,
        "pvalue": res["pvalue"].values,
        "padj": res["padj"].values,
    })
    return out.sort_values("pvalue").reset_index(drop=True)


def human_symbols():
    """NCBI human Gene ID -> symbol (from E1_02 output)."""
    f = TABLES / "E1_02_human_genes.csv"
    d = pd.read_csv(f)
    return pd.Series(d["symbol"].values, index=d["gene_id"].values)


def log(msg, logfile):
    print(msg, flush=True)
    with open(logfile, "a", encoding="utf-8") as fh:
        fh.write(msg + "\n")


if __name__ == "__main__":
    banner("E1_00_settings: folder check")
    for name, path in [("ROOT", ROOT), ("GEO", GEO), ("Reference", REF), ("LINCS", LINCS),
                       ("Experiment_1", EXP), ("Tables", TABLES), ("Images", IMAGES),
                       ("Findings", FINDINGS)]:
        print(f"{name:14s} {'OK ' if path.exists() else 'MISSING'} {path}")
    try:
        import scipy, matplotlib, pydeseq2
        print(f"\nscipy {scipy.__version__}, matplotlib {matplotlib.__version__}, pydeseq2 {pydeseq2.__version__}")
    except ImportError as e:
        print("\nMISSING PACKAGE:", e, "\nInstall with:  pip install \"pydeseq2==0.4.12\" (Python 3.9)")
