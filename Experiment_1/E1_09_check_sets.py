r"""
E1_09_check_sets.py  -  Experiment 1, step 10: do the fingerprints hold up in other datasets?

For each usable check dataset (Groups 4 and 5) it
  1. prints and saves the groups it uses (so you can see exactly who is compared),
  2. builds a fingerprint the same way (limma-style test on log values;
     RNA-seq counts are turned into log2 counts-per-million first),
  3. measures agreement with EVERY core fingerprint (Spearman of gene scores on shared genes),
  4. tests that agreement against chance: gene labels shuffled 1,000 times.
     p = share of shuffles that agree as well or better.

Pre-set success rule (concept file, section 6): a core fingerprint "holds up" if it agrees
with at least one of its matching check sets better than 95% of shuffles (p < 0.05, rho > 0).

Check sets used (matching core fingerprints in brackets)
  GSE349562  iPSC autonomic neurons, 9 FRDA vs 9 corrected, 3 patients  [fp02, fp03, fp04]
             NOTE: the authors' file has no gene column. Its rows are in the same order as
             the heart file GSE305638 from the same lab (same row count 59,743; checked
             below by comparing average levels). The heart gene IDs are borrowed only if
             that check passes (rank agreement of row averages >= 0.8).
  GSE244886  iPSC neurons, FRDA vs CRISPR-repaired, only lines with both (223, 850, FF2) [fp02, fp03, fp04]
  GSE305479  whole blood, the AUTHORS' own FRDA-vs-control result table (their 'stat'
             column used as the score; direction confirmed by FXN being lower)          [fp06]
  GSE30933   blood immune cells (PBMC), FRDA vs normal, untreated + DMSO only            [fp06]
  GSE226581  mouse hearts, 3 FRDA mouse types vs normal (RNA-seq)                        [fp08, fp01]
  GSE31208   mouse heart frataxin knockout vs normal (chip)                              [fp08, fp01]
  GSE15848   KIKO mouse vs normal: heart part                                            [fp08, fp01]
             KIKO mouse vs normal: skeletal muscle part                                  [fp07]
Not usable (reasons saved in Tables\E1_09_check_sets_used.csv):
  GSE312218 (no FRDA/control label found in its sample list), GSE22651 (no FRDA fibroblasts),
  GSE11204 (two-colour ratios against a reference, direction of the ratio not stated),
  ArrayExpress E-MTAB-11296 (only the sample description was downloaded, no data table),
  GSE15843 (two-colour version of the same mice as GSE15848).
  => no check set for skin (fp05) or for human heart cells directly (fp01 is checked with mouse hearts).

Reads   Raw Data\GEO\<check sets>, Tables\E1_02_map_*.csv, Tables\fingerprints\*.csv
Writes  Tables\check_sets\<set>.csv                (each check set's own fingerprint)
        Tables\E1_09_check_set_groups.csv          (who is compared in each check set)
        Tables\E1_09_check_sets_used.csv           (used / not used, with reasons)
        Tables\E1_09_agreement.csv                 (every check set x core fingerprint: rho, genes, p)
        Tables\E1_09_holds_up.csv                  (the pre-set success rule, per core fingerprint)
        Images\E1_09_agreement_grid.png

Run:  %run "F:\FRDA\Experiments\Experiment_1\Python codes\E1_09_check_sets.py"
Time: about 2-4 minutes.
"""
import sys
import re
import tarfile
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from E1_00_settings import *  # noqa
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

banner("E1_09  Check sets (Groups 4 and 5)  " + stamp())
rng = np.random.default_rng(SEED)
N_SHUFFLE = 1000
SYM = human_symbols()


def load_map(name, key, val, keytype=str):
    d = pd.read_csv(TABLES / f"E1_02_map_{name}.csv", dtype={key: keytype}, keep_default_na=False, na_values=[""])
    return pd.Series(d[val].values, index=d[key].values)


ens_h = load_map("ensembl_human", "ensembl", "gene_id")
sym_h = load_map("symbol_human", "symbol", "gene_id")
ens_m = load_map("ensembl_mouse", "ensembl", "mouse_gene_id")
sym_m = load_map("symbol_mouse", "symbol", "mouse_gene_id")
m2h = load_map("mouse_to_human", "mouse_gene_id", "gene_id", int)


def mouse_ids_to_human(s):
    """Series(row id -> mouse gene id) -> Series(row id -> human gene id), one-to-one only."""
    s = s.dropna().astype(int)
    s = s[s.isin(m2h.index)]
    return pd.Series(m2h.reindex(s.values).values, index=s.index).astype(int)


def log_cpm_filtered(counts, min_group):
    cpm = counts / counts.sum(axis=0) * 1e6
    keep = (cpm > 1).sum(axis=1) >= min_group
    return np.log2(cpm[keep] + 1)


def chip_filtered(Y):
    if np.nanmax(Y.values) > 50:          # not on log scale yet
        Y = np.log2(Y.clip(lower=1))
    Y = Y.dropna()
    return Y[Y.mean(axis=1) > Y.mean(axis=1).quantile(MOUSE_LOW_FRACTION)]


groups_rows, used_rows, check_fps = [], [], {}


def record_groups(name, meta, extra=""):
    vc = meta["condition"].value_counts()
    groups_rows.append({"check_set": name, "FRDA": int(vc.get("FRDA", 0)), "control": int(vc.get("control", 0)),
                        "covariates": extra, "samples": ";".join(meta.index.astype(str))})
    print(f"  groups: FRDA {vc.get('FRDA', 0)}, control {vc.get('control', 0)}  {extra}")


def run_limma(name, Y, meta, covars, id_map, matches, note):
    Yg, info = collapse_to_genes(Y, id_map)
    res = limma_like(Yg[meta.index], make_design(meta, covars), "condition")
    fpt = fingerprint_table(res, SYM)
    fpt.to_csv(CHECK_DIR / f"{name}.csv", index=False)
    check_fps[name] = (fpt, matches)
    fx = fpt[fpt.gene_id == FXN_ID]
    fxs = f"FXN log2FC {fx.log2FoldChange.iloc[0]:+.2f} (padj {fx.padj.iloc[0]:.2g})" if len(fx) else "FXN not measured"
    print(f"  genes {len(fpt):,}; changed (padj<{ALPHA}) {int((fpt.padj<ALPHA).sum()):,}; {fxs}")
    used_rows.append({"check_set": name, "used": True, "matches": ",".join(matches), "note": note + "; " + fxs})


# ---------------------------------------------------------------- GSE349562 autonomic neurons
name = "GSE349562_autonomic_neurons"
print(f"\n{name}")
s = samples_csv("GSE349562")
a = pd.read_csv(find_one(GEO / "GSE349562" / "suppl", "*GeneCounts_AllSamples.tsv.gz"), sep="\t")
h = pd.read_csv(find_one(GEO / "GSE305638" / "suppl", "*GeneCounts_AllSamples.tsv.gz"), sep="\t", index_col=0)
order_rho = pd.Series(h.mean(axis=1).values).rank().corr(pd.Series(a.mean(axis=1).values).rank())
print(f"  row-order check vs heart file: rows {len(a):,} vs {len(h):,}; rank agreement of row averages {order_rho:.3f}")
if len(a) == len(h) and order_rho >= 0.8:
    a.index = h.index.astype(str).str.split("__").str[0]
    snum = lambda x: int(re.search(r"_S(\d+)$", str(x)).group(1))
    by_s = {snum(c): c for c in a.columns}
    meta = pd.DataFrame({
        "sample": [by_s[snum(v.split(":")[-1].strip())] for v in s["description_2"]],
        "condition": s["characteristics_ch1_4"].map({"genotype: WT": "FRDA", "genotype: corrected": "control"}).values,
        "patient": ("P" + s["characteristics_ch1"].str.replace("patient: ", "", regex=False)).values,
    }).set_index("sample")
    record_groups(name, meta, "patient")
    Y = log_cpm_filtered(a[meta.index].round(), int(meta.condition.value_counts().min()))
    Y = Y[~Y.index.duplicated(keep=False)]
    run_limma(name, Y, meta, ["patient"], ens_h, ["fp02_sensory", "fp03_neuralcrest", "fp04_motor"],
              f"gene IDs borrowed from GSE305638 (row-order check {order_rho:.3f})")
else:
    used_rows.append({"check_set": name, "used": False, "matches": "", "note": f"row-order check failed ({order_rho:.3f})"})

# ---------------------------------------------------------------- GSE244886 iPSC neurons
name = "GSE244886_neurons_GAA_edit"
print(f"\n{name}")
s = samples_csv("GSE244886")
c = pd.read_csv(find_one(GEO / "GSE244886" / "ncbi_counts", "*_NCBI.tsv.gz"), sep="\t", index_col=0)
meta = pd.DataFrame({
    "sample": s["geo_accession"],
    "condition": s["characteristics_ch1_4"].map({"genotype: FRDA": "FRDA", "genotype: Edited": "control"}),
    # line taken from the title: the cell-line field has 3 typos (224/225/226 where the title says 223)
    "line": s["title"].str.extract(r"patient line (\w+),")[0],
    "batch": np.where(s["title"].str.contains(r"b2\]$"), "b2", "b1"),
}).set_index("sample")
both = meta.groupby("line").condition.nunique()
meta = meta[meta.line.isin(both[both == 2].index)]
record_groups(name, meta, f"line + batch; lines used {sorted(meta.line.unique())}")
Y = log_cpm_filtered(c[meta.index], int(meta.condition.value_counts().min()))
Y.index = Y.index.astype(str)
run_limma(name, Y, meta, ["line", "batch"], pd.Series(Y.index.astype(int), index=Y.index),
          ["fp02_sensory", "fp03_neuralcrest", "fp04_motor"], "NCBI counts; only lines with both edited and unedited samples")

# ---------------------------------------------------------------- GSE305479 blood (authors' table)
name = "GSE305479_blood_authors_table"
print(f"\n{name}")
t = pd.read_csv(find_one(GEO / "GSE305479" / "suppl", "*counts-batch-corrected.csv.gz"))
t["gene_id"] = t["Gene"].map(sym_h)
t = t.dropna(subset=["gene_id", "stat"]).drop_duplicates("gene_id")
t["gene_id"] = t["gene_id"].astype(int)
fpt = pd.DataFrame({"gene_id": t.gene_id, "symbol": SYM.reindex(t.gene_id).values,
                    "log2FoldChange": t.log2FoldChange, "score": t.stat, "pvalue": t.pvalue, "padj": t.padj})
fxn = fpt[fpt.gene_id == FXN_ID]
direction_ok = len(fxn) and fxn.log2FoldChange.iloc[0] < 0
print(f"  authors' table: {len(fpt):,} genes; FXN log2FC {fxn.log2FoldChange.iloc[0]:+.2f} -> "
      f"{'FRDA vs control direction confirmed' if direction_ok else 'DIRECTION UNCLEAR'}")
groups_rows.append({"check_set": name, "FRDA": np.nan, "control": np.nan,
                    "covariates": "authors' own analysis (group sizes not given in the table)", "samples": ""})
if direction_ok:
    fpt.to_csv(CHECK_DIR / f"{name}.csv", index=False)
    check_fps[name] = (fpt, ["fp06_blood"])
    used_rows.append({"check_set": name, "used": True, "matches": "fp06_blood",
                      "note": "authors' DESeq2-style table; their stat used as score"})
else:
    used_rows.append({"check_set": name, "used": False, "matches": "", "note": "direction unclear (FXN not lower)"})

# ---------------------------------------------------------------- GSE30933 PBMC
name = "GSE30933_blood_PBMC"
print(f"\n{name}")
s = samples_csv("GSE30933")
meta = pd.DataFrame({
    "sample": s["geo_accession"],
    "condition": s["characteristics_ch1"].map({"disease status: FRDA": "FRDA", "disease status: Normal": "control",
                                               "disease status: Carrier": "carrier"}),
    "treatment": s["characteristics_ch1_2"].str.replace("treatment: ", "", regex=False),
}).set_index("sample")
meta = meta[meta.condition.isin(["FRDA", "control"]) & meta.treatment.isin(["empty", "DMSO"])]
record_groups(name, meta, "treatment (none vs DMSO vehicle)")
Y = chip_filtered(read_series_matrix(find_one(GEO / "GSE30933" / "matrix", "*_series_matrix.txt.gz"))[meta.index])
plat = read_soft_platform(find_one(GEO / "GSE30933" / "soft", "*_family.soft.gz"))
pm = pd.Series(plat["SYMBOL"].map(sym_h).values, index=plat["ID"].values).dropna().astype(int)
run_limma(name, Y, meta, ["treatment"], pm, ["fp06_blood"], "Illumina chip, probe symbol -> gene; untreated + DMSO only")

# ---------------------------------------------------------------- GSE226581 mouse hearts (RNA-seq)
name = "GSE226581_mouse_hearts"
print(f"\n{name}")
cols = {}
with tarfile.open(find_one(GEO / "GSE226581" / "suppl", "*_RAW.tar")) as tf:
    for mbr in tf.getmembers():
        if not mbr.name.endswith(".txt.gz"):
            continue
        with gzip.open(tf.extractfile(mbr), "rt") as fh:
            d = pd.read_csv(fh, sep="\t", header=None, index_col=0)
        cols[Path(mbr.name).name.replace(".txt.gz", "")] = d.iloc[:, 0]
c = pd.DataFrame(cols)
c.index = c.index.astype(str).str.strip('"').str.split(".").str[0]
c = c[c.index.str.startswith("ENSMUSG")]
meta = pd.DataFrame(index=c.columns)
meta["condition"] = np.where(meta.index.str.contains("Control"), "control", "FRDA")
meta["batch"] = np.where(meta.index.str.contains("YG8800"), "YG8_set", "KIKO_G127V_set")
meta["model"] = meta.index.str.extract(r"180d_(YG8800|KIKO_G127V|KIKO|G127V)_", expand=False).values
record_groups(name, meta, f"batch (YG8 set vs KIKO/G127V set); mouse types {sorted(meta[meta.condition=='FRDA'].model.unique())}")
Y = log_cpm_filtered(c, int(meta.condition.value_counts().min()))
run_limma(name, Y, meta, ["batch"], mouse_ids_to_human(Y.index.to_series().map(ens_m)),
          ["fp08_mouse_heart", "fp01_heart"], "per-sample count files; Ensembl mouse -> one-to-one human")

# ---------------------------------------------------------------- GSE31208 mouse heart KO (chip)
name = "GSE31208_mouse_heart_KO"
print(f"\n{name}")
s = samples_csv("GSE31208")
meta = pd.DataFrame({"sample": s["geo_accession"],
                     "condition": s["characteristics_ch1_4"].map({"genotype: frataxin KO": "FRDA", "genotype: frataxin WT": "control"}),
                     "age": s["characteristics_ch1_2"].str.replace("age: ", "", regex=False)}).set_index("sample")
record_groups(name, meta, "age (4 or 10 weeks)")
Y = chip_filtered(read_series_matrix(find_one(GEO / "GSE31208" / "matrix", "*_series_matrix.txt.gz"))[meta.index])
plat = read_soft_platform(find_one(GEO / "GSE31208" / "soft", "*_family.soft.gz"))
pm = mouse_ids_to_human(pd.Series(pd.to_numeric(plat["ENTREZ_GENE_ID"], errors="coerce").values, index=plat["ID"].values))
run_limma(name, Y, meta, ["age"], pm, ["fp08_mouse_heart", "fp01_heart"], "Affymetrix chip; values put on log2 scale")

# ---------------------------------------------------------------- GSE15848 KIKO mouse heart + muscle (chip)
s = samples_csv("GSE15848")
raw = read_series_matrix(find_one(GEO / "GSE15848" / "matrix", "*_series_matrix.txt.gz"))
plat = read_soft_platform(find_one(GEO / "GSE15848" / "soft", "*_family.soft.gz"))
pm = mouse_ids_to_human(pd.Series(plat["Symbol"].map(sym_m).values, index=plat["ID"].values))
for tissue, name, matches in [("Heart", "GSE15848_KIKO_mouse_heart", ["fp08_mouse_heart", "fp01_heart"]),
                              ("Skeletal Muscle", "GSE15848_KIKO_mouse_muscle", ["fp07_muscle"])]:
    print(f"\n{name}")
    ss = s[s["characteristics_ch1_2"] == f"tissue: {tissue}"]
    meta = pd.DataFrame({"sample": ss["geo_accession"],
                         "condition": ss["characteristics_ch1"].map({"genotype: KIKO": "FRDA", "genotype: WT": "control"})}).set_index("sample")
    record_groups(name, meta, "")
    Y = chip_filtered(raw[meta.index])
    run_limma(name, Y, meta, [], pm, matches, "Illumina mouse chip; probe symbol -> mouse gene -> one-to-one human")

for nm, why in [("GSE312218", "no FRDA/control label found in samples.csv (cell lines only)"),
                ("GSE22651", "no FRDA fibroblast samples (FRDA samples are stem cells)"),
                ("GSE11204", "two-colour ratios against a reference RNA; direction of the ratio not stated"),
                ("E-MTAB-11296", "only the sample description was downloaded, no data table"),
                ("GSE15843", "two-colour version of the same mice as GSE15848")]:
    used_rows.append({"check_set": nm, "used": False, "matches": "", "note": why})

# ---------------------------------------------------------------- agreement + shuffles
print("\nComparing every check set with every core fingerprint (1,000 shuffles each) ...")
core = {fp: pd.read_csv(FP_DIR / f"{fp}.csv").set_index("gene_id")["score"] for fp in FINGERPRINTS}
rows = []
for cs, (fpt, matches) in check_fps.items():
    cv = fpt.dropna(subset=["score"]).drop_duplicates("gene_id").set_index("gene_id")["score"]
    for fp, sc in core.items():
        common = cv.index.intersection(sc.dropna().index)
        x = sc.loc[common].rank().values
        y = cv.loc[common].rank().values
        x = (x - x.mean()) / x.std()
        y = (y - y.mean()) / y.std()
        rho = float((x * y).mean())
        perm = np.array([rng.permutation(y) for _ in range(N_SHUFFLE)])
        null = perm @ x / len(x)
        p = (1 + int((null >= rho).sum())) / (N_SHUFFLE + 1)
        rows.append({"check_set": cs, "core_fingerprint": fp, "matching": fp in matches,
                     "shared_genes": len(common), "spearman": round(rho, 4), "p_shuffle": round(p, 4)})
A = pd.DataFrame(rows)
A.to_csv(TABLES / "E1_09_agreement.csv", index=False)
pd.DataFrame(groups_rows).to_csv(TABLES / "E1_09_check_set_groups.csv", index=False)
pd.DataFrame(used_rows).to_csv(TABLES / "E1_09_check_sets_used.csv", index=False)

hold = []
for fp in FINGERPRINTS:
    m = A[(A.core_fingerprint == fp) & A.matching]
    if m.empty:
        hold.append({"core_fingerprint": fp, "matching_check_sets": 0, "holds_up": "NO CHECK SET"})
        continue
    passed = m[(m.spearman > 0) & (m.p_shuffle < 0.05)]
    hold.append({"core_fingerprint": fp, "matching_check_sets": len(m),
                 "passed": ";".join(passed.check_set), "holds_up": "YES" if len(passed) else "NO"})
H = pd.DataFrame(hold)
H.to_csv(TABLES / "E1_09_holds_up.csv", index=False)

piv = A.pivot(index="check_set", columns="core_fingerprint", values="spearman")[list(FINGERPRINTS)]
fig, ax = plt.subplots(figsize=(10, 5.5))
im = ax.imshow(piv.values, cmap="RdBu_r", vmin=-0.4, vmax=0.4, aspect="auto")
ax.set_xticks(range(piv.shape[1]))
ax.set_xticklabels(piv.columns, rotation=60, ha="right", fontsize=8)
ax.set_yticks(range(piv.shape[0]))
ax.set_yticklabels(piv.index, fontsize=8)
for i, cs in enumerate(piv.index):
    for j, fp in enumerate(piv.columns):
        r = A[(A.check_set == cs) & (A.core_fingerprint == fp)].iloc[0]
        ax.text(j, i, f"{r.spearman:.2f}" + ("*" if r.p_shuffle < 0.05 and r.spearman > 0 else ""),
                ha="center", va="center", fontsize=7, fontweight="bold" if r.matching else "normal")
cb = fig.colorbar(im, ax=ax, shrink=0.8)
cb.set_label("agreement (Spearman)")
ax.set_title("Check sets vs core fingerprints (* = better than 95% of shuffles; bold = matching pair)", fontsize=10)
fig.tight_layout()
fig.savefig(IMAGES / "E1_09_agreement_grid.png", dpi=150)
plt.close(fig)

banner("E1_09 finished")
print("Matching pairs:")
print(A[A.matching].to_string(index=False))
print("\nDoes each core fingerprint hold up?")
print(H.to_string(index=False))
print("\nExperiment 1 scripts complete. Send Claude the outputs of E1_01 to E1_09 (or just tell Claude they ran).")
