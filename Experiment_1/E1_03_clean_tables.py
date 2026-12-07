r"""
E1_03_clean_tables.py  -  Experiment 1, step 3: put every core table on NCBI human Gene IDs.

What it does, for each of the 6 core tables
  1. Reads the table and keeps only the sample columns listed in E1_01's sample sheet.
  2. Converts each row to an NCBI human Gene ID with the E1_02 maps.
     (mouse: probe -> mouse gene -> one-to-one human partner)
  3. Where several rows give the same gene, keeps the row with the highest average
     level (concept file, step 3).
  4. RNA-seq: rounds counts to whole numbers (Salmon gives decimals such as 1213.001;
     DESeq2 needs whole counts).
  The low-gene filter is applied later, separately for each fingerprint, because it
  depends on which samples are compared (E1_05 / E1_06).

Reads   the 6 core tables, Tables\E1_01_samples_*.csv, Tables\E1_02_map_*.csv
Writes  Tables\E1_03_clean\<GSE>_matrix.csv.gz    rows = NCBI human Gene ID, columns = samples
        Tables\E1_03_clean_summary.csv             rows / genes / samples per table

Run:  %run "F:\FRDA\Experiments\Experiment_1\Python codes\E1_03_clean_tables.py"
Time: about 2-3 minutes.
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from E1_00_settings import *  # noqa

banner("E1_03  Clean tables  " + stamp())


def load_map(name, key, val):
    d = pd.read_csv(TABLES / f"E1_02_map_{name}.csv", dtype={key: str}, keep_default_na=False, na_values=[""])
    return pd.Series(d[val].values, index=d[key].values)


def sheet(gse):
    return pd.read_csv(TABLES / f"E1_01_samples_{gse}.csv")


ens_h = load_map("ensembl_human", "ensembl", "gene_id")
valid = set(pd.read_csv(TABLES / "E1_02_human_genes.csv")["gene_id"])
summary = []


def finish(gse, mat, id_map, kind):
    m, info = collapse_to_genes(mat, id_map)
    if kind == "counts":
        m = m.round().astype(int)
    out = CLEAN / f"{gse}_matrix.csv.gz"
    m.to_csv(out)
    info.update({"dataset": gse, "samples": m.shape[1], "values": kind, "file": out.name})
    summary.append(info)
    print(f"  {gse}: {info['rows_in']:,} rows -> {info['genes_out']:,} genes x {m.shape[1]} samples")


# heart
g = "GSE305638"
s = sheet(g)
t = pd.read_csv(find_one(GEO / g / "suppl", "*GeneCounts_AllSamples.tsv.gz"), sep="\t", index_col=0)
t = t[s["sample"]]
t.index = t.index.astype(str).str.split("__").str[0].str.split(".").str[0]
t = t[~t.index.duplicated(keep=False)]           # Ensembl IDs listed twice: ambiguous, drop
finish(g, t, ens_h, "counts")

# nerve
g = "GSE319887"
s = sheet(g)
t = pd.read_csv(find_one(GEO / g / "suppl", "*_gene_counts.csv.gz"))
t.index = t["gene_id"].astype(str).str.split(".").str[0]
t = t[s["sample"]]
t = t[~t.index.duplicated(keep=False)]
finish(g, t, ens_h, "counts")

# skin and muscle: NCBI counts are already NCBI Gene IDs
for g in ["GSE104288", "GSE226646"]:
    s = sheet(g)
    t = pd.read_csv(find_one(GEO / g / "ncbi_counts", "*_raw_counts_GRCh38.p13_NCBI.tsv.gz"), sep="\t", index_col=0)
    t = t[s["sample"]]
    t.index = t.index.astype(str)
    idm = pd.Series([int(i) for i in t.index], index=t.index)
    idm = idm[idm.isin(valid)]
    finish(g, t, idm, "counts")

# blood and mouse chips (values already log2 and normalised by the authors)
for g in ["GSE102008", "GSE98790"]:
    s = sheet(g)
    t = read_series_matrix(find_one(GEO / g / "matrix", "*_series_matrix.txt.gz"))[s["sample"]]
    pm = load_map(f"probe_{g}", "probe", "gene_id")
    print(f"  {g}: value range {np.nanmin(t.values):.2f} to {np.nanmax(t.values):.2f} (should look like log2: about 0-20)")
    n_missing = int(t.isna().any(axis=1).sum())
    if n_missing:
        print(f"  {g}: {n_missing} rows with missing values dropped")
        t = t.dropna()
    finish(g, t, pm, "log2 chip values")

S = pd.DataFrame(summary)[["dataset", "values", "rows_in", "rows_with_gene", "genes_out", "samples", "file"]]
S.to_csv(TABLES / "E1_03_clean_summary.csv", index=False)
banner("E1_03 finished")
print(S.to_string(index=False))
print("\nNext: E1_04_sample_plots.py")
