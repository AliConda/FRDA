r"""
E1_02_gene_id_map.py  -  Experiment 1, step 2: build the gene ID maps.

Why: LINCS labels genes with the NCBI Gene ID. Every row of every table must be
turned into an NCBI *human* Gene ID before tables can be compared.

What it builds
  - human Ensembl ID  -> NCBI human Gene ID   (from Homo_sapiens.gene_info.gz)
  - human gene symbol -> NCBI human Gene ID   (official symbols; a synonym only if it
                                               points to one gene and is not another
                                               gene's official symbol)
  - mouse Ensembl / symbol -> NCBI mouse Gene ID  (Mus_musculus.gene_info.gz)
  - mouse Gene ID -> human Gene ID, one-to-one partners only (gene_orthologs.gz)
  - chip probe -> human Gene ID for the blood chip (GPL10558) and the mouse chip (GPL6885),
    read from the Entrez_Gene_ID column of each dataset's SOFT file
  Then it counts, for each core table, how many rows get a human Gene ID.

Reads   Raw Data\Reference\*.gene_info.gz, gene_orthologs.gz, the 6 core tables, 2 SOFT files
Writes  Tables\E1_02_human_genes.csv            (all human genes: id, symbol, type)
        Tables\E1_02_map_*.csv                  (the maps)
        Tables\E1_02_mapping_summary.csv        (rows in / rows mapped / genes, per dataset)

Run:  %run "F:\FRDA\Experiments\Experiment_1\Python codes\E1_02_gene_id_map.py"
Time: about 3-6 minutes (the orthologue file and the blood SOFT file are large).
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from E1_00_settings import *  # noqa

banner("E1_02  Gene ID maps  " + stamp())


def load_gene_info(path):
    d = pd.read_csv(path, sep="\t", usecols=["GeneID", "Symbol", "Synonyms", "dbXrefs", "type_of_gene"],
                    dtype=str)
    d["GeneID"] = d["GeneID"].astype(int)
    return d


def ensembl_map(info, prefix):
    x = info[["GeneID", "dbXrefs"]].copy()
    x["ens"] = x["dbXrefs"].str.findall(prefix + r"\d+")
    x = x.explode("ens").dropna(subset=["ens"])
    x = x.drop_duplicates(["ens", "GeneID"])
    multi = x["ens"].duplicated(keep=False)          # one Ensembl ID -> 2+ genes: ambiguous, drop
    x = x[~multi]
    return pd.Series(x["GeneID"].values, index=x["ens"].values), int(multi.sum())


def symbol_map(info):
    off = info[["Symbol", "GeneID"]].drop_duplicates("Symbol", keep=False)
    m = pd.Series(off["GeneID"].values, index=off["Symbol"].values)
    syn = info[["GeneID", "Synonyms"]].copy()
    syn["syn"] = syn["Synonyms"].str.split("|")
    syn = syn.explode("syn")
    syn = syn[(syn["syn"] != "-") & syn["syn"].notna()]
    syn = syn.drop_duplicates(["syn", "GeneID"]).drop_duplicates("syn", keep=False)
    syn = syn[~syn["syn"].isin(info["Symbol"])]
    m2 = pd.Series(syn["GeneID"].values, index=syn["syn"].values)
    return pd.concat([m, m2])


def save_map(series, name, key, val):
    pd.DataFrame({key: series.index, val: series.values}).to_csv(TABLES / f"E1_02_map_{name}.csv", index=False)


# ------------------------------------------------------------------ human
print("Reading human gene_info ...")
hs = load_gene_info(REF / "Homo_sapiens.gene_info.gz")
pd.DataFrame({"gene_id": hs["GeneID"], "symbol": hs["Symbol"], "type": hs["type_of_gene"]}) \
  .to_csv(TABLES / "E1_02_human_genes.csv", index=False)
hs_ens, hs_ens_amb = ensembl_map(hs, "ENSG")
hs_sym = symbol_map(hs)
save_map(hs_ens, "ensembl_human", "ensembl", "gene_id")
save_map(hs_sym, "symbol_human", "symbol", "gene_id")
print(f"  human genes {len(hs):,}; Ensembl IDs mapped {len(hs_ens):,} (ambiguous dropped {hs_ens_amb}); "
      f"symbols mapped {len(hs_sym):,}")

# ------------------------------------------------------------------ mouse
print("Reading mouse gene_info ...")
mm = load_gene_info(REF / "Mus_musculus.gene_info.gz")
mm_ens, _ = ensembl_map(mm, "ENSMUSG")
mm_sym = symbol_map(mm)
save_map(mm_ens, "ensembl_mouse", "ensembl", "mouse_gene_id")
save_map(mm_sym, "symbol_mouse", "symbol", "mouse_gene_id")

print("Reading gene_orthologs (large file) ...")
parts = []
for ch in pd.read_csv(REF / "gene_orthologs.gz", sep="\t", chunksize=2_000_000,
                      names=["tax", "gid", "rel", "otax", "ogid"], header=0):
    a = ch[(ch.tax == 9606) & (ch.otax == 10090)]
    parts.append(pd.DataFrame({"human": a.gid, "mouse": a.ogid}))
    b = ch[(ch.tax == 10090) & (ch.otax == 9606)]
    parts.append(pd.DataFrame({"human": b.ogid, "mouse": b.gid}))
orth = pd.concat(parts).drop_duplicates()
one2one = orth[~orth.human.duplicated(keep=False) & ~orth.mouse.duplicated(keep=False)]
m2h = pd.Series(one2one.human.values, index=one2one.mouse.values)
save_map(m2h, "mouse_to_human", "mouse_gene_id", "gene_id")
print(f"  mouse-human pairs {len(orth):,}; one-to-one kept {len(m2h):,}")

# ------------------------------------------------------------------ chip probes
def probe_map(gse, to_human):
    plat = read_soft_platform(find_one(GEO / gse / "soft", "*_family.soft.gz"))
    col = "Entrez_Gene_ID"
    ent = pd.to_numeric(plat[col], errors="coerce")      # blanks / multi-gene entries -> NaN, dropped
    s = pd.Series(ent.values, index=plat["ID"].values).dropna().astype(int)
    if to_human:
        s = s[s.isin(m2h.index)]
        s = pd.Series(m2h.reindex(s.values).values, index=s.index).astype(int)
    return s, len(plat)


print("Reading blood chip annotation (GPL10558, large SOFT file) ...")
blood_probe, blood_plat_n = probe_map("GSE102008", to_human=False)
save_map(blood_probe, "probe_GSE102008", "probe", "gene_id")
print("Reading mouse chip annotation (GPL6885) ...")
mouse_probe, mouse_plat_n = probe_map("GSE98790", to_human=True)
save_map(mouse_probe, "probe_GSE98790", "probe", "gene_id")

# ------------------------------------------------------------------ how many rows map, per table
print("\nCounting mapped rows per core table ...")
summary = []
valid_human = set(hs["GeneID"])

# heart: rows look like ENSG00000000003__TSPAN6
f = find_one(GEO / "GSE305638" / "suppl", "*GeneCounts_AllSamples.tsv.gz")
ids = pd.read_csv(f, sep="\t", usecols=[0]).iloc[:, 0].astype(str)
ens = ids.str.split("__").str[0].str.split(".").str[0]
g = ens.map(hs_ens)
summary.append(["GSE305638", "Ensembl", len(ids), int(g.notna().sum()), int(g.dropna().nunique())])

f = find_one(GEO / "GSE319887" / "suppl", "*_gene_counts.csv.gz")
ids = pd.read_csv(f, usecols=["gene_id"])["gene_id"].astype(str)
g = ids.str.split(".").str[0].map(hs_ens)
summary.append(["GSE319887", "Ensembl", len(ids), int(g.notna().sum()), int(g.dropna().nunique())])

for gse in ["GSE104288", "GSE226646"]:
    f = find_one(GEO / gse / "ncbi_counts", "*_raw_counts_GRCh38.p13_NCBI.tsv.gz")
    ids = pd.read_csv(f, sep="\t", usecols=["GeneID"])["GeneID"].astype(int)
    ok = ids.isin(valid_human)
    summary.append([gse, "NCBI Gene ID", len(ids), int(ok.sum()), int(ids[ok].nunique())])

mat_ids = read_series_matrix(find_one(GEO / "GSE102008" / "matrix", "*_series_matrix.txt.gz")).index
g = pd.Series(mat_ids).map(blood_probe)
summary.append(["GSE102008", f"chip probe (platform lists {blood_plat_n:,})", len(mat_ids), int(g.notna().sum()), int(g.dropna().nunique())])

mat_ids = read_series_matrix(find_one(GEO / "GSE98790" / "matrix", "*_series_matrix.txt.gz")).index
g = pd.Series(mat_ids).map(mouse_probe)
summary.append(["GSE98790", f"mouse chip probe -> one-to-one human (platform lists {mouse_plat_n:,})", len(mat_ids), int(g.notna().sum()), int(g.dropna().nunique())])

S = pd.DataFrame(summary, columns=["dataset", "row ID type", "rows in table", "rows with a human Gene ID", "unique human genes"])
S["% rows mapped"] = (100 * S["rows with a human Gene ID"] / S["rows in table"]).round(1)
S.to_csv(TABLES / "E1_02_mapping_summary.csv", index=False)
banner("E1_02 finished")
print(S.to_string(index=False))
print("\nNext: E1_03_clean_tables.py")
