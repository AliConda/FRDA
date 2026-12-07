r"""
E4_04_blood_data.py  -  Experiment 4, step 4 (PART 2): build the tables for the severity test.

1. GSE102008 (whole blood, 733 samples). Keep FRDA patients who have ALL of: functional stage
   (FDS, the severity score), age, the shorter GAA repeat, age of onset; and RIN above 1 (as in
   Experiment 1). Every model in E4_05 uses exactly these patients, so the models are compared fairly.
   Which of "gaa1"/"gaa2" is the shorter allele is CHECKED here from the numbers, not assumed.
   Gene values: the Experiment 1 table (Tables\E1_03_clean\GSE102008_matrix.csv.gz: the authors'
   normalised, batch-corrected values, one row per NCBI gene).
2. GSE11204 (blood, Agilent two-colour chip, each sample against the same reference RNA).
   Keep the 28 FRDA children who have ICARS (an ataxia score) and GAA. Values are the sample/
   reference ratios: we take log2. Probes are matched to NCBI gene IDs with the chip's own table
   (in the SOFT file) and averaged per gene. Genes missing in more than 20% of the children are
   dropped; other gaps are filled with that gene's median.

Writes  Tables\E4_04_cohort_flow.csv          how many patients are left after each filter
        Tables\E4_04_cohort.csv               the GSE102008 patients used (clinical columns)
        Tables\E4_04_gse11204_children.csv    the 28 children (age, sex, onset, ICARS, GAA)
        Tables\E4_04_data\blood_genes.npz     gene values, GSE102008 patients
        Tables\E4_04_data\gse11204_genes.npz  gene values, GSE11204 children
        Tables\E4_04_summary.txt

Run:  %run "F:\FRDA\Experiments\Experiment_4\Python codes\E4_04_blood_data.py"
Time: about 1 minute (reads a 60 MB and a 16 MB file).
"""
import sys
import io
import gzip
import importlib
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import E4_00_settings as S
importlib.reload(S)
import numpy as np
import pandas as pd

log = []
def note(*a):
    msg = " ".join(str(x) for x in a)
    log.append(msg); S.say(msg)

# ---------------------------------------------------------------------------
# 1. GSE102008
# ---------------------------------------------------------------------------
s = S.read_samples(S.BLOOD_SET)
k = S.characteristics(s, "ch1")
k["gsm"] = s["geo_accession"]
num = {}
for c in ("age", "onset", "gaa1", "gaa2", "functional stage", "rin"):
    num[c] = pd.to_numeric(k[c], errors="coerce")
both = num["gaa1"].notna() & num["gaa2"].notna()
n_g1_long = int((num["gaa1"][both] > num["gaa2"][both]).sum())
n_g1_short = int((num["gaa1"][both] < num["gaa2"][both]).sum())
n_eq = int((num["gaa1"][both] == num["gaa2"][both]).sum())
note("GAA check (patients with both alleles = %d): gaa1 > gaa2 in %d, gaa1 < gaa2 in %d, equal in %d"
     % (int(both.sum()), n_g1_long, n_g1_short, n_eq))
if n_g1_short == 0:
    short, long_ = "gaa2", "gaa1"
    note("=> gaa2 is never longer than gaa1, so gaa2 is the SHORTER allele (used as 'GAA short').")
elif n_g1_long == 0:
    short, long_ = "gaa1", "gaa2"
    note("=> gaa1 is never longer than gaa2, so gaa1 is the SHORTER allele (used as 'GAA short').")
else:
    short, long_ = None, None
    note("=> mixed order: 'GAA short' = the smaller of the two numbers.")

coh = pd.DataFrame({
    "gsm": k["gsm"], "pidn": k["pidn"], "status": k["status"], "sex": k["sex"], "site": k["site"],
    "batch": k["batch"], "sample_number": k["sample number"], "rin": num["rin"], "age": num["age"],
    "onset": num["onset"], "fds": num["functional stage"],
    "gaa_short": num[short] if short else np.fmin(num["gaa1"], num["gaa2"]).where(both),
    "gaa_long": num[long_] if long_ else np.fmax(num["gaa1"], num["gaa2"]).where(both),
})
mat_cols = pd.read_csv(S.BLOOD_MATRIX, nrows=0).columns[1:]
flow = []
def step(name, mask):
    flow.append(dict(step=name, patients=int(mask.sum())))
m = coh.status.str.lower().eq("patient"); step("FRDA patients in GSE102008", m)
m &= coh.fds.notna(); step("... with functional stage (FDS)", m)
m &= coh.age.notna(); step("... and age", m)
m &= coh.gaa_short.notna(); step("... and the shorter GAA repeat", m)
m &= coh.onset.notna(); step("... and age of onset", m)
m &= coh.rin > S.MIN_RIN; step("... and RIN above %g" % S.MIN_RIN, m)
m &= coh.gsm.isin(mat_cols); step("... and in the gene table", m)
flow = pd.DataFrame(flow)
flow.to_csv(S.TABLES / "E4_04_cohort_flow.csv", index=False)
note(flow.to_string(index=False))
coh = coh[m].reset_index(drop=True)
coh.to_csv(S.TABLES / "E4_04_cohort.csv", index=False)
note("Cohort: %d patients; sites %s; FDS from %g to %g; age %g to %g"
     % (len(coh), coh.site.value_counts().to_dict(), coh.fds.min(), coh.fds.max(), coh.age.min(), coh.age.max()))
note("People with more than one sample in the cohort: %d" % int((coh.pidn.value_counts() > 1).sum()))
def sp(a, b):
    return a.rank().corr(b.rank())
note("Spearman correlations in the cohort (FDS vs): age %.2f, GAA short %.2f, onset %.2f, duration %.2f"
     % (sp(coh.fds, coh.age), sp(coh.fds, coh.gaa_short), sp(coh.fds, coh.onset), sp(coh.fds, coh.age - coh.onset)))

x = pd.read_csv(S.BLOOD_MATRIX, index_col=0, usecols=["gene_id"] + list(coh.gsm))
x = x[coh.gsm]
note("Gene table: %d genes x %d patients; missing values: %d" % (x.shape[0], x.shape[1], int(x.isna().sum().sum())))
np.savez_compressed(S.DATA4 / "blood_genes.npz", X=x.T.values.astype(np.float32),
                    genes=x.index.values.astype(np.int64), gsm=np.array(coh.gsm))

# ---------------------------------------------------------------------------
# 2. GSE11204 children
# ---------------------------------------------------------------------------
s2 = S.read_samples(S.EXT_SET)
f2 = S.sample_fields(s2)
ch = f2[f2["ch2text"].str.contains("ICARS", case=False)].copy()
kid = pd.DataFrame({"gsm": s2.loc[ch.index, "geo_accession"],
                    "id": S.extract(ch["title"], r"vs\.\s*(.*)$")})
for name, fld, rx in S.CLIN_11204:
    v = S.extract(ch[fld], rx)
    kid[name.replace(" ", "_")] = v if name == "sex" else pd.to_numeric(v, errors="coerce")
kid = kid.rename(columns={"short_GAA": "gaa_short", "long_GAA": "gaa_long", "onset_age": "onset"})
kid = kid.reset_index(drop=True)
note("\nGSE11204: samples with ICARS = %d; distinct children = %d; all fields read: %s"
     % (len(kid), kid.id.str.lower().nunique(), bool(kid.drop(columns=["gsm", "id"]).notna().all().all())))
note("Children: age %g to %g; ICARS %g to %g" % (kid.age.min(), kid.age.max(), kid.ICARS.min(), kid.ICARS.max()))
kid.to_csv(S.TABLES / "E4_04_gse11204_children.csv", index=False)

# chip table: probe ID -> NCBI gene ID (column GENE)
lines = []
with gzip.open(S.EXT_SOFT, "rt", encoding="utf-8", errors="replace") as fh:
    on = False
    for line in fh:
        if line.startswith("!platform_table_begin"):
            on = True; continue
        if line.startswith("!platform_table_end"):
            break
        if on:
            lines.append(line)
plat = pd.read_csv(io.StringIO("".join(lines)), sep="\t", dtype=str, usecols=["ID", "GENE"])
plat = plat.dropna()
plat["GENE"] = pd.to_numeric(plat["GENE"], errors="coerce")
plat = plat.dropna()
pmap = dict(zip(plat["ID"].astype(str), plat["GENE"].astype(np.int64)))
mx = pd.read_csv(S.EXT_MATRIX, sep="\t", comment="!", index_col=0)
mx.index = mx.index.astype(str)
mx = mx[kid.gsm]
note("GSE11204 chip: %d probes in the matrix, %d with an NCBI gene ID" % (len(mx), int(mx.index.isin(list(pmap)).sum())))
mx = mx[mx.index.isin(list(pmap))]
with np.errstate(divide="ignore", invalid="ignore"):
    lg = np.log2(mx.where(mx > 0))
lg["gene"] = [pmap[i] for i in lg.index]
g = lg.groupby("gene").mean()
miss = g.isna().mean(axis=1)
g = g[miss <= 0.2]
g = g.apply(lambda r: r.fillna(r.median()), axis=1)
shared = np.intersect1d(g.index.values, x.index.values)
note("GSE11204 genes after averaging probes: %d (dropped for >20%% missing: %d); shared with GSE102008: %d"
     % (len(g), int((miss > 0.2).sum()), len(shared)))
np.savez_compressed(S.DATA4 / "gse11204_genes.npz", X=g.T.values.astype(np.float32),
                    genes=g.index.values.astype(np.int64), gsm=np.array(kid.gsm))

open(S.TABLES / "E4_04_summary.txt", "w", encoding="utf-8").write("\n".join(log) + "\n")
S.say("\nWritten: Tables\\E4_04_cohort_flow.csv, E4_04_cohort.csv, E4_04_gse11204_children.csv, "
      "E4_04_summary.txt, E4_04_data\\*.npz")
