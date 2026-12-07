r"""
E2_01_check_inputs.py  -  Experiment 2, step 1: check every input before the long run.

What it does
  1. Checks the 10 Experiment 1 fingerprints are there, with the expected columns.
  2. Checks the LINCS 2020 files: the big .gctx file (shape, gene IDs, signature IDs),
     siginfo, geneinfo, cellinfo, compoundinfo; and Reference\FRDA_known_drugs.csv.
  3. Checks that every signature in the .gctx is described in siginfo, and every gene in geneinfo.
  4. Prints the computer's memory (RAM), free disk space on the output drive, package versions.
  5. Times how long one chunk of the .gctx takes to read, and gives a rough reading time
     for the whole file (the scoring in E2_04 takes longer than the reading alone).

Reads   Experiment_1\Tables\fingerprints\*.csv, Experiment_1\Tables\E1_09_holds_up.csv,
        Raw Data\LINCS2020\*, Raw Data\Reference\FRDA_known_drugs.csv
Writes  Tables\E2_01_input_check.csv

Run:  %run "F:\FRDA\Experiments\Experiment_2\Python codes\E2_01_check_inputs.py"
Time: about 1-2 minutes (siginfo is 465 MB).
"""
import sys
import shutil
import importlib
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import E2_00_settings
importlib.reload(E2_00_settings)
from E2_00_settings import *  # noqa

banner("E2_01  Check inputs  " + stamp())
rows = []


def add(item, ok, detail):
    rows.append({"item": item, "ok": "OK" if ok else "PROBLEM", "detail": detail})
    print(f"{'OK     ' if ok else 'PROBLEM'}  {item}: {detail}", flush=True)


# 1. Fingerprints ------------------------------------------------------------
need = {"gene_id", "symbol", "score", "padj"}
for fp in FINGERPRINTS:
    p = E1_FP / f"{fp}.csv"
    if not p.exists():
        add(f"fingerprint {fp}", False, f"missing: {p}")
        continue
    d = pd.read_csv(p)
    miss = need - set(d.columns)
    add(f"fingerprint {fp}", not miss and d["gene_id"].is_unique,
        f"{len(d)} genes, {int((d['padj'] < QUERY_PADJ).sum())} changed (padj<{QUERY_PADJ})"
        + (f"; missing columns {miss}" if miss else "")
        + ("" if d["gene_id"].is_unique else "; DUPLICATE gene_id"))
p = E1_TABLES / "E1_09_holds_up.csv"
add("Experiment 1 trust labels", p.exists(), str(p))
if p.exists():
    for fp, lab in trust_labels().items():
        print(f"         {fp:18s} {lab}")

# 2. LINCS small files -------------------------------------------------------
for name in ["geneinfo_beta.txt", "cellinfo_beta.txt", "compoundinfo_beta.txt", "siginfo_beta.txt"]:
    p = LINCS / name
    add(name, p.exists(), f"{p.stat().st_size / 1e6:.1f} MB" if p.exists() else f"missing: {p}")
p = REF / "FRDA_known_drugs.csv"
add("FRDA_known_drugs.csv", p.exists(), str(p))

gi = read_geneinfo()
fs = gi["feature_space"].value_counts()
add("geneinfo gene spaces", True, ", ".join(f"{k} {v}" for k, v in fs.items()))

# 3. The big file ------------------------------------------------------------
try:
    import h5py
    add("h5py installed", True, h5py.__version__)
except ImportError:
    add("h5py installed", False, 'NOT installed. Run:  pip install "h5py==3.14.0"   then re-run this script.')
    raise SystemExit("Install h5py first.")

f, mat, genes, sigs = open_gctx()
add("gctx file", True, f"{gctx_path().name}: {mat.shape[0]:,} signatures x {mat.shape[1]:,} genes, "
    f"{mat.dtype}, chunks={mat.chunks}")
add("gctx genes all in geneinfo", set(genes) <= set(gi["gene_id"]),
    f"{len(set(genes) & set(gi['gene_id'])):,} of {len(genes):,}")

si = pd.read_csv(LINCS / "siginfo_beta.txt", sep="\t", usecols=["sig_id", "pert_type"], dtype=str)
cp = si[si["pert_type"] == "trt_cp"]
add("siginfo trt_cp rows", True, f"{len(cp):,} of {len(si):,} rows are drug (trt_cp) signatures")
add("gctx signatures all in siginfo", bool(pd.Index(sigs).isin(cp["sig_id"]).all()),
    f"{int(pd.Index(sigs).isin(cp['sig_id']).sum()):,} of {len(sigs):,}")

# 4. Computer ----------------------------------------------------------------
tot, avail = memory_gb()
add("RAM", tot is None or tot >= 8,
    "could not read" if tot is None else f"{tot:.1f} GB total, {avail:.1f} GB free "
    f"(E2_04 needs about 2 GB with CHUNK={CHUNK})")
du = shutil.disk_usage(EXP)
add("free disk (output drive)", du.free > 3e9, f"{du.free / 1e9:.1f} GB free (outputs need about 1 GB)")
import matplotlib
add("packages", True, f"Python {sys.version.split()[0]}, numpy {np.__version__}, pandas {pd.__version__}, "
    f"h5py {h5py.__version__}, matplotlib {matplotlib.__version__}")

# 5. Reading speed -----------------------------------------------------------
n = min(CHUNK, mat.shape[0])
start = mat.shape[0] // 2 - n // 2
t = time.time()
x = mat[start:start + n, :]
dt = time.time() - t
add("read speed", True, f"{n:,} signatures in {dt:.2f} s -> whole file about "
    f"{dt * mat.shape[0] / n / 60:.1f} min of reading (first read can be slower than repeats)")
add("value range of that chunk", True, f"min {x.min():.2f}, max {x.max():.2f}, missing {int(np.isnan(x).sum())}")
f.close()

pd.DataFrame(rows).to_csv(TABLES / "E2_01_input_check.csv", index=False)
bad = sum(r["ok"] != "OK" for r in rows)
print(f"\n{len(rows)} checks, {bad} problem(s). Saved Tables\\E2_01_input_check.csv")
print("Next: E2_02_query_genes.py" if bad == 0 else "Fix the PROBLEM lines first.")
