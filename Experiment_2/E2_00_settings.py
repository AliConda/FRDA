r"""
E2_00_settings.py  -  Experiment 2 (rank LINCS drugs against the FRDA fingerprints):
shared settings and helpers.

You do NOT need to run this file yourself. Every other E2_ script loads it.
(Running it only prints the folders and package versions, as a quick check.)

What is in here:
  1. Folder paths (inputs from Experiment 1 and Raw Data, outputs in Experiment_2).
  2. THE SWITCH: which fingerprints go into the final combined ranking.
  3. The fixed choices from the concept file (query size, cell-line groups, quality filter ...).
  4. Small helpers (opening the big LINCS file, timing, logging).

Python env: Nvidia_CUDML (Python 3.9). Needs numpy, pandas, h5py, matplotlib.
If h5py is missing:   pip install "h5py==3.14.0"
"""
import os
import sys
import time
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd

# ---------------------------------------------------------------------------
# 1. Folders
# ---------------------------------------------------------------------------
# FRDA_ROOT / E1_DIR / E2_OUT can be set as environment variables for testing elsewhere.
ROOT = Path(os.environ.get("FRDA_ROOT", r"F:\FRDA"))
RAW = ROOT / "Raw Data"
LINCS = RAW / "LINCS2020"
REF = RAW / "Reference"

E1 = Path(os.environ.get("E1_DIR", str(ROOT / "Experiments" / "Experiment_1")))
E1_TABLES = E1 / "Tables"
E1_FP = E1_TABLES / "fingerprints"            # the 10 fingerprints made in Experiment 1

EXP = Path(os.environ.get("E2_OUT", str(ROOT / "Experiments" / "Experiment_2")))
TABLES = EXP / "Tables"
IMAGES = EXP / "Images"
FINDINGS = EXP / "Findings and conclusion"
RANK_DIR = TABLES / "rankings"                # one ranked drug list per fingerprint (E2_05)
PARTS = TABLES / "E2_04_parts"                # temporary pieces of the long E2_04 run
for _d in (TABLES, IMAGES, FINDINGS, RANK_DIR):
    _d.mkdir(parents=True, exist_ok=True)

# ---------------------------------------------------------------------------
# 2. THE SWITCH  (the only line you may want to change)
# ---------------------------------------------------------------------------
# Which fingerprints go into the COMBINED (consensus) ranking in E2_05 / E2_06:
#   "all"      = keep all 10, each labelled by how it did in Experiment 1 (default, recommended)
#   "trusted"  = only fingerprints that HELD UP in Experiment 1 (E1_09_holds_up.csv says YES)
# E2_04 always scores all 10, so after changing this you only re-run E2_05 and E2_06.
FINGERPRINT_CHOICE = "all"

# ---------------------------------------------------------------------------
# 3. Fixed choices (concept file, section 5)
# ---------------------------------------------------------------------------
FINGERPRINTS = [
    "fp01_heart", "fp02_sensory", "fp03_neuralcrest", "fp04_motor", "fp05_skin",
    "fp06_blood", "fp07_muscle", "fp08_mouse_heart", "fp09_mouse_cereb", "fp10_mouse_drg",
]

# LINCS cell lines grouped by the FRDA tissue they stand in for (names exactly as in cellinfo_beta.txt).
#   nerve      : NEU (neurons) and NPC (neural progenitors), both made from the same stem-cell line
#                (cellinfo alias "NPC-8330-8"); SHSY5Y and SKNSH are neuroblastoma lines, which
#                come from neural crest (cellinfo lineage: autonomic ganglia / CNS).
#   fibroblast : 1HAE ("normal fibroblast sample") + IMR90, HFL1, WI38 (normal lung fibroblasts).
#   blood      : every line whose cellinfo lineage is "haematopoietic_and_lymphoid_tissue",
#                EXCEPT PHH (its cellinfo alias is HEPATOCYTES, i.e. liver cells), PLUS CD34
#                (normal blood stem cells; lineage left blank in cellinfo). Built in E2_03.
#   muscle     : SKL (cellinfo provider_catalog_id CC-2561 = Lonza "SkMC" skeletal muscle cells).
# There is NO heart line and NO dorsal-root-ganglion line in LINCS.
CELL_GROUPS = {
    "nerve": ["NEU", "NPC", "SHSY5Y", "SKNSH"],
    "fibroblast": ["1HAE", "IMR90", "HFL1", "WI38"],
    "blood": "RULE",       # filled in by blood_lines() below, from cellinfo_beta.txt
    "muscle": ["SKL"],
}
BLOOD_EXCLUDE = ["PHH"]
BLOOD_ADD = ["CD34"]

# Fingerprint -> matched LINCS cell-line group (None = no matching line exists: pooled only).
FP_MATCH = {
    "fp01_heart": None,            # no heart cells in LINCS
    "fp02_sensory": "nerve",
    "fp03_neuralcrest": "nerve",
    "fp04_motor": "nerve",
    "fp05_skin": "fibroblast",
    "fp06_blood": "blood",
    "fp07_muscle": "muscle",
    "fp08_mouse_heart": None,      # no heart cells in LINCS
    "fp09_mouse_cereb": "nerve",
    "fp10_mouse_drg": "nerve",     # no DRG line; nearest = nerve group
}

# Query gene lists for the CMap-style score (WTCS):
QUERY_PADJ = 0.05      # a gene must be "changed" in Experiment 1 (adjusted p < 0.05)
N_QUERY = 150          # at most 150 up + 150 down genes (the CMap 2017 query limit)
MIN_QUERY = 10         # at least 10 genes per direction, else WTCS is not computed (CMap minimum)

# Gene spaces in LINCS (geneinfo_beta.txt column feature_space):
#   landmark      = 978 genes actually measured
#   best inferred = 9,196 genes predicted well from the landmarks
#   BING          = landmark + best inferred (the space CMap itself uses for queries)
SPACE_BING = ("landmark", "best inferred")
SPACE_LM = ("landmark",)

# Signature quality: main ranking uses ALL signatures; a check ranking uses only qc_pass == 1.
# (Reason: the NEU neuron line has very few qc_pass signatures - see E2_03_cell_groups.csv.)
QUALITY_VARIANTS = ["all", "qc_pass"]
QUALITY_MAIN = "all"

MIN_SIGS = 3           # a drug is ranked only if it has at least 3 signatures in that ranking
MIN_FP_FRACTION = 0.5  # combined ranking: a drug needs a score in at least half the fingerprints used

# The score that orders the ranked lists (the other two are reported next to it):
PRIMARY_SCORE = "ncs"  # "ncs" (CMap WTCS, normalised per cell line), "spearman_bing" or "spearman_lm"
SCORES = ["ncs", "spearman_bing", "spearman_lm"]

# Big-file reading: signatures per chunk (each chunk = CHUNK x 12,328 x 4 bytes; 4,000 -> ~200 MB).
CHUNK = int(os.environ.get("E2_CHUNK", "4000"))
MAX_CHUNKS = int(os.environ.get("E2_MAX_CHUNKS", "0"))   # 0 = all (only set for testing)

# Known FRDA drugs: Raw Data\Reference\FRDA_known_drugs.csv (column lincs_pert_ids) plus stand-ins.
# bardoxolone methyl (BRD-K22848513; compoundinfo alias "bardoxolone-methyl") is the close chemical
# cousin of omaveloxolone, which is not in LINCS 2020.
STAND_INS = {"omaveloxolone": ("bardoxolone methyl (stand-in)", ["BRD-K22848513"])}

SEED = 1


# ---------------------------------------------------------------------------
# 4. Helpers
# ---------------------------------------------------------------------------
def banner(text):
    print("\n" + "=" * 78 + "\n" + text + "\n" + "=" * 78, flush=True)


def stamp():
    return time.strftime("%Y-%m-%d %H:%M:%S")


def log(msg, logfile):
    print(msg, flush=True)
    with open(logfile, "a", encoding="utf-8") as fh:
        fh.write(msg + "\n")


def find_one(folder, pattern):
    hits = sorted(Path(folder).glob(pattern))
    if len(hits) != 1:
        raise FileNotFoundError(f"Expected 1 file matching {pattern} in {folder}, found {len(hits)}")
    return hits[0]


def gctx_path():
    return find_one(LINCS, "level5_beta_trt_cp_n*.gctx")


def open_gctx():
    """Open the big LINCS file. Returns (h5py file, matrix dataset, gene ids, signature ids).
    The matrix is stored signatures x genes (rows = signatures), float32."""
    import h5py
    f = h5py.File(gctx_path(), "r")
    mat = f["0/DATA/0/matrix"]
    genes = np.array([int(g) for g in f["0/META/ROW/id"][:].astype(str)])
    sigs = f["0/META/COL/id"][:].astype(str)
    if mat.shape != (len(sigs), len(genes)):
        raise ValueError(f"Unexpected matrix shape {mat.shape} vs {len(sigs)} sigs x {len(genes)} genes")
    return f, mat, genes, sigs


def read_geneinfo():
    g = pd.read_csv(LINCS / "geneinfo_beta.txt", sep="\t", keep_default_na=False)
    g["gene_id"] = g["gene_id"].astype(int)
    return g


def read_cellinfo():
    return pd.read_csv(LINCS / "cellinfo_beta.txt", sep="\t", keep_default_na=False)


def blood_lines(cellinfo):
    lin = cellinfo.loc[cellinfo["cell_lineage"] == "haematopoietic_and_lymphoid_tissue", "cell_iname"]
    lines = [c for c in lin if c not in BLOOD_EXCLUDE] + [c for c in BLOOD_ADD if c not in set(lin)]
    return sorted(lines)


def cell_groups(cellinfo=None):
    if cellinfo is None:
        cellinfo = read_cellinfo()
    out = {}
    for g, v in CELL_GROUPS.items():
        out[g] = blood_lines(cellinfo) if v == "RULE" else list(v)
    return out


def trust_labels():
    """Fingerprint -> trust label, from Experiment 1 (E1_09_holds_up.csv)."""
    h = pd.read_csv(E1_TABLES / "E1_09_holds_up.csv", keep_default_na=False)
    lab = {}
    for _, r in h.iterrows():
        v = str(r["holds_up"]).strip().upper()
        lab[r["core_fingerprint"]] = {"YES": "held up", "NO": "did not hold up",
                                      "NO CHECK SET": "not checked"}.get(v, v)
    lab["fp04_motor"] = lab.get("fp04_motor", "?") + " (weak: 1 patient)"
    return lab


def used_fingerprints():
    if FINGERPRINT_CHOICE == "all":
        return list(FINGERPRINTS)
    if FINGERPRINT_CHOICE == "trusted":
        h = pd.read_csv(E1_TABLES / "E1_09_holds_up.csv", keep_default_na=False)
        ok = set(h.loc[h["holds_up"].str.upper() == "YES", "core_fingerprint"])
        return [f for f in FINGERPRINTS if f in ok]
    raise ValueError('FINGERPRINT_CHOICE must be "all" or "trusted"')


def file_hash(paths):
    h = hashlib.md5()
    for p in paths:
        h.update(Path(p).read_bytes())
    return h.hexdigest()[:12]


def memory_gb():
    """(total, available) RAM in GB, or (None, None) if it cannot be read."""
    try:
        if sys.platform.startswith("win"):
            import ctypes

            class MS(ctypes.Structure):
                _fields_ = [("dwLength", ctypes.c_ulong), ("dwMemoryLoad", ctypes.c_ulong),
                            ("ullTotalPhys", ctypes.c_ulonglong), ("ullAvailPhys", ctypes.c_ulonglong),
                            ("ullTotalPageFile", ctypes.c_ulonglong), ("ullAvailPageFile", ctypes.c_ulonglong),
                            ("ullTotalVirtual", ctypes.c_ulonglong), ("ullAvailVirtual", ctypes.c_ulonglong),
                            ("sullAvailExtendedVirtual", ctypes.c_ulonglong)]
            m = MS()
            m.dwLength = ctypes.sizeof(MS)
            ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(m))
            return m.ullTotalPhys / 1e9, m.ullAvailPhys / 1e9
        info = {}
        with open("/proc/meminfo") as fh:
            for line in fh:
                k, v = line.split(":")
                info[k] = int(v.split()[0]) * 1024
        return info["MemTotal"] / 1e9, info.get("MemAvailable", 0) / 1e9
    except Exception:
        return None, None


if __name__ == "__main__":
    banner("E2_00_settings: folder check")
    for name, path in [("ROOT", ROOT), ("LINCS2020", LINCS), ("Reference", REF),
                       ("E1 fingerprints", E1_FP), ("Experiment_2", EXP), ("Tables", TABLES),
                       ("Images", IMAGES), ("Findings", FINDINGS)]:
        print(f"{name:16s} {'OK ' if path.exists() else 'MISSING'} {path}")
    print("\nFINGERPRINT_CHOICE =", FINGERPRINT_CHOICE, "->", used_fingerprints())
    try:
        import h5py, matplotlib
        print(f"\nnumpy {np.__version__}, pandas {pd.__version__}, h5py {h5py.__version__}, "
              f"matplotlib {matplotlib.__version__}")
    except ImportError as e:
        print("\nMISSING PACKAGE:", e, '\nInstall with:  pip install "h5py==3.14.0"')
