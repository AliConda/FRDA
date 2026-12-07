r"""
E3_00_settings.py  -  Experiment 3 (does the drug ranking work?): shared settings and helpers.

You do NOT need to run this file yourself. Every other E3_ script loads it.
(Running it only prints the folders, as a quick check.)

What is in here:
  1. Folder paths (inputs from Experiments 1 and 2 and Raw Data, outputs in Experiment_3).
  2. The fixed choices from the concept file: which known drugs count as "positives",
     the main (pre-declared) settings, and the settings grid for the open questions.
  3. Helpers: average precision (AP) with ties, the random-ranking baseline, ranking a list.

Python env: Nvidia_CUDML (Python 3.9). Needs numpy, pandas, scipy, matplotlib (all already used in Exp 1/2).
"""
import os
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

# ---------------------------------------------------------------------------
# 1. Folders
# ---------------------------------------------------------------------------
# FRDA_ROOT / E1_DIR / E2_DIR / E3_OUT can be set as environment variables for testing elsewhere.
ROOT = Path(os.environ.get("FRDA_ROOT", r"F:\FRDA"))
RAW = ROOT / "Raw Data"
GEO = RAW / "GEO"
REF = RAW / "Reference"

E1 = Path(os.environ.get("E1_DIR", str(ROOT / "Experiments" / "Experiment_1")))
E1_TABLES = E1 / "Tables"
E1_FP = E1_TABLES / "fingerprints"
E1_CLEAN = E1_TABLES / "E1_03_clean"

E2 = Path(os.environ.get("E2_DIR", str(ROOT / "Experiments" / "Experiment_2")))
E2_TABLES = E2 / "Tables"
E2_RANK = E2_TABLES / "rankings"

EXP = Path(os.environ.get("E3_OUT", str(ROOT / "Experiments" / "Experiment_3")))
TABLES = EXP / "Tables"
IMAGES = EXP / "Images"
FINDINGS = EXP / "Findings and conclusion"
VAL_DIR = TABLES / "validation_signatures"     # treatment effects from the Group 3 sets (E3_04)
for _d in (TABLES, IMAGES, FINDINGS, VAL_DIR):
    _d.mkdir(parents=True, exist_ok=True)

# ---------------------------------------------------------------------------
# 2. Fixed choices (concept file, section 5)
# ---------------------------------------------------------------------------
FINGERPRINTS = [
    "fp01_heart", "fp02_sensory", "fp03_neuralcrest", "fp04_motor", "fp05_skin",
    "fp06_blood", "fp07_muscle", "fp08_mouse_heart", "fp09_mouse_cereb", "fp10_mouse_drg",
]
# Same matching as Experiment 2 (E2_00_settings.FP_MATCH). None = no matching LINCS line.
FP_MATCH = {
    "fp01_heart": None, "fp02_sensory": "nerve", "fp03_neuralcrest": "nerve", "fp04_motor": "nerve",
    "fp05_skin": "fibroblast", "fp06_blood": "blood", "fp07_muscle": "muscle",
    "fp08_mouse_heart": None, "fp09_mouse_cereb": "nerve", "fp10_mouse_drg": "nerve",
}

# Positives = known FRDA drugs, by the label in Raw Data\Reference\FRDA_known_drugs.csv
# (carried into Experiment 2's Tables\E2_03_known_drugs_in_LINCS.csv).
#   "main"  = every label that starts with "positive" (includes bardoxolone methyl, the stand-in
#             for omaveloxolone)
#   "broad" = main + "uncertain" (mixed or symptom-only trial results)
#   idebenone (label "negative", phase III failed) is never a positive; its place is reported.
POSITIVE_SETS = ("main", "broad")

# The MAIN test uses exactly the Experiment 2 settings, fixed before looking (pre-declared):
MAIN = {"score": "ncs", "min_sigs": 3, "named_only": False, "fp_choice": "all"}

# The grid for the open questions from Experiment 2 (section 5 of its results file):
GRID_SCORES = ["ncs", "ncs_tiebreak", "spearman_bing", "spearman_lm"]
#   ncs_tiebreak = order by the CMap score (NCS), and break its ties (e.g. the many 0s)
#                  with the BING correlation score.
GRID_MIN_SIGS = [3, 6, 10, 20]
GRID_NAMED = [False, True]       # True = drop unnamed research compounds (BRD number only) first
GRID_FP_CHOICE = ["all", "trusted"]

N_NULL = 10000          # random rankings for the baseline / p-value of each AP
N_TIE = 200             # random orders inside ties, to get the tie-fair AP
TOP_N = 100             # "top of the list" for the signature-count check
SEED = 1


# ---------------------------------------------------------------------------
# 3. Helpers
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


def e2_settings():
    """Load Experiment 2's settings module (cell-line groups, trust labels). Read only."""
    sys.path.insert(0, str(E2 / "Python codes"))
    import importlib
    os.environ.setdefault("E2_OUT", str(E2))
    import E2_00_settings as e2
    importlib.reload(e2)
    return e2


def trusted_fingerprints():
    h = pd.read_csv(E1_TABLES / "E1_09_holds_up.csv", keep_default_na=False)
    ok = set(h.loc[h["holds_up"].str.upper() == "YES", "core_fingerprint"])
    return [f for f in FINGERPRINTS if f in ok]


def fp_list(choice):
    return list(FINGERPRINTS) if choice == "all" else trusted_fingerprints()


def known_drugs():
    """Known FRDA drugs found in LINCS, one row per LINCS drug name, with the positive sets."""
    kn = pd.read_csv(E2_TABLES / "E2_03_known_drugs_in_LINCS.csv", keep_default_na=False)
    kn = kn[kn["lincs_drug_name"] != ""].copy()
    rows = []
    for _, r in kn.iterrows():
        lab = str(r["label"]).lower()
        for nm in str(r["lincs_drug_name"]).split(";"):
            rows.append({"known_drug": r["known_drug"], "label": r["label"], "lincs_drug_name": nm,
                         "main": lab.startswith("positive"),
                         "broad": lab.startswith("positive") or lab.startswith("uncertain"),
                         "negative": lab.startswith("negative")})
    return pd.DataFrame(rows)


def positives(kd, which):
    """dict LINCS name -> known drug, for positive set `which` ("main" or "broad")."""
    k = kd[kd[which]]
    return dict(zip(k["lincs_drug_name"], k["known_drug"]))


def ap_from_positions(pos, n):
    """Average precision from the 1-based positions of the positives in a list of n (no ties)."""
    pos = np.sort(np.asarray(pos))
    k = np.arange(1, len(pos) + 1)
    return float(np.mean(k / pos)) if len(pos) else np.nan


_NULL_CACHE = {}


def null_ap(k, n, n_null=N_NULL, seed=SEED):
    """AP of k positives placed at random in a list of n (n_null times). Same answer for same k, n."""
    key = (k, n, n_null, seed)
    if key not in _NULL_CACHE:
        _NULL_CACHE[key] = _null_ap(k, n, n_null, seed)
    return _NULL_CACHE[key]


def _null_ap(k, n, n_null, seed):
    rng = np.random.default_rng(seed + 1000 * k + n)
    if k == 0:
        return np.array([])
    pos = np.empty((n_null, k), dtype=np.int64)
    for i in range(n_null):
        pos[i] = rng.choice(n, size=k, replace=False) + 1
    pos.sort(axis=1)
    return (np.arange(1, k + 1)[None, :] / pos).mean(axis=1)


def tie_fair_positions(values, is_pos, n_tie=N_TIE, seed=SEED):
    """
    values: scores (lower = better), is_pos: bool array. Each positive's place is
    (number of drugs with a strictly better score) + a random place inside its tie.
    Ties are broken at random n_tie times; returns one array of 1-based positions per time.
    If no positive sits in a tie, one exact answer is returned.
    """
    values = np.asarray(values, dtype=float)
    is_pos = np.asarray(is_pos, dtype=bool)
    srt = np.sort(values)
    pv = values[is_pos]
    better = np.searchsorted(srt, pv, side="left")            # drugs strictly better
    size = np.searchsorted(srt, pv, side="right") - better    # tie size (1 = no tie)
    if (size <= 1).all():
        return [better + 1]
    rng = np.random.default_rng(seed)
    groups = {}
    for i, v in enumerate(pv):
        groups.setdefault(v, []).append(i)
    out = []
    for _ in range(n_tie):
        pos = better + 1
        for v, idx in groups.items():
            m = size[idx[0]]
            if m > 1:
                pos[idx] = better[idx[0]] + 1 + rng.choice(m, size=len(idx), replace=False)
        out.append(pos.copy())
    return out


def ap_test(values, is_pos, n_null=N_NULL):
    """
    The test used everywhere in Experiment 3.
    Returns dict: n (drugs in list), k (positives in list), ap (tie-fair: mean over random tie orders),
    baseline (mean AP of random rankings), lift (ap / baseline), p (share of random rankings with AP >= ap),
    ap_needed (AP a list would need for p < 0.05), auc (chance 0.5; ties count half),
    median_pct (middle percentile of the positives, 0 = top).
    """
    values = np.asarray(values, dtype=float)
    is_pos = np.asarray(is_pos, dtype=bool)
    n, k = len(values), int(is_pos.sum())
    res = {"n": n, "k": k, "ap": np.nan, "baseline": np.nan, "lift": np.nan, "p": np.nan,
           "ap_needed": np.nan, "auc": np.nan, "median_pct": np.nan}
    if k == 0 or n < 2:
        return res
    aps = [ap_from_positions(p, n) for p in tie_fair_positions(values, is_pos)]
    ap = float(np.mean(aps))
    null = null_ap(k, n, n_null)
    r = pd.Series(values).rank(method="average").values      # ties share the middle rank
    neg = n - k
    auc = (1 - (r[is_pos].sum() - k * (k + 1) / 2) / (k * neg)) if neg > 0 else np.nan  # low score = good
    res.update({"ap": ap, "baseline": float(null.mean()), "lift": ap / float(null.mean()),
                "p": float((np.sum(null >= ap - 1e-12) + 1) / (len(null) + 1)),
                "ap_needed": float(np.quantile(null, 0.95)), "auc": float(auc),
                "median_pct": float(np.median(r[is_pos] / n))})
    return res


def bh_adjust(p):
    """Benjamini-Hochberg adjusted p-values (NaN kept)."""
    p = np.asarray(p, dtype=float)
    out = np.full_like(p, np.nan)
    ok = ~np.isnan(p)
    pv = p[ok]
    m = len(pv)
    if m == 0:
        return out
    order = np.argsort(pv)
    ranked = pv[order] * m / np.arange(1, m + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    adj = np.empty(m)
    adj[order] = np.clip(ranked, 0, 1)
    out[ok] = adj
    return out


def safe_remove_tree(path):
    """Delete a temporary folder; on Windows a locked file must not stop the script."""
    import shutil
    try:
        shutil.rmtree(path)
    except Exception as e:  # noqa
        print(f"Note: could not delete {path} ({e}). Nothing is lost; delete it by hand later.")


def test_list(table, score_col, pos_map, drug_col="drug"):
    """
    Run ap_test on one ranked list. table: DataFrame with a drug column and a score column
    (lower = better). pos_map: LINCS name -> known drug. If one known drug has two LINCS names
    in the list, only its better-placed name is kept (so it is counted once).
    Returns (result dict, DataFrame of the positives found with their percentile).
    """
    t = table[[drug_col, score_col]].dropna().copy()
    t["known"] = t[drug_col].map(pos_map)
    dup = t[t["known"].notna()].sort_values(score_col).duplicated("known")
    t = t.drop(dup[dup].index)
    is_pos = t["known"].notna().values
    res = ap_test(t[score_col].values, is_pos)
    pct = t[score_col].rank(method="average") / len(t)
    found = pd.DataFrame({"lincs_drug_name": t.loc[is_pos, drug_col].values,
                          "known_drug": t.loc[is_pos, "known"].values,
                          "percentile": pct[is_pos].round(4).values})
    return res, found


if __name__ == "__main__":
    banner("E3_00_settings: folder check")
    for name, path in [("ROOT", ROOT), ("GEO", GEO), ("Experiment_1 Tables", E1_TABLES),
                       ("E1 fingerprints", E1_FP), ("Experiment_2 Tables", E2_TABLES),
                       ("E2 rankings", E2_RANK), ("Experiment_3", EXP), ("Tables", TABLES),
                       ("Images", IMAGES), ("Findings", FINDINGS)]:
        print(f"{name:20s} {'OK ' if path.exists() else 'MISSING'} {path}")
