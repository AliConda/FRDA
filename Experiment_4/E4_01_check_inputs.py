r"""
E4_01_check_inputs.py  -  Experiment 4, step 1: are all the inputs there?

Checks, and changes nothing:
  - every GEO folder in Raw Data\GEO has samples.csv and a SOFT file, and has a reading rule in
    E4_00_settings (and every rule has a folder), so no dataset is silently left out;
  - the ArrayExpress, PRIDE and Metabolomics folders;
  - the two files part 2 needs: the GSE102008 table from Experiment 1 and the GSE11204 files.
Writes Tables\E4_01_input_check.csv and stops with a message if something is missing.

Run:  %run "F:\FRDA\Experiments\Experiment_4\Python codes\E4_01_check_inputs.py"
Time: a few seconds.
"""
import sys
import importlib
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import E4_00_settings as S
importlib.reload(S)
import pandas as pd

rows = []
def add(what, path, ok, note=""):
    rows.append(dict(item=what, path=str(path), ok="yes" if ok else "NO", note=note))

on_disk = sorted(p.name for p in S.GEO.iterdir() if p.is_dir() and p.name.startswith("GSE"))
for acc in on_disk:
    d = S.GEO / acc
    add(acc + " samples.csv", d / "samples.csv", (d / "samples.csv").exists())
    add(acc + " SOFT file", d / "soft", any((d / "soft").glob("*.soft.gz")))
    add(acc + " reading rule", "E4_00_settings.DATASETS", acc in S.DATASETS,
        "" if acc in S.DATASETS else "folder has no rule: add one")
for acc in S.DATASETS:
    if acc not in on_disk:
        add(acc + " folder", S.GEO / acc, False, "rule but no folder")
for acc, info in S.OTHER_SETS.items():
    add(acc + " folder", info["folder"], info["folder"].exists())
add("GSE102008 gene table (Exp 1)", S.BLOOD_MATRIX, S.BLOOD_MATRIX.exists(),
    "made by Experiment 1 script E1_03")
add("GSE11204 series matrix", S.EXT_MATRIX, S.EXT_MATRIX.exists())
add("GSE11204 SOFT (gene names)", S.EXT_SOFT, S.EXT_SOFT.exists())

# Python packages part 2 needs
for pkg in ("scipy", "sklearn", "matplotlib"):
    try:
        __import__(pkg); add("python package " + pkg, "-", True)
    except Exception:
        add("python package " + pkg, "-", False, "install it in Nvidia_CUDML")

t = pd.DataFrame(rows)
t.to_csv(S.TABLES / "E4_01_input_check.csv", index=False)
bad = t[t.ok == "NO"]
S.say("GEO folders on disk:", len(on_disk), "| rules:", len(S.DATASETS), "| other sources:", len(S.OTHER_SETS))
S.say("Checks:", len(t), "| failed:", len(bad))
if len(bad):
    S.say(bad.to_string(index=False))
    raise SystemExit("Something is missing (see above). Fix it before running E4_02.")
S.say("All inputs present. Written:", S.TABLES / "E4_01_input_check.csv")
