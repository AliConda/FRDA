r"""
E4_02_field_inventory.py  -  Experiment 4, step 2: list EVERY sample field in every dataset.

This is the raw, automatic list behind the scorecard (E4_03), so nothing is hidden or picked by hand.
For each GEO set: every "characteristics" field (key: value), plus the sample source name.
For ArrayExpress and the PRIDE sample table (sdrf): every column. For Metabolomics: the factor field.
For each field: how many samples have a value, how many different values, the 5 commonest values.

Reads   Raw Data\GEO\*\samples.csv, ArrayExpress\*\*.sdrf.txt, Proteomics\*\*.sdrf.tsv,
        Metabolomics\*\factors.json
Writes  Tables\E4_02_field_inventory.csv   (one row per dataset x field)

Run:  %run "F:\FRDA\Experiments\Experiment_4\Python codes\E4_02_field_inventory.py"
Time: under a minute.
"""
import sys
import json
import importlib
from collections import Counter
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import E4_00_settings as S
importlib.reload(S)
import pandas as pd

rows = []


def add_field(acc, source, field, values):
    vals = pd.Series(values).fillna("").astype(str).str.strip()
    present = vals[S.is_present(vals)]
    top = Counter(present).most_common(5)
    rows.append(dict(dataset=acc, source=source, field=field, samples=len(vals),
                     with_value=len(present), distinct_values=present.nunique(),
                     top_values="; ".join("%s (%d)" % (v[:60], n) for v, n in top)))


for acc in sorted(S.DATASETS):
    s = S.read_samples(acc)
    add_field(acc, "GEO", "source name", s.get("source_name_ch1", pd.Series([""] * len(s))))
    for ch in ("ch1", "ch2"):
        k = S.characteristics(s, ch)
        for col in k.columns:
            name = col if ch == "ch1" else col + " (channel 2)"
            add_field(acc, "GEO", name, k[col])

for acc, info in S.OTHER_SETS.items():
    folder = info["folder"]
    for f in list(folder.glob("*.sdrf.txt")) + list(folder.glob("*.sdrf.tsv")):
        t = pd.read_csv(f, sep="\t", dtype=str, keep_default_na=False)
        for col in t.columns:
            if col.lower().startswith(("characteristics", "factor value", "source name")):
                add_field(acc, info["source"], col, t[col])
    fj = folder / "factors.json"
    if fj.exists():
        d = json.load(open(fj, encoding="utf-8"))
        items = list(d.values()) if isinstance(d, dict) else d
        add_field(acc, info["source"], "factors", [x.get("factors", "") for x in items])
        add_field(acc, info["source"], "sample_source", [x.get("sample_source", "") for x in items])

t = pd.DataFrame(rows)
t.to_csv(S.TABLES / "E4_02_field_inventory.csv", index=False)
S.say("Datasets:", t.dataset.nunique(), "| fields listed:", len(t))
S.say("Written:", S.TABLES / "E4_02_field_inventory.csv")
