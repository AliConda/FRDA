# Experiment 2 – Python codes (rank the LINCS drugs against the FRDA fingerprints)

Run in Jupyter, env **Nvidia_CUDML**, in this order. Each script does one step and
writes into `Tables` and `Images`. `E2_00_settings.py` is not run by hand: every script loads it.

One-time install (only if E2_01 says h5py is missing):

    pip install "h5py==3.14.0"      (3.14.0 is the newest h5py for Python 3.9)

| Order | Script | Step in concept file | Writes |
|---|---|---|---|
| 0 | E2_00_settings.py | paths, THE SWITCH, fixed choices, helpers | nothing |
| 1 | E2_01_check_inputs.py | 1 check inputs, RAM, disk, reading speed | Tables\E2_01_input_check.csv |
| 2 | E2_02_query_genes.py | 2 fingerprints -> LINCS genes, query lists | Tables\E2_02_*, Images\E2_02_query_sizes.png |
| 3 | E2_03_signature_table.py | 3 signature table, cell-line groups, known drugs | Tables\E2_03_* |
| 4 | E2_04_score_signatures.py | 4 score all 720,216 signatures (LONG) | Tables\E2_04_signature_scores.npz / .csv.gz, E2_04_run_log.txt |
| 5 | E2_05_drug_scores.py | 5-7 one score per drug, ranked lists, combined rankings | Tables\E2_05_*, Tables\rankings\* |
| 6 | E2_06_summary_figures.py | 8 checks, known-drug positions, charts, summary | Tables\E2_06_*, Images\E2_06_* |

```
%run "F:\FRDA\Experiments\Experiment_2\Python codes\E2_01_check_inputs.py"
%run "F:\FRDA\Experiments\Experiment_2\Python codes\E2_02_query_genes.py"
%run "F:\FRDA\Experiments\Experiment_2\Python codes\E2_03_signature_table.py"
%run "F:\FRDA\Experiments\Experiment_2\Python codes\E2_04_score_signatures.py"
%run "F:\FRDA\Experiments\Experiment_2\Python codes\E2_05_drug_scores.py"
%run "F:\FRDA\Experiments\Experiment_2\Python codes\E2_06_summary_figures.py"
```

**The switch.** `FINGERPRINT_CHOICE` in `E2_00_settings.py` (default `"all"`: all 10 fingerprints,
labelled by how they did in Experiment 1; `"trusted"`: only the ones that held up). E2_04 always
scores all 10, so after changing it re-run only E2_05 and E2_06.

**E2_04 can be stopped and restarted.** It saves each finished chunk in `Tables\E2_04_parts`.
If Jupyter is interrupted or the PC sleeps, run it again and it carries on. When it finishes it
joins the parts and deletes that folder.

Inputs are only read: `Experiment_1\Tables\fingerprints`, `Experiment_1\Tables\E1_09_holds_up.csv`,
`Raw Data\LINCS2020`, `Raw Data\Reference\FRDA_known_drugs.csv`.
Written 5 Dec 2026. Each script's header says exactly what it does.
