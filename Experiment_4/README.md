# Experiment 4 – Python codes (how big is the FRDA data gap?)

Run in Jupyter, env **Nvidia_CUDML**, in this order. Each script does one step and
writes into `Tables` and `Images`. `E4_00_settings.py` is not run by hand: every script loads it.
The concept file (`Experiment concept\Experiment 4 - Concept.docx`) explains each step.

**Part 1** (E4_01–E4_03): score every public FRDA dataset on disk (47 GEO, 1 ArrayExpress, 4 PRIDE, 3 Metabolomics).
**Part 2** (E4_04–E4_06): severity ML on GSE102008 blood: learning curve + rough outside check on GSE11204.

| Order | Script | Part | Writes |
|---|---|---|---|
| 0 | E4_00_settings.py | paths, reading rules for each dataset, the "usable" bar, part 2 choices | nothing |
| 1 | E4_01_check_inputs.py | all inputs present; every GEO folder has a rule | Tables\E4_01_* |
| 2 | E4_02_field_inventory.py | 1: every sample field in every dataset, counted (raw list) | Tables\E4_02_* |
| 3 | E4_03_scorecard.py | 1: the scorecard, one row per dataset | Tables\E4_03_*, Images\E4_03_* |
| 4 | E4_04_blood_data.py | 2: GSE102008 patients + GSE11204 children, gene tables | Tables\E4_04_*, Tables\E4_04_data\ |
| 5 | E4_05_learning_curve.py | 2: learning curve (about 3-5 min) | Tables\E4_05_*, Images\E4_05_* |
| 6 | E4_06_external_check.py | 2: outside check on 28 GSE11204 children | Tables\E4_06_*, Images\E4_06_* |
| 7 | E4_07_summary.py | one-page summary of parts 1 and 2 | Tables\E4_07_summary.txt |

```
%run "F:\FRDA\Experiments\Experiment_4\Python codes\E4_01_check_inputs.py"
%run "F:\FRDA\Experiments\Experiment_4\Python codes\E4_02_field_inventory.py"
%run "F:\FRDA\Experiments\Experiment_4\Python codes\E4_03_scorecard.py"
%run "F:\FRDA\Experiments\Experiment_4\Python codes\E4_04_blood_data.py"
%run "F:\FRDA\Experiments\Experiment_4\Python codes\E4_05_learning_curve.py"
%run "F:\FRDA\Experiments\Experiment_4\Python codes\E4_06_external_check.py"
%run "F:\FRDA\Experiments\Experiment_4\Python codes\E4_07_summary.py"
```

Inputs are only read: `Raw Data` (GEO, ArrayExpress, Proteomics, Metabolomics) and
`Experiment_1\Tables\E1_03_clean\GSE102008_matrix.csv.gz`. Nothing outside Experiment_4 is changed.
Every number in the outputs is counted from the files. The only hand-made part is the reading
rules in E4_00 (which field says FRDA / healthy, where the person ID is), and they are listed there.
Written 6 Dec 2026. Each script's header says exactly what it does.
