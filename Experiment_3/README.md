# Experiment 3 – Python codes (does the drug ranking work?)

Run in Jupyter, env **Nvidia_CUDML**, in this order. Each script does one step and
writes into `Tables` and `Images`. `E3_00_settings.py` is not run by hand: every script loads it.
The concept file (`Experiment concept\Experiment 3 - Concept.docx`) explains each step.

**Before you start:** Experiment 2's E2_05 and E2_06 must have been re-run after the 5 Dec fix.
E3_01 checks this and stops if not.

One-time install, only for the dataset GSE271798 (mouse hearts + NR/NMN, stored as old .xls files):

    pip install "xlrd==2.0.1"

Without it, E3_04 skips that one dataset and says so; everything else runs.

| Order | Script | Part | Writes |
|---|---|---|---|
| 0 | E3_00_settings.py | paths, known-drug sets, main settings, the AP test | nothing |
| 1 | E3_01_check_inputs.py | inputs present and up to date; known drugs per list | Tables\E3_01_* |
| 2 | E3_02_known_drug_test.py | A: main test, Experiment 2 settings as they are | Tables\E3_02_*, Images\E3_02_* |
| 3 | E3_03_settings_grid.py | A: open questions (score, matched/pooled, min signatures, named, trusted, ties, quality) + leave-one-out | Tables\E3_03_*, Images\E3_03_* |
| 4 | E3_04_validation_signatures.py | B: treatment effects in the Group 3 sets, EPO muscle, rescue mice | Tables\validation_signatures\*, Tables\E3_04_* |
| 5 | E3_05_reversal_test.py | B: did each treatment reverse the FRDA genes? controls, LINCS link | Tables\E3_05_*, Images\E3_05_* |
| 6 | E3_06_summary.py | one-page summary of A and B | Tables\E3_06_summary.txt |

```
%run "F:\FRDA\Experiments\Experiment_3\Python codes\E3_01_check_inputs.py"
%run "F:\FRDA\Experiments\Experiment_3\Python codes\E3_02_known_drug_test.py"
%run "F:\FRDA\Experiments\Experiment_3\Python codes\E3_03_settings_grid.py"
%run "F:\FRDA\Experiments\Experiment_3\Python codes\E3_04_validation_signatures.py"
%run "F:\FRDA\Experiments\Experiment_3\Python codes\E3_05_reversal_test.py"
%run "F:\FRDA\Experiments\Experiment_3\Python codes\E3_06_summary.py"
```

Inputs are only read: `Experiment_1\Tables`, `Experiment_1\Python codes\E1_00_settings.py` (helpers),
`Experiment_2\Tables`, `Raw Data\GEO` (the Group 3 sets). Nothing in Experiments 1 or 2 is changed.
Written 5 Dec 2026. Each script's header says exactly what it does.
