# Experiment 1 – Python codes (FRDA fingerprints)

Run in Jupyter, env **Nvidia_CUDML**, in this order. Each script does one step and
writes into `Tables`, `Images` (and later `Findings and conclusion`).
`E1_00_settings.py` is not run by hand: every script loads it.

One-time install (only if E1_00 says pydeseq2 is missing or too old):

    pip install "pydeseq2==0.4.12"   (Python 3.9; on Python 3.10+ use "pydeseq2>=0.5")

| Order | Script | Step in concept file | Writes |
|---|---|---|---|
| 0 | E1_00_settings.py | paths, fixed choices, helpers | nothing (prints a folder check) |
| 1 | E1_01_check_inputs.py | 1 load + check | Tables\E1_01_* |
| 2 | E1_02_gene_id_map.py | 2 gene ID maps | Tables\E1_02_* |
| 3 | E1_03_clean_tables.py | 3 clean tables | Tables\E1_03_clean\*, E1_03_clean_summary.csv |
| 4 | E1_04_sample_plots.py | 4 PCA charts | Images\E1_04_*, Tables\E1_04_pca_samples.csv |
| 5 | E1_05_compare_rnaseq.py | 6 RNA-seq fingerprints (PyDESeq2) | Tables\fingerprints\fp01-05, fp07 |
| 6 | E1_06_compare_chips.py | 6 chip fingerprints + blood/mouse checks | Tables\fingerprints\fp06, fp08-10, Tables\E1_06_* |
| 7 | E1_07_fingerprint_checks.py | 7-8 FXN check, charts, summary | Tables\E1_07_*, Images\E1_07_* |
| 8 | E1_08_compare_fingerprints.py | 9 fingerprints vs each other | Tables\E1_08_*, Images\E1_08_* |
| 9 | E1_09_check_sets.py | 10 Groups 4/5 check sets | Tables\check_sets\*, Tables\E1_09_*, Images\E1_09_* |

Inputs are only read: `F:\FRDA\Raw Data` (GEO, Reference, LINCS2020\geneinfo_beta.txt).
Written 5 Dec 2026. Each script's header says exactly what it does.
