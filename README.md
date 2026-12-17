# Public omics data and machine learning in Friedreich's ataxia

Code for the paper:

> Salimian A, Anjomani-Virmouni S. Is public omics data ready for machine learning in Friedreich's ataxia? A drug-ranking and a severity-prediction case study. (Submitted to PLOS ONE, 2026.)

All data are public. The code downloads them, builds FRDA gene-expression fingerprints, ranks LINCS drugs against them, tests the ranking with known FRDA drugs, scores all 55 public FRDA datasets for machine-learning use, and tests whether blood gene expression predicts disease stage. It also redraws the paper's figures and supporting tables.

## Folder layout

| Folder | What it does | Paper section |
|---|---|---|
| `0_download/` | Downloads all public data (GEO, LINCS 2020, ArrayExpress, PRIDE, Metabolomics Workbench) | Methods: data collection |
| `Experiment_1/` | 10 FRDA fingerprints from 6 core datasets (differential expression, FXN check, agreement, check sets) | Case study 1: fingerprints; S1 Table, S1 Fig |
| `Experiment_2/` | Scores all 720,216 LINCS signatures against every fingerprint and ranks drugs | Case study 1: drug signatures and scores |
| `Experiment_3/` | Known-drug test (AP vs 10,000 random orderings), settings grid, leave-one-out, reversal test on real treatment data | Case study 1: results; Table 2, Figs 3-4, S3 and S5 Tables |
| `Experiment_4/` | Data scorecard of 55 datasets; severity prediction from GSE102008 blood (learning curve); outside check on GSE11204 | Data landscape and case study 2; Tables 1 and 3, Figs 2, 5, 6, S4 Table |
| `references/` | PubMed literature search and the reference checker used to verify every reference in the paper | References |
| `paper_figures_tables/` | Draws Fig1-Fig6 and S1_Fig (PLOS TIFF) and builds S1-S5 Tables (Excel) from the experiment outputs | Figures and supporting information |

Each `Experiment_N` folder has its own README with the details of every script.

## Project folder (set FRDA_ROOT)

All scripts read and write inside one project folder. Set the environment variable `FRDA_ROOT` to that folder before running; if it is not set, the scripts use `F:\FRDA` (the author's machine). The scripts expect, and create, this layout:

```
FRDA_ROOT/
  Raw Data/                 <- written by 0_download (about 40 GB)
    GEO/  LINCS2020/  ArrayExpress/  Proteomics/  Metabolomics/  Reference/
  Experiments/
    Experiment_1/ ... Experiment_4/
      Tables/  Images/      <- outputs of each experiment
  Paper/
    References/  Images/  Tables/
```

In Jupyter on Windows: `import os; os.environ["FRDA_ROOT"] = r"D:\my\FRDA"` before `%run`. The `%run "F:\FRDA\..."` lines in the script headers show how the author ran them; change the path to where you put the code.

## Run order

Run each script from the top, one after another, in this order:

1. `0_download/01_download_geo.py`, `02_download_lincs.py`, `03_download_all_public.py`
2. `Experiment_1/E1_01` to `E1_09` (E1_00 is the settings file, imported by the others)
3. `Experiment_2/E2_01` to `E2_06` (E2_04 is the slow step: about 86 minutes and about 34 GB RAM on the author's laptop; it can resume if stopped)
4. `Experiment_3/E3_01` to `E3_06`
5. `Experiment_4/E4_01` to `E4_07`
6. `paper_figures_tables/make_figs.py` and `build_si.py`

`build_si.py` reads S2 Table from `Paper/Tables/S2_Table_known_drugs.csv` (the hand-checked evidence for each known drug, with reference numbers from the published paper). A copy is in `paper_figures_tables/`; put it in `Paper/Tables` first.

The `references/` scripts are independent. `06_check_references.py` reads `Paper/References/refs_candidates*.csv` (copies are in `references/`; put them in that folder first) and writes what PubMed and Crossref hold for each reference.

## Data sources

- NCBI GEO: https://www.ncbi.nlm.nih.gov/geo/ (47 series; accessions are listed in the download scripts and in S4 Table of the paper)
- LINCS 2020 (CMap): https://clue.io/data/CMap2020, files from https://s3.amazonaws.com/macchiato.clue.io/builds/LINCS2020/
- ArrayExpress E-MTAB-11296: https://www.ebi.ac.uk/biostudies/arrayexpress
- PRIDE PXD006754, PXD044554, PXD045443, PXD070711: https://www.ebi.ac.uk/pride/
- Metabolomics Workbench ST001954, ST002243, ST002244: https://www.metabolomicsworkbench.org/
- NCBI gene_info and gene_orthologs (gene ID mapping): https://ftp.ncbi.nlm.nih.gov/gene/DATA/

Data were downloaded on 4 December 2026. Later versions of these repositories may differ.

## Environment

Python 3.9. Package versions used for the paper are in `requirements.txt`:

```
pip install -r requirements.txt
```

Main versions: NumPy 1.26.4, pandas 2.3.3, SciPy 1.13.1, scikit-learn 1.6.1, PyDESeq2 0.4.12. No R is needed (the limma-style chip test is written in Python, in `Experiment_1/E1_00_settings.py`).

## Notes

- No passwords, keys or personal details are needed. The PubMed scripts send a generic tool name only.
- The figure script uses Arial when it is installed (Windows, macOS) and falls back to Liberation Sans otherwise.
- Random steps use fixed seeds, so reruns give the same numbers.

## Licence

MIT (see `LICENSE`).
