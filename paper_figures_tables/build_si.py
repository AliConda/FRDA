"""
Builds the supporting tables S1_Table.xlsx to S5_Table.xlsx into Paper/Tables from the experiment output tables. S2 is read from Paper/Tables/S2_Table_known_drugs.csv (hand-checked evidence per drug).
Run in Jupyter:  %run "<your FRDA folder>/Paper/Codes/paper_figures_tables/build_si.py"
Needs the experiment output tables (Experiments/Experiment_1..4/Tables). Set FRDA_ROOT to your project folder (default F:\\FRDA).
Python 3.9; packages in requirements.txt.
"""
import os, tempfile
from pathlib import Path
ROOT = Path(os.environ.get("FRDA_ROOT", r"F:\FRDA"))
import pandas as pd, numpy as np
from openpyxl import Workbook
from openpyxl.styles import Font, Alignment
from openpyxl.utils import get_column_letter
U=str(ROOT/'Experiments')+os.sep
OUT=str(ROOT/'Paper'/'Tables')+os.sep
def write(fn, sheets):
    wb=Workbook(); wb.remove(wb.active)
    for name,title,df,notes in sheets:
        ws=wb.create_sheet(name)
        ws['A1']=title; ws['A1'].font=Font(bold=True,name='Arial',size=11)
        r=3
        for j,c in enumerate(df.columns,1):
            x=ws.cell(r,j,str(c)); x.font=Font(bold=True,name='Arial',size=10)
        for i,row in enumerate(df.itertuples(index=False),r+1):
            for j,v in enumerate(row,1):
                if isinstance(v,float) and np.isnan(v): v=None
                elif isinstance(v,(np.integer,)): v=int(v)
                elif isinstance(v,(np.floating,)): v=float(v)
                ws.cell(i,j,v).font=Font(name='Arial',size=10)
        last=r+len(df)+2
        for k,n in enumerate(notes): ws.cell(last+k,1,n).font=Font(name='Arial',size=9,italic=True)
        for j,c in enumerate(df.columns,1):
            w=max([len(str(c))]+[len(str(v)) for v in df.iloc[:,j-1].head(200)])
            ws.column_dimensions[get_column_letter(j)].width=min(60,max(10,w+2))
        ws.freeze_panes=ws.cell(r+1,1)
    wb.save(OUT+fn)

# S1
fs=pd.read_csv(U+'Experiment_1/Tables/E1_07_fingerprint_summary.csv')
fx=pd.read_csv(U+'Experiment_1/Tables/E1_07_FXN_check.csv')[['fingerprint','FXN_log2FC','FXN_padj']]
grp={'fp01_heart':('9 FRDA vs 9 gene-corrected (3 patients)','patient (paired)'),
'fp02_sensory':('9 FRDA vs 9 gene-corrected (2 patients)','patient (paired)'),
'fp03_neuralcrest':('9 FRDA vs 8 gene-corrected (2 patients)','patient (paired)'),
'fp04_motor':('4 FRDA vs 4 gene-corrected (1 patient)','none (1 patient)'),
'fp05_skin':('18 FRDA vs 17 healthy','age'),
'fp06_blood':('382 FRDA vs 93 healthy (first visits, RIN > 1)','sex, age, site, RIN'),
'fp07_muscle':('7 FRDA vs 6 healthy','none'),
'fp08_mouse_heart':('16 knockdown + doxycycline vs 16 knockdown, no doxycycline','week'),
'fp09_mouse_cereb':('16 vs 16, as heart','week'),
'fp10_mouse_drg':('16 vs 16, as heart','week')}
fs.insert(3,'groups_compared',fs.fingerprint.map(lambda k:grp[k][0]))
fs.insert(4,'covariates',fs.fingerprint.map(lambda k:grp[k][1]))
fs=fs.merge(fx,on='fingerprint',how='left')
fs['FXN_log2FC']=fs.FXN_log2FC.round(3)
fs['FXN_padj']=fs.FXN_padj.map(lambda v: None if pd.isna(v) else float(f'{v:.3g}'))
ag=pd.read_csv(U+'Experiment_1/Tables/E1_09_agreement.csv')
ag=ag[ag.matching].drop(columns='matching')
ag['dataset']=ag.check_set.str.split('_').str[0]
ag=ag[['dataset','check_set','core_fingerprint','shared_genes','spearman','p_shuffle']]
write('S1_Table.xlsx',[
 ('Fingerprints','S1 Table (part A). The 10 FRDA fingerprints from the 6 core datasets.',fs,
  ['changed_padj<0.05: genes with Benjamini-Hochberg adjusted p < 0.05. FXN_log2FC: log2 fold change of FXN, FRDA vs comparison group (empty = FXN not measured).',
   'genes_in_LINCS: genes that are also among the 12,328 LINCS genes (978 landmark).']),
 ('Check comparisons','S1 Table (part B). The 8 check comparisons from 7 independent datasets, against the matching fingerprints.',ag,
  ['spearman: Spearman correlation of gene scores over shared genes. p_shuffle: share of 1,000 gene-label shuffles with a correlation at least as high.'])])

# S2
c=pd.read_csv(U+'Experiment_3/Tables/E3_04_comparisons.csv')
rv=pd.read_csv(U+'Experiment_3/Tables/E3_05_reversal_main.csv')
c['FXN_log2FC']=c.FXN_log2FC.round(3); c['FXN_padj']=c.FXN_padj.map(lambda v: None if pd.isna(v) else float(f'{v:.3g}'))
c=c.drop(columns=['name'])
write('S3_Table.xlsx',[('Treatment datasets','S3 Table. Treatment datasets used in the reversal test.',c,
  ['kind: treatment; positive control (frataxin switched back on in mice); negative control (inactive compound SGC2043); own FRDA vs healthy (the dataset\'s own disease comparison); and checks (drug in healthy mice; rescued vs never-knocked-down mice). n_treated / n_control: samples per group. matched_fingerprints: FRDA fingerprint(s) the treatment effect was compared with.',
   'genes_changed_padj05: genes changed by the treatment (Benjamini-Hochberg adjusted p < 0.05). FXN_log2FC: change in FXN with treatment.']),
 ('Reversal results','S3 Table (results). Spearman correlation between each treatment effect and the matching FRDA fingerprint (below 0 = reversal).',rv,["genes: genes used (the fingerprint's changed genes, up to 150 up and 150 down, that were also measured in the treatment data). reversed: share of these genes moved the opposite way. p: from 1,000 shuffles of the treatment's gene scores (too optimistic, see Methods)."])])

# S3
s3=pd.read_csv(OUT+'S2_Table_known_drugs.csv')
write('S2_Table.xlsx',[('Known drugs','S2 Table. The 15 known FRDA drugs in LINCS.',s3,
  ['set: main = 10 drugs labelled positive; broad = main plus 4 labelled uncertain; negative = idebenone. ref_numbers: reference numbers in the main text reference list.'])])

# S4
sc=pd.read_csv(U+'Experiment_4/Tables/E4_03_scorecard.csv')
write('S4_Table.xlsx',[('Scorecard','S4 Table. Scorecard of all 55 public FRDA datasets (downloaded 4 December 2026).',sc,
  ['severity_ML: usable for severity prediction (bar: 100 or more FRDA people with a severity score, tissue taken from patients). diagnosis_ML: usable for diagnosis (bar: 20 or more FRDA and 20 or more healthy people).',
   '"not stated" = the deposit does not give this. pubmed_id: as listed in the GEO record.'])])

# S5
mt=pd.read_csv(U+'Experiment_3/Tables/E3_02_main_test.csv')
write('S5_Table.xlsx',[('All 31 lists','S5 Table. Known-drug test for all 31 LINCS lists.',mt,
  ['positives: main = 10 known drugs; broad = 14. AP: average precision of known drugs; baseline: mean AP of 10,000 random orderings; lift = AP / baseline; p: share of random orderings with AP at least as high.',
   'AP_needed_for_p05: AP a list would need for p < 0.05. p_adjusted_BH: Benjamini-Hochberg over the 31 lists, within each positive set.'])])
print(len(fs),len(ag),len(c),len(rv),len(s3),len(sc),len(mt), mt.list.nunique())
