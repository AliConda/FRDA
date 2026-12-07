r"""
E1_06_compare_chips.py  -  Experiment 1, step 6 (chip part): FRDA vs control, gene by gene.

Method: limma-style test (a straight-line model per gene, with variances made more
stable by borrowing strength across all genes: the "moderated t"). Written out in
E1_00_settings.limma_like, so no extra package is needed.

Fingerprints made here
  fp06_blood        382 patients vs 93 controls (first visits, RIN 1 removed)
                    model: condition + sex + age + site + RIN
  fp08/09/10 mouse  per tissue: knockdown + Dox (16) vs knockdown no Dox (16), weeks 3/12/16/20
                    model: condition + week.  Lowest 25% of genes by average level dropped.

Extra checks (concept file, section 5)
  Blood:  (a) carriers: where do they sit between controls and patients?
          (b) CHOP-only: same comparison using only the site that has controls.
  Mouse:  (c) week 0: knockdown + Dox vs no Dox at week 0 (4 vs 4 per tissue).
          (d) Dox flag: genes that differ between normal mice + Dox and knockdown no Dox
              (weeks 3-20). Flagged in the fingerprint (column dox_flag), NOT removed.

Reads   Tables\E1_03_clean\GSE102008_matrix.csv.gz, GSE98790_matrix.csv.gz, sample sheets
Writes  Tables\fingerprints\fp06_blood.csv, fp08_mouse_heart.csv, fp09_mouse_cereb.csv, fp10_mouse_drg.csv
        Tables\E1_06_blood_carrier_check.csv, Tables\E1_06_blood_CHOP_only.csv
        Tables\E1_06_mouse_week0_check.csv
        Tables\E1_06_run_log.txt

Run:  %run "F:\FRDA\Experiments\Experiment_1\Python codes\E1_06_compare_chips.py"
Time: about 1-2 minutes.
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from E1_00_settings import *  # noqa
from scipy.stats import spearmanr

banner("E1_06  Chip fingerprints (limma-style)  " + stamp())
LOG = TABLES / "E1_06_run_log.txt"
LOG.write_text(f"E1_06 run {stamp()}\n", encoding="utf-8")
SYM = human_symbols()


def summary_line(fpt):
    n_ch = int((fpt.padj < ALPHA).sum())
    up = int(((fpt.padj < ALPHA) & (fpt.log2FoldChange > 0)).sum())
    fxn = fpt[fpt.gene_id == FXN_ID]
    fx = (f"FXN log2FC {fxn.log2FoldChange.iloc[0]:+.2f}, padj {fxn.padj.iloc[0]:.2g}"
          if len(fxn) else "FXN not on the chip / filtered")
    return f"  genes tested {len(fpt):,}; changed (padj<{ALPHA}) {n_ch:,} (up {up:,}, down {n_ch-up:,}); {fx}"


# =========================================================================== blood
Y = pd.read_csv(CLEAN / "GSE102008_matrix.csv.gz", index_col=0)
S = pd.read_csv(TABLES / "E1_01_samples_GSE102008.csv")
S = S[S["use"]].set_index("sample")
covars = ["sex", "age", "site", "rin"]

main = S[S.condition.isin(["FRDA", "control"])]
D = make_design(main, covars)
res = limma_like(Y[main.index], D, "condition")
fp_blood = fingerprint_table(res, SYM)
fp_blood.to_csv(FP_DIR / "fp06_blood.csv", index=False)
log(f"\nfp06_blood: {FINGERPRINTS['fp06_blood'][2]}", LOG)
log(f"  samples FRDA/control = {(main.condition=='FRDA').sum()}/{(main.condition=='control').sum()}; "
    f"model condition + {' + '.join(covars)}; prior df {res.attrs['prior_df']:.1f}", LOG)
log(summary_line(fp_blood), LOG)

# (a) carriers: one model with 3 groups (control = baseline)
allg = S.copy()
Dc = pd.DataFrame(index=allg.index)
Dc["Intercept"] = 1.0
Dc["patient"] = (allg.condition == "FRDA").astype(float)
Dc["carrier"] = (allg.condition == "carrier").astype(float)
Dcov = make_design(allg.assign(condition="control"), covars).drop(columns=["Intercept", "condition"])
Dc = pd.concat([Dc, Dcov], axis=1)
rp = limma_like(Y[allg.index], Dc, "patient")
rc = limma_like(Y[allg.index], Dc, "carrier")
car = pd.DataFrame({"gene_id": rp.index, "symbol": SYM.reindex(rp.index).values,
                    "patient_vs_control": rp.log2FoldChange.values, "patient_padj": rp.padj.values,
                    "carrier_vs_control": rc.log2FoldChange.values, "carrier_padj": rc.padj.values})
car["carrier_share"] = car.carrier_vs_control / car.patient_vs_control
car.to_csv(TABLES / "E1_06_blood_carrier_check.csv", index=False)
top = car[car.patient_padj < ALPHA]
log(f"\n  (a) carriers ({(allg.condition=='carrier').sum()}): on the {len(top):,} genes changed in patients, "
    f"median carrier change = {np.nanmedian(top.carrier_share):.2f} x the patient change "
    f"(0 = like controls, 1 = like patients); carrier genes changed (padj<{ALPHA}) {int((car.carrier_padj<ALPHA).sum()):,}", LOG)

# (b) CHOP only
chop = main[main.site == "CHOP"]
r2 = limma_like(Y[chop.index], make_design(chop, ["sex", "age", "rin"]), "condition")
fp_chop = fingerprint_table(r2, SYM)
fp_chop.to_csv(TABLES / "E1_06_blood_CHOP_only.csv", index=False)
both = fp_blood.merge(fp_chop, on="gene_id", suffixes=("", "_chop"))
rho = spearmanr(both.score, both.score_chop)[0]
log(f"  (b) CHOP only: FRDA/control = {(chop.condition=='FRDA').sum()}/{(chop.condition=='control').sum()}; "
    f"agreement with main blood fingerprint (Spearman of scores) = {rho:.3f}", LOG)

# =========================================================================== mouse
Y = pd.read_csv(CLEAN / "GSE98790_matrix.csv.gz", index_col=0)
S = pd.read_csv(TABLES / "E1_01_samples_GSE98790.csv").set_index("sample")
wk_rows = []
for fp, tissue in MOUSE_TISSUES.items():
    T = S[(S.tissue == tissue) & ~S.rescue]
    fpS = T[T.group.isin(["TG_Dox", "TG_ND"]) & T.week.isin(MOUSE_WEEKS_FP)].copy()
    fpS["condition"] = np.where(fpS.group == "TG_Dox", "FRDA", "control")
    fpS["week"] = "w" + fpS.week.astype(str)
    Yt = Y[fpS.index]
    keep = Yt.mean(axis=1) > Yt.mean(axis=1).quantile(MOUSE_LOW_FRACTION)
    Yt = Yt[keep]
    res = limma_like(Yt, make_design(fpS, ["week"]), "condition")
    fpt = fingerprint_table(res, SYM)

    # (d) Dox flag: normal + Dox vs knockdown no Dox (same weeks)
    dx = T[T.group.isin(["WT_Dox", "TG_ND"]) & T.week.isin(MOUSE_WEEKS_FP)].copy()
    dx["condition"] = np.where(dx.group == "WT_Dox", "FRDA", "control")   # "FRDA" here = WT+Dox (label only)
    dx["week"] = "w" + dx.week.astype(str)
    rdx = limma_like(Y.loc[Yt.index, dx.index], make_design(dx, ["week"]), "condition")
    flagged = set(rdx.index[rdx.padj < ALPHA])
    fpt["dox_flag"] = fpt.gene_id.isin(flagged)
    fpt.to_csv(FP_DIR / f"{fp}.csv", index=False)
    log(f"\n{fp}: {FINGERPRINTS[fp][2]}", LOG)
    log(f"  samples knockdown+Dox/no Dox = {(fpS.condition=='FRDA').sum()}/{(fpS.condition=='control').sum()} "
        f"(weeks {MOUSE_WEEKS_FP}); model condition + week; genes kept {keep.sum():,} of {len(keep):,}", LOG)
    log(summary_line(fpt), LOG)
    log(f"  (d) Dox flag: {len(flagged):,} genes differ between normal+Dox ({(dx.condition=='FRDA').sum()}) "
        f"and knockdown no Dox ({(dx.condition=='control').sum()}); "
        f"{int(fpt[fpt.padj<ALPHA].dox_flag.sum()):,} of them are also 'changed' in the fingerprint", LOG)

    # (c) week 0
    w0 = T[T.group.isin(["TG_Dox", "TG_ND"]) & (T.week == 0)].copy()
    w0["condition"] = np.where(w0.group == "TG_Dox", "FRDA", "control")
    r0 = limma_like(Y.loc[Yt.index, w0.index], make_design(w0, []), "condition")
    m0 = fpt.set_index("gene_id").join(r0[["score", "padj", "log2FoldChange"]], rsuffix="_w0")
    rho0 = spearmanr(m0.score, m0.score_w0)[0]
    fx0 = r0.loc[FXN_ID, "log2FoldChange"] if FXN_ID in r0.index else np.nan
    fxm = fpt.loc[fpt.gene_id == FXN_ID, "log2FoldChange"]
    wk_rows.append({"fingerprint": fp, "week0_FRDA_vs_control": f"{(w0.condition=='FRDA').sum()}/{(w0.condition=='control').sum()}",
                    "week0_genes_changed": int((r0.padj < ALPHA).sum()),
                    "fingerprint_genes_changed": int((fpt.padj < ALPHA).sum()),
                    "spearman_week0_vs_fingerprint": round(rho0, 3),
                    "Fxn_log2FC_week0": round(fx0, 3),
                    "Fxn_log2FC_weeks3to20": round(fxm.iloc[0], 3) if len(fxm) else np.nan})
    log(f"  (c) week 0: genes changed {wk_rows[-1]['week0_genes_changed']:,}; Fxn log2FC at week 0 {fx0:+.2f}; "
        f"agreement with fingerprint (Spearman) {rho0:.3f}", LOG)

pd.DataFrame(wk_rows).to_csv(TABLES / "E1_06_mouse_week0_check.csv", index=False)
banner("E1_06 finished")
print(f"Log: {LOG}\nNext: E1_07_fingerprint_checks.py")
