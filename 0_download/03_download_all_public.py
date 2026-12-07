"""
03_download_all_public.py  -  "full data capture": every other useful public FRDA dataset.

Run in Jupyter:   %run "F:/FRDA/Codes/03_download_all_public.py"

Downloads into F:/FRDA/Raw Data/ :
  GEO/<GSE>/        group 3 drug-on-FRDA sets, group 4 other human sets, group 5 mouse/worm/yeast sets
                    (same layout as group 1: matrix, soft, suppl, ncbi_counts, samples.csv, README)
  ArrayExpress/     E-MTAB-11296 (iPSC cardiomyocytes, FXN siRNA): processed files only
  Proteomics/       PRIDE projects: processed result tables only (raw instrument files skipped)
  Metabolomics/     Metabolomics Workbench studies: data tables + sample factors
  Reference/        gene annotation, mouse-human orthologues, Drug Repurposing Hub, FRDA trials,
                    and a starter table of drugs known to help (or fail) in FRDA

Uses the GEO code from 01_download_geo.py (ftp listings + direct file links).
Safe to stop and re-run: finished files are skipped, half-finished ones resume.
Any single file over MAX_GB is skipped and listed in that dataset's README and in SKIPPED.md.
Each section can fail on its own without stopping the rest; failures are listed at the end.
"""
import sys, json, csv, time, ftplib, importlib.util, urllib.request, urllib.error, urllib.parse
from pathlib import Path
from datetime import date

MAX_GB = 2.0
DO = {"geo": True, "arrayexpress": True, "pride": True, "metabolomics": True, "reference": True}

HERE = Path(__file__).resolve().parent
import os
RAW = Path(os.environ.get("FRDA_ROOT", r"F:\FRDA")) / "Raw Data"   # set FRDA_ROOT to your project folder

# ---- reuse the working GEO code from script 01 ----
spec = importlib.util.spec_from_file_location("geo01", HERE / "01_download_geo.py")
geo = importlib.util.module_from_spec(spec); spec.loader.exec_module(geo)
geo.MAX_GB = MAX_GB
geo.ROOT = RAW / "GEO"
human, open_url = geo.human, geo.open_url

# (group, species, description)  - from the data audit, 3 Dec 2026
GEO_SETS = {
    # group 3: drug-on-FRDA (validation)
    "GSE65399":  (3, "human", "HDAC inhibitor RG2833: patient iPSC neurons + phase I trial blood before/after drug, Illumina array (75)"),
    "GSE145115": (3, "human", "Patient cells + SUV4-20 inhibitor A-196 vs vehicle, RNA-seq (24)"),
    "GSE42960":  (3, "human", "Patient lymphocytes + nicotinamide, treated vs untreated (4)"),
    "GSE99400":  (3, "human", "FRDA lymphoblasts GM15850/1 + Syn-TEF1 compound vs vehicle, RNA-seq (40)"),
    "GSE10745":  (3, "mouse", "KIKO mice + HDAC inhibitor vs vehicle, array (48)"),
    "GSE271798": (3, "mouse", "shFxn knockdown mouse heart +/- NAD+ precursors (50)"),
    "GSE5040":   (3, "human", "Lymphoblasts + polyamides vs vehicle, array (24)"),
    "GSE205526": (3, "human", "Patient cells + FXN-targeting antisense oligos (ASO) vs control, RNA-seq (21)"),
    "GSE239980": (3, "mouse", "KIKO mouse adipose +/- butyrate (8)"),
    # group 4: other human FRDA expression
    "GSE305479": (4, "human", "Whole blood bulk + PBMC/blood single-cell RNA-seq, FRDA vs control (149), Nov 2026"),
    "GSE11204":  (4, "human", "Peripheral blood, patients vs controls, array GPL887 (103)"),
    "GSE30933":  (4, "human", "Cultured lymphocytes: patients, carriers, controls, array GPL6255 (108)"),
    "GSE349562": (4, "human", "iPSC autonomic neurons, 3 patients + isogenic controls, RNA-seq (18)"),
    "GSE312218": (4, "human", "iPSC cardiomyocytes immature vs matured, FRDA vs control, RNA-seq (24)"),
    "GSE244886": (4, "human", "iPSC neurons, patient lines +/- CRISPR GAA edit, RNA-seq (28)"),
    "GSE148212": (4, "human", "iPSC DRG organoids, FRDA vs edited, RNA-seq (2)"),
    "GSE133755": (4, "human", "iPSC DRG organoids, FRDA vs edited, scRNA-seq (3)"),
    "GSE22651":  (4, "human", "iPSCs and fibroblasts, FRDA vs control, array (65)"),
    "GSE200907": (4, "human", "Patient samples, SIRT6 variant study, RNA-seq (20)"),
    "GSE108200": (4, "human", "iPSC cardiomyocytes, FRDA vs control, array (2)"),
    "GSE171692": (4, "human", "Lung endothelial cells, FXN siRNA vs control, RNA-seq (6)"),
    "GSE242192": (4, "human", "K562 FXN-knockout genome-wide CRISPR screen (METTL17 paper) (4)"),
    "GSE105052": (4, "human", "Plasma/blood microRNA, patients vs controls, small RNA-seq (42)"),
    "GSE243874": (4, "human", "Blood microRNA, patients vs controls, small RNA-seq (16)"),
    # group 5: mouse, worm, yeast models
    "GSE226581": (5, "mouse", "Hearts of KIKO-700, YG8-800, FXN-G127V mice at 180 days vs WT (26)"),
    "GSE15849":  (5, "mouse", "KIKO and conditional KO mice, several tissues (SuperSeries of GSE15848 + GSE15843) (34)"),
    "GSE15848":  (5, "mouse", "Part of GSE15849: KIKO / conditional KO mouse tissues"),
    "GSE15843":  (5, "mouse", "Part of GSE15849: KIKO / conditional KO mouse tissues"),
    "GSE31208":  (5, "mouse", "MCK heart knockout, 4 and 10 weeks, KO vs WT (8)"),
    "GSE326123": (5, "mouse", "YG8JR mouse cerebellum, gene-edited stem cell transplant (15), 2026"),
    "GSE288474": (5, "mouse", "FRDA mice heart/brain, macrophage replacement vs sham (part 1 of 3), 2026"),
    "GSE288475": (5, "mouse", "FRDA mice heart/brain, macrophage replacement vs sham (part 2 of 3), 2026"),
    "GSE288476": (5, "mouse", "FRDA mice heart/brain, macrophage replacement vs sham (part 3 of 3), 2026"),
    "GSE261653": (5, "mouse", "FRDA mouse cerebellum microglia, bulk + scRNA (part 1 of 3)"),
    "GSE261654": (5, "mouse", "FRDA mouse cerebellum microglia, bulk + scRNA (part 2 of 3)"),
    "GSE261655": (5, "mouse", "FRDA mouse cerebellum microglia, bulk + scRNA (part 3 of 3)"),
    "GSE232826": (5, "mouse", "Microglia from FRDA mice vs WT (8)"),
    "GSE255810": (5, "mouse", "FXN-G127V mouse fibroblasts, mutant vs WT (6)"),
    "GSE225776": (5, "worm",  "C. elegans frh-1 (frataxin) RNAi, days 4, 7, 14 (30)"),
    "GSE44871":  (5, "yeast", "Yeast YFH1 (frataxin) depletion vs WT (6)"),
    "GSE176575": (5, "yeast", "Yeast YFH1 (frataxin) depletion vs WT (16)"),
}
GROUP1 = {  # already downloaded by 01_download_geo.py (listed in the master README)
    "GSE305638": "iPSC cardiomyocytes, isogenic", "GSE319887": "iPSC sensory/motor neurons, NCC, isogenic",
    "GSE104288": "Patient fibroblasts", "GSE102008": "Whole blood, 733 samples",
    "GSE226646": "Skeletal muscle (+ EPO-treated arm)", "GSE98790": "FRDAkd mouse knockdown + rescue",
}
GROUP_NAMES = {1: "core (experiment 1)", 3: "drug-on-FRDA (validation)", 4: "other human FRDA", 5: "mouse / worm / yeast models"}

PRIDE = {
    "PXD070711": "Proteomics of patient iPSC sensory neurons and cardiomyocytes, +/- Miro1 drug MR3 (2026)",
    "PXD044554": "Skeletal muscle proteomics, FRDA vs control (2023), matches muscle RNA-seq GSE226646",
    "PXD045443": "METTL17 / FXN knockout cell proteomics",
    "PXD006754": "Mouse heart (FRDA cardiomyopathy) +/- NMN (NAD+ precursor)",
}
METAB = {
    "ST002244": "Human FRDA metabolomics/lipidomics, U Penn (224 samples). Licence CC BY-NC-ND",
    "ST002243": "Human FRDA metabolomics/lipidomics, U Penn (224 samples). Licence CC BY-NC-ND",
    "ST001954": "Yeast frataxin model metabolomics",
}

FAILED, SKIPPED = [], []


def fetch(url, dest, skipped=None):
    """Resumable download of one file (uses 01's code). Returns True if on disk."""
    sk = [] if skipped is None else skipped
    try:
        ok = geo.download(url, dest, sk)
    except Exception as e:
        print(f"    FAIL   {dest.name}: {e}")
        ok = False
    for n, s in sk:
        SKIPPED.append((str(dest.parent.relative_to(RAW)), n, s))
    return ok


def get_text(url):
    return open_url(url).read().decode("utf-8", "ignore")


# ------------------------------------------------------------------ GEO
def do_geo():
    todo = list(GEO_SETS)
    for k, gse in enumerate(todo, 1):
        grp, species, desc = GEO_SETS[gse]
        folder = geo.ROOT / gse
        print(f"\n[GEO {k}/{len(todo)}] {gse} (group {grp})  -  {desc}")
        skipped = []
        try:
            for sub in ["matrix", "soft", "suppl"]:
                url = f"{geo.series_dir(gse)}/{sub}"
                names = geo.list_dir(url)
                if sub == "soft":
                    names = [n for n in names if n.endswith("_family.soft.gz")]
                print(f"  {sub}/: {len(names)} file(s)")
                for n in names:
                    geo.download(f"{url}/{n}", folder / sub / n, skipped)
            has_ncbi = False
            if species in ("human", "mouse"):
                print("  ncbi_counts/:")
                has_ncbi = geo.ncbi_counts(gse, species, folder, skipped)
            n = geo.samples_table(folder)
            print(f"  samples.csv: {n} samples")
            geo.write_readme(gse, species, f"Group {grp} ({GROUP_NAMES[grp]}). {desc}", folder, skipped, n, has_ncbi)
            rp = folder / "README.md"
            rp.write_text(rp.read_text(encoding="utf-8").replace("by scripts/01_download_geo.py", "by Codes/03_download_all_public.py")
                          .replace("by Codes/01_download_geo.py", "by Codes/03_download_all_public.py"), encoding="utf-8")
            SKIPPED.extend((f"GEO/{gse}", a, b) for a, b in skipped)
        except Exception as e:
            print(f"  FAILED {gse}: {e}")
            FAILED.append(f"GEO {gse}: {e}")

    # master README for all GEO sets
    rows = []
    for gse, what in GROUP1.items():
        rows.append((1, gse, "human" if gse != "GSE98790" else "mouse", what))
    for gse, (grp, sp, desc) in GEO_SETS.items():
        rows.append((grp, gse, sp, desc))
    lines = ["# GEO datasets", "", "One folder per dataset, each with its own README.md (what's in it, which file to use).",
             "Group 1 made by `Codes/01_download_geo.py`; groups 3-5 by `Codes/03_download_all_public.py`.", "",
             "| Group | Dataset | Species | Samples in samples.csv | What |", "|---|---|---|---|---|"]
    for grp, gse, sp, what in sorted(rows):
        f = geo.ROOT / gse / "samples.csv"
        n = sum(1 for _ in open(f, encoding="utf-8")) - 1 if f.exists() else "-"
        lines.append(f"| {grp} {GROUP_NAMES[grp]} | {gse} | {sp} | {n} | {what} |")
    (geo.ROOT / "README.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


# ------------------------------------------------------------------ ArrayExpress
def do_arrayexpress():
    acc = "E-MTAB-11296"
    out = RAW / "ArrayExpress" / acc
    print(f"\n[ArrayExpress] {acc}  -  iPSC cardiomyocytes, FXN siRNA vs control siRNA")
    try:
        info = json.loads(get_text(f"https://www.ebi.ac.uk/biostudies/api/v1/studies/{acc}/info"))
        ftp_link = info.get("ftpLink") or info.get("ftpHttp_link") or ""
        path = urllib.parse.urlparse(ftp_link).path.rstrip("/") + "/Files"
        f = ftplib.FTP("ftp.ebi.ac.uk", timeout=60); f.login()
        names = [n.split("/")[-1] for n in f.nlst(path)]; f.quit()
        names = [n for n in names if not n.endswith((".fastq.gz", ".fq.gz", ".bam", ".cram"))]
        print(f"  {len(names)} file(s)")
        for n in names:
            fetch(f"https://ftp.ebi.ac.uk{path}/{n}", out / n)
        (out / "README.md").write_text(
            f"# {acc}\n\niPSC cardiomyocytes from 4 lines, FXN siRNA knockdown vs control siRNA (RNA-seq).\n"
            f"Acute knockdown, not patient cells.\n\n- Page: https://www.ebi.ac.uk/biostudies/arrayexpress/studies/{acc}\n"
            f"- Downloaded {date.today()}: processed and sample files only (FASTQ skipped).\n"
            "- `*.sdrf.txt` = sample table, `*.idf.txt` = study description.\n", encoding="utf-8")
    except Exception as e:
        print(f"  FAILED: {e}")
        FAILED.append(f"ArrayExpress {acc}: {e}")


# ------------------------------------------------------------------ PRIDE
RAW_EXT = (".raw", ".wiff", ".wiff.scan", ".d.zip", ".mzml", ".mzml.gz", ".mgf", ".mzxml", ".dia", ".tdf")


def pride_files(acc):
    for url in (f"https://www.ebi.ac.uk/pride/ws/archive/v3/projects/{acc}/files/all",
                f"https://www.ebi.ac.uk/pride/ws/archive/v2/projects/{acc}/files?pageSize=1000"):
        try:
            data = json.loads(get_text(url))
        except Exception:
            continue
        if isinstance(data, dict):
            data = data.get("_embedded", {}).get("files", data.get("files", []))
        if data:
            return data
    raise RuntimeError("PRIDE file list not available")


def do_pride():
    for acc, desc in PRIDE.items():
        out = RAW / "Proteomics" / acc
        print(f"\n[PRIDE] {acc}  -  {desc}")
        try:
            files = pride_files(acc)
            got, skipped_raw = [], []
            for fobj in files:
                name = fobj.get("fileName", "")
                cat = (fobj.get("fileCategory") or {}).get("value", "")
                size = fobj.get("fileSizeBytes") or 0
                locs = {l.get("name", ""): l.get("value", "") for l in fobj.get("publicFileLocations", [])}
                ftp_url = locs.get("FTP Protocol", "")
                if cat in ("RAW", "PEAK") or name.lower().endswith(RAW_EXT):
                    skipped_raw.append((name, size)); continue
                if not ftp_url:
                    continue
                https = ftp_url.replace("ftp://", "https://", 1)
                if fetch(https, out / name):
                    got.append(name)
            lines = [f"# {acc}", "", desc, "", f"- Page: https://www.ebi.ac.uk/pride/archive/projects/{acc}",
                     f"- Downloaded {date.today()}: processed/result files only.", "", "## Files downloaded"]
            lines += [f"- `{n}`" for n in got] or ["- none"]
            lines += ["", f"## Raw instrument files not downloaded ({len(skipped_raw)}, {human(sum(s for _, s in skipped_raw))})",
                      "Not needed unless we re-process the mass-spec data ourselves."]
            out.mkdir(parents=True, exist_ok=True)
            (out / "README.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
            print(f"  {len(got)} file(s) downloaded, {len(skipped_raw)} raw file(s) skipped")
        except Exception as e:
            print(f"  FAILED: {e}")
            FAILED.append(f"PRIDE {acc}: {e}")


# ------------------------------------------------------------------ Metabolomics Workbench
def do_metab():
    base = "https://www.metabolomicsworkbench.org/rest/study"
    for st, desc in METAB.items():
        out = RAW / "Metabolomics" / st
        out.mkdir(parents=True, exist_ok=True)
        print(f"\n[Metabolomics Workbench] {st}  -  {desc}")
        try:
            for what, url in [("summary.json", f"{base}/study_id/{st}/summary"),
                              ("factors.json", f"{base}/study_id/{st}/factors"),
                              ("analyses.json", f"{base}/study_id/{st}/analysis")]:
                if not (out / what).exists():
                    (out / what).write_text(get_text(url), encoding="utf-8")
                print(f"    got    {what}")
            an = json.loads((out / "analyses.json").read_text(encoding="utf-8"))
            if isinstance(an, dict) and "analysis_id" in an:
                an = {"1": an}
            ids = [v["analysis_id"] for v in an.values()]
            for a in ids:
                fetch(f"{base}/analysis_id/{a}/datatable", out / f"{a}_datatable.tsv")
                fetch(f"{base}/analysis_id/{a}/mwtab/txt", out / f"{a}_mwtab.txt")
            (out / "README.md").write_text(
                f"# {st}\n\n{desc}\n\n- Page: https://www.metabolomicsworkbench.org/data/DRCCMetadata.php?Mode=Study&StudyID={st}\n"
                f"- Downloaded {date.today()}.\n- `factors.json` = sample groups. `analyses.json` = the analyses ({', '.join(ids)}).\n"
                "- `<AN>_datatable.tsv` = samples x metabolites values; `<AN>_mwtab.txt` = full study file for that analysis.\n",
                encoding="utf-8")
        except Exception as e:
            print(f"  FAILED: {e}")
            FAILED.append(f"Metabolomics {st}: {e}")


# ------------------------------------------------------------------ Reference tables
KNOWN_DRUGS = [
    # drug, LINCS name(s) to look for, mechanism, best evidence, label, note
    ("omaveloxolone", "omaveloxolone", "NRF2 activator", "approved 2023 (FDA, EMA)", "positive", "the only approved FRDA drug; not in LINCS 2020"),
    ("dimethyl fumarate", "dimethyl-fumarate|dimethyl fumarate", "NRF2 activator; raises FXN", "patient cells, mice, small human study", "positive", ""),
    ("resveratrol", "resveratrol", "raises FXN (mechanism unclear)", "patient cells; small open-label trial", "positive (weak)", ""),
    ("dyclonine", "dyclonine", "NRF2 activator; raises FXN", "patient cells, mice; pilot trial", "positive", "only 3 LINCS signatures"),
    ("etravirine", "etravirine", "raises FXN translation", "patient cells (repurposing screen)", "positive (preclinical)", ""),
    ("nicotinamide", "nicotinamide", "sirtuin/HDAC inhibitor; raises FXN", "phase I/II trial raised FXN (GSE42960)", "positive", ""),
    ("RG2833", "RG-2833|RG2833|RGFP-109", "HDAC3 inhibitor; raises FXN", "phase I trial (GSE65399)", "positive", ""),
    ("sulforaphane", "sulforaphane", "NRF2 activator", "cells, mice", "positive (preclinical)", ""),
    ("NAD+ precursors (NMN, NR)", "nicotinamide-riboside|NMN|beta-nicotinamide-mononucleotide", "boost NAD+, sirtuins", "mouse heart (GSE271798, PXD006754)", "positive (preclinical)", ""),
    ("erythropoietin", "erythropoietin", "raises FXN in some studies", "small trials (GSE226646 EPO arm)", "uncertain", "protein; not in LINCS"),
    ("interferon gamma", "interferon-gamma", "raises FXN in cells", "phase III negative", "uncertain", "protein; not in LINCS"),
    ("pioglitazone", "pioglitazone", "PPAR-gamma agonist", "trial: no clear benefit", "uncertain", ""),
    ("leriglitazone", "leriglitazone", "PPAR-gamma agonist", "phase II", "uncertain", ""),
    ("deferiprone", "deferiprone", "iron chelator", "phase II mixed; high dose worse", "uncertain", ""),
    ("vatiquinone", "vatiquinone|EPI-743", "15-lipoxygenase inhibitor", "phase III missed main goal", "uncertain", ""),
    ("elamipretide", "elamipretide", "cardiolipin / mitochondria", "small trials", "uncertain", ""),
    ("rapamycin", "sirolimus|rapamycin", "mTOR inhibitor", "fly and cell models", "positive (models)", ""),
    ("calcitriol", "calcitriol", "vitamin D; raises FXN in cells", "patient cells", "positive (preclinical)", ""),
    ("epicatechin", "epicatechin", "mitochondrial biogenesis", "open-label trial", "uncertain", ""),
    ("varenicline", "varenicline", "nicotinic agonist", "small trial, symptomatic", "uncertain", ""),
    ("idebenone", "idebenone", "antioxidant (CoQ10 analogue)", "phase III failed", "negative", "useful negative control"),
    ("nomlabofusp", "nomlabofusp|CTI-1601", "frataxin replacement protein", "phase II raised tissue FXN", "positive", "protein; not in LINCS"),
]


def do_reference():
    out = RAW / "Reference"
    out.mkdir(parents=True, exist_ok=True)
    print("\n[Reference tables]")
    items = [
        ("https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz", "Homo_sapiens.gene_info.gz",
         "NCBI human genes: Gene id -> symbol, synonyms, Ensembl id, type. Maps NCBI counts and LINCS gene_id."),
        ("https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Mus_musculus.gene_info.gz", "Mus_musculus.gene_info.gz",
         "NCBI mouse genes, same columns."),
        ("https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene_orthologs.gz", "gene_orthologs.gz",
         "NCBI orthologues (all species). Filter tax 9606 human <-> 10090 mouse to move mouse signatures to human genes."),
        ("https://s3.amazonaws.com/data.clue.io/repurposing/downloads/repurposing_drugs_20200324.txt", "repurposing_drugs_20200324.txt",
         "Broad Drug Repurposing Hub: drug, clinical phase, mechanism (MOA), target, indication."),
        ("https://s3.amazonaws.com/data.clue.io/repurposing/downloads/repurposing_samples_20200324.txt", "repurposing_samples_20200324.txt",
         "Broad Drug Repurposing Hub: compound ids (BRD ids, InChIKey, PubChem) to join with LINCS pert_id."),
    ]
    readme = ["# Reference tables", "", f"Downloaded {date.today()} by `Codes/03_download_all_public.py`.", "",
              "| File | What |", "|---|---|"]
    for url, name, what in items:
        fetch(url, out / name)
        readme.append(f"| `{name}` | {what} |")

    # FRDA clinical trials (ClinicalTrials.gov API v2)
    try:
        tri = out / "FRDA_clinical_trials.csv"
        if not tri.exists():
            url = ("https://clinicaltrials.gov/api/v2/studies?query.cond=Friedreich%20ataxia"
                   "&pageSize=1000&format=csv")
            tri.write_text(get_text(url), encoding="utf-8")
        print(f"    got    {tri.name}")
        readme.append("| `FRDA_clinical_trials.csv` | Every FRDA study on ClinicalTrials.gov: drug, phase, status, results. |")
    except Exception as e:
        print(f"    FAIL   FRDA_clinical_trials.csv: {e}")
        FAILED.append(f"ClinicalTrials.gov: {e}")

    # starter table of known FRDA drugs, with a LINCS look-up
    lincs = {}
    ci = RAW / "LINCS2020" / "compoundinfo_beta.txt"
    if ci.exists():
        with open(ci, encoding="utf-8", errors="ignore") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                lincs.setdefault(r.get("cmap_name", "").lower(), set()).add(r.get("pert_id", ""))
    sig_n = {}
    si = RAW / "LINCS2020" / "siginfo_beta.txt"
    if si.exists() and lincs:
        print("    counting LINCS signatures per known drug (reads the 465 MB table, ~1 min)...")
        wanted = {p for ids in lincs.values() for p in ids}
        with open(si, encoding="utf-8", errors="ignore") as f:
            rd = csv.reader(f, delimiter="\t"); hdr = next(rd); ip = hdr.index("pert_id")
            for r in rd:
                if len(r) > ip and r[ip] in wanted:
                    sig_n[r[ip]] = sig_n.get(r[ip], 0) + 1
    with open(out / "FRDA_known_drugs.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["drug", "mechanism", "best_evidence", "label", "in_LINCS2020", "lincs_pert_ids", "lincs_signatures", "note"])
        for drug, names, mech, ev, label, note in KNOWN_DRUGS:
            ids = set()
            for nm in names.lower().split("|"):
                ids |= lincs.get(nm, set())
            n = sum(sig_n.get(p, 0) for p in ids)
            w.writerow([drug, mech, ev, label, ("yes" if ids else "no") if lincs else "LINCS not checked",
                        ";".join(sorted(ids)), n if ids else 0, note])
    print("    made   FRDA_known_drugs.csv")
    readme += ["| `FRDA_known_drugs.csv` | STARTER list of drugs known to help (or fail) in FRDA, from the data audit, "
               "with whether each is in LINCS 2020 and how many signatures it has. Labels are a first pass: check before using as ground truth. |",
               "", "LINCS gene ids: `LINCS2020/geneinfo_beta.txt` already has gene_id (= NCBI Gene id), symbol and Ensembl id, "
               "so it joins directly to `Homo_sapiens.gene_info.gz` and to NCBI counts."]
    (out / "README.md").write_text("\n".join(readme) + "\n", encoding="utf-8")


# ------------------------------------------------------------------ main
def main():
    t0 = time.time()
    steps = [("geo", do_geo), ("arrayexpress", do_arrayexpress), ("pride", do_pride),
             ("metabolomics", do_metab), ("reference", do_reference)]
    for key, fn in steps:
        if DO.get(key):
            try:
                fn()
            except Exception as e:
                print(f"\nSECTION {key} FAILED: {e}")
                FAILED.append(f"section {key}: {e}")

    sk = ["# Files skipped for size", "", f"Files over {MAX_GB} GB were not downloaded. Raise MAX_GB in "
          "`Codes/03_download_all_public.py` (or 01) and re-run if any are needed.", "",
          "| Where | File | Size |", "|---|---|---|"]
    sk += [f"| {w} | `{n}` | {human(s)} |" for w, n, s in SKIPPED] or ["| - | none | - |"]
    (RAW / "SKIPPED.md").write_text("\n".join(sk) + "\n", encoding="utf-8")

    (RAW / "README.md").write_text(
        "# Raw Data\n\nPublic data for the FRDA drug-repurposing project. Nothing here is edited by hand except the READMEs.\n\n"
        "| Folder | What | Made by |\n|---|---|---|\n"
        "| `GEO/` | Gene-expression datasets, one folder each (groups 1, 3, 4, 5; see GEO/README.md) | Codes/01, Codes/03 |\n"
        "| `LINCS2020/` | CMap/LINCS 2020 drug signatures (720k x 12k genes) + tables | Codes/02 |\n"
        "| `ArrayExpress/` | E-MTAB-11296 iPSC cardiomyocyte FXN knockdown | Codes/03 |\n"
        "| `Proteomics/` | PRIDE proteomics, processed tables only | Codes/03 |\n"
        "| `Metabolomics/` | Metabolomics Workbench FRDA studies | Codes/03 |\n"
        "| `Reference/` | Gene annotation, orthologues, Drug Repurposing Hub, FRDA trials, known-drug list | Codes/03 |\n"
        "| `SKIPPED.md` | Files over the size cap that were not downloaded | Codes/03 |\n",
        encoding="utf-8")

    print(f"\n==== DONE in {(time.time() - t0) / 60:.0f} min ====")
    print(f"Skipped for size: {len(SKIPPED)} file(s) (see Raw Data/SKIPPED.md)")
    if FAILED:
        print(f"Problems ({len(FAILED)}), copy these to Claude:")
        for x in FAILED:
            print("  -", x)
    else:
        print("No failures.")


if __name__ == "__main__":
    main()
