"""
01_download_geo.py  -  Group 1 raw data: 6 GEO datasets for experiment 1.

Run in Jupyter:   %run "F:/FRDA/Codes/01_download_geo.py"

What it does, per dataset (each in its own folder under F:/FRDA/Raw Data/GEO/):
  1. matrix/  - GEO "series matrix" (sample metadata; for arrays also the expression values)
  2. soft/    - full SOFT family file (all sample metadata, every field)
  3. suppl/   - author supplementary files (count tables, processed matrices)
  4. ncbi_counts/ - NCBI's own re-computed RNA-seq raw counts + gene annotation (if GEO has them)
  5. samples.csv - one row per sample, pulled from the series matrix
  6. README.md

Safe to re-run: finished files are skipped, half-finished ones resume.
Files bigger than MAX_GB are NOT downloaded (usually per-sample raw tar files); they are listed in the README.
"""
import re, sys, gzip, csv, time, ftplib, urllib.request, urllib.error
from pathlib import Path
from datetime import date

# ---------------- settings ----------------
MAX_GB = 2.0            # skip any single file bigger than this; raise it if you want the big tars
ONLY = None             # e.g. ["GSE104288"] to run just one dataset
import os
ROOT = Path(os.environ.get("FRDA_ROOT", r"F:\FRDA")) / "Raw Data" / "GEO"   # set FRDA_ROOT to your project folder

DATASETS = {
    "GSE305638": ("human", "iPSC-derived cardiomyocytes, FRDA vs isogenic control, RNA-seq (18 samples)"),
    "GSE319887": ("human", "iPSC-derived sensory and motor neurons, FRDA vs control, RNA-seq (43 samples)"),
    "GSE104288": ("human", "Patient fibroblasts, FRDA vs control, RNA-seq (35 samples)"),
    "GSE102008": ("human", "Whole blood, FRDA patients / carriers / controls, Illumina HT-12 array GPL10558 (733 samples)"),
    "GSE226646": ("human", "Skeletal muscle biopsies, FRDA vs control, QuantSeq 3' RNA-seq (20 samples)"),
    "GSE98790":  ("mouse", "FRDAkd mouse: frataxin knockdown and rescue, many tissues and time points (192 samples)"),
}
# ------------------------------------------

UA = {"User-Agent": "FRDA-research-download/1.0"}   # plain name: tested OK with NCBI from this PC
FTP = "https://ftp.ncbi.nlm.nih.gov/geo/series"
NCBI_DL = "https://www.ncbi.nlm.nih.gov/geo/download/"


def series_dir(gse):
    return f"{FTP}/{gse[:-3]}nnn/{gse}"


def human(n):
    for u in ["B", "KB", "MB", "GB"]:
        if n < 1024:
            return f"{n:.1f} {u}"
        n /= 1024
    return f"{n:.1f} TB"


def open_url(url, headers=None, tries=4):
    h = dict(UA); h.update(headers or {})
    for i in range(tries):
        try:
            return urllib.request.urlopen(urllib.request.Request(url, headers=h), timeout=60)
        except urllib.error.HTTPError as e:
            if e.code in (404, 400, 416):
                raise
            if e.code == 403:
                body = e.read(300).decode("utf-8", "ignore").replace("\n", " ")
                print(f"    403 Forbidden for {url}")
                print(f"      server: {e.headers.get('Server')}   proxy settings: {urllib.request.getproxies() or 'none'}")
                print(f"      page says: {body[:200]}")
                raise
            err = e
        except Exception as e:
            err = e
        wait = 5 * (i + 1)
        print(f"    network error ({err}); retry in {wait}s")
        time.sleep(wait)
    raise err


def list_dir(url):
    """File names in an NCBI GEO folder, listed over real FTP (ftp://).
    NCBI blocks folder listings over https from this PC, but ftp:// listings and
    direct https file downloads both work (tested with 00_test_ncbi.py)."""
    path = url.split("ftp.ncbi.nlm.nih.gov", 1)[1]
    for i in range(4):
        try:
            f = ftplib.FTP("ftp.ncbi.nlm.nih.gov", timeout=60)
            f.login()
            try:
                names = f.nlst(path)
            except ftplib.error_perm:          # folder does not exist
                names = []
            f.quit()
            names = [n.rstrip("/").split("/")[-1] for n in names]
            return sorted(n for n in names if n and not n.startswith("."))
        except ftplib.all_errors as e:
            wait = 5 * (i + 1)
            print(f"    ftp listing error ({e}); retry in {wait}s")
            time.sleep(wait)
    print(f"    could not list {path}")
    return []


def remote_size(url):
    try:
        r = open_url(url, headers={"Range": "bytes=0-0"})
        cr = r.headers.get("Content-Range")
        r.close()
        if cr and "/" in cr:
            return int(cr.split("/")[-1])
        return int(r.headers.get("Content-Length") or 0) or None
    except Exception:
        return None


def download(url, dest, skipped):
    """Resumable download. Returns True if file is on disk at the end."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    size = remote_size(url)
    if dest.exists() and (size is None or dest.stat().st_size == size):
        print(f"    have   {dest.name}")
        return True
    if size and size > MAX_GB * 1024**3:
        print(f"    SKIP   {dest.name}  ({human(size)} > {MAX_GB} GB limit)")
        skipped.append((dest.name, size))
        return False
    part = dest.with_name(dest.name + ".part")
    start = part.stat().st_size if part.exists() else 0
    if size and start >= size:
        start = 0; part.unlink()
    hdr = {"Range": f"bytes={start}-"} if start else {}
    try:
        r = open_url(url, headers=hdr)
    except urllib.error.HTTPError as e:
        print(f"    none   {dest.name}  (HTTP {e.code})")
        return False
    if dest.name.endswith(".gz") and "text/html" in (r.headers.get("Content-Type") or ""):
        r.close()                       # NCBI sends a web page instead of a 404 when a file doesn't exist
        print(f"    none   {dest.name}  (not on server)")
        return False
    if start and r.status != 206:      # server ignored resume -> start again
        start = 0
    mode = "ab" if start else "wb"
    done, t0, last = start, time.time(), 0
    with open(part, mode) as f:
        while True:
            chunk = r.read(1 << 20)
            if not chunk:
                break
            f.write(chunk); done += len(chunk)
            if time.time() - last > 2:
                pct = f"{100*done/size:5.1f}%" if size else ""
                speed = (done - start) / max(time.time() - t0, 1e-6)
                sys.stdout.write(f"\r    get    {dest.name}  {human(done)} {pct}  {human(speed)}/s   ")
                sys.stdout.flush(); last = time.time()
    r.close()
    part.replace(dest)
    print(f"\r    got    {dest.name}  ({human(dest.stat().st_size)})" + " " * 30)
    return True


def samples_table(folder):
    """Turn the !Sample_ lines of the series matrix into samples.csv."""
    mats = sorted((folder / "matrix").glob("*_series_matrix.txt.gz"))
    if not mats:
        return 0
    rows, n = {}, 0
    for m in mats:
        cols = {}
        with gzip.open(m, "rt", encoding="utf-8", errors="ignore") as f:
            for line in f:
                if line.startswith("!series_matrix_table_begin"):
                    break
                if not line.startswith("!Sample_"):
                    continue
                parts = next(csv.reader([line.rstrip("\n")], delimiter="\t"))
                key = parts[0][len("!Sample_"):]
                k, i = key, 2
                while k in cols:                   # repeated keys, e.g. characteristics_ch1
                    k = f"{key}_{i}"; i += 1
                cols[k] = parts[1:]
        if "geo_accession" not in cols:
            continue
        for j, gsm in enumerate(cols["geo_accession"]):
            rows[gsm] = {k: (v[j] if j < len(v) else "") for k, v in cols.items()}
    if not rows:
        return 0
    keys = []
    for r in rows.values():
        for k in r:
            if k not in keys:
                keys.append(k)
    with open(folder / "samples.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader(); w.writerows(rows.values())
    return len(rows)


def ncbi_counts(gse, species, folder, skipped):
    """NCBI's uniform RNA-seq raw counts (only exists for some human/mouse RNA-seq series)."""
    build = "GRCh38.p13" if species == "human" else "GRCm39"
    annot = f"{'Human' if species == 'human' else 'Mouse'}.{build}.annot.tsv.gz"
    counts = f"{gse}_raw_counts_{build}_NCBI.tsv.gz"
    url = f"{NCBI_DL}?type=rnaseq_counts&acc={gse}&format=file&file={counts}"
    ok = download(url, folder / "ncbi_counts" / counts, skipped)
    if ok:
        download(f"{NCBI_DL}?type=rnaseq_counts&format=file&file={annot}",
                 folder / "ncbi_counts" / annot, skipped)
    else:
        try:
            (folder / "ncbi_counts").rmdir()
        except OSError:
            pass
    return ok


def write_readme(gse, species, desc, folder, skipped, n_samples, has_ncbi):
    lines = [f"# {gse}", "", desc, "",
             f"- Species: {species}",
             f"- GEO page: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gse}",
             f"- Downloaded: {date.today()} by Codes/01_download_geo.py",
             f"- Samples in samples.csv: {n_samples}",
             f"- NCBI re-computed counts: {'yes (ncbi_counts/)' if has_ncbi else 'not available'}",
             "", "## Folders",
             "- `matrix/` series matrix: sample info, plus the expression values for arrays",
             "- `soft/` full SOFT file with every sample field",
             "- `suppl/` files the authors uploaded (count tables etc.)",
             "- `ncbi_counts/` NCBI's own raw counts for every sample, same pipeline for all RNA-seq sets",
             "- `samples.csv` one row per sample (group, sex, age, tissue ... are in the characteristics columns)",
             "", "## Files"]
    for p in sorted(folder.rglob("*")):
        if p.is_file() and p.name != "README.md" and not p.name.endswith(".part"):
            lines.append(f"- `{p.relative_to(folder).as_posix()}`  {human(p.stat().st_size)}")
    if skipped:
        lines += ["", f"## Not downloaded (bigger than {MAX_GB} GB)"]
        lines += [f"- `{n}`  {human(s)}" for n, s in skipped]
        lines += ["", "Raise MAX_GB in the script and re-run if these are needed."]
    keep = ""                                   # keep hand-written notes from earlier runs
    old = folder / "README.md"
    if old.exists() and "## Which file to use" in old.read_text(encoding="utf-8"):
        keep = "\n## Which file to use" + old.read_text(encoding="utf-8").split("## Which file to use", 1)[1]
    (folder / "README.md").write_text("\n".join(lines) + "\n" + keep, encoding="utf-8")


def main():
    ROOT.mkdir(parents=True, exist_ok=True)
    todo = [g for g in DATASETS if not ONLY or g in ONLY]
    summary = []
    for k, gse in enumerate(todo, 1):
        species, desc = DATASETS[gse]
        folder = ROOT / gse
        print(f"\n[{k}/{len(todo)}] {gse}  -  {desc}")
        skipped = []
        for sub in ["matrix", "soft", "suppl"]:
            url = f"{series_dir(gse)}/{sub}"
            names = list_dir(url)
            if sub == "soft":
                names = [n for n in names if n.endswith("_family.soft.gz")]
            print(f"  {sub}/: {len(names)} file(s)")
            for n in names:
                download(f"{url}/{n}", folder / sub / n, skipped)
        print("  ncbi_counts/:")
        has_ncbi = ncbi_counts(gse, species, folder, skipped)
        n = samples_table(folder)
        print(f"  samples.csv: {n} samples")
        write_readme(gse, species, desc, folder, skipped, n, has_ncbi)
        summary.append((gse, n, has_ncbi, len(skipped)))

    (ROOT / "README.md").write_text(
        "# GEO raw data (group 1)\n\nOne folder per dataset, each with its own README.md.\n"
        "Made by `Codes/01_download_geo.py`. Re-run it to resume or update.\n\n"
        "| Dataset | Samples | NCBI counts | Skipped big files | What |\n|---|---|---|---|---|\n" +
        "\n".join(f"| {g} | {n} | {'yes' if c else 'no'} | {s} | {DATASETS[g][1]} |" for g, n, c, s in summary)
        + "\n", encoding="utf-8")

    print("\nDONE")
    for g, n, c, s in summary:
        print(f"  {g}: {n} samples, NCBI counts {'yes' if c else 'no'}, {s} big file(s) skipped")
    print(f"Data is in: {ROOT}")


if __name__ == "__main__":
    main()
