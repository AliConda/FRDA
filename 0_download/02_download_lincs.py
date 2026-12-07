"""
02_download_lincs.py  -  Group 2 raw data: LINCS / CMap 2020 drug signatures.

Run in Jupyter:   %run "F:/FRDA/Codes/02_download_lincs.py"

Downloads into F:/FRDA/Raw Data/LINCS2020/ :
  siginfo_beta.txt        465 MB  one row per signature (drug, dose, time, cell line)
  geneinfo_beta.txt         1 MB  the 12,328 genes (978 measured "landmark" + inferred)
  cellinfo_beta.txt        38 KB  the cell lines
  compoundinfo_beta.txt     5 MB  the drugs (name, target, MOA)
  level5_beta_trt_cp_n720216x12328.gctx   35.5 GB  the signatures themselves
      = 720,216 drug signatures x 12,328 genes, z-scores, HDF5 format

Small files come first, the big one last. Safe to stop and re-run: it resumes where it stopped.
Source: CMap / Broad Institute LINCS 2020 release (clue.io/data/CMap2020), public Amazon S3 bucket.
"""
import sys, time, urllib.request, urllib.error
from pathlib import Path
from datetime import date

GET_BIG = True          # set False to fetch only the small tables first
import os
OUT = Path(os.environ.get("FRDA_ROOT", r"F:\FRDA")) / "Raw Data" / "LINCS2020"   # set FRDA_ROOT to your project folder

BASE = "https://s3.amazonaws.com/macchiato.clue.io/builds/LINCS2020/"
FILES = [   # (path on server, expected bytes, what it is)
    ("geneinfo_beta.txt",     1141389,   "genes: id, symbol, landmark or inferred"),
    ("cellinfo_beta.txt",     37979,     "cell lines: name, tissue, disease"),
    ("compoundinfo_beta.txt", 4631014,   "drugs: name, target, mechanism (MOA)"),
    ("siginfo_beta.txt",      465242319, "one row per signature: drug, dose, time, cell line, quality"),
    ("level5/level5_beta_trt_cp_n720216x12328.gctx", 35518405386,
     "THE DATA: 720,216 drug signatures x 12,328 genes (z-scores, HDF5)"),
]
UA = {"User-Agent": "FRDA-research-download/1.0"}


def human(n):
    for u in ["B", "KB", "MB", "GB"]:
        if n < 1024:
            return f"{n:.1f} {u}"
        n /= 1024
    return f"{n:.1f} TB"


def download(url, dest, size):
    if dest.exists() and dest.stat().st_size == size:
        print(f"  have   {dest.name}  ({human(size)})")
        return True
    part = dest.with_name(dest.name + ".part")
    for attempt in range(1, 21):                      # big file: keep resuming after drops
        start = part.stat().st_size if part.exists() else 0
        if start >= size:
            break
        h = dict(UA)
        if start:
            h["Range"] = f"bytes={start}-"
        try:
            r = urllib.request.urlopen(urllib.request.Request(url, headers=h), timeout=120)
            if start and r.status != 206:
                start = 0
            done, t0, last = start, time.time(), 0
            with open(part, "ab" if start else "wb") as f:
                while True:
                    chunk = r.read(4 << 20)
                    if not chunk:
                        break
                    f.write(chunk); done += len(chunk)
                    if time.time() - last > 3:
                        speed = (done - start) / max(time.time() - t0, 1e-6)
                        eta = (size - done) / max(speed, 1) / 60
                        sys.stdout.write(f"\r  get    {dest.name}  {human(done)} / {human(size)}  "
                                         f"{100*done/size:5.1f}%  {human(speed)}/s  ~{eta:.0f} min left   ")
                        sys.stdout.flush(); last = time.time()
            r.close()
        except Exception as e:
            wait = min(10 * attempt, 120)
            print(f"\n  connection dropped ({e}); resuming in {wait}s (try {attempt}/20)")
            time.sleep(wait)
    if part.exists() and part.stat().st_size == size:
        part.replace(dest)
        print(f"\r  got    {dest.name}  ({human(size)})" + " " * 50)
        return True
    print(f"\n  FAILED {dest.name}: run the script again to resume")
    return False


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    todo = FILES if GET_BIG else FILES[:-1]
    total = sum(s for _, s, _ in todo)
    print(f"LINCS 2020 -> {OUT}\n{len(todo)} files, {human(total)} in total\n")
    status = {}
    for path, size, what in todo:
        status[path] = download(BASE + path, OUT / Path(path).name, size)

    lines = ["# LINCS / CMap 2020 (group 2)", "",
             "Drug-response signatures from the Broad Institute's Connectivity Map, LINCS 2020 release.",
             "Each signature = how much each gene went up or down (z-score) when one drug, at one dose and time,",
             "was given to one cell line, compared with control wells on the same plate.", "",
             f"- Source: https://clue.io/data/CMap2020 (files from {BASE})",
             f"- Downloaded: {date.today()} by Codes/02_download_lincs.py",
             "- Licence: CC BY 4.0. Cite Subramanian et al., Cell 2017.", "",
             "## Files", "| File | Size | What | OK |", "|---|---|---|---|"]
    for path, size, what in FILES:
        p = OUT / Path(path).name
        ok = "yes" if p.exists() and p.stat().st_size == size else "not yet"
        lines.append(f"| `{Path(path).name}` | {human(size)} | {what} | {ok} |")
    lines += ["", "## Notes",
              "- The `.gctx` file is HDF5. Read it with `h5py` or `cmapPy`, a slice at a time, not all at once (it's 35 GB).",
              "- Only the 978 `landmark` genes in geneinfo were actually measured. The rest are inferred.",
              "  Most repurposing work uses only the landmarks, or the 'best inferred' set (BING).",
              "- Join keys: `sig_id` (siginfo <-> columns of the gctx), `gene_id` (geneinfo <-> rows),",
              "  `pert_id` (siginfo <-> compoundinfo), `cell_iname` (siginfo <-> cellinfo).",
              "- No FRDA, heart or sensory-neuron cells. NEU and NPC (neural) are the closest."]
    (OUT / "README.md").write_text("\n".join(lines) + "\n", encoding="utf-8")

    print("\nDONE" if all(status.values()) else "\nNot finished: run the same line again to resume.")
    for path, ok in status.items():
        print(f"  {'OK  ' if ok else 'MISS'} {Path(path).name}")


if __name__ == "__main__":
    main()
