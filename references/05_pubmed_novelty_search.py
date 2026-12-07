"""
05_pubmed_novelty_search.py
---------------------------
Novelty check: has anyone already ranked drugs for Friedreich's ataxia (FRDA)
by matching an FRDA gene signature against LINCS / CMap / L1000?

What it does
  1. Runs a list of searches on PubMed (NCBI E-utilities API).
  2. Runs the same searches on Europe PMC (covers PubMed + preprints + full text).
  3. Saves every hit, de-duplicated, to 05_pubmed_hits.csv (same folder as this script).
     One row per paper. Column "queries" lists every search that found it.
  4. Prints how many hits each search gave.
  5. Flags "KEY" papers: title/abstract mentions FRDA/frataxin AND
     LINCS/CMap/L1000/connectivity map/signature reversal. Prints those in full.

Run in Jupyter (conda env Nvidia_CUDML):
    %run "F:/FRDA/Codes/05_pubmed_novelty_search.py"

Only uses the Python standard library (+ pandas for the CSV). Takes ~2-4 minutes.
"""

import json
import os
import re
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET

import pandas as pd

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
OUT_CSV = os.path.join(OUT_DIR, "05_pubmed_hits.csv")
OUT_TXT = os.path.join(OUT_DIR, "05_pubmed_summary.txt")

TOOL = "frda_novelty_search"      # generic tool name, no personal email sent
MAX_PER_QUERY = 2000              # safety cap per search per database

# ---------------------------------------------------------------------------
# Searches. Q1-Q6 are the ones you typed by hand; the rest are wider variants.
# ---------------------------------------------------------------------------
QUERIES = {
    "Q01": 'Friedreich ataxia AND (LINCS OR L1000 OR CMap OR "connectivity map")',
    "Q02": 'Friedreich ataxia AND ("drug repurposing" OR "drug repositioning")',
    "Q03": 'Friedreich ataxia AND ("signature reversal" OR "transcriptomic signature" OR "gene signature") AND drug',
    "Q04": 'frataxin AND (LINCS OR L1000 OR "connectivity map" OR CMap)',
    "Q05": 'Friedreich ataxia AND ("machine learning" OR computational) AND drug',
    "Q06": '(ataxia OR "mitochondrial disease") AND ("connectivity map" OR L1000) AND repurposing',
    "Q07": 'Friedreich AND (CMap OR LINCS OR L1000 OR "connectivity map" OR "CLUE")',
    "Q08": 'Friedreich AND ("signature reversal" OR "reverse the signature" OR "reversal of gene expression" OR "reverses the gene expression")',
    "Q09": 'Friedreich AND transcriptom* AND (drug OR compound OR repurpos*)',
    "Q10": 'Friedreich AND (repurpos* OR reposition*)',
    "Q11": 'Friedreich AND ("in silico" OR computational OR bioinformatic*) AND (drug OR compound)',
    "Q12": 'frataxin AND (repurpos* OR reposition*)',
    "Q13": 'frataxin AND (transcriptom* OR "gene signature" OR "expression signature") AND (drug OR compound)',
    "Q14": 'frataxin AND ("in silico" OR computational) AND (drug OR compound) AND screen*',
    "Q15": 'ataxia AND (CMap OR LINCS OR L1000 OR "connectivity map")',
    "Q16": '("mitochondrial disease" OR "mitochondrial disorder") AND (CMap OR LINCS OR L1000 OR "connectivity map")',
    "Q17": '("iron-sulfur" OR "iron-sulphur" OR "Fe-S cluster") AND (CMap OR LINCS OR L1000 OR "connectivity map")',
    "Q18": 'FXN AND (CMap OR LINCS OR L1000 OR "connectivity map")',
}

# Words that make a paper a "KEY" hit (checked in title + abstract only)
DISEASE_RE = re.compile(r"friedreich|frataxin|\bFXN\b|\bFRDA\b", re.I)
METHOD_RE = re.compile(r"\bLINCS\b|\bL1000\b|\bCMap\b|connectivity map|signature revers|revers\w* (the )?(gene )?(expression )?signature|\bCLUE\b", re.I)


def get(url, tries=4):
    """Download a URL with simple retries."""
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": TOOL})
            with urllib.request.urlopen(req, timeout=60) as r:
                return r.read()
        except Exception as e:
            if i == tries - 1:
                raise
            print(f"    retry {i+1} after error: {e}")
            time.sleep(3 * (i + 1))


# ---------------------------------------------------------------------------
# PubMed
# ---------------------------------------------------------------------------
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"


def pubmed_search(q):
    p = {"db": "pubmed", "term": q, "retmax": MAX_PER_QUERY, "retmode": "json", "tool": TOOL}
    d = json.loads(get(EUTILS + "esearch.fcgi?" + urllib.parse.urlencode(p)))
    res = d["esearchresult"]
    return int(res["count"]), res["idlist"], res.get("querytranslation", "")


def pubmed_fetch(pmids):
    """Return {pmid: record} for a list of PMIDs."""
    out = {}
    for i in range(0, len(pmids), 200):
        chunk = pmids[i:i + 200]
        p = {"db": "pubmed", "id": ",".join(chunk), "retmode": "xml", "tool": TOOL}
        root = ET.fromstring(get(EUTILS + "efetch.fcgi?" + urllib.parse.urlencode(p)))
        for art in root.findall(".//PubmedArticle"):
            pmid = art.findtext(".//MedlineCitation/PMID", "")
            title = "".join(art.find(".//ArticleTitle").itertext()) if art.find(".//ArticleTitle") is not None else ""
            abst = " ".join("".join(a.itertext()) for a in art.findall(".//Abstract/AbstractText"))
            year = art.findtext(".//PubDate/Year") or (art.findtext(".//PubDate/MedlineDate") or "")[:4]
            journal = art.findtext(".//Journal/Title", "")
            doi = ""
            for aid in art.findall(".//ArticleIdList/ArticleId"):
                if aid.get("IdType") == "doi":
                    doi = aid.text or ""
            ptypes = "; ".join(pt.text or "" for pt in art.findall(".//PublicationType"))
            out[pmid] = dict(pmid=pmid, doi=doi, year=year, title=title, journal=journal,
                             pub_type=ptypes, abstract=abst)
        time.sleep(0.4)
    return out


# ---------------------------------------------------------------------------
# Europe PMC (searches full text of open-access papers too, plus preprints)
# ---------------------------------------------------------------------------
EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?"


def epmc_search(q):
    hits, cursor, total = [], "*", None
    while True:
        p = {"query": q, "format": "json", "resultType": "core", "pageSize": 1000, "cursorMark": cursor}
        d = json.loads(get(EPMC + urllib.parse.urlencode(p)))
        if total is None:
            total = int(d.get("hitCount", 0))
        for r in d.get("resultList", {}).get("result", []):
            hits.append(dict(
                pmid=r.get("pmid", ""), doi=r.get("doi", ""), year=str(r.get("pubYear", "")),
                title=r.get("title", ""), journal=r.get("journalTitle", "") or r.get("bookOrReportDetails", {}).get("publisher", ""),
                pub_type="; ".join(r.get("pubTypeList", {}).get("pubType", [])),
                abstract=re.sub(r"<[^>]+>", "", r.get("abstractText", "") or ""),
                epmc_id=f'{r.get("source", "")}:{r.get("id", "")}',
                is_preprint="preprint" in (r.get("pubTypeList", {}).get("pubType", []) or []) or r.get("source") == "PPR",
            ))
        nxt = d.get("nextCursorMark")
        if not nxt or nxt == cursor or len(hits) >= min(total, MAX_PER_QUERY):
            break
        cursor = nxt
        time.sleep(0.3)
    return total, hits


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
papers = {}      # key -> record
counts = []      # per-query counts


def key_of(r):
    if r.get("pmid"):
        return "PMID:" + r["pmid"]
    if r.get("doi"):
        return "DOI:" + r["doi"].lower()
    return r.get("epmc_id") or ("TITLE:" + r["title"].lower()[:120])


def add(r, source, qid):
    k = key_of(r)
    if k not in papers:
        r = dict(r)
        r["sources"] = set()
        r["queries"] = set()
        papers[k] = r
    p = papers[k]
    p["sources"].add(source)
    p["queries"].add(qid)
    for f in ("doi", "abstract", "year", "title", "journal", "pub_type", "epmc_id"):
        if not p.get(f) and r.get(f):
            p[f] = r[f]
    if r.get("is_preprint"):
        p["is_preprint"] = True


print("=" * 70)
print("PubMed + Europe PMC novelty search")
print("=" * 70)

for qid, q in QUERIES.items():
    print(f"\n{qid}: {q}")
    # PubMed
    try:
        n_pm, ids, trans = pubmed_search(q)
        recs = pubmed_fetch(ids) if ids else {}
        for r in recs.values():
            add(r, "PubMed", qid)
        print(f"    PubMed     : {n_pm} hits")
    except Exception as e:
        n_pm = f"ERROR: {e}"
        print(f"    PubMed     : ERROR {e}")
    time.sleep(0.4)
    # Europe PMC
    try:
        n_ep, recs = epmc_search(q)
        for r in recs:
            add(r, "EuropePMC", qid)
        print(f"    Europe PMC : {n_ep} hits (searches full text too)")
    except Exception as e:
        n_ep = f"ERROR: {e}"
        print(f"    Europe PMC : ERROR {e}")
    counts.append(dict(query_id=qid, query=q, pubmed_hits=n_pm, europepmc_hits=n_ep))
    time.sleep(0.4)

# Build table
rows = []
for k, p in papers.items():
    text = f'{p.get("title", "")} {p.get("abstract", "")}'
    is_key = bool(DISEASE_RE.search(text) and METHOD_RE.search(text))
    rows.append(dict(
        KEY=("KEY" if is_key else ""),
        id=k, pmid=p.get("pmid", ""), doi=p.get("doi", ""), year=p.get("year", ""),
        title=p.get("title", ""), journal=p.get("journal", ""),
        sources="; ".join(sorted(p["sources"])), queries="; ".join(sorted(p["queries"])),
        n_queries=len(p["queries"]), preprint=bool(p.get("is_preprint")),
        pub_type=p.get("pub_type", ""), epmc_id=p.get("epmc_id", ""),
        frda_in_title_abstract=bool(DISEASE_RE.search(text)),
        method_in_title_abstract=bool(METHOD_RE.search(text)),
        abstract=p.get("abstract", ""),
    ))
df = pd.DataFrame(rows).sort_values(["KEY", "frda_in_title_abstract", "n_queries", "year"],
                                    ascending=[False, False, False, False])
df.to_csv(OUT_CSV, index=False, encoding="utf-8-sig")

cdf = pd.DataFrame(counts)
key = df[df.KEY == "KEY"]

lines = []
lines.append("Hits per search")
lines.append(cdf.to_string(index=False))
lines.append("")
lines.append(f"Unique papers in total            : {len(df)}")
lines.append(f"  with FRDA/frataxin in title/abs : {int(df.frda_in_title_abstract.sum())}")
lines.append(f"  KEY (FRDA + LINCS/CMap/L1000/signature reversal in title/abs): {len(key)}")
lines.append("")
lines.append("KEY papers (read these):")
for _, r in key.iterrows():
    lines.append("-" * 70)
    lines.append(f"{r.id} | {r.year} | {r.journal}")
    lines.append(f"TITLE: {r.title}")
    lines.append(f"FOUND BY: {r.queries}")
    lines.append(f"ABSTRACT: {r.abstract[:1500]}")
summary = "\n".join(lines)
with open(OUT_TXT, "w", encoding="utf-8") as f:
    f.write(summary)

print("\n" + "=" * 70)
print(summary)
print("=" * 70)
print(f"Saved: {OUT_CSV}")
print(f"Saved: {OUT_TXT}")
