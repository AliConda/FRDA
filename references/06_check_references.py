"""
06_check_references.py
----------------------
Checks every reference candidate for the FRDA paper against the real sources,
so no reference is typed from memory.

Reads   F:/FRDA/Paper/References/refs_candidates*.csv (each round once)
        one row per reference: key, mode, lookup, claim_in_paper, cited_in
        mode = pmid     -> fetch that PubMed record
               query    -> PubMed search, keep the top 5 hits (Claude then picks one)
               doi      -> Crossref record for that DOI + PubMed search by DOI
               crossref -> Crossref bibliographic search, top 5 hits
               url      -> open the web page, record status and page title

Writes  F:/FRDA/Paper/References/refs_checked.csv
            one row per hit: key, rank, source, pmid, doi, doi_resolves, authors,
            title, journal, year, volume, issue, pages, pub_type, vancouver, ...
        F:/FRDA/Paper/References/refs_abstracts.txt
            the abstract of every hit, so each claim can be checked against it

Run in Jupyter (conda env Nvidia_CUDML):
    %run "F:/FRDA/Codes/06_check_references.py"

Standard library + pandas only. Takes about 2-4 minutes. Sends no personal details.
"""
import json
import os
import re
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET

import pandas as pd

REF_DIR = os.path.join(os.environ.get("FRDA_ROOT", r"F:/FRDA"), "Paper", "References")   # set FRDA_ROOT to your project folder
# Every refs_candidates*.csv in REF_DIR is checked once. Its outputs get the same suffix:
#   refs_candidates.csv        -> refs_checked.csv,        refs_abstracts.txt
#   refs_candidates_round2.csv -> refs_checked_round2.csv, refs_abstracts_round2.txt
# A file whose refs_checked output already exists is skipped (delete the output to redo it).
TOOL = "frda_reference_check"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
UA = {"User-Agent": "frda-reference-check/1.0 (python urllib)"}
TOP_N = 5


def get(url, tries=4):
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=40) as r:
                return r.read().decode("utf-8", errors="replace")
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return None
            time.sleep(2 * (i + 1))
        except Exception:
            time.sleep(2 * (i + 1))
    return None


class NoRedirect(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, *a, **k):
        return None


def doi_resolves(doi):
    """True if https://doi.org/<doi> redirects to a publisher page (the DOI exists)."""
    if not doi:
        return ""
    opener = urllib.request.build_opener(NoRedirect)
    try:
        opener.open(urllib.request.Request("https://doi.org/" + urllib.parse.quote(doi), headers=UA), timeout=30)
        return "yes"
    except urllib.error.HTTPError as e:
        return "yes" if e.code in (301, 302, 303, 307, 308) else "NO (HTTP %d)" % e.code
    except Exception as e:
        return "not checked (%s)" % type(e).__name__


def pubmed_search(term, n=TOP_N):
    q = urllib.parse.urlencode({"db": "pubmed", "term": term, "retmax": n, "retmode": "json",
                                "sort": "relevance", "tool": TOOL})
    txt = get(EUTILS + "esearch.fcgi?" + q)
    time.sleep(0.4)
    if not txt:
        return []
    return json.loads(txt)["esearchresult"].get("idlist", [])


def text(el):
    return "".join(el.itertext()).strip() if el is not None else ""


def pubmed_fetch(pmids):
    if not pmids:
        return []
    q = urllib.parse.urlencode({"db": "pubmed", "id": ",".join(pmids), "retmode": "xml", "tool": TOOL})
    xml = get(EUTILS + "efetch.fcgi?" + q)
    time.sleep(0.4)
    if not xml:
        return []
    out = []
    for art in ET.fromstring(xml).findall(".//PubmedArticle"):
        mc = art.find("MedlineCitation")
        a = mc.find("Article")
        authors = []
        for au in a.findall("AuthorList/Author"):
            if au.find("CollectiveName") is not None:
                authors.append(text(au.find("CollectiveName")))
            else:
                authors.append((text(au.find("LastName")) + " " + text(au.find("Initials"))).strip())
        doi = ""
        for e in a.findall("ELocationID"):
            if e.get("EIdType") == "doi":
                doi = text(e)
        for e in art.findall("PubmedData/ArticleIdList/ArticleId"):
            if e.get("IdType") == "doi" and not doi:
                doi = text(e)
        pmc = ""
        for e in art.findall("PubmedData/ArticleIdList/ArticleId"):
            if e.get("IdType") == "pmc":
                pmc = text(e)
        ji = a.find("Journal/JournalIssue")
        year = text(ji.find("PubDate/Year")) or text(ji.find("PubDate/MedlineDate"))[:4]
        out.append(dict(
            source="PubMed", pmid=text(mc.find("PMID")), pmcid=pmc, doi=doi, authors="; ".join(authors),
            n_authors=len(authors), title=text(a.find("ArticleTitle")),
            journal=text(mc.find("MedlineJournalInfo/MedlineTA")) or text(a.find("Journal/ISOAbbreviation")),
            journal_full=text(a.find("Journal/Title")), year=year, volume=text(ji.find("Volume")),
            issue=text(ji.find("Issue")), pages=text(a.find("Pagination/MedlinePgn")),
            pub_type="; ".join(text(p) for p in a.findall("PublicationTypeList/PublicationType")),
            abstract=" ".join(text(x) for x in a.findall("Abstract/AbstractText"))))
    order = {p: i for i, p in enumerate(pmids)}
    return sorted(out, key=lambda r: order.get(r["pmid"], 99))


def crossref_item(it):
    authors = []
    for au in it.get("author", []):
        fam = au.get("family", au.get("name", ""))
        ini = "".join(w[0] for w in re.split(r"[\s\-\.]+", au.get("given", "")) if w)
        authors.append((fam + " " + ini).strip())
    dp = (it.get("published-print") or it.get("published-online") or it.get("issued") or {}).get("date-parts", [[""]])
    return dict(source="Crossref", pmid="", pmcid="", doi=it.get("DOI", ""), authors="; ".join(authors),
                n_authors=len(authors), title=" ".join(it.get("title", [""])),
                journal=" ".join(it.get("short-container-title", []) or it.get("container-title", [""])),
                journal_full=" ".join(it.get("container-title", [""])), year=str(dp[0][0]) if dp and dp[0] else "",
                volume=it.get("volume", ""), issue=it.get("issue", ""), pages=it.get("page", ""),
                pub_type=it.get("type", ""), abstract=re.sub("<[^>]+>", " ", it.get("abstract", "")).strip())


def crossref_doi(doi):
    txt = get("https://api.crossref.org/works/" + urllib.parse.quote(doi))
    time.sleep(0.4)
    return [crossref_item(json.loads(txt)["message"])] if txt else []


def crossref_search(q, n=TOP_N):
    txt = get("https://api.crossref.org/works?" + urllib.parse.urlencode({"query.bibliographic": q, "rows": n}))
    time.sleep(0.4)
    return [crossref_item(it) for it in json.loads(txt)["message"]["items"]] if txt else []


def url_check(u):
    txt = get(u)
    title = re.search(r"<title[^>]*>(.*?)</title>", txt or "", re.S | re.I)
    return [dict(source="web page", pmid="", pmcid="", doi="", authors="", n_authors=0,
                 title=(title.group(1).strip() if title else ""), journal="", journal_full="", year="",
                 volume="", issue="", pages="", pub_type="web page",
                 abstract=("page opened, %d characters" % len(txt)) if txt else "PAGE DID NOT OPEN")]


def vancouver(r):
    if r["source"] == "web page":
        return ""
    au = r["authors"].split("; ") if r["authors"] else []
    a = ", ".join(au[:6]) + (", et al" if len(au) > 6 else "")
    vol = r["volume"] + ("(%s)" % r["issue"] if r["issue"] else "")
    s = "%s. %s %s. %s" % (a, r["title"].rstrip("."), "", r["journal"].replace(".", ""))
    s = re.sub(r"\s+", " ", s).replace(" .", ".")
    s += ". %s" % r["year"]
    if vol:
        s += ";%s" % vol
    if r["pages"]:
        s += ":%s" % r["pages"]
    s += "."
    if r["doi"]:
        s += " doi: %s" % r["doi"]
    return s


def run_file(IN_CSV, OUT_CSV, OUT_TXT):
    cands = pd.read_csv(IN_CSV, dtype=str).fillna("")
    rows, lines = [], []
    for _, c in cands.iterrows():
        mode, look = c["mode"].strip(), c["lookup"].strip()
        if mode == "pmid":
            hits = pubmed_fetch([look])
        elif mode == "query":
            hits = pubmed_fetch(pubmed_search(look))
        elif mode == "doi":
            hits = crossref_doi(look)
            pm = pubmed_fetch(pubmed_search('"%s"[doi]' % look, 1))
            if pm:
                hits = pm + hits
        elif mode == "crossref":
            hits = crossref_search(look)
        elif mode == "url":
            hits = url_check(look)
        else:
            hits = []
        if not hits:
            hits = [dict(source="NOTHING FOUND", pmid="", pmcid="", doi="", authors="", n_authors=0, title="",
                         journal="", journal_full="", year="", volume="", issue="", pages="", pub_type="", abstract="")]
        for i, h in enumerate(hits, 1):
            h = dict(h)
            h["doi_resolves"] = doi_resolves(h["doi"]) if h["doi"] else ""
            h["vancouver"] = vancouver(h) if h["source"] not in ("NOTHING FOUND",) else ""
            rows.append(dict(key=c["key"], mode=mode, lookup=look, rank=i, claim_in_paper=c["claim_in_paper"],
                             cited_in=c["cited_in"], **{k: v for k, v in h.items() if k != "abstract"},
                             abstract_chars=len(h["abstract"])))
            lines.append("=" * 100)
            lines.append("%s  hit %d  [%s]  PMID %s  DOI %s" % (c["key"], i, h["source"], h["pmid"], h["doi"]))
            lines.append("CLAIM: " + c["claim_in_paper"])
            lines.append("TITLE: " + h["title"])
            lines.append("REF:   " + h["vancouver"])
            lines.append("ABSTRACT: " + (h["abstract"] or "(none)"))
        print("%-14s %-8s %d hit(s): %s" % (c["key"], mode, len(hits), hits[0]["title"][:80]))

    pd.DataFrame(rows).to_csv(OUT_CSV, index=False, encoding="utf-8-sig")
    with open(OUT_TXT, "w", encoding="utf-8") as f:
        f.write("\n".join(lines))
    print("\nDone. %d candidates, %d hits." % (len(cands), len(rows)))
    print("Wrote", OUT_CSV)
    print("Wrote", OUT_TXT)


import glob
for IN_CSV in sorted(glob.glob(os.path.join(REF_DIR, "refs_candidates*.csv"))):
    suffix = os.path.basename(IN_CSV)[len("refs_candidates"):-4]
    OUT_CSV = os.path.join(REF_DIR, "refs_checked%s.csv" % suffix)
    OUT_TXT = os.path.join(REF_DIR, "refs_abstracts%s.txt" % suffix)
    if os.path.exists(OUT_CSV):
        print("Skipping %s (already checked: %s)" % (os.path.basename(IN_CSV), os.path.basename(OUT_CSV)))
        continue
    print("\nChecking", os.path.basename(IN_CSV))
    run_file(IN_CSV, OUT_CSV, OUT_TXT)
