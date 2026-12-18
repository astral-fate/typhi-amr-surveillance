"""Verify every cited DOI in manuscript/arxiv/references.bib against Semantic Scholar
(using SEMANTIC_SCHOLAR_API_KEY, strictly <= 1 req/sec) and search for key
S. Typhi gyrB S464F / CLSI ciprofloxacin breakpoint literature.

Outputs:
  results/tables/S31_reference_verification.csv
  results/tables/S32_s2_gyrb_literature.csv
"""
import os
import re
import time

import pandas as pd
import requests

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BIB_PATH = os.path.join(ROOT, "manuscript", "arxiv", "references.bib")
TEX_PATH = os.path.join(ROOT, "manuscript", "arxiv", "main.tex")
TAB = os.path.join(ROOT, "results", "tables")
os.makedirs(TAB, exist_ok=True)

API_KEY = os.environ.get("SEMANTIC_SCHOLAR_API_KEY", "").strip()
if not API_KEY:
    raise RuntimeError("SEMANTIC_SCHOLAR_API_KEY environment variable is not set!")

HEADERS = {"x-api-key": API_KEY, "User-Agent": "typhi-amr-paper-audit/1.0"}
BASE = "https://api.semanticscholar.org/graph/v1"


def s2_get(url, params=None):
    time.sleep(1.15)  # strictly below 1 req/sec rate limit
    for attempt in range(3):
        r = requests.get(url, headers=HEADERS, params=params, timeout=20)
        if r.status_code == 429:
            time.sleep(2.5 * (attempt + 1))
            continue
        return r
    return r


def parse_bib(path):
    txt = open(path, encoding="utf-8").read()
    entries = re.split(r"\n(?=@)", txt.strip())
    out = {}
    for e in entries:
        km = re.match(r"@\w+\{([^,]+),", e)
        if not km:
            continue
        key = km.group(1).strip()
        doi_m = re.search(r"doi\s*=\s*\{([^}]+)\}", e, re.I)
        yr_m = re.search(r"year\s*=\s*\{?(\d{4})\}?", e, re.I)
        tit_m = re.search(r"title\s*=\s*\{(.*?)\},?\s*\n", e, re.I | re.S)
        out[key] = dict(
            key=key,
            doi=doi_m.group(1).strip() if doi_m else "",
            bib_year=int(yr_m.group(1)) if yr_m else None,
            bib_title=re.sub(r"[{}]+|\s+", " ", tit_m.group(1)).strip() if tit_m else "",
        )
    return out


def main():
    tex = open(TEX_PATH, encoding="utf-8").read()
    cited = set()
    for m in re.finditer(r"\\cite\w*\{([^}]+)\}", tex):
        for k in m.group(1).split(","):
            cited.add(k.strip())

    bib = parse_bib(BIB_PATH)
    print(f"Cited keys in main.tex: {len(cited)} (total entries in references.bib: {len(bib)})")

    rows = []
    for key in sorted(cited):
        e = bib.get(key)
        if not e:
            rows.append(dict(key=key, doi="", status="MISSING_IN_BIB", bib_year=None, s2_year=None, citations=None, bib_title="", s2_title=""))
            continue
        doi = e["doi"]
        if not doi:
            rows.append(dict(key=key, doi="", status="NO_DOI", bib_year=e["bib_year"], s2_year=None, citations=None, bib_title=e["bib_title"][:80], s2_title=""))
            continue
        r = s2_get(f"{BASE}/paper/DOI:{doi}", params={"fields": "title,year,venue,citationCount"})
        if r.status_code == 200:
            d = r.json()
            s2_yr = d.get("year")
            s2_tit = d.get("title", "")
            yr_ok = (s2_yr == e["bib_year"]) or (s2_yr is not None and e["bib_year"] is not None and abs(s2_yr - e["bib_year"]) <= 1)
            status = "OK" if yr_ok else f"YEAR_MISMATCH({e['bib_year']}!={s2_yr})"
            rows.append(dict(
                key=key, doi=doi, status=status, bib_year=e["bib_year"], s2_year=s2_yr,
                citations=d.get("citationCount"), bib_title=e["bib_title"][:70], s2_title=s2_tit[:70],
            ))
        else:
            # Fallback check on Crossref if S2 doesn't index the DOI yet (e.g., very recent 2025/2026 EID)
            cr = requests.get(f"https://api.crossref.org/works/{doi}", timeout=15)
            if cr.status_code == 200:
                msg = cr.json().get("message", {})
                cr_tit = (msg.get("title") or [""])[0]
                rows.append(dict(
                    key=key, doi=doi, status=f"OK_CROSSREF_ONLY(S2:{r.status_code})",
                    bib_year=e["bib_year"], s2_year=None, citations=None,
                    bib_title=e["bib_title"][:70], s2_title=cr_tit[:70],
                ))
            else:
                rows.append(dict(
                    key=key, doi=doi, status=f"NOT_FOUND(S2:{r.status_code},CR:{cr.status_code})",
                    bib_year=e["bib_year"], s2_year=None, citations=None,
                    bib_title=e["bib_title"][:70], s2_title="",
                ))
        print(f"  [{rows[-1]['status']}] {key} ({doi})")

    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(TAB, "S31_reference_verification.csv"), index=False)
    bad = df[~df["status"].str.startswith(("OK", "NO_DOI"))]
    print(f"\nReference verification complete: {len(df)} cited, {len(bad)} flagged issues.")
    if len(bad):
        print(bad[["key", "doi", "status", "bib_title", "s2_title"]].to_string(index=False))

    # Search Semantic Scholar for key S. Typhi gyrB S464F & CLSI ciprofloxacin breakpoint literature
    print("\n=== Searching Semantic Scholar for S. Typhi gyrB S464F & CLSI breakpoint literature ===")
    queries = [
        "Salmonella Typhi gyrB S464F ciprofloxacin MIC breakpoint",
        "Salmonella Typhi decreased ciprofloxacin susceptibility CLSI breakpoint",
        "Salmonella Typhi blaNDM carbapenem resistant India",
    ]
    lit_rows = []
    for q in queries:
        r = s2_get(f"{BASE}/paper/search", params={"query": q, "limit": 5, "fields": "title,year,venue,citationCount,externalIds,authors"})
        if r.status_code == 200:
            for p in r.json().get("data", []):
                ext = p.get("externalIds") or {}
                auths = ", ".join(a.get("name", "") for a in (p.get("authors") or [])[:3])
                lit_rows.append(dict(
                    query=q, year=p.get("year"), citations=p.get("citationCount"),
                    doi=ext.get("DOI", ""), authors=auths, venue=p.get("venue", ""), title=p.get("title", ""),
                ))
    ldf = pd.DataFrame(lit_rows).drop_duplicates("title")
    ldf.to_csv(os.path.join(TAB, "S32_s2_gyrb_literature.csv"), index=False)
    print(ldf[["year", "citations", "doi", "authors", "title"]].to_string(index=False))


if __name__ == "__main__":
    main()
