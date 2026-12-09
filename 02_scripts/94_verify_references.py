"""Stage 4: verify every candidate reference against the Crossref REST API.
Reads 05_manuscript/references/candidates.tsv, queries Crossref (query.bibliographic), keeps the best hit whose first
author family name and year match the expectation, and writes references_verified.csv with the DOI and metadata exactly
as Crossref returns them. Nothing is typed from memory: unmatched items are flagged for manual checking.
Run from the project root: python -I 02_scripts/94_verify_references.py"""
import csv, json, re, time, unicodedata, urllib.parse, urllib.request, sys
IN, OUT = "05_manuscript/references/candidates.tsv", "05_manuscript/references/references_verified.csv"
def norm(s):
    s = unicodedata.normalize("NFKD", s or "").encode("ascii", "ignore").decode().lower()
    return "".join(ch for ch in s if ch.isalpha())
def query(q):
    url = "https://api.crossref.org/works?" + urllib.parse.urlencode({"query.bibliographic": q, "rows": 8,
          "select": "DOI,title,author,container-title,issued,published-print,volume,issue,page,article-number,type"})
    req = urllib.request.Request(url, headers={"User-Agent": "reference-check-script/1.0"})
    for attempt in range(4):
        try:
            with urllib.request.urlopen(req, timeout=40) as r: return json.load(r)["message"]["items"]
        except Exception as e:
            time.sleep(2 ** attempt)
    return []
def by_doi(doi):
    req = urllib.request.Request("https://api.crossref.org/works/" + urllib.parse.quote(doi), headers={"User-Agent": "reference-check-script/1.0"})
    for attempt in range(4):
        try:
            with urllib.request.urlopen(req, timeout=40) as r: return [json.load(r)["message"]]
        except Exception:
            time.sleep(2 ** attempt)
    return []
def toks(s): return set(w for w in re.findall(r"[a-z]+", (s or "").lower()) if len(w) > 3)
def year_of(it):
    for k in ("published-print", "issued"):
        dp = (it.get(k) or {}).get("date-parts") or [[None]]
        if dp[0] and dp[0][0]: return dp[0][0]
    return None
rows = list(csv.DictReader(open(IN, encoding="utf-8"), delimiter="\t"))
out = []
for r in rows:
    if r.get("doi") == "NOCROSSREF":
        out.append({"key": r["key"], "section": r["section"], "status": "NOT IN CROSSREF: verify by web search (manual entry)", "authors": "", "n_authors": "",
                    "year": r["year"], "title": r["query"], "journal": "", "volume": "", "issue": "", "pages": "", "doi": "", "type": "",
                    "title_overlap": "", "expected_author": r["author"], "expected_year": r["year"], "query": r["query"]}); continue
    items = by_doi(r["doi"]) if r.get("doi") else query(r["query"] + " " + r["author"] + " " + r["year"])
    best, status = None, "NOT FOUND"
    for it in items:
        au = it.get("author") or []
        fam = norm(au[0].get("family", "")) if au else ""
        yrs = {year_of(it)} | {((it.get("issued") or {}).get("date-parts") or [[None]])[0][0]}
        if fam and (norm(r["author"]) in fam or fam in norm(r["author"])) and any(y and abs(y - int(r["year"])) <= 1 for y in yrs):
            best, status = it, "verified (Crossref)"; break
    if best is None and items: best, status = items[0], "MISMATCH: check manually"
    it = best or {}
    ov = len(toks(r["query"]) & toks((it.get("title") or [""])[0])) / max(1, len(toks(r["query"])))
    if status.startswith("verified") and ov < 0.5 and (it.get("title") or [""])[0]: status = "TITLE MISMATCH: check manually"
    if status.startswith("verified") and it.get("type") != "journal-article": status = "verified (Crossref; type " + str(it.get("type")) + ")"
    au = it.get("author") or []
    out.append({"key": r["key"], "section": r["section"], "status": status,
                "authors": "; ".join(f'{a.get("family","")}, {a.get("given","")}'.strip(", ") for a in au),
                "n_authors": len(au), "year": year_of(it) if it else "", "title": (it.get("title") or [""])[0],
                "journal": (it.get("container-title") or [""])[0], "volume": it.get("volume", ""), "issue": it.get("issue", ""),
                "pages": it.get("page", it.get("article-number", "")), "doi": it.get("DOI", ""), "type": it.get("type", ""), "title_overlap": round(ov, 2),
                "expected_author": r["author"], "expected_year": r["year"], "query": r["query"]})
    print(r["key"], status, out[-1]["doi"], file=sys.stderr)
    time.sleep(0.4)
with open(OUT, "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0].keys())); w.writeheader(); w.writerows(out)
