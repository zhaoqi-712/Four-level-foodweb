"""Format references_verified.csv into Nature-style entries (references_formatted.csv / .md).
Metadata come only from Crossref (94_verify_references.py); the one entry not in Crossref (Holm 1979) was checked by web
search (JSTOR stable 4615733) and is entered manually below with that provenance."""
import csv, html, re
IN = "05_manuscript/references/references_verified.csv"
MANUAL = {"Holm1979": dict(authors="Holm, Sture", year="1979", title="A simple sequentially rejective multiple test procedure",
          journal="Scandinavian Journal of Statistics", volume="6", pages="65-70", doi="",
          status="verified (web search: JSTOR stable 4615733; not registered in Crossref)"),
          "Bluthgen2006": dict(title="Measuring specialization in species interaction networks",
          status="verified (Crossref for authors/journal/volume/article number/DOI; title empty in Crossref, checked on PubMed 16907983)"),
          "GelmanCarlin2014": dict(title="Beyond power calculations: assessing type S (sign) and type M (magnitude) errors",
          status="verified (Crossref; Crossref title lacks the subtitle, full title checked on the journal page)")}
NAMEFIX = {"MU­Ller": "Müller", "Holler": "Höller", "Frund": "Fründ", "Bluthgen": "Blüthgen"}
def clean(s): return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", "", html.unescape(s or ""))).replace("‐", "-").replace("–", "-").replace("( ", "(").replace(" :", ":").strip()
def initials(given):
    parts = re.split(r"[\s]+", given.replace(".", ". ").strip())
    out = []
    for p in parts:
        if not p: continue
        out.append("-".join(q[0] + "." for q in p.split("-") if q))
    return " ".join(out)
def author_str(authors):
    au = [a.split(", ", 1) for a in authors.split("; ") if a]
    au = [[NAMEFIX.get(a[0], a[0])] + a[1:] for a in au]
    au = [["Vázquez", a[1] + " P."] if a[0].startswith("P. V") else a for a in au]
    au = [[("van " + a[0]), a[1][:-3].strip()] if len(a) > 1 and a[1].endswith(".van") else a for a in au]
    fmt = [f"{clean(a[0])}, {initials(clean(a[1]))}" if len(a) > 1 else clean(a[0]) for a in au]
    if len(fmt) > 5: return fmt[0] + " et al."
    return fmt[0] if len(fmt) == 1 else ", ".join(fmt[:-1]) + " & " + fmt[-1]
rows = list(csv.DictReader(open(IN, encoding="utf-8")))
out = []
for r in rows:
    if r["key"] in MANUAL: r.update(MANUAL[r["key"]])
    title = clean(r["title"]).replace("REVIEW: ", "")
    if title.isupper() or (title.split(" ")[0].isupper() and len(title.split(" ")[0]) > 4):
        w = title.split(" "); title = " ".join([w[0].capitalize()] + [x if not x.isupper() else x.lower() for x in w[1:]])
    if r["key"] == "HoltLawton1994": title = "The ecological consequences of shared natural enemies"
    title = title.replace("(H ill", "(Hill").replace("p -Values", "p-Values").replace("?.", "?").replace("brms: An R", "brms: an R")
    pages = clean(r["pages"]).replace("-", "\u2013")
    entry = f'{author_str(r["authors"])} {title}{"" if title.endswith("?") else "."} {clean(r["journal"])} {r["volume"]}{", " + pages if pages else ""} ({r["year"]}).'
    if r["doi"]: entry += f' https://doi.org/{r["doi"]}'
    out.append({"key": r["key"], "status": r["status"], "entry": entry})
with open("05_manuscript/references/references_formatted.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=["key", "status", "entry"]); w.writeheader(); w.writerows(out)
print(len(out), "entries;", sum(o["status"].startswith("verified") for o in out), "verified")
