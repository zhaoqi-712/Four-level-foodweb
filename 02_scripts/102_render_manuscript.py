"""Stage 6: render the manuscript.
Input : 05_manuscript/manuscript_source.md  (numbers as {{E:<evidence_id>}}, {{M:<number_key>}} or {{N:N####}};
        citations as [@Key; @Key2])
        06_registry/number_registry.csv, 05_manuscript/references/references_formatted.csv
Output: 05_manuscript/manuscript.md            numbers as {{N####}} placeholders, citations numbered, reference list appended
        05_manuscript/manuscript_rendered.md   placeholders replaced by the registered display values
        05_manuscript/number_usage.csv         every number ID used, with its section (read back by 95_registry.R)
        05_manuscript/manuscript_checks.txt    word counts, reference count, [CHECK] items, unresolved keys
Run from the project root: python -I 02_scripts/102_render_manuscript.py"""
import csv, re, sys
SRC, REG, REFS = "05_manuscript/manuscript_source.md", "06_registry/number_registry.csv", "05_manuscript/references/references_formatted.csv"
src = open(SRC, encoding="utf-8").read()
reg = list(csv.DictReader(open(REG, encoding="utf-8")))
by_cell = {r["source_cell"]: r for r in reg}
by_id = {r["number_id"]: r for r in reg}
def resolve(kind, key):
    if kind == "N": return by_id.get(key)
    if kind == "E": return by_cell.get(f"T_stage3_evidence.csv!{key}!display")
    if kind == "M": return by_cell.get(f"T_manuscript_numbers.csv!{key}!display")
    return None
problems, usage = [], []
section = "Title"
def sub_numbers(text, render):
    out, sec = [], "Title"
    for line in text.split("\n"):
        if line.startswith("#"): sec = line.lstrip("# ").strip()
        def rep(m):
            r = resolve(m.group(1), m.group(2))
            if r is None:
                problems.append(f"unresolved {m.group(0)}"); return m.group(0)
            if not render: usage.append((r["number_id"], sec, r["value_display"]))
            return re.sub(r"(?<![\w])-(?=[0-9.])", "−", r["value_display"]) if render else "{{" + r["number_id"] + "}}"
        out.append(re.sub(r"\{\{([ENM]):([^}]+)\}\}", rep, line))
    return "\n".join(out)
# citations: numbered in order of first appearance
refs = {r["key"]: r for r in csv.DictReader(open(REFS, encoding="utf-8"))}
order = []
for m in re.finditer(r"\[(@[^\]]+)\]", src):
    for k in re.findall(r"@([A-Za-z0-9_]+)", m.group(1)):
        if k not in refs: problems.append(f"unknown reference key {k}")
        elif k not in order: order.append(k)
num = {k: i + 1 for i, k in enumerate(order)}
def collapse(ns):
    ns = sorted(set(ns)); out, i = [], 0
    while i < len(ns):
        j = i
        while j + 1 < len(ns) and ns[j + 1] == ns[j] + 1: j += 1
        out.append(f"{ns[i]}–{ns[j]}" if j - i >= 2 else ", ".join(str(x) for x in ns[i:j + 1])); i = j + 1
    return ", ".join(out)
def cite(m):
    ks = [k for k in re.findall(r"@([A-Za-z0-9_]+)", m.group(1)) if k in num]
    return "[" + collapse([num[k] for k in ks]) + "]"
body = re.sub(r"\[(@[^\]]+)\]", cite, src)
reflist = "\n## References\n\n" + "\n".join(f"{num[k]}. {refs[k]['entry']}" for k in order) + "\n"
# put the reference list before the figure legends (Nature order: Methods, statements, references, legends)
cut = body.find("## Figure legends")
body = body[:cut] + reflist.lstrip("\n") + "\n" + body[cut:] if cut >= 0 else body + reflist
open("05_manuscript/manuscript.md", "w", encoding="utf-8").write(sub_numbers(body, render=False))
open("05_manuscript/manuscript_rendered.md", "w", encoding="utf-8").write(sub_numbers(body, render=True))
with open("05_manuscript/number_usage.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f); w.writerow(["number_id", "section", "value_display"])
    seen = set()
    for u in usage:
        if (u[0], u[1]) not in seen: w.writerow(u); seen.add((u[0], u[1]))
# checks
def words(sec_from, sec_to):
    rendered = sub_numbers(body, render=True)
    a = rendered.find(sec_from); b = rendered.find(sec_to, a + 1)
    seg = re.sub(r"\[[0-9,–\s]+\]", "", rendered[a + len(sec_from):b])
    seg = re.sub(r"^#.*$", "", seg, flags=re.M)
    return len(re.findall(r"\S+", seg))
checks = [f"abstract words: {words('## Abstract', '## Introduction')} (journal: 150–250)",
          f"main text words (Introduction–Discussion): {words('## Introduction', '## Methods')} (journal: ~5000, Methods excluded)",
          f"Methods words: {words('## Methods', '## Data availability')}",
          f"references cited: {len(order)} (journal: ~70)",
          f"distinct numbers used: {len(set(u[0] for u in usage))}",
          "[CHECK] items: " + str(src.count("[CHECK"))]
checks += ["  " + c.strip() for c in re.findall(r"\[CHECK:[^\]]*\]", src)]
checks += problems or ["no unresolved keys"]
open("05_manuscript/manuscript_checks.txt", "w", encoding="utf-8").write("\n".join(checks) + "\n")
print("\n".join(checks))
if problems: sys.exit(1)
