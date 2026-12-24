"""Fails if any number of the manuscript is stale, undefined, unused or undeclared.

1. generated/ is identical to what make_numbers.py produces from results/.
2. Every macro is defined and used; every citation exists and every reference is cited.
3. Every literal quantity typed in the text is declared in literals.json, and those that come
   from the frozen protocol equal the value in experiments/phase4_config.json.
4. Abstract of at most 250 words, 24 to 34 pages, no undefined references.
"""
import collections
import json
import pathlib
import re

import make_numbers

P = pathlib.Path(__file__).resolve().parent
CFG = json.loads((P.parent / "experiments/phase4_config.json").read_text())
err = []

gen = make_numbers.build()
for k, v in gen.items():
    if (P / "generated" / k).read_text() != v:
        err.append(f"stale: generated/{k}")

src = {q.name: re.sub(r"(?<!\\)%.*", "", q.read_text()) for q in sorted((P / "sections").glob("*.tex"))}
main = re.sub(r"(?<!\\)%.*", "", (P / "main.tex").read_text())
text = "\n".join(src.values()) + gen["hypotheses.tex"]
defined = set(re.findall(r"\\newcommand\{\\(n[A-Z]\w*)\}", gen["numbers.tex"]))
used = set(re.findall(r"\\(n[A-Z][A-Za-z]*)", text))
err += [f"undefined macro {m}" for m in used - defined] + [f"unused macro {m}" for m in defined - used]

bib = set(re.findall(r"^@\w+\{(\w+),", (P / "references.bib").read_text(), re.M))
cites = {c.strip() for g in re.findall(r"\\cite(?:\[(?:[^\[\]]|\[[^\]]*\])*\])?\{([^}]*)\}", text) for c in g.split(",")}
err += [f"missing reference {c}" for c in cites - bib] + [f"uncited reference {c}" for c in bib - cites]

QTY = re.compile(r"(?<![\w.\\])\d+\.\d+(?![\w])|(?<![\w.])\d+(?=\\%)|(?<![\w.])\d+(?=(?:\\\))?~(?:mm|dB)|\^\\circ|(?:\\\))?~?mm/s)")
LIT = json.loads((P / "literals.json").read_text())


def cfg(path):
    x = CFG
    if path.startswith("thresholds."):                      # these keys contain dots
        return float(CFG["thresholds"][path[11:]])
    for k in path.split("."):
        x = x[int(k)] if isinstance(x, list) else x[k]
    return float(x)


for f, t in src.items():
    t = re.sub(r"\\(?:cref|Cref|label|ref|cite(?:\[[^\]]*\])?|includegraphics(?:\[[^\]]*\])?|input)\{[^}]*\}|p\{[\d.]+cm\}|\[\d+[a-z]*ex\]", " ", t)
    seen = collections.Counter(m.group(0) for m in QTY.finditer(t))
    decl = LIT.get(f, {})
    for v, n in seen.items():
        if v not in decl:
            err.append(f"undeclared literal {v} in {f}")
        elif decl[v]["n"] != n:
            err.append(f"{f}: literal {v} appears {n} times, declared {decl[v]['n']}")
    err += [f"{f}: declared literal {v} not found" for v in decl if v not in seen]
    for v, d in decl.items():
        for c in d.get("config", []):
            path, _, scale = c.partition("*")
            if abs(cfg(path) * float(scale or 1) - float(v)) > 1e-9:
                err.append(f"{f}: literal {v} disagrees with protocol {path} = {cfg(path)}")

words = len(re.sub(r"\\begin\{abstract\}|\\end\{abstract\}", "", re.sub(r"\\\(.*?\\\)", " x ", re.sub(r"\\n[A-Z]\w*\{\}", " 0 ", src["abstract.tex"]))).split())
if words > 250:
    err.append(f"abstract has {words} words")
log = P / "main.log"
pages = None
if log.exists():
    L = log.read_text(errors="replace")
    if re.search(r"undefined (references|citations)|Reference `|Citation `", L):
        err.append("undefined references in main.log")
    pages = int(re.search(r"Output written on main\.pdf \((\d+) pages", L).group(1))
    if not 24 <= pages <= 34:
        err.append(f"{pages} pages")

for e in err:
    print("FAIL", e)
if err:
    raise SystemExit(1)
print(f"ok: {len(defined)} macros, {sum(d['n'] for f in LIT.values() for d in f.values())} declared literals, {len(bib)} references, abstract {words} words, {pages} pages")
