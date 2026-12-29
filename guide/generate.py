#!/usr/bin/env python3
"""Regenerate the numerical guide and Lean explorer, optionally also the reader."""
import argparse
from html import escape
from html.parser import HTMLParser
import json
from pathlib import Path
import re
import sys
from urllib.parse import urlsplit, unquote

GUIDE = Path(__file__).resolve().parent
ROOT = GUIDE.parent
sys.path.insert(0, str(ROOT))
from build import PDF, compiled
from data import data
from notes import BRAND, ICON, INTRO, MODULES, NAV, NOTES, PROJECT, SCOPE, TITLE
from reader import Reader, fingerprint, require

PAGES = ("index.html","letter.html","lean.html")

def wrap(name, content):
    title, summary = {
        "index.html": (BRAND+" · Interactive guide", INTRO),
        "letter.html": (TITLE, "The complete article with linked reading notes and source references."),
        "lean.html": (BRAND+" · Lean proofs", SCOPE),
    }[name]
    nav = []
    for path, label in zip(PAGES, ["Guide","Article","Lean proofs"]):
        active = ' aria-current="page"' if path == name else ""
        nav.append(f'<a href="{path}"{active}>{label}</a>')
    scripts = ["site"] + (["main-data","main"] if name=="index.html" else [])
    js = "\n".join(f'<script defer src="guide/{s}.js"></script>' for s in scripts)
    return f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta name="color-scheme" content="light">
<meta name="author" content="Jan Vorel">
<meta name="referrer" content="no-referrer">
<meta name="description" content="{escape(summary)}">
<meta name="citation_title" content="{escape(TITLE)}">
<meta name="citation_author" content="Vorel, Jan">
<meta name="citation_publication_date" content="2026/12/29">
<title>{escape(title)} · Jan Vorel</title>
<link rel="stylesheet" href="guide/main.css">
{js}
<noscript><style>.requires-js,.reading-tools,.interactive,.copy{{display:none!important}}</style></noscript>
</head>
<body>
<a class="skip" href="#content">Skip to content</a>
<header><div class="wrap mast">
<a href="index.html" class="brand"><svg viewBox="0 0 40 36" width="40" height="36" fill="none" stroke="currentColor" stroke-width="1.6" aria-hidden="true">{ICON}</svg>{BRAND}</a>
<nav aria-label="Main">{"".join(nav)}<a class="pdf" href="{PDF.name}">PDF ↗</a></nav>
</div></header>
{content}
<footer><div class="wrap foot"><div><b>{escape(TITLE)}</b>
<p>Jan Vorel · 29 December 2026</p></div>
<nav aria-label="Files"><a href="{PDF.name}" download="{PDF.name}">Download PDF</a><a href="CITATION.bib">BibTeX</a>
<a href="README.md">Reproduce</a><a href="https://github.com/Evolvion/Faster-Modes">GitHub ↗</a><a href="#content">Top ↑</a></nav></div></footer>
</body></html>
"""

def declarations(source):
    pattern = re.compile(r"^/--\s*((?:(?!-/).)*?)\s*-/\s*\n((theorem|def|structure)\s+([^\s(:]+))", re.M|re.S)
    matches = list(pattern.finditer(source))
    require(len(matches)==len(re.findall(r"^(?:theorem|def|structure) ",source,re.M)),
            "Document each public declaration")
    for item in matches:
        raw = source[item.start(2):]
        code = re.split(r"\n\n(?=/--|private |end |namespace |/-!)",raw,maxsplit=1)[0].strip()
        require("sorry" not in code and "admit" not in code,"Unexpected proof placeholder")
        yield (item[3], item[4], " ".join(item[1].split()), code, 1+source[:item.start(2)].count("\n"))

def explorer():
    base = ROOT/"lean"
    source_list = re.findall(r"^import "+PROJECT+r"\.(\w+)",(base/(PROJECT+".lean")).read_text(),re.M)
    require(set(source_list)==set(MODULES), "Module map disagrees with root imports")
    public, sections, filters = [], [], []
    count = 0
    for num, (mod,(name,section,anchor,scene,description)) in enumerate(MODULES.items(),1):
        path = f"lean/{PROJECT}/{mod}.lean"
        cards = []
        for kind, key, doc, code, line in declarations((ROOT/path).read_text()):
            public.append(key)
            count += int(kind=="theorem")
            label = "Proof" if kind=="theorem" else "Definition"
            cards.append(f"""<details class="declaration" id="{key}">
<summary><span class="tag">{label}</span><span class="dec-title"><code>{escape(key)}</code>
<span>{escape(doc)}</span></span></summary>
<div class="source-bar"><a href="{path}">{mod}.lean · line {line}</a>
<button type="button" class="copy">Copy code</button></div>
<pre tabindex="0"><code>{escape(code)}</code></pre></details>""")
        filters.append(f'<option value="{mod}">{escape(name)}</option>')
        sections.append(f"""<section class="module" data-name="{mod}" id="module-{mod}">
<div class="eyebrow">{num:02d} / {escape(section)}</div><h2>{escape(name)}</h2>
<p>{escape(description)}</p>
<div class="refs"><a href="letter.html#{anchor}">Read the argument ↗</a>
<a href="index.html#{scene}">Try the guide ↗</a><a href="{path}">Source file ↗</a></div>
{"".join(cards)}</section>""")
    require(len(set(public))==len(public), "Duplicate proof anchor")
    for values in NOTES.values():
        require(not values[3] or values[3] in public,"Unknown note link "+values[3])
    return f"""<main class="wrap explore" id="content">
<div class="eyebrow">Lean 4 · Mathlib · {len(MODULES)} modules</div>
<h1>Inside the <em>proofs</em></h1>
<p class="intro">{count} checked theorems from <i>{escape(TITLE)}</i>. Expand any statement to inspect its hypotheses and proof.</p>
<div class="scope"><h2>Scope of verification</h2><p>{escape(SCOPE)}</p>
<details><summary>Rebuild and audit the proofs</summary>
<pre tabindex="0"><code>cd lean
lake exe cache get
lake build
lake env lean -DwarningAsError=true Audit.lean</code></pre>
<p>Lean and Mathlib are pinned to v4.35.0-rc3. The audit checks the project modules and their generated declarations. It allows only <code>propext</code>, <code>Classical.choice</code> and <code>Quot.sound</code>. Counts on this page include public source theorems only.</p>
<div class="refs"><a href="lean/Audit.lean">Audit.lean</a><a href="lean/{PROJECT}.lean">Root module</a><a href="lean/lake-manifest.json">Manifest</a></div>
</details></div>
<div class="proof-tools requires-js">
<label>Find a declaration<input id="search" type="search" placeholder="Search theorem, symbol or hypothesis"></label>
<label>Module<select id="module"><option value="">All modules</option>{"".join(filters)}</select></label>
<button id="expand" type="button" aria-pressed="false">Expand all</button>
<span id="results" role="status"></span></div>
<p id="empty" hidden>No matches. Try a shorter term or choose all modules.</p>
{"".join(sections)}</main>"""

class Links(HTMLParser):
    def __init__(self):
        super().__init__()
        self.ids, self.paths = set(), []
    def handle_starttag(self, tag, attrs):
        d = dict(attrs)
        if "id" in d:
            require(d["id"] not in self.ids,"Duplicate anchor "+d["id"])
            self.ids.add(d["id"])
        for attr in ("href","src"):
            if d.get(attr):
                self.paths.append(d[attr])

def validate(files):
    parsed = {}
    for page in PAGES:
        parsed[page] = Links()
        parsed[page].feed(files[page])
        require("@@" not in files[page],"Missing placeholder")
    for page, reader in parsed.items():
        for path in reader.paths:
            parts = urlsplit(path)
            if parts.scheme in ("https","http","mailto"):
                continue
            key = unquote(parts.path) or page
            require(key in files or (ROOT/key).is_file(), "Missing target "+path)
            if key in parsed and parts.fragment:
                require(unquote(parts.fragment) in parsed[key].ids, page+" has broken link "+path)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="compare generated outputs without writing")
    parser.add_argument("--reader", action="store_true", help="typeset the article and render the plates")
    parser.add_argument("--offline", action="store_true", help="use only cached packages with Tectonic")
    args = parser.parse_args()
    files = {}
    if args.reader:
        with compiled(args.offline) as work:
            r = Reader(work, NOTES, PDF.name)
            body = r.render(TITLE)
            files.update(r.plates)
    else:
        article = (ROOT/"letter.html").read_text()
        require(f'data-digest="{fingerprint()}"' in article, "Article changed. Rebuild with --reader.")
        body = article[article.index('<main class="reader"'):article.index("</main>")+7]
    home = (GUIDE/"main.template").read_text().strip().replace("@@PDF@@",PDF.name)
    nav = "".join(f'<a href="#{tag}">{escape(label)}</a>' for tag,label in NAV)
    files["index.html"] = wrap("index.html",home.replace("@@NAV@@",nav))
    files["letter.html"] = wrap("letter.html",body)
    files["lean.html"] = wrap("lean.html",explorer())
    raw = json.dumps(data(), separators=(",",":"), allow_nan=False)
    files["guide/main-data.js"] = "// Generated by guide/data.py. Numerical illustrations only.\nconst samples = "+raw+";\n"
    validate(files)
    for name,value in files.items():
        path = ROOT/name
        contents = value if isinstance(value,bytes) else value.encode()
        if args.check:
            require(path.read_bytes()==contents, "Stale file "+name)
        else:
            path.write_bytes(contents)
    print(("Verified" if args.check else "Generated"),len(files),"files and checked all local links.")

if __name__ == "__main__":
    main()
