"""Build the reflowable article and keep numbering tied to the TeX run."""
from hashlib import sha256
from html import escape
from io import BytesIO
from pathlib import Path
import re
import subprocess

HERE = Path(__file__).resolve().parent
PAPER = HERE.parent / "paper"
LABEL = r"\\label\{([^}]+)\}"
CLAIMS = "theorem|proposition|lemma|corollary|assumption"
BLOCK = re.compile(
    r"\\begin\{(figure|table|equation|align\*?|gather\*)\}.*?\\end\{\1\}|"
    r"\\\[.*?\\\]|\\(?:sub)?section\{[^{}]*\}(?:\s*\\label\{[^}]+\})?|"
    r"\\paragraph\{[^{}]*\}|\\appendix|\\item\b|"
    rf"\\begin\{{(?:{CLAIMS}|proof)\}}(?:\[[^\]]+\])?(?:\s*\\label\{{[^}}]+\}})?|"
    rf"\\(?:begin|end)\{{(?:itemize|enumerate)\}}|\\end\{{(?:{CLAIMS}|proof)\}}", re.S)

def require(condition, why):
    if not condition:
        raise ValueError(why)

def slug(label):
    return label.replace(":", "-")

def fingerprint():
    digest = sha256()
    for path in sorted([*PAPER.glob("*.tex"), *PAPER.glob("*.bib"), *PAPER.glob("*.pdf"),
                        HERE / "reader.py", HERE / "notes.py"]):
        digest.update(path.name.encode() + b"\0" + path.read_bytes())
    return digest.hexdigest()

def flatten(file):
    raw = file.read_text(encoding="utf-8")
    def insert(m):
        return "\n" if m[1] == "style" else "\n"+flatten(PAPER/(m[1]+".tex"))+"\n"
    return re.sub(r"\\input\{([\w-]+)\}", insert, raw)

def render_figure(path):
    import pypdfium2
    with pypdfium2.PdfDocument(path) as pdf:
        require(len(pdf) == 1, "Expected a single plate")
        buf = BytesIO()
        pdf[0].render(scale=3.25).to_pil().convert("RGB").save(buf, "PNG", optimize=True)
        return buf.getvalue()

class Reader:
    def __init__(self, work, notes, pdf):
        self.pdf, self.notes = pdf, notes
        self.tex = flatten(PAPER / "article.tex")
        self.aux = (work/"article.aux").read_text()
        self.bbl = (work/"article.bbl").read_text()
        self.labels = {k: (n, p) for k,n,p in re.findall(
            r"\\newlabel\{([^}]+:[^}]+)\}\{\{([^{}]*)\}\{(\d+)\}", self.aux)}
        self.citations = dict(re.findall(r"\\bibcite\{([^}]+)\}\{\{(\d+)\}", self.aux))
        self.plates, self.visited = {}, set()
        self.units, self.links, self.menu, self.parts = [], [], [], []
        self.sec = self.sub = self.equations = self.claims = 0
        self.appendix = False

    def link(self, html):
        self.links.append(html)
        return f"ZZLINK{len(self.links)-1}ZZ"

    def cite(self, m):
        ns = [self.citations[k.strip()] for k in m[2].split(",")]
        items = [f'<a href="#ref-{n}">{n}</a>' for n in ns]
        if m[1]:
            items.append(escape(m[1].replace("~", " ").replace("--", "–")))
        return self.link("[" + ", ".join(items) + "]")

    def unit(self, src):
        src = re.sub(LABEL, "", src)
        src = re.sub(r"\\eqref\{([^}]+)\}", r"(\\ref{\1})", src)
        src = re.sub(r"\\ref\{([^}]+)\}", lambda m: self.link(
            f'<a href="#{slug(m[1])}">{self.labels[m[1]][0]}</a>'), src)
        src = re.sub(r"\\cite(?:\[([^\]]+)\])?\{([^}]+)\}", self.cite, src)
        src = re.sub(r"\\rm\s+(\w+)", r"\\mathrm{\1}", src)
        src = re.sub(r"\\\\\[[\d.-]+pt\]", r"\\\\", src)
        src = src.replace(r"\notag", "").replace(r"\small", "")
        src = src.replace("{align}", "{align*}")
        src = src.replace(r"\newblock", " ").strip()
        if not src:
            return ""
        self.units.append(src)
        return f"ZZUNIT{len(self.units)-1}ZZ"

    def mathml(self, html):
        definitions = "\n".join(l for l in (PAPER/"style.tex").read_text().splitlines()
            if l.startswith(r"\newcommand"))
        src = definitions+"\n\\begin{document}\n"+"\n\nZZBREAKZZ\n\n".join(self.units)
        proc = subprocess.run(["pandoc","-f","latex","-t","html5","--math-method=mathml","--wrap=none"],
            input=src+"\n\\end{document}", text=True, capture_output=True, check=True)
        require(not proc.stderr, proc.stderr[:1500])
        fields = proc.stdout.strip().split("<p>ZZBREAKZZ</p>")
        require(len(fields) == len(self.units), "Lost a typesetting field")
        result = []
        for field, raw in zip(fields, self.units):
            txt = field.strip()
            require(txt.startswith("<p>") and txt.endswith("</p>") and txt.count("<p>")==1,
                    f"Unexpected layout in {raw[:160]} got {txt[:140]}")
            require(txt.count('<math display="inline"') == raw.count("$")//2, "Inline maths "+raw[:150])
            display = raw.startswith((r"\begin{equation}",r"\begin{align*}",r"\begin{gather*}",r"\["))
            require(txt.count('<math display="block"') == int(display), "Display maths "+raw[:150])
            require('class="math ' not in txt and "data-reference=" not in txt, "Unconverted "+raw)
            txt = txt[3:-4].replace("<mtable>", '<mtable displaystyle="true">')
            txt = re.sub(r"ZZLINK(\d+)ZZ",lambda m:self.links[int(m[1])], txt)
            result.append(txt)
        return re.sub(r"ZZUNIT(\d+)ZZ", lambda m:result[int(m[1])], html)

    def mark(self, key, label, title=""):
        self.visited.add(key)
        page = self.labels[key][1]
        tag = slug(key)
        self.menu.append((tag, label, title, page))
        return f'id="{tag}" data-page="{page}"'

    def note(self, key):
        if key not in self.notes:
            return ""
        title, note, scene, proof, check = self.notes[key]
        links = [(f"{self.pdf}#page={self.labels[key][1]}","PDF p. "+self.labels[key][1])]
        if scene:
            links.append(("index.html#"+scene, "Interactive guide"))
        if proof:
            links.append(("lean.html#"+proof, "Lean proof"))
        if check:
            links.append((f"checks/{check}.py","Calculation"))
        items = "".join(f'<a href="{url}">{txt} ↗</a>' for url,txt in links)
        return (f'<details class="note"><summary>Reading note · {escape(title)}</summary>'
                f'<p>{escape(note)}</p><div class="refs">{items}</div></details>')

    def display(self, text):
        tags, numbers = [], []
        for key in re.findall(LABEL, text):
            num, page = self.labels[key]
            self.equations += 1
            require(int(num)==self.equations, f"Unexpected equation {num}")
            tags.append(f'<span {self.mark(key,"Equation ("+num+")")} class="anchor"></span>')
            numbers.append(f'<a href="{self.pdf}#page={page}" title="PDF p. {page}">({num})</a>')
        return ('<div class="display">'+"".join(tags)+'<div class="scrollable" tabindex="0" '
                'role="group" aria-label="Displayed formula">'+self.unit(text)+'</div>'
                '<div class="numbers">'+"".join(numbers)+'</div></div>'+
                "".join(self.note(k) for k in re.findall(LABEL,text)))

    def table(self, text, label):
        raw = text.split(r"\begin{tabular}",1)[1].split("\n",1)[1].split(r"\end{tabular}")[0]
        raw = re.sub(r"\\cmidrule(?:\([lr]+\))?\{[^}]+\}", "", raw)
        raw = re.sub(r"\\(?:toprule|bottomrule|addlinespace)", "", raw)
        head, body = raw.split(r"\midrule")
        output = [f'<div class="scrollable" tabindex="0"><table aria-label="{label}">']
        for section, cell, lines in [("thead","th",head),("tbody","td",body)]:
            output.append(f"<{section}>")
            for row in lines.split(r"\\"):
                if not row.strip():
                    continue
                output.append("<tr>")
                for col in row.split("&"):
                    span = re.fullmatch(r"\\multicolumn\{(\d+)\}\{c\}\{(.*)\}", col.strip())
                    attr = f' colspan="{span[1]}"' if span else ""
                    output.append(f"<{cell}{attr}>"+self.unit(span[2] if span else col)+f"</{cell}>")
                output.append("</tr>")
            output.append(f"</{section}>")
        return "".join(output)+"</table></div>"

    def plate(self, text):
        key = re.search(LABEL,text)[1]
        table = text.startswith(r"\begin{table}")
        label = ("Table " if table else "Figure ") + self.labels[key][0]
        caption = re.search(r"\\caption\{(.*?)\}\s*\\label",text,re.S)[1]
        if table:
            content = self.table(text,label)
        else:
            name = re.search(r"\\includegraphics\[[^\]]+\]\{(\w+)\.pdf\}",text)[1]
            plate = render_figure(PAPER/(name+".pdf"))
            self.plates[f"guide/{name}.png"] = plate
            width, height = (int.from_bytes(plate[n:n+4], "big") for n in (16,20))
            alt = self.notes.get(key,(label,))[0]
            content = f'<a href="paper/{name}.pdf"><img src="guide/{name}.png" alt="{escape(alt)}" width="{width}" height="{height}" loading="lazy"></a>'
        return (f'<figure {self.mark(key,label)}>{content}<figcaption><b>{label}.</b> '
                f'{self.unit(caption)}</figcaption></figure>{self.note(key)}')

    def heading(self, text):
        main = text.startswith(r"\section")
        title = " ".join(re.search(r"\{([^{}]+)\}", text)[1].split()).replace("--","–")
        if main:
            self.sec += 1
            self.sub = 0
        else:
            self.sub += 1
        sec = chr(64+self.sec) if self.appendix else str(self.sec)
        num = sec if main else f"{sec}.{self.sub}"
        label = re.search(LABEL,text)
        if label:
            require(self.labels[label[1]][0] == num, "Section numbering "+text)
            attrs = self.mark(label[1], "§"+num, title)
        else:
            key = "sec-"+num.replace(".", "-")
            self.menu.append((key, "§"+num, title, ""))
            attrs = f'id="{key}"'
        tag = "h2" if main else "h3"
        return f'<{tag} {attrs}><span>{num}</span> {escape(title)}</{tag}>'+(self.note(label[1]) if label else "")

    def bibliography(self):
        # REVTeX adds style macros around each bibliographic field. Preserve
        # the reference order, hyperlinks and punctuation from the PDF build.
        entries = re.findall(
            r"\\bibitem\s*\[.*?\]\{([^}]+)\}%?\s*\\BibitemOpen\s*"
            r"(.*?)\\BibitemShut\s*\{(\w+)\}", self.bbl, re.S)
        require(len(entries) == len(self.citations), "Bibliography count")
        out = ['<h2 id="references">References</h2><ol class="bibliography">']
        for pos, (key, raw, stop) in enumerate(entries, 1):
            require(str(pos) == self.citations[key], "Reference order "+key)
            raw = " ".join(raw.split())
            raw = re.sub(r"\\(?:bibinfo|bibfield|href@noop)\s*\{[^{}]*\}\s*", "", raw)
            raw = re.sub(r"\\(?:bibfnamefont|bibnamefont|natexlab)\s*", "", raw)
            if stop == "NoStop":
                raw += "."
            out.append(f'<li value="{pos}" id="ref-{pos}">{self.unit(raw)}</li>')
        return "\n".join(out)+"</ol>"

    def body(self):
        abstract, body = self.tex.split(r"\begin{abstract}",1)[1].split(r"\end{abstract}",1)
        body = body.split(r"\pdfbookmark",1)[0].replace(r"\clearpage","").replace(r"\maketitle","")
        # Strip only the counter setup around the appendix and the float
        # width markers. The numbered displays use the actual two-column source.
        body = re.sub(r"\\edef\\lastmain.*?\\makeatother", r"\\appendix", body, flags=re.S)
        body = body.replace(r"\paragraph*{", r"\paragraph{")
        for tag in ("figure", "table"):
            body = body.replace("{"+tag+"*}", "{"+tag+"}")
        parts = [f'<div class="abstract" id="abstract"><h2>Abstract</h2><p>{self.unit(abstract)}</p></div>']
        current = None
        def prose(raw):
            for para in re.split(r"\n\s*\n", raw.strip()):
                if para:
                    parts.append(f'<p>{self.unit(para)}</p>')
        start = 0
        for match in BLOCK.finditer(body):
            prose(body[start:match.start()])
            text = match[0]
            start = match.end()
            if text == r"\appendix":
                self.appendix = True
                self.sec = 0
            elif text.startswith((r"\section",r"\subsection")):
                parts.append(self.heading(text))
            elif text.startswith(r"\paragraph"):
                parts.append("<h4>"+self.unit(text[11:-1])+"</h4>")
            elif text.startswith((r"\begin{figure}",r"\begin{table}")):
                parts.append(self.plate(text))
            elif text.startswith((r"\[",r"\begin{align",r"\begin{equation",r"\begin{gather")):
                parts.append(self.display(text))
            elif text == r"\item":
                if not parts[-1] in ("<ul>","<ol>"):
                    parts.append("</li>")
                parts.append("<li>")
            elif "itemize" in text or "enumerate" in text:
                tag = "ul" if "itemize" in text else "ol"
                parts.append(f"<{tag}>" if text.startswith(r"\begin") else f"</li></{tag}>")
            elif text.startswith(r"\begin{proof}"):
                title = text.split("[",1)[1][:-1] if "[" in text else "Proof"
                parts.append(f'<div class="proof"><h4>{self.unit(title)}</h4>')
            elif text == r"\end{proof}":
                parts.append("</div>")
            elif text.startswith(r"\begin"):
                kind = re.search(r"\{(\w+)\}",text)[1].capitalize()
                which = re.search(LABEL,text)[1]
                current = which
                num, page = self.labels[which]
                title = re.search(r"\[([^\]]+)\]",text)
                label = f"{kind} {num}"
                desc = title[1] if title else ""
                self.claims += 1
                attrs = self.mark(which,label,desc)
                parts.append(f'<section class="claim" {attrs}><h4><a href="{self.pdf}#page={page}">'
                             f'{label}</a> {self.unit(desc)}</h4>')
            else:
                require(current, "Unpaired theorem close")
                parts.append("</section>"+self.note(current))
                current = None
        prose(body[start:])
        parts.append(self.bibliography())
        require(self.visited == set(self.labels), "Missing labels "+str(set(self.labels)^self.visited))
        require(set(self.notes) <= self.visited, "Unknown notes "+str(set(self.notes)-self.visited))
        result = self.mathml("\n".join(parts))
        require("ZZLINK" not in result and "ZZUNIT" not in result, "Unresolved placeholder")
        return result

    def render(self, title):
        body = self.body()
        toc = ['<a href="#abstract">Abstract</a>']
        choices = ['<option value="">Jump to a result or equation</option>']
        for tag, label, name, page in self.menu:
            if label.startswith("§") and "." not in label:
                toc.append(f'<a href="#{tag}"><span>{label[1:]}</span> {escape(name)}</a>')
            caption = label+(" · "+name if name else "")+(" · p. "+page if page else "")
            choices.append(f'<option value="{tag}">{escape(caption)}</option>')
        toc.append('<a href="#references">References</a>')
        return f"""<main class="reader" id="content" data-digest="{fingerprint()}">
<aside class="contents"><a href="#content" class="eyebrow">Contents ↑</a>
<nav aria-label="Article sections">{"".join(toc)}</nav></aside>
<article class="manuscript">
<div class="eyebrow">Annotated article</div><h1>{escape(title)}</h1>
<p class="byline">Jan Vorel · 29 December 2026 · <a href="{self.pdf}">Typeset PDF ↗</a></p>
<div class="reading-tools">
<select id="jump" aria-label="Jump to a result or equation">{"".join(choices)}</select>
<button id="notes" type="button" aria-pressed="false">Show all notes</button>
</div>
<p class="small">{self.equations} numbered equations · {len(self.notes)} reading notes ·
<a href="#references">{len(self.citations)} references</a>. Wide formulas and tables scroll horizontally.</p>
{body}
</article></main>"""
