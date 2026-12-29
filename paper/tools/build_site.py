#!/usr/bin/env python3
"""Build the reading versions of the paper for the project page.

    python3 tools/build_site.py VERSION        # e.g. 2026-12-28.1; run from paper/
    python3 tools/build_site.py --stamp FILE   # record the SHA-256 of the English source in a translation

Writes build/VERSION/ and build/latest/ with
  en.html, ja.html   pandoc + MathJax (CDN), one file each, readable at phone width
  main.pdf           the pdfLaTeX build (make)
  main-ja.pdf        the Japanese translation, built with LuaLaTeX (luatexja, Noto CJK JP)
  manifest.json      {version, date, commit, sections:[{id, title, words, todo, ja, partial}]}
  CHANGELOG.md       copy of paper/CHANGELOG.md

Japanese: ja/sections/NAME.tex is a direct translation of sections/NAME.tex. Its first line
'% source-sha256: ...' records the English source it was made from; if the English file has changed
since, the section is reported as 旧版 (and the old translation is still used). Sections without a
translation fall back to the English text. Text taken over from the earlier papers (legacy/) is not
translated yet; such sections are marked partial.
"""
import datetime, hashlib, json, os, re, shutil, subprocess, sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(ROOT)

CSS = """
.tikz{margin:1em 0;text-align:center}
.tikz svg{max-width:100%;height:auto}
.tikz{overflow-x:auto;cursor:zoom-in}
.tikz.zoom{cursor:zoom-out}
.tikz.zoom svg{max-width:none;width:760px}
.tikz-hint{font-size:.8em;color:#777;text-align:center;margin-top:-.6em}
body{max-width:46rem;margin:0 auto;padding:0 1rem 4rem;font:16px/1.65 -apple-system,BlinkMacSystemFont,"Hiragino Sans","Noto Sans JP",sans-serif;color:#1d1d1f;background:#fff;overflow-wrap:anywhere}
@media (prefers-color-scheme:dark){body{color:#e8e8ea;background:#151517}a{color:#8ab4ff}}
header#title-block-header{margin:1.5rem 0}
h1.title{font-size:1.45rem;line-height:1.3}
h1{font-size:1.3rem;margin-top:2.2rem}h2{font-size:1.1rem}h3{font-size:1rem}
.math.display{display:block;max-width:100%}
/* Inline formulas are never clipped: a scrolling box cuts off their superscripts and fractions. */
mjx-container:not([display]){white-space:nowrap;position:relative}
mjx-assistive-mml{max-width:100%!important}
mjx-container.wide{display:inline-block;max-width:100%;overflow-x:auto;overflow-y:hidden;padding:.3em 0;vertical-align:middle}
/* A long display formula scrolls sideways; the padding keeps its top and bottom visible. */
mjx-container[display]{display:block;max-width:100%;overflow-x:auto;overflow-y:hidden;padding:.35em 0}
/* Japanese: more leading, upright type (Japanese has no italics), formulas scaled to the kana. */
html[lang=ja] body{line-height:1.8;letter-spacing:.02em;font-size:16px}
html[lang=ja] em{font-style:normal}
html[lang=ja] mjx-container{font-size:96%!important}
html[lang=ja] td,html[lang=ja] th{line-height:1.6}
table{display:block;overflow-x:auto;max-width:100%;border-collapse:collapse;font-size:.9em}
td,th{padding:.2rem .5rem;vertical-align:top;border-bottom:1px solid #8884}
pre,code{white-space:pre-wrap}
img,svg{max-width:100%}
.proof{margin:.5rem 0 1rem}
.versionbar{font-size:.85rem;color:#888;margin-top:1rem}
"""

NAMES_JA = {"Theorem": "定理", "Lemma": "補題", "Proposition": "命題", "Corollary": "系",
            "Definition": "定義", "Computational fact": "計算による事実", "Example": "例", "Remark": "注意"}


def sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def stamp(ja_file):
    src = sha(ja_file.replace("ja/", "", 1))
    lines = open(ja_file, encoding="utf-8").read().split("\n")
    lines = [l for l in lines if not l.startswith("% source-sha256:")]
    open(ja_file, "w", encoding="utf-8").write("% source-sha256: " + src + "\n" + "\n".join(lines))


def recorded_sha(ja_path):
    first = open(ja_path, encoding="utf-8").readline()
    m = re.match(r"% source-sha256: ([0-9a-f]{64})", first)
    return m.group(1) if m else None


def section_inputs(main):
    return re.findall(r"\\input\{sections/([^}]+)\}", main)


def ja_path(rel):
    """ja/<rel>.tex if a translation exists, else None."""
    p = "ja/%s.tex" % rel
    return p if os.path.exists(p) else None


def flatten_en(text):
    def sub(m):
        return flatten_en(open(m.group(1) + ".tex", encoding="utf-8").read())
    return re.sub(r"\\input\{((?:sections|legacy)/[^}]+)\}", sub, text)


def flatten_ja(text):
    """Expand \\input{sections/..} and \\input{legacy/..} recursively, using translations where they exist.
    A translation may itself write \\input{legacy/..}; that is expanded the same way."""
    def sub(m):
        rel = m.group(1)
        if rel.startswith("ja/"):
            rel = rel[3:]
        p = ja_path(rel) or rel + ".tex"
        return flatten_ja(open(p, encoding="utf-8").read())
    return re.sub(r"\\input\{((?:ja/)?(?:sections|legacy)/[^}]+)\}", sub, text)


def bib_labels():
    """cite key -> printed label, from references.tex (\\legacybibitem{label}{key}{text} and \\bibitem[label]{key})."""
    t = open("references.tex", encoding="utf-8").read()
    lab = {k: l for l, k in re.findall(r"\\legacybibitem\{([^}]*)\}\{([^}]*)\}", t)}
    lab.update({k: l for l, k in re.findall(r"\\bibitem\[([^\]]*)\]\{([^}]*)\}", t)})
    return lab


FIGS = {}
EN_FIGS = []


def aux_labels():
    """label -> printed number, from main.aux (the first balanced group of each \\newlabel, braces removed)."""
    def group(t, k):
        depth = 0
        for n in range(k, len(t)):
            depth += {"{": 1, "}": -1}.get(t[n], 0)
            if depth == 0:
                return t[k + 1:n], n + 1
        return "", len(t)
    out = {}
    for line in open("main.aux", encoding="utf-8"):
        m = re.match(r"\\newlabel\{([^}]*)\}", line)
        if not m:
            continue
        outer, _ = group(line, m.end())
        first, _ = group(outer, 0) if outer.startswith("{") else (outer, 0)
        out[m.group(1)] = first.replace("{", "").replace("}", "")
    return out


def tikz_svg(body, ja):
    """Render one tikzpicture to an inline SVG (pandoc cannot); cached by content in build/fig/."""
    refs = aux_labels()
    labs = bib_labels()
    body = re.sub(r"\\cite\{([^}]*)\}", lambda m: "{[" + "; ".join(labs.get(k.strip(), k.strip()) for k in m.group(1).split(",")) + "]}", body)
    body = re.sub(r"\\eqref\{([^}]*)\}", lambda m: "{(" + refs.get(m.group(1), "?") + ")}", body)
    body = re.sub(r"\\ref\{([^}]*)\}", lambda m: "{" + refs.get(m.group(1), "?") + "}", body)
    font = ""
    doc = ("\\documentclass{article}\n\\usepackage{amsmath,amssymb,tikz}\n\\usepackage[active,tightpage]{preview}\n\\PreviewEnvironment{tikzpicture}\n\\setlength\\PreviewBorder{3pt}\n" + font +
           "\\usetikzlibrary{arrows.meta}\n" + open("tools/fig-macros.tex", encoding="utf-8").read() +
           "\\begin{document}\n" + body + "\n\\end{document}\n")
    h = hashlib.sha256(doc.encode()).hexdigest()[:16]
    d = os.path.join("build", "fig")
    os.makedirs(d, exist_ok=True)
    svg = os.path.join(d, h + ".svg")
    if not os.path.exists(svg):
        open(os.path.join(d, h + ".tex"), "w", encoding="utf-8").write(doc)
        r = subprocess.run(["pdflatex", "-interaction=nonstopmode", "-halt-on-error", h + ".tex"], cwd=d, capture_output=True, text=True)
        if r.returncode:
            sys.exit("figure %s failed to compile:\n%s" % (h, r.stdout[-2000:]))
        subprocess.run(["pdftocairo", "-svg", h + ".pdf", h + ".svg"], cwd=d, check=True)
    t = open(svg, encoding="utf-8").read()
    t = t[t.index("<svg"):]
    t = re.sub(r'id="([^"]+)"', lambda m: 'id="f%s-%s"' % (h, m.group(1)), t)
    t = re.sub(r'(xlink:href|href)="#([^"]+)"', lambda m: '%s="#f%s-%s"' % (m.group(1), h, m.group(2)), t)
    t = re.sub(r"url\(#([^)]+)\)", lambda m: "url(#f%s-%s)" % (h, m.group(1)), t)
    return '<div class="tikz">' + t + "</div>"


def html_prep(text, ja=False):
    """pandoc drops the labels of \\cite and \\bibitem in HTML, and TikZ pictures; write them out."""
    # The Japanese version reuses the English pictures, in the same order: LuaTeX here cannot load a Japanese font.
    seq = []
    def fig(m):
        if ja:
            key = EN_FIGS[len(seq)]
        else:
            key = "TIKZFIG%dX" % len(FIGS)
            FIGS[key] = tikz_svg(m.group(0), False)
            EN_FIGS.append(key)
        seq.append(key)
        return "\n\n" + key + "\n\n"
    text = re.sub(r"\\begin\{tikzpicture\}.*?\\end\{tikzpicture\}", fig, text, flags=re.S)
    # \lbl (a label of the list, breakable after each dot) is defined with \makeatletter, which pandoc cannot read.
    def pre(m):
        t = open(m.group(1) + ".tex", encoding="utf-8").read()
        return re.sub(r"\\makeatletter.*?\\makeatother\n", "", t, flags=re.S)
    text = re.sub(r"\\input\{((?:ja/)?preamble(?:-ja)?)\}", lambda m: pre(m), text)
    text = re.sub(r"\\lbl\{([^}]*)\}", r"\\texttt{\1}", text)
    # The switch between the submitted and the public author block (main.tex) uses \ifdefined, on which pandoc
    # recurses without end; the pages always show the public version.
    text = re.sub(r"\\ifdefined\\finalversion.*?\n", "", text)
    text = re.sub(r"\\ifdefined\\submissionversion.*?\n", r"\\author{roiban1344}\n", text)
    text = text.replace(r"\date{\ifdraft Draft, \fi\today}", r"\date{Draft, \today}")
    lab = bib_labels()
    text = re.sub(r"\\input\{references\}", lambda m: open("references.tex", encoding="utf-8").read(), text)
    text = text.replace(r"\recordauthor", "roiban1344")  # the pages show the public version
    def cite(m):
        keys = [lab.get(k.strip(), k.strip()) for k in m.group(2).split(",")]
        loc = m.group(1)
        return "[" + "; ".join(keys) + (", " + loc if loc else "") + "]"
    text = re.sub(r"\\cite(?:\[([^\]]*)\])?\{([^}]*)\}", cite, text)
    text = re.sub(r"\\begin\{thebibliography\}\{[^}]*\}", r"\\section*{References}", text)
    text = text.replace(r"\end{thebibliography}", "")
    text = re.sub(r"\\legacybibitem\{([^}]*)\}\{[^}]*\}\{", r"\n\n[\1] {", text)
    text = re.sub(r"\\bibitem\[([^\]]*)\]\{[^}]*\}", r"\n\n[\1] ", text)
    return text


def check_pandoc():
    v = subprocess.run(["pandoc", "--version"], capture_output=True, text=True).stdout.split()[1]
    if tuple(int(x) for x in v.split(".")[:2]) < (3, 6):
        sys.exit("pandoc %s is too old: 3.1 inserts polyfill.io and local MathJax paths; use 3.6 or later" % v)


def ja_main(main):
    pre = open("preamble.tex", encoding="utf-8").read()
    for en, ja in NAMES_JA.items():
        pre = pre.replace("{%s}" % en, "{%s}" % ja)
    pre = pre.replace(r"\textbf{Draft note.}", r"\textbf{下書きメモ.}").replace(r"\textbf{[To do:}", r"\textbf{[要作業:}")
    open("ja/preamble-ja.tex", "w", encoding="utf-8").write(pre)
    s = main.replace(r"\input{preamble}", r"\input{ja/preamble-ja}")
    absj = open("ja/abstract.tex", encoding="utf-8").read()
    s = re.sub(r"\\begin\{abstract\}.*?\\end\{abstract\}", lambda m: absj.strip(), s, flags=re.S)
    front = open("ja/front-note.tex", encoding="utf-8").read().strip()
    s = re.sub(r"(\\maketitle\s*)\\begin\{draftnote\}.*?\\end\{draftnote\}", lambda m: m.group(1) + front, s, count=1, flags=re.S)
    return flatten_ja(s)


# Only an inline formula wider than its line gets a scrolling box (class "wide"); all others stay unclipped.
MATHJAX_FIT = ("window.MathJax={startup:{pageReady:function(){return MathJax.startup.defaultPageReady().then(function(){"
               "function fit(){document.querySelectorAll('mjx-container:not([display])').forEach(function(c){c.classList.remove('wide');"
               "var p=c.parentElement;while(p&&getComputedStyle(p).display.indexOf('inline')==0)p=p.parentElement;"
               "if(p&&c.getBoundingClientRect().width>p.clientWidth)c.classList.add('wide')})}"
               "fit();addEventListener('resize',fit)})}}};")


def pandoc(tex_path, out, title, lang, version, commit):
    html = subprocess.run(["pandoc", tex_path, "-f", "latex", "-t", "html5", "--mathjax", "-s",
                           "--metadata", "lang=" + lang, "--metadata", "pagetitle=" + title],
                          capture_output=True, text=True, check=True).stdout
    bar = '<p class="versionbar">%s %s (commit %s)</p>' % ("版" if lang == "ja" else "Version", version, commit)
    for key, svg in FIGS.items():
        html = re.sub(r"(<p>)?%s(</p>)?" % key, lambda m: svg, html)
    if FIGS:
        hint = "図をタップすると拡大" if lang == "ja" else "Tap a figure to enlarge it"
        html = html.replace("</body>", "<script>document.querySelectorAll('.tikz').forEach(function(e){e.addEventListener('click',function(){e.classList.toggle('zoom')});var h=document.createElement('p');h.className='tikz-hint';h.textContent=%s;e.after(h)});</script>\n</body>" % json.dumps(hint, ensure_ascii=False), 1)
    html = html.replace("</head>", "<style>%s</style>\n</head>" % CSS, 1)
    html = html.replace("<head>", "<head>\n<script>%s</script>" % MATHJAX_FIT, 1)
    html = re.sub(r"(<header id=\"title-block-header\">)", r"\1" + bar, html, count=1)
    open(out, "w", encoding="utf-8").write(html)


def manifest(main, version, commit):
    secs = []
    for name in section_inputs(main):
        p = "sections/%s.tex" % name
        txt = open(p, encoding="utf-8").read()
        # Parts: the files that this section inputs (formerly legacy/), each with its own translation.
        legacy = re.findall(r"\\input\{sections/([^}]+)\}", txt)
        m = re.search(r"\\section\{(.*?)\}\\label", txt)
        if not m and legacy:
            m = re.search(r"\\section\{(.*?)\}\\label", open("sections/%s.tex" % legacy[0], encoding="utf-8").read())
        title = m.group(1) if m else name
        title = re.sub(r"\\[A-Za-z]+\{([^}]*)\}", r"\1", title)
        title = re.sub(r"\\pm", "±", title).replace("$", "").replace("\\", "").strip()
        words = len(re.sub(r"%.*", "", txt).split())
        for l in legacy:
            words += len(re.sub(r"%.*", "", open("sections/%s.tex" % l, encoding="utf-8").read()).split())
        todo = txt.count(r"\todo{") + sum(open("sections/%s.tex" % l, encoding="utf-8").read().count(r"\todo{") for l in legacy)
        def status(rel):
            jp = ja_path(rel)
            if not jp:
                return "未訳"
            return "訳済" if recorded_sha(jp) == sha(rel + ".tex") else "旧版"
        ja = status("sections/" + name)
        leg = [{"id": l, "ja": status("sections/" + l)} for l in legacy]
        secs.append({"id": name, "title": title, "words": words, "todo": todo, "ja": ja,
                     "partial": any(x["ja"] != "訳済" for x in leg), "legacy": leg})
    return {"version": version, "date": datetime.date.today().isoformat(), "commit": commit,
            "files": ["en.html", "ja.html", "main.pdf", "main-ja.pdf"], "sections": secs}


JA_PDF_FONTS = r"""\usepackage{luatexja-fontspec}
\setmainjfont[Scale=0.92]{Noto Serif CJK JP}
\setsansjfont[Scale=0.92]{Noto Sans CJK JP}
% Japanese text needs more leading than English: a line pitch of about 1.7 times the type size.
\linespread{1.42}
\ltjsetparameter{kanjiskip={0pt plus 0.6pt minus 0.3pt},xkanjiskip={0.2em plus 0.4em minus 0.1em}}
% amsart sets the abstract in a box before LuaLaTeX has loaded the math fonts; load them first.
\makeatletter\AtBeginDocument{\check@mathfonts}\makeatother
"""


def ja_pdf(main):
    """The Japanese translation as a PDF.  Japanese needs LuaLaTeX (luatexja); the paper itself stays pdfLaTeX."""
    src = ja_main(main)
    pre = open("ja/preamble-ja.tex", encoding="utf-8").read()
    pre = re.sub(r"\\usepackage(\[[^\]]*\])?\{(inputenc|fontenc|lmodern)\}\n", "", pre)
    src = src.replace(r"\input{ja/preamble-ja}", JA_PDF_FONTS + pre)
    os.makedirs("build/japdf", exist_ok=True)
    open("build/japdf/main-ja.tex", "w", encoding="utf-8").write(src)
    for _ in range(2):
        subprocess.run(["lualatex", "-interaction=nonstopmode", "-halt-on-error", "-output-directory=build/japdf",
                        "build/japdf/main-ja.tex"], check=True, stdout=subprocess.DEVNULL)
    return "build/japdf/main-ja.pdf"


def main_build(version):
    commit = subprocess.run(["git", "rev-parse", "--short", "HEAD"], capture_output=True, text=True).stdout.strip()
    subprocess.run(["make"], check=True, stdout=subprocess.DEVNULL)
    out = os.path.join("build", version)
    os.makedirs(out, exist_ok=True)
    main = open("main.tex", encoding="utf-8").read()
    check_pandoc()
    open("build/main-en-flat.tex", "w", encoding="utf-8").write(html_prep(flatten_en(main)))
    pandoc("build/main-en-flat.tex", os.path.join(out, "en.html"), "Classification of the extremal even unimodular lattices of dimension 32", "en", version, commit)
    open("ja/main-ja.tex", "w", encoding="utf-8").write(html_prep(ja_main(main), ja=True))
    pandoc("ja/main-ja.tex", os.path.join(out, "ja.html"), "32次元の極値偶ユニモジュラー格子の分類（日本語直訳）", "ja", version, commit)
    shutil.copy("main.pdf", os.path.join(out, "main.pdf"))
    shutil.copy(ja_pdf(main), os.path.join(out, "main-ja.pdf"))
    shutil.copy("CHANGELOG.md", os.path.join(out, "CHANGELOG.md"))
    json.dump(manifest(main, version, commit), open(os.path.join(out, "manifest.json"), "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    latest = os.path.join("build", "latest")
    shutil.rmtree(latest, ignore_errors=True)
    shutil.copytree(out, latest)
    print(out)


if __name__ == "__main__":
    if sys.argv[1] == "--stamp":
        for f in sys.argv[2:]:
            stamp(f)
    else:
        main_build(sys.argv[1])
