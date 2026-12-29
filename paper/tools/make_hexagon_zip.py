#!/usr/bin/env python3
"""Make the ZIP of the submitted version for Hexagon, and check it.

    python3 tools/make_hexagon_zip.py --author author-submission.tex --date "December 29, 2026" --out hexagon.zip

Hexagon publishes the TeX source, and compiles the main file with pdfLaTeX without options, so the ZIP
differs from this directory in three ways, none of which changes the text of the PDF:
  - only the files that main.tex reads are included;
  - comments and the notes that are hidden in the final version are removed;
  - main.tex itself selects the final version and the author block (here `make submission` does it).
The ZIP is then unpacked in an empty directory and compiled, and the text of the PDF is compared with the
same build from this directory.  Needs pdflatex and pdftotext.
"""
import argparse, os, pathlib, re, shutil, subprocess, sys, tempfile, zipfile

HERE = pathlib.Path(__file__).resolve().parent.parent
MAX_FILES, MAX_FILE, MAX_ZIP, MAX_ALL = 100, 4 << 20, 100 << 20, 250 << 20  # limits of Hexagon (12-29)
DATE = r'\date{\ifdraft Draft, \fi\today}'
NOTES = re.compile(r'^[ \t]*\\begin\{(draftnote|sectionnote)\}.*?\\end\{\1\}[ \t]*\n', re.S | re.M)


def strip_comments(text):
    out = []
    for line in text.split('\n'):
        m = re.search(r'(?<!\\)((?:\\\\)*)%', line)
        if not m:
            out.append(line)
        elif line[:m.start()].strip() or m.group(1):
            out.append(line[:m.end()])       # keep the % itself: it removes the end of the line
        # a line with only a comment is dropped, as TeX does
    return '\n'.join(out)


def replace_once(text, old, new):
    if text.count(old) != 1:
        sys.exit(f'expected exactly once in main.tex: {old!r}')
    return text.replace(old, new)


def collect(author, date):
    files, queue = {}, ['main.tex']
    while queue:
        name = queue.pop()
        if name in files:
            continue
        src = author if name == 'author-submission.tex' else HERE / name
        text = pathlib.Path(src).read_text(encoding='utf-8')
        if name == 'main.tex':
            text = replace_once(text, r'\ifdefined\finalversion\draftfalse\fi', r'\draftfalse')
            text = replace_once(text, r'\ifdefined\submissionversion\input{author-submission}\else\author{roiban1344}\fi',
                                r'\input{author-submission}')
            text = replace_once(text, DATE, r'\date{%s}' % date)
        text = strip_comments(NOTES.sub('', text))
        files[name] = text
        queue += [n if n.endswith('.tex') else n + '.tex' for n in re.findall(r'\\input\{([^}#]+)\}', text)]
    if not re.search(r'\\renewcommand\{\\recordauthor\}', files['author-submission.tex']):
        sys.exit('the author file does not set \\recordauthor (the author of [Data] and [CR] in the references)')
    out = {}
    for name, text in files.items():
        text = text.replace(r'\legacybibitem', r'\refitem').replace('\\newcommand{\\printlegacyrefs}{}\n', '')
        if 'legacy' in text or 'legacy' in name:
            sys.exit(f'{name}: the word "legacy" is left')
        out[name] = text
    return out


def compile_tex(directory, main='main.tex', passes=4):
    for i in range(passes):
        r = subprocess.run(['pdflatex', '-no-shell-escape', '-interaction=nonstopmode', '-halt-on-error', main],
                           cwd=directory, capture_output=True)
        if r.returncode:
            sys.exit('pdflatex failed:\n' + r.stdout.decode('utf-8', 'replace')[-2000:])
    log = (pathlib.Path(directory) / 'main.log').read_text(encoding='utf-8', errors='replace')
    bad = [l for l in log.split('\n') if re.search(r'undefined|Rerun|multiply', l) and 'Warning' in l]
    if bad:
        sys.exit('warnings after the last pass:\n' + '\n'.join(bad))
    text = subprocess.run(['pdftotext', '-layout', 'main.pdf', '-'], cwd=directory, capture_output=True, check=True).stdout
    return text.decode(), log


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--author', required=True, help='the author block (see author-submission.example.tex)')
    p.add_argument('--date', required=True, help='the date printed on the paper')
    p.add_argument('--out', required=True)
    p.add_argument('--pdf', help='also keep the compiled PDF here')
    a = p.parse_args()
    files = collect(a.author, a.date)
    for name, text in files.items():
        if len(text.encode()) > MAX_FILE:
            sys.exit(f'{name}: larger than 4 MiB')
        if re.search(r'[\u3040-\u30ff\u4e00-\u9fff]|\\todo\{(?!#)|claude\.ai|/home/', text) and name != 'preamble.tex':
            sys.exit(f'{name}: Japanese text, an open place or an internal link')
    out = pathlib.Path(a.out)
    with zipfile.ZipFile(out, 'w', zipfile.ZIP_DEFLATED) as z:
        for name in sorted(files):
            z.writestr(zipfile.ZipInfo(name, (2026, 1, 1, 0, 0, 0)), files[name], zipfile.ZIP_DEFLATED)
    total = sum(len(t.encode()) for t in files.values())
    if len(files) > MAX_FILES or out.stat().st_size > MAX_ZIP or total + out.stat().st_size > MAX_ALL:
        sys.exit('over a limit of Hexagon')
    with tempfile.TemporaryDirectory() as t:
        new, old = pathlib.Path(t, 'zip'), pathlib.Path(t, 'repo')
        with zipfile.ZipFile(out) as z:
            z.extractall(new)
        text, log = compile_tex(new)
        shutil.copytree(HERE, old, ignore=shutil.ignore_patterns('build', 'ja', '*.aux', '*.out', '*.toc'))
        shutil.copy(a.author, old / 'author-submission.tex')
        m = old / 'main.tex'
        m.write_text('\\def\\finalversion{}\\def\\submissionversion{}\n' +
                     m.read_text(encoding='utf-8').replace(DATE, r'\date{%s}' % a.date), encoding='utf-8')
        if compile_tex(old)[0] != text:
            sys.exit('the text of the PDF differs from the build of this directory')
        if a.pdf:
            shutil.copy(new / 'main.pdf', a.pdf)
    pages = re.search(r'\((\d+) pages', log).group(1)
    print(f'{out}: {len(files)} files, {out.stat().st_size:,} bytes (expanded {total:,}), {pages} pages, same text as the repository')


if __name__ == '__main__':
    main()
