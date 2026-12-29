# Build the paper with pdfLaTeX (the only engine Hexagon accepts).
main.pdf: main.tex preamble.tex references.tex sections/*.tex
	pdflatex -interaction=nonstopmode -halt-on-error main.tex
	pdflatex -interaction=nonstopmode -halt-on-error main.tex
	@grep -E 'Warning: (Reference|Citation)' main.log || echo "no undefined references"

# The final versions stop at any open \todo (preamble.tex).  Three passes: the widths of the long tables settle in the third.
public:
	pdflatex -interaction=nonstopmode -halt-on-error -jobname=main-public '\def\finalversion{}\input{main}'
	pdflatex -interaction=nonstopmode -halt-on-error -jobname=main-public '\def\finalversion{}\input{main}'
	pdflatex -interaction=nonstopmode -halt-on-error -jobname=main-public '\def\finalversion{}\input{main}'

submission: author-submission.tex
	pdflatex -interaction=nonstopmode -halt-on-error -jobname=main-submission '\def\finalversion{}\def\submissionversion{}\input{main}'
	pdflatex -interaction=nonstopmode -halt-on-error -jobname=main-submission '\def\finalversion{}\def\submissionversion{}\input{main}'
	pdflatex -interaction=nonstopmode -halt-on-error -jobname=main-submission '\def\finalversion{}\def\submissionversion{}\input{main}'

# The ZIP for Hexagon (sources without comments and hidden notes), compiled and compared: make hexagon DATE="December 29, 2026"
hexagon: author-submission.tex
	@test -n "$(DATE)" || { echo 'Give the date: make hexagon DATE="December 29, 2026"' >&2; exit 1; }
	python3 tools/make_hexagon_zip.py --author author-submission.tex --date "$(DATE)" --out hexagon.zip

author-submission.tex:
	@echo "Copy author-submission.example.tex to author-submission.tex and fill in the name and ORCID." >&2; exit 1

clean:
	rm -f *.aux *.log *.out *.toc *.pdf hexagon.zip

.PHONY: clean public submission hexagon
