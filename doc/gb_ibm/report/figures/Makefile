.SUFFIXES:
.SUFFIXES: .fig .eps .dvi .tex .ps .pdf .bbl .log .bib .aux
LATEX	= latex
DVIPS	= dvips
BIBTEX 	= bibtex
PSPDF	= ps2pdf
PDFLATEX= pdflatex
RM 	= /bin/rm -rf

.fig.eps:
	fig2dev -L eps $< > $@

FIGFILES	= 	ordering.eps shape.eps
default: ${FIGFILES}
clean::
	-${RM} *.bak *~
	-$(RM) ${FIGFILES}
purge: clean

