.SUFFIXES:
.SUFFIXES: .fig .eps .dvi .tex .ps .pdf .bbl .log .bib .aux
LATEX	= latex
DVIPS	= dvips
BIBTEX 	= bibtex
PSPDF	= ps2pdf
PDFLATEX= pdflatex
RM 	= /bin/rm -rf

.tex.dvi:
	$(LATEX) $<
	if grep "bibdata" $*.aux ; then $(BIBTEX) $* ; fi
	$(LATEX) $<
	$(LATEX) $<
#	while grep "Rerun to get cross-references right"  $*.log; \
#	   do $(LATEX) $<; \
#	done

.dvi.ps:
	$(DVIPS) -t letter -P pdf -o $@ $<

.ps.pdf:
	$(PSPDF) $<

.fig.eps:
	fig2dev -L eps $< > $@


TEXFILES	= report.tex Introduction.tex Design.tex Distributed.tex Conclusion.tex


BIBFILES	= 
FIGFILES	= ordering.fig
GRAPHS		= 

all: report.pdf
report.ps: report.dvi
report.dvi: $(TEXFILES) $(FIGFILES) $(BIBFILES) $(GRAPHS)

${FIGFILES}:
	cd figures; ${MAKE}

clean:
	-$(RM) report.ps report.pdf 
	-$(RM) *.bbl *.aux *.dvi *.blg *.log
	-$(RM) *~


