.SUFFIXES:
.SUFFIXES: .fig .eps .dvi .tex .ps .pdf .bbl .log .bib .aux
LATEX	= latex
DVIPS	= dvips
BIBTEX 	= bibtex
PSPDF	= ps2pdf
PDFLATEX= pdflatex
EPSTOPDF= epstopdf
RM 	= /bin/rm -rf
RERUN	= "(Rerun to get cross-references right|Citation.*undefined)"
.tex.dvi:

.dvi.ps:
	$(DVIPS) -P cmz -t letter -o $@ $<

.ps.pdf:
	$(PSPDF) $<

.fig.eps:
	fig2dev -L eps $< > $@

.eps.pdf:
	$(EPSTOPDF) $<
TEXFILES	= paper.tex
BIBFILES	= samos.bib
FIGFILES	= 
FIGFILES2	= 
GRAPHS		= 

all: paper.pdf

#paper.pdf: paper.ps

paper.ps: paper.dvi
	$(DVIPS) -f paper.dvi > paper.ps

paper.dvi: $(TEXFILES) $(FIGFILES2) $(BIBFILES) $(GRAPHS)
	$(LATEX) paper.tex

paper.pdf:  $(TEXFILES) $(FIGFILES) $(BIBFILES) $(GRAPHS)
	$(PDFLATEX) $<
	if grep "bibdata" $*.aux ; then $(BIBTEX) $* ; fi
	if grep -E $(RERUN) $*.log ; then $(PDFLATEX) $< ; fi
	if grep -E $(RERUN) $*.log ; then $(PDFLATEX) $< ; fi

clean:
	-$(RM) paper.pdf 
	-$(RM) $(FIGFILES)
	-$(RM) *.bbl *.aux *.dvi *.blg *.log
	-$(RM) *~

purge: clean
	-$(RM) *.eps

