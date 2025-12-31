.SUFFIXES:
.SUFFIXES: .fig .eps .dvi .tex .ps .pdf .bbl .log .bib .aux
LATEX	= latex
DVIPS	= dvips
BIBTEX 	= bibtex
PSPDF	= ps2pdf
EPSTOPDF= epstopdf
PDFLATEX= pdflatex
RM 	= /bin/rm -rf
RERUN	= "(Rerun to get cross-references right|Citation.*undefined)"
.tex.pdf:
	$(PDFLATEX) $<
	if grep "bibdata" $*.aux ; then $(BIBTEX) $* ; fi
	if grep -E $(RERUN) $*.log ; then $(PDFLATEX) $< ; fi
	if grep -E $(RERUN) $*.log ; then $(PDFLATEX) $< ; fi

.tex.dvi:
	$(LATEX) $<
	if grep "bibdata" $*.aux ; then $(BIBTEX) $* ; fi
	if grep -E $(RERUN) $*.log ; then $(LATEX) $< ; fi
	if grep -E $(RERUN) $*.log ; then $(LATEX) $< ; fi


.dvi.ps:
	$(DVIPS) -t letter -o $@ $<

.eps.pdf:
	$(EPSTOPDF) $<


.fig.eps:
	fig2dev -L eps $< > $@

TARGET		= main
TEXFILES	= main.tex mapreduce.tex mapreduce_figures.tex layering.tex overlap.tex
BIBFILES	= lcpc06.bib
FIGFILES	=  
GRAPHS		= map.pdf reduce.pdf AMR.pdf MG.pdf ol_eg1.pdf ol_eg2.pdf access.pdf hta_mapreduce.pdf LOC.pdf BGLTime.pdf ext.pdf mr.pdf
#map.pdf reduce.pdf 


all: $(TARGET).pdf

#$(TARGET).ps: $(TARGET).dvi
#	$(DVIPS) -t letter -o $@ $<

$(TARGET).dvi: $(TEXFILES) $(FIGFILES) $(BIBFILES) $(GRAPHS)

$(TARGET).pdf: $(TEXFILES) $(FIGFILES) $(BIBFILES) $(GRAPHS)
	$(PDFLATEX) $<
	if grep "bibdata" $*.aux ; then $(BIBTEX) $* ; fi
	if grep -E $(RERUN) $*.log ; then $(PDFLATEX) $< ; fi
	if grep -E $(RERUN) $*.log ; then $(PDFLATEX) $< ; fi
${FIGFILES}:
	cd figures; ${MAKE}
clean:
	-$(RM)  $(TARGET).ps $(TARGET).pdf
	-$(RM) *.bbl *.aux *.dvi *.blg *.log
	-$(RM) *~
	-$(RM) *.bak

purge: clean
	-$(RM) figures/*.eps

print:
	pdpr $(TARGET).ps 
