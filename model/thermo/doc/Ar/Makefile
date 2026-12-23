####### Ar data, splines and figures (splines.c and report.pdf)
#######
####### Sources (kept):  cross_sections.txt     BOLSIG+ cross sections
#######                  experimental_data.txt  drift-tube data
#######                  bolsigminus.txt        bolsigminus deck
#######                  runs.py fit.py plots.py report.tex, and the python modules they use:
#######                  eimpact_bolsig.py eimpact_fit.py eimpact_plot.py check_python.py
#######                  (this folder holds all the code; nothing is read from ..)
####### make:       bolsigminus run -> bolsigminus.dat -> splines.c, report.pdf (the figure on
#######             page 1, the knot table on page 2) and the four figures EoverN.pdf Te.pdf
#######             mueN.pdf Le.pdf, for papers (one panel, no error panel, legend inside, one
#######             column 8.5 cm wide, 8 pt Arial; no zetav: Ar has no vibration).  Kept:
#######             bolsigminus.dat, bolsiglog.txt, splines.c, report.pdf and the four figures.  On
#######             the way make writes bolsigminus_runs.txt, errors.tex, knots.tex and
#######             report_*.pdf (the panels of report.pdf, without legend, and its shared
#######             legend), and deletes them when it ends.
####### make clean: removes everything make wrote (make clean in .. does it too)
####### Needs bolsigminus (BOLSIG+), pdflatex and python 3.9 or newer with numpy, scipy and matplotlib
####### (requirements.txt).  Other locations: make BOLSIG=/path/bolsigminus PYTHON=/path/python
####### The four fits run at once on NPROC worker processes (default 15): make NPROC=4 for fewer.

SHELL=/bin/sh
BOLSIG=bolsigminus
PYTHON=python3
NPROC=15
# one BLAS thread (and MKL in its reproducible mode) so the fits do not depend on the core count
PY=env PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
       MKL_CBWR=COMPATIBLE $(PYTHON)
# the stand-alone figures for papers (kept), and the figures and legend of report.pdf (deleted)
FIGS=EoverN.pdf Te.pdf mueN.pdf Le.pdf
RFIGS=$(addprefix report_,$(FIGS)) report_legend.pdf
GENERATED=bolsigminus.dat bolsigminus.screen bolsiglog.txt bolsigminus_runs.txt \
          splines.c $(FIGS) $(RFIGS) errors.tex knots.tex report.pdf report.aux report.log

all: splines.c report.pdf $(FIGS)

# made on the way to report.pdf and deleted when make ends.  A later make does not remake them
# unless report.pdf is out of date.  Named on the command line (make errors.tex), a file is kept.
INTERMEDIATE=bolsigminus_runs.txt $(RFIGS) errors.tex knots.tex
.INTERMEDIATE: $(filter-out $(MAKECMDGOALS),$(INTERMEDIATE))

# before anything else: does $(PYTHON) have numpy, scipy and matplotlib?  (silent if so)
.PHONY: all clean pycheck
pycheck:
	@$(PY) check_python.py

# bolsigminus exits with code 2 even when it succeeds (it reads stdin past END):
# success is judged from its screen output and the results file.  It prints nothing to the
# terminal while it runs; its screen output goes to bolsigminus.screen, which is removed when
# the run succeeds and kept when it fails.  "Failed" there from 9224 Td up marks the runaway
# runs, which are expected and kept (see runs.py).  bolsiglog.txt is the log bolsigminus writes.
bolsigminus.dat: bolsigminus.txt cross_sections.txt | pycheck
	@command -v $(BOLSIG) > /dev/null 2>&1 || { echo "Ar: $(BOLSIG) not found." \
	  "Put bolsigminus (BOLSIG+) in the PATH or run make BOLSIG=/path/to/bolsigminus" ; exit 1 ; }
	@echo "running $(BOLSIG) on bolsigminus.txt: 600 runs, about 3 s, no output" \
	  "until it ends (progress in Ar/bolsigminus.screen)"
	@( rm -f bolsigminus.dat ; $(BOLSIG) bolsigminus.txt < /dev/null > bolsigminus.screen 2>&1 ; \
	  if grep -q FINISHED bolsigminus.screen && test -s bolsigminus.dat ; then \
	    rm -f bolsigminus.screen ; echo "$(BOLSIG) done: bolsigminus.dat written" ; exit 0 ; fi ; \
	  echo "Ar: $(BOLSIG) failed (no FINISHED or no bolsigminus.dat)." \
	    "Last lines of Ar/bolsigminus.screen:" ; tail -n 12 bolsigminus.screen ; \
	  rm -f bolsigminus.dat ; exit 1 )

bolsigminus_runs.txt: bolsigminus.dat runs.py eimpact_bolsig.py | pycheck
	( $(PY) runs.py )

# the four fits, in one run of fit.py
splines.c: bolsigminus_runs.txt fit.py eimpact_fit.py eimpact_bolsig.py | pycheck
	( $(PY) fit.py -j $(NPROC) )

# one plots.py call per file
PLOTDEPS=plots.py fit.py splines.c bolsigminus_runs.txt experimental_data.txt eimpact_plot.py eimpact_fit.py
$(FIGS) $(RFIGS) errors.tex knots.tex: $(PLOTDEPS) | pycheck
	( $(PY) plots.py $@ )

# the figure and the knot table; pdflatex output goes to report.log (kept only if it fails)
report.pdf: report.tex $(RFIGS) errors.tex knots.tex
	@( pdflatex -interaction=nonstopmode -halt-on-error report.tex > /dev/null 2>&1 \
	  && rm -f report.aux report.log && echo "pdflatex done: Ar/report.pdf written" ) \
	  || { echo "Ar: pdflatex failed, see Ar/report.log" ; rm -f report.pdf ; exit 1 ; }

clean:
	( rm -f $(GENERATED) )
	( rm -rf __pycache__ )
