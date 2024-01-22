# Makefile that calls mkmf generates all the makefiles and orchestrates compilation of the AGCM
MKMFDIR = ../tools/mkmf
MKMF = $(MKMFDIR)/bin/mkmf -v
JOBS ?= 4
ACC ?= 0
MKMF_TEMPLATE ?= mkmf.eccc.intel
FILES = $(shell cat path_names)

# 0 -> debug
# 1 -> moderate optimization flags
OPTIMIZATION_LVL ?= 0 

EXEC = scm_rt
.DEFAULT_GOAL = $(EXEC)

$(EXEC): $(FILES)
	    $(MKMF) -t $(abspath $(MKMF_TEMPLATE)) -p $(EXEC) -m Makefile.scm_rt path_names
	    make -j$(JOBS) -f Makefile.scm_rt OPTIMIZATION_LVL=$(OPTIMIZATION_LVL) ACC=$(ACC)

clean:
	rm -f *.o *.mod *.lst *.optrpt scm_rt Makefile.scm_rt
	
