# Makefile that calls mkmf generates all the makefiles and orchestrates compilation of the AGCM
MKMFDIR := ../../../../CCCma_tools/mkmf/
MKMF := $(MKMFDIR)/bin/mkmf -v
JOBS := 1
MKMF_TEMPLATE := mkmf.gfortran
EXEC := scm_rt
.DEFAULT_GOAL := scm_rt
ADD_AGCM_FLGS :=
ADD_DIAG_FLGS :=
FILES := $(shell cat path_names)

scm_rt: Makefile.scm_rt $(FILES)
	    $(MKMF) -t $(MKMF_TEMPLATE) -p $(EXEC) -m Makefile.scm_rt path_names
	    make -j$(JOBS) -f Makefile.scm_rt

clean:
	rm -f *.o *.mod scm_rt
	
