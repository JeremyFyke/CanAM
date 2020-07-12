# Makefile that calls mkmf generates all the makefiles and orchestrates compilation of the AGCM
MKMFDIR := ../../../../CCCma_tools/mkmf/
MKMF := $(MKMFDIR)/bin/mkmf -v
JOBS := 1
MKMF_TEMPLATE := mkmf.gfortran
EXEC := scm_rt
.DEFAULT_GOAL := scm_rt
DEBUG_FLGS :=
FILES := $(shell cat path_names)
debug := true

ifdef debug
# COMPILE_FLGS := -o "-g -O0 -fbacktrace -ffpe-trap=invalid,zero,overflow,underflow,denormal -fcheck=all"
 COMPILE_FLGS := -o "-g -O0 -fbacktrace -ffpe-trap=invalid,zero,overflow -fcheck=all -fno-automatic -Wall -Wextra"
else
 COMPILE_FLGS := -o "-O2"
endif

scm_rt: $(FILES)
	    $(MKMF) -t $(MKMF_TEMPLATE) -p $(EXEC) -m Makefile.scm_rt $(COMPILE_FLGS) path_names
	    make -j$(JOBS) -f Makefile.scm_rt

clean:
	rm -f *.o *.mod scm_rt Makefile.scm_rt
	
