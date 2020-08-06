# Makefile that calls mkmf generates all the makefiles and orchestrates compilation of the AGCM
MKMFDIR := ../../CCCma_tools/mkmf/
MKMF := $(MKMFDIR)/bin/mkmf -v
JOBS := 16
MKMF_TEMPLATE := mkmf.ifort 
AGCM_EXE := AGCM
.DEFAULT_GOAL := AGCM

ifndef AGCM_32BIT
AGCM_32BIT = 1
endif
# handle 32bit/64bit option
ifeq ($(agcm32bit),off)
    AGCM_32BIT = 0
endif
ifeq ($(agcm32bit),on)
    AGCM_32BIT = 1
endif

# diagnostics library
libdiag.a Makefile.CanDIAG:
	$(MKMF) -t $(MKMF_TEMPLATE) -p libdiag.a -m Makefile.CanDIAG path_names_diag
	make -j$(JOBS) -f Makefile.CanDIAG COMPILE_32BIT=$(AGCM_32BIT)

# library of codes that MUST be compiled with 64bit
lib64bit.a Makefile.64bit:
	$(MKMF) -t $(MKMF_TEMPLATE) -p lib64bit.a -m Makefile.64bit path_names_64bit
	make -j$(JOBS) -f Makefile.64bit COMPILE_32BIT=0

# AGCM 
AGCM: Makefile.CanDIAG Makefile.64bit libdiag.a lib64bit.a 
	$(MKMF) -t $(MKMF_TEMPLATE) -p $(AGCM_EXE) -m Makefile.AGCM -l "-L./ -ldiag -l64bit" path_names_agcm
	make -j$(JOBS) -f Makefile.AGCM COMPILE_32BIT=$(AGCM_32BIT)

clean:
	rm -f Makefile.CanDIAG Makefile.64bit Makefile.AGCM *.o *.mod *.lst *.a *.db AGCM 
