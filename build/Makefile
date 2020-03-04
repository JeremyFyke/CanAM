# Makefile that calls mkmf generates all the makefiles and orchestrates compilation of the AGCM
MKMFDIR := ../../CCCma_tools/mkmf/
MKMF := $(MKMFDIR)/bin/mkmf -v
JOBS := 16
MKMF_TEMPLATE := mkmf.ifort 
AGCM_EXE := AGCM
.DEFAULT_GOAL := AGCM
ADD_AGCM_FLGS :=
ADD_DIAG_FLGS :=

# handle 32bit/64bit option
ifdef agcm32bit
    AGCM32bit := $(agcm32bit)
else
    AGCM32bit := on
endif
ifeq ($(AGCM32bit),off)
    # add 64bit options to AGCM compilation and the required DIAG routines
    ADD_AGCM_FLGS += -o "-r8 -i8"
    ADD_DIAG_FLGS += -o "-r8 -i8"
endif

# diagnostics library
libdiag.a makefile.CanDIAG:
	$(MKMF) -t $(MKMF_TEMPLATE) -p libdiag.a -m Makefile.CanDIAG $(ADD_DIAG_FLGS) path_names_diag
	make -j$(JOBS) -f Makefile.CanDIAG

# library of codes that MUST be compiled with 64bit
lib64bit.a makefile.64bit:
	$(MKMF) -t $(MKMF_TEMPLATE) -p lib64bit.a -m Makefile.64bit -o "-r8 -i8 -g -debug all -check all -ftrapuv" path_names_64bit
	make -j$(JOBS) -f Makefile.64bit

# AGCM (64bit vs 32bit is decided above)
AGCM: makefile.CanDIAG makefile.64bit libdiag.a lib64bit.a 
	$(MKMF) -t $(MKMF_TEMPLATE) -p $(AGCM_EXE) -m Makefile.AGCM -l "-L./ -ldiag -l64bit" $(ADD_AGCM_FLGS) path_names_agcm
	make -j$(JOBS) -f Makefile.AGCM

clean:
	rm -f Makefile.CanDIAG Makefile.64bit Makefile.AGCM *.o *.mod *.lst *.a *.db AGCM 
