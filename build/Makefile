# Makefile that calls mkmf generates all the makefiles and orchestrates compilation of the AGCM
MKMFDIR := ../../CCCma_tools/mkmf/
MKMF := $(MKMFDIR)/bin/mkmf
JOBS := 12
MKMF_TEMPLATE := mkmf.xc40.32bit.ifort 
AGCM_EXE := AGCM

.DEFAULT_GOAL := AGCM

makefile.CanDIAG:
	$(MKMF) -t $(MKMF_TEMPLATE) -p libdiag.a -m Makefile.CanDIAG path_names_candiag

makefile.64bit:
	$(MKMF) -t $(MKMF_TEMPLATE) -p lib64bit.a -m Makefile.64bit -o "-r8 -i8" path_names_64bit

makefile.AGCM:
	$(MKMF) -t $(MKMF_TEMPLATE) -p $(AGCM_EXE) -m Makefile.AGCM -l "-L./ -l64bit -ldiag" path_names_agcm

AGCM: makefile.CanDIAG makefile.64bit makefile.AGCM
	make -j$(JOBS) -f Makefile.CanDIAG
	make -j$(JOBS) -f Makefile.64bit
	make -j$(JOBS) -f Makefile.AGCM

clean:
	rm -f Makefile.CanDIAG Makefile.64bit Makefile.AGCM *.o *.mod *.lst *.a
