# Makefile that calls mkmf generates all the makefiles and orchestrates compilation of the AGCM
MKMFDIR := ../../CCCma_tools/mkmf/
MKMF := $(MKMFDIR)/bin/mkmf -v
JOBS := 16
MKMF_TEMPLATE := mkmf.xc40.32bit.ifort 
AGCM_EXE := AGCM

.DEFAULT_GOAL := AGCM

libdiag.a makefile.CanDIAG:
	$(MKMF) -t $(MKMF_TEMPLATE) -p libdiag.a -m Makefile.CanDIAG path_names_candiag
	make -j$(JOBS) -f Makefile.CanDIAG

lib64bitfree.a makefile.64bitfree:
	$(MKMF) -t $(MKMF_TEMPLATE) -p lib64bitfree.a -m Makefile.64bitfree -o "-r8 -i8 -free -g -debug all -check all -ftrapuv" path_names_64bit_free
	make -j$(JOBS) -f Makefile.64bitfree

lib64bit.a makefile.64bit: makefile.64bitfree lib64bitfree.a
	$(MKMF) -t $(MKMF_TEMPLATE) -p lib64bit.a -m Makefile.64bit -l "-L./ -l64bitfree" -o "-r8 -i8" path_names_64bit
	make -j$(JOBS) -f Makefile.64bit


AGCM: makefile.CanDIAG makefile.64bitfree makefile.64bit libdiag.a lib64bitfree.a lib64bit.a 
	$(MKMF) -t $(MKMF_TEMPLATE) -p $(AGCM_EXE) -m Makefile.AGCM -l "-L./ -ldiag -l64bit" path_names_agcm
	make -j$(JOBS) -f Makefile.AGCM

clean:
	rm -f Makefile.CanDIAG Makefile.64bit Makefile.64bitfree Makefile.AGCM *.o *.mod *.lst *.a AGCM
