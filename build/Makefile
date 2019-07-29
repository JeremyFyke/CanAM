# Makefile that calls mkmf generates all the makefiles and orchestrates compilation of the AGCM
MKMFDIR := ../../CCCma_tools/mkmf/
ARCHDIR := $(MKMFDIR)/templates
MKMF := $(MKMFDIR)/bin/mkmf
JOBS := 12

makefile.CanDIAG:
	$(MKMF) -t mkmf.template -p libdiag.a -m Makefile.CanDIAG -v path_names_candiag

makefile.64bit:
	$(MKMF) -t mkmf.template -p lib64bit.a -m Makefile.64bit -v -o "-r8 -i8" path_names_64bit

makefile.AGCM:
	$(MKMF) -t mkmf.template -p AGCM -m Makefile.AGCM -v -l "-L./ -l64bit -ldiag" path_names_agcm

AGCM: makefile.CanDIAG makefile.64bit makefile.AGCM
	make -j$(JOBS) -f Makefile.CanDIAG
	make -j$(JOBS) -f Makefile.64bit
	make -j$(JOBS) -f Makefile.AGCM

clean:
	rm -f Makefile.CanDIAG Makefile.64bit Makefile.AGCM *.o *.mod *.lst
