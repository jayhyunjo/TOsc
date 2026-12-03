CC=g++
CC+=-DDEBUG -g  
CFLAGS=-c -Wall -m64 -O2
LDFLAGS=-fPIC
DIR_SRC = ./src
SOURCES=read_oscillation_v01.cxx $(wildcard $(DIR_SRC)/*.cxx)
OBJECTS=$(SOURCES:.cxx=.o)
EXECUTABLE=read_oscillation_v01

#ROOTSYS=/home/xji/data0/software/root_build

CFLAGS += $(shell $(ROOTSYS)/bin/root-config --cflags)
LDFLAGS += $(shell $(ROOTSYS)/bin/root-config --libs) 

#CFLAGS += -std=c++11 -I./inc/ -I$(ROOTSYS)/include/
CFLAGS += -I./inc/ -I$(ROOTSYS)/include/

SCAN=scan_appearance_cls
SCANTOYS=scan_appearance_cls_toys
SCAN3P1=scan_3p1_profiled
SENSENS=scan_sens_ensemble
EXACT3P1=scan_3p1_exact
CHECKMAP=check_dchi2_map

all: $(SOURCES) $(EXECUTABLE) $(SCAN) $(SCANTOYS) $(CHECKMAP) $(SCAN3P1)

$(EXECUTABLE):$(OBJECTS)
	$(CC) -o $@ $(OBJECTS) $(LDFLAGS) -lMinuit2

$(SCAN): $(SCAN).o $(DIR_SRC)/TOsc.o
	$(CC) -o $@ $(SCAN).o $(DIR_SRC)/TOsc.o $(LDFLAGS) -lMinuit2

$(SCANTOYS): $(SCANTOYS).o $(DIR_SRC)/TOsc.o
	$(CC) -o $@ $(SCANTOYS).o $(DIR_SRC)/TOsc.o $(LDFLAGS) -lMinuit2

#.C.o:
%.o:%.cxx
	$(CC) $(CFLAGS) $< -o $@

clean:
	rm -f *.o $(DIR_SRC)/*.o; rm $(EXECUTABLE); rm -f *.pcm *.d *.so
canv:
	rm -f canv*
rroot:
	rm -f *.root

$(CHECKMAP): $(CHECKMAP).o $(DIR_SRC)/TOsc.o
	$(CC) -o $@ $(CHECKMAP).o $(DIR_SRC)/TOsc.o $(LDFLAGS) -lMinuit2

$(SCAN3P1): $(SCAN3P1).o $(DIR_SRC)/TOsc.o
	$(CC) -o $@ $(SCAN3P1).o $(DIR_SRC)/TOsc.o $(LDFLAGS) -lMinuit2

$(SENSENS): $(SENSENS).o $(DIR_SRC)/TOsc.o
	$(CC) -o $@ $(SENSENS).o $(DIR_SRC)/TOsc.o $(LDFLAGS) -lMinuit2

$(EXACT3P1): $(EXACT3P1).o $(DIR_SRC)/TOsc.o
	$(CC) -o $@ $(EXACT3P1).o $(DIR_SRC)/TOsc.o $(LDFLAGS) -lMinuit2

dump_toys: dump_toys.o $(DIR_SRC)/TOsc.o
	$(CC) -o $@ dump_toys.o $(DIR_SRC)/TOsc.o $(LDFLAGS) -lMinuit2

dump_cov_vs_published: dump_cov_vs_published.o $(DIR_SRC)/TOsc.o
	$(CC) -o $@ dump_cov_vs_published.o $(DIR_SRC)/TOsc.o $(LDFLAGS) -lMinuit2

diag_dscale: diag_dscale.o $(DIR_SRC)/TOsc.o
	$(CC) -o $@ diag_dscale.o $(DIR_SRC)/TOsc.o $(LDFLAGS) -lMinuit2

diag_band2: diag_band2.o $(DIR_SRC)/TOsc.o
	$(CC) -o $@ diag_band2.o $(DIR_SRC)/TOsc.o $(LDFLAGS) -lMinuit2

diag_band3: diag_band3.o $(DIR_SRC)/TOsc.o
	$(CC) -o $@ diag_band3.o $(DIR_SRC)/TOsc.o $(LDFLAGS) -lMinuit2

diag_profile: diag_profile.o $(DIR_SRC)/TOsc.o
	$(CC) -o $@ diag_profile.o $(DIR_SRC)/TOsc.o $(LDFLAGS) -lMinuit2

asimov_curve: asimov_curve.o $(DIR_SRC)/TOsc.o
	$(CC) -o $@ asimov_curve.o $(DIR_SRC)/TOsc.o $(LDFLAGS) -lMinuit2

asimov_ee: asimov_ee.o $(DIR_SRC)/TOsc.o
	$(CC) -o $@ asimov_ee.o $(DIR_SRC)/TOsc.o $(LDFLAGS) -lMinuit2

asimov_mumu: asimov_mumu.o $(DIR_SRC)/TOsc.o
	$(CC) -o $@ asimov_mumu.o $(DIR_SRC)/TOsc.o $(LDFLAGS) -lMinuit2

dchi2_median: dchi2_median.o $(DIR_SRC)/TOsc.o
	$(CC) -o $@ dchi2_median.o $(DIR_SRC)/TOsc.o $(LDFLAGS) -lMinuit2

asimov_altplane: asimov_altplane.o $(DIR_SRC)/TOsc.o
	$(CC) -o $@ asimov_altplane.o $(DIR_SRC)/TOsc.o $(LDFLAGS) -lMinuit2

dump_fig1: dump_fig1.o $(DIR_SRC)/TOsc.o
	$(CC) -o $@ dump_fig1.o $(DIR_SRC)/TOsc.o $(LDFLAGS) -lMinuit2

dump_sf1: dump_sf1.o $(DIR_SRC)/TOsc.o
	$(CC) -o $@ dump_sf1.o $(DIR_SRC)/TOsc.o $(LDFLAGS) -lMinuit2

dump_cv_alt: dump_cv_alt.o $(DIR_SRC)/TOsc.o
	$(CC) -o $@ dump_cv_alt.o $(DIR_SRC)/TOsc.o $(LDFLAGS) -lMinuit2
