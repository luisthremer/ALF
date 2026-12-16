.PHONY : all tidy clean

# Sources sit in jackknife/ and maxent/; they are named here without the folder (found through VPATH). Objects and .mod
# files stay in Analysis/. The programs are linked into build/bin/; Analysis/<name>.out is a relative symbolic link to
# it, so every old path keeps working.
SRCS = Max_SAC.F90 \
	ana.F90 \
	ana_hdf5.F90 \
	ana_mod.F90 \
	convert_latt.F90 \
	convert_local.F90 \
	convert_scal.F90 \
	cov_eq.F90 \
	cov_mut.F90 \
	cov_scal.F90 \
	cov_tau.F90 \
	errors_mod.F90 \
	fourier_mod.F90 \
	histograms_mod.F90 \
	histograms_v2_mod.F90 \
	log_mesh_mod.F90 \
	maxent_mod.F90 \
	maxent_stoch_mod.F90 \
	maxent_wrapper_mod.F90

VPATH := $(shell find . -type d ! -path '*/.*' ! -name Old_Stuff)

BINS= cov_scal.out cov_tau.out cov_tau_ph.out Max_SAC.out cov_eq.out cov_mut.out ana.out
BINS_H5=ana_hdf5.out convert_scal.out convert_latt.out convert_local.out
OBJS1=Predefined_Latt_mod.o errors_mod.o ana_mod.o maxent_mod.o maxent_stoch_mod.o maxent_wrapper_mod.o
# modules without a user program (class C, KNOWN_ISSUES): compiled so that they do not rot
OBJS_UNUSED=fourier_mod.o histograms_mod.o histograms_v2_mod.o log_mesh_mod.o

# Dependency helper variables
DEPSFILE := .deps.mk
DEPSGEN := ../Prog/gen_deps.py

all: $(DEPSFILE) $(BINS) $(OBJS_UNUSED) $(if $(findstring DHDF5,$(ALF_FLAGS_ANA)),$(BINS_H5))

# OBJS and MODS are auto-generated into $(DEPSFILE) by gen_deps.py
-include $(DEPSFILE)
ana_mod.o: Predefined_Latt_mod.o
cov_eq.o: Predefined_Latt_mod.o

cov_tau_ph.o: cov_tau.F90 errors_mod.o
	$(ALF_FC) -c -o $@ $(ALF_FLAGS_ANA) -DPartHole $<

# the lattice module of the simulation, in whatever sub-folder of Prog/ it sits
vpath Predefined_Latt_mod.F90 $(shell find ../Prog -type d ! -path '*/.*')
Predefined_Latt_mod.o: Predefined_Latt_mod.F90
	$(ALF_FC) -c -o $@ $(ALF_FLAGS_ANA) $<

%.o: %.F90
	$(ALF_FC) -c -o $@ $(ALF_FLAGS_ANA) $<

# ALF_LIB_ANA (configure.sh): the libraries without any GPU SDK; the analysis uses no accelerate code
ALF_LIB_ANA ?= $(ALF_LIB)
BINDIR := ../build/bin

$(BINDIR):
	mkdir -p $@

$(addprefix $(BINDIR)/,$(BINS) $(BINS_H5)): $(BINDIR)/%.out: $(OBJS1) %.o | $(BINDIR)
	$(ALF_FC) -o $@ $^ $(ALF_LIB_ANA)

$(BINS) $(BINS_H5): %.out: $(BINDIR)/%.out
	ln -sf "$(BINDIR)/$@" $@

# A real file Analysis/<name>.out (a build from before build/bin) is always replaced by the link, even when it is newer.
.PHONY: $(shell for f in $(BINS) $(BINS_H5); do [ -f $$f ] && [ ! -L $$f ] && echo $$f; done)

$(DEPSFILE): $(SRCS) $(DEPSGEN)
	python3 $(DEPSGEN) --search . $(SRCS) > $(DEPSFILE).tmp && mv $(DEPSFILE).tmp $(DEPSFILE)

tidy: $(DEPSFILE)
	rm -f $(OBJS) cov_tau_ph.o $(MODS) $(DEPSFILE) Predefined_Latt_mod.o predefined_lattices.mod

clean: tidy
	rm -f $(BINS) $(BINS_H5) $(addprefix $(BINDIR)/,$(BINS) $(BINS_H5))
