.PHONY : all tidy clean

# Sources sit in jackknife/ and maxent/; they are named here without the folder (found through VPATH). Build output
# (issue #304): objects go to build/obj/analysis/, .mod files to build/mod/analysis/ (a folder of its own: this
# Predefined_Latt_mod is compiled with other flags than the one of Prog/). The programs are linked into build/bin/;
# Analysis/<name>.out is a relative symbolic link to it, so every old path keeps working.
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

OBJDIR := ../build/obj/analysis
MODDIR := ../build/mod/analysis
# module output and search folder; ALF_MODDIR_FLAG (configure.sh) is the flag of the compiler (-J, -module)
MODFLAGS = $(ALF_MODDIR_FLAG) $(MODDIR) -I$(MODDIR)

BINS= cov_scal.out cov_tau.out cov_tau_ph.out Max_SAC.out cov_eq.out cov_mut.out ana.out
BINS_H5=ana_hdf5.out convert_scal.out convert_latt.out convert_local.out
OBJS1=$(addprefix $(OBJDIR)/,Predefined_Latt_mod.o errors_mod.o ana_mod.o maxent_mod.o maxent_stoch_mod.o maxent_wrapper_mod.o)
# modules without a user program (class C, KNOWN_ISSUES): compiled so that they do not rot
OBJS_UNUSED=$(addprefix $(OBJDIR)/,fourier_mod.o histograms_mod.o histograms_v2_mod.o log_mesh_mod.o)

# Dependency helper variables
DEPSFILE := $(OBJDIR)/.deps.mk
DEPSGEN := ../Prog/gen_deps.py

# Objects and .mod files that a build from before build/ left here: a compiler reads a .mod file of the current folder
# before the one in build/mod, so they are removed before the first compile (the build writes none here; they are never
# tracked). A recipe, not $(shell): make -n removes nothing.
LEGACY_OUT := $(wildcard *.o *.mod .deps.mk)

all: $(DEPSFILE) $(BINS) $(OBJS_UNUSED) $(if $(findstring DHDF5,$(ALF_FLAGS_ANA)),$(BINS_H5))

ifneq ($(strip $(LEGACY_OUT)),)
LEGACY := legacy_out
.PHONY: legacy_out
legacy_out:
	@echo "Removing build output of the old layout from Analysis/"
	find . -maxdepth 1 -type f \( -name '*.o' -o -name '*.mod' -o -name .deps.mk \) -exec rm -f {} +
endif

# OBJS and MODS are auto-generated into $(DEPSFILE) by gen_deps.py
-include $(DEPSFILE)
$(OBJDIR)/ana_mod.o: $(OBJDIR)/Predefined_Latt_mod.o
$(OBJDIR)/cov_eq.o: $(OBJDIR)/Predefined_Latt_mod.o

$(OBJDIR) $(MODDIR):
	mkdir -p $@

$(OBJDIR)/cov_tau_ph.o: cov_tau.F90 $(OBJDIR)/errors_mod.o | $(OBJDIR) $(MODDIR) $(LEGACY)
	$(ALF_FC) -c -o $@ $(ALF_FLAGS_ANA) $(MODFLAGS) -DPartHole $<

# the lattice module of the simulation, in whatever sub-folder of Prog/ it sits
vpath Predefined_Latt_mod.F90 $(shell find ../Prog -type d ! -path '*/.*')
$(OBJDIR)/Predefined_Latt_mod.o: Predefined_Latt_mod.F90 | $(OBJDIR) $(MODDIR) $(LEGACY)
	$(ALF_FC) -c -o $@ $(ALF_FLAGS_ANA) $(MODFLAGS) $<

$(OBJDIR)/%.o: %.F90 | $(OBJDIR) $(MODDIR) $(LEGACY)
	$(ALF_FC) -c -o $@ $(ALF_FLAGS_ANA) $(MODFLAGS) $<

# ALF_LIB_ANA (configure.sh): the libraries without any GPU SDK; the analysis uses no accelerate code
ALF_LIB_ANA ?= $(ALF_LIB)
BINDIR := ../build/bin

$(BINDIR):
	mkdir -p $@

$(addprefix $(BINDIR)/,$(BINS) $(BINS_H5)): $(BINDIR)/%.out: $(OBJS1) $(OBJDIR)/%.o | $(BINDIR)
	$(ALF_FC) -o $@ $^ $(ALF_LIB_ANA)

$(BINS) $(BINS_H5): %.out: $(BINDIR)/%.out
	ln -sf "$(BINDIR)/$@" $@

# A real file Analysis/<name>.out (a build from before build/bin) is always replaced by the link, even when it is newer.
.PHONY: $(shell for f in $(BINS) $(BINS_H5); do [ -f $$f ] && [ ! -L $$f ] && echo $$f; done)

$(DEPSFILE): $(SRCS) $(DEPSGEN) | $(OBJDIR)
	python3 $(DEPSGEN) --search . --objdir '$$(OBJDIR)' $(SRCS) > $(DEPSFILE).tmp && mv $(DEPSFILE).tmp $(DEPSFILE)

tidy:
	rm -rf $(OBJDIR) $(MODDIR)

clean: tidy
	rm -f $(BINS) $(BINS_H5) $(addprefix $(BINDIR)/,$(BINS) $(BINS_H5))
