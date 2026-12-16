.PHONY : Compile tidy clean program

# Source files (single source of truth; OBJS and MODS are generated into DEPSFILE)
SRCS = Hamiltonians/LRC_mod.F90 control_mod.F90 Fields_mod.F90 Operator_mod.F90 WaveFunction_mod.F90 observables_mod.F90 \
	ContainerElementBase_mod.F90 DynamicMatrixArray_mod.F90 OpTTypes_mod.F90 OpT_time_dependent.F90 \
	Hamiltonian_main_mod.F90 QDRP_decompose_mod.F90 udv_state_mod.F90 Hop_mod.F90 UDV_WRAP_mod.F90 \
	Predefined_Int_mod.F90 Predefined_Obs_Common_mod.F90 Predefined_Obs_Green_mod.F90 Predefined_Obs_SpinSUN_mod.F90 Predefined_Obs_SpinMz_mod.F90 Predefined_Obs_Den_mod.F90 Predefined_Obs_Int_mod.F90 entanglement_mod.F90 Predefined_Obs_Entanglement_mod.F90 Predefined_Obs_Dimer_mod.F90 Predefined_Obs_mod.F90 Predefined_Latt_mod.F90 Predefined_Hop_mod.F90 Predefined_Trial_mod.F90 \
	wrapul_mod.F90 cgr1_mod.F90 wrapur_mod.F90 cgr2_2_mod.F90 upgrade_mod.F90 Set_random_mod.F90 \
	Global_mod.F90 Langevin_HMC_mod.F90 lowrank_update_mod.F90 Trace_updates_mod.F90 replay_mod.F90 Wrapgr_mod.F90 tau_m_mod.F90 tau_p_mod.F90 QMC_runtime_var_mod.F90 qmc_walker_mod.F90 qmc_sweep_mod.F90 qmc_driver_mod.F90 qmc_setup_mod.F90 \
	qmc_hooks_mod.F90 program_variant_mod.F90 tempering_mod.F90 qmc_init_mod.F90 main.F90
# operator matrix routines (moved here from Libraries/Modules by ticket #6)
SRCS += Mat_subroutines_mod.F90
# host variant of the slot measure (ticket #27)
SRCS += measure_mod.F90
# Predefined_Obs helpers of the formulas models wrote inline, and their device modes (ticket #28)
SRCS += Predefined_Obs_Device_mod.F90 Predefined_Obs_Scal_mod.F90 Predefined_Obs_Dimer_lattice_mod.F90 Predefined_Obs_SpinDen_mod.F90 Predefined_Obs_Parity_mod.F90 Predefined_Obs_Recon_mod.F90
# stabilisation dispatcher and its schemes (ticket #24)
SRCS += stabilisation_mod.F90 householder_qr_mod.F90
SRCS += time_displaced_mod.F90
# slots langevin_forces and walker_sync (ticket #29)
SRCS += slot_forces_mod.F90 slot_walker_sync_mod.F90 group_fields_mod.F90
# program variant device path (ALF_GPU): offers the device variants, sets up and releases the device state (ticket #30)
SRCS += device_path_mod.F90

# GPU code path (GPU=host or a vendor target in configure.sh sets ALF_GPU): the device mirror module is compiled only then.
# gen_deps.py ignores a "use gpu_state_mod" of a file when no listed source provides it, so GPU=none is unaffected.
ifneq ($(strip $(ALF_GPU)),)
SRCS += gpu_state_mod.F90 gpu_uprof_mod.F90 gpu_wrap_mod.F90 gpu_lowrank_mod.F90 gpu_vxblock_mod.F90 gpu_update_mod.F90 gpu_stab_mod.F90 gpu_measure_mod.F90 gpu_tau_mod.F90 gpu_langevin_mod.F90
# device variant of the stabilisation scheme householder_qr (ticket #25)
SRCS += householder_qr_device_mod.F90
endif

# Build output (issue #304): objects go to build/obj/prog/ (the models to build/obj/prog/Hamiltonians/), .mod and
# .smod files to build/mod/prog/, the generated sources and headers (git.h, git_status.h, Hamiltonians_*.h,
# Hamiltonian_<Name>_read_write_parameters.F90) to build/gen/. The build writes nothing into Prog/ except the link
# ALF.out. ALF_MODDIR_FLAG (configure.sh) is the module-folder flag of the compiler (-J, -module).
BUILD := ../build
OBJDIR := $(BUILD)/obj/prog
MODDIR := $(BUILD)/mod/prog
GENDIR := $(BUILD)/gen
LIBMODDIR := $(BUILD)/mod/lib
MODFLAGS = $(ALF_MODDIR_FLAG) $(MODDIR) -I$(MODDIR) -I$(GENDIR)
# parse_ham.py imports parse_ham_mod.py: no __pycache__ in Prog/
PARSE_HAM := PYTHONDONTWRITEBYTECODE=1 ./parse_ham.py

# Build output that a build from before build/ left in Prog/: a compiler reads a .mod file of the current folder before
# the one in build/mod, and the preprocessor a read_write_parameters file next to its model before the one in
# build/gen, so they are removed before the first compile (the build writes none of them into Prog/; they are never
# tracked). A recipe, not $(shell): make -n removes nothing.
# Only files with these names, in Prog/ and Prog/Hamiltonians/ themselves, and removed by find (a file name with a
# blank cannot make it remove another file).
LEGACY_OUT := $(wildcard *.o *.mod *.smod Hamiltonians/*.o .deps.mk .alf_gpu_stamp .echo_compile_mods .parse_parameters \
	git.h git_status.h Hamiltonians_interface.h Hamiltonians_case.h Hamiltonians/Hamiltonian_*_read_write_parameters.F90)
LEGACY_RM = find . -maxdepth 1 -type f \( -name '*.o' -o -name '*.mod' -o -name '*.smod' -o -name .deps.mk \
	-o -name .alf_gpu_stamp -o -name .echo_compile_mods -o -name .parse_parameters -o -name git.h -o -name git_status.h \
	-o -name Hamiltonians_interface.h -o -name Hamiltonians_case.h \) -exec rm -f {} + ; \
	find Hamiltonians -maxdepth 1 -type f \( -name '*.o' -o -name 'Hamiltonian_*_read_write_parameters.F90' \) -exec rm -f {} +

# Stamp file holding the value of ALF_GPU: a change (none <-> host) regenerates $(DEPSFILE) and rebuilds all Prog
# objects (the macro -DALF_GPU alters them), so a tree can be switched without 'make clean'.
ALF_GPU_STAMP := $(OBJDIR)/.alf_gpu_stamp
ALF_GPU_STAMP_UPD := $(shell mkdir -p $(OBJDIR); echo '$(strip $(ALF_GPU))' | cmp -s - $(ALF_GPU_STAMP) 2>/dev/null || echo '$(strip $(ALF_GPU))' > $(ALF_GPU_STAMP))

# Sources may sit in any sub-folder: SRCS names them without the folder, make finds them through VPATH,
# gen_deps.py --search finds them too (and stops on a name found twice).
VPATH := $(shell find . -type d ! -path '*/.*')

# Dependency helper variables
DEPSFILE := $(OBJDIR)/.deps.mk
DEPSGEN := ./gen_deps.py
HAM_LIST_D := $(wildcard Hamiltonians.list.d/*)
# the sources of the registered models
HAM_SRCS := $(shell $(PARSE_HAM) --print_src_list)
# gen_deps.py emits a per-file vpath for each external model with a flat object name.

all: program

ifneq ($(strip $(LEGACY_OUT)),)
LEGACY := legacy_out
.PHONY: legacy_out
legacy_out:
	@echo "Removing build output of the old layout from Prog/"
	$(LEGACY_RM)
endif

# OBJS and MODS are auto-generated into $(DEPSFILE) by gen_deps.py (objects named $(OBJDIR)/<source>.o)
-include $(DEPSFILE)

program: ALF.out

# The program is linked into build/bin/ (not tracked); Prog/ALF.out is a relative symbolic link to it, so every old
# path keeps working. A link is resolved by the file system, so it works from any shell or program.
BINDIR := $(BUILD)/bin

$(BINDIR) $(MODDIR) $(GENDIR):
	mkdir -p $@

$(BINDIR)/ALF.out: $(DEPSFILE) $(OBJS) | $(BINDIR)
	@echo "Link program"
	$(ALF_FC) -o "$@" $(OBJS) $(ALF_LIB)

ALF.out: $(BINDIR)/ALF.out
	ln -sf "$(BINDIR)/ALF.out" ALF.out

# A real file Prog/ALF.out (a build from before build/bin) is always replaced by the link, even when it is newer.
ifneq ($(shell [ -f ALF.out ] && [ ! -L ALF.out ] && echo real),)
.PHONY: ALF.out
endif

# Libraries (KNOWN_ISSUES.md, MK): every object is rebuilt when a .mod file of the Libraries changes
# (gfortran rewrites a .mod only when the module interface changes), and ALF.out is relinked when an
# archive changes. The lists are empty when the libraries are not built yet.
$(OBJS): $(wildcard $(LIBMODDIR)/*.mod)
$(BINDIR)/ALF.out: $(wildcard $(BUILD)/lib/modules_90.a $(BUILD)/lib/libqrref.a)

# gen_deps.py builds OBJS from SRCS and HAM_SRCS. Keep its exact model object paths,
# including the flat names for absolute and parent-relative sources.
OHAM := $(filter-out $(addprefix $(OBJDIR)/,$(SRCS:.F90=.o)),$(OBJS))

$(OBJDIR)/Hamiltonian_main_mod.o: $(GENDIR)/Hamiltonians_interface.h $(GENDIR)/Hamiltonians_case.h

$(OHAM): $(GENDIR)/.parse_parameters $(OBJDIR)/Hamiltonian_main_mod.o

$(OBJDIR)/qmc_setup_mod.o: $(GENDIR)/git.h
$(OBJDIR)/qmc_init_mod.o: $(GENDIR)/git.h

# Regenerate git.h (and git_status.h) whenever the commit hash, branch, or dirty state changes.
# .git/HEAD changes on branch switch; .git/index changes on commit/stage.
# $(SRCS) catches unstaged modifications that flip the -dirty suffix.
$(GENDIR)/git.h: $(wildcard ../.git/HEAD ../.git/index) $(SRCS) | $(GENDIR)
	./Git_config.sh $(GENDIR)

# The readers are made from the parameter blocks of the model sources: a changed model makes them again (without
# $(HAM_SRCS) here a changed default would be compiled with the old reader). After the old layout is cleaned: both
# remove a reader left next to its model.
$(GENDIR)/.parse_parameters: Hamiltonians.list $(HAM_LIST_D) parse_ham.py parse_ham_mod.py $(HAM_SRCS) | $(GENDIR) $(LEGACY)
	@echo "Parsing Hamiltonian parameters"
	$(PARSE_HAM) --create_read_write_par --out_dir $(GENDIR)
	@touch $@

$(GENDIR)/Hamiltonians_interface.h: Hamiltonians.list $(HAM_LIST_D) | $(GENDIR)
	$(PARSE_HAM) --create_hamiltonians_interface --out_dir $(GENDIR)

$(GENDIR)/Hamiltonians_case.h: Hamiltonians.list $(HAM_LIST_D) | $(GENDIR)
	$(PARSE_HAM) --create_hamiltonians_case --out_dir $(GENDIR)

# The order-only prerequisite (after |) guarantees .echo_compile_mods is built
# before any .o file under parallel make (-j N), so the banner appears first.
# Because it is order-only, Make never timestamps .echo_compile_mods against
# the .o files, so it never triggers recompilation. mkdir: the models have a sub-folder.
# $(GENDIR) too: it is an include folder of every compile, and a strict build (Devel: -Werror) stops on an include
# folder that does not exist yet.
$(OBJDIR)/%.o: %.F90 $(ALF_GPU_STAMP) | $(OBJDIR)/.echo_compile_mods $(MODDIR) $(GENDIR) $(LEGACY)
	@mkdir -p $(@D)
	$(ALF_FC) -c $(ALF_FLAGS_PROG) $(MODFLAGS) -o $@ $<

# Generate dependency file that maps object files to the object(s) providing
# the Fortran modules they USE. This enables correct parallel builds.
$(DEPSFILE): $(ALF_GPU_STAMP) $(SRCS) $(DEPSGEN) Hamiltonians.list $(HAM_LIST_D) $(HAM_SRCS)
	python3 $(DEPSGEN) --search . --objdir '$$(OBJDIR)' $(SRCS) $(HAM_SRCS) > $@.tmp && mv $@.tmp $@

tidy:
	rm -rf ../build/obj/prog ../build/mod/prog ../build/gen

clean: tidy
	rm -f "ALF.out" "$(BINDIR)/ALF.out"

# Stamp file: printed once when the dependency file is (re-)generated, then
# touched so Make can track whether the echo has already fired.  Deleted by
# tidy/clean so the banner reappears on the next fresh build.
$(OBJDIR)/.echo_compile_mods: $(DEPSFILE)
	@echo "Compiling program modules"
	@touch $@
