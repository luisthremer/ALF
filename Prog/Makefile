.PHONY : Compile tidy clean program

# Source files (single source of truth; OBJS and MODS are generated into DEPSFILE)
SRCS = Hamiltonians/LRC_mod.F90 control_mod.F90 Fields_mod.F90 Operator_mod.F90 WaveFunction_mod.F90 observables_mod.F90 \
	ContainerElementBase_mod.F90 DynamicMatrixArray_mod.F90 OpTTypes_mod.F90 OpT_time_dependent.F90 \
	Hamiltonian_main_mod.F90 QDRP_decompose_mod.F90 udv_state_mod.F90 Hop_mod.F90 UDV_WRAP_mod.F90 \
	Predefined_Int_mod.F90 Predefined_Obs_Common_mod.F90 Predefined_Obs_Green_mod.F90 Predefined_Obs_SpinSUN_mod.F90 Predefined_Obs_SpinMz_mod.F90 Predefined_Obs_Den_mod.F90 Predefined_Obs_Int_mod.F90 entanglement_mod.F90 Predefined_Obs_Entanglement_mod.F90 Predefined_Obs_Dimer_mod.F90 Predefined_Obs_mod.F90 Predefined_Latt_mod.F90 Predefined_Hop_mod.F90 Predefined_Trial_mod.F90 \
	wrapul_mod.F90 cgr1_mod.F90 wrapur_mod.F90 cgr2_2_mod.F90 move_decision_mod.F90 upgrade_mod.F90 Set_random_mod.F90 auto_tune_mod.F90 restart_preflight_mod.F90 langevin_step_mod.F90 rng_selection_mod.F90 restart_set_mod.F90 \
	Global_mod.F90 Langevin_HMC_mod.F90 lowrank_update_mod.F90 Trace_updates_mod.F90 replay_mod.F90 Wrapgr_mod.F90 tau_m_mod.F90 tau_p_mod.F90 QMC_runtime_var_mod.F90 qmc_walker_mod.F90 measure_schedule_mod.F90 qmc_sweep_mod.F90 qmc_driver_mod.F90 qmc_setup_mod.F90 \
	qmc_hooks_mod.F90 program_variant_mod.F90 tempering_mod.F90 model_identity_mod.F90 qmc_init_mod.F90 main.F90
# operator matrix routines (moved here from Libraries/Modules by ticket #6)
SRCS += Mat_subroutines_mod.F90
# flavours that follow from another one (device builds)
SRCS += flavour_symmetry_mod.F90
# host variant of the slot measure (ticket #27)
SRCS += measure_mod.F90
# Predefined_Obs helpers of the formulas models wrote inline, and their device modes (ticket #28)
SRCS += Predefined_Obs_Device_mod.F90 Predefined_Obs_Scal_mod.F90 Predefined_Obs_Dimer_lattice_mod.F90 Predefined_Obs_SpinDen_mod.F90 Predefined_Obs_Parity_mod.F90 Predefined_Obs_Recon_mod.F90
# stabilisation dispatcher and its schemes (ticket #24)
SRCS += stabilisation_mod.F90 householder_qr_mod.F90
SRCS += time_displaced_mod.F90
# slot langevin_forces (ticket #29)
SRCS += slot_forces_mod.F90
# program variant device path (ALF_GPU): offers the device variants, sets up and releases the device state (ticket #30)
SRCS += device_path_mod.F90
# sweep shell
# Branches of parallel steps each replace one reserved line; lines that are not adjacent merge without conflict.
SRCS += slice_update_mod.F90
#
#
SRCS += slice_stabilise_mod.F90
#
#
SRCS += slice_measure_mod.F90
#
#
SRCS += tau_walk_mod.F90
#
#
SRCS += visit_mod.F90
#
#
SRCS += weight_phase_mod.F90 stack_rebuild_mod.F90
#
#
SRCS += qmc_group_mod.F90 group_schedule_mod.F90 model_turn_mod.F90
#
#
SRCS += shell_trace_mod.F90
#
#
ifneq ($(strip $(ALF_GPU)),)
# device engine: the numerics of every sweep step for a walker group
SRCS += dev_kernels_mod.F90 dev_hop_mod.F90 dev_group_mod.F90 dev_stack_mod.F90 dev_tile_kernels_mod.F90 dev_tile_mod.F90 dev_update_mod.F90 dev_tau_mod.F90 dev_obs_kernels_mod.F90 dev_obs_plan_mod.F90 dev_measure_mod.F90 dev_engine_mod.F90
endif

# Stamp file holding the value of ALF_GPU: a change (none <-> host) regenerates $(DEPSFILE) and rebuilds all Prog
# objects (the macro -DALF_GPU alters them), so a tree can be switched without 'make clean'.
ALF_GPU_STAMP := .alf_gpu_stamp
# Include the T344-2 result so a configuration change cannot reuse an unsafe object.
ALF_PROG_STAMP_VALUE := $(strip $(ALF_GPU) $(ALF_FLAGS_OPERATOR))
ALF_GPU_STAMP_UPD := $(shell echo '$(ALF_PROG_STAMP_VALUE)' | cmp -s - $(ALF_GPU_STAMP) 2>/dev/null || echo '$(ALF_PROG_STAMP_VALUE)' > $(ALF_GPU_STAMP))

# Sources may sit in any sub-folder: SRCS names them without the folder, make finds them through VPATH,
# gen_deps.py --search finds them too (and stops on a name found twice). Objects and .mod files stay here.
# -I. in the compile rule: a source in a sub-folder still includes the generated git.h, Hamiltonians_*.h here.
VPATH := $(shell find . -type d ! -path '*/.*')

# Dependency helper variables
DEPSFILE := .deps.mk
DEPSGEN := ./gen_deps.py
HAM_LIST_D := $(wildcard Hamiltonians.list.d/*)

all: program

# OBJS and MODS are auto-generated into $(DEPSFILE) by gen_deps.py
-include $(DEPSFILE)

program: ALF.out

# The program is linked into build/bin/ (not tracked); Prog/ALF.out is a relative symbolic link to it, so every old
# path keeps working. A link is resolved by the file system, so it works from any shell or program.
BINDIR := ../build/bin

$(BINDIR):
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

# Libraries (KNOWN_ISSUES.md, MK): every object is rebuilt when a .mod file of Libraries/Modules changes
# (gfortran rewrites a .mod only when the module interface changes), and ALF.out is relinked when an
# archive changes. The lists are empty when the libraries are not built yet.
$(OBJS): $(wildcard ../Libraries/Modules/*.mod)
$(BINDIR)/ALF.out: $(wildcard ../Libraries/Modules/modules_90.a ../Libraries/libqrref/libqrref.a)

OHAM := $(shell ./parse_ham.py --print_obj_list 2>/dev/null)

Hamiltonian_main_mod.o: Hamiltonians_interface.h Hamiltonians_case.h

$(OHAM): .parse_parameters Hamiltonian_main_mod.o

qmc_setup_mod.o: git.h
qmc_init_mod.o: git.h

# Regenerate git.h whenever the commit hash, branch, or dirty state changes.
# .git/HEAD changes on branch switch; .git/index changes on commit/stage.
# $(SRCS) catches unstaged modifications that flip the -dirty suffix.
git.h: $(wildcard ../.git/HEAD ../.git/index) $(SRCS)
	./Git_config.sh

# The model files too: a parameter added to a model needs a new reader
.parse_parameters: Hamiltonians.list $(HAM_LIST_D) parse_ham.py parse_ham_mod.py $(shell ./parse_ham.py --print_src_list 2>/dev/null)
	@echo "Parsing Hamiltonian parameters"
	./parse_ham.py --create_read_write_par
	@touch $@

Hamiltonians_interface.h: Hamiltonians.list $(HAM_LIST_D)
	./parse_ham.py --create_hamiltonians_interface

Hamiltonians_case.h: Hamiltonians.list $(HAM_LIST_D)
	./parse_ham.py --create_hamiltonians_case

# The order-only prerequisite (after |) guarantees .echo_compile_mods is built
# before any .o file under parallel make (-j N), so the banner appears first.
# Because it is order-only, Make never timestamps .echo_compile_mods against
# the .o files, so it never triggers recompilation.
%.o: %.F90 $(ALF_GPU_STAMP) | .echo_compile_mods
	$(ALF_FC) -c $(ALF_FLAGS_PROG) $(if $(filter Operator_mod.o,$@),$(ALF_FLAGS_OPERATOR)) -I. -o $@ $<

# Generate dependency file that maps object files to the object(s) providing
# the Fortran modules they USE. This enables correct parallel builds.
$(DEPSFILE): $(ALF_GPU_STAMP) $(SRCS) $(DEPSGEN) Hamiltonians.list $(HAM_LIST_D) $(shell ./parse_ham.py --print_src_list)
	python3 $(DEPSGEN) --search . $(SRCS) $(shell ./parse_ham.py --print_src_list) > $@.tmp && mv $@.tmp $@

tidy: $(DEPSFILE)
	rm -f $(OBJS) $(OHAM) $(MODS) hamiltonian*.mod hamiltonian*.smod $(DEPSFILE) .echo_compile_mods $(ALF_GPU_STAMP)
	rm -f $(foreach m,dev_kernels_mod dev_hop_mod dev_group_mod dev_stack_mod dev_tile_kernels_mod dev_tile_mod dev_update_mod dev_tau_mod dev_obs_kernels_mod dev_obs_plan_mod dev_measure_mod dev_engine_mod,$(m).o $(m).mod)
	rm -f git.h .parse_parameters Hamiltonians_interface.h Hamiltonians_case.h Hamiltonians/Hamiltonian_*_read_write_parameters.F90

clean: tidy
	rm -f "ALF.out" "$(BINDIR)/ALF.out"

# Stamp file: printed once when the dependency file is (re-)generated, then
# touched so Make can track whether the echo has already fired.  Deleted by
# tidy/clean so the banner reappears on the next fresh build.
.echo_compile_mods: $(DEPSFILE)
	@echo "Compiling program modules"
	@touch $@
