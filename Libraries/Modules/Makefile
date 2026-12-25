.PHONY : lib clean

LIB=modules_90.a

SRCS = accel_config_mod.F90 \
	accel_coverage_mod.F90 \
	accel_slot_mod.F90 \
	accelerate_mod.F90 \
	alf_hdf5_mod.F90 \
	check_omp_num_threads_mod.F90 \
	comm_mod.F90 \
	config_text_mod.F90 \
	debug_config_mod.F90 \
	device_memory_mod.F90 \
	files_mod.F90 \
	fs_mod.F90 \
	group_ctx_mod.F90 \
	identity_text_mod.F90 \
	io_adapter_mod.F90 \
	io_adapter_restart_smod.F90 \
	iso8601_datetime_mod.F90 \
	lattices_interface_mod.F90 \
	lattices_v3_mod.F90 \
	linalg_mod.F90 \
	matrix_mod.F90 \
	mpi_shared_mem_mod_v2.F90 \
	mymats_mod.F90 \
	natural_constants_mod.F90 \
	precdef_mod.F90 \
	philox_mod.F90 \
	random_wrap_mod.F90 \
	restart_schema_mod.F90 \
	restart_text_mod.F90 \
	walker_report_mod.F90 \
	field_state_mod.F90 \
	runtime_error_mod.F90 \
	vertex_rules_mod.F90 \
	slot_propagate_mod.F90 \
	slot_measure_mod.F90 \
	slot_local_update_mod.F90

# The backend of the build (ticket #19): one technology set per build. Each file below provides the module accel_backend_mod
# (Backend_install, BACKEND_NAME), whose variants Accel_init of accelerate_mod installs; GPU=none and GPU=host: the host backend.
ACCEL_BACKEND = accel_backend_host_mod.F90

# GPU=intel (configure.sh): oneMKL device backend of linalg_mod
ifeq ($(strip $(ALF_GPU)),intel)
SRCS += linalg_onemkl_mod.F90
ACCEL_BACKEND = accel_backend_sycl_onemkl_mod.F90
SHIMOBJ = linalg_sycl_shim.o
endif

# GPU=host: the vendor-free la_* (linalg_offload_mod) are compiled, not installed: their unit tests run the device code on the host, with one thread per target region (QCF1)
ifeq ($(strip $(ALF_GPU)),host)
SRCS += linalg_offload_mod.F90
linalg_offload_mod.o: ALF_FLAGS_MODULES += -DALF_OMP_SERIAL_TARGET
endif

# GPU=offload: no vendor library and no vendor compiler
ifeq ($(strip $(ALF_GPU)),offload)
SRCS += linalg_offload_mod.F90
ACCEL_BACKEND = accel_backend_openmp_offload_mod.F90
endif

# CUDA backend of linalg_mod (GPU=nvidia only)
ifeq ($(strip $(ALF_GPU)),nvidia)
SRCS += linalg_cuda_mod.F90
ACCEL_BACKEND = accel_backend_cuda_mod.F90
endif

# GPU=amd (configure.sh exports ALF_GPU=amd): the HIP device path of linalg_mod (Fortran layer, C++ hipBLAS/hipSOLVER shim,
# HIP kernels and QR); ROCM_PATH and ALF_AMD_ARCH come from configure.sh
ifeq ($(ALF_GPU),amd)
SRCS += linalg_hip_mod.F90 alf_hipk_mod.F90
ACCEL_BACKEND = accel_backend_hip_mod.F90
ALF_AMD_ARCH ?= gfx90a
ROCM_INC ?= $(if $(ROCM_PATH),$(ROCM_PATH),/opt/rocm)/include
HIPCC ?= $(if $(ROCM_PATH),$(ROCM_PATH),/opt/rocm)/bin/hipcc
HIPOBJS = alf_la_hip_shim.o alf_hip_kernels.o alf_hip_qr.o
endif

SRCS += $(ACCEL_BACKEND)

# Builds that compile and link with offload flags: only these may name omp_target_is_present. The other builds, GPU=host included,
# need not have it: ifx without offload flags does not link the library that provides it (omp_capabilities.inc)
ifneq ($(filter intel nvidia amd offload,$(strip $(ALF_GPU))),)
accelerate_mod.o linalg_offload_mod.o: ALF_FLAGS_MODULES += -DALF_OMP_OFFLOAD
endif

# Sources sit in the role folders of Libraries/ (common, parallel, io, lattice, linalg, accelerate/backends/<technology>;
# see Libraries/README.md). Sources may sit in any sub-folder of Libraries/: SRCS and the rules name them without the folder, make finds
# them through VPATH, gen_deps.py --search finds them too (and stops on a name found twice). Objects, .mod files
# and the archives stay here. SRCINC lets a C/C++ source include a header from another folder.
SRCDIRS := $(shell find .. -type d ! -path '*/.*')
VPATH := $(SRCDIRS)
SRCINC := $(addprefix -I,$(SRCDIRS))

# Dependency helper variables
DEPSFILE := .deps.mk
DEPSGEN := ../../Prog/gen_deps.py

lib: $(LIB) libfakeintel.so

# OBJS and MODS are auto-generated into $(DEPSFILE) by gen_deps.py
-include $(DEPSFILE)

$(LIB): $(DEPSFILE) $(OBJS) $(SHIMOBJ) $(HIPOBJS) alf_fs.o
	ar -r $(LIB) $(OBJS) $(SHIMOBJ) $(HIPOBJS) alf_fs.o
# POSIX directory listing, fsync and digest of the restart preflight (fs_mod)
alf_fs.o: alf_fs.c
	$(CC) -O2 -c $< -o $@

alf_la_hip_shim.o: alf_la_hip_shim.cpp
	g++ -O2 -std=c++17 -D__HIP_PLATFORM_AMD__ -I$(ROCM_INC) -c $< -o $@
alf_hip_kernels.o: alf_hip_kernels.hip.cpp
	$(HIPCC) -O2 --offload-arch=$(ALF_AMD_ARCH) -I$(ROCM_INC) -c $< -o $@
alf_hip_qr.o: alf_hip_qr.hip.cpp
	$(HIPCC) -O2 --offload-arch=$(ALF_AMD_ARCH) -I$(ROCM_INC) -c $< -o $@
lattices_x86-64.so: ../common/runtime_error_mod.F90 ../lattice/lattices_interface_mod.F90 ../linalg/matrix_mod.F90 ../lattice/lattices_v3_mod.F90
	(make clean)
	gfortran -O3 -march=x86-64 -c ../common/runtime_error_mod.F90
	gfortran -O3 -march=x86-64 -c ../linalg/matrix_mod.F90
	gfortran -O3 -march=x86-64 -c ../lattice/lattices_v3_mod.F90
	gfortran -O3 -march=x86-64 -shared -fPIC ../lattice/lattices_interface_mod.F90 -o lattices_x86-64.so \
			runtime_error_mod.o matrix_mod.o lattices_v3_mod.o

lattices_armv8.4-a.so: ../common/runtime_error_mod.F90 ../lattice/lattices_interface_mod.F90 ../linalg/matrix_mod.F90 ../lattice/lattices_v3_mod.F90
	(make clean)
	gfortran -O3 -march=armv8.4-a -c ../common/runtime_error_mod.F90
	gfortran -O3 -march=armv8.4-a -c ../linalg/matrix_mod.F90
	gfortran -O3 -march=armv8.4-a -c ../lattice/lattices_v3_mod.F90
	gfortran -O3 -march=armv8.4-a -shared -fPIC ../lattice/lattices_interface_mod.F90 -o lattices_armv8.4-a.so \
			runtime_error_mod.o matrix_mod.o lattices_v3_mod.o

# gen_deps.py does not follow submodule parents
io_adapter_restart_smod.o: io_adapter_mod.o

# nor included files: the rules of the local update
vertex_rules_mod.o: vertex_rules.inc

%.o: %.F90
	$(ALF_FC) -c $(ALF_FLAGS_MODULES) -o $@ $<

libfakeintel.so: fakeintel.c
	@for cc in gcc clang icc icx cc; do \
		if command -v $$cc > /dev/null 2>&1; then \
			$$cc -shared -fPIC -o libfakeintel.so $<; \
			break; \
		fi; \
	done; \
	if [ ! -f libfakeintel.so ]; then \
		echo "No C compiler found, libfakeintel.so not created." 1>&2; \
	fi

linalg_sycl_shim.o: linalg_sycl_shim.cpp
	icpx -fsycl -O2 -std=c++17 $(ALF_SYCL_FLAGS) -I$(MKLROOT)/include -c $<

$(DEPSFILE): $(SRCS) $(DEPSGEN)
	python3 $(DEPSGEN) --search .. $(SRCS) > $@.tmp && mv $@.tmp $@

clean: $(DEPSFILE)
	rm -f $(OBJS) $(MODS) *.smod $(LIB) $(DEPSFILE) libfakeintel.so linalg_sycl_shim.o alf_la_hip_shim.o alf_hip_kernels.o alf_hip_qr.o alf_fs.o

#unused modules: natural_constants
#unused, except for in Prog/FFA_Orginals/: precdef
