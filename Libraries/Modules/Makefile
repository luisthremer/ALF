.PHONY : lib clean

# Build output (issue #304): the archive and the shared libraries go to build/lib/, objects to build/obj/lib/, .mod files
# to build/mod/lib/ (not tracked). ALF_MODDIR_FLAG (configure.sh) is the module-folder flag of the compiler (-J, -module).
LIBDIR := ../../build/lib
OBJDIR := ../../build/obj/lib
MODDIR := ../../build/mod/lib
LIB = $(LIBDIR)/modules_90.a
MODFLAGS = $(ALF_MODDIR_FLAG) $(MODDIR) -I$(MODDIR)

SRCS = accel_config_mod.F90 \
	accel_coverage_mod.F90 \
	accel_kernels_mod.F90 \
	accel_slot_mod.F90 \
	accelerate_mod.F90 \
	alf_hdf5_mod.F90 \
	check_omp_num_threads_mod.F90 \
	comm_mod.F90 \
	config_text_mod.F90 \
	debug_config_mod.F90 \
	device_memory_mod.F90 \
	files_mod.F90 \
	io_adapter_mod.F90 \
	iso8601_datetime_mod.F90 \
	lattices_interface_mod.F90 \
	lattices_v3_mod.F90 \
	linalg_mod.F90 \
	matrix_mod.F90 \
	mpi_shared_mem_mod_v2.F90 \
	mymats_mod.F90 \
	natural_constants_mod.F90 \
	precdef_mod.F90 \
	random_wrap_mod.F90 \
	runtime_error_mod.F90 \
	slot_propagate_mod.F90 \
	slot_measure_mod.F90 \
	slot_local_update_mod.F90

# The backend of the build (ticket #19): one technology set per build. Each file below provides the module accel_backend_mod
# (Backend_install, BACKEND_NAME), whose variants Accel_init of accelerate_mod installs; GPU=none and GPU=host: the host backend.
ACCEL_BACKEND = accel_backend_host_mod.F90

# GPU=intel (configure.sh): oneMKL device backend of linalg_mod
ifeq ($(strip $(ALF_GPU)),intel)
SRCS += linalg_onemkl_mod.F90 alfsb_mod.F90 alf_vxb_mod.F90 sycl_kernels_mod.F90
HXOBJ = $(OBJDIR)/alf_vxb_hostexec.o
ACCEL_BACKEND = accel_backend_sycl_onemkl_mod.F90
SHIMOBJ = $(OBJDIR)/linalg_sycl_shim.o
BLKLIB = $(LIBDIR)/libalfsb.so
endif

# GPU=host: host reference backend of the native vertex-block kernel (P2.13)
ifeq ($(strip $(ALF_GPU)),host)
SRCS += alf_vxb_mod.F90
NVOBJS = $(OBJDIR)/alf_vxb_host.o
HXOBJ = $(OBJDIR)/alf_vxb_hostexec.o
endif

# CUDA backend of linalg_mod (GPU=nvidia only)
ifeq ($(strip $(ALF_GPU)),nvidia)
SRCS += linalg_cuda_mod.F90 alf_vxb_mod.F90
HXOBJ = $(OBJDIR)/alf_vxb_hostexec.o
ACCEL_BACKEND = accel_backend_cuda_mod.F90
# P2.13: native vertex-block kernel (alf_vxb_cuda.cu + alf_vxb_body.h), nvcc of the NVHPC SDK; arch from ALF_GPU_CC (cc80 -> sm_80)
VXB_SM := $(shell echo "$(if $(ALF_GPU_CC),$(ALF_GPU_CC),cc80)" | sed -e 's/^cc\([0-9]*\).*/\1/')
# nvcc: the one of the CUDA version named in ALF_GPU_CC (e.g. cc80,cuda12.6, the version of the link step), else nvcc on the
# PATH, else the SDK's cuda/bin (the NVHPC containers put only compilers/bin on the PATH)
NVHPC_BIN := $(dir $(shell command -v nvfortran 2>/dev/null || command -v pgfortran 2>/dev/null))
VXB_CUDAV := $(shell echo "$(ALF_GPU_CC)" | sed -n -e 's/.*cuda\([0-9.]*\).*/\1/p')
NVCC ?= $(firstword $(if $(VXB_CUDAV),$(wildcard $(NVHPC_BIN)../../cuda/$(VXB_CUDAV)/bin/nvcc)) $(shell command -v nvcc 2>/dev/null) \
        $(wildcard $(NVHPC_BIN)../../cuda/bin/nvcc) $(wildcard $(NVHPC_BIN)../../cuda/*/bin/nvcc))
# no nvcc: a stub (alf_vxb_none.c) that reports the native kernel as not built; the run has no vertex blocks (standard device path)
NVOBJS = $(OBJDIR)/$(if $(NVCC),alf_vxb_cuda.o,alf_vxb_none.o)
endif

# GPU=amd (configure.sh exports ALF_GPU=amd): the HIP device path of linalg_mod (Fortran layer, C++ hipBLAS/hipSOLVER shim,
# HIP kernels and QR); ROCM_PATH and ALF_AMD_ARCH come from configure.sh
ifeq ($(ALF_GPU),amd)
SRCS += linalg_hip_mod.F90 alf_hipk_mod.F90 alf_vxb_mod.F90 hip_omp_kernels_mod.F90
HXOBJ = $(OBJDIR)/alf_vxb_hostexec.o
ACCEL_BACKEND = accel_backend_hip_mod.F90
ALF_AMD_ARCH ?= gfx90a
ROCM_INC ?= $(if $(ROCM_PATH),$(ROCM_PATH),/opt/rocm)/include
HIPCC ?= $(if $(ROCM_PATH),$(ROCM_PATH),/opt/rocm)/bin/hipcc
HIPOBJS = $(addprefix $(OBJDIR)/,alf_la_hip_shim.o alf_hip_kernels.o alf_hip_qr.o alf_vxb_hip.o)
endif

SRCS += $(ACCEL_BACKEND)

# Sources sit in the role folders of Libraries/ (common, parallel, io, lattice, linalg, accelerate/backends/<technology>;
# see Libraries/README.md). Sources may sit in any sub-folder of Libraries/: SRCS and the rules name them without the folder, make finds
# them through VPATH, gen_deps.py --search finds them too (and stops on a name found twice). Objects, .mod files
# and the archives go to build/ (above). SRCINC lets a C/C++ source include a header from another folder.
SRCDIRS := $(shell find .. -type d ! -path '*/.*')
VPATH := $(SRCDIRS)
SRCINC := $(addprefix -I,$(SRCDIRS))

# Dependency helper variables
DEPSFILE := $(OBJDIR)/.deps.mk
DEPSGEN := ../../Prog/gen_deps.py

lib: $(LIB) $(LIBDIR)/libfakeintel.so $(BLKLIB)

$(LIBDIR):
	mkdir -p $@

# OBJS and MODS are auto-generated into $(DEPSFILE) by gen_deps.py
-include $(DEPSFILE)

$(OBJDIR) $(MODDIR):
	mkdir -p $@

# Objects, .mod files and archives that a build from before build/ left here: a compiler reads a .mod file of the current folder
# before the one in build/mod, so they are removed before the first compile (the build writes none here; they are never
# tracked). A recipe, not $(shell): make -n removes nothing.
LEGACY_OUT := $(wildcard *.o *.mod *.smod .deps.mk modules_90.a libfakeintel.so libalfsb.so)
ifneq ($(strip $(LEGACY_OUT)),)
LEGACY := legacy_out
.PHONY: legacy_out
legacy_out:
	@echo "Removing build output of the old layout from Libraries/Modules/"
	find . -maxdepth 1 -type f \( -name '*.o' -o -name '*.mod' -o -name '*.smod' -o -name .deps.mk -o -name modules_90.a \
		-o -name libfakeintel.so -o -name libalfsb.so \) -exec rm -f {} +
endif

$(LIB): $(DEPSFILE) $(OBJS) $(SHIMOBJ) $(HIPOBJS) $(NVOBJS) $(HXOBJ) | $(LIBDIR)
	ar -r $(LIB) $(OBJS) $(SHIMOBJ) $(HIPOBJS) $(NVOBJS) $(HXOBJ)

$(OBJDIR)/alf_vxb_none.o: alf_vxb_none.c | $(OBJDIR)
	$(CC) -O2 -c $< -o $@
$(OBJDIR)/alf_vxb_host.o: alf_vxb_host.cpp alf_vxb_body.h | $(OBJDIR)
	$(CXX) -O2 -std=c++17 -fno-exceptions $(SRCINC) -c $< -o $@
# gpu_vxb_host (#56): the same body on one host thread, every GPU build; no fast-math (icpx defaults to -fp-model=fast, so
# precise is asked for; FMA contraction inside an expression may still happen, as in the device kernel: the host chain is not
# bitwise to it, the decisions are compared). Portable by default; VXH_ARCH=-march=native (make or environment) tunes the object to
# the build host's CPU: 13-18 % faster host chain on the Max 1550 nodes, but SIGILL on a CPU without those instructions, so only
# where the build host has the compute nodes' CPU (SuperMUC-NG Phase 2: login = compute, Xeon 8480L)
VXH_ARCH ?=
VXH_FP := $(if $(findstring icpx,$(CXX)),-fp-model=precise,)
$(OBJDIR)/alf_vxb_hostexec.o: alf_vxb_hostexec.cpp alf_vxb_body.h | $(OBJDIR)
	$(CXX) -O3 $(VXH_ARCH) $(VXH_FP) -std=c++17 -fno-exceptions $(SRCINC) -c $< -o $@
$(OBJDIR)/alf_vxb_cuda.o: alf_vxb_cuda.cu alf_vxb_body.h | $(OBJDIR)
	$(NVCC) -O3 -std=c++17 -arch=sm_$(VXB_SM) $(SRCINC) -c $< -o $@

$(OBJDIR)/alf_la_hip_shim.o: alf_la_hip_shim.cpp | $(OBJDIR)
	g++ -O2 -std=c++17 -D__HIP_PLATFORM_AMD__ -I$(ROCM_INC) -c $< -o $@
$(OBJDIR)/alf_hip_kernels.o: alf_hip_kernels.hip.cpp | $(OBJDIR)
	$(HIPCC) -O2 --offload-arch=$(ALF_AMD_ARCH) -I$(ROCM_INC) -c $< -o $@
$(OBJDIR)/alf_hip_qr.o: alf_hip_qr.hip.cpp | $(OBJDIR)
	$(HIPCC) -O2 --offload-arch=$(ALF_AMD_ARCH) -I$(ROCM_INC) -c $< -o $@
$(OBJDIR)/alf_vxb_hip.o: alf_vxb_hip.hip.cpp alf_vxb_body.h | $(OBJDIR)
	$(HIPCC) -O2 -std=c++17 --offload-arch=$(ALF_AMD_ARCH) -I$(ROCM_INC) $(SRCINC) -c $< -o $@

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

$(OBJDIR)/%.o: %.F90 | $(OBJDIR) $(MODDIR) $(LEGACY)
	$(ALF_FC) -c $(ALF_FLAGS_MODULES) $(MODFLAGS) -o $@ $<

$(LIBDIR)/libfakeintel.so: fakeintel.c | $(LIBDIR)
	@for cc in gcc clang icc icx cc; do \
		if command -v $$cc > /dev/null 2>&1; then \
			$$cc -shared -fPIC -o $@ $<; \
			break; \
		fi; \
	done; \
	if [ ! -f $@ ]; then \
		echo "No C compiler found, libfakeintel.so not created." 1>&2; \
	fi

$(OBJDIR)/linalg_sycl_shim.o: linalg_sycl_shim.cpp | $(OBJDIR)
	icpx -fsycl -O2 -std=c++17 $(ALF_SYCL_FLAGS) -I$(MKLROOT)/include -c $< -o $@

# SYCL kernels of the asynchronous block path (gpu_lowrank_mod): a shared library, because the device code of user SYCL kernels is
# registered with the SYCL runtime only when the sycl driver links it (an ifx-linked object gives "No kernel named ... was found")
$(LIBDIR)/libalfsb.so: linalg_sycl_blk.cpp alf_vxb_sycl.cpp alf_vxb_body.h | $(LIBDIR)
	icpx -fsycl -fPIC -shared -O2 -std=c++17 $(ALF_SYCL_FLAGS) $(SRCINC) -I$(MKLROOT)/include $(filter %.cpp,$^) -o $@ -qmkl -lmkl_sycl_blas

$(DEPSFILE): $(SRCS) $(DEPSGEN) | $(OBJDIR)
	python3 $(DEPSGEN) --search .. --objdir '$$(OBJDIR)' $(SRCS) > $@.tmp && mv $@.tmp $@

# the objects of libqrref sit in build/obj/lib/qrref/ (Libraries/libqrref/Makefile)
clean:
	rm -f $(OBJDIR)/*.o $(DEPSFILE) $(LIB) $(LIBDIR)/libfakeintel.so $(LIBDIR)/libalfsb.so
	rm -rf ../../build/mod/lib
	# archive and libraries of a build from before build/lib
	rm -f modules_90.a libfakeintel.so libalfsb.so

#unused modules: natural_constants
#unused, except for in Prog/FFA_Orginals/: precdef
