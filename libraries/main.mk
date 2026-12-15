# This is the main makefile of hila applications
#  - to be called in application makefiles 
#  - calls platform specific makefiles in directory "platforms" 
#

# -----------------------------------------------------------------------------
# options (added to the app makefile options):
# Use columns 8 and 30 (for -)
#% general make options:
#%     make [..] ARCH=<arch> - compile to architecture 'arch'
#%     make [..] OPTS=".."   - add options to compiler command line, e.g. OPTS="-DGPU_AWARE_COMM"
#%     make list             - list available make targets/arguments
#%     make list-archs       - list machine architectures
#%     make clean            - remove .o and .cpt -files
#%     make cleanall         - clean build directory
#%     make help             - print this help message
#%     Use 'make help ARCH=<arch>'  in order to obtain possible ARCH-specific help
#%
#% Further tunable options:
#%   HILA_DIR=<path>         - path to main hila directory 
#%   DEBUG=1                 - compile with -g, for debugging symbols (if implemented)
#%   EVEN_SITES_FIRST=0      - store sites in logical "typewriter" order, mixing EVEN and ODD
#%         sites. Default layout stores even lattice sites first, enabling efficient
#%         looping over parities (EVEN/ODD).  =0 implies LAYOUT_ON_THE_FLY, EVEN/ODD loops
#%         go through all sites.  Not with GPU_OVERLAP_COMM or AVX
#%   NO_INTERLEAVE=1         - turn off compute during MPI communications (default: on)
#%   LAYOUT_ON_THE_FLY=1     - compute neighbour indices and site coordinates instead of
#%         storing them in per-site arrays (saves memory, esp. on GPUs). Not with
#%         GPU_OVERLAP_COMM or AVX (default: off)
#%   HALO_DEPTH=<n>          - allocate n halo layers per communicated direction, enabling
#%         direct access f[X + k*d], k <= n (default: 1)
#% GPU-relevant options:
#%   GPU_AWARE_COMM=0        - turn off GPU aware MPI (default: on) former (GPU_AWARE_COMM)
#%   GPU_CCL=1               - turn on NCCL/RCCL support for GPU communications (default: off)
#%   GPU_SHMEM=1             - turn on NVSHMEM support for GPU communication (default: off)
#%   GPU_OVERLAP_COMM=1      - enable overlapping GPU communications with computations (default: off)    
#%   GPU_TIMERS=<n>          - GPU timing mode of hila::timer: 0 = host clock only,
#%         1 = GPU events, no synchronization (default), 2 = synchronize GPU at timer calls
#%   GPU_SYNCHRONIZE_TIMERS=1 - old name for GPU_TIMERS=2


# If "make clean", don't worry about targets, platforms and options
ifneq ($(MAKECMDGOALS),clean)
ifneq ($(MAKECMDGOALS),cleanall)

## hilapp binary (HILA_DIR defined in calling Makefile)

HILAPP_DIR := $(HILA_DIR)/hilapp
HILAPP := $(HILAPP_DIR)/bin/hilapp

################

LIBRARIES_DIR := $(HILA_DIR)/libraries
ARCH_DIR := $(LIBRARIES_DIR)/target_arch
HILA_INCLUDE_DIR := $(HILA_DIR)/libraries

ifneq ($(MAKECMDGOALS),help)
ifneq ($(MAKECMDGOALS),list-archs)
  $(info *------------------------ HILA make system --------------------------------*)
  $(info |   "make help"        : general help message                              |)
  $(info |   "make ARCH=<arch>" : compile using 'arch'                              |)
  $(info |   "make list-archs"  : show ARCH= options                                |)
  $(info *--------------------------------------------------------------------------*)
  ifeq ($(wildcard $(HILAPP)),)
    $(info hilapp not found at $(HILAPP))
    $(info - download a prebuilt binary: $(HILAPP_DIR)/get_hilapp.sh)
    $(info - or build it from source (needs llvm/clang development files): make -C $(HILAPP_DIR) install)
    $(error hilapp missing)
  endif
endif
endif

help:
	@echo "-----------------------------------------------------------------------------"
	@echo "hila make options"
	@sed -ne '/@sed/!s/#%//p' $(MAKEFILE_LIST)
	@echo "-----------------------------------------------------------------------------"


list-archs:
	@echo "-----------------------------------------------------------------------------"
	@echo "Machine architecture options - for use in 'make ARCH=<arch>' command"
	@echo
	@cd $(ARCH_DIR); ls -x *.mk | sed s/.mk/'   '/g
	@echo
	@echo "For details, see contents of $(ARCH_DIR)"
	@echo "-----------------------------------------------------------------------------"


# This defines target "list", which lists all make targets in this Makefile
.PHONY: list no_targets__
no_targets__:
list:
	@sh -c "$(MAKE) -p no_targets__ | awk -F':' '/^[a-zA-Z0-9][^\$$#\/\\t=]*:([^=]|$$)/ {split(\$$1,A,/ /);for(i in A) if (A[i]!=\"Makefile\" && A[i]!=\"make[1]\") print A[i]}' | grep -v '__\$$' | sort"


# ARCH needs to be defined. Check.
ifndef ARCH
  $(info ########################################################################)
  $(info Target architecture (ARCH) is not defined.)
  $(info Use "make ARCH=<target-arch>" or define ARCH in application Makefile)
  $(info For available target architectures, use "make list-archs" (or "make help")
  $(info ########################################################################)
  $(error )
endif

.PRECIOUS: build/%.cpt build/%.o

HILA_OBJECTS = \
	build/initialize.o \
	build/input.o \
	build/cmdline.o \
	build/random.o \
	build/lattice.o \
	build/map_node_layout.o \
	build/memalloc.o \
	build/timing.o \
	build/test_gathers.o \
	build/com_mpi.o \
	build/memory_pool.o \
	build/extended.o \
	build/fft.o \
	build/hdf5_file.o

# Remvoved com_simple.o, require MPI

ifeq (,$(wildcard $(ARCH_DIR)/$(ARCH).mk))
  $(info #########################################################################)
  $(info ARCH Makefile "$(ARCH_DIR)/$(ARCH).mk" does not exist.)
  $(info For available target architectures, use "make list-archs" (or "make help"))
  $(info #########################################################################)
  $(error )
endif

# Read in the appropriate platform bits and perhaps extra objects
include $(ARCH_DIR)/$(ARCH).mk

# Define LAYOUT_VECTOR if vector (SUBNODE) layout is desired
ifdef LAYOUT_VECTOR
	HILA_OBJECTS += build/setup_layout_vector.o
	HILA_OPTS += -DSUBNODE_LAYOUT
else
	HILA_OBJECTS += build/setup_layout_generic.o
endif

# To force a full remake when changing platforms or targets
CLEANED_GOALS := $(shell echo ${MAKECMDGOALS} | sed -e 's/ /_/g' -e 's/\//+/g' | cut -c1-60)
LASTMAKE := build/.lastmake.${CLEANED_GOALS}.${ARCH}

$(LASTMAKE): $(MAKEFILE_LIST)
	@mkdir -p build
	-rm -f build/.lastmake.*
	make clean
	touch ${LASTMAKE}

# Then generic makefile options
ifdef EVEN_SITES_FIRST
ifeq ($(EVEN_SITES_FIRST),0)
HILA_OPTS += -DEVEN_SITES_FIRST=0
endif
endif

ifdef LAYOUT_ON_THE_FLY
ifneq ($(LAYOUT_ON_THE_FLY),0)
HILA_OPTS += -DLAYOUT_ON_THE_FLY
endif
endif

ifdef HALO_DEPTH
HILA_OPTS += -DHALO_DEPTH=$(HALO_DEPTH)
endif

ifdef NO_INTERLEAVE
HILAPP_OPTS += --no-interleave
endif

ifdef GPU_TIMERS
HILA_OPTS += -DGPU_TIMERS=$(GPU_TIMERS)
endif

ifdef GPU_SYNCHRONIZE_TIMERS
HILA_OPTS += -DGPU_SYNCHRONIZE_TIMERS=$(GPU_SYNCHRONIZE_TIMERS)
endif

ifdef GPU_AWARE_COMM
ifeq ($(GPU_AWARE_COMM),0)
HILA_OPTS += -DGPU_AWARE_COMM=0
endif
endif

# Use default c++17, can be overruled in Makefile or make command
CPPSTD := c++17 

# Use all headers inside libraries for dependencies
HILA_HEADERS := $(wildcard $(HILA_DIR)/libraries/*/*.h $(HILA_DIR)/libraries/*/*/*.h)
HILA_HEADERS += $(HILA_DIR)/libraries/hila_signatures.h
HILA_HEADERS += $(wildcard src/*.h src/*/*.h)

ALL_DEPEND := $(LASTMAKE) $(HILA_HEADERS)

# A new hilapp may generate different code, so updating it recompiles everything
ALL_DEPEND += $(wildcard $(HILAPP))

HILA_OPTS += -I. -I./src -I$(HILA_INCLUDE_DIR) -I$(HILA_INCLUDE_DIR)/plumbing -I$(HILA_INCLUDE_DIR)/datatypes -I$(HILA_INCLUDE_DIR)/tools

# Add the (possible) std. includes for hilapp
HILAPP_OPTS += $(CUSTOM_HILAPP_OPTS) -std=$(CPPSTD)

APP_OPTS += $(OPTS)

#
#  GIT VERSION: tricks to get correct git version and build date
#  on the file



GIT_SHA_HILA := $(shell cd $(HILA_DIR) ; git rev-parse --short=10 HEAD)
GIT_SHA_APP := $(shell git rev-parse --short=10 HEAD)

ifneq "$(GIT_SHA_HILA)" "$(GIT_SHA_APP)"
HILA_OPTS += -DGIT_SHA_HILA_VALUE=$(GIT_SHA_HILA)
endif

ifneq "$(GIT_SHA_APP)" ""
HILA_OPTS += -DGIT_SHA_VALUE=$(GIT_SHA_APP)
GIT_SHA_FILE := build/.git_sha_number_$(GIT_SHA_APP)

# Force recompilation if git number has changed

$(GIT_SHA_FILE): $(LASTMAKE)
	-rm -f build/.git_sha_number_*
	touch $(GIT_SHA_FILE)

ALL_DEPEND += $(GIT_SHA_FILE)

endif

# Standard rules for creating and building cpt files. These
# build .o files in the build folder by first running them
# through hilapp.
# Source can be at . , ./src,  or under libraries/plumbing
# If your project has more complicated hierarcy, add the rules to the
# project Makefile

build/%.cpt: src/%.cpp Makefile $(MAKEFILE_LIST) $(ALL_DEPEND) $(APP_HEADERS)
	@mkdir -p build
	$(HILAPP) $(HILAPP_OPTS) $(APP_OPTS) $(HILA_OPTS) $< -o $@ $(HILAPP_TRAILING_OPTS)

build/%.cpt: %.cpp Makefile $(MAKEFILE_LIST) $(ALL_DEPEND) $(APP_HEADERS)
	@mkdir -p build
	$(HILAPP) $(HILAPP_OPTS) $(APP_OPTS) $(HILA_OPTS) $< -o $@ $(HILAPP_TRAILING_OPTS)

build/%.o : build/%.cpt
	$(CC) $(APP_OPTS) $(HILA_OPTS) $(CXXFLAGS) $< -c -o $@

build/%.cpt: $(LIBRARIES_DIR)/plumbing/%.cpp $(ALL_DEPEND) $(HILA_HEADERS)
	@mkdir -p build
	$(HILAPP) $(HILAPP_OPTS) $(APP_OPTS) $(HILA_OPTS) $< -o $@ $(HILAPP_TRAILING_OPTS)

build/%.cpt: $(LIBRARIES_DIR)/tools/%.cpp $(ALL_DEPEND) $(HILA_HEADERS)
	@mkdir -p build
	$(HILAPP) $(HILAPP_OPTS) $(APP_OPTS) $(HILA_OPTS) $< -o $@ $(HILAPP_TRAILING_OPTS)

# This one triggers only for cuda targets
build/%.cpt: $(LIBRARIES_DIR)/plumbing/backend_gpu/%.cpp $(ALL_DEPEND) $(HILA_HEADERS)
	@mkdir -p build
	$(HILAPP) $(HILAPP_OPTS) $(APP_OPTS) $(HILA_OPTS) $< -o $@ $(HILAPP_TRAILING_OPTS)

# Separate stanzas for extended, extended.cpp is compiled with no optimizations
build/extended.cpt : $(LIBRARIES_DIR)/datatypes/extended.cpp $(HILA_HEADERS) $(ALL_DEPEND)
	@mkdir -p build
	$(HILAPP) $(HILAPP_OPTS) $(APP_OPTS) $(HILA_OPTS) $< -o $@ $(HILAPP_TRAILING_OPTS)

build/extended.o : build/extended.cpt
	$(CC) $(APP_OPTS) $(HILA_OPTS) $(CXXFLAGS_NOOPT) $< -c -o $@



build/_include_paths : 

endif
endif   # close the "clean" bracket

.PHONY: clean cleanall

clean:
	-rm -f build/*.o build/*.cpt build/.lastmake* build/.git_sha_number*

cleanall:
	-rm -f build/*
