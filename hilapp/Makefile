#%-----------------------------------------------------------------------------
#% Makefile for building the "hilapp" hila lattice preprocessor.
#%
#% This version builds hilapp from "system level" distribution
#%
#% Use:
#%    make help        - print this help text
#%    make [-j N]      - build hilapp to directory hilapp/build
#%    make install     - build and move hilapp to hilapp/bin
#%    make static      - build a statically compiled hilapp.  This can
#%                       be copied to systems without llvm/clang libraries
#%                       (assuming architectures are binary compatible),
#%                       together with directory hilapp/include
#%    make clean       - clean up
#%    make [..] LLVM_VERSION=N   - build using llvm version 
#%                       (assumes llvm-config-N exists)
#%
#%    Building hilapp copies clang's builtin headers (stddef.h etc.)
#%    to hilapp/include, where hilapp finds them.
#%-----------------------------------------------------------------------------
#
# The Makefile variables may be customized, depending on where
# and how you built LLVM & Clang. They can be overridden by setting them on the
# make command line: "make VARNAME=VALUE", etc.

# If you compiled LLVM/CLANG yourself, set 
# LLVM_SRC_PATH to the path to the root of the checked out source code. This
# directory should contain the configure script, the include/ and lib/
# directories of LLVM, Clang in tools/clang/, etc.
# LLVM_SRC_PATH := /usr/lib/llvm-8

# If it is a system distribution (linux), then llvm-config should be installed.
# the chain of reasoning the executable is
# - use LLVM_VERSION if set
# - use 'llvm-config' if found in PATH
# - use 'clang --version' if along PATH
# - use latest 'llvm-config-NN' if found in PATH



# First, let's find out what distro we have
DISTRO := $(shell cat /etc/*-release 2>/dev/null | grep -iE "^(ID=)" | cut -f2 -d"=")

$(info --------------------------------------------------------------)
$(info We are on $(DISTRO) distribution)
$(info --------------------------------------------------------------)

## Then, find out the llvm version, either from LLVM_VERSION variable or
## snooping llvm-config-NN, which must be along PATH

ifdef LLVM_VERSION 

ifeq (, $(shell which llvm-config-$(LLVM_VERSION)))
$(error llvm-config-$(LLVM_VERSION) not found along PATH!)
else
LLVM_PATH := $(shell llvm-config-$(LLVM_VERSION) --prefix)
endif

else   
# Now LLVM_VERSION not set
# Try plain llvm-config
$(info LLVM_VERSION not set, trying llvm-config)
ifneq (, $(shell which llvm-config))
LLVM_PATH := $(shell llvm-config --prefix)
else

# llvm-config not found, next step...
$(info "llvm-config" not found along PATH, trying version from clang.. )
VERSION_FROM_CLANG := $(shell clang --version | head -1 | awk 'BEGIN{FS="version *"} {print $$2}' | awk 'BEGIN{FS="."} {print $$1}' )
ifneq (, $(shell which llvm-config-$(VERSION_FROM_CLANG)))
LLVM_PATH := $(shell llvm-config-$(VERSION_FROM_CLANG) --prefix)
$(info clang version $(VERSION_FROM_CLANG))
else

$(info "clang" failed, trying to glob llvm-config-NN )
LLVM_CONFIG := $(shell ls /*/llvm-config-* | sort | tail -1)
ifeq (, $(shell which $(LLVM_CONFIG)))
$(error No llvm-config-NN found along PATH)
else
LLVM_PATH := $(shell $(LLVM_CONFIG) --prefix)
$(info using $(LLVM_CONFIG))
endif

# else
# $(info "clang" failed, trying llvm-config-$(LLVM_DEFAULT_VERSION) )

# ifeq (, $(shell which llvm-config-$(LLVM_DEFAULT_VERSION)))
# $(info llvm-config or llvm-config-$(LLVM_DEFAULT_VERSION) not found along PATH! )
# $(error Use "make [..] LLVM_VERSION=<N>" )
# else
# LLVM_PATH := $(shell llvm-config-$(LLVM_DEFAULT_VERSION) --prefix)
# endif

endif
endif

# get the llvm version number if not set before
LLVM_VERSION = $(shell $(LLVM_PATH)/bin/llvm-config --version | cut -d. -f1)

endif

## Now LLVM_VERSION is set

LLVM_BIN_PATH := $(LLVM_PATH)/bin

$(info --------------------------------------------------------------)
$(info Type "make help" for help on options)
$(info Using LLVM_PATH = $(LLVM_PATH))
$(info Using LLVM_BIN_PATH = $(LLVM_BIN_PATH))
$(info --------------------------------------------------------------)


# Main part of the Makefile

# CXX has to be a modern C++ compiler that supports C++17. gcc 8 and
# higher or Clang 8 and higher are recommended.  In modern systems either of
# these should work

# CXX := g++
# CXX := clang++
CXX := $(LLVM_BIN_PATH)/clang++

# hilapp needs the builtin headers (stddef.h, stdarg.h, limits.h, intrinsics ...) of the
# clang version it is built with.  These are copied to hilapp/include, where hilapp
# finds them relative to its own location (bin/hilapp or build/hilapp), so that
# a statically linked hilapp can be moved to another machine.  The clang major version
# is written to include/.clang_version.  The build-time location is compiled in as a
# fallback.
CLANG_RESOURCE_DIR := $(shell $(LLVM_BIN_PATH)/clang -print-resource-dir 2>/dev/null)
CLANG_MAJOR_VERSION := $(shell $(LLVM_BIN_PATH)/llvm-config --version | cut -d. -f1)
CLANG_HEADER_DIR := include

ifneq ($(CLANG_RESOURCE_DIR),)
RESOURCE_OPT := -DHILAPP_CLANG_RESOURCE_DIR=\"$(CLANG_RESOURCE_DIR)\"
endif

define copy_clang_headers
	@if [ -f "$(CLANG_RESOURCE_DIR)/include/stddef.h" ]; then \
	  rm -rf $(CLANG_HEADER_DIR) && \
	  cp -RL $(CLANG_RESOURCE_DIR)/include $(CLANG_HEADER_DIR) && \
	  echo $(CLANG_MAJOR_VERSION) > $(CLANG_HEADER_DIR)/.clang_version && \
	  chmod -R g=u $(CLANG_HEADER_DIR) && \
	  echo "Copied clang builtin headers $(CLANG_RESOURCE_DIR)/include to hilapp/$(CLANG_HEADER_DIR)" ; \
	else \
	  echo "WARNING: clang builtin headers not found ($(LLVM_BIN_PATH)/clang -print-resource-dir)," ; \
	  echo "         hilapp/$(CLANG_HEADER_DIR) not created" ; \
	fi
endef

# CXXFLAGS := -fno-rtti -std=c++17 -g
CXXFLAGS := -fno-rtti -std=c++17 -O2


# Directories where stuff is found and built
SRCDIR := src
BUILDDIR := build
BINDIR := bin

# Set some flags for compile
# thse should be present also for own build for llvm/clang
LLVM_CXXFLAGS := `$(LLVM_BIN_PATH)/llvm-config --cxxflags`

###############################################################################
# Select non-static (standard) or static compile 
# Static is useful for portability, the binary hilapp can be copied directly to
# platforms without full llvm/clang development environment.  This unfortunately
# includes many supercomputing environments.
#
# It may be that hilapp does not find all include files needed.  

ifneq ($(findstring static,$(MAKECMDGOALS)),static)
# This branch for non-static compile

LLVM_LDFLAGS := `$(LLVM_BIN_PATH)/llvm-config --ldflags --libs --system-libs`
STATIC := 

else

# Now static target
# option --ignore-libllvm gives all libs as .a -files and libLLVM.so is not included

# llvim-config --system-libs return libz3.so on Debian GNU/linux, which causes link failure
# for static building of hilapp. The first conditional directive remove this unwanted shared object file
# by extended regex. In fact, this pattern will match and remove all *so lib

  ifeq ($(DISTRO), debian)
  LLVM_LDFLAGS := `$(LLVM_BIN_PATH)/llvm-config --ldflags --link-static --libs --system-libs \
                   | sed -E 's/[(\/)[:alpha:][:digit:]_-]+\.(so)//'`
  else

  LLVM_LDFLAGS := `$(LLVM_BIN_PATH)/llvm-config --ldflags --link-static --libs --system-libs`
  endif

STATIC := -static -DUSE_COMPILER_INCLUDES

# and target "static" depends only on hilapp
static:  $(BUILDDIR)/hilapp ; @:

$(info --------------------------------------------------------------)
$(info Building statically linked program, portable )
$(info NOTE: compilation will give warnings about possible glibc incompatibility)
$(info issues when calling 'getpwnam' and 'getpwuid'. This seems to be harmless.)
$(info --------------------------------------------------------------)


endif
# End of dynamic/static linking part
###############################################################################

# These are required when compiling vs. a source distribution of Clang. For
# binary distributions llvm-config --cxxflags gives the right path.
#
# CLANG_INCLUDES := \
#	-I$(LLVM_SRC_PATH)/include \
#	-I$(LLVM_BUILD_PATH)/tools/clang/include \
#	-I$(LLVM_SRC_PATH)/tools/clang/include 

# List of Clang libraries to link. The proper -L will be provided by the
# call to llvm-config
# The whole thing (all -l libs) can be encapslated withing
# -Wl,--start-group
# -l ...
# -Wl,--end-group
# which makes correct order irrelevant.  However, this does not seem
# to work on a mac.  The order below hopefully works
# Apple's linker (ld64) does not accept --start-group/--end-group, but it
# resolves symbols across all archives regardless of order, so the group
# flags are only added on non-Darwin systems.

UNAME_S := $(shell uname -s)
ifeq ($(UNAME_S),Darwin)
  LINK_GROUP_START :=
  LINK_GROUP_END :=
else
  LINK_GROUP_START := -Wl,--start-group
  LINK_GROUP_END := -Wl,--end-group
endif

CLANG_LIBS := \
	$(LINK_GROUP_START) \
	-lclangTooling \
	-lclangASTMatchers \
	-lclangFrontend \
	-lclangDriver \
	-lclangParse \
	-lclangSerialization \
	-lclangSema \
	-lclangEdit \
	-lclangAnalysis \
	-lclangTooling \
	-lclangToolingCore \
	-lclangRewrite \
	-lclangLex \
	-lclangBasic \
	-lclangFrontendTool \
	-lclangRewriteFrontend \
	-lclangStaticAnalyzerFrontend \
	-lclangStaticAnalyzerCheckers \
	-lclangStaticAnalyzerCore \
	-lclangAST \
	-lclangToolingSyntax


# Add new libs if clang version is > 14
compare = $(shell if [ $(1) -gt $(2) ] ; then echo gt ; else echo le ; fi)

ifeq ($(call compare,$(LLVM_VERSION),14),gt)
	CLANG_LIBS += \
		-lclangSupport \
		-lclangAPINotes 
endif

# Libraries split off from the above in newer LLVM versions (e.g. clangOptions from
# clangDriver in LLVM 22-23).  Added if they exist in the LLVM library directory; inside the
# link group an unneeded static library costs nothing.
LLVM_LIBDIR := $(shell $(LLVM_BIN_PATH)/llvm-config --libdir 2>/dev/null)
OPTIONAL_CLANG_LIBS := \
	clangOptions \
	clangDependencyScanning \
	clangAnalysisLifetimeSafety \
	clangScalableStaticAnalysisCore \
	clangScalableStaticAnalysisAnalyses \
	clangScalableStaticAnalysisSourceTransformation \
	clangUnifiedSymbolResolution
CLANG_LIBS += $(foreach lib,$(OPTIONAL_CLANG_LIBS),\
	$(if $(wildcard $(LLVM_LIBDIR)/lib$(lib).a $(LLVM_LIBDIR)/lib$(lib).so),-l$(lib)))

# And close group
CLANG_LIBS += $(LINK_GROUP_END)

# On arch-linux distro clang libraries are all packaged to single libclang-cpp.so
# Arch-linux does not include static libs in the packages, for static build you 
# are on your own. An option is to build static version of LLVM yourself, 
# and libxml2, and ncurses (ln -s libncursesw.a libtinfo.a), and zstd for static libraries.
# then build:
#  $  LIBRARY_PATH="/.../static-build-ncurses/lib/:/.../static-build-libxml2/.libs/:/../static-build-zstd/lib/" make -B -j16 static LLVM_BIN_PATH="your-static-build/llvm/bin"
ifeq ($(DISTRO), arch)
ifeq ($(STATIC),)
	CLANG_LIBS = -lclang-cpp
endif
endif

# Sources for this project


HEADERS = \
  $(SRCDIR)/hilapp.h \
  $(SRCDIR)/generalvisitor.h \
  $(SRCDIR)/toplevelvisitor.h \
  $(SRCDIR)/srcbuf.h \
  $(SRCDIR)/stringops.h \
  $(SRCDIR)/optionsparser.h \
  $(SRCDIR)/idx_expr_evaluator.h \
  ../libraries/hila_signatures.h


OBJECTS = \
  $(BUILDDIR)/hilapp.o \
  $(BUILDDIR)/stringops.o \
  $(BUILDDIR)/codegen.o \
  $(BUILDDIR)/codegen_cpu.o \
  $(BUILDDIR)/codegen_gpu.o \
  $(BUILDDIR)/codegen_avx_new.o \
  $(BUILDDIR)/codegen_openacc.o \
  $(BUILDDIR)/srcbuf.o \
  $(BUILDDIR)/generalvisitor.o \
  $(BUILDDIR)/toplevelvisitor.o \
  $(BUILDDIR)/loop_function.o \
  $(BUILDDIR)/loop_function_visitor.o \
  $(BUILDDIR)/field_function.o \
  $(BUILDDIR)/function_prototype.o \
  $(BUILDDIR)/vectorization_info.o \
  $(BUILDDIR)/depends_on_site_visitor.o \
  $(BUILDDIR)/contains_random_visitor.o \
  $(BUILDDIR)/contains_novector_visitor.o \
  $(BUILDDIR)/contains_loop_local_var_visitor.o \
  $(BUILDDIR)/contains_reduction_var.o \
  $(BUILDDIR)/function_contains_loop_visitor.o \
  $(BUILDDIR)/addrof_and_ref_visitor.o \
  $(BUILDDIR)/optionsparser.o \
  $(BUILDDIR)/sourceloc_utils.o \
  $(BUILDDIR)/idx_expr_evaluator.o \
  $(BUILDDIR)/write_output.o




# Objects compiled with one LLVM version do not link with another one.  Record the LLVM
# installation, version and static/non-static build in a stamp file, which is rewritten
# (and thus all objects recompiled) only when these change.
LLVM_STAMP := $(BUILDDIR)/.llvm_version
LLVM_ID := $(strip $(LLVM_PATH) $(shell $(LLVM_BIN_PATH)/llvm-config --version) $(STATIC))
ifneq ($(LLVM_ID),$(strip $(shell cat $(LLVM_STAMP) 2>/dev/null)))
$(shell mkdir -p $(BUILDDIR) && echo '$(LLVM_ID)' > $(LLVM_STAMP))
endif

$(BUILDDIR)/%.o : $(SRCDIR)/%.cpp ${HEADERS} Makefile $(LLVM_STAMP)
	@mkdir -p $(BUILDDIR)
	$(CXX) -c $(CXXFLAGS) $(STATIC) $(LLVM_CXXFLAGS) $(CLANG_INCLUDES) $< -o $@

$(BUILDDIR)/hilapp: ${OBJECTS} ${STATIC_INCLUDE}
	$(CXX) $(STATIC) $(CXXFLAGS) $(LLVM_CXXFLAGS) $(OBJECTS) \
	$(CLANG_LIBS) $(LLVM_LDFLAGS) -o $@
	$(copy_clang_headers)

install: $(BUILDDIR)/hilapp
	@mkdir -p $(BINDIR)
	mv $(BUILDDIR)/hilapp $(BINDIR)
	chmod g=u $(BINDIR)/hilapp
	$(copy_clang_headers)

# Insert git sha value to the code
GIT_SHA := $(shell git rev-parse --short=8 HEAD)

ifneq "$(GIT_SHA)" "" 

SHA_OPT := -DGIT_SHA_VALUE=$(GIT_SHA)
GIT_SHA_FILE := build/.git_sha_number_$(GIT_SHA)

# Force recompilation if git number has changed

$(GIT_SHA_FILE):
	-rm -f build/.git_sha_number_*
	touch $(GIT_SHA_FILE)

endif

# make separate rule for stringops
$(BUILDDIR)/stringops.o : $(SRCDIR)/stringops.cpp $(HEADERS) Makefile $(GIT_SHA_FILE) $(LLVM_STAMP)
	@mkdir -p $(BUILDDIR)
	$(CXX) -c $(CXXFLAGS) $(STATIC) $(LLVM_CXXFLAGS) $(CLANG_INCLUDES) $(SHA_OPT) $(RESOURCE_OPT) $< -o $@


help:
	@sed -ne '/@sed/!s/#%//p' $(MAKEFILE_LIST)


.PHONY: clean
clean:
	rm -rf $(BUILDDIR)/*
