
# version number
VERSION = $(shell if test -f ../../VERSION.txt ; then grep -v \\\# ../../VERSION.txt ; else echo "Unknown" ; fi )

# here we build the list of modules to be linked in plumedKernel
ifeq ($(MAKECMDGOALS),clean)
selected_modules := $(notdir $(patsubst %/module.yml,%,$(wildcard ../*/module.yml)))
else
selected_modules := $(shell ../maketools/find_modules.sh || echo __INVALID_MODULE_HEADER__)
ifneq ($(filter __INVALID_MODULE_HEADER__,$(selected_modules)),)
$(error Invalid module selection; rerun ./configure and see the diagnostic above)
endif
endif
KERNEL_MODULES := $(addprefix ../,$(selected_modules))

# This adds modules which are built anyway and linked with some ad hoc procedure
DIRS := $(sort ../config ../wrapper ../main  $(KERNEL_MODULES))

# Targets to build links
DIRSLINKS:=$(addsuffix .links,$(DIRS))

# include the machine dependent configuration
ifneq ($(MAKECMDGOALS),clean)
  -include ../../Makefile.conf
endif

ifeq ($(SOEXT),dylib)
  SONAME_OPTION:=-Wl,-install_name
else
  PYTHON_EXTRA_LDFLAGS:=
  SONAME_OPTION:=-Wl,-soname
endif

ifeq ($(use_absolute_soname),yes)
ifeq ($(PLUMED_INSTALL),Install)
  SONAME_INSTALL_PATH:=$(libdir)/
else
  SONAME_INSTALL_PATH:=$(realpath .)/
endif
else
  SONAME_INSTALL_PATH=
endif

# if machine dependent configuration has been found:
ifdef GCCDEP

# source for plumed wrapper
SRC_WRAPPER=../wrapper/PlumedStatic.cpp

# source for plumed dynamic wrapper
SRC_DYNAMIC_WRAPPER=../wrapper/Plumed.c

# source for plumed main program
# this should not be linked into libraries
SRC_MAIN=../main/main.cpp

# source for plumed kernel
# everything else
# (and the .cu files of the modules with toolchain cuda)
SRC_KERNEL := $(shell for dir in $(KERNEL_MODULES) ; do ls $$dir/*.cpp 2>/dev/null ; ls $$dir/*.c 2>/dev/null ; ls $$dir/*.cu 2>/dev/null ; done) ../config/Config$(PLUMED_INSTALL).o

# corresponding objects:
OBJ_WRAPPER := ../wrapper/PlumedStatic.o
OBJ_DYNAMIC_WRAPPER := ../wrapper/Plumed.o
OBJ_MAIN := $(SRC_MAIN:.cpp=.o)
XXX := $(SRC_KERNEL:.cpp=.o)
YYY := $(XXX:.cu=.o)
OBJ_KERNEL := $(YYY:.c=.o)
ALL_OBJ := $(OBJ_KERNEL) $(OBJ_WRAPPER) $(OBJ_DYNAMIC_WRAPPER) $(OBJ_MAIN)

# when calling install-build, libraries in install should be built.
# PLUMED_NAME is just set to $(program_name) instead of plumed
# this allows setting the correct names for the to be installed libraries
ifeq ($(PLUMED_INSTALL),Install)
  PLUMED_LIBDIR:=install/
  PLUMED_NAME=$(program_name)
else
  PLUMED_LIBDIR:=
  PLUMED_NAME=plumed
endif

# plumed kernel
PLUMED_KERNEL := $(PLUMED_LIBDIR)lib$(PLUMED_NAME)Kernel.$(SOEXT)

# shared wrapper for external callers
PLUMED_SHARED_OBJ := $(PLUMED_LIBDIR)lib$(PLUMED_NAME).$(SOEXT)
ifeq ($(SHARED_WRAPPER_DLOPEN),yes)
  PLUMED_SHARED_WRAPPER := $(PLUMED_LIBDIR)PlumedShared.o
  # On older glibc the C++ runtime needs pthread before the kernel is opened.
  PLUMED_SHARED_LINK_LIBS := $(PTHREAD_STARTUP_LIBS) $(sort $(filter -ldl %/libdl.so %/libdl.a,$(LIBS) $(DYNAMIC_LIBS)))
  ifeq ($(strip $(LD_MAIN_RUNPATH)),)
    PLUMED_SHARED_CPPFLAGS := -D__PLUMED_SHARED_KERNEL_SEARCH
  endif
else
  PLUMED_SHARED_WRAPPER := $(OBJ_WRAPPER)
  PLUMED_SHARED_LINK_LIBS := $(PLUMED_KERNEL)
endif

ifeq ($(use_loader_path),yes)
  PLUMED_SHARED_KERNEL_PATH := @loader_path/$(notdir $(PLUMED_KERNEL))
else
  PLUMED_SHARED_KERNEL_PATH := $(SONAME_INSTALL_PATH)$(notdir $(PLUMED_KERNEL))
endif

# plumed wrapper library
ifdef AR_CR
PLUMED_WRAPPER_LIB := $(PLUMED_LIBDIR)lib$(PLUMED_NAME)Wrapper.a
else
PLUMED_WRAPPER_LIB := 
endif

# plumed scripts
PLUMED_SCRIPTS_SH := $(shell cd ../../scripts/ ; ls *.sh 2>/dev/null)
PLUMED_SCRIPTS := $(PLUMED_SCRIPTS_SH:.sh=)
PLUMED_SCRIPTS_EXE := $(addprefix $(PLUMED_LIBDIR)plumed-,$(PLUMED_SCRIPTS))

# use shared executable by default when possible
ifdef SOEXT
  PLUMED_MAIN_STATIC := $(PLUMED_LIBDIR)$(PLUMED_NAME)-static
  PLUMED_MAIN_SHARED := $(PLUMED_LIBDIR)$(PLUMED_NAME)
  PLUMED_MAIN_RUNTIME := $(PLUMED_LIBDIR)$(PLUMED_NAME)-runtime
else
  PLUMED_MAIN_STATIC := $(PLUMED_LIBDIR)$(PLUMED_NAME)
  PLUMED_MAIN_SHARED :=
  PLUMED_MAIN_RUNTIME :=
endif

# check if bindir and libdir are consistent.
# notice that this is not required yet but if we later we want
# to use $ORIGIN based rpaths this would be needed
#ifneq ($(dir $(bindir)),$(dir $(libdir)))
#  $(error bindir $(bindir) and libdir $(libdir) are not consistent, please set them as subdirectories of the same directory)
#endif

.PHONY: all links $(DIRS) $(DIRSLINKS) all-static $(PLUMED_LIBDIR)Plumed.cmake $(PLUMED_LIBDIR)Plumed.inc install $(PLUMED_SCRIPTS_EXE) install-html
.PHONY: link-libs link-all install-link install-build

# update links and objects, then link everything
# (both the libraries in the build directory and those in install/).
all:
	$(MAKE) dirslinks
	$(MAKE) dirs
	$(MAKE) link-all

# Linking step, only. Objects are expected to be up to date (see dirs).
link-libs:
ifdef SOEXT
	$(MAKE) lib
else
	$(MAKE) lib-static
endif

# Notice that the libraries in the build directory and those in install/ share
# the same (already compiled) objects and are linked independently
# so that, with make -j, they can be linked concurrently.
ifneq ($(PLUMED_INSTALL),Install)
link-all: link-libs install-link
else
link-all: link-libs
endif

# The internals interface uses kernel symbols directly.
ifdef SOEXT
  LIBS_PLUMED_KERNEL=-l$(program_name)Kernel
endif

dirs:
	@echo "*** Compiling all directories ***"
	$(MAKE) $(DIRS)

# update links and objects, then link the libraries in install/
# (used by make install, which does not assume that make all has been run).
install-build:
	$(MAKE) dirslinks
	$(MAKE) dirs
	$(MAKE) install-link

# link the libraries in install/ (objects are expected to be up to date, see dirs).
# This is the only step which differs between the build and install versions:
# the objects are shared, only libraries/executables are linked again
# (with different soname, paths, etc).
install-link:
	mkdir -p install/
	$(MAKE) PLUMED_INSTALL=Install link-libs
ifdef LD_RO
	$(MAKE) PLUMED_INSTALL=Install install/kernel.o
endif
ifeq ($(make_static_archive),yes)
	$(MAKE) PLUMED_INSTALL=Install install/lib$(program_name).a
endif
# modulefile
	@cat modulefile.in | \
           sed "s|@_SOEXT_@|$(SOEXT)|" | \
           sed "s|@_program_name_@|$(program_name)|" | \
           sed "s|@_libdir_@|$(libdir)|" | \
           sed "s|@_bindir_@|$(bindir)|" | \
           sed "s|@_includedir_@|$(includedir)|" | \
           sed "s|@_use_absolute_soname_@|$(use_absolute_soname)|" \
	   > install/modulefile
	@cat pkgconfig.in | \
           sed "s|@_SOEXT_@|$(SOEXT)|" | \
           sed "s|@_program_name_@|$(program_name)|" | \
           sed "s|@_libdir_@|$(libdir)|" | \
           sed "s|@_libs_@||" | \
           sed "s|@_private_libs_@|$(LIBS) $(DYNAMIC_LIBS)|" | \
           sed "s|@_bindir_@|$(bindir)|" | \
           sed "s|@_includedir_@|$(includedir)|" | \
           sed "s|@_prefix_@|$(prefix)|" | \
           sed "s|@_exec_prefix_@|$(exec_prefix)|" | \
           sed "s|@_VERSION_@|$(VERSION)|" | \
           sed "s|@_conflicts_@||" | \
           sed "s|@_cppflags_@||" | \
           sed "s|@_extra_@||" \
	   > install/pkgconfig
	@cat pkgconfig.in | \
           sed "s|@_SOEXT_@|$(SOEXT)|" | \
           sed "s|@_program_name_@|$(program_name)|" | \
           sed "s|@_libdir_@|$(libdir)|" | \
           sed "s|@_libs_@|$(LIBS_PLUMED_KERNEL)|" | \
           sed "s|@_private_libs_@|$(LIBS) $(DYNAMIC_LIBS)|" | \
           sed "s|@_bindir_@|$(bindir)|" | \
           sed "s|@_includedir_@|$(includedir)|" | \
           sed "s|@_prefix_@|$(prefix)|" | \
           sed "s|@_exec_prefix_@|$(exec_prefix)|" | \
           sed "s|@_VERSION_@|$(VERSION)|" | \
           sed "s|@_conflicts_@||" | \
           sed "s|@_cppflags_@|$(shell ../maketools/purge-d $(CPPFLAGS))|" | \
           sed "s|@_extra_@| (full version, including internals)|" \
	   > install/pkgconfigInternals
	@cat pkgconfig.in | \
           sed "s|@_SOEXT_@|$(SOEXT)|" | \
           sed "s|@_program_name_@|$(program_name)Wrapper|" | \
           sed "s|@_libdir_@|$(libdir)|" | \
           sed "s|@_libs_@|$(LIBS)|" | \
           sed "s|@_private_libs_@||" | \
           sed "s|@_bindir_@|$(bindir)|" | \
           sed "s|@_includedir_@|$(includedir)|" | \
           sed "s|@_prefix_@|$(prefix)|" | \
           sed "s|@_exec_prefix_@|$(exec_prefix)|" | \
           sed "s|@_VERSION_@|$(VERSION)|" | \
           sed "s|@_conflicts_@||" | \
           sed "s|@_cppflags_@||" | \
           sed "s|@_extra_@| (wrapper-only version, set PLUMED_KERNEL at runtime) |" \
	   > install/pkgconfigWrapper

ifdef LD_RO
install/kernel.o: $(OBJ_KERNEL)
	$(LD_RO) install/kernel.o $(OBJ_KERNEL)
endif

ifeq ($(make_static_archive),yes)
install/lib$(program_name).a: install/kernel.o $(OBJ_WRAPPER)
	rm -f $@
	$(AR_CR) $@ $^
endif

# standard target (according to GNU doc)
# The user manual is built with MkDocs into new-manual/site and installed as user-doc/html,
# which is where "plumed info --user-doc" looks for it and the same layout used online
# (see .ci/push); the manual's link to the developer docs also relies on it.
# When a new user manual is available, remove the previously installed one
# (possibly an old Doxygen manual) before copying it. The legacy user-doc/html and
# user-doc/manual.pdf are no longer built by "make doc" and are not installed.
install-html:
	if test -d ../../new-manual/site ; then rm -fr "$(DESTDIR)$(htmldir)/user-doc" && mkdir -p "$(DESTDIR)$(htmldir)/user-doc/html" && cd ../../new-manual/site && tar cf - . | tar xf - -C "$(DESTDIR)$(htmldir)/user-doc/html/" ; fi
	if test -d ../../developer-doc/html ; then mkdir -p "$(DESTDIR)$(htmldir)" && cd ../../ && tar cf - developer-doc/html | tar xf - -C "$(DESTDIR)$(htmldir)/" ; fi
	if test -d ../../developer-doc/coverage ; then mkdir -p "$(DESTDIR)$(htmldir)" && cd ../../ && tar cf - developer-doc/coverage | tar xf - -C "$(DESTDIR)$(htmldir)/" ; fi

install:
ifdef PLUMED_PREFIX
	@echo "++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++"
	@echo "WARNING: using PLUMED_PREFIX variable is not allowed anymore"
	@echo "         please use the following option at configure time"
	@echo "         ./configure --prefix='$(PLUMED_PREFIX)'"
	@echo "         there is no way to change the suffix at install time"
	@echo "++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++"
endif
ifdef PLUMED_LIBSUFFIX
	@echo "++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++"
	@echo "WARNING: using PLUMED_LIBSUFFIX variable is not allowed anymore"
	@echo "         please use the following option at configure time"
	@echo "         ./configure --program-suffix='_$(PLUMED_LIBSUFFIX)'"
	@echo "         there is no way to change the suffix at install time"
	@echo "++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++"
endif
ifndef program_name
	$(error "it seems Makefile.conf does not define program_name - please configure again!")
endif
ifndef bindir
	$(error "it seems Makefile.conf does not define bindir - please configure again!")
endif
ifndef libdir
	$(error "it seems Makefile.conf does not define libdir - please configure again!")
endif
ifndef includedir
	$(error "it seems Makefile.conf does not define includedir - please configure again!")
endif
ifndef htmldir
	$(error "it seems Makefile.conf does not define htmldir - please configure again!")
endif
ifneq ($(prefix),$(prefix_double_check))
	$(error "with PLUMED 2.5 you cannot change anymore prefix during make install - please configure again!")
endif
	cd ../config ; $(MAKE)
# in principle we should uninstall before install
# however, I think it is safer not to do it here since users could make mistake
# and remove important files by just typing "sudo make install" with a 
# malformed prefix variables
	# $(MAKE) uninstall
	mkdir -p "$(DESTDIR)$(bindir)"
	mkdir -p "$(DESTDIR)$(libdir)"
	mkdir -p "$(DESTDIR)$(libdir)/pkgconfig"
	mkdir -p "$(DESTDIR)$(includedir)/$(program_name)"
	mkdir -p "$(DESTDIR)$(libdir)/$(program_name)/src/lib"
	mkdir -p "$(DESTDIR)$(libdir)/$(program_name)/src/config"
	mkdir -p "$(DESTDIR)$(libdir)/$(program_name)/src/main"
	mkdir -p "$(DESTDIR)$(libdir)/$(program_name)/src/colvar"
# rebuild libraries and main using new target dir
	$(MAKE) install-build
# copy documentation:
ifndef PLUMED_PREPARE_INSTALL
	$(MAKE) install-html
endif
# copy patches and scripts
	cd ../../ ; tar cf - patches scripts | tar xf - -C "$(DESTDIR)$(libdir)/$(program_name)/"
# copy Template.cpp file (we leave it in src/colvar/ for backward compatibility)
	cp ../colvar/Template.cpp "$(DESTDIR)$(libdir)/$(program_name)/src/colvar/"
# mkmpi recompiles the same main used by the standard executables.
	cp ../main/main.cpp "$(DESTDIR)$(libdir)/$(program_name)/src/main/"
# copy compile_options.sh file (we leave it in src/colvar/ for backward compatibility)
# we remove the link_uninstalled= and link_libs_uninstalled= options (see https://github.com/plumed/plumed2/issues/408)
	grep -v -e "^link_uninstalled=" -e "^link_libs_uninstalled=" ../config/compile_options.sh > "$(DESTDIR)$(libdir)/$(program_name)/src/config/compile_options.sh"
	cp ../config/module-build-id "$(DESTDIR)$(libdir)/$(program_name)/src/config/module-build-id"
# copy config.txt file (we leave it in src/colvar/ for backward compatibility)
	cp ../config/config.txt "$(DESTDIR)$(libdir)/$(program_name)/src/config/config.txt"
ifeq ($(make_static_archive),yes)
	cp install/lib$(program_name).a "$(DESTDIR)$(libdir)/"
endif
# also copy .h files into include/ dir
	$(MAKE) install-headers
# install executable
	cp install/"$(program_name)" "$(DESTDIR)$(bindir)/"
# patch file for cross compiling
	cp install/plumed-patch "$(DESTDIR)$(bindir)/$(program_name)-patch"
# config file for cross compiling
	cp install/plumed-config "$(DESTDIR)$(bindir)/$(program_name)-config"
# copy include files for cmake and make
# we leave it in src/lib/ for backward compatibility
	cp install/Plumed.cmake* "$(DESTDIR)$(libdir)/$(program_name)/src/lib/"
	cp install/Plumed.inc* "$(DESTDIR)$(libdir)/$(program_name)/src/lib/"
# other shell-based cltools are copied
	for file in $(PLUMED_SCRIPTS) ; do cp install/plumed-$$file "$(DESTDIR)$(libdir)/$(program_name)/plumed-$$file" ; done
ifdef SOEXT
	cp install/lib"$(program_name)".$(SOEXT) "$(DESTDIR)$(libdir)/"
	cp install/lib"$(program_name)"Kernel.$(SOEXT) "$(DESTDIR)$(libdir)/"
	if test -e install/"$(program_name)"-runtime ; then cp install/"$(program_name)"-runtime "$(DESTDIR)$(libdir)/$(program_name)/plumed-runtime" ; fi
ifdef AR_CR
	cp install/lib$(program_name)Wrapper.a "$(DESTDIR)$(libdir)/"
endif
endif
# modulefile
	cp install/modulefile "$(DESTDIR)$(libdir)/$(program_name)/modulefile"
# pkgconfig files
	cp install/pkgconfig "$(DESTDIR)$(libdir)/pkgconfig/$(program_name).pc"
ifdef AR_CR
	cp install/pkgconfigWrapper "$(DESTDIR)$(libdir)/pkgconfig/$(program_name)Wrapper.pc"
endif
	cp install/pkgconfigInternals "$(DESTDIR)$(libdir)/pkgconfig/$(program_name)Internals.pc"
# vim syntax file
	if test -d ../../vim/syntax ; then mkdir -p "$(DESTDIR)$(libdir)/$(program_name)" && cd ../../ && tar cf - vim/syntax | tar xf - -C "$(DESTDIR)$(libdir)/$(program_name)/" ; fi
	if test -d ../../vim/help ; then mkdir -p "$(DESTDIR)$(libdir)/$(program_name)" && cd ../../ && tar cf - vim/help | tar xf - -C "$(DESTDIR)$(libdir)/$(program_name)/" ; fi
	if test -d ../../vim/templates ; then mkdir -p "$(DESTDIR)$(libdir)/$(program_name)" && cd ../../ && tar cf - vim/templates | tar xf - -C "$(DESTDIR)$(libdir)/$(program_name)/" ; fi
	if test -d ../../vim/autoload ; then mkdir -p "$(DESTDIR)$(libdir)/$(program_name)" && cd ../../ && tar cf - vim/autoload | tar xf - -C "$(DESTDIR)$(libdir)/$(program_name)/" ; fi
	if test -f ../../vim/scripts.vim ; then mkdir -p "$(DESTDIR)$(libdir)/$(program_name)/vim" && cp ../../vim/scripts.vim  "$(DESTDIR)$(libdir)/$(program_name)/vim/" ; fi
# json syntax file
	if test -f ../../json/syntax.json ; then mkdir -p "$(DESTDIR)$(libdir)/$(program_name)/json" && cp ../../json/syntax.json  "$(DESTDIR)$(libdir)/$(program_name)/json/" ; fi
# python installation (rebuild prior to installation so as to discover plumed in path)
ifdef python_bin
	$(MAKE) install-python
	mkdir -p "$(DESTDIR)$(libdir)/$(program_name)/python"
	cp -R install/python/plumed "$(DESTDIR)$(libdir)/$(program_name)/python/"
endif
	$(MAKE) install-bash-completion
	mkdir -p "$(DESTDIR)$(libdir)/$(program_name)/fortran"
	cp ../../fortran/plumed.f90 "$(DESTDIR)$(libdir)/$(program_name)/fortran/"
	cp ../../fortran/plumed_f08.f90 "$(DESTDIR)$(libdir)/$(program_name)/fortran/"
# making everything visible:
	chmod -R go+rX,go-w "$(DESTDIR)$(libdir)/$(program_name)"
	chmod -R go+rX,go-w "$(DESTDIR)$(includedir)/$(program_name)"
	chmod -R go+rX,go-w "$(DESTDIR)$(bindir)/$(program_name)"
	chmod -R go+rX,go-w "$(DESTDIR)$(bindir)/$(program_name)-patch"
ifndef PLUMED_PREPARE_INSTALL
	@echo
	@echo "*** PLUMED has been installed ***"
	@echo
ifdef DESTDIR
	@echo "WARNING: Staged install with DESTDIR = $(DESTDIR)"
endif
	@echo "Install prefix : $(prefix)"
	@echo "Full name      : $(program_name)"
	@echo
	@echo "Setup your environment"
	@echo "- Ensure this is in your execution path         : $(bindir)"
	@echo "- Ensure this is in your include path           : $(includedir)"
ifdef SOEXT
	@echo "- Ensure this is in your library path           : $(libdir)"
	@echo "- Ensure this is in your PKG_CONFIG_PATH path   : $(libdir)/pkgconfig"
	@echo "For runtime binding:"
	@echo "- Set this environment variable                 : PLUMED_KERNEL=$(libdir)/lib$(program_name)Kernel.$(SOEXT)"
endif
	@echo
	@echo "To create a tcl module that sets all the variables above, use this one as a starting point:"
	@echo "$(libdir)/$(program_name)/modulefile"
	@echo
	@echo 'Use "make uninstall" from this configured source tree to remove this installation.'
	@if test -d ../../vim/help ; then echo "A vim plugin can be found here: $(libdir)/$(program_name)/vim/" ; fi
	@if test -d ../../vim/help ; then echo "Copy it to $(HOME)/.vim/ directory" ; fi
	@if test -d ../../vim/help ; then echo "Alternatively:" ; fi
	@if test -d ../../vim/help ; then echo "- Set this environment variable         : PLUMED_VIMPATH=$(libdir)/$(program_name)/vim" ; fi
	@if test -d ../../vim/help ; then echo "- Add the command 'let &runtimepath.=','.\$$PLUMED_VIMPATH' to your .vimrc file" ; fi
	@if test -d ../../vim/help ; then echo "From vim, you can use :set syntax=$(program_name) to enable it" ; fi
ifdef python_bin
	@echo "Add $(libdir)/$(program_name)/python to PYTHONPATH to import plumed."
endif
ifeq ($(program_can_run),no)
	@echo "WARNING: $(program_name) executable will not run on this machine"
	@echo "WARNING: This is normal if you are cross compiling."
	@echo "WARNING: - to patch an MD code use '$(program_name)-patch'"
	@echo "WARNING: - to verify configuration use '$(program_name)-config'"
	@echo "WARNING: - a few other command line tools are available as $(libdir)/$(program_name)/plumed-*"
else ifeq ($(program_can_run_mpi),no)
	@echo "WARNING: $(program_name) executable will not run on this machine"
	@echo "WARNING: unless you invoke it as '$(program_name) --no-mpi'"
	@echo "WARNING: This is normal if this is the login node of a cluster."
	@echo "WARNING: - to patch an MD code now use '$(program_name) --no-mpi patch'"
	@echo "WARNING:   (notice that MPI will be available anyway in the patched code)"
	@echo "WARNING: - all command line tools are available as '$(program_name) --no-mpi name-of-the-tool'"
	@echo "WARNING:   e.g. '$(program_name) --no-mpi driver'"
	@echo "WARNING:   (MPI will be disabled in this case)"
endif

endif

# python interface for the installed version of plumed.
# The kernel library has the installed path hardcoded, so this is built in a separate
# directory (install/python) and not in python/.
# As in python/Makefile, it is only rebuilt when something it depends on changes
# (and not when the C++ code is modified), so that repeated installations are fast.
# The .config file records the settings used for the build and is only updated if they change.
ifdef python_bin
.PHONY: install-python FORCE
FORCE:

install-python: install/python.stamp

install/python.config: FORCE
	@mkdir -p install
	@echo "$(libdir) $(program_name) $(SOEXT) $(python_bin) $(VERSION)" > $@~
	@cmp -s $@~ $@ || cp $@~ $@
	@rm -f $@~

install/python.stamp: ../../python/plumed.c ../../python/plumed.pyx ../../python/cplumed.pxd ../../python/setup.py \
                      ../../python/build_backend.py ../../python/pyproject.toml \
                      ../../python/onlyBuild.sh ../../python/README.rst ../../python/MANIFEST.in \
                      $(wildcard ../../python/plumed/*.py) ../../python/plumed/runtime/__init__.py ../../python/plumed/runtime/cli.py \
                      ../wrapper/Plumed.h ../../VERSION.txt ../../Makefile.conf install/python.config
	$(MAKE) -C ../../python plumed.c
	rm -fr install/python
	cp -pr ../../python install
	cp ../../VERSION.txt install/python/PLUMED_VERSION
	rm -f ./install/python/include/Plumed.h
	cd ./install/python/include/ && cp -s ../../../../wrapper/Plumed.h .
	cd install/python && rm -fr *.so plumed.cpp build dist && \
          unset CXX && unset CC && unset CFLAGS && unset CXXFLAGS && unset LDSHARED && \
          ./onlyBuild.sh -v $(VERSION) -p $(python_bin) \
          -k "$(libdir)/lib$(program_name)Kernel.$(SOEXT)"
	touch $@
endif

# Render the command binding at install time, including configured suffixes.
.PHONY: install-bash-completion uninstall-bash-completion
install-bash-completion:
ifdef BASH_COMPLETION_DIR
	mkdir -p "$(DESTDIR)$(BASH_COMPLETION_DIR)"
	bash -c 'cat "$$1"; printf "\ncomplete -F _plumed -o default -o filenames %q\n" "$$2"' bash-completion bash.completion "$(program_name)" > "$(DESTDIR)$(BASH_COMPLETION_DIR)/$(program_name)"
endif

uninstall-bash-completion:
ifdef BASH_COMPLETION_DIR
	rm -f "$(DESTDIR)$(BASH_COMPLETION_DIR)/$(program_name)"
endif

# Use the same list for the confirmation prompt and the removal commands.
uninstall-files = "$(DESTDIR)$(bindir)/$(program_name)" \
                  "$(DESTDIR)$(bindir)/$(program_name)-patch" \
                  "$(DESTDIR)$(bindir)/$(program_name)-config" \
                  "$(DESTDIR)$(libdir)/pkgconfig/$(program_name).pc" \
                  "$(DESTDIR)$(libdir)/pkgconfig/$(program_name)Internals.pc"
ifdef SOEXT
uninstall-files += "$(DESTDIR)$(libdir)/lib$(program_name).$(SOEXT)" \
                   "$(DESTDIR)$(libdir)/lib$(program_name)Kernel.$(SOEXT)"
ifdef AR_CR
uninstall-files += "$(DESTDIR)$(libdir)/lib$(program_name)Wrapper.a"
endif
endif
ifdef AR_CR
uninstall-files += "$(DESTDIR)$(libdir)/pkgconfig/$(program_name)Wrapper.pc"
endif
ifeq ($(make_static_archive),yes)
uninstall-files += "$(DESTDIR)$(libdir)/lib$(program_name).a"
endif
uninstall-docs = "$(DESTDIR)$(htmldir)/user-doc" \
                 "$(DESTDIR)$(htmldir)/developer-doc/html" \
                 "$(DESTDIR)$(htmldir)/developer-doc/coverage"

uninstall:
	@echo WARNING
	@echo I will remove the following files now
	@echo "$(DESTDIR)$(libdir)/$(program_name)"
	@echo "$(DESTDIR)$(includedir)/$(program_name)"
	@printf '%s\n' $(uninstall-docs) $(uninstall-files)
ifdef BASH_COMPLETION_DIR
	@echo "$(DESTDIR)$(BASH_COMPLETION_DIR)/$(program_name)"
endif
	../maketools/confirm_uninstall
	@echo Removing previously installed files
	$(MAKE) uninstall-bash-completion
	sh ../maketools/remove-native-extensions "$(DESTDIR)$(libdir)" "$(DESTDIR)$(includedir)/$(program_name)" "$(program_name)"
# Keep independently installed extensions, including their headers and records.
	for entry in "$(DESTDIR)$(libdir)/$(program_name)"/*; do \
	  case "$${entry##*/}" in plugins) ;; *) rm -rf "$$entry" || exit ;; esac; \
	done
	rmdir "$(DESTDIR)$(libdir)/$(program_name)/plugins" "$(DESTDIR)$(libdir)/$(program_name)" 2>/dev/null || :
	rm -rf $(uninstall-docs)
	rmdir "$(DESTDIR)$(htmldir)/developer-doc" "$(DESTDIR)$(htmldir)" 2>/dev/null || :
	for entry in "$(DESTDIR)$(includedir)/$(program_name)"/*; do \
	  test -f "$(DESTDIR)$(libdir)/$(program_name)/plugins/$${entry##*/}.plumed" || rm -rf "$$entry" || exit; \
	done
	rmdir "$(DESTDIR)$(includedir)/$(program_name)" 2>/dev/null || :
	rm -f $(uninstall-files)

$(DIRS):
	$(MAKE) -C $@ obj

.PHONY: lib lib-static lib-shared lib-install lib-static-install

lib: lib-static lib-shared

lib-static: $(PLUMED_MAIN_STATIC) $(OBJ_WRAPPER) $(PLUMED_LIBDIR)Plumed.inc.static $(PLUMED_LIBDIR)Plumed.cmake.static $(PLUMED_SCRIPTS_EXE)

lib-shared: $(PLUMED_KERNEL) $(PLUMED_SHARED_OBJ) $(PLUMED_MAIN_SHARED) $(PLUMED_MAIN_RUNTIME) $(PLUMED_WRAPPER_LIB) \
           $(PLUMED_LIBDIR)Plumed.inc $(PLUMED_LIBDIR)Plumed.inc.runtime $(PLUMED_LIBDIR)Plumed.inc.shared \
           $(PLUMED_LIBDIR)Plumed.cmake $(PLUMED_LIBDIR)Plumed.cmake.runtime $(PLUMED_LIBDIR)Plumed.cmake.shared

$(PLUMED_SCRIPTS_EXE):
	@echo "#! /usr/bin/env bash" > $@
	@echo "echo 'NOTE: shell only version, useful when plumed is cross compiled' >&2" >> $@
# The logic implemented here should be the same as in config/Config.inc.in
# Please keep them consistent
ifeq ($(PLUMED_INSTALL),Install)
# If plumed is installed, single paths can be overridden using env vars
	@echo "export PLUMED_IS_INSTALLED=yes" >> $@
	@echo "export PLUMED_ROOT=\"\$${PLUMED_ROOT-$(libdir)/$(program_name)}\"" >> $@
	@echo "export PLUMED_INCLUDEDIR=\"\$${PLUMED_INCLUDEDIR-$(includedir)}\"" >> $@
	@echo "export PLUMED_HTMLDIR=\"\$${PLUMED_HTMLDIR=$(htmldir)}\"" >> $@
	@echo "export PLUMED_PROGRAM_NAME=\"\$${PLUMED_PROGRAM_NAME-$(program_name)}\"" >> $@
	@echo "export PLUMED_VERSION=$(VERSION)" >> $@
	@echo "source \"\$$PLUMED_ROOT\"/scripts/$(subst plumed-,,$(@F)).sh" >> $@
else
	@echo "export PLUMED_IS_INSTALLED=no" >> $@
	@echo "export PLUMED_ROOT=\"\$${PLUMED_ROOT-$(realpath ../../)}\"" >> $@
	@echo "export PLUMED_INCLUDEDIR=\"\$${PLUMED_ROOT}/src/include\"" >> $@
	@echo "export PLUMED_HTMLDIR=\"\$${PLUMED_ROOT}\"" >> $@
	@echo "export PLUMED_PROGRAM_NAME=plumed" >> $@
	@echo "export PLUMED_VERSION=$(VERSION)" >> $@
	@echo "source \"\$$PLUMED_ROOT\"/scripts/$(subst plumed-,,$(@F)).sh" >> $@
endif
	chmod a+x $@

$(PLUMED_KERNEL):$(OBJ_KERNEL)
ifeq ($(PLUMED_INSTALL),Install)
	mkdir -p install
endif
# $(notdir $@) is required to obtain the plain name (without `install/`)
	$(LDSHARED) -o $@ $^ $(SONAME_OPTION),"$(SONAME_INSTALL_PATH)$(notdir $@)" $(KERNEL_LDFLAGS) $(DYNAMIC_LIBS)

ifeq ($(SHARED_WRAPPER_DLOPEN),yes)
$(PLUMED_SHARED_WRAPPER): ../wrapper/PlumedShared.cpp ../wrapper/Plumed.h ../../Makefile.conf Makefile
	mkdir -p "$(@D)"
	$(CXX) $(CPPFLAGS) $(CXXFLAGS_NOOPENMP) $(PLUMED_SHARED_CPPFLAGS) -D__PLUMED_SHARED_KERNEL_PATH='"$(PLUMED_SHARED_KERNEL_PATH)"' -c $< -o $@
endif

$(PLUMED_SHARED_OBJ): $(PLUMED_SHARED_WRAPPER) $(PLUMED_KERNEL)
ifeq ($(PLUMED_INSTALL),Install)
	mkdir -p install
endif
# $(notdir $@) is required to obtain the plain name (without `install/`)
	$(LDSHARED_WRAPPER) -o $@ $(PLUMED_SHARED_WRAPPER) $(PLUMED_SHARED_LINK_LIBS) $(SONAME_OPTION),"$(SONAME_INSTALL_PATH)$(notdir $@)"
ifneq ($(SHARED_WRAPPER_DLOPEN),yes)
ifeq ($(use_loader_path),yes)
	install_name_tool -change "$(SONAME_INSTALL_PATH)$(notdir $(PLUMED_KERNEL))" "$(PLUMED_SHARED_KERNEL_PATH)" $@
endif
endif

ifdef AR_CR
$(PLUMED_WRAPPER_LIB): $(OBJ_DYNAMIC_WRAPPER)
ifeq ($(PLUMED_INSTALL),Install)
	mkdir -p install
endif
	$(AR_CR) $@ $^
endif

$(PLUMED_MAIN_STATIC): $(OBJ_MAIN) $(OBJ_KERNEL) $(OBJ_WRAPPER)
	$(LD) $(LDFLAGS) $^ -o $@ $(LIBS) $(DYNAMIC_LIBS)
	
# In principle we would like PLUMED_MAIN_SHARED to depend on PLUMED_SHARED_OBJ.
# However, this would require a special flag on Linux (-rpath-link) in order to
# find the functions defined in PLUMED_KERNEL (just check history of this file).
# I thus prefer to directly link PLUMED_KERNEL.
# This makes Linux identical to OSX and is likely more portable.
$(PLUMED_MAIN_SHARED): $(OBJ_MAIN) $(OBJ_WRAPPER) $(PLUMED_KERNEL)
	$(LD) $(LDFLAGS) $^ -o $@ $(LIBS) $(LD_MAIN_RUNPATH)
ifeq ($(use_loader_path),yes)
ifeq ($(PLUMED_INSTALL),Install)
	install_name_tool -change "$(SONAME_INSTALL_PATH)$(notdir $(PLUMED_KERNEL))" "@loader_path/../$(notdir $(libdir))/$(notdir $(PLUMED_KERNEL))" $@
else
	install_name_tool -change "$(SONAME_INSTALL_PATH)$(notdir $(PLUMED_KERNEL))" "@loader_path/$(notdir $(PLUMED_KERNEL))" $@
endif
endif


$(PLUMED_MAIN_RUNTIME): $(OBJ_MAIN) $(OBJ_DYNAMIC_WRAPPER)
ifeq ($(PLUMED_INSTALL),Install)
	$(LD) $(LDFLAGS) $^ -o $@ $(LIBS) $(LD_MAIN_RUNPATH)
ifeq ($(use_loader_path),yes)
	install_name_tool -add_rpath "@loader_path/.." $@
endif
else
	$(LD) $(LDFLAGS) $^ -o $@ $(LIBS)
endif

ifeq ($(PLUMED_INSTALL),Install)

$(PLUMED_LIBDIR)Plumed.inc:
	@echo Building Plumed.inc
ifdef AR_CR
	@echo "PLUMED_RUNTIME_LOAD= \"$(libdir)/lib$(program_name)Wrapper.a\" $(LIBS) $(LDFLAGS)" > $@
endif
ifeq ($(make_static_archive),yes)
	@echo "PLUMED_STATIC_LOAD= \"$(libdir)/lib$(program_name).a\" $(LIBS) $(DYNAMIC_LIBS) $(LDFLAGS)" >> $@
endif
	@echo "PLUMED_SHARED_LOAD= \"$(libdir)/lib$(program_name).$(SOEXT)\" $(LIBS) $(LDFLAGS)" >> $@
	@echo "PLUMED_RUNTIME_DEPENDENCIES="   >> $@
ifeq ($(make_static_archive),yes)
	@echo "PLUMED_STATIC_DEPENDENCIES= \"$(libdir)/lib$(program_name).a\"" >> $@
endif
	@echo "PLUMED_SHARED_DEPENDENCIES= \"$(libdir)/lib$(program_name).$(SOEXT)\""  >> $@
	@echo "PLUMED_FORTRAN= \"$(libdir)/$(program_name)/fortran/plumed.f90\"" >> $@
	@echo "PLUMED_FORTRAN08= \"$(libdir)/$(program_name)/fortran/plumed_f08.f90\"" >> $@
else
Plumed.inc:
	@echo Building Plumed.inc
ifdef AR_CR
	@echo "PLUMED_RUNTIME_LOAD=" $(realpath .)/libplumedWrapper.a $(LIBS) $(LDFLAGS) > $@
else
	@echo "PLUMED_RUNTIME_LOAD=" $(realpath $(OBJ_DYNAMIC_WRAPPER)) $(LIBS) $(LDFLAGS) > $@
endif
	@echo "PLUMED_STATIC_LOAD=" $(realpath $(OBJ_KERNEL)) $(realpath $(OBJ_WRAPPER)) $(LIBS) $(DYNAMIC_LIBS) $(LDFLAGS) >> $@
	@echo "PLUMED_SHARED_LOAD=" $(realpath .)/libplumed.$(SOEXT) $(LIBS) $(LDFLAGS) >> $@
	@echo "PLUMED_RUNTIME_DEPENDENCIES="   >> $@
	@echo "PLUMED_STATIC_DEPENDENCIES=" $(realpath $(OBJ_KERNEL)) $(realpath $(OBJ_WRAPPER))  >> $@
	@echo "PLUMED_SHARED_DEPENDENCIES=" $(realpath .)/libplumed.$(SOEXT)  >> $@
	@echo "PLUMED_FORTRAN= "$(realpath .)/../../fortran/plumed.f90 >> $@
	@echo "PLUMED_FORTRAN08= "$(realpath .)/../../fortran/plumed_f08.f90 >> $@
endif

$(PLUMED_LIBDIR)Plumed.cmake: $(PLUMED_LIBDIR)Plumed.inc
	@echo Building Plumed.cmake
	@../maketools/inc2cmake < $(PLUMED_LIBDIR)Plumed.inc > $@

$(PLUMED_LIBDIR)Plumed.inc.runtime: $(PLUMED_LIBDIR)Plumed.inc
	@echo Building Plumed.inc, runtime-linking version
	@echo "# PLUMED: runtime installation" > $@
	@grep PLUMED_RUNTIME $< | sed 's/PLUMED_RUNTIME_/PLUMED_/' >> $@
	@grep PLUMED_FORTRAN $< >> $@

$(PLUMED_LIBDIR)Plumed.inc.static: $(PLUMED_LIBDIR)Plumed.inc
	@echo Building Plumed.inc, static version
	@echo "# PLUMED: static installation" > $@
	@grep PLUMED_STATIC $< | sed 's/PLUMED_STATIC_/PLUMED_/' >> $@
	@grep PLUMED_FORTRAN $< >> $@

$(PLUMED_LIBDIR)Plumed.inc.shared: $(PLUMED_LIBDIR)Plumed.inc
	@echo Building Plumed.inc, shared version
	@echo "# PLUMED: shared installation" > $@
	@grep PLUMED_SHARED $< | sed 's/PLUMED_SHARED_/PLUMED_/' >> $@
	@grep PLUMED_FORTRAN $< >> $@

$(PLUMED_LIBDIR)Plumed.cmake.runtime: $(PLUMED_LIBDIR)Plumed.cmake
	@echo Building Plumed.cmake, runtime-linking version
	@echo "# PLUMED: runtime installation" > $@
	@grep PLUMED_RUNTIME $< | sed 's/PLUMED_RUNTIME_/PLUMED_/' >> $@
	@grep PLUMED_FORTRAN $< >> $@

$(PLUMED_LIBDIR)Plumed.cmake.static: $(PLUMED_LIBDIR)Plumed.cmake
	@echo Building Plumed.cmake, static version
	@echo "# PLUMED: static installation" > $@
	@grep PLUMED_STATIC $< | sed 's/PLUMED_STATIC_/PLUMED_/' >> $@
	@grep PLUMED_FORTRAN $< >> $@

$(PLUMED_LIBDIR)Plumed.cmake.shared: $(PLUMED_LIBDIR)Plumed.cmake
	@echo Building Plumed.cmake, shared version
	@echo "# PLUMED: shared installation" > $@
	@grep PLUMED_SHARED $< | sed 's/PLUMED_SHARED_/PLUMED_/' >> $@
	@grep PLUMED_FORTRAN $< >> $@


# Individual dependencies

-include $(ALL_DEP)

# if machine dependent configuration has not been found:
else

.PHONY: error
error:
	@echo No configuration available
	@echo First run ./configure in the root directory
endif

# these targets are available anyway

.PHONY: clean dirslinks
clean:
	rm -f $(CLEANLIST)
	rm -f plumed Plumed.inc* plumed-* Plumed.cmake*
# this is not necessary, I leave it here to remove spurious plumed.vim files generated with
# the first version of plumed.vim syntax file:
	rm -f plumed.vim
	rm -f .lib*
	rm -fr install/

dirslinks:
	@echo "*** Updating links to used modules in all directories ***"
	$(MAKE) $(DIRSLINKS)
$(DIRSLINKS): %.links:
	$(MAKE) -C $* links

install-headers:
	bash ../maketools/install.headers "$(DESTDIR)$(includedir)/$(program_name)/" $(subst ../,,$(DIRS))


# generic makefile rules
include ../maketools/make.rules


