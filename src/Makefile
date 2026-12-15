
.PHONY: all clean lib install uninstall install-html astyle nmcheck

# by default we compile the lib directory, which in turn requests all the needeed modules
all: lib

lib: 
	$(MAKE) -C lib

install:
	$(MAKE) -C lib install

install-html:
	$(MAKE) -C lib install-html

uninstall:
	$(MAKE) -C lib uninstall

# list of all the contained directories which can be cleaned
SUBDIRS :=$(subst /Makefile,,$(wildcard */Makefile))
SUBDIRSCLEAN :=$(addsuffix .clean,$(SUBDIRS))
.PHONY: $(SUBDIRS)

# this is cleaning all subdirectories
clean: $(SUBDIRSCLEAN)
	rm -f codecheck.log codecheck.fatal codecheck.sarif ruff.sarif

$(SUBDIRSCLEAN): %.clean:
	$(MAKE) -C $* clean

# Generate the same C++ includes as a build, without compiling PLUMED.
.PHONY: codecheck-includes
codecheck-includes:
	$(MAKE) -C cltools completion.h completion-scripts.h
	$(MAKE) -C config Config.inc ConfigInstall.inc Makefile.conf.xxd version.h ModuleBuild.inc
	$(MAKE) -C core PlumedMainMap.inc PlumedMainEnum.inc GREXMap.inc GREXEnum.inc \
	  CLToolMainMap.inc CLToolMainEnum.inc ModuleMap.inc ActionDescriptions.inc

.PHONY: cppcheck
cppcheck: codecheck-includes
	maketools/codecheck --cppcheck

.PHONY: plumedcheck
plumedcheck:
	maketools/codecheck --plumedcheck

.PHONY: codecheck
codecheck: codecheck-includes
	maketools/codecheck

.PHONY: cppcheck-local
cppcheck-local: codecheck-includes
	maketools/codecheck --cppcheck --modified-only

.PHONY: plumedcheck-local
plumedcheck-local:
	maketools/codecheck --plumedcheck --modified-only

.PHONY: codecheck-local
codecheck-local: codecheck-includes
	maketools/codecheck --modified-only

.PHONY: help
help:
	@echo "Available targets are"
	@echo "  all: compile everything (default)"
	@echo "  clean: clean everything"
	@echo "  codecheck, codecheck-local: check source (run ./configure first, requires cppcheck and gawk)"
	@echo "  cppcheck, cppcheck-local: analyze C++ (run ./configure first, requires cppcheck and gawk)"
	@echo "  plumedcheck: check source (requires gawk installed)"

astyle:
	$(MAKE) -C ../astyle
	./astyle.sh

nmcheck:
	maketools/nmcheck */*.o


