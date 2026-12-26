# Read the configured interpreter when invoking this Makefile directly.
python_bin ?= $(shell if [ -r ../Makefile.conf ]; then sed -n 's/^python_bin=//p' ../Makefile.conf; fi)

SUBDIRS := $(subst /,,$(dir $(shell ls */Makefile)))

SUBDIRSCLEAN := $(addsuffix .clean,$(SUBDIRS))
SUBDIRSVALGRIND := $(addsuffix .valgrind,$(SUBDIRS))
SUBDIRSTESTCLEAN := $(addsuffix .testclean,$(SUBDIRS))

# the tests whose last run failed (read before they run again); a report left
# by a test that no longer exists (e.g. after switching branch) is ignored
FAILED := $(patsubst %/report.txt,%,$(shell grep -l FAILURE */rt*/report.txt 2>/dev/null))
FAILED := $(foreach t,$(FAILED),$(if $(wildcard $(t)/Makefile),$(if $(wildcard $(dir $(t))Makefile),$(t))))
FAILEDRERUN := $(addsuffix .rerun,$(FAILED))

.PHONY: all checkfail failed clean valgrind $(SUBDIRS) $(SUBDIRSCLEAN) $(SUBDIRSVALGRIND) $(FAILEDRERUN)

all: $(SUBDIRS)
	scripts/check
	scripts/what
	@if [ -e ../.git ]; then \
	  for python in "$(python_bin)" python3; do \
	    if [ -n "$$python" ] && "$$python" -c 'import sys; sys.exit(sys.version_info.major != 3)' >/dev/null 2>&1; then \
	      "$$python" scripts/check-file-sizes.py; exit $$?; \
	    fi; \
	  done; \
	  echo "Skipping checkout file-size check because Python 3 is unavailable."; \
	fi

checkfail:
	scripts/check --fail

# run again only the tests that failed in the last run
failed: $(FAILEDRERUN)
	scripts/check --fail

# a failed long test ran with PLUMED_LONG_TESTS=yes: run it again in the same way
$(FAILEDRERUN): %.rerun:
	PLUMED_LONG_TESTS=yes $(MAKE) -C $*

clean: $(SUBDIRSCLEAN)

valgrind: $(SUBDIRSVALGRIND)
	scripts/check

testclean: $(SUBDIRSTESTCLEAN)

$(SUBDIRS):
	$(MAKE) -C $@

$(SUBDIRSCLEAN): %.clean:
	$(MAKE) -C $* clean

$(SUBDIRSVALGRIND): %.valgrind:
	$(MAKE) -C $* valgrind

$(SUBDIRSTESTCLEAN): %.testclean:
	$(MAKE) -C $* testclean

