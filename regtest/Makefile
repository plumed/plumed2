# Read the configured interpreter when invoking this Makefile directly.
python_bin ?= $(shell if [ -r ../Makefile.conf ]; then sed -n 's/^python_bin=//p' ../Makefile.conf; fi)

SUBDIRS := $(subst /,,$(dir $(shell ls */Makefile)))

SUBDIRSCLEAN := $(addsuffix .clean,$(SUBDIRS))
SUBDIRSVALGRIND := $(addsuffix .valgrind,$(SUBDIRS))
SUBDIRSTESTCLEAN := $(addsuffix .testclean,$(SUBDIRS))

.PHONY: all checkfail clean valgrind $(SUBDIRS) $(SUBDIRSCLEAN) $(SUBDIRSVALGRIND) 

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

