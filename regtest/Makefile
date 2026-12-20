SUBDIRS := $(subst /,,$(dir $(shell ls */Makefile)))

SUBDIRSCLEAN := $(addsuffix .clean,$(SUBDIRS))
SUBDIRSVALGRIND := $(addsuffix .valgrind,$(SUBDIRS))
SUBDIRSTESTCLEAN := $(addsuffix .testclean,$(SUBDIRS))

# the tests whose last run failed (read before they run again)
FAILED := $(patsubst %/report.txt,%,$(shell grep -l FAILURE */rt*/report.txt 2>/dev/null))
FAILEDRERUN := $(addsuffix .rerun,$(FAILED))

.PHONY: all checkfail failed clean valgrind $(SUBDIRS) $(SUBDIRSCLEAN) $(SUBDIRSVALGRIND) $(FAILEDRERUN)

all: $(SUBDIRS)
	scripts/check
	scripts/what

checkfail:
	scripts/check --fail

# run again only the tests that failed in the last run
failed: $(FAILEDRERUN)
	scripts/check --fail

$(FAILEDRERUN): %.rerun:
	$(MAKE) -C $*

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

