# include the machine dependent configuration
ifneq ($(MAKECMDGOALS),clean)
  -include ../Makefile.conf
endif

.PHONY: all clean 

plumed_compiled := $(wildcard ../src/lib/plumed)

ifeq ($(strip $(plumed_compiled)),)

all:
	@echo You must compile plumed before building the user manual

else

all:
ifeq ($(make_doc),yes)
	rm -rf docs site
	mkdir docs
	ln -s ../../regtest/ docs/regtest
	gzip -dc ../regtest/funnel/rt-funnel/BIAS.reference.gz > docs/funnel.BIAS
	PLUMED_MAXBACKUP=0 python build_manual.py
	rm docs/regtest docs/funnel.BIAS
	mkdocs build
endif
endif

clean:
	rm -rf docs site

