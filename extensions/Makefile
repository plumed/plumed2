.PHONY: all clean
all: prepare-install
extension-base-libdir := $(or $(EXTENSION_BASE_LIBDIR),$(EXTENSION_BASE)/lib)
extension-base-kernel := $(extension-base-libdir)/lib$(program_name)Kernel.$(SOEXT)
prepare-stage = $(EXTENSION_PYTHON) extensions/build.py install --destdir "$$stage/root"; \
                cksum < "$(extension-base-kernel)" > "$$stage/base-kernel";
# Standalone extensions share the lock but do not replace the base's manifest.
ifeq ($(EXTENSION_BASE),$(EXTENSION_PREFIX))
extension-libdir := $(extension-base-libdir)
else
extension-libdir := $(EXTENSION_PREFIX)/lib
endif
publish-dirs = "$(extension-libdir)"
include extensions/install.mk
clean:
	rm -rf _extensions
