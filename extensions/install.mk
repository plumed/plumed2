# The stage uses final configured paths under root/ and is independent of DESTDIR.
install-stage := $(CURDIR)/_extensions/install-stage

.PHONY: prepare-install install
prepare-install:
	@mkdir -p "$(dir $(install-stage))"
	+@set -e; \
	case "$(filter-out --%,$(firstword $(MFLAGS)))" in *[nqt]*) exit 0;; esac; \
	stage=$$(mktemp -d "$(install-stage).XXXXXXXX"); \
	trap 'rm -rf "$$stage"' EXIT; \
	mkdir "$$stage/root"; \
	$(prepare-stage) \
	cp Makefile.conf "$$stage/config"; \
	rm -rf "$(install-stage)"; \
	mv "$$stage" "$(install-stage)"

# Keep make install usable directly after configure, while an already prepared
# build can be installed from an environment without the build toolchain.
install:
	+@if ! cmp -s Makefile.conf "$(install-stage)/config"; then $(MAKE) prepare-install; fi
ifneq ($(extension-base-kernel),)
	@if ! test -r "$(extension-base-kernel)" || \
	    ! cksum < "$(extension-base-kernel)" | cmp -s "$(install-stage)/base-kernel" -; then \
	  echo "The installed base changed. Configure and build the extensions again." >&2; \
	  exit 1; \
	fi
endif
	@newer=$$(find src extensions -type f \( -name '*.c' -o -name '*.cpp' -o -name '*.h' -o -name '*.hpp' -o -name '*.cu' -o -name '*.cuh' -o -name '*.yml' -o -name '*.mk' -o -name '*.py' -o -name Makefile \) -newer "$(install-stage)/config" -print -quit); \
	if test -n "$$newer"; then \
	  printf 'Warning: %s is newer than the prepared installation. Run make to include source changes.\n' "$$newer" >&2; \
	fi
	@bash src/maketools/publish-install "$(install-stage)/root" "$(DESTDIR)" $(publish-dirs)
	@$(or $(publish-report),printf '%s\n' "PLUMED extensions installed in $(DESTDIR)$(extension-libdir).")
