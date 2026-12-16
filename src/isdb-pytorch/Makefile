include ../maketools/make.module
CXXFLAGS:= $(CXXFLAGS) -Wshadow $(PLUMED_WERROR_CXXFLAGS)

ifneq (,$(findstring -D__PLUMED_HAS_LIBTORCH,$(CPPFLAGS)))
# LibTorch headers require suppression of variadic macro and other warnings.
EMMIVox.o: CXXFLAGS+=-w
endif
