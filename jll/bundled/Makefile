# libinlacompatgpl: one shared library holding
#
#   * R's standalone mathematics library (src/nmath, "Rmath"), the library that
#     R-INLA's inla program links statically;
#   * R's Fourier transform (src/library/stats/src/fft.c: fft_factor, fft_work),
#     which R-INLA's R code calls through fft() (rw2diid's φ table);
#   * the Arm Optimized Routines that R-INLA's macOS arm64 build takes from
#     Arm's libamath instead of the C library: exp, log, pow, log1p, expm1,
#     atan, log10, log2, sinh (and erf, which nmath does not call). They are
#     hidden, so that nmath's calls bind to them as the official build's bind
#     to libamath, and exported again as inlagpl_amath_<name> for tests;
#   * src/inlacompatgpl.c: the build's description (inlagpl_build_info).
#
# The library is GPL-2.0-or-later (R's nmath and fft.c); the Arm Optimized
# Routines are MIT OR Apache-2.0 WITH LLVM-exception, used under MIT.
#
# Used by ../build_tarballs.jl (BinaryBuilder, every platform) and by
# ../build_local.sh (macOS arm64 with GCC 16.2.0, R-INLA's compiler: bit for
# bit the official binary's Rmath and libamath). Variables:
#
#   RSRC        R source tree (R-4.5.3), at least src/nmath, src/include and
#               src/library/stats/src/fft.c
#   AOR         Arm Optimized Routines checkout (v26.07)
#   TARGET_OS   darwin, linux, freebsd or windows (the target, not the host)
#   prefix, libdir, dlext, OBJ
#   CC_NMATH, CFLAGS_NMATH   nmath (R-INLA's build: gcc-16 -O2)
#   CC_FFT, CFLAGS_FFT       fft.c (R's own build on macOS: clang -O2)
#   CC_AOR, CFLAGS_AOR       Arm Optimized Routines (their own flags, -O2)
#   CC, CFLAGS               the glue, and the link

RSRC ?= R-4.5.3
AOR ?= optimized-routines
TARGET_OS ?= $(shell uname -s | tr A-Z a-z)
prefix ?= $(CURDIR)/install
libdir ?= $(prefix)/lib
OBJ ?= $(CURDIR)/build
R_VERSION ?= 4.5.3
AOR_VERSION ?= v26.07

CC ?= cc
CFLAGS ?= -O2
CC_NMATH ?= $(CC)
CFLAGS_NMATH ?= -O2
CC_FFT ?= $(CC)
CFLAGS_FFT ?= -O2
CC_AOR ?= $(CC)
CFLAGS_AOR ?= -O2 -std=c99 -frounding-math -ffp-contract=fast -fno-math-errno

# The Arm Optimized Routines' configuration (their config.mk.dist for
# Darwin aarch64): scalar routines, no errno, no glibc aliases.
AOR_DEFS = -DWANT_ERRNO=0 -DWANT_EXPERIMENTAL_MATH=1 -DUSE_GLIBC_ABI=0
AOR_INC = -I$(AOR)/math -I$(AOR)/math/include -I$(AOR)/math/aarch64 -I$(AOR)/math/aarch64/experimental
AOR_SRC = exp.c exp_data.c log.c log_data.c pow.c pow_log_data.c log2.c log2_data.c math_err.c math_errf.c \
          aarch64/v_erf_data.c \
          aarch64/experimental/log1p_2u.c aarch64/experimental/log1p_data.c \
          aarch64/experimental/expm1_2u5.c aarch64/experimental/expm1_data.c \
          aarch64/experimental/erf_2u5.c \
          aarch64/experimental/atan_2u5.c aarch64/experimental/atan_data.c \
          aarch64/experimental/log10_2u.c aarch64/experimental/log10_data.c \
          aarch64/experimental/sinh_3u.c

ifeq ($(TARGET_OS),darwin)
  dlext ?= dylib
  PIC =
  SHARED = -dynamiclib -install_name @rpath/libinlacompatgpl.dylib -Wl,-headerpad_max_install_names
  LIBS =
else ifeq ($(TARGET_OS),windows)
  dlext ?= dll
  PIC =
  SHARED = -shared -Wl,--out-implib,$(OBJ)/libinlacompatgpl.dll.a
  LIBS = -lm
else
  dlext ?= so
  PIC = -fPIC
  # Bind the library's own references to its own definitions (nmath calling
  # nmath, nmath calling the hidden routines), whatever else is loaded.
  SHARED = -shared -Wl,-Bsymbolic -Wl,-soname,libinlacompatgpl.$(dlext)
  LIBS = -lm
endif

NMATH_DIR = $(RSRC)/src/nmath
NMATH_SRC = $(sort $(notdir $(wildcard $(NMATH_DIR)/*.c)))
NMATH_OBJ = $(addprefix $(OBJ)/nmath/,$(NMATH_SRC:.c=.o)) $(OBJ)/nmath/sunif.o
FFT_OBJ = $(OBJ)/fft/fft.o
AOR_OBJ = $(addprefix $(OBJ)/aor/,$(notdir $(AOR_SRC:.c=.o)))
GLUE_OBJ = $(OBJ)/glue/inlacompatgpl.o
INC = $(OBJ)/include
HEADERS = $(INC)/Rmath.h $(INC)/Rconfig.h $(INC)/config.h $(INC)/R_ext/stamp
LIB = $(OBJ)/libinlacompatgpl.$(dlext)

BUILD_INFO = libinlacompatgpl: R $(R_VERSION) nmath and stats fft.c, Arm Optimized Routines $(AOR_VERSION); \
nmath: $(notdir $(firstword $(CC_NMATH))) $(CFLAGS_NMATH); fft: $(notdir $(firstword $(CC_FFT))) $(CFLAGS_FFT); \
routines: $(notdir $(firstword $(CC_AOR))) $(CFLAGS_AOR); target: $(TARGET_OS)

.PHONY: all install clean
all: $(LIB)

# Rmath.h as R's configure writes it from Rmath.h0.in (log1p works on every
# supported platform); Rconfig.h with the definitions nmath reads; R-INLA's
# CI's config.h (fprec.c, fround.c and pcauchy.c include one); R's R_ext
# headers.
$(INC)/Rmath.h: $(RSRC)/src/include/Rmath.h0.in
	mkdir -p $(INC)
	sed -e 's/@PACKAGE_VERSION@/$(R_VERSION)/' -e 's|@RMATH_HAVE_WORKING_LOG1P@|# define HAVE_WORKING_LOG1P 1|' $< > $@
	! grep -q '@[A-Za-z0-9_]*@' $@
$(INC)/Rconfig.h: include/Rconfig.h
	mkdir -p $(INC)
	cp $< $@
$(INC)/config.h: include/config.h
	mkdir -p $(INC)
	cp $< $@
$(INC)/R_ext/stamp: $(wildcard $(RSRC)/src/include/R_ext/*.h)
	mkdir -p $(INC)/R_ext
	cp $(RSRC)/src/include/R_ext/*.h $(INC)/R_ext/
	touch $@

# nmath as R-INLA's CI compiles it (ci/deps-macos.sh): in its directory,
# `-DMATHLIB_STANDALONE`, its own headers first.
$(OBJ)/nmath/%.o: $(NMATH_DIR)/%.c $(HEADERS)
	mkdir -p $(OBJ)/nmath
	cd $(NMATH_DIR) && $(CC_NMATH) $(CFLAGS_NMATH) $(PIC) -DMATHLIB_STANDALONE -I. -I$(INC) -c $*.c -o $@
$(OBJ)/nmath/sunif.o: $(NMATH_DIR)/standalone/sunif.c $(HEADERS)
	mkdir -p $(OBJ)/nmath
	cd $(NMATH_DIR) && $(CC_NMATH) $(CFLAGS_NMATH) $(PIC) -DMATHLIB_STANDALONE -I. -I$(INC) -c standalone/sunif.c -o $@

# fft.c as R compiles its stats package; MATHLIB_STANDALONE so that its
# imax2 and imin2 are nmath's.
$(FFT_OBJ): $(RSRC)/src/library/stats/src/fft.c $(HEADERS)
	mkdir -p $(OBJ)/fft
	$(CC_FFT) $(CFLAGS_FFT) $(PIC) -DMATHLIB_STANDALONE -I$(INC) -c $< -o $@

# The routines, hidden: nmath's exp, log, ... bind to them.
define aor_rule
$(OBJ)/aor/$(notdir $(1:.c=.o)): $(AOR)/math/$(1)
	mkdir -p $(OBJ)/aor
	$$(CC_AOR) $$(CFLAGS_AOR) $$(PIC) -fvisibility=hidden $$(AOR_DEFS) $$(AOR_INC) -c $$< -o $$@
endef
$(foreach s,$(AOR_SRC),$(eval $(call aor_rule,$(s))))

$(GLUE_OBJ): src/inlacompatgpl.c
	mkdir -p $(OBJ)/glue
	$(CC) $(CFLAGS) $(PIC) -DINLAGPL_BUILD_INFO='"$(BUILD_INFO)"' -c $< -o $@

$(LIB): $(NMATH_OBJ) $(FFT_OBJ) $(AOR_OBJ) $(GLUE_OBJ)
	$(CC) $(SHARED) -o $@ $^ $(LIBS)

install: $(LIB)
	mkdir -p $(libdir)
	cp $(LIB) $(libdir)/
	if [ "$(TARGET_OS)" = windows ]; then mkdir -p $(prefix)/lib && cp $(OBJ)/libinlacompatgpl.dll.a $(prefix)/lib/; fi

clean:
	rm -rf $(OBJ)
