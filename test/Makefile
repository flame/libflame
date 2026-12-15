

#
# Makefile
#
# Field G. Van Zee
# 
# Makefile for libflame test suite driver.
#



#
# --- Include libflame config makefile fragment --------------------------------
#

# Determine the path to the libflame config makefile fragment. We'll use
# several variables defined there. When building out of tree, the top-level
# makefile overrides CONFIG_MK_FILE, LIB_PATH, and INC_PATH (and the output
# locations below) to point into the build directory.
BUILD_DIR       := ../build
CONFIG_DIR      := ../config
LIB_DIR         := ../lib
INCLUDE_DIR     := ../include
HOST            := $(shell sh $(BUILD_DIR)/ac-utils/config.guess)
CONFIG_MK_FILE  ?= $(CONFIG_DIR)/$(HOST)/config.mk
LIB_PATH        ?= $(LIB_DIR)/$(HOST)
INC_PATH        ?= $(INCLUDE_DIR)/$(HOST)

# Include the definitions in the config makefile fragment.
-include $(CONFIG_MK_FILE)



#
# --- BLAS and LAPACK implementations ------------------------------------------
#

# BLAS and LAPACK implementation variables are now set by configure and
# passed through config.mk via BLAS_LIBS, BLAS_CFLAGS, LAPACK_LIBS, and LAPACK_CFLAGS.
# These variables are automatically detected by configure using pkg-config
# or standard library search paths. Manual overrides can be provided below.

# Optional manual overrides:
# BLAS_CFLAGS    := -I/path/to/blas/include
# BLAS_LIBS      := -L/path/to/blas/lib -lopenblas
# LAPACK_CFLAGS  := -I/path/to/lapack/include
# LAPACK_LIBS    := -L/path/to/lapack/lib -llapack

# Link an external LAPACK only when libflame does not export its own LAPACK
# interface (FLA_ENABLE_LAPACK2FLAME). When lapack2flame is enabled, libflame
# provides the LAPACK symbols itself and an external LAPACK would conflict.
# (FLA_ENABLE_EXTERNAL_LAPACK_INTERFACES is unrelated: it makes libflame call
# LAPACK internally, so an external LAPACK is still needed in that case.)
ifeq ($(FLA_ENABLE_LAPACK2FLAME),yes)
LAPACK_TO_LINK :=
else
LAPACK_TO_LINK := $(LAPACK_LIBS)
endif



#
# --- General build definitions ------------------------------------------------
#

TEST_SRC_PATH  := src
TEST_OBJ_PATH  ?= obj

FLA_LIB_PATH   := $(LIB_PATH)
FLA_INC_PATH   := $(INC_PATH)
# The library under test. Override with the path to libflame.so to test the
# dynamic library instead (the top-level makefile does this automatically).
LIBFLAME       ?= $(FLA_LIB_PATH)/libflame.a

# Combine configured BLAS flags with existing test flags
CFLAGS         += $(BLAS_CFLAGS) -I$(FLA_INC_PATH) -I$(TEST_SRC_PATH)

FNAME          := libflame

TEST_OBJS      := $(patsubst $(TEST_SRC_PATH)/%.c, \
                             $(TEST_OBJ_PATH)/%.o, \
                             $(wildcard $(TEST_SRC_PATH)/*.c))
TEST_BIN       ?= test_$(FNAME).x

# libm is a separate library on Linux; it is part of libSystem on macOS.
LIBM           := $(if $(filter Linux,$(OS_NAME)),-lm)

# Embed run-time search paths for libflame and for the directories of any
# external BLAS/LAPACK given with -L, so shared libraries are found at run time.
comma          := ,
RPATH_FLAGS    := $(sort $(patsubst -L%,-Wl$(comma)-rpath$(comma)%, \
                           $(filter -L%,$(BLAS_LIBS) $(LAPACK_TO_LINK))) \
                         -Wl$(comma)-rpath$(comma)$(abspath $(dir $(LIBFLAME))))

# Create obj directory
$(TEST_OBJ_PATH):
	@mkdir -p $(TEST_OBJ_PATH)

$(TEST_OBJ_PATH)/%.o: $(TEST_SRC_PATH)/%.c | $(TEST_OBJ_PATH)
	$(CC) $(CFLAGS) -c $< -o $@

test_libflame: $(TEST_OBJS) $(LIBFLAME)
	$(LINKER) $(TEST_OBJS) $(LIBFLAME) $(LAPACK_TO_LINK) $(BLAS_LIBS) $(LDFLAGS) $(LIBM) $(RPATH_FLAGS) -o $(TEST_BIN)

clean:
	$(RM_F) $(TEST_OBJS) $(TEST_BIN)
	@rm -rf $(TEST_OBJ_PATH)

