# -----------------------------------------------------------------------------
# Select binary names, flags, and object directory based on USE_EXTRAE
# -----------------------------------------------------------------------------
USE_EXTRAE ?= 0
ifeq ($(USE_EXTRAE), 1)
    EXTRA_CFLAGS := -I$(EXTRAE_HOME)/include -DUSE_EXTRAE
    EXTRA_LDFLAGS := -L$(EXTRAE_HOME)/lib -lmpitrace
    OBJDIR := build/extrae
else
    EXTRA_CFLAGS :=
    EXTRA_LDFLAGS :=
    OBJDIR := build/noextrae
endif

# Target names
TARGET := build/petgem
ifeq ($(USE_EXTRAE),1)
    TARGET := build/petgem.extrae
endif

# -----------------------------------------------------------------------------
# Build all targets by default
# -----------------------------------------------------------------------------
all: $(TARGET)

# -----------------------------------------------------------------------------
# Include PETSc-provided makefile configuration
# -----------------------------------------------------------------------------
include ${PETSC_DIR}/lib/petsc/conf/variables
include ${PETSC_DIR}/lib/petsc/conf/rules

# -----------------------------------------------------------------------------
# Choose compiler and compilation flags
# -----------------------------------------------------------------------------
USE_INTEL ?= 0
ifeq ($(USE_INTEL), 1)
    CC := mpiicc
    BASE_CFLAGS := ${PETSC_CC_INCLUDES} -O3 -g
else
    CC := ${PETSC_CC}
    BASE_CFLAGS := ${PETSC_CC_INCLUDES} -O3 -g
endif

# -----------------------------------------------------------------------------
# Warning flags (unused code detection)
# -----------------------------------------------------------------------------
WARN_CFLAGS := -Wall -Wextra -Wpedantic \
               -Wunused-variable \
               -Wunused-function \
               -Wunused-parameter \
               -Wunused-but-set-variable

# Final CFLAGS: base flags + optional Extrae
CFLAGS := $(BASE_CFLAGS) $(WARN_CFLAGS) $(EXTRA_CFLAGS)

# Include directory for PETGEM headers
I_CFLAGS := -Iinclude

# -----------------------------------------------------------------------------
# Source files
# -----------------------------------------------------------------------------
PETGEM_SRCS := src/petgem.c \
               src/modes.c \
               src/forward.c \
               src/common.c \
               src/inputs.c \
               src/transmitter.c \
               src/grid.c \
               src/assembly.c \
               src/constants.c \
               src/hvfem.c \
               src/solver.c \
               src/postprocessing.c

# Object files
PETGEM_OBJS := $(patsubst src/%.c,$(OBJDIR)/%.o,$(PETGEM_SRCS))

# -----------------------------------------------------------------------------
# Build rule for the unified petgem binary
# -----------------------------------------------------------------------------
$(TARGET): $(PETGEM_OBJS) | build
	@echo "[LD] $@"
	@$(CLINKER) $^ -o $@ $(EXTRA_LDFLAGS) $(PETSC_LIB)

# Ensure object directory exists before compiling
$(OBJDIR):
	@mkdir -p $(OBJDIR)

# Compilation rule for each source file
$(OBJDIR)/%.o: src/%.c | $(OBJDIR)
	@echo "[CC] $<"
	@${PETSC_COMPILE_SINGLE} $(CFLAGS) $(I_CFLAGS) -c $< -o $@

# Ensure build directory exists for binaries
build:
	@mkdir -p build

# -----------------------------------------------------------------------------
# Integration tests
# -----------------------------------------------------------------------------
# Integration tests live in tests/integration/test_*.c. Each is linked into its
# own binary against the shared (main-less) object files and run serially with
# one rank.
INTEGRATION_TEST_DIR  := tests/integration
# Project objects to link against, excluding petgem.o (the main): each test
# provides its own main().
SHARED_OBJS           := $(filter-out $(OBJDIR)/petgem.o,$(PETGEM_OBJS))
INTEGRATION_TEST_SRCS := $(wildcard $(INTEGRATION_TEST_DIR)/test_*.c)
INTEGRATION_TEST_BINS := $(patsubst $(INTEGRATION_TEST_DIR)/%.c,build/%,$(INTEGRATION_TEST_SRCS))

# Compilation rule for integration test sources
$(OBJDIR)/%.o: $(INTEGRATION_TEST_DIR)/%.c | $(OBJDIR)
	@echo "[CC] $<"
	@${PETSC_COMPILE_SINGLE} $(CFLAGS) $(I_CFLAGS) -I$(INTEGRATION_TEST_DIR) -c $< -o $@

# Link an integration test binary against the shared object files
build/test_%: $(OBJDIR)/test_%.o $(SHARED_OBJS) | build
	@echo "[LD] $@"
	@$(CLINKER) $^ -o $@ $(EXTRA_LDFLAGS) $(PETSC_LIB)

# Number of MPI ranks for the e2e test. BDDC (the production preconditioner)
# is a domain-decomposition method: with 1 rank it becomes impractically slow.
# Production runs use 4 ranks, so the e2e test mirrors that.
# The other tests are pure-function checks and stay on 1 rank to avoid /tmp
# fixture races.
TEST_NP ?= 4

test: $(INTEGRATION_TEST_BINS)         ## Build and run integration tests (np=1 for unit-like, np=$(TEST_NP) for e2e)
	@echo "[TEST] Running integration tests (e2e on $(TEST_NP) ranks, others on 1 rank)"
	@status=0; \
	logfile=$$(mktemp); \
	rcfile=$$(mktemp); \
	for t in $(INTEGRATION_TEST_BINS); do \
		echo ">>> $$t" | tee -a $$logfile; \
		if [ "$$(basename $$t)" = "test_e2e" ]; then \
			( $(MPIEXEC) -n $(TEST_NP) $$t; echo $$? > $$rcfile ) 2>&1 | tee -a $$logfile; \
		else \
			( $(MPIEXEC) -n 1 $$t; echo $$? > $$rcfile ) 2>&1 | tee -a $$logfile; \
		fi; \
		rc=$$(cat $$rcfile); \
		[ "$$rc" != "0" ] && status=1; \
	done; \
	echo ""; \
	echo "=================================================="; \
	echo "  Final summary"; \
	echo "=================================================="; \
	awk '/^>>>/{print ""; print $$0; next} /^\[(PASS|FAIL|SKIP)\]/{print "  " $$0}' $$logfile; \
	echo ""; \
	echo "=================================================="; \
	pass=$$(grep -c '^\[PASS\]' $$logfile); \
	fail=$$(grep -c '^\[FAIL\]' $$logfile); \
	skip=$$(grep -c '^\[SKIP\]' $$logfile); \
	echo "  Total: $$pass passed, $$fail failed, $$skip skipped"; \
	echo "=================================================="; \
	rm -f $$logfile $$rcfile; \
	exit $$status

# -----------------------------------------------------------------------------
# Cleaning
# -----------------------------------------------------------------------------
clean::         ## Remove object files and executables
	@echo "[CLEAN]"
	@rm -rf build $(OBJDIR)

# -----------------------------------------------------------------------------
# Documentation
# -----------------------------------------------------------------------------
DOXYFILE := Doxyfile
SPHINX_PY := python3
SPHINX_API_SCRIPT_PATH := scripts/auto_doc/api_rst_generator.py
SPHINX_SOURCE_DIR := docs/source
SPHINX_BUILD_DIR := docs/build
SPHINX_BUILD_CMD := $(SPHINX_PY) -m sphinx
SPHINX_OUT := $(SPHINX_BUILD_DIR)/html

docs: clean_doc doxygen api_generator sphinx_html       ## Generate documentation

doxygen:                                                ## Generate Doxygen XML documentation
	@echo ">>> [DOC] Generating Doxygen XML"
	doxygen $(DOXYFILE)

api_generator:                                          ## Run Sphinx API generator
	@echo ">>> [DOC] Running API generator (api_generator)"
	$(SPHINX_PY) $(SPHINX_API_SCRIPT_PATH)

sphinx_html:                                            ## Build HTML Sphinx documentation 
	@echo ">>> [DOC] Building Sphinx HTML documentation..."
	LC_ALL=C.UTF-8 LANG=C.UTF-8 $(SPHINX_BUILD_CMD) -b html $(SPHINX_SOURCE_DIR) $(SPHINX_BUILD_DIR)/html
	@echo ">>> [DOCS] HTML documentation generated in $(SPHINX_BUILD_DIR)/html"

clean_doc:                                              ## Clean documentation
	@echo ">>> [CLEAN] Cleaning documentation"
	rm -rf $(SPHINX_OUT)/* docs/doxygen/* docs/source/api/* docs/source/readme/* docs/build/html

# -----------------------------------------------------------------------------
# Help
# -----------------------------------------------------------------------------
help:              ## Show this help message
	@echo "Available make targets:"
	@grep -E '^[a-zA-Z0-9_-]+:.*?## .*$$' $(firstword $(MAKEFILE_LIST)) \
        	| awk 'BEGIN {FS = ":.*?## "}; {printf "  \033[1;36m%-20s\033[0m %s\n", $$1, $$2}'
	@echo ""
	@echo "Optional build options (set with 'make <target> OPTION=1'):"
	@echo "  USE_INTEL=1     Use Intel MPI compiler (mpiicc) instead of PETSc default"
	@echo "  USE_EXTRAE=1    Build binary with Extrae support"
