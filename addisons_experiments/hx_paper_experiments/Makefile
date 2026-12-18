# Build the paper tables against an existing MFEM Make build with SuiteSparse.
.DEFAULT_GOAL := tables
.DELETE_ON_ERROR:
EXPERIMENT_DIR := $(abspath $(dir $(lastword $(MAKEFILE_LIST))))
MFEM_DIR ?= $(abspath $(EXPERIMENT_DIR)/../..)
BUILD_DIR ?= $(EXPERIMENT_DIR)/build
OUT ?= $(EXPERIMENT_DIR)/output/tables
include $(MFEM_DIR)/config/config.mk

MESHES := $(EXPERIMENT_DIR)/meshes
BEAM := $(MESHES)/cantilever-coarse.mesh
STRESS := $(BUILD_DIR)/hx_paper
ELASTICITY := $(BUILD_DIR)/cantilever
SCRIPTS := $(EXPERIMENT_DIR)/tables
RUNS := $(OUT)/runs
export OPENBLAS_NUM_THREADS := 1
export OMP_NUM_THREADS := 1

.PHONY: all drivers hx_paper cantilever tables
all: tables
drivers: hx_paper cantilever
hx_paper: $(STRESS)
cantilever: $(ELASTICITY)
$(STRESS): CPPFLAGS += -DHX_DEFAULT_MESH='"$(MESHES)/unit-square-4x4.mesh"'
$(ELASTICITY): CPPFLAGS += -DCANTILEVER_MESH='"$(BEAM)"'
$(STRESS) $(ELASTICITY): $(BUILD_DIR)/%: $(EXPERIMENT_DIR)/%.cpp \
        $(EXPERIMENT_DIR)/hx_common.hpp $(EXPERIMENT_DIR)/Makefile \
        $(MFEM_LIB_FILE) $(MFEM_DIR)/config/config.mk
	@mkdir -p $(@D)
	$(MFEM_CXX) $(MFEM_FLAGS) $(CPPFLAGS) $< -o $@ $(MFEM_LIBS)

# A single CSV per solve lets the two square tables share the beta = 1 runs.
ELEMENTS := jm aw hz
LEVELS := 0 1 2 3 4 5
BETAS := 0.000001 0.001 1 1000 1000000
LAMBDAS := 1 1000 1000000
square = $(foreach e,$(ELEMENTS),$(foreach r,$(LEVELS),$(foreach b,$(2),\
         $(RUNS)/square/$(e)-$(1)-$(r)-$(b).csv)))
$(OUT)/multigrid_table.csv: $(call square,exact,1) $(call square,gmg,1)
$(OUT)/coeff_table.csv: $(call square,gmg,$(BETAS))
$(OUT)/disc_table.csv: $(foreach e,$(ELEMENTS),$(foreach b,$(BETAS),\
                       $(RUNS)/disc/$(e)-$(b).csv))
$(OUT)/elasticity_table.csv: $(foreach e,$(ELEMENTS),$(foreach a,$(LAMBDAS),\
                            $(foreach b,$(LAMBDAS),$(RUNS)/beam/$(e)-$(a)-$(b).csv)))

# The first filename field is the element. The remaining fields are numeric
# parameters or the auxiliary solver. Use decimal notation for small beta.
field = $(word $(1),$(subst -, ,$*))
$(RUNS)/square/%.csv: $(STRESS) $(MESHES)/unit-square-4x4.mesh
	@mkdir -p $(@D)
	$< -m $(word 2,$^) -e $(call field,1) -aux $(call field,2) \
	  -r $(call field,3) -A $(call field,4) \
	  -lmaxit $(if $(filter 0,$(call field,3)),150,700) > $@ 2> $(@:.csv=.log)

$(RUNS)/disc/%.csv: $(STRESS) $(MESHES)/disk-inclusion.mesh
	@mkdir -p $(@D)
	$< -m $(word 2,$^) -e $(call field,1) -aux gmg \
	  -r 3 -A 1 -bi $(call field,2) -lmaxit 700 > $@ 2> $(@:.csv=.log)

$(RUNS)/beam/%.csv: $(ELASTICITY) $(BEAM)
	@mkdir -p $(@D)
	$< -m $(word 2,$^) -e $(call field,1) -aux gmg -r 2 \
	  -lambda $(call field,2) -li $(call field,3) \
	  > $@ 2> $(@:.csv=.log)

TABLES := multigrid_table coeff_table disc_table elasticity_table
.PHONY: $(TABLES)
tables: $(TABLES)
$(TABLES): %: $(OUT)/%.tex
$(addprefix $(OUT)/,$(addsuffix .csv,$(TABLES))):
	head -n 1 $< > $@
	@for f in $^; do tail -n +2 $$f || exit 1; done >> $@

$(OUT)/%.tex: $(OUT)/%.csv $(SCRIPTS)/format.py
	python3 -B $(SCRIPTS)/format.py $* $< > $@

# Small regression cases. Unweighted Argyris transfer stalls at high contrast.
.PHONY: check
check: drivers
	@set -e; for e in $(ELEMENTS); do \
	  $(STRESS) -e $$e -r 0 -aux exact -lmaxit 150; \
	  $(STRESS) -e $$e -r 1 -m $(MESHES)/disk-inclusion.mesh \
	    -bi 1e-6 -aux gmg -maxit 50 -lmaxit 0; \
	  $(ELASTICITY) -e $$e -r 1 -m $(MESHES)/cantilever-test.mesh \
	    -li 1e6 -tol 1e-10 -check; \
	done
