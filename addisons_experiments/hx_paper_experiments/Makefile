# Build the paper tables against an existing MFEM Make build with SuiteSparse.
.DEFAULT_GOAL := tables
.DELETE_ON_ERROR:
EXPERIMENT_DIR := $(abspath $(dir $(lastword $(MAKEFILE_LIST))))
MFEM_DIR ?= $(abspath $(EXPERIMENT_DIR)/../..)
BUILD_DIR ?= $(EXPERIMENT_DIR)/build
OUT ?= $(EXPERIMENT_DIR)/output/tables
include $(MFEM_DIR)/config/config.mk

MESHES := $(EXPERIMENT_DIR)/meshes
BEAM := $(EXPERIMENT_DIR)/results/cantilever-three-level/cantilever-coarse.mesh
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

# A single CSV per solve lets the two square tables share the tau = 1 runs.
ELEMENTS := jm aw hz
LEVELS := 0 1 2 3 4 5
TAUS := 0.000001 0.001 1 1000 1000000
LAMBDAS := 1 1000 1000000
square = $(foreach e,$(ELEMENTS),$(foreach r,$(LEVELS),$(foreach t,$(2),\
         $(RUNS)/square/$(e)-$(1)-$(r)-$(t).csv)))
$(OUT)/multigrid_table.csv: $(call square,exact,1) $(call square,gmg,1)
$(OUT)/tau_table.csv: $(call square,gmg,$(TAUS))
$(OUT)/disc_table.csv: $(foreach e,$(ELEMENTS),$(foreach t,$(TAUS),\
                       $(RUNS)/disc/$(e)-$(t).csv))
$(OUT)/elasticity_table.csv: $(foreach e,$(ELEMENTS),$(foreach a,$(LAMBDAS),\
                            $(foreach b,$(LAMBDAS),$(RUNS)/beam/$(e)-$(a)-$(b).csv)))

# The first filename field is the element. The remaining fields are numeric
# parameters or the auxiliary solver. Use decimal notation for small tau.
field = $(word $(1),$(subst -, ,$*))
STRESS_ARGS := -k 1 -s macro -w 0.3333333333333333 -gs 3 -tol 1e-8 \
               -maxit 2000 -ltol 0 -seed 1
$(RUNS)/square/%.csv: $(STRESS) $(MESHES)/unit-square-4x4.mesh
	@mkdir -p $(@D)
	$< $(STRESS_ARGS) -m $(word 2,$^) -e $(call field,1) -aux $(call field,2) \
	  -r $(call field,3) -A $(call field,4) \
	  -lmaxit $(if $(filter 0,$(call field,3)),150,700) > $@ 2> $(@:.csv=.log)

$(RUNS)/disc/%.csv: $(STRESS) $(MESHES)/disk-inclusion.mesh
	@mkdir -p $(@D)
	$< $(STRESS_ARGS) -m $(word 2,$^) -e $(call field,1) -aux gmg \
	  -r 3 -A 1 -ti $(call field,2) -lmaxit 700 > $@ 2> $(@:.csv=.log)

$(RUNS)/beam/%.csv: $(ELASTICITY) $(BEAM)
	@mkdir -p $(@D)
	$< -m $(word 2,$^) -e $(call field,1) -aux gmg -gs 3 -r 2 -mu 1 \
	  -lambda $(call field,2) -li $(call field,3) -tol 1e-8 -maxit 5000 \
	  > $@ 2> $(@:.csv=.log)

TABLES := multigrid_table tau_table disc_table elasticity_table
.PHONY: $(TABLES)
tables: $(TABLES)
$(TABLES): %: $(OUT)/%.tex
$(addprefix $(OUT)/,$(addsuffix .csv,$(TABLES))):
	head -n 1 $< > $@
	@for f in $^; do tail -n +2 $$f || exit 1; done >> $@

$(OUT)/multigrid_table.tex: $(SCRIPTS)/element_table.py
$(OUT)/tau_table.tex: $(SCRIPTS)/tau_table.py
$(OUT)/disc_table.tex: $(SCRIPTS)/inclusion_table.py
$(OUT)/elasticity_table.tex: $(SCRIPTS)/elasticity_table.py
$(OUT)/%.tex: $(OUT)/%.csv $(SCRIPTS)/table_common.py
	python3 -B $(filter-out $(SCRIPTS)/table_common.py,$(filter %.py,$^)) $< \
	  $(if $(filter disc_table elasticity_table,$*),gmg) > $@
