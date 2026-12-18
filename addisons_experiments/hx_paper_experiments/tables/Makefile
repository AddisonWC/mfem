# LaTeX tables from the HX stress and mixed elasticity drivers.
#
#   make -j4          build the drivers, run the experiments, write every table
#   make element_table / tau_table / disk_table / elasticity_table
#   make clean        remove all runs and tables
#
# Runs are shared between tables: ../output/tables/runs/<mesh>/ holds one CSV
# and stderr log per run. Each table directory
# ../output/tables/<table>/ gets results.csv (its rows), <table>.tex (a
# tabular), and <table>_preview.pdf.

TABLES_DIR := $(patsubst %/,%,$(dir $(abspath $(lastword $(MAKEFILE_LIST)))))
EXPERIMENT_DIR := $(abspath $(TABLES_DIR)/..)
REPO_DIR := $(abspath $(EXPERIMENT_DIR)/../..)

MFEM_DIR ?= $(if $(wildcard $(REPO_DIR)/config/config.mk),$(REPO_DIR),$(REPO_DIR)/build-hx)
BUILD_DIR ?= $(EXPERIMENT_DIR)/build
HX_PAPER := $(BUILD_DIR)/hx_paper
CANTILEVER := $(BUILD_DIR)/cantilever
MESH_DIR := $(EXPERIMENT_DIR)/meshes
OUT := $(EXPERIMENT_DIR)/output/tables
RUN_DIR := $(OUT)/runs

# Settings for the stress operator with compliance A = tau I.
ELEMENTS := jm aw hz
LANCZOS_STEPS := 700
SETTINGS = -k 1 -s macro -w 0.3333333333333333 \
           -tol 1e-8 -maxit 2000 -lmaxit $(LANCZOS_STEPS) -ltol 0 -seed 1
GS_SWEEPS := 3

# run-names(mesh, elements, auxes, refinements, taus)
run-names = $(foreach e,$(2),$(foreach a,$(3),$(foreach r,$(4),\
              $(foreach t,$(5),$(RUN_DIR)/$(1)/$(e)-$(a)-r$(r)-tau$(t).csv))))

# element_table: unit square, nx = 4..128, exact and multigrid, tau = 1.
SQUARE := unit-square-4x4
SQUARE_REFINEMENTS := 0 1 2 3 4 5
ELEMENT_RUNS := $(call run-names,$(SQUARE),$(ELEMENTS),exact gmg,$(SQUARE_REFINEMENTS),1)
# Use decimal notation since '-' separates fields in the run filenames.
TAUS := 0.000001 0.001 1 1000 1000000
TAU_RUNS := $(call run-names,$(SQUARE),$(ELEMENTS),gmg,$(SQUARE_REFINEMENTS),$(TAUS))
# On the 4x4 mesh the matrices have only 320 to 587 rows. Stop before
# roundoff destroys orthogonality near exhaustion of the Krylov space.
$(call run-names,$(SQUARE),$(ELEMENTS),exact gmg,0,$(TAUS)): LANCZOS_STEPS := 150
# Both solvers use the same finest mesh within each study.
DISK := disk-inclusion
FILLED := cantilever_topopt_tri_filled
LAMBDAS := 1 1000 1000000
disk-runs = $(foreach e,$(ELEMENTS),$(foreach t,$(TAUS),\
            $(RUN_DIR)/$(DISK)/$(e)-$(1)-r3-$(t).csv))
elasticity-runs = $(foreach e,$(ELEMENTS),$(foreach a,$(LAMBDAS),\
                  $(foreach b,$(LAMBDAS),\
                  $(RUN_DIR)/$(FILLED)/elasticity/$(e)-$(1)-r1-$(a)-$(b).csv)))
# The original stress sweep on the beam is still available explicitly.
CANTILEVER_RUNS := $(foreach e,$(ELEMENTS),$(foreach t,$(TAUS),\
                   $(RUN_DIR)/$(FILLED)/stress/$(e)-$(t).csv))

DISK_TABLES := disk_exact_table disk_gmg_table
ELASTICITY_TABLES := elasticity_exact_table elasticity_gmg_table
TABLES := element_table tau_table $(DISK_TABLES) $(ELASTICITY_TABLES)

.PHONY: all hx_paper cantilever tables clean disk_figure disk_table elasticity_table cantilever_table $(TABLES)
.DELETE_ON_ERROR:
.SECONDARY:
.SECONDEXPANSION:

# Build both drivers before checking run timestamps.
all:
	$(MAKE) -f $(TABLES_DIR)/Makefile hx_paper cantilever
	$(MAKE) -f $(TABLES_DIR)/Makefile tables

hx_paper: $(HX_PAPER)
cantilever: $(CANTILEVER)
ifneq ($(wildcard $(MFEM_DIR)/config/config.mk),)
include $(MFEM_DIR)/config/config.mk
$(HX_PAPER) $(CANTILEVER): $(BUILD_DIR)/%: $(EXPERIMENT_DIR)/%.cpp \
    $(EXPERIMENT_DIR)/hx_common.hpp $(EXPERIMENT_DIR)/Makefile \
    $(MFEM_LIB_FILE) $(MFEM_DIR)/config/config.mk
	$(MAKE) -C $(EXPERIMENT_DIR) MFEM_DIR=$(abspath $(MFEM_DIR)) \
	  BUILD_DIR=$(abspath $(BUILD_DIR)) $(abspath $@)
else
$(BUILD_DIR)/CMakeCache.txt: $(EXPERIMENT_DIR)/CMakeLists.txt
	cmake -S $(EXPERIMENT_DIR) -B $(BUILD_DIR) -DMFEM_DIR=$(MFEM_DIR)
$(HX_PAPER) $(CANTILEVER): $(BUILD_DIR)/%: $(EXPERIMENT_DIR)/%.cpp \
    $(EXPERIMENT_DIR)/hx_common.hpp $(BUILD_DIR)/CMakeCache.txt
	cmake --build $(BUILD_DIR) --target $*
endif

tables: $(TABLES) disk_figure
disk_table: $(DISK_TABLES) disk_figure
elasticity_table: $(ELASTICITY_TABLES)
$(foreach t,$(TABLES) cantilever_table,$(eval $(t): $(OUT)/$(t)/$(t).tex $(OUT)/$(t)/$(t)_preview.pdf))

# Parse the fields of a run filename, using decimal notation for small tau.
run-word = $(word $(1),$(subst -, ,$(notdir $*)))
$(RUN_DIR)/$(SQUARE)/%.csv: $(HX_PAPER) $(MESH_DIR)/$(SQUARE).mesh $(TABLES_DIR)/Makefile
	@mkdir -p $(@D)
	OPENBLAS_NUM_THREADS=1 $(HX_PAPER) $(SETTINGS) -m $(MESH_DIR)/$(SQUARE).mesh \
	  -e $(call run-word,1) -aux $(call run-word,2) \
	  -r $(patsubst r%,%,$(call run-word,3)) \
	  -A $(patsubst tau%,%,$(call run-word,4)) \
	  $(if $(filter gmg,$(call run-word,2)),-gs $(GS_SWEEPS)) \
	  > $@ 2> $(@:.csv=.log)

$(RUN_DIR)/$(DISK)/%.csv: $(HX_PAPER) $(MESH_DIR)/$(DISK).mesh $(TABLES_DIR)/Makefile
	@mkdir -p $(@D)
	OPENBLAS_NUM_THREADS=1 $(HX_PAPER) $(SETTINGS) -m $(MESH_DIR)/$(DISK).mesh \
	  -e $(call run-word,1) -aux $(call run-word,2) -gs $(GS_SWEEPS) \
	  -r $(patsubst r%,%,$(call run-word,3)) -A 1 -ti $(call run-word,4) \
	  > $@ 2> $(@:.csv=.log)

$(RUN_DIR)/$(FILLED)/stress/%.csv: $(HX_PAPER) $(MESH_DIR)/$(FILLED).mesh $(TABLES_DIR)/Makefile
	@mkdir -p $(@D)
	OPENBLAS_NUM_THREADS=1 $(HX_PAPER) $(SETTINGS) -m $(MESH_DIR)/$(FILLED).mesh \
	  -e $(call run-word,1) -r 0 -aux exact -A 1 -ti $(call run-word,2) \
	  > $@ 2> $(@:.csv=.log)

$(RUN_DIR)/$(FILLED)/elasticity/%.csv: $(CANTILEVER) $(MESH_DIR)/$(FILLED).mesh $(TABLES_DIR)/Makefile
	@mkdir -p $(@D)
	OPENBLAS_NUM_THREADS=1 $(CANTILEVER) -m $(MESH_DIR)/$(FILLED).mesh \
	  -e $(call run-word,1) -aux $(call run-word,2) -gs $(GS_SWEEPS) \
	  -r $(patsubst r%,%,$(call run-word,3)) \
	  -lambda $(call run-word,4) -li $(call run-word,5) \
	  -mu 1 -tol 1e-8 -maxit 5000 > $@ 2> $(@:.csv=.log)

define merge-runs
	@mkdir -p $(@D)
	head -n 1 $(firstword $^) > $@
	for f in $^; do tail -n +2 $$f; done >> $@
endef
$(OUT)/element_table/results.csv: $(ELEMENT_RUNS)
	$(merge-runs)
$(OUT)/tau_table/results.csv: $(TAU_RUNS)
	$(merge-runs)
$(OUT)/cantilever_table/results.csv: $(CANTILEVER_RUNS)
	$(merge-runs)
$(OUT)/disk_exact_table/results.csv: $(call disk-runs,exact)
	$(merge-runs)
$(OUT)/disk_gmg_table/results.csv: $(call disk-runs,gmg)
	$(merge-runs)
$(OUT)/elasticity_exact_table/results.csv: $(call elasticity-runs,exact)
	$(merge-runs)
$(OUT)/elasticity_gmg_table/results.csv: $(call elasticity-runs,gmg)
	$(merge-runs)

# The two solver variants of each study share a formatter.
formatter = $(or $(formatter-$(1)),$(1))
$(foreach t,$(DISK_TABLES) cantilever_table,$(eval formatter-$(t) := inclusion_table))
$(foreach t,$(ELASTICITY_TABLES),$(eval formatter-$(t) := elasticity_table))
$(OUT)/%.tex: $(OUT)/$$(dir $$*)results.csv \
              $(TABLES_DIR)/$$(call formatter,$$(notdir $$*)).py $(TABLES_DIR)/table_common.py
	python3 $(word 2,$^) $< $(filter gmg exact,$(subst _, ,$(notdir $*))) > $@

disk_figure: $(OUT)/disk-inclusion-diagram.pdf
$(OUT)/disk-inclusion-diagram.pdf: $(MESH_DIR)/disk-inclusion-diagram.tex
	@mkdir -p $(@D)
	cd $(@D) && pdflatex -interaction=nonstopmode -halt-on-error $< > /dev/null

$(OUT)/%_preview.pdf: $(OUT)/%.tex
	printf '%s\n' '\documentclass[12pt,border=6pt]{standalone}' \
	  '\usepackage{amsmath,booktabs,multirow,graphicx,siunitx}' \
	  '\begin{document}' '\input{$(notdir $<)}' '\end{document}' \
	  > $(OUT)/$*_preview.tex
	cd $(dir $<) && pdflatex -interaction=nonstopmode -halt-on-error \
	  $(notdir $*)_preview.tex > /dev/null

clean:
	rm -rf $(OUT)
