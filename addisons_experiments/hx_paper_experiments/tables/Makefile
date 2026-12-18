# LaTeX tables from hx_paper runs.
#
#   make -j4          build hx_paper, run the experiments, write every table
#   make element_table / tau_table / cantilever_table
#   make clean        remove all runs and tables
#
# Runs are shared between tables: ../output/tables/runs/<mesh>/ holds one CSV
# and stderr log per run, named <element>-<exact|gmg>-r<refinements>-tau<tau>,
# where <mesh> names ../meshes/<mesh>.mesh. Each table directory
# ../output/tables/<table>/ gets results.csv (its rows), <table>.tex (a
# tabular), and <table>_preview.pdf.

TABLES_DIR := $(patsubst %/,%,$(dir $(abspath $(lastword $(MAKEFILE_LIST)))))
EXPERIMENT_DIR := $(abspath $(TABLES_DIR)/..)
REPO_DIR := $(abspath $(EXPERIMENT_DIR)/../..)

MFEM_DIR ?= $(REPO_DIR)/build-hx
BUILD_DIR ?= $(EXPERIMENT_DIR)/build
HX_PAPER := $(BUILD_DIR)/hx_paper
MESH_DIR := $(EXPERIMENT_DIR)/meshes
OUT := $(EXPERIMENT_DIR)/output/tables
RUN_DIR := $(OUT)/runs

# Settings shared by every run. The compliance is A = tau I.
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
# cantilever_table: topology-optimized cantilever, unrefined, exact, tau = 1.
CANTILEVER_RUNS := $(call run-names,cantilever_topopt_tri_nobdr,$(ELEMENTS),exact,0,1)

TABLES := element_table tau_table cantilever_table

.PHONY: all hx_paper tables clean $(TABLES)
.DELETE_ON_ERROR:
.SECONDARY:
.SECONDEXPANSION:

# Build the driver first, so that runs see its final timestamp.
all:
	$(MAKE) -f $(TABLES_DIR)/Makefile hx_paper
	$(MAKE) -f $(TABLES_DIR)/Makefile tables

ifneq ($(wildcard $(MFEM_DIR)/config/config.mk),)
include $(MFEM_DIR)/config/config.mk
hx_paper: $(HX_PAPER)
$(HX_PAPER): $(EXPERIMENT_DIR)/hx_paper.cpp $(MFEM_LIB_FILE) $(MFEM_DIR)/config/config.mk
	@mkdir -p $(@D)
	$(MFEM_CXX) $(MFEM_FLAGS) -DHX_DEFAULT_MESH='"$(REPO_DIR)/data/inline-tri.mesh"' \
	  $< $(MFEM_LIBS) -o $@
else
hx_paper:
	@test -f $(BUILD_DIR)/CMakeCache.txt || \
	  cmake -S $(EXPERIMENT_DIR) -B $(BUILD_DIR) -DMFEM_DIR=$(MFEM_DIR)
	cmake --build $(BUILD_DIR) --target hx_paper
endif

tables: $(TABLES)
$(foreach t,$(TABLES),$(eval $(t): $(OUT)/$(t)/$(t).tex $(OUT)/$(t)/$(t)_preview.pdf))

# The stem is <mesh>/<element>-<aux>-r<refinements>-tau<tau>.
run-mesh = $(MESH_DIR)/$(patsubst %/,%,$(dir $*)).mesh
run-word = $(word $(1),$(subst -, ,$(notdir $*)))
$(RUN_DIR)/%.csv: $(HX_PAPER) $$(run-mesh) $(TABLES_DIR)/Makefile
	@mkdir -p $(@D)
	OPENBLAS_NUM_THREADS=1 $(HX_PAPER) $(SETTINGS) -m $(run-mesh) \
	  -e $(call run-word,1) -aux $(call run-word,2) \
	  -r $(patsubst r%,%,$(call run-word,3)) \
	  -A $(patsubst tau%,%,$(call run-word,4)) \
	  $(if $(filter gmg,$(call run-word,2)),-gs $(GS_SWEEPS)) \
	  > $@ 2> $(@:.csv=.log)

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

$(OUT)/%.tex: $(OUT)/$$(dir $$*)results.csv $(TABLES_DIR)/$$(notdir $$*).py \
              $(TABLES_DIR)/table_common.py
	python3 $(TABLES_DIR)/$(notdir $*).py $< > $@

$(OUT)/%_preview.pdf: $(OUT)/%.tex
	printf '%s\n' '\documentclass[12pt,border=6pt]{standalone}' \
	  '\usepackage{amsmath,booktabs,multirow,graphicx,siunitx}' \
	  '\begin{document}' '\input{$(notdir $<)}' '\end{document}' \
	  > $(OUT)/$*_preview.tex
	cd $(dir $<) && pdflatex -interaction=nonstopmode -halt-on-error \
	  $(notdir $*)_preview.tex > /dev/null

clean:
	rm -rf $(OUT)
