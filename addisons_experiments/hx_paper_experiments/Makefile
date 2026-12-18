# Use an existing in-tree MFEM Makefile build.
MFEM_DIR ?= ../..
BUILD_DIR ?= build
include $(MFEM_DIR)/config/config.mk

all: $(BUILD_DIR)/hx_paper $(BUILD_DIR)/cantilever

$(BUILD_DIR)/hx_paper: hx_paper.cpp hx_common.hpp $(MFEM_LIB_FILE) $(MFEM_DIR)/config/config.mk Makefile
	mkdir -p $(@D)
	$(MFEM_CXX) $(MFEM_FLAGS) \
	  -DHX_DEFAULT_MESH='"$(CURDIR)/meshes/unit-square-4x4.mesh"' \
	  $< -o $@ $(MFEM_LIBS)

$(BUILD_DIR)/cantilever: cantilever.cpp hx_common.hpp $(MFEM_LIB_FILE) $(MFEM_DIR)/config/config.mk Makefile
	mkdir -p $(@D)
	$(MFEM_CXX) $(MFEM_FLAGS) \
	  -DCANTILEVER_MESH='"$(CURDIR)/meshes/cantilever_topopt_tri.mesh"' \
	  $< -o $@ $(MFEM_LIBS)
