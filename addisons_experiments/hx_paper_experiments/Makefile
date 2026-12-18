# Use an existing in-tree MFEM Makefile build.
MFEM_DIR ?= ../..
include $(MFEM_DIR)/config/config.mk

all: build/hx_paper build/cantilever

build/hx_paper: hx_paper.cpp hx_common.hpp $(MFEM_LIB_FILE) $(MFEM_DIR)/config/config.mk Makefile
	mkdir -p $(@D)
	$(MFEM_CXX) $(MFEM_FLAGS) \
	  -DHX_DEFAULT_MESH='"$(CURDIR)/meshes/unit-square-4x4.mesh"' \
	  $< -o $@ $(MFEM_LIBS)

build/cantilever: cantilever.cpp hx_common.hpp $(MFEM_LIB_FILE) $(MFEM_DIR)/config/config.mk Makefile
	mkdir -p $(@D)
	$(MFEM_CXX) $(MFEM_FLAGS) \
	  -DCANTILEVER_MESH='"$(CURDIR)/meshes/cantilever_topopt_tri.mesh"' \
	  $< -o $@ $(MFEM_LIBS)
