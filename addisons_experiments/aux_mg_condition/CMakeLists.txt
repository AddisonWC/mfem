cmake_minimum_required(VERSION 3.16)
project(aux_mg_condition LANGUAGES CXX)

# Condition numbers of the HCT/Argyris multigrids in hx_paper_experiments,
# examples/ex43_hx, and miniapps/solvers/biharmonic_gmg. Each driver includes
# the original source with main renamed, so it measures the code as written.
find_package(MFEM CONFIG REQUIRED)
set(MFEM_SOURCE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/../.." CACHE PATH "MFEM source")

foreach(driver hx_paper_mg ex43_hx_mg biharmonic_mg)
  add_executable(${driver} ${driver}.cpp)
  target_link_libraries(${driver} PRIVATE mfem)
  target_compile_features(${driver} PRIVATE cxx_std_11)
endforeach()
target_compile_definitions(hx_paper_mg PRIVATE
  HX_DEFAULT_MESH="${MFEM_SOURCE_DIR}/data/inline-tri.mesh")
add_executable(galerkin_check galerkin_check.cpp)
target_link_libraries(galerkin_check PRIVATE mfem)
target_compile_features(galerkin_check PRIVATE cxx_std_11)
target_compile_definitions(galerkin_check PRIVATE
  HX_DEFAULT_MESH="${MFEM_SOURCE_DIR}/data/inline-tri.mesh")
add_executable(coarse_gauge_mg coarse_gauge_mg.cpp)
target_link_libraries(coarse_gauge_mg PRIVATE mfem)
target_compile_features(coarse_gauge_mg PRIVATE cxx_std_11)
target_compile_definitions(coarse_gauge_mg PRIVATE
  HX_DEFAULT_MESH="${MFEM_SOURCE_DIR}/data/inline-tri.mesh")
add_executable(h2norm h2norm.cpp)
target_link_libraries(h2norm PRIVATE mfem)
target_compile_features(h2norm PRIVATE cxx_std_11)
target_compile_definitions(h2norm PRIVATE
  HX_DEFAULT_MESH="${MFEM_SOURCE_DIR}/data/inline-tri.mesh")
