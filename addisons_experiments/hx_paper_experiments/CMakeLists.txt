cmake_minimum_required(VERSION 3.16)
project(hx_paper_experiments LANGUAGES CXX)

# Standalone: consumes an already built MFEM (with SuiteSparse) and nothing
# else from addisons_experiments or examples/.
find_package(MFEM CONFIG REQUIRED)
set(MFEM_SOURCE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/../.." CACHE PATH
    "MFEM source tree supplying the default mesh")

add_executable(hx_paper hx_paper.cpp)
target_link_libraries(hx_paper PRIVATE mfem)
target_compile_features(hx_paper PRIVATE cxx_std_11)
target_compile_definitions(hx_paper PRIVATE
  HX_DEFAULT_MESH="${MFEM_SOURCE_DIR}/data/inline-tri.mesh")

include(CTest)
if(BUILD_TESTING)
  foreach(element jm hz aw)
    add_test(NAME check_${element}_exact
             COMMAND hx_paper -e ${element} -r 1 -k 2 -A "0.01" -check)
    add_test(NAME check_${element}_gmg
             COMMAND hx_paper -e ${element} -r 2 -aux gmg -gs 2 -s jacobi -w 0.5
                     -A "2 0.3 0.1 0.3 1 0 0.1 0 1.5" -check)
  endforeach()
  set_property(TEST check_jm_exact check_jm_gmg check_hz_exact check_hz_gmg
               check_aw_exact check_aw_gmg PROPERTY ENVIRONMENT "OPENBLAS_NUM_THREADS=1")
endif()
