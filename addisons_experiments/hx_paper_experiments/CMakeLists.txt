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
    # Catch loss of scaling through the PCG convergence check.
    add_test(NAME check_${element}_large_tau
             COMMAND hx_paper -e ${element} -r 0 -k 1
                     -w 0.3333333333333333 -A 10000
                     -maxit 60 -lmaxit 0 -check)
    add_test(NAME check_${element}_tau_inclusions
             COMMAND hx_paper -e ${element} -r 1 -k 1 -aux gmg -gs 3
                     -m "${CMAKE_CURRENT_SOURCE_DIR}/meshes/cantilever-test.mesh"
                     -w 0.3333333333333333 -A 1 -ti 100 -lmaxit 0 -check)
    set_property(TEST check_${element}_exact check_${element}_gmg
                 check_${element}_large_tau check_${element}_tau_inclusions
                 PROPERTY ENVIRONMENT "OPENBLAS_NUM_THREADS=1")
  endforeach()
  add_test(NAME check_jm_large_tau_gmg
           COMMAND hx_paper -e jm -r 1 -k 1 -aux gmg -gs 3 -w 0.3333333333333333
                   -A 10000 -maxit 60 -lmaxit 0 -check)
  add_test(NAME check_jm_small_tau_gmg
           COMMAND hx_paper -e jm -r 1 -k 1 -aux gmg -gs 3 -w 0.3333333333333333
                   -A 0.0001 -maxit 60 -lmaxit 0 -check)
  set_tests_properties(check_jm_large_tau_gmg check_jm_small_tau_gmg
                       PROPERTIES ENVIRONMENT "OPENBLAS_NUM_THREADS=1")
endif()

add_executable(cantilever cantilever.cpp)
target_link_libraries(cantilever PRIVATE mfem)
target_compile_features(cantilever PRIVATE cxx_std_11)
target_compile_definitions(cantilever PRIVATE
  CANTILEVER_MESH="${CMAKE_CURRENT_SOURCE_DIR}/meshes/cantilever_topopt_tri.mesh")

if(BUILD_TESTING)
  foreach(element jm aw hz)
    foreach(lambda 1 1000000)
      add_test(NAME cantilever_${element}_${lambda}
               COMMAND cantilever -e ${element} -lambda ${lambda} -tol 1e-10
                       -m "${CMAKE_CURRENT_SOURCE_DIR}/meshes/cantilever-test.mesh"
                       -check)
    endforeach()
    add_test(NAME cantilever_${element}_inclusions
             COMMAND cantilever -e ${element} -lambda 1 -li 1000000 -tol 1e-10
                     -m "${CMAKE_CURRENT_SOURCE_DIR}/meshes/cantilever-test.mesh"
                     -check)
    add_test(NAME cantilever_${element}_gmg_inclusions
             COMMAND cantilever -e ${element} -lambda 1 -li 1000000 -tol 1e-10
                     -m "${CMAKE_CURRENT_SOURCE_DIR}/meshes/cantilever-test.mesh"
                     -aux gmg -gs 3 -r 1 -check)
    set_tests_properties(cantilever_${element}_gmg_inclusions
                         PROPERTIES ENVIRONMENT "OPENBLAS_NUM_THREADS=1")
  endforeach()
endif()
