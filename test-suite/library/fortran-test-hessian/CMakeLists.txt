cmake_minimum_required(VERSION 3.25...3.29)
project(library_mode_test_hessian LANGUAGES Fortran)

find_package(Wannier90 REQUIRED)

add_executable(hessian hessian.F90)
target_link_libraries(hessian PRIVATE Wannier90::wannier90)
if (Wannier90_MPI)
  # under MPI the driver initialises MPI and hands mpi_comm_world to the library
  find_package(MPI REQUIRED COMPONENTS Fortran)
  target_link_libraries(hessian PRIVATE MPI::MPI_Fortran)
  target_compile_definitions(hessian PRIVATE W90_MPI)
endif ()

enable_testing()

# GaAs, 4 bands and 4 Wannier functions on a 2x2x2 mesh: the data of testw90_example01.
# The checks are made at two gauges:
#   near:      the projected gauge, next to the minimum of the spread
#   displaced: that gauge rotated by a fixed finite step, far from the minimum
set(_data ${CMAKE_CURRENT_SOURCE_DIR}/../../tests/testw90_example01/gaas)
set(_args_near)
set(_args_displaced 0.1)

function(add_hessian_test gauge nprocs)
  # each run gets its own directory: the library writes <seedname>.wout
  set(_dir ${CMAKE_CURRENT_BINARY_DIR}/${gauge}_np${nprocs})
  configure_file(gaas.win ${_dir}/gaas.win COPYONLY)
  configure_file(${_data}.mmn ${_dir}/gaas.mmn COPYONLY)
  configure_file(${_data}.amn ${_dir}/gaas.amn COPYONLY)
  if (nprocs EQUAL 1)
    add_test(NAME hessian_${gauge}
            COMMAND $<TARGET_FILE:hessian> gaas ${_args_${gauge}}
            WORKING_DIRECTORY ${_dir}
    )
  else ()
    add_test(NAME hessian_${gauge}_np${nprocs}
            COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${nprocs} ${MPIEXEC_PREFLAGS}
            $<TARGET_FILE:hessian> ${MPIEXEC_POSTFLAGS} gaas ${_args_${gauge}}
            WORKING_DIRECTORY ${_dir}
    )
  endif ()
endfunction()

foreach (gauge IN ITEMS near displaced)
  add_hessian_test(${gauge} 1)
  if (Wannier90_MPI)
    add_hessian_test(${gauge} 2)
  endif ()
endforeach ()
