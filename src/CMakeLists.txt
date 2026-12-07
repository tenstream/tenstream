
#message( "Entering tenstream src dir with EXTLIB==${EXTLIB} ")

include_directories (${CMAKE_CURRENT_SOURCE_DIR})
include_directories(${INCLUDE_DIRS})

if (CMAKE_Fortran_COMPILER_ID MATCHES "Intel")
  SET_SOURCE_FILES_PROPERTIES(ranlux.F90 PROPERTIES COMPILE_FLAGS -nowarn)
else()
  SET_SOURCE_FILES_PROPERTIES(ranlux.F90 PROPERTIES COMPILE_FLAGS -Wno-error)
endif()
SET_SOURCE_FILES_PROPERTIES(c_syscall_constants.c PROPERTIES COMPILE_FLAGS "-D_DEFAULT_SOURCE")


include(CheckSymbolExists)
check_symbol_exists(nc_set_log_level "netcdf.h" HAVE_NC_SET_LOG_LEVEL)
if (${HAVE_NC_SET_LOG_LEVEL})
  SET_SOURCE_FILES_PROPERTIES(netcdfio.F90 PROPERTIES COMPILE_DEFINITIONS __HAVE_NC_SET_LOG_LEVEL__=TRUE)
else(${HAVE_NC_SET_LOG_LEVEL})
  SET_SOURCE_FILES_PROPERTIES(netcdfio.F90 PROPERTIES COMPILE_DEFINITIONS __HAVE_NC_SET_LOG_LEVEL__=FALSE)
  message(STATUS "Could not find C function for 'nc_set_log_level'
     -- this is however needed if you want to show hdf5 error messages through the netcdf functions.
     If you need to debug netcdf/IO, recompile your netcdf-c lib with --enable-logging")
endif(${HAVE_NC_SET_LOG_LEVEL})


set(preprocessed_files "")
file( GLOB preprocessing_files *.fypp )
foreach ( infile ${preprocessing_files} )
  GET_FILENAME_COMPONENT(basename "${infile}" NAME_WE )

  SET(outfile "${CMAKE_CURRENT_BINARY_DIR}/${basename}.F90")
  message(STATUS "Preprocessing <${FYPP_EXE}> ${infile} -> ${outfile}")

  ADD_CUSTOM_COMMAND(
    OUTPUT "${outfile}"
    COMMAND ${Python_EXECUTABLE} ${FYPP_EXE} "${infile}" "${outfile}"
    MAIN_DEPENDENCY "${infile}"
    DEPENDS ${FYPP_EXE}
    VERBATIM
    )

  list(APPEND preprocessed_files "${outfile}")
endforeach ()


set( general_sources
  ${preprocessed_files}
  "adaptive_spectral_integration.F90"
  "buildings.F90"
  "tenstr_atm.F90"
  "c_syscall_constants.c"
  "c_syscall_wrappers.F90"
  "data_parameters.F90"
  "tenstream_log.F90"
  "options_database.F90"
  "eddington.F90"
  "interpolation.F90"
  "mmap.F90"
  "pprts_base.F90"
  "pprts_explicit.F90"
  "pprts_explicit_kernel_kinds.F90"
  "pprts_postprocess.F90"
  "pprts_sor.F90"
  "ranlux.F90"
  "schwarzschild.F90"
  "search.F90"
  "mcdmda.F90"
  "tenstream_options.F90"
  "twostream.F90"
  "xdmf_export.F90"
  )

if(WITH_PETSC)
  list(APPEND general_sources
    "petsc_helpers.F90"
    )
endif()

set( optprop_sources
  "boxmc_geometry.F90"
  "boxmc.F90"
  "optprop_parameters.F90"
  "LUT_param_phi.F90"
  "optprop_LUT.F90"
  "optprop_ANN.F90"
  "optprop_base.F90"
  "optprop.F90"
  "geometric_coeffs.F90"
  )

set( solver_sources
  "pprts.F90"
  "pprts_1D_solvers.F90"
  )

if(WITH_PETSC)
  list(APPEND solver_sources
    "pprts_shell.F90"
    "pprts_external_solvers.F90"
    )
endif()

if(BUILD_FORNADO)
  SET_SOURCE_FILES_PROPERTIES(optprop_ANN.F90
    PROPERTIES COMPILE_DEFINITIONS HAVE_FORNADO)
endif()

if(WITH_PETSC)
  include(CheckSymbolExists)
  check_symbol_exists(OMPI_MPI_H "mpi.h" HAVE_OMPI)
  if(HAVE_OMPI)
    SET_SOURCE_FILES_PROPERTIES(petsc_helpers.F90
      PROPERTIES COMPILE_DEFINITIONS HAVE_OMPI)
  endif()
endif()

# pprts_base libs
add_library( pprts_base_objs OBJECT ${general_sources} ${optprop_sources} )
if(BUILD_FORNADO)
  add_dependencies(pprts_base_objs ${FORNADO_LIBS})
endif()

# kernels of the explicit solver for the CPU
set(_cpu_kernels ${CMAKE_CURRENT_SOURCE_DIR}/pprts_explicit_kernels.F90)
target_sources(pprts_base_objs PRIVATE ${_cpu_kernels})
if(ENABLE_OPENMP)
  # ecckd calls search and helper_functions from its threads, they need the flags to have private local variables.
  # pprts and pprts_sor have loops over the cells for absorption, sources, flux scaling and lookup points.
  set_property(SOURCE ${_cpu_kernels} search.F90 helper_functions.F90 pprts.F90 pprts_sor.F90
    APPEND PROPERTY COMPILE_OPTIONS ${OpenMP_Fortran_FLAGS})
endif()

# the same kernels for the GPU, either with a separate compiler or with the normal one to run them on the CPU
set(_gpu_kernels ${CMAKE_CURRENT_SOURCE_DIR}/pprts_explicit_gpu_kernels.F90)
set_property(SOURCE ${_gpu_kernels} APPEND PROPERTY OBJECT_DEPENDS ${_cpu_kernels})
if(GPU_Fortran_COMPILER)
  get_directory_property(_gpu_defs COMPILE_DEFINITIONS)
  list(TRANSFORM _gpu_defs PREPEND "-D")
  separate_arguments(_gpu_flags UNIX_COMMAND "${GPU_Fortran_FLAGS}")
  set(_kinds ${CMAKE_CURRENT_SOURCE_DIR}/pprts_explicit_kernel_kinds.F90)
  file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/gpu)
  add_custom_command(OUTPUT ${TENSTR_GPU_LIB}
    COMMAND ${GPU_Fortran_COMPILER} ${_gpu_flags} ${_gpu_defs} -shared -fPIC ${_kinds} ${_gpu_kernels} -o ${TENSTR_GPU_LIB}
    DEPENDS ${_kinds} ${_gpu_kernels} ${_cpu_kernels}
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/gpu # keeps its .mod files away from the other compiler
    VERBATIM)
  add_custom_target(tenstream_gpu DEPENDS ${TENSTR_GPU_LIB})
  add_dependencies(pprts_base_objs tenstream_gpu)
else()
  target_sources(pprts_base_objs PRIVATE ${_gpu_kernels})
endif()

add_library( pprts_base $<TARGET_OBJECTS:pprts_base_objs> )
target_link_libraries( pprts_base ${FORNADO_LIBS} ${EXTLIB})

# pprts solver lib
add_library( pprts_objs OBJECT ${solver_sources} )
add_dependencies( pprts_objs pprts_base tenstr_disort )
if(WITH_PETSC)
  add_dependencies( pprts_objs plexrt )
endif()
add_library( pprts $<TARGET_OBJECTS:pprts_objs> )
if(WITH_PETSC)
  target_link_libraries( pprts pprts_base plexrt ${EXTLIB})
else()
  target_link_libraries( pprts pprts_base ${EXTLIB})
endif()

# CreateLUT binaries
if(ENABLE_EXAMPLES)
  file( GLOB streams createLUT*.[fF]90 )
  foreach ( stream ${streams} )
    GET_FILENAME_COMPONENT(basename "${stream}" NAME_WE )
    GET_FILENAME_COMPONENT(fnameext "${stream}" EXT )

    add_executable("${basename}" "${basename}${fnameext}" )
    target_link_libraries( "${basename}" pprts_base ${EXTLIB})
    install(TARGETS ${basename} DESTINATION bin/)
  endforeach ()
endif()
