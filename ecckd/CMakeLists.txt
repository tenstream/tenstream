include_directories ("${CMAKE_CURRENT_SOURCE_DIR}")

set( files
  "ecckd_base.F90"
  "ecckd_pprts.F90"
  "ecckd_optprop.F90"
  )

# PPRTS
add_library( tenstr_ecckd_objs OBJECT ${files} )
if(ENABLE_OPENMP)
  set_property(SOURCE ecckd_pprts.F90 ecckd_optprop.F90 APPEND PROPERTY COMPILE_OPTIONS ${OpenMP_Fortran_FLAGS})
endif()
add_dependencies(tenstr_ecckd_objs
  pprts_base
  pprts_rrtmg
  repwvl_pprts
  )
if(ENABLE_PLEXRT)
  add_dependencies(tenstr_ecckd_objs
    plexrt
    pprts
    )
endif()

add_library( ecckd_pprts $<TARGET_OBJECTS:tenstr_ecckd_objs> )
TARGET_LINK_LIBRARIES( ecckd_pprts
  pprts_base
  tenstr_disort
  pprts_rrtmg
  repwvl_pprts
  ${EXTLIB} ${USERLIB} ${LIBS})

configure_file("${CMAKE_CURRENT_SOURCE_DIR}/data/ecckd-1.0_lw_climate_fsck-16_ckd-definition.nc" ${TENSTREAM_SHARE_DIR}/ecckd-1.0_lw_climate_fsck-16_ckd-definition.nc COPYONLY)
configure_file("${CMAKE_CURRENT_SOURCE_DIR}/data/ecckd-1.0_sw_climate_rgb-16_ckd-definition.nc"  ${TENSTREAM_SHARE_DIR}/ecckd-1.0_sw_climate_rgb-16_ckd-definition.nc COPYONLY)
configure_file("${CMAKE_CURRENT_SOURCE_DIR}/data/fu-muskatel-rough_ice_scattering.nc"  ${TENSTREAM_SHARE_DIR}/fu-muskatel-rough_ice_scattering.nc COPYONLY)
configure_file("${CMAKE_CURRENT_SOURCE_DIR}/data/mie_droplet_scattering.nc"  ${TENSTREAM_SHARE_DIR}/mie_droplet_scattering.nc COPYONLY)
