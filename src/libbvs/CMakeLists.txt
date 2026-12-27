set(
  LIBBVS_SRCS
  view.c
)

set(BVS_LOCAL_INCLUDE_DIRS ${CMAKE_CURRENT_SOURCE_DIR})

# Note - libbvs_deps is defined by ${BRLCAD_SOURCE_DIR}/src/source_dirs.cmake
brlcad_addlib(libbvs "${LIBBVS_SRCS}" "" "${BVS_LOCAL_INCLUDE_DIRS}"
  PUBLIC_LIBS ${libbvs_deps}
  PRIVATE_LIBS ${M_LIBRARY}
)
set_target_properties(libbvs PROPERTIES VERSION 1.0.0 SOVERSION 1)
if(HIDE_INTERNAL_SYMBOLS)
  set_property(TARGET libbvs APPEND PROPERTY COMPILE_DEFINITIONS "BVS_DLL_EXPORTS")
  if(TARGET libbvs-obj)
    set_property(TARGET libbvs-obj APPEND PROPERTY COMPILE_DEFINITIONS "BVS_DLL_EXPORTS")
  endif(TARGET libbvs-obj)
endif(HIDE_INTERNAL_SYMBOLS)

add_subdirectory(tests)

cmakefiles(
  CMakeLists.txt
  view.c
)

# Local Variables:
# tab-width: 8
# mode: cmake
# indent-tabs-mode: t
# End:
# ex: shiftwidth=2 tabstop=8
