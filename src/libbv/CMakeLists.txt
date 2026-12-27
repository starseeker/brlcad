set(
  LIBBV_SRCS
  adc.c
  diff.c
  font.c
  hash.c
  knobs.cpp
  lod.cpp
  plot3.c
  polygon.c
  polygon_op.cpp
  polygon_fill.cpp
  snap.c
  util.cpp
  vlist.c
  view_sets.cpp
)

set(BV_LOCAL_INCLUDE_DIRS ${CMAKE_CURRENT_SOURCE_DIR})

# Note - libbv_deps is defined by ${BRLCAD_SOURCE_DIR}/src/source_dirs.cmake
brlcad_addlib(libbv "${LIBBV_SRCS}" "" "${BV_LOCAL_INCLUDE_DIRS}"
  PUBLIC_LIBS ${libbv_deps}
  PRIVATE_LIBS ${WINSOCK_LIB}
  # Compatibility functions need libbg's default Plot3 prefix.
  UNITY_BUILD_SKIP plot3.c
)
set_target_properties(libbv PROPERTIES VERSION 20.0.1 SOVERSION 20)

add_subdirectory(tests)

cmakefiles(
  CMakeLists.txt
  TODO
  bv_private.h
)

# Local Variables:
# tab-width: 8
# mode: cmake
# indent-tabs-mode: t
# End:
# ex: shiftwidth=2 tabstop=8
