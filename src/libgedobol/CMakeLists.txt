set(GEDOBOL_SRCS scene.cpp faceplate.cpp)
cmakefiles(CMakeLists.txt ${GEDOBOL_SRCS} faceplate.h test_scene.cpp)

if(NOT BRLCAD_ENABLE_OBOL)
  return()
endif()

brlcad_addlib(libgedobol "${GEDOBOL_SRCS}" "" ""
  PUBLIC_LIBS "libged;libBObol"
  ALL_CXX
)
set_target_properties(libgedobol PROPERTIES VERSION 1.0.0 SOVERSION 1)

brlcad_addexec(ged_test_obol_scene test_scene.cpp "libgedobol;libwdb" TEST ALL_CXX)
if(TARGET ged_test_obol_scene)
  add_dependencies(ged_test_obol_scene ged_plugins)
  brlcad_add_test(NAME ged_test_obol_scene COMMAND ged_test_obol_scene)
  set_property(TEST ged_test_obol_scene APPEND PROPERTY ENVIRONMENT BRLCAD_ROOT=${CMAKE_BINARY_DIR})
endif()
