if(BRLCAD_ENABLE_TCL)
  if(BRLCAD_ENABLE_TK)
    set(TCL_ENABLE_TK ON)
  endif(BRLCAD_ENABLE_TK)
  find_package_tcl(REQUIRED)

  function(tclcad_package_version result package_name)
    file(
      GLOB package_dirs
      LIST_DIRECTORIES true
      RELATIVE "${CMAKE_BINARY_DIR}/${LIB_DIR}"
      "${CMAKE_BINARY_DIR}/${LIB_DIR}/${package_name}4.*"
      )
    list(FILTER package_dirs INCLUDE REGEX "^${package_name}4\\.[0-9]+(\\.[0-9]+)*$")
    if(package_dirs)
      list(SORT package_dirs COMPARE NATURAL ORDER DESCENDING)
      list(GET package_dirs 0 package_dir)
      string(REGEX REPLACE "^${package_name}" "" package_version "${package_dir}")
      set(${result} "${package_version}" PARENT_SCOPE)
    endif(package_dirs)
  endfunction(tclcad_package_version)

  tclcad_package_version(ITCL_VERSION itcl)
  tclcad_package_version(ITK_VERSION itk)
  if(EXISTS ${CMAKE_BINARY_DIR}/${LIB_DIR}/Iwidgets4.1.1)
    set(IWIDGETS_VERSION "4.1.1")
  endif(EXISTS ${CMAKE_BINARY_DIR}/${LIB_DIR}/Iwidgets4.1.1)
endif()

set(
  LIBTCLCAD_SRCS
  auto_path.c
  bn.c
  bu.c
  command_io.cpp
  commands.c
  cmdhist.c
  tkobol_init.c
  eval.c
  fb.c
  fbserv.c
  global.c
  init.c
  mouse.c
  namespace.c
  polygons.c
  rt.c
  tkImgFmtPIX.c
  view/arrows.c
  view/autoview.c
  view/axes.c
  view/draw.c
  view/faceplate.c
  view/labels.c
  view/lines.c
  view/refresh.c
  view/util.c
  view_data.c
  wrapper.c
)

if(BRLCAD_ENABLE_TCL AND BRLCAD_ENABLE_TK AND TK_LIBRARY)
  brlcad_find_package(LITEHTML REQUIRED)
endif()
add_subdirectory(tklitehtml)
list(APPEND LIBTCLCAD_SRCS ${TKLITEHTML_SOURCES})

set(TCLCAD_TKOBOL_HOST OFF)
set(TCLCAD_TKOBOL_DEFINITIONS)
set(TCLCAD_TKOBOL_PLATFORM_DEFINITION)
if(BRLCAD_ENABLE_TK AND BRLCAD_ENABLE_OPENGL)
  find_package(OpenGL)
  if("${TK_WINDOWING_SYSTEM}" STREQUAL "x11")
    find_package(X11)
    if(OPENGL_FOUND AND X11_FOUND)
      set(TCLCAD_TKOBOL_HOST ON)
      set(TCLCAD_TKOBOL_DEFINITIONS TOGL_X11 TOGL_USE_OVERLAY=0)
      set(TCLCAD_TKOBOL_PLATFORM_DEFINITION TKOBOL_X11)
    endif()
  elseif(WIN32)
    if(OPENGL_FOUND)
      set(TCLCAD_TKOBOL_HOST ON)
      set(TCLCAD_TKOBOL_DEFINITIONS TOGL_WGL TOGL_USE_OVERLAY=0)
      set(TCLCAD_TKOBOL_PLATFORM_DEFINITION TKOBOL_WGL)
    endif()
  endif()
  if(TCLCAD_TKOBOL_HOST)
    set(TCLCAD_TKOBOL_HOST ON)
    list(APPEND LIBTCLCAD_SRCS
      tkobol/tk-obol-host.cpp
      tkobol/display-provider.cpp
      tkobol/vendor/togl/togl.c
    )
    set_property(
      SOURCE tkobol/tk-obol-host.cpp
      APPEND
      PROPERTY COMPILE_DEFINITIONS ${TCLCAD_TKOBOL_PLATFORM_DEFINITION}
    )
    if(WIN32)
      list(APPEND LIBTCLCAD_SRCS tkobol/vendor/togl/toglFont.c)
      set_property(
        SOURCE tkobol/vendor/togl/toglFont.c
        APPEND
        PROPERTY COMPILE_DEFINITIONS TOGL_WGL
      )
    endif()
    set_property(
      SOURCE tkobol/vendor/togl/togl.c
      APPEND
      PROPERTY COMPILE_DEFINITIONS ${TCLCAD_TKOBOL_DEFINITIONS}
    )
  endif(TCLCAD_TKOBOL_HOST)
endif(BRLCAD_ENABLE_TK AND BRLCAD_ENABLE_OPENGL)

if(BRLCAD_ENABLE_TCL)
  # Include directories needed by libtclcad users
  set(TCLCAD_INCLUDE_DIRS ${TCL_INCLUDE_PATH})
  if(TK_INCLUDE_PATH)
    set(TCLCAD_INCLUDE_DIRS ${TCLCAD_INCLUDE_DIRS} ${TK_INCLUDE_PATH} ${BRLCAD_X11_INCLUDE_DIRS})
  endif(TK_INCLUDE_PATH)

  # Include directories only needed by the implementation
  set(TCLCAD_LOCAL_INCLUDE_DIRS ${PNG_INCLUDE_DIRS} ${TKLITEHTML_INCLUDE_DIR})
  if(BRLCAD_ENABLE_X11)
    set(TCLCAD_XLIBS ${TCLCAD_XLIBS} ${BRLCAD_X11_LIBRARIES})
  endif(BRLCAD_ENABLE_X11)

  # Note - libtclcad_deps is defined by ${BRLCAD_SOURCE_DIR}/src/source_dirs.cmake
  set(TCLCAD_PUBLIC_LIBS ${libtclcad_deps} TCL::TCL)
  set(TCLCAD_PRIVATE_LIBS ${TCLCAD_XLIBS} PNG::PNG libicv)
  if(TKLITEHTML_SOURCES)
    list(APPEND TCLCAD_PRIVATE_LIBS LITEHTML::LITEHTML)
  endif()
  if(TCLCAD_TKOBOL_HOST)
    list(APPEND TCLCAD_PRIVATE_LIBS libBObol ${OPENGL_LIBRARIES})
  endif()
  if(TK_LIBRARY)
    set(TCLCAD_PUBLIC_LIBS ${TCLCAD_PUBLIC_LIBS} TK::TK)
  endif(TK_LIBRARY)

  brlcad_addlib(libtclcad "${LIBTCLCAD_SRCS}" "${TCLCAD_INCLUDE_DIRS}" "${TCLCAD_LOCAL_INCLUDE_DIRS}"
    PUBLIC_LIBS ${TCLCAD_PUBLIC_LIBS}
    PRIVATE_LIBS ${TCLCAD_PRIVATE_LIBS}
    # refresh.c has an incompatible Unity include-order requirement.
    UNITY_BUILD_SKIP view/refresh.c bu.c ${TKLITEHTML_SOURCES}
    # The full static library link is too large for some testing environments -
    # disable this test
    NO_STATIC_LINK_TEST
  )
  if(TKLITEHTML_SOURCES AND BRLCAD_PGO AND BRLCAD_PGO_PHASE STREQUAL "GENERATE" AND CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    # GCC can mistake placement delete in map node construction for a free.
    target_link_options(libtclcad PRIVATE -Wno-error=free-nonheap-object)
  endif()
  set(ptargets libtclcad)
  if(TARGET libtclcad-obj)
    list(APPEND ptargets libtclcad-obj)
  endif(TARGET libtclcad-obj)
  foreach(pt ${ptargets})
    if(ITCL_VERSION)
      target_compile_definitions(${pt} PRIVATE ITCL_VERSION=\"${ITCL_VERSION}\")
    endif(ITCL_VERSION)
    if(ITK_VERSION)
      target_compile_definitions(${pt} PRIVATE ITK_VERSION=\"${ITK_VERSION}\")
    endif(ITK_VERSION)
    if(IWIDGETS_VERSION)
      target_compile_definitions(${pt} PRIVATE IWIDGETS_VERSION=\"${IWIDGETS_VERSION}\")
    endif(IWIDGETS_VERSION)
    if(TK_LIBRARY)
      target_compile_definitions(${pt} PRIVATE HAVE_TK)
    endif(TK_LIBRARY)
    if(TCLCAD_TKOBOL_HOST)
      target_compile_definitions(${pt} PRIVATE HAVE_TKOBOL_HOST)
    endif()
  endforeach(pt ${ptargets})

  set_target_properties(libtclcad PROPERTIES VERSION 20.0.1 SOVERSION 20)
  if(TCLCAD_TKOBOL_HOST)
    # The public libtclcad provider API is the explicit, minimal toolkit edge
    # for standalone callers.  It is not a separate provider library.
    set_property(TARGET libtclcad PROPERTY
      TCLCAD_OBOL_DISPLAY_PROVIDER_AVAILABLE TRUE)
  endif(TCLCAD_TKOBOL_HOST)
  if(TARGET itcl_pkgIndex)
    add_dependencies(libtclcad itcl_pkgIndex)
  endif(TARGET itcl_pkgIndex)
  if(TARGET itk_pkgIndex)
    add_dependencies(libtclcad itk_pkgIndex)
  endif(TARGET itk_pkgIndex)

  # For anyone to do anything with tclcad, we need the libged plugins
  add_dependencies(libtclcad ged_plugins)
endif(BRLCAD_ENABLE_TCL)

add_subdirectory(tests)

cmakefiles(
  ${LIBTCLCAD_SRCS}
  draw_view_move_helpers.h
  tclcad_private.h
  view/view.h
  tkobol/tk-obol-host.cpp
  tkobol/display-provider.cpp
  tkobol/vendor/togl/LICENSE
  tkobol/vendor/togl/README.brlcad
  tkobol/vendor/togl/Tcl3D_License.txt
  tkobol/vendor/togl/togl.c
  tkobol/vendor/togl/togl.h
  tkobol/vendor/togl/toglFont.c
  tkobol/vendor/togl/toglFont.h
  CMakeLists.txt
)

# Local Variables:
# tab-width: 8
# mode: cmake
# indent-tabs-mode: t
# End:
# ex: shiftwidth=2 tabstop=8
