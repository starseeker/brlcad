if(BRLCAD_ENABLE_TK)
  set(TCL_ENABLE_TK ON)
endif(BRLCAD_ENABLE_TK)

find_package_tcl()

set(
  MGED_SOURCES
  adc.c
  attach.c
  axes.c
  buttons.c
  chgmodel.c
  chgtree.c
  chgview.c
  clone.c
  cmd.cpp
  color_scheme.c
  columns.c
  display-command.c
  dodraw.c
  doevent.c
  scene_refresh.c
  edsol.c
  f_db.c
  facedef.c
  fbserv.c
  grid.c
  history.c
  hud.c
  mater.c
  menu.c
  mged.c
  mged_impl.cpp
  mged_startup.c
  mover.c
  overlay.c
  plot.c
  rect.c
  rtif.c
  scroll.c
  set.c
  setup.c
  share.c
  tclsync.c
  tedit.c
  titles.c
  track.c
  update.c
  usepen.c
  utility1.c
  vparse.c
  wdb_obj.c
)

cmakefiles(hud.h)

if(HAVE_WINDOWS_H)
  # Windows applications require an rc file to embed their icons.
  enable_language(RC)
  set(MGED_SOURCES ${MGED_SOURCES} mged.rc)
endif(HAVE_WINDOWS_H)

set(
  mged_libs
  libtclcad
  libged
  libwdb
  libimgstream
  libnmg
  Threads::Threads
  ${WS2_32_LIBRARY}
  ${OPENGL32_LIBRARY}
)

# Ideally we'd build as GUI for Windows to avoid the command window popping up,
# but I'm not sure if that would be a problem for scripting with mged.exe on
# Windows so leave it for now...
if(BRLCAD_ENABLE_TCL)
  set(MGED_INCLUDE_DIRS
    ${CMAKE_CURRENT_BINARY_DIR}
    ${CMAKE_CURRENT_SOURCE_DIR}
    ${CMAKE_CURRENT_SOURCE_DIR}/../libtermio
    ${TK_INCLUDE_PATH}
    ${BRLCAD_X11_INCLUDE_DIRS}
  )
  brlcad_addexec(mged "${MGED_SOURCES}" "${mged_libs}")
  if(TK_LIBRARY)
    target_compile_definitions(mged PRIVATE HAVE_TK=1)
  endif(TK_LIBRARY)
  brlcad_include_dirs(mged MGED_INCLUDE_DIRS PRIVATE)
  add_target_deps(mged Tktable itcl_pkgIndex itk_pkgIndex TclIndexBld)
  # MGED commands may dispatch libged plugins and ged_exec subprocesses.
  # Build those runtime helpers with the executable so command-driven LoD
  # workflows cannot start with a partially populated BRLCAD_ROOT.
  if(TARGET ged_plugins)
    add_dependencies(mged ged_plugins)
  endif(TARGET ged_plugins)
  if(TARGET ged_subprocesses)
    add_dependencies(mged ged_subprocesses)
  endif(TARGET ged_subprocesses)
  if(TARGET ged_exec)
    add_dependencies(mged ged_exec)
  endif(TARGET ged_exec)
  if(TARGET rt)
    add_dependencies(mged rt)
  endif(TARGET rt)
  # The headless Obol smoke scripts inspect their captures with these built
  # utilities.  Make a focused `ninja mged` sufficient to run the tests.
  if(TARGET png-pix AND TARGET pixstat)
    add_dependencies(mged png-pix pixstat)
  endif(TARGET png-pix AND TARGET pixstat)

  # MGED needs the tclIndex and pkgIndex files set up correctly
	  add_dependencies(mged TclIndexBld)

  brlcad_add_test(
    NAME mged_gqa_separate_prefix
    COMMAND
      "${CMAKE_COMMAND}"
      "-DMGED=$<TARGET_FILE:mged>"
      "-DDB=${CMAKE_SOURCE_DIR}/src/libged/tests/draw/moss.g"
      "-DTEST_DIR=${CMAKE_CURRENT_BINARY_DIR}"
      -P "${CMAKE_CURRENT_SOURCE_DIR}/test_gqa_prefix.cmake"
  )

  brlcad_addexec(mged_startup_test "tests/mged_startup_test.c;mged_startup.c" libbu TEST)
  set(MGED_STARTUP_TEST_INCLUDE_DIRS "${CMAKE_CURRENT_SOURCE_DIR}")
  if(TARGET mged_startup_test)
    brlcad_include_dirs(mged_startup_test MGED_STARTUP_TEST_INCLUDE_DIRS PRIVATE)
  endif()
  brlcad_add_test(NAME mged_startup_modes COMMAND mged_startup_test)

  brlcad_add_test(
    NAME mged_command_options
    COMMAND
      "${CMAKE_COMMAND}"
      "-DMGED=$<TARGET_FILE:mged>"
      "-DTEST_DIR=${CMAKE_CURRENT_BINARY_DIR}"
      -P "${CMAKE_CURRENT_SOURCE_DIR}/test_command_options.cmake"
  )

  brlcad_add_test(
    NAME mged_get_regions_leading_dash
    COMMAND
      "${CMAKE_COMMAND}"
      "-DMGED=$<TARGET_FILE:mged>"
      "-DTEST_DIR=${CMAKE_CURRENT_BINARY_DIR}"
      -P "${CMAKE_CURRENT_SOURCE_DIR}/test_get_regions.cmake"
  )
	  if(SH_EXEC)
	    if(TCL_TCLSH)
	      brlcad_add_test(NAME mged_obol_host_config
		COMMAND ${TCL_TCLSH}
		"${CMAKE_CURRENT_SOURCE_DIR}/mged_obol_host_config.tcl"
		"${CMAKE_SOURCE_DIR}/src/tclscripts/mged/openw.tcl")
	    endif(TCL_TCLSH)

	    brlcad_add_test(NAME mged_obol_smoke
	      COMMAND ${SH_EXEC} "${CMAKE_CURRENT_SOURCE_DIR}/mged_obol_smoke.sh"
	      "$<TARGET_FILE:mged>" "${CMAKE_SOURCE_DIR}/src/libged/tests/draw/moss.g"
	      "${CMAKE_CURRENT_BINARY_DIR}")
	    set_property(TEST mged_obol_smoke APPEND PROPERTY ENVIRONMENT BRLCAD_ROOT=${CMAKE_BINARY_DIR})

	    if(UNIX)
	      find_program(MGED_XVFB_RUN_EXECUTABLE xvfb-run)
	      if(MGED_XVFB_RUN_EXECUTABLE)
		brlcad_add_test(NAME mged_tkobol_attach_smoke
		  COMMAND ${SH_EXEC} ${BRLCAD_SOURCE_DIR}/misc/CMake/scripts/xvfb_test.sh
		  ${MGED_XVFB_RUN_EXECUTABLE} ${SH_EXEC}
		  "${CMAKE_CURRENT_SOURCE_DIR}/mged_tkobol_attach_smoke.sh"
		  "$<TARGET_FILE:mged>" "${CMAKE_SOURCE_DIR}/src/libged/tests/draw/moss.g"
		  "${CMAKE_CURRENT_BINARY_DIR}")
		set_property(TEST mged_tkobol_attach_smoke APPEND PROPERTY ENVIRONMENT BRLCAD_ROOT=${CMAKE_BINARY_DIR})
		set_property(TEST mged_tkobol_attach_smoke PROPERTY SKIP_RETURN_CODE 125)
		brlcad_add_test(NAME mged_tkobol_framebuffer_matrix
		  COMMAND ${SH_EXEC} ${BRLCAD_SOURCE_DIR}/misc/CMake/scripts/xvfb_test.sh
		  ${MGED_XVFB_RUN_EXECUTABLE} ${SH_EXEC}
		  "${CMAKE_CURRENT_SOURCE_DIR}/mged_tkobol_framebuffer_matrix.sh"
		  "$<TARGET_FILE:mged>"
		  "${CMAKE_BINARY_DIR}/share/db/faa/Generic_Twin.g"
		  "${CMAKE_CURRENT_BINARY_DIR}")
		set_tests_properties(mged_tkobol_framebuffer_matrix
		  PROPERTIES TIMEOUT 180 SKIP_RETURN_CODE 125)
		set_property(TEST mged_tkobol_framebuffer_matrix APPEND PROPERTY
		  ENVIRONMENT BRLCAD_ROOT=${CMAKE_BINARY_DIR})
	      endif(MGED_XVFB_RUN_EXECUTABLE)
	    endif(UNIX)

	    brlcad_add_test(NAME mged_obol_ert_smoke
	      COMMAND ${SH_EXEC} "${CMAKE_CURRENT_SOURCE_DIR}/mged_obol_ert_smoke.sh"
	      "$<TARGET_FILE:mged>" "${CMAKE_SOURCE_DIR}/src/libged/tests/draw/moss.g"
	      "${CMAKE_CURRENT_BINARY_DIR}")
	    set_tests_properties(mged_obol_ert_smoke PROPERTIES TIMEOUT 90)
	    set_property(TEST mged_obol_ert_smoke APPEND PROPERTY ENVIRONMENT BRLCAD_ROOT=${CMAKE_BINARY_DIR})

	    brlcad_add_test(NAME mged_obol_progressive_lod
	      COMMAND ${SH_EXEC} "${CMAKE_CURRENT_SOURCE_DIR}/mged_obol_progressive_lod.sh"
	      "$<TARGET_FILE:mged>" "${CMAKE_SOURCE_DIR}/src/libged/tests/draw/moss.g"
	      "${CMAKE_CURRENT_BINARY_DIR}" "${CMAKE_COMMAND}")
	    set_tests_properties(mged_obol_progressive_lod PROPERTIES TIMEOUT 120)
	    set_property(TEST mged_obol_progressive_lod APPEND PROPERTY ENVIRONMENT BRLCAD_ROOT=${CMAKE_BINARY_DIR})

	    brlcad_add_test(NAME mged_obol_edit_restore
	      COMMAND ${SH_EXEC} "${CMAKE_CURRENT_SOURCE_DIR}/mged_obol_edit_restore.sh"
	      "$<TARGET_FILE:mged>" "${CMAKE_SOURCE_DIR}/src/libged/tests/draw/moss.g"
	      "${CMAKE_CURRENT_BINARY_DIR}" "${CMAKE_COMMAND}")
	    set_tests_properties(mged_obol_edit_restore PROPERTIES
	      TIMEOUT 90 SKIP_RETURN_CODE 125)
	    set_property(TEST mged_obol_edit_restore APPEND PROPERTY ENVIRONMENT BRLCAD_ROOT=${CMAKE_BINARY_DIR})
	  endif(SH_EXEC)

  # MGED is one of the programs that gets a start menu entry
  set_property(
    INSTALL "${BIN_DIR}/$<TARGET_FILE_NAME:mged>"
    PROPERTY CPACK_START_MENU_SHORTCUTS "MGED ${BRLCAD_VERSION}"
  )
  set_property(INSTALL "${BIN_DIR}/$<TARGET_FILE_NAME:mged>" PROPERTY CPACK_DESKTOP_SHORTCUTS "MGED ${BRLCAD_VERSION}")
else(BRLCAD_ENABLE_TCL)
  cmakefiles(${MGED_SOURCES} tests/mged_startup_test.c)
endif(BRLCAD_ENABLE_TCL)

brlcad_addexec(cad_boundp cad_boundp.c "libbu;${M_LIBRARY}")

brlcad_addexec(cad_parea cad_parea.c libbu)

set(
  mged_ignore_files
  CMakeLists.txt
  LIBGED_COMMAND_COVERAGE.md
  cmd.h
  f_cmd.h
  menu.h
  mged_obol_ert_smoke.sh
  mged_obol_edit_restore.sh
  mged_obol_host_config.tcl
  mged_obol_progressive_lod.sh
  mged_obol_smoke.sh
  mged_obol_test_helpers.sh
  mged_tkobol_attach_smoke.sh
  mged_tkobol_attach_smoke.tcl
  mged_tkobol_framebuffer_matrix.sh
  mged.h
  mged.ico
  mged.rc
  mged_display.h
  mged_impl.h
  mged_startup.h
  mged_wdb.h
  sedit.h
  test_command_options.cmake
  test_gqa_prefix.cmake
  test_get_regions.cmake
)
cmakefiles(${mged_ignore_files})

# Local Variables:
# tab-width: 8
# mode: cmake
# indent-tabs-mode: t
# End:
# ex: shiftwidth=2 tabstop=8
