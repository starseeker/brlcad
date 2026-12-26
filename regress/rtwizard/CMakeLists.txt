# Tests for image generation via rtwizard
if(BUILD_TESTING AND TARGET rtwizard)
  # Native file rendering does not start fbserv.  The framebuffer transport
  # test uses authenticated managed servers, so parallel test runs cannot
  # connect to or alter another RtWizard instance's framebuffer.

  # Convenience target to run only the rtwizard regression tests:
  add_custom_target(
    regress-rtwizard
    COMMAND
      ${CMAKE_CTEST_COMMAND} -C "$<CONFIG>" -L Regression -R regress-rtwiz --output-on-failure --output-log
      "${CMAKE_BINARY_DIR}/regress-rtwizard_output.log"
  )
  set_target_properties(regress-rtwizard PROPERTIES FOLDER "BRL-CAD Regression Tests/rtwizard")

  # This target also acts like the check target in that it depends on the
  # necessary inputs for the CTest tests
  add_dependencies(regress-rtwizard rtwizard icv pixcmp pixstat m35.g moss.g arb8_showcase.g)

  # All rtwizard tests use the same script.  The controls were regenerated
  # after Obol made autoview use the actual combined scene bounds rather than
  # the legacy per-leaf safety cubes.  They also record libbv's single
  # rotation-stable half-diagonal fit of that raw bound; keeping the raw bound
  # and the fit separate avoids applying the historical safety margin twice.
  set(TSCRIPT "${CMAKE_CURRENT_SOURCE_DIR}/regress-rtwiz.cmake.in")

  set(INPUT_FILE "${DATA_DIR}/db/m35.g")
  set(CONTROL_IMAGE "${CMAKE_CURRENT_SOURCE_DIR}/m35_A_ref.pix")
  set(TARGET_IMAGE "${CMAKE_CURRENT_BINARY_DIR}/m35_A.pix")
  set(LOG_FILE "${CMAKE_CURRENT_BINARY_DIR}/m35_A.log")
  set(OPTIONS "all.g -t A --benchmark -s 512")
  brlcad_regression_test(regress-rtwiz_m35_A "rtwizard;pixcmp;imgdiff;m35.g" TEST_SCRIPT "${TSCRIPT}" EXEC rtwizard)
  distclean(${LOG_FILE} ${TARGET_IMAGE})

  set(INPUT_FILE "${DATA_DIR}/db/m35.g")
  set(CONTROL_IMAGE "${CMAKE_CURRENT_SOURCE_DIR}/m35_B_ref.pix")
  set(TARGET_IMAGE "${CMAKE_CURRENT_BINARY_DIR}/m35_B.pix")
  set(LOG_FILE "${CMAKE_CURRENT_BINARY_DIR}/m35_B.log")
  set(OPTIONS "-l component -t B --benchmark -z 2")
  brlcad_regression_test(regress-rtwiz_m35_B "rtwizard;pixcmp;imgdiff;m35.g" TEST_SCRIPT "${TSCRIPT}" EXEC rtwizard)
  distclean(${LOG_FILE} ${TARGET_IMAGE})

  set(INPUT_FILE "${DATA_DIR}/db/m35.g")
  set(CONTROL_IMAGE "${CMAKE_CURRENT_SOURCE_DIR}/m35_C_ref.pix")
  set(TARGET_IMAGE "${CMAKE_CURRENT_BINARY_DIR}/m35_C.pix")
  set(LOG_FILE "${CMAKE_CURRENT_BINARY_DIR}/m35_C.log")
  set(OPTIONS "-c component -l component -t C --benchmark -z 2")
  brlcad_regression_test(regress-rtwiz_m35_C "rtwizard;pixcmp;imgdiff;m35.g" TEST_SCRIPT "${TSCRIPT}" EXEC rtwizard)
  distclean(${LOG_FILE} ${TARGET_IMAGE})

  set(INPUT_FILE "${DATA_DIR}/db/m35.g")
  set(CONTROL_IMAGE "${CMAKE_CURRENT_SOURCE_DIR}/m35_D_ref.pix")
  set(TARGET_IMAGE "${CMAKE_CURRENT_BINARY_DIR}/m35_D.pix")
  set(LOG_FILE "${CMAKE_CURRENT_BINARY_DIR}/m35_D.log")
  set(OPTIONS "-l component -c component/suspension,component/power.train -t D --benchmark -z 2")
  brlcad_regression_test(regress-rtwiz_m35_D "rtwizard;pixcmp;imgdiff;m35.g" TEST_SCRIPT "${TSCRIPT}" EXEC rtwizard)
  distclean(${LOG_FILE} ${TARGET_IMAGE})

  set(INPUT_FILE "${DATA_DIR}/db/m35.g")
  set(CONTROL_IMAGE "${CMAKE_CURRENT_SOURCE_DIR}/m35_E_ref.pix")
  set(TARGET_IMAGE "${CMAKE_CURRENT_BINARY_DIR}/m35_E.pix")
  set(LOG_FILE "${CMAKE_CURRENT_BINARY_DIR}/m35_E.log")
  set(OPTIONS "-g component -c component/power.train -t E --benchmark -z 2")
  brlcad_regression_test(regress-rtwiz_m35_E "rtwizard;pixcmp;imgdiff;m35.g" TEST_SCRIPT "${TSCRIPT}" EXEC rtwizard)
  set_tests_properties(regress-rtwiz_m35_E PROPERTIES TIMEOUT 900)
  distclean(${LOG_FILE} ${TARGET_IMAGE})

  set(INPUT_FILE "${DATA_DIR}/db/m35.g")
  set(CONTROL_IMAGE "${CMAKE_CURRENT_SOURCE_DIR}/m35_F_ref.pix")
  set(TARGET_IMAGE "${CMAKE_CURRENT_BINARY_DIR}/m35_F.pix")
  set(LOG_FILE "${CMAKE_CURRENT_BINARY_DIR}/m35_F.log")
  set(OPTIONS "-l component -g component -c component/power.train -t F --benchmark -z 2")
  brlcad_regression_test(regress-rtwiz_m35_F "rtwizard;pixcmp;imgdiff;m35.g" TEST_SCRIPT "${TSCRIPT}" EXEC rtwizard)
  set_tests_properties(regress-rtwiz_m35_F PROPERTIES TIMEOUT 900)
  distclean(${LOG_FILE} ${TARGET_IMAGE})

  set(INPUT_FILE "${DATA_DIR}/db/m35.g")
  set(CONTROL_IMAGE "${CMAKE_CURRENT_SOURCE_DIR}/m35_edge_only_ref.pix")
  set(TARGET_IMAGE "${CMAKE_CURRENT_BINARY_DIR}/m35_edge_only.pix")
  set(LOG_FILE "${CMAKE_CURRENT_BINARY_DIR}/m35_edge_only.log")
  set(OPTIONS "-l component --benchmark -z 2")
  brlcad_regression_test(regress-rtwiz_m35_edge_only "rtwizard;pixcmp;imgdiff;m35.g" TEST_SCRIPT "${TSCRIPT}" EXEC rtwizard)
  distclean(${LOG_FILE} ${TARGET_IMAGE})

  set(INPUT_FILE "${DATA_DIR}/db/m35.g")
  set(CONTROL_IMAGE "${CMAKE_CURRENT_SOURCE_DIR}/m35_edge_only_color_ref.pix")
  set(TARGET_IMAGE "${CMAKE_CURRENT_BINARY_DIR}/m35_edge_only_color.pix")
  set(LOG_FILE "${CMAKE_CURRENT_BINARY_DIR}/m35_edge_only_color.log")
  set(OPTIONS "-l component --benchmark -z 2 --line-color 100/200/255 -C 30/30/30")
  brlcad_regression_test(regress-rtwiz_m35_edge_only_color "rtwizard;pixcmp;imgdiff;m35.g" TEST_SCRIPT "${TSCRIPT}" EXEC rtwizard)
  distclean(${LOG_FILE} ${TARGET_IMAGE})

  set(INPUT_FILE "${DATA_DIR}/db/m35.g")
  if(OpenSSL_FOUND OR OPENSSL_FOUND)
    set(RTWIZARD_HAVE_TLS 1)
  else()
    set(RTWIZARD_HAVE_TLS 0)
  endif()
  brlcad_regression_test(
    regress-rtwiz_cut_animation
    "rtwizard;icv;pixcmp;pixstat;m35.g"
    TEST_SCRIPT "${CMAKE_CURRENT_SOURCE_DIR}/regress-rtwiz-anim.cmake.in"
    EXEC rtwizard
  )
  brlcad_regression_test(
    regress-rtwiz_animation_presets
    "rtwizard;arb8_showcase.g"
    TEST_SCRIPT "${CMAKE_CURRENT_SOURCE_DIR}/regress-rtwiz-presets.cmake.in"
    EXEC rtwizard
  )
  distclean("${CMAKE_CURRENT_BINARY_DIR}/arb8-animation")

  set(INPUT_FILE "${DATA_DIR}/db/moss.g")
  brlcad_regression_test(
    regress-rtwiz_moss_occlusion
    "rtwizard;moss.g"
    TEST_SCRIPT "${CMAKE_CURRENT_SOURCE_DIR}/regress-rtwiz-occlusion.cmake.in"
    EXEC rtwizard
  )
  distclean(${CMAKE_CURRENT_BINARY_DIR}/moss_multi_occlusion.pix ${CMAKE_CURRENT_BINARY_DIR}/moss_multi_occlusion.log)
  # Exercise the historical GUI itself, including the embedded ArcherCore
  # view, production Tk hosts, and the framebuffer-preview IPC path.  The
  # rcfile schedules assertions from inside the wizard event loop so this
  # starts the real rtwizard executable rather than reconstructing its pages
  # in a test harness.
  if(UNIX)
    find_program(RTWIZARD_XVFB_RUN_EXECUTABLE xvfb-run)
    if(RTWIZARD_XVFB_RUN_EXECUTABLE)
      set(RTWIZARD_GUI_SMOKE_OUTPUT "${CMAKE_CURRENT_BINARY_DIR}/rtwizard_gui_smoke.png")
      add_test(
        NAME rtwizard_gui_obol_smoke
        COMMAND
          ${SH_EXEC} ${BRLCAD_SOURCE_DIR}/misc/CMake/scripts/xvfb_test.sh
          ${RTWIZARD_XVFB_RUN_EXECUTABLE} $<TARGET_FILE:rtwizard> --gui -i
          ${BRLCAD_SOURCE_DIR}/src/libged/tests/draw/moss.g -c all.g
      )
      set_property(
        TEST rtwizard_gui_obol_smoke APPEND
        PROPERTY
          ENVIRONMENT
            BRLCAD_ROOT=${CMAKE_BINARY_DIR}
            RTWIZARD_RCFILE=${CMAKE_CURRENT_SOURCE_DIR}/rtwizard_gui_smoke.tcl
            RTWIZARD_GUI_SMOKE_OUTPUT=${RTWIZARD_GUI_SMOKE_OUTPUT}
      )
      set_property(TEST rtwizard_gui_obol_smoke PROPERTY SKIP_RETURN_CODE 125)
      set_property(TEST rtwizard_gui_obol_smoke PROPERTY TIMEOUT 120)
      distclean(${RTWIZARD_GUI_SMOKE_OUTPUT})
    endif(RTWIZARD_XVFB_RUN_EXECUTABLE)
  endif(UNIX)

  set(INPUT_FILE "${DATA_DIR}/db/m35.g")
  brlcad_regression_test(
    regress-rtwiz_fb_transport
    "rtwizard;fbserv;m35.g"
    TEST_SCRIPT "${CMAKE_CURRENT_SOURCE_DIR}/regress-rtwiz-fb.cmake.in"
    EXEC rtwizard
  )
  distclean(
    ${CMAKE_CURRENT_BINARY_DIR}/rtwizard_fb_ipc.log
    ${CMAKE_CURRENT_BINARY_DIR}/rtwizard_fb_ipc.pix
    ${CMAKE_CURRENT_BINARY_DIR}/rtwizard_fb_tcp.log
    ${CMAKE_CURRENT_BINARY_DIR}/rtwizard_fb_tcp.pix
    ${CMAKE_CURRENT_BINARY_DIR}/rtwizard_fb_tls.log
    ${CMAKE_CURRENT_BINARY_DIR}/rtwizard_fb_tls.pix
  )

  brlcad_regression_test(
    regress-rtwiz_files
    "rtwizard;m35.g"
    TEST_SCRIPT "${CMAKE_CURRENT_SOURCE_DIR}/regress-rtwiz-files.cmake.in"
    EXEC rtwizard
  )
  distclean("${CMAKE_CURRENT_BINARY_DIR}/render-files")

  distclean(${CMAKE_CURRENT_BINARY_DIR}/rtedge.log)
endif()

cmakefiles(
  CMakeLists.txt
  m35_A_ref.pix
  m35_B_ref.pix
  m35_C_ref.pix
  m35_D_ref.pix
  m35_E_ref.pix
  m35_F_ref.pix
  m35_edge_only_color_ref.pix
  m35_edge_only_ref.pix
  regress-rtwiz.cmake.in
  regress-rtwiz-occlusion.cmake.in
  regress-rtwiz-anim.cmake.in
  regress-rtwiz-presets.cmake.in
  regress-rtwiz-fb.cmake.in
  regress-rtwiz-files.cmake.in

  rtwizard_gui_smoke.tcl
)

# Local Variables:
# tab-width: 8
# mode: cmake
# indent-tabs-mode: t
# End:
# ex: shiftwidth=2 tabstop=8
