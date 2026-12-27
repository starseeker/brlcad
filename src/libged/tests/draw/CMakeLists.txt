set(
  test_deps
  ged-close
  ged-draw
  ged-dm
  ged-brep
  ged-facetize
  ged-open
  ged-select
  ged-tol
  ged-view
  ged-zap
)

set(
  obol_test_deps
  ged-close
  ged-draw
  ged-brep
  ged-facetize
  ged-open
  ged-select
  ged-tol
  ged-view
  ged-zap
)

brlcad_addexec(ged_test_draw_color "draw_color.cpp;util.cpp" "libged;libBObol;libwdb;librt;libbu;PNG::PNG;ZLIB::ZLIB;Threads::Threads" TEST)
if(TARGET ged_test_draw_color)
  add_dependencies(ged_test_draw_color ged_plugins)
endif()
brlcad_add_test(NAME ged_test_drawing_color COMMAND ged_test_draw_color)
if(TARGET ged_test_draw_color)
  set_property(TEST ged_test_drawing_color APPEND PROPERTY ENVIRONMENT BRLCAD_ROOT=${CMAKE_BINARY_DIR})
endif()

set(basic_view_test_ctrls basic.apng)
brlcad_addexec(ged_test_draw "basic.cpp;util.cpp" "libged;libBObol;PNG::PNG;ZLIB::ZLIB;Threads::Threads" TEST)
if(TARGET ged_test_draw)
  foreach(tdp ${obol_test_deps})
    if (TARGET ${tdp})
      add_dependencies(ged_test_draw ${tdp})
    endif ()
  endforeach()
endif(TARGET ged_test_draw)
brlcad_add_test(NAME ged_test_drawing_basic COMMAND ged_test_draw -c "${CMAKE_CURRENT_SOURCE_DIR}")
if(TARGET ged_test_draw)
  set_property(TEST ged_test_drawing_basic APPEND PROPERTY ENVIRONMENT GED_TEST_DRAW_OBOL_CAPTURE=1)
endif(TARGET ged_test_draw)

set(annotate_test_ctrls annotate.apng)
brlcad_addexec(ged_test_annotate "annotate.cpp;util.cpp" "libged;libBObol;PNG::PNG;ZLIB::ZLIB;Threads::Threads" TEST)
if (TARGET ged_test_annotate)
  foreach(tdp ${obol_test_deps};ged-annotate;ged-attr;ged-g;ged-kill;ged-plot;ged-png;ged-ps)
    if (TARGET ${tdp})
      add_dependencies(ged_test_annotate ${tdp})
    endif ()
  endforeach()
endif()
brlcad_add_test(
  NAME ged_test_drawing_annotate
  COMMAND ged_test_annotate "${CMAKE_CURRENT_SOURCE_DIR}" "${CMAKE_BINARY_DIR}/${DATA_DIR}/db/m35.g"
)
file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/annotate_commands")
brlcad_add_test(
  NAME ged_test_annotate_commands
  COMMAND ged_test_annotate -n "${CMAKE_CURRENT_SOURCE_DIR}" "${CMAKE_BINARY_DIR}/${DATA_DIR}/db/m35.g"
)
set_tests_properties(ged_test_annotate_commands PROPERTIES
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/annotate_commands")
distclean(${CMAKE_CURRENT_BINARY_DIR}/annotate_commands)
distclean(${CMAKE_CURRENT_BINARY_DIR}/m35_annotate_tmp.g)
distclean(${CMAKE_CURRENT_BINARY_DIR}/ged_annotate_test_cache)

if(TARGET ged_test_annotate)
  set_property(TEST ged_test_drawing_annotate APPEND PROPERTY ENVIRONMENT GED_TEST_DRAW_OBOL_CAPTURE=1)
endif()

set(faceplate_test_ctrls faceplate.apng)
brlcad_addexec(ged_test_faceplate "faceplate.cpp;util.cpp" "libged;libBObol;PNG::PNG;ZLIB::ZLIB;Threads::Threads" TEST)
if(TARGET ged_test_faceplate)
  foreach(tdp ${obol_test_deps})
    if (TARGET ${tdp})
      add_dependencies(ged_test_faceplate ${tdp})
    endif ()
  endforeach()
endif(TARGET ged_test_faceplate)
brlcad_add_test(NAME ged_test_drawing_faceplate COMMAND ged_test_faceplate -c "${CMAKE_CURRENT_SOURCE_DIR}")
distclean(${CMAKE_CURRENT_BINARY_DIR}/ged_draw_test_fp_cache)
if(TARGET ged_test_faceplate)
  set_property(TEST ged_test_drawing_faceplate APPEND PROPERTY ENVIRONMENT GED_TEST_DRAW_OBOL_CAPTURE=1)
endif(TARGET ged_test_faceplate)

set(lod_test_ctrls lod.apng)
brlcad_addexec(ged_test_lod "lod.cpp;util.cpp" "libged;libBObol;PNG::PNG;ZLIB::ZLIB;Threads::Threads" TEST)
if(TARGET ged_test_lod)
  foreach(tdp ${obol_test_deps})
    if (TARGET ${tdp})
      add_dependencies(ged_test_lod ${tdp})
    endif ()
  endforeach()
endif(TARGET ged_test_lod)
brlcad_add_test(NAME ged_test_drawing_lod COMMAND ged_test_lod -c "${CMAKE_CURRENT_SOURCE_DIR}")
if(TARGET ged_test_lod)
  set_property(TEST ged_test_drawing_lod APPEND PROPERTY ENVIRONMENT BRLCAD_ROOT=${CMAKE_BINARY_DIR})
  set_property(TEST ged_test_drawing_lod APPEND PROPERTY ENVIRONMENT GED_TEST_DRAW_OBOL_CAPTURE=1)
endif(TARGET ged_test_lod)
distclean(${CMAKE_CURRENT_BINARY_DIR}/moss_lod_tmp.g)
distclean(${CMAKE_CURRENT_BINARY_DIR}/ged_lod_test_cache)
distclean(${CMAKE_CURRENT_BINARY_DIR}/ged_lod_test_runtime_cache)

brlcad_addexec(ged_test_draw_texture "texture.cpp;util.cpp" "libged;libBObol;libwdb;PNG::PNG;ZLIB::ZLIB;Threads::Threads" TEST)
if(TARGET ged_test_draw_texture)
  add_dependencies(ged_test_draw_texture ged_plugins)
  brlcad_add_test(NAME ged_test_drawing_texture COMMAND ged_test_draw_texture)
  set_property(TEST ged_test_drawing_texture APPEND PROPERTY ENVIRONMENT BRLCAD_ROOT=${CMAKE_BINARY_DIR})
endif()
cmakefiles(texture.cpp)

set(select_test_ctrls select.apng)
brlcad_addexec(ged_test_select_draw "select.cpp;util.cpp" "libged;libBObol;PNG::PNG;ZLIB::ZLIB;Threads::Threads" TEST)
if(TARGET ged_test_select_draw)
  foreach(tdp ${obol_test_deps})
    if (TARGET ${tdp})
      add_dependencies(ged_test_select_draw ${tdp})
    endif ()
  endforeach()
endif(TARGET ged_test_select_draw)
brlcad_add_test(NAME ged_test_drawing_select COMMAND ged_test_select_draw -c "${CMAKE_CURRENT_SOURCE_DIR}")
if(TARGET ged_test_select_draw)
  set_property(TEST ged_test_drawing_select APPEND PROPERTY ENVIRONMENT BRLCAD_ROOT=${CMAKE_BINARY_DIR})
  set_property(TEST ged_test_drawing_select APPEND PROPERTY ENVIRONMENT GED_TEST_DRAW_OBOL_CAPTURE=1)
endif(TARGET ged_test_select_draw)
distclean(${CMAKE_CURRENT_BINARY_DIR}/moss_select_tmp.g)

set(quad_test_ctrls quad_00.apng quad_01.apng quad_02.apng quad_03.apng)
brlcad_addexec(ged_test_quad "quad.cpp;util.cpp" "libged;libBObol;PNG::PNG;ZLIB::ZLIB;Threads::Threads" TEST)
if(TARGET ged_test_quad)
  foreach(tdp ${obol_test_deps})
    if (TARGET ${tdp})
      add_dependencies(ged_test_quad ${tdp})
    endif ()
  endforeach()
endif(TARGET ged_test_quad)
brlcad_add_test(NAME ged_test_drawing_quad COMMAND ged_test_quad -c "${CMAKE_CURRENT_SOURCE_DIR}")
if(TARGET ged_test_quad)
  set_property(TEST ged_test_drawing_quad APPEND PROPERTY ENVIRONMENT GED_TEST_DRAW_OBOL_CAPTURE=1)
endif(TARGET ged_test_quad)
distclean(${CMAKE_CURRENT_BINARY_DIR}/moss_quad_tmp.g)

# Keep the former legacy-DM controls in source distributions for historical
# comparison.  The AET test now checks same-run Obol captures directly.
set(aet_test_ctrls aet_00.apng aet_01.apng aet_02.apng aet_03.apng)
brlcad_addexec(ged_test_aet "aet.cpp;util.cpp" "libged;libBObol;PNG::PNG;ZLIB::ZLIB;Threads::Threads" TEST)
if(TARGET ged_test_aet)
  foreach(tdp ${obol_test_deps})
    if (TARGET ${tdp})
      add_dependencies(ged_test_aet ${tdp})
    endif ()
  endforeach()
endif(TARGET ged_test_aet)
brlcad_add_test(NAME ged_test_drawing_aet COMMAND ged_test_aet -c "${CMAKE_CURRENT_SOURCE_DIR}")
if(TARGET ged_test_aet)
  set_property(TEST ged_test_drawing_aet APPEND PROPERTY ENVIRONMENT BRLCAD_ROOT=${CMAKE_BINARY_DIR})
  set_property(TEST ged_test_drawing_aet APPEND PROPERTY ENVIRONMENT GED_TEST_DRAW_OBOL_CAPTURE=1)
endif(TARGET ged_test_aet)

# The image controls and runtime cache are intentionally local to the test
# binary directory.  CTest's invocation directory is otherwise inherited
# from the caller, which makes a clean build depend on how ctest was run.
foreach(_ged_draw_image_test
    ged_test_drawing_basic
    ged_test_drawing_faceplate
    ged_test_drawing_lod
    ged_test_drawing_select
    ged_test_drawing_quad
    ged_test_drawing_aet)
  set_property(TEST ${_ged_draw_image_test} PROPERTY
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}")
endforeach()

# Typed selection, snap, and measure semantic records
brlcad_addexec(ged_test_selection_semantics "selection_semantics.cpp" "libged;libbu" TEST)
if(TARGET ged_test_selection_semantics)
  foreach(tdp ${test_deps})
    if (TARGET ${tdp})
      add_dependencies(ged_test_selection_semantics ${tdp})
    endif ()
  endforeach()
endif(TARGET ged_test_selection_semantics)
brlcad_add_test(NAME ged_test_selection_semantics
  COMMAND ged_test_selection_semantics "${CMAKE_CURRENT_SOURCE_DIR}")
if(TARGET ged_test_selection_semantics)
  set_property(TEST ged_test_selection_semantics
    APPEND PROPERTY ENVIRONMENT BRLCAD_ROOT=${CMAKE_BINARY_DIR})
endif()
distclean(${CMAKE_CURRENT_BINARY_DIR}/moss_selection_semantics_tmp.g)
distclean(${CMAKE_CURRENT_BINARY_DIR}/ged_selection_semantics_cache)
distclean(${CMAKE_CURRENT_BINARY_DIR}/ged_select_test_controls)
distclean(${CMAKE_CURRENT_BINARY_DIR}/ged_select_test_runtime_cache)

brlcad_addexec(ged_test_snap_semantics "snap_semantics.cpp" "libbv;libbu" TEST)
if(TARGET ged_test_snap_semantics)
  foreach(tdp ${test_deps})
    if (TARGET ${tdp})
      add_dependencies(ged_test_snap_semantics ${tdp})
    endif ()
  endforeach()
endif(TARGET ged_test_snap_semantics)
brlcad_add_test(NAME ged_test_snap_semantics COMMAND ged_test_snap_semantics)
if(TARGET ged_test_snap_semantics)
  set_property(TEST ged_test_snap_semantics
    APPEND PROPERTY ENVIRONMENT BRLCAD_ROOT=${CMAKE_BINARY_DIR})
endif()

# LoD cross-run cache stability (populate cache → close → reopen → same pixels)
brlcad_addexec(ged_test_lod_crossrun "lod_crossrun.cpp;util.cpp" "libged;libBObol" TEST)
if(TARGET ged_test_lod_crossrun)
  foreach(tdp ${test_deps})
    if (TARGET ${tdp})
      add_dependencies(ged_test_lod_crossrun ${tdp})
    endif ()
  endforeach()
endif(TARGET ged_test_lod_crossrun)
brlcad_add_test(NAME ged_test_lod_crossrun
  COMMAND ged_test_lod_crossrun -c "${CMAKE_CURRENT_SOURCE_DIR}")
if(TARGET ged_test_lod_crossrun)
  set_property(TEST ged_test_lod_crossrun
    APPEND PROPERTY ENVIRONMENT BRLCAD_ROOT=${CMAKE_BINARY_DIR})
endif()
distclean(${CMAKE_CURRENT_BINARY_DIR}/moss_lod_cr_tmp.g)
distclean(${CMAKE_CURRENT_BINARY_DIR}/lod_crossrun_cache)

# MGED view-state regression tests not covered by image baselines.
brlcad_addexec(ged_test_mged_view_state "mged_view_state.cpp;util.cpp" "libged;libBObol;libicv" TEST)
if(TARGET ged_test_mged_view_state)
  foreach(tdp ${test_deps})
    if (TARGET ${tdp})
      add_dependencies(ged_test_mged_view_state ${tdp})
    endif ()
  endforeach()
endif(TARGET ged_test_mged_view_state)
brlcad_add_test(NAME ged_test_mged_view_state COMMAND ged_test_mged_view_state -c "${CMAKE_CURRENT_SOURCE_DIR}")
if(TARGET ged_test_mged_view_state)
  set_property(TEST ged_test_mged_view_state APPEND PROPERTY ENVIRONMENT BRLCAD_ROOT=${CMAKE_BINARY_DIR})
endif()
distclean(${CMAKE_CURRENT_BINARY_DIR}/mged_view_state_t1.g)
distclean(${CMAKE_CURRENT_BINARY_DIR}/mged_view_state_t2.g)
distclean(${CMAKE_CURRENT_BINARY_DIR}/mged_view_state_t3.g)

# rtwizard view pipeline regression tests.
brlcad_addexec(ged_test_rtwizard_view "rtwizard_view.cpp;util.cpp" "libged;libBObol;libicv" TEST)
if(TARGET ged_test_rtwizard_view)
  foreach(tdp ${test_deps})
    if (TARGET ${tdp})
      add_dependencies(ged_test_rtwizard_view ${tdp})
    endif ()
  endforeach()
endif(TARGET ged_test_rtwizard_view)
brlcad_add_test(NAME ged_test_rtwizard_view COMMAND ged_test_rtwizard_view -c "${CMAKE_CURRENT_SOURCE_DIR}")
if(TARGET ged_test_rtwizard_view)
  set_property(TEST ged_test_rtwizard_view APPEND PROPERTY ENVIRONMENT BRLCAD_ROOT=${CMAKE_BINARY_DIR})
endif()
distclean(${CMAKE_CURRENT_BINARY_DIR}/rtw_view_t1.g)
distclean(${CMAKE_CURRENT_BINARY_DIR}/rtw_view_t2.g)
distclean(${CMAKE_CURRENT_BINARY_DIR}/rtw_view_t3.g)
distclean(${CMAKE_CURRENT_BINARY_DIR}/rtw_view_t4.g)
distclean(${CMAKE_CURRENT_BINARY_DIR}/rtw_view_t5.g)

# GED draw transaction to Obol controller bridge regression.  The static
# archive exposes the private in-tree seams to this executable without loading
# a second shared copy of the same process-global owner records.
# Keep this unusually large white-box executable in sanitizer/debug builds:
# optimized GCC builds would otherwise perform a second whole-GED LTO link
# whose peak working set can exceed practical CI and developer-machine limits.
# Smaller black-box GED contract tests remain enabled in optimized builds.
if(NOT MSVC AND NOT BRLCAD_OPTIMIZED)
  brlcad_addexec(ged_test_obol_draw_sync "obol_sync.cpp"
    "libged-static;libBObol-static;libwdb-static" TEST)
  foreach(tdp ${test_deps})
    if(TARGET ${tdp})
      add_dependencies(ged_test_obol_draw_sync ${tdp})
    endif()
  endforeach()
  brlcad_add_test(NAME ged_test_obol_draw_sync COMMAND ged_test_obol_draw_sync)
  brlcad_add_test(NAME ged_test_obol_production_flow_lifecycle
    COMMAND ged_test_obol_draw_sync production-flow-lifecycle)
  brlcad_add_test(NAME ged_test_obol_deferred_result_acceptance
    COMMAND ged_test_obol_draw_sync deferred-result-acceptance)
  brlcad_add_test(NAME ged_test_obol_deferred_source_replacement
    COMMAND ged_test_obol_draw_sync deferred-source-replacement)
  set_tests_properties(
    ged_test_obol_draw_sync
    ged_test_obol_production_flow_lifecycle
    ged_test_obol_deferred_result_acceptance
    ged_test_obol_deferred_source_replacement
    PROPERTIES
      ENVIRONMENT BRLCAD_ROOT=${CMAKE_BINARY_DIR}
      LABELS "bobol_flow;bobol_headless"
      RESOURCE_LOCK ged_obol_draw_sync_fixture)
  set_tests_properties(ged_test_obol_draw_sync PROPERTIES TIMEOUT 60)
  set_tests_properties(
    ged_test_obol_production_flow_lifecycle
    ged_test_obol_deferred_result_acceptance
    ged_test_obol_deferred_source_replacement
    PROPERTIES TIMEOUT 30)
endif()
distclean(${CMAKE_CURRENT_BINARY_DIR}/ged_obol_draw_sync_tmp.g)

if(CMAKE_NM AND UNIX AND NOT APPLE)
  brlcad_add_test(NAME ged_bobol_private_symbol_contract
    COMMAND "${CMAKE_COMMAND}"
      "-DNM=${CMAKE_NM}"
      "-DLIBRARY=$<TARGET_FILE:libged>"
      -P "${CMAKE_CURRENT_SOURCE_DIR}/../../check_bobol_private_symbols.cmake")
  set_tests_properties(ged_bobol_private_symbol_contract PROPERTIES
    LABELS "bobol_api;bobol_contract;bobol_headless")

  brlcad_add_test(NAME ged_draw_plugin_symbol_contract
    COMMAND "${CMAKE_COMMAND}"
      "-DNM=${CMAKE_NM}"
      "-DLIBRARY=$<TARGET_FILE:libged>"
      "-DMANIFEST=${CMAKE_CURRENT_SOURCE_DIR}/../../ged_draw_plugin_api.symbols"
      -P "${CMAKE_CURRENT_SOURCE_DIR}/../../check_draw_plugin_symbols.cmake")
  set_tests_properties(ged_draw_plugin_symbol_contract PROPERTIES
    LABELS "drawing_baseline;ged_api")
endif()

# Independent-view state is structural scope, not a mode bit.
brlcad_addexec(ged_test_view_independent "view_independent.cpp" "libged;libbu" TEST)
if(TARGET ged_test_view_independent)
  foreach(tdp ${test_deps})
    if (TARGET ${tdp})
      add_dependencies(ged_test_view_independent ${tdp})
    endif ()
  endforeach()
endif(TARGET ged_test_view_independent)
brlcad_add_test(NAME ged_test_view_independent
  COMMAND ged_test_view_independent "${CMAKE_CURRENT_SOURCE_DIR}")
if(TARGET ged_test_view_independent)
  set_property(TEST ged_test_view_independent APPEND PROPERTY ENVIRONMENT BRLCAD_ROOT=${CMAKE_BINARY_DIR})
endif()

# Phase V7: consolidated view command grammar and aliases
brlcad_addexec(ged_test_view_command "view_command.cpp" "libged;libbu" TEST)
if(TARGET ged_test_view_command)
  foreach(tdp ${test_deps})
    if (TARGET ${tdp})
      add_dependencies(ged_test_view_command ${tdp})
    endif ()
  endforeach()
endif(TARGET ged_test_view_command)
brlcad_add_test(NAME ged_test_view_command
  COMMAND ged_test_view_command "${CMAKE_CURRENT_SOURCE_DIR}")
if(TARGET ged_test_view_command)
  set_property(TEST ged_test_view_command APPEND PROPERTY ENVIRONMENT BRLCAD_ROOT=${CMAKE_BINARY_DIR})
endif()

foreach(_bobol_contract_test
    ged_test_obol_draw_sync
    ged_test_scene_node_handles
    ged_test_view_command)
  if(TEST ${_bobol_contract_test})
    set_property(TEST ${_bobol_contract_test} APPEND PROPERTY
      LABELS "bobol_headless;bobol_contract")
  endif()
endforeach()

foreach(_bobol_sanitizer_test
    ged_test_obol_draw_sync
    ged_test_scene_node_handles)
  if(TEST ${_bobol_sanitizer_test})
    set_property(TEST ${_bobol_sanitizer_test} APPEND PROPERTY
      LABELS bobol_sanitizer)
  endif()
endforeach()

# Lighting/zbuffer/zclip regression test (mged_shaded_mode_helper path)
brlcad_addexec(ged_test_mged_shaded_mode "mged_shaded_mode.cpp;util.cpp" "libged;libBObol;libicv" TEST)
if(TARGET ged_test_mged_shaded_mode)
  foreach(tdp ${test_deps})
    if (TARGET ${tdp})
      add_dependencies(ged_test_mged_shaded_mode ${tdp})
    endif ()
  endforeach()
endif(TARGET ged_test_mged_shaded_mode)
brlcad_add_test(NAME ged_test_mged_shaded_mode
  COMMAND ged_test_mged_shaded_mode "${CMAKE_CURRENT_SOURCE_DIR}")
if(TARGET ged_test_mged_shaded_mode)
  set_property(TEST ged_test_mged_shaded_mode
    APPEND PROPERTY ENVIRONMENT BRLCAD_ROOT=${CMAKE_BINARY_DIR})
endif()
distclean(${CMAKE_CURRENT_BINARY_DIR}/smb_t1.g)
distclean(${CMAKE_CURRENT_BINARY_DIR}/smb_t2.g)
distclean(${CMAKE_CURRENT_BINARY_DIR}/smb_t3.g)
distclean(${CMAKE_CURRENT_BINARY_DIR}/smb_t4.g)

brlcad_addexec(ged_test_obol_stress "obol_stress.cpp;util.cpp"
  "libged;libBObol;libwdb;librt;libbu;Threads::Threads" TEST)
if(TARGET ged_test_obol_stress)
  add_dependencies(ged_test_obol_stress ged_plugins)
  foreach(tdp ${obol_test_deps})
    if(TARGET ${tdp})
      add_dependencies(ged_test_obol_stress ${tdp})
    endif()
  endforeach()
endif()
if(TARGET ged_test_obol_stress)
  set(stress_cases
    delayed_replacement
    incremental_redraw
    concurrent_db_mutations
    mode_and_transparency_churn
    quad_view_churn
    cancellation_storms
    camera_zoom_and_selection_stress
    cross_session_cache_invalidation
    mixed_brep_csg_wboit_stress
    long_session_memory_stability
    bot_lod_and_budget_stress
  )
  brlcad_add_test(NAME ged_test_obol_stress COMMAND ged_test_obol_stress)
  set(stress_tests ged_test_obol_stress)
  foreach(scenario IN LISTS stress_cases)
    set(test_name ged_test_obol_stress_${scenario})
    brlcad_add_test(NAME ${test_name} COMMAND ged_test_obol_stress ${scenario})
    list(APPEND stress_tests ${test_name})
  endforeach()
  set_tests_properties(${stress_tests} PROPERTIES
    ENVIRONMENT "BRLCAD_ROOT=${CMAKE_BINARY_DIR}"
    LABELS "drawing_baseline;bobol_headless;bobol_stress"
    TIMEOUT 180)
endif()

foreach(_ged_drawing_stage0_test
    ged_test_drawing_basic
    ged_test_drawing_faceplate
    ged_test_drawing_lod
    ged_test_drawing_select
    ged_test_drawing_quad
    ged_test_drawing_aet
    ged_test_selection_semantics
    ged_test_snap_semantics
    ged_test_lod_crossrun
    ged_test_mged_view_state
    ged_test_rtwizard_view
    ged_test_view_independent
    ged_test_view_command
    ged_test_mged_shaded_mode)
  if(TEST ${_ged_drawing_stage0_test})
    set_property(TEST ${_ged_drawing_stage0_test} APPEND PROPERTY LABELS drawing_baseline)
  endif()
endforeach()

cmakefiles(
  README
  empty.png
  moss.g
  moss.png
  rook.g
  selection_semantics.cpp
  snap_semantics.cpp
  view_independent.cpp
  view_command.cpp
  lod_crossrun.cpp
  mged_view_state.cpp
  mged_shaded_mode.cpp
  obol_stress.cpp
  rtwizard_view.cpp
  util.cpp
  scripts/verify_main_parity.sh
  ${basic_view_test_ctrls}
  ${annotate_test_ctrls}
  ${faceplate_test_ctrls}
  ${lod_test_ctrls}
  ${select_test_ctrls}
  ${quad_test_ctrls}
  ${aet_test_ctrls}
)

cmakefiles(CMakeLists.txt)

# Local Variables:
# tab-width: 8
# mode: cmake
# indent-tabs-mode: t
# End:
# ex: shiftwidth=2 tabstop=8
