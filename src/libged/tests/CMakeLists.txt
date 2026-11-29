brlcad_addexec(ged_test_scene_owner test_scene_owner.cpp "libged;Threads::Threads" TEST)
if(TARGET ged_test_scene_owner)
  add_dependencies(ged_test_scene_owner ged_plugins)
endif()
brlcad_add_test(NAME ged_test_scene_owner COMMAND ged_test_scene_owner)
if(TARGET ged_test_scene_owner)
  set_tests_properties(ged_test_scene_owner PROPERTIES TIMEOUT 60)
  set_property(TEST ged_test_scene_owner APPEND PROPERTY ENVIRONMENT
    BRLCAD_ROOT=${CMAKE_BINARY_DIR})
endif()

brlcad_addexec(ged_test_exec_owner test_exec_owner.cpp libged TEST)
if(TARGET ged_test_exec_owner)
  add_dependencies(ged_test_exec_owner ged_plugins)
endif()
brlcad_add_test(NAME ged_test_exec_owner COMMAND ged_test_exec_owner)
if(TARGET ged_test_exec_owner)
  set_property(TEST ged_test_exec_owner APPEND PROPERTY ENVIRONMENT
    BRLCAD_ROOT=${CMAKE_BINARY_DIR})
endif()

brlcad_addexec(ged_test_db_change test_db_change.cpp libged TEST)
brlcad_add_test(NAME ged_test_db_change COMMAND ged_test_db_change)

brlcad_addexec(ged_test_terminal_columns terminal_columns.cpp libged TEST)
if(TARGET ged_test_terminal_columns)
  add_dependencies(ged_test_terminal_columns ged_plugins)
endif()
brlcad_add_test(NAME ged_terminal_columns COMMAND ged_test_terminal_columns)

brlcad_addexec(ged_test_event test_event.cpp libged TEST)
brlcad_add_test(NAME ged_test_event COMMAND ged_test_event)
if(TARGET ged_test_event)
  add_dependencies(ged_test_event ged_plugins)
  file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/ged_event_cache")
  distclean("${CMAKE_CURRENT_BINARY_DIR}/ged_event_cache")
  set_property(TEST ged_test_event APPEND PROPERTY ENVIRONMENT
    BRLCAD_ROOT=${CMAKE_BINARY_DIR}
    BU_DIR_CACHE=${CMAKE_CURRENT_BINARY_DIR}/ged_event_cache
  )
endif()

brlcad_addexec(ged_test_tops test_tops.c libged TEST)
if(TARGET ged_test_tops)
  add_dependencies(ged_test_tops ged_plugins)
endif(TARGET ged_test_tops)
brlcad_add_test(NAME ged_test_tops_moss COMMAND ged_test_tops "${CMAKE_CURRENT_SOURCE_DIR}/ged_tests.g")

brlcad_addexec(ged_test_rm ged_test_rm.c "libged;libwdb;librt;libbu" TEST)
if(TARGET ged_test_rm)
  add_dependencies(ged_test_rm ged_plugins)
endif(TARGET ged_test_rm)
brlcad_add_test(NAME ged_test_rm COMMAND ged_test_rm)
if(TARGET ged_test_rm)
  set_property(TEST ged_test_rm APPEND PROPERTY ENVIRONMENT BRLCAD_ROOT=${CMAKE_BINARY_DIR})
endif(TARGET ged_test_rm)
distclean(${CMAKE_CURRENT_BINARY_DIR}/ged_test_rm.g)

brlcad_addexec(ged_test_repair test_repair.c "libged;libwdb;librt;libbu" TEST)
if(TARGET ged_test_repair)
  add_dependencies(ged_test_repair ged_plugins)
endif(TARGET ged_test_repair)
brlcad_add_test(NAME ged_test_repair COMMAND ged_test_repair)
if(TARGET ged_test_repair)
  set_property(TEST ged_test_repair APPEND PROPERTY ENVIRONMENT BRLCAD_ROOT=${CMAKE_BINARY_DIR})
endif(TARGET ged_test_repair)

brlcad_addexec(ged_test_bo test_bo.c "libged;libwdb;librt;libbu" TEST)
if(TARGET ged_test_bo)
  add_dependencies(ged_test_bo ged_plugins)
endif(TARGET ged_test_bo)
brlcad_add_test(NAME ged_test_bo COMMAND ged_test_bo)
if(TARGET ged_test_bo)
  set_property(TEST ged_test_bo APPEND PROPERTY ENVIRONMENT BRLCAD_ROOT=${CMAKE_BINARY_DIR})
endif(TARGET ged_test_bo)

brlcad_addexec(ged_test_bb_tight test_bb_tight.c "libged;libwdb;librt;libbu" TEST)
if(TARGET ged_test_bb_tight)
  add_dependencies(ged_test_bb_tight ged_plugins)
endif(TARGET ged_test_bb_tight)
brlcad_add_test(NAME ged_test_bb_tight COMMAND ged_test_bb_tight)
if(TARGET ged_test_bb_tight)
  set_property(TEST ged_test_bb_tight APPEND PROPERTY ENVIRONMENT BRLCAD_ROOT=${CMAKE_BINARY_DIR})
endif(TARGET ged_test_bb_tight)

brlcad_addexec(ged_test_tire ged_test_tire.cpp "libged;libwdb;librt;libbu" TEST)
if(TARGET ged_test_tire)
  add_dependencies(ged_test_tire ged_plugins)
endif(TARGET ged_test_tire)
brlcad_add_test(NAME ged_test_tire COMMAND ged_test_tire)
if(TARGET ged_test_tire)
  set_property(TEST ged_test_tire APPEND PROPERTY ENVIRONMENT BRLCAD_ROOT=${CMAKE_BINARY_DIR})
endif(TARGET ged_test_tire)

brlcad_addexec(ged_test_list test_list.c libged TEST)
if(TARGET ged_test_list)
  add_dependencies(ged_test_list ged_plugins)
endif(TARGET ged_test_list)
brlcad_add_test(NAME ged_test_list COMMAND ged_test_list 2)

brlcad_addexec(ged_test_db test_db.c libged TEST)
if(TARGET ged_test_db)
  add_dependencies(ged_test_db ged_plugins)
endif(TARGET ged_test_db)

brlcad_addexec(ged_test_db_index test_db_index.cpp "libged;libwdb;librt;libbu" TEST)
if(TARGET ged_test_db_index)
  add_dependencies(ged_test_db_index ged_plugins)
endif(TARGET ged_test_db_index)
brlcad_add_test(NAME ged_test_db_index COMMAND ged_test_db_index)
if(TARGET ged_test_db_index)
  set_property(TEST ged_test_db_index APPEND PROPERTY ENVIRONMENT BRLCAD_ROOT=${CMAKE_BINARY_DIR})
endif(TARGET ged_test_db_index)
brlcad_add_test(NAME ged_test_db COMMAND ged_test_db "${CMAKE_CURRENT_SOURCE_DIR}/ged_tests.g")
if(TARGET ged_test_db)
  set_property(TEST ged_test_db APPEND PROPERTY ENVIRONMENT BRLCAD_ROOT=${CMAKE_BINARY_DIR})
endif(TARGET ged_test_db)

brlcad_addexec(ged_test_view_dir test_view_dir.c libged TEST)
brlcad_add_test(NAME ged_test_view_dir COMMAND ged_test_view_dir)
if(TARGET ged_test_view_dir)
  set_property(TEST ged_test_view_dir APPEND PROPERTY ENVIRONMENT BRLCAD_ROOT=${CMAKE_BINARY_DIR})
endif(TARGET ged_test_view_dir)

brlcad_addexec(ged_test_option_prefix test_option_prefix.c "libged;libwdb;librt;libbu" TEST)
if(TARGET ged_test_option_prefix)
  add_dependencies(ged_test_option_prefix ged_plugins)
endif()
brlcad_add_test(NAME ged_test_option_prefix COMMAND ged_test_option_prefix)
if(TARGET ged_test_option_prefix)
  set_property(TEST ged_test_option_prefix APPEND PROPERTY ENVIRONMENT BRLCAD_ROOT=${CMAKE_BINARY_DIR})
endif()

brlcad_addexec(ged_test_gqa test_gqa.c libged TEST)
if(TARGET ged_test_gqa)
  add_dependencies(ged_test_gqa ged_plugins)
endif(TARGET ged_test_gqa)
brlcad_add_test(NAME ged_test_gqa COMMAND ged_test_gqa "${CMAKE_CURRENT_SOURCE_DIR}/ged_tests.g")
if(TARGET ged_test_gqa)
  set_property(TEST ged_test_gqa APPEND PROPERTY ENVIRONMENT BRLCAD_ROOT=${CMAKE_BINARY_DIR})
endif(TARGET ged_test_gqa)
distclean(${CMAKE_CURRENT_BINARY_DIR}/gqa_ovlps.plot3)

brlcad_addexec(ged_test_plugins plugins.cpp libged TEST)
if(TARGET ged_test_plugins)
  add_dependencies(ged_test_plugins ged_plugins)
endif(TARGET ged_test_plugins)

# A real dynamic-only command verifies the installed Obol plugin extension,
# custom-node publication, input ownership, and teardown contract together.
brlcad_addexec(ged_test_navigation_gizmo_plugin
  test_navigation_gizmo_plugin.cpp "libged;libBObol;libbv;libbu" TEST ALL_CXX)
if(TARGET ged_test_navigation_gizmo_plugin)
  add_dependencies(ged_test_navigation_gizmo_plugin ged_plugins ged-navgizmo)
endif()
brlcad_add_test(NAME ged_test_navigation_gizmo_plugin
  COMMAND ged_test_navigation_gizmo_plugin
    "${CMAKE_CURRENT_SOURCE_DIR}/draw")
if(TARGET ged_test_navigation_gizmo_plugin)
  set_property(TEST ged_test_navigation_gizmo_plugin APPEND PROPERTY
    ENVIRONMENT BRLCAD_ROOT=${CMAKE_BINARY_DIR})
endif()

brlcad_addexec(ged_test_cmd_schemas test_cmd_schemas.cpp libged TEST)
if(TARGET ged_test_cmd_schemas)
  add_dependencies(ged_test_cmd_schemas ged_plugins)
endif(TARGET ged_test_cmd_schemas)
brlcad_add_test(NAME ged_test_cmd_schemas COMMAND ged_test_cmd_schemas "${CMAKE_CURRENT_SOURCE_DIR}/ged_tests.g")
if(TARGET ged_test_cmd_schemas)
  set_property(TEST ged_test_cmd_schemas APPEND PROPERTY ENVIRONMENT BRLCAD_ROOT=${CMAKE_BINARY_DIR})
endif(TARGET ged_test_cmd_schemas)

brlcad_addexec(ged_test_material test_material.c libged TEST)
if(TARGET ged_test_material)
  add_dependencies(ged_test_material ged_plugins)
endif(TARGET ged_test_material)
brlcad_add_test(NAME ged_test_material COMMAND ged_test_material "${CMAKE_CURRENT_BINARY_DIR}/ged_test_material.g")
if(TARGET ged_test_material)
  set_property(TEST ged_test_material APPEND PROPERTY ENVIRONMENT BRLCAD_ROOT=${CMAKE_BINARY_DIR})
endif(TARGET ged_test_material)
distclean(${CMAKE_CURRENT_BINARY_DIR}/ged_test_material.g)

brlcad_addexec(ged_test_select test_select.cpp libged TEST)
if(TARGET ged_test_select)
  add_dependencies(ged_test_select ged_plugins)
endif(TARGET ged_test_select)

# Public GED state-service coverage plus one white-box recording-backend
# contract.  The backend installer is the sole audited private adapter hook;
# reducer apply/snapshot/selection helpers remain hidden from the shared ABI.
brlcad_addexec(ged_test_state_services test_state_services.cpp
  "libged;libBObol" TEST)
if(TARGET ged_test_state_services)
  add_dependencies(ged_test_state_services ged_plugins)
endif(TARGET ged_test_state_services)
brlcad_add_test(NAME ged_test_state_services COMMAND ged_test_state_services "${CMAKE_CURRENT_SOURCE_DIR}/draw")
if(TARGET ged_test_state_services)
  set_property(TEST ged_test_state_services APPEND PROPERTY ENVIRONMENT BRLCAD_ROOT=${CMAKE_BINARY_DIR})
endif(TARGET ged_test_state_services)
brlcad_add_test(NAME slow-ged_test_state_services_100k COMMAND ged_test_state_services "${CMAKE_CURRENT_SOURCE_DIR}/draw" 100000)
if(TEST slow-ged_test_state_services_100k)
  set_property(TEST slow-ged_test_state_services_100k PROPERTY SKIP_RETURN_CODE 123)
  set_property(TEST slow-ged_test_state_services_100k APPEND PROPERTY ENVIRONMENT BRLCAD_ROOT=${CMAKE_BINARY_DIR})
endif(TEST slow-ged_test_state_services_100k)
distclean(${CMAKE_CURRENT_BINARY_DIR}/ged_state_services_tmp.g)
distclean(${CMAKE_CURRENT_BINARY_DIR}/ged_state_services_100000_tmp.g)
distclean(${CMAKE_CURRENT_BINARY_DIR}/ged_state_services_test_cache)
distclean(${CMAKE_CURRENT_BINARY_DIR}/ged_state_services_test_cache_100000)

brlcad_addexec(ged_test_search test_search.c libged TEST)
if(TARGET ged_test_search)
  add_dependencies(ged_test_search ged_plugins)
endif(TARGET ged_test_search)
brlcad_add_test(NAME ged_test_search COMMAND ged_test_search "${CMAKE_CURRENT_SOURCE_DIR}/search_tests.g")

# db_search testing
# TODO - tests the C api, but uses libged - either need to limit our dependencies
# to librt, or rename test.
brlcad_addexec(rt_search_test search_tests.cpp "librt;libbu;libged" TEST)
brlcad_add_test(NAME rt_search_tests COMMAND rt_search_test "${CMAKE_CURRENT_SOURCE_DIR}/rt_search_tests.g")

brlcad_addexec(ged_check_prim_cmds check_prim_cmds.cpp libged TEST)
if(TARGET ged_check_prim_cmds)
  add_dependencies(ged_check_prim_cmds ged_plugins)
endif(TARGET ged_check_prim_cmds)
brlcad_add_test(NAME ged_test_prim_cmds_exist COMMAND ged_check_prim_cmds)

brlcad_addexec(ged_test_mann_docs check_mann_docs.cpp "" TEST)
brlcad_add_test(NAME ged_test_mann_docs COMMAND ged_test_mann_docs "${CMAKE_SOURCE_DIR}")

add_subdirectory(bot)
add_subdirectory(create)
add_subdirectory(draw)
add_subdirectory(edit)

if(TEST ged_test_state_services)
  set_property(TEST ged_test_state_services APPEND PROPERTY LABELS drawing_baseline)
endif()

# Note: it is particularly important that the lint tests in particular are kept
# in a separate file, since its bad input examples stand an excellent chance of
# breaking commands.
cmakefiles(
  lint_tests.g
  rt_search_tests.g
  search_tests.g
  obb_tests.g
  ged_tests.g
  test_cmd_schemas.cpp
  test_navigation_gizmo_plugin.cpp
  pnts_in_out.g
  test_bo.c
  test_db_index.cpp
  test_scene_owner.cpp
)

cmakefiles(CMakeLists.txt)

# Local Variables:
# tab-width: 8
# mode: cmake
# indent-tabs-mode: t
# End:
# ex: shiftwidth=2 tabstop=8
