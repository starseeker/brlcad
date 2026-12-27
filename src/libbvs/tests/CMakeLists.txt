set(BVS_TEST_LIBS "libbvs;libbg;libbn;libbu;${M_LIBRARY}")

brlcad_addexec(bvs_test view.c "${BVS_TEST_LIBS}" TEST)
brlcad_add_test(NAME bvs_basic COMMAND bvs_test)

if(TARGET libbv)
  brlcad_addexec(bvs_coexist "coexist.c;coexist.cpp" "libbv;${BVS_TEST_LIBS}" TEST)
  brlcad_add_test(NAME bvs_coexistence COMMAND bvs_coexist)
endif()

cmakefiles(
  coexist.c
  coexist.cpp
  CMakeLists.txt
  view.c
)

# Local Variables:
# tab-width: 8
# mode: cmake
# indent-tabs-mode: t
# End:
# ex: shiftwidth=2 tabstop=8
