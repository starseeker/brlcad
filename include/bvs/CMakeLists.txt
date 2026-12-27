set(
  bvs_headers
  context.h
  defines.h
  display.h
  faceplate.h
  lod.h
  navigation.h
  view.h
)

brlcad_manage_files(bvs_headers ${INCLUDE_DIR}/brlcad/bvs REQUIRED libbvs)

cmakefiles(
  CMakeLists.txt
  ${bvs_headers}
)

# Local Variables:
# tab-width: 8
# mode: cmake
# indent-tabs-mode: t
# End:
# ex: shiftwidth=2 tabstop=8
