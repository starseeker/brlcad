set(
  ged_headers
  commands.h
  database.h
  db_index.h
  debug.h
  defines.h
  edit.h
  event.h
  objects.h
  scene.h
  scene_types.h
  selection.h
  version.h
  view.h
)
brlcad_manage_files(ged_headers ${INCLUDE_DIR}/brlcad/ged REQUIRED libged)

brlcad_manage_files("obol.h" ${INCLUDE_DIR}/brlcad/ged REQUIRED libgedobol)

cmakefiles(CMakeLists.txt)

# Local Variables:
# tab-width: 8
# mode: cmake
# indent-tabs-mode: t
# End:
# ex: shiftwidth=2 tabstop=8
