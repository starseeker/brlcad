set(PLUGIN_LIBS libged libBObol libimgstream libicv libbu)

set(DM_SRCS
  dm.cpp
  ert.cpp
  fb2pix.cpp
  fbclear.cpp
  overlay.cpp
  pix2fb.cpp
  png2fb.cpp
  rtwizard.c
  screengrab.cpp
)

ged_plugin_library(ged-dm
  PLUGIN_ONLY
  ${DM_SRCS}
  LIBS ${PLUGIN_LIBS}
)

cmakefiles(
  CMakeLists.txt
)

# Local Variables:
# tab-width: 8
# mode: cmake
# indent-tabs-mode: t
# End:
# ex: shiftwidth=2 tabstop=8
