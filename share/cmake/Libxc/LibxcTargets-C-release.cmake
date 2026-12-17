#----------------------------------------------------------------
# Generated CMake target import file for configuration "Release".
#----------------------------------------------------------------

# Commands may need to know the format version.
set(CMAKE_IMPORT_FILE_VERSION 1)

# Import target "Libxc::xc" for configuration "Release"
set_property(TARGET Libxc::xc APPEND PROPERTY IMPORTED_CONFIGURATIONS RELEASE)
set_target_properties(Libxc::xc PROPERTIES
  IMPORTED_LOCATION_RELEASE "${_IMPORT_PREFIX}/lib/libxc.so.9"
  IMPORTED_SONAME_RELEASE "libxc.so.9"
  )

list(APPEND _IMPORT_CHECK_TARGETS Libxc::xc )
list(APPEND _IMPORT_CHECK_FILES_FOR_Libxc::xc "${_IMPORT_PREFIX}/lib/libxc.so.9" )

# Commands beyond this point should not need to know the version.
set(CMAKE_IMPORT_FILE_VERSION)
