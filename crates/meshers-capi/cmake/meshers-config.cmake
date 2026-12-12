# Imported targets of the Meshers C library, for an installation made by
# tools/install_capi.py.
#
#   find_package(meshers CONFIG REQUIRED)
#   target_link_libraries(application PRIVATE meshers::meshers)
#
# Targets
#   meshers::static   the static library with the system libraries it needs
#   meshers::shared   the shared library; defines MESHERS_SHARED for the header.
#                     On macOS its install name is @rpath/libmeshers.dylib: give
#                     the application a run path to the lib directory of the
#                     prefix (BUILD_RPATH or INSTALL_RPATH)
#   meshers::meshers  the static library, or the shared one when MESHERS_SHARED
#                     is ON before find_package or no static library is installed
#
# Variables
#   MESHERS_INCLUDE_DIR  directory of meshers.h
#   MESHERS_VERSION      version of the installed library

if(TARGET meshers::meshers)
  return()
endif()

get_filename_component(_meshers_prefix "${CMAKE_CURRENT_LIST_DIR}/../../.." ABSOLUTE)

# Written by the install script: the version, the library files relative to the
# prefix (empty when a library is not installed) and the system libraries of the
# static library.
include("${CMAKE_CURRENT_LIST_DIR}/meshers-install.cmake")

set(MESHERS_VERSION "${_meshers_version}")
set(MESHERS_INCLUDE_DIR "${_meshers_prefix}/include")
if(NOT EXISTS "${MESHERS_INCLUDE_DIR}/meshers.h")
  set(meshers_FOUND FALSE)
  set(meshers_NOT_FOUND_MESSAGE "meshers.h is missing from ${MESHERS_INCLUDE_DIR}")
  return()
endif()

if(_meshers_static AND EXISTS "${_meshers_prefix}/${_meshers_static}")
  add_library(meshers::static STATIC IMPORTED)
  set_target_properties(meshers::static PROPERTIES
    IMPORTED_LOCATION "${_meshers_prefix}/${_meshers_static}"
    IMPORTED_LINK_INTERFACE_LANGUAGES "C"
    INTERFACE_INCLUDE_DIRECTORIES "${MESHERS_INCLUDE_DIR}"
    INTERFACE_LINK_LIBRARIES "${_meshers_native_libraries}")
endif()

if(_meshers_shared AND EXISTS "${_meshers_prefix}/${_meshers_shared}")
  add_library(meshers::shared SHARED IMPORTED)
  set_target_properties(meshers::shared PROPERTIES
    IMPORTED_LOCATION "${_meshers_prefix}/${_meshers_shared}"
    INTERFACE_INCLUDE_DIRECTORIES "${MESHERS_INCLUDE_DIR}"
    INTERFACE_COMPILE_DEFINITIONS "MESHERS_SHARED")
  if(_meshers_import)
    set_target_properties(meshers::shared PROPERTIES
      IMPORTED_IMPLIB "${_meshers_prefix}/${_meshers_import}")
  elseif(APPLE)
    # The install script links the library with this install name. The
    # application finds it through a run path to the lib directory of the prefix.
    set_target_properties(meshers::shared PROPERTIES
      IMPORTED_SONAME "@rpath/libmeshers.dylib")
  else()
    # The library has no soname: link it by name so that the application records
    # the file name and not the path it had at link time.
    set_target_properties(meshers::shared PROPERTIES IMPORTED_NO_SONAME TRUE)
  endif()
endif()

if(MESHERS_SHARED AND TARGET meshers::shared)
  set(_meshers_default meshers::shared)
elseif(MESHERS_SHARED)
  set(_meshers_default "")
elseif(TARGET meshers::static)
  set(_meshers_default meshers::static)
elseif(TARGET meshers::shared)
  set(_meshers_default meshers::shared)
else()
  set(_meshers_default "")
endif()

if(NOT _meshers_default)
  set(meshers_FOUND FALSE)
  if(MESHERS_SHARED)
    set(meshers_NOT_FOUND_MESSAGE
      "MESHERS_SHARED is ON and no shared library is installed in ${_meshers_prefix}")
  else()
    set(meshers_NOT_FOUND_MESSAGE "no Meshers library is installed in ${_meshers_prefix}")
  endif()
else()
  add_library(meshers::meshers INTERFACE IMPORTED)
  set_target_properties(meshers::meshers PROPERTIES
    INTERFACE_LINK_LIBRARIES "${_meshers_default}")
endif()

unset(_meshers_default)
unset(_meshers_prefix)
unset(_meshers_version)
unset(_meshers_static)
unset(_meshers_shared)
unset(_meshers_import)
unset(_meshers_native_libraries)
