# Build the examples against an installed Meshers C library:
#
#   cmake -S crates/meshers-capi/examples -B build/capi-examples \
#         -DCMAKE_PREFIX_PATH=<install prefix> -DCMAKE_BUILD_TYPE=Release
#   cmake --build build/capi-examples --config Release
#   ctest --test-dir build/capi-examples -C Release --output-on-failure
#
# Add -DMESHERS_SHARED=ON to link the shared library instead of the static one.
cmake_minimum_required(VERSION 3.20)
project(meshers_examples LANGUAGES C CXX)

option(MESHERS_SHARED "Link the Meshers shared library" OFF)
find_package(meshers CONFIG REQUIRED)

add_executable(sphere sphere.c)
set_target_properties(sphere PROPERTIES C_STANDARD 99 C_STANDARD_REQUIRED ON)
target_link_libraries(sphere PRIVATE meshers::meshers)
if(UNIX)
  target_link_libraries(sphere PRIVATE m)
endif()

add_executable(patches patches.c)
set_target_properties(patches PROPERTIES C_STANDARD 99 C_STANDARD_REQUIRED ON)
target_link_libraries(patches PRIVATE meshers::meshers)
if(UNIX)
  target_link_libraries(patches PRIVATE m)
endif()

add_executable(sphere_pack sphere_pack.cpp)
target_compile_features(sphere_pack PRIVATE cxx_std_17)
target_link_libraries(sphere_pack PRIVATE meshers::meshers)

if(MESHERS_SHARED AND NOT WIN32)
  # The examples find the installed library through a run path to the lib
  # directory of the prefix (on macOS its install name is @rpath/libmeshers.dylib).
  get_target_property(_meshers_location meshers::shared IMPORTED_LOCATION)
  get_filename_component(_meshers_library_dir "${_meshers_location}" DIRECTORY)
endif()

enable_testing()
foreach(example sphere patches sphere_pack)
  if(WIN32 AND MESHERS_SHARED)
    # A Windows program finds its DLL next to itself.
    add_custom_command(TARGET ${example} POST_BUILD
      COMMAND ${CMAKE_COMMAND} -E copy_if_different
              $<TARGET_FILE:meshers::shared> $<TARGET_FILE_DIR:${example}>)
  elseif(MESHERS_SHARED)
    set_target_properties(${example} PROPERTIES BUILD_RPATH "${_meshers_library_dir}")
  endif()
  # The examples write their mesh files in the working directory.
  add_test(NAME ${example} COMMAND ${example} WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
endforeach()
