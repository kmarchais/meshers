cmake_minimum_required(VERSION 3.24)
project(meshers_occt_sdk NONE)
include(ExternalProject)

if(OCCT_SOURCE_DIR)
    set(source SOURCE_DIR "${OCCT_SOURCE_DIR}" DOWNLOAD_COMMAND "")
else()
    set(source
        URL https://codeload.github.com/Open-Cascade-SAS/OCCT/tar.gz/refs/tags/V7_9_2
        URL_HASH SHA256=3cd080d3fc33ba0c6c157e110afe3e015859524c4694dbb09812ec9d61595639
        SOURCE_DIR "${CMAKE_BINARY_DIR}/src"
    )
endif()

# OCCT adds the transitive toolkit dependencies for STEP, IGES and their geometry.
ExternalProject_Add(occt
    ${source}
    STEP_TARGETS download configure
    CMAKE_ARGS
        "-DCMAKE_INSTALL_PREFIX=${CMAKE_INSTALL_PREFIX}"
        "-DCMAKE_OSX_DEPLOYMENT_TARGET=${CMAKE_OSX_DEPLOYMENT_TARGET}"
        -DCMAKE_BUILD_TYPE=Release
        -DBUILD_LIBRARY_TYPE=Shared
        -DINSTALL_DIR_LAYOUT=Unix
        -DBUILD_USE_PCH=ON
        -DBUILD_RELEASE_DISABLE_EXCEPTIONS=OFF
        -DBUILD_MODULE_FoundationClasses=OFF
        -DBUILD_MODULE_ModelingData=OFF
        -DBUILD_MODULE_ModelingAlgorithms=OFF
        -DBUILD_MODULE_Visualization=OFF
        -DBUILD_MODULE_ApplicationFramework=OFF
        -DBUILD_MODULE_DataExchange=OFF
        -DBUILD_MODULE_DETools=OFF
        -DBUILD_MODULE_Draw=OFF
        "-DBUILD_ADDITIONAL_TOOLKITS=TKDESTEP TKDEIGES TKBO"
        -DUSE_TK=OFF
        -DUSE_FREETYPE=OFF
        -DUSE_OPENGL=OFF
        -DUSE_XLIB=OFF
)
