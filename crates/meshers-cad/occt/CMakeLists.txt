cmake_minimum_required(VERSION 3.24)
project(meshers_occt_sdk NONE)
include(ExternalProject)

if(OCCT_SOURCE_DIR)
    set(source SOURCE_DIR "${OCCT_SOURCE_DIR}" DOWNLOAD_COMMAND "")
else()
    set(source
        URL https://codeload.github.com/Open-Cascade-SAS/OCCT/tar.gz/refs/tags/V8_0_2
        URL_HASH SHA256=4b3ecaa559cd4f772a8a763668ca692bf79a36b05c41e8871139eb8d4625de9c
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
        -DBUILD_MODULE_Draw=OFF
        "-DBUILD_ADDITIONAL_TOOLKITS=TKDESTEP TKDEIGES TKBO TKMesh"
        -DUSE_TK=OFF
        -DUSE_FREETYPE=OFF
        -DUSE_OPENGL=OFF
        -DUSE_XLIB=OFF
)
