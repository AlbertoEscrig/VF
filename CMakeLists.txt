cmake_minimum_required(VERSION 4.5)

project(VF CXX)

find_package(gmsh CONFIG REQUIRED)
find_package(OpenMP REQUIRED)

add_library(VF STATIC)
file(GLOB VF_SOURCES CONFIGURE_DEPENDS *.cpp)
target_sources(VF PUBLIC FILE_SET CXX_MODULES FILES ${VF_SOURCES})
target_compile_features(VF PUBLIC cxx_std_26)
target_link_libraries(VF PUBLIC gmsh::shared OpenMP::OpenMP_CXX)

file(GLOB EXAMPLE_FILES CONFIGURE_DEPENDS Ejemplos/*.cpp)
foreach(EXAMPLE_FILE IN LISTS EXAMPLE_FILES)
  cmake_path(GET EXAMPLE_FILE STEM EXAMPLE_NAME)
  add_executable(${EXAMPLE_NAME} ${EXAMPLE_FILE})
  target_link_libraries(${EXAMPLE_NAME} PRIVATE VF)
endforeach()
