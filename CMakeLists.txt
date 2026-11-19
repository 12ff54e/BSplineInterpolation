cmake_minimum_required(VERSION 3.12.0)
project(
    BSplineInterpolation
    VERSION 2.3.0
    HOMEPAGE_URL "https://github.com/12ff54e/BSplineInterpolation.git"
    LANGUAGES CXX)
include(CTest)
include(GNUInstallDirs)
include(CMakePackageConfigHelpers)

# aux vars
set(ConfigPostfix Config)
set(VerPostfix ${ConfigPostfix}Version)

# Add target for installation, use interface to indicate it's header-only.
add_library(BSplineInterpolation INTERFACE)
target_include_directories(
    BSplineInterpolation INTERFACE
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)

option(BSPLINE_ENABLE_CUDA "Build the optional CUDA evaluation backend" OFF)
set(bspline_install_targets BSplineInterpolation)
if(BSPLINE_ENABLE_CUDA)
    if(CMAKE_VERSION VERSION_LESS 3.18)
        message(FATAL_ERROR "CUDA support requires CMake 3.18 or later")
    endif()
    cmake_policy(SET CMP0104 NEW)
    enable_language(CUDA)
    add_library(BSplineInterpolationCUDA INTERFACE)
    target_link_libraries(BSplineInterpolationCUDA INTERFACE BSplineInterpolation)
    target_compile_features(BSplineInterpolationCUDA INTERFACE cxx_std_17 cuda_std_17)
    list(APPEND bspline_install_targets BSplineInterpolationCUDA)
endif()

# Version management boilerplate
write_basic_package_version_file(
    ${PROJECT_NAME}${VerPostfix}.cmake
    VERSION ${PROJECT_VERSION}
    COMPATIBILITY SameMajorVersion)
configure_package_config_file(
    ${PROJECT_SOURCE_DIR}/cmake/${PROJECT_NAME}${ConfigPostfix}.cmake.in
    ${PROJECT_BINARY_DIR}/${PROJECT_NAME}${ConfigPostfix}.cmake
    INSTALL_DESTINATION ${CMAKE_INSTALL_DATAROOTDIR}/${PROJECT_NAME}/cmake)

# Specify install target and location
install(TARGETS ${bspline_install_targets} EXPORT ${PROJECT_NAME}Targets)
install(
    DIRECTORY include/
    DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(
    EXPORT ${PROJECT_NAME}Targets
    DESTINATION ${CMAKE_INSTALL_DATAROOTDIR}/${PROJECT_NAME}/cmake
    FILE ${PROJECT_NAME}Targets.cmake)
install(
    FILES ${PROJECT_BINARY_DIR}/${PROJECT_NAME}${ConfigPostfix}.cmake
          ${PROJECT_BINARY_DIR}/${PROJECT_NAME}${VerPostfix}.cmake
    DESTINATION ${CMAKE_INSTALL_DATAROOTDIR}/${PROJECT_NAME}/cmake)

# Requires c++11, do not need any compiler extension.
set(CMAKE_CXX_STANDARD 11)
set(CMAKE_CXX_EXTENSIONS OFF)

if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
    message(STATUS "Entering test directory ...")
    add_subdirectory(test)
    message(STATUS "Leaving test directory ...")

    if(BSPLINE_ENABLE_CUDA AND BUILD_TESTING)
        foreach(config dummy implicit cell)
            set(target cuda-evaluation-${config}-test)
            add_executable(${target} test/src/cuda-evaluation-test.cu)
            target_link_libraries(${target} PRIVATE BSplineInterpolationCUDA)
            set_target_properties(${target} PROPERTIES
                CUDA_STANDARD 17 CUDA_STANDARD_REQUIRED YES CUDA_EXTENSIONS NO)
            if(NOT config STREQUAL dummy)
                target_compile_definitions(${target} PRIVATE INTP_PERIODIC_NO_DUMMY_POINT)
            endif()
            if(config STREQUAL cell)
                target_compile_definitions(${target} PRIVATE INTP_CELL_LAYOUT)
            endif()
            add_test(NAME intp-${target} COMMAND ${target})
            set_tests_properties(intp-${target} PROPERTIES LABELS intp-cuda TIMEOUT 120)
        endforeach()
    endif()
endif()

set(CPACK_PROJECT_NAME ${PROJECT_NAME})
set(CPACK_PROJECT_VERSION ${PROJECT_VERSION})
include(CPack)
