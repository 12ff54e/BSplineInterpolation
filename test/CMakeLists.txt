cmake_minimum_required(VERSION 3.12.0)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_EXTENSIONS OFF)

# Set default build type to debug.
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Debug)
endif()
message(STATUS "Build type = " ${CMAKE_BUILD_TYPE})

# Check compile flags availability
include(CheckCXXCompilerFlag)
# list(APPEND custom_opt_flags "-march=native" "-ffast-math")

set(asan_flag -fsanitize=address)
set(CMAKE_REQUIRED_LIBRARIES ${asan_flag}) # This is also a linker flag
check_cxx_compiler_flag(${asan_flag} compiler_support_asan)
if(${compiler_support_asan})
    add_compile_options($<$<OR:$<CONFIG:Debug>,$<CONFIG:RelWithDebInfo>>:${asan_flag}>)
    add_link_options($<$<OR:$<CONFIG:Debug>,$<CONFIG:RelWithDebInfo>>:${asan_flag}>)
endif()

foreach(custom_flag ${custom_opt_flags})
    string(REPLACE "-" "" flag_without_hyphen ${custom_flag})
    check_cxx_compiler_flag(${custom_flag} compiler_support_${flag_without_hyphen})
    if(${compiler_support_${flag_without_hyphen}})
        add_compile_options($<$<CONFIG:Release>:${custom_flag}>)
    endif()
endforeach(custom_flag ${custom_opt_flags})

# Add options according to compiler.
if(MSVC)
    set(CMAKE_CXX_FLAGS_INIT "/W4 /EHsc")
else()
    if(CMAKE_CXX_COMPILER_ID STREQUAL Clang)
        set(CMAKE_CXX_FLAGS_INIT "-Weverything -Wno-c++98-compat -Wno-c++98-compat-pedantic -Wno-padded -Wno-exit-time-destructors")
    else()
        set(CMAKE_CXX_FLAGS_INIT "-Wall -Wextra")
    endif()
endif()

add_compile_definitions($<$<OR:$<CONFIG:Debug>,$<CONFIG:RelWithDebInfo>>:INTP_DEBUG>
                        $<$<CONFIG:Release>:INTP_MULTITHREAD>)

add_compile_definitions(INTP_PERIODIC_NO_DUMMY_POINT)

#add_compile_definitions(INTP_TRACE)

# Specify tests
list(APPEND regular_tests "util-test" "mesh-test" "band-matrix-and-solver-test" "bspline-test" "bspline-polynomial-test" "interpolation-test" "interpolation-proxy-regression-test")
list(APPEND speed_tests "interpolation-speed-test" "interpolation-derivative-speed-test" "interpolation-template-test" "interpolation-eval-proxy-test")

list(LENGTH regular_tests test_num)
message(STATUS)
message(STATUS  ${test_num} " tests found: ")
enable_testing()
add_executable(timer-test src/timer-test.cpp src/Timer.cpp)
target_include_directories(timer-test PRIVATE ${CMAKE_CURRENT_LIST_DIR}/include)
add_test(NAME intp-timer-test COMMAND timer-test)
set_tests_properties(intp-timer-test PROPERTIES LABELS intp-regular)

foreach(test ${regular_tests})
    string(JOIN "" test_src_file src/ ${test} .cpp)
    add_executable(${test} ${test_src_file})
    target_compile_definitions(${test} PRIVATE INTP_CELL_LAYOUT)
    target_include_directories(
        ${test} PRIVATE $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>)
    target_include_directories(
        ${test} PRIVATE ${CMAKE_CURRENT_LIST_DIR}/include)

    string(JOIN "-" test_name intp ${test})
    add_test(${test_name} ${test})
    set_tests_properties(${test_name} PROPERTIES LABELS intp-regular)
    message(STATUS ${test} " from source file " ${test_src_file})
endforeach(test ${regular_tests})

# Proxy APIs and the existing edge references must also work in row layout.
foreach(name bspline interpolation interpolation-proxy-regression)
    set(test ${name}-row-test)
    add_executable(${test} src/${name}-test.cpp)
    target_link_libraries(${test} PRIVATE BSplineInterpolation)
    target_include_directories(${test} PRIVATE ${CMAKE_CURRENT_LIST_DIR}/include)
    add_test(NAME intp-${test} COMMAND ${test})
    set_tests_properties(intp-${test} PROPERTIES
        LABELS "intp-regular;intp-proxy")
endforeach()

add_executable(bspline-polynomial-row-test src/bspline-polynomial-test.cpp)
target_link_libraries(bspline-polynomial-row-test PRIVATE BSplineInterpolation)
target_include_directories(bspline-polynomial-row-test PRIVATE
    ${CMAKE_CURRENT_LIST_DIR}/include)
add_test(NAME intp-bspline-polynomial-row-test
    COMMAND bspline-polynomial-row-test)
set_tests_properties(intp-bspline-polynomial-row-test PROPERTIES
    LABELS intp-regular)

# Exercise both layouts and periodic endpoint conventions in strict C++11.
foreach(layout cell row)
    foreach(endpoint implicit dummy)
        if(endpoint STREQUAL dummy)
            set(test cxx11-${layout}-dummy-test)
        else()
            set(test cxx11-${layout}-test)
        endif()
        add_executable(${test} src/cxx11-test.cpp)
        set_target_properties(${test} PROPERTIES
            CXX_STANDARD 11
            CXX_STANDARD_REQUIRED ON
            CXX_EXTENSIONS OFF)
        # Exercise the direct header include path used by the MATLAB binding.
        target_include_directories(${test} PRIVATE
            ${PROJECT_SOURCE_DIR}/include/bsintp
            ${CMAKE_CURRENT_LIST_DIR}/include)
        if(layout STREQUAL cell)
            target_compile_definitions(${test} PRIVATE INTP_CELL_LAYOUT)
        endif()
        if(endpoint STREQUAL dummy)
            target_compile_definitions(${test} PRIVATE INTP_CXX11_DUMMY_POINT)
        endif()
        if(NOT MSVC AND CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
            target_compile_options(${test} PRIVATE -pedantic-errors)
        endif()
        add_test(NAME intp-${test} COMMAND ${test})
        set_tests_properties(intp-${test} PROPERTIES
            LABELS "intp-regular;intp-cxx11;intp-proxy")
    endforeach()
endforeach()

# Assertion settings must work independently of build type and NDEBUG.
foreach(mode disabled enabled zero legacy debug trace)
    string(TOUPPER "${mode}" mode_upper)
    foreach(ndebug off on)
        set(test assertion-${mode}-ndebug-${ndebug}-test)
        add_executable(${test} src/assertion-test.cpp)
        set_target_properties(${test} PROPERTIES
            CXX_STANDARD 11
            CXX_STANDARD_REQUIRED ON
            CXX_EXTENSIONS OFF)
        target_link_libraries(${test} PRIVATE BSplineInterpolation)
        target_include_directories(${test} PRIVATE
            ${CMAKE_CURRENT_LIST_DIR}/include)
        target_compile_definitions(${test} PRIVATE
            INTP_ASSERT_TEST_${mode_upper})
        if(ndebug STREQUAL on)
            target_compile_definitions(${test} PRIVATE INTP_ASSERT_TEST_NDEBUG)
        endif()
        if(NOT MSVC AND CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
            target_compile_options(${test} PRIVATE -pedantic-errors)
        endif()
        add_test(NAME intp-${test} COMMAND ${test})
        set_tests_properties(intp-${test} PROPERTIES
            LABELS "intp-regular;intp-cxx11;intp-assertion" TIMEOUT 30)
    endforeach()
endforeach()

add_executable(parallel-test src/parallel-test.cpp)
set_target_properties(parallel-test PROPERTIES
    CXX_STANDARD 11 CXX_STANDARD_REQUIRED ON CXX_EXTENSIONS OFF)
target_link_libraries(parallel-test PRIVATE BSplineInterpolation)
target_include_directories(parallel-test PRIVATE ${CMAKE_CURRENT_LIST_DIR}/include)
target_compile_definitions(parallel-test PRIVATE INTP_MULTITHREAD)
if(NOT MSVC AND CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(parallel-test PRIVATE -pedantic-errors)
endif()
add_test(NAME intp-parallel-test COMMAND parallel-test)
set_tests_properties(intp-parallel-test PROPERTIES
    LABELS "intp-regular;intp-cxx11;intp-parallel" TIMEOUT 30)

# The custom hook must work in C++11, both layouts and across translation units.
foreach(layout cell row)
    set(test custom-parallel-${layout}-test)
    add_executable(${test} src/custom-parallel-test.cpp
        src/custom-parallel-other.cpp)
    set_target_properties(${test} PROPERTIES
        CXX_STANDARD 11
        CXX_STANDARD_REQUIRED ON
        CXX_EXTENSIONS OFF)
    target_link_libraries(${test} PRIVATE BSplineInterpolation)
    target_include_directories(${test} PRIVATE ${CMAKE_CURRENT_LIST_DIR}/include)
    target_compile_definitions(${test} PRIVATE
        INTP_MULTITHREAD INTP_CUSTOM_PARALLEL_BACKEND)
    if(layout STREQUAL cell)
        target_compile_definitions(${test} PRIVATE INTP_CELL_LAYOUT)
    endif()
    if(NOT MSVC AND CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        target_compile_options(${test} PRIVATE -pedantic-errors)
    endif()
    add_test(NAME intp-${test} COMMAND ${test})
    set_tests_properties(intp-${test} PROPERTIES
        LABELS "intp-regular;intp-cxx11;intp-parallel" TIMEOUT 30)
endforeach()

# Stateful allocation must work through the default-initialization adaptor in
# C++11, with either layout, execution mode and allocator propagation policy.
foreach(layout cell row)
    foreach(execution serial parallel)
        foreach(propagation propagating nonpropagating)
            set(test custom-allocator-${layout}-${execution})
            if(propagation STREQUAL nonpropagating)
                string(APPEND test -nonpropagating)
            endif()
            string(APPEND test -test)
            add_executable(${test} src/custom-allocator-test.cpp)
            set_target_properties(${test} PROPERTIES
                CXX_STANDARD 11 CXX_STANDARD_REQUIRED ON CXX_EXTENSIONS OFF)
            target_link_libraries(${test} PRIVATE BSplineInterpolation)
            if(layout STREQUAL cell)
                target_compile_definitions(${test} PRIVATE INTP_CELL_LAYOUT)
            endif()
            if(execution STREQUAL serial)
                target_compile_definitions(${test} PRIVATE
                    INTP_ALLOCATOR_TEST_SERIAL)
            else()
                target_compile_definitions(${test} PRIVATE INTP_MULTITHREAD)
            endif()
            if(propagation STREQUAL nonpropagating)
                target_compile_definitions(${test} PRIVATE
                    INTP_ALLOCATOR_TEST_NONPROPAGATING)
            endif()
            if(NOT MSVC AND CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
                target_compile_options(${test} PRIVATE -pedantic-errors)
            endif()
            add_test(NAME intp-${test} COMMAND ${test})
            set_tests_properties(intp-${test} PROPERTIES
                LABELS "intp-regular;intp-cxx11;intp-allocator" TIMEOUT 30)
        endforeach()
    endforeach()
endforeach()

# Copy propagation also applies to distinct allocator states that compare equal.
foreach(layout cell row)
    set(test copy-allocator-${layout}-test)
    add_executable(${test} src/copy-allocator-test.cpp)
    set_target_properties(${test} PROPERTIES
        CXX_STANDARD 11 CXX_STANDARD_REQUIRED ON CXX_EXTENSIONS OFF)
    target_link_libraries(${test} PRIVATE BSplineInterpolation)
    target_include_directories(${test} PRIVATE ${CMAKE_CURRENT_LIST_DIR}/include)
    if(layout STREQUAL cell)
        target_compile_definitions(${test} PRIVATE INTP_CELL_LAYOUT)
    endif()
    add_test(NAME intp-${test} COMMAND ${test})
    set_tests_properties(intp-${test} PROPERTIES
        LABELS "intp-regular;intp-cxx11;intp-allocator" TIMEOUT 30)
endforeach()

# The standalone logger must share state across source files in either mode.
find_package(Threads REQUIRED)
add_executable(thread-pool-shutdown-test src/thread-pool-shutdown-test.cpp)
set_target_properties(thread-pool-shutdown-test PROPERTIES
    CXX_STANDARD 11 CXX_STANDARD_REQUIRED ON CXX_EXTENSIONS OFF)
target_link_libraries(thread-pool-shutdown-test PRIVATE
    BSplineInterpolation Threads::Threads)
target_compile_definitions(thread-pool-shutdown-test PRIVATE INTP_DEBUG)
add_test(NAME intp-thread-pool-shutdown-test COMMAND thread-pool-shutdown-test)
set_tests_properties(intp-thread-pool-shutdown-test PROPERTIES
    LABELS "intp-regular;intp-cxx11;intp-parallel" TIMEOUT 30)

foreach(mode inline separate)
    foreach(level TRACE WARN OFF)
        string(TOLOWER "${level}" level_name)
        set(test logger-${mode}-${level_name}-test)
        add_executable(${test} src/logger-test.cpp src/logger-other.cpp
            src/logger-implementation.cpp)
        set_target_properties(${test} PROPERTIES
            CXX_STANDARD 11 CXX_STANDARD_REQUIRED ON CXX_EXTENSIONS OFF)
        target_link_libraries(${test} PRIVATE BSplineInterpolation Threads::Threads)
        target_include_directories(${test} PRIVATE ${CMAKE_CURRENT_LIST_DIR}/include)
        target_compile_definitions(${test} PRIVATE
            QZLOG_COMPILED_LEVEL=QZLOG_LEVEL_${level})
        if(mode STREQUAL separate)
            target_compile_definitions(${test} PRIVATE QZLOG_SEPARATE_COMPILATION)
        endif()
        if(NOT MSVC AND CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
            target_compile_options(${test} PRIVATE -pedantic-errors)
        endif()
        add_test(NAME intp-${test} COMMAND ${test})
        set_tests_properties(intp-${test} PROPERTIES
            LABELS "intp-regular;intp-cxx11;intp-logger" TIMEOUT 30)
    endforeach()
endforeach()

foreach(config disabled debug trace trace-off trace-separate)
    set(test logging-${config}-test)
    add_executable(${test} src/logging-test.cpp src/logging-other.cpp
        src/logger-implementation.cpp)
    set_target_properties(${test} PROPERTIES
        CXX_STANDARD 11 CXX_STANDARD_REQUIRED ON CXX_EXTENSIONS OFF)
    target_link_libraries(${test} PRIVATE BSplineInterpolation Threads::Threads)
    target_include_directories(${test} PRIVATE ${CMAKE_CURRENT_LIST_DIR}/include)
    if(config MATCHES "^trace")
        target_compile_definitions(${test} PRIVATE INTP_LOG_TEST_TRACE)
    elseif(config STREQUAL debug)
        target_compile_definitions(${test} PRIVATE INTP_LOG_TEST_DEBUG)
    else()
        target_compile_definitions(${test} PRIVATE INTP_LOG_TEST_DISABLED)
    endif()
    if(config STREQUAL trace-off)
        target_compile_definitions(${test} PRIVATE QZLOG_COMPILED_LEVEL=QZLOG_LEVEL_OFF)
    elseif(config STREQUAL trace-separate)
        target_compile_definitions(${test} PRIVATE QZLOG_SEPARATE_COMPILATION)
    endif()
    if(NOT MSVC AND CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        target_compile_options(${test} PRIVATE -pedantic-errors)
    endif()
    add_test(NAME intp-${test} COMMAND ${test})
    set_tests_properties(intp-${test} PROPERTIES
        LABELS "intp-regular;intp-cxx11;intp-logger" TIMEOUT 30)
endforeach()

if(CMAKE_BUILD_TYPE STREQUAL Release OR CMAKE_BUILD_TYPE STREQUAL RelWithDebInfo)
    message(STATUS)
    list(LENGTH speed_tests test_num)
    message(STATUS  ${test_num} " speed tests found: ")
    foreach(test ${speed_tests})
        string(JOIN "" test_src_file src/ ${test} .cpp)
        add_executable(${test} ${test_src_file} src/Timer.cpp)
        target_compile_definitions(${test} PRIVATE INTP_CELL_LAYOUT)
        target_include_directories(
            ${test} PRIVATE $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>)
        target_include_directories(
            ${test} PRIVATE ${CMAKE_CURRENT_LIST_DIR}/include)

        string(JOIN "-" test_name intp ${test})
        add_test(${test_name} ${test})
        set_tests_properties(${test_name} PROPERTIES LABELS intp-speed)
        message(STATUS ${test} " from source file " ${test_src_file})
    endforeach(test ${speed_tests})
endif()


# target_compile_options(interpolation-speed-test PRIVATE $<$<CONFIG:Release>:-march=native>)

message(STATUS)
