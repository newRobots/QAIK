cmake_minimum_required(VERSION 3.14)
project(QAIK VERSION 1.0.0 LANGUAGES CXX)

option(QAIK_BUILD_EXAMPLES "Build QAIK demo and synthetic benchmark executables" ON)
set(QAIK_EIGEN_INCLUDE_DIR "" CACHE PATH "Optional path to Eigen3 headers (directory containing Eigen/Dense)")

add_library(qaik INTERFACE)
add_library(qaik::qaik ALIAS qaik)

target_compile_features(qaik INTERFACE cxx_std_17)
target_include_directories(qaik INTERFACE
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:include>
)

if(QAIK_EIGEN_INCLUDE_DIR)
    if(NOT EXISTS "${QAIK_EIGEN_INCLUDE_DIR}/Eigen/Dense")
        message(FATAL_ERROR "QAIK_EIGEN_INCLUDE_DIR='${QAIK_EIGEN_INCLUDE_DIR}' does not contain Eigen/Dense")
    endif()
    target_include_directories(qaik INTERFACE "${QAIK_EIGEN_INCLUDE_DIR}")
else()
    find_package(Eigen3 3.3 REQUIRED NO_MODULE)
    target_link_libraries(qaik INTERFACE Eigen3::Eigen)
endif()

if(QAIK_BUILD_EXAMPLES)
    add_executable(qaik_demo examples/demo.cpp)
    target_link_libraries(qaik_demo PRIVATE qaik::qaik)

    add_executable(qaik_benchmark examples/benchmark.cpp)
    target_link_libraries(qaik_benchmark PRIVATE qaik::qaik)

    if(MSVC)
        foreach(tgt qaik_demo qaik_benchmark)
            target_compile_options(${tgt} PRIVATE /W3 /utf-8 /EHsc)
        endforeach()
    else()
        foreach(tgt qaik_demo qaik_benchmark)
            target_compile_options(${tgt} PRIVATE -Wall -Wextra)
        endforeach()
    endif()
endif()
