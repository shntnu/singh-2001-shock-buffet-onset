cmake_minimum_required(VERSION 3.20)
project(singh_ns LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

find_package(OpenMP)

add_executable(singh_ns
    config.cpp
    grid.cpp
    boundary.cpp
    flux.cpp
    dissipation.cpp
    turbulence.cpp
    smoother.cpp
    multigrid.cpp
    io.cpp
    main.cpp
)

target_compile_options(singh_ns PRIVATE
    -O3
    -march=native
    -Wall
    -Wextra
    -Wpedantic
)

if(OpenMP_CXX_FOUND)
    target_link_libraries(singh_ns PRIVATE OpenMP::OpenMP_CXX)
endif()
