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
    stability.cpp
    main.cpp
)

target_compile_options(singh_ns PRIVATE
    -O3
    -march=native
    -Wall
    -Wextra
    -Wpedantic
)

# LAPACK is used only by the Hopf extension (stability.cpp). The Singh (2001) reproduction builds and
# runs without it.
find_package(LAPACK QUIET)
if(LAPACK_FOUND)
    set(SINGH_LAPACK_LIBS ${LAPACK_LINKER_FLAGS} ${LAPACK_LIBRARIES})
else()
    # Runtime-only installs ship liblapack.so.3 without the unversioned development symlink.
    find_library(SINGH_LAPACK_RT NAMES liblapack.so.3)
    find_library(SINGH_BLAS_RT NAMES libblas.so.3)
    if(SINGH_LAPACK_RT AND SINGH_BLAS_RT)
        set(SINGH_LAPACK_LIBS ${SINGH_LAPACK_RT} ${SINGH_BLAS_RT})
    endif()
endif()
if(SINGH_LAPACK_LIBS)
    target_compile_definitions(singh_ns PRIVATE SINGH_HAVE_LAPACK)
    target_link_libraries(singh_ns PRIVATE ${SINGH_LAPACK_LIBS})
else()
    message(WARNING "LAPACK not found: Hopf-extension eigenvalue modes will be unavailable.")
endif()

if(OpenMP_CXX_FOUND)
    target_link_libraries(singh_ns PRIVATE OpenMP::OpenMP_CXX)
endif()
