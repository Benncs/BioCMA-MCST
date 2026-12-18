cmake_minimum_required(VERSION 3.25)
project(KokkosWrapper CXX)
option(USE_SYSTEM_KOKKOS "Use global system kokkos installation" OFF)

if(USE_SYSTEM_KOKKOS)
    find_package(Kokkos 5.0 REQUIRED CONFIG)
else()
    include(FetchContent)
    FetchContent_Declare(
        kokkos
        URL https://github.com/kokkos/kokkos/releases/download/5.3.0/kokkos-5.3.0.tar.gz
        URL_HASH SHA256=f1875cacec93d4d4cbd6f391a38994abb67ccffea5ecee2b4be7a8191941ef88
        OVERRIDE_FIND_PACKAGE) # find_package(Kokkos) of other libs gets this one
    FetchContent_MakeAvailable(kokkos)
endif()

#Meson can´t link to INTERFACE only on library, create an empty one
# Linked as INTERFACE, otherwise the empty source gets the CUDA flags
add_library(KokkosWrapper STATIC wrap_kokkos.cpp)
target_link_libraries(KokkosWrapper INTERFACE Kokkos::kokkos)
