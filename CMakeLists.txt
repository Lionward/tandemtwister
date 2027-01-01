# Only for the pip package (see pyproject.toml), use the Makefile to compile TandemTwister yourself.
# The libraries are downloaded in fixed versions and built into the program, so it runs without conda.
cmake_minimum_required(VERSION 3.24)
project(tandemtwister LANGUAGES C CXX)
include(ExternalProject)

if(APPLE AND NOT CMAKE_OSX_DEPLOYMENT_TARGET)
    set(CMAKE_OSX_DEPLOYMENT_TARGET 14.0)
endif()

set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_CXX_FLAGS_RELEASE "-O3")

set(DEPS ${CMAKE_BINARY_DIR}/deps)
file(MAKE_DIRECTORY ${DEPS}/include ${DEPS}/lib)
set(C_FLAGS_DEPS "-O3 -fPIC")
if(APPLE)
    set(ENV_DEPS MACOSX_DEPLOYMENT_TARGET=${CMAKE_OSX_DEPLOYMENT_TARGET})
    set(C_FLAGS_DEPS "${C_FLAGS_DEPS} -mmacosx-version-min=${CMAKE_OSX_DEPLOYMENT_TARGET}")
endif()
set(CMAKE_ARGS_DEPS
    -DCMAKE_INSTALL_PREFIX=${DEPS} -DCMAKE_INSTALL_LIBDIR=lib -DCMAKE_BUILD_TYPE=Release
    -DCMAKE_C_COMPILER=${CMAKE_C_COMPILER} -DCMAKE_POSITION_INDEPENDENT_CODE=ON
    -DCMAKE_OSX_DEPLOYMENT_TARGET=${CMAKE_OSX_DEPLOYMENT_TARGET} -DBUILD_SHARED_LIBS=OFF)

ExternalProject_Add(zlib
    URL https://github.com/madler/zlib/releases/download/v1.3.2/zlib-1.3.2.tar.gz
    URL_HASH SHA256=bb329a0a2cd0274d05519d61c667c062e06990d72e125ee2dfa8de64f0119d16
    CMAKE_ARGS ${CMAKE_ARGS_DEPS} -DZLIB_BUILD_SHARED=OFF -DZLIB_BUILD_TESTING=OFF
    BUILD_BYPRODUCTS ${DEPS}/lib/libz.a)

ExternalProject_Add(bzip2
    URL https://sourceware.org/pub/bzip2/bzip2-1.0.8.tar.gz
    URL_HASH SHA256=ab5a03176ee106d3f0fa90e381da478ddae405918153cca248e682cd0c4a2269
    BUILD_IN_SOURCE ON
    CONFIGURE_COMMAND ""
    BUILD_COMMAND make libbz2.a CC=${CMAKE_C_COMPILER} "CFLAGS=${C_FLAGS_DEPS} -D_FILE_OFFSET_BITS=64"
    INSTALL_COMMAND ${CMAKE_COMMAND} -E copy libbz2.a ${DEPS}/lib/
    COMMAND ${CMAKE_COMMAND} -E copy bzlib.h ${DEPS}/include/
    BUILD_BYPRODUCTS ${DEPS}/lib/libbz2.a)

ExternalProject_Add(xz
    URL https://github.com/tukaani-project/xz/releases/download/v5.8.5/xz-5.8.5.tar.gz
    URL_HASH SHA256=7393bd41ebac79c9817547f27b599a55db5574978f5902453f5a9e6665fec789
    CMAKE_ARGS ${CMAKE_ARGS_DEPS} -DXZ_NLS=OFF -DXZ_DOC=OFF -DXZ_TOOL_XZ=OFF -DXZ_TOOL_XZDEC=OFF -DXZ_TOOL_LZMADEC=OFF
        -DXZ_TOOL_LZMAINFO=OFF -DXZ_TOOL_SCRIPTS=OFF -DBUILD_TESTING=OFF
    BUILD_BYPRODUCTS ${DEPS}/lib/liblzma.a)

ExternalProject_Add(libdeflate
    URL https://github.com/ebiggers/libdeflate/releases/download/v1.22/libdeflate-1.22.tar.gz
    URL_HASH SHA256=7834d9adbc9a809e0fb0d7b486060a9ae5f7819eb7f55bb8c22b10d7b3bed8da
    CMAKE_ARGS ${CMAKE_ARGS_DEPS} -DLIBDEFLATE_BUILD_SHARED_LIB=OFF -DLIBDEFLATE_BUILD_GZIP=OFF
    BUILD_BYPRODUCTS ${DEPS}/lib/libdeflate.a)

# without libcurl: files are read from the disk, not from web addresses
ExternalProject_Add(htslib
    DEPENDS zlib bzip2 xz libdeflate
    URL https://github.com/samtools/htslib/releases/download/1.22.1/htslib-1.22.1.tar.bz2
    URL_HASH SHA256=3dfa6eeb71db719907fe3ef7c72cb2ec9965b20b58036547c858c89b58c342f7
    BUILD_IN_SOURCE ON
    CONFIGURE_COMMAND ./configure --prefix=${DEPS} --disable-libcurl --disable-gcs --disable-s3 --disable-plugins --with-libdeflate
        CC=${CMAKE_C_COMPILER} "CFLAGS=${C_FLAGS_DEPS}" CPPFLAGS=-I${DEPS}/include LDFLAGS=-L${DEPS}/lib
    BUILD_COMMAND make -j4 lib-static
    INSTALL_COMMAND ${CMAKE_COMMAND} -E copy libhts.a ${DEPS}/lib/
    COMMAND ${CMAKE_COMMAND} -E copy_directory htslib ${DEPS}/include/htslib
    BUILD_BYPRODUCTS ${DEPS}/lib/libhts.a)

ExternalProject_Add(abpoa
    DEPENDS zlib
    URL https://github.com/yangao07/abPOA/releases/download/v1.5.7/abPOA-v1.5.7.tar.gz
    URL_HASH SHA256=9c5e7649a4268223ef1fec0318b3f4fa7c118ffa2daac124051c7961e6894bc8
    BUILD_IN_SOURCE ON
    CONFIGURE_COMMAND ""
    BUILD_COMMAND ${CMAKE_COMMAND} -E env ${ENV_DEPS} make -j4 libabpoa CC=${CMAKE_C_COMPILER}
    INSTALL_COMMAND ${CMAKE_COMMAND} -E copy lib/libabpoa.a ${DEPS}/lib/
    BUILD_BYPRODUCTS ${DEPS}/lib/libabpoa.a)

# only the headers of these three are needed
ExternalProject_Add(fmt
    URL https://github.com/fmtlib/fmt/releases/download/11.2.0/fmt-11.2.0.zip
    URL_HASH SHA256=203eb4e8aa0d746c62d8f903df58e0419e3751591bb53ff971096eaa0ebd4ec3
    SOURCE_DIR ${DEPS}/fmt
    CONFIGURE_COMMAND "" BUILD_COMMAND "" INSTALL_COMMAND "")
ExternalProject_Add(armadillo
    URL https://sourceforge.net/projects/arma/files/armadillo-15.8.1.tar.xz
    URL_HASH SHA256=16f3248cb9c6479ee99e0e7e8e50a1b2f9597b1a0a7190861a7552b8516263a2
    SOURCE_DIR ${DEPS}/armadillo
    CONFIGURE_COMMAND "" BUILD_COMMAND "" INSTALL_COMMAND "")
ExternalProject_Add(spdlog
    URL https://github.com/gabime/spdlog/archive/v1.15.3.tar.gz
    URL_HASH SHA256=15a04e69c222eb6c01094b5c7ff8a249b36bb22788d72519646fb85feb267e67
    SOURCE_DIR ${DEPS}/spdlog
    CONFIGURE_COMMAND "" BUILD_COMMAND "" INSTALL_COMMAND "")

file(GLOB SOURCES CONFIGURE_DEPENDS ${CMAKE_SOURCE_DIR}/src/*.cpp)
add_executable(tandemtwister ${SOURCES})
add_dependencies(tandemtwister htslib abpoa fmt armadillo spdlog)
target_include_directories(tandemtwister PRIVATE src/include/abpoa)
target_include_directories(tandemtwister SYSTEM PRIVATE ${DEPS}/include ${DEPS}/fmt/include ${DEPS}/armadillo/include
    ${DEPS}/spdlog/include)
target_compile_definitions(tandemtwister PRIVATE FMT_HEADER_ONLY SPDLOG_FMT_EXTERNAL ARMA_DONT_USE_WRAPPER ARMA_DONT_USE_BLAS
    ARMA_DONT_USE_LAPACK ARMA_DONT_USE_ARPACK ARMA_DONT_USE_SUPERLU)
find_package(Threads REQUIRED)
target_link_libraries(tandemtwister PRIVATE ${DEPS}/lib/libhts.a ${DEPS}/lib/libabpoa.a ${DEPS}/lib/libdeflate.a
    ${DEPS}/lib/liblzma.a ${DEPS}/lib/libbz2.a ${DEPS}/lib/libz.a Threads::Threads m)
if(NOT APPLE)
    target_compile_options(tandemtwister PRIVATE -funroll-loops -ftree-vectorize)
endif()

install(TARGETS tandemtwister DESTINATION ${SKBUILD_SCRIPTS_DIR})
