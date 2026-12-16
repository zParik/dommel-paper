# ==============================================================================
# DommelDependencies - third-party libraries fetched at configure time
# ==============================================================================
# Everything here comes in via FetchContent with a pinned tag; nothing is
# required from the system except a compiler, CMake and Ninja. Included from
# the top-level CMakeLists.txt after the options block and after
# dommel_apply_sanitizers(), so that when
# DOMMEL_SANITIZE is ON these fetched targets are instrumented too.

include(FetchContent)

# Pinned tags, also recorded in run manifests (src/io/rt_results.cpp) so a
# manifest and FetchContent read the same value.
set(DOMMEL_EIGEN_TAG 3.4.0)
set(DOMMEL_TOMLPLUSPLUS_TAG v3.4.0)
set(DOMMEL_SUITESPARSE_TAG v7.8.3)

# CMake 4 removed compatibility with a declared cmake_minimum_required below
# 3.5. Harmless for the pins below, kept so a future dependency with an old
# floor does not become a hard configure error. Ignored before CMake 3.31.
set(CMAKE_POLICY_VERSION_MINIMUM 3.5)

# ------------------------------------------------------------------------------
# Eigen - dense/sparse linear algebra, header-only.
# ------------------------------------------------------------------------------
FetchContent_Declare(eigen
    GIT_REPOSITORY https://gitlab.com/libeigen/eigen.git
    GIT_TAG        ${DOMMEL_EIGEN_TAG}
    GIT_SHALLOW    TRUE
)
set(EIGEN_BUILD_DOC OFF CACHE BOOL "" FORCE)
set(BUILD_TESTING OFF CACHE BOOL "" FORCE)
set(EIGEN_BUILD_PKGCONFIG OFF CACHE BOOL "" FORCE)
FetchContent_MakeAvailable(eigen)   # provides Eigen3::Eigen

# Eigen's own CMakeLists does not mark its headers SYSTEM for consumers (unlike
# e.g. toml++'s warning-guard pattern below), so without this, any dommel
# translation unit that instantiates its templates (e.g. SparseLU's solve
# path) inherits diagnostics from Eigen's own internals under -Werror. Eigen
# is third-party code we do not own, so its headers are not ours to fix.
#
# CMake's SYSTEM target property is the one-line way to do this, but it only
# exists from CMake 3.25 onward and is silently a no-op before that -- this
# project's floor is cmake_minimum_required(VERSION 3.21) above, which must
# not be raised just for this. The portable equivalent across the whole
# 3.21+ floor (and still effective on CMake 4.4) is to copy the target's own
# INTERFACE_INCLUDE_DIRECTORIES into INTERFACE_SYSTEM_INCLUDE_DIRECTORIES
# directly; that property has driven -isystem for consumers since CMake 3.0
# and is what the newer SYSTEM property populates under the hood anyway.
# set_property()/get_target_property() reject ALIAS targets, so resolve
# Eigen3::Eigen to the real target first.
set(_eigen_real_target Eigen3::Eigen)
get_target_property(_eigen_aliased_target Eigen3::Eigen ALIASED_TARGET)
if(_eigen_aliased_target)
    set(_eigen_real_target ${_eigen_aliased_target})
endif()
get_target_property(_eigen_includes ${_eigen_real_target} INTERFACE_INCLUDE_DIRECTORIES)
if(_eigen_includes)
    set_property(TARGET ${_eigen_real_target} APPEND PROPERTY
        INTERFACE_SYSTEM_INCLUDE_DIRECTORIES "${_eigen_includes}")
endif()
unset(_eigen_real_target)
unset(_eigen_aliased_target)
unset(_eigen_includes)

# ------------------------------------------------------------------------------
# toml++ - TOML netlist reader, header-only.
# ------------------------------------------------------------------------------
FetchContent_Declare(tomlplusplus
    GIT_REPOSITORY https://github.com/marzer/tomlplusplus.git
    GIT_TAG        ${DOMMEL_TOMLPLUSPLUS_TAG}
    GIT_SHALLOW    TRUE
)
FetchContent_MakeAvailable(tomlplusplus)   # provides tomlplusplus::tomlplusplus

# toml++ prints and parses floats with std::to_chars/from_chars where its
# TOML_FLOAT_CHARCONV is 1, and with ostringstream (precision 17) where it is
# 0. Its default is 1 on MSVC and 0 on GCC and Clang, so the same double
# printed differently per compiler (50e-6 as 5e-05 or 5.0000000000000002e-05),
# which breaks the byte-identical result files. The shortest round-trip form
# is defined by the standard, so every compiler uses it; a standard library
# without floating-point to_chars (libc++ before 20) fails here, loudly.
include(CheckCXXSourceCompiles)
check_cxx_source_compiles("
#include <charconv>
int main() {
  char buf[32];
  double x = 0.0;
  return std::to_chars(buf, buf + 32, x).ec == std::errc() && std::from_chars(buf, buf + 32, x).ec == std::errc() ? 0 : 1;
}
" DOMMEL_HAS_FLOAT_CHARCONV)
if(NOT DOMMEL_HAS_FLOAT_CHARCONV)
    message(FATAL_ERROR "dommel: the standard library lacks floating-point std::to_chars/from_chars, "
        "which the result files and the TOML readers need (libstdc++ 11+, libc++ 20+, MSVC).")
endif()
set(_toml_real_target tomlplusplus::tomlplusplus)
get_target_property(_toml_aliased tomlplusplus::tomlplusplus ALIASED_TARGET)
if(_toml_aliased)
    set(_toml_real_target ${_toml_aliased})
endif()
target_compile_definitions(${_toml_real_target} INTERFACE TOML_FLOAT_CHARCONV=1)
unset(_toml_real_target)
unset(_toml_aliased)

# ------------------------------------------------------------------------------
# SuiteSparse KLU - sparse LU backend (optional; C library).
# ------------------------------------------------------------------------------
if(DOMMEL_WITH_KLU)
    FetchContent_Declare(suitesparse
        GIT_REPOSITORY https://github.com/DrTimothyAldenDavis/SuiteSparse.git
        GIT_TAG        ${DOMMEL_SUITESPARSE_TAG}
        GIT_SHALLOW    TRUE
    )
    # Only the subset KLU needs: its own config, AMD/COLAMD orderings, BTF, KLU.
    set(SUITESPARSE_ENABLE_PROJECTS "suitesparse_config;amd;colamd;btf;klu" CACHE STRING "" FORCE)

    # SuiteSparse_config/CMakeLists.txt unconditionally does include(SuiteSparseBLAS),
    # which find_package(BLAS REQUIRED)s a system BLAS -- even though nothing in this
    # subset (SuiteSparse_config, AMD, COLAMD, BTF, KLU) actually links against it;
    # only CHOLMOD/UMFPACK/SPQR (not built here) call BLAS routines. A bare CI image
    # has no system BLAS, so that search fails the configure outright (seen on both
    # ubuntu-24.04 and windows-latest). SuiteSparseBLAS.cmake special-cases this: if
    # BLAS_LIBRARIES (or BLAS_INCLUDE_DIRS) is already a defined cache variable, it
    # skips find_package(BLAS) entirely and uses that value as-is -- predefining it
    # to empty is a small, targeted opt-out of a search this subset never needed, not
    # a claim that a real BLAS exists.
    set(BLAS_LIBRARIES "" CACHE STRING
        "Dommel: pre-set so SuiteSparseBLAS.cmake skips find_package(BLAS) for the KLU subset" FORCE)

    set(SUITESPARSE_USE_CUDA OFF CACHE BOOL "" FORCE)
    set(SUITESPARSE_USE_FORTRAN OFF CACHE BOOL "" FORCE)
    set(SUITESPARSE_USE_OPENMP OFF CACHE BOOL "" FORCE)
    set(KLU_USE_CHOLMOD OFF CACHE BOOL "" FORCE)
    set(BUILD_SHARED_LIBS OFF CACHE BOOL "" FORCE)
    set(BUILD_STATIC_LIBS ON CACHE BOOL "" FORCE)
    set(SUITESPARSE_DEMOS OFF CACHE BOOL "" FORCE)
    FetchContent_MakeAvailable(suitesparse)

    # The static KLU target's name differs by SuiteSparse build config; expose
    # one stable alias so the rest of the build never has to know which one.
    if(NOT TARGET SuiteSparse::KLU)
        if(TARGET KLU_static)
            add_library(SuiteSparse::KLU ALIAS KLU_static)
        elseif(TARGET klu_static)
            add_library(SuiteSparse::KLU ALIAS klu_static)
        elseif(TARGET KLU)
            add_library(SuiteSparse::KLU ALIAS KLU)
        else()
            message(FATAL_ERROR
                "dommel: DOMMEL_WITH_KLU is ON but no KLU static target was found "
                "in the fetched SuiteSparse tree; inspect build/_deps/suitesparse-build "
                "for the actual target name.")
        endif()
    endif()
endif()

# ------------------------------------------------------------------------------
# FTXUI - terminal UI (the dommel_ui library and the CLI only; the engine
# library and the engine tests do not link it). MIT licence, no runtime
# dependencies.
# ------------------------------------------------------------------------------
if(DOMMEL_BUILD_CLI)
    FetchContent_Declare(ftxui
        GIT_REPOSITORY https://github.com/ArthurSonzogni/FTXUI.git
        GIT_TAG        v6.1.9
        GIT_SHALLOW    TRUE
    )
    set(FTXUI_BUILD_EXAMPLES OFF CACHE BOOL "" FORCE)
    set(FTXUI_BUILD_DOCS OFF CACHE BOOL "" FORCE)
    set(FTXUI_BUILD_TESTS OFF CACHE BOOL "" FORCE)
    set(FTXUI_ENABLE_INSTALL OFF CACHE BOOL "" FORCE)
    FetchContent_MakeAvailable(ftxui)   # provides ftxui::screen, ftxui::dom, ftxui::component
endif()

