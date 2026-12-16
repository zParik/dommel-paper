# ==============================================================================
# DommelCompilerFlags - warning and sanitizer policy
# ==============================================================================
# Entry points, called from the top-level CMakeLists.txt:
#
#   dommel_apply_sanitizers()
#       Directory-wide. When DOMMEL_SANITIZE is ON (GCC/Clang only), adds
#       AddressSanitizer + UndefinedBehaviorSanitizer to every target in the
#       build, fetched dependencies included, so instrumented and
#       uninstrumented code never share a container or allocator. UBSan is
#       made fatal (-fno-sanitize-recover=all) so ctest fails on a report.
#       When DOMMEL_TSAN is ON, adds ThreadSanitizer the same way. It is a
#       separate option, not a value of DOMMEL_SANITIZE: ASan and TSan cannot
#       be linked into one binary, so a boolean per sanitizer family keeps the
#       exclusion a single check and leaves the existing ON/OFF meaning of
#       DOMMEL_SANITIZE (used by the sanitizer build) untouched.
#
#   dommel_target_warnings(<target>)
#       Per target. Full warning set on Dommel's own targets, promoted to
#       errors when DOMMEL_WERROR is ON. Applied per target rather than
#       directory-wide so that third-party code we do not own (GoogleTest)
#       never fails the build on a newer compiler's diagnostics.
#
#   dommel_apply_floating_point_policy()
#       Directory-wide, like the sanitizers, so the fetched dependencies
#       whose arithmetic runs in the time loop (SuiteSparse KLU, Eigen's
#       templates in Dommel's own translation units) get it too: GCC and
#       Clang build with -ffp-contract=off, so no multiply and add is fused
#       into one rounding, on any target ISA and in compile-time folding.
#       Hard constraint 3 (one waveform on every supported platform) needs
#       it: GCC's C++ default is -ffp-contract=fast, which fuses across
#       statements once the target has FMA, and Clang's default is
#       -ffp-contract=on, which fuses within one expression and folds
#       llvm.fmuladd as a fused operation at compile time. On baseline
#       x86-64 neither emits an FMA instruction at run time, so the flag
#       changes no run-time code there.
# MSVC needs no flag: from Visual Studio 2022 17.0,
#       /fp:precise (its default) generates no contractions unless
#       /fp:contract is given; earlier versions could
#       (https://learn.microsoft.com/en-us/cpp/build/reference/fp-specify-floating-point-behavior).
#       GCC and Clang also build with -fcx-fortran-rules: a product of two
#       std::complex<double> compiles to (ac - bd) + j (ad + bc) with no call
#       to the C library's NaN recovery (__muldc3, C99 Annex G), whose
#       presence and rule differ between libraries, and a quotient to the
#       compiler's own scaled division instead of __divdc3. For finite
#       operands the product is the formula every C++ library uses, so its
#       bits do not move; Dommel's own quotients use util::divide.
#
# Optimisation is left to CMAKE_BUILD_TYPE. There is deliberately no
# -ffast-math: an EMT solver's results must not depend on the instruction set
# it was compiled for, and reproducibility is a project requirement.

function(dommel_apply_floating_point_policy)
    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang" AND NOT MSVC)
        add_compile_options(-ffp-contract=off)
        include(CheckCXXCompilerFlag)
        check_cxx_compiler_flag(-fcx-fortran-rules DOMMEL_HAS_CX_FORTRAN_RULES)
        if(NOT DOMMEL_HAS_CX_FORTRAN_RULES)
            message(FATAL_ERROR "dommel: the compiler does not accept -fcx-fortran-rules, which "
                                "the floating-point policy needs (it makes complex multiplication and division follow the Fortran rules)")
        endif()
        add_compile_options(-fcx-fortran-rules)
        if(CMAKE_CXX_COMPILER_ID MATCHES "Clang")
            # Clang 18 warns "overriding '' option with '-fcx-fortran-rules'" when the
            # flag stands alone (nothing is overridden), and -Werror makes that fatal.
            add_compile_options(-Wno-overriding-option)
        endif()
    endif()
endfunction()

function(dommel_apply_thread_sanitizer)
    if(NOT DOMMEL_TSAN)
        return()
    endif()
    if(DOMMEL_SANITIZE)
        message(FATAL_ERROR "DOMMEL_TSAN and DOMMEL_SANITIZE are mutually exclusive")
    endif()
    if(NOT CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang" OR MSVC)
        message(FATAL_ERROR "DOMMEL_TSAN needs GCC or Clang; ${CMAKE_CXX_COMPILER_ID} is not supported")
    endif()
    set(_tsan -fsanitize=thread -fno-omit-frame-pointer)
    add_compile_options(${_tsan} -g)
    add_link_options(${_tsan})
    message(STATUS "dommel: ThreadSanitizer enabled")
endfunction()

function(dommel_apply_sanitizers)
    if(NOT DOMMEL_SANITIZE)
        return()
    endif()

    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang" AND NOT MSVC)
        set(_san
            -fsanitize=address,undefined
            -fno-sanitize-recover=all
            -fno-omit-frame-pointer
        )
        add_compile_options(${_san} -g)
        add_link_options(${_san})
        message(STATUS "dommel: ASan + UBSan enabled")
    elseif(MSVC)
        # MSVC ships AddressSanitizer only; there is no UBSan.
        add_compile_options(/fsanitize=address /Zi)
        message(STATUS "dommel: MSVC has no UBSan; DOMMEL_SANITIZE enables ASan only")
    else()
        message(WARNING "DOMMEL_SANITIZE is not supported for ${CMAKE_CXX_COMPILER_ID}; ignored")
    endif()
endfunction()

function(dommel_target_warnings target)
    if(MSVC)
        target_compile_options(${target} PRIVATE
            /W4
            /permissive-
            /utf-8
            # dommel_tests (one executable for every TEST()) exceeds the COFF
            # object format's section-count limit in a Debug build (more
            # sections per debug-info-heavy TU than Release); found on CI's
            # Windows Debug job.
            /bigobj
        )
        if(DOMMEL_WERROR)
            target_compile_options(${target} PRIVATE /WX)
        endif()
    elseif(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        target_compile_options(${target} PRIVATE
            -Wall
            -Wextra
            -Wpedantic
            -Wshadow
            -Wconversion
            -Wsign-conversion
            -Wold-style-cast
            -Wnon-virtual-dtor
            -Woverloaded-virtual
            -Wdouble-promotion
            -Wnull-dereference
            -Wimplicit-fallthrough
            # GCC 14 (CI's pinned Linux compiler) at -O3 has a reproducible
            # -Wnull-dereference false positive on std::vector<T>::resize()
            # for several non-scalar element types. It was found at two
            # unrelated call sites, src/pf/newton.cpp and a test helper
            # header, both only in Release: GCC inlines resize ->
            # _M_default_append -> __uninitialized_default_n_a ->
            # std::_Construct several frames deep and flags the placement-new
            # as a possible null dereference on a buffer that is never null
            # on this path.
            # There are 30+ other resize() call sites in this codebase and
            # no GCC 14 was at hand to check each one, so disabling the
            # check per call site does not scale; it is disabled
            # here for GCC's optimised configs, where the false positive
            # has been reproduced. GCC Debug keeps the flag, but the GCC
            # manual ("Warning Options") says -Wnull-dereference "is only
            # active when -fdelete-null-pointer-checks is active, which is
            # enabled by optimizations in most targets", so it has no effect
            # at -O0: on GCC the check is effectively off in every config.
            # Every Clang config keeps it and runs it.
            $<$<AND:$<CXX_COMPILER_ID:GNU>,$<CONFIG:Release,RelWithDebInfo,MinSizeRel>>:-Wno-null-dereference>
        )
        if(DOMMEL_WERROR)
            target_compile_options(${target} PRIVATE -Werror)
        endif()
    endif()
endfunction()
