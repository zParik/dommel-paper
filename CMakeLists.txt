cmake_minimum_required(VERSION 3.21)
project(dommel
    VERSION 0.4.0
    DESCRIPTION "Open cyber-physical EMT simulation engine for inverter-dominated grids"
    LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# ==============================================================================
option(DOMMEL_WERROR      "Treat compiler warnings in Dommel's own targets as errors" ON)
option(DOMMEL_SANITIZE    "Build with AddressSanitizer + UndefinedBehaviorSanitizer (GCC/Clang)" OFF)
option(DOMMEL_TSAN        "Build with ThreadSanitizer (GCC/Clang; exclusive with DOMMEL_SANITIZE)" OFF)
option(DOMMEL_WITH_KLU         "Build SuiteSparse KLU as a sparse-solver backend" ON)
option(DOMMEL_BUILD_CLI        "Build the dommel command-line driver" ON)

list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")
include(DommelCompilerFlags)
# target so dependencies never see -Werror.
dommel_apply_sanitizers()
dommel_apply_thread_sanitizer()
# case gives the same bytes on every platform (cmake/DommelCompilerFlags.cmake).
dommel_apply_floating_point_policy()

# ==============================================================================
include(DommelDependencies)
find_package(Threads REQUIRED)

# The version string is generated from project(VERSION) so it cannot drift.
configure_file(
    ${CMAKE_CURRENT_SOURCE_DIR}/src/version_config.hpp.in
    ${CMAKE_CURRENT_BINARY_DIR}/generated/version_config.hpp
    @ONLY)

# ==============================================================================
add_library(dommel_ui STATIC
    src/ui/style.cpp
    src/ui/banner.cpp
    src/ui/help.cpp
    src/ui/csv_scan.cpp
    src/ui/chart.cpp
    src/ui/show.cpp
    src/ui/live.cpp
    src/ui/summary.cpp
    src/ui/deferred.cpp
    src/ui/tui_model.cpp
    src/ui/text.cpp
    src/ui/svg.cpp
    src/ui/run_table.cpp
    src/ui/run_dir.cpp
    src/ui/convert.cpp
    src/ui/figure.cpp
    src/ui/layout.cpp
    src/ui/diagram.cpp
    src/ui/report.cpp
    src/ui/plot.cpp
    src/ui/verdict.cpp
    src/ui/live_plots.cpp
    src/ui/fleet.cpp
    src/ui/protection.cpp
    src/ui/engine_notes.cpp
    src/ui/clipboard.cpp
    src/ui/batch.cpp
    src/ui/batch_run.cpp
)
target_link_libraries(dommel_ui PRIVATE tomlplusplus::tomlplusplus)
# not link the engine.
target_include_directories(dommel_ui PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/src
    ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_features(dommel_ui PUBLIC cxx_std_23)
dommel_target_warnings(dommel_ui)

add_library(dommel
    src/version.cpp
    src/io/netlist.cpp
    src/io/toml_netlist.cpp
    src/io/grid_case_toml.cpp
    src/io/perturbation_toml.cpp
    src/io/relay_toml.cpp
    src/io/gfl_toml.cpp
    src/io/specification_toml.cpp
    src/io/matpower.cpp
    src/io/psse_raw.cpp
    src/io/pipeline.cpp
    src/io/case_inventory.cpp
    src/io/replay_log.cpp
    src/io/rt_results.cpp
    src/io/rt_system.cpp
    src/io/memory_limit.cpp
    src/io/capped_file.cpp
    src/util/sha256.cpp
    src/util/arctangent.cpp
    src/util/elementary.cpp
    src/util/wall_clock.cpp
    src/util/worker_pool.cpp
    src/io/rt_shm.cpp
    src/io/rt_udp.cpp
    src/grid/case.cpp
    src/pf/newton.cpp
    src/pf/solve.cpp
    src/pf/controls.cpp
    src/pf/generation_share.cpp
    src/pf/case_state.cpp
    src/build/case_topology.cpp
    src/build/three_phase.cpp
    src/build/tile.cpp
    src/emt/waveform.cpp
    src/emt/complex_lu.cpp
    src/emt/loop_network.cpp
    src/emt/mode_count.cpp
    src/emt/mode_finder.cpp
    src/emt/pole_orders.cpp
    src/emt/refine_excitation.cpp
    src/emt/refine_policy.cpp
    src/emt/loop_mode.cpp
    src/emt/refine_prepare.cpp
    src/emt/refine_rectified.cpp
    src/emt/refine_sizing.cpp
    src/emt/refine_window.cpp
    src/emt/sparse_lu.cpp
    src/emt/sparse_lu_eigen.cpp
    src/emt/circuit.cpp
    src/emt/csc_pattern.cpp
    src/emt/steady_state.cpp
    src/emt/device.cpp
    src/emt/probe_spec.cpp
    src/devices/external_io.cpp
    src/devices/genrou.cpp
    src/devices/genrou_checks.cpp
    src/devices/genrou_controls.cpp
    src/devices/damper_certificate.cpp
    src/devices/nyquist_damper.cpp
    src/devices/nyquist_null.cpp
    src/devices/zip_load.cpp
    src/devices/wecc_chain.cpp
    src/devices/gfl_avg.cpp
    src/devices/wecc_ibr.cpp
    src/devices/wecc_ibr_certificate.cpp
    src/devices/passive_cover.cpp
    src/emt/elements/switch.cpp
    src/emt/elements/line.cpp
    src/emt/elements/transformer.cpp
    src/emt/elements/coupled_inductor.cpp
    src/emt/simulator.cpp
    src/rms/acceptance_floor.cpp
    src/rms/dense_lu.cpp
    src/rms/driving_point.cpp
    src/rms/network.cpp
    src/rms/newton.cpp
    src/rms/system.cpp
    src/rms/genrou_rms.cpp
    src/rms/stator_dc.cpp
    src/rms/switching_network.cpp
    src/rms/dc_network.cpp
    src/rms/wecc_ibr_rms.cpp
    src/rms/gfl_avg_rms.cpp
    src/rms/zip_load_rms.cpp
    src/rms/simulator.cpp
    src/result.cpp
    src/control/blocks.cpp
    src/control/sexs.cpp
    src/control/gast.cpp
    src/control/tgov1.cpp
    src/control/hygov.cpp
    src/control/ieeest.cpp
    src/control/wecc_blocks.cpp
    src/control/regc_a.cpp
    src/control/reec_b.cpp
    src/control/reec_paths.cpp
    src/control/reec_d.cpp
    src/control/repc_a.cpp
    src/control/pll.cpp
    src/control/wecc_checks.cpp
    src/control/wecc_jump.cpp
    src/control/wecc_liveness.cpp
    src/control/gfl_checks.cpp
    src/control/gfl_chain.cpp
    src/control/gfl_probe.cpp
    src/control/gfl_liveness.cpp
    src/cyber/params.cpp
    src/cyber/injector.cpp
    src/cyber/bank.cpp
    src/cyber/target.cpp
    src/compare/compare.cpp
    src/protection/element.cpp
    src/protection/params.cpp
    src/protection/relay.cpp
    src/protection/transducer.cpp
    src/protection/angle_trend.cpp
    src/stl/operators.cpp
    src/stl/specification.cpp
    src/stl/clearance.cpp
    src/stl/monitor.cpp
    src/stl/fidelity_trace.cpp
    src/rt/client.cpp
    src/rt/clock.cpp
    src/rt/config.cpp
    src/rt/frame.cpp
    src/rt/histogram.cpp
    src/rt/io_thread.cpp
    src/rt/latency.cpp
    src/rt/memory.cpp
    src/rt/paced_loop.cpp
    src/rt/pacer.cpp
    src/rt/report.cpp
    src/rt/session.cpp
    src/rt/sexs_service.cpp
    src/rt/stats.cpp
    src/rt/stop.cpp
    src/rt/thread.cpp
    src/rt/wait.cpp
    src/cli/cli.cpp
    src/cli/live_layout.cpp
    src/cli/run_realtime.cpp
    src/cli/rt_report.cpp
    src/cli/refine_report.cpp
    src/cli/stop_signals.cpp
    src/cli/ui_session.cpp
)
add_library(dommel::dommel ALIAS dommel)
target_link_libraries(dommel PRIVATE dommel_ui)

# the binary that produced them.
add_custom_target(dommel_git_info
    COMMAND ${CMAKE_COMMAND} -DSOURCE_DIR=${CMAKE_CURRENT_SOURCE_DIR}
            -DOUTPUT=${CMAKE_CURRENT_BINARY_DIR}/generated/git_info.hpp
            -P ${CMAKE_CURRENT_SOURCE_DIR}/cmake/DommelGitInfo.cmake
    BYPRODUCTS ${CMAKE_CURRENT_BINARY_DIR}/generated/git_info.hpp
    COMMENT "Recording the git commit for run manifests")
add_dependencies(dommel dommel_git_info)
# type per configuration as a definition.
foreach(_fact SANITIZE TSAN)
    set(DOMMEL_FACT_${_fact} "false")
    if(DOMMEL_${_fact})
        set(DOMMEL_FACT_${_fact} "true")
    endif()
endforeach()
set(DOMMEL_FACT_KLU "false")
set(DOMMEL_FACT_SUITESPARSE "unavailable")
if(DOMMEL_WITH_KLU)
    set(DOMMEL_FACT_KLU "true")
    set(DOMMEL_FACT_SUITESPARSE "${DOMMEL_SUITESPARSE_TAG}")
endif()
string(TOUPPER "${CMAKE_BUILD_TYPE}" _dommel_build_type_upper)
string(STRIP "${CMAKE_CXX_FLAGS} ${CMAKE_CXX_FLAGS_${_dommel_build_type_upper}}" DOMMEL_FACT_CXX_FLAGS)
string(REPLACE "\\" "\\\\" DOMMEL_FACT_CXX_FLAGS "${DOMMEL_FACT_CXX_FLAGS}")
string(REPLACE "\"" "\\\"" DOMMEL_FACT_CXX_FLAGS "${DOMMEL_FACT_CXX_FLAGS}")
configure_file(
    ${CMAKE_CURRENT_SOURCE_DIR}/src/build_facts_config.hpp.in
    ${CMAKE_CURRENT_BINARY_DIR}/generated/build_facts_config.hpp
    @ONLY)
set_source_files_properties(src/io/rt_results.cpp PROPERTIES COMPILE_DEFINITIONS
    "DOMMEL_BUILD_TYPE=\"$<CONFIG>\"")

target_include_directories(dommel
    PUBLIC
        ${CMAKE_CURRENT_SOURCE_DIR}/include
    PRIVATE
        ${CMAKE_CURRENT_BINARY_DIR}/generated
        ${CMAKE_CURRENT_SOURCE_DIR}/src
)
target_compile_features(dommel PUBLIC cxx_std_23)
target_link_libraries(dommel
    PUBLIC
        Eigen3::Eigen
        Threads::Threads
    PRIVATE
        tomlplusplus::tomlplusplus
)
# Winsock for the UDP transport (src/io/rt_udp.cpp).
if(WIN32)
    target_link_libraries(dommel PRIVATE ws2_32)
endif()
if(DOMMEL_WITH_KLU)
    target_sources(dommel PRIVATE src/emt/sparse_lu_klu.cpp src/emt/klu_fixed_solve.cpp)
    target_link_libraries(dommel PRIVATE SuiteSparse::KLU)
    target_compile_definitions(dommel PRIVATE DOMMEL_HAS_KLU=1)
endif()
dommel_target_warnings(dommel)

# ==============================================================================
if(DOMMEL_BUILD_CLI)
    add_library(dommel_tui STATIC
        src/ui/tui_view.cpp
        src/ui/tui_scene.cpp
        src/ui/attacks.cpp
        src/ui/batch_job.cpp
        src/ui/tui.cpp
        src/ui/plot_cmd.cpp
        src/ui/diagram_cmd.cpp
        src/ui/report_cmd.cpp
    )
    target_link_libraries(dommel_tui PUBLIC dommel_ui dommel::dommel
        ftxui::component ftxui::dom ftxui::screen)
    # so its include path does not reach this target.
    target_link_libraries(dommel_tui PRIVATE tomlplusplus::tomlplusplus)
    dommel_target_warnings(dommel_tui)
endif()

# ==============================================================================
if(DOMMEL_BUILD_CLI)
    add_executable(dommel_cli src/cli/main.cpp)
    # PDB gets its own name.
    set_target_properties(dommel_cli PROPERTIES OUTPUT_NAME dommel PDB_NAME dommel_cli)
    target_link_libraries(dommel_cli PRIVATE dommel::dommel dommel_tui)
    dommel_target_warnings(dommel_cli)
endif()
