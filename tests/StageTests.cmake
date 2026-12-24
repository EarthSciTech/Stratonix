# Tests added stage by stage.
stx_test(test_engines stratonix_package)
add_executable(test_regression unit/test_regression.cpp)
target_link_libraries(test_regression PRIVATE stratonix_package)
add_test(NAME regression_prototype COMMAND test_regression)
set_tests_properties(regression_prototype PROPERTIES SKIP_RETURN_CODE 77)
stx_test(test_repr stratonix_package)
stx_test(test_parity stratonix_package)
stx_test(test_figures stratonix_package)
stx_test(test_export stratonix_package)
stx_test(test_interop stratonix_package)
stx_test(test_package stratonix_package stx::zlib)
stx_test(test_implicit stratonix_package)
stx_test(test_sheet stratonix_package)
# Stage 2A analytical tests (STX-TN-05), written before the features (Prompt 15) and made to pass
# by Prompts 16 to 18.
stx_test(test_v2_curved stratonix_package)
stx_test(test_v2_interaction stratonix_package)
stx_test(test_v2_movement stratonix_package)
stx_test(test_v2_folding stratonix_package)
stx_test(test_v2_strat stratonix_package)
stx_test(test_v2_salt stratonix_package)
stx_test(test_v2_history stratonix_package)
stx_test(test_v2_faultrock stratonix_package)
# Stage 3A analytical tests (STX-TN-11), written before the features (Prompt 34), passing since
# Prompt 36.
stx_test(test_v3_data stratonix_package)
set_tests_properties(test_v3_data PROPERTIES TIMEOUT 5400)
# Stage 3B analytical tests (STX-TN-12), written before the features (Prompt 37) and made to pass
# by Prompts 38 and 39 (all passing since Prompt 39).
stx_test(test_v3_grids stratonix_package)
set_tests_properties(test_v3_grids PROPERTIES TIMEOUT 3600)
if(STRATONIX_WITH_FESAPI)
  target_compile_definitions(test_v3_grids PRIVATE STRATONIX_HAVE_FESAPI=1)
endif()
# Stage 3C analytical tests (STX-TN-13), written before the features (Prompt 40) and made to pass
# by Prompt 41 (all passing since Prompt 41).
stx_test(test_v3_uncertainty stratonix_package)
set_tests_properties(test_v3_uncertainty PROPERTIES TIMEOUT 3600)
# Stage 4A analytical tests (STX-TN-14), written before the features (Prompt 42) and made to pass
# by Prompts 43 to 47.
stx_test(test_v4_engine stratonix_package)
set_tests_properties(test_v4_engine PROPERTIES TIMEOUT 3600)
# Stage 4B analytical tests (STX-TN-15), written before the features (Prompt 48) and made to pass
# by Prompts 49 to 53.
stx_test(test_v4_geology stratonix_package)
set_tests_properties(test_v4_geology PROPERTIES TIMEOUT 3600)
# Stage 4C (STX-TN-16): written first; expected to fail until Prompts 55 to 57 build the features
stx_test(test_v4_data stratonix_package)
set_tests_properties(test_v4_data PROPERTIES TIMEOUT 1800)
# Stage 4D (STX-TN-17 section 9): written first (Prompt 58), built by Prompts 59 to 61
# Three entries so that ctest runs them side by side (debug and sanitizer builds take minutes on
# the simulations and builds): geostatistics and sensitivity, indicator simulation, builds.
stx_test(test_v4_scale stratonix_package)
set_tests_properties(test_v4_scale PROPERTIES DISABLED TRUE)  # the three entries below run every case
add_test(NAME test_v4_scale_geostat COMMAND test_v4_scale "S1 |S2 |S3 |S4 |S6 |S7 |S8 |S9 |S10 ")
add_test(NAME test_v4_scale_sis COMMAND test_v4_scale "S5 ")
add_test(NAME test_v4_scale_builds COMMAND test_v4_scale "S11 |S12 |S13 ")
set_tests_properties(test_v4_scale_geostat test_v4_scale_sis test_v4_scale_builds PROPERTIES TIMEOUT 3600)
# Stage 4A: the fold-frame command on a sine fold (axis 000, wavelength 4 km)
add_test(NAME cli_fold_frame COMMAND ${CMAKE_COMMAND} -DEXE=$<TARGET_FILE:stratonix> -DOUT=${STX_TEST_TMP}/cli_fold_frame.json
         "-DARGS=fold-frame;${CMAKE_CURRENT_SOURCE_DIR}/data/fold_bedding.csv" -P ${CMAKE_CURRENT_SOURCE_DIR}/RunCmd.cmake)
# Stage 4A benchmark: 1 000 000 points within 600 s and 4 GB (release builds; others skip),
# passing since Prompt 43.
stx_test(bench_v4_discrete stratonix_package)
set_tests_properties(bench_v4_discrete PROPERTIES SKIP_RETURN_CODE 77 TIMEOUT 1200)
if(STRATONIX_SANITIZE)
  target_compile_definitions(bench_v4_discrete PRIVATE STX_SANITIZE=1)
endif()
# Stage 3A benchmark: 100 000 points within 300 s (release builds; others skip with code 77).
stx_test(bench_implicit_100k stratonix_package)
set_tests_properties(bench_implicit_100k PROPERTIES SKIP_RETURN_CODE 77 TIMEOUT 900)
if(STRATONIX_SANITIZE)
  target_compile_definitions(bench_implicit_100k PRIVATE STX_SANITIZE=1)
endif()
# Independent check of the figure files (Python: Pillow, tifffile, python-pptx); skipped if absent.
find_package(Python3 COMPONENTS Interpreter QUIET)
if(Python3_Interpreter_FOUND)
  add_test(NAME figures_independent_check
           COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/check_figures.py ${STX_TEST_TMP}/figures_synthetic/figures)
  set_tests_properties(figures_independent_check PROPERTIES DEPENDS test_figures SKIP_RETURN_CODE 77)
endif()
# I-034: the RESQML schemas travel to CI in repository secrets; the packing must rebuild an
# equivalent schema set (self-test on a made-up package; skipped without lxml)
if(Python3_Interpreter_FOUND)
  add_test(NAME resqml_xsd_secrets
           COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/check_resqml_xsd_secrets.py)
  set_tests_properties(resqml_xsd_secrets PROPERTIES SKIP_RETURN_CODE 77)
endif()
if(Python3_Interpreter_FOUND)
  add_test(NAME petrel_set_independent_check
           COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/check_petrel_set.py ${STX_TEST_TMP}/export_petrel_a)
  set_tests_properties(petrel_set_independent_check PROPERTIES DEPENDS test_export SKIP_RETURN_CODE 77)
endif()
if(Python3_Interpreter_FOUND)
  add_test(NAME neutral_set_independent_check
           COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/check_neutral_set.py ${STX_TEST_TMP}/export_interop)
  set_tests_properties(neutral_set_independent_check PROPERTIES DEPENDS test_interop SKIP_RETURN_CODE 77)
endif()
# Stage 3B: the GRDECL of the gridded examples read back by an independent reader (test tool).
if(Python3_Interpreter_FOUND)
  foreach(ex fault_system_relay_splay rift_inversion_history salt_sheet_drape saucer_sill_forced_fold injectite_complex polygonal_faults)
    add_test(NAME grdecl_independent_${ex}
             COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/read_grdecl.py ${STX_TEST_TMP}/cli_build_${ex})
    set_tests_properties(grdecl_independent_${ex} PROPERTIES DEPENDS cli_build_${ex} SKIP_RETURN_CODE 77)
  endforeach()
endif()
# Stage 3C: the 200-member ensemble of the fault-system example, every member's checks recorded,
# and the sensitivity ranking of the analytical case (optimised builds only: 208 model builds).
if(Python3_Interpreter_FOUND AND NOT STRATONIX_SANITIZE AND (CMAKE_BUILD_TYPE STREQUAL "Release" OR CMAKE_BUILD_TYPE STREQUAL "RelWithDebInfo"))
  add_test(NAME cli_ensemble_fault_system COMMAND ${CMAKE_COMMAND} -DEXE=$<TARGET_FILE:stratonix> -DOUT=${STX_TEST_TMP}/cli_ensemble_fault_system
           "-DARGS=ensemble;${PROJECT_SOURCE_DIR}/examples/fault_system_uncertainty.yaml;--no-figures" -P ${CMAKE_CURRENT_SOURCE_DIR}/RunCmd.cmake)
  set_tests_properties(cli_ensemble_fault_system PROPERTIES TIMEOUT 3600)
  add_test(NAME ensemble_ranking_fault_system
           COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/check_ensemble.py ${STX_TEST_TMP}/cli_ensemble_fault_system 200 20261115)
  set_tests_properties(ensemble_ranking_fault_system PROPERTIES DEPENDS cli_ensemble_fault_system)
  # Stage 4C: pick and velocity uncertainty carried into depth, its variance reported separately
  add_test(NAME cli_ensemble_time_depth COMMAND ${CMAKE_COMMAND} -DEXE=$<TARGET_FILE:stratonix> -DOUT=${STX_TEST_TMP}/cli_ensemble_time_depth
           "-DARGS=ensemble;${PROJECT_SOURCE_DIR}/examples/time_depth_uncertainty.yaml;--no-figures" -P ${CMAKE_CURRENT_SOURCE_DIR}/RunCmd.cmake)
  add_test(NAME ensemble_variance_split_time_depth
           COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/check_variance_split.py ${STX_TEST_TMP}/cli_ensemble_time_depth)
  set_tests_properties(ensemble_variance_split_time_depth PROPERTIES DEPENDS cli_ensemble_time_depth)
  # Release 2026.5: the Monte Carlo ensemble of the multi-well 1D MEM (40 members)
  add_test(NAME cli_ensemble_mem_multiwell COMMAND ${CMAKE_COMMAND} -DEXE=$<TARGET_FILE:stratonix> -DOUT=${STX_TEST_TMP}/cli_ensemble_mem_multiwell
           "-DARGS=ensemble;${PROJECT_SOURCE_DIR}/examples/mem_multiwell.yaml;--no-figures" -P ${CMAKE_CURRENT_SOURCE_DIR}/RunCmd.cmake)
  set_tests_properties(cli_ensemble_mem_multiwell PROPERTIES TIMEOUT 3600)
  add_test(NAME ensemble_mem_multiwell
           COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/check_mem_ensemble.py ${STX_TEST_TMP}/cli_ensemble_mem_multiwell 40 20261128)
  set_tests_properties(ensemble_mem_multiwell PROPERTIES DEPENDS cli_ensemble_mem_multiwell)
  # Stage 4D: first-order and total-effect indices of a Saltelli design (320 builds)
  add_test(NAME cli_ensemble_sensitivity COMMAND ${CMAKE_COMMAND} -DEXE=$<TARGET_FILE:stratonix> -DOUT=${STX_TEST_TMP}/cli_ensemble_sensitivity
           "-DARGS=ensemble;${PROJECT_SOURCE_DIR}/examples/sensitivity_one_fault.yaml;--no-figures" -P ${CMAKE_CURRENT_SOURCE_DIR}/RunCmd.cmake)
  set_tests_properties(cli_ensemble_sensitivity PROPERTIES TIMEOUT 1800)
  add_test(NAME ensemble_total_effects COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/check_total_effects.py ${STX_TEST_TMP}/cli_ensemble_sensitivity)
  set_tests_properties(ensemble_total_effects PROPERTIES DEPENDS cli_ensemble_sensitivity)
endif()
# Release 2026.5 (STX-TN-18 section 15): the 1D mechanical earth model.
stx_test(test_v5_mem stratonix_package)
set_tests_properties(test_v5_mem PROPERTIES TIMEOUT 1800)
stx_test(test_v6_fluids stratonix_package)
stx_test(test_v6_mix stratonix_package)
stx_test(test_v6_geos stratonix_package)
set_tests_properties(test_v6_geos PROPERTIES TIMEOUT 3600)
# Geomechanics (STX-TN-19 section 10), written before the features (part GM-0). One entry per test,
# so that every part of section 13 turns on its own. A test whose part is not built yet passes only
# when it stops with the stated reason: "not implemented until part GM-n"; the part that builds the
# feature removes the entry's part number.
stx_test(test_v5_gm_map stratonix_core)
stx_test(test_v5_gm stratonix_package)
stx_test(test_v5_gm_mesh stratonix_package)
stx_test(test_v5_gm_simulate stratonix_package)
set_tests_properties(test_v5_gm test_v5_gm_mesh test_v5_gm_simulate PROPERTIES DISABLED TRUE)  # the entries below run every case
function(stx_gm_test exe name case part)
  add_test(NAME ${name} COMMAND ${exe} "${case}")
  set_tests_properties(${name} PROPERTIES TIMEOUT 3600)
  if(part)
    set_tests_properties(${name} PROPERTIES PASS_REGULAR_EXPRESSION "not implemented until part (${part}) ")
  endif()
endfunction()
stx_gm_test(test_v5_gm gm_description "D1 |D2 " "")
stx_gm_test(test_v5_gm gm_T1_1 "T1.1 " "")
stx_gm_test(test_v5_gm gm_T1_2 "T1.2 " "")
stx_gm_test(test_v5_gm gm_T1_3 "T1.3 " "")
stx_gm_test(test_v5_gm gm_T1_4 "T1.4 " "")
stx_gm_test(test_v5_gm gm_T1_5 "T1.5 " "")
stx_gm_test(test_v5_gm gm_T1_6 "T1.6 " "")
stx_gm_test(test_v5_gm gm_T2_1 "T2.1 " "")
stx_gm_test(test_v5_gm gm_T2_2_3 "T2.2 " "")
stx_gm_test(test_v5_gm gm_T2_4 "T2.4 " "")
stx_gm_test(test_v5_gm gm_T2_5 "T2.5 " "")
stx_gm_test(test_v5_gm gm_T2_6 "T2.6 " "")
stx_gm_test(test_v5_gm gm_T2_7 "T2.7 " "")
stx_gm_test(test_v5_gm gm_T3_1 "T3.1 " "")
stx_gm_test(test_v5_gm gm_T3_2 "T3.2 " "")
stx_gm_test(test_v5_gm gm_T3_3 "T3.3 " "")
stx_gm_test(test_v5_gm gm_T3_4 "T3.4 " "")
stx_gm_test(test_v5_gm gm_T4_1_2 "T4.1 " "")
stx_gm_test(test_v5_gm gm_T4_1_2_nonmatching "T4.1n " "")
stx_gm_test(test_v5_gm gm_T4_3 "T4.3 " "")
stx_gm_test(test_v5_gm gm_T4_3_nonmatching "T4.3n " "")
stx_gm_test(test_v5_gm gm_T4_options "T4.3s |T4.4 |T4.5 |T4.6 " "")
stx_gm_test(test_v5_gm gm_T4_7 "T4.7 " "")
stx_gm_test(test_v5_gm gm_T5_1 "T5.1 " "")
stx_gm_test(test_v5_gm gm_T5_2 "T5.2 " "")
stx_gm_test(test_v5_gm gm_T5_3 "T5.3 " "")
stx_gm_test(test_v5_gm gm_T5_4 "T5.4 " "")
stx_gm_test(test_v5_gm gm_T5_5 "T5.5 |T5.5b |T5.5c |T5.5d |T5.5e |T5.5f |T5.5g |T5.5h |T5.5i " "")
stx_gm_test(test_v5_gm gm_T5_6 "T5.6 |T5.6b |T5.6c " "")
stx_gm_test(test_v5_gm gm_T5_7 "T5.7 " "")
stx_gm_test(test_v5_gm gm_T5_7_more "T5.7b |T5.7c |T5.7d |T5.7e |T5.7f " "")
stx_gm_test(test_v5_gm_simulate gm_solvers "L1 |L2 |L3 |L4 " "")
stx_gm_test(test_v5_gm_simulate gm_simulate "S1 " "")
stx_gm_test(test_v5_gm_simulate gm_simulate_more "S2 |S3 |S4 |S5 " "")
stx_gm_test(test_v5_gm_simulate gm_initial_stress "I1 |I2 |I3 |I4 |I5 " "")
stx_gm_test(test_v5_gm_simulate gm_simulate_mechanics "S6 " "")
stx_gm_test(test_v5_gm_simulate gm_simulate_mechanics_more "S7 |S8 |S11 " "")
stx_gm_test(test_v5_gm_simulate gm_simulate_friction "S9 " "")
stx_gm_test(test_v5_gm_simulate gm_simulate_friction_more "S10 " "")
stx_gm_test(test_v5_gm_simulate gm_simulate_coupled "S12 " "")
stx_gm_test(test_v5_gm_simulate gm_simulate_coupled_friction "S13 " "")
stx_gm_test(test_v5_gm_simulate gm_simulate_cold_plastic "S14 " "")
stx_gm_test(test_v5_gm_simulate gm_simulate_plastic_heat_more "S15 |S16 " "")
stx_gm_test(test_v5_gm_simulate gm_simulate_rock_laws "S17 |S18 " "")
stx_gm_test(test_v5_gm_simulate gm_simulate_creep "S19 " "")
stx_gm_test(test_v5_gm_simulate gm_simulate_co2 "S20 |S21 " "")
stx_gm_test(test_v5_gm_simulate gm_simulate_co2_coupled "S22 " "")
stx_gm_test(test_v5_gm_simulate gm_simulate_gas "S23 " "")
stx_gm_test(test_v5_gm_simulate gm_simulate_gas_more "S24 |S25 " "")
stx_gm_test(test_v5_gm_simulate gm_restart "S26 " "")
stx_gm_test(test_v5_gm_simulate gm_restart_gas "S27 " "")
stx_gm_test(test_v5_gm_simulate gm_restart_more "S28 " "")
stx_gm_test(test_v5_gm_simulate gm_simulations_of_members "S29 " "")
stx_gm_test(test_v5_gm_mesh gm_M1 "M1 " "")
stx_gm_test(test_v5_gm_mesh gm_M2 "M2 " "")
stx_gm_test(test_v5_gm_mesh gm_M3 "M3 " "")
stx_gm_test(test_v5_gm_mesh gm_M9 "M9 " "")
stx_gm_test(test_v5_gm_mesh gm_M10 "M10 " "")
stx_gm_test(test_v5_gm_mesh gm_M11 "M11 " "")
stx_gm_test(test_v5_gm_mesh gm_M13 "M13 |M13a |M13b |M13c |M13d " "")
stx_gm_test(test_v5_gm_mesh gm_M5_M8 "M5 " "")
stx_gm_test(test_v5_gm_mesh gm_M5_auto "M5a " "")
stx_gm_test(test_v5_gm_mesh gm_M14 "M14 |M14a |M14b " "")
stx_gm_test(test_v5_gm_mesh gm_M15_duplex "M15 " "")
stx_gm_test(test_v5_gm_mesh gm_M15_flower "M15a " "")
stx_gm_test(test_v5_gm_mesh gm_M15_polygonal "M15b " "")
stx_gm_test(test_v5_gm_mesh gm_M6 "M6 " "")
stx_gm_test(test_v5_gm_mesh gm_M7 "M7 " "")
stx_gm_test(test_v5_gm_mesh gm_M12 "M12 |M12a |M12b |M12c " "")
stx_gm_test(test_v5_gm_mesh gm_M4_flow "M4f " "")
stx_gm_test(test_v5_gm_mesh gm_M4_stress "M4s " "")
stx_gm_test(test_v5_gm_mesh gm_M6_M7_flow "M6f " "")
stx_gm_test(test_v5_gm_mesh gm_M6_M7_stress "M6s " "")
stx_gm_test(test_v5_gm_mesh gm_M8_flow "M8f " "")
stx_gm_test(test_v5_gm_mesh gm_M8_stress "M8s " "")
# The example builds with every check passing (exit code 0).
add_test(NAME cli_build_example COMMAND ${CMAKE_COMMAND} -DEXE=$<TARGET_FILE:stratonix>
         -DDESC=${PROJECT_SOURCE_DIR}/examples/synthetic_fold_two_faults.yaml -DOUT=${STX_TEST_TMP}/cli_build_example
         -P ${CMAKE_CURRENT_SOURCE_DIR}/RunBuild.cmake)
# The worked examples of the user guide build with every check passing.
foreach(ex one_fault dome_blind_fault implicit_from_samples layered_faults_sheet listric_rollover fault_system_relay_splay thrust_repeated_section strike_slip_offset oblique_fault trishear_fold fault_bend_fold detachment_folds unconformity_onlap_pinchout growth_fault prograding_wedge salt_pillow_withdrawal salt_diapir_crestal_faults compaction_drape rift_inversion_history implicit_unconformity_from_samples implicit_relay_splay_from_samples implicit_detachment_folds_from_samples implicit_faults_series_from_data hybrid_fault_fold_conditioning fault_system_uncertainty salt_sheet_drape saucer_sill_forced_fold injectite_complex negative_flower thrust_duplex breached_relay growth_fault_decay polygonal_faults tangential_clinoforms channels_and_lobes restoration_and_backstripping basin_heat_pressure_fractures wells_logs_ages time_depth_conversion geostat_properties fault_following_grid mem_synthetic forge_58-32_mem mem_multiwell fault_stability_injection)
  add_test(NAME cli_build_${ex} COMMAND ${CMAKE_COMMAND} -DEXE=$<TARGET_FILE:stratonix>
           -DDESC=${PROJECT_SOURCE_DIR}/examples/${ex}.yaml -DOUT=${STX_TEST_TMP}/cli_build_${ex}
           -P ${CMAKE_CURRENT_SOURCE_DIR}/RunBuild.cmake)
endforeach()
foreach(ex implicit_unconformity_from_samples implicit_relay_splay_from_samples implicit_detachment_folds_from_samples implicit_faults_series_from_data polygonal_faults)
  set_tests_properties(cli_build_${ex} PROPERTIES TIMEOUT 3600)
endforeach()
# Stage 4A: the Bayesian example (picks and gravity, 40 000 posterior evaluations; optimised builds only).
if(NOT STRATONIX_SANITIZE AND (CMAKE_BUILD_TYPE STREQUAL "Release" OR CMAKE_BUILD_TYPE STREQUAL "RelWithDebInfo"))
  add_test(NAME cli_build_bayesian_gravity_anticline COMMAND ${CMAKE_COMMAND} -DEXE=$<TARGET_FILE:stratonix>
           -DDESC=${PROJECT_SOURCE_DIR}/examples/bayesian_gravity_anticline.yaml -DOUT=${STX_TEST_TMP}/cli_build_bayesian_gravity_anticline
           -P ${CMAKE_CURRENT_SOURCE_DIR}/RunBuild.cmake)
  set_tests_properties(cli_build_bayesian_gravity_anticline PROPERTIES TIMEOUT 3600)
endif()
# Every v1 command works unchanged on a data-conditioned (implicit) model.
set(_imp ${PROJECT_SOURCE_DIR}/examples/implicit_from_samples.yaml)
add_test(NAME cli_implicit_section COMMAND ${CMAKE_COMMAND} -DEXE=$<TARGET_FILE:stratonix> -DOUT=${STX_TEST_TMP}/cli_implicit_section
         "-DARGS=section;${_imp};--line;500,500\;7500,5500" -P ${CMAKE_CURRENT_SOURCE_DIR}/RunCmd.cmake)
add_test(NAME cli_implicit_export COMMAND ${CMAKE_COMMAND} -DEXE=$<TARGET_FILE:stratonix> -DOUT=${STX_TEST_TMP}/cli_implicit_export
         "-DARGS=export;${_imp};--formats;petrel,vtk,csv,gempy" -P ${CMAKE_CURRENT_SOURCE_DIR}/RunCmd.cmake)
add_test(NAME cli_implicit_package COMMAND ${CMAKE_COMMAND} -DEXE=$<TARGET_FILE:stratonix> -DOUT=${STX_TEST_TMP}/cli_implicit_package
         "-DARGS=package;${_imp};--formats;petrel;--no-figures;--zip" -P ${CMAKE_CURRENT_SOURCE_DIR}/RunCmd.cmake)
add_test(NAME cli_implicit_suite COMMAND stratonix suite ${_imp})
# Stage 3A: the same commands on an implicit model with series and a fault whose throw comes from the data.
set(_imp3 ${PROJECT_SOURCE_DIR}/examples/implicit_faults_series_from_data.yaml)
add_test(NAME cli_implicit3_section COMMAND ${CMAKE_COMMAND} -DEXE=$<TARGET_FILE:stratonix> -DOUT=${STX_TEST_TMP}/cli_implicit3_section
         "-DARGS=section;${_imp3};--line;200,5000\;9800,5000" -P ${CMAKE_CURRENT_SOURCE_DIR}/RunCmd.cmake)
add_test(NAME cli_implicit3_export COMMAND ${CMAKE_COMMAND} -DEXE=$<TARGET_FILE:stratonix> -DOUT=${STX_TEST_TMP}/cli_implicit3_export
         "-DARGS=export;${_imp3};--formats;petrel,vtk,csv,gempy,loopstructural" -P ${CMAKE_CURRENT_SOURCE_DIR}/RunCmd.cmake)
set_tests_properties(cli_implicit3_section cli_implicit3_export PROPERTIES TIMEOUT 3600)
# LeakSanitizer: ignore process-lifetime caches of fontconfig/Cairo (see lsan.supp). Last, so it
# reaches every test defined above.
get_property(_stx_tests DIRECTORY PROPERTY TESTS)
set_tests_properties(${_stx_tests} PROPERTIES ENVIRONMENT "LSAN_OPTIONS=suppressions=${CMAKE_CURRENT_SOURCE_DIR}/lsan.supp")
