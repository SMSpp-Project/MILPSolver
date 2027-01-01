# --------------------------------------------------------------------------- #
#    CMake file for MILPSolver/test                                           #
#                                                                             #
#    In this file we define the unit tests for this library.                  #
#    Tests that should be supported by ctest executable must be added         #
#    with the add_test() command.                                             #
#                                                                             #
#                                Donato Meoli                                 #
#                         Dipartimento di Informatica                         #
#                             Universita' di Pisa                             #
# --------------------------------------------------------------------------- #

# The classes of the modules register themselves in the factories from
# static objects, which nothing here names: a shared library is kept by
# what its module asks of the linker, while an archive has to be taken
# whole [see SMSppModule.cmake of SMS++].
smspp_keep_modules()

# Utility: build a test executable linked against MILPSolver, copying the
# runtime DLLs next to it on Windows.
function(add_milp_test target_name source)
    add_executable(${target_name} ${source})
    target_link_libraries(${target_name} PRIVATE SMS++::MILPSolver)

    smspp_copy_runtime(${target_name})
endfunction()

# Utility: register a batch file as a ctest driving the given executable.
function(add_batch_test exe batch)
    add_test(NAME ${exe}/${batch}
             COMMAND ${SMSpp_BASH}
                     "${CMAKE_CURRENT_SOURCE_DIR}/${batch}"
                     "$<TARGET_FILE:${exe}>"
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
endfunction()

# ----- test_cuts ----------------------------------------------------------- #

add_milp_test(test_cuts test_cuts.cpp)
add_batch_test(test_cuts batch-cuts)

# ----- test_batch_fix ------------------------------------------------------ #

add_milp_test(test_batch_fix test_batch_fix.cpp)
add_test(NAME test_batch_fix
         COMMAND test_batch_fix
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

# ----- test_dual ----------------------------------------------------------- #

add_milp_test(test_dual test_dual.cpp)
add_test(NAME test_dual
         COMMAND test_dual
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

# ----- test_quad_modify ---------------------------------------------------- #

add_milp_test(test_quad_modify test_quad_modify.cpp)
add_test(NAME test_quad_modify
         COMMAND test_quad_modify
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

# ----- test_quad_row_modify ------------------------------------------------ #

add_milp_test(test_quad_row_modify test_quad_row_modify.cpp)
add_test(NAME test_quad_row_modify
         COMMAND test_quad_row_modify
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

# ----- test_qp ------------------------------------------------------------- #

add_milp_test(test_qp test_qp.cpp)
add_test(NAME test_qp
         COMMAND test_qp
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

# ----- test_farkas --------------------------------------------------------- #

add_milp_test(test_farkas test_farkas.cpp)
add_test(NAME test_farkas
         COMMAND test_farkas
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

# ----- test_cone ----------------------------------------------------------- #

add_milp_test(test_cone test_cone.cpp)
add_test(NAME test_cone
         COMMAND test_cone
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

# ----- test_groups --------------------------------------------------------- #

add_milp_test(test_groups test_groups.cpp)
add_test(NAME test_groups
         COMMAND test_groups
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

# ----- test_variable_op ---------------------------------------------------- #

add_milp_test(test_variable_op test_variable_op.cpp)
add_test(NAME test_variable_op
         COMMAND test_variable_op
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

# ----- test_reduced_costs -------------------------------------------------- #

add_milp_test(test_reduced_costs test_reduced_costs.cpp)
add_test(NAME test_reduced_costs
         COMMAND test_reduced_costs
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

# ----- test_stopped_bounds ------------------------------------------------- #

add_milp_test(test_stopped_bounds test_stopped_bounds.cpp)
add_test(NAME test_stopped_bounds
         COMMAND test_stopped_bounds
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

# ----- test_safe_bound_rc -------------------------------------------------- #

add_milp_test(test_safe_bound_rc test_safe_bound_rc.cpp)
add_test(NAME test_safe_bound_rc
         COMMAND test_safe_bound_rc
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

# ----- test_low_precision -------------------------------------------------- #

add_milp_test(test_low_precision test_low_precision.cpp)
add_test(NAME test_low_precision
         COMMAND test_low_precision
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

# ----- test_objective_sum -------------------------------------------------- #

add_milp_test(test_objective_sum test_objective_sum.cpp)
add_test(NAME test_objective_sum
         COMMAND test_objective_sum
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

# ----- test_outside_vars --------------------------------------------------- #

add_milp_test(test_outside_vars test_outside_vars.cpp)
add_test(NAME test_outside_vars
         COMMAND test_outside_vars
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

# ----- test_foreign_bounds ------------------------------------------------- #

add_milp_test(test_foreign_bounds test_foreign_bounds.cpp)
add_test(NAME test_foreign_bounds
         COMMAND test_foreign_bounds
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

# ----- test_foreign_branching ---------------------------------------------- #

add_milp_test(test_foreign_branching test_foreign_branching.cpp)
add_test(NAME test_foreign_branching
         COMMAND test_foreign_branching
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

# ----- test_shared_objective ----------------------------------------------- #

add_milp_test(test_shared_objective test_shared_objective.cpp)
add_test(NAME test_shared_objective
         COMMAND test_shared_objective
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

# ----- test_free_rows ------------------------------------------------------ #

add_milp_test(test_free_rows test_free_rows.cpp)
add_test(NAME test_free_rows
         COMMAND test_free_rows
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

# ----- test_ipm_free_rows -------------------------------------------------- #

add_milp_test(test_ipm_free_rows test_ipm_free_rows.cpp)
add_test(NAME test_ipm_free_rows
         COMMAND test_ipm_free_rows
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

# ----- test_ipm_fallback --------------------------------------------------- #

add_milp_test(test_ipm_fallback test_ipm_fallback.cpp)
add_test(NAME test_ipm_fallback
         COMMAND test_ipm_fallback
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

# ----- test_cutoff_status -------------------------------------------------- #

add_milp_test(test_cutoff_status test_cutoff_status.cpp)
add_test(NAME test_cutoff_status
         COMMAND test_cutoff_status
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

# ----- test_value_estimate ------------------------------------------------- #

add_milp_test(test_value_estimate test_value_estimate.cpp)
add_test(NAME test_value_estimate
         COMMAND test_value_estimate
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

# ----- test_rounding ------------------------------------------------------- #

add_milp_test(test_rounding test_rounding.cpp)
add_test(NAME test_rounding
         COMMAND test_rounding
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

# ----- test_certificate ---------------------------------------------------- #

add_milp_test(test_certificate test_certificate.cpp)
add_test(NAME test_certificate
         COMMAND test_certificate
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

# ----- test_pump_time ------------------------------------------------------ #

add_milp_test(test_pump_time test_pump_time.cpp)
add_test(NAME test_pump_time
         COMMAND test_pump_time
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

# ----- test_free_workspace ------------------------------------------------- #

add_milp_test(test_free_workspace test_free_workspace.cpp)
add_test(NAME test_free_workspace
         COMMAND test_free_workspace
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

# ----- test_daqp_reuse ----------------------------------------------------- #

add_milp_test(test_daqp_reuse test_daqp_reuse.cpp)
add_test(NAME test_daqp_reuse
         COMMAND test_daqp_reuse
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

# ----- test_partial_solution ----------------------------------------------- #

add_milp_test(test_partial_solution test_partial_solution.cpp)
add_test(NAME test_partial_solution
         COMMAND test_partial_solution
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

# ----- test_qcp_dual ------------------------------------------------------- #

add_milp_test(test_qcp_dual test_qcp_dual.cpp)
add_test(NAME test_qcp_dual
         COMMAND test_qcp_dual
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

# ----- test_fail_feas ------------------------------------------------------ #

add_milp_test(test_fail_feas test_fail_feas.cpp)
add_test(NAME test_fail_feas
         COMMAND test_fail_feas
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

# ----- test_infeasible_lp -------------------------------------------------- #

add_milp_test(test_infeasible_lp test_infeasible_lp.cpp)
add_test(NAME test_infeasible_lp
         COMMAND test_infeasible_lp
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

# ----- test_optimal_infeasible --------------------------------------------- #

add_milp_test(test_optimal_infeasible test_optimal_infeasible.cpp)
add_test(NAME test_optimal_infeasible
         COMMAND test_optimal_infeasible
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

# ----- test_dynamic -------------------------------------------------------- #

add_milp_test(test_dynamic test_dynamic.cpp)
add_batch_test(test_dynamic batch-dynamic)
add_batch_test(test_dynamic batch-dynamic-L)

# ----- test_dynamic_bounds ------------------------------------------------- #

add_milp_test(test_dynamic_bounds test_dynamic_bounds.cpp)
add_test(NAME test_dynamic_bounds
         COMMAND test_dynamic_bounds
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

# ----- test_dynamic_rsv ---------------------------------------------------- #

# test_dynamic with a HiGHSMILPSolver that keeps columns and rows of its own,
# against HiGHSMILPSolver [see LPPar-dynamic-rsv.txt]: it derives from the
# class, whose plugin it links with the shared libraries.
if (MILPSolver_USE_HiGHS)
    add_milp_test(test_dynamic_rsv test_dynamic.cpp)
    target_compile_definitions(test_dynamic_rsv PRIVATE
                               MILPSolver_TEST_RESERVED=1)
    if (TARGET SMS++::HiGHSMILPSolver)
        target_link_libraries(test_dynamic_rsv PRIVATE
                              SMS++::HiGHSMILPSolver)
    endif ()
    add_batch_test(test_dynamic_rsv batch-dynamic)
endif ()

# ----- test_check_lock ----------------------------------------------------- #

# The lock of the Block while HiGHSMILPSolver solves a continuous QP, whose
# solution compute() may check: it derives from the class, whose plugin it
# links with the shared libraries.
if (MILPSolver_USE_HiGHS)
    add_milp_test(test_check_lock test_check_lock.cpp)
    if (TARGET SMS++::HiGHSMILPSolver)
        target_link_libraries(test_check_lock PRIVATE
                              SMS++::HiGHSMILPSolver)
    endif ()
    add_test(NAME test_check_lock
             COMMAND test_check_lock
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
endif ()

# ----- test_highs_hipo ----------------------------------------------------- #

# HiPO, the interior point of HiGHS, is there when "solver hipo" asks for it
# [see test_highs_hipo.cpp]: it calls HiGHS alone.
if (MILPSolver_USE_HiGHS)
    add_executable(test_highs_hipo test_highs_hipo.cpp)
    target_compile_features(test_highs_hipo PRIVATE cxx_std_20)
    target_link_libraries(test_highs_hipo PRIVATE HiGHS::HiGHS)
    smspp_copy_runtime(test_highs_hipo)
    add_test(NAME test_highs_hipo COMMAND test_highs_hipo)
endif ()

# ----- test_reserved ------------------------------------------------------- #

add_milp_test(test_reserved test_reserved.cpp)
add_test(NAME test_reserved
         COMMAND test_reserved
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

# ----- test_certify_basis -------------------------------------------------- #

add_milp_test(test_certify_basis test_certify_basis.cpp)
add_test(NAME test_certify_basis
         COMMAND test_certify_basis
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

# ----- test_lock_params ---------------------------------------------------- #

add_milp_test(test_lock_params test_lock_params.cpp)
add_test(NAME test_lock_params
         COMMAND test_lock_params
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

# ----- test_thread_limit --------------------------------------------------- #

# The limits on the threads and on the address space of a process are set
# by setrlimit() of <sys/resource.h> [see test_thread_limit.cpp], which
# Windows does not have, MSYS2 included.
include(CheckIncludeFileCXX)
check_include_file_cxx(sys/resource.h MILPSolver_HAVE_SYS_RESOURCE_H)
if (MILPSolver_HAVE_SYS_RESOURCE_H)
    add_milp_test(test_thread_limit test_thread_limit.cpp)
    add_test(NAME test_thread_limit
             COMMAND test_thread_limit
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
endif ()

# ----- test_lazy_dynamic --------------------------------------------------- #

add_milp_test(test_lazy_dynamic test_lazy_dynamic.cpp)
add_test(NAME test_lazy_dynamic
         COMMAND test_lazy_dynamic
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

# ----- test_cpx_api -------------------------------------------------------- #

# The lists of CPXMILPSolverAPI.h against the header of CPLEX, where it is
# installed: the test is its build [see test_cpx_api.cpp].
if (MILPSolver_USE_CPLEX AND NOT TARGET CPLEX::Cplex)
    find_package(CPLEX 12.8.0 QUIET)
endif ()
if (TARGET CPLEX::Cplex)
    add_executable(test_cpx_api test_cpx_api.cpp)
    target_compile_features(test_cpx_api PRIVATE cxx_std_20)
    target_include_directories(test_cpx_api PRIVATE
            ${CMAKE_CURRENT_SOURCE_DIR}/../include
            $<TARGET_PROPERTY:CPLEX::Cplex,INTERFACE_INCLUDE_DIRECTORIES>)
    target_compile_definitions(test_cpx_api PRIVATE
            $<TARGET_PROPERTY:CPLEX::Cplex,INTERFACE_COMPILE_DEFINITIONS>)
    add_test(NAME test_cpx_api COMMAND test_cpx_api)
endif ()

# ----- test_cpx_runtime ---------------------------------------------------- #

if (MILPSolver_USE_CPLEX AND MILPSolver_CPLEX_RUNTIME)
    add_milp_test(test_cpx_runtime test_cpx_runtime.cpp)
    add_test(NAME test_cpx_runtime
             COMMAND test_cpx_runtime
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
endif ()

# ----- test_grb_api -------------------------------------------------------- #

# The lists of GRBMILPSolverAPI.h against the header of Gurobi, where it is
# installed: the test is its build [see test_grb_api.cpp].
if (MILPSolver_USE_GUROBI AND NOT TARGET GUROBI::Gurobi)
    find_package(GUROBI 11.0.0 QUIET)
endif ()
if (TARGET GUROBI::Gurobi)
    add_executable(test_grb_api test_grb_api.cpp)
    target_compile_features(test_grb_api PRIVATE cxx_std_20)
    target_include_directories(test_grb_api PRIVATE
            ${CMAKE_CURRENT_SOURCE_DIR}/../include
            $<TARGET_PROPERTY:GUROBI::Gurobi,INTERFACE_INCLUDE_DIRECTORIES>)
    add_test(NAME test_grb_api COMMAND test_grb_api)
endif ()

# ----- test_grb_runtime ---------------------------------------------------- #

if (MILPSolver_USE_GUROBI AND MILPSolver_GUROBI_RUNTIME)
    add_milp_test(test_grb_runtime test_grb_runtime.cpp)
    add_test(NAME test_grb_runtime
             COMMAND test_grb_runtime
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
endif ()

# ----- test_msk_license ---------------------------------------------------- #

# MOSEKMILPSolver with no license: MOSEKLM_LICENSE_FILE is given a file that
# does not exist [see test_msk_license.cpp]
add_milp_test(test_msk_license test_msk_license.cpp)
add_test(NAME test_msk_license
         COMMAND test_msk_license
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
set_tests_properties(test_msk_license PROPERTIES ENVIRONMENT
        "MOSEKLM_LICENSE_FILE=${CMAKE_CURRENT_BINARY_DIR}/no-mosek.lic")

# ----- test_pips_threads -------------------------------------------------- #

# The OpenMP threads that PIPSMILPSolver gives back to the calling thread,
# which the test reads by the runtime of OpenMP [see test_pips_threads.cpp].
if (MILPSolver_USE_PIPS)
    find_package(OpenMP QUIET COMPONENTS CXX)
endif ()
if (MILPSolver_USE_PIPS AND TARGET OpenMP::OpenMP_CXX)
    add_milp_test(test_pips_threads test_pips_threads.cpp)
    target_link_libraries(test_pips_threads PRIVATE OpenMP::OpenMP_CXX)
    add_test(NAME test_pips_threads
             COMMAND test_pips_threads
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
endif ()

# ----- labels and the status of a test that has nothing to do -------------- #

# The label lets the module CI select exactly the tests exercising this module
# with `ctest -L <module>` (see tests/cmake/TestLabels.cmake in the umbrella
# for the system-tests counterpart): without it these tests are built and
# never run.
#
# A test whose configuration names more :MILPSolver than this build has gives
# up with 77 rather than failing [see keep_available_Solvers() of
# test_common.h], which is what a machine without CPLEX does to test_dynamic,
# and ctest reads that status as "skipped".
get_property(_tests DIRECTORY PROPERTY TESTS)
set_tests_properties(${_tests} PROPERTIES LABELS "${modName}"
                                          SKIP_RETURN_CODE 77)

# --------------------------------------------------------------------------- #
