##############################################################################
################################ makefile ####################################
##############################################################################
#                                                                            #
#   makefile of the MILPSolver tests                                         #
#                                                                            #
#                              Antonio Frangioni                             #
#                          Dipartimento di Informatica                       #
#                              Universita' di Pisa                           #
#                                                                            #
##############################################################################

# the executables built here
NAMES = test_batch_fix test_certificate test_cone test_cutoff_status \
	test_cuts test_daqp_reuse test_dual test_dynamic test_dynamic_bounds \
	test_fail_feas test_farkas test_foreign_bounds test_foreign_branching \
	test_free_rows test_free_workspace \
	test_groups test_infeasible_lp test_ipm_fallback test_lazy_dynamic \
	test_lock_params test_low_precision test_msk_license \
	test_ipm_free_rows test_optimal_infeasible test_partial_solution \
	test_objective_sum test_outside_vars test_qcp_dual test_qp \
	test_quad_modify test_quad_row_modify \
	test_pump_time test_reduced_costs test_reserved test_rounding \
	test_safe_bound_rc test_shared_objective test_stopped_bounds \
	test_value_estimate test_variable_op

# GRBMILPSolver opening Gurobi when it is used [see test_grb_runtime.cpp],
# and CPXMILPSolver opening CPLEX [see test_cpx_runtime.cpp]
ifneq ($(GUROBI_RUNTIME),)
    NAMES += test_grb_runtime
endif
ifneq ($(CPLEX_RUNTIME),)
    NAMES += test_cpx_runtime
endif

# basic directory
DIR = .

# common flags
COMMON_SW = -std=c++20 $(SMSppSWERR)

# debug switches
SW_DEBUG = -g $(SMSppSWDBG) -fno-inline $(COMMON_SW)
# debug switches with address sanitizer and extra pedantic warning
SW_DEBUG_ASAN = -g3 $(SMSppSWDBG) -fno-inline $(COMMON_SW) \
	-fsanitize=undefined -fsanitize=address -fno-omit-frame-pointer \
	-Wpedantic -Wextra -Wno-unused-parameter
# production switches
SW_RELEASE = -O3 $(COMMON_SW) -DNDEBUG

# compiler
CC = clang++

# default target- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

default: release

# debug target- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

debug: SW = $(SW_DEBUG)
debug: $(addprefix $(DIR)/,$(NAMES))

# debug_asan target - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

debug_asan: SW = $(SW_DEBUG_ASAN)
debug_asan: $(addprefix $(DIR)/,$(NAMES))

# release target- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

release: SW = $(SW_RELEASE)
release: $(addprefix $(DIR)/,$(NAMES))

# clean target- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

clean::
	rm -f $(DIR)/*.o $(DIR)/*~ $(addprefix $(DIR)/,$(NAMES)) \
	$(DIR)/test_grb_api $(DIR)/test_cpx_api $(DIR)/test_pips_threads

# define & include the necessary modules- - - - - - - - - - - - - - - - - - -
# each module outputs some macros to be used here:
# *OBJ is the final object(s) / library
# *LIB is the external libraries + -L< libdirs >
# *H   is the list of all include files
# *INC is the -I< include directories >

# MILPSolver and core SMS++, as the shared libraries of the makefiles, with
# the classes that wrap an external library in their plugins [see
# SMSppSOplugin in lib/makefile-shared of SMS++]
MILPSSDR = ..
include $(MILPSSDR)/makefile-c

# main module (linking phase) - - - - - - - - - - - - - - - - - - - - - - - -

# object files
MOBJ =  $(MILPSOBJ)

# libraries
MLIB =  $(MILPSLIB)

# every test is built from its own .o linked against the same modules
$(DIR)/test_batch_fix: $(MOBJ) $(DIR)/test_batch_fix.o
	$(CC) -o $@ $(DIR)/test_batch_fix.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/test_cutoff_status: $(MOBJ) $(DIR)/test_cutoff_status.o
	$(CC) -o $@ $(DIR)/test_cutoff_status.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/test_cuts: $(MOBJ) $(DIR)/test_cuts.o
	$(CC) -o $@ $(DIR)/test_cuts.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/test_daqp_reuse: $(MOBJ) $(DIR)/test_daqp_reuse.o
	$(CC) -o $@ $(DIR)/test_daqp_reuse.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/test_cone: $(MOBJ) $(DIR)/test_cone.o
	$(CC) -o $@ $(DIR)/test_cone.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/test_dual: $(MOBJ) $(DIR)/test_dual.o
	$(CC) -o $@ $(DIR)/test_dual.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/test_dynamic: $(MOBJ) $(DIR)/test_dynamic.o
	$(CC) -o $@ $(DIR)/test_dynamic.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/test_dynamic_bounds: $(MOBJ) $(DIR)/test_dynamic_bounds.o
	$(CC) -o $@ $(DIR)/test_dynamic_bounds.o $(MOBJ) $(MLIB) $(SW)

# test_dynamic with a HiGHSMILPSolver that keeps columns and rows of its own
# [see LPPar-dynamic-rsv.txt]: it derives from the class, whose plugin it
# links where the library of the module is made
ifneq ($(HiGHS_PRESENT),)
    NAMES += test_dynamic_rsv
debug debug_asan release: $(DIR)/test_dynamic_rsv
endif

$(DIR)/test_dynamic_rsv.o: $(DIR)/test_dynamic.cpp $(MH)
	$(CC) -c $< -o $@ $(MINC) -DMILPSolver_TEST_RESERVED=1 $(SW)

$(DIR)/test_dynamic_rsv: $(MOBJ) $(DIR)/test_dynamic_rsv.o
	$(CC) -o $@ $(DIR)/test_dynamic_rsv.o $(MILPSPLG_HiGHSMILPSolver) \
	$(MOBJ) $(MLIB) $(SW)

# HiPO, the interior point of HiGHS, is there when "solver hipo" asks for
# it [see test_highs_hipo.cpp]: it calls HiGHS alone
ifneq ($(HiGHS_PRESENT),)
    NAMES += test_highs_hipo
debug debug_asan release: $(DIR)/test_highs_hipo
endif

$(DIR)/test_highs_hipo: $(DIR)/test_highs_hipo.o
	$(CC) -o $@ $(DIR)/test_highs_hipo.o $(MLIB) $(SW)

# the lock of the Block while HiGHSMILPSolver solves a continuous QP [see
# test_check_lock.cpp]: it derives from the class, as test_dynamic_rsv
ifneq ($(HiGHS_PRESENT),)
    NAMES += test_check_lock
debug debug_asan release: $(DIR)/test_check_lock
endif

$(DIR)/test_check_lock: $(MOBJ) $(DIR)/test_check_lock.o
	$(CC) -o $@ $(DIR)/test_check_lock.o $(MILPSPLG_HiGHSMILPSolver) \
	$(MOBJ) $(MLIB) $(SW)

$(DIR)/test_fail_feas: $(MOBJ) $(DIR)/test_fail_feas.o
	$(CC) -o $@ $(DIR)/test_fail_feas.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/test_farkas: $(MOBJ) $(DIR)/test_farkas.o
	$(CC) -o $@ $(DIR)/test_farkas.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/test_free_rows: $(MOBJ) $(DIR)/test_free_rows.o
	$(CC) -o $@ $(DIR)/test_free_rows.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/test_free_workspace: $(MOBJ) $(DIR)/test_free_workspace.o
	$(CC) -o $@ $(DIR)/test_free_workspace.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/test_groups: $(MOBJ) $(DIR)/test_groups.o
	$(CC) -o $@ $(DIR)/test_groups.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/test_value_estimate: $(MOBJ) $(DIR)/test_value_estimate.o
	$(CC) -o $@ $(DIR)/test_value_estimate.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/test_variable_op: $(MOBJ) $(DIR)/test_variable_op.o
	$(CC) -o $@ $(DIR)/test_variable_op.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/test_lazy_dynamic: $(MOBJ) $(DIR)/test_lazy_dynamic.o
	$(CC) -o $@ $(DIR)/test_lazy_dynamic.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/test_lock_params: $(MOBJ) $(DIR)/test_lock_params.o
	$(CC) -o $@ $(DIR)/test_lock_params.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/test_low_precision: $(MOBJ) $(DIR)/test_low_precision.o
	$(CC) -o $@ $(DIR)/test_low_precision.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/test_infeasible_lp: $(MOBJ) $(DIR)/test_infeasible_lp.o
	$(CC) -o $@ $(DIR)/test_infeasible_lp.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/test_ipm_fallback: $(MOBJ) $(DIR)/test_ipm_fallback.o
	$(CC) -o $@ $(DIR)/test_ipm_fallback.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/test_ipm_free_rows: $(MOBJ) $(DIR)/test_ipm_free_rows.o
	$(CC) -o $@ $(DIR)/test_ipm_free_rows.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/test_optimal_infeasible: $(MOBJ) $(DIR)/test_optimal_infeasible.o
	$(CC) -o $@ $(DIR)/test_optimal_infeasible.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/test_partial_solution: $(MOBJ) $(DIR)/test_partial_solution.o
	$(CC) -o $@ $(DIR)/test_partial_solution.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/test_qcp_dual: $(MOBJ) $(DIR)/test_qcp_dual.o
	$(CC) -o $@ $(DIR)/test_qcp_dual.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/test_qp: $(MOBJ) $(DIR)/test_qp.o
	$(CC) -o $@ $(DIR)/test_qp.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/test_quad_modify: $(MOBJ) $(DIR)/test_quad_modify.o
	$(CC) -o $@ $(DIR)/test_quad_modify.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/test_quad_row_modify: $(MOBJ) $(DIR)/test_quad_row_modify.o
	$(CC) -o $@ $(DIR)/test_quad_row_modify.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/test_reduced_costs: $(MOBJ) $(DIR)/test_reduced_costs.o
	$(CC) -o $@ $(DIR)/test_reduced_costs.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/test_reserved: $(MOBJ) $(DIR)/test_reserved.o
	$(CC) -o $@ $(DIR)/test_reserved.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/test_certificate: $(MOBJ) $(DIR)/test_certificate.o
	$(CC) -o $@ $(DIR)/test_certificate.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/test_pump_time: $(MOBJ) $(DIR)/test_pump_time.o
	$(CC) -o $@ $(DIR)/test_pump_time.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/test_rounding: $(MOBJ) $(DIR)/test_rounding.o
	$(CC) -o $@ $(DIR)/test_rounding.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/test_objective_sum: $(MOBJ) $(DIR)/test_objective_sum.o
	$(CC) -o $@ $(DIR)/test_objective_sum.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/test_outside_vars: $(MOBJ) $(DIR)/test_outside_vars.o
	$(CC) -o $@ $(DIR)/test_outside_vars.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/test_foreign_bounds: $(MOBJ) $(DIR)/test_foreign_bounds.o
	$(CC) -o $@ $(DIR)/test_foreign_bounds.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/test_foreign_branching: $(MOBJ) $(DIR)/test_foreign_branching.o
	$(CC) -o $@ $(DIR)/test_foreign_branching.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/test_safe_bound_rc: $(MOBJ) $(DIR)/test_safe_bound_rc.o
	$(CC) -o $@ $(DIR)/test_safe_bound_rc.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/test_shared_objective: $(MOBJ) $(DIR)/test_shared_objective.o
	$(CC) -o $@ $(DIR)/test_shared_objective.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/test_stopped_bounds: $(MOBJ) $(DIR)/test_stopped_bounds.o
	$(CC) -o $@ $(DIR)/test_stopped_bounds.o $(MOBJ) $(MLIB) $(SW)

# the limits on the threads and on the address space of a process, set by
# setrlimit() of <sys/resource.h>, which Windows does not have, MSYS2
# included [see test_thread_limit.cpp]
RLIMIT_PRESENT := $(shell $(CC) -E -x c++ -include sys/resource.h \
	/dev/null > /dev/null 2>&1 && echo yes)
ifneq ($(RLIMIT_PRESENT),)
    NAMES += test_thread_limit
debug debug_asan release: $(DIR)/test_thread_limit
endif

$(DIR)/test_thread_limit: $(MOBJ) $(DIR)/test_thread_limit.o
	$(CC) -o $@ $(DIR)/test_thread_limit.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/test_msk_license: $(MOBJ) $(DIR)/test_msk_license.o
	$(CC) -o $@ $(DIR)/test_msk_license.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/test_grb_runtime: $(MOBJ) $(DIR)/test_grb_runtime.o
	$(CC) -o $@ $(DIR)/test_grb_runtime.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/test_cpx_runtime: $(MOBJ) $(DIR)/test_cpx_runtime.o
	$(CC) -o $@ $(DIR)/test_cpx_runtime.o $(MOBJ) $(MLIB) $(SW)

# the lists of GRBMILPSolverAPI.h against the header of Gurobi, which needs
# Gurobi and is not among $(NAMES): make test_grb_api [see test_grb_api.cpp]
$(DIR)/test_grb_api: $(DIR)/test_grb_api.cpp \
	$(MILPSSDR)/include/GRBMILPSolverAPI.h
	$(CC) -o $@ $(DIR)/test_grb_api.cpp -I$(MILPSSDR)/include \
	$(libGUROBIINC) $(SW)

# the OpenMP threads that PIPSMILPSolver gives back, which needs OpenMP and
# is not among $(NAMES): make test_pips_threads [see test_pips_threads.cpp]
$(DIR)/test_pips_threads: $(MOBJ) $(DIR)/test_pips_threads.cpp $(MH)
	$(CC) -o $@ $(DIR)/test_pips_threads.cpp $(MINC) $(MOBJ) $(MLIB) \
	-fopenmp $(SW)

# the same for CPLEX: make test_cpx_api [see test_cpx_api.cpp]
$(DIR)/test_cpx_api: $(DIR)/test_cpx_api.cpp \
	$(MILPSSDR)/include/CPXMILPSolverAPI.h
	$(CC) -o $@ $(DIR)/test_cpx_api.cpp -I$(MILPSSDR)/include \
	$(libCPLEXINC) $(SW)

# dependencies: every .o from its .cpp + every recursively included .h- - - -

# include directives
MINC =  $(SMS++INC) $(MILPSINC)

# includes
MH =    $(SMS++H) $(MILPSH)

# compile command

$(DIR)/%.o: $(DIR)/%.cpp $(MH)
	$(CC) -c $< -o $@ $(MINC) $(SW)

# distclean target- - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

distclean: clean

# phony targets - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

.PHONY: debug debug_asan release clean distclean

############################ End of makefile #################################
