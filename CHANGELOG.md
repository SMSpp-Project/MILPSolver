# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- the backend `cplex` of `tools/install_milp_backends.sh` (`.ps1`), which
  installs IBM ILOG CPLEX Optimization Studio from the installer that
  `--cplex-installer` (`-CplexInstaller`) gives, never downloaded, into
  `ibm/ILOG/CPLEX_Studio` under the prefix (`C:\IBM\ILOG\CPLEX_Studio` on
  Windows), in place of the code of `INSTALL.sh` (`INSTALL.ps1`) of the
  umbrella, which calls it; without the installer an installation already
  there is used, and there being none it exits with 3; it writes
  `CPLEX_ROOT`, `cplex_DIR`, the libraries and the programs into the
  env-file. On macOS the installation moves from `CPLEX_Studio` to
  `ibm/ILOG/CPLEX_Studio` under the root of `INSTALL.sh`

- in MSYS2 the backend `highs` installs the package of HiGHS (the new
  record `highs-pkg` of `packages.tsv`), which `INSTALL.sh` installed before

- `MILPSolver::updates_structure_in_place()`, false by default: a back-end
  that loads the problem again whole at a Modification [see
  `reload_on_modification()` and `updates_in_place()`] and answers true
  has the rows and the columns added or removed, the Variable added to a
  linear row or to the Objective, the coefficients of a linear row and the
  linear and quadratic coefficients of a `DQuadFunction` Objective changed
  in place in the arrays of `MILPSolver`, by the same handlers and batches
  as a back-end that changes its own model, anything else still loading
  the problem again; `f_changed` says so by the new `kRows`, `kCols` and
  `kQuad` (`kAll` is 127), and `consumed_changes()`, which the back-end
  calls when it has read the arrays, clears it and makes
  `previous_column_index()` and `previous_row_index()` the identity, the
  rows and columns added or removed from then on being composed with them,
  also across a load in between. The matrix by columns (`matbeg`,
  `matcnt`, `matind`, `matval`) is kept up to date in one pass at the end
  of the queue (`apply_pending_structure()`), the removed entries out, the
  rows added and those whose coefficients have changed read from their
  `LinearFunction`, the entries of the columns added from their
  `FunctionModVars`, so that it stays as the load writes it (compressed,
  each column sorted by row), and `colname` / `rowname` follow the rows and
  the columns (those added have no name); the macro
  `MILPSolver_CHECK_IN_PLACE` compares the arrays so changed with those
  that a load gives, after each queue (`check_in_place()`); the parameter
  `dblMaxInPlaceQueue` (default 0.1) has a queue that holds more changes
  than that many times the entries of the problem loaded again whole
  instead, as the first one of a master problem whose cuts are columns

- a continuous problem that the back-end solves with no proof of
  optimality (`kLowPrecision`) gives `kOK` from `MILPSolver::compute()` if
  the gap that the back-end measures on its solution
  (`low_precision_gap()`, by default `get_ub() - get_lb()`) is within
  `dblRelAcc` or `dblAbsAcc`; otherwise the back-end may solve it once more
  in its own way (`low_precision_retry()`), after which the gap is looked
  at again, and `kLowPrecision` is returned only if it is still beyond the
  accuracy; `get_num_low_precision_retries()` counts those solves, and
  `test_low_precision` checks the rules on a back-end that answers what it
  is told. `GRBMILPSolver` measures the gap of a `GRB_SUBOPTIMAL` solution
  of a continuous model out of its multipliers (the minimum over the box of
  its Lagrangian, a column with no bound on the side of its reduced cost
  counting its dual infeasibility at the scale of the solution), which is
  the bound of `get_lb()` / `get_ub()` when the solution is accepted, and
  solves it once more without the presolve: on the dual master problem of
  a bundle method with easy components the barrier ends some solves
  `GRB_SUBOPTIMAL` with a value 5e-4 away from the optimum, which the same
  model without the presolve reaches, while others it ends so within 1e-9
  of it, which are accepted as they are

- `MILPSolver::index_of_variable( var , hint )`: `index_of_variable()`
  looking first at the run of static columns of the last one found and at
  the dynamic column after the last one, which the Variable of a row
  mostly are; the load and the rows added by `CPXMILPSolver`,
  `GRBMILPSolver`, `HiGHSMILPSolver` and `MOSEKMILPSolver` find each column
  so in O(1) rather than by two binary searches

- `PDHCGMILPSolver`, the interface with PDHCG, a first-order primal-dual
  hybrid conjugate gradient solver for convex QPs with linear rows and
  cones, on the CPU (OpenMP) or on a GPU (CUDA) as the new `strPDHCGDevice`
  says: the rows with a finite side are those of PDHCG, the bounds its
  own, whose multipliers are the reduced costs, and the `ConeConstraint`
  (the second-order ones, the exponential one and the power one of
  dimension 3) its affine cones, with their duals; `dblFAccSol` and
  `dblRelAcc` are its relative tolerances on the residuals and on the gap,
  `intMaxThread` its number of threads, `intPDHCGWarmStart` starts a solve
  from the previous solution, and the other parameters of PDHCG are
  `intPDHCG*` and `dblPDHCG*`; it has no own columns and rows and does not
  write the costs in the solver only, hence `intRoundRelaxation` 2 is taken
  as 1 with it. It is built when `MILPSolver_USE_PDHCG` is ON and
  `FindPDHCG` finds PDHCG in `PDHCG_ROOT` (makefiles:
  `extlib/makefile-libPDHCG`), and it is installed by
  `tools/install_milp_backends.sh --backend=pdhcg` at 0.4.1 or later, the
  first that solves the problems with an exponential cone (not on Windows
  and in MSYS2, where PDHCG is not built); `test_qp`, `test_quad_modify`,
  `test_quad_row_modify`, `test_stopped_bounds`, `test_free_rows`,
  `test_reduced_costs`, `test_groups`, `test_batch_fix`, `test_dual`,
  `test_variable_op` and `test_cone` run it with the other back-ends

- `MILPRelaxationSolver::get_true_solution_source()`: whether its true
  solution is that of the relaxation, its rounding or a point of the
  feasibility pump (`intRoundRelaxation` 2)

- the int parameter `intReoptimize` of `MILPSolver` (default 1): a
  back-end that can keep the search of a MIP keeps it from a `compute()`
  to the next as long as the `Modification` since change the `Objective`
  and restrict the feasible region only, and loads the problem again
  otherwise; it is in force on a MIP solved as such with linear
  `Objective` and rows and no lazy constraints. `SCIPMILPSolver`
  implements it by the reoptimization of SCIP: a new linear `Objective` by
  `SCIPchgReoptObjective()`, a tighter bound, a fixing or tighter sides by
  a new row of the presolved problem, a full MIP start given to the
  transformed problem, the next solve starting from the leaves of the tree
  of the previous one; a run that the time stops in the presolve, which
  SCIP cannot resume, is followed by a new problem, and the cutoffs stop
  SCIP at the first node after the presolve; the others ignore it

- `MILPSolver` has the static `restricts_only()`, true if a
  `Modification` changes the `Objective` or restricts the region only, and
  the protected virtual `keeps_search()`, with which a back-end says that
  it keeps a search that only those preserve: `process_modifications()`
  then loads the problem again at the first `Modification` that is not
  `restricts_only()`, before the back-end sees it

- `MILPSolver` numbers a buffer of columns and rows that a back-end
  reserves for itself at the load, after the static ones and before the
  dynamic ones: the new protected virtual `reserved_slots()`, called by
  `load_problem()` once the entries of the Block are counted, says how
  many, and the base writes them inert (a column fixed to 0 with no cost,
  a row with infinite right-hand side, `rsv_<k>` with the custom names);
  they keep their index for as long as the problem stays loaded, and
  `get_num_reserved_cols()` / `get_num_reserved_rows()`,
  `first_reserved_col()` / `first_reserved_row()` and `is_reserved_col()`
  / `is_reserved_row()` say how many and where they are

- `MILPSolver` has fake dynamic columns and rows of the back-end after the
  load, numbered as dynamic entries with no Variable or Constraint:
  `add_fake_cols()` / `add_fake_rows()` append them inert and
  `remove_fake_cols()` / `remove_fake_rows()` remove them, the indices
  shifting as when dynamic entries are removed (`shifted_index()` says
  how), and `get_num_fake_cols()` / `get_num_fake_rows()` and
  `is_fake_col()` / `is_fake_row()` say how many and which. A column or a
  row of the back-end, reserved or fake (`is_backend_col()` /
  `is_backend_row()`), has no Variable or Constraint
  (`variable_with_index()` and `constraint_with_index()` give nullptr),
  is skipped by the solutions, the duals and the KKT check, and has 0 in
  `get_col_solution()` (`zero_backend_cols()`); `get_numcols()` /
  `get_numrows()` count them

- `HiGHSMILPSolver` has the protected `highs_add_fake_cols()`,
  `highs_add_fake_rows()`, `highs_remove_fake_cols()` and
  `highs_remove_fake_rows()`, the fake dynamic columns and rows of
  `MILPSolver` in HiGHS too

- `test_reserved` (CMake and makefile, `LPPar-rsv-cone.txt`,
  `LPPar-rsv-qcp.txt`, `LPCfg-rsv-CPX.txt`) adds and removes dynamic
  columns in a program with a cone and a quadratic Objective, which
  `MOSEKMILPSolver` must solve without loading it again, also once the
  cone is removed, and in one with quadratic rows, which `CPXMILPSolver`
  and `GRBMILPSolver` solve with a MIP start, after changes in place that
  `CPXMILPSolver` must make without loading it again, comparing the
  values, the solutions and the duals with those of a Solver attached
  afresh, and checks the certificate of `get_dual_direction()` of
  `MOSEKMILPSolver` on an infeasible program with a cone and a quadratic
  Objective, which must be one of the Block; `test_dynamic_rsv` (CMake
  and makefile, `LPPar-dynamic-rsv.txt`) is `test_dynamic` with a
  `HiGHSMILPSolver` that reserves columns and rows at the load and adds
  and removes fake dynamic ones among the dynamic ones, also when they
  come in a
  `VariableGroupMod`, with the simplex and with the interior point
  (`LPCfg-dynamic-ipm.txt`), against `HiGHSMILPSolver` and
  `MOSEKMILPSolver`, and `LPPar-dynamic.txt` names `MOSEKMILPSolver` too,
  its ComputeConfig being `LPCfg-dynamic.txt`

- `MILPRelaxationSolver::intRoundRelaxation` (default 1): the solution of
  a kOK solve of the relaxation of a node with a fractional integer
  variable is rounded, each integer variable that is not integer to the
  nearest integer within its bounds in the node, and the point is a true
  solution [see `has_true_var_solution()`], of the value of the
  `Objective` at it, if that value is better than the cutoff and not
  better than the bound of the node, and each row with a variable whose
  value changes is within its sides up to the `dblFAccSol` of the
  back-end, an absolute tolerance; the node is still branched upon. The
  check reads the rows of the `Block` that the rounded variables are in,
  with no call to the back-end, and gives no solution with an enforced
  `ConeConstraint` on a rounded variable, with rows that the `Block`
  separates (`intRelaxIntVars` 2 or `intCutSepPar`), or with a `Function`
  other than a `LinearFunction` or a `DQuadFunction`.
  `FASTQPARelaxationSolver` ignores it. `test_rounding` (CMake and
  makefile, `MILPPar-round.txt` and `MILPPar-round-cone.txt`) checks it on
  small MIQPs, minimizing and maximizing, with the rounding off, the
  cutoffs, the bounds of a node in the solver only, the bounds of the
  variables, the weights of a sub-Block, a `QuadFunction`, a cone, a
  stopped solve, `intRelaxIntVars` 2, `intCutSepPar` and a rounding better
  than the bound of the node

- `MILPRelaxationSolver::intRoundRelaxation` 2: if the rounding of a kOK
  solve is not a true solution, `compute()` runs the feasibility pump of
  Fischetti, Glover and Lodi with the objective of Achterberg and
  Berthold on the relaxation of the node, the costs written in the solver
  only, with no `Modification`; the distance is that of the integer
  variables at a bound of the node in the rounding (for an integer
  variable rounded strictly within its bounds see the entry below),
  the costs are `(1 - alpha)` times those of the distance plus `alpha`
  times those of the `Objective` scaled to them, `alpha` starting at the
  new `dblPumpAlpha` (default 1) and multiplied by `dblPumpAlphaDecay`
  (default 0.9) at each iteration, a rounding that repeats the previous
  one moves its `intPumpPerturb` (default 10) components farthest from
  the solution, one that repeats an older one restarts from a random
  perturbation of fixed seed, and the pump ends at the first rounding that
  is a true solution, checked as by the rounding, or after `intPumpIter`
  (default 50) iterations. It runs at the root, or with `intPumpFreq` k at
  the nodes whose depth is a multiple of k, the depth being carried by the
  `MILPRelaxationChange` of `branch()` and by the undo that `apply()`
  gives of it (`MILPRelaxationChange::get_depth()`); afterwards the costs,
  the cutoffs and the `State` of the back-end are given back and the
  relaxation is solved again, so that the bound, the solution, the duals
  and the `State` of the node are those of the relaxation. The pump runs
  if the back-end can write the costs in the solver only, by the new
  virtual `MILPSolver::can_write_obj_coefs()` / `write_obj_coefs()`
  (`CPXMILPSolver`, `GRBMILPSolver`, `HiGHSMILPSolver` and
  `SCIPMILPSolver`, through their `set_linear_objective()`), and if the
  `Objective` is linear; otherwise 2 is taken as 1, which the log says
  once. Until the new `MILPSolver::give_back_obj_coefs()` writes back the
  costs of the Block, `compute()` leaves the `Modification` in the queue,
  so that one that gives a difference (a `C05FunctionModLin` of the
  `Objective`, which every back-end adds to the coefficients in the
  solver) is applied to the costs of the Block by the solve after the
  pump and not to those of the pump, which would lose it; it does no
  separation, and its check of `dblKKTTol` is that of the primal residual
  only, the duals being those of other costs (with the full check every
  solve of the pump failed it, and the pump stopped at its first
  iteration); the pump does not start if a `Modification` has come since
  the solve. `test_rounding` checks it on a minimization and a
  maximization whose rounding is infeasible and which the pump solves,
  the bound of the node after the pump being that of the relaxation, also
  with `dblKKTTol` and with a cost of the `Block` changed during the pump,
  the bound being then that of the new cost (`LPCfg-round-pump.txt`,
  `LPCfg-round-pump-kkt.txt` and `LPCfg-round-pump-mod.txt`, twelve new
  rows of `MILPPar-round.txt`)

- `MILPSolver` numbers, right after the columns and rows reserved by the
  back-end, those that a class derived from it asks for itself at the
  load by the new protected virtual `own_slots()`, inert as the reserved
  ones (`own_<k>` with the custom names) and with counters of their own
  (`get_num_own_cols()` / `get_num_own_rows()`, `first_own_col()` /
  `first_own_row()`, `is_own_col()` / `is_own_row()`), so that those of
  the back-end are as before; `is_fake_col()` / `is_fake_row()` do not
  count them. Their entries, right-hand sides and column bounds are
  written in the solver only by the new `write_own_coefs()`,
  `write_own_rhs()` and `write_own_col_bounds()`, through the new
  protected virtual `set_own_coefs()`, `set_own_rhs()` and
  `set_own_col_bounds()`, in a back-end that answers true to the new
  `can_write_own_slots()`: `CPXMILPSolver`, `GRBMILPSolver` (an own row
  being, as any free row, an equality with a free slack, fixed at 0 when
  the row has a side), `SCIPMILPSolver` and `HiGHSMILPSolver` unless its
  interior point may run (`ipm_on_lp()`, `intIPMFallback`, or the free
  rows bound after an interior point). The new protected
  `objective_slack()` is the accuracy that `set_objective_limit_of()`
  weakens the estimate by

- `MILPRelaxationSolver::intRoundRelaxation` 2 at the load, with
  `intRelaxIntVars` 1, no `intCutSepPar` and a back-end that can write the
  own columns and rows, gives the feasibility pump its own columns
  (`own_slots()`): a column `d_j` and the rows `x_j - d_j <= x~_j` and
  `- x_j - d_j <= - x~_j` for each integer variable whose bounds in the
  Block are more than 1 apart, so that one rounded strictly within its
  bounds is in the distance as well, and the row `c x <= z - constant -
  delta` when the node has a cutoff `z` (`dblUpCutOff`, `dblLwCutOff` for
  a maximization), `delta` being `objective_slack( z )`, so that the pump
  looks for a solution better than the incumbent. They are written at each
  iteration, only where they change, and made inert again at the end of
  the pump, before the relaxation is solved again; a dynamic integer
  variable added after the load takes a free column, if any. Without them
  (another back-end, or `intRoundRelaxation` set to 2 after the load,
  which the log says once) the pump is as before. `test_rounding` checks
  it on two new problems with general integer variables, minimizing and
  maximizing, whose rounding is infeasible and which only the pump with
  its own columns solves, on "bound", which it now solves, on a quadratic
  row with `CPXMILPSolver`, `GRBMILPSolver` and `SCIPMILPSolver`
  (`MILPPar-round-qcp.txt`), on `HiGHSMILPSolver` with `intIPMFallback`,
  which runs the pump without them (`LPCfg-round-pump-ipm.txt`), with
  cutoffs that only one solution beats (`LPCfg-round-pump-cutoff.txt`),
  eight new rows of `MILPPar-round.txt`, and with a dynamic general
  integer variable and a dynamic row added and removed between two pumps;
  `test_reserved` checks the own row of `CPXMILPSolver` with the pump
  among its reserved columns and fake dynamic ones
  (`LPCfg-rsv-CPX-pump.txt`, a new row of `LPPar-rsv-qcp.txt`)

- `MILPSolver::compute()` uses the estimate of `set_value_estimate()`, of
  which `MILPSolver::set_value_estimate()` keeps only the end that the
  optimum is not worse than (the upper one when minimizing, the lower one
  when maximizing), the other being neither read nor kept: for a MIP, that
  end, made weaker by the accuracy, is a limit on the value of the
  solutions of the back-end, given by the new virtual
  `set_objective_limit()` / `reset_objective_limit()`: the MIP
  cutoff of `CPXMILPSolver` (UpperCutoff / LowerCutoff), the Cutoff of
  `GRBMILPSolver`, the objective limit of `SCIPMILPSolver` and the
  objective_bound of `HiGHSMILPSolver` (when minimizing); a solve that then
  finds no solution, or whose presolve says "infeasible or unbounded"
  (`kUnbounded`, which the limit may cause while it cuts no ray), is done
  again without it.
  `get_num_estimate_limits()` and `get_num_estimate_retries()` count them,
  and `test_value_estimate` (CMake and makefile, `MILPPar-estimate.txt`)
  checks on the knapsack, in both senses, that a valid estimate gives the
  optimum, that a wrong one is solved again and gives it too, that a wrong
  end on the side of the bound is not used, and that the estimate serves
  one `compute()` only

- `MILPSolver_GUROBI_RUNTIME` (CMake option, `GUROBI_RUNTIME` of the
  makefiles, default off), with which `GRBMILPSolver` does not link Gurobi
  but opens its library when the first one is constructed, so that it is
  built with no Gurobi (e.g., by the packages that cannot depend on it) and
  runs with Gurobi 11 to 14, whichever is there: the functions and the
  constants of Gurobi that it uses are declared by
  `GRBMILPSolverAPI.h`, written from the reference manual and checked
  against the header of Gurobi by `test_grb_api` where Gurobi is
  installed, and the library is looked for in `SMSpp_GUROBI_LIBRARY`,
  `GUROBI_HOME` (the directory of the platform), `GUROBI_ROOT` (the one
  that holds it, which `tools/install_milp_backends.sh` writes),
  `CONDA_PREFIX`, the directories of the installers of Gurobi, the
  `gurobi*` of the home directory and those of the system. Where it is not
  found,
  `Solver::has_Solver()` answers false for `GRBMILPSolver` (by
  `SMSpp_set_usable()` of SMS++) and constructing one throws
  `std::runtime_error` with the files tried, which `test_grb_runtime`
  checks. The parameters are those of Gurobi 14.0.0, in
  `GRB1400_defs.h` and `GRB1400_maps.h`, which have those of 11, 12 and
  13 too; a parameter that the version opened does not have is ignored,
  with a warning
- `GRBMILPSolver::set_par()` ignores, with a warning, a parameter that the
  version of Gurobi does not have
- `MILPSolver_CPLEX_RUNTIME` (`CPLEX_RUNTIME` of the makefiles, default
  off), the same for `CPXMILPSolver` and CPLEX 12.10 to 22.2: the
  functions and the constants of CPLEX are declared by
  `CPXMILPSolverAPI.h` and checked by `test_cpx_api`, the library is
  looked for in `SMSpp_CPLEX_LIBRARY`, `CPLEX_STUDIO_DIR<version>`,
  `CPLEX_ROOT`, `CONDA_PREFIX`, the directories of the installers of CPLEX
  and those of the system, `test_cpx_runtime` checks the error where it is
  not found, and the parameters are those of CPLEX 22.1.1, in
  `CPX22010100_defs.h` and `CPX22010100_maps.h`; `CPXMILPSolver::set_par()`
  ignores, with a warning, a parameter that the version of CPLEX does not
  have

- The `ConeConstraint` of SMS++ (the second-order, rotated second-order,
  exponential and power cones) in `MOSEKMILPSolver` and
  `ClarabelMILPSolver`, static or dynamic, with the dual of each cone
  written in it (`VectorConeConstraint::set_dual()`) by
  `get_dual_solution()` and `get_dual_direction()`, and checked with the
  rows by `dblKKTTol`. `MILPSolver::supports_cone()` says whether a class
  takes a given cone, and every other class refuses a `Block` holding one,
  or a cone added to it, with `std::invalid_argument` naming the cone, as
  it does a cone of a dimension not valid for it or on a weighted
  `Variable`. MOSEK takes no quadratic part of the objective together with
  cones: a separable one is written as one more column and one rotated cone,
  changed in place and balanced at the values of the `ColVariable`s before
  each solve, and a non-separable one, as quadratic rows with cones,
  is refused. Tested by `test_cone`.
- `dblFAccSol` of `MOSEKMILPSolver` sets also the primal feasibility
  tolerance of the conic interior point (`MSK_DPAR_INTPNT_CO_TOL_PFEAS`),
  which solves the problems with cones or quadratic rows.

- `FASTQPAMILPSolver`, a `:MILPSolver` for convex MIQPs with linear
  constraints that needs no external solver: a depth-first branch-and-bound
  that fixes the integer variables one at a time in a fixed order, the
  children of a node by increasing distance from the value of the relaxation
  and each side of them closed at the first child pruned, so that integer
  variables need no bounds; the data that depend on the depth alone (the
  inverses of the Hessian, by Schur complements, the direction of the
  continuous minimum, the Hessian of the dual) are computed once before the
  search, and each node is bounded by the dual of its relaxation, a QP in as
  many nonnegative variables as rows, solved by the active-set method
  FAST-QPA from the multipliers of the father and pruned as soon as an
  iterate reaches the incumbent. The bounds of the continuous variables are
  rows, those of the integer ones restrict the children (or are rows with
  `intFQIntBoundsAsRows`). A singular Hessian (`intFQProx`) is shifted by
  `E_jj (x_j - l_j)(x_j - u_j)`, not larger than the objective within the
  bounds, so that the bounds of the nodes stay valid: on the bounded integer
  variables whose pivot is not positive (`dblFQIntShift`), fixed first, the
  term is a constant that is taken out of the bound once they are fixed,
  and on the continuous variables (`dblFQProx`), all of them with no
  integer variable and the bounded ones otherwise, whose leaves are then
  solved by proximal-point iterations (`intFQMaxProxIter`, `dblFQProxTol`),
  which recognise an unbounded problem by a direction of recession checked
  as a certificate; `compute()` returns `kError` on a Hessian singular on
  unbounded integer variables, or on unbounded continuous ones when there
  are integer variables. The dual solution is that of the leaf of the
  incumbent, i.e., of the QP with the integer variables fixed to their
  values in it. FAST-QPA is meant for few rows: a problem whose nodes have
  a dual with many rows, degenerate (e.g., the dual master problem of a
  bundle method with hundreds of cuts), is out of its reach, while the
  primal master problems are solved. The data of every depth, which depend
  on neither the linear costs nor the right-hand sides, are kept across
  `compute()` as long as the Hessian with its shift, the rows, the order of
  the variables, `dblFQEpsFactor` and `dblFQPDTol` do not change, so that
  after a change of the costs or of the sides only the continuous minimum
  is computed again

- `FASTQPARelaxationSolver`, a `FASTQPAMILPSolver` that is a
  `RelaxationSolver` (registered in the factory), which gives a
  branch-and-bound driver such as `BranchAndXSolver` the nodes of the tree
  of `FASTQPAMILPSolver` one at a time: a node is an interval of values of
  the next integer variable in its order, evaluated at the value closest to
  that of the relaxation of its father, whose bound with the constant of
  the shift bounds the whole interval, and `branch()` gives the near and
  the far side of the next variable, then the rest of the interval, which
  is left out only when `GlobalInformation::str_LocalFixingAllowed` allows
  it; the `AbstractChange` (`eFixX`, `eUnfixX`, `eChgLB`, `eChgUB`, alone or
  in a `GroupChange`) are applied to the solver and never to the `Block`, a
  fixing out of the order throws `std::invalid_argument`, the dual of a
  node starts from the multipliers of its father, kept along the path or
  given back by `FASTQPARelaxationSolverState`, the cutoff of the driver is
  the incumbent of the node, and the data of every depth are shared by the
  solvers on the same problem in the `GlobalInformation`, under
  `FASTQPARelaxationSolver::str_FQDepthData`

- `MILPRelaxationSolver`, between `MILPSolver` and all the back-ends, which
  makes each of them a `RelaxationSolver` and a `BranchEstimator`, so that
  a branch-and-bound driver such as `BranchAndXSolver` has a back-end named
  in its `BlockSolverConfig` solve the relaxation of its nodes, with its own
  `Modification`, warm start and parameters: the continuous relaxation with
  `intRelaxIntVars` 1 in the `ComputeConfig` of the back-end, the problem
  itself with 0; nothing of the solve changes, hence a back-end that is not
  driven as a `RelaxationSolver` solves exactly as before. The branchings
  are `MILPRelaxationChange`, i.e., `AbstractChange` (`eChgLB`, `eChgUB`,
  or `eFixX` on a variable whose type bounds it), which `apply()` applies
  to the bounds of the column in the solver only, with no `Modification`,
  when the back-end can write them there [see
  `MILPSolver::write_col_bounds()`], and to the `Block` otherwise, an
  integer variable needing then a `BoxConstraint` (or an `LBConstraint` and
  an `UBConstraint`); the variable branched upon is chosen among the
  fractional integer ones by the `BranchingRule` of SMS++
  (`intBranchStrategy`, `intStrongCands`, `strStrongLog`,
  `strBranchModel`), its children are given the nearer side
  first, with the estimates of the pseudocosts with `intBranchEstimate`
  (`strEstimateModel`); the `State` of a node is that of the back-end, with
  the bounds of the branchings, and a node with all the integer variables
  within `dblIntFeasTol` gives its solution rounded as a true one

- `MILPSolverState`, the `State` of a `:MILPSolver` (registered in the
  factory): the status of each column and row, which `GRBMILPSolver` and
  `CPXMILPSolver` give as their basis, `DAQPMILPSolver` as its working set
  and `HiGHSMILPSolver` as its basis for an LP (HiGHS starts a QP from a
  basis only together with a primal point feasible for the new bounds, so it
  gives none for a QP); `get_State()` returns `nullptr` when there is no
  basis, and `put_State()` gives the next solve its basis

- `MILPSolver::write_col_bounds()`, which writes the bounds of a column in
  the solver only, with no `Modification`: `GRBMILPSolver`,
  `CPXMILPSolver`, `HiGHSMILPSolver` and `SCIPMILPSolver` with their own
  calls, the back-ends that change their data in place through the base
  class [see `can_write_col_bounds()`]; these bounds are intersected with
  those of the `Block` [see `get_problem_bounds()`], hence a later
  `Modification` of a bound of the `Block` keeps them, and the
  `MILPSolverState` carries them (`bnd_col`, `bnd_lb`, `bnd_ub`), the one
  of `MILPSolver::get_State()` having only them

- `MILPSolver::get_col_solution()`, the primal solution by column, read
  with nothing written in the `Block` by `GRBMILPSolver`, `CPXMILPSolver`,
  `HiGHSMILPSolver`, `SCIPMILPSolver` and `DAQPMILPSolver`, whose
  `get_var_solution()` is now it followed by `write_var_solution()`, and by
  the other back-ends written in the `Block` and read back

- `intSafeBound` of `MILPSolver`: with it, `compute()` of a continuous
  problem (or one with `intRelaxIntVars`) computes out of the duals that
  `check_kkt()` reads a Lagrangian bound that does not depend on the
  tolerances of the back-end [see `get_safe_bound()`], - infinity when a
  variable with an infinite bound has a reduced cost that is not 0; a finite
  one is the `get_lb()` of a minimization (the `get_ub()` of a
  maximization) of `GRBMILPSolver`, `CPXMILPSolver`, `HiGHSMILPSolver`,
  `SCIPMILPSolver` and `DAQPMILPSolver`

- `tools/install_milp_backends.sh`, which installs one back-end per call
  (`--backend=highs`, `scip` with PaPILO, `mosek`, `pips`, `daqp`,
  `qpoases`, `proxsuite`, `piqp`, `osqp`, `qpmad`, `hpipm` with BLASFEO,
  `permon` with PETSc, `quadprog`, `clarabel`) on Linux and macOS, in place
  of the code of `INSTALL.sh` of the umbrella, which calls it: each back-end
  at a release that the script pins and its header lists (the latest one,
  `--version` another one), in place of the head of the branch of HiGHS and
  PIPS-IPM++ and of the latest tag at installation time, the same options of
  CMake and directories (`$HOME/<dir>` by default), with the contract of the
  installers of the modules of SMS++ (`--prefix`, `--version`, `--jobs`,
  `--system`, `--env-file`, the version marker, the set-aside of the old
  installation, exit 3 where a back-end is not installed);
  `tools/install_milp_backends.ps1` installs SCIP, MOSEK and Clarabel on
  Windows, in place of the code of `INSTALL.ps1`, and takes SCIP 9.2.1, the
  version of Linux and macOS, in place of 9.0.0

- `--backend=gurobi` of `tools/install_milp_backends.sh` and `.ps1`, which
  install Gurobi 13.0.1 (`--version` for another one) in place of the code
  of `INSTALL.sh` and `INSTALL.ps1` of the umbrella, in the same
  directories and with the same version marker; on macOS the payload of
  its package is extracted by `pkgutil --expand-full`, with no `sudo`, and
  on Linux `aarch64` takes the `armlinux64` archive; the license is left
  to the user, as before

- `MILPSolver::remove_dynamic_constraints()`,
  `MILPSolver::remove_dynamic_variables()` and
  `MILPSolver::add_dynamic_variables()`, which remove or add all the rows or
  columns of a `Modification` at once, by default one by one, and which
  `CPXMILPSolver`, `GRBMILPSolver`, `HiGHSMILPSolver`, `MOSEKMILPSolver` and
  `SCIPMILPSolver` make each one call of their own

- `MILPSolver::updates_in_place()`, which a back-end that loads its problem
  again for any `Modification` answers true when it can take a change of the
  linear costs, of the bounds, of the sides or of the sense in place:
  `OSQPMILPSolver`, `DAQPMILPSolver`, `QPOASESMILPSolver`, `PIQPMILPSolver`,
  `ProxQPMILPSolver`, `ClarabelMILPSolver`, `HPIPMMILPSolver`,
  `QPMADMILPSolver`, `QuadProgMILPSolver` and `PERMONMILPSolver` give such
  a change to the update of their library, which keeps the factorization or
  the warm start, and a `Modification` that changes nothing in the model no
  longer loads it again

- `intIPMFallback`, the number of iterations after which the simplex of a
  continuous problem is stopped and the problem solved again by the
  interior point method, with the crossover of the back-end, for a sequence
  of LP where the simplex started from the previous basis is now and then
  far slower than a solve from scratch: `CPXMILPSolver` and `GRBMILPSolver`
  use it, `HiGHSMILPSolver` and `MOSEKMILPSolver` on an LP only

- the new event `eProgress` of `MILPSolver` is called while a MIP search
  runs, each time its incumbent or its bound changes, and `get_progress()`
  gives them with the nodes so far and the time since the start of
  `compute()`: `HiGHSMILPSolver` calls it from its MIP callback, which is
  set also when a handler is there, `SCIPMILPSolver` from its event handler
  at each new incumbent and each node solved; nothing is done when no
  handler is set

- `DAQPMILPSolver::get_setup_counts()`, the numbers of the workspaces of
  DAQP set up from scratch, of the new problems given to the workspace
  already set up (keeping the factorization of the working set or
  factorizing it again), of those set up from scratch because the
  workspace has parts the reuse does not carry over, and of the changes in
  place

- `intLogVerb` of `DAQPMILPSolver`: with >= 1, a line after each solve
  with its status, its iterations and the counts of `get_setup_counts()`
  since the solve before

- `intCertifyBasis`, a new parameter of `MILPSolver`, 0 by default: if
  positive, a `compute()` of an LP whose last solve ended optimal, and whose
  `Modification` since have changed only the sides of the rows and the
  bounds of the columns, first moves the nonbasic variables to their new
  bounds and the basic ones by one solve with the factorization of the
  back-end; if the basis is still primal feasible it returns `kOK` with
  that solution, its value and the duals of the last solve, without
  running the back-end, and otherwise the value of the basic solution is a
  valid bound, which gives `kCutOff` when it reaches `dblUpCutOff`
  (`dblLwCutOff` when maximizing); at most that many `compute()` in a row
  are answered so. `MILPSolver::certify_bounds()` is the hook, which
  `HiGHSMILPSolver` implements with `Highs_getBasisSolve()`, and
  `get_num_certified()` and `get_num_solved()` count the `compute()`
  answered so and those that ran the back-end; `test_certify_basis` checks
  both answers against a solve from scratch

- `intCertifyBasis` in `GRBMILPSolver` and `CPXMILPSolver`, with one
  `GRBFSolve()` or `CPXftran()` on the factorization of the back-end and
  the answer kept as the solution is after `intFreeWorkspace`, with which
  they answer nothing; the logic is shared by the three back-ends in
  `MILPSolver::move_basis()`, which works on the rows by their activity,
  and `test_certify_basis` requires the three to answer some steps;
  `GRBMILPSolver` takes the new bounds from `MILPSolver::problem_bounds()`,
  which reads them in the `Block`, and digests them in its model only
  after `GRBFSolve()`, since `GRBupdatemodel()` discards the
  factorization, and keeps the basis only where the bounds of its model
  are those of the `Block`; the basis is kept in the space of the columns
  and the rows of the `Block`, a ranged row, which GUROBI writes as an
  equality with an auxiliary column, taking the sides and the status in
  the basis of that column (`MILPSolver::slack_row()`), so that ranged
  rows are certified too, the auxiliary columns being given back at the
  values their rows give them; `test_certify_basis` says apart counters
  that do not add up and a `Solver` that answers no step by the basis

- `MILPSolver::get_phase_time()`, the wall-clock seconds spent since the
  construction (or `reset_phase_times()`) in `compute()`, in loading the
  problem and processing the `Modification`, in `guts_of_compute()`, in
  the calls of the library of the back-end that set it up and factorize
  (`ePhaseSetup`) and that solve (`ePhaseSolve`), and in
  `get_var_solution()` and `get_dual_solution()`, which tell the time of
  the back-end from that of the interface between the `Block` and it; each
  back-end wraps its calls with `MILPSolver::timed()`, and with
  `intLogVerb` >= 2 `compute()` writes a line with those of each solve

- `CPXMILPSolver`, `GRBMILPSolver`, `HiGHSMILPSolver` and `MOSEKMILPSolver`
  declare `Modification::eVariableOp` in `concerned_by()`, since they take a
  `VariableGroupMod` of removed `Variable` whole, deleting the columns: a
  `Block` listened to only by them leaves out the removal of the
  coefficients from the `Constraint` and the `Objective` [see
  `Block::variable_ops_taken_whole()`], which `test_variable_op` checks

### Changed

- the rows that `BlockModRmv< FRowConstraint >` one after the other in the
  queue remove, as the cuts a bundle method drops one at a time, are taken
  away from the back-end together, by one `remove_dynamic_constraints()`
  (`MILPSolver::batch_removals()`, `flush_removals()`): `GRBMILPSolver`
  deletes them with one `GRBdelconstrs()` and one update of the model,
  where it was one of each per cut, and so do the other back-ends that
  delete the rows of a call together. A `PolyhedralFunctionMod`, which
  follows each change of the rows that its `PolyhedralFunctionBlock` makes
  out of it, closes no batch, while it closed those of the rows added and
  removed, which thus came one cut at a time

- `GRBMILPSolver` keeps the basis of the last optimal solve through the
  deletions of rows and columns (`basis_del()`, as `CPXMILPSolver`), where
  any deletion dropped it: a change of the quadratic objective after a
  deletion, as a change of t of a bundle method in a round that drops cuts,
  restarts from it rather than from scratch. `restore_basis()` makes up
  the count of basic statuses that the deletions change with the slacks of
  the last rows, and gives a column added since with no finite bound the
  status superbasic, where it was at its lower bound

- the quadratic coefficients of the Objective are changed by
  `GRBMILPSolver` with one `GRBaddqpterms()` per Modification
  (`add_qp_terms()`), where it was one call per term

- `HiGHSMILPSolver` with the interior point (`solver ipm`, `ipx`, `hipo`
  or `run_centring`) applies the `Modification` in place, as with the
  simplex, where it loaded the whole problem again from the `Block` at
  each of them (e.g., at each change of the costs of a Lagrangian
  subproblem): an LP changed since its last run is passed to HiGHS again
  whole, from the model that HiGHS has (`pass_model_again()`), before it
  goes to the interior point, since the interior point of HiGHS 1.15.1 may
  fail on a model changed in place and `Highs_clearSolver()` does not cure
  it; the problem is loaded again only while the model has the slacks of
  the free rows (`reload_on_modification()`)

- `HiGHSMILPSolver` gives HiGHS the names of the columns and of the rows
  (`intUseCustomNames`) only when it writes a model (`strOutputFile`,
  `write_lp()`), which is the only use HiGHS makes of them: the load kept
  them in the hash of the names of HiGHS, one entry each, and HiGHS copied
  them at each presolve. The files written are the same

- `HiGHSMILPSolver` starts a MIP solved again from the last solution of
  the previous solve, as its MIP start, unless one is given
  (`add_mip_starts()`): HiGHS computes its row values on the model as it
  is and drops it if it is no longer feasible; it is forgotten by a load
  and when columns are deleted

- `OSQPMILPSolver` changes the structure in place
  [see `MILPSolver::updates_structure_in_place()`]: a cut added to or
  removed from a master problem of a bundle method, in the primal form (a
  row) or in the dual one (a column), and the change of its stabilization
  no longer load the problem again from the Block, the data of OSQP being
  made from the arrays of `MILPSolver` and the last solution moved to the
  new rows and columns, as after a load (`carry_start()`); a new diagonal
  of the quadratic part has only P made again (`make_P()`), and given to
  OSQP already set up if its pattern is the same

- `MILPSolver` used alone keeps its matrix up to date with the rows and the
  columns added and removed (was: left stale, and a removal threw
  `std::logic_error`), and adds or removes the whole columns of a
  `VariableGroupMod` in one go (`add_columns()`, `remove_columns()`), a
  `DQuadFunction` in the `Objective` included (`read_column_group()` gives
  its quadratic costs too, if asked); the cost of
  a Variable added to the Objective is the one that its Modification gives
  it (`objective_fvars_modification()`), to which the differences of the
  changes that follow in the queue are added, rather than the one that
  the Function has when the Modification is processed, which has them
  already

- the load of `MILPSolver` without quadratic rows reads the active stuff
  of no column: the entries of the columns are counted and written in two
  passes over the rows, the column of each term being looked up once, and
  the bounds of the columns are read from the groups of `OneVarConstraint`
  of the `Block` (the active stuff of a column with more than one gives
  their order, as before), where each column was scanned four times, its
  rows sorted twice; the problem is the same. A column found in a row that
  is not linear is still an error, a row of a `Block` of the problem that
  has a column and is not in it no longer is

- the columns that groups one after the other in the queue add whole, as
  the dual cuts of a bundle method, one column each, are given to the
  back-end together, by one `add_columns()`, which takes the groups
  (`std::vector< const GroupModification * >`, was one group) and which
  `read_column_group()` reads one by one; `GRBMILPSolver` thus adds them by
  one `GRBaddvars()`, `HiGHSMILPSolver` by one `Highs_addCols()`, where it
  was one call per cut. If the back-end does not take them, each group goes
  on its own as before

- the coefficient of a `Variable` just added to a row is looked for, by
  `MILPSolver::added_position()`, right after the position found last in
  the same row, or else from the end of its `LinearFunction`, where
  `add_variables()` puts it, in `read_column_group()` and in the handlers
  of `CPXMILPSolver`, `GRBMILPSolver`, `HiGHSMILPSolver`,
  `MOSEKMILPSolver` and `SCIPMILPSolver`: as the additions to a row
  arrive in their order, each is found in O(1) rather than in the length
  of the row, which for the dual cuts of a bundle method over N rows of
  K M terms each was O(N K M) per cut. A `Variable` active more than once
  in the row gives the coefficient of the occurrence found so (was: of its
  first)

- the minimum version of MOSEK is 12.0 (was 11.0.1), the one that
  `deps.tsv` of the umbrella installs, since the configurations use its
  parameter names (e.g., `MSK_IPAR_SOLVE_FORM`), which the parameter maps
  of `MOSEKMILPSolver` built on MOSEK 11 reject; CMake does not find an
  older MOSEK, and the configuration of the installed MILPSolver asks for
  the same

- the columns and rows reserved at the load are one block that grows
  along the hierarchy of the classes, as the parameters do:
  `reserved_slots()` is the only hook, and each class that redefines it
  calls that of its base class, takes its own range after the columns and
  rows the base returns, recording where it starts from
  `first_reserved_col()` / `first_reserved_row()`, and returns the total,
  so that a further derived class adds its own after them. `own_slots()`,
  `get_num_own_cols()` / `get_num_own_rows()`, `first_own_col()` /
  `first_own_row()` and `is_own_col()` / `is_own_row()` are gone;
  `write_own_coefs()`, `write_own_rhs()`, `write_own_col_bounds()`,
  `set_own_*()` and `can_write_own_slots()` are now `write_reserved_*()`,
  `set_reserved_*()` and `can_write_reserved_slots()`, and take any
  reserved row or column; `get_num_reserved_cols()` /
  `get_num_reserved_rows()` count those of all the classes, and the new
  `is_reserved_col( j , c , n )` / `is_reserved_row( i , r , n )` tell
  whether an index is in the range of one of them. The feasibility pump
  of `MILPRelaxationSolver` takes the first range, whose size
  `get_num_pump_cols()` / `get_num_pump_rows()` give, and the auxiliary
  columns of the quadratic rows of `CPXMILPSolver` and the column of
  `tau` of `MOSEKMILPSolver` follow it; all the reserved entries are named
  `rsv_<k>` with the custom names

- `tools/install_milp_backends.sh --backend=scip` builds SoPlex (in
  `<prefix>/soplex`, at the version of the record `soplex` of `deps.tsv`
  of the umbrella) and gives it to the build of SCIP when the version of
  SCIP is 10 or later, which no longer fetches SoPlex by itself as SCIP 9
  did; `install_milp_backends.ps1` needs nothing more, as the installer
  of the SCIP Optimization Suite carries SoPlex

- the helpers of the toolchains of `tools/install_*.sh` (`.ps1`) read the
  columns `license` and `users` of `packages.tsv`, the same as in the
  installers of the other modules and in `INSTALL.sh` (`INSTALL.ps1`)

- `ClarabelMILPSolver` takes `intMaxThread` as the `max_threads` of
  Clarabel, the threads of its factorization (0 all those of the machine,
  1 the caller only), which Clarabel uses only when it is built with the
  feature `faer-sparse`, as `tools/install_milp_backends.sh` and `.ps1`
  now build it (again where an earlier build lacks it, by a cargo of
  rustup in the prefix where that of the system is older than 1.85), its
  default factorization QDLDL being sequential

- the double parameters of each back-end of `MILPSolver` come after those
  of `MILPRelaxationSolver` (`dblLastAlgParMRS`), which has
  `dblPumpAlpha` and `dblPumpAlphaDecay`, as the int ones already did
  (`intLastAlgParMRS`): their names are the same, their indices grow by
  2; `intRoundRelaxation` rejects a value other than 0, 1 and 2 with
  `std::invalid_argument`

- the documentation of `GRBMILPSolver` says that with the default
  `Method` and `Threads` Gurobi usually solves an LP by its
  nondeterministic concurrent method, so that when the optimum is not
  unique the solution returned may change from run to run, and that
  `intMaxThread` 1 or `Method` 4 makes the solves reproducible

- `GRBMILPSolver` gives Gurobi each quadratic row q x + x^T Q x as one
  quadratic constraint with its linear part, rather than as the linear row
  q x + v with the quadratic constraint v >= x^T Q x on an auxiliary
  column v: the columns of Gurobi are those of `MILPSolver` with the slacks
  of the ranged rows only, a quadratic row has no linear row, and its dual
  is the one of its quadratic constraint (`GRB_DBL_ATTR_QCPI`), equal to
  that of the linear row it had; a change of a quadratic row loads the
  problem again as before

- `MILPSolver` no longer loads the problem again when a quadratic row is
  added or removed, or a row or a column while there are some: the new
  protected virtual `takes_quad_rows()` says whether a back-end takes
  quadratic rows, and those that do (`CPXMILPSolver`, `GRBMILPSolver`,
  `MOSEKMILPSolver` and `SCIPMILPSolver`) add and remove them in place,
  while the others refuse a quadratic row when it is added [see
  `refuse()`], throwing `std::invalid_argument` with the message of their
  `load_problem()`, which the new protected virtual `quad_rows_refusal()`
  gives. `test_quad_row_modify` checks it

- `GRBMILPSolver` adds and removes the dynamic quadratic rows, and the
  rows and columns of a problem with quadratic rows, in place, rather than
  loading the problem again: a new quadratic row is one quadratic
  constraint of Gurobi, two if it is ranged, and a linear row if its
  quadratic part is empty, and a removed one takes its quadratic
  constraints with it (`GRBdelqconstrs()`). `test_reserved` and
  `test_quad_row_modify` check it

- `SCIPMILPSolver` adds and removes the dynamic quadratic rows, and the
  rows and columns of a problem with quadratic rows, in place, rather than
  loading the problem again: a new quadratic row is a quadratic nonlinear
  constraint of SCIP, as at the load, and the convexity of the problem is
  checked again at the next solve when one comes or goes.
  `test_reserved` and `test_quad_row_modify` check it

- `MOSEKMILPSolver` adds and removes the dynamic quadratic rows, and the
  rows and columns of a problem with quadratic rows, in place, rather than
  loading the problem again: a new quadratic row is a row of the task with
  its quadratic part (`MSK_putqconk()`), as at the load; one added while
  there are ConeConstraint throws `std::invalid_argument`, as the load
  refuses them together. `test_reserved` and `test_quad_row_modify` check
  it

- `CPXMILPSolver` keeps the auxiliary column v of each quadratic row
  (q x + v <= q_0 with v >= x^T Q x) among the columns it reserves at the
  load, one per quadratic row, after the static ones: the indices of the
  columns are those of `MILPSolver`, with no translation past the
  auxiliary ones, and the auxiliary columns have no name of their own
  (`rsv_<k>` with the custom names)

- `CPXMILPSolver` adds and removes the dynamic quadratic rows, and the
  rows and columns of a problem with quadratic rows, in place, rather than
  loading the problem again: the auxiliary column v of a new quadratic row
  with a linear part is a reserved one left free (by a quadratic row with
  no linear part at the load, or by a dynamic quadratic row of the load
  since removed), or else a fake dynamic one, which goes with its row.
  `MILPSolver` keeps `numquadrows` right through the rows added and
  removed, and `read_quad_row()` gives the data of a quadratic row in the
  indices of the problem. `test_reserved` and `test_quad_row_modify` check
  it

- `CPXMILPSolver` sets the type of the problem of CPLEX when quadratic rows
  come or go in place as the load would: back to LP or MILP (QP or MIQP
  with a quadratic Objective) when the last one goes, so that the simplex,
  the basis and the duals are those of a problem loaded anew, and between
  QCP and MIQCP when a column changes integrality with quadratic rows. A
  quadratic row that CPLEX refuses (nonconvex) throws the same
  `std::invalid_argument` at the load and when it is added, where the load
  went on without it. `test_quad_row_modify` checks both

- `MOSEKMILPSolver` keeps the epigraph tau of a quadratic Objective with
  ConeConstraint in a column it reserves at the load, after the static
  ones, so that adding and removing dynamic columns no longer loads the
  problem again: a column that enters the quadratic part takes a free
  position of the cone of tau, or makes the cone one row larger (with
  `MSK_putacc()`), and a removed one leaves its position free; the problem
  is still loaded again when a quadratic term comes where there is no tau
  (no ConeConstraint or no quadratic Objective at the load)

- `tools/install_milp_backends.sh` runs in a shell of MSYS2 too (the
  toolchains `ucrt64` and `clang64` of the umbrella): it builds the
  open-source back-ends with the compilers of the environment as on Linux
  (quadprog and Clarabel as DLLs with their import libraries, Clarabel by
  the cargo of MSYS2, qpOASES as a static library, the only one its
  `CMakeLists.txt` builds on Windows), takes the packages it needs from the
  pacman of MSYS2, runs `tools/install_milp_backends.ps1` in its place for
  SCIP, MOSEK and Gurobi, whose builds of Windows that one installs, and
  exits with 3 for PIPS-IPM++, HPIPM and PERMON

- `tools/install_milp_backends.sh` and `.ps1` take `--toolchain`
  (`-Toolchain`), the toolchain of `toolchains.tsv` of the umbrella that
  `INSTALL.sh` and `INSTALL.ps1` give them (by default the one of the
  system): the back-ends are built with its compilers, and the packages
  that they need (OpenBLAS, gfortran, TBB, MPI, LAPACK, METIS, MUMPS,
  bzip2, Rust) are installed by its package manager as the records of
  `packages.tsv` of the umbrella say, in place of the calls to apt,
  Homebrew and Chocolatey of the script; `.ps1` refuses an argument that
  is none of its parameters, which it took by position

- The package configuration file asks for Gurobi 11.0.0 or later, as the
  build does (it asked for 10.0.0), and for no Gurobi with
  `MILPSolver_GUROBI_RUNTIME`
- The files of the parameters of Gurobi written by `grb_pars`
  (`GRB<version>_maps.h`) no longer include the header of Gurobi, which
  they do not use, and those of CPLEX written by `cpx_pars`
  (`CPX<version>_maps.h`) give each parameter by its number, with its name
  in a comment, and no longer include the header of CPLEX

- `tools/install_milp_backends.sh` and `.ps1` take each backend at its latest
  release at run time (SCIP, MOSEK and Gurobi within the major.minor version
  of their cap), and at its fallback when the latest cannot be read, both
  from its record of `deps.tsv` of the umbrella, which they read by the
  helpers shared by every installer, in place of the version written in them;
  PETSc is taken within the minor version of PERMON

- `GRBMILPSolver` needs Gurobi 11.0.0 or later, as `GRBcopymodeltoenv()`,
  with which an environment refused by the license is replaced, is there
  only since that release; CMake asks for it
- breaking: the weight of the Variable of a `Block` is renamed its
  constraints weight [see `Block::set_constraints_weight()`], with no alias
  for the old names: `MILPSolver::variable_weight()` is
  `constraints_weight()` and `handles_variable_weight()` is
  `handles_constraints_weight()`, and a constraints weight other than 1 in
  a quadratic Constraint is refused saying that the Constraint is not
  separable by `Block`, the only kind in which the weight has a meaning

- `tools/install_milp_backends.sh` and `.ps1` pin HiGHS 1.16.1, SCIP 9.2.4
  and Gurobi 13.0.4, the latest patch releases of their versions, in place
  of 1.16.0, 9.2.1 and 13.0.1

- `MILPSolver::load_problem()` writes the entries of the columns of a linear
  problem in one pass over the rows, which gives them sorted by row and with
  the repeated occurrences of a variable in a row already summed, instead of
  looking for each variable in every row it is active in; the matrix is the
  same, but the load costs as much as the number of nonzeros rather than
  the sum of the squares of the lengths of the rows, which made the long
  rows of the DP formulation of `ThermalUnitBlock` the bulk of its
  generation time

- the Doxygen of `CPXMILPSolver`, `GRBMILPSolver`, `HiGHSMILPSolver` and
  `SCIPMILPSolver` lists the parameter of the engine onto which each
  parameter of `Solver` is mapped (as `MOSEKMILPSolver` already did), that
  their defaults are those of the engine, and how a parameter of the engine
  is given by its name in the `ComputeConfig` and which of the two names
  wins; that of `intUseCustomNames`, `intSingleBound`, `strProblemName`,
  `strOutputFile`, `add_mip_starts()` and of `intComputeDuals` of
  `SCIPMILPSolver` (with what it switches off in SCIP) says what they do
- the header of each back-end cites the paper that describes its engine
- each back-end is made a plugin by `smspp_backend()` of the core, which
  does what the macro of the module did; with the makefiles each back-end
  is declared by `SMSppSOplugin` of the core, and is a plugin of its own
  wherever the objects of the module go in its shared library [see
  `lib/makefile-shared` of SMS++]

- `DAQPMILPSolver` gives a new problem (loaded again after a Modification,
  or whose columns or rows have changed in place) with the same columns,
  Hessian and sense as the one DAQP is set up on to the workspace already
  set up, instead of setting DAQP up again: its rows are those of the old
  problem still there, in their order, followed by the new ones; if the
  constraints of the working set are the same, with the same coefficients
  and fixed or not as before, their factorization is kept and only the new
  rows and those whose coefficients change are transformed, so that each
  row that a separation adds (e.g., a cut) costs a product with the factor of
  the Hessian; otherwise the working set is factorized again from the
  constraints a new setup would start from, the factor of the Hessian
  being kept. `MILPSolver::refresh_dense_qp()` accepts the rows of a
  `DenseQP` in any order

- all the back-ends (`FASTQPAMILPSolver` included) derive from
  `MILPRelaxationSolver` instead of `MILPSolver`, so that the int
  parameters of their own start at `MILPRelaxationSolver::intLastAlgParMRS`
  and the string ones at `strLastAlgParMRS`; a parameter keeps its name.
  `FASTQPARelaxationSolver` redefines the methods of the `RelaxationSolver`
  that it has from `MILPRelaxationSolver`, with the same nodes, Changes and
  logs as before

- the default of `intMaxThread` of `PIPSMILPSolver` stays 0, i.e., the
  OpenMP runtime as it is, now that the default of `Solver` is 1; the other
  `:MILPSolver`s keep the default of the solver they wrap, whose 0 is the
  "as many as the solver sees fit" of `ThinComputeInterface`

- `GRBMILPSolver` defers the update of the GUROBI model after deleting
  dynamic columns to the next solve or read, translating the column indices
  of the calls in between to those of the model before the update, instead
  of updating it after every deletion; a deletion still updates the model
  first if one of its columns was added since the last update, and so does
  every deletion of rows, while an addition of columns makes the pending
  deletions effective first, since GUROBI given both in one update loses
  the basis; on the bundle master of a Benders decomposition with
  Lagrangian subproblems this takes 6% of the instructions off the run

- the tool `pips_pars` needs the path to PIPS-IPM++ by `-s`, and no
  longer looks for it in the environment variables `PIPSIPMPP_ROOT`,
  `PIPS_ROOT` and `PIPSIPM_ROOT`

- with the shared libraries each backend is a plugin of its own, linked to
  the library and to its solver only, which a program loads when it asks the
  factory for it, so that a program built with no solver runs with those
  that are there; with the static ones the backends are in the library, as
  before [see `smspp_plugin()` in `SMSppModule.cmake` of SMS++].

- `GRBMILPSolver::change_coefficients()` hands a group of one
  `Modification` to the one-by-one path, which does the same with nothing
  to pay for the group, and sums the deltas of the Objective of a larger
  group in a sorted vector rather than in a `std::map`: a Solver that
  evaluates a Lagrangian dual very often, as a subgradient method, paid
  that at every evaluation

- `GRBMILPSolver`, `CPXMILPSolver` and `SCIPMILPSolver` free the memory
  that their back-end keeps after the solve of an LP only with
  `intFreeWorkspace`, a new parameter of `MILPSolver`, 0 by default: the
  copy of the problem that frees it has no presolved problem and no
  factorization, and its next solve starts from the kept basis on the
  original problem, which may take far more iterations than a re-solve of
  the problem that the back-end has kept;
  `test_free_workspace` reads `LPPar-ws.txt`, with those three again with
  `intFreeWorkspace` 1

- the makefiles give the shared library of the module by default, a DLL on
  Windows, as CMake does, and its objects with `SMSppSTATIC` [see
  `lib/makefile-shared` of SMS++]

- `GRBMILPSolver` reads the objective coefficients that a `Modification`
  changes by a delta as of the last update of the model, with those written
  since laid over them, a column added since starting with a zero cost
  recorded among the latter, and adds rows and columns without updating the
  model, counting the index of a new column instead of reading it; only a
  deletion updates the model, before it if rows or columns have been added
  since, and once for all the rows or columns that a `Modification`
  removes: a stream of changes to the model, such as those of the master of
  a bundle method, no longer costs an update each

- `MILPSolver` executes the changes of the data issued one by one, outside
  a channel, by kind in one operation of the back-end, as it does inside a
  group, and the rows added by `Modification` that follow one another in one
  call; the dictionaries of the dynamic rows and columns are updated once
  for all those added or removed together, in O(n + k log k) rather than
  O(k n), the type of a `Modification`, of a `Function`, of a `Variable`
  and of a `Constraint` is found once for each dynamic type rather than by
  a `dynamic_cast` each time [see `memo_cast()` in `SMSTypedefs.h` of
  SMS++], in all the back-ends, and the column groups
  of many `Variable` are read by hash

- `CPXMILPSolver` keeps the basis of a solve in step with the rows and the
  columns added and removed since, reads the costs it changes by a range,
  and finds the columns and the rows of a model with quadratic rows by a
  binary search; `GRBMILPSolver` finds the column of a `ColVariable` among
  the auxiliary ones by a binary search; `HiGHSMILPSolver` adds the columns
  of a group with one call instead of one for each entry, keeps a copy of the
  costs instead of reading them back, and no longer gives HiGHS the whole
  Hessian when columns are added or removed; `MOSEKMILPSolver` gives MOSEK
  only the entries of the Hessian that change, and `SCIPMILPSolver` finds a
  quadratic term of the Objective by hash, checks the convexity only when
  the quadratic part changes, changes the weights in place instead of
  loading the problem again, and creates each row whole

- the library is kept in whoever links it by a source that calls its
  `SMSpp_force_load_` function, the tests and the tools take the static
  libraries whole by the `WHOLE_ARCHIVE` feature of CMake and copy the DLLs
  next to them only where there are any, and the installed run-time path is
  the one of `smspp_install_rpath()`, with no test on the system or on the
  compiler [see `SMSppModule.cmake` of SMS++]; CMake 3.24 or later is needed

- the batteries and the scripts that write the data are run by the `bash`
  that `SMSpp_BASH` finds, with the testers named by `$<TARGET_FILE>`, on
  every system

- the symbols of the static OSQP are kept local where the linker can do it,
  which is checked

- the find modules of HiGHS, MOSEK and SCIP look in the directories of
  every system and for the names of every platform, and import a DLL with
  its import library where they find one, with no test on the system or on
  the architecture; the one of SCIP keeps a `SCIP_ROOT` outside `/opt`,
  and the one of PIPS-IPM++ puts the MPI libraries in a `--no-as-needed`
  section where the linker has such sections, which is checked

- the tool `pips_pars` tells a file from a directory by
  `std::filesystem` instead of the POSIX `stat()`, so that it builds with
  every compiler

- `intMaxThread` of `PIPSMILPSolver` gives the threads to the OpenMP
  runtime only, by `omp_set_num_threads()`, from which PIPS-IPM++ takes
  them, and no longer writes `OMP_NUM_THREADS` in the environment, which
  needed a call of its own on each system

### Removed

- the branch of `GRBMILPSolver::change_coefficients()` for the changes of
  a `DQuadFunction`, which never reach it (the batch only takes
  `C05FunctionModLin`)

- `cmake/FindCPLEX.cmake` and `cmake/FindGUROBI.cmake`, the ones of the core
  being used

### Fixed

- `tools/install_milp_backends.sh` registers with the loader (and writes
  into the `--env-file`) the libraries of SoPlex that it builds for
  SCIP 10, which those of SCIP load, so that a program linked to SCIP
  (e.g., `smspp_plugin_names`) no longer fails to find
  `libsoplexshared.so`

- the build job closes a cache saved by a job run with the umask 0000 of
  the docker executor of GitLab, whose directories were writable by anyone
  (the umask of the image, and the sticky bit on the directory of the
  builds, come from `ci/runner.yml` of the umbrella): SMS++ read no plugin
  table there, no :MILPSolver was in the factory, most tests were skipped
  and `test_partial_solution`, `test_cpx_runtime` and `test_grb_runtime`
  failed

- In a maximization, `write_dual_solution()` gives the reduced cost of a
  column to the bound the column is at: the side was chosen by the sign of
  the reduced cost as in a minimization, while in a maximization it is
  <= 0 at a lower bound, so that with two one-sided `OneVarConstraint` the
  dual went to the other bound, and with only the bound the column is at
  `get_dual_solution()` threw "invalid dual value"; the side is now chosen
  by the sign of the reduced cost times the sense, the dual is still minus
  the reduced cost, as the sign convention of `RowConstraint` for a
  maximization wants. This is for every back-end, which all hand
  `write_dual_solution()` the reduced costs of the problem with its sense;
  `test_reduced_costs` checks it on max -x and max x.

- In a maximization, the unbounded dual direction that `get_dual_direction()`
  writes in the `Block` is in the convention of a maximization, as the dual
  solution is (`RowConstraint`): the back-ends give the certificate as for a
  minimization, whatever the sense, and it was written as it was, with the
  opposite sign of the optimal duals on the same row, so that a
  `BendersBFunction` of a maximization, which reads it as a dual solution,
  got no coefficient from it. `write_dual_solution()` takes whether it is
  given a direction, and in a maximization it changes the sign of the
  multipliers of a direction, each reduced cost going to the same bound as
  in a minimization; `test_farkas` checks that the certificate changes sign
  with the optimal duals in a maximization.

- In a maximization, `MOSEKMILPSolver::get_dual_direction()` gives the
  certificate of MOSEK as for a minimization, as the other back-ends do:
  MOSEK gives it in the sign of the dual of the problem as it is posed,
  opposite in a maximization, so that `write_dual_solution()` changed its
  sign a second time and the direction written in the `Block` had the sign
  of a minimization, and the value of the certificate
  (`get_dual_direction_value()`) was negative. `y`, `slc`, `suc`, `slx`,
  `sux` and the `doty` of the cones are now taken with the opposite sign
  in a maximization; `test_farkas` also checks that the value of the
  certificate is positive in a maximization, and `test_cone` that the
  certificate of an infeasible program with a cone, duals of the cone
  included, changes sign from a minimization to a maximization.

- `ClarabelMILPSolver` gives the Farkas certificate and the unbounded ray,
  which `has_dual_direction()` and `has_var_direction()` denied after any
  solve, as they asked that the solver of Clarabel be not up to date with
  the data instead of that it be; in a maximization, the duals of the
  `ConeConstraint` in the certificate are in the convention of a
  maximization, as those of the rows.

- On macOS, a program linked with MOSEK 12.0 no longer fails to start with
  "Library not loaded: libmosek64.12.0.dylib": the library of MOSEK 12.0
  has a bare install name, not under `@rpath/` as the one of 11.2, which
  makes macOS ignore the run path of the program. `FindMOSEK` does not
  change the installation of MOSEK, but on macOS it reads the install name
  of the library with `otool -D` and, when it is neither under `@rpath/`
  nor the path of the library itself, warns with the commands that fix it
  once (by `smspp_check_install_name()` of the core, which `FindGUROBI`
  uses too; with an older core there is no check)
  (`install_name_tool -id @rpath/<library> <library>`, then `codesign
  --force --sign - <library>`), and with the one that takes the libraries
  out of the quarantine of an archive downloaded by a browser (`xattr -d
  com.apple.quarantine`, after checking its SHA-256);
  `tools/install_milp_backends.sh --backend=mosek` applies the first two
  itself on macOS, also to a MOSEK it installed before

- On macOS, `tools/install_milp_backends.sh` sets the install name of the
  libraries of MOSEK, Gurobi and Clarabel in the same way
  (`macos_set_install_name`): only when it is not the one wanted already,
  and always followed by the ad hoc signature, which the change
  invalidates and without which Apple silicon does not load the library.
  The library of Clarabel, whose install name was set with no new
  signature, is now signed again, and the one of Gurobi is fixed also in a
  Gurobi installed before, not only in a new one

- `HiGHSMILPSolver` gives the rows with no finite side a free slack
  (`bind_free_rows()`) also on a continuous QP solved by an interior point
  (`ipm_on_continuous()`), as it did on an LP: HiPO builds the problem of a
  QP as IPX that of an LP, and HiGHS up to 1.15.1 reads past the end of
  its list of free rows (ERGO-Code/HiGHS#3319), which on a QP corrupted the
  heap (a double free in `hipo::PreprocessEmptyRows::apply()`) on 99 of
  the 2496 cases of the battery `batch` of the tester of
  `MasterProblemBlock`, which HiPO now solves all

- `tools/install_milp_backends.sh` builds HiGHS with
  `BUILD_SHARED_EXTRAS_LIB=OFF`, which links HiPO and its BLAS into
  `libhighs`: HiGHS 1.15 puts them by default in a library of their own,
  `libhighs_extras`, which it loads at run time from the directory of
  `libhighs` and which its install leaves out, hence `solver hipo` (e.g.,
  `MPBCfg-HiGHS.txt` of the tester of `MasterProblemBlock`) ran the active
  set of HiGHS, printing that HiPO is not available. The new
  `test_highs_hipo` checks that a convex QP is solved by HiPO when
  `solver hipo` asks for it

- `HiGHSMILPSolver` takes a continuous QP that the active set of HiGHS
  calls optimal with a value or a primal-dual objective error that is NaN
  as not solved, and makes the attempts of `QPWorkaround` on it, at the end
  of which it returns `kError` if none solves it: the active set (up to
  1.15.1 at least) goes through iterates whose value is NaN on some masters
  of a bundle method and ends them optimal at a point that is not the
  optimum, which was returned with `kOK` (the comparison with
  `QPObjectiveError` being false on a NaN), e.g., in 53 of the 2496 cases
  of the battery `batch` of the tester of `MasterProblemBlock` with a
  HiGHS without HiPO

- `PIQPMILPSolver` is compiled with PIQP header-only in a build with
  AddressSanitizer, where it was linked to the compiled library of PIQP
  when there is one: under AddressSanitizer Eigen does not take the memory
  of `malloc()` as aligned and frees it by its own `aligned_free()`, hence
  each solver of PIQP, whose vectors the library had allocated by
  `malloc()`, ended in a heap-buffer-overflow at its destruction (e.g., in
  `test_dynamic_bounds`). The CMake build finds it out by compiling with
  the flags of the build type (`MILPSolver_PIQP_ASAN`)

- The bounds of the columns that `MILPSolver::write_dual_solution()` gives
  the reduced costs to follow the dynamic `OneVarConstraint` added and
  removed after the load also in `CPXMILPSolver`, `GRBMILPSolver`,
  `HiGHSMILPSolver`, `SCIPMILPSolver` and `MOSEKMILPSolver`:
  `dynamic_modification()` records them before `add_dynamic_bound()` and
  `remove_dynamic_bound()` (the new `add_column_bound()` and
  `remove_column_bound()`), which these back-ends do not call and which
  did it only when `lb` was kept; an added bound got no dual, and a
  removed one, which dies with its Modification, had its dual written into
  freed memory by the next `get_dual_solution()`. `test_dynamic_bounds`
  checks the duals after an addition and a removal with every back-end
- `MILPSolver::write_var_solution()` leaves a fixed `ColVariable` as it
  is, rather than writing the value of the back-end into it: an
  interior-point back-end such as `ClarabelMILPSolver` gave a column fixed
  at 0 a value of -1e-6, which `ColVariable::set_value()` refused by
  throwing
- `MILPSolver::index_of_static_variable()` tells whether a `ColVariable`
  is in a run of static columns by its address: the distance of two
  pointers into different arrays, which it took, is undefined, and could
  make a `ColVariable` that is not a static column one of them

- `GRBMILPSolver` with `intUseCustomNames` 0 loads the rows that follow a
  ranged row as they are: the rows of each group between two ranged ones
  were given to GUROBI from the wrong place of the matrix, so that every
  group but the first had the coefficients of other rows; `test_dynamic`
  compares `GRBMILPSolver` with and without the names (`LPPar-dynamic.txt`,
  of which it takes the first three Solver the build has)

- `PERMONMILPSolver` no longer fixes a variable whose two bounds coincide
  by an equality of PermonQP: the variable is left out of the problem of
  PermonQP, its value going to the sides of the rows and to the linear
  term (`MILPSolver::DenseQP`), and so is a row left with no other
  variable, the problem being `kInfeasible` if the fixed variables violate
  its sides by more than `dblFAccSol`; a problem whose variables are all
  fixed is solved without PermonQP. A row on fixed variables alone, e.g.,
  the row of the first master problem of a `BundleSolver` whose three
  variables are fixed, was the sum of their equalities, which made the
  equalities of PermonQP linearly dependent and the solve end on a NaN
  (`kError`)

- `HiGHSMILPSolver` no longer raises to 2e-9 a row coefficient in (0, 1e-9],
  e.g., a zero up to rounding: HiGHS takes it as 0

- `CPXMILPSolver::new_var_solution()` gives as the value of a solution of
  the pool of CPLEX that of its x, computed on the objective, and leaves
  out a solution whose x is that of one before it: in the pool of a MIQP
  CPLEX may have the same x twice, once with the value of another point,
  so that the solution written was not worth the value given and repeated
  an earlier one

- `constraints_weight()` goes up by the fathers in the problem, as the
  weights of the `Objective` do, and not by `get_f_Block()`: it threw "the
  Block are not in the same tree" on the master problem of a `BundleSolver`
  if that of another one has the same easy component, with a constraints
  weight other than 1

- `SCIPMILPSolver::has_dual_solution()` returns false after a MIP solved as
  such, which has no dual solution, instead of throwing when
  `intComputeDuals` is 0, so that `get_Solution()` of a MIP works

- `reoptimization/enable` set in the `ComputeConfig` of a
  `SCIPMILPSolver` is `intReoptimize`: set to 1, SCIP read after the first
  change of the problem the reoptimization data of the transformed problem
  that it had freed, and setting it once the problem was transformed
  aborted

- the tests delete the `Objective` and the containers they give to an
  `AbstractBlock` (`OwnBlock` and `owned()` of `test/test_common.h`),
  neither of which an `AbstractBlock` deletes, and the `Block` they left
  undeleted; `test_rounding` writes its off-diagonal term in the lower
  triangle, which a `QuadFunction` asks for and the Debug build checks

- `GRBMILPSolver::set_linear_objective()`, `set_quadratic_objective()` and
  `set_matrix_coefficients()` took the column of the base for that of
  GUROBI, which differ once a dynamic column comes after the slack of a
  ranged or free row: the costs that the feasibility pump writes
  (`write_obj_coefs()`) went, for such a column, to a slack

- `GRBMILPSolver::load_problem()` freed, in a model with quadratic rows,
  the slack of a free row counting among the linear rows of GUROBI the
  quadratic rows with a linear part, which are quadratic constraints: the
  slack of the next free row was freed in its place, and that of the last
  one was read past the end of the map of the slacks

- `tools/install_milp_backends.ps1` stops when `choco install` fails,
  in place of going on without the package

- `MILPRelaxationSolver::compute()` holds the mutex of the `Solver` also
  after `MILPSolver::compute()`, while it records the pseudocosts and runs
  the feasibility pump [see `Solver::compute()`]

- a `ColVariable` in the `DQuadFunction` of the `Objective` of two `Block`
  lost the coefficients of the other `Objective` when it left one of them:
  `CPXMILPSolver`, `GRBMILPSolver`, `HiGHSMILPSolver`, `MOSEKMILPSolver`
  and `SCIPMILPSolver` set both its coefficients to 0, and
  `SCIPMILPSolver` overwrote its linear one with that of the `Function` it
  entered; besides, `MOSEKMILPSolver` wrote in the Hessian the quadratic
  coefficient of a changed `Function` alone: it now adds the differences,
  as the other back-ends do, a sum that brings a diagonal entry back to 0
  up to the rounding being 0 (`add_to_diagonal()`). The change of the
  coefficients of a `DQuadFunction` is now applied also to a `Variable`
  that a later `Modification` in the same queue removes from it, which
  all of them dropped (and the group of `Modification` of
  `GRBMILPSolver` then gave the next `Variable` the delta of the dropped
  one), as the removal takes away the coefficients that the `Variable` has
  then
  (`MILPSolver_ObjectiveWeight_test/batch-weight` of tests, whose
  solvers disagreed and whose SCIP did not end). A removal now takes away the
  coefficients that the `Modification` carries (the new protected
  `removal_deltas()`), and otherwise the back-end sets them to the sums
  over all the `Objective` (the new protected `objective_coefficients()`);
  `HiGHSMILPSolver` and `MOSEKMILPSolver` take away the differences also
  from a `QuadFunction`, whose off-diagonal terms alone they drop, as
  writing the sums would count twice a term that a later `Modification`
  in the same queue adds back (`test_quad_modify`), and
  `HiGHSMILPSolver` and `SCIPMILPSolver` take as 0 a coefficient that a
  difference brings back to 0 up to the rounding, a residue being enough
  for a convex objective to look not convex;
  `test_shared_objective` checks it on every back-end, also with the
  changes processed in a row

- The feasibility pump of `MILPRelaxationSolver` is within `dblMaxTime`:
  each of its solves called `MILPSolver::compute()`, which started the
  time again, so that the pump could last `intPumpIter` times the limit.
  The solves of the pump and the one of the relaxation after it count from
  the start of the `compute()` of `MILPRelaxationSolver` (the new protected
  `MILPSolver::f_keep_start`), the pump keeps for the last one as long as
  that `compute()` has taken, and at least a tenth of `dblMaxTime` (the
  new protected `MILPSolver::f_time_reserve`, which `time_left()`
  subtracts, and `time_spent()`), and it does not start if no more than
  that is left; `test_pump_time` checks it on a MIP with no integer
  solution, where the pump would never stop

- `GRBMILPSolver` solves again from scratch by the primal simplex a
  continuous QP that the solve of `compute()` calls infeasible, or
  infeasible or unbounded, before it tells the two apart with
  `DualReductions` 0, and believes the first answer only if the primal
  simplex does not overturn it: the dual simplex of Gurobi 13.0 called
  infeasible or unbounded a master problem of the `BundleSolver` of a
  `PrimalProximalHeur` (UCBlock, AC network over 24 hours) whose
  subgradients have components from 1e-11 to 1e+2, after 24787 iterations
  from the previous basis and as many from scratch, while the primal
  simplex from scratch solves it in 964; before, the solve from scratch of
  such a QP kept the dual simplex

- `GRBMILPSolver` solves an infeasible or unbounded continuous model again
  for its certificate when the certificate is asked for, by the first of
  `has_dual_direction()`, `get_dual_direction()`, `has_var_direction()`
  and `get_var_direction()` after `compute()` (the new protected
  `ensure_certificate()`), and no longer in every `compute()` that finds
  the status: the master problem of a `BundleSolver`, which reads only
  the status, gave to it the rest of its `dblMaxTime` on the QP above.
  The solve is given what that `compute()` had left of `dblMaxTime`, and
  is not run if the model has changed since; `test_certificate` checks
  that it runs once, after `compute()`

- A `OneVarConstraint` on a column of `MILPSolver` that is of a `Block` out
  of the problem, i.e., of a sub-`Block` given to `set_excluded_blocks()`
  or of a `Block` out of the tree of the `Solver`, is ignored, as an
  `FRowConstraint` of it is: `get_problem_lb()`, `get_problem_ub()`,
  `block_bounds()` and `get_active_bounds()` take only those of a `Block`
  of the problem, by the new protected `cast_bound()` on `is_mine()`.
  Before, it entered the bounds of the column at the load and stayed
  there, its `Modification`s being dropped, and with them the check of the
  optimality conditions and the safe bound; it counted for
  `intSingleBound`, and `get_dual_solution()` wrote its dual.
  `block_bounds()` is no longer static (`test_foreign_bounds`)

- The branching of `MILPRelaxationSolver` reads the bounds of the problem
  only, as `get_problem_bounds()` does: a `OneVarConstraint` of a `Block`
  out of the problem, or relaxed, is not a bound of the column. Before,
  the undo of a change of a bound written in the solver only took the side
  of the first `BoxConstraint`, `LBConstraint` or `UBConstraint` of the
  variable, whatever its `Block` and even if relaxed, and wrote it in the
  column if tighter, where it stayed after the backtrack, cutting off
  solutions of the rest of the tree; and `node_bounds()` intersected all of
  them, so that the "down" child of a variable whose lower bound came from
  such a Constraint was its fixing, and the rounding, the feasibility pump
  and `fixed_fraction()` read wrong bounds. The new private `side_bound()`
  finds the Constraint by `cast_bound()`, and `node_bounds()` starts from
  `get_problem_bounds()` (`test_foreign_branching`)

- the weight of the `Objective` of a sub-`Block` is the product of those
  along the sub-`Block` from the `Block` of the `Solver`, as with
  `get_nested_Blocks()`, and so is the set of the `Block` below one whose
  weights change: they went up along `get_f_Block()`, which a `Solver` may
  have changed meanwhile, as `BendersBFunction` does with its subproblem
  and `LagrangianDualSolver` with its components, and a `Block` whose
  father was not in the tree got weight 1 times its own, silently

- `dblMaxTime` is the limit of the whole `compute()`, and no longer of each
  solve of the back-end in it: `GRBMILPSolver` gave the whole `TimeLimit`
  to every solve of one `guts_of_compute()` (the one that tells infeasible
  from unbounded with `DualReductions` 0, the one from scratch, the one of
  the certificate, the barrier after the simplex, ...), so that the master
  problem of a `BundleSolver`, 4 solves of which ran in one call, took
  1382 s with 927 s left. The time counts from the start of `compute()`,
  and the new protected `MILPSolver::time_left()` gives each solve what is
  left of it: so do `GRBMILPSolver::optimize_model()`, the new
  `CPXMILPSolver::within_time()` around every optimizer of CPLEX, the runs
  of HiGHS, the solve of SCIP, the optimizations of MOSEK and the solves
  of DAQP, OSQP, Clarabel, qpOASES and FASTQPA, which also count the load
  of the problem and the solves of `compute()` itself (again without the
  estimate, the passes of the cut separation)

- `MILPRelaxationSolver` reads the `Block` under its read lock wherever it
  does after `MILPSolver::compute()` has given back its own: the
  integrality of the variables and, for `intRoundRelaxation`, their bounds,
  the `Objective` and the rows when the solution is first read
  (`has_true_var_solution()`, `get_true_lb()`, `get_true_ub()`,
  `get_true_var_solution()`, `get_true_solution()`, `branch()`), the bounds
  and the paths of the variables in `branch()` (strong branching included),
  and the variable, its bounds and its `Constraint` when `apply()` writes a
  bound in the solver; before, another thread could change the `Block`
  meanwhile. `test_rounding` checks that `branch()` waits for a `Block`
  that another thread has `lock()`-ed

- `MILPRelaxationSolver::compute()` takes the sense of the objective from
  the problem that `MILPSolver::compute()` has just solved, read from the
  `Block` under its lock, instead of reading it from the `Block` after the
  lock is given back, when another thread may be changing it

- `MILPSolver::compute()` keeps the `Block` `lock()`-ed for the whole
  solve also when the back-end may set `check_tol`, which the new
  protected virtual `may_check_solution()` says (`HiGHSMILPSolver` on a
  continuous QP, while `QPWorkaround` is true), and takes the lock for the
  check if a `Modification` of the call has made the model one that it did
  not foresee, a solution that cannot be checked being `kError`: with
  `dblKKTTol = 0` and `intSafeBound = 0` the `Block` was only
  `read_lock()`-ed for the load, and the check that `check_tol` asks for
  wrote the solution and the duals in it with no lock; `test_check_lock`
  (where HiGHS is) checks the lock in the solve of a QP and of an LP, and
  the check of both with `check_tol` set after the solve

- `SCIPMILPSolver` lets no exception cross SCIP: one of the separation in
  the callbacks of its constraint handler (`scip_sepalp`, `scip_enfolp`,
  `scip_check`), or of a handler of `eProgress` in its event handler, went
  up through the C code of SCIP; the first one is kept, SCIP is
  interrupted, and `compute()` throws it again once `SCIPsolve()` has
  returned, the transformed problem freed so that the next solve starts
  over; `test_lazy_dynamic` checks it, its separation throwing once on
  every `:MILPSolver` of `MILPPar-lazy.txt`

- The base `MILPSolver::get_col_solution()`, which `MOSEKMILPSolver`,
  `PIPSMILPSolver` and the QP back-ends that read no column of their own
  use, locks the `Block` with the identity of the `Solver` (unless it owns
  it already) while it writes the solution in its `Variable` and reads it
  back, and throws `std::runtime_error` if it cannot: `branch()` of
  `MILPRelaxationSolver` called it with no lock, and wrote the `Block`
  while another thread could read it

- `MILPSolver::can_create_threads()` keeps the fewest threads that have
  failed to live together, and answers false for as many or more with no
  thread created: `HiGHSMILPSolver` and `MOSEKMILPSolver` ask it at every
  solve, and once it had failed it created and joined the threads again
  each time, as in `LagBFunction_test -e 9 -k 1023 -N 2 -f -2 -t 1 -d 3`
  (tests) under `ulimit -v 8000000` on a machine of 384 cores, where the
  `HiGHSMILPSolver` of each `LagBFunction` asks for 192: 1306 s, 1293 of
  them of system time, against 21 s now and 28 s with no limit (one run
  each, on a loaded machine)

- The loop of the separation of `MILPSolver::compute()` (`intRelaxIntVars`
  = 2) and `separate_in_callback()` take the new `Modification` as those
  after a mark of the queue, read in one step under its active lock [see
  `Solver::mods_after()` of SMS++], and no longer by its length read at
  two moments: an `NBModification` from another thread followed by as
  many `Modification` as were there before left the length as it was, and
  the new rows went unseen; `Concurrency_test` of SMS++ checks
  `mods_after()` on that sequence

- `PIPSMILPSolver::set_Block()` initializes MPI once by a
  `std::call_once`, so that two `PIPSMILPSolver` given a `Block` in two
  threads no longer both call `MPI_Init_thread()`

- `PIPSMILPSolver` sets the OpenMP threads of `intMaxThread` only for the
  load and the solve, and then puts back the number that the calling
  thread had, in place of leaving it changed for the OpenMP regions that
  the caller opens afterwards; the new `test_pips_threads` checks it

- `HiGHSMILPSolver` gives back the option "threads" of HiGHS also when its
  run on one thread throws something else than `std::system_error` (say,
  `std::bad_alloc` under a limit on the address space), and so does
  `CPXMILPSolver` with `CPXPARAM_Threads` when its solve on one thread
  throws, as `MOSEKMILPSolver` did: before, the exception left it at 1,
  and `intMaxThread` read 1 afterwards

- `test_thread_limit` runs no solve with little room in the address space
  where the limit leaves less than it is meant to, as it does where the
  address space of `/proc/self/statm` is not the one that the limit counts
  (WSL 1), or where a back-end runs out of memory under it before it
  creates its threads: HiGHS threw `std::bad_alloc` in WSL

- `test_thread_limit` is built, by CMake and by `test/makefile`, only
  where the compiler finds `<sys/resource.h>`, whose `setrlimit()` it
  uses: the makefile built it everywhere, and the build by make failed on
  Windows under MSYS2

- `Solver::has_Solver()` answers false for `MOSEKMILPSolver`,
  `GRBMILPSolver` and `CPXMILPSolver` where the library of the back-end is
  there and its license is not: `MOSEKMILPSolver::static_initialization()`
  checks the license out on the shared environment, the function that
  `GRBMILPSolver` gives the factory starts the shared environment, and
  that of `CPXMILPSolver` opens an environment of CPLEX, the environment
  of MOSEK and of Gurobi being kept for the Solver that come next. The
  tests then pass over an unlicensed back-end as over a missing one,
  rather than failing every solve of `MOSEKMILPSolver`; `test_dual` and
  `test_quad_modify` ask `Solver::has_Solver()` rather than catching the
  exception of `new_Solver()`, and the new `test_msk_license` checks
  `MOSEKMILPSolver` with no license

- `test_free_workspace` compares the values of a Solver with those of the
  first one only if the first one has them, rather than reading past the
  end of its empty solution (a segmentation fault) when its solve fails,
  as that of an unlicensed `MOSEKMILPSolver` did; `test_rounding` includes
  `Solution.h`, the `Solution` it deletes having been of incomplete type

- `MILPSolver::compute()` with `intRelaxIntVars` = 2 reads the length
  of the queue of the `Modification` under its active lock in the loop of
  the separation, as `separate_in_callback()` does, and a queue that an
  `NBModification` has cleared counts as all new

- `MILPSolver::separate_in_callback()` reads the queue of the `Modification`
  under its active lock (a `FlagLock`), and counts it rather than keeping an
  iterator: `add_Modification()` may come from any thread, also one that
  holds no lock of the `Block`, and an `NBModification` clearing the queue
  invalidated the iterator

- `CPXMILPSolver` and `GRBMILPSolver` keep the context of the callback per
  thread, with the `:MILPSolver` whose callback it is, instead of in a member
  that the callbacks running at once in several threads of the back-end
  wrote over each other; `get_lb()`, `get_ub()` and the other methods that
  ask about the current node use it only if the callback is theirs, and the
  one of an enclosing callback (of another `:MILPSolver`, solving inside a
  separation) comes back when the call ends

- `HiGHSMILPSolver::callback()` throws nothing: an exception of the
  separation (or of HiGHS), which crossed HiGHS, is kept, HiGHS is asked to
  stop, and `compute()` throws it again once `Highs_run()` has returned

- `GRBMILPSolver::callback()` throws nothing: an exception of the
  separation (or of Gurobi), which crossed Gurobi, is kept, Gurobi is
  stopped, and `compute()` throws it again once `GRBoptimize()` has returned

- `CPXMILPSolver::callback()` throws nothing: an exception of the
  separation (or of CPLEX), which crossed CPLEX, and in one of its threads
  ended the program, is kept, CPLEX is stopped, and `compute()` throws it
  again once `CPXmipopt()` has returned

- `MILPSolver::compute()` gives back the mutex of the `Solver` (after the
  lock of the `Block`) also when the back-end throws in
  `guts_of_compute()`, which left both taken

- The lock of the `Block` is given back on every way out (by the
  `BlockLock` of SMS++): by `MILPSolver::compute()` also when the back-end
  throws, by `check_status()` also when it refuses a `Constraint` or a
  `Variable`, by the separation callbacks of `CPXMILPSolver`,
  `GRBMILPSolver` and `HiGHSMILPSolver` also when the back-end refuses to
  give the solution, together with their mutex, which also the failure to
  lock the `Block` left locked, and by `get_true_solution()` of
  `MILPRelaxationSolver` and `FASTQPARelaxationSolver` also when writing
  the solution throws; `SCIPMILPSolver` records whether its callback has
  locked the `Block`, which it never unlocked, gives the mutex back when the
  `Block` cannot be locked and both when the separation throws; the
  `get_true_solution()` lock the `Block` with the identity of the `Solver`
  [see `Solver::id()`], and `test_rounding` checks a `Block` that the
  `Solver` owns and one that another entity of the same thread owns

- `GRBMILPSolver` and `CPXMILPSolver` build again with
  `MILPSolver_GUROBI_RUNTIME` and `MILPSolver_CPLEX_RUNTIME`: the lists of
  `GRBMILPSolverAPI.h` and `CPXMILPSolverAPI.h` have `GRBdelqconstrs()`,
  `CPXdelqconstrs()`, `CPXgetnumqconstrs()`, `CPXERR_THREAD_FAILED` and
  `CPXPARAM_MIP_Tolerances_LowerCutoff` / `UpperCutoff`, which the code
  uses, and `GRBMILPSolver::grb_sense()` is defined in the source, where
  the constants of Gurobi are

- `MILPSolver::objective_function_modification()` adds the differences of
  a `C05FunctionModLin` on a `DQuadFunction` (or `QuadFunction`)
  Objective to the linear coefficients of the columns, as it does on a
  `LinearFunction` and as `modification_in_place()` does already: it threw
  "unknown type of Objective Function", in a back-end that neither
  overrides it nor loads the problem again at a `Modification` (none of
  those in the module). `test_quad_modify` changes the linear coefficients
  and the diagonal of the Objective as well

- `PERMONMILPSolver` can be used by several threads at once: PETSc (and
  MPI under it) is initialized once in the process even when two of them
  start their first solve together, and the calls to PETSc of all of them
  (the initialization, the solve and the destruction of the objects of
  PETSc), together with the message of the first error of PETSc, are
  serialized by one lock, since PETSc is not thread-safe; before, two
  concurrent `compute()` could both initialize PETSc and race on its
  state

- The state of the backends seen out of `MILPSolver` is the one built: an
  option `MILPSolver_USE_<X>` stays ON in the cache when its library is
  not found (so that a later run finds it once installed), and a module
  of the umbrella reading it took the backend for built. The property
  `MILPSolver_BACKENDS` of the target, exported with the package, lists
  the backends built, for a generator expression that holds also in a
  module configured before `MILPSolver`; the directories added after it
  see the options turned OFF, and the configuration prints the backends
  built

- `MILPSolver` refuses [see `refuse()`] a problem with a Variable that is
  not a column in a quadratic row (`read_quad_row()`), off the diagonal of
  a quadratic Objective (`scan_objective()`) or in a `ConeConstraint`
  added by a `Modification`, as it does with the other problems that it
  does not take: it threw `std::invalid_argument` with the problem half
  loaded, which the next `compute()` solved without the row or the cone.
  `test_quad_row_modify` checks it with the row at the load and added, and
  with the cone added

- `CPXMILPSolver` solves again on one thread a problem whose threads
  CPLEX cannot create (`CPXERR_THREAD_FAILED`, the process or its user at
  its limit of threads or of address space, as on a machine under heavy
  load), restoring `CPXPARAM_Threads` afterwards
  (`solve_or_one_thread()`, around `CPXmipopt()`, `CPXlpopt()`,
  `CPXqpopt()` and `CPXbaropt()`): `compute()` returned `kError` +
  `CPXERR_THREAD_FAILED`, i.e., 1252, which reads as
  `CPXERR_NEED_OPT_SOLN`, at every solve for as long as the limit held, as
  in `batch-weight` (tests) on a loaded machine. `test_thread_limit`
  solves a QP with the limit on the processes of the user at 1

- A Variable in a row or in the Objective that is not a column of a
  `:MILPSolver`, of a sub-Block given to `Solver::set_excluded_blocks()`
  or of a Block out of the tree of the Solver, is a constant at its current
  value, as `Solver::compute()` says: its terms go in the constant of the
  Objective and shift the sides of the rows (`read_row_sides()`),
  `compute( true )` loads the problem again if its value has changed, and
  so does a `Modification` of such a row or Objective or bringing such a
  Variable in (`outside_terms_change()`); the KKT check and the safe bound
  count it. `scan_objective()` wrote its coefficient out of the vector of
  the Objective, and the rows of an LP left it out as if it were 0; in a
  quadratic row, off the diagonal of a quadratic Objective or in a
  `ConeConstraint` it is refused with `std::invalid_argument`
  (`test_outside_vars`)

- The base `MILPSolver` keeps the cost of a column the sum of its
  coefficients in all the Objective it is in: a change of the Objective of
  one Block that gives no difference to add (the constant, by its shift,
  goes in the constant) and the removal of a Variable from it load the
  problem again, where they wrote the coefficients of that Objective alone
  in the columns, or left the removed one there (`test_objective_sum`)

- The check of the optimality conditions of `MILPSolver` (`dblKKTTol`,
  `intSafeBound`) leaves a relaxed row out of the primal residual and
  takes its sides as infinite in the dual part, as the back-end has it
  free: a solution violating a relaxed row failed the check, and
  `compute()` returned `kError` (`test_outside_vars`)

- `MILPSolver::compute()` returns `kError`, with the reason on
  `std::cerr`, when `guts_of_compute()` throws `std::system_error`, as
  `std::thread` does when the back-end cannot create its threads: the
  exception left `compute()` with the Solver and the Block still locked.
  `HiGHSMILPSolver` runs HiGHS on one thread when the scheduler of HiGHS
  cannot create its threads, which it tries before HiGHS does, or when
  the scheduler throws all the same, giving `threads` back afterwards
  (`run_highs()`): the first solve of a process at its limit of threads
  threw `std::system_error` if no thread of the scheduler could be
  created, and ended the process with `std::terminate()` if some could, as
  in `batch-weight` (tests) under `ulimit -v`. `test_thread_limit` solves
  its QP with `HiGHSMILPSolver` too. A failure of this kind in a thread of
  the back-end other than the calling one cannot be caught, and
  `std::terminate()` ends the process

- `MOSEKMILPSolver` runs MOSEK on one thread when the threads of its pool
  cannot be created, which it tries before MOSEK does unless the pool is
  known to have as many already, giving `MSK_IPAR_NUM_THREADS` back
  afterwards: the pool of the TBB of MOSEK threw `std::runtime_error`
  (`pthread_create has failed`) or `std::bad_alloc` from a thread of its
  own, and `std::terminate()` ended the process, as in `batch-weight`
  (tests) with `ulimit -v 4000000`, or MOSEK ended it with status 255 when
  no thread could be created. The check of `HiGHSMILPSolver`, which creates
  the threads and holds them together, is the new protected
  `MILPSolver::can_create_threads()`, used by both. `test_thread_limit`
  solves its QP, now of 30 variables, with `MOSEKMILPSolver` too, and also
  with the limit on the address space 16 MB over what the process uses

- `SCIPMILPSolver` returns `kError` when `SCIPsolve()` fails (say, out of
  memory), whose return code went unread: the status and the solution of
  the failed solve were read as those of a finished one

- A relaxed `OneVarConstraint` is no longer a bound of the problem in any
  `:MILPSolver`: the bounds of its column are those of the `ColVariable`
  intersected with the ones of the other `OneVarConstraint` on it that are
  not relaxed, at the load (`block_bounds()`, `get_problem_lb()`,
  `get_problem_ub()`) and when the `ConstraintMod` that relaxes or
  enforces it comes, which went unread and now reaches
  `bound_modification()` of the back-end as a change of both sides
  (the new protected `relaxed_bound_modification()`), also in place;
  `write_dual_solution()` gives it a zero dual. The back-ends solved the
  problem with the relaxed bounds still there (`test_free_rows`)

- `GRBMILPSolver` read in its callback the first columns of the model as
  those of the `Block`, so that the separation saw in a column added after
  a ranged row the value of the slack of that row: it takes the slacks out
  now [see `grb_to_cols()`]. The new `test_lazy_dynamic` checks it

- `CPXMILPSolver` and `GRBMILPSolver` threw on a quadratic row that their
  solver does not take, at the load or when it is added, without marking
  the problem refused, so that the next `compute()` solved the problem
  without the row: they refuse it now [see `refuse()`], with the same
  `std::invalid_argument`. `test_quad_row_modify` checks it on a ranged
  quadratic row with no linear part, which `CPXMILPSolver` refuses

- `HiGHSMILPSolver` threw on a problem with quadratic rows at the load
  without marking it refused, so that the next `compute()` solved what had
  been loaded of it: it refuses it now [see `refuse()`], with the same
  `std::runtime_error`, as the other back-ends that do not take quadratic
  rows do. `test_quad_row_modify` checks it on each of them

- `MILPSolver` loads right a problem refused before [see `refuse()`] once
  a Modification has made it acceptable: the load that refused it, e.g.,
  that of `MOSEKMILPSolver` refusing quadratic rows with a cone, left the
  vectors of the model filled, so the next load added the objective to the
  old one, and the Modification that made it acceptable reached the
  problem just loaded, which had it already (the removal of a row it did
  not have threw). Now `load_problem()` starts from empty vectors, and the
  Modification issued before the load are ignored, as after any other
  load. `test_quad_row_modify` checks it

- `SCIPMILPSolver` asked SCIP for the Farkas value of a quadratic row,
  which SCIP has only for a linear one: `has_dual_direction()` answered
  true on any infeasible problem with quadratic rows, and
  `get_dual_direction()` wrote 1e99 in those rows, with an error of SCIP
  for each. Only the linear rows are asked now, the others getting 0.
  `test_qcp_dual` checks it

- `SCIPMILPSolver` lost a MIP start given after a solve, which SCIP does
  not take once the problem is transformed, with an error in the output:
  `add_mip_starts()` frees the transformed problem first, gives SCIP a
  start of every column as a solution, which it checks before the search,
  and throws `std::runtime_error` with `intComputeDuals`, whose settings
  keep SCIP from storing solutions. `test_reserved` checks it

- `GRBMILPSolver` gave Gurobi a ranged quadratic row with the sense 'R',
  which Gurobi refuses, ignoring the error: the row was missing from the
  model. It is now two quadratic constraints, one for each side, and its
  dual is the sum of theirs; Gurobi takes the side that is nonconvex as it
  takes any nonconvex row. `test_quad_row_modify` checks it on a problem
  whose left-hand side binds

- `CPXMILPSolver` gave CPLEX a ranged quadratic row with no linear part as
  a quadratic constraint of sense 'R', which CPLEX takes as one of sense
  'L', losing the left-hand side: it now throws `std::invalid_argument`, as
  for a row CPLEX refuses. `test_quad_row_modify` checks it on a problem
  whose left-hand side binds

- `GRBMILPSolver` did not find the slack of a ranged row that comes after
  a quadratic row with no linear part, when its sides changed: the slacks
  were recorded with the index of the row in `MILPSolver` and looked for
  with that of the linear row of Gurobi, which skips the quadratic rows
  with no linear part, so the row was given a second slack and its
  left-hand side was lost. `test_qcp_dual` checks it by changing the sides
  of its last row, ranged, with the left-hand side binding

- `GRBMILPSolver` threw in `get_dual_solution()` on a problem with a row
  whose Function is a `DQuadFunction` or a `QuadFunction` with no
  quadratic part: such a row, counted among the quadratic ones by
  `MILPSolver`, is a linear row of Gurobi, and the duals asked one linear
  row too few and one quadratic constraint too many. `test_qcp_dual`
  checks it with its first row written with a zero quadratic part

- `MOSEKMILPSolver` returns `kLowPrecision`, with the primal solution and
  no dual one, when the interior point of a continuous problem stops on
  `MSK_RES_TRM_STALL`, `MSK_RES_TRM_NUMERICAL_PROBLEM` or
  `MSK_RES_TRM_MAX_NUM_SETBACKS` with a solution of unknown status whose
  primal violation is within the feasibility tolerance of the class of the
  problem times its near-optimality factor (`near_primal()`): it returned
  `kError`, as on a QP of `batch-weight` (tests) whose tolerances of 1e-10
  the dual does not reach. The factor is `MSK_DPAR_INTPNT_TOL_NEAR_REL`,
  or its `_CO_` or `_QO_` version for a conic or quadratic problem

- `CPXMILPSolver` gave the range of a ranged linear row that comes after a
  quadratic row with a linear part to another row, at the load: the
  quadratic rows with a linear part have a linear row in CPLEX too, and the
  index skipped them; the ranged row was left an equality at its left-hand
  side. `test_qcp_dual` checks it with its last row ranged

- `CPXMILPSolver` changed the sides of a row named by two Modification of
  the same batch twice in the same list, which CPLEX rejects whole when it
  checks the data, as it does with `MILPSolver_DEBUG`: none of the sides
  of the batch were changed and the model solved was wrong
  (`test_dynamic`, `batch-dynamic` and `batch-dynamic-L`); each row now
  has one entry

- `CPXMILPSolver` and `GRBMILPSolver` kept the off-diagonal terms of a
  Variable removed from a `QuadFunction` in the Objective: they are taken
  away by the `QuadFunctionModSbst` that `QuadFunction` now issues for each
  of them (SMS++), which both apply, and `test_quad_modify` checks it on
  every back-end

- with `intSafeBound`, `MILPSolver::compute()` computes the safe bound also
  when a reduced cost of the back-end points to a bound with no
  `OneVarConstraint` (that of the sign of a Variable, or one in the solver
  only, as a branching writes it), for which `write_dual_solution()` throws
  after it has written the duals of the rows: the bound, which only needs
  these, was NaN; with `dblKKTTol` such a solution is now checked too,
  instead of being taken for one whose duals do not fit the Block.
  `test_safe_bound_rc` (CMake and makefile, `LPPar-safe-bound.txt`) checks
  it

- `MOSEKMILPSolver` keeps a quadratic term in the cone of tau also once
  the last ConeConstraint is gone, where a column entering the quadratic
  Objective did not reach MOSEK; a MIP start gives tau the value of the
  quadratic part of now, and not of the last solve; the rows of F of the
  free positions of tau are emptied explicitly

- the `get_col_solution()` of `HiGHSMILPSolver`, `GRBMILPSolver`,
  `SCIPMILPSolver` and `DAQPMILPSolver` give 0 on the reserved columns, as
  that of `MILPSolver` does, and `MILPSolver` checks the indices of the
  dynamic entries to remove before it changes its dictionaries

- a MIP start of `MOSEKMILPSolver` gives tau the value of the quadratic
  part of now, and not of the last solve

- `HiGHSMILPSolver` gives the free rows with no entries that it hands to
  IPX (up to HiGHS 1.15.1) the sides -1 and 1 instead of a slack column

- `MILPSolver::static_variable_with_index()` and
  `static_constraint_with_index()` give nullptr for an index past the static
  columns or rows, which they looked up in the dictionary of the static
  ones, and removing dynamic columns takes them out of `xctype` too, which
  kept their types

- `MILPSolver`, `MILPRelaxationSolver` and all the `:MILPSolver` of the
  backends keep in view all the `set_par()` and `get_*_par()` of their base,
  by index and by name, which those they redefine hid when the class is the
  static type of the call (e.g., `set_par( "intMaxIter" , 5 )` did not
  compile)

- `HiGHSMILPSolver` multiplies the regularizations of the Hessian with
  which it solves again a continuous QP that HiGHS has not solved
  (`QPRegularization`, `QPRetryRegularization` and, if the configuration
  sets a smaller `qp_regularization_value`, the default 1e-7 of HiGHS
  before them) by the smallest nonzero diagonal entry of the Hessian in
  absolute value, when this is below 1, so that such an attempt on a tiny
  Hessian does not return as optimal the solution of another QP; the
  documentation of the class says that a QP whose Hessian is not much
  larger than 1e-7, e.g., the dual master problem of a bundle method with
  t = 1e-6, needs `qp_regularization_value` 0 in the configuration, since
  the absolute 1e-7 of HiGHS changes its solution by some 10%

- `GRBMILPSolver` tells an infeasible model from an unbounded one, when the
  presolve of Gurobi finds it infeasible or unbounded (`INF_OR_UNBD`), by
  solving it again with `DualReductions` 0 also for a MIP, as it did for an
  LP: a MIP so found got `kUnbounded`, also when it was infeasible.

- `MILPSolver` releases the lock of its `Block` also when loading the
  problem or generating its abstract representation throws (e.g.,
  `std::bad_alloc` on a large `Block`), so that the `Block` can still be
  locked by the next `Solver` while the exception goes up

- the tests that have nothing to run in a build without the commercial
  back-ends are skipped instead of failing: `test_qcp_dual` exits with 77
  when the build has none of the back-ends of `LPPar-qcp.txt`, the batches
  `batch-cuts`, `batch-dynamic` and `batch-dynamic-L` pass on the 77 of
  their program, and `MILPPar.txt` of `test_cuts` names no
  `HiGHSMILPSolver`, which separates no user cut

- `tools/install_milp_backends.ps1` runs the installers of SCIP, MOSEK and
  Gurobi unattended and stops when one of them fails: before, they waited
  for a click, and a run where nobody clicks (a CI job) never ended.

- `FASTQPAMILPSolver` solves the leaves with a singular Hessian whose
  proximal term is large, e.g., the primal master problems of a bundle
  method with a small `t` (1e-6), which ended with `intFQMaxProxIter`
  proximal-point iterations and no solution: the centre of the proximal
  term is moved at once along a displacement that keeps repeating, to the
  first row that it makes active, and the dual of each iteration is solved
  to a tolerance that is divided by the proximal term, which otherwise kept
  the residual above `dblFQProxTol`

- `HiGHSMILPSolver` solves an LP again from scratch, and then with the
  fallbacks of an LP whose status is Unknown, also when the run of HiGHS
  ends in error leaving no model status, which it returned as `kError`: the
  dual simplex of HiGHS 1.15.1 does so on a badly scaled LP warm-started
  from the basis of the previous one (a component of a Lagrangian dual in
  the backward pass of SDDP), and solves it from scratch
- `tools/install_milp_backends.sh` builds DAQP with `-ffp-contract=off`,
  so that its arithmetic is not contracted into fused multiply-adds, as
  clang does by default where the processor has them (e.g., on arm64), with
  which DAQP found infeasible a degenerate hierarchy of the unit test of
  `HQPBlock` that is not

- `MILPSolver::compute()` returns `kBlockLocked`, as `Solver` prescribes,
  when the Block cannot be locked, rather than throwing with the mutex of
  the Solver still held; the exceptions of `write_dual_solution()` are
  prefixed by its own name, and one of them no longer runs two words
  together
- `SCIPMILPSolver` switches off presolve, propagation, heuristics, dual
  reductions and the kept solutions only when `intComputeDuals` is set to
  a nonzero value, and gives them back their defaults when it is set back
  to 0, rather than switching them off whatever the value; the parameter
  starts from 0 instead of an undefined value
- `PIPSMILPSolver` no longer maps `dblRelAcc` onto `OUTER_BICG_TOL`, the
  tolerance of the BiCGStab of its linear systems, which is no gap; the
  stopping tolerances of the interior point method of PIPS are no options
  of PIPS, hence `dblRelAcc` is ignored
- `CPXMILPSolver` gives the solutions of the pool of CPLEX, whose size
  `intMaxSol` sets, through `new_var_solution()`, the better ones first
  after the incumbent; they were kept by CPLEX and never read
- `DAQPMILPSolver` solves again from scratch, once, with `zero_tol` divided
  by the largest diagonal entry of H, a QP with a singular H that DAQP
  0.11 and 0.12 end as unbounded: DAQP takes a step along the last
  proximal step d as one with no curvature when d'Hd is below `zero_tol`
  times that entry times d'd, which the components of d on the zero
  diagonal of H, stopped by active bounds, can make true while the others
  have curvature, e.g., in the primal master problem of the bundle with a
  small t (1/t on the directions, 0 on the values of the components), as
  `tests/SMS++/PolyhedralFunctionBlock` found with `intDAQPWarmStart` 0 and
  with the `DAQPMILPSolver` before the reuse of the workspace; `test_qp`
  solves this QP with `DAQPMILPSolver`
- `highs_pars` turns off the log of HiGHS before reading its options up to
  the first index that `Highs_getOptionName()` refuses, a refusal that
  HiGHS 1.16 writes as an error in the log of every build ("Index 167
  passed to getOptionName is not in the valid range"), and frees the name
  that `Highs_getOptionName()` allocates

- `HPIPMMILPSolver` returns `kError` on a problem too large for the dense
  matrices of HPIPM, instead of a segmentation fault: BLASFEO keeps the size
  in bytes of a matrix in an int, which wraps around beyond `INT_MAX`
  (e.g., the matrix of `n_v (2 n_v + n_g)` entries of the LQ factorization
  of the default mode, beyond about 11500 variables, which the dual master
  problem of the trust region with 10000 variables has), and HPIPM then
  wrote out of the memory it was given

- `PERMONMILPSolver` solves the master problems that it declared divergent
  at once and those whose Hessian is zero: its divergence test, turned off
  by a divergence tolerance of `PETSC_MAX_REAL`, is `rnorm >= divtol ||b||`,
  always true when b = 0 (e.g., the primal master of the level
  stabilization with no linear part), and is now turned off by an infinite
  tolerance; SMALXE takes its penalty as a multiple of the largest
  eigenvalue of the Hessian, zero in a Linear Program (e.g., the primal
  master of the trust region), with which it failed an assertion of
  PermonQP (`qp_inner->parent == qp`), and is now given 1 as that
  eigenvalue

- `SCIPMILPSolver` maps `dblRelAcc` and `dblAbsAcc` onto the relative and
  absolute gaps at which SCIP stops (`limits/gap`, `limits/absgap`), as the
  other back-ends do with their MIP gaps and as `Solver` defines them,
  rather than onto the feasibility tolerances `numerics/feastol`,
  `numerics/dualfeastol` and `numerics/epsilon`, while `dblRAccSol` and
  `dblAAccSol`, which were mapped onto those gaps, are ignored, SCIP having
  no pool of solutions selected by their gap; a value of `dblMaxTime`,
  `dblRelAcc`, `dblAbsAcc` or `dblFAccSol` out of the range of its SCIP
  parameter (e.g., an infinite gap, or a `dblFAccSol` of 0) is taken as
  the nearest end of the range, instead of aborting
- the Doxygen of `HiGHSMILPSolver` says that bits 0-1 of `intCutSepPar`
  make a MIP solve throw and that the bits above 2 are not read, not that
  they ask for user cuts and their aggressiveness; that of `CPXMILPSolver`,
  `GRBMILPSolver` and `HiGHSMILPSolver` no longer says that the class adds a
  parameter of the reduced costs
- the Doxygen of `intConsModification`, `strWarmStartSolution` and
  `strWarmStartVariables` says that they are accepted and of no effect,
  rather than describing an option and a warm start from files that no
  `:MILPSolver` has; that of `intThrowReducedCostException` says when
  `write_dual_solution()` throws; that of `dblIntFeasTol` says that its
  default is that of the back-end
- `HiGHSMILPSolver` tries again a QP that the interior point of HiGHS
  (`solver` `ipm` or `hipo`) has not solved with the active set (`qpasm`),
  instead of with the interior point once more, and its message names the
  QP solvers it has tried, instead of the active set alone.

- `HiGHSMILPSolver` returns `kError` on a QP that none of its attempts has
  solved, writing in the log which Solver or stabilization to use instead,
  rather than throwing `std::runtime_error`, which ended the whole process
  when the QP was, e.g., the master problem of a bundle.

- a problem that a `:MILPSolver` refuses when it is loaded (quadratic rows,
  or integer variables not relaxed, in the convex QP back-ends) is loaded
  again by the next `compute()`, through the protected `refuse()` that
  these back-ends call, and so refused again unless a Modification or a
  parameter has made it acceptable: before, that `compute()` solved what
  had been loaded, i.e., the problem without its quadratic rows or its
  continuous relaxation, with status `kOK` in `ClarabelMILPSolver`,
  `DAQPMILPSolver`, `OSQPMILPSolver`, `PIQPMILPSolver`, `ProxQPMILPSolver`
  and `QPOASESMILPSolver`, and `HPIPMMILPSolver`, `QPMADMILPSolver`,
  `QuadProgMILPSolver` and `PIPSMILPSolver` crashed in the engine; also,
  the locks of the Solver and of the Block are given back when the load
  throws; `test_qp` checks both the second refusal and the relaxed problem
  taken afterwards

- the makefiles build `FASTQPAMILPSolver`: a second definition of
  `MILPSOBJ` and `MILPSH`, left by a merge, left it out of the makefile
  build

- the LP cut separation loop of `intRelaxIntVars == 2` goes on after a
  solve that ends with `kLowPrecision`, separating its solution as that of
  a `kOK` one: before, it stopped there with the violated Constraint still
  out of the model, e.g., at each Master Problem that the barrier of
  `GRBMILPSolver` solves without a proof of optimality

- `MILPSolver` writes a row whose lhs is above its rhs as an equality at
  its rhs and records it, and `compute()` returns `kInfeasible` without
  calling the back-end as long as there is one, with no solution: in the
  format of sense, rhs and range such a row read as the row with the two
  sides swapped, so that DAQP, qpOASES, Clarabel, OSQP, PIQP, ProxQP and
  HPIPM, and GUROBI and CPLEX on the rows of a problem loaded so, solved it
  as feasible (on the master problem of a bundle method with the level
  below the global lower bound, two sides of the same row, they returned a
  step violating the level). `CPXMILPSolver`, which did so on its own for
  the rows changed or added only, uses it, and no longer unlocks its mutex
  twice on such a problem

- `DAQPMILPSolver` returns `kInfeasible` on a problem with a bound whose
  lower side is above the upper one, which DAQP, solving from the working
  set of the previous solve, could end optimal at a point violating one of
  the two sides

- `GRBMILPSolver` counts the auxiliary column of a new ranged row before it
  takes the indices of the row, which the column, by making the pending
  deletions of columns effective, could change: the row was added on the
  wrong columns

- `CPXMILPSolver` solves again from no basis a QP that the simplex, started
  from a basis, calls optimal at a point that violates a linear row by more
  than 1e-5 (relative to the largest of 1 and its right-hand side): CPLEX
  does so on a QP with ranged rows, by the whole range, which made the
  `BranchAndXSolver` on `CPXMILPSolver` of `tests/MILPSolver/ConvexMIQP`
  give a wrong optimum on the instances with ranged rows

- the `makefile` builds `FASTQPAMILPSolver`, whose object a second
  definition of `MILPSOBJ` left out
- `HiGHSMILPSolver` solves again a continuous QP that the active set of
  HiGHS has not solved, after the attempt from scratch, with the interior
  point that HiGHS has for QPs from 1.16 on, and last with the primal
  feasibility tolerance `QPFeasTol` (1e-5), its solution checked by
  `compute()` at that tolerance: the active set ends some QPs with a dual
  solution that is not feasible (1.16.1) or at a point that violates a row
  (1.15.1), which HiGHS calls a solve error, and the continuous
  relaxations of some nodes of a convex MIQP threw, so that the
  branch-and-bound stopped. With HiGHS 1.15.1 some still throw, its active
  set reaching NaN on them.

- `HiGHSMILPSolver` returns `kUnbounded` on an unbounded continuous QP
  whose Hessian is singular, checked on a feasible point and a direction
  of recession `d` along which the objective decreases with `H d = 0`:
  HiGHS ended such a QP at a finite point called optimal, and `compute()`
  returned `kError`, or called it unbounded or infeasible. An answer
  unbounded of HiGHS that the check does not confirm is no longer taken as
  such.

- `DAQPMILPSolver` returns `kUnbounded` on an unbounded QP whose Hessian is
  singular, which DAQP ended at its iteration limit, when a feasible point
  and a direction of recession `d` along which the objective decreases
  with `H d = 0` are found and checked

- `SCIPMILPSolver` solves convex MIQPs whose Hessian is not diagonal, or
  whose variables are unbounded: with no LAPACK SCIP took the products of
  the objective for nonconvex terms, and its LP relaxation was unbounded,
  so that it branched with no end and stopped at the time limit with no
  bound. A non-separable Hessian on at most `QObjCutMaxVars` (1000)
  variables is given to SCIP as a sum of squares from its
  eigen-decomposition, which SCIP proves convex, and gradient cuts at the
  minimum of the objective on the range of the Hessian and around it bound
  the LP relaxation.

- `HiGHSMILPSolver` takes as solved an LP that HiGHS leaves Unknown, or
  calls optimal with a primal solution that is not feasible, if its dual
  solution is feasible and its primal one violates no row and no bound by
  more than `primal_feasibility_tolerance` plus `RoundoffTol` (1e-12) times
  the magnitude of that row or bound, before the last attempt with the
  primal simplex from scratch and after it: on a Benders master problem
  whose right-hand sides reach 9e+9 the violation of 1.7e-5 from the
  rounding alone gave `kError`, or the primal simplex called the master
  unbounded, and `BendersDecompositionSolver` stopped

- `GRBMILPSolver` solves a continuous model again with the primal simplex
  only when the violation of its solution is far beyond the tolerance
  relative to the largest finite bound and right-hand side of the model,
  not in absolute terms: on the master problem of a bundle method whose
  data reach 1e+5 a violation of 1e-6 from the round-off alone threw the
  basis away, and the solve from scratch that followed took 54000 simplex
  iterations.

- `GRBMILPSolver` gives a solve of a continuous model the basis of the
  previous optimal one whenever the quadratic objective has changed since,
  alone or together with anything else: such a change, made by
  `GRBaddqpterms()`, drops the basis of GUROBI, which then started the next
  solve of a QP from scratch; on the master problem of a bundle method with
  a large t this took a million simplex iterations instead of a hundred,
  and the master problem of `BundleSolver` changes t in the same iteration
  in which linearizations are added. After a change of the linear data
  alone GUROBI starts from its own state, since on a degenerate QP the
  statuses alone lead to another optimum within the tolerances: given after
  every change, they made the bundle method of the Lagrangian dual of the
  `HQPDistBlock` of `random 5` in the `batch-generated` of `tests/HQPBlock`
  stall in a sequence of null steps and stop with `kLowPrecision`. Giving it
  back after a change of the quadratic objective only when it was all that
  had changed, the simplex iterations of GUROBI were 228003 rather than
  178580 on the `batch` of `tests/PlanningBlock` and 1246052 rather than
  1238898 on the `batch-generated` of `tests/HQPBlock` (DAQP 0.12.1,
  Gurobi 14.0.0). A coefficient of the linear objective is written only if
  it changes. A basis given by `put_State()` is given to the next solve
  whatever has changed.

- `HiGHSMILPSolver` no longer returns `kOK` for an LP that HiGHS calls
  optimal with a solution that is not primal feasible, for which
  `has_var_solution()` is false: on a badly scaled LP the dual simplex from
  the previous basis can end with primal infeasibilities above the tolerance,
  and HiGHS turns the status Unknown into Optimal by its relative tolerances.
  Such an LP is solved again as one whose status is Unknown, from scratch,
  by the other algorithm and by the primal simplex, and if none of them
  gives a feasible solution `compute()` returns `kLowPrecision`, with no
  bound on either side, so that a caller that needs only the dual solution,
  as `BendersDecompositionSolver` with its subproblems, can still use it;
  `test_optimal_infeasible` checks it on such an LP of a stage of an
  `SDDPBlock` of `UCBlock`

- `CPXMILPSolver` leaves the objective limits and the cutoffs of CPLEX
  (`CPXPARAM_Simplex_Limits_{Upper,Lower}Obj` and
  `CPXPARAM_MIP_Tolerances_{Upper,Lower}Cutoff`) at the value they are
  given: CPLEX reports these parameters with an empty range, and every
  value, the default set by a non-differential `ComputeConfig` included,
  was taken as 0, so that the master of `BendersDecompositionSolver`
  stopped at its second round with an error

- `HiGHSMILPSolver` solves a MIP from scratch, but for the MIP start given
  to it: HiGHS 1.16.0 answered a MIP solved again after a change of the
  capacity of a knapsack, which came after a change of a weight, with the
  solution of the previous run, feasible but no longer optimal, and with an
  objective value that was not even its own; `batch-pisinger` of the
  `BinaryKnapsackBlock` tests, changing the instance with `-K`, checks it

- `HiGHSMILPSolver::add_mip_starts()` gives HiGHS all the entries of the MIP
  start, not as many as the starts are (i.e., one)

- `HiGHSMILPSolver` solves an LP that the dual simplex and the interior point
  have left with an unknown status or a solve error once more by the primal
  simplex, from scratch and without the presolve, before it answers
  `kError`: on a badly scaled infeasible LP the dual simplex of HiGHS 1.16.0
  can end so, from the previous basis and from scratch alike, the interior
  point gives no certificate, and the phase 1 of the primal simplex proves
  the infeasibility; `test_infeasible_lp` checks it, and that a simplex
  iteration limit of the configuration still gives `kStopIter`

- the generators of the parameters (`cpx_pars`, `grb_pars`, `scip_pars`,
  `highs_pars`, `mosek_pars`, `pips_pars`) run with OpenBLAS on one thread,
  in the CMake and in the makefile build: a back-end linked to OpenBLAS, as
  SCIP, started one thread per core when the generator was loaded, and under
  a limit on the address space (`ulimit -v`) of a machine with many cores the
  buffers of those threads did not fit and the build hung

- `GRBMILPSolver` solves a continuous QP that stops on numerical troubles
  once more with the objective scaled by its largest quadratic coefficient
  (`ObjScale`), as the dual master problem of a bundle method with a large
  t, on which GUROBI stops also from scratch and with `NumericFocus` 3

- `GRBMILPSolver` starts the new environment of a model whose session the
  license service keeps refusing, and solves the model there once more,
  only within the time limit the model has left: the start alone could
  overrun it by over a minute, another `GRBMILPSolver` waiting meanwhile for
  the lock of the environments

- `HiGHSMILPSolver` solves an LP found unbounded once more from scratch,
  without the presolve: on a badly scaled LP the dual simplex of HiGHS can
  stop at a basis that is not dual feasible, starting from the basis of the
  previous solve or from the presolved LP, and call the LP unbounded, as on
  the master problem of a Benders decomposition

- `ProxQPMILPSolver` builds with MSVC, compiled by `/Zc:preprocessor`, the
  standard preprocessor that the macros of the headers of ProxQP need.

- `GRBMILPSolver` returns `kStopTime` when GUROBI stops on its `WorkLimit`,
  a deterministic time limit, as `CPXMILPSolver` does on that of CPLEX,
  where it returned `kError` and gave no bound

- the tools that print the parameters of the back-ends include `<exception>`
  and `<cstdlib>`, which libc++ does not include through the other headers.

- `GRBMILPSolver` waits for the license service that refuses a solve only
  within the time limit of the model, a solve given a few seconds having
  been kept for tens of seconds

- `GRBMILPSolver` moves its model to a new environment when the license
  service still refuses a solve at the end of the patience: a session can be
  refused for good (status 10032) while a new one is granted at once, and
  every later solve of the process was refused in turn

- a change of the Objective of a weighted Block inside a channel is
  multiplied by the weight of the `Objective` in `CPXMILPSolver`,
  `GRBMILPSolver`, `HiGHSMILPSolver` and `MOSEKMILPSolver`, as one by one;
  the dynamic integer columns and a change of integrality are not counted
  among the integer ones when `intRelaxIntVars` relaxes them, which made
  `CPXMILPSolver` solve the relaxation as a MIP; `CPXMILPSolver` adds the MIP
  starts in one call, without writing past an empty vector, and
  `HiGHSMILPSolver` gives the number of values of the start, not the number
  of starts; a `DQuadFunction` Modification on a `ColVariable` no longer in
  the model changes nothing in `CPXMILPSolver`, `HiGHSMILPSolver` and
  `MOSEKMILPSolver`; `QPMADMILPSolver` and `QuadProgMILPSolver` keep the
  factor of H when the problem is loaded again, so that it is reused if H
  is the same; `SCIPMILPSolver` frees the transformed problem of an LP only,
  not of a QP, and builds with SCIP before 8; `HiGHSMILPSolver` removes its
  callback from a MIP that no longer needs it; the cost of the columns of a
  group is scaled by the weight of the `Objective`; `GRBMILPSolver` gives
  back to the slack of a free row its lower bound when the row gets a
  finite side in a group, and `CPXMILPSolver` gives CPLEX an entry that a
  group changes twice once, with the value written last; `SCIPMILPSolver`
  changes the side of the constraint of a quadratic Objective with its
  sense, and `CPXMILPSolver` and `SCIPMILPSolver` add a dynamic row with no
  `Function` as an empty one, so that the rows stay in step with the
  dictionaries
- a program that links the installed `MILPSolver` with PIPS-IPM++ finds
  the symbols of PIPS-IPM++ that its linear solvers use under
  `--as-needed`
- `FindMOSEK.cmake` takes a `HOME`, a `USERPROFILE` or a `MOSEK_ROOT`
  with backslashes, as MSYS2 gives them, which stopped CMake on an invalid
  escape
- `QPOASESMILPSolver` gives the status of an unbounded QP, and
  `SCIPMILPSolver` that of a status of SCIP it does not decode, with no
  arithmetic or conditional between two enumerations

- the MIP callback of `HiGHSMILPSolver` takes an infinite cutoff as none:
  an infinite bound of the search, which HiGHS gives once it has proven the
  problem infeasible, no longer reaches it and stops the solve as if a
  cutoff had been met, which made an infeasible MIP end with `kCutOff`
  whenever the callback was set for another reason

- `SCIPMILPSolver::get_dual_solution()` throws, as `has_dual_solution()`
  does, when `intComputeDuals` is 0, and when SCIP says that no dual
  solution is available, rather than writing in the Block the duals of a
  presolved problem or of the last LP of the search;
  `HiGHSMILPSolver::get_dual_solution()` throws when HiGHS has no dual
  information (as after a MIP), rather than writing zeros or stale values,
  and so does `HiGHSMILPSolver::get_var_solution()` when HiGHS has no
  primal information (as after an infeasible MIP)
- the check of the optimality conditions (`dblKKTTol`) measures only the
  primal residual when `has_dual_solution()` throws, as that of
  `SCIPMILPSolver` does without `intComputeDuals`, rather than letting the
  exception out of `compute()`
- the check of the optimality conditions (`dblKKTTol`) weighs the
  gradient and the value of each `Objective` by its weight in the problem
  (`Block::get_objective_weight()`), as the back-ends do: without it the
  multipliers of the bounds were off by the gradient times one minus the
  weight, and the gap of a right solution was of the order of the
  objective, e.g., 0.95 on the scenario subproblems of a two-stage program
  with 20 scenarios of weight 1/20
- `intThrowReducedCostException` has default 0 in `get_dflt_int_par()` and
  in the Doxygen, as in the constructor, whereas a `ComputeConfig` with
  `f_diff == 0` set it to 1 and a new Solver had it at 0
- the Doxygen of `change_bounds()` of `CPXMILPSolver` and `HiGHSMILPSolver`,
  of `change_sides()` of `MILPSolver` and `GRBMILPSolver` and of
  `change_coefficients()` of `HiGHSMILPSolver` stands right above its
  declaration, rather than going to the method declared before it (e.g.,
  `add_columns()`); `scan_group()` has its own brief, and the note on the
  dual information in `GRBMILPSolver` is no longer the Doxygen of
  `has_dual_solution()`
- the Doxygen of `dblKKTTol` gives the multipliers of the rows as
  `pi = - sigma y`, with `sigma = -1` for a maximization, as the check
  computes them, rather than `pi = - y` also for a maximization; the
  comment of `GRBMILPSolver` on `intFreeWorkspace` says that an LP stopped
  by `GRB_CUTOFF` has no solution information, as GUROBI documents, rather
  than its solution being in X, Pi and RC

## [0.12.0] - 2026-11-16

### Added

- `dblIntFeasTol`, the integrality tolerance of a MIP, which is
  `CPXPARAM_MIP_Tolerances_Integrality` for `CPXMILPSolver`, `IntFeasTol`
  for `GRBMILPSolver`, `mip_feasibility_tolerance` for `HiGHSMILPSolver` and
  `MSK_DPAR_MIO_TOL_ABS_RELAX_INT` for `MOSEKMILPSolver`; the Solver whose
  back-end has none keep it and do nothing with it

- `get_var_solution()`, `get_dual_solution()` and the directions of every
  :MILPSolver read also the "meta" Configuration of
  `Solver::get_var_solution()`, which chooses Blocks by `classname()`: each
  Block chosen is written as the Configuration it is mapped to says, which
  is read for that Block in the same way (positional, "meta" in its turn or
  nullptr for all of it); `test_partial_solution` checks it on every
  back-end

- `MOSEKMILPSolver` takes the rows with a quadratic Function, convex ones,
  which it refused: their linear part goes to the matrix of MOSEK, given
  by rows as `MILPSolver` keeps it then, and their quadratic part to the
  constraint by `MSK_putqconk()`

- `PIQPMILPSolver` gives the certificates of the versions of PIQP after
  0.6.4, which test them instead of the heuristic criterion: the ray of an
  unbounded problem in `get_var_direction()` and the Farkas certificate of
  an infeasible one in `get_dual_direction()`, with the sign of the other
  `:MILPSolver`; their tolerances are the new `dblPIQPEpsPrimalInf` and
  `dblPIQPEpsDualInf`, which are not used with PIQP 0.6.4

- `PERMONMILPSolver`, the interface with PermonQP, the solvers of the
  PERMON library (on PETSc) for large sparse convex QPs: the rows with two
  different sides get a slack, the fixed variables an equality, and
  PermonQP solves the problem with equalities and bounds by SMALXE (or by
  MPGP when there are no rows); the multipliers of the rows are computed
  from the stationarity condition, `dblFAccSol` and `dblPERMONRelTol` are
  the absolute and relative tolerances and `intPERMONWarmStart` starts a
  solve from the previous solution; it is built when
  `MILPSolver_USE_PERMON` is ON and `FindPERMON` finds PERMON in
  `PERMON_ROOT` and PETSc 3.22 or later in `PETSC_DIR` (makefiles:
  `extlib/makefile-libPERMON`), and `test_qp`, `test_quad_modify` and
  `test_stopped_bounds` run it with the other back-ends for convex QPs

### Changed

- `DAQPMILPSolver` and `QPOASESMILPSolver` do not give their solver the
  columns with equal bounds, whose values go to the sides of the rows and
  to the linear term, nor the rows with both sides infinite, so that the
  dense factorizations are paid on the free part of the problem alone; the
  problem is written by the new `MILPSolver::make_dense_qp()`, which both
  use; on the hierarchical QPs of `HQPSolver`, whose levels fix the slacks
  of the levels before them, a solve of DAQP is about 10 times as fast and
  one of qpOASES about 6 times

- `test_farkas` checks `PIQPMILPSolver` on the linear programs too, as PIQP
  0.7.0 gives a certificate of their infeasibility (up to 0.6.4 it stops at
  its iteration limit there): `PIQPMILPSolver` moves from `QPPar-farkas.txt`
  to `LPPar-farkas.txt`, and the test reports, rather than fails, a
  `:MILPSolver` that stops at a limit on those programs and states that it
  has no certificate to give, as `PIQPMILPSolver` does with PIQP 0.6.4

- `MILPSolver::concerned_by()` is `eModAbst`: the physical Modification of
  the Block, which the MILPSolver has no use for, no longer reach it (nor
  have a back-end that reloads the problem at each change do so for them)

- `get_dual_direction()` writes as the multipliers of the columns those of
  the ray, - A' y, which is what a Farkas certificate and the feasibility
  cut of a Benders decomposition need, rather than c - A' y;
  `intHomogeneousDirection` has no effect, and its name is still accepted
  so that the configurations that set it are not refused

- `HiGHSMILPSolver` checks the optimality conditions of a QP that HiGHS
  declares optimal with a primal-dual objective error above 1e-3, at 1e-6
  (or at `dblKKTTol` if larger), and returns `kError` only if they fail,
  rather than in any case: HiGHS 1.15.1 gives such an error also on right
  solutions, e.g., on the master problem of a proximal bundle with no cut

- `test_farkas` also checks the ray of `PIQPMILPSolver` on the unbounded QP

- `get_elapsed_iterations()` also counts the iterations of
  `MOSEKMILPSolver`, `GRBMILPSolver`, `HiGHSMILPSolver` and
  `SCIPMILPSolver` (the simplex and interior point ones, those of the LP
  relaxations of a MIP), `PIQPMILPSolver` and `QPMADMILPSolver`, which gave
  0

### Fixed

- `GRBMILPSolver` and `CPXMILPSolver` free the memory that the back-end
  keeps also after a solve of an LP stopped by the cutoff, and not only
  after an optimal one: there GUROBI has the duals and no primal solution,
  so the duals, the reduced costs and the basis are kept, and the value and
  the primal solution are answered as missing, as GUROBI answers them. On
  the Benders decomposition of a PyPSA-Eur instance with 50 scenarios, with
  the cutoff on the LP of every subproblem, the peak memory goes from 10.3
  to 6.2 GB, the same as with no cutoff, with the same iterations;
  `test_cutoff_status` solves the LP stopped by the cutoff again with no
  change, i.e., from what the Solver has kept of it

- `test_cuts` and `test_dynamic` use `smspp_terminate()` of the core, and the
  `*_pars` tools, which are built also without SMS++, print that
  `std::terminate()` was called with no exception and abort: all of them
  crashed rethrowing the null exception, e.g., when the destructor of a
  `std::thread` that can still be joined terminates, as when HiGHS cannot
  start its threads

- the installed module `smspp.milpsolver` could not be imported, since its
  package gave the interface of the module the target of the library by its
  name in the build tree, which an installed package does not have

- a change of a row whose Function is not a `LinearFunction`, of its
  coefficients or of its Variable, loads the problem again in every
  `:MILPSolver`, which ignored it, and so does a change of its sides or its
  relaxation, which threw in `CPXMILPSolver` and `GRBMILPSolver` and was
  given to SCIP as that of a linear row, but in `MOSEKMILPSolver`, which
  changes the sides in place; `test_quad_row_modify` checks the three changes

- `CPXMILPSolver::has_dual_direction()` answers no on a problem with
  quadratic rows without asking CPLEX for a Farkas certificate, which it
  does not give there and whose request wrote "CPLEX Error 1031: Not
  available for QCP" in its log (e.g., after each solve of the SOCP
  formulation of a `SingleFlowDCRBlock`); `test_qcp_dual` looks for errors
  in the log of CPLEX

- `CPXMILPSolver` answers `kLowPrecision` rather than `kError` when CPLEX
  stops a MIP for an error with an integer solution at hand
  (`CPXMIP_FAIL_FEAS`), as it does for a continuous problem with a solution
  not proved optimal: the solution and its value are there, the bound of
  the search is not (e.g., the SOCP formulation of the `SingleFlowDCRBlock`
  `topo/Garr201112_1`, whose incumbent is optimal), which the new
  `test_fail_feas` solves

- `GRBMILPSolver` answers `kLowPrecision` rather than `kError` on a MIP that
  Gurobi stops on numerical troubles (`GRB_NUMERIC`), also from scratch,
  with a solution at hand, as it does on a continuous model and as
  `CPXMILPSolver` does: `get_lb()` and `get_ub()` give no bound of the
  search then, as `CPXMILPSolver`, the `OBJBOUND` of a MIP not being one
  that can be trusted, while a sub-optimal MIP (`GRB_SUBOPTIMAL`) keeps it,
  as `test_fail_feas` checks

- `OSQPMILPSolver`, `PIQPMILPSolver` and `ProxQPMILPSolver` print the log
  of their solver when `intLogVerb` is positive, which they ignored, as
  `MILPSolver` does not keep it

- `QPOASESMILPSolver` repeats from scratch with the regularization of
  qpOASES a solve that ends at the limit on the working set recalculations
  when `intMaxIter` is not set, as qpOASES does when it cycles on a
  singular H (the dual of an SVM with more samples than features), rather
  than answering `kStopIter`

- `DAQPMILPSolver` repeats from scratch with 10 and then 100 times as large
  a `cycle_tol` a solve that DAQP ends as cycling, which with a singular H
  it may do on a problem that it then solves (the dual of an SVM with more
  samples than features, at small C), rather than answering `kError`

- `MOSEKMILPSolver` solves a continuous QP whose convex Hessian is
  singular, which MOSEK refuses as not convex (as it does on the dual of
  SVMs with more samples than features) and with no parameter that turns
  the check off: it solves again with the diagonal of the Hessian shifted
  by 1e-12, 1e-10 and then 1e-8 times its largest entry, until MOSEK takes
  it, and restores the Hessian for the next solve; the objective value
  then holds the term of the shift

- `DAQPMILPSolver` solves again with no working set a problem that the
  solve started from the working set of the previous one ends as unbounded
  or infeasible: DAQP 0.11 so ended after one iteration on master problems
  of the battery of `MasterProblemBlock` whose components start empty,
  which a solve from scratch finds optimal

- `test_cutoff_status` takes the optimal value (`kOK`) as a right answer
  also to a cutoff that the first solution reaches, since a Solver may find
  and prove the optimum before its first check of the cutoffs: HiGHS 1.16
  solves the knapsack of the test at the root node, and failed it

- `GRBMILPSolver` answers `kError` when Gurobi runs out of memory, rather
  than throwing an exception that takes down the whole computation

- `GRBMILPSolver` makes a last try with `NumericFocus` 3 on a continuous
  model on which the solve from scratch too stops on numerical troubles,
  and then puts the previous value back: the dual simplex with
  `NumericFocus` 1 stopped so on an infeasible master problem of the
  battery of `MasterProblemBlock`, which `NumericFocus` 3 proves infeasible

- `GRBMILPSolver` solves a continuous model again from scratch with the
  primal simplex, when Gurobi calls it optimal with a `MaxVio` beyond the
  tolerance, only if the solution has a basis: after the barrier without
  crossover `MaxVio` also holds the complementarity violation, which
  `BarConvTol` has already accepted, and the primal simplex that followed
  threw a good solution away and did not end in a useful time on large LPs
  (an LP of 500000 rows translated from PyPSA)

- `GRBMILPSolver` solves again from scratch a continuous QP that Gurobi
  calls infeasible, as it already did for a model that stops on numerical
  troubles: the dual simplex of Gurobi 13.0, started from the basis of the
  previous solve, calls infeasible a QP that a solve from scratch finds
  optimal, as the dual master problem of a bundle method at its first cut
  after the master with the bundle empty, on which `LagrangianDualSolver`
  stopped with `kError` on a `UCBlock` translated from PyPSA; the model
  stays infeasible unless the solve from scratch finds it optimal, whatever
  else that solve says (e.g., that it stops on numerical troubles), as on
  the master problem of a bundle method whose t is so small that 1 / t is
  enormous. An LP is not solved again: every infeasible one would be solved
  twice, the second time with no basis, and the feasibility cuts of a
  decomposition on a sector-coupled network took ten times as long in its
  first iterations

- `GRBMILPSolver` solves once more without presolve a continuous model
  with quadratic rows that stops on numerical troubles also from scratch,
  and answers `kLowPrecision` rather than `kError` when a continuous model
  that still does has a solution, which is then given as the one of a
  sub-optimal solve, with no bound attached to it: the presolve of Gurobi
  13.0 turns the quadratic rows of the SOCP of the AC network of a
  `UCBlock` into second-order cones on which the barrier stops after 5
  iterations at some Lagrangian multipliers, while without presolve it
  solves the model in 27, and the `LagrangianDualSolver` evaluating every
  component at each iteration stopped with `kError` on the first of them

- `QPOASESMILPSolver` answers `kError` rather than `kUnbounded` when qpOASES
  ends a solve as unbounded and `intQPOASESHessianType` is 1, i.e., H is
  positive definite and the problem cannot be unbounded: qpOASES has only
  found a projected H numerically singular, as on a level of a hierarchy of
  `HQPBlock` with the lower levels in the model

- `DAQPMILPSolver` answers `kUnbounded` rather than `kInfeasible` on a
  problem that DAQP calls infeasible but whose rows and bounds admit a point
  (the same problem with no linear term has a solution): with a singular H,
  i.e., with the proximal-point iterations, DAQP takes a convex QP unbounded
  below for an infeasible one, as the dual master problem of a bundle
  method whose primal one is empty, on which `BundleSolver` stopped with an
  error in the master problem

## [0.11.0] - 2026-11-04

### Added

- each int parameter of MOSEK is also a string parameter of
  `MOSEKMILPSolver` of the same name, whose value is the symbolic one of
  MOSEK (e.g., `MSK_IPAR_OPTIMIZER` `MSK_OPTIMIZER_DUAL_SIMPLEX`), so that a
  configuration need not know the numbers, which change from a version of
  MOSEK to the next

- the weight of the `Objective` of the `Block` [see
  `Block::set_objective_weight()`]: the `Objective` of each `Block` of the
  tree enters the problem multiplied by the product of the weights along
  the path up to the `Block` of the `Solver`, the latter excluded, in the
  loading of the problem and in every `Modification` of the `Objective`
  (coefficients, constant term, quadratic terms, `Variable` added and
  removed) of `GRBMILPSolver`, `CPXMILPSolver`, `HiGHSMILPSolver`,
  `SCIPMILPSolver`, `MOSEKMILPSolver` and of the back-ends that read the
  objective of `MILPSolver` (`MILPSolver::objective_weight()`)

- the weight of the Variable of a `Block` [see
  `Block::set_variable_weight()`]: the coefficient of a `Variable` in a
  linear Constraint outside of its `Block` enters the problem multiplied by
  the product of the weights from its `Block` up to the closest one that
  also contains the Constraint (`MILPSolver::variable_weight()`), in the
  loading of the problem (rows and columns, `PIPSMILPSolver` comprised), in
  every `Modification` of the coefficients of a row and in the rows and
  columns added afterwards (`scatter_lf_to_csr()` comprised), in the cuts of
  the separation and in the check of the optimality conditions; a weight
  other than 1 in a quadratic Constraint is refused; a change of the weights
  of a sub-Block (`BlockWeightMod`) loads the problem again, and
  `MILPSolver_ObjectiveWeight_test` checks both weights, changed with the
  `Solver` attached too

- `MILPSolver::previous_column_index()`, `previous_row_index()` and
  `previous_sizes()`: each `load_problem()` but the first finds, by the
  address of its `ColVariable` or `FRowConstraint`, where each column and
  row of the problem it loads was in the one loaded before, so that a
  back-end that loads the problem again whole at a Modification
  (`reload_on_modification()`) can start from the previous solve even when
  columns or rows have been added or removed; `test_qp` checks it after a
  row has been removed

- `dblUpCutOff` and `dblLwCutOff` act on a continuous model too in
  `CPXMILPSolver`, `GRBMILPSolver` and `HiGHSMILPSolver`: the cutoff on the
  bound that the dual simplex certifies (the lower one of a minimization,
  the upper one of a maximization) becomes the objective limit of the dual
  simplex of the back-end, which stops as soon as its dual objective
  passes it and returns `kCutOff`, with a certified bound at least as good
  as the cutoff and a feasible dual solution, i.e., one that gives a valid
  cut, and no bound on the other side, since the solution it stops at is
  not primal feasible (the presolve is turned off for this solve in
  `GRBMILPSolver` and `HiGHSMILPSolver`, whose presolved solve gives no such
  dual solution or ignores the limit, and HiGHS acts on it only when
  minimizing). The
  parameters changed for it are given back after the solve.
  `test_cutoff_status` checks it on an LP with 60 columns and 40 rows, in
  either sense, with a cutoff that is reached and with one that is not

- `MILPSolver::get_elapsed_iterations()` gives the iterations of the
  back-end in the last `compute()`, all its solves summed: those of DAQP in
  `DAQPMILPSolver` and the working set recalculations of qpOASES in
  `QPOASESMILPSolver`, those of a hot start repeated from scratch included;
  0 for the back-ends that do not count them

- `get_var_solution()`, `get_dual_solution()`, `get_var_direction()` and
  `get_dual_direction()` of every :MILPSolver write only a part of the
  solution when they are given a `SimpleConfiguration< std::vector< int > >`:
  the sub-Blocks of the `Block` it lists, each with all its sub-Blocks, and
  the `Block` itself without them for -1; the columns and rows not asked for
  are skipped a group at a time, and any other `Configuration` gives the
  whole solution as before. `test_partial_solution` checks it on every
  back-end, dynamic rows and columns included

- the makefiles build the C++20 module `smspp.milpsolver` when `SMSppMOD`
  is not empty (e.g., `make SMSppMOD=1`), with clang++ 16 or later [see
  `lib/makefile-mod` of SMS++]

- `GRBMILPSolver`, `CPXMILPSolver` and `SCIPMILPSolver` free after each
  solve of an LP ending optimal the memory that the back-end keeps and the
  next solve does not need: the solution and the duals are kept by the
  `Solver`, and the problem is replaced by a copy of itself (GUROBI,
  CPLEX), whose next solve starts from the kept basis, or the transformed
  problem of SCIP is freed (SCIP starts from scratch after any change in
  any case). On 16 copies of a subproblem of 129676 rows and 124492
  columns of a Benders decomposition of a PyPSA-Eur instance the memory
  after the solves goes from 2.0 to 0.4 GB with GUROBI, from 1.7 to 0.4 GB
  with CPLEX and from 11.1 to 5.9 GB with SCIP, with the same simplex
  iterations, and with the 200 subproblems of the instance with 200
  scenarios the peak of `GRBMILPSolver` goes from 50 to 30 GB, with the
  same rounds. `MOSEKMILPSolver` keeps its task, since a copy of it does
  not lower the memory (what the deleted task had stays with the
  environment of MOSEK), and `HiGHSMILPSolver` its instance: a new one with
  the same options, model and basis frees 2.0 of the 2.3 GB, but its next
  solve does not start from the state the dual simplex had, and on the
  badly scaled master of a Benders decomposition HiGHS then ends in
  `Unknown` and, from scratch, in a wrong `Unbounded`, where the instance
  that is kept solves it.
  `test_free_workspace` checks every `:MILPSolver` of `LPPar-all.txt`
  against the others across warm re-solves after changes of sides, bounds
  and costs, an infeasible solve and a solve with no change

- `HPIPMMILPSolver`, the interface with the dense interior-point solver
  of HPIPM (0.1.2 or later, on BLASFEO) for convex QPs and LPs with linear
  constraints: the rows with equal sides and the fixed variables are its
  equalities, whose dependent ones it removes, the other bounds and rows
  its box and general constraints, an infinite side masked out; the duals
  follow the convention of the other backends, `intHPIPMMode` picks the
  mode of HPIPM (ROBUST by default) and `intHPIPMWarmStart` starts a solve
  from the previous solution; it is built when `MILPSolver_USE_HPIPM` is
  ON and `FindHPIPM` finds it (CMake) or HPIPM is in `HPIPM_ROOT`
  (makefile), and the tests of the QP backends run it

- `dblKKTTol`, off by default: when positive, `compute()` writes the
  solution in the `Block` after a solve that returns `kOK` and measures
  its primal residual, its dual residual and its gap, with the duals in the
  convention of `write_dual_solution()` and the multipliers of the bounds
  taken as the reduced costs that the duals of the rows imply, and returns
  `kError` if one of them exceeds the value; `get_kkt_residuals()` gives
  them, and `test_qp` checks every back-end and a sloppy `OSQPMILPSolver`

- `ClarabelMILPSolver` and `OSQPMILPSolver` give the unbounded ray of a
  dual infeasible problem through `get_var_direction()` and the Farkas
  certificate of a primal infeasible one through `get_dual_direction()`,
  with the sign of those of the other :MILPSolver and with
  `intHomogeneousDirection`, and `ProxQPMILPSolver` gives the ray;
  `test_farkas` checks them, and checks on an unbounded convex QP with a
  singular Hessian that the ray of every :MILPSolver that gives one is a
  ray

- `MOSEKMILPSolver`, the interface with the commercial solver MOSEK (10 or
  later) for LPs, MILPs, convex QPs and MIQPs with linear constraints:
  bounds, sides, costs, coefficients, integrality, rows, columns and terms
  of the quadratic objective are changed in place in the task, which keeps
  its basis for the simplex; the duals and reduced costs follow the
  convention of the other backends, and the certificates of infeasibility
  and unboundedness come with the solve that finds them; `dblUpCutOff` and
  `dblLwCutOff` stop a MIP from the callback of MOSEK, quadratic
  constraints and the separation of user cuts or lazy constraints in a MIP
  are refused, and every parameter of MOSEK can be given with its symbolic
  name, listed for the installed version by `tools/mosek_pars`; it is
  built when `MILPSolver_USE_MOSEK` is ON (CMake) or MOSEK is in
  `MOSEK_ROOT` (makefile)

- `QPOASESMILPSolver`, the interface with the open-source online active-set
  solver qpOASES for convex QPs (and LPs) with linear constraints, dense and
  with no integer variables, whose Hessian may be singular: a direction of
  zero curvature is followed until a constraint blocks it, and an unbounded
  problem is declared so. The problem is loaded again whole at every
  Modification, and a solve is a hot start from the solution of the
  previous one if the size has not changed (`intQPOASESHotStart`), repeated
  from scratch if it does not end optimal; it is built when
  `MILPSolver_USE_qpOASES` is ON (CMake) or qpOASES is in `qpOASES_ROOT`
  (makefile)

- `PIPSMILPSolver` solves convex QPs: the Hessian of the objective is given
  to PIPS-IPM++ node by node through the callbacks that had it empty, a
  term between the Variable of two nodes making `load_problem()` throw, and
  a solve with a Hessian runs with the presolve of PIPS-IPM++ off and its
  outer BiCGStab given no iteration, since the presolve treats the
  objective as linear and the BiCGStab refines on Q + diag( Q ), which
  halves the residual at each step and ends in a crash of the
  factorization; a Modification of the quadratic part loads the model
  again, as any other one does

- `test_qp` checks every `:MILPSolver` of the build on small quadratic
  models with a known optimum: the value, the solution and the duals (with
  the stationarity of the KKT conditions) of a convex QP with a separable
  and a non-separable objective, minimized and maximized, the value of an
  MIQP, and the value after each of a sequence of Modifications against a
  Solver loaded anew, a Solver that is not meant to handle a model having
  to refuse it rather than answer

- the Objective of the Block given to `Solver::set_excluded_objectives()` is
  not loaded, nor is its sense, and its Modification are dropped, a
  GroupModification having one of them inside being processed piece by piece
  rather than as one operation of the back-end

- a dynamic `FRowConstraint` whose Function is not a `LinearFunction` (e.g.,
  a `DQuadFunction`) added to a loaded problem has the problem loaded again,
  which reads it as the rows of the problem as first loaded are, rather than
  have the back-end throw, which adds only linear rows; so do the dynamic
  rows and columns that come or go in a problem with quadratic rows, whose
  duals `GRBMILPSolver` read at the wrong index once a linear row had been
  added in place

- `DAQPMILPSolver`, the interface with the open-source dual active-set
  solver DAQP for convex QPs (and LPs) with linear constraints, dense and
  with no integer variables: the problem is loaded again whole at every
  Modification, and a solve starts from the working set of the previous one
  if the size has not changed (`intDAQPWarmStart`), but for the constraints
  that either problem fixes, which are active only if the new one fixes
  them; it is built when
  `MILPSolver_USE_DAQP` is ON (CMake) or DAQP is in `DAQP_ROOT` (makefile)

- `ClarabelMILPSolver`, the interface with the open-source interior-point
  solver Clarabel for convex QPs (and LPs) with linear constraints, sparse
  and with no integer variables: an unbounded problem is detected as such
  (`kUnbounded`) and a singular Hessian needs no regularization, as in the
  master problems of bundle methods with vertical cuts; Clarabel has no
  warm start, hence the problem is loaded again whole at every Modification
  and each solve starts from scratch; it is built when
  `MILPSolver_USE_Clarabel` is ON (CMake) or Clarabel is in `Clarabel_ROOT`
  (makefile)

- `ProxQPMILPSolver`, the interface with the open-source proximal augmented
  Lagrangian solver ProxQP of ProxSuite for convex QPs (and LPs) with linear
  constraints and no integer variables, with its dense backend (the bounds
  as box constraints) or its sparse one (`intProxQPBackend`): the problem is
  loaded again whole at every Modification, and a solve starts from the
  primal and dual solution of the previous one if the size has not changed
  (`intProxQPWarmStart`); it is built when `MILPSolver_USE_ProxQP` is ON and
  ProxSuite is found (CMake, `proxsuite_ROOT` as a hint) or ProxSuite is in
  `proxsuite_ROOT` (makefile)

- `PIQPMILPSolver`, the interface with the open-source proximal interior
  point solver PIQP for convex QPs (and LPs) with linear constraints and no
  integer variables, with its dense backend or its sparse one
  (`intPIQPBackend`) and the bounds as box constraints of PIQP: the problem
  is loaded again whole at every Modification, and each solve starts from
  scratch, PIQP having no warm start; it is built when
  `MILPSolver_USE_PIQP` is ON and PIQP 0.6 or later is found (CMake,
  `piqp_ROOT` as a hint) or PIQP is in `piqp_ROOT` (makefile)

- `OSQPMILPSolver`, the interface with the open-source operator splitting
  solver OSQP for convex QPs (and LPs) with linear constraints and no
  integer variables, with the bounds as unit rows of the constraints of OSQP
  (the solution is projected on them), the polishing of the solution on and
  the tolerances of the certificates of infeasibility at 1e-8 by default:
  the problem is loaded again whole at every Modification, but the data are
  given to the solver already set up if their sparsity pattern has not
  changed, and each solve starts from the primal and dual solution of the
  previous one (`intOSQPWarmStart`); it is built when `MILPSolver_USE_OSQP`
  is ON and OSQP 1.0 or later is found (CMake, `osqp_ROOT` as a hint) or
  OSQP is in `osqp_ROOT` (makefile)

- `QPMADMILPSolver`, the interface with the open-source dual active-set
  solver qpmad, of Goldfarb and Idnani, for strictly convex QPs with linear
  constraints, dense and with no integer variables: H has to be positive
  definite, and a solve whose Cholesky factorization of H fails ends with
  `kError` unless H is regularized (`dblQPMADReg`); the problem is loaded
  again whole at every Modification and each solve starts from the
  unconstrained minimum, qpmad having no warm start of the active set, but
  the Cholesky factor of H is kept from a solve to the next as long as H
  has not changed (`intQPMADReuseFactor`); the multipliers, of which qpmad
  only gives those of the active inequalities, are computed from its active
  set; it is built when `MILPSolver_USE_qpmad` is ON and qpmad is found
  (CMake, `qpmad_ROOT` as a hint) or qpmad is in `qpmad_ROOT` (makefile)

- `QuadProgMILPSolver`, the interface with the open-source dual active-set
  solver quadprog, the original implementation of the method of Goldfarb
  and Idnani, for the same QPs as `QPMADMILPSolver`: each finite bound and
  side is a constraint of quadprog and an equality is one, the multipliers
  are those of quadprog, the inverse of the Cholesky factor of H, regularized
  if so asked (`dblQuadProgReg`), is computed once and kept as long as H has
  not changed (`intQuadProgReuseFactor`), and quadprog has no limit on the
  iterations or the time; quadprog is under the GPL, and it is built when
  `MILPSolver_USE_quadprog` is ON and `libquadprog` is found (CMake,
  `quadprog_ROOT` as a hint) or is in `quadprog_ROOT/lib` (makefile)

- the C++20 module `smspp.milpsolver` (`src/MILPSolver.cppm`), which exports
  every name that the headers declare at namespace scope and re-exports
  `smspp`, so that a source file can write `import smspp.milpsolver;` in
  place of the `#include` of the headers; it is built with the CMake option
  `SMSpp_BUILD_MODULE`, as the target `SMS++::MILPSolver_module`. The names
  of a backend are there only if the backend is

### Changed

- the README leaves the channels that distribute SMS++ to the
  installation guide of the wiki (Installing-SMS++), keeping the names
  of the packages of the module

- the names of the rows and of the columns are not made when
  `intUseCustomNames` is 0, the back-ends not being given them: a large
  problem loaded without names takes less time and less memory

- a change of the weights of a `Block` [see `BlockWeightMod`] is made in
  place rather than by loading the problem again: the linear part of the
  Objective and its constant are built again when the weight of the
  Objective changes, and the coefficients of the Variable below the `Block`
  in the rows outside of it when the weight of the Variable does, which the
  back-ends take with `set_linear_objective()` and
  `set_matrix_coefficients()` (Gurobi, CPLEX, HiGHS and MOSEK; the other
  ones, a quadratic Objective below the `Block` and a quadratic row with a
  weight still load the problem again)

- the active stuff of a `ColVariable` is taken to an `FRowConstraint` or to
  a `OneVarConstraint` with a `dynamic_cast` made once per dynamic type and
  per thread [see `MILPSolver::cast_active()`], rather than once per
  `ColVariable` and per active stuff, which compared the names of the types
  tens of millions of times while loading a large problem

- `DAQPMILPSolver`, `QPOASESMILPSolver`, `ProxQPMILPSolver`,
  `OSQPMILPSolver` and `HPIPMMILPSolver` start a solve from the previous one
  also after columns or rows have been added or removed, on those that are
  still there [see `MILPSolver::previous_column_index()`], instead of only
  when the size of the problem has not changed: DAQP from the working set,
  ProxQP from the primal solution and the multipliers of the equalities,
  those of the inequalities at 0, OSQP from the primal and dual solution,
  HPIPM from the primal solution, repeating from its initial point a solve
  that does not end, and qpOASES with a hot start if no column or row has
  moved, otherwise with a new problem initialized from the working set,
  solution and multipliers, given up for a solve from scratch after half
  as many working set recalculations as variables and rows (at least 10)

- `MILPSolver::get_elapsed_iterations()` also gives the iterations of
  ProxQP, OSQP and HPIPM

- `GRBMILPSolver` starts the environment of GUROBI with `OutputFlag` off,
  which it turns on again right after: the license parameters and banner
  are no longer printed, once per process, and the log of the tests on the
  CI, which start thousands of processes, stays within the limit of
  GitLab

- the pipeline builds the module also with its makefiles, after CMake, and
  runs on a change of the makefiles too [see `ci/makefile` of the umbrella]

- `SMSpp_BUILD_MODULE` no longer stops the configuration when the C++20
  module cannot be built, i.e., with a CMake older than 3.28, a generator
  other than Ninja or Visual Studio, a compiler other than Clang 16 (with
  `clang-scan-deps`) or MSVC 19.34, or a module it imports that is not
  there: the option is turned off with a warning that says why, and the
  build goes on with the headers [see `cmake/CheckModule.cmake` of SMS++]

- `write_dual_solution()` finds the bounds of each column in constant time,
  from a bound per column kept up to date when Variable and bounds are
  added or removed, with the few columns having more than one in a map,
  instead of looking for them with a `dynamic_cast` among the active stuff
  of every Variable at each call, which on an `InvestmentBlock` over a
  `TwoStageStochasticBlock` solved as a MILP took more than half of the
  time; the duals written are the same

- `MILPSolver::clear_problem()` gives back the memory of the arrays the
  model is loaded from, which `clear()` kept, so that a `Solver` no longer
  holds a second copy of its model next to the one of the back-end

- the minimum versions of the QP back-ends are those their code builds and
  passes the tests with, checked by CMake: MOSEK 11.0.1 (was 10.0, which
  lacks some error codes), ProxSuite 0.4 (was 0.6), qpmad 1.5, DAQP 0.8.2
  and Clarabel.cpp 0.11.1, the last two from their headers, which carry no
  version number, as does qpOASES when it has no CMake configuration;
  the configuration of the installed MILPSolver asks for the same
  versions

- the CI runs the batteries of the QPs of qpbenchmark (`batchMPC_C`,
  `batchMM_C` and their dense versions) in a stage `test-qpb` of their
  own, after `test-miqp`, and the job `test` leaves them out

- `load_problem()` scans the columns with buffers kept for the whole load,
  rather than with a std::set, a std::map and two vectors of its own for
  each column, the entries of a column being the same in the same order,
  and `GRBMILPSolver` gathers the nonzero diagonal of a quadratic objective
  in one pass rather than erasing the zeros one at a time

- `HiGHSMILPSolver` leaves `qp_regularization_value` at the 1e-7 of HiGHS,
  the 1e-5 of 0.10.0 making many QPs less precise and slower (the Lagrangian
  dual of a UC master and of an SDDP stage); a QP that the active set QP
  solver of HiGHS does not solve is solved again from scratch and then with
  the Hessian regularized by 1e-5 and by 1e-4, and if none of these solves
  it the Solver throws, saying which Solver or stabilization to use instead,
  rather than returning a solution that is not there

### Fixed

- `GRBMILPSolver` solves a continuous model again from scratch with the
  primal simplex when Gurobi calls it optimal with a solution that violates
  it far beyond the feasibility tolerance (more than 1000 times it, and
  1e-6), as the dual simplex of Gurobi 13.0 does on a QP that is infeasible,
  which the primal simplex and the barrier tell infeasible

- `GRBMILPSolver` no longer passes to GUROBI a null change of a quadratic
  coefficient of the objective, which came with every change of the linear
  coefficient of a term of a `DQuadFunction` alone: GUROBI drops the simplex
  basis whenever the quadratic part is touched, even by a null change, so
  that the next solve started from scratch instead of re-optimizing from
  the previous basis

- `GRBMILPSolver` solves a continuous model once more from scratch, with no
  basis, when Gurobi stops on numerical troubles (status `NUMERIC`), which
  the simplex warm-started from the basis of the previous solve can meet
  where a solve from scratch does not, e.g., on the master of the
  `BendersDecompositionSolver` of a hierarchy with stages of `HQPBlock`

- with MOSEK, CMake no longer warns, for every target that links MILPSolver,
  that the libtbb that MOSEK keeps next to its library hides the one of the
  system (e.g., of SCIP): MOSEK is linked from a directory of the build tree
  that holds only links to libmosek64, which finds a libtbb by itself, and
  the installed library finds MOSEK in its directory

- `FindHiGHS.cmake` finds HiGHS with the compilers of MinGW (MSYS2) as on
  Unix, by its import library, instead of asking for the DLL as for MSVC:
  HiGHS was not found there, and MILPSolver was built without it

- `test_farkas` reads its :MILPSolver and their parameters from
  `LPPar-farkas.txt` and `QPPar-farkas.txt` instead of setting them in its
  code, HiGHS being there with the simplex method and with the interior point
  method, with both of which it has to give a certificate; `LPPar-ipm.txt`
  gives the interior point of MOSEK by its name, its number in MOSEK 12 being
  the new dual simplex in MOSEK 11

- on Windows, the executables that copy their DLLs next to themselves
  are linked one at a time (a job pool of Ninja), since two copies of the
  same DLL into one directory collided (e.g., with the clang++ of MSYS2)

- with the compilers of MinGW (MSYS2) the target asks whoever links it
  for the symbol that forces the module in, as with MSVC and on macOS:
  the linker imports a DLL only for the symbols asked for, so that a
  program that used none had the module left out and its classes
  missing from the factory

- `HiGHSMILPSolver::has_dual_direction()` has HiGHS compute the ray, by the
  simplex method, when it proved the infeasibility with none at hand (e.g.,
  after the interior point method), and `HiGHSMILPSolver` accepts
  `intHomogeneousDirection` 1, whose multipliers `get_dual_direction()`
  already computed out of the matrix: an infeasible inner problem solved by
  the interior point method gave no feasibility cut

- `cmake/FindSCIP.cmake` no longer wants in the cache, on Windows, a
  `TBB_DLL` that nothing sets, so that a configure there takes SCIP from the
  cache

- `cmake/FindCPLEX.cmake`, `cmake/FindGUROBI.cmake`, `cmake/FindMOSEK.cmake`,
  `cmake/FindHiGHS.cmake` and `cmake/FindSCIP.cmake` keep the version of a
  found library in the cache, with the include directory it is read from, and
  read it again when that directory changes: the check of the cache wanted
  the version, which was not cached, so that every configure searched the
  library again

- the find modules drop the cached paths of a library when one of them does
  not exist any more (e.g., in a build directory configured once outside and
  once inside a container, or after an upgrade), so that all of them are
  searched again; the stale include directory was kept, since `find_path()`
  does not search a cached one again, and the configuration stopped on
  reading the version from a header that is not there (`FindMOSEK.cmake`,
  `FindCPLEX.cmake`) or went on with a library that is not there [see
  `cmake/Find*.cmake`]

- `FindMOSEK.cmake` and `FindGUROBI.cmake` (`FindCPLEX.cmake` on Windows)
  search the include directory again whenever they take the library from the
  directory of the version they find, so that include directory and library
  come from the same version (a build directory with `MOSEK_INCLUDE_DIR` in
  `/opt/mosek/11.0` got the library of `/opt/mosek/12.0`)

- a change of the weight of the Objective of a Block below which an
  Objective is quadratic (say, the copies of a `ThermalUnitBlock`, whose
  Objective is a `DQuadFunction` also with no quadratic coefficient) no
  longer has the problem loaded again: the diagonal of the quadratic part
  changes only in the columns whose quadratic coefficient is not 0, and is
  written in place by `set_quadratic_objective()` in Gurobi, HiGHS and
  MOSEK, and in CPLEX while its quadratic part is separable; off-diagonal
  terms below the changed Block still have it loaded again

- `GRBMILPSolver::get_dflt_str_par()` gave an empty string: the value of
  Gurobi was written in a string of length 0

- the strings returned by `get_str_par()`, `get_dflt_str_par()` and
  `*_par_idx2str()` of the `:MILPSolver` are one per thread, and the defaults
  are read under a lock, so that `Solver` in different threads can be
  configured together

- `GRBMILPSolver` creates its model under the lock of the environment it
  shares with the other ones, which a Gurobi environment needs when it is
  used by more than one thread

- `GRBMILPSolver::get_lb()` (`get_ub()` when maximizing) never exceeds the
  value of the solution: on a continuous QP solved with `NonConvex` left at
  its default Gurobi may publish an `ObjBound` above `ObjVal` (e.g.,
  1.2e-2 against an optimum of 7.1e-4 on the master problem of a Benders
  decomposition), which was returned as the lower bound

- the section of `cmake/FindPIPS.cmake` that keeps the MPI libraries in the
  link restores the `--as-needed` state it found (`--push-state` /
  `--pop-state`) instead of turning `--as-needed` on: it dropped from the
  link of a consumer the libraries of the modules that follow and that it
  does not call directly, such as BranchAndXSolver in the testers of UCBlock,
  so that their classes were not in the factories

- `HiGHSMILPSolver` returns `kError` on a continuous QP that the active set
  of HiGHS declares optimal with a primal-dual objective error above
  `QPObjectiveError` (1e-3): on the unbounded master problems of a bundle
  with vertical linearizations, whose Hessian is singular, HiGHS 1.15.1
  ends at a finite point with the status optimal and an error close to 1,
  and so it did on 16 of 190 QPs (the master problems of `PFB`, MMCF and UC
  and the QPs of `qpbenchmark`), 11 of them unbounded, all with an error
  of at least 3.6e-3, while 8 of the 174 it solves right have an error
  above 1e-3, which are now `kError` as well

- `CPXMILPSolver`: a change of the coefficients of a `DQuadFunction` in the
  `Objective` whose `Variable` has left the `Function` before the change is
  handled (by a `Modification` still in the queue) passed to CPLEX entries
  that had not been written, and the deltas of the following `Variable`
  shifted by one; so did `GRBMILPSolver` and `SCIPMILPSolver` with the
  deltas. The `Variable` added to a `DQuadFunction` that has already left it
  is now left alone, rather than being given an uninitialized quadratic
  coefficient

- `SCIPMILPSolver`: a `Variable` taken out of a quadratic `Objective`, or
  a quadratic coefficient that goes to 0, threw "SCIP does not currently
  support the removal of quadratic terms", after which the solutions were
  wrong; the term now stays in the expression with coefficient 0. A
  `Variable` put back into a `DQuadFunction` or a `QuadFunction` whose term
  was there changed the coefficient of the next term, with the wrong sign

- `HiGHSMILPSolver`: a continuous QP whose columns are all bounded, that
  the active set QP solver of HiGHS calls unbounded (which it does, up to
  1.15.1 at least, of some convex QPs it takes for nonconvex ones), is no
  longer returned as `kUnbounded`: it goes through the attempts of a QP
  the active set has not solved, and if none solves it the `Solver` throws

- `ProxQPMILPSolver` and `HPIPMMILPSolver` start from the previous solve
  also after a Modification: the `clear_problem()` that
  `MILPSolver::load_problem()` calls threw away the solution of ProxQP and
  the memory of HPIPM, hence every solve after a Modification started from
  the initial guess

- `SCIPMILPSolver` with `intComputeDuals` gave no duals (all of them
  `SCIP_INVALID`, i.e., 1e+99) after a change of the costs that left the
  previous solution optimal: SCIP keeps the solutions of a solve when the
  problem changes and gives them to the next one as candidates, one of
  them became the best solution in place of that of the LP, and the duals
  belong to the latter. `intComputeDuals` now sets `limits/maxorigsol` to
  0, so that no solution is carried over

- `MOSEKMILPSolver` gives the diagonal of the Hessian the value of the
  quadratic coefficient of the objective, not the sum of the deltas of
  its changes: a coefficient that went back to its value after a few
  changes kept a rounding error, which on a singular Hessian (e.g., the
  Wolfe dual of a SVM with a polynomial kernel) made MOSEK refuse the
  objective as not convex

- `FindHiGHS.cmake` links the extras library of HiGHS (`libhighs_extras.a`)
  after a static `libhighs.a`, which calls its functions from HiGHS 1.15
  on: a static build of HiGHS, as the one of vcpkg, left the tools and the
  consumers of MILPSolver with undefined references to
  `HighsExtras_getApi`

- the duals of a model with quadratic constraints in `GRBMILPSolver` and
  `CPXMILPSolver`, and the index of a linear row among them, no longer
  read `q_part`, which `load_problem()` empties: they tell the quadratic
  rows by the indices the back-end keeps [see `is_quad_row()`]. Since
  `clear_problem()` gives the memory back, the reading crashed, e.g., in
  `linear_constraints_test` of BundleSolver

- `write_dual_solution()` writes in the quadratic rows the dual that the
  back-end gives them, which it skipped, leaving there whatever was there
  before: `CPXMILPSolver` and `GRBMILPSolver` computed it, and it was lost;
  `GRBMILPSolver` gives a quadratic row with a linear part the dual of its
  linear row, as `CPXMILPSolver` does, and no longer that of the quadratic
  constraint Gurobi gets it with, which has the opposite sign

- the dual that `CPXMILPSolver` writes in a quadratic row was always -1, and
  the duals of the linear rows that follow a quadratic row with no linear
  part were shifted by one: a quadratic row with a linear part takes the
  dual of its linear row, and one with no linear part the multiplier that
  its dual slack gives; `test_qcp_dual` checks them on every back-end that
  takes quadratic rows

- the makefiles build `CPXMILPSolver`, `GRBMILPSolver`, `SCIPMILPSolver`
  and `HiGHSMILPSolver` only if CPLEX, Gurobi, SCIP and HiGHS are there,
  as `CPLEX_PRESENT`, `GUROBI_PRESENT`, `SCIP_PRESENT` and `HiGHS_PRESENT`
  of `extlib` say, as for the optional back-ends, and add their -I and
  libraries only then, and `tools/makefile` builds the tool of a solver
  only if the solver is there: a build without CPLEX (e.g., the image of
  the pipelines) failed on `ilcplex/cplex.h`

- the makefiles of the tests and of the tools build also with g++: they
  take the option that stops at the first error and the one of the
  debugging information, which clang++ and g++ spell differently
  (`-ferror-limit=1` and `-glldb` against `-fmax-errors=1` and `-ggdb`),
  from `SMSppSWERR` and `SMSppSWDBG` of `lib/makefile-OS` of SMS++

- the makefile finds `tools/` also when `MILPSSDR` is an absolute path:
  `./` was put in front of it, which turned `/home/...` into `./home/...`

- `test_farkas` takes the values of `MSK_IPAR_OPTIMIZER` from the `mosek.h`
  of the build and `test/LPPar-ipm.txt` gives the interior point of MOSEK 12:
  MOSEK 12 numbers the optimizers differently, and with it the test asked
  for the deprecated interior point and got no ray on the unbounded QP

- an Objective whose Function is a `PolyhedralFunction` makes the
  exception say that the `PolyhedralFunctionBlock` has to be in its
  linearized representation, rather than that the type of the Function is
  unknown
- `variable_with_index()` and `constraint_with_index()` of a dynamic column
  or row check the index against the dynamic ones, rather than reading past
  them
- `SCIPMILPSolver` gives no unbounded ray when the problem has a quadratic
  objective or quadratic rows: the ray of SCIP is then that of its LP
  relaxation, where they are outer approximated, and on an unbounded QP it
  was not a ray of the problem

- `QuadProgMILPSolver` projects the solution on the bounds of the
  variables, which quadprog has as constraints and satisfies only up to the
  accuracy of the dual method on the regularized Hessian: a fixed variable
  came back up to 4e-3 away from its value, and `ColVariable::set_value()`
  refused it (10 of the 60 cases of the PolyhedralFunctionBlock battery
  with QuadProgMILPSolver as the solver of the master of the bundle)

- the HiGHS that `HiGHSMILPSolver` asks for is 1.8.0 or later: it calls the
  callbacks of the C API of HiGHS, which came with 1.6.0, and
  `Highs_setSparseSolution`, which came with 1.8.0, so that with a HiGHS
  between 1.5.3 and 1.7.2 the configure accepted it and the build failed

- `SCIPMILPSolver` tells whether a quadratic objective is convex from the
  pivots of a sparse LDL^T factorization of Q + tol I, rather than from the
  eigenvalues of a dense Q, which on the QPLIB instances of the MIQP
  battery took longer than the solve itself and outside its time limit

- `SCIPMILPSolver` solved a QP whose objective is not separable by spatial
  branch-and-bound when SCIP is built without LAPACK (through Ipopt), as
  it then cannot prove the auxiliary constraint z >= x^T Q x convex; with
  free variables the search need not end, and it ran forever on the
  re-solve after a Modification and on any solve with `intComputeDuals`.
  SCIP is now told that the problem is convex
  (`constraints/nonlinear/assumeconvex`) when the only nonlinear
  constraint is that of the objective and its matrix is positive
  semidefinite (negative in a maximization), as checked before each solve
  that follows a change of the objective; the first quadratic term given
  to an objective that had none built that constraint with null variables

- `PIPSMILPSolver` threw on a non-separable quadratic objective but solved
  a separable one (a `DQuadFunction`) as if its quadratic terms were not
  there, returning the optimum of another problem

- a MIP solve that `CPXMILPSolver`, `GRBMILPSolver`, `HiGHSMILPSolver` or
  `SCIPMILPSolver` interrupted because a cutoff (`dblUpCutOff`,
  `dblLwCutOff`) was reached returned `kError`, with infinite bounds: it
  now returns `kCutOff`, which `Solver.h` defines for this case, with the
  value of the incumbent and the bound of the search from `get_lb()` and
  `get_ub()` as after `kStopTime`, and the incumbent as the solution
  (`SCIPMILPSolver` gives it with `kCutOff` as well), and `GRBMILPSolver`
  no longer warns of an interrupted run for it. A `LagBFunction` or
  `BendersBFunction` passes the status of its inner Solver on, and a
  `BundleSolver` that gives them targets (`intTrgtMng`) stopped with
  `kError` at the first component that reached one, while it reads
  `kCutOff` as an evaluation stopped early; `test_cutoff_status` expects
  `kCutOff`, a solution beyond the cutoff and a valid bound

- the cutoffs `dblUpCutOff` and `dblLwCutOff` of a `ComputeConfig` never
  reached a solve: `CPXMILPSolver`, `GRBMILPSolver`, `HiGHSMILPSolver` and
  `SCIPMILPSolver` set them back to infinite whenever they loaded the
  problem, in `set_Block()` (which a `BlockSolverConfig` calls after giving
  the `ComputeConfig`) and at any reload, and now keep them as any other
  parameter. A lower cutoff alone did not install the callback that checks
  them, which compared it with + infinity, and the callbacks compared the
  cutoffs with the values of the solver, which lack the constant of the
  objective. `GRBMILPSolver` also checks the cutoffs at each new
  incumbent, unless it separates lazy constraints, since a short run may
  find its solutions with no call of the callback in between

- the callback of `HiGHSMILPSolver` did not interrupt a minimization that
  reached a cutoff, and took the incumbent for the bound, so that the
  lower cutoff of a maximization stopped it at an incumbent below the
  cutoff with nothing proved; it now reads the bound of HiGHS and
  interrupts a minimization as a maximization

- `SCIPMILPSolver` did not stop at a cutoff: the constraint handler it
  installed for one did nothing with it, and added to a solved problem, as
  a cutoff given after a solve made it, returned `SCIP_INVALIDCALL` (-8) as
  the status of `compute()`. An event handler now interrupts SCIP at a new
  incumbent or at a solved node that reaches a cutoff, which ends the solve
  with `kCutOff` as for the other `:MILPSolver`; the constraint handler of
  the separation is added once, to the original problem with the
  transformed one gone, and again after the problem is loaded again.
  `test_cutoff_status` attaches each `:MILPSolver`, `SCIPMILPSolver`
  included, with an upper cutoff, a lower one and both in its
  `ComputeConfig`, to a maximization and a minimization MIP with a constant
  in the objective, and checks that the first solve stops at the first
  solution if that reaches a cutoff and gives the optimal value otherwise

- `HiGHSMILPSolver` wrote (`write_lp()`, `strOutputFile`) the model with
  the slack columns of the free rows that an interior point solve had added
  to it: it now writes a copy without them, the rows free again, which
  leaves the model and the solution of HiGHS as they are;
  `test_ipm_free_rows` checks that each `:MILPSolver` writes the same model
  before and after a solve

- `HiGHSMILPSolver` threw "unknown status" on a run that HiGHS ended with
  the model status Interrupt, which its callback asks for when a cutoff is
  reached on a maximization MIP, or with Postsolve error: both are now
  `kError`, as an aborted or interrupted run of `CPXMILPSolver` and
  `GRBMILPSolver` and a presolve or solve error of HiGHS are;
  `test_cutoff_status` solves a maximization MIP with an upper cutoff that
  its first integer solution reaches with each `:MILPSolver`

- the interior point of HiGHS up to 1.15.1, asked for on an LP without
  presolve, solved another LP whenever a row with no finite side came
  before a row with two finite sides: the LP that HiGHS builds for IPX
  drops the free rows and renumbers the others, but puts the slack of a
  row with two finite sides in the row with its original index
  (ERGO-Code/HiGHS#3319), so that a feasible LP could be declared
  infeasible with no error to tell. `HiGHSMILPSolver` now gives each free
  row, before the interior point solves the LP (also as the second attempt
  after a failed simplex), a free slack column s, the row becoming
  a'x + s = 0: the rows keep their index and the free ones their dual value
  of 0, the slacks are out of every solution read and go at the next
  Modification, which loads the problem again. The remedy is compiled only
  with a HiGHS up to 1.15.1; `test_ipm_free_rows` checks the interior point
  of each `:MILPSolver` on such an LP and on its changes

- an LP on which HiGHS ended with model status Solve error got no second
  attempt, and the second attempt after an Unknown was always the interior
  point, even when the interior point was the algorithm that had failed:
  `HiGHSMILPSolver` now solves again with the other algorithm after either
  status, the simplex if the `solver` option asks for an interior point and
  the interior point otherwise. The interior point of HiGHS (up to 1.15.1
  at least) fails at random with a Solve error on an LP with a free row
  that is not the last one, reading past the end of its list of free rows
  (ERGO-Code/HiGHS#3319), which stopped the Solver of the inner Block of
  some `InvestmentBlock` instances with `kError`

- `GRBMILPSolver` gave a row with no finite side, and a relaxed one, to
  GUROBI as a'x <= GRB_INFINITY, a row with right-hand side 1e100 on which
  a warm re-solve after a change of the coefficients of other rows ends in
  numerical trouble (status 12, from a right-hand side of 1e33 on): such a
  row is now the equality a'x + s = 0 with a free slack s, which keeps the
  index of the row, as the ranged rows keep theirs, and the slack gets its
  bounds back when a side becomes finite or the row is enforced; a row that
  is still relaxed stays free when a side of it changes

- the bound of `CPXMILPSolver` on the side of the optimum it has not proved,
  on a continuous problem stopped by a limit, was the value of whatever
  point CPLEX had (0 with no point at all), which is no bound: it is now
  that value only if the point is a dual feasible basis, and -INF / +INF
  otherwise; on a problem with integer variables a best bound that CPLEX
  does not have is now infinite as well. The same for `SCIPMILPSolver`,
  whose bounds were SCIP's infinity (1e20) where SCIP has none

- a double parameter set out of the range that the back-end admits (an
  infinite or a negative `dblMaxTime`, say) was refused by CPLEX, GUROBI
  and HiGHS, which kept the previous value, so that a Solver solved once
  with `dblMaxTime` 0 did not reach the optimum after the time limit was
  lifted with `dblMaxTime` = INF; SCIP refused it with an error. It is now
  taken as the nearest end of the range

- the bound of `GRBMILPSolver` on the side of the optimum it has not proved
  (`get_lb()` when minimizing, `get_ub()` when maximizing) on a continuous
  problem whose solve does not end optimal, e.g., stopped by the time limit
  or with a sub-optimal solution, unless `NonConvex` is 0: it was GUROBI's
  infinity (1e100) or its "undefined" (1e101), finite numbers that the
  callers took for a bound. A `LagBFunction` whose inner Block is such a
  problem built from it a linearization with a constant of the order of
  1e100, which made the master problem of the `BundleSolver` above it fail
  at every call thereafter. The bound is now infinite

- the rows that a Block separates in the callback of a solve became rows of
  the model at the following `compute()`, all of them and for good, whether
  the back-end had used them or not: on a unit commitment re-solved after
  changes of the costs the perspective cuts of the first solve took the
  model from some 1500 rows to more than 70000, half of them copies of one
  another and most nearly parallel, and with them GUROBI declared optimal
  a solution with a value worse than the optimum by 18 out of 34800. Those
  rows are now given to the back-end as user cuts or lazy constraints of
  the solve they are separated in, and are kept in a pool, out of the model,
  that the callback gives back whenever they are violated (the most
  violated one on each set of variables), so that the model keeps the rows
  of the formulation alone; the pool becomes rows of the model, as before,
  only before a solve that does not separate lazy constraints (with HiGHS,
  whose callback cannot give them, always), and a Block that removes one of
  its rows from the pool is followed [see `separate_in_callback()`]

- the coefficients of the quadratic part of a constraint were stored as
  `float` between the scan of the Block and the loading into the backend,
  so that each of them reached the solver rounded to some 7 significant
  digits (those of the envelope of the cosine of `ACNetworkBlock`, for
  instance); they are now kept as `double`, as all the other coefficients
  of the model

## [0.10.0] - 2026-10-09

### Added

- the tests of this directory carry the label of the module, so that the
  pipeline, which selects with `ctest -L <module>`, runs them: they were built
  and never run. The configurations they read name the four `:MILPSolver`
  backends, each with the `ComputeConfig` that goes with it, and
  `keep_available_Solvers()` of the new `test_common.h` keeps the first ones
  this build has before the configuration is applied, so that the same file
  works wherever it is run; a test needing more backends than there are gives
  up with the 77 that `ctest` reads as "skipped" rather than failing, which is
  what `test_dynamic`, which needs two of them, does on a machine with one

- `test/test_farkas.cpp` and `test/test_groups.cpp`, i.e., the two testers
  that used to live in the suite of this module in `tests/`: the first asks
  for the certificate of an infeasible and of an unbounded model and checks
  its sign and its scale, the second builds a model out of the groups of a
  Block and changes it by groups, and neither of the two needs a Block of
  another module to exist, so they belong here

- `process_group_modification()`, which is asked whether a whole
  GroupModification is one single operation of the back-end before the group
  is taken apart: the shape it recognises is the column, declared by a
  `VariableGroupMod`, and it is handed to `add_columns()` / `remove_columns()`,
  virtual and answering false unless a back-end implements them, so that a
  back-end that does not keeps exactly the behaviour it had. GRBMILPSolver
  implements both: a batch of columns is one `GRBaddvar` each plus one
  `GRBchgcoeffs` and one `GRBsetdblattrlist` for all of them, and removing a
  column is one `GRBdelvars` with none of the coefficient changes, which the
  deletion does by itself

- `for_each_row_addition()`, which walks a Modification and the groups inside
  it looking for additions of FRowConstraint

- the shapes that a group need not declare, recognised from what it holds:
  changes of the linear coefficients, of the bounds of the columns and of the
  sides of the rows, each batched on its own and in the order they were
  issued, with `change_coefficients()`, `change_bounds()` and
  `change_sides()` to execute them (virtual, answering false unless a
  back-end implements them, GRBMILPSolver implementing all three). Groups
  nest, so the leaves of a group inside a group belong to the same batch,
  while a structural change, or a group declaring a shape of its own, closes
  the batch, is executed on its own and opens the next one

- the same three shapes executed by CPXMILPSolver, with one `CPXchgcoeflist`
  and one `CPXchgobj` for the coefficients, one `CPXchgbds` for the bounds
  and one `CPXchgrhs` plus one `CPXchgsense` for the sides, and by
  HiGHSMILPSolver, with the `*BySet` calls, whose sets have to be ordered and
  without repetitions; `Highs_changeCoeff` has no batched form, so on HiGHS a
  group of coefficients is executed one change at a time. SCIPMILPSolver
  implements none of the three and keeps the behaviour it had

- the column, i.e., `add_columns()` and `remove_columns()`, also on
  CPXMILPSolver and HiGHSMILPSolver: what a group of the column shape holds
  is read once and for all by `read_column_group()` in the base class, each
  back-end writing it with the calls it has

- the shape of a batch of fixings, i.e., of VariableMod, executed by
  `change_variables()`: fixing a column is writing its two bounds, hence a
  whole set of them is two calls on GUROBI, one on CPLEX and one on HiGHS.
  A batch of fixings and one of changes of the bounds are executed in the
  order they were issued, both being about the same attribute of the model,
  and a batch carrying a change of integrality is refused

### Changed

- a batch of changes of the sides that holds a row GUROBI keeps as a ranged
  one is executed whole rather than refused: such a row is an equality whose
  range lives in the upper bound of the auxiliary column standing for its
  slack, and those are three lists like any other. Only the row that becomes
  ranged for the first time goes on its own, a column having to be created
  for it

- a Modification that the Solver does not execute no longer closes the batch
  of a group: a PolyhedralFunctionMod is one, the PolyhedralFunctionBlock
  answering it with the equivalent changes of the abstract representation,
  and closing the batch on it had the cascade of a whole bundle of cuts come
  out one cut at a time

- the coefficients of the Objective a change has to be read back from are
  read in one call rather than one column at a time, which also brings the
  model up to date once instead of once per column

- GRBMILPSolver maps GRB_SUBOPTIMAL to kLowPrecision rather than to kOK,
  since a solution that does not satisfy the optimality tolerances carries
  no accuracy promise; the callers that read the status of a component,
  BundleSolver among them, take it as inexact information

- the Gurobi environment is one for the whole process, created by the first
  GRBMILPSolver and released by the last one, since every environment is a
  session of the license and one per Solver does not scale: a decomposition
  with one component per Solver has the license service refuse the sessions
  it asks for. What a Solver keeps to itself, i.e., the parameters, lives in
  the environment of its own model, which is where `set_par()` writes them
  and where they are read back from

- the errors that have nothing to do with the model being solved, i.e., the
  license service unreachable or refusing the request, are returned as
  kError by GRBMILPSolver instead of being thrown, so that whoever asked
  decides what to do with a computation that may have been running for hours

- `grb_pars` probes by name the parameters that the enumeration of Gurobi
  does not return, so that the table it writes carries them as well

- the makefile asks for `-O3 -DNDEBUG` and nothing else, the macro of the
  patch for `boost::any` on macOS having no reason to be there since there is
  no `boost::any` left in the core

- whoever links the module keeps it: the classes of a module register
  themselves in the factory from a static initialiser, and a linker that
  drops what looks unused takes the registration away with it, so the target
  now tells whoever links it to keep the symbol that forces the module in,
  and on ELF, where naming the symbol is not enough, the library as a whole

- GRBMILPSolver says out loud which status stopped it when that status is a
  failure of the run and not an answer about the model: an interrupt,
  numerical difficulties it cannot recover from, an asynchronous run that is
  not over and the work and memory limits all reached the caller as `kError`
  and nothing else, so that a batch showed a failure indistinguishable from a
  wrong answer, and from the refusal of the license below

- GRBMILPSolver says out loud when the license service refuses the request:
  the errors that have nothing to do with the model that was being solved
  (`GRB_ERROR_NO_LICENSE`, `GRB_ERROR_NETWORK`, `GRB_ERROR_JOB_REJECTED`,
  `GRB_ERROR_CSWORKER`, `GRB_ERROR_CLOUD` and `GRB_ERROR_SECURITY`) were
  mapped to `kError` in silence, so that a batch running into one of them,
  which is what happens when too many sessions of the same license are open
  at the same moment, showed a failure indistinguishable from a wrong
  answer; the status is unchanged, a line on `cerr` now names the reason

- GRBMILPSolver asks again when the license service refuses an optimization,
  as it already did for the start of the environment: the refusal comes in
  the middle of a run, when the token of the session is renewed while the
  license has as many sessions open on other machines as it allows, and a
  single one made the Solver fail, and with it, e.g., a nested Lagrangian
  dual 30 minutes into its run. `GRBoptimize()` is now attempted up to 16
  times, the wait doubling up to 30 seconds (about 6 minutes in all), with a
  line on `cerr` at the first refusal; after the last one the status is the
  `kError` of before

### Fixed

- a batch of fixings that names the same column more than once, e.g., a
  ColVariable fixed and unfixed on the same channel, gave GRBMILPSolver and
  CPXMILPSolver one entry per change in the same `GRBsetdblattrlist` /
  `CPXchgbds`, neither of which says which entry wins, and on Gurobi the
  column stayed fixed; each column is now sent once, with the last state of
  the batch, as HiGHSMILPSolver already did and as the changes do one at a
  time. The new `test/test_batch_fix.cpp` checks it on every registered
  `:MILPSolver`

- SCIPMILPSolver ignores a change of the bounds of a fixed ColVariable, as
  the other back-ends do: it wrote the new bound over the fixing, so that a
  Variable fixed and then given a new bound came back from SCIP with a value
  other than the one it was fixed at

- the documentation of `intThrowReducedCostException` in `MILPSolver.h` and
  `GRBMILPSolver.h` gives its default as 1, which is what
  `get_dflt_int_par()` returns, and says that a Solver to which no
  `ComputeConfig` has been applied starts with 0

- the reduced costs go to the bounds of the column they belong to also when
  the model has dynamic columns: they were handed out walking the static and
  dynamic Variable of each Block in turn, while the dynamic columns all come
  after the static ones, so that each dynamic column of a Block shifted the
  reduced costs of all the columns of the Block that follow, e.g., the duals
  of the bounds of an easy component in the master problem of a bundle

- the active set QP solver of HiGHS, which declares some convex QPs
  non-convex and stalls on others (ERGO-Code/HiGHS#3322, fixed by #3325,
  which no release of HiGHS has yet), is stopped by HiGHSMILPSolver after
  an iteration limit (the largest of 10000 and 10 times the rows and columns
  of the QP), unless the configuration sets one, and a QP that it has not
  solved is solved again from scratch, which gets it out of a stall, and if
  still not solved once more with the Hessian regularized by 1e-4; the QPs
  solved at the first attempt are solved as before

- `SCIPMILPSolver` keeps finite solutions only in the store of SCIP
  (`misc/finitesolutionstore`, now 1 by default): the presolve could fix at
  an infinite bound a free Variable that the deleted rows had left with no
  constraint, and once rows on it were added back that stored solution,
  whose rows have infinite activity, still passed the check and was taken
  for the optimal one; `batch-dynamic` and `batch-dynamic-L` compared it
  with Gurobi and failed in every pipeline

- `test_cuts` compares the optimal value with a relative tolerance of 1e-6,
  that of the feasibility of the lazy constraints in the Solver, instead of
  1e-7: Gurobi closed `batch-cuts` 1.2e-7 below the optimum on the 2 vCPU
  runners of the pipeline, a value within its tolerance that the test took
  for a wrong one

- the default and the current value of a string parameter of
  `CPXMILPSolver` and `HiGHSMILPSolver`, and the name of a parameter of
  `CPXMILPSolver`, were empty: the C library wrote them into a `std::string`
  only reserved, whose length stayed 0, so that a non-differential
  `ComputeConfig` set every string parameter it did not give to "", which
  CPLEX refuses for `CPXPARAM_CPUmask` (error 3700, nothing solved) and HiGHS
  for its enumerated options; `HiGHSMILPSolver` also wrote the current value
  of the option past the end of an empty string

- `HiGHSMILPSolver::get_dual_direction()` wrote the reduced costs, `numcols`
  of them, where `Highs_getSolution()` puts the `numrows` row values, which
  corrupted the heap when the rows are more than the columns, e.g., in the
  subproblems of a `BendersDecompositionSolver`; the multipliers of the
  columns are now those of the ray, `c - A' y`, or `- A' y` with
  `intHomogeneousDirection`, as in `CPXMILPSolver`, rather than the reduced
  costs of the current solution

- a dynamic `ColVariable` added already fixed, such as the one of a hard
  clause of `SATBlock::add_clauses()`, entered the problem with its bounds
  rather than with its value, in all the four backends, so that the solution
  could move it; `fix_bounds()` restricts the bounds of the new column to
  the value, as the loading of the problem already did

- `HiGHSMILPSolver::get_lb()` of a minimization, and `get_ub()` of a
  maximization, stopped by the time or by the iterations: they gave the value
  of the solution found so far, which is not a bound on the optimum, and a
  cross-check took it for the optimum. A MIP gives now the dual bound of the
  search (the information `mip_dual_bound` of HiGHS, which its C API exposes),
  and an LP, which has no such bound when stopped, gives -INF (+INF)

- `:HiGHSMILPSolver` loads the problem again whole, as for an
  NBModification, whenever a Modification is pending and the algorithm is
  the interior point (`solver ipm`): on a problem changed in place, HiGHS
  1.15.1 can end in a segmentation fault when the crossover is imprecise and
  the simplex cleans the solution up, which it does not on the same problem
  loaded whole. `MILPSolver::reload_on_modification()` is the hook, false
  for every other back-end

- `GRBMILPSolver::has_dual_solution()` probes the reduced costs of a model
  with no rows, which has no multiplier to probe: it used to ask Gurobi for
  the first one, which fails, and answer that there is no dual solution

- `:HiGHSMILPSolver` sizes the scheduler of threads of HiGHS per calling
  thread, since that is how HiGHS keeps it: with a count shared by the whole
  process, a thread whose scheduler had started with the default number of
  threads could be asked to run with another one (e.g., the one of a master
  with `intMaxThread` 1) while other threads were running, and HiGHS refused
  the run with an error, which is what made the subproblems of a
  `ParallelSDDPSolver` fail when all of them used HiGHS

- `CPXMILPSolver::get_lb()` and `get_ub()` give a bound when CPLEX ends in
  `kLowPrecision`, instead of an infinite one on both sides: on the side of
  the value of a solution the value is given if CPLEX says the solution is
  primal feasible, and on the side of the bound only for an LP whose basis
  CPLEX says is both primal and dual feasible, hence optimal. A
  `LagBFunction` whose inner Block is such an LP (e.g., in
  `CPX_STAT_OPTIMAL_INFEAS`) gave the bundle two infinite bounds, and the
  bundle stopped without cuts

- `GRBMILPSolver::get_lb()` for a minimization problem, and `get_ub()` for a
  maximization one, give no longer the value of a `GRB_SUBOPTIMAL` solution
  of a continuous problem as the bound, which it is not: the bound is
  infinite there, while the bound of the branch-and-bound of an integer
  problem stays

- on macOS a program linking the module lost the classes the module
  registers in the factories when the linker dropped the library, as it
  does under `-dead_strip_dylibs`, which conda sets: the target now asks the
  linker for the symbol that forces the module in (`-u`), which ld64,
  unlike the ELF linker, counts as a use of the library

- the active set QP solver of HiGHS declared some convex QPs non-convex,
  e.g., the master problem of the proximal BundleSolver, which then failed
  at most iterations: whether it did depended only on the order of the
  columns, the same model written in the order of a `.lp` file being solved.
  `qp_regularization_value` now defaults to 1e-5 instead of the 1e-7 of
  HiGHS, which solves them and moves the optimum by less than 1e-10; it only
  acts on QPs, and a configuration can still set it

- the two configurations of the testers of the duals asked for
  `CPXPARAM_MIP_Tolerances_Integrality`, a parameter of CPLEX alone and an
  integrality tolerance in a configuration for an LP: a build without CPLEX,
  where the :MILPSolver that reads them is another one, died on the name.
  It is commented out as the other parameters of CPLEX in the same files
  already are

- the testers that try each :MILPSolver in turn skipped the ones the build
  does not have by constructing them, while `Solver::new_Solver()` throws
  rather than returning `nullptr` on a name the factory does not hold, so
  `test_dual`, `test_farkas` and `test_groups` died with `CPXMILPSolver not
  present in Solver factory` wherever CPLEX is not installed; they ask
  `Solver::has_Solver()` first, and the BlockSolverConfig read by `test_dual`,
  which names one :MILPSolver, has a name the factory does not hold replaced
  by the first one it does, saying which took its place

- PIPSMILPSolver takes dynamic Constraint and Variable: the index of a static
  one, an `int` whose absence is `Inf< int >()`, was compared with
  `Inf< Index >()`, which is larger, so that every dynamic element was given
  the row or column `Inf< int >()` and the callbacks threw; the Benders form
  of `tssb_solver -k`, whose coupling is dynamic, is now solved, with the
  here-and-now Variable in the first stage of PIPS-IPM++

- the dual of a dynamic Constraint was the dual of some other row. The rows of
  the model are numbered with the static ones of every Block first and the
  dynamic ones after them, while the duals were written back by walking the
  groups of each Block in turn with a running counter, so that a dynamic row
  was handed the dual of a static one. The static rows are now written by that
  counter alone and the dynamic ones through `idx_to_dcon`, the map kept in
  the actual solver-row order, as `write_var_solution()` already did for the
  dynamic columns with `idx_to_dvar`. A Benders decomposition, whose coupling
  rows are dynamic Constraint of the Block that wraps a subproblem, read from
  them the prices of unrelated rows and built cuts that were not valid, which
  is how this came out; `test/test_dual.cpp` has the case

- GRBMILPSolver set `InfUnbdInfo` on every model, so that a certificate of
  infeasibility or of unboundedness was always there as it is in CPLEX; on
  GUROBI 13.0 a model that the dual simplex solves with that parameter on is
  answered "optimal" although it is unbounded, and the Solver returned a
  finite value for a problem that has none (12.0 answers it correctly, with
  every method). The status is now decided by a solve that leaves the
  parameter alone, and a model that turns out to be infeasible or unbounded
  is solved again with the parameter on, and with the primal simplex when it
  is unbounded, which is the method the ray comes out of; a model that is
  neither no longer gives up the reductions that parameter disables

- a group of static Variable or Constraint made of several arrays, i.e., a
  `std::vector` of `std::vector` or a `boost::multi_array` of `std::vector`,
  was mapped to the rows and columns of the matrix as if it were one array,
  from the address of its first element, and with more than one array the
  back-end got a broken problem (CPLEX crashing, HiGHS refusing it): each run
  of contiguous elements of a group is now mapped on its own

- CPXMILPSolver passed an infinite side to CPLEX when a row changed so as to
  have no bound at all (e.g., the lower bound of a `>=` row removed), and
  CPLEX answered NaN; a side changed by a Modification, or of a dynamic row,
  is now CPX_INFBOUND when infinite, as it already was when loading

- the scan of `perform_separation()`, in all four back-ends, which looked for
  the added rows only at the first level of the Modification list: a Block
  generating its dynamic Constraint inside an open channel had them arrive
  inside a GroupModification, where the scan did not see them, and the cuts
  were silently lost

- native PolyhedralFunction path in all four backends, with the helper
  `scatter_lf_to_csr` factoring CSR scatter logic across them

- batched `add_dynamic_constraints` taking a CSR matrix, with the
  base loop falling back to the per-row single-constraint API

- ignore-sub-Blocks filter promoted from this module to the
  `Solver` base class API (`Solver::set_excluded_blocks` /
  `is_excluded`), so the legacy `vstrMILPIgnSBlks` parameter has
  been retired and any Solver can now be told to skip a subset of
  the Block tree

## [0.9.1] - 2026-09-13

### Changed

- the start of the Gurobi environment is retried, with a growing wait,
  when the license service refuses it for a transient reason, so that a
  long computation is not lost to a momentary refusal

## [0.9.0] - 2026-09-12

### Added

- PIPSMILPSolver, providing the interface with the parallel
  interior-point solver PIPS-IPM++ (LP problems, Linux only),
  plus the pips\_pars header-generator tool

### Changed

- relaxed-integer LP cut-separation loop (`intRelaxIntVars == 2`) is
  now driven by the base `compute()`

- the version of the module is the git tag of its repository, or the
  VERSION.txt of a release tarball, and the shared library carries it: its
  SONAME is major.minor while the major is 0, and it is installed with an
  RPATH relative to itself, so that an installed tree keeps working wherever
  it is moved

### Fixed

- CPXMILPSolver read `cpx_idx_aux_qvar` past its end in
  `get_var_solution()` and in `cpx_index_of_dynamic_variable()`, which
  crashes on a QCP model whose quadratic constraints have no linear part,
  since those are handed to CPLEX as they are and no auxiliary variable is
  built for them, leaving that vector empty

- HiGHSMILPSolver: `lhs = rhs;` → `lhs = con_lhs;` in batched row
  addition (`add_dynamic_constraints`), which previously set the LHS
  to zero on equality rows

- GRBMILPSolver::get_lb() returned minus infinity for a continuous problem
  that GUROBI solved without a branch-and-bound, OBJBOUND being undefined
  there: where the solve ended optimal, the optimal value is the bound

- the callback of GRBMILPSolver read the solution into a buffer as long as
  the columns of the Block, while the model also has the auxiliary variables
  of the ranged constraints and of the quadratic terms and GUROBI writes all
  of them: the heap was corrupted past the end of the buffer, which then
  crashed inside GUROBI itself. It only showed with the integer variables
  on, the callback being called only in a MIP context

- FindCPLEX, FindGUROBI and FindSCIP compute ARCH when it is not given, as for
  a module built on its own or a project using the installed one, where the
  umbrella does not set it

## [0.8.0] - 2025-12-12

### Added

- possibility of redirecting log stream into specific file in
  all *MILPSolvers

- support for static Variable/Constraint to be contained in
  std::vector< std::vector > and multi\_array< std::vector >

- [big] add\_mip\_starts() in base class to provide multiple
  starting solution to the solver, then implemented in all
  *MILPSolver that support it

- callback function in HiGHSMILPSolver

- [big] has\_var\_direction() and get\_var\_direction() in all
  *MILPSolver

- option in SCIPMILPSilver to retrieve dual values by disabling
  presolve operations

- options to retrieve information during computation (callbacks)

- function to evaluate dual values for quadratic constraint
  starting from slack values

- tester for changes involving quadratic [FRow]Constraints and
  [FReal]Objective

- [huge] *MILPSolver class handle [MI-]QP and [MI-]QCQP models

- support new SMS++ Modifications (LinearFunctionModVarsAddd
  and DQuadFunctionModVarsAddd)

- added write_[var/dual]_solution()

- option IntSingleBound in the BlockSolverConfig of test_dual

### Changed

- include files *\_defs.h and *_maps.h are now automatically
  created when needed by both cmake and makefile

- using new un\_any\_thing\_count\_*()

- adapted to new CMake / makefile organisation

- promoted integer parameter intThrowReducedCostException to
  base class MILPSolver

- MILPSolver::set\_par( double ) does nothing and it was not
  defined, but this meant that set\_par( int ) was accidentally
  called in its stead

- improved CPXMILPSolver::objective\_function\_modification: the
  new coefficients are obtained by adding modl->delta() to the
  old ones

- improved query of variables bound in MILPSolver

### Fixed

- several pesky memory leaks

- set\_par( intMaxTime ) in GRBMILPSolver

- writing of dual_values in the Block

- error in SCIPMILPSolver::get\_dual\_solution()

- issues in get\_lb() and get\_ub()

- catastrophic blunder whereby the semantic of "the Objective of
  a Block is its own Objective plus the Objective of all the
  sub-Block, recursively" was *not at all* correctly implemented
  in *MILPSolver

- several minor ones

## [0.7.1] - 2024-02-01

### Added

- Separation of user cuts and lazy constraints is now possible
  with SCIP

- Support for modifying a quadratic objective function in SCIP.

## [0.7.0] - 2023-08-01

### Added

- HiGHS interface

## [0.6.0] - 2023-07-03

### Added

- Gurobi interface

## [0.5.2] - 2023-05-17

### Added

- Support for constant term in the objective function.

- Support for all-important SCIP 8.0.3.

### Fixed

- Destroy the problem before constructing a new one in
  load\_problem() (in SCIPMILPSolver and CPXMILPSolver).

## [0.5.1] - 2022-07-01

### Added

- Support to SCIP 8.0.0 and Cplex 22.1.

- Separation of user cuts and lazy constraints.

### Fixed

- Invert the sign of the dual solution in CPXMILPSolver to follow the
  RowConstraint conventions.

- Scan of ColVariable in CPXMILPSolver.

- Blunder in bound changes in CPXMILPSolver.

- Callback for Cplex versions prior to 12.10.

## [0.5.0] - 2021-12-08

### Added

- MPS support in tool and unit test.

- set\_par( idx_type , std::string && ).

### Fixed

- Bug in SCIPMILPSolver with fixed binary variables.

- Block ownership check while scanning active Constraints.

- SMS++ to CPLEX conversion of Inf values in RHS vector.

- Variable type change handling.

## [0.4.0] - 2021-05-02

### Added

- Full support for CPLEX and SCIP parameters.

- Support for dual solution and dual direction.

- Tools.

### Fixed

- Too many individual fixes to list.

## [0.3.0] - 2020-09-16

### Added

- Support for concurrency.

## [0.2.0] - 2020-03-06

### Added

- SCIP interface.

### Fixed

- Minor bugs.

## [0.1.1] - 2020-02-10

### Fixed

- Minor fix in makefile support.

## [0.1.0] - 2020-01-30

### Added

- First test release.

[Unreleased]: https://gitlab.com/smspp/milpsolver/-/compare/0.12.0...develop
[0.12.0]: https://gitlab.com/smspp/milpsolver/-/compare/0.11.0...0.12.0
[0.11.0]: https://gitlab.com/smspp/milpsolver/-/compare/0.10.0...0.11.0
[0.10.0]: https://gitlab.com/smspp/milpsolver/-/compare/0.9.1...0.10.0
[0.9.1]: https://gitlab.com/smspp/milpsolver/-/compare/0.9.0...0.9.1
[0.9.0]: https://gitlab.com/smspp/milpsolver/-/compare/0.8.0...0.9.0
[0.8.0]: https://gitlab.com/smspp/milpsolver/-/compare/0.6.0...0.8.0
[0.6.0]: https://gitlab.com/smspp/milpsolver/-/compare/0.5.2...0.6.0
[0.5.2]: https://gitlab.com/smspp/milpsolver/-/compare/0.5.1...0.5.2
[0.5.1]: https://gitlab.com/smspp/milpsolver/-/compare/0.5.0...0.5.1
[0.5.0]: https://gitlab.com/smspp/milpsolver/-/compare/0.4.0...0.5.0
[0.4.0]: https://gitlab.com/smspp/milpsolver/-/compare/0.3.0...0.4.0
[0.3.0]: https://gitlab.com/smspp/milpsolver/-/compare/0.2.0...0.3.0
[0.2.0]: https://gitlab.com/smspp/milpsolver/-/compare/0.1.1...0.2.0
[0.1.1]: https://gitlab.com/smspp/milpsolver/-/compare/0.1.0...0.1.1
[0.1.0]: https://gitlab.com/smspp/milpsolver/-/tags/0.1.0
