# test

Three testers for the `MILPSolver` module, each registered as a separate
`ctest` and built by the shared `makefile`.

- `test_cuts` checks that a `:MILPSolver` correctly separates dynamic
  constraints via `generate_dynamic_constraint()`. It builds an
  `NCoCubeBlock` (the unit ball in the L1 norm, encoded with its
  exponentially many "crazy" constraints, separated trivially) and compares
  the repeatedly re-solved optimal value against the trivial optimization.
  The solver and its parameters are read from `MILPPar.txt`; see `batch-cuts`.

- `test_batch_fix` issues on one channel changes that name the same column
  more than once (a `ColVariable` fixed and unfixed, the bound of a
  `BoxConstraint` changed twice, the two mixed) and checks that every
  registered `:MILPSolver` ends up with the last state, as it does when the
  same changes arrive one at a time.

- `test_dual` verifies that the dual solution returned by a `:MILPSolver`
  respects the convention established by `RowConstraint`. The solver is
  configured by `LPPar-dual.txt`. It also verifies that
  `get_dual_solution()` throws, and `compute()` gives `kOK`, for each
  `:MILPSolver` of `LPPar-nodual.txt` that has no dual solution to give,
  and that `get_var_solution()` of `HiGHSMILPSolver` throws on an
  infeasible MIP.

- `test_farkas` verifies that the certificate of infeasibility of each
  `:MILPSolver` of `LPPar-farkas.txt` that the build has, with the
  parameters given there (HiGHS with the simplex method and with the
  interior point method, both of which have to give one), has on each row
  the sign of the optimal dual of the same row, in a minimization and in a
  maximization (where both change sign, the value the solver gives for
  the certificate staying positive), has a positive value on a
  program with two-sided rows and bounds, and, with the homogeneous
  multipliers, does not depend on the Objective; and that the ray of an
  unbounded convex QP is a ray, with the parameters of `QPPar-farkas.txt`.

- `test_certificate` verifies that `GRBMILPSolver` (`LPPar-certificate.txt`)
  solves an infeasible LP again for its certificate when the certificate is
  asked for, and not in `compute()`: the first `has_dual_direction()`
  answers true after a solve, the second one and `get_dual_direction()`
  with none.

- `test_dynamic` provides comprehensive tests for any `CDASolver` able to
  handle Linear Programs: it builds a random LP in an `AbstractBlock`, solves
  it with the first three solvers of `LPPar-dynamic.txt` that the build has
  (two at least), then repeatedly modifies the LP (rows, variables, bounds,
  constants) and re-solves, comparing the results each time; the file has
  `GRBMILPSolver` twice, with and without the names of the rows and
  columns, which GUROBI loads by two paths. See `batch-dynamic` and
  `batch-dynamic-L`. `test_dynamic_rsv`, built from the same source
  where HiGHS is there, compares `HiGHSMILPSolver` with a `HiGHSMILPSolver`
  of the tester that keeps inert columns and rows of its own, reserved at
  the load and fake dynamic ones added and removed among the dynamic ones,
  and with `MOSEKMILPSolver` (`LPPar-dynamic-rsv.txt`, run by
  `batch-dynamic`).

- `test_reserved` verifies the columns that a `:MILPSolver` reserves for
  itself: dynamic columns are added and removed in a program with a cone and
  a quadratic Objective, which `MOSEKMILPSolver` has to solve without loading
  it again, its epigraph being in a reserved column, and in one with
  quadratic rows, whose auxiliary columns `CPXMILPSolver` reserves, with
  dynamic quadratic rows added and removed among them, which the four
  `:MILPSolver` that take quadratic rows have to change in place, the
  auxiliary columns of `CPXMILPSolver` being reserved ones left free or fake
  dynamic ones, and with a MIP start once a binary column is there, which
  `SCIPMILPSolver` has to take after a solve (`MILPCfg-start-SCIP.txt`),
  and with the reserved row of the feasibility pump of `CPXMILPSolver`
  before its reserved columns (`LPCfg-rsv-CPX-pump.txt`); the values, the
  solutions and the duals are compared with those of a Solver attached
  afresh (`LPPar-rsv-cone.txt`, `LPPar-rsv-qcp.txt`). The
  certificate of `get_dual_direction()` of `MOSEKMILPSolver` is checked on an
  infeasible program with a cone and a quadratic Objective, where it must be
  one of the Block.

- `test_objective_sum` verifies that the cost of a column of the base
  `MILPSolver` sums its coefficients in the Objective of two sub-Blocks,
  also after a change of the constant or of a coefficient of one of them
  and after the column is removed from one and added back.

- `test_foreign_bounds` verifies that a `OneVarConstraint` of an excluded
  sub-Block or of the father of the Block, on a column of the problem, is
  not a bound of it, in the value, in the solution, in the safe bound and
  in the optimality conditions (`LPPar-kkt.txt`), also after a change of
  its side, and that its dual is not written.

- `test_foreign_branching` verifies that the branching of a
  `MILPRelaxationSolver` reads the bounds of the problem only: a
  `OneVarConstraint` of the father, of an excluded sub-Block or relaxed
  neither enters the column by the undo of a child nor turns the change of
  a bound into a fixing (`LPPar-branch.txt`).

- `test_outside_vars` verifies that a Variable in a row or in the
  Objective that is not a column, of an excluded sub-Block or of the father
  of the Block, enters the problem as a constant at its current value, in
  the value, in the solution and in the safe bound, also after its value
  changes with no Modification and after a change of the sides of the row,
  with the optimality conditions checked (`LPPar-kkt.txt`), which a
  relaxed row violated by the solution does not fail.

- `test_reduced_costs` verifies that the reduced costs become the duals of
  the bounds of the right Variable when the model has dynamic Variable in a
  Block that comes before the static ones, every registered `:MILPSolver`
  solving a small LP whose duals are known, that a new one of each has
  `intThrowReducedCostException` at its default, and that of two one-sided
  bounds the reduced cost goes to the one the optimum is at, both in a
  minimization and in a maximization.

- `test_dynamic_bounds` verifies that a `OneVarConstraint` added to a
  dynamic group after the load gets the reduced cost of its column, and
  that one removed is no longer written by `get_dual_solution()` (it dies
  with its Modification), every `:MILPSolver` of `LPPar-all.txt` that the
  build has solving a small LP whose duals are known.

- `test_safe_bound_rc` verifies that each `:MILPSolver` that gives a safe
  bound computes it with `intSafeBound` also when a reduced cost points to
  a bound with no `OneVarConstraint` (that of the sign of a Variable, or
  one in the solver only, as a branching writes it), the bound being
  computed out of the duals of the rows.

- `test_low_precision` verifies, on a `MILPSolver` whose back-end answers
  what it is told, that a continuous problem solved with no proof of
  optimality (`kLowPrecision`) gives `kOK` if its gap is within
  `dblRelAcc` or `dblAbsAcc`, is otherwise solved once more if the back-end
  has a way to, and stays `kLowPrecision` only if the gap is still beyond
  the accuracy.

- `test_stopped_bounds` verifies that each `:MILPSolver` of the build,
  stopped by its time limit on a continuous problem, gives on the side of
  the optimum it has not proved an infinite or a valid bound, and not zero
  or a large finite number, and that once the time limit is lifted on the
  same Solver it solves the problem, with the optimal value as both
  bounds.

- `test_free_rows` verifies that each `:MILPSolver` of the build solves
  again, warm and right, a small LP with rows free on both sides after a
  change of the coefficients of other rows, after rows are relaxed and
  enforced again, after the free rows get a finite side and lose it, and
  after two bounds on the same variables (one relaxed at the load) are
  relaxed and enforced again, each value being also that of a Solver
  loaded from scratch.

- `test_ipm_free_rows` verifies that the interior point of each
  `:MILPSolver` of the build that has one, without presolve, solves right
  a small LP with a free row followed by a row with two finite sides, and
  solves it again after the free row gets a finite side and loses it and
  after a row is relaxed and enforced again, and that the model it writes
  after the first solve is the one it writes before; the Solver and their
  options are those of `LPPar-ipm.txt`.

- `test_ipm_fallback` verifies that each `:MILPSolver` of the build with
  `intIPMFallback` solves right a sequence of transportation problems that
  differ in a few costs when the interior point method takes over after the
  first iteration of the simplex, every solve after the first starting from
  the basis of the previous one; the Solver and their options are those of
  `LPPar-ipm-fallback.txt`.

- `test_cutoff_status` verifies the cutoffs of each `:MILPSolver` of the
  build on a maximization and a minimization MIP with a constant in the
  objective: the cutoffs of the `ComputeConfig` of `MILPPar-cutoff.txt`
  (an upper one, a lower one, both) have to survive loading the problem,
  the first solve has to stop (`kCutOff`, with the value of its solution
  beyond the cutoff and a valid bound) at a cutoff that the first solution
  reaches and to give the optimal value otherwise, and a second solve with
  a cutoff after a first one has to give either, and not throw; then
  `SCIPMILPSolver`, which keeps its search, stopped by the time in the
  presolve of its first solve (`MILPCfg-time0-SCIP.txt`), has to give the
  optimal value in the two solves that follow with time enough
  (`MILPCfg-time-SCIP.txt`).

- `test_value_estimate` verifies the estimate of the optimal value of
  `set_value_estimate()` on the same MIPs, with each `:MILPSolver` of
  `MILPPar-estimate.txt`: a valid estimate, one at the optimum and a wrong
  one all give the optimal value, the back-ends that take the limit
  (`CPXMILPSolver`, `GRBMILPSolver`, `SCIPMILPSolver`, `HiGHSMILPSolver`
  when minimizing) take it in those solves only, and solve again without it
  after the wrong one only; a wrong end on the side of the bound, with the
  other infinite, is not used.

- `test_rounding` verifies the rounding of the solution of the relaxation
  (`intRoundRelaxation` of `MILPRelaxationSolver`) on small MIPs whose
  relaxation has a fractional integer variable, with each `:MILPSolver` of
  `MILPPar-round.txt` (`MILPPar-round-cone.txt` for a cone): the rounding
  is a true solution, at the right point and of the exact value, when it
  is feasible, minimizing and maximizing, within the bounds of a variable,
  with the weights of a sub-Block, a `QuadFunction` and the bound of a node
  in the solver only; there is none when it violates a row or a cone, when
  it is better than the bound of the node, with the rounding off, with a
  cutoff that it does not beat, with `intRelaxIntVars` 2, with
  `intCutSepPar` and after a solve that does not end `kOK`; with
  `intRoundRelaxation` 2 (`LPCfg-round-pump.txt`) the feasibility pump
  finds a true solution where the rounding violates a row, minimizing and
  maximizing, also with general integer variables rounded within their
  bounds, which its reserved columns put in the distance, with a
  quadratic row (`MILPPar-round-qcp.txt`) and with a dynamic general
  integer variable added and removed between two pumps, and the bound of
  the node afterwards is that of the relaxation; `HiGHSMILPSolver` with
  `intIPMFallback` has no column of the pump (`LPCfg-round-pump-ipm.txt`),
  and with cutoffs (`LPCfg-round-pump-cutoff.txt`) the pump finds the only
  solution that beats them; the node is branched upon in all cases.

- `test_pump_time` verifies that the feasibility pump of each
  `:MILPSolver` of `MILPPar-pump-time.txt` that the build has is within
  `dblMaxTime` (`LPCfg-round-pump-time.txt`, 1 second): on a MIP with no
  integer solution, where the pump would never stop, `compute()` ends `kOK`
  within 3 seconds, with the bound of the relaxation and no true solution.

- `test_daqp_reuse` verifies that a `DAQPMILPSolver` that gives each new
  problem to its workspace already set up solves it as one that sets DAQP
  up again (`QPPar-reuse.txt`), after rows added, a row outside the working
  set removed or changed, a row of the working set changed and a new
  Hessian, and that the counts it logs are those of each change.

- `test_free_workspace` verifies that every `:MILPSolver` of
  `LPPar-ws.txt` that the build has, those that may free after a solve the
  memory that their back-end keeps and the next solve does not need being
  there twice, without and with `intFreeWorkspace`, gives the same status,
  value, primal values and duals as the others, across warm re-solves
  after changes of sides, bounds and costs, an infeasible solve and a solve
  with no change.

- `test_msk_license` verifies that, where MOSEK is there and its license
  is not (ctest gives `MOSEKLM_LICENSE_FILE` a file that does not exist),
  `Solver::has_Solver()` says that `MOSEKMILPSolver` cannot be used, so
  that the other tests pass over it, and that a solve of one returns
  `kError` with no solution; the other tests pass over `GRBMILPSolver` and
  `CPXMILPSolver` in the same way where the license of Gurobi or of CPLEX
  is not there.

- `test_certify_basis` verifies that each `:MILPSolver` of
  `LPPar-certify.txt` with `intCertifyBasis`, along 300 changes of the
  sides of the rows and of the bounds of the columns of a small LP, in a
  minimization and a maximization, returns either the optimal value of the
  reference with a feasible solution of that value, or, when a cutoff is
  set before the optimum, `kCutOff` with a valid bound, and that
  `HiGHSMILPSolver` answers some of the changes without solving.

- `test_lock_params` verifies that `compute()` on a Block locked by
  somebody else returns `kBlockLocked` and that the next one solves it,
  that the exceptions of `write_dual_solution()` bear its name, that
  `intComputeDuals` set to 0 leaves SCIP at its defaults and set back to
  0 gives them back, that `intReoptimize` is 1 by default and
  `reoptimization/enable` of SCIP is the same parameter, that `dblRelAcc`
  does not change `OUTER_BICG_TOL` of PIPS, and that `CPXMILPSolver`
  gives the solutions of the pool of CPLEX through `new_var_solution()`,
  the better ones first.

- `test_pips_threads` verifies that `PIPSMILPSolver` sets the OpenMP
  threads of its `intMaxThread` only for the load and the solve, the
  calling thread having its own number back afterwards; it is built where
  PIPS-IPM++ and OpenMP are, by CMake, and by `make test_pips_threads`.

- `test_check_lock` verifies that `compute()` keeps the `Block`
  `lock()`-ed for the whole solve of a continuous QP by `HiGHSMILPSolver`,
  whose solution it may check and write in the `Block`, and only
  `read_lock()`-s it for the load of an LP, and that with `check_tol` set
  after the solve the solution is checked in both, the `Block` being
  unlocked afterwards; it is built where HiGHS is.

- `test_highs_hipo` verifies that the HiGHS of the build solves a convex
  QP by HiPO, its interior point, when `solver hipo` asks for it, i.e.,
  with iterations of the interior point and none of the active set; a
  HiGHS 1.15 installed without `BUILD_SHARED_EXTRAS_LIB=OFF` falls back to
  the active set, and one before 1.14, which has no HiPO, skips it. It is
  built where HiGHS is.

- `test_lazy_dynamic` verifies the lazy constraint separation of each
  `:MILPSolver` of `MILPPar-lazy.txt` of the build on a column added after
  the first solve, which follows the slack of a ranged row in a back-end
  that gives one to each such row: the `Block` separates `y <= 2` on the
  value the `Solver` writes in `y`, and the optimum must be the one with
  the lazy constraint; before that solve the separation throws once, and
  the exception must come out of `compute()` as it was, not through the
  back-end, with the `Block` given back.

- `test_partial_solution` verifies that each `:MILPSolver` of the build
  writes, with a `SimpleConfiguration< std::vector< int > >` given to
  `get_var_solution()` and `get_dual_solution()`, only the part of the
  solution of the sub-Blocks it lists (and of the Block itself for -1),
  dynamic rows and columns included, that any other `Configuration` gives
  the whole solution, and that an index of no sub-Block throws.

- `test_qcp_dual` verifies the duals that each `:MILPSolver` of the build
  solving a convex problem with quadratic rows writes in them, one with and
  one without a linear part, and in the linear rows that follow them, the
  last one ranged, on a small problem whose multipliers are known; the
  `:MILPSolver` are those that take quadratic rows (`LPPar-qcp.txt`), CPLEX
  and Gurobi have to solve it, SCIP is skipped if it gives no duals of
  them; the same is checked with the first row, linear, written as a
  `DQuadFunction` with no quadratic part, and after each solve the sides of
  the ranged row are changed in place and the cost of its Variable reversed,
  so that the other side binds; last, a linear row is made infeasible
  against a bound, and a dual direction, if any, must be finite in every
  row, the quadratic ones included.

- `test_quad_row_modify` verifies that each `:MILPSolver` of the build that
  takes quadratic rows solves right a small problem with one of them after a
  change of its coefficients, of its right-hand side and of its Variable,
  against the same problem loaded anew, and then with the row dynamic, added
  to the LP of the load, removed and added again, which the four
  `:MILPSolver` that take quadratic rows have to do in place; with the row
  in, a column becomes integer and continuous again, and after each step the
  value is that of a fresh `:MILPSolver` (with `CPXMILPSolver` and
  `GRBMILPSolver`, also the basis once the row is out); last, a problem with
  a ranged quadratic row whose left-hand side binds, with and without a
  linear part, at the load and dynamic, which a back-end may refuse but not
  solve without that side, not even at the next `compute()`, and
  `GRBMILPSolver` and `SCIPMILPSolver` must solve; then `MOSEKMILPSolver`
  must refuse a quadratic row when it is added to a problem with a cone, and
  the problem until the row is removed, and then solve it again right; each
  other `:MILPSolver` of the build must refuse the problem with a quadratic
  row, and refuse it again at the next `compute()`, and refuse a quadratic
  row added to an LP when it is added, with the same message, until the row
  is removed; last, a `Variable` that is not a column, in a quadratic row at
  the load or added, or in a cone added, must make the problem refused at
  each `compute()` until the row or the cone is removed.

- `test_shared_objective` verifies that each `:MILPSolver` of the build
  that solves a convex QP (`QPPar-shared.txt`) sums the coefficients of a
  `ColVariable` that is in the `DQuadFunction` of the `Objective` of two
  `Block`, when those of one of them change and when it leaves that
  `Objective` and comes back, also right after a change of them, with no
  solve in between.

- `test_fail_feas` verifies that a `:MILPSolver` whose solver ends a MIP
  with a solution and no accuracy promise answers `kLowPrecision` with that
  solution: `CPXMILPSolver` when CPLEX stops the search for an error
  (`CPXMIP_FAIL_FEAS`, `fail-feas.lp` with `MILPCfg-fail-feas.txt`), and
  `GRBMILPSolver` when Gurobi ends it as sub-optimal, keeping the bound of
  the search (`grb-suboptimal.lp` with `MILPCfg-grb-suboptimal.txt`); both
  are the SOCP formulation of a delay-constrained routing problem.

- `test_infeasible_lp` verifies that `HiGHSMILPSolver` answers
  `kInfeasible` on a badly scaled infeasible LP (`infeasible-lp.lp`, the
  linearized representation of two `PolyhedralFunction`), on which the dual
  simplex of HiGHS can end with an unknown status and the primal simplex is
  tried last, and `kStopIter` when the simplex iteration limit of the
  configuration stops it (`LPCfg-infeasible.txt` and
  `LPCfg-infeasible-iter.txt`).

- `test_optimal_infeasible` verifies that `HiGHSMILPSolver` gives a
  solution whenever it answers `kOK` on a badly scaled LP
  (`optimal-infeasible.lp`, the LP of a stage of an `SDDPBlock` of
  `UCBlock`), which HiGHS calls optimal with a solution that is not primal
  feasible.

- `test_variable_op` verifies that the `:MILPSolver` declaring
  `Modification::eVariableOp` are those that delete columns at once, and
  that the dual representation of a `PolyhedralFunctionBlock` whose rows are
  added and deleted, i.e., whose columns are, gives each of them the value
  found from scratch, whether the removal of the coefficients row by row is
  left out (the `:MILPSolver` alone) or issued (with a `FakeSolver` too).

- `test_qp` verifies what each `:MILPSolver` of the build does with small
  quadratic models whose optimum is known: a convex QP with a separable and
  a non-separable objective, minimized and (its opposite) maximized, with
  rows of every kind and finite and infinite bounds, whose value, solution
  and duals are checked (the duals through the stationarity of the KKT
  conditions too), an MIQP, a QP whose Hessian is 1e-6 (the master
  problem of a bundle method with t = 1e-6), which `HiGHSMILPSolver` has
  to solve to a relative 1e-9 with `qp_regularization_value` 0, and a
  singular one, which it has to solve to 1e-6 also when HiGHS refuses it
  with no regularization, and a sequence of Modifications of the QP
  (coefficients of the objective, a side, a row added and removed, a
  variable fixed), each solved again and compared with a fresh Solver; the
  QP is also solved with `dblKKTTol` on, every Solver having to pass the
  check, and a sloppy `OSQPMILPSolver` having to be caught by it. A
  Solver that is not meant to handle a model has to refuse it with an
  exception or an error status rather than answer.

- `test_thread_limit` verifies that `CPXMILPSolver`, `HiGHSMILPSolver`
  and `MOSEKMILPSolver` solve a small convex QP, after each of a few
  changes of its objective, also with the limit on the address space
  (`RLIMIT_AS`) 16 MB over what the process uses and with the limit on the
  processes of the user (`RLIMIT_NPROC`) at 1, where the back-end cannot
  create all its threads, with the value they give with no limit, and that
  `intMaxThread` keeps its value; it is built, by CMake and by the
  makefile, only where the compiler finds `<sys/resource.h>` (not on
  Windows, MSYS2 included), and where the second is not enforced (as for
  root) it says so.

Run a tester directly (for instance `./test_dynamic seed [...]`, pass no
argument to see its usage), or run a batch over a set of sizes and seeds.

The `makefile` builds `test_cuts`, `test_dual`, `test_dynamic` and
`test_qp`, including the `MILPSolver` module and all its dependencies, and
the core SMS++ library.


## Authors

- **Antonio Frangioni**  
  Dipartimento di Informatica  
  Università di Pisa

- **Rafael Durbano Lobato**  
  Dipartimento di Informatica  
  Università di Pisa

- **Enrico Calandrini**  
  Dipartimento di Informatica  
  Università di Pisa


## License

This code is provided free of charge under the [GNU Lesser General Public
License version 3.0](https://opensource.org/licenses/lgpl-3.0.html),
see the [LICENSE](../LICENSE) file for details.
