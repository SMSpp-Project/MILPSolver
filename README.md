# MILPSolver

[![Pipeline](https://gitlab.com/smspp/milpsolver/badges/develop/pipeline.svg)](https://gitlab.com/smspp/milpsolver/-/pipelines?ref=develop)
[![Release](https://gitlab.com/smspp/milpsolver/-/badges/release.svg)](https://gitlab.com/smspp/milpsolver/-/releases)
[![Doxygen](https://img.shields.io/badge/docs-Doxygen-blue)](https://smspp.gitlab.io/smspp-project/)
[![Sphinx](https://img.shields.io/badge/docs-Sphinx-blue)](https://smspp.gitlab.io/smspp-project/sphinx/api/MILPSolver/index.html)
[![Manual](https://img.shields.io/badge/docs-Manual-blue)](https://smspp.gitlab.io/smspp-project/manual/)
[![C++ Standard](https://img.shields.io/badge/C%2B%2B-20-blue.svg)](https://en.cppreference.com/w/cpp/20)
[![License: LGPL v3](https://img.shields.io/badge/License-LGPL_v3-blue.svg)](https://www.gnu.org/licenses/lgpl-3.0)
[![Platforms](https://img.shields.io/badge/platform-Linux%20%7C%20macOS%20%7C%20Windows-lightgrey)](https://github.com/SMSpp-Project/smspp-project/actions/workflows/platforms.yml)

A generic MILP Solver meta-interface for SMS++, with modules for interfacing
with some actual solvers. Supports `LinearFunction`, `DQuadFunction` (diagonal
quadratic) and `QuadFunction` (general quadratic, the last two cases not
necessarily convex) both in the `FRealObjective` and in the `FRowConstraint`,
so it is actually an interface for MI-QCQP in its full generality.

The `MILPSolver` base class (deriving from `CDASolver` for the case when the
MILP is actually an LP/QP/QCQP and therefore dual solutions are available)
provides a "meta" interface between any SMS++ `Block` whose abstract
representation is a Mixed-Integer Quadratically-Constrained Quadratic Program,
i.e.:

- all `Variable` need be `ColVariable`

- all `Objective` need be a `FRealObjective`

- the `Constraint` need all be either `FRowConstraint` or `OneVarConstraint`

- all inner `Function` in the `FRealObjective` and `FRowConstraint` are
  `LinearFunction` or `DQuadFunction` (diagonal quadratic) or `QuadFunction`
  (general quadratic, the last two cases not necessarily convex)

However, `MILPSolver` only reads the abstract representation and prepares
data structures representing the classic (sparse) coefficient matrix of
a MILP and the accompanying vectors (objective, LHS, RHS, LB, UB), plus
the other data structures for representing quadratic `Objective` /
`Constraint`, with the idea that derived classes will then use it to
interface with actual solvers. Indeed, `MILPSolver` also provides a handy
system for dealing with the `Modification` coming from the `Block`, where it
handles the changes in the internal data structures with a call to a number
of protected virtual functions that derived classes can redefine in order to
"communicate" the changes to the underlying actual MILP solvers. Yet,
`MILPSolver` can also be used directly (it is not pure virtual) in case one
just wants to read the coefficient matrix representation of a `Block`.

Currently available derived classes are:

- `CPXMILPSolver`, providing the interface with the commercial
  [IBM ILOG CPLEX](https://www.ibm.com/products/ilog-cplex-optimization-studio)

- `SCIPMILPSolver`, providing the interface with the open-source
  [SCIP](https://www.scipopt.org) (note that since version 8.0.3 SCIP is
  "truly" FOSS by dint of being distributed under the Apache 2.0 License as
  opposed to the previous academic license preventing royalty-free commercial
  use)

- `GRBMILPSolver`, providing the interface with the commercial
  [GUROBI Optimizer](https://www.gurobi.com/solutions/gurobi-optimizer)

- `HiGHSMILPSolver`, providing the interface with the open-source
  [HiGHS](https://highs.dev)

- `MOSEKMILPSolver`, providing the interface with the commercial
  [MOSEK](https://www.mosek.com) (LP, convex QP and convex QCQP problems,
  i.e., with linear or convex quadratic constraints, and their
  mixed-integer versions, no semi-continuous variables; the
  `ConeConstraint` of the four cones of SMS++, with no quadratic row and
  with a separable quadratic objective, which is given to MOSEK as one more
  rotated cone)

- `PIPSMILPSolver`, providing the interface with the open-source parallel
  interior-point solver
  [PIPS-IPM++](https://gitlab.com/pips-ipmpp/pips-ipmpp) (LP and convex
  QP problems with linear constraints, the Hessian separable by nested
  Block, no integer variables, Linux only; see also its
  [website](https://pips-ipmpp.gitlab.io/index.html))

- `FASTQPAMILPSolver`, a native branch-and-bound for convex Mixed-Integer
  Quadratic Programs with linear constraints, which bounds each node by the
  dual of its continuous relaxation solved by a feasible active-set method;
  a singular Hessian is shifted on the bounded integer variables, by a term
  that vanishes once they are fixed, and on the continuous ones, whose
  problems are then solved by proximal-point iterations, so that it also
  solves LPs and QPs with a singular Hessian, unbounded ones included, and
  refuses only a Hessian singular on unbounded integer variables, or on
  unbounded continuous ones when there are integer variables; it needs no
  external library, and it is meant for problems with few rows: one whose
  nodes have a dual with many rows, degenerate (e.g., the dual master
  problem of a bundle method with hundreds of cuts), is out of its reach,
  and the shift weakens the bounds of the nodes where many integer
  variables are free, so that a Hessian singular on tens of binary
  variables may take thousands of nodes; the data of each depth of the
  search are kept between two solves that only change the costs or the
  sides

- `FASTQPARelaxationSolver`, the `FASTQPAMILPSolver` as a `RelaxationSolver`
  of a branch-and-bound driver such as `BranchAndXSolver`: each node is an
  interval of values of the next integer variable in the order of
  `FASTQPAMILPSolver`, bounded by the dual of the relaxation at its value
  closest to that of the relaxation of its father, and its children are the
  two sides of the next variable and the rest of the interval; the
  branchings are applied to the solver and never to the `Block`, and the
  data of every depth are shared by the solvers of a parallel exploration
  through the `GlobalInformation`

- `DAQPMILPSolver`, providing the interface with the open-source dual
  active-set solver [DAQP](https://github.com/darnstrom/daqp) (convex QP
  and LP problems with linear constraints, dense, no integer variables)

- `QPOASESMILPSolver`, providing the interface with the open-source online
  active-set solver [qpOASES](https://github.com/coin-or/qpOASES) (convex QP
  and LP problems with linear constraints, dense, no integer variables, the
  Hessian possibly singular, hot starts between similar problems)

- `ClarabelMILPSolver`, providing the interface with the open-source
  interior-point solver [Clarabel](https://clarabel.org) (convex QP and LP
  problems with linear constraints and the `ConeConstraint` of the four
  cones of SMS++, sparse, no integer variables, with the unbounded rays and
  the Farkas certificates of infeasible problems)

- `ProxQPMILPSolver`, providing the interface with the open-source proximal
  augmented Lagrangian solver ProxQP of
  [ProxSuite](https://github.com/Simple-Robotics/proxsuite) (convex QP and
  LP problems with linear constraints, dense or sparse, no integer
  variables, with the unbounded rays)

- `PIQPMILPSolver`, providing the interface with the open-source proximal
  interior point solver [PIQP](https://github.com/PREDICT-EPFL/piqp)
  (convex QP and LP problems with linear constraints, dense or sparse, no
  integer variables)

- `OSQPMILPSolver`, providing the interface with the open-source operator
  splitting solver [OSQP](https://osqp.org) (convex QP and LP problems with
  linear constraints, sparse, no integer variables, with the unbounded rays
  and the Farkas certificates of infeasible problems)

- `QPMADMILPSolver`, providing the interface with the open-source dual
  active-set solver [qpmad](https://github.com/asherikov/qpmad), of
  Goldfarb and Idnani (strictly convex QP problems with linear constraints,
  dense, the Hessian positive definite, no integer variables)

- `QuadProgMILPSolver`, providing the interface with the open-source dual
  active-set solver [quadprog](https://github.com/quadprog/quadprog), the
  original implementation of the method of Goldfarb and Idnani (same class
  of problems as `QPMADMILPSolver`); quadprog is under the GPL, hence a
  library built with it is too

- `HPIPMMILPSolver`, providing the interface with the open-source
  interior-point solver [HPIPM](https://github.com/giaf/hpipm), built on the
  linear algebra of [BLASFEO](https://github.com/giaf/blasfeo) for the small
  and dense problems of Model Predictive Control (convex QP and LP problems
  with linear constraints, dense, no integer variables)

- `PERMONMILPSolver`, providing the interface with
  [PermonQP](https://github.com/permon/permon), the solvers of PERMON on
  [PETSc](https://petsc.org) for large sparse convex QPs, e.g., the duals of
  Support Vector Machines (convex QP problems with linear constraints whose
  Hessian is positive definite on the equalities, sparse, no integer
  variables)

- `PDHCGMILPSolver`, providing the interface with the open-source
  first-order solver [PDHCG](https://github.com/pdhcg/PDHCG), a
  primal-dual hybrid conjugate gradient method that runs on the CPU (with
  OpenMP) or on a GPU (with CUDA), for large sparse problems that need no
  high accuracy (convex QP and LP problems with linear constraints and the
  second-order, exponential and power cones of `ConeConstraint`, the power
  one of dimension 3 only, sparse, no integer variables)

Whatever the back-end, the solution of a continuous problem can be checked
by `MILPSolver` itself against the optimality conditions: with the parameter
`dblKKTTol` positive, the primal residual, the dual residual and the gap of
the solution are measured on the `Block` after each solve, and a solution
that exceeds the tolerance is reported as `kError` (only the primal residual
is measured on a MIP, or when the back-end gives no duals).

A sequence of LPs that differ only in the sides of the rows and in the
bounds of the columns, as the relaxations of a search that moves from one
state to the next, can be answered without running the back-end: with the
parameter `intCertifyBasis` positive, the optimal basis of the last solve
is checked under the new bounds by one solve with the factorization the
back-end has, and if it is still primal feasible `compute()` returns its
solution and value at once (`HiGHSMILPSolver`, `GRBMILPSolver` and
`CPXMILPSolver`, the others solve as usual).

A sequence of MIPs that differ in the objective and in restrictions of the
feasible region (bounds and sides tightened, variables fixed, rows added)
keeps the search of the back-end from a solve to the next with the
parameter `intReoptimize` (1 by default): `SCIPMILPSolver` uses the
reoptimization of SCIP, the next solve starting from the leaves of the tree
of the previous one, and loads the problem again at any other change (the
other back-ends ignore it).

Every back-end derives from `MILPRelaxationSolver`, which makes it a
`RelaxationSolver` of a branch-and-bound driver such as `BranchAndXSolver`:
named in the `BlockSolverConfig` of the driver with `intRelaxIntVars` 1 in
its `ComputeConfig`, the back-end solves the continuous relaxation of each
node, the branchings change the bounds of the integer variables in the
solver only, with no `Modification` (in the `Block` for a back-end that
cannot write them there), the variable is chosen by the `BranchingRule` of
SMS++ (the most fractional one, strong branching, a learned rule, with the
estimates of the pseudocosts), and each node starts from the basis of its
father [see `MILPSolverState`] with `GRBMILPSolver`, `CPXMILPSolver`,
`DAQPMILPSolver` and, for an LP, `HiGHSMILPSolver`. With
`intRoundRelaxation` (on by default) a fractional solution of a node,
rounded, is a true solution when it is feasible within the `dblFAccSol` of
the back-end; with `intRoundRelaxation` 2, when the rounding fails, the
feasibility pump runs on the relaxation of the root (of every k-th level
with `intPumpFreq`), its costs, and the columns and rows that put the
general integer variables in its distance, written in the solver only, with
`CPXMILPSolver`, `GRBMILPSolver`, `HiGHSMILPSolver` and `SCIPMILPSolver`
and a linear `Objective`. A back-end that is not driven as a
`RelaxationSolver` solves as a plain `:MILPSolver`.

Recent versions of every underlying solver are supported via a mechanism
that auto-generates the `*_defs.h` and `*_maps.h` files for the version
found on the system, both with CMake and with the makefiles (see below
for details). Older versions may fail if the upstream API changed: should
that happen, please upgrade.


## Getting started

These instructions will let you build MILPSolver on your system.

The module also comes ready-made: on Ubuntu as `libsmspp-milp-dev`, in vcpkg as
`smspp[core,milp]`, and in the other channels that the [installation
guide](https://gitlab.com/smspp/smspp-project/-/wikis/Installing-SMS++) of
SMS++ lists. What follows is about building it yourself.

### Requirements

- [SMS++ core library](https://gitlab.com/smspp/smspp)

- for `CPXMILPSolver` you will need
  [IBM ILOG CPLEX](https://www.ibm.com/products/ilog-cplex-optimization-studio);
  with `MILPSolver_CPLEX_RUNTIME` CPLEX is needed only to run, not to
  build, as Gurobi with `MILPSolver_GUROBI_RUNTIME` (see below): the
  library of CPLEX 12.10 to 22.2 is looked for in the file of
  `SMSpp_CPLEX_LIBRARY`, in `CPLEX_STUDIO_DIR<version>` and `CPLEX_ROOT`,
  in `bin`, `lib` and `Library/bin` of `CONDA_PREFIX` (e.g., the package
  `cplex` of the channel of IBM), in those of the installers of CPLEX and
  where the system looks for libraries; the parameters are those of CPLEX
  22.1.1

- for `SCIPMILPSolver` you will need
  [SCIP](https://www.scipopt.org)

- for `GRBMILPSolver` you will need
  [GUROBI Optimizer](https://www.gurobi.com/solutions/gurobi-optimizer)
  11.0.0 or later, in `GUROBI_ROOT` (the directory that holds the one of
  the platform, e.g., `/opt/gurobi` with `/opt/gurobi/linux64`), and a
  license of it in `~/gurobi.lic` or wherever `GRB_LICENSE_FILE` says
  (Gurobi gives [free academic
  licenses](https://www.gurobi.com/academia/academic-program-and-licenses/));
  with `MILPSolver_GUROBI_RUNTIME` Gurobi is needed only to run, not to
  build: `GRBMILPSolver` opens the library of Gurobi 11 to 14 when the
  first one is constructed, and the factory has it even where Gurobi is not
  there, where `Solver::has_Solver()` answers false for it and
  constructing it throws `std::runtime_error` saying so. The
  library is looked for in the file of `SMSpp_GUROBI_LIBRARY`, in `lib`
  and `bin` of `GUROBI_HOME` (the directory of the platform, as Gurobi
  says), in those of the platform in `GUROBI_ROOT`, in `lib` and
  `Library/bin` of `CONDA_PREFIX` (e.g., the package `gurobi` of the
  channel of Gurobi), in those of the installers of Gurobi and in the
  `gurobi*` of the home directory (where `tools/install_milp_backends.sh`
  puts it when it cannot write in the system), and where the system looks
  for libraries; the
  parameters are those of Gurobi 14.0.0, a parameter that the version
  found does not have being ignored with a warning

- for `HiGHSMILPSolver` you will need [HiGHS](https://highs.dev) 1.8.0 or
  later, and 1.14 or later built with `HIPO=ON` for its interior point
  HiPO (`solver hipo`), the solver of HiGHS for convex QPs; from 1.15 on
  also with `BUILD_SHARED_EXTRAS_LIB=OFF`, as
  `tools/install_milp_backends.sh` does, since otherwise HiPO is in a
  library of its own that the install of HiGHS leaves out, and HiGHS
  falls back to its active-set QP solver

- for `MOSEKMILPSolver` you will need [MOSEK](https://www.mosek.com) 12.0
  or later, in `MOSEK_ROOT` (the directory of a version, e.g.
  `/opt/mosek/12.0`, or the one above it), and a license of it in
  `~/mosek/mosek.lic` or wherever `MOSEKLM_LICENSE_FILE` says (MOSEK gives
  [free academic licenses](https://www.mosek.com/products/academic-licenses/));
  on macOS, the library of MOSEK 12.0 has a bare install name
  (`libmosek64.12.0.dylib`), with which programs link but do not start
  ("Library not loaded"): `FindMOSEK` warns of it, and it is fixed once,
  in `tools/platform/osxaarch64/bin` of MOSEK, by
  `install_name_tool -id @rpath/libmosek64.12.0.dylib libmosek64.12.0.dylib`
  and `codesign --force --sign - libmosek64.12.0.dylib`, then building
  again (`tools/install_milp_backends.sh --backend=mosek` does it itself);
  the libraries are not notarised, hence those of an archive downloaded by
  a browser are also to be taken out of quarantine, after checking its
  SHA-256, by
  `xattr -d com.apple.quarantine libmosek64.12.0.dylib libtbb.12.8.dylib`

- for `PIPSMILPSolver` you will need
  [PIPS-IPM++](https://gitlab.com/pips-ipmpp/pips-ipmpp), which is only
  available under Linux and requires an MPI implementation (note that
  PIPS-IPM++ also needs a sparse linear solver: the fully open-source
  route is MUMPS, while other backends, e.g. PARDISO or MA57, are
  subject to licensing)

All the `:MILPSolver` interfacing an external solver are optional, but you will
need at least one of them to actually solve MILP/LP problems
(`FASTQPAMILPSolver`, which is always built, only solves convex MIQPs).
Without any of them, you can still build a `MILPSolver` that loads the
problem from the SMS++ `Block` and makes it available as a (sparse) coefficient
matrix + accompanying vectors (objective, LHS, RHS, LB, UB) + other data
structures for representing quadratic `Objective` / `Constraint`.
- for `DAQPMILPSolver` you will need [DAQP](https://github.com/darnstrom/daqp)
  0.8.2 or later, installed with its CMake (`cmake --install`), in
  `DAQP_ROOT`

- for `QPOASESMILPSolver` you will need
  [qpOASES](https://github.com/coin-or/qpOASES) 3.2 or later, installed
  with its CMake (`cmake --install`), in `qpOASES_ROOT`

- for `ClarabelMILPSolver` you will need the C interface of Clarabel,
  [Clarabel.cpp](https://github.com/oxfordcontrol/Clarabel.cpp) 0.11.1 or
  later, whose build needs a Rust toolchain (`cargo`): since its CMake
  installs nothing, its `include` directory and the `libclarabel_c` built by
  `cargo build --release` in `rust_wrapper` go to the `include` and `lib`
  directories of `Clarabel_ROOT`, as `tools/install_milp_backends.sh` does,
  which builds it with the feature `faer-sparse`, whose factorization runs
  on the `intMaxThread` threads of `ClarabelMILPSolver` (that of a build
  without it, QDLDL, is sequential)

- for `ProxQPMILPSolver` you will need
  [ProxSuite](https://github.com/Simple-Robotics/proxsuite) 0.4 or later,
  which is header-only and needs Eigen (and Simde, unless it is configured
  with `BUILD_WITH_VECTORIZATION_SUPPORT=OFF`), installed with its CMake
  (`cmake --install`) in `proxsuite_ROOT`

- for `PIQPMILPSolver` you will need
  [PIQP](https://github.com/PREDICT-EPFL/piqp) 0.6 or later, which needs
  Eigen, installed with its CMake (`cmake --install`) in `piqp_ROOT`; its
  C++ interface is enough (`BUILD_C_INTERFACE=OFF`), and its compiled
  library (the default `BUILD_WITH_TEMPLATE_INSTANTIATION=ON`) is used if
  it has been built, its headers alone otherwise and in a build with
  AddressSanitizer (whose Eigen frees with another allocator what the
  library allocates)

- for `OSQPMILPSolver` you will need [OSQP](https://github.com/osqp/osqp)
  1.0 or later, installed with its CMake (`cmake --install`) in
  `osqp_ROOT`, with its builtin linear algebra and in double precision (the
  defaults); its static library is used if it has been built (the
  default), its shared one otherwise. OSQP exports its internal functions,
  and one of them (`csc_copy`) is also in HiGHS: on Linux, its static
  library is linked with its symbols kept local, while with its shared one
  alone `OSQPMILPSolver` crashes in a program that also loads HiGHS

- for `QPMADMILPSolver` you will need
  [qpmad](https://github.com/asherikov/qpmad) 1.5 or later, which is
  header-only and needs Eigen, installed with its CMake (`cmake --install`)
  in `qpmad_ROOT`

- for `QuadProgMILPSolver` you will need
  [quadprog](https://github.com/quadprog/quadprog), which has no library of
  its own: its three C sources (`solve.QP.c`, `linear-algebra.c`,
  `qr-update.c`) are compiled into `libquadprog` in `quadprog_ROOT/lib`,
  exporting only `qpgen2_`, as `tools/install_milp_backends.sh` does

- for `HPIPMMILPSolver` you will need [HPIPM](https://github.com/giaf/hpipm)
  0.1.2 or later and [BLASFEO](https://github.com/giaf/blasfeo), installed
  with their CMake (`cmake --install`) in `HPIPM_ROOT` and `BLASFEO_ROOT`
  (the latter defaults to the former); the library of HPIPM has to find
  that of BLASFEO at run time, e.g., by both being in the same directory and
  HPIPM being built with `-DCMAKE_INSTALL_RPATH='$ORIGIN'`, as
  `tools/install_milp_backends.sh` does

- for `PERMONMILPSolver` you will need [PETSc](https://petsc.org) 3.22 or
  later, with real double scalars and its pkg-config file in
  `PETSC_DIR/lib/pkgconfig`, and [PERMON](https://github.com/permon/permon)
  of the same version, built by its makefile in `PERMON_ROOT` (whose
  `include` and `lib` are searched)

- for `PDHCGMILPSolver` you will need
  [PDHCG](https://github.com/pdhcg/PDHCG) 0.4.1 or later, built with its
  CMake and installed (`cmake --install`) in `PDHCG_ROOT`; its CPU back-end
  needs OpenMP and an LP64 BLAS/LAPACK, its CUDA one the CUDA Toolkit 12.4
  or later, and its shared library is used

The open-source back-ends, MOSEK and Gurobi are installed, one per call,
by `tools/install_milp_backends.sh --backend=<name>` (e.g., `highs`,
`scip`, `gurobi`), each at its latest release, or at the fallback of its
record in `deps.tsv` of the umbrella when the latest cannot be read (or
at the one of `--version`), under `$HOME/<dir>` or the `--prefix` given,
and on Windows
SCIP, MOSEK, Gurobi and Clarabel, which vcpkg does not give, by
`tools/install_milp_backends.ps1`; CPLEX (`--backend=cplex`, since SMS++
0.9.0) is installed by both from the installer of IBM ILOG CPLEX
Optimization Studio that `--cplex-installer=<file>` (`-CplexInstaller`)
gives, which is never downloaded; the installation scripts of the umbrella
call them, and their headers list the back-ends, the arguments and the
variables they write. In a shell of MSYS2 (since SMS++ 0.9.0) the first
builds the open-source back-ends as on Linux, and runs the second for SCIP,
MOSEK and Gurobi, whose builds of Windows the second installs. Both take
`--toolchain` (`-Toolchain`), a record of `toolchains.tsv` of the umbrella
(by default the one of the system), whose compilers build the back-ends
and whose package manager installs what they need (e.g., OpenBLAS for
HiGHS), as the records of `packages.tsv` of the umbrella say.

All actual `:MILPSolver` are optional but you will need at least one of them to
actually solve MILP/LP problems. Without any of them, you can still build a
`MILPSolver` that loads the problem from the SMS++ `Block` and makes it
available as a (sparse) coefficient matrix + accompanying vectors (objective,
LHS, RHS, LB, UB) + other data structures for representing quadratic
`Objective` / `Constraint`.

With the shared libraries each back-end is a plugin of its own, named as
its class (e.g., `libCPXMILPSolver.so`), the only binary that links its
solver, which a program loads when it asks the factory for the class: the
library of the module and the programs that link it need none of the
solvers. With the makefiles this holds where the objects of the module go
in its shared library (a program that reaches the module by a
`makefile-c`); with the static libraries, and with the makefiles of a
program that links the objects of the module as they are (by its
`makefile-s`), each back-end whose solver is found is linked with the
module, and so are all those solvers.

### Build and install with CMake

Configure and build the library with:

```sh
mkdir build
cd build
cmake ..
cmake --build .
```

The library has the same configuration options of
[SMS++](https://gitlab.com/smspp/smspp-project/-/wikis/Customize-the-configuration).
Moreover, you can use the following configuration options:

| Variable                  | Description    | Default value |
| ------------------------- | -------------- | ------------- |
| `MILPSolver_USE_CPLEX`    | Use CPLEX      | ON            |
| `MILPSolver_CPLEX_RUNTIME` | Open CPLEX at run time, not linking it | OFF |
| `MILPSolver_USE_SCIP`     | Use SCIP       | ON            |
| `MILPSolver_USE_GUROBI`   | Use GUROBI     | ON            |
| `MILPSolver_GUROBI_RUNTIME` | Open GUROBI at run time, not linking it | OFF |
| `MILPSolver_USE_HiGHS`    | Use HiGHS      | ON            |
| `MILPSolver_USE_PIPS`     | Use PIPS-IPM++ | ON            |
| `MILPSolver_USE_DAQP`     | Use DAQP       | ON            |
| `MILPSolver_USE_qpOASES`  | Use qpOASES    | ON            |
| `MILPSolver_USE_Clarabel` | Use Clarabel   | ON            |
| `MILPSolver_USE_MOSEK`    | Use MOSEK      | ON            |
| `MILPSolver_USE_ProxQP`   | Use ProxQP     | ON            |
| `MILPSolver_USE_PIQP`     | Use PIQP       | ON            |
| `MILPSolver_USE_OSQP`     | Use OSQP       | ON            |
| `MILPSolver_USE_qpmad`    | Use qpmad      | ON            |
| `MILPSolver_USE_quadprog` | Use quadprog   | ON            |
| `MILPSolver_USE_HPIPM`    | Use HPIPM      | ON            |
| `MILPSolver_USE_PERMON`   | Use PERMON     | ON            |
| `MILPSolver_USE_PDHCG`    | Use PDHCG      | ON            |

At least one of the backends must be enabled at build time for the
library to be able to actually solve problems.

An option `MILPSolver_USE_<X>` stays ON in the cache when the library of
the backend is not found, so that a later run builds the backend once the
library is installed; what is built is listed by the property
`MILPSolver_BACKENDS` of the target `SMS++::MILPSolver` (e.g., `GUROBI`,
`HiGHS`), which a module reads with the generator expression
`$<IN_LIST:GUROBI,$<TARGET_PROPERTY:SMS++::MILPSolver,MILPSolver_BACKENDS>>`.

Optionally, install the library in the system with:

```sh
cmake --install .
```

### Usage with CMake

After the module is built, you can use it in your CMake project with:
```cmake
find_package(MILPSolver)
target_link_libraries(<my_target> SMS++::MILPSolver)
```

### Running the tests with CMake

Some unit tests will be built with the library.
Launch `ctest` from the build directory to run them.
To disable them, set the option `BUILD_TESTING` to `OFF`.


### Build and install with makefiles

Carefully hand-crafted makefiles have also been developed for those unwilling
to use CMake. Makefiles build the executable in-source (in the same directory
tree where the code is) as opposed to out-of-source (in the copy of the
directory tree constructed in the build/ folder) and therefore it is more
convenient when having to recompile often, such as when developing/debugging
a new module, as opposed to the compile-and-forget usage envisioned by CMake.

Each executable using `MILPSolver` and/or one of the derived `:MILPSolver` has
to include a "main makefile" of the module, which typically is either
[makefile-c](makefile-c) including all necessary libraries comprised the
"core SMS++" one, or [makefile-s](makefile-s) including all necessary
libraries but not the "core SMS++" one (for the common case in which this is
used together with other modules that already include them). If you want to
exclude some specific `:MILPSolver` from being compiled you have to go in
[makefile](makefile), [makefile-c](makefile-c) and [makefile-s](makefile-s)
(depending on which one of the latter two is used) and comment out all the
lines mentioning it. Don't bother about the `$(*H)`, `$(*INC)` etc. variables
(assuming you would) since if they are not defined they are empty and
therefore do no harm. Relevant cases are the testers described below.
The makefiles in turn recursively include all the required other makefiles,
hence one should only need to edit the "main makefile" for compilation type
(C++ compiler and its options) and it all should be good to go. In case some
of the external libraries are not at their default location, it should only be
necessary to create the `../extlib/makefile-paths` out of the
`extlib/makefile-default-paths-*` for your OS `*` and edit the relevant bits
(commenting out all the rest).

Check the [SMS++ installation wiki](https://gitlab.com/smspp/smspp-project/-/wikis/Customize-the-configuration#location-of-external-libraries)
for further details.


## Tools

All the available `:MILPSolver`s support the parameter names of the
corresponding solver in the `Configuration` files. To do so, they need
header files *\_defs.h and *\_maps.h that depend on the versions of the
solver currently installed on the system. Such headers can be generated
with the `cpx_pars` , `scip_pars` , `grb_pars` , `highs_pars` ,
`mosek_pars` and `pips_pars` executables in the [tools](tools) folder. This
is done automatically by cmake / make, so you should not bother about it.
However, if you change the version of the underlying solver you may want
to delete the corresponding *\_defs.h and *\_maps.h header files so that
they are rebuilt for the new one.


## Testers

The [test](test/README.md) folder includes some testers that may be useful
for someone willing to write other `:MILPSolver`:

- `test_cuts` tests dynamic generation of constraints

- `test_dual` tests correct signs of dual variables (never to be given for
  granted, every LP solver seems to have a different idea about it)

- `test_dynamic` compares two `:MILPSolver` for the repeated solution of LPs
  changing everything that can be changed, useful to test a new `:MILPSolver`
  against an old and hopefully reliable one


## Known issues

The active set QP solver of HiGHS (up to 1.15.1 at least) may declare
non-convex a convex QP, depending on the order of its columns, or stall on
it ([ERGO-Code/HiGHS#3322](https://github.com/ERGO-Code/HiGHS/issues/3322),
fixed by [#3325](https://github.com/ERGO-Code/HiGHS/pull/3325), which no
release of HiGHS contains yet). `HiGHSMILPSolver` works around it for
continuous QPs: the active set is stopped after an iteration limit, and a
QP that it has not solved, or that it calls unbounded and is not checked
to be, is solved again from scratch and, if needed, with the interior
point that HiGHS has for QPs from 1.16 on, then with the
Hessian regularized by 1e-5 and then by 1e-4 instead of the 1e-7 of HiGHS,
and last with the primal feasibility tolerance 1e-5, since the active set
ends some QPs at a point violating a row (1.15.1) or with a dual solution
that is not feasible (1.16.1) and then reports a solve error. The
continuous relaxations of the nodes of a convex MIQP need HiGHS 1.16.1:
the active set of 1.15.1 fails on some of them with no workaround. The QPs
that HiGHS solves at the first attempt are not affected; all the details
are in the documentation of `HiGHSMILPSolver`, and the workaround will be
removed once a release of HiGHS with the fixes has been checked.

Neither HiGHS nor DAQP recognises an unbounded convex QP whose Hessian is
singular (HiGHS ends it at a finite point, DAQP at its iteration limit):
`HiGHSMILPSolver` and `DAQPMILPSolver` return `kUnbounded` when they find a
feasible point and a direction of recession along which the objective
decreases and the Hessian vanishes, checked on the problem.

SCIP built without LAPACK proves convex a separable quadratic objective
only: `SCIPMILPSolver` gives it a non-separable convex one on at most 1000
variables as a sum of squares, with gradient cuts that bound its LP
relaxation [see the documentation of `SCIPMILPSolver`]. SCIP (9.2.1)
does not find an unbounded convex QP unbounded: it stops at the time
limit with the lower bound -inf.


## Getting help

If you need support, you want to submit bugs or propose a new feature, you can
[open a new issue](https://gitlab.com/smspp/milpsolver/-/issues/new).


## Contributing

Please read [CONTRIBUTING.md](CONTRIBUTING.md) for details on our code of
conduct, and the process for submitting merge requests to us.


## Authors

### Current Lead Authors

- **Enrico Calandrini**  
  Dipartimento di Informatica  
  Universita' di Pisa

- **Antonio Frangioni**  
  Dipartimento di Informatica  
  Università di Pisa

- **Donato Meoli**  
  Dipartimento di Informatica  
  Università di Pisa

### Contributors

- **Rafael Durbano Lobato**  
  Dipartimento di Informatica  
  Università di Pisa

- **Niccolò Iardella**  
  Dipartimento di Informatica  
  Università di Pisa


## License

This code is provided free of charge under the [GNU Lesser General Public
License version 3.0](https://opensource.org/licenses/lgpl-3.0.html) -
see the [LICENSE](LICENSE) file for details.


## Disclaimer

The code is currently provided free of charge under an open-source license.
As such, it is provided "*as is*", without any explicit or implicit warranty
that it will properly behave or it will suit your needs. The Authors of
the code cannot be considered liable, either directly or indirectly, for
any damage or loss that anybody could suffer for having used it. More
details about the non-warranty attached to this code are available in the
license description file.

The authors are not affiliated, associated, authorized, endorsed by, or in
any way officially connected with IBM, Gurobi or MOSEK, or any of their
subsidiaries or affiliates. The names IBM, ILOG, CPLEX, Gurobi and MOSEK as
well as related names, marks, emblems and images are registered trademarks
of their respective owners. The authors also do not claim any affiliation with the
open-source projects developing SCIP and HiGHS: any fault in the code
interfacing SMS++ with those is all and entirely ours.

